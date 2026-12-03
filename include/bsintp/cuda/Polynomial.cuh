#ifndef INTP_CUDA_POLYNOMIAL_CUH
#define INTP_CUDA_POLYNOMIAL_CUH

#include <bsintp/cuda/Batch.cuh>
#include <bsintp/cuda/DeviceSpline.cuh>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace intp {
namespace cuda {
namespace detail {

using intp::detail::interval_ratio;

inline std::size_t polynomial_checked_sum(std::size_t a, std::size_t b) {
    if (b > std::numeric_limits<std::size_t>::max() - a) {
        throw std::length_error("CUDA polynomial extent overflows");
    }
    return a + b;
}

}  // namespace detail

// Each cell holds (O+1)^D monomial coefficients in normalized span
// coordinates. Axis 0's power varies fastest. Strides count coefficient
// elements between adjacent cells; control_count is the compact extent.
template <typename T, std::size_t D, std::size_t O, typename U = double>
struct PolynomialView {
    static_assert(D > 0, "A polynomial needs at least one axis");
    static constexpr std::size_t dimensions = D;
    const T* coefficients;
    AxisView<U> axes[D];

    INTP_DETAIL_HOST_DEVICE const T* data() const { return coefficients; }

    INTP_DETAIL_HOST_DEVICE T value(const U* x) const {
        return derivative(x, nullptr);
    }

    INTP_DETAIL_HOST_DEVICE T derivative(const U* coordinates,
                                         const std::size_t* orders) const {
        U t[D]{};
        const U* spans[D]{};
        std::size_t offset = 0, power_stride = 1;
        for (std::size_t d = 0; d < D; ++d) {
            if (orders && orders[d] > O) { return T{}; }
            const auto& a = axes[d];
            const U x = a.periodic ? intp::detail::wrap_periodic(
                                         coordinates[d], a.lower, a.upper)
                                   : coordinates[d];
            const auto span = detail::find_span<O>(a, x);
            offset += (span - O) * a.stride;
            if constexpr (O > 0) {
                spans[d] = a.knots + span;
                t[d] = detail::interval_ratio(x, spans[d][0], spans[d][1],
                                              spans[d][0]);
                if (d > 0) { power_stride *= O + 1; }
            }
        }
        if constexpr (O == 0) { return coefficients[offset]; }
        T result =
            horner<D - 1>(coefficients + offset, power_stride, orders, t);
        if (!orders) { return result; }

        // Accumulate the inverse widths as fraction * 2^exponent. The
        // exponents of a mixed derivative can cancel across axes.
        U fraction{1};
        int exponent = 0;
        for (std::size_t d = 0; d < D; ++d) {
            if (!orders[d]) { continue; }
            U width = spans[d][1] - spans[d][0];
            const bool wide = !std::isfinite(width);
            if (wide) { width = U{0.5} * spans[d][1] - U{0.5} * spans[d][0]; }
            int width_exp;
            const U width_frac = std::frexp(width, &width_exp);
            if (wide) { ++width_exp; }
            for (std::size_t j = 0; j < orders[d]; ++j) {
                int shift;
                fraction = std::frexp(fraction / width_frac, &shift);
                exponent += shift - width_exp;
            }
        }

        // Apply a scale outside U's normal range in finite factors. This
        // also works for values that only provide scalar multiplication.
        constexpr int high = std::numeric_limits<U>::max_exponent - 1;
        constexpr int low = std::numeric_limits<U>::min_exponent;
        while (exponent > high) {
            result = std::ldexp(U{1}, high) * result;
            exponent -= high;
        }
        while (exponent < low) {
            result = std::ldexp(U{1}, low) * result;
            exponent -= low;
        }
        return std::ldexp(fraction, exponent) * result;
    }

    INTP_DETAIL_HOST_DEVICE EvaluationStatus value_at(const U* x,
                                                      T& out) const {
        return derivative_at(x, nullptr, out);
    }
    INTP_DETAIL_HOST_DEVICE EvaluationStatus
    derivative_at(const U* x, const std::size_t* orders, T& out) const {
        const auto status = detail::check_coordinates(axes, x);
        if (status == EvaluationStatus::success) {
            out = derivative(x, orders);
        }
        return status;
    }

   private:
    template <std::size_t d>
    INTP_DETAIL_HOST_DEVICE T horner(const T* block,
                                     std::size_t stride,
                                     const std::size_t* orders,
                                     const U (&t)[D]) const {
        const auto r = orders ? orders[d] : 0;
        T sum{};
        for (std::size_t p = O + 1; p-- > r;) {
            T term;
            if constexpr (d == 0) {
                term = block[p];
            } else {
                term = horner<d - 1>(block + p * stride, stride / (O + 1),
                                     orders, t);
            }
            for (std::size_t j = 0; j < r; ++j) {
                term = static_cast<U>(p - j) * term;
            }
            if (p == O) {
                sum = term;
            } else {
                sum = t[d] * sum;
                sum += term;
            }
        }
        return sum;
    }
};

template <typename T, std::size_t D, std::size_t O, typename U>
cudaError_t evaluate_batch(PolynomialView<T, D, O, U> view,
                           std::add_pointer_t<const U> coordinates,
                           std::add_pointer_t<T> output,
                           std::size_t count,
                           cudaStream_t stream = nullptr) {
    return detail::launch_batch(view, coordinates, nullptr, output, count,
                                stream);
}

template <typename T, std::size_t D, std::size_t O, typename U>
cudaError_t derivative_batch(PolynomialView<T, D, O, U> view,
                             std::add_pointer_t<const U> coordinates,
                             const std::size_t* orders,
                             std::add_pointer_t<T> output,
                             std::size_t count,
                             cudaStream_t stream = nullptr) {
    if (count && !orders) { return cudaErrorInvalidValue; }
    return detail::launch_batch(view, coordinates, orders, output, count,
                                stream);
}

namespace detail {

// Expand the Cox-de Boor recurrence directly in t=(x-left)/(right-left).
// Each thread owns one span. A matrix row holds the powers of one local
// basis function. Ascending rows and descending powers permit in-place
// raising of the degree without reading an already overwritten term.
template <std::size_t O, typename U>
__global__ void polynomial_basis_matrices(AxisView<U> axis,
                                          U* matrices,
                                          std::size_t cells) {
    constexpr std::size_t n = O + 1;
    const std::size_t step = static_cast<std::size_t>(gridDim.x) * blockDim.x;
    for (std::size_t c =
             static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
         c < cells;) {
        const auto span = c + O;
        const auto* k = axis.knots;
        const U left = k[span], right = k[span + 1];
        U* matrix = matrices + c * n * n;
        for (std::size_t i = 0; i < n * n; ++i) { matrix[i] = U{}; }
        const auto inverse = cardinal_spacing_inv<O>(axis, span);
        // The final degree-zero cell may contain just the closed endpoint.
        if (inverse) {
            if constexpr (O <= intp::detail::cardinal_table_order) {
                constexpr auto cardinal = intp::detail::cardinal_matrix<O, U>();
                for (std::size_t i = 0; i < n * n; ++i) {
                    matrix[i] = cardinal.coefficients[i];
                }
            } else {
                intp::detail::fill_cardinal_matrix<O>(matrix);
            }
            const auto width = (right - left) * inverse;
            U scale{1};
            for (std::size_t p = 0; p <= O; ++p) {
                for (std::size_t j = 0; j <= O; ++j) {
                    matrix[j * n + p] *= scale;
                }
                scale *= width;
            }
        } else if (O == 0 || right > left) {
            matrix[O * n] = U{1};
            for (std::size_t degree = 1; degree <= O; ++degree) {
                for (std::size_t j = 0; j <= degree; ++j) {
                    const auto lo = span - (degree - j), hi = span + j + 1;
                    U a{}, b{}, e{}, f{};
                    if (j) {
                        a = interval_ratio(left, k[lo], k[hi - 1], k[lo]);
                        b = interval_ratio(right, left, k[hi - 1], k[lo]);
                    }
                    if (j < degree) {
                        e = interval_ratio(k[hi], left, k[hi], k[lo + 1]);
                        f = interval_ratio(right, left, k[hi], k[lo + 1]);
                    }
                    U* row = matrix + (O - degree + j) * n;
                    for (std::size_t p = degree + 1; p-- > 0;) {
                        U value{};
                        if (j) {
                            value = a * row[p];
                            if (p) { value += b * row[p - 1]; }
                        }
                        if (j < degree) {
                            value += e * row[n + p];
                            if (p) { value -= f * row[n + p - 1]; }
                        }
                        row[p] = value;
                    }
                }
            }
        }
        if (cells - c <= step) { break; }
        c += step;
    }
}

// Transform one tensor axis at a time. On the first pass gather compact,
// possibly wrapped, controls directly. Subsequent passes read the preceding
// transform at the same cell and use axis 0 as the fastest monomial index.
template <typename T, std::size_t D, std::size_t O, typename U>
__global__ void polynomial_contract(SplineView<T, D, O, U> source,
                                    PolynomialView<T, D, O, U> target,
                                    std::size_t axis,
                                    std::size_t power_stride,
                                    const U* matrices,
                                    const T* before,
                                    T* after,
                                    std::size_t count) {
    constexpr std::size_t n = O + 1;
    const std::size_t step = static_cast<std::size_t>(gridDim.x) * blockDim.x;
    for (std::size_t i =
             static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < count;) {
        const auto& a = source.axes[axis];
        const auto cells = a.control_count - (a.periodic ? 0 : O);
        const auto cell = (i / target.axes[axis].stride) % cells;
        const auto p = (i / power_stride) % n;
        const U* matrix = matrices + cell * n * n + p;
        T sum{};
        if (axis == 0) {
            std::size_t base = 0, digits = i / n;
            for (std::size_t d = 1; d < D; ++d) {
                const auto& other = source.axes[d];
                const auto other_cells =
                    other.control_count - (other.periodic ? 0 : O);
                auto c = (i / target.axes[d].stride) % other_cells + digits % n;
                if (other.periodic) { c %= other.control_count; }
                base += c * other.stride;
                digits /= n;
            }
            for (std::size_t j = 0; j < n; ++j) {
                auto c = cell + j;
                if (a.periodic) { c %= a.control_count; }
                sum += matrix[j * n] * source.controls[base + c * a.stride];
            }
        } else {
            const auto base = i - p * power_stride;
            for (std::size_t j = 0; j < n; ++j) {
                sum += matrix[j * n] * before[base + j * power_stride];
            }
        }
        after[i] = sum;
        if (count - i <= step) { break; }
        i += step;
    }
}

inline unsigned polynomial_blocks(std::size_t count) {
    return static_cast<unsigned>(
        std::min<std::size_t>(65535, 1 + (count - 1) / 128));
}

}  // namespace detail

// Owns all coefficients and knots. Finish outstanding consumers before
// replacement or destruction, or enqueue them in generation stream order.
template <typename T, std::size_t D, std::size_t O, typename U = double>
class DevicePolynomial {
    static_assert(std::is_trivially_copyable<T>::value &&
                      std::is_trivially_copyable<U>::value,
                  "CUDA polynomials require trivially copyable elements");
    static_assert(O < std::numeric_limits<std::size_t>::max() / 2,
                  "CUDA polynomial knot padding exceeds size_t");

   public:
    using view_type = PolynomialView<T, D, O, U>;
    using spline_type = BSpline<T, D, O, U>;
    DevicePolynomial() = default;
    explicit DevicePolynomial(const spline_type& spline) { upload(spline); }
    DevicePolynomial(const DevicePolynomial&) = delete;
    DevicePolynomial& operator=(const DevicePolynomial&) = delete;
    DevicePolynomial(DevicePolynomial&&) noexcept = default;
    DevicePolynomial& operator=(DevicePolynomial&&) noexcept = default;

    view_type view() const {
        if (!coefficients_ || !view_.coefficients) {
            throw std::logic_error("CUDA polynomial has no coefficients");
        }
        return view_;
    }
    void upload(const spline_type& spline) {
        upload_impl(spline, nullptr, true);
    }
    // Keep the CPU spline alive and unmodified through stream completion.
    void upload_async(const spline_type& spline, cudaStream_t stream) {
        upload_impl(spline, stream, false);
    }

    // Enqueue conversion of compact controls and copy all knots into this
    // snapshot. Keep the input alive until the stream finishes. Repeated
    // calls reuse capacity and may be interleaved with consumers on this
    // stream. Use events to order prior consumers on other streams. Source
    // controls and knots must occupy storage distinct from this owner.
    void generate(SplineView<T, D, O, U> source,
                  cudaStream_t stream = nullptr) {
        if (!source.controls) {
            throw std::invalid_argument(
                "CUDA polynomial generation requires controls");
        }
        std::size_t last = 0;
        auto layout = layout_for([&](std::size_t d, std::size_t stride) {
            auto axis = source.axes[d];
            const auto extent = axis.control_count;
            const auto pad = axis.periodic ? 2 * O + 1 : O + 1;
            if (!axis.knots || !axis.stride || !extent ||
                (!axis.periodic && extent <= O) || axis.knot_count < extent ||
                (axis.knot_count - extent != pad &&
                 !(axis.periodic && O % 2 == 0 &&
                   axis.knot_count - extent == pad + 1)) ||
                !std::isfinite(axis.lower) || !std::isfinite(axis.upper) ||
                !(axis.upper > axis.lower) ||
                (axis.periodic && !std::isfinite(axis.upper - axis.lower))) {
                throw std::invalid_argument(
                    "Invalid CUDA polynomial source axis");
            }
            last = detail::polynomial_checked_sum(
                last, detail::checked_product(extent - 1, axis.stride));
            axis.stride = stride;
            return axis;
        });
        detail::checked_product(detail::polynomial_checked_sum(last, 1),
                                sizeof(T));
        const auto matrices = detail::checked_product(
            layout.max_cells, detail::checked_product(O + 1, O + 1));
        const auto matrix_bytes = detail::checked_product(matrices, sizeof(U));
        if (coefficients_ && layout.coefficients <= coefficient_capacity_ &&
            layout.knots <= knot_capacity_ && matrices <= matrix_capacity_ &&
            (D == 1 || intermediate_)) {
            generate_into(layout, source, stream);
            return;
        }
        DevicePolynomial next;
        next.allocate(layout);
        next.matrices_ = detail::allocate_device_buffer<U>(matrix_bytes);
        next.matrix_capacity_ = matrices;
        if constexpr (D > 1) {
            next.intermediate_ = detail::allocate_device_buffer<T>(
                layout.coefficients * sizeof(T));
        }
        next.generate_into(layout, source, stream);
        *this = std::move(next);
    }

   private:
    struct Layout {
        view_type view{};
        std::size_t coefficients = 1, knots = 0, max_cells = 0;
    };

    template <typename Describe>
    static Layout layout_for(Describe describe) {
        Layout layout;
        for (std::size_t d = 0; d < D; ++d) {
            layout.coefficients =
                detail::checked_product(layout.coefficients, O + 1);
        }
        for (std::size_t d = D; d-- > 0;) {
            auto& axis = layout.view.axes[d];
            axis = describe(d, layout.coefficients);
            const auto cells = axis.control_count - (axis.periodic ? 0 : O);
            layout.coefficients =
                detail::checked_product(layout.coefficients, cells);
            layout.knots =
                detail::polynomial_checked_sum(layout.knots, axis.knot_count);
            layout.max_cells = std::max(layout.max_cells, cells);
        }
        detail::checked_product(layout.coefficients, sizeof(T));
        detail::checked_product(layout.knots, sizeof(U));
        return layout;
    }

    void allocate(const Layout& layout) {
        coefficients_ =
            detail::allocate_device_buffer<T>(layout.coefficients * sizeof(T));
        knots_ = detail::allocate_device_buffer<U>(layout.knots * sizeof(U));
        coefficient_capacity_ = layout.coefficients;
        knot_capacity_ = layout.knots;
    }

    template <typename Source>
    void copy_knots(Layout& layout,
                    Source source,
                    cudaMemcpyKind kind,
                    cudaStream_t stream) {
        auto* dest = knots_.get();
        for (std::size_t d = 0; d < D; ++d) {
            auto& axis = layout.view.axes[d];
            detail::check_cuda(
                cudaMemcpyAsync(dest, source(d), axis.knot_count * sizeof(U),
                                kind, stream),
                "Copying CUDA polynomial knots");
            axis.knots = dest;
            dest += axis.knot_count;
        }
        layout.view.coefficients = coefficients_.get();
    }

    void generate_into(Layout& layout,
                       SplineView<T, D, O, U> source,
                       cudaStream_t stream) {
        view_ = {};
        try {
            copy_knots(
                layout, [&](std::size_t d) { return source.axes[d].knots; },
                cudaMemcpyDeviceToDevice, stream);
            const T* before = nullptr;
            std::size_t power_stride = 1;
            for (std::size_t d = 0; d < D; ++d) {
                const auto& axis = layout.view.axes[d];
                const auto cells = axis.control_count - (axis.periodic ? 0 : O);
                detail::polynomial_basis_matrices<O>
                    <<<detail::polynomial_blocks(cells), 128, 0, stream>>>(
                        axis, matrices_.get(), cells);
                detail::check_cuda(cudaGetLastError(),
                                   "Launching polynomial basis conversion");
                T* after =
                    (D - d) % 2 ? coefficients_.get() : intermediate_.get();
                detail::polynomial_contract<<<detail::polynomial_blocks(
                                                  layout.coefficients),
                                              128, 0, stream>>>(
                    source, layout.view, d, power_stride, matrices_.get(),
                    before, after, layout.coefficients);
                detail::check_cuda(cudaGetLastError(),
                                   "Launching polynomial tensor contraction");
                before = after;
                power_stride *= O + 1;
            }
        } catch (...) {
            // Queued writes can have partially replaced a reused snapshot.
            cudaStreamSynchronize(stream);
            throw;
        }
        view_ = layout.view;
    }

    void upload_impl(const spline_type& spline,
                     cudaStream_t stream,
                     bool synchronous) {
        const auto& coefs = spline.polynomial_coef();
        if (!coefs.size()) {
            throw std::invalid_argument(
                "CUDA upload requires polynomial coefficients");
        }
        auto layout = layout_for([&](std::size_t d, std::size_t stride) {
            const auto count = detail::polynomial_checked_sum(
                coefs.dim_size(d), spline.periodicity(d) ? 0 : O);
            return detail::describe_axis(spline, d, count, stride);
        });
        if (layout.coefficients != coefs.size()) {
            throw std::invalid_argument(
                "CUDA polynomial coefficient shape mismatch");
        }
        DevicePolynomial next;
        next.allocate(layout);
        try {
            next.copy_knots(
                layout, [&](std::size_t d) { return &*spline.knots_begin(d); },
                cudaMemcpyHostToDevice, stream);
            detail::check_cuda(
                cudaMemcpyAsync(next.coefficients_.get(), coefs.data(),
                                layout.coefficients * sizeof(T),
                                cudaMemcpyHostToDevice, stream),
                "Uploading CUDA polynomial coefficients");
            if (synchronous) {
                detail::check_cuda(cudaStreamSynchronize(stream),
                                   "Completing CUDA polynomial upload");
            }
        } catch (...) {
            cudaStreamSynchronize(stream);
            throw;
        }
        next.view_ = layout.view;
        *this = std::move(next);
    }

    detail::DeviceBuffer<T> coefficients_;
    detail::DeviceBuffer<U> knots_, matrices_;
    detail::DeviceBuffer<T> intermediate_;
    std::size_t coefficient_capacity_ = 0, knot_capacity_ = 0,
                matrix_capacity_ = 0;
    view_type view_{};
};

}  // namespace cuda
}  // namespace intp
#endif
