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

// Compute (a-b)/(c-d), including spans whose endpoints differ by more
// than the largest representable coordinate.
template <typename U>
INTP_DETAIL_HOST_DEVICE U interval_ratio(U a, U b, U c, U d) {
    const U num = a - b, den = c - d;
    if (std::isfinite(num) && std::isfinite(den)) { return num / den; }
    return (U{0.5} * a - U{0.5} * b) / (U{0.5} * c - U{0.5} * d);
}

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
        U t[D]{}, width[D]{};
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
                t[d] = detail::interval_ratio(x, a.knots[span],
                                              a.knots[span + 1], a.knots[span]);
                width[d] = a.knots[span + 1] - a.knots[span];
                if (!std::isfinite(width[d])) {
                    // Tag a half-width with a minus sign when the full
                    // positive width is larger than U can represent.
                    width[d] =
                        U{0.5} * a.knots[span] - U{0.5} * a.knots[span + 1];
                }
                if (d > 0) { power_stride *= O + 1; }
            }
        }
        if constexpr (O == 0) { return coefficients[offset]; }
        return horner<D - 1>(coefficients + offset, power_stride, orders, t,
                             width);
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
                                     const U (&t)[D],
                                     const U (&width)[D]) const {
        const auto r = orders ? orders[d] : 0;
        T sum{};
        for (std::size_t p = O + 1; p-- > r;) {
            T term;
            if constexpr (d == 0) {
                term = block[p];
            } else {
                term = horner<d - 1>(block + p * stride, stride / (O + 1),
                                     orders, t, width);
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
        for (std::size_t j = 0; j < r; ++j) {
            if constexpr (std::is_arithmetic<T>::value) {
                if (width[d] < U{}) {
                    sum = (sum / -width[d]) * U{0.5};
                } else {
                    sum /= width[d];
                }
            } else {
                const U factor =
                    width[d] < U{} ? U{-0.5} / width[d] : U{1} / width[d];
                if (std::isfinite(factor)) {
                    sum = factor * sum;
                } else {
                    // Split an overflowing reciprocal across two finite
                    // multiplications for vector types without division.
                    const U s = std::numeric_limits<U>::max();
                    sum = (U{1} / (width[d] * s)) * (s * sum);
                }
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
    detail::DeviceBuffer<U> knots_;
    view_type view_{};
};

}  // namespace cuda
}  // namespace intp
#endif
