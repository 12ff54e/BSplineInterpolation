#ifndef INTP_CUDA_DEVICE_GEOMETRY_CUH
#define INTP_CUDA_DEVICE_GEOMETRY_CUH

#include <bsintp/Interpolation.hpp>
#include <bsintp/cuda/DeviceSpline.cuh>
#include <bsintp/cuda/GeometryView.cuh>

#include <array>

namespace intp {
namespace cuda {
namespace detail {

inline std::size_t geometry_sum(std::size_t a, std::size_t b) {
    if (b > std::numeric_limits<std::size_t>::max() - a) {
        throw std::length_error("CUDA geometry count overflow");
    }
    return a + b;
}

}  // namespace detail

// A reusable geometry on the current device. Upload and build are synchronous
// with respect to the selected stream. Views borrow storage across moves.
// Complete work using the old geometry before replacing or destroying it.
template <std::size_t D, std::size_t O, typename U = double>
class DeviceGeometry {
    static_assert(D > 0 && O < std::numeric_limits<std::size_t>::max() / 2,
                  "Invalid geometry dimension or knot padding");

   public:
    using view_type = GeometryView<U, D>;
    using axes_type = std::array<GeometryAxis<U>, D>;

    DeviceGeometry() = default;
    DeviceGeometry(const DeviceGeometry&) = delete;
    DeviceGeometry& operator=(const DeviceGeometry&) = delete;
    DeviceGeometry(DeviceGeometry&&) noexcept = default;
    DeviceGeometry& operator=(DeviceGeometry&&) noexcept = default;

    template <typename T>
    explicit DeviceGeometry(
        const InterpolationFunctionTemplate<T, D, O, U>& host,
        cudaStream_t stream = nullptr) {
        upload(host, stream);
    }
    explicit DeviceGeometry(const axes_type& inputs,
                            cudaStream_t stream = nullptr) {
        build(inputs, stream);
    }
    view_type view() const {
        if (!knots_[0]) { throw std::logic_error("CUDA geometry is empty"); }
        return view_;
    }

    // Copy the already factored CPU systems, including their actual knots and
    // both periodic corner bands. The host geometry can be released on return.
    template <typename T>
    void upload(const InterpolationFunctionTemplate<T, D, O, U>& host,
                cudaStream_t stream = nullptr) {
        const auto& spline = host.geometry_spline();
        DeviceGeometry next;
        axes_type inputs{};
        for (std::size_t d = 0; d < D; ++d) {
            host.visit_factors(d, [&](const auto& matrix) {
                auto n = matrix.dim();
                const bool periodic = spline.periodicity(d);
#ifndef INTP_PERIODIC_NO_DUMMY_POINT
                if (periodic) { n = detail::geometry_sum(n, 1); }
#endif
                inputs[d] = GeometryAxis<U>::uniform(n, U{}, U{}, periodic);
            });
        }
        next.prepare(inputs);
        try {
            for (std::size_t d = 0; d < D; ++d) {
                auto& axis = next.view_.axes[d];
                const auto& bounds = spline.range(d);
                axis.lower = bounds.first;
                axis.upper = bounds.second;
                if (axis.knot_count != spline.knots_num(d) ||
                    !std::isfinite(axis.lower) || !std::isfinite(axis.upper) ||
                    !(axis.lower < axis.upper) ||
                    (axis.periodic &&
                     !std::isfinite(axis.upper - axis.lower))) {
                    throw std::invalid_argument("Invalid host spline geometry");
                }
                next.copy_block(next.knots_[d].get(), &*spline.knots_begin(d),
                                axis.knot_count, stream);
                host.visit_factors(d, [&](const auto& matrix) {
                    const auto f = next.view_.factors[d];
                    auto* target = next.factors_[d].get();
                    if (matrix.lower_band_width() != f.bandwidth ||
                        matrix.upper_band_width() != f.bandwidth) {
                        throw std::invalid_argument(
                            "Incompatible interpolation factors");
                    }
                    for (std::size_t i = 0; i < f.count; ++i) {
                        if (matrix(i, i) == U{}) {
                            throw std::invalid_argument(
                                "Zero interpolation pivot");
                        }
                    }
                    next.copy_block(target, matrix.band_data(), f.main_size(),
                                    stream);
                    if constexpr (std::is_same<typename std::decay<
                                                   decltype(matrix)>::type,
                                               ExtendedBandMatrix<U>>::value) {
                        next.copy_block(target + f.main_size(),
                                        matrix.right_corner_data(),
                                        f.corner_size(), stream);
                        next.copy_block(
                            target + f.main_size() + f.corner_size(),
                            matrix.bottom_corner_data(), f.corner_size(),
                            stream);
                    }
                });
            }
            detail::check_cuda(cudaStreamSynchronize(stream),
                               "Finishing geometry upload");
        } catch (...) {
            cudaStreamSynchronize(stream);
            throw;
        }
        *this = std::move(next);
    }

    void build(const axes_type& inputs, cudaStream_t stream = nullptr);

   private:
    using Buffer = detail::DeviceBuffer<U>;
    std::array<Buffer, D> knots_, factors_;
    view_type view_{};

    static void copy_block(U* dest,
                           const U* src,
                           std::size_t n,
                           cudaStream_t stream) {
        if (!n) { return; }
        for (std::size_t i = 0; i < n; ++i) {
            if (!std::isfinite(src[i])) {
                throw std::invalid_argument("Nonfinite host spline geometry");
            }
        }
        detail::check_cuda(cudaMemcpyAsync(dest, src, n * sizeof(U),
                                           cudaMemcpyHostToDevice, stream),
                           "Copying host geometry");
    }

    void prepare(const axes_type& inputs) {
        std::size_t stride = 1, input_size = 1;
        for (std::size_t d = D; d-- > 0;) {
            const auto& input = inputs[d];
            auto count = input.input_count;
            view_.input_counts[d] = count;
            input_size = detail::checked_product(input_size, count);
#ifndef INTP_PERIODIC_NO_DUMMY_POINT
            if (input.periodic && count) { --count; }
#endif
            if (!count || (!input.periodic && (count <= O || count < 2))) {
                throw std::invalid_argument(
                    "Too few input samples for CUDA geometry");
            }
            const auto padding = input.periodic ? 2 * O + 2 - O % 2 : O + 1;
            auto& a = view_.axes[d];
            a = {nullptr,       detail::geometry_sum(count, padding),
                 count,         stride,
                 U{},           U{},
                 input.periodic};
            stride = detail::checked_product(stride, count);
            const auto width = input.periodic ? std::min(O / 2, count - 1)
                               : O == 0       ? 0
                                              : O - 1;
            auto& f = view_.factors[d];
            f = {nullptr, count, width, input.periodic};
            const auto main = detail::checked_product(count, 2 * width + 1);
            const auto corner = input.periodic ? detail::checked_product(
                                                     count - width - 1, width)
                                               : 0;
            const auto total =
                detail::geometry_sum(main, detail::checked_product(2, corner));
            factors_[d] = detail::allocate_device_buffer<U>(
                detail::checked_product(total, sizeof(U)));
            knots_[d] = detail::allocate_device_buffer<U>(
                detail::checked_product(a.knot_count, sizeof(U)));
            a.knots = knots_[d].get();
            f.entries = factors_[d].get();
        }
    }
};

}  // namespace cuda
}  // namespace intp

#endif
