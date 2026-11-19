#ifndef INTP_CUDA_DEVICE_SPLINE
#define INTP_CUDA_DEVICE_SPLINE

#include <cuda_runtime_api.h>
#include <bsintp/BSpline.hpp>
#include <bsintp/cuda/SplineView.cuh>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

namespace intp {
namespace cuda {

namespace detail {

inline void check_cuda(cudaError_t status, const char* operation) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " +
                                 cudaGetErrorString(status));
    }
}

inline std::size_t checked_product(std::size_t a, std::size_t b) {
    if (b && a > std::numeric_limits<std::size_t>::max() / b) {
        throw std::length_error("CUDA spline extent or byte count overflows");
    }
    return a * b;
}

struct DeviceFree {
    template <typename V>
    void operator()(V* ptr) const noexcept {
        cudaFree(ptr);
    }
};

template <typename V>
using DeviceBuffer = std::unique_ptr<V, DeviceFree>;

template <typename V>
DeviceBuffer<V> allocate_device_buffer(std::size_t bytes) {
    void* address = nullptr;
    check_cuda(cudaMalloc(&address, bytes), "Allocating CUDA spline storage");
    DeviceBuffer<V> result(static_cast<V*>(address));
    if (reinterpret_cast<std::uintptr_t>(address) % alignof(V) != 0) {
        throw std::runtime_error(
            "CUDA allocation does not meet type alignment");
    }
    return result;
}

template <typename T, std::size_t D, std::size_t O, typename U>
AxisView<U> describe_axis(const BSpline<T, D, O, U>& spline,
                          std::size_t d,
                          std::size_t count,
                          std::size_t stride) {
    const auto knots = spline.knots_num(d);
    const auto periodic = spline.periodicity(d);
    const auto padding = periodic ? 2 * O + 1 : O + 1;
    if (!count || (!periodic && count <= O) || knots < count ||
        (knots - count != padding &&
         !(periodic && O % 2 == 0 && knots - count == padding + 1))) {
        throw std::invalid_argument("CUDA spline knot/control shape mismatch");
    }
    const auto first = spline.knots_begin(d);
    for (auto it = first; it != spline.knots_end(d); ++it) {
        if (!std::isfinite(*it) || (it != first && *it < *(it - 1))) {
            throw std::invalid_argument(
                "CUDA spline knots must be finite and ordered");
        }
    }
    const auto& bounds = spline.range(d);
    const auto end = periodic ? count + O : count;
    if (bounds.first != first[O] || bounds.second != first[end] ||
        !(first[O] < first[O + 1]) || !(first[end - 1] < first[end]) ||
        (periodic && !std::isfinite(bounds.second - bounds.first))) {
        throw std::invalid_argument("Invalid CUDA spline axis range");
    }
    return {nullptr,      knots,         count,   stride,
            bounds.first, bounds.second, periodic};
}

}  // namespace detail

template <typename T, std::size_t D, std::size_t O, typename U>
class PendingSplineUpload;

// An owning snapshot on the current CUDA device. Finish kernels borrowing
// its views before replacing or destroying it. Moving transfers those views'
// storage to the new owner.
template <typename T, std::size_t D, std::size_t O, typename U = double>
class DeviceSpline {
    static_assert(D > 0, "A CUDA spline needs a positive dimension");
    static_assert(O < std::numeric_limits<std::size_t>::max() / 2,
                  "CUDA spline knot padding exceeds size_t");
    static_assert(std::is_trivially_copyable<T>::value &&
                      std::is_trivially_copyable<U>::value,
                  "CUDA spline snapshots require trivially copyable elements");

   public:
    using view_type = SplineView<T, D, O, U>;
    using spline_type = BSpline<T, D, O, U>;

    DeviceSpline() = default;
    explicit DeviceSpline(const spline_type& spline) { upload(spline); }

    DeviceSpline(const DeviceSpline&) = delete;
    DeviceSpline& operator=(const DeviceSpline&) = delete;
    DeviceSpline(DeviceSpline&&) noexcept = default;
    DeviceSpline& operator=(DeviceSpline&&) noexcept = default;

    view_type view() const {
        if (!controls_) {
            throw std::logic_error("CUDA spline has no uploaded controls");
        }
        return view_;
    }

    // A failed upload preserves the previous snapshot and borrowed views.
    void upload(const spline_type& spline) {
        DeviceSpline next = allocate_snapshot(spline);
        const auto& controls = spline.control_points();
        detail::check_cuda(
            cudaMemcpy(next.controls_.get(), controls.data(),
                       controls.size() * sizeof(T), cudaMemcpyHostToDevice),
            "Uploading CUDA spline controls");
        U* dest = next.knots_.get();
        for (std::size_t d = 0; d < D; ++d) {
            const auto count = next.view_.axes[d].knot_count;
            detail::check_cuda(
                cudaMemcpy(dest, &*spline.knots_begin(d), count * sizeof(U),
                           cudaMemcpyHostToDevice),
                "Uploading CUDA spline knots");
            dest += count;
        }
        detail::check_cuda(cudaStreamSynchronize(nullptr),
                           "Completing CUDA spline upload");
        *this = std::move(next);
    }

   private:
    friend class PendingSplineUpload<T, D, O, U>;

    static DeviceSpline allocate_snapshot(const spline_type& spline) {
#ifdef INTP_CELL_LAYOUT
        (void)spline;
        throw std::invalid_argument("CUDA upload requires row-layout controls");
#else
        const auto& controls = spline.control_points();
        if (!controls.size()) {
            throw std::invalid_argument("CUDA upload requires stored controls");
        }
        DeviceSpline next;
        std::size_t control_count = 1;
        std::size_t knot_count = 0;
        for (std::size_t d = D; d-- > 0;) {
            auto& axis = next.view_.axes[d];
            axis = detail::describe_axis(spline, d, controls.dim_size(d),
                                         control_count);
            control_count =
                detail::checked_product(control_count, axis.control_count);
            if (axis.knot_count >
                std::numeric_limits<std::size_t>::max() - knot_count) {
                throw std::length_error("CUDA spline knot count overflows");
            }
            knot_count += axis.knot_count;
        }
        if (control_count != controls.size()) {
            throw std::invalid_argument("CUDA spline control shape mismatch");
        }
        const auto control_bytes =
            detail::checked_product(control_count, sizeof(T));
        const auto knot_bytes = detail::checked_product(knot_count, sizeof(U));
        next.controls_ = detail::allocate_device_buffer<T>(control_bytes);
        next.knots_ = detail::allocate_device_buffer<U>(knot_bytes);

        next.view_.controls = next.controls_.get();
        U* dest = next.knots_.get();
        for (auto& axis : next.view_.axes) {
            axis.knots = dest;
            dest += axis.knot_count;
        }
        return next;
#endif
    }

    detail::DeviceBuffer<T> controls_;
    detail::DeviceBuffer<U> knots_;
    view_type view_{};
};

}  // namespace cuda
}  // namespace intp

#endif  // INTP_CUDA_DEVICE_SPLINE
