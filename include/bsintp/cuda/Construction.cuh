#ifndef INTP_CUDA_CONSTRUCTION_CUH
#define INTP_CUDA_CONSTRUCTION_CUH

#include <cuda_runtime.h>
#include <bsintp/cuda/DeviceSpline.cuh>
#include <bsintp/cuda/GeometryView.cuh>

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace intp {
namespace cuda {
namespace detail {

template <std::size_t D>
struct SampleLayout {
    std::size_t input_count = 1;
    std::size_t control_count = 1;
    std::size_t input_strides[D]{};
    bool reorder = false;
};

template <std::size_t O, typename T, typename U, std::size_t D>
bool construction_layout(const GeometryView<U, D>& geometry,
                         std::size_t fields,
                         SampleLayout<D>& layout) {
    static_assert(D > 0, "Construction requires at least one axis");
    static_assert(O < std::numeric_limits<std::size_t>::max() / 2,
                  "Spline knot padding overflows size_t");
    constexpr auto limit = std::numeric_limits<std::size_t>::max();
    for (std::size_t d = D; d-- > 0;) {
        const auto& axis = geometry.axes[d];
        const auto& factor = geometry.factors[d];
        const auto n = axis.control_count;
        const auto m = geometry.input_counts[d];
        const auto padding = axis.periodic ? 2 * O + 1 : O + 1;
        if (!axis.knots || !factor.entries || !n ||
            axis.stride != layout.control_count || factor.count != n ||
            factor.periodic != axis.periodic || factor.bandwidth >= n ||
            (!axis.periodic && n <= O) || axis.knot_count < n ||
            (axis.knot_count - n != padding &&
             !(axis.periodic && O % 2 == 0 &&
               axis.knot_count - n == padding + 1)) ||
            m < n || m - n > (axis.periodic ? 1u : 0u) ||
            layout.input_count > limit / m ||
            layout.control_count > limit / n) {
            return false;
        }
        layout.input_strides[d] = layout.input_count;
        layout.input_count *= m;
        layout.control_count *= n;
        layout.reorder |= m != n || (axis.periodic && (O / 2) % n != 0);
    }
    return fields <= limit / sizeof(T) / layout.input_count &&
           fields <= limit / sizeof(T) / layout.control_count;
}

inline unsigned construction_blocks(std::size_t count) {
    const auto needed = 1 + (count - 1) / 128;
    return static_cast<unsigned>(needed < 65535 ? needed : 65535);
}

template <std::size_t O, typename U, std::size_t D, typename T>
__global__ void normalize_samples_kernel(GeometryView<U, D> geometry,
                                         SampleLayout<D> layout,
                                         const T* samples,
                                         T* controls,
                                         std::size_t total) {
    const auto step = static_cast<std::size_t>(gridDim.x) * blockDim.x;
    auto i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    while (i < total) {
        const auto local = i % layout.control_count;
        auto source = (i / layout.control_count) * layout.input_count;
        for (std::size_t d = 0; d < D; ++d) {
            const auto& axis = geometry.axes[d];
            const auto n = axis.control_count;
            const auto shift = axis.periodic ? (O / 2) % n : 0;
            const auto dst = (local / axis.stride) % n;
            const auto src = dst >= shift ? dst - shift : n - (shift - dst);
            source += src * layout.input_strides[d];
        }
        controls[i] = samples[source];
        if (total - i <= step) { break; }
        i += step;
    }
}

// A thread solves one strided line of one field. The ordinary and corner
// bands are disjoint at each pivot, and follow the CPU substitution order.
template <typename U, typename T>
__global__ void solve_lines_kernel(FactorView<U> factor,
                                   T* controls,
                                   std::size_t stride,
                                   std::size_t lines) {
    const auto n = factor.count;
    const auto band = factor.bandwidth;
    const auto column_width = 2 * band + 1;
    const auto corner_begin = n - band;
    const U* upper_right = factor.entries + factor.main_size();
    const U* lower_left = upper_right + factor.corner_size();
    const auto step = static_cast<std::size_t>(gridDim.x) * blockDim.x;
    auto line = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    while (line < lines) {
        T* rhs = controls + (line / stride) * n * stride + line % stride;
        for (std::size_t j = 0; j < n; ++j) {
            const U* column = factor.entries + j * column_width;
            const T pivot = rhs[j * stride];
            const auto stop = j + 1 + (band < n - j - 1 ? band : n - j - 1);
            for (std::size_t i = j + 1; i < stop; ++i) {
                rhs[i * stride] -= column[band + (i - j)] * pivot;
            }
            if (factor.periodic) {
                const auto corner = corner_begin > stop ? corner_begin : stop;
                for (std::size_t i = corner; i < n; ++i) {
                    rhs[i * stride] -=
                        lower_left[j * band + (i - corner_begin)] * pivot;
                }
            }
        }
        for (std::size_t j = n; j-- > 0;) {
            const U* column = factor.entries + j * column_width;
            T pivot = rhs[j * stride];
            pivot /= column[band];
            rhs[j * stride] = pivot;
            const auto first = j < band ? 0 : j - band;
            for (std::size_t i = first; i < j; ++i) {
                rhs[i * stride] -= column[band - (j - i)] * pivot;
            }
            if (factor.periodic && j >= corner_begin) {
                for (std::size_t i = 0; i < first; ++i) {
                    rhs[i * stride] -=
                        upper_right[i * band + (j - corner_begin)] * pivot;
                }
            }
        }
        if (lines - line <= step) { break; }
        line += step;
    }
}

template <typename T, std::size_t D>
bool overlapping_samples(const T* samples,
                         const T* controls,
                         const SampleLayout<D>& layout,
                         std::size_t fields) {
    const auto input = reinterpret_cast<std::uintptr_t>(samples);
    const auto output = reinterpret_cast<std::uintptr_t>(controls);
    return input <= output
               ? output - input < fields * layout.input_count * sizeof(T)
               : input - output < fields * layout.control_count * sizeof(T);
}

template <std::size_t O, typename U, std::size_t D, typename T>
cudaError_t normalize_samples(GeometryView<U, D> geometry,
                              const T* samples,
                              T* controls,
                              std::size_t fields,
                              cudaStream_t stream) {
    if (!fields) { return cudaSuccess; }
    SampleLayout<D> layout;
    if (!samples || !controls ||
        !construction_layout<O, T>(geometry, fields, layout)) {
        return cudaErrorInvalidValue;
    }
    const auto total = fields * layout.control_count;
    if (overlapping_samples(samples, controls, layout, fields)) {
        return cudaErrorInvalidValue;
    }
    if (!layout.reorder) {
        return cudaMemcpyAsync(controls, samples, total * sizeof(T),
                               cudaMemcpyDeviceToDevice, stream);
    }
    normalize_samples_kernel<O><<<construction_blocks(total), 128, 0, stream>>>(
        geometry, layout, samples, controls, total);
    return cudaGetLastError();
}

template <std::size_t O, typename U, std::size_t D, typename T>
cudaError_t solve_axes(GeometryView<U, D> geometry,
                       T* controls,
                       std::size_t fields,
                       cudaStream_t stream) {
    if (!fields) { return cudaSuccess; }
    SampleLayout<D> layout;
    if (!controls || !construction_layout<O, T>(geometry, fields, layout)) {
        return cudaErrorInvalidValue;
    }
    for (std::size_t d = D; d-- > 0;) {
        const auto& axis = geometry.axes[d];
        const auto lines = fields * (layout.control_count / axis.control_count);
        solve_lines_kernel<<<construction_blocks(lines), 128, 0, stream>>>(
            geometry.factors[d], controls, axis.stride, lines);
        const auto status = cudaGetLastError();
        if (status != cudaSuccess) { return status; }
    }
    return cudaSuccess;
}

struct ConstructionEventFree {
    void operator()(cudaEvent_t event) const noexcept {
        cudaEventSynchronize(event);
        cudaEventDestroy(event);
    }
};

}  // namespace detail

// Input and output contain consecutive fields, each in row-major order. Input
// extents are geometry.input_counts, output extents are axes[].control_count.
// Buffers must be device-accessible and disjoint. Submit evaluation on the
// same stream, or order it with an event. Keep all inputs, outputs and geometry
// storage alive until stream completion. Zero fields consumes no buffers.
template <std::size_t O, typename T, typename U, std::size_t D>
cudaError_t construct_batch(GeometryView<U, D> geometry,
                            const T* samples,
                            T* controls,
                            std::size_t fields,
                            cudaStream_t stream = nullptr) {
    const auto copied = detail::normalize_samples<O>(geometry, samples,
                                                     controls, fields, stream);
    if (copied != cudaSuccess) { return copied; }
    const auto solved =
        detail::solve_axes<O>(geometry, controls, fields, stream);
    if (solved != cudaSuccess) {
        // A later launch can fail after an earlier one borrowed caller storage.
        cudaStreamSynchronize(stream);
    }
    return solved;
}

// Owns and reuses compact output for many fields on one CUDA device. Geometry
// and input samples are borrowed through completion. A returned field view also
// borrows the geometry's knots and this workspace's controls. Order all uses
// of old views before the next solve or destruction. Sequential solves may use
// different streams; wait_on() orders a consumer stream after the latest solve.
template <typename T, std::size_t D, std::size_t O, typename U = double>
class ConstructionWorkspace {
    static_assert(std::is_trivially_copyable<T>::value,
                  "CUDA construction requires trivially copyable field values");

   public:
    using view_type = SplineView<T, D, O, U>;
    using geometry_type = GeometryView<U, D>;

    ConstructionWorkspace() = default;
    ConstructionWorkspace(const ConstructionWorkspace&) = delete;
    ConstructionWorkspace& operator=(const ConstructionWorkspace&) = delete;
    ConstructionWorkspace(ConstructionWorkspace&&) noexcept = default;
    ConstructionWorkspace& operator=(ConstructionWorkspace&& source) noexcept {
        ConstructionWorkspace old(std::move(source));
        std::swap(geometry_, old.geometry_);
        controls_.swap(old.controls_);
        ready_.swap(old.ready_);
        std::swap(fields_, old.fields_);
        std::swap(field_size_, old.field_size_);
        std::swap(capacity_, old.capacity_);
        return *this;
    }

    void solve(geometry_type geometry,
               const T* samples,
               std::size_t fields = 1,
               cudaStream_t stream = nullptr) {
        if (!fields) {
            fields_ = 0;
            return;
        }
        detail::SampleLayout<D> layout;
        if (!samples ||
            !detail::construction_layout<O, T>(geometry, fields, layout)) {
            throw std::invalid_argument("Invalid CUDA construction inputs");
        }
        const auto count = layout.control_count * fields;
        detail::DeviceBuffer<T> next;
        if (!controls_ || count > capacity_) {
            next = detail::allocate_device_buffer<T>(count * sizeof(T));
        } else if (detail::overlapping_samples(samples, controls_.get(), layout,
                                               fields)) {
            throw std::invalid_argument(
                "CUDA construction samples overlap output");
        }
        if (!ready_) {
            cudaEvent_t event;
            detail::check_cuda(
                cudaEventCreateWithFlags(&event, cudaEventDisableTiming),
                "Creating CUDA construction event");
            ready_.reset(event);
        } else if (next) {
            // Replacing the old allocation must finish its previous writer.
            detail::check_cuda(cudaEventSynchronize(ready_.get()),
                               "Finishing CUDA construction before resizing");
        } else {
            detail::check_cuda(cudaStreamWaitEvent(stream, ready_.get(), 0),
                               "Ordering CUDA construction");
        }
        auto status = construct_batch<O>(geometry, samples,
                                         next ? next.get() : controls_.get(),
                                         fields, stream);
        if (status == cudaSuccess) {
            status = cudaEventRecord(ready_.get(), stream);
        }
        if (status != cudaSuccess) {
            cudaStreamSynchronize(stream);
            if (!next) { fields_ = 0; }
            detail::check_cuda(status, "Submitting CUDA construction");
        }
        if (next) {
            controls_ = std::move(next);
            capacity_ = count;
        }
        geometry_ = geometry;
        field_size_ = layout.control_count;
        fields_ = fields;
    }

    view_type view(std::size_t field = 0) const {
        if (!controls_ || field >= fields_) {
            throw std::out_of_range("CUDA construction field is unavailable");
        }
        view_type result{};
        result.controls = controls_.get() + field * field_size_;
        for (std::size_t d = 0; d < D; ++d) {
            result.axes[d] = geometry_.axes[d];
        }
        return result;
    }

    void wait_on(cudaStream_t stream) const {
        if (ready_) {
            detail::check_cuda(cudaStreamWaitEvent(stream, ready_.get(), 0),
                               "Waiting for CUDA construction");
        }
    }

   private:
    geometry_type geometry_{};
    detail::DeviceBuffer<T> controls_;
    std::unique_ptr<std::remove_pointer_t<cudaEvent_t>,
                    detail::ConstructionEventFree>
        ready_;
    std::size_t fields_{}, field_size_{}, capacity_{};
};

}  // namespace cuda
}  // namespace intp

#endif  // INTP_CUDA_CONSTRUCTION_CUH
