#ifndef INTP_CUDA_ASYNC_UPLOAD_CUH
#define INTP_CUDA_ASYNC_UPLOAD_CUH

#include <bsintp/cuda/DeviceSpline.cuh>
#include <cstring>

namespace intp {
namespace cuda {

// Owns the pinned staging memory, device snapshot and completion event of
// one upload. The CPU source may be changed or destroyed after construction.
template <typename T, std::size_t D, std::size_t O, typename U = double>
class PendingSplineUpload {
   public:
    using owner_type = DeviceSpline<T, D, O, U>;
    using view_type = typename owner_type::view_type;

    PendingSplineUpload(const typename owner_type::spline_type& spline,
                        cudaStream_t stream)
        : state_(new State) {
        auto& s = *state_;
        s.snapshot = owner_type::allocate_snapshot(spline);
        const auto& controls = spline.control_points();
        const auto control_bytes = controls.size() * sizeof(T);
        std::size_t knot_bytes = 0;
        for (const auto& axis : s.snapshot.view_.axes) {
            knot_bytes += axis.knot_count * sizeof(U);
        }
        if (knot_bytes >
            std::numeric_limits<std::size_t>::max() - control_bytes) {
            throw std::length_error("CUDA upload staging size overflows");
        }
        detail::check_cuda(
            cudaMallocHost(&s.staging, control_bytes + knot_bytes),
            "Allocating pinned spline staging memory");
        auto* staged_knots =
            static_cast<unsigned char*>(s.staging) + control_bytes;
        std::memcpy(s.staging, controls.data(), control_bytes);
        auto* out = staged_knots;
        for (std::size_t d = 0; d < D; ++d) {
            const auto bytes = s.snapshot.view_.axes[d].knot_count * sizeof(U);
            std::memcpy(out, &*spline.knots_begin(d), bytes);
            out += bytes;
        }
        detail::check_cuda(
            cudaEventCreateWithFlags(&s.ready, cudaEventDisableTiming),
            "Creating spline upload event");
        try {
            detail::check_cuda(
                cudaMemcpyAsync(s.snapshot.controls_.get(), s.staging,
                                control_bytes, cudaMemcpyHostToDevice, stream),
                "Enqueuing spline controls");
            detail::check_cuda(
                cudaMemcpyAsync(s.snapshot.knots_.get(), staged_knots,
                                knot_bytes, cudaMemcpyHostToDevice, stream),
                "Enqueuing spline knots");
            detail::check_cuda(cudaEventRecord(s.ready, stream),
                               "Recording spline upload");
            s.recorded = true;
        } catch (...) {
            // A preceding copy can still own the staging buffer after a
            // later enqueue fails. Unwind only after that stream is done.
            cudaStreamSynchronize(stream);
            throw;
        }
    }

    PendingSplineUpload(PendingSplineUpload&&) noexcept = default;
    PendingSplineUpload& operator=(PendingSplineUpload&&) noexcept = default;

    // The consumer stream waits for the copies. Keep the snapshot alive
    // until all kernels which borrow this view have completed.
    view_type view_on(cudaStream_t consumer) const {
        const auto& s = state();
        detail::check_cuda(cudaStreamWaitEvent(consumer, s.ready, 0),
                           "Waiting for spline upload on consumer stream");
        return s.snapshot.view();
    }

    // Wait only for this transfer and release its staging memory. The returned
    // owner takes over all views previously borrowed through view_on().
    owner_type finish() {
        auto& s = state();
        detail::check_cuda(cudaEventSynchronize(s.ready),
                           "Completing spline upload");
        s.recorded = false;
        auto result = std::move(s.snapshot);
        state_.reset();
        return result;
    }

   private:
    struct State {
        owner_type snapshot;
        void* staging = nullptr;
        cudaEvent_t ready = nullptr;
        bool recorded = false;
        ~State() {
            if (recorded) { cudaEventSynchronize(ready); }
            if (ready) { cudaEventDestroy(ready); }
            if (staging) { cudaFreeHost(staging); }
        }
    };

    State& state() const {
        if (!state_) {
            throw std::logic_error("CUDA spline upload has been consumed");
        }
        return *state_;
    }
    std::unique_ptr<State> state_;
};

template <typename T, std::size_t D, std::size_t O, typename U>
PendingSplineUpload<T, D, O, U> upload_async(const BSpline<T, D, O, U>& spline,
                                             cudaStream_t stream = nullptr) {
    return PendingSplineUpload<T, D, O, U>(spline, stream);
}

}  // namespace cuda
}  // namespace intp

#endif
