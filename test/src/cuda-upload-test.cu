#include <cuda_runtime.h>

#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <utility>
#include <vector>

// Inject a failure after one real copy to exercise cleanup of in-flight work.
namespace {
enum class Failure { none, allocation, second_copy, event };
Failure failure = Failure::none;
unsigned copies = 0;
cudaError_t test_malloc_host(void** ptr, std::size_t size) {
    if (failure == Failure::allocation) { return cudaErrorMemoryAllocation; }
    return cudaMallocHost(ptr, size);
}
cudaError_t test_copy(void* dst,
                      const void* src,
                      std::size_t n,
                      cudaMemcpyKind kind,
                      cudaStream_t stream) {
    if (++copies == 2 && failure == Failure::second_copy) {
        return cudaErrorInvalidValue;
    }
    return cudaMemcpyAsync(dst, src, n, kind, stream);
}
cudaError_t test_record(cudaEvent_t event, cudaStream_t stream) {
    if (failure == Failure::event) { return cudaErrorInvalidResourceHandle; }
    return cudaEventRecord(event, stream);
}
}  // namespace
#define cudaMallocHost test_malloc_host
#define cudaMemcpyAsync test_copy
#define cudaEventRecord test_record
#include <bsintp/cuda/AsyncUpload.cuh>
#undef cudaEventRecord
#undef cudaMemcpyAsync
#undef cudaMallocHost

using Spline = intp::BSpline<double, 1, 1>;
static Spline make_spline(double intercept) {
    Spline::ControlPointContainer controls(2);
    controls(0) = intercept;
    controls(1) = intercept + 4;
    const std::vector<double> knots{0., 0., 1., 1.};
    return Spline(std::move(controls), intp::util::get_range(knots));
}
__global__ void sample(intp::cuda::SplineView<double, 1, 1> v, double* result) {
    const double x = .25;
    *result = v.value(&x);
}
static void check(cudaError_t status) {
    if (status != cudaSuccess) {
        throw std::runtime_error(cudaGetErrorString(status));
    }
}

int main() {
    try {
        cudaStream_t producer, consumer;
        check(cudaStreamCreateWithFlags(&producer, cudaStreamNonBlocking));
        check(cudaStreamCreateWithFlags(&consumer, cudaStreamNonBlocking));
        double* result = nullptr;
        check(cudaMallocManaged(&result, sizeof(double)));
        {
            // A temporary source is destroyed before the first kernel launch.
            auto pending = intp::cuda::upload_async(make_spline(3), producer);
            auto moved = std::move(pending);
            bool rejected = false;
            try {
                (void)pending.finish();
            } catch (const std::logic_error&) { rejected = true; }
            if (!rejected) { return 1; }
            sample<<<1, 1, 0, consumer>>>(moved.view_on(consumer), result);
            check(cudaGetLastError());
            auto owner = moved.finish();
            check(cudaStreamSynchronize(consumer));
            if (*result != 4.) { return 2; }
            const auto old_controls = owner.view().controls;
            for (const auto fault :
                 {Failure::allocation, Failure::second_copy, Failure::event}) {
                failure = fault;
                copies = 0;
                bool failed = false;
                try {
                    owner = intp::cuda::upload_async(make_spline(9), producer)
                                .finish();
                } catch (const std::runtime_error&) { failed = true; }
                if (!failed || old_controls != owner.view().controls) {
                    return 3;
                }
            }
            failure = Failure::none;
            owner = intp::cuda::upload_async(make_spline(9), producer).finish();
            sample<<<1, 1, 0, consumer>>>(owner.view(), result);
            check(cudaGetLastError());
            check(cudaStreamSynchronize(consumer));
            if (*result != 10.) { return 4; }
            // Discard an in-flight upload without leaking pinned storage.
            (void)intp::cuda::upload_async(make_spline(17), producer);
        }
        check(cudaFree(result));
        check(cudaStreamDestroy(consumer));
        check(cudaStreamDestroy(producer));
    } catch (const std::exception& error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 5;
    }
}
