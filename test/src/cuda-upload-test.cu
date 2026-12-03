#include <cuda_runtime.h>

#include <cmath>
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

#include <bsintp/Interpolation.hpp>
#include <bsintp/cuda/Polynomial.cuh>
#include <bsintp/cuda/PreparedQuery.cuh>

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

__global__ void sample_uniform(
    intp::cuda::SplineView<float, 1, 3, float> view,
    intp::cuda::PolynomialView<float, 1, 3, float> poly,
    float* results) {
    const auto i = threadIdx.x;
    const float x = 100000000.f + 8.f * i;
    const std::size_t order = 1;
    results[4 * i] = view.value(&x);
    results[4 * i + 1] = intp::cuda::value_and_derivatives(view, &x, &order, 1,
                                                           results + 4 * i + 2);
    results[4 * i + 3] = poly.value(&x);
}

static void check_uniform_upload(cudaStream_t stream) {
    std::vector<float> values(21);
    for (unsigned i = 0; i < values.size(); ++i) { values[i] = float(i * i); }
    intp::InterpolationFunction1D<3, float, float> field(
        std::make_pair(100000000.f, 100000256.f),
        intp::util::get_range(values));
    const auto owner =
        intp::cuda::upload_async(field.spline(), stream).finish();
    intp::cuda::DevicePolynomial<float, 1, 3, float> poly;
    poly.generate(owner.view(), stream);
    constexpr unsigned points = 33;
    auto device = intp::cuda::detail::allocate_device_buffer<float>(
        4 * points * sizeof(float));
    sample_uniform<<<1, points, 0, stream>>>(owner.view(), poly.view(),
                                             device.get());
    check(cudaGetLastError());
    float result[4 * points];
    check(cudaMemcpyAsync(result, device.get(), sizeof(result),
                          cudaMemcpyDeviceToHost, stream));
    check(cudaStreamSynchronize(stream));
    auto cpu_polynomial = field;
    cpu_polynomial.generate_polynomial_form();
    for (unsigned i = 0; i < points; ++i) {
        const float x = 100000000.f + 8.f * i;
        const auto value = field(x);
        const auto derivative = field.derivative({{x}}, 1);
        const auto near = [](float a, float b) {
            return std::abs(a - b) <= .00002f * (1.f + std::abs(b));
        };
        if (!near(result[4 * i], value) || !near(result[4 * i + 1], value) ||
            !near(result[4 * i + 2], derivative) ||
            !near(result[4 * i + 3], value) ||
            !near(cpu_polynomial(x), value)) {
            throw std::runtime_error(
                "Uniform compact upload changed the field");
        }
    }
}

int main() {
    try {
        cudaStream_t producer, consumer;
        check(cudaStreamCreateWithFlags(&producer, cudaStreamNonBlocking));
        check(cudaStreamCreateWithFlags(&consumer, cudaStreamNonBlocking));
        check_uniform_upload(producer);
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
