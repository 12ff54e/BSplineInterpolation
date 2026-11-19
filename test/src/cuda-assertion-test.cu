// Choose NDEBUG independently of the CMake build configuration.
#undef NDEBUG
#ifdef INTP_TEST_NDEBUG
#define NDEBUG
#endif
#include <cuda_runtime.h>
#include <bsintp/Assert.hpp>
#include <cstdio>
#include <string>

[[maybe_unused]] static std::string host_message() {
    return "device must discard this expression";
}

__global__ void check_assertion(int* calls, bool pass) {
    INTP_ASSERT((++*calls, pass), host_message());
#ifndef INTP_ENABLE_ASSERT
    INTP_ASSERT(undefined_condition, undefined_message);
#endif
}

int main() {
    int* calls = nullptr;
    if (cudaMallocManaged(&calls, sizeof(int)) != cudaSuccess) { return 1; }
    *calls = 0;
    check_assertion<<<1, 1>>>(calls, true);
    if (cudaGetLastError() != cudaSuccess ||
        cudaDeviceSynchronize() != cudaSuccess) {
        return 2;
    }
#ifdef INTP_ENABLE_ASSERT
    if (*calls != 1) { return 3; }
#else
    if (*calls != 0) { return 3; }
#endif
    check_assertion<<<1, 1>>>(calls, false);
    if (cudaGetLastError() != cudaSuccess) { return 4; }
    const auto status = cudaDeviceSynchronize();
#ifdef INTP_ENABLE_ASSERT
    // A deliberate trap ends this test's CUDA context. No other tests
    // or kernels run in this process afterwards.
    if (status == cudaErrorIllegalInstruction ||
        status == cudaErrorLaunchFailure) {
        return 0;
    }
    std::fprintf(stderr, "Unexpected device assertion status: %s\n",
                 cudaGetErrorString(status));
    return 5;
#else
    if (status != cudaSuccess || *calls != 0) { return 5; }
    return cudaFree(calls) == cudaSuccess ? 0 : 6;
#endif
}
