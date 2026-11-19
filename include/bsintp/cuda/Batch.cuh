#ifndef INTP_CUDA_BATCH_CUH
#define INTP_CUDA_BATCH_CUH

#include <cuda_runtime.h>
#include <bsintp/cuda/SplineView.cuh>

#include <cstddef>
#include <limits>
#include <type_traits>

namespace intp {
namespace cuda {
namespace detail {

template <bool Derivatives, typename View, typename U, typename T>
__global__ void evaluate_batch_kernel(View view,
                                      const U* coordinates,
                                      const std::size_t* orders,
                                      T* output,
                                      std::size_t count) {
    std::size_t i =
        static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= count) { return; }
    const auto stride = static_cast<std::size_t>(gridDim.x) * blockDim.x;
    for (;;) {
        const auto offset = i * View::dimensions;
        if constexpr (Derivatives) {
            output[i] = view.derivative(coordinates + offset, orders + offset);
        } else {
            output[i] = view.value(coordinates + offset);
        }
        if (count - i <= stride) { return; }
        i += stride;
    }
}

template <typename View, typename U, typename T>
cudaError_t launch_batch(View view,
                         const U* coordinates,
                         const std::size_t* orders,
                         T* output,
                         std::size_t count,
                         cudaStream_t stream) {
    if (!count) { return cudaSuccess; }
    constexpr auto D = View::dimensions;
    const auto max_size = std::numeric_limits<std::size_t>::max();
    if (!coordinates || !output || !view.data() ||
        count > max_size / D / sizeof(U) || count > max_size / sizeof(T) ||
        (orders && count > max_size / D / sizeof(std::size_t))) {
        return cudaErrorInvalidValue;
    }
    for (const auto& axis : view.axes) {
        if (!axis.knots) { return cudaErrorInvalidValue; }
    }
    constexpr unsigned threads = 128;
    // A bounded grid also handles batches whose thread count exceeds the
    // CUDA launch dimensions. Remaining queries use grid-stride iteration.
    const auto needed = 1 + (count - 1) / threads;
    const unsigned blocks =
        static_cast<unsigned>(needed < 65535 ? needed : 65535);
    if (orders) {
        evaluate_batch_kernel<true><<<blocks, threads, 0, stream>>>(
            view, coordinates, orders, output, count);
    } else {
        evaluate_batch_kernel<false><<<blocks, threads, 0, stream>>>(
            view, coordinates, nullptr, output, count);
    }
    return cudaGetLastError();
}

}  // namespace detail

// Enqueue unchecked evaluation at count finite query points. coordinates has
// D contiguous entries per query, and output has one T per query. Keep the
// view's backing storage and all input and output buffers alive until stream
// completes. Buffers must be device-accessible, and output cannot overlap an
// input. A successful return reports launch submission; stream completion
// reports asynchronous errors. An empty batch accepts null buffers.
template <typename T, std::size_t D, std::size_t O, typename U>
cudaError_t evaluate_batch(SplineView<T, D, O, U> view,
                           std::add_pointer_t<const U> coordinates,
                           std::add_pointer_t<T> output,
                           std::size_t count,
                           cudaStream_t stream = nullptr) {
    return detail::launch_batch(view, coordinates, nullptr, output, count,
                                stream);
}

// The same layout and lifetime rules apply to derivatives. orders contains D
// derivative orders per query in the same axis order as coordinates.
template <typename T, std::size_t D, std::size_t O, typename U>
cudaError_t derivative_batch(SplineView<T, D, O, U> view,
                             std::add_pointer_t<const U> coordinates,
                             const std::size_t* orders,
                             std::add_pointer_t<T> output,
                             std::size_t count,
                             cudaStream_t stream = nullptr) {
    if (count && !orders) { return cudaErrorInvalidValue; }
    return detail::launch_batch(view, coordinates, orders, output, count,
                                stream);
}

}  // namespace cuda
}  // namespace intp

#endif  // INTP_CUDA_BATCH_CUH
