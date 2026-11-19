#ifndef INTP_DETAIL_BASIS_HPP
#define INTP_DETAIL_BASIS_HPP

#include <cstddef>

#if defined(__CUDACC__) || defined(__CUDA__)
#define INTP_DETAIL_HOST_DEVICE __host__ __device__
#else
#define INTP_DETAIL_HOST_DEVICE
#endif

namespace intp {
namespace detail {

// The active knot span starts at seg_idx_iter. Build the order+1 basis
// weights, differentiating order-spline_order times. Call with zeroed storage.
// Iter may be a host random-access iterator or a pointer into device memory.
template <std::size_t order, typename Iter, typename U>
INTP_DETAIL_HOST_DEVICE
#if __cplusplus >= 201402L
    constexpr
#endif
    void basis_weights(Iter seg_idx_iter,
                       U x,
                       std::size_t spline_order,
                       U* weights) {
    weights[order] = 1;

    for (std::size_t i = 1; i <= spline_order; ++i) {
        // Each iteration will expand buffer zone by one, from back
        // to front.
        const std::size_t idx_begin = order - i;
        for (std::size_t j = 0; j <= i; ++j) {
            const auto left_iter =
                seg_idx_iter - static_cast<std::ptrdiff_t>(i - j);
            const auto right_iter =
                seg_idx_iter + static_cast<std::ptrdiff_t>(j + 1);
            weights[idx_begin + j] =
                (j == 0 ? 0
                        : weights[idx_begin + j] * (x - *left_iter) /
                              (*(right_iter - 1) - *left_iter)) +
                (idx_begin + j == order
                     ? 0
                     : weights[idx_begin + j + 1] * (*right_iter - x) /
                           (*right_iter - *(left_iter + 1)));
        }
    }

    // derivative needs (order - spline_order) iteration
    for (std::size_t i = spline_order + 1; i <= order; ++i) {
        const std::size_t idx_begin = order - i;
        for (std::size_t j = 0; j <= i; ++j) {
            const auto left_iter =
                seg_idx_iter - static_cast<std::ptrdiff_t>(i - j);
            const auto right_iter =
                seg_idx_iter + static_cast<std::ptrdiff_t>(j + 1);
            weights[idx_begin + j] =
                static_cast<U>(i) *
                ((j == 0 ? U{}
                         : weights[idx_begin + j] /
                               (*(right_iter - 1) - *left_iter)) -
                 (idx_begin + j == order
                      ? U{}
                      : weights[idx_begin + j + 1] /
                            (*right_iter - *(left_iter + 1))));
        }
    }
}

}  // namespace detail
}  // namespace intp

#endif
