#ifndef INTP_DETAIL_BASIS_HPP
#define INTP_DETAIL_BASIS_HPP

#include <cmath>
#include <cstddef>

#if defined(__CUDACC__) || defined(__CUDA__)
#define INTP_DETAIL_HOST_DEVICE __host__ __device__
#else
#define INTP_DETAIL_HOST_DEVICE
#endif

namespace intp {
namespace detail {

// Wrap a finite coordinate into a periodic axis with finite positive width.
template <typename U>
INTP_DETAIL_HOST_DEVICE U wrap_periodic(U x, U lower, U upper) {
    // Coordinates in [lower, upper) are already canonical. Subtracting and
    // re-adding a distant lower bound can round an interior query across a
    // knot.
    if (x >= lower && x < upper) { return x; }
    const U period = upper - lower;
    U delta = x - lower;
    if (!std::isfinite(delta)) {
        // A finite query can be more than the largest finite U from the
        // lower bound. Reduce both operands before subtracting them.
        U left = std::fmod(lower, period);
        U query = std::fmod(x, period);
        if (left < U{}) { left += period; }
        if (query < U{}) { query += period; }
        delta = query - left;
    }
    const U remainder =
        delta >= U{} && delta < period ? delta : std::fmod(delta, period);
    U wrapped = lower + remainder;
    // fmod returns negative zero at a negative whole period. Keep the
    // established addition order at that seam before clamping to upper.
    if (delta < U{}) {
        wrapped = std::isfinite(wrapped) ? wrapped + period
                                         : lower + (remainder + period);
    }
    return wrapped >= upper ? lower : wrapped;
}

// The active knot span starts at seg_idx_iter. Build the order+1 basis
// weights, differentiating order-spline_order times. Call with zeroed storage.
template <std::size_t order, typename Knot, typename U>
INTP_DETAIL_HOST_DEVICE
#if __cplusplus >= 201402L
    constexpr
#endif
    void basis_weights(const Knot* seg_idx_iter,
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
