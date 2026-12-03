#ifndef INTP_DETAIL_BASIS_HPP
#define INTP_DETAIL_BASIS_HPP

#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>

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
    if (x == upper) { return lower; }
    const U period = upper - lower;
    const U delta = x - lower;
    // Recover the smaller operand to check if the difference lost phase.
    const bool exact = std::fabs(x) >= std::fabs(lower) ? x - delta == lower
                                                        : lower + delta == x;
    if (!exact) {
        const U query = std::remainder(x, period);
        const U origin = std::remainder(lower, period);
        // Ties can give opposite signs for the same half-period residue.
        if (query == origin ||
            (query == -origin && U{2} * std::fabs(query) == period)) {
            const U seam = x < lower ? lower + period : lower;
            return seam >= upper ? lower : seam;
        }
        // Rebuild the query from its own residue. Adding an offset back to
        // lower could round twice at an interior knot.
        U turns = std::round(lower / period);
        const U residual = std::fma(-turns, period, lower);
        // Rounding the division can place it on the wrong side of a half
        // integer. The centered remainder identifies the exact nearest turn.
        if (residual > origin) { ++turns; }
        if (residual < origin) { --turns; }
        if (query < origin) { ++turns; }
        const U wrapped = std::fma(turns, period, query);
        return wrapped >= upper ? lower : wrapped;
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

// NVCC can use a type-scope constant in device code even when the host
// standard library declares numeric_limits::max() as a host-only function.
template <typename U>
struct BasisLimit {
    static constexpr U maximum = std::numeric_limits<U>::max();
    static constexpr U min_normal = std::numeric_limits<U>::min();
};

// Test the ordered endpoints before subtracting them. An equality can be a
// rounding tie at the limit of the coordinate type's exponent range.
template <typename W>
INTP_DETAIL_HOST_DEVICE constexpr bool wide_difference(W high, W low, W limit) {
    return low < W{} && high >= limit + low;
}

template <typename W>
INTP_DETAIL_HOST_DEVICE
#if __cplusplus >= 201402L
    constexpr
#endif
    W scaled_basis_term(W weight, W numerator, W width) {
    const W product = weight * numerator;
    if (width < W{1} && product > -BasisLimit<W>::min_normal &&
        product < BasisLimit<W>::min_normal) {
        // Dividing first preserves bits lost in a subnormal product. Divide
        // the smaller factor so the quotient also fits for extrapolation.
        const W magnitude = numerator < W{} ? -numerator : numerator;
        return weight >= -magnitude && weight <= magnitude
                   ? (weight / width) * numerator
                   : weight * (numerator / width);
    }
    return product / width;
}

// The slow path uses the ordinary arithmetic on narrower subintervals, which
// can include subnormal knot spacings even within a very wide support.
template <typename W>
INTP_DETAIL_HOST_DEVICE constexpr W wide_basis_term(W weight,
                                                    W a,
                                                    W b,
                                                    W high,
                                                    W low) {
    return wide_difference(high, low, BasisLimit<W>::maximum) ||
                   wide_difference(a, b, BasisLimit<W>::maximum) ||
                   wide_difference(b, a, BasisLimit<W>::maximum)
               ? weight * ((.5 * a - .5 * b) / (.5 * high - .5 * low))
               : scaled_basis_term(weight, a - b, high - low);
}

template <bool wide, typename U, typename A, typename B, typename Knot>
INTP_DETAIL_HOST_DEVICE constexpr auto basis_term(U weight,
                                                  A a,
                                                  B b,
                                                  Knot high,
                                                  Knot low)
    -> decltype(weight * (a - b) / (high - low)) {
    using W = decltype(weight * (a - b) / (high - low));
    return wide ? wide_basis_term<W>(weight, a, b, high, low)
                : scaled_basis_term<W>(weight, a - b, high - low);
}

template <std::size_t order, bool wide, typename Knot, typename U>
INTP_DETAIL_HOST_DEVICE
#if __cplusplus >= 201402L
    constexpr
#endif
    void basis_recurrence(const Knot* seg_idx_iter,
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
                (j == 0
                     ? 0
                     : basis_term<wide>(weights[idx_begin + j], x, *left_iter,
                                        *(right_iter - 1), *left_iter)) +
                (idx_begin + j == order
                     ? 0
                     : basis_term<wide>(weights[idx_begin + j + 1], *right_iter,
                                        x, *right_iter, *(left_iter + 1)));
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
                         : basis_term<wide>(weights[idx_begin + j], U{1}, U{},
                                            *(right_iter - 1), *left_iter)) -
                 (idx_begin + j == order
                      ? U{}
                      : basis_term<wide>(weights[idx_begin + j + 1], U{1}, U{},
                                         *right_iter, *(left_iter + 1))));
        }
    }
}

// The active knot span starts at span. Build the order+1 basis weights,
// differentiating order-spline_order times. Call with zeroed storage.
template <std::size_t order, typename Knot, typename U>
INTP_DETAIL_HOST_DEVICE
#if __cplusplus >= 201402L
    constexpr
#endif
    void basis_weights(const Knot* span,
                       U x,
                       std::size_t spline_order,
                       U* weights) {
    if (order) {
        using W = typename std::common_type<Knot, U>::type;
        constexpr W limit = BasisLimit<Knot>::maximum;
        const W first = span[1 - static_cast<std::ptrdiff_t>(order)],
                last = span[order];
        // Bound every knot and query difference once per active window.
        if (wide_difference<W>(x > last ? x : last, x < first ? x : first,
                               limit)) {
            basis_recurrence<order, true>(span, x, spline_order, weights);
            return;
        }
    }
    basis_recurrence<order, false>(span, x, spline_order, weights);
}

}  // namespace detail
}  // namespace intp

#endif
