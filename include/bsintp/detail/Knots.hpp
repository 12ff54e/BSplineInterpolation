#ifndef INTP_DETAIL_KNOTS_HPP
#define INTP_DETAIL_KNOTS_HPP

#include "Basis.hpp"

namespace intp {
namespace detail {

// Compute (a-b)/(c-d), including spans whose endpoints differ by more
// than the largest representable coordinate.
template <typename U>
INTP_DETAIL_HOST_DEVICE U interval_ratio(U a, U b, U c, U d) {
    const U num = a - b, den = c - d;
    if (std::isfinite(num) && std::isfinite(den)) { return num / den; }
    return (U{0.5} * a - U{0.5} * b) / (U{0.5} * c - U{0.5} * d);
}

// A constant spline switches cells at a midpoint strictly to the right of its
// left sample. Each sample must belong to its own cell.
template <typename U>
INTP_DETAIL_HOST_DEVICE U knot_midpoint(U left, U right) {
    const U sum = left + right;
    const U mid =
        std::isfinite(sum) ? U{.5} * sum : left + U{.5} * (right - left);
    return mid > left ? mid : right;
}

template <typename U>
INTP_DETAIL_HOST_DEVICE U
uniform_sample(U lower, U upper, U dx, std::size_t i, std::size_t n) {
    return i == n - 1 ? upper : lower + static_cast<U>(i) * dx;
}

// Keep the usual uniform knot when it separates the adjacent actual samples.
template <typename U>
INTP_DETAIL_HOST_DEVICE U constant_uniform_separator(U lower,
                                                     U upper,
                                                     U dx,
                                                     std::size_t i,
                                                     std::size_t n) {
    const U left = uniform_sample(lower, upper, dx, i - 1, n);
    const U right = uniform_sample(lower, upper, dx, i, n);
    const U mid = lower + (static_cast<U>(i) - U{.5}) * dx;
    return mid > left && mid <= right ? mid : knot_midpoint(left, right);
}

// Keep the ordinary window-sum rounding. When that sum overflows (or a
// rolling sum has lost its smaller terms), average successive differences.
template <std::size_t N, typename U>
INTP_DETAIL_HOST_DEVICE U knot_average(const U* x, U sum) {
    const U mean = sum / static_cast<U>(N);
    if (mean >= x[0] && mean <= x[N - 1]) { return mean; }
    U average = x[0];
    for (std::size_t j = 1; j < N; ++j) {
        const U count = static_cast<U>(j + 1);
        const U difference = x[j] - average;
        average += std::isfinite(difference) ? difference / count
                                             : x[j] / count - average / count;
    }
    return average;
}

// The odd-degree primary block coincides with the input nodes, including the
// lower endpoint. Reconstructing that endpoint by subtracting a rounded
// period from the upper endpoint can move it across the first input node.
template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE U periodic_nonuniform_knot(const U* x,
                                                   std::size_t i,
                                                   std::size_t count) {
    if (O % 2 && i >= O && i - O <= count) { return x[i - O]; }
    const auto j = i <= O ? count - 1 - (O - i) % count : (i - O - 1) % count;
    const U base = O % 2 ? x[j + 1] : knot_midpoint(x[j], x[j + 1]);
    const U period = x[count] - x[0];
    if (i > O) { return base + static_cast<U>((i - O - 1) / count) * period; }
    const U shifted = base - static_cast<U>(1 + (O - i) / count) * period;
    if (i == O && (base == x[count] || shifted > x[0])) {
        return x[0] - (x[count] - base);
    }
    return shifted;
}

// The final degree-zero cell can consist of just the closed upper endpoint
// when the last two samples are adjacent in the coordinate type.
template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE bool valid_knot_ends(const U* knots,
                                             std::size_t end,
                                             bool periodic) {
    return knots[O] < knots[O + 1] &&
           ((O == 0 && !periodic) || knots[end - 1] < knots[end]) &&
           (!periodic || std::isfinite(knots[end] - knots[O]));
}

}  // namespace detail
}  // namespace intp

#endif
