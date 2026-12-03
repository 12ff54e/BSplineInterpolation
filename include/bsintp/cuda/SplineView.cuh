#ifndef INTP_CUDA_SPLINE_VIEW_CUH
#define INTP_CUDA_SPLINE_VIEW_CUH

#include "../Assert.hpp"
#include "../detail/CardinalBasis.hpp"

#include <cmath>
#include <cstddef>
#include <type_traits>

namespace intp {
namespace cuda {

enum class EvaluationStatus { success, nonfinite_coordinate, out_of_range };

// knot_count includes end padding. control_count is the compact control
// extent. lower and upper are the source spline's actual evaluation range.
// A periodic axis requires a finite, positive upper-lower.
template <typename U>
struct AxisView {
    const U* knots;
    std::size_t knot_count, control_count, stride;
    U lower, upper;
    bool periodic;
    // CPU uniform grids use cardinal splines with this cached scale. Zero
    // selects the stored-knot recurrence on all spans.
    U knot_spacing_inv{};
};

namespace detail {

template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE U cardinal_spacing_inv(const AxisView<U>& a,
                                               std::size_t span) {
    return intp::detail::cardinal_span<O>(a.periodic, a.knot_count, span)
               ? a.knot_spacing_inv
               : U{};
}

template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE void compact_weights(const U* knots,
                                             U x,
                                             U inverse,
                                             std::size_t spline_order,
                                             U* weights) {
    if (inverse) {
        intp::detail::cardinal_weights<O>((x - *knots) * inverse, inverse,
                                          spline_order, weights);
    } else {
        intp::detail::basis_weights<O>(knots, x, spline_order, weights);
    }
}

template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE std::size_t find_span(const AxisView<U>& axis, U x) {
    // The interior search excludes repeated end knots. At an internal
    // knot upper_bound selects the right-hand span; extrapolation uses
    // the nearest end span. Control counts exclude any periodic padding.
    std::size_t lo = O + 1;
    std::size_t hi = axis.control_count + (axis.periodic ? O : 0);
    // The first and last interior knots also bracket the uniform part of
    // clamped interpolation grids. For larger axes an interpolation estimate
    // can replace several dependent knot loads. Always verify the actual
    // half-open interval, including when knots repeat or spacing varies.
    const auto interior = hi - lo;
    if (std::is_floating_point<U>::value && interior >= 16) {
        const U first = axis.knots[lo], last = axis.knots[hi - 1];
        if (x < first) { return lo - 1; }
        if (x >= last) { return hi - 1; }
        const U intervals = static_cast<U>(interior - 1);
        const U estimate = ((x - first) / (last - first)) * intervals;
        // An exceptionally wide span or rounded upper endpoint can make the
        // estimate unusable. Check its range before converting to size_t.
        if (estimate >= U{} && estimate < intervals) {
            const auto hint = lo + static_cast<std::size_t>(estimate);
            if (axis.knots[hint] <= x && x < axis.knots[hint + 1]) {
                return hint;
            }
        }
    }
    while (lo < hi) {
        const auto mid = lo + (hi - lo) / 2;
        if (x < axis.knots[mid]) {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    return lo - 1;
}

template <typename U, std::size_t D>
INTP_DETAIL_HOST_DEVICE EvaluationStatus
check_coordinates(const AxisView<U> (&axes)[D], const U* coordinates) {
    for (std::size_t d = 0; d < D; ++d) {
        const U x = coordinates[d];
        if (!std::isfinite(x)) {
            return EvaluationStatus::nonfinite_coordinate;
        }
        if (!axes[d].periodic && (x < axes[d].lower || x > axes[d].upper)) {
            return EvaluationStatus::out_of_range;
        }
    }
    return EvaluationStatus::success;
}

}  // namespace detail

// Borrowed compact controls and full knot vectors in the caller's address
// space. Strides count control elements. The owner keeps every buffer alive
// until all evaluations complete. Caller-built views require valid geometry,
// addressable buffers, and D coordinates and derivative orders. Checked calls
// leave output untouched on invalid coordinates. Unchecked calls accept finite
// coordinates, including extrapolation.
template <typename T, std::size_t D, std::size_t O, typename U = double>
struct SplineView {
    static_assert(D > 0, "A spline needs at least one axis");
    static constexpr std::size_t dimensions = D;
    INTP_DETAIL_HOST_DEVICE const T* data() const { return controls; }

    const T* controls;
    AxisView<U> axes[D];

    INTP_DETAIL_HOST_DEVICE T value(const U* coordinates) const {
        return derivative(coordinates, nullptr);
    }

    INTP_DETAIL_HOST_DEVICE T derivative(const U* coordinates,
                                         const std::size_t* orders) const {
        INTP_ASSERT(controls && coordinates, "Missing CUDA evaluation input");
        for (std::size_t d = 0; orders && d < D; ++d) {
            if (orders[d] > O) { return T{}; }
        }

        U weights[D][O + 1]{};
        std::size_t offsets[D][O + 1];
        for (std::size_t d = 0; d < D; ++d) {
            const auto& axis = axes[d];
            const U x = axis.periodic
                            ? intp::detail::wrap_periodic(
                                  coordinates[d], axis.lower, axis.upper)
                            : coordinates[d];
            const auto span = detail::find_span<O>(axis, x);
            detail::compact_weights<O>(
                axis.knots + span, x,
                detail::cardinal_spacing_inv<O>(axis, span),
                O - (orders ? orders[d] : 0), weights[d]);
            for (std::size_t j = 0; j <= O; ++j) {
                const auto i = span - O + j;
                offsets[d][j] =
                    (axis.periodic ? i % axis.control_count : i) * axis.stride;
            }
        }

        T result{};
        accumulate<0>(weights, offsets, U{1}, 0, result);
        return result;
    }

    INTP_DETAIL_HOST_DEVICE EvaluationStatus value_at(const U* coordinates,
                                                      T& output) const {
        return derivative_at(coordinates, nullptr, output);
    }

    INTP_DETAIL_HOST_DEVICE EvaluationStatus
    derivative_at(const U* coordinates,
                  const std::size_t* orders,
                  T& output) const {
        const auto status = detail::check_coordinates(axes, coordinates);
        if (status != EvaluationStatus::success) { return status; }
        output = derivative(coordinates, orders);
        return EvaluationStatus::success;
    }

   private:
    template <std::size_t d>
    INTP_DETAIL_HOST_DEVICE void accumulate(
        const U (&weights)[D][O + 1],
        const std::size_t (&offsets)[D][O + 1],
        U weight,
        std::size_t offset,
        T& sum) const {
        if constexpr (d == D) {
            sum += weight * controls[offset];
        } else {
            for (std::size_t j = 0; j <= O; ++j) {
                accumulate<d + 1>(weights, offsets, weight * weights[d][j],
                                  offset + offsets[d][j], sum);
            }
        }
    }
};

}  // namespace cuda
}  // namespace intp

#endif
