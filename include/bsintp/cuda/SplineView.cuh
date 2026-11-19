#ifndef INTP_CUDA_SPLINE_VIEW_CUH
#define INTP_CUDA_SPLINE_VIEW_CUH

#include "../detail/Basis.hpp"

#include <cmath>
#include <cstddef>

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
};

// Borrowed compact controls and full knot vectors in the caller's address
// space. Strides count control elements. The owner keeps every buffer alive
// until all evaluations complete. Caller-built views require valid geometry,
// addressable buffers, and D coordinates and derivative orders. Checked calls
// leave output untouched on invalid coordinates. Unchecked calls accept finite
// coordinates, including extrapolation.
template <typename T, std::size_t D, std::size_t O, typename U = double>
struct SplineView {
    static_assert(D > 0, "A spline needs at least one axis");
    const T* controls;
    AxisView<U> axes[D];

    INTP_DETAIL_HOST_DEVICE T value(const U* coordinates) const {
        return derivative(coordinates, nullptr);
    }

    INTP_DETAIL_HOST_DEVICE T derivative(const U* coordinates,
                                         const std::size_t* orders) const {
        for (std::size_t d = 0; orders && d < D; ++d) {
            if (orders[d] > O) { return T{}; }
        }

        U weights[D][O + 1]{};
        std::size_t offsets[D][O + 1];
        for (std::size_t d = 0; d < D; ++d) {
            const auto& axis = axes[d];
            const U x =
                axis.periodic ? wrap(axis, coordinates[d]) : coordinates[d];
            const auto span = find_span(axis, x);
            intp::detail::basis_weights<O>(
                axis.knots + span, x, O - (orders ? orders[d] : 0), weights[d]);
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
        for (std::size_t d = 0; d < D; ++d) {
            const U x = coordinates[d];
            if (!std::isfinite(x)) {
                return EvaluationStatus::nonfinite_coordinate;
            }
            if (!axes[d].periodic && (x < axes[d].lower || x > axes[d].upper)) {
                return EvaluationStatus::out_of_range;
            }
        }
        output = derivative(coordinates, orders);
        return EvaluationStatus::success;
    }

   private:
    INTP_DETAIL_HOST_DEVICE static U wrap(const AxisView<U>& axis, U x) {
        const U period = axis.upper - axis.lower;
        U delta = x - axis.lower;
        if (!std::isfinite(delta)) {
            // A finite query can be more than the largest finite U from the
            // lower bound. Reduce both operands before subtracting them.
            U left = std::fmod(axis.lower, period);
            U query = std::fmod(x, period);
            if (left < U{}) { left += period; }
            if (query < U{}) { query += period; }
            delta = query - left;
        }
        const U remainder =
            delta >= U{} && delta < period ? delta : std::fmod(delta, period);
        U wrapped = axis.lower + remainder;
        if (remainder < U{}) {
            wrapped = std::isfinite(wrapped)
                          ? wrapped + period
                          : axis.lower + (remainder + period);
        }
        return wrapped < axis.upper ? wrapped : axis.lower;
    }

    INTP_DETAIL_HOST_DEVICE static std::size_t find_span(
        const AxisView<U>& axis,
        U x) {
        // The interior search excludes repeated end knots. At an internal
        // knot upper_bound selects the right-hand span; extrapolation uses
        // the nearest end span. Control counts exclude any periodic padding.
        std::size_t lo = O + 1;
        std::size_t hi = axis.control_count + (axis.periodic ? O : 0);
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
