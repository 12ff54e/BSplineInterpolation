#ifndef INTP_CUDA_PREPARED_QUERY_CUH
#define INTP_CUDA_PREPARED_QUERY_CUH

#include <bsintp/cuda/SplineView.cuh>

#include <type_traits>

namespace intp {
namespace cuda {
namespace detail {

// Private to a single point evaluation: cached weights and offsets always
// belong to the compact controls, knot spans and coordinates that made them.
template <typename T, std::size_t D, std::size_t O, typename U>
class PreparedPoint {
    struct Axis {
        const U* knots;
        U coordinate, spacing_inv;
        std::size_t offsets[O + 1];
        bool computed[O + 1]{};
        U weights[O + 1][O + 1];
    };
    const T* controls_;
    Axis axes_[D];

    template <std::size_t d>
    INTP_DETAIL_HOST_DEVICE void accumulate(const U* const (&weights)[D],
                                            U product,
                                            std::size_t offset,
                                            T& sum) const {
        if constexpr (d == D) {
            sum += product * controls_[offset];
        } else {
            for (std::size_t j = 0; j <= O; ++j) {
                accumulate<d + 1>(weights, product * weights[d][j],
                                  offset + axes_[d].offsets[j], sum);
            }
        }
    }

   public:
    INTP_DETAIL_HOST_DEVICE PreparedPoint(const SplineView<T, D, O, U>& view,
                                          const U* coordinates)
        : controls_(view.controls) {
        for (std::size_t d = 0; d < D; ++d) {
            const auto& axis = view.axes[d];
            auto& cached = axes_[d];
            cached.coordinate =
                axis.periodic ? intp::detail::wrap_periodic(
                                    coordinates[d], axis.lower, axis.upper)
                              : coordinates[d];
            const auto span = find_span<O>(axis, cached.coordinate);
            cached.knots = axis.knots + span;
            cached.spacing_inv = cardinal_spacing_inv<O>(axis, span);
            for (std::size_t j = 0; j <= O; ++j) {
                const auto i = span - O + j;
                cached.offsets[j] =
                    (axis.periodic ? i % axis.control_count : i) * axis.stride;
            }
        }
    }

    INTP_DETAIL_HOST_DEVICE T evaluate(const std::size_t* orders) {
        for (std::size_t d = 0; orders && d < D; ++d) {
            if (orders[d] > O) { return T{}; }
        }
        const U* weights[D];
        for (std::size_t d = 0; d < D; ++d) {
            auto& axis = axes_[d];
            const auto order = orders ? orders[d] : 0;
            auto* row = axis.weights[order];
            if (!axis.computed[order]) {
                for (std::size_t j = 0; j <= O; ++j) { row[j] = U{}; }
                compact_weights<O>(axis.knots, axis.coordinate,
                                   axis.spacing_inv, O - order, row);
                axis.computed[order] = true;
            }
            weights[d] = row;
        }
        T sum{};
        accumulate<0>(weights, U{1}, 0, sum);
        return sum;
    }
};

}  // namespace detail

// Return the value at one finite point and write count mixed derivatives in
// request order. Each request supplies D consecutive axis orders. A positive
// count requires readable orders and nonoverlapping output storage. The view
// and arrays must be valid in the calling thread's address space for this
// call. A zero count accepts null derivative arrays and uses ordinary value
// evaluation. Unchecked nonperiodic coordinates may extrapolate.
template <typename T, std::size_t D, std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE T
value_and_derivatives(const SplineView<T, D, O, U>& view,
                      std::add_pointer_t<const U> coordinates,
                      const std::size_t* orders,
                      std::size_t count,
                      std::add_pointer_t<T> derivatives) {
    if (!count) { return view.value(coordinates); }
    detail::PreparedPoint<T, D, O, U> point(view, coordinates);
    const T value = point.evaluate(nullptr);
    for (std::size_t i = 0; i < count; ++i) {
        derivatives[i] = point.evaluate(orders + i * D);
    }
    return value;
}

// Check the complete point before writing any result or applying an
// above-degree shortcut. Invalid coordinates leave both outputs untouched.
template <typename T, std::size_t D, std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE EvaluationStatus
value_and_derivatives_at(const SplineView<T, D, O, U>& view,
                         std::add_pointer_t<const U> coordinates,
                         const std::size_t* orders,
                         std::size_t count,
                         T& value,
                         std::add_pointer_t<T> derivatives) {
    const auto status = detail::check_coordinates(view.axes, coordinates);
    if (status == EvaluationStatus::success) {
        value = value_and_derivatives(view, coordinates, orders, count,
                                      derivatives);
    }
    return status;
}

}  // namespace cuda
}  // namespace intp
#endif
