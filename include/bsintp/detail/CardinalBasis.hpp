#ifndef INTP_DETAIL_CARDINAL_BASIS_HPP
#define INTP_DETAIL_CARDINAL_BASIS_HPP

#include "../util.hpp"
#include "Basis.hpp"

namespace intp {
namespace detail {

// Clamped end spans use the stored knots even on a uniform axis.
template <std::size_t O>
INTP_DETAIL_HOST_DEVICE constexpr bool cardinal_span(bool periodic,
                                                     std::size_t count,
                                                     std::size_t span) {
    return periodic || (span > 2 * O && span < count - 2 * (O + 1));
}

template <std::size_t O, typename U>
struct CardinalMatrix {
    U coefficients[O + 1][O + 1];
};

// Taylor coefficients of the cardinal splines on the unit knot interval.
template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE CPP14_CONSTEXPR_ CardinalMatrix<O, U>
cardinal_matrix() {
    CardinalMatrix<O, U> matrix{};
    U knots[2 * O + 2]{};
    for (std::size_t j = 0; j < 2 * O + 2; ++j) {
        knots[j] = static_cast<U>(j);
    }
    std::size_t factorial = 1;
    for (std::size_t p = 0; p <= O; ++p) {
        U weights[O + 1]{};
        basis_recurrence<O, false>(knots + O, knots[O], O - p, weights);
        if (p) { factorial *= p; }
        const U scale = U{1} / static_cast<U>(factorial);
        for (std::size_t j = 0; j <= O; ++j) {
            matrix.coefficients[j][p] = weights[j] * scale;
        }
    }
    return matrix;
}

template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE void cardinal_weights(U t,
                                              U spacing_inv,
                                              std::size_t spline_order,
                                              U* weights) {
#if __cplusplus >= 201703L
    constexpr auto matrix = cardinal_matrix<O, U>();
#else
    static const auto matrix = cardinal_matrix<O, U>();
#endif
    const auto derivative = O - spline_order;
    U scale{1};
    for (std::size_t k = 0; k < derivative; ++k) { scale *= spacing_inv; }
    for (std::size_t j = 0; j <= O; ++j) {
        U value{};
        for (std::size_t p = O + 1; p-- > derivative;) {
            std::size_t factor = 1;
            for (std::size_t k = 0; k < derivative; ++k) { factor *= p - k; }
            value = factor * matrix.coefficients[j][p] + t * value;
        }
        weights[j] = value * scale;
    }
}

}  // namespace detail
}  // namespace intp
#endif
