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
    U coefficients[(O + 1) * (O + 1)];
};

// Expand on a unit knot interval. The derivative of a cardinal spline
// is the difference of the two neighboring splines of one degree lower.
template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE CPP14_CONSTEXPR_ void fill_cardinal_matrix(U* matrix) {
    constexpr auto n = O + 1;
    matrix[O * n] = U{1};
    for (std::size_t degree = 1; degree <= O; ++degree) {
        for (std::size_t j = 0; j <= degree; ++j) {
            auto* row = matrix + (O - degree + j) * n;
            const auto* next = j == degree ? nullptr : row + n;
            for (std::size_t p = degree; p > 0; --p) {
                const U right = next ? next[p - 1] : U{};
                row[p] = (row[p - 1] - right) / static_cast<U>(p);
            }
            const U right = next ? next[0] : U{};
            row[0] = (static_cast<U>(degree - j) * row[0] +
                      static_cast<U>(j + 1) * right) /
                     static_cast<U>(degree);
        }
    }
}

template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE CPP14_CONSTEXPR_ CardinalMatrix<O, U>
cardinal_matrix() {
    CardinalMatrix<O, U> matrix{};
    fill_cardinal_matrix<O>(matrix.coefficients);
    return matrix;
}

// Limit compile-time and per-thread table storage for high degrees. Their
// compact evaluator uses a linear-size unit knot window.
constexpr std::size_t cardinal_table_order = 16;

template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE
    typename std::enable_if<(O <= cardinal_table_order)>::type
    cardinal_weights(U t, U spacing_inv, std::size_t spline_order, U* weights) {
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
            U factor{1};
            for (std::size_t k = 0; k < derivative; ++k) {
                factor *= static_cast<U>(p - k);
            }
            value = factor * matrix.coefficients[j * (O + 1) + p] + t * value;
        }
        weights[j] = value * scale;
    }
}

template <std::size_t O, typename U>
INTP_DETAIL_HOST_DEVICE
    typename std::enable_if<(O > cardinal_table_order)>::type
    cardinal_weights(U t, U spacing_inv, std::size_t spline_order, U* weights) {
    U knots[2 * O + 2];
    for (std::size_t i = 0; i < 2 * O + 2; ++i) {
        knots[i] = static_cast<U>(i) - static_cast<U>(O);
    }
    basis_recurrence<O, false>(knots + O, t, spline_order, weights);
    U scale{1};
    for (std::size_t i = spline_order; i < O; ++i) { scale *= spacing_inv; }
    for (std::size_t j = 0; j <= O; ++j) { weights[j] *= scale; }
}

}  // namespace detail
}  // namespace intp
#endif
