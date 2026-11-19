#ifndef INTP_INTERPOLATION
#define INTP_INTERPOLATION

#include "Log.hpp"

#include <cmath>  // ceil
#include <initializer_list>

#include "InterpolationTemplate.hpp"
#include "detail/Knots.hpp"

namespace intp {

template <typename T, std::size_t D, std::size_t O, typename U>
class InterpolationFunction {
   public:
    using spline_type = BSpline<T, D, O, U>;

    using val_type = typename spline_type::val_type;
    using size_type = typename spline_type::size_type;
    using coord_type = typename spline_type::knot_type;
    using diff_type = typename spline_type::diff_type;

    constexpr static size_type dim = D;
    constexpr static size_type order = O;

    using function_type =
        InterpolationFunction<val_type, dim, order, coord_type>;

    template <typename T_>
    using DimArray = std::array<T_, dim>;

    friend class InterpolationFunctionTemplate<val_type,
                                               dim,
                                               order,
                                               coord_type>;

    /**
     * @brief Construct a new 1D Interpolation Function object, mimicking
     * Mathematica's `Interpolation` function, with option `Method->"Spline"`.
     *
     * @param periodic whether to construct a periodic spline
     * @param f_range a pair of iterators defining to-be-interpolated data
     * @param x_range a pair of x_min and x_max
     */
    template <
        typename InputIter,
        typename C1,
        typename C2,
        typename std::enable_if<
            dim == 1u &&
            std::is_convertible<
                typename std::iterator_traits<InputIter>::iterator_category,
                std::input_iterator_tag>::value>::type* = nullptr>
    InterpolationFunction(bool periodic,
                          std::pair<InputIter, InputIter> f_range,
                          std::pair<C1, C2> x_range)
        : InterpolationFunction(
              {periodic},
              Mesh<val_type, 1u>{std::make_pair(f_range.first, f_range.second)},
              static_cast<std::pair<typename std::common_type<C1, C2>::type,
                                    typename std::common_type<C1, C2>::type>>(
                  x_range)) {}

    template <
        typename InputIter,
        typename C1,
        typename C2,
        typename std::enable_if<
            dim == 1u &&
            std::is_convertible<
                typename std::iterator_traits<InputIter>::iterator_category,
                std::input_iterator_tag>::value>::type* = nullptr>
    InterpolationFunction(std::pair<InputIter, InputIter> f_range,
                          std::pair<C1, C2> x_range)
        : InterpolationFunction(false, f_range, x_range) {}

    /**
     * @brief Construct a new nD Interpolation Function object, mimicking
     * Mathematica's `Interpolation` function, with option `Method->"Spline"`.
     * Notice: last value of periodic dimension will be discarded since it is
     * considered same of the first value. Thus inconsistency input data for
     * periodic interpolation will be accepted.
     *
     * @param periodicity an array describing periodicity of each dimension
     * @param f_mesh a mesh containing data to be interpolated
     * @param x_ranges pairs of x_min and x_max or begin and end iterator
     */
    template <typename... Ts>
    InterpolationFunction(DimArray<bool> periodicity,
                          const Mesh<val_type, dim>& f_mesh,
                          std::pair<Ts, Ts>... x_ranges)
        : InterpolationFunction(
              InterpolationFunctionTemplate<val_type, dim, order, coord_type>(
                  periodicity,
                  f_mesh.dimension(),
                  x_ranges...)
                  .interpolate(f_mesh)) {}

    // Non-periodic for all dimension
    template <typename... Ts>
    InterpolationFunction(const Mesh<val_type, dim>& f_mesh,
                          std::pair<Ts, Ts>... x_ranges)
        : InterpolationFunction({}, f_mesh, x_ranges...) {}

    // constructor for partial construction, that is, without interpolated
    // values
    template <typename... Ts>
    InterpolationFunction(
        DimArray<bool> periodicity,
        DimArray<typename spline_type::KnotContainer>& input_coords,
        MeshDimension<dim> mesh_dimension,
        std::pair<Ts, Ts>... x_ranges)
        : spline_(periodicity) {
        static_assert(sizeof...(Ts) == dim, "Supply a range for each axis");
        // load knots into spline
        create_knots_(util::make_index_sequence_for<Ts...>{},
                      std::move(mesh_dimension), input_coords, x_ranges...);
    }

    // An empty interpolation function, can only be used after populated by
    // InterpolationTemplate::interpolate().
    InterpolationFunction() = default;

    // "up-cast", used only in eval proxy
    operator const spline_type&() const { return spline_; }

    /**
     * @brief Get spline value.
     *
     * @param x coordinates
     */
    template <typename... Coords,
              typename = typename std::enable_if<std::is_arithmetic<
                  typename std::common_type<Coords...>::type>::value>::type>
    inline val_type operator()(Coords... x) const {
        return call_op_helper({static_cast<coord_type>(x)...});
    }

    /**
     * @brief Get spline value.
     *
     * @param coord coordinate array
     */
    inline val_type operator()(DimArray<coord_type> coord) const {
        return call_op_helper(coord);
    }

    /**
     * @brief Get spline value, but with out of boundary check.
     *
     * @param coord coordinate array
     */
    val_type at(DimArray<coord_type> coord) const {
        boundary_check_(coord);
        return call_op_helper(coord);
    }

    /**
     * @brief Get spline value, but with out of boundary check.
     *
     * @param x coordinates
     */
    template <typename... Coords,
              typename Indices = util::make_index_sequence_for<Coords...>,
              typename = typename std::enable_if<std::is_arithmetic<
                  typename std::common_type<Coords...>::type>::value>::type>
    val_type at(Coords... x) const {
        return at(DimArray<coord_type>{static_cast<coord_type>(x)...});
    }

    /**
     * @brief Get spline derivative value.
     *
     * @param coord coordinate array
     * @param derivatives derivative order array
     */
    val_type derivative(DimArray<coord_type> coord,
                        DimArray<size_type> derivatives) const {
        return derivative_helper(util::make_index_sequence<dim>{}, coord,
                                 derivatives);
    }

    /**
     * @brief Get spline derivative value.
     *
     * @param coord coordinate array
     * @param deriOrder derivative orders
     */
    template <typename... Args>
    val_type derivative(DimArray<coord_type> coord, Args... deriOrder) const {
        return derivative(
            coord, DimArray<size_type>{static_cast<size_type>(deriOrder)...});
    }

    /**
     * @brief Get spline derivative value.
     *
     * @param coord_deriOrder_pair pairs of coordinate and derivative order
     */
    template <typename... CoordDeriOrderPair>
    val_type derivative(CoordDeriOrderPair... coord_deriOrder_pair) const {
        return derivative(DimArray<coord_type>{coord_deriOrder_pair.first...},
                          DimArray<size_type>{static_cast<size_type>(
                              coord_deriOrder_pair.second)...});
    }

    /**
     * @brief Get spline derivative value, but with out of boundary check.
     *
     * @param coord coordinate array
     * @param derivatives derivative order array
     */
    val_type derivative_at(DimArray<coord_type> coord,
                           DimArray<size_type> derivatives) const {
        boundary_check_(coord);
        return derivative_helper(util::make_index_sequence<dim>{}, coord,
                                 derivatives);
    }

    /**
     * @brief Get spline derivative value, but with out of boundary check.
     *
     * @param coord coordinate array
     * @param deriOrder derivative orders
     */
    template <typename... Args>
    val_type derivative_at(DimArray<coord_type> coord,
                           Args... deriOrder) const {
        return derivative_at(
            coord, DimArray<size_type>{static_cast<size_type>(deriOrder)...});
    }

    /**
     * @brief Get spline derivative value, but with out of boundary check.
     *
     * @param coord_deriOrder_pair pairs of coordinate and derivative order
     */
    template <typename... CoordDeriOrderPair>
    val_type derivative_at(CoordDeriOrderPair... coord_deriOrder_pair) const {
        return derivative_at(
            DimArray<coord_type>{coord_deriOrder_pair.first...},
            DimArray<size_type>{
                static_cast<size_type>(coord_deriOrder_pair.second)...});
    }

    // properties

    inline bool periodicity(size_type dim_ind) const {
        return spline_.periodicity(dim_ind);
    }

    inline bool uniform(size_type dim_ind) const { return uniform_[dim_ind]; }

    const std::pair<typename spline_type::knot_type,
                    typename spline_type::knot_type>&
    range(size_type dim_ind) const {
        return spline_.range(dim_ind);
    }

    /**
     * @brief Get a ref of underlying spline object
     *
     * @return spline_type&
     */
    const spline_type& spline() const { return spline_; }

    /**
     * @brief Compute polynomial coefficients for values and derivatives.
     */
    void generate_polynomial_form() { spline_.generate_polynomial_form(); }

    /**
     * @brief Free control-point storage; requires polynomial coefficients.
     * Ordinary values and derivatives remain available; evaluation proxies do
     * not. See BSpline::release_control_points().
     */
    void release_control_points() { spline_.release_control_points(); }

    // Scale the already solved B-spline coefficients. This does not change
    // knots or the interpolation domain.
    void scale_coefficients(coord_type factor) {
        spline_.scale_control_points(factor);
    }

    static constexpr size_type get_order() { return order; }

    typename spline_type::PrecalculatedEvaluator eval_proxy(
        DimArray<coord_type> coords) const {
        DimArray<size_type> derivatives;
        derivatives.fill(0);
        return spline().pre_calc_coef_helper(add_derivative_hint_for_spline(
            util::make_index_sequence<dim>{}, coords, derivatives));
    }

    typename spline_type::PrecalculatedEvaluator derivative_eval_proxy(
        DimArray<coord_type> coords,
        DimArray<size_type> derivatives) const {
        return spline().pre_calc_coef_helper(add_derivative_hint_for_spline(
            util::make_index_sequence<dim>{}, coords, derivatives));
    }

   private:
    spline_type spline_;

    DimArray<coord_type> dx_{};
    DimArray<bool> uniform_{};

    // auxiliary methods

    template <typename HintType = coord_type>
    INTP_ALWAYS_INLINE size_type get_hint_for_spline(size_type dim_ind,
                                                     coord_type c) const {
        if (!uniform_[dim_ind] || periodicity(dim_ind) ||
            spline_.knots_num(dim_ind) == 0) {
            return order;
        }
        const auto last = spline_.knots_num(dim_ind) - order - 2;
        const auto offset = std::ceil(
            std::max(HintType{0.},
                     (c - range(dim_ind).first) / dx_[dim_ind] -
                         HintType{.5} * static_cast<coord_type>(order + 1)));
        // Bound extrapolation before converting a floating-point hint to
        // size_t.
        return offset >= static_cast<HintType>(last - order)
                   ? last
                   : static_cast<size_type>(offset) + order;
    }

    template <size_type... di>
    inline DimArray<std::pair<coord_type, size_type>> add_hint_for_spline(
        util::index_sequence<di...>,
        DimArray<coord_type> c) const {
        return {std::make_pair(c[di], get_hint_for_spline(di, c[di]))...};
    }

    inline val_type call_op_helper(DimArray<coord_type> c) const {
        return spline_(
            add_hint_for_spline(util::make_index_sequence<dim>{}, c));
    }

    template <size_type... di>
    inline val_type derivative_helper(util::index_sequence<di...> indices,
                                      DimArray<coord_type> c,
                                      DimArray<size_type> d) const {
        // Preserve double promotion in derivative hints for float coordinates.
        return spline_.derivative_at(
            add_derivative_hint_for_spline<double>(indices, c, d));
    }

    template <typename HintType = coord_type, size_type... di>
    inline DimArray<std::tuple<coord_type, size_type, size_type>>
    add_derivative_hint_for_spline(util::index_sequence<di...>,
                                   DimArray<coord_type> c,
                                   DimArray<size_type> d) const {
        return {std::make_tuple(static_cast<coord_type>(c[di]),
                                get_hint_for_spline<HintType>(di, c[di]),
                                static_cast<size_type>(d[di]))...};
    }

    size_type coordinate_count_(
        size_type dim_ind,
        const MeshDimension<dim>& mesh_dimension) const {
        auto n = mesh_dimension.dim_size(dim_ind);
#ifdef INTP_PERIODIC_NO_DUMMY_POINT
        if (periodicity(dim_ind)) { ++n; }
#endif
        if (n < 2 || (!periodicity(dim_ind) && n <= order)) {
            throw std::invalid_argument(
                "Too few samples for interpolation order");
        }
        return n;
    }

    // overload for uniform knots
    template <typename T_>
    typename std::enable_if<std::is_arithmetic<T_>::value>::type
    create_knot_vector_(size_type dim_ind,
                        const MeshDimension<dim>& mesh_dimension,
                        DimArray<typename spline_type::KnotContainer>&,
                        std::pair<T_, T_> x_range) {
        uniform_[dim_ind] = true;
        const auto periodic = periodicity(dim_ind);
        const size_type n = coordinate_count_(dim_ind, mesh_dimension);
        if (!(x_range.first < x_range.second)) {
            throw std::invalid_argument("Interpolation range must increase");
        }
        dx_[dim_ind] =
            (x_range.second - x_range.first) / static_cast<coord_type>(n - 1);

        const size_t extra = periodic ? 2 * order + (1 - order % 2) : order + 1;

        std::vector<coord_type> xs(n + extra, x_range.first);

        if (periodic) {
            for (size_type i = 0; i < xs.size(); ++i) {
                xs[i] = x_range.first +
                        (static_cast<coord_type>(i) -
                         coord_type{.5} * static_cast<coord_type>(extra)) *
                            dx_[dim_ind];
            }
        } else if CPP17_CONSTEXPR_ (order == 0) {
            const coord_type lo = x_range.first, hi = x_range.second;
            const auto dx = dx_[dim_ind];
            for (size_type i = 1; i < n; ++i) {
                if (!(detail::uniform_sample(lo, hi, dx, i - 1, n) <
                      detail::uniform_sample(lo, hi, dx, i, n))) {
                    throw std::invalid_argument(
                        "Uniform samples must be distinct");
                }
                xs[i] = detail::constant_uniform_separator(lo, hi, dx, i, n);
            }
            xs.back() = hi;
        } else {
            for (size_type i = order + 1; i < xs.size() - order - 1; ++i) {
                xs[i] = x_range.first +
                        (static_cast<coord_type>(i) -
                         coord_type{.5} * static_cast<coord_type>(extra)) *
                            dx_[dim_ind];
            }
            for (size_type i = xs.size() - order - 1; i < xs.size(); ++i) {
                xs[i] = x_range.second;
            }
        }

        spline_.load_knots(dim_ind, std::move(xs), periodic && order % 2 == 0);
        spline_.set_uniform(dim_ind);
    }

    // overload for nonuniform knots, given by iterator pair
    template <typename T_>
    typename std::enable_if<std::is_convertible<
        typename std::iterator_traits<T_>::iterator_category,
        std::input_iterator_tag>::value>::type
    create_knot_vector_(
        size_type dim_ind,
        const MeshDimension<dim>& mesh_dimension,
        DimArray<typename spline_type::KnotContainer>& input_coords,
        std::pair<T_, T_> x_range) {
        uniform_[dim_ind] = false;
        const auto periodic = periodicity(dim_ind);

        auto& input_coord = input_coords[dim_ind];
        // Materialize a single-pass range exactly once.
        input_coord.assign(x_range.first, x_range.second);
        const size_type n = input_coord.size();
        if (n != coordinate_count_(dim_ind, mesh_dimension)) {
            throw std::invalid_argument(
                "Coordinate count differs from interpolation mesh dimension");
        }
        for (size_type i = 0; i < n; ++i) {
            if (!std::isfinite(input_coord[i]) ||
                (i && !(input_coord[i] > input_coord[i - 1]))) {
                throw std::invalid_argument(
                    "Interpolation coordinates must be finite and strictly "
                    "increasing");
            }
        }
        typename spline_type::KnotContainer xs(
            periodic ? n + 2 * order + (1 - order % 2) : n + order + 1);

        if (periodic) {
            for (size_type i = 0; i < xs.size(); ++i) {
                xs[i] = detail::periodic_nonuniform_knot<order>(
                    input_coord.data(), i, n - 1);
            }
        } else if CPP17_CONSTEXPR_ (order == 0) {
            xs.front() = input_coord.front();
            for (size_type i = 1; i < n; ++i) {
                xs[i] =
                    detail::knot_midpoint(input_coord[i - 1], input_coord[i]);
            }
            xs.back() = input_coord.back();
        } else {
            // The internal knots are moving averages of 'order' samples.
            std::fill_n(xs.begin(), order + 1, input_coord.front());
            coord_type window_sum{};
            for (size_type i = 1; i < order; ++i) {
                window_sum += input_coord[i];
            }
            for (size_type i = order + 1; i < n; ++i) {
                window_sum += input_coord[i - 1];
                xs[i] = detail::knot_average<order>(
                    input_coord.data() + i - order, window_sum);
                window_sum -= input_coord[i - order];
            }
            std::fill(xs.begin() + static_cast<diff_type>(n), xs.end(),
                      input_coord.back());
        }

        const auto end = periodic ? n - 1 + order : n;
        if (!std::all_of(xs.begin(), xs.end(),
                         [](coord_type x) { return std::isfinite(x); }) ||
            !std::is_sorted(xs.begin(), xs.end()) ||
            !detail::valid_knot_ends<order>(xs.data(), end, periodic)) {
            throw std::invalid_argument(
                "Interpolation knots cannot represent this axis");
        }

        INTP_LOG_TRACE_LAZY([&](std::ostream& out) {
            out << "Nonuniform knots along dimension " << dim_ind << ":\n";
            for (const auto& c : xs) { out << c << '\n'; }
        });

        spline_.load_knots(dim_ind, std::move(xs), periodic && order % 2 == 0);
    }

    template <typename... Ts, size_type... di>
    void create_knots_(
        util::index_sequence<di...>,
        MeshDimension<dim> mesh_dimension,
        DimArray<typename spline_type::KnotContainer>& input_coords,
        std::pair<Ts, Ts>... x_ranges) {
#if __cplusplus >= 201703L
        (create_knot_vector_(di, mesh_dimension, input_coords, x_ranges), ...);
#else
        // polyfill of C++17 fold expression over comma
        static_cast<void>(std::array<std::nullptr_t, sizeof...(Ts)>{
            (create_knot_vector_(di, mesh_dimension, input_coords, x_ranges),
             nullptr)...});
#endif
    }

    inline void boundary_check_(const DimArray<coord_type>& coord) const {
        for (size_type d = 0; d < dim; ++d) {
            if (!periodicity(d) &&
                (coord[d] < range(d).first || coord[d] > range(d).second)) {
                throw std::domain_error(
                    "Given coordinate out of interpolation function "
                    "range!");
            }
        }
    }
};

#if __cplusplus < 201703L
template <typename T, std::size_t D, std::size_t O, typename U>
constexpr typename InterpolationFunction<T, D, O, U>::size_type
    InterpolationFunction<T, D, O, U>::order;
#endif

template <std::size_t O = std::size_t{3},
          typename T = double,
          typename U = double>
class InterpolationFunction1D
    : public InterpolationFunction<T, std::size_t{1}, O, U> {
   private:
    using base = InterpolationFunction<T, size_t{1}, O, U>;

    InterpolationFunction1D(const Mesh<T, 1>& values, bool periodic)
        : base({{periodic}},
               values,
               detail::unit_grid_range<U>(values.size(), periodic)) {}

   public:
    template <typename InputIter>
    InterpolationFunction1D(std::pair<InputIter, InputIter> f_range,
                            bool periodicity = false)
        : InterpolationFunction1D(Mesh<T, 1>(f_range), periodicity) {}

    template <typename C1, typename C2, typename InputIter>
    InterpolationFunction1D(std::pair<C1, C2> x_range,
                            std::pair<InputIter, InputIter> f_range,
                            bool periodicity = false)
        : base(periodicity, f_range, x_range) {}

    InterpolationFunction1D() = default;

    InterpolationFunction1D(const base& b) : base{b} {}
    InterpolationFunction1D(base&& b) : base{std::move(b)} {}
};

}  // namespace intp

#endif
