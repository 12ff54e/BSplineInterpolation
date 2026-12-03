#ifndef INTP_BSPLINE
#define INTP_BSPLINE

#include "Log.hpp"

#include <algorithm>  // upper_bound
#include <array>
#include <cmath>        // fmod
#include <functional>   // ref
#include <iterator>     // distance
#include <stdexcept>    // invalid_argument, logic_error
#include <type_traits>  // is_same, is_arithmatic
#include <vector>

#ifdef INTP_MULTITHREAD
#include "Parallel.hpp"
#endif

#include "Allocator.hpp"
#include "Mesh.hpp"
#include "detail/Knots.hpp"
#include "util.hpp"

namespace intp {

template <typename T, std::size_t D, std::size_t O, typename U>
class InterpolationFunctionTemplate;

/**
 * @brief B-Spline function
 *
 * @tparam T Type of control point
 * @tparam D Dimension
 */
template <typename T, std::size_t D, std::size_t O, typename U = double>
class BSpline {
   public:
    using spline_type = BSpline<T, D, O, U>;

    using size_type = std::size_t;
    using val_type = T;
    using knot_type = U;
    constexpr static size_type dim = D;
    constexpr static size_type order = O;

    using KnotContainer = std::vector<knot_type>;

    using ControlPointContainer =
        Mesh<val_type,
             dim,
             util::default_init_allocator<val_type, BufferAllocator<val_type>>>;
#ifdef INTP_CELL_LAYOUT
    using ControlPointCellContainer =
        Mesh<val_type,
             dim + 1,
             util::default_init_allocator<val_type, BufferAllocator<val_type>>>;
    using control_point_type = ControlPointCellContainer;
#else
    using control_point_type = ControlPointContainer;
#endif
    using SplinePoynomialCoefficientContainer =
        Mesh<val_type,
             dim + 1,
             util::default_init_allocator<val_type, BufferAllocator<val_type>>>;
    using poly_type = SplinePoynomialCoefficientContainer;

    using BaseSpline = std::array<knot_type, order + 1>;
    using base_poly_arr_type = BaseSpline;
    using base_poly_mat_type = std::array<BaseSpline, order + 1>;
    using diff_type = typename KnotContainer::iterator::difference_type;
    using knot_const_iterator = typename KnotContainer::const_iterator;

    // Container for dimension-wise storage
    template <typename T_>
    using DimArray = std::array<T_, dim>;

    using ext_ind_type = std::array<size_type, dim + 1>;

    /**
     * @brief Calculate values on base spline function.
     *
     * @param seg_idx_iter the iterator points to left knot point of a segment
     * @param x coordinate
     * @param spline_order order of base spline, defaulted to be spline function
     * order
     * @return a reference to local buffer
     */
    INTP_ALWAYS_INLINE const BaseSpline
    base_spline_value(size_type dim_ind,
                      knot_const_iterator seg_idx_iter,
                      knot_type x,
                      size_type spline_order = order) const {
        // uniform case, use polynominal expression instead of Cox-de Boor
        // algorithm
        if (uniformity(dim_ind, seg_idx_iter - knots_begin(dim_ind))) {
            // Since std::array::begin(), which is invoked inside
            // calc_uniform_poly_coef, is constexpr since c++17.
#if __cplusplus >= 201703L
            // But this requirement can be relaxed to c++14 if
            // calc_local_poly_coef is embedded into calc_uniform_poly_coef
            // completely. Nonetheless, I want calc_local_poly_coef being
            // reusable, and everyone should be happy to use c++20 nowadays
            // IMHO.
            constexpr auto poly_coef = calc_uniform_poly_coef();
#else
            // C++11 fallback, use function scope static to ensure poly_coef is
            // initialized only once
            const auto& poly_coef = uniform_poly_coef();
#endif

            BaseSpline base_spline{};
            const auto t = (x - *seg_idx_iter) * knot_spacing_inv(dim_ind);
            for (size_type i = 0; i <= order; ++i) {
                for (size_type j = 0; j <= spline_order; ++j) {
                    base_spline[i] =
                        util::factorial(order - j, order - spline_order) *
                            poly_coef[i][order - j] +
                        base_spline[i] * t;
                }
                base_spline[i] *=
                    util::pow(knot_spacing_inv(dim_ind), order - spline_order);
            }
            return base_spline;
        } else {
            return base_spline_value_helper(seg_idx_iter, x, spline_order);
        }
    }

    // Cox-de Boor Formula, extended for derivative calculation
    template <typename Iter>
    static CPP14_CONSTEXPR_ INTP_NOINLINE BaseSpline
    base_spline_value_helper(Iter seg_idx_iter,
                             knot_type x,
                             size_type spline_order) {
        using Contiguous = std::integral_constant<
            bool,
            std::is_pointer<Iter>::value ||
                std::is_same<Iter, knot_const_iterator>::value ||
                std::is_same<Iter, typename KnotContainer::iterator>::value>;
        return local_basis(seg_idx_iter, x, spline_order, Contiguous{});
    }

   private:
    template <typename Iter>
    static CPP14_CONSTEXPR_ BaseSpline local_basis(Iter span,
                                                   knot_type x,
                                                   size_type spline_order,
                                                   std::true_type) {
        BaseSpline weights{};
        detail::basis_weights<order>(&*span, x, spline_order, &weights[0]);
        return weights;
    }

    // Retain the public helper's random-access iterator contract. Only a
    // noncontiguous caller needs to gather the knot window on the host.
    template <typename Iter>
    static CPP14_CONSTEXPR_ BaseSpline local_basis(Iter span,
                                                   knot_type x,
                                                   size_type spline_order,
                                                   std::false_type) {
        using Knot = typename std::iterator_traits<Iter>::value_type;
        Knot window[2 * order + 2]{};
        // The two outer sentinel positions are never read by the recurrence.
        for (size_type i = 1; i <= 2 * order; ++i) {
            window[i] =
                span[static_cast<diff_type>(i) - static_cast<diff_type>(order)];
        }
        return local_basis(window + order, x, spline_order, std::true_type{});
    }

   public:
    static CPP17_CONSTEXPR_ base_poly_mat_type calc_uniform_poly_coef() {
        std::array<knot_type, 2 * order + 2> uniform_knots{};
        for (size_type i = 0; i < uniform_knots.size(); ++i) {
            uniform_knots[i] = i;
        }
        return calc_local_poly_coef(uniform_knots.begin() + order);
    }

    // C++11 fallback
    static const base_poly_mat_type& uniform_poly_coef() {
        static const auto poly_coef = calc_uniform_poly_coef();
        return poly_coef;
    }

    template <typename Iter>
    static CPP14_CONSTEXPR_ base_poly_mat_type
    calc_local_poly_coef(Iter seg_idx_iter) {
        base_poly_mat_type basic_poly_coef{};

        auto dx = seg_idx_iter[1] - seg_idx_iter[0];
        for (size_type d = 0; d <= order; ++d) {
            auto coef = base_spline_value_helper(seg_idx_iter, *seg_idx_iter,
                                                 order - d);
            const auto c =
                util::pow(dx, d) / static_cast<knot_type>(util::factorial(d));
            for (size_type i = 0; i <= order; ++i) {
                basic_poly_coef[i][d] = coef[i] * c;
            }
        }
        return basic_poly_coef;
    }

    // Recover coefficients on a unit-width span when the physical Taylor
    // expansion would multiply an unrepresentable width power by a derivative.
    static base_poly_mat_type cell_poly_coef(knot_const_iterator span) {
        const auto width = span[1] - span[0];
        if (order > 0 && width > knot_type{}) {
            const auto power = util::pow(width, order);
            if (power == knot_type{} || !std::isfinite(power)) {
                std::array<knot_type, 2 * order + 2> normalized;
                for (size_type j = 0; j < normalized.size(); ++j) {
                    const auto x = span[static_cast<diff_type>(j) -
                                        static_cast<diff_type>(order)];
                    normalized[j] =
                        detail::interval_ratio(x, span[0], span[1], span[0]);
                }
                return calc_local_poly_coef(normalized.data() + order);
            }
        }
        return calc_local_poly_coef(span);
    }

    /**
     * @brief Get the lower knot iter points to the segment where given x
     * locates. If x is out of range of knot vector, the iterator is rather
     * begin or end of knot vector.
     *
     * @param dim_ind specify the dimension
     * @param x coordinate
     * @param hint a hint for iter offset
     * @param last upper bound for the fallback knot search.
     * @return knot_const_iterator
     */
    INTP_ALWAYS_INLINE knot_const_iterator get_knot_iter(size_type dim_ind,
                                                         knot_type& x,
                                                         size_type hint,
                                                         size_type last) const {
        if (dim_ind >= dim || knots_[dim_ind].empty()) {
            throw std::logic_error(
                "Knot lookup requires a populated B-spline axis");
        }
        last = std::max(order, std::min(last, knots_num(dim_ind) - order - 2));
        hint = std::max(order, std::min(hint, last));
        if (periodicity_[dim_ind]) {
            const auto left = range(dim_ind).first;
            const auto right = range(dim_ind).second;
            x = detail::wrap_periodic(x, left, right);
            if (uniform_[dim_ind]) {
                const auto estimate =
                    (x - knots_[dim_ind].front()) * knot_spacing_inv_[dim_ind];
                // Clamp in coordinate precision before conversion. Even a
                // finite wrapped x can overflow the offset from a padded knot.
                hint = estimate >= static_cast<knot_type>(last) ? last
                       : estimate > static_cast<knot_type>(order)
                           ? static_cast<size_type>(estimate)
                           : order;
            }
        }
        const auto iter = knots_begin(dim_ind) + static_cast<diff_type>(hint);
#if defined(INTP_TRACE) && QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_TRACE
        if ((*iter > x || *(iter + 1) < x) && x >= range(dim_ind).first &&
            x <= range(dim_ind).second) {
            INTP_LOG_TRACE("Knot hint miss at dim = ", dim_ind,
                           ", hint = ", hint, ", x = ", x);
        }
#endif
        // I tried return the iter without checking, but the speed has no
        // significant improves.
        return *iter <= x && *(iter + 1) > x
                   // If the hint is accurate, use that iter
                   ? iter
                   // else, use binary search in the range of distinct knots
                   // (excluding beginning and ending knots that have same
                   // value)
                   : --(std::upper_bound(knots_begin(dim_ind) +
                                             static_cast<diff_type>(order + 1),
                                         knots_begin(dim_ind) +
                                             static_cast<diff_type>(last + 1),
                                         x));
    }

    INTP_ALWAYS_INLINE knot_const_iterator get_knot_iter(size_type dim_ind,
                                                         knot_type& x,
                                                         size_type hint) const {
        return get_knot_iter(dim_ind, x, hint, static_cast<size_type>(-1));
    }

    template <typename C, size_type... indices>
    inline DimArray<knot_const_iterator> get_knot_iters(
        util::index_sequence<indices...>,
        C&& coords) const {
        return {get_knot_iter(indices, std::get<0>(coords[indices]),
                              std::get<1>(coords[indices]))...};
    }

    /**
     * @brief Construct a new BSpline object, with periodicity of each dimension
     * specified.
     *
     */
    explicit BSpline(DimArray<bool> periodicity)
        : periodicity_(periodicity),
          control_points_(size_type{}),
          poly_coefs_(size_type{}) {}

    /**
     * @brief Basically the default constructor, initialize an empty, non-closed
     * B-Spline
     *
     */
    explicit BSpline() : BSpline(DimArray<bool>{}) {}

    template <typename... InputIters>
    BSpline(DimArray<bool> periodicity,
            ControlPointContainer ctrl_pts,
            std::pair<InputIters, InputIters>... knot_iter_pairs)
        : periodicity_(periodicity),
#ifdef INTP_CELL_LAYOUT
          control_points_(size_type{}),
#else
          control_points_(std::move(ctrl_pts)),
#endif
          poly_coefs_(size_type{}) {
        static_assert(sizeof...(InputIters) == dim,
                      "Provide one knot vector per dimension");
        size_type d = 0;
        (void)std::array<std::nullptr_t, dim>{
            (load_knots(d++, KnotContainer(knot_iter_pairs.first,
                                           knot_iter_pairs.second)),
             nullptr)...};
#ifdef INTP_CELL_LAYOUT
        load_ctrlPts(ctrl_pts);
#endif
    }

    template <typename... InputIters>
    BSpline(ControlPointContainer ctrl_points,
            std::pair<InputIters, InputIters>... knot_iter_pairs)
        : BSpline(DimArray<bool>{},
                  std::move(ctrl_points),
                  knot_iter_pairs...) {}

    BSpline(const BSpline&) = default;
    BSpline(BSpline&&) = default;

    BSpline& operator=(const BSpline& source) {
        if (this == &source) { return *this; }
        auto knots = source.knots_;
        control_point_type controls(size_type{},
                                    control_points_.get_allocator());
        poly_type polynomial(size_type{}, poly_coefs_.get_allocator());
        // Stage using the same copy-assignment allocator policy as the target.
        controls = source.control_points_;
        polynomial = source.poly_coefs_;
        try {
            publish_copy(control_points_, controls);
            publish_copy(poly_coefs_, polynomial);
        } catch (...) {
            // Allocators that propagate only on copy can still throw during
            // publication. Keep the old geometry available for a fresh load.
            control_points_.clear();
            poly_coefs_.clear();
            throw;
        }
        install_geometry(source, std::move(knots));
        return *this;
    }

    BSpline& operator=(BSpline&& source) noexcept(
        std::is_nothrow_move_assignable<control_point_type>::value &&
        std::is_nothrow_move_assignable<poly_type>::value &&
        std::is_nothrow_move_assignable<DimArray<KnotContainer>>::value &&
        std::is_nothrow_copy_assignable<DimArray<knot_type>>::value &&
        std::is_nothrow_move_assignable<
            DimArray<std::pair<knot_type, knot_type>>>::value) {
        if (this == &source) { return *this; }
        using Traits =
            std::allocator_traits<typename control_point_type::allocator_type>;
        if (!Traits::propagate_on_container_move_assignment::value &&
            (control_points_.get_allocator() !=
                 source.control_points_.get_allocator() ||
             poly_coefs_.get_allocator() !=
                 source.poly_coefs_.get_allocator())) {
            // Either transfer may allocate. Finish both before consuming
            // the source geometry or replacing the target's coefficients.
            control_point_type controls(source.control_points_,
                                        control_points_.get_allocator());
            poly_type polynomial(source.poly_coefs_,
                                 poly_coefs_.get_allocator());
            control_points_ = std::move(controls);
            poly_coefs_ = std::move(polynomial);
            source.control_points_.clear();
            source.poly_coefs_.clear();
        } else {
            control_points_ = std::move(source.control_points_);
            poly_coefs_ = std::move(source.poly_coefs_);
        }
        install_geometry(std::move(source), std::move(source.knots_));
        return *this;
    }

    template <typename C>
    typename std::enable_if<
        std::is_same<typename std::decay<C>::type, KnotContainer>::value,
        void>::type
    load_knots(size_type d, C&& knots) {
        load_knots(d, std::forward<C>(knots), false);
    }

    // Generated even-periodic interpolation grids carry one extra right knot.
    // With controls present their compact extent disambiguates both formats.
    template <typename C>
    typename std::enable_if<
        std::is_same<typename std::decay<C>::type, KnotContainer>::value,
        void>::type
    load_knots(size_type d, C&& knots, bool extra_periodic_knot) {
        if (d >= dim) { throw std::out_of_range("Invalid B-spline axis"); }
        if (control_points_.size() == 0 && has_polynomial()) {
            throw std::logic_error(
                "Load control points before changing knots after release");
        }
        if (extra_periodic_knot && !(periodicity(d) && order % 2 == 0)) {
            throw std::invalid_argument("Unexpected extra periodic knot");
        }
        if (knots.size() < 2 * (order + 1) + extra_periodic_knot) {
            throw std::invalid_argument("Too few B-spline knots");
        }
        const size_type padding = periodicity(d) ? 2 * order + 1 : order + 1;
        auto count = knots.size() - padding - extra_periodic_knot;
        if (control_points_.size() != 0) {
            count = control_extent(d);
            check_knot_count(d, knots.size(), count);
            if (extra_periodic_knot && knots.size() - padding - 1 != count) {
                throw std::invalid_argument("Inconsistent periodic knot count");
            }
        }
        // Stage after validation so a rejected update also preserves an
        // rvalue argument for the caller to retry.
        KnotContainer next(std::forward<C>(knots));
        knots_[d] = std::move(next);
        poly_coefs_.clear();
        set_knot_extent(d, count);
        uniform_[d] = false;
        knot_spacing_inv_[d] = knot_type{};
    }

    /** Mark a known uniform grid and cache its knot spacing. */
    void set_uniform(size_type d) {
        if (d >= dim) { throw std::out_of_range("Invalid B-spline axis"); }
        const auto& knots = knots_[d];
        if (knots.empty()) {
            throw std::logic_error("Load knots before marking an axis uniform");
        }
        // A minimal grid has no pair of interior knots. Its only span still
        // supplies a finite spacing (including the order-zero case).
        auto spacing = knots.size() > order + 2
                           ? knots[order + 2] - knots[order + 1]
                           : knot_type{};
        if (!(spacing > knot_type{})) {
            spacing = knots[order + 1] - knots[order];
        }
        if (!(spacing > knot_type{})) {
            throw std::invalid_argument(
                "Uniform B-spline spacing must be positive");
        }
        // Subnormal spacing may have no representable reciprocal. The basis
        // recurrence and binary search still work directly on those knots.
        const auto inverse = knot_type{1} / spacing;
        uniform_[d] = std::isfinite(inverse) && inverse > knot_type{};
        knot_spacing_inv_[d] = uniform_[d] ? inverse : knot_type{};
    }

#ifdef INTP_CELL_LAYOUT
    void load_ctrlPts(const ControlPointContainer& controls) {
        const auto shape = checked_control_shape(controls);
        auto next = controls.size()
                        ? generate_cell_layout(controls)
                        : control_point_type(size_type{},
                                             control_points_.get_allocator());
        install_controls(std::move(next));
        poly_coefs_.clear();
        update_knot_extents(shape);
    }
#else
    template <typename C>
    typename std::enable_if<std::is_same<typename std::decay<C>::type,
                                         ControlPointContainer>::value,
                            void>::type load_ctrlPts(C&& controls) {
        const auto shape = checked_control_shape(controls);
        install_controls(std::forward<C>(controls));
        poly_coefs_.clear();
        update_knot_extents(shape);
    }
#endif

    /**
     * @brief Compute polynomial coefficients from the stored control points.
     * Values and derivatives use these coefficients until knots or control
     * points are replaced. Calling this on an empty spline has no effect.
     * Existing coefficients are kept if control points have been released.
     */
    void generate_polynomial_form() {
        if (control_points_.size() == 0 || has_polynomial()) { return; }
        for (const auto& knots : knots_) {
            if (knots.empty()) {
                throw std::logic_error(
                    "Load knots before generating polynomials");
            }
        }
        poly_coefs_ = calc_spline_poly_coef(control_points_);
    }

    /**
     * @brief Free control-point storage after generating polynomial
     * coefficients. Values, derivatives and scaling keep using the polynomial
     * form. Evaluation proxies require control points. Load new control points
     * before changing knots. Repeated calls and empty splines have no effect.
     * @throws std::logic_error if nonempty controls have no polynomial form.
     */
    void release_control_points() {
        if (control_points_.size() == 0) { return; }
        if (!has_polynomial()) {
            throw std::logic_error(
                "Generate polynomial coefficients before releasing control "
                "points");
        }
        control_points_.clear();
    }

    // Multiplying every control point scales the spline and all of its
    // derivatives by the same factor without re-interpolating the mesh.
    void scale_control_points(knot_type factor) {
        if (!std::isfinite(factor)) {
            throw std::invalid_argument("B-spline scale factor must be finite");
        }
        if (noexcept(std::declval<val_type&>() =
                         factor * std::declval<val_type&>())) {
            scale_buffer(control_points_, factor);
            scale_buffer(poly_coefs_, factor);
        } else {
            // A user-defined product or assignment can throw mid-buffer.
            // Preserve both representations until both products complete.
            control_point_type controls(control_points_,
                                        control_points_.get_allocator());
            poly_type polynomial(poly_coefs_, poly_coefs_.get_allocator());
            scale_buffer(controls, factor);
            scale_buffer(polynomial, factor);
            control_points_ = std::move(controls);
            poly_coefs_ = std::move(polynomial);
        }
    }

    class PrecalculatedEvaluator {
       public:
        val_type operator()(const spline_type& spline) const {
            const auto& control_points = spline.control_points();
            if (control_points.size() == 0) {
                throw std::invalid_argument(
                    "B-spline evaluation proxy requires control points");
            }
            for (size_type d = 0; d < layout_dimensions_.size(); ++d) {
                if (control_points.dim_size(d) != layout_dimensions_[d]) {
                    throw std::invalid_argument(
                        "B-spline evaluation proxy used with an incompatible "
                        "grid");
                }
            }
            if (zero_) { return val_type{}; }

            val_type value{};
#ifdef INTP_CELL_LAYOUT
            auto cell_iter = control_points.begin() +
                             static_cast<std::ptrdiff_t>(total_offset_);
            for (size_type i = 0; i < coefficients_.size(); ++i) {
                value += coefficients_[i] * (*cell_iter++);
            }
#else
            size_type coefficient = 0;
            accumulate<0>(control_points.data(), 0, coefficient, value);
#endif
            return value;
        }

       private:
        friend class BSpline;

        std::array<knot_type, util::pow(order + 1, dim)> coefficients_{};
#ifdef INTP_CELL_LAYOUT
        std::array<size_type, dim + 1> layout_dimensions_{};
        size_type total_offset_{};
#else
        DimArray<size_type> layout_dimensions_{};
        // A constant spline needs only one complete control-point offset.
        std::array<std::array<size_type, order + 1>, order == 0 ? 1 : dim>
            axis_offsets_{};

        template <size_type axis>
        typename std::enable_if<(axis < dim && order != 0), void>::type
        accumulate(const val_type* controls,
                   size_type offset,
                   size_type& coefficient,
                   val_type& value) const {
            for (size_type j = 0; j <= order; ++j) {
                accumulate<axis + 1>(controls, offset + axis_offsets_[axis][j],
                                     coefficient, value);
            }
        }

        template <size_type axis>
        typename std::enable_if<(axis == dim || order == 0), void>::type
        accumulate(const val_type* controls,
                   size_type offset,
                   size_type& coefficient,
                   val_type& value) const {
            if CPP17_CONSTEXPR_ (order == 0) { offset = axis_offsets_[0][0]; }
            value += coefficients_[coefficient++] * controls[offset];
        }
#endif
        bool zero_{};
    };

    PrecalculatedEvaluator pre_calc_coef_helper(
        DimArray<std::tuple<knot_type, size_type, size_type>>
            coord_derivative_hint) const {
        // Knot extents retain the compact control shape in geometry-only and
        // polynomial-only splines, including either periodic padding
        // convention.
        for (const auto& knots : knots_) {
            if (knots.empty()) { return PrecalculatedEvaluator{}; }
        }
#ifdef INTP_CELL_LAYOUT
        return pre_calc_coef_(coord_derivative_hint,
                              cell_dimension(knot_extents_));
#else
        return pre_calc_coef_(coord_derivative_hint, knot_extents_);
#endif
    }

   private:
    friend class InterpolationFunctionTemplate<T, D, O, U>;

    PrecalculatedEvaluator pre_calc_coef_(
        DimArray<std::tuple<knot_type, size_type, size_type>>
            coord_derivative_hint,
        const MeshDimension<control_point_type::dim>& layout_dim) const {
        PrecalculatedEvaluator evaluator{};
        evaluator.layout_dimensions_ = layout_dim;
        if (layout_dim.size() == 0) { return evaluator; }

        DimArray<size_type> spline_order{};
        // zero check
        for (size_type d = 0; d < dim; ++d) {
            const size_type derivative_order =
                std::get<2>(coord_derivative_hint[d]);
            if (derivative_order > order) {
                evaluator.zero_ = true;
                return evaluator;
            }
            spline_order[d] = order - derivative_order;
        }

        using Indices = util::make_index_sequence<dim>;
        const auto knot_iters =
            get_knot_iters(Indices{}, coord_derivative_hint);
        const auto base_spline_values_1d = calc_base_spline_vals(
            Indices{}, knot_iters, spline_order, coord_derivative_hint);

#ifdef INTP_CELL_LAYOUT
        ext_ind_type cell_indices{};
        for (size_type d = 0; d < dim; ++d) {
            cell_indices[d] = static_cast<size_type>(
                                  distance(knots_begin(d), knot_iters[d])) -
                              order;
        }
        evaluator.total_offset_ = layout_dim.indexing(cell_indices);

        DimArray<size_type> local_indices{};
        for (size_type i = 0; i < evaluator.coefficients_.size(); ++i) {
            knot_type coefficient = 1;
            if CPP17_CONSTEXPR_ (dim == 1) {
                coefficient = base_spline_values_1d[0][i];
            } else {
                for (size_type d = 0; d < dim; ++d) {
                    if (local_indices[d] > order) {
                        local_indices[d] = 0;
                        local_indices[d + 1]++;
                    }
                    coefficient *= base_spline_values_1d[d][local_indices[d]];
                }
                local_indices[0]++;
            }
            evaluator.coefficients_[i] = coefficient;
        }
#else
        // Store wrapped element offsets, including each axis's row stride.
        size_type stride = 1;
        for (size_type r = dim; r > 0; --r) {
            const size_type d = r - 1;
            const auto first = static_cast<size_type>(
                                   distance(knots_begin(d), knot_iters[d])) -
                               order;
            for (size_type j = 0; j <= order; ++j) {
                const auto index = periodicity(d)
                                       ? (first + j) % layout_dim.dim_size(d)
                                       : first + j;
                if CPP17_CONSTEXPR_ (order == 0) {
                    evaluator.axis_offsets_[0][0] += index * stride;
                } else {
                    evaluator.axis_offsets_[d][j] = index * stride;
                }
            }
            stride *= layout_dim.dim_size(d);
        }
        // Match the direct row evaluator's last-axis-fast accumulation order.
        const MeshDimension<dim> local_dim(order + 1);
        for (size_type i = 0; i < evaluator.coefficients_.size(); ++i) {
            const auto indices = local_dim.dimwise_indices(i);
            knot_type coefficient = 1;
            for (size_type d = 0; d < dim; ++d) {
                coefficient *= base_spline_values_1d[d][indices[d]];
            }
            evaluator.coefficients_[i] = coefficient;
        }
#endif
        return evaluator;
    }

   public:
    // used mainly for testing
    PrecalculatedEvaluator pre_calc_coef(
        DimArray<std::tuple<knot_type, size_type>> coord_hint) const {
        DimArray<std::tuple<knot_type, size_type, size_type>> coord_deri_hint;
        for (size_type d = 0; d < dim; ++d) {
            std::get<0>(coord_deri_hint[d]) = std::get<0>(coord_hint[d]);
            std::get<1>(coord_deri_hint[d]) = std::get<1>(coord_hint[d]);
            std::get<2>(coord_deri_hint[d]) = 0;
        }
        return pre_calc_coef_helper(coord_deri_hint);
    }

    /**
     * @brief Get spline value at given pairs of coordinate and position hint
     * (hopefully lower knot point index of the segment where coordinate
     * locates, dimension wise).
     *
     */
    INTP_ALWAYS_INLINE val_type operator()(
        DimArray<std::pair<knot_type, size_type>> coord_with_hints) const {
        using Indices = util::make_index_sequence<dim>;
        require_values();
        // get knot point iter, it will modifies coordinate value into
        // interpolation range of periodic dimension.
        const auto knot_iters = get_knot_iters(Indices{}, coord_with_hints);

        if (has_polynomial()) {
            return calc_value_from_polynomial(Indices{}, knot_iters,
                                              coord_with_hints);
        }

        DimArray<size_type> spline_order{};
        spline_order.fill(order);
        return calc_value_from_spline(knot_iters, coord_with_hints,
                                      spline_order);
    }

    /**
     * @brief Get spline value at given coordinates
     *
     * @param coords a bunch of cartesian coordinates
     * @return val_type
     */
    val_type operator()(DimArray<double> coords) const {
        DimArray<std::pair<knot_type, size_type>> coord_with_hints;
        for (std::size_t d = 0; d < dim; ++d) {
            coord_with_hints[d] = {coords[d], order};
        }
        return operator()(coord_with_hints);
    }

    /**
     * @brief Get derivative value at given pairs of coordinate and position
     * hint (possibly lower knot point index of the segment where coordinate
     * locates, dimension wise).
     *
     * @param coord_deriOrder_hint_tuple a bunch of (coordinate, position hint,
     * derivative order) tuple
     * @return val_type
     */
    val_type derivative_at(DimArray<std::tuple<knot_type, size_type, size_type>>
                               coord_deriOrder_hint_tuple) const {
        require_values();
        // get spline order
        DimArray<size_type> spline_order;
        for (size_type d = 0; d < dim; ++d) {
            spline_order[d] =
                order >= std::get<2>(coord_deriOrder_hint_tuple[d])
                    ? order - std::get<2>(coord_deriOrder_hint_tuple[d])
                    : order + 1;
            // use order + 1 to indicate overflow
        }

        // if derivative order is larger than spline order, derivative is 0.
        for (auto o : spline_order) {
            if (o > order) { return val_type{}; }
        }

        using Indices = util::make_index_sequence<dim>;
        // get knot point iter (out of boundary check also conducted here)
        const auto knot_iters =
            get_knot_iters(Indices{}, coord_deriOrder_hint_tuple);

        if (has_polynomial()) {
            return calc_derivative_from_polynomial(Indices{}, knot_iters,
                                                   coord_deriOrder_hint_tuple);
        }

        return calc_value_from_spline(knot_iters, coord_deriOrder_hint_tuple,
                                      spline_order);
    }

    /**
     * @brief Get derivative value at given coordinates
     *
     * @param coord_deriOrders a bunch of (coordinate, derivative order) tuple
     * @return val_type
     */
    val_type derivative_at(
        DimArray<std::pair<knot_type, size_type>> coord_deriOrders) const {
        DimArray<std::tuple<knot_type, size_type, size_type>>
            coord_deriOrder_hint_tuple;
        for (std::size_t d = 0; d < dim; ++d) {
            coord_deriOrder_hint_tuple[d] = {std::get<0>(coord_deriOrders[d]),
                                             order,
                                             std::get<1>(coord_deriOrders[d])};
        }
        return derivative_at(coord_deriOrder_hint_tuple);
    }

    // iterators

    /**
     * @brief Returns a read-only (constant) iterator that points to the
     *  first element in the knot vector of one dimension.
     *
     * @param dim_ind dimension index
     */
    inline knot_const_iterator knots_begin(size_type dim_ind) const {
        return knots_[dim_ind].cbegin();
    }
    /**
     * @brief Returns a read-only (constant) iterator that points to the
     *  first element in the knot vector of one dimension.
     *
     * @param dim_ind dimension index
     */
    inline knot_const_iterator knots_end(size_type dim_ind) const {
        return knots_[dim_ind].cend();
    }

    // properties

    inline const control_point_type& control_points() const {
        return control_points_;
    }

    inline const poly_type& polynomial_coef() const { return poly_coefs_; }

    /**
     * @brief Get range of one dimension
     *
     */
    inline const std::pair<knot_type, knot_type>& range(
        size_type dim_ind) const {
        return range_[dim_ind];
    }

    /**
     * @brief Get knot number of one dimension
     *
     */
    inline size_type knots_num(size_type dim_ind) const {
        return knots_[dim_ind].size();
    }

    /**
     * @brief Get periodicity of one dimension
     *
     * @param dim_ind dimension index
     * @return a bool
     */
    inline bool periodicity(size_type dim_ind) const {
        return periodicity_[dim_ind];
    }

    /**
     * @brief Whether all BSpline base function on given interval is uniform
     *
     * @param dim_ind dimension index
     * @param knot_ind knot index to the left of given interval
     */
    inline bool uniformity(size_type dim_ind, diff_type knot_ind) const {
        return uniform_[dim_ind] &&
               (periodicity(dim_ind) ||
                (knot_ind > 2 * order &&
                 knot_ind < knots_num(dim_ind) - 2 * (order + 1)));
    }

    inline knot_type knot_spacing_inv(size_type dim_ind) const {
        return knot_spacing_inv_[dim_ind];
    }

    inline constexpr size_type get_order() const { return order; }

    inline bool has_polynomial() const { return poly_coefs_.size() > 0; }

#ifdef INTP_DEBUG
    void debug_output() const {
        INTP_LOG_DEBUG_LAZY([&](std::ostream& out) {
            out << "Control Points (raw data):\n";
            out.precision(17);
            size_type idx = 0;
            for (const auto& v : control_points_) {
                out << v << ' ';
                if (++idx % control_points_.dim_size(dim - 1) == 0) {
                    out << '\n';
                }
            }
        });
    }
#endif

   private:
    DimArray<bool> periodicity_;
    DimArray<bool> uniform_{};

    // Used only in uniform case
    DimArray<knot_type> knot_spacing_inv_{};
    DimArray<KnotContainer> knots_;
#ifdef INTP_CELL_LAYOUT
    ControlPointCellContainer control_points_;
#else
    ControlPointContainer control_points_;
#endif
    poly_type poly_coefs_;

    DimArray<std::pair<knot_type, knot_type>> range_;

    constexpr static size_type buf_size_ = util::pow(order + 1, dim);

    // maximum stack buffer size
    // This buffer is for storing weights when calculating spline derivative
    // value.
    constexpr static size_type MAX_BUF_SIZE_ = 1000;

    // auxiliary methods

    /**
     * @brief Calculate base spline value of each dimension
     *
     */
    template <typename C, size_type... indices>
    inline DimArray<BaseSpline> calc_base_spline_vals(
        util::index_sequence<indices...>,
        const DimArray<knot_const_iterator>& knot_iters,
        const DimArray<size_type>& spline_order,
        const C& coords) const {
        return {base_spline_value(indices, knot_iters[indices],
                                  std::get<0>(coords[indices]),
                                  spline_order[indices])...};
    }

    // The number of compact controls implied by each loaded knot vector.
    // Zero marks a missing axis during incremental construction.
    MeshDimension<dim> knot_extents_{size_type{}};

    void require_values() const {
        if (control_points_.size() == 0 && !has_polynomial()) {
            throw std::logic_error("B-spline evaluation requires coefficients");
        }
    }

    template <typename M>
    static void publish_copy(M& target, M& staged) {
        using Traits = std::allocator_traits<typename M::allocator_type>;
        if (Traits::propagate_on_container_copy_assignment::value &&
            !Traits::propagate_on_container_move_assignment::value &&
            target.get_allocator() != staged.get_allocator()) {
            target = staged;
        } else {
            target = std::move(staged);
        }
    }

    template <typename M>
    static void scale_buffer(M& mesh, knot_type factor) {
        auto* values = mesh.data();
        for (size_type i = 0; i < mesh.size(); ++i) {
            values[i] = factor * values[i];
        }
    }

    void install_controls(const control_point_type& controls) {
        control_point_type staged(size_type{}, control_points_.get_allocator());
        staged = controls;
        try {
            publish_copy(control_points_, staged);
        } catch (...) {
            control_points_.clear();
            throw;
        }
    }

    void install_controls(control_point_type&& controls) {
        // A move into the target allocator can allocate and transfer elements.
        // Stage it so a throwing transfer cannot partially replace live data.
        control_point_type staged(size_type{}, control_points_.get_allocator());
        staged = std::move(controls);
        control_points_ = std::move(staged);
    }

    template <typename Source>
    void install_geometry(Source&& source, DimArray<KnotContainer>&& knots) {
        knots_ = std::move(knots);
        periodicity_ = source.periodicity_;
        uniform_ = source.uniform_;
        knot_spacing_inv_ = source.knot_spacing_inv_;
        range_ = std::forward<Source>(source).range_;
        knot_extents_ = source.knot_extents_;
    }

    size_type control_extent(size_type d) const {
#ifdef INTP_CELL_LAYOUT
        return control_points_.dim_size(d) + (d == dim - 1 ? 0 : order) -
               (periodicity(d) ? order : 0);
#else
        return control_points_.dim_size(d);
#endif
    }

    void check_knot_count(size_type d,
                          size_type knots,
                          size_type controls) const {
        const auto padding = periodicity(d) ? 2 * order + 1 : order + 1;
        if (knots < padding || knots - padding < controls ||
            knots - padding - controls >
                (periodicity(d) && order % 2 == 0 ? 1u : 0u)) {
            throw std::invalid_argument(
                "Incompatible B-spline knots and controls");
        }
    }

    MeshDimension<dim> checked_control_shape(
        const ControlPointContainer& controls) const {
        if (controls.size() == 0) { return MeshDimension<dim>(size_type{}); }
        for (size_type d = 0; d < dim; ++d) {
            auto count = controls.dim_size(d);
            if (count == 0 || (!periodicity(d) && count <= order)) {
                throw std::invalid_argument("Too few B-spline control points");
            }
            if (!knots_[d].empty()) {
                check_knot_count(d, knots_[d].size(), count);
            }
        }
        return controls.dimension();
    }

    void set_knot_extent(size_type d, size_type count) {
        knot_extents_.dim_size(d) = count;
        const auto last = count + (periodicity(d) ? order : 0);
        range_[d] = {knots_[d][order], knots_[d][last]};
    }

    void update_knot_extents(const MeshDimension<dim>& shape) {
        if (control_points_.size() == 0) { return; }
        for (size_type d = 0; d < dim; ++d) {
            if (!knots_[d].empty()) { set_knot_extent(d, shape.dim_size(d)); }
        }
    }

#ifdef INTP_CELL_LAYOUT
    MeshDimension<dim + 1> cell_dimension(
        const MeshDimension<dim>& shape) const {
        MeshDimension<dim + 1> cell_dim(util::pow(order + 1, dim - 1));
        for (size_type d = 0; d < dim; ++d) {
            cell_dim.dim_size(d) = shape.dim_size(d) +
                                   (periodicity(d) ? order : 0) -
                                   (d == dim - 1 ? 0 : order);
        }
        return cell_dim;
    }

    ControlPointCellContainer generate_cell_layout(
        const ControlPointContainer& ctrl_pts) const {
        const auto cell_container_dim = cell_dimension(ctrl_pts.dimension());

        // Size of the last two dimension of control point cell container. The
        // (dim-1)th dimention of cell container has the same length (order
        // points more in periodic case) as the last dimension (which is also
        // the (dim-1)th dimension) of the origin container, while other
        // dimensions are #order shorter, except the last dimension with length
        // (order+1)^(dim-1).
        const auto line_size = cell_container_dim.dim_size(dim - 1) *
                               cell_container_dim.dim_size(dim);

        ControlPointCellContainer control_point_cell(cell_container_dim);
        // size of hyperplane orthogonal to last 2 dimension
        const size_type hyper_surface_size =
            control_point_cell.size() / line_size;

        auto fill_cell = [&](size_type begin, size_type end) {
            // iterate over hyperplane
            for (size_type h_ind = begin; h_ind < end; ++h_ind) {
                const auto ind_arr_on_hyper_surface =
                    control_point_cell.dimension().dimwise_indices(h_ind *
                                                                   line_size);
                const auto line_begin =
                    control_point_cell.begin(dim - 1, ind_arr_on_hyper_surface);
                const auto line_end =
                    control_point_cell.end(dim - 1, ind_arr_on_hyper_surface);
                // iterate along the (dim-1)th dimension
                for (auto iter = line_begin; iter != line_end; ++iter) {
                    auto cell_ind_arr = control_point_cell.iter_indices(iter);
                    MeshDimension<dim - 1> cell_dim(order + 1);
                    // iterate the (dim)th dimension
                    for (size_type i = 0; i < cell_dim.size(); ++i) {
                        auto local_shift_ind = cell_dim.dimwise_indices(i);
                        cell_ind_arr[dim] = i;
                        auto cp_ind_arr =
                            typename ControlPointContainer::index_type{};
                        for (size_type d = 0; d < dim; ++d) {
                            cp_ind_arr[d] =
                                (cell_ind_arr[d] +
                                 (d == dim - 1
                                      ? 0
                                      : local_shift_ind[dim - 2 - d])) %
                                ctrl_pts.dim_size(d);
                        }
                        control_point_cell(cell_ind_arr) = ctrl_pts(cp_ind_arr);
                    }
                }
            }
        };
#ifdef INTP_MULTITHREAD
        const size_type block_num = static_cast<size_type>(
            std::sqrt(static_cast<double>(hyper_surface_size)));
        const size_type task_per_block =
            block_num == 0 ? 1 : hyper_surface_size / block_num;
        intp::parallel_for(hyper_surface_size, task_per_block, fill_cell);
#else
        fill_cell(0, hyper_surface_size);
#endif  // INTP_MULTITHREAD
        return control_point_cell;
    }
#endif  // INTP_CELL_LAYOUT

    /**
     * @brief Convert control points to coefficients of spline polynomial. When
     * evaluating the spline function, using polynomial should be faster,
     * especially for low dimension case.
     */
    poly_type calc_spline_poly_coef(const control_point_type& ctrl_pts) const {
        if (ctrl_pts.size() == 0) { return poly_type(size_type{}); }

        // Determine the dimension
        MeshDimension<dim + 1> coef_dim(buf_size_);
        for (size_type d = 0; d < dim; ++d) {
            coef_dim.dim_size(d) =
#ifdef INTP_CELL_LAYOUT
                ctrl_pts.dim_size(d) - (d == dim - 1 ? order : 0);
#else
                ctrl_pts.dim_size(d) - (periodicity(d) ? 0 : order);
#endif
        }
        poly_type polynomial_coef(coef_dim);
        const auto& uniform_poly = uniform_poly_coef();

        auto fill_cell = [this, &polynomial_coef, &ctrl_pts, coef_dim,
                          &uniform_poly](size_type begin, size_type end) {
            // Scratch storage for intermediate contractions and row-layout
            // control points.
            std::array<val_type, buf_size_> local_cp;
            // Storage for 1D polynomial coefficient of each dimension, the
            // layout is (dim, base_index, order)
            DimArray<base_poly_mat_type> poly_1d;
            DimArray<const base_poly_mat_type*> poly_1d_ptr{};
            DimArray<size_type> previous_indices{};
            // Each cell stores buf_size_ = (order+1)^dim polynomial
            // coefficients.
            auto indices = coef_dim.dimwise_indices(begin * buf_size_);
            std::array<size_type, dim + 1> acc_size{1};
            for (size_type d = 1; d < dim + 1; ++d) {
                acc_size[d] = acc_size[d - 1] * (order + 1);
            }
            for (size_type i = begin; i < end; ++i) {
                // The local control-point block has dimension 0 fastest.
#ifdef INTP_CELL_LAYOUT
                const auto* source_ptr =
                    ctrl_pts.data() + ctrl_pts.dimension().indexing(indices);
#else
                {
                    typename ControlPointContainer::index_type cp_indices;
                    DimArray<size_type> local_indices{};

                    for (size_type j = 0, local_cp_ind = 0;
                         j < coef_dim.dim_size(dim); ++j, ++local_indices[0],
                                   local_cp_ind += acc_size[dim - 1]) {
                        for (size_type d = 0; d < dim; ++d) {
                            const size_type r_d = dim - d - 1;
                            if (local_indices[d] > order) {
                                local_indices[d] = 0;
                                local_indices[d + 1]++;
                                local_cp_ind = local_cp_ind -
                                               acc_size[r_d + 1] +
                                               acc_size[r_d - 1];
                            }
                            cp_indices[r_d] =
                                (indices[r_d] + local_indices[d]) %
                                ctrl_pts.dim_size(r_d);
                        }
                        // Read in row-major order; store in
                        // column-major order
                        local_cp[local_cp_ind] = ctrl_pts(cp_indices);
                    }
                }
                const auto* source_ptr = local_cp.data();
#endif
                auto* target_poly_coef_ptr =
                    polynomial_coef.data() + i * buf_size_;

                for (size_type d = 0; d < dim; ++d) {
                    // Reuse each dimension's basis until its cell index
                    // changes, since most of time only the last dimension
                    // increases
                    if (i != begin && indices[d] == previous_indices[d]) {
                        continue;
                    }
                    previous_indices[d] = indices[d];
                    if (uniformity(d, indices[d] + order)) {
                        poly_1d_ptr[d] = &uniform_poly;
                    } else {
                        poly_1d[d] =
                            cell_poly_coef(knots_begin(d) + indices[d] + order);
                        poly_1d_ptr[d] = &poly_1d[d];
                    }
                }

                // Calculating polynomial coefficients T from control
                // points C is done by performing a contraction between
                // a rank-dim tensor and dim rank-2 tensor, i.e.
                // T_{lmn...} =
                // \sum_{abc...}{C_{abc...}*P_{1al}*P_{2bm}*P_{3cn}*...}

                // Per advice of GPT-6-Astra, transform control points
                // as a whole, one contraction in a time, rather than
                // calculating each component of T one by one, reducing
                // work from approximately O((order+1)^(2*dim)) to
                decltype(local_cp) poly_buffer;
                // ping-ping buffer named before-after
                const auto* before_ptr = source_ptr;
                for (size_type d = 0; d < dim; ++d) {
                    // write to polynomial_coef directly in last step
                    auto* after_ptr = d + 1 == dim
                                          ? target_poly_coef_ptr
                                          : (d % 2 == 0 ? poly_buffer.data()
                                                        : local_cp.data());
                    const auto& basis = *poly_1d_ptr[d];
                    // The non-contract indices is called a "group" (formally
                    // speaking, a linear subspace) here. The last index get
                    // contracted first
                    constexpr auto group_size = util::pow(order + 1, dim - 1);
                    for (size_type j = 0; j < group_size; ++j) {
                        std::array<val_type, order + 1> coefs{};
                        for (size_type k = 0; k < order + 1; ++k) {
                            for (size_type l = 0; l < order + 1; ++l) {
                                coefs[l] += before_ptr[j * (order + 1) + k] *
                                            basis[k][l];
                            }
                        }
                        // Indices are rotated to the right, contracted index
                        // become the first
                        for (size_type k = 0; k < order + 1; ++k) {
                            after_ptr[j + k * group_size] = coefs[k];
                        }
                    }
                    before_ptr = after_ptr;
                }
                // go to next cell
                for (size_type d = dim; d-- > 0;) {
                    if (++indices[d] < coef_dim.dim_size(d)) { break; }
                    indices[d] = 0;
                }
            }
        };

        // "cell" is a set of buf_size_ coefficients that being calculated
        // together
        const auto cell_num = polynomial_coef.size() / buf_size_;
#ifdef INTP_MULTITHREAD
        // Default grain keeps task overhead bounded. Custom backends may
        // repartition the range to suit their worker budget.
        constexpr size_type max_task_num = 256;
        // Aim for at least 4096 coefficients per default chunk, except the
        // last one, and no more than max_task_num chunks.
        const auto cell_per_tasks =
            std::max<size_type>((1 << 12) / buf_size_,
                                (cell_num + max_task_num - 1) / max_task_num);
        intp::parallel_for(cell_num, std::max<size_type>(1, cell_per_tasks),
                           fill_cell);
#else
        fill_cell(0, cell_num);
#endif

        return polynomial_coef;
    }

    template <size_type... Indices>
    inline val_type calc_value_from_polynomial(
        util::index_sequence<Indices...>,
        DimArray<knot_const_iterator> knot_iters,
        DimArray<std::pair<knot_type, size_type>> coord_with_hints) const {
        if CPP17_CONSTEXPR_ (order == 0) {
            // The final constant cell may consist of the upper endpoint alone.
            return poly_coefs_(
                ext_ind_type{static_cast<size_type>(knot_iters[Indices] -
                                                    knots_begin(Indices))...,
                             0});
        }
        DimArray<knot_type> ts{detail::interval_ratio(
            std::get<0>(coord_with_hints[Indices]), knot_iters[Indices][0],
            knot_iters[Indices][1], knot_iters[Indices][0])...};

        DimArray<val_type> buffer{};
        DimArray<size_type> local_indices{};  // an (order+1)-radix counter
        // the end of local polynomial coefficients
        auto poly_iter = poly_coefs_.end(
            dim, ext_ind_type{
                     (std::distance(knots_begin(Indices), knot_iters[Indices]) -
                      order)...,
                     0});
        // Qin's algorithm for multi-var polynomial evaluation
        for (size_type i = 0; i < buf_size_; i += order + 1) {
            // unroll 1st dimension by hand
            for (size_type j = 0; j < order + 1; ++j) {
                buffer[0] = *--poly_iter + buffer[0] * ts[0];
            }
            for (size_type d = 1; d < dim; ++d) {
                buffer[d] = buffer[d - 1] + buffer[d] * ts[d];
                buffer[d - 1] = val_type{};
                if (local_indices[d]++ != order) { break; }
                local_indices[d] = 0;
            }
        }

        return buffer.back();
    }

    template <size_type... Indices>
    inline val_type calc_derivative_from_polynomial(
        util::index_sequence<Indices...>,
        DimArray<knot_const_iterator> knot_iters,
        DimArray<std::tuple<knot_type, size_type, size_type>>
            coord_deri_hint_tuple) const {
        using util::factorial;

        if CPP17_CONSTEXPR_ (order == 0) {
            // The final constant cell may consist of the upper endpoint alone.
            return poly_coefs_(
                ext_ind_type{static_cast<size_type>(knot_iters[Indices] -
                                                    knots_begin(Indices))...,
                             0});
        }
        DimArray<size_type> deri_order{};
        DimArray<knot_type> ts{};
        auto poly_size = size_type{1};
        auto deri_coef = knot_type{1};
        for (size_type d = 0; d < dim; ++d) {
            deri_order[d] = std::get<2>(coord_deri_hint_tuple[d]);
            poly_size *= order + 1 - deri_order[d];
            const auto span = knot_iters[d];
            const auto dx_inv = detail::interval_ratio(
                knot_type{1}, knot_type{}, span[1], span[0]);
            deri_coef *= util::pow(dx_inv, deri_order[d]);
            ts[d] =
                detail::interval_ratio(std::get<0>(coord_deri_hint_tuple[d]),
                                       span[0], span[1], span[0]);
        }

        DimArray<val_type> buffer{};
        DimArray<size_type> local_indices{};  // an (order+1)-radix counter
        auto poly_iter = poly_coefs_.end(
            dim, ext_ind_type{
                     (std::distance(knots_begin(Indices), knot_iters[Indices]) -
                      order)...,
                     0});
        for (size_type i = 0; i < poly_size; i += order + 1 - deri_order[0]) {
            // unroll 1st dimension by hand
            for (size_type j = 0; j < order + 1 - deri_order[0]; ++j) {
                buffer[0] = static_cast<knot_type>(
                                factorial(order - j, deri_order[0])) *
                                *--poly_iter +
                            buffer[0] * ts[0];
            }
            poly_iter -= deri_order[0];
            for (size_type d = 1; d < dim; ++d) {
                buffer[d] = static_cast<knot_type>(factorial(
                                order - local_indices[d], deri_order[d])) *
                                buffer[d - 1] +
                            buffer[d] * ts[d];
                buffer[d - 1] = val_type{};
                if (local_indices[d]++ < order - deri_order[d]) { break; }
                local_indices[d] = 0;
                poly_iter -= deri_order[d] * util::pow(order + 1, d);
            }
        }

        return buffer.back() * deri_coef;
    }

    template <typename C>
    INTP_NOINLINE val_type
    calc_value_from_spline(DimArray<knot_const_iterator> knot_iters,
                           C coords,
                           DimArray<size_type> spline_order) const {
        using Indices = util::make_index_sequence<dim>;
        // calculate basic spline
        const auto base_spline_values_1d =
            calc_base_spline_vals(Indices{}, knot_iters, spline_order, coords);

        // combine control points and basic spline values to get spline
        // value
        val_type v{};
#ifdef INTP_CELL_LAYOUT
        ext_ind_type ind_arr{};
        for (size_type d = 0; d < dim; ++d) {
            ind_arr[d] = static_cast<size_type>(
                             distance(knots_begin(d), knot_iters[d])) -
                         order;
        }
        auto cell_iter = control_points_.begin(dim, ind_arr);
        for (size_type i = 0; i < buf_size_; ++i) {
            auto coef = *cell_iter++;
            for (size_type d = 0, combined_ind = i; d < dim; ++d) {
                coef *= base_spline_values_1d[d][combined_ind % (order + 1)];
                combined_ind /= (order + 1);
            }
            v += coef;
        }
#else
        MeshDimension<dim> local_mesh_dim(order + 1);
        for (size_type i = 0; i < buf_size_; ++i) {
            DimArray<size_type> ind_arr = local_mesh_dim.dimwise_indices(i);

            knot_type coef = 1;
            for (size_type d = 0; d < dim; ++d) {
                coef *= base_spline_values_1d[d][ind_arr[d]];

                // Shift index array according to knot iter of each
                // dimension. When the coordinate is out of range in some
                // dimensions, the corresponding iterator was set to be
                // begin or end iterator of knot vector in `get_knot_iters`
                // method and it will be treated separately.
                ind_arr[d] += knot_iters[d] == knots_begin(d) ? 0
                              : knot_iters[d] == knots_end(d)
                                  ? control_points_.dim_size(d) - order - 1
                                  : static_cast<size_type>(distance(
                                        knots_begin(d), knot_iters[d])) -
                                        order;

                // check periodicity, put out-of-right-boundary index to
                // left
                if (periodicity_[d]) {
                    ind_arr[d] %= control_points_.dim_size(d);
                }
            }

            v += coef * control_points_(ind_arr);
        }
#endif

        return v;
    }
};

#if __cplusplus < 201703L
template <typename T, std::size_t D, std::size_t O, typename U>
constexpr typename BSpline<T, D, O, U>::size_type BSpline<T, D, O, U>::order;
#endif

}  // namespace intp

#endif
