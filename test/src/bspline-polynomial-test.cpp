#include "Assertion.hpp"
#include "bsintp/BSpline.hpp"

#include <array>
#include <cmath>
#include <vector>

namespace {

void check_close(double actual, double expected, Assertion& assertion) {
    assertion(std::abs(actual - expected) < 2e-10 * (1. + std::abs(expected)),
              "Polynomial evaluation must match the B-spline basis");
}

template <typename Spline>
void check_proxy(
    const Spline& spline,
    const Spline& reference,
    const typename Spline::template DimArray<std::pair<double, std::size_t>>&
        coords,
    Assertion& assertion) {
    typename Spline::template DimArray<
        std::tuple<double, std::size_t, std::size_t>>
        hints;
    for (std::size_t d = 0; d < Spline::dim; ++d) {
        hints[d] =
            std::make_tuple(coords[d].first, Spline::order, coords[d].second);
    }
    const auto proxy = reference.pre_calc_coef_helper(hints);
    check_close(proxy(reference), reference.derivative_at(coords), assertion);
    if (spline.control_points().size() != 0) {
        check_close(proxy(spline), spline.derivative_at(coords), assertion);
    } else {
        const auto after_release = spline.pre_calc_coef_helper(hints);
        for (const auto& evaluator : {proxy, after_release}) {
            bool rejected = false;
            try {
                evaluator(spline);
            } catch (const std::invalid_argument&) { rejected = true; }
            assertion(rejected, "Proxies must reject released control points");
        }
        check_close(after_release(reference), reference.derivative_at(coords),
                    assertion);
    }
}

template <typename Spline>
void check_splines(const Spline& actual,
                   const Spline& expected,
                   Assertion& assertion) {
    const std::array<double, 5> fractions{{-.125, 0., .375, 1., 1.125}};
    const intp::MeshDimension<Spline::dim> samples(fractions.size());
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto indices = samples.dimwise_indices(i);
        // Sample the added proxy checks on diagonals and lines through the
        // middle sample. Keep the full Cartesian polynomial checks below.
        bool diagonal = true;
        std::size_t off_center = 0;
        for (std::size_t d = 0; d < Spline::dim; ++d) {
            diagonal = diagonal && indices[d] == indices[0];
            off_center += indices[d] != fractions.size() / 2;
        }
        const bool check_proxies = diagonal || off_center <= 1;
        typename Spline::template DimArray<double> coords;
        typename Spline::template DimArray<std::pair<double, std::size_t>>
            derivatives;
        for (std::size_t d = 0; d < Spline::dim; ++d) {
            const auto range = expected.range(d);
            coords[d] = range.first +
                        fractions[indices[d]] * (range.second - range.first);
            derivatives[d] = {coords[d], 0};
        }
        check_close(actual(coords), expected(coords), assertion);
        if (check_proxies) {
            check_proxy(actual, expected, derivatives, assertion);
        }
        for (std::size_t d = 0; d < Spline::dim; ++d) {
            for (std::size_t n = 1; n <= Spline::order + 1; ++n) {
                derivatives[d].second = n;
                check_close(actual.derivative_at(derivatives),
                            expected.derivative_at(derivatives), assertion);
                if (check_proxies) {
                    check_proxy(actual, expected, derivatives, assertion);
                }
            }
            derivatives[d].second = 0;
        }
        for (auto& derivative : derivatives) { derivative.second = 1; }
        check_close(actual.derivative_at(derivatives),
                    expected.derivative_at(derivatives), assertion);
        if (check_proxies) {
            check_proxy(actual, expected, derivatives, assertion);
        }
    }
}

std::vector<double> make_knots(std::size_t count,
                               std::size_t order,
                               bool periodic,
                               bool uniform) {
    const auto cells = periodic ? count : count - order;
    std::vector<double> breaks(cells + 1);
    for (std::size_t i = 0; i < cells; ++i) {
        breaks[i + 1] = breaks[i] + (uniform ? .5 : .25 + .125 * (i % 3));
    }
    std::vector<double> knots;
    if (periodic) {
        knots.resize(count + 2 * order + 1);
        for (std::size_t i = 0; i < knots.size(); ++i) {
            const auto offset = static_cast<int>(i) - static_cast<int>(order);
            const auto n = static_cast<int>(count);
            const auto cycle = offset < 0 ? (offset - n + 1) / n : offset / n;
            knots[i] = cycle * breaks.back() + breaks[offset - cycle * n];
        }
    } else {
        knots.assign(order + 1, breaks.front());
        knots.insert(knots.end(), breaks.begin() + 1, breaks.end() - 1);
        knots.insert(knots.end(), order + 1, breaks.back());
    }
    return knots;
}

template <typename Spline, std::size_t... d>
Spline make_spline(
    const typename Spline::ControlPointContainer& cp,
    const std::array<typename Spline::KnotContainer, Spline::dim>& knots,
    typename Spline::template DimArray<bool> periodicity,
    intp::util::index_sequence<d...>) {
    return Spline(periodicity, cp, intp::util::get_range(knots[d])...);
}

template <std::size_t dim, std::size_t order>
void check_layout(Assertion& assertion) {
    using Spline = intp::BSpline<double, dim, order>;
    intp::MeshDimension<dim> dimensions;
    for (std::size_t d = 0; d < dim; ++d) {
        dimensions.dim_size(d) = order + 4 + d;
    }
    typename Spline::ControlPointContainer cp(dimensions);
    for (std::size_t i = 0; i < cp.size(); ++i) {
        cp.data()[i] = std::sin(.7 * i) + .25 * (i % 7) - .13 * (i % 11);
    }
    for (const bool uniform : {false, true}) {
        for (std::size_t mask = 0; mask < (std::size_t{1} << dim); ++mask) {
            typename Spline::template DimArray<bool> periodicity;
            std::array<typename Spline::KnotContainer, dim> knots;
            for (std::size_t d = 0; d < dim; ++d) {
                periodicity[d] = (mask & (std::size_t{1} << d)) != 0;
                knots[d] =
                    make_knots(cp.dim_size(d), order, periodicity[d], uniform);
            }
            auto spline = make_spline<Spline>(
                cp, knots, periodicity, intp::util::make_index_sequence<dim>{});
            if (uniform) {
                for (std::size_t d = 0; d < dim; ++d) { spline.set_uniform(d); }
            }
            assertion(!spline.has_polynomial(),
                      "Construction must leave polynomial coefficients empty");
            const auto reference = spline;
            spline.generate_polynomial_form();
            assertion(
                spline.has_polynomial(),
                "Explicit calculation must store polynomial coefficients");
            for (std::size_t d = 0; d < dim; ++d) {
                assertion(spline.polynomial_coef().dim_size(d) ==
                              cp.dim_size(d) - (periodicity[d] ? 0 : order),
                          "Coefficient grid must contain one block per cell");
            }
            assertion(spline.polynomial_coef().dim_size(dim) ==
                          intp::util::pow(order + 1, dim),
                      "Each cell must store every polynomial coefficient");
            check_splines(spline, reference, assertion);
            const auto* coefficients = spline.polynomial_coef().data();
            spline.release_control_points();
            spline.release_control_points();
            spline.generate_polynomial_form();
            assertion(spline.control_points().size() == 0 &&
                          spline.has_polynomial() &&
                          spline.polynomial_coef().data() == coefficients,
                      "Release must keep the existing polynomial coefficients");
            check_splines(spline, reference, assertion);
        }
    }
}

struct ThrowingValue {
    double value{};
    static int products_left;
    ThrowingValue& operator+=(ThrowingValue rhs) {
        value += rhs.value;
        return *this;
    }
    ThrowingValue& operator*=(double k) {
        value *= k;
        return *this;
    }
    friend ThrowingValue operator+(ThrowingValue a, ThrowingValue b) {
        return a += b;
    }
    friend ThrowingValue operator*(ThrowingValue a, double k) { return a *= k; }
    friend ThrowingValue operator*(double k, ThrowingValue a) {
        if (products_left == 0) { throw std::runtime_error("scale failed"); }
        if (products_left > 0) { --products_left; }
        return a *= k;
    }
};
int ThrowingValue::products_left = -1;

void check_scale_failure(Assertion& assertion) {
    using S = intp::BSpline<ThrowingValue, 1, 1>;
    S::ControlPointContainer c(2);
    c(0).value = 2.;
    c(1).value = 6.;
    std::vector<double> knots{0., 0., 1., 1.};
    S spline(c, intp::util::get_range(knots));
    spline.generate_polynomial_form();
    auto proxy = spline.pre_calc_coef({{{.5, 1}}});
    for (int fail_after : {1, 3}) {
        ThrowingValue::products_left = fail_after;
        bool failed = false;
        try {
            spline.scale_control_points(2.);
        } catch (const std::runtime_error&) { failed = true; }
        ThrowingValue::products_left = -1;
        assertion(
            failed && spline(S::DimArray<double>{{.5}}).value == 4. &&
                proxy(spline).value == 4.,
            "Failed scaling must preserve both coefficient representations");
    }
    spline.scale_control_points(2.);
    assertion(spline(S::DimArray<double>{{.5}}).value == 8. &&
                  proxy(spline).value == 8.,
              "Successful scaling must publish both representations");
}

void check_staged_geometry(Assertion& assertion) {
    using S = intp::BSpline<double, 1, 2>;
    S::ControlPointContainer controls(4);
    for (std::size_t i = 0; i < controls.size(); ++i) { controls(i) = i; }
    auto knots = make_knots(controls.size(), S::order, true, true);
    S reference({true}, controls, intp::util::get_range(knots));
    const auto x = S::DimArray<double>{{knots[5] + .25}};
    S staged(S::DimArray<bool>{{true}});
    bool rejected = false;
    try {
        staged(x);
    } catch (const std::logic_error&) { rejected = true; }
    assertion(rejected, "Empty splines must reject value evaluation");
    // Both geometry-first and controls-first incremental construction work.
    void (S::*load_axis)(std::size_t, S::KnotContainer&) =
        &S::template load_knots<S::KnotContainer&>;
    (staged.*load_axis)(0, knots);
    check_close(staged.pre_calc_coef({{{x[0], 2}}})(reference), reference(x),
                assertion);
    staged.load_ctrlPts(controls);
    staged.load_knots(0, knots);
    check_close(staged(x), reference(x), assertion);
    assertion(staged.range(0) == reference.range(0),
              "Reloading raw even-periodic knots must preserve the period");
    S partial(S::DimArray<bool>{{true}});
    partial.load_ctrlPts(controls);
    rejected = false;
    try {
        partial.generate_polynomial_form();
    } catch (const std::logic_error&) { rejected = true; }
    assertion(rejected, "Polynomial generation needs knots on every axis");
    knots.push_back(knots.back() + .5);
    partial.load_knots(0,
                       knots);  // the existing controls identify the extra knot
    check_close(partial(x), reference(x), assertion);
    assertion(partial.range(0) == reference.range(0),
              "Padded knots must give the same periodic domain");
    partial.generate_polynomial_form();
    rejected = false;
    try {
        partial.load_knots(0, S::KnotContainer{});
    } catch (const std::invalid_argument&) { rejected = true; }
    assertion(rejected && partial.has_polynomial(),
              "Invalid knot loads must preserve coefficients");
    partial.release_control_points();
    auto replacement = knots;
    rejected = false;
    try {
        partial.load_knots(0, std::move(replacement));
    } catch (const std::logic_error&) { rejected = true; }
    assertion(rejected && replacement == knots,
              "Rejected replacement must leave the supplied knots available "
              "for retry");
    rejected = false;
    try {
        partial.load_ctrlPts(S::ControlPointContainer(2));
    } catch (const std::invalid_argument&) { rejected = true; }
    assertion(rejected && partial.has_polynomial(),
              "Incompatible control loads must preserve coefficients");
    check_close(partial(x), reference(x), assertion);
    partial.load_ctrlPts(S::ControlPointContainer(0));
    assertion(!partial.has_polynomial() && partial.control_points().size() == 0,
              "Loading empty controls returns to a geometry-only spline");
    partial.load_ctrlPts(controls);
    check_close(partial(x), reference(x), assertion);
    using Constant = intp::BSpline<double, 1, 0>;
    Constant c;
    c.load_knots(0, Constant::KnotContainer{0., 1.});
    c.set_uniform(0);
    assertion(c.knot_spacing_inv(0) == 1.,
              "A single span has a finite uniform spacing");
}

void check_updates(Assertion& assertion) {
    using Spline = intp::BSpline<double, 1, 3>;
    Spline empty;
    empty.generate_polynomial_form();
    empty.release_control_points();
    assertion(!empty.has_polynomial(),
              "An empty spline must not acquire polynomial coefficients");

    Spline::ControlPointContainer cp(16);
    for (std::size_t i = 0; i < cp.size(); ++i) { cp(i) = std::sin(.5 * i); }
    auto knots = make_knots(cp.size(), Spline::order, false, true);
    empty.load_knots(0, knots);
    assertion(empty.control_points().size() == 0 && !empty.has_polynomial() &&
                  empty.knots_num(0) == knots.size(),
              "An empty metadata spline must still accept knots");
    Spline spline(cp, intp::util::get_range(knots));
    spline.set_uniform(0);
    auto reference = spline;
    bool rejected = false;
    try {
        spline.release_control_points();
    } catch (const std::logic_error&) { rejected = true; }
    assertion(rejected && spline.control_points().size() > 0,
              "Release without coefficients must preserve control points");
    check_splines(spline, reference, assertion);
    spline.generate_polynomial_form();
    spline.generate_polynomial_form();
    spline.release_control_points();
    check_splines(spline, reference, assertion);
    auto copy = spline;
    const auto moved = std::move(copy);
    check_splines(moved, reference, assertion);

    const auto saved_knots = knots;
    const auto saved_range = spline.range(0);
    auto new_knots = make_knots(cp.size(), Spline::order, false, false);
    rejected = false;
    try {
        spline.load_knots(0, new_knots);
    } catch (const std::logic_error&) { rejected = true; }
    assertion(rejected && spline.has_polynomial() &&
                  spline.range(0) == saved_range &&
                  spline.knots_num(0) == saved_knots.size() &&
                  std::equal(spline.knots_begin(0), spline.knots_end(0),
                             saved_knots.begin()),
              "Rejected knot replacement must preserve the spline");
    check_splines(spline, reference, assertion);

    spline.scale_control_points(-2.);
    reference.scale_control_points(-2.);
    assertion(spline.has_polynomial(),
              "Scaling must preserve the polynomial representation");
    check_splines(spline, reference, assertion);

    for (std::size_t i = 0; i < cp.size(); ++i) { cp(i) = std::cos(.3 * i); }
    spline.load_ctrlPts(cp);
    assertion(!spline.has_polynomial() && spline.control_points().size() > 0,
              "Replacing control points must clear polynomial coefficients");
    reference = Spline(cp, intp::util::get_range(knots));
    check_splines(spline, reference, assertion);
    spline.generate_polynomial_form();
    check_splines(spline, reference, assertion);

    knots = make_knots(cp.size(), Spline::order, false, false);
    spline.load_knots(0, knots);
    assertion(!spline.has_polynomial(),
              "Replacing knots must clear polynomial coefficients");
    assertion(!spline.uniformity(0, 7) && spline.knot_spacing_inv(0) == 0.,
              "Replacing knots must clear uniform spacing metadata");
    reference = Spline(cp, intp::util::get_range(knots));
    check_splines(spline, reference, assertion);
    spline.generate_polynomial_form();
    check_splines(spline, reference, assertion);
}

}  // namespace

int main() {
    Assertion assertion;
    check_layout<1, 0>(assertion);
    check_layout<1, 3>(assertion);
    check_layout<1, 4>(assertion);
    check_layout<1, 5>(assertion);
    check_layout<2, 0>(assertion);
    check_layout<2, 2>(assertion);
    check_layout<2, 3>(assertion);
    check_layout<2, 4>(assertion);
    check_layout<2, 5>(assertion);
    check_layout<3, 0>(assertion);
    check_layout<3, 1>(assertion);
    check_layout<3, 2>(assertion);
    check_layout<3, 3>(assertion);
    check_layout<3, 4>(assertion);
    check_layout<3, 5>(assertion);
    check_updates(assertion);
    check_staged_geometry(assertion);
    check_scale_failure(assertion);
    return assertion.status();
}
