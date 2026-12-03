#ifdef INTP_CXX11_DUMMY_POINT
#undef INTP_PERIODIC_NO_DUMMY_POINT
#endif

#include <Interpolation.hpp>
#include "Assertion.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <sstream>
#include <vector>

#ifndef _MSC_VER
static_assert(__cplusplus == 201103L, "This test must compile in C++11 mode");
#endif

static_assert(
    std::is_same<intp::BufferAllocator<double>,
                 intp::AlignedAllocator<double, intp::Alignment::AVX>>::value,
    "The default buffer allocator must preserve the original type");

namespace {

void check_subnormal_span(Assertion& assertion) {
    const float d = std::numeric_limits<float>::denorm_min();
    const std::array<float, 6> knots{{0, 0, 0, 2 * d, 2 * d, 2 * d}};
    using Spline = intp::BSpline<float, 1, 2, float>;
    const auto weights =
        Spline::base_spline_value_helper(knots.data() + 2, d, 2);
    assertion(weights[0] == .25f && weights[1] == .5f && weights[2] == .25f,
              "Quadratic midpoint weights must sum to one on a subnormal span");
}

void check_distant_periodic_phase(Assertion& assertion) {
    using Spline = intp::BSpline<double, 1, 0>;
    const std::array<double, 4> knots{{1., 2., 3., 4.}};
    Spline::ControlPointContainer controls(3);
    for (std::size_t i = 0; i < controls.size(); ++i) { controls(i) = i + 1.; }
    Spline spline({{true}}, std::move(controls), intp::util::get_range(knots));
    const double x = std::ldexp(1., 54);  // congruent to 1 modulo 3
    for (bool polynomial : {false, true}) {
        if (polynomial) { spline.generate_polynomial_form(); }
        assertion(spline(Spline::DimArray<double>{{x}}) == 1. &&
                      spline(Spline::DimArray<double>{{-x}}) == 2.,
                  "A distant periodic query must retain its phase");
    }
    // The width rounds to three, so a negative whole turn lands at zero,
    // just inside the last cell. A positive whole turn lands at the origin.
    spline.load_knots(
        0, std::vector<double>{-3., -2., -1., std::nextafter(0., 1.)});
    assertion(spline(Spline::DimArray<double>{{-3. * x}}) == 3. &&
                  spline(Spline::DimArray<double>{{3. * x}}) == 1.,
              "Distant whole turns must retain the periodic seam convention");
}

template <typename T>
void check_close(const T& actual,
                 const T& expected,
                 double tolerance,
                 Assertion& assertion,
                 double roundoff = 0.) {
    const auto bound =
        std::max(tolerance * (1. + std::abs(expected)), roundoff);
    const bool close =
        std::isfinite(std::abs(actual)) && std::isfinite(std::abs(expected)) &&
        std::isfinite(bound) && std::abs(actual - expected) <= bound;
    assertion(close, "C++11 proxy must match direct evaluation");
    if (!close) {
        std::cerr << "actual=" << actual << ", expected=" << expected
                  << ", error bound=" << bound << '\n';
    }
}

template <typename Function>
double derivative_roundoff(const Function& function,
                           std::array<typename Function::coord_type, 3> point,
                           const std::array<std::size_t, 3>& derivative) {
    using U = typename Function::coord_type;
    using ValueReal = decltype(std::abs(typename Function::val_type{}));
    const auto& spline = function.spline();
    double scale = 0.;
    for (const auto& control : spline.control_points()) {
        scale = std::max(scale, static_cast<double>(std::abs(control)));
    }
    // Bound the absolute tensor terms without depending on their storage
    // layout. Large mixed-derivative terms can cancel to nearly zero.
    for (std::size_t d = 0; d < 3; ++d) {
        if (derivative[d] > Function::order) { return 0.; }
        const auto knot = spline.get_knot_iter(d, point[d], Function::order);
        const auto basis = spline.base_spline_value(
            d, knot, point[d], Function::order - derivative[d]);
        double sum = 0.;
        for (const auto weight : basis) { sum += std::abs(weight); }
        scale *= sum;
    }
    return 256. * scale *
           std::max(
               static_cast<double>(std::numeric_limits<U>::epsilon()),
               static_cast<double>(std::numeric_limits<ValueReal>::epsilon()));
}

template <typename Template>
void check_template_proxies(
    const Template& geometry,
    const intp::Mesh<typename Template::val_type, 3>& values,
    Assertion& assertion) {
    using T = typename Template::val_type;
    using U = typename Template::coord_type;
    using Coord = std::array<U, 3>;
    using Derivative = std::array<std::size_t, 3>;
    const auto order = Template::order;
    const double tolerance =
        std::max(2e-10, 256. * std::numeric_limits<U>::epsilon());
    const std::array<Coord, 5> points{{{{U(0), U(0), U(0)}},
                                       {{U(.31), U(.43), U(.57)}},
                                       {{U(.999), U(1), U(.999)}},
                                       {{U(1), U(.72), U(1)}},
                                       {{U(-.23), U(.19), U(2.17)}}}};
    const std::array<Derivative, 7> derivatives{{{{0, 0, 0}},
                                                 {{1, 0, 0}},
                                                 {{0, 1, 0}},
                                                 {{0, 0, 1}},
                                                 {{1, 1, 1}},
                                                 {{order, 1, order}},
                                                 {{0, order + 1, 0}}}};
    // Build every proxy before any control points have been solved.
    std::vector<typename Template::eval_proxy_t> value_proxies, proxies;
    for (const auto& point : points) {
        value_proxies.push_back(geometry.eval_proxy(point));
        value_proxies.push_back(
            geometry.eval_proxy(point[0], point[1], point[2]));
        for (const auto& derivative : derivatives) {
            proxies.push_back(
                geometry.derivative_eval_proxy(point, derivative));
        }
    }
    auto interpolation = geometry.interpolate(values);
    auto other_values = values;
    for (std::size_t i = 0; i < other_values.size(); ++i) {
        other_values.data()[i] = U(2) * other_values.data()[i] + T(1);
    }
    auto other = geometry.interpolate(other_values);
    for (const bool polynomial : {false, true}) {
        if (polynomial) {
            interpolation.generate_polynomial_form();
            interpolation.scale_coefficients(U(-2));
        }
        for (const auto* function : {&interpolation, &other}) {
            std::size_t p = 0;
            for (std::size_t i = 0; i < points.size(); ++i) {
                const auto& point = points[i];
                for (std::size_t j = 0; j < 2; ++j) {
                    check_close(value_proxies[2 * i + j](*function),
                                (*function)(point), tolerance, assertion);
                }
                check_close(function->eval_proxy(point)(*function),
                            (*function)(point), tolerance, assertion);
                for (const auto& derivative : derivatives) {
                    const auto expected =
                        function->derivative_at(point, derivative);
                    const auto roundoff =
                        derivative_roundoff(*function, point, derivative);
                    check_close(proxies[p++](*function), expected, tolerance,
                                assertion, roundoff);
                    check_close(function->derivative_eval_proxy(
                                    point, derivative)(*function),
                                expected, tolerance, assertion, roundoff);
                }
            }
        }
    }
    auto bad_dimensions = values.dimension();
    ++bad_dimensions.dim_size(0);
    const typename Template::function_type incompatible(
        {{true, false, true}}, intp::Mesh<T, 3>(bad_dimensions),
        std::make_pair(U(0), U(1)), std::make_pair(U(0), U(1)),
        std::make_pair(U(0), U(1)));
    for (const auto& proxy : {value_proxies.front(), proxies.back()}) {
        bool rejected = false;
        try {
            proxy(incompatible);
        } catch (const std::invalid_argument&) { rejected = true; }
        assertion(rejected,
                  "Value and zero-derivative proxies must reject wrong shapes");
    }
    interpolation.release_control_points();
    for (const auto& proxy : {value_proxies.front(), proxies.back()}) {
        bool rejected = false;
        try {
            proxy(interpolation);
        } catch (const std::invalid_argument&) { rejected = true; }
        assertion(
            rejected,
            "Value and zero-derivative proxies must reject released controls");
    }
    const auto after_release = interpolation.eval_proxy(points[1]);
    const auto zero_after_release =
        interpolation.derivative_eval_proxy(points[1], {{0, order + 1, 0}});
    for (const auto& proxy : {after_release, zero_after_release}) {
        bool rejected = false;
        try {
            proxy(interpolation);
        } catch (const std::invalid_argument&) { rejected = true; }
        assertion(rejected, "New proxies must reject released controls");
    }
    check_close(after_release(other), other(points[1]), tolerance, assertion);
    check_close(zero_after_release(other), T{}, tolerance, assertion);
}

template <std::size_t O, typename T = double, typename U = double>
void check_3d_proxies(Assertion& assertion, T amplitude = T(1)) {
    using Template = intp::InterpolationFunctionTemplate<T, 3, O, U>;
    std::array<std::size_t, 3> dimensions{{8, 7, 10}};
#ifndef INTP_PERIODIC_NO_DUMMY_POINT
    ++dimensions[0];
    ++dimensions[2];
#endif
    intp::Mesh<T, 3> values(dimensions);
    for (std::size_t i = 0; i < values.size(); ++i) {
        const auto index = values.dimension().dimwise_indices(i);
        values.data()[i] =
            amplitude * U(std::sin(2. * std::acos(-1.) * index[0] / 8.) *
                              (1. + .2 * index[1] * index[1]) +
                          .3 * std::cos(2. * std::acos(-1.) * index[2] / 10.));
    }
    check_template_proxies(
        Template({{true, false, true}}, values.dimension(),
                 std::make_pair(U(0), U(1)), std::make_pair(U(0), U(1)),
                 std::make_pair(U(0), U(1))),
        values, assertion);
    {
        const std::array<U, 9> x{{U(0), U(.05), U(.17), U(.30), U(.44), U(.63),
                                  U(.75), U(.89), U(1)}};
        const std::array<U, 7> y{
            {U(0), U(.06), U(.24), U(.41), U(.60), U(.85), U(1)}};
        const std::array<U, 11> z{{U(0), U(.04), U(.13), U(.26), U(.33), U(.48),
                                   U(.57), U(.69), U(.77), U(.91), U(1)}};
        check_template_proxies(
            Template({{true, false, true}}, values.dimension(),
                     intp::util::get_range(x), intp::util::get_range(y),
                     intp::util::get_range(z)),
            values, assertion);
    }
}

double cubic(double x, std::size_t derivative) {
    switch (derivative) {
        case 0:
            return x * x * x;
        case 1:
            return 3. * x * x;
        case 2:
            return 6. * x;
        case 3:
            return 6.;
        default:
            return 0.;
    }
}

void check_geometry_lifecycle(Assertion& assertion) {
    using Geometry = intp::InterpolationFunctionTemplate<double, 1, 3>;
    const auto range = std::make_pair(0., 4.);
    const std::vector<double> values{0., 1., 4., 9., 16.};
    const std::vector<double> periodic_values{1., 0., -1., 0.
#ifndef INTP_PERIODIC_NO_DUMMY_POINT
                                              ,
                                              1.
#endif
    };
    const auto periodic_range = intp::util::get_range(periodic_values);
    const intp::InterpolationFunction1D<3> direct(periodic_range, true);
    const intp::InterpolationFunctionTemplate1D<3> inferred(
        periodic_values.size(), true);
    const auto inferred_field = inferred.interpolate(periodic_range);
    assertion(inferred_field.range(0) == direct.range(0) &&
                  std::abs(inferred_field(1.5) - direct(1.5)) < 1e-12,
              "Both 1D constructors infer the same period");
    std::istringstream streamed("0 0.25 1 2 4");
    using Iter = std::istream_iterator<double>;
    const Geometry streamed_geometry(values.size(),
                                     std::make_pair(Iter(streamed), Iter{}));
    const auto streamed_field =
        streamed_geometry.interpolate(intp::util::get_range(values));
    assertion(std::abs(streamed_field(.25) - values[1]) < 1e-12,
              "Input-iterator coordinates are consumed exactly once");
    std::istringstream streamed_values("0 1 4 9 16");
    const intp::InterpolationFunction1D<3> unit_grid(
        std::make_pair(Iter(streamed_values), Iter{}));
    assertion(std::abs(unit_grid(1.5) - 2.25) < 1e-12,
              "A streamed value range determines its own grid length");
    const Geometry original(values.size(), range);
    Geometry copy(original);
    auto result = copy.interpolate(intp::util::get_range(values));
    assertion(std::abs(result(1.5) - 2.25) < 1e-12);
    const Geometry periodic(true, periodic_values.size(), range);
    copy = periodic;
    Geometry moved(std::move(copy));
    auto repeated = moved.interpolate(intp::util::get_range(periodic_values));
    assertion(std::abs(repeated(6.) + 1.) < 1e-12);
    copy = std::move(moved);
    copy.interpolate(result, intp::util::get_range(periodic_values));
    result.generate_polynomial_form();
    result.release_control_points();
    bool rejected = false;
    try {
        copy.interpolate(result, std::make_pair(periodic_values.begin(),
                                                periodic_values.end() - 1));
    } catch (const std::invalid_argument&) { rejected = true; }
    assertion(rejected && result.spline().has_polynomial() &&
                  std::abs(result(6.) + 1.) < 1e-12,
              "A failed replacement preserves the existing field");

    const auto final =
        std::move(copy).interpolate(intp::util::get_range(periodic_values));
    assertion(std::abs(final(6.) + 1.) < 1e-12);
    rejected = false;
    try {
        copy.interpolate(intp::util::get_range(periodic_values));
    } catch (const std::logic_error&) { rejected = true; }
    assertion(rejected, "Rvalue interpolation consumes the geometry");
    copy = original;
    copy.interpolate(result, intp::util::get_range(values));
    assertion(std::abs(result(1.5) - 2.25) < 1e-12);
}

void check_interpolation(bool uniform, Assertion& assertion) {
    std::vector<double> coords{0., .125, .25, .5, .75, .875, 1.};
    std::vector<double> values(coords.size());
    for (std::size_t i = 0; i < coords.size(); ++i) {
        if (uniform) {
            coords[i] = static_cast<double>(i) / (coords.size() - 1);
        }
        values[i] = cubic(coords[i], 0);
    }
    using Template = intp::InterpolationFunctionTemplate1D<3>;
    const auto interpolation_template =
        uniform ? Template(std::make_pair(0., 1.), coords.size())
                : Template(intp::util::get_range(coords), coords.size());
    auto interpolation =
        interpolation_template.interpolate(intp::util::get_range(values));
    for (const bool polynomial : {false, true}) {
        if (polynomial) { interpolation.generate_polynomial_form(); }
        for (const auto x : {0., .17, .5, .93, 1.}) {
            assertion(std::abs(interpolation(x) - cubic(x, 0)) < 1e-11,
                      "C++11 interpolation must reproduce a cubic");
            const auto value_proxy = interpolation.eval_proxy({{x}});
            const auto template_value_proxy =
                interpolation_template.eval_proxy(x);
            assertion(std::abs(value_proxy(interpolation.spline()) -
                               cubic(x, 0)) < 1e-11 &&
                          std::abs(template_value_proxy(interpolation) -
                                   cubic(x, 0)) < 1e-11,
                      "C++11 value proxies must reproduce a cubic");
            for (std::size_t derivative = 0; derivative <= 4; ++derivative) {
                const auto expected = cubic(x, derivative);
                assertion(std::abs(interpolation.derivative_at({{x}},
                                                               {{derivative}}) -
                                   expected) < 1e-10,
                          "C++11 derivatives must match the analytic cubic");
                const auto derivative_proxy =
                    interpolation.derivative_eval_proxy({{x}}, {{derivative}});
                const auto template_derivative_proxy =
                    interpolation_template.derivative_eval_proxy(
                        {{x}}, {{derivative}});
                assertion(
                    std::abs(derivative_proxy(interpolation.spline()) -
                             expected) < 1e-10 &&
                        std::abs(template_derivative_proxy(interpolation) -
                                 expected) < 1e-10,
                    "C++11 derivative proxies must match the analytic "
                    "cubic");
            }
        }
    }
    const auto old_proxy = interpolation.eval_proxy({{.37}});
    interpolation.release_control_points();
    interpolation.release_control_points();
    interpolation.generate_polynomial_form();
    assertion(interpolation.spline().control_points().size() == 0 &&
                  interpolation.spline().has_polynomial(),
              "C++11 interpolation must release only control points");
    for (const auto x : {0., .17, .5, .93, 1.}) {
        assertion(std::abs(interpolation(x) - cubic(x, 0)) < 1e-11,
                  "Released interpolation must reproduce a cubic");
        for (std::size_t derivative = 0; derivative <= 4; ++derivative) {
            assertion(
                std::abs(interpolation.derivative_at({{x}}, {{derivative}}) -
                         cubic(x, derivative)) < 1e-10,
                "Released derivatives must match the analytic cubic");
        }
    }
    interpolation.scale_coefficients(-2.);
    assertion(std::abs(interpolation(.37) + 2. * cubic(.37, 0)) < 1e-11,
              "Scaling must work after releasing control points");
    const auto new_proxy = interpolation.eval_proxy({{.37}});
    for (const auto& proxy : {old_proxy, new_proxy}) {
        bool rejected = false;
        try {
            proxy(interpolation.spline());
        } catch (const std::invalid_argument&) { rejected = true; }
        assertion(rejected,
                  "Control-point proxies must reject a released spline");
    }
}

void check_complex_derivatives(Assertion& assertion) {
    using Complex = std::complex<double>;
    using Spline1D = intp::BSpline<Complex, 1, 3>;
    using Spline2D = intp::BSpline<Complex, 2, 3>;
    Spline1D::ControlPointContainer cp1(4);
    Spline2D::ControlPointContainer cp2(4, 4);
    std::fill(cp1.data(), cp1.data() + cp1.size(), Complex{});
    std::fill(cp2.data(), cp2.data() + cp2.size(), Complex{});
    const Complex scale(1., 2.);
    cp1(3) = scale;
    cp2(3, 3) = scale;
    const std::vector<double> knots{0., 0., 0., 0., 1., 1., 1., 1.};
    Spline1D spline1(cp1, intp::util::get_range(knots));
    Spline2D spline2(cp2, intp::util::get_range(knots),
                     intp::util::get_range(knots));
    // These Bezier control points represent scale*x^3 and scale*x^3*y^3.
    for (const bool polynomial : {false, true}) {
        if (polynomial) {
            spline1.generate_polynomial_form();
            spline2.generate_polynomial_form();
            spline1.release_control_points();
            spline2.release_control_points();
        }
        const double x = .37;
        const double y = .61;
        for (std::size_t dx = 0; dx <= 4; ++dx) {
            const Spline1D::DimArray<std::pair<double, std::size_t>> d1{
                {{x, dx}}};
            assertion(
                std::abs(spline1.derivative_at(d1) - scale * cubic(x, dx)) <
                    1e-10,
                "C++11 complex derivatives must match the analytic cubic");
            for (std::size_t dy = 0; dy <= 4; ++dy) {
                const Spline2D::DimArray<std::pair<double, std::size_t>> d2{
                    {{x, dx}, {y, dy}}};
                assertion(std::abs(spline2.derivative_at(d2) -
                                   scale * cubic(x, dx) * cubic(y, dy)) < 1e-10,
                          "C++11 complex mixed derivatives must match the "
                          "analytic polynomial");
            }
        }
    }
}

}  // namespace

int main() {
    Assertion assertion;
    check_subnormal_span(assertion);
    check_distant_periodic_phase(assertion);
    check_geometry_lifecycle(assertion);
    check_interpolation(false, assertion);
    check_interpolation(true, assertion);
    check_complex_derivatives(assertion);
    check_3d_proxies<0>(assertion);
    check_3d_proxies<1>(assertion);
    check_3d_proxies<2>(assertion);
    check_3d_proxies<3>(assertion);
    check_3d_proxies<3, double, float>(assertion);
    check_3d_proxies<3, std::complex<double>>(assertion, {1., 2.});
    return assertion.status();
}
