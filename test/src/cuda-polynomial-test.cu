#include <bsintp/Interpolation.hpp>
#include <bsintp/cuda/Polynomial.cuh>

#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
using namespace intp::cuda;
using Status = EvaluationStatus;

void require(bool ok, const char* what) {
    if (!ok) { throw std::runtime_error(what); }
}
void near(double actual, double expected, double tolerance, const char* what) {
    if (!(std::abs(actual - expected) <=
          tolerance * (1 + std::abs(expected)))) {
        std::ostringstream error;
        error.precision(17);
        error << what << ": got " << actual << ", expected " << expected;
        throw std::runtime_error(error.str());
    }
}

class Stream {
   public:
    Stream() {
        detail::check_cuda(cudaStreamCreateWithFlags(&s, cudaStreamNonBlocking),
                           "create test stream");
    }
    ~Stream() { cudaStreamDestroy(s); }
    operator cudaStream_t() const { return s; }
    void sync() const {
        detail::check_cuda(cudaStreamSynchronize(s), "complete test stream");
    }
    Stream(const Stream&) = delete;

   private:
    cudaStream_t s{};
};
template <typename T>
struct Managed {
    explicit Managed(std::size_t n) {
        detail::check_cuda(cudaMallocManaged(&p, sizeof(T) * n),
                           "allocate test array");
    }
    ~Managed() { cudaFree(p); }
    Managed(const Managed&) = delete;
    T* p{};
};

template <typename View, typename U, typename T>
__global__ void checked(View v,
                        const U* x,
                        const std::size_t* orders,
                        T* out,
                        Status* status) {
    status[0] = v.value_at(x, out[0]);
    status[1] = v.derivative_at(x, orders, out[1]);
}

void uploaded_bilinear() {
    using Owner = DevicePolynomial<double, 2, 1, float>;
    using Spline = Owner::spline_type;
    const auto field = [](double x, double y) {
        return 5 + 2 * x + 3 * y + 4 * x * y;
    };
    Spline::ControlPointContainer controls(3, 2);
    const std::array<float, 5> xk{{0, 0, 1, 3, 3}};
    const std::array<float, 4> yk{{-3, -3, 2, 2}};
    for (std::size_t i = 0; i < 3; ++i) {
        controls(i, 0) = field(xk[i + 1], -3);
        controls(i, 1) = field(xk[i + 1], 2);
    }
    Spline spline(std::move(controls), intp::util::get_range(xk),
                  intp::util::get_range(yk));
    spline.generate_polynomial_form();
    spline.release_control_points();

    Stream stream;
    Managed<float> coords(10);
    Managed<std::size_t> orders(10);
    Managed<double> values(5), derivatives(5);
    Managed<Status> status(2);
    const float test[10] = {0, -3, 1, -2, 3, 2, -.75f, -4, .125f, .5f};
    std::copy(test, test + 10, coords.p);
    const std::size_t test_orders[10] = {0, 0, 1, 0, 0, 1, 1, 1, 2, 0};
    std::copy(test_orders, test_orders + 10, orders.p);
    Owner snapshot;
    snapshot.upload_async(spline, stream);
    Owner owner(std::move(snapshot));
    bool rejected = false;
    try {
        (void)snapshot.view();
    } catch (const std::logic_error&) { rejected = true; }
    require(rejected, "moved-from owner");
    auto v = owner.view();
    static_assert(std::is_trivially_copyable<decltype(v)>::value,
                  "borrowed view must be trivially copyable");

    detail::check_cuda(evaluate_batch(v, coords.p, values.p, 5, stream),
                       "batch upload values");
    detail::check_cuda(
        derivative_batch(v, coords.p, orders.p, derivatives.p, 5, stream),
        "batch upload derivatives");
    stream.sync();
    for (int i = 0; i < 5; ++i) {
        near(values.p[i], field(test[2 * i], test[2 * i + 1]), 1e-6,
             "uploaded value");
    }
    near(derivatives.p[0], field(0, -3), 1e-6, "zero derivative");
    near(derivatives.p[1], 2 + 4 * (-2), 1e-6, "x derivative");
    near(derivatives.p[2], 3 + 4 * 3, 1e-6, "terminal y derivative");
    near(derivatives.p[3], 4, 1e-6, "mixed derivative during extrapolation");
    near(derivatives.p[4], 0, 0, "above-degree derivative");

    for (int i = 0; i < 3; ++i) {
        coords.p[0] = 1;
        coords.p[1] = i == 0   ? 2
                      : i == 1 ? -4
                               : std::numeric_limits<float>::quiet_NaN();
        orders.p[0] = 2;
        values.p[0] = values.p[1] = 19;
        checked<<<1, 1, 0, stream>>>(v, coords.p, orders.p, values.p, status.p);
        detail::check_cuda(cudaGetLastError(), "launch checked evaluation");
        stream.sync();
        const Status expected = i == 0   ? Status::success
                                : i == 1 ? Status::out_of_range
                                         : Status::nonfinite_coordinate;
        require(status.p[0] == expected && status.p[1] == expected,
                "checked status before above-degree zero");
        near(values.p[0], i == 0 ? field(1, 2) : 19, 1e-6,
             "checked value preserves output on error");
        near(values.p[1], i == 0 ? 0 : 19, 0,
             "checked derivative preserves output on error");
    }

    Spline empty;
    rejected = false;
    try {
        owner.upload(empty);
    } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected && owner.view().coefficients == v.coefficients,
            "failed replacement preserves valid upload");
    Owner synchronous(spline);
    require(synchronous.view().axes[1].stride == 4,
            "coefficient element stride");
    require(
        evaluate_batch(v, nullptr, nullptr, 0) == cudaSuccess &&
            derivative_batch(v, nullptr, nullptr, nullptr, 0) == cudaSuccess &&
            derivative_batch(v, coords.p, nullptr, values.p, 1) ==
                cudaErrorInvalidValue,
        "polynomial batch arguments");
}
void mixed_periodic_field() {
    using Field = intp::InterpolationFunction<double, 2, 2, float>;
    const std::array<float, 6> ygrid{{0, .125f, .625f, 1.5f, 2, 3}};
    constexpr std::size_t ny = 5
#ifndef INTP_PERIODIC_NO_DUMMY_POINT
                               + 1
#endif
        ;
    intp::Mesh<double, 2> samples(6, ny);
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < ny; ++j) {
            samples(i, j) = (i * i + 3.) * (.1 + (j % 5) * (j % 5));
        }
    }
    Field field({{false, true}}, samples, std::make_pair(-1.f, 2.f),
                intp::util::get_range(ygrid));
    using Owner = DevicePolynomial<double, 2, 2, float>;
    Stream stream;
    // Include both adjacent representable coordinates at each knot, including
    // periodic padding, and extrapolation on the nonperiodic axis.
    std::vector<float> coordinates;
    std::vector<std::size_t> orders;
    for (auto k = field.spline().knots_begin(1);
         k != field.spline().knots_end(1); ++k) {
        for (const float y : {std::nextafter(*k, -10.f), *k,
                              std::nextafter(*k, 10.f), *k + 9.f, *k - 12.f}) {
            for (std::size_t dx = 0; dx <= 2; ++dx) {
                for (std::size_t dy = 0; dy <= 2; ++dy) {
                    coordinates.push_back(dx == 0   ? 2.3f
                                          : dx == 1 ? 1.5f
                                                    : -.125f);
                    coordinates.push_back(y);
                    orders.push_back(dx);
                    orders.push_back(dy);
                }
            }
        }
    }
    const auto n = coordinates.size() / 2;
    Managed<float> x(2 * n);
    Managed<std::size_t> d(2 * n);
    Managed<double> v(n), dv(n);
    std::copy(coordinates.begin(), coordinates.end(), x.p);
    std::copy(orders.begin(), orders.end(), d.p);
    auto verify = [&](const Owner& owner) {
        detail::check_cuda(evaluate_batch(owner.view(), x.p, v.p, n, stream),
                           "mixed polynomial values");
        detail::check_cuda(
            derivative_batch(owner.view(), x.p, d.p, dv.p, n, stream),
            "mixed polynomial derivatives");
        stream.sync();
        for (std::size_t i = 0; i < n; ++i) {
            const Field::DimArray<float> point{{x.p[2 * i], x.p[2 * i + 1]}};
            const Field::DimArray<std::size_t> partial{
                {d.p[2 * i], d.p[2 * i + 1]}};
            near(v.p[i], field(point), 8e-5, "mixed knots CPU compact values");
            near(dv.p[i], field.derivative(point, partial), 1.5e-3,
                 "mixed knots CPU compact derivatives");
        }
    };
#ifndef INTP_CELL_LAYOUT
    Owner generated;
    {
        DeviceSpline<double, 2, 2, float> gpu(field.spline());
        generated.generate(gpu.view(), stream);
        stream.sync();
    }
    verify(generated);  // the compact snapshot and its knots are gone
#endif
    auto host = field;
    host.generate_polynomial_form();
    host.release_control_points();
    Owner uploaded(host.spline());
    verify(uploaded);
}

void repeated_knots() {
    // Two disjoint quadratic Bezier segments share a triple knot. The two
    // zero-width spans between them must never be selected.
    Managed<double> k(9), c(6), x(7), out(7);
    const double knots[] = {0, 0, 0, 1, 1, 1, 3, 3, 3};
    const double ctrl[] = {1, 2, 4, 10, 7, 6};
    std::copy_n(knots, 9, k.p);
    std::copy_n(ctrl, 6, c.p);
    const double points[] = {
        -.5, 0, std::nextafter(1., 0.), 1., std::nextafter(1., 2.), 3., 4.};
    std::copy_n(points, 7, x.p);
    Managed<std::size_t> orders(7);
    SplineView<double, 1, 2> src{c.p, {{k.p, 9, 6, 1, 0., 3., false}}};
    DevicePolynomial<double, 1, 2> owner;
    Stream stream;
    owner.generate(src, stream);
    for (std::size_t d = 0; d <= 3; ++d) {
        std::fill_n(orders.p, 7, d);
        detail::check_cuda(
            derivative_batch(owner.view(), x.p, orders.p, out.p, 7, stream),
            "repeated knots");
        stream.sync();
        for (std::size_t i = 0; i < 7; ++i) {
            const double z = x.p[i], t = (z - 1) / 2;
            const double expected = z < 1 ? (d == 0   ? (1 + z) * (1 + z)
                                             : d == 1 ? 2 * (1 + z)
                                             : d == 2 ? 2
                                                      : 0)
                                          : (d == 0   ? 10 - 6 * t + 2 * t * t
                                             : d == 1 ? -3 + 2 * t
                                             : d == 2 ? 1
                                                      : 0);
            near(out.p[i], expected, 4e-13, "repeated knot polynomial");
        }
    }
}

struct Pair {
    double a, b;
    __host__ __device__ Pair& operator+=(Pair x) {
        a += x.a;
        b += x.b;
        return *this;
    }
};
__host__ __device__ Pair operator*(double s, Pair x) {
    return {s * x.a, s * x.b};
}

void vector_and_reuse() {
    // One sparse-stride 4-D multilinear control field. Only multiplication
    // on the left and accumulation are supplied by the custom value type.
    constexpr std::size_t D = 4;
    Managed<Pair> c(32), out(2);
    Managed<double> k(4), x(2 * D);
    Managed<std::size_t> orders(2 * D);
    k.p[0] = k.p[1] = 0;
    k.p[2] = k.p[3] = 1;
    for (std::size_t i = 0; i < 16; ++i) {
        const double a = (i >> 3) & 1, b = (i >> 2) & 1, h = (i >> 1) & 1,
                     j = i & 1;
        c.p[2 * i] = {a * b * h * j, 1 + 2 * a + 3 * j * b};
    }
    for (std::size_t i = 0; i < 2 * D; ++i) {
        x.p[i] = (i % D + 1) * .2;
        orders.p[i] = i < D ? 0 : 1;
    }
    SplineView<Pair, D, 1> src{};
    src.controls = c.p;
    for (std::size_t d = 0; d < D; ++d) {
        src.axes[d] = {k.p, 4, 2, 2u << (D - 1 - d), 0., 1., false};
    }
    DevicePolynomial<Pair, D, 1> owner;
    Stream stream;
    const Pair* first = nullptr;
    for (int pass = 1; pass <= 2; ++pass) {
        owner.generate(src, stream);
        const auto view = owner.view();
        if (pass == 1) {
            first = view.coefficients;
        } else {
            require(view.coefficients == first,
                    "equal geometry reuses polynomial output");
        }
        detail::check_cuda(
            derivative_batch(view, x.p, orders.p, out.p, 2, stream),
            "4D vector field");
        stream.sync();
        near(out.p[0].a, pass * .2 * .4 * .6 * .8, 2e-14, "vector value a");
        near(out.p[0].b, pass * (1 + 2 * .2 + 3 * .8 * .4), 2e-14,
             "vector value b");
        near(out.p[1].a, pass, 2e-14, "fourth mixed derivative");
        near(out.p[1].b, 0, 2e-14, "zero component in fourth mixed derivative");
        for (std::size_t i = 0; i < 16; ++i) { c.p[2 * i] = 2. * c.p[2 * i]; }
    }
    auto broken = src;
    broken.axes[1].stride = std::numeric_limits<std::size_t>::max();
    bool rejected = false;
    try {
        owner.generate(broken, stream);
    } catch (const std::length_error&) { rejected = true; }
    require(rejected && owner.view().coefficients == first,
            "source address overflow preserves snapshot");
}

__global__ void set_control(double* c, double value) {
    *c = value;
}

void short_periodic_stream_order() {
    // A cubic span with a single distinct control wraps all four basis
    // functions onto the same sample. Regenerate between two consumers
    // without synchronizing between conversion, evaluation and replacement.
    Managed<double> knots(8), control(1), coordinates(4), out(8);
    Managed<std::size_t> orders(4);
    for (int i = 0; i < 8; ++i) { knots.p[i] = (i - 3) * 1.5; }
    const double points[] = {-6., .375, 1.5, 15.1};
    std::copy_n(points, 4, coordinates.p);
    const std::size_t partial[] = {0, 1, 2, 3};
    std::copy_n(partial, 4, orders.p);
    control.p[0] = -11.;
    SplineView<double, 1, 3> src{control.p,
                                 {{knots.p, 8, 1, 1, 0., 1.5, true}}};
    Stream stream;
    DevicePolynomial<double, 1, 3> owner;
    owner.generate(src, stream);
    const auto* initial = owner.view().coefficients;
    detail::check_cuda(derivative_batch(owner.view(), coordinates.p, orders.p,
                                        out.p, 4, stream),
                       "read first generated snapshot");
    set_control<<<1, 1, 0, stream>>>(control.p, 29.);
    detail::check_cuda(cudaGetLastError(), "replace compact field on stream");
    owner.generate(src, stream);
    require(owner.view().coefficients == initial,
            "in-flight polynomial allocation reuse");
    detail::check_cuda(derivative_batch(owner.view(), coordinates.p, orders.p,
                                        out.p + 4, 4, stream),
                       "read regenerated snapshot");
    stream.sync();
    for (std::size_t i = 0; i < 8; ++i) {
        near(out.p[i],
             i == 0   ? -11.
             : i == 4 ? 29.
                      : 0.,
             6e-14, "single-control periodic stream order");
    }
}

void high_order() {
    // Degree seven Bernstein controls for t^7 on [-2,2]. This tests the
    // normalized basis conversion and seventh derivative independently.
    constexpr std::size_t O = 7;
    Managed<double> k(2 * (O + 1)), c(O + 1), x(6), out(6);
    Managed<std::size_t> orders(6);
    std::fill_n(k.p, O + 1, -2.);
    std::fill_n(k.p + O + 1, O + 1, 2.);
    std::fill_n(c.p, O + 1, 0.);
    c.p[O] = 1.;
    for (std::size_t i = 0; i < 6; ++i) {
        x.p[i] = -2. + i;
        orders.p[i] = i == 5 ? 7 : i;
    }
    SplineView<double, 1, O> src{c.p,
                                 {{k.p, 2 * (O + 1), O + 1, 1, -2, 2, false}}};
    DevicePolynomial<double, 1, O> owner;
    Stream stream;
    owner.generate(src, stream);
    detail::check_cuda(
        derivative_batch(owner.view(), x.p, orders.p, out.p, 6, stream),
        "degree seven");
    stream.sync();
    for (std::size_t i = 0; i < 6; ++i) {
        const auto r = orders.p[i];
        double factor = 1;
        for (std::size_t j = 0; j < r; ++j) { factor *= (O - j) / 4.; }
        near(out.p[i],
             factor * std::pow((x.p[i] + 2) / 4., static_cast<int>(O - r)),
             2e-14, "seventh degree analytic polynomial");
    }
}
void mixed_span_scales() {
    Stream stream;
    Managed<double> knots(8), coefficients(4), x(2), out(1);
    Managed<std::size_t> orders(2);
    std::fill_n(coefficients.p, 3, 0.);
    std::fill_n(x.p, 2, 0.);
    std::fill_n(orders.p, 2, 1);
    for (bool narrow_first : {true, false}) {
        PolynomialView<double, 2, 1> view{coefficients.p, {}};
        for (std::size_t d = 0; d < 2; ++d) {
            const double width = ((d == 0) == narrow_first) ? 1e-200 : 1e200;
            auto* k = knots.p + 4 * d;
            k[0] = k[1] = 0.;
            k[2] = k[3] = width;
            view.axes[d] = {k, 4, 2, 4, 0., width, false};
        }
        // f = c*t0*t1, with physical widths whose product is one.
        const double c = narrow_first ? 1e200 : 1e-200;
        coefficients.p[3] = c;
        detail::check_cuda(
            derivative_batch(view, x.p, orders.p, out.p, 1, stream),
            "mixed derivative over extreme widths");
        stream.sync();
        near(out.p[0] / c, 1., 3e-15, "mixed span scales cancel");
    }
}

void extreme_spans() {
    Stream stream;
    Managed<double> k(4), c(2), x(3), out(3);
    Managed<std::size_t> d(3);
    const double big = std::numeric_limits<double>::max();
    c.p[0] = 0;
    c.p[1] = 2;
    // A linear field with a width beyond DBL_MAX still has a finite
    // midpoint and a nonzero, representable subnormal derivative.
    k.p[0] = k.p[1] = -big;
    k.p[2] = k.p[3] = big;
    x.p[0] = -big;
    x.p[1] = 0;
    x.p[2] = big;
    std::fill_n(d.p, 3, 1);
    DevicePolynomial<double, 1, 1> linear;
    SplineView<double, 1, 1> wide{c.p, {{k.p, 4, 2, 1, -big, big, false}}};
    linear.generate(wide, stream);
    detail::check_cuda(evaluate_batch(linear.view(), x.p, out.p, 3, stream),
                       "extreme span values");
    stream.sync();
    for (int i = 0; i < 3; ++i) {
        near(out.p[i], i, 3e-15, "wide interval linear");
    }
    detail::check_cuda(
        derivative_batch(linear.view(), x.p, d.p, out.p, 3, stream),
        "extreme span derivatives");
    stream.sync();
    for (int i = 0; i < 3; ++i) {
        near(out.p[i] * big, 1., 3e-15, "wide interval slope");
    }

    // Exact powers of two make representable grid coordinates and residues
    // even though x-lower overflows for x at the opposite end of double.
    const double step = std::ldexp(1., 1021);
    k.p[0] = -7 * step;
    k.p[1] = -6 * step;
    k.p[2] = -5 * step;
    c.p[0] = 23;
    c.p[1] = -17;
    x.p[0] = 6 * step;
    x.p[1] = 7 * step;
    x.p[2] = -5 * step;
    SplineView<double, 1, 0> periodic{c.p,
                                      {{k.p, 3, 2, 1, k.p[0], k.p[2], true}}};
    DevicePolynomial<double, 1, 0> constant;
    constant.generate(periodic, stream);
    detail::check_cuda(evaluate_batch(constant.view(), x.p, out.p, 3, stream),
                       "extreme periodic values");
    stream.sync();
    near(out.p[0], -17, 0, "odd extreme shift");
    near(out.p[1], 23, 0, "even extreme shift");
    near(out.p[2], 23, 0, "extreme upper bound wraps");
}

}  // namespace

int main() {
    try {
        int device_count = 0;
        const auto status = cudaGetDeviceCount(&device_count);
        if (status == cudaErrorNoDevice ||
            status == cudaErrorInsufficientDriver ||
            (status == cudaSuccess && !device_count)) {
            return 77;
        }
        intp::cuda::detail::check_cuda(status, "count CUDA devices");
        uploaded_bilinear();
        repeated_knots();
        vector_and_reuse();
        short_periodic_stream_order();
        high_order();
        mixed_span_scales();
        extreme_spans();
        mixed_periodic_field();
        std::cout << "CUDA polynomial tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
