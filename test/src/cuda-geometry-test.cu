#include <bsintp/cuda/Construction.cuh>
#include <bsintp/cuda/DeviceGeometry.cuh>
#include <bsintp/cuda/Polynomial.cuh>

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

template <typename U>
class DeviceCoordinates {
   public:
    explicit DeviceCoordinates(const std::vector<U>& x)
        : buffer_(intp::cuda::detail::allocate_device_buffer<U>(x.size() *
                                                                sizeof(U))) {
        intp::cuda::detail::check_cuda(
            cudaMemcpy(buffer_.get(), x.data(), x.size() * sizeof(U),
                       cudaMemcpyHostToDevice),
            "Copying test coordinates");
    }
    U* data() const { return buffer_.get(); }

   private:
    intp::cuda::detail::DeviceBuffer<U> buffer_;
};

template <typename U>
std::vector<U> download(const U* dev, std::size_t n) {
    std::vector<U> h(n);
    intp::cuda::detail::check_cuda(
        cudaMemcpy(h.data(), dev, n * sizeof(U), cudaMemcpyDeviceToHost),
        "Reading test geometry");
    return h;
}

void require(bool condition, const char* what) {
    if (!condition) { throw std::runtime_error(what); }
}
void near(long double observed,
          long double expected,
          long double tolerance,
          const char* what) {
    if (!(std::abs(observed - expected) <=
          tolerance * (1 + std::abs(expected)))) {
        std::cerr << what << ": " << observed << ", expected " << expected
                  << '\n';
        throw std::runtime_error(what);
    }
}

std::size_t input_count(std::size_t controls, bool periodic) {
#ifdef INTP_PERIODIC_NO_DUMMY_POINT
    (void)periodic;
    return controls;
#else
    return controls + (periodic ? 1 : 0);
#endif
}

// Independent scalar Cox-de Boor recursion on a specified active interval.
// This also defines the one-sided rule at clamped/periodic seam endpoints.
template <typename U>
long double basis(const std::vector<U>& knots,
                  std::size_t j,
                  std::size_t order,
                  std::size_t span,
                  long double x) {
    if (order == 0) { return j == span ? 1.L : 0.L; }
    long double value = 0;
    const long double left = knots[j], middle = knots[j + order],
                      next = knots[j + 1], right = knots[j + order + 1];
    if (middle > left) {
        value +=
            (x - left) / (middle - left) * basis(knots, j, order - 1, span, x);
    }
    if (right > next) {
        value += (right - x) / (right - next) *
                 basis(knots, j + 1, order - 1, span, x);
    }
    return value;
}

template <std::size_t O, typename U, std::size_t D>
void check_axis(const intp::cuda::GeometryView<U, D>& host,
                const intp::cuda::GeometryView<U, D>& device,
                std::size_t d,
                const std::vector<U>& xs) {
    const auto& a = host.axes[d];
    const auto& b = device.axes[d];
    require(a.periodic == b.periodic && a.control_count == b.control_count &&
                a.stride == b.stride && a.knot_count == b.knot_count &&
                host.input_counts[d] == device.input_counts[d],
            "axis metadata");
    const long double tolerance = 512 * std::numeric_limits<U>::epsilon();
    const auto knots = download(b.knots, b.knot_count);
    const auto reference_knots = download(a.knots, a.knot_count);
    for (std::size_t i = 0; i < knots.size(); ++i) {
        near(knots[i], reference_knots[i], tolerance,
             "device vs original knot");
    }
    near(b.lower, a.lower, tolerance, "lower bound");
    near(b.upper, a.upper, tolerance, "upper bound");
    auto f = device.factors[d];
    const auto exported = host.factors[d];
    const auto nf = f.main_size() + 2 * f.corner_size();
    require(f.count == exported.count && f.bandwidth == exported.bandwidth &&
                f.periodic == exported.periodic,
            "factor metadata");
    const auto original = download(exported.entries, nf);
    const auto packed = download(f.entries, nf);
    for (std::size_t i = 0; i < nf; ++i) {
        near(packed[i], original[i], tolerance, "device vs host LU");
    }
    f.entries = packed.data();
    const auto n = f.count;
    for (std::size_t i = 0; i < n; ++i) {
        const auto row = a.periodic ? (i + O / 2) % n : i;
        std::vector<long double> expected(n);
        if (!a.periodic && (i == 0 || i + 1 == n)) {
            expected[i] = 1.;
        } else {
            auto span = O;
            if (a.periodic) {
                span += i;
            } else {
                while (span + 1 < n && xs[i] >= knots[span + 1]) { ++span; }
            }
            for (std::size_t j = span - O; j <= span; ++j) {
                expected[j % n] += basis(knots, j, O, span, xs[i]);
            }
        }
        for (std::size_t col = 0; col < n; ++col) {
            long double lu = 0;
            for (std::size_t k = 0; k <= std::min(row, col); ++k) {
                lu += (row == k ? 1.L : static_cast<long double>(f(row, k))) *
                      f(k, col);
            }
            near(lu, expected[col], tolerance,
                 "LU residual vs independent interpolation row");
        }
    }
}

template <std::size_t O>
void check_cases() {
    using Geometry = intp::cuda::DeviceGeometry<1, O>;
    using Axis = intp::cuda::GeometryAxis<double>;
    using Host = intp::InterpolationFunctionTemplate<double, 1, O>;
    for (const bool periodic : {false, true}) {
        const auto min = periodic ? 1UL : std::max<std::size_t>(2, O + 1);
        for (std::size_t n = min; n <= 9; ++n) {
            for (const bool uniform : {false, true}) {
                const auto count = input_count(n, periodic);
                std::vector<double> xs(n + (periodic ? 1 : 0));
                for (std::size_t i = 0; i < xs.size(); ++i) {
                    xs[i] = -.5 + i * .25 + (uniform ? 0. : i * i / 128.);
                }
                const auto bounds = std::make_pair(xs.front(), xs.back());
                const Host cpu =
                    uniform ? Host(periodic, count, bounds)
                            : Host(periodic, count, intp::util::get_range(xs));
                const Geometry uploaded(cpu);
                DeviceCoordinates<double> input(xs);
                const typename Geometry::axes_type axes{
                    {uniform
                         ? Axis::uniform(count, xs.front(), xs.back(), periodic)
                         : Axis::nonuniform(count, input.data(), periodic)}};
                const Geometry device(axes);
                check_axis<O>(uploaded.view(), device.view(), 0, xs);
            }
        }
    }
}

template <std::size_t O, typename U>
void check_nodal_geometry(std::vector<U> x,
                          bool periodic = false,
                          bool uniform = false) {
    using G = intp::cuda::DeviceGeometry<1, O, U>;
    using Host = intp::InterpolationFunctionTemplate<U, 1, O, U>;
    const auto count = x.size() - (periodic ? 1 : 0);
    const auto inputs = input_count(count, periodic);
    const Host host =
        uniform ? Host(periodic, inputs, std::make_pair(x.front(), x.back()))
                : Host(periodic, inputs, intp::util::get_range(x));
    const DeviceCoordinates<U> coordinates(x);
    using Axis = intp::cuda::GeometryAxis<U>;
    const typename G::axes_type axes{
        {uniform ? Axis::uniform(inputs, x.front(), x.back(), periodic)
                 : Axis::nonuniform(inputs, coordinates.data(), periodic)}};
    G direct(axes), uploaded(host);
    std::vector<U> values(inputs);
    for (std::size_t i = 0; i < inputs; ++i) {
        values[i] = static_cast<U>(2 + 3 * (i % count));
    }
    DeviceCoordinates<U> samples(values), output(values);
    const auto verify = [&](auto view) {
        intp::cuda::detail::check_cuda(
            intp::cuda::evaluate_batch(view, coordinates.data(), output.data(),
                                       count),
            "Evaluating interpolation nodes");
        const auto result = download(output.data(), count);
        for (std::size_t i = 0; i < count; ++i) {
            near(result[i], values[i], 64 * std::numeric_limits<U>::epsilon(),
                 "interpolation at input sample");
        }
    };
    intp::cuda::ConstructionWorkspace<U, 1, O, U> ws;
    for (const auto* geometry : {&direct, &uploaded}) {
        ws.solve(geometry->view(), samples.data());
        verify(ws.view());
        intp::cuda::DevicePolynomial<U, 1, O, U> poly;
        poly.generate(ws.view());
        verify(poly.view());
    }
    auto field =
        host.interpolate(intp::Mesh<U, 1>(intp::util::get_range(values)));
#ifdef INTP_CELL_LAYOUT
    bool rejected = false;
    try {
        const intp::cuda::DeviceSpline<U, 1, O, U> snapshot(field.spline());
    } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "compact snapshots require CPU row-layout controls");
#else
    const intp::cuda::DeviceSpline<U, 1, O, U> snapshot(field.spline());
    verify(snapshot.view());
#endif
    field.generate_polynomial_form();
    const intp::cuda::DevicePolynomial<U, 1, O, U> poly(field.spline());
    verify(poly.view());
}

void check_numerical_knots() {
    const float m = 16777216.f;
    check_nodal_geometry<2, float>({m - 2, m, m + 2, m + 4});
    std::vector<float> translated(21);
    for (std::size_t i = 0; i < translated.size(); ++i) {
        translated[i] = 100000000.f + static_cast<float>(i) * (256.f / 20);
    }
    check_nodal_geometry<3>(translated, false, true);
    check_nodal_geometry<0, double>({1.2e308, 1.3e308});
    check_nodal_geometry<0, double>({0., 1., std::nextafter(1., 2.), 2.});
    check_nodal_geometry<0, double>({0., 1., std::nextafter(1., 2.)});
    check_nodal_geometry<0, double>({1., std::nextafter(1., 2.)}, false, true);
    std::vector<double> large(5);
    for (std::size_t i = 0; i < large.size(); ++i) {
        large[i] = (1.01 + .03 * i) * 1e308;
    }
    check_nodal_geometry<2>(large);
    check_nodal_geometry<1, float>({-.01f, .01f, 3.f, 1e8f}, true);

    // The periodic padded knots for this linear axis exceed double's range.
    using G = intp::cuda::DeviceGeometry<1, 1>;
    const auto n = input_count(2, true);
    const DeviceCoordinates<double> x({1.0e308, 1.5e308, 1.7e308});
    G good(G::axes_type{
        {intp::cuda::GeometryAxis<double>::uniform(n, 0., 2., true)}});
    const auto before = good.view();
    bool rejected = false;
    try {
        good.build(G::axes_type{
            {intp::cuda::GeometryAxis<double>::nonuniform(n, x.data(), true)}});
    } catch (const std::invalid_argument&) { rejected = true; }
    require(
        rejected && good.view().factors[0].entries == before.factors[0].entries,
        "unrepresentable padding must preserve previous geometry");

    intp::InterpolationFunctionTemplate<double, 1, 1> empty(
        2, std::make_pair(0., 2.));
    const auto retained = std::move(empty);
    require(retained.geometry_spline().range(0).second == 2.,
            "host geometry move");
    rejected = false;
    try {
        good.upload(empty);
    } catch (const std::logic_error&) { rejected = true; }
    require(
        rejected && good.view().factors[0].entries == before.factors[0].entries,
        "failed host geometry upload must preserve previous factors");
}

void check_long_axis() {
    constexpr std::size_t n = 4097;
    using G = intp::cuda::DeviceGeometry<1, 3>;
    const G::axes_type axes{{intp::cuda::GeometryAxis<double>::uniform(
        input_count(n, true), 0., double(n), true)}};
    G geometry(axes);
    auto f = geometry.view().factors[0];
    const auto packed_count = f.main_size() + 2 * f.corner_size();
    require(packed_count == 5 * n - 4, "linear cubic periodic storage");
    const auto stored = download(f.entries, packed_count);
    f.entries = stored.data();
    const std::size_t rows[]{0, 1, 127, 1024, n - 2, n - 1};
    for (auto r : rows) {
        const std::size_t cols[]{0,           n - 1,      r, (r + n - 1) % n,
                                 (r + 1) % n, (r + 3) % n};
        for (auto c : cols) {
            long double lu = 0;
            for (std::size_t k = 0; k <= std::min(r, c); ++k) {
                lu += (k == r ? 1.L : static_cast<long double>(f(r, k))) *
                      f(k, c);
            }
            const auto expected = r == c ? 2. / 3
                                  : (r + 1) % n == c || (r + n - 1) % n == c
                                      ? 1. / 6
                                      : 0.;
            near(lu, expected, 1e-13, "long cyclic collocation residual");
        }
    }
}

void check_mixed_and_rollback() {
    using G = intp::cuda::DeviceGeometry<2, 2, float>;
    using Axis = intp::cuda::GeometryAxis<float>;
    const std::vector<float> x{0.f, .25f, .5f, .75f, 1.f},
        y{-.25f, .125f, .5f, 1.f, 2.f};
    DeviceCoordinates<float> coords(y);
    const auto ny = input_count(y.size() - 1, true);
    const G::axes_type axes{{Axis::uniform(x.size(), 0.f, 1.f),
                             Axis::nonuniform(ny, coords.data(), true)}};
    const intp::InterpolationFunctionTemplate<float, 2, 2, float> cpu(
        {{false, true}}, intp::MeshDimension<2>(x.size(), ny),
        std::make_pair(0.f, 1.f), intp::util::get_range(y));
    G upload(cpu);
    cudaStream_t stream;
    intp::cuda::detail::check_cuda(
        cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking),
        "Creating geometry test stream");
    G geometry(axes, stream);
    const auto borrowed = geometry.view();
    G moved(std::move(geometry));
    check_axis<2>(upload.view(), borrowed, 0, x);
    check_axis<2>(upload.view(), moved.view(), 1, y);
    require(borrowed.axes[0].stride == y.size() - 1 &&
                borrowed.axes[1].stride == 1 && borrowed.input_counts[1] == ny,
            "normalized mixed geometry");
    const float invalid = y[1];
    intp::cuda::detail::check_cuda(
        cudaMemcpyAsync(coords.data() + 2, &invalid, sizeof(float),
                        cudaMemcpyHostToDevice, stream),
        "Corrupting device coordinate");
    bool rejected = false;
    try {
        moved.build(axes, stream);
    } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected &&
                borrowed.factors[0].entries == moved.view().factors[0].entries,
            "failed update preserves geometry");
    check_axis<2>(upload.view(), borrowed, 1, y);
    intp::cuda::detail::check_cuda(cudaStreamDestroy(stream),
                                   "Destroying geometry test stream");
}

}  // namespace

int main() {
    try {
        check_cases<0>();
        check_cases<1>();
        check_cases<2>();
        check_cases<3>();
        check_cases<4>();
        check_cases<5>();
        check_numerical_knots();
        check_mixed_and_rollback();
        check_long_axis();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
