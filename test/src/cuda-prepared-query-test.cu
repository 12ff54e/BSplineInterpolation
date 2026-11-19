#include <cuda_runtime.h>
#include <bsintp/Interpolation.hpp>
#include <bsintp/cuda/DeviceSpline.cuh>
#include <bsintp/cuda/PreparedQuery.cuh>

#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using Status = intp::cuda::EvaluationStatus;
constexpr std::size_t requests = 11;
// Include repeated per-axis orders, a duplicate mixed derivative, a zero
// derivative request and orders exceeding each of the tested spline degrees.
const std::array<std::size_t, requests * 2> orders{
    {1, 0, 0, 1, 1, 1, 2, 1, 1, 2, 0, 0, 1, 1, 4, 1, 0, 4, 2, 2, 0, 3}};

template <typename U>
struct Point {
    U x[2];
    bool finite;
};

template <typename T>
struct Results {
    T value, checked_value, value_only, checked_value_only;
    T partials[requests], checked_partials[requests];
    Status status, value_only_status;
};

template <typename View, typename U, typename T>
__global__ void query(View view,
                      const Point<U>* points,
                      std::size_t n,
                      const std::size_t* derivatives,
                      T sentinel,
                      Results<T>* output) {
    const auto i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) { return; }
    const auto p = points[i];
    auto& r = output[i];
    r = Results<T>{};
    r.checked_value = sentinel;
    r.checked_value_only = sentinel;
    for (auto& v : r.checked_partials) { v = sentinel; }
    r.status = intp::cuda::value_and_derivatives_at(
        view, p.x, derivatives, requests, r.checked_value, r.checked_partials);
    r.value_only_status = intp::cuda::value_and_derivatives_at(
        view, p.x, nullptr, 0, r.checked_value_only, nullptr);
    if (p.finite) {
        r.value = intp::cuda::value_and_derivatives(view, p.x, derivatives,
                                                    requests, r.partials);
        r.value_only =
            intp::cuda::value_and_derivatives(view, p.x, nullptr, 0, nullptr);
    }
}

template <typename View, typename U, typename T>
std::vector<Results<T>> run(View view,
                            const std::vector<Point<U>>& points,
                            T sentinel) {
    using namespace intp::cuda::detail;
    const auto n = points.size();
    const auto in = allocate_device_buffer<Point<U>>(n * sizeof(Point<U>));
    const auto out = allocate_device_buffer<Results<T>>(n * sizeof(Results<T>));
    const auto orders_d = allocate_device_buffer<std::size_t>(sizeof(orders));
    check_cuda(cudaMemcpy(in.get(), points.data(), n * sizeof(Point<U>),
                          cudaMemcpyHostToDevice),
               "Uploading query points");
    check_cuda(cudaMemcpy(orders_d.get(), orders.data(), sizeof(orders),
                          cudaMemcpyHostToDevice),
               "Uploading derivative orders");
    query<<<(n + 31) / 32, 32>>>(view, in.get(), n, orders_d.get(), sentinel,
                                 out.get());
    check_cuda(cudaGetLastError(), "Launching prepared query test");
    std::vector<Results<T>> result(n);
    check_cuda(cudaMemcpy(result.data(), out.get(), n * sizeof(Results<T>),
                          cudaMemcpyDeviceToHost),
               "Reading prepared outputs");
    return result;
}

void near(double actual, double expected, double tolerance = 2e-6) {
    if (!(std::abs(actual - expected) <=
          tolerance * (1. + std::abs(expected)))) {
        std::cerr << "got " << actual << ", expected " << expected << '\n';
        throw std::runtime_error("incorrect prepared query result");
    }
}

struct Pair {
    double x, y;
    __host__ __device__ Pair& operator+=(Pair p) {
        x += p.x;
        y += p.y;
        return *this;
    }
};
__host__ __device__ Pair operator*(float weight, Pair p) {
    return {weight * p.x, weight * p.y};
}
void near(Pair p, Pair expected) {
    near(p.x, expected.x);
    near(p.y, expected.y);
}

double quadratic(double c0, double c1, double c2, double x, std::size_t d) {
    return d == 0   ? c0 + c1 * x + c2 * x * x
           : d == 1 ? c1 + 2 * c2 * x
           : d == 2 ? 2 * c2
                    : 0.;
}

void vector_analytic() {
    using Spline = intp::BSpline<Pair, 2, 2, float>;
    const std::array<float, 6> knots{{0.f, 0.f, 0.f, 1.f, 1.f, 1.f}};
    const auto range = intp::util::get_range(knots);
    // Tensor products of Bernstein controls for two independent polynomials.
    const double ax[]{1., 1.5, 3.}, ay[]{1., 2., 4.};
    const double bx[]{2., 1.5, 4.}, by[]{1., 1., 0.};
    Spline::ControlPointContainer controls(3, 3);
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            controls(i, j) = {ax[i] * ay[j], bx[i] * by[j]};
        }
    const Spline spline(std::move(controls), range, range);
    const intp::cuda::DeviceSpline<Pair, 2, 2, float> gpu(spline);
    const auto nan = std::numeric_limits<float>::quiet_NaN();
    const std::vector<Point<float>> points{{{0.f, 1.f}, true},
                                           {{.25f, .875f}, true},
                                           {{1.f, 0.f}, true},
                                           {{1.125f, .5f}, true},
                                           {{.5f, nan}, false}};
    const Pair sentinel{77., -81.};
    const auto result = run(gpu.view(), points, sentinel);
    for (std::size_t i = 0; i < points.size(); ++i) {
        const auto& r = result[i];
        const double x = points[i].x[0], y = points[i].x[1];
        const auto status = !points[i].finite ? Status::nonfinite_coordinate
                            : x > 1.          ? Status::out_of_range
                                              : Status::success;
        if (r.status != status || r.value_only_status != status) {
            throw std::runtime_error("invalid coordinate status");
        }
        if (status != Status::success) {
            near(r.checked_value, sentinel);
            near(r.checked_value_only, sentinel);
            for (auto v : r.checked_partials) { near(v, sentinel); }
        }
        if (!points[i].finite) { continue; }
        const auto expected = [&](std::size_t dx, std::size_t dy) -> Pair {
            return {quadratic(1, 1, 1, x, dx) * quadratic(1, 2, 1, y, dy),
                    quadratic(2, -1, 3, x, dx) * quadratic(1, 0, -1, y, dy)};
        };
        near(r.value, expected(0, 0));
        near(r.value_only, expected(0, 0));
        if (status == Status::success) {
            near(r.checked_value, r.value);
            near(r.checked_value_only, r.value);
        }
        for (std::size_t m = 0; m < requests; ++m) {
            const auto ref = expected(orders[2 * m], orders[2 * m + 1]);
            near(r.partials[m], ref);
            if (status == Status::success) { near(r.checked_partials[m], ref); }
        }
    }
}

void periodic_cpu_reference() {
    using Field = intp::InterpolationFunction<double, 2, 3, float>;
    const std::array<float, 6> x{{-1.f, -.625f, -.25f, .125f, .625f, 1.f}};
#ifdef INTP_PERIODIC_NO_DUMMY_POINT
    constexpr std::size_t ny = 8;
#else
    constexpr std::size_t ny = 9;
#endif
    intp::Mesh<double, 2> values(x.size(), ny);
    for (std::size_t i = 0; i < x.size(); ++i)
        for (std::size_t j = 0; j < ny; ++j) {
            values(i, j) = (1. + x[i] * x[i] * x[i]) *
                           std::cos((j % 8) * std::acos(-1.) / 4.);
        }
    const Field field({{false, true}}, values, intp::util::get_range(x),
                      std::make_pair(0.f, 1.f));
    const intp::cuda::DeviceSpline<double, 2, 3, float> gpu(field.spline());
    const std::vector<Point<float>> points{
        {{-.125f, -2.5f}, true},
        {{-.5f, 0.f}, true},
        {{1.f, .375f}, true},
        {{0.f, std::nextafter(.375f, 0.f)}, true},
        {{.25f, 2.f}, true}};
    const auto results = run(gpu.view(), points, -91.);
    for (std::size_t i = 0; i < points.size(); ++i) {
        const auto& r = results[i];
        if (r.status != Status::success ||
            r.value_only_status != Status::success) {
            throw std::runtime_error("periodic coordinate rejected");
        }
        const Field::DimArray<float> xy{{points[i].x[0], points[i].x[1]}};
        near(r.value, field(xy), 2e-5);
        near(r.checked_value, field(xy), 2e-5);
        near(r.value_only, field(xy), 2e-5);
        near(r.checked_value_only, field(xy), 2e-5);
        for (std::size_t m = 0; m < requests; ++m) {
            const Field::DimArray<std::size_t> ds{
                {orders[2 * m], orders[2 * m + 1]}};
            const double expected = field.derivative(xy, ds);
            near(r.partials[m], expected, 3e-4);
            near(r.checked_partials[m], expected, 3e-4);
        }
    }
}
}  // namespace

int main() {
    try {
        vector_analytic();
        periodic_cpu_reference();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
