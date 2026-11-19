#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <bsintp/cuda/Construction.cuh>
#include <bsintp/cuda/DeviceGeometry.cuh>
#include <bsintp/cuda/Polynomial.cuh>
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>

// An end-to-end client. The reference uses the input field's analytical
// y,z dependence and the prescribed values at its periodic x nodes.
namespace {
void check(cudaError_t status) {
    if (status != cudaSuccess) {
        throw std::runtime_error(cudaGetErrorString(status));
    }
}
struct Free {
    void operator()(void* p) const { cudaFree(p); }
};
template <class T>
std::unique_ptr<T[], Free> managed(std::size_t count) {
    T* ptr = nullptr;
    check(cudaMallocManaged(&ptr, count * sizeof(T)));
    return std::unique_ptr<T[], Free>(ptr);
}
constexpr std::size_t nx = 7, ny = 6, nz = 5, fields = 2, queries = 35;
#ifdef INTP_PERIODIC_NO_DUMMY_POINT
constexpr auto nx_input = nx;
#else
constexpr auto nx_input = nx + 1;
#endif
double weight(std::size_t i) {
    return .125 * i * i - .5 * i + 2.;
}
double field(std::size_t f, double w, double y, double z) {
    return 4. * f + (1. + f) * w * (1. + y + z + 2. * y * z);
}
void run(cudaStream_t stream) {
    using namespace intp::cuda;
    const std::array<double, nx + 1> x{{0., .5, 1., 1.25, 2.5, 3., 3.75, 4.}};
    const std::array<double, ny> y{{-2., -1.5, -.25, .5, 1.75, 2.}};
    auto dx = managed<double>(x.size()), dy = managed<double>(y.size());
    std::copy(x.begin(), x.end(), dx.get());
    std::copy(y.begin(), y.end(), dy.get());
    auto samples = managed<double>(fields * nx_input * ny * nz);
    for (std::size_t f = 0; f < fields; ++f) {
        for (std::size_t i = 0; i < nx_input; ++i) {
            for (std::size_t j = 0; j < ny; ++j) {
                for (std::size_t k = 0; k < nz; ++k) {
                    samples[((f * nx_input + i) * ny + j) * nz + k] =
                        field(f, weight(i % nx), y[j], .5 * k - 1.);
                }
            }
        }
    }
    using Axis = GeometryAxis<double>;
    const DeviceGeometry<3, 3>::axes_type axes{
        {Axis::nonuniform(nx_input, dx.get(), true),
         Axis::nonuniform(ny, dy.get()), Axis::uniform(nz, -1., 1.)}};
    DeviceGeometry<3, 3> geometry(axes, stream);
    ConstructionWorkspace<double, 3, 3> workspace;
    workspace.solve(geometry.view(), samples.get(), fields, stream);
    auto points = managed<double>(3 * queries);
    auto orders = managed<std::size_t>(3 * queries);
    auto result = managed<double>(4 * queries);
    for (std::size_t i = 0; i < queries; ++i) {
        points[3 * i] = x[i % nx] + (int(i % 3) - 1) * 4.;
        points[3 * i + 1] = (int(i % 11) - 5) / 3.;
        points[3 * i + 2] = (int(i % 5) - 2) / 2.;
        orders[3 * i] = 0;
        orders[3 * i + 1] = 1;
        orders[3 * i + 2] = 1;
    }
    DevicePolynomial<double, 3, 3> poly;
    for (std::size_t f = 0; f < fields; ++f) {
        const auto compact = workspace.view(f);
        poly.generate(compact, stream);
        check(evaluate_batch(compact, points.get(), result.get(), queries,
                             stream));
        check(derivative_batch(compact, points.get(), orders.get(),
                               result.get() + queries, queries, stream));
        check(evaluate_batch(poly.view(), points.get(),
                             result.get() + 2 * queries, queries, stream));
        check(derivative_batch(poly.view(), points.get(), orders.get(),
                               result.get() + 3 * queries, queries, stream));
        check(cudaStreamSynchronize(stream));
        for (std::size_t i = 0; i < queries; ++i) {
            for (std::size_t batch = 0; batch < 4; ++batch) {
                const double expected =
                    batch % 2 ? 2. * (1. + f) * weight(i % nx)
                              : field(f, weight(i % nx), points[3 * i + 1],
                                      points[3 * i + 2]);
                const double actual = result[batch * queries + i];
                if (!(std::abs(expected - actual) <
                      2e-10 * (1. + std::abs(expected)))) {
                    throw std::runtime_error(
                        "Device-built field disagrees with the analytic "
                        "reference");
                }
            }
        }
    }
}
}  // namespace
int main() {
    try {
        cudaStream_t stream;
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        run(stream);
        check(cudaStreamDestroy(stream));
    } catch (const std::exception& e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
