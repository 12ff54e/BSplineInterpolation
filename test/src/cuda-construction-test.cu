#include <bsintp/cuda/Batch.cuh>
#include <bsintp/cuda/Construction.cuh>
#include <bsintp/cuda/DeviceGeometry.cuh>

#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void require(bool pass, const char* message) {
    if (!pass) { throw std::runtime_error(message); }
}

void check(cudaError_t error) {
    if (error != cudaSuccess) {
        throw std::runtime_error(cudaGetErrorString(error));
    }
}

void near(double actual, double expected, double tolerance, const char* label) {
    if (!(std::abs(actual - expected) <=
          tolerance * (1 + std::abs(expected)))) {
        throw std::runtime_error(std::string(label) + ": " +
                                 std::to_string(actual) + " versus " +
                                 std::to_string(expected));
    }
}

struct Stream {
    cudaStream_t handle;
    Stream() {
        check(cudaStreamCreateWithFlags(&handle, cudaStreamNonBlocking));
    }
    ~Stream() { cudaStreamDestroy(handle); }
    Stream(const Stream&) = delete;
    Stream& operator=(const Stream&) = delete;
    operator cudaStream_t() const { return handle; }
};

template <typename T>
struct Buffer {
    T* data;
    std::size_t size;
    explicit Buffer(std::size_t n) : size(n) {
        check(cudaMalloc(&data, n * sizeof(T)));
    }
    ~Buffer() { cudaFree(data); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    void write(const std::vector<T>& values, cudaStream_t stream) {
        require(values.size() == size, "wrong test upload size");
        check(cudaMemcpyAsync(data, values.data(), size * sizeof(T),
                              cudaMemcpyHostToDevice, stream));
    }
    std::vector<T> read(cudaStream_t stream) const {
        std::vector<T> result(size);
        check(cudaMemcpyAsync(result.data(), data, size * sizeof(T),
                              cudaMemcpyDeviceToHost, stream));
        check(cudaStreamSynchronize(stream));
        return result;
    }
};

std::size_t periodic_values(std::size_t unique) {
#ifdef INTP_PERIODIC_NO_DUMMY_POINT
    return unique;
#else
    return unique + 1;
#endif
}

template <std::size_t O, typename U>
void check_fields(std::size_t nx, std::size_t ny) {
    using Geometry = intp::InterpolationFunctionTemplate<double, 2, O, U>;
    using Owner = intp::cuda::DeviceGeometry<2, O, U>;
    using Workspace = intp::cuda::ConstructionWorkspace<double, 2, O, U>;
    const auto m = periodic_values(ny);
    const std::size_t nodes = nx * ny;
    const double tol = std::is_same<U, float>::value ? 4e-4 : 2e-10;
    std::vector<U> x(nx), y(ny + 1);
    for (std::size_t i = 0; i < nx; ++i) { x[i] = U(.3 * i + .06 * i * i); }
    for (std::size_t j = 0; j <= ny; ++j) { y[j] = U(.7 * j + .013 * j * j); }
    Geometry cpu({{false, true}}, intp::MeshDimension<2>(nx, m),
                 intp::util::get_range(x), intp::util::get_range(y));
    std::vector<double> samples(2 * nx * m);
    std::array<typename Geometry::function_type, 2> references;
    std::vector<U> coordinates;
    std::vector<std::size_t> orders;
    for (std::size_t f = 0; f < 2; ++f) {
        intp::Mesh<double, 2> values(nx, m);
        for (std::size_t i = 0; i < nx; ++i) {
            for (std::size_t j = 0; j < m; ++j) {
                const auto v =
                    j == ny ? 99999.
                            : f + std::cos(.4 * i + .8 * j + f) + .1 * i * j;
                samples[(f * nx + i) * m + j] = values(i, j) = v;
                if (f == 0 && j < ny) {
                    coordinates.push_back(x[i]);
                    coordinates.push_back(y[j]);
                    orders.push_back(1);
                    orders.push_back(1);
                }
            }
        }
        references[f] = cpu.interpolate(values);
    }
    Stream solve_stream, read_stream;
    Buffer<U> device_x(nx), device_y(ny + 1), queries(coordinates.size());
    Buffer<double> input(samples.size()), result(nodes);
    Buffer<std::size_t> derivative_orders(orders.size());
    device_x.write(x, solve_stream);
    device_y.write(y, solve_stream);
    input.write(samples, solve_stream);
    queries.write(coordinates, read_stream);
    derivative_orders.write(orders, read_stream);
    Owner uploaded(cpu, solve_stream);
    const auto axes = typename Owner::axes_type{
        {intp::cuda::GeometryAxis<U>::nonuniform(nx, device_x.data),
         intp::cuda::GeometryAxis<U>::nonuniform(m, device_y.data, true)}};
    Owner built(axes, solve_stream);
    Workspace work;
    for (auto* owner : {&uploaded, &built}) {
        const auto g = owner->view();
        work.solve(g, input.data, 1, read_stream);
        work.solve(g, input.data, 2, solve_stream);
        work.wait_on(read_stream);
        const auto* first = work.view().controls;
        for (std::size_t f = 0; f < 2; ++f) {
            const auto view = work.view(f);
            require(view.controls == first + f * nodes,
                    "field layout must be compact");
            std::vector<double> control(nodes);
            check(cudaMemcpyAsync(control.data(), view.controls,
                                  nodes * sizeof(double),
                                  cudaMemcpyDeviceToHost, read_stream));
            check(intp::cuda::evaluate_batch(view, queries.data, result.data,
                                             nodes, read_stream));
            const auto values = result.read(read_stream);
            check(intp::cuda::derivative_batch(
                view, queries.data, derivative_orders.data, result.data, nodes,
                read_stream));
            const auto derivatives = result.read(read_stream);
            for (std::size_t i = 0; i < nx; ++i) {
                for (std::size_t j = 0; j < ny; ++j) {
                    const auto k = i * ny + j;
                    near(control[k],
                         references[f].spline().control_points().data()[k], tol,
                         "control");
                    near(values[k], samples[(f * nx + i) * m + j], tol,
                         "nodal residual");
                    near(derivatives[k],
                         references[f].derivative({{x[i], y[j]}}, 1, 1), tol,
                         "mixed derivative");
                }
            }
        }
        work.solve(g, input.data + nx * m, 1, read_stream);
        require(work.view().controls == first,
                "repeat solve should reuse storage");
        check(cudaStreamSynchronize(read_stream));
        require(intp::cuda::construct_batch<O>(g, input.data, input.data, 1) ==
                    cudaErrorInvalidValue,
                "overlapping source and output must be rejected");
        auto invalid = g;
        invalid.factors[1].entries = nullptr;
        require(intp::cuda::construct_batch<O>(invalid, input.data, result.data,
                                               1) == cudaErrorInvalidValue,
                "missing factors must be rejected");
        require(intp::cuda::construct_batch<O>(
                    g, input.data, result.data,
                    std::numeric_limits<std::size_t>::max()) ==
                    cudaErrorInvalidValue,
                "overflowing batches must be rejected");
        bool rejected_overlap = false;
        try {
            work.solve(g, work.view().controls, 1, read_stream);
        } catch (const std::invalid_argument&) { rejected_overlap = true; }
        require(rejected_overlap && work.view().controls == first,
                "rejected reuse must preserve the old field");
        Workspace moved(std::move(work));
        bool moved_empty = false;
        try {
            work.view();
        } catch (const std::out_of_range&) { moved_empty = true; }
        require(moved_empty && moved.view().controls == first,
                "moving a workspace must transfer its views");
        work = std::move(moved);
        const auto repeated = work.view();
        check(intp::cuda::evaluate_batch(repeated, queries.data, result.data,
                                         nodes, read_stream));
        const auto values = result.read(read_stream);
        near(values[0], samples[nx * m], tol, "reused field");
        work.solve(g, nullptr, 0, read_stream);
        bool empty = false;
        try {
            work.view();
        } catch (const std::out_of_range&) { empty = true; }
        require(empty, "zero fields must clear the published view");
        check(intp::cuda::construct_batch<O, double>(g, nullptr, nullptr, 0,
                                                     read_stream));
    }
}

struct Pair {
    double x, y;
    INTP_DETAIL_HOST_DEVICE Pair& operator-=(Pair other) {
        x -= other.x;
        y -= other.y;
        return *this;
    }
    INTP_DETAIL_HOST_DEVICE Pair& operator/=(double c) {
        x /= c;
        y /= c;
        return *this;
    }
    INTP_DETAIL_HOST_DEVICE Pair& operator+=(Pair other) {
        x += other.x;
        y += other.y;
        return *this;
    }
};
INTP_DETAIL_HOST_DEVICE Pair operator*(double a, Pair p) {
    return {a * p.x, a * p.y};
}

void check_vector_lines() {
    using CPU = intp::InterpolationFunctionTemplate<double, 3, 2>;
    using GPU = intp::cuda::DeviceGeometry<3, 2>;
    const std::size_t nx = 4, ny = 3, nz = 5, m = periodic_values(ny);
    intp::Mesh<double, 3> a(nx, m, nz), b(nx, m, nz);
    CPU cpu({{false, true, false}}, a.dimension(), std::make_pair(0., 3.),
            std::make_pair(0., 3.), std::make_pair(0., 4.));
    std::vector<Pair> values(a.size());
    for (std::size_t i = 0; i < nx; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            for (std::size_t k = 0; k < nz; ++k) {
                auto idx = (i * m + j) * nz + k;
                a(i, j, k) = i + std::sin(j + .3 * k);
                b(i, j, k) = k + std::cos(.5 * i + j) + i * j * k;
                values[idx] = {a(i, j, k), b(i, j, k)};
            }
        }
    }
    const auto ar = cpu.interpolate(a), br = cpu.interpolate(b);
    Stream stream;
    GPU geometry(cpu, stream);
    Buffer<Pair> input(a.size()), output(nx * ny * nz);
    input.write(values, stream);
    check(intp::cuda::construct_batch<2>(geometry.view(), input.data,
                                         output.data, 1, stream));
    const auto got = output.read(stream);
    for (std::size_t k = 0; k < got.size(); ++k) {
        near(got[k].x, ar.spline().control_points().data()[k], 1e-10,
             "vector x control");
        near(got[k].y, br.spline().control_points().data()[k], 1e-10,
             "vector y control");
    }
    intp::cuda::SplineView<Pair, 3, 2> field{};
    field.controls = output.data;
    const auto g = geometry.view();
    for (std::size_t d = 0; d < 3; ++d) { field.axes[d] = g.axes[d]; }
    const std::array<double, 3> point{{.4, 1.1, 1.75}};
    Buffer<double> query(3);
    Buffer<std::size_t> orders(3);
    Buffer<Pair> result(1);
    const std::vector<double> host_query(point.begin(), point.end());
    query.write(host_query, stream);
    const std::vector<std::size_t> mixed{1, 0, 1};
    orders.write(mixed, stream);
    check(
        intp::cuda::evaluate_batch(field, query.data, result.data, 1, stream));
    const auto value = result.read(stream).front();
    near(value.x, ar(point), 1e-10, "vector field value");
    near(value.y, br(point), 1e-10, "vector field value");
    check(intp::cuda::derivative_batch(field, query.data, orders.data,
                                       result.data, 1, stream));
    const auto derivative = result.read(stream).front();
    near(derivative.x, ar.derivative(point, 1, 0, 1), 1e-10,
         "vector mixed derivative");
    near(derivative.y, br.derivative(point, 1, 0, 1), 1e-10,
         "vector mixed derivative");
}

}  // namespace

int main() {
    try {
        check_fields<3, double>(8, 7);
        check_fields<2, float>(7, 5);
        check_fields<0, double>(2, 1);
        check_fields<5, double>(6, 1);
        check_vector_lines();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
