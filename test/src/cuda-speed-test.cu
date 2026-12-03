// CUDA construction and evaluation benchmark. Run --check to check arithmetic
// without timing, --quick for a short run, or no arguments for the full sweep.
// Build in Release without fast math. CSV times exclude the correctness oracle.
// peak_device_payload_bytes counts live user/library cudaMalloc bytes for each
// backend path, including persisted construction buffers and polynomial
// scratch. It excludes the runtime context, events, allocator rounding, and
// host memory.
// The CPU oracle and field batches both use compact row-major controls.
#undef INTP_CELL_LAYOUT
#ifndef INTP_MULTITHREAD
#define INTP_MULTITHREAD
#endif
#include <bsintp/Parallel.hpp>
#include <bsintp/cuda/Construction.cuh>
#include <bsintp/cuda/DeviceGeometry.cuh>
#include <bsintp/cuda/Polynomial.cuh>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
using CPU = intp::InterpolationFunctionTemplate<double, 2, 3>;
using Field = CPU::function_type;
using Geometry = intp::cuda::DeviceGeometry<2, 3>;
using Compact = intp::cuda::SplineView<double, 2, 3>;
using Polynomial = intp::cuda::DevicePolynomial<double, 2, 3>;
using Point = std::array<double, 2>;
namespace gpu = intp::cuda;

void check(cudaError_t status) {
    if (status != cudaSuccess) {
        throw std::runtime_error(cudaGetErrorString(status));
    }
}
void near(double a, double b, const char* label) {
    if (!(std::abs(a - b) <= 3e-9 * (1 + std::abs(b)))) {
        throw std::runtime_error(std::string(label) + ": " + std::to_string(a) +
                                 " vs " + std::to_string(b));
    }
}
struct Stream {
    cudaStream_t value;
    Stream() {
        check(cudaStreamCreateWithFlags(&value, cudaStreamNonBlocking));
    }
    ~Stream() { cudaStreamDestroy(value); }
    operator cudaStream_t() const { return value; }
    void finish() const { check(cudaStreamSynchronize(value)); }
};
struct Event {
    cudaEvent_t value;
    Event() { check(cudaEventCreate(&value)); }
    ~Event() { cudaEventDestroy(value); }
};
template <typename T>
struct Buffer {
    T* data = nullptr;
    std::size_t count;
    explicit Buffer(std::size_t n) : count(n) {
        if (n) { check(cudaMalloc(&data, n * sizeof(T))); }
    }
    ~Buffer() {
        if (data) { cudaFree(data); }
    }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    void upload(const T* source, cudaStream_t stream) const {
        if (count) {
            check(cudaMemcpyAsync(data, source, count * sizeof(T),
                                  cudaMemcpyHostToDevice, stream));
        }
    }
    void download(T* dest, cudaStream_t stream) const {
        if (count) {
            check(cudaMemcpyAsync(dest, data, count * sizeof(T),
                                  cudaMemcpyDeviceToHost, stream));
        }
    }
};

// This field is exactly representable. The first axis is a cubic polynomial;
// the second is a periodic uniform cardinal cubic with known coefficients.
// The closed-form weights and their derivative are independent of both
// backends.
struct Grid {
    std::size_t nx, ny, input_y;
    std::vector<double> periodic_controls;
    intp::Mesh<double, 2> samples;
    Grid(std::size_t x, std::size_t y)
        : nx(x),
          ny(y),
#ifdef INTP_PERIODIC_NO_DUMMY_POINT
          input_y(y),
#else
          input_y(y + 1),
#endif
          periodic_controls(ny),
          samples(nx, input_y) {
        const double pi = std::acos(-1.);
        for (std::size_t j = 0; j < ny; ++j) {
            const double phase = 2 * pi * j / ny;
            periodic_controls[j] =
                .7 * std::sin(phase) + .2 * std::cos(3 * phase);
        }
        for (std::size_t i = 0; i < nx; ++i)
            for (std::size_t j = 0; j < input_y; ++j) {
                samples(i, j) =
                    exact({{double(i) / (nx - 1), double(j) / ny}}, false);
            }
    }
    double exact(Point p, bool mixed) const {
        const double s = (p[1] - std::floor(p[1])) * ny;
        const auto j = static_cast<std::size_t>(std::floor(s));
        const double t = s - j, t2 = t * t, t3 = t * t * t, r = 1 - t;
        const double weights[4] = {r * r * r, 4 - 6 * t2 + 3 * t3,
                                   1 + 3 * t + 3 * t2 - 3 * t3, t3};
        const double derivatives[4] = {-3 * r * r, 9 * t2 - 12 * t,
                                       3 + 6 * t - 9 * t2, 3 * t2};
        double b = 0;
        for (std::size_t k = 0; k < 4; ++k) {
            b += periodic_controls[(j + ny + k - 1) % ny] *
                 (mixed ? derivatives[k] : weights[k]);
        }
        const double x = p[0];
        const double a = mixed ? .1 + .4 * x - .15 * x * x
                               : 1 + .1 * x + .2 * x * x - .05 * x * x * x;
        return a * b * (mixed ? double(ny) : 1.) / 6.;
    }
    CPU host_geometry() const {
        return CPU({{false, true}}, samples.dimension(), std::make_pair(0., 1.),
                   std::make_pair(0., 1.));
    }
    Geometry::axes_type axes() const {
        return {{gpu::GeometryAxis<double>::uniform(nx, 0., 1.),
                 gpu::GeometryAxis<double>::uniform(input_y, 0., 1., true)}};
    }
    std::size_t geometry_bytes() const {
        // Cubic ordinary bandwidth 2; periodic bandwidth 1 plus two corners.
        const auto knots = (nx + 4) + (ny + 7);
        const auto factors = nx * 5 + ny * 3 + 2 * (ny - 2);
        return (knots + factors) * sizeof(double);
    }
    std::size_t base_bytes(std::size_t fields = 1) const {
        return geometry_bytes() +
               fields * (samples.size() + nx * ny) * sizeof(double);
    }
    std::size_t polynomial_bytes() const {
        // 16 coefficients per cell, an equally sized intermediate, copied
        // knots, and 4x4 local basis matrices for the longest axis.
        return (2 * 16 * (nx - 3) * ny + (nx + 4 + ny + 7) +
                16 * std::max(nx - 3, ny)) *
               sizeof(double);
    }
};

struct Queries {
    std::vector<double> xy;
    std::vector<std::size_t> orders;
    const char* ordering;
    Queries(const Grid& grid, std::size_t count, bool coherent)
        : xy(2 * count),
          orders(2 * count, 1),
          ordering(coherent ? "coherent" : "random") {
        std::mt19937_64 rng(94187);
        std::vector<Point> points(count);
        const auto unit = [&] {
            return double(rng() >> 11) / 9007199254740992.;
        };
        for (auto& p : points) { p = {{unit(), unit()}}; }
        if (coherent) {
            const auto cell = [&](Point p) {
                return static_cast<std::size_t>(p[0] * (grid.nx - 1)) *
                           grid.ny +
                       static_cast<std::size_t>(p[1] * grid.ny);
            };
            std::stable_sort(
                points.begin(), points.end(),
                [&](Point a, Point b) { return cell(a) < cell(b); });
        }
        for (std::size_t i = 0; i < count; ++i) {
            xy[2 * i] = points[i][0];
            xy[2 * i + 1] = points[i][1];
        }
    }
    std::size_t size() const { return xy.size() / 2; }
    Point point(std::size_t i) const { return {{xy[2 * i], xy[2 * i + 1]}}; }
};

void cpu_queries(const Field& field,
                 const Queries& q,
                 bool mixed,
                 std::vector<double>& output,
                 bool parallel = true) {
    const auto evaluate = [&](std::size_t first, std::size_t end) {
        for (std::size_t i = first; i < end; ++i) {
            const auto p = q.point(i);
            output[i] = mixed ? field.derivative(p, q.orders[2 * i],
                                                 q.orders[2 * i + 1])
                              : field(p);
        }
    };
    if (parallel) {
        // The library's 8 pool workers and the calling thread share 32 ranges.
        intp::parallel_for(q.size(), (q.size() + 31) / 32, evaluate);
    } else {
        evaluate(0, q.size());
    }
}

Compact compact_view(Geometry::view_type geometry, const double* controls) {
    Compact view{};
    view.controls = controls;
    std::copy(geometry.axes, geometry.axes + 2, view.axes);
    return view;
}
void validate(const Grid& grid,
              const Queries& q,
              bool mixed,
              const std::vector<double>& output,
              const char* label) {
    for (std::size_t i = 0; i < output.size(); ++i) {
        near(output[i], grid.exact(q.point(i), mixed), label);
    }
}

std::ostringstream rows;

struct Row {
    const Grid& grid;
    std::size_t count = 0;
    const char *order = "na", *representation = "compact",
               *operation = "construction";
    std::size_t fields = 1;
    void print(const char* backend,
               const char* phase,
               const char* clock,
               int trials,
               double ms,
               std::size_t bytes) const {
        rows << grid.nx << ',' << grid.ny << ',' << fields << ',' << count
             << ',' << order << ',' << representation << ',' << operation << ','
             << backend << ',' << phase << ',' << clock << ',' << trials << ','
             << std::setprecision(9) << ms << ',' << bytes << '\n';
    }
};

struct Bench {
    int trials;  // Zero is an untimed correctness run.
    template <typename Prepare, typename Work>
    void wall(const Row& row,
              const char* backend,
              const char* phase,
              std::size_t bytes,
              Prepare prepare,
              Work work) const {
        prepare();
        work();
        if (!trials) return;
        std::vector<double> times;
        for (int trial = 0; trial < trials; ++trial) {
            prepare();
            const auto start = Clock::now();
            work();
            const auto end = Clock::now();
            times.push_back(
                std::chrono::duration<double, std::milli>(end - start).count());
        }
        std::sort(times.begin(), times.end());
        row.print(backend, phase, "wall", trials, times[times.size() / 2],
                  bytes);
    }
    template <typename Work>
    void kernel(const Row& row,
                const char* phase,
                std::size_t bytes,
                const Stream& stream,
                Work work) const {
        kernel_prepared(row, phase, bytes, stream, [] {}, work);
    }
    template <typename Prepare, typename Work>
    void kernel_prepared(const Row& row,
                         const char* phase,
                         std::size_t bytes,
                         const Stream& stream,
                         Prepare prepare,
                         Work work) const {
        prepare();
        work();
        stream.finish();
        if (!trials) return;
        Event begin, end;
        std::vector<float> times;
        for (int trial = 0; trial < trials; ++trial) {
            prepare();
            check(cudaEventRecord(begin.value, stream));
            work();
            check(cudaEventRecord(end.value, stream));
            check(cudaEventSynchronize(end.value));
            float ms;
            check(cudaEventElapsedTime(&ms, begin.value, end.value));
            times.push_back(ms);
        }
        std::sort(times.begin(), times.end());
        row.print("gpu", phase, "cuda_event", trials, times[times.size() / 2],
                  bytes);
    }
};
const auto noop = [] {};

std::size_t query_bytes(std::size_t count, bool mixed) {
    return count * (3 * sizeof(double) + (mixed ? 2 * sizeof(std::size_t) : 0));
}

// Each row uses the same process's first use of its backend. Host inputs and
// outputs exist before the clock starts; fresh geometry, buffers, construction,
// and evaluating the queries up to host-visible results are all included.
void first_call(const Grid& grid, const Queries& q, const Bench& bench) {
    Row row{grid, q.size(), q.ordering, "compact", "values"};
    std::vector<double> output(q.size());
    auto start = bench.trials ? Clock::now() : Clock::time_point{};
    {
        auto cpu = grid.host_geometry();
        auto field = cpu.interpolate(grid.samples);
        cpu_queries(field, q, false, output);
        if (bench.trials) {
            row.print(
                "cpu", "first_call", "wall", 1,
                std::chrono::duration<double, std::milli>(Clock::now() - start)
                    .count(),
                0);
        }
    }
    validate(grid, q, false, output, "CPU first call");
    start = bench.trials ? Clock::now() : Clock::time_point{};
    {
        Stream stream;
        Geometry geom(grid.axes(), stream);
        Buffer<double> source(grid.samples.size()), controls(grid.nx * grid.ny),
            coordinates(2 * q.size()), values(q.size());
        source.upload(grid.samples.data(), stream);
        check(gpu::construct_batch<3>(geom.view(), source.data, controls.data,
                                      1, stream));
        coordinates.upload(q.xy.data(), stream);
        check(gpu::evaluate_batch(compact_view(geom.view(), controls.data),
                                  coordinates.data, values.data, q.size(),
                                  stream));
        values.download(output.data(), stream);
        stream.finish();
        if (bench.trials) {
            row.print(
                "gpu", "first_call", "wall", 1,
                std::chrono::duration<double, std::milli>(Clock::now() - start)
                    .count(),
                grid.base_bytes() + query_bytes(q.size(), false));
        }
    }
    validate(grid, q, false, output, "GPU first call");
}

struct Pipeline {
    const Grid& grid;
    const CPU& cpu;
    Geometry::view_type geometry;
    const Buffer<double>& source;
    const Buffer<double>& controls;
    const Stream& stream;
    Compact compact() const { return compact_view(geometry, controls.data); }
    void construct() const {
        check(gpu::construct_batch<3>(geometry, source.data, controls.data, 1,
                                      stream));
    }
};

void validate_nodes(const Pipeline& path, const Field& reference) {
    const auto& grid = path.grid;
    const auto count = grid.nx * grid.ny;
    std::vector<double> xy(2 * count), result(count);
    const auto* expected_controls = reference.spline().control_points().data();
    path.controls.download(result.data(), path.stream);
    path.stream.finish();
    for (std::size_t k = 0; k < count; ++k) {
        near(result[k], expected_controls[k], "GPU compact control");
        const auto i = k / grid.ny, j = k % grid.ny;
        Point node{{double(i) / (grid.nx - 1), double(j) / grid.ny}};
        xy[2 * k] = node[0];
        xy[2 * k + 1] = node[1];
        near(reference(node), grid.samples(i, j), "CPU nodal residual");
    }
    Buffer<double> coordinates(2 * count), values(count);
    coordinates.upload(xy.data(), path.stream);
    check(gpu::evaluate_batch(path.compact(), coordinates.data, values.data,
                              count, path.stream));
    values.download(result.data(), path.stream);
    path.stream.finish();
    for (std::size_t k = 0; k < count; ++k) {
        near(result[k], grid.samples(k / grid.ny, k % grid.ny),
             "GPU nodal residual");
    }
}

template <typename View>
void query_case(const Pipeline& path,
                const Field& field,
                View view,
                Polynomial* polynomial,
                const Queries& q,
                bool mixed,
                const Bench& bench) {
    const auto& grid = path.grid;
    const auto count = q.size();
    const auto bytes = grid.base_bytes() + query_bytes(count, mixed) +
                       (polynomial ? grid.polynomial_bytes() : 0);
    const Row row{grid, count, q.ordering,
                  polynomial ? "polynomial" : "compact",
                  mixed ? "mixed_1_1" : "values"};
    // Query input/output allocations are outside resident and warm pipeline
    // phases. Result and coordinate buffers are reused by every repetition.
    std::unique_ptr<Buffer<double>> coordinates, values;
    std::unique_ptr<Buffer<std::size_t>> orders;
    bench.wall(
        row, "gpu", "allocate_query_buffers", bytes,
        [&] {
            coordinates.reset();
            values.reset();
            orders.reset();
        },
        [&] {
            coordinates.reset(new Buffer<double>(2 * count));
            values.reset(new Buffer<double>(count));
            orders.reset(new Buffer<std::size_t>(mixed ? 2 * count : 0));
        });
    std::vector<double> output(count);
    const auto upload = [&] {
        coordinates->upload(q.xy.data(), path.stream);
        orders->upload(q.orders.data(), path.stream);
    };
    const auto launch = [&] {
        check(mixed
                  ? gpu::derivative_batch(view, coordinates->data, orders->data,
                                          values->data, count, path.stream)
                  : gpu::evaluate_batch(view, coordinates->data, values->data,
                                        count, path.stream));
    };
    const auto download = [&] { values->download(output.data(), path.stream); };
    bench.wall(row, "cpu", "query_serial", 0, noop,
               [&] { cpu_queries(field, q, mixed, output, false); });
    validate(grid, q, mixed, output, "CPU serial evaluation");
    bench.wall(row, "cpu", "query_parallel", 0, noop,
               [&] { cpu_queries(field, q, mixed, output); });
    validate(grid, q, mixed, output, "CPU evaluation");
    bench.kernel(row, "query_h2d", bytes, path.stream, upload);
    bench.kernel(row, "query_kernel", bytes, path.stream, launch);
    bench.kernel(row, "result_d2h", bytes, path.stream, download);
    validate(grid, q, mixed, output, "GPU resident evaluation");
    const auto query_roundtrip = [&] {
        upload();
        launch();
        download();
        path.stream.finish();
    };
    bench.wall(row, "gpu", "query_roundtrip", bytes, noop, query_roundtrip);
    validate(grid, q, mixed, output, "GPU query roundtrip");
    bench.wall(row, "gpu", "field_and_query_roundtrip", bytes, noop, [&] {
        path.source.upload(grid.samples.data(), path.stream);
        path.construct();
        if (polynomial) { polynomial->generate(path.compact(), path.stream); }
        query_roundtrip();
    });
    validate(grid, q, mixed, output, "GPU field and query roundtrip");
    bench.wall(row, "cpu", "field_and_query_roundtrip", 0, noop, [&] {
        auto reconstructed = path.cpu.interpolate(grid.samples);
        if (polynomial) { reconstructed.generate_polynomial_form(); }
        cpu_queries(reconstructed, q, mixed, output);
    });
    validate(grid, q, mixed, output, "CPU field and query roundtrip");
}

template <typename View>
void query_sweep(const Pipeline& path,
                 const Field& field,
                 View view,
                 Polynomial* polynomial,
                 const std::vector<std::size_t>& counts,
                 const Bench& bench) {
    for (const auto count : counts) {
        for (bool coherent : {false, true}) {
            Queries q(path.grid, count, coherent);
            for (bool mixed : {false, true}) {
                query_case(path, field, view, polynomial, q, mixed, bench);
            }
        }
    }
}

// Two sets of different periodic data alternate between trials, so both CPU
// and GPU replace all fields on each reuse of the same factors. Source data
// generation and the independent CPU reference solves are outside all clocks.
struct FieldBatch {
    std::vector<intp::Mesh<double, 2>> meshes;
    std::vector<double> samples, reference;
    FieldBatch(const Grid& grid,
               const CPU& cpu,
               std::size_t fields,
               std::size_t version)
        : samples(fields * grid.samples.size()),
          reference(fields * grid.nx * grid.ny) {
        meshes.reserve(fields);
        for (std::size_t f = 0; f < fields; ++f) {
            const auto number = version * fields + f + 1;
            meshes.emplace_back(grid.nx, grid.input_y);
            auto& mesh = meshes.back();
            for (std::size_t i = 0; i < grid.nx; ++i) {
                const auto x = double(i) / (grid.nx - 1);
                for (std::size_t j = 0; j < grid.input_y; ++j) {
                    mesh(i, j) = (1 + .01 * number * x) *
                                     grid.samples(i, (j + number) % grid.ny) +
                                 .017 * number * (1 + x * x);
                }
            }
            std::copy_n(mesh.data(), mesh.size(),
                        samples.data() + f * mesh.size());
            const auto field = cpu.interpolate(mesh);
            const auto& controls = field.spline().control_points();
            std::copy_n(controls.data(), controls.size(),
                        reference.data() + f * controls.size());
        }
    }
    void check_controls(const std::vector<double>& actual) const {
        for (std::size_t k = 0; k < actual.size(); ++k) {
            near(actual[k], reference[k], "CUDA batched construction control");
        }
    }
};

void multi_field_construction(const Grid& grid,
                              const CPU& cpu,
                              Geometry::view_type geometry,
                              const Stream& stream,
                              const Bench& bench) {
    constexpr std::size_t fields = 16;
    Row row{grid};
    row.fields = fields;
    const std::array<FieldBatch, 2> batches{
        {FieldBatch(grid, cpu, fields, 0), FieldBatch(grid, cpu, fields, 1)}};
    std::size_t active = 1;
    const auto change = [&] { active = 1 - active; };
    std::array<Field, fields> host_output;
    bench.wall(row, "cpu", "control_construction", 0, change, [&] {
        intp::parallel_for(fields, 1, [&](std::size_t begin, std::size_t end) {
            for (std::size_t f = begin; f < end; ++f) {
                cpu.interpolate(host_output[f], batches[active].meshes[f]);
            }
        });
    });
    for (std::size_t f = 0; f < fields; ++f) {
        const auto& controls = host_output[f].spline().control_points();
        for (std::size_t i = 0; i < controls.size(); ++i) {
            near(controls.data()[i],
                 batches[active].reference[f * controls.size() + i],
                 "CPU parallel batched control");
        }
    }
    const auto bytes = grid.base_bytes(fields);
    Buffer<double> source(fields * grid.samples.size()),
        controls(fields * grid.nx * grid.ny);
    std::vector<double> result(controls.count);
    const auto upload = [&] {
        source.upload(batches[active].samples.data(), stream);
    };
    const auto read = [&] {
        controls.download(result.data(), stream);
        stream.finish();
    };
    const auto normalize = [&] {
        check(gpu::detail::normalize_samples<3>(geometry, source.data,
                                                controls.data, fields, stream));
    };
    const auto solve = [&] {
        check(gpu::detail::solve_axes<3>(geometry, controls.data, fields,
                                         stream));
    };
    const auto construct = [&] {
        check(gpu::construct_batch<3>(geometry, source.data, controls.data,
                                      fields, stream));
    };
    const auto changed_input = [&] {
        change();
        upload();
    };
    bench.kernel_prepared(row, "sample_h2d", bytes, stream, change, upload);
    bench.kernel_prepared(row, "normalize_samples", bytes, stream,
                          changed_input, normalize);
    bench.kernel_prepared(
        row, "strided_axis_solves", bytes, stream,
        [&] {
            changed_input();
            normalize();
        },
        solve);
    read();
    batches[active].check_controls(result);
    bench.kernel_prepared(row, "control_construction", bytes, stream,
                          changed_input, construct);
    read();
    batches[active].check_controls(result);
    const auto roundtrip = [&] {
        upload();
        construct();
        read();
    };
    bench.wall(row, "gpu", "control_roundtrip", bytes, change, roundtrip);
    batches[active].check_controls(result);
    // Verify every control on both updates even in the one-pass --check mode.
    change();
    roundtrip();
    batches[active].check_controls(result);
}

void run_grid(const Grid& grid,
              const std::vector<std::size_t>& counts,
              const Bench& bench) {
    const Row construction{grid};
    std::unique_ptr<CPU> cpu;
    bench.wall(
        construction, "cpu", "geometry_build", 0, [&] { cpu.reset(); },
        [&] { cpu.reset(new CPU(grid.host_geometry())); });
    std::unique_ptr<Field> compact;
    bench.wall(
        construction, "cpu", "control_construction", 0,
        [&] { compact.reset(); },
        [&] { compact.reset(new Field(cpu->interpolate(grid.samples))); });
    Stream stream;
    std::unique_ptr<Geometry> geometry;
    bench.wall(
        construction, "gpu", "host_factor_upload", grid.geometry_bytes(),
        [&] { geometry.reset(); },
        [&] { geometry.reset(new Geometry(*cpu, stream)); });
    {
        Buffer<double> source(grid.samples.size()), controls(grid.nx * grid.ny);
        const Pipeline imported{grid,   *cpu,     geometry->view(),
                                source, controls, stream};
        source.upload(grid.samples.data(), stream);
        imported.construct();
        validate_nodes(imported, *compact);
    }
    bench.wall(
        construction, "gpu", "geometry_build",
        grid.geometry_bytes() + sizeof(int), [&] { geometry.reset(); },
        [&] { geometry.reset(new Geometry(grid.axes(), stream)); });
    const auto gv = geometry->view();
    multi_field_construction(grid, *cpu, gv, stream, bench);
    std::unique_ptr<Buffer<double>> source, controls;
    bench.wall(
        construction, "gpu", "allocate_field_buffers", grid.base_bytes(),
        [&] {
            source.reset();
            controls.reset();
        },
        [&] {
            source.reset(new Buffer<double>(grid.samples.size()));
            controls.reset(new Buffer<double>(grid.nx * grid.ny));
        });
    const Pipeline path{grid, *cpu, gv, *source, *controls, stream};
    bench.kernel(construction, "sample_h2d", grid.base_bytes(), stream,
                 [&] { source->upload(grid.samples.data(), stream); });
    const auto normalize = [&] {
        check(gpu::detail::normalize_samples<3>(gv, source->data,
                                                controls->data, 1, stream));
    };
    bench.kernel(construction, "normalize_samples", grid.base_bytes(), stream,
                 normalize);
    bench.kernel_prepared(
        construction, "strided_axis_solves", grid.base_bytes(), stream,
        normalize, [&] {
            check(gpu::detail::solve_axes<3>(gv, controls->data, 1, stream));
        });
    validate_nodes(path, *compact);
    bench.kernel(construction, "control_construction", grid.base_bytes(),
                 stream, [&] { path.construct(); });
    std::vector<double> downloaded_controls(grid.nx * grid.ny);
    bench.wall(construction, "gpu", "control_roundtrip", grid.base_bytes(),
               noop, [&] {
                   source->upload(grid.samples.data(), stream);
                   path.construct();
                   controls->download(downloaded_controls.data(), stream);
                   stream.finish();
               });
    for (std::size_t i = 0; i < downloaded_controls.size(); ++i) {
        near(downloaded_controls[i],
             compact->spline().control_points().data()[i],
             "GPU control roundtrip");
    }
    query_sweep(path, *compact, path.compact(), nullptr, counts, bench);

    const Row conversion{grid, 0, "na", "polynomial", "conversion"};
    std::unique_ptr<Field> cpu_poly;
    bench.wall(
        conversion, "cpu", "generate_polynomial", 0,
        [&] { cpu_poly.reset(new Field(*compact)); },
        [&] { cpu_poly->generate_polynomial_form(); });
    const auto poly_bytes = grid.base_bytes() + grid.polynomial_bytes();
    std::unique_ptr<Polynomial> device_poly;
    bench.wall(
        conversion, "gpu", "allocate_and_generate_polynomial", poly_bytes,
        [&] { device_poly.reset(); },
        [&] {
            device_poly.reset(new Polynomial);
            device_poly->generate(path.compact(), stream);
            stream.finish();
        });
    bench.kernel(conversion, "regenerate_polynomial", poly_bytes, stream,
                 [&] { device_poly->generate(path.compact(), stream); });
    query_sweep(path, *cpu_poly, device_poly->view(), device_poly.get(), counts,
                bench);
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        if (argc > 2 ||
            !(mode.empty() || mode == "--check" || mode == "--quick")) {
            std::cerr << "Usage: cuda-speed-test [--check|--quick]\n";
            return 2;
        }
        Bench bench{mode == "--check" ? 0 : mode == "--quick" ? 3 : 9};
        Grid first(33, 29);
        Queries cold(first, bench.trials ? 1024 : 257, false);
        first_call(first, cold, bench);
        const std::vector<std::size_t> counts =
            bench.trials == 0   ? std::vector<std::size_t>{257}
            : bench.trials == 3 ? std::vector<std::size_t>{1024, 65536}
                                : std::vector<std::size_t>{1024, 65536, 262144};
        run_grid(first, counts, bench);
        if (mode != "--quick") { run_grid(Grid(129, 97), counts, bench); }
        if (bench.trials) {
            std::cout << "nx,ny,fields,queries,ordering,representation,"
                         "operation,backend,phase,clock,iterations,median_ms,"
                         "peak_device_payload_bytes\n"
                      << rows.str();
        } else {
            std::cout << "CUDA benchmark arithmetic checks passed\n";
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
