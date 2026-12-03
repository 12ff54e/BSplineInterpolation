#include <cuda_runtime.h>
#include <bsintp/Interpolation.hpp>
#include <bsintp/cuda/Batch.cuh>
#include <bsintp/cuda/DeviceSpline.cuh>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace {

using intp::cuda::DeviceSpline;
using Status = intp::cuda::EvaluationStatus;

void require(bool ok, const char* message) {
    if (!ok) { throw std::runtime_error(message); }
}

void check_cuda(cudaError_t error, const char* operation) {
    if (error != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " +
                                 cudaGetErrorString(error));
    }
}

#ifndef INTP_CELL_LAYOUT
void near(double actual, double expected, double tolerance, const char* test) {
    if (!(std::abs(actual - expected) <=
          tolerance * (1 + std::abs(expected)))) {
        std::ostringstream message;
        message.precision(17);
        message << test << ": got " << actual << ", expected " << expected;
        throw std::runtime_error(message.str());
    }
}

class Stream {
   public:
    Stream() {
        check_cuda(cudaStreamCreateWithFlags(&stream_, cudaStreamNonBlocking),
                   "create nonblocking stream");
    }
    ~Stream() { cudaStreamDestroy(stream_); }
    operator cudaStream_t() const { return stream_; }
    Stream(const Stream&) = delete;
    Stream& operator=(const Stream&) = delete;

   private:
    cudaStream_t stream_;
};

template <typename T>
class DeviceBuffer {
   public:
    explicit DeviceBuffer(std::size_t n) {
        check_cuda(cudaMalloc(&data, n * sizeof(T)), "allocate batch");
    }
    ~DeviceBuffer() { cudaFree(data); }
    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;

    T* data = nullptr;
};

template <typename U, std::size_t D>
struct Query {
    U coordinates[D];
    std::size_t derivatives[D];
    bool unchecked = true;
};

template <typename T>
struct Result {
    T value, derivative, checked_value, checked_derivative;
    Status value_status, derivative_status;
};

template <typename View, typename U, std::size_t D, typename T>
__global__ void evaluate(View spline,
                         const Query<U, D>* queries,
                         Result<T>* results,
                         std::size_t n) {
    const std::size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) { return; }
    const auto& q = queries[i];
    auto& r = results[i];
    r = Result<T>{};
    if constexpr (std::is_arithmetic<T>::value) {
        r.checked_value = r.checked_derivative = T{19};
    }
    if (q.unchecked) {
        r.value = spline.value(q.coordinates);
        r.derivative = spline.derivative(q.coordinates, q.derivatives);
    }
    r.value_status = spline.value_at(q.coordinates, r.checked_value);
    r.derivative_status = spline.derivative_at(q.coordinates, q.derivatives,
                                               r.checked_derivative);
}

// Allocate and transfer the queries before uploading any spline. Launching
// into this stream immediately after upload checks the snapshot's readiness.
template <typename T, std::size_t D, typename U = double>
class Batch {
   public:
    explicit Batch(const std::vector<Query<U, D>>& queries)
        : n_(queries.size()), queries_(n_), results_(n_) {
        check_cuda(cudaMemcpyAsync(queries_.data, queries.data(),
                                   n_ * sizeof(Query<U, D>),
                                   cudaMemcpyHostToDevice, stream_),
                   "copy queries");
        check_cuda(cudaStreamSynchronize(stream_), "finish query setup");
    }

    template <typename View>
    std::vector<Result<T>> run(View view) const {
        evaluate<<<static_cast<unsigned>((n_ + 31) / 32), 32, 0, stream_>>>(
            view, queries_.data, results_.data, n_);
        check_cuda(cudaGetLastError(), "launch evaluation");
        std::vector<Result<T>> result(n_);
        check_cuda(cudaMemcpyAsync(result.data(), results_.data,
                                   n_ * sizeof(Result<T>),
                                   cudaMemcpyDeviceToHost, stream_),
                   "read results");
        check_cuda(cudaStreamSynchronize(stream_), "finish evaluation");
        return result;
    }

   private:
    std::size_t n_;
    Stream stream_;
    DeviceBuffer<Query<U, D>> queries_;
    DeviceBuffer<Result<T>> results_;
};

template <typename T>
void check_status(const Result<T>& result, Status expected) {
    require(result.value_status == expected, "incorrect checked value status");
    require(result.derivative_status == expected,
            "incorrect checked derivative status");
}

void check_batch_launchers() {
    using intp::cuda::derivative_batch;
    using intp::cuda::evaluate_batch;
    const auto bilinear = [](double x, double y) {
        return 1. + 2. * x + 3. * y + 4. * x * y;
    };
    using Spline = intp::BSpline<double, 2, 1, float>;
    const std::array<float, 4> knots{{0.f, 0.f, 1.f, 1.f}};
    Spline::ControlPointContainer controls(2, 2);
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0; j < 2; ++j) { controls(i, j) = bilinear(i, j); }
    }
    const auto range = intp::util::get_range(knots);
    const Spline source(std::move(controls), range, range);
    const DeviceSpline<double, 2, 1, float> owner(source);
    const auto view = owner.view();
    constexpr std::size_t n = 1031;
    Stream stream;
    DeviceBuffer<float> coordinates(2 * n);
    DeviceBuffer<std::size_t> orders(2 * n);
    DeviceBuffer<double> values(n), derivatives(n);
    std::vector<float> x(2 * n);
    std::vector<std::size_t> d(2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        x[2 * i] = static_cast<float>(i % 31) / 32.f;
        x[2 * i + 1] = static_cast<float>(i % 61) / 64.f;
        d[2 * i] = i % 3;
        d[2 * i + 1] = (i / 3) % 2;
    }

    check_cuda(evaluate_batch(view, nullptr, nullptr, 0), "empty value batch");
    check_cuda(derivative_batch(view, nullptr, nullptr, nullptr, 0, stream),
               "empty derivative batch");
    require(evaluate_batch(view, nullptr, values.data, n) ==
                    cudaErrorInvalidValue &&
                evaluate_batch(view, coordinates.data, nullptr, n) ==
                    cudaErrorInvalidValue &&
                derivative_batch(view, coordinates.data, nullptr, values.data,
                                 n) == cudaErrorInvalidValue,
            "positive counts require input and output buffers");
    auto incomplete = view;
    incomplete.axes[1].knots = nullptr;
    require(evaluate_batch(incomplete, coordinates.data, values.data, n) ==
                cudaErrorInvalidValue,
            "missing axis storage");
    const auto max = std::numeric_limits<std::size_t>::max();
    require(evaluate_batch(view, coordinates.data, values.data, max) ==
                    cudaErrorInvalidValue &&
                derivative_batch(view, coordinates.data, orders.data,
                                 derivatives.data,
                                 max / (2 * sizeof(std::size_t)) + 1) ==
                    cudaErrorInvalidValue,
            "batch byte counts must fit size_t");

    check_cuda(
        cudaMemcpyAsync(coordinates.data, x.data(), x.size() * sizeof(float),
                        cudaMemcpyHostToDevice, stream),
        "write batch coordinates");
    check_cuda(
        cudaMemcpyAsync(orders.data, d.data(), d.size() * sizeof(std::size_t),
                        cudaMemcpyHostToDevice, stream),
        "write derivative orders");
    check_cuda(evaluate_batch(view, coordinates.data, values.data, n, stream),
               "submit value batch");
    check_cuda(derivative_batch(view, coordinates.data, orders.data,
                                derivatives.data, n, stream),
               "submit derivative batch");
    std::vector<double> v(n), dv(n);
    check_cuda(cudaMemcpyAsync(v.data(), values.data, n * sizeof(double),
                               cudaMemcpyDeviceToHost, stream),
               "read value batch");
    check_cuda(cudaMemcpyAsync(dv.data(), derivatives.data, n * sizeof(double),
                               cudaMemcpyDeviceToHost, stream),
               "read derivative batch");
    check_cuda(cudaStreamSynchronize(stream), "complete batches");
    for (std::size_t i = 0; i < n; ++i) {
        const double a = x[2 * i], b = x[2 * i + 1];
        const auto da = d[2 * i], db = d[2 * i + 1];
        const double expected = da > 1     ? 0.
                                : da && db ? 4.
                                : da       ? 2. + 4. * b
                                : db       ? 3. + 4. * a
                                           : bilinear(a, b);
        near(v[i], bilinear(a, b), 1e-6, "batch value");
        near(dv[i], expected, 1e-6, "batch mixed derivative");
    }
}

void check_quadratic_and_snapshot() {
    using Function = intp::InterpolationFunction<double, 1, 2>;
    using Owner = DeviceSpline<double, 1, 2>;
    static_assert(!std::is_copy_constructible<Owner>::value &&
                      !std::is_copy_assignable<Owner>::value,
                  "exclusive owner");
    const auto polynomial = [](double x) { return 3 * x * x - 2 * x + .5; };
    const std::vector<double> xs{-1., -.625, -.25, .375, .875, 1.};
    std::vector<double> values;
    for (const auto x : xs) { values.push_back(polynomial(x)); }
    Function field(intp::util::get_range(values), intp::util::get_range(xs));
    std::vector<Query<double, 1>> queries;
    for (auto k = field.spline().knots_begin(0);
         k != field.spline().knots_end(0); ++k) {
        for (auto x : {std::nextafter(*k, -2.), *k, std::nextafter(*k, 2.)}) {
            for (std::size_t d = 0; d <= 3; ++d) {
                queries.push_back({{x}, {d}});
            }
        }
    }
    queries.push_back({{1.25}, {3}});
    queries.push_back({{std::numeric_limits<double>::infinity()}, {3}, false});
    queries.push_back({{std::numeric_limits<double>::quiet_NaN()}, {3}, false});
    Batch<double, 1> batch(queries);
    auto verify = [&](const std::vector<Result<double>>& results,
                      double scale) {
        for (std::size_t i = 0; i < queries.size(); ++i) {
            const auto& r = results[i];
            const auto x = queries[i].coordinates[0];
            if (!(x >= xs.front() && x <= xs.back())) {
                require(r.checked_value == 19. && r.checked_derivative == 19.,
                        "A failed checked evaluation changed the output");
            }
            if (!std::isfinite(x)) {
                check_status(r, Status::nonfinite_coordinate);
                continue;
            }
            const auto d = queries[i].derivatives[0];
            const double val = scale * polynomial(x);
            const double deriv = scale * (d == 0   ? polynomial(x)
                                          : d == 1 ? 6 * x - 2
                                          : d == 2 ? 6.
                                                   : 0.);
            near(r.value, val, 2e-11, "nonuniform quadratic");
            near(r.derivative, deriv, 2e-11, "nonuniform quadratic derivative");
            if (x < xs.front() || x > xs.back()) {
                check_status(r, Status::out_of_range);
            } else {
                check_status(r, Status::success);
                near(r.checked_value, val, 2e-11, "checked quadratic");
                near(r.checked_derivative, deriv, 2e-11, "checked derivative");
            }
        }
    };
    Owner initial(field.spline());
    verify(batch.run(initial.view()), 1.);
    const auto borrowed = initial.view();
    Owner moved(std::move(initial));
    bool rejected = false;
    try {
        (void)initial.view();
    } catch (const std::logic_error&) { rejected = true; }
    require(rejected, "moved-out owner supplied a view");

    field.scale_coefficients(3.);
    verify(batch.run(borrowed), 1.);
    initial = std::move(moved);
    verify(batch.run(initial.view()), 1.);
    initial.upload(field.spline());
    const auto updated = initial.view();
    verify(batch.run(updated), 3.);
    field.generate_polynomial_form();
    field.release_control_points();
    rejected = false;
    try {
        initial.upload(field.spline());
    } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "accepted upload after releasing controls");
    verify(batch.run(updated), 3.);
}

void check_mixed_axes() {
    using Function = intp::InterpolationFunction<double, 2, 2, float>;
    const std::array<float, 6> ys{{0.f, .125f, .625f, 1.5f, 2.f, 3.f}};
    const std::array<double, 5> samples{{1., -.5, .25, 1.5, -.25}};
    const auto axis = [](float x) { return 1. + x + 2. * x * x; };
    const std::size_t ny = samples.size()
#ifndef INTP_PERIODIC_NO_DUMMY_POINT
                           + 1
#endif
        ;
    intp::Mesh<double, 2> values(5, ny);
    for (std::size_t i = 0; i < 5; ++i) {
        for (std::size_t j = 0; j < ny; ++j) {
            values(i, j) = axis(-1.f + .5f * i) * samples[j % samples.size()];
        }
    }
    Function field({{false, true}}, values, std::make_pair(-1.f, 1.f),
                   intp::util::get_range(ys));
    std::vector<Query<float, 2>> queries;
    for (auto y : ys) {
        for (const auto shift : {-6.f, 0.f, 3.f}) {
            queries.push_back({{.25f, y + shift}, {1, 1}});
        }
    }
    for (auto k = field.spline().knots_begin(1);
         k != field.spline().knots_end(1); ++k) {
        for (auto y :
             {std::nextafter(*k, -20.f), *k, std::nextafter(*k, 20.f)}) {
            queries.push_back({{1.f, y}, {0, 2}});
            queries.push_back({{-1.f, y}, {1, 3}});
        }
    }
    Batch<double, 2, float> batch(queries);
    DeviceSpline<double, 2, 2, float> owner(field.spline());
    const auto results = batch.run(owner.view());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        const auto& q = queries[i];
        const auto& r = results[i];
        const Function::DimArray<float> x{{q.coordinates[0], q.coordinates[1]}};
        const Function::DimArray<std::size_t> d{
            {q.derivatives[0], q.derivatives[1]}};
        check_status(r, Status::success);
        const auto expected = field(x);
        const auto derivative = field.derivative(x, d);
        near(r.value, expected, 3e-5, "mixed periodic axes");
        near(r.checked_value, expected, 3e-5, "checked mixed periodic axes");
        near(r.derivative, derivative, 2e-4, "mixed periodic derivative");
        near(r.checked_derivative, derivative, 2e-4,
             "checked mixed derivative");
        if (i < ys.size() * 3) {
            near(r.value, axis(.25f) * samples[(i / 3) % samples.size()], 3e-5,
                 "periodic input node after whole-period shift");
        }
    }
}

// Raw periodic splines use a different padding count from interpolation
// functions of even order. At degree zero the value jumps at each knot.
template <std::size_t O>
void check_raw_periodic() {
    using Spline = intp::BSpline<double, 1, O>;
    typename Spline::ControlPointContainer controls(4);
    std::vector<double> knots(4 + 2 * O + 1);
    for (std::size_t i = 0; i < knots.size(); ++i) {
        knots[i] = static_cast<double>(i) - static_cast<double>(O);
    }
    for (std::size_t i = 0; i < controls.size(); ++i) {
        controls(i) = (i % 2 ? -2. : 1.) + .25 * i;
    }
    const Spline spline({{true}}, std::move(controls),
                        intp::util::get_range(knots));
    std::vector<Query<double, 1>> queries;
    for (int k = -4; k <= 4; ++k) {
        for (double x : {std::nextafter(double(k), -20.), double(k),
                         std::nextafter(double(k), 20.)}) {
            queries.push_back({{x}, {O}});
        }
    }
    Batch<double, 1> batch(queries);
    DeviceSpline<double, 1, O> owner(spline);
    const auto results = batch.run(owner.view());
    for (std::size_t i = 0; i < results.size(); ++i) {
        const auto x = queries[i].coordinates[0];
        const typename Spline::template DimArray<double> point{{x}};
        const typename Spline::template DimArray<std::pair<double, std::size_t>>
            partial{{{x, O}}};
        check_status(results[i], Status::success);
        near(results[i].value, spline(point), 2e-12, "raw periodic value");
        near(results[i].derivative, spline.derivative_at(partial), 2e-12,
             "raw periodic derivative");
    }
}

void check_irregular_span_lookup() {
    using Spline = intp::BSpline<double, 1, 0>;
    const double limit = std::numeric_limits<double>::max();
    std::vector<double> knots{-4., -3.};
    for (int i = 0; i < 32; ++i) { knots.push_back(i / 2); }
    knots.push_back(500.);
    knots.push_back(1000.);
    for (bool wide : {false, true}) {
        if (wide) {
            knots[0] = -limit;
            knots[1] = -.9 * limit;
            knots[knots.size() - 2] = .9 * limit;
            knots.back() = limit;
        }
        Spline::ControlPointContainer controls(knots.size() - 1);
        for (std::size_t i = 0; i < controls.size(); ++i) { controls(i) = i; }
        Spline spline(std::move(controls), intp::util::get_range(knots));
        DeviceSpline<double, 1, 0> owner(spline);
        std::vector<Query<double, 1>> queries;
        for (const double knot : knots) {
            for (double x : {std::nextafter(knot, -limit), knot,
                             std::nextafter(knot, limit)}) {
                queries.push_back({{x}, {0}});
            }
        }
        const auto results = Batch<double, 1>(queries).run(owner.view());
        for (std::size_t i = 0; i < queries.size(); ++i) {
            const auto end = std::upper_bound(
                knots.begin() + 1, knots.end() - 1, queries[i].coordinates[0]);
            near(results[i].value, end - knots.begin() - 1, 0.,
                 "right-hand span on irregular and repeated knots");
        }
    }
}

void check_wide_linear_basis() {
    using Spline = intp::BSpline<double, 1, 1>;
    const double b = std::numeric_limits<double>::max();
    const std::array<double, 4> knots{{-b, -b, b, b}};
    Spline::ControlPointContainer controls(2);
    controls(0) = 0.;
    controls(1) = 2.;
    Spline spline(std::move(controls), intp::util::get_range(knots));
    DeviceSpline<double, 1, 1> owner(spline);
    Batch<double, 1> batch({{{-b}, {1}}, {{0.}, {1}}, {{b}, {1}}});
    const auto results = batch.run(owner.view());
    for (std::size_t i = 0; i < results.size(); ++i) {
        const auto& r = results[i];
        check_status(r, Status::success);
        near(r.value, i, 0., "compact wide linear span");
        near(r.derivative * b, 1., 1e-14, "compact wide linear span slope");
    }
}

void check_float_periodic_seam() {
    using S = intp::BSpline<float, 1, 0, float>;
    const float lower = -2.25f, upper = std::nextafter(1.75f, 2.f);
    // upper-lower rounds to four. Adding that period to lower rounds just
    // below upper, in the last cell, at a negative whole-period shift.
    std::vector<float> knots{lower, 0.f, upper};
    S::ControlPointContainer controls(2);
    controls(0) = 2.f;
    controls(1) = 5.f;
    S spline({{true}}, std::move(controls), intp::util::get_range(knots));
    std::vector<Query<float, 1>> queries;
    for (int shift : {-3, -1, 0, 1, 3}) {
        queries.push_back({{lower + shift * (upper - lower)}, {0}});
    }
    Batch<float, 1, float> batch(queries);
    DeviceSpline<float, 1, 0, float> owner(spline);
    const auto results = batch.run(owner.view());
    for (std::size_t i = 0; i < results.size(); ++i) {
        check_status(results[i], Status::success);
        // The +1 shift equals 1.75f, one representable float below upper:
        // this is an interior query in the final cell. The +3 shift reduces
        // from outside the range to the lower bound.
        const float expected = i < 2 || i == 3 ? 5.f : 2.f;
        near(results[i].value, expected, 0.,
             "negative whole-period float seam");
        near(spline(S::DimArray<double>{{queries[i].coordinates[0]}}), expected,
             0., "host whole-period float seam");
    }
}

void check_subnormal_span() {
    const float d = std::numeric_limits<float>::denorm_min();
    const std::array<float, 6> knots{{0, 0, 0, 2 * d, 2 * d, 2 * d}};
    using Spline = intp::BSpline<float, 1, 2, float>;
    Spline::ControlPointContainer controls(3);
    std::fill_n(controls.data(), controls.size(), 1.f);
    Spline spline(std::move(controls), intp::util::get_range(knots));
    DeviceSpline<float, 1, 2, float> owner(spline);
    const std::vector<Query<float, 1>> queries{{{d}, {0}}};
    Batch<float, 1, float> batch(queries);
    const auto result = batch.run(owner.view()).front();
    check_status(result, Status::success);
    near(result.value, 1., 0., "partition of unity on a subnormal span");
}

void check_high_order_compact() {
    constexpr std::size_t order = 66;
    using Spline = intp::BSpline<double, 1, order>;
    Spline::ControlPointContainer controls(4);
    std::fill_n(controls.data(), controls.size(), 1.);
    std::vector<double> knots(controls.size() + 2 * order + 1);
    for (std::size_t i = 0; i < knots.size(); ++i) {
        knots[i] = static_cast<double>(i) - order;
    }
    Spline spline({{true}}, std::move(controls), intp::util::get_range(knots));
    const std::vector<Query<double, 1>> queries{{{.25}, {1}}};
    Batch<double, 1> batch(queries);
    for (bool uniform : {false, true}) {
        if (uniform) { spline.set_uniform(0); }
        const DeviceSpline<double, 1, order> owner(spline);
        const auto result = batch.run(owner.view()).front();
        near(result.value, 1., 1e-13, "high-order partition of unity");
        near(result.derivative, 0., 1e-13, "high-order constant derivative");
    }
}

void check_distant_periodic_phase() {
    using Spline = intp::BSpline<double, 1, 0>;
    const std::array<double, 4> knots{{1., 2., 3., 4.}};
    Spline::ControlPointContainer controls(3);
    for (std::size_t i = 0; i < controls.size(); ++i) { controls(i) = i + 1.; }
    Spline spline({{true}}, std::move(controls), intp::util::get_range(knots));
    DeviceSpline<double, 1, 0> owner(spline);
    const double x = std::ldexp(1., 54);  // congruent to 1 modulo 3
    Batch<double, 1> batch({{{x}, {0}}, {{-x}, {0}}});
    const auto results = batch.run(owner.view());
    near(results[0].value, 1., 0., "positive distant periodic query");
    near(results[1].value, 2., 0., "negative distant periodic query");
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

void check_vector_4d() {
    using Spline = intp::BSpline<Pair, 4, 1, float>;
    const std::vector<float> knots{0.f, 0.f, 1.f, 1.f};
    const auto range = intp::util::get_range(knots);
    Spline::ControlPointContainer controls(2, 2, 2, 2);
    const auto analytic = [](double x, double y, double z, double w) -> Pair {
        return {1 + x + 2 * y + 3 * z + 4 * w + x * y * z * w,
                x - 2 * y + 3 * z - 4 * w};
    };
    for (std::size_t i = 0; i < controls.size(); ++i) {
        const auto j = controls.dimension().dimwise_indices(i);
        controls.data()[i] = analytic(j[0], j[1], j[2], j[3]);
    }
    const Spline spline(std::move(controls), range, range, range, range);
    const std::vector<Query<float, 4>> queries{
        {{.125f, .25f, .5f, .75f}, {1, 1, 1, 1}},
        {{1.f, 0.f, .25f, .5f}, {1, 1, 1, 1}},
    };
    Batch<Pair, 4, float> batch(queries);
    DeviceSpline<Pair, 4, 1, float> owner(spline);
    const auto results = batch.run(owner.view());
    for (std::size_t i = 0; i < queries.size(); ++i) {
        const auto* x = queries[i].coordinates;
        const auto value = analytic(x[0], x[1], x[2], x[3]);
        const auto& r = results[i];
        check_status(r, Status::success);
        near(r.value.x, value.x, 2e-6, "4D vector component x");
        near(r.value.y, value.y, 2e-6, "4D vector component y");
        near(r.derivative.x, 1., 2e-6, "4D vector partial x");
        near(r.derivative.y, 0., 2e-6, "4D vector partial y");
    }
}
#else
void check_cell_rejection() {
    using Spline = intp::BSpline<double, 2, 1>;
    Spline::ControlPointContainer controls(2, 2);
    for (std::size_t i = 0; i < controls.size(); ++i) {
        controls.data()[i] = i;
    }
    const std::array<double, 4> knots{{0., 0., 1., 1.}};
    const auto range = intp::util::get_range(knots);
    const Spline spline(std::move(controls), range, range);
    require(spline.control_points().size() > 0, "missing cell controls");
    bool rejected = false;
    try {
        DeviceSpline<double, 2, 1> owner(spline);
    } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "compact upload accepted cell-layout controls");
}
#endif

}  // namespace

int main() {
    try {
        int devices = 0;
        check_cuda(cudaGetDeviceCount(&devices), "enumerate CUDA devices");
        require(devices > 0, "GPU tests require an available CUDA device");
#ifdef INTP_CELL_LAYOUT
        check_cell_rejection();
#else
        check_batch_launchers();
        check_quadratic_and_snapshot();
        check_mixed_axes();
        check_raw_periodic<0>();
        check_raw_periodic<2>();
        check_float_periodic_seam();
        check_distant_periodic_phase();
        check_irregular_span_lookup();
        check_wide_linear_basis();
        check_subnormal_span();
        check_high_order_compact();
        check_vector_4d();
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
