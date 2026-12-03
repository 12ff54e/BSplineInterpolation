[![CMake](https://github.com/12ff54e/BSplineInterpolation/actions/workflows/cmake.yml/badge.svg?branch=main)](https://github.com/12ff54e/BSplineInterpolation/actions/workflows/cmake.yml)

# BSpline Interpolation Lib

This library use B-spline to interpolate given data of any dimension on a Cartesian mesh grid.

## Prerequisites

The CPU library requires C++11. The optional CUDA backend requires
a CUDA C++17 compiler. CMake is used for packaging and running tests.

## How to use

Include `<bsintp/Interpolation.hpp>` to use the header-only CPU library in
namespace `intp`. Examples are in `test/src/interpolation-test.cpp` and
`test/src/interpolation-template-test.cpp`.

### Packaging using CMake

This library can be installed using CMake by executing the following commands:
```bash
git clone https://github.com/12ff54e/BSplineInterpolation.git
cd BSplineInterpolation

cmake -B build -DCMAKE_INSTALL_PREFIX=/folder/you/want/to/install/in
cmake --install build
```
If you do not add `CMAKE_INSTALL_PREFIX` in configuration, you may need sudo to perform the installation. Then in the CMakeLists.txt file you can do:
```cmake
find_package(BSplineInterpolation) # can also specify version here

add_executable(main main.cpp)
target_link_libraries(main BSplineInterpolation)
```
and in the source file:
```cpp
#include <bsintp/Interpolation.hpp>

using namespace intp;

// template arguments are type of interpolated value, dimension,
//  interpolation order and type of coordinate, respectively
InterpolationFunction<double, 2, 3, double> func(
    // mesh storing z values, an object of type intp::Mesh<double, 2>
    z_mesh,
    // x range
    std::make_pair(x_min, x_max),
    // y range
    std::make_pair(y_min, y_max));
```
Note: this project follows [Semantic Version 2.0.0](https://semver.org/) so the interface will be compatible within one major version.

### Construct and evaluate splines on CUDA

The optional CUDA backend can construct splines directly from samples on the
GPU, reuse geometry for multiple fields, and generate polynomial coefficients.
It can also upload an existing CPU spline. The [CUDA guide](docs/cuda.md)
covers construction, both evaluation representations and stream lifetimes.
The [performance report](docs/cuda-performance.md) compares CPU and GPU
construction, resident queries and host-to-host round trips.

Upload a row-layout spline once and pass its view by value to kernels. Each
thread can evaluate values or mixed derivatives at its own coordinates.
This example uses a two-dimensional cubic spline and interleaved `(x, y)`
coordinates in device memory.

```cuda
#include <bsintp/Interpolation.hpp>
#include <bsintp/cuda/DeviceSpline.cuh>

using DeviceField = intp::cuda::DeviceSpline<double, 2, 3>;

__global__ void sample(DeviceField::view_type field, const double* xy,
                       double* result, std::size_t count) {
    const auto i = static_cast<std::size_t>(blockIdx.x) * blockDim.x
                   + threadIdx.x;
    if (i < count) result[i] = field.value(xy + 2 * i);
}

// In host code, f is an existing InterpolationFunction<double, 2, 3>.
// DeviceField gpu(f.spline());
// For a nonempty batch that fits one grid:
// sample<<<1 + (count - 1) / 128, 128>>>(gpu.view(), xy, result, count);
```

`DeviceSpline` owns a synchronous snapshot. CPU changes become visible after
an explicit `upload(f.spline())`. Finish work using a borrowed view before
replacing or destroying its storage. Compact controls must still be present
at upload time. To upload a CPU polynomial, including after control release or from cell
layout, use `DevicePolynomial`.

For caller-owned buffers, construct a `SplineView<T, D, O, U>` directly.
Supply a device pointer to the controls and one `AxisView<U>` per axis, with
the full knot vector, knot count, compact control count, stride in elements,
actual lower and upper bounds, and periodicity. These pointers must remain
valid through kernel completion.

For a batch of finite query points, include `<bsintp/cuda/Batch.cuh>` and call
`intp::cuda::evaluate_batch(gpu.view(), xy, result, count, stream)` from
host code. For mixed derivatives, use
`intp::cuda::derivative_batch(gpu.view(), xy, orders, result, count, stream)`.
Coordinates and derivative orders have one contiguous group of `D` entries
per query. Both helpers enqueue work on the supplied stream and return a
CUDA launch status. Check for asynchronous errors when waiting for the
stream, and keep the buffers and snapshot alive until then.

`view.derivative(coords, orders)` accepts one derivative order per axis.
For finite coordinates the unchecked methods wrap periodic axes and
extrapolate on nonperiodic axes. Use `value_at(coords, output)` or
`derivative_at(coords, orders, output)` to check finiteness and nonperiodic
bounds. Both return `intp::cuda::EvaluationStatus` and preserve the output on
failure. Value types used for upload must be trivially copyable and support
the required arithmetic in device code.

Configure with CMake 3.18 or newer and select the architecture of your GPU.
The following commands use compute capability 6.1.

```sh
cmake -S . -B build/cuda -DBSPLINE_ENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=61
cmake --build build/cuda
ctest --test-dir build/cuda -L intp-cuda --output-on-failure
```

An installed-package consumer can enable the CUDA language, request
`find_package(BSplineInterpolation REQUIRED COMPONENTS CUDA)`, and link its
`.cu` target to `BSplineInterpolationCUDA`. The `bspline-cuda-tests` build target and `intp-cuda` CTest label cover the device backend.

### Reusable evaluation proxies

`eval_proxy()` and `derivative_eval_proxy()` cache the work for a fixed query.
Both methods are available with or without `INTP_CELL_LAYOUT`. For a 2D
interpolation function:

```cpp
auto value_proxy = func.eval_proxy({x, y});
auto dx_proxy = func.derivative_eval_proxy({x, y}, {1, 0});
auto value = value_proxy(func);
auto dx = dx_proxy(func);
```

`InterpolationFunctionTemplate` provides the same methods before values are
supplied. Its value proxy also accepts separate coordinates, as in
`geometry.eval_proxy(x, y)`. A proxy can evaluate new fields or scaled controls
on the same grid without recomputing its weights.

Reuse requires matching knots, periodicity, and control-grid dimensions.
Proxies check the control-grid dimensions and throw `std::invalid_argument`
for a shape mismatch or released controls. The caller must ensure matching
knots and periodicity. Proxies still use controls when polynomial coefficients
are present, and cannot evaluate after `release_control_points()`.

The default row layout caches per-axis control offsets, including strides and
periodic wrapping. Cell layout reads a contiguous control block. Both cache
the tensor-product weights; order-zero row proxies need only one control offset.

### Optional polynomial coefficients

`BSpline` and `InterpolationFunction` evaluate from control points by default.
Call `generate_polynomial_form()` after construction to compute and store
polynomial coefficients for each cell:

```cpp
func.generate_polynomial_form();
```

Values and derivatives then use these coefficients. This can speed up evaluation
at the cost of setup time and memory. It supports both control-point layouts,
including `INTP_CELL_LAYOUT`. `spline.has_polynomial()` reports whether a
`BSpline` stores polynomial coefficients; for an interpolation function, use
`func.spline().has_polynomial()`.

Loading new knots or control points clears the polynomial coefficients. Call
`generate_polynomial_form()` again to rebuild them. Scaling control points also
scales any stored polynomial coefficients.

After generating the polynomial form, release control-point storage if only
polynomial evaluation is needed:

```cpp
func.generate_polynomial_form();
func.release_control_points();  // Also available directly on BSpline.
```

This frees the control-point allocation, rather than only setting its size to
zero. Values, derivatives and scaling still work. Repeating either call keeps
the polynomial coefficients. Releasing nonempty controls without polynomial
coefficients throws `std::logic_error`; releasing an empty spline does nothing.
Control-point evaluation proxies cannot evaluate a spline after release. To
change its knots, first load new control points with `load_ctrlPts()`; a rejected
knot change leaves the spline intact.

### Modify Library's Behavior

You can control the bahavior of this library by defining the following macros:

- `INTP_TRACE`, `INTP_DEBUG`: Defines levels of logging, with decreasing verbosity.
- `INTP_MULTITHREAD`: Parallel control-point solving, cell-layout construction,
  and polynomial coefficient generation.
- `INTP_CUSTOM_PARALLEL_BACKEND`: The consumer supplies `intp::parallel_for`
  instead of the default worker-pool wrapper.
- `INTP_CUSTOM_ALLOCATOR`: The consumer supplies `intp::BufferAllocator<T>`
  for control-point and polynomial coefficient buffers.
- `INTP_ENABLE_ASSERT`: Enable the optional checks described below.
  The deprecated spelling `INTP_ENABLE_ASSERTION` also enables these checks in 2.x.
- `INTP_PERIODIC_NO_DUMMY_POINT`: Whether to accept dummy point when interpolating periodic data. If this macro is defined, number of data point is one less than the specified dimension, since the last point is implicitly set as the same of the first one.
- `INTP_CELL_LAYOUT`: Store weights in cell layout redundantly to speed up evaluation.

By default all of the above macros is not defined.

### Logging

Library diagnostics use the standalone C++11 [qzlog logger](docs/qzlog.md).
`bsintp/Log.hpp` supplies the library's logger and comma-separated logging
macros:

```cpp
#define INTP_DEBUG
#include <bsintp/Interpolation.hpp>

// Inside a function:
INTP_LOG_DEBUG("Created ", count, " coefficients");
intp::logger().set_level(qzlog::Level::WARN);
```

`INTP_LOG_TRACE` and `INTP_LOG_DEBUG` compile out unless `INTP_TRACE` and
`INTP_DEBUG`, respectively, are defined. `INTP_LOG_INFO`, `INTP_LOG_WARN`, and
`INTP_LOG_ERROR` are also available. The standalone `QZLOG_COMPILED_LEVEL`
threshold can remove further calls. Excluded macros discard their arguments;
runtime filtering skips argument evaluation and formatting. Arguments
concatenate without adding spaces. Each macro also has a `_LAZY` form for a
callback taking `std::ostream&`, which can format a whole dump as one record.

The initial runtime threshold is `TRACE` with `INTP_TRACE`, `DEBUG` with
`INTP_DEBUG`, and `INFO` otherwise. Set it to `OFF` to silence diagnostics.
Logging goes to stderr by default. It uses local formatting state and does
not change stdout precision. Test result reports and benchmark tables remain
ordinary program output.

Configure a sink with `intp::logger().set_sink(callback, context)` before
concurrent logging starts. The callback has signature
`bool(const qzlog::Record&, void*)` and reports whether it accepted a record.
Its context must outlive every call, including pool-shutdown diagnostics;
restore the default with `set_sink(nullptr)` before destroying a shorter-lived
context. Calls may log concurrently, and the runtime threshold may change
concurrently. Formatting or sink failures do not escape the logging macros.

The library logger is separate from `qzlog::default_logger()`. Runtime
filtering does not change assertions or compile-time instrumentation such as
thread-pool counters. `INTP_TRACE` still implies `INTP_DEBUG`, and `INTP_DEBUG`
still implies `INTP_ENABLE_ASSERT`.

### Assertions

Define `INTP_ENABLE_ASSERT` before the first library include to enable
`INTP_ASSERT(condition, message)` checks:

```cpp
#define INTP_ENABLE_ASSERT
#include <bsintp/Interpolation.hpp>
```

`bsintp/Assert.hpp` defines the assertion macros and can also be included on
its own. Use the same configuration in every translation unit. The switch
tests presence: defining `INTP_ENABLE_ASSERT=0` still enables checks. Leave
it undefined to disable checks. `INTP_DEBUG` enables assertions, and
`INTP_TRACE` enables `INTP_DEBUG`; these rules apply to direct header includes
as well as `Interpolation.hpp`. `NDEBUG` has no effect on library assertions.

When enabled, `INTP_ASSERT(condition, message)` evaluates the condition once.
If it is false, it evaluates the message and throws `std::runtime_error` with
that message. The message must be accepted by a `std::runtime_error`
constructor, such as a string literal or `std::string`. When disabled, the
macro discards both arguments; neither expression is evaluated or compiled.
Both forms act as a single statement and require a trailing semicolon.

Use `INTP_ASSERT` for optional precondition and internal consistency checks.
Neither argument may perform work needed by the algorithm. Keep required
input validation and documented exceptions explicit: `at()` and
`derivative_at()` still reject out-of-range nonperiodic coordinates when
assertions are disabled. Disabling checks does not make invalid inputs valid.
Do not redefine `INTP_ASSERT`; its failure behavior belongs to the library.

### Custom parallel backend

Define both `INTP_MULTITHREAD` and `INTP_CUSTOM_PARALLEL_BACKEND`, then define
this hook in namespace `intp` before including the spline headers:

```cpp
template <typename Func>
void parallel_for(std::size_t count, std::size_t grain, const Func& body);
```

For example, an adapter header can provide the definition:

```cpp
#define INTP_MULTITHREAD
#define INTP_CUSTOM_PARALLEL_BACKEND
#include "my_parallel_backend.hpp"
#include <bsintp/Interpolation.hpp>
```

Use the same configuration and hook definition in every translation unit.
An adapter may include `bsintp/DedicatedThreadPool.hpp` before defining the
hook. The pool class remains available; including it does not create workers.

The hook calls `body(begin, end)` on disjoint, nonempty subranges of
`[0, count)`. A successful call covers every index exactly once. An empty
range invokes no callbacks. `grain` must be positive; it is a hint for the
number of indices per chunk. A backend may choose other chunk sizes or run
the whole range inline. The body must support concurrent calls.

The hook is synchronous: all accepted work must finish before it returns or
throws, including after submission or callback failure. This keeps borrowed
buffers and the body alive until the last callback finishes. For nested work
on a shared pool, waiting threads must let the scheduler make progress, for
example by executing queued tasks. Waiting for the whole pool to become idle
can include the waiting parent itself and deadlock.

The spline supplies its existing grain hints: square-root block counts for
control-point solving and cell-layout construction, and at most 256 chunks
with roughly 4096 or more coefficients per chunk for polynomial construction.
Custom backends control the actual partitioning and execution.

Without `INTP_CUSTOM_PARALLEL_BACKEND`, `parallel_for` uses those hints,
`DedicatedThreadPool<void>::get_instance(8)`, and blocking `future.get()`
waits. It computes the first chunk on the caller and submits the rest. A
worker already in that pool runs a nested `parallel_for` inline. Shutdown
drains accepted tasks before joining the workers.
Defining only `INTP_CUSTOM_PARALLEL_BACKEND` does not enable parallel execution.

### Custom buffer allocator

Define `INTP_CUSTOM_ALLOCATOR` and the allocator alias before including the
spline headers, using the same definition in every translation unit:

```cpp
#define INTP_CUSTOM_ALLOCATOR
#include "my_allocator.hpp"
namespace intp {
template <typename T>
using BufferAllocator = MyAllocator<T>;
}
#include <bsintp/Interpolation.hpp>
```

Without this macro, `BufferAllocator<T>` is
`AlignedAllocator<T, Alignment::AVX>`, preserving the default container types.
The hook does not depend on `INTP_MULTITHREAD` or change the template parameters
of `BSpline`, `InterpolationFunction`, or `InterpolationFunctionTemplate`.

The allocator supplies the two control-point solve buffers, cell-layout
storage, and polynomial coefficient storage. It does not replace allocators
for input meshes, knots, solver matrices, or scheduler tasks. Small fixed-size
scratch arrays remain on the stack. The existing initialization behavior and
`util::default_init_allocator` adaptor remain unchanged.

Supply a default-constructible standard allocator with copy, rebind, equality,
and propagation behavior appropriate to its ownership. Preserve the default
32-byte alignment (or a greater alignment required by the value type).
Allocation may occur concurrently in separate spline constructions.
Deallocation must not throw and must use the resource captured by the
allocator, even on another thread or after the current resource changes.

These are not all temporary allocations: the solve result becomes the retained
control points in row layout; cell controls and polynomial coefficients also
outlive construction. A stateful allocator must keep its resource valid until
the last owning container releases it. A constructor-local arena cannot be
reset while any of these buffers remain live. Both solve buffers use the hook
because either one can become the result, depending on dimension.

### Matlab Interface

Check matlab/Example.m for instructions. Please notice that matlab/bspline.mexw64 is compiled for windows platform, you may need to compile your own MEX file from bspline.cpp (basically a wrapper) on other platforms.

## Note

- The Interpolation Template feature is not efficient in dimension 2 or higher.

## Known Issues

- Periodic interpolation of high orders (>=6, maybe) are extremely slow.

## Future Plan

- [ ] Interpolation with boundary derivative specified.
