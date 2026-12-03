# AGENTS.md

## Repository status

BSplineInterpolation is a header-only C++11 library for B-spline interpolation
on N-dimensional Cartesian grids. Public headers live in `include/bsintp/`;
the main include is `<bsintp/Interpolation.hpp>`. Library types and functions
live in namespace `intp`. The standalone C++11 logger is `include/qzlog.hpp`,
in namespace `qzlog`; its usage and contracts are in `docs/qzlog.md`.

The optional CUDA C++17 backend builds and factors axis geometry, solves
batched fields into compact controls, generates and uploads polynomial
coefficients, and evaluates values and mixed derivatives. Enable it with
`BSPLINE_ENABLE_CUDA`. Preserve the CPU C++11 interface and the generic
value, coordinate, dimension, and order parameters. The public GPU entry
points and stream contracts are in [docs/cuda.md](docs/cuda.md).

## Build and test

Run these commands from the repository root. Use a compiler and standard
library with C++20 `<format>` support for the full test suite. The examples
use GCC 15; select another suitable compiler with `CMAKE_CXX_COMPILER`.

```bash
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++-15
cmake --build build/release -j 4
ctest --test-dir build/release --output-on-failure -L intp-regular

cmake -S . -B build/debug -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_COMPILER=g++-15
cmake --build build/debug -j 4
ctest --test-dir build/debug --output-on-failure -L intp-regular

# Run one test or a focused group.
ctest --test-dir build/release --output-on-failure -R '^intp-interpolation-test$'
ctest --test-dir build/release --output-on-failure -L intp-assertion

# Speed tests exist only in Release and RelWithDebInfo configurations.
ctest --test-dir build/release --output-on-failure -L intp-speed
```

The test directory defaults to Debug when no build type is given. It enables
AddressSanitizer in Debug and RelWithDebInfo if the compiler supports it.
The test directory defaults to C++20, while compatibility, assertion,
parallel, and allocator targets explicitly require C++11. Tests are standalone
executables with no external test framework; most use
`test/include/Assertion.hpp`.

The CPU suite has 51 regular tests and four speed tests. Focused labels
include `intp-cxx11`, `intp-assertion`, `intp-parallel`, `intp-allocator`,
`intp-logger`, and `intp-proxy`. Proxy checks cover both layouts and periodic
endpoint conventions, strict C++11, template-created proxies, mixed derivatives,
generic values and coordinates, and control-point release. Logger tests cover
C++11, multiple translation units, inline and separate compilation, three
compile-time logging thresholds, and the library adapter's switch, include-order,
assertion, and sink contracts.
The assertion tests cover six settings with `NDEBUG` both defined and absent.
Allocator tests cover both layouts, serial and parallel execution, and both
allocator propagation policies. Check `test/CMakeLists.txt` when adding or
changing coverage. Allow several minutes for the row polynomial/proxy test
in Debug with sanitizers.

The interpolation edge tests cover nonperiodic, nonuniform degree-zero
construction. Interior boundaries lie halfway between consecutive samples.
See [the state-transition inventory](docs/state-transitions.md) for the
contracts exercised by the lifecycle regressions.

Top-level CMake exposes the `BSplineInterpolation` INTERFACE target and installs
headers under `include/bsintp/` plus a CMake package. Adding this repository
with `add_subdirectory` does not add its tests. A standalone configure does;
the current test-directory condition does not check `BUILD_TESTING`.

## Architecture

| Header | Role |
|---|---|
| `Assert.hpp` | Assertion switch implications and `INTP_ASSERT`. |
| `Log.hpp` | `intp::logger()` and `INTP_LOG_*` adapters for the standalone `qzlog.hpp`. |
| `util.hpp` | C++11 polyfills, index sequences, type traits, CRTP, powers and factorials, and `default_init_allocator`. Includes `Assert.hpp`. |
| `aligned-allocator.hpp` | `AlignedAllocator<T, Alignment>` for aligned host allocations. |
| `Allocator.hpp` | `BufferAllocator<T>` hook; defaults to `AlignedAllocator<T, Alignment::AVX>`. |
| `Mesh.hpp` | `MeshDimension<D>` for row-major indexing and `Mesh<T, D, Alloc>` for vector-backed grids with strided `skip_iterator`s. |
| `BandMatrix.hpp` | Compact band matrices and extended band matrices with periodic corner bands. |
| `BandLU.hpp` | CRTP-based LU factorization and forward/back substitution for both matrix types. |
| `DedicatedThreadPool.hpp` | Host worker pool with local queues, a shared queue, and work stealing. |
| `Parallel.hpp` | Synchronous `parallel_for` wrapper or consumer-supplied hook. |
| `BSpline.hpp` | Control-point storage, knot lookup, basis evaluation, derivatives, optional cell layout, and polynomial coefficients. |
| `detail/Basis.hpp` | Shared CPU and CUDA basis and derivative recurrence. |
| `cuda/SplineView.cuh` and `cuda/Batch.cuh` | Borrowed compact-control view for caller kernels and stream-based launch helpers for batches. |
| `cuda/DeviceSpline.cuh`, `cuda/AsyncUpload.cuh` | Compact snapshots and event-ordered uploads. |
| `cuda/DeviceGeometry.cuh`, `cuda/GeometryView.cuh` | CPU factor import and device knot generation, assembly and factorization. |
| `cuda/Construction.cuh` | Field batches and reusable compact control buffers. |
| `cuda/Polynomial.cuh` | Polynomial upload from either CPU layout, device coefficient generation and evaluation. |
| `InterpolationTemplate.hpp` | Reusable geometry and factored systems; solves new value meshes for control points. |
| `Interpolation.hpp` | User-facing interpolation functions and 1D convenience wrappers. |

`BSpline<T, D, O, U>`, `InterpolationFunction<T, D, O, U>`, and
`InterpolationFunctionTemplate<T, D, O, U>` use `T` for values, `D` for dimension,
`O` for spline order, and `U` for coordinates. The 1D convenience templates
take `<O, T, U>`. `InterpolationFunction1D` defaults to order 3;
`InterpolationFunctionTemplate1D` requires an explicit order.

Construction builds knots and a band or extended-band system for each
dimension, factors each system, then solves independent lines of the value
mesh. Dimension sweeps alternate buffers and rearrange axes. The template
can reuse the geometry and factors for new value meshes.

Evaluation locates a knot interval with a hint and binary-search fallback,
computes basis values for each dimension, and combines local controls.
Uniform spans use polynomial basis formulas; other spans use Cox-de Boor
recursion. Periodic coordinates wrap per dimension. Derivatives combine
differentiated basis weights with controls unless polynomial form is present.

`INTP_CELL_LAYOUT` stores overlapping blocks of `(O + 1)^D` controls for
contiguous reads. `PrecalculatedEvaluator`, `eval_proxy()`, and
`derivative_eval_proxy()` are available in both layouts. Row proxies cache
`D * (O + 1)` wrapped, stride-weighted control offsets and combine them through
nested loops in last-axis-fast order. Order-zero row proxies store one flat
offset. Both layouts cache tensor-product weights in the coordinate type.
Template-created row proxies use the normalized control-grid dimensions;
do not infer these dimensions from periodic knot counts. Proxies require
matching knots, periodicity, and control-grid dimensions. They check shape and
control availability before returning even an above-order zero derivative;
matching knots and periodicity remain caller preconditions.

`generate_polynomial_form()` stores per-cell coefficients for values and
derivatives in either layout. `release_control_points()` can then free the
control allocation; values, derivatives, and scaling still work. Releasing
nonempty controls without polynomial form throws `std::logic_error`.
Loading new controls or knots clears the coefficients. After releasing
controls, load new controls before changing knots. Scaling updates both
stored representations.

## Configuration and contracts

Set configuration macros before the first library include and use the same
settings and hook definitions in every translation unit. All switches test
presence: a definition of `0` still enables the feature. The library leaves
them undefined unless supplied by the consumer or implied by another switch.

| Macro | Effect |
|---|---|
| `INTP_TRACE` | Verbose logging; implies `INTP_DEBUG`. |
| `INTP_DEBUG` | Debug logging; implies `INTP_ENABLE_ASSERT`. |
| `INTP_ENABLE_ASSERT` | Optional checks through `INTP_ASSERT`. Independent of `NDEBUG`. |
| `INTP_ENABLE_ASSERTION` | Deprecated 2.x alias for `INTP_ENABLE_ASSERT`. |
| `INTP_MULTITHREAD` | Parallel control-point solving, cell-layout construction, and polynomial coefficient generation. |
| `INTP_CUSTOM_PARALLEL_BACKEND` | Consumer supplies `intp::parallel_for`; requires `INTP_MULTITHREAD` to enable parallel spline work. |
| `INTP_CUSTOM_ALLOCATOR` | Consumer supplies `intp::BufferAllocator<T>` for selected spline buffers. |
| `INTP_PERIODIC_NO_DUMMY_POINT` | Periodic input omits the repeated endpoint. |
| `INTP_CELL_LAYOUT` | Stores redundant cell controls for contiguous evaluation. |

The test CMake file defines `INTP_PERIODIC_NO_DUMMY_POINT` for all targets,
`INTP_DEBUG` for Debug/RelWithDebInfo, and `INTP_MULTITHREAD` for Release.
It enables `INTP_CELL_LAYOUT` on the main regular and speed targets and on
explicit cell variants, leaving row variants without it. Some test sources
reset inherited macros to isolate the setting under test.

`INTP_ASSERT(condition, message)` belongs to `Assert.hpp`; do not redefine it.
When enabled, it evaluates the condition once and evaluates the message only
on failure, then throws `std::runtime_error`. When disabled, it discards both
arguments without compiling or evaluating them. Both forms are single
statements and require a semicolon. Neither argument may perform work needed
by the algorithm. Keep required validation and documented exceptions explicit:
`InterpolationFunction::at()` and `derivative_at()` check nonperiodic bounds
even when optional assertions are disabled.

The custom parallel hook has signature
`template <typename Func> void parallel_for(std::size_t count, std::size_t grain, const Func& body)`.
Define it before including spline headers. It calls `body(begin, end)` on
disjoint, nonempty ranges covering `[0, count)` exactly once on success, and
finishes all accepted work before returning or throwing. `grain` must be
positive. The default wrapper uses `DedicatedThreadPool<void>::get_instance(8)`
and runs the first chunk on the caller. A nested `parallel_for` on a worker
of that pool runs inline. A custom backend must handle nested work without
blocking progress.

Define the custom allocator alias before including spline headers. It supplies
both solve buffers, cell controls, and polynomial coefficients, but not input
meshes, knots, matrices, or scheduler tasks. Preserve the default 32-byte
alignment or any greater alignment needed by the value type. A buffer can
outlive construction, so its allocator must retain a valid resource and free
it correctly across threads and allocator propagation policies. The
`util::default_init_allocator` adaptor remains in use.

## Logging

Use `INTP_LOG_TRACE`, `INTP_LOG_DEBUG`, `INTP_LOG_INFO`, `INTP_LOG_WARN`, and
`INTP_LOG_ERROR` for library diagnostics. Pass comma-separated streamable
arguments; use the `_LAZY` forms for whole dumps. The wrapper applies the
existing trace/debug switches and selects `intp::logger()`. Keep formatting,
filtering, and sink dispatch in `qzlog.hpp`.

The default sink writes to stderr. Runtime filtering must not affect
assertions or compile-time counters. Configure sinks while writers are stopped
and preserve their contexts through all calls, including shutdown. Join pool
workers before reading their statistics. Test result reports and benchmark
tables can remain ordinary output. See `docs/qzlog.md` for the standalone
API, separate compilation mode, failure handling, and recursion rules.

## Commits

- Commit work progressively: make a local commit after each completed,
  coherent step, before starting the next independent step.
- Run the checks relevant to each step before committing. Keep each commit
  focused on one logical change, including its tests and documentation.
- Stage files explicitly. Exclude unrelated edits and any files the user
  asks to leave uncommitted.
- Write commit messages that explain the change and its purpose. Get explicit
  user approval before pushing or making other remote Git writes.

## Code conventions

- Preserve C++11 support in public CPU headers. Guard newer features with
  `__cplusplus`, `CPP14_CONSTEXPR_`, or `CPP17_CONSTEXPR_` as appropriate.
- Use the existing `std::array<std::nullptr_t, N>` pack-expansion pattern
  where C++11 needs an alternative to fold expressions.
- Follow the surrounding SFINAE conventions using `std::enable_if`.
- Follow `.clang-format`: Chromium style, four-space indentation, 80 columns.
- Use the existing `Assertion`, `rel_err()`, and spline reference helpers in
  tests where appropriate. Validate changes to shared code in both layouts
  and the relevant C++11 targets.
- Preserve documented numerical behavior, checked API exceptions, allocator
  ownership, and the synchronous parallel-hook contract.
- Keep interfaces compatible within a major version under Semantic Versioning.
