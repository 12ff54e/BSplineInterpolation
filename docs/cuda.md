# CUDA interpolation

Enable `BSPLINE_ENABLE_CUDA` in CMake and link `BSplineInterpolationCUDA`
from a CUDA C++17 target. A packaged consumer can request
`find_package(BSplineInterpolation REQUIRED COMPONENTS CUDA)`. CPU-only
consumers use the original C++11 target. Select the device architecture at
configure time with `CMAKE_CUDA_ARCHITECTURES`.

## Build on the device

The following example solves several 2D cubic fields sharing the same grid.
The samples and query arrays are device-accessible. Each field contains an
entire row-major sample mesh. Each query contains two consecutive coordinates.
The example returns the values of the first field into device memory.

```cuda
#include <bsintp/cuda/Construction.cuh>
#include <bsintp/cuda/DeviceGeometry.cuh>
#include <bsintp/cuda/Polynomial.cuh>
#include <stdexcept>

void sample_fields(const double* samples, std::size_t fields,
                   const double* points, double* values, std::size_t queries,
                   cudaStream_t stream) {
    using namespace intp::cuda;
    using Axis = GeometryAxis<double>;
    DeviceGeometry<2, 3>::axes_type axes{{
        Axis::uniform(64, -1., 1.), Axis::uniform(96, 0., 2.)
    }};
    DeviceGeometry<2, 3> geometry(axes, stream);
    ConstructionWorkspace<double, 2, 3> workspace;
    workspace.solve(geometry.view(), samples, fields, stream);
    const auto first = workspace.view(0);

    DevicePolynomial<double, 2, 3> polynomial;
    polynomial.generate(first, stream);
    auto status = evaluate_batch(polynomial.view(), points, values, queries, stream);
    if (status == cudaSuccess) status = cudaStreamSynchronize(stream);
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}
```

For compact evaluation pass `first` directly to `evaluate_batch`. To avoid
rebuilding geometry and reallocating buffers in repeated calls, keep
`geometry`, `workspace`, and optionally `polynomial` outside the sampling
function. `workspace.view(i)` selects field `i`. Call
`construct_batch<O>(geometry.view(), samples, controls, fields, stream)`
to write compact row-major controls into caller-owned, disjoint device memory.

`GeometryAxis<U>::nonuniform(input_count, device_coordinates, periodic)`
accepts strictly increasing finite coordinates. For a periodic axis the
coordinate array always includes both endpoints. With
`INTP_PERIODIC_NO_DUMMY_POINT`, the sample count is the number of unique
points and the coordinate array contains one additional endpoint. With the
default convention, the sample array includes the repeated endpoint and its
last value is skipped. Set periodicity per axis.

Device geometry construction generates knots, assembles each axis matrix and
factors its bands and periodic corners on the GPU. Setup synchronizes the
selected stream so a failed build can preserve the previous geometry. The
factorization follows the CPU library's unpivoted LU algorithm. To reuse an
already factored CPU geometry, pass an `InterpolationFunctionTemplate` to the
`DeviceGeometry` constructor or its `upload` method. The host template exports
read-only factors through `visit_factors`. Both paths produce the same view
for solving. Solves operate on strided lines in the final row-major storage.

## Evaluation and storage

| Input available | GPU operation |
| --- | --- |
| Compact row-layout CPU `BSpline` | Construct `DeviceSpline<T,D,O,U>` with the spline. An `InterpolationFunction` supplies it through `.spline()`. |
| CPU spline with generated polynomial coefficients | Construct `DevicePolynomial<T,D,O,U>` from either CPU layout, including after `release_control_points()`. |
| Compact device controls and knots | Use a borrowed `SplineView<T,D,O,U>` with caller-supplied axis metadata or a solved workspace view. `DevicePolynomial::generate(view, stream)` converts it on the GPU. |
| Device polynomial coefficients and knots | Use `PolynomialView<T,D,O,U>`. Its per-axis strides are in coefficient elements. `DevicePolynomial::view()` supplies the metadata for an owned snapshot. |

When building a compact view from CPU spline data, copy
`spline.knot_spacing_inv(d)` to `axes[d].knot_spacing_inv`. This preserves
the cardinal basis on uniform spans even when knot spacings differ after
rounding. The default value of zero selects the stored-knot recurrence.

Both representations support `value(coords)` and `derivative(coords, orders)`
in caller kernels and `evaluate_batch` and `derivative_batch` on a stream.
Each query has one coordinate and one requested derivative order per axis.
For finite inputs, periodic axes wrap and nonperiodic axes extrapolate. The
checked device methods `value_at` and `derivative_at` report nonfinite
coordinates and nonperiodic out-of-range inputs before checking for a
derivative above the spline degree. On failure the output retains its
previous value. Both CPU endpoint conventions work with the same evaluator.

For several quantities at one coordinate, include
`<bsintp/cuda/PreparedQuery.cuh>` and call
`value_and_derivatives(compact_view, coords, orders, count, outputs)`.
The return value is the field value. Each of the `count` consecutive groups
of `D` orders selects one mixed derivative in `outputs`. The call reuses each
span and each requested axis derivative. The checked form
`value_and_derivatives_at(view, coords, orders, count, value_out, outputs)`
validates the coordinates before writing any result.

The default compact representation stores one value per control point.
Polynomial form stores `(O+1)^D` values per cell. GPU conversion uses a
per-axis basis matrix workspace plus a coefficient-sized intermediate buffer
in more than one dimension. Repeated generation reuses its allocation.
Custom field values must be trivially copyable and supply device-callable
weighted addition for evaluation, and subtraction and scalar division for
construction. Test coverage includes a vector field with float coordinates
and double-valued components.

## Streams and ownership

- Geometry, sample and output buffers must remain valid through their last
  queued use. A workspace view borrows both the workspace controls and the
  geometry knots. Before replacing either owner, order all consumers first.
  `workspace.wait_on(consumer_stream)` orders a new stream after the latest
  solve. A field view passed by value can be used in the caller's own kernel.
- `upload_async(cpu_spline, producer_stream)` from `AsyncUpload.cuh` copies
  compact host data into owned pinned staging before returning. The CPU
  spline can then be destroyed. Borrow from the pending transfer with
  `view_on(consumer_stream)` or call `finish()` for a ready `DeviceSpline`.
  Wait for outstanding consumers before releasing the device snapshot.
- `DevicePolynomial::upload_async(cpu_spline, stream)` borrows the CPU
  coefficients and knots until stream completion. Device generation borrows
  its source through completion and produces an independent snapshot. Use
  the same stream or an explicit CUDA event to order subsequent consumers.
- Batch launchers return `cudaError_t` on submission. Check the result of
  stream synchronization for an asynchronous execution error. Optional
  device assertions use a trap, independent of `NDEBUG`. Checked evaluation
  statuses are available in all builds.

## Hardware validation

Build the `bspline-cuda-tests` target and run
`ctest --test-dir build/cuda -L intp-cuda --output-on-failure`.
A self-hosted GitHub Actions runner labelled `gpu` can run the same tests
through the CUDA workflow. Manual dispatch runs the job. Set repository
variable `BSPLINE_GPU_CI=true` to run it on pushes to `main` or `cuda-port`.

For the correctness-checked speed tests, configure a Release build, build
`bspline-cuda-benchmark`, and run the executable without arguments. It emits
CSV with CPU and GPU medians, query ordering, batch and mesh size, and peak
device payload. `--check` runs only its numerical oracles and `--quick` runs a
shorter timed sweep. Run timings on an idle GPU. Compare the resident kernel
and the round trip including transfers separately.

The [performance report](cuda-performance.md) includes CPU and GPU results,
the tested revisions and the raw benchmark CSV files.
