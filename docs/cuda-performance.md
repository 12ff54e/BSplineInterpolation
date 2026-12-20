# CUDA performance on NVIDIA TITAN Xp

These measurements compare the CUDA and CPU implementations of the same double-precision 2D cubic field. They cover two uniform grids with one periodic axis, three batch sizes, value and mixed-derivative queries, and construction with reused geometry. Each timing is in milliseconds.

## Query evaluation

The table uses the first final run, a 129 × 97 grid and 262,144 queries. The resident GPU column times the kernel with inputs and output already on the device. The round trip starts with queries in host memory, uploads them, evaluates, downloads the results, and waits for completion. Both warm paths reuse the field and buffer allocations. The speedup compares the parallel CPU wall time with the GPU round trip.

| Form | Ordering | Quantity | CPU serial | CPU parallel | GPU resident | GPU round trip | Round-trip speedup |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Compact | Random | Value | 74.64 | 14.24 | 0.930 | 1.95 | 7.30× |
| Compact | Random | Mixed derivative | 78.23 | 14.72 | 2.78 | 4.14 | 3.56× |
| Compact | Cell-sorted | Value | 69.09 | 14.30 | 0.491 | 1.42 | 10.05× |
| Compact | Cell-sorted | Mixed derivative | 78.61 | 14.58 | 0.542 | 1.92 | 7.60× |
| Polynomial | Random | Value | 14.08 | 3.98 | 0.445 | 1.51 | 2.64× |
| Polynomial | Random | Mixed derivative | 23.06 | 6.49 | 0.492 | 2.06 | 3.15× |
| Polynomial | Cell-sorted | Value | 9.44 | 2.78 | 0.171 | 1.20 | 2.31× |
| Polynomial | Cell-sorted | Mixed derivative | 16.98 | 4.89 | 0.257 | 1.50 | 3.25× |

For random compact values, transferring the coordinates took 0.699 ms and downloading results took 0.453 ms. The complete warm path that also uploaded new samples and reconstructed the field took 2.33 ms on the GPU and 16.32 ms on the parallel CPU. The CSV reports each phase separately.

For 1,024 random compact values on the 33 × 29 grid, the warm query round trip took 0.043 ms versus 0.132 ms on the parallel CPU. The first call in each fresh process included geometry, allocation, construction, query evaluation and return to host. CPU first calls took 1.07–1.47 ms. GPU first calls took 249.74–277.83 ms, including CUDA initialization.

## Construction and conversion

The 129 × 97 grid uses the same factors for every field. The 16-field case alternates between two batches of different data. The CPU parallelizes those fields. GPU resident construction includes sample normalization and both axis solves. The round trip also copies samples in and controls out.

| Fields | CPU construction | GPU normalization | GPU axis solves | GPU construction | GPU round trip |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1.08 | 0.006 | 0.418 | 0.423 | 0.487 |
| 16 | 4.24 | 0.019 | 0.439 | 0.455 | 1.17 |

One-time geometry setup took 0.030 ms on the CPU and 0.709 ms directly on the GPU. Uploading already factored CPU geometry took 0.190 ms. Generating polynomial coefficients from compact controls took 0.545 ms with fresh GPU allocations, 0.340 ms with reused GPU buffers, and 1.46 ms on the CPU.

The large-grid value benchmark used 6.20 MiB of peak device payload with compact controls and 9.20 MiB with polynomial coefficients. Mixed-derivative orders raised those figures to 10.20 and 13.20 MiB. Payload counts include live field, query and workspace buffers. CUDA context memory, allocation rounding, events and host storage are excluded.

## Effect of tuning

After the baseline passed the correctness suite, three changes were tested individually. Separate value and derivative kernels let the compiler specialize value evaluation. CUDA substitution reuses each pivot and reads its known band directly. Span lookup on larger axes tries a position estimate, verifies the actual knot pair and falls back to binary search on a miss. The implementation retains the original precision flags.

The ranges below are the two process medians at each revision. The GPU managed its own clocks. Differences between runs are visible even with identical code.

| Workload on 129 × 97 | Baseline (ms) | Tuned (ms) |
| --- | ---: | ---: |
| Random compact values, 262,144 queries | 2.47–3.20 | 0.785–0.930 |
| Random compact mixed derivatives, 262,144 queries | 2.49–2.90 | 2.36–2.78 |
| Random polynomial values, 262,144 queries | 0.494–0.532 | 0.420–0.445 |
| Random polynomial mixed derivatives, 262,144 queries | 0.547–0.573 | 0.461–0.492 |
| Strided solves, 16 fields | 0.418–0.536 | 0.371–0.439 |

Random compact values showed the clearest improvement. Compact mixed-derivative timings overlapped across revisions.

## Reproduction and scope

- Hardware was one 12 GiB NVIDIA TITAN Xp (SM 6.1) with driver 580.178.04 and two 14-core Intel Xeon E5-2690 v4 processors. The CPU comparison used serial evaluation and the library's eight workers plus the calling thread.
- Both paths were compiled by NVCC 12.1.105 with GCC 12.5 as host compiler, CUDA C++17, Release optimization, native CPU instructions and standard floating-point semantics. The sweeps ran one at a time in fresh processes on the same GPU.
- Each warm result is the median of nine trials after warm-up. CPU and round-trip times use the host wall clock. Kernel and individual GPU transfer phases use CUDA events. Cold first use is a single observation per process. Random coordinates use seed 94187. Cell-sorted queries use the same points reordered before timing. Sorting costs are outside the measurements.
- The benchmark validates values and mixed derivatives against an analytic field, checks interpolation at the input nodes, and compares each changed field's controls with a CPU solution. It writes the CSV only after the checks pass. The speed measurements cover scalar FP64 on this GPU and these two grids. Correctness tests also cover nonuniform knots, other dimensions and orders, mixed precision and custom vectors.
- Before the final timing runs, all 23 hardware CUDA tests and all 49 CPU tests in both Release and Debug with AddressSanitizer passed. Compute Sanitizer reported zero errors and leaks across seven representative executables. Race and synchronization checks passed for geometry and construction. Installed CPU-only C++11 and CUDA C++17 consumer programs also ran successfully.
- The baseline runs used [`49631d5`](https://github.com/12ff54e/BSplineInterpolation/commit/49631d561fe0ceded5d9d54201566004a64b450b) and the tuned runs used [`9482197`](https://github.com/12ff54e/BSplineInterpolation/commit/94821977c955dc9f0d8c144b9ee9ab7c411a596d). Each CSV contains 472 phase measurements, including the intermediate 65,536-query cases. [Baseline run 1](performance/cuda-baseline.csv) · [Baseline run 2](performance/cuda-baseline-repeat.csv) · [Tuned run 1](performance/cuda-final.csv) · [Tuned run 2](performance/cuda-final-repeat.csv)

Use the following commands on a TITAN Xp with a compatible CUDA host compiler.

```sh
cmake -S . -B build/cuda-perf -DBSPLINE_ENABLE_CUDA=ON -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CUDA_ARCHITECTURES=61 -DCMAKE_CUDA_FLAGS_RELEASE="-O3 -DNDEBUG -Xcompiler=-march=native,-pthread"
cmake --build build/cuda-perf --target bspline-cuda-benchmark
build/cuda-perf/bspline-cuda-benchmark --check
build/cuda-perf/bspline-cuda-benchmark > results.csv
```
