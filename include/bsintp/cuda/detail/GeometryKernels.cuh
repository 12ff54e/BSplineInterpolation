#ifndef INTP_CUDA_GEOMETRY_KERNELS_CUH
#define INTP_CUDA_GEOMETRY_KERNELS_CUH

#include <cuda_runtime.h>
#include <bsintp/cuda/GeometryView.cuh>
#include <bsintp/detail/Knots.hpp>

namespace intp {
namespace cuda {
namespace detail {

template <typename U>
__device__ U geometry_sample(const GeometryAxis<U>& input,
                             std::size_t i,
                             std::size_t coordinates) {
    if (!input.uniform_spacing) { return input.coordinates[i]; }
    const U dx = (input.upper - input.lower) / static_cast<U>(coordinates - 1);
    return intp::detail::uniform_sample(input.lower, input.upper, dx, i,
                                        coordinates);
}

template <std::size_t O, typename U>
__device__ U geometry_knot(const GeometryAxis<U>& input,
                           std::size_t i,
                           std::size_t count) {
    const auto n = count + (input.periodic ? 1 : 0);
    if (input.uniform_spacing) {
        const U dx = (input.upper - input.lower) / static_cast<U>(n - 1);
        if (!input.periodic) {
            if (i <= O) { return input.lower; }
            if (i >= n) { return input.upper; }
            if constexpr (O == 0) {
                return intp::detail::constant_uniform_separator(
                    input.lower, input.upper, dx, i, n);
            }
        }
        const auto extra = input.periodic ? 2 * O + (1 - O % 2) : O + 1;
        return input.lower +
               (static_cast<U>(i) - U{.5} * static_cast<U>(extra)) * dx;
    }
    const auto* x = input.coordinates;
    if (input.periodic) {
        return intp::detail::periodic_nonuniform_knot<O>(x, i, count);
    }
    if (i <= O) { return x[0]; }
    if (i >= n) { return x[n - 1]; }
    if constexpr (O == 0) {
        return intp::detail::knot_midpoint(x[i - 1], x[i]);
    } else {
        U sum{};
        for (std::size_t j = i - O; j < i; ++j) { sum += x[j]; }
        return intp::detail::knot_average<O>(x + i - O, sum);
    }
}

template <std::size_t O, typename U>
__global__ void generate_geometry_knots(GeometryAxis<U> input,
                                        AxisView<U> axis,
                                        U* knots,
                                        int* status) {
    const auto n = axis.control_count + (axis.periodic ? 1 : 0);
    const auto stride = static_cast<std::size_t>(gridDim.x) * blockDim.x;
    for (std::size_t i =
             static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < axis.knot_count; i += stride) {
        if (i < n) {
            const auto x = geometry_sample(input, i, n);
            if (!std::isfinite(x) ||
                (i && !(x > geometry_sample(input, i - 1, n)))) {
                atomicCAS(status, 0, 1);
            }
        }
        const auto x = geometry_knot<O>(input, i, axis.control_count);
        if (!std::isfinite(x)) { atomicCAS(status, 0, 1); }
        knots[i] = x;
    }
}

template <std::size_t O, typename U>
__global__ void assemble_geometry_rows(GeometryAxis<U> input,
                                       AxisView<U> a,
                                       FactorView<U> f,
                                       U* entries,
                                       int* status) {
    const auto n = a.control_count;
    const auto knot_end = a.periodic ? n + O : n;
    const auto stride = static_cast<std::size_t>(gridDim.x) * blockDim.x;
    for (std::size_t i =
             static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
         i < n; i += stride) {
        if (i == 0 &&
            !intp::detail::valid_knot_ends<O>(a.knots, knot_end, a.periodic)) {
            atomicCAS(status, 0, 1);
        }
        for (auto j = i + 1; j < a.knot_count; j += n) {
            if (a.knots[j] < a.knots[j - 1]) { atomicCAS(status, 0, 1); }
        }
        if (!a.periodic && (i == 0 || i == n - 1)) {
            entries[f.offset(i, i)] = U{1};
            continue;
        }
        auto x = geometry_sample(input, i, n + (a.periodic ? 1 : 0));
        std::size_t span;
        if (a.periodic) {
            span = i + O;
        } else if (input.uniform_spacing) {
            span = i > O / 2 ? i + (O + 1) / 2 : O;
            if (span >= n) { span = n - 1; }
        } else {
            std::size_t lo = O + 1, hi = n;
            while (lo < hi) {
                const auto mid = lo + (hi - lo) / 2;
                if (x < a.knots[mid]) {
                    hi = mid;
                } else {
                    lo = mid + 1;
                }
            }
            span = lo - 1;
        }
        U weights[O + 1]{};
        intp::detail::basis_weights<O>(a.knots + span, x, O, weights);
        const bool internal = i > O / 2 && i < n - O / 2 - 1;
        const auto terms = a.periodic                          ? O | 1
                           : O == 1                            ? 1
                           : input.uniform_spacing && internal ? O | 1
                                                               : O + 1;
        const auto row = a.periodic ? (i + O / 2) % n : i;
        for (std::size_t j = 0; j < terms; ++j) {
            if (weights[j] == U{}) { continue; }
            const auto col = (span - O + j) % n;
            const auto offset = f.offset(row, col);
            if (offset == static_cast<std::size_t>(-1) ||
                !std::isfinite(weights[j])) {
                atomicCAS(status, 0, 2);
            } else {
                // One thread owns the row, including aliased periodic columns.
                entries[offset] += weights[j];
            }
        }
    }
}

// One block cooperates on a whole axis. At pivot k the lower-column and
// upper-row entries are each a local band and at most one disjoint corner
// range. Their Cartesian product contains all updates and fits in the packed
// main/corner storage. Work is O(n * bandwidth^2), including periodic axes.
template <typename U>
__global__ void factor_geometry_axis(FactorView<U> f, U* entries, int* status) {
    __shared__ bool valid;
    if (!threadIdx.x) { valid = *status == 0; }
    __syncthreads();
    if (!valid) { return; }

    const auto n = f.count, w = f.bandwidth;
    for (std::size_t k = 0; k < n; ++k) {
        const U pivot = entries[f.offset(k, k)];
        if (!std::isfinite(pivot) || pivot == U{}) {
            if (!threadIdx.x) { *status = 2; }
            return;
        }
        const auto close = w < n - 1 - k ? w : n - 1 - k;
        const auto tail =
            f.periodic && n - w > k + 1 + close ? n - w : k + 1 + close;
        const auto active = close + (f.periodic ? n - tail : 0);
        for (std::size_t j = threadIdx.x; j < active; j += blockDim.x) {
            const auto row = j < close ? k + 1 + j : tail + (j - close);
            entries[f.offset(row, k)] /= pivot;
        }
        __syncthreads();
        for (std::size_t t = threadIdx.x; t < active * active;
             t += blockDim.x) {
            const auto i = t / active, j = t % active;
            const auto row = i < close ? k + 1 + i : tail + (i - close);
            const auto col = j < close ? k + 1 + j : tail + (j - close);
            const auto pos = f.offset(row, col);
            const U updated = entries[pos] - entries[f.offset(row, k)] *
                                                 entries[f.offset(k, col)];
            entries[pos] = updated;
            if (!std::isfinite(updated)) { atomicCAS(status, 0, 2); }
        }
        __syncthreads();
    }
}

}  // namespace detail
}  // namespace cuda
}  // namespace intp
#endif
