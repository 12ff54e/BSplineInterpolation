#ifndef INTP_CUDA_GEOMETRY_VIEW_CUH
#define INTP_CUDA_GEOMETRY_VIEW_CUH

#include <bsintp/cuda/SplineView.cuh>

namespace intp {
namespace cuda {

// Combined L and U factors in main-column bands, followed by the upper-right
// and lower-left corner blocks of periodic systems. L has an implicit unit
// diagonal. Outside this pattern the matrix entry is zero.
template <typename U>
struct FactorView {
    const U* entries;
    std::size_t count, bandwidth;
    bool periodic;

    INTP_DETAIL_HOST_DEVICE std::size_t main_size() const {
        return count * (2 * bandwidth + 1);
    }
    INTP_DETAIL_HOST_DEVICE std::size_t corner_size() const {
        return periodic ? (count - bandwidth - 1) * bandwidth : 0;
    }
    INTP_DETAIL_HOST_DEVICE std::size_t offset(std::size_t row,
                                               std::size_t col) const {
        const auto w = bandwidth;
        if ((row > col ? row - col : col - row) <= w) {
            return col * (2 * w + 1) + (row + w - col);
        }
        if (periodic && col > row && col >= count - w) {
            return main_size() + row * w + col - (count - w);
        }
        if (periodic && row > col && row >= count - w) {
            return main_size() + corner_size() + col * w + row - (count - w);
        }
        return static_cast<std::size_t>(-1);
    }
    INTP_DETAIL_HOST_DEVICE U operator()(std::size_t row,
                                         std::size_t col) const {
        const auto i = offset(row, col);
        return i == static_cast<std::size_t>(-1) ? U{} : entries[i];
    }
};

template <typename U, std::size_t D>
struct GeometryView {
    AxisView<U> axes[D];
    FactorView<U> factors[D];
    std::size_t input_counts[D];
};

// Input counts follow the CPU value-mesh convention. For a periodic axis
// nonuniform coordinates always include both endpoints, even if the values
// omit the repeated sample.
template <typename U>
struct GeometryAxis {
    std::size_t input_count;
    U lower, upper;
    const U* coordinates;
    bool periodic, uniform_spacing;

    static GeometryAxis uniform(std::size_t count,
                                U lower,
                                U upper,
                                bool periodic = false) {
        return {count, lower, upper, nullptr, periodic, true};
    }
    static GeometryAxis nonuniform(std::size_t count,
                                   const U* coordinates,
                                   bool periodic = false) {
        return {count, U{}, U{}, coordinates, periodic, false};
    }
};

}  // namespace cuda
}  // namespace intp

#endif
