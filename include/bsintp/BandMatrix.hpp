#ifndef INTP_BANDMATRIX
#define INTP_BANDMATRIX

#include <iostream>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "Mesh.hpp"

namespace intp {

/**
 * @brief Band square matrix A is stored in n by (1+p+q) matrix B, with A_{i,j}=
 * B_{j,i+q-j}, i.e. each diagonal is stored as a column in B, aligned by column
 * index in A.
 *
 * @tparam T value type of matrix element
 */
template <typename T, typename Alloc = std::allocator<T>>
class BandMatrix {
   public:
    using size_type = size_t;
    using val_type = T;
    using allocator_type = Alloc;
    using matrix_type = BandMatrix<val_type, allocator_type>;

    // Create a zero band matrix with given dimension, lower and upper
    // bandwidth.
    BandMatrix(size_type n, size_type p, size_type q)
        : n_(n), p_(p), q_(q), bands_{n_, 1 + p_ + q_} {}

    BandMatrix() : BandMatrix(0, 0, 0) {}

    BandMatrix(const BandMatrix&) = default;
    BandMatrix(BandMatrix&& other) noexcept(
        std::is_nothrow_move_constructible<decltype(bands_)>::value)
        : n_(other.n_),
          p_(other.p_),
          q_(other.q_),
          bands_(std::move(other.bands_)) {
        other.clear_shape();
    }

    BandMatrix& operator=(const BandMatrix& other) {
        if (this != &other) {
            clear_shape();
            bands_ = other.bands_;
            n_ = other.n_;
            p_ = other.p_;
            q_ = other.q_;
        }
        return *this;
    }
    BandMatrix& operator=(BandMatrix&& other) noexcept(
        std::is_nothrow_move_assignable<decltype(bands_)>::value) {
        if (this != &other) {
            const auto n = other.n_, p = other.p_, q = other.q_;
            clear_shape();
            other.clear_shape();
            bands_ = std::move(other.bands_);
            n_ = n;
            p_ = p;
            q_ = q;
        }
        return *this;
    }

    // properties

    // n columns of (p + q + 1) band entries, with the diagonal at offset q.
    const val_type* band_data() const noexcept { return bands_.data(); }

    size_type dim() const noexcept { return n_; }

    size_type lower_band_width() const noexcept { return p_; }

    size_type upper_band_width() const noexcept { return q_; }

    /**
     * @brief Return read/write reference to matrix element, indices are
     * zero-based.
     *
     * @param i row index
     * @param j column index
     * @return val_type&
     */
    val_type& operator()(size_type i, size_type j) {
        INTP_ASSERT(j + p_ >= i && i + q_ >= j,
                    "Given i and j not in main bands.");
        return bands_(j, i + q_ - j);
    }

    val_type operator()(size_type i, size_type j) const {
        INTP_ASSERT(j + p_ >= i && i + q_ >= j,
                    "Given i and j not in main bands.");
        return bands_(j, i + q_ - j);
    }

    /**
     * @brief Matrix-Vector multiplication
     *
     * @param x vector to be multiplied
     */
    template <typename Vec>
    util::remove_cvref_t<Vec> operator*(const Vec& x) const {
        if (x.size() != n_) {
            throw std::invalid_argument("Matrix and vector dimensions differ");
        }
        util::remove_cvref_t<Vec> xx(x.size());
        for (size_type i = 0; i < x.size(); ++i) {
            for (size_type j = q_ > i ? q_ - i : 0;
                 j < std::min(p_ + q_ + 1, n_ + q_ - i); ++j) {
                xx[i + j - q_] += bands_(i, j) * x[i];
            }
        }
        return xx;
    }

    /**
     * @brief Insertion operator, used for debug mostly.
     *
     */
    friend std::ostream& operator<<(std::ostream& os, const BandMatrix& mat) {
        for (size_t i = 0; i < mat.n_; ++i) {
            for (size_t j = i > mat.p_ ? i - mat.p_ : 0;
                 j < (i + mat.q_ + 1 > mat.n_ ? mat.n_ : i + mat.q_ + 1); ++j) {
                os << "{" << i << ", " << j << "}->" << mat(i, j) << '\n';
            }
        }
        return os;
    }

   protected:
    void clear_shape() noexcept { n_ = p_ = q_ = 0; }

    size_type n_;
    size_type p_, q_;
    Mesh<val_type, 2, allocator_type> bands_;
};

template <typename T, typename Alloc = std::allocator<T>>
class ExtendedBandMatrix : public BandMatrix<T, Alloc> {
   public:
    using base_type = BandMatrix<T, Alloc>;
    using size_type = typename base_type::size_type;
    using val_type = typename base_type::val_type;
    using allocator_type = typename base_type::allocator_type;

    ExtendedBandMatrix(size_type dim, size_type lower, size_type upper)
        : base_type(dim, lower, upper),
          right_side_bands_{side_rows(dim, upper), lower},
          bottom_side_bands_{side_rows(dim, lower), upper} {}

    ExtendedBandMatrix() : ExtendedBandMatrix(0, 0, 0) {}

    ExtendedBandMatrix(const ExtendedBandMatrix&) = default;
    ExtendedBandMatrix(ExtendedBandMatrix&&) = default;

    ExtendedBandMatrix& operator=(const ExtendedBandMatrix& other) {
        return assign(other);
    }

    ExtendedBandMatrix& operator=(ExtendedBandMatrix&& other) noexcept(
        std::is_nothrow_move_assignable<base_type>::value &&
        std::is_nothrow_move_assignable<decltype(right_side_bands_)>::value) {
        return assign(std::move(other));
    }

    // The upper-right block has (n-q-1) rows of p entries. The lower-left
    // block has (n-p-1) columns of q entries.
    const val_type* right_corner_data() const noexcept {
        return right_side_bands_.data();
    }
    const val_type* bottom_corner_data() const noexcept {
        return bottom_side_bands_.data();
    }

    val_type& main_bands_val(size_type i, size_type j) {
        return base_type::operator()(i, j);
    }

    val_type main_bands_val(size_type i, size_type j) const {
        return base_type::operator()(i, j);
    }

    val_type& side_bands_val(size_type i, size_type j) {
        INTP_ASSERT(j >= std::max(n_ - p_, i + q_ + 1) ||
                        i >= std::max(n_ - q_, j + p_ + 1),
                    "Given i and j not in side bands.");
        return j > i + q_ ? right_side_bands_(i, j + p_ - n_)
                          : bottom_side_bands_(j, i + q_ - n_);
    }

    val_type side_bands_val(size_type i, size_type j) const {
        INTP_ASSERT(j >= std::max(n_ - p_, i + q_ + 1) ||
                        i >= std::max(n_ - q_, j + p_ + 1),
                    "Given i and j not in side bands.");
        return j > i + q_ ? right_side_bands_(i, j + p_ - n_)
                          : bottom_side_bands_(j, i + q_ - n_);
    }

    val_type& operator()(size_type i, size_type j) {
        return j > i + q_ || i > j + p_ ? side_bands_val(i, j)
                                        : main_bands_val(i, j);
    }

    val_type operator()(size_type i, size_type j) const {
        return j > i + q_ || i > j + p_ ? side_bands_val(i, j)
                                        : main_bands_val(i, j);
    }

    template <typename Iter>
    util::remove_cvref_t<Iter> operator*(const Iter& x) const {
        if (x.size() != n_) {
            throw std::invalid_argument("Matrix and vector dimensions differ");
        }
        util::remove_cvref_t<Iter> xx(x.size());
        for (size_type i = 0; i < x.size(); ++i) {
            for (size_type j = i > p_ ? i - p_ : 0;
                 j < std::min(i + q_ + 1, n_); ++j) {
                xx[i] += main_bands_val(i, j) * x[j];
            }

            // right side bands
            if (i < n_ - q_ - 1) {
                for (size_type j = std::max(n_ - p_, i + q_ + 1); j < n_; ++j) {
                    xx[i] += side_bands_val(i, j) * x[j];
                }
            }
        }

        // bottom side bands
        for (size_type j = 0; j + p_ + 1 < n_; ++j) {
            for (size_type i = std::max(n_ - q_, j + p_ + 1); i < n_; ++i) {
                xx[i] += side_bands_val(i, j) * x[j];
            }
        }
        return xx;
    }

   private:
    static size_type side_rows(size_type dim, size_type width) {
        if (dim == 0 && width == 0) { return 0; }
        if (width >= dim) {
            throw std::invalid_argument("Matrix bandwidth exceeds dimension");
        }
        return dim - width - 1;
    }

    template <typename Mat>
    ExtendedBandMatrix& assign(Mat&& other) {
        if (this != &other) {
            const auto n = other.n_, p = other.p_, q = other.q_;
            base_type::operator=(std::forward<Mat>(other));
            // Publish the new dimensions only after all three buffers agree.
            this->clear_shape();
            right_side_bands_ = std::forward<Mat>(other).right_side_bands_;
            bottom_side_bands_ = std::forward<Mat>(other).bottom_side_bands_;
            n_ = n;
            p_ = p;
            q_ = q;
        }
        return *this;
    }

    Mesh<val_type, 2, allocator_type> right_side_bands_;
    Mesh<val_type, 2, allocator_type> bottom_side_bands_;

    using base_type::n_;
    using base_type::p_;
    using base_type::q_;
};

}  // namespace intp

#endif
