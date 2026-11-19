#ifndef INTP_BANDLU
#define INTP_BANDLU

#include <stdexcept>
#include <type_traits>

#include "BandMatrix.hpp"
#include "util.hpp"

namespace intp {

/**
 * @brief Base class of band matrix LU solver. The actual solver should inherits
 * from it and implement corresponding impl methods, per the CRTP. The
 * unpivoted factorization requires a nonzero pivot at every elimination step.
 */
template <template <typename> class Solver, typename Matrix>
class BandLUBase : public util::CRTP<Solver<Matrix>> {
   public:
    using matrix_type = Matrix;

    BandLUBase() = default;
    BandLUBase(const BandLUBase&) = default;

    BandLUBase(BandLUBase&& other) noexcept(
        std::is_nothrow_move_constructible<matrix_type>::value)
        : is_computed_(other.take_readiness()),
          lu_store_(std::move(other.lu_store_)) {}

    BandLUBase& operator=(const BandLUBase& other) {
        if (this != &other) {
            is_computed_ = false;
            lu_store_ = other.lu_store_;
            is_computed_ = other.is_computed_;
        }
        return *this;
    }

    BandLUBase& operator=(BandLUBase&& other) noexcept(
        std::is_nothrow_move_assignable<matrix_type>::value) {
        if (this != &other) {
            const bool ready = other.take_readiness();
            is_computed_ = false;
            lu_store_ = std::move(other.lu_store_);
            is_computed_ = ready;
        }
        return *this;
    }

    template <typename Mat_>
    BandLUBase(Mat_&& mat) : lu_store_(std::forward<Mat_>(mat)) {
        factor();
    }

    // Replace any previous factors. A failed computation can be retried.
    template <typename Mat_>
    void compute(Mat_&& mat) {
        static_assert(
            std::is_same<util::remove_cvref_t<Mat_>, matrix_type>::value,
            "Matrix type mismatch");
        is_computed_ = false;
        lu_store_ = std::forward<Mat_>(mat);
        factor();
    }

    // Immutable packed LU factors, valid until this solver is replaced.
    const matrix_type& factors() const {
        if (!is_computed_) {
            throw std::logic_error("BandLU requires a computed factorization");
        }
        return lu_store_;
    }

    template <typename Vec>
    util::remove_cvref_t<Vec> solve(Vec&& vec) const {
        util::remove_cvref_t<Vec> vec_tmp(std::forward<Vec>(vec));
        solve_in_place(vec_tmp);
        return vec_tmp;  // Thanks to NRVO, no copy/move will be performed here.
        // But `return std::move(solve_in_place(vec_tmp));` will do extra moves.
    }

    template <typename Iter>
    void solve_in_place(Iter&& iter) const {
        if (!is_computed_) {
            throw std::logic_error("BandLU requires a computed factorization");
        }
        check_rhs(iter, lu_store_.dim(), 0);
        this->cast().solve_in_place_impl(iter);
    }

   private:
    template <typename Vec>
    static auto check_rhs(const Vec& rhs, std::size_t count, int)
        -> decltype(rhs.size(), void()) {
        if (rhs.size() < count) {
            throw std::invalid_argument("BandLU right-hand side is too short");
        }
    }

    // Raw pointers and iterators must cover the matrix dimension.
    template <typename Iter>
    static void check_rhs(const Iter&, std::size_t, long) {}

    bool take_readiness() noexcept {
        const bool ready = is_computed_;
        is_computed_ = false;
        return ready;
    }

    void factor() {
        if (lu_store_.dim() == 0) {
            throw std::invalid_argument("BandLU requires a nonempty matrix");
        }
        this->cast().compute_impl();
        is_computed_ = true;
    }

   protected:
    bool is_computed_ = false;
    matrix_type lu_store_;

    // Get the type of parameter in array subscript operator of given type U. It
    // is assumed that type U is either a container or an iterator, or a raw
    // pointer.
    template <typename U>
    struct ind_type_ {
       private:
        template <typename V>
        using get_size_type = typename V::size_type;
        template <typename V>
        using get_iter_difference_type = typename V::difference_type;
        template <typename V>
        using get_ptr_difference_type = std::ptrdiff_t;
        template <typename V>
        using get_difference_type =
            typename util::lazy_conditional<std::is_pointer<V>::value,
                                            get_ptr_difference_type,
                                            get_iter_difference_type,
                                            V>::type;

       public:
        using type =
            typename util::lazy_conditional<util::is_iterable<U>::value,
                                            get_size_type,
                                            get_difference_type,
                                            U>::type;
    };
};

template <typename>
class BandLU;

template <typename... Ts>
class BandLU<BandMatrix<Ts...>> : public BandLUBase<BandLU, BandMatrix<Ts...>> {
   public:
    using base_type = BandLUBase<intp::BandLU, BandMatrix<Ts...>>;
    using matrix_type = typename base_type::matrix_type;
    using size_type = typename matrix_type::size_type;

   private:
    friend base_type;
    using base_type::base_type;
    using base_type::lu_store_;

    void compute_impl() {
        const size_type n = lu_store_.dim();
        const size_type p = lu_store_.lower_band_width();
        const size_type q = lu_store_.upper_band_width();

        for (size_type k = 0; k < n - 1; ++k) {
            for (size_type i = k + 1; i < std::min(k + p + 1, n); ++i) {
                lu_store_(i, k) /= lu_store_(k, k);
            }
            for (size_type j = k + 1; j < std::min(k + q + 1, n); ++j) {
                for (size_type i = k + 1; i < std::min(k + p + 1, n); ++i) {
                    lu_store_(i, j) -= lu_store_(i, k) * lu_store_(k, j);
                }
            }
        }
    }

    template <typename Iter>
    void solve_in_place_impl(Iter& iter) const {
        const size_type n = lu_store_.dim();
        const size_type p = lu_store_.lower_band_width();
        const size_type q = lu_store_.upper_band_width();

        using ind_type = typename base_type::template ind_type_<
            util::remove_cvref_t<Iter>>::type;
        // applying l matrix
        for (size_type j = 0; j < n; ++j) {
            for (size_type i = j + 1; i < std::min(j + p + 1, n); ++i) {
                iter[static_cast<ind_type>(i)] -=
                    lu_store_(i, j) * iter[static_cast<ind_type>(j)];
            }
        }
        // applying u matrix
        for (size_type j = n - 1; j < n; --j) {
            iter[static_cast<ind_type>(j)] /= lu_store_(j, j);
            for (size_type i = j < q ? 0 : j - q; i < j; ++i) {
                iter[static_cast<ind_type>(i)] -=
                    lu_store_(i, j) * iter[static_cast<ind_type>(j)];
            }
        }
    }
};

template <typename... Ts>
class BandLU<ExtendedBandMatrix<Ts...>>
    : public BandLUBase<BandLU, ExtendedBandMatrix<Ts...>> {
   public:
    using base_type = BandLUBase<intp::BandLU, ExtendedBandMatrix<Ts...>>;
    using matrix_type = typename base_type::matrix_type;
    using size_type = typename matrix_type::size_type;

   private:
    friend base_type;
    using base_type::base_type;
    using base_type::lu_store_;

    void compute_impl() {
        const size_type n = lu_store_.dim();
        const size_type p = lu_store_.lower_band_width();
        const size_type q = lu_store_.upper_band_width();

        for (size_type k = 0; k < n - 1; ++k) {
            // update main bands
            for (size_type i = k + 1; i < std::min(k + p + 1, n); ++i) {
                lu_store_.main_bands_val(i, k) /=
                    lu_store_.main_bands_val(k, k);
            }

            // update bottom side bands
            for (size_type i = std::max(n - q, k + p + 1); i < n; ++i) {
                lu_store_.side_bands_val(i, k) /=
                    lu_store_.main_bands_val(k, k);
            }

            // update main bands
            for (size_type j = k + 1; j < std::min(k + q + 1, n); ++j) {
                for (size_type i = k + 1; i < std::min(k + p + 1, n); ++i) {
                    lu_store_.main_bands_val(i, j) -=
                        lu_store_.main_bands_val(i, k) *
                        lu_store_.main_bands_val(k, j);
                }
            }

            // update upper right corner due to right side bands
            for (size_type i = k + 1; i < std::min(k + p + 1, n); ++i) {
                for (size_type j = std::max(n - p, k + q + 1); j < n; ++j) {
                    lu_store_(i, j) -= lu_store_.main_bands_val(i, k) *
                                       lu_store_.side_bands_val(k, j);
                }
            }

            // update lower left corner due to bottom side bands
            for (size_type j = k + 1; j < std::min(k + q + 1, n); ++j) {
                for (size_type i = std::max(n - q, k + p + 1); i < n; ++i) {
                    lu_store_(i, j) -= lu_store_.side_bands_val(i, k) *
                                       lu_store_.main_bands_val(k, j);
                }
            }

            // update main bands due to side bands
            if (k < std::max(n - p - 1, n - q - 1)) {
                for (size_type i = std::max(n - q, k + p + 1); i < n; ++i) {
                    for (size_type j = std::max(n - p, k + q + 1); j < n; ++j) {
                        lu_store_.main_bands_val(i, j) -=
                            lu_store_.side_bands_val(i, k) *
                            lu_store_.side_bands_val(k, j);
                    }
                }
            }
        }
    }

    template <typename Iter>
    void solve_in_place_impl(Iter& iter) const {
        const size_type n = lu_store_.dim();
        const size_type p = lu_store_.lower_band_width();
        const size_type q = lu_store_.upper_band_width();

        using ind_type = typename base_type::template ind_type_<
            util::remove_cvref_t<Iter>>::type;

        // apply l matrix
        for (size_type j = 0; j < n; ++j) {
            for (size_type i = j + 1; i < std::min(j + p + 1, n); ++i) {
                iter[static_cast<ind_type>(i)] -=
                    lu_store_.main_bands_val(i, j) *
                    iter[static_cast<ind_type>(j)];
            }

            // bottom side bands
            if (j < n - p - 1) {
                for (size_type i = std::max(n - q, j + p + 1); i < n; ++i) {
                    iter[static_cast<ind_type>(i)] -=
                        lu_store_.side_bands_val(i, j) *
                        iter[static_cast<ind_type>(j)];
                }
            }
        }
        // apply u matrix
        for (size_type j = n - 1; j < n; --j) {
            iter[static_cast<ind_type>(j)] /= lu_store_.main_bands_val(j, j);
            for (size_type i = j < q ? 0 : j - q; i < j; ++i) {
                iter[static_cast<ind_type>(i)] -=
                    lu_store_.main_bands_val(i, j) *
                    iter[static_cast<ind_type>(j)];
            }

            // right side bands
            if (j > n - p - 1) {
                for (size_type i = 0; i + q < j; ++i) {
                    iter[static_cast<ind_type>(i)] -=
                        lu_store_.side_bands_val(i, j) *
                        iter[static_cast<ind_type>(j)];
                }
            }
        }
    }
};

}  // namespace intp

#endif
