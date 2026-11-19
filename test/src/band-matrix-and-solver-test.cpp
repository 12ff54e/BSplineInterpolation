#include "Assertion.hpp"
#include "bsintp/BandLU.hpp"
#include "bsintp/BandMatrix.hpp"
#include "rel_err.hpp"

#include <chrono>
#include <cmath>
#include <iostream>
#include <random>

template <typename Mat, typename Vec>
void check_solver(Mat&& mat, const Vec& b, Assertion& assertion) {
    using namespace intp;

    // make a copy of b for later comparision, in case b is a iterator/pointer
    std::vector<double> b_vec;
    for (size_t i = 0; i < mat.dim(); ++i) { b_vec.push_back(b[i]); }

    BandLU<util::remove_cvref_t<Mat>> solver{mat};
    auto x = solver.solve(b);
    // matrix-vector multiplication only support container with index operator
    std::vector<double> x_vec;
    for (size_t i = 0; i < mat.dim(); ++i) { x_vec.push_back(x[i]); }
    auto bb_vec = mat * x_vec;

    double d = rel_err([](double x_) { return x_; },
                       std::make_pair(bb_vec.begin(), bb_vec.end()),
                       std::make_pair(b_vec.begin(), b_vec.end()));

    assertion(d < 1e-10);
    std::cout << "\n||b - A . x||/||b|| = " << d << '\n';
}

template <typename Matrix>
void check_factor_lifecycle(Assertion& assertion) {
    using Solver = intp::BandLU<Matrix>;
    const std::vector<double> rhs{4., 8.};
    const auto check_empty = [&](const Solver& solver) {
        bool rejected = false;
        auto input = rhs;
        try {
            solver.solve_in_place(input);
        } catch (const std::logic_error&) { rejected = true; }
        assertion(rejected && input == rhs, "A solve needs computed factors");
    };
    Matrix diagonal(2, 0, 0);
    diagonal(0, 0) = diagonal(1, 1) = 2.;
    auto source = diagonal;
    Matrix transferred(std::move(source));
    assertion(source.dim() == 0 && source.lower_band_width() == 0 &&
              source.upper_band_width() == 0);
    source = std::move(transferred);
    assertion(transferred.dim() == 0 && source.dim() == 2);
    Solver from_transfer(std::move(source));
    assertion(source.dim() == 0 &&
              from_transfer.solve(rhs) == std::vector<double>({2., 4.}));
    try {
        from_transfer.compute(source);
        assertion(false, "Moved-out matrix cannot supply new factors");
    } catch (const std::invalid_argument&) {}
    source = diagonal;
    from_transfer.compute(source);
    assertion(from_transfer.solve(rhs) == std::vector<double>({2., 4.}));
    Solver solver;
    check_empty(solver);
    solver.compute(diagonal);
    assertion(solver.solve(rhs) == std::vector<double>({2., 4.}));
    std::vector<double> short_rhs{4.};
    try {
        solver.solve_in_place(short_rhs);
        assertion(false, "A short right-hand side must be rejected");
    } catch (const std::invalid_argument&) {}
    assertion(short_rhs.front() == 4.);
    auto copied = solver;
    diagonal(0, 0) = diagonal(1, 1) = 4.;
    solver.compute(diagonal);
    assertion(solver.solve(rhs) == std::vector<double>({1., 2.}));
    assertion(copied.solve(rhs) == std::vector<double>({2., 4.}));
    Solver moved(std::move(solver));
    check_empty(solver);
    solver = std::move(moved);
    check_empty(moved);
    assertion(solver.solve(rhs) == std::vector<double>({1., 2.}));
    bool rejected = false;
    try {
        solver.compute(Matrix(0, 0, 0));
    } catch (const std::invalid_argument&) { rejected = true; }
    assertion(rejected, "An empty matrix cannot be factored");
    check_empty(solver);
    solver.compute(diagonal);
    assertion(solver.solve(rhs) == std::vector<double>({1., 2.}));
}

int main() {
    using namespace intp;

    Assertion assertion;
    check_factor_lifecycle<BandMatrix<double>>(assertion);
    check_factor_lifecycle<ExtendedBandMatrix<double>>(assertion);

    // Unequal bands and nonsymmetric coefficients expose transposed storage
    // access. Form the reference by matrix entries, independently of mat*x.
    for (const auto widths : {std::make_pair(1u, 2u), std::make_pair(2u, 1u)}) {
        BandMatrix<double> mat(6, widths.first, widths.second);
        std::vector<double> x{1.0, -2.0, 3.0, -4.0, 5.0, -6.0};
        std::vector<double> expected(x.size(), 0.0);
        for (size_t i = 0; i < x.size(); ++i) {
            const size_t first = i > widths.first ? i - widths.first : 0;
            const size_t last = std::min(x.size(), i + widths.second + 1);
            for (size_t j = first; j < last; ++j) {
                mat(i, j) = i == j ? 8.0 : 0.25 * (i + 1) - 0.5 * (j + 1);
                expected[i] += mat(i, j) * x[j];
            }
        }
        const auto product = mat * x;
        for (size_t i = 0; i < x.size(); ++i)
            assertion(std::abs(product[i] - expected[i]) < 1e-12);
        const BandMatrix<double>& original = mat;
        BandLU<BandMatrix<double>> solver;
        solver.compute(original);
        const auto solved = solver.solve(expected);
        for (size_t i = 0; i < x.size(); ++i) {
            assertion(std::abs(solved[i] - x[i]) < 1e-12);
            assertion(mat(i, i) == 8.0);
        }
    }

    // matrix dimension
    constexpr size_t n = 1 << 6;

    // rhs vector
    std::vector<double> b;
    b.reserve(n);
    {
        std::mt19937 rand_gen(
            static_cast<unsigned>(std::chrono::high_resolution_clock::now()
                                      .time_since_epoch()
                                      .count()));
        std::uniform_real_distribution<> rand_dist(-1., 1.);
        for (size_t i = 0; i < n; ++i) { b.push_back(rand_dist(rand_gen)); }
    }

    // normal band matrix
    {
        // band matrix with lower and upper bandwidth = 1
        // Laplacian operator with zero boundary condition
        BandMatrix<double> mat{n, 1, 1};
        for (size_t i = 0; i < n; ++i) {
            mat(i, i) = -2;
            if (i > 0) mat(i, i - 1) = 1;
            if (i < n - 1) mat(i, i + 1) = 1;
        }
        std::cout << "\nBand matrix, Laplacian operator\n";
        check_solver(std::move(mat), b.data(), assertion);
    }

    // band matrix with extra side bands
    {
        // band matrix with lower and upper bandwidth = 1
        // Basic spline value of order 2
        ExtendedBandMatrix<double> mat1{n, 1, 1};
        for (size_t i = 0; i < n; ++i) {
            mat1(i, i) = 3. / 4.;
            mat1(i, (i + n - 1) % n) = 1. / 8.;
            mat1(i, (i + 1) % n) = 1. / 8.;
        }
        std::cout << "\nBand matrix, extended, 2nd order BSpline\n";
        check_solver(std::move(mat1), b, assertion);

        // band matrix with lower and upper bandwidth = 2
        // Basic spline value of order 4
        ExtendedBandMatrix<double> mat2{n, 2, 2};
        for (size_t i = 0; i < n; ++i) {
            mat2(i, i) = 115. / 192.;
            mat2(i, (i + n - 1) % n) = 19. / 96.;
            mat2(i, (i + 1) % n) = 19. / 96.;
            mat2(i, (i + n - 2) % n) = 1. / 384.;
            mat2(i, (i + 2) % n) = 1. / 384.;
        }
        std::cout << "\nBand matrix, extended, 4th order BSpline\n";
        check_solver(std::move(mat2), b, assertion);

        // band matrix with lower bandwidth = 1 and upper bandwidth = 3
        // Arbitrary values
        ExtendedBandMatrix<double> mat3{n, 1, 3};
        for (size_t i = 0; i < n; ++i) {
            mat3(i, (i + n - 1) % n) = 2889. / 16000.;
            mat3(i, i) = 1701. / 3200.;
            mat3(i, (i + 1) % n) = 33. / 128.;
            mat3(i, (i + 2) % n) = 729. / 20000.;
            mat3(i, (i + 3) % n) = 9. / 20000.;
        }
        std::cout << "\nBand matrix, extended, 4td order uneven BSpline\n";
        check_solver(std::move(mat3), b, assertion);
    }

    return assertion.status();
}
