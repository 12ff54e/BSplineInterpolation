#include "bsintp/Mesh.hpp"
#include "Assertion.hpp"

#include <iterator>
#include <limits>
#include <stdexcept>

namespace {
struct ThrowOnDefault {
    static bool fail;
    ThrowOnDefault() {
        if (fail) { throw std::runtime_error("element construction"); }
    }
};
bool ThrowOnDefault::fail = false;
}  // namespace

int main() {
    using namespace std;
    using namespace intp;

    Assertion assertion;
    Mesh<int, 3> mesh(10, 20, 30);

    assertion(mesh.dim_size(0) == 10, "Dimension wise size wrong.");
    assertion(mesh.dim_size(1) == 20, "Dimension wise size wrong.");
    assertion(mesh.dim_size(2) == 30, "Dimension wise size wrong.");

    assertion(mesh.size() == 10 * 20 * 30, "Total size wrong.");

    mesh(3, 4, 5) = 1;
    assertion(*(mesh.data() + 3 * 600 + 4 * 30 + 5) == 1.,
              "Modify data by index failed.");

#ifdef INTP_ENABLE_ASSERT
    bool f{};
    try {
        mesh(3, 25, 5);
    } catch (std::exception& e) { f = true; }
    assertion(f, "Out of boundary access detection failed.");
#endif  // INTP_ENABLE_ASSERT

    auto mesh_it = mesh.begin();
    advance(mesh_it, 3 * 600 + 4 * 30 + 5);
    auto indices = mesh.iter_indices(mesh_it);

    assertion(indices[0] == 3, "Iterator indexing failed.");
    assertion(indices[1] == 4, "Iterator indexing failed.");
    assertion(indices[2] == 5, "Iterator indexing failed.");

    mesh.resize({30, 20, 5});

    // test iterator along one dimension

    auto dim_it = mesh.begin(0, {0, 6, 2});
    for (auto it = dim_it; it != mesh.end(0, {0, 6, 2}); ++it) {
        *it = static_cast<int>(it - dim_it);
    }

    dim_it = mesh.begin(1, {4, 0, 4});
    for (auto it = dim_it; it != mesh.end(1, {4, 0, 4}); ++it) {
        *it = static_cast<int>(it - dim_it);
    }

    dim_it = mesh.begin(2, {9, 7, 0});
    for (auto it = dim_it; it != mesh.end(2, {9, 7, 0}); ++it) {
        *it = static_cast<int>(it - dim_it);
    }

    for (std::size_t dim_ind = 0; dim_ind < 3; ++dim_ind) {
        for (std::size_t i = 0; i < mesh.dim_size(dim_ind); ++i) {
            std::size_t val;
            if (dim_ind == 0) {
                assertion((val = static_cast<std::size_t>(mesh(i, 6, 2))) == i);
            } else if (dim_ind == 1) {
                assertion((val = static_cast<std::size_t>(mesh(4, i, 4))) == i);
            } else {
                assertion((val = static_cast<std::size_t>(mesh(9, 7, i))) == i);
            }
            if (assertion.last_status() != 0) {
                std::cout << "Dimension-wise iterator fails at dimension-"
                          << dim_ind << ", index = " << i
                          << ", and mesh value = " << val << '\n';
            }
        }
    }

    const Mesh<int, 3>& mesh_const_ref = mesh;
    auto iter2 = mesh_const_ref.begin(1, {4, 0, 4});
    iter2 += 5;
    assertion(*(iter2 - 4) == 1, "Dimension-wise iterator operator-(it, n)");
    assertion(*(iter2 + 4) == 9, "Dimension-wise iterator operator+(it, n)");
    assertion(*(4 + iter2) == 9, "Dimension-wise iterator operator+(n, it)");
    assertion(iter2[2] == 7, "Dimension-wise iterator operator[]");
    assertion(iter2[-3] == 2, "Dimension-wise iterator operator[]");

    // The last column of a non-contiguous line has a logical end beyond the
    // last physical element. Random access must still work in both directions.
    auto last_column = mesh.begin(0, {0, 19, 4});
    const auto last_end = mesh_const_ref.end(0, {0, 19, 4});
    assertion(last_column < last_end && last_end - last_column == 30 &&
              last_column - last_end == -30);
    auto last = last_end - 1;
    assertion(last.operator->() == &mesh(29, 19, 4) &&
              mesh.iter_indices(last)[0] == 29);
    last_column += 30;
    assertion(last_column == last_end &&
              (--last_column).operator->() == &mesh(29, 19, 4));

    Mesh<int, 2> empty_line(0, 3);
    assertion(std::distance(empty_line.begin(0, {0, 2}),
                            empty_line.end(0, {0, 2})) == 0);

    // test special constructor for 1D case

    std::vector<int> vec{1, 1, 2, 3, 5, 8, 13, 21};
    Mesh<int, 1> mesh_1d_from_iterator(std::make_pair(vec.begin(), vec.end()));

    for (unsigned i = 0; i < vec.size(); ++i) {
        assertion(mesh_1d_from_iterator(i) == vec[i]);
        if (assertion.last_status() != 0) {
            std::cout << "Mesh 1D from container test failed.\n";
        }
    }

    // test equal-length-on-each-dimension constructor

    Mesh<int, 4> mesh_4d(5);
    assertion(mesh_4d.size() == util::pow(5u, 4u),
              "Equal length on each dimension mesh size wrong.");

    MeshDimension<2> default_dimensions;
    assertion(default_dimensions.size() == 0);

    Mesh<ThrowOnDefault, 2> reusable(2, 3);
    ThrowOnDefault::fail = true;
    bool element_failure = false;
    try {
        reusable.resize({3, 4});
    } catch (const std::runtime_error&) { element_failure = true; }
    assertion(element_failure && reusable.size() == 6 &&
                  reusable.dim_size(0) == 2 && reusable.dim_size(1) == 3,
              "Failed resize must keep the old shape and data");
    bool overflow = false;
    try {
        reusable.resize({std::numeric_limits<size_t>::max() / 2 + 1, 2});
    } catch (const std::length_error&) { overflow = true; }
    assertion(overflow && reusable.size() == 6 && reusable.dim_size(0) == 2,
              "Wrapped extent products must be rejected before resizing");
    auto moved = std::move(reusable);
    assertion(moved.size() == 6 && moved.dim_size(1) == 3 &&
                  reusable.size() == 0 && reusable.dimension().size() == 0,
              "The moved-from mesh must report its actual empty shape");
    reusable = std::move(moved);
    assertion(reusable.size() == 6 && moved.size() == 0 &&
              moved.dimension().size() == 0);
    reusable.clear();
    assertion(reusable.size() == 0 && reusable.dimension().size() == 0,
              "Clearing a mesh must not construct a value");
    ThrowOnDefault::fail = false;
    reusable.resize({1, 4});
    assertion(reusable.size() == 4);

    return assertion.status();
}
