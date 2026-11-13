#include "bsintp/util.hpp"
#include "Assertion.hpp"

#include <type_traits>
#include <vector>

int main() {
    using namespace intp;

    Assertion assertion;

    assertion(std::is_same<util::make_index_sequence<3>,
                           util::index_sequence<0u, 1u, 2u>>::value,
              "Issues on index_sequence.");

    assertion(util::pow(2, 3u) == 8, "Issues on power function.");

    assertion(util::is_iterable<std::vector<int>>::value);
    assertion(!util::is_iterable<double>::value);

    assertion(util::is_indexed<std::vector<int>>::value);
    assertion(!util::is_indexed<std::initializer_list<int>>::value);

    return assertion.status();
}
