#include "bsintp/util.hpp"
#include "Assertion.hpp"
#include "bsintp/aligned-allocator.hpp"

#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

namespace {
struct alignas(128) Wide {
    char byte;
};

template <typename T>
void check_allocation(Assertion& assertion) {
    intp::AlignedAllocator<T> allocator;
    std::vector<T*> blocks;
    for (int i = 0; i < 32; ++i) { blocks.push_back(allocator.allocate(1)); }
    for (auto* block : blocks) {
        allocator.construct(block, Wide{'x'});
        assertion(block->byte == 'x');
        assertion(reinterpret_cast<std::uintptr_t>(block) % alignof(T) == 0,
                  "The default allocator must honor over-aligned values");
        allocator.destroy(block);
        allocator.deallocate(block, 1);
    }
    bool rejected = false;
    const auto count = std::numeric_limits<std::size_t>::max() / sizeof(T) + 1;
    try {
        auto* block = allocator.allocate(count);
        allocator.deallocate(block, count);
    } catch (const std::bad_alloc&) { rejected = true; }
    assertion(rejected, "An overflowing allocation must fail");
}
}  // namespace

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

    check_allocation<Wide>(assertion);
    check_allocation<const Wide>(assertion);
    return assertion.status();
}
