#define INTP_CUSTOM_ALLOCATOR
#include "bsintp/aligned-allocator.hpp"

namespace {

// All instances can free each other's storage, but copies must carry the tag.
int current_tag = 0;

template <typename T>
struct TaggedAllocator : intp::AlignedAllocator<T> {
    using propagate_on_container_copy_assignment = std::true_type;
    using propagate_on_container_move_assignment = std::false_type;

    template <typename U>
    struct rebind {
        using other = TaggedAllocator<U>;
    };

    int tag = current_tag;
    TaggedAllocator() = default;
    template <typename U>
    TaggedAllocator(const TaggedAllocator<U>& other) : tag(other.tag) {}
};

}  // namespace

namespace intp {
template <typename T>
using BufferAllocator = TaggedAllocator<T>;
}  // namespace intp

#include "Assertion.hpp"
#include "bsintp/BSpline.hpp"

int main() {
    using S = intp::BSpline<double, 1, 1>;
    Assertion check;
    current_tag = 1;
    const S::KnotContainer knots{0., 0., 1., 1.};
    S::ControlPointContainer values(2);
    values(0) = 1.;
    values(1) = 3.;
    S source(values, intp::util::get_range(knots));
    source.generate_polynomial_form();

    current_tag = 2;
    S target;
    const auto a = source.control_points().get_allocator();
    const auto b = target.control_points().get_allocator();
    check(a == b && a.tag != b.tag,
          "Expected equal allocators with distinct tags");
    target = source;
    check(target.control_points().get_allocator().tag == a.tag,
          "Copy assignment must propagate the control allocator");
    check(target.polynomial_coef().get_allocator().tag ==
              source.polynomial_coef().get_allocator().tag,
          "Copy assignment must propagate the polynomial allocator");
    return check.status();
}
