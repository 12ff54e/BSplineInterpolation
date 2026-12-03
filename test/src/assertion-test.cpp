// Isolate each configuration from the parent test directory's build flags.
#undef INTP_ENABLE_ASSERT
#undef INTP_ENABLE_ASSERTION
#undef INTP_DEBUG
#undef INTP_TRACE
#undef NDEBUG

#ifdef INTP_ASSERT_TEST_NDEBUG
#define NDEBUG
#endif

#if defined(INTP_ASSERT_TEST_ENABLED)
#define INTP_ENABLE_ASSERT
#elif defined(INTP_ASSERT_TEST_ZERO)
#define INTP_ENABLE_ASSERT 0
#elif defined(INTP_ASSERT_TEST_LEGACY)
#define INTP_ENABLE_ASSERTION 0
#elif defined(INTP_ASSERT_TEST_DEBUG)
#define INTP_DEBUG
#elif defined(INTP_ASSERT_TEST_TRACE)
#define INTP_TRACE
#elif !defined(INTP_ASSERT_TEST_DISABLED)
#error "Select an assertion test configuration"
#endif

// Exercise normalization before each header's own debug guards.
#if defined(INTP_ASSERT_TEST_TRACE)
#include "bsintp/DedicatedThreadPool.hpp"
#elif defined(INTP_ASSERT_TEST_DEBUG)
#include "bsintp/BSpline.hpp"
#else
#include "bsintp/Assert.hpp"
#endif

#include "Assertion.hpp"
#include "bsintp/Interpolation.hpp"
#include "bsintp/util.hpp"

#include <stdexcept>
#include <string>
#include <vector>

#ifdef INTP_ASSERT_TEST_DISABLED
#ifdef INTP_ENABLE_ASSERT
#error "Assertions must stay disabled"
#endif
#else
#ifndef INTP_ENABLE_ASSERT
#error "Assertions must be enabled"
#endif
#endif

#ifdef INTP_ASSERT_TEST_ZERO
#if INTP_ENABLE_ASSERT != 0
#error "Preserve the supplied switch value"
#endif
#endif

#if defined(INTP_ASSERT_TEST_TRACE) && !defined(INTP_DEBUG)
#error "Trace must enable debug before the first header uses it"
#endif

int main() {
    Assertion assertion;
#ifdef INTP_ASSERT_TEST_DISABLED
    const bool enabled = false;
    // Disabled assertions must not require either argument to be valid C++.
    INTP_ASSERT(undeclared_condition(), undeclared_message());
#else
    const bool enabled = true;
#endif

    int condition_calls = 0;
    int message_calls = 0;
    const auto message = [&] {
        ++message_calls;
        return std::string("assertion test failure");
    };

    INTP_ASSERT(++condition_calls == 1, message());
    assertion(condition_calls == (enabled ? 1 : 0) && message_calls == 0,
              "Passing assertions must evaluate only the condition once");

    bool failed = false;
    try {
        INTP_ASSERT((++condition_calls, false), message());
    } catch (const std::runtime_error& error) {
        failed = true;
        assertion(std::string(error.what()) == "assertion test failure",
                  "The exception must contain the supplied message");
    } catch (...) {
        assertion(false, "Assertion failure must throw std::runtime_error");
    }
    assertion(failed == enabled && condition_calls == (enabled ? 2 : 0) &&
                  message_calls == (enabled ? 1 : 0),
              "Failure must evaluate each argument once when enabled");

    bool else_taken = false;
    if (false)
        INTP_ASSERT(false, message());
    else
        else_taken = true;
    assertion(else_taken, "An assertion must act as a single statement");

    else_taken = false;
    if (true)
        INTP_ASSERT(true, "must pass");
    else
        else_taken = true;
    assertion(!else_taken, "An assertion must not capture an enclosing else");

    intp::MeshDimension<1> dimension(2);
    bool invalid_index = false;
    try {
        dimension.indexing_safe(2);
    } catch (const std::runtime_error&) { invalid_index = true; }
    assertion(invalid_index == enabled,
              "The switch must control optional mesh index checks");

    const std::vector<double> samples{0., 1., 2.};
    const intp::InterpolationFunction<double, 1, 1> interpolation(
        intp::util::get_range(samples), std::make_pair(0., 2.));
    bool invalid_value = false, invalid_derivative = false;
    try {
        interpolation.at(3.);
    } catch (const std::domain_error&) { invalid_value = true; }
    try {
        interpolation.derivative_at({{3.}}, {{2}});
    } catch (const std::domain_error&) { invalid_derivative = true; }
    assertion(invalid_value && invalid_derivative,
              "Checked evaluation must reject invalid coordinates even when "
              "assertions are disabled or the derivative exceeds the order");

    return assertion.status();
}
