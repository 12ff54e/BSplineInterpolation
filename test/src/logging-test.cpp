#include "Assertion.hpp"
#include "LoggerConfig.hpp"
#include "bsintp/Interpolation.hpp"

#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef _MSC_VER
static_assert(__cplusplus == 201103L, "Exercise the C++11 adapter");
#endif

qzlog::Logger& other_library_logger();
void other_library_log(int&);

namespace {

struct Capture {
    std::vector<std::string> messages;
    Capture() {
        intp::logger().set_sink(
            [](const qzlog::Record& record, void* context) {
                static_cast<Capture*>(context)->messages.emplace_back(
                    record.message, record.size);
                return true;
            },
            this);
    }
    ~Capture() { intp::logger().set_sink(nullptr); }
};

}  // namespace

int main() {
    Assertion assertion;
    Capture capture;
#ifdef INTP_TRACE
    const auto expected_level = qzlog::Level::TRACE;
#elif defined(INTP_DEBUG)
    const auto expected_level = qzlog::Level::DEBUG;
#else
    const auto expected_level = qzlog::Level::INFO;
#endif
    assertion(intp::logger().level() == expected_level &&
                  &intp::logger() == &other_library_logger() &&
                  &intp::logger() != &qzlog::default_logger(),
              "The library shares its own logger with the expected defaults");

    int calls = 0, expected = 0;
    INTP_LOG_TRACE("trace ", ++calls);
    INTP_LOG_DEBUG("debug ", ++calls);
    other_library_log(calls);
    INTP_LOG_INFO("info ", ++calls);
    INTP_LOG_WARN("warn ", ++calls);
    INTP_LOG_ERROR("error ", ++calls);
#if QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_INFO
    expected += 3;
#endif
#if defined(INTP_DEBUG) && QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_DEBUG
    expected += 2;
#else
    INTP_LOG_DEBUG(undeclared_message());
    INTP_LOG_DEBUG_LAZY(undeclared_writer());
#endif
#if defined(INTP_TRACE) && QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_TRACE
    ++expected;
#else
    INTP_LOG_TRACE(undeclared_message());
    INTP_LOG_TRACE_LAZY(undeclared_writer());
#endif
    assertion(calls == expected &&
                  capture.messages.size() == static_cast<std::size_t>(expected),
              "Library switches and the standalone cutoff both filter macros");

    std::vector<double> values{0., 1., 4., 9.}, coords{0., .4, 1.2, 2.};
    using Function = intp::InterpolationFunction<double, 1, 1>;
    Function function(intp::util::get_range(values),
                      intp::util::get_range(coords));
    assertion(function.at(.4) == 1., "Logging preserves interpolation results");
#ifdef INTP_DEBUG
    const auto precision = std::cout.precision();
    function.spline().debug_output();
    assertion(std::cout.precision() == precision,
              "Diagnostic formatting must not change stdout state");
#endif
#if defined(INTP_TRACE) && QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_TRACE
    bool knots = false, matrices = false;
    for (const auto& message : capture.messages) {
        knots = knots || message.find("Nonuniform knots") != std::string::npos;
        matrices = matrices ||
                   message.find("Coefficient Matrices") != std::string::npos;
    }
    assertion(knots && matrices, "Construction diagnostics reach the sink");
#endif
    intp::logger().set_level(qzlog::Level::OFF);
    const auto before = capture.messages.size();
    INTP_LOG_INFO("filtered ", ++calls);
    INTP_LOG_DEBUG_LAZY([&](std::ostream&) { ++calls; });
    Function muted(intp::util::get_range(values),
                   intp::util::get_range(coords));
#ifdef INTP_DEBUG
    muted.spline().debug_output();
#endif
    assertion(
        calls == expected && capture.messages.size() == before &&
            muted.at(.4) == 1.,
        "Runtime OFF skips arguments, dumps and construction diagnostics");

    bool checked = false, asserted = false;
    try {
        muted.at(-1.);
    } catch (const std::domain_error&) { checked = true; }
    try {
        INTP_ASSERT(false, "assertion remains independent");
    } catch (const std::runtime_error&) { asserted = true; }
#ifdef INTP_ENABLE_ASSERT
    assertion(asserted, "Runtime filtering must not disable assertions");
#else
    assertion(!asserted, "Logging alone must not enable assertions");
#endif
    assertion(checked, "Checked API exceptions remain independent of logging");

    intp::logger().set_level(qzlog::Level::TRACE);
    intp::logger().set_sink([](const qzlog::Record&, void*) -> bool {
        throw std::runtime_error("broken sink");
    });
    Function resilient(intp::util::get_range(values),
                       intp::util::get_range(coords));
    INTP_LOG_ERROR("a sink failure must stay inside logging");
    assertion(resilient.at(.4) == 1.,
              "Sink failures must not fail interpolation");
    return assertion.status();
}
