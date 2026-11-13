#include <qzlog.hpp>

#include "Assertion.hpp"

#include <cstdlib>
#include <iomanip>
#include <set>
#include <stdexcept>
#include <thread>
#include <vector>

#ifndef _MSC_VER
static_assert(__cplusplus == 201103L, "Exercise the C++11 API");
#endif

qzlog::Logger& other_default_logger();
bool other_log(qzlog::Logger&, int&);

namespace {

using qzlog::Level;

struct Capture {
    std::vector<std::string> messages;
    qzlog::Source source{};
    Level level{};
    std::atomic<int> active{0};
    bool serialized = true;
};

bool capture(const qzlog::Record& record, void* context) {
    auto& result = *static_cast<Capture*>(context);
    const bool alone = ++result.active == 1;
    std::this_thread::yield();
    result.serialized = result.serialized && alone;
    result.messages.emplace_back(record.message ? record.message : "",
                                 record.size);
    result.source = record.source;
    result.level = record.level;
    --result.active;
    return true;
}

struct Value {
    int value;
};
std::ostream& operator<<(std::ostream& out, Value value) {
    return out << "value=" << value.value;
}

struct BadStream {};
std::ostream& operator<<(std::ostream& out, BadStream) {
    out.setstate(std::ios_base::badbit);
    return out;
}

struct LateLog {
    bool armed = false;
    ~LateLog() {
        if (armed &&
            !qzlog::default_logger().write(Level::INFO, {}, "late log", 8)) {
            std::abort();
        }
    }
} late_log;

void check_api(Assertion& assertion) {
    Capture result;
    qzlog::Logger logger(Level::INFO, capture, &result);
    int calls = 0;
    auto writer = [&](std::ostream& out) {
        ++calls;
        qzlog::append(out, "x=", 2, ", ", Value{7}, ", ", std::setprecision(3),
                      1.2345);
    };
    assertion(!logger.log(Level::DEBUG, {}, writer) && calls == 0,
              "Runtime filtering must skip the writer");
    logger.set_level(Level::DEBUG);
    assertion(logger.log(Level::DEBUG, {}, writer) && calls == 1 &&
                  result.messages.back() == "x=2, value=7, 1.23",
              "Concatenate streamable arguments without adding separators");
    assertion(!logger.log(Level::OFF, {}, writer) && calls == 1,
              "OFF is never an emitted severity");
    logger.set_level(Level::OFF);
    assertion(!logger.log(Level::ERR, {}, writer) && calls == 1,
              "OFF disables all levels");
    logger.set_level(Level::TRACE);
    assertion(logger.write(Level::INFO, {}, "a\0b", 3) &&
                  result.messages.back() == std::string("a\0b", 3),
              "Preserve explicit message length");
    assertion(!logger.write(Level::INFO, {}, nullptr, 1),
              "Reject a null nonempty message");
    assertion(logger.write(Level::INFO, {}, nullptr, 0) &&
                  result.messages.back().empty(),
              "Accept an empty message");

    assertion(&other_default_logger() == &qzlog::default_logger(),
              "Default state must be shared across translation units");
    qzlog::default_logger().set_level(Level::ERR);
    assertion(other_default_logger().level() == Level::ERR,
              "Configuration must be shared across translation units");
    qzlog::default_logger().set_sink(capture, &result);
    other_default_logger().set_level(Level::INFO);
    assertion(other_log(qzlog::default_logger(), calls),
              "Other source files use the configured sink");
    qzlog::default_logger().set_sink(nullptr);
}

void check_macros(Assertion& assertion) {
    Capture result;
    qzlog::Logger logger(Level::TRACE, capture, &result);
    int calls = 0, lookups = 0;
    auto get_logger = [&]() -> qzlog::Logger& {
        ++lookups;
        return logger;
    };
    QZLOG_TRACE(get_logger(), "trace", ++calls);
    QZLOG_DEBUG(get_logger(), "debug", ++calls);
    QZLOG_INFO(get_logger(), "info", ++calls);
    QZLOG_WARN(get_logger(), "warn", ++calls);
    QZLOG_ERROR(get_logger(), "error", ++calls);
    const int compiled = QZLOG_LEVEL_OFF - QZLOG_COMPILED_LEVEL;
    assertion(calls == compiled && lookups == compiled &&
                  result.messages.size() == static_cast<std::size_t>(compiled),
              "Each enabled macro evaluates its logger and message once");

    logger.set_level(Level::OFF);
    QZLOG_ERROR(get_logger(), ++calls);
    QZLOG_ERROR_LAZY(get_logger(), [&](std::ostream&) { ++calls; });
    int factories = 0;
    auto lazy = [&](std::ostream&) { ++calls; };
    auto make_writer = [&]() -> decltype(lazy) {
        ++factories;
        return lazy;
    };
    QZLOG_ERROR_LAZY(get_logger(), make_writer());
    assertion(factories == 0,
              "Filtered lazy macros must skip writer factories");
    assertion(calls == compiled,
              "Filtered macros must skip argument evaluation");

#if QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_ERROR
    logger.set_level(Level::TRACE);
    const int line = __LINE__ + 1;
    QZLOG_ERROR(logger, "source");
    assertion(result.source.line == line &&
                  std::string(result.source.file) == __FILE__ &&
                  std::string(result.source.function) == __func__ &&
                  result.level == Level::ERR,
              "Capture the caller's location and severity");
    QZLOG_ERROR_LAZY(logger, [&](std::ostream& out) {
        for (int i = 0; i < 3; ++i) { qzlog::append(out, i); }
    });
    assertion(result.messages.back() == "012",
              "Lazy macros support whole dumps");
    bool else_taken = false;
    if (false)
        QZLOG_ERROR(logger, "unreachable");
    else
        else_taken = true;
    assertion(else_taken, "Macros must behave as single statements");

    const auto before = result.messages.size();
    auto fail = []() -> int { throw std::runtime_error("argument failure"); };
    QZLOG_ERROR(logger, fail());
    auto bad_logger = []() -> qzlog::Logger& {
        throw std::runtime_error("logger lookup failure");
    };
    QZLOG_ERROR(bad_logger(), "unreachable");
    assertion(result.messages.size() == before,
              "Contain argument and logger lookup exceptions");
#endif

#if QZLOG_COMPILED_LEVEL > QZLOG_LEVEL_TRACE
    QZLOG_TRACE(unknown_logger(), unknown_message());
    QZLOG_TRACE_LAZY(unknown_logger(), unknown_writer());
#endif
#if QZLOG_COMPILED_LEVEL > QZLOG_LEVEL_DEBUG
    QZLOG_DEBUG(unknown_logger(), unknown_message());
    QZLOG_DEBUG_LAZY(unknown_logger(), unknown_writer());
#endif
#if QZLOG_COMPILED_LEVEL > QZLOG_LEVEL_INFO
    QZLOG_INFO(unknown_logger(), unknown_message());
    QZLOG_INFO_LAZY(unknown_logger(), unknown_writer());
#endif
#if QZLOG_COMPILED_LEVEL > QZLOG_LEVEL_WARN
    QZLOG_WARN(unknown_logger(), unknown_message());
    QZLOG_WARN_LAZY(unknown_logger(), unknown_writer());
#endif
#if QZLOG_COMPILED_LEVEL > QZLOG_LEVEL_ERROR
    QZLOG_ERROR(unknown_logger(), unknown_message());
    QZLOG_ERROR_LAZY(unknown_logger(), unknown_writer());
#endif
}

void check_failures(Assertion& assertion) {
    Capture result;
    qzlog::Logger logger(Level::INFO, capture, &result);
    assertion(!logger.log(
                  Level::INFO, {},
                  [](std::ostream& out) { qzlog::append(out, BadStream{}); }) &&
                  result.messages.empty(),
              "A failed stream must not submit a partial record");
    assertion(!logger.log(Level::INFO, {},
                          [](std::ostream& out) {
                              out << "partial";
                              try {
                                  out << BadStream{};
                              } catch (...) {}
                          }) &&
                  result.messages.empty(),
              "Check stream state even when a writer catches its failure");
    assertion(!logger.log(Level::INFO, {},
                          [](std::ostream& out) {
                              out.exceptions(std::ios_base::goodbit);
                              out << "partial" << BadStream{};
                          }) &&
                  result.messages.empty(),
              "Check stream state when a writer disables exceptions");
    logger.set_sink([](const qzlog::Record&, void*) -> bool {
        throw std::runtime_error("sink failure");
    });
    assertion(!logger.write(Level::INFO, {}, "x", 1),
              "Contain sink exceptions");
    logger.set_sink([](const qzlog::Record&, void*) { return false; });
    assertion(!logger.write(Level::INFO, {}, "x", 1), "Report sink failure");

    struct Recursive {
        qzlog::Logger* logger;
        int calls;
        bool suppressed;
    } recursion{&logger, 0, false};
    logger.set_sink(
        [](const qzlog::Record&, void* ptr) {
            auto& state = *static_cast<Recursive*>(ptr);
            state.suppressed = !other_log(*state.logger, state.calls);
            return true;
        },
        &recursion);
    assertion(logger.write(Level::INFO, {}, "x", 1) && recursion.suppressed &&
                  recursion.calls == 0,
              "Suppress recursive sinks across translation units");
    logger.set_sink(capture, &result);
    int nested_calls = 0;
    assertion(logger.log(Level::INFO, {},
                         [&](std::ostream& out) {
                             other_log(qzlog::default_logger(), nested_calls);
                             out << "outer";
                         }) &&
                  nested_calls == 0,
              "Suppress recursion during formatting, including other loggers");
    assertion(logger.write(Level::INFO, {}, "recovered", 9),
              "Failures and recursive calls must leave the logger usable");
}

void check_threads(Assertion& assertion) {
    Capture result;
    qzlog::Logger logger(Level::INFO, capture, &result);
    std::vector<std::thread> threads;
    for (int t = 0; t < 8; ++t) {
        threads.emplace_back([&, t] {
            for (int i = 0; i < 100; ++i) {
                logger.log(Level::INFO, {}, [&](std::ostream& out) {
                    qzlog::append(out, t, ':', i);
                });
            }
        });
    }
    for (auto& thread : threads) { thread.join(); }
    std::set<std::string> unique(result.messages.begin(),
                                 result.messages.end());
    assertion(result.serialized && result.messages.size() == 800 &&
                  unique.size() == 800,
              "Concurrent writers must emit intact, serialized records");
    std::thread levels([&] {
        for (int i = 0; i < 1000; ++i) {
            logger.set_level(i % 2 ? Level::INFO : Level::OFF);
        }
    });
    for (int i = 0; i < 1000; ++i) { logger.write(Level::INFO, {}, "x", 1); }
    levels.join();
    logger.set_level(Level::OFF);
    assertion(!logger.enabled(Level::ERR), "Level changes remain usable");
}

void check_file(Assertion& assertion) {
    auto* file = std::tmpfile();
    assertion(file != nullptr, "Create an output file");
    if (!file) { return; }
    {
        qzlog::Logger logger(Level::INFO, qzlog::file_sink, file);
        assertion(logger.write(Level::INFO, {}, "first", 5) &&
                      logger.write(Level::ERR, {}, "second\n", 7),
                  "File sink reports accepted writes");
    }
    std::rewind(file);
    char buffer[128]{};
    const auto size = std::fread(buffer, 1, sizeof(buffer), file);
    assertion(std::string(buffer, size) == "[INFO] first\n[ERROR] second\n",
              "File sink adds one final newline and leaves the file open");
    std::fclose(file);
}

}  // namespace

int main() {
    Assertion assertion;
    check_api(assertion);
    check_macros(assertion);
    check_failures(assertion);
    check_threads(assertion);
    check_file(assertion);
    qzlog::default_logger().set_level(Level::INFO);
    late_log.armed = true;
    return assertion.status();
}
