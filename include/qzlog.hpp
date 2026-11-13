// qzlog: a standalone C++11 logger. Include this file normally for inline use.
// For separate compilation, define QZLOG_SEPARATE_COMPILATION in every source
// file and QZLOG_IMPLEMENTATION in exactly one before including this header.
// See docs/qzlog.md for configuration, sink lifetime, and failure contracts.
#ifndef QZLOG_HEADER
#define QZLOG_HEADER

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdio>
#include <mutex>
#include <ostream>
#include <sstream>
#include <string>
#include <utility>

#define QZLOG_LEVEL_TRACE 0
#define QZLOG_LEVEL_DEBUG 1
#define QZLOG_LEVEL_INFO 2
#define QZLOG_LEVEL_WARN 3
#define QZLOG_LEVEL_ERROR 4
#define QZLOG_LEVEL_OFF 5

#ifndef QZLOG_COMPILED_LEVEL
#define QZLOG_COMPILED_LEVEL QZLOG_LEVEL_TRACE
#endif
#if QZLOG_COMPILED_LEVEL < QZLOG_LEVEL_TRACE || \
    QZLOG_COMPILED_LEVEL > QZLOG_LEVEL_OFF
#error "QZLOG_COMPILED_LEVEL must be a QZLOG_LEVEL_* constant"
#endif

namespace qzlog {

enum class Level {
    TRACE = QZLOG_LEVEL_TRACE,
    DEBUG = QZLOG_LEVEL_DEBUG,
    INFO = QZLOG_LEVEL_INFO,
    WARN = QZLOG_LEVEL_WARN,
    ERR = QZLOG_LEVEL_ERROR,
    OFF = QZLOG_LEVEL_OFF
};

struct Source {
    const char* file;
    const char* function;
    int line;
};

// The sink borrows these fields only for the duration of its call.
struct Record {
    Level level;
    Source source;
    const char* message;
    std::size_t size;
};

using Sink = bool (*)(const Record& record, void* context);

// context is a borrowed FILE*, or nullptr for stderr. Writes one whole record
// with a severity prefix and a final newline. Does not flush or close the file.
bool file_sink(const Record& record, void* context);
const char* level_name(Level level) noexcept;

namespace detail {

// Shared across loggers and translation units, but local to the calling thread.
bool& logging_active() noexcept;

class LoggingGuard {
   public:
    LoggingGuard() noexcept : entered_(!logging_active()) {
        if (entered_) { logging_active() = true; }
    }
    ~LoggingGuard() {
        if (entered_) { logging_active() = false; }
    }
    LoggingGuard(const LoggingGuard&) = delete;
    LoggingGuard& operator=(const LoggingGuard&) = delete;
    bool entered() const noexcept { return entered_; }

   private:
    bool entered_;
};

}  // namespace detail

// Insert in argument order, adding no separators. Argument expressions follow
// the language's usual evaluation-order rules; do not rely on side effects.
template <typename... Args>
void append(std::ostream& out, Args&&... args) {
    static_cast<void>(std::array<std::nullptr_t, sizeof...(Args)>{
        {(static_cast<void>(out << std::forward<Args>(args)), nullptr)...}});
}

class Logger {
   public:
    explicit Logger(Level level = Level::INFO,
                    Sink sink = nullptr,
                    void* context = nullptr);
    Logger(const Logger&) = delete;
    Logger& operator=(const Logger&) = delete;

    void set_level(Level level) noexcept;
    Level level() const noexcept;
    bool enabled(Level level) const noexcept;

    // Call only while no logging calls are active. nullptr restores stderr.
    // The caller keeps context alive until all calls using this sink finish.
    void set_sink(Sink sink, void* context = nullptr) noexcept;

    // true means the sink reported success. false means filtered, recursive,
    // invalid input, or failed formatting/output. These operations never throw.
    bool write(Level level,
               Source source,
               const char* message,
               std::size_t size) noexcept;

    template <typename Writer>
    bool log(Level level, Source source, Writer&& writer) noexcept {
        if (!enabled(level)) { return false; }
        detail::LoggingGuard guard;
        if (!guard.entered()) { return false; }
        try {
            std::ostringstream out;
            out.exceptions(std::ios_base::badbit | std::ios_base::failbit);
            std::forward<Writer>(writer)(out);
            if (!out) { return false; }
            const auto message = out.str();
            return emit_({level, source, message.data(), message.size()});
        } catch (...) { return false; }
    }

   private:
    bool emit_(const Record& record);

    std::atomic<Level> level_;
    Sink sink_;
    void* context_;
    std::mutex sink_mutex_;
};

// Intentionally retained until process exit so static destructors can log.
Logger& default_logger();

}  // namespace qzlog

// Keep logger lookup and message evaluation within the failure boundary.
#define QZLOG_DETAIL_LAZY(logger, severity, ...)                         \
    do {                                                                 \
        try {                                                            \
            static_cast<void>((logger).log(                              \
                severity, {__FILE__, __func__, __LINE__}, __VA_ARGS__)); \
        } catch (...) {}                                                 \
    } while (false)

#define QZLOG_DETAIL_LOG(logger, severity, ...)                               \
    QZLOG_DETAIL_LAZY(logger, severity,                                       \
                      [&](std::ostream& qzlog_detail_stream_) {               \
                          ::qzlog::append(qzlog_detail_stream_, __VA_ARGS__); \
                      })

// Defer construction of an explicitly supplied writer as well as its body.
#define QZLOG_DETAIL_WRITER(logger, severity, ...)              \
    QZLOG_DETAIL_LAZY(logger, severity,                         \
                      [&](std::ostream& qzlog_detail_stream_) { \
                          (__VA_ARGS__)(qzlog_detail_stream_);  \
                      })

#if QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_TRACE
#define QZLOG_TRACE(logger, ...) \
    QZLOG_DETAIL_LOG(logger, ::qzlog::Level::TRACE, __VA_ARGS__)
#define QZLOG_TRACE_LAZY(logger, ...) \
    QZLOG_DETAIL_WRITER(logger, ::qzlog::Level::TRACE, __VA_ARGS__)
#else
#define QZLOG_TRACE(...) \
    do {                 \
    } while (false)
#define QZLOG_TRACE_LAZY(...) \
    do {                      \
    } while (false)
#endif

#if QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_DEBUG
#define QZLOG_DEBUG(logger, ...) \
    QZLOG_DETAIL_LOG(logger, ::qzlog::Level::DEBUG, __VA_ARGS__)
#define QZLOG_DEBUG_LAZY(logger, ...) \
    QZLOG_DETAIL_WRITER(logger, ::qzlog::Level::DEBUG, __VA_ARGS__)
#else
#define QZLOG_DEBUG(...) \
    do {                 \
    } while (false)
#define QZLOG_DEBUG_LAZY(...) \
    do {                      \
    } while (false)
#endif

#if QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_INFO
#define QZLOG_INFO(logger, ...) \
    QZLOG_DETAIL_LOG(logger, ::qzlog::Level::INFO, __VA_ARGS__)
#define QZLOG_INFO_LAZY(logger, ...) \
    QZLOG_DETAIL_WRITER(logger, ::qzlog::Level::INFO, __VA_ARGS__)
#else
#define QZLOG_INFO(...) \
    do {                \
    } while (false)
#define QZLOG_INFO_LAZY(...) \
    do {                     \
    } while (false)
#endif

#if QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_WARN
#define QZLOG_WARN(logger, ...) \
    QZLOG_DETAIL_LOG(logger, ::qzlog::Level::WARN, __VA_ARGS__)
#define QZLOG_WARN_LAZY(logger, ...) \
    QZLOG_DETAIL_WRITER(logger, ::qzlog::Level::WARN, __VA_ARGS__)
#else
#define QZLOG_WARN(...) \
    do {                \
    } while (false)
#define QZLOG_WARN_LAZY(...) \
    do {                     \
    } while (false)
#endif

#if QZLOG_COMPILED_LEVEL <= QZLOG_LEVEL_ERROR
#define QZLOG_ERROR(logger, ...) \
    QZLOG_DETAIL_LOG(logger, ::qzlog::Level::ERR, __VA_ARGS__)
#define QZLOG_ERROR_LAZY(logger, ...) \
    QZLOG_DETAIL_WRITER(logger, ::qzlog::Level::ERR, __VA_ARGS__)
#else
#define QZLOG_ERROR(...) \
    do {                 \
    } while (false)
#define QZLOG_ERROR_LAZY(...) \
    do {                      \
    } while (false)
#endif

#endif  // QZLOG_HEADER

// Outside the declaration guard to allow declaration-first inclusion followed
// by a second include with QZLOG_IMPLEMENTATION in the implementation source.
#if defined(QZLOG_IMPLEMENTATION) && !defined(QZLOG_SEPARATE_COMPILATION)
#error "QZLOG_IMPLEMENTATION requires QZLOG_SEPARATE_COMPILATION"
#endif

#if !defined(QZLOG_SEPARATE_COMPILATION) || defined(QZLOG_IMPLEMENTATION)
#ifndef QZLOG_IMPLEMENTATION_INCLUDED
#define QZLOG_IMPLEMENTATION_INCLUDED

#ifdef QZLOG_SEPARATE_COMPILATION
#define QZLOG_DETAIL_DEF
#else
#define QZLOG_DETAIL_DEF inline
#endif

namespace qzlog {

QZLOG_DETAIL_DEF const char* level_name(Level level) noexcept {
    switch (level) {
        case Level::TRACE:
            return "TRACE";
        case Level::DEBUG:
            return "DEBUG";
        case Level::INFO:
            return "INFO";
        case Level::WARN:
            return "WARN";
        case Level::ERR:
            return "ERROR";
        case Level::OFF:
            return "OFF";
    }
    return "UNKNOWN";
}

QZLOG_DETAIL_DEF bool file_sink(const Record& record, void* context) {
    if (!record.message && record.size != 0) { return false; }
    auto* file = context ? static_cast<std::FILE*>(context) : stderr;
    std::string text("[");
    text += level_name(record.level);
    text += "] ";
    if (record.size != 0) { text.append(record.message, record.size); }
    if (text.back() != '\n') { text += '\n'; }
    return std::fwrite(text.data(), 1, text.size(), file) == text.size();
}

namespace detail {

QZLOG_DETAIL_DEF bool& logging_active() noexcept {
    static thread_local bool active = false;
    return active;
}

}  // namespace detail

QZLOG_DETAIL_DEF Logger::Logger(Level level, Sink sink, void* context)
    : level_(level),
      sink_(sink ? sink : file_sink),
      context_(sink ? context : nullptr) {}

QZLOG_DETAIL_DEF void Logger::set_level(Level level) noexcept {
    level_.store(level, std::memory_order_relaxed);
}

QZLOG_DETAIL_DEF Level Logger::level() const noexcept {
    return level_.load(std::memory_order_relaxed);
}

QZLOG_DETAIL_DEF bool Logger::enabled(Level level) const noexcept {
    return level >= Level::TRACE && level < Level::OFF &&
           level >= this->level();
}

QZLOG_DETAIL_DEF void Logger::set_sink(Sink sink, void* context) noexcept {
    sink_ = sink ? sink : file_sink;
    context_ = sink ? context : nullptr;
}

QZLOG_DETAIL_DEF bool Logger::emit_(const Record& record) {
    std::lock_guard<std::mutex> lock(sink_mutex_);
    return sink_(record, context_);
}

QZLOG_DETAIL_DEF bool Logger::write(Level level,
                                    Source source,
                                    const char* message,
                                    std::size_t size) noexcept {
    if (!enabled(level) || (!message && size != 0)) { return false; }
    detail::LoggingGuard guard;
    if (!guard.entered()) { return false; }
    try {
        return emit_({level, source, message, size});
    } catch (...) { return false; }
}

QZLOG_DETAIL_DEF Logger& default_logger() {
    static auto* logger = new Logger;
    return *logger;
}

}  // namespace qzlog

#undef QZLOG_DETAIL_DEF
#endif  // QZLOG_IMPLEMENTATION_INCLUDED
#endif  // Inline or implementation mode

/*
The MIT License (MIT)
Copyright © 2022 <copyright Zhong Qi>

Permission is hereby granted, free of charge, to any person obtaining a copy of
this software and associated documentation files (the “Software”), to deal in
the Software without restriction, including without limitation the rights to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of
the Software, and to permit persons to whom the Software is furnished to do so,
subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED “AS IS”, WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS
FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER
IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
*/
