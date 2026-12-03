#ifndef INTP_LOG_HEADER
#define INTP_LOG_HEADER

#include "../qzlog.hpp"
#include "Assert.hpp"

namespace intp {

// A separate library logger lets applications route spline diagnostics without
// changing other users of qzlog. Retain it for thread-pool shutdown logging.
inline qzlog::Logger& logger() {
#ifdef INTP_TRACE
    constexpr auto level = qzlog::Level::TRACE;
#elif defined(INTP_DEBUG)
    constexpr auto level = qzlog::Level::DEBUG;
#else
    constexpr auto level = qzlog::Level::INFO;
#endif
    static auto* instance = new qzlog::Logger(level);
    return *instance;
}

}  // namespace intp

#ifdef INTP_TRACE
#define INTP_LOG_TRACE(...) QZLOG_TRACE(::intp::logger(), __VA_ARGS__)
#define INTP_LOG_TRACE_LAZY(...) QZLOG_TRACE_LAZY(::intp::logger(), __VA_ARGS__)
#else
#define INTP_LOG_TRACE(...) \
    do {                    \
    } while (false)
#define INTP_LOG_TRACE_LAZY(...) \
    do {                         \
    } while (false)
#endif

#ifdef INTP_DEBUG
#define INTP_LOG_DEBUG(...) QZLOG_DEBUG(::intp::logger(), __VA_ARGS__)
#define INTP_LOG_DEBUG_LAZY(...) QZLOG_DEBUG_LAZY(::intp::logger(), __VA_ARGS__)
#else
#define INTP_LOG_DEBUG(...) \
    do {                    \
    } while (false)
#define INTP_LOG_DEBUG_LAZY(...) \
    do {                         \
    } while (false)
#endif

#define INTP_LOG_INFO(...) QZLOG_INFO(::intp::logger(), __VA_ARGS__)
#define INTP_LOG_INFO_LAZY(...) QZLOG_INFO_LAZY(::intp::logger(), __VA_ARGS__)
#define INTP_LOG_WARN(...) QZLOG_WARN(::intp::logger(), __VA_ARGS__)
#define INTP_LOG_WARN_LAZY(...) QZLOG_WARN_LAZY(::intp::logger(), __VA_ARGS__)
#define INTP_LOG_ERROR(...) QZLOG_ERROR(::intp::logger(), __VA_ARGS__)
#define INTP_LOG_ERROR_LAZY(...) QZLOG_ERROR_LAZY(::intp::logger(), __VA_ARGS__)

#endif  // INTP_LOG_HEADER
