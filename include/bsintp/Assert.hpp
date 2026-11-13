#ifndef INTP_ASSERT_HEADER
#define INTP_ASSERT_HEADER

// Set configuration before the first library include and keep it consistent
// across translation units. These switches test presence, not their values.
#if defined(INTP_TRACE) && !defined(INTP_DEBUG)
#define INTP_DEBUG
#endif

#if defined(INTP_DEBUG) && !defined(INTP_ENABLE_ASSERT)
#define INTP_ENABLE_ASSERT
#endif

// NDEBUG does not control library assertions. An enabled assertion evaluates
// its condition once and its message only on failure. A disabled assertion
// discards both arguments, so neither may carry required side effects.
#ifdef INTP_ENABLE_ASSERT
#include <stdexcept>

#define INTP_ASSERT(condition, message)                          \
    do {                                                         \
        if (!(condition)) { throw std::runtime_error(message); } \
    } while (false)
#else
#define INTP_ASSERT(condition, message) \
    do {                                \
    } while (false)
#endif

#endif  // INTP_ASSERT_HEADER
