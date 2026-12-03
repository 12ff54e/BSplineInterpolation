#ifndef INTP_ASSERT_HEADER
#define INTP_ASSERT_HEADER

// Set configuration before the first library include and keep it consistent
// across translation units. These switches test presence, not their values.
#if defined(INTP_TRACE) && !defined(INTP_DEBUG)
#define INTP_DEBUG
#endif

// INTP_ENABLE_ASSERTION is the deprecated 2.x spelling.
#if (defined(INTP_DEBUG) || defined(INTP_ENABLE_ASSERTION)) && \
    !defined(INTP_ENABLE_ASSERT)
#define INTP_ENABLE_ASSERT
#endif

// NDEBUG does not control library assertions. An enabled assertion evaluates
// its condition once and its message only on failure. A disabled assertion
// discards both arguments, so neither may carry required side effects.
#if defined(INTP_ENABLE_ASSERT) && defined(__CUDA_ARCH__)
// Device code cannot throw a host exception. Discard the host-only message
// expression and report a failed kernel at the next CUDA synchronization.
#define INTP_ASSERT(condition, message) \
    do {                                \
        if (!(condition)) { __trap(); } \
    } while (false)
#elif defined(INTP_ENABLE_ASSERT)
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
