#ifndef INTP_TEST_LOGGER_CONFIG
#define INTP_TEST_LOGGER_CONFIG

// Isolate each mode from the test directory's Debug/Release definitions.
#undef INTP_DEBUG
#undef INTP_TRACE
#undef INTP_ENABLE_ASSERT
#if defined(INTP_LOG_TEST_DEBUG)
#define INTP_DEBUG
#elif defined(INTP_LOG_TEST_TRACE)
#define INTP_TRACE
#elif !defined(INTP_LOG_TEST_DISABLED)
#error "Select a library logging test mode"
#endif

#endif
