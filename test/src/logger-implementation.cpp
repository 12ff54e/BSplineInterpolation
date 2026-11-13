// Also exercise including declarations before requesting the implementation.
#include <qzlog.hpp>
#ifdef QZLOG_SEPARATE_COMPILATION
#define QZLOG_IMPLEMENTATION
#include <qzlog.hpp>
#endif
