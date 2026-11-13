#include "LoggerConfig.hpp"
#include "bsintp/DedicatedThreadPool.hpp"

qzlog::Logger& other_library_logger() {
    return intp::logger();
}

void other_library_log(int& calls) {
    INTP_LOG_DEBUG("other source ", ++calls);
}
