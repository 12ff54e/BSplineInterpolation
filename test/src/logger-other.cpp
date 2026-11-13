// Windows headers commonly define this object-like macro.
#define ERROR 0
#include <qzlog.hpp>
#if ERROR != 0
#error "The logger must not change the consumer's ERROR macro"
#endif

qzlog::Logger& other_default_logger() {
    return qzlog::default_logger();
}

bool other_log(qzlog::Logger& logger, int& calls) {
    return logger.log(qzlog::Level::INFO, {}, [&](std::ostream& out) {
        ++calls;
        out << "other translation unit";
    });
}
