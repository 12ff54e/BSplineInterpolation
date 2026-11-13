#ifndef INTP_TEST_RELERR
#define INTP_TEST_RELERR

#include "bsintp/Log.hpp"

#include <cmath>

#ifdef INTP_DEBUG
#include <iomanip>
#endif

template <typename Func, typename InputIterPt, typename InputIterVal>
double rel_err(const Func& interp,
               std::pair<InputIterPt, InputIterPt> pts,
               std::pair<InputIterVal, InputIterVal> vals) {
    double err{}, l2{};
#ifdef INTP_DEBUG
    INTP_LOG_DEBUG("Spline Value           \tExpected");
    std::size_t idx = 0;
    constexpr std::size_t print_limit = 5;
#endif
    auto pt_it = pts.first;
    auto val_it = vals.first;
    for (; pt_it != pts.second && val_it != vals.second; ++pt_it, ++val_it) {
        double f = interp(*pt_it);
        err += (f - *val_it) * (f - *val_it);
        l2 += (*val_it) * (*val_it);
#ifdef INTP_DEBUG
        if (idx < print_limit) {
            INTP_LOG_DEBUG(std::setprecision(17), std::setw(20), f, ",\t",
                           std::setw(20), *val_it);
        }
#ifndef INTP_TRACE
        ++idx;
#endif
#endif
    }
#ifdef INTP_DEBUG
#ifndef INTP_TRACE
    if (idx > print_limit) {
        INTP_LOG_DEBUG("(and ", idx - print_limit, " more entries ...)");
    }
#endif
#endif

    return std::sqrt(err / l2);
}

#endif
