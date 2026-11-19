#include "Timer.h"
#include "Assertion.hpp"

#include <chrono>
#include <thread>

int main() {
    Assertion assertion;
    auto& timer = Timer::get_timer();
    timer.reset();
    timer.pause();
    timer.pause_and_start("outer");
    timer.start("inner");
    const auto wait = std::chrono::milliseconds(2);
    std::this_thread::sleep_for(wait);
    // Selecting a running interval leaves its start time intact.
    timer.start("outer");
    timer.pause();
    const auto outer = timer.get_duration("outer");
    assertion(outer >= wait, "A repeated start keeps the running interval");
    timer.pause("outer");
    timer.pause();
    assertion(timer.get_duration("outer") == outer,
              "Pausing a stopped interval credits no extra time");
    timer.pause("inner");
    assertion(timer.get_duration("inner") >= wait,
              "Named intervals can run concurrently");
    timer.start("outer");
    std::this_thread::sleep_for(wait);
    timer.pause_and_start("next");
    assertion(timer.get_duration("outer") >= outer + wait,
              "A restarted interval accumulates its new elapsed time");
    timer.reset();
    timer.pause_and_start("after-reset");
    timer.pause();
    assertion(timer.get_duration("outer").count() == 0,
              "Reset discards all prior interval durations");
    return assertion.status();
}
