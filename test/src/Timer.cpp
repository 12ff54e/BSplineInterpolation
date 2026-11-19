#include "Timer.h"

#include <iomanip>
#include <iostream>

using namespace std::chrono;

void Timer::start(std::string func_name) {
    const auto added = time_consuming.emplace(func_name, Interval{});
    if (added.second) {
        try {
            entries.push_back(std::move(func_name));
        } catch (...) {
            time_consuming.erase(added.first);
            throw;
        }
    }
    current = &added.first->second;
    if (!current->running) {
        current->started = steady_clock::now();
        current->running = true;
    }
}

void Timer::pause_and_start(std::string func_name) {
    pause();
    start(std::move(func_name));
}

void Timer::pause() {
    if (current) { pause(*current); }
}

void Timer::pause(std::string func_name) {
    pause(time_consuming.at(func_name));
}

void Timer::pause(Interval& interval) {
    if (interval.running) {
        interval.elapsed += steady_clock::now() - interval.started;
        interval.running = false;
    }
    if (current == &interval) { current = nullptr; }
}

void Timer::reset() {
    current = nullptr;
    entries.clear();
    time_consuming.clear();
}

void Timer::print() const {
    std::size_t max_length = 0;
    for (auto& name : entries) {
        max_length = max_length < name.size() ? name.size() : max_length;
    }

    std::cout << '+';
    for (std::size_t i = 0; i < max_length + 16; ++i) { std::cout << '-'; }
    std::cout << "+\n"
              << std::left << std::setw(static_cast<int>(max_length + 17))
              << "| Time consumption";
    std::cout << "|\n+";
    for (std::size_t i = 0; i < max_length; ++i) { std::cout << "-"; }
    std::cout << "--+-------------+\n";
    for (const auto& name : entries) {
        auto& time_used = time_consuming.at(name).elapsed;
        std::cout << std::left << "| "
                  << std::setw(static_cast<int>(max_length)) << name << " | "
                  << std::right << std::setw(9)
                  << duration<double, milliseconds::period>(time_used).count()
                  << "ms |\n";
    }
    std::cout << '+';
    for (std::size_t i = 0; i < max_length; ++i) { std::cout << "-"; }
    std::cout << "--+-------------+\n";
}

Timer& Timer::get_timer() {
    static Timer timer{};
    return timer;
}

high_resolution_clock::duration Timer::get_duration(
    std::string func_name) const {
    auto iter = time_consuming.find(func_name);
    return iter == time_consuming.cend()
               ? high_resolution_clock::duration::zero()
               : duration_cast<high_resolution_clock::duration>(
                     iter->second.elapsed);
}
