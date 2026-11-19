#ifndef INTP_TEST_TIMER
#define INTP_TEST_TIMER

#include <chrono>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

class Timer {
   public:
    static Timer& get_timer();
    void start(std::string func_name);
    void pause_and_start(std::string func_name);
    void pause();
    void pause(std::string func_name);
    void reset();
    void print() const;

    std::chrono::high_resolution_clock::duration get_duration(
        std::string) const;

   private:
    Timer() = default;
    Timer(const Timer&) = delete;
    Timer(Timer&&) = delete;
    Timer& operator=(const Timer&) = delete;
    Timer& operator=(Timer&&) = delete;

    struct Interval {
        std::chrono::steady_clock::duration elapsed{};
        std::chrono::steady_clock::time_point started{};
        bool running = false;
    };
    void pause(Interval& interval);

    std::vector<std::string> entries;
    std::unordered_map<std::string, Interval> time_consuming;
    Interval* current = nullptr;  // Map element addresses survive rehashing.
};

#endif  // INTP_TEST_TIMER
