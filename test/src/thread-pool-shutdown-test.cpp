#include "bsintp/DedicatedThreadPool.hpp"

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <future>
#include <string>

namespace {

// Registered before the pool, so verification runs after its destructor.
struct ShutdownCheck {
    std::atomic<bool> exiting{false};
    std::atomic<bool> completed{false};
    std::atomic<int> queued_completed{0};
    bool saw_statistics = false;
    bool joined_before_statistics = true;

    ~ShutdownCheck() {
        intp::logger().set_sink(nullptr);
        if (!completed || queued_completed != 32 || !saw_statistics ||
            !joined_before_statistics) {
            std::abort();
        }
    }
} check;

void begin_exit() {
    check.exiting = true;
}

bool capture(const qzlog::Record& record, void*) {
    if (std::string(record.message, record.size).find("The thread pool has") !=
        std::string::npos) {
        check.saw_statistics = true;
        check.joined_before_statistics = check.completed.load();
    }
    return true;
}

}  // namespace

int main() {
    intp::logger().set_sink(capture);
    auto& pool = intp::DedicatedThreadPool<void>::get_instance(1);
    std::promise<void> started;
    auto ready = started.get_future();
    pool.queue_task([&] {
        started.set_value();
        while (!check.exiting) { std::this_thread::yield(); }
        // Keep an accepted task active while static destruction starts.
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
        check.completed = true;
    });
    ready.get();
    for (int i = 0; i < 32; ++i) {
        pool.queue_task([] { ++check.queued_completed; });
    }
    // Registered after the pool, so the task can finish during shutdown.
    if (std::atexit(begin_exit) != 0) { std::abort(); }
}
