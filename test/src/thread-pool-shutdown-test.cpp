#include "bsintp/DedicatedThreadPool.hpp"

#include <chrono>
#include <cstdlib>
#include <future>
#include <sstream>

namespace {

// Registered before the pool, so verification runs after its destructor.
struct ShutdownCheck : std::stringbuf {
    std::atomic<bool> exiting{false};
    std::atomic<bool> completed{false};
    bool saw_statistics = false;
    bool joined_before_statistics = true;
    std::streambuf* original = nullptr;

    std::streamsize xsputn(const char* text, std::streamsize size) override {
        if (std::string(text, static_cast<std::size_t>(size))
                .find("The thread pool has") != std::string::npos) {
            saw_statistics = true;
            joined_before_statistics = completed.load();
        }
        return size;
    }

    ~ShutdownCheck() {
        if (original) { std::cout.rdbuf(original); }
        if (!completed || !saw_statistics || !joined_before_statistics) {
            std::abort();
        }
    }
} check;

void begin_exit() {
    check.exiting = true;
}

}  // namespace

int main() {
    check.original = std::cout.rdbuf(&check);
    auto& pool = intp::DedicatedThreadPool<void>::get_instance(2);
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
    // Registered after the pool, so the task can finish during shutdown.
    if (std::atexit(begin_exit) != 0) { std::abort(); }
}
