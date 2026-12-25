#pragma once
#include <pthread.h>
#include <functional>
#include <memory>
#include <system_error>

namespace tandemtwister {

// like std::thread, but with 8 MB of stack on every system. macOS gives new threads only 512 KB, this is not enough to decode CRAM files (htslib)
class BigStackThread {
public:
    explicit BigStackThread(std::function<void()> work) {
        auto task = std::make_unique<std::function<void()>>(std::move(work));
        pthread_attr_t attributes;
        pthread_attr_init(&attributes);
        pthread_attr_setstacksize(&attributes, 8 * 1024 * 1024);
        const int error = pthread_create(&thread_, &attributes, [](void* argument) -> void* {
            std::unique_ptr<std::function<void()>> todo(static_cast<std::function<void()>*>(argument));
            (*todo)();
            return nullptr;
        }, task.get());
        pthread_attr_destroy(&attributes);
        if (error != 0) {
            throw std::system_error(error, std::generic_category(), "could not start a thread");
        }
        task.release();
    }
    void join() { pthread_join(thread_, nullptr); }

private:
    pthread_t thread_;
};

} // namespace tandemtwister
