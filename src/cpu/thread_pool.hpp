#pragma once

#include <algorithm>
#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

namespace fhy {

// Synchronous phases, submitted by one caller. Thread 0 is the caller.
class ThreadPool {
    std::vector<std::thread> workers_;
    std::mutex mutex_;
    std::condition_variable ready_, done_;
    std::function<void(int)> job_;
    std::exception_ptr error_;
    std::size_t generation_ = 0;
    int active_ = 0, pending_ = 0;
    bool stop_ = false;

    void run(int tid) {
        try {
            job_(tid);
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex_);
            if (!error_) error_ = std::current_exception();
        }
    }

    void worker(int tid) {
        std::size_t seen = 0;
        std::unique_lock<std::mutex> lock(mutex_);
        for (;;) {
            ready_.wait(lock,[&]{ return stop_ || seen != generation_; });
            if (stop_) return;
            seen = generation_;
            if (tid >= active_) continue;
            lock.unlock();
            run(tid);
            lock.lock();
            if (--pending_ == 0) done_.notify_one();
        }
    }

    void shutdown() {
        if (workers_.empty()) return;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stop_ = true;
        }
        ready_.notify_all();
        for (auto& t : workers_) t.join();
    }

public:
    static int resolve(int requested_threads) {
        if (requested_threads < 0) throw std::invalid_argument("Negative CPU thread count");
        return requested_threads ? requested_threads : int(std::max(1u,std::thread::hardware_concurrency()));
    }

    explicit ThreadPool(int requested_threads) {
        const int n = resolve(requested_threads);
        workers_.reserve(n-1);
        try {
            for (int i=1; i<n; ++i) workers_.emplace_back(&ThreadPool::worker,this,i);
        } catch (...) {
            shutdown();
            throw;
        }
    }

    ~ThreadPool() { shutdown(); }
    int num_threads() const { return 1+int(workers_.size()); }

    // Contiguous chunks let reductions keep partial results in registers.
    template<class Fn>
    void parallel_chunks(int count, Fn&& fn) {
        if (count <= 0) return;
        const int n = std::min(num_threads(),count);
        if (n == 1) {
            fn(0,count,0);
            return;
        }
        std::unique_lock<std::mutex> lock(mutex_);
        job_ = [count,n,&fn](int tid) {
            const int width = count/n, extra = count%n;
            const int begin = tid*width + std::min(tid,extra);
            fn(begin,begin+width+(tid<extra),tid);
        };
        active_ = n;
        pending_ = n-1;
        ++generation_;
        lock.unlock();
        ready_.notify_all();
        run(0);
        lock.lock();
        done_.wait(lock,[&]{ return pending_ == 0; });
        job_ = nullptr;
        if (error_) {
            const auto failure = error_;
            error_ = nullptr;
            std::rethrow_exception(failure);
        }
    }

    template<class Fn>
    void parallel_for(int count, Fn&& fn) {
        if (workers_.empty() || count <= 1) {
            for (int i=0; i<count; ++i) fn(i,0);
            return;
        }
        parallel_chunks(count,[&](int first, int end, int tid) {
            for (int i=first; i<end; ++i) fn(i,tid);
        });
    }
};

} // namespace fhy
