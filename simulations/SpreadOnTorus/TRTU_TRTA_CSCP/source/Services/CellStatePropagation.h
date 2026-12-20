#pragma once

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

namespace model { class Cell; }

namespace services
{

    // CellStateTransitionThreadPool: fixed number of threads that stay alive for the whole run.
    //
    // proceed(cells, step) / expose(cells, step) let every thread work through its
    // share of *cells and return when all threads have finished (the "join" of a step).
    //  - thread k takes the cells k, k+n, k+2n, ... (n = size()); with the same
    //    thread count and seed every cell gets the same random numbers in every run;
    //  - *cells must not change while a call is running; between calls it may;
    //  - an exception thrown on a thread is rethrown by proceed()/expose();
    //  - call proceed()/expose() from one thread only (e.g. the simulation loop).
    class CellStatePropagationThread
    {
    public:
        explicit CellStatePropagationThread(std::size_t threads = std::thread::hardware_concurrency(),
                                               std::uint64_t seed = 0);
        ~CellStatePropagationThread();

        CellStatePropagationThread(const CellStatePropagationThread&) = delete;
        CellStatePropagationThread& operator=(const CellStatePropagationThread&) = delete;

        std::size_t size() const noexcept { return count_; }

        // state transition of all cells
        void proceed(std::vector<model::Cell*>* cells, int step);

        // exposure of all cells
        void expose(std::vector<model::Cell*>* cells, int step);

    private:
        class Thread;   // one pool thread with its own RNG; defined in the .cpp only

        // what a thread does with its share of the cells in the current call
        using Job = void (*)(Thread&, std::vector<model::Cell*>*, int);

        void run(Job job, std::vector<model::Cell*>* cells, int step);
        void work(Thread& thread);   // thread loop

        const std::size_t count_;

        std::mutex                 mutex_;
        std::condition_variable    start_cv_;
        std::condition_variable    done_cv_;
        std::uint64_t              generation_ = 0;   // incremented per call
        std::size_t                running_ = 0;      // threads still busy with the call
        bool                       stop_ = false;
        Job                        job_ = nullptr;
        std::vector<model::Cell*>* cells_ = nullptr;
        int                        step_ = 0;
        std::exception_ptr         error_;

        std::vector<std::unique_ptr<Thread>> threads_;   // last: threads start after the rest
    };

} // namespace services
