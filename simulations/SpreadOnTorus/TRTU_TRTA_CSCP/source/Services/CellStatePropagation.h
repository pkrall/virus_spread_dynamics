#pragma once

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <memory>
#include <mutex>
#include <random>
#include <thread>
#include <vector>

namespace model { class Cell; }

namespace services
{
    // RNG: random number generator of one CellStatePropagation thread.
    // Cells receive it as RNG* in proceed()/expose(). Not thread-safe: a cell
    // may use it only during that call (the call runs on the owning thread).
    class RNG
    {
    public:
        RNG(std::uint64_t seed, std::size_t stream);

        RNG(const RNG&) = delete;
        RNG& operator=(const RNG&) = delete;

        // Uniform random number in [0.0, 1.0); 53 random bits -> identical
        // values on every platform/compiler.
        double random01() noexcept { return static_cast<double>(engine() >> 11) * 0x1.0p-53; }

    private:
        std::mt19937_64 engine;
    };

    // CellStatePropagation: thread pool with a fixed number of threads that stay alive for the whole run.
    //
    // proceed(cells, step) / expose(cells, step) call cell->proceed(rng, step) /
    // cell->expose(rng, step) for every cell, in parallel, and return when all
    // threads have finished (the "join" of a step). rng is the RNG of the thread
    // that handles the cell.
    //  - thread k takes the cells k, k+n, k+2n, ... (n = size()); with the same
    //    thread count and seed every cell gets the same random numbers in every run;
    //  - *cells must not change while a call is running; between calls it may;
    //  - an exception thrown on a thread is rethrown by proceed()/expose();
    //  - call proceed()/expose() from one thread only (e.g. the simulation loop).
    class CellStatePropagation
    {
    public:
        explicit CellStatePropagation(std::size_t threads = std::thread::hardware_concurrency(),
                                      std::uint64_t seed = 0);
        ~CellStatePropagation();

        CellStatePropagation(const CellStatePropagation&) = delete;
        CellStatePropagation& operator=(const CellStatePropagation&) = delete;

        std::size_t size() const noexcept { return count; }

        // state transition of all cells
        void proceed(std::vector<model::Cell*>* cells, int step);

        // exposure of all cells
        void expose(std::vector<model::Cell*>* cells, int step);

    private:
        class CellStatePropagationThread;   // one pool thread, is-a RNG; defined in the .cpp only

        // what a thread does with its share of the cells in the current call
        using Job = void (*)(CellStatePropagationThread&, std::vector<model::Cell*>*, int);

        void run(Job job, std::vector<model::Cell*>* cells, int step);
        void work(CellStatePropagationThread& thread);   // thread loop

        const std::size_t count;

        std::mutex                 mutex;
        std::condition_variable    start_cv;
        std::condition_variable    done_cv;
        std::uint64_t              generation = 0;   // incremented per call
        std::size_t                running = 0;      // threads still busy with the call
        bool                       stop = false;
        Job                        job = nullptr;
        std::vector<model::Cell*>* cells = nullptr;
        int                        step = 0;
        std::exception_ptr         error;            // first exception of the current call

        std::vector<std::unique_ptr<CellStatePropagationThread>> threads;   // last: threads start after the rest
    };

} // namespace services
