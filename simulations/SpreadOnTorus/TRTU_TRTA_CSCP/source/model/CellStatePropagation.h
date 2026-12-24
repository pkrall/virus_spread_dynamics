#pragma once

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

namespace services { class RNG; }
namespace model
{
    class Cell;
    // RNG: random number generator of one CellStatePropagation thread.
    // Cells receive it as RNG* in proceed()/expose(). Not thread-safe: a cell
    // may use it only during that call (the call runs on the owning thread).
    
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
    class CellStatePropagationEngine 
    {
    protected:
        explicit CellStatePropagationEngine(std::size_t threads = std::thread::hardware_concurrency(),
                                      std::uint64_t seed = 0);
        ~CellStatePropagationEngine();

        CellStatePropagationEngine(const CellStatePropagationEngine&) = delete;
        CellStatePropagationEngine& operator=(const CellStatePropagationEngine&) = delete;
        void do_proceed(const std::vector<model::Cell*>* cells, int step);
        
    private:
        class CellStatePropagationThread;   // one pool thread, is-a RNG; defined in the .cpp only

        // what a thread does with its share of the cells in the current call
        using Job = void (*)(CellStatePropagationThread&, const std::vector<model::Cell*>*, int);

        void run(Job job, const std::vector<model::Cell*>* cells, int step);
        void work(CellStatePropagationThread& thread);   // thread loop
    public:
        // exposure of all cells
        void expose(const std::vector<model::Cell*>* cells);
        std::size_t size() const noexcept { return count; }
    private:
        const std::size_t count;

        std::mutex                 mutex;
        std::condition_variable    start_cv;
        std::condition_variable    done_cv;
        std::uint64_t              generation = 0;   // incremented per call
        std::size_t                running = 0;      // threads still busy with the call
        bool                       stop = false;
        Job                        job = nullptr;
        const std::vector<model::Cell*>* cells = nullptr;
        int                        step = 0;
        std::exception_ptr         error;            // first exception of the current call

        std::vector<std::unique_ptr<CellStatePropagationThread>> threads;   // last: threads start after the rest
    };
    class CellStatePropagation : public CellStatePropagationEngine
    {
    public:
        explicit CellStatePropagation(std::size_t threads = std::thread::hardware_concurrency(),
            std::uint64_t seed = 0);
        ~CellStatePropagation() = default;
    private:
        friend class Population;
        // state transition of all cells
        void proceed(const std::vector<model::Cell*>* cells, int step);
    };

} // namespace model
