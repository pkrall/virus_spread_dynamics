#include "CellStatePropagation.h"

#include <algorithm>
#include <random>
#include <stdexcept>
#include <utility>

#include "../model/Cell.h"


namespace services
{

    namespace {

        std::mt19937_64 make_rng(std::uint64_t seed, std::size_t index)
        {
            // seed_seq mixes base seed and thread index; fully specified by the
            // standard, so the same (seed, index) gives the same sequence everywhere
            std::seed_seq seq{ static_cast<std::uint32_t>(seed),
                               static_cast<std::uint32_t>(seed >> 32),
                               static_cast<std::uint32_t>(index) };
            return std::mt19937_64(seq);
        }

    } // namespace

    // -----------------------------------------------------------------------
    // Thread (private to CellStatePropagation)
    // Thread k of a pool of size n handles the cells k, k+n, k+2n, ...
    // Each thread is supposed to propagare either exposure or state transition as
    // a function of steps since exposure to a block of cells. Different threads handle 
    // disjoint blocks of cells.
    // -----------------------------------------------------------------------
    class CellStatePropagationThread::Thread
    {
    public:
        Thread(CellStatePropagationThread& pool, std::size_t index, std::size_t stride, std::uint64_t seed)
            : index(index)
            , stride(stride)
            , rng(make_rng(seed, index))
            , thread(&CellStatePropagationThread::work, &pool, std::ref(*this))
        {}

        Thread(const Thread&) = delete;
        Thread& operator=(const Thread&) = delete;

        void join()
        {
            if (thread.joinable())
                thread.join();
        }

        void proceed(std::vector<model::Cell*>* cells, int step)
        {
            for (std::size_t i = index; i < cells->size(); i += stride)
                proceed_cell(*(*cells)[i], step);
        }

        void expose(std::vector<model::Cell*>* cells, int step)
        {
            for (std::size_t i = index; i < cells->size(); i += stride)
                expose_cell(*(*cells)[i], step);
        }

    private:
        void proceed_cell(model::Cell& cell, int step)
        {
            // TODO: state transition of one cell (random01() available)
            (void)cell; (void)step;
        }

        void expose_cell(model::Cell& cell, int step)
        {
            // TODO: exposure of one cell (random01() available)
            (void)cell; (void)step;
        }

        // Uniform random number in [0.0, 1.0); 53 random bits -> identical
        // values on every platform/compiler.
        double random01() noexcept { return static_cast<double>(rng() >> 11) * 0x1.0p-53; }

        const std::size_t index;
        const std::size_t stride;   // = pool size
        std::mt19937_64   rng;
        std::thread       thread;   // declared last: starts after the rest is initialised
    };

    // -----------------------------------------------------------------------
    // CellStatePropagation
    // this technically is a thread pool starting CellStatePropagationThreads 
    // to propagate exposure or proceeding in time through Cell sets
    // -----------------------------------------------------------------------
    CellStatePropagationThread::CellStatePropagationThread(std::size_t threads, std::uint64_t seed)
        : count_(std::max<std::size_t>(threads, 1))   // hardware_concurrency() may return 0
    {
        threads_.reserve(count_);
        for (std::size_t k = 0; k < count_; ++k)
            threads_.push_back(std::make_unique<Thread>(*this, k, count_, seed));
    }

    CellStatePropagationThread::~CellStatePropagationThread()
    {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stop_ = true;
        }
        start_cv_.notify_all();
        for (auto& t : threads_)
            t->join();
    }

    void CellStatePropagationThread::proceed(std::vector<model::Cell*>* cells, int step)
    {
        run([](Thread& t, std::vector<model::Cell*>* c, int s) { t.proceed(c, s); }, cells, step);
    }

    void CellStatePropagationThread::expose(std::vector<model::Cell*>* cells, int step)
    {
        run([](Thread& t, std::vector<model::Cell*>* c, int s) { t.expose(c, s); }, cells, step);
    }

    void CellStatePropagationThread::run(Job job, std::vector<model::Cell*>* cells, int step)
    {
        if (cells == nullptr)
            throw std::invalid_argument("CellStateTransitionThreadPool: cells is nullptr");

        std::unique_lock<std::mutex> lock(mutex_);
        job_ = job;
        cells_ = cells;
        step_ = step;
        running_ = count_;
        error_ = nullptr;
        ++generation_;
        start_cv_.notify_all();

        done_cv_.wait(lock, [this] { return running_ == 0; });
        job_ = nullptr;
        cells_ = nullptr;

        if (error_) {
            std::exception_ptr e = std::exchange(error_, nullptr);
            lock.unlock();
            std::rethrow_exception(e);
        }
    }

    void CellStatePropagationThread::work(Thread& thread)
    {
        std::uint64_t seen = 0;
        for (;;) {
            Job job;
            std::vector<model::Cell*>* cells;
            int step;
            {
                std::unique_lock<std::mutex> lock(mutex_);
                start_cv_.wait(lock, [&] { return stop_ || generation_ != seen; });
                if (stop_)
                    return;
                seen = generation_;
                job = job_;
                cells = cells_;
                step = step_;
            }

            std::exception_ptr error;
            try {
                job(thread, cells, step);
            }
            catch (...) {
                error = std::current_exception();
            }

            std::lock_guard<std::mutex> lock(mutex_);
            if (error && !error_)
                error_ = error;          // keep the first exception
            if (--running_ == 0)
                done_cv_.notify_one();
        }
    }

} // namespace services
