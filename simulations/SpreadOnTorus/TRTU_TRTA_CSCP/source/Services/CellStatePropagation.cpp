#include "CellStatePropagation.h"

#include <algorithm>
#include <stdexcept>
#include <utility>

#include "../model/Cell.h"


namespace services
{

    // -----------------------------------------------------------------------
    // RNG
    // -----------------------------------------------------------------------
    namespace {

        std::mt19937_64 make_engine(std::uint64_t seed, std::size_t stream)
        {
            // seed_seq mixes base seed and stream (= thread index); fully specified by
            // the standard, so the same (seed, stream) gives the same sequence everywhere
            std::seed_seq seq{ static_cast<std::uint32_t>(seed),
                               static_cast<std::uint32_t>(seed >> 32),
                               static_cast<std::uint32_t>(stream) };
            return std::mt19937_64(seq);
        }

    } // namespace

    RNG::RNG(std::uint64_t seed, std::size_t stream)
        : engine(make_engine(seed, stream))
    {}

    // -----------------------------------------------------------------------
    // Thread (private to CellStatePropagation)
    // Thread k of a pool of size n handles the cells k, k+n, k+2n, ...
    // Each thread propagates either exposure or state transition to its share
    // of the cells. Different threads handle disjoint sets of cells.
    // -----------------------------------------------------------------------
    class CellStatePropagation::CellStatePropagationThread : public RNG
    {
    public:
        CellStatePropagationThread(CellStatePropagation& pool, std::size_t index, std::size_t stride, std::uint64_t seed)
            : RNG(seed, index)
            , index(index)
            , stride(stride)
            , thread(&CellStatePropagation::work, &pool, std::ref(*this))
        {}

        CellStatePropagationThread(const CellStatePropagationThread&) = delete;
        CellStatePropagationThread& operator=(const CellStatePropagationThread&) = delete;

        void join()
        {
            if (thread.joinable())
                thread.join();
        }

        void proceed(std::vector<model::Cell*>* cells, int step)
        {
            RNG* rng = this;   // the base class instance handed to the cells
            for (std::size_t i = index; i < cells->size(); i += stride)
                (*cells)[i]->proceed(rng, step);
        }

        void expose(std::vector<model::Cell*>* cells, int step)
        {
            RNG* rng = this;
            for (std::size_t i = index; i < cells->size(); i += stride)
                (*cells)[i]->expose(rng, step);
        }

    private:
        const std::size_t index;
        const std::size_t stride;   // = pool size
        std::thread       thread;   // declared last: starts after the rest (incl. RNG) is initialised
    };

    // -----------------------------------------------------------------------
    // CellStatePropagation
    // technically a thread pool starting CellStatePropagationThreads
    // to propagate exposure or proceeding in time through Cell sets
    // -----------------------------------------------------------------------
    CellStatePropagation::CellStatePropagation(std::size_t pool_size, std::uint64_t seed)
        : count(std::max<std::size_t>(pool_size, 1))   // hardware_concurrency() may return 0
    {
        threads.reserve(count);
        for (std::size_t k = 0; k < count; ++k)
            threads.push_back(std::make_unique<CellStatePropagationThread>(*this, k, count, seed));
    }

    CellStatePropagation::~CellStatePropagation()
    {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stop = true;
        }
        start_cv.notify_all();
        for (auto& t : threads)
            t->join();
    }

    void CellStatePropagation::proceed(std::vector<model::Cell*>* cells, int step)
    {
        run([](CellStatePropagationThread& t, std::vector<model::Cell*>* c, int s) { t.proceed(c, s); }, cells, step);
    }

    void CellStatePropagation::expose(std::vector<model::Cell*>* cells, int step)
    {
        run([](CellStatePropagationThread& t, std::vector<model::Cell*>* c, int s) { t.expose(c, s); }, cells, step);
    }

    void CellStatePropagation::run(Job job, std::vector<model::Cell*>* cells, int step)
    {
        if (cells == nullptr)
            throw std::invalid_argument("CellStatePropagation: cells is nullptr");

        std::unique_lock<std::mutex> lock(mutex);
        this->job = job;
        this->cells = cells;
        this->step = step;
        running = count;
        error = nullptr;
        ++generation;
        start_cv.notify_all();

        done_cv.wait(lock, [this] { return running == 0; });
        this->job = nullptr;
        this->cells = nullptr;

        if (error) {
            std::exception_ptr e = std::exchange(error, nullptr);
            lock.unlock();
            std::rethrow_exception(e);
        }
    }

    void CellStatePropagation::work(CellStatePropagationThread& thread)
    {
        std::uint64_t seen = 0;
        for (;;) {
            Job current_job;
            std::vector<model::Cell*>* current_cells;
            int current_step;
            {
                std::unique_lock<std::mutex> lock(mutex);
                start_cv.wait(lock, [&] { return stop || generation != seen; });
                if (stop)
                    return;
                seen = generation;
                current_job = job;
                current_cells = cells;
                current_step = step;
            }

            std::exception_ptr thread_error;
            try {
                current_job(thread, current_cells, current_step);
            }
            catch (...) {
                thread_error = std::current_exception();
            }

            std::lock_guard<std::mutex> lock(mutex);
            if (thread_error && !error)
                error = thread_error;    // keep the first exception
            if (--running == 0)
                done_cv.notify_one();
        }
    }

} // namespace services
