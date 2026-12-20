#include "CellSet.h"

namespace model
{

    CellSet::CellSet()
        : worker(&CellSet::run, this)
    {}

    CellSet::~CellSet()
    {
        stop.store(true, std::memory_order_release);
        pushed.fetch_add(1, std::memory_order_release);   // wake the worker
        pushed.notify_one();
        worker.join();
    }

    void CellSet::add(Cell* cell) { push(cell, true); }
    void CellSet::remove(Cell* cell) { push(cell, false); }

    void CellSet::push(Cell* cell, bool add)
    {
        Request* r = new Request{ cell, add, head.load(std::memory_order_relaxed) };

        // lock-free: prepend to the list; on conflict r->next is refreshed and we retry
        while (!head.compare_exchange_weak(r->next, r,
            std::memory_order_release,
            std::memory_order_relaxed))
        {
        }

        pushed.fetch_add(1, std::memory_order_release);
        pushed.notify_one();
    }

    void CellSet::wait_until_processed() const
    {
        const std::uint64_t target = pushed.load(std::memory_order_acquire);
        std::uint64_t done = processed.load(std::memory_order_acquire);
        while (done < target) {
            processed.wait(done, std::memory_order_acquire);
            done = processed.load(std::memory_order_acquire);
        }
    }

    void CellSet::run()
    {
        for (;;) {
            const std::uint64_t seen = pushed.load(std::memory_order_acquire);

            // take all pending requests at once (newest first)
            Request* list = head.exchange(nullptr, std::memory_order_acquire);

            if (list == nullptr) {
                if (stop.load(std::memory_order_acquire))
                    return;
                pushed.wait(seen, std::memory_order_acquire);   // sleep until something is pushed
                continue;
            }

            // reverse into queue order (oldest first)
            Request* ordered = nullptr;
            while (list != nullptr) {
                Request* next = list->next;
                list->next = ordered;
                ordered = list;
                list = next;
            }

            std::uint64_t n = 0;
            while (ordered != nullptr) {
                if (ordered->add)
                    items.insert(ordered->cell);   // no effect if present
                else
                    items.erase(ordered->cell);    // no effect if absent
                Request* done = ordered;
                ordered = ordered->next;
                delete done;
                ++n;
            }

            processed.fetch_add(n, std::memory_order_release);
            processed.notify_all();
        }
    }

} // namespace model
