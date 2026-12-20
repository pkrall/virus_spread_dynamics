#pragma once

#include <atomic>
#include <cstdint>
#include <thread>
#include <unordered_set>

namespace model {

    class Cell;

    // CellSet: set of Cell* that many threads can change at the same time.
    //
    //  - add() / remove() never wait for a lock: they append the request to a
    //    lock-free queue and return at once. No request is lost.
    //  - A worker thread applies the requests in queue order to the set.
    //    Adding an element that is present, or removing one that is absent,
    //    has no effect.
    //  - wait_until_processed() returns once every request made before the
    //    call has been applied. Call it after the update threads are joined;
    //    only then read the set (items(), contains(), size()).
    class CellSet {
    public:
        CellSet();
        ~CellSet();                       // applies the remaining requests, stops the worker

        CellSet(const CellSet&) = delete;
        CellSet& operator=(const CellSet&) = delete;

        void add(Cell* cell);             // thread-safe, does not block
        void remove(Cell* cell);          // thread-safe, does not block

        // Blocks until all requests made so far have been applied.
        void wait_until_processed() const;

        // Read access: only after wait_until_processed() and while no thread
        // calls add() or remove().
        const std::unordered_set<Cell*>& get_items() const noexcept { return items; }
        bool contains(Cell* cell) const { return items.count(cell) != 0; }
        std::size_t size() const noexcept { return items.size(); }

    private:
        struct Request {
            Cell*    cell;
            bool     add;                 // true = add, false = remove
            Request* next;
        };

        void push(Cell* cell, bool add);
        void run();                       // worker thread

        std::atomic<Request*>      head{nullptr};   // newest request first
        std::atomic<std::uint64_t> pushed{0};       // requests made (also wakes the worker)
        std::atomic<std::uint64_t> processed{0};    // requests applied
        std::atomic<bool>          stop{false};

        std::unordered_set<Cell*>  items;           // touched only by the worker
        std::thread                worker;          // declared last: starts after the members above
    };

} // namespace model
