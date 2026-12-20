#include "Cell.h"

#include "Strain.h"

namespace model {

    Cell::Cell(int x, int y) : x(x), y(y) {}
    bool Cell::expose(Strain* strain, step_t step) noexcept
    {
        Strain* expected = nullptr;

        // only the first call can replace nullptr
        if (!std::atomic_ref<Strain*>(last_exposure_)
            .compare_exchange_strong(expected, strain, std::memory_order_relaxed))
            return false;

        last_exposure_step_ = step;   // only the winner writes; readers come after the join
        return true;
    }

    std::optional<Strain*> Cell::last_exposure() const noexcept
    {
        if (last_exposure_ == nullptr)
            return std::nullopt;
        return last_exposure_;
    }
}
