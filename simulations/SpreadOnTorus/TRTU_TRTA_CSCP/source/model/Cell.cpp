#include "Cell.h"

#include "Strain.h"

namespace model {

    Cell::Cell(int x, int y) : x(x), y(y) {}
    bool Cell::exposure(Strain* strain, step_t step) noexcept
    {
        Strain* expected = nullptr;

        // only the first call can replace nullptr
        if (!std::atomic_ref<Strain*>(current_strain)
            .compare_exchange_strong(expected, strain, std::memory_order_relaxed))
            return false;
        last_step = step;
        last_exposure_step = step * 2;   // only the winner writes; readers come after the join
        return true;
    }

    bool Cell::proceed(services::RNG* rng, step_t step) noexcept
    {
        if (step < last_step) throw "this never happened in Cell::proceed";
        if (step > last_step)
        {
            last_step = step;
            return true;
        }
        else {
            return false; // cannot proceed more than once per step
        }        
    }
    
    bool Cell::expose(services::RNG* rng, step_t step) noexcept
    {
        last_step = step;
        return true;
    }


    std::optional<Strain*> Cell::last_exposure() const noexcept
    {
        if (current_strain == nullptr)
            return std::nullopt;
        return current_strain;
    }
}
