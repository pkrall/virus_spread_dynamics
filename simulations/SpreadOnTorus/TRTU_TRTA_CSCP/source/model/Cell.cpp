#include "Cell.h"
#include "Strain.h"
#include "../services/Auxiliary.h"

#include <atomic>

namespace model 
{

    Cell::Cell(int x, int y) : x(x), y(y) {}
    bool Cell::exposure(Strain* strain) 
    {
        Strain* expected = nullptr;

        // only the first call can replace nullptr
        if (!std::atomic_ref<Strain*>(current_strain)
            .compare_exchange_strong(expected, strain, std::memory_order_relaxed))
            return false; // only the winner causes an exposure; readers come after the join
        last_exposure_step = last_step;
        return true;
    }

    bool Cell::proceed(services::RNG* rng, step_t step) 
    {
        if (step < last_step) throw std::logic_error("this never happens unless there is a program error");
        if (step > last_step)
        {
            last_step = step;
            return true;
        }
        else {
            return false; // cannot proceed more than once per step
        }        
    }
    
    bool Cell::expose(services::RNG* rng) 
    {
        return true; //TODO implement
    }


    std::optional<Strain*> Cell::last_exposure() const noexcept
    {
        if (current_strain == nullptr)
            return std::nullopt;
        return current_strain;
    }
}
