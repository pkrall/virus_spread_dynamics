#pragma once

#include <atomic>
#include <cstdint>
#include <optional>
namespace services { class RNG; }
namespace model 
{
    class Strain;

    // Cell: records the FIRST exposure only. expose() may be called from several
    // threads concurrently; exactly one call wins, all later calls have no effect.
    class Cell 
    {
    public:
        Cell(int, int);
        using step_t = std::uint64_t;

        // Record the exposure, true if previously susceptible, false if the cell
        // had already been exposed (or another thread won the race).
        bool exposure(Strain* strain, step_t step) noexcept;
        // proceed one step in the exposed-active-immune-susceptible state chain
        // susceptible cells remain unchanged, except for recording the step
        bool proceed(services::RNG* rng, step_t step) noexcept;
        // trigger an active cell to call the exposure method of contacts
        // the cell remains unchanged, except for recording the step
        // non-active cells don't cause any exposures
        bool expose(services::RNG* rng, step_t step) noexcept;
        // Strain and step of the first exposure, or nullopt if not (yet) exposed.
        // Safe to call while other threads call expose().
        std::optional<Strain*> last_exposure() const noexcept;
        const int x; const int y;
    private:
        Strain* current_strain = nullptr;   // nullptr = never exposed
        step_t  last_exposure_step = 0;    // valid only when last_exposure() has a value
        step_t  last_step = 0; // last processed step
    };

} // namespace model
