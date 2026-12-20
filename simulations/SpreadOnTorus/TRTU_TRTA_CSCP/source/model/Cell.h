#pragma once

#include <atomic>
#include <cstdint>
#include <optional>

namespace model {

class Strain;

    // Cell: records the FIRST exposure only. expose() may be called from several
    // threads concurrently; exactly one call wins, all later calls have no effect.
    class Cell {
    public:
        Cell(int, int);
        using step_t = std::uint64_t;

        // Returns true if this call recorded the exposure, false if the cell
        // had already been exposed (or another thread won the race).
        bool expose(Strain* strain, step_t step) noexcept;

        // Strain and step of the first exposure, or nullopt if not (yet) exposed.
        // Safe to call while other threads call expose().
        std::optional<Strain*> last_exposure() const noexcept;
        const int x; const int y;
    private:
        Strain* last_exposure_ = nullptr;   // nullptr = never exposed
        step_t  last_exposure_step_ = 0;    // valid only when last_exposure() has a value
    };

} // namespace model
