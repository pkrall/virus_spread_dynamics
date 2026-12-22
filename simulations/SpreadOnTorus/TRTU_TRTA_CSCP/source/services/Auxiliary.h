#pragma once

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <memory>
#include <mutex>
#include <random>
#include <thread>
#include <vector>

// collection of auxiliary functions, added as needed
namespace services
{
    // randmom number provider
    class RNG
    {
    public:
        RNG(std::uint64_t seed, std::size_t stream);

        RNG(const RNG&) = delete;
        RNG& operator=(const RNG&) = delete;

        // Uniform random number in [0.0, 1.0); 53 random bits -> identical
        // values on every platform/compiler.
        double random01() noexcept { return static_cast<double>(engine() >> 11) * 0x1.0p-53; }

    private:
        std::mt19937_64 engine;
    };
}
