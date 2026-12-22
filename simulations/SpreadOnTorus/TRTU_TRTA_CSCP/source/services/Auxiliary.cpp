#include "Auxiliary.h"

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
} // namespace services