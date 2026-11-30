#pragma once
#include <cstddef>
#include <cmath>
#include <stdexcept>
namespace cosmic { namespace detail {
// Decide before allocating C dense matrices. Division avoids integer overflow.
inline bool cache_loco_grms(std::size_t samples, std::size_t chromosomes, double mib, int algorithm = 1) {
    if (!std::isfinite(mib) || mib < 0.0)
        throw std::invalid_argument("Invalid LOCO GRM cache budget");
    (void)algorithm; // Raw chromosome reconstruction preserves each kernel normalization.
    if (mib == 0.0 || samples == 0 || chromosomes == 0) return true;
    const long double bytes = static_cast<long double>(samples) * samples * chromosomes * sizeof(double);
    return bytes <= static_cast<long double>(mib) * 1048576.0L;
}
} }
