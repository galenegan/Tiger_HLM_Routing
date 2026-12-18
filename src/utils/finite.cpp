#include "finite.hpp"

#include <cstdint>
#include <cstring>

bool isFiniteValue(double x) {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &x, sizeof bits);
    constexpr std::uint64_t EXPONENT = 0x7FF0000000000000ULL;  // all ones for inf and NaN
    return (bits & EXPONENT) != EXPONENT;
}
