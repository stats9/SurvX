// Whole numbers from products such as level * B, bandwidth * n or n * share. In binary arithmetic 0.29 * 100 is 28.999999999999996 and
// the plain floor() gives 28; a value within 1e-9 of a whole number is read as that number (bookkeeping, no statistical method).
#pragma once
#include <cmath>

namespace survcore {

inline double floor_near(double x) { return std::floor(x + 1e-9); }
inline double ceil_near(double x) { return std::ceil(x - 1e-9); }

}  // namespace survcore
