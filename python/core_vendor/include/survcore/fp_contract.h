/* Products and sums are rounded one after the other, on every processor. Compilers for processors with a fused multiply-add
 * (Apple silicon) otherwise join a * b + c into one rounding: x * x - m * m of equal values is then not zero but 1e-17, an
 * information that is exactly zero gets an inverse, and the same analysis gives other last digits on another computer.
 * clang obeys the pragma of the C standard (ISO C11, sec. 7.12.2); GCC has the option -ffp-contract=off (python/CMakeLists.txt). */
#pragma once
#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif
