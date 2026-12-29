// SurvCore: a fast exponential function of numbers that are not positive, and a fast logarithm.
#pragma once
#include <cstdint>
#include <cstring>

namespace survcore {

// exp(x) for x <= 0, in a form that compilers vectorise: x = k log 2 + r, |r| <= log(2) / 2, Taylor polynomial of degree 13 in r (truncation
// error below 5e-18), 2^k by its bits; 0 below -700. Within 1e-15 of std::exp, relatively.
inline double exp_nonpos(double x) {
  const double magic = 6755399441055744.0;                                     // 1.5 * 2^52: the sum holds round(x / log 2) in its low bits
  const double y = x < -700.0 ? -700.0 : x;
  const double kd = y * 1.4426950408889634074 + magic;
  const double k = kd - magic;
  const double r = (y - k * 6.93147180369123816490e-01) - k * 1.90821492927058770002e-10;
  double s = 1.0 / 6227020800.0;
  s = s * r + 1.0 / 479001600.0;
  s = s * r + 1.0 / 39916800.0;
  s = s * r + 1.0 / 3628800.0;
  s = s * r + 1.0 / 362880.0;
  s = s * r + 1.0 / 40320.0;
  s = s * r + 1.0 / 5040.0;
  s = s * r + 1.0 / 720.0;
  s = s * r + 1.0 / 120.0;
  s = s * r + 1.0 / 24.0;
  s = s * r + 1.0 / 6.0;
  s = s * r + 0.5;
  s = s * r + 1.0;
  s = s * r + 1.0;
  std::uint64_t bits;
  std::memcpy(&bits, &kd, sizeof bits);
  bits = (bits + 1023u) << 52;
  double two;
  std::memcpy(&two, &bits, sizeof two);
  // 0 below -700 by the sign bit of x + 700, because a second comparison would become a branch and prevent vector code; y - y is 0, or NaN for NaN
  const double above = x + 700.0, v = s * two;
  std::uint64_t sign, out;
  std::memcpy(&sign, &above, sizeof sign);
  std::memcpy(&out, &v, sizeof out);
  out &= (sign >> 63) - 1u;
  double res;
  std::memcpy(&res, &out, sizeof res);
  return res + (y - y);
}

// log(x) for a positive normal number x, in a form that compilers vectorise: x = 2^k (1 + f), sqrt(1/2) <= 1 + f < sqrt(2), and the approximation of
// log(1 + f) by s = f / (2 + f) of fdlibm (Sun Microsystems 1993, e_log.c; error below 1 unit in the last place).
inline double log_normal(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  const std::uint64_t shifted = b + (0x3FF0000000000000u - 0x3FE6A09E667F3BCDu);      // the exponent field is k + 1023
  const std::uint64_t field = shifted >> 52, kb = field | 0x4330000000000000u;        // field as the low bits of 2^52 + field
  double kd;
  std::memcpy(&kd, &kb, sizeof kd);
  const double k = kd - (4503599627370496.0 + 1023.0);
  const std::uint64_t mb = (shifted & 0x000FFFFFFFFFFFFFu) + 0x3FE6A09E667F3BCDu;
  double m;
  std::memcpy(&m, &mb, sizeof m);
  const double f = m - 1.0, s = f / (2.0 + f), z = s * s, w = z * z;
  const double t1 = w * (3.999999999940941908e-01 + w * (2.222219843214978396e-01 + w * 1.531383769920937332e-01));
  const double t2 = z * (6.666666666666735130e-01 + w * (2.857142874366239149e-01 + w * (1.818357216161805012e-01 + w * 1.479819860511658591e-01)));
  const double R = t1 + t2, h = 0.5 * f * f;
  return k * 6.93147180369123816490e-01 - ((h - (s * (h + R) + k * 1.90821492927058770002e-10)) - f);
}

}  // namespace survcore
