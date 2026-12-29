// survcore: chi-square upper tail probability via the regularised incomplete
// gamma function Q(a, x). Formulas: the series for P(a, x) and the continued fraction for Q(a, x), as given in
// Press et al. (2007), Numerical Recipes, 3rd ed., Section 6.2.
#pragma once
#include <cmath>
#include <limits>

namespace survcore {

// inverse standard normal distribution function: algorithm AS 241 (Wichura 1988, Applied Statistics 37:477-484), routine PPND16, relative error about
// 1e-16; the coefficients are those of src/nmath/qnorm.c of R. -Inf for p <= 0, Inf for p >= 1
inline double normal_quantile(double p) {
  if (!(p > 0.0)) return -INFINITY;
  if (!(p < 1.0)) return INFINITY;
  const double q = p - 0.5;
  if (std::fabs(q) <= 0.425) {
    const double r = 0.180625 - q * q;
    return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r + 45921.953931549871457) * r + 13731.693765509461125) * r
                   + 1971.5909503065514427) * r + 133.14166789178437745) * r + 3.387132872796366608)
             / (((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r + 21213.794301586595867) * r + 5394.1960214247511077) * r
                   + 687.1870074920579083) * r + 42.313330701600911252) * r + 1.0);
  }
  double r = std::sqrt(-std::log(q < 0.0 ? p : 1.0 - p)), x;       // 1 - p is exact for p >= 0.5 (Sterbenz)
  if (r <= 5.0) {
    r -= 1.6;
    x = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r + 1.27045825245236838258) * r + 3.64784832476320460504) * r
           + 5.7694972214606914055) * r + 4.6303378461565452959) * r + 1.42343711074968357734)
      / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r + 0.14810397642748007459) * r + 0.68976733498510000455) * r
           + 1.6763848301838038494) * r + 2.05319162663775882187) * r + 1.0);
  } else {
    r -= 5.0;
    x = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r + 0.026532189526576123093) * r + 0.29656057182850489123) * r
           + 1.7848265399172913358) * r + 5.4637849111641143699) * r + 6.6579046435011037772)
      / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r
           + 0.13692988092273580531) * r + 0.59983220655588793769) * r + 1.0);
  }
  return q < 0.0 ? -x : x;
}

// log Gamma(a) for a > 0, callable from several threads: std::lgamma of the GNU C library writes the sign to the global variable `signgam`,
// lgamma_r returns it instead (the values are the same).
inline double lgamma_mt(double a) {
#if defined(__GLIBC__)
  int sign = 0;
  return ::lgamma_r(a, &sign);
#else
  return std::lgamma(a);
#endif
}

inline double gamma_q(double a, double x) {
  if (std::isnan(x)) return x;
  if (!(x > 0.0)) return 1.0;
  if (std::isinf(x)) return 0.0;
  if (!(a > 0.0)) return std::numeric_limits<double>::quiet_NaN();
  const double gln = lgamma_mt(a);
  if (x < a + 1.0) {                       // series for P, return 1 - P
    double ap = a, sum = 1.0 / a, del = sum;
    for (int n = 0; n < 1000; ++n) {
      ap += 1.0; del *= x / ap; sum += del;
      if (std::fabs(del) < std::fabs(sum) * 1e-16) break;
    }
    return 1.0 - sum * std::exp(-x + a * std::log(x) - gln);
  }
  const double tiny = 1e-300;              // modified Lentz continued fraction for Q
  double b = x + 1.0 - a, c = 1.0 / tiny, d = 1.0 / b, h = d;
  for (int i = 1; i < 1000; ++i) {
    const double an = -i * (i - a);
    b += 2.0;
    d = an * d + b; if (std::fabs(d) < tiny) d = tiny;
    c = b + an / c; if (std::fabs(c) < tiny) c = tiny;
    d = 1.0 / d;
    const double del = d * c;
    h *= del;
    if (std::fabs(del - 1.0) < 1e-16) break;
  }
  return std::exp(-x + a * std::log(x) - gln) * h;
}

// chi-square upper tail as Q(df/2, x/2), Q the regularised upper incomplete gamma function (NIST DLMF,
// eq. 8.2.4), since the chi-square distribution with df degrees of freedom is the gamma distribution with shape
// df/2 and scale 2.
inline double chisq_sf(double x, double df) { return gamma_q(0.5 * df, 0.5 * x); }

// digamma and trigamma (recurrence to x >= 10, then the asymptotic series; Abramowitz & Stegun 6.3.18 and 6.4.12;
// NIST DLMF, eqs. 5.11.2 and 5.15.8)
inline double sx_digamma(double x) {
  double r = 0.0;
  while (x < 10.0) { r -= 1.0 / x; x += 1.0; }
  const double f = 1.0 / (x * x);
  return r + std::log(x) - 0.5 / x - f * (1.0 / 12.0 - f * (1.0 / 120.0 - f * (1.0 / 252.0 - f * (1.0 / 240.0 - f * (1.0 / 132.0)))));
}
inline double sx_trigamma(double x) {
  double r = 0.0;
  while (x < 10.0) { r += 1.0 / (x * x); x += 1.0; }
  const double f = 1.0 / (x * x);
  return r + 1.0 / x + 0.5 * f + (1.0 / x) * f * (1.0 / 6.0 - f * (1.0 / 30.0 - f * (1.0 / 42.0 - f * (1.0 / 30.0 - f * (5.0 / 66.0)))));
}

}  // namespace survcore
