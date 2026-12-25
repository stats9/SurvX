// survcore: small numerical summaries shared by the front ends (distribution functions and their
// inverses, sample quantiles, confidence intervals on transformed scales, frailty summaries,
// Nelson-Aalen tables, step functions). Everything a front end would otherwise recompute is here,
// so that R and other front ends give the same numbers.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "exp_nonpos.hpp"
#include "special.hpp"

namespace survcore {

// A value reaches a threshold also when it falls short of it by rounding only: the grid 0, 0.01, ..., 0.5 holds 0.35000000000000003 in place of
// 0.35, and a risk of 0.35 is at that threshold. The relative tolerance is far below the difference of two predictions.
inline double lowest_reaching(double threshold) { return threshold - 1e-12 * std::fabs(threshold); }

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// ---------------------------------------------------------------------------------------------
// distributions
// ---------------------------------------------------------------------------------------------
// regularised lower incomplete gamma P(a, x), accurate in both tails (series for x < a + 1,
// otherwise 1 - Q from the continued fraction of gamma_q)
inline double gamma_p(double a, double x) {
  if (!(x > 0.0)) return 0.0;
  if (!(a > 0.0)) return kNaN;
  if (std::isinf(x)) return 1.0;
  if (x < a + 1.0) {
    double ap = a, sum = 1.0 / a, del = sum;
    for (int n = 0; n < 10000; ++n) {
      ap += 1.0; del *= x / ap; sum += del;
      if (std::fabs(del) < std::fabs(sum) * 1e-17) break;
    }
    return sum * std::exp(-x + a * std::log(x) - lgamma_mt(a));
  }
  return 1.0 - gamma_q(a, x);
}

// standard normal distribution function and its inverse
inline double pnorm_std(double x) { return 0.5 * std::erfc(-x / std::sqrt(2.0)); }
inline double qnorm_p(double p) { return p >= 0.0 && p <= 1.0 ? normal_quantile(p) : kNaN; }
// Upper tail 1 - Phi(x) = Phi(-x) and upper quantile Phi^-1(1 - p) = -Phi^-1(p): by symmetry, without the subtraction that loses the small probabilities.
inline double pnorm_up(double x) { return pnorm_std(-x); }
inline double qnorm_up(double p) { return -qnorm_p(p); }

// quantile of a gamma distribution (shape a, rate r): Newton on y = log x, safeguarded by
// bisection on y; start from the small-x expansion P(a, x) ~ x^a / Gamma(a + 1) when it applies,
// otherwise from the Wilson-Hilferty approximation
inline double qgamma_rate(double p, double a, double r) {
  if (!(a > 0.0) || !(r > 0.0) || !(p >= 0.0 && p <= 1.0)) return kNaN;
  if (p == 0.0) return 0.0;
  if (p == 1.0) return INFINITY;
  const double lg = lgamma_mt(a);
  double y = (std::log(p) + lgamma_mt(a + 1.0)) / a;       // log x of the small-x expansion
  if (!(y < -1.0)) {
    const double z = qnorm_p(p), h = 1.0 / (9.0 * a);
    const double c = 1.0 - h + z * std::sqrt(h);
    y = c > 0.0 ? std::log(a) + 3.0 * std::log(c) : std::log(a) - 3.0;
  }
  double lo = -INFINITY, hi = INFINITY;
  for (int it = 0; it < 300; ++it) {
    const double x = std::exp(y);
    const double f = gamma_p(a, x) - p;
    if (f == 0.0) break;
    if (f < 0.0) lo = y; else hi = y;
    const double dfdy = std::exp(a * y - x - lg);             // d P / d log x = x^a e^-x / Gamma(a)
    double yn = dfdy > 0.0 ? y - f / dfdy : kNaN;
    if (!(yn > lo && yn < hi) || !std::isfinite(yn)) {
      if (std::isfinite(lo) && std::isfinite(hi)) yn = 0.5 * (lo + hi);
      else yn = std::isfinite(lo) ? y + 2.0 : y - 2.0 * std::fmax(1.0, std::fabs(y));
    }
    if (std::fabs(yn - y) <= 1e-15 * std::fmax(1.0, std::fabs(y))) { y = yn; break; }
    y = yn;
  }
  return std::exp(y) / r;
}

// upper tail of the chi-square distribution
inline double pchisq_upper(double x, double df) {
  if (std::isnan(x) || !(df > 0.0)) return kNaN;
  if (!(x > 0.0)) return 1.0;
  if (std::isinf(x)) return 0.0;
  return gamma_q(0.5 * df, 0.5 * x);
}

// ---------------------------------------------------------------------------------------------
// sample quantiles of Hyndman & Fan (1996), computed exactly as R's quantile(); x sorted and
// finite, p in [0, 1]
// ---------------------------------------------------------------------------------------------
inline double quantile7_sorted(const std::vector<double>& x, double p) {
  const std::size_t n = x.size();
  if (!n) return kNaN;
  const double index = 1.0 + static_cast<double>(n - 1) * p;   // as R's quantile(type = 7)
  const double lo = std::floor(index), hi = std::ceil(index);
  const double qlo = x[static_cast<std::size_t>(lo) - 1], qhi = x[static_cast<std::size_t>(hi) - 1];
  if (index > lo && qhi != qlo) { const double h = index - lo; return (1.0 - h) * qlo + h * qhi; }
  return qlo;
}

// contr.poly(n): the n x (n - 1) orthonormal polynomial contrasts of n equally spaced levels (row-major), degrees 1 .. n - 1.
// Gram-Schmidt (twice) on the centred scores' powers against the constant; as R's, every column has a positive leading
// coefficient, i.e. a positive value at the last level.
inline std::vector<double> contr_poly(int n) {
  const std::size_t m = static_cast<std::size_t>(n);
  std::vector<double> s(m);
  for (std::size_t i = 0; i < m; ++i) s[i] = static_cast<double>(i + 1) - 0.5 * static_cast<double>(m + 1);
  std::vector<std::vector<double>> b(1, std::vector<double>(m, 1.0 / std::sqrt(static_cast<double>(m))));
  for (std::size_t k = 1; k < m; ++k) {
    std::vector<double> v(m);
    for (std::size_t i = 0; i < m; ++i) v[i] = std::pow(s[i], static_cast<double>(k));
    for (int pass = 0; pass < 2; ++pass)
      for (const auto& c : b) {
        double d = 0.0;
        for (std::size_t i = 0; i < m; ++i) d += c[i] * v[i];
        for (std::size_t i = 0; i < m; ++i) v[i] -= d * c[i];
      }
    double nrm = 0.0;
    for (double x : v) nrm += x * x;
    nrm = std::sqrt(nrm);
    const double sign = v[m - 1] < 0 ? -1.0 : 1.0;
    for (double& x : v) x = sign * x / nrm;
    b.push_back(std::move(v));
  }
  std::vector<double> out(m * (m - 1));
  for (std::size_t k = 1; k < m; ++k)
    for (std::size_t i = 0; i < m; ++i) out[i * (m - 1) + (k - 1)] = b[k][i];
  return out;
}

// type 1 (inverse of the empirical distribution function; R's quantile(type = 1))
inline double quantile1_sorted(const std::vector<double>& x, double p) {
  const std::size_t n = x.size();
  if (!n) return kNaN;
  const double np = static_cast<double>(n) * p;
  std::size_t j = static_cast<std::size_t>(std::floor(np + 4.0 * std::numeric_limits<double>::epsilon()));
  if (np > static_cast<double>(j)) ++j;                           // as R's quantile(type = 1), 1-based
  if (j < 1) j = 1;
  if (j > n) j = n;
  return x[j - 1];
}

// ---------------------------------------------------------------------------------------------
// confidence intervals
// ---------------------------------------------------------------------------------------------
// cumulative incidence F with standard error se on the complementary log-log scale:
// F^exp(-/+ z se / (F log F)); NaN where F is 0 or 1 or se is not finite.
// F^a is computed as exp(a log F) with the log F already at hand: one log and three exp instead
// of a log, two exp and two pow (pow is several times slower than exp in some C libraries, e.g.
// on Windows, and this runs for every time point of every curve). Same value up to rounding:
// relative difference below |a log F| x 2.2e-16.
inline void cif_interval(double F, double se, double zq, double& lower, double& upper) {
  if (!(std::isfinite(F) && std::isfinite(se) && F > 0.0 && F < 1.0 - 1e-12)) { lower = upper = kNaN; return; }      // 1 up to rounding is 1: no interval
  const double L = std::log(F);
  const double e = zq * se / (F * L);
  const double a = std::exp(e);
  lower = std::exp(L / a);
  upper = std::exp(L * a);
}

// the same limits for n values, with the vectorised exponential and logarithm (numerical method only; difference of the order of rounding; a limit
// below 1e-304 is 0). Blocks of fixed length, so that the loop becomes vector code also at -O2.
inline void cif_intervals(std::size_t n, const double* F, const double* se, double zq, double* lower, double* upper) {
  constexpr std::size_t B = 64;
  const bool fast = zq >= 0.0 && zq < 1e6;
  double p[B], e[B], bad[B], lo[B], up[B];
  for (std::size_t b = 0; b < n; b += B) {
    const std::size_t len = std::min(B, n - b);
    double any = 0.0;
    for (std::size_t i = 0; i < B; ++i) { p[i] = 0.5; e[i] = 0.0; bad[i] = 0.0; }
    for (std::size_t i = 0; i < len; ++i) {
      const double f = F[b + i], s = se[b + i];
      if ((f >= 1e-290) & (f < 1.0 - 1e-12) & (s >= 0.0) & (s < 1e6)) { p[i] = f; e[i] = zq * s; }
      else { bad[i] = 1.0; any = 1.0; }
    }
    if (fast) {
      for (std::size_t i = 0; i < B; ++i) {
        const double L = log_normal(p[i]), a = exp_nonpos(e[i] / (p[i] * L));
        lo[i] = exp_nonpos(L / a);
        up[i] = exp_nonpos(L * a);
      }
      for (std::size_t i = 0; i < len; ++i) { lower[b + i] = lo[i]; upper[b + i] = up[i]; }
    }
    if (any > 0.0 || !fast)                                                 // values outside the range of the fast form
      for (std::size_t i = 0; i < len; ++i)
        if (!fast || bad[i] > 0.0) cif_interval(F[b + i], se[b + i], zq, lower[b + i], upper[b + i]);
  }
}

// ---------------------------------------------------------------------------------------------
// step functions
// ---------------------------------------------------------------------------------------------
// value of a right-continuous step function with jumps at increasing times t[0..m-1] (value v[j]
// from t[j] on) at time s; `before` before the first jump
inline double step_at(const double* t, const double* v, std::size_t m, double s, double before) {
  const double* it = std::upper_bound(t, t + m, s);
  return it == t ? before : v[(it - t) - 1];
}

// ---------------------------------------------------------------------------------------------
// shared gamma frailty
// ---------------------------------------------------------------------------------------------
// likelihood ratio test of no frailty: 50:50 mixture of chi-square with 0 and 1 df (Self & Liang 1987, JASA 82:605-610,
// sec. 3, Case 5: one parameter on the boundary, the others interior); p = P(T >= stat) with T the mixture, that is
// P(chi2_1 > stat) / 2 for stat > 0 and 1 at stat = 0 (the point mass 1/2 at zero is included; Self & Liang 1987, Case 5).
inline void frailty_lrt(double ll, double ll0, bool boundary, double& stat, double& p) {
  stat = boundary ? 0.0 : std::fmax(0.0, 2.0 * (ll - ll0));
  p = stat > 0.0 ? 0.5 * pchisq_upper(stat, 1.0) : 1.0;
}

}  // namespace survcore
