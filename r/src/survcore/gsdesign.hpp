// SurvX core: group-sequential designs, stage S5 of plan step R8b (`docs/R8B_POWER_DESIGN.md`, section 7): crossing probabilities by
// recursive numerical integration, error spending functions, boundaries from spending and from fixed families.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#include "survcore/summaries.hpp"

namespace survcore {
namespace gs {

// Spending functions f(t), cumulative error spent when the fraction t of the maximum information has been reached (f(t) = alpha for
// t >= 1). The argument alpha is the total to spend (one tail).
//   family 0: Lan & DeMets (1983), Biometrika 70:659-663, O'Brien & Fleming type, f(t) = 2 - 2 Phi(z_{alpha/2} / sqrt(t)); stated as
//     eq. (8.3) of Jennison & Turnbull (2025, "J&T"), sec. 8.2.2.1, for the two-sided total 4 alpha_tail (here per tail).
//   family 1: Lan & DeMets (1983), Pocock type, f(t) = alpha log(1 + (e - 1) t); J&T eq. (8.4).
//   family 2: Hwang, Shih & De Cani (1990), Biometrics 46:... as given in J&T eq. (8.5): f(t) = alpha (1 - exp(-gamma t)) / (1 - exp(-gamma))
//     for gamma != 0, alpha t for gamma = 0 (par = gamma).
//   family 3: Kim & DeMets (1987) rho family, J&T eq. (8.6): f(t) = alpha t^rho (par = rho > 0).
inline double spend_value(int family, double par, double alpha, double t) {
  if (t <= 0.0) return 0.0;
  if (t >= 1.0) return alpha;
  switch (family) {
    case 0: return 2.0 * pnorm_up(qnorm_up(alpha / 2.0) / std::sqrt(t));
    case 1: return alpha * std::log1p(std::expm1(1.0) * t);
    case 2: return std::fabs(par) < 1e-12 ? alpha * t : alpha * std::expm1(-par * t) / std::expm1(-par);
    default: return alpha * std::pow(t, par);
  }
}

// exp(-x) for 0 <= x < 700 without a call of the library, for the inner loop of the recursion: x = n log 2 + s with the logarithm in two parts (Cody & Waite 1980,
// Software Manual for the Elementary Functions, ch. 6), |s| <= log(2) / 2, the Taylor series of exp(-s) to s^13 (remainder 4e-18) and 2^-n by the exponent bits.
// Largest relative difference from std::exp 4.5e-16, over 7e6 points of the range.
inline double exp_neg(double x) {
  const double shift = 6755399441055744.0;                // 1.5 * 2^52: adding it rounds to the nearest whole number
  const double t = x * 1.4426950408889634 + shift, n = t - shift;
  const double s = -((x - n * 6.93147180369123816490e-01) - n * 1.90821492927058770002e-10);
  const double s2 = s * s, s4 = s2 * s2;
  const double p0 = (1.0 + s) + s2 * (1.0 / 2.0 + s * (1.0 / 6.0));
  const double p1 = (1.0 / 24.0 + s * (1.0 / 120.0)) + s2 * (1.0 / 720.0 + s * (1.0 / 5040.0));
  const double p2 = (1.0 / 40320.0 + s * (1.0 / 362880.0)) + s2 * (1.0 / 3628800.0 + s * (1.0 / 39916800.0));
  const double p3 = 1.0 / 479001600.0 + s * (1.0 / 6227020800.0);
  const double p = p0 + s4 * (p1 + s4 * (p2 + s4 * p3));
  const std::int64_t e = static_cast<std::int64_t>(1023 - static_cast<int>(n)) << 52;
  double two;
  std::memcpy(&two, &e, sizeof two);
  return p * two;
}

// Grid of J&T (2025) sec. 31.2, eq. (31.10): 6r - 1 elements x_i around the mean mu of Z_j (unit variance) trimmed to the interval
// (lo, hi), midpoints between them, Simpson weights. m = 12 r - 3 points at most.
struct Grid {
  std::vector<double> z, w;
};

inline void grid_append(double mu, double lo, double hi, int r, Grid& g) {
  if (!(hi > lo)) return;
  const int n = 6 * r - 1;
  std::vector<double> x(static_cast<std::size_t>(n));
  for (int i = 1; i <= n; ++i) {
    double v;
    if (i < r) v = mu + (-3.0 - 4.0 * std::log(static_cast<double>(r) / i));
    else if (i <= 5 * r) v = mu + (-3.0 + 3.0 * (i - r) / (2.0 * r));
    else v = mu + (3.0 + 4.0 * std::log(static_cast<double>(r) / (6 * r - i)));
    x[static_cast<std::size_t>(i - 1)] = v;
  }
  std::vector<double> odd;
  // trim: the largest x_i below lo is replaced by lo, points below it are dropped; likewise at hi (J&T sec. 31.2)
  std::size_t first = 0, last = x.size();
  bool lo_in = lo > x.front(), hi_in = hi < x.back();
  if (lo_in) { first = 0; while (first + 1 < x.size() && x[first + 1] < lo) ++first; }
  if (hi_in) { last = x.size() - 1; while (last > 0 && x[last - 1] > hi) --last; last += 1; }
  for (std::size_t i = first; i < last; ++i) {
    double v = x[i];
    if (lo_in && i == first) v = lo;
    if (hi_in && i + 1 == last) v = hi;
    if (!odd.empty() && !(v > odd.back())) continue;
    odd.push_back(v);
  }
  if (odd.size() < 3) {                                   // a very short interval: three points
    // an infinite limit lies far from the mean here (the whole interval is in the far tail): a unit interval keeps the points finite
    const double l = std::isfinite(lo) ? lo : hi - 1.0, h = std::isfinite(hi) ? hi : lo + 1.0;
    odd.assign({l, 0.5 * (l + h), h});
  }
  std::vector<double> zz;
  for (std::size_t i = 0; i < odd.size(); ++i) {
    zz.push_back(odd[i]);
    if (i + 1 < odd.size()) zz.push_back(0.5 * (odd[i] + odd[i + 1]));
  }
  const std::size_t m = zz.size();                        // odd, as m = 2 * odd - 1
  for (std::size_t i = 0; i < m; ++i) {
    double w;
    if (i == 0) w = (zz[2] - zz[0]) / 6.0;
    else if (i == m - 1) w = (zz[m - 1] - zz[m - 3]) / 6.0;
    else if (i % 2 == 0) w = (zz[i + 2] - zz[i - 2]) / 6.0;                       // odd-numbered interior point (1-based)
    else w = 4.0 * (zz[i + 1] - zz[i - 1]) / 6.0;
    g.z.push_back(zz[i]);
    g.w.push_back(w);
  }
}

// ------------------------------------------------------------------------------------------------
// Probabilities of leaving the continuation region at each analysis (J&T 2025, sec. 31.2, eq. (31.2)-(31.9)), Z_1..Z_K with the canonical
// joint distribution, Z_k ~ N(theta sqrt(I_k), 1), independent increments (J&T sec. 3.1, eq. (3.1)). Continuation region of analysis k:
// (a_k, b_k), or two intervals (a_k, ia_k) and (ib_k, b_k) when the inner limits are finite (inner wedge, J&T ch. 6). a_k = -Inf and
// b_k = +Inf are allowed. up[k] = P(continue until k and Z_k >= b_k), lo[k] = P(... Z_k <= a_k), inner[k] = P(... ia_k < Z_k < ib_k).
// Cost O(sum m_{k-1} m_k) (linear in K). The state (grid points and the functions h_k of eq. (31.8)) is kept in `Stepper`, so that the
// boundary of analysis k can be searched without repeating the analyses before it.
// ------------------------------------------------------------------------------------------------
struct Stepper {
  std::vector<double> h, z;        // h_{k-1} and its grid points
  double Iprev = 0.0;              // information of the analysis before the current one (0 before the first)
  double theta = 0.0;
  int r = 18;

  // Exit probabilities at an analysis with information Ik and limits (a, b, ia, ib; ia/ib NaN or infinite: no wedge).
  // want: bit 1 up, bit 2 lo, bit 4 inner (the others are returned as 0): the boundary searches need one of them.
  void exits(double Ik, double a, double b, double ia, double ib, double* up, double* lo, double* inner, int want = 7) const {
    const double sIk = std::sqrt(Ik);
    const bool wedge = std::isfinite(ia) && std::isfinite(ib);
    if (Iprev <= 0.0) {                                 // the first analysis; an empty z afterwards means that nobody continues
      *up = (want & 1) ? pnorm_up(b - theta * sIk) : 0.0;
      *lo = (want & 2) ? pnorm_std(a - theta * sIk) : 0.0;
      *inner = (wedge && (want & 4)) ? pnorm_std(ib - theta * sIk) - pnorm_std(ia - theta * sIk) : 0.0;
      return;
    }
    const double dI = Ik - Iprev, sd = std::sqrt(dI), sIp = std::sqrt(Iprev);
    double su = 0.0, sl = 0.0, si = 0.0;
    for (std::size_t i = 0; i < z.size(); ++i) {
      const double base = z[i] * sIp + theta * dI;
      if (want & 1) su += h[i] * pnorm_std((base - b * sIk) / sd);
      if (want & 2) sl += h[i] * pnorm_std((a * sIk - base) / sd);
      if (wedge && (want & 4)) si += h[i] * (pnorm_std((ib * sIk - base) / sd) - pnorm_std((ia * sIk - base) / sd));
    }
    *up = su; *lo = sl; *inner = si;
  }

  // Moves to the next analysis: h_k on the grid of the continuation region of analysis k (eq. (31.8)).
  void advance(double Ik, double a, double b, double ia, double ib) {
    const double inv_sqrt_2pi = 0.3989422804014327, sIk = std::sqrt(Ik);
    const bool wedge = std::isfinite(ia) && std::isfinite(ib);
    Grid g;
    if (wedge) { grid_append(theta * sIk, a, ia, r, g); grid_append(theta * sIk, ib, b, r, g); }
    else grid_append(theta * sIk, a, b, r, g);
    std::vector<double> hn(g.z.size());
    if (Iprev <= 0.0) {                                 // the first analysis; an empty z afterwards means that nobody continues
      for (std::size_t i = 0; i < g.z.size(); ++i) { const double d = g.z[i] - theta * sIk; hn[i] = g.w[i] * inv_sqrt_2pi * std::exp(-0.5 * d * d); }
    } else {
      const double dI = Ik - Iprev, sd = std::sqrt(dI), sIp = std::sqrt(Iprev);
      std::vector<double> c(z.size());                    // the points of the last analysis on the scale of the increment, increasing
      for (std::size_t j = 0; j < z.size(); ++j) c[j] = z[j] * sIp / sd;
      for (std::size_t i = 0; i < g.z.size(); ++i) {
        const double at = (g.z[i] * sIk - theta * dI) / sd;
        double s = 0.0;
        for (std::size_t j = 0; j < z.size(); ++j) {
          const double d = at - c[j], q = 0.5 * d * d;
          if (q < 700.0) s += h[j] * exp_neg(q);          // exp(-700) = 1e-304
        }
        hn[i] = g.w[i] * s * inv_sqrt_2pi * sIk / sd;
      }
    }
    h.swap(hn);
    z = g.z;
    Iprev = Ik;
  }
};

inline void probs(std::size_t K, const double* info, const double* a, const double* b, const double* ia, const double* ib, double theta,
                  int r, double* up, double* lo, double* inner) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Stepper st;
  st.theta = theta; st.r = r;
  for (std::size_t k = 0; k < K; ++k) {
    const double wa = ia ? ia[k] : nan, wb = ib ? ib[k] : nan;
    st.exits(info[k], a[k], b[k], wa, wb, up + k, lo + k, inner + k);
    if (k + 1 < K) st.advance(info[k], a[k], b[k], wa, wb);
  }
}

// Total probability of crossing an upper boundary under theta (type I error with theta = 0, power with theta > 0).
inline double total_up(std::size_t K, const double* info, const double* a, const double* b, double theta, int r) {
  std::vector<double> up(K), lo(K), in(K);
  probs(K, info, a, b, nullptr, nullptr, theta, r, up.data(), lo.data(), in.data());
  double s = 0.0;
  for (std::size_t k = 0; k < K; ++k) s += up[k];
  return s;
}

// Root of a function that is decreasing in x on (lo, hi): Brent's bracketed method (formulas: Brent 1973, ch. 4; also described in
// Numerical Recipes, sec. 9.3) to the relative width rtol (the integrals have accuracy 1e-6 to 1e-9, J&T sec. 31.2). With no sign change the end point
// nearer to the root is returned (lo when f(lo) <= 0, hi when f(hi) >= 0), as the bisection it replaces did.
template <class F>
inline double root_decreasing(F f, double lo, double hi, double rtol = 1e-12) {
  double a = lo, b = hi, fa = f(a), fb;
  if (!(fa > 0.0)) return lo;
  fb = f(b);
  if (!(fb < 0.0)) return hi;
  double c = a, fc = fa, d = b - a, e = d;
  const double xtol = rtol * (1.0 + std::fabs(lo) + std::fabs(hi));
  for (int it = 0; it < 200; ++it) {
    if ((fb > 0.0) == (fc > 0.0)) { c = a; fc = fa; d = b - a; e = d; }
    if (std::fabs(fc) < std::fabs(fb)) { a = b; b = c; c = a; fa = fb; fb = fc; fc = fa; }
    const double tol = 2.0 * std::numeric_limits<double>::epsilon() * std::fabs(b) + 0.5 * xtol, m = 0.5 * (c - b);
    if (std::fabs(m) <= tol || fb == 0.0) return b;
    if (std::fabs(e) < tol || std::fabs(fa) <= std::fabs(fb)) { d = m; e = m; }
    else {
      double p, q, r, sq = fb / fa;
      if (a == c) { p = 2.0 * m * sq; q = 1.0 - sq; }
      else { q = fa / fc; r = fb / fc; p = sq * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0)); q = (q - 1.0) * (r - 1.0) * (sq - 1.0); }
      if (p > 0.0) q = -q;
      p = std::fabs(p);
      if (2.0 * p < std::min(3.0 * m * q - std::fabs(tol * q), std::fabs(e * q))) { e = d; d = p / q; } else { d = m; e = m; }
    }
    a = b; fa = fb;
    b += std::fabs(d) > tol ? d : (m > 0.0 ? tol : -tol);
    fb = f(b);
  }
  return b;
}

// Root of a decreasing f(x, r): located with the coarse grid r_coarse (accuracy about 1e-3 in x), then refined with the full grid r in a narrow
// bracket around it; with no sign change inside the narrow bracket the whole bracket [lo, hi] is searched with the full grid.
template <class F>
inline double root_refined(F f, double lo, double hi, int r, double rtol) {
  const int rc = r > 10 ? 8 : r;
  if (rc < r) {
    const double x0 = root_decreasing([&](double x) { return f(x, rc); }, lo, hi, 1e-5);
    const double w = 5e-3 * std::fabs(x0) + 1e-9, a = std::max(lo, x0 - w), b = std::min(hi, x0 + w);
    auto full = [&](double x) { return f(x, r); };
    if (full(a) > 0.0 && full(b) < 0.0) return root_decreasing(full, a, b, rtol);
  }
  return root_decreasing([&](double x) { return f(x, r); }, lo, hi, rtol);
}

// The same root for a smooth f: the coarse grid gives the root x0 and the slope there, and the function of the full grid, which differs from the
// coarse one by about 1e-3, is brought to zero by chord steps with that slope (each step reduces the error by that factor). Without convergence
// the search with brackets of root_refined() is used.
template <class F>
inline double root_chord(F f, double lo, double hi, int r, double rtol) {
  const int rc = r > 10 ? 8 : r;
  const double tol = rtol * (1.0 + std::fabs(lo) + std::fabs(hi)), h = 1e-3 * (hi - lo);
  double x = root_decreasing([&](double v) { return f(v, rc); }, lo, hi, 1e-7);
  if (rc == r) return root_decreasing([&](double v) { return f(v, r); }, lo, hi, rtol);
  if (x - h > lo && x + h < hi) {
    const double slope = (f(x + h, rc) - f(x - h, rc)) / (2.0 * h);
    double last = std::numeric_limits<double>::infinity();
    for (int it = 0; it < 8 && slope < 0.0; ++it) {
      const double step = -f(x, r) / slope;
      if (!(std::fabs(step) < 0.5 * last) || std::fabs(step) > 0.05 * (hi - lo)) break;
      x += step; last = std::fabs(step);
      if (last <= tol) return x;
    }
  }
  return root_refined(f, lo, hi, r, rtol);
}

// Boundaries from cumulative spending of the upper tail (J&T sec. 31.4.1, eq. after (31.13), one-sided): b_k solves
// P(continue to k, Z_k >= b_k; theta = 0) = spend_k - spend_{k-1}. mode 0: lower limits -Inf (one-sided test, no futility); mode 1: two-sided
// symmetric with a_k = -b_k and spend the per-tail spending. Output b[k] (and a[k]).
inline int bounds_spend(std::size_t K, const double* info, int mode, const double* cum_spend, int r, double* b, double* a) {
  const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
  Stepper st;
  st.r = r;
  double prev = 0.0;
  for (std::size_t k = 0; k < K; ++k) {
    const double target = cum_spend[k] - prev;
    if (!(target >= 0.0)) return -2;
    double c;
    if (target < 6.2e-16) {                           // spending below 1 - Phi(8): the boundary is limited to 8 (as in gsDesign and rpact)
      c = 8.0;
    } else {
      auto f = [&](double x) {
        double u, l, in;
        st.exits(info[k], mode == 1 ? -x : -inf, x, nan, nan, &u, &l, &in, 1);
        return u - target;
      };
      c = root_decreasing(f, -8.0, 40.0);
    }
    b[k] = c; a[k] = mode == 1 ? -c : -inf;
    if (k + 1 < K) st.advance(info[k], a[k], b[k], nan, nan);
    prev = cum_spend[k];
  }
  return 0;
}

// Boundaries of a fixed family: b_k = c shape_k for free_k = 1, b_k = shape_k for free_k = 0 (Haybittle-Peto: all fixed but the last); c
// solves total type I error alpha_total (one tail) at theta = 0. Pocock/O'Brien-Fleming/Wang-Tsiatis (Delta): shape_k = (I_k / I_K)^(Delta - 1/2),
// J&T sec. 31.3.2 and sec. 2.7.1. mode as in bounds_spend. out_c = c.
inline int bounds_const(std::size_t K, const double* info, int mode, const double* shape, const int* free_k, double alpha_tail, int r,
                        double* b, double* a, double* out_c) {
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> aa(K), bb(K);
  auto set = [&](double c) {
    for (std::size_t k = 0; k < K; ++k) { bb[k] = free_k[k] ? c * shape[k] : shape[k]; aa[k] = mode == 1 ? -bb[k] : -inf; }
  };
  auto f = [&](double c, int rr) { set(c); return total_up(K, info, aa.data(), bb.data(), 0.0, rr) - alpha_tail; };
  // bracket of c: every free boundary is at least z_alpha (the type I error is at least the probability of crossing at one analysis), and
  // without fixed boundaries the Bonferroni bound gives c shape_min <= z_(alpha/K)
  double smin = std::numeric_limits<double>::infinity();
  bool anyfixed = false;
  for (std::size_t k = 0; k < K; ++k) { if (free_k[k]) smin = std::min(smin, shape[k]); else anyfixed = true; }
  const double zlo = qnorm_up(alpha_tail) / smin, zhi = anyfixed ? 40.0 : qnorm_up(alpha_tail / static_cast<double>(K)) / smin;
  const double c = root_decreasing([&](double x) { return f(x, r); }, std::max(0.0, zlo * (1.0 - 1e-9) - 1e-12), std::min(40.0, zhi * (1.0 + 1e-9) + 1e-12), 1e-10);
  set(c);
  for (std::size_t k = 0; k < K; ++k) { b[k] = bb[k]; a[k] = aa[k]; }
  *out_c = c;
  return 0;
}

// ------------------------------------------------------------------------------------------------
// Stage S6: futility by error spending of the Type II error (one-sided tests, binding and non-binding) and the inner wedge (two-sided
// tests with early stopping to accept H0).
// Sources: Jennison & Turnbull (2025, "J&T") sec. 8.3.1, eq. (8.10)-(8.14) (binding futility boundary: b_k from the Type I error spent at
// analysis k under theta = 0, a_k from the Type II error spent under theta = theta_alt, both with the same continuation regions);
// sec. 8.4, eq. (8.16)-(8.17) (non-binding: b_k from the Type I error with no lower boundary at all); sec. 8.2.5 (inner wedge: the same
// two conditions on |Z_k|); sec. 31.4.1 (numerical solution of both conditions at each analysis, the efficacy point first, then the
// futility point with the earlier points in place); sec. 8.3.2 and sec. 31.4.2 (the maximum information I_max is the value for which
// a_K = b_K when I_k = (k/K) I_max). Eq. (8.18) (I_max for a design with no early stopping to accept H0).
// ------------------------------------------------------------------------------------------------
// mode 0: binding futility; mode 1: non-binding futility; mode 2: inner wedge (cum_alpha is the Type I error in both tails,
// P(|Z_k| >= b_k, continue) = alpha_k, and the lower limit a_k >= 0 is a limit for |Z_k|: P_theta(|Z_k| < a_k, continue) = beta_k).
// bfix: the upper limits of a non-binding design (they do not depend on I_max, J&T sec. 5.3), used instead of solving for them.
// raw_last = true: the last analysis is not forced to a_K = b_K and gap = a_K - b_K (also returned with code 1 when an earlier analysis
// has a_k >= b_k: the information is too small for the spending functions). Otherwise an analysis with a_k >= b_k ends the test
// (J&T sec. 8.3.1, last paragraph: the Type I error still unspent is spent there, eq. (8.14)); kend = number of analyses used, the
// entries after it are NaN.
inline int bounds_beta(std::size_t K, const double* info, int mode, double theta, const double* cumA, const double* cumB, int r,
                       bool raw_last, double* b, double* a, int* kend, double* gap, const double* bfix = nullptr) {
  const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
  Stepper s0, s1;
  s0.theta = 0.0; s1.theta = theta; s0.r = r; s1.r = r;
  for (std::size_t k = 0; k < K; ++k) { b[k] = nan; a[k] = nan; }
  *kend = static_cast<int>(K); *gap = nan;
  double prevA = 0.0, prevB = 0.0;
  const bool wedge = mode == 2;
  for (std::size_t k = 0; k < K; ++k) {
    const double Ik = info[k];
    const double tA = cumA[k] - prevA, tB = cumB[k] - prevB;
    if (!(tA >= 0.0) || !(tB >= 0.0)) return -2;
    auto solve_b = [&](double target) {
      const double t = wedge ? 0.5 * target : target;
      if (t < 6.2e-16) return 8.0;
      return root_decreasing([&](double x) { double u, l, in; s0.exits(Ik, -inf, x, nan, nan, &u, &l, &in, 1); return u - t; }, -8.0, 40.0);
    };
    const double bk = bfix ? bfix[k] : solve_b(tA);
    double ak;
    if (tB < 6.2e-16) ak = wedge ? 0.0 : -8.0;
    else if (wedge) ak = root_decreasing([&](double x) { double u, l, in; s1.exits(Ik, -inf, inf, -x, x, &u, &l, &in, 4); return tB - in; }, 0.0, 40.0);
    else ak = root_decreasing([&](double x) { double u, l, in; s1.exits(Ik, x, inf, nan, nan, &u, &l, &in, 2); return tB - l; }, -8.0, 40.0);
    const bool last = k + 1 == K;
    if (last) {
      if (raw_last) { b[k] = bk; a[k] = ak; *gap = ak - bk; return 0; }
      b[k] = bk; a[k] = bk; *kend = static_cast<int>(K); return 0;
    }
    if (ak >= bk) {
      if (raw_last) { *gap = ak - bk; return 1; }
      const double bf = solve_b(cumA[K - 1] - prevA);   // the Type I error not yet spent
      b[k] = bf; a[k] = bf; *kend = static_cast<int>(k + 1); return 0;
    }
    b[k] = bk; a[k] = ak;
    if (wedge) { s0.advance(Ik, -bk, bk, -ak, ak); s1.advance(Ik, -bk, bk, -ak, ak); }
    else { if (!bfix) s0.advance(Ik, mode == 1 ? -inf : ak, bk, nan, nan); s1.advance(Ik, ak, bk, nan, nan); }
    prevA = cumA[k]; prevB = cumB[k];
  }
  return 0;
}

// Maximum information I_max with a_K = b_K for I_k = frac_k I_max (J&T sec. 8.3.2, sec. 31.4.2): search of the root of a_K - b_K, which
// increases with I_max (a larger information needs a higher futility limit to spend the same Type II error at the last analysis). theta = the alternative at which the power 1 - cum_beta[K-1] is required. out_info = I_max.
inline int imax_beta(std::size_t K, const double* frac, int mode, double theta, const double* cumA, const double* cumB, int r, double* out_info) {
  const double aT = mode == 2 ? 0.5 * cumA[K - 1] : cumA[K - 1];
  const double If1 = std::pow((qnorm_up(aT) + qnorm_up(cumB[K - 1])) / theta, 2.0);   // fixed-sample information, J&T eq. (5.1)
  std::vector<double> info(K), b(K), a(K), bfix(K), junk(K);
  if (mode == 1) { std::vector<double> fr(frac, frac + K); bounds_spend(K, fr.data(), 0, cumA, r, bfix.data(), junk.data()); }
  auto g = [&](double imax) {                              // minus the gap a_K - b_K: decreasing in I_max
    for (std::size_t k = 0; k < K; ++k) info[k] = frac[k] * imax;
    int ke; double gap; const int rc = bounds_beta(K, info.data(), mode, theta, cumA, cumB, r, true, b.data(), a.data(), &ke, &gap, mode == 1 ? bfix.data() : nullptr);
    return rc < 0 ? std::numeric_limits<double>::quiet_NaN() : -gap;
  };
  // I_max is not below the information of the fixed-sample test (a_K < b_K there); the upper end of the bracket grows until a_K > b_K
  // (an earlier analysis with a_k >= b_k, code 1 with gap > 0, also means that the information is too large for a last analysis).
  double lo = If1;
  if (!(g(lo) > 0.0)) lo = 0.9 * If1;                    // earlier analyses that spend nothing: the root is If1 itself up to rounding
  if (!(g(lo) > 0.0)) return -3;
  double hi = lo;
  bool ok = false;
  for (int it = 0; it < 60 && !ok; ++it) {
    hi *= 1.1;
    ok = g(hi) < 0.0;
  }
  if (!ok) return -3;
  *out_info = root_decreasing(g, lo, hi, 1e-10);
  return 0;
}

// I_max for a one-sided test with no early stopping to accept H0 (J&T sec. 5.3 and eq. (8.17)-(8.18)): b_k from the Type I error spending
// cum_alpha with no lower boundary (they depend only on the ratios frac_k), I_max such that P_theta(Z_k >= b_k for some k) = 1 - beta.
inline int imax_nofutility(std::size_t K, const double* frac, double theta, const double* cumA, double beta, int r, double* out_info, double* b) {
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> fr(frac, frac + K), a(K, -inf);
  std::vector<double> a0(K);
  const int rc = bounds_spend(K, fr.data(), 0, cumA, r, b, a0.data());
  if (rc != 0) return rc;
  const double If1 = std::pow((qnorm_up(cumA[K - 1]) + qnorm_up(beta)) / theta, 2.0);
  std::vector<double> info(K);
  auto g = [&](double imax) {
    for (std::size_t k = 0; k < K; ++k) info[k] = frac[k] * imax;
    return (1.0 - beta) - total_up(K, info.data(), a.data(), b, theta, r);          // decreasing in I_max
  };
  double lo = If1, hi = 6.0 * If1;
  if (!(g(lo) > 0.0)) lo = 0.9 * If1;                    // earlier analyses that spend nothing: the root is If1 itself up to rounding
  if (!(g(lo) > 0.0)) return -3;
  for (int it = 0; it < 30 && !(g(hi) < 0.0); ++it) hi *= 1.5;   // a power close to the type I error
  if (!(g(hi) < 0.0)) return -3;
  *out_info = root_decreasing(g, lo, hi, 1e-10);
  return 0;
}


// I_max of a test with a fixed boundary family (b_k = c shape_k, or shape_k where free_k = 0) and no futility rule: the boundaries depend on
// the information fractions only (J&T sec. 2.7.1 and sec. 31.3.2, the same scale invariance as for the spending boundaries, sec. 5.3), so b
// is found once from frac; I_max is the information for which the probability of crossing an upper boundary at theta equals 1 - beta
// (J&T sec. 5.3, eq. (8.17)-(8.18) with the boundaries given). mode 1: two-sided symmetric, the lower limits a_k = -b_k stop the trial.
inline int imax_fixed(std::size_t K, const double* frac, int mode, double theta, const double* shape, const int* free_k, double alpha_tail,
                      double beta, int r, double* out_info, double* b) {
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> a(K), aa(K), info(K);
  double c = 0.0;
  const int rc = bounds_const(K, frac, mode, shape, free_k, alpha_tail, r, b, a.data(), &c);
  if (rc != 0) return rc;
  for (std::size_t k = 0; k < K; ++k) aa[k] = mode == 1 ? -b[k] : -inf;
  const double If1 = std::pow((qnorm_up(alpha_tail) + qnorm_up(beta)) / theta, 2.0);   // fixed-sample information, J&T eq. (5.1)
  auto g = [&](double imax, int rr) {
    for (std::size_t k = 0; k < K; ++k) info[k] = frac[k] * imax;
    return (1.0 - beta) - total_up(K, info.data(), aa.data(), b, theta, rr);          // decreasing in I_max
  };
  double lo = If1, hi = 1.6 * If1;
  if (!(g(lo, r) > 0.0)) lo = 0.5 * If1;                 // a boundary below the fixed-sample value (not for the families offered)
  if (!(g(lo, r) > 0.0)) return -3;
  for (int it = 0; it < 30 && !(g(hi, r) < 0.0); ++it) hi *= 1.5;
  if (!(g(hi, r) < 0.0)) return -3;
  *out_info = root_decreasing([&](double x) { return g(x, r); }, lo, hi, 1e-9);
  return 0;
}

// ---- Stage S8 (analysis of a running trial): conditional power, predictive power and stochastic curtailment boundaries.
// Reference test: fixed-sample test rejecting at the final information iK when Z_K >= crit (sides 1) or |Z_K| >= crit (sides 2), crit the
// normal quantile z_alpha or z_{alpha/2}. Given Z_k = z at information ik < iK, Z_K | z ~ N(z sqrt(ik/iK) + theta (iK - ik)/sqrt(iK),
// 1 - ik/iK) (Jennison & Turnbull 2025, "J&T", eq. 11.2).
//   conditional power (kind 0), J&T eq. 11.3 (one-sided) and the display after eq. 11.4 (two-sided), at the drift theta;
//   predictive power (kind 1), flat prior, theta | z ~ N(z / sqrt(ik), 1 / ik) (J&T eq. 11.7-11.9, 11.12): Z_K | z ~ N(z sqrt(iK/ik),
//   (iK - ik)/ik) (eq. 11.8); the two-sided value adds the lower tail P(Z_K <= -crit) in the same way.
inline double cond_power_value(int kind, int sides, double ik, double iK, double crit, double z, double theta) {
  const double d = iK - ik;
  if (!(d > 0.0)) return (sides == 1 ? (z >= crit) : (std::fabs(z) >= crit)) ? 1.0 : 0.0;
  const double sd = std::sqrt(d);
  double up, lo = 0.0;
  if (kind == 0) {
    up = pnorm_std((z * std::sqrt(ik) - crit * std::sqrt(iK) + theta * d) / sd);
    if (sides == 2) lo = pnorm_std((-z * std::sqrt(ik) - crit * std::sqrt(iK) - theta * d) / sd);
  } else {
    up = pnorm_std((z * std::sqrt(iK) - crit * std::sqrt(ik)) / sd);
    if (sides == 2) lo = pnorm_std((-z * std::sqrt(iK) - crit * std::sqrt(ik)) / sd);
  }
  return up + lo;
}

// Stochastic curtailment boundary (Lan, Simon & Halperin 1982; J&T sec. 11.2-11.3): the value of Z_k at which the conditional power at theta
// (kind 0) or the predictive power (kind 1) equals gamma. accept = 0: stop to reject, power >= gamma (J&T eq. 11.4, 11.10; two-sided
// eq. after 11.4 and 11.12, solved for |z| by bisection, theta = 0 for kind 0); accept = 1: stop to accept H0, power <= 1 - gamma
// (J&T eq. 11.5, 11.11; one-sided).
inline double curtail_bound(int kind, int sides, int accept, double ik, double iK, double crit, double theta, double gamma) {
  const double d = iK - ik, sd = std::sqrt(d);
  if (sides == 1) {
    const double q = qnorm_p(accept ? 1.0 - gamma : gamma);
    return kind == 0 ? (crit * std::sqrt(iK) - theta * d + q * sd) / std::sqrt(ik)
                     : (crit * std::sqrt(ik) + q * sd) / std::sqrt(iK);
  }
  double lo = 0.0, hi = 60.0;
  if (cond_power_value(kind, 2, ik, iK, crit, 0.0, theta) >= gamma) return 0.0;
  for (int it = 0; it < 200; ++it) {
    const double mid = 0.5 * (lo + hi);
    (cond_power_value(kind, 2, ik, iK, crit, mid, theta) >= gamma ? hi : lo) = mid;
  }
  return 0.5 * (lo + hi);
}


// ---- Stage S8, analysis after a group-sequential test (J&T 2025, ch. 9). Stage-wise ordering (J&T sec. 9.4, ordering A; Armitage 1957):
// the outcome (t, z) is above (t', z') if t = t' and z >= z', or t < t' and z >= b_t, or t > t' and z <= a_t. With interval continuation
// regions (a_k, b_k), the sub-densities of J&T eq. (9.4)-(9.6) are those of `Stepper` (the recursion of Armitage, McPherson & Rowe 1969).
// Upper tail  P_theta{(T, Z) >= (t, z)} = sum_{k<t} P(exit above at k) + P(continue to t, Z_t >= z)   (J&T sec. 9.4, display after the
// four orderings); lower tail P_theta{(T, Z) <= (t, z)} symmetrically. Only the analyses 1..t enter (the ordering needs no information
// beyond the stopping stage, J&T sec. 9.4 property (ii)).
inline void stagewise_tails(std::size_t t, const double* info, const double* a, const double* b, double theta, double z, int r, double* pu,
                            double* pl) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Stepper st;
  st.theta = theta; st.r = r;
  double su = 0.0, sl = 0.0, up, lo, in;
  for (std::size_t k = 0; k + 1 < t; ++k) {
    st.exits(info[k], a[k], b[k], nan, nan, &up, &lo, &in, 3);
    su += up; sl += lo;
    st.advance(info[k], a[k], b[k], nan, nan);
  }
  st.exits(info[t - 1], a[t - 1], z, nan, nan, &up, &lo, &in, 1);   // continue to t and Z_t >= z
  su += up;
  st.exits(info[t - 1], z, b[t - 1], nan, nan, &up, &lo, &in, 2);   // continue to t and Z_t <= z
  sl += lo;
  *pu = su; *pl = sl;
}

// Stage-wise analysis on stopping at analysis t with Z_t = z (J&T sec. 9.4-9.6): one-sided p-values (theta = 0), two-sided p-value (twice the
// smaller), MLE z / sqrt(I_t) (sec. 9.2), the equal-tailed confidence interval (L, U) with P_L{upper tail} = P_U{lower tail} = alpha / 2
// (eq. 9.14; monotone in theta for this ordering, sec. 9.5) and the median unbiased estimate (sec. 9.6, eq. 9.16 with alpha / 2 = 0.5),
// solved with Brent's method. out: p_upper, p_lower, p_two, mle, mue, ci_lo, ci_hi.
inline void stagewise_inference(std::size_t t, const double* info, const double* a, const double* b, double z, double level, int r,
                                double* out) {
  double pu0, pl0;
  stagewise_tails(t, info, a, b, 0.0, z, r, &pu0, &pl0);
  const double mle = z / std::sqrt(info[t - 1]), w = 12.0 / std::sqrt(info[0]), lo = mle - w, hi = mle + w, tail = 0.5 * (1.0 - level);
  auto up_tail = [&](double th, int g) { double u, l; stagewise_tails(t, info, a, b, th, z, g, &u, &l); return u; };
  auto lo_tail = [&](double th, int g) { double u, l; stagewise_tails(t, info, a, b, th, z, g, &u, &l); return l; };
  out[0] = pu0; out[1] = pl0; out[2] = std::min(1.0, 2.0 * std::min(pu0, pl0)); out[3] = mle;
  out[4] = root_chord([&](double th, int g) { return 0.5 - up_tail(th, g); }, lo, hi, r, 1e-10);
  out[5] = root_chord([&](double th, int g) { return tail - up_tail(th, g); }, lo, hi, r, 1e-10);
  out[6] = root_chord([&](double th, int g) { return lo_tail(th, g) - tail; }, lo, hi, r, 1e-10);
}

// ---- Stage S8, repeated confidence intervals and repeated p-values (J&T 2025, ch. 10). The parent test is a two-sided group-sequential test
// with Type I error alpha and critical values c_k(alpha) (|Z_k(theta_0)| >= c_k rejects, eq. 10.3); the RCI of analysis k is
// (Z_k -+ c_k(alpha)) / sqrt(I_k) (eq. 10.5) and the repeated p-value is the alpha at which c_k(alpha) = |z_k| (sec. 10.4).
// The constant c of a fixed family depends on all K planned analyses: the arrays hold j analyses and `at` (1-based) is the analysis wanted.
// kind 0: spending parent test (cumulative one-tail spending f(frac_i) of alpha / 2, `spend_value`; boundaries `bounds_spend`, J&T sec. 8.2
// and 31.4.1); kind 1: fixed family (`bounds_const`). For kind 0 only the analyses 1..at matter (the boundary of an analysis does not depend on later ones).
inline double rci_crit(std::size_t j, std::size_t at, const double* info, int kind, int family, double par, const double* frac, const double* shape,
                       const int* free_k, double alpha, int r) {
  std::vector<double> b(j), a(j);
  if (kind == 0) {
    std::vector<double> cum(j);
    for (std::size_t i = 0; i < j; ++i) cum[i] = spend_value(family, par, 0.5 * alpha, frac[i]);
    bounds_spend(j, info, 1, cum.data(), r, b.data(), a.data());
  } else {
    double c;
    bounds_const(j, info, 1, shape, free_k, 0.5 * alpha, r, b.data(), a.data(), &c);
  }
  return b[at - 1];
}

// out: c_j(alpha) and the repeated p-value of z at analysis j (root of c_j(alpha) = |z| in log alpha on (1e-12, 0.99); p is returned at
// the end of that range when |z| lies beyond it).
inline void rci_inference(std::size_t j, std::size_t at, const double* info, int kind, int family, double par, const double* frac, const double* shape,
                          const int* free_k, double alpha, double z, int r, double* out) {
  out[0] = rci_crit(j, at, info, kind, family, par, frac, shape, free_k, alpha, r);
  const double az = std::fabs(z);
  const double x = root_decreasing([&](double lx) { return rci_crit(j, at, info, kind, family, par, frac, shape, free_k, std::exp(lx), r) - az; },
                                   std::log(1e-12), std::log(0.99), 1e-12);
  out[1] = std::exp(x);
}

}  // namespace gs
}  // namespace survcore
