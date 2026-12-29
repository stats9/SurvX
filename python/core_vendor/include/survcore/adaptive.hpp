// SurvX core: adaptive two-stage designs, stage S9 of plan step R8b (`docs/R8B_POWER_DESIGN.md`, sections 7 and 8): levels of the
// combination tests (Fisher's product test, weighted and unweighted; the weighted inverse normal test) and of the circular conditional
// error function, the conditional error functions, and the conditional rejection probability of a group-sequential design.
// Sources: Wassmer & Brannath (2016, "W&B"), ch. 6; Jennison & Turnbull (2025, "J&T"), ch. 23.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "survcore/gsdesign.hpp"

namespace survcore {
namespace ad {

// Weighted Fisher product statistic p1 p2^w <= c (w = 1: Fisher's product test, W&B sec. 6.2.2; w != 1: sec. 6.2.3). For independent
// uniform p-values and c <= alpha1 (the non-stochastic curtailment condition, W&B sec. 6.2.2) every continuation point rejects when
// p2 <= (c / p1)^(1 / w), so that:
//   level(alpha1, alpha0, c, w) = alpha1 + int_{alpha1}^{alpha0} (c / x)^(1 / w) dx          W&B eq. (6.1), (6.4) for w = 1, (6.5)
//   cdf(c, w) = P(p1 p2^w <= c) = c + int_c^1 (c / x)^(1 / w) dx          (W&B eq. (6.3) for w = 1: c (1 - log c))
inline double power_integral(double lo, double hi, double w) {   // int_lo^hi x^(-1/w) dx
  if (!(hi > lo)) return 0.0;
  if (w == 1.0) return std::log(hi / lo);
  const double e = 1.0 - 1.0 / w;
  return (std::pow(hi, e) - std::pow(lo, e)) / e;
}
inline double fisher_level(double alpha1, double alpha0, double c, double w) {
  return alpha1 + std::pow(c, 1.0 / w) * power_integral(alpha1, alpha0, w);
}
inline double fisher_cdf(double c, double w) { return c + std::pow(c, 1.0 / w) * power_integral(c, 1.0, w); }

// Level of the weighted inverse normal test (W&B eq. (6.7), (6.8)): reject at stage 1 if p1 <= alpha1, retain if p1 > alpha0, otherwise
// reject if w1 z1 + w2 z2 >= u. Z1 and w1 Z1 + w2 Z2 follow the two-stage group-sequential canonical process with information fractions
// w1^2 and 1 (W&B sec. 6.2.4), so the level is the total upper crossing probability of the recursion of stage S5.
inline double invnormal_level(double alpha1, double alpha0, double u, double w1, int r) {
  const double info[2] = {w1 * w1, 1.0};
  const double a[2] = {alpha0 >= 1.0 ? -std::numeric_limits<double>::infinity() : qnorm_up(alpha0), u};
  const double b[2] = {alpha1 <= 0.0 ? std::numeric_limits<double>::infinity() : qnorm_up(alpha1), u};   // alpha1 = 0: no early rejection
  return gs::total_up(2, info, a, b, 0.0, r);
}

// Gauss-Legendre nodes and weights on (-1, 1) by Newton iteration on the Legendre polynomial (formulas: Abramowitz & Stegun 25.4.29;
// Press et al. 2007, Numerical Recipes, 3rd ed.), n = 16.
struct GaussLegendre {
  double x[16], w[16];
  GaussLegendre() {
    const int n = 16;
    for (int i = 0; i < n / 2; ++i) {
      double z = std::cos(3.14159265358979323846 * (i + 0.75) / (n + 0.5)), pp = 0.0;
      for (int it = 0; it < 100; ++it) {
        double p1 = 1.0, p2 = 0.0;
        for (int j = 0; j < n; ++j) { const double p3 = p2; p2 = p1; p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1.0); }
        pp = n * (z * p1 - p2) / (z * z - 1.0);
        const double dz = p1 / pp;
        z -= dz;
        if (std::fabs(dz) < 1e-15) break;
      }
      x[i] = -z; x[n - 1 - i] = z;
      w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
  }
};

// Circular conditional error function of Proschan & Hunsberger (1995) (W&B eq. (6.10)): A(p1) = 1 - Phi(sqrt(u^2 - z1^2)) for
// alpha1 < p1 <= alpha0 (alpha0 <= 0.5), u = z_{1-alpha1}, z1 = Phi^-1(1 - p1); 1 for p1 <= alpha1; 0 for p1 > alpha0.
inline double cef_circular(double p1, double alpha1, double alpha0) {
  if (p1 <= alpha1) return 1.0;
  if (p1 > alpha0) return 0.0;
  const double u = qnorm_up(alpha1), z1 = qnorm_up(p1), d = u * u - z1 * z1;
  return pnorm_up(std::sqrt(d > 0.0 ? d : 0.0));
}

// Level condition (6.9) of the circular conditional error function: alpha1 + int_{alpha1}^{alpha0} A(p1) dp1 = alpha. In the variable
// z = u - s^2 the integrand is smooth (u^2 - z^2 = s^2 (2u - s^2)), composite Gauss-Legendre, 8 panels of 16 points.
inline double circular_level(double alpha1, double alpha0) {
  static const GaussLegendre gl;
  const double u = qnorm_up(alpha1), z0 = qnorm_up(alpha0), smax = std::sqrt(u - z0);
  const int panels = 8;
  double sum = 0.0;
  for (int pnl = 0; pnl < panels; ++pnl) {
    const double lo = smax * pnl / panels, hi = smax * (pnl + 1) / panels, mid = 0.5 * (lo + hi), half = 0.5 * (hi - lo);
    for (int i = 0; i < 16; ++i) {
      const double s = mid + half * gl.x[i], z = u - s * s;
      const double dens = 0.3989422804014327 * std::exp(-0.5 * z * z);
      sum += half * gl.w[i] * 2.0 * s * dens * (pnorm_up(s * std::sqrt(2.0 * u - s * s)));
    }
  }
  return alpha1 + sum;
}

// Conditional power of a two-stage adaptive design (W&B sec. 7.1.1, eq. (7.2)): with one-sided stage-wise p-values p_k = 1 - Phi(Z_k),
// Z_k ~ N(theta sqrt(I_k), 1) and the conditional error function value A = A(p1), the null hypothesis is rejected at the end if
// Z_2 >= Phi^-1(1 - A), so CP = 1 - Phi(Phi^-1(1 - A) - theta sqrt(I_2)) = Phi(theta sqrt(I_2) + Phi^-1(A)). A = 1: the first stage has rejected
// (CP = 1); A = 0: the trial stops with retention (CP = 0).
inline double cond_power(double A, double theta, double info2) {
  if (A >= 1.0) return 1.0;
  if (A <= 0.0) return 0.0;
  return pnorm_std(theta * std::sqrt(info2) + qnorm_p(A));
}

// Second-stage information that gives the target conditional power cp at theta > 0 (W&B sec. 7.3, eq. (7.4)):
// I_2 = ((Phi^-1(cp) + Phi^-1(1 - A)) / theta)^2, bounded by [imin, imax] (eq. (7.6), sec. 7.4.2). Not valid for cp <= A (the target is met
// already without information: imin) nor for theta <= 0 (no finite information reaches cp: imax). A outside (0, 1): no second stage, NaN.
inline double reassess_info(double A, double theta, double cp, double imin, double imax) {
  if (!(A > 0.0 && A < 1.0)) return std::numeric_limits<double>::quiet_NaN();
  if (!(theta > 0.0)) return imax;
  if (cp <= A) return imin;
  const double s = (qnorm_p(cp) - qnorm_p(A)) / theta, I2 = s * s;
  return I2 < imin ? imin : (I2 > imax ? imax : I2);
}

// Inverse of the conditional error function in the continuation region: the first-stage p-value p1 with A(p1) = A (W&B eq. (6.10)-(6.11),
// solved for p1): test 0 Fisher p1 = c / A^w; test 1 inverse normal z1 = (u - w2 Phi^-1(1 - A)) / w1, p1 = 1 - Phi(z1); test 2 circular
// z1 = sqrt(u^2 - Phi^-1(1 - A)^2), only for A <= 1/2 (NaN otherwise). The value is not clipped to (alpha1, alpha0].
inline double cef_inverse(int test, double A, double crit, double w) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  if (test == 0) return crit / std::pow(A, w);
  const double zA = -qnorm_p(A);                      // Phi^-1(1 - A)
  if (test == 1) return pnorm_std(-(crit - std::sqrt(1.0 - w * w) * zA) / w);
  if (!(A <= 0.5) || !(zA < crit)) return nan;
  return pnorm_std(-std::sqrt(crit * crit - zA * zA));
}


// Levels of a two-stage combination test (W&B ch. 6; see sc_ad_levels in survcore.h for the modes). Returns 0, or -3 when no design exists.
inline int design_levels(int test, int mode, double alpha, double alpha0, double par, double w, int r, double* out) {
  const double eps = 1e-12;
  const double top = std::min(alpha, alpha0 * (1.0 - 1e-9));
  if (test == 0) {
    // a decreasing function of c is solved on the scale y = log c (c may be far below 1e-3 at small levels)
    auto croot = [&](auto fc, double hi) {
      return std::exp(gs::root_decreasing([&](double y) { return fc(std::exp(y)); }, -700.0, std::log(hi), 1e-14));
    };
    auto cmin = [&](double a) {                         // c such that the cdf of the product statistic equals a (0 < c < a)
      return croot([&](double c) { return a - ad::fisher_cdf(c, w); }, a);
    };
    double a1, c;
    if (mode == 0) {
      a1 = par;
      if (!(a1 < alpha0)) return -3;
      if (ad::fisher_level(a1, alpha0, a1, w) < alpha) return -3;
      c = croot([&](double x) { return alpha - ad::fisher_level(a1, alpha0, x, w); }, a1);
    } else if (mode == 1) {
      c = cmin(alpha);
      auto g = [&](double x) { return alpha - ad::fisher_level(x, alpha0, c, w); };
      if (alpha0 >= 1.0) a1 = c;
      else {
        if (!(c < top) || g(top) > 0.0) return -3;
        a1 = gs::root_decreasing(g, c, top, 1e-14);
      }
    } else {
      auto g = [&](double x) { const double cx = cmin(x); return alpha - ad::fisher_level(x, alpha0, cx, w); };
      if (g(top) > 0.0) return -3;
      a1 = gs::root_decreasing(g, eps * alpha, top, 1e-14);
      c = cmin(a1);
    }
    out[0] = a1; out[1] = c; out[2] = ad::fisher_cdf(c, w);
    return 0;
  }
  if (test == 1) {
    auto total = [&](double a1, double u) { return ad::invnormal_level(a1, alpha0, u, w, r); };
    double a1, u;
    if (mode == 0) {
      a1 = par;
      if (!(a1 < alpha0)) return -3;
      auto f = [&](double x) { return total(a1, x) - alpha; };
      if (!(f(-6.0) > 0.0)) return -3;
      u = gs::root_decreasing(f, -6.0, 10.0, 1e-11);
    } else if (mode == 1) {
      u = qnorm_up(alpha);
      if (alpha0 >= 1.0) { out[0] = 0.0; out[1] = u; out[2] = alpha; return 0; }
      auto g = [&](double x) { return alpha - total(x, u); };
      if (g(top) > 0.0) return -3;
      a1 = gs::root_decreasing(g, eps, top, 1e-11);
    } else {
      auto g = [&](double x) { return alpha - total(x, qnorm_up(x)); };
      if (g(top) > 0.0) return -3;
      a1 = gs::root_decreasing(g, eps, top, 1e-11);
      u = qnorm_up(a1);
    }
    out[0] = a1; out[1] = u; out[2] = pnorm_up(u);
    return 0;
  }
  auto g = [&](double x) { return alpha - ad::circular_level(x, alpha0); };
  if (g(top) > 0.0 || !(g(eps) > 0.0)) return -3;
  const double a1 = gs::root_decreasing(g, eps, top, 1e-12);
  out[0] = a1; out[1] = qnorm_up(a1); out[2] = std::numeric_limits<double>::quiet_NaN();
  return 0;
}

// ---- slice 3: overall p-values, repeated p-values, confidence bounds and point estimates (W&B ch. 8) ----

// Overall p-value of the stage-wise ordering (W&B eq. (8.1), Brannath, Posch and Bauer 2002) of the observed stage-wise p-values (p1, p2) of a
// two-stage combination test with rejection level a1 (0 = none), retention level a0 (1 = none): p1 if the trial stops at the first stage
// (p1 <= a1 or p1 > a0), otherwise a1 + P(a1 < P1 <= a0, C(P1, P2) <= C(p1, p2)) for independent uniform P1, P2.
// Fisher (weighted: exponent w): a1 + int_{a1}^{a0} min(1, (c / x)^(1 / w)) dx with c = p1 p2^w (eq. (8.2) for w = 1);
// inverse normal (weight w1 of the first stage): the level (eq. (6.8)) of the test with critical value w1 z1 + w2 z2 (sec. 8.1.1, equal to the
// stage-wise ordering p-value of a group-sequential test with information fractions w1^2 and 1).
inline double pvalue_stage(int test, double p1, double p2, double a1, double a0, double w, int r) {
  if (!(p1 > a1 && p1 <= a0)) return p1;
  if (test == 0) {
    const double c = p1 * std::pow(p2, w);
    if (c <= 0.0) return a1;                             // the limit c -> 0 (p-values below the smallest number)
    const double m = c < a1 ? a1 : (c > a0 ? a0 : c);
    return a1 + (m - a1) + std::pow(c, 1.0 / w) * power_integral(m, a0, w);
  }
  const double u = w * qnorm_up(p1) + std::sqrt(1.0 - w * w) * qnorm_up(p2);
  return invnormal_level(a1, a0, u, w, r);
}

// Family of levels for the repeated p-value and repeated confidence bounds (W&B sec. 8.1.2, 8.2.2; extension where noted). The levels of a design
// at level alpha (a1, a0) define the ratios rho1 = a1 / alpha and rho0 = a0 / alpha (a0 = 1: rho0 = infinity); the level-gamma design has
// first-stage level rho1 gamma and retention level min(1, rho0 gamma) (the construction of W&B sec. 8.1.2 for Fisher's test) and the critical
// value from the level condition (6.1). For Fisher's test, if rho1 gamma is below the smallest first-stage level that is compatible with the
// non-stochastic curtailment condition c <= alpha1 the latter is used (W&B eq. (8.6)); when the design itself has the first-stage level
// alpha1 = c (`intr`, the case treated in W&B sec. 8.1.2 with alpha0 = 1) the family is always alpha1(gamma) = c(gamma), eq. (8.5).
// The family at gamma = alpha is the design itself.
// Extension (project rule 10(c)): the family for the weighted Fisher and inverse normal tests with futility is a choice of the construction (the
// book states that the family is not unique); the repeated quantities are valid for any choice that is increasing in gamma.
inline int family_levels(int test, double gamma, double rho1, double rho0, bool intr, double w, int r, double* a1, double* a0, double* crit) {
  const double a0g = std::isinf(rho0) ? 1.0 : std::min(1.0, rho0 * gamma);
  double out[3];
  if (!(rho1 > 0.0)) {                                  // no early rejection: the critical value from the level of the test with retention level a0g
    const int rc = design_levels(test, 1, gamma, a0g, 0.0, w, r, out);
    if (rc != 0) return rc;
    *a1 = out[0]; *a0 = a0g; *crit = out[1];
    return 0;
  }
  double a1g = rho1 * gamma;
  if (!(a1g < a0g)) a1g = a0g * (1.0 - 1e-9);
  if (test == 0) {
    const double top = std::min(gamma, a0g * (1.0 - 1e-9));
    if (intr || fisher_level(a1g, a0g, a1g, w) < gamma) {   // intrinsic boundary c = a1 (eq. (8.5), (8.6)): smallest a1 with c = a1
      auto g = [&](double y) { const double x = std::exp(y); return gamma - fisher_level(x, a0g, x, w); };   // on the log scale: levels as small as 1e-12
      if (g(std::log(top)) > 0.0) return -3;
      a1g = std::min(top, std::exp(gs::root_decreasing(g, -700.0, std::log(top), 1e-14)) * (1.0 + 1e-9));
    }
  }
  const int rc = design_levels(test, 0, gamma, a0g, a1g, w, r, out);
  if (rc != 0) return rc;
  *a1 = out[0]; *a0 = a0g; *crit = out[1];
  return 0;
}

// Fisher design whose first-stage level is the intrinsic boundary c (alpha1 = c): the family of eq. (8.5) applies.
inline bool is_intrinsic(int test, double alpha, double alpha1, double alpha0, double w) {
  if (test != 0 || !(alpha1 > 0.0)) return false;
  double out[3];
  if (design_levels(0, 0, alpha, alpha0, alpha1, w, 18, out) != 0) return false;
  return std::fabs(out[1] - alpha1) <= 1e-8 * alpha1;
}

// is the stage-2 outcome (p1, p2) (or the stage-1 outcome when p2 is NaN) in the rejection region of the level-gamma design? Infeasible families
// count as rejection (the level-gamma test cannot hold the level and would reject at least as much).
inline bool in_region(int test, double gamma, double rho1, double rho0, bool intr, double w, int r, double p1, double p2) {
  double a1, a0, c;
  if (family_levels(test, gamma, rho1, rho0, intr, w, r, &a1, &a0, &c) != 0) return true;
  if (p1 <= a1) return true;
  if (std::isnan(p2)) return false;
  if (p1 > a0) return false;
  if (test == 0) return p1 * std::pow(p2, w) <= c;
  return w * qnorm_up(p1) + std::sqrt(1.0 - w * w) * qnorm_up(p2) >= c;
}

// Repeated p-value (eq. (8.3)-(8.4)): the supremum of the levels gamma at which the outcome is outside the rejection region R_gamma (stage 1:
// p2 NaN). Located on a grid of 30 points on the logit scale from 1e-12 to 1 - 1e-6 (monotone or not), then refined by bisection in the
// bracket of the largest gamma that does not reject; 1e-12 when the outcome rejects at every grid level, the upper end when none does.
inline double repeated_pvalue(int test, double rho1, double rho0, bool intr, double w, int r, double p1, double p2) {
  const int G = 30;
  const double lo = std::log(1e-12), hi = -std::log(1e-6);
  auto gam = [&](double u) { return 1.0 / (1.0 + std::exp(-u)); };
  int j = G;
  for (; j >= 0; --j) {
    const double u = lo + (hi - lo) * j / G;
    if (!in_region(test, gam(u), rho1, rho0, intr, w, r, p1, p2)) break;
  }
  if (j < 0) return 1e-12;
  if (j == G) return gam(hi);
  double a = lo + (hi - lo) * j / G, b = lo + (hi - lo) * (j + 1) / G;   // a: not rejected, b: rejected
  for (int it = 0; it < 45; ++it) {
    const double m = 0.5 * (a + b);
    if (in_region(test, gam(m), rho1, rho0, intr, w, r, p1, p2)) b = m; else a = m;
  }
  return gam(0.5 * (a + b));
}

// Lower confidence bounds of theta from the stage-wise estimates and standard errors (W&B sec. 8.2; stage-wise p-values
// p_k,i = 1 - Phi((est_k - theta_i) / se_k), the same combination test for every theta_i).
// Exact bound (sec. 8.2.1, eq. (8.7)-(8.8)): stopped at the first stage (p1 <= a1 or p1 > a0, p1 = p_1,0): est1 - z_{1-gamma} se1; otherwise the
// root theta_i of Q_i = gamma, with the stage-wise p-value Q_i (eq. (8.1)) of the shifted p-values and the shifted levels
// a_{1,i} = 1 - Phi(z_{1-a1} - theta_i / se1), a_{0,i} likewise (eq. (8.8)); Q_i increases in theta_i.
inline double bound_exact(int test, double gamma, double a1, double a0, double w, int r, double est1, double se1, double est2, double se2) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double p10 = pnorm_up((est1 - 0.0) / se1);
  if (p10 <= a1 || p10 > a0) return est1 - qnorm_up(gamma) * se1;
  if (std::isnan(est2) || std::isnan(se2)) return nan;
  const double u1 = a1 <= 0.0 ? std::numeric_limits<double>::infinity() : qnorm_up(a1);
  const double u0 = a0 >= 1.0 ? -std::numeric_limits<double>::infinity() : qnorm_up(a0);
  auto Q = [&](double th) {
    const double a1i = std::isinf(u1) ? 0.0 : pnorm_up(u1 - th / se1);
    const double a0i = std::isinf(u0) ? 1.0 : pnorm_up(u0 - th / se1);
    const double z1 = (est1 - th) / se1, z2 = (est2 - th) / se2, p1 = pnorm_up(z1);
    // inverse normal test: the statistic from the z-values themselves, since the p-values reach 0 and 1 far from the estimates
    if (test == 1) return p1 > a1i && p1 <= a0i ? invnormal_level(a1i, a0i, w * z1 + std::sqrt(1.0 - w * w) * z2, w, r) : p1;
    return pvalue_stage(test, p1, pnorm_up(z2), a1i, a0i, w, r);
  };
  const double s = std::max(se1, se2);
  const double lo = std::min(est1, est2) - 20.0 * s, hi = std::max(est1, est2) + 20.0 * s;
  auto f = [&](double th) { return gamma - Q(th); };
  if (!(f(lo) > 0.0 && f(hi) < 0.0)) return nan;
  return gs::root_decreasing(f, lo, hi, 1e-12);
}

// Repeated lower bounds at the confidence level 1 - gamma (sec. 8.2.2): stage 1 est1 - z_{1-a1(gamma)} se1; stage 2 min{ est1 - z_{1-a0(gamma)} se1
// (if a0(gamma) < 1), the root theta_i of C(p_1,i, p_2,i) = c(gamma) }; the latter is explicit for the inverse normal test (eq. (8.10)) and
// solved by root finding for Fisher's test. Levels from the family of the design (family_levels).
inline int bound_repeated(int test, double gamma, double rho1, double rho0, bool intr, double w, int r, double est1, double se1, double est2, double se2,
                          double* l1, double* l2) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  *l1 = nan; *l2 = nan;
  double a1, a0, c;
  const int rc = family_levels(test, gamma, rho1, rho0, intr, w, r, &a1, &a0, &c);
  if (rc != 0) return rc;
  *l1 = a1 <= 0.0 ? -std::numeric_limits<double>::infinity() : est1 - qnorm_up(a1) * se1;
  if (std::isnan(est2) || std::isnan(se2)) return 0;
  double l0 = std::numeric_limits<double>::infinity();
  if (a0 < 1.0) l0 = est1 - qnorm_up(a0) * se1;
  double lq;
  if (test == 1) {                                      // eq. (8.10); w2 = sqrt(1 - w1^2), the weights of the combination test
    const double w2 = std::sqrt(1.0 - w * w), ww = w / se1 + w2 / se2;
    const double tt = (w / se1 * est1 + w2 / se2 * est2) / ww;
    lq = tt - c / ww;
  } else {                                              // Fisher: p_1,i p_2,i^w = c, decreasing in theta_i
    const double s = std::max(se1, se2);
    auto f = [&](double th) {
      const double p1 = pnorm_up((est1 - th) / se1), p2 = pnorm_up((est2 - th) / se2);
      return p1 * std::pow(p2, w) - c;                  // increasing in theta: negate for the decreasing root finder
    };
    auto g = [&](double th) { return -f(th); };
    const double lo = std::min(est1, est2) - 40.0 * s, hi = std::max(est1, est2) + 40.0 * s;
    lq = (g(lo) > 0.0 && g(hi) < 0.0) ? gs::root_decreasing(g, lo, hi, 1e-12) : nan;
  }
  *l2 = std::min(l0, lq);
  return 0;
}


// ---- slice 4: Fisher's product test with any number of stages (W&B sec. 6.5, eq. (6.19); Bauer & Kohne 1994; Wassmer 1999) ----
// Stage k rejects when p_1 ... p_k <= c_k and stops with retention when p_k > a0_k (k < K; a0_k = 1: no futility rule). Exact evaluation of the
// stage-wise error probabilities P_k of eq. (6.19) (the nested integral): with L = log(p_1 ... p_j) the density g_j of the product s = exp(L) (in the variable L) on the event that the
// trial continues through stage j is a piecewise polynomial of degree j - 1 (g_1 = 1 on (log c_1, log a0_1]), and
//   g_{j+1}(T) = int_{max(T - log a0_{j+1}, lo_j)}^{hi_j} g_j(L) dL   for T > log c_{j+1},
//   P_{j+1}    = int g_j(L) min(exp(L), c_{j+1}) dL           (p_{j+1} <= c_{j+1} / (p_1 ... p_j) unrestricted by a0_{j+1}, as in (6.19)).
// The polynomial pieces are integrated in closed form, the last integral (polynomial times exponential) by 16-point Gauss-Legendre on each piece.
// The nested integral replaces the closed form of Wassmer (1999b) (rule 10(c): same quantity, computed by a different route; checked against
// the closed form of the one-stage case, W&B eq. (6.3), and against the two-stage level (6.4)).
struct PolyPiece { double a, b, o; std::vector<double> c; };   // on (a, b): sum_k c[k] (x - o)^k
inline double piece_eval(const PolyPiece& q, double x) { double v = 0.0; for (std::size_t k = q.c.size(); k-- > 0;) v = v * (x - q.o) + q.c[k]; return v; }
inline double piece_anti(const PolyPiece& q, double x) {       // int_o^x of the piece
  double v = 0.0; const double d = x - q.o;
  for (std::size_t k = q.c.size(); k-- > 0;) v = (v + q.c[k] / (k + 1.0)) * d;
  return v;
}

// P_k, k = 1..K, for thresholds c[k] on the product and retention levels a0[k] (k < K; a0 may have K - 1 entries). Returns 0, or -1 when c_k <= 0.
inline int fisher_multi_probs(int K, const double* c, const double* a0, double* P) {
  static const GaussLegendre gl;
  const double ninf = -std::numeric_limits<double>::infinity();
  for (int k = 0; k < K; ++k) if (!(c[k] > 0.0 && c[k] <= 1.0)) return -1;
  P[0] = c[0];
  std::vector<PolyPiece> g;
  double lo = std::log(c[0]), hi = a0 && K > 1 ? std::log(a0[0]) : 0.0;
  if (K > 1 && lo < hi) g.push_back({lo, hi, lo, {1.0}}); else lo = hi = 0.0;
  for (int j = 1; j < K; ++j) {
    const double lc = std::log(c[j]);
    // P_{j+1}: pieces of g_j split at log c_{j+1}
    double Pj = 0.0;
    for (const auto& q : g) {
      double seg[3] = {q.a, std::min(std::max(lc, q.a), q.b), q.b};
      for (int s = 0; s < 2; ++s) {
        const double x0 = seg[s], x1 = seg[s + 1];
        if (!(x1 > x0)) continue;
        if (s == 1) { Pj += c[j] * (piece_anti(q, x1) - piece_anti(q, x0)); continue; }   // L > log c: probability c / s, times ds = s dL
        const double mid = 0.5 * (x0 + x1), half = 0.5 * (x1 - x0);                      // L <= log c: the product is already below c, ds = s dL
        for (int i = 0; i < 16; ++i) { const double x = mid + half * gl.x[i]; Pj += half * gl.w[i] * piece_eval(q, x) * std::exp(x); }
      }
    }
    P[j] = Pj;
    if (j == K - 1) break;
    // g_{j+1}: M - G(T + d), d = -log a0_{j+1}
    const double d = -std::log(a0[j]);
    double M = 0.0; std::vector<double> cum;
    for (const auto& q : g) { cum.push_back(M); M += piece_anti(q, q.b) - piece_anti(q, q.a); }
    std::vector<PolyPiece> ng;
    const double nhi = hi - d, nlo = lc;
    if (!g.empty() && nlo < nhi) {
      if (g.front().a - d > nlo) ng.push_back({nlo, std::min(g.front().a - d, nhi), nlo, {M}});   // T + d below the support: the whole mass
      for (std::size_t i = 0; i < g.size(); ++i) {
        const PolyPiece& q = g[i];
        PolyPiece r{std::max(q.a - d, nlo), std::min(q.b - d, nhi), q.o - d, {}};
        if (!(r.b > r.a)) continue;
        r.c.assign(q.c.size() + 1, 0.0);
        r.c[0] = M - cum[i] + piece_anti(q, q.a);
        for (std::size_t k = 0; k < q.c.size(); ++k) r.c[k + 1] = -q.c[k] / (k + 1.0);
        ng.push_back(r);
      }
    }
    if (ng.empty()) { g.clear(); lo = hi = 0.0; } else { g.swap(ng); lo = nlo; hi = nhi; }
    (void)ninf;
  }
  return 0;
}

// Local level of a product of k uniforms at the threshold c: P(p_1 ... p_k <= c) = c sum_{j<k} (-log c)^j / j! (the survival function of
// chi-square with 2k degrees of freedom at -2 log c; W&B sec. 6.5), and its inverse.
inline double fisher_local_level(int k, double c) {
  const double l = -std::log(c); double term = 1.0, sum = 1.0;
  for (int j = 1; j < k; ++j) { term *= l / j; sum += term; }
  return c * sum;
}
inline double fisher_local_c(int k, double level) {
  return std::exp(gs::root_decreasing([&](double y) { return level - fisher_local_level(k, std::exp(y)); }, -700.0, 0.0, 1e-14));
}

// Thresholds c_1..c_K of a K-stage Fisher design at the overall level alpha (retention levels a0[0..K-2], 1 = none), by the method
// (rpact names, Wassmer 1999 / W&B sec. 6.5): mode 0 "user": cumulative error spending par[0..K-1] (P_k = par[k] - par[k-1], par[K-1] = alpha);
// mode 1 "equalAlpha": equal local levels at all stages (c_1 = level, c_k from fisher_local_c); mode 2 "fullAlpha": local level alpha at the last
// stage and equal local levels at the others, the common level solved so that sum P_k = alpha. P[0..K-1] receives the stage-wise errors.
// Returns 0, or -3 when no design exists.
inline int fisher_multi_design(int K, int mode, double alpha, const double* a0, const double* par, double* c, double* P) {
  if (K < 1) return -3;
  const double none[1] = {1.0};
  (void)none;
  auto total_equal = [&](double x, bool last_full) {
    for (int k = 0; k < K; ++k) c[k] = fisher_local_c(k + 1, (last_full && k == K - 1) ? alpha : x);
    if (fisher_multi_probs(K, c, a0, P) != 0) return std::numeric_limits<double>::quiet_NaN();
    double t = 0.0; for (int k = 0; k < K; ++k) t += P[k];
    return t;
  };
  if (mode == 0) {
    double prev = 0.0;
    for (int k = 0; k < K; ++k) {
      const double inc = par[k] - prev;
      if (!(inc >= 0.0)) return -3;
      if (k == 0) { c[0] = std::max(par[0], 1e-300); }
      else {
        if (inc == 0.0) { c[k] = 1e-300; }
        else {
          auto f = [&](double y) {
            c[k] = std::exp(y);
            double Pk[32]; fisher_multi_probs(k + 1, c, a0, Pk);
            return inc - Pk[k];
          };
          if (f(0.0) > 0.0) return -3;
          c[k] = std::exp(gs::root_decreasing(f, -690.0, 0.0, 1e-14));
        }
      }
      prev = par[k];
    }
    if (fisher_multi_probs(K, c, a0, P) != 0) return -3;
    return 0;
  }
  if (K == 1) { c[0] = alpha; P[0] = alpha; return 0; }
  const bool full = (mode == 2);
  bool nofut = true;
  for (int k = 0; k < K - 1; ++k) if (a0[k] < 1.0) nofut = false;
  if (full && nofut) {                    // without futility rule the thresholds are equal (Bauer and Kohne 1994): the product is non-increasing in k, so
    const double cc = fisher_local_c(K, alpha);      // P(reject at some stage) = P(p_1 ... p_K <= cc) = alpha
    for (int k = 0; k < K; ++k) c[k] = cc;
    return fisher_multi_probs(K, c, a0, P) == 0 ? 0 : -3;
  }
  auto f = [&](double x) { return alpha - total_equal(x, full); };
  const double lo = alpha * 1e-6, hi = alpha;
  if (!(f(lo) > 0.0)) return -3;
  if (f(hi) > 0.0) return -3;
  const double x = gs::root_decreasing(f, lo, hi, 1e-14);
  total_equal(x, full);
  return 0;
}

}  // namespace ad
}  // namespace survcore
