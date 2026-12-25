// SurvX core: sample size and power for survival and competing-risks comparisons (plan step R8b).
#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "survcore/rounding.hpp"
#include "survcore/summaries.hpp"

namespace survcore {

// ------------------------------------------------------------------------------------------------
// Number of events for a given power, or power for a given number of events, of the comparison of two groups.
//   method 0: Schoenfeld (1983), Biometrics 39:499-503, eq. (1): d = (z_b + z_{1-a})^2 / (p_A p_B (log Delta)^2) for the partial-likelihood
//     score (log-rank) test, p_A, p_B the allocation proportions. The same form with the cause-specific hazard ratio is Pintilie (2002),
//     Stat Med 21:3317-3324, eq. (3) (equal allocation), and with the subdistribution hazard ratio Latouche, Porcher & Chevret (2004),
//     Stat Med 23:3263-3274, eq. (3).
//   method 1: Freedman (1982), Stat Med 1:121-129, formula (2): d = (z_1 + z_2)^2 (1 + Delta)^2 / (1 - Delta)^2, equal allocation only
//     (p_A = 1/2; other allocations return -8: the paper gives none).
//   method 2: Hsieh & Lavori (2000), Control Clin Trials 21:552-560, eq. (2): d = (z_{1-a} + z_{1-b})^2 / (sigma^2 (log Delta)^2) for the
//     score test of one covariate of a Cox model, which need not be binary; here p_alloc is the variance sigma^2 of the covariate (> 0)
//     and Delta the hazard ratio for a one-unit change. With a binary covariate sigma^2 = p_A p_B and eq. (2) is method 0.
//     vif = 1 / (1 - R^2), R^2 from the regression of the covariate on the other covariates of the model (Hsieh & Lavori 2000,
//     section "Variance inflation factor": D = D_1 / (1 - R^2)); the same factor multiplies method 0 for a binary covariate.
//   Two-sided tests use z_{1-a/2} (Pintilie eq. 3, Latouche eq. 3); the power is Phi(z_b) solved from the same equation, the
//   probability of rejection in the direction of the effect (the other tail is ignored, as in the sources).
//   vif: variance inflation factor 1 / (1 - rho^2) of Latouche et al. (2004), eq. (5) (1 when the covariate is independent of the others).
// out[0] events (not rounded), out[1] power. Exactly one of power, events is NaN on input: it is the one computed.
// ------------------------------------------------------------------------------------------------
inline int power_events(int method, double hr, double p_alloc, double alpha, int sides, double power, double events, double vif,
                        double* out) {
  const double za = qnorm_up(alpha / static_cast<double>(sides));
  double k;  // events = k * (z_a + z_b)^2
  if (method == 0 || method == 2) {
    const double l = std::log(hr);
    const double var_x = method == 0 ? p_alloc * (1.0 - p_alloc) : p_alloc;   // Hsieh & Lavori (2000): P(1 - P) replaced by sigma^2
    k = vif / (var_x * l * l);
  } else if (method == 1) {
    if (p_alloc != 0.5 || vif != 1.0) return -8;
    k = (1.0 + hr) * (1.0 + hr) / ((1.0 - hr) * (1.0 - hr));
  } else {
    return -1;
  }
  if (std::isnan(events)) {
    const double s = za + qnorm_p(power);
    out[0] = k * s * s;
    out[1] = power;
  } else {
    out[0] = events;
    out[1] = pnorm_std(std::sqrt(events / k) - za);
  }
  return 0;
}

// ------------------------------------------------------------------------------------------------
// One row of a closed-form design: power_events() and the number of subjects n = d / P, with P the probability of an event of the
// compared cause averaged over the groups, P = (1 - q) P_C + q P_E (Freedman 1982, formula 3; Pintilie 2002, eq. 5-7; Latouche et al.
// 2004, eq. 4), or P = P_C for one covariate without groups (Hsieh & Lavori 2000: deaths divided by the overall proportion of death).
// method 0 Schoenfeld, 1 Freedman (two groups, q = ratio / (ratio + 1) the experimental share); sd_x not NaN: one covariate of standard
// deviation sd_x (Hsieh & Lavori 2000, eq. 2, method 2 of power_events with variance sd_x^2; no groups). vif = 1 / (1 - r2) when
// r2 != 0 (Hsieh & Lavori 2000), else 1 / (1 - rho^2) (Latouche et al. 2004, eq. 5). pc, pe: probabilities of an event (NaN:
// unknown, then no numbers of subjects). Exactly one of power, events, n is given (the others NaN); n needs pc.
// out[10]: power, events, n_total, n_control, n_experimental, P, then rounded up (bookkeeping): events, n_control, n_experimental,
// n_total (the sum of the rounded groups, or n_total rounded up without groups). Values that do not exist are NaN.
// ------------------------------------------------------------------------------------------------
inline int power_size(int method, double hr, double ratio, double sd_x, double rho, double r2, double alpha, int sides, double power,
                      double events, double n, double pc, double pe, double* out) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const bool groups = std::isnan(sd_x);
  const double q = ratio / (ratio + 1.0);
  const double vif = 1.0 / (1.0 - (r2 != 0.0 ? r2 : rho * rho));
  const bool known = !std::isnan(pc);
  double P = nan;
  if (known) P = groups ? (1.0 - q) * pc + q * pe : pc;
  if (!std::isnan(n)) {
    if (!known) return -1;
    events = n * P;
  }
  double ev[2];
  const int rc = power_events(groups ? method : 2, hr, groups ? q : sd_x * sd_x, alpha, sides, std::isnan(events) ? power : nan, events,
                              vif, ev);
  if (rc != 0) return rc;
  const double nt = known ? ev[0] / P : nan;
  const double nc = groups ? nt * (1.0 - q) : nan, ne = groups ? nt * q : nan;
  out[0] = ev[1]; out[1] = ev[0]; out[2] = nt; out[3] = nc; out[4] = ne; out[5] = P;
  out[6] = ceil_near(ev[0]);
  out[7] = ceil_near(nc); out[8] = ceil_near(ne);
  out[9] = groups ? out[7] + out[8] : ceil_near(nt);
  return 0;
}

// ------------------------------------------------------------------------------------------------
// Probability that a subject of one group has an observed event of each cause by the analysis, with uniform accrual over [0, a] and
// a further follow-up f (analysis at a + f).
// Source: Pintilie (2002), eq. (5): P_ev = (1/a) int_0^a F(a + f - t) dt = (1/a) int_f^{f+a} F(u) du, F the cumulative incidence of the
//   cause (eq. 2 for constant hazards); Schoenfeld (1983), sec. 2.1: Simpson's rule 1 - (1/6){S(f) + 4 S(f + a/2) + S(f + a)} (integ 0,
//   applied here to every F_c). With a = 0 the probability is F(f).
// Model: piecewise-constant cause-specific hazards haz[j * ncause + c] on [cut[j], cut[j+1]) (cut[0] = 0, the last piece open), and an
//   independent loss to follow-up with hazard loss[j] (null: none). F_c(u) = int_0^u h_c(t) P(t) dt, P the probability of being event-
//   free and not lost; constant hazards give Pintilie's eq. (2) and eq. (6). The loss hazard is the loss state of the Markov model of
//   Lakatos (1988), Biometrics 44:229-241, sec. 2, in continuous time.
// integ 1: exact integral of F_c over [f, f + a] (closed form on each piece). sub_hr != 1 (one-cause models of a subdistribution
//   comparison, Latouche et al. 2004): the probability of cause 0 is computed for F*(u) = 1 - (1 - F_0(u))^sub_hr, the cumulative
//   incidence of a group whose subdistribution hazard is sub_hr times that of this group (their eq. after (2)); then integ 1 uses
//   64-point Gauss-Legendre quadrature on 16 equal parts of [f, f + a] (numerical method; relative error below 1e-12 in the tests),
//   and the other causes are not returned (NaN). Loss with sub_hr != 1 is refused (-1).
// ------------------------------------------------------------------------------------------------
namespace power_detail {
// F_c(u) and G_c(u) = int_0^u F_c(v) dv
inline void incidence_and_area(std::size_t k, const double* cut, const double* haz, std::size_t nc, const double* loss, double u,
                               double* F, double* G) {
  for (std::size_t c = 0; c < nc; ++c) { F[c] = 0.0; G[c] = 0.0; }
  double P = 1.0;
  for (std::size_t j = 0; j < k; ++j) {
    const double s = cut[j];
    if (!(u > s)) break;
    const double e = (j + 1 < k) ? std::fmin(cut[j + 1], u) : u;
    const double dt = e - s;
    double L = loss ? loss[j] : 0.0;
    for (std::size_t c = 0; c < nc; ++c) L += haz[j * nc + c];
    for (std::size_t c = 0; c < nc; ++c) G[c] += F[c] * dt;
    if (L > 0.0) {
      const double x = L * dt;
      const double e1 = -std::expm1(-x);                                   // 1 - exp(-L dt)
      // dt - e1 / L = dt * (x - e1) / x, with the series of x - (1 - e^{-x}) for small x
      const double rest = x < 1e-4 ? dt * x * (0.5 - x / 6.0 + x * x / 24.0) : dt - e1 / L;
      for (std::size_t c = 0; c < nc; ++c) {
        const double h = haz[j * nc + c];
        F[c] += h / L * P * e1;
        G[c] += h / L * P * rest;
      }
      P *= std::exp(-x);
    }
  }
}

// Gauss-Legendre nodes and weights on [-1, 1] by Newton's method on P_m (the three-term recurrence of the Legendre polynomials;
// Abramowitz & Stegun 22.7.10 and 25.4.29 = NIST DLMF 18.9.1 and 3.5.19). Numerical method.
inline void gauss_legendre(int m, std::vector<double>& x, std::vector<double>& w) {
  x.assign(m, 0.0); w.assign(m, 0.0);
  const double pi = 3.14159265358979323846;
  for (int i = 0; i < (m + 1) / 2; ++i) {
    double z = std::cos(pi * (i + 0.75) / (m + 0.5)), pp = 0.0;
    for (int it = 0; it < 100; ++it) {
      double p1 = 1.0, p2 = 0.0;
      for (int j = 1; j <= m; ++j) { const double p3 = p2; p2 = p1; p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j; }
      pp = m * (z * p1 - p2) / (z * z - 1.0);
      const double z1 = z;
      z = z1 - p1 / pp;
      if (std::fabs(z - z1) < 1e-15) break;
    }
    x[i] = -z; x[m - 1 - i] = z;
    w[i] = w[m - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
  }
}
}  // namespace power_detail

// prob[c], c = 0 .. ncause - 1. Returns 0, or -1 for an unsupported combination.
inline int power_event_prob(std::size_t k, const double* cut, const double* haz, std::size_t nc, const double* loss, double a, double f,
                            int integ, double sub_hr, double* prob) {
  using namespace power_detail;
  std::vector<double> F(nc), G(nc), F2(nc), G2(nc);
  const bool sub = sub_hr != 1.0;
  if (sub && loss) return -1;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  auto Fstar = [&](double u) {
    incidence_and_area(k, cut, haz, nc, loss, u, F.data(), G.data());
    return sub ? 1.0 - std::pow(1.0 - F[0], sub_hr) : F[0];
  };
  if (a == 0.0) {
    incidence_and_area(k, cut, haz, nc, loss, f, F.data(), G.data());
    for (std::size_t c = 0; c < nc; ++c) prob[c] = sub ? (c == 0 ? 1.0 - std::pow(1.0 - F[0], sub_hr) : nan) : F[c];
    return 0;
  }
  if (integ == 0) {  // Simpson's rule (Schoenfeld 1983, sec. 2.1)
    std::vector<double> acc(nc, 0.0);
    const double u[3] = {f, f + 0.5 * a, f + a}, wt[3] = {1.0, 4.0, 1.0};
    for (int q = 0; q < 3; ++q) {
      const double fs = Fstar(u[q]);
      for (std::size_t c = 0; c < nc; ++c) acc[c] += wt[q] * (c == 0 ? fs : F[c]) / 6.0;
    }
    for (std::size_t c = 0; c < nc; ++c) prob[c] = sub && c > 0 ? nan : acc[c];
    return 0;
  }
  if (!sub) {  // exact: (G(f + a) - G(f)) / a
    incidence_and_area(k, cut, haz, nc, loss, f, F.data(), G.data());
    incidence_and_area(k, cut, haz, nc, loss, f + a, F2.data(), G2.data());
    for (std::size_t c = 0; c < nc; ++c) prob[c] = (G2[c] - G[c]) / a;
    return 0;
  }
  std::vector<double> x, w;
  gauss_legendre(64, x, w);
  const int parts = 16;
  const double h = a / parts;
  double acc = 0.0;
  for (int q = 0; q < parts; ++q) {
    const double lo = f + q * h, mid = lo + 0.5 * h;
    for (std::size_t i = 0; i < x.size(); ++i) acc += w[i] * 0.5 * h * Fstar(mid + 0.5 * h * x[i]);
  }
  prob[0] = acc / a;
  for (std::size_t c = 1; c < nc; ++c) prob[c] = nan;
  return 0;
}

// ------------------------------------------------------------------------------------------------
// Log-rank (Tarone-Ware class) sample size and power from a discrete-time Markov model of the trial.
// Source: Lakatos (1988), Biometrics 44:229-241.
//   sec. 2: states L (lost, competing risk or administratively censored), E (event), AE (active on experimental therapy), AC (active
//     with the control rate); per interval a column-stochastic transition matrix: from AE to L (loss), E (event at the experimental
//     rate), AC (noncompliance); from AC to L, E (control rate), AE (drop-in, also the return of noncompliers); the rest stays. The
//     control group starts in AC, the experimental group in AE. A rate given per unit time becomes the probability of an interval of
//     width dt as 1 - (1 - x)^dt (probabilities, rate_type 1; sec. 2: each off-diagonal entry x replaced by 1 - (1 - x)^{1/K}) or
//     1 - exp(-h dt) (hazards, rate_type 0; the same quantity with x = 1 - exp(-h)).
//   sec. 3: in interval i, phi_i = ratio of the numbers at risk (control / experimental, at the start of the interval, with the
//     allocation), theta_i = ratio of the hazards (control / experimental; the hazard of a group is the mixture of the rates of its
//     active states, as in Table 1), rho_i = d_i / d the share of the deaths; gamma_i = phi theta / (1 + phi theta) - phi / (1 + phi),
//     eta_i = phi / (1 + phi)^2 (null variance), xi_i = phi theta / (1 + phi theta)^2 (variance under the alternative);
//     eq. (7): d = [z_{a/2} (sum w^2 rho eta)^{1/2} + z_b (sum w^2 rho xi)^{1/2}]^2 / (sum w rho gamma)^2; N = d / (q P_E + (1 - q) P_C)
//     (P_E, P_C the cumulative event probabilities at the end, q the experimental share; N = 2d / (P_E + P_C) in the paper, q = 1/2).
//     The example of sec. 2-3 (Table 1, d = 102, N = 139) is reproduced in validation/power.
//   sec. 4: staggered entry as administrative censoring: with p_k the probability of entry in calendar interval k (k = 1..N), an
//     active subject is censored at the end of follow-up interval j with probability p_{N-j+1} / sum_{k <= N-j+1} p_k.
//   Strata: one sequence per stratum with its share of the sample; the sums of eq. (7) run over strata and intervals, the stratified
//     log-rank statistic (stratum weights tau_j = 1 in sec. 4). The lag models of sec. 4 are not built.
//   Power for a given N: d = N (q P_E + (1 - q) P_C) and z_b solved from eq. (7).
// Layout: interval widths dt[i], i < m; rates per stratum s and interval i at [s * m + i] (hE, hC; loss, noncomp, dropin may be null);
//   sw[s] stratum shares; accrual[k] entry probabilities per calendar interval (null: simultaneous entry); w[i] weights (null: 1).
//   out: 0 deaths d, 1 total N, 2 power, 3 P_E, 4 P_C. seq (null or m * ns * 14): per stratum and interval: t_end, control L, E, AE,
//   AC, experimental L, E, AE, AC (at the end of the interval), gamma, xi, rho, theta, phi (at its start).
// Returns -2 when the transition probabilities of an interval exceed 1, -3 when there are no deaths or no difference.
// ------------------------------------------------------------------------------------------------
constexpr int kLakatosSeqCols = 14;

inline int power_lakatos(std::size_t m, const double* dt, std::size_t ns, const double* sw, const double* hE, const double* hC,
                         const double* loss, const double* noncomp, const double* dropin, int rate_type, const double* accrual,
                         const double* w, double q, double alpha, int sides, double power, double n_in, double* out, double* seq) {
  auto prob = [&](const double* x, std::size_t k, double d) {
    if (!x) return 0.0;
    return rate_type == 1 ? -std::expm1(d * std::log1p(-x[k])) : -std::expm1(-x[k] * d);
  };
  auto rate = [&](const double* x, std::size_t k) { return rate_type == 1 ? -std::log1p(-x[k]) : x[k]; };
  std::vector<double> cens(m, 0.0);
  if (accrual) {
    std::vector<double> csum(m);
    double cum = 0.0;
    for (std::size_t k = 0; k < m; ++k) { cum += accrual[k]; csum[k] = cum; }
    for (std::size_t j = 0; j < m; ++j) {
      const std::size_t k = m - 1 - j;
      cens[j] = csum[k] > 0.0 ? accrual[k] / csum[k] : 0.0;
    }
  }
  std::vector<double> rho, gam, eta, xi, wt;
  double PE = 0.0, PC = 0.0;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t s = 0; s < ns; ++s) {
    double c[4] = {0.0, 0.0, 0.0, 1.0}, e[4] = {0.0, 0.0, 1.0, 0.0};   // L, E, AE, AC
    double t = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
      const std::size_t k = s * m + i;
      const double pe = prob(hE, k, dt[i]), pc = prob(hC, k, dt[i]), pl = prob(loss, k, dt[i]);
      const double pn = prob(noncomp, k, dt[i]), pd = prob(dropin, k, dt[i]);
      if (pl + pe + pn > 1.0 + 1e-12 || pl + pc + pd > 1.0 + 1e-12) return -2;
      const double lE = rate(hE, k), lC = rate(hC, k);
      const double ac = c[2] + c[3], ae = e[2] + e[3];
      double phi = nan, theta = nan;
      if (ac > 0.0 && ae > 0.0) {
        phi = (1.0 - q) * ac / (q * ae);
        theta = ((c[2] * lE + c[3] * lC) / ac) / ((e[2] * lE + e[3] * lC) / ae);
        const double pt = phi * theta;
        const double dc = c[2] * pe + c[3] * pc, de = e[2] * pe + e[3] * pc;
        rho.push_back(sw[s] * ((1.0 - q) * dc + q * de));
        gam.push_back(pt / (1.0 + pt) - phi / (1.0 + phi));
        eta.push_back(phi / ((1.0 + phi) * (1.0 + phi)));
        xi.push_back(pt / ((1.0 + pt) * (1.0 + pt)));
        wt.push_back(w ? w[i] : 1.0);
      } else {
        rho.push_back(0.0); gam.push_back(0.0); eta.push_back(0.0); xi.push_back(0.0); wt.push_back(0.0);
      }
      for (double* v : {c, e}) {
        const double aE = v[2], aC = v[3];
        v[0] += (aE + aC) * pl;
        v[1] += aE * pe + aC * pc;
        v[2] = aE * (1.0 - pl - pe - pn) + aC * pd;
        v[3] = aC * (1.0 - pl - pc - pd) + aE * pn;
        const double x = cens[i];
        v[0] += x * (v[2] + v[3]); v[2] *= 1.0 - x; v[3] *= 1.0 - x;
      }
      t += dt[i];
      if (seq) {
        double* r = seq + k * kLakatosSeqCols;
        const std::size_t z = rho.size() - 1;
        r[0] = t;
        for (int a = 0; a < 4; ++a) { r[1 + a] = c[a]; r[5 + a] = e[a]; }
        r[9] = gam[z]; r[10] = xi[z]; r[11] = rho[z]; r[12] = theta; r[13] = phi;
      }
    }
    PE += sw[s] * e[1]; PC += sw[s] * c[1];
  }
  double tot = 0.0;
  for (double r : rho) tot += r;
  if (!(tot > 0.0)) return -3;
  double num = 0.0, v0 = 0.0, v1 = 0.0;
  for (std::size_t z = 0; z < rho.size(); ++z) {
    const double r = rho[z] / tot;
    num += wt[z] * r * gam[z]; v0 += wt[z] * wt[z] * r * eta[z]; v1 += wt[z] * wt[z] * r * xi[z];
    if (seq) seq[z * kLakatosSeqCols + 11] = r;
  }
  if (!(std::fabs(num) > 0.0)) return -3;
  const double za = qnorm_up(alpha / static_cast<double>(sides));
  const double pev = q * PE + (1.0 - q) * PC;
  if (std::isnan(n_in)) {
    const double a = za * std::sqrt(v0) + qnorm_p(power) * std::sqrt(v1);
    out[0] = a * a / (num * num); out[1] = out[0] / pev; out[2] = power;
  } else {
    out[1] = n_in; out[0] = n_in * pev;
    out[2] = pnorm_std((std::sqrt(out[0]) * std::fabs(num) - za * std::sqrt(v0)) / std::sqrt(v1));
  }
  out[3] = PE; out[4] = PC;
  return 0;
}

}  // namespace survcore
