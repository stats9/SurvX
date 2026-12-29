// SurvX core: sample size and power of a two-group comparison of the restricted mean survival time (RMST) at a horizon tau
// (plan step R8b, stage 4, item Q5; docs/R8B_POWER_DESIGN.md section 9).
//
// Source: Royston & Parmar (2013), BMC Medical Research Methodology 13:152.
//   * Eq. (1): RMST mu = int_0^tau S(t) dt; difference Delta = mu_1 - mu_0.
//   * Eq. (2): variance of the restricted time X = min(T, tau): RSDST^2 = 2 int_0^tau t S(t) dt - mu^2.
//   * Appendix: both in closed form under a piecewise exponential distribution: on a piece of length delta that starts at
//     tau_j with cumulative hazard H_j and hazard h, B = int_0^delta e^(-h t) dt = (1 - e^(-h delta)) / h and
//     A = int_0^delta t e^(-h t) dt = {1 - e^(-h delta)(1 + h delta)} / h^2; E(X) = sum_j e^(-H_j) B_j and
//     int_0^tau t S(t) dt = sum_j e^(-H_j) (A_j + tau_j B_j). For h delta < 1e-4 the Taylor series of B and A to the third term
//     replace the closed forms (numerical method: the closed forms lose all digits by cancellation as h delta -> 0).
//   * Eq. (3): control-arm size n0 = (z_{1-alpha/2} + z_beta)^2 (sigma_0^2 + sigma_1^2 / r) / Delta^2, total n = (1 + r) n0,
//     r = n1 / n0; the power on the same page, Phi([n Delta^2 / {(1 + r)(sigma_0^2 + sigma_1^2 / r)}]^(1/2) - z_{1-alpha/2}).
//     One-sided tests use z_{1-alpha} (the same normal approximation).
//   * Eqs. (4)-(5): with censoring before tau, sigma_j = phi_j RSDST_j, phi_j = sqrt(m) SE(mu_hat_j) / RSDST_j estimated by Monte
//     Carlo: m subjects of arm j are drawn from the design (piecewise exponential, uniform entry over the accrual period,
//     administrative censoring at the end of follow-up, independent loss), the RMST and its SE are estimated, and the draw is
//     repeated M times (defaults m = 10000, M = 50). The mean over the M draws of n from (3) via (5) is the sample size and
//     sd(n) / sqrt(M) its Monte Carlo standard error; n from (3) is linear in sigma_j^2, so the mean of n equals n at the mean
//     of phi_j^2, which is reported as phi_j = sqrt(mean phi_j^2).
//   * Estimator of the RMST and of its SE (Royston & Parmar 2013, section "Standard error of RMST in the ART setting" and eqs.
//     (6)-(7)): (0) a Royston-Parmar flexible parametric model on the cumulative-hazard scale with 3 degrees of freedom fitted
//     to each arm separately (Royston & Parmar 2002, Stat Med 21:2175-2197; knots as parsurv(dist = "rp", df = 3): boundary
//     knots at the smallest and largest log event time, internal knots at the 1/3 and 2/3 quantiles (type 7) of the log event
//     times), RMST by integration of the fitted survival (par_rmst; for several horizons one pass of par_rmst_at over the
//     sorted horizons) and SE by the delta method (delta_se; central differences of the same step); (1) Kaplan-Meier
//     integration with the variance of Klein & Moeschberger (2003), Survival Analysis, 2nd ed., sec. 4.5 (nonparametric.hpp,
//     rmst), which the paper names as an alternative. The test is z = Delta_hat / sqrt(SE_0^2 + SE_1^2) (eq. 7).
//   * Choice of tau: t_des, the tau between the shortest (followup) and the longest (accrual + followup) follow-up that
//     minimises n, found on a grid (section "Choice of tau for the design"). All taus of the grid are evaluated on the same
//     Monte Carlo draws (common random numbers; numerical method in place of the fractional-polynomial smoothing of the paper).
// Random numbers: as power_sim.hpp (the seed of each draw from the index source, splitmix64 within a draw).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "survcore/compare.hpp"
#include "survcore/nonparametric.hpp"
#include "survcore/parametric.hpp"
#include "survcore/summaries.hpp"

namespace survcore {

namespace power_rmst_detail {

inline double unif(std::uint64_t& s) { return (static_cast<double>(splitmix64(s) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }

// B = int_0^d e^(-h t) dt and A = int_0^d t e^(-h t) dt (Royston & Parmar 2013, Appendix)
inline void piece_AB(double h, double d, double& A, double& B) {
  const double x = h * d;
  if (x < 1e-4) {                                     // Taylor series (numerical method)
    B = d * (1.0 - x / 2.0 + x * x / 6.0);
    A = d * d * (0.5 - x / 3.0 + x * x / 8.0);
    return;
  }
  const double e = std::exp(-x), om = -std::expm1(-x);
  B = om / h;
  A = (om - x * e) / (h * h);
}

}  // namespace power_rmst_detail

// RMST mu and restricted standard deviation sd at tau of the piecewise exponential distribution with hazard h[j] on
// [cut[j], cut[j + 1]) (cut[0] = 0, the last piece open); Royston & Parmar (2013), eqs. (1), (2) and Appendix.
inline void pwexp_rmst(const double* cut, std::size_t m, const double* h, double tau, double& mu, double& sd) {
  double H = 0.0, s1 = 0.0, s2 = 0.0;
  for (std::size_t j = 0; j < m; ++j) {
    const double lo = cut[j];
    if (!(lo < tau)) break;
    const double hi = j + 1 < m ? std::fmin(cut[j + 1], tau) : tau;
    const double d = hi - lo;
    double A, B;
    power_rmst_detail::piece_AB(h[j], d, A, B);
    const double S = std::exp(-H);
    s1 += S * B;
    s2 += S * (A + lo * B);
    H += h[j] * d;
  }
  mu = s1;
  const double v = 2.0 * s2 - s1 * s1;
  sd = v > 0.0 ? std::sqrt(v) : 0.0;
}

// RMST of one arm and its standard error at each of nt horizons, from right-censored data (status 1 event, 0 censored).
// estimator 0: Royston-Parmar model with 3 degrees of freedom; 1: Kaplan-Meier. Returns false when the estimate cannot be
// formed (fewer than two distinct event times for the spline model, fit not converged).
inline bool rmst_estimate(int estimator, const std::vector<double>& time, const std::vector<int>& status, const double* taus,
                          std::size_t nt, double* mu, double* se) {
  const std::size_t n = time.size();
  if (estimator == 1) {
    const KMResult km = kaplan_meier(time, status, {});
    for (std::size_t k = 0; k < nt; ++k) rmst(km, taus[k], mu[k], se[k]);
    for (std::size_t k = 0; k < nt; ++k) if (!std::isfinite(mu[k]) || !std::isfinite(se[k])) return false;
    return true;
  }
  std::vector<double> lt;
  for (std::size_t i = 0; i < n; ++i) if (status[i] == 1) lt.push_back(std::log(time[i]));
  std::sort(lt.begin(), lt.end());
  if (lt.size() < 2 || !(lt.back() > lt.front())) return false;
  ParSpec sp;
  sp.dist = PD_RP; sp.aft = 0; sp.p = 0;
  const double k1 = quantile7_sorted(lt, 1.0 / 3.0), k2 = quantile7_sorted(lt, 2.0 / 3.0);
  if (!(k1 > lt.front() && k2 > k1 && lt.back() > k2)) return false;   // internal knots strictly inside (as .par_knots)
  sp.knots = {lt.front(), k1, k2, lt.back()};
  if (!sp.valid()) return false;
  ParData dat;
  dat.n = static_cast<int>(n); dat.time = time.data(); dat.status = status.data(); dat.X = nullptr;
  ParModel md{sp, dat};
  const FitResult r = par_newton(md, par_start(sp, dat), 200, 1e-10);   // the defaults of parsurv()
  const std::size_t P = static_cast<std::size_t>(md.npar());
  if (!r.converged || r.var.n != P) return false;
  if (nt == 1) {                                        // one horizon: par_rmst and delta_se, as predict(type = "rmst")
    auto q = [&](const std::vector<double>& th) { return par_rmst(sp, th, nullptr, taus[0]); };
    mu[0] = q(r.beta);
    se[0] = delta_se(q, r.beta, VarRoot(P, r.var.a.data()));
    return std::isfinite(mu[0]) && std::isfinite(se[0]);
  }
  // several horizons: one integration pass over the sorted horizons and one central-difference gradient for all of them
  // (the step of delta_se); numerical method only, the quantities are those of par_rmst and delta_se
  std::vector<std::size_t> ord(nt);
  for (std::size_t k = 0; k < nt; ++k) ord[k] = k;
  std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return taus[a] < taus[b]; });
  const double tmax = taus[ord[nt - 1]];
  std::vector<double> sorted(nt), part(nt);
  for (std::size_t k = 0; k < nt; ++k) sorted[k] = taus[ord[k]];
  auto all = [&](const std::vector<double>& th, double* v) {
    par_rmst_at(sp, th, nullptr, static_cast<int>(nt), sorted.data(), tmax, part.data());
    for (std::size_t k = 0; k < nt; ++k) v[ord[k]] = part[k];
  };
  const std::vector<double>& th = r.beta;
  std::vector<double> moved(P), up(nt), dn(nt), v(nt, 0.0);
  all(th, mu);
  const VarRoot root(P, r.var.a.data());
  if (!root.ok) return false;
  for (std::size_t m = 0; m < root.rank(); ++m) {
    const double* d = root.dir(m);
    for (std::size_t j = 0; j < P; ++j) moved[j] = th[j] + kDeltaStep * d[j];
    all(moved, up.data());
    for (std::size_t j = 0; j < P; ++j) moved[j] = th[j] - kDeltaStep * d[j];
    all(moved, dn.data());
    for (std::size_t k = 0; k < nt; ++k) { const double g = (up[k] - dn[k]) / (2.0 * kDeltaStep); v[k] += g * g; }
  }
  for (std::size_t k = 0; k < nt; ++k) {
    se[k] = std::sqrt(v[k]);
    if (!std::isfinite(mu[k]) || !std::isfinite(se[k])) return false;
  }
  return true;
}

// one subject of an arm with piecewise hazard h (and loss hazard loss, may be null): observed time and status
inline void rmst_draw_subject(std::uint64_t& st, const double* cut, std::size_t m, const double* h, const double* loss, double accrual,
                              double followup, double& time, int& status) {
  using power_rmst_detail::unif;
  auto inv = [&](const double* r, double e) {          // time at which the cumulative hazard of r reaches e (inf if never)
    double t = 0.0;
    for (std::size_t j = 0; j < m; ++j) {
      const double end = j + 1 < m ? cut[j + 1] : std::numeric_limits<double>::infinity();
      if (r[j] > 0.0) {
        const double need = e / r[j];
        if (t + need < end) return t + need;
        e -= r[j] * (end - t);
      }
      t = end;
    }
    return std::numeric_limits<double>::infinity();
  };
  const double entry = accrual > 0.0 ? accrual * unif(st) : 0.0;
  const double admin = accrual + followup - entry;
  const double lt = loss ? inv(loss, -std::log(unif(st))) : std::numeric_limits<double>::infinity();
  const double et = inv(h, -std::log(unif(st)));
  const double c = std::fmin(admin, lt);
  if (et < c) { time = et; status = 1; } else { time = c; status = 0; }
}

struct PowerRmstDesign {
  std::size_t m = 1;                 // pieces
  const double* cut = nullptr;       // m start times, cut[0] = 0
  const double* h0 = nullptr;        // m control hazards
  const double* hr = nullptr;        // m hazard ratios (experimental / control)
  const double* loss = nullptr;      // m loss hazards or null
  double ratio = 1.0;                // r = n1 / n0
  double accrual = 0.0, followup = 1.0, alpha = 0.05;
  int sides = 2;
  int estimator = 0;                 // 0 Royston-Parmar 3 df, 1 Kaplan-Meier
  std::size_t msize = 10000, reps = 50;
};

// Per horizon k (nt horizons), out[k * 15 + c]: 0 tau, 1 mu0, 2 mu1, 3 Delta, 4 RSDST0, 5 RSDST1, 6 phi0, 7 phi1, 8 n (total,
// not rounded; the given n for a power), 9 Monte Carlo SE of n (NaN for a power), 10 power, 11 Monte Carlo SE of the power
// (sd over the M draws / sqrt(M)), 12 failed draws, 13 n0 = n / (1 + r), 14 n1 = r n / (1 + r).
// power NaN and n given: power for n; n NaN: sample size for power. phi_in (nt x 2: phi0, phi1 of each horizon, may be null):
// given inflation factors, no Monte Carlo (used to draw a power curve from the factors of a design). best (may be null): the
// horizon with the smallest n (sample size) or the largest power (power), the first one on ties: t_des of the paper.
// Returns 0; -3 when Delta = 0 at some horizon; -4 when every draw failed.
inline int power_rmst(const PowerRmstDesign& d, const double* taus, std::size_t nt, double power, double n, const double* phi_in,
                      std::uint64_t seed, double* out, int* best) {
  const std::size_t m = d.m;
  std::vector<double> h1(m);
  for (std::size_t j = 0; j < m; ++j) h1[j] = d.h0[j] * d.hr[j];
  std::vector<double> mu0(nt), mu1(nt), sd0(nt), sd1(nt);
  for (std::size_t k = 0; k < nt; ++k) {
    pwexp_rmst(d.cut, m, d.h0, taus[k], mu0[k], sd0[k]);
    pwexp_rmst(d.cut, m, h1.data(), taus[k], mu1[k], sd1[k]);
    if (!(std::fabs(mu1[k] - mu0[k]) > 0.0)) return -3;
  }
  // Monte Carlo of phi (eqs. 4-5): phi2[arm][rep * nt + k]
  std::uint64_t s = seed;
  const std::size_t big = std::size_t(1) << 31;
  std::vector<std::uint64_t> seeds(2 * d.reps);
  for (auto& x : seeds) x = static_cast<std::uint64_t>(draw_index(s, big)) * (std::uint64_t(1) << 31) + draw_index(s, big);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> phi2[2] = {std::vector<double>(d.reps * nt, nan), std::vector<double>(d.reps * nt, nan)};
  std::vector<char> ok(phi_in ? 1 : d.reps, 1);
  std::vector<double> tm(phi_in ? 0 : d.msize), mu(nt), se(nt);
  std::vector<int> stt(phi_in ? 0 : d.msize);
  if (phi_in) {
    phi2[0].assign(nt, nan); phi2[1].assign(nt, nan);
    for (std::size_t k = 0; k < nt; ++k) { phi2[0][k] = phi_in[2 * k] * phi_in[2 * k]; phi2[1][k] = phi_in[2 * k + 1] * phi_in[2 * k + 1]; }
  }
  const std::size_t R = phi_in ? 1 : d.reps;
  for (std::size_t r = 0; r < d.reps && !phi_in; ++r) {
    for (int a = 0; a < 2 && ok[r]; ++a) {
      std::uint64_t st = seeds[2 * r + a];
      const double* h = a == 0 ? d.h0 : h1.data();
      for (std::size_t i = 0; i < d.msize; ++i) rmst_draw_subject(st, d.cut, m, h, d.loss, d.accrual, d.followup, tm[i], stt[i]);
      if (!rmst_estimate(d.estimator, tm, stt, taus, nt, mu.data(), se.data())) { ok[r] = 0; break; }
      const std::vector<double>& sd = a == 0 ? sd0 : sd1;
      for (std::size_t k = 0; k < nt; ++k)
        phi2[a][r * nt + k] = sd[k] > 0.0 ? static_cast<double>(d.msize) * se[k] * se[k] / (sd[k] * sd[k]) : nan;
    }
  }
  std::size_t good = 0;
  for (std::size_t r = 0; r < R; ++r) good += ok[r] ? 1 : 0;
  if (!good) return -4;
  const double zc = qnorm_up(d.alpha / static_cast<double>(d.sides));
  const double rr = d.ratio;
  for (std::size_t k = 0; k < nt; ++k) {
    double* o = out + k * 15;
    const double D = mu1[k] - mu0[k];
    // per-draw n and power, then their means (n) and standard errors
    double p0 = 0.0, p1 = 0.0, sn = 0.0, snn = 0.0, sp = 0.0, spp = 0.0;
    double zb = std::isnan(power) ? 0.0 : qnorm_p(power);
    auto n_of = [&](double v0, double v1) { return (1.0 + rr) * (zc + zb) * (zc + zb) * (v0 + v1 / rr) / (D * D); };
    auto pw_of = [&](double v0, double v1, double nn) {
      return pnorm_std(std::sqrt(nn * D * D / ((1.0 + rr) * (v0 + v1 / rr))) - zc);
    };
    for (std::size_t r = 0; r < R; ++r) {
      if (!ok[r]) continue;
      const double v0 = phi2[0][r * nt + k] * sd0[k] * sd0[k], v1 = phi2[1][r * nt + k] * sd1[k] * sd1[k];
      p0 += phi2[0][r * nt + k]; p1 += phi2[1][r * nt + k];
      if (std::isnan(power)) { const double pw = pw_of(v0, v1, n); sp += pw; spp += pw * pw; }
      else { const double nn = n_of(v0, v1); sn += nn; snn += nn * nn; }
    }
    const double G = static_cast<double>(good);
    p0 /= G; p1 /= G;
    auto sem = [&](double sx, double sxx) {
      if (good < 2 || phi_in) return nan;
      const double v = (sxx - sx * sx / G) / (G - 1.0);
      return std::sqrt(std::fmax(v, 0.0) / G);
    };
    const double v0 = p0 * sd0[k] * sd0[k], v1 = p1 * sd1[k] * sd1[k];
    o[0] = taus[k]; o[1] = mu0[k]; o[2] = mu1[k]; o[3] = D; o[4] = sd0[k]; o[5] = sd1[k];
    o[6] = std::sqrt(p0); o[7] = std::sqrt(p1);
    if (std::isnan(power)) {
      o[8] = n; o[9] = nan; o[10] = pw_of(v0, v1, n); o[11] = sem(sp, spp);
    } else {
      o[8] = n_of(v0, v1); o[9] = sem(sn, snn); o[10] = power; o[11] = nan;
    }
    o[12] = static_cast<double>(R - good);
    o[13] = o[8] / (1.0 + rr); o[14] = o[8] * rr / (1.0 + rr);
  }
  if (best) {
    std::size_t b = 0;
    for (std::size_t k = 1; k < nt; ++k)
      if (std::isnan(power) ? out[k * 15 + 10] > out[b * 15 + 10] : out[k * 15 + 8] < out[b * 15 + 8]) b = k;
    *best = static_cast<int>(b);
  }
  return 0;
}

}  // namespace survcore
