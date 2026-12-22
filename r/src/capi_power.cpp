// SurvX: C API of sample size and power (survcore/power.hpp).
#include "survcore/survcore.h"

#include <cmath>
#include <cstddef>

#include "survcore/adaptive.hpp"
#include "survcore/gs_survival.hpp"
#include "survcore/gsdesign.hpp"
#include "survcore/power.hpp"
#include "survcore/power_rmst.hpp"
#include "survcore/power_sim.hpp"

using namespace survcore;

int sc_power_events(int method, double hr, double p_alloc, double alpha, int sides, double power, double events, double vif,
                    double* out) try {
  if (!out || method < 0 || method > 2 || (sides != 1 && sides != 2)) return -1;
  if (std::isnan(power) == std::isnan(events)) return -1;                   // exactly one of them is computed
  if (!std::isfinite(hr) || !(hr > 0.0) || hr == 1.0) return -2;
  if (method == 2 ? !(p_alloc > 0.0 && std::isfinite(p_alloc)) : !(p_alloc > 0.0 && p_alloc < 1.0)) return -2;  // variance or proportion
  if (!(alpha > 0.0 && alpha < 1.0) || !std::isfinite(vif) || !(vif >= 1.0)) return -2;
  if (!std::isnan(power) && !(power > 0.0 && power < 1.0)) return -2;
  if (!std::isnan(events) && !(events > 0.0 && std::isfinite(events))) return -2;
  return power_events(method, hr, p_alloc, alpha, sides, power, events, vif, out);
} catch (...) { return -9; }

int sc_power_size(int method, double hr, double ratio, double sd_x, double rho, double r2, double alpha, int sides, double power,
                  double events, double n, double pc, double pe, double* out) try {
  if (!out || (method != 0 && method != 1) || (sides != 1 && sides != 2)) return -1;
  if (static_cast<int>(!std::isnan(power)) + static_cast<int>(!std::isnan(events)) + static_cast<int>(!std::isnan(n)) != 1) return -1;
  if (!std::isfinite(hr) || !(hr > 0.0) || hr == 1.0) return -2;
  if (!(ratio > 0.0 && std::isfinite(ratio))) return -2;
  if (!std::isnan(sd_x) && (!(sd_x > 0.0 && std::isfinite(sd_x)) || method != 0 || ratio != 1.0)) return -2;
  if (!(rho > -1.0 && rho < 1.0) || !(r2 >= 0.0 && r2 < 1.0)) return -2;
  if (!(alpha > 0.0 && alpha < 1.0)) return -2;
  if (!std::isnan(power) && !(power > 0.0 && power < 1.0)) return -2;
  if (!std::isnan(events) && !(events > 0.0 && std::isfinite(events))) return -2;
  if (!std::isnan(n) && !(n > 0.0 && std::isfinite(n))) return -2;
  if (std::isnan(pc) != std::isnan(pe) || (!std::isnan(sd_x) && !std::isnan(pc) && pe != pc)) return -2;
  if (!std::isnan(pc) && (!(pc >= 0.0 && pc <= 1.0) || !(pe >= 0.0 && pe <= 1.0))) return -2;
  return power_size(method, hr, ratio, sd_x, rho, r2, alpha, sides, power, events, n, pc, pe, out);
} catch (...) { return -9; }

int sc_power_event_prob(int k, const double* cut, const double* haz, int ncause, const double* loss, double a, double f, int integ,
                        double sub_hr, double* prob) try {
  if (k <= 0 || ncause <= 0 || !cut || !haz || !prob || (integ != 0 && integ != 1)) return -1;
  if (!(cut[0] == 0.0)) return -2;
  for (int j = 1; j < k; ++j) if (!std::isfinite(cut[j]) || !(cut[j] > cut[j - 1])) return -2;
  for (int q = 0; q < k * ncause; ++q) if (!std::isfinite(haz[q]) || !(haz[q] >= 0.0)) return -2;
  if (loss) for (int j = 0; j < k; ++j) if (!std::isfinite(loss[j]) || !(loss[j] >= 0.0)) return -2;
  if (!std::isfinite(a) || !(a >= 0.0) || !std::isfinite(f) || !(f >= 0.0) || !(a + f > 0.0)) return -2;
  if (!std::isfinite(sub_hr) || !(sub_hr > 0.0)) return -2;
  return power_event_prob(static_cast<std::size_t>(k), cut, haz, static_cast<std::size_t>(ncause), loss, a, f, integ, sub_hr, prob);
} catch (...) { return -9; }

int sc_power_lakatos(int m, const double* dt, int nstrata, const double* strata_w, const double* hE, const double* hC,
                     const double* loss, const double* noncomp, const double* dropin, int rate_type, const double* accrual,
                     const double* w, double q, double alpha, int sides, double power, double n, double* out, double* seq) try {
  if (m <= 0 || nstrata <= 0 || !dt || !strata_w || !hE || !hC || !out || (rate_type != 0 && rate_type != 1) ||
      (sides != 1 && sides != 2)) return -1;
  if (std::isnan(power) == std::isnan(n)) return -1;
  for (int i = 0; i < m; ++i) if (!std::isfinite(dt[i]) || !(dt[i] > 0.0)) return -2;
  double ssum = 0.0;
  for (int s = 0; s < nstrata; ++s) { if (!std::isfinite(strata_w[s]) || !(strata_w[s] > 0.0)) return -2; ssum += strata_w[s]; }
  if (std::fabs(ssum - 1.0) > 1e-9) return -2;
  const int K = m * nstrata;
  for (const double* x : {hE, hC, loss, noncomp, dropin}) {
    if (!x) continue;
    for (int k = 0; k < K; ++k) if (!std::isfinite(x[k]) || !(x[k] >= 0.0) || (rate_type == 1 && !(x[k] < 1.0))) return -2;
  }
  if (accrual) {
    double a = 0.0;
    for (int i = 0; i < m; ++i) { if (!std::isfinite(accrual[i]) || !(accrual[i] >= 0.0)) return -2; a += accrual[i]; }
    if (std::fabs(a - 1.0) > 1e-9) return -2;
  }
  if (w) for (int i = 0; i < m; ++i) if (!std::isfinite(w[i]) || !(w[i] > 0.0)) return -2;
  if (!(q > 0.0 && q < 1.0) || !(alpha > 0.0 && alpha < 1.0)) return -2;
  if (!std::isnan(power) && !(power > 0.0 && power < 1.0)) return -2;
  if (!std::isnan(n) && !(n > 0.0 && std::isfinite(n))) return -2;
  return power_lakatos(static_cast<std::size_t>(m), dt, static_cast<std::size_t>(nstrata), strata_w, hE, hC, loss, noncomp, dropin,
                       rate_type, accrual, w, q, alpha, sides, power, n, out, seq);
} catch (...) { return -9; }

int sc_power_sim(int type, int test, int m, const double* cut, int nstrata, const double* strata_w, const double* h1, const double* h2,
                 const double* hr, const double* loss, const double* noncomp, const double* dropin, double q, double sd_x, double corr,
                 double accrual, double followup, double alpha, int sides, double power, double n, double n0, int nsim,
                 double tau, int rmst_est, unsigned long long seed, double* out) try {
  if (type < 0 || type > 2 || test < 0 || test > 5 || rmst_est < 0 || rmst_est > 1 || m <= 0 || nstrata <= 0 || nsim <= 0 || !cut || !strata_w || !h1 || !hr ||
      !out || (sides != 1 && sides != 2) || (type == 0) != (h2 == nullptr))
    return -1;
  if (std::isnan(power) == std::isnan(n)) return -1;
  if (!(cut[0] == 0.0)) return -2;
  for (int j = 1; j < m; ++j) if (!std::isfinite(cut[j]) || !(cut[j] > cut[j - 1])) return -2;
  double ssum = 0.0;
  for (int s = 0; s < nstrata; ++s) { if (!std::isfinite(strata_w[s]) || !(strata_w[s] > 0.0)) return -2; ssum += strata_w[s]; }
  if (std::fabs(ssum - 1.0) > 1e-9) return -2;
  const int K = m * nstrata;
  bool switches = false;
  for (const double* x : {h1, h2, loss, noncomp, dropin}) {
    if (!x) continue;
    for (int k = 0; k < K; ++k) {
      if (!std::isfinite(x[k]) || !(x[k] >= 0.0)) return -2;
      if ((x == noncomp || x == dropin) && x[k] > 0.0) switches = true;
    }
  }
  for (int j = 0; j < m; ++j) if (!std::isfinite(hr[j]) || !(hr[j] > 0.0)) return -2;
  if (!(q > 0.0 && q < 1.0) || !(corr > -1.0 && corr < 1.0)) return -2;
  if (!std::isnan(sd_x) && !(sd_x > 0.0 && std::isfinite(sd_x))) return -2;
  if (!std::isfinite(accrual) || !(accrual >= 0.0) || !std::isfinite(followup) || !(followup >= 0.0) || !(accrual + followup > 0.0))
    return -2;
  if (!(alpha > 0.0 && alpha < 1.0)) return -2;
  if (!std::isnan(power) && !(power > 0.0 && power < 1.0)) return -2;
  if (!std::isnan(n) && !(n >= 2.0 && n <= 16777216.0)) return -2;
  if (!std::isnan(n0) && !(n0 > 0.0 && std::isfinite(n0))) return -2;
  if (nsim > 10000000) return -2;
  const bool cox_test = test == 1 || test == 2;
  if (test == 5 ? type != 0 : (type < 2 ? test > 2 : test < 3)) return -8;
  if (!std::isnan(sd_x) && (type != 0 || !cox_test || switches)) return -8;
  if (corr != 0.0 && !(cox_test || test == 4)) return -8;
  if (type == 2 && switches) return -8;
  if (test == 4 && nstrata > 1) return -8;
  if (test == 5) {
    if (!std::isfinite(tau) || !(tau > 0.0) || !(tau <= accrual + followup)) return -2;
    if (type != 0 || !std::isnan(sd_x) || corr != 0.0 || nstrata > 1 || switches) return -8;
  }
  PowerSimDesign d;
  d.tau = tau; d.rmst_est = rmst_est;
  d.type = type; d.test = test; d.m = static_cast<std::size_t>(m); d.cut = cut; d.ns = static_cast<std::size_t>(nstrata);
  d.sw = strata_w; d.h1 = h1; d.h2 = h2; d.hr = hr; d.loss = loss; d.noncomp = noncomp; d.dropin = dropin; d.q = q; d.sd_x = sd_x;
  d.corr = corr; d.accrual = accrual; d.followup = followup; d.alpha = alpha; d.sides = sides;
  return power_sim(d, power, n, n0, nsim, static_cast<std::uint64_t>(seed), out);
} catch (...) { return -9; }

int sc_power_rmst(int m, const double* cut, const double* h0, const double* hr, const double* loss, double ratio, double accrual,
                  double followup, int nt, const double* tau, double alpha, int sides, double power, double n, int estimator,
                  int msize, int reps, const double* phi_in, unsigned long long seed, double* out, int* best) try {
  if (m <= 0 || nt <= 0 || !cut || !h0 || !hr || !tau || !out || (sides != 1 && sides != 2) || estimator < 0 || estimator > 1 ||
      msize <= 0 || reps <= 0)
    return -1;
  if (std::isnan(power) == std::isnan(n)) return -1;
  if (!(cut[0] == 0.0)) return -2;
  for (int j = 1; j < m; ++j) if (!std::isfinite(cut[j]) || !(cut[j] > cut[j - 1])) return -2;
  for (int j = 0; j < m; ++j) {
    if (!std::isfinite(h0[j]) || !(h0[j] >= 0.0) || !std::isfinite(hr[j]) || !(hr[j] > 0.0)) return -2;
    if (loss && (!std::isfinite(loss[j]) || !(loss[j] >= 0.0))) return -2;
  }
  if (!std::isfinite(ratio) || !(ratio > 0.0) || !(alpha > 0.0 && alpha < 1.0)) return -2;
  if (!std::isfinite(accrual) || !(accrual >= 0.0) || !std::isfinite(followup) || !(followup >= 0.0) || !(accrual + followup > 0.0))
    return -2;
  for (int k = 0; k < nt; ++k) if (!std::isfinite(tau[k]) || !(tau[k] > 0.0) || !(tau[k] <= accrual + followup)) return -2;
  if (!std::isnan(power) && !(power > 0.0 && power < 1.0)) return -2;
  if (!std::isnan(n) && !(n > 0.0 && std::isfinite(n))) return -2;
  if (msize < 10 || msize > 10000000 || reps > 100000) return -2;
  if (phi_in) for (int k = 0; k < 2 * nt; ++k) if (!std::isfinite(phi_in[k]) || !(phi_in[k] > 0.0)) return -2;
  PowerRmstDesign d;
  d.m = static_cast<std::size_t>(m); d.cut = cut; d.h0 = h0; d.hr = hr; d.loss = loss; d.ratio = ratio; d.accrual = accrual;
  d.followup = followup; d.alpha = alpha; d.sides = sides; d.estimator = estimator; d.msize = static_cast<std::size_t>(msize);
  d.reps = static_cast<std::size_t>(reps);
  return power_rmst(d, tau, static_cast<std::size_t>(nt), power, n, phi_in, static_cast<std::uint64_t>(seed), out, best);
} catch (...) { return -9; }

// ---- group-sequential designs (stage S5 of R8b) ----
static int gs_check_info(int k, const double* info, int r) {
  if (k <= 0 || !info || r < 6 || r > 64) return -1;
  for (int j = 0; j < k; ++j) if (!std::isfinite(info[j]) || !(info[j] > 0.0) || (j > 0 && !(info[j] > info[j - 1]))) return -2;
  return 0;
}

int sc_gs_spend(int family, double par, double alpha, int k, const double* t, double* out) try {
  if (family < 0 || family > 3 || k <= 0 || !t || !out) return -1;
  if (!(alpha > 0.0 && alpha < 1.0) || !std::isfinite(par)) return -2;
  if (family == 3 && !(par > 0.0)) return -2;
  for (int j = 0; j < k; ++j) {
    if (!(t[j] >= 0.0 && t[j] <= 1.0) || (j > 0 && t[j] < t[j - 1])) return -2;
    out[j] = gs::spend_value(family, par, alpha, t[j]);
  }
  return 0;
} catch (...) { return -9; }

int sc_gs_probs(int k, const double* info, const double* a, const double* b, const double* ia, const double* ib, double theta, int r,
                double* up, double* lo, double* inner) try {
  if (!a || !b || !up || !lo || !inner || (ia == nullptr) != (ib == nullptr)) return -1;
  if (const int e = gs_check_info(k, info, r)) return e;
  if (!std::isfinite(theta)) return -2;
  for (int j = 0; j < k; ++j) {
    if (std::isnan(a[j]) || std::isnan(b[j]) || !(a[j] <= b[j])) return -2;
    if (ia && (std::isnan(ia[j]) != std::isnan(ib[j]) || (std::isfinite(ia[j]) && !(a[j] <= ia[j] && ia[j] < ib[j] && ib[j] <= b[j])))) return -2;
  }
  gs::probs(static_cast<std::size_t>(k), info, a, b, ia, ib, theta, r, up, lo, inner);
  return 0;
} catch (...) { return -9; }

int sc_gs_bounds_spend(int k, const double* info, int mode, const double* cum_spend, int r, double* b, double* a) try {
  if (!cum_spend || !b || !a || (mode != 0 && mode != 1)) return -1;
  if (const int e = gs_check_info(k, info, r)) return e;
  for (int j = 0; j < k; ++j) if (!std::isfinite(cum_spend[j]) || !(cum_spend[j] >= 0.0 && cum_spend[j] < 0.5) || (j > 0 && !(cum_spend[j] >= cum_spend[j - 1]))) return -2;
  return gs::bounds_spend(static_cast<std::size_t>(k), info, mode, cum_spend, r, b, a);
} catch (...) { return -9; }

static int gs_check_spend(int k, const double* cum, double top) {
  for (int j = 0; j < k; ++j) if (!std::isfinite(cum[j]) || !(cum[j] >= 0.0 && cum[j] < top) || (j > 0 && !(cum[j] >= cum[j - 1]))) return -2;
  return 0;
}

int sc_gs_bounds_beta(int k, const double* info, int mode, double theta, const double* cum_alpha, const double* cum_beta, int r, double* b,
                      double* a, int* kend) try {
  if (!cum_alpha || !cum_beta || !b || !a || !kend || mode < 0 || mode > 2) return -1;
  if (const int e = gs_check_info(k, info, r)) return e;
  if (!(theta > 0.0) || !std::isfinite(theta)) return -2;
  if (gs_check_spend(k, cum_alpha, 0.5) || gs_check_spend(k, cum_beta, 1.0)) return -2;
  if (!(cum_alpha[k - 1] > 0.0)) return -2;
  double gap;
  return gs::bounds_beta(static_cast<std::size_t>(k), info, mode, theta, cum_alpha, cum_beta, r, false, b, a, kend, &gap);
} catch (...) { return -9; }

int sc_gs_imax(int k, const double* frac, int mode, double theta, const double* cum_alpha, const double* cum_beta, int r, double* out_info) try {
  if (!frac || !cum_alpha || !cum_beta || !out_info || mode < 0 || mode > 3) return -1;
  if (const int e = gs_check_info(k, frac, r)) return e;
  if (std::fabs(frac[k - 1] - 1.0) > 1e-12) return -2;
  if (!(theta > 0.0) || !std::isfinite(theta)) return -2;
  if (gs_check_spend(k, cum_alpha, 0.5) || gs_check_spend(k, cum_beta, 1.0)) return -2;
  if (!(cum_alpha[k - 1] > 0.0) || !(cum_beta[k - 1] > 0.0)) return -2;
  if (mode == 3) {
    std::vector<double> bb(static_cast<std::size_t>(k));
    return gs::imax_nofutility(static_cast<std::size_t>(k), frac, theta, cum_alpha, cum_beta[k - 1], r, out_info, bb.data());
  }
  return gs::imax_beta(static_cast<std::size_t>(k), frac, mode, theta, cum_alpha, cum_beta, r, out_info);
} catch (...) { return -9; }

int sc_gs_bounds_const(int k, const double* info, int mode, const double* shape, const int* free_k, double alpha_tail, int r, double* b,
                       double* a, double* out_c) try {
  if (!shape || !free_k || !b || !a || !out_c || (mode != 0 && mode != 1)) return -1;
  if (const int e = gs_check_info(k, info, r)) return e;
  if (!(alpha_tail > 0.0 && alpha_tail < 0.5)) return -2;
  int nfree = 0;
  for (int j = 0; j < k; ++j) {
    if (!std::isfinite(shape[j]) || (free_k[j] != 0 && free_k[j] != 1)) return -2;
    if (free_k[j] == 1 && !(shape[j] > 0.0)) return -2;
    nfree += free_k[j];
  }
  if (nfree == 0) return -2;
  return gs::bounds_const(static_cast<std::size_t>(k), info, mode, shape, free_k, alpha_tail, r, b, a, out_c);
} catch (...) { return -9; }

int sc_gs_imax_fixed(int k, const double* frac, int mode, double theta, const double* shape, const int* free_k, double alpha_tail, double beta,
                     int r, double* out_info, double* b) try {
  if (!frac || !shape || !free_k || !out_info || !b || (mode != 0 && mode != 1)) return -1;
  if (const int e = gs_check_info(k, frac, r)) return e;
  if (std::fabs(frac[k - 1] - 1.0) > 1e-12) return -2;
  if (!(theta > 0.0) || !std::isfinite(theta)) return -2;
  if (!(alpha_tail > 0.0 && alpha_tail < 0.5) || !(beta > 0.0 && beta < 1.0)) return -2;
  int nfree = 0;
  for (int j = 0; j < k; ++j) {
    if (!std::isfinite(shape[j]) || (free_k[j] != 0 && free_k[j] != 1)) return -2;
    if (free_k[j] == 1 && !(shape[j] > 0.0)) return -2;
    nfree += free_k[j];
  }
  if (nfree == 0) return -2;
  return gs::imax_fixed(static_cast<std::size_t>(k), frac, mode, theta, shape, free_k, alpha_tail, beta, r, out_info, b);
} catch (...) { return -9; }

// ---- group-sequential designs for survival data (stage S7 of R8b) ----
int sc_gs_info_events(int k, const double* x, double q, int to_info, double* out) try {
  if (k <= 0 || !x || !out || (to_info != 0 && to_info != 1)) return -1;
  if (!(q > 0.0 && q < 1.0)) return -2;
  const double v = q * (1.0 - q);                                             // Schoenfeld (1983) eq. (1); J&T sec. 17.2
  for (int j = 0; j < k; ++j) {
    if (!std::isfinite(x[j]) || !(x[j] > 0.0)) return -2;
    out[j] = to_info ? x[j] * v : x[j] / v;
  }
  return 0;
} catch (...) { return -9; }

int sc_gs_survival(int mode, int k, const double* x, int m, const double* cut, const double* haz, const double* loss, double hr, double q,
                   double a, double f, int integ, double n_total, double* out_events, double* out_times, double* out_enrolled,
                   double* out_n) try {
  if (k <= 0 || m <= 0 || !x || !cut || !haz || !out_events || !out_times || !out_enrolled || mode < 0 || mode > 2 ||
      (integ != 0 && integ != 1) || (mode == 2 && !out_n)) return -1;
  if (!(cut[0] == 0.0)) return -2;
  for (int j = 1; j < m; ++j) if (!std::isfinite(cut[j]) || !(cut[j] > cut[j - 1])) return -2;
  for (int j = 0; j < m; ++j) if (!std::isfinite(haz[j]) || !(haz[j] >= 0.0) || (loss && (!std::isfinite(loss[j]) || !(loss[j] >= 0.0)))) return -2;
  if (!std::isfinite(hr) || !(hr > 0.0) || !(q > 0.0 && q < 1.0)) return -2;
  if (!std::isfinite(a) || !(a >= 0.0) || !std::isfinite(f) || !(f >= 0.0) || !(a + f > 0.0)) return -2;
  if (mode != 2 && !(n_total > 0.0 && std::isfinite(n_total))) return -2;
  for (int j = 0; j < k; ++j) if (!std::isfinite(x[j]) || !(x[j] > 0.0) || (j > 0 && !(x[j] > x[j - 1]))) return -2;
  const std::size_t mm = static_cast<std::size_t>(m);
  const double tmax = a + f;
  double ev = 0.0, en = 0.0;
  if (mode == 2) {                                                            // subjects for the planned final events
    if (int e = gs::expected_events(mm, cut, haz, loss, hr, q, a, 1.0, integ, tmax, &ev, &en)) return e;
    if (!(ev > 0.0)) return -3;
    n_total = x[k - 1] / ev;
    *out_n = n_total;
  }
  if (mode == 1) {
    for (int j = 0; j < k; ++j) {
      if (int e = gs::expected_events(mm, cut, haz, loss, hr, q, a, n_total, integ, x[j], &ev, &en)) return e;
      out_events[j] = ev; out_times[j] = x[j]; out_enrolled[j] = en;
    }
    return 0;
  }
  int rc = 0;
  for (int j = 0; j < k; ++j) {
    const double target = x[j];
    double top = 0.0;
    if (int e = gs::expected_events(mm, cut, haz, loss, hr, q, a, n_total, integ, tmax, &top, &en)) return e;
    if (target > top * (1.0 + 1e-9)) return -3;                               // the events are not reached by the end of follow-up
    auto g = [&](double T) { double e1 = 0.0, e2 = 0.0; if (gs::expected_events(mm, cut, haz, loss, hr, q, a, n_total, integ, T, &e1, &e2)) rc = -9; return target - e1; };
    const double T = target >= top ? tmax : gs::root_decreasing(g, 0.0, tmax, 1e-13);
    if (rc) return rc;
    gs::expected_events(mm, cut, haz, loss, hr, q, a, n_total, integ, T, &ev, &en);
    out_events[j] = ev; out_times[j] = T; out_enrolled[j] = en;
  }
  return 0;
} catch (...) { return -9; }

int sc_gs_expected(int k, const double* info, const double* a, const double* b, const double* ia, const double* ib, double theta, int r,
                   int nq, const double* qty, double* out_exp, double* out_pstop) try {
  if (nq <= 0 || !qty || !out_exp || !out_pstop || !a || !b || (ia == nullptr) != (ib == nullptr)) return -1;
  if (const int e = gs_check_info(k, info, r)) return e;
  if (!std::isfinite(theta)) return -2;
  for (int j = 0; j < k; ++j) {
    if (std::isnan(a[j]) || std::isnan(b[j]) || !(a[j] <= b[j])) return -2;
    if (ia && (std::isnan(ia[j]) != std::isnan(ib[j]) || (std::isfinite(ia[j]) && !(a[j] <= ia[j] && ia[j] < ib[j] && ib[j] <= b[j])))) return -2;
  }
  for (int i = 0; i < nq * k; ++i) if (!std::isfinite(qty[i])) return -2;
  std::vector<double> up(static_cast<std::size_t>(k)), lo(up), in(up);
  gs::probs(static_cast<std::size_t>(k), info, a, b, ia, ib, theta, r, up.data(), lo.data(), in.data());
  double cum = 0.0;
  for (int j = 0; j < k; ++j) {
    out_pstop[j] = up[j] + lo[j] + in[j];
    cum += out_pstop[j];
  }
  out_pstop[k - 1] += std::max(0.0, 1.0 - cum);                               // the last analysis stops every path still running
  for (int i = 0; i < nq; ++i) {
    double s = 0.0;
    for (int j = 0; j < k; ++j) s += out_pstop[j] * qty[i * k + j];
    out_exp[i] = s;
  }
  return 0;
} catch (...) { return -9; }

int sc_gs_scales(int k, const double* info, const double* z, double null_log_hr, double* out_p, double* out_hr) try {
  if (k <= 0 || !info || !z || !out_p || !out_hr || !std::isfinite(null_log_hr)) return -1;
  for (int j = 0; j < k; ++j) {
    if (!std::isfinite(info[j]) || !(info[j] > 0.0)) return -2;
    if (std::isnan(z[j])) return -2;
    // theta = log(null hazard ratio) - log(hr): a positive Z favours the experimental group; J&T sec. 17.2: estimate Z / sqrt(I)
    out_p[j] = 0.5 * std::erfc(z[j] / std::sqrt(2.0));
    out_hr[j] = std::exp(null_log_hr - z[j] / std::sqrt(info[j]));
  }
  return 0;
} catch (...) { return -9; }

// Stage S8: conditional and predictive power of a fixed-sample reference test at interim analyses (J&T 2025, eq. 11.3, 11.9, 11.12).
int sc_gs_condpower(int n, const double* info_k, const double* z, double info_final, double crit, int sides, int kind,
                    const double* theta, double* out) try {
  if (n <= 0 || !info_k || !z || !out || (kind == 0 && !theta) || (sides != 1 && sides != 2) || (kind != 0 && kind != 1)) return -1;
  if (!std::isfinite(info_final) || !(info_final > 0.0) || !std::isfinite(crit) || !(crit > 0.0)) return -2;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(info_k[i]) || !(info_k[i] > 0.0) || info_k[i] > info_final) return -2;
    if (!std::isfinite(z[i]) || (kind == 0 && !std::isfinite(theta[i]))) return -2;
    out[i] = survcore::gs::cond_power_value(kind, sides, info_k[i], info_final, crit, z[i], kind == 0 ? theta[i] : 0.0);
  }
  return 0;
} catch (...) { return -9; }

// Stochastic curtailment boundaries on the Z scale (Lan, Simon & Halperin 1982; J&T 2025, eq. 11.4, 11.5, 11.10-11.12).
int sc_gs_curtail(int n, const double* info_k, double info_final, double crit, int sides, int kind, int accept, double theta, double gamma,
                  double* out) try {
  if (n <= 0 || !info_k || !out || (sides != 1 && sides != 2) || (kind != 0 && kind != 1) || (accept != 0 && accept != 1)) return -1;
  if (!std::isfinite(info_final) || !(info_final > 0.0) || !std::isfinite(crit) || !(crit > 0.0) || !std::isfinite(theta)) return -2;
  if (!(gamma > 0.5 && gamma < 1.0)) return -2;
  if (sides == 2 && (accept == 1 || (kind == 0 && theta != 0.0))) return -3;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(info_k[i]) || !(info_k[i] > 0.0) || !(info_k[i] < info_final)) return -2;
    out[i] = survcore::gs::curtail_bound(kind, sides, accept, info_k[i], info_final, crit, theta, gamma);
  }
  return 0;
} catch (...) { return -9; }

// Stage S8: stage-wise p-value, confidence interval and median unbiased estimate after a group-sequential test (J&T 2025, sec. 9.4-9.6).
int sc_gs_stagewise(int t, const double* info, const double* a, const double* b, double z, double level, int r, double* out) try {
  if (!a || !b || !out) return -1;
  if (const int e = gs_check_info(t, info, r)) return e;
  if (!std::isfinite(z) || !(level > 0.0 && level < 1.0)) return -2;
  for (int j = 0; j < t; ++j) {
    if (std::isnan(a[j]) || std::isnan(b[j]) || !(a[j] <= b[j])) return -2;
    if (j + 1 < t && !(a[j] < b[j])) return -2;
  }
  gs::stagewise_inference(static_cast<std::size_t>(t), info, a, b, z, level, r, out);
  return 0;
} catch (...) { return -9; }

// Stage S8: critical value of the parent test and repeated p-value (J&T 2025, ch. 10, eq. 10.3-10.5, sec. 10.4).
int sc_gs_rci(int j, int at, const double* info, int kind, int family, double par, const double* frac, const double* shape, const int* free_k,
              double alpha, double z, int r, double* out) try {
  if (!out || (kind != 0 && kind != 1) || at < 1 || at > j) return -1;
  if (const int e = gs_check_info(j, info, r)) return e;
  if (!(alpha > 0.0 && alpha < 0.5) || !std::isfinite(z) || !std::isfinite(par)) return -2;
  if (kind == 0) {
    if (!frac || family < 0 || family > 3 || (family == 3 && !(par > 0.0))) return -1;
    for (int i = 0; i < j; ++i) if (!(frac[i] > 0.0) || !std::isfinite(frac[i]) || (i > 0 && !(frac[i] > frac[i - 1]))) return -2;
  } else {
    if (!shape || !free_k) return -1;
    for (int i = 0; i < j; ++i) if (!std::isfinite(shape[i]) || !(shape[i] > 0.0)) return -2;
  }
  gs::rci_inference(static_cast<std::size_t>(j), static_cast<std::size_t>(at), info, kind, family, par, frac, shape, free_k, alpha, z, r, out);
  return 0;
} catch (...) { return -9; }

// ---- adaptive designs (stage S9 of R8b; Wassmer & Brannath 2016, ch. 6) ----
// Levels of a two-stage combination test (test 0 weighted Fisher product test p1 p2^w <= c, w > 0 (W&B sec. 6.2.2-6.2.3); test 1 weighted
// inverse normal test with first-stage weight w in (0, 1) (sec. 6.2.4); test 2 circular conditional error function of Proschan and Hunsberger
// (sec. 6.3.1), mode 1 only). Stop with rejection if p1 <= alpha1, retain if p1 > alpha0, otherwise reject by the combination test.
// mode 0: alpha1 = par given, the critical value follows; mode 1: the critical value of the test without early rejection at level alpha
// (alpha0 = 1), alpha1 follows from the level condition (6.1); mode 2: equal local levels alpha1 = alpha2 (Pocock type, Table 6.2).
// out: alpha1, critical value (Fisher: product scale c; inverse normal and circular: z scale u), second-stage local level alpha2.
// Code -3: no design with these arguments (for example a first-stage level below the intrinsic boundary c of Fisher's test).
int sc_ad_levels(int test, int mode, double alpha, double alpha0, double par, double w, int r, double* out) try {
  if (!out || test < 0 || test > 2 || mode < 0 || mode > 2 || (test == 2 && mode != 1) || r < 6 || r > 64) return -1;
  if (!(alpha > 0.0 && alpha < 1.0) || !(alpha0 > 0.0 && alpha0 <= 1.0)) return -2;
  if (test == 0 && !(w > 0.0 && std::isfinite(w))) return -2;
  if (test == 1 && !(w > 0.0 && w < 1.0)) return -2;
  if (test == 2 && !(alpha0 <= 0.5)) return -2;
  if (mode == 0 && !(par > 0.0 && par < alpha)) return -2;
  return ad::design_levels(test, mode, alpha, alpha0, par, w, r, out);
} catch (...) { return -9; }

// K-stage Fisher product test (slice 4; W&B sec. 6.5, eq. (6.19)). sc_ad_fisher_k: thresholds c[0..K-1] on the product of the stage-wise
// p-values and the stage-wise errors P[0..K-1] of a design at level alpha with retention levels a0[0..K-2] (1 = no futility rule); mode 0 user
// cumulative spending par[0..K-1] (non-decreasing, par[K-1] = alpha), mode 1 equal local levels, mode 2 full level at the last stage.
// Code -3: no design with these arguments. sc_ad_fisher_p: the stage-wise errors P[0..K-1] for given thresholds c.
int sc_ad_fisher_k(int K, int mode, double alpha, const double* a0, const double* par, double* c, double* P) try {
  if (K < 1 || K > 6 || mode < 0 || mode > 2 || !c || !P || (K > 1 && !a0) || (mode == 0 && !par)) return -1;
  if (!(alpha > 0.0 && alpha < 1.0)) return -2;
  for (int k = 0; k < K - 1; ++k) if (!(a0[k] > 0.0 && a0[k] <= 1.0)) return -2;
  if (mode == 0) {
    for (int k = 0; k < K; ++k) if (!(par[k] > 0.0 && par[k] <= alpha)) return -2;
    if (std::fabs(par[K - 1] - alpha) > 1e-12) return -2;
  }
  return ad::fisher_multi_design(K, mode, alpha, a0, par, c, P);
} catch (...) { return -9; }

int sc_ad_fisher_p(int K, const double* c, const double* a0, double* P) try {
  if (K < 1 || K > 6 || !c || !P || (K > 1 && !a0)) return -1;
  for (int k = 0; k < K - 1; ++k) if (!(a0[k] > 0.0 && a0[k] <= 1.0)) return -2;
  return ad::fisher_multi_probs(K, c, a0, P) == 0 ? 0 : -2;
} catch (...) { return -9; }

// Conditional error function A(p1) of a two-stage design (W&B sec. 6.3.2): 1 for p1 <= alpha1, 0 for p1 > alpha0, in between test 0 Fisher
// min(1, (c / p1)^(1 / w)) with c = crit, test 1 inverse normal 1 - Phi((u - w1 z1) / sqrt(1 - w1^2)), z1 = Phi^-1(1 - p1), u = crit
// (eq. (6.11)), test 2 circular (eq. (6.10), crit ignored).
int sc_ad_cef(int test, int n, const double* p1, double alpha1, double alpha0, double crit, double w, double* out) try {
  if (!p1 || !out || n <= 0 || test < 0 || test > 2) return -1;
  if (!(alpha1 >= 0.0 && alpha1 < 1.0) || !(alpha0 > alpha1 && alpha0 <= 1.0)) return -2;
  if (test == 0 && (!(w > 0.0 && std::isfinite(w)) || !(crit > 0.0 && crit < 1.0))) return -2;
  if (test == 1 && (!(w > 0.0 && w < 1.0) || !std::isfinite(crit))) return -2;
  if (test == 2 && (!(alpha1 > 0.0) || !(alpha0 <= 0.5))) return -2;
  for (int i = 0; i < n; ++i) {
    if (!(p1[i] >= 0.0 && p1[i] <= 1.0)) return -2;
    double a;
    if (p1[i] <= alpha1) a = 1.0;
    else if (p1[i] > alpha0) a = 0.0;
    else if (test == 0) a = std::min(1.0, std::pow(crit / p1[i], 1.0 / w));
    else if (test == 1) a = 1.0 - pnorm_std((crit - w * qnorm_p(1.0 - p1[i])) / std::sqrt(1.0 - w * w));
    else a = ad::cef_circular(p1[i], alpha1, alpha0);
    out[i] = a;
  }
  return 0;
} catch (...) { return -9; }

// Conditional rejection probability of a group-sequential design given the statistic z at analysis `at` (1-based, at < k): the CRP principle
// of Mueller & Schaefer (2001, 2004) (W&B eq. (6.14) and sec. 6.3.3; for two stages eq. (6.12)-(6.13); J&T sec. 23.5). By independent
// increments the remainder is a canonical process of information I_j - I_at started at the observed score z sqrt(I_at), with boundaries
// (b_j sqrt(I_j) - z sqrt(I_at)) / sqrt(I_j - I_at); its exit probabilities under the drift theta come from the recursion of stage S5.
// out[0] = P(reject later: upper boundary crossed), out[1] = P(lower boundary crossed later).
int sc_ad_crp_gs(int k, const double* info, const double* a, const double* b, int at, double z, double theta, int r, double* out) try {
  if (!a || !b || !out || at < 1 || at >= k) return -1;
  if (const int e = gs_check_info(k, info, r)) return e;
  if (!std::isfinite(z) || !std::isfinite(theta)) return -2;
  for (int j = 0; j < k; ++j) if (std::isnan(a[j]) || std::isnan(b[j]) || !(a[j] <= b[j])) return -2;
  const int m = k - at;
  std::vector<double> J(static_cast<std::size_t>(m)), aa(static_cast<std::size_t>(m)), bb(static_cast<std::size_t>(m)),
      up(static_cast<std::size_t>(m)), lo(static_cast<std::size_t>(m)), in(static_cast<std::size_t>(m));
  const double Ik = info[at - 1], sk = z * std::sqrt(Ik);
  for (int j = 0; j < m; ++j) {
    const double Ij = info[at + j], d = std::sqrt(Ij - Ik);
    J[static_cast<std::size_t>(j)] = Ij - Ik;
    aa[static_cast<std::size_t>(j)] = (a[at + j] * std::sqrt(Ij) - sk) / d;
    bb[static_cast<std::size_t>(j)] = (b[at + j] * std::sqrt(Ij) - sk) / d;
  }
  gs::probs(static_cast<std::size_t>(m), J.data(), aa.data(), bb.data(), nullptr, nullptr, theta, r, up.data(), lo.data(), in.data());
  double su = 0.0, sl = 0.0;
  for (int j = 0; j < m; ++j) { su += up[static_cast<std::size_t>(j)]; sl += lo[static_cast<std::size_t>(j)]; }
  out[0] = su; out[1] = sl;
  return 0;
} catch (...) { return -9; }

// ---- adaptive designs, slice 2: conditional power and re-assessment of the second-stage information (W&B ch. 7) ----
// Conditional power (7.2) of the two-stage design at the conditional error values a[i] = A(p1), drift theta[i] and information info2[i] of the second stage.
int sc_ad_condpower(int n, const double* a, const double* theta, const double* info2, double* out) try {
  if (!a || !theta || !info2 || !out || n <= 0) return -1;
  for (int i = 0; i < n; ++i)
    if (!(a[i] >= 0.0 && a[i] <= 1.0) || !std::isfinite(theta[i]) || !(info2[i] >= 0.0 && std::isfinite(info2[i]))) return -2;
  for (int i = 0; i < n; ++i) out[i] = ad::cond_power(a[i], theta[i], info2[i]);
  return 0;
} catch (...) { return -9; }

// Information of the second stage that reaches the conditional power cp at theta (7.4), bounded by [imin, imax] (7.6); `achieved` is the power at that information.
int sc_ad_reassess(int n, const double* a, const double* theta, double cp, double imin, double imax, double* info, double* achieved) try {
  if (!a || !theta || !info || !achieved || n <= 0) return -1;
  if (!(cp > 0.0 && cp < 1.0) || !(imin >= 0.0 && std::isfinite(imin)) || !(imax >= imin && std::isfinite(imax))) return -2;
  for (int i = 0; i < n; ++i) if (!(a[i] >= 0.0 && a[i] <= 1.0) || !std::isfinite(theta[i])) return -2;
  for (int i = 0; i < n; ++i) {
    info[i] = ad::reassess_info(a[i], theta[i], cp, imin, imax);
    achieved[i] = std::isnan(info[i]) ? ad::cond_power(a[i], theta[i], 0.0) : ad::cond_power(a[i], theta[i], info[i]);
  }
  return 0;
} catch (...) { return -9; }

// Slice 3 (W&B ch. 8). Overall p-value of the stage-wise ordering (eq. (8.1), (8.2)) and repeated p-values (eq. (8.3)-(8.5)) of a two-stage
// combination test (test 0 weighted Fisher, exponent w; test 1 inverse normal, first-stage weight w) with levels alpha1 (0 = none), alpha0
// (1 = none) of the design at level alpha. p2[i] NaN: the second stage is absent (qstage NaN unless the first stage decides, qrep2 NaN).
int sc_ad_pvalue(int test, double alpha, double alpha1, double alpha0, double w, int r, int n, const double* p1, const double* p2,
                 double* qstage, double* qrep1, double* qrep2) try {
  if (!p1 || !p2 || !qstage || !qrep1 || !qrep2 || n <= 0 || (test != 0 && test != 1) || r < 6 || r > 64) return -1;
  if (!(alpha > 0.0 && alpha < 1.0) || !(alpha1 >= 0.0 && alpha1 < alpha) || !(alpha0 > alpha1 && alpha0 <= 1.0)) return -2;
  if (test == 0 && !(w > 0.0 && std::isfinite(w))) return -2;
  if (test == 1 && !(w > 0.0 && w < 1.0)) return -2;
  for (int i = 0; i < n; ++i)
    if (!(p1[i] > 0.0 && p1[i] < 1.0) || !(std::isnan(p2[i]) || (p2[i] > 0.0 && p2[i] < 1.0))) return -2;
  const double rho1 = alpha1 / alpha, rho0 = alpha0 >= 1.0 ? std::numeric_limits<double>::infinity() : alpha0 / alpha;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const bool intr = ad::is_intrinsic(test, alpha, alpha1, alpha0, w);
  for (int i = 0; i < n; ++i) {
    const bool stop = !(p1[i] > alpha1 && p1[i] <= alpha0);
    qstage[i] = stop ? p1[i] : (std::isnan(p2[i]) ? nan : ad::pvalue_stage(test, p1[i], p2[i], alpha1, alpha0, w, r));
    qrep1[i] = ad::repeated_pvalue(test, rho1, rho0, intr, w, r, p1[i], nan);
    qrep2[i] = std::isnan(p2[i]) ? nan : ad::repeated_pvalue(test, rho1, rho0, intr, w, r, p1[i], p2[i]);
  }
  return 0;
} catch (...) { return -9; }

// Lower confidence bounds at the confidence level 1 - gamma (sec. 8.2): lexact (exact, stage-wise ordering; for a trial that follows the stopping
// rule of the design at level alpha), lrep1 and lrep2 (repeated bounds of stage 1 and 2). est2, se2 NaN: no second stage (lexact is then defined
// only when the first stage stopped the trial; lrep2 NaN). NaN where the family of the repeated design has no member at gamma (code of the bound).
int sc_ad_bound(int test, double alpha, double alpha1, double alpha0, double w, int r, double gamma, int n, const double* est1, const double* se1,
                const double* est2, const double* se2, double* lexact, double* lrep1, double* lrep2) try {
  if (!est1 || !se1 || !est2 || !se2 || !lexact || !lrep1 || !lrep2 || n <= 0 || (test != 0 && test != 1) || r < 6 || r > 64) return -1;
  if (!(alpha > 0.0 && alpha < 1.0) || !(alpha1 >= 0.0 && alpha1 < alpha) || !(alpha0 > alpha1 && alpha0 <= 1.0) || !(gamma > 0.0 && gamma < 1.0)) return -2;
  if (test == 0 && !(w > 0.0 && std::isfinite(w))) return -2;
  if (test == 1 && !(w > 0.0 && w < 1.0)) return -2;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(est1[i]) || !(se1[i] > 0.0 && std::isfinite(se1[i]))) return -2;
    if (std::isnan(est2[i]) != std::isnan(se2[i])) return -2;
    if (!std::isnan(est2[i]) && (!std::isfinite(est2[i]) || !(se2[i] > 0.0 && std::isfinite(se2[i])))) return -2;
  }
  const double rho1 = alpha1 / alpha, rho0 = alpha0 >= 1.0 ? std::numeric_limits<double>::infinity() : alpha0 / alpha;
  const bool intr = ad::is_intrinsic(test, alpha, alpha1, alpha0, w);
  for (int i = 0; i < n; ++i) {
    lexact[i] = ad::bound_exact(test, gamma, alpha1, alpha0, w, r, est1[i], se1[i], est2[i], se2[i]);
    if (ad::bound_repeated(test, gamma, rho1, rho0, intr, w, r, est1[i], se1[i], est2[i], se2[i], &lrep1[i], &lrep2[i]) != 0) {
      lrep1[i] = lrep2[i] = std::numeric_limits<double>::quiet_NaN();
    }
  }
  return 0;
} catch (...) { return -9; }

// Point estimates from the stage-wise estimates (sec. 8.3): ml, the overall maximum likelihood estimate (inverse-variance weights, eq. in sec. 8.3.1);
// fixed, the fixed weighted estimate rho est1 + (1 - rho) est2 (sec. 8.3.2); adapt, the adaptively weighted estimate (eq. (8.14)) with the weights
// w1, w2 = sqrt(1 - w1^2) of the combination test.
int sc_ad_estimates(int n, const double* est1, const double* se1, const double* est2, const double* se2, double w1, double rho, double* ml,
                    double* fixed, double* adapt) try {
  if (!est1 || !se1 || !est2 || !se2 || !ml || !fixed || !adapt || n <= 0) return -1;
  if (!(w1 > 0.0 && w1 < 1.0) || !(rho > 0.0 && rho < 1.0)) return -2;
  for (int i = 0; i < n; ++i)
    if (!std::isfinite(est1[i]) || !std::isfinite(est2[i]) || !(se1[i] > 0.0 && std::isfinite(se1[i])) || !(se2[i] > 0.0 && std::isfinite(se2[i]))) return -2;
  const double w2 = std::sqrt(1.0 - w1 * w1);
  for (int i = 0; i < n; ++i) {
    const double i1 = 1.0 / (se1[i] * se1[i]), i2 = 1.0 / (se2[i] * se2[i]);
    ml[i] = (i1 * est1[i] + i2 * est2[i]) / (i1 + i2);
    fixed[i] = rho * est1[i] + (1.0 - rho) * est2[i];
    const double v1 = w1 / se1[i], v2 = w2 / se2[i];
    adapt[i] = (v1 * est1[i] + v2 * est2[i]) / (v1 + v2);
  }
  return 0;
} catch (...) { return -9; }

// S9 slice 5: stage-wise statistics of a survival trial from cumulative one-sided log-rank statistics (Wassmer and Brannath 2016, ch. 9).
// Input per analysis k = 1..K: lr[k] the cumulative log-rank statistic (positive favours the experimental arm, so that E(lr) = sqrt(d) c theta
// with theta = -log hazard ratio, c = sqrt(r)/(1 + r); sec. 5.3 and eq. (9.6)), d[k] the cumulative number of events (increasing), r[k] the
// allocation ratio. Weights: dplan (planned cumulative events, dplan[-1] = 0) gives wk = sqrt(dplan[k] - dplan[k-1]) (eq. (9.3)); otherwise w must be given.
// Output: z[k] the independent-increment statistic (eq. (9.1)), p[k] = 1 - Phi(z[k]), zin[k] the inverse normal statistic of the first k stages
// (eq. (9.2)), hr[k] the unadjusted estimate of the hazard ratio (eq. (9.5), sign convention above), est[k] and se[k] the stage-wise estimate of
// theta and its standard error (the increment of the statistic divided by its drift: extension of eq. (9.6) to a stage, project rule 10(c)),
// lo[k], hi[k] the two-sided repeated confidence interval of the hazard ratio with the critical value crit[k] (eq. (9.7); NaN where crit[k] is NaN).
int sc_ad_surv(int K, const double* lr, const double* d, const double* r, const double* w, const double* dplan, const double* crit, double* z, double* p,
               double* zin, double* hr, double* est, double* se, double* lo, double* hi) try {
  if (!lr || !d || !r || !crit || !z || !p || !zin || !hr || !est || !se || !lo || !hi || K <= 0 || K > 64) return -1;
  if ((w == nullptr) == (dplan == nullptr)) return -1;
  double dprev = 0.0, pprev = 0.0;
  for (int k = 0; k < K; ++k) {
    if (!std::isfinite(lr[k]) || !(d[k] > dprev && std::isfinite(d[k])) || !(r[k] > 0.0 && std::isfinite(r[k]))) return -2;
    if (!(std::isnan(crit[k]) || (crit[k] > 0.0 && std::isfinite(crit[k])))) return -2;
    if (w && !(w[k] > 0.0 && std::isfinite(w[k]))) return -2;
    if (dplan && !(dplan[k] > pprev && std::isfinite(dplan[k]))) return -2;
    dprev = d[k]; pprev = dplan ? dplan[k] : 0.0;
  }
  double s = 0.0, w2 = 0.0, h = 0.0, dp = 0.0, cp = 0.0, lrp = 0.0, dpl = 0.0;   // running sums and the previous analysis
  for (int k = 0; k < K; ++k) {
    const double ck = std::sqrt(r[k]) / (1.0 + r[k]), dd = d[k] - dp;
    const double wk = w ? w[k] : std::sqrt(dplan[k] - dpl);
    z[k] = (std::sqrt(d[k]) * lr[k] - std::sqrt(dp) * lrp) / std::sqrt(dd);                 // eq. (9.1), lr_0 = d_0 = 0
    p[k] = pnorm_std(-z[k]);
    s += wk * z[k]; w2 += wk * wk;
    zin[k] = s / std::sqrt(w2);                                                              // eq. (9.2)
    hr[k] = std::exp(-lr[k] * (1.0 + r[k]) / (std::sqrt(d[k]) * std::sqrt(r[k])));           // eq. (9.5) with the sign of the convention
    const double g = (d[k] * ck - dp * cp) / std::sqrt(dd);                                   // drift of z[k] per unit of theta (eq. (9.6))
    est[k] = z[k] / g; se[k] = 1.0 / g;
    h += wk * g;
    if (std::isnan(crit[k])) { lo[k] = hi[k] = std::numeric_limits<double>::quiet_NaN(); }
    else {                                                                                   // eq. (9.7): |zin - h theta / sqrt(w2)| <= crit
      const double u = crit[k] * std::sqrt(w2);
      lo[k] = std::exp(-(s + u) / h); hi[k] = std::exp(-(s - u) / h);
    }
    dp = d[k]; cp = ck; lrp = lr[k]; dpl = dplan ? dplan[k] : 0.0;
  }
  return 0;
} catch (...) { return -9; }

// Futility level that corresponds to a conditional power threshold (W&B sec. 7.2): cp0 = Phi(theta sqrt(I2) + Phi^-1(A(alpha0))) gives the conditional
// error aval = A(alpha0) = Phi(Phi^-1(cp0) - theta sqrt(I2)) and the first-stage p-value alpha0 = A^-1(aval) of the conditional error function of the design.
int sc_ad_cef_inv(int test, int n, const double* cp0, const double* theta, const double* info2, double alpha1, double alpha0, double crit, double w,
                  double* aval, double* out) try {
  if (!cp0 || !theta || !info2 || !aval || !out || n <= 0 || test < 0 || test > 2) return -1;
  if (!(alpha1 >= 0.0 && alpha1 < 1.0) || !(alpha0 > alpha1 && alpha0 <= 1.0)) return -2;
  if (test == 0 && (!(w > 0.0 && std::isfinite(w)) || !(crit > 0.0 && crit < 1.0))) return -2;
  if (test == 1 && (!(w > 0.0 && w < 1.0) || !std::isfinite(crit))) return -2;
  if (test == 2 && (!(alpha1 > 0.0) || !(alpha0 <= 0.5) || !(crit > 0.0 && std::isfinite(crit)))) return -2;
  for (int i = 0; i < n; ++i) if (!(cp0[i] > 0.0 && cp0[i] < 1.0) || !std::isfinite(theta[i]) || !(info2[i] >= 0.0 && std::isfinite(info2[i]))) return -2;
  for (int i = 0; i < n; ++i) {
    aval[i] = pnorm_std(qnorm_p(cp0[i]) - theta[i] * std::sqrt(info2[i]));
    out[i] = (aval[i] > 0.0 && aval[i] < 1.0) ? ad::cef_inverse(test, aval[i], crit, w) : std::numeric_limits<double>::quiet_NaN();
  }
  return 0;
} catch (...) { return -9; }
