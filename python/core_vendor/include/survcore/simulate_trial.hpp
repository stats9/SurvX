#pragma once
// Layout of a simulated trial (simulator item 11): staggered entry over an accrual period, analyses at calendar times or at numbers
// of events, and switching between two treatment arms (noncompliance and drop-in).
//
// Sources (project rule 10): Lakatos (1988), Biometrics 44:229-241, sec. 2 and 4: subjects of the experimental arm move to the control
// hazard at the noncompliance rate, subjects of the control arm to the experimental hazard at the drop-in rate; entry over an accrual
// period and a common calendar date of analysis. Event times by inversion of the cumulative hazard (Beyersmann et
// al. 2009); an exponential time of switching with the draw after it from the conditional distribution of the other hazard is the
// continuous-time form of that Markov model. Truth under switching: the integral of the forward equations of the same model.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>
#include "survcore/simulate.hpp"

namespace survcore {
namespace sim {

// Entry times in calendar time with a rate that is constant between the cut points cut[0] = 0 < ... < cut[m]: inversion of the
// piecewise linear distribution function, one uniform number per subject.
inline void accrual_times(std::size_t n, std::size_t m, const double* cut, const double* rate, std::uint64_t seed, double* out) {
  std::vector<double> mass(m + 1, 0.0);
  for (std::size_t j = 0; j < m; ++j) mass[j + 1] = mass[j] + rate[j] * (cut[j + 1] - cut[j]);
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double u = unif(si) * mass[m];
    std::size_t j = 0;
    while (j + 1 < m && u >= mass[j + 1]) ++j;
    out[i] = rate[j] > 0.0 ? cut[j] + (u - mass[j]) / rate[j] : cut[j];
  }
}

// cause of an event at time T with probability proportional to the cause-specific hazards (1-based)
inline int switch_cause(const CsModel& m, const double* xrow, double T, double u, std::vector<double>& lh) {
  double mx = -std::numeric_limits<double>::infinity();
  for (int k = 0; k < m.K; ++k) { lh[k] = par_hazard(m.sp[k], m.th[k], xrow + m.xoff[k], T).logh; if (lh[k] > mx) mx = lh[k]; }
  double tot = 0.0;
  for (int k = 0; k < m.K; ++k) { lh[k] = std::exp(lh[k] - mx); tot += lh[k]; }
  double acc = 0.0;
  for (int k = 0; k < m.K; ++k) { acc += lh[k] / tot; if (u <= acc) return k + 1; }
  return m.K;
}

// X0: covariate rows with the assigned arm, X1: the same rows with the other arm; rate[i] the switching hazard of subject i (0: never).
// time (infinity: never fails), cause (0: never), sw: time of switching (infinity: none before the event). Five uniform numbers per
// subject, always consumed in the same order.
inline void generate_switch(std::size_t n, const CsModel& m, const double* X0, const double* X1, std::size_t ldx, const double* rate,
                            std::uint64_t seed, double* time, int* cause, double* sw) {
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> lh(m.K);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double us = unif(si), e0 = -std::log(unif(si)), uc0 = unif(si), e1 = -std::log(unif(si)), uc1 = unif(si);
    const double* a = X0 + i * ldx;
    const double* b = X1 + i * ldx;
    const double S = rate[i] > 0.0 ? -std::log(us) / rate[i] : inf;
    const double T = invert_cumhaz([&](double t, double* H, double* dH) { total_cumhaz(m, a, t, H, dH); }, e0);
    if (T <= S) {
      time[i] = T; sw[i] = inf;
      cause[i] = std::isfinite(T) ? switch_cause(m, a, T, uc0, lh) : 0;
      continue;
    }
    sw[i] = S;
    double U = invert_cumhaz([&](double t, double* H, double* dH) { total_cumhaz(m, b, t, H, dH); }, total_cumhaz(m, b, S) + e1);
    if (std::isfinite(U) && U <= S) U = std::nextafter(S, inf);
    time[i] = U;
    cause[i] = std::isfinite(U) ? switch_cause(m, b, U, uc1, lh) : 0;
  }
}

// Intention-to-treat truth of one covariate row under switching at the hazard r: with P0(t) = e^{-rt} S0(t) (not yet switched) and
// P1(t) = int_0^t r e^{-rs} S0(s) S1(t)/S1(s) ds (switched), F_k(t) = int_0^t {h_k0 P0 + h_k1 P1} and S(t) = P0(t) + P1(t). Panels
// of length at most tmax / 100, the first graded towards zero; P1 is carried from panel to panel and obtained at every node by an
// inner 20-point rule. A piece is halved until sum_k {F_k(hi) - F_k(lo)} equals S(lo) - S(hi) to 1e-11 (numerical method). cif: m x K, surv: m; times increasing.
inline void truth_switch(const CsModel& md, const double* a, const double* b, double r, std::size_t m, const double* times, double tmax,
                         double tau_r, double* cif, double* surv, double* rmst) {
  const int K = md.K;
  const double* gx = par_detail::gl20_nodes(); const double* gw = par_detail::gl20_weights();
  std::vector<double> acc(K, 0.0);
  double area = 0.0;                           // int_0^t S, the restricted mean up to t
  double pa = 0.0, V = 0.0;                    // start of the current piece and P1 there
  auto P1at = [&](double u) {                  // P1(u) from P1(pa)
    const double Hu = total_cumhaz(md, b, u), Ha = pa > 0.0 ? total_cumhaz(md, b, pa) : 0.0;
    double s = V * std::exp(-(Hu - Ha));
    const double c = 0.5 * (pa + u), h = 0.5 * (u - pa);
    for (int i = 0; i < 10; ++i)
      for (int sg = -1; sg <= 1; sg += 2) {
        const double v = c + sg * h * gx[i];
        if (v > 0.0) s += h * gw[i] * r * std::exp(-r * v - total_cumhaz(md, a, v) - (Hu - total_cumhaz(md, b, v)));
      }
    return s;
  };
  auto piece = [&](double lo, double hi) {
    pa = lo;
    const double c = 0.5 * (lo + hi), h = 0.5 * (hi - lo);
    for (int i = 0; i < 10; ++i)
      for (int sg = -1; sg <= 1; sg += 2) {
        const double u = c + sg * h * gx[i];
        if (!(u > 0.0)) continue;
        const double P0 = std::exp(-r * u - total_cumhaz(md, a, u)), P1 = r > 0.0 ? P1at(u) : 0.0;
        for (int k = 0; k < K; ++k) {
          double f = 0.0;
          if (P0 > 0.0) f += std::exp(par_hazard(md.sp[k], md.th[k], a + md.xoff[k], u).logh) * P0;
          if (P1 > 0.0) f += std::exp(par_hazard(md.sp[k], md.th[k], b + md.xoff[k], u).logh) * P1;
          acc[k] += h * gw[i] * f;
        }
        area += h * gw[i] * (P0 + P1);
      }
    V = r > 0.0 ? P1at(hi) : 0.0;
  };
  int budget = 4000;
  auto checked = [&](auto&& self, double lo, double hi, int depth) -> void {
    const std::vector<double> acc0(acc);
    const double area0 = area, V0 = V;
    const double Slo = lo > 0.0 ? std::exp(-r * lo - total_cumhaz(md, a, lo)) + V0 : 1.0;
    piece(lo, hi);
    double got = 0.0;
    for (int k = 0; k < K; ++k) got += acc[k] - acc0[k];
    const double want = Slo - (std::exp(-r * hi - total_cumhaz(md, a, hi)) + V);
    if (!(std::fabs(got - want) > 1e-11) || depth >= 40 || budget <= 0) return;
    --budget;
    acc = acc0; area = area0; V = V0;
    const double mid = 0.5 * (lo + hi);
    self(self, lo, mid, depth + 1);
    self(self, mid, hi, depth + 1);
  };
  // First piece [0, hi], hazards possibly unbounded at zero: geometric pieces down to g where H_a(g) and r g are below 1e-7; on [0, g]
  // the probability 1 - S(g) is shared among the causes in proportion to their cumulative hazards of the assigned arm (switching before
  // g has probability below 1e-7, so the error is of the order 1e-14; the rule of par_cif).
  auto from_zero = [&](double hi) {
    double g = hi;
    int n = 0;
    while (n < 400 && g > 1e-290 && (n == 0 || total_cumhaz(md, a, g) >= 1e-7 || r * g >= 1e-7)) { g *= 0.25; ++n; }
    const double H = total_cumhaz(md, a, g);
    pa = 0.0;
    V = r > 0.0 ? P1at(g) : 0.0;
    if (H > 0.0 && std::isfinite(H)) {
      const double total = 1.0 - (std::exp(-r * g - H) + V);
      for (int k = 0; k < K; ++k) acc[k] += total * (par_hazard(md.sp[k], md.th[k], a + md.xoff[k], g).H / H);
    }
    area += g;
    for (int s = 0; s < n; ++s) { checked(checked, g, std::min(g * 4.0, hi), 0); g *= 4.0; }
  };
  const double plen = (tmax > 0.0 ? tmax : 1.0) / 100.0;
  double prev = 0.0;
  // the evaluation times and tau_r in increasing order; j = m marks tau_r
  for (std::size_t q0 = 0, j = 0, done = 0; q0 < m + 1; ++q0) {
    const bool is_tau = !done && (j == m || tau_r < times[j]);
    const double t = is_tau ? tau_r : times[j];
    if (t > prev) {
      const int np = std::max(1, static_cast<int>(std::ceil((t - prev) / plen)));
      const double len = (t - prev) / np;
      for (int q = 0; q < np; ++q) {
        const double lo = prev + q * len, hi = q == np - 1 ? t : lo + len;
        if (lo == 0.0) from_zero(hi); else checked(checked, lo, hi, 0);
      }
      prev = t;
    }
    if (is_tau) { *rmst = area; done = 1; continue; }
    for (int k = 0; k < K; ++k) cif[j * K + k] = acc[k];
    surv[j] = t > 0.0 ? std::exp(-r * t - total_cumhaz(md, a, t)) + V : 1.0;
    ++j;
  }
}

// Calendar times of the analyses. Looks at numbers of events (nev > 0, increasing): the calendar time entry + time of the d-th counted
// event, or the end of the study when fewer occur by then (reached = 0). Looks at calendar times (ncal > 0): as given. events: counted
// events by each look; enrolled: subjects who entered before it.
inline void trial_looks(std::size_t n, const double* entry, const double* time, const int* counted, std::size_t nev, const double* target,
                        std::size_t ncal, const double* calendar, double end, double* when, int* events, int* enrolled, int* reached) {
  std::vector<double> at;
  for (std::size_t i = 0; i < n; ++i) if (counted[i]) at.push_back(entry[i] + time[i]);
  std::sort(at.begin(), at.end());
  const std::size_t nl = nev > 0 ? nev : ncal;
  for (std::size_t l = 0; l < nl; ++l) {
    double c = 0.0;
    int ok = 1;
    if (nev > 0) {
      const std::size_t d = static_cast<std::size_t>(target[l]);
      if (d >= 1 && d <= at.size() && at[d - 1] <= end) c = at[d - 1]; else { c = end; ok = 0; }
    } else c = calendar[l];
    when[l] = c;
    reached[l] = ok;
    events[l] = static_cast<int>(std::upper_bound(at.begin(), at.end(), c) - at.begin());
    int e = 0;
    for (std::size_t i = 0; i < n; ++i) e += entry[i] < c;
    enrolled[l] = e;
  }
}

// the data as they stand at calendar time c: time_out = NaN for subjects not yet entered
inline void trial_cut(std::size_t n, const double* entry, const double* time, const int* status, double c, double* time_out, int* status_out) {
  for (std::size_t i = 0; i < n; ++i) {
    if (!(entry[i] < c)) { time_out[i] = std::numeric_limits<double>::quiet_NaN(); status_out[i] = 0; continue; }
    if (entry[i] + time[i] <= c) { time_out[i] = time[i]; status_out[i] = status[i]; }
    else { time_out[i] = c - entry[i]; status_out[i] = 0; }
  }
}

}  // namespace sim
}  // namespace survcore
