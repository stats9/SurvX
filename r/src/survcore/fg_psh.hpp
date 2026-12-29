// survcore: score and information of the extended Fine-Gray model of the test of proportional subdistribution hazards, computed on
// the weighted counting-process rows of a Fine-Gray fit with any modifier (ADR-025).
//
// Sources:
//   * Zhou, Fine & Laird (2013), Stat Med 32:3804-3811, sec. 2: model with beta(t) = beta + g(t) theta; at (beta-hat, theta = 0) the
//     score of theta is U_theta = sum_j g(t_j) sum over the events at t_j of w (x - xbar_j) and the information blocks are
//     I_k = sum_j d_j g(t_j)^k V_j, k = 0, 1, 2 (V_j the weighted covariance of x in the risk set at t_j; Breslow ties).
//   * Fine & Gray (1999), JASA 94:496-509, sec. 2-3: the weighted risk sets of the subdistribution hazard; their counting-process
//     form with row weights is that of Geskus (2011), Biometrics 67:39-49, sec. 2 (the rows of fg_expand_ext and of the censoring
//     and entry models, equal to the scan by the A = B check of ADR-012).
//   * EXTENSION (ADR-025, project rule 10(c)): case weights, model strata (risk sets per stratum, one g for all strata, as
//     survival::cox.zph), offset, censoring groups and models, delayed entry; the rows carry them, the formulas are unchanged.
// Cost: O(R log R + R p^2) for R rows.
#pragma once
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
#include "expand.hpp"

namespace survcore {

struct PshSums {
  std::vector<double> et;                  // pooled distinct event times of the cause, increasing
  std::vector<std::vector<double>> st;     // event times per stratum
  std::vector<double> U;                   // 2p: score of beta (about 0 at beta-hat), then of theta
  std::vector<double> info;                // 2p x 2p row-major
  std::vector<int> ev_id;                  // event rows in time order: subject, time, slot in et, x - xbar
  std::vector<double> ev_time, ev_res;
  std::vector<std::size_t> ev_slot;
};

// Risk-set sums of every stratum by a sweep over the event times in decreasing order (rows enter when stop >= t, leave when
// start >= t). rows: (id, start, stop, status 1 = event of the cause, w); X n x p of the n subjects; off (may be null) offset of the
// subjects; strata (may be null) 0-based of the subjects; beta p. gpool: g at the pooled event times (filled by the caller after a
// first call with gpool empty, which only sets et and st).
inline void psh_sums(const FGRows& r, std::size_t n, std::size_t p, const double* X, const double* off, const int* strata, const double* beta,
                     const std::vector<double>& gpool, PshSums& out) {
  const std::size_t R = r.id.size(), q = 2 * p;
  std::vector<std::size_t> rs(R, 0);
  std::size_t ns = 1;
  for (std::size_t k = 0; k < R; ++k) {
    if (strata) { rs[k] = static_cast<std::size_t>(strata[r.id[k]]); ns = std::max(ns, rs[k] + 1); }
  }
  std::vector<std::vector<std::size_t>> by(ns);
  for (std::size_t k = 0; k < R; ++k) if (r.w[k] > 0.0) by[rs[k]].push_back(k);
  out.st.assign(ns, {});
  out.et.clear();
  for (std::size_t s = 0; s < ns; ++s) {
    for (std::size_t k : by[s]) if (r.status[k] == 1) out.st[s].push_back(r.stop[k]);
    std::sort(out.st[s].begin(), out.st[s].end());
    out.st[s].erase(std::unique(out.st[s].begin(), out.st[s].end()), out.st[s].end());
    out.et.insert(out.et.end(), out.st[s].begin(), out.st[s].end());
  }
  std::sort(out.et.begin(), out.et.end());
  out.et.erase(std::unique(out.et.begin(), out.et.end()), out.et.end());
  if (gpool.size() != out.et.size()) return;
  // risk factors exp(eta - c) per subject
  std::vector<double> eta(n, 0.0), e(n, 0.0);
  double c = -INFINITY;
  for (std::size_t i = 0; i < n; ++i) {
    double v = off ? off[i] : 0.0;
    for (std::size_t a = 0; a < p; ++a) v += X[i * p + a] * beta[a];
    eta[i] = v;
  }
  for (std::size_t k = 0; k < R; ++k) if (r.w[k] > 0.0) c = std::fmax(c, eta[r.id[k]]);
  for (std::size_t i = 0; i < n; ++i) e[i] = std::exp(eta[i] - c);
  out.U.assign(q, 0.0);
  out.info.assign(q * q, 0.0);
  std::vector<double> I0(p * p, 0.0), I1(p * p, 0.0), I2(p * p, 0.0);
  struct Ev { double t; std::size_t row; std::vector<double> res; };
  std::vector<Ev> evs;
  std::vector<double> S1(p), S2(p * p), xb(p), ctr(p);
  for (std::size_t s = 0; s < ns; ++s) {
    const std::vector<std::size_t>& b = by[s];
    const std::vector<double>& ts = out.st[s];
    if (ts.empty()) continue;
    // centre x within the stratum (sums of squares by addition and subtraction stay accurate)
    std::fill(ctr.begin(), ctr.end(), 0.0);
    double sw = 0.0;
    for (std::size_t k : b) { sw += r.w[k]; for (std::size_t a = 0; a < p; ++a) ctr[a] += r.w[k] * X[r.id[k] * p + a]; }
    for (std::size_t a = 0; a < p; ++a) ctr[a] /= sw;
    std::vector<std::size_t> bstop = b, bstart = b;
    std::sort(bstop.begin(), bstop.end(), [&](std::size_t u, std::size_t v) { return r.stop[u] > r.stop[v]; });
    std::sort(bstart.begin(), bstart.end(), [&](std::size_t u, std::size_t v) { return r.start[u] > r.start[v]; });
    double S0 = 0.0;
    std::fill(S1.begin(), S1.end(), 0.0);
    std::fill(S2.begin(), S2.end(), 0.0);
    std::size_t ia = 0, ir = 0;
    auto upd = [&](std::size_t k, double sg) {
      const double v = sg * r.w[k] * e[r.id[k]];
      const double* x = X + r.id[k] * p;
      S0 += v;
      for (std::size_t a = 0; a < p; ++a) {
        const double xa = x[a] - ctr[a];
        S1[a] += v * xa;
        for (std::size_t bb = 0; bb <= a; ++bb) S2[a * p + bb] += v * xa * (x[bb] - ctr[bb]);
      }
    };
    // event rows of the stratum by stop time
    std::vector<std::size_t> evr;
    for (std::size_t k : b) if (r.status[k] == 1) evr.push_back(k);
    std::sort(evr.begin(), evr.end(), [&](std::size_t u, std::size_t v) { return r.stop[u] > r.stop[v]; });
    std::size_t ie = 0;
    double peak = 0.0;
    for (std::size_t j = ts.size(); j-- > 0;) {
      const double t = ts[j];
      while (ia < bstop.size() && r.stop[bstop[ia]] >= t) upd(bstop[ia++], 1.0);
      peak = std::fmax(peak, S0);
      while (ir < bstart.size() && r.start[bstart[ir]] >= t) upd(bstart[ir++], -1.0);
      if (S0 < 1e-3 * peak) {                              // much of the sum has left: formed anew, without its rounding error (as phtest.hpp)
        S0 = 0.0;
        std::fill(S1.begin(), S1.end(), 0.0);
        std::fill(S2.begin(), S2.end(), 0.0);
        for (std::size_t q = 0; q < ia; ++q) if (r.start[bstop[q]] < t) upd(bstop[q], 1.0);
        peak = S0;
      }
      for (std::size_t a = 0; a < p; ++a) xb[a] = S1[a] / S0;
      const std::size_t slot = static_cast<std::size_t>(std::lower_bound(out.et.begin(), out.et.end(), t) - out.et.begin());
      const double g = gpool[slot];
      double d = 0.0;
      for (; ie < evr.size() && r.stop[evr[ie]] == t; ++ie) {
        const std::size_t k = evr[ie];
        const double* x = X + r.id[k] * p;
        Ev ev{t, k, std::vector<double>(p)};
        for (std::size_t a = 0; a < p; ++a) {
          ev.res[a] = (x[a] - ctr[a]) - xb[a];
          out.U[a] += r.w[k] * ev.res[a];
          out.U[p + a] += r.w[k] * g * ev.res[a];
        }
        d += r.w[k];
        evs.push_back(std::move(ev));
      }
      for (std::size_t a = 0; a < p; ++a)
        for (std::size_t bb = 0; bb <= a; ++bb) {
          const double V = S2[a * p + bb] / S0 - xb[a] * xb[bb];
          I0[a * p + bb] += d * V;
          I1[a * p + bb] += d * g * V;
          I2[a * p + bb] += d * g * g * V;
        }
    }
  }
  for (std::size_t a = 0; a < p; ++a)
    for (std::size_t bb = 0; bb <= a; ++bb) {
      const double v0 = I0[a * p + bb], v1 = I1[a * p + bb], v2 = I2[a * p + bb];
      out.info[a * q + bb] = out.info[bb * q + a] = v0;
      out.info[(p + a) * q + p + bb] = out.info[(p + bb) * q + p + a] = v2;
      out.info[(p + a) * q + bb] = out.info[bb * q + p + a] = v1;
      out.info[a * q + p + bb] = out.info[(p + bb) * q + a] = v1;
    }
  std::stable_sort(evs.begin(), evs.end(), [&](const Ev& u, const Ev& v) { return u.t != v.t ? u.t < v.t : r.id[u.row] < r.id[v.row]; });
  out.ev_id.clear(); out.ev_time.clear(); out.ev_res.clear(); out.ev_slot.clear();
  for (const Ev& ev : evs) {
    out.ev_id.push_back(r.id[ev.row]);
    out.ev_time.push_back(ev.t);
    out.ev_slot.push_back(static_cast<std::size_t>(std::lower_bound(out.et.begin(), out.et.end(), ev.t) - out.et.begin()));
    out.ev_res.insert(out.ev_res.end(), ev.res.begin(), ev.res.end());
  }
}

// 1 - S(t_j-) at the pooled event times, S the product-limit estimate of the weighted Fine-Gray risk set at beta = 0 over all
// strata (the weighted Kaplan-Meier estimate of the rows; Geskus 2011, sec. 2): the "km" transform of ADR-025, item 4.
inline std::vector<double> psh_km(const FGRows& r, const std::vector<double>& et) {
  const std::size_t R = r.id.size(), m = et.size();
  std::vector<double> d(m, 0.0), Y(m, 0.0), ad(m + 1, 0.0), rm(m + 1, 0.0);
  for (std::size_t k = 0; k < R; ++k) {
    if (!(r.w[k] > 0.0)) continue;
    // the row is at risk at the event times t with start < t <= stop
    const std::size_t lo = count_le(et, r.start[k]), hi = count_le(et, r.stop[k]);
    ad[lo] += r.w[k];
    rm[hi] += r.w[k];
    if (r.status[k] == 1) d[hi - 1] += r.w[k];
  }
  double run = 0.0;
  for (std::size_t j = 0; j < m; ++j) { run += ad[j]; run -= rm[j]; Y[j] = run; }
  std::vector<double> out(m);
  double s = 1.0;
  for (std::size_t j = 0; j < m; ++j) { out[j] = 1.0 - s; s *= 1.0 - d[j] / Y[j]; }
  return out;
}

}  // namespace survcore
