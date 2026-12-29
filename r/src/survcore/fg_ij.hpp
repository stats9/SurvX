// survcore: analytic variance of the Fine-Gray model with delayed entry, including the estimation of the weights (ADR-012,
// plan R6). Exact infinitesimal jackknife of the case weights (accepted on 2026-11-30 as the "analytic" variance).
//
// Sources:
//   * Zhang, Zhang & Fine (2011), Stat Med 30:1933-1951, Appendix B: the iid decomposition phi + chi + psi of the estimator
//     with the weights b(t)/b(X) S(X-)/S(t-) ("zhang"); here in exact finite-sample form, D_k = A^{-1} dU/dv_k where
//     v_k is a multiplier of the case weight of subject k and the derivative includes the estimated weights;
//   * Bellach, Kosorok, Gilbert & Fine (2020), Biometrika 107:949-964, Suppl. S1-S2 (same device for the general
//     transformation model; equal to the Geskus weights without ties, Suppl. B.3);
//   * Geskus (2011), Biometrics 67:39-49, weights G(t-)H(t)/{G(X-)H(X)} ("geskus").
//   * Prototype and checks: validation/fg_variance/fgproto.py (numerical jackknife, 6.5e-11).
// Extensions of the sources (project rule 10c, accepted in ADR-012): the "geskus" weights; case weights omega_k (the
// influence of subject k is omega_k times the derivative per unit weight); model strata (risk sets and event times per
// stratum); censoring groups (G, H, S and b estimated inside each group); offset; cluster sums of the rows.
// Cost: O(n m (p + log) ) time (m = event times of the cause over all strata) and O(n p + m p) memory per call.
//
// Baseline cumulative subdistribution hazard (argument bh): the same derivative of every Breslow increment dLambda0(t) =
// d(t) / S0(t), at fixed coefficients; the influence through the coefficients is -dLambda0(t) E(t)' D and is added by the
// caller (Zhang, Zhang & Fine 2011, Appendix C; Fine & Gray 1999, Sec. 5).
#pragma once
#include "parallel.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>
#include "expand.hpp"
#include "intervals.hpp"

namespace survcore {

namespace fgij {

// the weight machinery of one censoring group (members of positive weight)
struct GroupW {
  std::vector<std::size_t> mem;
  std::vector<double> J, f, cum, a1, a2, a3, a4;   // jumps; f(s); cumulative log f; geskus: Yc, dc, R, e; zhang: Y, dA
  std::vector<char> good;
  std::vector<int> badc;                            // badc[k] = number of bad jumps among the first k
  std::vector<double> cgp, ckp;                     // geskus: prod_{idx<k} gfac, prod_{idx>=k} kfac
  std::vector<double> keyE, keyT, wv;
  WCum Wse, Wst;
  double last = 0.0;                                // last observation of the group
  GroupW() : Wse({}, {}), Wst({}, {}) {}
  double b(double t) const { return Wse.lt(t) - Wst.lt(t); }
};

}  // namespace fgij

// The pieces of the influence of the baseline hazard: the m event times of the cause (ordered by stratum, then time), dl the
// increments at x = 0 and offset 0, E (m x p) the weighted covariate means of the risk sets, dH (n x m) the derivative of
// every increment in the case weight of every subject, multiplied by the weight, at fixed coefficients.
struct BaselineParts {
  std::vector<int> stratum;
  std::vector<double> time, dl, E, dH;
  // Columns of dH. Without report times every slot is a column; with them a column is the sum over the slots after the previous report
  // time up to its own (per stratum), and the slots after the last report time have none (col = -1).
  std::vector<double> report;
  std::vector<int> col;                    // slot -> column
  std::vector<std::size_t> last;           // column -> its last slot
  std::size_t R = 0;                       // number of columns: dH is n x R
  void plan(const std::vector<std::vector<double>>& evt) {
    stratum.clear(); time.clear(); col.clear(); last.clear();
    for (std::size_t s = 0; s < evt.size(); ++s) {
      const std::size_t off = time.size(), m = evt[s].size();
      std::vector<char> end(m, report.empty() ? 1 : 0);
      for (double t : report) {
        const std::size_t k = static_cast<std::size_t>(std::upper_bound(evt[s].begin(), evt[s].end(), t) - evt[s].begin());
        if (k > 0) end[k - 1] = 1;
      }
      for (std::size_t j = 0; j < m; ++j) { stratum.push_back(static_cast<int>(s)); time.push_back(evt[s][j]); col.push_back(-1); }
      std::size_t from = 0;
      for (std::size_t j = 0; j < m; ++j) {
        if (!end[j]) continue;
        for (std::size_t q = from; q <= j; ++q) col[off + q] = static_cast<int>(last.size());
        last.push_back(off + j);
        from = j + 1;
      }
    }
    R = last.size();
  }
};

// D: n x p row-major; row k = omega_k * Vinv * (score residual_k + weight term_k) (zero for rows of weight 0). The variance is
// the sum over clusters of (sum of the rows)(sum of the rows)^T. kind 0 "zhang", 1 "geskus". beta, Vinv in the units of X.
// With gt, gv (increasing event times of the cause, pooled over the strata, and one value g(t) for each), D has q = 2p columns:
// those of the extended model with the covariates (x, g(t) x) at theta = 0 of the test of proportional subdistribution hazards
// (Zhou, Fine & Laird 2013, sec. 2); Vinv is then q x q (the identity gives the derivatives of the score). EXTENSION (ADR-025,
// project rule 10(c)): the time-varying covariate g(t) x enters every integral over event times, the derivation is unchanged.
inline void fg_ij_influence(std::size_t n, std::size_t p, const double* entry, const double* time, const int* status, int cause,
                            const double* X, const double* vin, const double* offset, const int* strata, const int* grp,
                            std::size_t ng, int kind, const std::vector<double>& beta, const double* Vinv, std::vector<double>& D,
                            const std::vector<double>* gt = nullptr, const std::vector<double>* gv = nullptr,
                            BaselineParts* bh = nullptr, int nthreads = 1, double max_range = 1000.0) {
  using fgij::GroupW;
  const double NaN = std::nan("");
  std::vector<double> v(n, 1.0), ent(n, 0.0), r(n, 0.0);
  std::vector<std::size_t> str(n, 0), gr(n, 0), act;
  std::size_t ns = 1;
  for (std::size_t i = 0; i < n; ++i) {
    if (vin) v[i] = vin[i];
    if (entry) ent[i] = entry[i];
    if (strata) { str[i] = static_cast<std::size_t>(strata[i]); ns = std::max(ns, str[i] + 1); }
    if (grp) gr[i] = static_cast<std::size_t>(grp[i]);
    if (v[i] > 0.0) act.push_back(i);
  }
  const std::size_t NG = grp ? ng : 1;
  double cmax = -INFINITY;
  for (std::size_t i : act) {
    double eta = offset ? offset[i] : 0.0;
    for (std::size_t j = 0; j < p; ++j) eta += X[i * p + j] * beta[j];
    r[i] = eta;
    cmax = std::fmax(cmax, eta);
  }
  for (std::size_t i : act) r[i] = std::exp(r[i] - cmax);
  double tmax = 0.0;
  for (std::size_t i : act) if (status[i] == cause) tmax = std::max(tmax, time[i]);
  // event times and counts per stratum, slots
  std::vector<std::vector<std::size_t>> sk(ns);
  for (std::size_t i : act) sk[str[i]].push_back(i);
  std::vector<std::vector<double>> evt(ns), dcnt(ns);
  std::vector<std::size_t> soff(ns + 1, 0);
  for (std::size_t s = 0; s < ns; ++s) {
    std::vector<std::pair<double, double>> e;
    for (std::size_t i : sk[s]) if (status[i] == cause) e.push_back({time[i], v[i]});
    std::sort(e.begin(), e.end());
    for (std::size_t q = 0; q < e.size();) {
      std::size_t j = q;
      double d = 0.0;
      for (; j < e.size() && e[j].first == e[q].first; ++j) d += e[j].second;
      evt[s].push_back(e[q].first);
      dcnt[s].push_back(d);
      q = j;
    }
    soff[s + 1] = soff[s] + evt[s].size();
  }
  const std::size_t M = soff[ns];
  // groups
  std::vector<GroupW> gw(NG);
  std::vector<double> den(n, 1.0), bx(n, 1.0);
  std::vector<std::size_t> ixs(n, 0);
  for (std::size_t g = 0; g < NG; ++g) gw[g].mem.clear();
  for (std::size_t i : act) gw[gr[i]].mem.push_back(i);
  for (std::size_t g = 0; g < NG; ++g) {
    GroupW& G = gw[g];
    if (G.mem.empty()) continue;
    std::vector<double> ke, kt, wv, kc, wc, kl, wl, kv, wvv;
    for (std::size_t i : G.mem) wv.push_back(v[i]);
    wv = grid_weights(wv);                                   // as fg_expand_ext: exact sums and differences
    for (std::size_t c = 0; c < G.mem.size(); ++c) {
      const std::size_t i = G.mem[c];
      ke.push_back(ent[i]); kt.push_back(time[i]);
      if (status[i] == 0) { kc.push_back(time[i]); wc.push_back(wv[c]); }
      if (ent[i] > 0) { kl.push_back(ent[i]); wl.push_back(wv[c]); }
      if (status[i] != 0) { kv.push_back(time[i]); wvv.push_back(wv[c]); }
    }
    G.Wse = WCum(ke, wv);
    G.Wst = WCum(kt, wv);
    G.last = G.Wst.key.back();
    const WCum Wct(kc, wc), Wlt(kl, wl), Wev(kv, wvv);
    if (kind == 1) {
      std::vector<double> ct = kc, lt = kl;
      std::sort(ct.begin(), ct.end()); ct.erase(std::unique(ct.begin(), ct.end()), ct.end());
      std::sort(lt.begin(), lt.end()); lt.erase(std::unique(lt.begin(), lt.end()), lt.end());
      G.J = ct;
      G.J.insert(G.J.end(), lt.begin(), lt.end());
      std::sort(G.J.begin(), G.J.end()); G.J.erase(std::unique(G.J.begin(), G.J.end()), G.J.end());
      const std::size_t nj = G.J.size();
      G.a1.assign(nj, 0.0); G.a2 = G.a3 = G.a4 = G.a1;
      std::vector<double> gfac(nj, 1.0), kfac(nj, 1.0);
      for (std::size_t k = 0; k < nj; ++k) {
        const double s = G.J[k];
        G.a1[k] = G.Wse.lt(s) - G.Wst.lt(s);                 // Yc: entry < s <= time
        G.a2[k] = Wct.le(s) - Wct.lt(s);                      // dc
        G.a3[k] = G.Wse.le(s) - G.Wst.le(s);                 // R: entry <= s < time
        G.a4[k] = Wlt.le(s) - Wlt.lt(s);                      // e (entries > 0)
        if (G.a2[k] > 0) gfac[k] = 1.0 - G.a2[k] / G.a1[k];
        if (G.a4[k] > 0) kfac[k] = 1.0 - G.a4[k] / G.a3[k];
      }
      G.f.assign(nj, 1.0); G.good.assign(nj, 1);
      for (std::size_t k = 0; k < nj; ++k) {
        G.f[k] = gfac[k] / kfac[k];
        G.good[k] = std::isfinite(G.f[k]) && G.f[k] > 0;
      }
      G.cgp.assign(nj + 1, 1.0); G.ckp.assign(nj + 1, 1.0);
      for (std::size_t k = 0; k < nj; ++k) G.cgp[k + 1] = G.cgp[k] * gfac[k];
      for (std::size_t k = nj; k-- > 0;) G.ckp[k] = G.ckp[k + 1] * kfac[k];
    } else {
      G.J = kv;
      std::sort(G.J.begin(), G.J.end()); G.J.erase(std::unique(G.J.begin(), G.J.end()), G.J.end());
      const std::size_t nj = G.J.size();
      G.a1.assign(nj, 0.0); G.a2 = G.a1;
      G.f.assign(nj, 1.0); G.good.assign(nj, 1);
      for (std::size_t k = 0; k < nj; ++k) {
        const double s = G.J[k];
        G.a1[k] = G.Wse.lt(s) - G.Wst.lt(s);                 // Y
        G.a2[k] = Wev.le(s) - Wev.lt(s);                      // dA
        const double q = 1.0 - G.a2[k] / G.a1[k];
        G.f[k] = q > 0 ? 1.0 / q : INFINITY;
        G.good[k] = q > 0 && std::isfinite(G.f[k]);
      }
    }
    const std::size_t nj = G.J.size();
    G.cum.assign(nj + 1, 0.0); G.badc.assign(nj + 1, 0);
    for (std::size_t k = 0; k < nj; ++k) {
      G.cum[k + 1] = G.cum[k] + (G.good[k] ? std::log(G.f[k]) : 0.0);
      G.badc[k + 1] = G.badc[k] + (G.good[k] ? 0 : 1);
    }
    for (std::size_t i : G.mem) {
      ixs[i] = count_lt(G.J, time[i]);
      bx[i] = G.b(time[i]);
      if (kind == 1) den[i] = G.cgp[ixs[i]] * G.ckp[ixs[i]];
    }
  }
  auto is_comp = [&](std::size_t i) { return status[i] != 0 && status[i] != cause && time[i] < tmax; };
  // weight of the extended row of subject i (competing event) at the event time t > time_i; it = count_lt(G.J, t)
  auto wext_at = [&](std::size_t i, double t, std::size_t it) -> double {
    const GroupW& G = gw[gr[i]];
    if (kind == 1 && (!(den[i] > 0) || t > G.last)) return 0.0;
    const std::size_t ix = ixs[i];
    if (G.badc[it] - G.badc[ix] > 0) return 0.0;
    double lw = G.cum[it] - G.cum[ix];
    if (kind != 1) {
      const double bt = G.b(t);
      if (!(bt > 0) || !(bx[i] > 0)) return 0.0;
      lw += std::log(bt) - std::log(bx[i]);
    }
    const double w = std::exp(lw);
    return std::isfinite(w) ? w : 0.0;
  };
  // positions among the jump times of the groups, found once: of every event time (slot) and of entry and time of every
  // subject
  std::vector<std::size_t> jslot(NG * M, 0), lo_le_(n, 0), hi_le_(n, 0), lo_lt_(n, 0), hi_lt_(n, 0);
  for (std::size_t g = 0; g < NG; ++g) {
    for (std::size_t s = 0; s < ns; ++s)
      for (std::size_t ti = 0; ti < evt[s].size(); ++ti) jslot[g * M + soff[s] + ti] = count_lt(gw[g].J, evt[s][ti]);
    for (std::size_t k : gw[g].mem) {
      lo_le_[k] = count_le(gw[g].J, ent[k]);
      hi_le_[k] = count_le(gw[g].J, time[k]);
      lo_lt_[k] = count_lt(gw[g].J, ent[k]);
      hi_lt_[k] = count_lt(gw[g].J, time[k]);
    }
  }
  auto wext = [&](std::size_t i, std::size_t slot, double t) { return wext_at(i, t, jslot[gr[i] * M + slot]); };
  auto first_after = [&](std::size_t s, double a) {   // first event index with time > a
    return static_cast<std::size_t>(std::upper_bound(evt[s].begin(), evt[s].end(), a) - evt[s].begin());
  };
  // the extended design of the test of proportional subdistribution hazards (ADR-025): with g, the columns p..2p-1 are g(t) x at the
  // event time of the slot; q = p without g
  const std::size_t q = gv ? 2 * p : p;
  std::vector<double> gslot(M, 1.0);
  if (gv)
    for (std::size_t s = 0; s < ns; ++s)
      for (std::size_t ti = 0; ti < evt[s].size(); ++ti) {
        const std::size_t k = static_cast<std::size_t>(std::lower_bound(gt->begin(), gt->end(), evt[s][ti]) - gt->begin());
        gslot[soff[s] + ti] = (k < gt->size() && (*gt)[k] == evt[s][ti]) ? (*gv)[k] : NaN;
      }
  auto xv = [&](std::size_t i, std::size_t a, std::size_t slot) {
    return a < p ? X[i * p + a] : X[i * p + a - p] * gslot[slot];
  };
  // The weight of a competing subject is the product of a term of the slot and a term of the subject, W_i(t) = A_g(t) B_i, inside a stretch of
  // the jumps of its group without a factor of zero (badc). The sums over the pairs (competing subject, later event time) are then prefix sums
  // over the subjects and suffix sums over the slots, O(n + m) instead of O(n m). Exception: if log A varies by more than max_range in a group the
  // product could leave the range of a double, and the pairs are visited one by one.
  bool fast = true;
  std::vector<double> Ag(NG * M, 0.0), Bi(n, 0.0);
  for (std::size_t g = 0; g < NG && fast; ++g) {
    const GroupW& G = gw[g];
    if (G.mem.empty()) continue;
    const auto mm = std::minmax_element(G.cum.begin(), G.cum.end());
    if (!(*mm.second - *mm.first <= max_range)) { fast = false; break; }
    const double ref = 0.5 * (*mm.first + *mm.second);
    for (std::size_t s = 0; s < ns; ++s)
      for (std::size_t ti = 0; ti < evt[s].size(); ++ti) {
        const double t = evt[s][ti];
        double w = 0.0;
        if (!(kind == 1 && t > G.last)) w = std::exp(G.cum[jslot[g * M + soff[s] + ti]] - ref);
        if (kind != 1) { const double bt = G.b(t); w = bt > 0 ? w * bt : 0.0; }
        Ag[g * M + soff[s] + ti] = w;
      }
    for (std::size_t i : G.mem)
      if (is_comp(i) && (kind == 1 ? den[i] > 0 : bx[i] > 0)) Bi[i] = std::exp(ref - G.cum[ixs[i]]) / (kind == 1 ? 1.0 : bx[i]);
  }
  auto stretch = [&](std::size_t g, std::size_t slot) { return gw[g].badc[jslot[g * M + slot]]; };
  std::vector<std::vector<std::vector<std::size_t>>> comp(fast ? ns : 0, std::vector<std::vector<std::size_t>>(NG));     // stratum, group: by time
  std::vector<std::size_t> lo_ev(n, 0), hi_ev(n, 0);                          // slots of the stratum with entry < t <= time: [lo_ev, hi_ev)
  for (std::size_t i : act) { lo_ev[i] = first_after(str[i], ent[i]); hi_ev[i] = first_after(str[i], time[i]); }
  if (fast)
    for (std::size_t s = 0; s < ns; ++s) {
      for (std::size_t i : sk[s]) if (Bi[i] > 0.0) comp[s][gr[i]].push_back(i);
      for (auto& c : comp[s]) std::stable_sort(c.begin(), c.end(), [&](std::size_t x, std::size_t y) { return time[x] < time[y]; });
    }
  // per group and slot: the sums of v r W and of v r W x over the competing subjects of the stratum of the slot with X_i < t
  std::vector<double> C0(fast ? NG * M : 0, 0.0), C1(fast ? NG * M * q : 0, 0.0);
  // pass 1: E(t) and dLambda0(t) of every slot
  std::vector<double> E(M * q, 0.0), dl(M, 0.0), S1(q);
  if (fast) {
    for (std::size_t s = 0; s < ns; ++s) {
      const std::size_t m = evt[s].size();
      std::vector<double> A0(m, 0.0), A1(m * p, 0.0);
      if (entry) {                                                            // entry < t <= time, summed directly (no differences)
        std::vector<Intervals::Item> items;
        for (std::size_t i : sk[s]) if (lo_ev[i] < hi_ev[i]) items.push_back({i, lo_ev[i], hi_ev[i] - 1});
        Intervals iv;
        iv.build(m, items);
        std::vector<double> A(m * (p + 1), 0.0);
        iv.spread(p + 1, [&](std::size_t i, double* row) {
          const double u = v[i] * r[i];
          row[0] += u;
          for (std::size_t a = 0; a < p; ++a) row[1 + a] += u * X[i * p + a];
        }, A);
        for (std::size_t ti = 0; ti < m; ++ti) {
          A0[ti] = A[ti * (p + 1)];
          for (std::size_t a = 0; a < p; ++a) A1[ti * p + a] = A[ti * (p + 1) + 1 + a];
        }
      } else {
        for (std::size_t i : sk[s]) {
          if (hi_ev[i] == 0) continue;
          const std::size_t ti = hi_ev[i] - 1;
          A0[ti] += v[i] * r[i];
          for (std::size_t a = 0; a < p; ++a) A1[ti * p + a] += v[i] * r[i] * X[i * p + a];
        }
        for (std::size_t ti = m; ti-- > 1;) {
          A0[ti - 1] += A0[ti];
          for (std::size_t a = 0; a < p; ++a) A1[(ti - 1) * p + a] += A1[ti * p + a];
        }
      }
      for (std::size_t g = 0; g < NG; ++g) {
        const std::vector<std::size_t>& cm = comp[s][g];
        if (cm.empty()) continue;
        double c0 = 0.0;
        std::vector<double> c1(p, 0.0);
        std::size_t at = 0;
        int where = -1;
        for (std::size_t ti = 0; ti < m; ++ti) {
          const std::size_t slot = soff[s] + ti;
          const int st = stretch(g, slot);
          if (st != where) { c0 = 0.0; std::fill(c1.begin(), c1.end(), 0.0); where = st; }
          for (; at < cm.size() && time[cm[at]] < evt[s][ti]; ++at) {
            const std::size_t i = cm[at];
            if (gw[g].badc[ixs[i]] != st) continue;
            const double u = v[i] * r[i] * Bi[i];
            c0 += u;
            for (std::size_t a = 0; a < p; ++a) c1[a] += u * X[i * p + a];
          }
          const double w = Ag[g * M + slot];
          C0[g * M + slot] = w * c0;
          A0[ti] += w * c0;
          for (std::size_t a = 0; a < q; ++a) C1[(g * M + slot) * q + a] = w * c1[a % p] * (a < p ? 1.0 : gslot[slot]);
          for (std::size_t a = 0; a < p; ++a) A1[ti * p + a] += w * c1[a];
        }
      }
      for (std::size_t ti = 0; ti < m; ++ti) {
        const std::size_t slot = soff[s] + ti;
        for (std::size_t a = 0; a < q; ++a) E[slot * q + a] = A1[ti * p + a % p] / A0[ti] * (a < p ? 1.0 : gslot[slot]);
        dl[slot] = dcnt[s][ti] / A0[ti];
      }
    }
  } else
  for (std::size_t s = 0; s < ns; ++s)
    for (std::size_t ti = 0; ti < evt[s].size(); ++ti) {
      const double t = evt[s][ti];
      const std::size_t slot = soff[s] + ti;
      double S0 = 0.0;
      std::fill(S1.begin(), S1.end(), 0.0);
      for (std::size_t i : sk[s]) {
        double W = 0.0;
        if (ent[i] < t && t <= time[i]) W = 1.0;
        else if (is_comp(i) && time[i] < t) W = wext(i, slot, t);
        if (W == 0.0) continue;
        const double coef = v[i] * W * r[i];
        S0 += coef;
        for (std::size_t a = 0; a < q; ++a) S1[a] += coef * xv(i, a, slot);
      }
      for (std::size_t a = 0; a < q; ++a) E[slot * q + a] = S1[a] / S0;
      dl[slot] = dcnt[s][ti] / S0;
    }
  // pass 2: score residuals (per unit weight)
  std::vector<double> res(n * q, 0.0);
  // sum over the slots after X_i in its stretch of dl A_g h (x - E), h = 1 or g(t); times B_i the weighted part of the residual
  std::vector<double> tailc(fast ? n * q : 0, 0.0);
  if (fast) {
    const std::size_t nh = gv ? 2 : 1;
    auto hh = [&](std::size_t k, std::size_t slot) { return k == 0 ? 1.0 : gslot[slot]; };
    for (std::size_t s = 0; s < ns; ++s) {
      const std::size_t m = evt[s].size();
      std::vector<double> P0((m + 1) * nh, 0.0), P1((m + 1) * q, 0.0);
      for (std::size_t ti = 0; ti < m; ++ti) {
        const std::size_t slot = soff[s] + ti;
        for (std::size_t k = 0; k < nh; ++k) P0[(ti + 1) * nh + k] = P0[ti * nh + k] + dl[slot] * hh(k, slot);
        for (std::size_t a = 0; a < q; ++a) P1[(ti + 1) * q + a] = P1[ti * q + a] + dl[slot] * E[slot * q + a];
      }
      for (std::size_t i : sk[s]) {
        const std::size_t lo = lo_ev[i], hi = hi_ev[i];
        for (std::size_t a = 0; a < q; ++a)
          res[i * q + a] -= r[i] * (X[i * p + a % p] * (P0[hi * nh + a / p] - P0[lo * nh + a / p]) - (P1[hi * q + a] - P1[lo * q + a]));
        if (status[i] == cause && hi > 0 && evt[s][hi - 1] == time[i])
          for (std::size_t a = 0; a < q; ++a) res[i * q + a] += xv(i, a, soff[s] + hi - 1) - E[(soff[s] + hi - 1) * q + a];
      }
      for (std::size_t g = 0; g < NG; ++g) {
        if (comp[s][g].empty()) continue;
        std::vector<double> U0((m + 1) * nh, 0.0), U1((m + 1) * q, 0.0);
        for (std::size_t ti = m; ti-- > 0;) {
          const std::size_t slot = soff[s] + ti;
          const double w = dl[slot] * Ag[g * M + slot], keep = ti + 1 < m && stretch(g, slot) == stretch(g, slot + 1) ? 1.0 : 0.0;
          for (std::size_t k = 0; k < nh; ++k) U0[ti * nh + k] = keep * U0[(ti + 1) * nh + k] + w * hh(k, slot);
          for (std::size_t a = 0; a < q; ++a) U1[ti * q + a] = keep * U1[(ti + 1) * q + a] + w * E[slot * q + a];
        }
        for (std::size_t i : comp[s][g]) {
          const std::size_t f = hi_ev[i];
          if (f >= m || stretch(g, soff[s] + f) != gw[g].badc[ixs[i]]) continue;
          for (std::size_t a = 0; a < q; ++a) {
            tailc[i * q + a] = r[i] * Bi[i] * (X[i * p + a % p] * U0[f * nh + a / p] - U1[f * q + a]);
            res[i * q + a] -= tailc[i * q + a];
          }
        }
      }
    }
  } else
  for (std::size_t s = 0; s < ns; ++s)
    for (std::size_t ti = 0; ti < evt[s].size(); ++ti) {
      const double t = evt[s][ti];
      const std::size_t slot = soff[s] + ti;
      for (std::size_t i : sk[s]) {
        double W = 0.0;
        if (ent[i] < t && t <= time[i]) W = 1.0;
        else if (is_comp(i) && time[i] < t) W = wext(i, slot, t);
        const double dn = (status[i] == cause && time[i] == t) ? 1.0 : 0.0;
        const double m = dn - dl[slot] * W * r[i];
        if (m == 0.0) continue;
        for (std::size_t a = 0; a < q; ++a) res[i * q + a] += m * (xv(i, a, slot) - E[slot * q + a]);
      }
    }
  // term 3: derivative of the estimated weights, per group
  std::vector<double> t3(n * q, 0.0);
  std::vector<std::size_t> sorder;                    // slots ordered by time (for the "zhang" b terms)
  std::vector<double> slot_time(M);
  for (std::size_t s = 0; s < ns; ++s) for (std::size_t ti = 0; ti < evt[s].size(); ++ti) slot_time[soff[s] + ti] = evt[s][ti];
  sorder.resize(M);
  for (std::size_t k = 0; k < M; ++k) sorder[k] = k;
  std::stable_sort(sorder.begin(), sorder.end(), [&](std::size_t a, std::size_t b) { return slot_time[a] < slot_time[b]; });
  std::vector<double> sorted_time(M);
  for (std::size_t k = 0; k < M; ++k) sorted_time[k] = slot_time[sorder[k]];
  // The derivative of the estimated weights in every case weight is added to t3 (n x q). The contributions c (q values) of the rows of the
  // competing subjects are collected by collect(g, diff, ct, cj) for a group g: added to diff at the first jump after X_i and subtracted at the first
  // jump after the event time; for "zhang" also summed per slot (ct) and per subject (cj). collect returns false if there are none.
  auto term3 = [&](std::size_t q, const auto& collect, std::vector<double>& t3) {
  for (std::size_t g = 0; g < NG; ++g) {
    GroupW& G = gw[g];
    if (G.mem.empty()) continue;
    const std::size_t nj = G.J.size();
    std::vector<double> diff((nj + 1) * q, 0.0), ct, cj;
    if (kind != 1) { ct.assign(M * q, 0.0); cj.assign(n * q, 0.0); }
    if (!collect(g, diff, ct, cj)) continue;
    std::vector<double> Q(nj * q, 0.0);                       // Q(s) = sum of the rows spanning jump s
    {
      std::vector<double> run(q, 0.0);
      for (std::size_t k = 0; k < nj; ++k)
        for (std::size_t a = 0; a < q; ++a) { run[a] += diff[k * q + a]; Q[k * q + a] = run[a]; }
    }
    // prefix sums (over jump index) of the coefficient times Q for the two kinds of sums
    std::vector<double> P1((nj + 1) * q, 0.0), P2((nj + 1) * q, 0.0);
    for (std::size_t k = 0; k < nj; ++k) {
      double c1 = 0.0, c2 = 0.0;
      if (G.good[k]) {
        if (kind == 1) {
          if (G.a2[k] > 0) c1 = (G.a2[k] / G.a1[k]) / (G.a1[k] - G.a2[k]);
          if (G.a4[k] > 0) c2 = (G.a4[k] / G.a3[k]) / (G.a3[k] - G.a4[k]);
        } else {
          c1 = (G.a2[k] / G.a1[k]) / (G.a1[k] - G.a2[k]);
        }
      }
      for (std::size_t a = 0; a < q; ++a) {
        P1[(k + 1) * q + a] = P1[k * q + a] + c1 * Q[k * q + a];
        P2[(k + 1) * q + a] = P2[k * q + a] + c2 * Q[k * q + a];
      }
    }
    // zhang: prefix sums of ct / b(t) over slots ordered by time, and of cj / b(X) over members ordered by time
    std::vector<double> PS, PM, mtime;
    std::vector<std::size_t> morder;
    if (kind != 1) {
      PS.assign((M + 1) * q, 0.0);
      for (std::size_t k = 0; k < M; ++k) {
        const double bt = G.b(sorted_time[k]);
        for (std::size_t a = 0; a < q; ++a) PS[(k + 1) * q + a] = PS[k * q + a] + (bt > 0 ? ct[sorder[k] * q + a] / bt : 0.0);
      }
      morder = G.mem;
      std::stable_sort(morder.begin(), morder.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
      PM.assign((morder.size() + 1) * q, 0.0);
      mtime.resize(morder.size());
      for (std::size_t k = 0; k < morder.size(); ++k) {
        const std::size_t j = morder[k];
        mtime[k] = time[j];
        for (std::size_t a = 0; a < q; ++a) PM[(k + 1) * q + a] = PM[k * q + a] + (bx[j] > 0 ? cj[j * q + a] / bx[j] : 0.0);
      }
    }
    for (std::size_t k : G.mem) {
      double* out = t3.data() + k * q;
      std::vector<double> AQ(q, 0.0);
      const std::size_t lo_le = lo_le_[k], hi_le = hi_le_[k];                           // jumps in (entry, time]
      const std::size_t lo_lt = lo_lt_[k], hi_lt = hi_lt_[k];                           // jumps in [entry, time)
      if (kind == 1) {
        if (status[k] == 0) {                                  // -Q(time)/(Yc - dc) at the jump of the own censoring time
          const std::size_t jt = hi_lt;
          if (jt < nj && G.good[jt] && G.a2[jt] > 0)
            for (std::size_t a = 0; a < q; ++a) AQ[a] -= Q[jt * q + a] / (G.a1[jt] - G.a2[jt]);
        }
        for (std::size_t a = 0; a < q; ++a) AQ[a] += P1[hi_le * q + a] - P1[lo_le * q + a];
        if (ent[k] > 0) {                                      // + Q(entry)/(R - e) at the own entry jump
          const std::size_t je = lo_lt;
          if (je < nj && G.J[je] == ent[k] && G.good[je] && G.a4[je] > 0)
            for (std::size_t a = 0; a < q; ++a) AQ[a] += Q[je * q + a] / (G.a3[je] - G.a4[je]);
        }
        for (std::size_t a = 0; a < q; ++a) AQ[a] -= P2[hi_lt * q + a] - P2[lo_lt * q + a];
      } else {
        if (status[k] != 0) {
          const std::size_t jt = hi_lt;
          if (jt < nj && G.good[jt])
            for (std::size_t a = 0; a < q; ++a) AQ[a] += Q[jt * q + a] / (G.a1[jt] - G.a2[jt]);
        }
        for (std::size_t a = 0; a < q; ++a) AQ[a] -= P1[hi_le * q + a] - P1[lo_le * q + a];
      }
      for (std::size_t a = 0; a < q; ++a) out[a] += -AQ[a];
      if (kind != 1) {
        const std::size_t s0 = count_le(sorted_time, ent[k]), s1 = count_le(sorted_time, time[k]);     // slots with entry < t <= time
        for (std::size_t a = 0; a < q; ++a) out[a] -= PS[s1 * q + a] - PS[s0 * q + a];
        const std::size_t m0 = count_le(mtime, ent[k]), m1 = count_le(mtime, time[k]);                 // members with entry < X_j <= time
        for (std::size_t a = 0; a < q; ++a) out[a] += PM[m1 * q + a] - PM[m0 * q + a];
      }
    }
  }
  };
  // the pairs one by one: slots from <= slot < to; fill(i, slot, w, c) gives c, with colof only c[0] for the column colof(slot)
  auto by_pairs = [&](std::size_t q, std::size_t from, std::size_t to, const auto& fill, const std::function<std::size_t(std::size_t)>& colof, std::size_t g,
                      std::vector<double>& diff, std::vector<double>& ct, std::vector<double>& cj) {
    bool any = false;
    std::vector<double> c(q);
    for (std::size_t i : gw[g].mem) {
      if (!is_comp(i)) continue;
      const std::size_t s = str[i];
      std::size_t t0 = first_after(s, time[i]), t1 = evt[s].size();
      if (to <= soff[s] || from >= soff[s + 1]) continue;
      if (from > soff[s] + t0) t0 = from - soff[s];
      if (to < soff[s] + t1) t1 = to - soff[s];
      for (std::size_t ti = t0; ti < t1; ++ti) {
        const std::size_t slot = soff[s] + ti;
        const std::size_t it = jslot[g * M + slot], ix = ixs[i];
        const double w = wext_at(i, evt[s][ti], it);
        if (w == 0.0) continue;
        fill(i, slot, w, c);
        const std::size_t a0 = colof ? colof(slot) : 0, a1 = colof ? a0 + 1 : q;
        for (std::size_t aa = a0; aa < a1; ++aa) {
          const double ca = c[aa - a0];
          const std::size_t a = aa;
          diff[ix * q + a] += ca;
          diff[it * q + a] -= ca;
          if (kind != 1) { ct[slot * q + a] += ca; cj[i * q + a] += ca; }
        }
        any = true;
      }
    }
    return any;
  };
  if (fast) {
    term3(q, [&](std::size_t g, std::vector<double>& diff, std::vector<double>& ct, std::vector<double>& cj) {
      bool any = false;
      for (std::size_t s = 0; s < ns; ++s) {
        if (comp[s][g].empty()) continue;
        any = true;
        for (std::size_t i : comp[s][g])
          for (std::size_t a = 0; a < q; ++a) {
            const double c = v[i] * tailc[i * q + a];
            diff[ixs[i] * q + a] += c;
            if (kind != 1) cj[i * q + a] += c;
          }
        for (std::size_t slot = soff[s]; slot < soff[s + 1]; ++slot)
          for (std::size_t a = 0; a < q; ++a) {
            const double c = dl[slot] * (C1[(g * M + slot) * q + a] - C0[g * M + slot] * E[slot * q + a]);
            diff[jslot[g * M + slot] * q + a] -= c;
            if (kind != 1) ct[slot * q + a] += c;
          }
      }
      return any;
    }, t3);
  } else {
    term3(q, [&](std::size_t g, std::vector<double>& diff, std::vector<double>& ct, std::vector<double>& cj) {
      return by_pairs(q, 0, M, [&](std::size_t i, std::size_t slot, double w, std::vector<double>& c) {
        const double coef = dl[slot] * v[i] * r[i] * w;
        for (std::size_t a = 0; a < q; ++a) c[a] = coef * (xv(i, a, slot) - E[slot * q + a]);
      }, nullptr, g, diff, ct, cj);
    }, t3);
  }
  if (bh) {
    const double back = std::exp(-cmax);
    bh->plan(evt);
    bh->dl.assign(M, 0.0);
    for (std::size_t k = 0; k < M; ++k) bh->dl[k] = dl[k] * back;
    bh->E = E;
    const std::size_t R = bh->R;
    bh->dH.assign(n * R, 0.0);
    // blocks of columns inside one stratum, shared among the threads; every block fills its own columns of dH, so the result does not depend
    // on the number of threads
    struct Block { std::size_t s, c0, c1, from, to; };
    std::vector<Block> blocks;
    const std::size_t width = 32;
    for (std::size_t c0 = 0; c0 < R;) {
      const std::size_t s = static_cast<std::size_t>(bh->stratum[bh->last[c0]]);
      std::size_t c1 = c0;
      while (c1 < R && c1 - c0 < width && static_cast<std::size_t>(bh->stratum[bh->last[c1]]) == s) ++c1;
      const bool first = c0 == 0 || static_cast<std::size_t>(bh->stratum[bh->last[c0 - 1]]) != s;
      blocks.push_back({s, c0, c1, first ? soff[s] : bh->last[c0 - 1] + 1, bh->last[c1 - 1] + 1});
      c0 = c1;
    }
    parallel_for(static_cast<int>(blocks.size()), nthreads, [&](int b_) {
      const Block& b = blocks[static_cast<std::size_t>(b_)];
      const std::size_t wd = b.c1 - b.c0, s = b.s;
      auto column = [&](std::size_t slot) { return static_cast<std::size_t>(bh->col[slot]) - b.c0; };
      std::vector<double> one(n * wd, 0.0);
      // fac = dLambda0 / S0 of every slot: the weight W of subject i changes the increment by -fac r_i W
      auto fac = [&](std::size_t slot) { return dl[slot] * dl[slot] / dcnt[s][slot - soff[s]]; };
      if (fast) {
        const std::size_t len = b.to - b.from;
        std::vector<std::vector<double>> U(NG);                              // suffix sums of fac A_g inside a column and a stretch
        for (std::size_t g = 0; g < NG; ++g) {
          if (comp[s][g].empty()) continue;
          U[g].assign(len, 0.0);
          for (std::size_t k = len; k-- > 0;) {
            const std::size_t slot = b.from + k;
            const bool keep = k + 1 < len && column(slot) == column(slot + 1) && stretch(g, slot) == stretch(g, slot + 1);
            U[g][k] = fac(slot) * Ag[g * M + slot] + (keep ? U[g][k + 1] : 0.0);
          }
        }
        auto start = [&](std::size_t c) { return c == 0 ? b.from : bh->last[b.c0 + c - 1] + 1; };          // first slot of a column of the block
        // sum over the slots after X_i of fac W_i / (r_i) for every column
        auto columns = [&](std::size_t i, std::size_t g, const auto& put) {
          const std::size_t f = std::max(b.from, soff[s] + hi_ev[i]);
          if (f >= b.to) return;
          for (std::size_t c = column(f); c < wd; ++c) {
            const std::size_t at = std::max(f, start(c));
            if (stretch(g, at) != gw[g].badc[ixs[i]]) break;
            put(c, Bi[i] * U[g][at - b.from]);
          }
        };
        term3(wd, [&](std::size_t g, std::vector<double>& diff, std::vector<double>& ct, std::vector<double>& cj) {
          if (comp[s][g].empty()) return false;
          for (std::size_t i : comp[s][g])
            columns(i, g, [&](std::size_t c, double u) {
              diff[ixs[i] * wd + c] += v[i] * r[i] * u;
              if (kind != 1) cj[i * wd + c] += v[i] * r[i] * u;
            });
          for (std::size_t slot = b.from; slot < b.to; ++slot) {
            const double c = fac(slot) * C0[g * M + slot];
            diff[jslot[g * M + slot] * wd + column(slot)] -= c;
            if (kind != 1) ct[slot * wd + column(slot)] += c;
          }
          return true;
        }, one);
        std::vector<double> Q(len + 1, 0.0);                                 // prefix sums of fac inside a column: Q[k] up to slot from + k - 1
        for (std::size_t k = 0; k < len; ++k) Q[k + 1] = fac(b.from + k) + (k > 0 && column(b.from + k) == column(b.from + k - 1) ? Q[k] : 0.0);
        for (std::size_t i : sk[s]) {
          const std::size_t lo = std::max(b.from, soff[s] + lo_ev[i]), hi = std::min(b.to, soff[s] + hi_ev[i]);      // at risk in [lo, hi)
          if (lo < hi)
            for (std::size_t c = column(lo), ce = column(hi - 1); c <= ce; ++c) {
              const std::size_t s0 = start(c), e = std::min(hi, bh->last[b.c0 + c] + 1);
              one[i * wd + c] -= r[i] * (Q[e - b.from] - (lo > s0 ? Q[lo - b.from] : 0.0));
            }
          if (status[i] == cause && hi_ev[i] > 0) {
            const std::size_t slot = soff[s] + hi_ev[i] - 1;
            if (slot >= b.from && slot < b.to && evt[s][hi_ev[i] - 1] == time[i]) one[i * wd + column(slot)] += dl[slot] / dcnt[s][hi_ev[i] - 1];
          }
          if (Bi[i] > 0.0) columns(i, gr[i], [&](std::size_t c, double u) { one[i * wd + c] -= r[i] * u; });
        }
      } else {
      term3(wd, [&](std::size_t g, std::vector<double>& diff, std::vector<double>& ct, std::vector<double>& cj) {
        return by_pairs(wd, b.from, b.to, [&](std::size_t i, std::size_t slot, double w, std::vector<double>& c) { c[0] = fac(slot) * v[i] * r[i] * w; }, column, g,
                        diff, ct, cj);
      }, one);
      for (std::size_t slot = b.from; slot < b.to; ++slot) {
        const std::size_t ti = slot - soff[s], c = column(slot);
        const double t = evt[s][ti], s0 = dcnt[s][ti] / dl[slot];
        for (std::size_t i : sk[s]) {
          double W = 0.0;
          if (ent[i] < t && t <= time[i]) W = 1.0;
          else if (is_comp(i) && time[i] < t) W = wext(i, slot, t);
          const double dn = (status[i] == cause && time[i] == t) ? 1.0 : 0.0;
          one[i * wd + c] += (dn - dl[slot] * W * r[i]) / s0;
        }
      }
      }
      for (std::size_t i : act)
        for (std::size_t c = 0; c < wd; ++c) bh->dH[i * R + b.c0 + c] = v[i] * one[i * wd + c] * back;
    });
  }
  D.assign(n * q, 0.0);
  for (std::size_t k : act)
    for (std::size_t a = 0; a < q; ++a) {
      double s = 0.0;
      for (std::size_t b = 0; b < q; ++b) s += Vinv[a * q + b] * (res[k * q + b] + t3[k * q + b]);
      D[k * q + a] = v[k] * s;
    }
}

}  // namespace survcore
