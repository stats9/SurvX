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
#include <vector>
#include "expand.hpp"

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
                            BaselineParts* bh = nullptr, int nthreads = 1) {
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
    for (std::size_t i : G.mem) {
      ke.push_back(ent[i]); kt.push_back(time[i]); wv.push_back(v[i]);
      if (status[i] == 0) { kc.push_back(time[i]); wc.push_back(v[i]); }
      if (ent[i] > 0) { kl.push_back(ent[i]); wl.push_back(v[i]); }
      if (status[i] != 0) { kv.push_back(time[i]); wvv.push_back(v[i]); }
    }
    G.Wse = WCum(ke, wv);
    G.Wst = WCum(kt, wv);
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
    if (kind == 1 && !(den[i] > 0)) return 0.0;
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
  // pass 1: E(t) and dLambda0(t) of every slot
  std::vector<double> E(M * q, 0.0), dl(M, 0.0), S1(q);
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
  // The rows of weight w of every competing subject in the slots only (M: all slots) contribute c = fill(i, slot, w); the
  // derivative of the estimated weights in every case weight is added to out (n x qd).
  auto term3 = [&](std::size_t q, std::size_t only, const auto& fill, std::vector<double>& t3) {
  for (std::size_t g = 0; g < NG; ++g) {
    GroupW& G = gw[g];
    if (G.mem.empty()) continue;
    const std::size_t nj = G.J.size();
    std::vector<double> diff((nj + 1) * q, 0.0), ct, cj;
    if (kind != 1) { ct.assign(M * q, 0.0); cj.assign(n * q, 0.0); }
    bool any = false;
    std::vector<double> c(q);
    for (std::size_t i : G.mem) {
      if (!is_comp(i)) continue;
      const std::size_t s = str[i];
      std::size_t t0 = first_after(s, time[i]), t1 = evt[s].size();
      if (only < M) {
        if (only < soff[s] + t0 || only >= soff[s] + t1) continue;
        t0 = only - soff[s];
        t1 = t0 + 1;
      }
      for (std::size_t ti = t0; ti < t1; ++ti) {
        const std::size_t slot = soff[s] + ti;
        const std::size_t it = jslot[g * M + slot], ix = ixs[i];
        const double w = wext_at(i, evt[s][ti], it);
        if (w == 0.0) continue;
        fill(i, slot, w, c);
        for (std::size_t a = 0; a < q; ++a) {
          diff[ix * q + a] += c[a];
          diff[it * q + a] -= c[a];
          if (kind != 1) { ct[slot * q + a] += c[a]; cj[i * q + a] += c[a]; }
        }
        any = true;
      }
    }
    if (!any) continue;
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
      double* out = &t3[k * q];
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
  term3(q, M, [&](std::size_t i, std::size_t slot, double w, std::vector<double>& c) {
    const double coef = dl[slot] * v[i] * r[i] * w;
    for (std::size_t a = 0; a < q; ++a) c[a] = coef * (xv(i, a, slot) - E[slot * q + a]);
  }, t3);
  if (bh) {
    const double back = std::exp(-cmax);
    bh->stratum.assign(M, 0);
    bh->time.assign(M, 0.0);
    bh->dl.assign(M, 0.0);
    bh->E = E;
    bh->dH.assign(n * M, 0.0);
    std::vector<std::size_t> slot_stratum(M, 0);
    for (std::size_t s = 0; s < ns; ++s)
      for (std::size_t ti = 0; ti < evt[s].size(); ++ti) slot_stratum[soff[s] + ti] = s;
    // every slot fills its own column of dH: the slots are shared among the threads
    const int nw = static_cast<int>(std::max<std::size_t>(1, std::min<std::size_t>(static_cast<std::size_t>(std::max(nthreads, 1)), M)));
    parallel_for(nw, nw, [&](int worker) {
      std::vector<double> one(n);
      for (std::size_t slot = static_cast<std::size_t>(worker); slot < M; slot += static_cast<std::size_t>(nw)) {
        const std::size_t s = slot_stratum[slot], ti = slot - soff[s];
        const double t = evt[s][ti];
        const double s0 = dcnt[s][ti] / dl[slot];
        bh->stratum[slot] = static_cast<int>(s);
        bh->time[slot] = t;
        bh->dl[slot] = dl[slot] * back;
        std::fill(one.begin(), one.end(), 0.0);
        term3(1, slot, [&](std::size_t i, std::size_t, double w, std::vector<double>& c) { c[0] = dl[slot] * v[i] * r[i] * w / s0; }, one);
        for (std::size_t i : sk[s]) {
          double W = 0.0;
          if (ent[i] < t && t <= time[i]) W = 1.0;
          else if (is_comp(i) && time[i] < t) W = wext(i, slot, t);
          const double dn = (status[i] == cause && time[i] == t) ? 1.0 : 0.0;
          one[i] += (dn - dl[slot] * W * r[i]) / s0;
        }
        for (std::size_t i : act) bh->dH[i * M + slot] = v[i] * one[i] * back;
      }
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
