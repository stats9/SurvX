// survcore: nonparametric estimators.
//   Kaplan & Meier (1958) JASA 53:457-481  -- product-limit estimator
//   Greenwood (1926)                        -- variance formula, as given in Klein &
//                                              Moeschberger (2003), eq. (4.2.2)
//   Nelson (1972) Technometrics 14:945-966; Aalen (1978) Ann Statist 6:701-726
//                                           -- cumulative hazard and its variance (Klein &
//                                              Moeschberger 2003, eqs. (4.2.3)-(4.2.4))
//   Irwin (1949) J Hygiene 47:188-189; Klein & Moeschberger (2003), Sec. 4.5, eqs. (4.5.1)-(4.5.2)
//                                           -- restricted mean survival time
//   Aalen & Johansen (1978) Scand J Stat 5:141-150 -- cumulative incidence
//   Kalbfleisch & Prentice (2002), Sec. 8.2 -- CIF as sum of S(t-) dLambda_k
//   Marubini & Valsecchi (1995), Analysing Survival Data from Clinical Trials
//   and Observational Studies, Sec. 10.3 -- delta-method variance of the CIF, as given in
//   Pintilie (2006), Competing Risks: A Practical Perspective, Wiley, eq. (4.4) and the R function
//   cifDM of her App. B.3.1 (variance_type 0 below equals it term by term:
//   v = F^2 A - 2 F B + C + D - 2 F E + 2 Fq is her f^2 t1 - 2 f t2 + t3 + t4 - 2 f t5 + 2 t6)
#pragma once
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
#include "sorting.hpp"

namespace survcore {

// Total weight of the subjects that come after each block of tied times (at the place of the first subject of the block; ord: the subjects in
// order of time, w(k): the weight of subject k), summed from the end. The weight at risk at a block is this value plus the weight of the
// block, so that it equals the weight of the events exactly when nobody is left; a number at risk that is reduced step by step keeps a
// rounding error of the order 1e-16 there, and the estimate is not zero (summation order: numerical method, no other estimator).
template <class T, class W>
std::vector<double> weight_after(const std::vector<std::size_t>& ord, const T& time, W&& w) {
  std::vector<double> out(ord.size(), 0.0);
  double after = 0.0;
  for (std::size_t e = ord.size(); e > 0;) {
    std::size_t b = e - 1;
    while (b > 0 && time[ord[b - 1]] == time[ord[e - 1]]) --b;
    out[b] = after;
    double s = 0.0;
    for (std::size_t q = b; q < e; ++q) s += w(ord[q]);
    after += s;
    e = b;
  }
  return out;
}

struct KMResult {
  std::vector<double> time, n_risk, n_event, surv, std_err;  // at distinct event times
  std::vector<double> cumhaz, cumhaz_se;                     // Nelson-Aalen
};

// status: 0 = censored, nonzero = event. weights may be empty (all 1).
// The estimate at the distinct event times, written to arrays with room for n values; their number is returned. w (null: 1): case weights. se, H and H_se
// may be null.
inline std::size_t kaplan_meier_into(std::size_t n, const double* time, const int* status, const double* w, double* out_time, double* out_risk,
                                     double* out_event, double* out_surv, double* out_se, double* H = nullptr, double* H_se = nullptr) {
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  stable_order(ord, time);
  std::vector<double> after;
  if (w) after = weight_after(ord, time, [&](std::size_t k) { return w[k]; });
  std::size_t m = 0;
  double s = 1.0, gw = 0.0;  // gw: Greenwood sum d / (Y (Y - d))
  double na = 0.0, nav = 0.0;
  for (std::size_t i = 0; i < n;) {
    const double t = time[ord[i]];
    double d = 0.0, leave = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == t; ++j) {
      const double v = w ? w[ord[j]] : 1.0;
      leave += v;
      if (status[ord[j]] != 0) d += v;
    }
    const double at_risk = w ? after[i] + leave : static_cast<double>(n - i);
    if (d > 0.0) {
      s *= 1.0 - d / at_risk;
      gw += (at_risk > d) ? d / (at_risk * (at_risk - d)) : INFINITY;
      out_time[m] = t;
      if (out_risk) out_risk[m] = at_risk;
      if (out_event) out_event[m] = d;
      out_surv[m] = s;
      // Greenwood's formula is undefined once S(t) = 0: report NaN rather than 0.
      if (out_se) out_se[m] = s > 0.0 ? s * std::sqrt(gw) : std::nan("");
      if (H) { na += d / at_risk; nav += d / (at_risk * at_risk); H[m] = na; if (H_se) H_se[m] = std::sqrt(nav); }
      ++m;
    }
    i = j;
  }
  return m;
}

inline KMResult kaplan_meier(const std::vector<double>& time, const std::vector<int>& status, const std::vector<double>& weights) {
  const std::size_t n = time.size();
  KMResult r;
  for (auto* v : {&r.time, &r.n_risk, &r.n_event, &r.surv, &r.std_err, &r.cumhaz, &r.cumhaz_se}) v->resize(n);
  const std::size_t m = kaplan_meier_into(n, time.data(), status.data(), weights.empty() ? nullptr : weights.data(), r.time.data(), r.n_risk.data(), r.n_event.data(),
                                          r.surv.data(), r.std_err.data(), r.cumhaz.data(), r.cumhaz_se.data());
  for (auto* v : {&r.time, &r.n_risk, &r.n_event, &r.surv, &r.std_err, &r.cumhaz, &r.cumhaz_se}) v->resize(m);
  return r;
}

// Restricted mean survival time on [0, tau] from a Kaplan-Meier fit, with the
// Greenwood-type standard error  sum_j A_j^2 d_j / (Y_j (Y_j - d_j)),  A_j = int_{t_j}^{tau} S
// (Klein & Moeschberger 2003, eqs. (4.5.1)-(4.5.2)).
inline void rmst(const KMResult& km, double tau, double& mean, double& se) {
  const std::size_t m = km.time.size();
  std::size_t last = 0;
  while (last < m && km.time[last] <= tau) ++last;      // event times <= tau
  mean = 0.0;
  double prev_t = 0.0, prev_s = 1.0;
  for (std::size_t j = 0; j < last; ++j) { mean += prev_s * (km.time[j] - prev_t); prev_t = km.time[j]; prev_s = km.surv[j]; }
  mean += prev_s * (tau - prev_t);
  double var = 0.0, area = 0.0, right = tau;            // area = int_{t_j}^{tau} S
  for (std::size_t j = last; j-- > 0;) {
    area += km.surv[j] * (right - km.time[j]);
    right = km.time[j];
    const double Y = km.n_risk[j], d = km.n_event[j];
    if (Y > d) var += area * area * d / (Y * (Y - d));
  }
  se = std::sqrt(var);
}

struct AJResult {
  std::vector<double> time;   // distinct times with at least one event of any cause
  std::vector<double> cif;    // row-major, time.size() x K
  std::vector<double> surv;   // overall event-free survival
  std::vector<double> std_err;// row-major, time.size() x K (delta method)
};

// cause: 0 = censored, 1..K = cause of first event.
// Aalen & Johansen (1978); Andersen et al. (1993), sec. IV.4.1-IV.4.4 (estimator and delta-method variance).
// entry (optional, one value per subject): delayed entry (left truncation); the risk set at t holds the subjects
//   with entry < t <= time (Andersen et al. 1993, sec. III.3; as survival::survfit with (start, stop] rows).
// variance_type 0: Greenwood form, Var d Lambda_l = d_l (Y - d_l) / Y^3, Cov = -d_l d_m / Y^3 (as survival::survfit; Kalbfleisch &
//   Prentice 2002, sec. 8.2; without entry it is Pintilie 2006, eq. (4.4)); 1: Aalen form, Var d Lambda_l = d_l / Y^2, Cov = 0 (the default of mstate; Andersen et al. 1993,
//   eq. IV.4.19). Both enter the same derivative of F_k(t) with respect to the hazard increments,
//   dF_k(t) / d(dLambda_l(t_j)) = delta_kl S(t_j-) - (F_k(t) - F_k(t_j)) / (1 - dLambda(t_j)).
// variance_type 2: infinitesimal jackknife, Var F_k(t) = sum_i psi_ik(t)^2 with psi_ik(t) = sum_j sum_l
//   [dF_k(t) / d(dLambda_l(t_j))] dM_il(t_j) / Y(t_j), dM_il = dN_il - Y_i dLambda_l (the form of survival::survfit; Andersen et al.
//   1993, sec. IV.4.2 for the martingale representation). Without entry it equals the Greenwood form identically, so that form
//   is used (O(n log n)); with entry it is computed over subjects (O(n m)).
//
// The results are written to arrays with room for n times (cif and se: n x K values, by row) and the number of times is returned; surv and se may be null.
inline std::size_t aalen_johansen_into(std::size_t n, const double* time, const int* cause, int K, const double* entry, int variance_type,
                                       const double* wts, double* out_time, double* out_surv, double* out_cif, double* out_se) {
  // wts (null: 1; not with entry): case weights; counts at risk and of events are sums of weights (weighted Aalen-Johansen estimate,
  // extension, project rule 10(c)); the variances computed here are valid for wts = null only (see aj_influence in assess.hpp).
  auto vw = [&](std::size_t k) { return wts ? wts[k] : 1.0; };
  const bool ij = variance_type == 2 && entry;      // the subject-level form; Greenwood otherwise (identical without entry)
  std::vector<double> psiA, psiB, psiC;
  if (ij) { psiA.assign(n * static_cast<std::size_t>(K), 0.0); psiB.assign(n, 0.0); psiC.assign(n * static_cast<std::size_t>(K), 0.0); }
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  stable_order(ord, time);
  std::vector<double> ent;                       // sorted entry times
  if (entry) { ent.assign(entry, entry + n); sort_values(ent); }
  std::size_t ne = 0;                            // number of entry times < t
  std::size_t m = 0;                             // number of times written
  std::vector<double> after;
  if (!entry && wts) after = weight_after(ord, time, vw);
  double left = 0.0, s = 1.0;                    // subjects with time < t, and S(t-)
  std::vector<double> F(K, 0.0), d(K);
  // running sums for the variance, per cause: B, C, D, E, Fq; A is common
  double A = 0.0;
  std::vector<double> vB(K, 0.0), vC(K, 0.0), vD(K, 0.0), vE(K, 0.0), vF(K, 0.0);
  for (std::size_t i = 0; i < n;) {
    const double t = time[ord[i]];
    std::fill(d.begin(), d.end(), 0.0);
    double dall = 0.0, lv = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == t; ++j) {
      const int c = cause[ord[j]];
      const double wk = vw(ord[j]);
      lv += wk;
      if (c >= 1 && c <= K) { d[c - 1] += wk; dall += wk; }
    }
    double at_risk;
    if (entry) { while (ne < n && ent[ne] < t) ++ne; at_risk = static_cast<double>(ne) - left; }
    else at_risk = wts ? after[i] + lv : static_cast<double>(n - i);
    if (dall > 0.0 && at_risk > 0.0) {
      for (int k = 0; k < K; ++k) if (d[k] > 0.0) F[k] += s * d[k] / at_risk;   // S(t-) dLambda_k(t)
      double* se = out_se ? out_se + m * static_cast<std::size_t>(K) : nullptr;
      const double Y = at_risk;
      const bool full = !(Y > dall);              // every subject at risk fails: no later increments, R = 0
      double gj, ucoef;
      if (variance_type == 1) { gj = full ? 0.0 : dall / ((Y - dall) * (Y - dall)); ucoef = full ? 1.0 / (Y * Y) : 1.0 / (Y * (Y - dall)); }
      else { gj = full ? 0.0 : dall / (Y * (Y - dall)); ucoef = 1.0 / (Y * Y); }
      A += gj;
      if (ij) {
        // martingale residuals of every subject at risk at t (entry < t <= time) and the running influence sums
        const double Gj = full ? 0.0 : Y / (Y - dall), Sj = s;
        const double hall = dall / Y;
        for (std::size_t q = 0; q < n; ++q) {
          if (!(entry[q] < t && t <= time[q])) continue;
          const bool ev = (time[q] == t) && cause[q] >= 1 && cause[q] <= K;
          const double dMtot = (ev ? 1.0 : 0.0) - hall;
          for (int k = 0; k < K; ++k) {
            const double dMk = ((ev && cause[q] == k + 1) ? 1.0 : 0.0) - d[k] / Y;
            psiA[q * K + k] += Sj * dMk / Y;
            psiC[q * K + k] += F[k] * Gj * dMtot / Y;
          }
          psiB[q] += Gj * dMtot / Y;
        }
        for (int k = 0; k < K; ++k) {
          double ss = 0.0;
          for (std::size_t q = 0; q < n; ++q) { const double v = psiA[q * K + k] - F[k] * psiB[q] + psiC[q * K + k]; ss += v * v; }
          if (se) se[k] = std::sqrt(ss);
        }
      }
      if (se && !ij) for (int k = 0; k < K; ++k) {
        vB[k] += F[k] * gj;
        vC[k] += F[k] * F[k] * gj;
        if (d[k] > 0.0) {                                       // the other causes add 0
          const double u = s * d[k] * ucoef;                    // s is still S(t-)
          vD[k] += variance_type == 1 ? s * s * d[k] / (Y * Y) : s * s * d[k] * (Y - d[k]) / (Y * Y * Y);
          vE[k] += u;
          vF[k] += F[k] * u;
        }
        const double v = F[k] * F[k] * A - 2.0 * F[k] * vB[k] + vC[k] + vD[k] - 2.0 * F[k] * vE[k] + 2.0 * vF[k];
        se[k] = v > 0.0 ? std::sqrt(v) : 0.0;
      }
      s *= 1.0 - dall / at_risk;
      out_time[m] = t;
      if (out_surv) out_surv[m] = s;
      std::copy(F.begin(), F.end(), out_cif + m * static_cast<std::size_t>(K));
      ++m;
    }
    left += lv;
    i = j;
  }
  return m;
}

inline AJResult aalen_johansen(const std::vector<double>& time, const std::vector<int>& cause, int K, const std::vector<double>* entry = nullptr,
                               int variance_type = 0, const std::vector<double>* wts = nullptr) {
  const std::size_t n = time.size(), nk = n * static_cast<std::size_t>(K);
  AJResult r;
  r.time.resize(n); r.surv.resize(n); r.cif.resize(nk); r.std_err.resize(nk);
  const std::size_t m = aalen_johansen_into(n, time.data(), cause.data(), K, entry ? entry->data() : nullptr, variance_type, wts ? wts->data() : nullptr,
                                            r.time.data(), r.surv.data(), r.cif.data(), r.std_err.data());
  r.time.resize(m); r.surv.resize(m); r.cif.resize(m * static_cast<std::size_t>(K)); r.std_err.resize(m * static_cast<std::size_t>(K));
  return r;
}

}  // namespace survcore
