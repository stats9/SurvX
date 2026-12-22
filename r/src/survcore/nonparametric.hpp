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

namespace survcore {

struct KMResult {
  std::vector<double> time, n_risk, n_event, surv, std_err;  // at distinct event times
  std::vector<double> cumhaz, cumhaz_se;                     // Nelson-Aalen
};

// status: 0 = censored, nonzero = event. weights may be empty (all 1).
inline KMResult kaplan_meier(const std::vector<double>& time,
                             const std::vector<int>& status,
                             const std::vector<double>& weights) {
  const std::size_t n = time.size();
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
  double at_risk = 0.0;
  for (std::size_t i = 0; i < n; ++i) at_risk += weights.empty() ? 1.0 : weights[i];
  KMResult r;
  double s = 1.0, gw = 0.0;  // gw: Greenwood sum d / (Y (Y - d))
  double na = 0.0, nav = 0.0;
  for (std::size_t i = 0; i < n;) {
    const double t = time[ord[i]];
    double d = 0.0, leave = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == t; ++j) {
      const double w = weights.empty() ? 1.0 : weights[ord[j]];
      leave += w;
      if (status[ord[j]] != 0) d += w;
    }
    if (d > 0.0) {
      s *= 1.0 - d / at_risk;
      gw += (at_risk > d) ? d / (at_risk * (at_risk - d)) : INFINITY;
      r.time.push_back(t);
      r.n_risk.push_back(at_risk);
      r.n_event.push_back(d);
      r.surv.push_back(s);
      // Greenwood's formula is undefined once S(t) = 0: report NaN rather than 0.
      r.std_err.push_back(s > 0.0 ? s * std::sqrt(gw) : std::nan(""));
      na += d / at_risk; nav += d / (at_risk * at_risk);
      r.cumhaz.push_back(na); r.cumhaz_se.push_back(std::sqrt(nav));
    }
    at_risk -= leave;
    i = j;
  }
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
inline AJResult aalen_johansen(const std::vector<double>& time,
                               const std::vector<int>& cause, int K,
                               const std::vector<double>* entry = nullptr, int variance_type = 0,
                               const std::vector<double>* wts = nullptr) {
  // wts (null: 1; not with entry): case weights; counts at risk and of events are sums of weights (weighted Aalen-Johansen estimate,
  // extension, project rule 10(c)); the variances computed here are valid for wts = null only (see aj_influence in assess.hpp).
  const std::size_t n = time.size();
  auto vw = [&](std::size_t k) { return wts ? (*wts)[k] : 1.0; };
  double wtot = 0.0;
  for (std::size_t k = 0; k < n; ++k) wtot += vw(k);
  const bool ij = variance_type == 2 && entry;      // the subject-level form; Greenwood otherwise (identical without entry)
  std::vector<double> psiA, psiB, psiC;
  if (ij) { psiA.assign(n * static_cast<std::size_t>(K), 0.0); psiB.assign(n, 0.0); psiC.assign(n * static_cast<std::size_t>(K), 0.0); }
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
  std::vector<double> ent;                       // sorted entry times
  if (entry) { ent = *entry; std::sort(ent.begin(), ent.end()); }
  std::size_t ne = 0;                            // number of entry times < t
  AJResult r;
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
    else at_risk = wtot - left;
    if (dall > 0.0 && at_risk > 0.0) {
      for (int k = 0; k < K; ++k) F[k] += s * d[k] / at_risk;   // S(t-) dLambda_k(t)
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
          if (!((*entry)[q] < t && t <= time[q])) continue;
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
          r.std_err.push_back(std::sqrt(ss));
        }
      }
      for (int k = 0; k < K; ++k) {
        const double u = s * d[k] * ucoef;                      // s is still S(t-)
        vB[k] += F[k] * gj;
        vC[k] += F[k] * F[k] * gj;
        vD[k] += variance_type == 1 ? s * s * d[k] / (Y * Y) : s * s * d[k] * (Y - d[k]) / (Y * Y * Y);
        vE[k] += u;
        vF[k] += F[k] * u;
        const double v = F[k] * F[k] * A - 2.0 * F[k] * vB[k] + vC[k] + vD[k] - 2.0 * F[k] * vE[k] + 2.0 * vF[k];
        if (!ij) r.std_err.push_back(v > 0.0 ? std::sqrt(v) : 0.0);
      }
      s *= 1.0 - dall / at_risk;
      r.time.push_back(t);
      r.surv.push_back(s);
      r.cif.insert(r.cif.end(), F.begin(), F.end());
    }
    left += lv;
    i = j;
  }
  return r;
}

}  // namespace survcore
