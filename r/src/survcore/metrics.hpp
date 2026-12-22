// survcore: prediction performance for a predicted risk pi_i = F_1(t | z_i) of the
// event of interest by time t, with right censoring and competing risks.
//
//   Graf et al. (1999) Stat Med 18:2529-2545, sec. 6 (weights of the three categories); Gerds & Schumacher (2006) Biom J
//   48:1029-1040, sec. 5, eq. (4); Schoop, Beyersmann, Schumacher & Binder (2011) Biometrical Journal 53:88-112
//   (competing risks, sec. 3-4) -- IPCW Brier score.
//   Kattan & Gerds (2018) Diagn Progn Res 2:7 -- index of prediction accuracy (IPA).
//   Blanche, Dartigues & Jacqmin-Gadda (2013) Stat Med 32:5381-5397 -- time-dependent
//   AUC with competing risks; controls are all subjects without the event of interest
//   by t (event-free, or failed from a competing cause).
//   Gerds, Andersen & Kattan (2014) Stat Med 33:3191-3203 -- calibration in risk groups: eq. (1); the observed
//   risk of a group is the Aalen-Johansen estimate within it, the alternative to the average pseudo-value of eq. (2)
//   named after eq. (2) and in sec. 6.1.1 there.
//
// Inverse probability of censoring weights (marginal Kaplan-Meier G of the censoring
// time, events preceding censorings at tied times):
//   subject with an event at X_i <= t : 1 / G(X_i-);  subject with X_i > t : 1 / G(t);
//   subject censored before t        : 0.
#pragma once
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
#include "nonparametric.hpp"

namespace survcore {

// IPCW weight of every subject at horizon t (see header). cause: 0 = censored. v (null: 1): case weights of the subjects; G is then the
// weighted product-limit estimate (counts replaced by sums of weights; extension of Graf et al. 1999, project rule 10(c)). The returned
// weight is the censoring weight alone (the case weight is applied by the measures).
inline std::vector<double> ipcw_weights(const std::vector<double>& time, const std::vector<int>& cause, double t,
                                        const std::vector<double>* v = nullptr) {
  const std::size_t n = time.size();
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
  auto vw = [&](std::size_t k) { return v ? (*v)[k] : 1.0; };
  std::vector<double> w(n, 0.0);
  double G = 1.0, Gt = 1.0, at_risk = 0.0;
  for (std::size_t k = 0; k < n; ++k) at_risk += vw(k);
  bool passed = false;
  for (std::size_t i = 0; i < n;) {
    const double u = time[ord[i]];
    if (u > t && !passed) { Gt = G; passed = true; }
    double ev = 0.0, cens = 0.0, leave = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == u; ++j) { (cause[ord[j]] == 0 ? cens : ev) += vw(ord[j]); leave += vw(ord[j]); }
    for (std::size_t q = i; q < j; ++q) {
      const std::size_t k = ord[q];
      if (u <= t && cause[k] != 0) w[k] = 1.0 / G;                 // G(X_i-)
    }
    if (cens > 0.0) G *= 1.0 - cens / (at_risk - ev);              // events leave before censorings
    at_risk -= leave;
    i = j;
  }
  if (!passed) Gt = G;                                             // G(t) with t beyond the last time
  for (std::size_t k = 0; k < n; ++k) if (time[k] > t) w[k] = Gt > 0.0 ? 1.0 / Gt : 0.0;
  return w;
}

// Aalen-Johansen CIF of `interest` at time t (all other non-zero causes pooled).
inline double aj_at(const std::vector<double>& time, const std::vector<int>& cause, int interest, double t,
                    const std::vector<double>* v = nullptr) {
  std::vector<int> c(cause.size());
  for (std::size_t i = 0; i < cause.size(); ++i) c[i] = cause[i] == 0 ? 0 : (cause[i] == interest ? 1 : 2);
  const AJResult aj = aalen_johansen(time, c, 2, nullptr, 0, v);
  double F = 0.0;
  for (std::size_t j = 0; j < aj.time.size() && aj.time[j] <= t; ++j) F = aj.cif[j * 2];
  return F;
}

struct BrierResult { double brier, brier_null, ipa; };

// w (null: the marginal Kaplan-Meier weights above): the inverse probability of censoring weights of every subject at t, for example
// from a covariate-dependent censoring model (sc_ipcw_weights; Gerds & Schumacher 2006, sec. 5, eq. (4), and sec. 5.2). cw (null: 1): case weights;
// BS = sum cw_i w_i (y_i - pi_i)^2 / sum cw_i (extension, project rule 10(c); equal to the data set with row i repeated cw_i times).
inline BrierResult brier_score(const std::vector<double>& time, const std::vector<int>& cause, int interest,
                               const std::vector<double>& pred, double t, const std::vector<double>* wext = nullptr,
                               const std::vector<double>* cw = nullptr) {
  const std::size_t n = time.size();
  const std::vector<double> w = wext ? *wext : ipcw_weights(time, cause, t, cw);
  const double f0 = aj_at(time, cause, interest, t, cw);
  double bs = 0.0, b0 = 0.0, V = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double y = (time[i] <= t && cause[i] == interest) ? 1.0 : 0.0;
    const double c = cw ? (*cw)[i] : 1.0;
    bs += c * w[i] * (y - pred[i]) * (y - pred[i]);
    b0 += c * w[i] * (y - f0) * (y - f0);
    V += c;
  }
  BrierResult r;
  r.brier = bs / V;
  r.brier_null = b0 / V;
  r.ipa = r.brier_null > 0.0 ? 1.0 - r.brier / r.brier_null : std::nan("");
  return r;
}

// Weighted probability that a case has a larger predicted risk than a control (ties count 1/2).
inline double auc_t(const std::vector<double>& time, const std::vector<int>& cause, int interest,
                    const std::vector<double>& pred, double t, const std::vector<double>* wext = nullptr,
                    const std::vector<double>* cw = nullptr) {
  const std::size_t n = time.size();
  std::vector<double> w = wext ? *wext : ipcw_weights(time, cause, t, cw);
  if (cw) for (std::size_t i = 0; i < n; ++i) w[i] *= (*cw)[i];     // case weight times censoring weight (extension, rule 10(c))
  std::vector<std::size_t> ord;
  for (std::size_t i = 0; i < n; ++i) if (w[i] > 0.0) ord.push_back(i);
  std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return pred[a] < pred[b]; });
  double wcase = 0.0, wctrl = 0.0, below = 0.0, num = 0.0;
  for (std::size_t i = 0; i < ord.size();) {
    std::size_t j = i;
    double tc = 0.0, tk = 0.0;                                      // case / control weight in this tie block
    for (; j < ord.size() && pred[ord[j]] == pred[ord[i]]; ++j) {
      const std::size_t k = ord[j];
      if (time[k] <= t && cause[k] == interest) tc += w[k]; else tk += w[k];
    }
    num += tc * (below + 0.5 * tk);
    below += tk; wcase += tc; wctrl += tk;
    i = j;
  }
  return (wcase > 0.0 && wctrl > 0.0) ? num / (wcase * wctrl) : std::nan("");
}

struct CalibrationResult {
  std::vector<double> mean_pred, observed, size;   // per risk group, ordered by predicted risk
  double error = 0.0;                              // sum_g (n_g / n) |mean_pred_g - observed_g|
};

// Groups of (nearly) equal size by rank of the predicted risk; observed = Aalen-Johansen within the group. cw (null: 1): case weights.
// Without weights, or with every weight equal to 1, the g-th group holds the subjects of ranks [n g / G, n (g + 1) / G). With other weights,
// subject i goes to group floor(G (W_before_i + w_i / 2) / W), W_before_i being the weight of the subjects ranked before it: the groups
// carry about equal weight and no subject is split (extension, project rule 10(c); the cut points of weighted quantile groups,
// cf. Hyndman & Fan 1996 for the step quantile function). The group means and the Aalen-Johansen estimate are weighted, the error weights
// the groups by their share of the total case weight; size is the sum of the case weights of the group.
inline CalibrationResult calibration(const std::vector<double>& time, const std::vector<int>& cause, int interest,
                                     const std::vector<double>& pred, double t, int groups,
                                     const std::vector<double>* cw = nullptr) {
  const std::size_t n = time.size();
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return pred[a] < pred[b]; });
  double Wtot = 0.0;
  bool unit = true;
  for (std::size_t i = 0; i < n; ++i) { const double c = cw ? (*cw)[i] : 1.0; Wtot += c; unit = unit && c == 1.0; }
  const std::size_t G = groups > 0 ? static_cast<std::size_t>(groups) : 0;
  std::vector<std::size_t> grp(n, 0);                     // group of the subject of rank q
  if (unit) {
    for (std::size_t g = 0; g < G; ++g)
      for (std::size_t q = n * g / G; q < n * (g + 1) / G; ++q) grp[q] = g;
  } else {
    double before = 0.0;
    for (std::size_t q = 0; q < n; ++q) {
      const double c = (*cw)[ord[q]];
      const double u = Wtot > 0.0 ? static_cast<double>(G) * (before + 0.5 * c) / Wtot : 0.0;
      grp[q] = std::min(G - 1, static_cast<std::size_t>(u));
      before += c;
    }
  }
  CalibrationResult r;
  std::size_t q = 0;
  for (std::size_t g = 0; g < G; ++g) {
    std::vector<double> tt, ww; std::vector<int> cc;
    double mp = 0.0, sw = 0.0;
    for (; q < n && grp[q] == g; ++q) {
      const double c = cw ? (*cw)[ord[q]] : 1.0;
      tt.push_back(time[ord[q]]); cc.push_back(cause[ord[q]]); ww.push_back(c); mp += c * pred[ord[q]]; sw += c;
    }
    if (tt.empty() || !(sw > 0.0)) continue;
    mp /= sw;
    const double obs = aj_at(tt, cc, interest, t, cw ? &ww : nullptr);
    r.mean_pred.push_back(mp); r.observed.push_back(obs); r.size.push_back(sw);
    r.error += sw / Wtot * std::fabs(mp - obs);
  }
  return r;
}

}  // namespace survcore
