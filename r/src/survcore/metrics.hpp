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
#include "sorting.hpp"

namespace survcore {

// IPCW weight of every subject at horizon t (see header). cause: 0 = censored. v (null: 1): case weights of the subjects; G is then the
// weighted product-limit estimate (counts replaced by sums of weights; extension of Graf et al. 1999, project rule 10(c)). The returned
// weight is the censoring weight alone (the case weight is applied by the measures).
inline std::vector<double> ipcw_weights(const std::vector<double>& time, const std::vector<int>& cause, double t,
                                        const std::vector<double>* v = nullptr, const std::vector<std::size_t>* by_time = nullptr) {
  // by_time (null: found here): the subjects in order of time, for callers with several horizons
  const std::size_t n = time.size();
  std::vector<std::size_t> own;
  if (!by_time) { own.resize(n); std::iota(own.begin(), own.end(), 0); stable_order(own, time); }
  const std::vector<std::size_t>& ord = by_time ? *by_time : own;
  auto vw = [&](std::size_t k) { return v ? (*v)[k] : 1.0; };
  std::vector<double> w(n, 0.0);
  std::vector<double> after;
  if (v) after = weight_after(ord, time, vw);
  double G = 1.0, Gt = 1.0;
  bool passed = false;
  for (std::size_t i = 0; i < n;) {
    const double u = time[ord[i]];
    if (u > t && !passed) { Gt = G; passed = true; }
    double cens = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == u; ++j) if (cause[ord[j]] == 0) cens += vw(ord[j]);
    for (std::size_t q = i; q < j; ++q) {
      const std::size_t k = ord[q];
      if (u <= t && cause[k] != 0) w[k] = 1.0 / G;                 // G(X_i-)
    }
    if (cens > 0.0) G *= 1.0 - cens / ((v ? after[i] : static_cast<double>(n - j)) + cens);      // events leave before censorings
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

// aj_at() at several times (in any order) from one pass over the data; by_time: the subjects in order of time.
inline std::vector<double> aj_at_times(const std::vector<double>& time, const std::vector<int>& cause, int interest, const double* times, std::size_t nt,
                                       const std::vector<double>* v, const std::vector<std::size_t>& by_time) {
  const std::size_t n = time.size();
  auto vw = [&](std::size_t k) { return v ? (*v)[k] : 1.0; };
  std::vector<double> after, out(nt, 0.0);
  if (v) after = weight_after(by_time, time, vw);
  std::vector<std::size_t> at(nt);
  std::iota(at.begin(), at.end(), 0);
  std::sort(at.begin(), at.end(), [&](std::size_t a, std::size_t b) { return times[a] < times[b]; });
  std::size_t next = 0;
  double F = 0.0, S = 1.0;
  for (std::size_t i = 0; i < n && next < nt;) {
    const double u = time[by_time[i]];
    for (; next < nt && times[at[next]] < u; ++next) out[at[next]] = F;
    double d = 0.0, dall = 0.0, leave = 0.0;
    std::size_t j = i;
    for (; j < n && time[by_time[j]] == u; ++j) {
      const std::size_t k = by_time[j];
      const double wk = vw(k);
      leave += wk;
      if (cause[k] != 0) { dall += wk; if (cause[k] == interest) d += wk; }
    }
    const double Y = v ? after[i] + leave : static_cast<double>(n - i);
    if (dall > 0.0 && Y > 0.0) { F += S * d / Y; S *= 1.0 - dall / Y; }
    i = j;
  }
  for (; next < nt; ++next) out[at[next]] = F;
  return out;
}

struct BrierResult { double brier, brier_null, ipa; };

// w (null: the marginal Kaplan-Meier weights above): the inverse probability of censoring weights of every subject at t, for example
// from a covariate-dependent censoring model (sc_ipcw_weights; Gerds & Schumacher 2006, sec. 5, eq. (4), and sec. 5.2). cw (null: 1): case weights;
// BS = sum cw_i w_i (y_i - pi_i)^2 / sum cw_i (extension, project rule 10(c); equal to the data set with row i repeated cw_i times).
inline BrierResult brier_score(const std::vector<double>& time, const std::vector<int>& cause, int interest,
                               const std::vector<double>& pred, double t, const std::vector<double>* wext = nullptr,
                               const std::vector<double>* cw = nullptr, const double* null_risk = nullptr) {
  // null_risk (null: the Aalen-Johansen estimate at t, found here): the risk of the model without covariates, for callers with several models
  const std::size_t n = time.size();
  const std::vector<double> w_own = wext ? std::vector<double>() : ipcw_weights(time, cause, t, cw);
  const std::vector<double>& w = wext ? *wext : w_own;
  const double f0 = null_risk ? *null_risk : aj_at(time, cause, interest, t, cw);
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
                    const std::vector<double>* cw = nullptr, const std::vector<std::size_t>* by_pred = nullptr) {
  // by_pred (null: found here): the subjects in order of the predicted risk
  const std::size_t n = time.size();
  std::vector<double> w = wext ? *wext : ipcw_weights(time, cause, t, cw);
  if (cw) for (std::size_t i = 0; i < n; ++i) w[i] *= (*cw)[i];     // case weight times censoring weight (extension, rule 10(c))
  std::vector<std::size_t> ord;
  ord.reserve(n);
  for (std::size_t q = 0; q < n; ++q) { const std::size_t i = by_pred ? (*by_pred)[q] : q; if (w[i] > 0.0) ord.push_back(i); }
  if (!by_pred) std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return pred[a] < pred[b]; });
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
  stable_order(ord, pred);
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
  // the subjects are sorted by time once and dealt out to the groups in this order
  std::vector<std::size_t> of(n), by_time, id(n);
  for (std::size_t q = 0; q < n; ++q) of[ord[q]] = grp[q];
  std::iota(id.begin(), id.end(), 0);
  std::vector<std::vector<double>> tg(cw ? G : 0), wg(cw ? G : 0);
  std::vector<std::vector<int>> cg(cw ? G : 0);
  // The Aalen-Johansen estimate of a group as it stands after the times read so far: S(t-), F, the subjects at risk, and the events of the open time
  struct Path {
    double S = 1.0, F = 0.0, u = 0.0;
    std::size_t at_risk = 0, here = 0, d = 0, dall = 0;
    void close() {
      if (dall > 0) { const double Y = static_cast<double>(at_risk); F += S * static_cast<double>(d) / Y; S *= 1.0 - static_cast<double>(dall) / Y; }
      at_risk -= here; here = d = dall = 0;
    }
  };
  std::vector<Path> path(G);
  for (std::size_t g : of) ++path[g].at_risk;
  if (cw) {
    by_time = id;
    stable_order(by_time, time);
    for (std::size_t k : by_time) { const std::size_t g = of[k]; tg[g].push_back(time[k]); cg[g].push_back(cause[k]); wg[g].push_back((*cw)[k]); }
  } else {                                                // the estimate at t needs the number of the later subjects only; one pass for all groups
    by_time.reserve(n);
    for (std::size_t i = 0; i < n; ++i) if (time[i] <= t) by_time.push_back(i);
    stable_order(by_time, time);
    for (std::size_t k : by_time) {
      Path& a = path[of[k]];
      if (time[k] != a.u) { a.close(); a.u = time[k]; }
      ++a.here;
      if (cause[k] != 0) { ++a.dall; if (cause[k] == interest) ++a.d; }
    }
    for (Path& a : path) a.close();
  }
  CalibrationResult r;
  std::size_t q = 0;
  for (std::size_t g = 0; g < G; ++g) {
    double mp = 0.0, sw = 0.0;
    for (; q < n && grp[q] == g; ++q) { const double c = cw ? (*cw)[ord[q]] : 1.0; mp += c * pred[ord[q]]; sw += c; }
    if (!(sw > 0.0)) continue;
    mp /= sw;
    double obs = path[g].F;
    if (cw) {
      const std::vector<std::size_t> own(id.begin(), id.begin() + static_cast<std::ptrdiff_t>(tg[g].size()));
      obs = aj_at_times(tg[g], cg[g], interest, &t, 1, &wg[g], own)[0];
    }
    r.mean_pred.push_back(mp); r.observed.push_back(obs); r.size.push_back(sw);
    r.error += sw / Wtot * std::fabs(mp - obs);
  }
  return r;
}

}  // namespace survcore
