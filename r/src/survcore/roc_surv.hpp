// SurvX core: further estimators of the time-dependent ROC curve with cumulative cases and dynamic controls
// (plan step R8c; docs/R8C_ROC_DESIGN.md, section 14.5). One event type; case weights are an EXTENSION (project rule 10(c)):
// the estimate of the data set in which subject i is repeated w_i times. Points run from the highest threshold down and
// "positive" means predictor >= threshold, as in roc.hpp. An empty curve: no event by t or nobody expected to survive t.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

#include "survcore/roc.hpp"

namespace survcore {

namespace roc_detail {

inline std::vector<std::size_t> descending(const double* x, std::size_t n, const double* w) {
  std::vector<std::size_t> ord;
  for (std::size_t i = 0; i < n; ++i) if (!w || w[i] > 0.0) ord.push_back(i);
  std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return x[a] > x[b]; });
  return ord;
}

// curve from the mass of every subject among the cases (cm) and among the controls (km) and the subject weights (sm)
inline CdRocCurve curve_from_masses(const std::vector<std::size_t>& ord, const double* x, const std::vector<double>& cm,
                                    const std::vector<double>& km, const std::vector<double>& sm) {
  CdRocCurve out;
  double C = 0.0, K = 0.0, W = 0.0;
  for (std::size_t i : ord) { C += cm[i]; K += km[i]; W += sm[i]; }
  if (!(C > 0.0) || !(K > 0.0)) return out;
  const double nan = std::numeric_limits<double>::quiet_NaN(), prev = C / W;
  out.add(std::numeric_limits<double>::infinity(), 0.0, 1.0, nan, K / W);
  double c = 0.0, k = 0.0, s = 0.0;
  for (std::size_t q = 0; q < ord.size();) {
    std::size_t j = q;
    for (; j < ord.size() && x[ord[j]] == x[ord[q]]; ++j) { c += cm[ord[j]]; k += km[ord[j]]; s += sm[ord[j]]; }
    const bool end = j == ord.size();
    const double sens = end ? 1.0 : c / C, spec = end ? 0.0 : (K - k) / K, pos = end ? 1.0 : s / W;
    out.add(x[ord[q]], sens, spec, sens * prev / pos, end ? nan : spec * (1.0 - prev) / (1.0 - pos));
    q = j;
  }
  return out;
}

}  // namespace roc_detail

// Recursive (Kaplan-Meier) estimator of Chambless & Diao (2006), Stat Med 25:3474-3486, eq. (2)-(3) and (6)-(8):
// sens(t, c) = sum_k rho_k(c) lambda_k S(t_{k-1}) / (1 - S(t)), spec(t, c) = [P(Z < c) - sum_k (1 - rho_k(c)) lambda_k
// S(t_{k-1})] / S(t), rho_k the proportion of the events at t_k with Z >= c (tied events share the jump of the Kaplan-Meier
// estimate). The specificity need not be monotone (sec. 3.2).
inline CdRocCurve roc_cd_recursive(std::size_t n, const double* time, const int* cause, int interest, const double* x, double t,
                                   const double* w) {
  std::vector<std::size_t> byt;
  for (std::size_t i = 0; i < n; ++i) if (!w || w[i] > 0.0) byt.push_back(i);
  std::sort(byt.begin(), byt.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
  double risk = 0.0;
  for (std::size_t i : byt) risk += w ? w[i] : 1.0;
  const double W = risk;
  std::vector<double> cm(n, 0.0), sm(n, 0.0), km(n, 0.0);
  for (std::size_t i : byt) sm[i] = w ? w[i] : 1.0;
  double S = 1.0;
  for (std::size_t q = 0; q < byt.size() && time[byt[q]] <= t;) {
    std::size_t j = q;
    double d = 0.0, out_w = 0.0;
    for (; j < byt.size() && time[byt[j]] == time[byt[q]]; ++j) {
      out_w += sm[byt[j]];
      if (cause[byt[j]] == interest) d += sm[byt[j]];
    }
    if (d > 0.0) {
      const double jump = S * d / risk;
      for (std::size_t k = q; k < j; ++k) if (cause[byt[k]] == interest) cm[byt[k]] = jump * sm[byt[k]] / d;
      S *= 1.0 - d / risk;
      if (risk - d <= 1e-12 * W) S = 0.0;
    }
    risk -= out_w;
    q = j;
  }
  if (!(S > 0.0 && S < 1.0)) return CdRocCurve();
  for (std::size_t i : byt) km[i] = sm[i] / W - cm[i];             // P(Z = z) minus the mass of the events
  for (std::size_t i : byt) sm[i] /= W;
  return roc_detail::curve_from_masses(roc_detail::descending(x, n, w), x, cm, km, sm);
}

// Model-based estimator, Chambless & Diao (2006), eq. (9)-(11) (the form also of Heagerty & Zheng 2005 for cumulative cases):
// sens(t, c) = sum_{Z_i >= c} [1 - S(t | Z_i)] / sum_i [1 - S(t | Z_i)], spec(t, c) = sum_{Z_i < c} S(t | Z_i) / sum_i S(t | Z_i).
inline CdRocCurve roc_cd_model(std::size_t n, const double* x, const double* surv, const double* w) {
  std::vector<double> cm(n, 0.0), km(n, 0.0), sm(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double wi = w ? w[i] : 1.0;
    cm[i] = wi * (1.0 - surv[i]); km[i] = wi * surv[i]; sm[i] = wi;
  }
  return roc_detail::curve_from_masses(roc_detail::descending(x, n, w), x, cm, km, sm);
}

// Weighted estimator of Li, Greene & Hu (2018), Stat Methods Med Res 27:2264-2278, eq. (2)-(3): a subject censored at Y < t is a
// case with probability 1 - S(t | X) / S(Y | X), S the Kaplan-Meier estimator with a uniform kernel around X; the neighbourhood
// holds the proportion span of the subjects nearest in X (a "span" as in sec. 3 of the paper; ties at the boundary included).
// time <= t with an event: case; time > t, or censored at t: control.
inline CdRocCurve roc_cd_weighted(std::size_t n, const double* time, const int* cause, int interest, const double* x, double t,
                                  double span, const double* w) {
  std::vector<std::size_t> byt;
  for (std::size_t i = 0; i < n; ++i) if (!w || w[i] > 0.0) byt.push_back(i);
  std::sort(byt.begin(), byt.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
  double W = 0.0;
  for (std::size_t i : byt) W += w ? w[i] : 1.0;
  std::vector<std::size_t> byx = byt;
  std::sort(byx.begin(), byx.end(), [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  std::vector<std::size_t> pos(n, 0);
  for (std::size_t k = 0; k < byx.size(); ++k) pos[byx[k]] = k;
  std::vector<double> cm(n, 0.0), km(n, 0.0), sm(n, 0.0), h(byt.size());
  const double need = span * W * (1.0 - 1e-12);
  for (std::size_t i : byt) {
    const double wi = w ? w[i] : 1.0;
    sm[i] = wi;
    double p = 0.0;
    if (time[i] <= t && cause[i] == interest) p = 1.0;
    else if (time[i] < t && cause[i] != interest) {
      // half-width of the neighbourhood: walk outwards from x_i until the weight reaches span * W
      const std::size_t m = byx.size();
      std::size_t lo = pos[i], hi = pos[i];
      double have = wi, radius = 0.0;
      while (have < need && (lo > 0 || hi + 1 < m)) {
        const double dl = lo > 0 ? x[i] - x[byx[lo - 1]] : std::numeric_limits<double>::infinity();
        const double dr = hi + 1 < m ? x[byx[hi + 1]] - x[i] : std::numeric_limits<double>::infinity();
        const std::size_t k = dl <= dr ? byx[--lo] : byx[++hi];
        have += w ? w[k] : 1.0;
        radius = std::min(dl, dr);
      }
      double risk = 0.0;
      for (std::size_t q = 0; q < byt.size(); ++q) {
        const std::size_t j = byt[q];
        h[q] = std::fabs(x[j] - x[i]) <= radius ? (w ? w[j] : 1.0) : 0.0;
        risk += h[q];
      }
      double S = 1.0, SY = 1.0;
      for (std::size_t q = 0; q < byt.size() && time[byt[q]] <= t;) {
        std::size_t j = q;
        double d = 0.0, gone = 0.0;
        for (; j < byt.size() && time[byt[j]] == time[byt[q]]; ++j) { gone += h[j]; if (cause[byt[j]] == interest) d += h[j]; }
        if (d > 0.0 && risk > 0.0) S *= std::max(0.0, 1.0 - d / risk);
        if (time[byt[q]] <= time[i]) SY = S;
        risk -= gone;
        q = j;
      }
      p = SY > 0.0 ? 1.0 - S / SY : 1.0;
    }
    cm[i] = wi * p; km[i] = wi * (1.0 - p);
  }
  return roc_detail::curve_from_masses(roc_detail::descending(x, n, w), x, cm, km, sm);
}

}  // namespace survcore
