// SurvX core: ROC analysis of a binary outcome and selection of cut-offs (plan step R8c, ADR-018).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>

#include "survcore/sorting.hpp"
#include "survcore/area_test.hpp"
#include "survcore/exp_nonpos.hpp"
#include "survcore/assess.hpp"
#include "survcore/linalg.hpp"
#include "survcore/summaries.hpp"

namespace survcore {

// ------------------------------------------------------------------------------------------------
// Empirical ROC curve, AUC and covariance of M correlated AUCs for a binary outcome.
// Source: DeLong, DeLong & Clarke-Pearson (1988), Biometrics 44:837-845, sec. 2: the AUC is the Mann-Whitney statistic
//   theta = (1 / mn) sum_i sum_j psi(X_i, Y_j), psi = 1 if X > Y, 1/2 if X = Y, 0 otherwise (X: cases, m of them; Y: controls,
//   n of them); the X- and Y-components V10(X_i) = (1/n) sum_j psi(X_i, Y_j) and V01(Y_j) = (1/m) sum_i psi(X_i, Y_j); S10 and S01
//   their covariance matrices with divisors m - 1 and n - 1; the covariance matrix of the AUCs is S = S10 / m + S01 / n.
// Case weights and clusters: EXTENSION (project rule 10(c)). With weights w the sums above are weighted (the AUC of the data set in
//   which subject i is repeated w_i times); the covariance is then the sum over clusters c of U_c^r U_c^s with
//   U_c^r = sum_{cases i in c} w_i (V10_i^r - theta_r) / W1 + sum_{controls j in c} w_j (V01_j^r - theta_r) / W0
//   (W1, W0: total weights of cases and controls; without clusters every subject is its own cluster). This is the influence-function
//   (sandwich) form of the same structural components, with divisors W1 and W0 instead of m - 1 and n - 1.
//   Without weights and clusters the exact form of DeLong et al. is used.
// The curve lists the points from the highest threshold down: the first point is (sens 0, spec 1, threshold +infinity); then one
//   point per distinct value c of the predictor, with "positive" meaning predictor >= c.
// ------------------------------------------------------------------------------------------------
struct BinaryRocCurve {
  std::vector<double> thr, sens, spec;
};

inline BinaryRocCurve binary_roc_curve(std::size_t n, const int* y, const double* x, const double* w) {
  BinaryRocCurve out;
  std::vector<std::size_t> ord;
  ord.reserve(n);
  double w1 = 0.0, w0 = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double wi = w ? w[i] : 1.0;
    if (!(wi > 0.0)) continue;
    ord.push_back(i);
    if (y[i] == 1) w1 += wi; else w0 += wi;
  }
  if (!(w1 > 0.0) || !(w0 > 0.0)) return out;
  stable_order_down(ord, x);
  out.thr.push_back(std::numeric_limits<double>::infinity()); out.sens.push_back(0.0); out.spec.push_back(1.0);
  double c1 = 0.0, c0 = 0.0;
  for (std::size_t i = 0; i < ord.size();) {
    std::size_t j = i;
    for (; j < ord.size() && x[ord[j]] == x[ord[i]]; ++j) {
      const double wk = w ? w[ord[j]] : 1.0;
      if (y[ord[j]] == 1) c1 += wk; else c0 += wk;
    }
    out.thr.push_back(x[ord[i]]); out.sens.push_back(c1 / w1); out.spec.push_back(1.0 - c0 / w0);
    i = j;
  }
  return out;
}

// placement values (DeLong's components) of one predictor: v[i] = V10(X_i) for a case, V01(Y_i) for a control; returns the AUC.
// O(N log N): sort by value, cumulative weights of cases and controls below each tie block.
inline double binary_roc_components(std::size_t n, const int* y, const double* x, const double* w, double w1, double w0,
                                    std::vector<double>& v) {
  v.assign(n, 0.0);
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), std::size_t(0));
  stable_order(ord, x);
  double below1 = 0.0, below0 = 0.0;  // weights of cases / controls strictly below the current block
  double auc = 0.0;
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    double tie1 = 0.0, tie0 = 0.0;
    for (; j < n && x[ord[j]] == x[ord[i]]; ++j) {
      const double wk = w ? w[ord[j]] : 1.0;
      if (y[ord[j]] == 1) tie1 += wk; else tie0 += wk;
    }
    const double above1 = w1 - below1 - tie1;
    for (std::size_t k = i; k < j; ++k) {
      const std::size_t s = ord[k];
      if (y[s] == 1) {
        v[s] = (below0 + 0.5 * tie0) / w0;
        auc += (w ? w[s] : 1.0) * v[s];
      } else {
        v[s] = (above1 + 0.5 * tie1) / w1;
      }
    }
    below1 += tie1; below0 += tie0;
    i = j;
  }
  return auc / w1;
}

// M predictors (x[r * n + i]); auc[r]; cov[r * M + s]. Returns false when there is no case or no control (positive weight).
inline bool binary_roc_auc(std::size_t n, const int* y, std::size_t M, const double* x, const double* w, const int* cluster,
                           double* auc, double* cov) {
  double w1 = 0.0, w0 = 0.0;
  std::size_t m1 = 0, m0 = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double wi = w ? w[i] : 1.0;
    if (!(wi > 0.0)) continue;
    if (y[i] == 1) { w1 += wi; ++m1; } else { w0 += wi; ++m0; }
  }
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t r = 0; r < M; ++r) auc[r] = nan;
  for (std::size_t k = 0; k < M * M; ++k) cov[k] = nan;
  if (!(w1 > 0.0) || !(w0 > 0.0)) return false;
  std::vector<std::vector<double>> V(M);
  for (std::size_t r = 0; r < M; ++r) auc[r] = binary_roc_components(n, y, x + r * n, w, w1, w0, V[r]);
  const bool exact = (w == nullptr && cluster == nullptr);
  if (exact) {
    // DeLong et al. (1988), sec. 2: S = S10 / m + S01 / n
    for (std::size_t r = 0; r < M; ++r)
      for (std::size_t s = r; s < M; ++s) {
        double s10 = 0.0, s01 = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
          const double d = (V[r][i] - auc[r]) * (V[s][i] - auc[s]);
          if (y[i] == 1) s10 += d; else s01 += d;
        }
        double c = 0.0;
        if (m1 > 1) c += s10 / static_cast<double>(m1 - 1) / static_cast<double>(m1); else c = nan;
        if (m0 > 1) c += s01 / static_cast<double>(m0 - 1) / static_cast<double>(m0); else c = nan;
        cov[r * M + s] = cov[s * M + r] = c;
      }
    return true;
  }
  // extension: influence-function form, summed within clusters
  std::vector<std::size_t> cl(n);
  std::size_t nc = 0;
  if (cluster) {
    for (std::size_t i = 0; i < n; ++i) { cl[i] = static_cast<std::size_t>(cluster[i]); nc = std::max(nc, cl[i] + 1); }
  } else {
    for (std::size_t i = 0; i < n; ++i) cl[i] = i;
    nc = n;
  }
  std::vector<double> U(nc * M, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double wi = w ? w[i] : 1.0;
    if (!(wi > 0.0)) continue;
    const double den = y[i] == 1 ? w1 : w0;
    for (std::size_t r = 0; r < M; ++r) U[cl[i] * M + r] += wi * (V[r][i] - auc[r]) / den;
  }
  for (std::size_t r = 0; r < M; ++r)
    for (std::size_t s = r; s < M; ++s) {
      double c = 0.0;
      for (std::size_t k = 0; k < nc; ++k) c += U[k * M + r] * U[k * M + s];
      cov[r * M + s] = cov[s * M + r] = c;
    }
  return true;
}

// ------------------------------------------------------------------------------------------------
// Choice of a cut-off on a computed ROC curve (points k = 0 .. m-1). Criteria:
//   0 Youden: maximum of J = sens + spec - 1. Source: Youden (1950), Cancer 3:32-35 (index J).
//   2 accuracy: maximum of p sens + (1 - p) spec, the probability of a correct classification at prevalence p = params[0]
//     (law of total probability; no estimator beyond the curve itself).
//   4 the largest specificity among points with sens >= params[2]; 5 the largest sensitivity among points with spec >= params[2]
//     (reading of the curve at a target; bookkeeping).
//   1 closest to (0, 1): minimum of (1 - sens)^2 + (1 - spec)^2. Source: Perkins & Schisterman (2006), Am J Epidemiol 163:670-675,
//     eq. (1). *value is the squared distance.
//   3 cost weighted: minimum of cost p (1 - sens) + (1 - p)(1 - spec), with p = params[0] and cost = params[1] the cost of a false
//     negative relative to that of a false positive. Source: Lopez-Raton et al. (2014), J Stat Softw 61(8), sec. 2.2 (cost of the
//     incorrect classifications, "MCT"; Smith 1991). *value is the cost term.
// Further criteria (Lopez-Raton et al. 2014, Table 2, with the references given there). params[0] = p (prevalence), params[1] =
// cost, params[2] = target, params[3], params[4] = numbers of cases and controls, params[5] = eps.
//   6 sensitivity = specificity: minimum of |sens - spec|. 7 maximum of min(sens, spec). 8 maximum of sens spec.
//   9 maximum diagnostic odds ratio sens spec / ((1 - sens)(1 - spec)) (Glas et al. 2003), points with sens and spec in (0, 1).
//   10 maximum Kappa (Cohen 1960) at prevalence p. 11 minimax: minimum of max(p (1 - sens), (1 - p)(1 - spec)) (Hand 1987).
//   12 the largest sensitivity among points with PPV >= target; 13 the largest specificity among points with NPV >= target.
//   14 minimum of |PPV - NPV|. 15 closest point of the predictive curve to (0, 1): minimum of (1 - PPV)^2 + (1 - NPV)^2.
//   16 maximum chi-square of the 2 x 2 table (minimum P value; Miller & Siegmund 1982), over points at which the proportion
//      classified positive lies in [eps, 1 - eps]. *value is the chi-square statistic.
// PPV and NPV follow from sens, spec and p by Bayes' theorem; points at which they are not defined are passed over.
// Ties: the first point in the order of the curve (the highest threshold) is returned. Values that differ by less than 1e-12 of their
// size are ties, and a target is reached within 1e-12: rounding does not decide between two points of the same quality. *index = -1 when no point qualifies.
// ------------------------------------------------------------------------------------------------
inline int roc_cutoff(std::size_t m, const double* sens, const double* spec, int criterion, const double* params, int* index,
                      double* value) {
  *index = -1;
  *value = std::numeric_limits<double>::quiet_NaN();
  double best = -std::numeric_limits<double>::infinity();
  const double target = params[2] - 1e-12;
  for (std::size_t k = 0; k < m; ++k) {
    double f, ppv = 0.0, npv = 0.0;
    if (criterion >= 12 && criterion <= 15) {
      const double p = params[0], tp = p * sens[k], fp = (1.0 - p) * (1.0 - spec[k]), tn = (1.0 - p) * spec[k],
                   fn = p * (1.0 - sens[k]);
      ppv = tp + fp > 0.0 ? tp / (tp + fp) : std::numeric_limits<double>::quiet_NaN();
      npv = tn + fn > 0.0 ? tn / (tn + fn) : std::numeric_limits<double>::quiet_NaN();
    }
    switch (criterion) {
      case 0: f = sens[k] + spec[k] - 1.0; break;
      case 1: f = -((1.0 - sens[k]) * (1.0 - sens[k]) + (1.0 - spec[k]) * (1.0 - spec[k])); break;
      case 2: f = params[0] * sens[k] + (1.0 - params[0]) * spec[k]; break;
      case 3: f = -(params[1] * params[0] * (1.0 - sens[k]) + (1.0 - params[0]) * (1.0 - spec[k])); break;
      case 4: if (!(sens[k] >= target)) continue; f = spec[k]; break;
      case 5: if (!(spec[k] >= target)) continue; f = sens[k]; break;
      case 6: f = -std::fabs(sens[k] - spec[k]); break;
      case 7: f = std::min(sens[k], spec[k]); break;
      case 8: f = sens[k] * spec[k]; break;
      case 9:
        if (!(sens[k] > 0.0 && sens[k] < 1.0 && spec[k] > 0.0 && spec[k] < 1.0)) continue;
        f = sens[k] * spec[k] / ((1.0 - sens[k]) * (1.0 - spec[k]));
        break;
      case 10: {
        const double p = params[0], q = p * sens[k] + (1.0 - p) * (1.0 - spec[k]);
        const double po = p * sens[k] + (1.0 - p) * spec[k], pe = p * q + (1.0 - p) * (1.0 - q);
        if (!(pe < 1.0)) continue;
        f = (po - pe) / (1.0 - pe);
        break;
      }
      case 11: f = -std::max(params[0] * (1.0 - sens[k]), (1.0 - params[0]) * (1.0 - spec[k])); break;
      case 12: if (!(ppv >= target)) continue; f = sens[k]; break;
      case 13: if (!(npv >= target)) continue; f = spec[k]; break;
      case 14: if (!std::isfinite(ppv - npv)) continue; f = -std::fabs(ppv - npv); break;
      case 15: if (!std::isfinite(ppv + npv)) continue; f = -((1.0 - ppv) * (1.0 - ppv) + (1.0 - npv) * (1.0 - npv)); break;
      case 16: {
        const double n1 = params[3], n0 = params[4], a = sens[k] * n1, d = spec[k] * n0, b = n0 - d, c = n1 - a;
        const double pos = a + b, neg = c + d, total = n1 + n0;
        if (!(pos > 0.0) || !(neg > 0.0) || pos < params[5] * total - 1e-9 || pos > (1.0 - params[5]) * total + 1e-9) continue;
        f = total * (a * d - b * c) * (a * d - b * c) / (pos * neg * n1 * n0);
        break;
      }
      default: return -8;
    }
    if (*index < 0 ? !std::isnan(f) : f > best + 1e-12 * std::max(1.0, std::fabs(best))) { best = f; *index = static_cast<int>(k); }
  }
  const bool negated = criterion == 1 || criterion == 3 || criterion == 6 || criterion == 11 || criterion == 14 || criterion == 15;
  if (*index >= 0) *value = negated ? -best : best;
  return 0;
}

// ------------------------------------------------------------------------------------------------
// Sensitivity of a ROC curve on a grid of specificities (vertical reading of the step curve): out[g] is the largest sensitivity
// among the points with spec >= grid[g], NaN when no point qualifies. Used for the pointwise bootstrap bands of the curve at fixed
// false positive rates (Saha & Heagerty 2010, sec. 5).
// ------------------------------------------------------------------------------------------------
inline void roc_at_spec(std::size_t m, const double* sens, const double* spec, std::size_t ng, const double* grid, double* out) {
  for (std::size_t g = 0; g < ng; ++g) {
    double best = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t k = 0; k < m; ++k)
      if (spec[k] >= grid[g] && !(sens[k] <= best)) best = sens[k];
    out[g] = best;
  }
}

// ------------------------------------------------------------------------------------------------
// Area of a portion of the ROC curve (McClish 1989, Med Decis Making 9:190-195) by numerical integration: the trapezoidal rule on
// the empirical curve, with linear interpolation at the two limits, so that the whole range gives the AUC. focus 0: [lo, hi] is a
// range of the specificity, that is false positive rates in [1 - hi, 1 - lo]; focus 1: a range of the sensitivity, evaluated as
// the portion of the curve with the roles of cases and controls exchanged (false positive rate 1 - sens, sensitivity spec).
// With the false positive rates [a, b] the largest value is b - a and the value of the chance line (b - a)(a + b) / 2;
// out[0] = the area, out[1] = 0.5 * (1 + (area - smallest) / (largest - smallest)), which equals the AUC for the whole range.
// The curve runs from (sens 0, spec 1) to (sens 1, spec 0). false: it does not.
// Time-dependent curves (extension, ADR-034): the same area of the curve at one time. Some estimators (Kaplan-Meier, nearest
// neighbour, the static regression) need not give a monotone curve; the area is then the signed integral along the path of the
// points (a step back in the false positive rate counts negatively), so that the whole range gives the reported AUC.
// ------------------------------------------------------------------------------------------------
inline bool roc_partial(std::size_t m, const double* sens, const double* spec, int focus, double lo, double hi, double* out) {
  if (m < 2) return false;
  if (!(std::fabs(sens[0]) <= 1e-9 && std::fabs(sens[m - 1] - 1.0) <= 1e-9 && std::fabs(spec[0] - 1.0) <= 1e-9 && std::fabs(spec[m - 1]) <= 1e-9))
    return false;
  // a limit at an end of the range is open: an estimator that is not monotone can leave [0, 1] locally, and that part of the
  // path belongs to the whole area
  const double inf = std::numeric_limits<double>::infinity();
  const double a = 1.0 - hi, b = 1.0 - lo, from = hi >= 1.0 ? -inf : a, to = lo <= 0.0 ? inf : b;
  auto x = [&](std::size_t k) { return focus == 0 ? 1.0 - spec[k] : 1.0 - sens[m - 1 - k]; };
  auto y = [&](std::size_t k) { return focus == 0 ? sens[k] : spec[m - 1 - k]; };
  double area = 0.0;
  for (std::size_t k = 1; k < m; ++k) {
    const double x0 = x(k - 1), x1 = x(k), l = std::max(std::min(x0, x1), from), r = std::min(std::max(x0, x1), to);
    if (!(r > l) || x1 == x0) continue;
    const double slope = (y(k) - y(k - 1)) / (x1 - x0);
    area += (x1 > x0 ? 1.0 : -1.0) * (r - l) * (y(k - 1) + slope * (0.5 * (l + r) - x0));
  }
  const double largest = b - a, smallest = (b - a) * (a + b) / 2.0;
  out[0] = area;
  out[1] = 0.5 * (1.0 + (area - smallest) / (largest - smallest));
  return true;
}

// ------------------------------------------------------------------------------------------------
// Time-dependent ROC curve at t with cumulative cases (event of interest by t) and dynamic controls.
// Points are listed from the highest threshold down: first (sens 0, spec 1, threshold +infinity), then one point per distinct
//   predictor value c, "positive" meaning predictor >= c.
// Estimator 0, inverse probability of censoring weighting:
//   sens and spec: Blanche, Dartigues & Jacqmin-Gadda (2013), Stat Med 32:5381-5397, eq. (5), eq. (6) (controls event-free at t,
//   "event_free") and eq. (7) (controls: every subject who is not a case, competing events included);
//   PPV and NPV: Uno, Cai, Tian & Wei (2007), JASA 102:527-537, eq. (4.1) and (4.2) (with competing events: cases are the events of
//   interest, the controls of the chosen definition; EXTENSION of (4.2), project rule 10(c)).
// Estimator 1, Kaplan-Meier and Bayes' theorem (one event type): Heagerty, Lumley & Pepe (2000), Biometrics 56:337-344, sec. 2.2;
//   PPV(c) = 1 - S(t | X >= c), NPV(c) = S(t | X < c): Zheng, Cai, Pepe & Levy (2008), JASA 103:362-368, sec. 2.2. The curve of
//   this estimator need not be monotone (Heagerty et al. 2000, sec. 2.2) and is returned as computed.
// Estimator 2, nearest neighbour (one event type): Heagerty, Lumley & Pepe (2000), sec. 2.3, eq. (1) and (2), with the 0/1 kernel of
//   Akritas (1994) K(X_j, X_i) = 1{-span < F(X_i) - F(X_j) < span}, F the empirical distribution function of the predictor;
//   PPV and NPV from the same bivariate estimate S(c, t) (Zheng et al. 2008, eq. (2.2)).
// Case weights: EXTENSION (project rule 10(c)); every count is replaced by the sum of the weights (the data set in which subject i
//   is repeated w_i times).
// ------------------------------------------------------------------------------------------------
struct CdRocCurve {
  std::vector<double> thr, sens, spec, ppv, npv;
  void add(double c, double se, double sp, double pp, double np) {
    thr.push_back(c); sens.push_back(se); spec.push_back(sp); ppv.push_back(pp); npv.push_back(np);
  }
};

// area under the curve by the trapezoidal rule (ties count one half; Blanche et al. 2013, sec. 3.5)
inline double roc_area(const CdRocCurve& c) {
  if (c.thr.size() < 2) return std::numeric_limits<double>::quiet_NaN();
  double a = 0.0;
  for (std::size_t k = 1; k < c.thr.size(); ++k) a += (c.spec[k - 1] - c.spec[k]) * (c.sens[k] + c.sens[k - 1]) / 2.0;
  return a;
}

// estimator 0; wext: censoring weights of every subject at t (null: marginal Kaplan-Meier). Empty without a case or a control.
inline CdRocCurve roc_cd_ipcw(const std::vector<double>& time, const std::vector<int>& cause, int interest, const double* pred,
                              double t, bool event_free, const std::vector<double>* wext, const std::vector<double>* uw,
                              const std::vector<std::size_t>* by_pred = nullptr) {
  // by_pred (null: found here): the subjects in order of pred, for callers with several times
  const std::size_t n = time.size();
  std::vector<double> w = wext ? *wext : ipcw_weights(time, cause, t, uw);
  if (uw) for (std::size_t i = 0; i < n; ++i) w[i] *= (*uw)[i];
  std::vector<int> kind(n, 0);                          // 1 case, 2 control, 0 neither
  double wcase = 0.0, wctrl = 0.0, total = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    total += uw ? (*uw)[i] : 1.0;
    if (!(w[i] > 0.0)) continue;
    const bool by_t = time[i] <= t;
    if (by_t && cause[i] == interest) { kind[i] = 1; wcase += w[i]; }
    else if (!(by_t && event_free)) { kind[i] = 2; wctrl += w[i]; }
  }
  CdRocCurve out;
  if (!(wcase > 0.0) || !(wctrl > 0.0)) return out;
  std::vector<std::size_t> ord(n);
  if (by_pred) std::reverse_copy(by_pred->begin(), by_pred->end(), ord.begin());
  else { std::iota(ord.begin(), ord.end(), std::size_t(0)); stable_order_down(ord, pred); }
  const double nan = std::numeric_limits<double>::quiet_NaN();
  // predictive values: weighted true positives over weighted positives, weighted true negatives over weighted negatives (inverse probability
  // of censoring weights; Uno, Cai, Tian & Wei 2007, weighting estimator); both lie in [0, 1] and equal Bayes' rule with the prevalence wcase / (wcase + wctrl)
  out.add(std::numeric_limits<double>::infinity(), 0.0, 1.0, nan, wctrl / (wctrl + wcase));
  double cs = 0.0, ck = 0.0;
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    bool listed = false;
    for (; j < n && pred[ord[j]] == pred[ord[i]]; ++j) {
      const std::size_t k = ord[j];
      if (kind[k] == 1) { cs += w[k]; listed = true; } else if (kind[k] == 2) { ck += w[k]; listed = true; }
    }
    if (listed) {
      const double tn = std::fmax(0.0, wctrl - ck), fn = std::fmax(0.0, wcase - cs);   // rounding may leave a tiny negative remainder
      const double se = fn > wcase * 1e-12 ? cs / wcase : 1.0, sp = tn > wctrl * 1e-12 ? 1.0 - ck / wctrl : 0.0;     // exact at the ends of the curve
      out.add(pred[ord[i]], se, sp, cs + ck > 0.0 ? cs / (cs + ck) : nan, tn + fn > total * 1e-12 ? tn / (tn + fn) : nan);
    }
    i = j;
  }
  return out;
}

// event counts of a group on the distinct event times up to t, for Kaplan-Meier estimates of changing groups
struct KmGroup {
  std::vector<double> d, leave;   // events at event time k; subjects whose follow-up ends in [time k, time k+1)
  double total = 0.0;
  explicit KmGroup(std::size_t K) : d(K, 0.0), leave(K + 1, 0.0) {}
  // slot: number of event times <= the subject's time; ev: the subject has an event at event time slot - 1
  void add(std::size_t slot, bool ev, double w) {
    total += w; leave[slot] += w;
    if (ev) d[slot - 1] += w;
  }
  double surv() const {           // product-limit estimate at t (1 for an empty group)
    double S = 1.0, risk = total - leave[0];
    const double eps = total * 1e-12;   // rounding left by removing subjects with fractional weights
    for (std::size_t k = 0; k < d.size(); ++k) {
      if (risk > eps && d[k] > eps) S *= 1.0 - std::fmin(1.0, d[k] / risk);
      risk -= leave[k + 1];
    }
    return S;
  }
};

struct KmSlots {
  std::size_t K = 0;
  std::vector<std::size_t> slot;
  std::vector<char> ev;
  KmSlots(const std::vector<double>& time, const std::vector<int>& cause, int interest, double t) {
    const std::size_t n = time.size();
    std::vector<double> T;
    for (std::size_t i = 0; i < n; ++i) if (cause[i] == interest && time[i] <= t) T.push_back(time[i]);
    std::sort(T.begin(), T.end());
    T.erase(std::unique(T.begin(), T.end()), T.end());
    K = T.size();
    slot.resize(n); ev.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
      slot[i] = static_cast<std::size_t>(std::upper_bound(T.begin(), T.end(), time[i]) - T.begin());
      ev[i] = cause[i] == interest && time[i] <= t;
    }
  }
};

// estimators 1 (Kaplan-Meier) and 2 (nearest neighbour, span); one event type. Empty without an event by t or without a survivor.
inline CdRocCurve roc_cd_surv(const std::vector<double>& time, const std::vector<int>& cause, int interest, const double* pred,
                              double t, int estimator, double span, const std::vector<double>* uw) {
  const std::size_t n = time.size();
  CdRocCurve out;
  std::vector<std::size_t> ord;                          // positive weight, predictor descending
  for (std::size_t i = 0; i < n; ++i) if (!uw || (*uw)[i] > 0.0) ord.push_back(i);
  stable_order_down(ord, pred);
  const std::size_t N = ord.size();
  auto u = [&](std::size_t i) { return uw ? (*uw)[i] : 1.0; };
  const KmSlots s(time, cause, interest, t);
  KmGroup all(s.K);
  for (std::size_t i : ord) all.add(s.slot[i], s.ev[i] != 0, u(i));
  const double W = all.total, S = all.surv(), nan = std::numeric_limits<double>::quiet_NaN();
  // blocks of equal predictor values, highest first
  std::vector<std::size_t> start;
  std::vector<double> bw;
  for (std::size_t i = 0; i < N;) {
    std::size_t j = i;
    double b = 0.0;
    for (; j < N && pred[ord[j]] == pred[ord[i]]; ++j) b += u(ord[j]);
    start.push_back(i); bw.push_back(b);
    i = j;
  }
  start.push_back(N);
  const std::size_t B = bw.size();
  if (estimator == 1) {
    if (!(S < 1.0) || !(S > 0.0)) return out;
    // S(t | X < c) is computed from the lowest block upwards, S(t | X >= c) from the highest downwards
    std::vector<double> Sneg(B + 1, 1.0);
    KmGroup low(s.K);
    for (std::size_t b = B; b-- > 0;) {
      Sneg[b] = low.surv();                              // the blocks below block b
      for (std::size_t q = start[b]; q < start[b + 1]; ++q) low.add(s.slot[ord[q]], s.ev[ord[q]] != 0, u(ord[q]));
    }
    out.add(std::numeric_limits<double>::infinity(), 0.0, 1.0, nan, S);
    KmGroup high(s.K);
    double pos = 0.0;
    for (std::size_t b = 0; b < B; ++b) {
      for (std::size_t q = start[b]; q < start[b + 1]; ++q) high.add(s.slot[ord[q]], s.ev[ord[q]] != 0, u(ord[q]));
      pos += bw[b];
      const double Sp = high.surv(), p = b + 1 == B ? 1.0 : pos / W;
      const double sens = (1.0 - Sp) * p / (1.0 - S), spec = b + 1 == B ? 0.0 : Sneg[b] * (1.0 - p) / S;
      out.add(pred[ord[start[b]]], sens, spec, 1.0 - Sp, b + 1 == B ? nan : Sneg[b]);
    }
    return out;
  }
  // nearest neighbour: F(x of block b) = (weight of the blocks b .. B-1) / W; block v is a neighbour of block b when
  // |F_v - F_b| < span (a relative tolerance of 1e-12 makes the strict inequality independent of rounding)
  std::vector<double> C(B, 0.0);
  { double a = 0.0; for (std::size_t b = B; b-- > 0;) { a += bw[b]; C[b] = a; } }
  const double h = span * W * (1.0 - 1e-12);
  std::vector<double> Sx(B, 1.0);
  KmGroup win(s.K);
  std::size_t first = 0, last = 0;                        // the window holds the blocks first .. last - 1
  for (std::size_t b = 0; b < B; ++b) {
    while (last < B && (last <= b || C[b] - C[last] < h)) {
      for (std::size_t q = start[last]; q < start[last + 1]; ++q) win.add(s.slot[ord[q]], s.ev[ord[q]] != 0, u(ord[q]));
      ++last;
    }
    while (first < b && !(C[first] - C[b] < h)) {
      for (std::size_t q = start[first]; q < start[first + 1]; ++q) win.add(s.slot[ord[q]], s.ev[ord[q]] != 0, -u(ord[q]));
      ++first;
    }
    Sx[b] = win.surv();
  }
  double St = 0.0;
  for (std::size_t b = 0; b < B; ++b) St += bw[b] * Sx[b];
  St /= W;
  if (!(St < 1.0) || !(St > 0.0)) return out;
  out.add(std::numeric_limits<double>::infinity(), 0.0, 1.0, nan, St);
  double pos = 0.0, Sc = 0.0;
  for (std::size_t b = 0; b < B; ++b) {
    pos += bw[b]; Sc += bw[b] * Sx[b] / W;
    const bool end = b + 1 == B;
    const double p = end ? 1.0 : pos / W, S_c = end ? St : Sc;
    out.add(pred[ord[start[b]]], (p - S_c) / (1.0 - St), end ? 0.0 : 1.0 - S_c / St, (p - S_c) / p,
            end ? nan : (St - S_c) / (1.0 - p));
  }
  return out;
}

// ------------------------------------------------------------------------------------------------
// Time-dependent ROC curve at t with incident cases (event at t) and dynamic controls (event-free beyond t).
// Source: Heagerty & Zheng (2005), Biometrics 61:92-105. With the marker M, the coefficient gamma(t) of the hazard model
//   lambda(t | M) = lambda0(t) exp(M gamma(t)) and the risk set R(t) = {entry < t <= time}:
//   TP(c, t) = sum_{k in R(t)} 1(M_k > c) exp(M_k gamma(t)) / sum_{k in R(t)} exp(M_k gamma(t))   (sec. 3.1-3.2, eq. (1), (3));
//   FP(c, t) = proportion of M_k > c in the control set, R(t) without the subjects who have an event at t (sec. 3.1, eq. (2)).
// Competing risks: Saha & Heagerty (2010), Biometrics 66:999-1011, sec. 4.3.2, eq. (3), (4): gamma(t) from the cause-specific
//   hazard of the cause of interest (other causes censored); the controls are free of every cause.
// The coefficient: method 0, constant gamma of the Cox model of the marker (sec. 3.1); method 1, local linear smooth of the
//   scaled Schoenfeld residuals (sec. 3.2; Grambsch & Therneau 1994) with the Epanechnikov kernel, bandwidth at t the distance
//   to the round(span * d)-th nearest of the d event times (R package risksetROC, R/SchoenSmooth.R); method 2, locally weighted
//   maximum partial likelihood, local linear (sec. 3.2, the estimator of Cai & Sun 2003), Epanechnikov kernel with separate
//   left and right nearest-neighbour bandwidths round(span * u / 2) of the u distinct event times (R package risksetROC,
//   R/llCoxReg.R). The curve is read on the marker itself (TP = P(M > c)), so a negative gamma(t) gives an AUC below 0.5.
// Case weights and delayed entry: every count is a sum of weights over the risk set (weights: EXTENSION, project rule 10(c)).
// Concordance C(tau) = sum_{t_j <= tau} AUC(t_j) w_j / sum w_j, w_j = 2 {S(t_{j-1}) - S(t_j)} S(t_j), S the Kaplan-Meier
//   estimator: sec. 2.4 and 3.3, weights rescaled to sum to one as in R/IntegrateAUC.R of risksetROC; one event type only.
// ------------------------------------------------------------------------------------------------
struct IdRocData {
  std::size_t n;
  const double* entry;                 // may be null
  const double* time;
  const int* cause;
  int interest;
  const double* x;                     // marker
  const double* w;                     // case weights, may be null
  double wt(std::size_t i) const { return w ? w[i] : 1.0; }
  bool at_risk(std::size_t i, double t) const { return time[i] >= t && (!entry || entry[i] < t) && wt(i) > 0.0; }
};

// incident curve at t for a coefficient g; ord: subjects by decreasing marker. Empty without a case set or a control set.
inline CdRocCurve roc_id_curve(const IdRocData& d, const std::vector<std::size_t>& ord, double t, double g) {
  CdRocCurve out;
  if (!std::isfinite(g)) return out;
  double mx = -std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < d.n; ++i) if (d.at_risk(i, t)) mx = std::fmax(mx, g * d.x[i]);
  double wcase = 0.0, wctrl = 0.0;
  auto control = [&](std::size_t i) { return !(d.time[i] == t && d.cause[i] > 0); };
  for (std::size_t i = 0; i < d.n; ++i) {
    if (!d.at_risk(i, t)) continue;
    wcase += d.wt(i) * std::exp(g * d.x[i] - mx);
    if (control(i)) wctrl += d.wt(i);
  }
  if (!(wcase > 0.0) || !(wctrl > 0.0)) return out;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  out.add(std::numeric_limits<double>::infinity(), 0.0, 1.0, nan, nan);
  double cs = 0.0, ck = 0.0;
  for (std::size_t q = 0; q < d.n;) {
    std::size_t r = q;
    bool listed = false;
    for (; r < d.n && d.x[ord[r]] == d.x[ord[q]]; ++r) {
      const std::size_t i = ord[r];
      if (!d.at_risk(i, t)) continue;
      listed = true;
      cs += d.wt(i) * std::exp(g * d.x[i] - mx);
      if (control(i)) ck += d.wt(i);
    }
    if (listed) out.add(d.x[ord[q]], cs / wcase, 1.0 - ck / wctrl, nan, nan);
    q = r;
  }
  return out;
}

// local linear smooth at t of y observed at the event times ev (sorted, with multiplicity). NaN when the window is empty.
inline double roc_id_smooth(const std::vector<double>& ev, const std::vector<double>& y, const std::vector<double>& yw, double t,
                            double span) {
  const std::size_t n = ev.size();
  const std::size_t nd = static_cast<std::size_t>(std::nearbyint(span * static_cast<double>(n)));
  std::vector<double> a(n);
  for (std::size_t i = 0; i < n; ++i) a[i] = std::fabs(ev[i] - t);
  std::nth_element(a.begin(), a.begin() + static_cast<std::ptrdiff_t>(nd - 1), a.end());
  const double h = a[nd - 1];
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, t0 = 0.0, t1 = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double dt = ev[i] - t;
    double k = 0.0;
    if (h > 0.0) { const double u = dt / h; if (std::fabs(u) <= 1.0) k = 0.75 * (1.0 - u * u); }
    else if (dt == 0.0) k = 0.75;
    k *= yw[i];
    s0 += k; s1 += k * dt; s2 += k * dt * dt; t0 += k * y[i]; t1 += k * dt * y[i];
  }
  if (!(s0 > 0.0)) return std::numeric_limits<double>::quiet_NaN();
  const double det = s0 * s2 - s1 * s1;
  if (!(det > 1e-12 * s0 * s2)) return t0 / s0;   // one distinct time in the window: the local constant
  return (s2 * t0 - s1 * t1) / det;
}

// The data of roc_id_local(), prepared once for a marker: the subjects with a positive weight in the order of decreasing time, the markers measured from
// the middle of their range, and for every event time the number of subjects still under observation and the events.
struct IdLocalData {
  double half = 1.0;                                  // half of the range of the markers
  std::vector<double> ut;                             // distinct event times, ascending
  std::vector<double> z, w, entry;                    // by decreasing time (entry: empty without entry times)
  std::vector<double> ez, ew;                         // the same subjects by decreasing entry time
  std::vector<std::size_t> len, elen;                 // per event time s: the number with time >= s, and with entry >= s
  std::vector<double> dz, dw;                         // events of interest, by event time
  std::vector<std::size_t> dfrom;

  IdLocalData(const IdRocData& d, const std::vector<double>& times) : ut(times) {
    std::vector<std::size_t> ord;
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (std::size_t i = 0; i < d.n; ++i) if (d.wt(i) > 0.0) { ord.push_back(i); lo = std::fmin(lo, d.x[i]); hi = std::fmax(hi, d.x[i]); }
    if (ord.empty()) return;
    const double mid = lo + 0.5 * (hi - lo);
    if (hi > lo) half = 0.5 * (hi - lo);
    stable_order_down(ord, d.time);
    const std::size_t U = ut.size();
    len.assign(U, 0); dfrom.assign(U + 1, 0);
    std::size_t k = 0;
    for (std::size_t j = U; j-- > 0;) { while (k < ord.size() && d.time[ord[k]] >= ut[j]) ++k; len[j] = k; }
    for (std::size_t i : ord) { z.push_back(d.x[i] - mid); w.push_back(d.wt(i)); if (d.entry) entry.push_back(d.entry[i]); }
    for (std::size_t j = 0; j < U; ++j) {
      for (std::size_t q = len[j]; q-- > 0 && d.time[ord[q]] == ut[j];) if (d.cause[ord[q]] == d.interest) { dz.push_back(z[q]); dw.push_back(w[q]); }
      dfrom[j + 1] = dz.size();
    }
    if (!d.entry) return;
    stable_order_down(ord, d.entry);
    elen.assign(U, 0);
    k = 0;
    for (std::size_t j = U; j-- > 0;) { while (k < ord.size() && d.entry[ord[k]] >= ut[j]) ++k; elen[j] = k; }
    for (std::size_t i : ord) { ez.push_back(d.x[i] - mid); ew.push_back(d.wt(i)); }
  }
};

namespace roc_detail {
constexpr std::size_t kMoments = 20;                  // the powers 0 to 19 of the marker; exp(v) = sum v^k / k! up to k = 17, error 2e-16 for |v| <= 1

// adds r_i u_i^k, k = 0, ..., 19, over a block of subjects
inline void add_moments(const double* r, const double* u, std::size_t n, double* M) {
  for (std::size_t i = 0; i < n; ++i) {
    const double x = u[i], x2 = x * x, x4 = x2 * x2;
    double p[4] = {r[i], r[i] * x, r[i] * x2, r[i] * x2 * x};
    for (std::size_t k = 0; k < kMoments; k += 4)
      for (std::size_t c = 0; c < 4; ++c) { M[k + c] += p[c]; p[c] *= x4; }
  }
}
}  // namespace roc_detail

// Locally weighted partial likelihood at t (Efron ties). NaN without information or convergence.
// Numerical method: the coefficient at event time s is g = b0 + b1 (s - t), and the likelihood needs sum w exp(g x) x^k, k = 0, 1, 2, over the subjects at
// risk at s. For event times whose g differ little from a common value c (by at most 1 / max |x|) the sums are power series in g - c whose
// coefficients are the moments sum w exp(c x) x^k / k!. The sets of subjects under observation are nested, so that one pass over the subjects gives the
// moments of all these times; subjects who have not yet entered are subtracted. The remaining times are summed one by one.
inline double roc_id_local(const IdLocalData& d, double t, double span) {
  using roc_detail::kMoments;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::size_t U = d.ut.size();
  const std::size_t nd = static_cast<std::size_t>(std::nearbyint(span * static_cast<double>(U) / 2.0));
  const std::size_t nl = static_cast<std::size_t>(std::upper_bound(d.ut.begin(), d.ut.end(), t) - d.ut.begin());
  const std::size_t fr = static_cast<std::size_t>(std::lower_bound(d.ut.begin(), d.ut.end(), t) - d.ut.begin()), nr = U - fr;
  const double hl = nl == 0 ? 1e-6 : std::fmax(t - (nl > nd ? d.ut[nl - nd] : d.ut[0]), 1e-6);
  const double hr = nr == 0 ? 1e-6 : std::fmax((nr > nd ? d.ut[fr + nd - 1] : d.ut[U - 1]) - t, 1e-6);
  struct Term { std::size_t j; double s, k; };
  std::vector<Term> terms;                                                 // ascending in time
  for (std::size_t j = 0; j < U; ++j) {
    const double s = d.ut[j], u = (s - t) / (s <= t ? hl : hr);
    if (std::fabs(u) < 1.0) terms.push_back({j, s, 0.75 * (1.0 - u * u)});
  }
  if (terms.empty()) return nan;
  const bool slope = terms.size() > 1, entry = !d.entry.empty();
  const double H = d.half;
  struct Fit { double ll, g0, g1, h00, h01, h11; };
  struct Sums { double s0, s1, s2, mx; };                                  // of w exp(g z - mx) z^k
  std::vector<double> buf, r, u, er, eu;

  auto one_by_one = [&](const Term& q, double g) {
    const std::size_t n = d.len[q.j];
    buf.assign(d.w.begin(), d.w.begin() + static_cast<std::ptrdiff_t>(n));
    if (entry) for (std::size_t i = 0; i < n; ++i) if (!(d.entry[i] < q.s)) buf[i] = 0.0;
    double lo = 0.0, hi = 0.0;
    bool any = false;
    for (std::size_t i = 0; i < n; ++i) if (buf[i] > 0.0) { lo = any ? std::fmin(lo, d.z[i]) : d.z[i]; hi = any ? std::fmax(hi, d.z[i]) : d.z[i]; any = true; }
    Sums S{0.0, 0.0, 0.0, std::fmax(g * lo, g * hi)};
    for (std::size_t i = 0; i < n; ++i) buf[i] *= exp_nonpos(std::min(g * d.z[i] - S.mx, 0.0));
    for (std::size_t i = 0; i < n; ++i) { const double v = buf[i] * d.z[i]; S.s0 += buf[i]; S.s1 += v; S.s2 += v * d.z[i]; }
    return S;
  };
  auto eval = [&](double b0, double b1) {
    Fit f{0, 0, 0, 0, 0, 0};
    auto add = [&](const Term& q, double g, const Sums& S) {
      const double ds = q.s - t;
      double D0 = 0, D1 = 0, D2 = 0, dw = 0, dx = 0;
      const std::size_t a = d.dfrom[q.j], m = d.dfrom[q.j + 1] - a;
      for (std::size_t i = a; i < a + m; ++i) {
        const double v = d.dw[i] * std::exp(g * d.dz[i] - S.mx);
        D0 += v; D1 += v * d.dz[i]; D2 += v * d.dz[i] * d.dz[i];
        dw += d.dw[i]; dx += d.dw[i] * d.dz[i];
      }
      double ll = dx * g, uu = dx, v = 0.0;
      for (std::size_t j = 0; j < m; ++j) {
        const double part = static_cast<double>(j) / static_cast<double>(m), a0 = S.s0 - part * D0;
        const double e = (S.s1 - part * D1) / a0, wq = dw / static_cast<double>(m);
        ll -= wq * (S.mx + std::log(a0));
        uu -= wq * e;
        v += wq * ((S.s2 - part * D2) / a0 - e * e);
      }
      f.ll += q.k * ll; f.g0 += q.k * uu; f.g1 += q.k * uu * ds;
      f.h00 += q.k * v; f.h01 += q.k * v * ds; f.h11 += q.k * v * ds * ds;
    };
    auto coef = [&](const Term& q) { return b0 + b1 * (q.s - t); };
    for (std::size_t a = 0; a < terms.size();) {
      std::size_t b = a + 1;
      const double ga = coef(terms[a]);
      while (b < terms.size() && std::fabs(coef(terms[b]) - ga) * H <= 2.0) ++b;
      const double c = 0.5 * (ga + coef(terms[b - 1])), mx = std::fabs(c) * H;
      if (b - a < 6 || !(mx < 300.0)) {
        for (; a < b; ++a) add(terms[a], coef(terms[a]), one_by_one(terms[a], coef(terms[a])));
        continue;
      }
      auto prepare = [&](const std::vector<double>& z, const std::vector<double>& w, std::size_t n, std::vector<double>& rr, std::vector<double>& uu) {
        rr.resize(n); uu.resize(n);
        for (std::size_t i = 0; i < n; ++i) rr[i] = w[i] * exp_nonpos(std::min(c * z[i] - mx, 0.0));
        for (std::size_t i = 0; i < n; ++i) uu[i] = z[i] / H;
      };
      prepare(d.z, d.w, d.len[terms[a].j], r, u);
      if (entry) prepare(d.ez, d.ew, d.elen[terms[a].j], er, eu);
      double M[kMoments] = {0.0}, E[kMoments] = {0.0};
      std::size_t have = 0, ehave = 0;
      for (std::size_t q = b; q-- > a;) {                                  // from the last time, with the fewest subjects, to the first
        const Term& T = terms[q];
        const double g = coef(T);
        roc_detail::add_moments(&r[0] + have, &u[0] + have, d.len[T.j] - have, M);
        have = d.len[T.j];
        if (entry && d.elen[T.j] > ehave) { roc_detail::add_moments(&er[0] + ehave, &eu[0] + ehave, d.elen[T.j] - ehave, E); ehave = d.elen[T.j]; }
        if (E[0] > 0.0 && !(M[0] - E[0] > 1e-3 * M[0])) { add(T, g, one_by_one(T, g)); continue; }      // few of them have entered: digits would be lost
        const double v = (g - c) * H;
        Sums S{0.0, 0.0, 0.0, mx};
        for (std::size_t k = kMoments - 2; k-- > 0;) {                     // Horner's scheme for the sums of v^k / k! times the moment
          const double h = v / static_cast<double>(k + 1);
          S.s0 = (M[k] - E[k]) + h * S.s0; S.s1 = (M[k + 1] - E[k + 1]) + h * S.s1; S.s2 = (M[k + 2] - E[k + 2]) + h * S.s2;
        }
        S.s1 *= H; S.s2 *= H * H;
        add(T, g, S);
      }
      a = b;
    }
    return f;
  };
  double b0 = 0.0, b1 = 0.0;
  Fit cur = eval(b0, b1);
  for (int it = 0; it < 50; ++it) {
    const double det = cur.h00 * cur.h11 - cur.h01 * cur.h01;
    double s0, s1 = 0.0;
    if (slope && det > 1e-10 * cur.h00 * cur.h11) {
      s0 = (cur.h11 * cur.g0 - cur.h01 * cur.g1) / det;
      s1 = (cur.h00 * cur.g1 - cur.h01 * cur.g0) / det;
    } else {
      if (!(cur.h00 > 0.0)) return nan;
      s0 = cur.g0 / cur.h00;
    }
    if (s0 * cur.g0 + s1 * cur.g1 < 1e-11 * (std::fabs(cur.ll) + 1.0)) return b0 + s0;
    Fit nxt = eval(b0 + s0, b1 + s1);
    for (int h = 0; h < 30 && !(nxt.ll >= cur.ll - 1e-12 * std::fabs(cur.ll)); ++h) {
      s0 /= 2.0; s1 /= 2.0;
      nxt = eval(b0 + s0, b1 + s1);
    }
    b0 += s0; b1 += s1; cur = nxt;
  }
  return nan;
}

// Kaplan-Meier concordance weights 2 f(t) S(t) at the distinct event times ut (one event type), up to a constant factor
inline std::vector<double> roc_id_weights(const IdRocData& d, const std::vector<double>& ut) {
  std::vector<double> out(ut.size(), 0.0);
  double S = 1.0;
  for (std::size_t j = 0; j < ut.size(); ++j) {
    double Y = 0.0, D = 0.0;
    for (std::size_t i = 0; i < d.n; ++i) {
      if (!d.at_risk(i, ut[j])) continue;
      Y += d.wt(i);
      if (d.time[i] == ut[j] && d.cause[i] == d.interest) D += d.wt(i);
    }
    const double prev = S;
    if (Y > 0.0) S *= 1.0 - D / Y;
    out[j] = 2.0 * (prev - S) * S;
  }
  return out;
}

// ------------------------------------------------------------------------------------------------
// ---- incident cases and static controls (binary regression of the ROC curve) --------------------------------------------
// Cai, Pepe, Lumley, Zheng and Jenny (2003), UW Biostatistics Working Paper 188, here without
// covariates and with one marker value per subject:
//   model (3)  TPR_t(y) = P(Y >= y | T = t) = g(alpha' eta(t) + h(y)),  t <= tau;  h(.) unspecified, eta a basis of t;
//   model (4)  FPR(y)   = P(Y >= y | T > tau) = f(y), unspecified;
//   eq. (6)-(7) with rho = 0 (subjects with known status only) give the first solution, with which the weights of
//   eq. (8)-(9) are evaluated (sec. 3.3); there a subject censored at x <= tau enters with
//   p(y) = {sum over the jumps u of the Kaplan-Meier estimator in (x, tau] of TPR_u(y) dF(u) + S(tau) f(y)} / S(x)
// (sec. 3.3) and weight rho. The measure v(y) of eq. (7) and (9) is the empirical distribution of the marker on [l, u],
// taken as the quantiles trim and 1 - trim. The link of model (4) cancels from the estimating equations, so f is the
// unknown itself. Case weights multiply every count (an extension).
struct StaticRocFit {
  bool ok = false;
  std::vector<double> thr;    // distinct marker values, decreasing
  std::vector<double> h, f;   // h: intercept of model (3) in the standardised basis (+-inf: TPR 1 or 0 at every time)
  std::vector<double> alpha;  // coefficients in the standardised basis (NaN: no threshold carries information on them)
  double mu = 0.0, sd = 1.0;  // standardisation of z = log t or t
  std::vector<double> ut;     // distinct event times up to tau
};

inline double roc_static_inv(int link, double l) {
  if (std::isinf(l)) return l > 0.0 ? 1.0 : 0.0;
  return link == 0 ? pnorm_std(l) : 1.0 / (1.0 + std::exp(-l));
}
inline double roc_static_dens(int link, double l) {
  if (std::isinf(l)) return 0.0;
  if (link == 0) return std::exp(-0.5 * l * l) / std::sqrt(2.0 * 3.14159265358979323846);
  const double g = 1.0 / (1.0 + std::exp(-l));
  return g * (1.0 - g);
}
// g(l) and g'(l) from the Taylor series of order 5 at the nearest point of a grid of step 1/256 on [-8, 8] (exact functions
// outside it). Probit: the derivatives of phi are Hermite polynomials times phi (Abramowitz & Stegun 1964, 26.2.28 and
// 26.2.31); logit: with y = g (1 - g), g' = y and every further derivative is a polynomial in g. Relative error below 1e-13.
struct LinkTable {
  static constexpr int step = 256, half = 8 * step;
  struct Point { double g, d[6]; };       // g and its derivatives 1 to 6, divided by the factorials used below
  int link;
  std::vector<Point> at0;
  explicit LinkTable(int link_) : link(link_), at0(2 * half + 1) {
    for (int i = 0; i <= 2 * half; ++i) {
      const double a = static_cast<double>(i - half) / step, a2 = a * a, g = roc_static_inv(link, a), y = roc_static_dens(link, a);
      const double s = std::tanh(-0.5 * a);             // 1 - 2 g
      Point& p = at0[static_cast<std::size_t>(i)];
      p.g = g; p.d[0] = y;
      p.d[1] = y * (link == 0 ? -a : s);
      p.d[2] = y * (link == 0 ? a2 - 1.0 : 1.0 - 6.0 * y) / 2.0;
      p.d[3] = y * (link == 0 ? a * (3.0 - a2) : s * (1.0 - 12.0 * y)) / 6.0;
      p.d[4] = y * (link == 0 ? a2 * (a2 - 6.0) + 3.0 : 1.0 + y * (120.0 * y - 30.0)) / 24.0;
      p.d[5] = y * (link == 0 ? -a * (a2 * (a2 - 10.0) + 15.0) : s * (1.0 + y * (360.0 * y - 60.0))) / 120.0;
    }
  }
  void at(double l, double& g, double& dg) const {
    if (!(std::fabs(l) < 7.99)) { g = roc_static_inv(link, l); dg = roc_static_dens(link, l); return; }
    const int i = static_cast<int>(l * step + half + 0.5);
    const Point& p = at0[static_cast<std::size_t>(i)];
    const double u = l - static_cast<double>(i - half) / step;
    g = p.g + u * (p.d[0] + u * (p.d[1] / 2.0 + u * (p.d[2] / 3.0 + u * (p.d[3] / 4.0 + u * p.d[4] / 5.0))));
    dg = p.d[0] + u * (p.d[1] + u * (p.d[2] + u * (p.d[3] + u * (p.d[4] + u * p.d[5]))));
  }
};

inline const LinkTable& link_table(int link) {
  static const LinkTable tables[2] = {LinkTable(0), LinkTable(1)};
  return tables[link];
}

// g'(l) / {g(l) (1 - g(l))}, the weight of a binary observation with an observed event time (1 for the logit link);
// g and dg are g(l) and g'(l), already computed (1 - g is recomputed where it would lose digits)
inline double roc_static_weight(int link, double l, double g, double dg) {
  if (link != 0) return 1.0;
  if (std::fabs(l) < 5.0) return dg / (g * (1.0 - g));
  const double c = std::fmax(-30.0, std::fmin(30.0, l));
  return roc_static_dens(0, c) / (pnorm_std(c) * pnorm_std(-c));
}

inline double roc_static_tpr(const StaticRocFit& fit, int link, int basis, double t, std::size_t j) {
  if (std::isinf(fit.h[j])) return fit.h[j] > 0.0 ? 1.0 : 0.0;
  const double z = ((basis == 0 ? std::log(t) : t) - fit.mu) / fit.sd;
  double l = fit.h[j], zk = 1.0;
  for (double a : fit.alpha) { zk *= z; if (std::isfinite(a)) l += a * zk; }
  return roc_static_inv(link, l);
}

// time, status (1 event), marker x, weights w (null: ones); degree of the polynomial basis q = 1, 2, 3
inline StaticRocFit roc_static_fit(std::size_t n, const double* time, const int* status, const double* x, const double* w,
                                   int link, int basis, std::size_t q, double rho, double trim, double tau) {
  StaticRocFit fit;
  auto wt = [&](std::size_t i) { return w ? w[i] : 1.0; };
  for (std::size_t i = 0; i < n; ++i) if (status[i] == 1 && time[i] <= tau && wt(i) > 0.0) fit.ut.push_back(time[i]);
  std::sort(fit.ut.begin(), fit.ut.end());
  fit.ut.erase(std::unique(fit.ut.begin(), fit.ut.end()), fit.ut.end());
  const std::size_t K = fit.ut.size();
  if (K == 0) return fit;
  // Kaplan-Meier estimator of the event time: S[m] after m jumps
  std::vector<double> D(K, 0.0), C(K + 1, 0.0), S(K + 1, 1.0), dF(K, 0.0), atrisk(K + 1, 0.0);
  std::vector<std::size_t> group(n, 0);
  std::vector<int> kind(n, 0);   // 1 case, 2 censored up to tau, 3 control
  double C0 = 0.0, W = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double wi = wt(i);
    if (!(wi > 0.0)) continue;
    W += wi;
    const std::size_t m = static_cast<std::size_t>(std::upper_bound(fit.ut.begin(), fit.ut.end(), time[i]) - fit.ut.begin());
    atrisk[m] += wi;               // at risk at the jumps 1..m
    if (time[i] > tau) { kind[i] = 3; C0 += wi; }
    else if (status[i] == 1) { kind[i] = 1; group[i] = m - 1; D[m - 1] += wi; }
    else { kind[i] = 2; group[i] = m; C[m] += wi; }
  }
  if (!(C0 > 0.0)) return fit;
  for (std::size_t k = K; k-- > 0;) atrisk[k] += atrisk[k + 1];
  for (std::size_t k = 0; k < K; ++k) {
    S[k + 1] = S[k] * (1.0 - D[k] / atrisk[k + 1]);
    dF[k] = S[k] - S[k + 1];
  }
  const double Stau = S[K];
  double Dtot = 0.0;
  for (double d : D) Dtot += d;
  // basis of the event time, standardised over the cases
  std::vector<double> z(K);
  for (std::size_t k = 0; k < K; ++k) z[k] = basis == 0 ? std::log(fit.ut[k]) : fit.ut[k];
  double mu = 0.0, ss = 0.0;
  for (std::size_t k = 0; k < K; ++k) mu += D[k] * z[k] / Dtot;
  for (std::size_t k = 0; k < K; ++k) ss += D[k] * (z[k] - mu) * (z[k] - mu) / Dtot;
  if (K <= q || !(ss > 0.0)) return fit;
  fit.mu = mu; fit.sd = std::sqrt(ss);
  std::vector<double> eta(K * q);
  for (std::size_t k = 0; k < K; ++k) {
    const double s = (z[k] - mu) / fit.sd;
    double p = 1.0;
    for (std::size_t a = 0; a < q; ++a) { p *= s; eta[k * q + a] = p; }
  }
  // thresholds, their counts and v(y)
  std::vector<std::size_t> ord;
  for (std::size_t i = 0; i < n; ++i) if (wt(i) > 0.0) ord.push_back(i);
  stable_order_down(ord, x);
  std::vector<std::size_t> first;   // position in ord of the first subject of each threshold
  std::vector<double> v;
  for (std::size_t p = 0; p < ord.size(); ++p) {
    if (p == 0 || x[ord[p]] != x[ord[p - 1]]) { first.push_back(p); fit.thr.push_back(x[ord[p]]); v.push_back(0.0); }
    v.back() += wt(ord[p]) / W;
  }
  first.push_back(ord.size());
  const std::size_t J = fit.thr.size();
  const double inf = std::numeric_limits<double>::infinity();
  fit.h.assign(J, 0.0); fit.f.assign(J, 0.0);
  std::vector<char> hfree(J, 0), ffree(J, 0), inside(J, 0);
  {
    double cases = 0.0, ctrl = 0.0, above = 0.0;
    std::size_t ncase = 0, nctrl = 0, total_case = 0, total_ctrl = 0;
    for (std::size_t i : ord) { if (kind[i] == 1) ++total_case; if (kind[i] == 3) ++total_ctrl; }
    for (std::size_t j = 0; j < J; ++j) {
      for (std::size_t p = first[j]; p < first[j + 1]; ++p) {
        const std::size_t i = ord[p];
        if (kind[i] == 1) { cases += wt(i); ++ncase; }
        if (kind[i] == 3) { ctrl += wt(i); ++nctrl; }
      }
      hfree[j] = ncase > 0 && ncase < total_case;
      fit.h[j] = ncase == 0 ? -inf : ncase == total_case ? inf : link == 0 ? qnorm_p(cases / Dtot) : std::log(cases / (Dtot - cases));
      ffree[j] = nctrl > 0 && nctrl < total_ctrl;
      fit.f[j] = nctrl == 0 ? 0.0 : nctrl == total_ctrl ? 1.0 : ctrl / C0;
      // [l, u]: marker values between the sample quantiles trim and 1 - trim
      const double below = 1.0 - above;          // share of the subjects with a marker value <= thr[j]
      above += v[j];
      inside[j] = below >= trim && 1.0 - above < 1.0 - trim;
    }
  }
  bool any = false, anyin = false;
  for (std::size_t j = 0; j < J; ++j) { any = any || hfree[j]; anyin = anyin || (hfree[j] && inside[j]); }
  if (any && !anyin) for (std::size_t j = 0; j < J; ++j) inside[j] = 1;
  fit.alpha.assign(q, any ? 0.0 : std::numeric_limits<double>::quiet_NaN());
  std::vector<double> alpha(q, 0.0);

  const LinkTable& table = link_table(link);
  struct Curve {   // g and g' at the jumps, and their sums over the jumps after m weighted by dF
    std::vector<double> l, g, dg, P, Q, R;
  };
  auto curve = [&](Curve& c, double h, const std::vector<double>& a) {
    c.l.assign(K, 0.0); c.g.assign(K, 0.0); c.dg.assign(K, 0.0); c.P.assign(K + 1, 0.0); c.Q.assign(K + 1, 0.0); c.R.assign((K + 1) * q, 0.0);
    for (std::size_t k = K; k-- > 0;) {
      double l = h;
      if (std::isfinite(h)) for (std::size_t s = 0; s < q; ++s) l += a[s] * eta[k * q + s];
      c.l[k] = l;
      table.at(l, c.g[k], c.dg[k]);
      c.P[k] = c.P[k + 1] + c.g[k] * dF[k]; c.Q[k] = c.Q[k + 1] + c.dg[k] * dF[k];
      for (std::size_t s = 0; s < q; ++s) c.R[k * q + s] = c.R[(k + 1) * q + s] + c.dg[k] * dF[k] * eta[k * q + s];
    }
  };

  // Newton iteration on (alpha, h(y), f(y)); the Jacobian is block-arrow, solved through the Schur complement of alpha.
  // Stage 1 (rho = 0): weights at the current values (Fisher scoring), f empirical. Stage 2: weights fixed at stage 1.
  std::vector<double> alpha0, h0, f0;
  auto solve = [&](bool second, bool slope) {
    std::vector<double> N(K, 0.0), M(K + 1, 0.0), A(q), Daa(q * q), Sm(q * q), rhs(q), da(q);
    std::vector<double> BiE(2 * J), BiC(2 * J * q);
    Curve c, c0;
    for (int it = 0; it < 200; ++it) {
      std::fill(N.begin(), N.end(), 0.0); std::fill(M.begin(), M.end(), 0.0);
      std::fill(A.begin(), A.end(), 0.0); std::fill(Daa.begin(), Daa.end(), 0.0);
      std::fill(Sm.begin(), Sm.end(), 0.0); std::fill(rhs.begin(), rhs.end(), 0.0);
      std::fill(BiE.begin(), BiE.end(), 0.0); std::fill(BiC.begin(), BiC.end(), 0.0);
      double N0 = 0.0;
      for (std::size_t j = 0; j < J; ++j) {
        for (std::size_t p = first[j]; p < first[j + 1]; ++p) {
          const std::size_t i = ord[p];
          if (kind[i] == 1) N[group[i]] += wt(i);
          else if (kind[i] == 2) M[group[i]] += wt(i);
          else N0 += wt(i);
        }
        const bool uh = hfree[j] != 0, uf = second && ffree[j] != 0;
        if (!uh && !uf) continue;
        const bool ua = slope && uh && inside[j];
        curve(c, fit.h[j], alpha);
        if (second) curve(c0, h0[j], alpha0);
        const Curve& cw = second ? c0 : c;
        double E[2] = {0.0, 0.0}, B[4] = {0.0, 0.0, 0.0, 0.0}, Rx[2 * 3] = {0.0}, Cm[2 * 3] = {0.0};
        const double vj = v[j];
        if (uh) for (std::size_t k = 0; k < K; ++k) {
          if (!(D[k] > 0.0)) continue;
          const double a = roc_static_weight(link, cw.l[k], cw.g[k], cw.dg[k]), res = a * (N[k] - D[k] * c.g[k]), d = a * D[k] * c.dg[k];
          E[0] += res; B[0] -= d;
          for (std::size_t s = 0; s < q; ++s) {
            Cm[s] -= d * eta[k * q + s];
            if (ua) {
              A[s] += vj * res * eta[k * q + s];
              Rx[2 * s] -= vj * d * eta[k * q + s];
              for (std::size_t r = 0; r < q; ++r) Daa[s * q + r] -= vj * d * eta[k * q + s] * eta[k * q + r];
            }
          }
        }
        if (second) {
          const double fw = f0[j];
          if (uf) { const double s0 = 1.0 / (fw * (1.0 - fw)); E[1] += s0 * (N0 - C0 * fit.f[j]); B[3] -= s0 * C0; }
          for (std::size_t m = 0; m <= K; ++m) {
            if (!(C[m] > 0.0)) continue;
            const double sm = S[m], p = (c.P[m] + Stau * fit.f[j]) / sm, pw = (cw.P[m] + Stau * fw) / sm;
            const double var = pw * (1.0 - pw);
            if (!(var > 1e-300)) continue;
            const double bh = rho * cw.Q[m] / sm / var, bf = rho * Stau / sm / var, res = M[m] - C[m] * p;
            const double dph = c.Q[m] / sm, dpf = Stau / sm;
            E[0] += bh * res; B[0] -= bh * C[m] * dph; B[1] -= bh * C[m] * dpf;
            E[1] += bf * res; B[2] -= bf * C[m] * dph; B[3] -= bf * C[m] * dpf;
            for (std::size_t s = 0; s < q; ++s) {
              const double dpa = c.R[m * q + s] / sm, ba = rho * cw.R[m * q + s] / sm / var;
              Cm[s] -= bh * C[m] * dpa;
              Cm[3 + s] -= bf * C[m] * dpa;
              if (ua) {
                A[s] += vj * ba * res;
                Rx[2 * s] -= vj * ba * C[m] * dph;
                Rx[2 * s + 1] -= vj * ba * C[m] * dpf;
                for (std::size_t r = 0; r < q; ++r) Daa[s * q + r] -= vj * ba * C[m] * c.R[m * q + r] / sm;
              }
            }
          }
        }
        if (!uh) { E[0] = 0.0; B[0] = 1.0; B[1] = B[2] = 0.0; for (std::size_t s = 0; s < q; ++s) Cm[s] = 0.0; }
        if (!uf) { E[1] = 0.0; B[3] = 1.0; B[1] = B[2] = 0.0; for (std::size_t s = 0; s < q; ++s) Cm[3 + s] = 0.0; }
        const double det = B[0] * B[3] - B[1] * B[2];
        if (!(std::fabs(det) > 0.0) || !std::isfinite(det)) return false;
        const double i00 = B[3] / det, i01 = -B[1] / det, i10 = -B[2] / det, i11 = B[0] / det;
        BiE[2 * j] = i00 * E[0] + i01 * E[1];
        BiE[2 * j + 1] = i10 * E[0] + i11 * E[1];
        for (std::size_t s = 0; s < q; ++s) {
          BiC[2 * j * q + s] = i00 * Cm[s] + i01 * Cm[3 + s];
          BiC[(2 * j + 1) * q + s] = i10 * Cm[s] + i11 * Cm[3 + s];
        }
        if (ua) for (std::size_t s = 0; s < q; ++s) {
          rhs[s] += Rx[2 * s] * BiE[2 * j] + Rx[2 * s + 1] * BiE[2 * j + 1];
          for (std::size_t r = 0; r < q; ++r) Sm[s * q + r] -= Rx[2 * s] * BiC[2 * j * q + r] + Rx[2 * s + 1] * BiC[(2 * j + 1) * q + r];
        }
      }
      double step = 0.0;
      std::fill(da.begin(), da.end(), 0.0);
      if (slope) {
        for (std::size_t s = 0; s < q; ++s) { da[s] = rhs[s] - A[s]; for (std::size_t r = 0; r < q; ++r) Sm[s * q + r] += Daa[s * q + r]; }
        if (!lu_solve(q, Sm, da, 1)) return false;
        for (double d : da) { if (!std::isfinite(d)) return false; step = std::fmax(step, std::fabs(d)); }
      }
      std::vector<double> dh(J, 0.0), df(J, 0.0);
      for (std::size_t j = 0; j < J; ++j) {
        dh[j] = -BiE[2 * j]; df[j] = -BiE[2 * j + 1];
        for (std::size_t s = 0; s < q; ++s) { dh[j] -= BiC[2 * j * q + s] * da[s]; df[j] -= BiC[(2 * j + 1) * q + s] * da[s]; }
        if (!std::isfinite(dh[j]) || !std::isfinite(df[j])) return false;
        step = std::fmax(step, std::fabs(dh[j]));
      }
      const double lam = step > 2.0 ? 2.0 / step : 1.0;
      for (std::size_t s = 0; s < q; ++s) alpha[s] += lam * da[s];
      for (std::size_t j = 0; j < J; ++j) {
        if (hfree[j]) fit.h[j] += lam * dh[j];
        if (second && ffree[j]) {
          const double next = fit.f[j] + lam * df[j];
          step = std::fmax(step, std::fabs(df[j]));
          fit.f[j] = next <= 0.0 ? fit.f[j] / 2.0 : next >= 1.0 ? (fit.f[j] + 1.0) / 2.0 : next;
        }
      }
      for (double a : alpha) if (std::fabs(a) > 1e3) return false;   // the estimate does not exist (separation in time)
      if (step < 1e-9) return true;
    }
    return false;
  };

  if (!solve(false, any)) return fit;
  if (rho > 0.0) {
    double cens = 0.0;
    for (double c : C) cens += c;
    if (cens > 0.0) {
      alpha0 = alpha; h0 = fit.h; f0 = fit.f;
      if (!solve(true, any)) return fit;
    }
  }
  if (any) fit.alpha = alpha;
  fit.ok = true;
  return fit;
}

// Covariance matrix of the AUCs of M predictors from their influence functions (Blanche et al. 2013, sec. 3.2, eq. (11); paired
// difference, eq. (12)); divisor and cluster sums as in assess_detail::se_if with sd_type (clusters: extension).
// IF: M vectors of length n (an empty vector: no influence function). cov[r * M + s].
// ------------------------------------------------------------------------------------------------
inline void roc_if_cov(const std::vector<std::vector<double>>& IF, const int* cluster, double* cov) {
  const std::size_t M = IF.size();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<std::vector<double>> U(M);
  double G = 0.0, nn = 0.0;
  for (std::size_t r = 0; r < M; ++r) {
    const std::size_t n = IF[r].size();
    if (n == 0) continue;
    double mean = 0.0;
    for (double v : IF[r]) mean += v;
    mean /= static_cast<double>(n);
    nn = static_cast<double>(n);
    if (cluster) {
      int mx = 0;
      for (std::size_t i = 0; i < n; ++i) mx = std::max(mx, cluster[i]);
      U[r].assign(static_cast<std::size_t>(mx) + 1, 0.0);
      std::vector<char> used(U[r].size(), 0);
      for (std::size_t i = 0; i < n; ++i) { U[r][static_cast<std::size_t>(cluster[i])] += IF[r][i] - mean; used[static_cast<std::size_t>(cluster[i])] = 1; }
      G = 0.0;
      for (char f : used) G += f ? 1.0 : 0.0;
    } else {
      U[r].resize(n);
      for (std::size_t i = 0; i < n; ++i) U[r][i] = IF[r][i] - mean;
      G = static_cast<double>(n);
    }
  }
  for (std::size_t r = 0; r < M; ++r)
    for (std::size_t s = 0; s < M; ++s) {
      if (U[r].empty() || U[s].empty() || !(G >= 2.0)) { cov[r * M + s] = nan; continue; }
      double a = 0.0;
      for (std::size_t k = 0; k < U[r].size(); ++k) a += U[r][k] * U[s][k];
      cov[r * M + s] = G / (G - 1.0) * a / (nn * nn);
    }
}

// Standard errors, confidence intervals and paired differences of M AUCs with covariance matrix cov.
// ci[r * 3 + ..]: se, lower, upper (normal interval, truncated to [0, 1]; DeLong et al. 1988, sec. 3; Blanche et al. 2013, sec. 3.2).
// cmp[q * 5 + ..] for the pairs r < s in the order (0,1), (0,2), ..: difference AUC_r - AUC_s, se, lower, upper, two-sided p
// (DeLong et al. 1988, sec. 3; Blanche et al. 2013, sec. 3.3).
inline void roc_contrast(std::size_t M, const double* auc, const double* cov, double z, double* ci, double* cmp) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t r = 0; r < M; ++r) {
    const double v = cov[r * M + r], se = v >= 0.0 ? std::sqrt(v) : nan;
    ci[r * 3] = se;
    const bool ok = std::isfinite(auc[r]) && std::isfinite(se);
    ci[r * 3 + 1] = ok ? std::fmax(0.0, auc[r] - z * se) : nan;
    ci[r * 3 + 2] = ok ? std::fmin(1.0, auc[r] + z * se) : nan;
  }
  std::size_t q = 0;
  for (std::size_t r = 0; r < M; ++r)
    for (std::size_t s = r + 1; s < M; ++s, ++q) {
      const double d = auc[r] - auc[s], v = cov[r * M + r] + cov[s * M + s] - 2.0 * cov[r * M + s];
      const double se = v >= 0.0 ? std::sqrt(v) : nan;
      const bool ok = std::isfinite(d) && std::isfinite(se);
      cmp[q * 5] = d; cmp[q * 5 + 1] = se;
      cmp[q * 5 + 2] = ok ? d - z * se : nan;
      cmp[q * 5 + 3] = ok ? d + z * se : nan;
      cmp[q * 5 + 4] = ok && se > 0.0 ? std::erfc(std::fabs(d) / se / std::sqrt(2.0)) : nan;
    }
}

// ------------------------------------------------------------------------------------------------
// Simultaneous confidence bands of AUC(t) over the times, and of the differences of two AUC(t).
// Source: Blanche, Dartigues & Jacqmin-Gadda (2013), sec. 3.7: the band is AUC(t) -+ q se(t), q the level quantile over B draws of
//   sup_t | sum_i omega_i IF_i(t) / (n se(t)) |, omega_i independent standard normal; for a difference IF is the difference of the
//   two influence functions. Clusters: the influence functions are summed within clusters and one multiplier is drawn per cluster
//   (EXTENSION, project rule 10(c)). se(t) is that of roc_if_cov.
// aif[(r * nt + j) * n + i] for M predictors. Curves s = 0 .. M + Q - 1: the M predictors, then the Q = M (M - 1) / 2 pairs r < s;
// lower, upper [s * nt + j], crit[s]. A time without an estimate is left out of the supremum and has NaN limits. Limits of an AUC
// are cut to [0, 1], of a difference to [-1, 1].
// ------------------------------------------------------------------------------------------------
inline void roc_simband(std::size_t n, std::size_t M, std::size_t nt, const double* aif, const int* cluster, const double* auc,
                        double level, int B, std::uint64_t seed, double* lower, double* upper, double* crit) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::size_t G = n;
  if (cluster) { int mx = 0; for (std::size_t i = 0; i < n; ++i) mx = std::max(mx, cluster[i]); G = static_cast<std::size_t>(mx) + 1; }
  const std::size_t S = M + M * (M - 1) / 2;
  std::vector<std::pair<std::size_t, std::size_t>> pair(S);
  for (std::size_t r = 0; r < M; ++r) pair[r] = {r, r};
  { std::size_t q = M; for (std::size_t r = 0; r < M; ++r) for (std::size_t s = r + 1; s < M; ++s, ++q) pair[q] = {r, s}; }
  std::uint64_t state = seed;
  std::vector<double> omega(static_cast<std::size_t>(B) * G);
  for (double& v : omega) v = area_detail::draw_multiplier(state, 0);   // the same draws for every curve
  for (std::size_t c = 0; c < S; ++c) {
    const std::size_t r = pair[c].first, s = pair[c].second;
    const bool diff = c >= M;
    std::vector<std::vector<double>> U(nt);
    std::vector<double> est(nt, nan), se(nt, nan);
    for (std::size_t j = 0; j < nt; ++j) {
      est[j] = diff ? auc[r * nt + j] - auc[s * nt + j] : auc[r * nt + j];
      const double* a = aif + (r * nt + j) * n;
      const double* b = aif + (s * nt + j) * n;
      std::vector<double> v(n);
      double mean = 0.0;
      for (std::size_t i = 0; i < n; ++i) { v[i] = diff ? a[i] - b[i] : a[i]; mean += v[i]; }
      mean /= static_cast<double>(n);
      if (!std::isfinite(mean) || !std::isfinite(est[j])) continue;
      U[j].assign(G, 0.0);
      for (std::size_t i = 0; i < n; ++i) U[j][cluster ? static_cast<std::size_t>(cluster[i]) : i] += v[i] - mean;
      double ss = 0.0;
      for (double u : U[j]) ss += u * u;
      const double g = static_cast<double>(G);
      se[j] = std::sqrt(g / (g - 1.0) * ss) / static_cast<double>(n);
      if (!(se[j] > 0.0)) U[j].clear();
    }
    std::vector<double> sup(static_cast<std::size_t>(B), 0.0);
    bool any = false;
    for (std::size_t j = 0; j < nt; ++j) {
      if (U[j].empty()) continue;
      any = true;
      for (std::size_t b = 0; b < static_cast<std::size_t>(B); ++b) {
        const double* w = omega.data() + b * G;
        double z = 0.0;
        for (std::size_t k = 0; k < G; ++k) z += w[k] * U[j][k];
        sup[b] = std::max(sup[b], std::fabs(z) / (static_cast<double>(n) * se[j]));
      }
    }
    double q = nan;
    if (any) {
      std::size_t at = static_cast<std::size_t>(std::ceil(level * static_cast<double>(B) - 1e-9));
      at = std::min(std::max<std::size_t>(at, 1), static_cast<std::size_t>(B)) - 1;
      std::nth_element(sup.begin(), sup.begin() + static_cast<std::ptrdiff_t>(at), sup.end());
      q = sup[at];
    }
    crit[c] = q;
    const double lo = diff ? -1.0 : 0.0;
    for (std::size_t j = 0; j < nt; ++j) {
      const bool ok = !U[j].empty() && std::isfinite(q);
      lower[c * nt + j] = ok ? std::fmax(lo, est[j] - q * se[j]) : nan;
      upper[c * nt + j] = ok ? std::fmin(1.0, est[j] + q * se[j]) : nan;
    }
  }
}

}  // namespace survcore
