// Royston-Sauerbrei D and R2_D of a prognostic index, and values of a time-dependent ROC curve at given thresholds.
// Sources: D and R2_D: Collett (2015), Modelling Survival Data in Medical Research, 3rd ed., sec. 3.12.1: normal scores
// z_(i) = Phi^-1{(i - 3/8)/(n + 1/4)} of the ordered prognostic index, kappa = sqrt(8/pi), D = kappa * (coefficient of the scores in
// the Cox model), R2_D = V / (V + pi^2/6) with V = (D / kappa)^2, the variation of the index: Collett scales by sqrt(pi/8) before he forms
// R2_D, and calls the scaled value D; survival::royston has both numbers. Royston & Sauerbrei (2004, Stat Med 23:723-748) is cited only (stated in Collett).
// Extensions (project rule 10(c)): tied values of the index take the average rank before the score is formed (Collett does not treat
// ties); the interval of R2_D is the transform of the limits of |D| (R2_D is monotone in |D|; zero when the interval of D holds 0).
// Values of the curve at a threshold: the points of the curve of sc_roc_cd / sc_roc_cd_extra list the thresholds that occur in the
// data, "positive" means a predictor value >= the threshold (as roc_surv.hpp); no new estimator.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>
#include "survcore/summaries.hpp"

namespace survcore {

// normal scores of x (average ranks for ties): z_i = qnorm((r_i - 3/8) / (n + 1/4))
inline std::vector<double> normal_scores(const double* x, int n) {
  std::vector<int> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return x[a] < x[b]; });
  std::vector<double> z(n);
  for (int i = 0; i < n;) {
    int j = i;
    while (j < n && x[ord[j]] == x[ord[i]]) ++j;
    const double r = 0.5 * (i + 1 + j);  // average of the ranks i+1 .. j
    const double s = qnorm_p((r - 0.375) / (n + 0.25));
    for (int k = i; k < j; ++k) z[ord[k]] = s;
    i = j;
  }
  return z;
}

// row of the curve for the threshold q: the point with the smallest threshold >= q (the curve runs from the highest threshold down;
// the first point has threshold +Inf: nobody positive); out = sens, spec, ppv, npv. The predictive values follow
// Bayes' rule from sensitivity, specificity and the prevalence p = weighted cases / (weighted cases + weighted controls) = ppv[m-1] / (ppv[m-1] + npv[0]) of the curve (the share of subjects who
// have the event of interest by t among those with a known status; Zheng, Cai, Pepe, Levy (2008), eqs. (3)-(4) with the weighted estimate of the
// prevalence; the curve of roc_surv.hpp has the same quantities).
inline void roc_values_at(int m, const double* thr, const double* sens, const double* spec, const double* ppv, const double* npv, double q,
                          double* out) {
  int best = 0;
  const double from = lowest_reaching(q);
  for (int k = 0; k < m; ++k)
    if (thr[k] >= from && thr[k] <= thr[best]) best = k;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double p = ppv[m - 1] / (ppv[m - 1] + npv[0]);
  const double se = sens[best], sp = spec[best];
  const double dp = se * p + (1.0 - sp) * (1.0 - p), dn = (1.0 - se) * p + sp * (1.0 - p);
  out[0] = se; out[1] = sp;
  out[2] = std::isfinite(p) && dp > 0.0 ? se * p / dp : nan;
  out[3] = std::isfinite(p) && dn > 0.0 ? sp * (1.0 - p) / dn : nan;
}

}  // namespace survcore
