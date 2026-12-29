// survcore: separable effects of a binary treatment in the presence of a competing event, discrete time
// (separable_effects() in R). The treatment A is thought of as two components, A_Y acting on the event of
// interest Y and A_D acting on the competing event D; the cumulative incidence of Y under (A_Y = aY, A_D = aD)
// is estimated for the four combinations by (method 0: all three)
//   method 1: the parametric g-formula with pooled logistic hazards,
//   method 2: the inverse probability weighted estimator with weights from the hazard of D,
//   method 3: the inverse probability weighted estimator with weights from the hazard of Y.
// Sources:
//   Stensrud, Young, Didelez, Robins & Hernan (2020), J Am Stat Assoc, "Separable effects for causal inference in the presence
//     of competing events": g-formula with censoring eq. (10); weighted representations eq. (11) and (12) and their estimators,
//     sec. 6.1; pooled logistic models of the discrete hazards, sec. 6.2.
//   Stensrud, Hernan, Tchetgen Tchetgen, Robins, Didelez & Young (2021), Lifetime Data Anal 27:588-631: eq. (21) and (22) and the
//     estimators theta_1 and theta_2 of sec. 7 with baseline covariates only (W_{L_D} = W_{L_Y} = 1, sec. 7.1); construction of
//     the person-interval data and estimation algorithm, Appendix E.
// Order of the events inside interval k (Appendix E of the second source): censoring C_{k+1} first, then the competing event
// D_{k+1}, then the event of interest Y_{k+1}. The hazard of D is fitted on the rows with C_{k+1} = 0, the hazard of Y on the
// rows with C_{k+1} = D_{k+1} = 0, the hazard of censoring on every row.
// Treatment model (extension, ADR-023): the sources assume a randomised treatment and average the weighted terms over the subjects of
// one arm (estimating equations of sec. 7 of the second source). With a design Xa (pa > 0) of baseline covariates, Pr(A = 1 | L) is
// fitted by logistic regression and subject i of arm a enters with weight v_i = 1 / Pr(A = a | L_i), normalised within the arm
// (Hajek form: theta = sum_i I(A_i = a) v_i T_i / sum_i I(A_i = a) v_i), which turns the average over L given A = a into the average
// over the marginal distribution of L that the g-formula (10) uses (Robins, Hernan & Brumback 2000, Epidemiology 11:550-560, for the
// inverse probability of treatment weights). With pa = 0 the estimators are those of the sources.
// Case weights w (null: one per subject) are frequency weights: the result equals that of the data in which subject i is
// repeated w_i times (extension of the unweighted estimators of the sources, project rule 10(c); used by the bootstrap).
// Sensitivity analysis of method 3 (second source, sec. 7.3, eq. (26)): with t (2 x nsub x nk values t_k(l_k, aY), aY = 0 then 1) the
// hazard of Y under (aY, aD), aY != aD, is the hazard of arm aY plus (-1)^aD t_k(l_k, aY), from the definition of t in sec. 7.3
// (eq. (54) of Appendix F). Extension (ADR-024): the weight as printed carries the opposite sign of t in the survival factor and the
// index k + 1; the form used here follows from the definition (exact check in validation/separable/sensitivity_check.R).
#pragma once
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "adjust.hpp"

namespace survcore {

struct SepInput {
  std::size_t nrow = 0, nsub = 0, nk = 0;
  const int *sub = nullptr, *k = nullptr, *y = nullptr, *d = nullptr, *c = nullptr, *a = nullptr;
  std::size_t py = 0, pd = 0, pc = 0, pa = 0;
  const double* Xa = nullptr;
  const double *Xy = nullptr, *Xy0 = nullptr, *Xy1 = nullptr;
  const double *Xd = nullptr, *Xd0 = nullptr, *Xd1 = nullptr;
  const double *Xc = nullptr, *Xc0 = nullptr, *Xc1 = nullptr;
  const double* w = nullptr;
  const double* t = nullptr;   // sensitivity function of method 3 (ADR-024), null: none
};

// Rows of one binary pooled logistic model, with the design on a common scale (condition_design()); built once for all sets of weights.
struct SepModel {
  std::size_t p = 0;
  std::vector<std::size_t> subject;
  std::vector<int> out;
  DesignScale cs;
  std::vector<double> X, start;                              // start: starting value on the scale of the fit (empty: 0)
  const double* design() const { return cs.data(X.data()); }
};

inline void sep_model(std::size_t p, const double* X, const std::vector<std::size_t>& rows, const int* sub, const int* out, const double* start, SepModel& m) {
  m.p = p;
  const std::size_t n = rows.size();
  m.X.resize(n * p); m.subject.resize(n); m.out.resize(n);
  for (std::size_t r = 0; r < n; ++r) {
    const std::size_t i = rows[r];
    for (std::size_t j = 0; j < p; ++j) m.X[r * p + j] = X[i * p + j];
    m.subject[r] = sub ? static_cast<std::size_t>(sub[i]) : i;
    m.out[r] = out[i];
  }
  m.cs = condition_design(n, p, m.X.data());
  m.start.clear();
  if (start) { m.start.assign(start, start + p); design_to_scaled(m.cs, m.start.data()); }
}

// fit with the weights w of the subjects (null: 1); returns the coefficients and, on request, the fitted probabilities (bookkeeping around
// mlogit_newton(), whose two-level case is the logistic regression used by the sources, sec. 6.2 of the first source)
inline void sep_logit(const SepModel& m, const double* w, std::vector<double>& b, int& iterations, std::vector<double>* P = nullptr) {
  const std::size_t n = m.subject.size();
  std::vector<double> cw, own;
  if (w) { cw.resize(n); for (std::size_t r = 0; r < n; ++r) cw[r] = w[m.subject[r]]; }
  std::vector<double>& pr = P ? *P : own;
  mlogit_newton(n, m.p, 2, m.design(), m.out.data(), pr, iterations, w ? cw.data() : nullptr, b, m.start.empty() ? nullptr : m.start.data());
  design_from_scaled(m.cs, b.data());
}

// fitted hazards on the grid (nsub x nk rows of G, row-major); skip: subjects whose hazards are not needed (weight 0), left at 0
inline void sep_predict(std::size_t nsub, std::size_t nk, std::size_t p, const double* G, const std::vector<double>& b,
                        std::vector<double>& h, const double* skip = nullptr) {
  h.assign(nsub * nk, 0.0);
  for (std::size_t i = 0; i < nsub; ++i) {
    if (skip && skip[i] == 0.0) continue;
    for (std::size_t q = i * nk; q < (i + 1) * nk; ++q) {
      double eta = 0.0;
      for (std::size_t j = 0; j < p; ++j) eta += G[q * p + j] * b[j];
      const double u = exp_nonpos(-std::fabs(eta));
      h[q] = eta > 0.0 ? 1.0 / (1.0 + u) : u / (1.0 + u);
    }
  }
}

// the models of one data set
struct SepModels { SepModel y, d, c, a; bool any_c = false; };
inline void sep_models(const SepInput& in, int method, const double* sy, const double* sd, const double* sc, const double* sa, SepModels& m) {
  std::vector<std::size_t> ry, rd, rc;
  for (std::size_t r = 0; r < in.nrow; ++r) {
    rc.push_back(r);
    if (in.c[r] == 0) { rd.push_back(r); if (in.d[r] == 0) ry.push_back(r); } else m.any_c = true;
  }
  sep_model(in.py, in.Xy, ry, in.sub, in.y, sy, m.y);
  sep_model(in.pd, in.Xd, rd, in.sub, in.d, sd, m.d);
  if (method != 1 && m.any_c) sep_model(in.pc, in.Xc, rc, in.sub, in.c, sc, m.c);
  if (method != 1 && in.pa > 0) {
    std::vector<std::size_t> ra(in.nsub);
    for (std::size_t i = 0; i < in.nsub; ++i) ra[i] = i;
    sep_model(in.pa, in.Xa, ra, nullptr, in.a, sa, m.a);
  }
}

// method 0 computes the three methods from one set of fitted hazards. cif: 4 x nk per method (methods 1, 2, 3 stacked when
// method = 0), combination (aY, aD) in row 2 aY + aD, column s = cumulative incidence by the end of interval s.
// coef_a (pa): coefficients of the treatment model (NaN when not fitted).
// wmax[3]: largest weight (times the treatment weight over its mean in the arm) of methods 1, 2, 3 (Inf if a weight is not finite; NaN for method 1 and for a method not computed). Returns 0, or -5 when a hazard model has no event or no
// non-event, -6 when a treatment arm has no subject (checked here because the rows are already split), -7 when the sensitivity function
// gives a hazard outside [0, 1] on a row at risk (ADR-024), -8 when an arm has no event of interest (methods 0 and 3).
inline int sep_estimate(const SepInput& in, const SepModels& mod, int method, double* cif, double* coef_y, double* coef_d, double* coef_c, double* coef_a,
                        int* iterations, double* wmax) {
  const std::size_t n = in.nsub, K = in.nk;
  auto wt = [&](std::size_t i) { return in.w ? in.w[i] : 1.0; };
  double arm[2] = {0.0, 0.0};
  for (std::size_t i = 0; i < n; ++i) arm[in.a[i]] += wt(i);
  if (!(arm[0] > 0.0) || !(arm[1] > 0.0)) return -6;

  // each hazard model needs both outcomes (weighted)
  double ey[2] = {0, 0}, ed[2] = {0, 0}, ec[2] = {0, 0};
  for (std::size_t r = 0; r < in.nrow; ++r) {
    const double ww = wt(static_cast<std::size_t>(in.sub[r]));
    if (!(ww > 0.0)) continue;
    ec[in.c[r]] += ww;
    if (in.c[r] == 0) { ed[in.d[r]] += ww; if (in.d[r] == 0) ey[in.y[r]] += ww; }
  }
  if (!(ey[0] > 0.0) || !(ey[1] > 0.0) || !(ed[0] > 0.0) || !(ed[1] > 0.0)) return -5;
  if (method == 0 || method == 3) {                           // method 3 averages weighted events of the arm aD: an arm without one has no estimate
    double ea[2] = {0.0, 0.0};
    for (std::size_t r = 0; r < in.nrow; ++r)
      if (in.c[r] == 0 && in.d[r] == 0 && in.y[r] == 1) ea[in.a[in.sub[r]]] += wt(static_cast<std::size_t>(in.sub[r]));
    if (!(ea[0] > 0.0) || !(ea[1] > 0.0)) return -8;
  }
  const bool need_c = method != 1 && ec[1] > 0.0;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  if (wmax) for (int j = 0; j < 3; ++j) wmax[j] = nan;

  std::vector<double> by, bd, bc;
  int itv[3] = {0, 0, 0};
  sep_logit(mod.y, in.w, by, itv[0]);
  sep_logit(mod.d, in.w, bd, itv[1]);
  if (need_c) sep_logit(mod.c, in.w, bc, itv[2]);
  for (std::size_t j = 0; j < in.py; ++j) coef_y[j] = by[j];
  for (std::size_t j = 0; j < in.pd; ++j) coef_d[j] = bd[j];
  if (coef_c) for (std::size_t j = 0; j < in.pc; ++j) coef_c[j] = need_c ? bc[j] : std::numeric_limits<double>::quiet_NaN();
  if (iterations) for (int j = 0; j < 3; ++j) iterations[j] = itv[j];

  std::vector<double> hy[2], hd[2], hc[2];
  const double* skip = in.t ? nullptr : in.w;                 // the sensitivity function is checked for every subject
  sep_predict(n, K, in.py, in.Xy0, by, hy[0], skip);
  sep_predict(n, K, in.py, in.Xy1, by, hy[1], skip);
  sep_predict(n, K, in.pd, in.Xd0, bd, hd[0], skip);
  sep_predict(n, K, in.pd, in.Xd1, bd, hd[1], skip);
  if (need_c) { sep_predict(n, K, in.pc, in.Xc0, bc, hc[0], skip); sep_predict(n, K, in.pc, in.Xc1, bc, hc[1], skip); }

  // treatment weights v_i (ADR-023); v = w when there is no treatment model
  std::vector<double> v(n);
  for (std::size_t i = 0; i < n; ++i) v[i] = wt(i);
  if (method != 1 && in.pa > 0) {
    std::vector<double> P, ba;
    int ita = 0;
    sep_logit(mod.a, in.w, ba, ita, &P);
    if (coef_a) for (std::size_t j = 0; j < in.pa; ++j) coef_a[j] = ba[j];
    for (std::size_t i = 0; i < n; ++i) v[i] = wt(i) / P[i * 2 + static_cast<std::size_t>(in.a[i])];
  } else if (coef_a) {
    for (std::size_t j = 0; j < in.pa; ++j) coef_a[j] = nan;
  }
  double varm[2] = {0.0, 0.0};
  for (std::size_t i = 0; i < n; ++i) varm[in.a[i]] += v[i];

  // sensitivity function (ADR-024): the adjusted hazard of a cross combination (aY, aD = 1 - aY) must be a probability on every row at
  // risk of the subjects it is applied to (arm aD, the average of eq. (26)); the check does not depend on the case weights
  const std::size_t G = n * K;
  if (in.t && (method == 0 || method == 3))
    for (std::size_t r = 0; r < in.nrow; ++r) {
      const std::size_t i = static_cast<std::size_t>(in.sub[r]), q = i * K + static_cast<std::size_t>(in.k[r]);
      const int ad = in.a[i], ay = 1 - ad;
      const double sg = ad == 0 ? 1.0 : -1.0;                  // (-1)^aD
      const double hh = hy[ay][q] + sg * in.t[static_cast<std::size_t>(ay) * G + q];
      if (!(hh >= 0.0 && hh <= 1.0)) return -7;
    }

  const int m0 = method == 0 ? 1 : method, m1 = method == 0 ? 3 : method;
  for (int meth = m0; meth <= m1; ++meth) {
  double* res = cif + (method == 0 ? static_cast<std::size_t>(meth - 1) * 4 * K : 0);
  for (std::size_t q = 0; q < 4 * K; ++q) res[q] = 0.0;
  double big = 0.0;
  bool nonfinite = false;

  if (meth == 1) {
    // g-formula, eq. (10) of the first source: sum_s h_Y(s; aY) prod_{j<=s} [1 - h_D(j; aD)] prod_{j<s} [1 - h_Y(j; aY)],
    // averaged over the empirical distribution of the baseline covariates
    const double tot = arm[0] + arm[1];
    for (int ay = 0; ay < 2; ++ay)
      for (int ad = 0; ad < 2; ++ad) {
        double* out = res + static_cast<std::size_t>(2 * ay + ad) * K;
        for (std::size_t i = 0; i < n; ++i) {
          const double wi = wt(i);
          if (!(wi > 0.0)) continue;
          double sy = 1.0, sd = 1.0, F = 0.0;
          for (std::size_t s = 0; s < K; ++s) {
            const double y_ = hy[ay][i * K + s], d_ = hd[ad][i * K + s];
            sd *= 1.0 - d_;
            F += y_ * sd * sy;
            sy *= 1.0 - y_;
            out[s] += wi * F;
          }
        }
        for (std::size_t s = 0; s < K; ++s) out[s] /= tot;
      }
  } else {
    // weighted estimators, eq. (11) (method 2) and eq. (12) (method 3) of the first source; theta_1 and theta_2 of sec. 7 of the
    // second source with W_{L_D} = W_{L_Y} = 1 (baseline covariates). The estimating equation sum_i I(A_i = a) {...} - theta = 0 is
    // solved by the (weighted) mean over the subjects of arm a, a = aY for method 2 and a = aD for method 3.
    std::vector<std::size_t> last(n, static_cast<std::size_t>(-1));     // the event row of each subject (Y_{s+1} = 1), if any
    for (std::size_t r = 0; r < in.nrow; ++r)
      if (in.c[r] == 0 && in.d[r] == 0 && in.y[r] == 1) last[static_cast<std::size_t>(in.sub[r])] = static_cast<std::size_t>(in.k[r]);
    for (int ay = 0; ay < 2; ++ay)
      for (int ad = 0; ad < 2; ++ad) {
        double* out = res + static_cast<std::size_t>(2 * ay + ad) * K;
        const int arm_a = meth == 2 ? ay : ad;
        for (std::size_t i = 0; i < n; ++i) {
          const double wi = v[i];
          if (!(wi > 0.0) || in.a[i] != arm_a || last[i] == static_cast<std::size_t>(-1)) continue;
          const std::size_t s = last[i];
          double W = 1.0;
          if (need_c) {                                            // W_{C,s} = I(C_{s+1} = 0) / prod_{j<=s} Pr(C_{j+1} = 0 | ..., A_i)
            const std::vector<double>& h = hc[in.a[i]];
            for (std::size_t j = 0; j <= s; ++j) W /= 1.0 - h[i * K + j];
          }
          if (meth == 2) {                                       // W_{D,s} = prod_{j<=s} [1 - h_D(j; aD)] / [1 - h_D(j; aY)]
            for (std::size_t j = 0; j <= s; ++j) W *= (1.0 - hd[ad][i * K + j]) / (1.0 - hd[ay][i * K + j]);
          } else {                                                 // W_{Y,s} = h_Y(s; aY) / h_Y(s; aD) prod_{j<s} [1 - h_Y(j; aY)] / [1 - h_Y(j; aD)]
            // with the sensitivity function (aY != aD; sec. 7.3, eq. (26), corrected form, extension ADR-024):
            // h_Y(j; aY) is replaced by h_Y(j; aY) + (-1)^aD t_j(l_j, aY) in the event and in the survival factors
            const double* tt = (in.t && ay != ad) ? in.t + static_cast<std::size_t>(ay) * G : nullptr;
            const double sg = ad == 0 ? 1.0 : -1.0;
            auto hadj = [&](std::size_t q) { return hy[ay][q] + (tt ? sg * tt[q] : 0.0); };
            W *= hadj(i * K + s) / hy[ad][i * K + s];
            for (std::size_t j = 0; j < s; ++j) W *= (1.0 - hadj(i * K + j)) / (1.0 - hy[ad][i * K + j]);
          }
          const double Wn = W * wi / (varm[arm_a] / arm[arm_a]);  // weight relative to the mean weight of the arm
          if (!std::isfinite(Wn)) nonfinite = true; else if (Wn > big) big = Wn;
          for (std::size_t t = s; t < K; ++t) out[t] += wi * W;
        }
        for (std::size_t t = 0; t < K; ++t) out[t] /= varm[arm_a];
      }
  }
  if (wmax && meth != 1) wmax[meth - 1] = nonfinite ? std::numeric_limits<double>::infinity() : big;
  }
  return 0;
}

}  // namespace survcore
