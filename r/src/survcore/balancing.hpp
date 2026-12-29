// survcore: balancing weights of a treatment with K values (target populations: all subjects, one treatment group, overlap, matching), the
// derivatives of the weights with respect to the parameters of the treatment model, and the influence functions of the weighted
// Aalen-Johansen estimator, for adjusted_risk().
// Sources (project rule 10):
//   Li, Morgan & Zaslavsky (2018), J Am Stat Assoc 113:390-400: the class of balancing weights w_a(x) = h(x) / e_a(x), eq. (4), and its members
//     for two groups, Table 1: h = 1 (all subjects), e_1 (treated), 1 - e_1 (control), e_1 (1 - e_1) (overlap), min(e_1, 1 - e_1) (matching).
//   Li & Li (2019), Ann Appl Stat 13:2389-2415: more than two groups, eq. (2.3) and Table 1; the overlap weights with
//     h = 1 / sum_k 1 / e_k, sec. 3.1.
//   Li & Greene (2013), Int J Biostat 9:215-234, eq. (2): matching weights; Yoshida et al. (2017), Epidemiology 28:387-395: h = min_k e_k.
//   Variance: the estimating equations of the treatment model and of the weighted estimate are solved together: Mao, Li & Greene (2019),
//     Stat Methods Med Res 28:2439-2454, sec. 2.3, eq. (5); Li & Li (2019), Theorem 1.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numeric>
#include <vector>

#include "adjust.hpp"
#include "scaling.hpp"
#include "sorting.hpp"
#include "summaries.hpp"

namespace survcore {

enum class Target { all = 0, group = 1, overlap = 2, matching = 3 };

// Balancing weight h / e_a of a subject in group a, without the factor that stabilises h = 1. overlap: h / e_a = 1 / sum_k (e_a / e_k), a sum of
// ratios that is finite for every e_a > 0.
inline double balancing_weight(std::size_t K, const double* e, std::size_t a, Target target, std::size_t focal) {
  switch (target) {
    case Target::all: return 1.0 / e[a];
    case Target::group: return a == focal ? 1.0 : e[focal] / e[a];
    case Target::overlap: {
      double s = 1.0;
      for (std::size_t k = 0; k < K; ++k) if (k != a) s += e[a] / e[k];
      return 1.0 / s;
    }
    case Target::matching: return *std::min_element(e, e + K) / e[a];
  }
  return kNaN;
}

// the tilting function h(x) itself (overlap: the weight of group a times e_a, for the group with the largest probability)
inline double tilting(std::size_t K, const double* e, Target target, std::size_t focal) {
  if (target == Target::all) return 1.0;
  if (target == Target::group) return e[focal];
  const std::size_t m = static_cast<std::size_t>(std::max_element(e, e + K) - e);
  return target == Target::matching ? *std::min_element(e, e + K) : balancing_weight(K, e, m, target, focal) * e[m];
}

// Derivatives of h with respect to the linear predictors eta_1, ..., eta_{K-1} of the multinomial logistic model (de_k / deta_j = e_k (1{k = j} - e_j)).
// overlap: dh / deta_j = h (h / e_j - e_j). matching: the derivative of the smallest e_k; h has no derivative where two probabilities are the
// smallest together, and the mean of the derivatives of the two sides is used there, the value at that point of the smooth replacement of Li &
// Greene (2013), sec. 2.3, whatever its width.
inline void tilting_derivative(std::size_t K, const double* e, Target target, double h, double* dh) {
  for (std::size_t j = 1; j < K; ++j) dh[j - 1] = 0.0;
  if (target == Target::overlap) {
    for (std::size_t j = 1; j < K; ++j) dh[j - 1] = h * (h / e[j] - e[j]);
  } else if (target == Target::matching) {
    int m = 0;
    for (std::size_t k = 0; k < K; ++k) {
      if (e[k] > h * (1.0 + 1e-10)) continue;
      ++m;
      for (std::size_t j = 1; j < K; ++j) dh[j - 1] += e[k] * ((k == j ? 1.0 : 0.0) - e[j]);
    }
    for (std::size_t j = 1; j < K; ++j) dh[j - 1] /= m;
  }
}

// derivatives of the weight w of a subject in group a; dh from tilting_derivative()
inline void weight_derivative(std::size_t K, const double* e, std::size_t a, Target target, std::size_t focal, double w, const double* dh, double* dw) {
  for (std::size_t j = 1; j < K; ++j) {
    const double own = (a == j ? 1.0 : 0.0) - e[j];
    if (target == Target::group) dw[j - 1] = a == focal ? 0.0 : w * ((focal == j ? 1.0 : 0.0) - (a == j ? 1.0 : 0.0));
    else dw[j - 1] = (target == Target::all ? 0.0 : dh[j - 1] / e[a]) - w * own;
  }
}

// Weights of all subjects. target all: the stabilised weights of ipw_weights(). trim > 0 (all, group): the weights are set to their trim and
// 1 - trim quantiles; for one group as the target only the weights of the other groups are estimated, and the quantiles are theirs (extension of
// Cole & Hernan 2008 to these weights: the weights of the target group are one by definition).
inline void balancing_weights(std::size_t n, std::size_t K, const double* P, const int* a, Target target, std::size_t focal, double trim,
                              std::vector<double>& w, const double* cw = nullptr) {
  if (target == Target::all) { ipw_weights(n, K, P, a, trim, w, cw); return; }
  w.assign(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) w[i] = balancing_weight(K, P + i * K, static_cast<std::size_t>(a[i]), target, focal);
  if (trim > 0.0 && target == Target::group) {
    std::vector<double> s;
    for (std::size_t i = 0; i < n; ++i) if (static_cast<std::size_t>(a[i]) != focal && !std::isnan(w[i])) s.push_back(w[i]);
    if (s.empty()) return;
    std::sort(s.begin(), s.end());
    const double lo = quantile7_sorted(s, trim), hi = quantile7_sorted(s, 1.0 - trim);
    for (std::size_t i = 0; i < n; ++i) if (static_cast<std::size_t>(a[i]) != focal) w[i] = std::fmin(std::fmax(w[i], lo), hi);
  }
}

// ---------------------------------------------------------------------------------------------
// The part of the influence functions that is due to the estimated treatment model. For an estimate with the influence phi_i when the
// probabilities are known, the estimated parameters add b' I^-1 S_i: S_i the score and I the information of the multinomial logistic model, b the
// derivative of the estimating function with respect to its parameters (Mao, Li & Greene 2019, eq. (5); Li & Li 2019, Theorem 1).
// ---------------------------------------------------------------------------------------------
class TreatmentScore {
 public:
  TreatmentScore(std::size_t n, std::size_t p, std::size_t K, const double* X0, const double* P, const int* a, const double* cw)
      : n_(n), p_(p), K_(K), q_(p * (K - 1)), scale_(condition_design(n, p, X0)), X_(scale_.data(X0)), U_(n * q_) {
    std::vector<double> H(q_ * q_, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const double* x = X_ + i * p;
      const double c = cw ? cw[i] : 1.0;
      for (std::size_t j = 1; j < K; ++j) {
        const double r = (static_cast<std::size_t>(a[i]) == j ? 1.0 : 0.0) - P[i * K + j];
        for (std::size_t u = 0; u < p; ++u) U_[i * q_ + (j - 1) * p + u] = r * x[u];
        for (std::size_t k = 1; k <= j; ++k) {
          const double v = c * P[i * K + j] * ((j == k ? 1.0 : 0.0) - P[i * K + k]);
          if (v == 0.0) continue;
          for (std::size_t u = 0; u < p; ++u)
            for (std::size_t s = 0; s < (j == k ? u + 1 : p); ++s) H[((j - 1) * p + u) * q_ + (k - 1) * p + s] += v * x[u] * x[s];
        }
      }
    }
    // Cholesky factor of the information; a direction without information (a covariate that is a combination of others, as in a formula with
    // redundant terms) is left out, which leaves the fitted probabilities as they are
    std::vector<char> out(q_, 0);
    for (std::size_t j = 0; j < q_; ++j) {
      const double d0 = H[j * q_ + j];
      double d = d0;
      for (std::size_t k = 0; k < j; ++k) d -= H[j * q_ + k] * H[j * q_ + k];
      if (!(d > 1e-10 * d0)) { out[j] = 1; for (std::size_t r = j; r < q_; ++r) H[r * q_ + j] = 0.0; continue; }
      d = std::sqrt(d);
      H[j * q_ + j] = d;
      for (std::size_t r = j + 1; r < q_; ++r) {
        double s = H[r * q_ + j];
        for (std::size_t k = 0; k < j; ++k) s -= H[r * q_ + k] * H[j * q_ + k];
        H[r * q_ + j] = s / d;
      }
    }
    for (std::size_t i = 0; i < n; ++i) {          // U_i = I^-1 S_i
      double* u = U_.data() + i * q_;
      for (std::size_t j = 0; j < q_; ++j) {
        if (out[j]) { u[j] = 0.0; continue; }
        for (std::size_t k = 0; k < j; ++k) u[j] -= H[j * q_ + k] * u[k];
        u[j] /= H[j * q_ + j];
      }
      for (std::size_t j = q_; j-- > 0;) {
        if (out[j]) continue;
        for (std::size_t r = j + 1; r < q_; ++r) u[j] -= H[r * q_ + j] * u[r];
        u[j] /= H[j * q_ + j];
      }
    }
  }
  std::size_t size() const { return q_; }
  // b += g * d(eta_j) / d(beta) of subject i: deta holds the K - 1 derivatives with respect to the linear predictors
  void add(std::size_t i, double g, const double* deta, double* b) const {
    const double* x = X_ + i * p_;
    for (std::size_t j = 0; j + 1 < K_; ++j) {
      const double v = g * deta[j];
      if (v == 0.0) continue;
      for (std::size_t u = 0; u < p_; ++u) b[j * p_ + u] += v * x[u];
    }
  }
  // The influence of subject i in its own group is g (w e_i + sum over the parameters): out receives c d(w)/d(beta) (q values), c w U_i (q values) and c w^2,
  // the coefficients of g and g^2 in the sums of balanced_cif()
  void coefficients(std::size_t i, double c, double w, const double* deta, double* out) const {
    const double* x = X_ + i * p_;
    const double* u = U_.data() + i * q_;
    for (std::size_t j = 0; j + 1 < K_; ++j) for (std::size_t s = 0; s < p_; ++s) out[j * p_ + s] = c * deta[j] * x[s];
    for (std::size_t j = 0; j < q_; ++j) out[q_ + j] = c * w * u[j];
  }
  // sum of c U_i U_i'
  std::vector<double> gram(const double* cw) const {
    std::vector<double> M(q_ * q_, 0.0);
    for (std::size_t i = 0; i < n_; ++i) {
      const double* u = U_.data() + i * q_;
      const double c = cw ? cw[i] : 1.0;
      for (std::size_t j = 0; j < q_; ++j) { const double v = c * u[j]; for (std::size_t s = 0; s <= j; ++s) M[j * q_ + s] += v * u[s]; }
    }
    for (std::size_t j = 0; j < q_; ++j) for (std::size_t s = 0; s < j; ++s) M[s * q_ + j] = M[j * q_ + s];
    return M;
  }
  double correction(std::size_t i, const double* b) const {
    double s = 0.0;
    const double* u = U_.data() + i * q_;
    for (std::size_t j = 0; j < q_; ++j) s += b[j] * u[j];
    return s;
  }

 private:
  std::size_t n_, p_, K_, q_;
  DesignScale scale_;
  const double* X_;
  std::vector<double> U_;
};

// ---------------------------------------------------------------------------------------------
// Standard errors of the K estimates psi at one time, of the differences from value 0 and of the log ratios (delta method), from the
// influences phi (n x K), whose sum with the case weights is zero. cw: the data in which subject i is repeated cw_i times (sum of cw_i phi_i^2).
// cluster (codes 0..C-1, or null): the influences are added within clusters first (Lee, Wei & Amato 1992).
// ---------------------------------------------------------------------------------------------
inline void influence_se(std::size_t n, std::size_t K, const double* phi, const double* psi, const double* cw, const int* cluster, std::size_t C,
                         std::vector<double>& work, double* se, double* diff_se, double* lratio_se) {
  const double* v = phi;
  std::size_t m = n;
  if (cluster) {
    work.assign(C * K, 0.0);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t a = 0; a < K; ++a) work[static_cast<std::size_t>(cluster[i]) * K + a] += (cw ? cw[i] : 1.0) * phi[i * K + a];
    v = work.data(); m = C;
  }
  for (std::size_t a = 0; a < K; ++a) {
    double s = 0.0, sd = 0.0, sl = 0.0;
    const bool ratio = a > 0 && psi[a] > 0.0 && psi[0] > 0.0;
    for (std::size_t i = 0; i < m; ++i) {
      const double c = cw && !cluster ? cw[i] : 1.0, x = v[i * K + a], x0 = v[i * K];
      s += c * x * x;
      if (a > 0) sd += c * (x - x0) * (x - x0);
      if (ratio) { const double l = x / psi[a] - x0 / psi[0]; sl += c * l * l; }
    }
    se[a] = std::sqrt(s);
    if (a > 0) { diff_se[a - 1] = std::sqrt(sd); lratio_se[a - 1] = ratio ? std::sqrt(sl) : kNaN; }
  }
}

// ---------------------------------------------------------------------------------------------
// Weighted Aalen-Johansen estimate of the cumulative incidence of cause k of one group, as weighted_cif(), with the derivative of the estimate
// with respect to the weight of every subject (the infinitesimal jackknife; the first-order term of the pseudo-observations of Zeng, Li, Hu &
// Li 2023, Stat Sin 33:2161-2184, Theorem 1). With lambda = d / Y and lambda_k = d_k / Y at an event time, the derivatives follow
//   dlambda = (1{event of i} - 1{i at risk} lambda) / Y,  dF += dS lambda_k + S(t-) dlambda_k,  dS = dS (1 - lambda) - S(t-) dlambda
// (product rule applied to the estimator of Aalen & Johansen 1978). The recursion is the same for all subjects at risk, and for all that have left,
// so that it is run once and every subject needs its first and last event time only: O(n log n + n times).
// ---------------------------------------------------------------------------------------------
class WeightedIncidence {
 public:
  WeightedIncidence(std::size_t n, const double* time, const int* status, const double* entry, const double* w, int k) : n_(n), lo_(n), hi_(n), dS_(n, 0.0), dF_(n, 0.0) {
    event_positions(n, time, status, et_, hi_);
    const std::size_t m = et_.size();
    std::vector<double> Y(m + 1, 0.0), d(m, 0.0), dk(m, 0.0), left(m + 1, 0.0);
    std::vector<long> at(m + 1, 0);
    for (std::size_t i = 0; i < n; ++i) {
      lo_[i] = entry ? static_cast<std::size_t>(std::upper_bound(et_.begin(), et_.end(), entry[i]) - et_.begin()) : 0;
      if (hi_[i] > lo_[i]) {
        Y[hi_[i] - 1] += w[i]; ++at[hi_[i] - 1];
        if (lo_[i] > 0) { left[lo_[i] - 1] += w[i]; --at[lo_[i] - 1]; }
      }
      if (status[i] > 0) {
        const std::size_t j = hi_[i] - 1;
        d[j] += w[i];
        if (status[i] == k) dk[j] += w[i];
      }
    }
    double in = 0.0, gone = 0.0;
    long count = 0;
    for (std::size_t j = m; j-- > 0;) {
      in += Y[j]; count += at[j]; gone += left[j];
      Y[j] = count > 0 ? in - gone : 0.0;
    }
    // position 0 of the arrays: before the first event time
    S_.assign(m + 1, 1.0); F_.assign(m + 1, 0.0); pS_.assign(m + 1, 0.0); pF_.assign(m + 1, 0.0);
    std::vector<double> jump(m + 1, 0.0);           // S(t-) / Y
    for (std::size_t j = 0; j < m; ++j) {
      const bool ok = Y[j] > 0.0;
      const double h = ok ? d[j] / Y[j] : 0.0, hk = ok ? dk[j] / Y[j] : 0.0;
      jump[j + 1] = ok ? S_[j] / Y[j] : 0.0;
      F_[j + 1] = F_[j] + S_[j] * hk;
      S_[j + 1] = S_[j] * (1.0 - h);
      pF_[j + 1] = pF_[j] + pS_[j] * hk - jump[j + 1] * hk;
      pS_[j + 1] = pS_[j] * (1.0 - h) + jump[j + 1] * h;
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (hi_[i] <= lo_[i]) continue;
      at_risk(i, hi_[i], dS_[i], dF_[i]);
      if (status[i] > 0) { dS_[i] -= jump[hi_[i]]; if (status[i] == k) dF_[i] += jump[hi_[i]]; }
    }
  }
  std::size_t position(double t) const { return static_cast<std::size_t>(std::upper_bound(et_.begin(), et_.end(), t) - et_.begin()); }
  double estimate(std::size_t j) const { return F_[j]; }
  double final_estimate() const { return F_.back(); }
  bool never(std::size_t i) const { return hi_[i] <= lo_[i]; }          // at risk at no event time
  bool from_start(std::size_t i) const { return lo_[i] == 0; }
  std::size_t last(std::size_t i) const { return hi_[i]; }              // the number of event times at which the subject was at risk or before its entry
  double at_risk_derivative(std::size_t j) const { return pF_[j]; }     // the same for all subjects at risk from the start
  // the derivative from event time last(i) on, when subject i has left: alpha + beta (F_j - F_m), F_m the last value.
  // (With one type of event and S_m = 0, alpha = 0: near the end of the curve nothing cancels.)
  void after_leaving(std::size_t i, double& alpha, double& beta) const {
    beta = S_[hi_[i]] > kGone ? dS_[i] / S_[hi_[i]] : 0.0;
    alpha = dF_[i] + beta * (F_.back() - F_[hi_[i]]);
  }
  double derivative(std::size_t i, std::size_t j) const {
    if (hi_[i] <= lo_[i] || j <= lo_[i]) return 0.0;
    double s = 0.0, f = 0.0;
    if (j < hi_[i]) { at_risk(i, j, s, f); return f; }
    return dF_[i] + (S_[hi_[i]] > kGone ? dS_[i] * (F_[j] - F_[hi_[i]]) / S_[hi_[i]] : 0.0);
  }

 private:
  static constexpr double kGone = 1e-12;            // a survival that is zero up to rounding: nothing follows from it
  // state after event time j (1-based) of a subject at risk since lo_: the common path less the part before its entry
  void at_risk(std::size_t i, std::size_t j, double& s, double& f) const {
    const std::size_t l = lo_[i];
    s = pS_[j]; f = pF_[j];
    if (l == 0) return;
    if (!(S_[l] > kGone)) { s = f = 0.0; return; }
    s -= pS_[l] * S_[j] / S_[l];
    f -= pF_[l] + pS_[l] * (F_[j] - F_[l]) / S_[l];
  }
  std::size_t n_;
  std::vector<std::size_t> lo_, hi_;
  std::vector<double> dS_, dF_, et_, S_, F_, pS_, pF_;
};

// ---------------------------------------------------------------------------------------------
// The weighted estimate of the cumulative incidence of cause k in every group at the times tt, its standard errors and those of the contrasts.
// w: the weights of balancing_weights() (they multiply the case weights cw); X (n x p, with an intercept column), P (n x K): the design and the
// probabilities of the treatment model; X null: the probabilities are treated as known. A weight that was truncated does not depend on the treatment
// model (the limits are treated as fixed). Two groups, no censoring: the sandwich variance of Mao, Li & Greene (2019).
// With censoring, delayed entry and competing risks: the infinitesimal jackknife in place of the residual of the mean (extension, project rule
// 10(c): checked against PSweight without censoring, the numerical derivative, the bootstrap and by Monte Carlo).
// ---------------------------------------------------------------------------------------------
inline int balanced_cif(std::size_t n, std::size_t p, std::size_t K, const double* X, const double* P, const int* arm, const double* time, const int* status,
                        const double* entry, int k, Target target, std::size_t focal, const double* w, const double* cw, const int* cluster, std::size_t nt,
                        const double* tt, double* psi, double* se, double* diff_se, double* lratio_se) {
  std::vector<std::vector<std::size_t>> own(K);
  for (std::size_t i = 0; i < n; ++i) own[static_cast<std::size_t>(arm[i])].push_back(i);
  std::vector<WeightedIncidence> groups;
  groups.reserve(K);
  for (std::size_t a = 0; a < K; ++a) {
    const auto& id = own[a];
    if (id.empty()) return -3;
    std::vector<double> t(id.size()), e(entry ? id.size() : 0), v(id.size());
    std::vector<int> s(id.size());
    for (std::size_t r = 0; r < id.size(); ++r) {
      t[r] = time[id[r]]; s[r] = status[id[r]]; v[r] = w[id[r]] * (cw ? cw[id[r]] : 1.0);
      if (entry) e[r] = entry[id[r]];
    }
    groups.emplace_back(id.size(), t.data(), s.data(), entry ? e.data() : nullptr, v.data(), k);
  }
  std::vector<double> dw;                            // derivatives of the weights with respect to the linear predictors
  std::unique_ptr<TreatmentScore> score;
  if (X) {
    score = std::make_unique<TreatmentScore>(n, p, K, X, P, arm, cw);
    dw.assign(n * (K - 1), 0.0);
    std::vector<double> dh(K - 1), full;
    balancing_weights(n, K, P, arm, target, focal, 0.0, full, cw);
    for (std::size_t i = 0; i < n; ++i) {
      if (std::fabs(w[i] - full[i]) > 1e-9 * full[i]) continue;      // truncated
      const double* e = P + i * K;
      const std::size_t a = static_cast<std::size_t>(arm[i]);
      tilting_derivative(K, e, target, tilting(K, e, target, focal), dh.data());
      weight_derivative(K, e, a, target, focal, w[i], dh.data(), dw.data() + i * (K - 1));
    }
  }
  std::size_t C = 0;
  if (cluster) for (std::size_t i = 0; i < n; ++i) C = std::max(C, static_cast<std::size_t>(cluster[i]) + 1);
  // Without clusters the sums of squares of the influences need no pass over all subjects at every time. The influence on group a is
  //   phi_ia = w_i g_ia (i in group a) + b_a' U_i,   b_a = sum over the group of c_i g_ia d(w_i) / d(beta),
  // so that sum_i c_i (s_a phi_ia - s_0 phi_i0)^2 = s_a^2 A_a + s_0^2 A_0 + 2 d' (s_a X_a - s_0 X_0) + d' M d, with d = s_a b_a - s_0 b_0, A_a = sum c w^2 g^2,
  // X_a = sum c w g U and M = sum c U U' (the square written out; the groups have no subject in common). A subject that is still at risk has the g of all
  // others at risk, whose coefficients are added up once; that of a subject that has left is linear in F(t), whose sums are added up once, too, so
  // that the number of times hardly matters. Where the terms cancel to less than 1e-6 of their size the influences are formed one by one.
  std::vector<char> direct(nt, cluster ? 1 : 0);
  if (!cluster) {
    const std::size_t q = score ? score->size() : 0, len = 2 * q + 1;
    const std::vector<double> G = score ? score->gram(cw) : std::vector<double>();
    std::vector<std::size_t> o(nt);
    std::iota(o.begin(), o.end(), 0);
    std::sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return tt[x] < tt[y]; });
    std::vector<double> sum(K * nt * len, 0.0), est(K * nt), v(len), d(q), xx(q);
    std::vector<std::size_t> at(nt);
    for (std::size_t a = 0; a < K; ++a) {
      double* S = sum.data() + a * nt * len;                             // S[j]: the times in increasing order
      for (std::size_t j = 0; j < nt; ++j) { at[j] = groups[a].position(tt[o[j]]); est[a * nt + j] = groups[a].estimate(at[j]); }
      const std::size_t wide = 4 * q + 3;
      std::vector<double> risk((nt + 1) * len, 0.0), gone(nt * wide, 0.0);
      for (std::size_t r = 0; r < own[a].size(); ++r) {
        const std::size_t i = own[a][r];
        const double c = cw ? cw[i] : 1.0;
        if (score) score->coefficients(i, c, w[i], dw.data() + i * (K - 1), v.data());
        v[2 * q] = c * w[i] * w[i];
        const std::size_t exit = static_cast<std::size_t>(std::lower_bound(at.begin(), at.end(), groups[a].last(r)) - at.begin());
        if (exit < nt && !groups[a].never(r)) {
          double alpha, beta, *D = gone.data() + exit * wide;
          groups[a].after_leaving(r, alpha, beta);
          for (std::size_t k = 0; k < 2 * q; ++k) { D[k] += alpha * v[k]; D[2 * q + k] += beta * v[k]; }
          D[4 * q] += alpha * alpha * v[2 * q]; D[4 * q + 1] += alpha * beta * v[2 * q]; D[4 * q + 2] += beta * beta * v[2 * q];
        }
        if (groups[a].from_start(r)) {
          double* R = risk.data() + exit * len;
          for (std::size_t k = 0; k < len; ++k) R[k] += v[k];
          continue;
        }
        for (std::size_t j = 0; j < exit; ++j) {
          const double g = groups[a].derivative(r, at[j]);
          if (g == 0.0) continue;
          double* s = S + j * len;
          for (std::size_t k = 0; k < 2 * q; ++k) s[k] += g * v[k];
          s[2 * q] += g * g * v[2 * q];
        }
      }
      for (std::size_t j = 0; j < nt; ++j) {
        double *D = gone.data() + j * wide, *s = S + j * len;
        if (j > 0) for (std::size_t k = 0; k < wide; ++k) D[k] += gone[(j - 1) * wide + k];
        const double F = est[a * nt + j] - groups[a].final_estimate();
        for (std::size_t k = 0; k < 2 * q; ++k) s[k] += D[k] + F * D[2 * q + k];
        const double g2 = D[4 * q] + 2.0 * F * D[4 * q + 1] + F * F * D[4 * q + 2];
        if (g2 < 1e-6 * (D[4 * q] + F * F * D[4 * q + 2])) direct[o[j]] = 1;             // alpha and beta F cancel: nearly the same outcome for all
        s[2 * q] += std::fmax(g2, 0.0);
      }
      for (std::size_t j = nt; j-- > 0;) {
        double* R = risk.data() + j * len;
        const double* later = R + len;
        for (std::size_t k = 0; k < len; ++k) R[k] += later[k];
        const double g = groups[a].at_risk_derivative(at[j]);
        double* s = S + j * len;
        for (std::size_t k = 0; k < 2 * q; ++k) s[k] += g * later[k];
        s[2 * q] += g * g * later[2 * q];
      }
    }
    for (std::size_t j = 0; j < nt; ++j) {
      const std::size_t to = o[j];
      bool exact = true;
      auto root = [&](std::size_t a, double sa, double s0) {             // of sum c (sa phi_a - s0 phi_0)^2
        const double *u = sum.data() + (a * nt + j) * len, *z = sum.data() + j * len;
        const double A = sa * sa * u[2 * q] + s0 * s0 * z[2 * q];
        double cross = 0.0, square = 0.0;
        for (std::size_t k = 0; k < q; ++k) { d[k] = sa * u[k] - (s0 != 0.0 ? s0 * z[k] : 0.0); xx[k] = sa * u[q + k] - (s0 != 0.0 ? s0 * z[q + k] : 0.0); cross += d[k] * xx[k]; }
        for (std::size_t k = 0; k < q; ++k) { double m = 0.0; for (std::size_t l = 0; l < q; ++l) m += G[k * q + l] * d[l]; square += d[k] * m; }
        const double total = A + 2.0 * cross + square;
        if (total < 1e-6 * (A + square)) exact = false;
        return std::sqrt(std::fmax(total, 0.0));
      };
      for (std::size_t a = 0; a < K; ++a) {
        psi[a * nt + to] = est[a * nt + j];
        se[a * nt + to] = root(a, 1.0, 0.0);
        if (a > 0) {
          const double pa = est[a * nt + j], p0 = est[j];
          diff_se[(a - 1) * nt + to] = root(a, 1.0, 1.0);
          lratio_se[(a - 1) * nt + to] = pa > 0.0 && p0 > 0.0 ? root(a, 1.0 / pa, 1.0 / p0) : kNaN;
        }
      }
      if (!exact) direct[to] = 1;
    }
  }
  if (std::none_of(direct.begin(), direct.end(), [](char v) { return v != 0; })) return 0;
  std::vector<double> phi(n * K), b(score ? score->size() : 0), work, ps(K), s1(K), sd(K), sl(K);
  for (std::size_t j = 0; j < nt; ++j) {
    if (!direct[j]) continue;
    std::fill(phi.begin(), phi.end(), 0.0);
    for (std::size_t a = 0; a < K; ++a) {
      const std::size_t at = groups[a].position(tt[j]);
      ps[a] = groups[a].estimate(at);
      std::fill(b.begin(), b.end(), 0.0);
      for (std::size_t r = 0; r < own[a].size(); ++r) {
        const std::size_t i = own[a][r];
        const double g = groups[a].derivative(r, at);
        phi[i * K + a] = w[i] * g;
        if (score) score->add(i, (cw ? cw[i] : 1.0) * g, dw.data() + i * (K - 1), b.data());
      }
      if (score) for (std::size_t i = 0; i < n; ++i) phi[i * K + a] += score->correction(i, b.data());
    }
    influence_se(n, K, phi.data(), ps.data(), cw, cluster, C, work, s1.data(), sd.data(), sl.data());
    for (std::size_t a = 0; a < K; ++a) {
      psi[a * nt + j] = ps[a]; se[a * nt + j] = s1[a];
      if (a > 0) { diff_se[(a - 1) * nt + j] = sd[a - 1]; lratio_se[(a - 1) * nt + j] = sl[a - 1]; }
    }
  }
  return 0;
}

}  // namespace survcore
