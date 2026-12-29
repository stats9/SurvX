// survcore: covariates far from zero in the direct models of the cumulative incidence (directcif.hpp, directcif_weighted.hpp, directcif_constrained.hpp).
//
// The linear predictor x'beta has no intercept of its own: the baseline describes subjects with x = 0. When a covariate lies far
// from zero (a calendar year, a laboratory value with a small spread) the baseline is an extrapolation to x = 0, its parameters are
// almost linear functions of beta and Newton-Raphson steps stall before the maximum. For the families below a shift of the
// covariates is absorbed exactly by the baseline,
//   exp{(x - c)'beta} u_c(t) = exp(x'beta) u(t)   with   log u(t) = log u_c(t) - c'beta,
//     Gompertz, three-parameter Gompertz:  log tau    = log tau_c    - c'beta
//     Weibull, u = (lambda t)^kappa:       log lambda = log lambda_c - c'beta / kappa
//     spline of log time:                  gamma_0    = gamma_0c     - c'beta
// so the fit works with X - c and is expressed for X afterwards. It is a reparametrisation of the same likelihood, not a change of
// the model: the maximum maps to the maximum, and since the score is zero there, the inverse information and the sandwich variances
// map with the Jacobian J of the map, V = J V_c J' (the argument of cond_uncentre() in directcif_constrained.hpp). A covariate column v of
// a baseline parameter q_j enters as q_j + v zeta and is absorbed by q_j in the same way.
// The mixture baselines and the modified logistic baseline are not closed under a shift (p G(t) raised to a power is not of the form
// p' G(t)): there the choice of the origin is part of the model, nothing is centred, and far_columns() lets the callers say so.
//
// Nearly collinear covariates (a column that keeps less than a thousandth of its length after projection on the columns before it, the
// criterion of condition_columns(), scaling.hpp) are replaced by orthogonal ones, X = Q R, for every baseline: x'beta = q'(R beta) is
// linear in beta and leaves the origin of the covariates where it is.
#ifndef SURVCORE_DIRECT_CENTRE_HPP
#define SURVCORE_DIRECT_CENTRE_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "survcore/directcif.hpp"
#include "survcore/scaling.hpp"

namespace survcore {

// Mean of every column whose mean exceeds 16 standard deviations, 0 for the others (the criterion of condition_columns(), scaling.hpp).
inline std::vector<double> far_columns(std::size_t n, std::size_t p, const double* X) {
  std::vector<double> c(p, 0.0);
  if (!X || n < 2) return c;
  for (std::size_t j = 0; j < p; ++j) {
    long double s = 0.0L;
    for (std::size_t i = 0; i < n; ++i) s += X[i * p + j];
    const double m = static_cast<double>(s / static_cast<long double>(n));
    double v = 0.0;
    for (std::size_t i = 0; i < n; ++i) { const double d = X[i * p + j] - m; v += d * d; }
    if (std::isfinite(m) && std::isfinite(v) && v > 0.0 && m * m * static_cast<double>(n) > 256.0 * v) c[j] = m;
  }
  return c;
}

inline bool base_absorbs_shift(int b) { return b == BASE_GOMPERTZ || b == BASE_GOMPERTZ3 || b == BASE_WEIBULL || b == BASE_SPLINE; }

class DirectCentre {
 public:
  // extra: positions of intercepts after the block of the direct model, each followed by the p coefficients of the covariates (the
  // shares of the constrained model, log odds gamma_k + x'delta_k: gamma_k = gamma_kc - c'delta_k)
  DirectCentre(const DirectSpec& s, std::size_t n, const double* X, const double* V, std::vector<std::size_t> extra = {})
      : s_(s), X_(X), V_(V), extra_(std::move(extra)) {
    centre(n);
    orthogonal(n);
  }
  bool any() const { return any_; }
  const double* X() const { return X_; }
  const double* V() const { return V_; }
  const std::vector<double>& jacobian() const { return J_; }   // after from_centred()

  void to_centred(std::vector<double>& th) const {
    if (any_ && !c_.empty()) map(th, 1.0, nullptr);
    for (std::size_t b : blocks()) coef_to_scaled(q_, 0, th.data() + b);
  }
  // parameters for X and V themselves, and the Jacobian of that map (kept for the variances)
  void from_centred(std::vector<double>& th) {
    if (!any_) return;
    P_ = th.size();
    J_.assign(P_ * P_, 0.0);
    for (std::size_t a = 0; a < P_; ++a) J_[a * P_ + a] = 1.0;
    for (std::size_t b : blocks()) coef_from_scaled(q_, 0, th.data() + b);
    if (!c_.empty()) map(th, -1.0, J_.data());
    if (!q_.any) return;
    const std::size_t p = s_.p;                             // chain rule: the columns of every beta times d beta / d (R beta)
    std::vector<double> D(p * p), r(p);
    for (std::size_t j = 0; j < p; ++j) {
      std::fill(r.begin(), r.end(), 0.0);
      r[j] = 1.0;
      coef_from_scaled(q_, 0, r.data());
      for (std::size_t i = 0; i < p; ++i) D[i * p + j] = r[i];
    }
    for (std::size_t b : blocks())
      for (std::size_t a = 0; a < P_; ++a) {
        double* row = &J_[a * P_ + b];
        for (std::size_t j = 0; j < p; ++j) { r[j] = 0.0; for (std::size_t i = 0; i <= j; ++i) r[j] += row[i] * D[i * p + j]; }
        for (std::size_t j = 0; j < p; ++j) row[j] = r[j];
      }
  }
  void variance(double* A) const {                         // J A J'
    if (!any_ || !A) return;
    std::vector<double> B(P_ * P_, 0.0);
    for (std::size_t a = 0; a < P_; ++a)
      for (std::size_t c = 0; c < P_; ++c) { const double j = J_[a * P_ + c]; if (j != 0.0) for (std::size_t b = 0; b < P_; ++b) B[a * P_ + b] += j * A[c * P_ + b]; }
    for (std::size_t a = 0; a < P_; ++a)
      for (std::size_t b = 0; b < P_; ++b) { double v = 0.0; for (std::size_t c = 0; c < P_; ++c) if (J_[b * P_ + c] != 0.0) v += B[a * P_ + c] * J_[b * P_ + c]; A[a * P_ + b] = v; }
  }
  void rows(double* R, std::size_t m) const {              // rows of influences on the parameters: r J'
    if (!any_ || !R) return;
    std::vector<double> r(P_);
    for (std::size_t i = 0; i < m; ++i) {
      double* x = R + i * P_;
      for (std::size_t a = 0; a < P_; ++a) { r[a] = 0.0; for (std::size_t c = 0; c < P_; ++c) if (J_[a * P_ + c] != 0.0) r[a] += x[c] * J_[a * P_ + c]; }
      for (std::size_t a = 0; a < P_; ++a) x[a] = r[a];
    }
  }

 private:
  void centre(std::size_t n) {
    bool weibull = false;
    for (int b : s_.baseline) { if (!base_absorbs_shift(b)) return; weibull = weibull || b == BASE_WEIBULL; }
    if (weibull && s_.nv > 0 && !indicators(n)) return;
    c_ = far_columns(n, s_.p, X_);
    d_.assign(s_.nv, 0.0);
    if (!weibull && s_.nv > 0) d_ = far_columns(n, s_.nv, V_);
    any_ = shift(n, s_.p, X_, c_, Xc_);
    if (any_) X_ = Xc_.data();
    if (shift(n, s_.nv, V_, d_, Vc_)) { V_ = Vc_.data(); any_ = true; }
  }
  void orthogonal(std::size_t n) {
    if (s_.p < 2 || !X_) return;
    q_ = orthogonal_columns(n, s_.p, X_);
    if (!q_.any) return;
    X_ = q_.X.data();
    any_ = true;
  }
  // first position of every vector of p covariate effects
  std::vector<std::size_t> blocks() const {
    std::vector<std::size_t> b;
    if (!q_.any) return b;
    for (int k = 0; k < s_.K; ++k) b.push_back(s_.offset(k) + s_.nbase(k) + (s_.alpha_free[k] ? 1 : 0));
    for (std::size_t a : extra_) b.push_back(a + 1);
    return b;
  }
  static bool shift(std::size_t n, std::size_t p, const double* A, const std::vector<double>& c, std::vector<double>& out) {
    bool any = false;
    for (double v : c) any = any || v != 0.0;
    if (!any) return false;
    out.resize(n * p);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < p; ++j) out[i * p + j] = A[i * p + j] - c[j];
    return true;
  }
  // Weibull with covariates of its parameters: c'beta / kappa_i can be absorbed when kappa_i takes one value per group, that is for
  // disjoint indicators (strata) that act on log lambda wherever they act on log kappa
  bool indicators(std::size_t n) const {
    for (std::size_t i = 0; i < n; ++i) {
      int one = 0;
      for (std::size_t v = 0; v < s_.nv; ++v) { const double x = V_[i * s_.nv + v]; if (x == 1.0) ++one; else if (x != 0.0) return false; }
      if (one > 1) return false;
    }
    for (int k = 0; k < s_.K; ++k) {
      if (s_.baseline[k] != BASE_WEIBULL) continue;
      const std::size_t r = s_.vrow0(k);
      for (std::size_t v = 0; v < s_.nv; ++v) if (s_.vuse[(r + 1) * s_.nv + v] && !s_.vuse[r * s_.nv + v]) return false;
    }
    return true;
  }
  // sign -1: from the centred to the original covariates; +1: the inverse. beta and zeta of the shape parameters are not changed by the map.
  void map(std::vector<double>& th, double sign, double* J) const {
    const std::size_t P = th.size(), p = s_.p, nv = s_.nv;
    auto add = [&](std::size_t at, std::size_t first, double by) {       // th[at] += sign by c'th[first...]
      double e = 0.0;
      for (std::size_t j = 0; j < p; ++j) e += c_[j] * th[first + j];
      th[at] += sign * by * e;
      if (J) for (std::size_t j = 0; j < p; ++j) J[at * P + first + j] += sign * by * c_[j];
      return e;
    };
    for (int k = 0; k < s_.K; ++k) {
      const std::size_t o = s_.offset(k), nb = s_.nbase(k), b = o + nb + (s_.alpha_free[k] ? 1 : 0), r = s_.vrow0(k);
      if (s_.baseline[k] == BASE_WEIBULL) {
        std::vector<std::size_t> z0(nv, P), z1(nv, P);                  // positions of zeta for log lambda and log kappa (P: none)
        std::size_t z = b + p;
        for (std::size_t j = 0; j < nb; ++j) for (std::size_t v = 0; v < nv; ++v) if (s_.vuse[(r + j) * nv + v]) (j == 0 ? z0 : z1)[v] = z++;
        const double i0 = std::exp(-th[o + 1]);                          // 1 / kappa
        const double e = add(o, b, i0);
        if (J) J[o * P + o + 1] -= sign * e * i0;
        for (std::size_t v = 0; v < nv; ++v) {
          if (z0[v] == P) continue;
          const double iv = z1[v] == P ? i0 : i0 * std::exp(-th[z1[v]]);
          add(z0[v], b, iv - i0);
          if (J) { J[z0[v] * P + o + 1] -= sign * e * (iv - i0); if (z1[v] != P) J[z0[v] * P + z1[v]] -= sign * e * iv; }
        }
        continue;
      }
      add(o + base_level_index(s_.baseline[k]), b, 1.0);
      std::size_t z = b + p;
      for (std::size_t j = 0; j < nb; ++j)
        for (std::size_t v = 0; v < nv; ++v) {
          if (!s_.vuse[(r + j) * nv + v]) continue;
          th[o + j] += sign * d_[v] * th[z];
          if (J) J[(o + j) * P + z] += sign * d_[v];
          ++z;
        }
    }
    for (std::size_t a : extra_) add(a, a + 1, 1.0);
  }

  DirectSpec s_;
  const double* X_;
  const double* V_;
  std::vector<std::size_t> extra_;
  std::vector<double> c_, d_, Xc_, Vc_, J_;
  ColumnScale q_;
  std::size_t P_ = 0;
  bool any_ = false;
};

}  // namespace survcore

#endif  // SURVCORE_DIRECT_CENTRE_HPP
