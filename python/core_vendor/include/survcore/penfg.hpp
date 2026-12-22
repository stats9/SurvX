// survcore: penalised Fine-Gray regression (plan R10c, ADR-033). The descent is written for any log pseudo-likelihood with the
// interface eval(beta, out, need_hess) of newton.hpp, so that every data modifier of sc_fg_fit is served.
//
// Objective, maximised:  (1/N) l(beta) - sum_j q_j p_lambda(|beta_j|),  N the sum of the case weights.
// Sources:
//   * Fu, Parikh & Zhou (2017), Lifetime Data Anal 23:353-376: the objective (eq. 3), LASSO, adaptive LASSO, SCAD and MCP for the
//     proportional subdistribution hazards model, sandwich variance (eq. 11), BIC and degrees of freedom (eq. 12).
//   * Simon, Friedman, Hastie & Tibshirani (2011), J Stat Softw 39(5): quadratic approximation and cyclic coordinate descent
//     (sec. 2.1, 2.2, eq. 4-5), path from the largest lambda with warm starts (sec. 2.3), cross-validated partial likelihood
//     (eq. 11). Friedman, Hastie & Tibshirani (2010), J Stat Softw 33(1): elastic net, standardised columns.
//   * Breheny & Huang (2011), Ann Appl Stat 5:232-253: coordinate descent for MCP and SCAD (sec. 2), local convexity (sec. 4).
//   * Fan & Li (2001), J Am Stat Assoc 96:1348 (SCAD); Zhang (2010), Ann Stat 38:894 (MCP); Zou (2006), J Am Stat Assoc
//     101:1418 (adaptive LASSO); Zou & Hastie (2005), J R Stat Soc B 67:301 (elastic net).
// The working set (descent on the columns that are non-zero or violate the stationarity conditions, then a check of all columns)
// is a computational device: the solution is defined by those conditions.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>
#include "linalg.hpp"
#include "newton.hpp"

namespace survcore {

enum PenType : int { PEN_LASSO = 0, PEN_RIDGE = 1, PEN_ENET = 2, PEN_ALASSO = 3, PEN_SCAD = 4, PEN_MCP = 5 };

struct Penalty {
  int type = PEN_LASSO;
  double alpha = 1.0, gamma = 3.7;
  // p_lambda(t), t >= 0 (Fu et al. 2017, sec. 3; Fan & Li 2001 eq. (2.7) integrated; Zhang 2010 eq. (2.1))
  double value(double t, double lam) const {
    switch (type) {
      case PEN_RIDGE: return 0.5 * lam * t * t;
      case PEN_ENET: return lam * (alpha * t + 0.5 * (1.0 - alpha) * t * t);
      case PEN_SCAD:
        if (t <= lam) return lam * t;
        if (t <= gamma * lam) return (2.0 * gamma * lam * t - t * t - lam * lam) / (2.0 * (gamma - 1.0));
        return 0.5 * lam * lam * (gamma + 1.0);
      case PEN_MCP:
        if (t <= gamma * lam) return lam * t - t * t / (2.0 * gamma);
        return 0.5 * gamma * lam * lam;
      default: return lam * t;
    }
  }
  // p'_lambda(t) for t > 0; at t = 0 the right derivative
  double deriv(double t, double lam) const {
    switch (type) {
      case PEN_RIDGE: return lam * t;
      case PEN_ENET: return lam * (alpha + (1.0 - alpha) * t);
      case PEN_SCAD:
        if (t <= lam) return lam;
        if (t < gamma * lam) return (gamma * lam - t) / (gamma - 1.0);
        return 0.0;
      case PEN_MCP: return std::fmax(lam - t / gamma, 0.0);
      default: return lam;
    }
  }
  // exact minimiser of v/2 b^2 - z b + q p_lambda(|b|) (v > 0): on every piece of the penalty the function is a quadratic in
  // |b|; the best of the constrained minimisers is taken (ties: the smallest |b|). With v = 1 this is the soft, firm and SCAD
  // thresholding of Breheny & Huang (2011), sec. 2.
  double update(double z, double v, double q, double lam) const {
    const double az = std::fabs(z), inf = std::numeric_limits<double>::infinity();
    double best = 0.0, bval = 0.0;
    auto piece = [&](double lo, double hi, double c2, double c1) {   // penalty slope c1 + c2 t on [lo, hi]
      const double a = v + q * c2, b = az - q * c1;
      double cand[3] = {lo, hi, lo};
      if (a > 0.0) cand[2] = std::fmin(std::fmax(b / a, lo), hi);
      for (double t : cand) {
        if (!(t < inf)) continue;
        const double val = 0.5 * v * t * t - az * t + q * value(t, lam);
        if (val < bval || (val == bval && t < best)) { bval = val; best = t; }
      }
    };
    switch (type) {
      case PEN_RIDGE: piece(0.0, inf, lam, 0.0); break;
      case PEN_ENET: piece(0.0, inf, lam * (1.0 - alpha), lam * alpha); break;
      case PEN_SCAD:
        piece(0.0, lam, 0.0, lam);
        piece(lam, gamma * lam, -1.0 / (gamma - 1.0), gamma * lam / (gamma - 1.0));
        piece(gamma * lam, inf, 0.0, 0.0);
        break;
      case PEN_MCP:
        piece(0.0, gamma * lam, -1.0 / gamma, lam);
        piece(gamma * lam, inf, 0.0, 0.0);
        break;
      default: piece(0.0, inf, 0.0, lam); break;
    }
    return z < 0.0 ? -best : best;
  }
};

struct PenModel {
  virtual ~PenModel() = default;
  virtual void eval(const std::vector<double>& beta, Eval& out, bool need_hess) const = 0;
};

// the likelihood restricted to a set of (standardised) columns, the other coefficients being zero
struct PenFamily {
  virtual ~PenFamily() = default;
  virtual std::unique_ptr<PenModel> model(const std::vector<std::size_t>& cols) const = 0;
};

struct PenPoint {
  std::vector<double> beta;    // p, standardised columns
  std::vector<double> se;      // p, NaN unless requested and defined
  double ll = 0.0, df = 0.0, kkt = 0.0;
  int iter = 0;
  bool converged = false, convex = true;
};

class PenSolver {
 public:
  // q: penalty factors (>= 0); fixed: columns held at zero
  PenSolver(const PenFamily& fam, std::size_t p, double N, const Penalty& pen, std::vector<double> q, std::vector<char> fixed,
            int max_iter, double tol)
      : p_(p), N_(N), pen_(pen), q_(std::move(q)), fixed_(std::move(fixed)), max_iter_(max_iter), tol_(tol), fam_(fam) {
    for (std::size_t j = 0; j < p_; ++j) all_.push_back(j);
    full_ = fam_.model(all_);
  }

  double loglik_and_grad(const std::vector<double>& beta, std::vector<double>& g) const {
    Eval e;
    full_->eval(beta, e, false);
    g = e.g;
    return e.ll;
  }

  // stationarity violation of coordinate j, s = l_j / N
  double kkt_one(std::size_t j, double s, double b, double lam) const {
    if (fixed_[j]) return 0.0;
    if (b != 0.0) return std::fabs(s - (b > 0.0 ? 1.0 : -1.0) * q_[j] * pen_.deriv(std::fabs(b), lam));
    return std::fmax(0.0, std::fabs(s) - q_[j] * pen_.deriv(0.0, lam));
  }

  // largest lambda of the path (Simon et al. 2011, sec. 2.3): every penalised coefficient zero, unpenalised ones fitted. For ridge
  // and for alpha < 0.001 the value of alpha = 0.001 is used (those paths have no zero solution).
  double lambda_max() const {
    std::vector<double> beta(p_, 0.0);
    std::vector<std::size_t> free;
    for (std::size_t j = 0; j < p_; ++j) if (!fixed_[j] && q_[j] == 0.0) free.push_back(j);
    if (!free.empty()) { int it = 0; descend(free, beta, 0.0, it); }
    std::vector<double> g;
    loglik_and_grad(beta, g);
    double a = 1.0;
    if (pen_.type == PEN_RIDGE) a = 1e-3;
    if (pen_.type == PEN_ENET) a = std::fmax(pen_.alpha, 1e-3);
    double m = 0.0;
    for (std::size_t j = 0; j < p_; ++j) if (!fixed_[j] && q_[j] > 0.0) m = std::fmax(m, std::fabs(g[j] / N_) / (q_[j] * a));
    return m;
  }

  // solve at lambda, starting from pt.beta
  void solve(double lam, PenPoint& pt) const {
    std::vector<double>& beta = pt.beta;
    std::vector<double> g;
    std::vector<char> in(p_, 0);
    pt.iter = 0;
    pt.converged = false;
    for (int round = 0; round < 100; ++round) {
      pt.ll = loglik_and_grad(beta, g);
      if (!std::isfinite(pt.ll)) break;
      pt.kkt = 0.0;
      bool added = false;
      for (std::size_t j = 0; j < p_; ++j) {
        if (fixed_[j]) continue;
        const double v = kkt_one(j, g[j] / N_, beta[j], lam);
        pt.kkt = std::fmax(pt.kkt, v);
        if (!in[j] && (beta[j] != 0.0 || q_[j] == 0.0 || v > tol_)) { in[j] = 1; added = true; }
      }
      if (pt.kkt <= tol_) { pt.converged = true; break; }
      if (!added && round > 0 && pt.iter >= max_iter_) break;
      std::vector<std::size_t> W;
      for (std::size_t j = 0; j < p_; ++j) if (in[j]) W.push_back(j);
      if (W.empty()) break;
      const int before = pt.iter;
      descend(W, beta, lam, pt.iter);
      if (!added && pt.iter == before) break;
    }
  }

  // log-likelihood, degrees of freedom, local convexity and (se = true) the standard errors of Fu et al. eq. (11) at pt.beta
  void summarise(double lam, PenPoint& pt, bool se, bool trace_df = true) const {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    pt.se.assign(p_, nan);
    pt.convex = true;
    std::vector<std::size_t> A;
    for (std::size_t j = 0; j < p_; ++j) if (!fixed_[j] && (pt.beta[j] != 0.0 || q_[j] == 0.0)) A.push_back(j);
    std::vector<double> g;
    pt.ll = loglik_and_grad(pt.beta, g);
    pt.df = 0.0;
    const std::size_t k = A.size();
    if (k == 0) return;
    const bool trace = pen_.type == PEN_RIDGE || pen_.type == PEN_ENET;
    const bool concave = pen_.type == PEN_SCAD || pen_.type == PEN_MCP;
    const bool var = se && (pen_.type == PEN_ALASSO || concave);
    if (!trace) pt.df = static_cast<double>(k);
    if (trace && !trace_df) { pt.df = nan; return; }
    if (!trace && !concave && !var) return;
    auto m = fam_.model(A);
    std::vector<double> b(k);
    for (std::size_t a = 0; a < k; ++a) b[a] = pt.beta[A[a]];
    Eval e;
    m->eval(b, e, true);
    // ridge term of the local quadratic approximation, q p'(|b|) / |b| (Fu et al. 2017, eq. (8)-(10))
    std::vector<double> d(k, 0.0);
    for (std::size_t a = 0; a < k; ++a)
      if (b[a] != 0.0) d[a] = q_[A[a]] * pen_.deriv(std::fabs(b[a]), lam) / std::fabs(b[a]);
    if (concave) {                                                   // Breheny & Huang (2011), sec. 4: H/N - diag > 0
      Mat C(k);
      const double c = pen_.type == PEN_MCP ? 1.0 / pen_.gamma : 1.0 / (pen_.gamma - 1.0);
      for (std::size_t a = 0; a < k; ++a)
        for (std::size_t c2 = 0; c2 < k; ++c2) C(a, c2) = e.H(a, c2) / N_ - (a == c2 ? q_[A[a]] * c : 0.0);
      pt.convex = cholesky(C);
    }
    if (!trace && !var) return;
    Mat M(k);
    for (std::size_t a = 0; a < k; ++a)
      for (std::size_t c = 0; c < k; ++c) M(a, c) = e.H(a, c) + (a == c ? N_ * d[a] : 0.0);
    Mat L = M;
    if (!cholesky(L)) { if (trace) pt.df = nan; return; }
    const Mat Mi = chol_inverse(L);
    if (trace) {                                                     // df = tr{(H + N D)^{-1} H} (Fu et al. 2017, eq. (12))
      for (std::size_t a = 0; a < k; ++a)
        for (std::size_t c = 0; c < k; ++c) pt.df += Mi(a, c) * e.H(c, a);
    }
    if (var) {                                                       // (H + N D)^{-1} H (H + N D)^{-1} (eq. 11)
      for (std::size_t a = 0; a < k; ++a) {
        if (b[a] == 0.0) continue;
        double v = 0.0;
        for (std::size_t c = 0; c < k; ++c) {
          double t = 0.0;
          for (std::size_t c2 = 0; c2 < k; ++c2) t += e.H(c, c2) * Mi(c2, a);
          v += Mi(a, c) * t;
        }
        pt.se[A[a]] = v >= 0.0 ? std::sqrt(v) : nan;
      }
    }
  }

 private:
  double objective(double ll, const std::vector<std::size_t>& W, const std::vector<double>& b, double lam) const {
    double f = ll / N_;
    for (std::size_t a = 0; a < W.size(); ++a) f -= q_[W[a]] * pen_.value(std::fabs(b[a]), lam);
    return f;
  }

  // proximal Newton on the columns W: quadratic approximation with the information matrix, cyclic coordinate descent on it
  // (Simon et al. 2011, sec. 2.1-2.2), step halving on the penalised objective. The information matrix is kept from the previous
  // step (and the previous lambda) while the violation of the stationarity conditions at least halves: the solution is defined by
  // those conditions, which use the exact gradient; the matrix only sets the direction of the step.
  void descend(const std::vector<std::size_t>& W, std::vector<double>& beta, double lam, int& iter) const {
    const std::size_t k = W.size();
    bool fresh = false;                                                 // information matrix evaluated at the present point
    if (W != cW_) { cm_ = fam_.model(W); cW_ = W; cH_ = Mat(); }
    const PenModel& m = *cm_;
    std::vector<double> b(k), nb(k), trial(k), Hd(k);
    for (std::size_t a = 0; a < k; ++a) b[a] = beta[W[a]];
    Eval e, et;
    m.eval(b, e, false);
    auto violation = [&](const Eval& ev, const std::vector<double>& x) {
      double v = 0.0;
      for (std::size_t a = 0; a < k; ++a) v = std::fmax(v, kkt_one(W[a], ev.g[a] / N_, x[a], lam));
      return v;
    };
    double viol = violation(e, b);
    while (iter < max_iter_) {
      if (viol <= 0.5 * tol_) break;
      ++iter;
      if (cH_.n != k) { Eval h; m.eval(b, h, true); cH_ = h.H; fresh = true; }
      const Mat& H = cH_;
      nb = b;
      std::fill(Hd.begin(), Hd.end(), 0.0);                             // H (nb - b)
      auto sweep = [&](bool active_only) {
        double change = 0.0;
        for (std::size_t a = 0; a < k; ++a) {
          if (active_only && nb[a] == 0.0 && q_[W[a]] > 0.0) continue;
          const double v = H(a, a) / N_;
          if (!(v > 1e-14)) continue;
          const double z = (e.g[a] - Hd[a]) / N_ + v * nb[a];
          const double t = q_[W[a]] == 0.0 ? z / v : pen_.update(z, v, q_[W[a]], lam);
          const double d = t - nb[a];
          if (d == 0.0) continue;
          nb[a] = t;
          for (std::size_t c = 0; c < k; ++c) Hd[c] += H(c, a) * d;
          change = std::fmax(change, std::fabs(d) * v);
        }
        return change;
      };
      const double eps = std::fmax(0.1 * tol_, 1e-3 * viol);
      for (int cyc = 0; cyc < 100000; ++cyc) {                        // full sweep, then sweeps of the non-zero set
        if (sweep(false) <= eps) break;
        for (int in = 0; in < 1000; ++in) if (sweep(true) <= eps) break;
      }
      const double f0 = objective(e.ll, W, b, lam);
      double s = 1.0;
      bool ok = false;
      for (int h = 0; h < 40; ++h) {
        for (std::size_t a = 0; a < k; ++a) trial[a] = h == 0 ? nb[a] : b[a] + s * (nb[a] - b[a]);
        m.eval(trial, et, false);
        if (std::isfinite(et.ll) && objective(et.ll, W, trial, lam) >= f0 - 1e-13 * (std::fabs(f0) + 1.0)) { ok = true; break; }
        s *= 0.5;
        if (!fresh && h >= 3) break;
      }
      bool moved = false;
      if (ok) for (std::size_t a = 0; a < k; ++a) moved = moved || trial[a] != b[a];
      if (!ok || !moved) {
        if (fresh) break;
        cH_ = Mat();                                                   // retry with the matrix of the present point
        continue;
      }
      b = trial;
      std::swap(e, et);
      fresh = false;
      const double nv = violation(e, b);
      if (!(nv <= 0.5 * viol)) cH_ = Mat();
      viol = nv;
    }
    for (std::size_t a = 0; a < k; ++a) beta[W[a]] = b[a];
  }

  std::size_t p_;
  double N_;
  Penalty pen_;
  std::vector<double> q_;
  std::vector<char> fixed_;
  int max_iter_;
  double tol_;
  const PenFamily& fam_;
  std::vector<std::size_t> all_;
  std::unique_ptr<PenModel> full_;
  mutable std::unique_ptr<PenModel> cm_;     // model of the last working set, its columns and information matrix
  mutable std::vector<std::size_t> cW_;
  mutable Mat cH_;
};

}  // namespace survcore
