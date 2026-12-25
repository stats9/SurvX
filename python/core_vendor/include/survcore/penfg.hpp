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
#include "pairs.hpp"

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
  // SCAD and MCP: is there a stationary point of v/2 t^2 - z t + q p_lambda(|t|) on the piece of the penalty that holds b? (b = 0: the
  // stationarity condition |z| <= q lambda, the thresholding rule of Breheny & Huang (2011), sec. 2.) The point goes to t.
  bool local(double z, double v, double q, double lam, double b, double& t) const {
    if (b == 0.0) { t = 0.0; return std::fabs(z) <= q * lam; }
    const double u = std::fabs(b), az = b > 0.0 ? z : -z;
    double lo = 0.0, hi = gamma * lam, c1 = lam, c2 = -1.0 / gamma;                  // slope c1 + c2 t of the penalty on [lo, hi]
    if (type == PEN_SCAD) {
      if (u <= lam) { hi = lam; c2 = 0.0; } else { lo = lam; c1 = gamma * lam / (gamma - 1.0); c2 = -1.0 / (gamma - 1.0); }
    }
    if (u > gamma * lam) { lo = gamma * lam; hi = std::numeric_limits<double>::infinity(); c1 = c2 = 0.0; }
    const double a = v + q * c2, x = (az - q * c1) / a;
    if (!(a > 0.0) || !(x >= lo && x <= hi)) return false;
    t = b > 0.0 ? x : -x;
    return true;
  }
  // exact minimiser of v/2 b^2 - z b + q p_lambda(|b|) (v > 0): on every piece of the penalty the function is a quadratic in
  // |b|; the best of the constrained minimisers is taken (ties: the smallest |b|). With v = 1 this is the soft, firm and SCAD
  // thresholding of Breheny & Huang (2011), sec. 2.
  double update(double z, double v, double q, double lam) const {
    const double az = std::fabs(z), inf = std::numeric_limits<double>::infinity();
    if (type != PEN_SCAD && type != PEN_MCP) {                         // one piece with slope c1 + c2 t: soft thresholding
      const double c1 = type == PEN_RIDGE ? 0.0 : (type == PEN_ENET ? lam * alpha : lam);
      const double c2 = type == PEN_RIDGE ? lam : (type == PEN_ENET ? lam * (1.0 - alpha) : 0.0);
      const double t = az - q * c1;
      return t > 0.0 ? (z < 0.0 ? -t : t) / (v + q * c2) : 0.0;
    }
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
      case PEN_SCAD:
        piece(0.0, lam, 0.0, lam);
        piece(lam, gamma * lam, -1.0 / (gamma - 1.0), gamma * lam / (gamma - 1.0));
        piece(gamma * lam, inf, 0.0, 0.0);
        break;
      case PEN_MCP:
        piece(0.0, gamma * lam, -1.0 / gamma, lam);
        piece(gamma * lam, inf, 0.0, 0.0);
        break;
      default: break;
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

// The likelihood along a path. The present point is the last beta given to value().
struct PathLik {
  virtual ~PathLik() = default;
  // log-likelihood at beta (p values); the columns W contain every column with a non-zero coefficient
  virtual double value(const std::vector<double>& beta, const std::vector<std::size_t>& W) = 0;
  // gradient of the given columns at the present point
  virtual void grad(const std::vector<std::size_t>& cols, std::vector<double>& g) = 0;
  // information matrix of the columns W, at the present point (renew) or at a point used before; true if it is that of the present point
  virtual bool info(const std::vector<std::size_t>& W, Mat& H, bool renew) = 0;
};

// the interface for any likelihood of a PenFamily: one model with all columns and one with the columns of the last working set
class FamilyPath : public PathLik {
 public:
  FamilyPath(const PenFamily& fam, std::size_t p) : fam_(fam) {
    for (std::size_t j = 0; j < p; ++j) all_.push_back(j);
    full_ = fam_.model(all_);
  }
  double value(const std::vector<double>& beta, const std::vector<std::size_t>& W) override {
    beta_ = beta;
    if (beta_ == at_) return e_at_.ll;
    if (W.size() == all_.size()) { all_columns(); return e_at_.ll; }
    choose(W);
    sub_->eval(part(W), e_, false);
    have_ = true;
    return e_.ll;
  }
  void grad(const std::vector<std::size_t>& cols, std::vector<double>& g) override {
    if (beta_ != at_ && have_ && cols == W_) { g = e_.g; return; }
    all_columns();
    g.resize(cols.size());
    for (std::size_t a = 0; a < cols.size(); ++a) g[a] = e_at_.g[cols[a]];
  }
  bool info(const std::vector<std::size_t>& W, Mat& H, bool renew) override {
    if (renew || H_.n == 0 || W != hW_) {
      choose(W);
      Eval h;
      sub_->eval(part(W), h, true);
      H_ = h.H;
      hW_ = W;
      hat_ = beta_;
    }
    H = H_;
    return hat_ == beta_;
  }

 private:
  std::vector<double> part(const std::vector<std::size_t>& W) const {
    std::vector<double> b(W.size());
    for (std::size_t a = 0; a < W.size(); ++a) b[a] = beta_[W[a]];
    return b;
  }
  void choose(const std::vector<std::size_t>& W) { if (!sub_ || W != W_) { sub_ = fam_.model(W); W_ = W; have_ = false; } }
  void all_columns() { if (beta_ != at_) { full_->eval(beta_, e_at_, false); at_ = beta_; } }
  const PenFamily& fam_;
  std::vector<std::size_t> all_, W_, hW_;
  std::unique_ptr<PenModel> full_, sub_;
  std::vector<double> beta_, at_, hat_;
  Eval e_at_, e_;
  Mat H_;
  bool have_ = false;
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
  PenSolver(PathLik& lik, std::size_t p, double N, const Penalty& pen, std::vector<double> q, std::vector<char> fixed,
            int max_iter, double tol)
      : p_(p), N_(N), pen_(pen), q_(std::move(q)), fixed_(std::move(fixed)), max_iter_(max_iter), tol_(tol), lik_(lik) {
    for (std::size_t j = 0; j < p_; ++j) all_.push_back(j);
  }

  double loglik(const std::vector<double>& beta) const { return lik_.value(beta, all_); }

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
    loglik(beta);
    lik_.grad(all_, g);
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
    std::vector<double> g, go;
    std::vector<char> in(p_, 0);
    std::vector<std::size_t> W, out = all_;
    g.resize(p_);
    pt.iter = 0;
    pt.converged = false;
    for (int round = 0; round < 100; ++round) {
      pt.ll = loglik(beta);
      if (!std::isfinite(pt.ll)) break;
      if (!W.empty()) for (std::size_t a = 0; a < W.size(); ++a) g[W[a]] = gW_[a];
      lik_.grad(out, go);
      for (std::size_t a = 0; a < out.size(); ++a) g[out[a]] = go[a];
      pt.kkt = 0.0;
      bool added = false;
      for (std::size_t j = 0; j < p_; ++j) {
        if (fixed_[j]) continue;
        const double v = kkt_one(j, g[j] / N_, beta[j], lam);
        pt.kkt = std::fmax(pt.kkt, v);
        if (!in[j] && (beta[j] != 0.0 || q_[j] == 0.0 || v > tol_)) { in[j] = 1; added = true; }
      }
      // Columns close to entering join too, so that few rounds are needed; not for the concave penalties, whose local optimum could depend on it.
      if (added && pen_.type != PEN_SCAD && pen_.type != PEN_MCP)
        for (std::size_t j = 0; j < p_; ++j)
          if (!in[j] && !fixed_[j] && std::fabs(g[j] / N_) > 0.9 * q_[j] * pen_.deriv(0.0, lam)) in[j] = 1;
      if (pt.kkt <= tol_) { pt.converged = true; break; }
      if (!added && round > 0 && pt.iter >= max_iter_) break;
      W.clear();
      out.clear();
      for (std::size_t j = 0; j < p_; ++j) (in[j] ? W : out).push_back(j);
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
    pt.ll = loglik(pt.beta);
    pt.df = 0.0;
    const std::size_t k = A.size();
    if (k == 0) return;
    const bool trace = pen_.type == PEN_RIDGE || pen_.type == PEN_ENET;
    const bool concave = pen_.type == PEN_SCAD || pen_.type == PEN_MCP;
    const bool var = se && (pen_.type == PEN_ALASSO || concave);
    if (!trace) pt.df = static_cast<double>(k);
    if (trace && !trace_df) { pt.df = nan; return; }
    if (!trace && !concave && !var) return;
    std::vector<double> b(k);
    for (std::size_t a = 0; a < k; ++a) b[a] = pt.beta[A[a]];
    Mat H;
    lik_.info(A, H, true);
    cW_.clear();                                                      // the next descent starts from this matrix
    // ridge term of the local quadratic approximation, q p'(|b|) / |b| (Fu et al. 2017, eq. (8)-(10))
    std::vector<double> d(k, 0.0);
    for (std::size_t a = 0; a < k; ++a)
      if (b[a] != 0.0) d[a] = q_[A[a]] * pen_.deriv(std::fabs(b[a]), lam) / std::fabs(b[a]);
    if (concave) {                                                   // Breheny & Huang (2011), sec. 4: H/N - diag > 0
      Mat C(k);
      const double c = pen_.type == PEN_MCP ? 1.0 / pen_.gamma : 1.0 / (pen_.gamma - 1.0);
      for (std::size_t a = 0; a < k; ++a)
        for (std::size_t c2 = 0; c2 < k; ++c2) C(a, c2) = H(a, c2) / N_ - (a == c2 ? q_[A[a]] * c : 0.0);
      pt.convex = cholesky(C);
    }
    if (!trace && !var) return;
    Mat M(k);
    for (std::size_t a = 0; a < k; ++a)
      for (std::size_t c = 0; c < k; ++c) M(a, c) = H(a, c) + (a == c ? N_ * d[a] : 0.0);
    Mat L = M;
    if (!cholesky(L)) { if (trace) pt.df = nan; return; }
    const Mat Mi = chol_inverse(L);
    if (trace) {                                                     // df = tr{(H + N D)^{-1} H} (Fu et al. 2017, eq. (12))
      for (std::size_t a = 0; a < k; ++a)
        for (std::size_t c = 0; c < k; ++c) pt.df += Mi(a, c) * H(c, a);
    }
    if (var) {                                                       // (H + N D)^{-1} H (H + N D)^{-1} (eq. 11)
      for (std::size_t a = 0; a < k; ++a) {
        if (b[a] == 0.0) continue;
        double v = 0.0;
        for (std::size_t c = 0; c < k; ++c) {
          double t = 0.0;
          for (std::size_t c2 = 0; c2 < k; ++c2) t += H(c, c2) * Mi(c2, a);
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
    std::vector<double> b(k), nb(k), trial(k), Hd(k), g, ng, at = beta;
    for (std::size_t a = 0; a < k; ++a) b[a] = beta[W[a]];
    double ll = lik_.value(beta, W);
    lik_.grad(W, g);
    auto violation = [&](const std::vector<double>& gr, const std::vector<double>& x) {
      double v = 0.0;
      for (std::size_t a = 0; a < k; ++a) v = std::fmax(v, kkt_one(W[a], gr[a] / N_, x[a], lam));
      return v;
    };
    double viol = violation(g, b);
    if (viol <= 0.5 * tol_) { gW_ = g; return; }
    bool fresh = W == cW_ ? false : matrix(W, false);                    // information matrix evaluated at the present point
    // A step that the likelihood refuses although the matrix is that of the present point has two remedies. Where the likelihood is flat, the
    // quadratic problem of a concave penalty can have a distant solution, though a stationary point is near: from then on every coefficient
    // moves to the stationary point on its piece of the penalty, if there is one (Penalty::local()). If that is not enough, the step is
    // repeated with a multiple mu of the identity added to the matrix, ten times larger each time (Nocedal & Wright (2006), Numerical
    // Optimization, Sec. 3.4, modified Hessian).
    bool near = false;
    double mu = 0.0;
    auto damp = [&](double m) { for (std::size_t a = 0; a < k; ++a) cH_(a, a) += m - mu; mu = m; };
    auto renew = [&](double m) { fresh = matrix(W, true); mu = 0.0; if (m > 1e-9 * N_) damp(m); };
    std::vector<std::size_t> act;
    std::vector<double> d0(k);
    while (iter < max_iter_) {
      if (viol <= 0.5 * tol_) break;
      ++iter;
      const Mat& H = cH_;
      nb = b;
      std::fill(Hd.begin(), Hd.end(), 0.0);                             // H (nb - b)
      // one cycle over the columns idx; Hd is kept up to date for the rows idx only
      auto sweep = [&](const std::vector<std::size_t>* idx) {
        double change = 0.0;
        const std::size_t q = idx ? idx->size() : k;
        for (std::size_t i = 0; i < q; ++i) {
          const std::size_t a = idx ? (*idx)[i] : i;
          const double v = H(a, a) / N_;
          if (!(v > 1e-14)) continue;
          const double z = (g[a] - Hd[a]) / N_ + v * nb[a];
          const double qa = q_[W[a]];
          double t = 0.0;
          if (qa == 0.0) t = z / v;
          else if (!near || !pen_.local(z, v, qa, lam, nb[a], t)) t = pen_.update(z, v, qa, lam);
          const double d = t - nb[a];
          if (d == 0.0) continue;
          nb[a] = t;
          const double* h = &H.a[a * k];
          if (idx) for (std::size_t c : *idx) Hd[c] += h[c] * d;
          else add_scaled(k, d, h, Hd.data());
          change = std::fmax(change, std::fabs(d) * v);
        }
        return change;
      };
      const double eps = std::fmax(0.1 * tol_, 0.01 * viol);
      for (int cyc = 0; cyc < 100000; ++cyc) {                        // full sweep, then sweeps of the non-zero set
        if (sweep(nullptr) <= eps) break;
        act.clear();
        for (std::size_t a = 0; a < k; ++a) if (nb[a] != 0.0 || q_[W[a]] == 0.0) act.push_back(a);
        if (act.size() == k) continue;
        d0 = nb;
        for (int in = 0; in < 1000; ++in) if (sweep(&act) <= eps) break;
        std::vector<char> done(k, 0);                                   // the other rows of Hd
        for (std::size_t a : act) done[a] = 1;
        for (std::size_t a : act) {
          const double d = nb[a] - d0[a];
          if (d == 0.0) continue;
          for (std::size_t c = 0; c < k; ++c) if (!done[c]) Hd[c] += H(a, c) * d;
        }
      }
      const double f0 = objective(ll, W, b, lam);
      double s = 1.0, tl = ll;
      bool ok = false;
      for (int h = 0; h < 4; ++h) {
        for (std::size_t a = 0; a < k; ++a) { trial[a] = h == 0 ? nb[a] : b[a] + s * (nb[a] - b[a]); at[W[a]] = trial[a]; }
        bool finite = true;
        for (std::size_t a = 0; a < k; ++a) finite = finite && std::isfinite(trial[a]);
        tl = finite ? lik_.value(at, W) : -std::numeric_limits<double>::infinity();
        if (std::isfinite(tl) && objective(tl, W, trial, lam) >= f0 - 1e-13 * (std::fabs(f0) + 1.0)) { ok = true; break; }
        s *= 0.5;
      }
      bool moved = false;
      if (ok) for (std::size_t a = 0; a < k; ++a) moved = moved || trial[a] != b[a];
      if (!ok || !moved) {
        for (std::size_t a = 0; a < k; ++a) at[W[a]] = b[a];
        lik_.value(at, W);
        if (!fresh) { renew(mu); continue; }                           // retry with the matrix of the present point
        if (!near && (pen_.type == PEN_SCAD || pen_.type == PEN_MCP)) { near = true; continue; }
        if ((ok && mu == 0.0) || mu > 1e6 * N_) break;
        damp(mu > 0.0 ? 10.0 * mu : 1e-7 * N_);
        continue;
      }
      lik_.grad(W, ng);
      const double nv = violation(ng, trial);
      const bool good = nv <= 0.5 * viol;
      if (good) {
        Pair pr;
        pr.W = W;
        pr.s.resize(k);
        pr.y.resize(k);
        for (std::size_t a = 0; a < k; ++a) { pr.s[a] = trial[a] - b[a]; pr.y[a] = g[a] - ng[a]; }
        if (secant(pr.s, pr.y)) { pairs_.push_back(std::move(pr)); if (pairs_.size() > 10) pairs_.erase(pairs_.begin()); }
      }
      b = trial;
      ll = tl;
      g.swap(ng);
      viol = nv;
      fresh = false;
      if (!good && viol > 0.5 * tol_) renew(0.1 * mu);
    }
    if (mu > 0.0) cW_.clear();                                          // the next descent starts without mu
    for (std::size_t a = 0; a < k; ++a) beta[W[a]] = b[a];
    gW_ = g;
  }

  struct Pair { std::vector<std::size_t> W; std::vector<double> s, y; };

  // The matrix of the working set W: the information matrix, at the present point or (renew = false) where it was evaluated last, with the
  // secant corrections made since then. A correction found with fewer columns is repeated with y = H s for the columns that were not there:
  // for them it changes nothing, and the matrix stays positive semi-definite. True if it is the information at the present point.
  bool matrix(const std::vector<std::size_t>& W, bool renew) const {
    const bool now = lik_.info(W, cH_, renew);
    cW_ = W;
    if (now) { pairs_.clear(); return true; }
    const std::size_t k = W.size();
    std::vector<double> s(k), y(k);
    for (const Pair& pr : pairs_) {
      std::vector<char> seen(k, 0);
      bool ok = true;
      std::fill(s.begin(), s.end(), 0.0);
      for (std::size_t i = 0; i < pr.W.size(); ++i) {                    // both sets are sorted
        const std::size_t a = static_cast<std::size_t>(std::lower_bound(W.begin(), W.end(), pr.W[i]) - W.begin());
        if (a == k || W[a] != pr.W[i]) { ok = ok && pr.s[i] == 0.0; continue; }
        s[a] = pr.s[i]; y[a] = pr.y[i]; seen[a] = 1;
      }
      if (!ok) continue;
      for (std::size_t a = 0; a < k; ++a) {
        if (seen[a]) continue;
        y[a] = 0.0;
        for (std::size_t c = 0; c < k; ++c) y[a] += cH_(a, c) * s[c];
      }
      secant(s, y);
    }
    return false;
  }

  // the matrix that sets the direction takes up the curvature seen in the last step s: H + y y'/(s'y) - (Hs)(Hs)'/(s'Hs), with y the
  // change of the negative gradient (BFGS update, Nocedal & Wright (2006), Numerical Optimization, Sec. 6.1; a computational device like the
  // matrix itself). It stays positive definite because it is made only when s'y > 0.
  bool secant(const std::vector<double>& s, const std::vector<double>& y) const {
    const std::size_t k = s.size();
    std::vector<double> Hs(k, 0.0);
    double sy = 0.0, sHs = 0.0;
    for (std::size_t c = 0; c < k; ++c) {
      if (s[c] == 0.0) continue;
      sy += s[c] * y[c];
      const double* h = &cH_.a[c * k];
      add_scaled(k, s[c], h, Hs.data());
    }
    for (std::size_t a = 0; a < k; ++a) sHs += Hs[a] * s[a];
    if (!(sHs > 0.0) || !(sy > 0.1 * sHs) || !(sy < 10.0 * sHs)) return false;
    for (std::size_t a = 0; a < k; ++a) {
      const double u = y[a] / sy, v = Hs[a] / sHs;
      double* h = &cH_.a[a * k];
      add_scaled(k, u, y.data(), h);
      add_scaled(k, -v, Hs.data(), h);
    }
    return true;
  }

  std::size_t p_;
  double N_;
  Penalty pen_;
  std::vector<double> q_;
  std::vector<char> fixed_;
  int max_iter_;
  double tol_;
  PathLik& lik_;                              // the solution at one lambda is the starting value at the next
  std::vector<std::size_t> all_;
  mutable std::vector<std::size_t> cW_;       // last working set, its matrix and the secant corrections in it
  mutable Mat cH_;
  mutable std::vector<Pair> pairs_;
  mutable std::vector<double> gW_;            // gradient of the working set at the end of the last descent
};

}  // namespace survcore
