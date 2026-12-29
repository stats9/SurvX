// survcore: direct binomial regression of the cumulative incidence at a fixed time tau with inverse-probability-of-censoring
// weights from a Cox model for the censoring time (plan R8 step 3, ADR-014).
//
// Model: P(T <= tau, cause = k | x) = mu(x beta + offset), mu the inverse of a link (logit, complementary log-log or log).
// Estimating equation (the weights multiply the response only, so that every subject contributes; E[w Y | x] = mu)
//     U(beta) = sum_i omega_i g(eta_i) (w_i Y_i - mu_i) x_i,     eta_i = x_i beta + offset_i,
//     Y_i = 1(X_i <= tau, status_i = k),   tau_i = min(X_i, tau),   K_i = 1 if status_i != 0 and X_i <= tau, or X_i >= tau (else 0),
//     w_i = K_i / G_i(tau_i-),   G_i(t) = exp(-exp(z_i gamma) Lambda_g(t))   (Cox model for the censoring time, Breslow baseline
//     of the censoring group g of the subject; no covariates: the Breslow (Nelson-Aalen) estimate of each group),
//     g(eta) = mu'(eta) / (mu (1 - mu)) (g = 1 for the logit link, the equation of Scheike, Zhang & Gerds 2008, type I of
//     mets::binreg). U is the gradient of the concave pseudo log-likelihood sum omega_i [w_i Y_i G(eta_i) - H(eta_i)] with
//     G' = g, H' = g mu (logit: eta and log(1 + e^eta); complementary log-log: log(e^u - 1) and u = e^eta), weights fixed. For the
//     log link g = 1 as well, that is the weight w(t, x) = 1 / mu in equation (3) of the source: with 1 / {mu (1 - mu)} the pseudo log-likelihood has
//     no maximum inside the region mu < 1 for many data sets (a response w Y above 1); with 1 / mu it is sum omega_i (w_i Y_i eta_i - e^eta_i), concave
//     without a restriction, at the price of a fitted mu that can exceed 1.
//
// Sources:
//   * Scheike, Zhang & Gerds (2008), Biometrika 95:205-220, Sec. 2.3: direct binomial regression with inverse probability of
//     censoring weights, estimating equation (3) with the weight w(t, x) = 1 / {mu (1 - mu)} (the inverse variance of the response,
//     named there as the optimal weight when the censoring distribution is known), sandwich variance (4) with the influence of
//     the censoring estimate in W_1i (Appendix 1); Scheike & Zhang (2011), J Stat
//     Softw 38(2), the timereg/mets implementation (both listed for verification in docs/CORE_AUDIT.md).
//   * Breslow baseline: Breslow (1974), Biometrics 30:89-99; influence of gamma-hat and Lambda-hat: Lin & Wei (1989), JASA
//     84:1074-1078, Tsiatis (1981) (the score residuals of CoxModel).
//   * EXTENSION of the sources (project rule 10(c), ADR-014, validated against the numerical infinitesimal jackknife of the case
//     weights with the censoring model re-fitted): case weights, censoring groups, an offset, clusters, the complementary
//     log-log and the log link, and the exact first-order influence of (gamma-hat, Lambda-hat) in the same form as fg_cens_cox.hpp.
//
// Variance. D_l = A^{-1} (eta_l + psi_l) is the influence of beta-hat of the case weight of subject l, A = -dU/dbeta (observed),
// eta_l = omega_l g_l (w_l Y_l - mu_l) x_l (weights known), psi_l the effect of the estimated censoring model: with
// h_i = exp(theta_i) omega_i g_i w_i Y_i x_i, dU = sum_i h_i (Lambda_g(tau_i-) z_i dgamma + dLambda_g(tau_i-)), and for the Breslow estimate
//     psi_l = Cmat itilde_l + omega_l [ 1(l censored) F_g(X_l) / S0c(X_l) - exp(theta_l) sum_{u_k <= X_l} F_g(u_k) dLambda_k / S0c(u_k) ],
//     Cmat = sum_i h_i (x) (Lambda_g(tau_i-) z_i - H1_g(tau_i-)),   F_g(u) = sum_{i in g} h_i 1(u < tau_i),
// H1_g(t) = integral_0^t (S1c / S0c) dLambda_g and itilde_l the influence of gamma-hat (the same device as FineGrayCensCox).
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "cox.hpp"
#include "expand.hpp"
#include "fg_cens_cox.hpp"
#include "newton.hpp"
#include "sorting.hpp"

namespace survcore {

// The censoring part of a direct regression of the incidence at a time tau: the Breslow baseline of the censoring time of every group, the
// weights K_i / G_i(min(X_i, tau)-) and the influence of the estimated censoring model on an estimating equation that is linear in them.
class CensWeights {
 public:
  // status: 0 censored. weights, grp (0-based censoring groups) may be null. Z (n x pc, row-major, pc may be 0) and gamma (pc) define
  // the Cox model of the censoring time.
  CensWeights(std::size_t n, std::size_t pc, const double* time, const int* status, const double* Z, const double* weights, const int* grp,
              const std::vector<double>& gamma)
      : n_(n), pc_(pc), time_(time), Z_(Z), w_(n, 1.0), grp_(n, 0), ipw_(n, 0.0), theta_(n, 0.0), ex_(n, 1.0), ks_(n, 0), kl_(n, 0),
        jump_(n, 0) {
    for (std::size_t i = 0; i < n; ++i) {
      if (weights) w_[i] = weights[i];
      if (grp) { grp_[i] = static_cast<std::size_t>(grp[i]); ng_ = std::max(ng_, grp_[i] + 1); }
      cens_.push_back(status[i] == 0);
      if (w_[i] > 0.0) act_.push_back(i);
    }
    std::vector<std::size_t> ord(act_);
    stable_order(ord, time_);
    // ---- Breslow baseline of the censoring time, one per group (as FineGrayCensCox) ----
    double cmax = pc_ > 0 && !ord.empty() ? -INFINITY : 0.0;
    if (pc_ > 0)
      for (std::size_t k : ord) {
        double v = 0.0;
        for (std::size_t a = 0; a < pc_; ++a) v += Z_[k * pc_ + a] * gamma[a];
        theta_[k] = v;
        ex_[k] = std::exp(v);
        cmax = std::fmax(cmax, v);
      }
    const double ecm = std::exp(-cmax);
    ju_.assign(ng_, {}); dl_.assign(ng_, {}); s0i_.assign(ng_, {}); cumL_.assign(ng_, {}); cumH_.assign(ng_, {});
    std::vector<std::vector<std::size_t>> gm(ng_);
    for (std::size_t k : ord) gm[grp_[k]].push_back(k);
    std::vector<double> s0, s1, tb, H(pc_);
    for (std::size_t g = 0; g < ng_; ++g) {
      const std::vector<std::size_t>& b = gm[g];
      const std::size_t sz = b.size();
      s0.assign(sz + 1, 0.0);
      s1.assign((sz + 1) * pc_, 0.0);
      tb.resize(sz);
      for (std::size_t i = sz; i-- > 0;) {
        const std::size_t k = b[i];
        const double v = pc_ > 0 ? w_[k] * std::exp(theta_[k] - cmax) : w_[k];
        tb[i] = time_[k];
        s0[i] = s0[i + 1] + v;
        for (std::size_t a = 0; a < pc_; ++a) s1[i * pc_ + a] = s1[(i + 1) * pc_ + a] + v * Z_[k * pc_ + a];
      }
      cumL_[g].push_back(0.0);
      cumH_[g].assign(pc_, 0.0);
      double L = 0.0;
      std::fill(H.begin(), H.end(), 0.0);
      for (std::size_t i = 0; i < sz;) {
        const double t = tb[i];
        const std::size_t before = ju_[g].size();                    // jumps before t
        double d = 0.0;
        std::size_t j = i;
        for (; j < sz && tb[j] == t; ++j) if (cens_[b[j]]) d += w_[b[j]];
        for (std::size_t l = i; l < j; ++l) { kl_[b[l]] = before; jump_[b[l]] = d > 0.0; }
        if (d > 0.0) {
          const double dL = d * ecm / s0[i];
          L += dL;
          for (std::size_t a = 0; a < pc_; ++a) H[a] += (s1[i * pc_ + a] / s0[i]) * dL;
          ju_[g].push_back(t);
          dl_[g].push_back(dL);
          s0i_[g].push_back(ecm / s0[i]);
          cumL_[g].push_back(L);
          cumH_[g].insert(cumH_[g].end(), H.begin(), H.end());
        }
        i = j;
      }
    }
  }

  // the weights K_i exp(ex_i Lambda_g(tau_i-)) for the horizon tau
  void set_horizon(double tau) {
    std::vector<std::size_t> ktau(ng_);
    for (std::size_t g = 0; g < ng_; ++g) ktau[g] = count_lt(ju_[g], tau);
    for (std::size_t k : act_) {
      const bool known = (!cens_[k] && time_[k] <= tau) || time_[k] >= tau;
      ks_[k] = std::min(kl_[k], ktau[grp_[k]]);                      // jumps before min(X_k, tau)
      ipw_[k] = known ? std::exp(ex_[k] * cumL_[grp_[k]][ks_[k]]) : 0.0;
    }
  }

  // adds psi_l of every subject l to res (n x p, row-major). hrow (n x p): h_i = dU / dLambda_i(tau_i-), the derivative of the estimating
  // equation with respect to the cumulative censoring hazard exp(theta_i) Lambda_g of subject i, times exp(theta_i); itilde (n x pc): the
  // influence of gamma-hat, null with pc = 0. The horizon is that of the last set_horizon().
  void add_influence(std::size_t p, const std::vector<double>& hrow, const std::vector<double>* itilde, std::vector<double>& res) const {
    const std::size_t pc = pc_;
    std::vector<double> Cmat(p * pc, 0.0);
    std::vector<std::vector<double>> Fd(ng_);
    for (std::size_t g = 0; g < ng_; ++g) Fd[g].assign((ju_[g].size() + 1) * p, 0.0);
    for (std::size_t k : act_) {
      if (ipw_[k] == 0.0) continue;
      const std::size_t g = grp_[k];
      const double Lk = cumL_[g][ks_[k]];
      for (std::size_t a = 0; a < p; ++a) {
        const double h = hrow[k * p + a];
        if (h == 0.0) continue;
        for (std::size_t b = 0; b < pc; ++b) Cmat[a * pc + b] += h * (Lk * Z_[k * pc + b] - cumH_[g][ks_[k] * pc + b]);
        Fd[g][a] += h;
        Fd[g][ks_[k] * p + a] -= h;
      }
    }
    std::vector<std::vector<double>> Fg(ng_), CumA(ng_);
    for (std::size_t g = 0; g < ng_; ++g) {
      const std::size_t K = ju_[g].size();
      Fg[g].assign(K * p, 0.0);
      CumA[g].assign((K + 1) * p, 0.0);
      std::vector<double> run(p, 0.0);
      for (std::size_t kk = 0; kk < K; ++kk)
        for (std::size_t a = 0; a < p; ++a) {
          run[a] += Fd[g][kk * p + a];
          Fg[g][kk * p + a] = run[a];
          CumA[g][(kk + 1) * p + a] = CumA[g][kk * p + a] + run[a] * dl_[g][kk] * s0i_[g][kk];
        }
    }
    for (std::size_t l : act_) {
      const std::size_t g = grp_[l], kl = kl_[l];
      const bool own = jump_[l] && cens_[l];
      const double* cum = &CumA[g][(kl + (jump_[l] ? 1 : 0)) * p];   // jumps with u <= X_l
      for (std::size_t a = 0; a < p; ++a) {
        double v = 0.0;
        if (itilde) for (std::size_t b = 0; b < pc; ++b) v += Cmat[a * pc + b] * (*itilde)[l * pc + b];
        double mpart = -ex_[l] * cum[a];
        if (own) mpart += Fg[g][kl * p + a] * s0i_[g][kl];
        res[l * p + a] += v + w_[l] * mpart;
      }
    }
  }

  const std::vector<double>& ipcw() const { return ipw_; }
  double relative_hazard(std::size_t i) const { return ex_[i]; }        // exp(theta_i) of the censoring model

 protected:
  std::size_t n_, pc_;
  const double* time_;
  const double* Z_;
  std::vector<double> w_;
  std::vector<std::size_t> grp_;
  std::vector<char> cens_;
  std::vector<double> ipw_, theta_, ex_;
  std::vector<std::size_t> ks_, kl_;              // jumps of the group before min(X_i, tau) and before X_i
  std::vector<char> jump_;                        // is X_i a censoring time of the group
  std::size_t ng_ = 1;
  std::vector<std::size_t> act_;
  std::vector<std::vector<double>> ju_, dl_, s0i_, cumL_, cumH_;
};

enum BinLink : int { BIN_LOGIT = 0, BIN_CLOGLOG = 1, BIN_LOG = 2 };

class BinReg : public CensWeights {
 public:
  // status: 0 censored, `cause` the event of interest, any other positive code competing; offset may be null; the others: CensWeights
  BinReg(std::size_t n, std::size_t p, std::size_t pc, const double* time, const int* status, int cause, double tau, int link,
         const double* X, const double* Z, const double* weights, const double* offset, const int* grp,
         const std::vector<double>& gamma)
      : CensWeights(n, pc, time, status, Z, weights, grp, gamma), p_(p), X_(X), link_(link), off_(n, 0.0), Y_(n, 0.0) {
    set_horizon(tau);
    for (std::size_t i = 0; i < n; ++i) {
      if (offset) off_[i] = offset[i];
      if (status[i] == cause && time[i] <= tau && w_[i] > 0.0) { ++nev_; Y_[i] = ipw_[i]; }
    }
  }

  // a start for the log link: the constant model with the weighted mean of the response, lowered for a large offset; zeros for the other links.
  std::vector<double> start() const {
    std::vector<double> b(p_, 0.0);
    if (link_ != BIN_LOG) return b;
    for (std::size_t k = 0; k < n_; ++k) if (X_[k * p_] != 1.0) return b;              // no intercept in the first column: zeros
    double sw = 0.0, sy = 0.0, top = -std::numeric_limits<double>::infinity();
    for (std::size_t k : act_) { sw += w_[k]; sy += w_[k] * Y_[k]; top = std::max(top, off_[k]); }
    b[0] = std::log(sy / sw) - std::max(top, 0.0);
    return b;
  }

  std::size_t n_events() const { return nev_; }

  // pseudo log-likelihood with the weights fixed, its gradient U and the negative Hessian (observed when positive definite,
  // otherwise the expected information)
  void eval(const std::vector<double>& beta, Eval& out, bool need_hess) const {
    if (out.H.n != p_) out.H = Mat(p_);
    // the expected information differs from the observed one for the links other than the logit
    const bool other = need_hess && link_ != BIN_LOGIT;
    Mat Fi(other ? p_ : 0);
    accumulate(beta, &out.ll, &out.g, need_hess ? &out.H : nullptr, other ? &Fi : nullptr, nullptr, nullptr);
    if (!other) return;
    Mat L = out.H;
    if (!cholesky(L)) out.H = Fi;
  }

  // at beta: A = -dU/dbeta (the observed information of the estimating equation), and for every row sc = g (w Y - mu) and gv = g
  void pieces(const std::vector<double>& beta, Mat& A, std::vector<double>& sc, std::vector<double>& gv) const {
    A = Mat(p_);
    sc.assign(n_, 0.0);
    gv.assign(n_, 0.0);
    accumulate(beta, nullptr, nullptr, &A, nullptr, sc.data(), gv.data());
  }

  // eta_i (weights known) and, when `itilde` (n x pc, the influence of gamma-hat; null with pc = 0) is given or pc = 0 and
  // `with_cens`, + psi_i: n x p, row-major
  void score_residuals(const std::vector<double>& sc, const std::vector<double>& gv, bool with_cens, const std::vector<double>* itilde,
                       std::vector<double>& res) const {
    const std::size_t p = p_;
    res.assign(n_ * p, 0.0);
    std::vector<double> hrow(with_cens ? n_ * p : 0, 0.0);          // omega g w Y exp(theta) x: dU / d(log weight) of each subject
    for (std::size_t k : act_) {
      const double* x = X_ + k * p;
      const double u = w_[k] * sc[k];
      for (std::size_t a = 0; a < p; ++a) res[k * p + a] = u * x[a];
      if (with_cens && Y_[k] > 0.0) {
        const double h = ex_[k] * w_[k] * gv[k] * Y_[k];
        for (std::size_t a = 0; a < p; ++a) hrow[k * p + a] = h * x[a];
      }
    }
    if (!with_cens) return;
    add_influence(p, hrow, itilde, res);
  }

 private:
  // per-row pieces with the response yw = w_k Y_k at the linear predictor e: returns the pseudo log-likelihood term; sc = g (yw - mu),
  // fi = g mu' (expected information weight), gg = dg/deta, gv = g, mu = the probability. The logarithm is needed with ll only.
  double point(double e, double yw, bool ll, double& sc, double& fi, double& gg, double& gv, double& mu) const {
    if (link_ == BIN_LOGIT) {
      const double q = std::exp(-std::fabs(e)), r = 1.0 / (1.0 + q);
      mu = e > 0.0 ? r : q * r;
      sc = yw - mu;
      fi = q * r * r;
      gg = 0.0;
      gv = 1.0;
      return ll ? yw * e - (e > 0.0 ? e : 0.0) - std::log1p(q) : 0.0;
    }
    if (link_ == BIN_LOG) {                                          // mu = e^eta, g = 1: the equation sum x (w Y - mu), the gradient of a concave function
      mu = std::exp(e);
      sc = yw - mu;
      fi = mu;
      gg = 0.0;
      gv = 1.0;
      return ll ? yw * e - mu : 0.0;
    }
    const double u = std::max(std::exp(e), 1e-300);                  // mu = 1 - exp(-u); the bound avoids 0 / 0
    const double mm = -std::expm1(-u), s = 1.0 - mm;
    mu = mm;
    gv = u / mm;
    sc = yw * gv - u;
    fi = s > 0.0 ? u * gv * s : 0.0;                                 // u^2 / (e^u - 1)
    const double q = mm * mm;
    gg = q > 0.0 ? u * (mm - (s > 0.0 ? u * s : 0.0)) / q : 0.0;
    return ll ? (yw > 0.0 ? yw * (u + std::log(mm)) : 0.0) - u : 0.0;     // log(e^u - 1) = u + log(1 - e^-u)
  }

  // the sums over the rows (those asked for): ll, the gradient g, the observed (H) and the expected (F) information; sc, gv: the pieces of every row
  void accumulate(const std::vector<double>& beta, double* ll, std::vector<double>* g, Mat* H, Mat* F, double* sc, double* gv) const {
    const std::size_t p = p_;
    double total = 0.0;
    std::vector<double> G(p, 0.0), A(p * p, 0.0), B(F ? p * p : 0, 0.0);
    for (std::size_t k : act_) {
      const double c = w_[k];
      const double* x = X_ + k * p;
      double e = off_[k], s, fi, gg, v, m;
      for (std::size_t j = 0; j < p; ++j) e += x[j] * beta[j];
      total += c * point(e, Y_[k], ll != nullptr, s, fi, gg, v, m);
      if (sc) { sc[k] = s; gv[k] = v; }
      const double cs = c * s;
      for (std::size_t a = 0; a < p; ++a) G[a] += cs * x[a];
      if (!H) continue;
      const double ob = c * (fi - gg * (Y_[k] - m));
      for (std::size_t a = 0; a < p; ++a) {
        const double oa = ob * x[a];
        for (std::size_t b = 0; b <= a; ++b) A[a * p + b] += oa * x[b];
      }
      if (F)
        for (std::size_t a = 0; a < p; ++a) {
          const double fa = c * fi * x[a];
          for (std::size_t b = 0; b <= a; ++b) B[a * p + b] += fa * x[b];
        }
    }
    if (ll) *ll = total;
    if (g) *g = G;
    auto full = [p](Mat& M, const std::vector<double>& v) {
      for (std::size_t a = 0; a < p; ++a) for (std::size_t b = 0; b <= a; ++b) M(a, b) = M(b, a) = v[a * p + b];
    };
    if (H) full(*H, A);
    if (F) full(*F, B);
  }

  std::size_t p_;
  const double* X_;
  int link_;
  std::vector<double> off_, Y_;                   // Y_: the response w_i Y_i
  std::size_t nev_ = 0;
};

}  // namespace survcore
