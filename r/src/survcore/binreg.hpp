// survcore: direct binomial regression of the cumulative incidence at a fixed time tau with inverse-probability-of-censoring
// weights from a Cox model for the censoring time (plan R8 step 3, ADR-014).
//
// Model: P(T <= tau, cause = k | x) = mu(x beta + offset), mu the inverse of a link (logit or complementary log-log).
// Estimating equation (the weights multiply the response only, so that every subject contributes; E[w Y | x] = mu)
//     U(beta) = sum_i omega_i g(eta_i) (w_i Y_i - mu_i) x_i,     eta_i = x_i beta + offset_i,
//     Y_i = 1(X_i <= tau, status_i = k),   tau_i = min(X_i, tau),   K_i = 1 if status_i != 0 and X_i <= tau, or X_i >= tau (else 0),
//     w_i = K_i / G_i(tau_i-),   G_i(t) = exp(-exp(z_i gamma) Lambda_g(t))   (Cox model for the censoring time, Breslow baseline
//     of the censoring group g of the subject; no covariates: the Breslow (Nelson-Aalen) estimate of each group),
//     g(eta) = mu'(eta) / (mu (1 - mu)) (g = 1 for the logit link, the equation of Scheike, Zhang & Gerds 2008, type I of
//     mets::binreg). U is the gradient of the concave pseudo log-likelihood sum omega_i [w_i Y_i G(eta_i) - H(eta_i)] with
//     G' = g, H' = g mu (logit: eta and log(1 + e^eta); complementary log-log: log(e^u - 1) and u = e^eta), weights fixed.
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
//     log-log link, and the exact first-order influence of (gamma-hat, Lambda-hat) in the same form as fg_cens_cox.hpp.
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

namespace survcore {

enum BinLink : int { BIN_LOGIT = 0, BIN_CLOGLOG = 1 };

class BinReg {
 public:
  // status: 0 censored, `cause` the event of interest, any other positive code competing. weights, offset, grp (0-based
  // censoring groups) may be null. Z (n x pc, row-major, pc may be 0) and gamma (pc) define the censoring model.
  BinReg(std::size_t n, std::size_t p, std::size_t pc, const double* time, const int* status, int cause, double tau, int link,
         const double* X, const double* Z, const double* weights, const double* offset, const int* grp,
         const std::vector<double>& gamma)
      : n_(n), p_(p), pc_(pc), time_(time), X_(X), Z_(Z), link_(link), w_(n, 1.0), off_(n, 0.0), grp_(n, 0), Y_(n, 0.0),
        ipw_(n, 0.0), theta_(n, 0.0), ex_(n, 1.0), ks_(n, 0), tau_(tau) {
    ng_ = 1;
    for (std::size_t i = 0; i < n; ++i) {
      if (weights) w_[i] = weights[i];
      if (offset) off_[i] = offset[i];
      if (grp) { grp_[i] = static_cast<std::size_t>(grp[i]); ng_ = std::max(ng_, grp_[i] + 1); }
      cens_.push_back(status[i] == 0);
      Y_[i] = (status[i] == cause && time[i] <= tau) ? 1.0 : 0.0;
      if (Y_[i] > 0.0 && w_[i] > 0.0) ++nev_;
      if (w_[i] > 0.0) act_.push_back(i);
    }
    std::vector<std::size_t> ord(act_);
    std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return time_[a] < time_[b]; });
    // ---- Breslow baseline of the censoring time, one per group (as FineGrayCensCox) ----
    double cmax = -INFINITY;
    for (std::size_t k : ord) {
      double v = 0.0;
      for (std::size_t a = 0; a < pc_; ++a) v += Z_[k * pc_ + a] * gamma[a];
      theta_[k] = v;
      cmax = std::fmax(cmax, v);
    }
    if (ord.empty()) cmax = 0.0;
    ju_.assign(ng_, {}); dl_.assign(ng_, {}); s0i_.assign(ng_, {}); cumL_.assign(ng_, {}); cumH_.assign(ng_, {});
    std::vector<std::vector<std::size_t>> gm(ng_);
    for (std::size_t k : ord) { gm[grp_[k]].push_back(k); ex_[k] = std::exp(theta_[k]); }
    for (std::size_t g = 0; g < ng_; ++g) {
      const std::vector<std::size_t>& b = gm[g];
      const std::size_t sz = b.size();
      std::vector<double> s0(sz + 1, 0.0), s1((sz + 1) * pc_, 0.0);
      for (std::size_t i = sz; i-- > 0;) {
        const double v = w_[b[i]] * std::exp(theta_[b[i]] - cmax);
        s0[i] = s0[i + 1] + v;
        for (std::size_t a = 0; a < pc_; ++a) s1[i * pc_ + a] = s1[(i + 1) * pc_ + a] + v * Z_[b[i] * pc_ + a];
      }
      cumL_[g].push_back(0.0);
      cumH_[g].assign(pc_, 0.0);
      double L = 0.0;
      std::vector<double> H(pc_, 0.0);
      for (std::size_t i = 0; i < sz;) {
        const double t = time_[b[i]];
        double d = 0.0;
        std::size_t j = i;
        for (; j < sz && time_[b[j]] == t; ++j) if (cens_[b[j]]) d += w_[b[j]];
        if (d > 0.0) {
          const double dL = d * std::exp(-cmax) / s0[i];
          L += dL;
          for (std::size_t a = 0; a < pc_; ++a) H[a] += (s1[i * pc_ + a] / s0[i]) * dL;
          ju_[g].push_back(t);
          dl_[g].push_back(dL);
          s0i_[g].push_back(std::exp(-cmax) / s0[i]);
          cumL_[g].push_back(L);
          cumH_[g].insert(cumH_[g].end(), H.begin(), H.end());
        }
        i = j;
      }
    }
    // ---- weights: K_i exp(ex_i Lambda_g(tau_i-)) ----
    for (std::size_t k : act_) {
      const double ti = std::min(time_[k], tau_);
      const bool known = (!cens_[k] && time_[k] <= tau_) || time_[k] >= tau_;
      ks_[k] = count_lt(ju_[grp_[k]], ti);
      ipw_[k] = known ? std::exp(ex_[k] * cumL_[grp_[k]][ks_[k]]) : 0.0;
    }
  }

  std::size_t n_events() const { return nev_; }
  const std::vector<double>& ipcw() const { return ipw_; }

  // pseudo log-likelihood with the weights fixed, its gradient U and the negative Hessian (observed when positive definite,
  // otherwise the expected information)
  void eval(const std::vector<double>& beta, Eval& out, bool need_hess) const {
    const std::size_t p = p_;
    out.ll = 0.0;
    out.g.assign(p, 0.0);
    if (out.H.n != p) out.H = Mat(p);
    out.H.zero();
    Mat Fi(p);
    Fi.zero();
    for (std::size_t k : act_) {
      const double c = w_[k];
      double sc, fi, gg, gv;
      const double ll1 = point(beta, k, sc, fi, gg, gv);
      out.ll += c * ll1;
      const double* x = X_ + k * p;
      for (std::size_t a = 0; a < p; ++a) out.g[a] += c * sc * x[a];
      if (!need_hess) continue;
      const double ob = fi - gg * (ipw_[k] * Y_[k] - mu(beta, k));
      for (std::size_t a = 0; a < p; ++a)
        for (std::size_t b = 0; b <= a; ++b) {
          out.H(a, b) += c * ob * x[a] * x[b];
          Fi(a, b) += c * fi * x[a] * x[b];
        }
    }
    if (!need_hess) return;
    for (std::size_t a = 0; a < p; ++a)
      for (std::size_t b = a + 1; b < p; ++b) { out.H(a, b) = out.H(b, a); Fi(a, b) = Fi(b, a); }
    Mat L = out.H;
    if (!cholesky(L)) out.H = Fi;
  }

  // -dU/dbeta at beta (the observed information of the estimating equation)
  Mat observed_info(const std::vector<double>& beta) const {
    Mat A(p_);
    A.zero();
    for (std::size_t k : act_) {
      const double c = w_[k];
      double sc, fi, gg, gv;
      point(beta, k, sc, fi, gg, gv);
      const double ob = fi - gg * (ipw_[k] * Y_[k] - mu(beta, k));
      const double* x = X_ + k * p_;
      for (std::size_t a = 0; a < p_; ++a)
        for (std::size_t b = 0; b <= a; ++b) A(a, b) += c * ob * x[a] * x[b];
    }
    for (std::size_t a = 0; a < p_; ++a)
      for (std::size_t b = a + 1; b < p_; ++b) A(a, b) = A(b, a);
    return A;
  }

  // eta_i (weights known) and, when `itilde` (n x pc, the influence of gamma-hat; null with pc = 0) is given or pc = 0 and
  // `with_cens`, + psi_i: n x p, row-major
  void score_residuals(const std::vector<double>& beta, bool with_cens, const std::vector<double>* itilde,
                       std::vector<double>& res) const {
    const std::size_t p = p_, pc = pc_;
    res.assign(n_ * p, 0.0);
    std::vector<double> hrow(with_cens ? n_ * p : 0, 0.0);          // omega g w Y exp(theta) x: dU / d(log weight) of each subject
    for (std::size_t k : act_) {
      const double c = w_[k];
      double sc, fi, gg, gv;
      point(beta, k, sc, fi, gg, gv);
      const double* x = X_ + k * p;
      for (std::size_t a = 0; a < p; ++a) res[k * p + a] = c * sc * x[a];
      if (with_cens && ipw_[k] * Y_[k] > 0.0)
        for (std::size_t a = 0; a < p; ++a) hrow[k * p + a] = ex_[k] * c * gv * ipw_[k] * Y_[k] * x[a];
    }
    if (!with_cens) return;
    std::vector<double> Cmat(p * pc, 0.0);
    std::vector<std::vector<double>> Fd(ng_);
    for (std::size_t g = 0; g < ng_; ++g) Fd[g].assign((ju_[g].size() + 1) * p, 0.0);
    for (std::size_t k : act_) {
      if (ipw_[k] * Y_[k] == 0.0) continue;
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
    std::vector<double> eta(res);                                    // the weights-known rows, kept while res is updated
    for (std::size_t l : act_) {
      const std::size_t g = grp_[l];
      const std::size_t kl = count_lt(ju_[g], time_[l]);
      const bool atjump = kl < ju_[g].size() && ju_[g][kl] == time_[l];
      const std::size_t kc = kl + (atjump ? 1 : 0);                  // jumps with u <= X_l
      for (std::size_t a = 0; a < p; ++a) {
        double v = 0.0;
        if (itilde) for (std::size_t b = 0; b < pc; ++b) v += Cmat[a * pc + b] * (*itilde)[l * pc + b];
        double mpart = -ex_[l] * CumA[g][kc * p + a];
        if (cens_[l] && atjump) mpart += Fg[g][kl * p + a] * s0i_[g][kl];
        res[l * p + a] = eta[l * p + a] + v + w_[l] * mpart;
      }
    }
  }

 private:
  double mu(const std::vector<double>& beta, std::size_t k) const {
    double e = off_[k];
    const double* x = X_ + k * p_;
    for (std::size_t j = 0; j < p_; ++j) e += x[j] * beta[j];
    if (link_ == BIN_LOGIT) return 1.0 / (1.0 + std::exp(-e));
    return -std::expm1(-std::exp(e));
  }
  // per-row pieces with the response yw = w_k Y_k: returns the pseudo log-likelihood term; sc = g (yw - mu), fi = g mu'
  // (expected information weight), gg = dg/deta, gv = g
  double point(const std::vector<double>& beta, std::size_t k, double& sc, double& fi, double& gg, double& gv) const {
    double e = off_[k];
    const double* x = X_ + k * p_;
    for (std::size_t j = 0; j < p_; ++j) e += x[j] * beta[j];
    const double yw = ipw_[k] * Y_[k];
    if (link_ == BIN_LOGIT) {
      const double m = 1.0 / (1.0 + std::exp(-e));
      sc = yw - m;
      fi = m * (1.0 - m);
      gg = 0.0;
      gv = 1.0;
      return yw * e - (e > 0.0 ? e + std::log1p(std::exp(-e)) : std::log1p(std::exp(e)));
    }
    const double u = std::exp(e), em = std::expm1(u);              // mu = 1 - exp(-u)
    const double mm = -std::expm1(-u);
    gv = u / mm;
    sc = yw * gv - u;
    fi = u * u / em;
    const double q = mm * mm;
    gg = q > 0.0 ? u * (mm - u * std::exp(-u)) / q : 0.0;
    return (yw > 0.0 ? yw * std::log(em) : 0.0) - u;
  }

  std::size_t n_, p_, pc_;
  const double* time_;
  const double* X_;
  const double* Z_;
  int link_;
  std::vector<double> w_, off_;
  std::vector<std::size_t> grp_;
  std::vector<char> cens_;
  std::vector<double> Y_, ipw_, theta_, ex_;
  std::vector<std::size_t> ks_;
  double tau_;
  std::size_t ng_ = 1, nev_ = 0;
  std::vector<std::size_t> act_;
  std::vector<std::vector<double>> ju_, dl_, s0i_, cumL_, cumH_;
};

}  // namespace survcore
