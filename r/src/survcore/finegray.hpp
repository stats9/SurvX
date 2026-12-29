// survcore: Fine-Gray proportional subdistribution hazards model.
//   Fine & Gray (1999) JASA 94:496-509, Section 4: weighted score function with
//   inverse-probability-of-censoring weights
//        w_i(t) = r_i(t) G(t) / G(X_i ^ t),
//   where G is the Kaplan-Meier estimate of the censoring distribution.
//   Subjects with a competing event stay in the risk set with weight
//   G(t-) / G(X_i-); subjects still under observation have weight 1.
//
// Algorithm: forward-backward scan, O(n p^2) per evaluation after one sort, in
// the spirit of Kawaguchi, Shen, Suchard & Li (2021), J Comput Graph Stat 30:685-693. All
// running sums are accumulated by addition only.
//
// Conventions, those of cmprsk::crr on tied data:
//  * the censoring Kaplan-Meier is evaluated left-continuously, G(t-);
//  * ties among events of interest use the Breslow form;
//  * ties between censoring and event times in psi_i as in crr's subroutine crrvv (see robust_meat).
//
// Robust variance: Fine & Gray (1999), Section 4, Sigma-hat built from
// eta_i + psi_i, where eta_i is the weighted score residual and psi_i corrects
// for the estimation of the censoring distribution. Implemented in
// robust_meat() with cumulative sums, O(n p) time.
#pragma once
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
#include "newton.hpp"
#include "nonparametric.hpp"

namespace survcore {

class FineGrayModel {
 public:
  // cause: 0 = censored, `interest` = event of interest, anything else = competing.
  // wt (null: 1): case weights v_i >= 0. Counts become sums of weights: the Kaplan-Meier estimate G of the censoring distribution, the events
  // d_j at each event time, and the weighted risk sums S0, S1 (subject i enters with v_i exp(x_i beta), a competing subject with
  // v_i exp(x_i beta) G(t-) / G(X_i-)). The score is sum_i v_i [x_i - S1/S0] dN_i, the Fine-Gray score of the data set in which subject i is
  // repeated v_i times (Breslow ties; extension of Fine & Gray 1999 to case weights, project rule 10(c); the same score as fg_expand_ext
  // followed by a weighted Cox fit). Only eval(), baseline() and the censoring estimate use the weights; robust_meat() is for wt = null.
  FineGrayModel(std::size_t n, std::size_t p, const double* time, const int* cause,
                const double* X, int interest, const double* wt = nullptr)
      : n_(n), p_(p), time_(time), X_(X), wt_(wt), ord_(n), kind_(n), gminus_(n), jle_(n) {
    std::iota(ord_.begin(), ord_.end(), 0);
    std::stable_sort(ord_.begin(), ord_.end(),
                     [&](std::size_t a, std::size_t b) { return time_[a] < time_[b]; });
    for (std::size_t i = 0; i < n; ++i)
      kind_[i] = cause[i] == 0 ? 0 : (cause[i] == interest ? 1 : 2);
    // Left-continuous censoring Kaplan-Meier G(t-) and the distinct event times.
    std::vector<double> after;
    if (wt) after = weight_after(ord_, time_, [&](std::size_t k) { return wt[k]; });
    double G = 1.0;
    for (std::size_t i = 0; i < n;) {
      const double t = time_[ord_[i]];
      double cens = 0.0, d = 0.0, leave = 0.0;
      std::size_t j = i;
      for (; j < n && time_[ord_[j]] == t; ++j) {
        const std::size_t k = ord_[j];
        gminus_[k] = G;
        leave += vw(k);
        if (kind_[k] == 0) cens += vw(k);
        if (kind_[k] == 1) d += vw(k);
      }
      if (d > 0.0) { et_.push_back(t); ed_.push_back(d); eg_.push_back(G); }
      for (std::size_t q = i; q < j; ++q) jle_[ord_[q]] = et_.size();  // # event times <= X_i
      if (cens > 0.0) G *= 1.0 - cens / (wt ? after[i] + leave : static_cast<double>(n - i));
      i = j;
    }
  }

  std::size_t n_events() const {
    double d = 0.0;
    for (double x : ed_) d += x;
    return static_cast<std::size_t>(std::ceil(d));          // case weights with a small sum are events too
  }
  const std::vector<double>& event_times() const { return et_; }

  // 1 - S(t_j-) at every distinct event time, S the product-limit estimate with the weighted risk set of the Fine-Gray model
  // (risk_sums at beta = 0: subjects under observation with weight 1, competing subjects with G(t-) / G(X_i-)). It equals the
  // Kaplan-Meier estimate of the data expanded with these weights (Geskus 2011, Biometrics 67:39-49, sec. 2), the weighted
  // "km" transform of survival::cox.zph on that data; for wt = null.
  std::vector<double> km_transform() const {
    std::vector<double> e(n_, 1.0), S0, S1;
    risk_sums(e, S0, S1);
    std::vector<double> out(et_.size());
    double s = 1.0;
    for (std::size_t j = 0; j < et_.size(); ++j) { out[j] = 1.0 - s; s *= 1.0 - ed_[j] / S0[j]; }
    return out;
  }

  void eval(const std::vector<double>& beta, Eval& out, bool need_hess) const {
    const std::size_t p = p_, m = et_.size();
    out.ll = 0.0;
    out.g.assign(p, 0.0);
    if (out.H.n != p) out.H = Mat(p);
    out.H.zero();
    std::vector<double> e(n_);
    double c = -INFINITY;
    for (std::size_t i = 0; i < n_; ++i) {
      const double* x = X_ + i * p;
      double s = 0.0;
      for (std::size_t j = 0; j < p; ++j) s += x[j] * beta[j];
      e[i] = s;
      c = std::fmax(c, s);
    }
    for (std::size_t i = 0; i < n_; ++i) {
      if (kind_[i] == 1) {
        out.ll += vw(i) * e[i];
        const double* x = X_ + i * p;
        for (std::size_t a = 0; a < p; ++a) out.g[a] += vw(i) * x[a];
      }
      e[i] = vw(i) * std::exp(e[i] - c);
    }
    std::vector<double> S0, S1;
    risk_sums(e, S0, S1);
    // Log-likelihood, gradient and the outer-product part of the information.
    std::vector<double> P(m + 1, 0.0), Q(m + 1, 0.0), a1(p);
    for (std::size_t jj = 0; jj < m; ++jj) {
      const double d = ed_[jj];
      out.ll -= d * (c + std::log(S0[jj]));
      for (std::size_t a = 0; a < p; ++a) {
        a1[a] = S1[jj * p + a] / S0[jj];
        out.g[a] -= d * a1[a];
      }
      if (need_hess)
        for (std::size_t a = 0; a < p; ++a)
          for (std::size_t b = 0; b <= a; ++b) out.H(a, b) -= d * a1[a] * a1[b];
      P[jj + 1] = P[jj] + d / S0[jj];                       // sum over t_j <= x
    }
    if (need_hess) {
      for (std::size_t jj = m; jj-- > 0;) Q[jj] = Q[jj + 1] + ed_[jj] * eg_[jj] / S0[jj];  // sum over t_j > x
      for (std::size_t i = 0; i < n_; ++i) {
        const std::size_t jl = jle_[i];
        double B = P[jl];
        if (kind_[i] == 2) B += Q[jl] / gminus_[i];
        const double eb = e[i] * B;
        if (eb == 0.0) continue;
        const double* x = X_ + i * p;
        for (std::size_t a = 0; a < p; ++a) {
          const double v = eb * x[a];
          for (std::size_t b = 0; b <= a; ++b) out.H(a, b) += v * x[b];
        }
      }
      for (std::size_t a = 0; a < p; ++a)
        for (std::size_t b = a + 1; b < p; ++b) out.H(a, b) = out.H(b, a);
    }
  }

 private:
  double vw(std::size_t i) const { return wt_ ? wt_[i] : 1.0; }
  // S0_j and S1_j of the weighted risk set at every distinct event time, given
  // e_i = exp(eta_i - c). Backward scan for subjects still under observation,
  // forward scan for competing-event subjects (IPCW weight G(t_j-) / G(X_i-)).
  void risk_sums(const std::vector<double>& e, std::vector<double>& S0, std::vector<double>& S1) const {
    const std::size_t p = p_, m = et_.size();
    S0.assign(m, 0.0);
    S1.assign(m * p, 0.0);
    std::vector<double> run1(p, 0.0);
    double run0 = 0.0;
    {
      std::size_t i = n_;
      for (std::size_t jj = m; jj-- > 0;) {
        while (i > 0 && time_[ord_[i - 1]] >= et_[jj]) {
          const std::size_t k = ord_[--i];
          const double* x = X_ + k * p;
          run0 += e[k];
          for (std::size_t a = 0; a < p; ++a) run1[a] += e[k] * x[a];
        }
        S0[jj] = run0;
        for (std::size_t a = 0; a < p; ++a) S1[jj * p + a] = run1[a];
      }
    }
    // Forward scan: add G(t_j-) * sum over competing subjects with X_i < t_j of e_i / G(X_i-).
    {
      run0 = 0.0;
      std::fill(run1.begin(), run1.end(), 0.0);
      std::size_t i = 0;
      for (std::size_t jj = 0; jj < m; ++jj) {
        while (i < n_ && time_[ord_[i]] < et_[jj]) {
          const std::size_t k = ord_[i++];
          if (kind_[k] != 2) continue;
          const double v = e[k] / gminus_[k];
          const double* x = X_ + k * p;
          run0 += v;
          for (std::size_t a = 0; a < p; ++a) run1[a] += v * x[a];
        }
        S0[jj] += eg_[jj] * run0;
        for (std::size_t a = 0; a < p; ++a) S1[jj * p + a] += eg_[jj] * run1[a];
      }
    }
  }

  std::vector<double> scaled_risk(const std::vector<double>& beta, const double* zref, double& c) const {
    std::vector<double> e(n_);
    c = -INFINITY;
    for (std::size_t i = 0; i < n_; ++i) {
      const double* x = X_ + i * p_;
      double v = 0.0;
      for (std::size_t j = 0; j < p_; ++j) v += (x[j] - (zref ? zref[j] : 0.0)) * beta[j];
      e[i] = v;
      c = std::fmax(c, v);
    }
    for (std::size_t i = 0; i < n_; ++i) e[i] = vw(i) * std::exp(e[i] - c);
    return e;
  }

 public:
  // Breslow-type baseline cumulative subdistribution hazard at covariate value
  // zref (null = zero vector): Fine & Gray (1999), Section 5.
  void baseline(const std::vector<double>& beta, const double* zref, std::vector<double>& cumhaz) const {
    double c;
    std::vector<double> e = scaled_risk(beta, zref, c), S0, S1;
    risk_sums(e, S0, S1);
    cumhaz.resize(et_.size());
    double H = 0.0;
    for (std::size_t j = 0; j < et_.size(); ++j) { H += ed_[j] / S0[j] * std::exp(-c); cumhaz[j] = H; }
  }

  // "Meat" of the sandwich: sum_i (eta_i + psi_i)(eta_i + psi_i)^T.
  // The robust variance is  I^{-1} * meat * I^{-1}  with I the information from eval().
  void robust_meat(const std::vector<double>& beta, Mat& meat) const {
    std::vector<double> res;
    score_residuals(beta, nullptr, res);
    outer_sum(res, p_, meat);
  }

  // Parts of the score test of proportional subdistribution hazards: Zhou, Fine & Laird (2013), Stat. Med. 32:3804-3811,
  // sec. 2, model (2.1) with beta(t) = beta + D(t) theta, D(t) = g(t) I_p (every column; a subset of columns is a sub-block).
  // The extended model has the covariates (Z_i, g(t) Z_i), g evaluated at the event times as cmprsk::crr evaluates its cov2 * tf(t).
  // At (beta-hat, theta = 0) the risk weights are those of the base model, so every part of the extended model is the base
  // quantity with the integrand multiplied by g(t_j) (theta block) or g(t_j)^2 (theta-theta block):
  //   U_theta = sum over events of interest of g(t_i) (Z_i - zbar(t_i)) (the score of the extended model, theta part);
  //   I (2p x 2p): the information of the extended model (Fine & Gray 1999, sec. 3, Breslow ties);
  //   Omega (2p x 2p): sum_i (eta_i + psi_i)(eta_i + psi_i)' of the extended model (Fine & Gray 1999, sec. 4).
  // The covariance A of n^{-1/2} U_theta and the statistic T = U_theta' A^-1 U_theta (chi-square, b df) follow the authors'
  // program crrSC 1.1.2 (R/pshtest.r, psh.test): A = [-I_tb I_bb^-1, I] Omega [-I_tb I_bb^-1, I]'.
  // g: one value per distinct event time of interest (event_times()). resid (nd x p): Schoenfeld-type residuals Z_i - zbar(t_i)
  // of the events of interest in time order, as crr's `res` (Fine & Gray 1999, sec. 6); rows: their row numbers.
  // Only for wt = null.
  void psh_parts(const std::vector<double>& beta, const std::vector<double>& g, std::vector<double>& U, Mat& info, Mat& omega,
                 std::vector<double>& resid, std::vector<std::size_t>& rows) const {
    const std::size_t p = p_, m = et_.size(), q = 2 * p;
    std::vector<double> res;
    score_residuals(beta, g.data(), res);
    outer_sum(res, q, omega);
    double c;
    std::vector<double> e = scaled_risk(beta, nullptr, c), S0, S1;
    risk_sums(e, S0, S1);
    // information blocks k = 0, 1, 2 (weights g^k): sum_i e_i B_i^(k) x_i x_i' - sum_j d_j g_j^k zbar_j zbar_j',
    // B_i^(k) = sum_{t_j <= X_i} d_j g_j^k / S0_j (+ for a competing subject sum_{t_j > X_i} d_j g_j^k G(t_j-) / (S0_j G(X_i-)))
    std::vector<Mat> Ik(3, Mat(p));
    std::vector<double> P(3 * (m + 1), 0.0), Q(3 * (m + 1), 0.0), zb(p);
    for (std::size_t j = 0; j < m; ++j) {
      for (std::size_t a = 0; a < p; ++a) zb[a] = S1[j * p + a] / S0[j];
      double gk = 1.0;
      for (std::size_t k = 0; k < 3; ++k, gk *= g[j]) {
        P[k * (m + 1) + j + 1] = P[k * (m + 1) + j] + ed_[j] * gk / S0[j];
        for (std::size_t a = 0; a < p; ++a)
          for (std::size_t b = 0; b <= a; ++b) Ik[k](a, b) -= ed_[j] * gk * zb[a] * zb[b];
      }
    }
    for (std::size_t j = m; j-- > 0;) {
      double gk = 1.0;
      for (std::size_t k = 0; k < 3; ++k, gk *= g[j]) Q[k * (m + 1) + j] = Q[k * (m + 1) + j + 1] + ed_[j] * eg_[j] * gk / S0[j];
    }
    for (std::size_t i = 0; i < n_; ++i) {
      const std::size_t jl = jle_[i];
      const double* x = X_ + i * p;
      for (std::size_t k = 0; k < 3; ++k) {
        double B = P[k * (m + 1) + jl];
        if (kind_[i] == 2) B += Q[k * (m + 1) + jl] / gminus_[i];
        const double eb = e[i] * B;
        if (eb == 0.0) continue;
        for (std::size_t a = 0; a < p; ++a)
          for (std::size_t b = 0; b <= a; ++b) Ik[k](a, b) += eb * x[a] * x[b];
      }
    }
    info = Mat(q);
    for (std::size_t a = 0; a < p; ++a)
      for (std::size_t b = 0; b <= a; ++b) {
        info(a, b) = info(b, a) = Ik[0](a, b);
        info(p + a, p + b) = info(p + b, p + a) = Ik[2](a, b);
        info(p + a, b) = info(b, p + a) = info(p + b, a) = info(a, p + b) = Ik[1](a, b);
      }
    // score of the theta block and the residuals of the events of interest (time order, Breslow ties)
    U.assign(p, 0.0);
    resid.clear(); rows.clear();
    for (std::size_t s = 0; s < n_; ++s) {
      const std::size_t i = ord_[s];
      if (kind_[i] != 1) continue;
      const std::size_t j = jle_[i] - 1;
      const double* x = X_ + i * p;
      rows.push_back(i);
      for (std::size_t a = 0; a < p; ++a) {
        const double r = x[a] - S1[j * p + a] / S0[j];
        resid.push_back(r);
        U[a] += g[j] * r;
      }
    }
  }

 private:
  // eta_i + psi_i of the Fine & Gray (1999) estimating equation (sec. 4), one row of length p per subject; with g (one value
  // per distinct event time, non-null) a further p columns for the covariates g(t) Z_i of the extended model of psh_parts():
  // every integral over event times t_j gets the factor g(t_j). The first p columns do not depend on g.
  void score_residuals(const std::vector<double>& beta, const double* g, std::vector<double>& res) const {
    const std::size_t p = p_, m = et_.size(), n = n_;
    const std::size_t nb = g ? 2 : 1, q = nb * p;     // blocks: 0 = weight 1, 1 = weight g(t_j)
    double c;
    std::vector<double> e = scaled_risk(beta, nullptr, c), S0, S1;
    risk_sums(e, S0, S1);
    // prefix sums over event times t_j <= x and suffix sums over t_j > x, per block
    std::vector<double> P0(nb * (m + 1), 0.0), P1(nb * (m + 1) * p, 0.0), Q0(nb * (m + 1), 0.0), Q1(nb * (m + 1) * p, 0.0);
    for (std::size_t k = 0; k < nb; ++k) {
      double* p0 = &P0[k * (m + 1)];
      double* p1 = &P1[k * (m + 1) * p];
      double* q0 = &Q0[k * (m + 1)];
      double* q1 = &Q1[k * (m + 1) * p];
      for (std::size_t j = 0; j < m; ++j) {
        const double f = k == 0 ? ed_[j] / S0[j] : ed_[j] * g[j] / S0[j];
        p0[j + 1] = p0[j] + f;
        for (std::size_t a = 0; a < p; ++a) p1[(j + 1) * p + a] = p1[j * p + a] + f * S1[j * p + a] / S0[j];
      }
      for (std::size_t j = m; j-- > 0;) {
        const double f = k == 0 ? ed_[j] * eg_[j] / S0[j] : ed_[j] * eg_[j] * g[j] / S0[j];
        q0[j] = q0[j + 1] + f;
        for (std::size_t a = 0; a < p; ++a) q1[j * p + a] = q1[(j + 1) * p + a] + f * S1[j * p + a] / S0[j];
      }
    }
    res.assign(n * q, 0.0);                    // eta_i, then eta_i + psi_i
    for (std::size_t i = 0; i < n; ++i) {
      const double* x = X_ + i * p;
      const std::size_t jl = jle_[i];
      for (std::size_t k = 0; k < nb; ++k) {
        double* r = &res[i * q + k * p];
        const double* p0 = &P0[k * (m + 1)];
        const double* p1 = &P1[k * (m + 1) * p];
        const double* q0 = &Q0[k * (m + 1)];
        const double* q1 = &Q1[k * (m + 1) * p];
        if (kind_[i] == 1) {                   // event of interest at t_{jl-1} = X_i
          const double gk = k == 0 ? 1.0 : g[jl - 1];
          for (std::size_t a = 0; a < p; ++a) r[a] += k == 0 ? x[a] - S1[(jl - 1) * p + a] / S0[jl - 1]
                                                             : gk * (x[a] - S1[(jl - 1) * p + a] / S0[jl - 1]);
        }
        for (std::size_t a = 0; a < p; ++a) r[a] -= e[i] * (x[a] * p0[jl] - p1[jl * p + a]);
        if (kind_[i] == 2) {
          const double v = e[i] / gminus_[i];
          for (std::size_t a = 0; a < p; ++a) r[a] -= v * (x[a] * q0[jl] - q1[jl * p + a]);
        }
      }
    }
    // psi_i: forward scan over distinct observed times; h(u) is non-zero only at censoring times.
    // Ties follow cmprsk::crr (subroutine crrvv): at a censoring time u, q(u) integrates over the
    // event times s >= u (an event of interest tied with the censoring is included) and over
    // competing subjects with X_j < u strictly (one tied with the censoring is not yet included).
    std::vector<double> A1(p, 0.0), Hc(q, 0.0), h(q);
    double A0 = 0.0, at_risk = static_cast<double>(n);
    for (std::size_t i = 0; i < n;) {
      const double t = time_[ord_[i]];
      double cens = 0.0;
      bool interest = false;
      std::size_t j = i;
      for (; j < n && time_[ord_[j]] == t; ++j) {
        const int kk = kind_[ord_[j]];
        if (kk == 0) cens += 1.0;
        if (kk == 1) interest = true;
      }
      if (cens > 0.0) {
        const std::size_t jq = jle_[ord_[i]] - (interest ? 1 : 0);   // number of event times < u
        for (std::size_t k = 0; k < nb; ++k)
          for (std::size_t a = 0; a < p; ++a) {
            const std::size_t ka = k * p + a;
            h[ka] = (A1[a] * Q0[k * (m + 1) + jq] - A0 * Q1[(k * (m + 1) + jq) * p + a]) / at_risk;
            Hc[ka] += h[ka] * cens / at_risk;
          }
      }
      for (std::size_t s = i; s < j; ++s) {
        const std::size_t k = ord_[s];
        if (kind_[k] == 2) {                   // competing subjects with X_k <= u, for later censoring times
          const double v = e[k] / gminus_[k];
          const double* x = X_ + k * p;
          A0 += v;
          for (std::size_t a = 0; a < p; ++a) A1[a] += v * x[a];
        }
        double* r = &res[k * q];
        for (std::size_t a = 0; a < q; ++a) r[a] += ((kind_[k] == 0 && cens > 0.0) ? h[a] : 0.0) - Hc[a];
      }
      at_risk -= static_cast<double>(j - i);
      i = j;
    }
  }

  static void outer_sum(const std::vector<double>& res, std::size_t q, Mat& out) {
    out = Mat(q);
    const std::size_t n = q ? res.size() / q : 0;
    for (std::size_t i = 0; i < n; ++i) {
      const double* r = &res[i * q];
      for (std::size_t a = 0; a < q; ++a)
        for (std::size_t b = 0; b <= a; ++b) out(a, b) += r[a] * r[b];
    }
    for (std::size_t a = 0; a < q; ++a)
      for (std::size_t b = a + 1; b < q; ++b) out(a, b) = out(b, a);
  }

 public:

 private:
  std::size_t n_, p_;
  const double* time_;
  const double* X_;
  const double* wt_;
  std::vector<std::size_t> ord_;
  std::vector<int> kind_;            // 0 censored, 1 interest, 2 competing
  std::vector<double> gminus_;       // G(X_i-)
  std::vector<std::size_t> jle_;     // number of distinct event times <= X_i
  std::vector<double> et_, ed_, eg_; // distinct event times, counts, G(t_j-)
};

}  // namespace survcore
