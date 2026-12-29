// survcore: joint direct regression of the cumulative incidences of all causes at one or several times, with a categorical exposure whose
// effect is a risk ratio, an odds ratio or a subdistribution hazard ratio (ADR-044).
//
// Source: Tanaka & Scheike (2026), Biometrics 82(3), ujag160 (main text and Supplementary Material A).
// Model, sec. 2.1 and 2.2. For cause j = 1..J, exposure level a = 0..K (0 the reference) and one time t
//     theta_ja = log RR, log OR or log SHR of level a against level 0 = e beta_ja (e: a row with an intercept and effect modifiers),
//     phi_j = sum_a log p_ja - sum_a log p_0a = z alpha_j (polytomous log-odds product),    p_0a = 1 - sum_j p_ja.
// Theorem 1: any finite (theta, phi) determines exactly one set of probabilities, whose sum over the causes is below 1.
// The three measures are differences on the scales g = log, logit and complementary log-log: with eta_ja = g_j(p_ja),
//     theta_ja = eta_ja - eta_j0.
//
// Estimating equation, sec. 3.1: sum_i D_i' W_i (w_i N_i - p_i) = 0, D = dp / d(alpha, beta), W the inverse covariance matrix of the
// multinomial indicators of the causes. With this W the equation is the gradient of the multinomial pseudo log-likelihood
//     sum_i omega_i [ sum_j w_i N_ij log p_ij + (1 - sum_j w_i N_ij) log p_i0 ],
// which is maximised by newton_fit(). A weight w_i > 1 makes 1 - w_i N_i negative; with few subjects at risk at t the equation can then have no
// root, the fitted risks of some subjects run to a sum of 1 and the fit is reported as not converged. The weights w_i = K_i / G_i(min(X_i, t)-) are those of CensWeights (binreg.hpp).
// Effects that are constant over time, sec. 3.4: beta common to the times t_1..t_M, alpha separate for each; the equation of beta is the sum
// of those of the times with equal weights (the integral over t of the source, on the grid of the times given).
//
// EXTENSIONS of the source (project rule 10(c), ADR-044; checked in validation/binjoint):
//   * Inversion (theta, phi) -> p. The source solves J (K + 1) equations by a Levenberg-Marquardt method. Here the unknowns are the
//     eta_j0 only (J equations, damped Newton steps, Jacobian diagonal plus rank one). If that fails, one equation is solved by bisection:
//     with s = sum_a log p_0a, sum_a log g_j^-1(eta_j0 + theta_ja) = phi_j + s gives eta_j0 as an increasing function of s, so that
//     sum_a log(1 - sum_j p_ja(s)) - s decreases in s and has exactly one root.
//   * The variance is the exact first-order one (infinitesimal jackknife) with the observed derivative of the equation, the Breslow or Cox
//     model of the censoring time, case weights, clusters and all times jointly; Theorems 2 and 3 of the source have the Kaplan-Meier
//     estimate in strata and the expected derivative.
//   * Wald test that the effects do not change over the times, from the joint covariance matrix (Wald 1943).
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "binreg.hpp"
#include "directcif.hpp"
#include "linalg.hpp"
#include "newton.hpp"
#include "parallel.hpp"

namespace survcore {

enum JointEffect : int { EFFECT_RR = 0, EFFECT_OR = 1, EFFECT_SHR = 2 };

// log p, p and the first two derivatives of log p in eta for the scale of an effect measure; false when p is not below 1
inline bool joint_scale(int effect, double eta, double& lp, double& p, double& d1, double& d2) {
  if (effect == EFFECT_RR) {
    lp = eta; p = std::exp(eta); d1 = 1.0; d2 = 0.0;
    return eta < 0.0;
  }
  if (effect == EFFECT_OR) {
    const double q = std::exp(-std::fabs(eta)), r = 1.0 / (1.0 + q);
    p = eta > 0.0 ? r : q * r;
    d1 = eta > 0.0 ? q * r : r;                                       // 1 - p
    lp = (eta > 0.0 ? 0.0 : eta) - std::log1p(q);
    d2 = -p * d1;
    return true;
  }
  const double u = std::exp(eta);
  if (!(u > 1e-290)) { lp = eta; p = u; d1 = 1.0; d2 = 0.0; return true; }
  p = -std::expm1(-u);
  lp = std::log(p);
  d1 = u * std::exp(-u) / p;
  d2 = d1 * (1.0 - u - d1);
  return std::isfinite(u);
}

// The probabilities of all causes and levels for one row and one time, with the derivatives that the fit needs.
class JointInverse {
 public:
  JointInverse(std::size_t J, std::size_t L, const int* effect)
      : J_(J), L_(L), d_(J * L), effect_(effect), z(J), lp(J * L), p(J * L), d1(J * L), d2(J * L), p0(L), W(J * L * d_), Q_(J), S_(J),
        r_(J), dz_(J), best_(J) {}

  // theta: J x L with theta[j L] = 0; z: start (eta_j0) on entry when warm, the solution on return
  bool solve(const double* phi, const double* theta, bool warm) {
    if (!(warm && newton(phi, theta))) {
      double top = -std::numeric_limits<double>::infinity();           // equal probabilities of the levels as a start
      double tot = 1.0;
      for (std::size_t j = 0; j < J_; ++j) top = std::max(top, phi[j] / static_cast<double>(L_));
      if (top > 0.0) { tot = 0.0; for (std::size_t j = 0; j < J_; ++j) tot += std::exp(phi[j] / static_cast<double>(L_) - top); tot += std::exp(-top); }
      else for (std::size_t j = 0; j < J_; ++j) tot += std::exp(phi[j] / static_cast<double>(L_));
      for (std::size_t j = 0; j < J_; ++j) {
        const double lq = phi[j] / static_cast<double>(L_) - (top > 0.0 ? top : 0.0) - std::log(tot);
        z[j] = effect_[j] == EFFECT_RR ? lq : effect_[j] == EFFECT_OR ? lq - std::log(-std::expm1(lq)) : std::log(-std::log(-std::expm1(lq)));
        double hi = 0.0;
        for (std::size_t a = 0; a < L_; ++a) hi = std::max(hi, theta[j * L_ + a]);
        z[j] -= hi;
      }
      if (!newton(phi, theta) && !bisect(phi, theta)) return false;
    }
    return true;
  }

  // W = d eta / d(phi, theta): rows (j, a), columns phi_1..phi_J, then theta_ja (j, a >= 1), from the state of the last evaluation
  void derivatives() {
    const std::size_t J = J_, L = L_;
    double den = 1.0;
    for (std::size_t j = 0; j < J; ++j) den += Q_[j] / S_[j];
    for (std::size_t c = 0; c < d_; ++c) {
      double T = 0.0;
      std::size_t k = c, b = 0;
      if (c < J) {
        for (std::size_t j = 0; j < J; ++j) r_[j] = j == c ? 1.0 : 0.0;
      } else {
        k = (c - J) / (L - 1);
        b = (c - J) % (L - 1) + 1;
        const double t = p[k * L + b] * d1[k * L + b] / p0[b];
        for (std::size_t j = 0; j < J; ++j) r_[j] = -t - (j == k ? d1[k * L + b] : 0.0);
      }
      for (std::size_t j = 0; j < J; ++j) T += Q_[j] * r_[j] / S_[j];
      T /= den;
      for (std::size_t j = 0; j < J; ++j) {
        const double v = (r_[j] - T) / S_[j];
        for (std::size_t a = 0; a < L; ++a) W[(j * L + a) * d_ + c] = v + (c >= J && j == k && a == b ? 1.0 : 0.0);
      }
    }
  }

  std::size_t dim() const { return d_; }

 private:
  std::size_t J_, L_, d_;
  const int* effect_;

 public:
  std::vector<double> z, lp, p, d1, d2, p0, W;

 private:
  // probabilities at z; false outside the parameter space
  bool at(const double* theta) {
    for (std::size_t a = 0; a < L_; ++a) p0[a] = 1.0;
    for (std::size_t j = 0; j < J_; ++j) {
      S_[j] = 0.0;
      for (std::size_t a = 0; a < L_; ++a) {
        const std::size_t i = j * L_ + a;
        if (!joint_scale(effect_[j], z[j] + theta[i], lp[i], p[i], d1[i], d2[i])) return false;
        p0[a] -= p[i];
        S_[j] += d1[i];
      }
      if (!(S_[j] > 0.0)) return false;
    }
    for (std::size_t a = 0; a < L_; ++a) if (!(p0[a] > 0.0)) return false;
    return true;
  }
  // residuals phi - phi(z) with their largest size; Q_j = sum_a p'_ja / p_0a
  double residual(const double* phi) {
    double s0 = 0.0, m = 0.0;
    for (std::size_t a = 0; a < L_; ++a) s0 += std::log(p0[a]);
    for (std::size_t j = 0; j < J_; ++j) {
      double s = 0.0;
      Q_[j] = 0.0;
      for (std::size_t a = 0; a < L_; ++a) { s += lp[j * L_ + a]; Q_[j] += p[j * L_ + a] * d1[j * L_ + a] / p0[a]; }
      r_[j] = phi[j] - (s - s0);
      m = std::max(m, std::fabs(r_[j]));
      if (!std::isfinite(r_[j])) return std::numeric_limits<double>::infinity();
    }
    return m;
  }
  // rounding level of the residuals: that of log p_0a = log(1 - sum p) and of phi
  double noise(const double* phi) const {
    double m = 1.0, q = 1.0;
    for (std::size_t j = 0; j < J_; ++j) m = std::max(m, std::fabs(phi[j]));
    for (std::size_t a = 0; a < L_; ++a) q = std::min(q, p0[a]);
    return 1e-15 * static_cast<double>(L_) * (4.0 * m + 1.0 / q);
  }
  bool newton(const double* phi, const double* theta) {
    if (!at(theta)) return false;
    double m = residual(phi);
    for (int it = 0; it < 60; ++it) {
      if (m <= noise(phi)) return true;
      double den = 1.0, T = 0.0;
      for (std::size_t j = 0; j < J_; ++j) { den += Q_[j] / S_[j]; T += Q_[j] * r_[j] / S_[j]; }
      T /= den;
      for (std::size_t j = 0; j < J_; ++j) { dz_[j] = (r_[j] - T) / S_[j]; best_[j] = z[j]; }
      const double old = m;
      double f = 1.0;
      bool ok = false;
      for (int h = 0; h < 12 && !ok; ++h, f *= 0.5) {
        for (std::size_t j = 0; j < J_; ++j) z[j] = best_[j] + f * dz_[j];
        if (!at(theta)) continue;
        m = residual(phi);
        ok = m < old;
      }
      if (!ok) {                                                     // no further decrease: accepted near the rounding level
        z = best_;
        if (!at(theta)) return false;
        m = residual(phi);
        return m <= 100.0 * noise(phi) && m < 1e-6;
      }
    }
    return false;
  }
  // eta_j0 with sum_a log p_ja = c < 0: log g^-1 is concave and increasing and at most eta, so that Newton's method from
  // (c - sum theta) / L increases to the root
  double level(std::size_t j, double c, const double* theta) const {
    double x = c, a_, b_, s1, s2;
    for (std::size_t a = 0; a < L_; ++a) x -= theta[j * L_ + a];
    x /= static_cast<double>(L_);
    if (effect_[j] == EFFECT_RR) return x;
    for (int it = 0; it < 500; ++it) {
      double f = -c, g = 0.0;
      for (std::size_t a = 0; a < L_; ++a) { joint_scale(effect_[j], x + theta[j * L_ + a], a_, b_, s1, s2); f += a_; g += s1; }
      const double st = -f / g;
      if (!(st > 1e-15 * (1.0 + std::fabs(x)))) break;
      x += st;
    }
    return x;
  }
  double excess(double s, const double* phi, const double* theta) {    // the decreasing function of s; -Inf outside
    for (std::size_t j = 0; j < J_; ++j) {
      if (!(phi[j] + s < 0.0)) return -std::numeric_limits<double>::infinity();
      z[j] = level(j, phi[j] + s, theta);
    }
    if (!at(theta)) return -std::numeric_limits<double>::infinity();
    double v = -s;
    for (std::size_t a = 0; a < L_; ++a) v += std::log(p0[a]);
    return v;
  }
  bool bisect(const double* phi, const double* theta) {
    double hi = 0.0, step = 1.0;
    for (std::size_t j = 0; j < J_; ++j) hi = std::min(hi, -phi[j]);
    double lo = hi - step;
    while (!(excess(lo, phi, theta) > 0.0)) { hi = lo; step *= 2.0; lo -= step; if (step > 1e6) return false; }
    for (int it = 0; it < 200; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (mid <= lo || mid >= hi) break;
      if (excess(mid, phi, theta) > 0.0) lo = mid; else hi = mid;
    }
    if (!std::isfinite(excess(lo, phi, theta))) return false;
    const std::vector<double> keep = z;
    if (newton(phi, theta)) return true;                             // the last digits
    z = keep;
    if (!at(theta)) return false;
    return residual(phi) < 1e-6;
  }

  std::vector<double> Q_, S_, r_, dz_, best_;
};

// Parameters: the effects beta (set, cause, level 1..K, column of E), one set common to all times or one per time, then the nuisance
// coefficients alpha (time, cause, column of Z).
class BinJoint {
 public:
  // cause: 0 no event observed (censored), 1..J; level: exposure 0..K; E: n x pe; Z: n x q, its first column the intercept
  BinJoint(std::size_t n, std::size_t J, std::size_t L, std::size_t M, bool constant, const int* effect, const double* time, const int* cause,
           const int* level, const double* times, std::size_t pe, const double* E, std::size_t q, const double* Z, CensWeights& cw,
           const double* weights, int threads)
      : n_(n), J_(J), L_(L), M_(M), pe_(pe), q_(q), sets_(constant ? 1 : M), nb_(J * (L - 1) * pe), P_(sets_ * nb_ + M * J * q),
        loc_(nb_ + J * q), effect_(effect), level_(level), E_(E), Z_(Z), threads_(threads), wy_(n * M, 0.0), k_(n * M, 0), ipw_(n * M),
        w_(n, 1.0), z_(n * M * J, 0.0), have_(n * M, 0), nev_(M * J, 0) {
    if (weights) w_.assign(weights, weights + n);
    for (std::size_t m = 0; m < M; ++m) {
      cw.set_horizon(times[m]);
      for (std::size_t i = 0; i < n; ++i) {
        ipw_[m * n + i] = cw.ipcw()[i];
        if (!(w_[i] > 0.0) || cause[i] < 1 || !(time[i] <= times[m])) continue;
        k_[m * n + i] = cause[i];
        wy_[m * n + i] = cw.ipcw()[i];
        ++nev_[m * J + static_cast<std::size_t>(cause[i]) - 1];
      }
    }
  }

  std::size_t n_par() const { return P_; }
  const std::vector<double>& ipcw() const { return ipw_; }              // M x n
  const std::vector<int>& n_events() const { return nev_; }             // M x J
  std::size_t beta_at(std::size_t set, std::size_t j, std::size_t a, std::size_t l) const { return set * nb_ + (j * (L_ - 1) + a - 1) * pe_ + l; }
  std::size_t alpha_at(std::size_t m, std::size_t j, std::size_t l) const { return sets_ * nb_ + (m * J_ + j) * q_ + l; }

  // no effect of the exposure and constant risks equal to the weighted means of the responses
  std::vector<double> start() const {
    std::vector<double> b(P_, 0.0);
    double sw = 0.0;
    for (std::size_t i = 0; i < n_; ++i) sw += w_[i];
    std::vector<double> r(J_);
    for (std::size_t m = 0; m < M_; ++m) {
      std::fill(r.begin(), r.end(), 0.0);
      for (std::size_t i = 0; i < n_; ++i) if (k_[m * n_ + i]) r[static_cast<std::size_t>(k_[m * n_ + i]) - 1] += w_[i] * wy_[m * n_ + i] / sw;
      double tot = 0.0;
      for (double v : r) tot += v;
      const double f = tot > 0.95 ? 0.95 / tot : 1.0;
      for (std::size_t j = 0; j < J_; ++j) b[alpha_at(m, j, 0)] = static_cast<double>(L_) * (std::log(f * r[j]) - std::log1p(-f * tot));
    }
    return b;
  }

  // pseudo log-likelihood, gradient and the negative Hessian: observed when positive definite, otherwise expected
  void eval(const std::vector<double>& par, Eval& out, bool need_hess) const {
    sums(par, out, need_hess, false, nullptr, nullptr);
    if (!need_hess || !std::isfinite(out.ll)) return;
    Mat F = out.H;
    if (cholesky(F)) return;
    Eval e;
    sums(par, e, true, true, nullptr, nullptr);
    out.H = e.H;
  }

  // at the solution: A = -dU/dpar, the terms of the equation (res, n x P) with the weights known and, when `with_cens`, with the influence of the censoring
  // model added to a copy (full)
  bool influence(const std::vector<double>& par, Mat& A, std::vector<double>& res, bool with_cens, CensWeights& cw, const double* times,
                 const std::vector<double>* itilde, std::vector<double>& full) const {
    Eval e;
    std::vector<double> rows(n_ * M_ * loc_, 0.0), h(with_cens ? n_ * M_ * loc_ : 0, 0.0);
    sums(par, e, true, false, &rows, with_cens ? &h : nullptr);
    if (!std::isfinite(e.ll)) return false;
    A = e.H;
    res.assign(n_ * P_, 0.0);
    std::vector<std::size_t> pos(loc_);
    std::vector<double> hm(n_ * loc_), rm(n_ * loc_);
    for (std::size_t m = 0; m < M_; ++m) {
      positions(m, pos);
      for (std::size_t i = 0; i < n_; ++i) for (std::size_t a = 0; a < loc_; ++a) res[i * P_ + pos[a]] += rows[(m * n_ + i) * loc_ + a];
    }
    if (!with_cens) return true;
    full = res;
    for (std::size_t m = 0; m < M_; ++m) {
      positions(m, pos);
      cw.set_horizon(times[m]);
      for (std::size_t i = 0; i < n_; ++i) {
        const double ex = cw.relative_hazard(i);
        for (std::size_t a = 0; a < loc_; ++a) hm[i * loc_ + a] = ex * h[(m * n_ + i) * loc_ + a];
      }
      std::fill(rm.begin(), rm.end(), 0.0);
      cw.add_influence(loc_, hm, itilde, rm);
      for (std::size_t i = 0; i < n_; ++i) for (std::size_t a = 0; a < loc_; ++a) full[i * P_ + pos[a]] += rm[i * loc_ + a];
    }
    return true;
  }

 private:
  // positions in the parameter vector of the local parameters of time m: beta of its set, then alpha of the time
  void positions(std::size_t m, std::vector<std::size_t>& pos) const {
    const std::size_t s = sets_ == 1 ? 0 : m;
    for (std::size_t a = 0; a < nb_; ++a) pos[a] = s * nb_ + a;
    for (std::size_t a = 0; a < J_ * q_; ++a) pos[nb_ + a] = sets_ * nb_ + m * J_ * q_ + a;
  }

  // Sums over the subjects and times. Per subject and time, u = (phi, theta) has J L components; the derivatives are taken in eta, where
  // log p_ja depends on one component and log p_0a on those of level a, and carried to u by W = d eta / du. With G = l - sum_j g_j phi_j,
  // g_j = dl / dphi_j, the Hessian in u is W' (d2 G / d eta2) W (the second derivatives of theta, linear in eta, are zero).
  // expected: with the responses replaced by their means, which gives the expected information D' W D.
  void sums(const std::vector<double>& par, Eval& out, bool need_hess, bool expected, std::vector<double>* rows, std::vector<double>* hrow) const {
    const std::size_t J = J_, L = L_, K = L - 1, d = J * L, nl = loc_;
    const std::size_t nb = direct_blocks(n_), tasks = nb * M_;
    struct Part { double ll = 0.0; std::vector<double> g, H; };
    std::vector<Part> part(tasks);
    parallel_for(static_cast<int>(tasks), threads_, [&](int task_) {
      const std::size_t task = static_cast<std::size_t>(task_), m = task / nb, bl = task % nb;
      Part& o = part[task];
      o.g.assign(nl, 0.0);
      if (need_hess) o.H.assign(nl * nl, 0.0);
      std::vector<std::size_t> pos(nl);
      positions(m, pos);
      std::vector<double> b(nl), phi(J), theta(d, 0.0), g(d), gh(d), H(d * d), C(J * J), CW(J * d), v(J), Y(J);
      for (std::size_t a = 0; a < nl; ++a) b[a] = par[pos[a]];
      JointInverse inv(J, L, effect_);
      for (std::size_t i = n_ * bl / nb; i < n_ * (bl + 1) / nb; ++i) {
        if (!(w_[i] > 0.0)) continue;
        const std::size_t mi = m * n_ + i;
        const double* e = E_ + i * pe_;
        const double* zi = Z_ + i * q_;
        for (std::size_t j = 0; j < J; ++j) {
          double s = 0.0;
          for (std::size_t l = 0; l < q_; ++l) s += zi[l] * b[nb_ + j * q_ + l];
          phi[j] = s;
          for (std::size_t a = 1; a < L; ++a) {
            double t = 0.0;
            for (std::size_t l = 0; l < pe_; ++l) t += e[l] * b[(j * K + a - 1) * pe_ + l];
            theta[j * L + a] = t;
          }
        }
        for (std::size_t j = 0; j < J; ++j) inv.z[j] = z_[mi * J + j];
        if (!inv.solve(phi.data(), theta.data(), have_[mi] != 0)) { o.ll = -std::numeric_limits<double>::infinity(); return; }
        for (std::size_t j = 0; j < J; ++j) z_[mi * J + j] = inv.z[j];
        have_[mi] = 1;
        inv.derivatives();
        const std::size_t A = static_cast<std::size_t>(level_[i]);
        const std::vector<double>& W = inv.W;
        double Y0 = 1.0;
        for (std::size_t j = 0; j < J; ++j) {
          Y[j] = expected ? inv.p[j * L + A] : (k_[mi] == static_cast<int>(j) + 1 ? wy_[mi] : 0.0);
          Y0 -= Y[j];
        }
        if (expected) Y0 = inv.p0[A];
        double ll = Y0 * std::log(inv.p0[A]);
        for (std::size_t j = 0; j < J; ++j) {
          const std::size_t c = j * L + A;
          if (Y[j] != 0.0) ll += Y[j] * inv.lp[c];
          v[j] = Y[j] * inv.d1[c] - Y0 * inv.p[c] * inv.d1[c] / inv.p0[A];
        }
        o.ll += w_[i] * ll;
        for (std::size_t c = 0; c < d; ++c) { g[c] = 0.0; for (std::size_t j = 0; j < J; ++j) g[c] += v[j] * W[(j * L + A) * d + c]; }
        // gradient of the local parameters: phi_j -> alpha_j (z_i), theta_ja -> beta_ja (e_i)
        auto spread = [&](const std::vector<double>& u, double f, double* to) {
          for (std::size_t j = 0; j < J; ++j) {
            for (std::size_t l = 0; l < q_; ++l) to[nb_ + j * q_ + l] += f * u[j] * zi[l];
            for (std::size_t a = 0; a < K; ++a) for (std::size_t l = 0; l < pe_; ++l) to[(j * K + a) * pe_ + l] += f * u[J + j * K + a] * e[l];
          }
        };
        spread(g, w_[i], o.g.data());
        if (rows) spread(g, w_[i], &(*rows)[mi * nl]);
        if (hrow && k_[mi] > 0) {                                    // the part of the gradient that is linear in the weight of the response
          const std::size_t k = static_cast<std::size_t>(k_[mi]) - 1;
          for (std::size_t j = 0; j < J; ++j) v[j] = wy_[mi] * ((j == k ? inv.d1[j * L + A] : 0.0) + inv.p[j * L + A] * inv.d1[j * L + A] / inv.p0[A]);
          for (std::size_t c = 0; c < d; ++c) { gh[c] = 0.0; for (std::size_t j = 0; j < J; ++j) gh[c] += v[j] * W[(j * L + A) * d + c]; }
          spread(gh, w_[i], &(*hrow)[mi * nl]);
        }
        if (!need_hess) continue;
        double sg = 0.0;
        if (expected) std::fill(g.begin(), g.end(), 0.0);
        for (std::size_t j = 0; j < J; ++j) sg += g[j];
        std::fill(H.begin(), H.end(), 0.0);
        for (std::size_t a = 0; a < L; ++a) {
          const double c0 = (a == A ? Y0 : 0.0) + sg, r0 = 1.0 / inv.p0[a];
          for (std::size_t j = 0; j < J; ++j) {
            const std::size_t x = j * L + a;
            const double pj = inv.p[x] * inv.d1[x];
            for (std::size_t k = 0; k < J; ++k) C[j * J + k] = c0 * pj * inv.p[k * L + a] * inv.d1[k * L + a] * r0 * r0;
            C[j * J + j] += c0 * inv.p[x] * (inv.d1[x] * inv.d1[x] + inv.d2[x]) * r0 - ((a == A ? Y[j] : 0.0) - g[j]) * inv.d2[x];
          }
          for (std::size_t j = 0; j < J; ++j)
            for (std::size_t c = 0; c < d; ++c) { double t = 0.0; for (std::size_t k = 0; k < J; ++k) t += C[j * J + k] * W[(k * L + a) * d + c]; CW[j * d + c] = t; }
          for (std::size_t r = 0; r < d; ++r)
            for (std::size_t c = 0; c <= r; ++c) { double t = 0.0; for (std::size_t j = 0; j < J; ++j) t += W[(j * L + a) * d + r] * CW[j * d + c]; H[r * d + c] += t; }
        }
        for (std::size_t r = 0; r < d; ++r) for (std::size_t c = 0; c < r; ++c) H[c * d + r] = H[r * d + c];
        // blocks of the local parameters: component c of u has the design row of its predictor
        auto block = [&](std::size_t c, std::size_t& at, std::size_t& len, const double*& x) {
          if (c < J) { at = nb_ + c * q_; len = q_; x = zi; } else { at = (c - J) * pe_; len = pe_; x = e; }
        };
        for (std::size_t r = 0; r < d; ++r) {
          std::size_t ar, lr; const double* xr; block(r, ar, lr, xr);
          for (std::size_t c = 0; c < d; ++c) {
            std::size_t ac, lc; const double* xc; block(c, ac, lc, xc);
            const double h0 = w_[i] * H[r * d + c];
            for (std::size_t s = 0; s < lr; ++s) { const double hs = h0 * xr[s]; double* row = &o.H[(ar + s) * nl + ac]; for (std::size_t t = 0; t < lc; ++t) row[t] += hs * xc[t]; }
          }
        }
      }
    });
    out.ll = 0.0;
    out.g.assign(P_, 0.0);
    if (need_hess) { if (out.H.n != P_) out.H = Mat(P_); out.H.zero(); }
    std::vector<std::size_t> pos(nl);
    for (std::size_t t = 0; t < tasks; ++t) {
      if (!std::isfinite(part[t].ll)) { out.ll = -std::numeric_limits<double>::infinity(); return; }
      positions(t / nb, pos);
      out.ll += part[t].ll;
      for (std::size_t a = 0; a < nl; ++a) out.g[pos[a]] += part[t].g[a];
      if (need_hess) for (std::size_t a = 0; a < nl; ++a) for (std::size_t c = 0; c < nl; ++c) out.H(pos[a], pos[c]) += part[t].H[a * nl + c];
    }
    if (need_hess) for (std::size_t a = 0; a < P_; ++a) for (std::size_t c = 0; c < a; ++c) out.H(a, c) = out.H(c, a) = 0.5 * (out.H(a, c) + out.H(c, a));
  }

  std::size_t n_, J_, L_, M_, pe_, q_, sets_, nb_, P_, loc_;
  const int* effect_;
  const int* level_;
  const double* E_;
  const double* Z_;
  int threads_;
  std::vector<double> wy_;                         // M x n: w_i N_i of the cause observed by the time
  std::vector<int> k_;                             // M x n: that cause, or 0
  std::vector<double> ipw_, w_;
  mutable std::vector<double> z_;                  // eta_j0 of the last evaluation, the start of the next one (one place per subject and time)
  mutable std::vector<char> have_;
  std::vector<int> nev_;
};

}  // namespace survcore
