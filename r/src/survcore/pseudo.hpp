// survcore: pseudo-observation regression (ADR-017).
//   pseudo_obs  - exact jackknife pseudo-observations of the Aalen-Johansen / Kaplan-Meier functionals
//                 (cumulative incidence, survival, restricted mean survival time, restricted mean time lost).
//   pseudo_gee  - generalised estimating equation with an independence working covariance and a constant
//                 variance function on the pseudo-observations, with the sandwich variance.
// Sources (project rule 10):
//   Andersen, Klein & Rosthoj (2003), Biometrika 90:15-27: theta_i = n theta-hat - (n - 1) theta-hat^(-i) and the
//     estimating equation sum_i x_i mu'(eta_i) (theta_i - mu_i) = 0 (their eq. 2-3).
//   Klein & Andersen (2005), Biometrics 61:223-229: several time points (one intercept per time, rows stacked).
//   Aalen & Johansen (1978), Scand J Stat 5:141-150: the estimator that is leaving-one-out (as nonparametric.hpp).
//   Liang & Zeger (1986), Biometrika 73:13-22: the sandwich variance (HC0, no small-sample factor), scores summed
//     within clusters (here: the rows of a subject, Lee, Wei & Amato 1992, see expand.hpp).
//   McCullagh & Nelder (1989), sec. 2.5 (iteratively reweighted least squares) for the fit; the constant variance
//     function is the quasi-likelihood of `quasi(variance = "constant")`.
// The leave-one-out estimate is exact for every subject (O(n nt) after sorting); no approximation of the
// influence function is used (stability before speed, project rule 3).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>

#include "survcore/expand.hpp"
#include "survcore/linalg.hpp"
#include "survcore/newton.hpp"
#include "sorting.hpp"

namespace survcore {

enum PseudoType { PSEUDO_CUMINC = 0, PSEUDO_SURVIVAL = 1, PSEUDO_RMST = 2, PSEUDO_RMTL = 3 };
enum PseudoLink { PG_IDENTITY = 0, PG_LOG = 1, PG_CLOGLOG = 2, PG_LOGIT = 3 };

// theta: n x nt row-major pseudo-observations; est: nt values of the full-sample estimate. ev: increasing, > 0; events at t <= ev count.
// Restricted means: integral over [0, tau] of the step functions S (rmst) or F_cause (rmtl).
// The leave-one-out estimate is exact and is put together from three parts of the product-limit recursion, so that a subject costs O(nt) and not
// O(n): the distinct times before the subject's own (its risk sets lose one subject), its own time (it loses the subject and its event), and the
// later times (unchanged). The recursion is linear in S, so that the later times are summarised by the quantities of a process that starts there with
// S = 1, F = 0; these come from a backward recursion without subtractions or divisions.
inline void pseudo_obs(std::size_t n, const double* time, const int* status, int cause, int type, std::size_t nt, const double* ev,
                       double* theta, double* est) {
  std::vector<std::size_t> ord(n), at(n);                 // at: position of the subject's time among the distinct times
  std::iota(ord.begin(), ord.end(), 0);
  stable_order(ord, time);
  std::vector<double> g, all, own, risk;                  // distinct times, events of any cause and of this cause, numbers at risk
  for (std::size_t q = 0; q < n;) {
    const double t = time[ord[q]];
    double da = 0.0, dc = 0.0;
    std::size_t j = q;
    for (; j < n && time[ord[j]] == t; ++j) {
      const int s = status[ord[j]];
      at[ord[j]] = g.size();
      if (s >= 1) { da += 1.0; if (s == cause) dc += 1.0; }
    }
    g.push_back(t); all.push_back(da); own.push_back(dc); risk.push_back(static_cast<double>(n - q));
    q = j;
  }
  const std::size_t D = g.size();
  struct State { double S = 1.0, F = 0.0, aS = 0.0, aF = 0.0; };
  auto step = [](State& s, double da, double dc, double r) {
    if (da > 0.0 && r > 0.0) { s.F += s.S * dc / r; s.S *= 1.0 - da / r; }
  };
  auto value = [type](const State& s) {
    switch (type) { case PSEUDO_CUMINC: return s.F; case PSEUDO_SURVIVAL: return s.S; case PSEUDO_RMST: return s.aS; default: return s.aF; }
  };
  // state just before every distinct time when the subject left out has a later or this time (risk sets smaller by one)
  std::vector<State> pre(D);
  { State s;
    double cur = 0.0;
    for (std::size_t k = 0; k < D; ++k) {
      s.aS += s.S * (g[k] - cur); s.aF += s.F * (g[k] - cur);
      cur = g[k];
      pre[k] = s;
      step(s, all[k], own[k], risk[k] - 1.0);
    } }
  const double dn = static_cast<double>(n);
  std::vector<State> post(D + 1);                         // process started just after distinct time k - 1 with S = 1, at the time ev
  std::vector<double> full(nt);
  for (std::size_t e = 0; e < nt; ++e) {
    const double tau = ev[e];
    const std::size_t m = static_cast<std::size_t>(std::upper_bound(g.begin(), g.end(), tau) - g.begin());   // distinct times <= tau
    State s;                                              // nothing happens after the last of them
    s.aS = m > 0 ? tau - g[m - 1] : tau;
    post[m] = s;
    for (std::size_t k = m; k-- > 0;) {
      const double q = all[k] > 0.0 ? 1.0 - all[k] / risk[k] : 1.0, h = own[k] > 0.0 ? own[k] / risk[k] : 0.0, from = k > 0 ? g[k - 1] : 0.0;
      s.F = h + q * s.F;
      s.aF = h * (tau - g[k]) + q * s.aF;
      s.aS = (g[k] - from) + q * s.aS;
      s.S = q * s.S;
      post[k] = s;
    }
    full[e] = value(post[0]);
    // a subject with a time after tau: only its risk sets matter
    State late = m > 0 ? pre[m - 1] : State();
    if (m > 0) step(late, all[m - 1], own[m - 1], risk[m - 1] - 1.0);
    const double from = m > 0 ? g[m - 1] : 0.0;
    late.aS += late.S * (tau - from); late.aF += late.F * (tau - from);
    const double later = dn * full[e] - (dn - 1.0) * value(late);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t k = at[i];
      if (k >= m) { theta[i * nt + e] = later; continue; }
      State v = pre[k];
      step(v, all[k] - (status[i] >= 1 ? 1.0 : 0.0), own[k] - (status[i] == cause ? 1.0 : 0.0), risk[k] - 1.0);
      const State& p = post[k + 1];
      const double S0 = v.S, F0 = v.F;
      v.F = F0 + S0 * p.F;
      v.aF += F0 * (tau - g[k]) + S0 * p.aF;
      v.aS += S0 * p.aS;
      v.S = S0 * p.S;
      theta[i * nt + e] = dn * full[e] - (dn - 1.0) * value(v);
    }
  }
  if (est) for (std::size_t e = 0; e < nt; ++e) est[e] = full[e];
}

inline double pg_linkinv(int link, double e) {
  switch (link) {
    case PG_IDENTITY: return e;
    case PG_LOG: return std::exp(e);
    case PG_CLOGLOG: return -std::expm1(-std::exp(e));
    default: return 1.0 / (1.0 + std::exp(-e));
  }
}
inline double pg_mueta(int link, double e) {
  switch (link) {
    case PG_IDENTITY: return 1.0;
    case PG_LOG: return std::exp(e);
    case PG_CLOGLOG: return std::exp(e - std::exp(e));
    default: { const double m = 1.0 / (1.0 + std::exp(-e)); return m * (1.0 - m); }
  }
}
// second derivative of the inverse link, given the mean m and its first derivative d
inline double pg_mueta2(int link, double e, double m, double d) {
  switch (link) {
    case PG_IDENTITY: return 0.0;
    case PG_LOG: return d;
    case PG_CLOGLOG: return d * (1.0 - std::exp(e));
    default: return d * (1.0 - 2.0 * m);
  }
}
inline double pg_link(int link, double m) {
  switch (link) {
    case PG_IDENTITY: return m;
    case PG_LOG: return std::log(m);
    case PG_CLOGLOG: return std::log(-std::log1p(-m));
    default: return std::log(m / (1.0 - m));
  }
}
inline bool pg_valid(int link, double mu, double dmu) {
  if (!std::isfinite(mu) || !std::isfinite(dmu) || !(dmu > 0.0)) return false;
  if (link == PG_LOG) return mu > 0.0;
  if (link == PG_CLOGLOG || link == PG_LOGIT) return mu > 0.0 && mu < 1.0;
  return true;
}

// Returns 0, or -4 when no valid fit was reached (starting values, a singular X'WX, non-finite values).
// var_model: dispersion-scaled inverse of X'WX (the glm variance); var_robust: sandwich over clusters (cl null: rows).
inline double wi_of(const double* w, std::size_t i) { return w ? w[i] : 1.0; }

inline int pseudo_gee(std::size_t N, std::size_t p, const double* y, const double* X, int link, const double* w,
                      const double* off, const int* cl, std::size_t nc, int max_iter, double tol, double* beta, double* var_robust,
                      double* var_model, double* grad_maxabs, int* iterations, int* converged, int* flags) {
  *iterations = 0; *converged = 0; *flags = 0; *grad_maxabs = std::numeric_limits<double>::quiet_NaN();
  double sw = 0.0, sy = 0.0;
  for (std::size_t i = 0; i < N; ++i) { const double wi = w ? w[i] : 1.0; sw += wi; sy += wi * y[i]; }
  if (!(sw > 0.0)) return -4;
  double mustart = sy / sw;
  if (link == PG_LOG && !(mustart > 0.0)) { *flags |= FIT_NONFINITE; return -4; }
  if (link == PG_CLOGLOG || link == PG_LOGIT) mustart = std::min(std::max(mustart, 1e-3), 1.0 - 1e-3);
  std::vector<double> b(p, 0.0), bnew(p), eta(N), mu(N), dmu(N), z(N), wt(N);
  bool have_old = false, close = false;
  for (std::size_t i = 0; i < N; ++i) { eta[i] = pg_link(link, mustart); mu[i] = mustart; }
  for (int it = 1; it <= max_iter; ++it) {
    *iterations = it;
    double dev = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
      dmu[i] = pg_mueta(link, eta[i]);
      const double wi = w ? w[i] : 1.0;
      z[i] = (eta[i] - (off ? off[i] : 0.0)) + (y[i] - mu[i]) / dmu[i];
      wt[i] = wi * dmu[i] * dmu[i];
      dev += wi * (y[i] - mu[i]) * (y[i] - mu[i]);
    }
    Mat A(p);
    std::vector<double> rhs(p, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
      if (!(wt[i] > 0.0)) continue;
      const double* xi = X + i * p;
      // first iteration: weighted least squares on the working response (starting value, as glm.fit); afterwards the Fisher
      // scoring step delta = (X'WX)^-1 U(beta), whose rounding error is relative to the small step, not to beta
      const double r_i = have_old ? wi_of(w, i) * dmu[i] * (y[i] - mu[i]) : wt[i] * z[i];
      for (std::size_t a = 0; a < p; ++a) {
        rhs[a] += r_i * xi[a];
        for (std::size_t c = 0; c <= a; ++c) A(a, c) += wt[i] * xi[a] * xi[c];
      }
    }
    for (std::size_t a = 0; a < p; ++a) for (std::size_t c = a + 1; c < p; ++c) A(a, c) = A(c, a);
    // Fisher scoring converges slowly when the residuals are large (few events, an extreme covariate value). Near the solution the step uses
    // the exact derivative of the estimating equation, -dU/dbeta = sum w {mu'^2 - (y - mu) mu''} x x', when it is positive definite (Newton's
    // method; the equation, and so the solution, is the same).
    Mat O;
    if (close && link != PG_IDENTITY) {
      O = Mat(p);
      for (std::size_t i = 0; i < N; ++i) {
        const double* xi = X + i * p;
        const double v = wi_of(w, i) * (dmu[i] * dmu[i] - (y[i] - mu[i]) * pg_mueta2(link, eta[i], mu[i], dmu[i]));
        for (std::size_t a = 0; a < p; ++a) for (std::size_t c = 0; c <= a; ++c) O(a, c) += v * xi[a] * xi[c];
      }
      for (std::size_t a = 0; a < p; ++a) for (std::size_t c = a + 1; c < p; ++c) O(a, c) = O(c, a);
      if (!cholesky(O)) O = Mat();
    }
    if (O.n == p) chol_solve(O, rhs);
    else {
      if (!cholesky(A)) { *flags |= FIT_INFO_NOT_PD; return -4; }
      chol_solve(A, rhs);
    }
    bnew = rhs;
    if (have_old) for (std::size_t a = 0; a < p; ++a) bnew[a] += b[a];
    // step halving towards the previous iterate while the mean or the deviance is not acceptable
    for (int half = 0;; ++half) {
      bool ok = true;
      double dev_new = 0.0;
      for (std::size_t i = 0; i < N && ok; ++i) {
        double e = off ? off[i] : 0.0;
        const double* xi = X + i * p;
        for (std::size_t a = 0; a < p; ++a) e += xi[a] * bnew[a];
        const double m = pg_linkinv(link, e), d = pg_mueta(link, e);
        if (!pg_valid(link, m, d)) { ok = false; break; }
        eta[i] = e; mu[i] = m;
        const double wi = w ? w[i] : 1.0;
        dev_new += wi * (y[i] - m) * (y[i] - m);
      }
      if (ok && (!have_old || dev_new <= dev * (1.0 + 1e-12) || half >= 30 || link == PG_IDENTITY)) break;
      if (!have_old && !ok) { *flags |= FIT_NONFINITE; return -4; }
      if (half >= 30) { *flags |= FIT_NONFINITE; return -4; }
      for (std::size_t a = 0; a < p; ++a) bnew[a] = 0.5 * (bnew[a] + b[a]);
    }
    double dmax = 0.0, bmax = 1.0;
    for (std::size_t a = 0; a < p; ++a) { dmax = std::max(dmax, std::fabs(bnew[a] - b[a])); bmax = std::max(bmax, std::fabs(bnew[a])); }
    b = bnew;
    have_old = true;
    close = it > 1 && dmax <= 0.1 * bmax;
    if (it > 1 && dmax <= tol * bmax) { *converged = 1; break; }
  }
  if (!*converged) *flags |= FIT_MAX_ITER;
  // final quantities at b
  std::vector<double> U(N * p);
  Mat A(p);
  std::vector<double> sc(p, 0.0);
  double rss = 0.0, nw = 0.0;
  for (std::size_t i = 0; i < N; ++i) {
    double e = off ? off[i] : 0.0;
    const double* xi = X + i * p;
    for (std::size_t a = 0; a < p; ++a) e += xi[a] * b[a];
    const double m = pg_linkinv(link, e), d = pg_mueta(link, e), wi = w ? w[i] : 1.0;
    if (!pg_valid(link, m, d)) { *flags |= FIT_NONFINITE; return -4; }
    rss += wi * (y[i] - m) * (y[i] - m);
    if (wi > 0.0) nw += 1.0;
    for (std::size_t a = 0; a < p; ++a) {
      U[i * p + a] = wi * d * (y[i] - m) * xi[a];
      sc[a] += U[i * p + a];
      for (std::size_t c = 0; c <= a; ++c) A(a, c) += wi * d * d * xi[a] * xi[c];
    }
  }
  double g = 0.0;
  for (std::size_t a = 0; a < p; ++a) g = std::max(g, std::fabs(sc[a]));
  *grad_maxabs = g;
  for (std::size_t a = 0; a < p; ++a) for (std::size_t c = a + 1; c < p; ++c) A(a, c) = A(c, a);
  if (!cholesky(A)) { *flags |= FIT_INFO_NOT_PD; return -4; }
  const Mat V = chol_inverse(A);
  const double disp = nw > static_cast<double>(p) ? rss / (nw - static_cast<double>(p)) : std::numeric_limits<double>::quiet_NaN();
  for (std::size_t a = 0; a < p; ++a) {
    beta[a] = b[a];
    if (var_model) for (std::size_t c = 0; c < p; ++c) var_model[a * p + c] = V(a, c) * disp;
  }
  if (var_robust) sandwich(N, p, U.data(), cl, nc, V.a.data(), var_robust);
  return 0;
}


// ---- corrected variance of the estimating equation (ADR-017, stage 2) -------------------------------------------------------
// Sources: Overgaard, Parner & Pedersen (2017), Ann Statist 45:1988-2015, and Mack, Overgaard & Dobler (arXiv:2510.06815, eq. 7):
//   Sigma = n^-1 sum_k { A_k (phi(F_n) + phi'_{F_n}(delta_k - F_n) - mu_k) + h_k }^{(x)2},
//   h_k = n^-1 sum_j A_j phi''_{F_n}(delta_k - F_n, delta_j - F_n), Var(beta) = M^-1 Sigma M^-1 / n, M = -n^-1 sum A_i mu'_i x_i'.
// phi is the Aalen-Johansen functional. Here its first and second von Mises derivatives are obtained exactly (no finite
// differences): phi is evaluated on the weighted empirical measure with case weights w_j = 1 + tau d_j (the estimator is invariant to
// the scale of the weights) in truncated Taylor arithmetic of order 2 in tau, so that phi'(d) is the coefficient of tau and
// phi''(d, d) = 2 x the coefficient of tau^2; the mixed derivative follows by polarisation, phi''(u, v) = c2(u + v) - c2(u) - c2(v).
// The direction of the first argument is u_k = n e_k - 1 (the measure delta_k - F_n); the second is the signed measure
// G = n^-1 sum_j (A_j - mean A) delta_j, one direction per component of A. Tied times need no special handling (the functional
// groups them as the estimator does), unlike the implementation of `eventglm`.
// **Extensions (project rule 10(c)):** several time points (the per-subject terms are summed over the times, the stacked
// estimating equation of Klein & Andersen 2005), case weights (A includes them), clusters (the per-subject terms are summed within
// a cluster) and the restricted-mean functionals; the source treats one time, one subject per observation. Validated against
// `eventglm` (one time, no ties) and by Monte Carlo.
struct Jet { double c0 = 0.0, c1 = 0.0, c2 = 0.0; };
inline Jet operator+(const Jet& a, const Jet& b) { return {a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2}; }
inline Jet operator-(const Jet& a, const Jet& b) { return {a.c0 - b.c0, a.c1 - b.c1, a.c2 - b.c2}; }
inline Jet operator*(const Jet& a, const Jet& b) { return {a.c0 * b.c0, a.c0 * b.c1 + a.c1 * b.c0, a.c0 * b.c2 + a.c1 * b.c1 + a.c2 * b.c0}; }
inline Jet operator*(double c, const Jet& a) { return {c * a.c0, c * a.c1, c * a.c2}; }
inline Jet jet_recip(const Jet& b) {
  const double r0 = 1.0 / b.c0, r1 = -b.c1 * r0 * r0;
  return {r0, r1, -(b.c1 * r1 + b.c2 * r0) * r0};
}

// weighted Aalen-Johansen functional with weights 1 + tau dir[j] (sorted positions), as a jet at ev[0..nt)
inline void pseudo_aj_jet(const std::vector<double>& st, const std::vector<int>& sc, int cause, int type, const std::vector<double>& dir,
                          const double* ev, std::size_t nt, Jet* out) {
  const std::size_t n = st.size();
  Jet Ytot; Ytot.c0 = static_cast<double>(n);
  for (std::size_t j = 0; j < n; ++j) Ytot.c1 += dir[j];
  Jet S; S.c0 = 1.0; Jet F, areaS, areaF, left;
  double cur = 0.0;
  std::size_t e = 0;
  auto emit = [&](std::size_t k) {
    const double dt = ev[k] - cur;
    switch (type) {
      case PSEUDO_CUMINC: out[k] = F; break;
      case PSEUDO_SURVIVAL: out[k] = S; break;
      case PSEUDO_RMST: out[k] = areaS + dt * S; break;
      default: out[k] = areaF + dt * F; break;
    }
  };
  for (std::size_t i = 0; i < n;) {
    const double g = st[i];
    Jet dcause, dall, cnt;
    std::size_t j = i;
    for (; j < n && st[j] == g; ++j) {
      cnt.c0 += 1.0; cnt.c1 += dir[j];
      if (sc[j] >= 1) { dall.c0 += 1.0; dall.c1 += dir[j]; if (sc[j] == cause) { dcause.c0 += 1.0; dcause.c1 += dir[j]; } }
    }
    while (e < nt && ev[e] < g) { emit(e); ++e; }
    areaS = areaS + (g - cur) * S;
    areaF = areaF + (g - cur) * F;
    cur = g;
    const Jet risk = Ytot - left;
    if (dall.c0 > 0.0 && risk.c0 > 0.0) {
      const Jet rr = jet_recip(risk);
      F = F + S * (dcause * rr);
      Jet one; one.c0 = 1.0;
      S = S * (one - dall * rr);
    }
    while (e < nt && ev[e] == g) { emit(e); ++e; }
    left = left + cnt;
    i = j;
  }
  while (e < nt) { emit(e); ++e; }
}

// X: N x p row-major, N = n nt, row i nt + t; w, off: per row (null: 1, 0); var: p x p. Returns 0 or -4 (singular).
inline int pseudo_var_corrected(std::size_t n, const double* time, const int* status, int cause, int type, std::size_t nt, const double* ev,
                                std::size_t p, const double* X, const double* beta, int link, const double* w, const double* off,
                                const int* cl, std::size_t ncl, double* var) {
  const std::size_t N = n * nt;
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  stable_order(ord, time);
  std::vector<double> st(n);
  std::vector<int> sc(n);
  for (std::size_t q = 0; q < n; ++q) { st[q] = time[ord[q]]; sc[q] = status[ord[q]]; }
  std::vector<double> A(N * p), mu(N), Ahat_buf;
  Mat Ahat(p);
  for (std::size_t r = 0; r < N; ++r) {
    double e = off ? off[r] : 0.0;
    for (std::size_t a = 0; a < p; ++a) e += X[r * p + a] * beta[a];
    mu[r] = pg_linkinv(link, e);
    const double d = pg_mueta(link, e), om = w ? w[r] : 1.0;
    for (std::size_t a = 0; a < p; ++a) A[r * p + a] = om * X[r * p + a] * d;
    for (std::size_t a = 0; a < p; ++a) for (std::size_t c = 0; c <= a; ++c) Ahat(a, c) += om * d * d * X[r * p + a] * X[r * p + c];
  }
  for (std::size_t a = 0; a < p; ++a) for (std::size_t c = a + 1; c < p; ++c) Ahat(a, c) = Ahat(c, a);
  if (!cholesky(Ahat)) return -4;
  const Mat V = chol_inverse(Ahat);
  // full-sample estimates, means of A over subjects (per row type t), and c2 of the directions v_{t,a}
  std::vector<double> dir0(n, 0.0), dir(n), theta(nt), Abar(nt * p, 0.0), cv(nt * p);
  { std::vector<Jet> o(nt); pseudo_aj_jet(st, sc, cause, type, dir0, ev, nt, o.data()); for (std::size_t t = 0; t < nt; ++t) theta[t] = o[t].c0; }
  for (std::size_t i = 0; i < n; ++i) for (std::size_t t = 0; t < nt; ++t) for (std::size_t a = 0; a < p; ++a) Abar[t * p + a] += A[(i * nt + t) * p + a] / static_cast<double>(n);
  for (std::size_t t = 0; t < nt; ++t) for (std::size_t a = 0; a < p; ++a) {
    for (std::size_t q = 0; q < n; ++q) dir[q] = A[(ord[q] * nt + t) * p + a] - Abar[t * p + a];
    Jet o; pseudo_aj_jet(st, sc, cause, type, dir, ev + t, 1, &o);
    cv[t * p + a] = o.c2;
  }
  std::vector<double> sv(n * p, 0.0), d2(n);                // per-subject terms (original order)
  const double dn = static_cast<double>(n);
  for (std::size_t q = 0; q < n; ++q) {
    const std::size_t i = ord[q];
    for (std::size_t j = 0; j < n; ++j) dir[j] = -1.0;
    dir[q] = dn - 1.0;
    for (std::size_t t = 0; t < nt; ++t) {
      Jet U; pseudo_aj_jet(st, sc, cause, type, dir, ev + t, 1, &U);
      const double* Ai = &A[(i * nt + t) * p];
      for (std::size_t a = 0; a < p; ++a) sv[i * p + a] += Ai[a] * (theta[t] + U.c1 - mu[i * nt + t]);
      for (std::size_t a = 0; a < p; ++a) {
        for (std::size_t j = 0; j < n; ++j) d2[j] = dir[j] + A[(ord[j] * nt + t) * p + a] - Abar[t * p + a];
        Jet Dj; pseudo_aj_jet(st, sc, cause, type, d2, ev + t, 1, &Dj);
        sv[i * p + a] += Dj.c2 - U.c2 - cv[t * p + a];
      }
    }
  }
  sandwich(n, p, sv.data(), cl, ncl, V.a.data(), var);
  return 0;
}

}  // namespace survcore
