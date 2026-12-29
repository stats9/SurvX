// SurvX core: ROC curves with covariates (plan step R8c, ADR-018; docs/R8C_ROCREG_DESIGN.md). y = 1 cases, larger marker values
// indicate the case; Z is the n x p design of the covariates (row-major) whose first column is the intercept.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>

#include "survcore/linalg.hpp"
#include "survcore/roc.hpp"
#include "survcore/roc_more.hpp"
#include "survcore/roc_surv.hpp"

namespace survcore {

namespace roc_detail {

// The columns of a design on the given rows, centred (when the first column is the intercept) and divided by their norms, so that the units
// and the origin of a covariate have no effect on the numerical rank. ok = false: a covariate that is constant on these rows.
struct ScaledDesign {
  std::size_t p = 0;
  bool ok = true;
  std::vector<double> mean, scale, value;                            // value: row-major, rows.size() x p
  ScaledDesign(const std::vector<std::size_t>& rows, std::size_t p_, const double* Z) : p(p_), mean(p_, 0.0), scale(p_, 1.0), value(rows.size() * p_) {
    const std::size_t m = rows.size();
    bool intercept = p > 0;
    for (std::size_t i : rows) if (Z[i * p] != 1.0) { intercept = false; break; }
    for (std::size_t a = 0; a < p; ++a) {
      const bool centred = intercept && a > 0;
      double s = 0.0, big = 0.0, ss = 0.0;
      if (centred) { for (std::size_t i : rows) s += Z[i * p + a] / static_cast<double>(m); mean[a] = s; }
      for (std::size_t i : rows) big = std::max(big, std::fabs(Z[i * p + a]));
      if (!(big > 0.0)) { ok = false; return; }
      for (std::size_t i : rows) { const double v = (Z[i * p + a] - mean[a]) / big; ss += v * v; }
      const double norm = std::sqrt(ss);
      if (!(norm > 1e-13 * std::sqrt(static_cast<double>(m)))) { ok = false; return; }   // rounding error of a constant
      scale[a] = norm * big;
      for (std::size_t k = 0; k < m; ++k) value[k * p + a] = (Z[rows[k] * p + a] - mean[a]) / scale[a];
    }
  }
  // coefficients of the scaled columns to those of the columns given
  void back(double* b) const {
    for (std::size_t a = 0; a < p; ++a) b[a] /= scale[a];
    for (std::size_t a = 1; a < p; ++a) b[0] -= b[a] * mean[a];     // the means are 0 without an intercept
  }
};

// ordinary least squares of x on the rows of Z listed in rows; sigma with divisor m - p. false when Z is not of full rank (tolerance 1e-7
// on the scaled columns, that of stats::lm) or x has no residual variation. The columns are orthogonalised by the Gram-Schmidt process with
// a second pass (Golub & Van Loan 2013, Matrix Computations, 4th ed., secs. 5.2.7-5.2.9 and 5.3), not by the normal equations.
inline bool location_fit(const std::vector<std::size_t>& rows, const double* x, std::size_t p, const double* Z,
                         std::vector<double>& beta, double& sigma, std::vector<double>& resid) {
  const std::size_t m = rows.size();
  if (m <= p) return false;
  const ScaledDesign d(rows, p, Z);
  if (!d.ok) return false;
  std::vector<double> Q(m * p), R(p * p, 0.0);                       // Q by columns
  resid.resize(m);
  double big = 0.0;
  for (std::size_t k = 0; k < m; ++k) { resid[k] = x[rows[k]]; big = std::max(big, std::fabs(resid[k])); }
  beta.assign(p, 0.0);
  for (std::size_t a = 0; a < p; ++a) {
    double* q = Q.data() + a * m;
    for (std::size_t k = 0; k < m; ++k) q[k] = d.value[k * p + a];
    for (int pass = 0; pass < 2; ++pass)
      for (std::size_t b = 0; b < a; ++b) {
        const double* u = Q.data() + b * m;
        double r = 0.0;
        for (std::size_t k = 0; k < m; ++k) r += u[k] * q[k];
        for (std::size_t k = 0; k < m; ++k) q[k] -= r * u[k];
        R[b * p + a] += r;
      }
    double ss = 0.0;
    for (std::size_t k = 0; k < m; ++k) ss += q[k] * q[k];
    const double norm = std::sqrt(ss);
    if (!(norm > 1e-7)) return false;
    R[a * p + a] = norm;
    for (std::size_t k = 0; k < m; ++k) q[k] /= norm;
  }
  for (int pass = 0; pass < 2; ++pass)
    for (std::size_t a = 0; a < p; ++a) {
      const double* u = Q.data() + a * m;
      double r = 0.0;
      for (std::size_t k = 0; k < m; ++k) r += u[k] * resid[k];
      for (std::size_t k = 0; k < m; ++k) resid[k] -= r * u[k];
      beta[a] += r;
    }
  for (std::size_t a = p; a-- > 0;) {
    for (std::size_t b = a + 1; b < p; ++b) beta[a] -= R[a * p + b] * beta[b];
    beta[a] /= R[a * p + a];
  }
  d.back(beta.data());
  double ss = 0.0;
  for (double e : resid) ss += (e / big) * (e / big);
  const double relative = std::sqrt(ss / static_cast<double>(m - p));
  sigma = relative * big;
  return relative > 1e-14 && std::isfinite(sigma);                   // below: rounding error of a marker without residual variation
}

inline double dot(const double* a, const std::vector<double>& b) {
  double s = 0.0;
  for (std::size_t k = 0; k < b.size(); ++k) s += a[k] * b[k];
  return s;
}

inline double link_inv(int link, double e) { return link == 0 ? pnorm_std(e) : 1.0 / (1.0 + std::exp(-e)); }
inline double link_fun(int link, double m) { return link == 0 ? qnorm_p(m) : std::log(m / (1.0 - m)); }

}  // namespace roc_detail

// Induced curves of a location-scale model fitted separately to controls and cases, Pepe (2003), The Statistical Evaluation of
// Medical Tests, sec. 6.3.2-6.3.3 and Result 6.4: with a = (mu1(z) - mu0(z)) / sigma1 and b = sigma0 / sigma1,
//   errors 0 (normal):    ROC(t) = Phi(a + b Phi^-1(t)), AUC = Phi(a / sqrt(1 + b^2));
//   errors 1 (empirical): the distributions of the standardised residuals of each group replace Phi (sec. 6.3.3);
//                         AUC = P(mu1 + sigma1 e1 > mu0 + sigma0 e0), ties one half.
// beta[2 p]: controls then cases; sigma[2]; sens[nz * ng] at the false positive rates fpr; ab[nz * 2].
// Returns 0 or -4 (a group whose design is not of full rank or has no residual variation).
inline int rocreg_induced(std::size_t n, const int* y, const double* x, std::size_t p, const double* Z, int errors, std::size_t nz,
                          const double* Znew, std::size_t ng, const double* fpr, double* beta, double* sigma, double* sens,
                          double* auc, double* ab) {
  std::vector<std::size_t> rows[2];
  for (std::size_t i = 0; i < n; ++i) rows[y[i]].push_back(i);
  std::vector<double> bg[2], res[2];
  for (int g = 0; g < 2; ++g) {
    if (!roc_detail::location_fit(rows[g], x, p, Z, bg[g], sigma[g], res[g])) return -4;
    for (std::size_t a = 0; a < p; ++a) beta[static_cast<std::size_t>(g) * p + a] = bg[g][a];
    for (double& e : res[g]) e /= sigma[g];
    std::sort(res[g].begin(), res[g].end());
  }
  const std::size_t n0 = res[0].size(), n1 = res[1].size();
  for (std::size_t r = 0; r < nz; ++r) {
    const double mu0 = roc_detail::dot(Znew + r * p, bg[0]), mu1 = roc_detail::dot(Znew + r * p, bg[1]);
    const double a = (mu1 - mu0) / sigma[1], b = sigma[0] / sigma[1];
    ab[r * 2] = a; ab[r * 2 + 1] = b;
    if (errors == 0) {
      for (std::size_t g = 0; g < ng; ++g)
        sens[r * ng + g] = fpr[g] <= 0.0 ? 0.0 : (fpr[g] >= 1.0 ? 1.0 : pnorm_std(a + b * qnorm_p(fpr[g])));
      auc[r] = pnorm_std(a / std::sqrt(1.0 + b * b));
      continue;
    }
    for (std::size_t g = 0; g < ng; ++g) {
      // the false positive rate fpr is attained at the threshold of the (1 - fpr) quantile of the controls
      const double need = (1.0 - fpr[g]) * static_cast<double>(n0);
      const std::size_t k = need <= 1e-9 ? 0 : static_cast<std::size_t>(std::ceil(need - 1e-9));
      if (k == 0) { sens[r * ng + g] = 1.0; continue; }
      const double c = mu0 + sigma[0] * res[0][std::min(k, n0) - 1];
      const std::size_t above = static_cast<std::size_t>(res[1].end() - std::upper_bound(res[1].begin(), res[1].end(),
                                                                                       (c - mu1) / sigma[1]));
      sens[r * ng + g] = static_cast<double>(above) / static_cast<double>(n1);
    }
    double s = 0.0;
    for (double e1 : res[1]) {
      const double v = (mu1 + sigma[1] * e1 - mu0) / sigma[0];
      const auto lo = std::lower_bound(res[0].begin(), res[0].end(), v), hi = std::upper_bound(lo, res[0].end(), v);
      s += static_cast<double>(lo - res[0].begin()) + 0.5 * static_cast<double>(hi - lo);
    }
    auc[r] = s / (static_cast<double>(n0) * static_cast<double>(n1));
  }
  return 0;
}

// Placement values of the cases in the covariate-specific distribution of the controls (Janes & Pepe 2009, Biometrika
// 96:371-382, sec. 3.1): ge = P(control >= y | z), mid = P(control > y | z) + P(control = y | z) / 2.
//   method 0 stratified (empirical distribution of the controls of the stratum), 1 linear location model of the controls with
//   normal errors, 2 with the empirical distribution of the residuals. Returns 0, -3 (a stratum of a case without controls) or -4.
inline int roc_placements(std::size_t n, const int* y, const double* x, std::size_t p, const double* Z, const int* strata,
                          int method, std::vector<double>& ge, std::vector<double>& mid, std::vector<std::size_t>& cases) {
  std::vector<std::size_t> ctrl;
  cases.clear();
  for (std::size_t i = 0; i < n; ++i) (y[i] == 1 ? cases : ctrl).push_back(i);
  ge.assign(cases.size(), 0.0); mid.assign(cases.size(), 0.0);
  auto place = [](const std::vector<double>& s, double v, double& a, double& b) {
    const auto lo = std::lower_bound(s.begin(), s.end(), v), hi = std::upper_bound(lo, s.end(), v);
    a = static_cast<double>(s.end() - lo) / static_cast<double>(s.size());
    b = (static_cast<double>(s.end() - hi) + 0.5 * static_cast<double>(hi - lo)) / static_cast<double>(s.size());
  };
  if (method == 0) {
    int K = 0;
    for (std::size_t i = 0; i < n; ++i) K = std::max(K, strata[i] + 1);
    std::vector<std::vector<double>> s(static_cast<std::size_t>(K));
    for (std::size_t i : ctrl) s[static_cast<std::size_t>(strata[i])].push_back(x[i]);
    for (auto& v : s) std::sort(v.begin(), v.end());
    for (std::size_t q = 0; q < cases.size(); ++q) {
      const std::vector<double>& v = s[static_cast<std::size_t>(strata[cases[q]])];
      if (v.empty()) return -3;
      place(v, x[cases[q]], ge[q], mid[q]);
    }
    return 0;
  }
  std::vector<double> beta, res;
  double sigma = 0.0;
  if (!roc_detail::location_fit(ctrl, x, p, Z, beta, sigma, res)) return -4;
  for (double& e : res) e /= sigma;
  std::sort(res.begin(), res.end());
  for (std::size_t q = 0; q < cases.size(); ++q) {
    const double v = (x[cases[q]] - roc_detail::dot(Z + cases[q] * p, beta)) / sigma;
    if (method == 1) ge[q] = mid[q] = pnorm_up(v);
    else place(res, v, ge[q], mid[q]);
  }
  return 0;
}

// Covariate-adjusted curve of Janes & Pepe (2009), eq. (1) and sec. 3.1: AROC(t) = proportion of the cases whose placement value
// is at most t; the area is 1 - mean placement value (ties one half).
inline int roc_adjusted(std::size_t n, const int* y, const double* x, std::size_t p, const double* Z, const int* strata,
                        int method, std::size_t ng, const double* fpr, double* sens, double& auc, double* placement) {
  std::vector<double> ge, mid;
  std::vector<std::size_t> cases;
  if (const int rc = roc_placements(n, y, x, p, Z, strata, method, ge, mid, cases)) return rc;
  std::vector<double> sorted = ge;
  std::sort(sorted.begin(), sorted.end());
  const double m = static_cast<double>(cases.size());
  for (std::size_t g = 0; g < ng; ++g)
    sens[g] = fpr[g] >= 1.0 ? 1.0
                            : static_cast<double>(std::upper_bound(sorted.begin(), sorted.end(), fpr[g] + 1e-12) - sorted.begin()) / m;
  double s = 0.0;
  for (double u : mid) s += u;
  auc = 1.0 - s / m;
  if (placement) {
    for (std::size_t i = 0; i < n; ++i) placement[i] = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t q = 0; q < cases.size(); ++q) placement[cases[q]] = ge[q];
  }
  return 0;
}

// Area below the curve t -> F(a + g F^-1(t)), F the logistic distribution function: with t = F(u) it is the integral of F(a + g u) F'(u)
// over the real line, for |g| > 1 after integration by parts and u = (w - a) / g. The integrand is smooth and falls as
// exp(-|u|), so the trapezoidal rule with step 1/2 on (-40, 40) is exact to rounding (checked against adaptive quadrature in the tests).
// In t itself the curve is singular at 0 and 1, where a rule on equal steps loses digits.
inline double logit_roc_area(double a, double g) {
  auto F = [](double u) { return 1.0 / (1.0 + std::exp(-u)); };
  const bool parts = std::fabs(g) > 1.0;
  double s = 0.0;
  for (int k = -80; k <= 80; ++k) { const double u = 0.5 * k; s += F(parts ? (u - a) / g : a + g * u) * F(u) * F(-u); }
  s *= 0.5;
  return parts && g > 0.0 ? 1.0 - s : s;
}

// Direct regression of the curve (ROC-GLM), Alonzo & Pepe (2002), Biostatistics 3:421-432, sec. 2: ROC_z(t) =
// g(z' beta + gamma h(t)), h = g^-1; binary indicators U_it = 1(placement value of case i <= t), t in the set of false positive
// rates, fitted by the estimating equation (1) (maximum likelihood of the binary regression, Fisher scoring). Placement values
// from the location model of the controls (errors 0 normal, 1 empirical). link 0 probit, 1 logit. coef[p + 1]: beta then gamma.
// Area: probit Phi(a / sqrt(1 + gamma^2)), a = z' beta; logit logit_roc_area(). Returns 0, -4 or -5 (no convergence).
inline int rocreg_glm(std::size_t n, const int* y, const double* x, std::size_t p, const double* Z, int errors, int link,
                      std::size_t nt, const double* t, std::size_t nz, const double* Znew, std::size_t ng, const double* fpr,
                      double* coef, double* sens, double* auc, int& iter) {
  std::vector<double> ge, mid;
  std::vector<std::size_t> cases;
  if (const int rc = roc_placements(n, y, x, p, Z, nullptr, errors == 0 ? 1 : 2, ge, mid, cases)) return rc;
  const std::size_t q = p + 1;
  const roc_detail::ScaledDesign d(cases, p, Z);
  if (!d.ok) return -4;
  std::vector<double> h(nt), b(q, 0.0);
  for (std::size_t l = 0; l < nt; ++l) h[l] = roc_detail::link_fun(link, t[l]);
  // the fitted probabilities and their derivatives at the accepted and at the tried coefficients, case by case
  std::vector<double> mu(2 * cases.size() * nt), trial(2 * cases.size() * nt);
  const LinkTable& table = link_table(link);
  auto loglik = [&](const std::vector<double>& c) {
    double ll = 0.0;
    for (std::size_t k = 0; k < cases.size(); ++k) {
      double eta = 0.0;
      for (std::size_t a = 0; a < p; ++a) eta += d.value[k * p + a] * c[a];
      for (std::size_t l = 0; l < nt; ++l) {
        double* cell = trial.data() + 2 * (k * nt + l);
        table.at(eta + c[p] * h[l], cell[0], cell[1]);
        const double m = std::min(1.0 - 1e-15, std::max(1e-15, cell[0]));
        ll += ge[k] <= t[l] + 1e-12 ? std::log(m) : std::log1p(-m);
      }
    }
    return ll;
  };
  double ll = loglik(b);
  mu.swap(trial);
  bool converged = false;
  for (iter = 1; iter <= 100 && !converged; ++iter) {
    Mat I(q);
    std::vector<double> U(q, 0.0);
    for (std::size_t k = 0; k < cases.size(); ++k) {
      const double* z = d.value.data() + k * p;
      double s0 = 0.0, s1 = 0.0, w0 = 0.0, w1 = 0.0, w2 = 0.0;      // sums over the rates of the case
      for (std::size_t l = 0; l < nt; ++l) {
        const double m = std::min(1.0 - 1e-12, std::max(1e-12, mu[2 * (k * nt + l)])), v = m * (1.0 - m);
        const double d = link == 0 ? mu[2 * (k * nt + l) + 1] : v;
        const double s = d * ((ge[k] <= t[l] + 1e-12 ? 1.0 : 0.0) - m) / v, w = d * d / v;
        s0 += s; s1 += s * h[l];
        w0 += w; w1 += w * h[l]; w2 += w * h[l] * h[l];
      }
      for (std::size_t a = 0; a < p; ++a) {
        U[a] += z[a] * s0;
        for (std::size_t c = 0; c < p; ++c) I(a, c) += z[a] * z[c] * w0;
        I(a, p) += z[a] * w1; I(p, a) += z[a] * w1;
      }
      U[p] += s1; I(p, p) += w2;
    }
    if (!cholesky(I)) return -4;
    chol_solve(I, U);
    double step = 1.0;
    for (int half = 0; half < 40; ++half, step *= 0.5) {
      std::vector<double> c = b;
      for (std::size_t a = 0; a < q; ++a) c[a] += step * U[a];
      const double l2 = loglik(c);
      if (l2 >= ll - 1e-10 * (std::fabs(ll) + 1.0)) {
        converged = std::fabs(l2 - ll) <= 1e-12 * (std::fabs(ll) + 1.0);
        b = c; ll = l2;
        mu.swap(trial);
        break;
      }
    }
  }
  d.back(b.data());
  for (std::size_t a = 0; a < q; ++a) coef[a] = b[a];
  if (!converged) return -5;
  for (std::size_t r = 0; r < nz; ++r) {
    double a0 = 0.0;
    for (std::size_t a = 0; a < p; ++a) a0 += Znew[r * p + a] * b[a];
    auto roc = [&](double v) {
      if (v <= 0.0) return b[p] > 0.0 ? 0.0 : 1.0;
      if (v >= 1.0) return b[p] > 0.0 ? 1.0 : 0.0;
      return roc_detail::link_inv(link, a0 + b[p] * roc_detail::link_fun(link, v));
    };
    for (std::size_t g = 0; g < ng; ++g) sens[r * ng + g] = roc(fpr[g]);
    if (link == 0) auc[r] = pnorm_std(a0 / std::sqrt(1.0 + b[p] * b[p]));
    else auc[r] = logit_roc_area(a0, b[p]);
  }
  return 0;
}

// Covariate-specific time-dependent curves, Song & Zhou (2008), Statistica Sinica 18:947-965, sec. 3: Cox model of the time on the
// marker and the covariates (eq. 3.4; beta[1 + q], marker first; cumhaz[nt] the baseline cumulative hazard at the times, at
// marker 0 and covariates 0), location model of the marker on the covariates (eq. 3.5-3.6; alpha[q + 1], intercept first) with
// the empirical distribution of its residuals. definition 0 cumulative (eq. 3.1, 3.3), 1 incident (eq. 3.2, 3.3).
// X: n x q row-major (q may be 0). sens[(r * nt + j) * ng] vertical reading of the step curve; auc[r * nt + j] its area.
// Returns 0 or -4 (location model not of full rank); a curve without cases or controls is NaN.
inline int rocreg_surv(std::size_t n, const double* x, std::size_t q, const double* X, const double* beta, int definition,
                       std::size_t nt, const double* cumhaz, std::size_t nz, const double* Xnew, std::size_t ng,
                       const double* fpr, double* alpha, double* sens, double* auc) {
  std::vector<double> Z(n * (q + 1), 1.0), a, res;
  for (std::size_t i = 0; i < n; ++i) for (std::size_t k = 0; k < q; ++k) Z[i * (q + 1) + 1 + k] = X[i * q + k];
  std::vector<std::size_t> rows(n);
  std::iota(rows.begin(), rows.end(), std::size_t(0));
  double sigma = 0.0;
  if (!roc_detail::location_fit(rows, x, q + 1, Z.data(), a, sigma, res)) return -4;
  for (std::size_t k = 0; k <= q; ++k) alpha[k] = a[k];
  std::vector<double> y(n), cm(n), km(n), sm(n, 1.0), grid(ng);
  for (std::size_t g = 0; g < ng; ++g) grid[g] = 1.0 - fpr[g];
  for (std::size_t r = 0; r < nz; ++r) {
    double mu = a[0], lp = 0.0;
    for (std::size_t k = 0; k < q; ++k) { mu += a[1 + k] * Xnew[r * q + k]; lp += beta[1 + k] * Xnew[r * q + k]; }
    for (std::size_t i = 0; i < n; ++i) y[i] = mu + res[i];
    const std::vector<std::size_t> ord = roc_detail::descending(y.data(), n, nullptr);
    for (std::size_t j = 0; j < nt; ++j) {
      for (std::size_t i = 0; i < n; ++i) {
        const double e = std::exp(beta[0] * y[i] + lp), S = std::exp(-cumhaz[j] * e);
        km[i] = S;
        cm[i] = definition == 0 ? 1.0 - S : e * S;
      }
      const CdRocCurve c = roc_detail::curve_from_masses(ord, y.data(), cm, km, sm);
      const std::size_t slot = r * nt + j;
      auc[slot] = roc_area(c);
      if (c.thr.empty()) { for (std::size_t g = 0; g < ng; ++g) sens[slot * ng + g] = std::numeric_limits<double>::quiet_NaN(); }
      else roc_at_spec(c.thr.size(), c.sens.data(), c.spec.data(), ng, grid.data(), sens + slot * ng);
    }
  }
  return 0;
}

}  // namespace survcore
