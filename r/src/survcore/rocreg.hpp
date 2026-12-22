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

// ordinary least squares of x on the rows of Z listed in rows; sigma with divisor m - p. false when Z is not of full rank
inline bool location_fit(const std::vector<std::size_t>& rows, const double* x, std::size_t p, const double* Z,
                         std::vector<double>& beta, double& sigma, std::vector<double>& resid) {
  if (rows.size() <= p) return false;
  Mat XtX(p);
  beta.assign(p, 0.0);
  for (std::size_t i : rows)
    for (std::size_t a = 0; a < p; ++a) {
      beta[a] += Z[i * p + a] * x[i];
      for (std::size_t b = 0; b <= a; ++b) XtX(a, b) += Z[i * p + a] * Z[i * p + b];
    }
  for (std::size_t a = 0; a < p; ++a) for (std::size_t b = a + 1; b < p; ++b) XtX(a, b) = XtX(b, a);
  if (!cholesky(XtX)) return false;
  chol_solve(XtX, beta);
  double ss = 0.0;
  resid.resize(rows.size());
  for (std::size_t k = 0; k < rows.size(); ++k) {
    double mu = 0.0;
    for (std::size_t a = 0; a < p; ++a) mu += Z[rows[k] * p + a] * beta[a];
    resid[k] = x[rows[k]] - mu;
    ss += resid[k] * resid[k];
  }
  sigma = std::sqrt(ss / static_cast<double>(rows.size() - p));
  return sigma > 0.0 && std::isfinite(sigma);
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
    if (method == 1) ge[q] = mid[q] = 1.0 - pnorm_std(v);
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

// Direct regression of the curve (ROC-GLM), Alonzo & Pepe (2002), Biostatistics 3:421-432, sec. 2: ROC_z(t) =
// g(z' beta + gamma h(t)), h = g^-1; binary indicators U_it = 1(placement value of case i <= t), t in the set of false positive
// rates, fitted by the estimating equation (1) (maximum likelihood of the binary regression, Fisher scoring). Placement values
// from the location model of the controls (errors 0 normal, 1 empirical). link 0 probit, 1 logit. coef[p + 1]: beta then gamma.
// Area: probit Phi(a / sqrt(1 + gamma^2)), a = z' beta; logit by Simpson's rule. Returns 0, -4 or -5 (no convergence).
inline int rocreg_glm(std::size_t n, const int* y, const double* x, std::size_t p, const double* Z, int errors, int link,
                      std::size_t nt, const double* t, std::size_t nz, const double* Znew, std::size_t ng, const double* fpr,
                      double* coef, double* sens, double* auc, int& iter) {
  std::vector<double> ge, mid;
  std::vector<std::size_t> cases;
  if (const int rc = roc_placements(n, y, x, p, Z, nullptr, errors == 0 ? 1 : 2, ge, mid, cases)) return rc;
  const std::size_t q = p + 1;
  std::vector<double> h(nt), b(q, 0.0), row(q);
  for (std::size_t l = 0; l < nt; ++l) h[l] = roc_detail::link_fun(link, t[l]);
  auto loglik = [&](const std::vector<double>& c) {
    double ll = 0.0;
    for (std::size_t k = 0; k < cases.size(); ++k) {
      double eta = 0.0;
      for (std::size_t a = 0; a < p; ++a) eta += Z[cases[k] * p + a] * c[a];
      for (std::size_t l = 0; l < nt; ++l) {
        const double m = std::min(1.0 - 1e-15, std::max(1e-15, roc_detail::link_inv(link, eta + c[p] * h[l])));
        ll += ge[k] <= t[l] + 1e-12 ? std::log(m) : std::log1p(-m);
      }
    }
    return ll;
  };
  double ll = loglik(b);
  bool converged = false;
  for (iter = 1; iter <= 100 && !converged; ++iter) {
    Mat I(q);
    std::vector<double> U(q, 0.0);
    for (std::size_t k = 0; k < cases.size(); ++k) {
      for (std::size_t a = 0; a < p; ++a) row[a] = Z[cases[k] * p + a];
      for (std::size_t l = 0; l < nt; ++l) {
        row[p] = h[l];
        double eta = 0.0;
        for (std::size_t a = 0; a < q; ++a) eta += row[a] * b[a];
        const double m = std::min(1.0 - 1e-12, std::max(1e-12, roc_detail::link_inv(link, eta)));
        const double d = link == 0 ? roc_detail::dnorm_(eta) : m * (1.0 - m), v = m * (1.0 - m);
        const double u = ge[k] <= t[l] + 1e-12 ? 1.0 : 0.0;
        for (std::size_t a = 0; a < q; ++a) {
          U[a] += row[a] * d * (u - m) / v;
          for (std::size_t c = 0; c < q; ++c) I(a, c) += row[a] * row[c] * d * d / v;
        }
      }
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
        break;
      }
    }
  }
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
    else {
      const int m = 4000;
      double s = roc(0.0) + roc(1.0);
      for (int k = 1; k < m; ++k) s += (k % 2 ? 4.0 : 2.0) * roc(static_cast<double>(k) / m);
      auc[r] = s / (3.0 * m);
    }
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
