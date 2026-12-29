// SurvX: C API of the further ROC methods (survcore/roc_more.hpp).
#include "survcore/survcore.h"

#include <cmath>
#include <cstddef>
#include <limits>

#include <vector>

#include "survcore/roc_more.hpp"
#include "survcore/rocreg.hpp"

using namespace survcore;

namespace {
int binary_sample(int n, const int* y, const double* x) {
  if (n <= 0 || !y || !x) return -1;
  int cases = 0;
  for (int i = 0; i < n; ++i) { if (y[i] != 0 && y[i] != 1) return -1; cases += y[i]; }
  for (int i = 0; i < n; ++i) if (!std::isfinite(x[i])) return -2;
  return cases == 0 || cases == n ? -3 : 0;
}
}  // namespace

int sc_roc_venkatraman(int n1, const int* y1, const double* x1, int n2, const int* y2, const double* x2, int paired,
                       int exchange, int B, unsigned long long seed, double* stat, double* p, double* perm) try {
  if (!stat || !p || B < 1 || paired < 0 || paired > 1 || exchange < 0 || exchange > 1 || !x2) return -1;
  if (const int rc = binary_sample(n1, y1, x1)) return rc;
  if (paired == 1) {
    for (int i = 0; i < n1; ++i) if (!std::isfinite(x2[i])) return -2;
    venkatraman_paired(static_cast<std::size_t>(n1), y1, x1, x2, exchange == 1, static_cast<std::size_t>(B), seed, *stat, *p, perm);
    return 0;
  }
  if (const int rc = binary_sample(n2, y2, x2)) return rc;
  venkatraman_unpaired(static_cast<std::size_t>(n1), y1, x1, static_cast<std::size_t>(n2), y2, x2, static_cast<std::size_t>(B),
                       seed, *stat, *p, perm);
  return 0;
} catch (...) { return -9; }

int sc_roc_multiclass(int n, int c, const int* y, int ncol, const double* P, const double* cw, double* a, double* M) try {
  if (n <= 0 || c < 2 || !y || !P || !a || !M || (ncol != 1 && ncol != c)) return -1;
  const std::size_t N = static_cast<std::size_t>(n);
  for (std::size_t i = 0; i < N; ++i) if (y[i] < 0 || y[i] >= c) return -1;
  for (std::size_t k = 0; k < N * static_cast<std::size_t>(ncol); ++k) if (!std::isfinite(P[k])) return -2;
  if (cw) for (std::size_t i = 0; i < N; ++i) if (!(cw[i] >= 0.0) || !std::isfinite(cw[i])) return -2;
  return multiclass_auc(N, static_cast<std::size_t>(c), y, static_cast<std::size_t>(ncol), P, cw, a, *M) ? 0 : -3;
} catch (...) { return -9; }

int sc_roc_pairs(int n, int c, const int* y, int ncol, const double* P, const double* cw, int* m, double* sens, double* spec) try {
  if (n <= 0 || c < 2 || !y || !P || !m || !sens || !spec || (ncol != 1 && ncol != c)) return -1;
  const std::size_t N = static_cast<std::size_t>(n);
  for (std::size_t i = 0; i < N; ++i) if (y[i] < 0 || y[i] >= c) return -1;
  for (std::size_t k = 0; k < N * static_cast<std::size_t>(ncol); ++k) if (!std::isfinite(P[k])) return -2;
  if (cw) for (std::size_t i = 0; i < N; ++i) if (!(cw[i] >= 0.0) || !std::isfinite(cw[i])) return -2;
  return multiclass_curves(N, static_cast<std::size_t>(c), y, static_cast<std::size_t>(ncol), P, cw, m, sens, spec) ? 0 : -3;
} catch (...) { return -9; }

int sc_roc_power(int design, int method, int index, int solve, const double* par, int npar, double* out) try {
  if (!par || !out || npar != 13 || design < 0 || design > 2 || method < 0 || method > 1 || index < 0 || index > 2 ||
      solve < 0 || solve > 2) return -1;
  if (method == 0 && (index != 0 || design == 2)) return -1;
  RocPowerInput in;
  in.design = design; in.method = method; in.index = index;
  in.ref = par[0]; in.alt = par[1]; in.b_ref = par[2]; in.b_alt = par[3]; in.ratio = par[4]; in.alpha = par[5];
  in.sides = par[6]; in.c1 = par[9]; in.c2 = par[10]; in.rn = par[11]; in.ra = par[12];
  const double power = par[7], cases = par[8];
  if (!(in.ratio > 0.0) || !std::isfinite(in.ratio) || !(in.alpha > 0.0 && in.alpha < 1.0) ||
      !(in.sides == 1.0 || in.sides == 2.0) || !(in.b_ref > 0.0) || !(in.b_alt > 0.0) || !std::isfinite(in.b_ref + in.b_alt))
    return -2;
  if (!(std::fabs(in.rn) <= 1.0) || !(std::fabs(in.ra) <= 1.0)) return -2;
  if (index == 1 && !(in.c1 >= 0.0 && in.c2 <= 1.0 && in.c1 < in.c2)) return -2;
  if (index == 2 && !(in.c1 > 0.0 && in.c1 < 1.0)) return -2;
  auto value_ok = [&](double t) {
    if (index == 0) return t > 0.0 && t < 1.0;
    if (index == 1) return t > 0.0 && t < in.c2 - in.c1;
    return t > 0.0 && t < 1.0;
  };
  if (!value_ok(in.ref) || (solve != 2 && (!value_ok(in.alt) || in.alt == in.ref))) return -2;
  if (solve != 1 && !(power > in.alpha / in.sides && power < 1.0)) return -2;
  if (solve != 0 && !(cases >= 2.0 && std::isfinite(cases))) return -2;
  if (index == 2) { in.ref = qnorm_p(in.ref); in.alt = solve == 2 ? in.ref : qnorm_p(in.alt); }        // the test is on this scale
  double n_exact = 0.0, n_cases = 0.0, achieved = 0.0, alt = 0.0;
  if (!roc_power_solve(in, solve, power, cases, n_exact, n_cases, achieved, alt)) return -3;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  double V0 = nan, V1 = nan;
  if (method == 1) roc_detail::obu_variances(in, alt, V0, V1);
  out[0] = n_cases; out[1] = std::ceil(in.ratio * n_cases - 1e-9); out[2] = n_exact; out[3] = achieved;
  out[4] = index == 2 ? pnorm_std(alt) : alt;
  out[5] = V0; out[6] = V1; out[7] = par[0];
  return 0;
} catch (...) { return -9; }

int sc_roc_cutpoint(int n, const int* y, const double* x, int method, double* out) try {
  if (!out || method < 0 || method > 2) return -1;
  if (const int rc = binary_sample(n, y, x)) return rc;
  int cases = 0;
  for (int i = 0; i < n; ++i) cases += y[i];
  if (cases < 2 || n - cases < 2) return -3;
  if (method == 1) for (int i = 0; i < n; ++i) if (!(x[i] > 0.0)) return -2;
  double cut = 0.0, sens = 0.0, spec = 0.0, lambda = 0.0;
  if (const int rc = roc_cutpoint_model(static_cast<std::size_t>(n), y, x, method, cut, sens, spec, lambda)) return rc;
  int tp = 0, tn = 0;
  for (int i = 0; i < n; ++i) { if (y[i] == 1) tp += x[i] > cut; else tn += !(x[i] > cut); }
  out[0] = cut; out[1] = sens + spec - 1.0; out[2] = sens; out[3] = spec;
  out[4] = static_cast<double>(tp) / cases; out[5] = static_cast<double>(tn) / (n - cases); out[6] = lambda; out[7] = 0.0;
  return 0;
} catch (...) { return -9; }

int sc_roc_pmin_adjust(double chi2, double eps, double* p) try {
  if (!p) return -1;
  if (!(chi2 >= 0.0) || !std::isfinite(chi2) || !(eps > 0.0 && eps < 0.5)) return -2;
  *p = roc_pmin_adjust(chi2, eps);
  return 0;
} catch (...) { return -9; }

namespace {
bool finite_all(const double* v, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) if (!std::isfinite(v[i])) return false;
  return true;
}
bool rates(const double* v, int n) {
  for (int i = 0; i < n; ++i) if (!(v[i] >= 0.0 && v[i] <= 1.0)) return false;
  return true;
}
}  // namespace

int sc_rocreg_induced(int n, const int* y, const double* x, int p, const double* Z, int errors, int nz, const double* Znew, int ng,
                      const double* fpr, double* beta, double* sigma, double* sens, double* auc, double* ab) try {
  if (p < 1 || nz < 1 || ng < 1 || errors < 0 || errors > 1 || !Z || !Znew || !fpr || !beta || !sigma || !sens || !auc || !ab)
    return -1;
  if (const int rc = binary_sample(n, y, x)) return rc;
  const std::size_t N = static_cast<std::size_t>(n), P = static_cast<std::size_t>(p);
  if (!finite_all(Z, N * P) || !finite_all(Znew, static_cast<std::size_t>(nz) * P) || !rates(fpr, ng)) return -2;
  return rocreg_induced(N, y, x, P, Z, errors, static_cast<std::size_t>(nz), Znew, static_cast<std::size_t>(ng), fpr, beta, sigma,
                        sens, auc, ab);
} catch (...) { return -9; }

int sc_roc_adjusted(int n, const int* y, const double* x, int p, const double* Z, const int* strata, int method, int ng,
                    const double* fpr, double* sens, double* auc, double* placement) try {
  if (ng < 1 || method < 0 || method > 2 || !fpr || !sens || !auc) return -1;
  if (method == 0 ? !strata : (p < 1 || !Z)) return -1;
  if (const int rc = binary_sample(n, y, x)) return rc;
  const std::size_t N = static_cast<std::size_t>(n);
  if (!rates(fpr, ng)) return -2;
  if (method == 0) { for (int i = 0; i < n; ++i) if (strata[i] < 0 || strata[i] >= n) return -2; }
  else if (!finite_all(Z, N * static_cast<std::size_t>(p))) return -2;
  return roc_adjusted(N, y, x, static_cast<std::size_t>(method == 0 ? 0 : p), Z, strata, method, static_cast<std::size_t>(ng), fpr,
                      sens, *auc, placement);
} catch (...) { return -9; }

int sc_rocreg_glm(int n, const int* y, const double* x, int p, const double* Z, int errors, int link, int nt, const double* t,
                  int nz, const double* Znew, int ng, const double* fpr, double* coef, double* sens, double* auc, int* iter) try {
  if (p < 1 || nt < 2 || nz < 1 || ng < 1 || errors < 0 || errors > 1 || link < 0 || link > 1 || !Z || !t || !Znew || !fpr ||
      !coef || !sens || !auc || !iter) return -1;
  if (const int rc = binary_sample(n, y, x)) return rc;
  const std::size_t N = static_cast<std::size_t>(n), P = static_cast<std::size_t>(p);
  if (!finite_all(Z, N * P) || !finite_all(Znew, static_cast<std::size_t>(nz) * P) || !rates(fpr, ng)) return -2;
  for (int l = 0; l < nt; ++l) if (!(t[l] > 0.0 && t[l] < 1.0)) return -2;
  return rocreg_glm(N, y, x, P, Z, errors, link, static_cast<std::size_t>(nt), t, static_cast<std::size_t>(nz), Znew,
                    static_cast<std::size_t>(ng), fpr, coef, sens, auc, *iter);
} catch (...) { return -9; }

int sc_rocreg_surv(int n, const double* time, const int* status, const double* x, int q, const double* X, int definition, int nt,
                   const double* times, int nz, const double* Xnew, int ng, const double* fpr, double* beta, double* alpha,
                   double* sens, double* auc) try {
  if (n < 2 || q < 0 || nt < 1 || nz < 1 || ng < 1 || definition < 0 || definition > 1 || !time || !status || !x || !times ||
      !fpr || !beta || !alpha || !sens || !auc || (q > 0 && (!X || !Xnew))) return -1;
  const std::size_t N = static_cast<std::size_t>(n), Q = static_cast<std::size_t>(q);
  int events = 0;
  for (int i = 0; i < n; ++i) { if (status[i] != 0 && status[i] != 1) return -1; events += status[i]; }
  if (!finite_all(time, N) || !finite_all(x, N) || !finite_all(X, N * Q) || !finite_all(Xnew, static_cast<std::size_t>(nz) * Q) ||
      !finite_all(times, static_cast<std::size_t>(nt)) || !rates(fpr, ng)) return -2;
  for (std::size_t i = 0; i < N; ++i) if (time[i] < 0.0) return -2;
  if (events == 0) return -3;
  // marker and covariates are taken from their means: the curves do not depend on the origin, and the baseline hazard at the means exists
  // where that at 0 is not representable. Only the intercept alpha[0] is moved back.
  std::vector<double> mean(Q + 1, 0.0), D(N * (Q + 1)), xc(N), Xc(N * Q), Xn(static_cast<std::size_t>(nz) * Q);
  for (std::size_t i = 0; i < N; ++i) { mean[0] += x[i] / static_cast<double>(N); for (std::size_t k = 0; k < Q; ++k) mean[1 + k] += X[i * Q + k] / static_cast<double>(N); }
  for (std::size_t i = 0; i < N; ++i) {
    D[i * (Q + 1)] = xc[i] = x[i] - mean[0];
    for (std::size_t k = 0; k < Q; ++k) D[i * (Q + 1) + 1 + k] = Xc[i * Q + k] = X[i * Q + k] - mean[1 + k];
  }
  for (std::size_t r = 0; r < static_cast<std::size_t>(nz); ++r) for (std::size_t k = 0; k < Q; ++k) Xn[r * Q + k] = Xnew[r * Q + k] - mean[1 + k];
  std::vector<double> var((Q + 1) * (Q + 1)), zref(Q + 1, 0.0), bt(N), bh(N);
  std::vector<int> bs(N);
  sc_fit_info info;
  const int pp = q + 1;
  std::fill(beta, beta + pp, 0.0);                             // the starting values of the fit
  if (sc_coxph_ext(n, pp, nullptr, time, status, nullptr, D.data(), nullptr, nullptr, 1, 50, 1e-10, beta, var.data(), &info) != 0)
    return -5;
  for (int k = 0; k < pp; ++k) if (!std::isfinite(beta[k])) return -5;
  int m = 0;
  if (sc_coxph_ext_baseline(n, pp, nullptr, time, status, nullptr, D.data(), nullptr, nullptr, 1, beta, zref.data(), bt.data(),
                            bh.data(), bs.data(), &m) != 0) return -5;
  std::vector<double> H(static_cast<std::size_t>(nt), 0.0);
  for (int j = 0; j < nt; ++j)
    for (int k = 0; k < m && bt[static_cast<std::size_t>(k)] <= times[j]; ++k) H[static_cast<std::size_t>(j)] = bh[static_cast<std::size_t>(k)];
  const int rc = rocreg_surv(N, xc.data(), Q, Xc.data(), beta, definition, static_cast<std::size_t>(nt), H.data(), static_cast<std::size_t>(nz),
                             Xn.data(), static_cast<std::size_t>(ng), fpr, alpha, sens, auc);
  if (rc != 0) return rc;
  alpha[0] += mean[0];
  for (std::size_t k = 0; k < Q; ++k) alpha[0] -= alpha[1 + k] * mean[1 + k];
  return 0;
} catch (...) { return -9; }
