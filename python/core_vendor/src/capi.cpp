#include "survcore/fp_contract.h"
#include <type_traits>
#include <cstdint>
#include "survcore/survcore.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <vector>
#include "survcore/cif_series.hpp"
#include "survcore/compare.hpp"
#include "survcore/cox.hpp"
#include "survcore/cox_tv.hpp"
#include "survcore/directcif.hpp"
#include "survcore/directcif_constrained.hpp"
#include "survcore/directcif_weighted.hpp"
#include "survcore/direct_centre.hpp"
#include "survcore/direct_rmtl.hpp"
#include "survcore/exp_nonpos.hpp"
#include "survcore/expand.hpp"
#include "survcore/metrics.hpp"
#include "survcore/finegray.hpp"
#include "survcore/finegray_entry.hpp"
#include "survcore/finegray_scan.hpp"
#include "survcore/fg_cens_cox.hpp"
#include "survcore/fg_cov_entry.hpp"
#include "survcore/fg_ij.hpp"
#include "survcore/fg_psh.hpp"
#include "survcore/cif_coherent.hpp"
#include "survcore/dstat.hpp"
#include "survcore/lpb.hpp"
#include "survcore/parallel.hpp"
#include "survcore/binjoint.hpp"
#include "survcore/standardise.hpp"
#include "survcore/binreg.hpp"
#include "survcore/nonparametric.hpp"
#include "survcore/tests.hpp"
#include "survcore/area_test.hpp"
#include "survcore/aj_band.hpp"
#include "survcore/rmtl.hpp"
#include "survcore/aiptw.hpp"
#include "survcore/linalg.hpp"
#include "survcore/scaling.hpp"
#include "survcore/sandwich.hpp"
#include "survcore/score_test.hpp"
#include "survcore/cum_resid.hpp"

using namespace survcore;

namespace {
bool finite_all(const double* x, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) if (!std::isfinite(x[i])) return false;
  return true;
}
// finite and not negative (times, weights)
bool nonneg_all(const double* x, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) if (!std::isfinite(x[i]) || x[i] < 0.0) return false;
  return true;
}
// Offset of cause k (0-based) for n rows: shared[i] + per_cause[k * n + i] (either may be null; ADR-011, 2026-11-30:
// the sum is computed here, in the core). Returns false when both are null (offset 0).
bool cause_offset(int n, int k, const double* shared, const double* per_cause, std::vector<double>& out) {
  if (!shared && !per_cause) return false;
  out.assign(static_cast<std::size_t>(n), 0.0);
  for (int i = 0; i < n; ++i)
    out[i] = (shared ? shared[i] : 0.0) + (per_cause ? per_cause[static_cast<std::size_t>(k) * n + i] : 0.0);
  return true;
}
int check_common(int n, int p, const double* time, const double* X) {
  if (n <= 0 || p < 0 || !time || (p > 0 && !X)) return -1;
  if (!finite_all(time, n) || !finite_all(X, static_cast<std::size_t>(n) * p)) return -2;
  for (int i = 0; i < n; ++i) if (time[i] < 0) return -2;
  return 0;
}
void export_fit(const FitResult& r, std::size_t p, int n_events, double* beta, double* var, sc_fit_info* info) {
  for (std::size_t j = 0; j < p; ++j) beta[j] = r.beta[j];
  if (var)
    for (std::size_t j = 0; j < p * p; ++j)
      var[j] = r.var.n == p ? r.var.a[j] : std::numeric_limits<double>::quiet_NaN();
  if (info) {
    info->loglik_init = r.ll_init; info->loglik = r.ll; info->grad_maxabs = r.grad_maxabs;
    info->iterations = r.iterations; info->converged = r.converged; info->flags = r.flags;
    info->n_events = n_events;
  }
}
void export_eval(const Eval& ev, std::size_t p, double* ll, double* g, double* H) {
  if (ll) *ll = ev.ll;
  if (g) for (std::size_t j = 0; j < p; ++j) g[j] = ev.g[j];
  if (H) for (std::size_t j = 0; j < p * p; ++j) H[j] = ev.H.a[j];
}
}  // namespace

extern "C" {

int sc_kaplan_meier(int n, const double* time, const int* status, const double* weights,
                    double* out_time, double* out_nrisk, double* out_nevent,
                    double* out_surv, double* out_se, int* m) try {
  if (n <= 0 || !time || !status || !out_time || !out_surv || !m) return -1;
  if (!nonneg_all(time, n) || (weights && !nonneg_all(weights, n))) return -2;
  *m = static_cast<int>(kaplan_meier_into(static_cast<std::size_t>(n), time, status, weights, out_time, out_nrisk, out_nevent, out_surv, out_se));
  return 0;
} catch (...) { return -9; }

int sc_nelson_aalen(int n, const double* time, const int* status, const double* weights,
                    double* out_time, double* out_cumhaz, double* out_se, int* m) try {
  if (n <= 0 || !time || !status || !out_time || !out_cumhaz || !m) return -1;
  if (!nonneg_all(time, n) || (weights && !nonneg_all(weights, n))) return -2;
  std::vector<double> w;
  if (weights) w.assign(weights, weights + n);
  KMResult r = kaplan_meier(std::vector<double>(time, time + n), std::vector<int>(status, status + n), w);
  *m = static_cast<int>(r.time.size());
  for (std::size_t i = 0; i < r.time.size(); ++i) { out_time[i] = r.time[i]; out_cumhaz[i] = r.cumhaz[i]; if (out_se) out_se[i] = r.cumhaz_se[i]; }
  return 0;
} catch (...) { return -9; }

int sc_rmst(int n, const double* time, const int* status, double tau, double* mean, double* se) try {
  if (n <= 0 || !time || !status || !mean || !se) return -1;
  if (!nonneg_all(time, n) || !(tau > 0.0) || !std::isfinite(tau)) return -2;
  KMResult r = kaplan_meier(std::vector<double>(time, time + n), std::vector<int>(status, status + n), {});
  rmst(r, tau, *mean, *se);
  return 0;
} catch (...) { return -9; }

int sc_aalen_johansen_ext(int n, const double* entry, const double* time, const int* cause, int K, int variance_type,
                          double* out_time, double* out_surv, double* out_cif, double* out_se, int* m) try {
  if (n <= 0 || K <= 0 || !time || !cause || !out_time || !out_cif || !m) return -1;
  if (variance_type < 0 || variance_type > 2) return -1;
  if (!nonneg_all(time, n)) return -2;
  if (entry) {
    if (!nonneg_all(entry, n)) return -2;
    for (int i = 0; i < n; ++i) if (!(entry[i] < time[i])) return -6;
  }
  *m = static_cast<int>(aalen_johansen_into(static_cast<std::size_t>(n), time, cause, K, entry, variance_type, nullptr, out_time, out_surv, out_cif, out_se));
  return 0;
} catch (...) { return -9; }

int sc_rmtl(int n, const double* entry, const double* time, const int* cause, int K, int cause_k, int variance_type, int nt,
            const double* tau, double* mean, double* se, double* cov) try {
  if (n <= 0 || K <= 0 || nt <= 0 || !time || !cause || !tau || !mean || !se) return -1;
  if (cause_k < 1 || cause_k > K || variance_type < 0 || variance_type > 2) return -1;
  if (!nonneg_all(time, n)) return -2;
  for (int i = 0; i < nt; ++i) if (!(tau[i] > 0.0) || !std::isfinite(tau[i])) return -2;
  for (int i = 0; i < n; ++i) if (cause[i] < 0 || cause[i] > K) return -2;
  if (entry) {
    if (!nonneg_all(entry, n)) return -2;
    for (int i = 0; i < n; ++i) if (!(entry[i] < time[i])) return -6;
  }
  std::vector<double> t(time, time + n), e;
  std::vector<int> c(cause, cause + n);
  if (entry) e.assign(entry, entry + n);
  const std::vector<double>* ep = entry ? &e : nullptr;
  RmtlTable tb = rmtl_table(t, c, K, ep);
  const std::size_t q = static_cast<std::size_t>(nt);
  std::vector<double> cv(q * q);
  rmtl_all(tb, t, c, ep, K, cause_k - 1, tau, q, variance_type, mean, cv.data());
  for (std::size_t i = 0; i < q; ++i) { const double v = cv[i * q + i]; se[i] = std::sqrt(v > 0.0 ? v : 0.0); }
  if (cov) std::copy(cv.begin(), cv.end(), cov);
  return 0;
} catch (...) { return -9; }

int sc_aiptw_cif(int n, int K, int nt, int ng, const double* grid, const double* tau, const double* time, const int* status,
                 int cause, const int* arm, const double* e, const double* Fobs, const double* Sobs, const double* Gobs,
                 const double* Fa, const double* dLam, int augment, int s_left, const double* cw, int p, const double* X,
                 const double* P, int target, int focal, const double* w, const int* cluster, double* psi, double* se, double* diff,
                 double* diff_se, double* ratio, double* lratio_se) try {
  if (n < 2 || K < 2 || nt < 1 || ng < 1 || cause < 1 || !grid || !tau || !time || !status || !arm || !e || !Fobs || !Sobs ||
      !Gobs || !Fa || !psi || !se || !diff || !diff_se || !ratio || !lratio_se) return -1;
  if ((augment != 0 && augment != 1) || (s_left != 0 && s_left != 1)) return -1;
  if (target < 0 || target > 3 || (cluster && *std::min_element(cluster, cluster + n) < 0)) return -2;
  if (target > 0) {
    if (!P || !w || (X && p < 1)) return -1;
    if (target == 1 && (focal < 0 || focal >= K)) return -2;
    for (int i = 0; i < n; ++i) if (!(w[i] >= 0.0) || !std::isfinite(w[i])) return -2;
    for (std::size_t i = 0; i < static_cast<std::size_t>(n) * K; ++i) if (!(P[i] >= 0.0 && P[i] <= 1.0)) return -2;
  }
  return aiptw_cif(n, K, nt, ng, grid, tau, time, status, cause, arm, e, Fobs, Sobs, Gobs, Fa, dLam, augment, s_left, cw, p, X, P,
                   static_cast<Target>(target), focal, w, cluster, psi, se, diff, diff_se,
                   ratio, lratio_se);
} catch (...) { return -9; }

int sc_mvn_maxabs(int p, const double* corr, int B, unsigned long long seed, double level, double observed, double* crit, double* p_value) try {
  if (p <= 0 || B < 100 || !corr || !crit || !p_value || !(level > 0.0 && level < 1.0)) return -1;
  for (int i = 0; i < p * p; ++i) if (!std::isfinite(corr[i])) return -2;
  for (int i = 0; i < p; ++i) if (std::fabs(corr[i * p + i] - 1.0) > 1e-8) return -2;
  if (!(std::isnan(observed) || observed >= 0.0)) return -2;
  if (!mvn_maxabs(std::vector<double>(corr, corr + static_cast<std::size_t>(p) * p), static_cast<std::size_t>(p), B,
                  static_cast<std::uint64_t>(seed), level, observed, *crit, *p_value)) return -4;
  return 0;
} catch (...) { return -9; }

int sc_wald_quadratic(int p, const double* est, const double* cov, double* stat, double* p_value) try {
  if (p <= 0 || !est || !cov || !stat || !p_value) return -1;
  for (int i = 0; i < p; ++i) if (!std::isfinite(est[i])) return -2;
  for (int i = 0; i < p * p; ++i) if (!std::isfinite(cov[i])) return -2;
  Mat A(static_cast<std::size_t>(p));
  for (int i = 0; i < p; ++i) for (int j = 0; j < p; ++j) A(i, j) = cov[i * p + j];
  if (!cholesky(A)) return -4;
  std::vector<double> b(est, est + p);
  chol_solve(A, b);
  double q = 0.0;
  for (int i = 0; i < p; ++i) q += est[i] * b[i];
  *stat = q;
  *p_value = sc_chisq_upper(q, static_cast<double>(p));
  return 0;
} catch (...) { return -9; }

int sc_aalen_johansen(int n, const double* time, const int* cause, int K,
                      double* out_time, double* out_surv, double* out_cif, double* out_se, int* m) try {
  return sc_aalen_johansen_ext(n, nullptr, time, cause, K, 0, out_time, out_surv, out_cif, out_se, m);
} catch (...) { return -9; }

namespace {
int check_ext(int n, const double* entry, const double* time, const int* strata, const double* weights,
              const double* offset = nullptr) {
  if (offset && !finite_all(offset, n)) return -2;
  if (entry) {
    if (!finite_all(entry, n)) return -2;
    for (int i = 0; i < n; ++i) if (!(entry[i] < time[i])) return -6;
  }
  if (strata) for (int i = 0; i < n; ++i) if (strata[i] < 0) return -1;
  if (weights) { if (!finite_all(weights, n)) return -2; for (int i = 0; i < n; ++i) if (weights[i] < 0) return -2; }
  return 0;
}
}  // namespace

int sc_coxph_ext(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                 const double* X, const double* weights, const double* offset, int ties, int max_iter, double tol,
                 double* beta, double* var, sc_fit_info* info) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!status || !beta) return -1;
  if (int rc = check_ext(n, entry, time, strata, weights, offset)) return rc;
  const ColumnScale cs = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(p), X);   // scaling.hpp
  const double* Xs = cs.data(X);
  CoxModel m(n, p, time, status, Xs, weights, ties == 1 ? EFRON : BRESLOW, entry, strata, offset);
  if (m.n_events() == 0) return -3;
  std::vector<double> b0(beta, beta + p);
  coef_to_scaled(cs, 0, b0.data());
  FitResult r = newton_fit(m, b0, max_iter, tol);
  flag_monotone(r, n, p, Xs);
  export_fit(r, p, static_cast<int>(m.n_events()), beta, var, info);
  coef_from_scaled(cs, 0, beta);
  var_from_scaled(cs, 0, static_cast<std::size_t>(p), var);
  return 0;
} catch (...) { return -9; }

namespace {
// the arguments that the three functions of time-varying effects have in common
int check_tv(int n, int p, const double* entry, const double* time, const int* status, const int* strata, const double* X, const double* weights,
             const double* offset, int m, const double* et, int nb, const double* B, int terms, const int* src, const int* bcol) {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (p == 0 || !status || m <= 0 || !et || nb < 0 || (nb > 0 && !B) || terms < 0 || (terms > 0 && (!src || !bcol))) return -1;
  if (int rc = check_ext(n, entry, time, strata, weights, offset)) return rc;
  if (!finite_all(et, m) || (nb > 0 && !finite_all(B, static_cast<std::size_t>(m) * nb))) return -2;
  for (int j = 1; j < m; ++j) if (!(et[j] > et[j - 1])) return -2;
  for (int k = 0; k < terms; ++k) if (src[k] < 0 || src[k] >= p || bcol[k] < 0 || bcol[k] >= nb) return -1;
  return 0;
}
}  // namespace

int sc_coxph_tv_batch(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                      const double* X, const double* weights, const double* offset, int ties, int max_iter, double tol,
                      int m, const double* et, int nb, const double* B, int nfit, const int* start, const int* src, const int* bcol,
                      int threads, double* loglik, int* converged, double* beta, double* var) try {
  if (nfit <= 0 || !start || threads < 1 || !loglik || !converged || start[0] != 0) return -1;
  for (int f = 0; f < nfit; ++f) if (start[f + 1] < start[f]) return -1;
  if (int rc = check_tv(n, p, entry, time, status, strata, X, weights, offset, m, et, nb, B, start[nfit], src, bcol)) return rc;
  std::vector<std::size_t> at(static_cast<std::size_t>(nfit) + 1, 0), at2(at);           // where the coefficients and variances of a fit start
  for (int f = 0; f < nfit; ++f) {
    const std::size_t P = static_cast<std::size_t>(p + start[f + 1] - start[f]);
    at[f + 1] = at[f] + P; at2[f + 1] = at2[f] + P * P;
  }
  std::vector<int> rc(static_cast<std::size_t>(nfit), 0);
  survcore::parallel_for(nfit, threads, [&](int f) {
    try {
      const std::size_t q = static_cast<std::size_t>(start[f + 1] - start[f]), P = static_cast<std::size_t>(p) + q;
      const double nan = std::numeric_limits<double>::quiet_NaN();
      loglik[f] = nan; converged[f] = 0;
      if (beta) std::fill(beta + at[f], beta + at[f + 1], nan);
      if (var) std::fill(var + at2[f], var + at2[f + 1], nan);
      survcore::CoxTimeVarying mod(static_cast<std::size_t>(n), static_cast<std::size_t>(p), entry, time, status, strata, X, weights, offset,
                                   ties == 1 ? EFRON : BRESLOW, static_cast<std::size_t>(m), et, static_cast<std::size_t>(nb), B, q, src + start[f],
                                   bcol + start[f]);
      if (!mod.ok()) { rc[f] = -2; return; }
      if (mod.n_events() == 0) { rc[f] = -3; return; }
      mod.condition();
      FitResult r = newton_fit(mod, std::vector<double>(P, 0.0), max_iter, tol);
      mod.back(r.beta.data());
      bool ok = r.converged && std::isfinite(r.ll) && r.var.n == P;
      for (double v : r.beta) ok = ok && std::isfinite(v);
      if (!ok) return;
      loglik[f] = r.ll; converged[f] = 1;
      if (beta) std::copy(r.beta.begin(), r.beta.end(), beta + at[f]);
      if (var) {
        mod.back_variance(r.var);
        for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b) var[at2[f] + a * P + b] = r.var(a, b);
      }
    } catch (...) {
      rc[f] = -9;
    }
  });
  for (int v : rc) if (v) return v;
  return 0;
} catch (...) { return -9; }

int sc_coxph_tv_score(int n, int p, const double* entry, const double* time, const int* status, const int* strata, const double* X,
                      const double* weights, const double* offset, int ties, int m, const double* et, int nb, const double* B, int q,
                      const int* src, const int* bcol, const double* beta, double* U) try {
  if (q < 0 || !beta || !U) return -1;
  if (int rc = check_tv(n, p, entry, time, status, strata, X, weights, offset, m, et, nb, B, q, src, bcol)) return rc;
  const survcore::CoxTimeVarying mod(static_cast<std::size_t>(n), static_cast<std::size_t>(p), entry, time, status, strata, X, weights, offset,
                                     ties == 1 ? EFRON : BRESLOW, static_cast<std::size_t>(m), et, static_cast<std::size_t>(nb), B,
                                     static_cast<std::size_t>(q), src, bcol);
  if (!mod.ok()) return -2;
  std::vector<double> u;
  mod.score_residuals(std::vector<double>(beta, beta + p + q), u);
  std::copy(u.begin(), u.end(), U);
  return 0;
} catch (...) { return -9; }

int sc_coxph_tv_baseline(int n, int p, const double* entry, const double* time, const int* status, const int* strata, const double* X,
                         const double* weights, const double* offset, int ties, int m, const double* et, int nb, const double* B, int q,
                         const int* src, const int* bcol, const double* beta, double* out_time, double* out_cumhaz, int* out_strata, int* nout) try {
  if (q < 0 || !beta || !out_time || !out_cumhaz || !out_strata || !nout) return -1;
  if (int rc = check_tv(n, p, entry, time, status, strata, X, weights, offset, m, et, nb, B, q, src, bcol)) return rc;
  const survcore::CoxTimeVarying mod(static_cast<std::size_t>(n), static_cast<std::size_t>(p), entry, time, status, strata, X, weights, offset,
                                     ties == 1 ? EFRON : BRESLOW, static_cast<std::size_t>(m), et, static_cast<std::size_t>(nb), B,
                                     static_cast<std::size_t>(q), src, bcol);
  if (!mod.ok()) return -2;
  std::vector<double> t, H;
  std::vector<int> s;
  mod.baseline(std::vector<double>(beta, beta + p + q), t, H, s);
  *nout = static_cast<int>(t.size());
  std::copy(t.begin(), t.end(), out_time);
  std::copy(H.begin(), H.end(), out_cumhaz);
  std::copy(s.begin(), s.end(), out_strata);
  return 0;
} catch (...) { return -9; }

int sc_coxph(int n, int p, const double* time, const int* status, const double* X,
             const double* weights, int ties, int max_iter, double tol,
             double* beta, double* var, sc_fit_info* info) try {
  return sc_coxph_ext(n, p, nullptr, time, status, nullptr, X, weights, nullptr, ties, max_iter, tol, beta, var, info);
} catch (...) { return -9; }

int sc_dstat(int n, const double* time, const int* status, const double* pi, int ties, double level, double* out) try {
  if (n < 3 || !time || !status || !pi || !out || (ties != 0 && ties != 1) || !(level > 0.0) || !(level < 1.0)) return -1;
  int ev = 0;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(time[i]) || !std::isfinite(pi[i])) return -2;
    if (status[i] != 0 && status[i] != 1) return -2;
    ev += status[i];
  }
  if (ev < 2) return -4;
  const std::vector<double> z = normal_scores(pi, n);
  double beta = 0.0, var = 0.0;
  sc_fit_info info;
  if (int rc = sc_coxph(n, 1, time, status, z.data(), nullptr, ties, 50, 1e-10, &beta, &var, &info)) return rc;
  if (!info.converged || !(var > 0.0)) return -3;
  const double kappa = std::sqrt(8.0 / 3.14159265358979323846), s2 = 3.14159265358979323846 * 3.14159265358979323846 / 6.0;
  const double D = kappa * beta, se = kappa * std::sqrt(var), q = qnorm_p(0.5 + level / 2.0);
  const double lo = D - q * se, hi = D + q * se;
  auto r2 = [&](double d) { const double v = d * d / (kappa * kappa); return v / (v + s2); };      // on the scale of the index (dstat.hpp)
  out[0] = D; out[1] = se; out[2] = lo; out[3] = hi; out[4] = r2(D);
  const bool crosses = lo <= 0.0 && hi >= 0.0;
  out[5] = crosses ? 0.0 : std::min(r2(lo), r2(hi));
  out[6] = std::max(r2(lo), r2(hi));
  out[7] = beta; out[8] = info.loglik;
  return 0;
} catch (...) { return -9; }

int sc_roc_at(int m, const double* thr, const double* sens, const double* spec, const double* ppv, const double* npv, int nq, const double* q, double* out) try {
  if (m < 1 || nq < 1 || !thr || !sens || !spec || !ppv || !npv || !q || !out) return -1;
  for (int k = 0; k < nq; ++k) {
    if (std::isnan(q[k])) return -2;
    roc_values_at(m, thr, sens, spec, ppv, npv, q[k], out + static_cast<std::size_t>(k) * 4);
  }
  return 0;
} catch (...) { return -9; }

int sc_lpb_calibrate(int n, int g, const double* grid, const double* time, const int* status, const double* F1, const double* H1, const double* S,
                     const double* G, int nb, const double* beta, double alpha, int nthreads, double* out_w, double* out_u, double* out_c, int* best) try {
  if (n < 1 || g < 2 || nb < 1 || !grid || !time || !status || !F1 || !S || !G || !beta || !out_w || !out_u || !out_c || !best) return -1;
  if (!H1) H1 = F1;
  if (!(alpha > 0.0) || !(alpha < 1.0) || grid[0] != 0.0) return -2;
  for (int k = 1; k < g; ++k) if (!(grid[k] > grid[k - 1])) return -2;
  for (int b = 0; b < nb; ++b) if (!(beta[b] >= 0.0) || !(beta[b] <= 1.0) || (b > 0 && !(beta[b] > beta[b - 1]))) return -2;
  for (int i = 0; i < n; ++i) if (!std::isfinite(time[i]) || time[i] < 0.0 || status[i] < 0 || status[i] > 2) return -2;
  for (std::size_t a = 0; a < static_cast<std::size_t>(n) * g; ++a) {
    if (!std::isfinite(F1[a]) || !std::isfinite(H1[a]) || !std::isfinite(S[a]) || !std::isfinite(G[a])) return -2;
    if (!(S[a] > 0.0) || !(S[a] <= 1.0) || !(G[a] > 0.0) || !(G[a] <= 1.0) || F1[a] < 0.0 || F1[a] > 1.0 || H1[a] < 0.0 || H1[a] > 1.0) return -3;
  }
  lpb::calibrate(n, g, grid, time, status, F1, H1, S, G, nb, beta, alpha, nthreads, out_w, out_u, out_c);
  best[0] = lpb::largest_index(nb, out_w, 0.0);
  best[1] = lpb::largest_index(nb, out_u, 0.0);
  best[2] = lpb::largest_index(nb, out_c, 1.0 - alpha);
  return 0;
} catch (...) { return -9; }

int sc_lpb_bounds(int n, int g, const double* grid, const double* F1, int nb, const double* beta, double* out) try {
  if (n < 1 || g < 2 || nb < 1 || !grid || !F1 || !beta || !out) return -1;
  for (std::size_t a = 0; a < static_cast<std::size_t>(n) * g; ++a) if (!std::isfinite(F1[a])) return -2;
  for (int b = 0; b < nb; ++b) if (std::isnan(beta[b])) return -2;
  for (int i = 0; i < n; ++i)
    for (int b = 0; b < nb; ++b)
      out[static_cast<std::size_t>(i) * nb + b] = grid[lpb::bound_index(g, F1 + static_cast<std::size_t>(i) * g, beta[b])];
  return 0;
} catch (...) { return -9; }

int sc_coxph_ext_baseline(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                          const double* X, const double* weights, const double* offset, int ties, const double* beta,
                          const double* zref, double* out_time, double* out_cumhaz, int* out_strata, int* m) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!status || !beta || !out_time || !out_cumhaz || !m) return -1;
  if (int rc = check_ext(n, entry, time, strata, weights, offset)) return rc;
  CoxModel mod(n, p, time, status, X, weights, ties == 1 ? EFRON : BRESLOW, entry, strata, offset);
  std::vector<double> t, H;
  std::vector<int> s;
  mod.baseline(std::vector<double>(beta, beta + p), zref, t, H, &s);
  *m = static_cast<int>(t.size());
  for (std::size_t i = 0; i < t.size(); ++i) {
    out_time[i] = t[i]; out_cumhaz[i] = H[i];
    if (out_strata) out_strata[i] = s[i];
  }
  return 0;
} catch (...) { return -9; }

int sc_coxph_resid(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                   const double* X, const double* weights, const double* offset, int ties, const double* beta,
                   double* mart, double* xbar) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!status || !beta || !mart || !xbar) return -1;
  if (int rc = check_ext(n, entry, time, strata, weights, offset)) return rc;
  CoxModel mod(n, p, time, status, X, weights, ties == 1 ? EFRON : BRESLOW, entry, strata, offset);
  std::vector<double> u, m, xb;
  mod.score_residuals(std::vector<double>(beta, beta + p), u, &m, &xb);
  for (int i = 0; i < n; ++i) mart[i] = m[i];
  for (std::size_t i = 0; i < xb.size(); ++i) xbar[i] = xb[i];
  return 0;
} catch (...) { return -9; }

int sc_coxph_score(int n, int p, const double* entry, const double* time, const int* status, const int* strata,
                   const double* X, const double* weights, const double* offset, int ties, const double* beta,
                   double* U) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!status || !beta || !U) return -1;
  if (int rc = check_ext(n, entry, time, strata, weights, offset)) return rc;
  CoxModel mod(n, p, time, status, X, weights, ties == 1 ? EFRON : BRESLOW, entry, strata, offset);
  std::vector<double> u;
  mod.score_residuals(std::vector<double>(beta, beta + p), u);
  for (std::size_t i = 0; i < u.size(); ++i) U[i] = u[i];
  return 0;
} catch (...) { return -9; }

int sc_coxph_eval(int n, int p, const double* time, const int* status, const double* X,
                  const double* weights, int ties, const double* beta,
                  double* loglik, double* grad, double* info_matrix) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!status || !beta) return -1;
  CoxModel m(n, p, time, status, X, weights, ties == 1 ? EFRON : BRESLOW);
  Eval ev;
  m.eval(std::vector<double>(beta, beta + p), ev, true);
  export_eval(ev, p, loglik, grad, info_matrix);
  return 0;
} catch (...) { return -9; }

int sc_finegray(int n, int p, const double* time, const int* cause, const double* X,
                int interest, int max_iter, double tol,
                double* beta, double* var_model, double* var_robust, sc_fit_info* info) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!cause || !beta || p == 0 || interest == 0) return -1;
  const ColumnScale cs = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(p), X);   // scaling.hpp
  const double* Xs = cs.data(X);
  FineGrayModel m(n, p, time, cause, Xs, interest);
  if (m.n_events() == 0) return -3;
  std::vector<double> b0(beta, beta + p);
  coef_to_scaled(cs, 0, b0.data());
  FitResult r = newton_fit(m, b0, max_iter, tol);
  flag_monotone(r, n, p, Xs);
  export_fit(r, p, static_cast<int>(m.n_events()), beta, var_model, info);
  coef_from_scaled(cs, 0, beta);
  var_from_scaled(cs, 0, static_cast<std::size_t>(p), var_model);
  if (var_robust) {
    const std::size_t P = p;
    if (r.var.n == P) {
      Mat meat;
      m.robust_meat(r.beta, meat);
      for (std::size_t a = 0; a < P; ++a)
        for (std::size_t b = 0; b < P; ++b) {
          double s = 0.0;
          for (std::size_t u = 0; u < P; ++u)
            for (std::size_t v = 0; v < P; ++v) s += r.var(a, u) * meat(u, v) * r.var(v, b);
          var_robust[a * P + b] = s;
        }
    } else {
      for (std::size_t j = 0; j < P * P; ++j) var_robust[j] = std::numeric_limits<double>::quiet_NaN();
    }
    var_from_scaled(cs, 0, P, var_robust);
  }
  return 0;
} catch (...) { return -9; }

int sc_finegray_eval(int n, int p, const double* time, const int* cause, const double* X,
                     int interest, const double* beta,
                     double* loglik, double* grad, double* info_matrix) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!cause || !beta || interest == 0) return -1;
  FineGrayModel m(n, p, time, cause, X, interest);
  Eval ev;
  m.eval(std::vector<double>(beta, beta + p), ev, true);
  export_eval(ev, p, loglik, grad, info_matrix);
  return 0;
} catch (...) { return -9; }

int sc_coxph_baseline(int n, int p, const double* time, const int* status, const double* X,
                      const double* weights, int ties, const double* beta, const double* zref,
                      double* out_time, double* out_cumhaz, int* m) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!status || !beta || !out_time || !out_cumhaz || !m) return -1;
  CoxModel mod(n, p, time, status, X, weights, ties == 1 ? EFRON : BRESLOW);
  std::vector<double> t, H;
  mod.baseline(std::vector<double>(beta, beta + p), zref, t, H);
  *m = static_cast<int>(t.size());
  for (std::size_t i = 0; i < t.size(); ++i) { out_time[i] = t[i]; out_cumhaz[i] = H[i]; }
  return 0;
} catch (...) { return -9; }

int sc_finegray_baseline(int n, int p, const double* time, const int* cause, const double* X,
                         int interest, const double* beta, const double* zref,
                         double* out_time, double* out_cumhaz, int* m) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!cause || !beta || !out_time || !out_cumhaz || !m || interest == 0) return -1;
  FineGrayModel mod(n, p, time, cause, X, interest);
  std::vector<double> H;
  mod.baseline(std::vector<double>(beta, beta + p), zref, H);
  *m = static_cast<int>(H.size());
  for (std::size_t i = 0; i < H.size(); ++i) { out_time[i] = mod.event_times()[i]; out_cumhaz[i] = H[i]; }
  return 0;
} catch (...) { return -9; }

int sc_predict_from_cumhaz(int m, const double* cumhaz, int n_new, const double* lp, int mode, double* out) try {
  if (m < 0 || n_new < 0 || !cumhaz || !lp || !out) return -1;
  for (int i = 0; i < n_new; ++i) {
    const double r = std::exp(lp[i]);
    for (int j = 0; j < m; ++j) {
      const double a = -cumhaz[j] * r;
      out[static_cast<std::size_t>(i) * m + j] = mode == 1 ? -std::expm1(a) : std::exp(a);
    }
  }
  return 0;
} catch (...) { return -9; }

int sc_csc_cif(int n, int p, const double* time, const int* cause, const double* X, const double* offset,
               const double* offset_cause, int K, const double* betas, int ties, int n_new, const double* Xnew,
               const double* offset_new, const double* offset_cause_new, int product_limit, int nt, const double* times,
               double* out_time, double* out_cif, int* m, int* capped) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!cause || !betas || K <= 0 || n_new < 0 || (n_new > 0 && p > 0 && !Xnew) || !out_time || !out_cif || !m || nt < 0 ||
      (nt > 0 && !times)) return -1;
  if (nt > 0 && !finite_all(times, nt)) return -2;
  if ((offset && !finite_all(offset, n)) || (offset_cause && !finite_all(offset_cause, static_cast<std::size_t>(K) * n)) ||
      (offset_new && !finite_all(offset_new, n_new)) ||
      (offset_cause_new && !finite_all(offset_cause_new, static_cast<std::size_t>(K) * n_new)))
    return -2;
  const std::size_t P = p;
  std::vector<double> zref(P, 0.0);                 // centre at the column means for stability
  for (int i = 0; i < n; ++i) for (std::size_t j = 0; j < P; ++j) zref[j] += X[static_cast<std::size_t>(i) * P + j] / n;
  std::vector<std::vector<double>> tk(K), Hk(K);
  std::vector<int> st(n);
  std::vector<double> offk;
  for (int k = 0; k < K; ++k) {
    for (int i = 0; i < n; ++i) st[i] = cause[i] == k + 1;
    const bool has_off = cause_offset(n, k, offset, offset_cause, offk);
    CoxModel mod(n, p, time, st.data(), X, nullptr, ties == 1 ? EFRON : BRESLOW, nullptr, nullptr, has_off ? offk.data() : nullptr);
    mod.baseline(std::vector<double>(betas + k * P, betas + (k + 1) * P), zref.data(), tk[k], Hk[k]);
  }
  std::vector<double> grid;
  for (int k = 0; k < K; ++k) grid.insert(grid.end(), tk[k].begin(), tk[k].end());
  std::sort(grid.begin(), grid.end());
  grid.erase(std::unique(grid.begin(), grid.end()), grid.end());
  const std::size_t M = grid.size();
  *m = static_cast<int>(M);
  std::vector<double> dH(M * K, 0.0);               // hazard increments on the common grid
  for (int k = 0; k < K; ++k) {
    std::size_t q = 0; double prev = 0.0;
    for (std::size_t j = 0; j < M && q < tk[k].size(); ++j)
      if (tk[k][q] == grid[j]) { dH[j * K + k] = Hk[k][q] - prev; prev = Hk[k][q]; ++q; }
  }
  for (std::size_t j = 0; j < M; ++j) out_time[j] = grid[j];
  std::vector<std::size_t> at(nt);                  // number of event times <= each requested time
  std::size_t last = nt > 0 ? 0 : M;                // the recursion stops after the last one needed
  for (int t = 0; t < nt; ++t) {
    at[t] = static_cast<std::size_t>(std::upper_bound(grid.begin(), grid.end(), times[t]) - grid.begin());
    last = std::max(last, at[t]);
  }
  std::vector<int> order(nt);                       // requested times by their position on the grid
  for (int t = 0; t < nt; ++t) order[t] = t;
  std::sort(order.begin(), order.end(), [&](int a, int b) { return at[a] < at[b]; });
  const double largest = dH.empty() ? 0.0 : *std::max_element(dH.begin(), dH.end());
  // the linear predictors; rows with the same ones are computed once (categorical covariates, bootstrap samples)
  const std::size_t Q = static_cast<std::size_t>(K), NN = static_cast<std::size_t>(n_new);
  std::vector<double> lps(NN * Q);
  bool finite = true;
  for (std::size_t i = 0; i < NN; ++i)
    for (std::size_t k = 0; k < Q; ++k) {
      double lp = (offset_new ? offset_new[i] : 0.0) + (offset_cause_new ? offset_cause_new[k * NN + i] : 0.0);
      for (std::size_t q = 0; q < P; ++q) lp += (Xnew[i * P + q] - zref[q]) * betas[k * P + q];
      lps[i * Q + k] = lp;
      finite = finite && std::isfinite(lp);
    }
  std::vector<int> row(NN), same(NN);                // row: the rows computed; same[i]: the one of them equal to row i
  for (std::size_t i = 0; i < NN; ++i) row[i] = same[i] = static_cast<int>(i);
  if (finite && NN > 1) {
    auto lp_of = [&](int i) { return lps.begin() + static_cast<std::ptrdiff_t>(static_cast<std::size_t>(i) * Q); };
    std::vector<int> by(row);
    std::sort(by.begin(), by.end(), [&](int a, int b) {
      for (std::size_t k = 0; k < Q; ++k) if (lp_of(a)[k] != lp_of(b)[k]) return lp_of(a)[k] < lp_of(b)[k];
      return a < b;
    });
    for (std::size_t q = 0; q < NN; ++q) same[by[q]] = q > 0 && std::equal(lp_of(by[q]), lp_of(by[q]) + static_cast<std::ptrdiff_t>(Q), lp_of(by[q - 1])) ? same[by[q - 1]] : by[q];
    row.clear();
    for (std::size_t i = 0; i < NN; ++i) if (same[i] == static_cast<int>(i)) row.push_back(same[i]);
  }
  // blocks of rows with similar hazards; ranges of event times by the power series of cif_series.hpp where it is exact to rounding, the
  // others event time by event time
  constexpr int R = 64;
  std::unique_ptr<survcore::CifSeries> series;
  if (nt > 0 && finite && row.size() >= 2 * static_cast<std::size_t>(R) && last >= 256 && survcore::CifSeries::n_terms(Q, 220) <= 220) {
    std::vector<double> end(Q, 0.0), load(NN, 0.0), low(Q, std::numeric_limits<double>::infinity());
    for (std::size_t k = 0; k < Q; ++k) for (std::size_t j = 0; j < last; ++j) end[k] += dH[j * Q + k];
    double lp_min = 0.0, lp_max = 0.0;
    for (int i : row)
      for (std::size_t k = 0; k < Q; ++k) {
        const double lp = lps[static_cast<std::size_t>(i) * Q + k], e = std::exp(lp);
        lp_min = std::fmin(lp_min, lp);
        lp_max = std::fmax(lp_max, lp);
        low[k] = std::fmin(low[k], e);
        load[i] += end[k] * e;
      }
    if (lp_min > -40.0 && lp_max < 40.0 && largest < 1e20) {        // powers of the hazard ratios stay far from overflow
      std::sort(row.begin(), row.end(), [&](int a, int b) { return load[a] != load[b] ? load[a] < load[b] : a < b; });
      std::vector<std::size_t> stops;
      for (int t : order) stops.push_back(at[t]);
      series.reset(new survcore::CifSeries(Q, last, dH.data(), product_limit != 0, low, stops));
    }
  }
  const int n_row = static_cast<int>(row.size()), blocks = (n_row + R - 1) / R;
  for (int block = 0; block < blocks; ++block) {
    const int first = block * R, nr = std::min(R, n_row - first);
    std::vector<double> rr(Q * R, 0.0), F(Q * R, 0.0);
    double S[R], all[R], tot[R], sum_to[R];
    for (int r = 0; r < R; ++r) { S[r] = 1.0; all[r] = 0.0; }
    for (int r = 0; r < nr; ++r) {
      if (capped) capped[row[first + r]] = 0;
      for (std::size_t k = 0; k < Q; ++k) rr[k * R + r] = lps[static_cast<std::size_t>(row[first + r]) * Q + k];
    }
    bool wide = largest > 1e130;                     // products of increments and hazard ratios that could overflow: such blocks on the log scale
    for (double lp : rr) wide = wide || lp > 300.0;
    if (wide) {
      std::vector<double> part_k(K);
      for (int r = 0; r < nr; ++r) {
        double St = 1.0, sum = 0.0;
        std::vector<double> f(K, 0.0);
        auto put = [&](std::size_t j) { for (int q = 0; q < nt; ++q) if (at[q] == j) for (int k = 0; k < K; ++k) out_cif[(static_cast<std::size_t>(row[first + r]) * nt + q) * K + k] = at_most_one(f[k]); };
        put(0);
        for (std::size_t j = 0; j < last; ++j) {
          double t = 0.0;
          for (int k = 0; k < K; ++k) part_k[k] = std::log(dH[j * K + k]) + rr[static_cast<std::size_t>(k) * R + r];      // -Inf without an event of the cause
          survcore::limit_predictors(static_cast<std::size_t>(K), part_k.data());
          for (int k = 0; k < K; ++k) t += part_k[k] = std::exp(part_k[k]);
          double part = 1.0;
          if (sum + St * t > 1.0 + 1e-12) { part = std::fmax(1.0 - sum, 0.0) / (St * t); if (capped) capped[row[first + r]] = 1; }
          for (int k = 0; k < K; ++k) f[k] += St * part_k[k] * part;
          sum += St * t * part;
          St *= product_limit ? (1.0 - t > 0.0 ? 1.0 - t : 0.0) : std::exp(-t);
          if (nt == 0) for (int k = 0; k < K; ++k) out_cif[(static_cast<std::size_t>(row[first + r]) * M + j) * K + k] = at_most_one(f[k]);
          else put(j + 1);
        }
      }
      continue;
    }
    for (double& v : rr) v = std::exp(v);
    int next = 0;                                   // next requested time to be filled
    std::vector<double> curve(static_cast<std::size_t>(nt) * Q * R);       // of the block; written to the output subject by subject
    auto fill = [&](std::size_t j) {
      for (; next < nt && at[order[next]] == j; ++next)
        for (int r = 0; r < nr; ++r)
          for (int k = 0; k < K; ++k)
            curve[(static_cast<std::size_t>(order[next]) * K + k) * R + r] = at_most_one(F[static_cast<std::size_t>(k) * R + r]);
    };
    fill(0);
    std::vector<double> mono, inc, high(Q, 0.0);
    if (series) {
      mono.assign(series->terms() * R, 0.0);
      inc.assign(Q * R, 0.0);
      series->monomials<R>(rr.data(), mono.data());
      for (std::size_t k = 0; k < Q; ++k) for (int r = 0; r < nr; ++r) high[k] = std::fmax(high[k], rr[k * R + r]);
    }
    std::size_t by_steps = 0;                         // up to here event time by event time
    for (std::size_t j = 0; j < last; ++j) {
      if (series && j >= by_steps) {
        const double* coef = nullptr;
        std::size_t used = 0;
        const std::size_t len = series->longest(j, high.data(), coef, used);
        if (len > 0) {
          for (int r = 0; r < R; ++r) sum_to[r] = all[r];
          for (std::size_t k = 0; k < Q; ++k) {
            double* d = inc.data() + k * R;
            series->value<R>(coef + k * series->terms(), mono.data(), used, d);
            for (int r = 0; r < R; ++r) { d[r] *= S[r] * rr[k * R + r]; sum_to[r] += d[r]; }
          }
          bool cut = false;                           // the sum only grows: not past 1 at the end, not past 1 within the range
          for (int r = 0; r < nr; ++r) cut = cut || sum_to[r] > 1.0 + 1e-12;
          if (!cut) {
            for (std::size_t q = 0; q < Q * R; ++q) F[q] += inc[q];
            for (int r = 0; r < R; ++r) all[r] = sum_to[r];
            if (product_limit) series->value<R>(coef + Q * series->terms(), mono.data(), used, tot);
            else {
              series->hazard<R>(j, len, rr.data(), tot);
              for (int r = 0; r < R; ++r) tot[r] = survcore::exp_nonpos(-tot[r]);
            }
            for (int r = 0; r < R; ++r) S[r] *= tot[r];
            j += len - 1;
            fill(j + 1);
            continue;
          }
          by_steps = j + len;
        }
      }
      for (int r = 0; r < R; ++r) tot[r] = 0.0;
      for (int k = 0; k < K; ++k) {
        const double h = dH[j * K + k], *e = rr.data() + static_cast<std::size_t>(k) * R;
        for (int r = 0; r < R; ++r) tot[r] += h * e[r];
      }
      // the causes together cannot have more than probability 1: an increment past it is cut to the rest (extension)
      std::uint64_t over = 0;                         // the sign bits of limit - sum, in a form that compilers vectorise
      for (int r = 0; r < R; ++r) {
        sum_to[r] = all[r] + S[r] * tot[r];
        const double left = (1.0 + 1e-12) - sum_to[r];
        std::uint64_t bits;
        std::memcpy(&bits, &left, sizeof bits);
        over |= bits;
      }
      if (over >> 63) {
        for (int r = 0; r < nr; ++r) {
          double part = 1.0;
          if (all[r] + S[r] * tot[r] > 1.0 + 1e-12) { part = std::fmax(1.0 - all[r], 0.0) / (S[r] * tot[r]); if (capped) capped[row[first + r]] = 1; }
          for (int k = 0; k < K; ++k) F[static_cast<std::size_t>(k) * R + r] += S[r] * (dH[j * K + k] * rr[static_cast<std::size_t>(k) * R + r]) * part;
          all[r] += S[r] * tot[r] * part;
        }
      } else {
        for (int k = 0; k < K; ++k) {
          const double h = dH[j * K + k], *e = rr.data() + static_cast<std::size_t>(k) * R;
          double* f = F.data() + static_cast<std::size_t>(k) * R;
          if (h != 0.0) for (int r = 0; r < R; ++r) f[r] += S[r] * (h * e[r]);
        }
        for (int r = 0; r < R; ++r) all[r] = sum_to[r];
      }
      if (product_limit) for (int r = 0; r < nr; ++r) { const double q = 1.0 - tot[r]; S[r] *= q > 0.0 ? q : 0.0; }
      else for (int r = 0; r < R; ++r) S[r] *= survcore::exp_nonpos(-tot[r]);
      if (nt == 0) {
        for (int r = 0; r < nr; ++r)
          for (int k = 0; k < K; ++k) out_cif[(static_cast<std::size_t>(row[first + r]) * M + j) * K + k] = at_most_one(F[static_cast<std::size_t>(k) * R + r]);
      } else fill(j + 1);
    }
    for (int r = 0; r < nr; ++r) {
      double* to = out_cif + static_cast<std::size_t>(row[first + r]) * nt * Q;
      for (std::size_t q = 0; q < static_cast<std::size_t>(nt) * Q; ++q) to[q] = curve[q * R + r];
    }
  }
  if (row.size() < NN) {
    const std::size_t width = (nt == 0 ? M : static_cast<std::size_t>(nt)) * Q;
    for (std::size_t i = NN; i-- > 0;) {
      const std::size_t from = static_cast<std::size_t>(same[i]);
      if (from == i) continue;
      std::copy(out_cif + from * width, out_cif + (from + 1) * width, out_cif + i * width);
      if (capped) capped[i] = capped[from];
    }
  }
  return 0;
} catch (...) { return -9; }

namespace {
int check_groups(int n, const double* time, const int* ev, const int* group, int K) {
  if (n <= 0 || K < 2 || !time || !ev || !group) return -1;
  if (!nonneg_all(time, n)) return -2;               // a time is counted from the origin of the follow-up
  for (int i = 0; i < n; ++i) if (group[i] < 0 || group[i] >= K) return -2;
  return 0;
}
void export_test(const KSampleResult& r, int K, double* stat, int* df, double* p, double* score, double* var) {
  if (stat) *stat = r.statistic;
  if (df) *df = r.df;
  if (p) *p = r.p_value;
  if (score) for (int g = 0; g < K; ++g) score[g] = r.score[g];
  if (var) for (int g = 0; g < K * K; ++g) var[g] = r.var.a[g];
}
}  // namespace

int sc_logrank(int n, const double* time, const int* status, const int* group, int K,
               const int* strata, double rho, double* stat, int* df, double* p_value,
               double* out_obs, double* out_exp, double* out_var) try {
  if (int rc = check_groups(n, time, status, group, K)) return rc;
  KSampleResult r = logrank_test(std::vector<double>(time, time + n), std::vector<int>(status, status + n),
                                 std::vector<int>(group, group + n), K, strata, rho);
  export_test(r, K, stat, df, p_value, nullptr, out_var);
  for (int g = 0; g < K; ++g) { if (out_obs) out_obs[g] = r.observed[g]; if (out_exp) out_exp[g] = r.expected[g]; }
  return 0;
} catch (...) { return -9; }

int sc_gray_test(int n, const double* time, const int* cause, const int* group, int K,
                 const int* strata, int interest, double rho, double* stat, int* df,
                 double* p_value, double* out_score, double* out_var) try {
  if (int rc = check_groups(n, time, cause, group, K)) return rc;
  if (interest == 0) return -1;
  KSampleResult r = gray_test(std::vector<double>(time, time + n), std::vector<int>(cause, cause + n),
                              std::vector<int>(group, group + n), K, strata, interest, rho);
  export_test(r, K, stat, df, p_value, out_score, out_var);
  return 0;
} catch (...) { return -9; }

int sc_area_test(int n, const double* entry, const double* time, const int* status, const int* group, int cause,
                 double t1, double t2, int B, int multiplier, unsigned long long seed,
                 double* stat, double* p_value, double* out_boot, double* out_range) try {
  if (n <= 1 || !time || !status || !group || !stat || !p_value || !out_range || cause < 1 || B < 0 || (B > 0 && !out_boot)) return -1;
  if (multiplier < 0 || multiplier > 2) return -1;
  if (!nonneg_all(time, n)) return -2;
  // defaults (NaN): t1 = 0, or with entry the larger of the two smallest entry times; t2 = the smaller of the two
  // largest observation times (so that someone is under observation on the whole interval)
  if (std::isnan(t1) || std::isnan(t2)) {
    double mn[2] = {INFINITY, INFINITY}, mx[2] = {-INFINITY, -INFINITY};
    for (int i = 0; i < n; ++i) {
      if (group[i] != 0 && group[i] != 1) return -2;
      const int g = group[i];
      if (entry) mn[g] = std::min(mn[g], entry[i]);
      mx[g] = std::max(mx[g], time[i]);
    }
    if (std::isnan(t1)) t1 = entry ? std::max(mn[0], mn[1]) : 0.0;
    if (std::isnan(t2)) t2 = std::min(mx[0], mx[1]);
  }
  if (!std::isfinite(t1) || !std::isfinite(t2) || !(t1 >= 0.0) || !(t2 > t1)) return -2;
  out_range[0] = t1; out_range[1] = t2;
  if (entry) {
    if (!nonneg_all(entry, n)) return -2;
    for (int i = 0; i < n; ++i) if (!(entry[i] < time[i])) return -6;
  }
  std::vector<double> tm[2], en[2];
  std::vector<int> st[2];
  for (int i = 0; i < n; ++i) {
    if (group[i] != 0 && group[i] != 1) return -2;
    if (status[i] < 0) return -2;
    tm[group[i]].push_back(time[i]); st[group[i]].push_back(status[i]);
    if (entry) en[group[i]].push_back(entry[i]);
  }
  if (tm[0].empty() || tm[1].empty()) return -1;
  AreaTestResult r;
  if (!area_test(tm[0], st[0], entry ? &en[0] : nullptr, tm[1], st[1], entry ? &en[1] : nullptr, cause, t1, t2, B,
                 multiplier, static_cast<std::uint64_t>(seed), r)) return -3;
  *stat = r.stat; *p_value = r.p_value;
  for (int b = 0; b < B; ++b) out_boot[b] = r.boot[static_cast<std::size_t>(b)];
  return 0;
} catch (...) { return -9; }

int sc_aj_diff_band(int n, const double* entry, const double* time, const int* status, const int* group, int cause, double t1, double t2,
                    double alpha, int B, int multiplier, unsigned long long seed, int* m, double* out_time, double* out_diff,
                    double* out_lower, double* out_upper, double* stat, double* p_value, double* q, double* out_range, double* out_sup) try {
  if (n <= 1 || !time || !status || !group || !m || !out_time || !out_diff || !out_lower || !out_upper || !stat || !p_value || !q || !out_range
      || cause < 1 || B < 0 || (B > 0 && !out_sup)) return -1;
  if (multiplier < 0 || multiplier > 2 || !(alpha > 0.0 && alpha < 1.0)) return -1;
  if (!nonneg_all(time, n)) return -2;
  if ((!std::isnan(t1) && !std::isfinite(t1)) || (!std::isnan(t2) && !std::isfinite(t2))) return -2;
  if (entry) {
    if (!nonneg_all(entry, n)) return -2;
    for (int i = 0; i < n; ++i) if (!(entry[i] < time[i])) return -6;
  }
  std::vector<double> tm[2], en[2];
  std::vector<int> st[2];
  for (int i = 0; i < n; ++i) {
    if (group[i] != 0 && group[i] != 1) return -2;
    if (status[i] < 0) return -2;
    tm[group[i]].push_back(time[i]); st[group[i]].push_back(status[i]);
    if (entry) en[group[i]].push_back(entry[i]);
  }
  if (tm[0].empty() || tm[1].empty()) return -1;
  AJDiffBandResult r;
  if (aj_diff_band(tm[0], st[0], entry ? &en[0] : nullptr, tm[1], st[1], entry ? &en[1] : nullptr, cause, t1, t2, alpha, B, multiplier,
                   static_cast<std::uint64_t>(seed), r) != 0) return -3;
  *m = static_cast<int>(r.time.size());
  for (std::size_t i = 0; i < r.time.size(); ++i) { out_time[i] = r.time[i]; out_diff[i] = r.diff[i]; out_lower[i] = r.lower[i]; out_upper[i] = r.upper[i]; }
  *stat = r.stat; *p_value = r.p_value; *q = r.q; out_range[0] = r.range[0]; out_range[1] = r.range[1];
  for (int b = 0; b < B; ++b) out_sup[b] = r.sup[static_cast<std::size_t>(b)];
  return 0;
} catch (...) { return -9; }

int sc_aj_band(int n, const double* entry, const double* time, const int* status, int cause, int type, double alpha,
               double c_lo, double c_hi, double t1, double t2, int B, int multiplier, unsigned long long seed,
               int* m, double* out_time, double* out_F, double* out_sigma2, double* out_lower, double* out_upper,
               double* q, double* out_range, double* out_sup) try {
  if (n <= 1 || !time || !status || !m || !out_time || !out_F || !out_sigma2 || !out_lower || !out_upper || !q || !out_range
      || cause < 1 || B < 0 || (B > 0 && !out_sup) || (type != 0 && type != 1)) return -1;
  if (multiplier < 0 || multiplier > 2 || !(alpha > 0.0 && alpha < 1.0)) return -1;
  if (!(c_lo >= 0.0 && c_lo < c_hi && c_hi <= 1.0)) return -1;
  if (!nonneg_all(time, n)) return -2;
  if (entry) {
    if (!nonneg_all(entry, n)) return -2;
    for (int i = 0; i < n; ++i) if (!(entry[i] < time[i])) return -6;
  }
  for (int i = 0; i < n; ++i) if (status[i] < 0) return -2;
  if ((!std::isnan(t1) && !std::isfinite(t1)) || (!std::isnan(t2) && !std::isfinite(t2))) return -2;
  std::vector<double> tm(time, time + n), en;
  std::vector<int> st(status, status + n);
  if (entry) en.assign(entry, entry + n);
  AJBandResult r;
  const int rc = aj_band(tm, st, entry ? &en : nullptr, cause, type, alpha, c_lo, c_hi, t1, t2, B, multiplier, static_cast<std::uint64_t>(seed), r);
  if (rc != 0) return -3;
  *m = static_cast<int>(r.time.size());
  for (std::size_t i = 0; i < r.time.size(); ++i) {
    out_time[i] = r.time[i]; out_F[i] = r.F[i]; out_sigma2[i] = r.sigma2[i]; out_lower[i] = r.lower[i]; out_upper[i] = r.upper[i];
  }
  *q = r.q; out_range[0] = r.range[0]; out_range[1] = r.range[1];
  for (int b = 0; b < B; ++b) out_sup[b] = r.sup[static_cast<std::size_t>(b)];
  return 0;
} catch (...) { return -9; }

double sc_chisq_upper(double x, double df) try { return chisq_upper(x, df); }
catch (...) { return std::numeric_limits<double>::quiet_NaN(); }

}  // extern "C"

// ---------------- Phase 2 ----------------
namespace {
int make_spec(int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline,
              const int* n_knots, const double* knots, DirectSpec& s) {
  return direct_make_spec(p, K, alpha_free, alpha_value, baseline, n_knots, knots, s);
}
int check_direct(int n, int p, int K, const double* time, const int* cause, const double* X, const DirectSpec* s = nullptr) {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!cause) return -1;
  if (s) for (int k = 0; k < K; ++k) if (base_needs_positive_time(s->baseline[k])) for (int i = 0; i < n; ++i) if (!(time[i] > 0.0)) return -2;
  std::vector<int> cnt(K + 1, 0);
  for (int i = 0; i < n; ++i) { if (cause[i] < 0 || cause[i] > K) return -2; ++cnt[cause[i]]; }
  for (int k = 1; k <= K; ++k) if (cnt[k] == 0) return -3;
  return 0;
}
// covariates V of the baseline parameters: vuse (sum_k nbase_k) x nv flags 0/1 (at most 64 baseline parameters per cause)
int set_vspec(DirectSpec& s, int nv, const int* vuse) {
  std::size_t rows = 0;
  for (int k = 0; k < s.K; ++k) { if (s.nbase(k) > 64) return -1; rows += s.nbase(k); }
  for (std::size_t j = 0; j < rows * static_cast<std::size_t>(nv); ++j) if (vuse[j] != 0 && vuse[j] != 1) return -1;
  s.nv = static_cast<std::size_t>(nv);
  s.vuse.assign(vuse, vuse + rows * static_cast<std::size_t>(nv));
  return 0;
}
int check_pred(int n, const double* time, const int* cause, const double* pred) {
  if (n <= 0 || !time || !cause || !pred) return -1;
  if (!finite_all(time, n) || !finite_all(pred, n)) return -2;
  return 0;
}
// Checks of the inputs of the joint likelihood (sc_directcif_fit2 with estimation 0, sc_directcif_score_test). Builds the spec
// s; with time2 the start-value times are the midpoints of the intervals (as sc_directcif_fit_ic), written to mid, and tst
// points at the times checked; ne counts the events of subjects with a positive weight.
int joint_inputs(int n, int p, int K, const double* entry, const double* time, const double* time2, const int* cause,
                 const double* X, const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                 const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots, const double* knots,
                 const int* cluster, int n_cluster, DirectSpec& s, std::vector<double>& mid, const double*& tst, int& ne) {
  if (int rc = make_spec(p, K, alpha_free, alpha_value, baseline, n_knots, knots, s)) return rc;
  if (nv < 0 || (nv > 0 && (!V || !vuse))) return -1;
  if (nv > 0 && set_vspec(s, nv, vuse)) return -1;
  if (!time || !cause || n <= 0) return -1;
  if (cluster) {
    if (n_cluster < 1) return -1;
    for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -1;
  }
  tst = time;
  if (time2) {
    mid.resize(n);
    for (int i = 0; i < n; ++i) {
      if (!std::isfinite(time[i]) || time[i] < 0.0) return -2;
      if (cause[i] > 0) {
        if (!std::isfinite(time2[i]) || time2[i] < time[i] || !(time2[i] > 0.0)) return -2;
        mid[i] = 0.5 * (time[i] + time2[i]);
      } else {
        if (!(time[i] > 0.0)) return -2;
        mid[i] = time[i];
      }
    }
    tst = mid.data();
  }
  if (int rc = check_direct(n, p, K, tst, cause, X, &s)) return rc;
  ne = 0;
  std::vector<int> cnt(K + 1, 0);
  for (int i = 0; i < n; ++i) {
    if (entry) {
      const double e = entry[i];
      if (!std::isfinite(e) || e < 0.0) return -2;
      const bool interval = time2 && cause[i] > 0 && time2[i] > time[i];
      if (interval ? time[i] < e : !(time[i] > e)) return -2;
    }
    if (weights && (!std::isfinite(weights[i]) || weights[i] < 0.0)) return -2;
    if (offset) for (int k = 0; k < K; ++k) if (!std::isfinite(offset[static_cast<std::size_t>(i) * K + k])) return -2;
    for (int j = 0; j < nv; ++j) if (!std::isfinite(V[static_cast<std::size_t>(i) * nv + j])) return -2;
    if (!weights || weights[i] > 0.0) { ++cnt[cause[i]]; ne += cause[i] != 0; }
  }
  for (int k = 1; k <= K; ++k) if (cnt[k] == 0) return -3;
  return 0;
}
int check_subdist(int n, int p, const double* time, const int* cause, const double* X, int interest, const DirectSpec& s);
// Weighted estimator of sc_directcif_fit2 (estimation 1; docs/adr/ADR-028): SubdistCIFModel with entry, case weights, offset,
// V, censoring groups and clusters. K must be 1 (the parameters of the cause of interest); no interval censoring (-1) and no
// constraint. cens_model 1: Cox models for the censoring time (Z_cens, censoring groups as baseline strata) and, with entry, for the
// entry time in reversed time (Z_trunc), fitted as in sc_fg_fit (fg_cens_cox.hpp, fg_cov_entry.hpp; entry together with censoring
// groups -8, a Cox fit that fails -4); entry_weights is then unused. var_robust: sandwich over the clusters with
// the weights treated as known; var_analytic and infl: the infinitesimal jackknife of every case weight with every estimated
// weight (G, H, S, b, the Cox models) recomputed (Fine & Gray 1999, sec. 3.2; extension of ADR-028 item 5; SubdistCIFModel::
// ij_scores), summed over the clusters, always on the exact weights (a fit with a grid uses a copy of the model without grid).
struct WBuild {
  DirectSpec s;
  std::vector<int> c12;
  SubdistCox cx;
  SubdistMods md;
  int ne = 0, C = 0, ng = 1;
  std::size_t P = 0, N = 0;
};
// Model of the weighted estimator from the arguments of sc_directcif_fit2 (estimation 1): checks, the Cox models for censoring and
// entry, the modifiers. wb must stay where it is while the model built from wb.md is used (md.cox points into wb).
int weighted_build(int n, int p, int K, int interest, const double* entry, const double* time, const double* time2,
                   const int* cause, const double* X, const double* weights, const double* offset, int nv,
                   const double* V, const int* vuse, const int* alpha_free, const double* alpha_value,
                   const int* baseline, const int* n_knots, const double* knots, int constraint,
                   const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc,
                   const double* Z_trunc, int entry_weights, int grid, const int* cluster, int n_cluster,
                   int max_iter, double tol, double* cens_beta, double* cens_var, double* trunc_beta, double* trunc_var,
                   WBuild& wb) {
  if (K != 1 || time2 || constraint != 0 || grid < 0 || (entry_weights != 0 && entry_weights != 1)) return -1;
  if (cens_model < 0 || cens_model > 1) return -1;
  if (cens_model == 0 ? (p_cens != 0 || Z_cens) : (p_cens < 1 || !Z_cens)) return -1;
  if (p_trunc < 0 || ((p_trunc > 0) != (Z_trunc != nullptr))) return -1;
  if (p_trunc > 0 && (cens_model == 0 || !entry)) return -1;           // as sc_fg_fit
  DirectSpec& s = wb.s;
  if (int rc = make_spec(p, 1, alpha_free, alpha_value, baseline, n_knots, knots, s)) return rc;
  if (nv < 0 || (nv > 0 && (!V || !vuse))) return -1;
  if (nv > 0 && set_vspec(s, nv, vuse)) return -1;
  if (n <= 0) return -1;
  if (int rc = check_subdist(n, p, time, cause, X, interest, s); rc != 0 && rc != -3) return rc;
  wb.C = cluster ? n_cluster : n;
  if (cluster) {
    if (n_cluster < 1) return -1;
    for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -1;
  }
  int& ng = wb.ng;
  ng = 1;
  if (cens_group) {
    for (int i = 0; i < n; ++i) { if (cens_group[i] < 0) return -1; ng = std::max(ng, cens_group[i] + 1); }
  }
  std::vector<int>& c12 = wb.c12;
  c12.assign(static_cast<std::size_t>(n), 0);
  int& ne = wb.ne;
  ne = 0;
  for (int i = 0; i < n; ++i) {
    if (entry) {
      const double e = entry[i];
      if (!std::isfinite(e) || e < 0.0 || !(time[i] > e)) return -2;
    }
    if (weights && (!std::isfinite(weights[i]) || weights[i] < 0.0)) return -2;
    if (offset && !std::isfinite(offset[i])) return -2;
    for (int j = 0; j < nv; ++j) if (!std::isfinite(V[static_cast<std::size_t>(i) * nv + j])) return -2;
    c12[i] = cause[i] == 0 ? 0 : (cause[i] == interest ? 1 : 2);
    if (c12[i] == 1 && (!weights || weights[i] > 0.0)) ++ne;
  }
  if (ne == 0) return -3;
  const std::size_t P = s.nparam(), N = static_cast<std::size_t>(n);
  wb.P = P; wb.N = N;
  SubdistCox& cx = wb.cx;
  if (cens_model == 1) {
    const std::size_t PC = static_cast<std::size_t>(p_cens), PT = static_cast<std::size_t>(p_trunc);
    if (!finite_all(Z_cens, N * PC) || (PT > 0 && !finite_all(Z_trunc, N * PT))) return -2;
    const ColumnScale cz = centre_columns(N, PC, Z_cens);
    if (entry) {
      if (cens_group) return -8;                                      // as sc_fg_fit
      ColumnScale ctr;
      if (PT > 0) ctr = centre_columns(N, PT, Z_trunc);
      FineGrayCovEntry ce(N, 0, PC, PT, time, cause, entry, nullptr, cz.data(Z_cens), PT > 0 ? ctr.data(Z_trunc) : nullptr, interest,
                          weights, nullptr, max_iter, tol);
      if (ce.error()) return ce.error();
      cx.jumps.assign(1, ce.cens_jumps()); cx.cumhaz.assign(1, ce.cens_cumhaz());
      cx.risk = ce.cens_risk(); cx.amult = ce.entry_weight();
      cx.pc = PC; cx.pt = PT; cx.entry.assign(entry, entry + N);
      const double* Zcs = cz.data(Z_cens);
      cx.Zc.assign(Zcs, Zcs + N * PC); cx.gamma = ce.cens().beta();
      ce.cens().influence_beta(cx.dgam);                                // d gamma / d v_k: times v_k below
      if (PT > 0) {
        const double* Zts = ctr.data(Z_trunc);
        cx.Zt.assign(Zts, Zts + N * PT); cx.delta = ce.trunc().beta();
        ce.trunc().influence_beta(cx.ddel);
      }
      for (std::size_t i = 0; i < N; ++i) {
        const double v = weights ? weights[i] : 1.0;
        for (std::size_t a = 0; a < PC; ++a) cx.dgam[i * PC + a] *= v;
        for (std::size_t a = 0; a < PT; ++a) cx.ddel[i * PT + a] *= v;
      }
      if (cens_beta) { for (std::size_t a = 0; a < PC; ++a) cens_beta[a] = ce.cens().beta()[a]; coef_from_scaled(cz, 0, cens_beta); }
      if (cens_var) {
        for (std::size_t a = 0; a < PC; ++a) for (std::size_t b = 0; b < PC; ++b) cens_var[a * PC + b] = ce.cens().var()(a, b);
        var_from_scaled(cz, 0, PC, cens_var);
      }
      if (trunc_beta && PT > 0) { for (std::size_t a = 0; a < PT; ++a) trunc_beta[a] = ce.trunc().beta()[a]; coef_from_scaled(ctr, 0, trunc_beta); }
      if (trunc_var && PT > 0) {
        for (std::size_t a = 0; a < PT; ++a) for (std::size_t b = 0; b < PT; ++b) trunc_var[a * PT + b] = ce.trunc().var()(a, b);
        var_from_scaled(ctr, 0, PT, trunc_var);
      }
    } else {
      const double* Zs = cz.data(Z_cens);
      CensCoxFit cf = fit_censoring_cox(N, PC, time, cause, Zs, weights, cens_group, max_iter, tol);
      if (cf.fit.var.n != PC || (cf.fit.flags & (FIT_NONFINITE | FIT_INFO_NOT_PD | FIT_MAX_ITER))) return -4;
      FineGrayCensCox cc(N, 0, PC, time, cause, nullptr, Zs, interest, weights, nullptr, nullptr, cens_group, cf.fit.beta);
      cx.jumps.resize(cc.n_groups()); cx.cumhaz.resize(cc.n_groups());
      for (std::size_t g = 0; g < cc.n_groups(); ++g) { cx.jumps[g] = cc.cens_jumps(g); cx.cumhaz[g] = cc.cens_cumhaz(g); }
      if (cc.n_groups() != static_cast<std::size_t>(ng)) return -9;
      cx.risk.resize(N);
      for (std::size_t i = 0; i < N; ++i) cx.risk[i] = cc.cens_risk(i);
      cx.pc = PC; cx.Zc.assign(Zs, Zs + N * PC); cx.gamma = cf.fit.beta;
      cx.dgam = cf.infl;                                                // v_k d gamma / d v_k (weighted score residuals)
      if (cx.dgam.size() != N * PC) return -4;
      if (cens_beta) { for (std::size_t a = 0; a < PC; ++a) cens_beta[a] = cf.fit.beta[a]; coef_from_scaled(cz, 0, cens_beta); }
      if (cens_var) {
        for (std::size_t a = 0; a < PC; ++a) for (std::size_t b = 0; b < PC; ++b) cens_var[a * PC + b] = cf.fit.var(a, b);
        var_from_scaled(cz, 0, PC, cens_var);
      }
    }
  }
  SubdistMods& md = wb.md;
  if (cens_model == 1) md.cox = &cx;
  md.entry = entry; md.weights = weights; md.offset = offset; md.V = nv > 0 ? V : nullptr;
  md.grp = cens_group; md.ng = static_cast<std::size_t>(ng); md.entry_weights = entry_weights;
  return 0;
}

// estimates and variances of a fit with centred covariates, expressed for the covariates themselves (direct_centre.hpp)
void uncentre(DirectCentre& dc, std::size_t P, double* theta, double* v1, double* v2, double* v3) {
  if (!dc.any() || !finite_all(theta, P)) return;
  std::vector<double> th(theta, theta + P);
  dc.from_centred(th);
  for (std::size_t j = 0; j < P; ++j) theta[j] = th[j];
  dc.variance(v1); dc.variance(v2); dc.variance(v3);
}

int directcif_fit2_weighted(int n, int p, int K, int interest, const double* entry, const double* time, const double* time2,
                                   const int* cause, const double* X, const double* weights, const double* offset, int nv,
                                   const double* V, const int* vuse, const int* alpha_free, const double* alpha_value,
                                   const int* baseline, const int* n_knots, const double* knots, int constraint,
                                   const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc,
                                   const double* Z_trunc, int entry_weights, int grid, const int* cluster, int n_cluster,
                                   const double* init, int max_iter, double tol, double* theta, double* var_model,
                                   double* var_robust, double* var_analytic, double* infl, double* cens_beta, double* cens_var,
                                   double* trunc_beta, double* trunc_var, sc_fit_info* info, double* diag, int threads) {
  if (!theta) return -1;
  WBuild wb;
  if (int rc = weighted_build(n, p, K, interest, entry, time, time2, cause, X, weights, offset, nv, V, vuse, alpha_free,
                              alpha_value, baseline, n_knots, knots, constraint, cens_group, cens_model, p_cens, Z_cens, p_trunc,
                              Z_trunc, entry_weights, grid, cluster, n_cluster, max_iter, tol, cens_beta, cens_var, trunc_beta,
                              trunc_var, wb))
    return rc;
  const DirectSpec& s = wb.s;
  const std::vector<int>& c12 = wb.c12;
  const SubdistMods& md = wb.md;
  const int ne = wb.ne, C = wb.C;
  const std::size_t P = wb.P;
  DirectCentre dc(s, static_cast<std::size_t>(n), X, nv > 0 ? V : nullptr);       // covariates far from zero (direct_centre.hpp)
  if (nv > 0) wb.md.V = dc.V();
  SubdistCIFModel m(n, time, c12.data(), dc.X(), s, 1, grid, md);
  m.set_threads(threads);
  std::vector<double> st;
  if (init) { if (!finite_all(init, P)) return -2; st.assign(init, init + P); dc.to_centred(st); }
  const SubdistFit f = subdist_fit(m, n, time, c12.data(), init ? &st : nullptr, max_iter, tol, false);
  export_fit(f.fit, P, ne, theta, nullptr, info);
  const bool has_var = f.var_model.n == P && !(f.fit.flags & FIT_NONFINITE);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  if (var_model) for (std::size_t j = 0; j < P * P; ++j) var_model[j] = has_var ? f.var_model.a[j] : nan;
  std::vector<double> U;
  if (var_robust) {
    std::vector<double> S(static_cast<std::size_t>(n) * P);
    const bool ok = has_var && m.scores(f.fit.beta, S.data());
    if (ok) cluster_sandwich(n, P, S.data(), cluster, C, f.var_model.a.data(), var_robust, U);
    else for (std::size_t j = 0; j < P * P; ++j) var_robust[j] = nan;
  }
  if (var_analytic || infl) {
    std::vector<double> S(static_cast<std::size_t>(n) * P);
    bool ok = false;
    if (has_var && grid == 0) ok = m.ipcw_scores(f.fit.beta, S.data());
    else if (has_var) {                                                 // the variance on the exact weights (ADR-028 Q5)
      SubdistCIFModel m0(n, time, c12.data(), dc.X(), s, 1, 0, md);
      m0.set_threads(threads);
      ok = m0.ipcw_scores(f.fit.beta, S.data());
    }
    std::vector<double> va(P * P, nan);
    if (ok) cluster_sandwich(n, P, S.data(), cluster, C, f.var_model.a.data(), va.data(), U);
    if (var_analytic) for (std::size_t j = 0; j < P * P; ++j) var_analytic[j] = va[j];
    if (infl)
      for (int c = 0; c < C; ++c)
        for (std::size_t a = 0; a < P; ++a) {
          double v = 0.0;
          if (ok) for (std::size_t b = 0; b < P; ++b) v += U[static_cast<std::size_t>(c) * P + b] * f.var_model.a[b * P + a];
          infl[static_cast<std::size_t>(c) * P + a] = ok ? v : nan;
        }
  }
  uncentre(dc, P, theta, var_model, var_robust, var_analytic);
  if (infl) dc.rows(infl, static_cast<std::size_t>(C));
  if (diag) {
    if (f.fit.flags & FIT_NONFINITE) { for (int j = 0; j < 5; ++j) diag[j] = nan; }
    else {
      const DirectDiagnostics dg = direct_diagnose(m, n, f.fit.beta);
      diag[0] = dg.n_exceed_range; diag[1] = dg.max_sum_range; diag[2] = dg.n_exceed_inf;
      diag[3] = dg.max_sum_inf; diag[4] = dg.first_crossing_time;
    }
  }
  return 0;
}

// ---- Cumulative-residual processes of the weighted estimator (ADR-030, stage 3). The model is rebuilt from the arguments of the fit
// (weighted_build, with the exact weights: a fit made with a coarsened censoring grid is checked on its exact weights, as its
// analytic variance), theta is the estimate. Score and information of the fit: scores of the weighted likelihood plus the effect of each
// subject on the estimated weights (ipcw_scores) and the information with the weights as known. Processes: SubdistCIFModel::wc_*.
struct WCtx {
  WBuild wb;
  std::unique_ptr<SubdistCIFModel> m;
  std::vector<double> th, S;
  Eval ev;
  std::size_t P = 0, N = 0;
};
int wc_context(int n, int p, int K, int interest, const double* entry, const double* time, const int* cause, const double* X,
               const double* weights, const double* offset, int nv, const double* V, const int* vuse, const int* alpha_free,
               const double* alpha_value, const int* baseline, const int* n_knots, const double* knots, const int* cens_group,
               int cens_model, int p_cens, const double* Z_cens, int p_trunc, const double* Z_trunc, int entry_weights, int max_iter,
               double tol, const double* theta, WCtx& c) {
  if (!theta || K != 1 || max_iter < 1 || !(tol > 0.0)) return -1;
  if (int rc = weighted_build(n, p, K, interest, entry, time, nullptr, cause, X, weights, offset, nv, V, vuse, alpha_free, alpha_value,
                              baseline, n_knots, knots, 0, cens_group, cens_model, p_cens, Z_cens, p_trunc, Z_trunc, entry_weights, 0,
                              nullptr, 0, max_iter, tol, nullptr, nullptr, nullptr, nullptr, c.wb))
    return rc;
  c.P = c.wb.P; c.N = c.wb.N;
  if (!finite_all(theta, c.P)) return -2;
  c.th.assign(theta, theta + c.P);
  c.m.reset(new SubdistCIFModel(n, time, c.wb.c12.data(), X, c.wb.s, 1, 0, c.wb.md));
  c.m->eval(c.th, c.ev, true);
  if (!std::isfinite(c.ev.ll)) return -5;
  c.S.assign(c.N * c.P, 0.0);
  if (!c.m->ipcw_scores(c.th, c.S.data())) return -5;
  return 0;
}
// flags of the covariate effects among the parameters of a direct model
std::vector<char> effect_flags(const DirectSpec& s) {
  std::vector<char> e(s.nparam(), 0);
  for (int k = 0; k < s.K; ++k) {
    const std::size_t b = s.offset(k) + s.nbase(k) + (s.alpha_free[k] ? 1 : 0);
    for (std::size_t j = 0; j < s.p; ++j) e[b + j] = 1;
  }
  return e;
}
// distinct values thinned to at most mx quantile-spaced points
std::vector<double> wc_thin(std::vector<double> v, int mx) {
  std::sort(v.begin(), v.end());
  v.erase(std::unique(v.begin(), v.end()), v.end());
  if (v.size() <= static_cast<std::size_t>(mx)) return v;
  std::vector<double> g;
  for (int j = 0; j < mx; ++j) g.push_back(v[static_cast<std::size_t>(std::llround(static_cast<double>(j) * static_cast<double>(v.size() - 1) / (mx - 1)))]);
  return g;
}

}  // namespace

extern "C" {

int sc_directcif_nparam(int p, int K, const int* alpha_free, const int* baseline, const int* n_knots) try {
  if (K < 1) return -1;
  DirectSpec s;
  std::vector<double> dummy;
  if (n_knots) { int tot = 0; for (int k = 0; k < K; ++k) tot += n_knots[k] > 0 ? n_knots[k] : 0; dummy.resize(tot); for (int j = 0; j < tot; ++j) dummy[j] = j; }
  if (make_spec(p, K, alpha_free, nullptr, baseline, n_knots, dummy.empty() ? nullptr : dummy.data(), s)) return -1;
  return static_cast<int>(s.nparam());
} catch (...) { return -9; }

int sc_directcif_default_knots(int n, const double* time, const int* cause, int k, int df, double* out_knots, int* n_knots) try {
  if (n <= 0 || !time || !cause || !out_knots || !n_knots || k < 1 || df < 1) return -1;
  const std::vector<double> kn = direct_default_knots(n, time, cause, k, df);
  *n_knots = static_cast<int>(kn.size());
  for (std::size_t j = 0; j < kn.size(); ++j) out_knots[j] = kn[j];
  return 0;
} catch (...) { return -9; }

const char* sc_directcif_base_param_name(int baseline, int j) {
  static const char* nm[BASE_COUNT][3] = {{"rho", "log_tau", ""}, {"rho", "log_tau", "zeta"}, {"log_lambda", "log_kappa", ""},
    {"logit_p", "log_lambda", "log_kappa"}, {"logit_p", "log_lambda", "log_kappa"}, {"logit_p", "mu", "log_sigma"},
    {"log_b", "c", "logit_p"}, {"gamma", "gamma", "gamma"}};
  if (baseline < 0 || baseline >= BASE_COUNT || j < 0) return "";
  return baseline == BASE_SPLINE ? "gamma" : (j < 3 ? nm[baseline][j] : "");
}

int sc_directcif_nparam2(int p, int K, const int* alpha_free, const int* baseline, const int* n_knots, int nv, const int* vuse) try {
  if (K < 1 || nv < 0 || (nv > 0 && !vuse)) return -1;
  const int P0 = sc_directcif_nparam(p, K, alpha_free, baseline, n_knots);
  if (P0 < 0 || nv == 0) return P0;
  DirectSpec s;
  std::vector<double> dummy;
  if (n_knots) { int tot = 0; for (int k = 0; k < K; ++k) tot += n_knots[k] > 0 ? n_knots[k] : 0; dummy.resize(tot); for (int j = 0; j < tot; ++j) dummy[j] = j; }
  if (make_spec(p, K, alpha_free, nullptr, baseline, n_knots, dummy.empty() ? nullptr : dummy.data(), s)) return -1;
  if (set_vspec(s, nv, vuse)) return -1;
  return static_cast<int>(s.nparam());
} catch (...) { return -9; }


// Direct parametric CIF model with every modifier (docs/PARAM_DIRECT_SIGNATURES.md sec. 4, ADR-027). estimation 0 (joint):
// the likelihood of Jeong & Fine (2006, 2007) with entry (Klein & Moeschberger 2003, sec. 3.5; extension, ADR-027), case
// weights, offsets per cause (ADR-026), covariates V of the baseline parameters (strata; time-varying effects of the spline
// baseline, Mozumder et al. 2018, eq. (21)), clusters (sandwich of Lin & Wei 1989). Without modifiers the fit is that of
// sc_directcif_fit (time2 null) or sc_directcif_fit_ic, bit for bit. estimation 1 (weighted) is step 6 of the note: -8.
// Arguments of the weighted estimator (cens_group ... grid) must be null or 0 for the joint model. var_analytic (weighted
// only) is NaN here; infl (n_cluster x P) receives U_c H^-1, cens_* and trunc_* are not written.
int sc_directcif_fit2(int n, int p, int K, int estimation, int interest,
                      const double* entry, const double* time, const double* time2, const int* cause, const double* X,
                      const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                      const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                      const double* knots, int constraint,
                      const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc,
                      const double* Z_trunc, int entry_weights, int grid,
                      const int* cluster, int n_cluster, const double* init, int max_iter, double tol,
                      double* theta, double* var_model, double* var_robust, double* var_analytic, double* infl,
                      double* cens_beta, double* cens_var, double* trunc_beta, double* trunc_var,
                      sc_fit_info* info, double* diag, int threads) try {
  if (threads < 1 || threads > 1024) return -1;
  if (estimation == 1)
    return directcif_fit2_weighted(n, p, K, interest, entry, time, time2, cause, X, weights, offset, nv, V, vuse, alpha_free,
                                   alpha_value, baseline, n_knots, knots, constraint, cens_group, cens_model, p_cens, Z_cens,
                                   p_trunc, Z_trunc, entry_weights, grid, cluster, n_cluster, init, max_iter, tol, theta,
                                   var_model, var_robust, var_analytic, infl, cens_beta, cens_var, trunc_beta, trunc_var, info, diag, threads);
  (void)interest; (void)entry_weights; (void)grid; (void)cens_beta; (void)cens_var; (void)trunc_beta; (void)trunc_var;
  if (estimation != 0) return -1;
  if (cens_group || cens_model != 0 || p_cens != 0 || Z_cens || p_trunc != 0 || Z_trunc) return -1;
  DirectSpec s;
  if (!theta) return -1;
  std::vector<double> mid;
  const double* tst = time;
  int ne = 0;
  if (int rc = joint_inputs(n, p, K, entry, time, time2, cause, X, weights, offset, nv, V, vuse, alpha_free, alpha_value, baseline,
                            n_knots, knots, cluster, n_cluster, s, mid, tst, ne))
    return rc;
  const int C = cluster ? n_cluster : n;
  const std::size_t P = s.nparam();
  DirectCentre dc(s, static_cast<std::size_t>(n), X, V);       // covariates far from zero (direct_centre.hpp)
  DirectCIFModel m(n, time, cause, dc.X(), s);
  m.set_threads(threads);
  if (time2) m.set_time2(time2);
  if (entry || weights || offset || nv > 0) m.set_modifiers(entry, weights, offset, nv > 0 ? dc.V() : nullptr);
  std::vector<double> st;
  if (init) { if (!finite_all(init, P)) return -2; st.assign(init, init + P); dc.to_centred(st); }
  const DirectFit f = direct_fit(m, n, tst, cause, init ? &st : nullptr, constraint != 0, max_iter, tol);
  export_fit(f.fit, P, ne, theta, var_model, info);
  const bool has_var = f.fit.var.n == P && !(f.fit.flags & FIT_NONFINITE);
  if (var_robust || infl) {
    std::vector<double> S(static_cast<std::size_t>(n) * P), U;
    m.scores(f.fit.beta, S.data());
    cluster_sandwich(n, P, S.data(), cluster, C, has_var ? f.fit.var.a.data() : nullptr, var_robust, U);
    if (infl)
      for (int c = 0; c < C; ++c)
        for (std::size_t a = 0; a < P; ++a) {
          double v = 0.0;
          if (has_var) for (std::size_t b = 0; b < P; ++b) v += U[static_cast<std::size_t>(c) * P + b] * f.fit.var.a[b * P + a];
          infl[static_cast<std::size_t>(c) * P + a] = has_var ? v : std::numeric_limits<double>::quiet_NaN();
        }
  }
  uncentre(dc, P, theta, has_var ? var_model : nullptr, has_var ? var_robust : nullptr, nullptr);
  if (infl && has_var) dc.rows(infl, static_cast<std::size_t>(C));
  if (var_analytic) for (std::size_t j = 0; j < P * P; ++j) var_analytic[j] = std::numeric_limits<double>::quiet_NaN();
  if (diag) {
    diag[0] = f.diag.n_exceed_range; diag[1] = f.diag.max_sum_range; diag[2] = f.diag.n_exceed_inf;
    diag[3] = f.diag.max_sum_inf; diag[4] = f.diag.first_crossing_time;
  }
  return 0;
} catch (...) { return -9; }

// Wald test of H0: theta[idx] = theta0 (survcore/score_test.hpp): Klein & Moeschberger (2003), sec. 8.5, eq. (8.5.1); var the
// model or the robust variance (Lin & Wei 1989, sec. 1). Jeong & Fine (2007), sec. 5, eq. (5.3), for alpha_k of a direct model.
int sc_wald_subset(int P, const double* theta, const double* var, int nq, const int* idx, const double* theta0,
                   double* stat, double* p_value) try {
  if (P <= 0 || nq <= 0 || nq > P || !theta || !var || !idx || !theta0 || !stat || !p_value) return -1;
  std::vector<std::size_t> q(static_cast<std::size_t>(nq));
  std::vector<char> seen(static_cast<std::size_t>(P), 0);
  for (int a = 0; a < nq; ++a) {
    if (idx[a] < 0 || idx[a] >= P || seen[idx[a]]) return -1;
    seen[idx[a]] = 1;
    q[a] = static_cast<std::size_t>(idx[a]);
  }
  double s = 0.0;
  if (int rc = wald_subset(static_cast<std::size_t>(P), theta, var, q, theta0, s)) return rc;
  *stat = s;
  *p_value = sc_chisq_upper(s, static_cast<double>(nq));
  return 0;
} catch (...) { return -9; }

// Score test of H0: theta[idx] = their values in theta, for the joint likelihood of sc_directcif_fit2 (estimation 0; data and
// modifiers as there, spec of the full model). theta: the restricted estimate written in the parameters of the full model.
// robust 0: model-based, Klein & Moeschberger (2003), sec. 8.5, eq. (8.5.3); 1: robust form of Lin & Wei (1989), sec. 1, with
// the scores summed within clusters (cluster null: each subject its own cluster; extension, project rule 10(c), ADR-031).
// Jeong & Fine (2007), sec. 5: score tests of the link parameter alpha_k. loglik receives the log-likelihood at theta.
int sc_directcif_score_test(int n, int p, int K, const double* entry, const double* time, const double* time2, const int* cause,
                            const double* X, const double* weights, const double* offset, int nv, const double* V,
                            const int* vuse, const int* alpha_free, const double* alpha_value, const int* baseline,
                            const int* n_knots, const double* knots, const double* theta, int nq, const int* idx, int robust,
                            const int* cluster, int n_cluster, double* loglik, double* stat, double* p_value) try {
  if (!theta || !idx || !stat || !p_value || (robust != 0 && robust != 1)) return -1;
  DirectSpec s;
  std::vector<double> mid;
  const double* tst = time;
  int ne = 0;
  if (int rc = joint_inputs(n, p, K, entry, time, time2, cause, X, weights, offset, nv, V, vuse, alpha_free, alpha_value, baseline,
                            n_knots, knots, cluster, n_cluster, s, mid, tst, ne))
    return rc;
  const std::size_t P = s.nparam();
  if (nq <= 0 || static_cast<std::size_t>(nq) >= P) return -1;
  std::vector<std::size_t> q(static_cast<std::size_t>(nq));
  std::vector<char> seen(P, 0);
  for (int a = 0; a < nq; ++a) {
    if (idx[a] < 0 || static_cast<std::size_t>(idx[a]) >= P || seen[idx[a]]) return -1;
    seen[idx[a]] = 1;
    q[a] = static_cast<std::size_t>(idx[a]);
  }
  if (!finite_all(theta, P)) return -2;
  std::vector<double> th(theta, theta + P);
  // tests of link parameters are the same for every origin of the covariates: evaluated with centred covariates (direct_centre.hpp)
  bool links = true;
  for (std::size_t a : q) { bool l = false; for (int k = 0; k < K; ++k) l = l || (s.alpha_free[k] && a == s.offset(k) + s.nbase(k)); links = links && l; }
  std::unique_ptr<DirectCentre> dc;
  if (links) {
    dc.reset(new DirectCentre(s, static_cast<std::size_t>(n), X, nv > 0 ? V : nullptr));
    dc->to_centred(th);
    X = dc->X();
    if (nv > 0) V = dc->V();
  }
  DirectCIFModel m(n, time, cause, X, s);
  if (time2) m.set_time2(time2);
  if (entry || weights || offset || nv > 0) m.set_modifiers(entry, weights, offset, nv > 0 ? V : nullptr);
  Eval ev;
  m.eval(th, ev, true);
  if (loglik) *loglik = ev.ll;
  if (!std::isfinite(ev.ll)) return -5;
  std::vector<double> U;
  if (robust) {
    std::vector<double> S(static_cast<std::size_t>(n) * P);
    m.scores(th, S.data());
    cluster_sandwich(n, P, S.data(), cluster, cluster ? n_cluster : n, nullptr, nullptr, U);
  }
  double st = 0.0;
  if (int rc = score_subset(P, ev.g, ev.H, q, robust != 0, robust ? U.data() : nullptr, cluster ? n_cluster : n, st)) return rc;
  *stat = st;
  *p_value = sc_chisq_upper(st, static_cast<double>(nq));
  return 0;
} catch (...) { return -9; }

// Score process over time of the joint likelihood of sc_directcif_fit2 (estimation 0; no interval censoring), cumulative-residual
// check of Li, Scheike & Zhang (2015) sec. 2.1 extended to the parametric model (survcore/cum_resid.hpp, ADR-030). theta: the
// estimate. The process at time t is the score of the likelihood of the data administratively censored at t (subjects entering
// at or after t carry weight 0). Grid: the distinct event times of any cause with positive weight, all but the largest, thinned to
// at most max_grid (>= 2) quantile-spaced points; m returns its length (outputs sized max_grid). group: P codes (-1: none) in
// 0..G-1, with the supremum of the sum of the absolute standardised processes per group. Outputs: grid (m), obs (m x P), sd (P),
// sup (P), pval (P), sup_group (G), pval_group (G), sims (nkeep x m x P).
int sc_directcif_cumres_time(int n, int p, int K, const double* entry, const double* time, const int* cause, const double* X,
                             const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                             const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                             const double* knots, const double* theta, const int* cluster, int n_cluster, int max_grid,
                             const int* group, int G, int B, int multiplier, unsigned long long seed, int nkeep, int* m,
                             double* out_grid, double* out_obs, double* out_sd, double* out_sup, double* out_pval,
                             double* out_sup_group, double* out_pval_group, double* out_sims, double* out_var) try {
  if (!theta || !m || !out_grid || !out_obs || !out_sd || !out_sup || !out_pval || max_grid < 2 || B < 0 || nkeep < 0 ||
      multiplier < 0 || multiplier > 2 || G < 0 || (G > 0 && (!group || !out_sup_group || !out_pval_group)) ||
      (nkeep > 0 && B > 0 && !out_sims))
    return -1;
  DirectSpec s;
  std::vector<double> mid;
  const double* tst = time;
  int ne = 0;
  if (int rc = joint_inputs(n, p, K, entry, time, nullptr, cause, X, weights, offset, nv, V, vuse, alpha_free, alpha_value, baseline,
                            n_knots, knots, cluster, n_cluster, s, mid, tst, ne))
    return rc;
  const std::size_t P = s.nparam(), N = static_cast<std::size_t>(n);
  if (!finite_all(theta, P)) return -2;
  for (std::size_t a = 0; a < P; ++a) if (group && group[a] >= G) return -1;
  std::vector<double> th(theta, theta + P);
  DirectCentre dc(s, N, X, nv > 0 ? V : nullptr);                                    // covariates far from zero (direct_centre.hpp)
  dc.to_centred(th);
  X = dc.X();
  if (nv > 0) V = dc.V();
  // information and scores of the fit
  DirectCIFModel m0(n, time, cause, X, s);
  if (entry || weights || offset || nv > 0) m0.set_modifiers(entry, weights, offset, nv > 0 ? V : nullptr);
  Eval ev;
  m0.eval(th, ev, true);
  if (!std::isfinite(ev.ll)) return -5;
  std::vector<double> S(N * P);
  m0.scores(th, S.data());
  // grid of event times
  std::vector<double> et;
  for (int i = 0; i < n; ++i) if (cause[i] > 0 && (!weights || weights[i] > 0.0)) et.push_back(time[i]);
  std::sort(et.begin(), et.end());
  et.erase(std::unique(et.begin(), et.end()), et.end());
  if (et.size() < 3) return -3;
  et.pop_back();
  std::vector<double> grid;
  if (et.size() <= static_cast<std::size_t>(max_grid)) grid = et;
  else for (int g = 0; g < max_grid; ++g) grid.push_back(et[static_cast<std::size_t>(std::llround(static_cast<double>(g) * static_cast<double>(et.size() - 1) / (max_grid - 1)))]);
  std::vector<double> tt(N), ww(N);
  std::vector<int> cc(N);
  // a subject whose follow-up has ended keeps its score and information at the later times (the grid is increasing)
  std::vector<char> over(N, 0);
  std::vector<double> Aover(N * P);
  Mat Jover(P);
  auto at = [&](double t, std::vector<double>& A, std::vector<double>& Aiid, Mat& J) -> bool {
    (void)Aiid;
    for (std::size_t i = 0; i < N; ++i) {
      const bool inside = time[i] <= t;
      tt[i] = inside ? time[i] : t;
      cc[i] = inside ? cause[i] : 0;
      const double w0 = weights ? weights[i] : 1.0;
      ww[i] = (entry && entry[i] >= t) ? 0.0 : w0;
      if (ww[i] == 0.0) { tt[i] = inside ? time[i] : t; }
    }
    DirectCIFModel mt(n, tt.data(), cc.data(), X, s);
    mt.set_modifiers(entry, ww.data(), offset, nv > 0 ? V : nullptr);
    // one pass: the score of each subject and the information (the sum of the subject informations), no second evaluation
    Eval e;
    J = Mat(P);
    for (std::size_t i = 0; i < N; ++i) {
      if (over[i]) { for (std::size_t a = 0; a < P; ++a) A[i * P + a] = Aover[i * P + a]; continue; }
      mt.eval_range(th, e, true, i, i + 1);
      if (!std::isfinite(e.ll)) return false;
      const bool ends = time[i] <= t;
      Mat& to = ends ? Jover : J;
      for (std::size_t a = 0; a < P; ++a) {
        A[i * P + a] = e.g[a];
        if (ends) Aover[i * P + a] = e.g[a];
        for (std::size_t b = 0; b < P; ++b) to(a, b) += e.H(a, b);
      }
      over[i] = ends;
    }
    for (std::size_t a = 0; a < P * P; ++a) J.a[a] += Jover.a[a];
    return true;
  };
  CumresTime r;
  std::vector<double> back = th;
  dc.from_centred(back);
  const int rc = cumres_time(N, P, grid, at, S, ev.H, cluster, cluster ? n_cluster : n, group, G, B, multiplier, seed, nkeep, r, effect_flags(s), dc.any() ? &dc.jacobian() : nullptr);
  if (rc) return rc;
  *m = static_cast<int>(grid.size());
  std::copy(grid.begin(), grid.end(), out_grid);
  std::copy(r.obs.begin(), r.obs.end(), out_obs);
  std::copy(r.sd.begin(), r.sd.end(), out_sd);
  std::copy(r.sup.begin(), r.sup.end(), out_sup);
  std::copy(r.pval.begin(), r.pval.end(), out_pval);
  for (int h = 0; h < G; ++h) { out_sup_group[h] = r.sup_group[static_cast<std::size_t>(h)]; out_pval_group[h] = r.pval_group[static_cast<std::size_t>(h)]; }
  if (out_var) std::copy(r.var.begin(), r.var.end(), out_var);
  if (out_sims && !r.sims.empty()) std::copy(r.sims.begin(), r.sims.end(), out_sims);
  return 0;
} catch (...) { return -9; }

// Cumulative residuals of the joint likelihood over a covariate (xtype 0, column xcol), over the linear predictor of the cause
// (xtype 1) and, with omnibus = 1, over time as well (survcore/cum_resid.hpp, ADR-030; Li, Scheike & Zhang 2015 sec. 2.2-2.3).
// kcause: cause 1..K whose counting-process residual N_k(t) - integral of h_k is cumulated. Time grid (omnibus only): the distinct
// event times of the cause, thinned to at most max_grid_t points, the last time included; without omnibus the process is at the end
// of each subject's follow-up (mt = 1, grid_t = +infinity). Covariate grid: the distinct values among subjects with positive
// weight, thinned to at most max_grid_z. Outputs (sized max_grid_t + 1, max_grid_z): mt, mz, grid_t, grid_z, obs (mt x mz), sup, pval,
// sims (nkeep x mt x mz). -3: fewer than 3 distinct event times of the cause or fewer than 3 distinct covariate values; -4: the
// information is not positive definite; -5: the hazard of the cause is not defined (fitted incidences add to 1 or more).
int sc_directcif_cumres_resid(int n, int p, int K, const double* entry, const double* time, const int* cause, const double* X,
                              const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                              const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                              const double* knots, const double* theta, const int* cluster, int n_cluster, int kcause, int xtype,
                              int xcol, int omnibus, int max_grid_t, int max_grid_z, int B, int multiplier, unsigned long long seed,
                              int nkeep, int* mt_out, int* mz_out, double* out_grid_t, double* out_grid_z, double* out_obs,
                              double* out_sup, double* out_pval, double* out_sims, double* out_var) try {
  if (!theta || !mt_out || !mz_out || !out_grid_t || !out_grid_z || !out_obs || !out_sup || !out_pval || max_grid_t < 2 ||
      max_grid_z < 2 || B < 0 || nkeep < 0 || multiplier < 0 || multiplier > 2 || kcause < 1 || kcause > K || (xtype != 0 && xtype != 1) ||
      (xtype == 0 && (xcol < 0 || xcol >= p)) || (omnibus != 0 && omnibus != 1) || (nkeep > 0 && B > 0 && !out_sims))
    return -1;
  DirectSpec s;
  std::vector<double> mid;
  const double* tst = time;
  int ne = 0;
  if (int rc = joint_inputs(n, p, K, entry, time, nullptr, cause, X, weights, offset, nv, V, vuse, alpha_free, alpha_value, baseline,
                            n_knots, knots, cluster, n_cluster, s, mid, tst, ne))
    return rc;
  const std::size_t P = s.nparam(), N = static_cast<std::size_t>(n);
  const int k = kcause - 1;
  if (!finite_all(theta, P)) return -2;
  std::vector<double> th(theta, theta + P);
  const double* X0 = X;                                                              // the covariates as given
  DirectCentre dc(s, N, X, nv > 0 ? V : nullptr);                                    // covariates far from zero (direct_centre.hpp)
  dc.to_centred(th);
  X = dc.X();
  if (nv > 0) V = dc.V();
  DirectCIFModel m0(n, time, cause, X, s);
  if (entry || weights || offset || nv > 0) m0.set_modifiers(entry, weights, offset, nv > 0 ? V : nullptr);
  Eval ev;
  m0.eval(th, ev, true);
  if (!std::isfinite(ev.ll)) return -5;
  std::vector<double> S(N * P);
  m0.scores(th, S.data());
  // ordering variable x_i
  std::vector<double> xv(N);
  const std::size_t bpos = s.offset(k) + s.nbase(k) + (s.alpha_free[k] ? 1 : 0);
  // the linear predictor of the centred covariates orders the subjects; the constant gives it back in the units of the fit
  double shift = 0.0;
  if (dc.any()) for (int j = 0; j < p; ++j) shift += X0[j] * theta[bpos + static_cast<std::size_t>(j)] - X[j] * th[bpos + static_cast<std::size_t>(j)];
  for (std::size_t i = 0; i < N; ++i) {
    if (xtype == 0) xv[i] = X0[i * static_cast<std::size_t>(p) + static_cast<std::size_t>(xcol)];
    else {
      double e = offset ? offset[i * static_cast<std::size_t>(K) + static_cast<std::size_t>(k)] : 0.0;
      for (int j = 0; j < p; ++j) e += X[i * static_cast<std::size_t>(p) + static_cast<std::size_t>(j)] * th[bpos + static_cast<std::size_t>(j)];
      xv[i] = e + shift;
    }
    if (!std::isfinite(xv[i])) return -2;
  }
  auto thin = [](std::vector<double> v, int mx) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    if (v.size() <= static_cast<std::size_t>(mx)) return v;
    std::vector<double> g;
    for (int j = 0; j < mx; ++j) g.push_back(v[static_cast<std::size_t>(std::llround(static_cast<double>(j) * static_cast<double>(v.size() - 1) / (mx - 1)))]);
    return g;
  };
  std::vector<double> zs;
  for (std::size_t i = 0; i < N; ++i) if (!weights || weights[i] > 0.0) zs.push_back(xv[i]);
  std::vector<double> zgrid = thin(zs, max_grid_z);
  if (zgrid.size() < 3) return -3;
  std::vector<double> tgrid;
  if (omnibus) {
    std::vector<double> et;
    for (int i = 0; i < n; ++i) if (cause[i] == kcause && (!weights || weights[i] > 0.0)) et.push_back(time[i]);
    tgrid = thin(et, max_grid_t);
    if (tgrid.size() < 3) return -3;
    double tmax = 0.0;
    for (int i = 0; i < n; ++i) if (!weights || weights[i] > 0.0) tmax = std::max(tmax, time[i]);
    if (tgrid.back() < tmax) tgrid.push_back(tmax);
  } else {
    int nev = 0;
    for (int i = 0; i < n; ++i) if (cause[i] == kcause && (!weights || weights[i] > 0.0)) ++nev;
    if (nev < 3) return -3;
    tgrid.push_back(std::numeric_limits<double>::infinity());
  }
  const std::size_t mt = tgrid.size();
  // q_i(t_a) = w_i {N_ik(t_a) - Lambda_ik(t_a)} and its gradient, Lambda_ik the integral of the hazard of cause k from entry
  std::vector<double> q(N * mt, 0.0), dq(N * mt * P, 0.0), gp(P);
  for (std::size_t i = 0; i < N; ++i) {
    const double w = weights ? weights[i] : 1.0;
    if (!(w > 0.0)) continue;
    const double e = entry ? entry[i] : 0.0;
    double cum = 0.0;
    std::vector<double> cg(P, 0.0);
    double prev = e;
    for (std::size_t a = 0; a < mt; ++a) {
      const double hi = std::min(time[i], tgrid[a]);
      if (hi > prev) {
        double v;
        if (!m0.cause_hazard_integral(th, i, k, prev, hi, v, gp.data())) return -5;
        cum += v;
        for (std::size_t j = 0; j < P; ++j) cg[j] += gp[j];
        prev = hi;
      }
      const double nk = (cause[i] == kcause && time[i] <= tgrid[a]) ? 1.0 : 0.0;
      q[i * mt + a] = w * (nk - cum);
      for (std::size_t j = 0; j < P; ++j) dq[(i * mt + a) * P + j] = -w * cg[j];
    }
  }
  CumresResid r;
  const int rc = cumres_resid(N, P, mt, zgrid, xv, q, dq, S, ev.H, cluster, cluster ? n_cluster : n, B, multiplier, seed, nkeep, r);
  if (rc) return rc;
  *mt_out = static_cast<int>(mt);
  *mz_out = static_cast<int>(zgrid.size());
  std::copy(tgrid.begin(), tgrid.end(), out_grid_t);
  std::copy(zgrid.begin(), zgrid.end(), out_grid_z);
  std::copy(r.obs.begin(), r.obs.end(), out_obs);
  *out_sup = r.sup;
  *out_pval = r.pval;
  if (out_var) std::copy(r.var.begin(), r.var.end(), out_var);
  if (out_sims && !r.sims.empty()) std::copy(r.sims.begin(), r.sims.end(), out_sims);
  return 0;
} catch (...) { return -9; }


// Score process over time of the weighted estimator (type "time"): arguments of the model as sc_directcif_fit2 (estimation 1, K = 1,
// exact weights), theta the estimate, outputs as sc_directcif_cumres_time. The grid is the distinct event times of the cause of
// interest with positive weight, all but the largest, thinned to at most max_grid points; the computation of the terms of the
// estimated weights is done in blocks of times (memory).
int sc_directcif_cumres_time_w(int n, int p, int K, int interest, const double* entry, const double* time, const int* cause,
                               const double* X, const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                               const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                               const double* knots, const int* cens_group, int cens_model, int p_cens, const double* Z_cens,
                               int p_trunc, const double* Z_trunc, int entry_weights, int max_iter, double tol, const double* theta,
                               const int* cluster, int n_cluster, int max_grid, const int* group, int G, int B, int multiplier,
                               unsigned long long seed, int nkeep, int* mgrid, double* out_grid, double* out_obs, double* out_sd,
                               double* out_sup, double* out_pval, double* out_sup_group, double* out_pval_group, double* out_sims,
                               double* out_var) try {
  if (!mgrid || !out_grid || !out_obs || !out_sd || !out_sup || !out_pval || max_grid < 2 || B < 0 || nkeep < 0 || multiplier < 0 ||
      multiplier > 2 || G < 0 || (G > 0 && (!group || !out_sup_group || !out_pval_group)) || (nkeep > 0 && B > 0 && !out_sims))
    return -1;
  if (cluster) {
    if (n_cluster < 1) return -1;
    for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -1;
  }
  if (n < 1 || p < 1 || K != 1 || !X || !theta || nv < 0 || (nv > 0 && (!V || !vuse))) return -1;
  DirectSpec sp;
  if (make_spec(p, K, alpha_free, alpha_value, baseline, n_knots, knots, sp) || (nv > 0 && set_vspec(sp, nv, vuse))) return -1;
  DirectCentre dc(sp, static_cast<std::size_t>(n), X, nv > 0 ? V : nullptr);         // covariates far from zero (direct_centre.hpp)
  std::vector<double> thc(theta, theta + sp.nparam());
  if (!finite_all(theta, sp.nparam())) return -2;
  dc.to_centred(thc);
  X = dc.X();
  if (nv > 0) V = dc.V();
  theta = thc.data();
  WCtx c;
  if (int rc = wc_context(n, p, K, interest, entry, time, cause, X, weights, offset, nv, V, vuse, alpha_free, alpha_value, baseline,
                          n_knots, knots, cens_group, cens_model, p_cens, Z_cens, p_trunc, Z_trunc, entry_weights, max_iter, tol, theta, c))
    return rc;
  const std::size_t P = c.P, N = c.N;
  for (std::size_t a = 0; a < P; ++a) if (group && group[a] >= G) return -1;
  std::vector<double> et;
  for (int i = 0; i < n; ++i) if (cause[i] == interest && (!weights || weights[i] > 0.0)) et.push_back(time[i]);
  std::sort(et.begin(), et.end());
  et.erase(std::unique(et.begin(), et.end()), et.end());
  if (et.size() < 3) return -3;
  et.pop_back();
  const std::vector<double> grid = wc_thin(et, max_grid);
  const std::size_t mt = grid.size();
  // scores and information of the likelihood accumulated to every grid time, one pass over the subjects
  std::vector<double> A(mt * N * P, 0.0);
  std::vector<Mat> J(mt, Mat(P));
  const bool pathok = c.m->wc_paths(c.th, grid, true, [&](std::size_t i, std::size_t a, const Eval& L, const Eval* xe) {
    double* r = &A[(a * N + i) * P];
    for (std::size_t j = 0; j < P; ++j) r[j] = L.g[j] + (xe ? xe->g[j] : 0.0);
    for (std::size_t j = 0; j < P * P; ++j) J[a].a[j] -= L.H.a[j] + (xe ? xe->H.a[j] : 0.0);   // add_terms accumulates the Hessian of the log-likelihood; J is its negative
    return std::isfinite(L.ll);
  });
  if (!pathok) return -5;
  for (std::size_t a = 0; a < mt; ++a)                // Eval keeps the lower triangle of the information
    for (std::size_t r = 0; r < P; ++r) for (std::size_t q = r + 1; q < P; ++q) J[a](r, q) = J[a](q, r);
  // effect of each subject on the estimated weights: psi[a][k][.] (blocks of times)
  std::vector<double> psi(mt * N * P, 0.0);
  {
    const std::size_t blk = std::max<std::size_t>(1, 240 / P);
    std::vector<std::size_t> ord(N), npos(1, N);
    for (std::size_t i = 0; i < N; ++i) ord[i] = i;
    for (std::size_t a0 = 0; a0 < mt; a0 += blk) {
      const std::size_t a1 = std::min(mt, a0 + blk), nb = a1 - a0;
      const std::vector<double> tg(grid.begin() + static_cast<std::ptrdiff_t>(a0), grid.begin() + static_cast<std::ptrdiff_t>(a1));
      std::vector<double> own(N * nb * P);
      for (std::size_t i = 0; i < N; ++i) for (std::size_t a = 0; a < nb; ++a) for (std::size_t j = 0; j < P; ++j) own[(i * nb + a) * P + j] = A[((a0 + a) * N + i) * P + j];
      const bool ok = c.m->wc_weight_terms(c.th, tg, P, own, ord, npos, [&](std::size_t, const std::vector<double>& E) {
        for (std::size_t k = 0; k < N; ++k) for (std::size_t a = 0; a < nb; ++a) for (std::size_t j = 0; j < P; ++j) psi[((a0 + a) * N + k) * P + j] = E[(k * nb + a) * P + j];
        return true;
      });
      if (!ok) return -5;
    }
  }
  std::size_t cur = 0;
  CumresTime r;
  std::vector<double> back = c.th;
  dc.from_centred(back);
  auto at = [&](double, std::vector<double>& Aout, std::vector<double>& Aiid, Mat& Jout) -> bool {
    const std::size_t a = cur++;
    for (std::size_t i = 0; i < N * P; ++i) Aout[i] = A[a * N * P + i];
    Aiid.resize(N * P);
    for (std::size_t i = 0; i < N * P; ++i) Aiid[i] = A[a * N * P + i] + psi[a * N * P + i];
    Jout = J[a];
    return true;
  };
  const int rc = cumres_time(N, P, grid, at, c.S, c.ev.H, cluster, cluster ? n_cluster : n, group, G, B, multiplier, seed, nkeep, r, effect_flags(sp), dc.any() ? &dc.jacobian() : nullptr);
  if (rc) return rc;
  *mgrid = static_cast<int>(mt);
  std::copy(grid.begin(), grid.end(), out_grid);
  std::copy(r.obs.begin(), r.obs.end(), out_obs);
  std::copy(r.sd.begin(), r.sd.end(), out_sd);
  std::copy(r.sup.begin(), r.sup.end(), out_sup);
  std::copy(r.pval.begin(), r.pval.end(), out_pval);
  for (int h = 0; h < G; ++h) { out_sup_group[h] = r.sup_group[static_cast<std::size_t>(h)]; out_pval_group[h] = r.pval_group[static_cast<std::size_t>(h)]; }
  if (out_var) std::copy(r.var.begin(), r.var.end(), out_var);
  if (out_sims && !r.sims.empty()) std::copy(r.sims.begin(), r.sims.end(), out_sims);
  return 0;
} catch (...) { return -9; }

// Cumulative residuals of the weighted estimator over a covariate (xtype 0, column xcol), over the linear predictor (xtype 1) and,
// with omnibus = 1, over time as well; arguments of the model and outputs as sc_directcif_cumres_time_w and sc_directcif_cumres_resid.
int sc_directcif_cumres_resid_w(int n, int p, int K, int interest, const double* entry, const double* time, const int* cause,
                                const double* X, const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                                const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                                const double* knots, const int* cens_group, int cens_model, int p_cens, const double* Z_cens,
                                int p_trunc, const double* Z_trunc, int entry_weights, int max_iter, double tol, const double* theta,
                                const int* cluster, int n_cluster, int xtype, int xcol, int omnibus, int max_grid_t, int max_grid_z,
                                int B, int multiplier, unsigned long long seed, int nkeep, int* mt_out, int* mz_out,
                                double* out_grid_t, double* out_grid_z, double* out_obs, double* out_sup, double* out_pval,
                                double* out_sims, double* out_var) try {
  if (!mt_out || !mz_out || !out_grid_t || !out_grid_z || !out_obs || !out_sup || !out_pval || max_grid_t < 2 || max_grid_z < 2 ||
      B < 0 || nkeep < 0 || multiplier < 0 || multiplier > 2 || (xtype != 0 && xtype != 1) || (xtype == 0 && (xcol < 0 || xcol >= p)) ||
      (omnibus != 0 && omnibus != 1) || (nkeep > 0 && B > 0 && !out_sims))
    return -1;
  if (cluster) {
    if (n_cluster < 1) return -1;
    for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -1;
  }
  if (n < 1 || p < 1 || K != 1 || !X || !theta || nv < 0 || (nv > 0 && (!V || !vuse))) return -1;
  DirectSpec sp;
  if (make_spec(p, K, alpha_free, alpha_value, baseline, n_knots, knots, sp) || (nv > 0 && set_vspec(sp, nv, vuse))) return -1;
  DirectCentre dc(sp, static_cast<std::size_t>(n), X, nv > 0 ? V : nullptr);         // covariates far from zero (direct_centre.hpp)
  std::vector<double> thc(theta, theta + sp.nparam());
  if (!finite_all(theta, sp.nparam())) return -2;
  dc.to_centred(thc);
  const double* X0 = X;                                                              // the covariates as given
  const double* theta0 = theta;
  X = dc.X();
  if (nv > 0) V = dc.V();
  theta = thc.data();
  WCtx c;
  if (int rc = wc_context(n, p, K, interest, entry, time, cause, X, weights, offset, nv, V, vuse, alpha_free, alpha_value, baseline,
                          n_knots, knots, cens_group, cens_model, p_cens, Z_cens, p_trunc, Z_trunc, entry_weights, max_iter, tol, theta, c))
    return rc;
  const std::size_t P = c.P, N = c.N;
  std::vector<double> xv(N);
  const std::size_t bpos = c.wb.s.offset(0) + c.wb.s.nbase(0) + (c.wb.s.alpha_free[0] ? 1 : 0);
  double shift = 0.0;                                      // see sc_directcif_cumres_resid
  if (dc.any()) for (int j = 0; j < p; ++j) shift += X0[j] * theta0[bpos + static_cast<std::size_t>(j)] - X[j] * c.th[bpos + static_cast<std::size_t>(j)];
  for (std::size_t i = 0; i < N; ++i) {
    if (xtype == 0) xv[i] = X0[i * static_cast<std::size_t>(p) + static_cast<std::size_t>(xcol)];
    else {
      double e = offset ? offset[i] : 0.0;
      for (int j = 0; j < p; ++j) e += X[i * static_cast<std::size_t>(p) + static_cast<std::size_t>(j)] * c.th[bpos + static_cast<std::size_t>(j)];
      xv[i] = e + shift;
    }
    if (!std::isfinite(xv[i])) return -2;
  }
  std::vector<double> zs;
  for (std::size_t i = 0; i < N; ++i) if (!weights || weights[i] > 0.0) zs.push_back(xv[i]);
  const std::vector<double> zgrid = wc_thin(zs, max_grid_z);
  if (zgrid.size() < 3) return -3;
  std::vector<double> tgrid;
  if (omnibus) {
    std::vector<double> et;
    for (int i = 0; i < n; ++i) if (cause[i] == interest && (!weights || weights[i] > 0.0)) et.push_back(time[i]);
    tgrid = wc_thin(et, max_grid_t);
    if (tgrid.size() < 3) return -3;
    double tmax = 0.0;
    for (int i = 0; i < n; ++i) if (!weights || weights[i] > 0.0) tmax = std::max(tmax, time[i]);
    if (tgrid.back() < tmax) tgrid.push_back(tmax);
  } else {
    int nev = 0;
    for (int i = 0; i < n; ++i) if (cause[i] == interest && (!weights || weights[i] > 0.0)) ++nev;
    if (nev < 3) return -3;
    tgrid.push_back(std::numeric_limits<double>::infinity());
  }
  const std::size_t mt = tgrid.size();
  std::vector<double> q(N * mt, 0.0), dq(N * mt * P, 0.0);
  const bool pathok = c.m->wc_paths(c.th, tgrid, false, [&](std::size_t i, std::size_t a, const Eval& L, const Eval*) {
    const double v = c.m->wc_weight(i);
    const bool ev = cause[i] == interest && time[i] <= tgrid[a];
    q[i * mt + a] = (ev ? v : 0.0) + L.ll;
    for (std::size_t j = 0; j < P; ++j) dq[(i * mt + a) * P + j] = L.g[j];
    return std::isfinite(L.ll);
  });
  if (!pathok) return -5;
  const std::function<bool(const std::vector<std::size_t>&, const std::vector<std::size_t>&,
                           const std::function<bool(std::size_t, const std::vector<double>&)>&)>
      extra = [&](const std::vector<std::size_t>& ord, const std::vector<std::size_t>& npos,
                  const std::function<bool(std::size_t, const std::vector<double>&)>& sink) {
        return c.m->wc_weight_terms(c.th, tgrid, 1, q, ord, npos, sink);
      };
  CumresResid r;
  const int rc = cumres_resid(N, P, mt, zgrid, xv, q, dq, c.S, c.ev.H, cluster, cluster ? n_cluster : n, B, multiplier, seed, nkeep, r, &extra);
  if (rc) return rc;
  *mt_out = static_cast<int>(mt);
  *mz_out = static_cast<int>(zgrid.size());
  std::copy(tgrid.begin(), tgrid.end(), out_grid_t);
  std::copy(zgrid.begin(), zgrid.end(), out_grid_z);
  std::copy(r.obs.begin(), r.obs.end(), out_obs);
  *out_sup = r.sup;
  *out_pval = r.pval;
  if (out_var) std::copy(r.var.begin(), r.var.end(), out_var);
  if (out_sims && !r.sims.empty()) std::copy(r.sims.begin(), r.sims.end(), out_sims);
  return 0;
} catch (...) { return -9; }

int sc_directcif_fit(int n, int p, int K, const double* time, const int* cause, const double* X,
                     const int* alpha_free, const double* alpha_value, const int* baseline,
                     const int* n_knots, const double* knots, int constraint,
                     const double* init, int max_iter, double tol,
                     double* theta, double* var, sc_fit_info* info, double* diag) try {
  return sc_directcif_fit2(n, p, K, 0, 0, nullptr, time, nullptr, cause, X, nullptr, nullptr, 0, nullptr, nullptr,
                           alpha_free, alpha_value, baseline, n_knots, knots, constraint, nullptr, 0, 0, nullptr, 0, nullptr, 0, 0,
                           nullptr, 0, init, max_iter, tol, theta, var, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                           info, diag, survcore::kDirectThreads);
} catch (...) { return -9; }

int sc_directcif_fit_ic(int n, int p, int K, const double* time, const double* time2, const int* cause, const double* X,
                        const int* alpha_free, const double* alpha_value, const int* baseline,
                        const int* n_knots, const double* knots, int constraint,
                        const double* init, int max_iter, double tol,
                        double* theta, double* var, sc_fit_info* info, double* diag) try {
  if (!time2) return -1;
  return sc_directcif_fit2(n, p, K, 0, 0, nullptr, time, time2, cause, X, nullptr, nullptr, 0, nullptr, nullptr,
                           alpha_free, alpha_value, baseline, n_knots, knots, constraint, nullptr, 0, 0, nullptr, 0, nullptr, 0, 0,
                           nullptr, 0, init, max_iter, tol, theta, var, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                           info, diag, survcore::kDirectThreads);
} catch (...) { return -9; }

int sc_directcif_eval_ic(int n, int p, int K, const double* time, const double* time2, const int* cause, const double* X,
                         const int* alpha_free, const double* alpha_value, const int* baseline,
                         const int* n_knots, const double* knots, const double* theta,
                         double* loglik, double* grad, double* info_matrix) try {
  DirectSpec s;
  if (int rc = make_spec(p, K, alpha_free, alpha_value, baseline, n_knots, knots, s)) return rc;
  if (!time || !time2 || !cause || !theta) return -1;
  DirectCIFModel m(n, time, cause, X, s);
  m.set_time2(time2);
  Eval ev;
  m.eval(std::vector<double>(theta, theta + s.nparam()), ev, true);
  export_eval(ev, s.nparam(), loglik, grad, info_matrix);
  return 0;
} catch (...) { return -9; }

int sc_directcif_eval(int n, int p, int K, const double* time, const int* cause, const double* X,
                      const int* alpha_free, const double* alpha_value, const int* baseline,
                      const int* n_knots, const double* knots, const double* theta,
                      double* loglik, double* grad, double* info_matrix) try {
  DirectSpec s;
  if (int rc = make_spec(p, K, alpha_free, alpha_value, baseline, n_knots, knots, s)) return rc;
  if (int rc = check_direct(n, p, K, time, cause, X, &s); rc != 0 && rc != -3) return rc;
  if (!cause || !theta) return -1;
  DirectCIFModel m(n, time, cause, X, s);
  Eval ev;
  m.eval(std::vector<double>(theta, theta + s.nparam()), ev, true);
  export_eval(ev, s.nparam(), loglik, grad, info_matrix);
  return 0;
} catch (...) { return -9; }

// CIF of cause k for a fit of sc_directcif_fit2: offset_new (n_new x K) and Vnew (n_new x nv) may be null (0). average 0:
// out n_new x nt; average 1: out nt, the mean over the rows (delta-method SE of the mean). SE by the delta method in all
// parameters, zeta included.
int sc_directcif_predict2(int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline,
                          const int* n_knots, const double* knots, int nv, const int* vuse,
                          const double* theta, const double* var, int k, int n_new, const double* Xnew,
                          const double* offset_new, const double* Vnew, int nt, const double* times, int average,
                          double* out_cif, double* out_se) try {
  DirectSpec s;
  if (int rc = make_spec(p, K, alpha_free, alpha_value, baseline, n_knots, knots, s)) return rc;
  if (nv < 0 || (nv > 0 && (!vuse || !Vnew))) return -1;
  if (nv > 0 && set_vspec(s, nv, vuse)) return -1;
  if (!theta || !times || !out_cif || n_new <= 0 || nt <= 0 || k < 1 || k > K || (p > 0 && !Xnew)) return -1;
  if (average != 0 && average != 1) return -1;
  if (out_se && !var) return -1;
  const std::size_t P = s.nparam();
  std::vector<double> dummy_t(1, 0.0); std::vector<int> dummy_c(1, 0);
  DirectCIFModel m(0, dummy_t.data(), dummy_c.data(), Xnew, s);
  const std::vector<double> th(theta, theta + P);
  std::vector<double> g, gs(average ? P : 0);
  auto se_of = [&](const std::vector<double>& gg) {
    double v = 0.0;
    for (std::size_t a = 0; a < P; ++a) { if (gg[a] == 0.0) continue; for (std::size_t b = 0; b < P; ++b) v += gg[a] * var[a * P + b] * gg[b]; }
    return v >= 0.0 ? std::sqrt(v) : std::numeric_limits<double>::quiet_NaN();
  };
  for (int t = 0; t < nt; ++t) {
    double Fs = 0.0;
    if (average) std::fill(gs.begin(), gs.end(), 0.0);
    for (int i = 0; i < n_new; ++i) {
      const std::size_t ii = static_cast<std::size_t>(i);
      const double off = offset_new ? offset_new[ii * K + (k - 1)] : 0.0;
      const double* vr = nv > 0 ? Vnew + ii * nv : nullptr;
      const double F = m.cif_grad(th, k - 1, Xnew + ii * p, times[t], g, off, vr);
      if (average) { Fs += F; for (std::size_t a = 0; a < P; ++a) gs[a] += g[a]; continue; }
      out_cif[ii * nt + t] = F;
      if (out_se) out_se[ii * nt + t] = se_of(g);
    }
    if (average) {
      Fs /= n_new;
      for (double& v : gs) v /= n_new;
      out_cif[t] = Fs;
      if (out_se) out_se[t] = se_of(gs);
    }
  }
  return 0;
} catch (...) { return -9; }

int sc_directcif_predict(int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline,
                         const int* n_knots, const double* knots,
                         const double* theta, const double* var, int k, int n_new, const double* Xnew,
                         int nt, const double* times, double* out_cif, double* out_se) try {
  return sc_directcif_predict2(p, K, alpha_free, alpha_value, baseline, n_knots, knots, 0, nullptr, theta, var, k, n_new, Xnew,
                               nullptr, nullptr, nt, times, 0, out_cif, out_se);
} catch (...) { return -9; }

int sc_brier(int n, const double* time, const int* cause, int interest, const double* pred, double t,
             double* brier, double* brier_null, double* ipa) try {
  if (int rc = check_pred(n, time, cause, pred)) return rc;
  const BrierResult r = brier_score(std::vector<double>(time, time + n), std::vector<int>(cause, cause + n), interest,
                                    std::vector<double>(pred, pred + n), t);
  if (brier) *brier = r.brier;
  if (brier_null) *brier_null = r.brier_null;
  if (ipa) *ipa = r.ipa;
  return 0;
} catch (...) { return -9; }

int sc_auc(int n, const double* time, const int* cause, int interest, const double* pred, double t, double* auc) try {
  if (int rc = check_pred(n, time, cause, pred)) return rc;
  if (!auc) return -1;
  *auc = auc_t(std::vector<double>(time, time + n), std::vector<int>(cause, cause + n), interest,
               std::vector<double>(pred, pred + n), t);
  return 0;
} catch (...) { return -9; }

int sc_calibration(int n, const double* time, const int* cause, int interest, const double* pred, double t,
                   int groups, double* out_mean_pred, double* out_observed, double* out_size, double* error, int* m, const double* cw) try {
  if (int rc = check_pred(n, time, cause, pred)) return rc;
  if (cw) { double sum = 0.0; for (int i = 0; i < n; ++i) { if (!(cw[i] >= 0.0) || !std::isfinite(cw[i])) return -2; sum += cw[i]; } if (!(sum > 0.0)) return -2; }
  const std::vector<double> cwv = cw ? std::vector<double>(cw, cw + n) : std::vector<double>();
  if (groups < 1 || !out_mean_pred || !out_observed || !m) return -1;
  const CalibrationResult r = calibration(std::vector<double>(time, time + n), std::vector<int>(cause, cause + n),
                                          interest, std::vector<double>(pred, pred + n), t, groups, cw ? &cwv : nullptr);
  *m = static_cast<int>(r.mean_pred.size());
  for (std::size_t g = 0; g < r.mean_pred.size(); ++g) {
    out_mean_pred[g] = r.mean_pred[g]; out_observed[g] = r.observed[g];
    if (out_size) out_size[g] = r.size[g];
  }
  if (error) *error = r.error;
  return 0;
} catch (...) { return -9; }

int sc_cv_folds(int n, int folds, unsigned long long seed, int* out_fold) try {
  if (n <= 0 || folds < 1 || !out_fold) return -1;
  const std::vector<int> f = cv_folds(n, folds, seed);
  for (int i = 0; i < n; ++i) out_fold[i] = f[i];
  return 0;
} catch (...) { return -9; }

}  // extern "C"

// ---- sc_fg_fit, sc_fg_fit_baseline (ADR-012, plan R4) --------------------------------------------------------------
// With delayed entry the estimator is that of the expanded counting-process data (sc_fg_expand_ext) and the weighted Cox model, computed on the
// subjects themselves (finegray_entry.hpp); without entry by the scan of finegray_scan.hpp (weights, strata, cluster, offset, censoring groups). The
// variance that includes the estimation of the weights (var_analytic, infl; R6) and the covariate-dependent censoring model
// (cens_model 1, ADR-013) is built without entry. The Kawaguchi scan of sc_finegray stays the fast path without entry (R5).
namespace {
int check_fg_args(int n, int p, const double* entry, const double* time, const int* status, int cause, const double* X,
                  const double* weights, const double* offset, const int* strata, const int* cens_group, int cens_model,
                  int p_cens, const double* Z_cens, int p_trunc, const double* Z_trunc, int entry_weights) {
  if (n <= 0 || p < 0 || !time || !status || (p > 0 && !X) || cause < 1 || cens_model < 0 || cens_model > 1 ||
      entry_weights < 0 || entry_weights > 1) return -1;
  if (cens_model == 0 ? (p_cens != 0 || Z_cens) : (p_cens < 1 || !Z_cens)) return -1;
  if (p_trunc < 0 || ((p_trunc > 0) != (Z_trunc != nullptr))) return -1;
  if (p_trunc > 0 && (cens_model == 0 || !entry)) return -1;             // the entry law depends on covariates only with entry and a censoring model
  if (int rc = check_common(n, p, time, X)) return rc;
  const std::size_t N = static_cast<std::size_t>(n);
  if (cens_model == 1 && !finite_all(Z_cens, N * static_cast<std::size_t>(p_cens))) return -2;
  if (p_trunc > 0 && !finite_all(Z_trunc, N * static_cast<std::size_t>(p_trunc))) return -2;
  if (entry) {
    if (!finite_all(entry, N)) return -2;
    for (int i = 0; i < n; ++i) if (entry[i] < 0 || entry[i] >= time[i]) return -2;
  }
  if (weights && !nonneg_all(weights, N)) return -2;
  if (offset && !finite_all(offset, N)) return -2;
  for (int i = 0; i < n; ++i) {
    if (status[i] < 0) return -2;
    if (strata && strata[i] < 0) return -2;
    if (cens_group && cens_group[i] < 0) return -2;
  }
  return 0;
}

// var_analytic and infl from the rows D (n x p, already multiplied by the inverse information): sums over clusters
void fg_cluster_var(std::size_t n, std::size_t p, const std::vector<double>& D, const int* cluster, int n_cluster, double* var_analytic,
                    double* infl) {
  const std::size_t nc = cluster ? static_cast<std::size_t>(n_cluster) : n;
  std::vector<double> S(nc * p, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t c = cluster ? static_cast<std::size_t>(cluster[i]) : i;
    for (std::size_t j = 0; j < p; ++j) S[c * p + j] += D[i * p + j];
  }
  if (infl) for (std::size_t k = 0; k < nc * p; ++k) infl[k] = S[k];
  if (var_analytic) sum_outer(nc, p, S.data(), var_analytic);
}
void fg_nan(std::size_t p, std::size_t nc, double* var_analytic, double* infl) {
  const double q = std::numeric_limits<double>::quiet_NaN();
  if (var_analytic) for (std::size_t k = 0; k < p * p; ++k) var_analytic[k] = q;
  if (infl) for (std::size_t k = 0; k < nc * p; ++k) infl[k] = q;
}
}  // namespace

extern "C" {
// Source: Fine & Gray (1999), JASA 94:496-509 (the subdistribution score with censoring weights); delayed entry: Geskus (2011)
// or Zhang, Zhang & Fine (2011) weights (see fg_expand_ext); var_model = inverse information of the weighted partial
// likelihood, var_robust = Lin & Wei (1989) sandwich of the score residuals summed over the clusters
// (the weights are treated as known); case weights, strata, cluster, offset and censoring groups are extensions.
int sc_fg_fit(int n, int p, const double* entry, const double* time, const int* status, int cause,
              const double* X, const double* weights, const double* offset, const int* strata,
              const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc, const double* Z_trunc,
              int entry_weights, const int* cluster, int n_cluster, int max_iter, double tol, double* beta, double* var_model,
              double* var_robust, double* var_analytic, double* infl, double* cens_beta, double* cens_var,
              double* trunc_beta, double* trunc_var, double* trunc_weight, sc_fit_info* info) try {
  if (!beta || max_iter < 1 || !(tol > 0.0) || n_cluster < 0 || (cluster && n_cluster < 1)) return -1;
  if (int rc = check_fg_args(n, p, entry, time, status, cause, X, weights, offset, strata, cens_group, cens_model, p_cens, Z_cens,
                             p_trunc, Z_trunc, entry_weights))
    return rc;
  if (cluster) for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -2;
  if (cens_model == 1) {
    // Cox model for the censoring time (ADR-013): dense weights r_ij, see fg_cens_cox.hpp.
    if (entry) {
      // Delayed entry (plan R8 step 2): Cox models for the censoring time and, in reversed time, for the entry time; case
      // weights 1 / H(Y | z); dense, see fg_cov_entry.hpp. Model strata and censoring groups: reserved.
      if (strata || cens_group) return -8;
      const std::size_t P = static_cast<std::size_t>(p), N = static_cast<std::size_t>(n), PC = static_cast<std::size_t>(p_cens),
                        PT = static_cast<std::size_t>(p_trunc);
      const ColumnScale cs = condition_columns(N, P, X), cz = centre_columns(N, PC, Z_cens);
      ColumnScale ct;
      if (PT > 0) ct = centre_columns(N, PT, Z_trunc);
      FineGrayCovEntry mdl(N, P, PC, PT, time, status, entry, cs.data(X), cz.data(Z_cens), PT > 0 ? ct.data(Z_trunc) : nullptr, cause,
                           weights, offset, max_iter, tol);
      if (mdl.error()) return mdl.error();
      FitResult r = newton_fit(mdl, std::vector<double>(P, 0.0), max_iter, tol);
      flag_monotone(r, n, p, cs.data(X));
      std::vector<double> V(P * P);
      export_fit(r, P, static_cast<int>(mdl.n_events()), beta, V.data(), info);
      coef_from_scaled(cs, 0, beta);
      if (var_model) { for (std::size_t j = 0; j < P * P; ++j) var_model[j] = V[j]; var_from_scaled(cs, 0, P, var_model); }
      if (cens_beta) {
        for (std::size_t a = 0; a < PC; ++a) cens_beta[a] = mdl.cens().beta()[a];
        coef_from_scaled(cz, 0, cens_beta);
      }
      if (cens_var) {
        for (std::size_t a = 0; a < PC; ++a) for (std::size_t b = 0; b < PC; ++b) cens_var[a * PC + b] = mdl.cens().var()(a, b);
        var_from_scaled(cz, 0, PC, cens_var);
      }
      if (trunc_beta && PT > 0) {
        for (std::size_t a = 0; a < PT; ++a) trunc_beta[a] = mdl.trunc().beta()[a];
        coef_from_scaled(ct, 0, trunc_beta);
      }
      if (trunc_var && PT > 0) {
        for (std::size_t a = 0; a < PT; ++a) for (std::size_t b = 0; b < PT; ++b) trunc_var[a * PT + b] = mdl.trunc().var()(a, b);
        var_from_scaled(ct, 0, PT, trunc_var);
      }
      if (trunc_weight) for (std::size_t i = 0; i < N; ++i) trunc_weight[i] = mdl.entry_weight()[i];
      const std::size_t nc = cluster ? static_cast<std::size_t>(n_cluster) : N;
      if (var_robust || var_analytic || infl) {
        if (r.var.n == P) {
          std::vector<double> res;
          mdl.score_residuals(r.beta, res);                                  // dU / d(case weight) of every subject
          if (var_robust) {
            survcore::sandwich(N, P, res.data(), cluster, static_cast<std::size_t>(n_cluster), V.data(), var_robust);
            var_from_scaled(cs, 0, P, var_robust);
          }
          if (var_analytic || infl) {
            std::vector<double> D(N * P, 0.0);
            for (std::size_t i = 0; i < N; ++i)
              for (std::size_t a = 0; a < P; ++a) {
                double t = 0.0;
                for (std::size_t b = 0; b < P; ++b) t += r.var(a, b) * res[i * P + b];
                D[i * P + a] = t;
              }
            rows_from_scaled(cs, N, P, D);
            fg_cluster_var(N, P, D, cluster, n_cluster, var_analytic, infl);
          }
        } else {
          if (var_robust) for (std::size_t j = 0; j < P * P; ++j) var_robust[j] = std::numeric_limits<double>::quiet_NaN();
          fg_nan(P, nc, var_analytic, infl);
        }
      }
      return 0;
    }
    const std::size_t P = static_cast<std::size_t>(p), N = static_cast<std::size_t>(n), PC = static_cast<std::size_t>(p_cens);
    const ColumnScale cs = condition_columns(N, P, X), cz = centre_columns(N, PC, Z_cens);
    const double* Xs = cs.data(X);
    const double* Zs = cz.data(Z_cens);
    CensCoxFit cf = fit_censoring_cox(N, PC, time, status, Zs, weights, cens_group, max_iter, tol);
    if (cf.fit.var.n != PC || (cf.fit.flags & (FIT_NONFINITE | FIT_INFO_NOT_PD | FIT_MAX_ITER))) return -4;
    FineGrayCensCox mdl(N, P, PC, time, status, Xs, Zs, cause, weights, offset, strata, cens_group, cf.fit.beta);
    if (mdl.n_events() == 0) return -3;
    FitResult r = newton_fit(mdl, std::vector<double>(P, 0.0), max_iter, tol);
    flag_monotone(r, n, p, Xs);
    std::vector<double> V(P * P);
    export_fit(r, P, static_cast<int>(mdl.n_events()), beta, V.data(), info);
    coef_from_scaled(cs, 0, beta);
    if (var_model) { for (std::size_t j = 0; j < P * P; ++j) var_model[j] = V[j]; var_from_scaled(cs, 0, P, var_model); }
    if (cens_beta) {
      for (std::size_t a = 0; a < PC; ++a) cens_beta[a] = cf.fit.beta[a];
      coef_from_scaled(cz, 0, cens_beta);
    }
    if (cens_var) {
      for (std::size_t a = 0; a < PC; ++a) for (std::size_t b = 0; b < PC; ++b) cens_var[a * PC + b] = cf.fit.var(a, b);
      var_from_scaled(cz, 0, PC, cens_var);
    }
    const std::size_t nc = cluster ? static_cast<std::size_t>(n_cluster) : N;
    if (var_robust || var_analytic || infl) {
      if (r.var.n == P) {
        std::vector<double> res;
        mdl.score_residuals(r.beta, &cf.infl, res);                          // eta_i + psi_i
        if (var_robust) {
          survcore::sandwich(N, P, res.data(), cluster, static_cast<std::size_t>(n_cluster), V.data(), var_robust);
          var_from_scaled(cs, 0, P, var_robust);
        }
        if (var_analytic || infl) {
          std::vector<double> D(N * P, 0.0);
          for (std::size_t i = 0; i < N; ++i)
            for (std::size_t a = 0; a < P; ++a) {
              double t = 0.0;
              for (std::size_t b = 0; b < P; ++b) t += r.var(a, b) * res[i * P + b];
              D[i * P + a] = t;
            }
          rows_from_scaled(cs, N, P, D);
          fg_cluster_var(N, P, D, cluster, n_cluster, var_analytic, infl);
        }
      } else {
        if (var_robust) for (std::size_t j = 0; j < P * P; ++j) var_robust[j] = std::numeric_limits<double>::quiet_NaN();
        fg_nan(P, nc, var_analytic, infl);
      }
    }
    return 0;
  }
  if (!entry) {
    // No delayed entry (plan R5): the forward-backward scan of finegray_scan.hpp, no expanded data. var_robust is the Fine & Gray
    // (1999) sandwich WITH the correction for the estimation of the censoring distribution of each group (psi_i), summed over
    // clusters; with delayed entry (below) it treats the weights as known; var_analytic does not.
    const std::size_t P = static_cast<std::size_t>(p), N = static_cast<std::size_t>(n);
    const ColumnScale cs = condition_columns(N, P, X);
    const double* Xs = cs.data(X);
    FineGrayScan sc(N, P, time, status, Xs, cause, weights, offset, strata, cens_group);
    if (sc.n_events() == 0) return -3;
    FitResult r = newton_fit(sc, std::vector<double>(P, 0.0), max_iter, tol);
    flag_monotone(r, n, p, Xs);
    std::vector<double> V(P * P);
    export_fit(r, P, static_cast<int>(sc.n_events()), beta, V.data(), info);
    coef_from_scaled(cs, 0, beta);
    if (var_model) { for (std::size_t j = 0; j < P * P; ++j) var_model[j] = V[j]; var_from_scaled(cs, 0, P, var_model); }
    if (var_robust) {
      if (r.var.n == P) {
        std::vector<double> res;
        sc.score_residuals(r.beta, true, res);
        survcore::sandwich(N, P, res.data(), cluster, static_cast<std::size_t>(n_cluster), V.data(), var_robust);
      } else {
        for (std::size_t j = 0; j < P * P; ++j) var_robust[j] = std::numeric_limits<double>::quiet_NaN();
      }
      var_from_scaled(cs, 0, P, var_robust);
    }
    if (var_analytic || infl) {                                       // without entry: the Fine-Gray sandwich (R5), rows D_i = V (eta_i + psi_i)
      if (r.var.n == P) {
        std::vector<double> res, D(N * P, 0.0);
        sc.score_residuals(r.beta, true, res);
        for (std::size_t i = 0; i < N; ++i)
          for (std::size_t a = 0; a < P; ++a) {
            double t = 0.0;
            for (std::size_t b = 0; b < P; ++b) t += r.var(a, b) * res[i * P + b];
            D[i * P + a] = t;                                // back to the units of X
          }
        rows_from_scaled(cs, N, P, D);
        fg_cluster_var(N, P, D, cluster, n_cluster, var_analytic, infl);
      } else {
        fg_nan(P, cluster ? static_cast<std::size_t>(n_cluster) : N, var_analytic, infl);
      }
    }
    return 0;
  }
  const std::size_t P = static_cast<std::size_t>(p);
  const ColumnScale cs = condition_columns(static_cast<std::size_t>(n), P, X);
  FineGrayEntryScan sc(static_cast<std::size_t>(n), P, entry, time, status, cs.data(X), cause, weights, offset, strata, cens_group, entry_weights == 1 ? 1 : 0);
  if (sc.n_events() == 0) return -3;
  FitResult r = newton_fit(sc, std::vector<double>(P, 0.0), max_iter, tol);
  flag_monotone(r, n, p, cs.data(X));
  std::vector<double> V(P * P), b(P, 0.0);
  export_fit(r, P, static_cast<int>(sc.n_events()), b.data(), V.data(), info);
  if (var_robust && r.var.n == P) {
    std::vector<double> U;
    sc.score_residuals(r.beta, U);
    survcore::sandwich(static_cast<std::size_t>(n), P, U.data(), cluster, static_cast<std::size_t>(n_cluster), V.data(), var_robust);
    var_from_scaled(cs, 0, P, var_robust);
  }
  coef_from_scaled(cs, 0, b.data());
  var_from_scaled(cs, 0, P, V.data());
  for (std::size_t j = 0; j < P; ++j) beta[j] = b[j];
  if (var_model) for (std::size_t j = 0; j < P * P; ++j) var_model[j] = V[j];
  if (var_robust) {
    bool finite = true;
    for (double v : V) finite = finite && std::isfinite(v);
    if (!finite) { for (std::size_t j = 0; j < P * P; ++j) var_robust[j] = V[j]; fg_nan(P, cluster ? static_cast<std::size_t>(n_cluster) : static_cast<std::size_t>(n), var_analytic, infl); return 0; }
  }
  if (var_analytic || infl) {                                          // exact infinitesimal jackknife of the case weights (R6, fg_ij.hpp)
    bool finite = true;
    for (double x : V) finite = finite && std::isfinite(x);
    const std::size_t N = static_cast<std::size_t>(n);
    if (!finite) { fg_nan(P, cluster ? static_cast<std::size_t>(n_cluster) : N, var_analytic, infl); return 0; }
    std::size_t ng = 1;
    if (cens_group) { ng = 0; for (int i = 0; i < n; ++i) ng = std::max(ng, static_cast<std::size_t>(cens_group[i]) + 1); }
    std::vector<double> D;
    survcore::fg_ij_influence(N, P, entry, time, status, cause, X, weights, offset, strata, cens_group, ng, entry_weights == 1 ? 1 : 0,
                              std::vector<double>(b.begin(), b.end()), V.data(), D);
    fg_cluster_var(N, P, D, cluster, n_cluster, var_analytic, infl);
  }
  return 0;
} catch (...) { return -9; }

int sc_fg_fit_baseline(int n, int p, const double* entry, const double* time, const int* status, int cause,
                       const double* X, const double* weights, const double* offset, const int* strata,
                       const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc, const double* Z_trunc,
                       int entry_weights, const double* beta, const double* zref, double* out_time, double* out_cumhaz, int* out_strata,
                       int* m) try {
  if (!beta || !out_time || !out_cumhaz || !m) return -1;
  if (int rc = check_fg_args(n, p, entry, time, status, cause, X, weights, offset, strata, cens_group, cens_model, p_cens, Z_cens,
                             p_trunc, Z_trunc, entry_weights))
    return rc;
  if (!finite_all(beta, static_cast<std::size_t>(p))) return -2;
  if (cens_model == 1) {                                                 // the censoring model is re-fitted (ADR-013)
    if (entry) {                                                         // plan R8 step 2: covariate-dependent entry law
      if (strata || cens_group) return -8;
      const std::size_t P = static_cast<std::size_t>(p), N = static_cast<std::size_t>(n), PC = static_cast<std::size_t>(p_cens),
                        PT = static_cast<std::size_t>(p_trunc);
      const ColumnScale cs = scale_columns(N, P, X), cz = centre_columns(N, PC, Z_cens);
      ColumnScale ct;
      if (PT > 0) ct = centre_columns(N, PT, Z_trunc);
      FineGrayCovEntry mdl(N, P, PC, PT, time, status, entry, cs.data(X), cz.data(Z_cens), PT > 0 ? ct.data(Z_trunc) : nullptr, cause,
                           weights, offset, 100, 1e-12);
      if (mdl.error()) return mdl.error();
      std::vector<double> bs(beta, beta + p), zs;
      for (std::size_t j = 0; j < P; ++j) bs[j] *= cs.s[j];
      if (zref) { zs.assign(zref, zref + p); for (std::size_t j = 0; j < P; ++j) zs[j] /= cs.s[j]; }
      std::vector<double> t, h;
      mdl.baseline(bs, zref ? zs.data() : nullptr, t, h);
      if (static_cast<int>(h.size()) > n) return -9;
      for (std::size_t j = 0; j < h.size(); ++j) { out_time[j] = t[j]; out_cumhaz[j] = h[j]; if (out_strata) out_strata[j] = 0; }
      *m = static_cast<int>(h.size());
      return 0;
    }
    const std::size_t P = static_cast<std::size_t>(p), N = static_cast<std::size_t>(n), PC = static_cast<std::size_t>(p_cens);
    const ColumnScale cs = scale_columns(N, P, X), cz = centre_columns(N, PC, Z_cens);
    const double* Zs = cz.data(Z_cens);
    CensCoxFit cf = fit_censoring_cox(N, PC, time, status, Zs, weights, cens_group, 100, 1e-12);
    if (cf.fit.var.n != PC || (cf.fit.flags & (FIT_NONFINITE | FIT_INFO_NOT_PD | FIT_MAX_ITER))) return -4;
    FineGrayCensCox mdl(N, P, PC, time, status, cs.data(X), Zs, cause, weights, offset, strata, cens_group, cf.fit.beta);
    if (mdl.n_events() == 0) return -3;
    std::vector<double> bs(beta, beta + p), zs;
    for (std::size_t j = 0; j < P; ++j) bs[j] *= cs.s[j];                // the scaled problem
    if (zref) { zs.assign(zref, zref + p); for (std::size_t j = 0; j < P; ++j) zs[j] /= cs.s[j]; }
    std::vector<int> s;
    std::vector<double> t, h;
    mdl.baseline(bs, zref ? zs.data() : nullptr, s, t, h);
    if (static_cast<int>(h.size()) > n) return -9;
    for (std::size_t j = 0; j < h.size(); ++j) { out_time[j] = t[j]; out_cumhaz[j] = h[j]; if (out_strata) out_strata[j] = s[j]; }
    *m = static_cast<int>(h.size());
    return 0;
  }
  if (!entry) {                                                          // plan R5: the scan (same numbers as the expanded fit)
    FineGrayScan sc(static_cast<std::size_t>(n), static_cast<std::size_t>(p), time, status, X, cause, weights, offset, strata, cens_group);
    if (sc.n_events() == 0) return -3;
    std::vector<int> s;
    std::vector<double> t, h;
    sc.baseline(std::vector<double>(beta, beta + p), zref, s, t, h);
    if (static_cast<int>(h.size()) > n) return -9;
    for (std::size_t j = 0; j < h.size(); ++j) { out_time[j] = t[j]; out_cumhaz[j] = h[j]; if (out_strata) out_strata[j] = s[j]; }
    *m = static_cast<int>(h.size());
    return 0;
  }
  FineGrayEntryScan sc(static_cast<std::size_t>(n), static_cast<std::size_t>(p), entry, time, status, X, cause, weights, offset, strata, cens_group,
                       entry_weights == 1 ? 1 : 0);
  if (sc.n_events() == 0) return -3;
  std::vector<int> s;
  std::vector<double> t, h;
  sc.baseline(std::vector<double>(beta, beta + p), zref, s, t, h);
  if (static_cast<int>(h.size()) > n) return -9;
  for (std::size_t j = 0; j < h.size(); ++j) { out_time[j] = t[j]; out_cumhaz[j] = h[j]; if (out_strata) out_strata[j] = s[j]; }
  *m = static_cast<int>(h.size());
  return 0;
} catch (...) { return -9; }

namespace {
// Refit of the model on centred covariates, the influence Db (clusters x p) of the case weights on the coefficients and the pieces of the
// influence of the baseline (bp.report: only the cumulative values at these times are needed). 0 or a negative code.
int fg_influence_parts(int n, int p, const double* entry, const double* time, const int* status, int cause, const double* X,
                       const double* weights, const double* offset, const int* strata, const int* cens_group, int cens_model, int p_cens,
                       const double* Z_cens, int p_trunc, const double* Z_trunc, int entry_weights, const int* cluster, int n_cluster,
                       int max_iter, double tol, double* beta, double* zref, std::vector<double>& Db, BaselineParts& bp, int nthreads) {
  const std::size_t N = static_cast<std::size_t>(n), P = static_cast<std::size_t>(p), NC = cluster ? static_cast<std::size_t>(n_cluster) : N;
  std::vector<double> Xc(std::max<std::size_t>(N * P, 1));                     // room for one value: an offset alone has p = 0
  for (std::size_t j = 0; j < P; ++j) {
    double s = 0.0;
    for (std::size_t i = 0; i < N; ++i) s += X[i * P + j];
    zref[j] = s / static_cast<double>(N);
    for (std::size_t i = 0; i < N; ++i) Xc[i * P + j] = X[i * P + j] - zref[j];
  }
  std::vector<double> V(std::max<std::size_t>(P * P, 1));
  Db.assign(NC * P, 0.0);
  if (int rc = sc_fg_fit(n, p, entry, time, status, cause, Xc.data(), weights, offset, strata, cens_group, cens_model, p_cens,
                         Z_cens, p_trunc, Z_trunc, entry_weights, cluster, n_cluster, max_iter, tol, beta, V.data(), nullptr,
                         nullptr, Db.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr))
    return rc;
  if (!finite_all(Db.data(), NC * P) || !finite_all(beta, P)) return -4;
  std::vector<double> b(beta, beta + p);
  if (cens_model == 1) {
    const ColumnScale cs = scale_columns(N, P, Xc.data()), cz = centre_columns(N, static_cast<std::size_t>(p_cens), Z_cens);
    for (std::size_t j = 0; j < P; ++j) b[j] *= cs.s[j];
    if (entry) {
      ColumnScale ct;
      if (p_trunc > 0) ct = centre_columns(N, static_cast<std::size_t>(p_trunc), Z_trunc);
      FineGrayCovEntry mdl(N, P, static_cast<std::size_t>(p_cens), static_cast<std::size_t>(p_trunc), time, status, entry,
                           cs.data(Xc.data()), cz.data(Z_cens), p_trunc > 0 ? ct.data(Z_trunc) : nullptr, cause, weights, offset,
                           max_iter, tol);
      if (mdl.error()) return mdl.error();
      mdl.baseline_influence(b, bp);
    } else {
      const double* Zs = cz.data(Z_cens);
      CensCoxFit cf = fit_censoring_cox(N, static_cast<std::size_t>(p_cens), time, status, Zs, weights, cens_group, max_iter, tol);
      if (cf.fit.var.n != static_cast<std::size_t>(p_cens)) return -4;
      FineGrayCensCox mdl(N, P, static_cast<std::size_t>(p_cens), time, status, cs.data(Xc.data()), Zs, cause, weights, offset,
                          strata, cens_group, cf.fit.beta);
      mdl.baseline_influence(b, cf.infl, bp);
    }
    for (std::size_t j = 0; j < bp.time.size(); ++j)
      for (std::size_t a = 0; a < P; ++a) bp.E[j * P + a] *= cs.s[a];       // means of the unscaled covariates
  } else {
    std::size_t ng = 1;
    if (cens_group) { ng = 0; for (int i = 0; i < n; ++i) ng = std::max(ng, static_cast<std::size_t>(cens_group[i]) + 1); }
    std::vector<double> D;
    survcore::fg_ij_influence(N, P, entry, time, status, cause, Xc.data(), weights, offset, strata, cens_group, ng,
                              entry ? (entry_weights == 1 ? 1 : 0) : 1, b, V.data(), D, nullptr, nullptr, &bp, nthreads);
    // without delayed entry the sandwich of sc_fg_fit is asymptotic: the exact derivative is used, as for the baseline
    if (!entry) fg_cluster_var(N, P, D, cluster, n_cluster, nullptr, Db.data());
  }
  return 0;
}
// The increments of the influence of the cumulative baseline, summed over the clusters: C x R, row-major (columns of bp).
std::vector<double> fg_influence_cumhaz(std::size_t N, std::size_t P, std::size_t NC, const int* cluster, const std::vector<double>& Db,
                                        const BaselineParts& bp) {
  const std::size_t M = bp.time.size(), R = bp.R;
  std::vector<double> G(NC * R, 0.0), lE(R * P, 0.0);
  for (std::size_t i = 0; i < N; ++i) {
    const std::size_t c = cluster ? static_cast<std::size_t>(cluster[i]) : i;
    for (std::size_t j = 0; j < R; ++j) G[c * R + j] += bp.dH[i * R + j];
  }
  for (std::size_t j = 0; j < M; ++j)
    if (bp.col[j] >= 0) for (std::size_t a = 0; a < P; ++a) lE[static_cast<std::size_t>(bp.col[j]) * P + a] += bp.dl[j] * bp.E[j * P + a];
  for (std::size_t c = 0; c < NC; ++c) {
    double run = 0.0;
    for (std::size_t j = 0; j < R; ++j) {
      if (j == 0 || bp.stratum[bp.last[j]] != bp.stratum[bp.last[j - 1]]) run = 0.0;
      double v = G[c * R + j];
      for (std::size_t a = 0; a < P; ++a) v -= lE[j * P + a] * Db[c * P + a];
      run += v;
      G[c * R + j] = run;
    }
  }
  return G;
}
std::vector<double> fg_cumhaz(const BaselineParts& bp) {
  std::vector<double> H(bp.time.size());
  for (std::size_t j = 0; j < H.size(); ++j) H[j] = (j == 0 || bp.stratum[j] != bp.stratum[j - 1] ? 0.0 : H[j - 1]) + bp.dl[j];
  return H;
}
}  // namespace

// ---- sc_fg_baseline_influence (ADR-036) -----------------------------------------------------------------------------
// Influence of every case weight on the coefficients and on the cumulative baseline subdistribution hazard of sc_fg_fit:
// Zhang, Zhang & Fine (2011), Appendix C, and Fine & Gray (1999), Section 5, in the exact finite-sample form of the
// infinitesimal jackknife (fg_ij.hpp, fg_cens_cox.hpp, fg_cov_entry.hpp).
int sc_fg_baseline_influence(int n, int p, const double* entry, const double* time, const int* status, int cause,
                             const double* X, const double* weights, const double* offset, const int* strata,
                             const int* cens_group, int cens_model, int p_cens, const double* Z_cens, int p_trunc,
                             const double* Z_trunc, int entry_weights, const int* cluster, int n_cluster, int max_iter,
                             double tol, int* m, double* beta, double* zref, double* out_time, int* out_stratum,
                             double* out_cumhaz, double* infl_beta, double* infl_cumhaz, int nthreads) try {
  if (!m || max_iter < 1 || !(tol > 0.0) || n_cluster < 0 || (cluster && n_cluster < 1)) return -1;
  if (int rc = check_fg_args(n, p, entry, time, status, cause, X, weights, offset, strata, cens_group, cens_model, p_cens, Z_cens,
                             p_trunc, Z_trunc, entry_weights))
    return rc;
  if (cluster) for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -2;
  if (cens_model == 1 && entry && (strata || cens_group)) return -8;
  const std::size_t N = static_cast<std::size_t>(n), P = static_cast<std::size_t>(p);
  {                                                                        // number of event times over the strata
    std::vector<std::pair<int, double>> e;
    for (std::size_t i = 0; i < N; ++i)
      if (status[i] == cause && (!weights || weights[i] > 0.0)) e.push_back({strata ? strata[i] : 0, time[i]});
    if (e.empty()) return -3;
    std::sort(e.begin(), e.end());
    e.erase(std::unique(e.begin(), e.end()), e.end());
    *m = static_cast<int>(e.size());
  }
  if (!out_time) return 0;                                                 // size query
  if (!beta || !zref || !out_stratum || !out_cumhaz || !infl_beta || !infl_cumhaz) return -1;
  const std::size_t M = static_cast<std::size_t>(*m), NC = cluster ? static_cast<std::size_t>(n_cluster) : N;
  std::vector<double> Db;
  BaselineParts bp;
  if (int rc = fg_influence_parts(n, p, entry, time, status, cause, X, weights, offset, strata, cens_group, cens_model, p_cens, Z_cens,
                                  p_trunc, Z_trunc, entry_weights, cluster, n_cluster, max_iter, tol, beta, zref, Db, bp, nthreads))
    return rc;
  if (bp.time.size() != M) return -9;
  const std::vector<double> G = fg_influence_cumhaz(N, P, NC, cluster, Db, bp), H = fg_cumhaz(bp);
  std::copy(G.begin(), G.end(), infl_cumhaz);
  for (std::size_t j = 0; j < M; ++j) { out_time[j] = bp.time[j]; out_stratum[j] = bp.stratum[j]; out_cumhaz[j] = H[j]; }
  for (std::size_t k = 0; k < NC * P; ++k) infl_beta[k] = Db[k];
  return 0;
} catch (...) { return -9; }

// ---- sc_fg_cif_se --------------------------------------------------------------------------------------------------
// F1(t | x) = 1 - exp{-H0(t) exp(x'beta)} (Fine & Gray 1999, sec. 5) and its standard error by the infinitesimal jackknife: the influence
// (1 - F1) exp(x'beta) {dH0(t) + H0(t) x'dbeta} of every case weight (Zhang, Zhang & Fine 2011, Appendix C), as sc_cif_coherent (ADR-036), here
// only at the times asked for. The norm of dH0 + Db (H0 x) over the clusters is taken after a Householder reduction Db = QR (Golub & Van
// Loan 2013, sec. 5.2), so that a further row of newdata costs O(p^2) and not O(n p).
int sc_fg_cif_se(int n, int p, const double* entry, const double* time, const int* status, int cause, const double* X,
                 const double* weights, const double* offset, const int* strata, const int* cens_group, int cens_model, int p_cens,
                 const double* Z_cens, int p_trunc, const double* Z_trunc, int entry_weights, const int* cluster, int n_cluster,
                 int max_iter, double tol, int n_new, const double* Xnew, const double* offset_new, const int* strata_new, int nt,
                 const double* times, double* out_F, double* out_se, int nthreads) try {
  if (max_iter < 1 || !(tol > 0.0) || n_cluster < 0 || (cluster && n_cluster < 1) || n_new < 1 || (p > 0 && !Xnew) || nt < 1 || !times || !out_F || !out_se)
    return -1;
  if (int rc = check_fg_args(n, p, entry, time, status, cause, X, weights, offset, strata, cens_group, cens_model, p_cens, Z_cens,
                             p_trunc, Z_trunc, entry_weights))
    return rc;
  if (cluster) for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -2;
  if (cens_model == 1 && entry && (strata || cens_group)) return -8;
  const std::size_t N = static_cast<std::size_t>(n), P = static_cast<std::size_t>(p), NN = static_cast<std::size_t>(n_new), Nt = static_cast<std::size_t>(nt),
                    C = cluster ? static_cast<std::size_t>(n_cluster) : N;
  if (!finite_all(Xnew, NN * P) || (offset_new && !finite_all(offset_new, NN))) return -2;
  for (std::size_t j = 0; j < Nt; ++j) if (!(times[j] >= 0.0) || !std::isfinite(times[j])) return -2;
  if (strata_new) for (std::size_t i = 0; i < NN; ++i) if (strata_new[i] < 0) return -2;
  bool any = false;
  for (std::size_t i = 0; i < N; ++i) any = any || (status[i] == cause && (!weights || weights[i] > 0.0));
  if (!any) return -3;
  std::vector<double> beta(std::max<std::size_t>(P, 1)), zref(std::max<std::size_t>(P, 1)), Db;
  BaselineParts bp;
  bp.report.assign(times, times + Nt);
  if (int rc = fg_influence_parts(n, p, entry, time, status, cause, X, weights, offset, strata, cens_group, cens_model, p_cens, Z_cens,
                                  p_trunc, Z_trunc, entry_weights, cluster, n_cluster, max_iter, tol, beta.data(), zref.data(), Db, bp, nthreads))
    return rc;
  std::vector<double> G = fg_influence_cumhaz(N, P, C, cluster, Db, bp);
  const std::vector<double> H = fg_cumhaz(bp);
  if (!finite_all(G.data(), G.size()) || !finite_all(H.data(), H.size())) return -4;
  const std::size_t R = bp.R, K = std::min(P, C);
  for (std::size_t k = 0; k < K; ++k) {                                       // reflections applied to Db and to the columns of G
    double s = 0.0;
    for (std::size_t c = k; c < C; ++c) s += Db[c * P + k] * Db[c * P + k];
    if (!(s > 0.0)) continue;
    const double alpha = Db[k * P + k] > 0.0 ? -std::sqrt(s) : std::sqrt(s);
    std::vector<double> u(C - k);
    for (std::size_t c = k; c < C; ++c) u[c - k] = Db[c * P + k];
    u[0] -= alpha;
    const double h = s - alpha * Db[k * P + k];                               // u'u / 2
    auto reflect = [&](std::vector<double>& A, std::size_t q, std::size_t from) {
      std::vector<double> d(q, 0.0);
      for (std::size_t c = k; c < C; ++c) for (std::size_t a = from; a < q; ++a) d[a] += u[c - k] * A[c * q + a];
      for (std::size_t c = k; c < C; ++c) for (std::size_t a = from; a < q; ++a) A[c * q + a] -= u[c - k] / h * d[a];
    };
    reflect(Db, P, k);
    reflect(G, R, 0);
  }
  std::vector<double> rest(R, 0.0);                                          // squared length of dH0 outside the space of Db
  for (std::size_t c = K; c < C; ++c) for (std::size_t j = 0; j < R; ++j) rest[j] += G[c * R + j] * G[c * R + j];
  std::vector<double> xc(P);
  for (std::size_t i = 0; i < NN; ++i) {
    const int s = strata_new ? strata_new[i] : 0;
    double eta = offset_new ? offset_new[i] : 0.0;
    for (std::size_t a = 0; a < P; ++a) { xc[a] = Xnew[i * P + a] - zref[a]; eta += xc[a] * beta[a]; }
    const std::size_t lo = static_cast<std::size_t>(std::lower_bound(bp.stratum.begin(), bp.stratum.end(), s) - bp.stratum.begin());
    const std::size_t hi = static_cast<std::size_t>(std::upper_bound(bp.stratum.begin(), bp.stratum.end(), s) - bp.stratum.begin());
    for (std::size_t jt = 0; jt < Nt; ++jt) {
      const std::size_t e = static_cast<std::size_t>(std::upper_bound(bp.time.begin() + static_cast<std::ptrdiff_t>(lo), bp.time.begin() + static_cast<std::ptrdiff_t>(hi),
                                                                      times[jt]) - bp.time.begin());
      out_F[i * Nt + jt] = out_se[i * Nt + jt] = 0.0;
      if (e == lo) continue;                                                  // before the first event of the stratum
      const std::size_t col = static_cast<std::size_t>(bp.col[e - 1]);
      const double r = std::exp(eta), h0 = H[e - 1];
      double v = rest[col];
      for (std::size_t k = 0; k < K; ++k) {
        double d = G[k * R + col];
        for (std::size_t a = k; a < P; ++a) d += Db[k * P + a] * h0 * xc[a];
        v += d * d;
      }
      out_F[i * Nt + jt] = -std::expm1(-h0 * r);
      out_se[i * Nt + jt] = std::exp(-h0 * r) * r * std::sqrt(v);
    }
  }
  return 0;
} catch (...) { return -9; }

// ---- coherent cumulative incidences (ADR-036, cif_coherent.hpp) ----------------------------------------------------
int sc_cif_grid(int n_in, const double* times_in, double tau, int ng, double* out, int* m) try {
  if (n_in < 0 || (n_in > 0 && !times_in) || ng < 0 || !out || !m) return -1;
  if (!std::isfinite(tau) || !(tau > 0.0)) return -2;
  std::vector<double> g;
  for (int i = 0; i < n_in; ++i) {
    if (!std::isfinite(times_in[i])) return -2;
    if (times_in[i] >= 0.0 && times_in[i] <= tau) g.push_back(times_in[i]);
  }
  for (int i = 1; i <= ng; ++i) g.push_back(i == ng ? tau : tau * static_cast<double>(i) / static_cast<double>(ng));
  std::sort(g.begin(), g.end());
  g.erase(std::unique(g.begin(), g.end()), g.end());
  for (std::size_t i = 0; i < g.size(); ++i) out[i] = g[i];               // room for n_in + ng values
  *m = static_cast<int>(g.size());
  return 0;
} catch (...) { return -9; }

}  // extern "C"
namespace {
// interval lengths of a step function with the jumps at the increasing grid times, up to tau; a length of zero (a jump at
// tau) is replaced by a negligible one, so that the levels stay determined
std::vector<double> step_lengths(const std::vector<double>& g, double tau) {
  std::vector<double> w(g.size());
  for (std::size_t t = 0; t < g.size(); ++t) w[t] = std::max((t + 1 < g.size() ? g[t + 1] : tau) - g[t], 1e-12 * tau);
  return w;
}
}  // namespace
extern "C" {

int sc_cif_project(int n_new, int K, int T, const double* grid, double tau, const double* F, int nt, const double* times,
                   double* out_F, double* out_G, double* out_level, double* out_removed) try {
  if (n_new < 1 || K < 1 || T < 1 || !grid || !F || nt < 1 || !times || !out_F || !out_G || !out_level || !out_removed) return -1;
  if (!std::isfinite(tau) || !(tau > 0.0)) return -2;
  const std::size_t NN = static_cast<std::size_t>(n_new), NK = static_cast<std::size_t>(K), NT = static_cast<std::size_t>(T),
                    Nt = static_cast<std::size_t>(nt);
  for (std::size_t t = 0; t < NT; ++t)
    if (!(grid[t] >= 0.0) || !(grid[t] <= tau) || (t > 0 && !(grid[t] > grid[t - 1]))) return -2;
  for (std::size_t i = 0; i < NN * NK * NT; ++i) if (!(F[i] >= 0.0) || !(F[i] <= 1.0)) return -2;
  for (std::size_t j = 0; j < Nt; ++j) if (!(times[j] >= 0.0) || !(times[j] <= tau)) return -2;
  const std::vector<double> w = step_lengths(std::vector<double>(grid, grid + T), tau);
  std::vector<double> G(NK * NT), c(NK);
  for (std::size_t i = 0; i < NN; ++i) {
    const double* Fi = F + i * NK * NT;
    out_removed[i] = survcore::coherent::project(NK, NT, Fi, w.data(), G.data(), c.data());
    for (std::size_t k = 0; k < NK; ++k) {
      out_level[i * NK + k] = c[k];
      for (std::size_t j = 0; j < Nt; ++j) {
        const std::size_t g = static_cast<std::size_t>(std::upper_bound(grid, grid + T, times[j]) - grid);
        out_F[(i * NK + k) * Nt + j] = g ? Fi[k * NT + g - 1] : 0.0;
        out_G[(i * NK + k) * Nt + j] = g ? G[k * NT + g - 1] : 0.0;
      }
    }
  }
  return 0;
} catch (...) { return -9; }

int sc_cif_coherent(int K, int n_cl, const int* m, const int* p, const double* time, const int* stratum, const double* cumhaz,
                    const double* infl_cumhaz, const double* infl_beta, const double* beta, const double* zref, int n_new,
                    const double* Xnew, const double* offset_new, const int* strata_new, int nt, const double* times, double tau,
                    int B, unsigned long long seed, double gamma, double level, double* out_F, double* out_se, double* out_G,
                    double* out_G_lower, double* out_G_upper, double* out_level, double* out_removed, double* out_kappa,
                    int nthreads) try {
  if (K < 1 || n_cl < 1 || !m || !p || !time || !stratum || !cumhaz || !infl_cumhaz || !infl_beta || !beta || !zref || n_new < 1 ||
      !Xnew || nt < 1 || !times || B < 0 || B == 1 || !out_F || !out_se || !out_G || !out_level || !out_removed)
    return -1;
  if (B > 0 && (!out_G_lower || !out_G_upper || !out_kappa)) return -1;
  if (!std::isfinite(tau) || !(tau > 0.0)) return -2;
  if (B > 0 && (!(level > 0.0) || !(level < 1.0) || !(gamma < 1.0) || std::isnan(gamma))) return -2;
  const std::size_t NK = static_cast<std::size_t>(K), C = static_cast<std::size_t>(n_cl), NN = static_cast<std::size_t>(n_new),
                    Nt = static_cast<std::size_t>(nt), NB = static_cast<std::size_t>(B);
  std::vector<std::size_t> om(NK + 1, 0), op(NK + 1, 0);
  for (std::size_t k = 0; k < NK; ++k) {
    if (m[k] < 1 || p[k] < 0) return -1;
    om[k + 1] = om[k] + static_cast<std::size_t>(m[k]);
    op[k + 1] = op[k] + static_cast<std::size_t>(p[k]);
  }
  if (!finite_all(cumhaz, om[NK]) || !finite_all(infl_cumhaz, C * om[NK]) || !finite_all(infl_beta, C * op[NK]) ||
      !finite_all(beta, op[NK]) || !finite_all(zref, op[NK]) || !finite_all(Xnew, NN * op[NK]))
    return -2;
  if (offset_new && !finite_all(offset_new, NN * NK)) return -2;
  for (std::size_t j = 0; j < Nt; ++j) if (!(times[j] >= 0.0) || !(times[j] <= tau)) return -2;
  std::vector<double> grid;
  for (std::size_t j = 0; j < om[NK]; ++j) if (time[j] <= tau) grid.push_back(time[j]);
  std::sort(grid.begin(), grid.end());
  grid.erase(std::unique(grid.begin(), grid.end()), grid.end());
  const std::size_t T = grid.size();
  const std::size_t R = NN * NK * Nt;
  for (std::size_t r = 0; r < R; ++r) {
    out_F[r] = out_se[r] = out_G[r] = 0.0;
    if (B > 0) out_G_lower[r] = out_G_upper[r] = 0.0;
  }
  for (std::size_t i = 0; i < NN; ++i) {
    out_removed[i] = 0.0;
    if (B > 0) out_kappa[i] = 0.0;
    for (std::size_t k = 0; k < NK; ++k) out_level[i * NK + k] = 0.0;
  }
  if (T == 0) return 0;
  const std::vector<double> w = step_lengths(grid, tau);
  std::vector<std::size_t> at(Nt);
  std::vector<char> before(Nt, 0);                                          // report time before the first jump
  for (std::size_t j = 0; j < Nt; ++j) {
    const std::size_t g = static_cast<std::size_t>(std::upper_bound(grid.begin(), grid.end(), times[j]) - grid.begin());
    before[j] = g == 0;
    at[j] = g ? g - 1 : 0;
  }
  // influence functions of every fit times the multiplier draws, common to all causes
  std::vector<std::vector<double>> ZH(NK), Zb(NK);
  if (B > 0) {
    std::vector<double> xi(C * NB);
    std::uint64_t st = seed;
    for (std::size_t b = 0; b < NB; ++b)
      for (std::size_t c = 0; c < C; ++c) xi[c * NB + b] = survcore::area_detail::draw_multiplier(st, 0);
    for (std::size_t k = 0; k < NK; ++k) {
      const std::size_t mk = static_cast<std::size_t>(m[k]), pk = static_cast<std::size_t>(p[k]);
      const double* DH = infl_cumhaz + C * om[k];
      const double* Db = infl_beta + C * op[k];
      ZH[k].assign(NB * mk, 0.0);
      Zb[k].assign(NB * pk, 0.0);
      for (std::size_t c = 0; c < C; ++c)
        for (std::size_t b = 0; b < NB; ++b) {
          const double z = xi[c * NB + b];
          for (std::size_t a = 0; a < pk; ++a) Zb[k][b * pk + a] += z * Db[c * pk + a];
        }
      // the product (draws x clusters)(clusters x times) in tiles that stay in the cache: the draws are shared among the
      // threads, and every share goes through blocks of times, tiles of clusters and four draws at once
      const std::size_t share = 64, block = 256, tile = 64;
      parallel_for(static_cast<int>((NB + share - 1) / share), nthreads, [&](int part) {
        const std::size_t b0 = static_cast<std::size_t>(part) * share, b1 = std::min(NB, b0 + share);
        for (std::size_t j0 = 0; j0 < mk; j0 += block) {
          const std::size_t len = std::min(block, mk - j0);
          for (std::size_t c0 = 0; c0 < C; c0 += tile) {
            const std::size_t c1 = std::min(C, c0 + tile);
            std::size_t b = b0;
            for (; b + 4 <= b1; b += 4) {
              double* z0 = &ZH[k][b * mk + j0];
              double* z1 = &ZH[k][(b + 1) * mk + j0];
              double* z2 = &ZH[k][(b + 2) * mk + j0];
              double* z3 = &ZH[k][(b + 3) * mk + j0];
              for (std::size_t c = c0; c < c1; ++c) {
                const double* d = DH + c * mk + j0;
                const double x0 = xi[c * NB + b], x1 = xi[c * NB + b + 1], x2 = xi[c * NB + b + 2], x3 = xi[c * NB + b + 3];
                for (std::size_t j = 0; j < len; ++j) {
                  const double v = d[j];
                  z0[j] += x0 * v; z1[j] += x1 * v; z2[j] += x2 * v; z3[j] += x3 * v;
                }
              }
            }
            for (; b < b1; ++b) {
              double* z0 = &ZH[k][b * mk + j0];
              for (std::size_t c = c0; c < c1; ++c) {
                const double* d = DH + c * mk + j0;
                const double x0 = xi[c * NB + b];
                for (std::size_t j = 0; j < len; ++j) z0[j] += x0 * d[j];
              }
            }
          }
        }
      });
    }
  }
  std::vector<double> F(NK * T), G(NK * T), c(NK), draws(NB * NK * T), q(NK * Nt);
  for (std::size_t i = 0; i < NN; ++i) {
    std::size_t ox = 0;
    for (std::size_t k = 0; k < NK; ++k) {
      const std::size_t mk = static_cast<std::size_t>(m[k]), pk = static_cast<std::size_t>(p[k]);
      const double* x = Xnew + ox + i * pk;
      ox += NN * pk;
      const int s = strata_new ? strata_new[i * NK + k] : 0;
      std::vector<double> xc(pk);
      double eta = offset_new ? offset_new[i * NK + k] : 0.0;
      for (std::size_t a = 0; a < pk; ++a) { xc[a] = x[a] - zref[op[k] + a]; eta += xc[a] * beta[op[k] + a]; }
      const double r = std::exp(eta);
      // entry of the baseline of the stratum at every grid time (mk: before its first event)
      std::size_t lo = 0;
      while (lo < mk && stratum[om[k] + lo] != s) ++lo;
      std::size_t hi = lo;
      while (hi < mk && stratum[om[k] + hi] == s) ++hi;
      if (s < 0) return -2;                                                 // lo == hi: no event of the cause in the stratum, a baseline of zero
      std::vector<std::size_t> idx(T, mk);
      std::size_t j = lo;
      for (std::size_t t = 0; t < T; ++t) {
        while (j < hi && time[om[k] + j] <= grid[t]) ++j;
        if (j > lo) idx[t] = j - 1;
        const double H = idx[t] < mk ? cumhaz[om[k] + idx[t]] : 0.0;
        F[k * T + t] = -std::expm1(-H * r);
      }
      // derivative of F in the baseline and the coefficients: (1 - F) exp(eta) (dH + H x' dbeta)
      for (std::size_t jt = 0; jt < Nt; ++jt) {
        if (before[jt] || idx[at[jt]] >= mk) continue;
        const std::size_t e = idx[at[jt]];
        const double H = cumhaz[om[k] + e], f = (1.0 - F[k * T + at[jt]]) * r;
        double v = 0.0;
        for (std::size_t cl = 0; cl < C; ++cl) {
          double d = infl_cumhaz[C * om[k] + cl * mk + e];
          for (std::size_t a = 0; a < pk; ++a) d += H * xc[a] * infl_beta[C * op[k] + cl * pk + a];
          v += d * d;
        }
        out_se[(i * NK + k) * Nt + jt] = f * std::sqrt(v);
      }
      parallel_for(B, nthreads, [&](int b_) {
        const std::size_t b = static_cast<std::size_t>(b_);
        double xb = 0.0;
        for (std::size_t a = 0; a < pk; ++a) xb += xc[a] * Zb[k][b * pk + a];
        double* h = &draws[(b * NK + k) * T];
        for (std::size_t t = 0; t < T; ++t) {
          const std::size_t e = idx[t];
          h[t] = e < mk ? (1.0 - F[k * T + t]) * r * (ZH[k][b * mk + e] + cumhaz[om[k] + e] * xb) : 0.0;
        }
      });
    }
    out_removed[i] = survcore::coherent::project(NK, T, F.data(), w.data(), G.data(), c.data());
    if (B > 0)
      out_kappa[i] = survcore::coherent::interval(NK, T, NB, F.data(), c.data(), draws.data(), w.data(), gamma, level, Nt, at.data(),
                                                  q.data(), nthreads);
    for (std::size_t k = 0; k < NK; ++k) {
      out_level[i * NK + k] = c[k];
      for (std::size_t j = 0; j < Nt; ++j) {
        if (before[j]) continue;
        const std::size_t r = (i * NK + k) * Nt + j;
        out_F[r] = F[k * T + at[j]];
        out_G[r] = G[k * T + at[j]];
        if (B > 0) {
          // a curve set to zero (level 0) has a derivative of zero: no interval is reported rather than one of width zero
          const bool gone = out_removed[i] > 0.0 && c[k] == 0.0;
          out_G_lower[r] = gone ? std::numeric_limits<double>::quiet_NaN() : std::max(0.0, out_G[r] - q[k * Nt + j]);
          out_G_upper[r] = gone ? std::numeric_limits<double>::quiet_NaN() : std::min(1.0, out_G[r] + q[k * Nt + j]);
        }
      }
    }
  }
  return 0;
} catch (...) { return -9; }

// ---- sc_binreg_fit (ADR-014, plan R8 step 3): direct binomial regression of the cumulative incidence at one time ----
// Source: Scheike, Zhang & Gerds (2008), Biometrika 95:205-220 (IPCW estimating equation, influence of the censoring estimate);
// case weights, censoring groups, offset, clusters, complementary log-log link and the exact influence of the Cox censoring
// model are extensions (project rule 10(c), ADR-014); see binreg.hpp.
int sc_binreg_fit(int n, int p, const double* time, const int* status, int cause, double tau, int link, const double* X,
                  const double* weights, const double* offset, const int* cens_group, int p_cens, const double* Z_cens,
                  const int* cluster, int n_cluster, int max_iter, double tol, double* beta, double* var_robust,
                  double* var_analytic, double* infl, double* cens_beta, double* cens_var, double* ipcw, sc_fit_info* info) try {
  if (!beta || max_iter < 1 || !(tol > 0.0) || n_cluster < 0 || (cluster && n_cluster < 1) || cause < 1 || link < 0 || link > 2 ||
      p < 1 || p_cens < 0 || ((p_cens > 0) != (Z_cens != nullptr)) || !status)
    return -1;
  if (!std::isfinite(tau) || !(tau > 0.0)) return -2;
  if (int rc = check_common(n, p, time, X)) return rc;
  const std::size_t N = static_cast<std::size_t>(n), P = static_cast<std::size_t>(p), PC = static_cast<std::size_t>(p_cens);
  if (p_cens > 0 && !finite_all(Z_cens, N * PC)) return -2;
  if (weights && !nonneg_all(weights, N)) return -2;
  if (offset && !finite_all(offset, N)) return -2;
  for (int i = 0; i < n; ++i) {
    if (status[i] < 0) return -2;
    if (cens_group && cens_group[i] < 0) return -2;
    if (cluster && (cluster[i] < 0 || cluster[i] >= n_cluster)) return -2;
  }
  const DesignScale ds = condition_design(N, P, X);
  const ColumnScale cz = centre_columns(N, PC, Z_cens);
  const double* Xs = ds.data(X);
  const double* Zs = PC > 0 ? cz.data(Z_cens) : nullptr;
  std::vector<double> gamma(PC, 0.0);
  CensCoxFit cf;
  if (PC > 0) {
    cf = fit_censoring_cox(N, PC, time, status, Zs, weights, cens_group, max_iter, tol);
    if (cf.fit.var.n != PC || (cf.fit.flags & (FIT_NONFINITE | FIT_INFO_NOT_PD | FIT_MAX_ITER))) return -4;
    gamma = cf.fit.beta;
  }
  BinReg mdl(N, P, PC, time, status, cause, tau, link, Xs, Zs, weights, offset, cens_group, gamma);
  if (mdl.n_events() == 0) return -3;
  FitResult r = newton_fit(mdl, mdl.start(), max_iter, tol);
  flag_monotone(r, n, p, Xs);
  export_fit(r, P, static_cast<int>(mdl.n_events()), beta, nullptr, info);
  design_from_scaled(ds, beta);
  if (cens_beta && PC > 0) { for (std::size_t a = 0; a < PC; ++a) cens_beta[a] = cf.fit.beta[a]; coef_from_scaled(cz, 0, cens_beta); }
  if (cens_var && PC > 0) {
    for (std::size_t a = 0; a < PC; ++a) for (std::size_t b = 0; b < PC; ++b) cens_var[a * PC + b] = cf.fit.var(a, b);
    var_from_scaled(cz, 0, PC, cens_var);
  }
  if (ipcw) for (std::size_t i = 0; i < N; ++i) ipcw[i] = mdl.ipcw()[i];
  const std::size_t nc = cluster ? static_cast<std::size_t>(n_cluster) : N;
  if (var_robust || var_analytic || infl) {
    Mat L;
    std::vector<double> sc, gv;
    mdl.pieces(r.beta, L, sc, gv);
    if (r.converged && cholesky(L)) {
      Mat V = chol_inverse(L);
      std::vector<double> res;
      if (var_robust) {
        mdl.score_residuals(sc, gv, false, nullptr, res);
        survcore::sandwich(N, P, res.data(), cluster, static_cast<std::size_t>(n_cluster), V.a.data(), var_robust);
        design_var_from_scaled(ds, P, var_robust);
      }
      if (var_analytic || infl) {
        mdl.score_residuals(sc, gv, true, PC > 0 ? &cf.infl : nullptr, res);   // eta_i + psi_i
        std::vector<double> D(N * P, 0.0);
        for (std::size_t i = 0; i < N; ++i) {
          for (std::size_t a = 0; a < P; ++a) {
            double t = 0.0;
            for (std::size_t b = 0; b < P; ++b) t += V(a, b) * res[i * P + b];
            D[i * P + a] = t;
          }
          design_from_scaled(ds, &D[i * P]);
        }
        fg_cluster_var(N, P, D, cluster, n_cluster, var_analytic, infl);
      }
    } else {
      if (var_robust) for (std::size_t j = 0; j < P * P; ++j) var_robust[j] = std::numeric_limits<double>::quiet_NaN();
      fg_nan(P, nc, var_analytic, infl);
    }
  }
  return 0;
} catch (...) { return -9; }
}  // extern "C"

// ---- sc_binjoint_fit, sc_binjoint_predict (ADR-044): joint regression of the incidences of all causes with an exposure ----
// Source: Tanaka & Scheike (2026), Biometrics 82(3), ujag160, sec. 2 and 3, Supplementary Material A; extensions: see binjoint.hpp.
namespace {
// coefficients of every block of the fitted (conditioned) designs to those of the data
void joint_from_scaled(std::size_t sets, std::size_t blocks, std::size_t pe, const DesignScale& de, std::size_t alphas, std::size_t q,
                       const DesignScale& dz, double* b) {
  for (std::size_t k = 0; k < sets * blocks; ++k) design_from_scaled(de, b + k * pe);
  for (std::size_t k = 0; k < alphas; ++k) design_from_scaled(dz, b + sets * blocks * pe + k * q);
}
int joint_shape(int n, int J, int L, int M, int constant, const int* effect, const int* level, int pe, const double* E, int q, const double* Z) {
  if (n < 1 || J < 1 || L < 2 || M < 1 || constant < 0 || constant > 1 || !effect || !level || pe < 1 || !E || q < 1 || !Z) return -1;
  const std::size_t N = static_cast<std::size_t>(n);
  for (int j = 0; j < J; ++j) if (effect[j] < 0 || effect[j] > 2) return -1;
  for (std::size_t i = 0; i < N; ++i)
    if (level[i] < 0 || level[i] >= L || E[i * static_cast<std::size_t>(pe)] != 1.0 || Z[i * static_cast<std::size_t>(q)] != 1.0) return -2;
  return finite_all(E, N * static_cast<std::size_t>(pe)) && finite_all(Z, N * static_cast<std::size_t>(q)) ? 0 : -2;
}
// The risks of one row at one time and their derivatives in the parameters (delta method through (phi, theta)): `g` at the positions `pos`
class JointRow {
 public:
  JointRow(std::size_t J, std::size_t L, std::size_t M, std::size_t pe, std::size_t q, bool constant, const int* effect, const double* coef)
      : g(J * (L - 1) * pe + J * q), pos(g.size()), J_(J), L_(L), K_(L - 1), pe_(pe), q_(q), nb_(J * (L - 1) * pe), sets_(constant ? 1 : M),
        constant_(constant), coef_(coef), inv_(J, L, effect), phi_(J), theta_(J * L, 0.0) {}
  bool solve(std::size_t m, const double* e, const double* z, bool derivatives) {
    const std::size_t b0 = (constant_ ? 0 : m) * nb_, a0 = sets_ * nb_ + m * J_ * q_;
    e_ = e; z_ = z;
    for (std::size_t j = 0; j < J_; ++j) {
      phi_[j] = 0.0;
      for (std::size_t l = 0; l < q_; ++l) phi_[j] += z[l] * coef_[a0 + j * q_ + l];
      for (std::size_t a = 0; a < K_; ++a) {
        double t = 0.0;
        for (std::size_t l = 0; l < pe_; ++l) t += e[l] * coef_[b0 + (j * K_ + a) * pe_ + l];
        theta_[j * L_ + a + 1] = t;
      }
    }
    for (std::size_t a = 0; a < pos.size(); ++a) pos[a] = a < nb_ ? b0 + a : a0 + a - nb_;
    if (!inv_.solve(phi_.data(), theta_.data(), false)) return false;
    if (derivatives) inv_.derivatives();
    return true;
  }
  double risk(std::size_t j, std::size_t level, bool derivatives) {
    const std::size_t c = j * L_ + level;
    if (derivatives) {
      const double f = inv_.p[c] * inv_.d1[c];
      const double* w = &inv_.W[c * J_ * L_];
      for (std::size_t k = 0; k < J_; ++k) for (std::size_t a = 0; a < K_; ++a) for (std::size_t l = 0; l < pe_; ++l) g[(k * K_ + a) * pe_ + l] = f * w[J_ + k * K_ + a] * e_[l];
      for (std::size_t k = 0; k < J_; ++k) for (std::size_t l = 0; l < q_; ++l) g[nb_ + k * q_ + l] = f * w[k] * z_[l];
    }
    return inv_.p[c];
  }
  std::vector<double> g;
  std::vector<std::size_t> pos;

 private:
  std::size_t J_, L_, K_, pe_, q_, nb_, sets_;
  bool constant_;
  const double* coef_;
  JointInverse inv_;
  std::vector<double> phi_, theta_;
  const double *e_ = nullptr, *z_ = nullptr;
};
// Wald test of C beta = 0 (Wald 1943, Trans. Am. Math. Soc. 54:426-482): equal effects at all times, contrasts against the first time
void joint_constancy(const std::vector<std::size_t>& first, const std::vector<std::size_t>& other, std::size_t P, const double* b, const double* V, double* out) {
  const std::size_t c = first.size();
  Mat S(c);
  std::vector<double> d(c), x;
  bool ok = true;
  for (std::size_t r = 0; r < c; ++r) {
    d[r] = b[other[r]] - b[first[r]];
    for (std::size_t k = 0; k < c; ++k) {
      S(r, k) = V[other[r] * P + other[k]] - V[other[r] * P + first[k]] - V[first[r] * P + other[k]] + V[first[r] * P + first[k]];
      ok = ok && std::isfinite(S(r, k));
    }
  }
  out[0] = out[2] = std::numeric_limits<double>::quiet_NaN();
  out[1] = static_cast<double>(c);
  if (!ok || !cholesky(S)) return;
  x = d;
  chol_solve(S, x);
  out[0] = 0.0;
  for (std::size_t r = 0; r < c; ++r) out[0] += d[r] * x[r];
  out[2] = chisq_sf(out[0], out[1]);
}
}  // namespace

extern "C" {
int sc_binjoint_fit(int n, int J, int L, int M, int constant, const int* effect, const double* time, const int* status, const int* level,
                    const double* times, int pe, const double* E, int q, const double* Z, const double* weights, const int* cens_group,
                    int p_cens, const double* Z_cens, const int* cluster, int n_cluster, int max_iter, double tol, int threads, double* coef,
                    double* var_robust, double* var_analytic, double* infl, double* cens_beta, double* cens_var, double* ipcw,
                    int* n_events, double* const_test, sc_fit_info* info) try {
  if (!coef || !time || !status || !times || max_iter < 1 || !(tol > 0.0) || threads < 1 || threads > 1024 || n_cluster < 0 ||
      (cluster && n_cluster < 1) || p_cens < 0 || ((p_cens > 0) != (Z_cens != nullptr)))
    return -1;
  if (int rc = joint_shape(n, J, L, M, constant, effect, level, pe, E, q, Z)) return rc;
  const std::size_t N = static_cast<std::size_t>(n), PC = static_cast<std::size_t>(p_cens), Jn = static_cast<std::size_t>(J),
                    Ln = static_cast<std::size_t>(L), Mn = static_cast<std::size_t>(M), PE = static_cast<std::size_t>(pe), Q = static_cast<std::size_t>(q);
  const std::size_t sets = constant ? 1 : Mn, blocks = Jn * (Ln - 1), nb = blocks * PE, P = sets * nb + Mn * Jn * Q;
  for (std::size_t m = 0; m < Mn; ++m) if (!std::isfinite(times[m]) || !(times[m] > (m ? times[m - 1] : 0.0))) return -2;
  if (!nonneg_all(time, N) || (weights && !nonneg_all(weights, N)) || (p_cens > 0 && !finite_all(Z_cens, N * PC))) return -2;
  for (int i = 0; i < n; ++i)
    if (status[i] < 0 || status[i] > J || (cens_group && cens_group[i] < 0) || (cluster && (cluster[i] < 0 || cluster[i] >= n_cluster))) return -2;
  if (static_cast<double>(N) * static_cast<double>(P) > 2.5e8) return -5;
  const DesignScale de = condition_design(N, PE, E), dz = condition_design(N, Q, Z);
  const ColumnScale cz = centre_columns(N, PC, Z_cens);
  const double* Zs = PC > 0 ? cz.data(Z_cens) : nullptr;
  std::vector<double> gamma(PC, 0.0);
  CensCoxFit cf;
  if (PC > 0) {
    cf = fit_censoring_cox(N, PC, time, status, Zs, weights, cens_group, max_iter, tol);
    if (cf.fit.var.n != PC || (cf.fit.flags & (FIT_NONFINITE | FIT_INFO_NOT_PD | FIT_MAX_ITER))) return -4;
    gamma = cf.fit.beta;
  }
  CensWeights cw(N, PC, time, status, Zs, weights, cens_group, gamma);
  BinJoint mdl(N, Jn, Ln, Mn, constant != 0, effect, time, status, level, times, PE, de.data(E), Q, dz.data(Z), cw, weights, threads);
  int least = mdl.n_events()[0], total = 0;
  for (std::size_t k = 0; k < Mn * Jn; ++k) {
    if (n_events) n_events[k] = mdl.n_events()[k];
    least = std::min(least, mdl.n_events()[k]);
    if (k >= (Mn - 1) * Jn) total += mdl.n_events()[k];
  }
  if (least == 0) return -3;
  FitResult r = newton_fit(mdl, mdl.start(), max_iter, tol);
  {                                                                  // a predictor that still moves at convergence, or an effect without bound (flag_monotone)
    auto check = [&](std::size_t at, std::size_t p, const double* x, bool effects) {
      for (std::size_t l = 0; l < p; ++l) {
        double s = 0.0;
        for (std::size_t i = 0; i < N; ++i) s += x[i * p + l] * x[i * p + l];
        s = std::sqrt(s / static_cast<double>(N));
        if ((!r.last_step.empty() && std::fabs(r.last_step[at + l]) * s > 0.05) || (effects && std::fabs(r.beta[at + l]) * 2.0 * s > 30.0)) r.flags |= FIT_POSSIBLE_MONOTONE;
      }
    };
    for (std::size_t k = 0; k < sets * blocks; ++k) check(k * PE, PE, de.data(E), true);
    for (std::size_t k = 0; k < Mn * Jn; ++k) check(sets * nb + k * Q, Q, dz.data(Z), false);
  }
  export_fit(r, P, total, coef, nullptr, info);
  joint_from_scaled(sets, blocks, PE, de, Mn * Jn, Q, dz, coef);
  if (cens_beta && PC > 0) { for (std::size_t a = 0; a < PC; ++a) cens_beta[a] = cf.fit.beta[a]; coef_from_scaled(cz, 0, cens_beta); }
  if (cens_var && PC > 0) {
    for (std::size_t a = 0; a < PC; ++a) for (std::size_t b = 0; b < PC; ++b) cens_var[a * PC + b] = cf.fit.var(a, b);
    var_from_scaled(cz, 0, PC, cens_var);
  }
  if (ipcw) std::copy(mdl.ipcw().begin(), mdl.ipcw().end(), ipcw);
  if (const_test) std::fill(const_test, const_test + 3 * (Jn + 1), std::numeric_limits<double>::quiet_NaN());
  if (const_test && !constant)
    for (std::size_t j = 0; j <= Jn; ++j) const_test[3 * j + 1] = static_cast<double>((Mn - 1) * (Ln - 1) * PE * (j < Jn ? 1 : Jn));
  const std::size_t nc = cluster ? static_cast<std::size_t>(n_cluster) : N;
  const bool test = const_test && !constant && M > 1, cens = var_analytic || infl || test;
  if (!var_robust && !cens) return 0;
  Mat A;
  std::vector<double> known, full;
  if (!r.converged || !mdl.influence(r.beta, A, known, cens, cw, times, PC > 0 ? &cf.infl : nullptr, full) || !cholesky(A)) {
    if (var_robust) for (std::size_t k = 0; k < P * P; ++k) var_robust[k] = std::numeric_limits<double>::quiet_NaN();
    fg_nan(P, nc, var_analytic, infl);
    return 0;
  }
  // influence of every subject on the coefficients of the data: D = A^-1 (terms of the equation)
  auto influence = [&](std::vector<double>& D) {
    std::vector<double> row(P);
    for (std::size_t i = 0; i < N; ++i) {
      row.assign(&D[i * P], &D[i * P] + P);
      chol_solve(A, row);
      joint_from_scaled(sets, blocks, PE, de, Mn * Jn, Q, dz, row.data());
      std::copy(row.begin(), row.end(), D.begin() + static_cast<std::ptrdiff_t>(i * P));
    }
  };
  if (var_robust) { influence(known); fg_cluster_var(N, P, known, cluster, n_cluster, var_robust, nullptr); }
  if (cens) {
    influence(full);
    std::vector<double> own;
    double* V = var_analytic;
    if (!V) { own.resize(P * P); V = own.data(); }
    fg_cluster_var(N, P, full, cluster, n_cluster, V, infl);
    if (test) {
      std::vector<std::size_t> f, o, fa, oa;
      for (std::size_t j = 0; j < Jn; ++j) {
        f.clear(); o.clear();
        for (std::size_t m = 1; m < Mn; ++m) for (std::size_t c = 0; c < (Ln - 1) * PE; ++c) { f.push_back(j * (Ln - 1) * PE + c); o.push_back(m * nb + j * (Ln - 1) * PE + c); }
        joint_constancy(f, o, P, coef, V, const_test + 3 * j);
        fa.insert(fa.end(), f.begin(), f.end());
        oa.insert(oa.end(), o.begin(), o.end());
      }
      joint_constancy(fa, oa, P, coef, V, const_test + 3 * Jn);
    }
  }
  return 0;
} catch (...) { return -9; }

int sc_binjoint_predict(int n, int J, int L, int M, int constant, const int* effect, const int* level, int pe, const double* E, int q,
                        const double* Z, const double* coef, const double* V, double* risk, double* se) try {
  if (!coef || !risk || (se && !V)) return -1;
  if (int rc = joint_shape(n, J, L, M, constant, effect, level, pe, E, q, Z)) return rc;
  const std::size_t N = static_cast<std::size_t>(n), Jn = static_cast<std::size_t>(J), Ln = static_cast<std::size_t>(L),
                    Mn = static_cast<std::size_t>(M), PE = static_cast<std::size_t>(pe), Q = static_cast<std::size_t>(q);
  const std::size_t P = (constant ? 1 : Mn) * Jn * (Ln - 1) * PE + Mn * Jn * Q;
  if (!finite_all(coef, P)) return -2;
  JointRow row(Jn, Ln, Mn, PE, Q, constant != 0, effect, coef);
  for (std::size_t i = 0; i < N; ++i) for (std::size_t m = 0; m < Mn; ++m) {
    if (!row.solve(m, E + i * PE, Z + i * Q, se != nullptr)) return -3;
    for (std::size_t j = 0; j < Jn; ++j) {
      const std::size_t at = (i * Mn + m) * Jn + j;
      risk[at] = row.risk(j, static_cast<std::size_t>(level[i]), se != nullptr);
      if (!se) continue;
      double v = 0.0;
      for (std::size_t a = 0; a < row.g.size(); ++a) for (std::size_t b = 0; b < row.g.size(); ++b) v += row.g[a] * V[row.pos[a] * P + row.pos[b]] * row.g[b];
      se[at] = std::sqrt(v);
    }
  }
  return 0;
} catch (...) { return -9; }

int sc_binreg_standard(int n, int p, int K, int link, const double* X, const double* offset, const double* h, const double* beta, int m,
                       const double* infl, const int* cluster, double* psi, double* se, double* diff_se, double* lratio_se) try {
  if (n < 1 || p < 1 || K < 2 || link < 0 || link > 2 || !X || !beta || !psi || m < 0 || (infl && (!se || !diff_se || !lratio_se)) ||
      (infl && (cluster ? m < 1 : m != n)))
    return -1;
  const std::size_t N = static_cast<std::size_t>(n), P = static_cast<std::size_t>(p), Kn = static_cast<std::size_t>(K);
  if (!finite_all(X, Kn * N * P) || !finite_all(beta, P) || (offset && !finite_all(offset, N)) || (h && !nonneg_all(h, N)) ||
      (infl && !finite_all(infl, static_cast<std::size_t>(m) * P)))
    return -2;
  if (infl && cluster) for (std::size_t i = 0; i < N; ++i) if (cluster[i] < 0 || cluster[i] >= m) return -2;
  survcore::StandardisedRisk S(N, Kn, P, h);
  if (!(S.total() > 0.0)) return -2;
  for (std::size_t k = 0; k < Kn; ++k) for (std::size_t i = 0; i < N; ++i) {
    const double* x = X + (k * N + i) * P;
    double eta = offset ? offset[i] : 0.0;
    for (std::size_t c = 0; c < P; ++c) eta += x[c] * beta[c];
    double mu, d;                                                      // the risk and its derivative in eta
    if (link == 0) { mu = eta < 0.0 ? std::exp(eta) / (1.0 + std::exp(eta)) : 1.0 / (1.0 + std::exp(-eta)); d = eta < 0.0 ? mu / (1.0 + std::exp(eta)) : mu * std::exp(-eta) / (1.0 + std::exp(-eta)); }
    else if (link == 1) { const double u = std::exp(eta); mu = -std::expm1(-u); d = std::isfinite(u) ? u * std::exp(-u) : 0.0; }
    else mu = d = std::exp(eta);
    if (!std::isfinite(mu)) return -3;
    S.risk(i, k, mu);
    if (infl) for (std::size_t c = 0; c < P; ++c) S.gradient(i, k, c, d * x[c]);
  }
  for (std::size_t k = 0; k < Kn; ++k) psi[k] = S.psi(k);
  if (infl) S.errors(Kn, static_cast<std::size_t>(m), infl, cluster, se, diff_se, lratio_se);
  return 0;
} catch (...) { return -9; }

int sc_binjoint_standard(int n, int J, int L, int M, int constant, const int* effect, int K, const int* level, int pe, const double* E, int q,
                         const double* Z, const double* h, const double* coef, int m, const double* infl, const int* cluster, double* psi, double* se,
                         double* diff_se, double* lratio_se) try {
  if (n < 1 || K < 2 || !coef || !psi || m < 0 || (infl && (!se || !diff_se || !lratio_se)) || (infl && (cluster ? m < 1 : m != n)) ||
      static_cast<double>(n) * K > 2147483647.0)
    return -1;
  if (int rc = joint_shape(n * K, J, L, M, constant, effect, level, pe, E, q, Z)) return rc;
  const std::size_t N = static_cast<std::size_t>(n), Jn = static_cast<std::size_t>(J), Ln = static_cast<std::size_t>(L), Kn = static_cast<std::size_t>(K),
                    Mn = static_cast<std::size_t>(M), PE = static_cast<std::size_t>(pe), Q = static_cast<std::size_t>(q);
  const std::size_t P = (constant ? 1 : Mn) * Jn * (Ln - 1) * PE + Mn * Jn * Q;
  if (!finite_all(coef, P) || (h && !nonneg_all(h, N)) || (infl && !finite_all(infl, static_cast<std::size_t>(m) * P))) return -2;
  if (infl && cluster) for (std::size_t i = 0; i < N; ++i) if (cluster[i] < 0 || cluster[i] >= m) return -2;
  survcore::StandardisedRisk S(N, Kn * Mn * Jn, P, h);
  if (!(S.total() > 0.0)) return -2;
  JointRow row(Jn, Ln, Mn, PE, Q, constant != 0, effect, coef);
  for (std::size_t k = 0; k < Kn; ++k) for (std::size_t i = 0; i < N; ++i) for (std::size_t t = 0; t < Mn; ++t) {
    const std::size_t at = k * N + i;
    if (!row.solve(t, E + at * PE, Z + at * Q, infl != nullptr)) return -3;
    for (std::size_t j = 0; j < Jn; ++j) {
      const std::size_t cell = (k * Mn + t) * Jn + j;
      S.risk(i, cell, row.risk(j, static_cast<std::size_t>(level[at]), infl != nullptr));
      if (infl) for (std::size_t a = 0; a < row.g.size(); ++a) S.gradient(i, cell, row.pos[a], row.g[a]);
    }
  }
  for (std::size_t c = 0; c < Kn * Mn * Jn; ++c) psi[c] = S.psi(c);
  if (infl) S.errors(Kn, static_cast<std::size_t>(m), infl, cluster, se, diff_se, lratio_se);
  return 0;
} catch (...) { return -9; }
}  // extern "C"

// Score test of proportional subdistribution hazards: Zhou, Fine & Laird (2013), Stat. Med. 32:3804-3811, sec. 2; the
// covariance of the efficient score U_theta - I_tb I_bb^-1 U_beta is A = [-I_tb I_bb^-1, I] Omega [-I_tb I_bb^-1, I]'.
// The authors' program crrSC 1.1.2 (R/pshtest.r) writes the cross term as -2 I_tb I_bb^-1 Omega_bt, which equals
// -(I_tb I_bb^-1 Omega_bt + Omega_tb I_bb^-1 I_bt) on the diagonal (every 1-df test) but is not symmetric off it; the symmetric
// form is used here (ph_test of fg). Per column, per term and globally: U_J' A_JJ^-1 U_J, chi-square
// with |J| df. Transforms g of the event times: 0 identity, 1 log, 2 rank (average rank of the time among all observed times, as
// survival::cox.zph), 3 one minus the weighted Kaplan-Meier estimate of the Fine-Gray risk set just before t.
// Without any modifier: FineGrayModel::psh_parts (the model of the source). With modifiers (ADR-025, EXTENSION, project rule
// 10(c)): U and I on the weighted rows of the fit (fg_psh.hpp); Omega from the derivatives of the extended score in the case
// weights that include the estimation of the weights, summed within clusters: the scan (no entry, Kaplan-Meier), the exact
// infinitesimal jackknife (entry, Kaplan-Meier; fg_ij.hpp), the censoring model without entry (fg_cens_cox.hpp) and with entry
// (fg_cov_entry.hpp).
namespace {
using survcore::Mat;
int psh_finish(std::size_t P, const survcore::ColumnScale& cs, const std::vector<double>& U, const std::vector<double>& info, const std::vector<double>& omega,
               const int* term_of, int nterm, double* chi_col, double* p_col, double* chi_term, double* df_term, double* p_term,
               double* chi_glob, double* p_glob) {
  const std::size_t Q = 2 * P;
  // M' = I_bb^-1 I_bt (p x p); L = [-M, I]; A = L Omega L'
  std::vector<double> Ibb(P * P), Mt(P * P);
  for (std::size_t a = 0; a < P; ++a)
    for (std::size_t b = 0; b < P; ++b) { Ibb[a * P + b] = info[a * Q + b]; Mt[a * P + b] = info[a * Q + P + b]; }
  if (!survcore::lu_solve(P, Ibb, Mt, P)) return -4;
  std::vector<double> L(P * Q, 0.0), LO(P * Q, 0.0), A(P * P, 0.0), size(P, 0.0);   // size: the sum of the absolute terms of a variance
  for (std::size_t a = 0; a < P; ++a) {
    for (std::size_t b = 0; b < P; ++b) L[a * Q + b] = -Mt[b * P + a];
    L[a * Q + P + a] = 1.0;
  }
  for (std::size_t a = 0; a < P; ++a)
    for (std::size_t b = 0; b < Q; ++b) {
      double s = 0.0;
      for (std::size_t c = 0; c < Q; ++c) s += L[a * Q + c] * omega[c * Q + b];
      LO[a * Q + b] = s;
    }
  for (std::size_t a = 0; a < P; ++a)
    for (std::size_t b = 0; b < P; ++b) {
      double s = 0.0;
      for (std::size_t c = 0; c < Q; ++c) s += LO[a * Q + c] * L[b * Q + c];
      A[a * P + b] = s;
    }
  for (std::size_t a = 0; a < P; ++a)
    for (std::size_t c = 0; c < Q; ++c) for (std::size_t d = 0; d < Q; ++d) size[a] += std::fabs(L[a * Q + c] * omega[c * Q + d] * L[a * Q + d]);
  std::vector<double> S;                                 // nearly collinear covariates: U and A belong to orthogonal columns with the same span (scaling.hpp)
  if (cs.any) {
    S.assign(P * P, 0.0);
    for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b)
      for (std::size_t c = 0; c < Q; ++c) for (std::size_t d = 0; d < Q; ++d) S[a * P + b] += std::fabs(L[a * Q + c] * omega[c * Q + d] * L[b * Q + d]);
  }
  auto quad = [&](const std::vector<std::size_t>& J) {
    const std::size_t k = J.size();
    if (cs.any) {
      const std::vector<double> T = survcore::span_basis(cs, J), B = survcore::span_form(P, k, T, A), Z = survcore::span_form(P, k, T, S, true);
      std::vector<double> v(k, 0.0);
      for (std::size_t c = 0; c < k; ++c) {
        if (!(B[c * k + c] > 1e-10 * Z[c * k + c])) return std::numeric_limits<double>::quiet_NaN();
        for (std::size_t a = 0; a < P; ++a) v[c] += T[a * k + c] * U[P + a];
      }
      std::vector<double> y = v;
      if (!survcore::lu_solve(k, B, y, 1)) return std::numeric_limits<double>::quiet_NaN();
      double s = 0.0;
      for (std::size_t c = 0; c < k; ++c) s += v[c] * y[c];
      return s;
    }
    std::vector<double> AJ(k * k), u(k);
    for (std::size_t a : J) if (!(A[a * P + a] > 1e-10 * size[a])) return std::numeric_limits<double>::quiet_NaN();   // only rounding: nothing to test
    for (std::size_t a = 0; a < k; ++a) { u[a] = U[P + J[a]]; for (std::size_t b = 0; b < k; ++b) AJ[a * k + b] = A[J[a] * P + J[b]]; }
    std::vector<double> x = u;
    if (!survcore::lu_solve(k, AJ, x, 1)) return std::numeric_limits<double>::quiet_NaN();
    double s = 0.0;
    for (std::size_t a = 0; a < k; ++a) s += u[a] * x[a];
    return s;
  };
  for (std::size_t a = 0; a < P; ++a) { chi_col[a] = quad({a}); p_col[a] = survcore::pchisq_upper(chi_col[a], 1.0); }
  for (int t = 0; t < nterm; ++t) {
    std::vector<std::size_t> J;
    for (std::size_t a = 0; a < P; ++a) if (term_of[a] == t) J.push_back(a);
    df_term[t] = static_cast<double>(J.size());
    chi_term[t] = J.empty() ? std::numeric_limits<double>::quiet_NaN() : quad(J);
    p_term[t] = survcore::pchisq_upper(chi_term[t], df_term[t]);
  }
  std::vector<std::size_t> all(P);
  for (std::size_t a = 0; a < P; ++a) all[a] = a;
  *chi_glob = quad(all);
  *p_glob = survcore::pchisq_upper(*chi_glob, static_cast<double>(P));
  return 0;
}

// g at the event times et (increasing): transform 0 identity, 1 log, 2 average rank among the observed times of the subjects of
// positive weight, 3 the "km" transform (supplied by the caller in km)
int psh_transform(int transform, const std::vector<double>& et, std::size_t n, const double* time, const double* weights,
                  const std::vector<double>& km, std::vector<double>& gj) {
  const std::size_t ne = et.size();
  gj.assign(ne, 0.0);
  if (transform == 0) gj = et;
  else if (transform == 1) {
    for (std::size_t j = 0; j < ne; ++j) { if (!(et[j] > 0.0)) return -2; gj[j] = std::log(et[j]); }
  } else if (transform == 2) {
    std::vector<double> ts;
    for (std::size_t i = 0; i < n; ++i) if (!weights || weights[i] > 0.0) ts.push_back(time[i]);
    std::sort(ts.begin(), ts.end());
    for (std::size_t j = 0; j < ne; ++j) {
      const double below = static_cast<double>(survcore::count_lt(ts, et[j]));
      const double tied = static_cast<double>(survcore::count_le(ts, et[j])) - below;
      gj[j] = below + (tied + 1.0) / 2.0;
    }
  } else gj = km;
  return 0;
}

// g less its mean over the event times. The test does not depend on the origin of g, because the score of beta is 0 at the estimate; with g far from 0 the
// variance of the score of theta would be the small difference of large terms.
std::vector<double> psh_centred(const std::vector<double>& g) {
  double m = 0.0;
  for (double v : g) m += v / static_cast<double>(g.size());
  std::vector<double> out(g);
  for (double& v : out) v -= m;
  return out;
}

std::vector<std::vector<double>> psh_per_stratum(const std::vector<std::vector<double>>& st, const std::vector<double>& et,
                                                 const std::vector<double>& gj) {
  std::vector<std::vector<double>> out(st.size());
  for (std::size_t s = 0; s < st.size(); ++s)
    for (double t : st[s]) out[s].push_back(gj[static_cast<std::size_t>(std::lower_bound(et.begin(), et.end(), t) - et.begin())]);
  return out;
}
}  // namespace

extern "C" {
int sc_fg_psh_test(int n, int p, const double* entry, const double* time, const int* status, int cause, const double* X,
                   const double* weights, const double* offset, const int* strata, const int* cens_group, int cens_model, int p_cens,
                   const double* Z_cens, int p_trunc, const double* Z_trunc, int entry_weights, const int* cluster, int n_cluster,
                   int max_iter, double tol, const double* beta, int transform, const int* term_of, int nterm,
                   double* chi_col, double* p_col, double* chi_term, double* df_term, double* p_term, double* chi_glob,
                   double* p_glob, int* nd, int* rows, double* ev_time, double* g, double* resid) try {
  if (!beta || !term_of || nterm < 1 || !chi_col || !p_col || !chi_term || !df_term || !p_term || !chi_glob || !p_glob || !nd ||
      !rows || !ev_time || !g || !resid || transform < 0 || transform > 3 || max_iter < 1 || !(tol > 0.0) || n_cluster < 0 ||
      (cluster && n_cluster < 1))
    return -1;
  if (int rc = check_fg_args(n, p, entry, time, status, cause, X, weights, offset, strata, cens_group, cens_model, p_cens, Z_cens,
                             p_trunc, Z_trunc, entry_weights))
    return rc;
  for (int a = 0; a < p; ++a) if (term_of[a] < 0 || term_of[a] >= nterm || !std::isfinite(beta[a])) return -1;
  if (cluster) for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -2;
  const std::size_t P = static_cast<std::size_t>(p), N = static_cast<std::size_t>(n), Q = 2 * P;
  std::vector<double> b(beta, beta + p);
  // residuals, covariances and their derivatives do not depend on the origin of the covariates: computed with centred columns
  std::vector<double> Xc(X, X + N * P);
  for (std::size_t a = 0; a < P; ++a) {
    long double m = 0.0L;
    for (std::size_t i = 0; i < N; ++i) m += X[i * P + a];
    const double c = static_cast<double>(m / static_cast<long double>(N));
    for (std::size_t i = 0; i < N; ++i) Xc[i * P + a] -= c;
  }
  X = Xc.data();
  // nearly collinear columns are replaced by orthogonal ones (scaling.hpp): the tests of the columns, terms and of all do not change, their rounding error does
  const ColumnScale cs = orthogonal_columns(N, P, X);
  if (cs.any) { X = cs.X.data(); coef_to_scaled(cs, 0, b.data()); }
  beta = b.data();
  auto one_value = [](const std::vector<double>& v) { return *std::max_element(v.begin(), v.end()) == *std::min_element(v.begin(), v.end()); };
  const bool plain = !entry && !weights && !offset && !strata && !cens_group && cens_model == 0 && !cluster;
  if (plain) {                                         // the model of the source (Fine & Gray 1999 without modifiers)
    survcore::FineGrayModel m(N, P, time, status, X, cause);
    const std::vector<double>& et = m.event_times();
    const std::size_t ne = et.size();
    if (ne == 0) return -4;
    std::vector<double> gj;
    if (int rc = psh_transform(transform, et, N, time, nullptr, transform == 3 ? m.km_transform() : std::vector<double>(), gj)) return rc;
    if (one_value(gj)) return -3;
    const std::vector<double> shown = gj;
    gj = psh_centred(gj);
    std::vector<double> Ut, res;
    std::vector<std::size_t> rw;
    Mat info, omega;
    m.psh_parts(b, gj, Ut, info, omega, res, rw);
    std::vector<double> U(Q, 0.0), I(Q * Q), O(Q * Q);
    for (std::size_t a = 0; a < P; ++a) U[P + a] = Ut[a];
    for (std::size_t a = 0; a < Q; ++a) for (std::size_t c = 0; c < Q; ++c) { I[a * Q + c] = info(a, c); O[a * Q + c] = omega(a, c); }
    if (int rc = psh_finish(P, cs, U, I, O, term_of, nterm, chi_col, p_col, chi_term, df_term, p_term, chi_glob, p_glob)) return rc;
    *nd = static_cast<int>(rw.size());
    for (std::size_t q = 0; q < rw.size(); ++q) {
      rows[q] = static_cast<int>(rw[q]);
      ev_time[q] = time[rw[q]];
      g[q] = shown[static_cast<std::size_t>(std::lower_bound(et.begin(), et.end(), time[rw[q]]) - et.begin())];
      for (std::size_t a = 0; a < P; ++a) resid[q * P + a] = res[q * P + a];
      residuals_from_scaled(cs, resid + q * P);
    }
    return 0;
  }
  // ---- with modifiers (ADR-025): the weighted rows of the fit and the derivatives of the extended score ----
  const std::size_t PC = static_cast<std::size_t>(p_cens), PT = static_cast<std::size_t>(p_trunc);
  survcore::FGRows rows_fit;
  std::unique_ptr<survcore::FineGrayEntryScan> direct, pooled;                 // without a censoring model: no rows; pooled: without strata
  std::unique_ptr<survcore::FineGrayScan> scan;
  std::unique_ptr<survcore::FineGrayCensCox> ccox;
  std::unique_ptr<survcore::FineGrayCovEntry> centry;
  survcore::CensCoxFit cf;
  ColumnScale cz, ct;
  if (cens_model == 1) {
    cz = centre_columns(N, PC, Z_cens);
    if (entry) {
      if (strata || cens_group) return -8;
      if (PT > 0) ct = centre_columns(N, PT, Z_trunc);
      centry.reset(new survcore::FineGrayCovEntry(N, P, PC, PT, time, status, entry, X, cz.data(Z_cens), PT > 0 ? ct.data(Z_trunc) : nullptr,
                                                  cause, weights, offset, max_iter, tol));
      if (centry->error()) return centry->error();
      centry->expand(rows_fit);
    } else {
      cf = survcore::fit_censoring_cox(N, PC, time, status, cz.data(Z_cens), weights, cens_group, max_iter, tol);
      if (cf.fit.var.n != PC || (cf.fit.flags & (FIT_NONFINITE | FIT_INFO_NOT_PD | FIT_MAX_ITER))) return -4;
      ccox.reset(new survcore::FineGrayCensCox(N, P, PC, time, status, X, cz.data(Z_cens), cause, weights, offset, strata, cens_group,
                                               cf.fit.beta));
      ccox->expand(rows_fit);
    }
  } else {
    // without entry the Geskus weights are the Fine & Gray (1999) weights; the kind of the weights only matters with entry
    const int kind = entry ? (entry_weights == 1 ? 1 : 0) : 1;
    direct.reset(new survcore::FineGrayEntryScan(N, P, entry, time, status, X, cause, weights, offset, strata, cens_group, kind));
    if (transform == 3) pooled.reset(new survcore::FineGrayEntryScan(N, 0, entry, time, status, X, cause, weights, nullptr, nullptr, cens_group, kind));
    if (!entry) scan.reset(new survcore::FineGrayScan(N, P, time, status, X, cause, weights, offset, strata, cens_group));
  }
  survcore::PshSums S;
  auto sums = [&](const std::vector<double>& at) {
    if (direct) direct->psh(beta, at, S); else survcore::psh_sums(rows_fit, N, P, X, offset, strata, beta, at, S);
  };
  sums(std::vector<double>());
  const std::size_t ne = S.et.size();
  if (ne == 0) return -4;
  std::vector<double> gj;
  if (int rc = psh_transform(transform, S.et, N, time, weights, transform != 3 ? std::vector<double>() : pooled ? pooled->km() : survcore::psh_km(rows_fit, S.et), gj))
    return rc;
  for (double v : gj) if (!std::isfinite(v)) return -4;
  if (one_value(gj)) return -3;
  const std::vector<double> shown = gj;
  gj = psh_centred(gj);
  sums(gj);
  // derivatives of the extended score (n x 2p) in the case weights
  std::vector<double> D;
  if (scan) {
    const std::vector<std::vector<double>> gs = psh_per_stratum(S.st, S.et, gj);
    scan->score_residuals(b, true, D, &gs);
  } else if (ccox) {
    const std::vector<std::vector<double>> gs = psh_per_stratum(S.st, S.et, gj);
    ccox->score_residuals(b, &cf.infl, D, &gs);
  } else if (centry) {
    const std::vector<double>& et = centry->event_times();
    const std::size_t m = et.size();
    std::vector<std::size_t> src(Q);
    std::vector<double> mult(Q * m, 1.0), bq(Q, 0.0);
    for (std::size_t a = 0; a < P; ++a) { src[a] = src[P + a] = a; bq[a] = b[a]; }
    for (std::size_t j = 0; j < m; ++j) {
      const std::size_t k = static_cast<std::size_t>(std::lower_bound(S.et.begin(), S.et.end(), et[j]) - S.et.begin());
      if (k >= ne || S.et[k] != et[j]) return -4;
      for (std::size_t a = 0; a < P; ++a) mult[(P + a) * m + j] = gj[k];
    }
    centry->score_residuals_design(bq, Q, src.data(), mult.data(), D);
  } else {
    std::size_t ng = 1;
    if (cens_group) { ng = 0; for (int i = 0; i < n; ++i) ng = std::max(ng, static_cast<std::size_t>(cens_group[i]) + 1); }
    std::vector<double> eye(Q * Q, 0.0);
    for (std::size_t a = 0; a < Q; ++a) eye[a * Q + a] = 1.0;
    survcore::fg_ij_influence(N, P, entry, time, status, cause, X, weights, offset, strata, cens_group, ng, entry_weights == 1 ? 1 : 0,
                              b, eye.data(), D, &S.et, &gj);
  }
  if (D.size() != N * Q) return -4;
  for (double v : D) if (!std::isfinite(v)) return -4;
  const std::size_t nc = cluster ? static_cast<std::size_t>(n_cluster) : N;
  std::vector<double> C(nc * Q, 0.0), O(Q * Q, 0.0);
  for (std::size_t i = 0; i < N; ++i) {
    const std::size_t c = cluster ? static_cast<std::size_t>(cluster[i]) : i;
    for (std::size_t a = 0; a < Q; ++a) C[c * Q + a] += D[i * Q + a];
  }
  for (std::size_t c = 0; c < nc; ++c)
    for (std::size_t a = 0; a < Q; ++a)
      for (std::size_t bb = 0; bb <= a; ++bb) O[a * Q + bb] += C[c * Q + a] * C[c * Q + bb];
  for (std::size_t a = 0; a < Q; ++a) for (std::size_t bb = a + 1; bb < Q; ++bb) O[a * Q + bb] = O[bb * Q + a];
  if (int rc = psh_finish(P, cs, S.U, S.info, O, term_of, nterm, chi_col, p_col, chi_term, df_term, p_term, chi_glob, p_glob)) return rc;
  const std::size_t ndv = S.ev_id.size();
  if (ndv > N) return -4;
  *nd = static_cast<int>(ndv);
  for (std::size_t q = 0; q < ndv; ++q) {
    rows[q] = S.ev_id[q];
    ev_time[q] = S.ev_time[q];
    g[q] = shown[S.ev_slot[q]];
    for (std::size_t a = 0; a < P; ++a) resid[q * P + a] = S.ev_res[q * P + a];
    residuals_from_scaled(cs, resid + q * P);
  }
  return 0;
} catch (...) { return -9; }
}  // extern "C"


namespace {
int one_spec(int p, int alpha_free, double alpha_value, int baseline, int n_knots, const double* knots, DirectSpec& s) {
  return make_spec(p, 1, &alpha_free, &alpha_value, &baseline, &n_knots, knots, s);
}
int check_subdist(int n, int p, const double* time, const int* cause, const double* X, int interest, const DirectSpec& s) {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!cause || interest < 1) return -1;
  int ne = 0;
  for (int i = 0; i < n; ++i) { if (cause[i] < 0) return -2; ne += cause[i] == interest; }
  if (base_needs_positive_time(s.baseline[0])) for (int i = 0; i < n; ++i) if (!(time[i] > 0.0)) return -2;
  return ne == 0 ? -3 : 0;
}
int check_constrainedK(int n, int p, const double* time, const int* cause, const double* X, int K, const int* family,
                       const DirectSpec& s) {
  if (int rc = check_common(n, p, time, X)) return rc;
  if (!cause || !family || K < 2) return -1;
  if (s.baseline[0] == BASE_WEIBULL || s.baseline[0] == BASE_SPLINE) return -1;
  bool need_pos = base_needs_positive_time(s.baseline[0]);
  for (int k = 0; k < K - 1; ++k) { if (family[k] < 0 || family[k] >= COND_COUNT) return -1; if (family[k] != COND_LOGISTIC) need_pos = true; }
  std::vector<int> cnt(static_cast<std::size_t>(K + 1), 0);
  for (int i = 0; i < n; ++i) { if (cause[i] < 0 || cause[i] > K) return -2; cnt[static_cast<std::size_t>(cause[i])] += 1; }
  if (need_pos) for (int i = 0; i < n; ++i) if (!(time[i] > 0.0)) return -2;
  for (int k = 1; k <= K; ++k) if (cnt[static_cast<std::size_t>(k)] == 0) return -3;
  return 0;
}
// Covariates of the time distributions G_k (sc_constrainedK_fit_cov). wuse, vuse: (K - 1) x nw and
// (K - 1) x nv flags (row k - 2 for cause k) of the columns of W and V used for cause k.
int make_cond_cov(int n_rows, int K, int nw, const double* W, const int* wuse, int nv, const double* V, const int* vuse,
                  CondCovariates& cov, bool missing_ok = false) {   // missing_ok: rows to predict for; their incidence is then missing
  if (nw < 0 || nv < 0 || K < 2) return -1;
  const std::size_t Kc = static_cast<std::size_t>(K - 1);
  cov = CondCovariates();
  cov.wcol.assign(Kc, {});
  cov.vcol.assign(Kc, {});
  if (nw > 0) {
    if (!W || !wuse) return -1;
    if (!missing_ok && !finite_all(W, static_cast<std::size_t>(n_rows) * nw)) return -2;
    cov.W = W; cov.nw = static_cast<std::size_t>(nw);
    for (std::size_t k = 0; k < Kc; ++k)
      for (int j = 0; j < nw; ++j) {
        const int u = wuse[k * static_cast<std::size_t>(nw) + j];
        if (u != 0 && u != 1) return -1;
        if (u) cov.wcol[k].push_back(static_cast<std::size_t>(j));
      }
  }
  if (nv > 0) {
    if (!V || !vuse) return -1;
    if (!missing_ok && !finite_all(V, static_cast<std::size_t>(n_rows) * nv)) return -2;
    cov.V = V; cov.nv = static_cast<std::size_t>(nv);
    for (std::size_t k = 0; k < Kc; ++k)
      for (int j = 0; j < nv; ++j) {
        const int u = vuse[k * static_cast<std::size_t>(nv) + j];
        if (u != 0 && u != 1) return -1;
        if (u) cov.vcol[k].push_back(static_cast<std::size_t>(j));
      }
  }
  return 0;
}
}  // namespace

extern "C" {

// Constrained model with entry, case weights and clusters (ADR-029; docs/PARAM_DIRECT_SIGNATURES.md sec. 4). entry NULL: none;
// weights NULL: 1; cluster NULL: each subject its own cluster. var_model: inverse of the weighted observed information;
// var_robust: sandwich over clusters (Lin & Wei 1989, survcore/sandwich.hpp). With covariates of the G_k and no start values the
// fit uses centred W and V and is expressed for W and V themselves (cond_uncentre); both variances transform with its Jacobian.
int sc_constrainedK_fit2(int n, int p, const double* entry, const double* time, const int* cause, const double* X, int K,
                         const double* weights, int alpha_free, double alpha_value, int baseline, const int* family,
                         int nw, const double* W, const int* wuse, int nv, const double* V, const int* vuse,
                         const int* cluster, int n_cluster, const double* init, int max_iter, double tol,
                         double* theta, double* var_model, double* var_robust, sc_fit_info* info, int threads) try {
  if (threads < 1 || threads > 1024) return -1;
  DirectSpec s;
  if (int rc = one_spec(p, alpha_free, alpha_value, baseline, 0, nullptr, s)) return rc;
  if (int rc = check_constrainedK(n, p, time, cause, X, K, family, s)) return rc;
  if (!theta) return -1;
  CondCovariates cov;
  if (int rc = make_cond_cov(n, K, nw, W, wuse, nv, V, vuse, cov)) return rc;
  const int C = cluster ? n_cluster : n;
  if (cluster) {
    if (n_cluster < 1) return -1;
    for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -1;
  }
  int ne = 0;
  if (entry || weights) {
    std::vector<int> cnt(static_cast<std::size_t>(K + 1), 0);
    for (int i = 0; i < n; ++i) {
      if (entry && (!std::isfinite(entry[i]) || entry[i] < 0.0 || !(time[i] > entry[i]))) return -2;
      if (weights && (!std::isfinite(weights[i]) || weights[i] < 0.0)) return -2;
      if (!weights || weights[i] > 0.0) { ++cnt[static_cast<std::size_t>(cause[i])]; ne += cause[i] != 0; }
    }
    for (int k = 1; k <= K; ++k) if (cnt[static_cast<std::size_t>(k)] == 0) return -3;
  } else {
    for (int i = 0; i < n; ++i) ne += cause[i] != 0;
  }
  const std::vector<int> fam(family, family + (K - 1));
  const bool centred = !cov.empty() && !init;            // fitted with centred covariates (better conditioned)
  std::vector<double> mw(cov.nw, 0.0), mv(cov.nv, 0.0), Wc, Vc;
  if (centred) {
    auto centre = [n](const double* A, std::size_t q, std::vector<double>& mean, std::vector<double>& out) {
      out.assign(A, A + static_cast<std::size_t>(n) * q);
      for (std::size_t j = 0; j < q; ++j) {
        double sm = 0.0;
        for (int i = 0; i < n; ++i) sm += A[static_cast<std::size_t>(i) * q + j];
        mean[j] = sm / n;
        for (int i = 0; i < n; ++i) out[static_cast<std::size_t>(i) * q + j] -= mean[j];
      }
    };
    if (cov.W) { centre(cov.W, cov.nw, mw, Wc); cov.W = Wc.data(); }
    if (cov.V) { centre(cov.V, cov.nv, mv, Vc); cov.V = Vc.data(); }
  }
  std::vector<std::size_t> shares;                       // intercepts gamma_k of the shares, k = 3..K, each before its p coefficients
  for (int k = 3; k <= K; ++k) shares.push_back(s.nparam() + 2 * static_cast<std::size_t>(K - 1) + static_cast<std::size_t>(k - 3) * (static_cast<std::size_t>(p) + 1));
  DirectCentre dc(s, static_cast<std::size_t>(n), X, nullptr, shares);       // covariates far from zero (direct_centre.hpp)
  ConstrainedKModel m(n, time, cause, dc.X(), s, K, fam, cov);
  m.set_threads(threads);
  if (entry || weights) m.set_modifiers(entry, weights, nullptr, nullptr);
  const std::size_t P = m.nparam();
  std::vector<double> st;
  if (init) { if (!finite_all(init, P)) return -2; st.assign(init, init + P); dc.to_centred(st); }   // start values on the scale of W and V
  FitResult f = constrainedK_fit(m, n, time, cause, fam, init ? &st : nullptr, max_iter, tol);
  const bool has_var = f.var.n == P && !(f.flags & FIT_NONFINITE);
  std::vector<double> VR;
  if (var_robust) {
    VR.assign(P * P, 0.0);
    std::vector<double> S(static_cast<std::size_t>(n) * P), U;
    m.scores(f.beta, S.data());
    cluster_sandwich(n, P, S.data(), cluster, C, has_var ? f.var.a.data() : nullptr, VR.data(), U);
  }
  if (centred && f.beta.size() == P) {
    std::vector<double> J;
    cond_uncentre(m, mw, mv, f.beta, J);
    auto jvj = [&J, P](const double* A, double* out) {   // J A J'
      for (std::size_t a = 0; a < P; ++a)
        for (std::size_t b = 0; b < P; ++b) {
          double v = 0.0;
          for (std::size_t c = 0; c < P; ++c) {
            if (J[a * P + c] == 0.0) continue;
            for (std::size_t d = 0; d < P; ++d) if (J[b * P + d] != 0.0) v += J[a * P + c] * A[c * P + d] * J[b * P + d];
          }
          out[a * P + b] = v;
        }
    };
    if (f.var.n == P) { Mat V2(P); jvj(f.var.a.data(), V2.a.data()); f.var = V2; }
    if (var_robust && has_var) { std::vector<double> R2(P * P); jvj(VR.data(), R2.data()); VR = R2; }
  }
  export_fit(f, P, ne, theta, var_model, info);
  if (var_robust) for (std::size_t j = 0; j < P * P; ++j) var_robust[j] = VR[j];
  uncentre(dc, P, theta, has_var ? var_model : nullptr, has_var ? var_robust : nullptr, nullptr);
  return 0;
} catch (...) { return -9; }

int sc_constrainedK_fit_cov(int n, int p, const double* time, const int* cause, const double* X, int K,
                            int alpha_free, double alpha_value, int baseline, const int* family,
                            int nw, const double* W, const int* wuse, int nv, const double* V, const int* vuse,
                            const double* init, int max_iter, double tol,
                            double* theta, double* var, sc_fit_info* info) try {
  return sc_constrainedK_fit2(n, p, nullptr, time, cause, X, K, nullptr, alpha_free, alpha_value, baseline, family, nw, W, wuse,
                              nv, V, vuse, nullptr, 0, init, max_iter, tol, theta, var, nullptr, info, survcore::kDirectThreads);
} catch (...) { return -9; }

int sc_constrainedK_fit(int n, int p, const double* time, const int* cause, const double* X, int K,
                        int alpha_free, double alpha_value, int baseline, const int* family,
                        const double* init, int max_iter, double tol,
                        double* theta, double* var, sc_fit_info* info) try {
  return sc_constrainedK_fit_cov(n, p, time, cause, X, K, alpha_free, alpha_value, baseline, family, 0, nullptr, nullptr,
                                 0, nullptr, nullptr, init, max_iter, tol, theta, var, info);
} catch (...) { return -9; }

int sc_constrainedK_eval_cov(int n, int p, const double* time, const int* cause, const double* X, int K,
                             int alpha_free, double alpha_value, int baseline, const int* family,
                             int nw, const double* W, const int* wuse, int nv, const double* V, const int* vuse,
                             const double* theta, double* loglik, double* grad, double* info_matrix) try {
  DirectSpec s;
  if (int rc = one_spec(p, alpha_free, alpha_value, baseline, 0, nullptr, s)) return rc;
  if (int rc = check_constrainedK(n, p, time, cause, X, K, family, s); rc != 0 && rc != -3) return rc;
  if (!theta) return -1;
  CondCovariates cov;
  if (int rc = make_cond_cov(n, K, nw, W, wuse, nv, V, vuse, cov)) return rc;
  ConstrainedKModel m(n, time, cause, X, s, K, std::vector<int>(family, family + (K - 1)), cov);
  Eval ev;
  m.eval(std::vector<double>(theta, theta + m.nparam()), ev, true);
  export_eval(ev, m.nparam(), loglik, grad, info_matrix);
  return 0;
} catch (...) { return -9; }

int sc_constrainedK_eval(int n, int p, const double* time, const int* cause, const double* X, int K,
                         int alpha_free, double alpha_value, int baseline, const int* family,
                         const double* theta, double* loglik, double* grad, double* info_matrix) try {
  return sc_constrainedK_eval_cov(n, p, time, cause, X, K, alpha_free, alpha_value, baseline, family, 0, nullptr, nullptr,
                                  0, nullptr, nullptr, theta, loglik, grad, info_matrix);
} catch (...) { return -9; }

int sc_constrainedK_predict_cov(int p, int K, int alpha_free, double alpha_value, int baseline, const int* family,
                                int nw, const int* wuse, int nv, const int* vuse,
                                const double* theta, const double* var, int k, int average, int n_new, const double* Xnew,
                                const double* Wnew, const double* Vnew,
                                int nt, const double* times, double* out_cif, double* out_se) try {
  DirectSpec s;
  if (int rc = one_spec(p, alpha_free, alpha_value, baseline, 0, nullptr, s)) return rc;
  if (!theta || !family || !times || !out_cif || n_new <= 0 || nt <= 0 || K < 2 || k < 1 || k > K || (p > 0 && !Xnew)) return -1;
  for (int j = 0; j < K - 1; ++j) if (family[j] < 0 || family[j] >= COND_COUNT) return -1;
  if (out_se && !var) return -1;
  CondCovariates cov;
  if (int rc = make_cond_cov(n_new, K, nw, Wnew, wuse, nv, Vnew, vuse, cov, true)) return rc;
  std::vector<double> dummy_t(1, 0.0); std::vector<int> dummy_c(1, 0);
  ConstrainedKModel m(0, dummy_t.data(), dummy_c.data(), Xnew, s, K, std::vector<int>(family, family + (K - 1)), cov);
  const std::size_t P = m.nparam();
  const std::vector<double> th(theta, theta + P);
  const std::size_t nws = cov.W ? cov.nw : 0, nvs = cov.V ? cov.nv : 0;
  auto wr = [&](int i) { return cov.W ? cov.W + static_cast<std::size_t>(i) * nws : nullptr; };
  auto vr = [&](int i) { return cov.V ? cov.V + static_cast<std::size_t>(i) * nvs : nullptr; };
  std::vector<double> g;
  if (average) {                                         // mean over the rows; delta method for the mean
    std::vector<double> gs(P);
    for (int t = 0; t < nt; ++t) {
      double Fs = 0.0;
      std::fill(gs.begin(), gs.end(), 0.0);
      for (int i = 0; i < n_new; ++i) {
        Fs += m.cifk_grad(th, k, Xnew + static_cast<std::size_t>(i) * p, times[t], g, wr(i), vr(i));
        for (std::size_t a = 0; a < P; ++a) gs[a] += g[a];
      }
      out_cif[t] = Fs / n_new;
      if (out_se) {
        double v = 0.0;
        for (std::size_t a = 0; a < P; ++a) { if (gs[a] == 0.0) continue; for (std::size_t b = 0; b < P; ++b) v += gs[a] * var[a * P + b] * gs[b]; }
        v /= static_cast<double>(n_new) * n_new;
        out_se[t] = v >= 0.0 ? std::sqrt(v) : std::numeric_limits<double>::quiet_NaN();
      }
    }
    return 0;
  }
  for (int i = 0; i < n_new; ++i)
    for (int t = 0; t < nt; ++t) {
      const double F = m.cifk_grad(th, k, Xnew + static_cast<std::size_t>(i) * p, times[t], g, wr(i), vr(i));
      out_cif[static_cast<std::size_t>(i) * nt + t] = F;
      if (out_se) {
        double v = 0.0;
        for (std::size_t a = 0; a < P; ++a) { if (g[a] == 0.0) continue; for (std::size_t b = 0; b < P; ++b) v += g[a] * var[a * P + b] * g[b]; }
        out_se[static_cast<std::size_t>(i) * nt + t] = v >= 0.0 ? std::sqrt(v) : std::numeric_limits<double>::quiet_NaN();
      }
    }
  return 0;
} catch (...) { return -9; }

// Exponential limit of the time distributions of a constrained fit (cond_at_limit, directcif_constrained.hpp): par holds (a_j, b_j) of
// m distributions with the families family[j]; at_limit[j] = 1 when the modified logistic form j has reached its limit, else 0.
int sc_cond_limit(int m, const int* family, const double* par, int* at_limit) try {
  if (m <= 0 || !family || !par || !at_limit) return -1;
  for (int j = 0; j < m; ++j) if (family[j] < 0 || family[j] >= COND_COUNT) return -1;
  if (!finite_all(par, 2 * static_cast<std::size_t>(m))) return -2;
  for (int j = 0; j < m; ++j) at_limit[j] = cond_at_limit(family[j], par[2 * static_cast<std::size_t>(j)], par[2 * static_cast<std::size_t>(j) + 1]) ? 1 : 0;
  return 0;
} catch (...) { return -9; }

int sc_constrainedK_predict(int p, int K, int alpha_free, double alpha_value, int baseline, const int* family,
                            const double* theta, const double* var, int k, int average, int n_new, const double* Xnew,
                            int nt, const double* times, double* out_cif, double* out_se) try {
  return sc_constrainedK_predict_cov(p, K, alpha_free, alpha_value, baseline, family, 0, nullptr, 0, nullptr, theta, var, k,
                                     average, n_new, Xnew, nullptr, nullptr, nt, times, out_cif, out_se);
} catch (...) { return -9; }

int sc_subdist_fit(int n, int p, const double* time, const int* cause, const double* X, int interest,
                   int alpha_free, double alpha_value, int baseline, int n_knots, const double* knots, int grid,
                   const double* init, int max_iter, double tol,
                   double* theta, double* var_robust, double* var_model, sc_fit_info* info, int* n_support) try {
  DirectSpec s;
  if (int rc = one_spec(p, alpha_free, alpha_value, baseline, n_knots, knots, s)) return rc;
  if (int rc = check_subdist(n, p, time, cause, X, interest, s)) return rc;
  if (!theta || grid < 0) return -1;
  const std::size_t P = s.nparam();
  std::vector<int> c12(n);
  int ne = 0;
  for (int i = 0; i < n; ++i) { c12[i] = cause[i] == 0 ? 0 : (cause[i] == interest ? 1 : 2); ne += c12[i] == 1; }
  SubdistCIFModel m(n, time, c12.data(), X, s, 1, grid);
  std::vector<double> st;
  if (init) { if (!finite_all(init, P)) return -2; st.assign(init, init + P); }
  const SubdistFit f = subdist_fit(m, n, time, c12.data(), init ? &st : nullptr, max_iter, tol);
  export_fit(f.fit, P, ne, theta, var_robust, info);
  if (var_model) for (std::size_t j = 0; j < P * P; ++j) var_model[j] = f.var_model.n == P ? f.var_model.a[j] : std::numeric_limits<double>::quiet_NaN();
  if (n_support) *n_support = static_cast<int>(m.n_support());
  return 0;
} catch (...) { return -9; }

int sc_subdist_var_ipcw(int n, int p, const double* time, const int* cause, const double* X, int interest,
                        int alpha_free, double alpha_value, int baseline, int n_knots, const double* knots,
                        const double* theta, const double* var_model, double* var) try {
  DirectSpec s;
  if (int rc = one_spec(p, alpha_free, alpha_value, baseline, n_knots, knots, s)) return rc;
  if (int rc = check_subdist(n, p, time, cause, X, interest, s)) return rc;
  if (!theta || !var_model || !var) return -1;
  const std::size_t P = s.nparam();
  if (!finite_all(theta, P) || !finite_all(var_model, P * P)) return -2;
  std::vector<int> c12(n);
  for (int i = 0; i < n; ++i) c12[i] = cause[i] == 0 ? 0 : (cause[i] == interest ? 1 : 2);
  SubdistCIFModel m(n, time, c12.data(), X, s, 1, 0);
  Mat M;
  if (!m.meat_ipcw(std::vector<double>(theta, theta + P), M)) return -4;
  std::vector<double> AM(P * P, 0.0);
  for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b) { double v = 0.0; for (std::size_t c = 0; c < P; ++c) v += var_model[a * P + c] * M(c, b); AM[a * P + b] = v; }
  for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b) { double v = 0.0; for (std::size_t c = 0; c < P; ++c) v += AM[a * P + c] * var_model[c * P + b]; var[a * P + b] = v; }
  return 0;
} catch (...) { return -9; }

int sc_subdist_eval(int n, int p, const double* time, const int* cause, const double* X, int interest,
                    int alpha_free, double alpha_value, int baseline, int n_knots, const double* knots, int grid,
                    const double* theta, double* loglik, double* grad, double* info_matrix) try {
  DirectSpec s;
  if (int rc = one_spec(p, alpha_free, alpha_value, baseline, n_knots, knots, s)) return rc;
  if (int rc = check_subdist(n, p, time, cause, X, interest, s); rc != 0 && rc != -3) return rc;
  if (!theta || grid < 0) return -1;
  SubdistCIFModel m(n, time, cause, X, s, interest, grid);
  Eval ev;
  m.eval(std::vector<double>(theta, theta + s.nparam()), ev, true);
  export_eval(ev, s.nparam(), loglik, grad, info_matrix);
  return 0;
} catch (...) { return -9; }

// Two causes (Shi, Cheng & Jeong 2013): the model for K causes with K = 2, whose parameters are the cause 1 block and (a_2, b_2).
int sc_constrained_fit(int n, int p, const double* time, const int* cause, const double* X,
                       int alpha_free, double alpha_value, int baseline, int family,
                       const double* init, int max_iter, double tol,
                       double* theta, double* var, sc_fit_info* info) try {
  return sc_constrainedK_fit(n, p, time, cause, X, 2, alpha_free, alpha_value, baseline, &family, init, max_iter, tol, theta, var, info);
} catch (...) { return -9; }

int sc_constrained_eval(int n, int p, const double* time, const int* cause, const double* X,
                        int alpha_free, double alpha_value, int baseline, int family,
                        const double* theta, double* loglik, double* grad, double* info_matrix) try {
  return sc_constrainedK_eval(n, p, time, cause, X, 2, alpha_free, alpha_value, baseline, &family, theta, loglik, grad, info_matrix);
} catch (...) { return -9; }

int sc_constrained_predict(int p, int alpha_free, double alpha_value, int baseline, int family,
                           const double* theta, const double* var, int k, int n_new, const double* Xnew,
                           int nt, const double* times, double* out_cif, double* out_se) try {
  return sc_constrainedK_predict(p, 2, alpha_free, alpha_value, baseline, &family, theta, var, k, 0, n_new, Xnew, nt, times, out_cif, out_se);
} catch (...) { return -9; }

}  // extern "C"

// ---------------------------------------------------------------------------------------------
// Phase 2c: curves for plotting -- averaged predictions and bootstrap intervals
// ---------------------------------------------------------------------------------------------
namespace {
// mean over the rows of Xnew of the CIF and of its gradient; delta-method standard error of the mean
template <class Model>
void mean_curve(const Model& m, int which, std::size_t P, const std::vector<double>& th, const double* var, int p, int n_new,
                const double* Xnew, int nt, const double* times, double* out_cif, double* out_se) {
  std::vector<double> g, gs(P);
  for (int t = 0; t < nt; ++t) {
    double Fs = 0.0;
    std::fill(gs.begin(), gs.end(), 0.0);
    for (int i = 0; i < n_new; ++i) {
      const double* x = Xnew + static_cast<std::size_t>(i) * p;
      const double F = m.cif_grad(th, which, x, times[t], g);
      Fs += F;
      for (std::size_t a = 0; a < P; ++a) gs[a] += g[a];
    }
    Fs /= n_new;
    for (double& v : gs) v /= n_new;
    out_cif[t] = Fs;
    if (out_se) {
      double v = 0.0;
      for (std::size_t a = 0; a < P; ++a) { if (gs[a] == 0.0) continue; for (std::size_t b = 0; b < P; ++b) v += gs[a] * var[a * P + b] * gs[b]; }
      out_se[t] = v >= 0.0 ? std::sqrt(v) : std::numeric_limits<double>::quiet_NaN();
    }
  }
}

double step_at(const std::vector<double>& x, const std::vector<double>& y, double at) {
  const std::size_t k = static_cast<std::size_t>(std::upper_bound(x.begin(), x.end(), at) - x.begin());
  return k == 0 ? 0.0 : y[k - 1];
}

// CIF of `interest` at `times` for the rows of Xnew (or their mean when average) from one data set.
// model 0: Fine-Gray; 1: cause-specific Cox. adjust = 0: no covariates (all coefficients zero).
// Returns false when the model cannot be fitted to these data.
bool cif_once(int model, int n, int p, const double* time, const int* cause, const double* X, const double* off,
              const double* offc, int K, int interest, int ties,
              int product_limit, int adjust, int n_new, const double* Xnew, const double* offn, const double* offcn,
              int average, int nt, const double* times, std::vector<double>& out) {
  const int rows = average ? 1 : n_new;
  out.assign(static_cast<std::size_t>(rows) * nt, 0.0);
  sc_fit_info info;
  const std::size_t room = static_cast<std::size_t>(std::max(p, 1));          // never empty: an offset alone has p = 0
  std::vector<double> beta(room * (model == 1 ? K : 1), 0.0), v(room * room);
  if (model == 0) {
    if (adjust) {
      std::vector<double> vr(static_cast<std::size_t>(p) * p);
      if (sc_finegray(n, p, time, cause, X, interest, 50, 1e-10, beta.data(), v.data(), vr.data(), &info) != 0) return false;
    }
    std::vector<double> bt(n), bh(n);
    int m = 0;
    std::vector<double> zref(p, 0.0);               // baseline at the column means: at 0 it can overflow for a covariate far from 0
    for (int i = 0; i < n; ++i) for (int j = 0; j < p; ++j) zref[j] += X[static_cast<std::size_t>(i) * p + j] / n;
    if (sc_finegray_baseline(n, p, time, cause, X, interest, beta.data(), zref.data(), bt.data(), bh.data(), &m) != 0) return false;
    bt.resize(m); bh.resize(m);
    for (int i = 0; i < n_new; ++i) {
      double lp = 0.0;
      for (int j = 0; j < p; ++j) lp += (Xnew[static_cast<std::size_t>(i) * p + j] - zref[j]) * beta[j];
      survcore::limit_predictors(1, &lp);
      const double r = std::exp(lp);
      for (int t = 0; t < nt; ++t) {
        const double F = -std::expm1(-step_at(bt, bh, times[t]) * r);
        if (average) out[t] += F / n_new; else out[static_cast<std::size_t>(i) * nt + t] = F;
      }
    }
  } else {
    std::vector<int> st(n);
    std::vector<double> offk;
    if (adjust)
      for (int k = 0; k < K; ++k) {
        for (int i = 0; i < n; ++i) st[i] = cause[i] == k + 1;
        const bool has_off = cause_offset(n, k, off, offc, offk);
        if (sc_coxph_ext(n, p, nullptr, time, st.data(), nullptr, X, nullptr, has_off ? offk.data() : nullptr, ties, 50, 1e-10,
                         beta.data() + static_cast<std::size_t>(k) * p, v.data(), &info) != 0)
          return false;
      }
    std::vector<double> grid(n), cif;
    cif.assign(static_cast<std::size_t>(n_new) * nt * K, 0.0);
    int m = 0;
    if (sc_csc_cif(n, p, time, cause, X, off, offc, K, beta.data(), ties, n_new, Xnew, offn, offcn, product_limit, nt, times, grid.data(), cif.data(), &m, nullptr) != 0) return false;
    for (int t = 0; t < nt; ++t)
      for (int i = 0; i < n_new; ++i) {
        const double F = cif[(static_cast<std::size_t>(i) * nt + t) * K + (interest - 1)];
        if (average) out[t] += F / n_new; else out[static_cast<std::size_t>(i) * nt + t] = F;
      }
  }
  return true;
}
}  // namespace

extern "C" {

int sc_directcif_predict_mean(int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline,
                              const int* n_knots, const double* knots, const double* theta, const double* var, int k,
                              int n_new, const double* Xnew, int nt, const double* times, double* out_cif, double* out_se) try {
  return sc_directcif_predict2(p, K, alpha_free, alpha_value, baseline, n_knots, knots, 0, nullptr, theta, var, k, n_new, Xnew,
                               nullptr, nullptr, nt, times, 1, out_cif, out_se);
} catch (...) { return -9; }

// ---- model-based restricted mean time lost of the direct models (direct_rmtl.hpp: Conner & Trinquart 2021, sec. 2 and
// Appendix 1, RMTL_k(tau) = int_0^tau F_k; delta method of Jeong & Fine 2007, eq. (5.1)) ----
namespace {
bool rmtl_taus_ok(int nt, const double* taus) {
  if (nt <= 0 || !taus) return false;
  for (int j = 0; j < nt; ++j) if (!std::isfinite(taus[j]) || taus[j] < 0.0) return false;
  return true;
}
}  // namespace

// RMTL of cause k from a fit of sc_directcif_fit2 (joint or weighted); arguments as sc_directcif_predict2 with the horizons
// taus (finite, >= 0) in place of the times.
int sc_directcif_rmtl2(int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline,
                       const int* n_knots, const double* knots, int nv, const int* vuse,
                       const double* theta, const double* var, int k, int n_new, const double* Xnew,
                       const double* offset_new, const double* Vnew, int nt, const double* taus, int average,
                       double* out, double* out_se) try {
  DirectSpec s;
  if (int rc = make_spec(p, K, alpha_free, alpha_value, baseline, n_knots, knots, s)) return rc;
  if (nv < 0 || (nv > 0 && (!vuse || !Vnew))) return -1;
  if (nv > 0 && set_vspec(s, nv, vuse)) return -1;
  if (!theta || !out || n_new <= 0 || !rmtl_taus_ok(nt, taus) || k < 1 || k > K || (p > 0 && !Xnew)) return -1;
  if (average != 0 && average != 1) return -1;
  if (out_se && !var) return -1;
  const std::size_t P = s.nparam();
  std::vector<double> dummy_t(1, 0.0); std::vector<int> dummy_c(1, 0);
  DirectCIFModel m(0, dummy_t.data(), dummy_c.data(), Xnew, s);
  const std::vector<double> th(theta, theta + P);
  std::vector<double> breaks;                            // exp of the knots of a spline baseline of cause k (log time)
  for (double kn : s.knots[static_cast<std::size_t>(k - 1)]) breaks.push_back(std::exp(kn));
  rmtl_rows([&](int i, double t, std::vector<double>& g) {
              const std::size_t ii = static_cast<std::size_t>(i);
              const double off = offset_new ? offset_new[ii * K + (k - 1)] : 0.0;
              return m.cif_grad(th, k - 1, Xnew + ii * p, t, g, off, nv > 0 ? Vnew + ii * nv : nullptr);
            },
            P, n_new, nt, taus, breaks, average, var, out, out_se);
  return 0;
} catch (...) { return -9; }

// RMTL of cause k from a fit of the constrained model with K >= 2 causes (sc_constrainedK_fit2 / _cov); arguments as
// sc_constrainedK_predict_cov with the horizons taus in place of the times.
int sc_constrainedK_rmtl_cov(int p, int K, int alpha_free, double alpha_value, int baseline, const int* family,
                             int nw, const int* wuse, int nv, const int* vuse,
                             const double* theta, const double* var, int k, int average, int n_new, const double* Xnew,
                             const double* Wnew, const double* Vnew, int nt, const double* taus, double* out,
                             double* out_se) try {
  DirectSpec s;
  if (int rc = one_spec(p, alpha_free, alpha_value, baseline, 0, nullptr, s)) return rc;
  if (!theta || !family || !out || n_new <= 0 || !rmtl_taus_ok(nt, taus) || K < 2 || k < 1 || k > K || (p > 0 && !Xnew)) return -1;
  for (int j = 0; j < K - 1; ++j) if (family[j] < 0 || family[j] >= COND_COUNT) return -1;
  if (average != 0 && average != 1) return -1;
  if (out_se && !var) return -1;
  CondCovariates cov;
  if (int rc = make_cond_cov(n_new, K, nw, Wnew, wuse, nv, Vnew, vuse, cov, true)) return rc;
  std::vector<double> dummy_t(1, 0.0); std::vector<int> dummy_c(1, 0);
  ConstrainedKModel m(0, dummy_t.data(), dummy_c.data(), Xnew, s, K, std::vector<int>(family, family + (K - 1)), cov);
  const std::size_t P = m.nparam();
  const std::vector<double> th(theta, theta + P);
  const std::size_t nws = cov.W ? cov.nw : 0, nvs = cov.V ? cov.nv : 0;
  rmtl_rows([&](int i, double t, std::vector<double>& g) {
              const std::size_t ii = static_cast<std::size_t>(i);
              return m.cifk_grad(th, k, Xnew + ii * p, t, g, cov.W ? cov.W + ii * nws : nullptr, cov.V ? cov.V + ii * nvs : nullptr);
            },
            P, n_new, nt, taus, std::vector<double>(), average, var, out, out_se);
  return 0;
} catch (...) { return -9; }

// RMTL of cause k (1, 2) from a fit of the two-cause constrained model (sc_constrained_fit); arguments as
// sc_constrained_predict with the horizons taus in place of the times, plus average as sc_constrainedK_rmtl_cov.
int sc_constrained_rmtl(int p, int alpha_free, double alpha_value, int baseline, int family,
                        const double* theta, const double* var, int k, int average, int n_new, const double* Xnew,
                        int nt, const double* taus, double* out, double* out_se) try {
  return sc_constrainedK_rmtl_cov(p, 2, alpha_free, alpha_value, baseline, &family, 0, nullptr, 0, nullptr, theta, var, k, average, n_new, Xnew,
                                  nullptr, nullptr, nt, taus, out, out_se);
} catch (...) { return -9; }

int sc_constrained_predict_mean(int p, int alpha_free, double alpha_value, int baseline, int family, const double* theta,
                                const double* var, int k, int n_new, const double* Xnew, int nt, const double* times,
                                double* out_cif, double* out_se) try {
  return sc_constrainedK_predict(p, 2, alpha_free, alpha_value, baseline, &family, theta, var, k, 1, n_new, Xnew, nt, times, out_cif, out_se);
} catch (...) { return -9; }

int sc_cif_bootstrap(int model, int n, int p, const double* time, const int* cause, const double* X, const double* offset,
                     const double* offset_cause, int K, int interest,
                     int ties, int product_limit, int adjust, int n_new, const double* Xnew, const double* offset_new,
                     const double* offset_cause_new, int average, int nt,
                     const double* times, int B, unsigned long long seed, double level,
                     double* out_est, double* out_se, double* out_lower, double* out_upper, int* n_ok) try {
  if (int rc = check_common(n, p, time, X)) return rc;
  if ((model != 0 && model != 1) || !cause || K < 1 || interest < 1 || interest > K || n_new <= 0 || nt <= 0 || !times ||
      !out_est || B < 0 || !(level > 0.0 && level < 1.0) || (p > 0 && !Xnew)) return -1;
  if (adjust && p == 0 && !offset && !offset_cause) return -1;                  // offsets alone are a model
  for (int i = 0; i < n; ++i) if (cause[i] < 0 || cause[i] > K) return -2;
  if ((offset && !finite_all(offset, n)) || (offset_cause && !finite_all(offset_cause, static_cast<std::size_t>(K) * n)) ||
      (offset_new && !finite_all(offset_new, n_new)) ||
      (offset_cause_new && !finite_all(offset_cause_new, static_cast<std::size_t>(K) * n_new)))
    return -2;
  // reserved (-8): an offset for the Fine-Gray model (built with fg in R4-R6) and an offset without covariates
  if ((offset || offset_cause || offset_new || offset_cause_new) && (model == 0 || !adjust)) return -8;
  // without covariates the models are fitted with one column of zeros and coefficient zero
  const int pe = adjust ? p : 1;
  std::vector<double> X0, Xn0;
  const double* Xu = X; const double* Xnu = Xnew;
  if (!adjust) { X0.assign(n, 0.0); Xn0.assign(n_new, 0.0); Xu = X0.data(); Xnu = Xn0.data(); }
  std::vector<double> est;
  if (!cif_once(model, n, pe, time, cause, Xu, offset, offset_cause, K, interest, ties, product_limit, adjust, n_new, Xnu,
                offset_new, offset_cause_new, average, nt, times, est)) return -4;
  const std::size_t cells = est.size();
  for (std::size_t j = 0; j < cells; ++j) out_est[j] = est[j];
  if (n_ok) *n_ok = 0;
  if (B == 0) return 0;
  std::vector<double> rep;
  std::vector<std::vector<double>> draws(cells);
  std::vector<double> tb(n), Xb(static_cast<std::size_t>(n) * pe);
  std::vector<int> cb(n);
  std::vector<double> ob(offset ? n : 0), ocb(offset_cause ? static_cast<std::size_t>(K) * n : 0);   // resampled offsets
  std::uint64_t s = seed;
  int ok = 0;
  for (int b = 0; b < B; ++b) {
    for (int i = 0; i < n; ++i) {
      const std::size_t j = draw_index(s, static_cast<std::size_t>(n));
      tb[i] = time[j]; cb[i] = cause[j];
      if (offset) ob[i] = offset[j];
      if (offset_cause) for (int k = 0; k < K; ++k) ocb[static_cast<std::size_t>(k) * n + i] = offset_cause[static_cast<std::size_t>(k) * n + j];
      for (int q = 0; q < pe; ++q) Xb[static_cast<std::size_t>(i) * pe + q] = Xu[j * pe + q];
    }
    if (!cif_once(model, n, pe, tb.data(), cb.data(), Xb.data(), offset ? ob.data() : nullptr, offset_cause ? ocb.data() : nullptr, K,
                  interest, ties, product_limit, adjust, n_new, Xnu, offset_new, offset_cause_new, average, nt, times, rep))
      continue;
    if (!std::all_of(rep.begin(), rep.end(), [](double v) { return std::isfinite(v); })) continue;
    ++ok;
    for (std::size_t j = 0; j < cells; ++j) draws[j].push_back(rep[j]);
  }
  if (n_ok) *n_ok = ok;
  const double a = (1.0 - level) / 2.0;
  auto quant = [](const std::vector<double>& v, double pr) {          // type 7 of Hyndman & Fan (1996)
    const double h = (v.size() - 1) * pr;
    const std::size_t lo = static_cast<std::size_t>(std::floor(h));
    const std::size_t hi = std::min(lo + 1, v.size() - 1);
    return v[lo] + (h - lo) * (v[hi] - v[lo]);
  };
  for (std::size_t j = 0; j < cells; ++j) {
    std::vector<double>& v = draws[j];
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (v.size() < 2) { if (out_se) out_se[j] = nan; if (out_lower) out_lower[j] = nan; if (out_upper) out_upper[j] = nan; continue; }
    double m1 = 0.0, m2 = 0.0;
    for (double x : v) m1 += x;
    m1 /= v.size();
    for (double x : v) m2 += (x - m1) * (x - m1);
    if (out_se) out_se[j] = std::sqrt(m2 / (v.size() - 1));
    std::sort(v.begin(), v.end());
    if (out_lower) out_lower[j] = quant(v, a);
    if (out_upper) out_upper[j] = quant(v, 1.0 - a);
  }
  return 0;
} catch (...) { return -9; }

}  // extern "C"
