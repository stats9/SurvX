// survcore C API: parametric survival models, cumulative incidence from parametric cause-specific
// hazards, and the kernel-smoothed hazard. See survcore/parametric.hpp and survcore/hazard.hpp.
#include "survcore/fp_contract.h"
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>
#include "survcore/scaling.hpp"
#include "survcore/survcore.h"
#include "survcore/hazard.hpp"
#include "survcore/parametric.hpp"
#include "survcore/parallel.hpp"
#include "survcore/cure.hpp"
#include "survcore/interval.hpp"
#include "survcore/frailty.hpp"
#include "survcore/sandwich.hpp"

using namespace survcore;

namespace {
const double kNaN = std::numeric_limits<double>::quiet_NaN();

bool spec_of(int dist, int aft, int p, int nk, const double* knots, ParSpec& sp) {
  sp.dist = dist; sp.aft = aft; sp.p = p;
  sp.knots.assign(knots && nk > 0 ? knots : nullptr, knots && nk > 0 ? knots + nk : nullptr);
  return sp.valid();
}

// one predicted quantity of a single model at a covariate row: 0 survival, 1 hazard, 2 cumulative
// hazard, 3 quantile (t = probability), 4 restricted mean survival time (t = tau)
double par_quantity(const ParSpec& sp, const std::vector<double>& th, const double* x, double t, int type) {
  switch (type) {
    case 0: return std::exp(-par_hazard(sp, th, x, t).H);
    case 1: return std::exp(par_hazard(sp, th, x, t).logh);
    case 2: return par_hazard(sp, th, x, t).H;
    case 3: return par_quantile(sp, th, x, t);
    default: return par_rmst(sp, th, x, t);
  }
}

// residual of one subject from its fitted cumulative hazard H (minus that at entry) and status d:
// 0 Cox-Snell H, 1 martingale d - H, 2 deviance sign(M) sqrt(-2 {M + d log(d - M)}); 3 the deviance
// residual from the martingale residual given in place of H, 4 the Cox-Snell residual d - M from it
double hazard_residual(int type, double H, int d) {
  if (type == 0) return H;
  if (type == 4) return static_cast<double>(d) - H;
  const double M = type == 3 ? H : static_cast<double>(d) - H;
  if (type == 1) return M;
  double v;
  if (d == 1 && std::fabs(M) < 0.01) {   // -2 {M + log(1 - M)} = M^2 (1 + 2 M / 3 + 2 M^2 / 4 + ...): no digits are lost near zero
    double s = 0.0;
    for (int k = 10; k >= 2; --k) s = s * M + 2.0 / static_cast<double>(k);
    v = M * M * s;
  } else {
    v = -2.0 * (M + (d == 1 ? std::log(std::fmax(static_cast<double>(d) - M, 1e-300)) : 0.0));
  }
  return (M > 0 ? 1.0 : M < 0 ? -1.0 : 0.0) * std::sqrt(std::fmax(v, 0.0));   // v >= 0; below zero only by rounding (d = 0, M = 1e-17)
}
// parameters (b0, b, shape) of one subject from theta = (b0, b, shape, zeta) of sc_par_fit2: the offset is added to b0 and
// shape j gets sum_c vuse[j, c] v[c] zeta_jc (layout of the zeta parameters as in ParData)
void subject_theta(const ParSpec& sp, int nv, const int* vuse, const std::vector<double>& th, double off, const double* v,
                   std::vector<double>& out) {
  const int P0 = sp.npar(), ns = sp.nshape();
  out.assign(th.begin(), th.begin() + P0);
  out[0] += off;
  if (!vuse || nv <= 0 || !v) return;
  int k = P0;
  for (int j = 0; j < ns; ++j)
    for (int c = 0; c < nv; ++c)
      if (vuse[j * nv + c]) out[1 + sp.p + j] += v[c] * th[k++];
}
bool vuse_ok(int ns, int nv, const int* vuse, int& nz) {
  nz = 0;
  if (nv < 0) return false;
  if (!vuse) return true;
  for (int j = 0; j < ns * nv; ++j) { if (vuse[j] != 0 && vuse[j] != 1) return false; nz += vuse[j]; }
  return true;
}
bool residual_input_ok(int n, const double* time, const int* status, int type, const double* out) {
  return n > 0 && time && status && out && type >= 0 && type <= 2;
}
}  // namespace

extern "C" {

int sc_par_fit(int n, int p, int dist, int aft, int nk, const double* knots, const double* entry, const double* time,
               const int* status, const double* X, const double* init, int max_iter, double tol, double* theta,
               double* var, sc_fit_info* info) try {
  ParSpec sp;
  if (n <= 0 || p < 0 || !time || !status || (p > 0 && !X) || !spec_of(dist, aft, p, nk, knots, sp)) return -1;
  int events = 0;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(time[i]) || !(time[i] > 0.0)) return -2;
    if (entry && (!std::isfinite(entry[i]) || entry[i] < 0.0 || entry[i] >= time[i])) return -2;
    for (int j = 0; j < p; ++j) if (!std::isfinite(X[static_cast<std::size_t>(i) * p + j])) return -2;
    if (status[i]) ++events;
  }
  if (!events) return -3;
  const ColumnScale cs = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(p), X);   // scaling.hpp
  ParData dat; dat.n = n; dat.entry = entry; dat.time = time; dat.status = status; dat.X = cs.data(X);
  ParUnit unit; unit.set(sp, dat);
  ParModel m{sp, dat}; m.prepare();
  std::vector<double> start = init ? std::vector<double>(init, init + sp.npar()) : par_start(sp, dat);
  if (init) { coef_to_scaled(cs, 1, start.data()); unit.theta_to(sp, start.size(), start.data()); }
  if (!init && sp.dist == PD_GENGAMMA) {
    // start from the Weibull AFT fit, which is the generalized gamma with Q = 1
    ParSpec w = sp; w.dist = PD_WEIBULL; w.knots.clear();
    ParModel mw{w, dat}; mw.prepare();
    FitResult rw = par_newton(mw, par_start(w, dat), max_iter, tol);
    if (std::isfinite(rw.ll)) { start.assign(rw.beta.begin(), rw.beta.end()); start.push_back(1.0); }
  }
  FitResult r = par_newton(m, start, max_iter, tol);
  flag_monotone(r, n, p, dat.X, 1);
  flag_flat(r, sp, dat);
  const std::size_t P = sp.npar();
  for (std::size_t j = 0; j < P; ++j) theta[j] = r.beta[j];
  if (var) for (std::size_t j = 0; j < P * P; ++j) var[j] = r.var.n == P ? r.var.a[j] : kNaN;
  unit.theta_from(sp, sp.npar(), theta);
  coef_from_scaled(cs, 1, theta);
  unit.var_from(sp, P, P, var);
  var_from_scaled(cs, 1, P, var);
  if (info) {
    info->loglik_init = unit.loglik_from(dat, r.ll_init); info->loglik = unit.loglik_from(dat, r.ll); info->grad_maxabs = r.grad_maxabs;
    info->iterations = r.iterations; info->converged = r.converged; info->flags = r.flags; info->n_events = events;
  }
  return 0;
} catch (...) { return -9; }

int sc_par_fit_ic(int n, int p, int dist, int aft, int nk, const double* knots, const double* time, const double* time2,
                  const int* type, const double* X, const double* init, int max_iter, double tol, double* theta,
                  double* var, sc_fit_info* info) try {
  ParSpec sp;
  if (n <= 0 || p < 0 || !time || !time2 || !type || (p > 0 && !X) || !spec_of(dist, aft, p, nk, knots, sp)) return -1;
  int events = 0;
  for (int i = 0; i < n; ++i) {
    const int ty = type[i];
    if (ty < 0 || ty > 3) return -1;
    if (ty == 3) { if (!std::isfinite(time2[i]) || !(time2[i] > 0.0)) return -2; }
    else if (!std::isfinite(time[i]) || !(time[i] > 0.0)) return -2;
    if (ty == 2 && (!std::isfinite(time2[i]) || !(time2[i] > time[i]))) return -2;
    for (int j = 0; j < p; ++j) if (!std::isfinite(X[static_cast<std::size_t>(i) * p + j])) return -2;
    if (ty) ++events;
  }
  if (!events) return -3;
  const ColumnScale cs = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(p), X);   // scaling.hpp
  ParData dat; dat.n = n; dat.time = time; dat.status = type; dat.X = cs.data(X); dat.time2 = time2;
  ParUnit unit; unit.set(sp, dat);
  ParModel m{sp, dat}; m.prepare();
  std::vector<double> start;
  if (init) {
    start.assign(init, init + sp.npar());
    coef_to_scaled(cs, 1, start.data()); unit.theta_to(sp, start.size(), start.data());
  } else {
    // no start given: the closed-form start of the exact-time fit (exponential rate, covariate
    // coefficients 0) computed on the midpoints of the intervals; coefficients 0 need no scaling
    std::vector<double> mid(n); std::vector<int> ev(n);
    for (int i = 0; i < n; ++i) {
      const int ty = type[i];
      mid[i] = ty == 2 ? 0.5 * (dat.time[i] + dat.time2[i]) : ty == 3 ? 0.5 * dat.time2[i] : dat.time[i];
      ev[i] = ty > 0;
    }
    ParData md; md.n = n; md.time = mid.data(); md.status = ev.data();
    start = par_start(sp, md);
  }
  FitResult r = par_newton(m, start, max_iter, tol);
  flag_monotone(r, n, p, dat.X, 1);
  flag_flat(r, sp, dat);
  const std::size_t P = sp.npar();
  for (std::size_t j = 0; j < P; ++j) theta[j] = r.beta[j];
  if (var) for (std::size_t j = 0; j < P * P; ++j) var[j] = r.var.n == P ? r.var.a[j] : kNaN;
  unit.theta_from(sp, sp.npar(), theta);
  coef_from_scaled(cs, 1, theta);
  unit.var_from(sp, P, P, var);
  var_from_scaled(cs, 1, P, var);
  if (info) {
    info->loglik_init = unit.loglik_from(dat, r.ll_init); info->loglik = unit.loglik_from(dat, r.ll); info->grad_maxabs = r.grad_maxabs;
    info->iterations = r.iterations; info->converged = r.converged; info->flags = r.flags; info->n_events = events;
  }
  return 0;
} catch (...) { return -9; }

// All modifiers of the parametric survival regression in one call (docs/PARAM_DIRECT_SIGNATURES.md, sec. 3).
// Without weights, offset, V, clusters and entry with interval data, the fit is that of sc_par_fit (time2
// null) or sc_par_fit_ic (time2 given), with the same start values. The robust variance is the sandwich
// H^-1 (sum_c U_c U_c') H^-1 with U_c the summed weighted scores of cluster c (Lin & Wei 1989, JASA
// 84:1074-1078; the estimator of survival::survreg with cluster()). Not built yet (return -8): rp_scale 1
// and 2, the generalized F and gamma families (dist 8, 9) and bhazard (steps 2 and 3 of the note).
int sc_par_fit2(int n, int p, int dist, int aft, int rp_scale, int nk, const double* knots,
                const double* entry, const double* time, const double* time2, const int* type, const double* X,
                const double* weights, const double* offset, const double* bhazard,
                int nv, const double* V, const int* vuse, const int* cluster, int n_cluster,
                const double* init, int max_iter, double tol,
                double* theta, double* var_model, double* var_robust, double* score, sc_fit_info* info) try {
  if (dist == 8 || dist == 9) return -8;
  if (rp_scale < 0 || rp_scale > 2 || (rp_scale != 0 && dist != PD_RP)) return -1;
  if (rp_scale != 0 || bhazard) return -8;
  ParSpec sp;
  if (n <= 0 || p < 0 || nv < 0 || !time || !type || !theta || (p > 0 && !X) || !spec_of(dist, aft, p, nk, knots, sp)) return -1;
  const int ns = sp.nshape();
  if (nv > 0 && (!V || (ns > 0 && !vuse))) return -1;
  if (vuse) for (int j = 0; j < ns * nv; ++j) if (vuse[j] != 0 && vuse[j] != 1) return -1;
  const int C = cluster ? n_cluster : n;
  if (cluster) {
    if (n_cluster < 1) return -1;
    for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -1;
  }
  int events = 0;
  for (int i = 0; i < n; ++i) {
    const int ty = type[i];
    if (ty < 0 || ty > 3) return -1;
    if (ty >= 2 && !time2) return -1;
    const double e = entry ? entry[i] : 0.0;
    if (entry && (!std::isfinite(e) || e < 0.0)) return -2;
    if (ty == 3) { if (!std::isfinite(time2[i]) || !(time2[i] > 0.0) || !(time2[i] > e)) return -2; }
    else {
      if (!std::isfinite(time[i]) || !(time[i] > 0.0)) return -2;
      if (ty == 2 ? time[i] < e : !(time[i] > e)) return -2;
    }
    if (ty == 2 && (!std::isfinite(time2[i]) || !(time2[i] > time[i]))) return -2;
    for (int j = 0; j < p; ++j) if (!std::isfinite(X[static_cast<std::size_t>(i) * p + j])) return -2;
    for (int j = 0; j < nv; ++j) if (!std::isfinite(V[static_cast<std::size_t>(i) * nv + j])) return -2;
    if (weights && (!std::isfinite(weights[i]) || weights[i] < 0.0)) return -2;
    if (offset && !std::isfinite(offset[i])) return -2;
    if (ty && (!weights || weights[i] > 0.0)) ++events;
  }
  if (!events) return -3;
  const ColumnScale cs = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(p), X);   // scaling.hpp
  ParData dat; dat.n = n; dat.entry = entry; dat.time = time; dat.status = type; dat.X = cs.data(X);
  dat.time2 = time2; dat.weights = weights; dat.offset = offset; dat.nv = nv; dat.V = V; dat.vuse = ns > 0 ? vuse : nullptr;
  ParUnit unit; unit.set(sp, dat);
  ParModel m{sp, dat}; m.prepare();
  const int P = m.npar();
  std::vector<double> start;
  if (init) {
    start.assign(init, init + P);
    coef_to_scaled(cs, 1, start.data()); unit.theta_to(sp, start.size(), start.data());
  } else if (time2) {
    // the closed-form start of the exact-time fit on the midpoints of the intervals (as sc_par_fit_ic)
    std::vector<double> mid(n); std::vector<int> ev(n);
    for (int i = 0; i < n; ++i) {
      const int ty = type[i];
      const double e = dat.entry ? dat.entry[i] : 0.0;
      mid[i] = ty == 2 ? 0.5 * (dat.time[i] + dat.time2[i]) : ty == 3 ? 0.5 * (e + dat.time2[i]) : dat.time[i];
      ev[i] = ty > 0;
    }
    ParData md = dat; md.time = mid.data(); md.status = ev.data(); md.time2 = nullptr;
    start = par_start(sp, md);
  } else {
    start = par_start(sp, dat);
    if (sp.dist == PD_GENGAMMA) {
      // start from the Weibull AFT fit, which is the generalized gamma with Q = 1 (shape covariates at 0)
      ParSpec w = sp; w.dist = PD_WEIBULL; w.knots.clear();
      ParData dw = dat; dw.nv = 0; dw.V = nullptr; dw.vuse = nullptr;
      ParModel mw{w, dw}; mw.prepare();
      FitResult rw = par_newton(mw, par_start(w, dw), max_iter, tol);
      if (std::isfinite(rw.ll)) {
        for (std::size_t j = 0; j < rw.beta.size(); ++j) start[j] = rw.beta[j];
        start[rw.beta.size()] = 1.0;
      }
    }
  }
  FitResult r = par_newton(m, start, max_iter, tol);
  flag_monotone(r, n, p, dat.X, 1);
  flag_flat(r, sp, dat);
  const std::size_t PP = static_cast<std::size_t>(P);
  const bool has_var = r.var.n == PP;
  // robust variance and cluster scores, in the scaled coordinates, then back
  std::vector<double> U;
  if (var_robust || score) {
    std::vector<double> S(static_cast<std::size_t>(n) * PP);
    m.scores(r.beta, S.data());
    cluster_sandwich(n, PP, S.data(), cluster, C, has_var ? r.var.a.data() : nullptr, var_robust, U);
    if (var_robust && has_var) { unit.var_from(sp, PP, PP, var_robust); var_from_scaled(cs, 1, PP, var_robust); }
  }
  if (score) {
    for (std::size_t j = 0; j < U.size(); ++j) score[j] = U[j];
    for (int c = 0; c < C; ++c) {
      double* u = score + static_cast<std::size_t>(c) * PP;
      unit.score_from(sp, PP, u); score_from_scaled(cs, 1, u);
    }
  }
  for (std::size_t j = 0; j < PP; ++j) theta[j] = r.beta[j];
  if (var_model) for (std::size_t j = 0; j < PP * PP; ++j) var_model[j] = has_var ? r.var.a[j] : kNaN;
  unit.theta_from(sp, PP, theta);
  coef_from_scaled(cs, 1, theta);
  unit.var_from(sp, PP, PP, var_model);
  var_from_scaled(cs, 1, PP, var_model);
  if (info) {
    info->loglik_init = unit.loglik_from(dat, r.ll_init); info->loglik = unit.loglik_from(dat, r.ll); info->grad_maxabs = r.grad_maxabs;
    info->iterations = r.iterations; info->converged = r.converged; info->flags = r.flags; info->n_events = events;
  }
  return 0;
} catch (...) { return -9; }

// Prediction from a fit of sc_par_fit2: types 0 survival, 1 hazard, 2 cumulative hazard, 3 quantile (times = probabilities),
// 4 restricted mean (times = tau), 5 mean survival time (par_mean; nt must be 1, times is not read). offset_new (n_new) and
// Vnew (n_new x nv) may be null (0). Standard errors by the delta method in all of theta, zeta included. Not built: rp_scale
// 1, 2 and dist 8, 9 (-8).
int sc_par_predict2(int dist, int aft, int rp_scale, int nk, const double* knots, int p, int nv, const int* vuse,
                    const double* theta, const double* var, int n_new, const double* Xnew, const double* offset_new,
                    const double* Vnew, int nt, const double* times, int type, int average, double* out, double* out_se) try {
  if (dist == 8 || dist == 9) return -8;
  if (rp_scale < 0 || rp_scale > 2 || (rp_scale != 0 && dist != PD_RP)) return -1;
  if (rp_scale != 0) return -8;
  ParSpec sp;
  if (!spec_of(dist, aft, p, nk, knots, sp) || n_new <= 0 || nt < 0 || type < 0 || type > 5 || !theta || !out) return -1;
  if (type == 5 ? nt != 1 : (nt > 0 && !times)) return -1;
  if ((p > 0 && !Xnew) || (nv > 0 && !Vnew)) return -1;
  int nz = 0;
  if (!vuse_ok(sp.nshape(), nv, vuse, nz)) return -1;
  const std::size_t P = static_cast<std::size_t>(sp.npar() + nz);
  const std::vector<double> th(theta, theta + P);
  const VarRoot V = var ? VarRoot(P, var) : VarRoot();
  for (int j = 0; j < nt; ++j) {
    auto value = [&](const std::vector<double>& t, int i) {
      std::vector<double> ti;
      subject_theta(sp, nv, vuse, t, offset_new ? offset_new[i] : 0.0, nv > 0 ? Vnew + static_cast<std::size_t>(i) * nv : nullptr, ti);
      const double* x = Xnew + static_cast<std::size_t>(i) * p;
      return type == 5 ? par_mean(sp, ti, x) : par_quantity(sp, ti, x, times[j], type);
    };
    auto cumhaz = [&](const std::vector<double>& t, int i) {
      std::vector<double> ti;
      subject_theta(sp, nv, vuse, t, offset_new ? offset_new[i] : 0.0, nv > 0 ? Vnew + static_cast<std::size_t>(i) * nv : nullptr, ti);
      return par_quantity(sp, ti, Xnew + static_cast<std::size_t>(i) * p, times[j], 2);
    };
    if (average) {
      auto mean = [&](const std::vector<double>& t) { double s = 0; for (int i = 0; i < n_new; ++i) s += value(t, i); return s / n_new; };
      out[j] = mean(th);
      if (out_se) out_se[j] = !var || !std::isfinite(out[j]) ? kNaN : type == 0 ? delta_se_survival(cumhaz, 0, n_new, th, V) : delta_se(mean, th, V);
    } else {
      for (int i = 0; i < n_new; ++i) {
        const std::size_t c = static_cast<std::size_t>(i) * nt + j;
        out[c] = value(th, i);
        if (out_se) out_se[c] = !var || !std::isfinite(out[c]) ? kNaN : type == 0 ? delta_se_survival(cumhaz, i, i + 1, th, V)
                                         : delta_se([&](const std::vector<double>& t) { return value(t, i); }, th, V);
      }
    }
  }
  return 0;
} catch (...) { return -9; }

// Residuals of a fit of sc_par_fit2 (types of sc_par_residuals: 0 Cox-Snell, 1 martingale, 2 deviance), right-censored data with
// optional entry, offset and shape covariates. The residual of a subject does not depend on its case weight, so the weights of
// the fit are not an argument.
int sc_par_residuals2(int dist, int aft, int rp_scale, int nk, const double* knots, int p, int nv, const int* vuse,
                      const double* theta, int n, const double* X, const double* offset, const double* V, const double* time,
                      const double* entry, const int* status, int type, double* out) try {
  if (dist == 8 || dist == 9) return -8;
  if (rp_scale < 0 || rp_scale > 2 || (rp_scale != 0 && dist != PD_RP)) return -1;
  if (rp_scale != 0) return -8;
  ParSpec sp;
  if (!spec_of(dist, aft, p, nk, knots, sp) || !theta || (p > 0 && !X) || (nv > 0 && !V) ||
      !residual_input_ok(n, time, status, type, out)) return -1;
  int nz = 0;
  if (!vuse_ok(sp.nshape(), nv, vuse, nz)) return -1;
  const std::vector<double> th(theta, theta + sp.npar() + nz);
  std::vector<double> ti;
  for (int i = 0; i < n; ++i) {
    subject_theta(sp, nv, vuse, th, offset ? offset[i] : 0.0, nv > 0 ? V + static_cast<std::size_t>(i) * nv : nullptr, ti);
    const double* x = X + static_cast<std::size_t>(i) * p;
    double H = par_quantity(sp, ti, x, time[i], 2);
    if (entry && entry[i] > 0) H -= par_quantity(sp, ti, x, entry[i], 2);
    out[i] = hazard_residual(type, H, status[i]);
  }
  return 0;
} catch (...) { return -9; }

// Shared gamma frailty, parametric baseline (survcore/frailty.hpp): cluster 0-based in 0..C-1;
// init has the parameters of the family and phi = log theta last; shape, rate (length C) receive the
// posterior of every cluster frailty.
int sc_par_frailty(int n, int p, int dist, int aft, int nk, const double* knots, const double* time, const int* status,
                   const double* X, const int* cluster, int C, const double* init, int max_iter, double tol,
                   double* theta, double* var, sc_fit_info* info, double* shape, double* rate) try {
  if (!init) return -1;
  return sc_par_frailty2(n, p, dist, aft, 0, nk, knots, nullptr, time, nullptr, status, X, nullptr, nullptr, 0, nullptr, nullptr,
                         cluster, C, init, max_iter, tol, theta, var, info, shape, rate);
} catch (...) { return -9; }

// Shared gamma frailty, parametric baseline, with case weights, offset and covariates of the shape parameters
// (docs/PARAM_DIRECT_SIGNATURES.md, sec. 3; ParFrailtyModel, survcore/frailty.hpp). Marginal likelihood of Klein (1992),
// maximised by Newton with exact derivatives; var is the inverse observed information in all of (b0, b, shape, zeta, phi).
// Without modifiers the fit is that of the former sc_par_frailty (same arithmetic). Not built (-8): delayed entry, interval
// censoring (type 2, 3), rp_scale 1 and 2, dist 8 and 9.
int sc_par_frailty2(int n, int p, int dist, int aft, int rp_scale, int nk, const double* knots,
                    const double* entry, const double* time, const double* time2, const int* type, const double* X,
                    const double* weights, const double* offset, int nv, const double* V, const int* vuse,
                    const int* cluster, int C, const double* init, int max_iter, double tol,
                    double* theta, double* var, sc_fit_info* info, double* shape, double* rate) try {
  if (dist == 8 || dist == 9) return -8;
  if (rp_scale < 0 || rp_scale > 2 || (rp_scale != 0 && dist != PD_RP)) return -1;
  if (rp_scale != 0 || entry) return -8;
  ParSpec sp;
  if (n <= 0 || p < 0 || nv < 0 || C <= 0 || !time || !type || !cluster || !theta || (p > 0 && !X) ||
      !spec_of(dist, aft, p, nk, knots, sp)) return -1;
  const int ns = sp.nshape();
  if (nv > 0 && (!V || (ns > 0 && !vuse))) return -1;
  if (vuse) for (int j = 0; j < ns * nv; ++j) if (vuse[j] != 0 && vuse[j] != 1) return -1;
  int events = 0;
  for (int i = 0; i < n; ++i) {
    if (type[i] < 0 || type[i] > 3) return -1;
    if (type[i] >= 2) return -8;
    if (cluster[i] < 0 || cluster[i] >= C) return -1;
    if (!std::isfinite(time[i]) || !(time[i] > 0.0)) return -2;
    for (int j = 0; j < p; ++j) if (!std::isfinite(X[static_cast<std::size_t>(i) * p + j])) return -2;
    for (int j = 0; j < nv; ++j) if (!std::isfinite(V[static_cast<std::size_t>(i) * nv + j])) return -2;
    if (weights && (!std::isfinite(weights[i]) || weights[i] < 0.0)) return -2;
    if (offset && !std::isfinite(offset[i])) return -2;
    if (type[i] && (!weights || weights[i] > 0.0)) ++events;
  }
  if (!events) return -3;
  (void)time2;
  const ColumnScale cs = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(p), X);   // scaling.hpp
  ParData dat; dat.n = n; dat.time = time; dat.status = type; dat.X = cs.data(X);
  dat.weights = weights; dat.offset = offset; dat.nv = nv; dat.V = V; dat.vuse = ns > 0 ? vuse : nullptr;
  ParUnit unit; unit.set(sp, dat);
  ParFrailtyModel m{sp, dat, cluster, C};
  const std::size_t P = static_cast<std::size_t>(m.nfam()) + 1;
  std::vector<double> start;
  if (init) {
    start.assign(init, init + P);
  } else {
    // the fit without frailty (same data and modifiers) and theta = 0.5
    start.assign(P, 0.0);
    sc_fit_info i0{};
    const int rc = sc_par_fit2(n, p, dist, aft, 0, nk, knots, nullptr, time, nullptr, type, X, weights, offset, nullptr, nv, V,
                               vuse, nullptr, 0, nullptr, max_iter, tol, start.data(), nullptr, nullptr, nullptr, &i0);
    if (rc != 0) return rc;
    start[P - 1] = std::log(0.5);
  }
  coef_to_scaled(cs, 1, start.data()); unit.theta_to(sp, P - 1, start.data());       // the last parameter is the frailty
  FitResult r = par_newton(m, start, max_iter, tol);
  flag_monotone(r, n, p, dat.X, 1);
  flag_flat(r, sp, dat);
  for (std::size_t j = 0; j < P; ++j) theta[j] = r.beta[j];
  if (var) for (std::size_t j = 0; j < P * P; ++j) var[j] = r.var.n == P ? r.var.a[j] : kNaN;
  unit.theta_from(sp, P - 1, theta); coef_from_scaled(cs, 1, theta);
  unit.var_from(sp, P - 1, P, var); var_from_scaled(cs, 1, P, var);
  if (info) {
    info->loglik_init = unit.loglik_from(dat, r.ll_init); info->loglik = unit.loglik_from(dat, r.ll); info->grad_maxabs = r.grad_maxabs;
    info->iterations = r.iterations; info->converged = r.converged; info->flags = r.flags; info->n_events = events;
  }
  if (shape && rate) {
    std::vector<double> a, b;
    m.posterior(r.beta, a, b);
    for (int c = 0; c < C; ++c) { shape[c] = a[c]; rate[c] = b[c]; }
  }
  return 0;
} catch (...) { return -9; }

// Shared gamma frailty, Breslow baseline: est = (beta, phi); tk, hk (room for n) receive the distinct
// event times and the baseline hazard jumps (K of them in *K_out)
int sc_cox_frailty(int n, int p, const double* time, const int* status, const double* X, const double* offset, const int* cluster, int C,
                   const double* init, int max_iter, double tol, double* est, double* var, sc_fit_info* info,
                   int* K_out, double* tk, double* hk, double* shape, double* rate) try {
  return sc_cox_frailty_ext(n, p, nullptr, time, status, nullptr, X, offset, cluster, C, init, max_iter, tol, est, var, info, K_out, tk, hk,
                            shape, rate);
} catch (...) { return -9; }

// start (null: none): rows are (start, time]; weight (null: all 1): row weights (an event row of weight w counts w events of its cluster)
int sc_cox_frailty_ext(int n, int p, const double* start, const double* time, const int* status, const double* weight, const double* X,
                       const double* offset, const int* cluster, int C, const double* init, int max_iter, double tol, double* est,
                       double* var, sc_fit_info* info, int* K_out, double* tk, double* hk, double* shape, double* rate) try {
  if (n <= 0 || C <= 0 || !time || !status || !cluster || !init || (p > 0 && !X)) return -1;
  int events = 0;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(time[i]) || !(time[i] > 0.0) || cluster[i] < 0 || cluster[i] >= C) return -2;
    for (int j = 0; j < p; ++j) if (!std::isfinite(X[static_cast<std::size_t>(i) * p + j])) return -2;
    if (status[i] && (!weight || weight[i] > 0.0)) ++events;
    if (start && !(std::isfinite(start[i]) && start[i] >= 0.0 && start[i] < time[i])) return -6;
    if (weight && !(std::isfinite(weight[i]) && weight[i] >= 0.0)) return -2;
  }
  if (!events) return -3;
  if (offset) for (int i = 0; i < n; ++i) if (!std::isfinite(offset[i])) return -2;
  const ColumnScale cs = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(p), X, 0.1);   // scaling.hpp
  std::vector<double> b0(init, init + p + 1);
  coef_to_scaled(cs, 0, b0.data());
  const CoxFrailtyData d = cox_frailty_data(n, p, time, status, cs.data(X), cluster, C, offset, start, weight);
  // log-likelihood without frailty (theta = 0) at the starting coefficients, as in sc_fg_frailty
  CoxFrailtyState s0;
  const double ll0 = cox_frailty_value(d, b0.data(), 0.0, s0, nullptr);
  CoxFrailtyResult r = cox_frailty_fit(d, b0, max_iter, tol);
  const std::size_t P = p + 1;
  for (std::size_t j = 0; j < P; ++j) est[j] = r.est[j];
  if (var) for (std::size_t j = 0; j < P * P; ++j) var[j] = r.var.n == P ? r.var.a[j] : kNaN;
  coef_from_scaled(cs, 0, est);
  var_from_scaled(cs, 0, P, var);
  double lc = 0.0;                                       // the baseline of the centred covariates, back to covariates zero
  if (!cs.c.empty()) for (int j = 0; j < p; ++j) lc += cs.c[j] * est[j];
  if (info) {
    info->loglik_init = ll0; info->loglik = r.ll; info->grad_maxabs = kNaN;
    info->iterations = r.iterations; info->converged = r.converged; info->flags = r.flags; info->n_events = events;
  }
  if (K_out) *K_out = d.K;
  if (tk && hk) for (int k = 0; k < d.K; ++k) { tk[k] = d.tk[k]; hk[k] = r.state.h.size() == static_cast<std::size_t>(d.K) ? (lc == 0.0 ? r.state.h[k] : r.state.h[k] * std::exp(-lc)) : kNaN; }
  if (shape && rate) {
    const double th = std::exp(r.est[p]);
    for (int c = 0; c < C; ++c) { shape[c] = 1.0 / th + d.D[c]; rate[c] = 1.0 / th + r.state.Lam[c]; }
  }
  return 0;
} catch (...) { return -9; }

// Shared gamma frailty with a separate baseline hazard for every stratum (strata coded 0..n_strata-1). Extension of the single-baseline EM fixed point
// of Klein (1992) and Nielsen et al. (1992) to stratum-specific Breslow baselines with one frailty distribution. The model (a baseline per stratum, one
// frailty distribution) is that of Balan & Putter (2019), sec. 2.1; the stratum-pure risk sets by a shift in time are the implementation here
// (project rule 10(c): extension of the numerical scheme, validated against frailtyEM::emfrail).
// The risk set of a stratum is exactly the rows of that stratum: the rows of stratum s are moved to the interval (s M, s M + max(time)] with
// M = 2 max(time), as counting-process rows (s M + start, s M + time], so that the delayed-entry risk set {start < t <= time} of sc_cox_frailty_ext
// holds no row of another stratum (earlier strata end before s M, later strata enter after (s + 1) M). A shift that merges two distinct times of a
// stratum is refused (-7). tk (time of every baseline jump, original scale, stratum-major then increasing), hk and sk (its stratum) have room for n.
int sc_cox_frailty_strata(int n, int p, const double* start, const double* time, const int* status, const double* weight, const double* X,
                          const double* offset, const int* cluster, int C, const int* strata, int n_strata, const double* init, int max_iter,
                          double tol, double* est, double* var, sc_fit_info* info, int* K_out, double* tk, double* hk, int* sk, double* shape,
                          double* rate) try {
  if (n <= 0 || n_strata < 1 || !time || !strata || !tk || !hk || !sk) return -1;
  double tmax = 0.0;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(time[i]) || !(time[i] > 0.0) || strata[i] < 0 || strata[i] >= n_strata) return -2;
    tmax = std::max(tmax, time[i]);
  }
  const double M = 2.0 * tmax;
  std::vector<double> ts(n), st(n);
  for (int i = 0; i < n; ++i) {
    const double shift = static_cast<double>(strata[i]) * M;
    ts[i] = time[i] + shift;
    st[i] = (start ? start[i] : 0.0) + shift;
  }
  {   // the shift must keep the distinct (stratum, time) pairs distinct
    std::vector<std::pair<int, double>> pr(n);
    for (int i = 0; i < n; ++i) pr[i] = {strata[i], time[i]};
    std::sort(pr.begin(), pr.end());
    const std::size_t u1 = static_cast<std::size_t>(std::unique(pr.begin(), pr.end()) - pr.begin());
    std::vector<double> t2 = ts;
    std::sort(t2.begin(), t2.end());
    const std::size_t u2 = static_cast<std::size_t>(std::unique(t2.begin(), t2.end()) - t2.begin());
    if (u1 != u2) return -7;
  }
  int K = 0;
  const int rc = sc_cox_frailty_ext(n, p, st.data(), ts.data(), status, weight, X, offset, cluster, C, init, max_iter, tol, est, var, info, &K, tk, hk,
                                    shape, rate);
  if (rc != 0) return rc;
  std::vector<std::pair<double, double>> back;     // (shifted time, original time) of the event rows
  for (int i = 0; i < n; ++i) if (status[i]) back.push_back({ts[i], time[i]});
  std::sort(back.begin(), back.end());
  for (int k = 0; k < K; ++k) {
    const int s = static_cast<int>(std::floor(tk[k] / M));
    auto it = std::lower_bound(back.begin(), back.end(), std::make_pair(tk[k], -std::numeric_limits<double>::infinity()));
    if (it == back.end() || it->first != tk[k]) return -9;
    sk[k] = s;
    tk[k] = it->second;
  }
  if (K_out) *K_out = K;
  return 0;
} catch (...) { return -9; }

// Fine-Gray model with a shared gamma frailty without building the weighted rows (frailty.hpp, extension rows as prefix sums).
// code: 0 censored, k > 0 cause k; cause: the cause of interest. Same outputs as sc_cox_frailty.
int sc_fg_frailty(int n, int p, const double* time, const int* code, int cause, const double* X, const int* cluster, int C,
                  const double* init, int max_iter, double tol, double* est, double* var, sc_fit_info* info,
                  int* K_out, double* tk, double* hk, double* shape, double* rate) try {
  if (n <= 0 || C <= 0 || cause < 1 || !time || !code || !cluster || !init || (p > 0 && !X)) return -1;
  int events = 0;
  std::vector<int> st(n), comp(n);
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(time[i]) || !(time[i] > 0.0) || cluster[i] < 0 || cluster[i] >= C || code[i] < 0) return -2;
    for (int j = 0; j < p; ++j) if (!std::isfinite(X[static_cast<std::size_t>(i) * p + j])) return -2;
    st[i] = code[i] == cause; events += st[i];
    comp[i] = code[i] == 0 ? -1 : (code[i] == cause ? 0 : 1);
  }
  if (!events) return -3;
  const ColumnScale cs = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(p), X, 0.1);   // scaling.hpp
  std::vector<double> b0(init, init + p + 1);
  coef_to_scaled(cs, 0, b0.data());
  const CoxFrailtyData d = cox_frailty_data(n, p, time, st.data(), cs.data(X), cluster, C, nullptr, nullptr, nullptr, comp.data());
  // log-likelihood without frailty (theta = 0) at the starting coefficients, which are the Fine-Gray estimate when the caller passes it
  CoxFrailtyState s0;
  const double ll0 = cox_frailty_value(d, b0.data(), 0.0, s0, nullptr);
  CoxFrailtyResult r = cox_frailty_fit(d, b0, max_iter, tol);
  const std::size_t P = p + 1;
  for (std::size_t j = 0; j < P; ++j) est[j] = r.est[j];
  if (var) for (std::size_t j = 0; j < P * P; ++j) var[j] = r.var.n == P ? r.var.a[j] : kNaN;
  coef_from_scaled(cs, 0, est);
  var_from_scaled(cs, 0, P, var);
  double lc = 0.0;                                       // the baseline of the centred covariates, back to covariates zero
  if (!cs.c.empty()) for (int j = 0; j < p; ++j) lc += cs.c[j] * est[j];
  if (info) {
    info->loglik_init = ll0; info->loglik = r.ll; info->grad_maxabs = kNaN;
    info->iterations = r.iterations; info->converged = r.converged; info->flags = r.flags; info->n_events = events;
  }
  if (K_out) *K_out = d.K;
  if (tk && hk) for (int k = 0; k < d.K; ++k) { tk[k] = d.tk[k]; hk[k] = r.state.h.size() == static_cast<std::size_t>(d.K) ? (lc == 0.0 ? r.state.h[k] : r.state.h[k] * std::exp(-lc)) : kNaN; }
  if (shape && rate) {
    const double th = std::exp(r.est[p]);
    for (int c = 0; c < C; ++c) { shape[c] = 1.0 / th + d.D[c]; rate[c] = 1.0 / th + r.state.Lam[c]; }
  }
  return 0;
} catch (...) { return -9; }

// Turnbull NPMLE: n_int receives the number of innermost intervals m (lo, hi, mass need room for n
// entries, m <= n); a, b the 0-based block of innermost intervals of every subject; w case weights
// (null: all one); info_d = (loglik, kkt), info_i = (iterations, converged)
int sc_turnbull(int n, const double* L, const double* R, const double* w, int max_iter, double tol, int* n_int,
                double* lo, double* hi, double* mass, int* a, int* b, double* info_d, int* info_i) try {
  if (n <= 0 || !L || !R || !n_int || !lo || !hi || !mass) return -1;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(L[i]) || L[i] < 0.0 || std::isnan(R[i]) || R[i] < L[i] || (R[i] == L[i] && !std::isfinite(R[i]))) return -2;
    if (w && (!std::isfinite(w[i]) || w[i] < 0.0)) return -2;
  }
  const TurnbullSupport s = turnbull_support(n, L, R);
  const TurnbullResult r = turnbull_fit(s, w, max_iter, tol);
  const int J = static_cast<int>(s.lo.size());
  if (J > n) return -9;
  *n_int = J;
  for (int j = 0; j < J; ++j) { lo[j] = s.lo[j]; hi[j] = s.hi[j]; mass[j] = r.p.empty() ? kNaN : r.p[j]; }
  if (a && b) for (int i = 0; i < n; ++i) { a[i] = s.a[i]; b[i] = s.b[i]; }
  if (info_d) { info_d[0] = r.loglik; info_d[1] = r.kkt; }
  if (info_i) { info_i[0] = r.iterations; info_i[1] = r.converged ? 1 : 0; }
  return 0;
} catch (...) { return -9; }

int sc_par_predict(int dist, int aft, int nk, const double* knots, int p, const double* theta, const double* var,
                   int n_new, const double* Xnew, int nt, const double* times, int type, int average,
                   double* out, double* out_se) try {
  ParSpec sp;
  if (!spec_of(dist, aft, p, nk, knots, sp) || n_new <= 0 || nt < 0 || type < 0 || type > 4) return -1;
  const std::size_t P = sp.npar();
  const std::vector<double> th(theta, theta + P);
  const VarRoot V = var ? VarRoot(P, var) : VarRoot();
  for (int j = 0; j < nt; ++j) {
    auto value = [&](const std::vector<double>& t, int i) { return par_quantity(sp, t, Xnew + static_cast<std::size_t>(i) * p, times[j], type); };
    auto cumhaz = [&](const std::vector<double>& t, int i) { return par_quantity(sp, t, Xnew + static_cast<std::size_t>(i) * p, times[j], 2); };
    if (average) {
      auto mean = [&](const std::vector<double>& t) { double s = 0; for (int i = 0; i < n_new; ++i) s += value(t, i); return s / n_new; };
      out[j] = mean(th);
      if (out_se) out_se[j] = !var || !std::isfinite(out[j]) ? kNaN : type == 0 ? delta_se_survival(cumhaz, 0, n_new, th, V) : delta_se(mean, th, V);
    } else {
      for (int i = 0; i < n_new; ++i) {
        const std::size_t c = static_cast<std::size_t>(i) * nt + j;
        out[c] = value(th, i);
        if (out_se) out_se[c] = !var || !std::isfinite(out[c]) ? kNaN : type == 0 ? delta_se_survival(cumhaz, i, i + 1, th, V)
                                         : delta_se([&](const std::vector<double>& t) { return value(t, i); }, th, V);
      }
    }
  }
  return 0;
} catch (...) { return -9; }

// K parametric cause-specific hazard models with the same covariates, fitted by sc_par_fit (no modifiers): sc_parcsc_predict2
// with no offset and no shape covariates.
int sc_parcsc_predict(int K, const int* dist, const int* aft, const int* nk, const double* knots, int p,
                      const double* theta, const double* var, int k, int n_new, const double* Xnew, int nt,
                      const double* times, double tmax, int average, double* out, double* out_se) try {
  return sc_parcsc_predict2(K, dist, aft, nk, knots, p, 0, nullptr, theta, var, k, n_new, Xnew, nullptr, nullptr, nt, times,
                            tmax, average, out, out_se, 1);
} catch (...) { return -9; }

// K parametric cause-specific hazard models fitted by sc_par_fit2, each with its own offset and covariates of its shape
// parameters (docs/PARAM_DIRECT_SIGNATURES.md sec. 3; ADR-026 addendum). CIF of cause k (1..K) or overall survival (k = 0),
// F_k(t) = int_0^t h_k(u | x) S(u | x) du (Prentice et al. 1978; Kalbfleisch & Prentice 2002, Sec. 8.2; par_cif), with the
// parameters of each subject and cause formed as in sc_par_predict2 (subject_theta). dist, aft, nk: K codes and numbers of
// knots (cut points); knots: those of cause 1, then cause 2, ...; Xnew n_new x p (covariates and stratum indicators, common
// to the causes); nv: columns of Vnew (n_new x nv, common to the causes); vuse: K blocks one after another, block c of
// nshape_c x nv flags (null: no shape covariates); theta: (b0, b, shape, zeta) of cause 1, then cause 2, ...; var: the K
// covariance matrices one after another (the causes are fitted separately, so the joint covariance is block diagonal);
// offset_new: K x n_new, cause by cause (null: 0). times must be increasing. out (and out_se): n_new x nt, or nt with average.
int sc_parcsc_predict2(int K, const int* dist, const int* aft, const int* nk, const double* knots, int p, int nv,
                       const int* vuse, const double* theta, const double* var, int k, int n_new, const double* Xnew,
                       const double* offset_new, const double* Vnew, int nt, const double* times, double tmax,
                       int average, double* out, double* out_se, int threads) try {
  if (threads < 1) return -1;
  if (K < 1 || k < 0 || k > K || n_new <= 0 || nt <= 0 || !dist || !aft || !nk || !theta || !times || !out) return -1;
  if (p < 0 || (p > 0 && !Xnew) || nv < 0 || (nv > 0 && !Vnew)) return -1;
  for (int j = 1; j < nt; ++j) if (!(times[j] >= times[j - 1])) return -1;
  std::vector<ParSpec> sp(K);
  std::vector<const int*> vu(K, nullptr);
  std::vector<std::size_t> off(K + 1, 0);
  std::size_t koff = 0, vofs = 0;
  for (int c = 0; c < K; ++c) {
    if (!spec_of(dist[c], aft[c], p, nk[c], knots ? knots + koff : nullptr, sp[c])) return -1;
    koff += nk[c] > 0 ? nk[c] : 0;
    int nz = 0;
    if (vuse && nv > 0) vu[c] = vuse + vofs;
    if (!vuse_ok(sp[c].nshape(), nv, vu[c], nz)) return -1;
    vofs += static_cast<std::size_t>(sp[c].nshape()) * static_cast<std::size_t>(nv);
    off[c + 1] = off[c] + static_cast<std::size_t>(sp[c].npar() + nz);
  }
  const std::size_t Pt = off[K];
  const std::vector<double> all(theta, theta + Pt);
  std::vector<double> tm(times, times + nt);
  for (double& t : tm) if (t < 0) t = 0;

  // the curve of every time for one row (or the average over rows) at parameters `a`
  auto curve = [&](const std::vector<double>& a, std::vector<double>& res) {
    std::vector<std::vector<double>> th(K);
    for (int c = 0; c < K; ++c) th[c].assign(a.begin() + off[c], a.begin() + off[c + 1]);
    res.assign(static_cast<std::size_t>(average ? 1 : n_new) * nt, 0.0);
    // the rows are independent: they are computed in `threads` blocks; the averages are then summed in the order of the rows,
    // so that no value depends on the number of threads. Ten panels per tmax: par_cif checks every panel against the identity
    // of the incidences and halves it where needed, so the accuracy does not rest on the panel length.
    const int nb = std::max(1, std::min(threads, n_new));
    std::vector<double> rows(static_cast<std::size_t>(n_new) * nt);
    // The baseline at the nodes, when all hazards are proportional: evaluated for the first row and then only read, so that rows with
    // the same covariates get the same bits (ties of the predictions) whatever the number of threads. At most about 64 MB.
    ParCifCache cache;
    cache.on = n_new > 1 && static_cast<double>(nt) * K < 2e5;
    for (int c = 0; c < K; ++c) cache.on = cache.on && !vu[c] && ParCifCache::possible(sp[c]);
    auto some = [&](int first, int last, int step) {
      std::vector<std::vector<double>> ti(K);
      std::vector<double> cif(static_cast<std::size_t>(nt) * K), surv(nt);
      std::vector<const double*> xr(K);
      for (int i = first; i < last; i += step) {
        const double* vi = nv > 0 ? Vnew + static_cast<std::size_t>(i) * nv : nullptr;
        for (int c = 0; c < K; ++c) {
          xr[c] = Xnew ? Xnew + static_cast<std::size_t>(i) * p : nullptr;
          subject_theta(sp[c], nv, vu[c], th[c], offset_new ? offset_new[static_cast<std::size_t>(c) * n_new + i] : 0.0, vi, ti[c]);
        }
        par_cif(K, sp.data(), ti.data(), xr.data(), nt, tm.data(), tmax, cif.data(), surv.data(), 0.0, nullptr, 10.0, &cache);
        for (int j = 0; j < nt; ++j)
          rows[static_cast<std::size_t>(i) * nt + j] = k == 0 ? surv[j] : cif[static_cast<std::size_t>(j) * K + (k - 1)];
      }
    };
    some(0, 1, 1);
    parallel_for(nb, nb, [&](int block) { some(1 + block, n_new, nb); });
    if (!average) { res = rows; return; }
    for (int i = 0; i < n_new; ++i)
      for (int j = 0; j < nt; ++j) res[j] += rows[static_cast<std::size_t>(i) * nt + j] / n_new;
  };
  std::vector<double> est;
  curve(all, est);
  std::copy(est.begin(), est.end(), out);
  if (out_se) {
    if (!var) { std::fill(out_se, out_se + est.size(), kNaN); return 0; }
    // the delta method of delta_se() (parametric.hpp), cause by cause (the covariance is block diagonal), for all outputs at once
    std::vector<double> up, dn, v2(est.size(), 0.0);
    // overall survival, S = exp(-sum_c H_c): from the cumulative hazards (survival_difference), without the integrals of the incidences
    const std::size_t cells = static_cast<std::size_t>(n_new) * nt;
    auto cumhaz = [&](int c, const std::vector<double>& a, std::vector<double>& H) {
      const std::vector<double> th(a.begin() + off[c], a.begin() + off[c + 1]);
      std::vector<double> ti;
      H.resize(cells);
      for (int i = 0; i < n_new; ++i) {
        subject_theta(sp[c], nv, vu[c], th, offset_new ? offset_new[static_cast<std::size_t>(c) * n_new + i] : 0.0,
                      nv > 0 ? Vnew + static_cast<std::size_t>(i) * nv : nullptr, ti);
        const double* x = Xnew ? Xnew + static_cast<std::size_t>(i) * p : nullptr;
        for (int j = 0; j < nt; ++j) H[static_cast<std::size_t>(i) * nt + j] = par_quantity(sp[c], ti, x, tm[j], 2);
      }
    };
    std::vector<double> others(k == 0 ? cells : 0), Hc;
    std::size_t voff = 0;
    for (int c = 0; c < K; ++c) {
      const std::size_t Pc = off[c + 1] - off[c];
      const VarRoot root(Pc, var + voff);
      voff += Pc * Pc;
      if (!root.ok) { std::fill(out_se, out_se + est.size(), kNaN); return 0; }
      std::vector<double> moved = all;
      if (k == 0) {
        std::fill(others.begin(), others.end(), 0.0);
        for (int o = 0; o < K; ++o) if (o != c) { cumhaz(o, all, Hc); for (std::size_t q = 0; q < cells; ++q) others[q] += Hc[q]; }
      }
      for (std::size_t r = 0; r < root.rank(); ++r) {
        const double* d = root.dir(r);
        for (std::size_t j = 0; j < Pc; ++j) moved[off[c] + j] = all[off[c] + j] + kDeltaStep * d[j];
        if (k == 0) cumhaz(c, moved, up); else curve(moved, up);
        for (std::size_t j = 0; j < Pc; ++j) moved[off[c] + j] = all[off[c] + j] - kDeltaStep * d[j];
        if (k == 0) {
          cumhaz(c, moved, dn);
          std::vector<double> diff(est.size(), 0.0);
          for (std::size_t q = 0; q < cells; ++q) diff[average ? q % nt : q] += survival_difference(others[q] + up[q], others[q] + dn[q]);
          for (std::size_t q = 0; q < est.size(); ++q) { const double g = diff[q] / (average ? n_new : 1) / (2.0 * kDeltaStep); v2[q] += g * g; }
          continue;
        }
        curve(moved, dn);
        for (std::size_t q = 0; q < est.size(); ++q) { const double g = (up[q] - dn[q]) / (2.0 * kDeltaStep); v2[q] += g * g; }
      }
    }
    for (std::size_t q = 0; q < est.size(); ++q) out_se[q] = v2[q] >= 0 && std::isfinite(v2[q]) ? std::sqrt(v2[q]) : kNaN;
  }
  return 0;
} catch (...) { return -9; }

// Kernel-smoothed hazard from the distinct event times et (increasing), events d and numbers at risk
// Y; bw <= 0 chooses the bandwidth by least-squares cross-validation (*bw_used receives it).
int sc_kernel_hazard(int m, const double* et, const double* d, const double* Y, double bw, int boundary,
                     int nx, const double* x, double* out_h, double* out_se, double* bw_used) try {
  if (m <= 0 || nx < 0 || !et || !d || !Y) return -1;
  for (int j = 0; j < m; ++j) if (!(Y[j] > 0) || !(d[j] >= 0) || (j && !(et[j] > et[j - 1]))) return -2;
  const double b = bw > 0 ? bw : hazard_bandwidth(m, et, d, Y, boundary != 0);
  if (bw_used) *bw_used = b;
  kernel_hazard(m, et, d, Y, b, boundary != 0, nx, x, out_h, out_se);
  return 0;
} catch (...) { return -9; }

// Parametric cure models (survcore/cure.hpp). theta = (latency: intercept, pl coefficients, shapes;
// cure: intercept, pc coefficients on the logit of the cured fraction).
int sc_cure_fit(int n, int pl, int pc, int dist, int aft, int nk, const double* knots, int mixture,
                const double* entry, const double* time, const int* status, const double* Xl, const double* Xc,
                const double* init, int max_iter, double tol, double* theta, double* var, sc_fit_info* info) try {
  return sc_cure_fit2(n, pl, pc, dist, aft, nk, knots, mixture, entry, time, status, Xl, Xc, nullptr, nullptr, 0, init, max_iter,
                      tol, theta, var, nullptr, nullptr, info);
} catch (...) { return -9; }

// Cure model with case weights and clusters (docs/PARAM_DIRECT_SIGNATURES.md, Q2). weights null: 1 (each contribution is
// multiplied by its weight; var_model is the inverse observed information of the weighted likelihood). cluster null: each
// subject its own cluster; codes 0..n_cluster-1. var_robust: the sandwich H^-1 (sum_c U_c U_c') H^-1 over the clusters
// (Lin & Wei 1989, JASA 84:1074-1078; extension to the cure likelihood, see cure.hpp); score: n_cluster x P cluster scores.
// Each output except theta may be null. Without weights and clusters the fit is that of sc_cure_fit before this function.
int sc_cure_fit2(int n, int pl, int pc, int dist, int aft, int nk, const double* knots, int mixture,
                 const double* entry, const double* time, const int* status, const double* Xl, const double* Xc,
                 const double* weights, const int* cluster, int n_cluster, const double* init, int max_iter, double tol,
                 double* theta, double* var_model, double* var_robust, double* score, sc_fit_info* info) try {
  ParSpec sp;
  if (n <= 0 || pl < 0 || pc < 0 || !time || !status || !theta || (pl > 0 && !Xl) || (pc > 0 && !Xc) ||
      !spec_of(dist, aft, pl, nk, knots, sp)) return -1;
  const int C = cluster ? n_cluster : n;
  if (cluster) {
    if (n_cluster < 1) return -1;
    for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n_cluster) return -1;
  }
  int events = 0;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(time[i]) || !(time[i] > 0.0)) return -2;
    if (entry && (!std::isfinite(entry[i]) || entry[i] < 0.0 || entry[i] >= time[i])) return -2;
    for (int j = 0; j < pl; ++j) if (!std::isfinite(Xl[static_cast<std::size_t>(i) * pl + j])) return -2;
    for (int j = 0; j < pc; ++j) if (!std::isfinite(Xc[static_cast<std::size_t>(i) * pc + j])) return -2;
    if (weights && (!std::isfinite(weights[i]) || weights[i] < 0.0)) return -2;
    if (status[i] && (!weights || weights[i] > 0.0)) ++events;
  }
  if (!events) return -3;
  CureModel m;
  m.sp = sp; m.pc = pc; m.mixture = mixture != 0;
  const ColumnScale csl = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(pl), Xl);   // scaling.hpp
  const ColumnScale csc = condition_columns(static_cast<std::size_t>(n), static_cast<std::size_t>(pc), Xc);
  // Gompertz latency: the fit runs in a unit of time in which the times are of order one, as sc_par_fit2
  ParData ud; ud.n = n; ud.entry = entry; ud.time = time; ud.status = status; ud.weights = weights;
  ParUnit unit; unit.set(sp, ud);
  entry = ud.entry; time = ud.time;
  const std::size_t nl = static_cast<std::size_t>(sp.npar());      // parameters of the latency
  const double* XlS = csl.data(Xl);
  m.dat.n = n; m.dat.entry = entry; m.dat.time = time; m.dat.status = status; m.dat.Xl = XlS; m.dat.Xc = csc.data(Xc);
  m.dat.weights = weights;
  m.prepare();
  const int P = m.npar();
  const std::size_t cure0 = static_cast<std::size_t>(sp.npar()) + 1;   // first cure coefficient
  std::vector<double> start(P, 0.0);
  if (init) { start.assign(init, init + P); coef_to_scaled(csl, 1, start.data()); coef_to_scaled(csc, cure0, start.data()); unit.theta_to(sp, nl, start.data()); }
  else {
    // latency: the parametric model fitted to the event times alone (the uncured fail), with their weights;
    // cure intercept: logit of the (weighted) Kaplan-Meier estimate at the last time, kept within [0.02, 0.9]
    std::vector<int> idx;
    for (int i = 0; i < n; ++i) if (status[i]) idx.push_back(i);
    std::vector<double> te(idx.size()), xe(idx.size() * static_cast<std::size_t>(pl)), we(weights ? idx.size() : 0);
    std::vector<int> de(idx.size(), 1);
    for (std::size_t k = 0; k < idx.size(); ++k) {
      te[k] = time[idx[k]];
      if (weights) we[k] = weights[idx[k]];
      for (int j = 0; j < pl; ++j) xe[k * pl + j] = XlS[static_cast<std::size_t>(idx[k]) * pl + j];
    }
    ParData de_dat; de_dat.n = static_cast<int>(idx.size()); de_dat.time = te.data(); de_dat.status = de.data(); de_dat.X = xe.data();
    if (weights) de_dat.weights = we.data();
    ParSpec ws = sp;
    if (ws.dist == PD_GENGAMMA) ws.dist = PD_WEIBULL;
    ParModel lm{ws, de_dat};
    FitResult rl = par_newton(lm, par_start(ws, de_dat), max_iter, tol);
    std::vector<double> lat = std::isfinite(rl.ll) ? rl.beta : par_start(ws, de_dat);
    for (std::size_t j = 0; j < lat.size(); ++j) start[j] = lat[j];
    if (sp.dist == PD_GENGAMMA) start[1 + pl + 1] = 1.0;
    std::vector<int> o(n);
    std::iota(o.begin(), o.end(), 0);
    std::sort(o.begin(), o.end(), [&](int a, int b) { return time[a] < time[b]; });
    // Kaplan-Meier (Kaplan & Meier 1958) with weighted counts; without weights the counts are the integers
    double S = 1.0, risk = 0.0;
    for (int i = 0; i < n; ++i) risk += weights ? weights[i] : 1.0;
    for (int k = 0; k < n;) {
      int j = k; double d = 0.0, out = 0.0;
      while (j < n && time[o[j]] == time[o[k]]) {
        const double w = weights ? weights[o[j]] : 1.0;
        d += status[o[j]] ? w : 0.0; out += w; ++j;
      }
      if (risk > 0) S *= 1.0 - d / risk;
      risk -= out; k = j;
    }
    const double p0 = std::min(0.9, std::max(0.02, S));
    start[sp.npar()] = std::log(p0 / (1.0 - p0));
  }
  FitResult r = par_newton(m, start, max_iter, tol);
  // The likelihood of a cure model with covariates in the cured fraction can have several maxima (the cured fraction rising or falling with
  // a covariate). Without user starting values the fit is also started with the cure coefficients at -1 and at +1 (scaled units) and the
  // converged fit with the highest log-likelihood is kept (a multi-start; project rule 3, stability first). A fit that has not converged
  // is replaced only by one that has. In a large sample the way from these distant values to a maximum is first searched in a subsample.
  if (!init && pc > 0) {
    const CureSample sub(m, 2000);
    FitResult near;                                      // the maximum of the subsample that belongs to the fit found first
    if (sub.m.dat.n > 0 && r.converged) near = par_newton(sub.m, r.beta, max_iter, tol);
    for (const double sgn : {-1.0, 1.0}) {
      std::vector<double> alt = start;
      alt[cure0 - 1] = std::min(start[cure0 - 1], -6.0);
      for (int j = 0; j < pc; ++j) alt[cure0 + static_cast<std::size_t>(j)] = sgn;
      if (sub.m.dat.n > 0) {
        const FitResult s = par_newton(sub.m, alt, max_iter, tol, &near);
        if (s.converged || s.given_up) alt = s.beta;
      }
      const FitResult q = par_newton(m, alt, max_iter, tol, &r);
      if (std::isfinite(q.ll) && q.converged && (!r.converged || q.ll > r.ll + 1e-8)) r = q;
    }
  }
  // a covariate effect, a shape parameter or the cured fraction (its logit) that still moves at convergence, as in sc_par_fit2
  flag_monotone(r, n, pl, m.dat.Xl, 1);
  flag_monotone(r, n, pc, m.dat.Xc, static_cast<int>(cure0));
  const std::size_t PP = static_cast<std::size_t>(P);
  const bool has_var = r.var.n == PP;
  std::vector<double> U;
  if (var_robust || score) {
    std::vector<double> Sc(static_cast<std::size_t>(n) * PP);
    m.scores(r.beta, Sc.data());
    cluster_sandwich(n, PP, Sc.data(), cluster, C, has_var ? r.var.a.data() : nullptr, var_robust, U);
    if (var_robust && has_var) { unit.var_from(sp, nl, PP, var_robust); var_from_scaled(csl, 1, PP, var_robust); var_from_scaled(csc, cure0, PP, var_robust); }
  }
  if (score) {
    for (std::size_t j = 0; j < U.size(); ++j) score[j] = U[j];
    for (int c = 0; c < C; ++c) {
      double* sc = score + static_cast<std::size_t>(c) * PP;
      unit.score_from(sp, nl, sc); score_from_scaled(csl, 1, sc); score_from_scaled(csc, cure0, sc);
    }
  }
  for (int j = 0; j < P; ++j) theta[j] = r.beta[j];
  if (var_model) for (std::size_t j = 0; j < PP * PP; ++j) var_model[j] = has_var ? r.var.a[j] : kNaN;
  unit.theta_from(sp, nl, theta); unit.var_from(sp, nl, PP, var_model);
  coef_from_scaled(csl, 1, theta); coef_from_scaled(csc, cure0, theta);
  var_from_scaled(csl, 1, PP, var_model); var_from_scaled(csc, cure0, PP, var_model);
  if (info) {
    info->loglik_init = unit.loglik_from(ud, r.ll_init); info->loglik = unit.loglik_from(ud, r.ll); info->grad_maxabs = r.grad_maxabs;
    info->iterations = r.iterations; info->converged = r.converged; info->flags = r.flags; info->n_events = events;
  }
  return 0;
} catch (...) { return -9; }

// type: 0 survival, 1 hazard, 2 survival of the uncured, 3 cured fraction, 4 cumulative hazard (-log S).
// out, out_se: n_new x nt (row-major), or nt with average.
int sc_cure_predict(int dist, int aft, int nk, const double* knots, int pl, int pc, int mixture, const double* theta,
                    const double* var, int n_new, const double* Xl, const double* Xc, int nt, const double* times,
                    int type, int average, double* out, double* out_se) try {
  CureModel m;
  if (!spec_of(dist, aft, pl, nk, knots, m.sp) || n_new <= 0 || nt <= 0 || type < 0 || type > 4) return -1;
  m.pc = pc; m.mixture = mixture != 0;
  const std::size_t P = m.npar();
  const std::vector<double> th(theta, theta + P);
  const VarRoot V = var ? VarRoot(P, var) : VarRoot();
  auto value = [&](const std::vector<double>& a, int i, double t) {
    const double* xl = Xl + static_cast<std::size_t>(i) * pl;
    const double* xc = Xc + static_cast<std::size_t>(i) * pc;
    double h, su, pi;
    const double S = cure_surv(m, a, xl, xc, t, &h, &su, &pi);
    switch (type) {
      case 0: return S;
      case 1: return h;
      case 2: return su;
      case 3: return pi;
      default: return cure_cumhaz(m, a, xl, xc, t);
    }
  };
  const bool survival = type == 0 || type == 2;
  std::vector<char> upper(survival ? n_new : 0);
  for (int j = 0; j < nt; ++j) {
    // survival probabilities: the differences of the delta method on the side, S or 1 - S, that is the smaller one at the estimate
    auto side = [&](const std::vector<double>& a, int i) {
      return cure_surv_side(m, a, Xl + static_cast<std::size_t>(i) * pl, Xc + static_cast<std::size_t>(i) * pc, times[j], type == 2, upper[i] != 0);
    };
    if (survival && out_se && var)
      for (int i = 0; i < n_new; ++i) upper[i] = value(th, i, times[j]) > 0.5;
    if (average) {
      auto mean = [&](const std::vector<double>& a) { double s = 0; for (int i = 0; i < n_new; ++i) s += value(a, i, times[j]); return s / n_new; };
      out[j] = mean(th);
      if (out_se) out_se[j] = !var || !std::isfinite(out[j]) ? kNaN : delta_se([&](const std::vector<double>& a) {
        if (!survival) return mean(a);
        double s = 0;
        for (int i = 0; i < n_new; ++i) s += side(a, i);
        return s / n_new;
      }, th, V);
    } else {
      for (int i = 0; i < n_new; ++i) {
        const std::size_t c = static_cast<std::size_t>(i) * nt + j;
        out[c] = value(th, i, times[j]);
        if (out_se) out_se[c] = !var || !std::isfinite(out[c]) ? kNaN : delta_se([&](const std::vector<double>& a) { return survival ? side(a, i) : value(a, i, times[j]); }, th, V);
      }
    }
  }
  return 0;
} catch (...) { return -9; }


// residuals of a parametric model at the subjects' own times (entry: NULL or delayed entry times)
int sc_par_residuals(int dist, int aft, int nk, const double* knots, int p, const double* theta, int n, const double* X,
                     const double* time, const double* entry, const int* status, int type, double* out) try {
  ParSpec sp;
  if (!spec_of(dist, aft, p, nk, knots, sp) || !theta || (p > 0 && !X) || !residual_input_ok(n, time, status, type, out)) return -1;
  const std::vector<double> th(theta, theta + sp.npar());
  for (int i = 0; i < n; ++i) {
    const double* x = X + static_cast<std::size_t>(i) * p;
    double H = par_quantity(sp, th, x, time[i], 2);
    if (entry && entry[i] > 0) H -= par_quantity(sp, th, x, entry[i], 2);
    out[i] = hazard_residual(type, H, status[i]);
  }
  return 0;
} catch (...) { return -9; }

// residuals of a cure model (cumulative hazard -log S of the population survival)
int sc_cure_residuals(int dist, int aft, int nk, const double* knots, int pl, int pc, int mixture, const double* theta, int n,
                      const double* Xl, const double* Xc, const double* time, const double* entry, const int* status, int type,
                      double* out) try {
  CureModel m;
  if (!spec_of(dist, aft, pl, nk, knots, m.sp) || !theta || (pl > 0 && !Xl) || (pc > 0 && !Xc) || pc < 0 || !residual_input_ok(n, time, status, type, out))
    return -1;
  m.pc = pc; m.mixture = mixture != 0;
  const std::vector<double> th(theta, theta + m.npar());
  auto cumhaz = [&](int i, double t) {
    return cure_cumhaz(m, th, Xl + static_cast<std::size_t>(i) * pl, Xc + static_cast<std::size_t>(i) * pc, t);
  };
  for (int i = 0; i < n; ++i) {
    double H = cumhaz(i, time[i]);
    if (entry && entry[i] > 0) H -= cumhaz(i, entry[i]);
    out[i] = hazard_residual(type, H, status[i]);
  }
  return 0;
} catch (...) { return -9; }


// Sources: Cox-Snell residuals, Cox & Snell (1968), JRSS B 30:248-275; martingale and deviance residuals, Therneau,
// Grambsch & Fleming (1990), Biometrika 77:147-160, eqs. (1) and (3).
int sc_hazard_residuals(int n, const double* H, const int* status, int type, double* out) try {
  if (n < 0 || type < 0 || type > 4 || (n > 0 && (!H || !status || !out))) return -1;
  for (int i = 0; i < n; ++i) out[i] = hazard_residual(type, H[i], status[i]);
  return 0;
} catch (...) { return -9; }

}  // extern "C"
