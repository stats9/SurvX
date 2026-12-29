// survcore C API: penalised Fine-Gray regression (plan R10c, ADR-033). Descent and sources: survcore/penfg.hpp.
// The pseudo-likelihoods are those of sc_fg_fit (ADR-012, ADR-013): forward-backward scan without delayed entry
// (finegray_scan.hpp), weighted risk sets with delayed entry (finegray_entry.hpp, Geskus 2011; Zhang, Zhang & Fine 2011),
// Cox models for the censoring and entry times (fg_cens_cox.hpp, fg_cov_entry.hpp).
// EXTENSIONS of the sources (ADR-033, project rule 10c): penalisation with these data modifiers; the cross-validated log
// pseudo-likelihood, Simon et al. (2011) eq. (11) applied to the Fine-Gray pseudo-likelihood; the ridge initial values of the
// adaptive LASSO chosen by the BIC of Fu et al. (2017), eq. (12).
#include "survcore/survcore.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>
#include "survcore/fg_cens_cox.hpp"
#include "survcore/fg_cov_entry.hpp"
#include "survcore/finegray_columns.hpp"
#include "survcore/finegray_entry.hpp"
#include "survcore/finegray_scan.hpp"
#include "survcore/penfg.hpp"
#include "survcore/scaling.hpp"

using namespace survcore;

namespace {

struct PathIn {
  std::size_t n, p, pc, pt;
  const double *entry, *time, *X, *weights, *offset, *Z_cens, *Z_trunc;
  const int *status, *strata, *cens_group;
  int cause, cens_model, entry_weights, max_iter;
  double tol;
};

// a set of rows of the data with standardised covariates and everything that does not depend on the columns in the model
struct PenData : PenFamily {
  const PathIn& in;
  std::size_t n = 0, nev = 0;
  double N = 0.0;                                   // sum of the case weights
  std::vector<double> time, entry, w, off, X, Zc, Zt, center, scale;
  std::vector<int> status, strata, cgrp;
  std::vector<char> constant;                       // columns without variation in these rows
  int ng = 1, err = 0;
  std::vector<double> gamma_c;                      // censoring model without entry
  mutable std::unique_ptr<FineGrayScan> base;       // sorted once, shared by the models of all sets of columns
  mutable std::unique_ptr<FineGrayEntryScan> ebase; // the same with delayed entry

  PenData(const PathIn& in_, const std::vector<std::size_t>& idx, bool standardize) : in(in_) {
    n = idx.size();
    const std::size_t p = in.p;
    time.resize(n); status.resize(n); w.assign(n, 1.0); X.assign(n * p, 0.0);
    if (in.entry) entry.resize(n);
    if (in.offset) off.resize(n);
    if (in.strata) strata.resize(n);
    if (in.cens_group) cgrp.resize(n);
    if (in.pc) Zc.resize(n * in.pc);
    if (in.pt) Zt.resize(n * in.pt);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t k = idx[i];
      time[i] = in.time[k]; status[i] = in.status[k];
      if (in.weights) w[i] = in.weights[k];
      if (in.entry) entry[i] = in.entry[k];
      if (in.offset) off[i] = in.offset[k];
      if (in.strata) strata[i] = in.strata[k];
      if (in.cens_group) { cgrp[i] = in.cens_group[k]; ng = std::max(ng, cgrp[i] + 1); }
      for (std::size_t j = 0; j < in.pc; ++j) Zc[i * in.pc + j] = in.Z_cens[k * in.pc + j];
      for (std::size_t j = 0; j < in.pt; ++j) Zt[i * in.pt + j] = in.Z_trunc[k * in.pt + j];
      N += w[i];
      if (status[i] == in.cause) ++nev;
    }
    center.assign(p, 0.0); scale.assign(p, 1.0); constant.assign(p, 0);
    for (std::size_t j = 0; j < p; ++j) {
      const double x0 = n ? in.X[idx[0] * p + j] : 0.0;
      bool same = true;
      long double s = 0.0L;
      for (std::size_t i = 0; i < n; ++i) {
        const double v = in.X[idx[i] * p + j];
        same = same && v == x0;
        s += static_cast<long double>(w[i]) * v;
      }
      if (same) { constant[j] = 1; center[j] = x0; continue; }
      center[j] = static_cast<double>(s / static_cast<long double>(N));
      if (standardize) {
        long double q = 0.0L;
        for (std::size_t i = 0; i < n; ++i) {
          const long double d = in.X[idx[i] * p + j] - static_cast<long double>(center[j]);
          q += static_cast<long double>(w[i]) * d * d;
        }
        const double sd = std::sqrt(static_cast<double>(q / static_cast<long double>(N)));
        if (sd > 0.0) scale[j] = sd; else constant[j] = 1;
      }
    }
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < p; ++j)
        X[i * p + j] = constant[j] ? 0.0 : (in.X[idx[i] * p + j] - center[j]) / scale[j];
    if (in.pc) {
      const ColumnScale cz = centre_columns(n, in.pc, Zc.data());
      if (cz.any) Zc = cz.X;
      if (in.pt) { const ColumnScale ct = centre_columns(n, in.pt, Zt.data()); if (ct.any) Zt = ct.X; }
      if (!in.entry) {
        CensCoxFit cf = fit_censoring_cox(n, in.pc, time.data(), status.data(), Zc.data(), w.data(),
                                          in.cens_group ? cgrp.data() : nullptr, in.max_iter, in.tol);
        if (cf.fit.var.n != in.pc || (cf.fit.flags & (FIT_NONFINITE | FIT_INFO_NOT_PD | FIT_MAX_ITER))) err = -4;
        else gamma_c = cf.fit.beta;
      }
    }
  }

  std::unique_ptr<PenModel> model(const std::vector<std::size_t>& cols) const override;

  // the likelihood along a path: by columns for the scan without delayed entry, from the models of the sets of columns otherwise
  std::unique_ptr<PathLik> path() const {
    if (in.entry || in.pc) return std::unique_ptr<PathLik>(new FamilyPath(*this, in.p));
    if (cols.empty()) {
      cols.resize(n * in.p);
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < in.p; ++j) cols[j * n + i] = X[i * in.p + j];
    }
    return std::unique_ptr<PathLik>(new FineGrayColumns(n, in.p, time.data(), status.data(), cols.data(), in.cause, w.data(),
                                                        in.offset ? off.data() : nullptr, in.strata ? strata.data() : nullptr,
                                                        in.cens_group ? cgrp.data() : nullptr));
  }
  mutable std::vector<double> cols;                 // X, one column after the other
};

// the model objects keep pointers to their data: the holder owns the columns
struct Holder : PenModel {
  std::vector<double> X;
  std::unique_ptr<FineGrayScan> scan;
  std::unique_ptr<FineGrayEntryScan> es;
  std::unique_ptr<FineGrayCensCox> cc;
  std::unique_ptr<FineGrayCovEntry> ce;
  void eval(const std::vector<double>& beta, Eval& out, bool need_hess) const override {
    if (scan && !need_hess) scan->eval_by_subject(beta, out);
    else if (scan) scan->eval(beta, out, need_hess);
    else if (cc) cc->eval(beta, out, need_hess);
    else if (ce) ce->eval(beta, out, need_hess);
    else if (need_hess) es->eval(beta, out, true);
    else es->eval_by_subject(beta, out);
  }
};

std::unique_ptr<PenModel> PenData::model(const std::vector<std::size_t>& cols) const {
  std::unique_ptr<Holder> h(new Holder());
  const std::size_t p = in.p, k = cols.size();
  h->X.resize(n * k);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t a = 0; a < k; ++a) h->X[i * k + a] = X[i * p + cols[a]];
  const double* o = in.offset ? off.data() : nullptr;
  const int* s = in.strata ? strata.data() : nullptr;
  const int* g = in.cens_group ? cgrp.data() : nullptr;
  if (in.entry && !in.pc) {
    if (!ebase) ebase.reset(new FineGrayEntryScan(n, k, entry.data(), time.data(), status.data(), h->X.data(), in.cause, w.data(), o, s, g, in.entry_weights == 1 ? 1 : 0));
    h->es.reset(new FineGrayEntryScan(*ebase, k, h->X.data()));
  } else if (in.pc && in.entry) {
    h->ce.reset(new FineGrayCovEntry(n, k, in.pc, in.pt, time.data(), status.data(), entry.data(), h->X.data(), Zc.data(),
                                     in.pt ? Zt.data() : nullptr, in.cause, w.data(), o, in.max_iter, in.tol));
  } else if (in.pc) {
    h->cc.reset(new FineGrayCensCox(n, k, in.pc, time.data(), status.data(), h->X.data(), Zc.data(), in.cause, w.data(), o, s, g, gamma_c));
  } else {
    if (!base) base.reset(new FineGrayScan(n, k, time.data(), status.data(), h->X.data(), in.cause, w.data(), o, s, g));
    h->scan.reset(new FineGrayScan(*base, k, h->X.data()));
  }
  return std::unique_ptr<PenModel>(h.release());
}

// 0, or a negative code: a training set without events or without a fit of its censoring (entry) model
int data_error(const PenData& d) {
  if (d.err) return d.err;
  if (d.nev == 0) return -3;
  if (d.in.pc && d.in.entry) {
    Holder* h = nullptr;
    std::unique_ptr<PenModel> m = d.model({0});
    h = static_cast<Holder*>(m.get());
    if (h->ce->error()) return h->ce->error();
  }
  return 0;
}

struct Spec {
  Penalty pen;
  const double* factor;
  const double* init;
  double nu;
};

std::vector<double> lambda_grid(double top, double ratio, std::size_t nl) {
  std::vector<double> l(nl, top);
  for (std::size_t i = 1; i < nl; ++i)                                  // log-spaced (Simon et al. 2011, sec. 2.3)
    l[i] = top * std::exp(std::log(ratio) * static_cast<double>(i) / static_cast<double>(nl - 1));
  return l;
}

double bic_of(const PenPoint& pt, double N) { return -2.0 * pt.ll + std::log(N) * pt.df; }   // Fu et al. (2017), eq. (12)

// ridge fit of smallest BIC on a grid: initial values of the adaptive LASSO when the unpenalised model cannot be fitted
bool ridge_initial(const PenData& d, const PathIn& in, std::vector<double>& out) {
  Penalty r;
  r.type = PEN_RIDGE;
  std::vector<char> fixed(d.constant.begin(), d.constant.end());
  std::unique_ptr<PathLik> lik = d.path();
  PenSolver s(*lik, in.p, d.N, r, std::vector<double>(in.p, 1.0), fixed, in.max_iter, in.tol);
  const double top = s.lambda_max();
  if (!(top > 0.0)) return false;
  PenPoint pt;
  pt.beta.assign(in.p, 0.0);
  double best = std::numeric_limits<double>::infinity();
  for (double lam : lambda_grid(top, 1e-7, 60)) {
    s.solve(lam, pt);
    s.summarise(lam, pt, false);
    const double b = bic_of(pt, d.N);
    if (pt.converged && b < best) { best = b; out = pt.beta; }
  }
  return std::isfinite(best);
}

// penalty factors (times the adaptive weights of Zou 2006) and the columns held at zero, for the rows of d
int penalty_setup(const PenData& d, const PathIn& in, const Spec& sp, std::vector<double>& q, std::vector<char>& fixed,
                  std::vector<double>& init_std) {
  const std::size_t p = in.p;
  q.assign(p, 1.0);
  fixed.assign(d.constant.begin(), d.constant.end());
  if (sp.factor) for (std::size_t j = 0; j < p; ++j) q[j] = sp.factor[j];
  init_std.assign(p, std::numeric_limits<double>::quiet_NaN());
  if (sp.pen.type != PEN_ALASSO) return 0;
  if (sp.init) {
    for (std::size_t j = 0; j < p; ++j) init_std[j] = sp.init[j] * d.scale[j];
  } else {
    bool ok = false;
    std::size_t nv = 0;
    for (std::size_t j = 0; j < p; ++j) nv += d.constant[j] ? 0 : 1;
    if (nv == p && d.nev > p) {
      std::vector<std::size_t> all(p);
      for (std::size_t j = 0; j < p; ++j) all[j] = j;
      std::unique_ptr<PenModel> m = d.model(all);
      FitResult r = newton_fit(*m, std::vector<double>(p, 0.0), in.max_iter, in.tol);
      if (r.flags == FIT_OK && r.converged) { init_std = r.beta; ok = true; }
    }
    if (!ok && !ridge_initial(d, in, init_std)) return -4;
  }
  for (std::size_t j = 0; j < p; ++j) {
    const double a = std::fabs(init_std[j]);
    if (!(a > 0.0)) { fixed[j] = 1; continue; }                       // infinite weight: held at zero
    q[j] *= std::pow(a, -sp.nu);
  }
  return 0;
}

int fit_path(const PenData& d, const PathIn& in, const Spec& sp, const std::vector<double>& lambda, bool se,
             std::vector<PenPoint>& path, std::vector<double>& q, std::vector<double>& init_std) {
  std::vector<char> fixed;
  if (int rc = penalty_setup(d, in, sp, q, fixed, init_std)) return rc;
  std::unique_ptr<PathLik> lik = d.path();
  PenSolver s(*lik, in.p, d.N, sp.pen, q, fixed, in.max_iter, in.tol);
  PenPoint pt;
  pt.beta.assign(in.p, 0.0);
  path.clear();
  for (double lam : lambda) {
    s.solve(lam, pt);
    s.summarise(lam, pt, se, false);                                  // folds: only the coefficients and l are used
    path.push_back(pt);
    for (double b : pt.beta) if (!std::isfinite(b)) return -4;
  }
  return 0;
}

}  // namespace

extern "C" {

int sc_fg_path(int n, int p, const double* entry, const double* time, const int* status, int cause, const double* X,
               const double* weights, const double* offset, const int* strata, const int* cens_group, int cens_model, int p_cens,
               const double* Z_cens, int p_trunc, const double* Z_trunc, int entry_weights, int penalty, double alpha, double gamma,
               const double* pen_factor, int standardize, int nlambda, const double* lambda_in, double lambda_min_ratio,
               const double* init, double nu, int nfold, const int* foldid, int max_iter, double tol, int trace_df, double* lambda,
               double* beta, double* se, double* loglik, double* df, int* iter, int* converged, double* kkt, int* convex, double* bic, double* cv,
               double* cvse, double* pen_weight, double* init_out, int* selected, int* bad_col, int* nevent) try {
  if (n <= 0 || p < 1 || !time || !status || !X || cause < 1 || cens_model < 0 || cens_model > 1 || entry_weights < 0 ||
      entry_weights > 1 || penalty < PEN_LASSO || penalty > PEN_MCP || nlambda < 1 || max_iter < 1 || !(tol > 0.0) ||
      (standardize != 0 && standardize != 1) || !lambda || !beta || !bad_col)
    return -1;
  if (cens_model == 0 ? (p_cens != 0 || Z_cens) : (p_cens < 1 || !Z_cens)) return -1;
  if (p_trunc < 0 || ((p_trunc > 0) != (Z_trunc != nullptr)) || (p_trunc > 0 && (cens_model == 0 || !entry))) return -1;
  if (cens_model == 1 && entry && (strata || cens_group)) return -8;      // as sc_fg_fit
  if (nfold < 0 || nfold == 1 || (nfold > 1) != (foldid != nullptr)) return -1;
  if (penalty == PEN_ENET && !(alpha > 0.0 && alpha <= 1.0)) return -2;
  if (penalty == PEN_SCAD && !(gamma > 2.0 && std::isfinite(gamma))) return -2;
  if (penalty == PEN_MCP && !(gamma > 1.0 && std::isfinite(gamma))) return -2;
  if (penalty == PEN_ALASSO && !(nu > 0.0 && std::isfinite(nu))) return -2;
  if (!lambda_in && !(lambda_min_ratio > 0.0 && lambda_min_ratio < 1.0)) return -2;
  const std::size_t N = static_cast<std::size_t>(n), P = static_cast<std::size_t>(p), NL = static_cast<std::size_t>(nlambda);
  const std::size_t PC = static_cast<std::size_t>(p_cens), PT = static_cast<std::size_t>(p_trunc);
  *bad_col = -1;
  for (std::size_t i = 0; i < N; ++i) {
    if (!std::isfinite(time[i]) || time[i] < 0.0 || status[i] < 0) return -2;
    if (entry && !(std::isfinite(entry[i]) && entry[i] >= 0.0 && entry[i] < time[i])) return -2;
    if (weights && !(std::isfinite(weights[i]) && weights[i] >= 0.0)) return -2;
    if (offset && !std::isfinite(offset[i])) return -2;
    if ((strata && strata[i] < 0) || (cens_group && cens_group[i] < 0)) return -2;
    if (foldid && (foldid[i] < 1 || foldid[i] > nfold)) return -2;
  }
  for (std::size_t i = 0; i < N * P; ++i) if (!std::isfinite(X[i])) return -2;
  for (std::size_t i = 0; i < N * PC; ++i) if (!std::isfinite(Z_cens[i])) return -2;
  for (std::size_t i = 0; i < N * PT; ++i) if (!std::isfinite(Z_trunc[i])) return -2;
  if (pen_factor) for (std::size_t j = 0; j < P; ++j) if (!(std::isfinite(pen_factor[j]) && pen_factor[j] >= 0.0)) return -2;
  if (init) for (std::size_t j = 0; j < P; ++j) if (!std::isfinite(init[j])) return -2;
  if (lambda_in)
    for (std::size_t l = 0; l < NL; ++l)
      if (!(std::isfinite(lambda_in[l]) && lambda_in[l] >= 0.0) || (l > 0 && lambda_in[l] > lambda_in[l - 1])) return -2;

  PathIn in{N, P, PC, PT, entry, time, X, weights, offset, Z_cens, Z_trunc, status, strata, cens_group,
            cause, cens_model, entry_weights, max_iter, tol};
  Spec sp;
  sp.pen.type = penalty;
  sp.pen.alpha = penalty == PEN_ENET ? alpha : 1.0;
  sp.pen.gamma = gamma;
  sp.factor = pen_factor;
  sp.init = init;
  sp.nu = nu;
  std::vector<std::size_t> idx;                                          // rows of positive weight
  for (std::size_t i = 0; i < N; ++i) if (!weights || weights[i] > 0.0) idx.push_back(i);
  if (idx.empty()) return -3;
  std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });   // the scans read the rows in memory order
  PenData full(in, idx, standardize == 1);
  if (int rc = data_error(full)) return rc;
  for (std::size_t j = 0; j < P; ++j) if (full.constant[j]) { *bad_col = static_cast<int>(j); return -6; }
  if (nevent) *nevent = static_cast<int>(full.nev);

  std::vector<double> q, init_std;
  std::vector<char> fixed;
  if (int rc = penalty_setup(full, in, sp, q, fixed, init_std)) return rc;
  std::unique_ptr<PathLik> lik = full.path();
  PenSolver solver(*lik, P, full.N, sp.pen, q, fixed, max_iter, tol);
  std::vector<double> grid;
  if (lambda_in) grid.assign(lambda_in, lambda_in + NL);
  else {
    const double top = solver.lambda_max();
    if (!(top > 0.0) || !std::isfinite(top)) return -4;
    grid = lambda_grid(top, lambda_min_ratio, NL);
  }

  std::vector<PenPoint> path;
  PenPoint pt;
  pt.beta.assign(P, 0.0);
  int ibic = -1;
  double best_bic = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t l = 0; l < NL; ++l) {
    solver.solve(grid[l], pt);
    solver.summarise(grid[l], pt, se != nullptr, trace_df != 0);
    path.push_back(pt);
    lambda[l] = grid[l];
    for (std::size_t j = 0; j < P; ++j) {
      if (!std::isfinite(pt.beta[j])) return -4;
      beta[l * P + j] = pt.beta[j] / full.scale[j];
      if (se) se[l * P + j] = pt.se[j] / full.scale[j];
    }
    const double b = bic_of(pt, full.N);
    if (loglik) loglik[l] = pt.ll;
    if (df) df[l] = pt.df;
    if (iter) iter[l] = pt.iter;
    if (converged) converged[l] = pt.converged ? 1 : 0;
    if (kkt) kkt[l] = pt.kkt;
    if (convex) convex[l] = pt.convex ? 1 : 0;
    if (bic) bic[l] = b;
    if (pt.converged && b < best_bic) { best_bic = b; ibic = static_cast<int>(l); }
    if (cv) cv[l] = nan;
    if (cvse) cvse[l] = nan;
  }
  if (pen_weight) for (std::size_t j = 0; j < P; ++j) pen_weight[j] = fixed[j] ? std::numeric_limits<double>::infinity() : q[j];
  if (init_out) for (std::size_t j = 0; j < P; ++j) init_out[j] = init_std[j] / full.scale[j];
  if (selected) { selected[0] = ibic; selected[1] = -1; selected[2] = -1; }
  if (nfold == 0) return 0;

  // cross-validation: CV_k = l(beta_{-k}) - l_{-k}(beta_{-k}) (Simon et al. 2011, eq. (11), after van Houwelingen et al. 2006)
  const std::size_t K = static_cast<std::size_t>(nfold);
  std::vector<double> part(K * NL, 0.0);
  std::vector<double> b(P);
  for (std::size_t k = 0; k < K; ++k) {
    std::vector<std::size_t> tr;
    for (std::size_t i : idx) if (foldid[i] != static_cast<int>(k) + 1) tr.push_back(i);
    if (tr.empty() || tr.size() == idx.size()) return -2;                 // empty fold or all rows in one fold
    PenData d(in, tr, standardize == 1);
    if (int rc = data_error(d)) return rc;
    std::vector<PenPoint> pk;
    std::vector<double> qk, ik;
    if (int rc = fit_path(d, in, sp, grid, false, pk, qk, ik)) return rc;
    for (std::size_t l = 0; l < NL; ++l) {
      for (std::size_t j = 0; j < P; ++j) b[j] = pk[l].beta[j] / d.scale[j] * full.scale[j];
      part[k * NL + l] = solver.loglik(b) - pk[l].ll;
    }
  }
  int imax = -1;
  std::vector<double> total(NL, 0.0), sd(NL, 0.0);
  for (std::size_t l = 0; l < NL; ++l) {
    for (std::size_t k = 0; k < K; ++k) total[l] += part[k * NL + l];
    const double mean = total[l] / static_cast<double>(K);
    double v = 0.0;
    for (std::size_t k = 0; k < K; ++k) v += (part[k * NL + l] - mean) * (part[k * NL + l] - mean);
    sd[l] = std::sqrt(v / static_cast<double>(K - 1) * static_cast<double>(K));   // standard error of the sum of K terms
    if (cv) cv[l] = total[l];
    if (cvse) cvse[l] = sd[l];
    if (path[l].converged && std::isfinite(total[l]) && (imax < 0 || total[l] > total[static_cast<std::size_t>(imax)])) imax = static_cast<int>(l);
  }
  if (selected && imax >= 0) {
    selected[1] = imax;
    const double cut = total[static_cast<std::size_t>(imax)] - sd[static_cast<std::size_t>(imax)];   // one-standard-error rule
    for (std::size_t l = 0; l <= static_cast<std::size_t>(imax); ++l)
      if (path[l].converged && total[l] >= cut) { selected[2] = static_cast<int>(l); break; }
  }
  return 0;
} catch (...) { return -9; }

}  // extern "C"
