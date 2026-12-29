// SurvX: C API of the further performance measures (survcore/assess.hpp).
#include "survcore/survcore.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

#include "survcore/assess.hpp"
#include "survcore/binary_calibration.hpp"
#include "survcore/roc.hpp"
#include "survcore/roc_surv.hpp"

using namespace survcore;

namespace {
const double kMissing = std::numeric_limits<double>::quiet_NaN();
bool finite_n(const double* x, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) if (!std::isfinite(x[i])) return false;
  return true;
}
// case weights (null: 1): finite, non-negative, positive sum; clusters (null: none): codes 0 <= c < n
int check_design(int n, const double* cw, const int* cluster) {
  if (cw) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) { if (!(cw[i] >= 0.0) || !std::isfinite(cw[i])) return -2; sum += cw[i]; }
    if (!(sum > 0.0)) return -2;
  }
  if (cluster) for (int i = 0; i < n; ++i) if (cluster[i] < 0 || cluster[i] >= n) return -2;
  return 0;
}
int check_outcome(int n, const double* time, const int* cause) {
  if (n <= 0 || !time || !cause) return -1;
  if (!finite_n(time, static_cast<std::size_t>(n))) return -2;
  for (int i = 0; i < n; ++i) if (cause[i] < 0) return -1;
  return 0;
}
// the arguments of the censoring-estimation term of sc_assess / sc_assess_integrated
int check_cens_spec(int n, const double* W, int type, int p, const double* X, const int* strata) {
  if (type < 0 || type > 3) return -1;
  if (type == 0) return 0;
  if (type == 1 && W) return -1;
  if (type >= 2 && !W) return -1;
  if (type == 2) {
    if (!strata) return -1;
    for (int i = 0; i < n; ++i) if (strata[i] < 0) return -1;
  }
  if (type == 3) {
    if (p < 1 || !X) return -1;
    if (!finite_n(X, static_cast<std::size_t>(n) * static_cast<std::size_t>(p))) return -2;
    if (strata) for (int i = 0; i < n; ++i) if (strata[i] < 0) return -1;
  }
  return 0;
}

}  // namespace

extern "C" {

// Wrappers only: the measures and their sources are in survcore/assess.hpp.
int sc_assess(int n, const double* time, const int* cause, int interest, int nt, const double* times, int M,
              const double* risk, int groups, double z, double* out, int* ref, const double* W, int mask,
              const double* cw, const int* cluster, int cens_type, int cens_p,
              const double* cens_X, const int* cens_strata) try {
  if (int rc = check_outcome(n, time, cause)) return rc;
  if (int rc = check_design(n, cw, cluster)) return rc;
  if (int rc = check_cens_spec(n, W, cens_type, cens_p, cens_X, cens_strata)) return rc;
  if (nt < 1 || M < 1 || !times || !risk || !out || !ref || groups < 1 || interest < 1 || !(z > 0.0) || (mask & 7) == 0 || mask < 1 || mask > 31) return -1;
  if (!finite_n(times, static_cast<std::size_t>(nt))) return -2;
  if (W) for (std::size_t k = 0; k < static_cast<std::size_t>(n) * nt; ++k) if (!(W[k] >= 0.0) || !std::isfinite(W[k])) return -2;
  assess_models(static_cast<std::size_t>(n), time, cause, interest, static_cast<std::size_t>(nt), times,
                static_cast<std::size_t>(M), risk, groups, z, out, ref, W, mask, cw, cluster, cens_type, static_cast<std::size_t>(cens_p), cens_X, cens_strata);
  return 0;
} catch (...) { return -9; }

int sc_assess_integrated(int n, const double* time, const int* cause, int interest, int nt, const double* times, int M,
                         const double* risk, double z, double* out, int* ref, const double* W,
                         const double* cw, const int* cluster, int cens_type, int cens_p,
                         const double* cens_X, const int* cens_strata) try {
  if (int rc = check_outcome(n, time, cause)) return rc;
  if (int rc = check_design(n, cw, cluster)) return rc;
  if (int rc = check_cens_spec(n, W, cens_type, cens_p, cens_X, cens_strata)) return rc;
  if (nt < 2 || M < 1 || !times || !risk || !out || !ref || interest < 1 || !(z > 0.0)) return -1;
  if (!finite_n(times, static_cast<std::size_t>(nt))) return -2;
  for (int j = 0; j < nt; ++j) if (!(times[j] > 0.0) || (j > 0 && !(times[j] > times[j - 1]))) return -2;
  if (W) for (std::size_t k = 0; k < static_cast<std::size_t>(n) * nt; ++k) if (!(W[k] >= 0.0) || !std::isfinite(W[k])) return -2;
  assess_integrated(static_cast<std::size_t>(n), time, cause, interest, static_cast<std::size_t>(nt), times,
                    static_cast<std::size_t>(M), risk, z, out, ref, W, cw, cluster, cens_type, static_cast<std::size_t>(cens_p), cens_X, cens_strata);
  return 0;
} catch (...) { return -9; }

int sc_concordance(int n, const double* time, const int* cause, int interest, const double* risk, double tau, int uno,
                   double z, double* out, double* dfbeta, const double* gown,
                   const double* cw, const int* cluster) try {
  if (int rc = check_outcome(n, time, cause)) return rc;
  if (int rc = check_design(n, cw, cluster)) return rc;
  if (!risk || !out || interest < 1) return -1;
  if (!finite_n(risk, static_cast<std::size_t>(n)) || std::isnan(tau)) return -2;
  if (gown) for (int i = 0; i < n; ++i) if (!(gown[i] >= 0.0 && gown[i] <= 1.0)) return -2;
  if (uno < 0 || uno > 3) return -1;
  if (dfbeta) std::fill(dfbeta, dfbeta + n, kMissing);   // no comparable pair: the index and the influences are missing
  const bool exclude_tied = (uno & 2) != 0;
  if (exclude_tied && (uno & 1) && gown) return -1;   // eq. (3.4) needs G(T_i | x_j) of the control, not available from gown
  const ConcordanceResult r = concordance_index(static_cast<std::size_t>(n), time, cause, interest, risk, tau, (uno & 1) != 0, dfbeta, gown,
                                                cw, cluster, exclude_tied);
  out[0] = r.c; out[1] = r.se; out[2] = r.concordant; out[3] = r.discordant; out[4] = r.tied; out[5] = r.pairs;
  out[6] = out[7] = kMissing;
  if (std::isfinite(r.c) && std::isfinite(r.se) && z > 0.0) { out[6] = std::fmax(0.0, r.c - z * r.se); out[7] = std::fmin(1.0, r.c + z * r.se); }
  return 0;
} catch (...) { return -9; }

int sc_roc(int n, const double* time, const int* cause, int interest, const double* pred, double t, const double* W,
           int* m, double* thr, double* sens, double* spec, const double* cw) try {
  if (int rc = check_outcome(n, time, cause)) return rc;
  if (int rc = check_design(n, cw, nullptr)) return rc;
  const std::vector<double> cwv = cw ? std::vector<double>(cw, cw + n) : std::vector<double>();
  if (!pred || !m || !thr || !sens || !spec || interest < 1) return -1;
  if (!finite_n(pred, static_cast<std::size_t>(n)) || !std::isfinite(t) || !(t > 0.0)) return -2;
  if (W) for (int i = 0; i < n; ++i) if (!(W[i] >= 0.0) || !std::isfinite(W[i])) return -2;
  const std::vector<double> wv = W ? std::vector<double>(W, W + n) : std::vector<double>();
  const CdRocCurve k = roc_cd_ipcw(std::vector<double>(time, time + n), std::vector<int>(cause, cause + n), interest, pred, t,
                                   false, W ? &wv : nullptr, cw ? &cwv : nullptr);
  *m = static_cast<int>(k.thr.size());
  for (std::size_t q = 0; q < k.thr.size(); ++q) { thr[q] = k.thr[q]; sens[q] = k.sens[q]; spec[q] = k.spec[q]; }
  return 0;
} catch (...) { return -9; }

namespace {
// S(t | x_i) of the Cox model with the predictor as the single covariate (Efron ties, Breslow baseline at the mean)
bool cox_surv_at(int n, const double* time, const int* cause, int interest, const double* x, const double* cw, double t,
                 std::vector<double>& surv) {
  const std::size_t N = static_cast<std::size_t>(n);
  std::vector<int> status(N);
  double mean = 0.0, wsum = 0.0;
  bool constant = true;
  for (std::size_t i = 0; i < N; ++i) {
    status[i] = cause[i] == interest ? 1 : 0;
    const double w = cw ? cw[i] : 1.0;
    mean += w * x[i]; wsum += w;
    if (x[i] != x[0]) constant = false;
  }
  mean /= wsum;
  double beta = 0.0, var = 0.0;
  if (!constant) {
    sc_fit_info info;
    if (sc_coxph_ext(n, 1, nullptr, time, status.data(), nullptr, x, cw, nullptr, 1, 50, 1e-10, &beta, &var, &info) != 0 ||
        !std::isfinite(beta)) return false;
  }
  std::vector<double> bt(N), bh(N);
  std::vector<int> bs(N);
  int m = 0;
  const std::vector<double> centred = [&] { std::vector<double> c(N); for (std::size_t i = 0; i < N; ++i) c[i] = x[i] - mean; return c; }();
  const double zero = 0.0;
  if (sc_coxph_ext_baseline(n, 1, nullptr, time, status.data(), nullptr, centred.data(), cw, nullptr, 1, &beta, &zero, bt.data(),
                            bh.data(), bs.data(), &m) != 0) return false;
  double H = 0.0;
  for (int k = 0; k < m && bt[static_cast<std::size_t>(k)] <= t; ++k) H = bh[static_cast<std::size_t>(k)];
  surv.resize(N);
  for (std::size_t i = 0; i < N; ++i) surv[i] = std::exp(-H * std::exp(beta * centred[i]));
  return true;
}
}  // namespace

int sc_roc_cd(int n, const double* time, const int* cause, int interest, int M, const double* pred, int nt, const double* times,
              int estimator, double span, int controls, const double* W, const double* cw, const int* cluster, int cens_type,
              int cens_p, const double* cens_X, const int* cens_strata, int* m, double* thr, double* sens, double* spec,
              double* ppv, double* npv, double* auc, double* cov, double* aif) try {
  if (int rc = check_outcome(n, time, cause)) return rc;
  if (int rc = check_design(n, cw, cluster)) return rc;
  if (int rc = check_cens_spec(n, W, cens_type, cens_p, cens_X, cens_strata)) return rc;
  if (interest < 1 || M < 1 || nt < 1 || !times || !pred || !m || !thr || !sens || !spec || !ppv || !npv || !auc || !cov) return -1;
  if (estimator < 0 || estimator > 5 || controls < 0 || controls > 1) return -1;
  if ((estimator == 2 || estimator == 5) && !(span > 0.0 && span < 1.0)) return -1;
  if (estimator != 0 && (W || cens_type != 0)) return -1;   // no censoring weights outside the weighting estimator
  const std::size_t N = static_cast<std::size_t>(n), K = static_cast<std::size_t>(M), T = static_cast<std::size_t>(nt);
  if (!finite_n(times, T) || !finite_n(pred, N * K * T)) return -2;
  for (std::size_t j = 0; j < T; ++j) if (!(times[j] > 0.0)) return -2;
  if (W) for (std::size_t k = 0; k < N * T; ++k) if (!(W[k] >= 0.0) || !std::isfinite(W[k])) return -2;
  if (estimator != 0) for (std::size_t i = 0; i < N; ++i) if (cause[i] != 0 && cause[i] != interest) return -6;
  const std::vector<double> tv(time, time + n);
  const std::vector<int> cv(cause, cause + n);
  const std::vector<double> cwv = cw ? std::vector<double>(cw, cw + n) : std::vector<double>();
  const std::vector<double>* cwp = cw ? &cwv : nullptr;
  const CensIF ci_obj(cens_type, tv, cv, cwp, static_cast<std::size_t>(cens_p), cens_X, cens_strata);
  const CensIF* ci = cens_type > 0 ? &ci_obj : nullptr;
  // the orders of the times and of each predictor serve every time point; a predictor that changes with the time is ordered again
  const bool ipcw = estimator == 0;
  std::vector<std::size_t> by_time;
  if (ipcw && !W) { by_time.resize(N); std::iota(by_time.begin(), by_time.end(), std::size_t(0)); stable_order(by_time, tv); }
  std::vector<std::vector<std::size_t>> by_pred(ipcw ? K : 0);
  for (std::size_t j = 0; j < T; ++j) {
    std::vector<double> wj;
    if (W) wj.assign(W + j * N, W + (j + 1) * N);
    else if (ipcw) wj = ipcw_weights(tv, cv, times[j], cwp, &by_time);
    const std::vector<double>* wp = ipcw ? &wj : nullptr;
    std::vector<std::vector<double>> IF(K);
    for (std::size_t r = 0; r < K; ++r) {
      const std::size_t slot = r * T + j, off = slot * (N + 1);
      const double* x = pred + slot * N;
      CdRocCurve c;
      if (ipcw) {
        if (j == 0 || !std::equal(x, x + N, x - N)) {
          by_pred[r].resize(N); std::iota(by_pred[r].begin(), by_pred[r].end(), std::size_t(0)); stable_order(by_pred[r], x);
        }
        c = roc_cd_ipcw(tv, cv, interest, x, times[j], controls == 1, wp, cwp, &by_pred[r]);
      }
      else if (estimator < 3) c = roc_cd_surv(tv, cv, interest, x, times[j], estimator, span, cwp);
      else if (estimator == 3) c = roc_cd_recursive(N, time, cause, interest, x, times[j], cw);
      else if (estimator == 5) c = roc_cd_weighted(N, time, cause, interest, x, times[j], span, cw);
      else {
        std::vector<double> surv;
        if (!cox_surv_at(n, time, cause, interest, x, cw, times[j], surv)) return -4;
        c = roc_cd_model(N, x, surv.data(), cw);
      }
      m[slot] = static_cast<int>(c.thr.size());
      for (std::size_t q = 0; q < c.thr.size(); ++q) {
        thr[off + q] = c.thr[q]; sens[off + q] = c.sens[q]; spec[off + q] = c.spec[q]; ppv[off + q] = c.ppv[q]; npv[off + q] = c.npv[q];
      }
      auc[slot] = roc_area(c);
      if (estimator == 0 && !c.thr.empty()) {
        std::vector<double> if_brier;
        double a_if = 0.0, b_if = 0.0;
        const std::vector<double> pr(x, x + N);
        score_influence(tv, cv, interest, pr, times[j], IF[r], if_brier, a_if, b_if, wp, cwp, ci, controls == 1, 2, &by_pred[r]);
      }
    }
    roc_if_cov(IF, cluster, cov + j * K * K);
    if (aif)
      for (std::size_t r = 0; r < K; ++r) {
        double* out = aif + (r * T + j) * N;
        for (std::size_t i = 0; i < N; ++i) out[i] = IF[r].empty() ? std::numeric_limits<double>::quiet_NaN() : IF[r][i];
      }
  }
  return 0;
} catch (...) { return -9; }

int sc_roc_contrast(int M, const double* auc, const double* cov, double z, double* ci, double* cmp) try {
  if (M < 1 || !auc || !cov || !ci || (M > 1 && !cmp)) return -1;
  if (!(z > 0.0) || !std::isfinite(z)) return -2;
  roc_contrast(static_cast<std::size_t>(M), auc, cov, z, ci, cmp);
  return 0;
} catch (...) { return -9; }

int sc_net_benefit(int n, const double* time, const int* cause, int interest, const double* pred, double t, int m,
                   const double* thr, double* nb, double* nb_all, const double* cw) try {
  if (int rc = check_outcome(n, time, cause)) return rc;
  if (int rc = check_design(n, cw, nullptr)) return rc;
  const std::vector<double> cwv = cw ? std::vector<double>(cw, cw + n) : std::vector<double>();
  if (!pred || m < 1 || !thr || !nb || !nb_all || interest < 1) return -1;
  if (!finite_n(pred, static_cast<std::size_t>(n)) || !std::isfinite(t)) return -2;
  std::vector<double> a, b;
  net_benefit(std::vector<double>(time, time + n), std::vector<int>(cause, cause + n), interest,
              std::vector<double>(pred, pred + n), t, std::vector<double>(thr, thr + m), a, b, cw ? &cwv : nullptr);
  for (int k = 0; k < m; ++k) { nb[k] = a[k]; nb_all[k] = b[k]; }
  return 0;
} catch (...) { return -9; }

int sc_smooth_calibration(int n, const double* time, const int* cause, int interest, const double* pred, double t,
                          double* observed, double* out, const double* cw, int ngrid, const double* grid, double* grid_obs) try {
  if (int rc = check_outcome(n, time, cause)) return rc;
  if (int rc = check_design(n, cw, nullptr)) return rc;
  const std::vector<double> cwv = cw ? std::vector<double>(cw, cw + n) : std::vector<double>();
  if (!pred || !out || interest < 1) return -1;
  if (!finite_n(pred, static_cast<std::size_t>(n)) || !std::isfinite(t)) return -2;
  if (ngrid < 0 || (ngrid > 0 && (!grid || !grid_obs || !finite_n(grid, static_cast<std::size_t>(ngrid))))) return ngrid < 0 ? -1 : -2;
  std::vector<double> obs, gv, go;
  if (ngrid > 0) gv.assign(grid, grid + ngrid);
  const SmoothCalibration s = smooth_calibration(std::vector<double>(time, time + n), std::vector<int>(cause, cause + n),
                                                 interest, std::vector<double>(pred, pred + n), t, &obs, cw ? &cwv : nullptr,
                                                 ngrid > 0 ? &gv : nullptr, ngrid > 0 ? &go : nullptr);
  for (int g = 0; g < ngrid; ++g) grid_obs[g] = s.ok ? go[static_cast<std::size_t>(g)] : kMissing;
  out[0] = s.ici; out[1] = s.e50; out[2] = s.e90;
  if (observed) for (int i = 0; i < n; ++i) observed[i] = s.ok ? obs[static_cast<std::size_t>(i)] : kMissing;
  return s.ok ? 0 : 1;
} catch (...) { return -9; }

int sc_binary_calibration(int n, const int* y, const double* pred, double z, const double* cw, const int* cluster, double* observed, double* out,
                          int ngrid, const double* grid, double* grid_obs) try {
  if (n < 1 || !y || !pred || !out || ngrid < 0) return -1;
  if (int rc = check_design(n, cw, cluster)) return rc;
  if (!finite_n(pred, static_cast<std::size_t>(n)) || !std::isfinite(z)) return -2;
  if (ngrid > 0 && (!grid || !grid_obs || !finite_n(grid, static_cast<std::size_t>(ngrid)))) return -2;
  bool has[2] = {false, false};
  for (int i = 0; i < n; ++i) {
    if ((y[i] != 0 && y[i] != 1) || pred[i] < 0.0 || pred[i] > 1.0) return -2;
    if (!cw || cw[i] > 0.0) has[y[i]] = true;
  }
  if (!has[0] || !has[1]) return -3;
  std::vector<double> obs, gv, go;
  if (ngrid > 0) gv.assign(grid, grid + ngrid);
  const BinaryCalibration s = binary_calibration(static_cast<std::size_t>(n), y, pred, cw, cluster, &obs, ngrid > 0 ? &gv : nullptr, ngrid > 0 ? &go : nullptr);
  for (int g = 0; g < ngrid; ++g) grid_obs[g] = go[static_cast<std::size_t>(g)];
  if (observed) std::copy(obs.begin(), obs.end(), observed);
  const double v[11] = {s.ici, s.e50, s.e90, s.slope, s.slope_se, s.slope - z * s.slope_se, s.slope + z * s.slope_se,
                        s.large, s.large_se, s.large - z * s.large_se, s.large + z * s.large_se};
  std::copy(v, v + 11, out);
  return s.curve ? 0 : 1;
} catch (...) { return -9; }

int sc_pseudo_calibration(int n, const double* time, const int* cause, int interest, const double* pred, double t, double bandwidth,
                          double* observed, double* pseudo, double* out, int ngrid, const double* grid, double* grid_obs) try {
  if (int rc = check_outcome(n, time, cause)) return rc;
  if (!pred || !out || interest < 1) return -1;
  if (!finite_n(pred, static_cast<std::size_t>(n)) || !std::isfinite(t)) return -2;
  if (ngrid < 0 || (ngrid > 0 && (!grid || !grid_obs))) return -1;
  if (ngrid > 0 && !finite_n(grid, static_cast<std::size_t>(ngrid))) return -2;
  std::vector<double> obs, ps, gv, go;
  double used = kMissing;
  if (ngrid > 0) gv.assign(grid, grid + ngrid);
  const SmoothCalibration s = pseudo_calibration(std::vector<double>(time, time + n), std::vector<int>(cause, cause + n), interest,
                                                 std::vector<double>(pred, pred + n), t, bandwidth, obs, ps, used,
                                                 ngrid > 0 ? &gv : nullptr, ngrid > 0 ? &go : nullptr);
  for (int g = 0; g < ngrid; ++g) grid_obs[g] = s.ok ? go[static_cast<std::size_t>(g)] : kMissing;
  out[0] = s.ici; out[1] = s.e50; out[2] = s.e90; out[3] = used;
  if (observed) for (int i = 0; i < n; ++i) observed[i] = s.ok ? obs[static_cast<std::size_t>(i)] : kMissing;
  if (pseudo) for (int i = 0; i < n; ++i) pseudo[i] = s.ok ? ps[static_cast<std::size_t>(i)] : kMissing;
  return s.ok ? 0 : 1;
} catch (...) { return -9; }

// Inverse probability of censoring weights W[j * n + i] of every subject at horizon times[j], and G_i(X_i-) (gown), from
//   type 0: the marginal Kaplan-Meier estimate of the censoring distribution (Graf et al. 1999, sec. 6: weights 1 / G(T_i) and 1 / G(t*)),
//   type 1: Kaplan-Meier within the strata (strata codes 0, 1, ...): the nonparametric conditional censoring model of Gerds &
//           Schumacher (2006, sec. 5.2, item 3) for a categorical covariate, as used within strata in their sec. 7,
//   type 2: a Cox model for the censoring time on the p columns of X with Breslow baseline, stratified when strata is given
//           (Gerds & Schumacher 2006, sec. 5.2, item 1; Gerds, Kattan, Schumacher & Yu 2013, Stat Med 32:2173-2184, sec. 4: a working
//           Cox regression model for the censoring times). Events precede censorings at tied times.
// Weight: event of any cause at X_i <= t: 1 / G_i(X_i-); X_i > t: 1 / G_i(t); censored before t: 0.
// Returns -5 when the Cox model for the censoring does not converge, -7 when a censoring survival is zero where it is needed.
int sc_ipcw_weights(int n, const double* time, const int* cause, int type, int p, const double* X, const int* strata, int nt,
                    const double* times, double* W, double* gown, const double* cw) try {
  if (int rc = check_outcome(n, time, cause)) return rc;
  if (int rc = check_design(n, cw, nullptr)) return rc;
  if (type < 0 || type > 2 || nt < 1 || !times || !W || !gown) return -1;
  if (type == 2 && (p < 1 || !X || !finite_n(X, static_cast<std::size_t>(n) * p))) return -1;
  if (type >= 1 && type == 1 && !strata) return -1;
  if (!finite_n(times, static_cast<std::size_t>(nt))) return -2;
  const std::size_t N = static_cast<std::size_t>(n);
  std::fill(W, W + N * nt, 0.0);
  if (type <= 1) {
    int S = 1;
    if (type == 1) { for (int i = 0; i < n; ++i) { if (strata[i] < 0) return -1; S = std::max(S, strata[i] + 1); } }
    for (int s = 0; s < S; ++s) {
      std::vector<std::size_t> idx;
      for (int i = 0; i < n; ++i) if (type == 0 || strata[i] == s) idx.push_back(static_cast<std::size_t>(i));
      if (idx.empty()) continue;
      std::vector<double> tg(idx.size()), wg(idx.size(), 1.0); std::vector<int> cg(idx.size());
      for (std::size_t q = 0; q < idx.size(); ++q) { tg[q] = time[idx[q]]; cg[q] = cause[idx[q]]; if (cw) wg[q] = cw[idx[q]]; }
      const std::vector<double> gm = assess_detail::g_minus(tg.data(), cg.data(), idx.size(), cw ? wg.data() : nullptr);
      for (std::size_t q = 0; q < idx.size(); ++q) gown[idx[q]] = gm[q];
      for (int j = 0; j < nt; ++j) {
        const std::vector<double> wj = ipcw_weights(tg, cg, times[j], cw ? &wg : nullptr);
        for (std::size_t q = 0; q < idx.size(); ++q) W[static_cast<std::size_t>(j) * N + idx[q]] = wj[q];
      }
    }
    return 0;
  }
  // Cox model for the censoring time
  std::vector<int> cens(N);
  int ncens = 0;
  for (int i = 0; i < n; ++i) { cens[i] = cause[i] == 0; ncens += cens[i]; }
  if (ncens == 0) {                                    // nothing is censored: G = 1
    for (int i = 0; i < n; ++i) gown[i] = 1.0;
    for (int j = 0; j < nt; ++j) for (int i = 0; i < n; ++i) W[static_cast<std::size_t>(j) * N + i] = 1.0;
    return 0;
  }
  std::vector<double> beta(p, 0.0), var(static_cast<std::size_t>(p) * p);
  sc_fit_info info = sc_fit_info();
  if (int rc = sc_coxph_ext(n, p, nullptr, time, cens.data(), strata, X, cw, nullptr, 0, 100, 1e-10, beta.data(), var.data(), &info)) return rc;
  if (!info.converged || info.flags != 0) return -5;
  std::vector<double> bt(N), bh(N); std::vector<int> bs(N); int m = 0;
  // baseline at the means of the covariates: at 0 it can under- or overflow when the values are far from 0 (for example calendar years)
  std::vector<double> mean(static_cast<std::size_t>(p), 0.0);
  for (int j = 0; j < p; ++j) {
    long double s = 0.0L;
    for (std::size_t i = 0; i < N; ++i) s += X[i * static_cast<std::size_t>(p) + static_cast<std::size_t>(j)];
    mean[static_cast<std::size_t>(j)] = static_cast<double>(s / static_cast<long double>(N));
  }
  if (int rc = sc_coxph_ext_baseline(n, p, nullptr, time, cens.data(), strata, X, cw, nullptr, 0, beta.data(), mean.data(), bt.data(), bh.data(), bs.data(), &m)) return rc;
  int S = 1;
  if (strata) for (int i = 0; i < n; ++i) S = std::max(S, strata[i] + 1);
  std::vector<std::vector<double>> st(S), sh(S);
  for (int k = 0; k < m; ++k) { const int s = strata ? bs[k] : 0; st[s].push_back(bt[k]); sh[s].push_back(bh[k]); }
  auto H = [&](int s, double t, bool left) {            // Breslow cumulative hazard of stratum s at t (left: at t-)
    const std::vector<double>& x = st[s];
    const std::size_t k = left ? static_cast<std::size_t>(std::lower_bound(x.begin(), x.end(), t) - x.begin())
                               : static_cast<std::size_t>(std::upper_bound(x.begin(), x.end(), t) - x.begin());
    return k == 0 ? 0.0 : sh[s][k - 1];
  };
  for (int i = 0; i < n; ++i) {
    const int s = strata ? strata[i] : 0;
    double lp = 0.0;
    for (int j = 0; j < p; ++j) lp += (X[static_cast<std::size_t>(i) * p + j] - mean[static_cast<std::size_t>(j)]) * beta[j];
    const double e = std::exp(lp);
    gown[i] = std::exp(-H(s, time[i], true) * e);
    for (int j = 0; j < nt; ++j) {
      double w = 0.0;
      if (time[i] <= times[j]) { if (cause[i] != 0) { if (!(gown[i] > 0.0)) return -7; w = 1.0 / gown[i]; } }
      else { const double g = std::exp(-H(s, times[j], false) * e); if (!(g > 0.0)) return -7; w = 1.0 / g; }
      W[static_cast<std::size_t>(j) * N + i] = w;
    }
  }
  return 0;
} catch (...) { return -9; }

int sc_mean_curve(int m, const double* grid, const double* y, double* out) try {
  if (m < 1 || !grid || !y || !out) return -1;
  *out = mean_curve(static_cast<std::size_t>(m), grid, y);
  return 0;
} catch (...) { return -9; }

}  // extern "C"
