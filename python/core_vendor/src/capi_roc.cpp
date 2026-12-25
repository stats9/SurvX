// SurvX: C API of the ROC analysis (survcore/roc.hpp).
#include "survcore/survcore.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <utility>
#include <vector>

#include "survcore/phtest.hpp"
#include "survcore/roc.hpp"
#include "survcore/roc_smooth.hpp"

using namespace survcore;

int sc_roc_binary(int n, const int* y, int M, const double* pred, const double* cw, const int* cluster, int* m, double* thr,
                  double* sens, double* spec, double* auc, double* cov) try {
  if (n <= 0 || M <= 0 || !y || !pred || !m || !thr || !sens || !spec || !auc || !cov) return -1;
  const std::size_t N = static_cast<std::size_t>(n), K = static_cast<std::size_t>(M);
  for (std::size_t i = 0; i < N; ++i) if (y[i] != 0 && y[i] != 1) return -1;
  for (std::size_t k = 0; k < N * K; ++k) if (!std::isfinite(pred[k])) return -2;
  if (cw) {
    double s = 0.0;
    for (std::size_t i = 0; i < N; ++i) { if (!(cw[i] >= 0.0) || !std::isfinite(cw[i])) return -2; s += cw[i]; }
    if (!(s > 0.0)) return -2;
  }
  if (cluster) for (std::size_t i = 0; i < N; ++i) if (cluster[i] < 0 || cluster[i] >= n) return -2;
  for (std::size_t r = 0; r < K; ++r) {
    const BinaryRocCurve c = binary_roc_curve(N, y, pred + r * N, cw);
    m[r] = static_cast<int>(c.thr.size());
    const std::size_t off = r * (N + 1);
    for (std::size_t q = 0; q < c.thr.size(); ++q) { thr[off + q] = c.thr[q]; sens[off + q] = c.sens[q]; spec[off + q] = c.spec[q]; }
  }
  if (!binary_roc_auc(N, y, K, pred, cw, cluster, auc, cov)) return -3;
  return 0;
} catch (...) { return -9; }

int sc_roc_smooth(int n, const int* y, const double* x, int method, double adjust, double level, int maxpts, int* m, double* thr,
                  double* sens, double* spec, double* ppv, double* npv, double* par) try {
  if (n <= 0 || method < 1 || method > 2 || maxpts < SC_ROC_SMOOTH_PTS || !y || !x || !m || !thr || !sens || !spec || !ppv || !npv || !par) return -1;
  const std::size_t N = static_cast<std::size_t>(n);
  std::size_t n1 = 0;
  for (std::size_t i = 0; i < N; ++i) { if (y[i] != 0 && y[i] != 1) return -1; n1 += static_cast<std::size_t>(y[i]); }
  for (std::size_t i = 0; i < N; ++i) if (!std::isfinite(x[i])) return -2;
  if (!(level > 0.0 && level < 1.0) || !(adjust > 0.0) || !std::isfinite(adjust)) return -2;
  if (n1 == 0 || n1 == N) return -3;
  double emp = 0.0, var = 0.0;
  if (!binary_roc_auc(N, y, 1, x, nullptr, nullptr, &emp, &var)) return -3;
  const double z = qnorm_p(0.5 + 0.5 * level), nan = std::numeric_limits<double>::quiet_NaN();
  SmoothRocCurve c;
  if (method == 1) {
    BinormalRocFit f;
    if (!binormal_roc_fit(N, y, x, emp, f)) return -4;
    c = binormal_roc_curve(f.a, f.b);
    const double q = 1.0 + f.b * f.b, u = f.a / std::sqrt(q);
    const double auc = pnorm_std(u), dens = std::exp(-0.5 * u * u) / std::sqrt(2.0 * 3.14159265358979323846);
    const double da = dens / std::sqrt(q), db = -dens * f.a * f.b / (q * std::sqrt(q));
    const double se = std::sqrt(da * da * f.var_a + 2.0 * da * db * f.cov_ab + db * db * f.var_b);
    par[0] = auc; par[1] = se; par[2] = auc - z * se; par[3] = auc + z * se;
    par[4] = f.a; par[5] = f.b; par[6] = std::sqrt(f.var_a); par[7] = std::sqrt(f.var_b);
  } else {
    double h0 = 0.0, h1 = 0.0;
    if (!kernel_roc_curve(N, y, x, adjust, h0, h1, c)) return -5;
    const double auc = smooth_roc_area(c), se = std::sqrt(var);
    par[0] = auc; par[1] = se; par[2] = par[3] = nan;
    if (auc < 1.0 && std::isfinite(se)) {   // Zou et al. (1997), eq. (7)
      par[2] = 1.0 - (1.0 - auc) * std::exp(z * se / (1.0 - auc));
      par[3] = 1.0 - (1.0 - auc) * std::exp(-z * se / (1.0 - auc));
    }
    par[4] = h0; par[5] = h1; par[6] = par[7] = nan;
  }
  if (c.thr.size() > static_cast<std::size_t>(maxpts)) return -8;
  *m = static_cast<int>(c.thr.size());
  const double p = static_cast<double>(n1) / static_cast<double>(N);
  for (std::size_t k = 0; k < c.thr.size(); ++k) {
    thr[k] = c.thr[k]; sens[k] = c.tpr[k]; spec[k] = 1.0 - c.fpr[k];
    const double tp = p * c.tpr[k], fp = (1.0 - p) * c.fpr[k], tn = (1.0 - p) * (1.0 - c.fpr[k]), fn = p * (1.0 - c.tpr[k]);
    ppv[k] = tp + fp > 0.0 ? tp / (tp + fp) : nan;
    npv[k] = tn + fn > 0.0 ? tn / (tn + fn) : nan;
  }
  return 0;
} catch (...) { return -9; }

namespace {
// the checks of sc_roc_smooth shared by the intervals of the kernel curve
int kernel_roc_input(int n, const int* y, const double* x, double adjust, double level, std::vector<int>& yy, KernelRocGroups& g,
                     bool mirrored) {
  if (n <= 0 || !y || !x) return -1;
  const std::size_t N = static_cast<std::size_t>(n);
  std::size_t n1 = 0;
  for (std::size_t i = 0; i < N; ++i) { if (y[i] != 0 && y[i] != 1) return -1; n1 += static_cast<std::size_t>(y[i]); }
  for (std::size_t i = 0; i < N; ++i) if (!std::isfinite(x[i])) return -2;
  if (!(level > 0.0 && level < 1.0) || !(adjust > 0.0) || !std::isfinite(adjust)) return -2;
  if (n1 == 0 || n1 == N) return -3;
  yy.assign(y, y + N);
  std::vector<double> xx(x, x + N);
  if (mirrored) for (std::size_t i = 0; i < N; ++i) { yy[i] = 1 - yy[i]; xx[i] = -xx[i]; }
  return kernel_roc_groups(N, yy.data(), xx.data(), adjust, g) ? 0 : -5;
}
}  // namespace

int sc_roc_kernel_band(int n, const int* y, const double* x, double adjust, double level, int np, const double* fpr, double* sens,
                       double* lower, double* upper) try {
  if (np <= 0 || !fpr || !sens || !lower || !upper) return -1;
  std::vector<int> yy;
  KernelRocGroups g;
  const int rc = kernel_roc_input(n, y, x, adjust, level, yy, g, false);
  if (rc != 0) return rc;
  for (int i = 0; i < np; ++i) if (!(fpr[i] >= 0.0 && fpr[i] <= 1.0)) return -2;
  const double z = qnorm_p(0.5 + 0.5 * level);
  for (int i = 0; i < np; ++i) kernel_roc_vertical(g, fpr[i], z, sens[i], lower[i], upper[i]);
  return 0;
} catch (...) { return -9; }

int sc_roc_kernel_points(int n, const int* y, const double* x, double adjust, double level, int nt, const double* thresholds,
                         double* out) try {
  if (nt <= 0 || !thresholds || !out) return -1;
  std::vector<int> yy;
  KernelRocGroups g;
  const int rc = kernel_roc_input(n, y, x, adjust, level, yy, g, false);
  if (rc != 0) return rc;
  for (int i = 0; i < nt; ++i) if (std::isnan(thresholds[i])) return -2;
  const double z = qnorm_p(0.5 + 0.5 * level), nan = std::numeric_limits<double>::quiet_NaN();
  const double p = static_cast<double>(g.x1.size()) / static_cast<double>(n);
  for (int i = 0; i < nt; ++i) {
    double r[6];
    kernel_roc_rectangle(g, thresholds[i], z, r);
    const double tp = p * r[0], fp = (1.0 - p) * (1.0 - r[1]), tn = (1.0 - p) * r[1], fn = p * (1.0 - r[0]);
    double* o = out + 8 * static_cast<std::size_t>(i);
    o[0] = r[0]; o[1] = r[1];
    o[2] = tp + fp > 0.0 ? tp / (tp + fp) : nan;
    o[3] = tn + fn > 0.0 ? tn / (tn + fn) : nan;
    o[4] = r[2]; o[5] = r[3]; o[6] = r[4]; o[7] = r[5];
  }
  return 0;
} catch (...) { return -9; }

int sc_roc_kernel_partial(int n, const int* y, const double* x, double adjust, double level, int focus, double lo, double hi,
                          double area, double* out) try {
  if (focus < 0 || focus > 1 || !out) return -1;
  std::vector<int> yy;
  KernelRocGroups g;
  const int rc = kernel_roc_input(n, y, x, adjust, level, yy, g, focus == 1);
  if (rc != 0) return rc;
  if (!(lo >= 0.0 && hi <= 1.0 && lo < hi) || !std::isfinite(area)) return -2;
  const double a = 1.0 - hi, b = 1.0 - lo, width = b - a, nan = std::numeric_limits<double>::quiet_NaN();
  for (int c = 0; c < 5; ++c) out[c] = nan;
  const double se = std::sqrt(kernel_roc_partial_var(g, a, b, 2000));
  out[0] = se;
  if (!std::isfinite(se) || !(area < width)) return 0;
  const double z = qnorm_p(0.5 + 0.5 * level), rest = width - area;   // Zou et al. (1997), sec. 4: eq. (7) with 1 replaced by the width
  out[1] = width - rest * std::exp(z * se / rest);
  out[2] = width - rest * std::exp(-z * se / rest);
  const double smallest = width * (a + b) / 2.0;                       // McClish (1989): the area below the chance line
  if (width > smallest) for (int c = 0; c < 2; ++c) out[3 + c] = 0.5 * (1.0 + (out[1 + c] - smallest) / (width - smallest));
  return 0;
} catch (...) { return -9; }

int sc_roc_cutoff(int m, const double* sens, const double* spec, int criterion, const double* params, int* index,
                  double* value) try {
  if (m <= 0 || !sens || !spec || !params || !index || !value) return -1;
  if (criterion < 0 || criterion > 16) return -1;
  for (int k = 0; k < m; ++k) if (!std::isfinite(sens[k]) || !std::isfinite(spec[k])) return -2;
  if ((criterion == 2 || criterion == 3 || (criterion >= 10 && criterion <= 15)) && !(params[0] >= 0.0 && params[0] <= 1.0)) return -2;
  if ((criterion == 12 || criterion == 13) && !(params[2] >= 0.0 && params[2] <= 1.0)) return -2;
  if (criterion == 16 && !(params[3] > 0.0 && params[4] > 0.0 && std::isfinite(params[3] + params[4]) && params[5] >= 0.0 &&
                           params[5] < 0.5)) return -2;
  if (criterion == 3 && !(params[1] > 0.0 && std::isfinite(params[1]))) return -2;
  if ((criterion == 4 || criterion == 5) && !(params[2] >= 0.0 && params[2] <= 1.0)) return -2;
  return roc_cutoff(static_cast<std::size_t>(m), sens, spec, criterion, params, index, value);
} catch (...) { return -9; }

int sc_roc_simband(int n, int M, int nt, const double* aif, const int* cluster, const double* auc, double level, int B,
                   unsigned long long seed, double* lower, double* upper, double* crit) try {
  if (n < 2 || M < 1 || nt < 1 || !aif || !auc || !lower || !upper || !crit) return -1;
  if (!(level > 0.0 && level < 1.0) || B < 100) return -1;
  if (cluster) {
    int mx = 0;
    for (int i = 0; i < n; ++i) { if (cluster[i] < 0 || cluster[i] >= n) return -2; mx = std::max(mx, cluster[i]); }
    if (mx < 1) return -2;
  }
  roc_simband(static_cast<std::size_t>(n), static_cast<std::size_t>(M), static_cast<std::size_t>(nt), aif, cluster, auc, level, B,
              static_cast<std::uint64_t>(seed), lower, upper, crit);
  return 0;
} catch (...) { return -9; }

int sc_roc_at_spec(int m, const double* sens, const double* spec, int ng, const double* grid, double* out) try {
  if (m <= 0 || ng <= 0 || !sens || !spec || !grid || !out) return -1;
  for (int k = 0; k < m; ++k) if (!std::isfinite(sens[k]) || !std::isfinite(spec[k])) return -2;
  for (int g = 0; g < ng; ++g) if (!(grid[g] >= 0.0 && grid[g] <= 1.0)) return -2;
  roc_at_spec(static_cast<std::size_t>(m), sens, spec, static_cast<std::size_t>(ng), grid, out);
  return 0;
} catch (...) { return -9; }

int sc_roc_partial(int m, const double* sens, const double* spec, int focus, double lo, double hi, double* out) try {
  if (m <= 0 || focus < 0 || focus > 1 || !sens || !spec || !out) return -1;
  for (int k = 0; k < m; ++k) if (!std::isfinite(sens[k]) || !std::isfinite(spec[k])) return -2;
  if (!(lo >= 0.0 && hi <= 1.0 && lo < hi)) return -2;
  return roc_partial(static_cast<std::size_t>(m), sens, spec, focus, lo, hi, out) ? 0 : -2;
} catch (...) { return -9; }

int sc_roc_id(int n, const double* entry, const double* time, const int* cause, int interest, int M, const double* pred,
              const double* cw, int method, double span, double tau, int nt, const double* times, int* m, double* thr,
              double* sens, double* spec, double* auc, double* gamma, int* ne, double* etime, double* eauc, double* egamma,
              double* conc) try {
  if (n <= 0 || M <= 0 || nt <= 0 || !time || !cause || !pred || !times || !m || !thr || !sens || !spec || !auc || !gamma ||
      !ne || !etime || (eauc && (!egamma || !conc)) || method < 0 || method > 2 || interest < 1) return -1;
  const std::size_t N = static_cast<std::size_t>(n), K = static_cast<std::size_t>(M), J = static_cast<std::size_t>(nt);
  bool competing = false;
  double wsum = 0.0;
  for (std::size_t i = 0; i < N; ++i) {
    if (!std::isfinite(time[i]) || time[i] < 0.0 || cause[i] < 0) return -2;
    if (entry && (!std::isfinite(entry[i]) || entry[i] < 0.0 || !(entry[i] < time[i]))) return -2;
    if (cw && (!std::isfinite(cw[i]) || cw[i] < 0.0)) return -2;
    wsum += cw ? cw[i] : 1.0;
    if (cause[i] > 0 && cause[i] != interest) competing = true;
  }
  if (!(wsum > 0.0)) return -2;
  for (std::size_t k = 0; k < N * K; ++k) if (!std::isfinite(pred[k])) return -2;
  for (std::size_t j = 0; j < J; ++j) if (!std::isfinite(times[j]) || !(times[j] > 0.0)) return -2;
  if (!(tau > 0.0)) return -2;
  std::vector<double> ev, evw;
  std::vector<int> status(N, 0);
  for (std::size_t i = 0; i < N; ++i) status[i] = cause[i] == interest ? 1 : 0;
  std::vector<std::pair<double, double>> pe;
  for (std::size_t i = 0; i < N; ++i) if (status[i] == 1 && (!cw || cw[i] > 0.0)) pe.emplace_back(time[i], cw ? cw[i] : 1.0);
  if (pe.empty()) return -3;
  std::sort(pe.begin(), pe.end());
  for (const auto& q : pe) ev.push_back(q.first);
  std::vector<double> ut = ev;
  ut.erase(std::unique(ut.begin(), ut.end()), ut.end());
  if (method != 0 && !(span > 0.0 && span <= 1.0)) return -2;
  if (method == 1 && std::nearbyint(span * static_cast<double>(ev.size())) < 2.0) return -2;
  if (method == 2 && std::nearbyint(span * static_cast<double>(ut.size()) / 2.0) < 1.0) return -2;
  *ne = static_cast<int>(ut.size());
  for (std::size_t j = 0; j < ut.size(); ++j) etime[j] = ut[j];
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t r = 0; r < K; ++r) {
    const double* x = pred + r * N;
    const IdRocData d{N, entry, time, cause, interest, x, cw};
    std::vector<std::size_t> ord(N);
    std::iota(ord.begin(), ord.end(), std::size_t(0));
    stable_order_down(ord, x);
    // the coefficient: constant of the Cox model (method 0) or of the residual smoother (method 1)
    bool constant = true;
    for (std::size_t i = 1; i < N; ++i) if (x[i] != x[0]) constant = false;
    double beta = 0.0, var = 0.0;
    std::vector<double> scaled, st, sw;
    if (!constant && method != 2) {
      sc_fit_info info;
      if (sc_coxph_ext(n, 1, entry, time, status.data(), nullptr, x, cw, nullptr, 1, 50, 1e-10, &beta, &var, &info) != 0 ||
          !std::isfinite(beta) || !std::isfinite(var)) return -4;
      if (method == 1) {
        const int term = 0;
        const PhTest ph = ph_test(N, 1, time, status.data(), x, &beta, &var, cw, nullptr, entry, nullptr, true, PHT_IDENTITY, &term, 1);
        for (std::size_t q = 0; q < ph.rows.size(); ++q) {
          const double wq = cw ? cw[ph.rows[q]] : 1.0;
          if (!(wq > 0.0)) continue;
          scaled.push_back(ph.scaled[q]); st.push_back(ph.time[q]); sw.push_back(wq);
        }
      }
    }
    std::unique_ptr<const IdLocalData> local;
    if (!constant && method == 2) local = std::make_unique<const IdLocalData>(d, ut);
    auto coef = [&](double t) {
      if (constant) return 0.0;
      if (method == 0) return beta;
      if (method == 1) return roc_id_smooth(st, scaled, sw, t, span);
      return roc_id_local(*local, t, span);
    };
    for (std::size_t j = 0; j < J; ++j) {
      const std::size_t slot = r * J + j, off = slot * (N + 1);
      const double g = coef(times[j]);
      const CdRocCurve c = roc_id_curve(d, ord, times[j], g);
      gamma[slot] = g;
      auc[slot] = roc_area(c);
      m[slot] = static_cast<int>(c.thr.size());
      for (std::size_t q = 0; q < c.thr.size(); ++q) { thr[off + q] = c.thr[q]; sens[off + q] = c.sens[q]; spec[off + q] = c.spec[q]; }
    }
    if (!eauc) continue;                                 // only the curves at the given times are wanted (resampling)
    for (std::size_t j = 0; j < ut.size(); ++j) {
      const double g = coef(ut[j]);
      egamma[r * N + j] = g;
      eauc[r * N + j] = roc_area(roc_id_curve(d, ord, ut[j], g));
    }
    conc[r] = nan;
    if (!competing) {
      const std::vector<double> wj = roc_id_weights(d, ut);
      double num = 0.0, den = 0.0;
      for (std::size_t j = 0; j < ut.size() && ut[j] <= tau; ++j) {
        if (!(wj[j] > 0.0)) continue;            // no weight: the last event time when nobody survives it
        num += wj[j] * eauc[r * N + j];
        den += wj[j];
      }
      if (den > 0.0) conc[r] = num / den;
    }
  }
  return 0;
} catch (...) { return -9; }

int sc_roc_static(int n, const double* time, const int* status, int M, const double* pred, const double* cw, int link,
                  int basis, int degree, double rho, double trim, double tau, int nt, const double* times, int* m, double* thr,
                  double* sens, double* spec, double* auc, int* ne, double* etime, double* eauc, double* coef,
                  double* base) try {
  if (n <= 0 || M <= 0 || nt <= 0 || !time || !status || !pred || !times || !m || !thr || !sens || !spec || !auc || !ne ||
      !etime || !coef || !base || link < 0 || link > 1 || basis < 0 || basis > 1 || degree < 1 || degree > 3) return -1;
  const std::size_t N = static_cast<std::size_t>(n), K = static_cast<std::size_t>(M), J = static_cast<std::size_t>(nt),
                    q = static_cast<std::size_t>(degree);
  if (!(rho >= 0.0) || !std::isfinite(rho) || !(trim >= 0.0 && trim < 0.5) || !(tau > 0.0) || !std::isfinite(tau)) return -2;
  double wsum = 0.0, cases = 0.0, ctrl = 0.0;
  for (std::size_t i = 0; i < N; ++i) {
    if (!std::isfinite(time[i]) || time[i] < 0.0 || status[i] < 0 || status[i] > 1) return -2;
    if (basis == 0 && status[i] == 1 && !(time[i] > 0.0)) return -2;
    if (cw && (!std::isfinite(cw[i]) || cw[i] < 0.0)) return -2;
    const double w = cw ? cw[i] : 1.0;
    wsum += w;
    if (time[i] > tau) ctrl += w; else if (status[i] == 1) cases += w;
  }
  if (!(wsum > 0.0)) return -2;
  if (!(cases > 0.0) || !(ctrl > 0.0)) return -3;
  for (std::size_t k = 0; k < N * K; ++k) if (!std::isfinite(pred[k])) return -2;
  for (std::size_t j = 0; j < J; ++j) if (!std::isfinite(times[j]) || !(times[j] > 0.0) || times[j] > tau) return -2;
  const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
  for (std::size_t r = 0; r < K; ++r) {
    const StaticRocFit fit = roc_static_fit(N, time, status, pred + r * N, cw, link, basis, q, rho, trim, tau);
    if (!fit.ok) return -4;
    const std::size_t T = fit.thr.size();
    auto curve = [&](double t) {
      CdRocCurve c;
      c.add(inf, 0.0, 1.0, nan, nan);
      for (std::size_t k = 0; k < T; ++k) c.add(fit.thr[k], roc_static_tpr(fit, link, basis, t, k), 1.0 - fit.f[k], nan, nan);
      return c;
    };
    for (std::size_t j = 0; j < J; ++j) {
      const std::size_t slot = r * J + j, off = slot * (N + 1);
      const CdRocCurve c = curve(times[j]);
      auc[slot] = roc_area(c);
      m[slot] = static_cast<int>(c.thr.size());
      for (std::size_t k = 0; k < c.thr.size(); ++k) { thr[off + k] = c.thr[k]; sens[off + k] = c.sens[k]; spec[off + k] = c.spec[k]; }
    }
    *ne = static_cast<int>(fit.ut.size());
    for (std::size_t j = 0; j < fit.ut.size(); ++j) {
      etime[j] = fit.ut[j];
      if (eauc) eauc[r * N + j] = fit.ut[j] > 0.0 || basis == 1 ? roc_area(curve(fit.ut[j])) : nan;
    }
    // coefficients of the basis in the units of z = log t or t, and the baseline h(y)
    double shift = 0.0;
    for (std::size_t a = 0; a < q; ++a) coef[r * q + a] = std::isfinite(fit.alpha[a]) ? 0.0 : nan;
    for (std::size_t k = 1; k <= q; ++k) {
      const double ak = fit.alpha[k - 1];
      if (!std::isfinite(ak)) continue;
      const double scale = ak / std::pow(fit.sd, static_cast<double>(k));
      double binom = 1.0;                                   // C(k, j)
      for (std::size_t j = 0; j <= k; ++j) {
        const double term = scale * binom * std::pow(-fit.mu, static_cast<double>(k - j));
        if (j == 0) shift += term; else coef[r * q + j - 1] += term;
        binom *= static_cast<double>(k - j) / static_cast<double>(j + 1);
      }
    }
    for (std::size_t k = 0; k < N; ++k) base[r * N + k] = k < T ? fit.h[k] + (std::isfinite(fit.h[k]) ? shift : 0.0) : nan;
  }
  return 0;
} catch (...) { return -9; }

