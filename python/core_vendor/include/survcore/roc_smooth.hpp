// SurvX core: smoothed ROC curves of a binary outcome (plan step R8c, ADR-018; design note section 13).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "survcore/summaries.hpp"

namespace survcore {

// A smoothed curve: points from the highest threshold down; the first is (sens 0, spec 1), the last (sens 1, spec 0).
struct SmoothRocCurve {
  std::vector<double> thr, fpr, tpr, tnr, fnr;   // tnr = 1 - fpr and fnr = 1 - tpr, given on their own where the subtraction would lose digits
  void add(double c, double f, double t, double nf, double nt) {
    thr.push_back(c); fpr.push_back(f); tpr.push_back(t); tnr.push_back(nf); fnr.push_back(nt);
  }
  void add(double c, double f, double t) { add(c, f, t, 1.0 - f, 1.0 - t); }
};

// area by the trapezoidal rule over the points of the curve (Zou, Hall & Shapiro 1997, sec. 4)
inline double smooth_roc_area(const SmoothRocCurve& c) {
  double a = 0.0;
  for (std::size_t k = 1; k < c.fpr.size(); ++k) a += (c.fpr[k] - c.fpr[k - 1]) * 0.5 * (c.tpr[k] + c.tpr[k - 1]);
  return a;
}

// ------------------------------------------------------------------------------------------------
// Binormal curve by maximum likelihood from continuously distributed data.
// Source: Metz, Herman & Shen (1998), Stat Med 17:1033-1053 (the true maximum likelihood algorithm, LABROC4). The values are
//   put in increasing order and the runs of one truth state are the categories of ordinal data (tied values with both states
//   form their own category). Model: eq. (6)-(7), TPF = Phi(a + b Phi^-1(FPF)); category i between the boundaries t_{i-1} < t_i
//   has probability Phi(t_i) - Phi(t_{i-1}) for controls and Phi(b t_i - a) - Phi(b t_{i-1} - a) for cases (eq. (1), (2), (12)).
//   The multinomial log likelihood, eq. (3)-(4), is maximised over a, b and the I - 1 boundaries by eq. (5) with the expected
//   information (method of scoring); its inverse gives the covariance of the estimates, and the area is Phi(a / sqrt(1 + b^2)),
//   eq. (13), with a delta-method standard error. The information is tridiagonal in the boundaries with a border for a and b, so
//   a step costs O(I) and all the categories are kept (the data reduction of the quasi-likelihood algorithm LABROC5 is not used).
// ------------------------------------------------------------------------------------------------
struct BinormalRocFit {
  double a = 0.0, b = 1.0, var_a = 0.0, var_b = 0.0, cov_ab = 0.0, loglik = 0.0;
  int categories = 0, iterations = 0;
};

namespace roc_smooth_detail {

inline double dnorm_std(double x) { return std::isfinite(x) ? 0.3989422804014327 * std::exp(-0.5 * x * x) : 0.0; }
// Phi(hi) - Phi(lo) without cancellation in the upper tail
inline double pnorm_between(double lo, double hi) {
  return lo > 0.0 ? pnorm_std(-lo) - pnorm_std(-hi) : pnorm_std(hi) - pnorm_std(lo);
}

struct Runs {
  std::vector<double> neg, pos;   // counts of controls and cases per category, from the lowest values
  double n0 = 0.0, n1 = 0.0;
};

inline Runs truth_state_runs(std::size_t n, const int* y, const double* x) {
  std::vector<std::size_t> ord(n);
  for (std::size_t i = 0; i < n; ++i) ord[i] = i;
  std::sort(ord.begin(), ord.end(), [&](std::size_t i, std::size_t j) { return x[i] < x[j]; });
  Runs r;
  int last = -1;   // state of the current run: 0 controls, 1 cases, 2 a tie of both
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    double c0 = 0.0, c1 = 0.0;
    for (; j < n && x[ord[j]] == x[ord[i]]; ++j) (y[ord[j]] == 1 ? c1 : c0) += 1.0;
    const int state = c0 > 0.0 && c1 > 0.0 ? 2 : c1 > 0.0 ? 1 : 0;
    if (state != 2 && state == last) { r.neg.back() += c0; r.pos.back() += c1; }
    else { r.neg.push_back(c0); r.pos.push_back(c1); }
    last = state; r.n0 += c0; r.n1 += c1;
    i = j;
  }
  return r;
}

// log likelihood of eq. (4) at (a, b, t)
inline double binormal_loglik(const Runs& r, double a, double b, const std::vector<double>& t) {
  const std::size_t I = r.neg.size();
  const double inf = std::numeric_limits<double>::infinity();
  double ll = 0.0;
  for (std::size_t i = 0; i < I; ++i) {
    const double lo = i == 0 ? -inf : t[i - 1], hi = i + 1 == I ? inf : t[i];
    if (r.neg[i] > 0.0) ll += r.neg[i] * std::log(pnorm_between(lo, hi));
    if (r.pos[i] > 0.0) ll += r.pos[i] * std::log(pnorm_between(b * lo - a, b * hi - a));
  }
  return ll;
}

}  // namespace roc_smooth_detail

// returns false when the estimate does not exist (fewer than three categories, complete separation) or is not reached
inline bool binormal_roc_fit(std::size_t n, const int* y, const double* x, double empirical_auc, BinormalRocFit& fit) {
  using namespace roc_smooth_detail;
  const Runs r = truth_state_runs(n, y, x);
  const std::size_t I = r.neg.size();
  if (I < 3 || !(r.n0 > 0.0) || !(r.n1 > 0.0) || !(empirical_auc > 0.0 && empirical_auc < 1.0)) return false;
  const std::size_t J = I - 1;   // boundaries
  const double inf = std::numeric_limits<double>::infinity();
  // start: b = 1, a from the empirical area (eq. (13)), boundaries from the cumulative proportions under that model
  double a = std::sqrt(2.0) * qnorm_p(std::min(std::max(empirical_auc, 0.01), 0.99)), b = 1.0;
  std::vector<double> t(J);
  double cum = 0.0, lower = -40.0;
  for (std::size_t j = 0; j < J; ++j) {
    cum += r.neg[j] + r.pos[j];
    double lo = lower, hi = 40.0;
    for (int it = 0; it < 60; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (r.n0 * pnorm_std(mid) + r.n1 * pnorm_std(b * mid - a) < cum) lo = mid; else hi = mid;
    }
    t[j] = 0.5 * (lo + hi); lower = t[j];
  }
  double ll = binormal_loglik(r, a, b, t);
  if (!std::isfinite(ll)) return false;
  std::vector<double> diag(J), off(J), g(J), B(2 * J), z(J), Z(2 * J), piv(J), na(J), nb(J);
  for (int iter = 1; iter <= 500; ++iter) {
    std::fill(diag.begin(), diag.end(), 0.0); std::fill(off.begin(), off.end(), 0.0);
    std::fill(g.begin(), g.end(), 0.0); std::fill(B.begin(), B.end(), 0.0);
    double D[3] = {0.0, 0.0, 0.0}, gab[2] = {0.0, 0.0};   // D: aa, ab, bb
    for (std::size_t i = 0; i < I; ++i) {
      const bool left = i > 0, right = i + 1 < I;
      const double lo = left ? t[i - 1] : -inf, hi = right ? t[i] : inf;
      // controls: only the boundaries
      const double p0 = pnorm_between(lo, hi);
      if (p0 > 1e-290) {
        const double dl = -dnorm_std(lo), dr = dnorm_std(hi), s = r.neg[i] / p0, w = r.n0 / p0;
        if (left) { g[i - 1] += s * dl; diag[i - 1] += w * dl * dl; }
        if (right) { g[i] += s * dr; diag[i] += w * dr * dr; }
        if (left && right) off[i - 1] += w * dl * dr;
      }
      const double ul = left ? b * lo - a : -inf, ur = right ? b * hi - a : inf;
      const double p1 = pnorm_between(ul, ur);
      if (p1 > 1e-290) {
        const double fl = dnorm_std(ul), fr = dnorm_std(ur), s = r.pos[i] / p1, w = r.n1 / p1;
        const double dl = -b * fl, dr = b * fr, da = fl - fr, db = (right ? hi * fr : 0.0) - (left ? lo * fl : 0.0);
        if (left) { g[i - 1] += s * dl; diag[i - 1] += w * dl * dl; B[2 * (i - 1)] += w * dl * da; B[2 * (i - 1) + 1] += w * dl * db; }
        if (right) { g[i] += s * dr; diag[i] += w * dr * dr; B[2 * i] += w * dr * da; B[2 * i + 1] += w * dr * db; }
        if (left && right) off[i - 1] += w * dl * dr;
        gab[0] += s * da; gab[1] += s * db;
        D[0] += w * da * da; D[1] += w * da * db; D[2] += w * db * db;
      }
    }
    // tridiagonal elimination of the boundaries: z = T^-1 g, Z = T^-1 B
    for (std::size_t j = 0; j < J; ++j) {
      double d = diag[j], v = g[j], va = B[2 * j], vb = B[2 * j + 1];
      if (j > 0) {
        const double m = off[j - 1] / piv[j - 1];
        d -= m * off[j - 1]; v -= m * z[j - 1]; va -= m * Z[2 * (j - 1)]; vb -= m * Z[2 * (j - 1) + 1];
      }
      if (!(d > 0.0)) return false;
      piv[j] = d; z[j] = v; Z[2 * j] = va; Z[2 * j + 1] = vb;
    }
    for (std::size_t j = J; j-- > 0;) {
      if (j + 1 < J) { z[j] -= off[j] * z[j + 1]; Z[2 * j] -= off[j] * Z[2 * (j + 1)]; Z[2 * j + 1] -= off[j] * Z[2 * (j + 1) + 1]; }
      z[j] /= piv[j]; Z[2 * j] /= piv[j]; Z[2 * j + 1] /= piv[j];
    }
    double S[3] = {D[0], D[1], D[2]}, rhs[2] = {gab[0], gab[1]};
    for (std::size_t j = 0; j < J; ++j) {
      S[0] -= B[2 * j] * Z[2 * j]; S[1] -= B[2 * j] * Z[2 * j + 1]; S[2] -= B[2 * j + 1] * Z[2 * j + 1];
      rhs[0] -= B[2 * j] * z[j]; rhs[1] -= B[2 * j + 1] * z[j];
    }
    const double det = S[0] * S[2] - S[1] * S[1];
    if (!(det > 0.0) || !(S[0] > 0.0)) return false;
    const double step_a = (S[2] * rhs[0] - S[1] * rhs[1]) / det, step_b = (S[0] * rhs[1] - S[1] * rhs[0]) / det;
    double decrement = step_a * gab[0] + step_b * gab[1];
    for (std::size_t j = 0; j < J; ++j) { z[j] -= Z[2 * j] * step_a + Z[2 * j + 1] * step_b; decrement += z[j] * g[j]; }
    fit.var_a = S[2] / det; fit.var_b = S[0] / det; fit.cov_ab = -S[1] / det;
    if (decrement < 1e-10) {
      fit.a = a; fit.b = b; fit.loglik = ll; fit.categories = static_cast<int>(I); fit.iterations = iter;
      return true;
    }
    // step halving: ordered boundaries, positive b, no decrease of the likelihood
    bool moved = false;
    for (double h = 1.0; h > 1e-10; h *= 0.5) {
      const double an = a + h * step_a, bn = b + h * step_b;
      if (!(bn > 0.0)) continue;
      bool ordered = true;
      for (std::size_t j = 0; j < J && ordered; ++j) { na[j] = t[j] + h * z[j]; if (j > 0 && !(na[j] > na[j - 1])) ordered = false; }
      if (!ordered) continue;
      const double l = binormal_loglik(r, an, bn, na);
      if (std::isfinite(l) && l >= ll - 1e-12 * (1.0 + std::fabs(ll))) { a = an; b = bn; t = na; ll = l; moved = true; break; }
    }
    if (!moved) {
      if (decrement > 1e-6) return false;
      fit.a = a; fit.b = b; fit.loglik = ll; fit.categories = static_cast<int>(I); fit.iterations = iter;
      return true;
    }
    if (std::fabs(a) > 30.0 || b < 1e-3 || b > 1e3) return false;   // the estimate runs to the boundary: it does not exist
  }
  return false;
}

// points of TPF = Phi(a - b t), FPF = Phi(-t) (eq. (6)-(7)): evenly spaced in t and in a - b t
inline SmoothRocCurve binormal_roc_curve(double a, double b) {
  const double inf = std::numeric_limits<double>::infinity(), L = 8.5, nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> t;
  for (int k = 0; k <= 1000; ++k) {
    const double u = -L + 2.0 * L * k / 1000.0;
    t.push_back(u);
    const double s = (a - u) / b;
    if (s > -L && s < L) t.push_back(s);
  }
  std::sort(t.begin(), t.end(), [](double p, double q) { return p > q; });
  SmoothRocCurve c;
  c.add(inf, 0.0, 0.0);
  for (std::size_t k = 0; k < t.size(); ++k) c.add(t[k], pnorm_std(-t[k]), pnorm_std(a - b * t[k]), pnorm_std(t[k]), pnorm_std(b * t[k] - a));
  c.add(-inf, 1.0, 1.0);
  for (std::size_t k = 0; k < c.thr.size(); ++k) c.thr[k] = nan;   // boundaries of the latent scale, not values of the marker
  return c;
}

// ------------------------------------------------------------------------------------------------
// Kernel-smoothed curve. Source: Zou, Hall & Shapiro (1997), Stat Med 16:2143-2156, sec. 2: a kernel estimate of each of the
//   two densities, eq. (1), with the biweight kernel k(u) = (15/16)(1 - u^2)^2 on (-1, 1), eq. (3), and the bandwidth
//   h = 0.9 min(SD, IQR / 1.34) m^(-1/5) of each group, eq. (2); FPR(c) and TPR(c) are the integrals of the densities above c,
//   here in closed form. adjust multiplies the bandwidths (the choice of sec. 2, "increase or decrease the bandwidths").
//   IQR: the quantiles of linear interpolation; when it is 0 the standard deviation alone is used.
// ------------------------------------------------------------------------------------------------
inline double kernel_roc_bandwidth(const std::vector<double>& s) {   // s sorted
  const std::size_t m = s.size();
  if (m < 2) return 0.0;
  double mean = 0.0;
  for (double v : s) mean += v;
  mean /= static_cast<double>(m);
  double ss = 0.0;
  for (double v : s) ss += (v - mean) * (v - mean);
  const double sd = std::sqrt(ss / static_cast<double>(m - 1));
  auto quant = [&](double p) {
    const double at = p * static_cast<double>(m - 1);
    const std::size_t k = static_cast<std::size_t>(at);
    return k + 1 < m ? s[k] + (at - static_cast<double>(k)) * (s[k + 1] - s[k]) : s[m - 1];
  };
  double spread = (quant(0.75) - quant(0.25)) / 1.34;
  if (!(spread > 0.0) || sd < spread) spread = sd;
  return 0.9 * spread * std::pow(static_cast<double>(m), -0.2);
}

// proportion above c of the kernel estimate of a sorted sample
inline double kernel_roc_above(const std::vector<double>& s, double h, double c) {
  const std::size_t lo = static_cast<std::size_t>(std::upper_bound(s.begin(), s.end(), c - h) - s.begin());
  const std::size_t hi = static_cast<std::size_t>(std::lower_bound(s.begin() + lo, s.end(), c + h) - s.begin());
  double sum = static_cast<double>(s.size() - hi);
  for (std::size_t i = lo; i < hi; ++i) {
    const double u = (c - s[i]) / h, u2 = u * u;
    sum += 0.5 - 0.9375 * u * (1.0 - u2 * (2.0 / 3.0 - 0.2 * u2));
  }
  return sum / static_cast<double>(s.size());
}

// h0, h1: bandwidths of controls and cases (output). false: a group with fewer than two values or without spread
inline bool kernel_roc_curve(std::size_t n, const int* y, const double* x, double adjust, double& h0, double& h1, SmoothRocCurve& c) {
  std::vector<double> x0, x1;
  for (std::size_t i = 0; i < n; ++i) (y[i] == 1 ? x1 : x0).push_back(x[i]);
  std::sort(x0.begin(), x0.end()); std::sort(x1.begin(), x1.end());
  h0 = adjust * kernel_roc_bandwidth(x0); h1 = adjust * kernel_roc_bandwidth(x1);
  if (!(h0 > 0.0) || !(h1 > 0.0) || !std::isfinite(h0) || !std::isfinite(h1)) return false;
  const double from = std::min(x0.front() - h0, x1.front() - h1), to = std::max(x0.back() + h0, x1.back() + h1);
  // thresholds: evenly spaced over the support and at the quantiles of the pooled values
  std::vector<double> all(x0);
  all.insert(all.end(), x1.begin(), x1.end());
  std::sort(all.begin(), all.end());
  std::vector<double> t;
  for (int k = 0; k <= 4096; ++k) t.push_back(from + (to - from) * k / 4096.0);
  for (int k = 0; k <= 1024; ++k) t.push_back(all[static_cast<std::size_t>(static_cast<double>(k) / 1024.0 * static_cast<double>(n - 1))]);
  std::sort(t.begin(), t.end(), [](double p, double q) { return p > q; });
  t.erase(std::unique(t.begin(), t.end()), t.end());
  const double inf = std::numeric_limits<double>::infinity();
  c = SmoothRocCurve();
  c.add(inf, 0.0, 0.0);
  for (double v : t) c.add(v, kernel_roc_above(x0, h0, v), kernel_roc_above(x1, h1, v));
  c.add(-inf, 1.0, 1.0);
  return true;
}

// ------------------------------------------------------------------------------------------------
// Analytic intervals of the kernel curve. Source: Zou, Hall & Shapiro (1997), Stat Med 16:2143-2156, sec. 3 and 4. Controls
// (m of them) with smoothed FPR F(t) and density f, cases (n) with TPR G(t) and density g.
// ------------------------------------------------------------------------------------------------
struct KernelRocGroups {
  std::vector<double> x0, x1;   // sorted controls and cases
  double h0 = 0.0, h1 = 0.0;
};

inline bool kernel_roc_groups(std::size_t n, const int* y, const double* x, double adjust, KernelRocGroups& g) {
  g = KernelRocGroups();
  for (std::size_t i = 0; i < n; ++i) (y[i] == 1 ? g.x1 : g.x0).push_back(x[i]);
  std::sort(g.x0.begin(), g.x0.end()); std::sort(g.x1.begin(), g.x1.end());
  g.h0 = adjust * kernel_roc_bandwidth(g.x0); g.h1 = adjust * kernel_roc_bandwidth(g.x1);
  return g.h0 > 0.0 && g.h1 > 0.0 && std::isfinite(g.h0) && std::isfinite(g.h1);
}

// the kernel density estimate, eq. (1) with the biweight kernel, eq. (3)
inline double kernel_roc_density(const std::vector<double>& s, double h, double c) {
  const std::size_t lo = static_cast<std::size_t>(std::upper_bound(s.begin(), s.end(), c - h) - s.begin());
  double sum = 0.0;
  for (std::size_t i = lo; i < s.size() && s[i] < c + h; ++i) {
    const double u = (c - s[i]) / h, v = 1.0 - u * u;
    sum += 0.9375 * v * v;
  }
  return sum / (static_cast<double>(s.size()) * h);
}

// t = F^-1(p), 0 < p < 1: Newton steps kept inside a bracket that shrinks (F decreases in t)
inline double kernel_roc_quantile(const std::vector<double>& s, double h, double p) {
  double lo = s.front() - h, hi = s.back() + h, t = 0.5 * (lo + hi);
  for (int it = 0; it < 200; ++it) {
    const double d = kernel_roc_above(s, h, t) - p;
    if (std::fabs(d) < 1e-13) break;
    if (d > 0.0) lo = t; else hi = t;
    const double f = kernel_roc_density(s, h, t);
    double next = f > 0.0 ? t + d / f : lo;
    if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
    if (next == t) break;
    t = next;
  }
  return t;
}

inline double roc_logit(double p) { return std::log(p / (1.0 - p)); }
inline double roc_expit(double u) { return 1.0 / (1.0 + std::exp(-u)); }

// vertical interval of the TPR at the false positive rate p, eq. (4)-(6):
//   s^2(v) = {beta(t)^2 p (1 - p) / m + q (1 - q) / n} / {q (1 - q)}^2, v = logit q, beta = g / f, t = F^-1(p), q = G(t).
// NaN at p = 0 or 1 and where q is 0 or 1 or f(t) is 0.
inline void kernel_roc_vertical(const KernelRocGroups& k, double p, double z, double& sens, double& lower, double& upper) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  sens = lower = upper = nan;
  if (!(p > 0.0 && p < 1.0)) return;
  const double t = kernel_roc_quantile(k.x0, k.h0, p), q = kernel_roc_above(k.x1, k.h1, t);
  sens = q;
  const double f = kernel_roc_density(k.x0, k.h0, t);
  if (!(q > 1e-12 && q < 1.0 - 1e-12) || !(f > 0.0)) return;
  const double beta = kernel_roc_density(k.x1, k.h1, t) / f, w = q * (1.0 - q);
  const double se = std::sqrt(beta * beta * p * (1.0 - p) / static_cast<double>(k.x0.size()) + w / static_cast<double>(k.x1.size())) / w;
  lower = roc_expit(roc_logit(q) - z * se); upper = roc_expit(roc_logit(q) + z * se);
}

// confidence rectangle of (FPR, TPR) at the threshold t (sec. 3): the two sides are independent intervals on the logit scale,
// s^2(u) = 1 / {m p (1 - p)}, s^2(v) = 1 / {n q (1 - q)}; each at the level asked, the rectangle at its square.
// out: sens, spec, sens lower, sens upper, spec lower, spec upper.
inline void kernel_roc_rectangle(const KernelRocGroups& k, double t, double z, double* out) {
  const double p = kernel_roc_above(k.x0, k.h0, t), q = kernel_roc_above(k.x1, k.h1, t), nan = std::numeric_limits<double>::quiet_NaN();
  out[0] = q; out[1] = 1.0 - p; out[2] = out[3] = out[4] = out[5] = nan;
  if (q > 1e-12 && q < 1.0 - 1e-12) {
    const double se = 1.0 / std::sqrt(static_cast<double>(k.x1.size()) * q * (1.0 - q));
    out[2] = roc_expit(roc_logit(q) - z * se); out[3] = roc_expit(roc_logit(q) + z * se);
  }
  if (p > 1e-12 && p < 1.0 - 1e-12) {
    const double se = 1.0 / std::sqrt(static_cast<double>(k.x0.size()) * p * (1.0 - p));
    out[4] = 1.0 - roc_expit(roc_logit(p) + z * se); out[5] = 1.0 - roc_expit(roc_logit(p) - z * se);
  }
}

// variance of the partial area between the false positive rates a < b, eq. (8), over N subintervals of width (b - a) / N with
// centres p_w. The paper writes the factor 1 / N^2, which is the square of the width for b - a = 1; here the width itself is
// used. The double sum is accumulated in one pass. NaN where the density of the controls vanishes at a quantile.
inline double kernel_roc_partial_var(const KernelRocGroups& k, double a, double b, int N) {
  const double m = static_cast<double>(k.x0.size()), n = static_cast<double>(k.x1.size()), d = (b - a) / N;
  double var = 0.0, before_beta = 0.0, before_g = 0.0;   // sums over w < w' of beta_w p_w and of G(t_w)
  for (int w = 0; w < N; ++w) {
    const double p = a + d * (w + 0.5);
    const double t = kernel_roc_quantile(k.x0, k.h0, p), f = kernel_roc_density(k.x0, k.h0, t);
    if (!(f > 0.0)) return std::numeric_limits<double>::quiet_NaN();
    const double beta = kernel_roc_density(k.x1, k.h1, t) / f, G = kernel_roc_above(k.x1, k.h1, t);
    var += beta * beta * p * (1.0 - p) / m + G * (1.0 - G) / n;
    var += 2.0 * (beta * (1.0 - p) * before_beta / m + (1.0 - G) * before_g / n);
    before_beta += beta * p; before_g += G;
  }
  return var * d * d;
}

}  // namespace survcore
