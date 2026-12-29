// SurvX core: comparison of ROC curves by permutation, multiclass AUC, power of AUC tests and model-based cut-offs
// (plan step R8c, ADR-018; docs/R8C_ROC_DESIGN.md, section 14).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

#include "survcore/area_test.hpp"
#include "survcore/compare.hpp"
#include "survcore/roc.hpp"

namespace survcore {

// ------------------------------------------------------------------------------------------------
// Permutation tests of the equality of two ROC curves.
// Paired design, Venkatraman & Begg (1996), Biometrika 83:835-848, sec. 2: ranks R and S of the two markers; e_k = number of
//   errors of the second marker minus that of the first at the k-th classification point (errors: cases with rank <= k plus
//   controls with rank > k); E = sum_{k=1}^{n-1} |e_k|. Reference distribution: within each subject the two ranks (or, when the
//   markers are on one scale, the two values) are exchanged with probability 1/2 and both markers are ranked again. Ties are
//   broken at random (sec. 2), in the observed data as well.
// Unpaired design, Venkatraman (2000), Biometrics 56:1134-1138, sec. 2: with F and G the empirical distribution functions of a
//   marker in cases and controls and M = kappa F + (1 - kappa) G (kappa the pooled proportion of cases), the error rate at
//   p = M(c) is e(p) = kappa F(c) + (1 - kappa)(1 - G(c)), e(0) = 1 - kappa, joined linearly; the statistic is the integral of
//   |e_x(p) - e_y(p)| over (0, 1). Reference distribution: the values M(x) of the controls of both samples are pooled and
//   redistributed at random, likewise for the cases.
// P-value: proportion of permutations with a statistic at least as large as the observed one (sec. 2.2 of the 2000 paper).
// ------------------------------------------------------------------------------------------------
namespace roc_detail {

inline std::vector<std::size_t> random_ranks(std::uint64_t& s, const std::vector<double>& x) {   // 0-based, ties at random
  const std::size_t n = x.size();
  std::vector<std::size_t> ord = random_permutation(s, n), rank(n);
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  for (std::size_t k = 0; k < n; ++k) rank[ord[k]] = k;
  return rank;
}

inline double venk_paired_stat(const int* y, const std::vector<std::size_t>& r, const std::vector<std::size_t>& q) {
  const std::size_t n = r.size();
  std::vector<int> d(n, 0);
  for (std::size_t i = 0; i < n; ++i) { const int s = y[i] == 1 ? 1 : -1; d[q[i]] += s; d[r[i]] -= s; }
  long long e = 0, sum = 0;
  for (std::size_t k = 0; k + 1 < n; ++k) { e += d[k]; sum += e < 0 ? -e : e; }
  return static_cast<double>(sum);
}

// knots (p, e) of the error-rate curve of one marker; u (may be null) receives M(x_i)
inline void error_curve(std::size_t n, const int* y, const double* x, double kappa, std::vector<double>& p,
                        std::vector<double>& e, double* u) {
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), std::size_t(0));
  std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  std::size_t n1 = 0;
  for (std::size_t i = 0; i < n; ++i) n1 += y[i] == 1;
  const std::size_t n0 = n - n1;
  p.assign(1, 0.0); e.assign(1, 1.0 - kappa);
  std::size_t c1 = 0, c0 = 0;
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    for (; j < n && x[ord[j]] == x[ord[i]]; ++j) { if (y[ord[j]] == 1) ++c1; else ++c0; }
    const double f = static_cast<double>(c1) / static_cast<double>(n1), g = static_cast<double>(c0) / static_cast<double>(n0);
    const double m = kappa * f + (1.0 - kappa) * g;
    p.push_back(m); e.push_back(kappa * f + (1.0 - kappa) * (1.0 - g));
    if (u) for (std::size_t k = i; k < j; ++k) u[ord[k]] = m;
    i = j;
  }
}

// exact integral of |e1 - e2| of two piecewise linear curves on (0, 1)
inline double abs_area_between(const std::vector<double>& p1, const std::vector<double>& e1, const std::vector<double>& p2,
                               const std::vector<double>& e2) {
  std::size_t i = 1, j = 1;
  double at = 0.0, diff = e1[0] - e2[0], area = 0.0;
  auto value = [](const std::vector<double>& p, const std::vector<double>& e, std::size_t k, double t) {
    const double w = p[k] - p[k - 1];
    return w > 0.0 ? e[k - 1] + (e[k] - e[k - 1]) * (t - p[k - 1]) / w : e[k];
  };
  while (i < p1.size() && j < p2.size()) {
    const double t = std::min(p1[i], p2[j]), d = value(p1, e1, i, t) - value(p2, e2, j, t), w = t - at;
    if (w > 0.0) {
      if (diff * d >= 0.0) area += 0.5 * w * (std::fabs(diff) + std::fabs(d));
      else area += 0.5 * w * (diff * diff + d * d) / (std::fabs(diff) + std::fabs(d));   // the two triangles at a crossing
    }
    at = t; diff = d;
    if (p1[i] <= t) ++i;
    if (p2[j] <= t) ++j;
  }
  return area;
}

}  // namespace roc_detail

inline void venkatraman_paired(std::size_t n, const int* y, const double* x1, const double* x2, bool values, std::size_t B,
                               std::uint64_t seed, double& stat, double& p, double* perm) {
  std::uint64_t s = seed;
  const std::vector<double> a(x1, x1 + n), b(x2, x2 + n);
  const std::vector<std::size_t> r = roc_detail::random_ranks(s, a), q = roc_detail::random_ranks(s, b);
  stat = roc_detail::venk_paired_stat(y, r, q);
  std::vector<double> u(n), v(n);
  std::size_t above = 0;
  for (std::size_t it = 0; it < B; ++it) {
    for (std::size_t i = 0; i < n; ++i) {
      const bool swap = draw_index(s, 2) == 1;
      const double first = values ? a[i] : static_cast<double>(r[i]), second = values ? b[i] : static_cast<double>(q[i]);
      u[i] = swap ? second : first;
      v[i] = swap ? first : second;
    }
    const std::vector<std::size_t> ru = roc_detail::random_ranks(s, u), rv = roc_detail::random_ranks(s, v);
    const double e = roc_detail::venk_paired_stat(y, ru, rv);
    if (perm) perm[it] = e;
    if (e >= stat) ++above;
  }
  p = static_cast<double>(above) / static_cast<double>(B);
}

inline void venkatraman_unpaired(std::size_t n, const int* y1, const double* x1, std::size_t m, const int* y2, const double* x2,
                                 std::size_t B, std::uint64_t seed, double& stat, double& p, double* perm) {
  std::size_t cases = 0;
  for (std::size_t i = 0; i < n; ++i) cases += y1[i] == 1;
  for (std::size_t i = 0; i < m; ++i) cases += y2[i] == 1;
  const double kappa = static_cast<double>(cases) / static_cast<double>(n + m);
  std::vector<double> p1, e1, p2, e2, u(n), v(m);
  roc_detail::error_curve(n, y1, x1, kappa, p1, e1, u.data());
  roc_detail::error_curve(m, y2, x2, kappa, p2, e2, v.data());
  stat = roc_detail::abs_area_between(p1, e1, p2, e2);
  std::vector<double> pool[2];                                   // controls, cases
  for (std::size_t i = 0; i < n; ++i) pool[y1[i]].push_back(u[i]);
  for (std::size_t i = 0; i < m; ++i) pool[y2[i]].push_back(v[i]);
  std::uint64_t s = seed;
  std::vector<double> a(n), b(m), shuffled[2];
  std::size_t above = 0;
  for (std::size_t it = 0; it < B; ++it) {
    for (int g = 0; g < 2; ++g) {
      const std::vector<std::size_t> perm_g = random_permutation(s, pool[g].size());
      shuffled[g].resize(pool[g].size());
      for (std::size_t k = 0; k < pool[g].size(); ++k) shuffled[g][k] = pool[g][perm_g[k]];
    }
    std::size_t at[2] = {0, 0};
    for (std::size_t i = 0; i < n; ++i) a[i] = shuffled[y1[i]][at[y1[i]]++];
    for (std::size_t i = 0; i < m; ++i) b[i] = shuffled[y2[i]][at[y2[i]]++];
    roc_detail::error_curve(n, y1, a.data(), kappa, p1, e1, nullptr);
    roc_detail::error_curve(m, y2, b.data(), kappa, p2, e2, nullptr);
    const double d = roc_detail::abs_area_between(p1, e1, p2, e2);
    if (perm) perm[it] = d;
    if (d >= stat - 1e-12) ++above;
  }
  p = static_cast<double>(above) / static_cast<double>(B);
}

// ------------------------------------------------------------------------------------------------
// Multiclass AUC, Hand & Till (2001), Machine Learning 45:171-186: A(i|j) is the probability that a randomly drawn member of
// class j has a lower estimated probability of belonging to class i than a randomly drawn member of class i (eq. 3, ties one
// half); A(i, j) = [A(i|j) + A(j|i)] / 2; M = 2 / (c (c - 1)) sum_{i<j} A(i, j) (eq. 7). P[i * ncol + k] with ncol = c.
// ncol = 1, one numeric marker for ordered classes: EXTENSION (project rule 10(c)): A(i, j), i < j, is the Mann-Whitney
// probability that a member of class j has a larger marker than a member of class i (values below 1/2 are kept).
// Case weights: EXTENSION: the weighted Mann-Whitney statistic. a[i * c + j] = A(i|j), diagonal NaN.
// ------------------------------------------------------------------------------------------------
inline bool multiclass_auc(std::size_t n, std::size_t c, const int* y, std::size_t ncol, const double* P, const double* cw,
                           double* a, double& M) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t k = 0; k < c * c; ++k) a[k] = nan;
  M = nan;
  // one pass over each ordered column serves all pairs: at a block of equal values every case of class i counts the controls of class j
  // below it and half of those in the block
  std::vector<double> total(c, 0.0), below(c), tie(c), u(c * c, 0.0);   // u[i * c + j]: the count with cases i and controls j
  std::vector<std::size_t> ord, at;
  ord.reserve(n);
  for (std::size_t s = 0; s < n; ++s) if (!cw || cw[s] > 0.0) { ord.push_back(s); total[static_cast<std::size_t>(y[s])] += cw ? cw[s] : 1.0; }
  for (std::size_t k = 0; k < c; ++k) if (!(total[k] > 0.0)) return false;
  std::vector<double> x(n);
  for (std::size_t col = 0; col < ncol; ++col) {
    for (std::size_t s = 0; s < n; ++s) x[s] = P[s * ncol + col];
    at = ord;
    stable_order(at, x);
    std::fill(below.begin(), below.end(), 0.0);
    for (std::size_t p = 0; p < at.size();) {
      std::size_t q = p;
      std::fill(tie.begin(), tie.end(), 0.0);
      for (; q < at.size() && x[at[q]] == x[at[p]]; ++q) tie[static_cast<std::size_t>(y[at[q]])] += cw ? cw[at[q]] : 1.0;
      for (std::size_t i = ncol == 1 ? 0 : col; i < (ncol == 1 ? c : col + 1); ++i)
        if (tie[i] > 0.0) for (std::size_t j = 0; j < c; ++j) u[i * c + j] += tie[i] * (below[j] + 0.5 * tie[j]);
      for (std::size_t k = 0; k < c; ++k) below[k] += tie[k];
      p = q;
    }
  }
  double sum = 0.0;
  for (std::size_t i = 0; i < c; ++i)
    for (std::size_t j = i + 1; j < c; ++j) {
      const double back = u[j * c + i] / (total[i] * total[j]);
      a[j * c + i] = back;                                           // one marker: the later class has the larger values
      a[i * c + j] = ncol == 1 ? back : u[i * c + j] / (total[i] * total[j]);
      sum += 0.5 * (a[i * c + j] + a[j * c + i]);
    }
  M = 2.0 * sum / (static_cast<double>(c) * static_cast<double>(c - 1));
  return true;
}

// The empirical curves of the ordered pairs of classes, each that of binary_roc_curve() for the cases of class i against the controls of class j by the
// probability of class i. ncol = c: the pairs (i, j), i < j, in lexicographic order, then the pairs (j, i); one marker: the pairs (j, i), i < j, by the marker.
// m[k]: the number of points of pair k; sens, spec: the points of all pairs one after the other, at most (c - 1) n + c (c - 1) / 2 values, twice as many with
// ncol = c. Every column is sorted once. Classes without a case of positive weight: false.
inline bool multiclass_curves(std::size_t n, std::size_t c, const int* y, std::size_t ncol, const double* P, const double* cw, int* m, double* sens, double* spec) {
  std::vector<double> total(c, 0.0);
  std::vector<std::size_t> ord;
  ord.reserve(n);
  for (std::size_t s = 0; s < n; ++s) if (!cw || cw[s] > 0.0) { ord.push_back(s); total[static_cast<std::size_t>(y[s])] += cw ? cw[s] : 1.0; }
  for (std::size_t k = 0; k < c; ++k) if (!(total[k] > 0.0)) return false;
  struct Column { std::vector<double> x, w; std::vector<int> y; };
  std::vector<Column> cols(ncol);
  std::vector<double> x(n);
  for (std::size_t col = 0; col < ncol; ++col) {
    for (std::size_t s = 0; s < n; ++s) x[s] = P[s * ncol + col];
    std::vector<std::size_t> at = ord;
    stable_order_down(at, x);
    Column& k = cols[col];
    k.x.resize(at.size()); k.y.resize(at.size());
    if (cw) k.w.resize(at.size());
    for (std::size_t q = 0; q < at.size(); ++q) { k.x[q] = x[at[q]]; k.y[q] = y[at[q]]; if (cw) k.w[q] = cw[at[q]]; }
  }
  std::size_t pair = 0, to = 0;
  auto curve = [&](std::size_t cases, std::size_t controls) {
    const Column& k = cols[ncol == 1 ? 0 : cases];
    const int one = static_cast<int>(cases), zero = static_cast<int>(controls);
    const std::size_t from = to, len = k.y.size();
    double c1 = 0.0, c0 = 0.0, last = 0.0;
    bool open = false;                                                   // subjects of the present value have been counted and not yet written
    sens[to] = 0.0; spec[to++] = 1.0;
    for (std::size_t q = 0; q < len; ++q) {
      const int g = k.y[q];
      if (g != one && g != zero) continue;
      if (open && k.x[q] != last) { sens[to] = c1 / total[cases]; spec[to++] = 1.0 - c0 / total[controls]; }
      last = k.x[q]; open = true;
      (g == one ? c1 : c0) += cw ? k.w[q] : 1.0;
    }
    if (open) { sens[to] = c1 / total[cases]; spec[to++] = 1.0 - c0 / total[controls]; }
    m[pair++] = static_cast<int>(to - from);
  };
  for (std::size_t i = 0; i < c; ++i) for (std::size_t j = i + 1; j < c; ++j) ncol == 1 ? curve(j, i) : curve(i, j);
  if (ncol > 1) for (std::size_t i = 0; i < c; ++i) for (std::size_t j = i + 1; j < c; ++j) curve(j, i);
  return true;
}

// ------------------------------------------------------------------------------------------------
// Power, sample size and detectable accuracy of tests of ROC indices. ref: the value under the null hypothesis (design 0, one
// curve) or the accuracy of the first test (designs 1 and 2, two curves); alt: the value under the alternative, or the accuracy
// of the second test. design 0 one curve, 1 two independent samples, 2 paired.
// method 0, Hanley & McNeil (1982), Radiology 143:29-36: SE^2 = [A(1-A) + (nA-1)(Q1-A^2) + (nN-1)(Q2-A^2)] / (nA nN) with
//   Q1 = A/(2-A), Q2 = 2A^2/(1+A) (eq. 1-2); AUC only, designs 0 and 1.
// method 1, Obuchowski & McClish (1997), Stat Med 16:1529-1542: binormal curve with A = (muA - muN)/sigA, B = sigN/sigA,
//   R = nN/nA; index 0 AUC, 1 partial area between the false positive rates c1 < c2 (eq. 1), 2 sensitivity at the false
//   positive rate c1, here theta = A + B qnorm(c1), its normal quantile; V = f^2 (1 + B^2/R + A^2/2) + g^2 B^2 (1+R)/(2R) (eq. 4, f and g of
//   Table I), covariance of paired tests eq. (5) with the correlations rN, rA; nA = [z_a sqrt(V0) + z_b sqrt(V1)]^2 / delta^2
//   (eq. 2). Eq. (4) leaves out the covariance of the estimates of A and B, 2 f g A B / 2 in eq. (6) and (9), on purpose (their
//   sec. 3.1 and 4): the sizes are on the safe side of those for estimates from normal data. The variance under the null hypothesis of two tests takes both indices equal to ref.
// ------------------------------------------------------------------------------------------------
struct RocPowerInput {
  int design = 0, method = 1, index = 0;
  double ref = 0.5, alt = 0.7, b_ref = 1.0, b_alt = 1.0, ratio = 1.0, alpha = 0.05, sides = 2.0, c1 = 0.0, c2 = 1.0,
         rn = 0.0, ra = 0.0;
};

namespace roc_detail {

inline double dnorm_(double x) { return std::exp(-0.5 * x * x) / std::sqrt(2.0 * 3.14159265358979323846); }

inline double binormal_partial(double A, double B, double c1, double c2) {   // eq. (1), composite Simpson
  const double lo = c1 > 0.0 ? qnorm_p(c1) : -9.0, hi = c2 < 1.0 ? qnorm_p(c2) : 9.0;
  const int m = 2000;
  const double h = (hi - lo) / m;
  double s = 0.0;
  for (int k = 0; k <= m; ++k) {
    const double v = lo + h * k, f = pnorm_std(A + B * v) * dnorm_(v);
    s += f * (k == 0 || k == m ? 1.0 : (k % 2 ? 4.0 : 2.0));
  }
  return s * h / 3.0;
}

inline double binormal_a(const RocPowerInput& in, double theta, double B) {
  if (in.index == 0) return qnorm_p(theta) * std::sqrt(1.0 + B * B);
  if (in.index == 2) return theta - B * qnorm_p(in.c1);                  // theta = A + B z on the normal quantile scale
  double lo = -20.0, hi = 20.0;
  for (int it = 0; it < 100; ++it) {
    const double mid = 0.5 * (lo + hi);
    if (binormal_partial(mid, B, in.c1, in.c2) < theta) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

inline void binormal_fg(const RocPowerInput& in, double A, double B, double& f, double& g) {   // Table I
  if (in.index == 2) { f = 1.0; g = qnorm_p(in.c1); return; }
  const double pi = 3.14159265358979323846, e2 = 1.0 + B * B, e1 = std::exp(-A * A / (2.0 * e2));
  if (in.index == 0) {
    f = e1 / std::sqrt(2.0 * pi * e2);
    g = -e1 * A * B / std::sqrt(2.0 * pi * e2 * e2 * e2);
    return;
  }
  const double inf = std::numeric_limits<double>::infinity(), shift = A * B / e2, root = std::sqrt(e2);
  const double d1 = in.c1 > 0.0 ? (qnorm_p(in.c1) + shift) * root : -inf;
  const double d2 = in.c2 < 1.0 ? (qnorm_p(in.c2) + shift) * root : inf;
  const double P1 = in.c1 > 0.0 ? pnorm_std(d1) : 0.0, P2 = in.c2 < 1.0 ? pnorm_std(d2) : 1.0;
  const double E1 = in.c1 > 0.0 ? std::exp(-0.5 * d1 * d1) : 0.0, E2 = in.c2 < 1.0 ? std::exp(-0.5 * d2 * d2) : 0.0;
  const double e3 = P2 - P1, e4 = E1 - E2;
  f = e1 / std::sqrt(2.0 * pi * e2) * e3;
  g = e1 / (2.0 * pi * e2) * e4 - A * B * e1 / std::sqrt(2.0 * pi * e2 * e2 * e2) * e3;
}

inline double obu_v(double f, double g, double A, double B, double R) {       // eq. (4)
  return f * f * (1.0 + B * B / R + A * A / 2.0) + g * g * (B * B * (1.0 + R) / (2.0 * R));
}

// V0 and V1 of Obuchowski & McClish: nA times the variance of the estimated difference under the two hypotheses
inline void obu_variances(const RocPowerInput& in, double alt, double& V0, double& V1) {
  const double R = in.ratio;
  auto one = [&](double theta, double B, double& A, double& f, double& g) {
    A = binormal_a(in, theta, B);
    binormal_fg(in, A, B, f, g);
    return obu_v(f, g, A, B, R);
  };
  double A, f, g;
  if (in.design == 0) { V0 = one(in.ref, in.b_ref, A, f, g); V1 = one(alt, in.b_alt, A, f, g); return; }
  auto pair = [&](double t2) {
    double A1, f1, g1, A2, f2, g2;
    double v = one(in.ref, in.b_ref, A1, f1, g1) + one(t2, in.b_alt, A2, f2, g2);
    if (in.design == 2) {                                                    // eq. (3) and (5)
      const double B1 = in.b_ref, B2 = in.b_alt, rn = in.rn, ra = in.ra;
      const double C = f1 * f2 * (ra + rn * B1 * B2 / R + ra * ra * A1 * A2 / 2.0) +
                       g1 * g2 * (B1 * B2 * (rn * rn + R * ra * ra) / (2.0 * R)) +
                       f1 * g2 * (ra * ra * A1 * B2 / 2.0) + f2 * g1 * (ra * ra * A2 * B1 / 2.0);
      v -= 2.0 * C;
    }
    return v;
  };
  V0 = pair(in.ref);
  V1 = pair(alt);
}

inline double hanley_var(double a, double na, double nn) {
  const double q1 = a / (2.0 - a), q2 = 2.0 * a * a / (1.0 + a);
  return (a * (1.0 - a) + (na - 1.0) * (q1 - a * a) + (nn - 1.0) * (q2 - a * a)) / (na * nn);
}

inline double roc_power_at(const RocPowerInput& in, double alt, double na) {
  const double z = qnorm_up(in.alpha / in.sides), delta = std::fabs(alt - in.ref);
  double se0, se1;
  if (in.method == 0) {
    const double nn = std::ceil(in.ratio * na - 1e-9);
    const double v0 = hanley_var(in.ref, na, nn), va = hanley_var(alt, na, nn);
    if (in.design == 0) { se0 = std::sqrt(v0); se1 = std::sqrt(va); }
    else { se0 = std::sqrt(2.0 * v0); se1 = std::sqrt(v0 + va); }
  } else {
    double V0, V1;
    obu_variances(in, alt, V0, V1);
    se0 = std::sqrt(V0 / na); se1 = std::sqrt(V1 / na);
  }
  return pnorm_std((delta - z * se0) / se1);
}

}  // namespace roc_detail

// solve 0: the number of cases for the power `power`; 1: the power with na cases; 2: the alternative (above ref) detected with
// na cases and power `power`. Returns false when there is no solution.
inline bool roc_power_solve(const RocPowerInput& in, int solve, double power, double na, double& n_exact, double& n_cases,
                            double& achieved, double& alt) {
  alt = in.alt;
  if (solve == 1) { n_exact = n_cases = na; achieved = roc_detail::roc_power_at(in, alt, na); return std::isfinite(achieved); }
  if (solve == 2) {
    double lo = in.ref;
    double hi = in.index == 2 ? in.ref + 10.0 : (in.index == 1 ? in.c2 - in.c1 : 1.0);
    hi = hi - 1e-9 * (hi - lo);
    if (!(roc_detail::roc_power_at(in, hi, na) >= power)) return false;
    for (int it = 0; it < 100; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (roc_detail::roc_power_at(in, mid, na) < power) lo = mid; else hi = mid;
    }
    alt = hi; n_exact = n_cases = na; achieved = roc_detail::roc_power_at(in, alt, na);
    return true;
  }
  if (in.method == 1) {
    double V0, V1;
    roc_detail::obu_variances(in, alt, V0, V1);
    const double za = qnorm_up(in.alpha / in.sides), zb = qnorm_p(power), d = std::fabs(alt - in.ref);
    const double s = za * std::sqrt(V0) + zb * std::sqrt(V1);
    n_exact = s > 0.0 ? s * s / (d * d) : 0.0;
    n_cases = std::max(2.0, std::ceil(n_exact - 1e-9));
  } else {
    double lo = 2.0, hi = 4.0;
    while (roc_detail::roc_power_at(in, alt, hi) < power) { lo = hi; hi *= 2.0; if (hi > 1e8) return false; }
    while (hi - lo > 1.0) {
      const double mid = std::floor(0.5 * (lo + hi));
      if (roc_detail::roc_power_at(in, alt, mid) < power) lo = mid; else hi = mid;
    }
    n_cases = roc_detail::roc_power_at(in, alt, lo) >= power ? lo : hi;
    n_exact = n_cases;
  }
  achieved = roc_detail::roc_power_at(in, alt, n_cases);
  return true;
}

// ------------------------------------------------------------------------------------------------
// Youden cut-off from a model of the marker in cases (y = 1, larger values) and controls. Fluss, Faraggi & Reiser (2005),
// Biometrical Journal 47:458-472, sec. 2:
//   method 0 normal: c* of eq. (3) with sample means and standard deviations, J of eq. (4);
//   method 1 transformed normal: Box-Cox power lambda by maximum likelihood of the two normal samples, then method 0;
//   method 2 kernel: Gaussian kernel distribution functions with h = 0.9 min(sd, iqr / 1.34) n^-0.2 per group, J = max (F_H - G_D).
// Returns 0, -4 when cases do not have the larger mean (methods 0, 1) and -5 when a bandwidth is zero.
// ------------------------------------------------------------------------------------------------
namespace roc_detail {

inline void mean_sd(const std::vector<double>& x, double& m, double& sd) {
  m = 0.0;
  for (double v : x) m += v;
  m /= static_cast<double>(x.size());
  double ss = 0.0;
  for (double v : x) ss += (v - m) * (v - m);
  sd = std::sqrt(ss / static_cast<double>(x.size() - 1));
}

inline double quantile7(const std::vector<double>& sorted, double p) {
  const double h = (static_cast<double>(sorted.size()) - 1.0) * p;
  const std::size_t lo = static_cast<std::size_t>(std::floor(h));
  const std::size_t up = std::min(lo + 1, sorted.size() - 1);
  return sorted[lo] + (h - static_cast<double>(lo)) * (sorted[up] - sorted[lo]);
}

template <class F>
inline double golden_max(F f, double a, double b) {
  const double r = 0.5 * (std::sqrt(5.0) - 1.0);
  double x1 = b - r * (b - a), x2 = a + r * (b - a), f1 = f(x1), f2 = f(x2);
  for (int it = 0; it < 100; ++it) {
    if (f1 < f2) { a = x1; x1 = x2; f1 = f2; x2 = a + r * (b - a); f2 = f(x2); }
    else { b = x2; x2 = x1; f2 = f1; x1 = b - r * (b - a); f1 = f(x1); }
  }
  return 0.5 * (a + b);
}

inline bool normal_youden(const std::vector<double>& d, const std::vector<double>& h, double& cut, double& sens, double& spec) {
  double md, sdd, mh, sdh;
  mean_sd(d, md, sdd);
  mean_sd(h, mh, sdh);
  if (!(md > mh) || !(sdd > 0.0) || !(sdh > 0.0)) return false;
  const double vd = sdd * sdd, vh = sdh * sdh;
  if (std::fabs(vh - vd) <= 1e-10 * (vh + vd)) cut = 0.5 * (md + mh);
  else cut = ((md * vh - mh * vd) - sdh * sdd * std::sqrt((mh - md) * (mh - md) + (vh - vd) * std::log(vh / vd))) / (vh - vd);
  sens = pnorm_up((cut - md) / sdd);
  spec = pnorm_std((cut - mh) / sdh);
  return true;
}

}  // namespace roc_detail

inline int roc_cutpoint_model(std::size_t n, const int* y, const double* x, int method, double& cut, double& sens, double& spec,
                              double& lambda) {
  std::vector<double> d, h;
  for (std::size_t i = 0; i < n; ++i) (y[i] == 1 ? d : h).push_back(x[i]);
  lambda = std::numeric_limits<double>::quiet_NaN();
  if (method == 0) return roc_detail::normal_youden(d, h, cut, sens, spec) ? 0 : -4;
  if (method == 1) {
    double sumlog = 0.0;
    for (std::size_t i = 0; i < n; ++i) sumlog += std::log(x[i]);
    auto trans = [](const std::vector<double>& v, double l) {
      std::vector<double> t(v.size());
      for (std::size_t i = 0; i < v.size(); ++i) t[i] = l == 0.0 ? std::log(v[i]) : std::expm1(l * std::log(v[i])) / l;
      return t;
    };
    auto loglik = [&](double l) {
      double ll = (l - 1.0) * sumlog;
      for (int g = 0; g < 2; ++g) {
        const std::vector<double> t = trans(g ? d : h, l);
        double m, sd;
        roc_detail::mean_sd(t, m, sd);
        const double nn = static_cast<double>(t.size()), v = sd * sd * (nn - 1.0) / nn;
        if (!(v > 0.0) || !std::isfinite(v)) return -std::numeric_limits<double>::infinity();
        ll -= 0.5 * nn * std::log(v);
      }
      return ll;
    };
    double best = -5.0, fbest = loglik(-5.0);
    for (int k = 1; k <= 200; ++k) {
      const double l = -5.0 + 0.05 * k, f = loglik(l);
      if (f > fbest) { fbest = f; best = l; }
    }
    lambda = roc_detail::golden_max(loglik, best - 0.05, best + 0.05);
    double c;
    if (!roc_detail::normal_youden(trans(d, lambda), trans(h, lambda), c, sens, spec)) return -4;
    if (lambda == 0.0) cut = std::exp(c);
    else cut = lambda * c + 1.0 > 0.0 ? std::pow(lambda * c + 1.0, 1.0 / lambda) : std::numeric_limits<double>::quiet_NaN();
    return 0;
  }
  double bw[2];
  double lo = std::numeric_limits<double>::infinity(), hi = -lo;
  for (int g = 0; g < 2; ++g) {
    std::vector<double> v = g ? d : h;
    std::sort(v.begin(), v.end());
    double m, sd;
    roc_detail::mean_sd(v, m, sd);
    const double iqr = roc_detail::quantile7(v, 0.75) - roc_detail::quantile7(v, 0.25);
    bw[g] = 0.9 * std::min(sd, iqr / 1.34) * std::pow(static_cast<double>(v.size()), -0.2);
    if (!(bw[g] > 0.0)) return -5;
    lo = std::min(lo, v.front() - 3.0 * bw[g]);
    hi = std::max(hi, v.back() + 3.0 * bw[g]);
  }
  auto cdf = [](const std::vector<double>& v, double b, double t) {
    double s = 0.0;
    for (double u : v) s += pnorm_std((t - u) / b);
    return s / static_cast<double>(v.size());
  };
  auto J = [&](double t) { return cdf(h, bw[0], t) - cdf(d, bw[1], t); };
  const int grid = 1000;
  const double step = (hi - lo) / grid;
  double best = lo, fbest = J(lo);
  for (int k = 1; k <= grid; ++k) {
    const double t = lo + step * k, f = J(t);
    if (f > fbest) { fbest = f; best = t; }
  }
  cut = roc_detail::golden_max(J, best - step, best + step);
  sens = 1.0 - cdf(d, bw[1], cut);
  spec = cdf(h, bw[0], cut);
  return 0;
}

// Corrected P value of the minimum P value (maximally selected chi-square) approach, z = sqrt(chi-square), eps the proportion of
// the smallest and of the largest values not considered as cut-offs: Altman et al. (1994), J Natl Cancer Inst 86:829-835,
// after Miller & Siegmund (1982), Biometrics 38:1011-1016: P = phi(z)(z - 1/z) log((1-eps)^2 / eps^2) + 4 phi(z) / z. The
// approximation is for large z; below z = 1 the value 1 is returned and larger values are truncated to 1.
inline double roc_pmin_adjust(double chi2, double eps) {
  const double z = std::sqrt(chi2);
  if (!(z >= 1.0)) return 1.0;
  const double f = roc_detail::dnorm_(z);
  return std::min(1.0, f * (z - 1.0 / z) * std::log((1.0 - eps) * (1.0 - eps) / (eps * eps)) + 4.0 * f / z);
}

}  // namespace survcore
