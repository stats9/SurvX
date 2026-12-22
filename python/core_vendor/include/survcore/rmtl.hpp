// survcore: restricted mean time lost to a cause (RMTL) under competing risks, with its variance.
// RMTL_k(tau) = int_0^tau F_k(t) dt, F_k the Aalen-Johansen cumulative incidence of cause k (delayed entry allowed).
// Sources (project rule 10):
//   Andersen (2013), Stat Med 32:5278-5285: the restricted mean time lost to cause k as the area under its cumulative incidence.
//   Aalen & Johansen (1978), Scand J Stat 5:141-150: the estimator F_k.
//   Andersen, Borgan, Gill & Keiding (1993), sec. IV.4: the delta-method variance of F_k through the derivative of F_k(t) with
//     respect to the hazard increments, dF_k(t) / d(dLambda_l(t_j)) = delta_kl S(t_j-) - (F_k(t) - F_k(t_j)) / (1 - dLambda(t_j))
//     (as nonparametric.hpp). Integrating this derivative over [t_j, tau] gives the weights D_l(j) used here,
//       D_l(j) = delta_kl S(t_j-) (tau - t_j) - {int_{t_j}^tau F_k(t) dt - F_k(t_j) (tau - t_j)} / (1 - dLambda(t_j)).
//   Variance forms (as aalen_johansen): 0 Greenwood (Kalbfleisch & Prentice 2002, sec. 8.2): Var dLambda_l = d_l (Y - d_l) / Y^3,
//     Cov = -d_l d_m / Y^3; 1 Aalen: Var dLambda_l = d_l / Y^2, Cov = 0 (Andersen et al. 1993, eq. IV.4.19); 2 infinitesimal
//     jackknife: Var = sum_i psi_i^2, psi_i = sum_j sum_l D_l(j) dM_il(t_j) / Y(t_j), the martingale increments of subject i (as
//     survfit with delayed entry); without entry it equals the Greenwood form identically, which is then used (O(m)).
// The area is an extension of the point-wise variance of F_k to the integral (project rule 10(c)); it is the delta method applied
// to a linear functional of F_k, validated against a numerical derivative and a Monte Carlo study.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>
#include "area_test.hpp"
#include "linalg.hpp"

namespace survcore {

struct RmtlTable {
  std::vector<double> t, Y, dall, S;   // event times (some event, someone at risk), risk set, number of events, S(t-)
  std::vector<double> d, F;            // m x K row-major: events of each cause; F_k(t) after the jump
};

inline RmtlTable rmtl_table(const std::vector<double>& time, const std::vector<int>& cause, int K, const std::vector<double>* entry) {
  const std::size_t n = time.size();
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
  std::vector<double> ent;
  if (entry) { ent = *entry; std::sort(ent.begin(), ent.end()); }
  std::size_t ne = 0;
  double left = 0.0, s = 1.0;
  std::vector<double> F(K, 0.0), d(K);
  RmtlTable r;
  for (std::size_t i = 0; i < n;) {
    const double t = time[ord[i]];
    std::fill(d.begin(), d.end(), 0.0);
    double dall = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == t; ++j) {
      const int c = cause[ord[j]];
      if (c >= 1 && c <= K) { d[c - 1] += 1.0; dall += 1.0; }
    }
    double at_risk;
    if (entry) { while (ne < n && ent[ne] < t) ++ne; at_risk = static_cast<double>(ne) - left; }
    else at_risk = static_cast<double>(n) - left;
    if (dall > 0.0 && at_risk > 0.0) {
      for (int k = 0; k < K; ++k) F[k] += s * d[k] / at_risk;
      r.t.push_back(t); r.Y.push_back(at_risk); r.dall.push_back(dall); r.S.push_back(s);
      r.d.insert(r.d.end(), d.begin(), d.end());
      r.F.insert(r.F.end(), F.begin(), F.end());
      s *= 1.0 - dall / at_risk;
    }
    left += static_cast<double>(j - i);
    i = j;
  }
  return r;
}

// All horizons at once: tau[0..nt), k the 0-based cause, vt the variance form (0, 1, 2). mean: nt values; cov (null allowed): nt x nt
// row-major covariance of the areas at the horizons. Cov(RMTL(tau_a), RMTL(tau_b)) = sum_j sum_{l,m} D^a_l(j) C_lm(j) D^b_m(j) over the
// event times up to min(tau_a, tau_b), with the covariance C(j) of the hazard increments of the chosen form (Greenwood:
//   sum_l D^a_l D^b_l d_l / Y^2 - (sum_l D^a_l d_l)(sum_l D^b_l d_l) / Y^3; Aalen: the first term only); the jackknife form is
// sum_i psi^a_i psi^b_i. The areas at different horizons are correlated because they share the curve up to the smaller horizon
// (Andersen et al. 1993, sec. IV.4, the covariance of a martingale integral at two times); the diagonal is the variance above.
inline void rmtl_all(const RmtlTable& tb, const std::vector<double>& time, const std::vector<int>& cause,
                     const std::vector<double>* entry, int K, int k, const double* tau, std::size_t nt, int vt, double* mean, double* cov) {
  const std::size_t Ku = static_cast<std::size_t>(K), M = tb.t.size();
  std::vector<std::size_t> mt(nt, 0);
  std::vector<std::vector<double>> D(nt);          // D[a][j * K + l], j < mt[a]
  for (std::size_t a = 0; a < nt; ++a) {
    std::size_t m = 0;
    while (m < M && tb.t[m] <= tau[a]) ++m;
    mt[a] = m; mean[a] = 0.0;
    if (m == 0) continue;
    std::vector<double> G(m);                       // G[j] = int_{t_j}^tau F_k
    double acc = 0.0;
    for (std::size_t j = m; j-- > 0;) {
      const double next = (j + 1 < m) ? tb.t[j + 1] : tau[a];
      acc += tb.F[j * Ku + k] * (next - tb.t[j]);
      G[j] = acc;
    }
    mean[a] = acc;
    D[a].assign(m * Ku, 0.0);
    for (std::size_t j = 0; j < m; ++j) {
      const double Y = tb.Y[j], da = tb.dall[j];
      const double second = (Y > da) ? (G[j] - tb.F[j * Ku + k] * (tau[a] - tb.t[j])) / (1.0 - da / Y) : 0.0;
      for (std::size_t l = 0; l < Ku; ++l) D[a][j * Ku + l] = -second;
      D[a][j * Ku + k] += tb.S[j] * (tau[a] - tb.t[j]);
    }
  }
  if (!cov) return;
  for (std::size_t i = 0; i < nt * nt; ++i) cov[i] = 0.0;
  if (vt == 2 && entry) {
    const std::size_t n = time.size();
    std::vector<std::vector<double>> psi(nt, std::vector<double>(n, 0.0));
    for (std::size_t a = 0; a < nt; ++a) {
      for (std::size_t j = 0; j < mt[a]; ++j) {
        const double t = tb.t[j], Y = tb.Y[j];
        double sDd = 0.0;
        for (std::size_t l = 0; l < Ku; ++l) sDd += D[a][j * Ku + l] * tb.d[j * Ku + l];
        for (std::size_t q = 0; q < n; ++q) {
          if (!((*entry)[q] < t && t <= time[q])) continue;
          const bool ev = (time[q] == t) && cause[q] >= 1 && cause[q] <= K;
          psi[a][q] += ((ev ? D[a][j * Ku + static_cast<std::size_t>(cause[q] - 1)] : 0.0) - sDd / Y) / Y;
        }
      }
    }
    for (std::size_t a = 0; a < nt; ++a) for (std::size_t b = a; b < nt; ++b) {
      double v = 0.0;
      for (std::size_t q = 0; q < n; ++q) v += psi[a][q] * psi[b][q];
      cov[a * nt + b] = cov[b * nt + a] = v;
    }
  } else {
    for (std::size_t a = 0; a < nt; ++a) for (std::size_t b = a; b < nt; ++b) {
      const std::size_t m = std::min(mt[a], mt[b]);
      double v = 0.0;
      for (std::size_t j = 0; j < m; ++j) {
        const double Y = tb.Y[j];
        double sDD = 0.0, sA = 0.0, sB = 0.0;
        for (std::size_t l = 0; l < Ku; ++l) {
          const double dl = tb.d[j * Ku + l], Da = D[a][j * Ku + l], Db = D[b][j * Ku + l];
          sDD += Da * Db * dl; sA += Da * dl; sB += Db * dl;
        }
        v += sDD / (Y * Y);
        if (vt != 1) v -= sA * sB / (Y * Y * Y);
      }
      cov[a * nt + b] = cov[b * nt + a] = v;
    }
  }
}

// Distribution of max_i |Z_i| for Z ~ N(0, corr), by simulation: B draws Z = L u, corr = L L^T (Cholesky), u standard normal from the
// multiplier stream of the index source (area_test.hpp), so set.seed() governs them in R. crit: the order statistic ceil(level B) of the
// B maxima (the simultaneous critical value of the band est +- crit se); p_value: (1 + #{max >= observed}) / (B + 1)
// (Davison & Hinkley 1997, eq. 4.12; Davison 2006, course notes on that book, slide 61), NaN when observed is NaN. Source: the single-step max-t procedure for a vector of asymptotically jointly normal
// estimates (Hothorn, Bretz & Westfall 2008, Biometrical J 50:346-363): the global test on max |T_j| (sec. 3.1) and the simultaneous
// interval est +- q_alpha se with q_alpha the 1 - alpha quantile of max |T_j| (sec. 3.2); here the quantile and the p-value are taken
// from simulation instead of the numerical integration of their expression (5) (Genz & Bretz 2009, Computation of multivariate normal
// and t probabilities, Springer).
inline bool mvn_maxabs(const std::vector<double>& corr, std::size_t p, int B, std::uint64_t seed, double level, double observed,
                       double& crit, double& p_value) {
  // Pivoted Cholesky factor of a positive SEMI-definite matrix (Higham 2002, Accuracy and Stability of Numerical Algorithms, Algorithm
  // 10.9 and sec. 10.3): at each step the largest remaining diagonal element is the pivot, and the factorisation stops when it is zero to
  // rounding, so that the rank r <= p columns of L reproduce the matrix (the areas at close horizons are almost collinear and a fine grid
  // of horizons gives a numerically singular correlation matrix). A diagonal element that falls below -1e-6 means that the matrix is not
  // a correlation matrix: false.
  std::vector<double> L(p * p, 0.0), d(p);
  std::vector<char> done(p, 0);
  for (std::size_t i = 0; i < p; ++i) d[i] = corr[i * p + i];
  std::size_t rank = 0;
  const double tol = 1e-8;
  for (std::size_t k = 0; k < p; ++k) {
    std::size_t q = p; double best = tol;
    for (std::size_t i = 0; i < p; ++i) if (!done[i] && d[i] > best) { best = d[i]; q = i; }
    if (q == p) break;
    const double piv = std::sqrt(d[q]);
    L[q * p + k] = piv;
    for (std::size_t i = 0; i < p; ++i) {
      if (done[i] || i == q) continue;
      double sv = corr[i * p + q];
      for (std::size_t m = 0; m < k; ++m) sv -= L[i * p + m] * L[q * p + m];
      const double lik = sv / piv;
      L[i * p + k] = lik;
      d[i] -= lik * lik;
    }
    done[q] = 1; d[q] = 0.0; rank = k + 1;
  }
  for (std::size_t i = 0; i < p; ++i) if (!done[i] && d[i] < -1e-6) return false;
  std::vector<double> mx(static_cast<std::size_t>(B)), u(p);
  std::uint64_t s = seed;
  std::size_t above = 0;
  for (int b = 0; b < B; ++b) {
    for (std::size_t i = 0; i < rank; ++i) u[i] = area_detail::draw_multiplier(s, 0);
    double m = 0.0;
    for (std::size_t i = 0; i < p; ++i) {
      double z = 0.0;
      for (std::size_t j = 0; j < rank; ++j) z += L[i * p + j] * u[j];
      m = std::max(m, std::fabs(z));
    }
    mx[static_cast<std::size_t>(b)] = m;
    if (!std::isnan(observed) && m >= observed) ++above;
  }
  std::sort(mx.begin(), mx.end());
  std::size_t k = static_cast<std::size_t>(std::ceil(level * static_cast<double>(B)));
  if (k < 1) k = 1;
  if (k > static_cast<std::size_t>(B)) k = static_cast<std::size_t>(B);
  crit = mx[k - 1];
  p_value = std::isnan(observed) ? std::numeric_limits<double>::quiet_NaN() : (1.0 + static_cast<double>(above)) / (static_cast<double>(B) + 1.0);
  return true;
}

}  // namespace survcore
