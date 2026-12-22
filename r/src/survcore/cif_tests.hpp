// survcore: two-sample tests of cumulative incidence and conditional probability functions based on cumulative weighted
// differences (Pepe & Mori 1993), and the test of equality of K survival or cumulative incidence curves at a fixed time
// (Klein & Moeschberger 2003).
//
// Sources:
//   Pepe MS, Mori M (1993). Kaplan-Meier, marginal or conditional probability curves in summarizing competing risks failure
//     time data? Statistics in Medicine 12:737-751.
//     sec. 3, p. 742:  WP  = {n1 n2 / (n1 + n2)}^(1/2) int_0^tau W(t) {P1(t) - P2(t)} dt          (cumulative incidence)
//                      WCP = {n1 n2 / (n1 + n2)}^(1/2) int_0^tau W(t) {CP1(t) - CP2(t)} dt        (conditional probability)
//                      W(t) = C1(t-) C2(t-) / {n1/n C1(t-) + n2/n C2(t-)}, 1 - C_i the left-continuous Kaplan-Meier
//                      estimator of the censoring distribution of group i.
//     Appendix, Theorem 1 (i), (ii), p. 748: the variance estimators
//       s2_WP(i)  = n_i int_0^tau ( [int_t^tau W(u){1 - P_R(u) - P_D(t)} du]^2 dN_R(t) + [int_t^tau W(u) P_R(u) du]^2 dN_D(t) )
//                   / {Y(t)(Y(t) - 1)},
//       s2_WCP(i) = n_i int_0^tau [int_t^tau W(u) S(u) / {1 - P_D(u)}^2 du]^2 ({1 - P_D(t)}^2 dN_R(t) + P_R(t)^2 dN_D(t))
//                   / {Y(t)(Y(t) - 1)},
//     and var(WP) = n2/(n1 + n2) s2(1) + n1/(n1 + n2) s2(2) (the same for WCP). Here P_R, P_D are the cumulative incidences of
//     the cause and of the competing events (all other causes pooled), CP = P_R / (1 - P_D), S the event-free survival, N_R, N_D
//     the counting processes and Y the number at risk of the group; Aalen-Johansen and Kaplan-Meier estimates throughout.
//   Pintilie M (2006). Competing Risks: A Practical Perspective. Wiley. Sec. 5.2.2, eq. (5.6)-(5.7) and appendix B.3.2: the same
//     statistic and variance with C_i built from the censored observations and the competing events together. Offered as the
//     weight option 1; the integral is computed exactly here (on [t_j, t_(j+1)) the left-continuous C(u-) equals C(t_j)), where the
//     code of the book uses C(t_j-) on that interval.
//   Klein JP, Moeschberger ML (2003). Survival Analysis: Techniques for Censored and Truncated Data, 2nd ed. Springer.
//     sec. 7.8, eq. (7.8.2) and (7.8.5): X2 = (C theta)' (C V C')^(-1) (C theta), C the (K-1) x K contrast matrix with rows
//     e_k - e_K, V = diag of the variances of the K independent estimates at the fixed time t0; chi-square with K - 1 df.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "linalg.hpp"
#include "summaries.hpp"

namespace survcore {

struct PepeMoriResult {
  double stat = 0.0, var = 0.0, z = 0.0, p = 0.0, tau = 0.0, area = 0.0;
};

// One group on the common grid g[0] < ... < g[m-1] (all distinct observation times of both groups below tau, then tau).
struct PMGroup {
  std::vector<double> Y, dR, dD, dC;     // at risk, events of the cause, competing events, censored at g[j]
  std::vector<double> F, Fd, S, Cw;      // P_R(g_j), P_D(g_j), S(g_j) (right-continuous), weight factor C(g_j) (right-continuous)
  double n = 0.0;
};

namespace pm_detail {
inline void build(const std::vector<double>& t, const std::vector<int>& st, int cause, int weight, const std::vector<double>& g,
                  PMGroup& G) {
  const std::size_t m = g.size(), n = t.size();
  G.n = static_cast<double>(n);
  G.Y.assign(m, 0.0); G.dR.assign(m, 0.0); G.dD.assign(m, 0.0); G.dC.assign(m, 0.0);
  std::vector<std::size_t> ord(n);
  for (std::size_t i = 0; i < n; ++i) ord[i] = i;
  std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return t[a] < t[b]; });
  // counts at each grid time (times above the last grid point only enter the risk sets)
  std::size_t p = 0;
  for (std::size_t j = 0; j < m; ++j) {
    while (p < n && t[ord[p]] < g[j]) ++p;
    G.Y[j] = static_cast<double>(n - p);
    for (std::size_t q = p; q < n && t[ord[q]] == g[j]; ++q) {
      const int s = st[ord[q]];
      if (s == 0) G.dC[j] += 1.0; else if (s == cause) G.dR[j] += 1.0; else G.dD[j] += 1.0;
    }
  }
  G.F.assign(m, 0.0); G.Fd.assign(m, 0.0); G.S.assign(m, 0.0); G.Cw.assign(m, 0.0);
  double S = 1.0, F = 0.0, Fd = 0.0, C = 1.0;
  for (std::size_t j = 0; j < m; ++j) {
    const double y = G.Y[j];
    if (y > 0.0) {
      // Aalen-Johansen increments (Pepe & Mori 1993, sec. 2): P_R jumps by S(t-) dN_R / Y
      F += S * G.dR[j] / y; Fd += S * G.dD[j] / y;
      S *= 1.0 - (G.dR[j] + G.dD[j]) / y;
      // Kaplan-Meier of the censoring time (weight 0) or of censoring and competing events together (weight 1, Pintilie 2006)
      const double dc = weight == 1 ? G.dC[j] + G.dD[j] : G.dC[j];
      C *= 1.0 - dc / y;
    }
    G.F[j] = F; G.Fd[j] = Fd; G.S[j] = S; G.Cw[j] = C;
  }
}
}  // namespace pm_detail

// time, status (0 censored, cause = the event of interest, any other positive value = competing), group 0/1; tau > 0 finite.
// weight 0: Pepe & Mori (censoring distribution); 1: Pintilie (censoring and competing events); 2: W = 1.
// type 0: cumulative incidence (WP); 1: conditional probability (WCP). Returns false when a variance term needs Y(t) >= 2 and
// has Y(t) < 2, when 1 - P_D reaches 0 on [0, tau) for WCP, or when the variance is not positive.
inline bool pepe_mori(const std::vector<double> (&tm)[2], const std::vector<int> (&st)[2], int cause, double tau, int weight,
                      int type, PepeMoriResult& out) {
  // common grid: every distinct observation time below tau, then tau (the end of the last interval)
  std::vector<double> g;
  for (int k = 0; k < 2; ++k) for (double v : tm[k]) if (v < tau) g.push_back(v);
  std::sort(g.begin(), g.end());
  g.erase(std::unique(g.begin(), g.end()), g.end());
  g.push_back(tau);
  const std::size_t m = g.size();
  PMGroup G[2];
  for (int k = 0; k < 2; ++k) pm_detail::build(tm[k], st[k], cause, weight, g, G[k]);
  const double n1 = G[0].n, n2 = G[1].n, nn = n1 + n2;
  // interval j = [g_j, g_(j+1)), j = 0..m-2: on it the right-continuous functions equal their values at g_j, and the
  // left-continuous C(u-) equals C(g_j); before g_0 every curve is 0 (P) or 1 (S, C), so the integrand of WP and WCP is 0.
  std::vector<double> W(m, 1.0), dl(m, 0.0);
  for (std::size_t j = 0; j + 1 < m; ++j) {
    dl[j] = g[j + 1] - g[j];
    if (weight != 2) {
      const double c1 = G[0].Cw[j], c2 = G[1].Cw[j], den = (n1 / nn) * c1 + (n2 / nn) * c2;
      W[j] = den > 0.0 ? c1 * c2 / den : 0.0;   // Pepe & Mori (1993), p. 742
    }
  }
  auto cp = [&](const PMGroup& H, std::size_t j, double& v) {   // CP = P_R / (1 - P_D)
    const double den = 1.0 - H.Fd[j];
    if (!(den > 0.0)) return false;
    v = H.F[j] / den;
    return true;
  };
  double area = 0.0;
  for (std::size_t j = 0; j + 1 < m; ++j) {
    double a, b;
    if (type == 0) { a = G[0].F[j]; b = G[1].F[j]; }
    else if (!cp(G[0], j, a) || !cp(G[1], j, b)) return false;
    area += W[j] * (a - b) * dl[j];
  }
  // variance of each group: Theorem 1 (i) or (ii), integrals int_t^tau from the reverse cumulative sums over the intervals
  double s2[2] = {0.0, 0.0};
  for (int k = 0; k < 2; ++k) {
    const PMGroup& H = G[k];
    std::vector<double> rW(m + 1, 0.0), rWF(m + 1, 0.0), rWQ(m + 1, 0.0);   // sums over intervals l >= j
    for (std::size_t jj = m; jj-- > 0;) {
      const double wd = (jj + 1 < m) ? W[jj] * dl[jj] : 0.0;
      rW[jj] = rW[jj + 1] + wd;
      rWF[jj] = rWF[jj + 1] + wd * H.F[jj];
      double q = 0.0;
      if (type == 1 && wd != 0.0) {
        const double den = 1.0 - H.Fd[jj];
        if (!(den > 0.0)) return false;
        q = wd * H.S[jj] / (den * den);
      }
      rWQ[jj] = rWQ[jj + 1] + q;
    }
    double s = 0.0;
    for (std::size_t j = 0; j < m; ++j) {
      if (H.dR[j] == 0.0 && H.dD[j] == 0.0) continue;
      double termR, termD;
      if (type == 0) {
        const double A = rW[j] - rWF[j] - H.Fd[j] * rW[j];   // int_t^tau W(u){1 - P_R(u) - P_D(t)} du
        const double B = rWF[j];                             // int_t^tau W(u) P_R(u) du
        termR = A * A * H.dR[j]; termD = B * B * H.dD[j];
      } else {
        const double A = rWQ[j], od = 1.0 - H.Fd[j];
        termR = A * A * od * od * H.dR[j]; termD = A * A * H.F[j] * H.F[j] * H.dD[j];
      }
      const double num = termR + termD;
      if (num == 0.0) continue;
      const double y = H.Y[j];
      if (!(y >= 2.0)) return false;
      s += num / (y * (y - 1.0));
    }
    s2[k] = H.n * s;
  }
  out.area = area;
  out.stat = std::sqrt(n1 * n2 / nn) * area;
  out.var = (n2 / nn) * s2[0] + (n1 / nn) * s2[1];
  if (!(out.var > 0.0) || !std::isfinite(out.var)) return false;
  out.z = out.stat / std::sqrt(out.var);
  out.p = 2.0 * pnorm_std(-std::fabs(out.z));
  out.tau = tau;
  return true;
}

// Klein & Moeschberger (2003), eq. (7.8.5): K independent estimates theta_k with variances v_k at a fixed time.
// Returns false when K < 2 or a variance is not positive and finite.
inline bool fixed_time_chisq(int K, const double* theta, const double* v, double& chisq, double& p) {
  if (K < 2) return false;
  for (int k = 0; k < K; ++k) if (!std::isfinite(theta[k]) || !(v[k] > 0.0) || !std::isfinite(v[k])) return false;
  const std::size_t q = static_cast<std::size_t>(K - 1);
  Mat A(q);                                        // C V C' with rows of C = e_k - e_K
  std::vector<double> b(q);
  for (std::size_t i = 0; i < q; ++i) {
    for (std::size_t j = 0; j < q; ++j) A(i, j) = v[K - 1] + (i == j ? v[i] : 0.0);
    b[i] = theta[i] - theta[K - 1];                // C theta
  }
  std::vector<double> x = b;
  if (!cholesky(A)) return false;
  chol_solve(A, x);
  double s = 0.0;
  for (std::size_t i = 0; i < q; ++i) s += b[i] * x[i];
  chisq = s;
  p = pchisq_upper(s, static_cast<double>(q));
  return true;
}

}  // namespace survcore
