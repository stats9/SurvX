// survcore: cumulative sums of residuals over time for a fitted likelihood model (score process), with the null distribution
// simulated by zero-mean Gaussian multipliers.
// Sources: Li J, Scheike TH, Zhang MJ (2015), Lifetime Data Anal 21:197-218, sec. 2.1 (the score process U(beta, t) as the
//   cumulative sum of weighted counting-process residuals over time, standardised by {I_jj^-1}^(1/2), supremum statistic,
//   p-value from K realisations of the multiplier process) and the Appendix, eq. (7)-(17) (Taylor expansion at the true
//   value, independent and identically distributed terms W_i(t)); the multiplier device of Lin DY, Wei LJ, Ying Z (1993),
//   Biometrika 80:557-572, as stated in Li et al. (2015) sec. 2.1.
// Extension (project rule 10(c), ADR-030): the paper treats the semiparametric Fine-Gray model, whose baseline is a
//   separate Breslow-type estimator (term (9) of the Appendix). Here the whole model is parametric, the baseline is in theta,
//   and the expansion has two terms:
//     U(theta-hat, t) = sum_i a_i(t) - J(t) (theta-hat - theta_0) + o_p(n^1/2),   theta-hat - theta_0 = H^-1 sum_i a_i(inf),
//     W_i(t) = a_i(t) - J(t) H^-1 a_i(inf),
//   a_i(t) the score of subject i of the likelihood accumulated to time t, J(t) minus the derivative of the process (the
//   information of the likelihood accumulated to t), H the information of the fit. The process of a counting-process
//   likelihood accumulated to t is the likelihood of the data administratively censored at t (rows after t dropped), which is how
//   the callback `at` supplies a_i(t) and J(t).
// p-value of the supremum statistic: (1 + #{sup*_k >= sup_obs}) / (B + 1), as in area_test.hpp.
#ifndef SURVCORE_CUM_RESID_HPP
#define SURVCORE_CUM_RESID_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>
#include "survcore/area_test.hpp"
#include "survcore/linalg.hpp"

namespace survcore {

struct CumresTime {
  std::vector<double> obs;                // m x P: standardised observed process {I_jj^-1}^(1/2) U_j(t_g)
  std::vector<double> sd;                 // P: {I_jj^-1}^(1/2)
  std::vector<double> sup, pval;          // P
  std::vector<double> sup_group, pval_group;   // G: sup_t sum_{j in group} |standardised U_j(t)|
  std::vector<double> sims;               // nkeep x m x P: the first realisations of the limiting process
  std::vector<double> var;                // m x P: variance of the standardised process, sd^2 sum_c W_c(t)^2
};

// at(t, A, Aiid, J): scores a_i(t) of every subject (n x P) and the information J(t) (P x P) of the likelihood accumulated to t;
// Aiid: the terms of subject i for the null distribution when they differ from the scores (the scores plus the effect of the
// subject on the estimated weights, weighted estimator, ADR-030 stage 3); empty: the scores. false when the likelihood is not
// defined there. S: the scores a_i(inf) at theta-hat (n x P), Hfull: the information of the fit.
// cluster (n codes < C, or null: every subject its own cluster); group (P codes in -1..G-1, -1: in no group).
// Returns 0, -4 (H not positive definite), -5 (the callback failed), -2 (non-finite input).
inline int cumres_time(std::size_t n, std::size_t P, const std::vector<double>& grid,
                       const std::function<bool(double, std::vector<double>&, std::vector<double>&, Mat&)>& at, const std::vector<double>& S,
                       const Mat& Hfull, const int* cluster, int C, const int* group, int G, int B, int multiplier,
                       std::uint64_t seed, int nkeep, CumresTime& out) {
  const std::size_t m = grid.size();
  const std::size_t Cn = cluster ? static_cast<std::size_t>(C) : n;
  for (double v : S) if (!std::isfinite(v)) return -2;
  // H^-1 by Cholesky, column by column
  Mat L = Hfull;
  if (!cholesky(L)) return -4;
  std::vector<double> Hinv(P * P), col(P);
  for (std::size_t j = 0; j < P; ++j) {
    std::fill(col.begin(), col.end(), 0.0);
    col[j] = 1.0;
    chol_solve(L, col);
    for (std::size_t a = 0; a < P; ++a) Hinv[a * P + j] = col[a];
  }
  out.sd.assign(P, 0.0);
  for (std::size_t j = 0; j < P; ++j) {
    if (!(Hinv[j * P + j] > 0.0)) return -4;
    out.sd[j] = std::sqrt(Hinv[j * P + j]);
  }
  // Ba_i = H^-1 a_i(inf)
  std::vector<double> Ba(n * P, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t a = 0; a < P; ++a) {
      double s = 0.0;
      for (std::size_t b = 0; b < P; ++b) s += Hinv[a * P + b] * S[i * P + b];
      Ba[i * P + a] = s;
    }
  // W_i(t_g) summed within clusters: Wc[(g * Cn + c) * P + j]
  std::vector<double> Wc(m * Cn * P, 0.0), A(n * P), Aiid;
  out.obs.assign(m * P, 0.0);
  Mat J(P);
  for (std::size_t g = 0; g < m; ++g) {
    Aiid.clear();
    if (!at(grid[g], A, Aiid, J)) return -5;
    const std::vector<double>& Ai = Aiid.empty() ? A : Aiid;
    for (std::size_t j = 0; j < P * P; ++j) if (!std::isfinite(J.a[j])) return -5;
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t c = cluster ? static_cast<std::size_t>(cluster[i]) : i;
      double* w = &Wc[(g * Cn + c) * P];
      for (std::size_t a = 0; a < P; ++a) {
        const double x = A[i * P + a], xi = Ai[i * P + a];
        if (!std::isfinite(x) || !std::isfinite(xi)) return -5;
        double s = 0.0;
        for (std::size_t b = 0; b < P; ++b) s += J(a, b) * Ba[i * P + b];
        w[a] += xi - s;
        out.obs[g * P + a] += x;
      }
    }
    for (std::size_t a = 0; a < P; ++a) out.obs[g * P + a] *= out.sd[a];
  }
  for (std::size_t j = 0; j < P * m; ++j) if (!std::isfinite(out.obs[j])) return -5;
  out.var.assign(m * P, 0.0);
  for (std::size_t g = 0; g < m; ++g)
    for (std::size_t c = 0; c < Cn; ++c)
      for (std::size_t a = 0; a < P; ++a) { const double w = Wc[(g * Cn + c) * P + a]; out.var[g * P + a] += w * w * out.sd[a] * out.sd[a]; }
  // observed suprema
  auto stat_of = [&](const double* proc, std::vector<double>& sp, std::vector<double>& sg) {
    sp.assign(P, 0.0);
    sg.assign(static_cast<std::size_t>(G), 0.0);
    for (std::size_t g = 0; g < m; ++g) {
      std::vector<double> acc(static_cast<std::size_t>(G), 0.0);
      for (std::size_t a = 0; a < P; ++a) {
        const double v = std::fabs(proc[g * P + a]);
        sp[a] = std::max(sp[a], v);
        if (group && group[a] >= 0) acc[static_cast<std::size_t>(group[a])] += v;
      }
      for (int h = 0; h < G; ++h) sg[static_cast<std::size_t>(h)] = std::max(sg[static_cast<std::size_t>(h)], acc[static_cast<std::size_t>(h)]);
    }
  };
  std::vector<double> sp, sg;
  stat_of(out.obs.data(), sp, sg);
  out.sup = sp;
  out.sup_group = sg;
  std::vector<double> cnt(P, 0.0), cntg(static_cast<std::size_t>(G), 0.0), Vc(Cn), proc(m * P);
  const int keep = std::min(nkeep, B);
  out.sims.assign(static_cast<std::size_t>(keep > 0 ? keep : 0) * m * P, 0.0);
  std::uint64_t s = seed;
  std::vector<double> bp, bg;
  for (int b = 0; b < B; ++b) {
    for (std::size_t c = 0; c < Cn; ++c) Vc[c] = area_detail::draw_multiplier(s, multiplier);
    std::fill(proc.begin(), proc.end(), 0.0);
    for (std::size_t g = 0; g < m; ++g)
      for (std::size_t c = 0; c < Cn; ++c) {
        const double v = Vc[c];
        const double* w = &Wc[(g * Cn + c) * P];
        double* pr = &proc[g * P];
        for (std::size_t a = 0; a < P; ++a) pr[a] += v * w[a];
      }
    for (std::size_t g = 0; g < m; ++g) for (std::size_t a = 0; a < P; ++a) proc[g * P + a] *= out.sd[a];
    if (b < keep) std::copy(proc.begin(), proc.end(), out.sims.begin() + static_cast<std::ptrdiff_t>(static_cast<std::size_t>(b) * m * P));
    stat_of(proc.data(), bp, bg);
    for (std::size_t a = 0; a < P; ++a) if (bp[a] >= out.sup[a]) cnt[a] += 1.0;
    for (int h = 0; h < G; ++h) if (bg[static_cast<std::size_t>(h)] >= out.sup_group[static_cast<std::size_t>(h)]) cntg[static_cast<std::size_t>(h)] += 1.0;
  }
  out.pval.assign(P, std::nan(""));
  out.pval_group.assign(static_cast<std::size_t>(G), std::nan(""));
  if (B > 0) {
    for (std::size_t a = 0; a < P; ++a) out.pval[a] = (1.0 + cnt[a]) / (static_cast<double>(B) + 1.0);
    for (int h = 0; h < G; ++h) out.pval_group[static_cast<std::size_t>(h)] = (1.0 + cntg[static_cast<std::size_t>(h)]) / (static_cast<double>(B) + 1.0);
  }
  return 0;
}

// ---------------------------------------------------------------------------------------------------------------------------
// Cumulative residuals over a covariate, over the linear predictor, and the omnibus process over time and covariate.
// Source: Li, Scheike & Zhang (2015) sec. 2.2 (B^(f), B^(l)) and 2.3 (B^(o)), Appendix eq. (7)-(17); multipliers of Lin, Wei &
// Ying (1993) as stated there. Extension (project rule 10(c), ADR-030 sec. 3.3): the baseline is in theta, so with
//   B(t, z) = sum_i q_i(t) 1{x_i <= z},   q_i(t) = w_i {N_ik(t) - Lambda_ik(t)},
// the expansion at theta_0 has the two terms
//   B(theta-hat; t, z) = sum_i { q_i(t) 1{x_i <= z} + D(t, z)' H^-1 a_i(inf) } + o_p(n^1/2),   D(t, z) = sum_{x_i <= z} dq_i(t)/dtheta,
// a_i(inf) the scores and H the information of the fit. The derivative of the indicator through x_i = linear predictor is
// dropped: its expectation is E{r | x} f_x(z), zero under the model (Lin, Wei & Ying 1993, sec. 3 for the linear predictor).
// q: n x mt (row i: q_i(t_a)), dq: n x mt x P (gradient of q_i(t_a)), x: n values ordering the subjects, zgrid: mz thresholds.
// extra (optional, weighted estimator): drives the terms of the estimated weights, extra(ord, npos, sink) calls sink(b, E) for the
// thresholds b = 0, 1, ... in order with E (n x mt, row k * mt + a) the derivative of B(t_a, z_b) with respect to the case weight of
// subject k (times that weight) through the estimated weights; ord and npos are the subjects sorted by x and, per threshold, the
// number of them with x <= z_b. Output obs: mt x mz. Statistic: sup over (t, z) of |B|; p-value (1 + #{sup* >= sup}) / (B + 1).
struct CumresResid {
  std::vector<double> obs, sims, var;       // var: M values, sum over clusters of the squared iid terms
  double sup = 0.0, pval = 0.0;
};

inline int cumres_resid(std::size_t n, std::size_t P, std::size_t mt, const std::vector<double>& zgrid, const std::vector<double>& x,
                        const std::vector<double>& q, const std::vector<double>& dq, const std::vector<double>& S, const Mat& Hfull,
                        const int* cluster, int C, int B, int multiplier, std::uint64_t seed, int nkeep, CumresResid& out,
                        const std::function<bool(const std::vector<std::size_t>&, const std::vector<std::size_t>&,
                                                  const std::function<bool(std::size_t, const std::vector<double>&)>&)>* extra = nullptr) {
  const std::size_t mz = zgrid.size(), M = mt * mz, Cn = cluster ? static_cast<std::size_t>(C) : n;
  for (double v : S) if (!std::isfinite(v)) return -2;
  Mat L = Hfull;
  if (!cholesky(L)) return -4;
  std::vector<double> Ba(n * P), col(P), BAc(Cn * P, 0.0);
  // Ba_i = H^-1 a_i, by Cholesky
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t a = 0; a < P; ++a) col[a] = S[i * P + a];
    chol_solve(L, col);
    const std::size_t c = cluster ? static_cast<std::size_t>(cluster[i]) : i;
    for (std::size_t a = 0; a < P; ++a) { Ba[i * P + a] = col[a]; BAc[c * P + a] += col[a]; }
  }
  // subjects sorted by x; position of each threshold: number of subjects with x_i <= z_b
  std::vector<std::size_t> ord(n);
  for (std::size_t i = 0; i < n; ++i) ord[i] = i;
  std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  std::vector<std::size_t> npos(mz);
  for (std::size_t b = 0; b < mz; ++b) {
    std::size_t lo = 0, hi = n;
    while (lo < hi) { const std::size_t mid = (lo + hi) / 2; if (x[ord[mid]] <= zgrid[b]) lo = mid + 1; else hi = mid; }
    npos[b] = lo;
  }
  std::vector<double> Wc(M * Cn, 0.0);                      // (a * mz + b) * Cn + c
  out.obs.assign(M, 0.0);
  std::vector<double> D(P);
  for (std::size_t a = 0; a < mt; ++a) {
    std::fill(D.begin(), D.end(), 0.0);
    std::size_t pos = 0;
    // cluster sums of q_i 1{x_i <= z_b} accumulate as thresholds increase
    std::vector<double> cs(Cn, 0.0);
    double tot = 0.0;
    for (std::size_t b = 0; b < mz; ++b) {
      while (pos < npos[b]) {
        const std::size_t i = ord[pos++];
        const std::size_t c = cluster ? static_cast<std::size_t>(cluster[i]) : i;
        const double qi = q[i * mt + a];
        if (!std::isfinite(qi)) return -5;
        cs[c] += qi;
        tot += qi;
        const double* d = &dq[(i * mt + a) * P];
        for (std::size_t p = 0; p < P; ++p) { if (!std::isfinite(d[p])) return -5; D[p] += d[p]; }
      }
      out.obs[a * mz + b] = tot;
      double* w = &Wc[(a * mz + b) * Cn];
      for (std::size_t c = 0; c < Cn; ++c) {
        double s = cs[c];
        const double* bc = &BAc[c * P];
        for (std::size_t p = 0; p < P; ++p) s += D[p] * bc[p];
        w[c] = s;
      }
    }
  }
  for (double v : out.obs) if (!std::isfinite(v)) return -5;
  if (extra) {
    const auto sink = [&](std::size_t b, const std::vector<double>& E) {
      for (std::size_t k = 0; k < n; ++k) {
        const std::size_t c = cluster ? static_cast<std::size_t>(cluster[k]) : k;
        for (std::size_t a = 0; a < mt; ++a) { const double e = E[k * mt + a]; if (!std::isfinite(e)) return false; Wc[(a * mz + b) * Cn + c] += e; }
      }
      return true;
    };
    if (!(*extra)(ord, npos, sink)) return -5;
  }
  out.var.assign(M, 0.0);
  for (std::size_t g = 0; g < M; ++g) { double v = 0.0; for (std::size_t c = 0; c < Cn; ++c) { const double w = Wc[g * Cn + c]; v += w * w; } out.var[g] = v; }
  double sup = 0.0;
  for (double v : out.obs) sup = std::max(sup, std::fabs(v));
  out.sup = sup;
  const int keep = std::min(nkeep, B);
  out.sims.assign(static_cast<std::size_t>(keep > 0 ? keep : 0) * M, 0.0);
  std::vector<double> Vc(Cn), proc(M);
  std::uint64_t s = seed;
  double cnt = 0.0;
  for (int b = 0; b < B; ++b) {
    for (std::size_t c = 0; c < Cn; ++c) Vc[c] = area_detail::draw_multiplier(s, multiplier);
    double sp = 0.0;
    for (std::size_t g = 0; g < M; ++g) {
      const double* w = &Wc[g * Cn];
      double v = 0.0;
      for (std::size_t c = 0; c < Cn; ++c) v += Vc[c] * w[c];
      proc[g] = v;
      sp = std::max(sp, std::fabs(v));
    }
    if (b < keep) std::copy(proc.begin(), proc.end(), out.sims.begin() + static_cast<std::ptrdiff_t>(static_cast<std::size_t>(b) * M));
    if (sp >= sup) cnt += 1.0;
  }
  out.pval = B > 0 ? (1.0 + cnt) / (static_cast<double>(B) + 1.0) : std::nan("");
  return 0;
}

}  // namespace survcore

#endif
