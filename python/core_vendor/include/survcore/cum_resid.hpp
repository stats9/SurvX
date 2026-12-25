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
// Baseline parameters (extension, project rule 10(c), ADR-040): in the source the baseline is profiled out, so the score process of
//   beta does not change when a constant is added to a covariate. The plain score of beta of a parametric model does change:
//   U_beta(x + c, t) = U_beta(x, t) + c U_level(t), and U_level(t) is zero only at the end of the follow-up. The process of beta is
//   therefore the efficient score of the parametric model, the score with its projection on the scores of all parameters psi that are
//   not covariate effects removed, U_beta(t) - H_beta,psi H_psi,psi^-1 U_psi(t) (the terms of Lin & Wei 1989, JASA 84:1074, sec. 1; score_test.hpp),
//   for the observed process and for the terms W_i(t) alike. It is the same for every origin of the covariates and every
//   parametrisation of the baseline. The processes of psi are the plain scores.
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

namespace cumres_detail {

constexpr std::size_t kBlock = 8;         // realisations handled together

// Supremum of realisations sum_c G_c w_c of a process with q columns (points), W[g * n + c] the term of cluster c at point g, G standard
// normal (or another multiplier). For normal multipliers, 2 q <= n and 4 q <= B (the
// factorisation then costs less than it saves) the realisation is drawn from the triangular factor: with the
// Householder factorisation W' (n x q) = Q [R; 0] (Golub & Van Loan 2013, Matrix Computations, 4th ed., sec. 5.2) the vector Q'G is
// again standard normal, and sum_c G_c w_c = R' z needs only its first q values z: the law of the process is exact. The realisations
// that are kept for all parameters are then drawn in addition, with n multipliers each: they do not depend on Q.
struct Realisations {
  std::size_t n, q;
  const std::vector<double>& W;
  int multiplier;
  std::uint64_t s, full_s;
  bool reduced;
  std::vector<double> A, beta;            // R and the Householder vectors by columns, factors of the vectors

  Realisations(std::size_t n_, std::size_t q_, const std::vector<double>& W_, int B, int mult, std::uint64_t seed)
      : n(n_), q(q_), W(W_), multiplier(mult), s(seed), full_s(seed), reduced(mult == 0 && q_ > 0 && 2 * q_ <= n_ && 4 * q_ <= static_cast<std::size_t>(B)) {
    if (!reduced) return;
    s ^= 0x9E3779B97F4A7C15ULL;                                       // the values z have their own stream
    A.assign(W.begin(), W.begin() + static_cast<std::ptrdiff_t>(q * n));
    beta.assign(q, 0.0);
    for (std::size_t j = 0; j < q; ++j) {
      double* v = &A[j * n];
      double big = 0.0, sq = 0.0;
      for (std::size_t i = j; i < n; ++i) big = std::max(big, std::fabs(v[i]));
      if (!(big > 0.0)) continue;                                    // a column that the earlier ones explain: R_jj = 0
      for (std::size_t i = j; i < n; ++i) sq += (v[i] / big) * (v[i] / big);
      const double norm = big * std::sqrt(sq), r = v[j] > 0.0 ? -norm : norm, d = v[j] - r;
      for (std::size_t i = j + 1; i < n; ++i) v[i] /= d;             // v_j = 1 is implied
      beta[j] = -d / r;
      v[j] = r;
      for (std::size_t k = j + 1; k < q; ++k) reflect(j, &A[k * n]);
    }
  }
  void reflect(std::size_t j, double* x) const {
    if (beta[j] == 0.0) return;
    const double* v = &A[j * n];
    double t[4] = {x[j], 0.0, 0.0, 0.0};
    std::size_t i = j + 1;
    for (; i + 4 <= n; i += 4) for (std::size_t r = 0; r < 4; ++r) t[r] += v[i + r] * x[i + r];
    for (; i < n; ++i) t[0] += v[i] * x[i];
    const double u = beta[j] * ((t[0] + t[1]) + (t[2] + t[3]));
    x[j] -= u;
    for (i = j + 1; i < n; ++i) x[i] -= u * v[i];
  }
  // The next `count` (<= kBlock) realisations: proc[g * kBlock + r]; full(r, G) receives the n multipliers of `keep` realisations.
  void next(std::size_t count, std::size_t keep, std::vector<double>& proc, const std::function<void(std::size_t, const std::vector<double>&)>& full) {
    const std::size_t len = reduced ? q : n;
    std::vector<double> Z(len * kBlock, 0.0), G;
    for (std::size_t r = 0; r < count; ++r) for (std::size_t c = 0; c < len; ++c) Z[c * kBlock + r] = area_detail::draw_multiplier(s, multiplier);
    proc.assign(q * kBlock, 0.0);
    for (std::size_t g = 0; g < q; ++g) {
      const double* w = reduced ? &A[g * n] : &W[g * n];
      const std::size_t top = reduced ? g + 1 : n;
      double acc[kBlock] = {0.0};
      std::size_t c = 0;
      for (; c + 4 <= top; c += 4) {                                 // four terms at a time: acc is loaded and stored once
        const double x0 = w[c], x1 = w[c + 1], x2 = w[c + 2], x3 = w[c + 3];
        const double* z = &Z[c * kBlock];
        for (std::size_t r = 0; r < kBlock; ++r) acc[r] += (x0 * z[r] + x1 * z[kBlock + r]) + (x2 * z[2 * kBlock + r] + x3 * z[3 * kBlock + r]);
      }
      for (; c < top; ++c) { const double x = w[c]; const double* z = &Z[c * kBlock]; for (std::size_t r = 0; r < kBlock; ++r) acc[r] += x * z[r]; }
      std::copy(acc, acc + kBlock, &proc[g * kBlock]);
    }
    for (std::size_t r = 0; r < std::min(count, keep); ++r) {
      G.resize(n);
      for (std::size_t c = 0; c < n; ++c) G[c] = reduced ? area_detail::draw_multiplier(full_s, multiplier) : Z[c * kBlock + r];
      full(r, G);
    }
  }
};

}  // namespace cumres_detail

struct CumresTime {
  std::vector<double> obs;                // m x P: standardised observed process {I_jj^-1}^(1/2) U_j(t_g)
  std::vector<double> sd;                 // P: {I_jj^-1}^(1/2)
  std::vector<double> sup, pval;          // P; pval NaN for the parameters that are not covariate effects
  std::vector<double> sup_group, pval_group;   // G: sup_t sum_{j in group} |standardised U_j(t)|
  std::vector<double> sims;               // nkeep x m x P: the first realisations of the limiting process
  std::vector<double> var;                // m x P: variance of the standardised process, sd^2 sum_c W_c(t)^2
};

// at(t, A, Aiid, J): scores a_i(t) of every subject (n x P) and the information J(t) (P x P) of the likelihood accumulated to t;
// Aiid: the terms of subject i for the null distribution when they differ from the scores (the scores plus the effect of the
// subject on the estimated weights, weighted estimator, ADR-030 stage 3); empty: the scores. false when the likelihood is not
// defined there. S: the scores a_i(inf) at theta-hat (n x P), Hfull: the information of the fit.
// cluster (n codes < C, or null: every subject its own cluster); group (P codes in -1..G-1, -1: in no group).
// effect: P flags, 1 for the covariate effects (empty: none, plain scores throughout). Jmap: P x P Jacobian d theta / d theta_c when the
// likelihood is evaluated in other parameters theta_c (centred covariates, direct_centre.hpp); the outputs are those of theta.
// Returns 0, -4 (H not positive definite), -5 (the callback failed), -2 (non-finite input).
inline int cumres_time(std::size_t n, std::size_t P, const std::vector<double>& grid,
                       const std::function<bool(double, std::vector<double>&, std::vector<double>&, Mat&)>& at, const std::vector<double>& S,
                       const Mat& Hfull, const int* cluster, int C, const int* group, int G, int B, int multiplier,
                       std::uint64_t seed, int nkeep, CumresTime& out, const std::vector<char>& effect = {},
                       const std::vector<double>* Jmap = nullptr) {
  const std::size_t m = grid.size();
  const std::size_t Cn = cluster ? static_cast<std::size_t>(C) : n;
  for (double v : S) if (!std::isfinite(v)) return -2;
  // H^-1 by Cholesky, column by column
  ScaledCholesky F;
  if (!F.factor(Hfull)) return -4;
  std::vector<double> Hinv(P * P), col(P);
  for (std::size_t j = 0; j < P; ++j) {
    std::fill(col.begin(), col.end(), 0.0);
    col[j] = 1.0;
    F.solve(col);
    for (std::size_t a = 0; a < P; ++a) Hinv[a * P + j] = col[a];
  }
  // M: the linear map from the scores of the evaluated parameters to the processes: the projection E, then the change of parameters
  // Jmap^-T (its block from psi to the covariate effects acts on scores that the projection has removed)
  std::vector<double> E(P * P, 0.0), M(P * P, 0.0);
  for (std::size_t a = 0; a < P; ++a) E[a * P + a] = 1.0;
  std::vector<std::size_t> psi;
  if (!effect.empty()) for (std::size_t a = 0; a < P; ++a) if (!effect[a]) psi.push_back(a);
  if (!psi.empty() && psi.size() < P) {
    const std::size_t r = psi.size();
    Mat Hp(r);
    for (std::size_t a = 0; a < r; ++a) for (std::size_t b = 0; b < r; ++b) Hp(a, b) = Hfull(psi[a], psi[b]);
    ScaledCholesky Fp;
    if (!Fp.factor(Hp)) return -4;
    std::vector<double> h(r);
    for (std::size_t j = 0; j < P; ++j) {
      if (!effect[j]) continue;
      for (std::size_t a = 0; a < r; ++a) h[a] = Hfull(psi[a], j);
      Fp.solve(h);
      for (std::size_t a = 0; a < r; ++a) E[j * P + psi[a]] = -h[a];
    }
  }
  if (Jmap) {
    std::vector<double> At(P * P), T(P * P, 0.0);
    for (std::size_t a = 0; a < P; ++a) { T[a * P + a] = 1.0; for (std::size_t b = 0; b < P; ++b) At[a * P + b] = (*Jmap)[b * P + a]; }
    if (!lu_solve(P, At, T, P)) return -4;
    for (std::size_t a = 0; a < P; ++a)
      for (std::size_t c = 0; c < P; ++c) {
        if (!effect.empty() && effect[a] && !effect[c]) continue;
        for (std::size_t b = 0; b < P; ++b) M[a * P + b] += T[a * P + c] * E[c * P + b];
      }
  } else {
    M = E;
  }
  out.sd.assign(P, 0.0);
  for (std::size_t j = 0; j < P; ++j) {
    double v = 0.0;
    if (Jmap) { for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b) v += (*Jmap)[j * P + a] * Hinv[a * P + b] * (*Jmap)[j * P + b]; }
    else v = Hinv[j * P + j];
    if (!(v > 0.0)) return -4;
    out.sd[j] = std::sqrt(v);
  }
  // Ba_i = H^-1 a_i(inf)
  std::vector<double> Ba(n * P, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t a = 0; a < P; ++a) {
      double s = 0.0;
      for (std::size_t b = 0; b < P; ++b) s += Hinv[a * P + b] * S[i * P + b];
      Ba[i * P + a] = s;
    }
  // W_i(t_g) summed within clusters: Wc[(j * m + g) * Cn + c]
  std::vector<double> Wc(m * Cn * P, 0.0), A(n * P), Aiid, u(P), tot(P);
  out.obs.assign(m * P, 0.0);
  Mat J(P);
  for (std::size_t g = 0; g < m; ++g) {
    Aiid.clear();
    if (!at(grid[g], A, Aiid, J)) return -5;
    const std::vector<double>& Ai = Aiid.empty() ? A : Aiid;
    for (std::size_t j = 0; j < P * P; ++j) if (!std::isfinite(J.a[j])) return -5;
    std::fill(tot.begin(), tot.end(), 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t c = cluster ? static_cast<std::size_t>(cluster[i]) : i;
      for (std::size_t a = 0; a < P; ++a) {
        const double x = A[i * P + a], xi = Ai[i * P + a];
        if (!std::isfinite(x) || !std::isfinite(xi)) return -5;
        double s = 0.0;
        for (std::size_t b = 0; b < P; ++b) s += J(a, b) * Ba[i * P + b];
        u[a] = xi - s;
        tot[a] += x;
      }
      for (std::size_t a = 0; a < P; ++a) { double s = 0.0; for (std::size_t b = 0; b < P; ++b) s += M[a * P + b] * u[b]; Wc[(a * m + g) * Cn + c] += s; }
    }
    for (std::size_t a = 0; a < P; ++a) { double s = 0.0; for (std::size_t b = 0; b < P; ++b) s += M[a * P + b] * tot[b]; out.obs[g * P + a] = s * out.sd[a]; }
  }
  for (std::size_t j = 0; j < P * m; ++j) if (!std::isfinite(out.obs[j])) return -5;
  out.var.assign(m * P, 0.0);
  for (std::size_t g = 0; g < m; ++g)
    for (std::size_t c = 0; c < Cn; ++c)
      for (std::size_t a = 0; a < P; ++a) { const double w = Wc[(a * m + g) * Cn + c]; out.var[g * P + a] += w * w * out.sd[a] * out.sd[a]; }
  // suprema of the covariate effects (all parameters without `effect`) and of the groups; realisations in blocks
  std::vector<std::size_t> use;
  for (std::size_t a = 0; a < P; ++a) if (effect.empty() || effect[a] || (group && group[a] >= 0)) use.push_back(a);
  const std::size_t L = use.size(), Gn = static_cast<std::size_t>(G);
  out.sup.assign(P, 0.0);
  out.sup_group.assign(Gn, 0.0);
  std::vector<double> acc(Gn);
  for (std::size_t g = 0; g < m; ++g) {
    std::fill(acc.begin(), acc.end(), 0.0);
    for (std::size_t a = 0; a < P; ++a) {
      const double v = std::fabs(out.obs[g * P + a]);
      out.sup[a] = std::max(out.sup[a], v);
      if (group && group[a] >= 0) acc[static_cast<std::size_t>(group[a])] += v;
    }
    for (std::size_t h = 0; h < Gn; ++h) out.sup_group[h] = std::max(out.sup_group[h], acc[h]);
  }
  std::vector<double> cnt(P, 0.0), cntg(Gn, 0.0), proc;
  const int keep = std::max(0, std::min(nkeep, B));
  out.sims.assign(static_cast<std::size_t>(keep) * m * P, 0.0);
  if (B > 0) {
    std::vector<double> We(L * m * Cn);
    for (std::size_t l = 0; l < L; ++l)
      for (std::size_t k = 0; k < m * Cn; ++k) We[l * m * Cn + k] = Wc[use[l] * m * Cn + k] * out.sd[use[l]];
    cumres_detail::Realisations draws(Cn, L * m, We, B, multiplier, seed);
    for (int b = 0; b < B; b += static_cast<int>(cumres_detail::kBlock)) {
      const std::size_t count = std::min(cumres_detail::kBlock, static_cast<std::size_t>(B - b));
      draws.next(count, b < keep ? static_cast<std::size_t>(keep - b) : 0, proc, [&](std::size_t r, const std::vector<double>& V) {
        double* to = &out.sims[(static_cast<std::size_t>(b) + r) * m * P];
        for (std::size_t a = 0; a < P; ++a)
          for (std::size_t g = 0; g < m; ++g) {
            const double* w = &Wc[(a * m + g) * Cn];
            double v = 0.0;
            for (std::size_t c = 0; c < Cn; ++c) v += V[c] * w[c];
            to[g * P + a] = v * out.sd[a];
          }
      });
      for (std::size_t r = 0; r < count; ++r) {
        std::vector<double> bg(Gn, 0.0);
        for (std::size_t l = 0; l < L; ++l) {
          double sp = 0.0;
          for (std::size_t g = 0; g < m; ++g) sp = std::max(sp, std::fabs(proc[(l * m + g) * cumres_detail::kBlock + r]));
          if (sp >= out.sup[use[l]]) cnt[use[l]] += 1.0;
        }
        if (Gn) for (std::size_t g = 0; g < m; ++g) {
          std::fill(acc.begin(), acc.end(), 0.0);
          for (std::size_t l = 0; l < L; ++l) if (group && group[use[l]] >= 0) acc[static_cast<std::size_t>(group[use[l]])] += std::fabs(proc[(l * m + g) * cumres_detail::kBlock + r]);
          for (std::size_t h = 0; h < Gn; ++h) bg[h] = std::max(bg[h], acc[h]);
        }
        for (std::size_t h = 0; h < Gn; ++h) if (bg[h] >= out.sup_group[h]) cntg[h] += 1.0;
      }
    }
  }
  out.pval.assign(P, std::nan(""));
  out.pval_group.assign(static_cast<std::size_t>(G), std::nan(""));
  if (B > 0) {
    for (std::size_t a : use) out.pval[a] = (1.0 + cnt[a]) / (static_cast<double>(B) + 1.0);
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
  ScaledCholesky F;
  if (!F.factor(Hfull)) return -4;
  std::vector<double> col(P), BAc(Cn * P, 0.0);
  // Ba_i = H^-1 a_i, by Cholesky
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t a = 0; a < P; ++a) col[a] = S[i * P + a];
    F.solve(col);
    const std::size_t c = cluster ? static_cast<std::size_t>(cluster[i]) : i;
    for (std::size_t a = 0; a < P; ++a) BAc[c * P + a] += col[a];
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
  // Without `extra` the realisation of B is a running sum over the sorted subjects plus D(t, z)' H^-1 sum_c G_c a_c, so the terms of the
  // clusters are not stored; with it they are: Wc[(a * mz + b) * Cn + c].
  std::vector<double> Wc(extra ? M * Cn : 0, 0.0), Dall(M * P, 0.0), D(P);
  out.obs.assign(M, 0.0);
  out.var.assign(M, 0.0);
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
      std::copy(D.begin(), D.end(), Dall.begin() + static_cast<std::ptrdiff_t>((a * mz + b) * P));
      double v = 0.0;
      for (std::size_t c = 0; c < Cn; ++c) {
        double s = cs[c];
        const double* bc = &BAc[c * P];
        for (std::size_t p = 0; p < P; ++p) s += D[p] * bc[p];
        v += s * s;
        if (extra) Wc[(a * mz + b) * Cn + c] = s;
      }
      out.var[a * mz + b] = v;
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
    for (std::size_t g = 0; g < M; ++g) { double v = 0.0; for (std::size_t c = 0; c < Cn; ++c) { const double w = Wc[g * Cn + c]; v += w * w; } out.var[g] = v; }
  }
  double sup = 0.0;
  for (double v : out.obs) sup = std::max(sup, std::fabs(v));
  out.sup = sup;
  const int keep = std::max(0, std::min(nkeep, B));
  out.sims.assign(static_cast<std::size_t>(keep) * M, 0.0);
  constexpr std::size_t Kb = cumres_detail::kBlock;
  std::vector<double> proc;
  double cnt = 0.0;
  const auto count_block = [&](int b, std::size_t count) {
    for (std::size_t r = 0; r < count; ++r) {
      double sp = 0.0;
      for (std::size_t g = 0; g < M; ++g) sp = std::max(sp, std::fabs(proc[g * Kb + r]));
      if (sp >= sup) cnt += 1.0;
      if (b + static_cast<int>(r) < keep) for (std::size_t g = 0; g < M; ++g) out.sims[(static_cast<std::size_t>(b) + r) * M + g] = proc[g * Kb + r];
    }
  };
  if (extra && B > 0) {
    cumres_detail::Realisations draws(Cn, M, Wc, B, multiplier, seed);
    for (int b = 0; b < B; b += static_cast<int>(Kb)) {
      const std::size_t count = std::min(Kb, static_cast<std::size_t>(B - b));
      draws.next(count, 0, proc, [](std::size_t, const std::vector<double>&) {});
      count_block(b, count);
    }
  } else {
    std::vector<double> qs(n * mt), V(Cn * Kb), sBA(P * Kb), run(mt * Kb);      // q in the order of x
    for (std::size_t k = 0; k < n; ++k) for (std::size_t a = 0; a < mt; ++a) qs[k * mt + a] = q[ord[k] * mt + a];
    std::uint64_t s = seed;
    proc.assign(M * Kb, 0.0);
    for (int b0 = 0; b0 < B; b0 += static_cast<int>(Kb)) {
      const std::size_t count = std::min(Kb, static_cast<std::size_t>(B - b0));
      std::fill(V.begin(), V.end(), 0.0);
      for (std::size_t r = 0; r < count; ++r) for (std::size_t c = 0; c < Cn; ++c) V[c * Kb + r] = area_detail::draw_multiplier(s, multiplier);
      std::fill(sBA.begin(), sBA.end(), 0.0);
      for (std::size_t c = 0; c < Cn; ++c)
        for (std::size_t p = 0; p < P; ++p) { const double w = BAc[c * P + p]; for (std::size_t r = 0; r < Kb; ++r) sBA[p * Kb + r] += w * V[c * Kb + r]; }
      std::fill(run.begin(), run.end(), 0.0);
      std::size_t pos = 0;
      for (std::size_t b = 0; b < mz; ++b) {
        for (; pos < npos[b]; ++pos) {
          const std::size_t i = ord[pos];
          const double* v = &V[(cluster ? static_cast<std::size_t>(cluster[i]) : i) * Kb];
          for (std::size_t a = 0; a < mt; ++a) { const double w = qs[pos * mt + a]; for (std::size_t r = 0; r < Kb; ++r) run[a * Kb + r] += w * v[r]; }
        }
        for (std::size_t a = 0; a < mt; ++a) {
          double acc[Kb];
          for (std::size_t r = 0; r < Kb; ++r) acc[r] = run[a * Kb + r];
          for (std::size_t p = 0; p < P; ++p) { const double w = Dall[(a * mz + b) * P + p]; for (std::size_t r = 0; r < Kb; ++r) acc[r] += w * sBA[p * Kb + r]; }
          std::copy(acc, acc + Kb, &proc[(a * mz + b) * Kb]);
        }
      }
      count_block(b0, count);
    }
  }
  out.pval = B > 0 ? (1.0 + cnt) / (static_cast<double>(B) + 1.0) : std::nan("");
  return 0;
}

}  // namespace survcore

#endif
