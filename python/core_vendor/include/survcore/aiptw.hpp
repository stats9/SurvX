// survcore: augmented inverse probability of treatment weighting (AIPTW) estimator of the cumulative incidence of one cause
// under right censoring, with an augmentation by the censoring martingale, its influence function and the contrasts between
// treatment values.
// Sources (project rule 10):
//   Bang & Robins (2005), Biometrics 61:962-972: the doubly robust (augmented) estimator of a mean with a treatment model and an
//     outcome regression, psi_a = n^-1 sum_i { m_a(Z_i) + 1{A_i = a} / e_i (Y_i - m_a(Z_i)) }.
//   Tsiatis (2006), "Semiparametric Theory and Missing Data", Springer, ch. 9-10, Theorem 10.4 (optimal augmentation under
//     monotone coarsening), in the form stated by Bai, Tsiatis & O'Brien (2013), sec. 2, eqs. (2), (4) and (5): the observed-data
//     influence function under monotone coarsening by censoring, Delta phi / G(T-) + int_0^tau E[phi | T > t, A, Z] / G(t) dM_C(t), with the
//     censoring martingale dM_C(t) = dN_C(t) - 1{T >= t} dLambda_C(t), here phi = 1{T <= tau, cause = k} and
//     E[phi | T > t, A, Z] = {F_k(tau | A, Z) - F_k(t | A, Z)} / S(t | A, Z).
//   Bai, Tsiatis & O'Brien (2013), Biometrics 69:830-839, sec. 2: eq. (4) is the estimator of a treatment-specific survival
//     probability with this augmentation and eq. (5) its sandwich variance (here with the cumulative incidence of one cause);
//     Ozenne, Scheike, Staerk & Gerds (2020), Biom J 62:751-763: the competing-risks cumulative incidence (riskRegression::ate).
// Variance: the empirical variance of the influence function divided by n (the nuisance models are treated as known, as in
// the efficient case of the sources; the bootstrap of adjusted_risk() accounts for their estimation).
// Other target populations (balancing weights h / e, balancing.hpp): the augmented estimator of Mao, Li & Greene (2019), Stat Methods Med Res
// 28:2439-2454, eq. (6), and of Zeng, Li, Hu & Li (2023), Stat Sin 33:2161-2184, eq. (3.7), with phi in place of the outcome:
//   psi_a = sum_i h_i m_a(Z_i) / sum_i h_i + sum_i 1{A_i = a} w_i (phi_i - m_a(Z_i)) / sum_i 1{A_i = a} w_i.
// One treatment group as the target: h_i = 1{A_i = f}, not its estimated probability, which gives the doubly robust score of Chernozhukov et al. (2018),
// Econom J 21:C1-C68, eq. (5.4) (E[D (Y - m_0)] - E[e / (1 - e) (1 - D) (Y - m_0)]); with more than two groups the ratio is e_f / e_a (Li & Li 2019,
// Table 1). Overlap and matching: h_i = h(e(Z_i)), which is not doubly robust (Mao, Li & Greene 2019, Theorem 1). The variance contains the estimation
// of the treatment model (the equation system (8) there); that of the outcome model has no first-order effect when the treatment model is right.
// The contrasts use the joint influence functions: difference psi_a - psi_ref and log ratio (delta method). All arithmetic of the
// estimator is here (rule 1); the nuisance functions are supplied by the caller on a grid of times.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "balancing.hpp"

namespace survcore {

// n subjects, K treatment values, nt evaluation times tau[j] (each equal to a grid time), ng grid times (strictly increasing, starting at or before
// the smallest observed time). The grid must contain every tau, every time of a censored subject not beyond the last tau, and the time just before
// each of those (the largest observed time below it, so that the left limit S(t-) of a step model is the value at the previous grid time). The times
// of subjects with an event need not be on the grid: the censoring survival G jumps only at censoring times, so G(t-) at an event time is its value
// at the largest grid time below it (a grid with all observed times gives the same numbers to round-off).
// status[i] = 0 censored, otherwise the cause code; cause = target code.
// cw: case weights (null: one for every subject). The estimate and its standard error are those of the data in which subject i is repeated cw_i times:
// every mean is the weighted mean and the variance is sum cw_i (IF_i - psi)^2 / (sum cw)^2 (extension of the unweighted estimator, project rule 10(c),
// checked against repeated rows).
// Fobs, Sobs, Gobs (n x ng row-major): F_k(t | A_i, Z_i), S(t | A_i, Z_i), censoring survival G(t | A_i, Z_i) at the grid.
// dLam (n x ng, may be null): increments of the censoring cumulative hazard at the grid times; null: -log(G(t-)/G(t)) (the
// exponential form, exact for a Breslow hazard with G = exp(-Lambda)). The integrand of the martingale is predictable, so it
// uses the left limit G(t-) (the value at the previous grid time). s_left = 1: the all-cause survival of the integrand is the
// left limit S(t-), the value at the previous grid time (right for a step function whose jumps lie on the grid: Cox and
// cause-specific Cox models; this is the convention of riskRegression::ate at tied times); s_left = 0: S(t) (continuous models).
// Fa (n x K x nt row-major): F_k(tau_j | a, Z_i) for every treatment value a. e: P(A = A_i | Z_i). augment: 0 = IPCW only.
// target, focal: the target population (balancing.hpp); for another one than all subjects w (the weights of balancing_weights(), possibly truncated)
// replaces 1 / e, P (n x K) holds the probabilities of the treatment model and X (n x p, or null: probabilities treated as known) its design. cluster
// (codes from 0, or null): the influences are added within clusters. P, w, X are not used for target all.
// Returns 0 or a negative code (-1 dimensions, -2 invalid numbers).
inline int aiptw_cif(int n, int K, int nt, int ng, const double* grid, const double* tau, const double* time, const int* status,
                     int cause, const int* arm, const double* e, const double* Fobs, const double* Sobs, const double* Gobs,
                     const double* Fa, const double* dLam, int augment, int s_left, const double* cw, int p, const double* X,
                     const double* P, Target target, int focal, const double* w, const int* cluster, double* psi, double* se, double* diff,
                     double* diff_se, double* ratio, double* lratio_se) {
  if (n < 2 || K < 2 || nt < 1 || ng < 1) return -1;
  for (int g = 0; g < ng; ++g) if (!std::isfinite(grid[g]) || (g > 0 && !(grid[g] > grid[g - 1]))) return -2;
  std::vector<int> gt(nt), gi(n);
  std::vector<char> ex(static_cast<std::size_t>(n), 0);   // the subject's time is a grid time
  for (int j = 0; j < nt; ++j) {
    const int g = static_cast<int>(std::lower_bound(grid, grid + ng, tau[j]) - grid);
    if (g >= ng || grid[g] != tau[j]) return -2;
    gt[j] = g;
  }
  const double gmax = grid[*std::max_element(gt.begin(), gt.end())];
  for (int i = 0; i < n; ++i) {
    if (!(time[i] >= 0.0) || !std::isfinite(time[i]) || arm[i] < 0 || arm[i] >= K || status[i] < 0) return -2;
    if (!(e[i] > 0.0 && e[i] <= 1.0)) return -2;
    if (time[i] < grid[0]) return -2;
    // gi: the largest grid time not beyond the subject's time
    const int g = static_cast<int>(std::upper_bound(grid, grid + ng, time[i]) - grid) - 1;
    gi[i] = g;
    ex[i] = grid[g] == time[i];
    if (!ex[i] && status[i] == 0 && time[i] <= gmax) return -2;   // a censoring time must be a grid time
  }
  double sumw = 0.0;
  for (int i = 0; i < n; ++i) {
    const double c = cw ? cw[i] : 1.0;
    if (!(c >= 0.0) || !std::isfinite(c)) return -2;
    sumw += c;
  }
  if (!(sumw > 0.0)) return -2;
  const std::size_t N = static_cast<std::size_t>(n), NG = static_cast<std::size_t>(ng), NT = static_cast<std::size_t>(nt),
                    KK = static_cast<std::size_t>(K);
  std::vector<double> corr(N * NT, 0.0), A1(NG), A2(NG);
  // S is one minus the sum of the incidences: where it is 0, rounding leaves about 1e-17, which must not become a divisor. The quotient
  // {F(tau) - F(t)} / S(t) has no correct digits below this value; the subject then has no remaining risk and the term is 0.
  constexpr double kNoSurvival = 1e-10;
  for (int i = 0; i < n; ++i) {
    const double* F = Fobs + static_cast<std::size_t>(i) * NG;
    const double* S = Sobs + static_cast<std::size_t>(i) * NG;
    const double* G = Gobs + static_cast<std::size_t>(i) * NG;
    // cumulative sums of dLambda_C / (G S) and dLambda_C F / (G S) over the grid times up to the subject's own time
    const int last = gi[i];
    double s1 = 0.0, s2 = 0.0, gprev = 1.0;
    if (augment) {
      for (int g = 0; g <= last; ++g) {
        if (!(G[g] > 0.0 && G[g] <= 1.0) || !std::isfinite(F[g]) || !std::isfinite(S[g])) return -2;
        const double dl = dLam ? dLam[static_cast<std::size_t>(i) * NG + g] : std::log(gprev / G[g]);
        if (!(dl >= -1e-12) || !std::isfinite(dl)) return -2;   // the censoring survival must not increase
        const double sg = s_left ? (g == 0 ? 1.0 : S[g - 1]) : S[g];
        const double w = sg > kNoSurvival ? dl / (gprev * sg) : 0.0;   // gprev = G(t-)
        s1 += w; s2 += w * F[g];
        A1[g] = s1; A2[g] = s2;
        gprev = G[g];
      }
    }
    for (int j = 0; j < nt; ++j) {
      double v = 0.0;
      if (ex[i] ? gi[i] <= gt[j] : gi[i] < gt[j]) {
        const int g = gi[i];
        // G(t-): the value at the previous grid time (time on the grid), or at the grid time below it (an event time between grid times)
        const double gl = ex[i] ? (g == 0 ? 1.0 : Gobs[static_cast<std::size_t>(i) * NG + g - 1]) : Gobs[static_cast<std::size_t>(i) * NG + g];
        if (!(gl > 0.0) || !std::isfinite(gl)) return -2;
        if (status[i] == cause) v += 1.0 / gl;
        else if (status[i] == 0 && augment) {                // censored inside [0, tau]: the jump of N_C
          const double Ft = F[gt[j]];
          const double sg = s_left ? (g == 0 ? 1.0 : S[g - 1]) : S[g];
          if (sg > kNoSurvival) v += (Ft - F[g]) / (sg * gl);
        }
      }
      if (augment) {
        const int m = std::min(gi[i], gt[j]);
        const double Ft = F[gt[j]];
        v -= Ft * A1[m] - A2[m];                            // - int_0^{min(T, tau)} h(t) / G(t) dLambda_C(t)
      }
      corr[static_cast<std::size_t>(i) * NT + j] = v;
    }
  }
  // influences phi_ia(j) of the K estimates at every time: their sum with the case weights is zero
  std::size_t C = 0;
  if (cluster) for (int i = 0; i < n; ++i) C = std::max(C, static_cast<std::size_t>(cluster[i]) + 1);
  const bool balanced = target != Target::all;
  const std::size_t Q = KK - 1, f = static_cast<std::size_t>(focal);
  std::vector<double> h, dh, dw;                       // tilting function and the derivatives of h and w
  std::unique_ptr<TreatmentScore> score;
  if (balanced) {
    h.assign(N, 0.0); dh.assign(N * Q, 0.0); dw.assign(N * Q, 0.0);
    std::vector<double> full;
    balancing_weights(N, KK, P, arm, target, f, 0.0, full, cw);
    for (std::size_t i = 0; i < N; ++i) {
      const double* q = P + i * KK;
      if (target == Target::group) h[i] = static_cast<std::size_t>(arm[i]) == f ? 1.0 : 0.0;
      else { h[i] = tilting(KK, q, target, f); tilting_derivative(KK, q, target, h[i], dh.data() + i * Q); }
      if (std::fabs(w[i] - full[i]) <= 1e-9 * full[i]) weight_derivative(KK, q, static_cast<std::size_t>(arm[i]), target, f, w[i], dh.data() + i * Q, dw.data() + i * Q);
    }
    if (X) score = std::make_unique<TreatmentScore>(N, static_cast<std::size_t>(p), KK, X, P, arm, cw);
  }
  std::vector<double> phi(N * KK), b(score ? score->size() : 0), work, ps(KK), s1(KK), sd(KK), sl(KK), deta(Q);
  for (std::size_t j = 0; j < NT; ++j) {
    for (std::size_t a = 0; a < KK; ++a) {
      auto m = [&](std::size_t i) { return Fa[(i * KK + a) * NT + j]; };
      if (!balanced) {
        double s = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
          if (!std::isfinite(m(i))) return -2;
          const double v = m(i) + (static_cast<std::size_t>(arm[i]) == a ? (corr[i * NT + j] - m(i)) / e[i] : 0.0);
          phi[i * KK + a] = v;
          s += (cw ? cw[i] : 1.0) * v;
        }
        ps[a] = s / sumw;
        for (std::size_t i = 0; i < N; ++i) phi[i * KK + a] = (phi[i * KK + a] - ps[a]) / sumw;
        continue;
      }
      double sh = 0.0, sm = 0.0, sw = 0.0, sr = 0.0;
      for (std::size_t i = 0; i < N; ++i) {
        const double c = cw ? cw[i] : 1.0;
        if (!std::isfinite(m(i))) return -2;
        sh += c * h[i]; sm += c * h[i] * m(i);
        if (static_cast<std::size_t>(arm[i]) == a) { sw += c * w[i]; sr += c * w[i] * (corr[i * NT + j] - m(i)); }
      }
      if (!(sh > 0.0 && sw > 0.0)) return -3;
      const double mean = sm / sh, rest = sr / sw;
      ps[a] = mean + rest;
      std::fill(b.begin(), b.end(), 0.0);
      for (std::size_t i = 0; i < N; ++i) {
        const bool in = static_cast<std::size_t>(arm[i]) == a;
        const double u = (m(i) - mean) / sh, r = in ? (corr[i * NT + j] - m(i) - rest) / sw : 0.0;
        phi[i * KK + a] = h[i] * u + w[i] * r;
        if (score) {
          for (std::size_t q = 0; q < Q; ++q) deta[q] = dh[i * Q + q] * u + (in ? dw[i * Q + q] * r : 0.0);
          score->add(i, cw ? cw[i] : 1.0, deta.data(), b.data());
        }
      }
      if (score) for (std::size_t i = 0; i < N; ++i) phi[i * KK + a] += score->correction(i, b.data());
    }
    influence_se(N, KK, phi.data(), ps.data(), cw, cluster, C, work, s1.data(), sd.data(), sl.data());
    for (std::size_t a = 0; a < KK; ++a) {
      psi[a * NT + j] = ps[a]; se[a * NT + j] = s1[a];
      if (a == 0) continue;
      const std::size_t o = (a - 1) * NT + j;
      diff[o] = ps[a] - ps[0]; diff_se[o] = sd[a - 1];
      ratio[o] = ps[a] / ps[0]; lratio_se[o] = sl[a - 1];
    }
  }
  return 0;
}

}  // namespace survcore
