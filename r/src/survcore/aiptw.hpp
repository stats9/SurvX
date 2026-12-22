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
// The contrasts use the joint influence functions: difference psi_a - psi_ref and log ratio (delta method). All arithmetic of the
// estimator is here (rule 1); the nuisance functions are supplied by the caller on a grid of times.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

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
// Returns 0 or a negative code (-1 dimensions, -2 invalid numbers).
inline int aiptw_cif(int n, int K, int nt, int ng, const double* grid, const double* tau, const double* time, const int* status,
                     int cause, const int* arm, const double* e, const double* Fobs, const double* Sobs, const double* Gobs,
                     const double* Fa, const double* dLam, int augment, int s_left, const double* cw, double* psi, double* se, double* diff,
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
        const double w = sg > 0.0 ? dl / (gprev * sg) : 0.0;   // gprev = G(t-)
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
          if (sg > 0.0) v += (Ft - F[g]) / (sg * gl);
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
  // influence function of every treatment value: psi_a(j) = mean_i IF_ia(j)
  std::vector<double> IF(N * KK * NT);
  const double nn = sumw;
  for (int j = 0; j < nt; ++j) {
    for (int a = 0; a < K; ++a) {
      double s = 0.0;
      for (int i = 0; i < n; ++i) {
        const double m = Fa[(static_cast<std::size_t>(i) * KK + a) * NT + j];
        if (!std::isfinite(m)) return -2;
        const double v = m + (arm[i] == a ? (corr[static_cast<std::size_t>(i) * NT + j] - m) / e[i] : 0.0);
        IF[(static_cast<std::size_t>(i) * KK + a) * NT + j] = v;
        s += (cw ? cw[i] : 1.0) * v;
      }
      psi[a * nt + j] = s / nn;
    }
  }
  auto F_ = [&](int i, int a, int j) { return IF[(static_cast<std::size_t>(i) * KK + a) * NT + j]; };
  for (int j = 0; j < nt; ++j) {
    for (int a = 0; a < K; ++a) {
      double s = 0.0;
      for (int i = 0; i < n; ++i) { const double d = F_(i, a, j) - psi[a * nt + j]; s += (cw ? cw[i] : 1.0) * d * d; }
      se[a * nt + j] = std::sqrt(s) / nn;
    }
    for (int a = 1; a < K; ++a) {
      const double p0 = psi[j], pa = psi[a * nt + j];
      const int o = (a - 1) * nt + j;
      diff[o] = pa - p0;
      ratio[o] = pa / p0;
      double sd = 0.0, sl = 0.0;
      for (int i = 0; i < n; ++i) {
        const double ci = cw ? cw[i] : 1.0;
        const double d = (F_(i, a, j) - pa) - (F_(i, 0, j) - p0);
        sd += ci * d * d;
        if (pa > 0.0 && p0 > 0.0) { const double l = (F_(i, a, j) - pa) / pa - (F_(i, 0, j) - p0) / p0; sl += ci * l * l; }
      }
      diff_se[o] = std::sqrt(sd) / nn;
      lratio_se[o] = (pa > 0.0 && p0 > 0.0) ? std::sqrt(sl) / nn : std::nan("");
    }
  }
  return 0;
}

}  // namespace survcore
