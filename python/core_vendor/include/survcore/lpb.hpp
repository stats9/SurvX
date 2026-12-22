// Calibration of lower predictive bounds for an event time under right censoring and competing risks (R9, step S6).
// Sources: Farina, Tchetgen Tchetgen & Kuchibhotla (2026), Biometrika 113(3), asag036 (one event; IPCW, augmented IPCW and calibrated
// outcome regression); Ezzatabadipour & Delino (submitted to Biometrics), sec. 2-3 (a cause of interest under competing risks with the
// improper subdistribution time T1 = T if the cause is 1, +Inf otherwise, and a horizon tau):
//   nested bounds     L_beta(x) = inf{t in [0, tau] : F1(t | x) >= beta}, inf(empty) = tau            (sec. 3.1)
//   IPCW              W(O; G) = Delta (xi - c) / G(V | X), beta_IPCW = max{beta in B : mean_D2 W >= 0}   (sec. 3.2)
//   AIPCW             U(O; G, m) = W + int_[0,V] (m(u | X) - c) / G(u | X) dM_C(u),
//                     M_C(u) = 1{V <= u, Delta = 0} - int_0^u 1{V >= s} dLambda_C(s | X),
//                     m(u | x) = 1 - {F1(L(x) | x) - F1(u | x)} / S(u | x) truncated to [0, 1], beta_AIPCW = max{beta : mean U >= 0}
//                                                                                                       (sec. 3.3, display (1))
//   calibrated outcome regression  beta_COR = max{beta : mean(1 - F1{L_beta(X_i) | X_i}) >= c}      (sec. 3.4)
// with c = 1 - alpha, V = Y ^ L_beta(X), Delta = 1{T ^ L_beta(X) <= C} (observed), xi = 1{T1 >= L_beta(X)}, G the censoring survival
// function with the product-integral cumulative hazard (jumps 1 - G(u)/G(u-); sec. 3.5, essential for step estimates of G).
// Implementation choices (not in the sources): all functions are given on a common grid that contains 0, tau and every observed
// time up to tau, so every integral is an exact sum over the grid; the truncation of m to [0, 1] is applied at every grid point
// (the affine one-pass form of sec. 3.5 is not used, because it assumes no truncation). Check: simulation with a known truth;
// no code of the authors is available.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>
#include "survcore/parallel.hpp"

namespace survcore {
namespace lpb {

// grid index of L_beta(x): smallest k with F1[k] >= beta, else the last index (tau)
inline int bound_index(int g, const double* F1, double beta) {
  for (int k = 0; k < g; ++k) if (F1[k] >= beta) return k;
  return g - 1;
}

// largest grid index with grid[k] <= y
inline int floor_index(int g, const double* grid, double y) {
  return static_cast<int>(std::upper_bound(grid, grid + g, y) - grid) - 1;
}

// means over the n calibration subjects at every beta of W (IPCW), U (AIPCW) and the coverage of the outcome regression
// time, status: 0 censored, 1 cause of interest, 2 other cause; F1, S, G: n x g; out_w, out_u, out_c: nb
inline void calibrate(int n, int g, const double* grid, const double* time, const int* status, const double* F1, const double* S,
                      const double* G, int nb, const double* beta, double alpha, int nthreads, double* out_w, double* out_u,
                      double* out_c) {
  const double c = 1.0 - alpha;
  std::vector<double> sw(static_cast<std::size_t>(n) * nb, 0.0), su(static_cast<std::size_t>(n) * nb, 0.0),
      sc(static_cast<std::size_t>(n) * nb, 0.0);
  parallel_for(n, nthreads, [&](int i) {
    const double* Fi = F1 + static_cast<std::size_t>(i) * g;
    const double* Si = S + static_cast<std::size_t>(i) * g;
    const double* Gi = G + static_cast<std::size_t>(i) * g;
    std::vector<double> w(g, 0.0);  // d Lambda_C(u_k) / G(u_k), jumps of the product-integral hazard
    for (int k = 1; k < g; ++k) w[k] = (1.0 - Gi[k] / Gi[k - 1]) / Gi[k];
    const int iy = std::min(floor_index(g, grid, time[i]), g - 1);
    for (int b = 0; b < nb; ++b) {
      const int il = bound_index(g, Fi, beta[b]);
      const bool past = iy >= il;                 // Y >= L: followed up to the bound
      const bool seen = status[i] > 0 && !past;   // event of any cause before L
      const bool delta = past || seen;
      const int iv = past ? il : iy;              // index of V = Y ^ L
      const double xi = (!past && status[i] == 1) ? 0.0 : 1.0;
      const double W = delta ? (xi - c) / Gi[iv] : 0.0;
      double U = W;
      auto m = [&](int k) {
        const double v = 1.0 - (Fi[il] - Fi[k]) / Si[k];
        return std::min(1.0, std::max(0.0, v));
      };
      if (!delta) U += (m(iv) - c) / Gi[iv];
      double comp = 0.0;
      for (int k = 1; k <= iv; ++k) comp += (m(k) - c) * w[k];
      U -= comp;
      const std::size_t at = static_cast<std::size_t>(i) * nb + b;
      sw[at] = W; su[at] = U; sc[at] = 1.0 - Fi[il];
    }
  });
  for (int b = 0; b < nb; ++b) {
    double a = 0.0, u = 0.0, o = 0.0;
    for (int i = 0; i < n; ++i) {
      const std::size_t at = static_cast<std::size_t>(i) * nb + b;
      a += sw[at]; u += su[at]; o += sc[at];
    }
    out_w[b] = a / n; out_u[b] = u / n; out_c[b] = o / n;
  }
}

// index of the largest beta with value >= threshold (betas increasing), -1 if none
inline int largest_index(int nb, const double* value, double threshold) {
  int best = -1;
  for (int b = 0; b < nb; ++b) if (value[b] >= threshold) best = b;
  return best;
}

}  // namespace lpb
}  // namespace survcore
