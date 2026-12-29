// Calibration of lower predictive bounds for an event time under right censoring and competing risks.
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
// The curve that defines the bounds and the model of F1 in m and in the outcome regression may differ (F1 and H1 below): the bounds of a model
// developed elsewhere are nested sets fixed in advance, and only H1, S and G are nuisance functions (Farina et al. 2026, sec. 3, for one event;
// Ezzatabadipour & Delino, sec. 2: the curve of the bounds is an arbitrary working model).
// Implementation choices (not in the sources): all functions are given on a common grid that contains 0, tau and every observed
// time up to tau, so every integral is an exact sum over the grid; the truncation of m to [0, 1] is applied at every grid point
// (the affine form of sec. 3.5 is used for the stretches of the grid without truncation, term by term elsewhere). Check: simulation with a known truth;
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
// time, status: 0 censored, 1 cause of interest, 2 other cause; F1 (bounds), H1 (outcome model), S, G: n x g; out_w, out_u, out_c: nb
inline void calibrate(int n, int g, const double* grid, const double* time, const int* status, const double* F1, const double* H1, const double* S,
                      const double* G, int nb, const double* beta, double alpha, int nthreads, double* out_w, double* out_u,
                      double* out_c) {
  const double c = 1.0 - alpha;
  std::vector<double> sw(static_cast<std::size_t>(n) * nb, 0.0), su(static_cast<std::size_t>(n) * nb, 0.0),
      sc(static_cast<std::size_t>(n) * nb, 0.0);
  parallel_for(n, nthreads, [&](int i) {
    const double* Li = F1 + static_cast<std::size_t>(i) * g;   // the curve of the bounds
    const double* Fi = H1 + static_cast<std::size_t>(i) * g;   // the incidence of the outcome model
    const double* Si = S + static_cast<std::size_t>(i) * g;
    const double* Gi = G + static_cast<std::size_t>(i) * g;
    const int iy = std::min(floor_index(g, grid, time[i]), g - 1);
    // w_k = dLambda_C(u_k) / G(u_k), jumps of the product-integral hazard; running sums of w, w (1 + F1/S) and w / S up to iy
    std::vector<double> w(iy + 1, 0.0), sum(iy + 1, 0.0), A(iy + 1, 0.0), B(iy + 1, 0.0), low(iy + 1);
    int safe = 1;                          // the sums stand for the terms 1..safe-1: F1 rises there and S is not so small that they cancel
    bool open = true, falls = true;        // falls: F1 + S does not rise on 1..safe-1
    low[0] = 2.0;
    for (int k = 1; k <= iy; ++k) {
      w[k] = (1.0 - Gi[k] / Gi[k - 1]) / Gi[k];
      sum[k] = sum[k - 1] + w[k];
      open = open && Si[k] >= 1e-3 && Fi[k] >= Fi[k - 1];
      if (!open) continue;
      A[k] = A[k - 1] + w[k] * (1.0 + Fi[k] / Si[k]);
      B[k] = B[k - 1] + w[k] / Si[k];
      const double top = Fi[k] + Si[k];
      if (k > 1 && top > low[k - 1]) falls = false;
      low[k] = std::min(low[k - 1], top);
      safe = k + 1;
    }
    int il = 0, before = -1;
    double W = 0.0, U = 0.0;
    for (int b = 0; b < nb; ++b) {
      while (il < g - 1 && !(Li[il] >= beta[b])) ++il;   // the first index with F1 >= beta; the levels increase
      if (il != before) {
        before = il;
        const bool past = iy >= il;                 // Y >= L: followed up to the bound
        const bool seen = status[i] > 0 && !past;   // event of any cause before L
        const bool delta = past || seen;
        const int iv = past ? il : iy;              // index of V = Y ^ L
        const double xi = (!past && status[i] == 1) ? 0.0 : 1.0, FL = Fi[il];
        auto m = [&](int k) { return std::min(1.0, std::max(0.0, 1.0 - (FL - Fi[k]) / Si[k])); };
        W = delta ? (xi - c) / Gi[iv] : 0.0;
        U = delta ? W : (m(iv) - c) / Gi[iv];
        // integral of m dLambda_C / G over the grid up to V. m > 0 where F1 + S > F1(L): all of a stretch, or its first part when F1 + S falls
        double comp = 0.0;
        int k = std::min(iv + 1, safe);
        if (k > 1 && Fi[k - 1] > FL) k = 1;           // an incidence that falls later: term by term
        else if (low[k - 1] >= FL) comp = A[k - 1] - FL * B[k - 1];
        else if (falls) {
          const int z = static_cast<int>(std::partition_point(low.begin() + 1, low.begin() + k, [&](double v) { return v >= FL; }) - low.begin());
          comp = A[z - 1] - FL * B[z - 1];
        } else k = 1;
        for (; k <= iv; ++k) comp += m(k) * w[k];
        U -= comp - c * sum[iv];
      }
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

// index of the largest beta with value >= threshold (betas increasing), -1 if none. A mean that falls short by at most 1e-12 is a mean at the
// threshold: without censoring the mean of W is exactly 0 for whole numbers of events, and rounding must not decide
inline int largest_index(int nb, const double* value, double threshold) {
  int best = -1;
  for (int b = 0; b < nb; ++b) if (value[b] >= threshold - 1e-12) best = b;
  return best;
}

}  // namespace lpb
}  // namespace survcore
