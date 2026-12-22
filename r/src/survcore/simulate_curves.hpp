#pragma once
// Draws from predicted curves (simulator item 12, simulate() of a fitted model): for every row, the cumulative incidences of K causes
// at increasing times are given (one cause: one minus the survival function). Inversion of the all-cause distribution function and the
// cause in proportion to the increments of the cumulative incidences in the interval of the event (Beyersmann et al.
// 2009, sec. 3.2; with the step functions of a fitted model this is a bootstrap from the model).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "survcore/simulate.hpp"

namespace survcore {
namespace sim {

// cif[(i m + j) K + k]. step != 0: the curves are step functions that jump at the times (the event is at a time); step == 0: they are
// continuous and taken as linear between the times, starting from zero at time zero. A draw beyond the last time is censored there
// (cause 0). Two uniform numbers per row.
inline void generate_curves(std::size_t n, std::size_t m, int K, const double* times, const double* cif, int step, std::uint64_t seed,
                            double* time, int* cause) {
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  std::vector<double> tot(m), inc(static_cast<std::size_t>(K));
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double u = unif(si), uc = unif(si);
    const double* F = cif + i * m * K;
    double run = 0.0;
    for (std::size_t j = 0; j < m; ++j) {
      double t = 0.0;
      for (int k = 0; k < K; ++k) t += F[j * K + k];
      run = std::max(run, t);
      tot[j] = run;
    }
    const std::size_t j = static_cast<std::size_t>(std::lower_bound(tot.begin(), tot.end(), u) - tot.begin());
    if (j == m) { time[i] = times[m - 1]; cause[i] = 0; continue; }
    const double before = j ? tot[j - 1] : 0.0, t0 = j ? times[j - 1] : 0.0;
    time[i] = step ? times[j] : t0 + (tot[j] > before ? (u - before) / (tot[j] - before) : 1.0) * (times[j] - t0);
    double sum = 0.0;
    for (int k = 0; k < K; ++k) { inc[k] = std::max(0.0, F[j * K + k] - (j ? F[(j - 1) * K + k] : 0.0)); sum += inc[k]; }
    double acc = 0.0;
    int c = K;
    for (int k = 0; k < K; ++k) { acc += sum > 0.0 ? inc[k] / sum : 1.0 / K; if (uc <= acc) { c = k + 1; break; } }
    cause[i] = c;
  }
}

// Piecewise constant cause-specific hazards that differ by row (a hazard function h(t, x) tabulated by the caller): rate[(i J + j) K + k]
// in the interval (grid[j-1], grid[j]], grid[-1] = 0. Inversion of the cumulative hazard of all causes and the cause in proportion to the
// hazards of the interval (Beyersmann et al. 2009, sec. 3.2). A time beyond the grid is censored there (cause 0).
inline void generate_pwx(std::size_t n, std::size_t J, int K, const double* grid, const double* rate, std::uint64_t seed, double* time, int* cause) {
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double u = unif(si), uc = unif(si);
    const double e = -std::log1p(-u);
    double H = 0.0, a = 0.0;
    time[i] = grid[J - 1]; cause[i] = 0;
    for (std::size_t j = 0; j < J; ++j) {
      const double* h = rate + (i * J + j) * K;
      double all = 0.0;
      for (int k = 0; k < K; ++k) all += h[k];
      const double step = all * (grid[j] - a);
      if (all > 0.0 && H + step >= e) {
        time[i] = a + (e - H) / all;
        double acc = 0.0;
        int c = K;
        for (int k = 0; k < K; ++k) { acc += h[k] / all; if (uc <= acc) { c = k + 1; break; } }
        cause[i] = c;
        break;
      }
      H += step; a = grid[j];
    }
  }
}

// The cumulative incidences cif[(i m + l) K + k] and the survival surv[i m + l] at increasing times within the grid, and the restricted
// mean up to tau, exact for the piecewise constant hazards above (Beyersmann et al. 2009, eq. 1).
inline void truth_pwx(std::size_t n, std::size_t J, int K, const double* grid, const double* rate, std::size_t m, const double* times,
                      double tau, double* cif, double* surv, double* rmst) {
  std::vector<double> F(static_cast<std::size_t>(K));
  for (std::size_t i = 0; i < n; ++i) {
    std::fill(F.begin(), F.end(), 0.0);
    double S = 1.0, a = 0.0, area = 0.0;
    std::size_t l = 0;
    for (std::size_t j = 0; j < J; ++j) {
      const double* h = rate + (i * J + j) * K;
      double all = 0.0;
      for (int k = 0; k < K; ++k) all += h[k];
      while (l < m && times[l] <= grid[j]) {
        const double d = times[l] - a, drop = all > 0.0 ? -std::expm1(-all * d) : 0.0;
        surv[i * m + l] = S * (1.0 - drop);
        for (int k = 0; k < K; ++k) cif[(i * m + l) * K + k] = F[k] + (all > 0.0 ? S * drop * h[k] / all : 0.0);
        ++l;
      }
      if (tau > a) {
        const double d = std::min(tau, grid[j]) - a;
        area += all > 0.0 ? S * -std::expm1(-all * d) / all : S * d;
      }
      const double drop = all > 0.0 ? -std::expm1(-all * (grid[j] - a)) : 0.0;
      if (all > 0.0) for (int k = 0; k < K; ++k) F[k] += S * drop * h[k] / all;
      S *= 1.0 - drop;
      a = grid[j];
    }
    rmst[i] = area;
  }
}

}  // namespace sim
}  // namespace survcore
