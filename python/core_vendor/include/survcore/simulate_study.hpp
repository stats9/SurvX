#pragma once
// Performance measures of a simulation study and their Monte Carlo standard errors: Morris, T. P., White, I. R. and Crowther, M. J.
// (2019), Using simulation studies to evaluate statistical methods, Statistics in Medicine 38, 2074-2102, sec. 5 and Table 6.
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "survcore/simulate.hpp"
#include "survcore/summaries.hpp"

namespace survcore {
namespace sim {

// Per replicate: estimate, model standard error, interval, p-value and truth, each NaN where not available. A missing interval is the
// Wald interval of the standard error at 'level'; a missing p-value is the two-sided Wald p-value against 'null' (NaN: none).
// out[27]: 0 replicates with an estimate, 1 mean estimate, 2 replicates with estimate and truth, 3 bias, 4 its MCSE, 5 relative bias,
// 6 its MCSE, 7 empirical SE, 8 MCSE, 9 mean squared error, 10 MCSE, 11 root mean squared error, 12 MCSE (delta method), 13 average
// model SE, 14 MCSE, 15 relative error of the model SE (per cent), 16 MCSE, 17 coverage, 18 MCSE, 19 bias-eliminated coverage,
// 20 MCSE, 21 rejection fraction, 22 MCSE, 23 replicates with an interval and truth, 24 replicates with a p-value,
// 25 replicates with a standard error, 26 mean truth.
inline void study_performance(std::size_t n, const double* est, const double* se, const double* lower, const double* upper,
                              const double* p, const double* truth, double null, double level, double alpha, double* out) {
  const double na = std::nan("");
  for (int k = 0; k < 27; ++k) out[k] = na;
  const double z = qnorm_p(0.5 + level / 2.0);
  auto interval = [&](std::size_t i, double& lo, double& up) {
    lo = lower[i]; up = upper[i];
    if ((!std::isfinite(lo) || !std::isfinite(up)) && std::isfinite(est[i]) && std::isfinite(se[i])) { lo = est[i] - z * se[i]; up = est[i] + z * se[i]; }
    return !std::isnan(lo) && !std::isnan(up);
  };
  std::size_t ne = 0, nt = 0, ns = 0, nc = 0, np = 0;
  double s_est = 0, s_err = 0, s_tr = 0, s_var = 0, cover = 0, reject = 0;
  for (std::size_t i = 0; i < n; ++i)
    if (std::isfinite(est[i])) { ++ne; s_est += est[i]; }
  const double mean = ne ? s_est / ne : na;
  for (std::size_t i = 0; i < n; ++i) {
    const bool e = std::isfinite(est[i]), t = std::isfinite(truth[i]), s = e && std::isfinite(se[i]);
    if (e && t) { ++nt; s_err += est[i] - truth[i]; s_tr += truth[i]; }
    if (s) { ++ns; s_var += se[i] * se[i]; }
    double lo, up, pv = p[i];
    if (interval(i, lo, up) && t) { ++nc; cover += (lo <= truth[i] && truth[i] <= up) ? 1.0 : 0.0; }
    if (!std::isfinite(pv) && s && se[i] > 0 && std::isfinite(null)) pv = 2.0 * pnorm_std(-std::fabs(est[i] - null) / se[i]);
    if (std::isfinite(pv)) { ++np; reject += pv <= alpha ? 1.0 : 0.0; }
  }
  out[0] = static_cast<double>(ne); out[1] = mean; out[2] = static_cast<double>(nt);
  out[23] = static_cast<double>(nc); out[24] = static_cast<double>(np); out[25] = static_cast<double>(ns);
  double ss = 0;
  for (std::size_t i = 0; i < n; ++i) if (std::isfinite(est[i])) ss += (est[i] - mean) * (est[i] - mean);
  if (ne > 1) { out[7] = std::sqrt(ss / (ne - 1.0)); out[8] = out[7] / std::sqrt(2.0 * (ne - 1.0)); }
  if (nt) {
    const double bias = s_err / nt, tr = s_tr / nt;
    double mse = 0, sb = 0, sm = 0;
    for (std::size_t i = 0; i < n; ++i) if (std::isfinite(est[i]) && std::isfinite(truth[i])) {
      const double d = est[i] - truth[i];
      mse += d * d; sb += (d - bias) * (d - bias);
    }
    mse /= nt;
    out[26] = tr; out[3] = bias; out[9] = mse; out[11] = std::sqrt(mse);
    if (tr != 0) out[5] = bias / tr;
    if (nt > 1) {
      for (std::size_t i = 0; i < n; ++i) if (std::isfinite(est[i]) && std::isfinite(truth[i])) {
        const double d = est[i] - truth[i];
        sm += (d * d - mse) * (d * d - mse);
      }
      out[4] = std::sqrt(sb / (nt * (nt - 1.0)));
      if (tr != 0) out[6] = out[4] / std::fabs(tr);
      out[10] = std::sqrt(sm / (nt * (nt - 1.0)));
      if (mse > 0) out[12] = out[10] / (2.0 * std::sqrt(mse));
    }
  }
  if (ns) {
    const double mvar = s_var / ns, modse = std::sqrt(mvar);
    out[13] = modse;
    if (ns > 1 && modse > 0) {
      double vv = 0;
      for (std::size_t i = 0; i < n; ++i) if (std::isfinite(est[i]) && std::isfinite(se[i])) vv += (se[i] * se[i] - mvar) * (se[i] * se[i] - mvar);
      vv /= ns - 1.0;
      out[14] = std::sqrt(vv / (4.0 * ns * mvar));
      if (ne > 1 && out[7] > 0) {
        out[15] = 100.0 * (modse / out[7] - 1.0);
        out[16] = 100.0 * (modse / out[7]) * std::sqrt(vv / (4.0 * ns * mvar * mvar) + 1.0 / (2.0 * (ne - 1.0)));
      }
    }
  }
  if (nc) {
    out[17] = cover / nc; out[18] = std::sqrt(out[17] * (1.0 - out[17]) / nc);
    double be = 0; std::size_t m = 0;
    for (std::size_t i = 0; i < n; ++i) {
      double lo, up;
      if (!interval(i, lo, up) || !std::isfinite(truth[i])) continue;
      ++m; be += (lo <= mean && mean <= up) ? 1.0 : 0.0;
    }
    if (m) { out[19] = be / m; out[20] = std::sqrt(out[19] * (1.0 - out[19]) / m); }
  }
  if (np) { out[21] = reject / np; out[22] = std::sqrt(out[21] * (1.0 - out[21]) / np); }
}

// The seed of stream k >= 0 of a call with seed 'seed' (times k = 0, covariates, frailties, censoring mechanisms, ...). Stream 0 is the
// seed itself (modulo 2^31 - 1). Every other stream takes the first output of SplitMix64 (Steele, Lea & Flood 2014, OOPSLA; its output
// function is a bijection of 64 bits) started at the pair (seed, k), modulo 2^31 - 1, so that calls with neighbouring seeds do not share
// streams; with seed + k, stream k of one call was stream 0 of the call with seed + k. Extension of 2026-12-17 (ADR-038): a construction
// of seeds, not an estimator. Two streams of different pairs coincide only by chance (about 2^-31 per pair).
inline int stream_seed(int seed, int k) {
  const long long M = 2147483647LL;
  if (k == 0) return static_cast<int>(((static_cast<long long>(seed) % M) + M) % M);
  std::uint64_t s = (static_cast<std::uint64_t>(static_cast<std::uint32_t>(seed)) << 32) | static_cast<std::uint32_t>(k);
  return static_cast<int>(splitmix64(s) % static_cast<std::uint64_t>(M));
}

// the seeds of the replicates: the b-th draw of the stream of the study, so that replicate b depends only on the seed and b
inline void study_seeds(std::size_t n, std::uint64_t seed, int* out) {
  std::uint64_t s0 = seed;
  const std::size_t span = 2147483646u;
  for (std::size_t b = 0; b < n; ++b) out[b] = static_cast<int>(draw_index(s0, span)) + 1;
}

}  // namespace sim
}  // namespace survcore
