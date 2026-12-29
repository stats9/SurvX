// survcore: a simulated marker with a stated relation to the event, and the true values of the measures of its predicted risks
// (simulator, docs/SIMULATE_DESIGN.md section 4b "Evaluators").
//
// Marker (extension, project rule 10(c): the construction has no published source). With F_i = F_k(t0 | x_i) the true cumulative
// incidence of the event type k by the horizon t0, z_i = logit F_i and e_i ~ N(0, 1) independent of everything else,
//     score  M_i = z_i + sigma e_i,
//     predicted risk  r_i = expit((M_i - alpha) / beta),   beta > 0,
// so that logit F_i = alpha + beta logit r_i when sigma = 0: alpha and beta are then the calibration intercept and slope of the
// predicted risks (logistic recalibration, Steyerberg et al. 2004, Statistics in Medicine 23:2567-2586).
//
// True values over the covariate rows i = 1..N, taken with equal probability as the covariate distribution (the integrals over e are
// exact or by the trapezoidal rule on the scale of the score):
//   AUC(t0)    P(M_i > M_j | i has event k by t0, j has not), controls = all without event k by t0 (Blanche, Dartigues &
//              Jacqmin-Gadda 2013, Statistics in Medicine 32:5381-5397, definition with all non-cases);
//   C(t0)      truncated concordance for competing risks, Wolbers et al. (2014), Biostatistics 15:526-539, eqs. (2.3)-(2.4):
//              E[Q_ij int_0^t0 {1 - F_k(s | x_j)} dF_k(s | x_i)] / E[int_0^t0 {1 - F_k(s | x_j)} dF_k(s | x_i)];
//   Brier(t0)  E{1(event k by t0) - r}^2 (Gerds & Schumacher 2006, Biometrical Journal 48:1029-1040; Schoop et al. 2011 for competing
//              risks), the value without covariates pi (1 - pi) and the index of prediction accuracy (Kattan & Gerds 2018);
//   calibration curve  observed(r) = P(event k by t0 | predicted risk = r) (Gerds, Andersen & Kattan 2014, Statistics in Medicine
//              33:3191-3203, eq. (1)); O/E = pi / E r; ICI, E50, E90 of |observed - predicted| (Austin, Harrell & van Klaveren 2020,
//              Statistics in Medicine 39:2714-2742); intercept and slope of the logistic recalibration of the outcome on logit r;
//   net benefit(p)  E{F 1(r >= p)} - p / (1 - p) E{(1 - F) 1(r >= p)} (Vickers & Elkin 2006, Medical Decision Making 26:565-574).
// For sigma > 0 the pairs are summed over a fine grid of z (marker_discrimination). Ties of the score (sigma = 0) count one half in AUC and C. Layout: row-major.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>
#include "simulate.hpp"

namespace survcore {
namespace sim {

inline double marker_expit(double v) { return v >= 0.0 ? 1.0 / (1.0 + std::exp(-v)) : std::exp(v) / (1.0 + std::exp(v)); }
inline double marker_logit(double p) { return std::log(p) - std::log1p(-p); }
inline double marker_pnorm(double v) { return 0.5 * std::erfc(-v * 0.70710678118654752440); }
// a true risk that is 0 or 1 to the accuracy of its computation has no finite logit: it is kept inside [1e-12, 1 - 1e-12]
inline double marker_bound(double p) { return std::min(std::max(p, 1e-12), 1.0 - 1e-12); }

// score and predicted risk of n subjects with true risk F (see the header)
inline void generate_marker(std::size_t n, const double* F, double sigma, double alpha, double beta, std::uint64_t seed, double* score, double* pred) {
  std::vector<double> e(n, 0.0);
  generate_normal_linear(n, 0, nullptr, 0.0, nullptr, 1.0, seed, e.data());
  for (std::size_t i = 0; i < n; ++i) {
    score[i] = marker_logit(marker_bound(F[i])) + sigma * e[i];
    pred[i] = marker_expit((score[i] - alpha) / beta);
  }
}

// order of the values and, for each, the position of its tie block
inline std::vector<std::size_t> marker_order(const std::vector<double>& z) {
  std::vector<std::size_t> o(z.size());
  std::iota(o.begin(), o.end(), std::size_t{0});
  std::sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return z[a] < z[b]; });
  return o;
}

// AUC and truncated concordance. F: N x G, cumulative incidence at G increasing times ending at t0.
inline void marker_discrimination(std::size_t N, std::size_t G, const double* F, const std::vector<double>& z, double sigma, double& auc, double& cind) {
  std::vector<double> dF(N * G), Fb(N * G), Ft(N);
  for (std::size_t i = 0; i < N; ++i) {
    double last = 0.0;
    for (std::size_t g = 0; g < G; ++g) {
      const double v = g + 1 == G ? marker_bound(F[i * G + g]) : std::min(F[i * G + g], 1.0 - 1e-12);
      dF[i * G + g] = v - last;
      Fb[i * G + g] = 0.5 * (v + last);
      last = v;
    }
    Ft[i] = last;
  }
  double sc = 0.0, sk = 0.0;                                    // totals of cases and controls
  for (std::size_t i = 0; i < N; ++i) { sc += Ft[i]; sk += 1.0 - Ft[i]; }
  std::vector<double> sdF(G, 0.0), sFb(G, 0.0);
  for (std::size_t i = 0; i < N; ++i) for (std::size_t g = 0; g < G; ++g) { sdF[g] += dF[i * G + g]; sFb[g] += Fb[i * G + g]; }
  double den = sc * static_cast<double>(N);
  for (std::size_t g = 0; g < G; ++g) den -= sdF[g] * sFb[g];
  double na = 0.0, nc = 0.0;
  if (sigma == 0.0) {                                           // by sorting: cumulated sums of the rows with a smaller score
    const std::vector<std::size_t> o = marker_order(z);
    std::vector<double> below(G, 0.0), block(G, 0.0);
    double ctrl = 0.0, cnt = 0.0;
    for (std::size_t a = 0; a < N;) {
      std::size_t b = a;
      while (b < N && z[o[b]] == z[o[a]]) ++b;
      double bc = 0.0;
      std::fill(block.begin(), block.end(), 0.0);
      for (std::size_t q = a; q < b; ++q) {
        const std::size_t j = o[q];
        bc += 1.0 - Ft[j];
        for (std::size_t g = 0; g < G; ++g) block[g] += Fb[j * G + g];
      }
      const double bn = static_cast<double>(b - a);
      for (std::size_t q = a; q < b; ++q) {
        const std::size_t i = o[q];
        na += Ft[i] * (ctrl + 0.5 * bc);
        double v = Ft[i] * (cnt + 0.5 * bn);
        for (std::size_t g = 0; g < G; ++g) v -= dF[i * G + g] * (below[g] + 0.5 * block[g]);
        nc += v;
      }
      ctrl += bc; cnt += bn;
      for (std::size_t g = 0; g < G; ++g) below[g] += block[g];
      a = b;
    }
  } else {
    const double s = sigma * 1.41421356237309504880;            // P(M_i > M_j) = Phi((z_i - z_j) / s)
    const auto mm = std::minmax_element(z.begin(), z.end());
    const double h = s / 20.0, lo = *mm.first - h, span = (*mm.second - lo) / h;
    if (span + 4.0 < 0.5 * static_cast<double>(N)) {
      // The kernel Phi is smooth on the scale s: the sums of every row are spread over a grid of step h = s / 20 with the weights of
      // cubic Lagrange interpolation (error of order (h / s)^4) and the pairs are taken over the grid points, O(B^2 G) instead of
      // O(N^2 G).
      const std::size_t B = static_cast<std::size_t>(span) + 4;
      std::vector<double> bn(B, 0.0), bc(B, 0.0), bk(B, 0.0), bd(B * G, 0.0), bf(B * G, 0.0);
      for (std::size_t i = 0; i < N; ++i) {
        const double x = (z[i] - lo) / h;
        std::size_t c = static_cast<std::size_t>(x);            // x >= 1: the points c - 1, c, c + 1, c + 2
        c = c < 1 ? 0 : c - 1;
        if (c + 4 > B) c = B - 4;
        const double v = x - static_cast<double>(c);            // position relative to the points 0, 1, 2, 3
        const double lw[4] = {-(v - 1.0) * (v - 2.0) * (v - 3.0) / 6.0, v * (v - 2.0) * (v - 3.0) / 2.0,
                              -v * (v - 1.0) * (v - 3.0) / 2.0, v * (v - 1.0) * (v - 2.0) / 6.0};
        for (std::size_t a = 0; a < 4; ++a) {
          const std::size_t b = c + a;
          bn[b] += lw[a]; bc[b] += lw[a] * Ft[i]; bk[b] += lw[a] * (1.0 - Ft[i]);
          for (std::size_t g = 0; g < G; ++g) { bd[b * G + g] += lw[a] * dF[i * G + g]; bf[b * G + g] += lw[a] * Fb[i * G + g]; }
        }
      }
      std::vector<double> kern(2 * B - 1);
      for (std::size_t d = 0; d < 2 * B - 1; ++d) kern[d] = marker_pnorm((static_cast<double>(d) - static_cast<double>(B - 1)) * h / s);
      for (std::size_t a = 0; a < B; ++a) {
        for (std::size_t b = 0; b < B; ++b) {
          const double q = kern[a + (B - 1) - b];
          na += bc[a] * bk[b] * q;
          double v = bc[a] * bn[b];
          for (std::size_t g = 0; g < G; ++g) v -= bd[a * G + g] * bf[b * G + g];
          nc += v * q;
        }
      }
    } else                                                      // small noise: all pairs of rows
    for (std::size_t i = 0; i < N; ++i) {
      for (std::size_t j = i; j < N; ++j) {
        const double q = marker_pnorm((z[i] - z[j]) / s);
        double w_ij = Ft[i], w_ji = Ft[j];
        for (std::size_t g = 0; g < G; ++g) { w_ij -= dF[i * G + g] * Fb[j * G + g]; w_ji -= dF[j * G + g] * Fb[i * G + g]; }
        if (i == j) { na += Ft[i] * (1.0 - Ft[i]) * 0.5; nc += 0.5 * w_ij; continue; }
        na += Ft[i] * (1.0 - Ft[j]) * q + Ft[j] * (1.0 - Ft[i]) * (1.0 - q);
        nc += w_ij * q + w_ji * (1.0 - q);
      }
    }
  }
  const double nan = std::numeric_limits<double>::quiet_NaN();
  auc = sc > 0.0 && sk > 0.0 ? na / (sc * sk) : nan;
  cind = den > 0.0 ? nc / den : nan;
}

// weighted quantile: the smallest value whose cumulated weight reaches q (weights sum to one); v sorted with its weights
inline double marker_quantile(const std::vector<std::pair<double, double>>& v, double q) {
  double c = 0.0;
  for (const auto& p : v) { c += p.second; if (c >= q) return p.first; }
  return v.empty() ? std::numeric_limits<double>::quiet_NaN() : v.back().first;
}

// logistic recalibration over the points (lp, observed, weight): Newton steps with halving on the expected log likelihood
inline bool marker_recalibration(const std::vector<double>& lp, const std::vector<double>& obs, const std::vector<double>& w, double& a, double& b) {
  const std::size_t n = lp.size();
  double pi = 0.0, mx = 0.0, sw = 0.0;
  for (std::size_t i = 0; i < n; ++i) { pi += w[i] * obs[i]; mx += w[i] * lp[i]; sw += w[i]; }
  pi /= sw; mx /= sw;
  double vx = 0.0;
  for (std::size_t i = 0; i < n; ++i) vx += w[i] * (lp[i] - mx) * (lp[i] - mx);
  if (!(vx / sw > 1e-18) || !(pi > 0.0 && pi < 1.0)) return false;
  auto ll = [&](double a_, double b_) {
    double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      const double e = a_ + b_ * lp[i], m = e > 0.0 ? e + std::log1p(std::exp(-e)) : std::log1p(std::exp(e));   // log(1 + exp e)
      s += w[i] * (obs[i] * e - m);
    }
    return s;
  };
  a = marker_logit(pi); b = 0.0;
  double cur = ll(a, b);
  for (int it = 0; it < 100; ++it) {
    double g0 = 0.0, g1 = 0.0, h00 = 0.0, h01 = 0.0, h11 = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      const double p = marker_expit(a + b * lp[i]), r = w[i] * (obs[i] - p), v = w[i] * p * (1.0 - p);
      g0 += r; g1 += r * lp[i]; h00 += v; h01 += v * lp[i]; h11 += v * lp[i] * lp[i];
    }
    const double det = h00 * h11 - h01 * h01;
    if (!(det > 0.0)) return false;
    double da = (h11 * g0 - h01 * g1) / det, db = (h00 * g1 - h01 * g0) / det;
    if (std::fabs(da) + std::fabs(db) < 1e-11) return true;
    int k = 0;
    for (; k < 40; ++k) {
      const double v = ll(a + da, b + db);
      if (v >= cur - 1e-15 * std::fabs(cur)) { a += da; b += db; cur = v; break; }
      da *= 0.5; db *= 0.5;
    }
    if (k == 40) return true;
  }
  return true;
}

// out (12): prevalence, auc, cindex, brier, brier_null, ipa, oe, ici, e50, e90, calibration intercept, calibration slope.
// curve[c]: observed risk at the predicted risk p_curve[c], NaN outside the range of the scores; nb[l], nb_all[l]: net benefit of the
// marker and of treating everybody at thr[l].
inline void marker_truth(std::size_t N, std::size_t G, const double* F, double sigma, double alpha, double beta, std::size_t nthr, const double* thr,
                         std::size_t ncurve, const double* p_curve, double* out, double* curve, double* nb, double* nb_all) {
  const double nan = std::numeric_limits<double>::quiet_NaN(), dN = static_cast<double>(N);
  std::vector<double> Ft(N), z(N);
  double pi = 0.0;
  for (std::size_t i = 0; i < N; ++i) { Ft[i] = marker_bound(F[i * G + G - 1]); z[i] = marker_logit(Ft[i]); pi += Ft[i]; }
  pi /= dN;
  double auc = nan, cind = nan;
  marker_discrimination(N, G, F, z, sigma, auc, cind);
  // points of the distribution of the score: u, weight w (sum one) and observed risk at u
  const std::vector<std::size_t> o = marker_order(z);
  std::vector<double> zs(N), fs(N);
  for (std::size_t q = 0; q < N; ++q) { zs[q] = z[o[q]]; fs[q] = Ft[o[q]]; }
  std::vector<double> u, w, obs;
  if (sigma == 0.0) {
    u = zs; obs = fs; w.assign(N, 1.0 / dN);
  } else {
    const double lo = zs.front() - 8.0 * sigma, hi = zs.back() + 8.0 * sigma;
    const double h = std::max(sigma / 20.0, (hi - lo) / 40000.0);
    const std::size_t m = static_cast<std::size_t>((hi - lo) / h) + 2;
    std::size_t first = 0, past = 0;
    for (std::size_t g = 0; g < m; ++g) {
      const double x = lo + h * static_cast<double>(g);
      while (first < N && zs[first] < x - 9.0 * sigma) ++first;
      while (past < N && zs[past] <= x + 9.0 * sigma) ++past;
      double d = 0.0, num = 0.0;
      for (std::size_t q = first; q < past; ++q) {
        const double v = (x - zs[q]) / sigma, k = std::exp(-0.5 * v * v);
        d += k; num += k * fs[q];
      }
      if (d > 0.0) { u.push_back(x); w.push_back(d); obs.push_back(num / d); }
    }
    double sw = 0.0;
    for (double v : w) sw += v;
    for (double& v : w) v /= sw;
  }
  const std::size_t M = u.size();
  std::vector<double> lp(M);
  std::vector<std::pair<double, double>> diff(M);
  double er = 0.0, efr = 0.0, er2 = 0.0, ici = 0.0;
  for (std::size_t g = 0; g < M; ++g) {
    lp[g] = (u[g] - alpha) / beta;
    const double r = marker_expit(lp[g]), d = std::fabs(obs[g] - r);
    er += w[g] * r; efr += w[g] * obs[g] * r; er2 += w[g] * r * r; ici += w[g] * d;
    diff[g] = std::make_pair(d, w[g]);
  }
  std::sort(diff.begin(), diff.end());
  const double brier = pi - 2.0 * efr + er2, null = pi * (1.0 - pi);
  double ca = nan, cb = nan;
  if (!marker_recalibration(lp, obs, w, ca, cb)) { ca = nan; cb = nan; }
  out[0] = pi; out[1] = auc; out[2] = cind; out[3] = brier; out[4] = null; out[5] = null > 0.0 ? 1.0 - brier / null : nan;
  out[6] = er > 0.0 ? pi / er : nan; out[7] = ici; out[8] = marker_quantile(diff, 0.5); out[9] = marker_quantile(diff, 0.9);
  out[10] = ca; out[11] = cb;
  for (std::size_t c = 0; c < ncurve; ++c) {
    const double x = alpha + beta * marker_logit(p_curve[c]);
    const double pad = 3.0 * sigma + 1e-9;
    if (!(x >= zs.front() - pad && x <= zs.back() + pad)) { curve[c] = nan; continue; }
    if (sigma == 0.0) { curve[c] = marker_expit(x); continue; }
    double best = -std::numeric_limits<double>::infinity();
    for (std::size_t q = 0; q < N; ++q) { const double v = (x - zs[q]) / sigma; best = std::max(best, -0.5 * v * v); }
    double d = 0.0, num = 0.0;
    for (std::size_t q = 0; q < N; ++q) {
      const double v = (x - zs[q]) / sigma, k = std::exp(-0.5 * v * v - best);
      d += k; num += k * fs[q];
    }
    curve[c] = num / d;
  }
  for (std::size_t l = 0; l < nthr; ++l) {
    const double p = thr[l], odds = p / (1.0 - p);
    double tp = 0.0, fp = 0.0;
    if (p > 0.0) {
      const double x = alpha + beta * marker_logit(p);
      for (std::size_t i = 0; i < N; ++i) {
        const double s = sigma == 0.0 ? (z[i] >= x ? 1.0 : 0.0) : marker_pnorm((z[i] - x) / sigma);
        tp += Ft[i] * s; fp += (1.0 - Ft[i]) * s;
      }
      tp /= dN; fp /= dN;
    } else { tp = pi; fp = 1.0 - pi; }
    nb[l] = tp - odds * fp;
    nb_all[l] = pi - odds * (1.0 - pi);
  }
}

}  // namespace sim
}  // namespace survcore
