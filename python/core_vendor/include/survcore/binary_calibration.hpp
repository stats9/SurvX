// survcore: calibration of predicted probabilities of a binary outcome (assess(outcome = ) in R and Python).
//
//   Steyerberg EW, Borsboom GJJM, van Houwelingen HC, Eijkemans MJC, Habbema JDF (2004) Stat Med 23:2567-2586 -- the calibration
//     slope is the coefficient of the linear predictor (the logit of the predicted probability) in a logistic model for the outcome
//     (sec. on the measures of performance, after Cox 1958); calibration in the large is the intercept of the logistic model in which
//     that linear predictor is an offset (their updating method 2).
//   Austin PC, Harrell FE, van Klaveren D (2020) Stat Med 39:2714-2742, sec. 2 -- smooth calibration curve of a binary outcome by a
//     flexible non-linear model, and ICI, E50, E90. The model is the logistic model with a restricted cubic spline of the logit of the
//     predicted probability; the number (3) and the places (10th, 50th, 90th percentiles) of the knots are those of the curve for
//     survival outcomes in assess.hpp, so that the two curves differ only in the model of the outcome.
//   Agresti (2013), Categorical Data Analysis, 3rd ed., sec. 4.6 and 5.5 -- maximum likelihood of the logistic model, its information
//     matrix as the variance of the coefficients.
//   Liang & Zeger (1986) Biometrika 73:13-22 -- the robust variance, with the scores summed within clusters. It is used with clusters and
//     with case weights (each subject its own cluster); for case weights this is an extension (project rule 10(c)), as in assess.hpp.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>
#include "survcore/adjust.hpp"
#include "survcore/assess.hpp"

namespace survcore {

struct BinaryCalibration {
  double ici = std::nan(""), e50 = std::nan(""), e90 = std::nan("");
  double slope = std::nan(""), slope_se = std::nan("");
  double large = std::nan(""), large_se = std::nan("");          // calibration in the large
  bool curve = false;                                             // the smooth curve could be fitted
};

namespace binary_detail {
// the logit of a probability clamped to [1e-10, 1 - 1e-10], as in smooth_calibration()
inline double logit(double p) {
  const double r = std::fmin(std::fmax(p, 1e-10), 1.0 - 1e-10);
  return std::log(r) - std::log1p(-r);
}
inline double expit(double v) { const double u = std::exp(-std::fabs(v)); return v > 0.0 ? 1.0 / (1.0 + u) : u / (1.0 + u); }

// sum over the clusters (null: over the subjects) of the squared influence values
inline double sum_squares(const std::vector<double>& psi, const int* cluster) {
  double s = 0.0;
  if (!cluster) { for (double v : psi) s += v * v; return s; }
  std::vector<double> g(static_cast<std::size_t>(*std::max_element(cluster, cluster + psi.size())) + 1, 0.0);
  for (std::size_t i = 0; i < psi.size(); ++i) g[static_cast<std::size_t>(cluster[i])] += psi[i];
  for (double v : g) s += v * v;
  return s;
}
}  // namespace binary_detail

// y: 0 or 1; cw (null: 1) case weights; cluster (null: none) codes from 0. observed (n): the value of the smooth curve at the prediction of
// every subject; grid, grid_obs: the curve at other predicted probabilities. The curve needs three distinct knots, three cases and three
// controls; the slope needs predictions that vary and that do not separate the cases from the controls (its estimate is then infinite).
inline BinaryCalibration binary_calibration(std::size_t n, const int* y, const double* pred, const double* cw, const int* cluster,
                                            std::vector<double>* observed = nullptr, const std::vector<double>* grid = nullptr,
                                            std::vector<double>* grid_obs = nullptr) {
  using namespace binary_detail;
  BinaryCalibration out;
  if (observed) observed->assign(n, std::nan(""));
  if (grid && grid_obs) grid_obs->assign(grid->size(), std::nan(""));
  auto w = [&](std::size_t i) { return cw ? cw[i] : 1.0; };
  std::vector<double> x(n);
  std::size_t cases = 0, controls = 0;
  double lo1 = INFINITY, hi1 = -INFINITY, lo0 = INFINITY, hi0 = -INFINITY;
  for (std::size_t i = 0; i < n; ++i) {
    x[i] = logit(pred[i]);
    if (!(w(i) > 0.0)) continue;
    if (y[i]) { ++cases; lo1 = std::fmin(lo1, x[i]); hi1 = std::fmax(hi1, x[i]); }
    else { ++controls; lo0 = std::fmin(lo0, x[i]); hi0 = std::fmax(hi0, x[i]); }
  }
  if (!cases || !controls) return out;

  // calibration in the large: sum_i w_i {y_i - expit(a + x_i)} = 0; the left side falls in a, so the root is bracketed (Newton steps, bisection when
  // one leaves the bracket)
  {
    double lo = -60.0, hi = 60.0, a = 0.0;
    for (int it = 0; it < 200; ++it) {
      double f = 0.0, d = 0.0;
      for (std::size_t i = 0; i < n; ++i) { const double p = expit(a + x[i]); f += w(i) * ((y[i] ? 1.0 : 0.0) - p); d += w(i) * p * (1.0 - p); }
      if (f > 0.0) lo = a; else hi = a;
      double b = d > 0.0 ? a + f / d : NAN;
      if (!(b > lo && b < hi)) b = 0.5 * (lo + hi);
      const double move = std::fabs(b - a);
      a = b;
      if (move <= 1e-12 * (1.0 + std::fabs(a))) break;
    }
    double info = 0.0;
    std::vector<double> psi(n);
    for (std::size_t i = 0; i < n; ++i) { const double p = expit(a + x[i]); info += w(i) * p * (1.0 - p); psi[i] = w(i) * ((y[i] ? 1.0 : 0.0) - p); }
    if (info > 0.0) {
      out.large = a;
      out.large_se = (cw || cluster) ? std::sqrt(sum_squares(psi, cluster)) / info : std::sqrt(1.0 / info);
    }
  }

  std::vector<double> P, b;
  int iterations = 0;
  // the slope; one covariate separates the outcome exactly when the ranges of the cases and of the controls do not overlap
  if (lo1 < hi0 && lo0 < hi1) {
    std::vector<double> X(2 * n);
    for (std::size_t i = 0; i < n; ++i) { X[2 * i] = 1.0; X[2 * i + 1] = x[i]; }
    mlogit_fit(n, 2, 2, X.data(), y, P, iterations, cw, &b);
    double s = 0.0, m = 0.0, v = 0.0;                             // information of the slope after the intercept: the weighted variance of x
    for (std::size_t i = 0; i < n; ++i) { const double h = w(i) * P[2 * i] * P[2 * i + 1]; s += h; m += h * x[i]; }
    if (s > 0.0) {
      m /= s;
      std::vector<double> psi(n);
      for (std::size_t i = 0; i < n; ++i) {
        v += w(i) * P[2 * i] * P[2 * i + 1] * (x[i] - m) * (x[i] - m);
        psi[i] = w(i) * ((y[i] ? 1.0 : 0.0) - P[2 * i + 1]) * (x[i] - m);
      }
      if (v > 0.0 && std::isfinite(b[1])) {
        out.slope = b[1];
        out.slope_se = (cw || cluster) ? std::sqrt(sum_squares(psi, cluster)) / v : std::sqrt(1.0 / v);
      }
    }
  }

  // the smooth curve
  if (cases < 3 || controls < 3) return out;
  double k1, k2, k3;
  std::vector<double> uw;
  if (!cw) {
    std::vector<double> xs(x);
    std::sort(xs.begin(), xs.end());
    k1 = quantile7_sorted(xs, 0.1); k2 = quantile7_sorted(xs, 0.5); k3 = quantile7_sorted(xs, 0.9);
  } else {
    uw.assign(cw, cw + n);
    k1 = assess_detail::wquantile7(x, uw, 0.1); k2 = assess_detail::wquantile7(x, uw, 0.5); k3 = assess_detail::wquantile7(x, uw, 0.9);
  }
  if (!(k1 < k2 && k2 < k3)) return out;
  const NaturalSpline ns = ns_setup(std::vector<double>{k2}, k1, k3);
  std::vector<double> X(3 * n);
  for (std::size_t i = 0; i < n; ++i) {
    const std::vector<double> r = ns_row(ns, x[i]);
    X[3 * i] = 1.0; X[3 * i + 1] = r[0]; X[3 * i + 2] = r[1];
  }
  mlogit_fit(n, 3, 2, X.data(), y, P, iterations, cw, &b);
  for (double v : b) if (!std::isfinite(v)) return out;
  std::vector<double> d(n);
  double s = 0.0, sw = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double o = P[2 * i + 1];
    if (observed) (*observed)[i] = o;
    d[i] = std::fabs(o - pred[i]);
    s += w(i) * d[i]; sw += w(i);
  }
  if (grid && grid_obs)
    for (std::size_t g = 0; g < grid->size(); ++g) {
      const std::vector<double> r = ns_row(ns, logit((*grid)[g]));
      (*grid_obs)[g] = expit(b[0] + r[0] * b[1] + r[1] * b[2]);
    }
  out.ici = s / sw;
  if (!cw) { std::sort(d.begin(), d.end()); out.e50 = quantile7_sorted(d, 0.5); out.e90 = quantile7_sorted(d, 0.9); }
  else { out.e50 = assess_detail::wquantile7(d, uw, 0.5); out.e90 = assess_detail::wquantile7(d, uw, 0.9); }
  out.curve = true;
  return out;
}

}  // namespace survcore
