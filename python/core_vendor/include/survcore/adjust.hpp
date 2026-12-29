// survcore: the numerical parts of adjusted risks (adjusted_risk() in R): a multinomial logistic
// model of the treatment, stabilised inverse probability weights with optional trimming, balance
// (standardised mean differences) and weight diagnostics, the weighted Aalen-Johansen estimator,
// bootstrap summaries, and the seeded resampling used by every bootstrap of the package.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>

#include "compare.hpp"
#include "exp_nonpos.hpp"
#include "linalg.hpp"
#include "scaling.hpp"
#include "sorting.hpp"
#include "summaries.hpp"

namespace survcore {

// ---------------------------------------------------------------------------------------------
// multinomial logistic regression of a (codes 0..K-1, level 0 the reference) on X (n x p,
// row-major, with its intercept column) by Newton-Raphson with step halving; returns the n x K
// fitted probabilities (row-major). Iterations as in the R implementation it replaces: at most 100,
// ridge 1e-8 on the information, a step is halved until the log-likelihood does not decrease by
// more than 1e-10 (or the step is below 1e-8 of a full step), stop when the change of the
// log-likelihood is below 1e-10 (|l| + 1).
// ---------------------------------------------------------------------------------------------
// Source: baseline-category (multinomial) logit model, Agresti (2013), Categorical Data Analysis, 3rd ed., sec. 8.1;
// fitted by Newton-Raphson on the log-likelihood (ibid., sec. 4.6.1); step halving as in the R code it replaces.
inline void mlogit_probs(std::size_t n, std::size_t p, std::size_t K, const double* X, const std::vector<double>& b,
                         std::vector<double>& P) {
  P.resize(n * K);
  if (K == 2) {                                      // one exponential for each subject, never of a positive number
    for (std::size_t i = 0; i < n; ++i) {
      const double* x = X + i * p;
      double v = 0.0;
      for (std::size_t r = 0; r < p; ++r) v += x[r] * b[r];
      const double u = exp_nonpos(-std::fabs(v)), big = 1.0 / (1.0 + u), small = u / (1.0 + u);
      P[2 * i] = v > 0.0 ? small : big;
      P[2 * i + 1] = v > 0.0 ? big : small;
    }
    return;
  }
  std::vector<double> e(K);
  for (std::size_t i = 0; i < n; ++i) {
    const double* x = X + i * p;
    e[0] = 0.0;
    for (std::size_t k = 1; k < K; ++k) {
      double v = 0.0;
      for (std::size_t r = 0; r < p; ++r) v += x[r] * b[(k - 1) * p + r];
      e[k] = v;
    }
    const double mx = *std::max_element(e.begin(), e.end());
    double sum = 0.0;
    for (std::size_t k = 0; k < K; ++k) { e[k] = std::exp(e[k] - mx); sum += e[k]; }
    for (std::size_t k = 0; k < K; ++k) P[i * K + k] = e[k] / sum;
  }
}

// cw: case weights (null: one for every subject); the weighted log-likelihood sum_i cw_i log P(A_i | x_i) is the likelihood of the data in which
// subject i is repeated cw_i times (extension of the unweighted model of the source above, project rule 10(c)).
inline double mlogit_ll(std::size_t n, std::size_t K, const int* a, const std::vector<double>& P, const double* cw = nullptr) {
  double ll = 0.0;
  if (!cw) {                                         // logarithms of products of many probabilities
    double prod = 1.0;
    for (std::size_t i = 0; i < n; ++i) {
      const double v = P[i * K + static_cast<std::size_t>(a[i])];
      if (v < 1e-100) { ll += std::log(std::fmax(v, 1e-300)); continue; }
      prod *= v;
      if (prod < 1e-100) { ll += std::log(prod); prod = 1.0; }
    }
    return ll + std::log(prod);
  }
  // weights 1 .. 15 (bootstrap counts): one product of probabilities for each weight, so that few logarithms are needed
  double prod[16];
  std::fill(prod, prod + 16, 1.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double c = cw[i], v = P[i * K + static_cast<std::size_t>(a[i])];
    if (c == 0.0) continue;
    const int m = c < 16.0 ? static_cast<int>(c) : 0;
    if (static_cast<double>(m) != c || v < 1e-100) { ll += c * std::log(std::fmax(v, 1e-300)); continue; }
    prod[m] *= v;
    if (prod[m] < 1e-100) { ll += c * std::log(prod[m]); prod[m] = 1.0; }
  }
  for (int m = 1; m < 16; ++m) ll += m * std::log(prod[m]);
  return ll;
}

// bout (optional): the fitted coefficients, (K - 1) blocks of p (bookkeeping; used by separable.hpp to predict on other rows).
// The columns are first brought to a common scale and origin (condition_design(), scaling.hpp; an exact reparametrisation): on the given
// scale the ridge would hold back the coefficient of a covariate with very small values, and very large values or a distant origin would
// lose the information in rounding, both without any sign of it.
// mlogit_newton(): the iterations on a conditioned design X. start (optional, on the scale of X): used in place of 0 when its log-likelihood is
// higher than that of 0; the likelihood is concave, so that the starting value changes the number of iterations only. When the
// information is not positive definite at a start, the fit begins again from 0.
inline void mlogit_newton(std::size_t n, std::size_t p, std::size_t K, const double* X, const int* a, std::vector<double>& P,
                          int& iterations, const double* cw, std::vector<double>& b, const double* start = nullptr) {
  const std::size_t q = p * (K - 1);
  std::vector<double> bn(q), g(q), info(q * q);
  double unit = 1.0;                                 // mean case weight, at most 1: ridge and tolerances follow the scale of small weights
  if (cw) { unit = 0.0; for (std::size_t i = 0; i < n; ++i) unit += cw[i] / static_cast<double>(n); unit = unit > 0.0 ? std::fmin(unit, 1.0) : 1.0; }
  b.assign(q, 0.0);
  mlogit_probs(n, p, K, X, b, P);
  double l0 = mlogit_ll(n, K, a, P, cw), ln = l0;
  std::vector<double> Pn;
  bool begun = false;
  if (start) {
    bool ok = true;
    for (std::size_t r = 0; r < q; ++r) { bn[r] = start[r]; ok = ok && std::isfinite(bn[r]); }
    if (ok) {
      mlogit_probs(n, p, K, X, bn, Pn);
      ln = mlogit_ll(n, K, a, Pn, cw);
      if (std::isfinite(ln) && ln > l0) { b = bn; P.swap(Pn); l0 = ln; begun = true; }
    }
  }
  iterations = 0;
  for (int it = 0; it < 100; ++it) {
    iterations = it + 1;
    std::fill(g.begin(), g.end(), 0.0);
    Mat H(q);
    std::fill(info.begin(), info.end(), 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const double* x = X + i * p;
      const double ci = cw ? cw[i] : 1.0;
      if (ci == 0.0) continue;
      for (std::size_t j = 1; j < K; ++j) {
        const double y = static_cast<std::size_t>(a[i]) == j ? 1.0 : 0.0;
        const double rj = ci * (y - P[i * K + j]);
        for (std::size_t r = 0; r < p; ++r) g[(j - 1) * p + r] += x[r] * rj;
        for (std::size_t k = j; k < K; ++k) {        // the upper triangle; the information is symmetric
          const double w = ci * P[i * K + j] * ((j == k ? 1.0 : 0.0) - P[i * K + k]);
          if (w == 0.0) continue;
          for (std::size_t r = 0; r < p; ++r) {
            const double xw = x[r] * w;
            double* h = info.data() + ((j - 1) * p + r) * q + (k - 1) * p;
            for (std::size_t u = j == k ? r : 0; u < p; ++u) h[u] += xw * x[u];
          }
        }
      }
    }
    for (std::size_t r = 0; r < q; ++r)
      for (std::size_t u = r; u < q; ++u) H(r, u) = H(u, r) = info[r * q + u];
    for (std::size_t r = 0; r < q; ++r) H(r, r) += 1e-8 * unit;
    std::vector<double> step = g;
    if (!cholesky(H)) {                            // the information is not positive definite: stop
      if (begun) { mlogit_newton(n, p, K, X, a, P, iterations, cw, b); return; }
      break;
    }
    chol_solve(H, step);
    double s = 1.0;
    for (;;) {
      for (std::size_t r = 0; r < q; ++r) bn[r] = b[r] + step[r] * s;
      mlogit_probs(n, p, K, X, bn, Pn);
      ln = mlogit_ll(n, K, a, Pn, cw);
      if (std::isfinite(ln) && ln >= l0 - 1e-10 * unit) break;
      s /= 2.0;
      if (s < 1e-8) break;
    }
    b = bn; P.swap(Pn);
    if (std::fabs(ln - l0) < 1e-10 * (std::fabs(l0) + unit)) break;
    l0 = ln;
  }
}

inline int mlogit_fit(std::size_t n, std::size_t p, std::size_t K, const double* X0, const int* a, std::vector<double>& P,
                      int& iterations, const double* cw = nullptr, std::vector<double>* bout = nullptr) {
  const DesignScale cs = condition_design(n, p, X0);
  std::vector<double> b;
  mlogit_newton(n, p, K, cs.data(X0), a, P, iterations, cw, b);
  for (std::size_t j = 0; j + 1 < K; ++j) design_from_scaled(cs, b.data() + j * p);
  if (bout) *bout = b;
  return 0;
}

// stabilised weights P(A = a) / P(A = a | x), trimmed to the [trim, 1 - trim] quantiles (type 7)
// Source: stabilised inverse probability of treatment weights, Robins, Hernan & Brumback (2000), Epidemiology 11:550-560,
// sec. "Stabilized weights"; trimming at quantiles, Cole & Hernan (2008), Am J Epidemiol 168:656-664, section "Weight truncation
// as a means to trade off bias and variance" and Table 4 (weights set to the lower and upper percentiles); quantile type 7 of
// Hyndman & Fan (1996), Am Stat 50:361-365 (R stats/R/quantile.R).
// cw: case weights (null: none); the marginal P(A = a) is then the weighted proportion (extension: the weights of the data in which
// subject i is repeated cw_i times; the trimming quantiles are then those of the stabilised weights of the subjects, not weighted).
inline void ipw_weights(std::size_t n, std::size_t K, const double* P, const int* a, double trim, std::vector<double>& w,
                        const double* cw = nullptr) {
  std::vector<double> marg(K, 0.0);
  double tot = 0.0;
  for (std::size_t i = 0; i < n; ++i) { const double c = cw ? cw[i] : 1.0; marg[static_cast<std::size_t>(a[i])] += c; tot += c; }
  for (double& m : marg) m /= tot;
  w.assign(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) w[i] = marg[static_cast<std::size_t>(a[i])] / P[i * K + static_cast<std::size_t>(a[i])];
  if (trim > 0.0) {
    std::vector<double> s;
    for (double v : w) if (!std::isnan(v)) s.push_back(v);
    std::sort(s.begin(), s.end());
    const double lo = quantile7_sorted(s, trim), hi = quantile7_sorted(s, 1.0 - trim);
    for (double& v : w) v = std::fmin(std::fmax(v, lo), hi);
  }
}

// The distinct event times et and, for every subject, the number hi of them up to its time, from one sort. The event of a subject is at et[hi - 1].
inline void event_positions(std::size_t n, const double* time, const int* status, std::vector<double>& et, std::vector<std::size_t>& hi) {
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  stable_order(ord, time);
  et.clear();
  hi.resize(n);
  for (std::size_t i = 0; i < n;) {
    const double u = time[ord[i]];
    bool event = false;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == u; ++j) event = event || status[ord[j]] > 0;
    if (event) et.push_back(u);
    for (; i < j; ++i) hi[ord[i]] = et.size();
  }
}

// ---------------------------------------------------------------------------------------------
// weighted Aalen-Johansen estimate of the cumulative incidence of cause k at times tt (one event
// type: 1 - weighted Kaplan-Meier); risk set {entry < s <= time} (entry may be null)
// ---------------------------------------------------------------------------------------------
// Source: Aalen & Johansen (1978), Scand J Stat 5:141-150, with case weights in the counts and risk sets as the IPTW-adjusted
// Kaplan-Meier of Xie & Liu (2005), Stat Med 24:3089-3110, sec. 2, eq. (1); several causes: the weighted Aalen-Johansen estimator.
inline void weighted_cif(std::size_t n, const double* time, const int* status, const double* entry, const double* w, int k,
                         std::size_t nt, const double* tt, double* out) {
  std::vector<double> et;
  std::vector<std::size_t> upto;
  event_positions(n, time, status, et, upto);
  if (et.empty()) { for (std::size_t j = 0; j < nt; ++j) out[j] = 0.0; return; }
  const std::size_t m = et.size();
  std::vector<double> Y(m, 0.0), dall(m, 0.0), dk(m, 0.0), left(entry ? m : 0, 0.0);
  std::vector<long> at(m, 0);                      // number at risk: tells an empty risk set from a rounding residue
  for (std::size_t i = 0; i < n; ++i) {
    // at risk at every event time s with entry < s <= time
    const std::size_t hi = upto[i];
    const std::size_t lo = entry ? static_cast<std::size_t>(std::upper_bound(et.begin(), et.end(), entry[i]) - et.begin()) : 0;
    if (hi > lo) {                                 // summed from the last event time down afterwards: O(n log n) in all
      Y[hi - 1] += w[i]; ++at[hi - 1];
      if (lo > 0) { left[lo - 1] += w[i]; --at[lo - 1]; }
    }
    if (status[i] > 0) {
      const std::size_t j = hi - 1;
      dall[j] += w[i];
      if (status[i] == k) dk[j] += w[i];
    }
  }
  double in = 0.0, out_of = 0.0;
  long count = 0;
  for (std::size_t j = m; j-- > 0;) {
    in += Y[j]; count += at[j];
    if (entry) out_of += left[j];
    Y[j] = count > 0 ? in - out_of : 0.0;
  }
  std::vector<double> F(m);
  double S = 1.0, Fc = 0.0;
  for (std::size_t j = 0; j < m; ++j) {
    const bool ok = Y[j] > 0.0;
    const double ha = ok ? dall[j] / Y[j] : 0.0, hk = ok ? dk[j] / Y[j] : 0.0;
    Fc += S * hk;
    S *= 1.0 - ha;
    F[j] = Fc;
  }
  for (std::size_t j = 0; j < nt; ++j) out[j] = step_at(et.data(), F.data(), m, tt[j], 0.0);
}

// ---------------------------------------------------------------------------------------------
// bootstrap summaries of a column of draws: standard deviation (n - 1) and the type-7 quantiles
// a, 1 - a. finite_only: non-finite draws are dropped from both; otherwise a non-finite draw
// makes the standard deviation NaN and is dropped from the quantiles only (NA values).
// ---------------------------------------------------------------------------------------------
// Source: bootstrap standard error and percentile interval, Efron & Tibshirani (1993), An Introduction to the Bootstrap,
// eq. (6.6) and ch. 13; quantile type 7 (Hyndman & Fan 1996).
inline void boot_column(std::size_t nb, const double* v, std::size_t stride, bool finite_only, double a, double& sd,
                        double& lo, double& hi) {
  std::vector<double> x, q;
  bool any_nan = false;
  for (std::size_t b = 0; b < nb; ++b) {
    const double y = v[b * stride];
    if (finite_only) { if (std::isfinite(y)) x.push_back(y); continue; }
    if (std::isnan(y)) any_nan = true;
    x.push_back(y);
  }
  for (double y : x) if (!std::isnan(y)) q.push_back(y);
  sd = kNaN;
  if (!any_nan && x.size() >= 2) {
    double m = 0.0;
    for (double y : x) m += y;
    m /= static_cast<double>(x.size());
    double ss = 0.0;
    for (double y : x) ss += (y - m) * (y - m);
    sd = std::sqrt(ss / static_cast<double>(x.size() - 1));
  }
  std::sort(q.begin(), q.end());
  lo = quantile7_sorted(q, a);
  hi = quantile7_sorted(q, 1.0 - a);
}

// ---------------------------------------------------------------------------------------------
// resampling and folds, from the index source of the core (compare.hpp: splitmix64 from the seed, or
// the generator of the front end); with R's generator row b is sample.int(n, n, replace = TRUE) - 1
// ---------------------------------------------------------------------------------------------
// B samples of size n drawn with replacement from 0..n-1 (row b of out)
// Source: nonparametric bootstrap, Efron (1979), Ann Stat 7:1-26 (resampling cases with replacement).
inline void resample_indices(std::uint64_t seed, std::size_t n, std::size_t B, int* out) {
  std::uint64_t s = seed;
  for (std::size_t b = 0; b < B; ++b)
    for (std::size_t i = 0; i < n; ++i) out[b * n + i] = static_cast<int>(draw_index(s, n));
}

// folds 1..folds balanced within strata, strata in order of first appearance; with R's generator the
// folds of stratum st are sample(rep_len(1:folds, m)), as x[strata == st] <- ... in R
inline void stratified_folds(std::size_t n, const int* strata, int folds, std::uint64_t seed, int* out) {
  std::uint64_t s = seed;
  std::vector<int> seen;
  for (std::size_t i = 0; i < n; ++i)
    if (std::find(seen.begin(), seen.end(), strata[i]) == seen.end()) seen.push_back(strata[i]);
  for (int st : seen) {
    std::vector<std::size_t> idx;
    for (std::size_t i = 0; i < n; ++i) if (strata[i] == st) idx.push_back(i);
    const std::vector<std::size_t> perm = random_permutation(s, idx.size());
    for (std::size_t q = 0; q < idx.size(); ++q) out[idx[q]] = static_cast<int>(perm[q] % static_cast<std::size_t>(folds)) + 1;
  }
}

}  // namespace survcore
