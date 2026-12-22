// survcore: the numerical parts of the base and stats functions that formulas may call (ADR-010):
// cut() (the breaks of a number of intervals and .bincode), scale() and poly(); round(x, digits), floor, ceiling, pmin and pmax
// are elementwise codes in toolkit.hpp.
// Written from R's own algorithms (cut.default and .bincode, scale.default, poly) so that the
// front ends give R's numbers; sums and means use long double as R does.
#ifndef SURVCORE_FORMULAFN_HPP
#define SURVCORE_FORMULAFN_HPP

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <vector>

#include "toolkit.hpp"

namespace survcore {

// ---- cut(): breaks for a number of intervals, and .bincode -------------------------------------------------------------
// seq.int(from, to, length.out = nb): the ends exactly, the others from + i * by
// Ported from R (GPL >= 2; (C) The R Core Team, Robert Gentleman and Ross Ihaka; see inst/COPYRIGHTS of the R package): cut_breaks
// (cut.default, src/library/base/R/cut.R) and bincode (.bincode, src/main/util.c).
// Independent implementations with the definitions of R, so that the values agree: r_scale (scale.default), poly_fit and
// poly_predict (poly, predict.poly; three-term recurrence of orthogonal polynomials, Kennedy & Gentle (1980), Statistical Computing,
// sec. 8.7).
inline void r_seq_len(double from, double to, int nb, double* out) {
  out[0] = from; out[nb - 1] = to;
  const double by = (to - from) / static_cast<double>(nb - 1);
  for (int i = 1; i < nb - 1; ++i) out[i] = from + static_cast<double>(i) * by;
}
// 0 ok, -2 'from' not finite, -3 'to' not finite (R's seq.int errors)
inline int cut_breaks(std::size_t n, const double* x, int nb, double* out) {
  double lo = HUGE_VAL, hi = -HUGE_VAL;
  for (std::size_t i = 0; i < n; ++i) {
    if (std::isnan(x[i])) continue;
    if (x[i] < lo) lo = x[i];
    if (x[i] > hi) hi = x[i];
  }
  double dx = hi - lo;
  if (dx == 0.0) {
    dx = (lo != 0.0) ? std::fabs(lo) : 1.0;
    lo -= dx / 1000.0; hi += dx / 1000.0;
    if (!std::isfinite(lo)) return -2;
    if (!std::isfinite(hi)) return -3;
    r_seq_len(lo, hi, nb, out);
    return 0;
  }
  if (!std::isfinite(lo)) return -2;
  if (!std::isfinite(hi)) return -3;
  r_seq_len(lo, hi, nb, out);
  out[0] = lo - dx / 1000.0;
  out[nb - 1] = hi + dx / 1000.0;
  return 0;
}
// .bincode: the 0-based interval of every x, -1 outside the breaks or for NaN
inline void bincode(std::size_t n, const double* x, int nb, const double* b, bool right, bool lowest, int* out) {
  const bool lft = !right;
  for (std::size_t i = 0; i < n; ++i) {
    out[i] = -1;
    if (std::isnan(x[i])) continue;
    int lo = 0, hi = nb - 1;
    if (x[i] < b[lo] || b[hi] < x[i] || (x[i] == b[lft ? hi : lo] && !lowest)) continue;
    while (hi - lo >= 2) {
      const int mid = (hi + lo) / 2;
      if (x[i] > b[mid] || (lft && x[i] == b[mid])) lo = mid; else hi = mid;
    }
    out[i] = lo;
  }
}

// ---- scale.default on an n x p matrix (row-major): mode 0 none, 1 computed, 2 given ----------------------------------------
inline void r_scale(std::size_t n, std::size_t p, const double* x, int cmode, const double* cin, int smode, const double* sin_,
                    double* out, double* cout_, double* sout) {
  std::copy(x, x + n * p, out);
  if (cmode != 0) {
    for (std::size_t j = 0; j < p; ++j) {
      const double c = (cmode == 1) ? r_colmean(n, x + j, p, true) : cin[j];
      cout_[j] = c;
      for (std::size_t i = 0; i < n; ++i) out[i * p + j] = out[i * p + j] - c;
    }
  }
  if (smode != 0) {
    for (std::size_t j = 0; j < p; ++j) {
      double s;
      if (smode == 1) {                                        // sqrt(sum(v^2) / max(1, length(v) - 1)), v without NaN
        long double ss = 0.0L; std::size_t k = 0;
        for (std::size_t i = 0; i < n; ++i) {
          const double v = out[i * p + j];
          if (std::isnan(v)) continue;
          ss += static_cast<long double>(v * v); ++k;
        }
        s = std::sqrt(static_cast<double>(ss) / std::max(1.0, static_cast<double>(k) - 1.0));
      } else {
        s = sin_[j];
      }
      sout[j] = s;
      for (std::size_t i = 0; i < n; ++i) out[i * p + j] = out[i * p + j] / s;
    }
  }
}

// ---- poly(x, degree) of R: orthogonal polynomials -----------------------------------------------------------------------
// The columns 1..degree of the orthogonalised (x - mean)^0..degree, scaled to unit length (out: n x degree, row-major);
// alpha (degree) and norm2 (degree + 2, the first entry 1) are the coefficients poly() stores for prediction.
// R takes them from a QR decomposition; the column j of Q diag(R) is the part of (x - mean)^j orthogonal to the lower powers,
// which does not depend on the algorithm, so it is computed by Gram-Schmidt with one reorthogonalisation.
// 0 ok, -2 a missing value, -3 degree not below the number of distinct values or columns dependent (R's QR rank test, tol 1e-7),
// -4 a non-finite value
inline int poly_fit(std::size_t n, const double* x, int degree, double* out, double* alpha, double* norm2) {
  for (std::size_t i = 0; i < n; ++i) if (std::isnan(x[i])) return -2;
  for (std::size_t i = 0; i < n; ++i) if (!std::isfinite(x[i])) return -4;
  {
    std::vector<double> s(x, x + n);
    std::sort(s.begin(), s.end());
    const std::size_t u = static_cast<std::size_t>(std::unique(s.begin(), s.end()) - s.begin());
    if (static_cast<std::size_t>(degree) >= u) return -3;
  }
  const std::vector<double> xv(x, x + n);
  const double xbar = r_mean_of(xv);
  std::vector<double> xc(n);
  for (std::size_t i = 0; i < n; ++i) xc[i] = x[i] - xbar;
  const std::size_t q = static_cast<std::size_t>(degree) + 1;
  std::vector<std::vector<double>> Z(q, std::vector<double>(n));
  std::vector<long double> zz(q, 0.0L);
  for (std::size_t k = 0; k < q; ++k) {
    std::vector<double> v(n);
    for (std::size_t i = 0; i < n; ++i) v[i] = r_pow(xc[i], static_cast<double>(k));
    long double nrm0 = 0.0L;
    for (std::size_t i = 0; i < n; ++i) nrm0 += static_cast<long double>(v[i]) * v[i];
    for (int pass = 0; pass < 2; ++pass) {
      for (std::size_t j = 0; j < k; ++j) {
        long double d = 0.0L;
        for (std::size_t i = 0; i < n; ++i) d += static_cast<long double>(Z[j][i]) * v[i];
        const long double c = d / zz[j];
        for (std::size_t i = 0; i < n; ++i) v[i] = static_cast<double>(v[i] - c * Z[j][i]);
      }
    }
    long double nrm = 0.0L;
    for (std::size_t i = 0; i < n; ++i) nrm += static_cast<long double>(v[i]) * v[i];
    if (k > 0 && !(std::sqrt(nrm) >= 1e-7L * std::sqrt(nrm0))) return -3;
    Z[k] = v; zz[k] = nrm;
  }
  // colSums(Z^2) and the three-term coefficients, as R computes them
  std::vector<double> n2(q);
  for (std::size_t k = 0; k < q; ++k) {
    long double s = 0.0L;
    for (std::size_t i = 0; i < n; ++i) s += static_cast<long double>(Z[k][i] * Z[k][i]);
    n2[k] = static_cast<double>(s);
  }
  for (std::size_t k = 0; k < static_cast<std::size_t>(degree); ++k) {
    long double s = 0.0L;
    for (std::size_t i = 0; i < n; ++i) s += static_cast<long double>(xc[i] * (Z[k][i] * Z[k][i]));
    alpha[k] = static_cast<double>(s) / n2[k] + xbar;
  }
  norm2[0] = 1.0;
  for (std::size_t k = 0; k < q; ++k) norm2[k + 1] = n2[k];
  for (std::size_t k = 1; k < q; ++k) {
    const double r = std::sqrt(n2[k]);
    for (std::size_t i = 0; i < n; ++i) out[i * static_cast<std::size_t>(degree) + (k - 1)] = Z[k][i] / r;
  }
  return 0;
}
// poly(x, degree, coefs = list(alpha, norm2)): the recurrence on new values (a missing value gives a row of NaN, as in R 4.6);
// 0 ok, -1 invalid coefficients
inline int poly_predict(std::size_t n, const double* x, int degree, const double* alpha, const double* norm2, double* out) {
  for (int k = 0; k < degree + 2; ++k) if (!(norm2[k] > 0.0) || !std::isfinite(norm2[k])) return -1;
  for (int k = 0; k < degree; ++k) if (!std::isfinite(alpha[k])) return -1;
  const std::size_t q = static_cast<std::size_t>(degree) + 1, d = static_cast<std::size_t>(degree);
  std::vector<double> Z(q);
  for (std::size_t i = 0; i < n; ++i) {
    Z[0] = 1.0;
    Z[1] = x[i] - alpha[0];
    for (std::size_t c = 2; c < q; ++c) Z[c] = (x[i] - alpha[c - 1]) * Z[c - 1] - (norm2[c] / norm2[c - 1]) * Z[c - 2];
    for (std::size_t c = 1; c < q; ++c) out[i * d + (c - 1)] = Z[c] / std::sqrt(norm2[c + 1]);
  }
  return 0;
}

}  // namespace survcore

#endif  // SURVCORE_FORMULAFN_HPP
