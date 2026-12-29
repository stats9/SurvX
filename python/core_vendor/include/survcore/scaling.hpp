// survcore: scaling of covariates for the fits, and detection of collinear covariates.
//
// Column scaling. A covariate on a very large or very small scale (income in rials, time in
// seconds) makes Newton-Raphson badly conditioned. Every fit therefore works with X / s, s a power
// of two chosen per column so that the root mean square of x / s lies in [1/16, 16]; columns already
// in that range keep s = 1. Because s is a power of two, x / s and the back-transformed coefficients
// b = b* / s and covariances V = V* / (s s') are exact: for data on a sensible scale nothing changes
// at all, and for the others the fit is that of the well-scaled problem.
//
// Collinearity. collinear_columns() finds covariates that are (numerically) linear combinations of
// the others and of the constant: Householder QR with column pivoting of the centred columns, each
// scaled to unit length, with tolerance 1e-7 (as lm()). The columns returned are the ones that come
// last in the pivot order, so that the earlier of two collinear columns is kept.
#ifndef SURVCORE_SCALING_HPP
#define SURVCORE_SCALING_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace survcore {

// A row x of the data is x = c + s * (x* R), x* the row of the fitted problem: s the powers of two, c the centres (empty: none) and R an
// upper triangular p x p matrix (empty: the identity). c and R are set by condition_columns() and orthogonal_columns() only.
struct ColumnScale {
  std::vector<double> s;          // scale of every column (powers of two; 1 for most)
  std::vector<double> X;          // the matrix of the fitted problem, row-major (empty when it is the given one)
  std::vector<double> c;          // centres
  std::vector<double> R;          // row-major, upper triangular
  bool any = false;
  const double* data(const double* X0) const { return any ? X.data() : X0; }
};

// the power of two that brings the root mean square of a column into [1/16, 16] (1 when it is there)
// Numerical conditioning only (power-of-two scaling is exact in floating point); no statistical source needed.
inline double column_scale(std::size_t n, std::size_t p, const double* X, std::size_t j) {
  long double ss = 0.0L;
  std::size_t k = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double v = X[i * p + j];
    if (std::isfinite(v)) { ss += static_cast<long double>(v) * v; ++k; }
  }
  if (k == 0) return 1.0;
  const double rms = std::sqrt(static_cast<double>(ss / static_cast<long double>(k)));
  if (!(rms > 0) || !std::isfinite(rms) || (rms >= 1.0 / 16 && rms <= 16)) return 1.0;
  int e = 0;
  std::frexp(rms, &e);                                    // rms = f 2^e, f in [0.5, 1)
  return std::ldexp(1.0, e);
}

inline ColumnScale scale_columns(std::size_t n, std::size_t p, const double* X) {
  ColumnScale cs;
  cs.s.assign(p, 1.0);
  if (!X) return cs;
  for (std::size_t j = 0; j < p; ++j) { cs.s[j] = column_scale(n, p, X, j); if (cs.s[j] != 1.0) cs.any = true; }
  if (!cs.any) return cs;
  cs.X.assign(X, X + n * p);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < p; ++j) cs.X[i * p + j] /= cs.s[j];
  return cs;
}

// Is some column nearly a linear combination of the columns before it? m: values taken from the columns (their means, or 0), v: their squared lengths after that.
inline bool nearly_collinear(std::size_t n, std::size_t p, const double* X, const std::vector<double>& m, const std::vector<double>& v, double keep) {
  // Does some column keep less than the share 'keep' of its length? Cholesky factor of the products of the centred columns over the rows
  // 0, step, 2 step, ...: the squared length left over a part of the rows is at most that over all rows, so that a column that keeps
  // enough on the part, relative to its length over all rows, keeps enough on all of them. All rows are used only when that fails.
  auto near = [&](std::size_t step) {
    std::vector<double> G(p * p, 0.0), L(p * p, 0.0), d(p);
    for (std::size_t i = 0; i < n; i += step) {
      const double* x = X + i * p;
      for (std::size_t j = 0; j < p; ++j) d[j] = x[j] - m[j];
      for (std::size_t j = 0; j < p; ++j) for (std::size_t k = 0; k <= j; ++k) G[j * p + k] += d[j] * d[k];
    }
    for (std::size_t j = 0; j < p; ++j) {
      const double g = G[j * p + j];
      double r = 1.0;                                    // squared length left after projection, relative to g
      for (std::size_t k = 0; k < j; ++k) {
        const double q = g * G[k * p + k];
        double t = q > 0.0 ? G[j * p + k] / std::sqrt(q) : 0.0;
        for (std::size_t l = 0; l < k; ++l) t -= L[j * p + l] * L[k * p + l];
        L[j * p + k] = L[k * p + k] > 0.0 ? t / L[k * p + k] : 0.0;
        r -= L[j * p + k] * L[j * p + k];
      }
      L[j * p + j] = r > 0.0 ? std::sqrt(r) : 0.0;
      if (v[j] > 0.0 && r * g < keep * keep * v[j]) return true;
    }
    return false;
  };
  const std::size_t step = std::max<std::size_t>(1, n / 1000);
  return near(step) && (step == 1 || near(1));
}

// Replaces the columns of cs.X by orthogonal ones and keeps the triangular matrix cs.R.
inline void gram_schmidt(std::size_t n, std::size_t p, ColumnScale& cs) {
  cs.R.assign(p * p, 0.0);
  std::vector<double> q(n * p), len(p, 0.0);              // column-major orthogonal columns
  for (std::size_t j = 0; j < p; ++j) {
    double* y = &q[j * n];
    for (std::size_t i = 0; i < n; ++i) y[i] = cs.X[i * p + j];
    for (int pass = 0; pass < 2; ++pass)
      for (std::size_t k = 0; k < j; ++k) {
        if (!(len[k] > 0.0)) continue;
        const double* z = &q[k * n];
        double t = 0.0;
        for (std::size_t i = 0; i < n; ++i) t += z[i] * y[i];
        t /= len[k];
        for (std::size_t i = 0; i < n; ++i) y[i] -= t * z[i];
        cs.R[k * p + j] += t;
      }
    double ss = 0.0;
    for (std::size_t i = 0; i < n; ++i) ss += y[i] * y[i];
    double f = 1.0;
    if (ss > 0.0) { int e = 0; std::frexp(std::sqrt(ss / static_cast<double>(n)), &e); f = std::ldexp(1.0, e); }
    for (std::size_t i = 0; i < n; ++i) y[i] /= f;
    cs.R[j * p + j] = f;
    len[j] = ss / f / f;
  }
  for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < p; ++j) cs.X[i * p + j] = q[j * n + i];
}

// Conditioning for a likelihood that a shift of a covariate leaves unchanged (partial likelihoods) or moves into the intercept
// (parametric models; the intercept is then the parameter just before the covariates).
// (1) A column whose mean exceeds 16 standard deviations is centred: the information matrix is a difference of second moments, which
//     loses about (mean / sd)^2 units of rounding.
// (2) When a column keeps less than the share keep (1e-3; 0.1 for a Hessian by finite differences) of its length after projection on the columns before it, the columns are replaced by orthogonal
//     ones (modified Gram-Schmidt with reorthogonalisation, Golub & Van Loan 2013, Matrix Computations, 4th ed., sec. 5.2.8-5.2.9); the
//     information matrix of the original columns has a condition number above 1e6 there. collinear_columns() refuses below 1e-7.
// Both are reparametrisations with an exact inverse, not a change of the model. Otherwise the result is that of scale_columns().
inline ColumnScale condition_columns(std::size_t n, std::size_t p, const double* X, double keep = 1e-3) {
  ColumnScale cs = scale_columns(n, p, X);
  if (!X || p == 0 || n < 2) return cs;
  std::vector<double> m(p, 0.0), v(p, 0.0), c(p, 0.0);
  {
    std::vector<long double> t(p, 0.0L);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < p; ++j) t[j] += X[i * p + j];
    for (std::size_t j = 0; j < p; ++j) { m[j] = static_cast<double>(t[j] / static_cast<long double>(n)); if (!std::isfinite(m[j])) return cs; }
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < p; ++j) { const double d = X[i * p + j] - m[j]; v[j] += d * d; }
  }
  bool centre = false;
  for (std::size_t j = 0; j < p; ++j) {
    if (!std::isfinite(v[j])) return cs;
    if (v[j] > 0.0 && m[j] * m[j] * static_cast<double>(n) > 256.0 * v[j]) { c[j] = m[j]; centre = true; }
  }
  const bool orth = p > 1 && nearly_collinear(n, p, X, m, v, keep);
  if (!centre && !orth) return cs;
  if (orth) c = m;
  cs.c = c;
  cs.any = true;
  for (std::size_t j = 0; j < p; ++j) {                   // scale of the centred column
    const double rms = std::sqrt(v[j] / static_cast<double>(n));
    int e = 0;
    if (c[j] != 0.0) { if (rms > 0.0 && (rms < 1.0 / 16 || rms > 16)) { std::frexp(rms, &e); cs.s[j] = std::ldexp(1.0, e); } else cs.s[j] = 1.0; }
  }
  cs.X.resize(n * p);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < p; ++j) cs.X[i * p + j] = (X[i * p + j] - c[j]) / cs.s[j];
  if (!orth) return cs;
  gram_schmidt(n, p, cs);
  return cs;
}

// Linear predictors lp[0], lp[step], ... of the K causes of one row, limited for exp(): when the largest exceeds 600 the same amount is taken from all, so
// that the ratios of the hazards of the causes, their shares in an increment cut at total probability 1, stay the same. exp(600) = 1e260 times an increment
// of a baseline measured near the data already gives probability 1, so that no value of the incidence or survival changes; without the limit it is Inf * 0.
inline void limit_predictors(std::size_t K, double* lp, std::size_t step = 1) {
  double top = 600.0;
  for (std::size_t k = 0; k < K; ++k) if (lp[k * step] > top) top = lp[k * step];
  if (top > 600.0) for (std::size_t k = 0; k < K; ++k) lp[k * step] -= top - 600.0;
}

// Conditioning of the covariates of the Cox models for the censoring and the entry time: point (1) of condition_columns() only. The weights are ratios of
// the fitted distribution of one subject, which a shift of the covariates does not change.
inline ColumnScale centre_columns(std::size_t n, std::size_t p, const double* X) { return condition_columns(n, p, X, 0.0); }

// Conditioning of a design matrix that starts with its intercepts (regression of the incidence at given times): one column of ones, or one indicator
// column per time, of which every row has exactly one. A shift of the covariates then moves into all intercepts, so that points (1) and (2) of
// condition_columns() apply to the other columns. Without such columns only the scales are changed.
struct DesignScale {
  ColumnScale cs;
  std::size_t first = 0;          // number of intercepts = position of the first covariate that is conditioned
  std::vector<double> X;          // the matrix of the fitted problem (empty when it is the given one)
  const double* data(const double* X0) const { return X.empty() ? X0 : X.data(); }
};
inline DesignScale condition_design(std::size_t n, std::size_t p, const double* X) {
  DesignScale d;
  std::size_t lead = 0;                                   // the furthest position of the first 1 of a row; every entry before it must be 0
  bool ones = n > 0;
  for (std::size_t i = 0; ones && i < n; ++i) {
    std::size_t j = 0;
    while (j < p && X[i * p + j] == 0.0) ++j;
    ones = j < p && X[i * p + j] == 1.0;
    if (j + 1 > lead) lead = j + 1;
  }
  for (std::size_t i = 0; ones && i < n; ++i) {
    double t = 0.0;
    for (std::size_t j = 0; j < lead; ++j) t += X[i * p + j] != 0.0 ? 1.0 : 0.0;
    ones = t == 1.0;
  }
  if (!ones || lead >= p) {
    d.cs = scale_columns(n, p, X);
    d.X = d.cs.X;
    return d;
  }
  const std::size_t q = p - lead;
  std::vector<double> Z(n * q);
  for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < q; ++j) Z[i * q + j] = X[i * p + j + lead];
  d.first = lead;
  d.cs = condition_columns(n, q, Z.data());
  if (!d.cs.any) return d;
  d.X.assign(X, X + n * p);
  for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < q; ++j) d.X[i * p + j + lead] = d.cs.X[i * q + j];
  return d;
}

// Orthogonal columns for nearly collinear ones without a change of their origin (models whose likelihood a shift of the covariates changes);
// any = false when the columns are well separated.
inline ColumnScale orthogonal_columns(std::size_t n, std::size_t p, const double* X, double keep = 1e-3) {
  ColumnScale cs;
  cs.s.assign(p, 1.0);
  if (!X || p < 2 || n < 2) return cs;
  std::vector<double> v(p, 0.0);
  for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < p; ++j) v[j] += X[i * p + j] * X[i * p + j];
  for (std::size_t j = 0; j < p; ++j) if (!std::isfinite(v[j])) return cs;
  if (!nearly_collinear(n, p, X, std::vector<double>(p, 0.0), v, keep)) return cs;
  cs.any = true;
  cs.X.assign(X, X + n * p);
  gram_schmidt(n, p, cs);
  return cs;
}

// Score tests of a group J of nearly collinear columns, X = Q R with Q of orthogonal_columns(). U' A^-1 U does not change when the covariates are
// replaced by others with the same span, so it is computed in an orthonormal basis T (p x |J|, row-major) of the columns J of R:
// u = T'U, B = T'A T with U and A of the columns of Q (Gram-Schmidt with one reorthogonalisation, Golub & Van Loan 2013, sec. 5.2.8-5.2.9).
inline std::vector<double> span_basis(const ColumnScale& cs, const std::vector<std::size_t>& J) {
  const std::size_t p = cs.s.size(), k = J.size();
  std::vector<double> T(p * k, 0.0);
  for (std::size_t c = 0; c < k; ++c) {
    for (std::size_t a = 0; a < p; ++a) T[a * k + c] = cs.R[a * p + J[c]];
    for (int pass = 0; pass < 2; ++pass)
      for (std::size_t e = 0; e < c; ++e) {
        double t = 0.0;
        for (std::size_t a = 0; a < p; ++a) t += T[a * k + e] * T[a * k + c];
        for (std::size_t a = 0; a < p; ++a) T[a * k + c] -= t * T[a * k + e];
      }
    double ss = 0.0;
    for (std::size_t a = 0; a < p; ++a) ss += T[a * k + c] * T[a * k + c];
    if (ss > 0.0) for (std::size_t a = 0; a < p; ++a) T[a * k + c] /= std::sqrt(ss);
  }
  return T;
}
// T' A T for a symmetric p x p matrix A; with absolute = true the same with |T| (sums of absolute terms)
inline std::vector<double> span_form(std::size_t p, std::size_t k, const std::vector<double>& T, const std::vector<double>& A, bool absolute = false) {
  std::vector<double> out(k * k, 0.0);
  auto e = [&](std::size_t a, std::size_t c) { return absolute ? std::fabs(T[a * k + c]) : T[a * k + c]; };
  for (std::size_t c = 0; c < k; ++c) for (std::size_t d = 0; d < k; ++d)
    for (std::size_t a = 0; a < p; ++a) for (std::size_t b = 0; b < p; ++b) out[c * k + d] += e(a, c) * A[a * p + b] * e(b, d);
  return out;
}
// a row of residuals of the columns of Q to one of the columns of X
inline void residuals_from_scaled(const ColumnScale& cs, double* r) {
  if (!cs.any || cs.R.empty()) return;
  const std::size_t p = cs.s.size();
  for (std::size_t j = p; j-- > 0;) { double t = 0.0; for (std::size_t k = 0; k <= j; ++k) t += r[k] * cs.R[k * p + j]; r[j] = t; }
}

// coefficients (from position first of a parameter vector) of the fitted problem from those of the data, and back
inline void coef_to_scaled(const ColumnScale& cs, std::size_t first, double* theta) {
  if (!cs.any) return;
  const std::size_t p = cs.s.size();
  double* b = theta + first;
  if (first > 0 && !cs.c.empty()) for (std::size_t j = 0; j < p; ++j) theta[first - 1] += cs.c[j] * b[j];
  for (std::size_t j = 0; j < p; ++j) b[j] *= cs.s[j];
  if (!cs.R.empty())
    for (std::size_t j = 0; j < p; ++j) { double t = 0.0; for (std::size_t k = j; k < p; ++k) t += cs.R[j * p + k] * b[k]; b[j] = t; }
}
inline void coef_from_scaled(const ColumnScale& cs, std::size_t first, double* theta) {
  if (!cs.any) return;
  const std::size_t p = cs.s.size();
  double* b = theta + first;
  if (!cs.R.empty())
    for (std::size_t j = p; j-- > 0;) { double t = b[j]; for (std::size_t k = j + 1; k < p; ++k) t -= cs.R[j * p + k] * b[k]; b[j] = t / cs.R[j * p + j]; }
  for (std::size_t j = 0; j < p; ++j) b[j] /= cs.s[j];
  if (first > 0 && !cs.c.empty()) for (std::size_t j = 0; j < p; ++j) theta[first - 1] -= cs.c[j] * b[j];
}
// covariance P x P (row-major) of a parameter vector whose covariate coefficients start at first: A V A', A the map of coef_from_scaled()
inline void var_from_scaled(const ColumnScale& cs, std::size_t first, std::size_t P, double* V) {
  if (!cs.any || !V) return;
  if (cs.c.empty() && cs.R.empty()) {
    std::vector<double> f(P, 1.0);
    for (std::size_t j = 0; j < cs.s.size(); ++j) f[first + j] = 1.0 / cs.s[j];
    for (std::size_t a = 0; a < P; ++a)
      for (std::size_t b = 0; b < P; ++b) V[a * P + b] *= f[a] * f[b];
    return;
  }
  std::vector<double> t(P);
  for (std::size_t a = 0; a < P; ++a) coef_from_scaled(cs, first, V + a * P);
  for (std::size_t b = 0; b < P; ++b) {
    for (std::size_t a = 0; a < P; ++a) t[a] = V[a * P + b];
    coef_from_scaled(cs, first, t.data());
    for (std::size_t a = 0; a < P; ++a) V[a * P + b] = t[a];
  }
  for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < a; ++b) V[a * P + b] = V[b * P + a] = 0.5 * (V[a * P + b] + V[b * P + a]);
}
// every row of an n x P matrix of changes of the coefficients (influence values)
inline void rows_from_scaled(const ColumnScale& cs, std::size_t n, std::size_t P, std::vector<double>& D) {
  if (cs.any) for (std::size_t i = 0; i < n; ++i) coef_from_scaled(cs, 0, &D[i * P]);
}
// the same maps for a design with several intercepts: the shift of the covariates goes into each of them
inline void design_shift(const DesignScale& d, double* theta, const double* b, double sign) {
  if (!d.cs.any || d.cs.c.empty() || d.first < 2) return;
  double t = 0.0;
  for (std::size_t j = 0; j < d.cs.s.size(); ++j) t += d.cs.c[j] * b[j];
  for (std::size_t a = 0; a + 1 < d.first; ++a) theta[a] += sign * t;
}
inline void design_to_scaled(const DesignScale& d, double* theta) {
  design_shift(d, theta, theta + d.first, 1.0);
  coef_to_scaled(d.cs, d.first, theta);
}
inline void design_from_scaled(const DesignScale& d, double* theta) {
  coef_from_scaled(d.cs, d.first, theta);
  design_shift(d, theta, theta + d.first, -1.0);
}
inline void design_var_from_scaled(const DesignScale& d, std::size_t P, double* V) {
  if (!d.cs.any || !V) return;
  if (d.cs.c.empty() || d.first < 2) { var_from_scaled(d.cs, d.first, P, V); return; }
  std::vector<double> t(P);
  for (std::size_t a = 0; a < P; ++a) design_from_scaled(d, V + a * P);
  for (std::size_t b = 0; b < P; ++b) {
    for (std::size_t a = 0; a < P; ++a) t[a] = V[a * P + b];
    design_from_scaled(d, t.data());
    for (std::size_t a = 0; a < P; ++a) V[a * P + b] = t[a];
  }
  for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < a; ++b) V[a * P + b] = V[b * P + a] = 0.5 * (V[a * P + b] + V[b * P + a]);
}
// score (gradient) of the data's coefficients from that of the fitted problem
inline void score_from_scaled(const ColumnScale& cs, std::size_t first, double* g) {
  if (!cs.any) return;
  const std::size_t p = cs.s.size();
  double* u = g + first;
  if (!cs.R.empty())
    for (std::size_t j = p; j-- > 0;) { double t = 0.0; for (std::size_t k = 0; k <= j; ++k) t += cs.R[k * p + j] * u[k]; u[j] = t; }
  for (std::size_t j = 0; j < p; ++j) u[j] *= cs.s[j];
  if (first > 0 && !cs.c.empty()) for (std::size_t j = 0; j < p; ++j) u[j] += cs.c[j] * g[first - 1];
}

// covariates (0-based) that are linear combinations of the others and of the constant
// Source: Householder QR with column pivoting, Golub & Van Loan (2013), Matrix Computations, 4th ed., sec. 5.4.2;
// tolerance and pivoting rule of LINPACK dqrdc2 as used by lm() (R src/appl/dqrdc2.f).
// With strata (codes 0..S-1) also of the stratum indicators: every stratum has its own baseline hazard, so only the variation within the
// strata counts. The columns are centred within the strata (the projection on the indicators is the stratum mean); the tolerance stays
// relative to the length of the column centred over all rows.
inline std::vector<int> collinear_columns(std::size_t n, std::size_t p, const double* X, double tol = 1e-7, const int* strata = nullptr, int S = 0) {
  std::vector<int> dep;
  if (p == 0 || n == 0) return dep;
  std::vector<double> A(n * p);                           // column-major centred, unit-length columns
  std::vector<double> norm0(p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    long double m = 0.0L;
    for (std::size_t i = 0; i < n; ++i) m += X[i * p + j];
    m /= static_cast<long double>(n);
    double ss = 0.0;
    for (std::size_t i = 0; i < n; ++i) { const double v = static_cast<double>(X[i * p + j] - m); A[j * n + i] = v; ss += v * v; }
    norm0[j] = std::sqrt(ss);
    if (norm0[j] > 0) for (std::size_t i = 0; i < n; ++i) A[j * n + i] /= norm0[j];
  }
  std::vector<std::size_t> piv(p);
  for (std::size_t j = 0; j < p; ++j) piv[j] = j;
  std::vector<double> rest(p);
  for (std::size_t j = 0; j < p; ++j) rest[j] = norm0[j] > 0 ? 1.0 : 0.0;
  if (strata && S > 1) {
    std::vector<double> size(S, 0.0), mean(S);
    for (std::size_t i = 0; i < n; ++i) size[strata[i]] += 1.0;
    for (std::size_t j = 0; j < p; ++j) {
      double* a = A.data() + j * n;
      std::fill(mean.begin(), mean.end(), 0.0);
      for (std::size_t i = 0; i < n; ++i) mean[strata[i]] += a[i];
      for (int s = 0; s < S; ++s) if (size[s] > 0.0) mean[s] /= size[s];
      double ss = 0.0;
      for (std::size_t i = 0; i < n; ++i) { a[i] -= mean[strata[i]]; ss += a[i] * a[i]; }
      rest[j] = std::sqrt(ss);
    }
  }
  std::size_t rank = 0;
  for (std::size_t k = 0; k < p && k < n; ++k) {
    // the remaining column with the largest residual norm
    std::size_t best = k;
    for (std::size_t j = k; j < p; ++j) if (rest[piv[j]] > rest[piv[best]]) best = j;
    std::swap(piv[k], piv[best]);
    const std::size_t c = piv[k];
    double nrm = 0.0;
    for (std::size_t i = k; i < n; ++i) nrm += A[c * n + i] * A[c * n + i];
    nrm = std::sqrt(nrm);
    if (!(nrm > tol)) break;                              // every remaining column is dependent
    ++rank;
    const double alpha = A[c * n + k] > 0 ? -nrm : nrm;
    std::vector<double> u(n - k);
    for (std::size_t i = k; i < n; ++i) u[i - k] = A[c * n + i];
    u[0] -= alpha;
    double uu = 0.0;
    for (double v : u) uu += v * v;
    if (uu > 0)
      for (std::size_t jj = k; jj < p; ++jj) {
        const std::size_t d = piv[jj];
        double t = 0.0;
        for (std::size_t i = k; i < n; ++i) t += u[i - k] * A[d * n + i];
        t = 2.0 * t / uu;
        for (std::size_t i = k; i < n; ++i) A[d * n + i] -= t * u[i - k];
      }
    for (std::size_t jj = k + 1; jj < p; ++jj) {
      const std::size_t d = piv[jj];
      double r = 0.0;
      for (std::size_t i = k + 1; i < n; ++i) r += A[d * n + i] * A[d * n + i];
      rest[d] = std::sqrt(r);
    }
  }
  std::vector<bool> is_dep(p, false);
  for (std::size_t k = rank; k < p; ++k) is_dep[piv[k]] = true;
  for (std::size_t j = 0; j < p; ++j) if (is_dep[j]) dep.push_back(static_cast<int>(j));
  return dep;
}

}  // namespace survcore

#endif
