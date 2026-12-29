// survcore: second-order forward-mode automatic differentiation in five variables.
// Used for the per-cause "local" variables (up to three baseline quantities, alpha, eta) of the direct
// cumulative incidence models, so that gradients and Hessians are exact to rounding
// error (no finite differences). Forward-mode AD with truncated Taylor arithmetic:
//   Griewank & Walther (2008), Evaluating Derivatives, 2nd ed., Chapter 13.
#pragma once
#include <cmath>

namespace survcore {

template <int Size>
struct Dual2 {
  static constexpr int N = Size, M = N * (N + 1) / 2;
  double v = 0.0;
  double g[N] = {};
  double h[M] = {};                                                // lower triangle by rows: h(i, j) = h[i (i + 1) / 2 + j], j <= i
  Dual2() = default;
  explicit Dual2(double c) : v(c) {}
  static Dual2 variable(int i, double x) { Dual2 r(x); r.g[i] = 1.0; return r; }
  double& H(int i, int j) { return i >= j ? h[i * (i + 1) / 2 + j] : h[j * (j + 1) / 2 + i]; }
  double H(int i, int j) const { return i >= j ? h[i * (i + 1) / 2 + j] : h[j * (j + 1) / 2 + i]; }
};
using D2 = Dual2<5>;

template <int N>
inline Dual2<N> operator+(const Dual2<N>& a, const Dual2<N>& b) {
  Dual2<N> r(a.v + b.v);
  for (int i = 0; i < N; ++i) r.g[i] = a.g[i] + b.g[i];
  for (int k = 0; k < Dual2<N>::M; ++k) r.h[k] = a.h[k] + b.h[k];
  return r;
}
template <int N>
inline Dual2<N> operator-(const Dual2<N>& a, const Dual2<N>& b) {
  Dual2<N> r(a.v - b.v);
  for (int i = 0; i < N; ++i) r.g[i] = a.g[i] - b.g[i];
  for (int k = 0; k < Dual2<N>::M; ++k) r.h[k] = a.h[k] - b.h[k];
  return r;
}
template <int N>
inline Dual2<N> operator*(const Dual2<N>& a, const Dual2<N>& b) {
  Dual2<N> r(a.v * b.v);
  for (int i = 0, k = 0; i < N; ++i) {
    r.g[i] = a.g[i] * b.v + a.v * b.g[i];
    for (int j = 0; j <= i; ++j, ++k) r.h[k] = a.h[k] * b.v + a.g[i] * b.g[j] + a.g[j] * b.g[i] + a.v * b.h[k];
  }
  return r;
}
template <int N>
inline Dual2<N> operator*(double c, const Dual2<N>& a) {
  Dual2<N> r(c * a.v);
  for (int i = 0; i < N; ++i) r.g[i] = c * a.g[i];
  for (int k = 0; k < Dual2<N>::M; ++k) r.h[k] = c * a.h[k];
  return r;
}
template <int N>
inline Dual2<N> operator+(const Dual2<N>& a, double c) { Dual2<N> r = a; r.v += c; return r; }
// Chain rule for a scalar function with value f, first derivative f1 and second derivative f2 at a.v.
template <int N>
inline Dual2<N> chain(const Dual2<N>& a, double f, double f1, double f2) {
  Dual2<N> r(f);
  for (int i = 0, k = 0; i < N; ++i) {
    r.g[i] = f1 * a.g[i];
    for (int j = 0; j <= i; ++j, ++k) r.h[k] = f1 * a.h[k] + f2 * a.g[i] * a.g[j];
  }
  return r;
}
// the number 0 without derivatives (a parameter that is fixed at 0)
inline bool fixed_zero(double a) { return a == 0.0; }
template <int N>
inline bool fixed_zero(const Dual2<N>& a) {
  if (a.v != 0.0) return false;
  for (int i = 0; i < N; ++i) if (a.g[i] != 0.0) return false;
  return true;
}
template <int N>
inline Dual2<N> exp(const Dual2<N>& a) { const double e = std::exp(a.v); return chain(a, e, e, e); }

// e^eta u for a variable eta, the last one, on which u does not depend
inline double exp_times(double eta, double u) { return std::exp(eta) * u; }
template <int N>
inline Dual2<N> exp_times(const Dual2<N>& eta, const Dual2<N>& u) {
  if (eta.g[N - 1] != 1.0 || u.g[N - 1] != 0.0) return exp(eta) * u;
  const double e = std::exp(eta.v);
  Dual2<N> r(e * u.v);
  const int m = N - 1, last = m * (m + 1) / 2;
  for (int i = 0; i < m; ++i) r.g[i] = r.h[last + i] = e * u.g[i];
  for (int k = 0; k < last; ++k) r.h[k] = e * u.h[k];
  r.g[m] = r.h[last + m] = e * u.v;
  return r;
}

// phi(w) = (e^w - 1)/w with phi(0) = 1, and its first two derivatives. Power series
// for |w| < 1 (no cancellation), closed forms otherwise.
// (Taylor series of e^w and log(1 + v) and their closed forms: elementary calculus, no further source.)
inline void phi_fun(double w, double& f, double& f1, double& f2) {
  if (std::fabs(w) < 1.0) {
    // phi = sum_{n>=0} w^n/(n+1)!, phi' = sum_{n>=1} n w^(n-1)/(n+1)!, phi'' = sum_{n>=2} n(n-1) w^(n-2)/(n+1)!
    double pw[30];
    pw[0] = 1.0;
    for (int n = 1; n < 30; ++n) pw[n] = pw[n - 1] * w;
    f = 0.0; f1 = 0.0; f2 = 0.0;
    double c = 1.0;                                    // 1/(n+1)!
    for (int n = 0; n < 30; ++n) {
      if (n > 0) c /= (n + 1);
      f += c * pw[n];
      if (n >= 1) f1 += n * c * pw[n - 1];
      if (n < 2) continue;
      const double last = n * (n - 1) * c * pw[n - 2];
      f2 += last;
      if (std::fabs(last) < 1e-18) break;                // the largest of the three terms and all later ones are below half a unit in the last place
    }
  } else {
    const double e = std::exp(w);
    f = std::expm1(w) / w;
    f1 = (e * (w - 1.0) + 1.0) / (w * w);
    f2 = (e * (w * w - 2.0 * w + 2.0) - 2.0) / (w * w * w);
  }
}
// psi(v) = log(1+v)/v with psi(0) = 1, and its first two derivatives (v > -1).
inline void psi_fun(double v, double& f, double& f1, double& f2) {
  if (std::fabs(v) < 0.1) {
    // psi = sum (-v)^n/(n+1), psi' = sum_{n>=1} (-1)^n n v^(n-1)/(n+1), psi'' = sum_{n>=2} (-1)^n n(n-1) v^(n-2)/(n+1)
    if (v == 0.0) { f = 1.0; f1 = -0.5; f2 = 2.0 / 3.0; return; }
    double pw[40];
    pw[0] = 1.0;
    for (int n = 1; n < 40; ++n) pw[n] = pw[n - 1] * v;
    f = 0.0; f1 = 0.0; f2 = 0.0;
    double sgn = 1.0;
    for (int n = 0; n < 40; ++n) {
      f += sgn * pw[n] / (n + 1);
      if (n >= 1) f1 += sgn * n * pw[n - 1] / (n + 1);
      if (n >= 2) {
        const double last = sgn * n * (n - 1) * pw[n - 2] / (n + 1);
        f2 += last;
        if (std::fabs(last) < 1e-18) break;              // as in phi_fun()
      }
      sgn = -sgn;
    }
  } else {
    const double l = std::log1p(v), q = 1.0 + v;
    f = l / v;
    f1 = (v / q - l) / (v * v);
    f2 = -1.0 / (v * q * q) - 2.0 / (v * v * q) + 2.0 * l / (v * v * v);
  }
}

// ---- one set of formulas for plain values (double) and for derivatives (D2) ----
inline double val(double a) { return a; }
template <int N> double val(const Dual2<N>& a) { return a.v; }
inline double unary(double, double f, double, double) { return f; }
template <int N> Dual2<N> unary(const Dual2<N>& a, double f, double f1, double f2) { return chain(a, f, f1, f2); }
template <class T> struct MakeVar;
template <> struct MakeVar<double> { static double make(int, double x) { return x; } };
template <int N> struct MakeVar<Dual2<N>> { static Dual2<N> make(int i, double x) { return Dual2<N>::variable(i, x); } };

template <class T> T t_exp(const T& a) { const double e = std::exp(val(a)); return unary(a, e, e, e); }
template <class T> T t_log(const T& a) { const double x = val(a); return unary(a, std::log(x), 1.0 / x, -1.0 / (x * x)); }
template <class T> T t_expm1(const T& a) { const double e = std::exp(val(a)); return unary(a, std::expm1(val(a)), e, e); }
template <class T> T t_neglog1m(const T& a) {            // -log(1 - a)
  const double q = 1.0 - val(a);
  return unary(a, -std::log1p(-val(a)), 1.0 / q, 1.0 / (q * q));
}
template <class T> T t_phi(const T& a) { double f, f1, f2; phi_fun(val(a), f, f1, f2); return unary(a, f, f1, f2); }
template <class T> T t_psi(const T& a) { double f, f1, f2; psi_fun(val(a), f, f1, f2); return unary(a, f, f1, f2); }
// numerically stable logistic and log(1 + e^a): Maechler (2012), "Accurately computing
// log(1 - exp(-|a|))", Rmpfr package vignette (log1pexp).
template <class T> T t_sigmoid(const T& a) {             // 1 / (1 + e^-a), stable for both signs
  const double x = val(a), s = x >= 0.0 ? 1.0 / (1.0 + std::exp(-x)) : std::exp(x) / (1.0 + std::exp(x));
  return unary(a, s, s * (1.0 - s), s * (1.0 - s) * (1.0 - 2.0 * s));
}
template <class T> T t_softplus(const T& a) {            // log(1 + e^a)
  const double x = val(a), s = x >= 0.0 ? 1.0 / (1.0 + std::exp(-x)) : std::exp(x) / (1.0 + std::exp(x));
  return unary(a, x > 0.0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x)), s, s * (1.0 - s));
}
// Phi(z) = erfc(-z / sqrt 2) / 2, with erfc as defined in Abramowitz & Stegun (1964), eq. 7.1.2 (NIST DLMF, eq. 7.2.2).
template <class T> T t_normcdf(const T& a) {             // standard normal distribution function
  const double z = val(a), d = std::exp(-0.5 * z * z) * 0.3989422804014327;
  return unary(a, 0.5 * std::erfc(-z * 0.7071067811865476), d, -z * d);
}
template <class T> T t_recip_neg(const T& a) {           // -1 / a
  const double x = val(a);
  return unary(a, -1.0 / x, 1.0 / (x * x), -2.0 / (x * x * x));
}

}  // namespace survcore
