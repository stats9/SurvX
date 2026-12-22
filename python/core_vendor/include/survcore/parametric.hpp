// survcore: parametric regression models for a single event time under right censoring and
// left truncation (delayed entry), and cumulative incidence functions from parametric
// cause-specific hazards.
//
// Families (Kalbfleisch & Prentice 2002, Ch. 2-3; Lawless 2003, Ch. 4-6):
//   proportional hazards (PH): H(t | z) = exp(eta) H0(t), eta = b0 + z'b
//     exponential  H0(t) = t
//     Weibull      H0(t) = t^kappa,              kappa = exp(s)        (flexsurv "weibullPH")
//     Gompertz     H0(t) = (exp(a t) - 1) / a,   a = s, any sign       (flexsurv "gompertz")
//   accelerated failure time (AFT): log T = mu + sigma W, mu = b0 + z'b, sigma = exp(s)
//     exponential  W standard minimum extreme value, sigma = 1         (survival::survreg)
//     Weibull      W standard minimum extreme value                     (survival::survreg)
//     lognormal    W standard normal                                    (survival::survreg)
//     loglogistic  W standard logistic                                  (survival::survreg)
// Parameter vector theta = (b0, b_1..b_p, s); s is absent for the exponential.
//
// Log-likelihood contribution of subject i with entry e_i >= 0, time t_i and status d_i:
//   d_i log h(t_i) + log S(t_i) - log S(e_i)                 (Klein & Moeschberger 2003, Sec. 3.5)
// Every contribution depends on theta only through two local quantities, u = eta or mu and s,
// so the gradient and Hessian are assembled exactly from the first and second partial derivatives
// in (u, s) by the chain rule; no numerical differentiation is used in the fit.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "dual2.hpp"
#include "linalg.hpp"
#include "newton.hpp"

namespace survcore {

enum ParDist : int { PD_EXPONENTIAL = 0, PD_WEIBULL = 1, PD_GOMPERTZ = 2, PD_LOGNORMAL = 3, PD_LOGLOGISTIC = 4,
                     PD_GENGAMMA = 5, PD_RP = 6, PD_PWEXP = 7 };

// PD_GENGAMMA: generalized gamma in the parametrisation of Prentice (1974, Biometrika 61:539-544), as
//   flexsurv "gengamma": log T = mu + sigma W, and with Q != 0, gamma = 1/Q^2, the variable
//   gamma exp(Q W) has a gamma(shape gamma) distribution; Q = 0 is the log-normal, Q = 1 the Weibull,
//   Q = sigma the gamma distribution (Cox, Chu, Schneider & Munoz 2007, Stat Med 26:4352-4374, eqs. (1)-(3)
//   with beta = mu, lambda = Q, and the special cases stated after eq. (3)).
//   AFT only; the shape parameters are log(sigma) and Q.

// PD_RP: Royston-Parmar model, log H(t | z) = s(log t) + z'b with a restricted cubic spline s
//   (Royston & Parmar 2002, Stat Med 21:2175-2197): s(x) = gamma0 + gamma1 x + sum_j gamma_{j+1} v_j(x),
//   v_j(x) = (x - k_j)+^3 - l_j (x - k_min)+^3 - (1 - l_j)(x - k_max)+^3, l_j = (k_max - k_j)/(k_max - k_min),
//   the basis of flexsurv::flexsurvspline; knots = (k_min, internal knots, k_max) on the log-time scale.
//   gamma0 is the intercept; the shape parameters are gamma1, gamma2, ...
// PD_PWEXP: piecewise exponential (Friedman 1982, Ann Stat 10:101-113), hazard exp(eta + a_j) on
//   (c_{j-1}, c_j], c_0 = 0, c_J = Inf, a_1 = 0; knots = the cut points c_1 < ... < c_{J-1};
//   the shape parameters are the log rate ratios a_2, ..., a_J against the first interval.
struct ParSpec {
  int dist = PD_WEIBULL;
  int aft = 0;            // 0: PH, 1: AFT
  int p = 0;              // number of covariates (without the intercept)
  std::vector<double> knots;
  // 1: the covariate row of par_hazard() and par_quantile() holds, after the p covariates, one known term per shape parameter that is
  // added to that parameter for this subject (the 'anc' regression of ParData evaluated at given coefficients; used by the generator
  // of simulated data, where the coefficients are stated). 0 for every fitted model.
  int anc = 0;
  // How the covariates act, for the generator of simulated data only (0 for every fitted model). 0: as 'aft' says. With the baseline in its
  // proportional-hazards parametrisation at covariates zero (cumulative hazard H0, hazard h0) and z = beta'x:
  // 1, proportional odds, {1 - S(t | x)} / S(t | x) = exp(z) {1 - S0(t)} / S0(t) (Bennett 1983; stated in Royston & Parmar 2002, sec. 2);
  // 2, additive hazards, h(t | x) = h0(t) + z (Lin & Ying 1994; stated in Klein & Moeschberger 2003, sec. 10.3).
  int link = 0;
  int nshape() const {
    if (dist == PD_EXPONENTIAL) return 0;
    if (dist == PD_GENGAMMA) return 2;
    if (dist == PD_RP) return static_cast<int>(knots.size()) - 1;
    if (dist == PD_PWEXP) return static_cast<int>(knots.size());
    return 1;
  }
  bool has_shape() const { return nshape() > 0; }
  int npar() const { return 1 + p + nshape(); }
  bool valid() const {
    if (p < 0 || link < 0 || link > 2 || (link != 0 && (aft != 0 || dist == PD_GENGAMMA))) return false;
    if (dist == PD_RP || dist == PD_PWEXP) {
      if (aft != 0) return false;
      if (dist == PD_RP && knots.size() < 2) return false;
      for (std::size_t j = 0; j < knots.size(); ++j) {
        if (!std::isfinite(knots[j])) return false;
        if (j && !(knots[j] > knots[j - 1])) return false;
      }
      if (dist == PD_PWEXP && !knots.empty() && !(knots[0] > 0.0)) return false;
      return true;
    }
    if (dist == PD_GENGAMMA) return aft == 1;
    if (dist < 0 || dist > 4) return false;
    if (aft == 0) return dist == PD_EXPONENTIAL || dist == PD_WEIBULL || dist == PD_GOMPERTZ;
    return dist == PD_EXPONENTIAL || dist == PD_WEIBULL || dist == PD_LOGNORMAL || dist == PD_LOGLOGISTIC;
  }
};

// value and partial derivatives of a contribution in the local quantities (u, s)
struct Loc { double l = 0, lu = 0, ls = 0, luu = 0, lus = 0, lss = 0; };

namespace par_detail {

constexpr double kLogSqrt2Pi = 0.91893853320467274178;

// log of the standard normal upper tail Phi(-w) and the inverse Mills ratio m(w) = phi(w)/Phi(-w)
inline void normal_upper(double w, double& logS, double& m) {
  if (w < 25.0) {
    const double S = 0.5 * std::erfc(w / std::sqrt(2.0));
    logS = std::log(S);
    m = std::exp(-0.5 * w * w - kLogSqrt2Pi) / S;
  } else {                                     // asymptotic expansion of the Mills ratio (that of erfc, NIST DLMF eq. 7.12.1)
    const double w2 = w * w;
    const double r = 1.0 - 1.0 / w2 + 3.0 / (w2 * w2) - 15.0 / (w2 * w2 * w2);   // Phi(-w) w / phi(w)
    m = w / r;
    logS = -0.5 * w2 - kLogSqrt2Pi - std::log(w) + std::log(r);
  }
}

// log density g and log survivor G of the standardised error W of an AFT family, with derivatives
// want_G false: the log survivor is not needed (an event row) and the log-normal skips its erfc, log and exp; G, G1, G2 are then not set
inline void aft_error(int dist, double w, double& g, double& g1, double& g2, double& G, double& G1, double& G2, bool want_G = true) {
  if (dist == PD_EXPONENTIAL || dist == PD_WEIBULL) {        // minimum extreme value
    const double e = std::exp(w);
    g = w - e; g1 = 1.0 - e; g2 = -e;
    G = -e; G1 = -e; G2 = -e;
  } else if (dist == PD_LOGNORMAL) {
    g = -0.5 * w * w - kLogSqrt2Pi; g1 = -w; g2 = -1.0;
    if (want_G) { double logS, m; normal_upper(w, logS, m); G = logS; G1 = -m; G2 = -m * (m - w); }
    else G = G1 = G2 = 0.0;
  } else {                                                    // logistic
    const double ew = std::exp(-std::fabs(w));                  // one exponential serves the probability and log(1 + e^w)
    const double pr = w >= 0 ? 1.0 / (1.0 + ew) : ew / (1.0 + ew);
    const double sp = w > 0 ? w + std::log1p(ew) : std::log1p(ew);   // log(1 + e^w)
    g = w - 2.0 * sp; g1 = 1.0 - 2.0 * pr; g2 = -2.0 * pr * (1.0 - pr);
    G = -sp; G1 = -pr; G2 = -pr * (1.0 - pr);
  }
}

// a term A(w), w = (y - u)/sigma, and its derivatives in (u, s)
inline void aft_term(double A, double A1, double A2, double w, double sigma, Loc& o, double sign) {
  o.l += sign * A;
  o.lu += sign * (-A1 / sigma);
  o.ls += sign * (-A1 * w);
  o.luu += sign * (A2 / (sigma * sigma));
  o.lus += sign * (A2 * w / sigma + A1 / sigma);
  o.lss += sign * (A2 * w * w + A1 * w);
}

// baseline cumulative hazard H0(t) of a PH family with its derivatives in s
inline void ph_cumhaz(int dist, double t, double s, double& A, double& As, double& Ass) {
  if (!(t > 0.0)) { A = As = Ass = 0.0; return; }
  if (dist == PD_EXPONENTIAL) { A = t; As = Ass = 0.0; return; }
  if (dist == PD_WEIBULL) {
    const double k = std::exp(s), ky = k * std::log(t);
    A = std::exp(ky); As = ky * A; Ass = ky * A * (1.0 + ky);
    return;
  }
  double f, f1, f2; phi_fun(s * t, f, f1, f2);                  // Gompertz: H0 = t phi(a t)
  A = t * f; As = t * t * f1; Ass = t * t * t * f2;
}

// log baseline hazard log h0(t) of a PH family with its derivatives in s
inline void ph_loghaz(int dist, double t, double s, double& L, double& Ls, double& Lss) {
  if (dist == PD_EXPONENTIAL) { L = Ls = Lss = 0.0; return; }
  if (dist == PD_WEIBULL) {
    const double k = std::exp(s), y = std::log(t);
    L = s + (k - 1.0) * y; Ls = 1.0 + k * y; Lss = k * y;
    return;
  }
  L = s * t; Ls = t; Lss = 0.0;
}

}  // namespace par_detail

// Values of an AFT model that do not change between subjects or between iterations, kept so that they are computed once: the logarithms
// of the times (by subject) and, for a shape parameter common to all subjects, sigma = exp(s) and log(sigma).
struct AftKeep { const double* log_time = nullptr; const double* log_entry = nullptr; bool common = false; double sigma = 1.0, log_sigma = 0.0; };

// contribution of one subject; entry <= 0 means no truncation; keep (null: compute here), i: the kept values and the row of the subject
inline Loc par_local(const ParSpec& sp, double entry, double t, int d, double u, double s, const AftKeep* keep = nullptr, int i = 0) {
  using namespace par_detail;
  Loc o;
  if (sp.aft == 0) {
    const double E = std::exp(u);
    double A, As, Ass, Ae = 0, Aes = 0, Aess = 0;
    ph_cumhaz(sp.dist, t, s, A, As, Ass);
    if (entry > 0.0) ph_cumhaz(sp.dist, entry, s, Ae, Aes, Aess);
    const double dA = A - Ae, dAs = As - Aes, dAss = Ass - Aess;
    o.l = -E * dA; o.lu = -E * dA; o.luu = -E * dA; o.lus = -E * dAs; o.ls = -E * dAs; o.lss = -E * dAss;
    if (d) {
      double L, Ls, Lss; ph_loghaz(sp.dist, t, s, L, Ls, Lss);
      o.l += u + L; o.lu += 1.0; o.ls += Ls; o.lss += Lss;
    }
    if (!sp.has_shape()) { o.ls = o.lus = o.lss = 0.0; }
    return o;
  }
  const double sigma = keep && keep->common ? keep->sigma : (sp.has_shape() && sp.dist != PD_EXPONENTIAL ? std::exp(s) : 1.0);
  const double y = keep ? keep->log_time[i] : std::log(t), w = (y - u) / sigma;
  double g, g1, g2, G, G1, G2;
  aft_error(sp.dist, w, g, g1, g2, G, G1, G2, !d);
  if (d) { aft_term(g, g1, g2, w, sigma, o, 1.0); o.l -= (keep && keep->common ? keep->log_sigma : std::log(sigma)) + y; o.ls -= 1.0; }
  else aft_term(G, G1, G2, w, sigma, o, 1.0);
  if (entry > 0.0) {
    const double we = ((keep ? keep->log_entry[i] : std::log(entry)) - u) / sigma;
    double ge, ge1, ge2, Ge, Ge1, Ge2;
    aft_error(sp.dist, we, ge, ge1, ge2, Ge, Ge1, Ge2);
    aft_term(Ge, Ge1, Ge2, we, sigma, o, -1.0);
  }
  if (sp.dist == PD_EXPONENTIAL) { o.ls = o.lus = o.lss = 0.0; }
  return o;
}

// ------------------------------------------------------------------------------------------------
// numerical integration: Gauss-Legendre with 20 nodes on [0, 1] (nodes and weights to 16 digits)
// ------------------------------------------------------------------------------------------------
namespace par_detail {
inline const double* gl20_nodes() {
  static const double x[10] = {0.0765265211334973, 0.2277858511416451, 0.3737060887154195, 0.5108670019508271, 0.6360536807265150,
                               0.7463319064601508, 0.8391169718222188, 0.9122344282513259, 0.9639719272779138, 0.9931285991850949};
  return x;
}
inline const double* gl20_weights() {
  static const double w[10] = {0.1527533871307258, 0.1491729864726037, 0.1420961093183820, 0.1316886384491766, 0.1181945319615184,
                               0.1019301198172404, 0.0832767415767048, 0.0626720483341091, 0.0406014298003869, 0.0176140071391521};
  return w;
}
// Size of the Legendre coefficients of degrees 18 and 19 of the polynomial through the values at the 20 nodes,
// a_j = (2j + 1)/2 sum_i w_i f(x_i) P_j(x_i) (Abramowitz & Stegun 1964, 22.7 recurrence and 25.4.29 weights); v[2i], v[2i + 1] are
// the values at -x_i and +x_i. The coefficients of an analytic function fall geometrically, so a small tail shows that the rule,
// exact to degree 39, is accurate on the piece (numerical method; the estimate costs no further evaluations).
inline double gl20_tail(const double* v) {
  struct Tab {
    double p18[10], p19[10];
    Tab() {
      const double* x = gl20_nodes();
      for (int i = 0; i < 10; ++i) {
        double a = 1.0, b = x[i];
        for (int j = 1; j < 19; ++j) {
          const double c = ((2 * j + 1) * x[i] * b - j * a) / (j + 1);
          a = b; b = c;
        }
        p18[i] = a; p19[i] = b;
      }
    }
  };
  static const Tab tab;
  const double* w = gl20_weights();
  double a18 = 0.0, a19 = 0.0;
  for (int i = 0; i < 10; ++i) {
    a18 += w[i] * tab.p18[i] * (v[2 * i + 1] + v[2 * i]);          // P_18 even
    a19 += w[i] * tab.p19[i] * (v[2 * i + 1] - v[2 * i]);          // P_19 odd
  }
  return 18.5 * std::fabs(a18) + 19.5 * std::fabs(a19);
}
// integral of f over [a, b] by 20-point Gauss-Legendre
template <class F> double gl20(F&& f, double a, double b) {
  const double* x = gl20_nodes(); const double* w = gl20_weights();
  const double c = 0.5 * (a + b), h = 0.5 * (b - a);
  double s = 0.0;
  for (int i = 0; i < 10; ++i) s += w[i] * (f(c - h * x[i]) + f(c + h * x[i]));
  return s * h;
}
}  // namespace par_detail

namespace par_detail {

// Stirling remainder R(g) = lgamma(g) - [(g - 1/2) log g - g + log(2 pi)/2], accurate for every g > 0
inline double stirling_rem(double g) {
  if (g < 10.0) return std::lgamma(g) - ((g - 0.5) * std::log(g) - g + kLogSqrt2Pi);
  const double r = 1.0 / g, r2 = r * r;
  return r * (1.0 / 12.0 - r2 * (1.0 / 360.0 - r2 * (1.0 / 1260.0 - r2 / 1680.0)));
}

// (e^z - 1 - z) / z^2, series for small |z|
inline double phi2(double z) {
  if (std::fabs(z) < 1e-2) return 0.5 + z * (1.0 / 6.0 + z * (1.0 / 24.0 + z * (1.0 / 120.0 + z / 720.0)));
  return (std::expm1(z) - z) / (z * z);
}

// log density of the standardised generalised gamma error W at v:
//   log f = -log(2 pi)/2 - v^2 phi2(Q v) - R(1/Q^2),
// an exact rearrangement of log|Q| + g log g - lgamma(g) + g (Q v - e^(Q v)), g = 1/Q^2, that is free of
// cancellation when Q is near zero and equals the standard normal log density at Q = 0
inline double gg_logf(double v, double Q) {
  if (Q == 0.0) return -0.5 * v * v - kLogSqrt2Pi;
  return -kLogSqrt2Pi - v * v * phi2(Q * v) - stirling_rem(1.0 / (Q * Q));
}

// log of the regularised incomplete gamma functions P(a, x) (lower) and Q(a, x) (upper): series for P
// when x < a + 1, Lentz continued fraction for Q otherwise, the other one as log1p(-exp(.))
// (formulas: Press et al. 2007, Numerical Recipes, 3rd ed., Section 6.2); used for a <= 1e4.
inline void log_gamma_pq(double a, double x, double& lp, double& lq) {
  if (!(x > 0.0)) { lp = -INFINITY; lq = 0.0; return; }
  const double lpre = -x + a * std::log(x) - std::lgamma(a);
  if (x < a + 1.0) {
    double ap = a, sum = 1.0 / a, del = sum;
    for (int n = 0; n < 20000; ++n) { ap += 1.0; del *= x / ap; sum += del; if (std::fabs(del) < std::fabs(sum) * 1e-17) break; }
    lp = lpre + std::log(sum);
    lq = lp < -1e-300 ? std::log(-std::expm1(lp)) : -INFINITY;
  } else {
    const double tiny = 1e-300;
    double b = x + 1.0 - a, c = 1.0 / tiny, d = 1.0 / b, h = d;
    for (int i = 1; i < 20000; ++i) {
      const double an = -i * (i - a);
      b += 2.0;
      d = an * d + b; if (std::fabs(d) < tiny) d = tiny;
      c = b + an / c; if (std::fabs(c) < tiny) c = tiny;
      d = 1.0 / d;
      const double del = d * c;
      h *= del;
      if (std::fabs(del - 1.0) < 1e-17) break;
    }
    lq = lpre + std::log(h);
    lp = lq < -1e-300 ? std::log(-std::expm1(lq)) : -INFINITY;
  }
}

// log of the tail integral int_0^inf exp(gg_logf(w + sgn u) - gg_logf(w)) du (sgn = +1: upper tail,
// -1: lower tail), by 20-point Gauss-Legendre on panels that follow the decay of the integrand
inline double gg_tail_scaled(double w, double Q, int sgn) {
  const double g0 = gg_logf(w, Q);
  const double rate = std::fmax(1.0, sgn * w);                 // the integrand decays at least like exp(-rate u)
  const double* gx = gl20_nodes(); const double* gw = gl20_weights();
  double total = 0.0, lo = 0.0, width = 0.25 / rate;
  for (int panel = 0; panel < 200; ++panel) {
    const double hi = lo + width, c = 0.5 * (lo + hi), h = 0.5 * (hi - lo);
    double part = 0.0;
    for (int i = 0; i < 10; ++i)
      for (int sg = -1; sg <= 1; sg += 2) {
        const double u = c + sg * h * gx[i];
        part += gw[i] * std::exp(gg_logf(w + sgn * u, Q) - g0);
      }
    part *= h;
    total += part;
    if (part < 1e-18 * total) break;
    lo = hi; width *= 1.5;
  }
  return std::log(total);
}

// log survivor function of W
inline double gg_logS(double w, double Q) {
  if (Q == 0.0) { double lS, m; normal_upper(w, lS, m); return lS; }
  if (std::fabs(Q) >= 0.01) {
    const double a = 1.0 / (Q * Q);
    const double x = a * std::exp(Q * w);
    double lp, lq; log_gamma_pq(a, x, lp, lq);
    return Q > 0.0 ? lq : lp;
  }
  // |Q| < 0.01: the incomplete gamma function with shape above 1e4 is slow and inaccurate in double
  // precision; integrate the (near-normal) density instead
  if (w > 0.0) return gg_logf(w, Q) + gg_tail_scaled(w, Q, 1);
  const double lF = gg_logf(w, Q) + gg_tail_scaled(w, Q, -1);
  return std::log(-std::expm1(lF));
}

// contribution of one subject in (mu, log sigma, Q)
inline double gg_local_value(double entry, double t, int d, double u, double s, double Q) {
  const double sigma = std::exp(s), y = std::log(t), w = (y - u) / sigma;
  double l = d ? gg_logf(w, Q) - s - y : gg_logS(w, Q);
  if (entry > 0.0) l -= gg_logS((std::log(entry) - u) / sigma, Q);
  return l;
}

}  // namespace par_detail

namespace par_detail {

// restricted cubic spline basis of the Royston-Parmar model at x: b[0] = x, b[j] = v_j(x); db the derivatives
inline void rp_basis(const std::vector<double>& k, double x, double* b, double* db) {
  const int nk = static_cast<int>(k.size());
  const double kmin = k[0], kmax = k[nk - 1];
  b[0] = x; db[0] = 1.0;
  auto cube = [](double z) { return z > 0.0 ? z * z * z : 0.0; };
  auto sq = [](double z) { return z > 0.0 ? z * z : 0.0; };
  for (int j = 1; j < nk - 1; ++j) {
    const double l = (kmax - k[j]) / (kmax - kmin);
    b[j] = cube(x - k[j]) - l * cube(x - kmin) - (1.0 - l) * cube(x - kmax);
    db[j] = 3.0 * (sq(x - k[j]) - l * sq(x - kmin) - (1.0 - l) * sq(x - kmax));
  }
}

// exposure of [0, t] in each interval of the piecewise exponential model, and the interval of t
inline int pw_exposure(const std::vector<double>& c, double t, double* tau) {
  const int J = static_cast<int>(c.size()) + 1;
  int jt = 0;
  for (int j = 0; j < J; ++j) {
    const double lo = j ? c[j - 1] : 0.0, hi = j < J - 1 ? c[j] : INFINITY;
    tau[j] = t > lo ? std::fmin(t, hi) - lo : 0.0;
    if (t > lo) jt = j;
  }
  return jt;
}

}  // namespace par_detail

// Contribution of one subject with local variables (u, shape_1..shape_ns): value l, gradient g
// (length 1 + ns) and Hessian H (row-major, (1 + ns)^2).
// scratch of n doubles set to 0, on the stack when n <= N and on the heap beyond. The per-subject
// functions below run for every subject at every evaluation of the likelihood; a std::vector there
// meant one heap allocation per subject and evaluation, which cost more than the arithmetic.
template <std::size_t N> class SmallBuf {
 public:
  explicit SmallBuf(std::size_t n) {
    if (n <= N) p_ = s_; else { h_.assign(n, 0.0); p_ = h_.data(); }
    std::fill(p_, p_ + n, 0.0);
  }
  SmallBuf(const SmallBuf&) = delete;
  SmallBuf& operator=(const SmallBuf&) = delete;
  double* data() { return p_; }
  double& operator[](std::size_t i) { return p_[i]; }
  double operator[](std::size_t i) const { return p_[i]; }
 private:
  double s_[N];
  std::vector<double> h_;
  double* p_;
};

inline void par_local_all(const ParSpec& sp, double entry, double t, int d, double u, const double* sh,
                          double& l, double* g, double* H, const AftKeep* keep = nullptr, int i = 0) {
  const int ns = sp.nshape(), q = 1 + ns;
  for (int a = 0; a < q; ++a) { g[a] = 0.0; for (int b = 0; b < q; ++b) H[a * q + b] = 0.0; }
  if (sp.dist == PD_RP) {
    SmallBuf<16> b(ns), db(ns), be(ns), dbe(ns);
    par_detail::rp_basis(sp.knots, std::log(t), b.data(), db.data());
    double s = u, sd = 0.0;
    for (int j = 0; j < ns; ++j) { s += sh[j] * b[j]; sd += sh[j] * db[j]; }
    const double E = std::exp(s);
    double Ee = 0.0;
    if (entry > 0.0) {
      par_detail::rp_basis(sp.knots, std::log(entry), be.data(), dbe.data());
      double se = u; for (int j = 0; j < ns; ++j) se += sh[j] * be[j];
      Ee = std::exp(se);
    }
    if (d && !(sd > 0.0)) { l = -INFINITY; return; }
    l = -E + Ee + (d ? s + std::log(sd) - std::log(t) : 0.0);
    g[0] = (d ? 1.0 : 0.0) - E + Ee;
    H[0] = -E + Ee;
    for (int j = 0; j < ns; ++j) {
      g[1 + j] = (d ? b[j] + db[j] / sd : 0.0) - E * b[j] + Ee * be[j];
      H[1 + j] = H[(1 + j) * q] = -E * b[j] + Ee * be[j];
      for (int k = 0; k <= j; ++k) {
        const double v = (d ? -db[j] * db[k] / (sd * sd) : 0.0) - E * b[j] * b[k] + Ee * be[j] * be[k];
        H[(1 + j) * q + 1 + k] = H[(1 + k) * q + 1 + j] = v;
      }
    }
    return;
  }
  if (sp.dist == PD_PWEXP) {
    const int J = ns + 1;
    SmallBuf<32> tau(J), taue(J);
    const int jt = par_detail::pw_exposure(sp.knots, t, tau.data());
    if (entry > 0.0) par_detail::pw_exposure(sp.knots, entry, taue.data());
    const double E = std::exp(u);
    double A = 0.0;
    SmallBuf<32> ea(J);
    for (int j = 0; j < J; ++j) { ea[j] = std::exp(j ? sh[j - 1] : 0.0) * (tau[j] - taue[j]); A += ea[j]; }
    l = (d ? u + (jt ? sh[jt - 1] : 0.0) : 0.0) - E * A;
    g[0] = (d ? 1.0 : 0.0) - E * A;
    H[0] = -E * A;
    for (int j = 1; j < J; ++j) {
      g[j] = (d && jt == j ? 1.0 : 0.0) - E * ea[j];
      H[j] = H[j * q] = -E * ea[j];
      H[j * q + j] = -E * ea[j];
    }
    return;
  }
  if (sp.dist == PD_GENGAMMA) {
    // first and second derivatives in (mu, log sigma, Q) by central differences of the exact value
    const double x0[3] = {u, sh[0], sh[1]};
    const double hs[3] = {1e-4 * std::exp(sh[0]), 1e-4, 1e-4};
    auto f = [&](double a, double b, double c) { return par_detail::gg_local_value(entry, t, d, a, b, c); };
    auto at = [&](int i, double di, int j, double dj) {
      double x[3] = {x0[0], x0[1], x0[2]};
      x[i] += di; x[j] += dj;
      return f(x[0], x[1], x[2]);
    };
    l = f(x0[0], x0[1], x0[2]);
    if (!std::isfinite(l)) return;
    for (int i = 0; i < 3; ++i) {
      const double up = at(i, hs[i], i, 0.0), dn = at(i, -hs[i], i, 0.0);
      g[i] = (up - dn) / (2.0 * hs[i]);
      H[i * 3 + i] = (up - 2.0 * l + dn) / (hs[i] * hs[i]);
      for (int j = 0; j < i; ++j) {
        const double v = (at(i, hs[i], j, hs[j]) - at(i, hs[i], j, -hs[j]) - at(i, -hs[i], j, hs[j]) + at(i, -hs[i], j, -hs[j]))
                         / (4.0 * hs[i] * hs[j]);
        H[i * 3 + j] = H[j * 3 + i] = v;
      }
    }
    return;
  }
  const Loc o = par_local(sp, entry, t, d, u, ns ? sh[0] : 0.0, keep, i);
  l = o.l; g[0] = o.lu; H[0] = o.luu;
  if (ns) { g[1] = o.ls; H[1] = H[q] = o.lus; H[q + 1] = o.lss; }
}

// Interval-censored contribution log{S(L) - S(R)} (Turnbull 1976; Lindsey & Ryan 1998, Stat Med
// 17:219-238), L = 0 meaning left censoring (S(0) = 1). With a = log S(L), b = log S(R) and r = e^(b - a):
//   l = a + log(1 - r),  dl = (da - r db)/(1 - r),
//   d2l = [(d2a + da da') - r (d2b + db db')]/(1 - r) - dl dl',
// exact from the derivatives of log S at the two end points, so every family keeps its analytic (or,
// for the generalized gamma, its numerical) derivatives.
inline void par_local_ic(const ParSpec& sp, double L, double R, double u, const double* sh, double& l, double* g, double* H) {
  const int q = 1 + sp.nshape();
  SmallBuf<8> ga(q), gb(q);
  SmallBuf<64> Ha(static_cast<std::size_t>(q) * q), Hb(static_cast<std::size_t>(q) * q);
  double a = 0.0, b = 0.0;
  if (L > 0.0) par_local_all(sp, 0.0, L, 0, u, sh, a, ga.data(), Ha.data());
  par_local_all(sp, 0.0, R, 0, u, sh, b, gb.data(), Hb.data());
  if (!std::isfinite(a) || !std::isfinite(b) || !(b < a)) {
    l = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < q; ++i) { g[i] = 0.0; for (int j = 0; j < q; ++j) H[i * q + j] = 0.0; }
    return;
  }
  const double r = std::exp(b - a), om = -std::expm1(b - a);
  l = a + std::log(om);
  for (int i = 0; i < q; ++i) g[i] = (ga[i] - r * gb[i]) / om;
  for (int i = 0; i < q; ++i)
    for (int j = 0; j < q; ++j)
      H[i * q + j] = ((Ha[i * q + j] + ga[i] * ga[j]) - r * (Hb[i * q + j] + gb[i] * gb[j])) / om - g[i] * g[j];
}

// the data of one fit; X row-major n x p, entry may be null. With interval censoring (time2 not null)
// status is the type of observation: 0 right-censored at time, 1 exact at time, 2 in (time, time2],
// 3 left-censored in (0, time2]; with entry e, the contribution is divided by S(e) and a left-censored
// observation lies in (e, time2] (Klein & Moeschberger 2003, sec. 3.5: likelihood conditional on survival to entry).
// Optional modifiers (null: none; results are then those of the model without them):
//   weights   case weights w_i multiplying each contribution (frequency weights);
//   offset    known term added to the linear predictor u_i = b0 + x_i'b + offset_i (ADR-026);
//   V, vuse   n x nv covariates of the shape parameters and nshape x nv 0/1 flags: shape parameter j of
//             subject i is s_j + sum_c vuse[j, c] V[i, c] zeta_jc (the `anc` regression of flexsurv,
//             Jackson 2016, J Stat Softw 70(8), sec. 3.3; strata of the shape; time-varying effects of the
//             spline model, Royston & Parmar 2002, Stat Med 21:2175-2197, sec. 3.2). The zeta parameters
//             follow the shape parameters in theta, shape by shape, columns in order.
struct ParData {
  int n = 0;
  const double* entry = nullptr;
  const double* time = nullptr;
  const int* status = nullptr;
  const double* X = nullptr;
  const double* time2 = nullptr;
  const double* weights = nullptr;
  const double* offset = nullptr;
  int nv = 0;
  const double* V = nullptr;
  const int* vuse = nullptr;
  int nzeta(int ns) const {
    int k = 0;
    if (vuse) for (int j = 0; j < ns * nv; ++j) k += vuse[j] ? 1 : 0;
    return k;
  }
};

inline double par_u(const ParSpec& sp, const double* xrow, const std::vector<double>& th) {
  double u = th[0];
  for (int j = 0; j < sp.p; ++j) u += xrow[j] * th[1 + j];
  return u;
}

struct ParModel {
  ParSpec sp;
  ParData dat;
  int npar() const { return sp.npar() + dat.nzeta(sp.nshape()); }
  // log-likelihood contribution of subject i and its derivatives in the local variables (u, shape_1..ns),
  // weight included; shi receives the shape parameters of the subject. Returns the weight (0: no contribution).
  double local(int i, const std::vector<double>& th, double* shi, double& l, double* g, double* H, const AftKeep* keep = nullptr) const {
    const int p = sp.p, ns = sp.nshape(), q = 1 + ns;
    const double* sh = th.data() + 1 + p;
    const double* xr = dat.X + static_cast<std::size_t>(i) * p;
    double u = par_u(sp, xr, th);
    if (dat.offset) u += dat.offset[i];
    const double* shp = sh;
    if (dat.vuse && dat.nv > 0) {
      int k = sp.npar();
      for (int j = 0; j < ns; ++j) {
        shi[j] = sh[j];
        for (int c = 0; c < dat.nv; ++c)
          if (dat.vuse[j * dat.nv + c]) shi[j] += dat.V[static_cast<std::size_t>(i) * dat.nv + c] * th[k++];
      }
      shp = shi;
    } else {
      for (int j = 0; j < ns; ++j) shi[j] = sh[j];
    }
    const double e = dat.entry ? dat.entry[i] : 0.0;
    if (dat.time2 && dat.status[i] >= 2) {
      par_local_ic(sp, dat.status[i] == 3 ? e : dat.time[i], dat.time2[i], u, shp, l, g, H);
      if (e > 0.0 && std::isfinite(l)) {
        // divide by S(e): subtract log S(e) and its derivatives
        SmallBuf<8> ge(q); SmallBuf<64> He(static_cast<std::size_t>(q) * q);
        double le = 0.0;
        par_local_all(sp, 0.0, e, 0, u, shp, le, ge.data(), He.data());
        l -= le;
        for (int a = 0; a < q; ++a) { g[a] -= ge[a]; for (int b = 0; b < q; ++b) H[a * q + b] -= He[a * q + b]; }
      }
    } else {
      par_local_all(sp, e, dat.time[i], dat.status[i] ? 1 : 0, u, shp, l, g, H, keep, i);
    }
    if (!dat.weights) return 1.0;
    const double w = dat.weights[i];
    if (w == 0.0) { l = 0.0; for (int a = 0; a < q; ++a) { g[a] = 0.0; for (int b = 0; b < q; ++b) H[a * q + b] = 0.0; } return 0.0; }
    l *= w;
    for (int a = 0; a < q; ++a) { g[a] *= w; for (int b = 0; b < q; ++b) H[a * q + b] *= w; }
    return w;
  }
  std::vector<double> log_time, log_entry;          // filled by prepare(); empty: the logarithms are computed at every evaluation
  // logarithms of the times of a two-parameter AFT model with exact times, once per fit
  void prepare() {
    const bool two = sp.aft == 1 && (sp.dist == PD_WEIBULL || sp.dist == PD_LOGNORMAL || sp.dist == PD_LOGLOGISTIC || sp.dist == PD_EXPONENTIAL);
    if (!two || dat.time2) return;
    log_time.resize(dat.n);
    for (int i = 0; i < dat.n; ++i) log_time[i] = std::log(dat.time[i]);
    if (!dat.entry) return;
    log_entry.assign(dat.n, 0.0);
    for (int i = 0; i < dat.n; ++i) if (dat.entry[i] > 0.0) log_entry[i] = std::log(dat.entry[i]);
  }
  void eval(const std::vector<double>& th, Eval& ev, bool hess) const {
    const int P0 = sp.npar(), P = npar(), p = sp.p, ns = sp.nshape(), q = 1 + ns;
    AftKeep keep;
    const AftKeep* kp = nullptr;
    if (!log_time.empty()) {
      keep.log_time = log_time.data(); keep.log_entry = log_entry.data();
      keep.common = P == P0;                        // no covariates on the shape: one sigma for every subject
      if (keep.common && sp.dist != PD_EXPONENTIAL) { keep.sigma = std::exp(th[1 + p]); keep.log_sigma = std::log(keep.sigma); }
      kp = &keep;
    }
    const bool zeta = P > P0;
    ev.ll = 0.0; ev.g.assign(P, 0.0);
    if (hess) { ev.H = Mat(P); }
    std::vector<double> x(p + 1), g(q), H(q * q), shi(ns + 1);
    std::vector<int> zj, zc;                        // shape and column of every zeta parameter
    if (zeta) for (int j = 0; j < ns; ++j) for (int c = 0; c < dat.nv; ++c) if (dat.vuse[j * dat.nv + c]) { zj.push_back(j); zc.push_back(c); }
    double l;
    // index in theta of local variable a = 1..ns (the shape parameters)
    for (int i = 0; i < dat.n; ++i) {
      const double* xr = dat.X + static_cast<std::size_t>(i) * p;
      x[0] = 1.0; for (int j = 0; j < p; ++j) x[j + 1] = xr[j];
      if (local(i, th, shi.data(), l, g.data(), H.data(), kp) == 0.0) continue;
      ev.ll += l;
      if (!std::isfinite(l)) continue;
      for (int a = 0; a <= p; ++a) ev.g[a] += g[0] * x[a];
      for (int a = 1; a < q; ++a) ev.g[p + a] += g[a];
      if (hess) {
        // same products, same order as -H[0] x_a x_b (bit-identical), on contiguous row pointers so that the loop vectorises
        const double h0 = H[0];
        const double* xp = x.data();
        for (int a = 0; a <= p; ++a) {
          const double hx = h0 * xp[a];
          double* Ha = &ev.H(a, 0);
          for (int b = 0; b <= a; ++b) Ha[b] -= hx * xp[b];
          for (int c = 1; c < q; ++c) ev.H(p + c, a) -= H[c] * x[a];
        }
        for (int c = 1; c < q; ++c) for (int e = 1; e <= c; ++e) ev.H(p + c, p + e) -= H[c * q + e];
      }
      if (!zeta) continue;
      // chain rule for zeta_k: d shape_j / d zeta_k = V[i, c_k] when j = j_k
      const double* vr = dat.V + static_cast<std::size_t>(i) * dat.nv;
      for (std::size_t k = 0; k < zj.size(); ++k) {
        const int a = 1 + zj[k];
        const double v = vr[zc[k]];
        ev.g[P0 + k] += g[a] * v;
        if (!hess) continue;
        for (int b = 0; b <= p; ++b) ev.H(P0 + k, b) -= H[a * q] * v * x[b];
        for (int e = 1; e < q; ++e) ev.H(P0 + k, p + e) -= H[a * q + e] * v;
        for (std::size_t k2 = 0; k2 <= k; ++k2) ev.H(P0 + k, P0 + k2) -= H[a * q + 1 + zj[k2]] * v * vr[zc[k2]];
      }
    }
    if (!std::isfinite(ev.ll)) ev.ll = -std::numeric_limits<double>::infinity();
    if (hess) for (int a = 0; a < P; ++a) for (int b = a + 1; b < P; ++b) ev.H(a, b) = ev.H(b, a);
  }
  // score of every subject (weight included), n x P row-major, at th: the terms whose sum is the gradient
  void scores(const std::vector<double>& th, double* S) const {
    const int P0 = sp.npar(), P = npar(), p = sp.p, ns = sp.nshape(), q = 1 + ns;
    std::vector<double> g(q), H(q * q), shi(ns + 1);
    double l;
    for (int i = 0; i < dat.n; ++i) {
      double* s = S + static_cast<std::size_t>(i) * P;
      for (int a = 0; a < P; ++a) s[a] = 0.0;
      if (local(i, th, shi.data(), l, g.data(), H.data()) == 0.0 || !std::isfinite(l)) continue;
      const double* xr = dat.X + static_cast<std::size_t>(i) * p;
      s[0] = g[0];
      for (int j = 0; j < p; ++j) s[1 + j] = g[0] * xr[j];
      for (int a = 1; a < q; ++a) s[p + a] = g[a];
      if (P == P0) continue;
      int k = P0;
      for (int j = 0; j < ns; ++j)
        for (int c = 0; c < dat.nv; ++c)
          if (dat.vuse[j * dat.nv + c]) s[k++] = g[1 + j] * dat.V[static_cast<std::size_t>(i) * dat.nv + c];
    }
  }
};

// Starting values from the exponential model, whose maximum likelihood estimate is closed form:
// rate = events / total time at risk (weighted sums with case weights). The shape starts at the value
// that reduces each family to (or near) the exponential; with an offset the intercept is moved by the
// weighted mean offset; the zeta parameters start at 0.
inline std::vector<double> par_start(const ParSpec& sp, const ParData& dat) {
  double D = 0, T = 0, W = 0, O = 0;
  for (int i = 0; i < dat.n; ++i) {
    const double w = dat.weights ? dat.weights[i] : 1.0;
    D += w * (dat.status[i] ? 1.0 : 0.0); T += w * (dat.time[i] - (dat.entry ? dat.entry[i] : 0.0));
    if (dat.offset) { W += w; O += w * dat.offset[i]; }
  }
  const double rate = std::max(D, 0.5) / std::max(T, 1e-300);
  std::vector<double> th(sp.npar() + dat.nzeta(sp.nshape()), 0.0);
  if (sp.dist == PD_RP) th[1 + sp.p] = 1.0;               // gamma1 = 1: the exponential model
  if (sp.aft == 0) th[0] = std::log(rate);
  else if (sp.dist == PD_EXPONENTIAL || sp.dist == PD_WEIBULL) th[0] = -std::log(rate);
  else th[0] = -std::log(rate) + std::log(std::log(2.0));     // median of the exponential
  if (dat.offset && W > 0.0) th[0] -= O / W;
  return th;
}

// Newton-Raphson with step halving; when the information is not positive definite (far from the
// maximum), a Levenberg-Marquardt ridge is added to it (More 1978, Lecture Notes in Math 630:105-116).
template <class M> FitResult par_newton(const M& m, std::vector<double> th, int max_iter, double tol) {
  FitResult r;
  const std::size_t P = th.size();
  Eval ev, evt;
  m.eval(th, ev, true);
  r.ll_init = ev.ll;
  if (!std::isfinite(ev.ll)) { r.flags |= FIT_NONFINITE; r.beta = th; r.ll = ev.ll; return r; }
  std::vector<double> step(P), trial(P);
  for (int it = 1; it <= max_iter; ++it) {
    r.iterations = it;
    double lambda = 0.0;
    bool ok = false;
    for (int k = 0; k < 30 && !ok; ++k) {
      Mat L = ev.H;
      if (lambda > 0) for (std::size_t j = 0; j < P; ++j) L(j, j) += lambda * std::fmax(std::fabs(ev.H(j, j)), 1.0);
      if (cholesky(L)) { step = ev.g; chol_solve(L, step); ok = true; }
      else lambda = lambda == 0.0 ? 1e-6 : lambda * 10.0;
    }
    if (!ok) { r.flags |= FIT_INFO_NOT_PD; break; }
    double scale = 1.0; bool accepted = false;
    for (int h = 0; h < 50; ++h) {
      for (std::size_t j = 0; j < P; ++j) trial[j] = th[j] + scale * step[j];
      m.eval(trial, evt, true);
      if (std::isfinite(evt.ll) && evt.ll >= ev.ll - 1e-13 * (std::fabs(ev.ll) + 1.0)) { accepted = true; break; }
      scale *= 0.5;
    }
    if (!accepted) { r.flags |= FIT_NONFINITE; break; }
    const double ll_old = ev.ll;
    r.last_step.assign(P, 0.0);
    for (std::size_t j = 0; j < P; ++j) r.last_step[j] = scale * step[j];
    th = trial;
    std::swap(ev, evt);
    double gmax = 0.0;
    for (double gj : ev.g) gmax = std::fmax(gmax, std::fabs(gj));
    if (lambda == 0.0 && std::fabs(ev.ll - ll_old) <= tol * (std::fabs(ev.ll) + tol) && gmax < 1e-3) { r.converged = true; break; }
  }
  if (!r.converged && r.flags == FIT_OK) r.flags |= FIT_MAX_ITER;
  r.beta = th; r.ll = ev.ll;
  for (double gj : ev.g) r.grad_maxabs = std::fmax(r.grad_maxabs, std::fabs(gj));
  Mat L = ev.H;
  if (cholesky(L)) r.var = chol_inverse(L); else r.flags |= FIT_INFO_NOT_PD;
  return r;
}

// ------------------------------------------------------------------------------------------------
// quantities of a fitted model at covariate row x
// ------------------------------------------------------------------------------------------------
struct ParQ { double H, logh; };           // cumulative hazard and log hazard

// parameters of one subject: those of the model, with the per-subject shifts of the shape parameters when sp.anc is set
// (shape_j(x) = s_j + a_j(x); Jackson 2016, J Stat Softw 70(8), sec. 3.3)
inline const std::vector<double>& par_theta_row(const ParSpec& sp, const std::vector<double>& th, const double* xrow, std::vector<double>& buf) {
  if (!sp.anc) return th;
  buf = th;
  for (int j = 0; j < sp.nshape(); ++j) buf[1 + sp.p + j] += xrow[sp.p + j];
  return buf;
}

inline ParQ par_hazard(const ParSpec& sp, const std::vector<double>& th_model, const double* xrow, double t);

// proportional odds and additive hazards: the baseline is evaluated with the covariate coefficients set to zero and z applied afterwards
inline double par_link_z(const ParSpec& sp, const std::vector<double>& th, const double* xrow, ParSpec& base, std::vector<double>& th0) {
  base = sp; base.link = 0;
  th0 = th;
  double z = 0.0;
  for (int j = 0; j < sp.p; ++j) { z += th[1 + j] * xrow[j]; th0[1 + j] = 0.0; }
  return z;
}

inline ParQ par_hazard(const ParSpec& sp, const std::vector<double>& th_model, const double* xrow, double t) {
  using namespace par_detail;
  if (sp.link != 0) {
    ParSpec base; std::vector<double> th0;
    const double z = par_link_z(sp, th_model, xrow, base, th0);
    const ParQ b = par_hazard(base, th0, xrow, t);
    ParQ q;
    if (sp.link == 1) {          // H = log{1 + e^z (e^{H0} - 1)}, h = h0 e^z / {e^{-H0} + e^z (1 - e^{-H0})}
      const double e = std::exp(z), d = std::exp(-b.H) - e * std::expm1(-b.H);
      q.H = b.H < 30.0 ? std::log1p(e * std::expm1(b.H)) : b.H + std::log(d);
      q.logh = b.logh + z - std::log(d);
    } else {                     // H = H0 + z t, h = h0 + z (non-negative: checked by the caller, sim::additive_bad_row)
      q.H = b.H + z * (t > 0.0 ? t : 0.0);
      const double h = std::exp(b.logh) + z;
      q.logh = h > 0.0 ? std::log(h) : -INFINITY;
    }
    return q;
  }
  std::vector<double> buf;
  const std::vector<double>& th = par_theta_row(sp, th_model, xrow, buf);
  const double u = par_u(sp, xrow, th);
  if (sp.dist == PD_GENGAMMA) {
    const double* sh = th.data() + 1 + sp.p;
    ParQ q;
    if (!(t > 0.0)) { q.H = 0.0; q.logh = -INFINITY; return q; }
    const double sigma = std::exp(sh[0]), y = std::log(t), w = (y - u) / sigma;
    const double lS = gg_logS(w, sh[1]);
    q.H = -lS; q.logh = gg_logf(w, sh[1]) - sh[0] - y - lS;
    return q;
  }
  if (sp.dist == PD_RP || sp.dist == PD_PWEXP) {
    const int ns = sp.nshape();
    const double* sh = th.data() + 1 + sp.p;
    ParQ q;
    if (sp.dist == PD_PWEXP) {
      std::vector<double> tau(ns + 1);
      const int jt = pw_exposure(sp.knots, std::fmax(t, 0.0), tau.data());
      double A = 0.0;
      for (int j = 0; j <= ns; ++j) A += std::exp(j ? sh[j - 1] : 0.0) * tau[j];
      q.H = std::exp(u) * A;
      q.logh = u + (t > 0.0 && jt ? sh[jt - 1] : 0.0);
      return q;
    }
    if (!(t > 0.0)) {                     // linear in log t below the first knot: H = exp(u) t^gamma1
      q.H = 0.0;
      q.logh = sh[0] < 1.0 ? INFINITY : (sh[0] > 1.0 ? -INFINITY : u + std::log(sh[0]));
      return q;
    }
    std::vector<double> b(ns), db(ns);
    rp_basis(sp.knots, std::log(t), b.data(), db.data());
    double sv = u, sd = 0.0;
    for (int j = 0; j < ns; ++j) { sv += sh[j] * b[j]; sd += sh[j] * db[j]; }
    q.H = std::exp(sv);
    q.logh = sd > 0.0 ? sv + std::log(sd) - std::log(t) : -INFINITY;
    return q;
  }
  const double s = sp.has_shape() ? th[sp.npar() - 1] : 0.0;
  ParQ q;
  if (!(t > 0.0)) {                       // at time zero: H = 0, and the hazard is its limit as t -> 0
    q.H = 0.0;
    const double k = sp.aft == 0 ? std::exp(s) : (sp.dist == PD_EXPONENTIAL ? 1.0 : std::exp(-s));   // power of t near zero, minus one
    if (sp.aft == 0 && sp.dist != PD_WEIBULL) q.logh = u;                       // exponential, Gompertz: h(0) = exp(eta)
    else if (sp.aft == 1 && sp.dist == PD_LOGNORMAL) q.logh = -INFINITY;        // lognormal hazard starts at zero
    else if (k < 1.0) q.logh = INFINITY;
    else if (k > 1.0) q.logh = -INFINITY;
    else q.logh = sp.aft == 0 ? u + s : -u;                                     // shape exactly one: exponential
    return q;
  }
  if (sp.aft == 0) {
    double A, As, Ass, L, Ls, Lss;
    ph_cumhaz(sp.dist, t, s, A, As, Ass); ph_loghaz(sp.dist, t, s, L, Ls, Lss);
    q.H = std::exp(u) * A; q.logh = u + L;
    return q;
  }
  const double sigma = sp.dist == PD_EXPONENTIAL ? 1.0 : std::exp(s), y = std::log(t), w = (y - u) / sigma;
  double g, g1, g2, G, G1, G2;
  aft_error(sp.dist, w, g, g1, g2, G, G1, G2);
  q.H = -G; q.logh = g - G - std::log(sigma) - y;
  return q;
}

// inverse standard normal distribution function: Acklam's rational approximation refined by one
// Halley step (Acklam 2003; the refinement gives full double precision).
inline double qnorm_std(double p) {
  if (!(p > 0.0)) return -INFINITY;
  if (!(p < 1.0)) return INFINITY;
  static const double a[] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00};
  static const double b[] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01};
  static const double c[] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00};
  static const double d[] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00};
  double x;
  if (p < 0.02425) { const double q = std::sqrt(-2 * std::log(p)); x = (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1); }
  else if (p > 1 - 0.02425) { const double q = std::sqrt(-2 * std::log1p(-p)); x = -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1); }
  else { const double q = p - 0.5, r = q * q; x = (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1); }
  const double e = 0.5 * std::erfc(-x / std::sqrt(2.0)) - p;
  const double u = e * 2.5066282746310002 * std::exp(x * x / 2);
  return x - u / (1 + x * u / 2);
}

// the quantile of the parametric families with a closed form at the location u; thr: the parameter row of the subject
inline double par_quantile_closed(const ParSpec& sp, const std::vector<double>& thr, double u, double prob) {
  const double s = sp.has_shape() ? thr[sp.npar() - 1] : 0.0;
  const double Hq = -std::log1p(-prob);
  if (sp.aft == 0) {
    const double h = Hq / std::exp(u);
    if (sp.dist == PD_EXPONENTIAL) return h;
    if (sp.dist == PD_WEIBULL) return std::pow(h, std::exp(-s));
    if (std::fabs(s) < 1e-12) return h;
    const double a = 1.0 + s * h;
    return a > 0.0 ? std::log(a) / s : INFINITY;
  }
  const double sigma = sp.dist == PD_EXPONENTIAL ? 1.0 : std::exp(s);
  double w;
  if (sp.dist == PD_EXPONENTIAL || sp.dist == PD_WEIBULL) w = std::log(Hq);
  else if (sp.dist == PD_LOGNORMAL) w = qnorm_std(prob);
  else w = std::log(prob / (1.0 - prob));
  return std::exp(u + sigma * w);
}

// time at which the survival function equals 1 - prob (Inf if never reached)
inline double par_quantile(const ParSpec& sp, const std::vector<double>& th, const double* xrow, double prob) {
  if (sp.link == 1 && sp.dist != PD_RP && sp.dist != PD_PWEXP) {      // the baseline quantile at the probability with the odds divided by e^z
    double z = 0.0;                                                   // as par_link_z, without its copies (one call per subject)
    for (int j = 0; j < sp.p; ++j) z += th[1 + j] * xrow[j];
    std::vector<double> buf;
    const std::vector<double>& thr = par_theta_row(sp, th, xrow, buf);
    return par_quantile_closed(sp, thr, th[0], prob / (prob + (1.0 - prob) * std::exp(z)));
  }
  if (sp.link == 2 || sp.dist == PD_RP || sp.dist == PD_PWEXP || sp.dist == PD_GENGAMMA) {
    // H is increasing in t: bisection on log t for H(t) = -log(1 - prob)
    const double Hq = -std::log1p(-prob);
    double lo = -40.0, hi = 40.0;
    if (par_hazard(sp, th, xrow, std::exp(hi)).H < Hq) return INFINITY;
    if (par_hazard(sp, th, xrow, std::exp(lo)).H > Hq) return 0.0;
    for (int it = 0; it < 200 && hi - lo > 1e-14; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (par_hazard(sp, th, xrow, std::exp(mid)).H < Hq) lo = mid; else hi = mid;
    }
    return std::exp(0.5 * (lo + hi));
  }
  std::vector<double> buf;
  const std::vector<double>& thr = par_theta_row(sp, th, xrow, buf);
  const double u = par_u(sp, xrow, thr);
  return par_quantile_closed(sp, thr, u, prob);
}


// Cumulative incidence F_k(t) = int_0^t h_k(u) S(u) du, S(u) = exp(-sum_j H_j(u)), of every cause
// at increasing times t_1 < ... < t_m for one covariate row (Prentice et al. 1978; Kalbfleisch &
// Prentice 2002, Sec. 8.2). Each interval between consecutive times is cut into pieces of length at
// most tmax / panels and integrated by 20-point Gauss-Legendre, all causes at the same nodes. When a
// hazard is unbounded at zero (Weibull shape below one) the first piece is graded geometrically
// towards zero (see origin below). Every piece [a, b] is checked against the identity sum_k {F_k(b) - F_k(a)} = S(a) - S(b)
// (Kalbfleisch & Prentice 2002, Sec. 8.2): when the two sides differ by more than 1e-11 (a survival
// function that falls steeply inside the piece, or a hazard with an unbounded derivative at zero) the
// first piece is graded towards zero and any other piece is halved, until the identity holds
// (numerical method; at most 40 halvings of a piece and 4000 per call). out: m x K row-major; surv: m.
// With from > 0 everything is conditional on being event-free at from: S(u) = exp{-(H(u) - H(from))}, F_k(t) the integral from there.
// area, when given (m), receives int_from^t S(u) du at the same nodes.
inline bool par_singular_at_zero(const ParSpec& sp, const std::vector<double>& th) {
  if (!sp.has_shape()) return false;
  if (sp.anc) return true;                               // the shape differs between subjects: always grade the first piece
  if (sp.dist == PD_RP) return th[1 + sp.p] < 1.0;
  if (sp.dist == PD_GENGAMMA) return true;               // depends on sigma and Q: always grade the first piece
  if (sp.dist == PD_PWEXP) return false;
  const double s = th[sp.npar() - 1];
  if (sp.aft == 0) return sp.dist == PD_WEIBULL && s < 0.0;
  return (sp.dist == PD_WEIBULL || sp.dist == PD_LOGLOGISTIC) && s > 0.0;
}
inline void par_cif(int K, const ParSpec* sp, const std::vector<double>* th, const double* const* xrow,
                    int m, const double* times, double tmax, double* out, double* surv, double from = 0.0, double* area = nullptr,
                    double panels = 50.0) {
  std::vector<double> acc(K, 0.0), hz(K);
  double mass = 0.0, H0 = 0.0;
  bool singular = false;
  for (int k = 0; k < K; ++k) singular = singular || par_singular_at_zero(sp[k], th[k]);
  const double* gx = par_detail::gl20_nodes(); const double* gw = par_detail::gl20_weights();
  // add w * h_k(u) S(u) for every cause
  auto node = [&](double u, double w) {
    if (!(u > 0.0) || w == 0.0) return;
    double H = 0.0;
    for (int k = 0; k < K; ++k) { const ParQ q = par_hazard(sp[k], th[k], xrow[k], u); H += q.H; hz[k] = q.logh; }
    const double S = std::exp(-(H - H0));
    if (S == 0.0) return;
    mass += w * S;
    for (int k = 0; k < K; ++k) acc[k] += w * std::exp(hz[k]) * S;
  };
  auto piece = [&](double a, double b) {
    const double c = 0.5 * (a + b), h = 0.5 * (b - a);
    for (int i = 0; i < 10; ++i) { node(c - h * gx[i], h * gw[i]); node(c + h * gx[i], h * gw[i]); }
  };
  auto Htot = [&](double u) { double H = 0; for (int j = 0; j < K; ++j) H += par_hazard(sp[j], th[j], xrow[j], u).H; return H; };
  // [0, b]: geometric pieces [b 4^-(j+1), b 4^-j] until the total cumulative hazard at the lower end c is below 1e-7; [0, c] holds
  // the probability 1 - S(c), exactly, which is shared among the causes in proportion to H_k(c). Since S(u) lies in [S(c), 1] there,
  // the error of a share is at most H_k(c) {1 - S(c)} <= 1e-14. No assumption on the order of the singularity of a hazard at zero.
  std::vector<double> Hk(K);
  auto origin = [&](double b) {
    double hi = b, H = 0.0;
    for (int j = 0; j < 400; ++j) {
      const double lo = hi * 0.25;
      piece(lo, hi); hi = lo;
      if (!(Htot(hi) >= 1e-7) || hi < 1e-290) break;
    }
    for (int k = 0; k < K; ++k) { Hk[k] = par_hazard(sp[k], th[k], xrow[k], hi).H; H += Hk[k]; }
    if (std::isfinite(H)) mass += hi * (0.5 * (1.0 + std::exp(-H)));
    if (H > 0.0 && std::isfinite(H)) {
      const double total = -std::expm1(-H);
      for (int k = 0; k < K; ++k) acc[k] += total * (Hk[k] / H);
    }
  };
  if (from > 0.0) H0 = Htot(from);
  auto Ssum = [&](double u) { return std::exp(-(Htot(u) - H0)); };
  int budget = 4000;
  // one piece with total cumulative hazards Ha, Hb at its ends, refined until the identity holds
  auto checked = [&](auto&& self, double a, double b, double Ha, double Hb, int depth) -> void {
    const std::vector<double> before(acc);
    const double mass_before = mass;
    const double want = std::exp(-(Ha - H0)) * -std::expm1(-(Hb - Ha));
    auto holds = [&]() { double got = 0.0; for (int k = 0; k < K; ++k) got += acc[k] - before[k]; return !(std::fabs(got - want) > 1e-11); };
    const bool graded = a == 0.0 && singular;
    if (graded) origin(b); else piece(a, b);
    if (holds()) return;
    if (a == 0.0 && !graded) { acc = before; mass = mass_before; origin(b); if (holds()) return; }
    if (depth >= 40 || budget <= 0) return;
    --budget;
    acc = before;
    mass = mass_before;
    const double mid = 0.5 * (a + b), Hm = Htot(mid);
    self(self, a, mid, Ha, Hm, depth + 1);
    self(self, mid, b, Hm, Hb, depth + 1);
  };
  const double plen = tmax > 0 ? tmax / panels : 1.0;
  // the hazard of a piecewise exponential model jumps at its cut points, and the third derivative of a spline log cumulative hazard
  // jumps at its knots (stated on the log-time scale): integrate up to these points exactly
  std::vector<double> breaks;
  for (int k = 0; k < K; ++k) {
    if (sp[k].dist == PD_PWEXP) breaks.insert(breaks.end(), sp[k].knots.begin(), sp[k].knots.end());
    if (sp[k].dist == PD_RP) for (double x : sp[k].knots) breaks.push_back(std::exp(x));
  }
  std::sort(breaks.begin(), breaks.end());
  auto segment = [&](double a0, double b0) {
    const int np = std::max(1, static_cast<int>(std::ceil((b0 - a0) / plen)));
    const double len = (b0 - a0) / np;
    double Ha = a0 > 0.0 ? Htot(a0) : 0.0;
    for (int q = 0; q < np; ++q) {
      const double a = a0 + q * len, b = q == np - 1 ? b0 : a + len;
      const double Hb = Htot(b);
      checked(checked, a, b, Ha, Hb, 0);
      Ha = Hb;
    }
  };
  double prev = from;
  for (int i = 0; i < m; ++i) {
    const double t = times[i];
    if (t > prev) {
      double a0 = prev;
      for (double c : breaks) if (c > a0 && c < t) { segment(a0, c); a0 = c; }
      segment(a0, t);
      prev = t;
    }
    if (area) area[i] = mass;
    for (int k = 0; k < K; ++k) out[static_cast<std::size_t>(i) * K + k] = acc[k];
    if (surv) surv[i] = Ssum(t);
  }
}

// Restricted mean survival time int_0^t S(u) du of one model at row x (Royston & Parmar 2013, BMC Med Res Methodol 13:152, eq. 1)
// at increasing horizons t_1 < ... < t_m; numerical method. Panels of length at most tmax / 50, broken at the cut points of a
// piecewise exponential model and at the knots of a spline, are integrated by 20-point Gauss-Legendre. A panel in which the
// cumulative hazard grows by more than 2 is halved until it does not (S falls steeply inside it). The first panel of a model with a
// shape parameter, whose S may have an unbounded derivative at zero, is graded geometrically towards zero until H(c) < 1e-10; on
// [0, c] the integral is c {1 - H(c) / (k + 1)}, k = log{H(c) / H(c/4)} / log 4 the local power of H (S = 1 - H + O(H^2), exact to
// that order when H is a power of u; the neglected term is of the order c H(c)^2).
inline void par_rmst_at(const ParSpec& sp, const std::vector<double>& th, const double* xrow, int m, const double* times, double tmax,
                        double* out) {
  auto H = [&](double u) { return par_hazard(sp, th, xrow, u).H; };
  auto S = [&](double u) { return std::exp(-par_hazard(sp, th, xrow, u).H); };
  double acc = 0.0;
  int budget = 4000;
  auto panel = [&](auto&& self, double a, double b, double Ha, double Hb, int depth) -> void {
    if (Ha > 745.0) return;                              // S is zero in double precision
    if (Hb - Ha > 2.0 && depth < 60 && budget > 0) {
      --budget;
      const double mid = 0.5 * (a + b), Hm = H(mid);
      self(self, a, mid, Ha, Hm, depth + 1);
      self(self, mid, b, Hm, Hb, depth + 1);
      return;
    }
    acc += par_detail::gl20(S, a, b);
  };
  std::vector<double> breaks;
  if (sp.dist == PD_PWEXP) breaks = sp.knots;
  if (sp.dist == PD_RP) for (double x : sp.knots) breaks.push_back(std::exp(x));
  const bool grade = sp.has_shape() && sp.dist != PD_PWEXP;
  const double plen = tmax > 0.0 ? tmax / 50.0 : 1.0;
  auto segment = [&](double a0, double b0) {
    const int np = std::max(1, static_cast<int>(std::ceil((b0 - a0) / plen - 1e-9)));
    double Ha = a0 > 0.0 ? H(a0) : 0.0;
    for (int q = 0; q < np; ++q) {
      const double a = a0 + (b0 - a0) * q / np, b = q == np - 1 ? b0 : a0 + (b0 - a0) * (q + 1) / np;
      const double Hb = H(b);
      if (a == 0.0 && grade) {
        double hi = b, Hh = Hb;
        for (int j = 0; j < 400; ++j) {
          const double lo = hi * 0.25, Hl = H(lo);
          panel(panel, lo, hi, Hl, Hh, 0);
          hi = lo; Hh = Hl;
          if (!(Hh >= 1e-10) || hi < 1e-290) break;
        }
        const double Hq = H(0.25 * hi), k = Hq > 0.0 && Hq < Hh ? std::log(Hh / Hq) / std::log(4.0) : 1.0;
        acc += hi * (1.0 - Hh / (k + 1.0));
      } else panel(panel, a, b, Ha, Hb, 0);
      Ha = Hb;
    }
  };
  double prev = 0.0;
  for (int i = 0; i < m; ++i) {
    const double t = times[i];
    if (t > prev) {
      double a0 = prev;
      for (double c : breaks) if (c > a0 && c < t) { segment(a0, c); a0 = c; }
      segment(a0, t);
      prev = t;
    }
    out[i] = acc;
  }
}

inline double par_rmst(const ParSpec& sp, const std::vector<double>& th, const double* xrow, double tau) {
  if (!(tau > 0)) return 0.0;
  double v = 0.0;
  par_rmst_at(sp, th, xrow, 1, &tau, tau, &v);
  return v;
}

// Mean survival time E(T) = int_0^inf S(t) dt (Collett 2015, Modelling Survival Data in Medical Research, 3rd ed., sec. 5.1).
// Closed forms where the family has one, with u the linear predictor and sigma = exp(shape):
//   exponential PH e^(-u), AFT e^u; Weibull PH (H = e^u t^k, k = e^shape) e^(-u/k) Gamma(1 + 1/k), AFT e^u Gamma(1 + sigma);
//   log-normal e^(u + sigma^2/2); log-logistic e^u sigma pi / sin(sigma pi) for sigma < 1, else infinite (Klein & Moeschberger
//   2003, Survival Analysis, 2nd ed., sec. 2.5, Table 2.2); generalized gamma (Prentice 1974, Biometrika 61:539-544,
//   W = log(Q^2 G)/Q, G ~ Gamma(1/Q^2)): E(T) = e^u (Q^2)^(sigma/Q) Gamma(1/Q^2 + sigma/Q) / Gamma(1/Q^2), infinite when
//   1/Q^2 + sigma/Q <= 0, log-normal at Q = 0. For k = 1/Q^2 > 1e3 the log of the gamma ratio is taken from Stirling's
//   series (Abramowitz & Stegun 1964, 6.1.41) written so that the terms of order 1/Q cancel analytically:
//   log E(T) = u + (k + a - 1/2) log(1 + r) - a + {1/(1 + r) - 1}/(12 k), a = sigma/Q, r = sigma Q (error O(k^-3)).
//   Piecewise exponential: the exact integral over the pieces, sum_j S(c_(j-1)) {1 - e^(-lambda_j (c_j - c_(j-1)))}/lambda_j,
//   the last piece open (S(c_J)/lambda_J).
// Otherwise (Gompertz and spline, whose tails are light) the integral is taken on the log-time scale,
// int S(e^y) e^y dy, by 20-point Gauss-Legendre on blocks of y around the log median m: width 1 below m - 3, 0.25 from m - 3
// to m + 10, 1 beyond; from m - 40 (the part below is at most e^(m - 40)) until a block adds less than 1e-15 of the sum while
// the integrand decreases. +inf when S has a plateau (median infinite) or the tail does not decay before y = min(m + 400, 700).
inline double par_mean(const ParSpec& sp, const std::vector<double>& th, const double* xrow) {
  if (sp.dist == PD_EXPONENTIAL || sp.dist == PD_WEIBULL || sp.dist == PD_LOGNORMAL || sp.dist == PD_LOGLOGISTIC ||
      sp.dist == PD_GENGAMMA) {
    const double u = par_u(sp, xrow, th);
    const double* sh = th.data() + 1 + sp.p;
    if (sp.dist == PD_EXPONENTIAL) return sp.aft ? std::exp(u) : std::exp(-u);
    const double sg = std::exp(sh[0]);
    if (sp.dist == PD_WEIBULL) return sp.aft ? std::exp(u + std::lgamma(1.0 + sg)) : std::exp(-u / sg + std::lgamma(1.0 + 1.0 / sg));
    if (sp.dist == PD_LOGNORMAL) return std::exp(u + 0.5 * sg * sg);
    if (sp.dist == PD_LOGLOGISTIC) {
      if (!(sg < 1.0)) return INFINITY;
      const double kPi = 3.14159265358979323846;
      return std::exp(u) * sg * kPi / std::sin(sg * kPi);
    }
    const double Q = sh[1];
    if (std::fabs(Q) < 1e-8) return std::exp(u + 0.5 * sg * sg);
    const double k = 1.0 / (Q * Q), a = k + sg / Q;
    if (!(a > 0.0)) return INFINITY;
    if (k > 1e3) {
      const double b = sg / Q, r = sg * Q;
      return std::exp(u + (k + b - 0.5) * std::log1p(r) - b + (1.0 / (1.0 + r) - 1.0) / (12.0 * k));
    }
    return std::exp(u + (sg / Q) * std::log(Q * Q) + std::lgamma(a) - std::lgamma(k));
  }
  if (sp.dist == PD_PWEXP) {
    const double u = par_u(sp, xrow, th);
    const double* sh = th.data() + 1 + sp.p;
    const int J = static_cast<int>(sp.knots.size()) + 1;
    double H = 0.0, sum = 0.0, lo = 0.0;
    for (int j = 0; j < J; ++j) {
      const double lam = std::exp(u + (j ? sh[j - 1] : 0.0));
      if (j == J - 1) { sum += std::exp(-H) / lam; break; }
      const double len = sp.knots[j] - lo;
      sum += std::exp(-H) * (-std::expm1(-lam * len)) / lam;
      H += lam * len; lo = sp.knots[j];
    }
    return sum;
  }
  const double med = par_quantile(sp, th, xrow, 0.5);
  if (!(med < INFINITY)) return INFINITY;
  if (!(med > 0.0)) return std::numeric_limits<double>::quiet_NaN();
  const double m = std::log(med), ytop = std::fmin(m + 400.0, 700.0);
  auto f = [&](double y) { const double t = std::exp(y); return std::exp(-par_hazard(sp, th, xrow, t).H + y); };
  double sum = 0.0, y = m - 40.0;
  while (y < ytop) {
    const double w = y < m - 3.0 ? 1.0 : (y < m + 10.0 ? 0.25 : 1.0);
    const double b = par_detail::gl20(f, y, y + w);
    if (!std::isfinite(b)) return std::numeric_limits<double>::quiet_NaN();
    sum += b; y += w;
    if (y > m + 10.0 && b < 1e-15 * sum && f(y) <= f(y - w)) return sum;
  }
  return INFINITY;
}

// Standard errors by the delta method with a central-difference gradient of the predicted quantity
// in the parameters: se^2 = g' V g. q(theta) returns the quantity; h_j = 1e-5 max(1, |theta_j|).
template <class Q> double delta_se(Q&& q, std::vector<double> th, const std::vector<double>& V) {
  const std::size_t P = th.size();
  std::vector<double> g(P);
  for (std::size_t j = 0; j < P; ++j) {
    const double h = 1e-5 * std::fmax(1.0, std::fabs(th[j])), keep = th[j];
    th[j] = keep + h; const double up = q(th);
    th[j] = keep - h; const double dn = q(th);
    th[j] = keep;
    g[j] = (up - dn) / (2.0 * h);
  }
  double v = 0.0;
  for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b) v += g[a] * V[a * P + b] * g[b];
  return v >= 0.0 ? std::sqrt(v) : std::numeric_limits<double>::quiet_NaN();
}

}  // namespace survcore
