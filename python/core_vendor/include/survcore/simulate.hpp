// survcore: generation of survival and competing-risks data with known truth (stage SIM1, docs/SIMULATE_DESIGN.md).
//
// Cause-specific generator (this file, part A). The competing-risks process is determined by its cause-specific hazards
//   Beyersmann, Latouche, Buchholz & Schumacher (2009), Stat Med 28:956-971, sec. 3.1-3.2:
//   1. specify the cause-specific hazards h_k(t | x); 2. draw the survival time T from the all-cause hazard sum_k h_k, that is
//   solve H(T) = -log U with H = sum_k H_k (inversion method, their sec. 4.5: numerical inversion); 3. draw the cause k with
//   probability h_k(T) / sum_j h_j(T) (eq. (2)); 4. draw a censoring time independently (as in ordinary survival data).
// One event type is the case K = 1 (step 3 is void). The hazards H_k are those of the package's own parametric models
//   (parametric.hpp: exponential, Weibull, Gompertz, log-normal, log-logistic, generalised gamma, Royston-Parmar, piecewise
//   exponential; PH or AFT), so data and fit share one parametrisation; the parameter vector of a cause is (u0, b_1..b_p, shape...)
//   on the estimation scale of parsurv() (par_u).
// Censoring: independent, from one parametric model of the same families (covariates optional), and administrative at time tau.
// Truth: cumulative incidence and survival of the generating model (par_cif, Gauss-Legendre quadrature of h_k S) and the
//   restricted mean of the survival function (composite Gauss-Legendre).
//
// Random numbers (ADR-008): one seed per subject is drawn from the index source of the core (R's generator when installed, else
//   splitmix64 from the seed of the call; Steele, Lea & Flood 2014, OOPSLA), and the uniforms of the subject come from splitmix64
//   started at that seed, so the data of the first m subjects do not depend on n. Layout and bookkeeping only; no new estimator.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "compare.hpp"
#include "parametric.hpp"
#include "summaries.hpp"

namespace survcore {
namespace sim {

inline double unif(std::uint64_t& s) { return (static_cast<double>(splitmix64(s) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }

// of each piece of a piecewise exponential baseline: H0 at its start, its rate relative to the first and the logarithm of the rate
struct PwTable { std::vector<double> before, rate, logr; };

struct CsModel {
  int K = 1;                                    // number of causes
  std::vector<ParSpec> sp;                      // one specification per cause
  std::vector<std::vector<double>> th;          // parameters of each cause, length sp[k].npar()
  std::vector<int> xoff;                        // first covariate column of each cause
  std::vector<PwTable> pw;                      // set by prepare(); without it, or for an empty table, the general formulas are used
};

// the tables of the piecewise exponential causes with proportional hazards and one set of rates (Friedman 1982, Ann Stat 10:101-113: H0(t) =
// sum_j rate_j x exposure of [0, t] in piece j; the sum over the complete pieces is kept): O(log J) per evaluation in place of J exponentials
inline void prepare(CsModel& m) {
  m.pw.assign(m.K, PwTable());
  for (int k = 0; k < m.K; ++k) {
    const ParSpec& sp = m.sp[k];
    if (sp.dist != PD_PWEXP || sp.link != 0 || sp.anc) continue;
    const double* sh = m.th[k].data() + 1 + sp.p;
    PwTable& w = m.pw[k];
    double A = 0.0, lo = 0.0;
    for (std::size_t j = 0; j <= sp.knots.size(); ++j) {
      w.logr.push_back(j ? sh[j - 1] : 0.0); w.rate.push_back(std::exp(w.logr.back())); w.before.push_back(A);
      if (j < sp.knots.size()) { A += w.rate[j] * (sp.knots[j] - lo); lo = sp.knots[j]; }
    }
  }
}

inline bool has_table(const CsModel& m, int k) { return !m.pw.empty() && !m.pw[k].rate.empty(); }

// par_hazard() of cause k at time t
inline ParQ cause_hazard(const CsModel& m, int k, const double* xrow, double t) {
  const double* x = xrow + m.xoff[k];
  if (!has_table(m, k) || !(t > 0.0) || !std::isfinite(t)) return par_hazard(m.sp[k], m.th[k], x, t);
  const PwTable& w = m.pw[k];
  const std::vector<double>& c = m.sp[k].knots;
  const std::size_t j = static_cast<std::size_t>(std::lower_bound(c.begin(), c.end(), t) - c.begin());
  const double u = par_u(m.sp[k], x, m.th[k]);
  ParQ q;
  q.H = std::exp(u) * (w.before[j] + w.rate[j] * (t - (j ? c[j - 1] : 0.0)));
  q.logh = u + w.logr[j];
  return q;
}

// cumulative hazard of the whole model at t (sum over the causes) and its derivative with respect to log t, sum_k h_k(t) t
inline void total_cumhaz(const CsModel& m, const double* xrow, double t, double* H, double* dH) {
  double h = 0.0, hs = 0.0;
  const double lt = std::log(t);
  for (int k = 0; k < m.K; ++k) {
    const ParQ q = cause_hazard(m, k, xrow, t);
    h += q.H;
    if (dH) hs += std::exp(q.logh + lt);
  }
  *H = h; if (dH) *dH = hs;
}
inline double total_cumhaz(const CsModel& m, const double* xrow, double t) { double H; total_cumhaz(m, xrow, t, &H, nullptr); return H; }

// time t with H(t) = e, e > 0 (inversion of the cumulative hazard, Beyersmann et al. 2009 sec. 4.5, who invert numerically with uniroot):
// safeguarded Newton iteration on log t (H is increasing; bisection whenever a Newton step leaves the bracket or does not at least halve
// the step before last, the rule described in Press et al. 2007, Numerical Recipes, 3rd ed., sec. 9.4: without the second condition the steps
// after an overshoot into a steep (Gompertz) region are too short to return within the iteration limit); +infinity when H stays
// below e up to exp(40), 0 when H(exp(-40)) already exceeds e. HF(t, &H, &dH/dlog t).
template <class Hfun>
inline double invert_cumhaz(Hfun HF, double e) {
  double lo = -40.0, hi = 40.0, H, dH;
  HF(std::exp(hi), &H, &dH);
  if (H < e) return std::numeric_limits<double>::infinity();
  HF(std::exp(lo), &H, &dH);
  if (H > e) return 0.0;
  double x = 0.0;                                           // start at t = 1
  double last = hi - lo, before = last;                     // lengths of the last two steps
  for (int it = 0; it < 200; ++it) {
    HF(std::exp(x), &H, &dH);
    const double f = H - e;
    if (f < 0.0) lo = x; else hi = x;
    if (std::fabs(f) <= 1e-14 * e || hi - lo <= 1e-14) break;
    double xn = (dH > 0.0 && std::isfinite(dH)) ? x - f / dH : std::numeric_limits<double>::quiet_NaN();
    if (!(xn > lo && xn < hi) || std::fabs(xn - x) > 0.5 * before) xn = 0.5 * (lo + hi);
    before = last; last = std::fabs(xn - x);
    x = xn;
  }
  return std::exp(x);
}

// the time at which the cumulative hazard of a piecewise exponential cause with a table equals e: the piece in which H0(t) exp(u) = e lies, solved exactly
inline double table_time(const CsModel& m, int k, const double* xrow, double e) {
  const PwTable& w = m.pw[k];
  const double A = e / std::exp(par_u(m.sp[k], xrow + m.xoff[k], m.th[k]));
  const std::size_t j = static_cast<std::size_t>(std::upper_bound(w.before.begin(), w.before.end(), A) - w.before.begin()) - 1;
  const double t = (j ? m.sp[k].knots[j - 1] : 0.0) + (A - w.before[j]) / w.rate[j];
  return t <= std::exp(40.0) ? t : std::numeric_limits<double>::infinity();      // the horizon of par_quantile()
}

// par_quantile() of cause k
inline double cause_quantile(const CsModel& m, int k, const double* xrow, double prob) {
  return has_table(m, k) ? table_time(m, k, xrow, -std::log1p(-prob)) : par_quantile(m.sp[k], m.th[k], xrow + m.xoff[k], prob);
}

// one cause with a closed-form quantile (exponential, Weibull, Gompertz, log-normal, log-logistic): the exact inverse of the survival function
inline bool closed_form(const CsModel& m) {
  for (int k = 0; k < m.K; ++k) {
    if (m.sp[k].link == 2) return false;
    const int d = m.sp[k].dist;
    if (!(d == PD_EXPONENTIAL || d == PD_WEIBULL || d == PD_GOMPERTZ || d == PD_LOGNORMAL || d == PD_LOGLOGISTIC)) return false;
  }
  return true;
}

// Additive hazards h0(t) + z are hazards only if z >= -inf_t h0(t). The infimum over t > 0 of the baseline: the rate (exponential; Weibull with
// shape one; Gompertz with a shape of zero or more), the smallest rate (piecewise exponential), 0 otherwise (a spline: not bounded away from
// zero in general, so z >= 0 is required). Returns -1, or the first row (0-based) whose hazard would be negative, with the cause in *cause.
inline long long additive_bad_row(const CsModel& m, const double* X, std::size_t ldx, std::size_t n, int* cause) {
  *cause = -1;
  for (int k = 0; k < m.K; ++k) {
    const ParSpec& sp = m.sp[k];
    if (sp.link != 2) continue;
    const std::vector<double>& th = m.th[k];
    const double* sh = th.data() + 1 + sp.p;
    double low = 0.0;
    if (sp.dist == PD_EXPONENTIAL) low = std::exp(th[0]);
    else if (sp.dist == PD_WEIBULL) low = std::fabs(sh[0]) < 1e-12 ? std::exp(th[0]) : 0.0;
    else if (sp.dist == PD_GOMPERTZ) low = sh[0] >= 0.0 ? std::exp(th[0]) : 0.0;
    else if (sp.dist == PD_PWEXP) { double s = 0.0; for (int j = 0; j < sp.nshape(); ++j) s = std::min(s, sh[j]); low = std::exp(th[0] + s); }
    for (std::size_t i = 0; i < n; ++i) {
      const double* x = X + i * ldx + m.xoff[k];
      double z = 0.0;
      for (int j = 0; j < sp.p; ++j) z += th[1 + j] * x[j];
      if (!(z >= -low * (1.0 + 1e-12))) { *cause = k; return static_cast<long long>(i); }
    }
  }
  return -1;
}

// validity of a model: specifications valid, parameter vectors of the right length and finite
inline bool model_valid(const CsModel& m) {
  if (m.K < 1 || static_cast<int>(m.sp.size()) != m.K || static_cast<int>(m.th.size()) != m.K || static_cast<int>(m.xoff.size()) != m.K) return false;
  for (int k = 0; k < m.K; ++k) {
    if (!m.sp[k].valid() || m.xoff[k] < 0) return false;
    if (static_cast<int>(m.th[k].size()) != m.sp[k].npar()) return false;
    for (double v : m.th[k]) if (!std::isfinite(v)) return false;
  }
  return true;
}

// Generation. X is n x ldx (row-major); cause k reads the columns xoff[k] .. xoff[k] + p_k - 1. cens: optional censoring model (one
// cause) reading its covariates at column cxoff of the same matrix. tau: administrative censoring time (infinity: none).
// Output: time (observed), cause (0 = censored, k + 1), tlat (event time before censoring, infinity when the subject never fails),
// clat (censoring time before the administrative cut, infinity when none).
inline void generate_cs(std::size_t n, const CsModel& m, const double* X, std::size_t ldx, const CsModel* cens, double tau, std::uint64_t seed,
                        double* time, int* cause, double* tlat, double* clat) {
  std::uint64_t s0 = seed;
  const double inf = std::numeric_limits<double>::infinity();
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  std::vector<double> lh(m.K);
  const bool closed = closed_form(m), cclosed = cens && closed_form(*cens);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double* xi = X + i * ldx;
    // Every cause with a closed-form quantile: the survival time is the minimum of independent latent times T_k with the cause-specific
    // hazards h_k, and the cause is the index of the minimum (the same competing-risks process: the hazard of the minimum is sum_k h_k and
    // the probability of cause k at time t is h_k / sum_j h_j; Beyersmann et al. 2009 sec. 3.1, which note the equivalence of the CSH and the
    // latent-time construction when the latent times are independent). Otherwise the inversion of the all-cause cumulative hazard and the
    // multinomial draw of the cause (sec. 3.2).
    double T; int ck = 0;
    double uc = 0.0, ucen;
    if (closed) {
      T = std::numeric_limits<double>::infinity();
      for (int k = 0; k < m.K; ++k) {
        const double tk = par_quantile(m.sp[k], m.th[k], xi + m.xoff[k], unif(si));
        if (tk < T) { T = tk; ck = k + 1; }
      }
      ucen = unif(si);
    } else {
      const double e = -std::log(unif(si));
      T = m.K == 1 && has_table(m, 0) ? table_time(m, 0, xi, e) : invert_cumhaz([&](double t, double* H, double* dH) { total_cumhaz(m, xi, t, H, dH); }, e);
      uc = unif(si); ucen = unif(si);
    }
    if (!closed && std::isfinite(T)) {                                  // cause with probability h_k(T) / sum_j h_j(T), Beyersmann et al. (2009) eq. (2)
      double mx = -inf;
      for (int k = 0; k < m.K; ++k) { lh[k] = cause_hazard(m, k, xi, T).logh; if (lh[k] > mx) mx = lh[k]; }
      double tot = 0.0;
      for (int k = 0; k < m.K; ++k) { lh[k] = std::exp(lh[k] - mx); tot += lh[k]; }
      double acc = 0.0; ck = m.K;
      for (int k = 0; k < m.K; ++k) { acc += lh[k] / tot; if (uc <= acc) { ck = k + 1; break; } }
    }
    double C = inf;
    if (cens) C = cclosed ? par_quantile(cens->sp[0], cens->th[0], xi + cens->xoff[0], ucen)
                          : invert_cumhaz([&](double t, double* H, double* dH) { total_cumhaz(*cens, xi, t, H, dH); }, -std::log(ucen));
    tlat[i] = T; clat[i] = C;
    const double cend = C < tau ? C : tau;
    if (T <= cend) { time[i] = T; cause[i] = ck; }
    else { time[i] = cend; cause[i] = 0; }
  }
}

// restricted mean survival time int_0^tau S(u) du of a survival function given as a callable (non-increasing), by composite 20-point
// Gauss-Legendre rule on panels graded towards zero (S can be steep there). A piece is halved when the Legendre tail of its values
// (gl20_tail) exceeds 1e-8 times the fall 1 - S(tau), or when S differs between an end of the piece and the nearest node by more than a
// tenth of that fall (a fall hidden in the gap) (numerical method; at most 50 halvings of a piece and 20000 per call).
template <class Sfun>
inline double rmst_fun(Sfun S, double tau) {
  if (!(tau > 0.0)) return 0.0;
  const double* gx = par_detail::gl20_nodes(); const double* gw = par_detail::gl20_weights();
  const double scale = std::max(1.0 - S(tau), 1e-6);
  double acc = 0.0;
  int budget = 20000;
  auto rec = [&](auto&& self, double a, double b, double Sa, double Sb, int depth) -> void {
    const double c = 0.5 * (a + b), h = 0.5 * (b - a);
    double v[20], sum = 0.0;
    for (int i = 0; i < 10; ++i) { v[2 * i] = S(c - h * gx[i]); v[2 * i + 1] = S(c + h * gx[i]); sum += gw[i] * (v[2 * i] + v[2 * i + 1]); }
    const bool gap = std::fabs(Sa - v[18]) > 0.1 * scale || std::fabs(v[19] - Sb) > 0.1 * scale;      // node 9 is the outermost
    if (depth >= 50 || budget <= 0 || (!gap && !(par_detail::gl20_tail(v) > 1e-8 * scale))) { acc += h * sum; return; }
    --budget;
    const double Sm = S(c);
    self(self, a, c, Sa, Sm, depth + 1);
    self(self, c, b, Sm, Sb, depth + 1);
  };
  const int np = 50;                                                           // regular panels beyond the first
  const double first = tau / np;
  double hi = first, Shi = S(first);
  const double Sfirst = Shi;
  for (int j = 0; j < 20; ++j) {                                               // geometric pieces towards zero inside the first panel
    const double lo = 0.25 * hi, Slo = S(lo);
    rec(rec, lo, hi, Slo, Shi, 0);
    hi = lo; Shi = Slo;
  }
  acc += par_detail::gl20(S, 0.0, hi);
  double Sa = Sfirst;
  for (int q = 1; q < np; ++q) {
    const double a = tau * q / np, b = tau * (q + 1) / np, Sb = S(b);
    rec(rec, a, b, Sa, Sb, 0);
    Sa = Sb;
  }
  return acc;
}
inline double rmst_total(const CsModel& m, const double* xrow, double tau) {
  return rmst_fun([&](double u) { return std::exp(-total_cumhaz(m, xrow, u)); }, tau);
}

// ---- Covariates that change at stated times, hazards in continuous time (stage SIM3) ----
// Between two measurement times a < t <= b the covariates of a subject are constant. For a subject who is event-free at a, the time of the
// next event solves H(T | x) - H(a | x) = -log U, H the all-cause cumulative hazard evaluated at the covariates of the interval (the
// inversion method of Beyersmann et al. 2009, sec. 3.2 and 4.5, applied to the conditional distribution given T > a; extension, project
// rule 10(c): covariates that are step functions of time, one interval at a time), and the cause is drawn with probability h_k / sum_j h_j at
// T (their eq. (2)). T beyond b: no event in the interval (time = +infinity, cause = 0). One seed per row, as generate_cs.
inline void generate_piece(std::size_t n, const CsModel& m, const double* X, std::size_t ldx, double a, double b, std::uint64_t seed, double* time, int* cause) {
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> lh(m.K);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double* xi = X + i * ldx;
    const double e = -std::log(unif(si)), uc = unif(si);
    const double Ha = a > 0.0 ? total_cumhaz(m, xi, a) : 0.0;
    double T = invert_cumhaz([&](double t, double* H, double* dH) { total_cumhaz(m, xi, t, H, dH); }, Ha + e);
    if (!(std::isfinite(T) && T <= b)) { time[i] = inf; cause[i] = 0; continue; }
    if (T <= a) T = std::nextafter(a, inf);
    double mx = -inf;
    for (int k = 0; k < m.K; ++k) { lh[k] = cause_hazard(m, k, xi, T).logh; if (lh[k] > mx) mx = lh[k]; }
    double tot = 0.0;
    for (int k = 0; k < m.K; ++k) { lh[k] = std::exp(lh[k] - mx); tot += lh[k]; }
    double acc = 0.0; int ck = m.K;
    for (int k = 0; k < m.K; ++k) { acc += lh[k] / tot; if (uc <= acc) { ck = k + 1; break; } }
    time[i] = T; cause[i] = ck;
  }
}

// The same interval for the truth, conditional on being event-free at a (finite b): dF[i K + k] = int_a^b h_k(u) exp{-(H(u) - H(a))} du
// (Prentice et al. 1978), surv[i] = exp{-(H(b) - H(a))}, rm[i] = int_a^b exp{-(H(u) - H(a))} du. The quadrature is par_cif (parametric.hpp)
// started at a, with four panels on (a, b) that are refined until the identity of the incidences holds.
inline void truth_piece(std::size_t n, const CsModel& m, const double* X, std::size_t ldx, double a, double b, double* dF, double* surv, double* rm) {
  std::vector<const double*> xr(m.K);
  const double tmax = (b - a) * 12.5;                      // panels of par_cif: tmax / 50 = (b - a) / 4
  for (std::size_t i = 0; i < n; ++i) {
    const double* xi = X + i * ldx;
    for (int k = 0; k < m.K; ++k) xr[k] = xi + m.xoff[k];
    par_cif(m.K, m.sp.data(), m.th.data(), xr.data(), 1, &b, tmax, dF + i * m.K, surv + i, a, rm + i);
  }
}

// ---- Subdistribution generator (part B) ----
// Proportional subdistribution hazards for cause 1, Fine & Gray (1999), JASA 94:496-509, sec. 6 (their simulation experiments) and Beyersmann, Allignol & Schumacher (2012), sec. 5.3.6, "indirect
// simulation", eq. (5.59)-(5.61); generalised (extension, project rule 10(c): any proper baseline G and any competing distribution of the package) to any
// baseline of the package: the subdistribution of cause 1 given x is
//   F_1(t | x) = 1 - (1 - F_10(t))^{exp(eta)},   F_10(t) = p0 G(t),   eta = beta'x,                     (eq. (5.59) of the book)
// with p0 = F_10(infinity) in (0, 1) (the baseline plateau; their design has G the unit exponential) and G a proper distribution function
// (here any baseline of the package without covariates, G = 1 - exp(-H_G)). The subject has cause 1 with probability
//   F_1(infinity | x) = 1 - (1 - p0)^{exp(eta)}
// and then its time has the distribution F_1(t | x) / F_1(infinity | x); with probability 1 - F_1(infinity | x) it has the competing event
// (cause 2), whose time has a proper distribution of the package with its own covariates (F&G use an exponential with rate exp(gamma'x)).
// The two-step construction (cause first, then time given the cause from the conditional distribution) is that of eq. (5.61) and the text
// that follows it in the book; the inversion of the conditional distribution function is in closed form:
//   F_1(t | x) = u F_1(infinity | x)  <=>  G(t) = {1 - (1 - u F_1(infinity | x))^{exp(-eta)}} / p0.
// Observed data: censoring independent of the event time, as in generate_cs.
inline double sd_eta(const double* xrow, int jb, int pb, const double* beta) {
  double e = 0.0;
  for (int j = 0; j < pb; ++j) e += beta[j] * xrow[jb + j];
  return e;
}
// 1 - (1 - a)^r for a in [0, 1), r > 0, without cancellation
inline double one_minus_pow(double a, double r) { return -std::expm1(r * std::log1p(-a)); }

// proper distribution: the cumulative hazard of G must reach a level at which the survival function is negligible
inline bool proper_baseline(const ParSpec& sp, const std::vector<double>& th, const double* xrow) {
  return par_hazard(sp, th, xrow, std::exp(40.0)).H > 36.0;
}

// m: K = 2 causes (m.sp[0] = G of cause 1, no covariates; m.sp[1] = competing cause); beta: pb coefficients on columns jb .. jb + pb - 1 of X.
inline void generate_sd(std::size_t n, const CsModel& m, int jb, int pb, const double* beta, double p0, const double* X, std::size_t ldx, const CsModel* cens,
                        double tau, std::uint64_t seed, double* time, int* cause, double* tlat, double* clat, const double* u1 = nullptr) {
  std::uint64_t s0 = seed;
  const double inf = std::numeric_limits<double>::infinity();
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  const double lq0 = std::log1p(-p0);                                          // log(1 - p0), once
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double* xi = X + i * ldx;
    const double eta = sd_eta(xi, jb, pb, beta);
    const double r = std::exp(eta);
    const double f1 = -std::expm1(r * lq0);                                    // F_1(infinity | x) = 1 - (1 - p0)^r
    double ua = unif(si), ub = unif(si);
    const double ucen = unif(si);
    if (u1) { ua = u1[i]; if (ua < f1) ub = ua / f1; }                          // clustered draw: one uniform number gives cause 1 and its time
    double T; int ck;
    if (ua < f1) {                                                              // cause 1: time from F_1(t | x) / F_1(infinity | x)
      const double q = one_minus_pow(ub * f1, 1.0 / r) / p0;                    // G(t)
      T = cause_quantile(m, 0, xi, q < 1.0 ? q : 1.0 - 1e-16); ck = 1;
    } else { T = cause_quantile(m, 1, xi, ub); ck = 2; }
    double C = inf;
    if (cens) C = closed_form(*cens) ? par_quantile(cens->sp[0], cens->th[0], xi + cens->xoff[0], ucen)
                                     : invert_cumhaz([&](double t, double* H, double* dH) { total_cumhaz(*cens, xi, t, H, dH); }, -std::log(ucen));
    tlat[i] = T; clat[i] = C;
    const double cend = C < tau ? C : tau;
    if (T <= cend) { time[i] = T; cause[i] = ck; }
    else { time[i] = cend; cause[i] = 0; }
  }
}

// truth for one covariate row: cumulative incidence of both causes and survival at the times (increasing), and the restricted mean up to tau
inline void truth_sd(const CsModel& m, int jb, int pb, const double* beta, double p0, const double* xrow, int mt, const double* times, double tau,
                     double* cif, double* surv, double* rmst) {
  const double r = std::exp(sd_eta(xrow, jb, pb, beta));
  const double f1inf = one_minus_pow(p0, r);
  auto F = [&](double t, double* f1, double* f2) {
    const double g = -std::expm1(-par_hazard(m.sp[0], m.th[0], xrow + m.xoff[0], t).H);
    const double g2 = -std::expm1(-par_hazard(m.sp[1], m.th[1], xrow + m.xoff[1], t).H);
    *f1 = one_minus_pow(p0 * g, r); *f2 = (1.0 - f1inf) * g2;
  };
  for (int j = 0; j < mt; ++j) {
    double f1, f2; F(times[j] > 0.0 ? times[j] : 0.0, &f1, &f2);
    if (times[j] <= 0.0) { f1 = 0.0; f2 = 0.0; }
    cif[2 * j] = f1; cif[2 * j + 1] = f2; surv[j] = 1.0 - f1 - f2;
  }
  *rmst = rmst_fun([&](double u) { double f1, f2; F(u, &f1, &f2); return 1.0 - f1 - f2; }, tau);
}

// ---- Generator for models of the cumulative incidence (part B, second half) ----
// A model specified through its cumulative incidence functions F_k(t | x) (directcif joint, Jeong & Fine 2006, 2007; directcif constrained,
// Shi, Cheng & Jeong 2013): the subject has cause k with probability F_k(infinity | x) and no event (it never fails) with probability
// 1 - sum_k F_k(infinity | x); given cause k its time has the distribution F_k(t | x) / F_k(infinity | x). This is the mixture
// representation P(T <= t, cause = k) = P(cause = k) P(T <= t | cause = k) of Larson & Dinse (1985), Appl Statist 34:201-211, eq. (1), also the
// decomposition used by Fine & Gray (1999, sec. 6) and Beyersmann et al. (2012) eq. (5.59)-(5.61); the draw by inversion of the conditional
// distribution function (here by the Illinois form of regula falsi on log t; Dahlquist & Bjorck 1974, sec. 6.3 for the method; the function is
// continuous and increasing, so the root is unique). A model with sum_k F_k(infinity | x) > 1 is not a probability model and is refused with the
// row (Shi, Cheng & Jeong 2013, sec. 2: the models do not force the sum below one).
// A finite horizon h (stage SIM3: spline baselines, whose incidences all tend to one) restricts the same representation to [0, h]
// (extension, project rule 10(c)): cause k with probability F_k(h | x), time from F_k(t | x) / F_k(h | x), and no event before h with
// the rest (event time reported as infinity).
template <class Ffun>
inline double cif_time(Ffun F, double finf, double u) {                // solves F(t) = u finf, F increasing from 0 to finf
  const double target = u * finf;
  double lo = -40.0, hi = 40.0, flo = F(std::exp(lo)) - target, fhi = F(std::exp(hi)) - target;
  if (flo >= 0.0) return 0.0;
  if (fhi < 0.0) return std::numeric_limits<double>::infinity();
  int side = 0;
  double x = 0.5 * (lo + hi);
  for (int it = 0; it < 200; ++it) {
    x = (flo * hi - fhi * lo) / (flo - fhi);
    if (!(x > lo && x < hi)) x = 0.5 * (lo + hi);
    const double fx = F(std::exp(x)) - target;
    if (std::fabs(fx) <= 1e-14 * finf || hi - lo <= 1e-13) break;
    if (fx < 0.0) { lo = x; flo = fx; if (side == -1) fhi *= 0.5; side = -1; }
    else { hi = x; fhi = fx; if (side == 1) flo *= 0.5; side = 1; }
  }
  return std::exp(x);
}

// Fk(i, k, t) (k = 0..K-1; t may be +infinity), Tk(i, k, u, finf) the time with F_k(t) = u finf. Output as generate_cs; cause 0 and time = censoring time or tau for a subject who never fails
// (tlat = infinity). bad: first row (0-based) with sum_k F_k(infinity) > 1 + 1e-9, or -1.
template <class Ffun, class Tfun>
inline void generate_cif(std::size_t n, int K, Ffun Fk, Tfun Tk, const CsModel* cens, const double* Xc, std::size_t ldc, double tau, std::uint64_t seed,
                         double* time, int* cause, double* tlat, double* clat, long long* bad,
                         double horizon = std::numeric_limits<double>::infinity(), const double* u1 = nullptr) {
  std::uint64_t s0 = seed;
  const double inf = std::numeric_limits<double>::infinity();
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  std::vector<double> fi(K);
  *bad = -1;
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    double tot = 0.0;
    for (int k = 0; k < K; ++k) { fi[k] = Fk(i, k, horizon); tot += fi[k]; }
    if (tot > 1.0 + 1e-9) { *bad = static_cast<long long>(i); return; }
    double ua = unif(si);
    const double ub = unif(si), ucen = unif(si);
    if (u1) ua = u1[i];                                                         // clustered draw (generate_cluster_uniform)
    double T = inf; int ck = 0;
    double acc = 0.0;
    for (int k = 0; k < K; ++k) {
      acc += fi[k];
      if (ua < acc) { ck = k + 1; T = Tk(i, k, u1 && k == 0 ? ua / fi[0] : ub, fi[k]); break; }
    }
    double C = inf;
    if (cens) {
      const double* xi = Xc + i * ldc;
      C = closed_form(*cens) ? par_quantile(cens->sp[0], cens->th[0], xi + cens->xoff[0], ucen)
                             : invert_cumhaz([&](double t, double* H, double* dH) { total_cumhaz(*cens, xi, t, H, dH); }, -std::log(ucen));
    }
    tlat[i] = T; clat[i] = C;
    const double cend = C < tau ? C : tau;
    if (T <= cend) { time[i] = T; cause[i] = ck; }
    else { time[i] = cend; cause[i] = 0; }
  }
}

// ---- Covariates (stage SIM2, slice 1) ----------------------------------------------------------------------------------------------
// Joint draw of p covariates with given marginals and a Gaussian copula (extension, project rule 10(c): the normal-scores construction
// is bookkeeping on the inverse-transform method of Beyersmann et al. 2009, sec. 4.5; it is checked by simulation, test-simulate.R). z = L e with L the Cholesky factor of R and e standard
// normal (inverse of the normal distribution function applied to uniform numbers), u_j = Phi(z_j), x_j = F_j^{-1}(u_j). Marginals:
// 0 normal(mean, sd) (x = mean + sd z, the quantile function itself), 1 binary(prob of 1), 2 categorical (levels 1..L, probabilities in
// `prob`, ordered as given; the Gaussian copula acts on the cumulative probabilities, so the association of categorical variables is
// that of their latent normal variables, stated in the help page), 3 uniform(a, b). The correlation of non-normal variables is the
// correlation of the underlying normal vector, not of the covariates (for the normal marginals this is the multivariate normal distribution). Random numbers as in generate_cs: one seed per subject from the index source, so the first m subjects do not depend on n.
// Returns false on invalid input (R not positive definite, parameters out of range).
inline bool cholesky_lower(int p, const double* R, std::vector<double>& L) {
  L.assign(static_cast<std::size_t>(p) * p, 0.0);
  for (int i = 0; i < p; ++i)
    for (int j = 0; j <= i; ++j) {
      double v = R[i * p + j];
      for (int k = 0; k < j; ++k) v -= L[i * p + k] * L[j * p + k];
      if (i == j) { if (!(v > 1e-12)) return false; L[i * p + i] = std::sqrt(v); }
      else L[i * p + j] = v / L[j * p + j];
    }
  return true;
}

// Censoring times of one mechanism, independent of the event (Beyersmann et al. 2012, sec. 2.1.3 and 5.1: the censoring time drawn from its own
// distribution, the earliest of the censoring times and of the event time observed). kind 0: the parametric model m (one specification, covariates
// at column xoff of X, a distribution of the family of par_quantile / total_cumhaz); kind 1: uniform on (a, b), C = a + (b - a) U. Uniform censoring
// is the common choice of simulation studies of the log-rank test (Beyersmann et al. 2012 sec. 5.1); extension of the stated mechanisms to a
// list in which the earliest wins (project rule 10(c); the minimum of independent censoring times is the censoring time of the observation).
inline void generate_censor(std::size_t n, int kind, const CsModel* m, const double* X, std::size_t ldx, double a, double b, std::uint64_t seed, const double* cin, double* out) {
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  const bool closed = kind == 0 && m && closed_form(*m);
  // Exponential or Weibull proportional hazards without covariates: the location and shape terms do not depend on the subject, so they are computed
  // once; every draw is then the same expression as par_quantile (identical values), without its per-draw exp of the linear predictor.
  const bool flat = closed && m->sp[0].p == 0 && m->sp[0].aft == 0 && !m->sp[0].anc && (m->sp[0].dist == PD_EXPONENTIAL || m->sp[0].dist == PD_WEIBULL);
  const double eu = flat ? std::exp(par_u(m->sp[0], X, m->th[0])) : 1.0;
  const double es = flat && m->sp[0].dist == PD_WEIBULL ? std::exp(-m->th[0][m->sp[0].npar() - 1]) : 1.0;
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double u = unif(si);
    double c;
    if (kind == 1) c = a + (b - a) * u;
    else if (flat) { const double h = -std::log1p(-u) / eu; c = m->sp[0].dist == PD_EXPONENTIAL ? h : std::pow(h, es); }
    else {
      const double* xi = X + i * ldx;
      c = closed ? par_quantile(m->sp[0], m->th[0], xi + m->xoff[0], u)
                 : invert_cumhaz([&](double t, double* H, double* dH) { total_cumhaz(*m, xi, t, H, dH); }, -std::log(u));
    }
    out[i] = (cin && cin[i] < c) ? cin[i] : c;                          // the earliest of the mechanisms so far
  }
}

// Observation under extra censoring times cx (independent of the event): a subject whose cx is before its observed time is censored at cx
// (a tie goes to the event); clat becomes the earliest of its censoring times.
inline void apply_censor(std::size_t n, const double* cx, double* time, int* cause, double* clat) {
  for (std::size_t i = 0; i < n; ++i) {
    if (cx[i] < time[i]) { time[i] = cx[i]; cause[i] = 0; }
    if (cx[i] < clat[i]) clat[i] = cx[i];
  }
}

inline bool generate_covariates(std::size_t n, int p, const int* type, const double* a, const double* b, const int* nlev, const double* prob,
                                const double* R, std::uint64_t seed, double* out) {
  if (p < 1) return false;
  std::vector<double> L;
  bool corr = false;
  if (R) {
    for (int i = 0; i < p; ++i) {
      if (std::fabs(R[i * p + i] - 1.0) > 1e-8) return false;
      for (int j = 0; j < i; ++j) if (!(std::fabs(R[i * p + j]) <= 1.0) || std::fabs(R[i * p + j] - R[j * p + i]) > 1e-10) return false;
    }
    if (!cholesky_lower(p, R, L)) return false;
    corr = true;
  }
  std::vector<std::size_t> poff(p, 0);
  std::size_t pos = 0;
  for (int j = 0; j < p; ++j) {
    poff[j] = pos;
    if (type[j] == 0) { if (!std::isfinite(a[j]) || !(b[j] > 0.0) || !std::isfinite(b[j])) return false; }
    else if (type[j] == 1) { if (!(a[j] >= 0.0 && a[j] <= 1.0)) return false; }
    else if (type[j] == 2) {
      if (nlev[j] < 2) return false;
      double sum = 0.0;
      for (int l = 0; l < nlev[j]; ++l) { if (!(prob[pos + l] >= 0.0)) return false; sum += prob[pos + l]; }
      if (std::fabs(sum - 1.0) > 1e-8) return false;
      pos += static_cast<std::size_t>(nlev[j]);
    } else if (type[j] == 3) { if (!std::isfinite(a[j]) || !std::isfinite(b[j]) || !(a[j] < b[j])) return false; }
    else return false;
  }
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  std::vector<double> e(p), z(p);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    if (corr) {
      for (int j = 0; j < p; ++j) e[j] = qnorm_p(unif(si));
      for (int j = 0; j < p; ++j) { double v = 0.0; for (int k = 0; k <= j; ++k) v += L[j * p + k] * e[k]; z[j] = v; }
    }
    for (int j = 0; j < p; ++j) {
      double x;
      if (type[j] == 0) x = a[j] + b[j] * (corr ? z[j] : qnorm_p(unif(si)));
      else {
        // independent: the uniform number itself is the probability-integral transform; correlated: Phi of the normal score of the copula
        const double u = corr ? pnorm_std(z[j]) : unif(si);
        if (type[j] == 1) x = u > 1.0 - a[j] ? 1.0 : 0.0;
        else if (type[j] == 3) x = a[j] + (b[j] - a[j]) * u;
        else {
          double c = 0.0; int lv = nlev[j];
          x = lv;
          for (int l = 0; l < lv; ++l) { c += prob[poff[j] + l]; if (u <= c) { x = l + 1; break; } }
        }
      }
      out[i * static_cast<std::size_t>(p) + j] = x;
    }
  }
  return true;
}

// Stage SIM2, slice 4: log multiplicative frailties. n units, m columns; every column has mean one and variance `variance` on the frailty scale
// z = exp(out): dist 0 gamma with shape and rate 1 / variance (Clayton 1978; Hougaard 2000, sec. 7.2; Duchateau & Janssen 2008, sec. 3.1), dist 1 log-normal
// with log z ~ N(-s2 / 2, s2), s2 = log(1 + variance) (Balan & Putter 2020, sec. 2.3.3, standardised so that E z = 1). Columns are correlated by a Gaussian
// copula with correlation matrix R (m x m, unit diagonal; NULL = independent): the normal scores are transformed to the marginal by its quantile function
// (extension for several correlated frailties, project rule 10(c); validated against the closed forms of the marginals and the rank correlation in
// validation/simulate/). R == NULL and m == 1 draw the marginal directly from the uniform number.
inline bool generate_frailty(std::size_t n, int m, int dist, double variance, const double* R, std::uint64_t seed, double* out) {
  if (m < 1 || (dist != 0 && dist != 1) || !(variance > 0.0) || !std::isfinite(variance)) return false;
  std::vector<double> L;
  if (R && m > 1) {
    for (int i = 0; i < m; ++i) {
      if (std::fabs(R[i * m + i] - 1.0) > 1e-8) return false;
      for (int j = 0; j < i; ++j) if (!(std::fabs(R[i * m + j]) <= 1.0) || std::fabs(R[i * m + j] - R[j * m + i]) > 1e-10) return false;
    }
    if (!cholesky_lower(m, R, L)) return false;
  }
  const bool corr = !L.empty();
  const double s2 = std::log1p(variance), sg = std::sqrt(s2), shape = 1.0 / variance;
  const double tiny = std::numeric_limits<double>::min();
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  std::vector<double> e(m), z(m);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    if (corr) {
      for (int j = 0; j < m; ++j) e[j] = qnorm_p(unif(si));
      for (int j = 0; j < m; ++j) { double v = 0.0; for (int k = 0; k <= j; ++k) v += L[j * m + k] * e[k]; z[j] = v; }
    }
    for (int j = 0; j < m; ++j) {
      const double g = corr ? z[j] : (dist == 1 ? qnorm_p(unif(si)) : 0.0);
      double lz;
      if (dist == 1) lz = sg * g - 0.5 * s2;
      else {
        const double u = corr ? pnorm_std(g) : unif(si);
        double x = qgamma_rate(u, shape, shape);
        if (!(x > tiny)) x = tiny;
        lz = std::log(x);
      }
      out[i * static_cast<std::size_t>(m) + j] = lz;
    }
  }
  return true;
}

// Clustered data on the scales of the cumulative incidence that keep the marginal model (Scheike, Sun, Zhang & Jensen 2010, Biometrika
// 97:133-145, sec. 2.1, eq. (1)): conditionally on the cluster effect z (gamma, mean 1, variance v, Laplace transform psi(s) = (1 + v s)^{-1/v})
//   P_1(t | x, z) = 1 - exp[ - z psi^{-1}{1 - P_1(t | x)} ],
// and the mean over z is P_1(t | x). With E ~ Exp(1), independent of z, U = 1 - psi(E / z) is uniform on (0, 1), and U <= P_1(t | x) has the
// conditional probability above, since P(U <= p | z) = P{E <= z psi^{-1}(1 - p)}: U replaces the uniform number that decides cause 1 and its
// time. The source states the model for an additive marginal form; eq. (1) uses the marginal only through P_1, so the same draw serves every
// marginal model of the generator (extension, project rule 10(c); to be validated by simulation).
inline bool generate_cluster_uniform(std::size_t n, double variance, const double* logz, std::uint64_t seed, double* out) {
  if (!(variance > 0.0) || !std::isfinite(variance)) return false;
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(logz[i])) return false;
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double e = -std::log(unif(si));
    double u = -std::expm1(-std::log1p(variance * e * std::exp(-logz[i])) / variance);
    if (!(u > std::numeric_limits<double>::min())) u = std::numeric_limits<double>::min();
    out[i] = u;
  }
  return true;
}

// Stage SIM2, slice 5: cure models. The cured fraction of a subject is pi = expit(g0 + z'g) (logit link, as cure() of the package; Farewell 1982).
// Mixture (Boag 1949; Berkson & Gage 1952; Farewell 1982): S(t | x, z) = pi + (1 - pi) S_u(t | x); a subject is cured with probability pi (time
// +infinity) and otherwise has the latency S_u. Non-mixture or promotion-time model (Yakovlev & Tsodikov 1996; Chen, Ibrahim & Sinha 1999,
// eq. (1.1) and sec. 2): S(t | x, z) = pi^{F_u(t | x)}, F_u = 1 - S_u, i.e. the cumulative hazard theta F_u with theta = -log pi (the form of the package,
// in which pi is again the cured fraction; Lambert et al. 2007). Draw of the non-mixture model by inversion of S (extension of the Poisson
// latent-cause construction of Chen et al. 1999, sec. 2, to a draw from one uniform number: the minimum of N ~ Poisson(theta) latent times has the
// survival function exp(-theta F_u) of the model, so the two draws have one distribution; checked against the closed form of S by Kolmogorov-Smirnov
// in validation/simulate/): with u uniform, the subject is cured when u < pi, else S(T) = u, that is
// F_u(T) = log(u) / log(pi), and T is the quantile of the latency at that probability. Two uniform numbers per subject are always consumed (cure draw,
// latency draw), so the streams do not depend on the type. m: one latency (K = 1) reading columns xoff of X; Z is n x pz (row-major, no intercept).
// Output as generate_cs without censoring: cause 1 and time T when T <= tau, else cause 0 and time tau (tlat = infinity for a cured subject).
inline double expit_stable(double x) { return x >= 0.0 ? 1.0 / (1.0 + std::exp(-x)) : std::exp(x) / (1.0 + std::exp(x)); }
inline bool generate_cure(std::size_t n, bool mixture, const CsModel& m, const double* X, std::size_t ldx, const double* Z, std::size_t pz, double g0,
                          const double* gamma, double tau, std::uint64_t seed, double* time, int* cause, double* tlat, double* clat) {
  if (m.K != 1 || !model_valid(m) || !std::isfinite(g0)) return false;
  for (std::size_t j = 0; j < pz; ++j) if (!std::isfinite(gamma[j])) return false;
  std::uint64_t s0 = seed;
  const double inf = std::numeric_limits<double>::infinity();
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double uc = unif(si), ut = unif(si);
    double lin = g0;
    for (std::size_t j = 0; j < pz; ++j) lin += Z[i * pz + j] * gamma[j];
    const double pi = expit_stable(lin);
    double T;
    if (uc < pi) T = inf;
    else if (mixture || !(pi > 1e-300)) T = cause_quantile(m, 0, X + i * ldx, ut);
    else { double pr = std::log(uc) / std::log(pi); if (!(pr < 1.0)) pr = 1.0 - 1e-16; if (pr < 0.0) pr = 0.0; T = cause_quantile(m, 0, X + i * ldx, pr); }
    tlat[i] = T; clat[i] = inf;
    if (std::isfinite(T) && T <= tau) { time[i] = T; cause[i] = 1; } else { time[i] = tau; cause[i] = 0; }
  }
  return true;
}
// truth for one covariate row: the cured fraction pi, the survival function of the population and the restricted mean up to tau
inline void truth_cure(bool mixture, const CsModel& m, const double* xrow, double lin, int mt, const double* times, double tau, double* pi_out, double* surv, double* rmst) {
  const double pi = expit_stable(lin);
  auto S = [&](double t) {
    const double Hu = par_hazard(m.sp[0], m.th[0], xrow + m.xoff[0], t).H;
    const double Su = std::exp(-Hu);
    return mixture ? pi + (1.0 - pi) * Su : std::exp(std::log(pi) * (-std::expm1(-Hu)));
  };
  *pi_out = pi;
  for (int j = 0; j < mt; ++j) surv[j] = times[j] > 0.0 ? S(times[j]) : 1.0;
  *rmst = rmst_fun([&](double u) { return S(u); }, tau);
}

// Stage SIM2, slice 5b: calibration of a censoring mechanism to a wanted censoring probability and of the causes to wanted shares. Independent censoring
// with survival function G (Beyersmann, Allignol & Schumacher 2012, sec. 2.1.3 and 3.1): for a subject whose time under the other (fixed) censoring is
// t_i, with an event (cause_i > 0) or already censored (cause_i = 0),
//   P(censored) = mean{ 1[cause_i = 0] + 1[cause_i > 0] (1 - G_i(t_i)) },   P(cause k observed) = mean{ 1[cause_i = k] G_i(t_i) }
// (conditional expectation over the censoring time of the mechanism that is solved). G_i depends on one free positive number lambda: kind 0, a parametric
// mechanism whose hazard is multiplied by lambda, G = exp(-lambda H_c(t | x_i)); kind 1, uniform on (a, a + (b - a) / lambda); kind -1, none (G = 1).
// P(censored) increases with lambda, from the share already censored (lambda -> 0) to max_cens (lambda -> infinity); the solution is found by bisection on
// log lambda. target < 0: no censoring target (lambda = 1). shares (K positive values, or NULL): step[k] = log(s_k / s_1) - log(P_k / P_1), the increment
// of the log multiplier of the hazard of cause k for the fixed-point iteration of the caller (extension, project rule 10(c): the iteration is checked by
// simulation, validation/simulate/oracle_sim_target.R). Returns 0, 1 (target not attainable), 2 (a cause without observed events), -2 (invalid input).
inline int calibrate(std::size_t n, int K, const double* time, const int* cause, int kind, const CsModel* cm, const double* X, std::size_t ldx, double a, double b,
                     double target, const double* shares, double* lambda, double* prob, double* step, double* min_cens, double* max_cens) {
  if (n == 0 || K < 1 || (kind != -1 && kind != 0 && kind != 1)) return -2;
  if (kind == 0 && (!cm || cm->K != 1 || !model_valid(*cm))) return -2;
  if (kind == 1 && !(std::isfinite(a) && std::isfinite(b) && a >= 0.0 && b > a)) return -2;
  if (!(target < 1.0) || (target >= 0.0 && kind == -1)) return -2;
  if (shares) for (int k = 0; k < K; ++k) if (!(shares[k] > 0.0) || !std::isfinite(shares[k])) return -2;
  std::vector<double> H(kind == 0 ? n : 0);
  std::size_t ncens = 0, nmax = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (cause[i] < 0 || cause[i] > K || !(time[i] >= 0.0) || (cause[i] > 0 && !std::isfinite(time[i]))) return -2;
    if (cause[i] == 0) ++ncens;
    if (kind == 0 && cause[i] > 0) { H[i] = time[i] > 0.0 ? par_hazard(cm->sp[0], cm->th[0], X + i * ldx + cm->xoff[0], time[i]).H : 0.0; if (!(H[i] >= 0.0)) return -2; }
    if (cause[i] == 0 || (kind == 0 ? H[i] > 0.0 : time[i] > a)) ++nmax;
  }
  const double dn = static_cast<double>(n), w = b - a;
  auto G = [&](std::size_t i, double lam) {
    if (kind == 0) return std::exp(-lam * H[i]);
    if (kind == 1) { if (time[i] <= a) return 1.0; const double v = 1.0 - (time[i] - a) * lam / w; return v > 0.0 ? v : 0.0; }
    return 1.0;
  };
  auto censored = [&](double lam) {
    double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) s += cause[i] == 0 ? 1.0 : 1.0 - G(i, lam);
    return s / dn;
  };
  *min_cens = static_cast<double>(ncens) / dn;
  *max_cens = kind == -1 ? *min_cens : static_cast<double>(nmax) / dn;
  double lam = 1.0;
  if (target >= 0.0) {
    if (!(target > *min_cens && target < *max_cens)) return 1;
    double lo = -60.0, hi = 60.0;
    if (censored(std::exp(lo)) > target || censored(std::exp(hi)) < target) return 1;
    for (int it = 0; it < 200 && hi - lo > 1e-10; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (censored(std::exp(mid)) < target) lo = mid; else hi = mid;
    }
    lam = std::exp(0.5 * (lo + hi));
  }
  *lambda = lam;
  for (int k = 0; k <= K; ++k) prob[k] = 0.0;
  for (std::size_t i = 0; i < n; ++i) if (cause[i] > 0) { const double g = G(i, lam); prob[cause[i]] += g; prob[0] += 1.0 - g; } else prob[0] += 1.0;
  for (int k = 0; k <= K; ++k) prob[k] /= dn;
  for (int k = 0; k < K; ++k) step[k] = 0.0;
  if (shares) {
    for (int k = 0; k < K; ++k) if (!(prob[k + 1] > 0.0)) return 2;
    for (int k = 1; k < K; ++k) step[k] = std::log(shares[k] / shares[0]) - std::log(prob[k + 1] / prob[1]);
  }
  return 0;
}

// ---- Interval censoring by examination times (stage SIM3, slice 3) --------------------------------------------------------------------
// The event is not observed itself but only between examinations at a random sequence of times that is independent of the event given the
// covariates (Zeng, Mao & Lin 2016, Biometrika 103:253-271, sec. 2; competing risks, with the type of event known at its detection:
// Mao, Lin & Zeng 2017, Biometrics 73:857-865, sec. 2; one examination: current status data). The sequence used here is a common schedule
// s_1 < ... < s_m, each time shifted for each subject by a normal error of standard deviation `jitter`, each examination missed with
// probability `miss`; an examination at a time of zero or less, or after the end of follow-up c = min(censoring, tau), does not take place
// (extension of the sources in the choice of the sequence only, project rule 10(c); checked in validation/simulate). Output: (left, right]
// with left the last attended examination before the event (0: none) and right the first one at or after it (infinity: none, status 0);
// nexam the number attended. `cause` is the cause observed by c (0 when the event is later). Two uniforms per examination are drawn whatever
// the options, so the schedule of a subject does not depend on `miss` or `jitter`, and the first m subjects do not depend on n.
inline void generate_interval(std::size_t n, std::size_t m, const double* visits, double miss, double jitter, double tau, const double* tlat,
                              const double* clat, const int* cause, std::uint64_t seed, double* left, double* right, int* status, int* nexam) {
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double c = clat[i] < tau ? clat[i] : tau;
    const double T = tlat[i];
    double L = 0.0, R = std::numeric_limits<double>::infinity();
    int k = 0;
    for (std::size_t j = 0; j < m; ++j) {
      const double um = unif(si), uj = unif(si);
      const double v = jitter > 0.0 ? visits[j] + jitter * qnorm_p(uj) : visits[j];
      if (um < miss || !(v > 0.0) || v > c) continue;
      ++k;
      if (v < T) { if (v > L) L = v; }
      else if (v < R) R = v;
    }
    left[i] = L; right[i] = R; nexam[i] = k;
    status[i] = std::isfinite(R) ? cause[i] : 0;
  }
}

// Stage SIM3, slice 4: a covariate that depends on other covariates through a logistic model, used for a treatment assigned by P(A = 1 | z)
// (observational assignment; the propensity model of Robins, Hernan & Brumback 2000, Epidemiology 11:550-560): P(1) = expit(g0 + gamma'z),
// one uniform number per subject, 1 when U > 1 - P(1) (the rule of the binary covariate above). Z: n x q row-major.
inline void generate_binary_logit(std::size_t n, std::size_t q, const double* Z, double g0, const double* gamma, std::uint64_t seed, double* out) {
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    double eta = g0;
    for (std::size_t j = 0; j < q; ++j) eta += gamma[j] * Z[i * q + j];
    out[i] = unif(si) > 1.0 - expit_stable(eta) ? 1.0 : 0.0;
  }
}

// Stage SIM3, slice 4: one measurement of a continuous time-varying covariate, g0 + gamma'z + sd e with e standard normal; the conditional
// densities f(L_j | past) of the g-formula of Stensrud et al. (2021), eq. (19), here a linear normal model (a binary covariate uses
// generate_binary_logit). Subject i has its own stream, so the first m values do not depend on n.
inline void generate_normal_linear(std::size_t n, std::size_t q, const double* Z, double g0, const double* gamma, double sd, std::uint64_t seed, double* out) {
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    double eta = g0;
    for (std::size_t j = 0; j < q; ++j) eta += gamma[j] * Z[i * q + j];
    out[i] = eta + sd * qnorm_p(unif(si));
  }
}

// Stage SIM3, slice 4: competing events in discrete time with logistic discrete hazards, the data structure of the separable effects
// (Stensrud, Young, Didelez, Robins & Hernan 2020, sec. 6.2: pooled logistic models of the two hazards; Stensrud et al. 2021, Lifetime Data
// Anal 27:588-631, Appendix E: in interval k the competing event D precedes the event of interest Y). Interval j = 0..nk-1 is
// (breaks[j], breaks[j+1]]. logit h_c(j | x) = alpha[c nk + j] + sum_l x_l B[l nk + j], with c = 0 the event of interest (cause code 1,
// columns 0..p1-1 of x) and c = 1 the competing event (cause code 2, columns p1..p-1). An event of interval j has the time breaks[j+1];
// a subject without event by min(tau, breaks[nk]) is censored there; tlat is infinite when there is no event in the grid.
inline double discrete_hazard(int c, int j, int nk, int p1, int p, const double* x, const double* alpha, const double* B) {
  double eta = alpha[c * nk + j];
  for (int l = c ? p1 : 0; l < (c ? p : p1); ++l) eta += x[l] * B[static_cast<std::size_t>(l) * nk + j];
  return expit_stable(eta);
}
inline void generate_discrete(std::size_t n, int nk, const double* breaks, int p1, int p, const double* X, const double* alpha, const double* B,
                              double tau, std::uint64_t seed, double* time, int* cause, double* tlat, double* clat) {
  std::uint64_t s0 = seed;
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  const double inf = std::numeric_limits<double>::infinity();
  const double cend = tau < breaks[nk] ? tau : breaks[nk];
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double* x = p ? X + i * static_cast<std::size_t>(p) : nullptr;
    double T = inf; int ck = 0;
    for (int j = 0; j < nk; ++j) {
      if (unif(si) < discrete_hazard(1, j, nk, p1, p, x, alpha, B)) { T = breaks[j + 1]; ck = 2; break; }
      if (unif(si) < discrete_hazard(0, j, nk, p1, p, x, alpha, B)) { T = breaks[j + 1]; ck = 1; break; }
    }
    tlat[i] = T; clat[i] = inf;
    if (T <= cend) { time[i] = T; cause[i] = ck; }
    else { time[i] = cend; cause[i] = 0; }
  }
}
// truth for one covariate row: F_1(k) = sum_{s <= k} h_Y(s) {1 - h_D(s)} S(s - 1) (Stensrud et al. 2020, eq. (10)), F_2 and S(k) alike;
// step functions of the interval ends, evaluated at the times, and the restricted mean of the step survival function up to tau
// (the part of tau beyond the last break keeps the last value).
inline void truth_discrete(int nk, const double* breaks, int p1, int p, const double* x, const double* alpha, const double* B, int mt,
                           const double* times, double tau, double* cif, double* surv, double* rmst) {
  std::vector<double> F1(nk + 1, 0.0), F2(nk + 1, 0.0), S(nk + 1, 1.0);
  for (int j = 0; j < nk; ++j) {
    const double hd = discrete_hazard(1, j, nk, p1, p, x, alpha, B), hy = discrete_hazard(0, j, nk, p1, p, x, alpha, B);
    F2[j + 1] = F2[j] + S[j] * hd;
    F1[j + 1] = F1[j] + S[j] * (1.0 - hd) * hy;
    S[j + 1] = S[j] * (1.0 - hd) * (1.0 - hy);
  }
  for (int m = 0; m < mt; ++m) {
    int j = 0;
    while (j < nk && breaks[j + 1] <= times[m]) ++j;
    cif[2 * m] = F1[j]; cif[2 * m + 1] = F2[j]; surv[m] = S[j];
  }
  double a = 0.0;
  for (int j = 0; j < nk && breaks[j] < tau; ++j) a += S[j] * ((breaks[j + 1] < tau ? breaks[j + 1] : tau) - breaks[j]);
  if (tau > breaks[nk]) a += S[nk] * (tau - breaks[nk]);
  *rmst = a;
}

// Stage SIM3, slice 4: the separable cumulative incidence of cause j in continuous time (Martinussen & Stensrud 2020, arXiv:2008.13126,
// sec. 2.4):  P_j(t, a_Y, a_D) = E int_0^t exp{-Lambda_j(s | a_Y, W) - sum_{k != j} Lambda_k(s | a_D, W)} dLambda_j(s | a_Y, W),
// the expectation being the weighted mean over nx covariate rows. X0 and X1 hold the design rows with the treatment set to its first and second
// value. The quadrature is the rule of par_cif (20-point Gauss-Legendre panels, the first one always graded towards zero, breaking at
// the cut points of a piecewise exponential baseline); its nodes do not depend on the covariates, so a proportional-hazards baseline is
// evaluated once at the nodes and multiplied by exp(beta'x) for each row. For every row and every (a_Y, a_D) the identity
// int_0^t (sum_k lambda_k) S = 1 - S(t) is checked at the same nodes; where it fails by more than 1e-11 that term is recomputed by
// par_cif, which refines its pieces. out[(2 a_Y + a_D) m + i].
inline void sep_cs(std::size_t nx, const CsModel& mod, const double* X0, const double* X1, std::size_t ldx, const double* w, int j, int m,
                   const double* times, double tmax, double* out) {
  const int K = mod.K;
  const double* gx = par_detail::gl20_nodes(); const double* gw = par_detail::gl20_weights();
  std::vector<double> u, uw;
  std::vector<std::size_t> upto(m, 0);
  auto node = [&](double t, double wt) { if (t > 0.0 && wt != 0.0) { u.push_back(t); uw.push_back(wt); } };
  auto piece = [&](double a, double b) {
    const double c = 0.5 * (a + b), h = 0.5 * (b - a);
    for (int i = 0; i < 10; ++i) { node(c - h * gx[i], h * gw[i]); node(c + h * gx[i], h * gw[i]); }
  };
  auto origin = [&](double b) {
    double hi = b;
    for (int q = 0; q < 26; ++q) { const double lo = hi * 0.25; piece(lo, hi); hi = lo; }
    const double c = hi;
    for (int i = 0; i < 10; ++i) for (int sgn = -1; sgn <= 1; sgn += 2) { const double v = 0.5 + 0.5 * sgn * gx[i]; node(c * v * v * v, 0.5 * gw[i] * 3.0 * c * v * v); }
  };
  const double plen = tmax > 0 ? tmax / 50.0 : 1.0;
  std::vector<double> cuts;
  for (int k = 0; k < K; ++k) if (mod.sp[k].dist == PD_PWEXP) cuts.insert(cuts.end(), mod.sp[k].knots.begin(), mod.sp[k].knots.end());
  std::sort(cuts.begin(), cuts.end());
  auto segment = [&](double a0, double b0) {
    const int np = std::max(1, static_cast<int>(std::ceil((b0 - a0) / plen)));
    const double len = (b0 - a0) / np;
    for (int q = 0; q < np; ++q) { const double a = a0 + q * len, b = q == np - 1 ? b0 : a + len; if (a == 0.0) origin(b); else piece(a, b); }
  };
  double prev = 0.0;
  for (int i = 0; i < m; ++i) {
    if (times[i] > prev) {
      double a0 = prev;
      for (double c : cuts) if (c > a0 && c < times[i]) { segment(a0, c); a0 = c; }
      segment(a0, times[i]);
      prev = times[i];
    }
    upto[i] = u.size();
  }
  const std::size_t nn = u.size();
  // proportional hazards: baseline hazard and cumulative hazard (covariates zero) at the nodes
  std::vector<std::vector<double>> h0(K), H0(K);
  for (int k = 0; k < K; ++k) {
    if (mod.sp[k].aft || mod.sp[k].anc) continue;
    const std::vector<double> zero(static_cast<std::size_t>(mod.sp[k].p) + 1, 0.0);
    h0[k].resize(nn); H0[k].resize(nn);
    for (std::size_t q = 0; q < nn; ++q) { const ParQ r = par_hazard(mod.sp[k], mod.th[k], zero.data(), u[q]); h0[k][q] = std::exp(r.logh); H0[k][q] = r.H; }
  }
  for (int i = 0; i < 4 * m; ++i) out[i] = 0.0;
  double total = 0.0;
  std::vector<double> f(2 * static_cast<std::size_t>(K), 1.0);
  std::vector<double> own(4 * static_cast<std::size_t>(m)), fine(static_cast<std::size_t>(m) * K);
  for (std::size_t r = 0; r < nx; ++r) {
    const double* row[2] = {X0 ? X0 + r * ldx : nullptr, X1 ? X1 + r * ldx : nullptr};
    for (int a = 0; a < 2; ++a)
      for (int k = 0; k < K; ++k) {
        if (mod.sp[k].aft || mod.sp[k].anc) continue;
        double eta = 0.0;
        for (int c = 0; c < mod.sp[k].p; ++c) eta += mod.th[k][1 + c] * row[a][mod.xoff[k] + c];
        f[a * K + k] = std::exp(eta);
      }
    total += w[r];
    double acc[4] = {0.0, 0.0, 0.0, 0.0}, all[4] = {0.0, 0.0, 0.0, 0.0};
    bool bad[4] = {false, false, false, false};
    std::size_t q = 0;
    for (int i = 0; i < m; ++i) {
      for (; q < upto[i]; ++q) {
        double hy[2], Hy[2], Hd[2], hd[2];
        for (int a = 0; a < 2; ++a) {
          Hd[a] = 0.0; hd[a] = 0.0;
          for (int k = 0; k < K; ++k) {
            double h, H;
            if (mod.sp[k].aft || mod.sp[k].anc) { const ParQ v = par_hazard(mod.sp[k], mod.th[k], row[a] ? row[a] + mod.xoff[k] : nullptr, u[q]); H = v.H; h = std::exp(v.logh); }
            else { H = H0[k][q] * f[a * K + k]; h = h0[k][q] * f[a * K + k]; }
            if (k == j) { hy[a] = h; Hy[a] = H; } else { Hd[a] += H; hd[a] += h; }
          }
        }
        for (int ay = 0; ay < 2; ++ay)
          for (int ad = 0; ad < 2; ++ad) {
            const double S = std::exp(-(Hy[ay] + Hd[ad]));
            if (S > 0.0) { acc[2 * ay + ad] += uw[q] * hy[ay] * S; all[2 * ay + ad] += uw[q] * (hy[ay] + hd[ad]) * S; }
          }
      }
      if (times[i] > 0.0) {
        for (int ay = 0; ay < 2; ++ay)
          for (int ad = 0; ad < 2; ++ad) {
            double H = 0.0;
            for (int k = 0; k < K; ++k) { const int a = k == j ? ay : ad; H += par_hazard(mod.sp[k], mod.th[k], row[a] ? row[a] + mod.xoff[k] : nullptr, times[i]).H; }
            if (std::fabs(all[2 * ay + ad] + std::expm1(-H)) > 1e-11) bad[2 * ay + ad] = true;
          }
      }
      for (int c = 0; c < 4; ++c) own[static_cast<std::size_t>(c) * m + i] = acc[c];
    }
    for (int c = 0; c < 4; ++c) {
      if (bad[c]) {
        std::vector<const double*> xr(K);
        for (int k = 0; k < K; ++k) { const int a = k == j ? c / 2 : c % 2; xr[k] = row[a] ? row[a] + mod.xoff[k] : nullptr; }
        par_cif(K, mod.sp.data(), mod.th.data(), xr.data(), m, times, tmax, fine.data(), nullptr);
        for (int i = 0; i < m; ++i) own[static_cast<std::size_t>(c) * m + i] = fine[static_cast<std::size_t>(i) * K + j];
      }
      for (int i = 0; i < m; ++i) out[static_cast<std::size_t>(c) * m + i] += w[r] * own[static_cast<std::size_t>(c) * m + i];
    }
  }
  for (int i = 0; i < 4 * m; ++i) out[i] /= total;
}

}  // namespace sim
}  // namespace survcore
