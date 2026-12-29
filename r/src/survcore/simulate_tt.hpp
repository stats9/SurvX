// survcore: generation of competing-risks data with time-varying effects on the cause-specific hazards, with known truth
// (stage SIM3, slice 1; docs/SIMULATE_DESIGN.md section 11).
//
// Model. For cause k and covariate row x
//   h_k(t | x) = h_k0(t | x) exp{ sum_j gamma_j w_j g_j(t) },   g_j(t) = t, log t or I(t > c_j),
// the hazard model with time-dependent effects beta(t) x (Therneau & Grambsch 2000, sec. 6.2, time-dependent coefficients); h_k0 is a parametric model of
// the package (parametric.hpp) and w_j the value of the covariate column of term j.
// Generation: Beyersmann, Latouche, Buchholz & Schumacher (2009), Stat Med 28:956-971, sec. 3.2 and 4.5 (arbitrary time-dependent
// cause-specific hazards): solve sum_k H_k(T) = -log U, then draw the cause with probability h_k(T) / sum_j h_j(T).
// Truth: S(t) = exp{-sum_k H_k(t)}, F_k(t) = int_0^t h_k(u) S(u) du (Beyersmann, Allignol & Schumacher 2012, sec. 3.1).
// Numerical method (one path for every form of g): 20-point Gauss-Legendre rule in w = log t on panels that break at the steps and at
// the knots of the baseline; below the first panel the integrand h(e^w) e^w is a power of t (its integral is value / slope). A slope
// that is not positive means that the cumulative hazard is infinite at every positive time, which is refused.
//
// Subdistribution scale (slice 2). The subdistribution hazard of cause 1 is
//   lambda_1(t | x) = lambda_10(t) exp{beta'x + sum_j gamma_j w_j g_j(t)},   lambda_10 = p0 g / (1 - p0 G),
// the proportional subdistribution hazard of Fine & Gray (1999), JASA 94:496-509, with the time-dependent covariates of their sec. 2 and
// the baseline p0 G of their sec. 6 (Beyersmann et al. 2012, eq. (5.59); any proper G of the package is an extension, project rule 10(c)).
// F_1(t | x) = 1 - exp{-int_0^t lambda_1}; the subject has the competing event when -log U exceeds the total int_0^inf lambda_1, its time
// then drawn from G_2, so that F_2(t | x) = {1 - F_1(inf | x)} G_2(t) (Beyersmann et al. 2012, eq. (5.60)-(5.61)). The same quadrature in
// log time computes both.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "simulate.hpp"

namespace survcore {
namespace sim {

struct TtTerms {
  int nt = 0;
  const int* cause = nullptr;      // 0-based cause of the term
  const int* type = nullptr;       // 0: t, 1: log t, 2: I(t > cut); a tabulated g(t): 3 its first node, 4 each following node
  const double* cut = nullptr;     // types 2, 3 and 4: the time
  const double* coef = nullptr;
};

// the model of one subject: coefficients of t and log t for every cause, and the steps
struct TtRow {
  const CsModel* m = nullptr;
  const double* x = nullptr;
  std::vector<double> a, b, sv, sc;      // a[k], b[k]; step values and cuts
  std::vector<int> sk;                   // cause of each step
  // tabulated effects: nodes tn with values tv; table q is [tfrom[q], tfrom[q + 1]) of cause tc[q]. Linear in t between the nodes and constant
  // before the first and after the last one (extension, project rule 10(c): the approximation of a user function on a stated grid).
  std::vector<double> tn, tv;
  std::vector<std::size_t> tfrom;
  std::vector<int> tc;
  double p0 = 0.0, eta = 0.0;            // p0 > 0: subdistribution scale (m holds the baseline G alone; eta = beta'x)
  void set(const CsModel& mod, const double* xrow, const TtTerms& tt, const double* w) {
    m = &mod; x = xrow;
    a.assign(mod.K, 0.0); b.assign(mod.K, 0.0); sv.clear(); sc.clear(); sk.clear(); tn.clear(); tv.clear(); tfrom.clear(); tc.clear();
    for (int j = 0; j < tt.nt; ++j) {
      const double v = tt.coef[j] * w[j];
      if (tt.type[j] >= 3) {
        if (tt.type[j] == 3) { tfrom.push_back(tn.size()); tc.push_back(tt.cause[j]); }
        tn.push_back(tt.cut[j]); tv.push_back(v);
        continue;
      }
      if (v == 0.0) continue;
      const int k = tt.cause[j];
      if (tt.type[j] == 0) a[k] += v;
      else if (tt.type[j] == 1) b[k] += v;
      else { sk.push_back(k); sv.push_back(v); sc.push_back(tt.cut[j]); }
    }
    if (!tc.empty()) tfrom.push_back(tn.size());
  }
  double table(std::size_t q, double u) const {
    const std::size_t lo = tfrom[q], hi = tfrom[q + 1] - 1;
    if (u <= tn[lo]) return tv[lo];
    if (u >= tn[hi]) return tv[hi];
    const std::size_t i = static_cast<std::size_t>(std::upper_bound(tn.begin() + lo, tn.begin() + hi + 1, u) - tn.begin());
    return tv[i - 1] + (tv[i] - tv[i - 1]) * (u - tn[i - 1]) / (tn[i] - tn[i - 1]);
  }
  // the time-varying part of the log hazard of cause k at log time w, time u
  double varying(double w, double u, int k) const {
    double l = a[k] * u + b[k] * w;
    for (std::size_t s = 0; s < sk.size(); ++s) if (sk[s] == k && u > sc[s]) l += sv[s];
    for (std::size_t q = 0; q < tc.size(); ++q) if (tc[q] == k) l += table(q, u);
    return l;
  }
  // log h_k(e^w) + w without the time-varying part
  double log_at(double w, double u, int k) const {
    const ParQ q = par_hazard(m->sp[k], m->th[k], x + m->xoff[k], u);
    double l = q.logh;
    if (p0 > 0.0)                                          // log lambda_10 + eta
      l = std::isfinite(q.H) ? std::log(p0) + q.logh - q.H - std::log((1.0 - p0) + p0 * std::exp(-q.H)) + eta
                             : -std::numeric_limits<double>::infinity();
    return l + w;
  }
  // f_k(w) = h_k(e^w) e^w for every cause into f; returns their sum
  double at(double w, double* f) const {
    const double u = std::exp(w);
    double tot = 0.0;
    for (int k = 0; k < m->K; ++k) {
      double l = log_at(w, u, k);
      if (l > -std::numeric_limits<double>::infinity()) l += varying(w, u, k);
      f[k] = std::exp(l);
      tot += f[k];
    }
    return tot;
  }
};

// breaks (on the log-time scale) shared by all subjects: steps of the effects, knots of the baselines
inline std::vector<double> tt_breaks(const CsModel& m, const TtTerms& tt) {
  std::vector<double> br;
  for (int j = 0; j < tt.nt; ++j) if (tt.type[j] >= 2) br.push_back(std::log(tt.cut[j]));
  for (int k = 0; k < m.K; ++k) {
    if (m.sp[k].dist == PD_PWEXP) for (double c : m.sp[k].knots) br.push_back(std::log(c));
    if (m.sp[k].dist == PD_RP) br.insert(br.end(), m.sp[k].knots.begin(), m.sp[k].knots.end());
  }
  std::sort(br.begin(), br.end());
  br.erase(std::unique(br.begin(), br.end()), br.end());
  return br;
}

constexpr double kTtLow = -23.0, kTtHigh = 40.0, kTtFine = -6.0;

// end of the panel that starts at wa: width `fine`, four times as wide below t = e^-6, where the integrand is nearly a power of t
inline double tt_next(double wa, double fine) { return wa < kTtFine ? std::min(wa + 4.0 * fine, kTtFine) : wa + fine; }

inline double tt_start(const std::vector<double>& br) { return br.empty() ? kTtLow : std::min(kTtLow, br.front() - 1.0); }

// cumulative hazard of every cause up to e^w0 (head[k]) and the power of t of each (slope[k]); false when it is infinite
inline bool tt_head(const TtRow& r, double w0, double* head, double* slope) {
  const int K = r.m->K;
  std::vector<double> f1(K), f0(K);
  r.at(w0, f1.data()); r.at(w0 - 1.0, f0.data());
  for (int k = 0; k < K; ++k) {
    head[k] = 0.0; slope[k] = 1.0;
    if (!(f1[k] > 0.0)) continue;
    if (!(f0[k] > 0.0)) continue;                          // the hazard vanishes faster than any power: nothing below w0
    const double s = std::log(f1[k]) - std::log(f0[k]);
    if (!(s > 1e-6)) return false;
    slope[k] = s; head[k] = f1[k] / s;
  }
  return true;
}

// nodes of the 20-point rule in increasing order, their weights, and the integration matrix A[i][j] = int_{-1}^{x_i} L_j (L_j the
// Lagrange polynomials of the nodes; the 20-point rule integrates them exactly)
struct TtRule {
  double x[20], w[20], A[20][20];
  TtRule() {
    const double* gx = par_detail::gl20_nodes(); const double* gw = par_detail::gl20_weights();
    for (int i = 0; i < 10; ++i) { x[9 - i] = -gx[i]; x[10 + i] = gx[i]; w[9 - i] = gw[i]; w[10 + i] = gw[i]; }
    for (int i = 0; i < 20; ++i) for (int j = 0; j < 20; ++j) {
      const double h = 0.5 * (x[i] + 1.0);
      double s = 0.0;
      for (int q = 0; q < 20; ++q) {
        const double z = -1.0 + h * (x[q] + 1.0);
        double L = 1.0;
        for (int l = 0; l < 20; ++l) if (l != j) L *= (z - x[l]) / (x[j] - x[l]);
        s += w[q] * L;
      }
      A[i][j] = h * s;
    }
  }
};
inline const TtRule& tt_rule() { static const TtRule rule; return rule; }

// Start of the first panel of one subject: from w0 downwards until the cumulative hazard below it is under 1e-7, so that the power-of-t
// form used there (exact for one cause only) has a negligible weight (a Weibull shape far below one holds much of the probability at
// times below exp(-23)). false when the hazard cannot be integrated at zero.
inline bool tt_origin(const TtRow& r, double* w0, double* head, double* slope) {
  for (;;) {
    if (!tt_head(r, *w0, head, slope)) return false;
    double H = 0.0;
    for (int k = 0; k < r.m->K; ++k) H += head[k];
    if (!(H >= 1e-7) || *w0 <= -690.0) return true;
    *w0 -= 20.0;
  }
}

// The nodes of the panels that start at the common origin, with the part of log h_k(e^w) + w that does not depend on the subject, shared by all
// subjects of a sample: with proportional hazards (and with a cause without covariates) log h_k0(t | x) = log h_k0(t | 0) + beta_k'x, so only the
// linear predictor and the time-varying terms are added per subject. Panels are filled when the first subject reaches them. The rule, the panels and
// the final iteration are those of the plain path below; only the arrangement of the evaluations differs.
struct TtGrid {
  const CsModel* m = nullptr;
  const std::vector<double>* br = nullptr;
  bool usable = false;
  double start = 0.0;
  std::vector<double> wa, wb, W, U, L;                     // panels; nodes: log time, time; L[node * K + k]
  std::vector<double> lp, tot;                             // of the current subject: linear predictors, all-cause values at the nodes of a panel
  TtRow zero;
  std::vector<double> x0, f;
  void set(const CsModel& mod, const std::vector<double>& breaks, double from, double p0) {
    m = &mod; br = &breaks; start = from; usable = true;
    std::size_t width = 1;
    for (int k = 0; k < mod.K; ++k) {
      const ParSpec& s = mod.sp[k];
      if (s.anc != 0 || (s.p > 0 && (s.aft != 0 || s.link != 0 || s.dist == PD_GENGAMMA))) usable = false;
      width = std::max(width, static_cast<std::size_t>(mod.xoff[k] + s.p + 1));
    }
    x0.assign(width, 0.0); f.assign(mod.K, 0.0); lp.assign(mod.K, 0.0); tot.assign(20, 0.0);
    TtTerms none;
    zero.p0 = p0; zero.eta = 0.0;
    zero.set(mod, x0.data(), none, nullptr);
  }
  void predictors(const TtRow& r) {
    for (int k = 0; k < m->K; ++k) {
      double s = r.p0 > 0.0 ? r.eta : 0.0;
      const double* x = r.x + m->xoff[k];
      for (int j = 0; j < m->sp[k].p; ++j) s += m->th[k][1 + j] * x[j];
      lp[k] = s;
    }
  }
  // the panel q; false after the last one
  bool panel(std::size_t q) {
    while (wa.size() <= q) {
      const double a = wa.empty() ? start : wb.back();
      if (!(a < kTtHigh)) return false;
      double b = std::min(tt_next(a, 0.5), kTtHigh);
      const auto it = std::upper_bound(br->begin(), br->end(), a);
      if (it != br->end() && *it < b) b = *it;
      wa.push_back(a); wb.push_back(b);
      const TtRule& R = tt_rule();
      const double c = 0.5 * (a + b), h = 0.5 * (b - a);
      for (int i = 0; i < 20; ++i) {
        const double w = c + h * R.x[i];
        W.push_back(w); U.push_back(std::exp(w));
        for (int k = 0; k < m->K; ++k) L.push_back(zero.log_at(w, U.back(), k));
      }
    }
    return true;
  }
  // all-cause hazard of a subject over the panel q; its values at the nodes are left in tot
  double integral(const TtRow& r, std::size_t q) {
    const TtRule& R = tt_rule();
    const int K = m->K;
    double s = 0.0;
    for (int i = 0; i < 20; ++i) {
      const std::size_t node = q * 20 + static_cast<std::size_t>(i);
      double t = 0.0;
      for (int k = 0; k < K; ++k) {
        const double l = L[node * static_cast<std::size_t>(K) + static_cast<std::size_t>(k)];
        if (l > -std::numeric_limits<double>::infinity()) t += std::exp(l + lp[k] + r.varying(W[node], U[node], k));
      }
      tot[i] = t; s += R.w[i] * t;
    }
    return s * 0.5 * (wb[q] - wa[q]);
  }
  // a point of the panel q near the one where the hazard accumulated over the panel is g: inverse cubic Hermite interpolation between the nodes,
  // the start of the iteration of tt_invert
  double near(std::size_t q, double g) const {
    const TtRule& R = tt_rule();
    const double c = 0.5 * (wa[q] + wb[q]), h = 0.5 * (wb[q] - wa[q]);
    double c0 = 0.0, x0q = wa[q], d0 = 0.0;
    for (int i = 0; i < 20; ++i) {
      double c1 = 0.0;
      for (int j = 0; j < 20; ++j) c1 += R.A[i][j] * tot[j];
      c1 *= h;
      const double x1 = c + h * R.x[i], d1 = tot[i];
      if (c1 >= g) {
        const double H = c1 - c0, s = H > 0.0 ? (g - c0) / H : 0.5;
        if (i == 0 || !(d0 > 0.0) || !(d1 > 0.0)) return x0q + s * (x1 - x0q);
        const double m0 = H / d0, m1 = H / d1, v = 1.0 - s;
        return v * v * (1.0 + 2.0 * s) * x0q + s * v * v * m0 + s * s * (3.0 - 2.0 * s) * x1 - s * s * v * m1;
      }
      c0 = c1; x0q = x1; d0 = d1;
    }
    return 0.5 * (x0q + wb[q]);
  }
};

// time with all-cause cumulative hazard e (infinity when it stays below e up to exp(kTtHigh)). head/slope from tt_head; when the time
// falls below the first panel, *in_head is set and part receives the cumulative hazards of the causes there.
inline double tt_invert(const TtRow& row, const std::vector<double>& br, double w0, double e, const double* head, const double* slope,
                        double* part, bool* in_head, TtGrid* grid = nullptr) {
  const TtRule& R = tt_rule();
  const int K = row.m->K;
  std::vector<double> f(K);
  double acc = 0.0, ms = 0.0;
  for (int k = 0; k < K; ++k) { acc += head[k]; ms += head[k] * slope[k]; }
  *in_head = false;
  if (acc >= e) {                                          // the event falls below the first panel (t < e^w0)
    *in_head = true;
    for (int k = 0; k < K; ++k) part[k] = head[k];
    return std::exp(w0) * std::pow(e / acc, acc / ms);
  }
  auto integral = [&](double lo, double hi) {              // all-cause hazard over [e^lo, e^hi]
    const double c = 0.5 * (lo + hi), h = 0.5 * (hi - lo);
    double s = 0.0;
    for (int q = 0; q < 20; ++q) s += R.w[q] * row.at(c + h * R.x[q], f.data());
    return s * h;
  };
  std::size_t ib = 0;
  double wa = w0;
  const bool shared = grid && grid->usable && w0 == grid->start;
  if (shared) grid->predictors(row);
  for (std::size_t panel = 0; wa < kTtHigh; ++panel) {
    double wb;
    if (shared) {
      if (!grid->panel(panel)) break;
      wb = grid->wb[panel];
    } else {
      while (ib < br.size() && br[ib] <= wa) ++ib;
      wb = std::min(tt_next(wa, 0.5), kTtHigh);
      if (ib < br.size() && br[ib] < wb) wb = br[ib];
    }
    const double I = shared ? grid->integral(row, panel) : integral(wa, wb);
    if (acc + I >= e) {                                    // safeguarded Newton iteration inside the panel
      double lo = wa, hi = wb, x = shared ? grid->near(panel, e - acc) : 0.5 * (wa + wb);
      if (!(x > lo && x < hi)) x = 0.5 * (wa + wb);
      for (int it = 0; it < 100; ++it) {
        const double g = acc + integral(wa, x) - e;
        if (g < 0.0) lo = x; else hi = x;
        if (std::fabs(g) <= 1e-13 * e || hi - lo <= 1e-13) break;
        const double d = row.at(x, f.data());
        double xn = (d > 0.0 && std::isfinite(d)) ? x - g / d : std::numeric_limits<double>::quiet_NaN();
        if (std::fabs(xn - x) <= 1e-12) { x = xn; break; }          // converged: do not fall back to bisection on a vanishing step
        if (!(xn > lo && xn < hi)) xn = 0.5 * (lo + hi);
        x = xn;
      }
      return std::exp(x);
    }
    acc += I; wa = wb;
  }
  return std::numeric_limits<double>::infinity();
}

// cumulative hazard up to exp(kTtHigh), stopped once exp(-H) is zero in double precision
inline double tt_total(const TtRow& row, const std::vector<double>& br, double w0, const double* head) {
  const TtRule& R = tt_rule();
  std::vector<double> f(row.m->K);
  double acc = 0.0, wa = w0;
  for (int k = 0; k < row.m->K; ++k) acc += head[k];
  std::size_t ib = 0;
  while (wa < kTtHigh && acc <= 750.0) {
    while (ib < br.size() && br[ib] <= wa) ++ib;
    double wb = std::min(tt_next(wa, 0.25), kTtHigh);
    if (ib < br.size() && br[ib] < wb) wb = br[ib];
    const double c = 0.5 * (wa + wb), h = 0.5 * (wb - wa);
    double s = 0.0;
    for (int q = 0; q < 20; ++q) s += R.w[q] * row.at(c + h * R.x[q], f.data());
    acc += s * h; wa = wb;
  }
  return acc;
}

// Generation. X is n x ldx and W is n x tt.nt, both row-major. Output as generate_cs (no censoring model; tau: administrative
// censoring). Returns -1, or the first row (0-based) whose hazard cannot be integrated at zero.
inline long long generate_tt(std::size_t n, const CsModel& m, const double* X, std::size_t ldx, const TtTerms& tt, const double* W,
                             double tau, std::uint64_t seed, double* time, int* cause, double* tlat, double* clat) {
  std::uint64_t s0 = seed;
  const double inf = std::numeric_limits<double>::infinity();
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  const std::vector<double> br = tt_breaks(m, tt);
  const double start = tt_start(br);
  const int K = m.K;
  std::vector<double> head(K), slope(K), part(K);
  TtRow row;
  TtGrid grid;
  grid.set(m, br, start, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    row.set(m, X + i * ldx, tt, W + i * static_cast<std::size_t>(tt.nt));
    const double e = -std::log(unif(si)), uc = unif(si);
    double w0 = start;
    if (!tt_origin(row, &w0, head.data(), slope.data())) return static_cast<long long>(i);
    bool in_head = false;
    const double T = tt_invert(row, br, w0, e, head.data(), slope.data(), part.data(), &in_head, &grid);
    int ck = 0;
    if (std::isfinite(T)) {                                // Beyersmann et al. (2009) eq. (2)
      if (!in_head) {
        // just inside the interval that ends at T, so that a jump of the hazard at T is not crossed
        const double tot = row.at(std::log(T) - 1e-12, part.data());
        if (!(tot > 0.0) || !std::isfinite(tot)) row.at(std::log(T), part.data());
      }
      double tot = 0.0;
      for (int k = 0; k < K; ++k) tot += part[k];
      double acc2 = 0.0; ck = K;
      for (int k = 0; k < K; ++k) { acc2 += part[k] / tot; if (uc <= acc2) { ck = k + 1; break; } }
    }
    tlat[i] = T; clat[i] = inf;
    if (T <= tau) { time[i] = T; cause[i] = ck; }
    else { time[i] = tau; cause[i] = 0; }
  }
  return -1;
}

// Truth for one covariate row: cif[j * K + k] and surv[j] at the increasing times, restricted mean up to tau (0 when tau = 0).
// Every panel is divided so that the cumulative hazard grows by at most 1 within a piece, and the increments of the cumulative
// incidences are scaled to the exact identity sum_k dF_k = -dS. Returns false when the hazard cannot be integrated at zero.
inline bool truth_tt(const CsModel& m, const double* xrow, const TtTerms& tt, const double* wrow, int mt, const double* times, double tau,
                     double* cif, double* surv, double* rmst, double p0 = 0.0, double eta = 0.0) {
  const int K = m.K;
  const TtRule& R = tt_rule();
  TtRow row;
  row.p0 = p0; row.eta = eta;
  row.set(m, xrow, tt, wrow);
  std::vector<double> br = tt_breaks(m, tt);
  double w0 = tt_start(br);
  std::vector<double> head(K), slope(K), F(K, 0.0), dF(K), f(static_cast<std::size_t>(20) * K), ftot(20);
  if (!tt_origin(row, &w0, head.data(), slope.data())) return false;
  const double u0 = std::exp(w0);
  double H = 0.0, area = u0;
  for (int k = 0; k < K; ++k) H += head[k];
  for (int k = 0; k < K; ++k) F[k] = H > 0.0 ? head[k] / H * -std::expm1(-H) : 0.0;
  // output times and tau, in increasing order, are breaks as well
  double wa = w0;
  std::size_t ib = 0;
  bool have_rmst = !(tau > 0.0);
  *rmst = 0.0;
  auto advance = [&](double target) {                      // integrate from wa to target (log time)
    while (wa < target) {
      while (ib < br.size() && br[ib] <= wa) ++ib;
      double wb = std::min(tt_next(wa, 0.25), target);
      if (ib < br.size() && br[ib] < wb) wb = br[ib];
      const double c0 = 0.5 * (wa + wb), h0 = 0.5 * (wb - wa);
      double I = 0.0;
      for (int q = 0; q < 20; ++q) I += R.w[q] * row.at(c0 + h0 * R.x[q], f.data());
      I *= h0;
      const int np = (H < 750.0 && I > 1.0) ? static_cast<int>(std::min(256.0, std::ceil(I))) : 1;
      const double len = (wb - wa) / np;
      for (int s = 0; s < np; ++s) {
        const double c = wa + (s + 0.5) * len, h = 0.5 * len;
        for (int q = 0; q < 20; ++q) ftot[q] = row.at(c + h * R.x[q], f.data() + static_cast<std::size_t>(q) * K);
        double dH = 0.0;
        for (int q = 0; q < 20; ++q) dH += R.w[q] * ftot[q];
        dH *= h;
        for (int k = 0; k < K; ++k) dF[k] = 0.0;
        double sumdF = 0.0;
        for (int q = 0; q < 20; ++q) {
          double Hq = 0.0;
          for (int j = 0; j < 20; ++j) Hq += R.A[q][j] * ftot[j];
          const double S = H > 750.0 ? 0.0 : std::exp(-(H + h * Hq));
          area += h * R.w[q] * S * std::exp(c + h * R.x[q]);
          if (S > 0.0) for (int k = 0; k < K; ++k) { const double v = h * R.w[q] * S * f[static_cast<std::size_t>(q) * K + k]; dF[k] += v; sumdF += v; }
        }
        const double exact = std::exp(-H) * -std::expm1(-dH);
        if (sumdF > 0.0 && std::isfinite(sumdF)) for (int k = 0; k < K; ++k) F[k] += dF[k] * (exact / sumdF);
        else if (exact > 0.0) { const double tot = ftot[0]; for (int k = 0; k < K; ++k) F[k] += tot > 0.0 ? exact * f[k] / tot : exact / K; }
        H += dH;
      }
      wa = wb;
    }
  };
  for (int j = 0; j <= mt; ++j) {
    const double t = j < mt ? times[j] : std::numeric_limits<double>::infinity();
    if (!have_rmst && tau <= t) {
      if (tau <= u0) *rmst = tau; else { advance(std::log(tau)); *rmst = area; }
      have_rmst = true;
    }
    if (j == mt) break;
    if (t <= u0) {                                         // below the first panel: powers of t
      double Ht = 0.0;
      std::vector<double> hk(K, 0.0);
      for (int k = 0; k < K; ++k) { hk[k] = t > 0.0 ? head[k] * std::pow(t / u0, slope[k]) : 0.0; Ht += hk[k]; }
      for (int k = 0; k < K; ++k) cif[static_cast<std::size_t>(j) * K + k] = Ht > 0.0 ? hk[k] / Ht * -std::expm1(-Ht) : 0.0;
      surv[j] = std::exp(-Ht);
    } else {
      advance(std::log(t));
      for (int k = 0; k < K; ++k) cif[static_cast<std::size_t>(j) * K + k] = F[k];
      surv[j] = std::exp(-H);
    }
  }
  return true;
}

// ---- Subdistribution scale. m: K = 2 (m.sp[0] = G without covariates, m.sp[1] = competing cause); the terms tt all belong to cause 1;
// beta on the columns jb .. jb + pb - 1 of X. ----
inline CsModel tt_first_cause(const CsModel& m) {
  CsModel g;
  g.K = 1; g.sp.push_back(m.sp[0]); g.th.push_back(m.th[0]); g.xoff.push_back(m.xoff[0]);
  return g;
}

// Returns -1, or the first row (0-based) whose subdistribution hazard cannot be integrated at zero.
inline long long generate_sd_tt(std::size_t n, const CsModel& m, int jb, int pb, const double* beta, double p0, const double* X, std::size_t ldx,
                                const TtTerms& tt, const double* W, double tau, std::uint64_t seed, double* time, int* cause, double* tlat, double* clat,
                                const double* u1 = nullptr) {
  std::uint64_t s0 = seed;
  const double inf = std::numeric_limits<double>::infinity();
  const std::size_t span = static_cast<std::size_t>(1) << 52;
  const CsModel g = tt_first_cause(m);
  const std::vector<double> br = tt_breaks(g, tt);
  const double start = tt_start(br);
  TtRow row;
  row.p0 = p0;
  TtGrid grid;
  grid.set(g, br, start, p0);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t si = static_cast<std::uint64_t>(draw_index(s0, span)) + 1;
    const double* xi = X + i * ldx;
    row.eta = sd_eta(xi, jb, pb, beta);
    row.set(g, xi, tt, W + i * static_cast<std::size_t>(tt.nt));
    const double ua = unif(si), ub = unif(si);
    const double e = u1 ? -std::log1p(-u1[i]) : -std::log(ua);                  // clustered draw: P(cause 1 by t) = P(u1 <= F_1(t | x))
    double head, slope, part;
    double w0 = start;
    if (!tt_origin(row, &w0, &head, &slope)) return static_cast<long long>(i);
    bool in_head = false;
    double T = tt_invert(row, br, w0, e, &head, &slope, &part, &in_head, &grid);
    int ck = 1;
    if (!std::isfinite(T)) { T = par_quantile(m.sp[1], m.th[1], xi + m.xoff[1], ub); ck = 2; }
    tlat[i] = T; clat[i] = inf;
    if (T <= tau) { time[i] = T; cause[i] = ck; }
    else { time[i] = tau; cause[i] = 0; }
  }
  return -1;
}

// Truth for one covariate row: cif[2 j], cif[2 j + 1], surv[j] and the restricted mean up to tau (0 when tau = 0):
// int_0^tau (1 - F_1 - F_2) = int_0^tau (1 - F_1) - {1 - F_1(inf)} {tau - int_0^tau (1 - G_2)}.
inline bool truth_sd_tt(const CsModel& m, int jb, int pb, const double* beta, double p0, const double* xrow, const TtTerms& tt, const double* wrow,
                        int mt, const double* times, double tau, double* cif, double* surv, double* rmst) {
  const CsModel g = tt_first_cause(m);
  const double eta = sd_eta(xrow, jb, pb, beta);
  TtRow row;
  row.p0 = p0; row.eta = eta;
  row.set(g, xrow, tt, wrow);
  const std::vector<double> br = tt_breaks(g, tt);
  double w0 = tt_start(br);
  double head, slope;
  if (!tt_origin(row, &w0, &head, &slope)) return false;
  const double rest = std::exp(-tt_total(row, br, w0, &head));           // 1 - F_1(inf | x)
  std::vector<double> F1(mt), S1(mt);
  double rm1 = 0.0;
  if (!truth_tt(g, xrow, tt, wrow, mt, times, tau, F1.data(), S1.data(), &rm1, p0, eta)) return false;
  auto S2 = [&](double t) { return std::exp(-par_hazard(m.sp[1], m.th[1], xrow + m.xoff[1], t).H); };
  for (int j = 0; j < mt; ++j) {
    const double f2 = times[j] > 0.0 ? rest * (1.0 - S2(times[j])) : 0.0;
    cif[2 * j] = F1[j]; cif[2 * j + 1] = f2; surv[j] = S1[j] - f2;
  }
  *rmst = tau > 0.0 ? rm1 - rest * (tau - rmst_fun(S2, tau)) : 0.0;
  return true;
}

}  // namespace sim
}  // namespace survcore
