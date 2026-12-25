// survcore: further measures of the performance of predicted risks, and of risk scores.
//
//   Harrell FE, Califf RM, Pryor DB, Lee KL, Rosati RA (1982) JAMA 247:2543-2546, and Harrell,
//     Lee & Mark (1996) Stat Med 15:361-387 -- concordance index C.
//   Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ (2011) Stat Med 30:1105-1117 -- C with
//     inverse probability of censoring weights 1/G(T_i-)^2, restricted to event times <= tau.
//   Wolbers M, Koller MT, Witteman JCM, Steyerberg EW (2009) Epidemiology 20:555-561 -- C for one
//     cause with competing risks: a subject who failed from a competing cause stays comparable
//     (as a control) with every case; Wolbers M, Blanche P, Koller MT, Witteman JCM, Gerds TA
//     (2014) Biostatistics 15:526-539 -- its inverse probability of censoring weighted version.
//   Therneau TM, Atkinson EJ (2024) Concordance, vignette of the survival package -- the
//     infinitesimal jackknife variance used here (var = sum of squared dfbetas).
//   Blanche P, Dartigues JF, Jacqmin-Gadda H (2013) Stat Med 32:5381-5397 -- influence functions
//     of the IPCW AUC with known censoring weights (the "conservative" variance of
//     riskRegression::Score); Brier score: Gerds & Schumacher (2006) Biom J 48:1029-1040.
//   Austin PC, Harrell FE, van Klaveren D (2020) Stat Med 39:2714-2742 -- smooth calibration
//     curve and the integrated calibration index ICI, E50, E90: a Cox model (or, with competing
//     risks, a Fine-Gray model) for the outcome with a restricted cubic spline with 3 knots (sec. 2 and 4.1)
//     of the complementary log-log of the predicted risk; the paper does not state the knot locations, which
//     follow the default of Hmisc::rcspline.eval for 3 knots (10th, 50th and 90th percentiles; R package Hmisc,
//     used by rms::rcs).
//   Vickers AJ, Elkin EB (2006) Med Decis Making 26:565-574; Vickers AJ, Cronin AM, Elkin EB,
//     Gonen M (2008) BMC Med Inform Decis Mak 8:53 -- decision curve analysis, net benefit with
//     censored data (Kaplan-Meier or Aalen-Johansen among subjects above the threshold).
//   Case weights and clusters (project rules 10(c) and 11; docs/ASSESS_WEIGHTS_CLUSTER.md): every measure accepts case weights cw_i >= 0
//     (null: 1). The estimate is the one of the data set in which subject i is repeated cw_i times (exact for integer weights, tested):
//     counts are replaced by sums of weights, also in the Kaplan-Meier estimate of the censoring distribution and in the Aalen-Johansen
//     estimate. Standard errors are those of the influence functions (the weights are part of the subject's data); with clusters the
//     influence functions are summed within clusters before squaring (Liang & Zeger 1986; Lin & Wei 1989 for the same device with a Cox model).
//     Two conventions, both reducing to the earlier numbers when every subject is its own cluster and all weights are 1:
//       sd type (Brier score, AUC, IBS and their differences): var = G / (G - 1) * sum_g (sum_{i in g} psi_i)^2 / n^2, psi centred;
//       jackknife type (concordance, Aalen-Johansen): var = sum_g (sum_{i in g} psi_i)^2.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>
#include "survcore/rounding.hpp"
#include "cox.hpp"
#include "finegray.hpp"
#include "metrics.hpp"
#include "newton.hpp"
#include "nonparametric.hpp"
#include "scaling.hpp"
#include "summaries.hpp"
#include "timeeffects.hpp"
#include "sorting.hpp"

namespace survcore {

namespace assess_detail {

// Fenwick (binary indexed) tree of weights over 0..m-1, with the weight of every point and their total at hand
class Fenwick {
 public:
  explicit Fenwick(std::size_t m) : t_(m + 1, 0.0), at_(m, 0.0) {}
  void add(std::size_t i, double v) { at_[i] += v; sum_ += v; for (++i; i < t_.size(); i += i & (~i + 1)) t_[i] += v; }
  double prefix(std::size_t i) const {                    // sum of the weights of 0..i-1
    double s = 0.0;
    for (; i > 0; i -= i & (~i + 1)) s += t_[i];
    return s;
  }
  double at(std::size_t i) const { return at_[i]; }        // the weight of point i
  double total() const { return sum_; }
 private:
  std::vector<double> t_, at_;
  double sum_ = 0.0;
};

// value of a right-continuous step function with jumps at increasing x (0 before the first)
inline double step0(const std::vector<double>& x, const std::vector<double>& y, double at) {
  const std::size_t k = static_cast<std::size_t>(std::upper_bound(x.begin(), x.end(), at) - x.begin());
  return k == 0 ? 0.0 : y[k - 1];
}

// rank (0-based, ties share the rank) of every value among the distinct values; m = number of ranks
inline std::vector<std::size_t> dense_ranks(const double* v, std::size_t n, std::size_t& m) {
  std::vector<std::size_t> o(n), r(n);
  std::iota(o.begin(), o.end(), 0);
  stable_order(o, v);
  m = 0;
  for (std::size_t i = 0; i < n; ++i) { if (i > 0 && v[o[i]] != v[o[i - 1]]) ++m; r[o[i]] = m; }
  if (n > 0) ++m;
  return r;
}

// G(t-) of the censoring distribution at every subject's own time (Kaplan-Meier of the censoring
// times; at tied times events come before censorings), as in ipcw_weights()
inline std::vector<double> g_minus(const double* time, const int* cause, std::size_t n, const double* cw = nullptr) {
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  stable_order(ord, time);
  std::vector<double> g(n, 1.0);
  std::vector<double> after;
  if (cw) after = weight_after(ord, time, [&](std::size_t k) { return cw[k]; });
  double G = 1.0;
  for (std::size_t i = 0; i < n;) {
    const double u = time[ord[i]];
    double cens = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == u; ++j) if (cause[ord[j]] == 0) cens += cw ? cw[ord[j]] : 1.0;
    for (std::size_t q = i; q < j; ++q) g[ord[q]] = G;
    if (cens > 0.0) G *= 1.0 - cens / ((cw ? after[i] : static_cast<double>(n - j)) + cens);
    i = j;
  }
  return g;
}

inline double sd_over_sqrt_n(const std::vector<double>& x) {   // sd(x) / sqrt(n), sd with n - 1
  const std::size_t n = x.size();
  if (n < 2) return std::nan("");
  double m = 0.0;
  for (double v : x) m += v;
  m /= static_cast<double>(n);
  double s = 0.0;
  for (double v : x) s += (v - m) * (v - m);
  return std::sqrt(s / static_cast<double>(n - 1)) / std::sqrt(static_cast<double>(n));
}

// Type-7 quantile of the multiset in which value x_i is repeated w_i times (w_i >= 0, not necessarily integer): the quantile function is
// the step function of the weighted order statistics (rank r in [C_{k-1}, C_k) has the k-th smallest value, C the cumulative weight), and
// the quantile at p interpolates it linearly between ranks floor(h) and ceil(h), h = (W - 1) p (W the total weight). Weights whose sum is
// below the number m of values of positive weight cannot be numbers of repetitions; they are read as proportions and scaled to the sum m
// (extension, project rule 10(c); continuous at W = m, and the scale of small weights has no effect).
inline double wquantile7(const std::vector<double>& x, const std::vector<double>& w, double p) {
  const std::size_t n = x.size();
  std::vector<std::size_t> o(n);
  std::iota(o.begin(), o.end(), 0);
  std::sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  double W = 0.0, m = 0.0;
  for (double v : w) { W += v; m += v > 0.0; }
  if (!(W > 0.0)) return std::nan("");
  const double unit = W < m ? m / W : 1.0;
  const double h = std::fmax(0.0, (std::fmax(W, m) - 1.0) * p), lo = std::floor(h), hi = std::ceil(h);
  auto q = [&](double r) {
    double C = 0.0;
    for (std::size_t k = 0; k < n; ++k) { C += w[o[k]]; if (w[o[k]] > 0.0 && r < C * unit) return x[o[k]]; }
    for (std::size_t k = n; k-- > 0;) if (w[o[k]] > 0.0) return x[o[k]];
    return std::nan("");
  };
  const double a = q(lo), b = hi > lo ? q(hi) : a;
  return a + (h - lo) * (b - a);
}

// Standard error of an estimate from its influence function x (one value per subject; the estimate is its mean plus the mean of x).
//   cl (null: every subject is a cluster): cluster codes 0, 1, ...; sd_type: see the header note. NaN with fewer than two clusters.
inline double se_if(const std::vector<double>& x, const int* cl, bool sd_type) {
  const std::size_t n = x.size();
  if (!cl && sd_type) return sd_over_sqrt_n(x);
  double m = 0.0;
  if (sd_type) { for (double v : x) m += v; m /= static_cast<double>(n); }
  double ss = 0.0, G = static_cast<double>(n);
  if (!cl) { for (double v : x) ss += v * v; }
  else {
    int mx = 0;
    for (std::size_t i = 0; i < n; ++i) mx = std::max(mx, cl[i]);
    std::vector<double> sum(static_cast<std::size_t>(mx) + 1, 0.0);
    std::vector<char> used(sum.size(), 0);
    for (std::size_t i = 0; i < n; ++i) { sum[static_cast<std::size_t>(cl[i])] += x[i] - m; used[static_cast<std::size_t>(cl[i])] = 1; }
    G = 0.0;
    for (std::size_t g = 0; g < sum.size(); ++g) if (used[g]) { ss += sum[g] * sum[g]; G += 1.0; }
  }
  if (!sd_type) return G >= 2.0 ? std::sqrt(ss) : std::nan("");
  if (!(G >= 2.0)) return std::nan("");
  return std::sqrt(G / (G - 1.0) * ss) / static_cast<double>(n);
}

}  // namespace assess_detail

// ------------------------------------------------------------------------------------------------
// concordance index
// ------------------------------------------------------------------------------------------------
// A case is a subject with an event of `interest` at a time <= tau. Its controls are of two kinds:
//   A: subjects still event-free after it (time larger, or the same time and censored);
//   B: with competing risks, subjects who failed from another cause at or before its time
//      (Wolbers et al. 2009); a competing failure after it is a control of kind A.
// Events of interest at the same time are not compared. A pair is concordant when the case has the
// higher risk score; tied scores count 1/2. Pair weights: 1 (Harrell; Wolbers 2009), or inverse
// probability of censoring weights (Uno et al. 2011 for one event type; Wolbers et al. 2014,
// Biostatistics 15:526-539, with competing risks): 1/G(T_i-)^2 for kind A (case and control both
// uncensored up to T_i; at tied times censorings come after the events, so G at T_i-), and
// 1/{G(T_i-) G(T_j-)} for kind B (case uncensored up to T_i, control up to its own failure T_j).
// Without competing risks there are no pairs of kind B and the weights are those of Uno (equal to
// survival::concordance(timewt = "n/G2")). Censorings tied with a case (two conventions, argument exclude_tied):
//   false: a control censored at T_i is of kind A (events precede censorings), so it is still observed at T_i with
//     probability G(T_i-) and the weight is 1/G(T_i-)^2 (survival::concordance);
//   true: Wolbers et al. (2014), sec. 3.2-3.3, A_ij = I(T_i < T_j) strictly, eqs. (3.2) (weight 1) and (3.4) with weight
//     1/{G(T_i-) G(T_i)}, G(T_i) the Kaplan-Meier value after the censorings at T_i.
// Both are consistent and agree when no censoring time equals an event time of interest. C = sum of weight x (1, 1/2 or 0) / sum of weights;
// standard error from the infinitesimal jackknife: dfbeta_u = (N_u - C D_u) / D, with N_u and D_u
// the weighted concordance and the weight of the pairs that contain subject u (in either role);
// var = sum dfbeta_u^2 (the estimation of G is ignored, as in survival::concordance).
struct ConcordanceResult {
  double c = std::nan(""), se = std::nan("");
  double concordant = 0.0, discordant = 0.0, tied = 0.0;   // weighted counts of the pairs
  double pairs = 0.0;                                       // unweighted number of comparable pairs
};

// gown (null: the marginal Kaplan-Meier G(T_i-)): G(T_i- | x_i) of every subject from a covariate-dependent censoring model
// cwt (null: 1): case weights, the pair weight is multiplied by cwt_i cwt_j (extension, project rule 10(c)); cluster (null: none): codes
// 0, 1, ... for the cluster-summed jackknife (see the header note); pairs is then the sum of cwt_i cwt_j over the comparable pairs.
inline ConcordanceResult concordance_index(std::size_t n, const double* time, const int* cause, int interest,
                                           const double* risk, double tau, bool uno, double* dfbeta = nullptr,
                                           const double* gown = nullptr, const double* cwt = nullptr, const int* cluster = nullptr,
                                           bool exclude_tied = false) {
  using namespace assess_detail;
  ConcordanceResult res;
  std::size_t R = 0;
  const std::vector<std::size_t> rk = dense_ranks(risk, n, R);
  const std::vector<double> gm = gown ? std::vector<double>(gown, gown + n) : uno ? g_minus(time, cause, n, cwt) : std::vector<double>(n, 1.0);   // Harrell: no weights
  auto cv = [&](std::size_t i) { return cwt ? cwt[i] : 1.0; };
  auto inv = [](double g) { return g > 0.0 ? 1.0 / g : 0.0; };
  auto competing = [&](std::size_t i) { return cause[i] != 0 && cause[i] != interest; };
  // aA, aB: weight factors of a case in pairs of kind A and B; b: factor of a competing control (B)
  std::vector<double> aA(n, 0.0), aB(n, 0.0), b(n, 0.0);
  // with exclude_tied, G(T_i) = G(T_i-) (1 - c / Y): c the weight of the censorings at T_i, Y the weight at risk of censoring
  // (time > T_i, plus the censored at T_i); Kaplan-Meier with events before censorings, as g_minus()
  std::vector<double> gv = gm;
  if (exclude_tied && uno && !gown) {
    std::vector<std::size_t> o(n);
    std::iota(o.begin(), o.end(), 0);
    stable_order(o, time);
    double after = 0.0;
    for (std::size_t i = 0; i < n; ++i) after += cv(i);
    for (std::size_t i = 0; i < n;) {
      std::size_t j = i; double c = 0.0, leave = 0.0;
      for (; j < n && time[o[j]] == time[o[i]]; ++j) { leave += cv(o[j]); if (cause[o[j]] == 0) c += cv(o[j]); }
      after -= leave;
      const double Y = after + c;
      for (std::size_t q = i; q < j; ++q) gv[o[q]] = (c > 0.0 && Y > 0.0) ? gm[o[q]] * (1.0 - c / Y) : gm[o[q]];
      i = j;
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (cause[i] == interest && time[i] <= tau) { aA[i] = cv(i) * (uno ? inv(gm[i]) * inv(gv[i]) : 1.0); aB[i] = cv(i) * (uno ? inv(gm[i]) : 1.0); }
    if (competing(i)) b[i] = cv(i) * (uno ? inv(gm[i]) : 1.0);
  }
  std::vector<std::size_t> asc(n);
  std::iota(asc.begin(), asc.end(), 0);
  stable_order(asc, time);
  // blocks of tied times in ascending order: [start, end) into asc
  std::vector<std::size_t> bs;
  for (std::size_t i = 0; i < n; ++i) if (i == 0 || time[asc[i]] != time[asc[i - 1]]) bs.push_back(i);
  bs.push_back(n);
  const std::size_t nb = bs.size() - 1;
  std::vector<double> Nu(n, 0.0), Du(n, 0.0);
  double cnt_lo = 0.0, cnt_eq = 0.0, cnt_hi = 0.0, npairs = 0.0;
  auto add_case = [&](std::size_t k, double w, double lo, double eq, double tot, double cnt) {
    const double hi = tot - lo - eq;
    Nu[k] += w * (lo + 0.5 * eq); Du[k] += w * tot;
    cnt_lo += w * lo; cnt_eq += w * eq; cnt_hi += w * hi; npairs += cnt;
  };
  // kind A, cases: the controls at risk after the case (descending; censored at the same time count unless exclude_tied)
  {
    Fenwick F(R);
    for (std::size_t q = nb; q-- > 0;) {
      const std::size_t s = bs[q], e = bs[q + 1];
      if (!exclude_tied) for (std::size_t r = s; r < e; ++r) if (cause[asc[r]] == 0) F.add(rk[asc[r]], cv(asc[r]));
      for (std::size_t r = s; r < e; ++r) {
        const std::size_t k = asc[r];
        if (aA[k] == 0.0) continue;
        const double lo = F.prefix(rk[k]), eq = F.at(rk[k]), tot = F.total();
        add_case(k, aA[k], lo, eq, tot, tot * cv(k));
      }
      for (std::size_t r = s; r < e; ++r) if (cause[asc[r]] != 0 || exclude_tied) F.add(rk[asc[r]], cv(asc[r]));
    }
  }
  // kind B, cases: the competing failures at or before the case (ascending), control weights b
  const bool causes = std::any_of(b.begin(), b.end(), [](double v) { return v > 0.0; });
  if (causes) {
    Fenwick F(R), C(R);
    for (std::size_t q = 0; q < nb; ++q) {
      const std::size_t s = bs[q], e = bs[q + 1];
      for (std::size_t r = s; r < e; ++r) if (b[asc[r]] > 0.0) { F.add(rk[asc[r]], b[asc[r]]); C.add(rk[asc[r]], cv(asc[r])); }
      for (std::size_t r = s; r < e; ++r) {
        const std::size_t k = asc[r];
        if (aB[k] == 0.0) continue;
        const double lo = F.prefix(rk[k]), eq = F.at(rk[k]), tot = F.total();
        add_case(k, aB[k], lo, eq, tot, C.total() * cv(k));
      }
    }
  }
  // every subject as a control (for the jackknife): the weighted cases it is compared with
  {
    // kind A (ascending): an event of interest at u is a control of the cases strictly before u,
    // a censored subject of the cases up to u (strictly before u with exclude_tied), a competing failure of the cases
    // strictly before u
    Fenwick CA(R);
    auto as_control = [&](std::size_t k, const Fenwick& T, double f) {
      const double tot = T.total(), eq = T.at(rk[k]), gt = tot - T.prefix(rk[k]) - eq;
      Nu[k] += f * (gt + 0.5 * eq); Du[k] += f * tot;
    };
    for (std::size_t q = 0; q < nb; ++q) {
      const std::size_t s = bs[q], e = bs[q + 1];
      for (std::size_t r = s; r < e; ++r) if (cause[asc[r]] != 0) as_control(asc[r], CA, cv(asc[r]));
      if (exclude_tied) for (std::size_t r = s; r < e; ++r) if (cause[asc[r]] == 0) as_control(asc[r], CA, cv(asc[r]));
      for (std::size_t r = s; r < e; ++r) if (aA[asc[r]] > 0.0) CA.add(rk[asc[r]], aA[asc[r]]);
      if (!exclude_tied) for (std::size_t r = s; r < e; ++r) if (cause[asc[r]] == 0) as_control(asc[r], CA, cv(asc[r]));
    }
    // kind B (descending): a competing failure at u is a control of the cases at or after u
    Fenwick CB(causes ? R : 0);
    for (std::size_t q = causes ? nb : 0; q-- > 0;) {
      const std::size_t s = bs[q], e = bs[q + 1];
      for (std::size_t r = s; r < e; ++r) if (aB[asc[r]] > 0.0) CB.add(rk[asc[r]], aB[asc[r]]);
      for (std::size_t r = s; r < e; ++r) if (b[asc[r]] > 0.0) as_control(asc[r], CB, b[asc[r]]);
    }
  }
  const double den = cnt_lo + cnt_eq + cnt_hi;
  res.concordant = cnt_lo; res.discordant = cnt_hi; res.tied = cnt_eq; res.pairs = npairs;
  if (!(den > 0.0)) return res;
  res.c = (cnt_lo + 0.5 * cnt_eq) / den;
  std::vector<double> dv(n);
  for (std::size_t k = 0; k < n; ++k) {
    dv[k] = (Nu[k] - res.c * Du[k]) / den;
    if (dfbeta) dfbeta[k] = dv[k];
  }
  res.se = se_if(dv, cluster, false);
  return res;
}

// ------------------------------------------------------------------------------------------------
// Influence function of the estimation of the Kaplan-Meier censoring weights (Blanche, Dartigues & Jacqmin-Gadda 2013, sec. 3.2 and
// Appendix; the estimator itself: Gerds & Schumacher 2006, sec. 5, eq. (4)). A measure theta whose weights are 1 / G(X_j- ^ t), G the Kaplan-Meier estimate of the
// censoring distribution, has the influence function (known-weights part) + (this term). With a_j the known-weights part of subject j,
// that is n d theta / d(weight_j) x weight_j,
//     term_i = u_i int_0^t [ sum_j a_j 1(X_j > s) / Y(s) ] dM_i(s),   dM_i = dN_i^C - Y_i dLambda^C,
// Y(s) = sum_j u_j 1(X_j > s) + (weight of the censorings at s), the weighted number at risk of the censoring process (events before
// censorings at tied times, as in ipcw_weights()), Lambda^C the Nelson-Aalen estimate of the censoring hazard, u_i the case weight.
// The first-order expansion of 1 / G in G gives the sign and the factor 1 / Y; with u_i = 1 it is the term of
// riskRegression::Score(conservative = FALSE) with a Kaplan-Meier censoring model. Case weights and clusters (summing psi within
// clusters) are an extension (project rule 10(c)), checked against repeated rows and a bootstrap that re-estimates G.
// ------------------------------------------------------------------------------------------------
inline std::vector<double> censoring_if(const std::vector<double>& time, const std::vector<int>& cause, double t,
                                        const std::vector<double>& a, const std::vector<double>* uw, const std::vector<std::size_t>* by_time = nullptr) {
  const std::size_t n = time.size();
  std::vector<std::size_t> own;
  if (!by_time) { own.resize(n); std::iota(own.begin(), own.end(), 0); stable_order(own, time); }
  const std::vector<std::size_t>& ord = by_time ? *by_time : own;
  auto u = [&](std::size_t k) { return uw ? (*uw)[k] : 1.0; };
  double Ytot = 0.0, Atot = 0.0;                       // sums of u_j and a_j over the subjects with X_j >= the current time
  for (std::size_t k = 0; k < n; ++k) { Ytot += u(k); Atot += a[k]; }
  // H: sum of Phi dLambda over the censoring times before s; nothing is added to it after t
  std::vector<double> psi(n);
  double H = 0.0;
  std::size_t i = 0;
  while (i < n && time[ord[i]] <= t) {
    const double s = time[ord[i]];
    double cens = 0.0, leave = 0.0, aleave = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == s; ++j) {
      const std::size_t k = ord[j];
      if (cause[k] == 0) cens += u(k);
      leave += u(k); aleave += a[k];
    }
    const double Y = Ytot - leave + cens;             // at risk of censoring at s: X > s, plus the censored at s
    const double Q = Atot - aleave;                   // sum of a_j with X_j > s
    double phi = 0.0, dH = 0.0;
    if (cens > 0.0 && Y > 0.0) { phi = Q / Y; dH = phi * cens / Y; }
    for (std::size_t q = i; q < j; ++q) { const std::size_t k = ord[q]; psi[k] = u(k) * (cause[k] == 0 ? phi - (H + dH) : -H); }
    H += dH;
    Ytot -= leave; Atot -= aleave;
    i = j;
  }
  for (; i < n; ++i) psi[ord[i]] = u(ord[i]) * -H;     // under observation after t: the integral up to t
  return psi;
}

// ------------------------------------------------------------------------------------------------
// Influence of the estimation of the censoring distribution on a measure with inverse probability of censoring weights, for the three
// estimators of sc_ipcw_weights: marginal Kaplan-Meier (type 1), Kaplan-Meier within strata (type 2: the strata are independent, so the
// term of type 1 is formed within each stratum), and a Cox model with Breslow baseline, stratified when strata are given (type 3).
// For a measure with known-weights part a_j (see censoring_if) the term of subject i is  psi_i = sum_j a_j phi_ij,  phi_ij the
// influence of subject i on log w_j = Lambda_j(u_j) (cumulative censoring hazard of j up to u_j). Cox model: Lambda_j = Lambda0_k(u_j) e^{eta_j},
//   phi_ij = e^{eta_j} [ IF_i Lambda0_k(u_j) - B_k(u_j)' g_i ] + Lambda0_k(u_j) e^{eta_j} z_j' g_i,
//   IF_i Lambda0_k(t) = u_i int_0^t dM_i / S0_k  (i in stratum k),  B_k(t) = int_0^t S1_k / S0_k dLambda0_k,  g_i = I^{-1} U_i
// (the influence of the partial likelihood estimate; U_i the score residual, I the observed information, all with case weights u_i), as in
// Andersen & Gill (1982) and Therneau & Grambsch (2000), sec. 4.5 (score residuals) and 7.1 (D = U I^-1); for the use in the Brier score and the AUC with Kaplan-Meier weights
// Blanche et al. (2013), Appendix; Cox weights: Gerds & Schumacher (2006), sec. 5.2. The Cox-model term itself is an extension (project rule
// 10(c)), equal to riskRegression::Score(cens.model = "cox", conservative = FALSE) to 1e-9 (test-assess-oracle.R). Breslow handling of ties, as the censoring model of sc_ipcw_weights. The term sums over j in
// O(n log n) with Q_k(s) = sum_{j in k} a_j e^{eta_j} 1(X_j > s). Case weights and clusters: extension (project rule 10(c)).
// ------------------------------------------------------------------------------------------------
class CensIF {
 public:
  // type: 0 none, 1 marginal Kaplan-Meier, 2 Kaplan-Meier within strata, 3 Cox on the p columns of X (row-major; strata may be null)
  CensIF(int type, const std::vector<double>& time, const std::vector<int>& cause, const std::vector<double>* uw, std::size_t p = 0,
         const double* X = nullptr, const int* strata = nullptr)
      : type_(type), time_(time), cause_(cause), uw_(uw), p_(p), X_(X), strata_(strata) {
    n_ = time.size();
    if (type_ == 1 || (type_ == 2 && !strata_)) { ord_.resize(n_); std::iota(ord_.begin(), ord_.end(), 0); stable_order(ord_, time_); }      // one sort for every horizon and measure
    if (type_ == 3) setup_cox();
  }
  bool active() const { return type_ >= 1 && ok_; }
  std::vector<double> psi(double t, const std::vector<double>& a) const {
    if (type_ == 1 || type_ == 2) {
      if (type_ == 1 || !strata_) return censoring_if(time_, cause_, t, a, uw_, &ord_);
      int S = 0;
      for (std::size_t i = 0; i < n_; ++i) S = std::max(S, strata_[i] + 1);
      std::vector<double> out(n_, 0.0);
      for (int s = 0; s < S; ++s) {
        std::vector<std::size_t> idx;
        for (std::size_t i = 0; i < n_; ++i) if (strata_[i] == s) idx.push_back(i);
        if (idx.empty()) continue;
        std::vector<double> tt(idx.size()), aa(idx.size()), uu(idx.size(), 1.0);
        std::vector<int> cc(idx.size());
        for (std::size_t q = 0; q < idx.size(); ++q) { tt[q] = time_[idx[q]]; cc[q] = cause_[idx[q]]; aa[q] = a[idx[q]]; if (uw_) uu[q] = (*uw_)[idx[q]]; }
        const std::vector<double> r = censoring_if(tt, cc, t, aa, uw_ ? &uu : nullptr);
        for (std::size_t q = 0; q < idx.size(); ++q) out[idx[q]] = r[q];
      }
      return out;
    }
    return cox_psi(t, a);
  }

 private:
  int type_;
  const std::vector<double>& time_;
  const std::vector<int>& cause_;
  const std::vector<double>* uw_;
  std::size_t p_, n_ = 0;
  const double* X_;
  std::vector<double> Xc_;                             // Cox: the covariates centred at their means and in units of their scale
  const int* strata_;
  std::vector<std::size_t> ord_;                       // subjects in order of time (one Kaplan-Meier estimate)
  bool ok_ = true;
  // Cox: per stratum, the censoring times (ascending) and the quantities at them
  struct Stratum {
    std::vector<double> T, dN, S0, L, Bsum;           // times, censoring weight, S0, Lambda0 (inclusive), and per time a block of p values of B (inclusive)
    std::vector<double> S1;                            // p values per time
    std::vector<double> Bc;                            // p values per time: B(T_m) inclusive
  };
  std::vector<Stratum> st_;
  std::vector<double> e_, g_;                          // e^eta_i, g_i (p values per subject)
  std::vector<double> Linc_;                           // Lambda0(X_i) inclusive for every subject (own stratum)
  std::vector<double> Bc_own_;                         // B(X_i) inclusive, p values per subject
  double u(std::size_t i) const { return uw_ ? (*uw_)[i] : 1.0; }
  int sk(std::size_t i) const { return strata_ ? strata_[i] : 0; }

  static bool solve(std::vector<double> A, std::size_t p, std::vector<double>& rhs /* p x m */, std::size_t m) {
    for (std::size_t c = 0; c < p; ++c) {
      std::size_t piv = c;
      for (std::size_t r = c + 1; r < p; ++r) if (std::fabs(A[r * p + c]) > std::fabs(A[piv * p + c])) piv = r;
      if (!(std::fabs(A[piv * p + c]) > 1e-300)) return false;
      if (piv != c) { for (std::size_t k = 0; k < p; ++k) std::swap(A[c * p + k], A[piv * p + k]); for (std::size_t k = 0; k < m; ++k) std::swap(rhs[c * m + k], rhs[piv * m + k]); }
      for (std::size_t r = c + 1; r < p; ++r) {
        const double f = A[r * p + c] / A[c * p + c];
        for (std::size_t k = c; k < p; ++k) A[r * p + k] -= f * A[c * p + k];
        for (std::size_t k = 0; k < m; ++k) rhs[r * m + k] -= f * rhs[c * m + k];
      }
    }
    for (std::size_t c = p; c-- > 0;) {
      for (std::size_t k = 0; k < m; ++k) {
        double s = rhs[c * m + k];
        for (std::size_t q = c + 1; q < p; ++q) s -= A[c * p + q] * rhs[q * m + k];
        rhs[c * m + k] = s / A[c * p + c];
      }
    }
    return true;
  }

  void setup_cox() {
    const std::size_t n = n_, p = p_;
    std::vector<int> cens(n);
    std::size_t ncens = 0;
    for (std::size_t i = 0; i < n; ++i) { cens[i] = cause_[i] == 0 && u(i) > 0.0; ncens += cens[i]; }
    if (ncens == 0 || p == 0) { ok_ = false; return; }
    std::vector<double> w(n); for (std::size_t i = 0; i < n; ++i) w[i] = u(i);
    // psi does not depend on the origin or the unit of the covariates, nor on a common factor of the e^eta (every one is divided by an
    // S0): with centred covariates and the largest e^eta equal to 1 nothing overflows and no digits are lost in S2/S0 - (S1/S0)^2
    Xc_.assign(X_, X_ + n * p);
    for (std::size_t k = 0; k < p; ++k) {
      long double sum = 0.0L;
      for (std::size_t i = 0; i < n; ++i) sum += X_[i * p + k];
      const double mean = static_cast<double>(sum / static_cast<long double>(n));
      double big = 0.0;
      for (std::size_t i = 0; i < n; ++i) { Xc_[i * p + k] -= mean; big = std::max(big, std::fabs(Xc_[i * p + k])); }
      if (big > 0.0) for (std::size_t i = 0; i < n; ++i) Xc_[i * p + k] /= big;
    }
    X_ = Xc_.data();
    CoxModel m(n, p, time_.data(), cens.data(), X_, uw_ ? w.data() : nullptr, BRESLOW, nullptr, strata_, nullptr);
    if (m.n_events() == 0) { ok_ = false; return; }
    const FitResult fr = newton_fit(m, std::vector<double>(p, 0.0), 100, 1e-10);
    if (!fr.converged || fr.flags != 0) { ok_ = false; return; }
    const std::vector<double>& beta = fr.beta;
    e_.assign(n, 0.0);                                   // a subject of weight 0 has no part in any sum
    double top = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < n; ++i) { for (std::size_t k = 0; k < p; ++k) e_[i] += X_[i * p + k] * beta[k]; if (u(i) > 0.0) top = std::max(top, e_[i]); }
    for (std::size_t i = 0; i < n; ++i) e_[i] = u(i) > 0.0 ? std::exp(e_[i] - top) : 0.0;
    int S = 1;
    for (std::size_t i = 0; i < n; ++i) S = std::max(S, sk(i) + 1);
    st_.assign(static_cast<std::size_t>(S), Stratum());
    std::vector<double> info(p * p, 0.0);
    Linc_.assign(n, 0.0); Bc_own_.assign(n * p, 0.0);
    std::vector<double> Sown1(n * p, 0.0), Sown0(n, 0.0);   // S1/S0 and S0 at the subject's own time (inclusive risk set X >= s)
    for (int s = 0; s < S; ++s) {
      std::vector<std::size_t> ord;
      for (std::size_t i = 0; i < n; ++i) if (sk(i) == s) ord.push_back(i);
      std::sort(ord.begin(), ord.end(), [&](std::size_t x, std::size_t y) { return time_[x] > time_[y]; });   // descending
      std::vector<double> s1(p, 0.0), s2(p * p, 0.0);
      double s0 = 0.0;
      Stratum& K = st_[static_cast<std::size_t>(s)];
      std::vector<double> Td, dNd, S0d, S1d, S2d;           // collected in descending order
      for (std::size_t i = 0; i < ord.size();) {
        const double tm = time_[ord[i]];
        std::size_t j = i; double dn = 0.0;
        for (; j < ord.size() && time_[ord[j]] == tm; ++j) {
          const std::size_t k = ord[j]; const double wk = u(k) * e_[k];
          s0 += wk;
          for (std::size_t a1 = 0; a1 < p; ++a1) { s1[a1] += wk * X_[k * p + a1]; for (std::size_t a2 = 0; a2 < p; ++a2) s2[a1 * p + a2] += wk * X_[k * p + a1] * X_[k * p + a2]; }
          if (cens[k]) dn += u(k);
        }
        if (dn > 0.0) {
          Td.push_back(tm); dNd.push_back(dn); S0d.push_back(s0);
          for (std::size_t a1 = 0; a1 < p; ++a1) S1d.push_back(s1[a1]);
          for (std::size_t a1 = 0; a1 < p * p; ++a1) S2d.push_back(s2[a1]);
          for (std::size_t a1 = 0; a1 < p; ++a1) for (std::size_t a2 = 0; a2 < p; ++a2) info[a1 * p + a2] += dn * (s2[a1 * p + a2] / s0 - s1[a1] * s1[a2] / (s0 * s0));
        }
        i = j;
      }
      const std::size_t M = Td.size();
      K.T.resize(M); K.dN.resize(M); K.S0.resize(M); K.S1.resize(M * p); K.L.resize(M); K.Bc.resize(M * p);
      double L = 0.0; std::vector<double> Bacc(p, 0.0);
      for (std::size_t q = 0; q < M; ++q) {                  // ascending
        const std::size_t r = M - 1 - q;
        K.T[q] = Td[r]; K.dN[q] = dNd[r]; K.S0[q] = S0d[r];
        for (std::size_t a1 = 0; a1 < p; ++a1) K.S1[q * p + a1] = S1d[r * p + a1];
        L += K.dN[q] / K.S0[q];
        for (std::size_t a1 = 0; a1 < p; ++a1) { Bacc[a1] += K.dN[q] * K.S1[q * p + a1] / (K.S0[q] * K.S0[q]); K.Bc[q * p + a1] = Bacc[a1]; }
        K.L[q] = L;
      }
      // Lambda0 and B at each subject's own time (inclusive), by binary search
      for (std::size_t k : ord) {
        const std::size_t q = static_cast<std::size_t>(std::upper_bound(K.T.begin(), K.T.end(), time_[k]) - K.T.begin());
        if (q > 0) { Linc_[k] = K.L[q - 1]; for (std::size_t a1 = 0; a1 < p; ++a1) Bc_own_[k * p + a1] = K.Bc[(q - 1) * p + a1]; }
        // S1/S0 at the subject's time if it is a censoring time of the stratum
        const std::size_t r = static_cast<std::size_t>(std::lower_bound(K.T.begin(), K.T.end(), time_[k]) - K.T.begin());
        if (cens[k] && r < K.T.size() && K.T[r] == time_[k]) {
          Sown0[k] = K.S0[r];
          for (std::size_t a1 = 0; a1 < p; ++a1) Sown1[k * p + a1] = K.S1[r * p + a1] / K.S0[r];
        }
      }
    }
    // score residuals U_i and g_i = I^{-1} U_i
    std::vector<double> U(p * n, 0.0);                       // p x n, column i = U_i
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t a1 = 0; a1 < p; ++a1) {
        double v = 0.0;
        if (cens[i]) v += X_[i * p + a1] - Sown1[i * p + a1];
        v -= e_[i] * (X_[i * p + a1] * Linc_[i] - Bc_own_[i * p + a1]);
        U[a1 * n + i] = u(i) * v;
      }
    if (!solve(info, p, U, n)) { ok_ = false; return; }
    g_.assign(n * p, 0.0);
    for (std::size_t i = 0; i < n; ++i) for (std::size_t a1 = 0; a1 < p; ++a1) g_[i * p + a1] = U[a1 * n + i];
  }

  std::vector<double> cox_psi(double t, const std::vector<double>& a) const {
    const std::size_t n = n_, p = p_;
    std::vector<double> out(n, 0.0);
    std::vector<double> c(p, 0.0);
    for (std::size_t s = 0; s < st_.size(); ++s) {
      const Stratum& K = st_[s];
      const std::size_t M = K.T.size();
      if (M == 0) continue;
      // Q at each censoring time: sum of a_j e_j over the stratum with X_j > T_m  (subjects sorted by time)
      std::vector<std::size_t> idx;
      for (std::size_t i = 0; i < n; ++i) if (sk(i) == static_cast<int>(s) && a[i] != 0.0) idx.push_back(i);
      std::sort(idx.begin(), idx.end(), [&](std::size_t x, std::size_t y) { return time_[x] < time_[y]; });
      std::vector<double> suffix(idx.size() + 1, 0.0);
      for (std::size_t q = idx.size(); q-- > 0;) suffix[q] = suffix[q + 1] + a[idx[q]] * e_[idx[q]];
      std::vector<double> qm(M, 0.0), C1(M, 0.0);
      double acc = 0.0;
      for (std::size_t m = 0; m < M; ++m) {
        const std::size_t first = static_cast<std::size_t>(std::upper_bound(idx.begin(), idx.end(), K.T[m],
                                  [&](double v, std::size_t id) { return v < time_[id]; }) - idx.begin());   // first subject with X > T_m
        const double Q = suffix[first];
        qm[m] = Q / K.S0[m];
        if (K.T[m] <= t) acc += qm[m] * K.dN[m] / K.S0[m];
        C1[m] = acc;
      }
      // c vector: sum_j a_j e_j (Lambda0(u_j) z_j - B(u_j))
      for (std::size_t j : idx) {
        const bool later = time_[j] > t;
        const std::size_t q = later ? static_cast<std::size_t>(std::upper_bound(K.T.begin(), K.T.end(), t) - K.T.begin())
                                    : static_cast<std::size_t>(std::lower_bound(K.T.begin(), K.T.end(), time_[j]) - K.T.begin());
        const double L = q > 0 ? K.L[q - 1] : 0.0;
        for (std::size_t a1 = 0; a1 < p; ++a1) c[a1] += a[j] * e_[j] * (L * X_[j * p + a1] - (q > 0 ? K.Bc[(q - 1) * p + a1] : 0.0));
      }
      // term 1 for the subjects of this stratum
      for (std::size_t i = 0; i < n; ++i) {
        if (sk(i) != static_cast<int>(s)) continue;
        const double x = std::fmin(time_[i], t);
        const std::size_t q = static_cast<std::size_t>(std::upper_bound(K.T.begin(), K.T.end(), x) - K.T.begin());
        double v = -e_[i] * (q > 0 ? C1[q - 1] : 0.0);
        if (cause_[i] == 0 && time_[i] <= t) {
          const std::size_t r = static_cast<std::size_t>(std::lower_bound(K.T.begin(), K.T.end(), time_[i]) - K.T.begin());
          if (r < M && K.T[r] == time_[i]) v += qm[r];
        }
        out[i] = u(i) * v;
      }
    }
    for (std::size_t i = 0; i < n; ++i) { double v = 0.0; for (std::size_t a1 = 0; a1 < p; ++a1) v += g_[i * p + a1] * c[a1]; out[i] += v; }
    return out;
  }
};

// ------------------------------------------------------------------------------------------------
// influence functions of the IPCW AUC and Brier score at t with the censoring weights treated as
// known (conservative; riskRegression::Score(..., conservative = TRUE)); se = sd(IF) / sqrt(n)
// ------------------------------------------------------------------------------------------------
inline void score_influence(const std::vector<double>& time, const std::vector<int>& cause, int interest,
                            const std::vector<double>& pred, double t, std::vector<double>& if_auc, std::vector<double>& if_brier,
                            double& auc, double& brier, const std::vector<double>* wext = nullptr,
                            const std::vector<double>* uw = nullptr, const CensIF* ci = nullptr, bool event_free = false,
                            int which = 3, const std::vector<std::size_t>* by_pred = nullptr) {
  // which: 1 the Brier score, 2 the AUC, 3 both (the other outputs are left alone); by_pred (null: found here): the subjects in order of pred
  // event_free: subjects with a competing event by t are neither cases nor controls (Blanche et al. 2013, eq. (1) and (8)); this
  //   concerns the AUC only, so the Brier score of such a call must not be used.
  // ci (null: none): add the influence of the estimation of the censoring distribution (CensIF)
  // uw (null: 1): case weights; they multiply the censoring weights (the subject's data include its weight)
  const std::size_t n = time.size();
  const std::vector<double> w0 = wext ? *wext : ipcw_weights(time, cause, t, uw);
  std::vector<double> w(w0);
  const bool want_auc = (which & 2) != 0, want_brier = (which & 1) != 0;
  if (uw) for (std::size_t i = 0; i < n; ++i) w[i] *= (*uw)[i];
  double Vsum = 0.0;
  for (std::size_t i = 0; i < n; ++i) Vsum += uw ? (*uw)[i] : 1.0;
  const double nn = static_cast<double>(n);
  double mu = 0.0;
  if (want_auc) {
  std::vector<double> cw(n, 0.0), vw(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    if (w[i] <= 0.0) continue;
    if (event_free && time[i] <= t && cause[i] != interest) continue;
    if (time[i] <= t && cause[i] == interest) cw[i] = w[i]; else vw[i] = w[i];
  }
  double sc = 0.0, sv = 0.0;
  for (std::size_t i = 0; i < n; ++i) { sc += cw[i]; sv += vw[i]; }
  // A_i = (1/n) sum_j vw_j s(r_i, r_j), B_i = (1/n) sum_j cw_j s(r_j, r_i); s = 1 if first larger, 1/2 if tied
  std::vector<std::size_t> own;
  if (!by_pred) { own.resize(n); std::iota(own.begin(), own.end(), 0); stable_order(own, pred); }
  const std::vector<std::size_t>& ord = by_pred ? *by_pred : own;
  // everything below in order of the predicted risk: one reading and one writing of the subjects' own positions
  std::vector<double> A(n), B(n), co(n), vo(n), po(n);
  for (std::size_t q = 0; q < n; ++q) { const std::size_t k = ord[q]; co[q] = cw[k]; vo[q] = vw[k]; po[q] = pred[k]; }
  double below_v = 0.0, below_c = 0.0;
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    double bv = 0.0, bc = 0.0;
    for (; j < n && po[j] == po[i]; ++j) { bv += vo[j]; bc += co[j]; }
    for (std::size_t q = i; q < j; ++q) {
      A[q] = (below_v + 0.5 * bv) / nn;
      B[q] = ((sc - below_c - bc) + 0.5 * bc) / nn;
    }
    below_v += bv; below_c += bc;
    i = j;
  }
  const double Wbar = sc / nn, Vbar = sv / nn; mu = Wbar * Vbar;
  double nu = 0.0;
  for (std::size_t q = 0; q < n; ++q) nu += co[q] * A[q];
  nu /= nn;
  if (mu > 0.0) if_auc.resize(n); else if_auc.assign(n, std::nan(""));
  auc = mu > 0.0 ? nu / mu : std::nan("");
  if (mu > 0.0)
    for (std::size_t q = 0; q < n; ++q)
      if_auc[ord[q]] = ((co[q] * A[q] + vo[q] * B[q]) * mu - nu * (co[q] * Vbar + vo[q] * Wbar)) / (mu * mu);
  }
  std::vector<double> part;                          // w_i (y_i - pred_i)^2
  if (want_brier) {
  part.resize(n);
  brier = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double y = (time[i] <= t && cause[i] == interest) ? 1.0 : 0.0;
    part[i] = w[i] * (y - pred[i]) * (y - pred[i]);
    brier += part[i];
  }
  brier /= Vsum;
  if_brier.resize(n);
  for (std::size_t i = 0; i < n; ++i) if_brier[i] = (part[i] - brier * (uw ? (*uw)[i] : 1.0)) * nn / Vsum;
  }
  if (ci && ci->active()) {
    if (want_brier) {
      for (std::size_t i = 0; i < n; ++i) part[i] = part[i] * nn / Vsum;
      const std::vector<double> cb = ci->psi(t, part);
      for (std::size_t i = 0; i < n; ++i) if_brier[i] += cb[i];
    }
    if (mu > 0.0) {
      const std::vector<double> cc = ci->psi(t, if_auc);
      for (std::size_t i = 0; i < n; ++i) if_auc[i] += cc[i];
    }
  }
}

// ------------------------------------------------------------------------------------------------
// smooth calibration at t (Austin, Harrell & van Klaveren 2020)
// ------------------------------------------------------------------------------------------------
// The predicted risks are clamped to [1e-10, 1 - 1e-10] before the complementary log-log. observed
// receives the calibrated risk of every subject. Returns false (and NaN measures) when the three
// knots are not distinct or the model cannot be fitted.
struct SmoothCalibration { double ici = std::nan(""), e50 = std::nan(""), e90 = std::nan(""); bool ok = false; };

// uw (null: 1): case weights. The knots are weighted quantiles (type 7 for the multiset in which subject i is repeated uw_i times, the
// step quantile function being interpolated between the two neighbouring ranks), the Cox model is the weighted one, the Fine-Gray model
// is the weighted Fine-Gray model (FineGrayModel with case weights, the score of the repeated data set), ICI is the weighted
// mean and E50, E90 the weighted quantiles of |observed - predicted| (extension, project rule 10(c); equal to the repeated data set).
inline SmoothCalibration smooth_calibration(const std::vector<double>& time, const std::vector<int>& cause, int interest,
                                            const std::vector<double>& pred, double t, std::vector<double>* observed = nullptr,
                                            const std::vector<double>* uw = nullptr, const std::vector<double>* grid = nullptr,
                                            std::vector<double>* grid_obs = nullptr) {
  // grid (null: none): predicted risks at which the calibrated risk of the fitted curve is also returned in grid_obs (NaN when the curve cannot be fitted)
  using namespace assess_detail;
  SmoothCalibration out;
  const std::size_t n = time.size();
  if (grid && grid_obs) grid_obs->assign(grid->size(), std::nan(""));
  auto uv = [&](std::size_t i) { return uw ? (*uw)[i] : 1.0; };
  if (observed) observed->assign(n, std::nan(""));
  if (n < 5) return out;
  std::vector<double> x(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double r = std::fmin(std::fmax(pred[i], 1e-10), 1.0 - 1e-10);
    x[i] = std::log(-std::log1p(-r));
  }
  std::vector<double> xs(x);
  std::sort(xs.begin(), xs.end());
  double k1, k2, k3;
  if (!uw) { k1 = quantile7_sorted(xs, 0.1); k2 = quantile7_sorted(xs, 0.5); k3 = quantile7_sorted(xs, 0.9); }
  else { k1 = wquantile7(x, *uw, 0.1); k2 = wquantile7(x, *uw, 0.5); k3 = wquantile7(x, *uw, 0.9); }
  if (!(k1 < k2 && k2 < k3)) return out;
  const NaturalSpline ns = ns_setup(std::vector<double>{k2}, k1, k3);
  const std::size_t p = 2;
  std::vector<double> X(n * p);
  for (std::size_t i = 0; i < n; ++i) {
    const std::vector<double> b = ns_row(ns, x[i]);
    if (b.size() != p) return out;
    X[i * p] = b[0]; X[i * p + 1] = b[1];
  }
  bool comp = false; std::size_t events = 0;
  for (std::size_t i = 0; i < n; ++i) { comp = comp || (cause[i] != 0 && cause[i] != interest && uv(i) > 0.0); events += (cause[i] == interest && uv(i) > 0.0); }
  if (events < 3) return out;
  std::vector<double> beta, et, H;
  if (!comp) {
    std::vector<int> st(n);
    for (std::size_t i = 0; i < n; ++i) st[i] = cause[i] == interest;
    CoxModel m(n, p, time.data(), st.data(), X.data(), uw ? uw->data() : nullptr, EFRON);   // Efron ties with and without weights, as survival::coxph(weights = )
    const FitResult f = newton_fit(m, std::vector<double>(p, 0.0), 50, 1e-10);
    if (!std::isfinite(f.ll) || !f.converged) return out;
    beta = f.beta;
    m.baseline(beta, nullptr, et, H);
  } else {
    FineGrayModel m(n, p, time.data(), cause.data(), X.data(), interest, uw ? uw->data() : nullptr);
    if (m.n_events() == 0) return out;
    const FitResult f = newton_fit(m, std::vector<double>(p, 0.0), 50, 1e-10);
    if (!std::isfinite(f.ll) || !f.converged) return out;
    beta = f.beta;
    m.baseline(beta, nullptr, H);
    et = m.event_times();
  }
  const double H0 = step0(et, H, t);
  std::vector<double> d(n);
  double s = 0.0, sw = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double o = -std::expm1(-H0 * std::exp(X[i * p] * beta[0] + X[i * p + 1] * beta[1]));
    if (observed) (*observed)[i] = o;
    d[i] = std::fabs(o - pred[i]);
    s += uv(i) * d[i]; sw += uv(i);
  }
  if (grid && grid_obs) {
    for (std::size_t g = 0; g < grid->size(); ++g) {
      const double r = std::fmin(std::fmax((*grid)[g], 1e-10), 1.0 - 1e-10);
      const std::vector<double> b = ns_row(ns, std::log(-std::log1p(-r)));
      (*grid_obs)[g] = -std::expm1(-H0 * std::exp(b[0] * beta[0] + b[1] * beta[1]));
    }
  }
  if (!uw) {
    std::sort(d.begin(), d.end());
    out.ici = s / static_cast<double>(n);
    out.e50 = quantile7_sorted(d, 0.5);
    out.e90 = quantile7_sorted(d, 0.9);
  } else {
    out.ici = s / sw;
    out.e50 = wquantile7(d, *uw, 0.5);
    out.e90 = wquantile7(d, *uw, 0.9);
  }
  out.ok = true;
  return out;
}

// ------------------------------------------------------------------------------------------------
// smooth calibration at t by pseudo-values and a nearest-neighbourhood smoother (Gerds, Andersen & Kattan 2014, Stat Med
// 33:3191-3203)
// ------------------------------------------------------------------------------------------------
// Jackknife pseudo-value of every subject, n F(t) - (n - 1) F^(-i)(t), F the Aalen-Johansen estimate of the cause of interest
// (their sec. 2; Andersen, Klein & Rosthoj 2003). The leave-one-out estimates are exact and take O(n log n): removing subject i
// lowers the number at risk by one at the event times before X_i, changes the counts at X_i and leaves the later times as they
// are, so each estimate is a forward recursion with Y - 1, one step at X_i and a backward recursion of the full data (algebraic
// rearrangement of the product-limit estimator; equal to pseudo_obs() of pseudo.hpp).
inline std::vector<double> pseudo_cuminc_at(const std::vector<double>& time, const std::vector<int>& cause, int interest, double t) {
  const std::size_t n = time.size();
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  stable_order(ord, time);
  std::vector<double> u, Y, d, d1;                                   // distinct times <= t with an event
  for (std::size_t i = 0; i < n;) {
    const double g = time[ord[i]];
    if (g > t) break;
    double a = 0.0, a1 = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == g; ++j) if (cause[ord[j]] != 0) { a += 1.0; if (cause[ord[j]] == interest) a1 += 1.0; }
    if (a > 0.0) { u.push_back(g); Y.push_back(static_cast<double>(n - i)); d.push_back(a); d1.push_back(a1); }
    i = j;
  }
  const std::size_t m = u.size();
  std::vector<double> F1(m + 1, 0.0), S1(m + 1, 1.0), C(m + 1, 0.0);
  for (std::size_t k = 0; k < m; ++k) {                              // forward, one subject fewer at risk
    F1[k + 1] = F1[k]; S1[k + 1] = S1[k];
    if (Y[k] > 1.0) { F1[k + 1] += S1[k] * d1[k] / (Y[k] - 1.0); S1[k + 1] *= 1.0 - d[k] / (Y[k] - 1.0); }
  }
  for (std::size_t k = m; k-- > 0;) C[k] = d1[k] / Y[k] + (1.0 - d[k] / Y[k]) * C[k + 1];      // backward, full data, from S = 1
  double F = C[0];
  std::vector<double> out(n);
  const double N = static_cast<double>(n);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t k = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), time[i]) - u.begin());     // event times < X_i
    double loo;
    if (k < m && u[k] == time[i]) {
      const double Yr = Y[k] - 1.0;
      loo = F1[k];
      if (Yr > 0.0) {
        const double a = d[k] - (cause[i] != 0 ? 1.0 : 0.0), a1 = d1[k] - (cause[i] == interest ? 1.0 : 0.0);
        loo += S1[k] * a1 / Yr + S1[k] * (1.0 - a / Yr) * C[k + 1];
      }
    } else {
      loo = F1[k] + S1[k] * C[k];
    }
    out[i] = N * F - (N - 1.0) * loo;
  }
  return out;
}

// Direct plug-in bandwidth of a binned kernel density estimate, adapted from KernSmooth::dpik (R/all.R: dpik, bkfe; src/linbin.f;
// KernSmooth 2.23 by Wand, R port by Ripley, licence "Unlimited"; see inst/COPYRIGHTS of the R package), the convolution as a direct
// sum in place of the fast Fourier transform; level 2, box kernel, scale estimate
// min(sd, IQR / 1.349) and a grid of 401 points; the method of Sheather & Jones (1991) named by Gerds et al. (2014, sec. 2.1).
// NaN when the scale is zero or a functional estimate has the wrong sign.
inline double dpik_box(const std::vector<double>& x) {
  const std::size_t n = x.size();
  const int M = 401;
  if (n < 2) return std::nan("");
  long double sum = 0.0L;
  for (double v : x) sum += v;
  long double mean = sum / static_cast<long double>(n), adj = 0.0L;
  for (double v : x) adj += v - mean;
  mean += adj / static_cast<long double>(n);
  long double ss = 0.0L;
  for (double v : x) ss += (v - mean) * (v - mean);
  std::vector<double> xs(x);
  std::sort(xs.begin(), xs.end());
  const double mu = static_cast<double>(mean), sd = std::sqrt(static_cast<double>(ss / static_cast<long double>(n - 1)));
  const double iqr = (quantile7_sorted(xs, 0.75) - quantile7_sorted(xs, 0.25)) / 1.349;
  const double scale = std::fmin(iqr, sd);
  if (!(scale > 0.0)) return std::nan("");
  const double sa = (xs.front() - mu) / scale, sb = (xs.back() - mu) / scale, delta = (sb - sa) / (M - 1);
  // Linear binning. The largest value lies on the last grid point up to rounding; KernSmooth drops it (with all its ties) when the
  // rounding puts it beyond that point. Here it always counts at the last grid point, so that the last bit of the mean has no effect.
  std::vector<double> gc(M, 0.0);
  for (double v : x) {
    const double lx = ((v - mu) / scale - sa) / delta + 1.0;
    const int li = static_cast<int>(lx);
    const double rem = lx - li;
    if (li >= M) gc[M - 1] += 1.0;
    else if (li < 1) gc[0] += 1.0;
    else { gc[li - 1] += 1.0 - rem; gc[li] += rem; }
  }
  double total = 0.0;
  for (double v : gc) total += v;
  const double kRoot2Pi = 2.5066282746310002, kPi = 3.14159265358979323846;
  auto psi = [&](int drv, double h) {                                // binned estimate of a density functional (bkfe)
    if (!(h > 0.0)) return std::nan("");
    const int L = static_cast<int>(std::fmin(std::floor((4 + drv) * h / delta), static_cast<double>(M)));
    std::vector<double> kap(static_cast<std::size_t>(L) + 1);
    for (int l = 0; l <= L; ++l) {
      const double a = l * delta / h;
      double h0 = 1.0, h1 = a, hn = 1.0;
      for (int i = 2; i <= drv; ++i) { hn = a * h1 - (i - 1) * h0; h0 = h1; h1 = hn; }
      kap[l] = hn * (std::exp(-0.5 * a * a) / kRoot2Pi) / std::pow(h, drv + 1);
    }
    double s = 0.0;
    for (int i = 0; i < M; ++i) {
      if (gc[i] == 0.0) continue;
      double c = 0.0;
      for (int j = std::max(0, i - L); j <= std::min(M - 1, i + L); ++j) c += kap[std::abs(i - j)] * gc[j];
      s += gc[i] * c;
    }
    return s / (total * total);
  };
  const double N = static_cast<double>(n);
  double alpha = std::pow(2.0 * std::pow(std::sqrt(2.0), 9) / (7.0 * N), 1.0 / 9.0);
  const double psi6 = psi(6, alpha);
  alpha = std::pow(-3.0 * std::sqrt(2.0 / kPi) / (psi6 * N), 1.0 / 7.0);
  const double psi4 = psi(4, alpha);
  if (!(psi4 > 0.0)) return std::nan("");
  return scale * std::pow(4.5, 0.2) * std::pow(1.0 / (psi4 * N), 0.2);
}

// The calibration curve at p is the mean of the pseudo-values of the subjects whose predicted risk has an empirical distribution
// function within the bandwidth a of that of p, |H_n(p) - H_n(r_i)| <= a (their eq. (3), the rectangular kernel divided by its
// sum over the neighbourhood, as prodlim::meanNeighbors). Tied predictions share one value of H_n. bandwidth <= 0 or not
// finite: dpik of the values H_n(r_i) (as prodlim::neighborhood), 1 when all predictions are equal; a >= 1 gives the single
// point of calibration in the large. observed: the curve at every subject; grid_obs: at the values of grid (NaN where the
// neighbourhood is empty); used: the bandwidth. ICI, E50, E90: mean, median and 90th percentile of |curve - predicted|
// (the measures of Austin, Harrell & van Klaveren 2020 applied to this curve).
inline SmoothCalibration pseudo_calibration(const std::vector<double>& time, const std::vector<int>& cause, int interest,
                                            const std::vector<double>& pred, double t, double bandwidth, std::vector<double>& observed,
                                            std::vector<double>& pseudo, double& used, const std::vector<double>* grid = nullptr,
                                            std::vector<double>* grid_obs = nullptr) {
  using namespace assess_detail;
  SmoothCalibration out;
  const std::size_t n = time.size();
  observed.assign(n, std::nan("")); pseudo.assign(n, std::nan(""));
  used = std::nan("");
  if (grid && grid_obs) grid_obs->assign(grid->size(), std::nan(""));
  if (n < 5) return out;
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return pred[a] < pred[b]; });
  std::vector<double> sorted(n), H(n);                               // sorted predictions and n H_n of each
  for (std::size_t i = 0; i < n; ++i) sorted[i] = pred[ord[i]];
  for (std::size_t i = n; i-- > 0;) H[i] = (i + 1 < n && sorted[i + 1] == sorted[i]) ? H[i + 1] : static_cast<double>(i + 1);
  double bw = bandwidth;
  if (!(bw > 0.0) || !std::isfinite(bw)) {
    if (sorted.front() == sorted.back()) bw = 1.0;
    else {
      std::vector<double> ecdf(n);
      for (std::size_t i = 0; i < n; ++i) ecdf[ord[i]] = H[i] / static_cast<double>(n);
      bw = dpik_box(ecdf);
    }
  }
  if (!(bw > 0.0)) return out;
  used = bw;
  pseudo = pseudo_cuminc_at(time, cause, interest, t);
  std::vector<double> P(n + 1, 0.0);
  for (std::size_t i = 0; i < n; ++i) P[i + 1] = P[i] + pseudo[ord[i]];
  const double radius = floor_near(bw * static_cast<double>(n));
  auto at = [&](double rank) {                                       // mean over the subjects with n H_n in [rank - radius, rank + radius]
    const std::size_t lo = static_cast<std::size_t>(std::lower_bound(H.begin(), H.end(), rank - radius) - H.begin());
    const std::size_t hi = static_cast<std::size_t>(std::upper_bound(H.begin(), H.end(), rank + radius) - H.begin());
    return hi > lo ? (P[hi] - P[lo]) / static_cast<double>(hi - lo) : std::nan("");
  };
  std::vector<double> diff(n);
  double s = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double o = (i > 0 && H[i] == H[i - 1]) ? observed[ord[i - 1]] : at(H[i]);
    observed[ord[i]] = o;
    diff[i] = std::fabs(o - sorted[i]);
    s += diff[i];
  }
  if (grid && grid_obs)
    for (std::size_t g = 0; g < grid->size(); ++g)
      (*grid_obs)[g] = at(static_cast<double>(std::upper_bound(sorted.begin(), sorted.end(), (*grid)[g]) - sorted.begin()));
  std::sort(diff.begin(), diff.end());
  out.ici = s / static_cast<double>(n);
  out.e50 = quantile7_sorted(diff, 0.5);
  out.e90 = quantile7_sorted(diff, 0.9);
  out.ok = true;
  return out;
}

// Aalen-Johansen estimate F(t) of `interest` (all other causes pooled) with case weights uw (null: 1) and the influence function of
// every subject: psi_i = uw_i sum_j sum_l [dF(t) / d(dLambda_l(t_j))] dM_il(t_j) / Y(t_j), dM_il = dN_il - Y_i dLambda_l, with Y and the
// increments formed from sums of weights; for uw = null this is the infinitesimal-jackknife form of survival::survfit (Andersen et al.
// 1993, sec. IV.4.2; the same terms as aalen_johansen() with variance_type 2), computed with prefix sums over the event times in O(n log n).
// With case weights the form is an extension (project rule 10(c)). Without entry, tied times: subjects at a time are at risk at it.
inline double aj_influence(const std::vector<double>& time, const std::vector<int>& cause, int interest, double t,
                           const std::vector<double>* uw, std::vector<double>& psi) {
  const std::size_t n = time.size();
  auto uv = [&](std::size_t i) { return uw ? (*uw)[i] : 1.0; };
  std::vector<std::size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  stable_order(ord, time);
  const std::vector<double> after = weight_after(ord, time, uv);
  std::vector<double> et, PA(1, 0.0), PB(1, 0.0), PC(1, 0.0), eA, eB, eC;
  double F = 0.0, S = 1.0;
  for (std::size_t i = 0; i < n;) {
    const double u = time[ord[i]];
    if (u > t) break;
    double d1 = 0.0, dall = 0.0, leave = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == u; ++j) {
      const double c = uv(ord[j]);
      leave += c;
      if (cause[ord[j]] != 0) { dall += c; if (cause[ord[j]] == interest) d1 += c; }
    }
    const double Y = after[i] + leave;
    if (dall > 0.0 && Y > 0.0) {
      F += S * d1 / Y;
      const bool full = !(Y > dall);
      const double Gj = full ? 0.0 : Y / (Y - dall), hall = dall / Y;
      const double b0 = -Gj * hall / Y;
      et.push_back(u);
      PA.push_back(PA.back() - S * d1 / (Y * Y)); PB.push_back(PB.back() + b0); PC.push_back(PC.back() + F * b0);
      eA.push_back(S / Y); eB.push_back(Gj / Y); eC.push_back(F * Gj / Y);
      S *= 1.0 - dall / Y;
    }
    i = j;
  }
  psi.assign(n, 0.0);
  for (std::size_t q = 0; q < n; ++q) {
    if (!(uv(q) > 0.0)) continue;
    const double tq = std::fmin(time[q], t);
    const std::size_t m = static_cast<std::size_t>(std::upper_bound(et.begin(), et.end(), tq) - et.begin());
    double a = PA[m], b = PB[m], c = PC[m];
    if (cause[q] != 0 && time[q] <= t && m > 0 && et[m - 1] == time[q]) {
      if (cause[q] == interest) a += eA[m - 1];
      b += eB[m - 1]; c += eC[m - 1];
    }
    psi[q] = uv(q) * (a - F * b + c);
  }
  return F;
}

// observed (Kaplan-Meier or Aalen-Johansen) over expected (mean predicted) risk at t, with the
// interval exp(log(O/E) -/+ z se(O)/O) from the standard error of the non-parametric estimate.
// uw (null: 1): case weights, E is the weighted mean; cluster (null: none): the standard error of O is the cluster-summed
// jackknife (se_if); with neither, the Greenwood-type standard error of aalen_johansen() is used (the same number).
inline void observed_expected(const std::vector<double>& time, const std::vector<int>& cause, int interest,
                              const std::vector<double>& pred, double t, double z, double& oe, double& lower, double& upper,
                              const std::vector<double>* uw = nullptr, const int* cluster = nullptr) {
  const std::size_t n = time.size();
  double O = 0.0, se = std::nan("");
  if (!uw && !cluster) {
    // what happens after t does not enter the estimate at t: the later subjects are censored at the next number after t
    const double later = std::nextafter(t, std::numeric_limits<double>::infinity());
    std::vector<int> c(n);
    std::vector<double> u(n);
    for (std::size_t i = 0; i < n; ++i) {
      const bool in = time[i] <= t;
      u[i] = in ? time[i] : later;
      c[i] = !in || cause[i] == 0 ? 0 : (cause[i] == interest ? 1 : 2);
    }
    const AJResult aj = aalen_johansen(u, c, 2);
    for (std::size_t j = 0; j < aj.time.size() && aj.time[j] <= t; ++j) { O = aj.cif[j * 2]; se = aj.std_err[j * 2]; }
  } else {
    std::vector<double> psi;
    O = aj_influence(time, cause, interest, t, uw, psi);
    se = assess_detail::se_if(psi, cluster, false);
  }
  double E = 0.0, V = 0.0;
  for (std::size_t i = 0; i < n; ++i) { const double u = uw ? (*uw)[i] : 1.0; E += u * pred[i]; V += u; }
  E /= V;
  oe = E > 0.0 ? O / E : std::nan("");
  lower = upper = std::nan("");
  if (std::isfinite(oe) && O > 0.0 && std::isfinite(se)) {
    lower = oe * std::exp(-z * se / O);
    upper = oe * std::exp(z * se / O);
  }
}

// ------------------------------------------------------------------------------------------------
// decision curve: net benefit of treating the subjects whose risk is at least the threshold p,
// TP/n - FP/n x p/(1-p), with TP/n = pi F_+(t) and FP/n = pi (1 - F_+(t)), pi the share above the
// threshold and F_+ the Kaplan-Meier (Aalen-Johansen) risk among them; "treat all": F(t) - (1 -
// F(t)) p/(1-p)
// ------------------------------------------------------------------------------------------------
inline void net_benefit(const std::vector<double>& time, const std::vector<int>& cause, int interest,
                        const std::vector<double>& pred, double t, const std::vector<double>& thr,
                        std::vector<double>& nb, std::vector<double>& nb_all, const std::vector<double>* uw = nullptr) {
  // uw (null: 1): case weights; pi is the share of the total weight above the threshold, F_+ the weighted Aalen-Johansen estimate
  // The subjects are ordered by time once and only those above the threshold are kept, so that a threshold costs one pass over them.
  struct Row { double time, pred, u; int kind; };              // kind: 0 censored, 1 the cause of interest, 2 another cause
  const std::size_t n = time.size(), m = thr.size();
  nb.assign(m, std::nan("")); nb_all.assign(m, std::nan(""));
  std::vector<std::size_t> o(n);
  std::iota(o.begin(), o.end(), 0);
  stable_order(o, time);
  std::vector<Row> all(n), kept;
  std::vector<double> at_risk(n);
  double Vt = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t k = o[i];
    all[i] = {time[k], pred[k], uw ? (*uw)[k] : 1.0, cause[k] == 0 ? 0 : cause[k] == interest ? 1 : 2};
    Vt += all[i].u;
  }
  // Aalen-Johansen incidence of the cause by t among the rows, F(t) = sum S(u-) d1(u) / Y(u) (Aalen & Johansen 1978); V: their total weight
  auto incidence = [&](const std::vector<Row>& r, double& V) {
    V = 0.0;
    for (std::size_t i = r.size(); i-- > 0;) { V += r[i].u; at_risk[i] = V; }
    double S = 1.0, F = 0.0;
    for (std::size_t i = 0; i < r.size() && r[i].time <= t;) {
      const std::size_t first = i;
      double d1 = 0.0, d = 0.0;
      for (; i < r.size() && r[i].time == r[first].time; ++i) { if (r[i].kind) d += r[i].u; if (r[i].kind == 1) d1 += r[i].u; }
      if (d > 0.0) { F += S * (d1 / at_risk[first]); S *= 1.0 - d / at_risk[first]; }
    }
    return F;
  };
  double V = 0.0;
  const double F = incidence(all, V);
  double last = std::nan("");
  for (std::size_t k = 0; k < m; ++k) {
    const double p = thr[k];
    if (!(p >= 0.0 && p < 1.0)) continue;
    const double odds = p / (1.0 - p);
    nb_all[k] = F - (1.0 - F) * odds;
    if (!(p >= last)) kept = all;                              // the first threshold, or one below the previous
    const double from = lowest_reaching(p);
    kept.erase(std::remove_if(kept.begin(), kept.end(), [from](const Row& r) { return !(r.pred >= from); }), kept.end());
    last = p;
    const double Fp = incidence(kept, V);
    if (!(V > 0.0)) { nb[k] = 0.0; continue; }
    const double pi = V / Vt;
    nb[k] = pi * Fp - pi * (1.0 - Fp) * odds;
  }
}

// ------------------------------------------------------------------------------------------------
// all measures of M models at nt times, and the paired comparison of every model with the one of
// lowest Brier score at that time. risk[(m * nt + j) * n + i] (one n x nt column-major
// matrix per model). out[((m * nt + j) * kAssessCols) + c]:
//   0 brier, 1 brier_null, 2 ipa, 3 auc, 4 calibration error (risk groups), 5 se(brier),
//   6 se(auc), 7 O/E, 8 lower, 9 upper, 10 ICI, 11 E50, 12 E90,
//   13 brier - brier of the reference, 14 its se, 15 its p-value,
//   16 auc - auc of the reference, 17 its se, 18 its p-value,
//   19-20 interval of the Brier score (brier -/+ z se, lower end at least 0),
//   21-22 interval of the AUC (auc -/+ z se, within [0, 1]).
// ref[j]: the reference model (0-based) at time j, -1 if none.
// ------------------------------------------------------------------------------------------------
constexpr int kAssessCols = 23;

// Two models that give the same predictions (for example a Cox and a Fine-Gray model with one type of event) differ only by rounding. Such a
// difference, with its standard error, is set to zero and has no p-value: the ratio of two rounding errors is not a test. The scores lie in [0, 1].
constexpr double kSameScore = 1e-10;
inline double paired_p(double& diff, double& se) {        // two-sided normal test of a paired difference
  if (std::fabs(diff) <= kSameScore && se <= kSameScore) { diff = se = 0.0; return std::nan(""); }
  return se > 0.0 ? 2.0 * pnorm_std(-std::fabs(diff) / se) : std::nan("");
}

// The data of the scores in order of time. Every weight, estimate and influence function is a pass over the subjects in this order; with the
// data themselves so arranged a pass reads the memory in sequence. The scores do not depend on the order of the subjects (up to rounding); the risk
// groups of tied predictions do, so that the calibration measures are taken from the data as given.
struct TimeOrdered {
  std::vector<std::size_t> ord, id;                    // the subjects in order of time; 0, 1, ...
  std::vector<double> time, cw, X;
  std::vector<int> cause, cluster, strata;
  const std::vector<double>* cwp = nullptr;
  const int* clp = nullptr;
  TimeOrdered(std::size_t n, const double* t, const int* c, const double* w, const int* cl, std::size_t p, const double* Z, const int* s, bool needed = true)
      : ord(needed ? n : 0), id(ord.size()), time(ord.size()), cause(ord.size()) {
    if (!needed) return;
    std::iota(ord.begin(), ord.end(), 0);
    id = ord;
    stable_order(ord, t);
    for (std::size_t i = 0; i < n; ++i) { time[i] = t[ord[i]]; cause[i] = c[ord[i]]; }
    if (w) { cw.resize(n); for (std::size_t i = 0; i < n; ++i) cw[i] = w[ord[i]]; cwp = &cw; }
    if (cl) { cluster.resize(n); for (std::size_t i = 0; i < n; ++i) cluster[i] = cl[ord[i]]; clp = cluster.data(); }
    if (s) { strata.resize(n); for (std::size_t i = 0; i < n; ++i) strata[i] = s[ord[i]]; }
    if (Z && p > 0) { X.resize(n * p); for (std::size_t i = 0; i < n; ++i) std::copy(Z + ord[i] * p, Z + (ord[i] + 1) * p, X.begin() + static_cast<std::ptrdiff_t>(i * p)); }
  }
  TimeOrdered(const TimeOrdered&) = delete;
  TimeOrdered& operator=(const TimeOrdered&) = delete;
  std::vector<double> take(const double* v) const { std::vector<double> r(ord.size()); for (std::size_t i = 0; i < r.size(); ++i) r[i] = v[ord[i]]; return r; }
};

inline void assess_models(std::size_t n, const double* time, const int* cause, int interest, std::size_t nt, const double* times,
                          std::size_t M, const double* risk, int groups, double z, double* out, int* ref,
                          const double* W = nullptr, int mask = 7, const double* cwt = nullptr, const int* cluster = nullptr, int cens_type = 0, std::size_t cens_p = 0,
                          const double* cens_X = nullptr, const int* cens_strata = nullptr) {
  using namespace assess_detail;
  // mask: 1 = the Brier block (columns 0-2, 5, 19-20 and the differences 13-15), 2 = the AUC block (3, 6, 21-22, 16-18),
  // 4 = the calibration block (4, 7-12), + 8 = without the smooth curve (10-12), + 16 = without the groups (4), for callers that compute them themselves; the other columns stay NaN
  const bool do_brier = (mask & 1) != 0, do_auc = (mask & 2) != 0, do_cal = (mask & 4) != 0, do_smooth = do_cal && (mask & 8) == 0, do_groups = do_cal && (mask & 16) == 0;
  if (!do_brier && !do_auc) cens_type = 0;               // the calibration block has no censoring weights
  const TimeOrdered data(n, time, cause, cwt, cluster, cens_p, cens_X, cens_strata, do_brier || do_auc);
  const std::vector<double>& tv = data.time;
  const std::vector<int>& cv = data.cause;
  const std::vector<double>* cwp = data.cwp;
  const std::vector<double> t0 = do_cal ? std::vector<double>(time, time + n) : std::vector<double>(), w0 = do_cal && cwt ? std::vector<double>(cwt, cwt + n) : std::vector<double>();
  const std::vector<int> c0 = do_cal ? std::vector<int>(cause, cause + n) : std::vector<int>();             // as given, for the calibration measures
  const CensIF ci_obj(cens_type, tv, cv, cwp, cens_p, data.X.data(), cens_strata ? data.strata.data() : nullptr);
  const CensIF* ci = cens_type > 0 ? &ci_obj : nullptr;
  const double nan = std::nan("");
  for (std::size_t k = 0; k < M * nt * kAssessCols; ++k) out[k] = nan;
  const std::vector<double> null_risk = do_brier ? aj_at_times(tv, cv, interest, times, nt, cwp, data.id) : std::vector<double>(nt, 0.0);
  std::vector<std::vector<double>> ifa(M), ifb(M);
  std::vector<std::size_t> by_pred;
  for (std::size_t j = 0; j < nt; ++j) {
    const double t = times[j];
    std::vector<double> wj;                            // weights of this horizon, one set for every model and measure: from a censoring model, W[j * n + i], or Kaplan-Meier
    if (W) wj = data.take(W + j * n);
    else if (do_brier || do_auc) wj = ipcw_weights(tv, cv, t, cwp, &data.id);
    const std::vector<double>* wp = &wj;
    const double f0 = null_risk[j];
    std::vector<char> okm(M, 0);
    for (std::size_t m = 0; m < M; ++m) {
      const double* given = risk + (m * nt + j) * n;
      bool ok = true;
      for (std::size_t i = 0; i < n; ++i) ok = ok && std::isfinite(given[i]);
      if (!ok) { ifa[m].clear(); ifb[m].clear(); continue; }
      okm[m] = 1;
      const std::vector<double> pr = do_brier || do_auc ? data.take(given) : std::vector<double>();
      double* o = out + (m * nt + j) * kAssessCols;
      if (do_brier) { const BrierResult b = brier_score(tv, cv, interest, pr, t, wp, cwp, &f0); o[0] = b.brier; o[1] = b.brier_null; o[2] = b.ipa; }
      if (do_auc) {
        by_pred.resize(n);
        std::iota(by_pred.begin(), by_pred.end(), 0);
        stable_order(by_pred, pr);
      }
      if (do_brier || do_auc) {
        double a_if = 0.0, b_if = 0.0;
        score_influence(tv, cv, interest, pr, t, ifa[m], ifb[m], a_if, b_if, wp, cwp, ci, false, mask & 3, do_auc ? &by_pred : nullptr);
        if (do_auc) o[3] = a_if;                          // the value of auc_t()
        if (do_brier) o[5] = se_if(ifb[m], data.clp, true);
        if (do_auc) o[6] = std::isfinite(o[3]) ? se_if(ifa[m], data.clp, true) : nan;
      }
      if (do_brier && std::isfinite(o[0]) && std::isfinite(o[5])) { o[19] = std::fmax(0.0, o[0] - z * o[5]); o[20] = o[0] + z * o[5]; }
      if (do_auc && std::isfinite(o[3]) && std::isfinite(o[6])) { o[21] = std::fmax(0.0, o[3] - z * o[6]); o[22] = std::fmin(1.0, o[3] + z * o[6]); }
      if (do_cal) {
        const std::vector<double> pg(given, given + n);
        const std::vector<double>* wg = cwt ? &w0 : nullptr;
        if (do_groups) o[4] = calibration(t0, c0, interest, pg, t, groups, wg).error;
        observed_expected(t0, c0, interest, pg, t, z, o[7], o[8], o[9], wg, cluster);
        if (do_smooth) {
          const SmoothCalibration sc = smooth_calibration(t0, c0, interest, pg, t, nullptr, wg);
          o[10] = sc.ici; o[11] = sc.e50; o[12] = sc.e90;
        }
      }
    }
    int best = -1;
    if (do_brier) {
      for (std::size_t m = 0; m < M; ++m)
        if (okm[m] && std::isfinite(out[(m * nt + j) * kAssessCols]) &&
            (best < 0 || out[(m * nt + j) * kAssessCols] < out[(static_cast<std::size_t>(best) * nt + j) * kAssessCols] - kSameScore))
          best = static_cast<int>(m);
    } else if (do_auc) {                                  // without the Brier score the reference is the model with the highest AUC
      for (std::size_t m = 0; m < M; ++m)
        if (okm[m] && std::isfinite(out[(m * nt + j) * kAssessCols + 3]) &&
            (best < 0 || out[(m * nt + j) * kAssessCols + 3] > out[(static_cast<std::size_t>(best) * nt + j) * kAssessCols + 3] + kSameScore))
          best = static_cast<int>(m);
    }
    ref[j] = best;
    if (best < 0) continue;
    const std::size_t r = static_cast<std::size_t>(best);
    for (std::size_t m = 0; m < M; ++m) {
      if (!okm[m]) continue;
      double* o = out + (m * nt + j) * kAssessCols;
      const double* orf = out + (r * nt + j) * kAssessCols;
      if (do_brier) o[13] = o[0] - orf[0];
      if (do_auc) o[16] = o[3] - orf[3];
      if (m == r) continue;
      std::vector<double> d(n);
      if (do_brier) {
        for (std::size_t i = 0; i < n; ++i) d[i] = ifb[m][i] - ifb[r][i];
        o[14] = se_if(d, data.clp, true);
        o[15] = paired_p(o[13], o[14]);
      }
      if (do_auc && std::isfinite(o[3]) && std::isfinite(orf[3])) {
        for (std::size_t i = 0; i < n; ++i) d[i] = ifa[m][i] - ifa[r][i];
        o[17] = se_if(d, data.clp, true);
        o[18] = paired_p(o[16], o[17]);
      }
    }
  }
}

// time average of a curve y on increasing grid points: trapezoidal integral over the points where y
// is finite, divided by their range (NaN with fewer than two such points)
inline double mean_curve(std::size_t m, const double* grid, const double* y) {
  double s = 0.0, x0 = 0.0, y0 = 0.0, first = 0.0;
  std::size_t k = 0;
  for (std::size_t j = 0; j < m; ++j) {
    if (!std::isfinite(y[j]) || !std::isfinite(grid[j])) continue;
    if (k == 0) first = grid[j]; else s += (grid[j] - x0) * (y[j] + y0) / 2.0;
    x0 = grid[j]; y0 = y[j]; ++k;
  }
  return (k >= 2 && x0 > first) ? s / (x0 - first) : std::nan("");
}

// ------------------------------------------------------------------------------------------------
// integrated Brier score over the horizons times[0 .. nt-1] (increasing, nt >= 2)
// IBS = (1 / (t_nt - t_1)) * integral of BS(t) dt, trapezoids on the given horizons.
// Source: Graf et al. (1999), sec. 5 (integrated Brier score: the Brier score integrated with respect to a weight function W(t); here
//   W uniform on [t_1, t_nt], which is their W(t) = t / t* when t_1 = 0) and sec. 6 (the same with censoring); Gerds & Schumacher 2006, sec. 5, eq. (4) for
//   the censoring weights of each BS(t)); competing risks: Schoop et al. (2011), Biom J 53:88-112, sec. 3 (integrated PE).
// Standard error: EXTENSION (project rule 10(c)). The trapezoid average is a fixed linear functional of
//   the Brier scores at the horizons, so the influence function of the IBS is the same average of the
//   influence functions of BS(t_j) (censoring weights treated as known, as for the Brier score at one time);
//   se = sd(IF) / sqrt(n). To be validated by a bootstrap.
// Columns per model (9): 0 IBS, 1 se, 2-3 interval (z; lower end at least 0), 4 IBS of the model without
//   covariates, 5 integrated IPA = 1 - IBS / IBS_null, 6 IBS minus that of the reference (lowest IBS),
//   7 its se, 8 its p-value. ref = reference model (0-based), -1 if none. A model with a non-finite risk,
//   or a horizon with an undefined Brier score, gives NaN.
// ------------------------------------------------------------------------------------------------
constexpr int kIntegratedCols = 9;

inline void assess_integrated(std::size_t n, const double* time, const int* cause, int interest, std::size_t nt, const double* times,
                              std::size_t M, const double* risk, double z, double* out, int* ref, const double* W = nullptr,
                              const double* cwt = nullptr, const int* cluster = nullptr, int cens_type = 0, std::size_t cens_p = 0, const double* cens_X = nullptr, const int* cens_strata = nullptr) {
  using namespace assess_detail;
  const TimeOrdered data(n, time, cause, cwt, cluster, cens_p, cens_X, cens_strata);
  const std::vector<double>& tv = data.time;
  const std::vector<int>& cv = data.cause;
  const std::vector<double>* cwp = data.cwp;
  const CensIF ci_obj(cens_type, tv, cv, cwp, cens_p, data.X.data(), cens_strata ? data.strata.data() : nullptr);
  const CensIF* ci = cens_type > 0 ? &ci_obj : nullptr;
  const double nan = std::nan("");
  for (std::size_t k = 0; k < M * kIntegratedCols; ++k) out[k] = nan;
  *ref = -1;
  const double span = times[nt - 1] - times[0];
  std::vector<double> coef(nt);
  for (std::size_t j = 0; j < nt; ++j) {
    const double left = j > 0 ? times[j] - times[j - 1] : 0.0, right = j + 1 < nt ? times[j + 1] - times[j] : 0.0;
    coef[j] = (left + right) / 2.0 / span;
  }
  std::vector<std::vector<double>> ifi(M);
  std::vector<char> okm(M, 1);
  std::vector<std::vector<double>> wt(nt);              // the weights and the risk of the null model at every horizon, one set for every model
  const std::vector<double> f0 = aj_at_times(tv, cv, interest, times, nt, cwp, data.id);
  for (std::size_t j = 0; j < nt; ++j) wt[j] = W ? data.take(W + j * n) : ipcw_weights(tv, cv, times[j], cwp, &data.id);
  for (std::size_t m = 0; m < M; ++m) {
    ifi[m].assign(n, 0.0);
    double ibs = 0.0, nul = 0.0;
    for (std::size_t j = 0; j < nt && okm[m]; ++j) {
      const std::vector<double> pr = data.take(risk + (m * nt + j) * n);
      for (std::size_t i = 0; i < n; ++i) if (!std::isfinite(pr[i])) okm[m] = 0;
      if (!okm[m]) break;
      const std::vector<double>* wp = &wt[j];
      const BrierResult b = brier_score(tv, cv, interest, pr, times[j], wp, cwp, &f0[j]);
      std::vector<double> ia, ib;
      double a_if = 0.0, b_if = 0.0;
      score_influence(tv, cv, interest, pr, times[j], ia, ib, a_if, b_if, wp, cwp, ci, false, 1);
      if (!std::isfinite(b.brier) || !std::isfinite(b.brier_null)) { okm[m] = 0; break; }
      ibs += coef[j] * b.brier; nul += coef[j] * b.brier_null;
      for (std::size_t i = 0; i < n; ++i) ifi[m][i] += coef[j] * ib[i];
    }
    if (!okm[m]) continue;
    double* o = out + m * kIntegratedCols;
    o[0] = ibs; o[4] = nul;
    o[1] = se_if(ifi[m], data.clp, true);
    if (std::isfinite(o[1])) { o[2] = std::fmax(0.0, o[0] - z * o[1]); o[3] = o[0] + z * o[1]; }
    o[5] = nul > 0.0 ? 1.0 - ibs / nul : nan;
  }
  int best = -1;
  for (std::size_t m = 0; m < M; ++m)
    if (okm[m] && (best < 0 || out[m * kIntegratedCols] < out[static_cast<std::size_t>(best) * kIntegratedCols] - kSameScore)) best = static_cast<int>(m);
  *ref = best;
  if (best < 0) return;
  const std::size_t r = static_cast<std::size_t>(best);
  for (std::size_t m = 0; m < M; ++m) {
    if (!okm[m]) continue;
    double* o = out + m * kIntegratedCols;
    o[6] = o[0] - out[r * kIntegratedCols];
    if (m == r) continue;
    std::vector<double> d(n);
    for (std::size_t i = 0; i < n; ++i) d[i] = ifi[m][i] - ifi[r][i];
    o[7] = se_if(d, data.clp, true);
    o[8] = paired_p(o[6], o[7]);
  }
}

}  // namespace survcore
