// survcore: score test of proportional hazards of a Cox model (Grambsch & Therneau 1994), per
// covariate column, per term (groups of columns) and globally, with the scaled Schoenfeld residuals
// for the plot (ph_test() and time_effects() in R; computed as survival::cox.zph does).
//
// For every event (status 1), ordered by stratum and time: the risk-set weighted mean xbar(t) and
// covariance V(t) of the covariates with weights w_j exp(x_j' beta) over {same stratum, entry < t
// <= time}; Schoenfeld residuals s = x - xbar(t); a transform g of the event times centred over the
// events; U = sum s g, A = sum V g^2 - (sum V g)' (sum V)^-1 (sum V g); chi-square U_j^2 / A_jj per
// column, U_J' A_JJ^-1 U_J per term J and U' A^-1 U globally. The risk-set sums are running sums over decreasing time inside every
// stratum: rows enter at their time and leave at their entry time; O(n log n + n p^2).
#pragma once
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

#include "linalg.hpp"
#include "scaling.hpp"
#include "summaries.hpp"

namespace survcore {

enum PhTransform : int { PHT_IDENTITY = 0, PHT_LOG = 1, PHT_RANK = 2, PHT_KM = 3, PHT_KM_WEIGHTED = 4 };

struct RiskSets {
  std::vector<std::size_t> rows;          // event rows, by stratum then time
  std::vector<double> time, xbar, V;      // xbar: nd x p, V: nd x p x p
  std::vector<double> S0, rr;             // risk-set sum of w exp(lp) and the weight w exp(lp) of the event row itself (Efron pass)
};

// Schoenfeld residuals and risk-set moments: Schoenfeld (1982), Biometrika 69:239-241;
// Therneau & Grambsch (2000), sec. 4.6.
inline RiskSets cox_risksets(std::size_t n, std::size_t p, const double* time, const int* status, const double* X,
                             const double* beta, const double* w, const double* offset, const double* entry, const int* strata) {
  RiskSets rs;
  std::vector<double> lp(n, 0.0);   // x beta + offset (ADR-011); offset may be null
  if (offset) for (std::size_t i = 0; i < n; ++i) lp[i] = offset[i];
  for (std::size_t i = 0; i < n; ++i) for (std::size_t r = 0; r < p; ++r) lp[i] += X[i * p + r] * beta[r];
  auto str = [&](std::size_t i) { return strata ? strata[i] : 0; };
  std::vector<std::size_t> o(n), en;
  std::iota(o.begin(), o.end(), 0);
  if (entry) en = o;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return str(a) < str(b) || (str(a) == str(b) && time[a] < time[b]); });
  if (entry) std::stable_sort(en.begin(), en.end(), [&](std::size_t a, std::size_t b) { return str(a) < str(b) || (str(a) == str(b) && entry[a] < entry[b]); });
  for (std::size_t i : o) if (status[i] == 1) rs.rows.push_back(i);
  const std::size_t nd = rs.rows.size();
  rs.time.resize(nd); rs.S0.resize(nd); rs.rr.resize(nd); rs.xbar.resize(nd * p); rs.V.resize(nd * p * p);
  std::vector<double> rr(n), s1(p), s2(p * p);
  double s0 = 0.0, peak = 0.0;
  std::size_t m = 0;                                                      // rows at risk with a positive weight
  auto add = [&](std::size_t i, double sign) {
    const double r = sign * rr[i];
    const double* x = X + i * p;
    s0 += r;
    if (r > 0.0) ++m; else if (r < 0.0) --m;
    for (std::size_t a = 0; a < p; ++a) {
      const double v = r * x[a];
      s1[a] += v;
      for (std::size_t b = 0; b <= a; ++b) s2[a * p + b] += v * x[b];
    }
  };
  auto clear = [&]() { s0 = peak = 0.0; m = 0; std::fill(s1.begin(), s1.end(), 0.0); std::fill(s2.begin(), s2.end(), 0.0); };
  std::size_t qe = nd;                                                    // events not yet done, from the end
  for (std::size_t hi = n; hi > 0;) {
    const int sk = str(o[hi - 1]);
    std::size_t lo = hi;
    double mx = -INFINITY;
    while (lo > 0 && str(o[lo - 1]) == sk) { --lo; mx = std::fmax(mx, lp[o[lo]]); }
    for (std::size_t q = lo; q < hi; ++q) rr[o[q]] = (w ? w[o[q]] : 1.0) * std::exp(lp[o[q]] - mx);
    clear();
    std::size_t in = hi, out = hi;                                        // o[in..hi) entered, en[out..hi) left
    while (qe > 0 && str(rs.rows[qe - 1]) == sk) {
      const double t = time[rs.rows[qe - 1]];
      while (in > lo && time[o[in - 1]] >= t) add(o[--in], 1.0);
      peak = std::fmax(peak, s0);
      if (entry) while (out > lo && entry[en[out - 1]] >= t) add(en[--out], -1.0);
      if (s0 < 1e-3 * peak) {                                             // much of the sum has left: summed anew, without the rounding of what left
        clear();
        for (std::size_t q = in; q < hi; ++q) if (entry[o[q]] < t) add(o[q], 1.0);
        peak = s0;
      }
      for (; qe > 0 && str(rs.rows[qe - 1]) == sk && time[rs.rows[qe - 1]] == t; --qe) {
        const std::size_t q = qe - 1;
        double* xb = &rs.xbar[q * p];
        double* V = &rs.V[q * p * p];
        rs.time[q] = t; rs.S0[q] = s0; rs.rr[q] = rr[rs.rows[q]];
        if (m == 1) {                                                     // the event row alone: its own values and no variance, without the rounding of the running sums
          for (std::size_t a = 0; a < p; ++a) xb[a] = X[rs.rows[q] * p + a];
          std::fill(V, V + p * p, 0.0);
          continue;
        }
        for (std::size_t a = 0; a < p; ++a) xb[a] = s1[a] / s0;
        for (std::size_t a = 0; a < p; ++a) for (std::size_t b = 0; b <= a; ++b) V[a * p + b] = V[b * p + a] = s2[a * p + b] / s0 - xb[a] * xb[b];
      }
    }
    hi = lo;
  }
  return rs;
}

// Efron's handling of tied events (Efron 1977, J. Amer. Statist. Assoc. 72:557-565, eq. 3.4) in the score test: for d events at one
// time in one stratum the j-th of them (j = 0..d-1) is at risk together with the full risk set minus j/d of the tied events,
// so the risk-set mean and covariance of every tied event are replaced by the averages over j of
// xbar_j = (S1 - (j/d) T1) / (S0 - (j/d) T0) and V_j = (S2 - (j/d) T2) / (S0 - (j/d) T0) - xbar_j xbar_j'
// (S: risk-set sums, T: sums over the tied events). The test statistic is then the score test of the Efron partial
// likelihood extended by the terms g(t) x, as survival >= 3.0 computes it (cox.zph, `efron` argument of its C code).
// Without ties (d = 1) nothing changes.
inline void efron_adjust(RiskSets& rs, std::size_t p, const double* X, const int* strata) {
  const std::size_t nd = rs.rows.size();
  for (std::size_t q0 = 0; q0 < nd;) {
    std::size_t q1 = q0 + 1;
    const int s0k = strata ? strata[rs.rows[q0]] : 0;
    while (q1 < nd && rs.time[q1] == rs.time[q0] && (strata ? strata[rs.rows[q1]] : 0) == s0k) ++q1;
    const std::size_t d = q1 - q0;
    if (d > 1) {
      const double S0 = rs.S0[q0];
      std::vector<double> S1(p), S2(p * p), T1(p, 0.0), T2(p * p, 0.0), xa(p, 0.0), Va(p * p, 0.0);
      double T0 = 0.0;
      for (std::size_t a = 0; a < p; ++a) {
        S1[a] = rs.xbar[q0 * p + a] * S0;
        for (std::size_t b = 0; b < p; ++b) S2[a * p + b] = (rs.V[(q0 * p + a) * p + b] + rs.xbar[q0 * p + a] * rs.xbar[q0 * p + b]) * S0;
      }
      for (std::size_t q = q0; q < q1; ++q) {
        const double r = rs.rr[q];
        const double* x = X + rs.rows[q] * p;
        T0 += r;
        for (std::size_t a = 0; a < p; ++a) { T1[a] += r * x[a]; for (std::size_t b = 0; b < p; ++b) T2[a * p + b] += r * x[a] * x[b]; }
      }
      for (std::size_t j = 0; j < d; ++j) {
        const double f = static_cast<double>(j) / static_cast<double>(d);
        const double s0 = S0 - f * T0;
        std::vector<double> xb(p);
        for (std::size_t a = 0; a < p; ++a) { xb[a] = (S1[a] - f * T1[a]) / s0; xa[a] += xb[a] / static_cast<double>(d); }
        for (std::size_t a = 0; a < p; ++a)
          for (std::size_t b = 0; b < p; ++b) Va[a * p + b] += ((S2[a * p + b] - f * T2[a * p + b]) / s0 - xb[a] * xb[b]) / static_cast<double>(d);
      }
      for (std::size_t q = q0; q < q1; ++q) {
        for (std::size_t a = 0; a < p; ++a) rs.xbar[q * p + a] = xa[a];
        for (std::size_t a = 0; a < p * p; ++a) rs.V[q * p * p + a] = Va[a];
      }
    }
    q0 = q1;
  }
}

// the transform g of the event times (rows: the event rows, tev their times)
// transforms "identity", "log", "rank", "km" as survival::cox.zph (R package survival, R/cox.zph.R).
inline std::vector<double> ph_transform(int transform, std::size_t n, const double* time, const int* status, const double* entry,
                                        const double* w, const std::vector<std::size_t>& rows, const std::vector<double>& tev) {
  std::vector<double> g(tev.size());
  if (transform == PHT_IDENTITY) return tev;
  if (transform == PHT_LOG) { for (std::size_t q = 0; q < tev.size(); ++q) g[q] = std::log(tev[q]); return g; }
  if (transform == PHT_RANK) {                         // average ranks of all observed times
    std::vector<std::size_t> o(n);
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
    std::vector<double> rk(n);
    for (std::size_t a = 0; a < n;) {
      std::size_t b = a;
      while (b < n && time[o[b]] == time[o[a]]) ++b;
      const double avg = (static_cast<double>(a + 1) + static_cast<double>(b)) / 2.0;
      for (std::size_t c = a; c < b; ++c) rk[o[c]] = avg;
      a = b;
    }
    for (std::size_t q = 0; q < rows.size(); ++q) g[q] = rk[rows[q]];
    return g;
  }
  // 1 - Kaplan-Meier (weighted with w for PHT_KM_WEIGHTED) just before each event time
  std::vector<double> et;
  for (std::size_t i = 0; i < n; ++i) if (status[i] == 1) et.push_back(time[i]);
  std::sort(et.begin(), et.end());
  et.erase(std::unique(et.begin(), et.end()), et.end());
  const bool wt = transform == PHT_KM_WEIGHTED && w;
  // numbers (or weights) at risk by counting: rows with time >= t less rows with entry >= t
  auto from = [&](const double* v) {
    std::vector<std::size_t> o(n);
    std::iota(o.begin(), o.end(), 0);
    std::sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return v[a] > v[b]; });
    std::vector<double> Y(et.size());
    double y = 0.0;
    std::size_t k = 0;
    for (std::size_t j = et.size(); j-- > 0;) { while (k < n && v[o[k]] >= et[j]) y += wt ? w[o[k++]] : (++k, 1.0); Y[j] = y; }
    return Y;
  };
  std::vector<double> S(et.size()), D(et.size(), 0.0), Y = from(time), left;
  if (entry) left = from(entry);
  for (std::size_t i = 0; i < n; ++i)
    if (status[i] == 1) D[static_cast<std::size_t>(std::lower_bound(et.begin(), et.end(), time[i]) - et.begin())] += wt ? w[i] : 1.0;
  double s = 1.0;
  for (std::size_t j = 0; j < et.size(); ++j) {
    s *= 1.0 - D[j] / (entry ? Y[j] - left[j] : Y[j]);
    S[j] = s;
  }
  for (std::size_t q = 0; q < tev.size(); ++q) {
    const std::size_t j = static_cast<std::size_t>(std::lower_bound(et.begin(), et.end(), tev[q]) - et.begin());
    g[q] = 1.0 - (j == 0 ? 1.0 : S[j - 1]);
  }
  return g;
}

struct PhTest {
  std::vector<double> chi_col, chi_term, df_term, g0, scaled, time;
  std::vector<std::size_t> rows;
  double chi_glob = kNaN;
  bool ok = true;
  bool one_time = false;                  // all events at one value of g(t): nothing to test
};

// term_of: term index (0..nterm-1) of every column
// score test of Grambsch & Therneau (1994), Biometrika 81:515-526, sec. 3, in the form of survival
// >= 3.0 (R/cox.zph.R, src/zph2.c: U and the information block A); scaled residuals nd V s + beta.
inline PhTest ph_test(std::size_t n, std::size_t p, const double* time, const int* status, const double* X, const double* beta,
                      const double* vcov, const double* w, const double* offset, const double* entry, const int* strata, bool efron, int transform,
                      const int* term_of, std::size_t nterm) {
  PhTest out;
  if (w && std::any_of(w, w + n, [](double v) { return !(v > 0.0); })) {        // a row of weight 0 is a removed row (it would count as a tied event and in the mean of g)
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < n; ++i) if (w[i] > 0.0) keep.push_back(i);
    const std::size_t m = keep.size();
    if (m == 0) { out.ok = false; return out; }
    std::vector<double> t2(m), X2(m * p), w2(m), o2(offset ? m : 0), e2(entry ? m : 0);
    std::vector<int> d2(m), s2(strata ? m : 0);
    for (std::size_t q = 0; q < m; ++q) {
      const std::size_t i = keep[q];
      t2[q] = time[i]; d2[q] = status[i]; w2[q] = w[i];
      std::copy(X + i * p, X + (i + 1) * p, X2.begin() + static_cast<std::ptrdiff_t>(q * p));
      if (offset) o2[q] = offset[i];
      if (entry) e2[q] = entry[i];
      if (strata) s2[q] = strata[i];
    }
    out = ph_test(m, p, t2.data(), d2.data(), X2.data(), beta, vcov, w2.data(), offset ? o2.data() : nullptr, entry ? e2.data() : nullptr,
                  strata ? s2.data() : nullptr, efron, transform, term_of, nterm);
    for (std::size_t& r : out.rows) r = keep[r];
    return out;
  }
  // residuals and covariances do not depend on the origin of the covariates: computed with centred columns
  std::vector<double> Xc(X, X + n * p);
  for (std::size_t a = 0; a < p; ++a) {
    long double m = 0.0L;
    for (std::size_t i = 0; i < n; ++i) m += X[i * p + a];
    const double c = static_cast<double>(m / static_cast<long double>(n));
    for (std::size_t i = 0; i < n; ++i) Xc[i * p + a] -= c;
  }
  X = Xc.data();
  // nearly collinear columns are replaced by orthogonal ones (scaling.hpp): the tests of the columns, terms and of all do not change, their rounding error does
  const ColumnScale cs = orthogonal_columns(n, p, X);
  std::vector<double> bq(beta, beta + p);
  if (cs.any) { X = cs.X.data(); coef_to_scaled(cs, 0, bq.data()); }
  RiskSets rs = cox_risksets(n, p, time, status, X, bq.data(), w, offset, entry, strata);
  if (efron) efron_adjust(rs, p, X, strata);
  const std::size_t nd = rs.rows.size();
  if (nd == 0) { out.ok = false; return out; }
  out.rows = rs.rows; out.time = rs.time;
  out.g0 = ph_transform(transform, n, time, status, entry, w, rs.rows, rs.time);
  if (*std::max_element(out.g0.begin(), out.g0.end()) == *std::min_element(out.g0.begin(), out.g0.end())) { out.one_time = true; return out; }
  double gm = 0.0;
  for (double v : out.g0) gm += v;
  gm /= static_cast<double>(nd);
  std::vector<double> sch(nd * p), U(p, 0.0), Ibb(p * p, 0.0), Ibg(p * p, 0.0), Igg(p * p, 0.0);
  for (std::size_t q = 0; q < nd; ++q) {
    const double g = out.g0[q] - gm;
    const double wq = w ? w[rs.rows[q]] : 1.0;     // case weight of the event: the score and information of an event are w_i times the unweighted ones
    for (std::size_t a = 0; a < p; ++a) {
      sch[q * p + a] = X[rs.rows[q] * p + a] - rs.xbar[q * p + a];
      U[a] += wq * sch[q * p + a] * g;
    }
    for (std::size_t a = 0; a < p * p; ++a) {
      const double v = wq * rs.V[q * p * p + a];
      Ibb[a] += v; Ibg[a] += v * g; Igg[a] += v * g * g;
    }
  }
  // A = Igg - Ibg' Ibb^-1 Ibg
  std::vector<double> Z = Ibg;
  if (!lu_solve(p, Ibb, Z, p)) { out.ok = false; return out; }
  std::vector<double> A(p * p);
  for (std::size_t a = 0; a < p; ++a)
    for (std::size_t b = 0; b < p; ++b) {
      double v = 0.0;
      for (std::size_t c = 0; c < p; ++c) v += Ibg[c * p + a] * Z[c * p + b];
      A[a * p + b] = Igg[a * p + b] - v;
    }
  out.chi_col.resize(p);
  // the test of the columns J in the span of the orthogonal columns
  auto quad_span = [&](const std::vector<std::size_t>& J) {
    const std::size_t m = J.size();
    const std::vector<double> T = span_basis(cs, J), AJ = span_form(p, m, T, A), GJ = span_form(p, m, T, Igg);
    std::vector<double> u(m, 0.0);
    for (std::size_t c = 0; c < m; ++c) { if (!(AJ[c * m + c] > 1e-12 * GJ[c * m + c])) return kNaN; for (std::size_t a = 0; a < p; ++a) u[c] += T[a * m + c] * U[a]; }
    std::vector<double> x = u;
    if (!lu_solve(m, AJ, x, 1)) return kNaN;
    double s = 0.0;
    for (std::size_t c = 0; c < m; ++c) s += u[c] * x[c];
    return s;
  };
  // a variance that is only rounding is none (one event with another covariate value at risk)
  if (cs.any) for (std::size_t a = 0; a < p; ++a) out.chi_col[a] = quad_span({a});
  else for (std::size_t a = 0; a < p; ++a) out.chi_col[a] = A[a * p + a] > 1e-12 * Igg[a * p + a] ? U[a] * U[a] / A[a * p + a] : kNaN;
  auto quad = [&](const std::vector<std::size_t>& J) {
    if (cs.any) return quad_span(J);
    const std::size_t m = J.size();
    std::vector<double> AJ(m * m), u(m);
    for (std::size_t a = 0; a < m; ++a) { u[a] = U[J[a]]; for (std::size_t b = 0; b < m; ++b) AJ[a * m + b] = A[J[a] * p + J[b]]; }
    std::vector<double> x = u;
    for (std::size_t a : J) if (std::isnan(out.chi_col[a])) return kNaN;
    if (!lu_solve(m, AJ, x, 1)) return kNaN;
    double s = 0.0;
    for (std::size_t a = 0; a < m; ++a) s += u[a] * x[a];
    return s;
  };
  out.chi_term.assign(nterm, kNaN); out.df_term.assign(nterm, 0.0);
  for (std::size_t t = 0; t < nterm; ++t) {
    std::vector<std::size_t> J;
    for (std::size_t a = 0; a < p; ++a) if (term_of[a] == static_cast<int>(t)) J.push_back(a);
    out.df_term[t] = static_cast<double>(J.size());
    if (!J.empty()) out.chi_term[t] = quad(J);
  }
  std::vector<std::size_t> all(p);
  std::iota(all.begin(), all.end(), 0);
  out.chi_glob = quad(all);
  out.scaled.assign(nd * p, 0.0);
  for (std::size_t q = 0; q < nd; ++q) residuals_from_scaled(cs, &sch[q * p]);
  for (std::size_t q = 0; q < nd; ++q)
    for (std::size_t a = 0; a < p; ++a) {
      double v = 0.0;
      for (std::size_t c = 0; c < p; ++c) v += sch[q * p + c] * vcov[c * p + a];
      out.scaled[q * p + a] = v * static_cast<double>(nd) + beta[a];
    }
  return out;
}

}  // namespace survcore
