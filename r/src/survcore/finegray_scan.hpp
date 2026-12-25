// survcore: Fine-Gray model without delayed entry, forward-backward scan with case weights, model strata, offset and
// censoring groups (ADR-012, plan R5). The scan is the fast path of sc_fg_fit when there is no delayed entry: no expanded
// data, O(n p^2) per evaluation per stratum after one sort.
//
// Sources:
//   * Fine & Gray (1999), JASA 94:496-509, Section 4: the weighted score
//         U(beta) = sum_i int (x_i - S1(t)/S0(t)) w_i(t) dN_i(t),   w_i(t) = r_i(t) G(t-) / G(X_i- ^ t-),
//     G the Kaplan-Meier estimate of the censoring distribution; their robust variance (Section 4, Sigma-hat) from
//     eta_i + psi_i, psi_i the correction for the estimation of G.
//   * Forward-backward scan: Kawaguchi, Shen, Suchard & Li (2021), J Comput Graph Stat 30:685-693 (see finegray.hpp, of
//     which this is the generalisation; with unit weights, no offset, one stratum and one group the results equal
//     FineGrayModel's).
//   * Ties: those of cmprsk::crr (subroutines crrf and crrvv), as in finegray.hpp: Breslow form for tied events of interest,
//     G evaluated left-continuously, tied censoring and competing times as in robust_residuals().
//   * Extensions of the source, marked as such (project rule 10c), validated numerically against the expanded
//     counting-process fit (A = B: sc_fg_fit with entry = 0) and the numerical infinitesimal jackknife:
//       - case weights omega_i: every risk-set sum, the event counts and the Kaplan-Meier estimate of G carry omega_i;
//       - model strata: the risk sets and the Breslow baseline are per stratum (stratified partial likelihood);
//       - offset: eta_i = x_i beta + offset_i;
//       - censoring groups: G is estimated inside each group; a competing subject of group g enters the risk sets at event
//         time t with weight G_g(t-) / G_g(X_i-), so the forward sum is kept per (stratum, group) cell;
//       - the influence of the estimated G_g is omega_l ( dN^c_l - Y_l dLambda-hat_g ) / R_g integrated against
//         q_g(u) = sum over strata s of [A1_{s,g}(u) Q0_{s,g}(u) - A0_{s,g}(u) Q1_{s,g}(u)], R_g(u) the weighted number at
//         risk in the group (pooled, unweighted, one stratum: Fine & Gray 1999, Section 4).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <utility>
#include <vector>
#include "expand.hpp"
#include "newton.hpp"

namespace survcore {

class FineGrayScan {
 public:
  // cause: 0 censored, `interest` the event of interest, any other code a competing event. weights, offset, strata (0-based
  // codes), grp (0-based censoring groups) may be null. Rows of weight 0 are left out.
  FineGrayScan(std::size_t n, std::size_t p, const double* time, const int* cause, const double* X, int interest,
               const double* weights, const double* offset, const int* strata, const int* grp)
      : n_(n), p_(p), time_(time), X_(X), w_(n, 1.0), off_(n, 0.0), str_(n, 0), grp_(n, 0), kind_(n, 0),
        gminus_(n, 1.0), jle_(n, 0) {
    ns_ = 1;
    ng_ = 1;
    for (std::size_t i = 0; i < n; ++i) {
      if (weights) w_[i] = weights[i];
      if (offset) off_[i] = offset[i];
      if (strata) { str_[i] = static_cast<std::size_t>(strata[i]); ns_ = std::max(ns_, str_[i] + 1); }
      if (grp) { grp_[i] = static_cast<std::size_t>(grp[i]); ng_ = std::max(ng_, grp_[i] + 1); }
      kind_[i] = cause[i] == 0 ? 0 : (cause[i] == interest ? 1 : 2);
      if (w_[i] > 0.0) act_.push_back(i);
    }
    std::stable_sort(act_.begin(), act_.end(), [&](std::size_t a, std::size_t b) { return time_[a] < time_[b]; });
    // Kaplan-Meier estimate of the censoring distribution inside each group: G(X_i-) of every subject and the jumps.
    gm_.assign(ng_, {});
    for (std::size_t k : act_) gm_[grp_[k]].push_back(k);
    gt_.assign(ng_, {});
    gG_.assign(ng_, {});
    for (std::size_t g = 0; g < ng_; ++g) {
      const std::vector<std::size_t>& b = gm_[g];
      const std::size_t sz = b.size();
      std::vector<double> suf(sz + 1, 0.0);                                  // weighted number with time >= X (at risk)
      for (std::size_t i = sz; i-- > 0;) suf[i] = suf[i + 1] + w_[b[i]];
      double G = 1.0;
      for (std::size_t i = 0; i < sz;) {
        const double t = time_[b[i]];
        double cens = 0.0;
        std::size_t j = i;
        for (; j < sz && time_[b[j]] == t; ++j) {
          gminus_[b[j]] = G;
          if (kind_[b[j]] == 0) cens += w_[b[j]];
        }
        if (cens > 0.0) { G *= 1.0 - cens / suf[i]; gt_[g].push_back(t); gG_[g].push_back(G); }
        i = j;
      }
    }
    // distinct event times of the cause per stratum, weighted counts, number of event times <= X_i
    sk_.assign(ns_, {});
    for (std::size_t k : act_) sk_[str_[k]].push_back(k);
    et_.assign(ns_, {});
    ed_.assign(ns_, {});
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::vector<std::size_t>& b = sk_[s];
      for (std::size_t i = 0; i < b.size();) {
        const double t = time_[b[i]];
        double d = 0.0;
        std::size_t j = i;
        for (; j < b.size() && time_[b[j]] == t; ++j)
          if (kind_[b[j]] == 1) { d += w_[b[j]]; ++nev_; }
        if (d > 0.0) { et_[s].push_back(t); ed_[s].push_back(d); }
        for (std::size_t q = i; q < j; ++q) jle_[b[q]] = et_[s].size();
        i = j;
      }
    }
    // cells (stratum, group) of the competing subjects, and G_g(t_j-) at the event times of the stratum
    cg_.assign(ns_, {});
    eg_.assign(ns_, {});
    gc_.assign(ng_, {});
    for (std::size_t s = 0; s < ns_; ++s) {
      if (et_[s].empty()) continue;
      std::vector<std::size_t> gs;
      for (std::size_t k : sk_[s]) if (kind_[k] == 2) gs.push_back(grp_[k]);
      std::sort(gs.begin(), gs.end());
      gs.erase(std::unique(gs.begin(), gs.end()), gs.end());
      cg_[s] = gs;
      eg_[s].assign(gs.size(), std::vector<double>(et_[s].size()));
      for (std::size_t c = 0; c < gs.size(); ++c) {
        // after the last observation of a group its censoring distribution is unknown: G = 0, as cmprsk::crr(cengroup =) and the fit
        // with delayed entry. Only groups that are not nested in the strata have such event times.
        const double last = time_[gm_[gs[c]].back()];
        for (std::size_t j = 0; j < et_[s].size(); ++j) eg_[s][c][j] = et_[s][j] > last ? 0.0 : gleft(gs[c], et_[s][j]);
        gc_[gs[c]].push_back({s, c});
      }
    }
  }

  // the same data with other covariates (n x p row-major, kept by pointer): the ordering and the censoring distribution are taken over
  FineGrayScan(const FineGrayScan& base, std::size_t p, const double* X) : FineGrayScan(base) { p_ = p; X_ = X; }

  // number of events of interest (rows of positive weight)
  std::size_t n_events() const { return nev_; }

  // exp(x) for x <= 0: x = k log 2 + r with |r| <= log(2)/2 and log 2 in two parts, the Taylor polynomial of degree 13 in r (remainder below
  // 5e-18, relative error of the result below 3e-16), and the factor 2^k in the exponent bits. Some C libraries need ten times as long.
  static double exp_series(double x) {
    if (!(x > -700.0 && x <= 0.0)) return std::exp(x);
    const double shift = 6755399441055744.0;                  // 1.5 * 2^52: the addition rounds to a whole number
    const double k = (x * 1.4426950408889634 + shift) - shift;
    const double r = (x - k * 6.93147180369123816490e-01) - k * 1.90821492927058770002e-10;
    double s = 1.0 / 6227020800.0;
    s = s * r + 1.0 / 479001600.0; s = s * r + 1.0 / 39916800.0; s = s * r + 1.0 / 3628800.0; s = s * r + 1.0 / 362880.0;
    s = s * r + 1.0 / 40320.0; s = s * r + 1.0 / 5040.0; s = s * r + 1.0 / 720.0; s = s * r + 1.0 / 120.0; s = s * r + 1.0 / 24.0;
    s = s * r + 1.0 / 6.0; s = s * r + 0.5; s = s * r + 1.0; s = s * r + 1.0;
    const std::int64_t e = (static_cast<std::int64_t>(k) + 1023) * (std::int64_t{1} << 52);
    double two;
    std::memcpy(&two, &e, sizeof two);
    return s * two;
  }

  // Value and gradient only, the gradient as a sum over subjects: sum_k omega_k x_k {delta_k - e_k (sum over the event times at which k is at
  // risk of d_j G(t_j-)/G(X_k-) / S0_j)}, the derivative with respect to the linear predictor of Kawaguchi et al. (2021), sec. 3 (two scans of
  // scalars). It equals the gradient of eval() without the sums S1 of the covariates at every event time. For centred covariates (penfg.hpp).
  void eval_by_subject(const std::vector<double>& beta, Eval& out) const {
    const std::size_t p = p_;
    out.ll = 0.0;
    out.g.assign(p, 0.0);
    out.H.n = 0;
    std::vector<double> e(n_, 0.0);
    double c = -INFINITY;
    for (std::size_t k : act_) {
      const double* x = X_ + k * p;
      double v = off_[k];
      for (std::size_t j = 0; j < p; ++j) v += x[j] * beta[j];
      e[k] = v;
      c = std::fmax(c, v);
      if (kind_[k] == 1) out.ll += w_[k] * v;
    }
    for (std::size_t k : act_) e[k] = exp_series(e[k] - c);
    Sums S;
    risk_sums(e, S, false);
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::size_t m = et_[s].size();
      if (m == 0) continue;
      std::vector<double> P(m + 1, 0.0);                      // sum over t_j <= x
      for (std::size_t jj = 0; jj < m; ++jj) P[jj + 1] = P[jj] + ed_[s][jj] / S.S0[s][jj];
      out.ll -= sum_log(ed_[s], S.S0[s].data(), c);
      std::vector<std::vector<double>> Q(cg_[s].size(), std::vector<double>(m + 1, 0.0));   // sum over t_j > x, per cell
      for (std::size_t cc = 0; cc < Q.size(); ++cc)
        for (std::size_t jj = m; jj-- > 0;) Q[cc][jj] = Q[cc][jj + 1] + ed_[s][jj] * eg_[s][cc][jj] / S.S0[s][jj];
      for (std::size_t k : sk_[s]) {
        const std::size_t jl = jle_[k];
        double B = P[jl];
        if (kind_[k] == 2) B += Q[cell(s, grp_[k])][jl] / gminus_[k];
        const double r = w_[k] * ((kind_[k] == 1 ? 1.0 : 0.0) - e[k] * B);
        if (r == 0.0) continue;
        const double* x = X_ + k * p;
        for (std::size_t a = 0; a < p; ++a) out.g[a] += r * x[a];
      }
    }
  }

  void eval(const std::vector<double>& beta, Eval& out, bool need_hess) const {
    const std::size_t p = p_;
    out.ll = 0.0;
    out.g.assign(p, 0.0);
    if (out.H.n != p) out.H = Mat(p);
    out.H.zero();
    double c;
    const std::vector<double> e = scaled_risk(beta, nullptr, c);
    // events of interest: sum omega_i eta_i and sum omega_i x_i
    for (std::size_t k : act_) {
      if (kind_[k] != 1) continue;
      const double* x = X_ + k * p;
      double eta = off_[k];
      for (std::size_t j = 0; j < p; ++j) eta += x[j] * beta[j];
      out.ll += w_[k] * eta;
      for (std::size_t a = 0; a < p; ++a) out.g[a] += w_[k] * x[a];
    }
    Sums S;
    risk_sums(e, S);
    std::vector<double> a1(p);
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::size_t m = et_[s].size();
      if (m == 0) continue;
      std::vector<double> P(m + 1, 0.0);
      for (std::size_t jj = 0; jj < m; ++jj) {
        const double d = ed_[s][jj];
        out.ll -= d * (c + std::log(S.S0[s][jj]));
        for (std::size_t a = 0; a < p; ++a) {
          a1[a] = S.S1[s][jj * p + a] / S.S0[s][jj];
          out.g[a] -= d * a1[a];
        }
        if (need_hess)
          for (std::size_t a = 0; a < p; ++a)
            for (std::size_t b = 0; b <= a; ++b) out.H(a, b) -= d * a1[a] * a1[b];
        P[jj + 1] = P[jj] + d / S.S0[s][jj];                    // sum over t_j <= x
      }
      if (!need_hess) continue;
      std::vector<std::vector<double>> Q(cg_[s].size(), std::vector<double>(m + 1, 0.0));   // sum over t_j > x, per cell
      for (std::size_t cc = 0; cc < Q.size(); ++cc)
        for (std::size_t jj = m; jj-- > 0;) Q[cc][jj] = Q[cc][jj + 1] + ed_[s][jj] * eg_[s][cc][jj] / S.S0[s][jj];
      for (std::size_t k : sk_[s]) {
        const std::size_t jl = jle_[k];
        double B = P[jl];
        if (kind_[k] == 2) B += Q[cell(s, grp_[k])][jl] / gminus_[k];
        const double eb = w_[k] * e[k] * B;
        if (eb == 0.0) continue;
        const double* x = X_ + k * p;
        for (std::size_t a = 0; a < p; ++a) {
          const double v = eb * x[a];
          for (std::size_t b = 0; b <= a; ++b) out.H(a, b) += v * x[b];
        }
      }
    }
    if (need_hess)
      for (std::size_t a = 0; a < p; ++a)
        for (std::size_t b = a + 1; b < p; ++b) out.H(a, b) = out.H(b, a);
  }

  // Breslow baseline cumulative subdistribution hazard per stratum at covariate value zref (null = 0) and offset 0
  // (the risk sets keep the offsets of their subjects): Fine & Gray (1999), Section 5. Output ordered by stratum, then time.
  void baseline(const std::vector<double>& beta, const double* zref, std::vector<int>& stratum, std::vector<double>& time,
                std::vector<double>& cumhaz) const {
    double c;
    const std::vector<double> e = scaled_risk(beta, zref, c);
    Sums S;
    risk_sums(e, S);
    for (std::size_t s = 0; s < ns_; ++s) {
      double H = 0.0;
      for (std::size_t j = 0; j < et_[s].size(); ++j) {
        H += ed_[s][j] / S.S0[s][j] * std::exp(-c);
        stratum.push_back(static_cast<int>(s));
        time.push_back(et_[s][j]);
        cumhaz.push_back(H);
      }
    }
  }

  // Score residuals eta_i (+ psi_i when censoring_term) of every subject, n x p row-major, zero for rows of weight 0. The
  // robust variance is I^{-1} (sum over clusters of the summed rows)(...)^T I^{-1}; without the censoring term the
  // weights are treated as known (as the expanded-data fit does). Formulas of Fine & Gray (1999), Section 4 (see the header).
  // With g (non-null; g[s][j] one value per event time of stratum s) the rows have 2p columns: the first p as without g, then
  // the p columns of the covariates g(t) x_i of the extended model of the test of proportional subdistribution hazards (Zhou,
  // Fine & Laird 2013, sec. 2) at theta = 0: every integral over event times t_j gets the factor g(t_j). EXTENSION of the
  // sources to case weights, strata, offset and censoring groups (ADR-025, project rule 10(c)).
  void score_residuals(const std::vector<double>& beta, bool censoring_term, std::vector<double>& res,
                       const std::vector<std::vector<double>>* g = nullptr) const {
    const std::size_t p = p_, nb = g ? 2 : 1, q = nb * p;
    double c;
    const std::vector<double> e = scaled_risk(beta, nullptr, c);
    Sums S;
    risk_sums(e, S);
    struct Pre { std::vector<double> P0, P1; std::vector<std::vector<double>> Q0, Q1; };
    std::vector<Pre> pre(ns_ * nb);                           // [s * nb + k], block k = 0 weight 1, k = 1 weight g(t_j)
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::size_t m = et_[s].size();
      if (m == 0) continue;
      for (std::size_t k = 0; k < nb; ++k) {
        Pre& pr = pre[s * nb + k];
        auto gk = [&](std::size_t j) { return k == 0 ? 1.0 : (*g)[s][j]; };
        pr.P0.assign(m + 1, 0.0);
        pr.P1.assign((m + 1) * p, 0.0);
        for (std::size_t j = 0; j < m; ++j) {
          const double f = ed_[s][j] * gk(j) / S.S0[s][j];
          pr.P0[j + 1] = pr.P0[j] + f;
          for (std::size_t a = 0; a < p; ++a) pr.P1[(j + 1) * p + a] = pr.P1[j * p + a] + f * S.S1[s][j * p + a] / S.S0[s][j];
        }
        const std::size_t nc = cg_[s].size();
        pr.Q0.assign(nc, std::vector<double>(m + 1, 0.0));
        pr.Q1.assign(nc, std::vector<double>((m + 1) * p, 0.0));
        for (std::size_t cc = 0; cc < nc; ++cc)
          for (std::size_t j = m; j-- > 0;) {
            const double f = ed_[s][j] * eg_[s][cc][j] * gk(j) / S.S0[s][j];
            pr.Q0[cc][j] = pr.Q0[cc][j + 1] + f;
            for (std::size_t a = 0; a < p; ++a)
              pr.Q1[cc][j * p + a] = pr.Q1[cc][(j + 1) * p + a] + f * S.S1[s][j * p + a] / S.S0[s][j];
          }
      }
    }
    res.assign(n_ * q, 0.0);
    for (std::size_t k : act_) {
      const std::size_t s = str_[k], m = et_[s].size();
      if (m == 0) continue;
      const std::size_t jl = jle_[k];
      const double* x = X_ + k * p;
      for (std::size_t b = 0; b < nb; ++b) {
        double* r = &res[k * q + b * p];
        const Pre& pr = pre[s * nb + b];
        if (kind_[k] == 1) {                                     // event of interest at t_{jl-1} = X_k
          const double gb = b == 0 ? 1.0 : (*g)[s][jl - 1];
          for (std::size_t a = 0; a < p; ++a) r[a] += gb * (x[a] - S.S1[s][(jl - 1) * p + a] / S.S0[s][jl - 1]);
        }
        for (std::size_t a = 0; a < p; ++a) r[a] -= e[k] * (x[a] * pr.P0[jl] - pr.P1[jl * p + a]);
        if (kind_[k] == 2) {
          const std::size_t cc = cell(s, grp_[k]);
          const double v = e[k] / gminus_[k];
          for (std::size_t a = 0; a < p; ++a) r[a] -= v * (x[a] * pr.Q0[cc][jl] - pr.Q1[cc][jl * p + a]);
        }
        for (std::size_t a = 0; a < p; ++a) r[a] *= w_[k];
      }
    }
    if (!censoring_term) return;
    // psi_l: forward scan over the distinct observed times of each group; h_g(u) is non-zero only at censoring times.
    // Ties follow cmprsk::crr (subroutine crrvv): at a censoring time u, q(u) integrates over the event times s >= u (an
    // event of interest tied with the censoring is included) and over competing subjects with X_j < u strictly.
    std::vector<double> h(q), Hc(q);
    for (std::size_t gi = 0; gi < ng_; ++gi) {
      const std::vector<std::size_t>& b = gm_[gi];
      const std::vector<std::pair<std::size_t, std::size_t>>& cells = gc_[gi];
      if (b.empty()) continue;
      const std::size_t sz = b.size(), nc = cells.size();
      std::vector<double> suf(sz + 1, 0.0);
      for (std::size_t i = sz; i-- > 0;) suf[i] = suf[i + 1] + w_[b[i]];
      std::vector<double> A0(nc, 0.0), A1(nc * p, 0.0);
      std::fill(Hc.begin(), Hc.end(), 0.0);
      for (std::size_t i = 0; i < sz;) {
        const double t = time_[b[i]];
        double cens = 0.0;
        std::size_t j = i;
        for (; j < sz && time_[b[j]] == t; ++j) if (kind_[b[j]] == 0) cens += w_[b[j]];
        if (cens > 0.0) {
          std::fill(h.begin(), h.end(), 0.0);
          for (std::size_t ci = 0; ci < nc; ++ci) {
            const std::size_t s = cells[ci].first, cc = cells[ci].second;
            const std::size_t jq = count_lt(et_[s], t);          // number of event times of the stratum < u
            for (std::size_t kb = 0; kb < nb; ++kb) {
              const Pre& pr = pre[s * nb + kb];
              for (std::size_t a = 0; a < p; ++a) h[kb * p + a] += A1[ci * p + a] * pr.Q0[cc][jq] - A0[ci] * pr.Q1[cc][jq * p + a];
            }
          }
          for (std::size_t a = 0; a < q; ++a) {
            h[a] /= suf[i];
            Hc[a] += h[a] * cens / suf[i];
          }
        }
        for (std::size_t qq = i; qq < j; ++qq) {
          const std::size_t k = b[qq];
          if (kind_[k] == 2) {                                   // competing subjects with X_k <= u, for later censoring times
            const std::size_t s = str_[k];
            const auto it = std::lower_bound(cells.begin(), cells.end(), s,
                                             [](const std::pair<std::size_t, std::size_t>& cl, std::size_t v) { return cl.first < v; });
            if (it != cells.end() && it->first == s) {
              const std::size_t ci = static_cast<std::size_t>(it - cells.begin());
              const double v = w_[k] * e[k] / gminus_[k];
              const double* x = X_ + k * p;
              A0[ci] += v;
              for (std::size_t a = 0; a < p; ++a) A1[ci * p + a] += v * x[a];
            }
          }
          double* r = &res[k * q];
          for (std::size_t a = 0; a < q; ++a) r[a] += w_[k] * (((kind_[k] == 0 && cens > 0.0) ? h[a] : 0.0) - Hc[a]);
        }
        i = j;
      }
    }
  }

  // event times of the cause in stratum s (distinct, increasing)
  const std::vector<double>& event_times(std::size_t s) const { return et_[s]; }
  std::size_t n_strata() const { return ns_; }

 protected:
  struct Sums { std::vector<std::vector<double>> S0, S1; };

  // sum of d_j (c + log S0_j); single events by the logarithm of partial products
  static double sum_log(const std::vector<double>& d, const double* S0, double c) {
    double out = 0.0, prod = 1.0, d1 = 0.0;
    for (std::size_t j = 0; j < d.size(); ++j) {
      const double v = S0[j];
      if (d[j] == 1.0 && v > 1e-30 && v < 1e30) {
        d1 += 1.0;
        prod *= v;
        if (prod > 1e200 || prod < 1e-200) { out += std::log(prod); prod = 1.0; }
      } else {
        out += d[j] * (c + std::log(v));
      }
    }
    return out + std::log(prod) + d1 * c;
  }

  double gleft(std::size_t g, double t) const {
    const std::size_t k = count_lt(gt_[g], t);
    return k == 0 ? 1.0 : gG_[g][k - 1];
  }
  std::size_t cell(std::size_t s, std::size_t g) const {
    return static_cast<std::size_t>(std::lower_bound(cg_[s].begin(), cg_[s].end(), g) - cg_[s].begin());
  }

  // e_i = exp(eta_i - c) for the active rows, eta_i = (x_i - zref) beta + offset_i, c = max eta_i
  std::vector<double> scaled_risk(const std::vector<double>& beta, const double* zref, double& c) const {
    std::vector<double> e(n_, 0.0);
    c = -INFINITY;
    for (std::size_t k : act_) {
      const double* x = X_ + k * p_;
      double v = off_[k];
      for (std::size_t j = 0; j < p_; ++j) v += (x[j] - (zref ? zref[j] : 0.0)) * beta[j];
      e[k] = v;
      c = std::fmax(c, v);
    }
    for (std::size_t k : act_) e[k] = std::exp(e[k] - c);
    return e;
  }

  // S0_j and S1_j of the weighted risk set at every event time of every stratum: backward scan for subjects still under
  // observation, forward scan per (stratum, group) cell for competing-event subjects (weight G_g(t_j-) / G_g(X_i-)).
  void risk_sums(const std::vector<double>& e, Sums& S, bool covariates = true) const {
    const std::size_t p = covariates ? p_ : 0;                // without S1: rows of length 0
    S.S0.assign(ns_, {});
    S.S1.assign(ns_, {});
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::size_t m = et_[s].size();
      if (m == 0) continue;
      const std::vector<std::size_t>& b = sk_[s];
      std::vector<double>& S0 = S.S0[s];
      std::vector<double>& S1 = S.S1[s];
      S0.assign(m, 0.0);
      S1.assign(m * p, 0.0);
      {
        std::vector<double> run1(p, 0.0);
        double run0 = 0.0;
        std::size_t i = b.size();
        for (std::size_t jj = m; jj-- > 0;) {
          while (i > 0 && time_[b[i - 1]] >= et_[s][jj]) {
            const std::size_t k = b[--i];
            const double v = w_[k] * e[k];
            const double* x = X_ + k * p_;
            run0 += v;
            for (std::size_t a = 0; a < p; ++a) run1[a] += v * x[a];
          }
          S0[jj] = run0;
          for (std::size_t a = 0; a < p; ++a) S1[jj * p + a] = run1[a];
        }
      }
      const std::size_t nc = cg_[s].size();
      if (nc == 0) continue;
      std::vector<double> A0(nc, 0.0), A1(nc * p, 0.0);
      std::size_t i = 0;
      for (std::size_t jj = 0; jj < m; ++jj) {
        while (i < b.size() && time_[b[i]] < et_[s][jj]) {
          const std::size_t k = b[i++];
          if (kind_[k] != 2) continue;
          const std::size_t cc = cell(s, grp_[k]);
          const double v = w_[k] * e[k] / gminus_[k];
          const double* x = X_ + k * p_;
          A0[cc] += v;
          for (std::size_t a = 0; a < p; ++a) A1[cc * p + a] += v * x[a];
        }
        for (std::size_t cc = 0; cc < nc; ++cc) {
          const double f = eg_[s][cc][jj];
          S0[jj] += f * A0[cc];
          for (std::size_t a = 0; a < p; ++a) S1[jj * p + a] += f * A1[cc * p + a];
        }
      }
    }
  }

  std::size_t n_, p_;
  const double* time_;
  const double* X_;
  std::vector<double> w_, off_;
  std::vector<std::size_t> str_, grp_;
  std::vector<int> kind_;                                   // 0 censored, 1 interest, 2 competing
  std::vector<double> gminus_;                              // G_g(X_i-)
  std::vector<std::size_t> jle_;                            // number of event times of the stratum <= X_i
  std::size_t ns_ = 1, ng_ = 1, nev_ = 0;
  std::vector<std::size_t> act_;                            // rows of positive weight, sorted by time
  std::vector<std::vector<std::size_t>> gm_, sk_;           // active rows of each group / stratum, sorted by time
  std::vector<std::vector<double>> gt_, gG_;                // censoring jump times of each group and G after the jump
  std::vector<std::vector<double>> et_, ed_;                // event times of the cause per stratum, weighted counts
  std::vector<std::vector<std::size_t>> cg_;                // groups of the competing subjects of each stratum (the cells)
  std::vector<std::vector<std::vector<double>>> eg_;        // G_g(t_j-) at the event times of the stratum, per cell
  std::vector<std::vector<std::pair<std::size_t, std::size_t>>> gc_;   // (stratum, cell index) of each group, by stratum
};

}  // namespace survcore
