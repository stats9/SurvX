// survcore: Fine-Gray model without delayed entry when the censoring distribution depends on covariates (ADR-013, plan R8
// step 1). The weights of the competing-event subjects are
//     r_ij = G_i(t_j-) / G_i(X_i-),      G_i(t) = exp(-exp(z_i gamma) Lambda_g(t)),
// with a Cox model for the censoring time (Breslow baseline Lambda_g, one baseline per censoring group g, coefficients gamma
// common to the groups) instead of the Kaplan-Meier estimate of the scan (finegray_scan.hpp). The weights are not a product
// f(t_j) h(i), so the risk-set sums are dense, O(m_s n_c p) per evaluation (n_c competing subjects, m_s event times of the
// stratum); the weights do not depend on beta, so they are cached when they fit in memory.
//
// Sources:
//   * Fine & Gray (1999), JASA 94:496-509, Sec. 2-4: the weighted score with the weights r_ij; Section 4 notes that the
//     weights may come from a proportional hazards model for the censoring time given Z (no variance is derived there).
//   * IPCW with a Cox model for the censoring time: Scheike, Zhang & Gerds (2008), Biometrika 95:205-220, sec. 2.2-2.3 and
//     Appendix 1 (weights 1 / G(T | X) from a Cox regression model for G, the influence of its estimate in the variance);
//     Scheike & Zhang (2011), J Stat Softw 38(2) (timereg, mets). The weights r_ij are those of Fine & Gray (1999) with G_i.
//   * Breslow baseline: Breslow (1974), Biometrics 30:89-99; influence of gamma-hat and of Lambda-hat: Lin & Wei (1989),
//     JASA 84:1074-1078, Tsiatis (1981) (the score residuals of CoxModel).
//   * EXTENSION of the sources (project rule 10c, accepted in ADR-013, validated numerically against the numerical
//     infinitesimal jackknife of the case weights with every nuisance estimate re-fitted): the correction psi_l below, an
//     exact first-order expansion of the score in (gamma, Lambda_g), with case weights, model strata, censoring groups and
//     an offset.
// Notation. Event times t_1 < ... < t_m of the stratum (distinct, cause of interest), d_j their weighted counts,
// f_j = d_j / S0_j, a1_j = S1_j / S0_j. The score is U(beta) = sum over events omega x - sum_j d_j a1_j. Subject i is in the
// risk set at t_j with weight a_ij = 1 (X_i >= t_j), r_ij (competing, X_i < t_j), 0 otherwise.
//   eta_l (weights known): omega_l [event: x_l - a1(X_l)] - omega_l e_l (x_l P0_l - P1_l) - (competing) omega_l e_l (x_l Q0_l - Q1_l)
//   psi_l (estimation of the censoring model): with c_ij = omega_i e_i (x_i - a1_j) f_j r_ij exp(theta_i) (competing, X_i < t_j),
//     DeltaLambda_ij = Lambda_g(t_j-) - Lambda_g(X_i-),  H1_g(t) = integral_0^t (S1c/S0c) dLambda_g,
//     F_g(u) = sum over (i, j) of group g with X_i <= u < t_j of c_ij,
//     Cmat = sum_ij c_ij (x) (DeltaLambda_ij z_i - [H1_g(t_j-) - H1_g(X_i-)]) = sum_ij c_ij (x) DeltaLambda_ij z_i - sum_g integral F_g dH1_g,
//     psi_l = Cmat itilde_l + omega_l [ 1(l censored) F_g(T_l)/S0c(T_l) - exp(theta_l) sum_{u_k <= T_l} F_g(u_k) dLambda_k / S0c(u_k) ],
//   F_g is summed for every subject from its last event time backwards, never as a difference of two sums: when one subject dominates the censoring
//   model the jumps of Lambda_g grow without limit where F_g falls to 0, and a rounding error of 1e-17 in F_g would dominate the variance.
//   itilde_l = V_c U^c_l the influence of gamma-hat. D_l = V (eta_l + psi_l) is the influence of beta-hat of the case weight l.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>
#include "cox.hpp"
#include "expand.hpp"
#include "newton.hpp"
#include "fg_ij.hpp"

namespace survcore {

// Cox model for the censoring time: rows with cause == 0 are the "events", baseline per group. Z is row-major n x pc.
// Returns the fit and the influence itilde (n x pc) of gamma-hat for each row's case weight.
struct CensCoxFit {
  FitResult fit;
  std::vector<double> infl;
};
inline CensCoxFit fit_censoring_cox(std::size_t n, std::size_t pc, const double* time, const int* cause, const double* Z,
                                    const double* weights, const int* grp, int max_iter, double tol) {
  std::vector<int> st(n);
  bool any = false;
  for (std::size_t i = 0; i < n; ++i) { st[i] = cause[i] == 0 ? 1 : 0; any = any || (st[i] && !(weights && !(weights[i] > 0.0))); }
  if (!any) {                                   // nobody is censored: G = 1 whatever gamma is, so gamma = 0 without uncertainty and every weight is 1
    CensCoxFit none;
    none.fit.beta.assign(pc, 0.0);
    none.fit.var = Mat(pc);
    none.fit.var.zero();
    none.fit.converged = true;
    none.infl.assign(n * pc, 0.0);
    return none;
  }
  CoxModel m(n, pc, time, st.data(), Z, weights, BRESLOW, nullptr, grp, nullptr);
  CensCoxFit out;
  out.fit = newton_fit(m, std::vector<double>(pc, 0.0), max_iter, tol);
  if (out.fit.var.n == pc) {
    std::vector<double> U;
    m.score_residuals(out.fit.beta, U);
    out.infl.assign(n * pc, 0.0);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t a = 0; a < pc; ++a) {
        double t = 0.0;
        for (std::size_t b = 0; b < pc; ++b) t += out.fit.var(a, b) * U[i * pc + b];
        out.infl[i * pc + a] = t;
      }
  }
  return out;
}

class FineGrayCensCox {
 public:
  // cause: 0 censored, `interest` the event of interest, any other code competing. weights, offset, strata (0-based), grp
  // (0-based censoring groups) may be null. Z (n x pc, row-major) and gamma (pc) define the censoring model.
  FineGrayCensCox(std::size_t n, std::size_t p, std::size_t pc, const double* time, const int* cause, const double* X,
                  const double* Z, int interest, const double* weights, const double* offset, const int* strata,
                  const int* grp, const std::vector<double>& gamma)
      : n_(n), p_(p), pc_(pc), time_(time), X_(X), Z_(Z), w_(n, 1.0), off_(n, 0.0), str_(n, 0), grp_(n, 0), kind_(n, 0),
        theta_(n, 0.0), ex_(n, 1.0), jle_(n, 0), ks_(n, 0) {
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
    // ---- censoring model: Breslow baseline of every group (jumps at the distinct censoring times) ----
    double cmax = -INFINITY;
    for (std::size_t k : act_) {
      double v = 0.0;
      for (std::size_t a = 0; a < pc_; ++a) v += Z_[k * pc_ + a] * gamma[a];
      theta_[k] = v;
      cmax = std::fmax(cmax, v);
    }
    if (act_.empty()) cmax = 0.0;
    cmax_ = cmax;
    last_.assign(ng_, 0.0);
    for (std::size_t k : act_) last_[grp_[k]] = std::fmax(last_[grp_[k]], time_[k]);
    ju_.assign(ng_, {}); dl_.assign(ng_, {}); s0i_.assign(ng_, {}); cumL_.assign(ng_, {}); dh_.assign(ng_, {});
    std::vector<std::vector<std::size_t>> gm(ng_);
    for (std::size_t k : act_) { gm[grp_[k]].push_back(k); ex_[k] = std::exp(theta_[k] - cmax); }   // exp(theta) and the baseline are on
    // the scale of the largest risk: only their products are used, and neither overflows
    for (std::size_t g = 0; g < ng_; ++g) {
      const std::vector<std::size_t>& b = gm[g];
      const std::size_t sz = b.size();
      std::vector<double> s0(sz + 1, 0.0), s1((sz + 1) * pc_, 0.0);
      for (std::size_t i = sz; i-- > 0;) {
        const double v = w_[b[i]] * ex_[b[i]];
        s0[i] = s0[i + 1] + v;
        for (std::size_t a = 0; a < pc_; ++a) s1[i * pc_ + a] = s1[(i + 1) * pc_ + a] + v * Z_[b[i] * pc_ + a];
      }
      cumL_[g].push_back(0.0);
      double L = 0.0;
      for (std::size_t i = 0; i < sz;) {
        const double t = time_[b[i]];
        double d = 0.0;
        std::size_t j = i;
        for (; j < sz && time_[b[j]] == t; ++j) if (kind_[b[j]] == 0) d += w_[b[j]];
        if (d > 0.0) {
          const double dL = d / s0[i];                                        // d / S0c(t)
          L += dL;
          ju_[g].push_back(t);
          dl_[g].push_back(dL);
          s0i_[g].push_back(1.0 / s0[i]);                                     // 1 / S0c(t)
          cumL_[g].push_back(L);
          for (std::size_t a = 0; a < pc_; ++a) dh_[g].push_back((s1[i * pc_ + a] / s0[i]) * dL);
        }
        i = j;
      }
    }
    for (std::size_t k : act_) ks_[k] = count_lt(ju_[grp_[k]], time_[k]);       // jumps of the group before X_k
    // ---- event times of the cause per stratum ----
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
    // jumps of every group before each event time of every stratum
    kj_.assign(ns_, std::vector<std::vector<std::size_t>>(ng_));
    for (std::size_t s = 0; s < ns_; ++s)
      for (std::size_t g = 0; g < ng_; ++g) {
        kj_[s][g].resize(et_[s].size());
        for (std::size_t j = 0; j < et_[s].size(); ++j) kj_[s][g][j] = count_lt(ju_[g], et_[s][j]);
      }
    // cache of r_ij for the competing subjects (j >= jle_i)
    roff_.assign(n, 0);
    std::size_t tot = 0;
    for (std::size_t k : act_)
      if (kind_[k] == 2 && jle_[k] < et_[str_[k]].size()) { roff_[k] = tot; tot += et_[str_[k]].size() - jle_[k]; }
    cached_ = tot <= kCacheMax;
    if (cached_) {
      cache_.assign(tot, 0.0);
      for (std::size_t k : act_)
        if (kind_[k] == 2)
          for (std::size_t j = jle_[k]; j < et_[str_[k]].size(); ++j) cache_[roff_[k] + j - jle_[k]] = rij(k, j);
    }
  }

  std::size_t n_events() const { return nev_; }

  // The weighted counting-process rows of the Fine-Gray data with these weights (used by time_effects()): the original row
  // (0, X_k] of weight w_k of every subject, then for a competing event X_k the rows (t_(j-1), t_j] of weight w_k r_kj for the event
  // times t_j > X_k of its stratum, t_(j-1) = X_k first (the row weight is that of the risk set at its right end, Fine & Gray 1999,
  // Sec. 2); rows of weight 0 are left out, original rows first, then the extra rows in subject order.
  void expand(FGRows& out) const {
    auto push = [&](std::size_t id, double a, double b, int s, double w) {
      if (!(w > 0) || !(b > a)) return;
      out.id.push_back(static_cast<int>(id)); out.start.push_back(a); out.stop.push_back(b); out.status.push_back(s); out.w.push_back(w);
    };
    for (std::size_t k = 0; k < n_; ++k) if (w_[k] > 0.0) push(k, 0.0, time_[k], kind_[k] == 1 ? 1 : 0, w_[k]);
    for (std::size_t k = 0; k < n_; ++k) {
      if (!(w_[k] > 0.0) || kind_[k] != 2) continue;
      const std::vector<double>& et = et_[str_[k]];
      double prev = time_[k];
      for (std::size_t j = jle_[k]; j < et.size(); ++j) { push(k, prev, et[j], 0, w_[k] * rget(k, j)); prev = et[j]; }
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
      std::vector<double> P(m + 1, 0.0), f(m);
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
        f[jj] = d / S.S0[s][jj];
        P[jj + 1] = P[jj] + f[jj];
      }
      if (!need_hess) continue;
      for (std::size_t k : sk_[s]) {
        const std::size_t jl = jle_[k];
        double B = P[jl];
        if (kind_[k] == 2) for (std::size_t j = jl; j < m; ++j) B += f[j] * rget(k, j);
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

  // Breslow baseline cumulative subdistribution hazard per stratum at covariate value zref (null = 0) and offset 0:
  // Fine & Gray (1999), Section 5. Output ordered by stratum, then time.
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

  // eta_i (weights known) and, when `itilde` (n x pc, the influence of gamma-hat) is given, + psi_i: n x p, row-major.
  // With g (non-null; g[s][j] one value per event time of stratum s) the rows have 2p columns: then the p columns of the covariates
  // g(t) x_i of the extended model of the test of proportional subdistribution hazards (Zhou, Fine & Laird 2013, sec. 2) at
  // theta = 0; every integral over event times t_j gets the factor g(t_j). EXTENSION (ADR-025, project rule 10(c)).
  void score_residuals(const std::vector<double>& beta, const std::vector<double>* itilde, std::vector<double>& res,
                       const std::vector<std::vector<double>>* gfun = nullptr) const {
    const std::size_t p = p_, pc = pc_, nb = gfun ? 2 : 1, q = nb * p;
    double c;
    const std::vector<double> e = scaled_risk(beta, nullptr, c);
    Sums S;
    risk_sums(e, S);
    auto gv = [&](std::size_t s, std::size_t j, std::size_t kb) { return kb == 0 ? 1.0 : (*gfun)[s][j]; };
    struct Pre { std::vector<double> f, P0, P1; };
    std::vector<Pre> pre(ns_ * nb);
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::size_t m = et_[s].size();
      if (m == 0) continue;
      for (std::size_t kb = 0; kb < nb; ++kb) {
        Pre& pr = pre[s * nb + kb];
        pr.f.assign(m, 0.0);
        pr.P0.assign(m + 1, 0.0);
        pr.P1.assign((m + 1) * p, 0.0);
        for (std::size_t j = 0; j < m; ++j) {
          pr.f[j] = ed_[s][j] / S.S0[s][j];
          const double fg = pr.f[j] * gv(s, j, kb);
          pr.P0[j + 1] = pr.P0[j] + fg;
          for (std::size_t a = 0; a < p; ++a) pr.P1[(j + 1) * p + a] = pr.P1[j * p + a] + fg * S.S1[s][j * p + a] / S.S0[s][j];
        }
      }
    }
    res.assign(n_ * q, 0.0);
    // per-pair accumulators of psi
    std::vector<double> Cmat(itilde ? q * pc : 0, 0.0);
    std::vector<std::vector<double>> Fg(ng_);                      // F_g at the jumps of each group, K_g x q
    if (itilde) for (std::size_t g = 0; g < ng_; ++g) Fg[g].assign(ju_[g].size() * q, 0.0);
    std::vector<double> cj;                                        // c_ij of the current subject, by event time
    std::vector<double> a1(p), cv(q), ui(q), q0(nb), q1(q);
    for (std::size_t k : act_) {
      const std::size_t s = str_[k], m = et_[s].size();
      if (m == 0) continue;
      const std::size_t jl = jle_[k];
      const double* x = X_ + k * p;
      double* r = &res[k * q];
      for (std::size_t kb = 0; kb < nb; ++kb) {
        const Pre& pr = pre[s * nb + kb];
        if (kind_[k] == 1) {
          const double gb = gv(s, jl - 1, kb);
          for (std::size_t a = 0; a < p; ++a) r[kb * p + a] += gb * (x[a] - S.S1[s][(jl - 1) * p + a] / S.S0[s][jl - 1]);
        }
        for (std::size_t a = 0; a < p; ++a) r[kb * p + a] -= e[k] * (x[a] * pr.P0[jl] - pr.P1[jl * p + a]);
      }
      if (kind_[k] == 2) {
        std::fill(q0.begin(), q0.end(), 0.0);
        std::fill(q1.begin(), q1.end(), 0.0);
        std::fill(ui.begin(), ui.end(), 0.0);
        const std::size_t g = grp_[k];
        const double Lm = cumL_[g][ks_[k]];
        const Pre& pr = pre[s * nb];
        if (itilde) cj.assign((m - jl) * q, 0.0);
        for (std::size_t j = jl; j < m; ++j) {
          const double rv = rget(k, j), fr = pr.f[j] * rv;
          for (std::size_t a = 0; a < p; ++a) a1[a] = S.S1[s][j * p + a] / S.S0[s][j];
          for (std::size_t kb = 0; kb < nb; ++kb) {
            const double frg = fr * gv(s, j, kb);
            q0[kb] += frg;
            for (std::size_t a = 0; a < p; ++a) q1[kb * p + a] += frg * a1[a];
          }
          if (!itilde) continue;
          const double dL = cumL_[g][kj_[s][g][j]] - Lm;
          const double sc = w_[k] * e[k] * ex_[k] * fr;
          for (std::size_t kb = 0; kb < nb; ++kb) {
            const double scg = sc * gv(s, j, kb);
            for (std::size_t a = 0; a < p; ++a) {
              const std::size_t ka = kb * p + a;
              cv[ka] = scg * (x[a] - a1[a]);
              ui[ka] += cv[ka] * dL;
              cj[(j - jl) * q + ka] = cv[ka];
            }
          }
        }
        for (std::size_t kb = 0; kb < nb; ++kb)
          for (std::size_t a = 0; a < p; ++a) r[kb * p + a] -= e[k] * (x[a] * q0[kb] - q1[kb * p + a]);
        if (itilde) {
          for (std::size_t a = 0; a < q; ++a)
            for (std::size_t b = 0; b < pc; ++b) Cmat[a * pc + b] += ui[a] * Z_[k * pc + b];
          std::fill(cv.begin(), cv.end(), 0.0);                            // sum of c_ij over the event times after u
          for (std::size_t j = m; j-- > jl;) {
            for (std::size_t a = 0; a < q; ++a) cv[a] += cj[(j - jl) * q + a];
            const std::size_t from = j > jl ? kj_[s][g][j - 1] : ks_[k];
            for (std::size_t u = kj_[s][g][j]; u-- > from;)
              for (std::size_t a = 0; a < q; ++a) Fg[g][u * q + a] += cv[a];
          }
        }
      }
      for (std::size_t a = 0; a < q; ++a) r[a] *= w_[k];
    }
    if (!itilde) return;
    // - integral F_g dH1_g, and the running sum of F_g dLambda / S0c
    std::vector<std::vector<double>> CumA(ng_);
    for (std::size_t g = 0; g < ng_; ++g) {
      const std::size_t K = ju_[g].size();
      CumA[g].assign((K + 1) * q, 0.0);
      for (std::size_t kk = 0; kk < K; ++kk)
        for (std::size_t a = 0; a < q; ++a) {
          const double F = Fg[g][kk * q + a];
          if (F == 0.0) { CumA[g][(kk + 1) * q + a] = CumA[g][kk * q + a]; continue; }
          for (std::size_t b = 0; b < pc; ++b) Cmat[a * pc + b] -= F * dh_[g][kk * pc + b];
          CumA[g][(kk + 1) * q + a] = CumA[g][kk * q + a] + F * dl_[g][kk] * s0i_[g][kk];
        }
    }
    for (std::size_t l : act_) {                                    // also the subjects of a stratum without events: they enter the censoring model
      const std::size_t g = grp_[l];
      double* r = &res[l * q];
      for (std::size_t a = 0; a < q; ++a) {
        double v = 0.0;
        for (std::size_t b = 0; b < pc; ++b) v += Cmat[a * pc + b] * (*itilde)[l * pc + b];
        const std::size_t kl = ks_[l];
        const std::size_t kc = kl + ((kl < ju_[g].size() && ju_[g][kl] == time_[l]) ? 1 : 0);   // jumps with u <= T_l
        double mpart = -ex_[l] * CumA[g][kc * q + a];
        if (kind_[l] == 0 && kl < ju_[g].size() && ju_[g][kl] == time_[l]) mpart += Fg[g][kl * q + a] * s0i_[g][kl];
        r[a] += v + w_[l] * mpart;
      }
    }
  }

  // The influence of the baseline hazard at fixed coefficients (see BaselineParts in fg_ij.hpp): the derivative of every
  // increment d_j / S0_j at x = 0 and offset 0 in the case weights, with the estimation of the censoring model (itilde, the
  // influence of gamma-hat), by the expansion of score_residuals with the covariate replaced by 1 / S0_j and no centring.
  // EXTENSION (ADR-013, ADR-036, project rule 10(c)).
  void baseline_influence(const std::vector<double>& beta, const std::vector<double>& itilde, BaselineParts& out) const {
    const std::size_t p = p_, pc = pc_;
    double c;
    const std::vector<double> e = scaled_risk(beta, nullptr, c);
    Sums S;
    risk_sums(e, S);
    const double back = std::exp(-c);
    std::size_t M = 0;
    for (std::size_t s = 0; s < ns_; ++s) M += et_[s].size();
    out.plan(et_);
    out.dl.assign(M, 0.0);
    out.E.assign(M * p, 0.0);
    out.dH.assign(n_ * out.R, 0.0);
    std::vector<double> one(n_), Cmat(pc), Fd;
    std::size_t slot = 0;
    for (std::size_t s = 0; s < ns_; ++s)
      for (std::size_t j = 0; j < et_[s].size(); ++j, ++slot) {
        const double s0 = S.S0[s][j], f = ed_[s][j] / s0;
        out.dl[slot] = f * back;
        for (std::size_t a = 0; a < p; ++a) out.E[slot * p + a] = S.S1[s][j * p + a] / s0;
        if (out.col[slot] < 0) continue;
        const std::size_t col = static_cast<std::size_t>(out.col[slot]);
        std::fill(one.begin(), one.end(), 0.0);
        for (std::size_t k : sk_[s]) {
          const bool here = jle_[k] <= j;                               // competing subject past its event
          const double a = here ? (kind_[k] == 2 ? rget(k, j) : 0.0) : 1.0;
          double v = -e[k] * f * a;
          if (kind_[k] == 1 && time_[k] == et_[s][j]) v += 1.0;
          one[k] = w_[k] * v / s0;
        }
        std::fill(Cmat.begin(), Cmat.end(), 0.0);
        std::vector<std::vector<double>> Fg(ng_), CumA(ng_);
        for (std::size_t g = 0; g < ng_; ++g) Fg[g].assign(ju_[g].size() + 1, 0.0);
        for (std::size_t k : sk_[s]) {
          if (kind_[k] != 2 || jle_[k] > j) continue;
          const std::size_t g = grp_[k], kend = kj_[s][g][j];
          const double cv = w_[k] * e[k] * ex_[k] * f * rget(k, j) / s0;
          const double dL = cumL_[g][kend] - cumL_[g][ks_[k]];
          for (std::size_t b = 0; b < pc; ++b)
            Cmat[b] += cv * dL * Z_[k * pc + b];
          Fg[g][ks_[k]] += cv;
        }
        for (std::size_t g = 0; g < ng_; ++g) {
          const std::size_t K = ju_[g].size();
          CumA[g].assign(K + 1, 0.0);
          double run = 0.0;
          for (std::size_t kk = 0; kk < K; ++kk) {
            run = kk < kj_[s][g][j] ? run + Fg[g][kk] : 0.0;               // the event time t_j ends every interval (X_i, t_j) of the group
            Fg[g][kk] = run;
            if (run == 0.0) { CumA[g][kk + 1] = CumA[g][kk]; continue; }
            for (std::size_t b = 0; b < pc; ++b) Cmat[b] -= run * dh_[g][kk * pc + b];
            CumA[g][kk + 1] = CumA[g][kk] + run * dl_[g][kk] * s0i_[g][kk];
          }
        }
        for (std::size_t l : act_) {
          const std::size_t g = grp_[l], kl = ks_[l];
          const bool jump = kl < ju_[g].size() && ju_[g][kl] == time_[l];
          double v = 0.0;
          for (std::size_t b = 0; b < pc; ++b) v += Cmat[b] * itilde[l * pc + b];
          double mpart = -ex_[l] * CumA[g][kl + (jump ? 1 : 0)];
          if (kind_[l] == 0 && jump) mpart += Fg[g][kl] * s0i_[g][kl];
          out.dH[l * out.R + col] += (one[l] + v + w_[l] * mpart) * back;
        }
      }
  }

  // event times of the cause in stratum s (distinct, increasing)
  const std::vector<double>& event_times(std::size_t s) const { return et_[s]; }
  std::size_t n_strata() const { return ns_; }
  // The fitted censoring model (used by the weighted direct CIF estimator, directcif_weighted.hpp): number of censoring groups, the
  // Breslow jump times of group g, the cumulative hazard after k jumps (cumL(g)[0] = 0) and exp(z_i gamma) of subject i
  // (defined for the subjects with a positive case weight).
  std::size_t n_groups() const { return ng_; }
  const std::vector<double>& cens_jumps(std::size_t g) const { return ju_[g]; }
  // on the scale of the model (Lambda_g and exp(z_i gamma)), not on the inner one: the callers combine them with their own exp(z_i gamma)
  std::vector<double> cens_cumhaz(std::size_t g) const {
    std::vector<double> L(cumL_[g]);
    for (double& v : L) v *= std::exp(-cmax_);
    return L;
  }
  double cens_risk(std::size_t i) const { return std::exp(theta_[i]); }

 private:
  static constexpr std::size_t kCacheMax = 12000000;     // doubles (96 MB)
  struct Sums { std::vector<std::vector<double>> S0, S1; };

  double rij(std::size_t k, std::size_t j) const {
    const std::size_t s = str_[k], g = grp_[k];
    if (et_[s][j] > last_[g]) return 0.0;      // Lambda_g is unknown after the last observation of the group (as finegray_scan.hpp)
    return std::exp(-ex_[k] * (cumL_[g][kj_[s][g][j]] - cumL_[g][ks_[k]]));
  }
  double rget(std::size_t k, std::size_t j) const { return cached_ ? cache_[roff_[k] + j - jle_[k]] : rij(k, j); }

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

  // S0_j, S1_j at every event time: subjects still under observation by a backward scan, competing subjects (X_i < t_j)
  // with the weight r_ij of the censoring model
  void risk_sums(const std::vector<double>& e, Sums& S) const {
    const std::size_t p = p_;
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
      std::vector<double> run1(p, 0.0);
      double run0 = 0.0;
      std::size_t i = b.size();
      for (std::size_t jj = m; jj-- > 0;) {
        while (i > 0 && time_[b[i - 1]] >= et_[s][jj]) {
          const std::size_t k = b[--i];
          const double v = w_[k] * e[k];
          const double* x = X_ + k * p;
          run0 += v;
          for (std::size_t a = 0; a < p; ++a) run1[a] += v * x[a];
        }
        S0[jj] = run0;
        for (std::size_t a = 0; a < p; ++a) S1[jj * p + a] = run1[a];
      }
      for (std::size_t k : b) {
        if (kind_[k] != 2) continue;
        const double* x = X_ + k * p;
        for (std::size_t j = jle_[k]; j < m; ++j) {
          const double v = w_[k] * e[k] * rget(k, j);
          S0[j] += v;
          for (std::size_t a = 0; a < p; ++a) S1[j * p + a] += v * x[a];
        }
      }
    }
  }

  std::size_t n_, p_, pc_;
  const double* time_;
  const double* X_;
  const double* Z_;
  std::vector<double> w_, off_;
  std::vector<std::size_t> str_, grp_;
  std::vector<int> kind_;                                   // 0 censored, 1 interest, 2 competing
  std::vector<double> theta_, ex_;                          // z_i gamma and exp(z_i gamma - cmax_)
  double cmax_ = 0.0;                                       // largest z_i gamma
  std::vector<std::size_t> jle_, ks_;                       // event times <= X_i in the stratum; censoring jumps < X_i in the group
  std::size_t ns_ = 1, ng_ = 1, nev_ = 0;
  std::vector<std::size_t> act_;
  std::vector<std::vector<std::size_t>> sk_;
  std::vector<std::vector<double>> et_, ed_;
  std::vector<double> last_;                                        // last observation of every censoring group
  std::vector<std::vector<double>> ju_, dl_, s0i_, cumL_, dh_;   // censoring jumps, dLambda, 1/S0c, Lambda after k jumps, dH1
  std::vector<std::vector<std::vector<std::size_t>>> kj_;   // [stratum][group][j]: jumps before the event time t_j
  std::vector<std::size_t> roff_;
  std::vector<double> cache_;
  bool cached_ = false;
};

}  // namespace survcore
