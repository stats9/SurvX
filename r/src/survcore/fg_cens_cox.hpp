// survcore: Fine-Gray model without delayed entry when the censoring distribution depends on covariates (ADR-013, plan R8
// step 1). The weights of the competing-event subjects are
//     r_ij = G_i(t_j-) / G_i(X_i-),      G_i(t) = exp(-exp(z_i gamma) Lambda_g(t)),
// with a Cox model for the censoring time (Breslow baseline Lambda_g, one baseline per censoring group g, coefficients gamma
// common to the groups) instead of the Kaplan-Meier estimate of the scan (finegray_scan.hpp). Within a class of
// competing subjects with the same stratum, censoring group and value of z_i gamma the weights are a product: with a fixed event time t_0
// between X_i and t_j, r_ij = exp(-e_c [Lambda(t_0-) - Lambda(X_i-)]) exp(-e_c [Lambda(t_j-) - Lambda(t_0-)]), e_c = exp(z gamma). The sums over
// subjects and event times therefore take O(C m_s p + n p) operations per evaluation (C classes, m_s event times of the stratum): linear in the
// size of the data for a categorical censoring covariate, O(n_c m_s p) without the product for a continuous one (every competing subject its own
// class). The event times are taken in blocks of kW, t_0 is the first time of a block; all exponents are negative, so nothing overflows.
// Within a block most classes have a small y = e_c Delta, Delta = Lambda(last time-) - Lambda(t_0-). With y <= kX = 0.1 the power series of exp up to the
// power 9 is exact to rounding (remainder below 0.1^10 / 10! = 3e-17), and
//   sum_c a_c exp(-e_c d_j) = sum_k (-d_j / Delta)^k / k! sum_c a_c y_c^k,   sum_j h_j exp(-e_c d_j) = sum_k y_c^k sum_j h_j (-d_j / Delta)^k / k!
// take kTerms operations per class and block instead of kW. A numerical device only.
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
#include "exp_nonpos.hpp"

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
    build_classes();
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
      for (std::size_t j = jle_[k]; j < et.size(); ++j) { push(k, prev, et[j], 0, w_[k] * rij(k, j)); prev = et[j]; }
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
      std::vector<double> P(m + 1, 0.0), f(padded(m), 0.0);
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
      std::vector<double> more(sk_[s].size(), 0.0);                 // sum over t_j > X_k of f_j r_kj of the competing subjects
      tails(s, 1, f, false, nullptr, [&](std::size_t pos, const double* U0, const double*) { more[pos] = U0[0]; });
      for (std::size_t pos = 0; pos < sk_[s].size(); ++pos) {
        const std::size_t k = sk_[s][pos];
        const std::size_t jl = jle_[k];
        const double eb = w_[k] * e[k] * (P[jl] + more[pos]);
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
      for (std::size_t a = 0; a < q; ++a) r[a] *= w_[k];
    }
    // the competing subjects after their own event: columns h(j) = f_j g_b(t_j) (1, a1_j) for every block b of columns
    const std::size_t M = nb * (p + 1);
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::size_t m = et_[s].size();
      if (m == 0 || cls_[s].empty()) continue;
      const std::size_t mp = padded(m);
      std::vector<double> h(M * mp, 0.0);
      for (std::size_t kb = 0; kb < nb; ++kb)
        for (std::size_t j = 0; j < m; ++j) {
          const double fg = pre[s * nb + kb].f[j] * gv(s, j, kb);
          h[kb * (p + 1) * mp + j] = fg;
          for (std::size_t a = 0; a < p; ++a) h[(kb * (p + 1) + 1 + a) * mp + j] = fg * (S.S1[s][j * p + a] / S.S0[s][j]);
        }
      Spread spread{&e, &Fg, nb};
      tails(s, M, h, itilde != nullptr, itilde ? &spread : nullptr, [&](std::size_t pos, const double* U0, const double* U1) {
        const std::size_t k = sk_[s][pos];
        const double* x = X_ + k * p;
        double* r = &res[k * q];
        const double sc = w_[k] * e[k];
        for (std::size_t kb = 0; kb < nb; ++kb) {
          const std::size_t at = kb * (p + 1);
          for (std::size_t a = 0; a < p; ++a) r[kb * p + a] -= sc * (x[a] * U0[at] - U0[at + 1 + a]);
          if (!itilde) continue;
          for (std::size_t a = 0; a < p; ++a) {
            const double u = sc * ex_[k] * (x[a] * U1[at] - U1[at + 1 + a]);
            for (std::size_t b = 0; b < pc; ++b) Cmat[(kb * p + a) * pc + b] += u * Z_[k * pc + b];
          }
        }
      });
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
          const double a = here ? (kind_[k] == 2 ? rij(k, j) : 0.0) : 1.0;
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
          const double cv = w_[k] * e[k] * ex_[k] * f * rij(k, j) / s0;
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
  static constexpr std::size_t kW = 64;                  // event times per block; loops of a fixed length are vectorised at the usual level of optimisation
  static constexpr std::size_t kTerms = 10;              // powers 0 to 9 of the series of exp
  static constexpr double kX = 0.1;
  static void powers(double y, double* v) { v[0] = 1.0; for (std::size_t k = 1; k < kTerms; ++k) v[k] = v[k - 1] * y; }
  // (-d_j / Delta)^k / k! of the event times of a block, 0 where the censoring distribution is unknown: kW values for every k; returns Delta
  static double block_series(const double* L, const double* on, double* z) {
    const double span = L[kW - 1] - L[0], inv = span > 0.0 ? 1.0 / span : 0.0;
    for (std::size_t j = 0; j < kW; ++j) z[j] = on[j];
    for (std::size_t k = 1; k < kTerms; ++k) {
      const double q = -inv / static_cast<double>(k);
      for (std::size_t j = 0; j < kW; ++j) z[k * kW + j] = z[(k - 1) * kW + j] * (q * (L[j] - L[0]));
    }
    return span;
  }
  static std::size_t padded(std::size_t m) { return (m + kW - 1) / kW * kW; }
  // competing subjects of a stratum with the same censoring group and the same z gamma
  struct Class {
    std::size_t g;
    double ex;                                           // exp(z gamma - cmax_)
    std::vector<std::size_t> pos;                        // positions in sk_[s], by increasing time
  };
  // where tails() adds F_g(u), the sums of c_ij over X_i <= u < t_j (see the notation above); nb blocks of columns
  struct Spread { const std::vector<double>* e; std::vector<std::vector<double>>* F; std::size_t nb; };
  struct Sums { std::vector<std::vector<double>> S0, S1; };

  double rij(std::size_t k, std::size_t j) const {
    const std::size_t s = str_[k], g = grp_[k];
    if (et_[s][j] > last_[g]) return 0.0;      // Lambda_g is unknown after the last observation of the group (as finegray_scan.hpp)
    return std::exp(-ex_[k] * (cumL_[g][kj_[s][g][j]] - cumL_[g][ks_[k]]));
  }

  void build_classes() {
    cls_.assign(ns_, {});
    lj_.assign(ns_, std::vector<std::vector<double>>(ng_));
    on_.assign(ns_, std::vector<std::vector<double>>(ng_));
    mg_.assign(ns_, std::vector<std::size_t>(ng_, 0));
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::size_t m = et_[s].size(), mp = padded(m);
      if (m == 0) continue;
      for (std::size_t g = 0; g < ng_; ++g)               // Lambda_g is unknown after the last observation of the group: weight 0 from there on
        mg_[s][g] = static_cast<std::size_t>(std::upper_bound(et_[s].begin(), et_[s].end(), last_[g]) - et_[s].begin());
      std::vector<std::size_t> c;
      for (std::size_t i = 0; i < sk_[s].size(); ++i) {
        const std::size_t k = sk_[s][i];
        if (kind_[k] == 2 && jle_[k] < mg_[s][grp_[k]]) c.push_back(i);
      }
      std::stable_sort(c.begin(), c.end(), [&](std::size_t a, std::size_t b) {
        const std::size_t ka = sk_[s][a], kb = sk_[s][b];
        return grp_[ka] != grp_[kb] ? grp_[ka] < grp_[kb] : ex_[ka] < ex_[kb];
      });
      for (std::size_t i : c) {
        const std::size_t k = sk_[s][i];
        if (cls_[s].empty() || cls_[s].back().g != grp_[k] || cls_[s].back().ex != ex_[k]) cls_[s].push_back({grp_[k], ex_[k], {}});
        cls_[s].back().pos.push_back(i);
        const std::size_t g = grp_[k];
        if (!lj_[s][g].empty()) continue;
        lj_[s][g].assign(mp, 0.0);                        // Lambda_g(t_j-), the last known value repeated
        on_[s][g].assign(mp, 0.0);
        for (std::size_t j = 0; j < mp; ++j) {
          lj_[s][g][j] = cumL_[g][kj_[s][g][std::min(j, mg_[s][g] - 1)]];
          on_[s][g][j] = j < mg_[s][g] ? 1.0 : 0.0;
        }
      }
    }
  }

  // exp(-ex [L_j - from]) for the kW event times of a block, 0 where the censoring distribution is unknown
  static void decay(double ex, const double* L, const double* on, double from, double* D) {
    for (std::size_t j = 0; j < kW; ++j) D[j] = exp_nonpos(-ex * (L[j] - from)) * on[j];
  }

  // For every competing subject i of stratum s and every column h_c (M columns of padded(m) values, 0 after the last event time):
  //   U0_c = sum over t_j > X_i of h_c(j) r_ij,   U1_c = the same with the factor Lambda_g(t_j-) - Lambda_g(X_i-)  (when `moment`),
  // given to visit(position in sk_[s], U0, U1). The sums from the start of a block on are kept per class and carried to the block before it.
  // With `spread` also F_g(u) of the covariate columns, h_(b(p+1)) = f g_b and h_(b(p+1)+1+a) = f g_b a1_a.
  template <class Visit>
  void tails(std::size_t s, std::size_t M, const std::vector<double>& h, bool moment, const Spread* spread, Visit visit) const {
    const std::size_t m = et_[s].size(), mp = padded(m), p = p_;
    std::vector<double> T0(M), T1(M), U0(M), U1(M), A, suf, FJ, start, W, rest, Z, span, H0, H1;
    double y[kTerms];
    double D[kW], E[kW];
    const std::size_t nb = spread ? spread->nb : 0, q = nb * p;
    if (spread) suf.assign(M, 0.0);
    for (std::size_t c0 = 0; c0 < cls_[s].size();) {
      const std::size_t g = cls_[s][c0].g;
      const std::vector<double>&L = lj_[s][g], &on = on_[s][g];
      const std::vector<std::size_t>& kj = kj_[s][g];
      const std::size_t blocks = (mg_[s][g] + kW - 1) / kW;
      std::size_t jmin = m;
      if (spread) {
        FJ.assign(mp * q, 0.0);
        start.assign(ju_[g].size() * q, 0.0);
        W.assign(blocks * kTerms * (p + 1), 0.0);
        rest.assign(blocks * q, 0.0);
      }
      // sums over the event times of every block of h_c(j) (-d_j / Delta)^k / k!, and the same with the factor d_j
      Z.assign(blocks * kTerms * kW, 0.0);
      span.assign(blocks, 0.0);
      H0.assign(blocks * M * kTerms, 0.0);
      H1.assign(moment ? blocks * M * kTerms : 0, 0.0);
      for (std::size_t b = 0; b < blocks; ++b) {
        const std::size_t j0 = b * kW;
        double* z = &Z[b * kTerms * kW];
        span[b] = block_series(&L[j0], &on[j0], z);
        for (std::size_t c = 0; c < M; ++c)
          for (std::size_t k = 0; k < kTerms; ++k) {
            const double *hc = &h[c * mp + j0], *zk = z + k * kW;
            double v = 0.0, v1 = 0.0;
            for (std::size_t j = 0; j < kW; ++j) v += hc[j] * zk[j];
            H0[(b * M + c) * kTerms + k] = v;
            if (!moment) continue;
            for (std::size_t j = 0; j < kW; ++j) v1 += hc[j] * zk[j] * (L[j0 + j] - L[j0]);
            H1[(b * M + c) * kTerms + k] = v1;
          }
      }
      std::size_t c1 = c0;
      for (; c1 < cls_[s].size() && cls_[s][c1].g == g; ++c1) {
        const Class& cl = cls_[s][c1];
        const double ex = cl.ex;
        const std::size_t first = jle_[sk_[s][cl.pos.front()]] / kW;
        jmin = std::min(jmin, jle_[sk_[s][cl.pos.front()]]);
        if (spread) forward(s, cl, *spread->e, blocks, A);          // sums of w e (1, x) r_i(start of the block) over the earlier subjects
        std::fill(T0.begin(), T0.end(), 0.0);
        std::fill(T1.begin(), T1.end(), 0.0);
        std::size_t i = cl.pos.size();
        for (std::size_t b = blocks; b-- > first;) {
          const std::size_t j0 = b * kW;
          const double* Lb = &L[j0];
          const double next = b + 1 < blocks ? L[j0 + kW] : Lb[kW - 1];
          for (; i > 0 && jle_[sk_[s][cl.pos[i - 1]]] >= j0; --i) {  // subjects whose own event is in this block
            const std::size_t k = sk_[s][cl.pos[i - 1]], jl = jle_[k] - j0;
            const double Lx = cumL_[g][ks_[k]], rn = std::exp(-ex * (next - Lx)), dn = next - Lx;
            for (std::size_t j = jl; j < kW; ++j) E[j] = exp_nonpos(-ex * (Lb[j] - Lx)) * on[j0 + j];
            for (std::size_t c = 0; c < M; ++c) {
              const double* hc = &h[c * mp + j0];
              double v = rn * T0[c], v1 = moment ? rn * (T1[c] + dn * T0[c]) : 0.0;
              for (std::size_t j = kW; j-- > jl;) v += hc[j] * E[j];
              if (moment) for (std::size_t j = kW; j-- > jl;) v1 += hc[j] * E[j] * (Lb[j] - Lx);
              U0[c] = v;
              U1[c] = v1;
            }
            visit(cl.pos[i - 1], U0.data(), U1.data());
            if (!spread) continue;
            const double sc = w_[k] * (*spread->e)[k] * ex;
            const double* x = X_ + k * p;
            for (std::size_t c = 0; c < M; ++c) suf[c] = rn * T0[c];
            for (std::size_t j = kW; j-- > jl;) {
              for (std::size_t c = 0; c < M; ++c) suf[c] += h[c * mp + j0 + j] * E[j];
              double* to;
              if (j > jl) to = &FJ[(j0 + j) * q];
              else if (j0 + j < m && ks_[k] < kj[j0 + j]) to = &start[ks_[k] * q];                // the jumps between X_i and the next event time
              else continue;
              for (std::size_t kb = 0; kb < nb; ++kb)
                for (std::size_t a = 0; a < p; ++a) to[kb * p + a] += sc * (x[a] * suf[kb * (p + 1)] - suf[kb * (p + 1) + 1 + a]);
            }
          }
          const double dn = next - Lb[0], rn = std::exp(-ex * dn);
          if (ex * span[b] <= kX) {
            powers(ex * span[b], y);
            if (spread && i > 0) {
              const double* Ab = &A[b * (p + 1)];
              for (std::size_t a = 0; a <= p; ++a)
                for (std::size_t k = 0; k < kTerms; ++k) W[(b * (p + 1) + a) * kTerms + k] += ex * Ab[a] * y[k];
              for (std::size_t kb = 0; kb < nb; ++kb)
                for (std::size_t a = 0; a < p; ++a) rest[b * q + kb * p + a] += ex * rn * (Ab[1 + a] * T0[kb * (p + 1)] - Ab[0] * T0[kb * (p + 1) + 1 + a]);
            }
            for (std::size_t c = 0; c < M; ++c) {
              double v = 0.0, v1 = 0.0;
              for (std::size_t k = 0; k < kTerms; ++k) v += y[k] * H0[(b * M + c) * kTerms + k];
              if (moment) for (std::size_t k = 0; k < kTerms; ++k) v1 += y[k] * H1[(b * M + c) * kTerms + k];
              T1[c] = moment ? rn * (T1[c] + dn * T0[c]) + v1 : 0.0;
              T0[c] = rn * T0[c] + v;
            }
            continue;
          }
          decay(ex, Lb, &on[j0], Lb[0], D);
          if (spread && i > 0) {                                    // the subjects of the class with an earlier event, together
            const double* Ab = &A[b * (p + 1)];
            for (std::size_t c = 0; c < M; ++c) suf[c] = rn * T0[c];
            for (std::size_t j = kW; j-- > 0;) {
              for (std::size_t c = 0; c < M; ++c) suf[c] += h[c * mp + j0 + j] * D[j];
              double* to = &FJ[(j0 + j) * q];
              for (std::size_t kb = 0; kb < nb; ++kb)
                for (std::size_t a = 0; a < p; ++a) to[kb * p + a] += ex * (Ab[1 + a] * suf[kb * (p + 1)] - Ab[0] * suf[kb * (p + 1) + 1 + a]);
            }
          }
          for (std::size_t c = 0; c < M; ++c) {
            const double* hc = &h[c * mp + j0];
            double v[4] = {0.0, 0.0, 0.0, 0.0}, v1[4] = {0.0, 0.0, 0.0, 0.0};
            for (std::size_t j = 0; j < kW; j += 4) for (std::size_t l = 0; l < 4; ++l) v[l] += hc[j + l] * D[j + l];
            if (moment)
              for (std::size_t j = 0; j < kW; j += 4) for (std::size_t l = 0; l < 4; ++l) v1[l] += hc[j + l] * D[j + l] * (Lb[j + l] - Lb[0]);
            T1[c] = moment ? rn * (T1[c] + dn * T0[c]) + ((v1[0] + v1[1]) + (v1[2] + v1[3])) : 0.0;
            T0[c] = rn * T0[c] + ((v[0] + v[1]) + (v[2] + v[3]));
          }
        }
      }
      if (spread) {                                                 // from sums by event time to sums by censoring time
        for (std::size_t b = jmin / kW; b < blocks; ++b) {          // the classes taken by the series: sums over j >= J of h_c(j) (-d_j / Delta)^k / k!
          std::vector<double> to_end(M * kTerms, 0.0);
          const double *w0 = &W[b * (p + 1) * kTerms], *z = &Z[b * kTerms * kW];
          for (std::size_t j = kW; j-- > 0;) {
            for (std::size_t c = 0; c < M; ++c) for (std::size_t k = 0; k < kTerms; ++k) to_end[c * kTerms + k] += h[c * mp + b * kW + j] * z[k * kW + j];
            for (std::size_t kb = 0; kb < nb; ++kb)
              for (std::size_t a = 0; a < p; ++a) {
                const double *e0 = &to_end[kb * (p + 1) * kTerms], *e1 = e0 + (1 + a) * kTerms, *wa = w0 + (1 + a) * kTerms;
                double v = rest[b * q + kb * p + a];
                for (std::size_t k = 0; k < kTerms; ++k) v += wa[k] * e0[k] - w0[k] * e1[k];
                FJ[(b * kW + j) * q + kb * p + a] += v;
              }
          }
        }
        std::vector<double>& F = (*spread->F)[g];
        std::vector<double> run(q);
        for (std::size_t j = jmin; j < mg_[s][g]; ++j) {
          for (std::size_t a = 0; a < q; ++a) run[a] = FJ[j * q + a];
          for (std::size_t u = j > 0 ? kj[j - 1] : 0; u < kj[j]; ++u)
            for (std::size_t a = 0; a < q; ++a) { run[a] += start[u * q + a]; F[u * q + a] += run[a]; }
        }
      }
      c0 = c1;
    }
  }

  // For every block of event times: sums over the subjects of the class with an event before the block of w e (1, x) r_i(t_0), t_0 the first
  // time of the block; (p + 1) values per block.
  void forward(std::size_t s, const Class& cl, const std::vector<double>& e, std::size_t blocks, std::vector<double>& A) const {
    const std::size_t w = p_ + 1;
    A.assign(blocks * w, 0.0);
    const std::vector<double>& L = lj_[s][cl.g];
    std::size_t i = 0;
    for (std::size_t b = jle_[sk_[s][cl.pos.front()]] / kW + 1; b < blocks; ++b) {
      const double L0 = L[b * kW], keep = std::exp(-cl.ex * (L0 - L[(b - 1) * kW]));
      double* to = &A[b * w];
      for (std::size_t a = 0; a < w; ++a) to[a] = A[(b - 1) * w + a] * keep;
      for (; i < cl.pos.size() && jle_[sk_[s][cl.pos[i]]] < b * kW; ++i) {
        const std::size_t k = sk_[s][cl.pos[i]];
        const double v = w_[k] * e[k] * std::exp(-cl.ex * (L0 - cumL_[cl.g][ks_[k]]));
        to[0] += v;
        for (std::size_t a = 0; a < p_; ++a) to[1 + a] += v * X_[k * p_ + a];
      }
    }
  }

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
      if (cls_[s].empty()) continue;
      const std::size_t mp = padded(m);
      std::vector<double> col((p + 1) * mp, 0.0), A;               // the sums of the competing subjects, one column after the other
      double D[kW];
      std::vector<double> B;                                        // for the classes taken by the series: sums of A_a y^k, per block
      double y[kTerms], z[kTerms * kW];
      for (std::size_t ic = 0; ic < cls_[s].size(); ++ic) {
        const Class& cl = cls_[s][ic];
        const std::vector<double>&L = lj_[s][cl.g], &on = on_[s][cl.g];
        const std::size_t blocks = (mg_[s][cl.g] + kW - 1) / kW;
        if (ic == 0 || cls_[s][ic - 1].g != cl.g) B.assign(blocks * (p + 1) * kTerms, 0.0);
        forward(s, cl, e, blocks, A);
        for (std::size_t b = jle_[sk_[s][cl.pos.front()]] / kW + 1; b < blocks; ++b) {
          const double u = cl.ex * (L[(b + 1) * kW - 1] - L[b * kW]);
          if (u <= kX) {
            powers(u, y);
            for (std::size_t a = 0; a <= p; ++a) {
              const double v = A[b * (p + 1) + a];
              double* to = &B[(b * (p + 1) + a) * kTerms];
              for (std::size_t k = 0; k < kTerms; ++k) to[k] += v * y[k];
            }
            continue;
          }
          decay(cl.ex, &L[b * kW], &on[b * kW], L[b * kW], D);
          for (std::size_t a = 0; a <= p; ++a) {
            const double v = A[b * (p + 1) + a];
            double* to = &col[a * mp + b * kW];
            for (std::size_t j = 0; j < kW; ++j) to[j] += v * D[j];
          }
        }
        for (std::size_t at : cl.pos) {                             // every subject in the block of its own event
          const std::size_t k = sk_[s][at], end = (jle_[k] / kW + 1) * kW;
          const double Lx = cumL_[cl.g][ks_[k]], v = w_[k] * e[k];
          const double* x = X_ + k * p;
          for (std::size_t j = jle_[k]; j < end; ++j) {
            const double r = v * (exp_nonpos(-cl.ex * (L[j] - Lx)) * on[j]);
            col[j] += r;
            for (std::size_t a = 0; a < p; ++a) col[(a + 1) * mp + j] += r * x[a];
          }
        }
        if (ic + 1 < cls_[s].size() && cls_[s][ic + 1].g == cl.g) continue;
        for (std::size_t b = 0; b < blocks; ++b) {
          block_series(&L[b * kW], &on[b * kW], z);
          for (std::size_t a = 0; a <= p; ++a)
            for (std::size_t k = 0; k < kTerms; ++k) {
              const double v = B[(b * (p + 1) + a) * kTerms + k];
              double *to = &col[a * mp + b * kW], *zk = z + k * kW;
              for (std::size_t j = 0; j < kW; ++j) to[j] += v * zk[j];
            }
        }
      }
      for (std::size_t j = 0; j < m; ++j) {
        S0[j] += col[j];
        for (std::size_t a = 0; a < p; ++a) S1[j * p + a] += col[(a + 1) * mp + j];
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
  std::vector<std::vector<Class>> cls_;                     // classes of the competing subjects of every stratum
  std::vector<std::vector<std::vector<double>>> lj_, on_;   // [stratum][group]: Lambda_g(t_j-) and 1 where it is known, padded to whole blocks
  std::vector<std::vector<std::size_t>> mg_;                // [stratum][group]: event times with a known Lambda_g
};

}  // namespace survcore
