// survcore: Fine-Gray model with delayed entry in which the censoring distribution AND the entry (truncation) distribution
// depend on covariates (plan R8 step 2; ADR-013 and its addendum). Dense implementation: the risk-set sums are formed over
// all (event time, subject) pairs, O(J n p^2) per evaluation; the influence of every case weight is formed with prefix sums over the event times, O(J (n + J) p^2).
//
// Estimator. Score of Fine & Gray (1999), JASA 94:496-509, Sec. 2-3, with
//   * the case weight a_i = 1 / H(Y_i | z_i) of the case-weighting estimator of Vakulenko-Lagun, Qian, Chiou, Wang & Betensky
//     (2022), Biometrics 78:1390-1401, eqs. (7) and (10) (Y_i the observed time), where H(t | z) = P(L <= t | z) follows a Cox
//     model in REVERSED time (reverse-time hazard of the truncation time given Z, Wang, Ying & Xu 2024, Biometrika 111:789-808,
//     sec. 2; the weight 1 / G(T | Z) of their eq. (3), G from a Cox model for that hazard as in their simulations): the
//     entries l > 0 are the events and the risk set at l is {i : entry_i <= l < time_i}; H(t | z) = exp{-exp(delta'z) sum_{l >= t}
//     dLambda_h(l)} with the Breslow (1974) increments;
//   * for a subject with a competing event, the further factor G(t- | z_i) / G(X_i- | z_i) of Fine & Gray (1999), Sec. 2, with
//     G(t | z) = exp{-exp(gamma'z) Lambda_c(t)} from a Cox model for the censoring time with delayed entry (risk set
//     {entry_i < s <= time_i}; Breslow baseline).
// Without covariates the two factors reduce to the weights of Geskus (2011) (Nelson-Aalen instead of Kaplan-Meier form).
// The combination of the two conditional laws inside the Fine-Gray score, the case weights, the offset and the cluster
// variance are an EXTENSION of these sources (project rule 10(c), ADR-013); the influence of every case weight is the exact
// infinitesimal jackknife: implicit differentiation of the three estimating equations (the two Cox models and the
// weighted score), with the score residuals of the Cox models after Cain & Lange (1984), Biometrics 40:493-499 and Reid &
// Crepeau (1985), Biometrika 72:1-9. Validated against a numerical jackknife that re-fits every nuisance model
// (validation/fg_variance/fgproto_cov.py).
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>
#include "expand.hpp"
#include "linalg.hpp"
#include "newton.hpp"
#include "fg_ij.hpp"

namespace survcore {

// ---- weighted Cox model with Breslow baseline on dense risk sets (events ev[j*n+i], at risk rk[j*n+i], J times) ----------
class DenseCox {
 public:
  DenseCox(std::size_t n, std::size_t q, std::size_t J, const double* Z, const std::vector<double>& v,
           const std::vector<char>& ev, const std::vector<char>& rk)
      : n_(n), q_(q), J_(J), Z_(Z), v_(v), ev_(ev), rk_(rk), d_(J, 0.0) {
    for (std::size_t j = 0; j < J; ++j)
      for (std::size_t i = 0; i < n; ++i) if (ev_[j * n + i]) d_[j] += v_[i];
  }
  // log partial likelihood, gradient, negative Hessian (Newton model of newton_fit)
  void eval(const std::vector<double>& b, Eval& out, bool need_hess) const {
    std::vector<double> eta(n_), r(n_);
    double c = -INFINITY;
    for (std::size_t i = 0; i < n_; ++i) { eta[i] = lin(i, b); c = std::fmax(c, eta[i]); }
    for (std::size_t i = 0; i < n_; ++i) r[i] = std::exp(eta[i] - c);
    out.ll = 0.0;
    out.g.assign(q_, 0.0);
    if (out.H.n != q_) out.H = Mat(q_);
    out.H.zero();
    std::vector<double> s1(q_), E(q_), s2(q_ * q_);
    for (std::size_t j = 0; j < J_; ++j) {
      double s0 = 0.0;
      std::fill(s1.begin(), s1.end(), 0.0);
      std::fill(s2.begin(), s2.end(), 0.0);
      for (std::size_t i = 0; i < n_; ++i) {
        if (rk_[j * n_ + i]) {
          const double w = v_[i] * r[i];
          s0 += w;
          for (std::size_t a = 0; a < q_; ++a) {
            s1[a] += w * Z_[i * q_ + a];
            if (need_hess) for (std::size_t b2 = 0; b2 <= a; ++b2) s2[a * q_ + b2] += w * Z_[i * q_ + a] * Z_[i * q_ + b2];
          }
        }
        if (ev_[j * n_ + i]) {
          out.ll += v_[i] * eta[i];
          for (std::size_t a = 0; a < q_; ++a) out.g[a] += v_[i] * Z_[i * q_ + a];
        }
      }
      out.ll -= d_[j] * (c + std::log(s0));
      for (std::size_t a = 0; a < q_; ++a) {
        E[a] = s1[a] / s0;
        out.g[a] -= d_[j] * E[a];
      }
      if (need_hess)
        for (std::size_t a = 0; a < q_; ++a)
          for (std::size_t b2 = 0; b2 <= a; ++b2) out.H(a, b2) += d_[j] * (s2[a * q_ + b2] / s0 - E[a] * E[b2]);
    }
    if (need_hess)
      for (std::size_t a = 0; a < q_; ++a)
        for (std::size_t b2 = a + 1; b2 < q_; ++b2) out.H(a, b2) = out.H(b2, a);
  }
  // after the fit: Breslow increments, the shifted risk-set sums and the influence of every case weight
  void finish(const std::vector<double>& b) {
    beta_ = b;
    double c = -INFINITY;
    std::vector<double> eta(n_);
    for (std::size_t i = 0; i < n_; ++i) { eta[i] = lin(i, b); c = std::fmax(c, eta[i]); }
    sc_ = std::exp(-c);
    rs_.assign(n_, 0.0);
    for (std::size_t i = 0; i < n_; ++i) rs_[i] = std::exp(eta[i] - c);
    S0_.assign(J_, 0.0);
    S1_.assign(J_ * q_, 0.0);
    dL_.assign(J_, 0.0);
    for (std::size_t j = 0; j < J_; ++j) {
      for (std::size_t i = 0; i < n_; ++i)
        if (rk_[j * n_ + i]) {
          const double w = v_[i] * rs_[i];
          S0_[j] += w;
          for (std::size_t a = 0; a < q_; ++a) S1_[j * q_ + a] += w * Z_[i * q_ + a];
        }
      dL_[j] = d_[j] * sc_ / S0_[j];
    }
    // own event time and risk-set interval of every subject (contiguous in j for both models: the risk set of subject k is
    // the interval of the times that lie in (entry_k, time_k] or [entry_k, time_k))
    evj_.assign(n_, J_);
    lo_.assign(n_, J_);
    hi_.assign(n_, J_);
    for (std::size_t j = 0; j < J_; ++j)
      for (std::size_t i = 0; i < n_; ++i) {
        if (ev_[j * n_ + i]) evj_[i] = j;
        if (rk_[j * n_ + i]) {
          if (lo_[i] == J_) lo_[i] = j;
          hi_[i] = j + 1;
        }
      }
    for (std::size_t i = 0; i < n_; ++i) if (lo_[i] == J_) hi_[i] = J_;
  }
  void set_info(Mat Iinv) { var_ = std::move(Iinv); }
  const std::vector<double>& beta() const { return beta_; }
  const std::vector<double>& dL() const { return dL_; }
  const Mat& var() const { return var_; }
  std::size_t J() const { return J_; }
  // d beta / d v_k (n x q, row k): score residual of subject k times the inverse information (Cain & Lange 1984; Reid &
  // Crepeau 1985)
  void influence_beta(std::vector<double>& dgam) const {
    dgam.assign(n_ * q_, 0.0);
    if (q_ == 0) return;
    std::vector<double> E(J_ * q_), u(q_);
    for (std::size_t j = 0; j < J_; ++j)
      for (std::size_t a = 0; a < q_; ++a) E[j * q_ + a] = S1_[j * q_ + a] / S0_[j];
    for (std::size_t k = 0; k < n_; ++k) {
      std::fill(u.begin(), u.end(), 0.0);
      for (std::size_t j = 0; j < J_; ++j) {
        const double m = (ev_[j * n_ + k] ? 1.0 : 0.0) - (rk_[j * n_ + k] ? d_[j] / S0_[j] * rs_[k] : 0.0);
        if (m == 0.0) continue;
        for (std::size_t a = 0; a < q_; ++a) u[a] += m * (Z_[k * q_ + a] - E[j * q_ + a]);
      }
      for (std::size_t a = 0; a < q_; ++a) {
        double t = 0.0;
        for (std::size_t b2 = 0; b2 < q_; ++b2) t += var_(a, b2) * u[b2];
        dgam[k * q_ + a] = t;
      }
    }
  }
  // The derivative of the Breslow increment j with respect to the case weight v_k is
  //   dL_j / d v_k = sc * { ev_jk / S0_j - rk_jk d_j rs_k / S0_j^2 - d_j / S0_j^2 sum_a dgam_ka S1_ja }
  // (event term, risk-set term over the interval [lo_k, hi_k), term through the coefficients). Hence a linear functional
  // F_k(w) = sum_j w_j dL_j / d v_k needs only the prefix sums P of w_j d_j / S0_j^2 and the vector g_a = sum_j w_j d_j S1_ja /
  // S0_j^2, both formed once per w in O(J); each subject then costs O(q).
  struct Functional {
    std::vector<double> P, g;
  };
  void prepare(const double* w, Functional& f) const {
    f.P.assign(J_ + 1, 0.0);
    f.g.assign(q_, 0.0);
    for (std::size_t j = 0; j < J_; ++j) {
      const double c = w[j] * d_[j] / (S0_[j] * S0_[j]);
      f.P[j + 1] = f.P[j] + c;
      for (std::size_t a = 0; a < q_; ++a) f.g[a] += c * S1_[j * q_ + a];
    }
  }
  double functional(std::size_t k, const double* w, const Functional& f, const std::vector<double>& dgam) const {
    double t = evj_[k] < J_ ? w[evj_[k]] / S0_[evj_[k]] : 0.0;
    t -= rs_[k] * (f.P[hi_[k]] - f.P[lo_[k]]);
    for (std::size_t a = 0; a < q_; ++a) t -= dgam[k * q_ + a] * f.g[a];
    return sc_ * t;
  }

 private:
  double lin(std::size_t i, const std::vector<double>& b) const {
    double s = 0.0;
    for (std::size_t a = 0; a < q_; ++a) s += Z_[i * q_ + a] * b[a];
    return s;
  }
  std::size_t n_, q_, J_;
  const double* Z_;
  const std::vector<double>& v_;
  const std::vector<char>& ev_;
  const std::vector<char>& rk_;
  std::vector<double> d_, beta_, rs_, S0_, S1_, dL_;
  std::vector<std::size_t> evj_, lo_, hi_;
  double sc_ = 1.0;
  Mat var_;
};

class FineGrayCovEntry {
 public:
  // status 0 censored, `interest` the event of interest, other codes competing; entry < time (entry > 0 means observed
  // late entry); Zc (n x pc) censoring covariates, Zt (n x pt) entry covariates (pt = 0: marginal entry law); weights and
  // offset may be null. ok() false after construction means a nuisance fit failed (see error()).
  FineGrayCovEntry(std::size_t n, std::size_t p, std::size_t pc, std::size_t pt, const double* time, const int* status,
                   const double* entry, const double* X, const double* Zc, const double* Zt, int interest,
                   const double* weights, const double* offset, int max_iter, double tol)
      : n_(n), p_(p), pc_(pc), pt_(pt), time_(time), X_(X), Zc_(Zc), Zt_(Zt), entry_(entry), v_(n, 1.0), off_(n, 0.0),
        st_(n, 0), ve_(n, 0.0), a_(n, 1.0), ezc_(n, 1.0), kcx_(n, 0), khx_(n, 0), tail_(n, 0.0), ezh_(n, 1.0) {
    for (std::size_t i = 0; i < n; ++i) {
      if (weights) v_[i] = weights[i];
      if (offset) off_[i] = offset[i];
      st_[i] = status[i] == 0 ? 0 : (status[i] == interest ? 1 : 2);
    }
    // ---- event times of the cause ----
    std::vector<double> te;
    for (std::size_t i = 0; i < n; ++i) if (st_[i] == 1 && v_[i] > 0.0) te.push_back(time[i]);
    std::sort(te.begin(), te.end());
    te.erase(std::unique(te.begin(), te.end()), te.end());
    et_ = te;
    if (et_.empty()) { err_ = -3; return; }
    const double tmax = et_.back();
    for (std::size_t i = 0; i < n; ++i) if (st_[i] == 1 && v_[i] > 0.0) ++nev_;
    // ---- censoring model with entry: events censorings, risk set entry < s <= time ----
    {
      std::vector<double> cj;
      for (std::size_t i = 0; i < n; ++i) if (st_[i] == 0 && v_[i] > 0.0) cj.push_back(time[i]);
      std::sort(cj.begin(), cj.end());
      cj.erase(std::unique(cj.begin(), cj.end()), cj.end());
      cj_ = cj;
      const std::size_t J = cj.size();
      evc_.assign(J * n, 0);
      rkc_.assign(J * n, 0);
      for (std::size_t j = 0; j < J; ++j)
        for (std::size_t i = 0; i < n; ++i) {
          evc_[j * n + i] = (st_[i] == 0 && v_[i] > 0.0 && time[i] == cj[j]) ? 1 : 0;
          rkc_[j * n + i] = (entry[i] < cj[j] && cj[j] <= time[i]) ? 1 : 0;
        }
      cox_c_.reset(new DenseCox(n, pc, J, Zc, v_, evc_, rkc_));
      if (J > 0 && !fit_cox(*cox_c_, pc, max_iter, tol)) { err_ = -4; return; }
      if (J == 0) {                                                 // nobody is censored: every weight G is 1
        Mat none(pc);
        none.zero();
        cox_c_->finish(std::vector<double>(pc, 0.0));
        cox_c_->set_info(std::move(none));
      }
    }
    // ---- entry model in reversed time: events = entries > 0, risk set entry <= l < time ----
    {
      std::vector<double> lj;
      for (std::size_t i = 0; i < n; ++i) if (entry[i] > 0.0 && v_[i] > 0.0) lj.push_back(entry[i]);
      std::sort(lj.begin(), lj.end());
      lj.erase(std::unique(lj.begin(), lj.end()), lj.end());
      lj_ = lj;
      const std::size_t J = lj.size();
      if (J == 0 && pt > 0) { err_ = -2; return; }
      evh_.assign(J * n, 0);
      rkh_.assign(J * n, 0);
      for (std::size_t j = 0; j < J; ++j)
        for (std::size_t i = 0; i < n; ++i) {
          evh_[j * n + i] = (entry[i] > 0.0 && v_[i] > 0.0 && entry[i] == lj[j]) ? 1 : 0;
          rkh_[j * n + i] = (entry[i] <= lj[j] && lj[j] < time[i]) ? 1 : 0;
        }
      cox_h_.reset(new DenseCox(n, pt, J, Zt, v_, evh_, rkh_));
      if (J > 0 && !fit_cox(*cox_h_, pt, max_iter, tol)) { err_ = -4; return; }
      if (J == 0) cox_h_->finish(std::vector<double>(pt, 0.0));
    }
    // ---- weights ----
    cumc_.assign(cj_.size() + 1, 0.0);
    for (std::size_t j = 0; j < cj_.size(); ++j) cumc_[j + 1] = cumc_[j] + cox_c_->dL()[j];
    cumh_.assign(lj_.size() + 1, 0.0);
    for (std::size_t j = 0; j < lj_.size(); ++j) cumh_[j + 1] = cumh_[j] + cox_h_->dL()[j];
    for (std::size_t i = 0; i < n; ++i) {
      double sc = 0.0, sh = 0.0;
      for (std::size_t a = 0; a < pc; ++a) sc += Zc[i * pc + a] * cox_c_->beta()[a];
      for (std::size_t a = 0; a < pt; ++a) sh += Zt[i * pt + a] * cox_h_->beta()[a];
      ezc_[i] = std::exp(sc);
      ezh_[i] = std::exp(sh);
      kcx_[i] = static_cast<std::size_t>(std::lower_bound(cj_.begin(), cj_.end(), time[i]) - cj_.begin());
      khx_[i] = static_cast<std::size_t>(std::lower_bound(lj_.begin(), lj_.end(), time[i]) - lj_.begin());
      tail_[i] = cumh_.back() - cumh_[khx_[i]];
      a_[i] = std::exp(ezh_[i] * tail_[i]);                       // 1 / H(Y_i | z_i)
      ve_[i] = v_[i] * a_[i];
      if (!std::isfinite(ve_[i])) { err_ = -4; return; }
    }
    const std::size_t m = et_.size();
    kct_.assign(m, 0);
    for (std::size_t j = 0; j < m; ++j) kct_[j] = static_cast<std::size_t>(std::lower_bound(cj_.begin(), cj_.end(), et_[j]) - cj_.begin());
    comp_.assign(n, 0);
    for (std::size_t i = 0; i < n; ++i) comp_[i] = (st_[i] == 2 && v_[i] > 0.0 && time[i] < tmax) ? 1 : 0;
    dj_.assign(m, 0.0);
    for (std::size_t i = 0; i < n; ++i)
      if (st_[i] == 1 && v_[i] > 0.0) dj_[static_cast<std::size_t>(std::lower_bound(et_.begin(), et_.end(), time[i]) - et_.begin())] += ve_[i];
  }

  FineGrayCovEntry(const FineGrayCovEntry&) = delete;
  FineGrayCovEntry& operator=(const FineGrayCovEntry&) = delete;
  int error() const { return err_; }
  std::size_t n_events() const { return nev_; }
  // The weighted counting-process rows of the case-weighted data (used by time_effects()): the original row (0, time_i] of weight
  // v_i / H(Y_i | z_i) (the risk set ignores the entry, see the header), then for a competing event the rows (t_(j-1), t_j] of the
  // event times t_j > time_i of the cause with the weight times G(t_j- | z_i) / G(time_i- | z_i); weight 0 rows are left out, the
  // original rows first, then the extra rows in subject order.
  void expand(FGRows& out) const {
    auto push = [&](std::size_t id, double a, double b, int s, double w) {
      if (!(w > 0) || !(b > a)) return;
      out.id.push_back(static_cast<int>(id)); out.start.push_back(a); out.stop.push_back(b); out.status.push_back(s); out.w.push_back(w);
    };
    for (std::size_t i = 0; i < n_; ++i) if (v_[i] > 0.0) push(i, 0.0, time_[i], st_[i] == 1 ? 1 : 0, ve_[i]);
    for (std::size_t i = 0; i < n_; ++i) {
      if (!comp_[i]) continue;
      double prev = time_[i];
      for (std::size_t j = static_cast<std::size_t>(std::upper_bound(et_.begin(), et_.end(), time_[i]) - et_.begin()); j < et_.size(); ++j) {
        push(i, prev, et_[j], 0, ve_[i] * qji(j, i));
        prev = et_[j];
      }
    }
  }
  const DenseCox& cens() const { return *cox_c_; }
  const DenseCox& trunc() const { return *cox_h_; }
  const std::vector<double>& entry_weight() const { return a_; }        // 1 / H(Y_i | z_i)
  // The censoring model with entry (used by the weighted direct CIF estimator, directcif_weighted.hpp): Breslow jump times, the
  // cumulative hazard after k jumps (cens_cumhaz()[0] = 0) and exp(z_i gamma) of every subject.
  const std::vector<double>& cens_jumps() const { return cj_; }
  const std::vector<double>& cens_cumhaz() const { return cumc_; }
  const std::vector<double>& cens_risk() const { return ezc_; }

  void eval(const std::vector<double>& beta, Eval& out, bool need_hess) const {
    const std::size_t p = p_, m = et_.size();
    out.ll = 0.0;
    out.g.assign(p, 0.0);
    if (out.H.n != p) out.H = Mat(p);
    out.H.zero();
    std::vector<double> eta(n_), r(n_);
    double c = -INFINITY;
    for (std::size_t i = 0; i < n_; ++i) {
      double s = off_[i];
      for (std::size_t a = 0; a < p; ++a) s += X_[i * p + a] * beta[a];
      eta[i] = s;
      if (ve_[i] > 0.0) c = std::fmax(c, s);
    }
    for (std::size_t i = 0; i < n_; ++i) r[i] = ve_[i] > 0.0 ? std::exp(eta[i] - c) : 0.0;
    for (std::size_t i = 0; i < n_; ++i)
      if (st_[i] == 1 && ve_[i] > 0.0) {
        out.ll += ve_[i] * eta[i];
        for (std::size_t a = 0; a < p; ++a) out.g[a] += ve_[i] * X_[i * p + a];
      }
    std::vector<double> s1(p), E(p), s2(p * p);
    for (std::size_t j = 0; j < m; ++j) {
      double s0 = 0.0;
      std::fill(s1.begin(), s1.end(), 0.0);
      std::fill(s2.begin(), s2.end(), 0.0);
      for (std::size_t i = 0; i < n_; ++i) {
        if (ve_[i] <= 0.0) continue;
        const double q = qji(j, i);
        if (q == 0.0) continue;
        const double w = q * ve_[i] * r[i];
        s0 += w;
        for (std::size_t a = 0; a < p; ++a) {
          s1[a] += w * X_[i * p + a];
          if (need_hess) for (std::size_t b = 0; b <= a; ++b) s2[a * p + b] += w * X_[i * p + a] * X_[i * p + b];
        }
      }
      out.ll -= dj_[j] * (c + std::log(s0));
      for (std::size_t a = 0; a < p; ++a) { E[a] = s1[a] / s0; out.g[a] -= dj_[j] * E[a]; }
      if (need_hess)
        for (std::size_t a = 0; a < p; ++a)
          for (std::size_t b = 0; b <= a; ++b) out.H(a, b) += dj_[j] * (s2[a * p + b] / s0 - E[a] * E[b]);
    }
    if (need_hess)
      for (std::size_t a = 0; a < p; ++a)
        for (std::size_t b = a + 1; b < p; ++b) out.H(a, b) = out.H(b, a);
  }

  // Breslow baseline cumulative subdistribution hazard at covariate value zref (null = 0), offset 0 (Fine & Gray 1999, Sec. 5)
  void baseline(const std::vector<double>& beta, const double* zref, std::vector<double>& time, std::vector<double>& cumhaz) const {
    const std::size_t p = p_, m = et_.size();
    std::vector<double> eta(n_);
    double c = -INFINITY;
    for (std::size_t i = 0; i < n_; ++i) {
      double s = off_[i];
      for (std::size_t a = 0; a < p; ++a) s += (X_[i * p + a] - (zref ? zref[a] : 0.0)) * beta[a];
      eta[i] = s;
      if (ve_[i] > 0.0) c = std::fmax(c, s);
    }
    double H = 0.0;
    for (std::size_t j = 0; j < m; ++j) {
      double s0 = 0.0;
      for (std::size_t i = 0; i < n_; ++i) {
        if (ve_[i] <= 0.0) continue;
        const double q = qji(j, i);
        if (q != 0.0) s0 += q * ve_[i] * std::exp(eta[i] - c);
      }
      H += dj_[j] / s0 * std::exp(-c);
      time.push_back(et_[j]);
      cumhaz.push_back(H);
    }
  }

  // v_k d U / d v_k for every case weight k (n x p, row-major): the influence of beta-hat is V times a row (V inverse information).
  // dU/dv_k = sum_{i event} dve_i(k) (x_i - E_j(i)) - sum_j dj_j (dS1_jk - dS0_jk E_j) / S0_j, where dve_i(k) is the derivative of
  // the case weight of subject i and dS0, dS1 those of the weighted risk-set sums. Both depend on k through (i) the delta of
  // the own weight, (ii) the coefficients of the two Cox models (dgh_k, dgc_k) and (iii) sums of the derivatives of their
  // Breslow increments over ranges of times. (iii) is a linear functional of dL / d v_k (DenseCox::functional), so the sums over
  // subjects are formed once per event time j and each k costs O(P (P + q)): O(m (n + J) P^2 + n m P (P + q)) in all, with
  // memory O(n P + J P), instead of O(n^2 m) (the earlier form formed the n x m weights for every k).
  void score_residuals(const std::vector<double>& beta, std::vector<double>& res) const {
    const std::size_t p = p_, m = et_.size();
    std::vector<std::size_t> src(p);
    for (std::size_t a = 0; a < p; ++a) src[a] = a;
    const std::vector<double> mult(p * m, 1.0);
    score_residuals_design(beta, p, src.data(), mult.data(), res, true);
  }

  // The same for a design that changes with time, as in a model with time-varying effects: the covariate a of the model at the
  // j-th event time t_j is x_{i, src[a]} mult[a * m + j] (m the number of event times of the cause); beta then has P elements, and
  // the Fine-Gray score is that of the Cox model on the data split at the event times with the products x B(t). The linear predictor
  // at t_j is offset_i + sum_a z_ia(t_j) beta_a, and the sums over the risk set are formed with it at every event time (the
  // weights q_ji and 1 / H do not depend on beta). EXTENSION of the sources (project rule 10(c)): the time-varying design only
  // changes the covariate and the linear predictor inside the sums of the score, and not the derivation of the influence.
  void score_residuals_design(const std::vector<double>& beta, std::size_t P, const std::size_t* src, const double* mult,
                              std::vector<double>& res, bool fixed_design = false) const {
    const std::size_t n = n_, p0 = p_, m = et_.size(), Jc = cj_.size(), Jh = lj_.size(), pc = pc_, pt = pt_, P1 = P + 1;
    auto Z = [&](std::size_t i, std::size_t a, std::size_t j) { return X_[i * p0 + src[a]] * mult[a * m + j]; };
    std::vector<double> dgc, dgh;
    cox_c_->influence_beta(dgc);
    cox_h_->influence_beta(dgh);
    // risk factors exp(eta_ij - c_j) of event time j (c_j over the subjects with positive weight)
    std::vector<double> r(n);
    bool have_risk = false;                                          // fixed design: the factors do not depend on j
    auto risk = [&](std::size_t j) {
      if (fixed_design && have_risk) return;
      have_risk = true;
      double c = -INFINITY;
      for (std::size_t i = 0; i < n; ++i) {
        double s = off_[i];
        for (std::size_t a = 0; a < P; ++a) s += Z(i, a, j) * beta[a];
        r[i] = s;
        if (ve_[i] > 0.0) c = std::fmax(c, s);
      }
      for (std::size_t i = 0; i < n; ++i) r[i] = std::exp(r[i] - c);
    };
    std::vector<double> S0(m, 0.0), E(m * P, 0.0);
    for (std::size_t j = 0; j < m; ++j) {
      risk(j);
      std::vector<double> S1(P, 0.0);
      for (std::size_t i = 0; i < n; ++i) {
        if (ve_[i] <= 0.0) continue;
        const double w = qji(j, i) * ve_[i] * r[i];
        if (w == 0.0) continue;
        S0[j] += w;
        for (std::size_t a = 0; a < P; ++a) S1[a] += w * Z(i, a, j);
      }
      for (std::size_t a = 0; a < P; ++a) E[j * P + a] = S1[a] / S0[j];
    }
    res.assign(n * P, 0.0);

    // ---- part 1: sum over the event subjects i of dve_i(k) (z_i(t_i) - E_j(i)) ----
    {
      std::vector<double> xt(n * P, 0.0), Me(pt * P, 0.0);
      std::vector<std::vector<double>> Wb(P, std::vector<double>(Jh + 1, 0.0)), Wc(P, std::vector<double>(Jh, 0.0));
      for (std::size_t i = 0; i < n; ++i) {
        if (!(st_[i] == 1 && v_[i] > 0.0)) continue;
        const std::size_t j = static_cast<std::size_t>(std::lower_bound(et_.begin(), et_.end(), time_[i]) - et_.begin());
        const double ce = ve_[i] * ezh_[i];
        for (std::size_t a = 0; a < P; ++a) {
          xt[i * P + a] = Z(i, a, j) - E[j * P + a];
          for (std::size_t cc = 0; cc < pt; ++cc) Me[cc * P + a] += ce * tail_[i] * Zt_[i * pt + cc] * xt[i * P + a];
          Wb[a][khx_[i]] += ce * xt[i * P + a];
        }
      }
      std::vector<DenseCox::Functional> F(P);
      for (std::size_t a = 0; a < P; ++a) {
        double run = 0.0;
        for (std::size_t l = 0; l < Jh; ++l) { run += Wb[a][l]; Wc[a][l] = run; }
        cox_h_->prepare(Wc[a].data(), F[a]);
      }
      for (std::size_t k = 0; k < n; ++k) {
        const bool ev = st_[k] == 1 && v_[k] > 0.0;
        for (std::size_t a = 0; a < P; ++a) {
          double t = cox_h_->functional(k, Wc[a].data(), F[a], dgh);
          for (std::size_t cc = 0; cc < pt; ++cc) t += dgh[k * pt + cc] * Me[cc * P + a];
          if (ev) t += a_[k] * xt[k * P + a];
          res[k * P + a] = t;
        }
      }
    }

    // ---- part 2: minus the sum over the event times j of dj_j (dS1_jk - dS0_jk E_j) / S0_j ----
    std::vector<double> M1(pt * P1), M3(pc * P1), val(P1), xv(P1);
    std::vector<std::vector<double>> Wb(P1, std::vector<double>(Jh + 1)), W2(P1, std::vector<double>(Jh)),
        Vb(P1, std::vector<double>(Jc + 1)), V3(P1, std::vector<double>(Jc));
    std::vector<DenseCox::Functional> F2(P1), F3(P1);
    for (std::size_t j = 0; j < m; ++j) {
      risk(j);
      std::fill(M1.begin(), M1.end(), 0.0);
      std::fill(M3.begin(), M3.end(), 0.0);
      for (std::size_t a = 0; a < P1; ++a) {
        std::fill(Wb[a].begin(), Wb[a].end(), 0.0);
        std::fill(Vb[a].begin(), Vb[a].end(), 0.0);
      }
      for (std::size_t i = 0; i < n; ++i) {
        const double q = qji(j, i);
        if (q == 0.0) continue;
        const double base = q * r[i] * ve_[i];
        if (base == 0.0) continue;
        xv[0] = 1.0;
        for (std::size_t a = 0; a < P; ++a) xv[a + 1] = Z(i, a, j);
        const double ch = base * ezh_[i];
        const bool bj = comp_[i] && time_[i] < et_[j];
        const double cc = base * ezc_[i], dC = bj ? cumc_[kct_[j]] - cumc_[kcx_[i]] : 0.0;
        for (std::size_t a = 0; a < P1; ++a) {
          for (std::size_t u = 0; u < pt; ++u) M1[u * P1 + a] += ch * tail_[i] * Zt_[i * pt + u] * xv[a];
          Wb[a][khx_[i]] += ch * xv[a];
          if (bj) {
            for (std::size_t u = 0; u < pc; ++u) M3[u * P1 + a] += cc * dC * Zc_[i * pc + u] * xv[a];
            Vb[a][kcx_[i]] += cc * xv[a];
          }
        }
      }
      for (std::size_t a = 0; a < P1; ++a) {
        double run = 0.0;
        for (std::size_t l = 0; l < Jh; ++l) { run += Wb[a][l]; W2[a][l] = run; }
        cox_h_->prepare(W2[a].data(), F2[a]);
        run = 0.0;
        for (std::size_t s = 0; s < Jc; ++s) { run += Vb[a][s]; V3[a][s] = s < kct_[j] ? run : 0.0; }
        cox_c_->prepare(V3[a].data(), F3[a]);
      }
      const double fj = dj_[j] / S0[j];
      for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t a = 0; a < P1; ++a) {
          double t = cox_h_->functional(k, W2[a].data(), F2[a], dgh) - cox_c_->functional(k, V3[a].data(), F3[a], dgc);
          for (std::size_t u = 0; u < pt; ++u) t += dgh[k * pt + u] * M1[u * P1 + a];
          for (std::size_t u = 0; u < pc; ++u) t -= dgc[k * pc + u] * M3[u * P1 + a];
          val[a] = t;
        }
        const double qk = qji(j, k);
        if (qk != 0.0) {
          const double o = qk * r[k] * a_[k];
          val[0] += o;
          for (std::size_t a = 0; a < P; ++a) val[a + 1] += o * Z(k, a, j);
        }
        for (std::size_t a = 0; a < P; ++a) res[k * P + a] -= fj * (val[a + 1] - val[0] * E[j * P + a]);
      }
    }
    // rows in the multiplier of the case weight, v_k dU/dv_k (the influence of subject k in the sandwich, as in fg_ij.hpp and the
    // scan; a constant case weight then leaves the variance unchanged). Correction of 2026-12-03: the rows were dU/dv_k.
    for (std::size_t k = 0; k < n; ++k)
      for (std::size_t a = 0; a < P; ++a) res[k * P + a] *= v_[k];
  }

  // The influence of the baseline hazard at fixed coefficients (see BaselineParts in fg_ij.hpp): the derivative of every
  // increment d_j / S0_j at x = 0 and offset 0 in the case weights, with the estimation of the two Cox models; the terms of
  // score_residuals_design with the covariate replaced by 1 and no centring. EXTENSION (ADR-013, ADR-036, rule 10(c)).
  void baseline_influence(const std::vector<double>& beta, BaselineParts& out) const {
    const std::size_t n = n_, p = p_, m = et_.size(), Jc = cj_.size(), Jh = lj_.size(), pc = pc_, pt = pt_;
    std::vector<double> dgc, dgh, r(n);
    cox_c_->influence_beta(dgc);
    cox_h_->influence_beta(dgh);
    double c = -INFINITY;
    for (std::size_t i = 0; i < n; ++i) {
      double s = off_[i];
      for (std::size_t a = 0; a < p; ++a) s += X_[i * p + a] * beta[a];
      r[i] = s;
      if (ve_[i] > 0.0) c = std::fmax(c, s);
    }
    for (std::size_t i = 0; i < n; ++i) r[i] = std::exp(r[i] - c);
    const double back = std::exp(-c);
    out.plan({et_});
    out.dl.assign(m, 0.0);
    out.E.assign(m * p, 0.0);
    out.dH.assign(n * out.R, 0.0);
    std::vector<double> M1(pt), M3(pc), Me(pt), Wb(Jh + 1), W2(Jh), Vb(Jc + 1), V3(Jc), part1(n);
    DenseCox::Functional F1, F2, F3;
    for (std::size_t j = 0; j < m; ++j) {
      double S0 = 0.0;
      std::vector<double> S1(p, 0.0);
      for (std::size_t i = 0; i < n; ++i) {
        if (ve_[i] <= 0.0) continue;
        const double w = qji(j, i) * ve_[i] * r[i];
        S0 += w;
        for (std::size_t a = 0; a < p; ++a) S1[a] += w * X_[i * p + a];
      }
      for (std::size_t a = 0; a < p; ++a) out.E[j * p + a] = S1[a] / S0;
      out.dl[j] = dj_[j] / S0 * back;
      if (out.col[j] < 0) continue;
      // derivative of d_j (the case weights 1 / H of the events at t_j)
      std::fill(Me.begin(), Me.end(), 0.0);
      std::fill(Wb.begin(), Wb.end(), 0.0);
      for (std::size_t i = 0; i < n; ++i) {
        if (!(st_[i] == 1 && v_[i] > 0.0 && time_[i] == et_[j])) continue;
        const double ce = ve_[i] * ezh_[i];
        for (std::size_t u = 0; u < pt; ++u) Me[u] += ce * tail_[i] * Zt_[i * pt + u];
        Wb[khx_[i]] += ce;
      }
      double run = 0.0;
      for (std::size_t l = 0; l < Jh; ++l) { run += Wb[l]; W2[l] = run; }
      cox_h_->prepare(W2.data(), F1);
      for (std::size_t k = 0; k < n; ++k) {
        double t = cox_h_->functional(k, W2.data(), F1, dgh);
        for (std::size_t u = 0; u < pt; ++u) t += dgh[k * pt + u] * Me[u];
        if (st_[k] == 1 && v_[k] > 0.0 && time_[k] == et_[j]) t += a_[k];
        part1[k] = t;
      }
      // derivative of S0_j
      std::fill(M1.begin(), M1.end(), 0.0);
      std::fill(M3.begin(), M3.end(), 0.0);
      std::fill(Wb.begin(), Wb.end(), 0.0);
      std::fill(Vb.begin(), Vb.end(), 0.0);
      for (std::size_t i = 0; i < n; ++i) {
        const double q = qji(j, i);
        if (q == 0.0) continue;
        const double base = q * r[i] * ve_[i];
        if (base == 0.0) continue;
        const double ch = base * ezh_[i];
        const bool bj = comp_[i] && time_[i] < et_[j];
        const double cc = base * ezc_[i], dC = bj ? cumc_[kct_[j]] - cumc_[kcx_[i]] : 0.0;
        for (std::size_t u = 0; u < pt; ++u) M1[u] += ch * tail_[i] * Zt_[i * pt + u];
        Wb[khx_[i]] += ch;
        if (bj) {
          for (std::size_t u = 0; u < pc; ++u) M3[u] += cc * dC * Zc_[i * pc + u];
          Vb[kcx_[i]] += cc;
        }
      }
      run = 0.0;
      for (std::size_t l = 0; l < Jh; ++l) { run += Wb[l]; W2[l] = run; }
      cox_h_->prepare(W2.data(), F2);
      run = 0.0;
      for (std::size_t s = 0; s < Jc; ++s) { run += Vb[s]; V3[s] = s < kct_[j] ? run : 0.0; }
      cox_c_->prepare(V3.data(), F3);
      for (std::size_t k = 0; k < n; ++k) {
        double t = cox_h_->functional(k, W2.data(), F2, dgh) - cox_c_->functional(k, V3.data(), F3, dgc);
        for (std::size_t u = 0; u < pt; ++u) t += dgh[k * pt + u] * M1[u];
        for (std::size_t u = 0; u < pc; ++u) t -= dgc[k * pc + u] * M3[u];
        const double qk = qji(j, k);
        if (qk != 0.0) t += qk * r[k] * a_[k];
        out.dH[k * out.R + static_cast<std::size_t>(out.col[j])] += v_[k] * (part1[k] / S0 - dj_[j] / (S0 * S0) * t) * back;
      }
    }
  }

  const std::vector<double>& event_times() const { return et_; }

 private:
  // weight of subject i in the risk set at the j-th event time: 1 under observation, G(t- | z_i) / G(X_i- | z_i) after a
  // competing event, 0 otherwise
  double qji(std::size_t j, std::size_t i) const {
    if (time_[i] >= et_[j]) return 1.0;
    if (!comp_[i]) return 0.0;
    return std::exp(-ezc_[i] * (cumc_[kct_[j]] - cumc_[kcx_[i]]));
  }
  static bool fit_cox_impl(DenseCox& m, std::size_t q, int max_iter, double tol) {
    FitResult r = newton_fit(m, std::vector<double>(q, 0.0), max_iter, tol);
    if (r.flags & (FIT_NONFINITE | FIT_INFO_NOT_PD | FIT_MAX_ITER)) return false;
    m.finish(r.beta);
    if (q > 0) m.set_info(r.var);
    return true;
  }
  bool fit_cox(DenseCox& m, std::size_t q, int max_iter, double tol) {
    if (q == 0) { m.finish(std::vector<double>()); return true; }
    if (m.J() == 0) {                                        // no events: the law is the point mass, nothing to estimate
      m.finish(std::vector<double>(q, 0.0));
      Mat z(q);
      z.zero();
      m.set_info(z);
      return true;
    }
    return fit_cox_impl(m, q, max_iter, tol);
  }

  std::size_t n_, p_, pc_, pt_;
  const double* time_;
  const double* X_;
  const double* Zc_;
  const double* Zt_;
  const double* entry_;
  std::vector<double> v_, off_;
  std::vector<int> st_;
  std::vector<double> ve_, a_, ezc_;
  std::vector<std::size_t> kcx_, khx_;
  std::vector<double> tail_, ezh_;
  std::vector<double> et_, cj_, lj_, cumc_, cumh_, dj_;
  std::vector<std::size_t> kct_;
  std::vector<char> comp_, evc_, rkc_, evh_, rkh_;
  std::unique_ptr<DenseCox> cox_c_, cox_h_;
  std::size_t nev_ = 0;
  int err_ = 0;
};

}  // namespace survcore
