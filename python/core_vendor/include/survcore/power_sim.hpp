// SurvX core: power and sample size of a two-group (or one-covariate) survival or competing-risks comparison by simulation of the
// trial and of its planned analysis (plan step R8b, stage 4; docs/R8B_POWER_DESIGN.md section 8).
//
// Generation of the data.
//   * Event times from cause-specific hazards: Beyersmann, Latouche, Buchholz & Schumacher (2009), Stat Med 28:956-971, sec. 3.2
//     (steps 1-4): the time of the first transition is drawn from the all-cause hazard by inversion of its
//     cumulative hazard, and the type of transition with probabilities h_c(T) / sum_c h_c(T); the same algorithm in Beyersmann,
//     Allignol & Schumacher (2012), Competing Risks and Multistate Models with R, sec. 3.2. Piecewise-constant hazards in the time
//     since entry, so the inversion is in closed form on each piece.
//   * Noncompliance and drop-in: the Markov model of Lakatos (1988), Biometrics 44:229-241, sec. 2, in continuous time: a subject
//     is "on the experimental rate" or "on the control rate"; the first moves to the second with the noncompliance hazard and the
//     second to the first with the drop-in hazard, whatever the arm. A switch is one more transition of the multistate algorithm of
//     Beyersmann et al. (2009), after which the subject continues from the switch time with the hazards of the new state.
//   * Subdistribution model (type 2): the control group is generated from its cause-specific hazards as above; the experimental group
//     from its cumulative incidences, as in Fine & Gray (1999), JASA 94:496-509, sec. 5, and Beyersmann, Allignol & Schumacher (2012),
//     sec. 5.3.3: the event of interest with probability p_1 = F_1E(infinity), and its time by inversion of F_1E / p_1, where
//     -log(1 - F_1E(t)) = int_0^t hr(s) d{-log(1 - F_1C(s))} (the subdistribution hazard is hr(t) times that of the control group;
//     constant hr gives F_1E = 1 - (1 - F_1C)^hr, Latouche, Porcher & Chevret 2004, Stat Med 23:3263-3274); the competing event with
//     probability (1 - p_1) F_2C(infinity) / (1 - F_1C(infinity)) and its time from the conditional distribution F_2C / F_2C(infinity)
//     of the control group (extension of the mixture of Fine & Gray 1999 to a given competing incidence, project rule 10(c)); no event
//     otherwise.
//   * Entry uniform over [0, accrual], analysis at accrual + followup (administrative censoring; Schoenfeld 1983, Biometrics 39:499-503,
//     sec. 2.1; Lakatos 1988, sec. 4), loss to follow-up as an independent censoring time with the piecewise-constant loss hazard.
//   * One covariate x ~ N(0, sd_x^2) instead of two groups (Hsieh & Lavori 2000, Control Clin Trials 21:552-560): hazard
//     h_1(t) hr(t)^x, hr per unit of x. Another covariate z = c x* + sqrt(1 - c^2) e with x* the standardised tested covariate (the
//     group indicator, or x / sd_x), e ~ N(0, 1) and c = corr, so that corr(x, z) = c (R^2 = c^2 of Hsieh & Lavori 2000, rho of
//     Latouche et al. 2004, eq. 5); z has no effect on the hazards and enters the analysis model (choice of the design, decision of
//     2026-12-05, docs/R8B_POWER_DESIGN.md S2b).
//   * Strata drawn with probabilities strata_w, each with its own hazards; the analysis is stratified (Lakatos 1988, sec. 4).
//   * Allocation: subject i (0-based) is in the experimental group when floor((i + 1) q) > floor(i q) (bookkeeping: a deterministic
//     sequence with experimental share q in every prefix, so that a larger trial is the smaller one with subjects added).
// Analysis of each simulated trial (test): 0 log-rank test (Mantel 1966; tests.hpp), 1 score test of the Cox model (Cox 1972; with z,
//   the score of the tested coefficient at the fit without it, with the information I11 - I12 I22^-1 I21, Klein & Moeschberger 2003,
//   sec. 8.5, eq. (8.5.3)), 2 Wald test of
//   the Cox model (Efron ties, the default of cox()), 3 Gray's test (Gray 1988; tests.hpp), 4 Wald test of the Fine-Gray model with its
//   robust variance (Fine & Gray 1999, sec. 4; the default of fg()), 5 difference of the restricted mean survival times at tau,
//   z = (mu_hat_1 - mu_hat_0) / sqrt(SE_0^2 + SE_1^2) with the estimator of each arm of power_rmst.hpp (Royston & Parmar 2013,
//   eqs. 6-7: Royston-Parmar model with 3 df, or Kaplan-Meier integration); the direction of the effect is the sign of the
//   design's RMST difference at tau (power_rmst.hpp, pwexp_rmst). Two-sided: |Z| > z_{1 - alpha/2}; one-sided: Z in the direction
//   of the effect beyond z_{1 - alpha}, the direction being that of log hr on the first piece where hr != 1. Power = proportion of
//   rejections; Monte Carlo standard error sqrt(p (1 - p) / nsim), the binomial standard error of a proportion. A trial whose fit fails counts as not rejected.
// Random numbers: the seed of each simulated trial is drawn from the index source (R's generator when installed, else splitmix64 from
//   `seed`); the draws of a trial come from splitmix64 started at its seed (Steele, Lea & Flood 2014), uniforms (k + 0.5) 2^-53 from the
//   top 53 bits. The same trial seeds are used for every n of the sample-size search (common random numbers).
// Sample size (n NaN, power given): the smallest n with simulated power >= power found by doubling (or halving) from n0 and then
//   bisection on whole numbers, each evaluation with the same trial seeds (numerical method).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "survcore/rounding.hpp"
#include "survcore/compare.hpp"
#include "survcore/cox.hpp"
#include "survcore/finegray.hpp"
#include "survcore/power_rmst.hpp"
#include "survcore/summaries.hpp"
#include "survcore/tests.hpp"

namespace survcore {

struct PowerSimDesign {
  int type = 0;          // 0 one event type, 1 cause-specific (cause 1 compared, cause 2 competing), 2 subdistribution
  int test = 0;          // 0 log-rank, 1 Cox score, 2 Cox Wald, 3 Gray, 4 Fine-Gray Wald, 5 RMST difference at tau
  double tau = 0.0;      // horizon of test 5
  int rmst_est = 0;      // estimator of test 5: 0 Royston-Parmar 3 df, 1 Kaplan-Meier
  std::size_t m = 1;     // pieces
  const double* cut = nullptr;      // m start times, cut[0] = 0
  std::size_t ns = 1;               // strata
  const double* sw = nullptr;       // ns shares
  const double* h1 = nullptr;       // ns * m control hazard of the compared cause
  const double* h2 = nullptr;       // ns * m competing hazard (types 1, 2)
  const double* hr = nullptr;       // m hazard ratios (subdistribution hazard ratios for type 2)
  const double* loss = nullptr;     // ns * m or null
  const double* noncomp = nullptr;  // ns * m or null
  const double* dropin = nullptr;   // ns * m or null
  double q = 0.5;                   // experimental share
  double sd_x = std::numeric_limits<double>::quiet_NaN();  // NaN: two groups
  double corr = 0.0;                // correlation of the other covariate z with the tested one (0: no z)
  double accrual = 0.0, followup = 1.0, alpha = 0.05;
  int sides = 2;
};

namespace power_sim_detail {

inline double unif(std::uint64_t& s) { return (static_cast<double>(splitmix64(s) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }

// piece index of time t (cut[0] = 0)
inline std::size_t piece_of(const double* cut, std::size_t m, double t) {
  return static_cast<std::size_t>(std::upper_bound(cut, cut + m, t) - cut) - 1;
}

// time at which the cumulative hazard of the piecewise-constant rate r(.) counted from t0 reaches e (inf if never)
template <class Rate>
inline double invert_cumhaz(const double* cut, std::size_t m, double t0, double e, Rate rate) {
  std::size_t j = piece_of(cut, m, t0);
  double t = t0;
  for (;;) {
    const double r = rate(j);
    const double end = j + 1 < m ? cut[j + 1] : std::numeric_limits<double>::infinity();
    if (r > 0.0) {
      const double need = e / r;
      if (t + need < end) return t + need;
      e -= r * (end - t);
    }
    if (j + 1 >= m) return std::numeric_limits<double>::infinity();
    t = end; ++j;
  }
}

// cumulative incidences of the two causes of one stratum at the cuts (no loss): F[c][j] at cut[j], j = 0..m, F[c][m] the limit at
// infinity; P[j] event-free probability at cut[j]. Constant hazards on each piece (Pintilie 2002, eq. 2 and 6, piece by piece).
struct Incidence {
  std::vector<double> F1, F2, P;
  const double* cut = nullptr; const double* a = nullptr; const double* b = nullptr; std::size_t m = 0;
  void build(const double* cut_, std::size_t m_, const double* h1, const double* h2) {
    cut = cut_; m = m_; a = h1; b = h2;
    F1.assign(m + 1, 0.0); F2.assign(m + 1, 0.0); P.assign(m + 1, 1.0);
    for (std::size_t j = 0; j < m; ++j) {
      const double L = a[j] + b[j];
      const double dt = j + 1 < m ? cut[j + 1] - cut[j] : std::numeric_limits<double>::infinity();
      const double e1 = L > 0.0 ? -std::expm1(-L * dt) : 0.0;
      F1[j + 1] = F1[j] + (L > 0.0 ? a[j] / L * P[j] * e1 : 0.0);
      F2[j + 1] = F2[j] + (L > 0.0 ? b[j] / L * P[j] * e1 : 0.0);
      P[j + 1] = P[j] * (1.0 - e1);
    }
  }
  // F_c(t)
  double at(int c, double t) const {
    const std::size_t j = piece_of(cut, m, t);
    const double L = a[j] + b[j], h = c == 1 ? a[j] : b[j];
    const std::vector<double>& F = c == 1 ? F1 : F2;
    return F[j] + (L > 0.0 ? h / L * P[j] * -std::expm1(-L * (t - cut[j])) : 0.0);
  }
  // smallest t with F_c(t) = y, for F_c(cut[0]) <= y < F_c(infinity)
  double inverse(int c, double y) const {
    const std::vector<double>& F = c == 1 ? F1 : F2;
    std::size_t j = 0;
    while (j + 1 < m && !(y < F[j + 1])) ++j;
    const double L = a[j] + b[j], h = c == 1 ? a[j] : b[j];
    if (!(h > 0.0)) return cut[j];
    const double arg = 1.0 - (y - F[j]) * L / (h * P[j]);
    const double t = cut[j] - std::log(std::fmax(arg, 0.0)) / L;
    return j + 1 < m ? std::fmin(t, cut[j + 1]) : t;
  }
};

// one simulated data set and its analysis
struct Trial {
  std::vector<double> time, X, Xz;
  std::vector<int> status, cause, group, stratum;
};

}  // namespace power_sim_detail

class PowerSim {
 public:
  explicit PowerSim(const PowerSimDesign& d) : d_(d), inc_(d.ns) {
    if (d_.type == 2)
      for (std::size_t s = 0; s < d_.ns; ++s) {
        inc_[s].build(d_.cut, d_.m, d_.h1 + s * d_.m, d_.h2 + s * d_.m);
        // cumulative subdistribution hazard of the experimental group at the cuts and at infinity
        std::vector<double> A(d_.m + 1, 0.0);
        auto Lam = [&](double F) { return F < 1.0 ? -std::log1p(-F) : std::numeric_limits<double>::infinity(); };
        for (std::size_t j = 0; j < d_.m; ++j) {
          const double d1 = Lam(inc_[s].F1[j + 1]) - Lam(inc_[s].F1[j]);
          A[j + 1] = A[j] + (d1 > 0.0 ? d_.hr[j] * d1 : 0.0);
        }
        cumsub_.push_back(A);
      }
    dir_ = 1.0;
    for (std::size_t j = 0; j < d_.m; ++j) if (d_.hr[j] != 1.0) { dir_ = d_.hr[j] < 1.0 ? -1.0 : 1.0; break; }
    if (d_.test == 5) {                                       // sign of the design's RMST difference (one stratum)
      std::vector<double> he(d_.m);
      for (std::size_t j = 0; j < d_.m; ++j) he[j] = d_.h1[j] * d_.hr[j];
      double m0, s0, m1, s1;
      pwexp_rmst(d_.cut, d_.m, d_.h1, d_.tau, m0, s0);
      pwexp_rmst(d_.cut, d_.m, he.data(), d_.tau, m1, s1);
      dir_ = m1 < m0 ? -1.0 : 1.0;
    }
    zcrit_ = qnorm_up(d_.alpha / static_cast<double>(d_.sides));
  }

  // one trial of n subjects from its seed; returns true when the test rejected; *events: observed events of the compared cause;
  // *failed: the fit failed
  bool run(std::uint64_t seed, std::size_t n, double* events, bool* failed) {
    using namespace power_sim_detail;
    generate(seed, n);
    double ev = 0.0;
    for (std::size_t i = 0; i < n; ++i) ev += tr_.cause[i] == 1 ? 1.0 : 0.0;
    *events = ev;
    double z = std::numeric_limits<double>::quiet_NaN();
    *failed = !analyse(n, z);
    if (*failed) return false;
    return d_.sides == 2 ? std::fabs(z) > zcrit_ : dir_ * z > zcrit_;
  }

 private:
  PowerSimDesign d_;
  std::vector<power_sim_detail::Incidence> inc_;
  std::vector<std::vector<double>> cumsub_;
  double dir_ = 1.0, zcrit_ = 0.0;
  power_sim_detail::Trial tr_;

  bool grouped() const { return std::isnan(d_.sd_x); }

  void generate(std::uint64_t seed, std::size_t n) {
    using namespace power_sim_detail;
    std::uint64_t st = seed;
    tr_.time.assign(n, 0.0); tr_.cause.assign(n, 0); tr_.status.assign(n, 0); tr_.group.assign(n, 0); tr_.stratum.assign(n, 0);
    tr_.X.assign(n, 0.0); tr_.Xz.assign(d_.corr != 0.0 ? n : 0, 0.0);
    const std::size_t m = d_.m;
    const double tot = d_.accrual + d_.followup;
    for (std::size_t i = 0; i < n; ++i) {
      std::size_t s = 0;
      if (d_.ns > 1) {
        const double u = unif(st);
        double c = 0.0;
        for (s = 0; s + 1 < d_.ns; ++s) { c += d_.sw[s]; if (u < c) break; }
      }
      const double entry = d_.accrual > 0.0 ? d_.accrual * unif(st) : 0.0;
      double x, xstd;
      if (grouped()) {
        const bool e = floor_near((static_cast<double>(i) + 1.0) * d_.q) > floor_near(static_cast<double>(i) * d_.q);
        x = e ? 1.0 : 0.0;
        xstd = (x - d_.q) / std::sqrt(d_.q * (1.0 - d_.q));
      } else {
        xstd = qnorm_p(unif(st));
        x = d_.sd_x * xstd;
      }
      if (d_.corr != 0.0) tr_.Xz[i] = d_.corr * xstd + std::sqrt(1.0 - d_.corr * d_.corr) * qnorm_p(unif(st));
      const double admin = tot - entry;
      const double* h1 = d_.h1 + s * m;
      const double* h2 = d_.h2 ? d_.h2 + s * m : nullptr;
      const double* ls = d_.loss ? d_.loss + s * m : nullptr;
      const double lt = ls ? invert_cumhaz(d_.cut, m, 0.0, -std::log(unif(st)), [&](std::size_t j) { return ls[j]; })
                           : std::numeric_limits<double>::infinity();
      const double cens = std::fmin(admin, lt);
      double t = std::numeric_limits<double>::infinity();
      int c = 0;
      if (d_.type == 2 && x == 1.0) {
        draw_subdistribution(st, s, t, c);
      } else {
        // multistate algorithm of Beyersmann et al. (2009): states "experimental rate" (1) and "control rate" (0)
        int state = grouped() ? static_cast<int>(x) : 0;
        double t0 = 0.0;
        for (int step = 0; step < 100000; ++step) {
          auto r1 = [&](std::size_t j) {
            if (grouped()) return state == 1 ? h1[j] * d_.hr[j] : h1[j];
            return h1[j] * std::exp(std::log(d_.hr[j]) * x);
          };
          auto rsw = [&](std::size_t j) {
            const double* a = state == 1 ? d_.noncomp : d_.dropin;
            return a ? a[s * m + j] : 0.0;
          };
          auto all = [&](std::size_t j) { return r1(j) + (h2 ? h2[j] : 0.0) + rsw(j); };
          const double tn = invert_cumhaz(d_.cut, m, t0, -std::log(unif(st)), all);
          if (!(tn < cens)) break;
          const std::size_t j = piece_of(d_.cut, m, tn);
          const double a1 = r1(j), a2 = h2 ? h2[j] : 0.0, u = unif(st) * all(j);
          if (u < a1) { t = tn; c = 1; break; }
          if (u < a1 + a2) { t = tn; c = 2; break; }
          state = 1 - state; t0 = tn;
        }
      }
      if (t < cens) { tr_.time[i] = t; tr_.cause[i] = c; }
      else { tr_.time[i] = cens; tr_.cause[i] = 0; }
      tr_.status[i] = tr_.cause[i] == 1 ? 1 : 0;
      tr_.group[i] = grouped() ? static_cast<int>(x) : 0;
      tr_.stratum[i] = static_cast<int>(s);
      tr_.X[i] = x;
    }
  }

  // experimental group of a subdistribution design (Fine & Gray 1999, sec. 5)
  void draw_subdistribution(std::uint64_t& st, std::size_t s, double& t, int& c) {
    using namespace power_sim_detail;
    const Incidence& I = inc_[s];
    const std::vector<double>& A = cumsub_[s];
    const std::size_t m = d_.m;
    const double p1 = -std::expm1(-A[m]);
    const double rest = 1.0 - I.F1[m];
    const double p2 = rest > 0.0 ? (1.0 - p1) * I.F2[m] / rest : 0.0;
    const double u = unif(st), v = unif(st);
    t = std::numeric_limits<double>::infinity(); c = 0;
    if (u < p1) {
      const double target = -std::log1p(-v * p1);          // cumulative subdistribution hazard reached
      std::size_t j = 0;
      while (j + 1 < m && !(target < A[j + 1])) ++j;
      auto Lam = [&](double F) { return F < 1.0 ? -std::log1p(-F) : std::numeric_limits<double>::infinity(); };
      const double lc = Lam(I.F1[j]) + (target - A[j]) / d_.hr[j];
      const double F = -std::expm1(-lc);
      t = I.inverse(1, std::fmin(F, std::nextafter(I.F1[m], 0.0)));
      c = 1;
    } else if (u < p1 + p2) {
      t = I.inverse(2, v * I.F2[m]);
      c = 2;
    }
  }

  // signed statistic of the test; false when it cannot be computed
  bool analyse(std::size_t n, double& z) {
    const int* strata = d_.ns > 1 ? tr_.stratum.data() : nullptr;
    const bool withz = d_.corr != 0.0;
    switch (d_.test) {
      case 0: {
        const KSampleResult r = logrank_test(tr_.time, tr_.status, tr_.group, 2, strata, 0.0);
        if (!(r.var(1, 1) > 0.0)) return false;
        z = r.score[1] / std::sqrt(r.var(1, 1));
        return std::isfinite(z);
      }
      case 3: {
        const KSampleResult r = gray_test(tr_.time, tr_.cause, tr_.group, 2, strata, 1, 0.0);
        if (!(r.var(1, 1) > 0.0)) return false;
        z = r.score[1] / std::sqrt(r.var(1, 1));
        return std::isfinite(z);
      }
      case 5: {
        std::vector<double> t[2];
        std::vector<int> e[2];
        for (std::size_t i = 0; i < n; ++i) { t[tr_.group[i]].push_back(tr_.time[i]); e[tr_.group[i]].push_back(tr_.status[i]); }
        double mu[2], se[2];
        for (int a = 0; a < 2; ++a)
          if (t[a].empty() || !rmst_estimate(d_.rmst_est, t[a], e[a], &d_.tau, 1, &mu[a], &se[a])) return false;
        const double v = se[0] * se[0] + se[1] * se[1];
        if (!(v > 0.0)) return false;
        z = (mu[1] - mu[0]) / std::sqrt(v);
        return std::isfinite(z);
      }
      case 1: case 2: case 4: break;
      default: return false;
    }
    const std::size_t p = withz ? 2 : 1;
    std::vector<double> X(n * p);
    for (std::size_t i = 0; i < n; ++i) { X[i * p] = tr_.X[i]; if (withz) X[i * p + 1] = tr_.Xz[i]; }
    if (d_.test == 4) {
      FineGrayModel mdl(n, p, tr_.time.data(), tr_.cause.data(), X.data(), 1);
      if (mdl.n_events() == 0) return false;
      const FitResult r = newton_fit(mdl, std::vector<double>(p, 0.0), 50, 1e-10);
      if (!r.converged || r.var.n != p) return false;
      Mat meat;
      mdl.robust_meat(r.beta, meat);
      double v = 0.0;
      for (std::size_t a = 0; a < p; ++a) for (std::size_t b = 0; b < p; ++b) v += r.var(0, a) * meat(a, b) * r.var(b, 0);
      if (!(v > 0.0)) return false;
      z = r.beta[0] / std::sqrt(v);
      return std::isfinite(z);
    }
    CoxModel mdl(n, p, tr_.time.data(), tr_.status.data(), X.data(), nullptr, EFRON, nullptr, strata);
    if (mdl.n_events() == 0) return false;
    if (d_.test == 2) {
      const FitResult r = newton_fit(mdl, std::vector<double>(p, 0.0), 50, 1e-10);
      if (!r.converged || r.var.n != p || !(r.var(0, 0) > 0.0)) return false;
      z = r.beta[0] / std::sqrt(r.var(0, 0));
      return std::isfinite(z);
    }
    // score test of the tested coefficient = 0; with z, at the fit of the model without it (efficient score)
    std::vector<double> b0(p, 0.0);
    if (withz) {
      CoxModel mz(n, 1, tr_.time.data(), tr_.status.data(), tr_.Xz.data(), nullptr, EFRON, nullptr, strata);
      const FitResult rz = newton_fit(mz, std::vector<double>(1, 0.0), 50, 1e-10);
      if (!rz.converged) return false;
      b0[1] = rz.beta[0];
    }
    Eval ev;
    mdl.eval(b0, ev, true);
    double info = ev.H(0, 0);
    if (withz) { if (!(ev.H(1, 1) > 0.0)) return false; info -= ev.H(0, 1) * ev.H(1, 0) / ev.H(1, 1); }
    if (!(info > 0.0)) return false;
    z = ev.g[0] / std::sqrt(info);
    return std::isfinite(z);
  }
};

// Power for n subjects over the given trial seeds. out: 0 power, 1 Monte Carlo standard error, 2 mean events of the compared cause,
// 3-5 quartiles of the events (type 7), 6 failed fits, 7 n, 8 experimental subjects (NaN without groups), 9 rejections.
inline void power_sim_at(PowerSim& ps, const PowerSimDesign& d, const std::vector<std::uint64_t>& seeds, std::size_t n, double* out) {
  std::vector<double> ev(seeds.size());
  double rej = 0.0, fail = 0.0, sum = 0.0;
  for (std::size_t r = 0; r < seeds.size(); ++r) {
    bool failed = false;
    if (ps.run(seeds[r], n, &ev[r], &failed)) rej += 1.0;
    if (failed) fail += 1.0;
    sum += ev[r];
  }
  const double B = static_cast<double>(seeds.size());
  const double p = rej / B;
  std::sort(ev.begin(), ev.end());
  out[0] = p; out[1] = std::sqrt(p * (1.0 - p) / B); out[2] = sum / B;
  out[3] = quantile7_sorted(ev, 0.25); out[4] = quantile7_sorted(ev, 0.5); out[5] = quantile7_sorted(ev, 0.75);
  out[6] = fail; out[7] = static_cast<double>(n);
  out[8] = std::isnan(d.sd_x) ? floor_near(static_cast<double>(n) * d.q) : std::numeric_limits<double>::quiet_NaN();
  out[9] = rej;
}

// power (n given) or sample size (n NaN, power given, n0 the start of the search or NaN). out as power_sim_at, out[10] the number of
// evaluations of the search (0 for a power). Returns 0, or -5 when no n up to 2^24 reaches the power.
inline int power_sim(const PowerSimDesign& d, double power, double n, double n0, int nsim, std::uint64_t seed, double* out) {
  std::uint64_t s = seed;
  std::vector<std::uint64_t> seeds(static_cast<std::size_t>(nsim));
  const std::size_t big = std::size_t(1) << 31;
  for (auto& x : seeds) x = static_cast<std::uint64_t>(draw_index(s, big)) * (std::uint64_t(1) << 31) + draw_index(s, big);
  PowerSim ps(d);
  if (!std::isnan(n)) {
    power_sim_at(ps, d, seeds, static_cast<std::size_t>(std::llround(n)), out);
    out[10] = 0.0;
    return 0;
  }
  const std::size_t nmin = 4, nmax = std::size_t(1) << 24;
  double tmp[10];
  int evals = 0;
  auto ok = [&](std::size_t v) { power_sim_at(ps, d, seeds, v, tmp); ++evals; return tmp[0] >= power; };
  std::size_t start = std::isnan(n0) || !(n0 >= 1.0) ? 100 : static_cast<std::size_t>(std::ceil(n0));
  start = std::min(std::max(start, nmin), nmax);
  std::size_t lo, hi;
  if (ok(start)) {
    hi = start; lo = start;
    while (lo > nmin) {
      lo = std::max(nmin, lo / 2);
      if (!ok(lo)) break;
      hi = lo;
    }
    if (hi == nmin && lo == nmin) { power_sim_at(ps, d, seeds, nmin, out); out[10] = evals + 1; return 0; }
  } else {
    lo = start; hi = start;
    for (;;) {
      if (hi >= nmax) return -5;
      hi = std::min(nmax, hi * 2);
      if (ok(hi)) break;
      lo = hi;
    }
  }
  while (hi - lo > 1) {                                       // power(lo) < target <= power(hi)
    const std::size_t mid = lo + (hi - lo) / 2;
    if (ok(mid)) hi = mid; else lo = mid;
  }
  power_sim_at(ps, d, seeds, hi, out);
  out[10] = evals + 1;
  return 0;
}

}  // namespace survcore
