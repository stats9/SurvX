// SurvX: C API of the generation of survival data with known truth (survcore/simulate.hpp, stage SIM1).
#include "survcore/survcore.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <vector>

#include "survcore/directcif.hpp"
#include "survcore/directcif_constrained.hpp"
#include "survcore/simulate.hpp"
#include "survcore/simulate_tt.hpp"
#include "survcore/simulate_marker.hpp"
#include "survcore/simulate_trial.hpp"
#include "survcore/simulate_curves.hpp"
#include "survcore/simulate_study.hpp"

using namespace survcore;

namespace {
// Build the models from the packed arrays: nm = K + has_cens specifications (the last one is the censoring model); knots are
// concatenated in the order of the specifications, theta likewise (npar of each). Returns false on any invalid input.
// aft[j]: 0 PH, 1 AFT; plus 2 when the covariate columns of the specification are followed by one column per shape parameter holding
// the shift of that parameter for each subject (ParSpec::anc; not for the censoring model).
bool unpack(int K, int has_cens, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
            const double* theta, sim::CsModel& m, sim::CsModel& c, int ldx) {
  if (K < 1 || K > 64 || (has_cens != 0 && has_cens != 1) || ldx < 0) return false;
  const int nm = K + has_cens;
  std::size_t kpos = 0, tpos = 0;
  sim::CsModel* tgt[2] = {&m, &c};
  m = sim::CsModel(); c = sim::CsModel();
  m.K = K; c.K = 1;
  for (int j = 0; j < nm; ++j) {
    if (nknots[j] < 0) return false;
    ParSpec sp;
    if (aft[j] < 0 || aft[j] > 11) return false;
    sp.dist = dist[j]; sp.aft = aft[j] % 2; sp.anc = (aft[j] / 2) % 2; sp.link = aft[j] / 4; sp.p = p[j];
    if (sp.p < 0 || xoff[j] < 0 || ((sp.anc || sp.link) && j >= K) || (sp.link == 2 && sp.anc)) return false;
    for (int q = 0; q < nknots[j]; ++q) sp.knots.push_back(knots[kpos + q]);
    kpos += static_cast<std::size_t>(nknots[j]);
    if (!sp.valid()) return false;
    if (xoff[j] + sp.p + (sp.anc ? sp.nshape() : 0) > ldx) return false;
    std::vector<double> th(theta + tpos, theta + tpos + sp.npar());
    tpos += static_cast<std::size_t>(sp.npar());
    for (double v : th) if (!std::isfinite(v)) return false;
    sim::CsModel& t = *tgt[j < K ? 0 : 1];
    t.sp.push_back(sp); t.th.push_back(th); t.xoff.push_back(xoff[j]);
  }
  if (!sim::model_valid(m) || (has_cens && !sim::model_valid(c))) return false;
  sim::prepare(m);
  if (has_cens) sim::prepare(c);
  return true;
}
}  // namespace

int sc_sim_cs(int n, int K, int has_cens, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
              const double* theta, const double* X, double tau, unsigned long long seed, double* time, int* cause, double* tlat, double* clat) try {
  if (n < 0 || !dist || !aft || !p || !xoff || !nknots || !theta || !time || !cause || !tlat || !clat || (n > 0 && ldx > 0 && !X)) return -1;
  if (!(tau > 0.0)) return -2;
  sim::CsModel m, c;
  if (!unpack(K, has_cens, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  static const double none[1] = {0.0};
  sim::generate_cs(static_cast<std::size_t>(n), m, ldx > 0 ? X : none, static_cast<std::size_t>(ldx), has_cens ? &c : nullptr, tau,
                   static_cast<std::uint64_t>(seed), time, cause, tlat, clat);
  return 0;
} catch (...) { return -9; }

int sc_sim_additive_check(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                          const double* theta, const double* X, int* bad_row, int* bad_cause) try {
  if (n < 0 || !dist || !aft || !p || !xoff || !nknots || !theta || !bad_row || !bad_cause || (n > 0 && ldx > 0 && !X)) return -1;
  sim::CsModel m, c;
  if (!unpack(K, 0, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return -2;
  static const double none[1] = {0.0};
  int k = -1;
  const long long row = sim::additive_bad_row(m, ldx > 0 ? X : none, static_cast<std::size_t>(ldx), static_cast<std::size_t>(n), &k);
  *bad_row = row < 0 ? 0 : static_cast<int>(row) + 1; *bad_cause = k + 1;
  return 0;
} catch (...) { return -9; }

int sc_sim_cs_truth(int nx, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                    const double* theta, const double* X, int m, const double* times, double tmax, double tau, double* cif, double* surv, double* rmst) try {
  if (nx <= 0 || m <= 0 || !dist || !aft || !p || !xoff || !nknots || !theta || (ldx > 0 && !X) || !times || !cif || !surv || !rmst) return -1;
  sim::CsModel mod, dummy;
  if (!unpack(K, 0, dist, aft, p, xoff, nknots, knots, theta, mod, dummy, ldx)) return -2;
  if (!(tmax > 0.0) || !std::isfinite(tmax) || !(tau >= 0.0) || !std::isfinite(tau)) return -2;
  for (int i = 0; i < m; ++i) if (!(times[i] >= 0.0) || !std::isfinite(times[i]) || (i > 0 && times[i] < times[i - 1])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  static const double none[1] = {0.0};
  std::vector<const double*> xr(K);
  for (int r = 0; r < nx; ++r) {
    const double* row = (ldx > 0 ? X : none) + static_cast<std::size_t>(r) * static_cast<std::size_t>(ldx);
    for (int k = 0; k < K; ++k) xr[k] = row + mod.xoff[k];
    par_cif(K, mod.sp.data(), mod.th.data(), xr.data(), m, times, tmax, cif + static_cast<std::size_t>(r) * m * K, surv + static_cast<std::size_t>(r) * m);
    rmst[r] = sim::rmst_total(mod, row, tau);      // 0 when tau = 0 (not computed)
  }
  return 0;
} catch (...) { return -9; }

// ---- Time-varying effects (simulate_tt.hpp, stage SIM3) ----
namespace {
bool tt_valid(int K, int nt, const int* tcause, const int* ttype, const double* tcut, const double* tcoef, const double* W, std::size_t nrow) {
  if (nt < 0) return false;
  if (nt == 0) return true;
  for (int j = 0; j < nt; ++j) {
    if (tcause[j] < 0 || tcause[j] >= K || ttype[j] < 0 || ttype[j] > 4 || !std::isfinite(tcoef[j])) return false;
    if (ttype[j] >= 2 && !(tcut[j] > 0.0 && std::isfinite(tcut[j]))) return false;
    if (ttype[j] == 4 && !(j > 0 && ttype[j - 1] >= 3 && tcause[j - 1] == tcause[j] && tcut[j] > tcut[j - 1])) return false;
  }
  for (std::size_t i = 0; i < nrow * static_cast<std::size_t>(nt); ++i) if (!std::isfinite(W[i])) return false;
  return true;
}
}  // namespace

int sc_sim_tt(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
              const double* theta, const double* X, int nt, const int* tcause, const int* ttype, const double* tcut, const double* tcoef, const double* W,
              double tau, unsigned long long seed, double* time, int* cause, double* tlat, double* clat) try {
  if (n < 0 || !dist || !aft || !p || !xoff || !nknots || !theta || !time || !cause || !tlat || !clat || (n > 0 && ldx > 0 && !X)) return -1;
  if (nt > 0 && (!tcause || !ttype || !tcut || !tcoef || (n > 0 && !W))) return -1;
  if (!(tau > 0.0)) return -2;
  sim::CsModel m, c;
  if (!unpack(K, 0, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  if (!tt_valid(K, nt, tcause, ttype, tcut, tcoef, W, static_cast<std::size_t>(n))) return -2;
  static const double none[1] = {0.0};
  const sim::TtTerms tt{nt, tcause, ttype, tcut, tcoef};
  const long long bad = sim::generate_tt(static_cast<std::size_t>(n), m, ldx > 0 ? X : none, static_cast<std::size_t>(ldx), tt, nt > 0 ? W : none,
                                         tau, static_cast<std::uint64_t>(seed), time, cause, tlat, clat);
  return bad < 0 ? 0 : -3;
} catch (...) { return -9; }

int sc_sim_tt_truth(int nx, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                    const double* theta, const double* X, int nt, const int* tcause, const int* ttype, const double* tcut, const double* tcoef,
                    const double* W, int m, const double* times, double tau, double* cif, double* surv, double* rmst) try {
  if (nx <= 0 || m <= 0 || !dist || !aft || !p || !xoff || !nknots || !theta || (ldx > 0 && !X) || !times || !cif || !surv || !rmst) return -1;
  if (nt > 0 && (!tcause || !ttype || !tcut || !tcoef || !W)) return -1;
  sim::CsModel mod, dummy;
  if (!unpack(K, 0, dist, aft, p, xoff, nknots, knots, theta, mod, dummy, ldx)) return -2;
  if (!(tau >= 0.0) || !std::isfinite(tau)) return -2;
  for (int i = 0; i < m; ++i) if (!(times[i] >= 0.0) || !std::isfinite(times[i]) || (i > 0 && times[i] < times[i - 1])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  if (!tt_valid(K, nt, tcause, ttype, tcut, tcoef, W, static_cast<std::size_t>(nx))) return -2;
  static const double none[1] = {0.0};
  const sim::TtTerms tt{nt, tcause, ttype, tcut, tcoef};
  for (int r = 0; r < nx; ++r) {
    const double* row = (ldx > 0 ? X : none) + static_cast<std::size_t>(r) * static_cast<std::size_t>(ldx);
    const double* wrow = (nt > 0 ? W : none) + static_cast<std::size_t>(r) * static_cast<std::size_t>(nt);
    if (!sim::truth_tt(mod, row, tt, wrow, m, times, tau, cif + static_cast<std::size_t>(r) * m * K, surv + static_cast<std::size_t>(r) * m, rmst + r)) return -3;
  }
  return 0;
} catch (...) { return -9; }

// ---- Subdistribution generator (simulate.hpp, part B) ----
namespace {
// specification 0 is G (no covariates, proper), 1 the competing cause, 2 (optional) the censoring model
bool sd_setup(int has_cens, int ldx, int jb, int pb, const double* beta, double p0, const int* dist, const int* aft, const int* p, const int* xoff,
              const int* nknots, const double* knots, const double* theta, sim::CsModel& m, sim::CsModel& c) {
  if (jb < 0 || pb < 0 || jb + pb > ldx || !(p0 > 0.0 && p0 < 1.0)) return false;
  for (int j = 0; j < pb; ++j) if (!std::isfinite(beta[j])) return false;
  if (!unpack(2, has_cens, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return false;
  if (m.sp[0].p != 0) return false;                                     // G carries no covariates: the coefficients are those of the subdistribution
  const double zero[1] = {0.0};
  return sim::proper_baseline(m.sp[0], m.th[0], zero);
}
}  // namespace

int sc_sim_sd(int n, int has_cens, int ldx, int jb, int pb, const double* beta, double p0, const int* dist, const int* aft, const int* p, const int* xoff,
              const int* nknots, const double* knots, const double* theta, const double* X, double tau, unsigned long long seed, const double* u1, double* time,
              int* cause, double* tlat, double* clat) try {
  if (n < 0 || !dist || !aft || !p || !xoff || !nknots || !theta || !time || !cause || !tlat || !clat || (pb > 0 && !beta) || (n > 0 && ldx > 0 && !X)) return -1;
  if (!(tau > 0.0)) return -2;
  if (u1) for (int i = 0; i < n; ++i) if (!(u1[i] > 0.0 && u1[i] <= 1.0)) return -2;
  sim::CsModel m, c;
  if (!sd_setup(has_cens, ldx, jb, pb, beta, p0, dist, aft, p, xoff, nknots, knots, theta, m, c)) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  static const double none[1] = {0.0};
  sim::generate_sd(static_cast<std::size_t>(n), m, jb, pb, beta, p0, ldx > 0 ? X : none, static_cast<std::size_t>(ldx), has_cens ? &c : nullptr, tau,
                   static_cast<std::uint64_t>(seed), time, cause, tlat, clat, u1);
  return 0;
} catch (...) { return -9; }

int sc_sim_sd_truth(int nx, int ldx, int jb, int pb, const double* beta, double p0, const int* dist, const int* aft, const int* p, const int* xoff,
                    const int* nknots, const double* knots, const double* theta, const double* X, int m, const double* times, double tau,
                    double* cif, double* surv, double* rmst) try {
  if (nx <= 0 || m <= 0 || !dist || !aft || !p || !xoff || !nknots || !theta || (pb > 0 && !beta) || (ldx > 0 && !X) || !times || !cif || !surv || !rmst) return -1;
  sim::CsModel mod, dummy;
  if (!sd_setup(0, ldx, jb, pb, beta, p0, dist, aft, p, xoff, nknots, knots, theta, mod, dummy)) return -2;
  if (!(tau >= 0.0) || !std::isfinite(tau)) return -2;
  for (int i = 0; i < m; ++i) if (!(times[i] >= 0.0) || !std::isfinite(times[i]) || (i > 0 && times[i] < times[i - 1])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  static const double none[1] = {0.0};
  for (int r = 0; r < nx; ++r) {
    const double* row = (ldx > 0 ? X : none) + static_cast<std::size_t>(r) * static_cast<std::size_t>(ldx);
    sim::truth_sd(mod, jb, pb, beta, p0, row, m, times, tau, cif + static_cast<std::size_t>(r) * m * 2, surv + static_cast<std::size_t>(r) * m, rmst + r);
  }
  return 0;
} catch (...) { return -9; }

// ---- Subdistribution generator with time-varying effects (simulate_tt.hpp, stage SIM3) ----
int sc_sim_sd_tt(int n, int ldx, int jb, int pb, const double* beta, double p0, const int* dist, const int* aft, const int* p, const int* xoff,
                 const int* nknots, const double* knots, const double* theta, const double* X, int nt, const int* ttype, const double* tcut,
                 const double* tcoef, const double* W, double tau, unsigned long long seed, const double* u1, double* time, int* cause, double* tlat,
                 double* clat) try {
  if (n < 0 || !dist || !aft || !p || !xoff || !nknots || !theta || !time || !cause || !tlat || !clat || (pb > 0 && !beta) || (n > 0 && ldx > 0 && !X)) return -1;
 if (u1) for (int i = 0; i < n; ++i) if (!(u1[i] > 0.0 && u1[i] <= 1.0)) return -2;
  if (nt > 0 && (!ttype || !tcut || !tcoef || (n > 0 && !W))) return -1;
  if (!(tau > 0.0) || nt < 0) return -2;
  sim::CsModel m, c;
  if (!sd_setup(0, ldx, jb, pb, beta, p0, dist, aft, p, xoff, nknots, knots, theta, m, c)) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  const std::vector<int> first(static_cast<std::size_t>(nt), 0);
  if (!tt_valid(1, nt, first.data(), ttype, tcut, tcoef, W, static_cast<std::size_t>(n))) return -2;
  static const double none[1] = {0.0};
  const sim::TtTerms tt{nt, first.data(), ttype, tcut, tcoef};
  const long long bad = sim::generate_sd_tt(static_cast<std::size_t>(n), m, jb, pb, beta, p0, ldx > 0 ? X : none, static_cast<std::size_t>(ldx), tt,
                                            nt > 0 ? W : none, tau, static_cast<std::uint64_t>(seed), time, cause, tlat, clat, u1);
  return bad < 0 ? 0 : -3;
} catch (...) { return -9; }

int sc_sim_sd_tt_truth(int nx, int ldx, int jb, int pb, const double* beta, double p0, const int* dist, const int* aft, const int* p, const int* xoff,
                       const int* nknots, const double* knots, const double* theta, const double* X, int nt, const int* ttype, const double* tcut,
                       const double* tcoef, const double* W, int m, const double* times, double tau, double* cif, double* surv, double* rmst) try {
  if (nx <= 0 || m <= 0 || !dist || !aft || !p || !xoff || !nknots || !theta || (pb > 0 && !beta) || (ldx > 0 && !X) || !times || !cif || !surv || !rmst) return -1;
  if (nt > 0 && (!ttype || !tcut || !tcoef || !W)) return -1;
  if (nt < 0 || !(tau >= 0.0) || !std::isfinite(tau)) return -2;
  sim::CsModel mod, dummy;
  if (!sd_setup(0, ldx, jb, pb, beta, p0, dist, aft, p, xoff, nknots, knots, theta, mod, dummy)) return -2;
  for (int i = 0; i < m; ++i) if (!(times[i] >= 0.0) || !std::isfinite(times[i]) || (i > 0 && times[i] < times[i - 1])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  const std::vector<int> first(static_cast<std::size_t>(nt), 0);
  if (!tt_valid(1, nt, first.data(), ttype, tcut, tcoef, W, static_cast<std::size_t>(nx))) return -2;
  static const double none[1] = {0.0};
  const sim::TtTerms tt{nt, first.data(), ttype, tcut, tcoef};
  for (int r = 0; r < nx; ++r) {
    const double* row = (ldx > 0 ? X : none) + static_cast<std::size_t>(r) * static_cast<std::size_t>(ldx);
    const double* wrow = (nt > 0 ? W : none) + static_cast<std::size_t>(r) * static_cast<std::size_t>(nt);
    if (!sim::truth_sd_tt(mod, jb, pb, beta, p0, row, tt, wrow, m, times, tau, cif + static_cast<std::size_t>(r) * m * 2,
                          surv + static_cast<std::size_t>(r) * m, rmst + r)) return -3;
  }
  return 0;
} catch (...) { return -9; }

// ---- Models of the cumulative incidence: directcif joint and constrained (simulate.hpp, part B second half) ----
namespace {
struct CifGen {
  DirectSpec spec;
  std::vector<double> th;
  int K = 1, constrained = 0, family = 0;
  std::size_t p = 0, nw = 0, nv = 0;
  bool tvc = false;      // joint model: the w row carries the covariates of the time-varying spline coefficients
  const double *W = nullptr, *V = nullptr;
  std::vector<double> dummy_t; std::vector<int> dummy_c;
  std::unique_ptr<DirectCIFModel> joint;
  std::unique_ptr<ConstrainedKModel> con;
  // Time with F_k(t | x) = u F_k(infinity | x) = target. Closed-form inverse of the model for the Gompertz, Weibull and mixture baselines (algebra of the
  // model equations of directcif.hpp: with Lf = -log(1 - F), form (A) u(t) = {exp(alpha Lf) - 1} / (alpha exp(eta)) (Lf / exp(eta) for alpha = 0),
  // form (B) F0 = 1 - [1 + exp(-eta) {exp(alpha Lf) - 1}]^(-1/alpha) (-expm1(-exp(-eta) Lf) for alpha = 0), then the inverse of u or of F0 = p G);
  // the other baselines (three-parameter Gompertz, three-parameter logistic, spline) and the competing cause of the constrained model by the
  // Illinois iteration of sim::cif_time on the model's own F_k.
  double time_of(const double* x, const double* w, const double* v, int k, double u, double finf) const {
    const double target = u * finf;
    if (!constrained || k == 0) {
      const int kk = constrained ? 0 : k;
      const int b = spec.baseline[kk];
      const std::size_t o = spec.offset(kk), nb = spec.nbase(kk);
      const double* q = th.data() + o;
      double eta = 0.0;
      for (std::size_t r = 0; r < p; ++r) eta += th[o + nb + (spec.alpha_free[kk] ? 1 : 0) + r] * x[r];
      const double al = spec.alpha_value[kk];
      const double Lf = -std::log1p(-target), re = std::exp(eta);
      auto Fn = [&](double t) { return F(x, w, v, k, t); };
      if (b == BASE_GOMPERTZ || b == BASE_WEIBULL) {
        const double ut = al == 0.0 ? Lf / re : std::expm1(al * Lf) / (al * re);
        if (b == BASE_WEIBULL) return std::pow(ut, std::exp(-q[1])) * std::exp(-q[0]);
        const double a = q[0] * ut / std::exp(q[1]);
        if (std::fabs(q[0]) < 1e-12) return ut / std::exp(q[1]);
        return a > -1.0 ? std::log1p(a) / q[0] : std::numeric_limits<double>::infinity();
      }
      if (b == BASE_MIX_WEIBULL || b == BASE_MIX_LOGLOGISTIC || b == BASE_MIX_LOGNORMAL) {
        const double F0 = al == 0.0 ? -std::expm1(-Lf / re) : -std::expm1(-std::log1p(std::expm1(al * Lf) / re) / al);
        const double pp = 1.0 / (1.0 + std::exp(-q[0]));
        double G = F0 / pp; if (!(G < 1.0)) G = 1.0 - 1e-16;
        if (b == BASE_MIX_WEIBULL) return std::pow(-std::log1p(-G), std::exp(-q[2])) * std::exp(-q[1]);
        if (b == BASE_MIX_LOGLOGISTIC) return std::pow(G / (1.0 - G), std::exp(-q[2])) * std::exp(-q[1]);
        return std::exp(q[1] + std::exp(q[2]) * qnorm_std(G));
      }
      return sim::cif_time(Fn, finf, u);
    }
    return sim::cif_time([&](double t) { return F(x, w, v, k, t); }, finf, u);
  }
  // F_k(infinity or t | row of x, w, v)
  // Plateau F_k(infinity | x) in closed form for the Gompertz, Weibull and mixture baselines (u(infinity) = tau / (-rho) for Gompertz with rho < 0,
  // else infinite; F_0(infinity) = p for the mixtures; then F = 1 - (1 + alpha e^eta u)^(-1/alpha) of directcif.hpp): the same numbers as the model's
  // own cif(t = infinity) at a fraction of the cost. NaN when the baseline has no closed form here.
  double plateau_closed(const double* x, int kk) const {
    const int b = spec.baseline[kk];
    const std::size_t o = spec.offset(kk), nb = spec.nbase(kk);
    if (b != BASE_GOMPERTZ && b != BASE_WEIBULL && b != BASE_MIX_WEIBULL && b != BASE_MIX_LOGLOGISTIC && b != BASE_MIX_LOGNORMAL) return std::numeric_limits<double>::quiet_NaN();
    if (b == BASE_WEIBULL) return 1.0;
    if (b == BASE_GOMPERTZ && !(th[o] < 0.0)) return 1.0;
    double eta = 0.0;
    for (std::size_t r = 0; r < p; ++r) eta += th[o + nb + (spec.alpha_free[kk] ? 1 : 0) + r] * x[r];
    const double al = spec.alpha_value[kk], re = std::exp(eta);
    if (b == BASE_GOMPERTZ) {                                                   // form (A): u(inf) = tau / (-rho)
      const double ui = std::exp(th[o + 1]) / (-th[o]);
      return al == 0.0 ? -std::expm1(-re * ui) : -std::expm1(-std::log1p(al * re * ui) / al);
    }
    const double L0 = -std::log1p(-1.0 / (1.0 + std::exp(-th[o])));            // form (B): L = -log(1 - p), u = {exp(alpha L) - 1} / alpha
    return al == 0.0 ? -std::expm1(-re * L0) : -std::expm1(-std::log1p(re * std::expm1(al * L0)) / al);
  }
  double F(const double* x, const double* w, const double* v, int k, double t) const {
    if (std::isinf(t)) {
      const int kk = constrained ? 0 : k;
      if (!constrained || k == 0) { const double c = plateau_closed(x, kk); if (!std::isnan(c)) return c; }
      else return 1.0 - F(x, w, v, 0, t);                                       // constrained: F_2(infinity) = 1 - F_1(infinity) (G proper, one share)
    }
    if (constrained) return con->cifk(th, k + 1, x, t, w, v);
    return joint->cif(th, k, x, t, 0.0, tvc ? w : nullptr);
  }
};
// returns 0 or a negative code
int cif_setup(CifGen& g, int p, int K, int constrained, int family, int nw, int nv, const int* alpha_free, const double* alpha_value, const int* baseline,
              const int* n_knots, const double* knots, const double* theta, const double* X, const double* W, const double* V,
              int ntv = 0, const int* tvuse = nullptr) {
  if (K < 1 || K > 64 || p < 0 || nw < 0 || nv < 0 || (constrained != 0 && constrained != 1)) return -1;
  if (constrained && (K != 2 || family < 0 || family >= COND_COUNT)) return -2;
  if (!constrained && (nw || nv)) return -2;
  if (int rc = direct_make_spec(p, constrained ? 1 : K, alpha_free, alpha_value, baseline, n_knots, knots, g.spec)) return rc;
  if (ntv > 0) {
    if (constrained || ntv > 64) return -2;
    std::size_t rows = 0;
    for (int k = 0; k < K; ++k) rows += g.spec.nbase(k);
    for (std::size_t j = 0; j < rows * static_cast<std::size_t>(ntv); ++j) if (tvuse[j] != 0 && tvuse[j] != 1) return -1;
    std::size_t r = 0;
    for (int k = 0; k < K; ++k)                                // time-varying effects: spline baselines only, never on gamma_0
      for (std::size_t j = 0; j < g.spec.nbase(k); ++j, ++r)
        for (int v = 0; v < ntv; ++v) if (tvuse[r * ntv + v] && (g.spec.baseline[k] != BASE_SPLINE || j == 0)) return -2;
    g.spec.nv = static_cast<std::size_t>(ntv);
    g.spec.vuse.assign(tvuse, tvuse + rows * static_cast<std::size_t>(ntv));
    g.tvc = true;
  }
  if (constrained) {
    const int b = g.spec.baseline[0];
    if (b == BASE_WEIBULL || b == BASE_SPLINE) return -2;                   // the constrained model needs a baseline with a plateau
  }
  g.K = K; g.constrained = constrained; g.family = family; g.p = static_cast<std::size_t>(p);
  g.nw = static_cast<std::size_t>(nw); g.nv = static_cast<std::size_t>(nv); g.W = W; g.V = V;
  std::size_t P = g.spec.nparam();
  if (constrained) P += 2 + g.nw + g.nv;
  g.th.assign(theta, theta + P);
  for (double v : g.th) if (!std::isfinite(v)) return -2;
  g.dummy_t.assign(1, 0.0); g.dummy_c.assign(1, 0);
  if (!constrained) g.joint.reset(new DirectCIFModel(0, g.dummy_t.data(), g.dummy_c.data(), X, g.spec));
  else {
    CondCovariates cc;
    cc.W = W; cc.nw = g.nw; cc.V = V; cc.nv = g.nv;
    cc.wcol.assign(1, std::vector<std::size_t>()); cc.vcol.assign(1, std::vector<std::size_t>());
    for (std::size_t j = 0; j < g.nw; ++j) cc.wcol[0].push_back(j);
    for (std::size_t j = 0; j < g.nv; ++j) cc.vcol[0].push_back(j);
    g.con.reset(new ConstrainedKModel(0, g.dummy_t.data(), g.dummy_c.data(), X, g.spec, 2, std::vector<int>(1, family), cc));
    if (g.con->nparam() != P) return -2;
  }
  return 0;
}

// A restricted cubic spline log u(t) = s(log t; gamma) gives a distribution function only when it increases (Royston & Parmar 2002,
// sec. 2). ds/dlog t is a quadratic in log t between two knots and constant beyond the boundary knots, so its minimum is found exactly.
// gamma includes the time-varying effects of the row (vrow; Mozumder, Rutherford & Lambert 2018, eq. (21)).
bool spline_increasing(const CifGen& g, int k, const double* vrow) {
  const DirectSpec& s = g.spec;
  const std::size_t o = s.offset(k), nb = s.nbase(k);
  std::vector<double> gam(g.th.begin() + o, g.th.begin() + o + nb), z(nb), dz(nb);
  if (s.nv && vrow) {
    std::size_t at = o + nb + (s.alpha_free[k] ? 1 : 0) + s.p;
    const std::size_t r = s.vrow0(k);
    for (std::size_t j = 0; j < nb; ++j) for (std::size_t v = 0; v < s.nv; ++v) if (s.vuse[(r + j) * s.nv + v]) gam[j] += g.th[at++] * vrow[v];
  }
  const std::vector<double>& kn = s.knots[k];
  if (kn.size() < 3) return gam[1] > 0.0;
  auto d = [&](double x) {
    rcs_basis(kn, x, z.data(), dz.data());
    double a = 0.0;
    for (std::size_t j = 0; j < nb; ++j) a += gam[j] * dz[j];
    return a;
  };
  for (std::size_t i = 0; i + 1 < kn.size(); ++i) {
    const double da = d(kn[i]), db = d(kn[i + 1]), dm = d(0.5 * (kn[i] + kn[i + 1]));
    if (!(da > 0.0) || !(db > 0.0) || !(dm > 0.0)) return false;
    const double c1 = 0.5 * (db - da), c2 = 0.5 * (da + db) - dm;
    if (c2 > 0.0 && std::fabs(c1) < 2.0 * c2 && !(dm - c1 * c1 / (4.0 * c2) > 0.0)) return false;
  }
  return true;
}
// first row (1-based) whose spline is not increasing, 0 when all are
int spline_bad_row(const CifGen& g, std::size_t n, const double* TV) {
  const std::size_t nv = g.spec.nv;
  for (int k = 0; k < (g.constrained ? 1 : g.K); ++k) {
    if (g.spec.baseline[k] != BASE_SPLINE) continue;
    if (!nv) { if (!spline_increasing(g, k, nullptr)) return 1; continue; }
    for (std::size_t i = 0; i < n; ++i) if (!spline_increasing(g, k, TV + i * nv)) return static_cast<int>(i) + 1;
  }
  return 0;
}
// the incidences of several causes with a spline baseline all tend to one: the model is then used up to a finite horizon
bool needs_horizon(const CifGen& g) {
  if (g.constrained || g.K < 2) return false;
  for (int k = 0; k < g.K; ++k) if (g.spec.baseline[k] == BASE_SPLINE) return true;
  return false;
}
}  // namespace

static int sim_dcif_run(int n, int p, int K, int constrained, int family, int nw, int nv, const int* alpha_free, const double* alpha_value, const int* baseline,
                const int* n_knots, const double* knots, const double* theta, const double* X, const double* W, const double* V, int ntv, const int* tvuse,
                int has_cens, int pc, int cdist, int caft, int cnknots, const double* cknots, const double* ctheta, const double* Xc,
                double tau, unsigned long long seed, const double* u1, double* time, int* cause, double* tlat, double* clat, int* bad_row) {
  if (n < 0 || !alpha_free || !alpha_value || !baseline || !theta || !time || !cause || !tlat || !clat || !bad_row || (n > 0 && p > 0 && !X)) return -1;
  if (!(tau > 0.0) || (has_cens != 0 && has_cens != 1)) return -2;
  *bad_row = 0;
  CifGen g;
  if (int rc = cif_setup(g, p, K, constrained, family, nw, nv, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, W, V, ntv, tvuse)) return rc;
  if ((nw > 0 && !W && n > 0) || (nv > 0 && !V && n > 0)) return -1;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * p; ++i) if (!std::isfinite(X[i])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * (ntv > 0 ? ntv : nw); ++i) if (!std::isfinite(W[i])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * nv; ++i) if (!std::isfinite(V[i])) return -2;
  sim::CsModel cm;
  if (has_cens) {
    int dist1[1] = {cdist}, aft1[1] = {caft}, p1[1] = {pc}, xo1[1] = {0}, nk1[1] = {cnknots};
    sim::CsModel dummy;
    if (pc < 0 || cnknots < 0 || !ctheta || (pc > 0 && n > 0 && !Xc)) return -1;
    if (!unpack(1, 0, dist1, aft1, p1, xo1, nk1, cknots, ctheta, cm, dummy, pc)) return -2;
    for (std::size_t i = 0; i < static_cast<std::size_t>(n) * pc; ++i) if (!std::isfinite(Xc[i])) return -2;
  }
 if (u1) for (int i = 0; i < n; ++i) if (!(u1[i] > 0.0 && u1[i] <= 1.0)) return -2;
  if (g.tvc) g.nw = static_cast<std::size_t>(ntv);
  if (n > 0) if (int row = spline_bad_row(g, static_cast<std::size_t>(n), g.tvc ? W : nullptr)) { *bad_row = row; return -3; }
  const bool hz = needs_horizon(g);
  if (hz && !std::isfinite(tau)) return -4;
  const double horizon = hz ? tau : std::numeric_limits<double>::infinity();
  static const double none[1] = {0.0};
  const std::size_t Pp = static_cast<std::size_t>(p), Pw = g.nw, Pv = static_cast<std::size_t>(nv);
  auto Fk = [&](std::size_t i, int k, double t) { return g.F(Pp ? X + i * Pp : none, Pw ? W + i * Pw : none, Pv ? V + i * Pv : none, k, t); };
  long long bad = -1;
  auto Tk = [&](std::size_t i, int k, double u, double finf) { return g.time_of(Pp ? X + i * Pp : none, Pw ? W + i * Pw : none, Pv ? V + i * Pv : none, k, u, finf); };
  sim::generate_cif(static_cast<std::size_t>(n), K, Fk, Tk, has_cens ? &cm : nullptr, pc > 0 ? Xc : none, static_cast<std::size_t>(pc), tau,
                    static_cast<std::uint64_t>(seed), time, cause, tlat, clat, &bad, horizon, u1);
  if (bad >= 0) { *bad_row = static_cast<int>(bad) + 1; return -2; }
  return 0;
}

int sc_sim_dcif(int n, int p, int K, int constrained, int family, int nw, int nv, const int* alpha_free, const double* alpha_value, const int* baseline,
                const int* n_knots, const double* knots, const double* theta, const double* X, const double* W, const double* V,
                int has_cens, int pc, int cdist, int caft, int cnknots, const double* cknots, const double* ctheta, const double* Xc,
                double tau, unsigned long long seed, const double* u1, double* time, int* cause, double* tlat, double* clat, int* bad_row) try {
  return sim_dcif_run(n, p, K, constrained, family, nw, nv, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, W, V, 0, nullptr,
                      has_cens, pc, cdist, caft, cnknots, cknots, ctheta, Xc, tau, seed, u1, time, cause, tlat, clat, bad_row);
} catch (...) { return -9; }

int sc_sim_dcif_tvc(int n, int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                    const double* knots, const double* theta, const double* X, int ntv, const double* TV, const int* tvuse,
                    int has_cens, int pc, int cdist, int caft, int cnknots, const double* cknots, const double* ctheta, const double* Xc,
                    double tau, unsigned long long seed, const double* u1, double* time, int* cause, double* tlat, double* clat, int* bad_row) try {
  if (ntv < 0 || (ntv > 0 && (!tvuse || (n > 0 && !TV)))) return -1;
  return sim_dcif_run(n, p, K, 0, 0, 0, 0, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, ntv > 0 ? TV : nullptr, nullptr, ntv, tvuse,
                      has_cens, pc, cdist, caft, cnknots, cknots, ctheta, Xc, tau, seed, u1, time, cause, tlat, clat, bad_row);
} catch (...) { return -9; }

static int sim_dcif_truth_run(int nx, int p, int K, int constrained, int family, int nw, int nv, const int* alpha_free, const double* alpha_value, const int* baseline,
                      const int* n_knots, const double* knots, const double* theta, const double* X, const double* W, const double* V, int ntv, const int* tvuse,
                      int m, const double* times, double tau, double gen_tau, double* cif, double* plateau, double* surv, double* rmst, int* bad_row) {
  if (nx <= 0 || m <= 0 || !alpha_free || !alpha_value || !baseline || !theta || !times || !cif || !plateau || !surv || !rmst || !bad_row || (p > 0 && !X)) return -1;
  if (!(tau >= 0.0) || !std::isfinite(tau)) return -2;
  *bad_row = 0;
  CifGen g;
  if (int rc = cif_setup(g, p, K, constrained, family, nw, nv, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, W, V, ntv, tvuse)) return rc;
  if ((nw > 0 && !W) || (nv > 0 && !V)) return -1;
  for (int i = 0; i < m; ++i) if (!(times[i] >= 0.0) || !std::isfinite(times[i]) || (i > 0 && times[i] < times[i - 1])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * p; ++i) if (!std::isfinite(X[i])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * (ntv > 0 ? ntv : nw); ++i) if (!std::isfinite(W[i])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * nv; ++i) if (!std::isfinite(V[i])) return -2;
  if (g.tvc) g.nw = static_cast<std::size_t>(ntv);
  if (int row = spline_bad_row(g, static_cast<std::size_t>(nx), g.tvc ? W : nullptr)) { *bad_row = row; return -3; }
  const bool hz = needs_horizon(g);
  if (hz && (!std::isfinite(gen_tau) || !(gen_tau > 0.0) || tau > gen_tau || times[m - 1] > gen_tau)) return -4;
  static const double none[1] = {0.0};
  const std::size_t Pp = static_cast<std::size_t>(p), Pw = g.nw, Pv = static_cast<std::size_t>(nv);
  const double inf = std::numeric_limits<double>::infinity();
  for (int r = 0; r < nx; ++r) {
    const double* x = Pp ? X + r * Pp : none; const double* w = Pw ? W + r * Pw : none; const double* v = Pv ? V + r * Pv : none;
    double tot = 0.0;
    // with a horizon the limits F_k(infinity) do not form a probability model: the check is made at the horizon and no limit is returned
    for (int k = 0; k < K; ++k) {
      const double f = g.F(x, w, v, k, hz ? gen_tau : inf);
      tot += f;
      plateau[static_cast<std::size_t>(r) * K + k] = hz ? std::numeric_limits<double>::quiet_NaN() : f;
    }
    if (tot > 1.0 + 1e-9) { *bad_row = r + 1; return -2; }
    for (int j = 0; j < m; ++j) {
      double s = 0.0;
      for (int k = 0; k < K; ++k) { const double f = times[j] > 0.0 ? g.F(x, w, v, k, times[j]) : 0.0; cif[(static_cast<std::size_t>(r) * m + j) * K + k] = f; s += f; }
      surv[static_cast<std::size_t>(r) * m + j] = 1.0 - s;
    }
    rmst[r] = sim::rmst_fun([&](double u) { double s = 0.0; for (int k = 0; k < K; ++k) s += g.F(x, w, v, k, u); return 1.0 - s; }, tau);
  }
  return 0;
}

int sc_sim_dcif_truth(int nx, int p, int K, int constrained, int family, int nw, int nv, const int* alpha_free, const double* alpha_value, const int* baseline,
                      const int* n_knots, const double* knots, const double* theta, const double* X, const double* W, const double* V,
                      int m, const double* times, double tau, double* cif, double* plateau, double* surv, double* rmst, int* bad_row) try {
  // no horizon argument: several causes with a spline baseline need sc_sim_dcif_tvc_truth
  return sim_dcif_truth_run(nx, p, K, constrained, family, nw, nv, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, W, V, 0, nullptr,
                            m, times, tau, std::numeric_limits<double>::infinity(), cif, plateau, surv, rmst, bad_row);
} catch (...) { return -9; }

int sc_sim_dcif_tvc_truth(int nx, int p, int K, const int* alpha_free, const double* alpha_value, const int* baseline, const int* n_knots,
                          const double* knots, const double* theta, const double* X, int ntv, const double* TV, const int* tvuse, double horizon,
                          int m, const double* times, double tau, double* cif, double* plateau, double* surv, double* rmst, int* bad_row) try {
  if (ntv < 0 || (ntv > 0 && (!tvuse || !TV))) return -1;
  return sim_dcif_truth_run(nx, p, K, 0, 0, 0, 0, alpha_free, alpha_value, baseline, n_knots, knots, theta, X, ntv > 0 ? TV : nullptr, nullptr, ntv, tvuse,
                            m, times, tau, horizon, cif, plateau, surv, rmst, bad_row);
} catch (...) { return -9; }

int sc_sim_censor(int n, int kind, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                  const double* theta, const double* X, double a, double b, unsigned long long seed, const double* cin, double* out) try {
  if (n < 0 || !out || (kind != 0 && kind != 1)) return -1;
  if (kind == 1) {
    if (!(std::isfinite(a) && std::isfinite(b) && a >= 0.0 && b > a)) return -2;
    sim::generate_censor(static_cast<std::size_t>(n), 1, nullptr, nullptr, 0, a, b, static_cast<std::uint64_t>(seed), cin, out);
    return 0;
  }
  if (!dist || !aft || !p || !xoff || !nknots || !theta || ldx < 0 || (n > 0 && ldx > 0 && !X)) return -1;
  sim::CsModel m, c;
  if (!unpack(1, 0, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  static const double none[1] = {0.0};
  sim::generate_censor(static_cast<std::size_t>(n), 0, &m, ldx > 0 ? X : none, static_cast<std::size_t>(ldx), 0.0, 0.0, static_cast<std::uint64_t>(seed), cin, out);
  return 0;
} catch (...) { return -9; }

int sc_sim_apply_censor(int n, const double* cx, double* time, int* cause, double* clat) try {
  if (n < 0 || !cx || !time || !cause || !clat) return -1;
  for (int i = 0; i < n; ++i) if (std::isnan(cx[i]) || !(cx[i] > 0.0)) return -2;
  sim::apply_censor(static_cast<std::size_t>(n), cx, time, cause, clat);
  return 0;
} catch (...) { return -9; }

int sc_sim_cov(int n, int p, const int* type, const double* a, const double* b, const int* nlev, const double* prob, const double* R,
               unsigned long long seed, double* out) try {
  if (n < 0 || p < 1 || p > 1000 || !type || !a || !b || !nlev || !prob || !out) return -1;
  if (!sim::generate_covariates(static_cast<std::size_t>(n), p, type, a, b, nlev, prob, R, static_cast<std::uint64_t>(seed), out)) return -2;
  return 0;
} catch (...) { return -9; }

int sc_sim_interval(int n, int m, const double* visits, double miss, double jitter, double tau, const double* tlat, const double* clat,
                    const int* cause, unsigned long long seed, double* left, double* right, int* status, int* nexam) try {
  if (n < 0 || m < 1 || m > 100000 || !visits || !tlat || !clat || !cause || !left || !right || !status || !nexam) return -1;
  if (!(miss >= 0.0 && miss < 1.0) || !(jitter >= 0.0) || !std::isfinite(jitter) || !(tau > 0.0)) return -2;
  for (int j = 0; j < m; ++j) if (!(visits[j] > (j > 0 ? visits[j - 1] : 0.0)) || !std::isfinite(visits[j])) return -2;
  for (int i = 0; i < n; ++i) if (!(tlat[i] >= 0.0) || !(clat[i] >= 0.0) || cause[i] < 0) return -2;
  sim::generate_interval(static_cast<std::size_t>(n), static_cast<std::size_t>(m), visits, miss, jitter, tau, tlat, clat, cause,
                         static_cast<std::uint64_t>(seed), left, right, status, nexam);
  return 0;
} catch (...) { return -9; }

int sc_sim_binary_logit(int n, int q, const double* Z, double g0, const double* gamma, unsigned long long seed, double* out) try {
  if (n < 0 || q < 0 || q > 100000 || !out || (n > 0 && q > 0 && !Z) || (q > 0 && !gamma)) return -1;
  if (!std::isfinite(g0)) return -2;
  for (int j = 0; j < q; ++j) if (!std::isfinite(gamma[j])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * q; ++i) if (!std::isfinite(Z[i])) return -2;
  sim::generate_binary_logit(static_cast<std::size_t>(n), static_cast<std::size_t>(q), Z, g0, gamma, static_cast<std::uint64_t>(seed), out);
  return 0;
} catch (...) { return -9; }

int sc_sim_normal_linear(int n, int q, const double* Z, double g0, const double* gamma, double sd, unsigned long long seed, double* out) try {
  if (n < 0 || q < 0 || q > 100000 || !out || (n > 0 && q > 0 && !Z) || (q > 0 && !gamma)) return -1;
  if (!std::isfinite(g0) || !std::isfinite(sd) || sd < 0.0) return -2;
  for (int j = 0; j < q; ++j) if (!std::isfinite(gamma[j])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * q; ++i) if (!std::isfinite(Z[i])) return -2;
  sim::generate_normal_linear(static_cast<std::size_t>(n), static_cast<std::size_t>(q), Z, g0, gamma, sd, static_cast<std::uint64_t>(seed), out);
  return 0;
} catch (...) { return -9; }

namespace {
int discrete_check(int n, int nk, const double* breaks, int p1, int p, const double* X, const double* alpha, const double* B) {
  if (n < 0 || nk < 1 || nk > 100000 || p1 < 0 || p < p1 || p > 100000 || !breaks || !alpha || (p > 0 && !B) || (n > 0 && p > 0 && !X)) return -1;
  if (breaks[0] != 0.0) return -2;
  for (int j = 1; j <= nk; ++j) if (!(breaks[j] > breaks[j - 1]) || !std::isfinite(breaks[j])) return -2;
  for (int j = 0; j < 2 * nk; ++j) if (!std::isfinite(alpha[j])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(p) * nk; ++i) if (!std::isfinite(B[i])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * p; ++i) if (!std::isfinite(X[i])) return -2;
  return 0;
}
}  // namespace

int sc_sim_discrete(int n, int nk, const double* breaks, int p1, int p, const double* X, const double* alpha, const double* B, double tau,
                    unsigned long long seed, double* time, int* cause, double* tlat, double* clat) try {
  if (!time || !cause || !tlat || !clat) return -1;
  const int rc = discrete_check(n, nk, breaks, p1, p, X, alpha, B);
  if (rc != 0) return rc;
  if (!(tau > 0.0)) return -2;
  sim::generate_discrete(static_cast<std::size_t>(n), nk, breaks, p1, p, X, alpha, B, tau, static_cast<std::uint64_t>(seed), time, cause, tlat, clat);
  return 0;
} catch (...) { return -9; }

int sc_sim_discrete_truth(int nx, int nk, const double* breaks, int p1, int p, const double* X, const double* alpha, const double* B, int mt,
                          const double* times, double tau, double* cif, double* surv, double* rmst) try {
  if (mt < 0 || (mt > 0 && !times) || !cif || !surv || !rmst) return -1;
  const int rc = discrete_check(nx, nk, breaks, p1, p, X, alpha, B);
  if (rc != 0) return rc;
  if (!(tau > 0.0) || !std::isfinite(tau)) return -2;
  for (int m = 0; m < mt; ++m) if (!(times[m] >= 0.0)) return -2;
  for (int i = 0; i < nx; ++i)
    sim::truth_discrete(nk, breaks, p1, p, p ? X + static_cast<std::size_t>(i) * p : nullptr, alpha, B, mt, times, tau,
                        cif + static_cast<std::size_t>(i) * mt * 2, surv + static_cast<std::size_t>(i) * mt, rmst + i);
  return 0;
} catch (...) { return -9; }

int sc_sim_sep_cs(int nx, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                  const double* theta, const double* X0, const double* X1, const double* w, int j, int m, const double* times, double tmax, double* out) try {
  if (nx <= 0 || m <= 0 || ldx < 0 || !dist || !aft || !p || !xoff || !nknots || !theta || (ldx > 0 && (!X0 || !X1)) || !w || !times || !out) return -1;
  sim::CsModel mod, dummy;
  if (!unpack(K, 0, dist, aft, p, xoff, nknots, knots, theta, mod, dummy, ldx)) return -2;
  if (K < 2 || j < 0 || j >= K || !(tmax > 0.0) || !std::isfinite(tmax)) return -2;
  for (int i = 0; i < m; ++i) if (!(times[i] >= 0.0) || !std::isfinite(times[i]) || (i > 0 && times[i] < times[i - 1])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X0[i]) || !std::isfinite(X1[i])) return -2;
  double total = 0.0;
  for (int r = 0; r < nx; ++r) { if (!(w[r] >= 0.0) || !std::isfinite(w[r])) return -2; total += w[r]; }
  if (!(total > 0.0)) return -2;
  static const double none[1] = {0.0};
  sim::sep_cs(static_cast<std::size_t>(nx), mod, ldx > 0 ? X0 : none, ldx > 0 ? X1 : none, static_cast<std::size_t>(ldx), w, j, m, times, tmax, out);
  return 0;
} catch (...) { return -9; }

int sc_sim_frailty(int n, int m, int dist, double variance, const double* R, unsigned long long seed, double* out) try {
  if (n < 0 || m < 1 || m > 1000 || !out) return -1;
  if (!sim::generate_frailty(static_cast<std::size_t>(n), m, dist, variance, R, static_cast<std::uint64_t>(seed), out)) return -2;
  return 0;
} catch (...) { return -9; }

int sc_sim_cluster_uniform(int n, double variance, const double* logz, unsigned long long seed, double* out) try {
  if (n < 0 || !out || (n > 0 && !logz)) return -1;
  if (!sim::generate_cluster_uniform(static_cast<std::size_t>(n), variance, logz, static_cast<std::uint64_t>(seed), out)) return -2;
  return 0;
} catch (...) { return -9; }

int sc_sim_cure(int n, int mixture, int ldx, int pz, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                const double* theta, const double* X, const double* Z, double g0, const double* gamma, double tau, unsigned long long seed,
                double* time, int* cause, double* tlat, double* clat) try {
  if (n < 0 || pz < 0 || (mixture != 0 && mixture != 1) || !dist || !aft || !p || !xoff || !nknots || !theta || !time || !cause || !tlat || !clat ||
      (n > 0 && ldx > 0 && !X) || (n > 0 && pz > 0 && !Z) || (pz > 0 && !gamma)) return -1;
  if (!(tau > 0.0)) return -2;
  sim::CsModel m, c;
  if (!unpack(1, 0, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(pz); ++i) if (!std::isfinite(Z[i])) return -2;
  static const double none[1] = {0.0};
  if (!sim::generate_cure(static_cast<std::size_t>(n), mixture == 1, m, ldx > 0 ? X : none, static_cast<std::size_t>(ldx), pz > 0 ? Z : none,
                          static_cast<std::size_t>(pz), g0, pz > 0 ? gamma : none, tau, static_cast<std::uint64_t>(seed), time, cause, tlat, clat)) return -2;
  return 0;
} catch (...) { return -9; }

int sc_sim_cure_truth(int nx, int mixture, int ldx, int pz, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                      const double* theta, const double* X, const double* Z, double g0, const double* gamma, int m, const double* times, double tau,
                      double* pi, double* surv, double* rmst) try {
  if (nx <= 0 || m <= 0 || pz < 0 || ldx < 0 || (mixture != 0 && mixture != 1) || !dist || !aft || !p || !xoff || !nknots || !theta || (ldx > 0 && !X) ||
      (pz > 0 && (!Z || !gamma)) || !times || !pi || !surv || !rmst) return -1;
  sim::CsModel mod, dummy;
  if (!unpack(1, 0, dist, aft, p, xoff, nknots, knots, theta, mod, dummy, ldx)) return -2;
  if (!(tau >= 0.0) || !std::isfinite(tau) || !std::isfinite(g0)) return -2;
  for (int i = 0; i < m; ++i) if (!(times[i] >= 0.0) || !std::isfinite(times[i]) || (i > 0 && times[i] < times[i - 1])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(nx) * static_cast<std::size_t>(pz); ++i) if (!std::isfinite(Z[i])) return -2;
  for (int j = 0; j < pz; ++j) if (!std::isfinite(gamma[j])) return -2;
  static const double none[1] = {0.0};
  for (int r = 0; r < nx; ++r) {
    const double* row = (ldx > 0 ? X : none) + static_cast<std::size_t>(r) * static_cast<std::size_t>(ldx);
    double lin = g0;
    for (int j = 0; j < pz; ++j) lin += Z[static_cast<std::size_t>(r) * pz + j] * gamma[j];
    sim::truth_cure(mixture == 1, mod, row, lin, m, times, tau, pi + r, surv + static_cast<std::size_t>(r) * m, rmst + r);
  }
  return 0;
} catch (...) { return -9; }

int sc_sim_calib(int n, int K, const double* time, const int* cause, int kind, int ldx, const int* dist, const int* aft, const int* p, const int* xoff,
                 const int* nknots, const double* knots, const double* theta, const double* X, double a, double b, double target, const double* shares,
                 double* lambda, double* prob, double* step, double* min_cens, double* max_cens) try {
  if (n <= 0 || K < 1 || K > 64 || ldx < 0 || !time || !cause || !lambda || !prob || !step || !min_cens || !max_cens) return -1;
  if (kind == 0 && (!dist || !aft || !p || !xoff || !nknots || !theta || (ldx > 0 && !X))) return -1;
  sim::CsModel m, c;
  static const double none[1] = {0.0};
  if (kind == 0) {
    if (!unpack(1, 0, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return -2;
    for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  }
  return sim::calibrate(static_cast<std::size_t>(n), K, time, cause, kind, kind == 0 ? &m : nullptr, ldx > 0 && kind == 0 ? X : none,
                        static_cast<std::size_t>(kind == 0 ? ldx : 0), a, b, target, shares, lambda, prob, step, min_cens, max_cens);
} catch (...) { return -9; }

int sc_sim_piece(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                 const double* theta, const double* X, double a, double b, unsigned long long seed, double* time, int* cause) try {
  if (n < 0 || !dist || !aft || !p || !xoff || !nknots || !theta || !time || !cause || (n > 0 && ldx > 0 && !X)) return -1;
  if (!(a >= 0.0) || !std::isfinite(a) || !(b > a)) return -2;
  sim::CsModel m, c;
  if (!unpack(K, 0, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  static const double none[1] = {0.0};
  sim::generate_piece(static_cast<std::size_t>(n), m, ldx > 0 ? X : none, static_cast<std::size_t>(ldx), a, b, static_cast<std::uint64_t>(seed), time, cause);
  return 0;
} catch (...) { return -9; }

int sc_sim_piece_truth(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                       const double* theta, const double* X, double a, double b, double* dF, double* surv, double* rm) try {
  if (n < 0 || !dist || !aft || !p || !xoff || !nknots || !theta || !dF || !surv || !rm || (n > 0 && ldx > 0 && !X)) return -1;
  if (!(a >= 0.0) || !(b > a) || !std::isfinite(b)) return -2;
  sim::CsModel m, c;
  if (!unpack(K, 0, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X[i])) return -2;
  static const double none[1] = {0.0};
  sim::truth_piece(static_cast<std::size_t>(n), m, ldx > 0 ? X : none, static_cast<std::size_t>(ldx), a, b, dF, surv, rm);
  return 0;
} catch (...) { return -9; }

namespace {
bool marker_pars(double noise, double intercept, double slope) {
  return std::isfinite(noise) && (noise == 0.0 || noise >= 0.01) && std::isfinite(intercept) && std::isfinite(slope) && slope > 0.0;
}
}  // namespace

int sc_sim_curves(int n, int m, int K, const double* times, const double* cif, int step, unsigned long long seed, double* time, int* cause) try {
  if (n < 0 || m < 1 || K < 1 || !times || !cif || !time || !cause) return -1;
  for (int j = 0; j < m; ++j) if (!(times[j] >= 0.0) || !std::isfinite(times[j]) || (j && times[j] < times[j - 1])) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * m * K; ++i) if (!std::isfinite(cif[i])) return -2;
  sim::generate_curves(static_cast<std::size_t>(n), static_cast<std::size_t>(m), K, times, cif, step, static_cast<std::uint64_t>(seed), time, cause);
  return 0;
} catch (...) { return -9; }

int sc_sim_performance(int n, const double* estimate, const double* se, const double* lower, const double* upper, const double* p,
                       const double* truth, double null_value, double level, double alpha, double* out) try {
  if (n < 0 || !estimate || !se || !lower || !upper || !p || !truth || !out) return -1;
  if (!(level > 0.0 && level < 1.0) || !(alpha > 0.0 && alpha < 1.0)) return -2;
  sim::study_performance(static_cast<std::size_t>(n), estimate, se, lower, upper, p, truth, null_value, level, alpha, out);
  return 0;
} catch (...) { return -9; }

int sc_sim_seeds(int n, unsigned long long seed, int* out) try {
  if (n < 0 || !out) return -1;
  sim::study_seeds(static_cast<std::size_t>(n), static_cast<std::uint64_t>(seed), out);
  return 0;
} catch (...) { return -9; }

int sc_seed_stream(int seed, int k, int* out) try {
  if (!out) return -1;
  if (k < 0) return -2;
  *out = sim::stream_seed(seed, k);
  return 0;
} catch (...) { return -9; }

static bool pwx_ok(int n, int J, int K, const double* grid, const double* rate) {
  for (int j = 0; j < J; ++j) if (!std::isfinite(grid[j]) || !(grid[j] > (j ? grid[j - 1] : 0.0))) return false;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * J * K; ++i) if (!std::isfinite(rate[i]) || rate[i] < 0.0) return false;
  return true;
}

int sc_sim_pwx(int n, int J, int K, const double* grid, const double* rate, unsigned long long seed, double* time, int* cause) try {
  if (n < 0 || J < 1 || K < 1 || !grid || !rate || !time || !cause) return -1;
  if (!pwx_ok(n, J, K, grid, rate)) return -2;
  sim::generate_pwx(static_cast<std::size_t>(n), static_cast<std::size_t>(J), K, grid, rate, static_cast<std::uint64_t>(seed), time, cause);
  return 0;
} catch (...) { return -9; }

int sc_sim_pwx_truth(int n, int J, int K, const double* grid, const double* rate, int m, const double* times, double tau, double* cif,
                     double* surv, double* rmst) try {
  if (n < 0 || J < 1 || K < 1 || m < 0 || !grid || !rate || !times || !cif || !surv || !rmst) return -1;
  if (!pwx_ok(n, J, K, grid, rate) || !(tau >= 0.0 && tau <= grid[J - 1])) return -2;
  for (int l = 0; l < m; ++l) if (!(times[l] >= 0.0 && times[l] <= grid[J - 1]) || (l && times[l] < times[l - 1])) return -2;
  sim::truth_pwx(static_cast<std::size_t>(n), static_cast<std::size_t>(J), K, grid, rate, static_cast<std::size_t>(m), times, tau, cif, surv, rmst);
  return 0;
} catch (...) { return -9; }

int sc_trial_accrual(int n, int m, const double* cut, const double* rate, unsigned long long seed, double* entry) try {
  if (n < 0 || m < 1 || !cut || !rate || !entry) return -1;
  if (cut[0] != 0.0) return -2;
  double mass = 0.0;
  for (int j = 0; j < m; ++j) {
    if (!(cut[j + 1] > cut[j]) || !std::isfinite(cut[j + 1]) || !(rate[j] >= 0.0) || !std::isfinite(rate[j])) return -2;
    mass += rate[j] * (cut[j + 1] - cut[j]);
  }
  if (!(mass > 0.0)) return -2;
  sim::accrual_times(static_cast<std::size_t>(n), static_cast<std::size_t>(m), cut, rate, static_cast<std::uint64_t>(seed), entry);
  return 0;
} catch (...) { return -9; }

int sc_sim_switch(int n, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                  const double* theta, const double* X0, const double* X1, const double* rate, unsigned long long seed, double* time, int* cause, double* sw) try {
  if (n < 0 || !dist || !aft || !p || !xoff || !nknots || !theta || !rate || !time || !cause || !sw || (n > 0 && ldx > 0 && (!X0 || !X1))) return -1;
  sim::CsModel m, c;
  if (!unpack(K, 0, dist, aft, p, xoff, nknots, knots, theta, m, c, ldx)) return -2;
  for (std::size_t i = 0; i < static_cast<std::size_t>(n) * static_cast<std::size_t>(ldx); ++i) if (!std::isfinite(X0[i]) || !std::isfinite(X1[i])) return -2;
  for (int i = 0; i < n; ++i) if (!(rate[i] >= 0.0) || !std::isfinite(rate[i])) return -2;
  static const double none[1] = {0.0};
  sim::generate_switch(static_cast<std::size_t>(n), m, ldx > 0 ? X0 : none, ldx > 0 ? X1 : none, static_cast<std::size_t>(ldx), rate,
                       static_cast<std::uint64_t>(seed), time, cause, sw);
  return 0;
} catch (...) { return -9; }

int sc_sim_switch_truth(int nx, int K, int ldx, const int* dist, const int* aft, const int* p, const int* xoff, const int* nknots, const double* knots,
                        const double* theta, const double* X0, const double* X1, const double* rate, int m, const double* times, double tmax,
                        double tau_r, double* cif, double* surv, double* rmst) try {
  if (nx < 1 || m < 1 || !dist || !aft || !p || !xoff || !nknots || !theta || !rate || !times || !cif || !surv || !rmst || (ldx > 0 && (!X0 || !X1))) return -1;
  if (!(tau_r >= 0.0) || !std::isfinite(tau_r)) return -2;
  sim::CsModel md, c;
  if (!unpack(K, 0, dist, aft, p, xoff, nknots, knots, theta, md, c, ldx)) return -2;
  for (int j = 0; j < m; ++j) if (!(times[j] >= 0.0) || !std::isfinite(times[j]) || (j && times[j] < times[j - 1])) return -2;
  for (int i = 0; i < nx; ++i) if (!(rate[i] >= 0.0) || !std::isfinite(rate[i])) return -2;
  static const double none[1] = {0.0};
  for (int i = 0; i < nx; ++i)
    sim::truth_switch(md, ldx > 0 ? X0 + static_cast<std::size_t>(i) * ldx : none, ldx > 0 ? X1 + static_cast<std::size_t>(i) * ldx : none,
                      rate[i], static_cast<std::size_t>(m), times, tmax, tau_r, cif + static_cast<std::size_t>(i) * m * K, surv + static_cast<std::size_t>(i) * m, rmst + i);
  return 0;
} catch (...) { return -9; }

int sc_trial_looks(int n, const double* entry, const double* time, const int* counted, int nev, const double* events_target, int ncal,
                   const double* calendar, double end, double* when, int* events, int* enrolled, int* reached) try {
  if (n < 1 || !entry || !time || !counted || nev < 0 || ncal < 0 || (nev > 0) == (ncal > 0) || !when || !events || !enrolled || !reached) return -1;
  if ((nev > 0 && !events_target) || (ncal > 0 && !calendar) || !(end > 0.0) || !std::isfinite(end)) return -1;
  for (int i = 0; i < n; ++i) if (!(entry[i] >= 0.0) || !(time[i] >= 0.0)) return -2;
  for (int l = 0; l < nev; ++l) if (!(events_target[l] >= 1.0)) return -2;
  for (int l = 0; l < ncal; ++l) if (!(calendar[l] > 0.0) || !std::isfinite(calendar[l])) return -2;
  sim::trial_looks(static_cast<std::size_t>(n), entry, time, counted, static_cast<std::size_t>(nev), events_target,
                   static_cast<std::size_t>(ncal), calendar, end, when, events, enrolled, reached);
  return 0;
} catch (...) { return -9; }

int sc_trial_cut(int n, const double* entry, const double* time, const int* status, double c, double* time_out, int* status_out) try {
  if (n < 0 || !entry || !time || !status || !time_out || !status_out) return -1;
  if (!(c > 0.0) || !std::isfinite(c)) return -2;
  sim::trial_cut(static_cast<std::size_t>(n), entry, time, status, c, time_out, status_out);
  return 0;
} catch (...) { return -9; }

int sc_sim_marker(int n, const double* risk, double noise, double intercept, double slope, unsigned long long seed, double* score, double* pred) try {
  if (n < 0 || !score || !pred || (n > 0 && !risk)) return -1;
  if (!marker_pars(noise, intercept, slope)) return -2;
  for (int i = 0; i < n; ++i) if (!(risk[i] >= 0.0 && risk[i] <= 1.0 + 1e-8)) return -2;
  sim::generate_marker(static_cast<std::size_t>(n), risk, noise, intercept, slope, static_cast<std::uint64_t>(seed), score, pred);
  return 0;
} catch (...) { return -9; }

int sc_sim_marker_truth(int N, int G, const double* F, double noise, double intercept, double slope, int nthr, const double* thr, int ncurve,
                        const double* p_curve, double* out, double* curve, double* nb, double* nb_all) try {
  if (N < 1 || N > 100000 || G < 1 || G > 10000 || nthr < 0 || ncurve < 0 || !F || !out || (nthr > 0 && (!thr || !nb || !nb_all)) ||
      (ncurve > 0 && (!p_curve || !curve))) return -1;
  if (!marker_pars(noise, intercept, slope)) return -2;
  for (int i = 0; i < N; ++i) {
    double last = 0.0;
    for (int g = 0; g < G; ++g) {
      const double v = F[static_cast<std::size_t>(i) * G + g];
      if (!(v >= last - 1e-8 && v <= 1.0 + 1e-8)) return -2;
      last = v;
    }
  }
  for (int l = 0; l < nthr; ++l) if (!(thr[l] >= 0.0 && thr[l] < 1.0)) return -2;
  for (int c = 0; c < ncurve; ++c) if (!(p_curve[c] > 0.0 && p_curve[c] < 1.0)) return -2;
  sim::marker_truth(static_cast<std::size_t>(N), static_cast<std::size_t>(G), F, noise, intercept, slope, static_cast<std::size_t>(nthr), thr,
                    static_cast<std::size_t>(ncurve), p_curve, out, curve, nb, nb_all);
  return 0;
} catch (...) { return -9; }
