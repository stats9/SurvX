// survcore: parametric cure models.
//   Mixture cure model (Boag 1949; Berkson & Gage 1952; Farewell 1982, Biometrics 38:1041-1046):
//        S(t | x, z) = pi(z) + {1 - pi(z)} S_u(t | x),
//   where pi(z) = expit(gamma'z) is the cured fraction and S_u the survival of the uncured, a
//   parametric model of parametric.hpp (any distribution, PH or AFT) with covariates x.
//   Non-mixture (promotion time, bounded cumulative hazard) cure model (Yakovlev & Tsodikov 1996;
//   Chen, Ibrahim & Sinha 1999, JASA 94:909-919, sec. 2, eq. (2): S_p(t) = exp{-theta F(t)}):
//        S(t | x, z) = pi(z)^{F_u(t | x)} = exp{-theta(z) F_u(t | x)},  theta = -log pi,
//   with the same parametrisation of pi, so that pi(z) is again the cured fraction (as in
//   flexsurvcure, Amdahl 2022).
// Delayed entry: contributions are divided by S(entry | x, z) (Klein & Moeschberger 2003, Sec. 3.5, text after eq. (3.5.1)).
// Case weights multiply each log-likelihood contribution (weighted likelihood; with whole-number weights the fit equals that of
// replicated rows). The robust variance over clusters is formed by sc_cure_fit2 from the subject scores below (Lin & Wei 1989,
// JASA 84:1074-1078, applied to the cure likelihood as survreg applies it to the parametric one: extension, project rule 10(c),
// validated by the identity with replicated rows and by a numerical jackknife in validation/oracle_tests).
// The latency enters through log f_u(t), log S_u(t) and log S_u(entry) and their exact local
// derivatives from par_local_all; the cure part is differentiated analytically.
#pragma once
#include <algorithm>
#include <cmath>
#include <memory>
#include <numeric>
#include <vector>
#include "parametric.hpp"

namespace survcore {

struct CureData {
  int n = 0;
  const double* entry = nullptr;
  const double* time = nullptr;
  const int* status = nullptr;
  const double* Xl = nullptr;   // n x pl, latency covariates
  const double* Xc = nullptr;   // n x pc, cure covariates
  const double* weights = nullptr;   // case weights (null: 1)
};

struct CureModel {
  ParSpec sp;        // latency; sp.p = pl
  int pc = 0;        // cure covariates (without the intercept)
  bool mixture = true;
  CureData dat;

  int npar() const { return sp.npar() + 1 + pc; }

  // logarithms of the times, computed once per fit where the latency reads the time only through them (par_local)
  std::vector<double> log_time, log_entry;
  void prepare() {
    if (!par_keeps_logs(sp)) return;
    log_time.resize(dat.n);
    for (int i = 0; i < dat.n; ++i) log_time[i] = std::log(dat.time[i]);
    if (!dat.entry) return;
    log_entry.assign(dat.n, 0.0);
    for (int i = 0; i < dat.n; ++i) if (dat.entry[i] > 0.0) log_entry[i] = std::log(dat.entry[i]);
  }

  // Everything of one evaluation that is common to the subjects, and the working space of one contribution: value l, gradient g (q + 1)
  // and lower triangle of the Hessian H ((q + 1)^2) in the local variables (u, shape_1..shape_ns, c), with c = gamma'z the logit of the
  // cured fraction; q = 1 + ns.
  struct Work {
    int q, Q;
    const double* sh;
    AftKeep at_time, at_entry;
    std::unique_ptr<par_detail::GGTails> tails;
    const AftKeep *kt = nullptr, *ke = nullptr;
    double l = 0.0;
    SmallBuf<12> g, gA;
    SmallBuf<144> H, HA;
    Work(const CureModel& m, const std::vector<double>& th)
        : q(1 + m.sp.nshape()), Q(q + 1), sh(th.data() + 1 + m.sp.p), g(Q), gA(q), H(static_cast<std::size_t>(Q) * Q), HA(static_cast<std::size_t>(q) * q) {
      ParData d; d.n = m.dat.n; d.entry = m.dat.entry; d.time = m.dat.time; d.status = m.dat.status; d.X = m.dat.Xl;
      tails = par_tails(m.sp, d, th, !m.mixture);
      if (tails) { at_time.tails = at_entry.tails = tails.get(); kt = &at_time; ke = &at_entry; }
      if (m.log_time.empty()) return;
      at_time.log_time = m.log_time.data(); at_entry.log_time = m.log_entry.empty() ? nullptr : m.log_entry.data();
      at_time.common = at_entry.common = true;
      if (m.sp.dist != PD_EXPONENTIAL) { at_time.sigma = at_entry.sigma = std::exp(sh[0]); at_time.log_sigma = at_entry.log_sigma = std::log(at_time.sigma); }
      kt = &at_time; ke = &at_entry;
    }
  };

  // contribution of subject i with status d, entry e and time t
  void local(int i, double e, double t, int d, double u, double c, Work& w) const {
    const int q = w.q, Q = w.Q;
    double *g = w.g.data(), *H = w.H.data(), *gA = w.gA.data(), *HA = w.HA.data();
    for (int a = 0; a < Q; ++a) g[a] = 0.0;
    for (int a = 0; a < Q * Q; ++a) H[a] = 0.0;
    double l = 0.0;
    const double ec = std::exp(-c), pi = 1.0 / (1.0 + ec);
    const double om = 1.0 - pi;                         // uncured probability
    const double pi1 = pi * om, pi2 = pi1 * (1.0 - 2.0 * pi);
    const double th = mixture ? 0.0 : std::log1p(ec);   // theta = -log pi
    // adds s * (term in c and the latency component (L, gA, HA)) for the survival part at a time
    auto surv_part = [&](double L, double s) {
      const double S = std::exp(L), F = 1.0 - S;
      if (mixture) {
        const double D = pi + om * S, iD = 1.0 / D;
        const double r = om * S * iD, m = pi1 * F * iD;
        l += s * std::log(D);
        g[q] += s * m;
        H[q * Q + q] += s * (pi2 * F * iD - m * m);
        const double cv = -s * pi1 * S * iD * iD, sr = s * r, sr2 = s * (r - r * r);
        for (int a = 0; a < q; ++a) {
          g[a] += sr * gA[a];
          H[q * Q + a] += cv * gA[a];
          for (int b = 0; b <= a; ++b) H[a * Q + b] += sr2 * gA[a] * gA[b] + sr * HA[a * q + b];
        }
      } else {
        l += s * (-th * F);
        g[q] += s * om * F;
        H[q * Q + q] += s * (-pi1 * F);
        const double cv = -s * om * S, sr = s * th * S;
        for (int a = 0; a < q; ++a) {
          g[a] += sr * gA[a];
          H[q * Q + a] += cv * gA[a];
          for (int b = 0; b <= a; ++b) H[a * Q + b] += sr * (gA[a] * gA[b] + HA[a * q + b]);
        }
      }
    };
    double L;
    // survival part at t (censored), or the density at t (event)
    if (d) {
      par_local_all(sp, 0.0, t, 1, u, w.sh, L, gA, HA, w.kt, i);           // log f_u(t)
      if (!std::isfinite(L)) { w.l = -INFINITY; return; }
      l += L;
      for (int a = 0; a < q; ++a) { g[a] += gA[a]; for (int b = 0; b <= a; ++b) H[a * Q + b] += HA[a * q + b]; }
      if (mixture) {
        l += std::log(om); g[q] += -pi; H[q * Q + q] += -pi1;
      } else {
        l += std::log(th); g[q] += -om / th; H[q * Q + q] += (pi1 * th - om * om) / (th * th);
        par_local_all(sp, 0.0, t, 0, u, w.sh, L, gA, HA, w.kt, i);         // log S_u(t)
        surv_part(L, 1.0);                                                 // -theta F_u(t)
      }
    } else {
      par_local_all(sp, 0.0, t, 0, u, w.sh, L, gA, HA, w.kt, i);
      surv_part(L, 1.0);
    }
    if (e > 0.0) {
      par_local_all(sp, 0.0, e, 0, u, w.sh, L, gA, HA, w.ke, i);           // log S_u(entry)
      surv_part(L, -1.0);
    }
    w.l = l;
  }

  // local contribution of subject i at th in w; returns the case weight (0: the subject does not contribute)
  double subject(int i, const std::vector<double>& th, Work& w) const {
    const int c0 = sp.npar();
    const double wt = dat.weights ? dat.weights[i] : 1.0;
    if (wt == 0.0) { w.l = 0.0; return 0.0; }
    const double* xc = dat.Xc + static_cast<std::size_t>(i) * pc;
    double c = th[c0];
    for (int j = 0; j < pc; ++j) c += xc[j] * th[c0 + 1 + j];
    local(i, dat.entry ? dat.entry[i] : 0.0, dat.time[i], dat.status[i], par_u(sp, dat.Xl + static_cast<std::size_t>(i) * sp.p, th), c, w);
    return wt;
  }

  // The parameters are (latency: 1, x; shapes; cure: 1, z): the local variable u has the row (1, x), c the row (1, z).
  void eval(const std::vector<double>& th, Eval& ev, bool hess) const {
    const int P = npar(), pl = sp.p, ns = sp.nshape(), c0 = sp.npar();
    ev.ll = 0.0; ev.g.assign(P, 0.0);
    if (hess) ev.H = Mat(P);
    Work w(*this, th);
    const int q = w.q, Q = w.Q;
    const double *g = w.g.data(), *H = w.H.data();
    std::vector<double> xb(pl + 1, 1.0), zb(pc + 1, 1.0);
    double *x = xb.data(), *z = zb.data(), *G = ev.g.data();
    for (int i = 0; i < dat.n; ++i) {
      const double wt = subject(i, th, w);
      if (wt == 0.0) continue;
      ev.ll += wt * w.l;
      if (!std::isfinite(w.l)) continue;
      const double *xl = dat.Xl + static_cast<std::size_t>(i) * pl, *xc = dat.Xc + static_cast<std::size_t>(i) * pc;
      for (int j = 0; j < pl; ++j) x[1 + j] = xl[j];
      for (int j = 0; j < pc; ++j) z[1 + j] = xc[j];
      const double gu = wt * g[0], gc = wt * g[q];
      for (int a = 0; a <= pl; ++a) G[a] += gu * x[a];
      for (int a = 0; a < ns; ++a) G[1 + pl + a] += wt * g[1 + a];
      for (int a = 0; a <= pc; ++a) G[c0 + a] += gc * z[a];
      if (!hess) continue;
      for (int a = 0; a <= pl; ++a) {
        const double h = wt * H[0] * x[a];
        double* row = &ev.H(a, 0);
        for (int b = 0; b <= a; ++b) row[b] -= h * x[b];
      }
      for (int a = 0; a < ns; ++a) {
        const double h = wt * H[(1 + a) * Q];
        double* row = &ev.H(1 + pl + a, 0);
        for (int b = 0; b <= pl; ++b) row[b] -= h * x[b];
        for (int b = 0; b <= a; ++b) row[1 + pl + b] -= wt * H[(1 + a) * Q + 1 + b];
      }
      for (int a = 0; a <= pc; ++a) {
        const double wz = wt * z[a], h = wz * H[q * Q], hc = wz * H[q * Q + q];
        double* row = &ev.H(c0 + a, 0);
        for (int b = 0; b <= pl; ++b) row[b] -= h * x[b];
        for (int b = 0; b < ns; ++b) row[1 + pl + b] -= wz * H[q * Q + 1 + b];
        for (int b = 0; b <= a; ++b) row[c0 + b] -= hc * z[b];
      }
    }
    if (!std::isfinite(ev.ll)) ev.ll = -std::numeric_limits<double>::infinity();
    if (hess) for (int a = 0; a < P; ++a) for (int b = a + 1; b < P; ++b) ev.H(a, b) = ev.H(b, a);
  }

  // score of every subject (weight included), n x P row-major, at th: the terms whose sum is the gradient
  void scores(const std::vector<double>& th, double* S) const {
    const int P = npar(), pl = sp.p, ns = sp.nshape(), c0 = sp.npar();
    Work w(*this, th);
    const double* g = w.g.data();
    for (int i = 0; i < dat.n; ++i) {
      double* s = S + static_cast<std::size_t>(i) * P;
      for (int a = 0; a < P; ++a) s[a] = 0.0;
      const double wt = subject(i, th, w);
      if (wt == 0.0 || !std::isfinite(w.l)) continue;
      const double *xl = dat.Xl + static_cast<std::size_t>(i) * pl, *xc = dat.Xc + static_cast<std::size_t>(i) * pc;
      const double gu = wt * g[0], gc = wt * g[w.q];
      s[0] = gu;
      for (int j = 0; j < pl; ++j) s[1 + j] = gu * xl[j];
      for (int a = 0; a < ns; ++a) s[1 + pl + a] = wt * g[1 + a];
      s[c0] = gc;
      for (int j = 0; j < pc; ++j) s[c0 + 1 + j] = gc * xc[j];
    }
  }
};

// A subsample of about `size` subjects for a search from distant starting values: every k-th subject in the order of the times, so that the
// events, the times and the end of follow-up are represented as in the whole sample. Empty (dat.n = 0) when it would hold fewer than 20
// events per parameter. Only starting values come from it; every estimate is a maximum of the likelihood of the whole sample.
struct CureSample {
  std::vector<double> entry, time, Xl, Xc, weights;
  std::vector<int> status;
  CureModel m;
  CureSample(const CureModel& full, int size) : m(full) {
    const CureData& a = full.dat;
    m.dat = CureData(); m.log_time.clear(); m.log_entry.clear();
    const int step = a.n / size, pl = full.sp.p, pc = full.pc;
    if (step < 2) return;
    std::vector<int> o(a.n);
    std::iota(o.begin(), o.end(), 0);
    std::sort(o.begin(), o.end(), [&](int i, int j) { return a.time[i] < a.time[j] || (a.time[i] == a.time[j] && i < j); });
    int events = 0;
    for (int k = step / 2; k < a.n; k += step) {
      const int i = o[k];
      time.push_back(a.time[i]); status.push_back(a.status[i]);
      if (a.entry) entry.push_back(a.entry[i]);
      if (a.weights) weights.push_back(a.weights[i]);
      Xl.insert(Xl.end(), a.Xl + static_cast<std::size_t>(i) * pl, a.Xl + static_cast<std::size_t>(i + 1) * pl);
      Xc.insert(Xc.end(), a.Xc + static_cast<std::size_t>(i) * pc, a.Xc + static_cast<std::size_t>(i + 1) * pc);
      events += a.status[i] && (!a.weights || a.weights[i] > 0.0) ? 1 : 0;
    }
    if (events < 20 * full.npar()) return;
    m.dat.n = static_cast<int>(time.size()); m.dat.time = time.data(); m.dat.status = status.data(); m.dat.Xl = Xl.data(); m.dat.Xc = Xc.data();
    if (a.entry) m.dat.entry = entry.data();
    if (a.weights) m.dat.weights = weights.data();
    m.prepare();
  }
  CureSample(const CureSample&) = delete;
  CureSample& operator=(const CureSample&) = delete;
};

// survival of the cure model at t for latency row xl and cure row xc
inline double cure_surv(const CureModel& m, const std::vector<double>& th, const double* xl, const double* xc, double t,
                        double* hazard = nullptr, double* surv_u = nullptr, double* cured = nullptr) {
  const int c0 = m.sp.npar();
  double c = th[c0];
  for (int j = 0; j < m.pc; ++j) c += xc[j] * th[c0 + 1 + j];
  const double pi = 1.0 / (1.0 + std::exp(-c));
  if (cured) *cured = pi;
  const ParQ q = par_hazard(m.sp, th, xl, t);               // at time 0 and at infinity: the limits of the hazard
  const double Su = std::exp(-q.H), hu = std::exp(q.logh);
  const double fu = Su > 0.0 ? hu * Su : 0.0;               // the density vanishes where S_u does (hu may be infinite there)
  if (surv_u) *surv_u = Su;
  double S;
  if (m.mixture) {
    S = pi + (1.0 - pi) * Su;
    if (hazard) *hazard = pi > 0.0 ? (pi < 1.0 ? (1.0 - pi) * fu / S : 0.0) : hu;
  } else {
    const double theta = std::log1p(std::exp(-c));
    S = std::exp(-theta * (1.0 - Su));
    if (hazard) *hazard = theta > 0.0 ? theta * fu : 0.0;
  }
  return S;
}

// Survival S(t) of the population (uncured false) or of the uncured (true); with minus_failure the value S - 1 = -F, computed without the
// subtraction. Both have the same derivatives; a difference of two values keeps its digits with the one that is smaller in size.
inline double cure_surv_side(const CureModel& m, const std::vector<double>& th, const double* xl, const double* xc, double t, bool uncured,
                             bool minus_failure) {
  const double H = par_hazard(m.sp, th, xl, t).H;
  if (uncured) return minus_failure ? std::expm1(-H) : std::exp(-H);
  const int c0 = m.sp.npar();
  double c = th[c0];
  for (int j = 0; j < m.pc; ++j) c += xc[j] * th[c0 + 1 + j];
  if (m.mixture) {
    const double q = 1.0 / (1.0 + std::exp(c));             // 1 - pi
    return minus_failure ? q * std::expm1(-H) : 1.0 / (1.0 + std::exp(-c)) + q * std::exp(-H);
  }
  const double Hp = std::log1p(std::exp(-c)) * std::expm1(-H);
  return minus_failure ? std::expm1(Hp) : std::exp(Hp);
}

// Cumulative hazard -log S(t) of the population, from the probability 1 - S where that is the smaller one: at early times S is close to 1 and its logarithm has few digits.
inline double cure_cumhaz(const CureModel& m, const std::vector<double>& th, const double* xl, const double* xc, double t) {
  const double Hu = par_hazard(m.sp, th, xl, t).H;
  const int c0 = m.sp.npar();
  double c = th[c0];
  for (int j = 0; j < m.pc; ++j) c += xc[j] * th[c0 + 1 + j];
  const double Fu = -std::expm1(-Hu);
  if (!m.mixture) return std::log1p(std::exp(-c)) * Fu;
  const double F = Fu / (1.0 + std::exp(c));                // (1 - pi) F_u
  return F < 0.5 ? -std::log1p(-F) : -std::log(1.0 / (1.0 + std::exp(-c)) + std::exp(-Hu) / (1.0 + std::exp(c)));
}

}  // namespace survcore
