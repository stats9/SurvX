// survcore: direct parametric models of all causes whose long-run incidences add up to one (same parametrisation of F_1(t; z) as
// directcif.hpp): F_2(t; z) = {1 - F_1(infinity; z)} G(t), Shi, Cheng & Jeong (2013), eq. (7), and its extension to K causes.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "directcif.hpp"

namespace survcore {

// ---------------------------------------------------------------------------
// Two causes: Shi, Cheng & Jeong (2013), Biom J 55:82-96.
//
//   F_1(t; z) : any direct model with a plateau below one (directcif.hpp),
//   F_2(t; z) = p_2(z) G(t),   p_2(z) = 1 - F_1(infinity; z)                         (their eq. 7)
//
// so that F_1(infinity; z) + F_2(infinity; z) = 1 for every z (their eq. 1). G is the
// distribution function of the time to a cause 2 event given that it occurs; it has no
// covariates. The paper uses the modified logistic form, G(t) = [e^{b(t-c)} - e^{-bc}] /
// [1 + e^{b(t-c)}]; the Weibull, log-logistic and log-normal forms are offered in addition.
// Likelihood (their eq. 5): f_1 for cause 1 events, p_2(z) g(t) for cause 2 events and
// 1 - F_1(t; z) - p_2(z) G(t) for censored observations.
// Parameters: block of cause 1 as in DirectSpec, then the two parameters of G:
//   logistic (log b, c); Weibull, log-logistic (log lambda, log kappa); log-normal (mu, log sigma).
// ---------------------------------------------------------------------------
// Limits. For c -> -infinity the modified logistic form tends to the exponential distribution, since
//   G(t) = (1 - e^{-bt}) / (1 + e^{bc} e^{-bt});
// the family does not contain this limit. When the timing of the cause is exponential, or more dispersed, the likelihood increases
// along c -> -infinity and has no maximum (cond_at_limit); the Weibull form contains the exponential distribution (kappa = 1).
enum CondFamily : int { COND_LOGISTIC = 0, COND_WEIBULL = 1, COND_LOGLOGISTIC = 2, COND_LOGNORMAL = 3 };
constexpr int COND_COUNT = 4;

// True when the time distribution with parameters a, b is the exponential limit of the modified logistic family to four digits:
// e^{bc} < 1e-4, the largest relative difference between the two distribution functions.
inline bool cond_at_limit(int family, double a, double b) { return family == COND_LOGISTIC && std::exp(a) * b < -9.210340371976182; }

// G(t) and log g(t) with a, b the two parameters. t = infinity: G = 1.
template <class T>
void cond_Gg(int family, double t, const T& a, const T& b, T& G, T* logg) {
  if (std::isinf(t)) { G = T(1.0); return; }
  if (family == COND_LOGISTIC) {
    const T rate = t_exp(a), x = rate * ((-1.0) * b + t), bt = t * rate;
    G = t_sigmoid(x) * ((-1.0) * t_expm1((-1.0) * bt));
    if (logg) *logg = a + x + t_softplus((-1.0) * (rate * b)) + (-2.0) * t_softplus(x);
    return;
  }
  const double lt = std::log(t);
  if (family == COND_LOGNORMAL) {
    const T z = t_exp((-1.0) * b) * ((-1.0) * a + lt);
    G = t_normcdf(z);
    if (logg) *logg = (-0.5) * (z * z) + (-1.0) * b + (-0.9189385332046727 - lt);
    return;
  }
  const T lw = t_exp(b) * (a + lt);
  if (family == COND_WEIBULL) {
    const T w = t_exp(lw);
    G = (-1.0) * t_expm1((-1.0) * w);
    if (logg) *logg = b + lw + (-1.0) * w + (-lt);
  } else {
    G = t_sigmoid(lw);
    if (logg) *logg = b + lw + (-2.0) * t_softplus(lw) + (-lt);
  }
}

// Start values for one competing cause (2): cause 1 block from the joint start values; G from the observed cause 2 event times.
inline std::vector<double> constrained_start(std::size_t n, const double* time, const int* cause, const DirectSpec& s, int family) {
  DirectSpec s2 = s;
  s2.K = 2;
  s2.alpha_free.assign(2, s.alpha_free[0]); s2.alpha_value.assign(2, s.alpha_value[0]);
  s2.baseline.assign(2, s.baseline[0]); s2.knots.assign(2, s.knots[0]);
  const std::vector<double> th2 = direct_start(n, time, cause, s2);
  const std::size_t P1 = s.nparam();
  std::vector<double> th(th2.begin(), th2.begin() + static_cast<std::ptrdiff_t>(P1));
  std::vector<double> t2;
  for (std::size_t i = 0; i < n; ++i) if (cause[i] == 2 && time[i] > 0.0) t2.push_back(time[i]);
  double a = 0.0, b = 0.0;
  if (!t2.empty()) {
    std::sort(t2.begin(), t2.end());
    const double med = t2[t2.size() / 2];
    double ml = 0.0, sl = 0.0;
    for (double v : t2) ml += std::log(v);
    ml /= static_cast<double>(t2.size());
    for (double v : t2) sl += (std::log(v) - ml) * (std::log(v) - ml);
    sl = std::sqrt(sl / static_cast<double>(t2.size()));
    if (!(sl > 0.05)) sl = 0.5;
    switch (family) {
      case COND_LOGISTIC: a = std::log(2.0 / med); b = 0.5 * med; break;     // rate 2/median, centre below the median
      case COND_WEIBULL: a = -std::log(med) + std::log(std::log(2.0)) * sl / 1.2825; b = std::log(1.2825 / sl); break;
      case COND_LOGLOGISTIC: a = -ml; b = std::log(1.8138 / sl); break;       // sd of a logistic variable = pi / sqrt(3)
      default: a = ml; b = std::log(sl); break;
    }
  }
  th.push_back(a); th.push_back(b);
  return th;
}

// ---------------------------------------------------------------------------
// K >= 2 causes (extension of Shi, Cheng & Jeong 2013).
//
//   F_1(t; z) : direct model with a plateau p_1(z) = F_1(infinity; z) < 1 (directcif.hpp),
//   F_k(t; z) = {1 - p_1(z)} pi_k(z) G_k(t),   k = 2, ..., K,
//   pi_k(z)   = exp(l_k) / sum_{j=2..K} exp(l_j),  l_2 = 0,  l_k = gamma_k + delta_k' z (k >= 3),
//
// so that sum_k F_k(infinity; z) = 1 for every z: the cause of interest keeps the direct
// regression model of Shi et al. (effects on its cumulative incidence), and the remaining
// long-run risk is shared among the competing causes by a multinomial logit, each with its own
// distribution G_k of the time to the event given that it occurs (no covariates, as in Shi et
// al.). With K = 2, pi_2 = 1 and the model is that of Shi et al. (above).
// Parameters: block of cause 1 (DirectSpec), then (a_k, b_k) of G_k for k = 2..K, then
// (gamma_k, delta_k) for k = 3..K.
// Likelihood: f_1(t) for cause 1 events; {1 - p_1} pi_k g_k(t) for cause k events;
// S = 1 - F_1(t) - {1 - p_1} sum_k pi_k G_k(t) for censored observations.
//
// Covariates of the time distributions (optional, CondCovariates). G_k may depend on covariates
// through an accelerated failure time model with, optionally, a regression for its shape:
//   G_k(t | w, v) = G_k0(t e^{-u}; shape shifted by s),  u = eta_k' w,  s = zeta_k' v,
// so that e^{eta} is a time ratio (> 1: events of type k come later). In the two parameters of
// cond_Gg this is, exactly,
//   Weibull, log-logistic (a = log lambda, b = log kappa):  a - u,  b + s
//   log-normal            (a = mu,         b = log sigma):  a + u,  b + s
//   modified logistic     (a = log rate,   b = centre c):   a - u + s,  b e^u
// (for the logistic form s multiplies the rate with the centre fixed, i.e. it changes the
// dimensionless steepness rate * c). Every G_k(. | w, v) is a distribution function, so the
// incidences still add up to one for every subject. The proportion of the competing causes and
// their shares are not affected by w and v; only the timing of the events is.
// Parameters (appended, so that the layout without these covariates is unchanged): eta_k for
// k = 2..K (the columns wcol[k-2] of W), then zeta_k for k = 2..K (the columns vcol[k-2] of V).
// Derivatives: the local variables of G_k are (a_k, b_k, u, s), slots 0..3 of D2, so that
// gradients and Hessians stay exact.
// ---------------------------------------------------------------------------
struct CondCovariates {
  const double* W = nullptr;              // n x nw, row-major: covariates of the location (time ratio)
  std::size_t nw = 0;
  const double* V = nullptr;              // n x nv, row-major: covariates of the shape
  std::size_t nv = 0;
  std::vector<std::vector<std::size_t>> wcol, vcol;   // per competing cause k = 2..K (index k - 2): columns used
  bool empty() const {
    for (const auto& c : wcol) if (!c.empty()) return false;
    for (const auto& c : vcol) if (!c.empty()) return false;
    return true;
  }
};

class ConstrainedKModel : public DirectCIFModel {
 public:
  // cause: 0 = censored, 1 = modelled directly, 2..K = competing causes; family[k-2] for G_k.
  ConstrainedKModel(std::size_t n, const double* time, const int* cause, const double* X, const DirectSpec& spec,
                    int K, const std::vector<int>& family, const CondCovariates& cov = CondCovariates())
      : DirectCIFModel(n, time, cause, X, spec), K_(K), fam_(family), P1_(spec.nparam()), cov_(cov) {
    const std::size_t Kc = static_cast<std::size_t>(K_ - 1);
    PG_ = P1_ + 2 * Kc;
    PT_ = PG_ + static_cast<std::size_t>(K_ - 2) * (1 + spec.p);
    cov_.wcol.resize(Kc);
    cov_.vcol.resize(Kc);
    has_cov_ = !cov_.empty();
    epos_.assign(Kc, 0); zpos_.assign(Kc, 0);
    std::size_t o = PT_;
    for (std::size_t k = 0; k < Kc; ++k) { epos_[k] = o; o += cov_.wcol[k].size(); }
    for (std::size_t k = 0; k < Kc; ++k) { zpos_[k] = o; o += cov_.vcol[k].size(); }
    PA_ = o;
  }
  std::size_t nparam() const { return PA_; }
  std::size_t nparam_base() const { return PT_; }          // without the covariates of the G_k
  bool has_cond_covariates() const { return has_cov_; }
  const double* data_X() const { return X_; }
  const CondCovariates& cond_covariates() const { return cov_; }
  const double* entry_data() const { return entry_; }      // entry times (null: none), ADR-029
  const double* weight_data() const { return w_; }         // case weights (null: 1)
  int K() const { return K_; }
  const std::vector<int>& families() const { return fam_; }
  std::size_t gpos(int k) const { return P1_ + 2 * static_cast<std::size_t>(k - 2); }               // a_k, b_k
  std::size_t lpos(int k) const { return PG_ + static_cast<std::size_t>(k - 3) * (1 + s_.p); }     // gamma_k, delta_k
  std::size_t epos(int k) const { return epos_[static_cast<std::size_t>(k - 2)]; }                // eta_k
  std::size_t zpos(int k) const { return zpos_[static_cast<std::size_t>(k - 2)]; }                // zeta_k
  bool feasible_in_range(const std::vector<double>&) const { return true; }

  // G_k(t) (and log g_k(t) when logg is given) for the covariate rows w (length nw) and v (length
  // nv) of one subject, as D2 in the local variables (a_k, b_k, u, s); terms (optional) receive
  // the map from the local variables to the parameters. Without covariates for G_k this is
  // exactly cond_Gg in (a_k, b_k).
  void cond_local(const std::vector<double>& th, int k, double t, const double* w, const double* v, D2& G, D2* logg,
                  std::vector<Term>* terms) const {
    const std::size_t o = gpos(k), kk = static_cast<std::size_t>(k - 2);
    const std::vector<std::size_t>& wc = cov_.wcol[kk];
    const std::vector<std::size_t>& vc = cov_.vcol[kk];
    D2 a = D2::variable(0, th[o]), b = D2::variable(1, th[o + 1]);
    if (!wc.empty() || !vc.empty()) {
      double uv = 0.0, sv = 0.0;
      for (std::size_t j = 0; j < wc.size(); ++j) uv += th[epos_[kk] + j] * w[wc[j]];
      for (std::size_t j = 0; j < vc.size(); ++j) sv += th[zpos_[kk] + j] * v[vc[j]];
      const D2 u = D2::variable(2, uv), s = D2::variable(3, sv);
      switch (fam_[kk]) {
        case COND_LOGISTIC: a = a - u + s; b = b * exp(u); break;
        case COND_LOGNORMAL: a = a + u; b = b + s; break;
        default: a = a - u; b = b + s; break;
      }
    }
    cond_Gg<D2>(fam_[kk], t, a, b, G, logg);
    if (terms) {
      terms->clear();
      terms->push_back({o, 0, 1.0});
      terms->push_back({o + 1, 1, 1.0});
      for (std::size_t j = 0; j < wc.size(); ++j) terms->push_back({epos_[kk] + j, 2, w[wc[j]]});
      for (std::size_t j = 0; j < vc.size(); ++j) terms->push_back({zpos_[kk] + j, 3, v[vc[j]]});
    }
  }
  // covariate rows of subject i (null without covariates)
  const double* wrow(std::size_t i) const { return cov_.W ? cov_.W + i * cov_.nw : nullptr; }
  const double* vrow(std::size_t i) const { return cov_.V ? cov_.V + i * cov_.nv : nullptr; }

  // shares pi_k, k = 2..K (index k - 2)
  void shares(const std::vector<double>& th, const double* x, std::vector<double>& pi) const {
    pi.assign(static_cast<std::size_t>(K_ - 1), 0.0);
    std::vector<double> l(static_cast<std::size_t>(K_ - 1), 0.0);
    double mx = 0.0;
    for (int k = 3; k <= K_; ++k) {
      const std::size_t o = lpos(k);
      double v = th[o];
      for (std::size_t r = 0; r < s_.p; ++r) v += th[o + 1 + r] * x[r];
      l[k - 2] = v; mx = std::fmax(mx, v);
    }
    double sum = 0.0;
    for (std::size_t j = 0; j < l.size(); ++j) { pi[j] = std::exp(l[j] - mx); sum += pi[j]; }
    for (double& v : pi) v /= sum;
  }

  // CIF of cause k at time t for the covariate row x (and the rows w, v of the covariates of the
  // G_k, needed only when the model has them).
  double cifk(const std::vector<double>& th, int k, const double* x, double t, const double* w = nullptr,
              const double* v = nullptr) const {
    if (t <= 0.0) return 0.0;
    if (k == 1) return cif(th, 0, x, t);
    const double q = 1.0 - cif(th, 0, x, std::numeric_limits<double>::infinity());
    std::vector<double> pi;
    shares(th, x, pi);
    double G = 1.0;
    if (has_cov_) { D2 Gd; cond_local(th, k, t, w, v, Gd, nullptr, nullptr); G = Gd.v; }
    else cond_Gg<double>(fam_[k - 2], t, th[gpos(k)], th[gpos(k) + 1], G, nullptr);
    return q * pi[k - 2] * G;
  }
  double cifk_grad(const std::vector<double>& th, int k, const double* x, double t, std::vector<double>& grad,
                   const double* w = nullptr, const double* v = nullptr) const {
    bool defined = defined_row(x);                       // a missing value in x, w or v: a missing incidence
    if (w) for (std::size_t j = 0; j < cov_.nw; ++j) defined = defined && std::isfinite(w[j]);
    if (v) for (std::size_t j = 0; j < cov_.nv; ++j) defined = defined && std::isfinite(v[j]);
    if (!defined) { grad.assign(PA_, std::numeric_limits<double>::quiet_NaN()); return std::numeric_limits<double>::quiet_NaN(); }
    grad.assign(PA_, 0.0);
    if (t <= 0.0) return 0.0;
    std::vector<double> g1;
    if (k == 1) {
      const double F = cif_grad(th, 0, x, t, g1);
      for (std::size_t j = 0; j < P1_; ++j) grad[j] = g1[j];
      return F;
    }
    const double Finf = cif_grad(th, 0, x, std::numeric_limits<double>::infinity(), g1);
    const double q = 1.0 - Finf;
    std::vector<double> pi;
    shares(th, x, pi);
    D2 G;
    std::vector<Term> tg;
    cond_local(th, k, t, w, v, G, nullptr, &tg);
    const double pk = pi[k - 2];
    for (std::size_t j = 0; j < P1_; ++j) grad[j] = -g1[j] * pk * G.v;
    for (const Term& e : tg) grad[e.idx] += q * pk * G.g[e.loc] * e.coef;
    for (int j = 3; j <= K_; ++j) {                          // d pi_k / d l_j = pi_k (1{k=j} - pi_j)
      const double dl = q * G.v * pk * ((k == j ? 1.0 : 0.0) - pi[j - 2]);
      const std::size_t oj = lpos(j);
      grad[oj] += dl;
      for (std::size_t r = 0; r < s_.p; ++r) grad[oj + 1 + r] += dl * x[r];
    }
    return q * pk * G.v;
  }

  // Log-likelihood of Shi, Cheng & Jeong (2013) eq. (5) with eq. (7) for K causes (as above). Modifiers (ADR-029): with entry
  // e_i > 0 each contribution is divided by S(e_i) = 1 - F_1(e_i) - {1 - F_1(inf)} sum_k pi_k G_k(e_i), the censored term at e_i:
  // Klein & Moeschberger (2003) sec. 3.5, eq. (3.5.1) and the text after it (conditioning on survival to the truncation time).
  // Shi, Cheng & Jeong (2013) sec. 5 name left truncation as a direct extension without a formula: extension, project rule
  // 10(c), ADR-029. Case weights multiply each log contribution (frequency weights), as in the joint model (ADR-027).
  void eval(const std::vector<double>& th, Eval& out, bool need_hess) const {
    direct_sum(n_, nthreads_, PA_, out, need_hess, [&](Eval& e, std::size_t i0, std::size_t i1) { eval_range(th, e, need_hess, i0, i1); });
  }
  // Weighted score of each subject (n x P, row-major): the gradient of w_i log L_i (cluster sandwich, Lin & Wei 1989).
  void scores(const std::vector<double>& th, double* S) const {
    direct_for_blocks(n_, nthreads_, [&](std::size_t i0, std::size_t i1, std::size_t) {
      Eval e;
      for (std::size_t i = i0; i < i1; ++i) {
        eval_range(th, e, false, i, i + 1);
        for (std::size_t a = 0; a < PA_; ++a) S[i * PA_ + a] = std::isfinite(e.ll) ? e.g[a] : std::numeric_limits<double>::quiet_NaN();
      }
    });
  }
  void eval_range(const std::vector<double>& th, Eval& out, bool need_hess, std::size_t i0, std::size_t i1) const {
    const std::size_t P = PA_, p = s_.p, Kc = static_cast<std::size_t>(K_ - 1);
    const double inf = std::numeric_limits<double>::infinity();
    out.ll = 0.0;
    out.g.assign(P, 0.0);
    if (out.H.n != P) out.H = Mat(P);
    out.H.zero();
    std::vector<double> z, dz, pi;
    std::vector<Term> t1;
    std::vector<std::vector<Term>> tg(Kc);                   // local variables of G_k -> parameters
    D2 q[3], lf, Finf;
    std::vector<D2> G(Kc), logg(Kc);
    LogSWork wk;
    // d l_j / d theta: l_j = gamma_j + delta_j' x  (j = 3..K)
    auto lidx = [&](int j, std::size_t r) { return lpos(j) + r; };   // r = 0: gamma, r >= 1: delta_{r-1}
    for (std::size_t i = i0; i < i1; ++i) {
      const double w = w_ ? w_[i] : 1.0;
      if (w_ && !(w > 0.0)) continue;                    // weight 0: the subject does not contribute
      if (entry_ && entry_[i] > 0.0 && !add_logS(th, i, entry_[i], -w, out, need_hess, wk)) { bad(out); return; }
      const double* x = X_ + i * p;
      const double* wi = wrow(i);
      const double* vi = vrow(i);
      const double t = time_[i];
      const int c = cause_[i];
      const D2 al = alpha_var(th, 0), et = D2::variable(4, eta_of(th, 0, x));
      locals<D2>(th, 0, t, nullptr, nullptr, q, z, dz);
      make_terms(0, x, z.data(), dz.data(), t1);
      auto lcoef = [&](std::size_t r) { return r == 0 ? 1.0 : x[r - 1]; };
      if (c == 1) {
        if (!direct_Ff<D2>(s_.baseline[0], t, q, al, et, nullptr, &lf) || !std::isfinite(lf.v)) { bad(out); return; }
        out.ll += w * lf.v;
        add_terms(t1, lf, w, out, need_hess, nullptr);
        continue;
      }
      if (c == 0 && !(t > 0.0)) continue;                  // censored at time 0
      if (c >= 2) {                                         // log(1 - p_1) + log pi_c + log g_c(t)
        if (!direct_Ff<D2>(s_.baseline[0], inf, q, al, et, &Finf, nullptr)) { bad(out); return; }
        const double qv = 1.0 - Finf.v;
        if (!(qv > 0.0)) { bad(out); return; }
        shares(th, x, pi);
        const int k = c;
        cond_local(th, k, t, wi, vi, G[0], &logg[0], &tg[0]);
        if (!std::isfinite(logg[0].v) || !(pi[k - 2] > 0.0)) { bad(out); return; }
        const D2 lq = chain(Finf, std::log(qv), -1.0 / qv, -1.0 / (qv * qv));
        out.ll += w * (lq.v + std::log(pi[k - 2]) + logg[0].v);
        add_terms(t1, lq, w, out, need_hess, nullptr);
        add_terms(tg[0], logg[0], w, out, need_hess, nullptr);
        for (int j = 3; j <= K_; ++j) {                     // d log pi_k / d l_j = 1{k=j} - pi_j
          const double dj = (k == j ? 1.0 : 0.0) - pi[j - 2];
          for (std::size_t r = 0; r <= p; ++r) out.g[lidx(j, r)] += w * (dj * lcoef(r));
          if (!need_hess) continue;
          for (int m = 3; m <= j; ++m) {                    // d2 / dl_j dl_m = -pi_j (1{j=m} - pi_m)
            const double hjm = -pi[j - 2] * ((j == m ? 1.0 : 0.0) - pi[m - 2]);
            for (std::size_t r = 0; r <= p; ++r)
              for (std::size_t u = 0; u <= p; ++u) {
                const std::size_t a = lidx(j, r), b = lidx(m, u);
                if (b <= a) out.H(a, b) += w * (hjm * lcoef(r) * lcoef(u));
              }
          }
        }
        continue;
      }
      if (!add_logS(th, i, t, w, out, need_hess, wk)) { bad(out); return; }   // censored: log S(t)
    }
    if (!std::isfinite(out.ll)) { bad(out); return; }
    if (need_hess)
      for (std::size_t r = 0; r < P; ++r)
        for (std::size_t cc = 0; cc <= r; ++cc) { out.H(r, cc) = -out.H(r, cc); out.H(cc, r) = out.H(r, cc); }
  }

 private:
  struct LogSWork {
    std::vector<double> z, dz, pi, gS, HS, dMl, dFi;
    std::vector<Term> t1;
    std::vector<std::vector<Term>> tg;
    std::vector<D2> G;
  };
  // Adds cf log S(t) of subject i, S(t) = 1 - F_1(t) - q M(t), q = 1 - F_1(inf), M = sum_k pi_k G_k(t), with its gradient and
  // (lower-triangle, not yet negated) Hessian: cf = w_i for a censored subject, -w_i for the entry term (ADR-029). False when
  // S(t) <= 0 (likelihood zero) or a term is not finite.
  bool add_logS(const std::vector<double>& th, std::size_t i, double t, double cf, Eval& out, bool need_hess, LogSWork& wk) const {
    const std::size_t P = PA_, p = s_.p, Kc = static_cast<std::size_t>(K_ - 1);
    const double inf = std::numeric_limits<double>::infinity();
    const double* x = X_ + i * p;
    const double* wi = wrow(i);
    const double* vi = vrow(i);
    auto lidx = [&](int j, std::size_t r) { return lpos(j) + r; };
    auto lcoef = [&](std::size_t r) { return r == 0 ? 1.0 : x[r - 1]; };
    std::vector<double>& gS = wk.gS;
    std::vector<double>& HS = wk.HS;
    std::vector<double>& pi = wk.pi;
    std::vector<Term>& t1 = wk.t1;
    std::vector<std::vector<Term>>& tg = wk.tg;
    std::vector<D2>& G = wk.G;
    gS.assign(P, 0.0);
    if (need_hess && HS.size() != P * P) HS.assign(P * P, 0.0);
    if (tg.size() != Kc) tg.assign(Kc, {});
    if (G.size() != Kc) G.assign(Kc, D2());
    D2 q[3], Ft, Finf;
    const D2 al = alpha_var(th, 0), et = D2::variable(4, eta_of(th, 0, x));
    locals<D2>(th, 0, t, nullptr, nullptr, q, wk.z, wk.dz);
    make_terms(0, x, wk.z.data(), wk.dz.data(), t1);
    if (!direct_Ff<D2>(s_.baseline[0], inf, q, al, et, &Finf, nullptr)) return false;
    const double qv = 1.0 - Finf.v;
    if (!(qv > 0.0)) return false;
    shares(th, x, pi);
    if (!direct_Ff<D2>(s_.baseline[0], t, q, al, et, &Ft, nullptr)) return false;
    double M = 0.0;
    for (int k = 2; k <= K_; ++k) {
      cond_local(th, k, t, wi, vi, G[k - 2], nullptr, &tg[k - 2]);
      M += pi[k - 2] * G[k - 2].v;
    }
    const double S = 1.0 - Ft.v - qv * M;
    if (!(S > 0.0)) return false;
    out.ll += cf * std::log(S);
    for (const Term& e : t1) gS[e.idx] += (-Ft.g[e.loc] + M * Finf.g[e.loc]) * e.coef;
    std::vector<double>& dMl = wk.dMl;
    dMl.assign(Kc, 0.0);                      // dM / dl_j (index j - 2)
    for (int j = 3; j <= K_; ++j) {
      double s = 0.0;
      for (int k = 2; k <= K_; ++k) s += G[k - 2].v * pi[k - 2] * ((k == j ? 1.0 : 0.0) - pi[j - 2]);
      dMl[j - 2] = s;
    }
    for (int k = 2; k <= K_; ++k)
      for (const Term& e : tg[k - 2]) gS[e.idx] += -qv * pi[k - 2] * G[k - 2].g[e.loc] * e.coef;
    for (int j = 3; j <= K_; ++j) for (std::size_t r = 0; r <= p; ++r) gS[lidx(j, r)] += -qv * dMl[j - 2] * lcoef(r);
    for (std::size_t a = 0; a < P; ++a) out.g[a] += cf * (gS[a] / S);
    if (!need_hess) return true;
    std::fill(HS.begin(), HS.end(), 0.0);
    auto H = [&](std::size_t a, std::size_t b) -> double& { return a >= b ? HS[a * P + b] : HS[b * P + a]; };
    // block 1: -H_Ft + M H_Finf
    for (const Term& e : t1) for (const Term& f : t1)
      if (f.idx <= e.idx) H(e.idx, f.idx) += e.coef * f.coef * (-Ft.H(e.loc, f.loc) + M * Finf.H(e.loc, f.loc));
    // dFinf as a parameter vector
    std::vector<double>& dFi = wk.dFi;
    dFi.assign(P1_, 0.0);
    for (const Term& e : t1) dFi[e.idx] += Finf.g[e.loc] * e.coef;
    for (int k = 2; k <= K_; ++k) {
      const double pk = pi[k - 2];
      const D2& Gk = G[k - 2];
      const std::vector<Term>& tk = tg[k - 2];
      // G_k block: -q pi_k H_Gk (parameters of G_k and of its covariates; lower triangle)
      for (const Term& e : tk)
        for (const Term& f : tk)
          if (f.idx <= e.idx) H(e.idx, f.idx) += -qv * pk * Gk.H(e.loc, f.loc) * e.coef * f.coef;
      // block 1 x G_k: dFinf pi_k dG_k
      for (const Term& e : tk)
        for (std::size_t j = 0; j < P1_; ++j) H(e.idx, j) += dFi[j] * pk * Gk.g[e.loc] * e.coef;
      // G_k x l_j: -q dG_k dpi_k/dl_j
      for (int j = 3; j <= K_; ++j) {
        const double dp = pk * ((k == j ? 1.0 : 0.0) - pi[j - 2]);
        for (std::size_t r = 0; r <= p; ++r)
          for (const Term& e : tk) H(lidx(j, r), e.idx) += -qv * Gk.g[e.loc] * e.coef * dp * lcoef(r);
      }
    }
    for (int j = 3; j <= K_; ++j) {
      // block 1 x l_j: dFinf dM/dl_j
      for (std::size_t r = 0; r <= p; ++r) for (std::size_t a = 0; a < P1_; ++a) H(lidx(j, r), a) += dFi[a] * dMl[j - 2] * lcoef(r);
      // l_j x l_m: -q sum_k G_k d2 pi_k / dl_j dl_m
      for (int m = 3; m <= j; ++m) {
        double s = 0.0;
        for (int k = 2; k <= K_; ++k) {
          const double ej = (k == j ? 1.0 : 0.0) - pi[j - 2], em = (k == m ? 1.0 : 0.0) - pi[m - 2];
          s += G[k - 2].v * pi[k - 2] * (ej * em - pi[j - 2] * ((j == m ? 1.0 : 0.0) - pi[m - 2]));
        }
        for (std::size_t r = 0; r <= p; ++r)
          for (std::size_t u = 0; u <= p; ++u) {
            const std::size_t a = lidx(j, r), b = lidx(m, u);
            if (b <= a) H(a, b) += -qv * s * lcoef(r) * lcoef(u);
            else if (j != m) H(b, a) += -qv * s * lcoef(r) * lcoef(u);
          }
      }
    }
    // log S: H_S / S - gS gS' / S^2  (lower triangle)
    for (std::size_t a = 0; a < P; ++a)
      for (std::size_t b = 0; b <= a; ++b) out.H(a, b) += cf * (HS[a * P + b] / S - gS[a] * gS[b] / (S * S));
    return true;
  }

  int K_;
  std::vector<int> fam_;
  std::size_t P1_, PG_ = 0, PT_ = 0, PA_ = 0;
  CondCovariates cov_;
  bool has_cov_ = false;
  std::vector<std::size_t> epos_, zpos_;     // first parameter of eta_k, zeta_k (index k - 2)
};

inline std::vector<int> constrainedK_roles(const DirectSpec& s, int K) {
  std::vector<int> role = direct_roles(s);
  for (int k = 2; k <= K; ++k) { role.push_back(0); role.push_back(0); }
  for (int k = 3; k <= K; ++k) { role.push_back(0); for (std::size_t r = 0; r < s.p; ++r) role.push_back(1); }
  return role;
}

// Start values: cause 1 block and every G_k as in constrained_start (cause k recoded to 2); the
// logits from the observed shares of the competing events.
inline std::vector<double> constrainedK_start(std::size_t n, const double* time, const int* cause, const DirectSpec& s,
                                              int K, const std::vector<int>& family) {
  std::vector<int> c2(cause, cause + n);
  for (int& v : c2) if (v >= 2) v = 2;
  std::vector<double> th = constrained_start(n, time, c2.data(), s, family[0]);
  th.resize(s.nparam());
  std::vector<double> cnt(static_cast<std::size_t>(K + 1), 0.0);
  for (std::size_t i = 0; i < n; ++i) if (cause[i] >= 1 && cause[i] <= K) cnt[static_cast<std::size_t>(cause[i])] += 1.0;
  for (int k = 2; k <= K; ++k) {
    std::vector<int> ck(n);
    for (std::size_t i = 0; i < n; ++i) ck[i] = cause[i] == 1 ? 1 : (cause[i] == k ? 2 : 0);
    const std::vector<double> tk = constrained_start(n, time, ck.data(), s, family[k - 2]);
    th.push_back(tk[tk.size() - 2]); th.push_back(tk[tk.size() - 1]);
  }
  for (int k = 3; k <= K; ++k) {
    th.push_back(std::log(std::fmax(cnt[k], 0.5) / std::fmax(cnt[2], 0.5)));
    for (std::size_t r = 0; r < s.p; ++r) th.push_back(0.0);
  }
  return th;
}

// Without covariates of the G_k: the staged fit. With them (and no start values) the fit is
// nested: first the model without them (exactly the fit above), then all parameters from that
// maximum with the new coefficients at zero. Every accepted step of the final stage increases
// the likelihood, so the fit is never worse than the model without these covariates.
inline FitResult constrainedK_fit(const ConstrainedKModel& m, std::size_t n, const double* time, const int* cause,
                                  const std::vector<int>& family, const std::vector<double>* init, int max_iter, double tol) {
  const DirectSpec& s = m.spec();
  auto shrink = [&s](std::vector<double>& v) { v[base_level_index(s.baseline[0])] -= 0.5; };
  const std::vector<int> role0 = constrainedK_roles(s, m.K());
  if (!m.has_cond_covariates()) {
    return staged_fit(m, init ? *init : constrainedK_start(n, time, cause, s, m.K(), family), role0,
                      init != nullptr, false, max_iter, tol, shrink);
  }
  std::vector<int> role = role0;
  role.resize(m.nparam(), 1);
  if (init) return staged_fit(m, *init, role, true, false, max_iter, tol, shrink);
  ConstrainedKModel m0(n, time, cause, m.data_X(), s, m.K(), family);
  m0.set_threads(m.threads());
  if (m.entry_data() || m.weight_data()) m0.set_modifiers(m.entry_data(), m.weight_data(), nullptr, nullptr);
  const FitResult f0 = staged_fit(m0, constrainedK_start(n, time, cause, s, m.K(), family), role0, false, false, max_iter, tol, shrink);
  if (f0.flags & FIT_NONFINITE) { FitResult r = f0; r.beta.resize(m.nparam(), 0.0); return r; }
  std::vector<double> th = f0.beta;
  th.resize(m.nparam(), 0.0);
  FitResult f = staged_fit(m, th, role, true, false, max_iter, tol, shrink);
  f.ll_init = f0.ll_init;
  f.iterations += f0.iterations;
  return f;
}

// The parameters of G_k fitted with centred covariates (W - mw, V - mv) expressed for the
// covariates themselves, and the Jacobian of that map (P x P, row-major). The map is the identity
// except for (a_k, b_k): with c = eta_k' mw and d = zeta_k' mv,
//   Weibull, log-logistic: a = a^c + c,  b = b^c - d;   log-normal: a = a^c - c,  b = b^c - d;
//   modified logistic:     a = a^c + c - d,  b = b^c e^{-c}.
// The likelihood is the same function of either set, so the maximum and the inverse information
// transform exactly (the Hessian term with the gradient vanishes at a stationary point).
inline void cond_uncentre(const ConstrainedKModel& m, const std::vector<double>& mw, const std::vector<double>& mv,
                          std::vector<double>& th, std::vector<double>& J) {
  const std::size_t P = m.nparam();
  J.assign(P * P, 0.0);
  for (std::size_t a = 0; a < P; ++a) J[a * P + a] = 1.0;
  const CondCovariates& cv = m.cond_covariates();
  const std::vector<double> th0 = th;
  for (int k = 2; k <= m.K(); ++k) {
    const std::size_t kk = static_cast<std::size_t>(k - 2), o = m.gpos(k), e = m.epos(k), z = m.zpos(k);
    const std::vector<std::size_t>& wc = cv.wcol[kk];
    const std::vector<std::size_t>& vc = cv.vcol[kk];
    if (wc.empty() && vc.empty()) continue;
    double c = 0.0, d = 0.0;
    for (std::size_t j = 0; j < wc.size(); ++j) c += th0[e + j] * mw[wc[j]];
    for (std::size_t j = 0; j < vc.size(); ++j) d += th0[z + j] * mv[vc[j]];
    const int fam = m.families()[kk];
    if (fam == COND_LOGISTIC) {
      const double ec = std::exp(-c);
      th[o] = th0[o] + c - d;
      th[o + 1] = th0[o + 1] * ec;
      for (std::size_t j = 0; j < wc.size(); ++j) { J[o * P + e + j] = mw[wc[j]]; J[(o + 1) * P + e + j] = -th0[o + 1] * ec * mw[wc[j]]; }
      for (std::size_t j = 0; j < vc.size(); ++j) J[o * P + z + j] = -mv[vc[j]];
      J[(o + 1) * P + o + 1] = ec;
    } else {
      const double sg = fam == COND_LOGNORMAL ? -1.0 : 1.0;
      th[o] = th0[o] + sg * c;
      th[o + 1] = th0[o + 1] - d;
      for (std::size_t j = 0; j < wc.size(); ++j) J[o * P + e + j] = sg * mw[wc[j]];
      for (std::size_t j = 0; j < vc.size(); ++j) J[(o + 1) * P + z + j] = -mv[vc[j]];
    }
  }
}

}  // namespace survcore
