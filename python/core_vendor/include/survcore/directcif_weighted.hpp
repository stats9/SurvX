// survcore: the direct parametric model of one cause of interest by the inverse-probability-of-censoring weighted likelihood of its
// subdistribution ("parametric Fine-Gray"); same parametrisation of F_1(t; z) as directcif.hpp.
#pragma once
#include <algorithm>
#include <atomic>
#include <cmath>
#include <functional>
#include <limits>
#include <vector>
#include "directcif.hpp"
#include "exp_nonpos.hpp"
#include "expand.hpp"
#include "parallel.hpp"
#include "revtape.hpp"

namespace survcore {

// ---------------------------------------------------------------------------
// Weighted likelihood for the cause of interest
//
// With complete censoring information (the censoring time C_i of every subject known) the
// subdistribution of cause 1 has the ordinary censored-data likelihood (Fine & Gray 1999,
// Sec. 3.1): a subject failing from cause 1 at T contributes f_1(T; z), every other subject
// 1 - F_1(C; z). When C_i is unknown for the subjects who failed from a competing cause at T_i,
// it is replaced by its estimated conditional distribution given C_i >= T_i, obtained from the
// Kaplan-Meier estimate G of the censoring distribution (Fine & Gray 1999, Sec. 3.2; Geskus
// 2011, Biometrics 67:39-49; parametric use: Lambert, Wilkes & Crowther 2017, Stat Med
// 36:1429-1446):
//
//   l(theta) = sum_{cause 1} log f_1(T_i; z_i) + sum_{censored} log{1 - F_1(T_i; z_i)}
//            + sum_{competing} sum_{c_j >= T_i} w_ij log{1 - F_1(c_j; z_i)},
//   w_ij = {G(c_j-) - G(c_j)} / G(T_i-),
//
// where c_j runs over the distinct censoring times and the mass G leaves beyond the last
// censoring time is placed at the largest observed time. This is the time-integrated form of
// the weighted likelihood with weights G(t)/G(T_i) (integration by parts of the weighted
// cumulative subdistribution hazard). Ties: failures precede censorings.
//
// The variance is the sandwich H^-1 (sum_i s_i s_i') H^-1 with one score s_i per subject; the
// sampling variability of G is ignored, as in the cited weighted implementations.
// ---------------------------------------------------------------------------
// Modifiers of the weighted estimator (docs/adr/ADR-028): entry times (null: 0), case weights (null: 1), offset of the cause of
// interest (n values, null: 0), V (n x spec.nv, null when nv = 0), censoring groups (0-based codes < ng, null: one group) and the
// kind of entry weights (0 "zhang", 1 "geskus"; ignored without entry).
// Cox models for the censoring time and, with delayed entry, for the entry time (ADR-028 item 3, cens_model 1), fitted by the
// caller as in fg() (fg_cens_cox.hpp without entry, fg_cov_entry.hpp with entry). The weight of a subject with a competing event
// at T_i is G_i(t-) / G_i(T_i-), G_i(t) = exp{-r_i Lambda_g(t)}, a proportional hazards model for the censoring time (Fine & Gray
// 1999, sec. 2 and 4; Scheike & Zhang 2011, J Stat Softw 38(2)); with entry every subject carries the case weight 1 / H(Y_i | z_i)
// on rows that start at 0 (Vakulenko-Lagun et al. 2022, eqs. (7) and (10)), as in fg(). Extension (project rule 10(c), ADR-028):
// these weights in the parametric likelihood of the subdistribution.
struct SubdistCox {
  std::vector<std::vector<double>> jumps;   // per censoring group: Breslow jump times (increasing)
  std::vector<std::vector<double>> cumhaz;  // per censoring group: cumulative hazard after k jumps, cumhaz[g][0] = 0
  std::vector<double> risk;                 // r_i = exp(z_i gamma), n values
  std::vector<double> amult;                // empty without entry; else 1 / H(Y_i | z_i), n values
  // For the infinitesimal jackknife (ADR-028 item 5): the (scaled) covariates and coefficients of the two models and the
  // influence v_k d(coefficients) / d v_k of every case weight (n x pc, n x pt); entry times (empty without entry).
  std::size_t pc = 0, pt = 0;
  std::vector<double> Zc, gamma, dgam, Zt, delta, ddel, entry;
};
struct SubdistMods {
  const SubdistCox* cox = nullptr;          // non-null: Cox models for censoring (and entry); entry and entry_weights are then unused
  const double* entry = nullptr;
  const double* weights = nullptr;
  const double* offset = nullptr;
  const double* V = nullptr;
  const int* grp = nullptr;
  std::size_t ng = 1;
  int entry_weights = 0;
};

class SubdistCIFModel : public DirectCIFModel {
 public:
  // cause: 0 = censored, `interest` = cause of interest, anything else = competing event.
  // spec must have K = 1. grid > 0: the support of the weights is coarsened to at most `grid`
  // points (groups of consecutive points replaced by their mass-weighted mean).
  //
  // Weighted counting-process form (ADR-028). A subject with a competing event at T_i stays in the risk set of the cause of
  // interest after T_i with the weight W_g(t) / W_g(T_i-), W_g a step function of its censoring group g, on rows cut at every
  // jump of W_g and continued to the largest observed time (Fine & Gray 1999, sec. 3.2; Geskus 2011 as stated in Geskus 2016,
  // sec. 2.4.3; Zhang, Zhang & Fine 2011, eq. (5); parametric use: Lambert, Wilkes & Crowther 2017 as stated in Mozumder,
  // Rutherford & Lambert 2018). The row terms -w_r {Lambda_1(stop_r) - Lambda_1(start_r)}, Lambda_1 = -log(1 - F_1), summed
  // by parts give sum_j mu_ij log{1 - F_1(c_j)} with mu_ij = {W_g(c_j-) - W_g(c_j)} / W_g(T_i-) at the jumps c_j >= T_i and the
  // last value of W_g at the last observation of the group (without groups: the largest observed time): the time-integrated form above, with masses that may be negative once W_g
  // increases (entry). Every subject with entry e_i > 0 adds -log{1 - F_1(e_i)} (the row starts at e_i); case weights multiply
  // every term of the subject.
  //   no entry:          W = G, the Kaplan-Meier estimate of the censoring distribution (failures before censorings at ties),
  //                      inside each group, with the case weights (identical to the code before ADR-028 without modifiers);
  //   entry, "geskus":   W(t) = G(t-) H(t) on the rows, G with the risk set {e_k < c <= X_k} less the failures at c, H the
  //                      reverse-time product-limit estimate of the entry distribution (as fg_expand_ext, expand.hpp);
  //   entry, "zhang":    W(t) = b(t) / S(t-), b(t) = sum_k v_k I(e_k < t <= X_k), S the left-truncated product-limit estimate of
  //                      the all-cause time (Zhang, Zhang & Fine 2011, eq. (5), weight 1, as fg_expand_ext).
  // Case weights and censoring groups are extensions (project rule 10(c), ADR-012 for the weights, ADR-028 here).
  SubdistCIFModel(std::size_t n, const double* time, const int* cause, const double* X, const DirectSpec& spec,
                  int interest, int grid, const SubdistMods& md = SubdistMods())
      : DirectCIFModel(n, time, cause, X, spec), kind_(n, 0), first_(n, 0), denom_(n, 1.0), grp_(n, 0) {
    for (std::size_t i = 0; i < n; ++i) kind_[i] = cause[i] == 0 ? 0 : (cause[i] == interest ? 1 : 2);
    if (md.cox) {                                        // Cox models for censoring and entry: weights per subject
      cox_ = true;
      cxd_ = *md.cox;
      vorig_.assign(n, 1.0);
      if (md.weights) for (std::size_t i = 0; i < n; ++i) vorig_[i] = md.weights[i];
      if (!md.cox->amult.empty()) {
        wa_.resize(n);
        for (std::size_t i = 0; i < n; ++i) wa_[i] = (md.weights ? md.weights[i] : 1.0) * md.cox->amult[i];
      }
      set_modifiers(nullptr, wa_.empty() ? md.weights : wa_.data(), md.offset, md.V);
      vslow_ = s_.nv > 0;
      ng_ = md.cox->jumps.size();
      if (md.grp) for (std::size_t i = 0; i < n; ++i) grp_[i] = static_cast<std::size_t>(md.grp[i]);
      plain_ = false;
      cg_ = grp_; ncg_ = ng_;
      build_cox_weights(time, *md.cox, grid);
      return;
    }
    bool ent = false;
    if (md.entry) for (std::size_t i = 0; i < n; ++i) if (md.entry[i] > 0.0 && (!md.weights || md.weights[i] > 0.0)) ent = true;
    if (md.entry || md.weights || md.offset || md.V) set_modifiers(ent ? md.entry : nullptr, md.weights, md.offset, md.V);
    vslow_ = s_.nv > 0;
    ng_ = md.grp ? md.ng : 1;
    if (md.grp) for (std::size_t i = 0; i < n; ++i) grp_[i] = static_cast<std::size_t>(md.grp[i]);
    plain_ = !ent && !md.weights && !md.grp;
    ent_ = ent; ekind_ = md.entry_weights;
    build_weights(time, ent, md.entry_weights, grid);
  }

  std::size_t n_support() const { return ct_.size(); }

  void eval(const std::vector<double>& th, Eval& out, bool need_hess) const {
    prepare(th);
    direct_sum(n_, nthreads_, P_, out, need_hess, [&](Eval& e, std::size_t i0, std::size_t i1) { eval_range(th, e, need_hess, i0, i1); });
  }
  // Subjects i0..i1-1, after prepare(th).
  void eval_range(const std::vector<double>& th, Eval& out, bool need_hess, std::size_t i0, std::size_t i1) const {
    const std::size_t P = P_;
    out.ll = 0.0;
    out.g.assign(P, 0.0);
    if (out.H.n != P) out.H = Mat(P);
    out.H.zero();
    Work wk;
    for (std::size_t i = i0; i < i1; ++i)
      if (!contribution(th, i, out, need_hess, wk)) { bad(out); return; }
    if (!std::isfinite(out.ll)) { bad(out); return; }
    if (need_hess)
      for (std::size_t a = 0; a < P; ++a)
        for (std::size_t b = 0; b <= a; ++b) { out.H(a, b) = -out.H(a, b); out.H(b, a) = out.H(a, b); }
  }

  // Score of each subject (n x P, row-major; case weight included). Returns false outside the support.
  bool scores(const std::vector<double>& th, double* S) const {
    prepare(th);
    return own_scores(th, S);
  }
  // sum_i s_i s_i' with s_i the score of subject i. Returns false outside the support.
  bool meat(const std::vector<double>& th, Mat& M) const {
    const std::size_t P = P_;
    M = Mat(P);
    M.zero();
    std::vector<double> S(n_ * P);
    if (!scores(th, S.data())) return false;
    for (std::size_t i = 0; i < n_; ++i)
      for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b) M(a, b) += S[i * P + a] * S[i * P + b];
    return true;
  }
  // The infinitesimal jackknife of meat_ipcw is available on the exact weights (grid 0); a fit with a grid uses a copy of the
  // model without grid (sc_directcif_fit2).
  bool ipcw_available() const { return !grid_; }

  // sum_i (s_i + psi_i)(s_i + psi_i)': the score of subject i plus the effect of subject i on the
  // estimated censoring distribution, i.e. the exact derivative of the total score with respect
  // to a case weight of subject i with the Kaplan-Meier estimate of G recomputed with that
  // weight (infinitesimal jackknife). With r indexing the censoring times c_r, R_r the number at
  // risk for censoring and D_r the number censored at c_r, h_r = log(1 - D_r / R_r):
  //   psi_i = sum_r Q_r dh_r/dv_i,  dh_r/dv_i = 1(i in R_r) D_r / {R_r (R_r - D_r)} - 1(i censored at c_r) / (R_r - D_r),
  //   Q_r   = sum_{k competing, T_k <= c_r} sum_{r' >= r} {G(c_r') / G(T_k-)} (b_k,r'+1 - b_k,r'),
  // b_k,r = d log{1 - F(c_r; z_k)} / d theta (b at the point beyond the last censoring time: the
  // largest observed time, which carries the remaining mass). This is the discrete form of the
  // Fine & Gray (1999, Sec. 3.2) correction term. Available for the exact censoring
  // distribution (grid = 0); returns false otherwise or outside the support.
  bool meat_ipcw(const std::vector<double>& th, Mat& M) const {
    const std::size_t P = P_;
    M = Mat(P);
    M.zero();
    std::vector<double> S(n_ * P);
    if (!ipcw_scores(th, S.data())) return false;
    for (std::size_t i = 0; i < n_; ++i)
      for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b) M(a, b) += S[i * P + a] * S[i * P + b];
    return true;
  }
  // Under proportional hazards (alpha fixed at 0) log{1 - F_1(c; z)} = -E u(c), E = e^{eta(z)}, so its gradient is -E (du(c), u(c) z):
  // sums over the pairs (subject, support point) are products of sums over the subjects and sums over the points. du(c_j), u(c_j) as
  // one row of nb + 1 values, after prepare(th).
  void ph_row(std::size_t j, double* row) const {
    const std::size_t nb = nb_[0];
    if (s_.baseline[0] == BASE_SPLINE) {
      row[nb] = std::exp(sv_[j]);
      for (std::size_t k = 0; k < nb; ++k) row[k] = row[nb] * zc_[j * nb + k];
    } else {
      row[nb] = U_[j].v;
      for (std::size_t k = 0; k < nb; ++k) row[k] = U_[j].g[k];
    }
  }
  // Q_r of meat_ipcw under proportional hazards, O(n p + m P) instead of O(n m P): with G_r = G(c_r) and row_r = (du, u)(c_r),
  //   Q_r = -(D_r[du] A_r, D_r[u] B_r),  D_r = sum_{r' >= r} G_r' (row_{r'+1} - row_r'),
  //   A_r = sum_{k competing, T_k <= c_r} E_k / G(T_k-),  B_r = the same sum of E_k z_k / G(T_k-).
  bool ipcw_sums_ph(const std::vector<double>& th, std::vector<double>& Q) const {
    const std::size_t P = P_, p = s_.p, nb = nb_[0], mc = kc_.size(), mt = ct_.size(), o = off_[0], b0 = o + nb;
    std::vector<double> S((mc + 1) * (p + 1), 0.0);
    for (std::size_t i = 0; i < n_; ++i) {
      if (kind_[i] != 2) continue;
      const std::size_t f = static_cast<std::size_t>(std::lower_bound(kc_.begin(), kc_.end(), time_[i]) - kc_.begin());
      if (f >= mc) continue;
      const double Gprev = f == 0 ? 1.0 : kG_[f - 1];
      if (!(Gprev > 0.0)) continue;
      if (!ok_[f]) return false;
      const double* x = X_ + i * p;
      const double e = std::exp(eta_of(th, 0, x) + offset_of(i, 0)) / Gprev;
      double* s = &S[f * (p + 1)];
      s[0] += e;
      for (std::size_t r = 0; r < p; ++r) s[1 + r] += e * x[r];
    }
    for (std::size_t r = 1; r < mc; ++r) for (std::size_t c = 0; c <= p; ++c) S[r * (p + 1) + c] += S[(r - 1) * (p + 1) + c];
    std::vector<double> D(nb + 1, 0.0), row(nb + 1), next(nb + 1, 0.0);
    if (mt > mc) ph_row(mc, next.data());
    for (std::size_t r = mc; r-- > 0;) {
      ph_row(r, row.data());
      for (std::size_t c = 0; c <= nb; ++c) D[c] += kG_[r] * (next[c] - row[c]);
      row.swap(next);
      const double* s = &S[r * (p + 1)];
      if (s[0] == 0.0) break;                            // no competing event up to c_r, nor before
      double* q = &Q[r * P];
      for (std::size_t c = 0; c < nb; ++c) q[o + c] = -D[c] * s[0];
      for (std::size_t c = 0; c < p; ++c) q[b0 + c] = -D[nb] * s[1 + c];
      for (std::size_t c = 0; c < P; ++c) if (!std::isfinite(q[c])) return false;
    }
    return true;
  }
  // The part of Q_r of meat_ipcw of the subjects in the bands of tabulate(): with l_v the Lagrange polynomials of the nodes eta_v of a band,
  //   b_k,r = sum_v l_v(eta_k) b_r(eta_v; z_k),   Q_r += sum_v D_r(eta_v) sum_{k competing, T_k <= c_r} l_v(eta_k) (1, z_k) / G(T_k-),
  //   D_r(eta) = sum_{r' >= r} G(c_r') {b_{r'+1}(eta) - b_r'(eta)}, in O(m) per node and O(1) per subject. After prepare(th), without groups.
  void ipcw_sums_bands(const std::vector<double>& th, std::vector<double>& Q, std::vector<char>& done) const {
    const std::size_t P = P_, p = s_.p, nb = nb_[0], mc = kc_.size(), mt = ct_.size(), o = off_[0], N = static_cast<std::size_t>(kNodes);
    const bool af = s_.alpha_free[0] != 0;
    const std::size_t b0 = o + nb + (af ? 1 : 0), w = nb + 2;                 // columns of D: baseline parameters, alpha, eta
    const double a = alpha_of(th, 0);
    std::vector<std::size_t> f(n_, mc);
    for (std::size_t i = 0; i < n_; ++i)
      if (kind_[i] == 2) f[i] = static_cast<std::size_t>(std::lower_bound(kc_.begin(), kc_.end(), time_[i]) - kc_.begin());
    if (mt == 0 || !ok_[0]) return;
    const std::vector<Band> bd = bands(th, [&](std::size_t i) { return f[i] < mc && (f[i] == 0 || kG_[f[i] - 1] > 0.0); }, [&](std::size_t i) { return f[i]; });
    if (bd.empty()) return;
    done.assign(n_, 0);
    std::vector<std::vector<double>> Qb(bd.size());
    parallel_for(static_cast<int>(bd.size()), nthreads_, [&](int ib) {
      const Band& b = bd[static_cast<std::size_t>(ib)];
      std::vector<double>& Qs = Qb[static_cast<std::size_t>(ib)];
      Qs.assign(mc * P, 0.0);
      double node[kNodes], E[kNodes], L[kNodes];
      band_nodes(b.mid, node);
      for (std::size_t v = 0; v < N; ++v) E[v] = std::exp(node[v]);
      const std::size_t r0 = f[b.who.back()];
      std::vector<double> D((mc - r0 + 1) * w * N, 0.0), now(w * N, 0.0), next(w * N, 0.0);
      auto grad = [&](std::size_t j, double* g) {
        const D2& u = U_[j];
        for (std::size_t v = 0; v < N; ++v) {
          double hd[6];
          h_derivs(E[v] * u.v, a, hd);
          for (std::size_t k = 0; k < nb; ++k) g[k * N + v] = -hd[1] * E[v] * u.g[k];
          g[nb * N + v] = af ? -(hd[1] * E[v] * u.g[3] + hd[3]) : 0.0;
          g[(nb + 1) * N + v] = -hd[1] * E[v] * u.v;
        }
      };
      if (mt > mc) grad(mc, next.data());
      for (std::size_t r = mc; r-- > r0;) {
        grad(r, now.data());
        const double *from = &D[(r - r0 + 1) * w * N], G = kG_[r];
        double* to = &D[(r - r0) * w * N];
        for (std::size_t c = 0; c < w * N; ++c) to[c] = from[c] + G * (next[c] - now[c]);
        now.swap(next);
      }
      std::vector<double> S((p + 1) * N, 0.0);
      std::size_t q = b.who.size();
      for (std::size_t r = r0; r < mc; ++r) {
        for (; q > 0 && f[b.who[q - 1]] <= r; --q) {
          const std::size_t i = b.who[q - 1];
          const double* x = X_ + i * p;
          band_weights(node, eta_of(th, 0, x) + offset_of(i, 0), L);
          const double iG = f[i] == 0 ? 1.0 : 1.0 / kG_[f[i] - 1];
          for (std::size_t v = 0; v < N; ++v) S[v] += L[v] * iG;
          for (std::size_t c = 0; c < p; ++c) for (std::size_t v = 0; v < N; ++v) S[(c + 1) * N + v] += L[v] * iG * x[c];
        }
        const double* d = &D[(r - r0) * w * N];
        double* to = &Qs[r * P];
        auto dot = [&](const double* u, const double* z) { double t = 0.0; for (std::size_t v = 0; v < N; ++v) t += u[v] * z[v]; return t; };
        for (std::size_t k = 0; k < nb; ++k) to[o + k] = dot(d + k * N, S.data());
        if (af) to[o + nb] = dot(d + nb * N, S.data());
        for (std::size_t c = 0; c < p; ++c) to[b0 + c] = dot(d + (nb + 1) * N, &S[(c + 1) * N]);
      }
    });
    for (const Band& b : bd) for (std::size_t i : b.who) done[i] = 1;
    for (const std::vector<double>& q : Qb) for (std::size_t c = 0; c < q.size(); ++c) Q[c] += q[c];
  }
  // The terms s_i + psi_i of meat_ipcw, one row per subject (n x P), for a cluster sum.
  bool ipcw_scores(const std::vector<double>& th, double* Sout) const {
    const std::size_t P = P_;
    if (!ipcw_available()) return false;
    if (!plain_ || vslow_) return ij_scores(th, Sout);
    const std::size_t mc = kc_.size(), mt = ct_.size();         // mt = mc + 1 if the tmax point exists
    const bool spline = s_.baseline[0] == BASE_SPLINE;
    const std::size_t o = off_[0], nb = nb_[0];
    const bool af = s_.alpha_free[0] != 0;
    const std::size_t ia = o + nb, b0 = o + nb + (af ? 1 : 0), p = s_.p;
    const double a = alpha_of(th, 0);
    prepare(th);
    std::vector<double> Q(mc * P, 0.0);
    if (ph_) {
      if (!ipcw_sums_ph(th, Q)) return false;
    } else {
    // quantities at the support points that do not depend on the subject
    std::vector<D2> U(mt, D2(0.0));
    std::vector<double> sv(mt, 0.0), zc;
    if (spline) {
      zc.assign(mt * nb, 0.0);
      std::vector<double> dz(nb);
      for (std::size_t j = 0; j < mt; ++j) {
        rcs_basis(s_.knots[0], std::log(ct_[j]), &zc[j * nb], dz.data());
        double v = 0.0;
        for (std::size_t k = 0; k < nb; ++k) v += th[o + k] * zc[j * nb + k];
        sv[j] = v;
      }
    } else {
      D2 q[3];
      std::vector<double> z, dz;
      locals<D2>(th, 0, 1.0, nullptr, nullptr, q, z, dz);
      const D2 al = D2::variable(3, a);
      for (std::size_t j = 0; j < mt; ++j) if (base_u<D2>(s_.baseline[0], ct_[j], q, al, U[j], nullptr) != 0 || !std::isfinite(U[j].v)) return false;
    }
    // G(c_r) after the censoring at c_r, r = 0..mc-1
    auto grad_logS = [&](std::size_t j, const double* x, double E, double* g) -> bool {
      std::fill(g, g + P, 0.0);
      double hd[6];
      if (spline) {
        const double w = E * std::exp(sv[j]);
        if (!(a * w > -1.0) || !std::isfinite(w)) return false;
        h_derivs(w, a, hd);
        for (std::size_t k = 0; k < nb; ++k) g[o + k] = -hd[1] * w * zc[j * nb + k];
        if (af) g[ia] = -hd[3];
        for (std::size_t r = 0; r < p; ++r) g[b0 + r] = -hd[1] * w * x[r];
      } else {
        const D2& u = U[j];
        const double w = E * u.v;
        if (!(a * w > -1.0) || !std::isfinite(w)) return false;
        h_derivs(w, a, hd);
        for (std::size_t k = 0; k < nb; ++k) g[o + k] = -hd[1] * E * u.g[k];
        if (af) g[ia] = -(hd[1] * E * u.g[3] + hd[3]);
        for (std::size_t r = 0; r < p; ++r) g[b0 + r] = -hd[1] * w * x[r];
      }
      return true;
    };
    std::vector<char> done;                                  // subjects taken together by ipcw_sums_bands()
    if (!spline) ipcw_sums_bands(th, Q, done);
    std::vector<std::vector<double>> Qb(direct_blocks(n_));   // one sum per block of subjects
    std::atomic<bool> ok{true};
    direct_for_blocks(n_, nthreads_, [&](std::size_t i0, std::size_t i1, std::size_t block) {
      std::vector<double>& Qs = Qb[block];
      Qs.assign(mc * P, 0.0);
      std::vector<double> b(P), bn(P), acc(P);
      for (std::size_t i = i0; i < i1 && ok.load(std::memory_order_relaxed); ++i) {
        if (kind_[i] != 2) continue;
        const std::size_t f = static_cast<std::size_t>(std::lower_bound(kc_.begin(), kc_.end(), time_[i]) - kc_.begin());
        if (f >= mc) continue;
        const double Gprev = f == 0 ? 1.0 : kG_[f - 1];
        if (!(Gprev > 0.0) || (!done.empty() && done[i])) continue;
        const double* x = X_ + i * p;
        const double E = std::exp(eta_of(th, 0, x) + offset_of(i, 0));
        // b at the point after the last censoring time (tmax), or zero if G reaches 0
        if (mt > mc) { if (!grad_logS(mc, x, E, bn.data())) { ok.store(false); return; } } else std::fill(bn.begin(), bn.end(), 0.0);
        std::fill(acc.begin(), acc.end(), 0.0);
        for (std::size_t r = mc; r-- > f;) {
          if (!grad_logS(r, x, E, b.data())) { ok.store(false); return; }
          const double rho = kG_[r] / Gprev;
          double* Qr = &Qs[r * P];
          for (std::size_t c = 0; c < P; ++c) { acc[c] += rho * (bn[c] - b[c]); Qr[c] += acc[c]; }
          b.swap(bn);
        }
      }
    });
    if (!ok.load()) return false;
    for (const std::vector<double>& q : Qb) for (std::size_t c = 0; c < q.size(); ++c) Q[c] += q[c];
    }
    // prefix sums of Q_r D_r / {R_r (R_r - D_r)} over the censoring times
    std::vector<double> pre((mc + 1) * P, 0.0);
    for (std::size_t r = 0; r < mc; ++r) {
      const double RD = kR_[r] - kD_[r];
      const double c1 = RD > 0.0 ? kD_[r] / (kR_[r] * RD) : 0.0;
      for (std::size_t c = 0; c < P; ++c) pre[(r + 1) * P + c] = pre[r * P + c] + c1 * Q[r * P + c];
    }
    if (!own_scores(th, Sout)) return false;
    for (std::size_t i = 0; i < n_; ++i) {
      double* sc = Sout + i * P;
      const std::size_t r = static_cast<std::size_t>(std::lower_bound(kc_.begin(), kc_.end(), time_[i]) - kc_.begin());
      for (std::size_t c = 0; c < P; ++c) sc[c] += pre[r * P + c];      // c_r < T_i
      if (kind_[i] == 0 && r < mc && kc_[r] == time_[i]) {                       // censored at c_r: in R_r and censored
        const double RD = kR_[r] - kD_[r];
        if (RD > 0.0) {
          const double c1 = kD_[r] / (kR_[r] * RD) - 1.0 / RD;
          for (std::size_t c = 0; c < P; ++c) sc[c] += c1 * Q[r * P + c];
        }
      }
    }
    return true;
  }

  // The derivatives of U with respect to the masses mu_gj and to W_g(T_i-) under proportional hazards, as sums over the subjects times
  // rows of the support (ph_row): the loop over all pairs of ij_scores in O(n P + NG m P).
  bool ij_sums_ph(const std::vector<double>& th, const std::vector<int>& mnode, const std::vector<int>& dnode, std::vector<double>& adj) const {
    const std::size_t P = P_, p = s_.p, nb = nb_[0], m = ct_.size(), o = off_[0], b0 = o + nb;
    std::vector<double> S(ng_ * (m + 1) * (p + 1), 0.0), M(ng_ * (m + 1) * (nb + 1), 0.0), row(nb + 1);
    auto live = [&](std::size_t g, std::size_t j) { return mass_of(g, j) != 0.0 && mnode[g * m + j] >= 0; };
    for (std::size_t j = m; j-- > 0;) {                  // sum_{j' >= j} mu_gj' row_j'
      ph_row(j, row.data());
      for (std::size_t g = 0; g < ng_; ++g) {
        const double mj = live(g, j) ? mass_of(g, j) : 0.0;
        for (std::size_t c = 0; c <= nb; ++c) M[(g * (m + 1) + j) * (nb + 1) + c] = M[(g * (m + 1) + j + 1) * (nb + 1) + c] + mj * row[c];
      }
    }
    for (std::size_t i = 0; i < n_; ++i) {
      const double v = vw_of(i), Wd = denom_[i];
      if (kind_[i] != 2 || !(v > 0.0) || !(Wd > 0.0)) continue;
      const std::size_t g = grp_[i], f = first_[i];
      if (!ok_[f]) return false;
      const double* x = X_ + i * p;
      const double e = v / Wd * std::exp(eta_of(th, 0, x) + offset_of(i, 0));
      double* s = &S[(g * (m + 1) + f) * (p + 1)];
      s[0] += e;
      for (std::size_t r = 0; r < p; ++r) s[1 + r] += e * x[r];
      const double* mf = &M[(g * (m + 1) + f) * (nb + 1)];
      double* ad = &adj[static_cast<std::size_t>(dnode[i]) * P];
      for (std::size_t c = 0; c < nb; ++c) ad[o + c] += e * mf[c] / Wd;
      for (std::size_t r = 0; r < p; ++r) ad[b0 + r] += e * mf[nb] * x[r] / Wd;
    }
    std::vector<double> acc(p + 1);
    for (std::size_t g = 0; g < ng_; ++g) {
      std::fill(acc.begin(), acc.end(), 0.0);
      for (std::size_t j = 0; j < m; ++j) {
        for (std::size_t c = 0; c <= p; ++c) acc[c] += S[(g * (m + 1) + j) * (p + 1) + c];
        if (!live(g, j) || acc[0] == 0.0) continue;
        ph_row(j, row.data());
        double* aj = &adj[static_cast<std::size_t>(mnode[g * m + j]) * P];
        for (std::size_t c = 0; c < nb; ++c) aj[o + c] -= acc[0] * row[c];
        for (std::size_t r = 0; r < p; ++r) aj[b0 + r] -= acc[1 + r] * row[nb];
        for (std::size_t c = 0; c < P; ++c) if (!std::isfinite(aj[c])) return false;
      }
    }
    return true;
  }

  // Infinitesimal jackknife with every estimated weight recomputed (ADR-028 item 5): row k is v_k dU/dv_k, U the total score,
  // v_k the case weight of subject k (n x P). U = sum_i v_i [s_i + c_i(mu)], s_i the own terms of subject i (with entry,
  // -log{1 - F_1(e_i)} included) and c_i the terms of its rows after T_i, which depend on the case weights of every subject
  // through the masses mu (the estimates G, H, S, b of its group, or the Cox models). The derivative of the masses is the exact
  // derivative of the code that builds them (recorded on a tape, revtape.hpp); for the Cox models the coefficients are
  // differentiated implicitly through their estimating equations: d gamma / d v_k = I^-1 U^c_k (the score residual; Cain & Lange
  // 1984; Reid & Crepeau 1985, as fg_cens_cox.hpp and fg_cov_entry.hpp). Without entry, case weights, groups and V this is the
  // discrete Fine & Gray (1999, sec. 3.2) correction of the earlier code (A = B); otherwise an extension of Zhang,
  // Zhang & Fine (2011), App. B and Bellach et al. (2020), Suppl. S1 to the parametric likelihood (project rule 10(c), ADR-028).
  bool ij_scores(const std::vector<double>& th, double* R) const {
    const std::size_t P = P_, n = n_, m = ct_.size();
    if (grid_) return false;
    prepare(th);
    if (!own_scores(th, R)) return false;                // own and competing terms with the weights as fixed (contribution)
    RevTape T;
    std::vector<double> b((m + 1) * P), acc(P);
    if (!cox_) {
      std::vector<int> vin, mnode, dnode;
      tape_km(T, vin, mnode, dnode);
      std::vector<double> adj(T.size() * P, 0.0);
      const bool ph = ph_ && !vslow_;
      if (ph && !ij_sums_ph(th, mnode, dnode, adj)) return false;
      for (std::size_t i = 0; i < n && !ph; ++i) {
        const double v = vw_of(i), Wd = denom_[i];
        if (kind_[i] != 2 || !(v > 0.0) || !(Wd > 0.0)) continue;
        const std::size_t g = grp_[i];
        std::fill(acc.begin(), acc.end(), 0.0);
        for (std::size_t j = first_[i]; j < m; ++j) {
          const double mj = mass_of(g, j);
          if (mj == 0.0 || mnode[g * m + j] < 0) continue;
          if (!grad_ls(th, i, ct_[j], b.data())) return false;
          double* aj = &adj[static_cast<std::size_t>(mnode[g * m + j]) * P];
          for (std::size_t c = 0; c < P; ++c) { aj[c] += v / Wd * b[c]; acc[c] += v / Wd * mj * b[c]; }
        }
        double* ad = &adj[static_cast<std::size_t>(dnode[i]) * P];
        for (std::size_t c = 0; c < P; ++c) ad[c] -= acc[c] / Wd;
      }
      T.sweep(adj, P);
      for (std::size_t k = 0; k < n; ++k) {
        const double v = vw_of(k);
        if (!(v > 0.0)) continue;
        for (std::size_t c = 0; c < P; ++c) R[k * P + c] += v * adj[static_cast<std::size_t>(vin[k]) * P + c];
      }
      return true;
    }
    std::vector<int> vin, gin, din, rnode, anode, Lnode;
    tape_cox(T, vin, gin, din, rnode, anode, Lnode);
    std::vector<double> adj(T.size() * P, 0.0);
    const bool ent = !cxd_.amult.empty();
    for (std::size_t i = 0; i < n; ++i) {
      const double vw = vw_of(i);
      if (!(vw > 0.0)) continue;
      if (ent) {                                         // the factor 1 / H(Y_i | z_i) of every term of subject i
        double* aa = &adj[static_cast<std::size_t>(anode[i]) * P];
        for (std::size_t c = 0; c < P; ++c) aa[c] += R[i * P + c] / cxd_.amult[i];
      }
      if (kind_[i] != 2) continue;
      const std::size_t g = grp_[i], f = first_[i];
      for (std::size_t j = f; j < m; ++j) if (!grad_ls(th, i, ct_[j], &b[j * P])) return false;
      const double r = crisk_[i], LT = LT_[i];
      // sum_j mu_ij b_j = b_f + sum_{j = f}^{m-2} E_j (b_{j+1} - b_j), E_j = exp{-r (L_gj - L_T)}
      for (std::size_t j = f; j + 1 < m; ++j) {
        const double L = Lc_[g * m + j], E = std::exp(-r * (L - LT));
        if (E == 0.0) break;
        double* al = &adj[static_cast<std::size_t>(Lnode[g * m + j]) * P];
        double* ar = &adj[static_cast<std::size_t>(rnode[i]) * P];
        double* at = f > 0 ? &adj[static_cast<std::size_t>(Lnode[g * m + f - 1]) * P] : nullptr;
        for (std::size_t c = 0; c < P; ++c) {
          const double cj = vw * (b[(j + 1) * P + c] - b[j * P + c]);
          al[c] -= cj * r * E;
          if (at) at[c] += cj * r * E;
          ar[c] -= cj * (L - LT) * E;
        }
      }
    }
    T.sweep(adj, P);
    for (std::size_t k = 0; k < n; ++k) {
      const double v = vorig_[k];
      if (!(v > 0.0)) continue;
      for (std::size_t c = 0; c < P; ++c) {
        double t = v * adj[static_cast<std::size_t>(vin[k]) * P + c];
        for (std::size_t a = 0; a < cxd_.pc; ++a) t += adj[static_cast<std::size_t>(gin[a]) * P + c] * cxd_.dgam[k * cxd_.pc + a];
        for (std::size_t a = 0; a < cxd_.pt; ++a) t += adj[static_cast<std::size_t>(din[a]) * P + c] * cxd_.ddel[k * cxd_.pt + a];
        R[k * P + c] += t;
      }
    }
    return true;
  }
  // ---------------------------------------------------------------------------------------------------------------------------
  // Cumulative-residual processes of the weighted estimator (ADR-030, stage 3). Process of the weighted counting-process
  // likelihood accumulated to t: the rows after t are dropped, the weights are those of the fit (not re-estimated). With
  // Lambda = -log(1 - F_1) and v_i the case weight, the log-likelihood of subject i truncated at t is
  //   ll_i(t) = v_i [ d_i(t) log lambda(T_i) + L_i(t) ],  d_i(t) = 1{cause of interest, T_i <= t},
  //   L_i(t) = log S(min(T_i, t)) - log S(e_i)                      (censored, cause of interest, or t <= T_i),
  //   L_i(t) = sum_j (mu_ij / W_i) log S(min(c_j, t)) - log S(e_i)   (competing event, t > T_i),
  // the second line being the integral over the rows after T_i, with weight W(s) / W(T_i-) = sum_{c_j > s} mu_ij / W_i, summed
  // by parts as in base_contribution (Fine & Gray 1999 sec. 3.2; Zhang, Zhang & Fine 2011 eq. (5)); S = 1 - F_1. The residual
  // is q_i(t) = v_i {d_i(t) + L_i(t)} = v_i {N_i(t) - Lambda_i(t)} (Li, Scheike & Zhang 2015 eq. (2)-(3) with the weights of
  // Fine & Gray 1999), the score a_i(t) the gradient of ll_i(t). Extension (project rule 10(c), ADR-030 sec. 3.3).
  // log S(u; z_i) with value, gradient and (need_hess) information accumulated into out with weight w
  double wc_weight(std::size_t i) const { return vw_of(i); }      // case weight of the likelihood (with the factor 1 / H(Y_i | z_i) of a Cox entry model)
  bool wc_addls(const std::vector<double>& th, std::size_t i, double u, double w, Eval& out, bool need_hess) const {
    const double* x = X_ + i * s_.p;
    const double* vr = vrow_of(i);
    std::vector<double> z, dz;
    std::vector<Term> terms;
    D2 d;
    if (!log_surv(th, x, u, nullptr, nullptr, z, dz, d, offset_of(i, 0), vr)) return false;
    out.ll += w * d.v;
    make_terms(0, x, z.data(), dz.data(), terms, vr);
    add_terms(terms, d, w, out, need_hess, nullptr);
    return true;
  }
  // v_i log lambda(T_i) = v_i {log f(T_i) - log S(T_i)} of a subject with the cause of interest
  bool wc_event_extra(const std::vector<double>& th, std::size_t i, Eval& out, bool need_hess) const {
    const double v = vw_of(i), t = time_[i];
    const double* x = X_ + i * s_.p;
    const double* vr = vrow_of(i);
    const bool spline = s_.baseline[0] == BASE_SPLINE;
    const double* zr = spline ? &zrow_[0][i * nb_[0]] : nullptr;
    const double* dr = spline ? &dzrow_[0][i * nb_[0]] : nullptr;
    std::vector<double> z, dz;
    std::vector<Term> terms;
    D2 q[3], d;
    locals<D2>(th, 0, t, zr, dr, q, z, dz, vr);
    if (!direct_Ff<D2>(s_.baseline[0], t, q, alpha_var(th, 0), D2::variable(4, eta_of(th, 0, x) + offset_of(i, 0)), nullptr, &d) ||
        !std::isfinite(d.v)) return false;
    out.ll += v * d.v;
    make_terms(0, x, spline ? zr : z.data(), spline ? dr : dz.data(), terms, vr);
    add_terms(terms, d, v, out, need_hess, nullptr);
    return wc_addls(th, i, t, -v, out, need_hess);
  }
  // For every subject with positive weight and every time tg[a] (+infinity allowed: the end of follow-up) the pieces
  // v_i L_i(t_a) (value, gradient and, with need_hess, information of Eval) and, when d_i(t_a) = 1, the piece v_i log lambda(T_i);
  // sink(i, a, L, event or null). One pass per subject: the sum over the support points is accumulated once and read at each t_a.
  bool wc_paths(const std::vector<double>& th, const std::vector<double>& tg, bool need_hess,
                const std::function<bool(std::size_t, std::size_t, const Eval&, const Eval*)>& sink) const {
    const std::size_t P = P_, n = n_, mt = tg.size(), m = ct_.size();
    auto fresh = [&](Eval& e) { e.ll = 0.0; e.g.assign(P, 0.0); e.H = Mat(P); };
    for (std::size_t i = 0; i < n; ++i) {
      const double v = vw_of(i);
      if (!(v > 0.0)) continue;
      const double e0 = (entry_ && entry_[i] > 0.0) ? entry_[i] : 0.0, T = time_[i];
      const bool comp = kind_[i] == 2 && denom_[i] > 0.0;
      Eval xe, run, snap, cache;
      bool have_xe = false, have_cache = false;
      if (kind_[i] == 1) { fresh(xe); if (!wc_event_extra(th, i, xe, need_hess)) return false; have_xe = true; }
      Eval ent;
      if (e0 > 0.0) { fresh(ent); if (!wc_addls(th, i, e0, -v, ent, need_hess)) return false; }
      double wtot = 0.0, wcons = 0.0;
      std::size_t jp = 0;
      if (comp) {
        fresh(run);
        jp = first_[i];
        for (std::size_t j = jp; j < m; ++j) wtot += v * mu(i, j) / denom_[i];
      }
      for (std::size_t a = 0; a < mt; ++a) {
        const double t = tg[a];
        if (!(t > e0)) continue;
        if (!comp || !(t > T)) {
          const double u = std::min(T, t);
          if (!(u > 0.0)) continue;
          if (u == T && have_cache) snap = cache;
          else {
            fresh(snap);
            if (!wc_addls(th, i, u, v, snap, need_hess)) return false;
            if (e0 > 0.0) { snap.ll += ent.ll; for (std::size_t c = 0; c < P; ++c) snap.g[c] += ent.g[c]; if (need_hess) for (std::size_t k = 0; k < P * P; ++k) snap.H.a[k] += ent.H.a[k]; }
            if (u == T) { cache = snap; have_cache = true; }
          }
        } else {
          while (jp < m && ct_[jp] <= t) {
            const double mj = mu(i, jp);
            if (mj != 0.0) { const double w = v * mj / denom_[i]; if (!wc_addls(th, i, ct_[jp], w, run, need_hess)) return false; wcons += w; }
            ++jp;
          }
          snap = run;
          const double wafter = wtot - wcons;
          if (std::isfinite(t) && std::fabs(wafter) > 1e-14 * std::fmax(1.0, std::fabs(wtot)))
            if (!wc_addls(th, i, t, wafter, snap, need_hess)) return false;
          if (e0 > 0.0) { snap.ll += ent.ll; for (std::size_t c = 0; c < P; ++c) snap.g[c] += ent.g[c]; if (need_hess) for (std::size_t k = 0; k < P * P; ++k) snap.H.a[k] += ent.H.a[k]; }
        }
        if (!sink(i, a, snap, (have_xe && T <= t) ? &xe : nullptr)) return false;
      }
    }
    return true;
  }
  // Terms of the processes that come from the estimation of the weights: for the quantity Q_i(t_a) (nq values per subject and time,
  // the array `own`, row (i * mt + a) * nq: q_i or the score a_i, with the factor v_i), E_k(b; a, c) = d / d v_k of
  // sum_{i: x_i <= z_b} Q_i(t_a)_c with every estimated weight recomputed (infinitesimal jackknife of Zhang, Zhang & Fine 2011, App. B;
  // Bellach et al. 2020, Suppl. S1; as ij_scores), times v_k, for the thresholds b in the order given (ord: subjects sorted by x,
  // npos[b]: the number of them with x <= z_b). cb(b, E) with E of size n x mt x nq (row (k * mt + a) * nq + c). The derivative is
  // taken through the masses mu_ij / W_i only (the own rows of a subject before T_i carry no estimated weight): Q_i(t) =
  // own(i, t) + sum_j (mu_ij / W_i) phi_ij(t), phi_ij(t) = v_i * log S(min(c_j, t)) or its gradient.
  bool wc_weight_terms(const std::vector<double>& th, const std::vector<double>& tg, std::size_t nq, const std::vector<double>& own,
                       const std::vector<std::size_t>& ord, const std::vector<std::size_t>& npos,
                       const std::function<bool(std::size_t, const std::vector<double>&)>& cb) const {
    const std::size_t n = n_, m = ct_.size(), mt = tg.size(), nc = mt * nq, P = P_;
    if (grid_) return false;
    RevTape T;
    std::vector<int> vin, mnode, dnode, gin, din, rnode, anode, Lnode;
    if (!cox_) tape_km(T, vin, mnode, dnode); else tape_cox(T, vin, gin, din, rnode, anode, Lnode);
    std::vector<double> adj0(T.size() * nc, 0.0), adj, E(n * nc, 0.0);
    std::vector<double> phiJ, phiT(nc), g(P), acc(nc);
    std::vector<char> active(mt, 0);
    // Kaplan-Meier weights: the value of phi_i at the censoring time j and the point tg[a] is phi_i(c_j) for c_j <= tg[a] and phi_i(tg[a]) after.
    // The parts of the adjoints of the masses are therefore collected per censoring time (R1, for all points from c_j on) and per point (R2, for all
    // censoring times after it) and written into the adjoints when they are needed.
    const std::size_t ng = cox_ || m == 0 ? 0 : mnode.size() / m;
    std::vector<double> R1(ng * m * nq, 0.0), R2(ng * nc, 0.0), after(ng * (m + 1), 0.0);
    std::vector<std::size_t> ja(mt, 0);                    // the first censoring time after tg[a]
    for (std::size_t a = 0; a < mt && !cox_; ++a) while (ja[a] < m && ct_[ja[a]] <= tg[a]) ++ja[a];
    auto used = [&](std::size_t g, std::size_t j) { return mnode[g * m + j] >= 0 && mass_of(g, j) != 0.0; };
    for (std::size_t gr = 0; gr < ng; ++gr) for (std::size_t j = m; j-- > 0;) after[gr * (m + 1) + j] = after[gr * (m + 1) + j + 1] + (used(gr, j) ? mass_of(gr, j) : 0.0);
    std::vector<double> sum1(nq);
    auto flush = [&]() {
      for (std::size_t gr = 0; gr < ng; ++gr) {
        std::size_t a0 = 0;                                // the points are increasing
        for (std::size_t j = 0; j < m; ++j) {
          while (a0 < mt && ja[a0] <= j) ++a0;             // points 0 .. a0 - 1 are before c_j
          if (!used(gr, j)) continue;
          double* aj = &adj0[static_cast<std::size_t>(mnode[gr * m + j]) * nc];
          for (std::size_t k = 0; k < a0 * nq; ++k) aj[k] += R2[gr * nc + k];
          for (std::size_t a = a0; a < mt; ++a) for (std::size_t c = 0; c < nq; ++c) aj[a * nq + c] += R1[(gr * m + j) * nq + c];
        }
      }
      std::fill(R1.begin(), R1.end(), 0.0);
      std::fill(R2.begin(), R2.end(), 0.0);
    };
    auto phi = [&](std::size_t i, double u, double* out) -> bool {
      if (nq == 1) {
        const double* x = X_ + i * s_.p;
        std::vector<double> z, dz;
        D2 d;
        if (!log_surv(th, x, u, nullptr, nullptr, z, dz, d, offset_of(i, 0), vrow_of(i))) return false;
        out[0] = d.v;
        return true;
      }
      return grad_ls(th, i, u, out);
    };
    auto seed = [&](std::size_t i) -> bool {
      const double v = vw_of(i);
      if (!(v > 0.0)) return true;
      if (cox_ && !cxd_.amult.empty()) {                 // the factor 1 / H(Y_i | z_i) of every term of the subject
        double* aa = &adj0[static_cast<std::size_t>(anode[i]) * nc];
        for (std::size_t c = 0; c < nc; ++c) aa[c] += own[i * nc + c] / cxd_.amult[i];
      }
      if (kind_[i] != 2) return true;
      const double Wd = denom_[i];
      if (!(Wd > 0.0)) return true;
      const std::size_t f = first_[i], g0 = grp_[i];
      bool any = false;
      for (std::size_t a = 0; a < mt; ++a) { active[a] = tg[a] > time_[i] && (!(entry_ && entry_[i] > 0.0) || tg[a] > entry_[i]); any = any || active[a]; }
      if (!any || f >= m) return true;
      phiJ.assign((m - f) * nq, 0.0);
      for (std::size_t j = f; j < m; ++j) if (!phi(i, ct_[j], &phiJ[(j - f) * nq])) return false;
      for (std::size_t a = 0; a < mt; ++a)
        if (active[a] && std::isfinite(tg[a]) && !phi(i, tg[a], &phiT[a * nq])) return false;
      auto val = [&](std::size_t j, std::size_t a, std::size_t c) { return ct_[j] <= tg[a] ? phiJ[(j - f) * nq + c] : phiT[a * nq + c]; };
      if (!cox_) {
        std::fill(acc.begin(), acc.end(), 0.0);
        std::fill(sum1.begin(), sum1.end(), 0.0);
        std::size_t j = f;
        for (std::size_t a = 0; a < mt; ++a) {             // active points only: tg[a] after the event, so that c_f, the first censoring time after it, is at most c_ja
          if (!active[a]) continue;
          for (; j < ja[a]; ++j) if (used(g0, j)) {
            const double mj = mass_of(g0, j);
            for (std::size_t c = 0; c < nq; ++c) { const double cf = v / Wd * phiJ[(j - f) * nq + c]; R1[(g0 * m + j) * nq + c] += cf; sum1[c] += mj * cf; }
            if (ct_[j] == time_[i])                        // R1 also reaches the point at the event time itself, which is not active
              for (std::size_t e = 0; e < a; ++e) if (tg[e] == time_[i])
                for (std::size_t c = 0; c < nq; ++c) adj0[static_cast<std::size_t>(mnode[g0 * m + j]) * nc + e * nq + c] -= v / Wd * phiJ[(j - f) * nq + c];
          }
          const double left = after[g0 * (m + 1) + std::max(f, ja[a])];
          for (std::size_t c = 0; c < nq; ++c) {
            acc[a * nq + c] = sum1[c];
            if (left != 0.0) { const double cf = v / Wd * phiT[a * nq + c]; R2[g0 * nc + a * nq + c] += cf; acc[a * nq + c] += left * cf; }
          }
        }
        double* ad = &adj0[static_cast<std::size_t>(dnode[i]) * nc];
        for (std::size_t c = 0; c < nc; ++c) ad[c] -= acc[c] / Wd;
        return true;
      }
      const double r = crisk_[i], LT = LT_[i];
      for (std::size_t j = f; j + 1 < m; ++j) {
        const double L = Lc_[g0 * m + j], Ej = std::exp(-r * (L - LT));
        if (Ej == 0.0) break;
        double* al = &adj0[static_cast<std::size_t>(Lnode[g0 * m + j]) * nc];
        double* ar = &adj0[static_cast<std::size_t>(rnode[i]) * nc];
        double* at = f > 0 ? &adj0[static_cast<std::size_t>(Lnode[g0 * m + f - 1]) * nc] : nullptr;
        for (std::size_t a = 0; a < mt; ++a) {
          if (!active[a]) continue;
          for (std::size_t c = 0; c < nq; ++c) {
            const double cj = v * (val(j + 1, a, c) - val(j, a, c));
            al[a * nq + c] -= cj * r * Ej;
            if (at) at[a * nq + c] += cj * r * Ej;
            ar[a * nq + c] -= cj * (L - LT) * Ej;
          }
        }
      }
      return true;
    };
    std::size_t pos = 0;
    for (std::size_t b = 0; b < npos.size(); ++b) {
      while (pos < npos[b]) if (!seed(ord[pos++])) return false;
      flush();
      adj = adj0;
      T.sweep(adj, nc);
      for (std::size_t k = 0; k < n; ++k) {
        double* ek = &E[k * nc];
        if (!cox_) {
          const double v = vw_of(k);
          for (std::size_t c = 0; c < nc; ++c) ek[c] = v > 0.0 ? v * adj[static_cast<std::size_t>(vin[k]) * nc + c] : 0.0;
          continue;
        }
        const double v = vorig_[k];
        for (std::size_t c = 0; c < nc; ++c) {
          double t = 0.0;
          if (v > 0.0) {
            t = v * adj[static_cast<std::size_t>(vin[k]) * nc + c];
            for (std::size_t a = 0; a < cxd_.pc; ++a) t += adj[static_cast<std::size_t>(gin[a]) * nc + c] * cxd_.dgam[k * cxd_.pc + a];
            for (std::size_t a = 0; a < cxd_.pt; ++a) t += adj[static_cast<std::size_t>(din[a]) * nc + c] * cxd_.ddel[k * cxd_.pt + a];
          }
          ek[c] = t;
        }
      }
      if (!cb(b, E)) return false;
    }
    return true;
  }
  // Largest relative difference between the weights rebuilt on the tape and those of the model (a check of the mirror code).
  double tape_check() const {
    RevTape T;
    double mx = 0.0;
    auto rel = [](double a, double b) { return std::fabs(a - b) / std::fmax(1e-300, std::fmax(std::fabs(a), std::fabs(b))); };
    const std::size_t m = ct_.size();
    if (!cox_) {
      std::vector<int> vin, mnode, dnode;
      tape_km(T, vin, mnode, dnode);
      for (std::size_t g = 0; g < ng_; ++g)
        for (std::size_t j = 0; j < m; ++j) {
          const double a = mass_of(g, j), b2 = mnode[g * m + j] >= 0 ? T.val(mnode[g * m + j]) : 0.0;
          if (a != 0.0 || b2 != 0.0) mx = std::fmax(mx, rel(a, b2));
        }
      for (std::size_t i = 0; i < n_; ++i) if (kind_[i] == 2 && vw_of(i) > 0.0) mx = std::fmax(mx, rel(denom_[i], T.val(dnode[i])));
      return mx;
    }
    std::vector<int> vin, gin, din, rnode, anode, Lnode;
    tape_cox(T, vin, gin, din, rnode, anode, Lnode);
    for (std::size_t g = 0; g < ng_; ++g)
      for (std::size_t j = 0; j + 1 < m; ++j) if (Lc_[g * m + j] != 0.0 && !std::isinf(Lc_[g * m + j])) mx = std::fmax(mx, rel(Lc_[g * m + j], T.val(Lnode[g * m + j])));
    for (std::size_t i = 0; i < n_; ++i) {
      if (!(vorig_[i] > 0.0)) continue;
      mx = std::fmax(mx, rel(crisk_[i], T.val(rnode[i])));
      if (!cxd_.amult.empty()) mx = std::fmax(mx, rel(cxd_.amult[i], T.val(anode[i])));
    }
    return mx;
  }

 private:
  // gradient of log{1 - F_1(t; z_i)} in the parameters (offset and V of subject i)
  bool grad_ls(const std::vector<double>& th, std::size_t i, double t, double* g) const {
    const double* x = X_ + i * s_.p;
    const double* vr = vrow_of(i);
    std::vector<double> z, dz;
    std::vector<Term> terms;
    D2 d;
    if (!log_surv(th, x, t, nullptr, nullptr, z, dz, d, offset_of(i, 0), vr)) return false;
    Eval e;
    e.g.assign(P_, 0.0);
    make_terms(0, x, z.data(), dz.data(), terms, vr);
    add_terms(terms, d, 1.0, e, false, nullptr);
    for (std::size_t a = 0; a < P_; ++a) g[a] = e.g[a];
    return true;
  }
  // The masses (ng_ x m, node or -1) and W_g(T_i-) (n, node or -1) of build_weights (grid 0) recorded on a tape as functions of
  // the case weights (inputs vin, one per subject): the same operations in the same order.
  void tape_km(RevTape& T, std::vector<int>& vin, std::vector<int>& mnode, std::vector<int>& dnode) const {
    const std::size_t n = n_, NG = ng_, m = ct_.size();
    const double* time = time_;
    vin.assign(n, -1);
    std::vector<double> value(n);
    for (std::size_t i = 0; i < n; ++i) value[i] = vw_of(i);
    if (ent_)                                            // the weights on the grid of build_weights, so that both decide alike
      for (std::size_t g = 0; g < ncg_; ++g) {
        std::vector<std::size_t> mb;
        std::vector<double> w;
        for (std::size_t i = 0; i < n; ++i) if (vw_of(i) > 0.0 && cg_[i] == g) mb.push_back(i);
        std::sort(mb.begin(), mb.end(), [time](std::size_t a, std::size_t b) { return time[a] < time[b]; });
        for (std::size_t i : mb) w.push_back(value[i]);
        w = grid_weights(w);
        for (std::size_t c = 0; c < mb.size(); ++c) value[mb[c]] = w[c];
      }
    for (std::size_t i = 0; i < n; ++i) vin[i] = T.leaf(value[i]);
    auto en = [&](std::size_t i) { return ent_ ? entry_[i] : 0.0; };
    mnode.assign(NG * m, -1);
    dnode.assign(n, -1);
    auto put = [&](std::size_t g, double c, int node) {
      const std::size_t j = static_cast<std::size_t>(std::lower_bound(ct_.begin(), ct_.end(), c) - ct_.begin());
      mnode[g * m + j] = mnode[g * m + j] < 0 ? node : T.add(mnode[g * m + j], node);
    };
    std::vector<int> Wend(NG, T.zero());
    auto close_group = [&](std::size_t g, double last) {     // as build_weights
      if (!(last < tmax_) || !(std::fabs(T.val(Wend[g])) > 1e-14)) return;
      put(g, last, Wend[g]);
      Wend[g] = T.zero();
    };
    std::size_t next = ncg_;                             // next mass group of a stretch ("zhang", as build_weights)
    for (std::size_t g = 0; g < ncg_; ++g) {
      std::vector<std::size_t> mb;
      for (std::size_t i = 0; i < n; ++i) if (vw_of(i) > 0.0 && cg_[i] == g) mb.push_back(i);
      if (mb.empty()) continue;
      std::sort(mb.begin(), mb.end(), [time](std::size_t a, std::size_t b) { return time[a] < time[b]; });
      if (!ent_) {
        std::vector<int> suf(mb.size() + 1, T.zero());
        for (std::size_t a = mb.size(); a-- > 0;) suf[a] = T.add(suf[a + 1], vin[mb[a]]);
        int G = T.one();
        for (std::size_t a = 0; a < mb.size();) {
          std::size_t b = a;
          int dc = T.zero(), de = T.zero();
          while (b < mb.size() && time[mb[b]] == time[mb[a]]) { if (kind_[mb[b]] == 0) dc = T.add(dc, vin[mb[b]]); else de = T.add(de, vin[mb[b]]); ++b; }
          if (T.val(dc) > 0.0) {
            const int atrisk = T.sub(suf[a], de);
            const int Gn = T.mul(G, T.one_minus(T.div(dc, atrisk)));
            put(g, time[mb[a]], T.sub(G, Gn));
            G = Gn;
          }
          a = b;
        }
        Wend[g] = G;
        close_group(g, time[mb.back()]);
        continue;
      }
      std::vector<double> ke, kt, kc, kl, kv;
      std::vector<int> wv, wc, wl, wvv;
      for (std::size_t i : mb) {
        ke.push_back(en(i)); kt.push_back(time[i]); wv.push_back(vin[i]);
        if (kind_[i] == 0) { kc.push_back(time[i]); wc.push_back(vin[i]); } else { kv.push_back(time[i]); wvv.push_back(vin[i]); }
        if (en(i) > 0.0) { kl.push_back(en(i)); wl.push_back(vin[i]); }
      }
      const TapeCum Wse(T, ke, wv), Wst(T, kt, wv), Wct(T, kc, wc), Wlt(T, kl, wl), Wev(T, kv, wvv);
      if (ekind_ == 1) {
        std::vector<double> ct = kc, lt = kl;
        std::sort(ct.begin(), ct.end()); ct.erase(std::unique(ct.begin(), ct.end()), ct.end());
        std::sort(lt.begin(), lt.end()); lt.erase(std::unique(lt.begin(), lt.end()), lt.end());
        std::vector<int> cumG(ct.size() + 1, T.one());
        for (std::size_t k = 0; k < ct.size(); ++k) {
          const int Y = T.sub(T.sub(Wse.lt(ct[k]), Wst.lt(ct[k])), T.sub(Wev.le(ct[k]), Wev.lt(ct[k])));
          const int d = T.sub(Wct.le(ct[k]), Wct.lt(ct[k]));
          cumG[k + 1] = T.val(Y) > 0.0 ? T.mul(cumG[k], T.one_minus(T.div(d, Y))) : T.zero();
        }
        std::vector<int> Hrev(lt.size() + 1, T.one());
        for (std::size_t k = lt.size(); k-- > 0;) {
          const int Rk = T.sub(Wse.le(lt[k]), Wst.le(lt[k]));
          const int e = T.sub(Wlt.le(lt[k]), Wlt.lt(lt[k]));
          Hrev[k] = T.val(Rk) > 0.0 ? T.mul(T.one_minus(T.div(e, Rk)), Hrev[k + 1]) : T.zero();
        }
        auto Wr = [&](double a) { return T.mul(cumG[count_le(ct, a)], Hrev[count_le(lt, a)]); };
        auto Wl = [&](double a) { return T.mul(cumG[count_lt(ct, a)], Hrev[count_lt(lt, a)]); };
        std::vector<double> J = ct;
        J.insert(J.end(), lt.begin(), lt.end());
        std::sort(J.begin(), J.end()); J.erase(std::unique(J.begin(), J.end()), J.end());
        for (double c : J) {
          const int l = Wl(c), r = Wr(c), mu = T.sub(l, r);
          if (std::fabs(T.val(mu)) > 1e-14 * std::fmax(std::fabs(T.val(l)), std::fabs(T.val(r)))) put(g, c, mu);
        }
        Wend[g] = J.empty() ? Hrev[0] : Wr(J.back());
        close_group(g, time[mb.back()]);
      } else {
        std::vector<double> J = kt;
        J.insert(J.end(), kl.begin(), kl.end());
        std::sort(J.begin(), J.end()); J.erase(std::unique(J.begin(), J.end()), J.end());
        int S = T.one();
        std::size_t cur = g;
        for (double u : J) {
          const int bl = T.sub(Wse.lt(u), Wst.lt(u));
          const int br = T.sub(Wse.le(u), Wst.le(u));
          int Sr = S;
          bool zero = false;
          const int dA = T.sub(Wev.le(u), Wev.lt(u));
          if (T.val(dA) > 0.0) {
            const int q = T.val(bl) > 0.0 ? T.one_minus(T.div(dA, bl)) : T.zero();
            if (T.val(q) > 0.0) Sr = T.mul(S, q); else zero = true;
          }
          const int l = T.val(S) > 0.0 ? T.div(bl, S) : T.zero();
          const int r = zero ? T.zero() : T.div(br, Sr);
          const int mu = T.sub(l, r);
          if (std::fabs(T.val(mu)) > 1e-12 * std::fmax(std::fabs(T.val(l)), std::fabs(T.val(r)))) put(cur, u, mu);
          if (zero) { cur = next++; S = T.one(); continue; }
          S = Sr;
        }
      }
    }
    if (tail_)
      for (std::size_t g = 0; g < NG; ++g) if (std::fabs(T.val(Wend[g])) > 1e-14) mnode[g * m + m - 1] = Wend[g];
    for (std::size_t g = 0; g < NG; ++g) {
      std::vector<int> suf(m + 1, T.zero());
      for (std::size_t j = m; j-- > 0;) suf[j] = mnode[g * m + j] >= 0 ? T.add(suf[j + 1], mnode[g * m + j]) : suf[j + 1];
      for (std::size_t i = 0; i < n_; ++i) if (kind_[i] == 2 && vw_of(i) > 0.0 && grp_[i] == g) dnode[i] = suf[first_[i]];
    }
  }
  // The Cox models on a tape: inputs the case weights (vin), gamma (gin), delta (din); outputs r_i = exp(z_i gamma) (rnode), the
  // cumulative Breslow hazards at the support (Lnode, ng_ x m, the last point excluded) and 1 / H(Y_i | z_i) (anode, with entry).
  // Breslow (1974) increments d / S0 as fg_cens_cox.hpp (risk set X >= c, per group) and fg_cov_entry.hpp (risk sets
  // e < c <= X for the censoring model, e <= l < X for the entry model in reversed time).
  void tape_cox(RevTape& T, std::vector<int>& vin, std::vector<int>& gin, std::vector<int>& din, std::vector<int>& rnode,
                std::vector<int>& anode, std::vector<int>& Lnode) const {
    const std::size_t n = n_, NG = ng_, m = ct_.size(), pc = cxd_.pc, pt = cxd_.pt;
    const double* time = time_;
    vin.assign(n, -1); gin.assign(pc, -1); din.assign(pt, -1); rnode.assign(n, T.one()); anode.assign(n, T.one());
    for (std::size_t i = 0; i < n; ++i) vin[i] = T.leaf(vorig_[i]);
    for (std::size_t a = 0; a < pc; ++a) gin[a] = T.leaf(cxd_.gamma[a]);
    for (std::size_t a = 0; a < pt; ++a) din[a] = T.leaf(cxd_.delta[a]);
    auto linpred = [&](const std::vector<double>& Z, std::size_t q, const std::vector<int>& in, std::size_t i) {
      int s = T.zero();
      for (std::size_t a = 0; a < q; ++a) s = T.add(s, T.scale(in[a], Z[i * q + a]));
      return T.exp(s);
    };
    std::vector<int> vr(n, T.zero());
    for (std::size_t i = 0; i < n; ++i) {
      if (!(vorig_[i] > 0.0)) continue;
      rnode[i] = linpred(cxd_.Zc, pc, gin, i);
      vr[i] = T.mul(vin[i], rnode[i]);
    }
    Lnode.assign(NG * m, T.zero());
    auto map_support = [&](std::size_t g, const std::vector<double>& jt, const std::vector<int>& Lc) {
      std::size_t k = 0;
      int cur = T.zero();
      for (std::size_t j = 0; j + 1 < m; ++j) {
        while (k < jt.size() && jt[k] <= ct_[j]) cur = Lc[k++];
        Lnode[g * m + j] = cur;
      }
    };
    const bool ent = !cxd_.amult.empty();
    if (!ent) {
      for (std::size_t g = 0; g < NG; ++g) {
        std::vector<std::size_t> mb;
        for (std::size_t i = 0; i < n; ++i) if (vorig_[i] > 0.0 && cg_[i] == g) mb.push_back(i);
        std::stable_sort(mb.begin(), mb.end(), [time](std::size_t a, std::size_t b) { return time[a] < time[b]; });
        std::vector<int> s0(mb.size() + 1, T.zero());
        for (std::size_t a = mb.size(); a-- > 0;) s0[a] = T.add(s0[a + 1], vr[mb[a]]);
        std::vector<double> jt;
        std::vector<int> Lc;
        int L = T.zero();
        for (std::size_t a = 0; a < mb.size();) {
          std::size_t b = a;
          int d = T.zero();
          bool any = false;
          for (; b < mb.size() && time[mb[b]] == time[mb[a]]; ++b) if (kind_[mb[b]] == 0) { d = T.add(d, vin[mb[b]]); any = true; }
          if (any && T.val(d) > 0.0) { L = T.add(L, T.div(d, s0[a])); jt.push_back(time[mb[a]]); Lc.push_back(L); }
          a = b;
        }
        map_support(g, jt, Lc);
      }
      return;
    }
    const std::vector<double>& e = cxd_.entry;
    std::vector<double> kx, ke, kc, kl;
    std::vector<int> wx, wc, wl;
    for (std::size_t i = 0; i < n; ++i) {
      if (!(vorig_[i] > 0.0)) continue;
      kx.push_back(time[i]); ke.push_back(e[i]); wx.push_back(vr[i]);
      if (kind_[i] == 0) { kc.push_back(time[i]); wc.push_back(vin[i]); }
      if (e[i] > 0.0) { kl.push_back(e[i]); wl.push_back(vin[i]); }
    }
    {                                                    // censoring model with entry
      const TapeCum X(T, kx, wx), E(T, ke, wx), C(T, kc, wc);
      std::vector<double> cj = kc;
      std::sort(cj.begin(), cj.end()); cj.erase(std::unique(cj.begin(), cj.end()), cj.end());
      std::vector<int> Lc;
      int L = T.zero();
      for (double c : cj) { L = T.add(L, T.div(T.sub(C.le(c), C.lt(c)), T.sub(E.lt(c), X.lt(c)))); Lc.push_back(L); }
      map_support(0, cj, Lc);
    }
    std::vector<int> wh(kx.size());                      // entry model in reversed time
    {
      std::size_t q = 0;
      for (std::size_t i = 0; i < n; ++i) {
        if (!(vorig_[i] > 0.0)) continue;
        wh[q++] = pt > 0 ? T.mul(vin[i], linpred(cxd_.Zt, pt, din, i)) : vin[i];
      }
    }
    const TapeCum Xh(T, kx, wh), Eh(T, ke, wh), Lv(T, kl, wl);
    std::vector<double> lj = kl;
    std::sort(lj.begin(), lj.end()); lj.erase(std::unique(lj.begin(), lj.end()), lj.end());
    std::vector<int> suf(lj.size() + 1, T.zero());
    std::vector<int> dl(lj.size());
    for (std::size_t k = 0; k < lj.size(); ++k) dl[k] = T.div(T.sub(Lv.le(lj[k]), Lv.lt(lj[k])), T.sub(Eh.le(lj[k]), Xh.le(lj[k])));
    for (std::size_t k = lj.size(); k-- > 0;) suf[k] = T.add(suf[k + 1], dl[k]);
    for (std::size_t i = 0; i < n; ++i) {
      if (!(vorig_[i] > 0.0)) continue;
      const int rh = pt > 0 ? linpred(cxd_.Zt, pt, din, i) : T.one();
      const std::size_t k = static_cast<std::size_t>(std::lower_bound(lj.begin(), lj.end(), time[i]) - lj.begin());
      anode[i] = T.exp(T.mul(rh, suf[k]));
    }
  }

  // log{1 - F(t; x)} as a function of the local variables
  bool log_surv(const std::vector<double>& th, const double* x, double t, const double* zr, const double* dr,
                std::vector<double>& z, std::vector<double>& dz, D2& ls, double off = 0.0, const double* vr = nullptr) const {
    D2 q[3], F;
    locals<D2>(th, 0, t, zr, dr, q, z, dz, vr);
    if (!direct_Ff<D2>(s_.baseline[0], t, q, alpha_var(th, 0), D2::variable(4, eta_of(th, 0, x) + off), &F, nullptr)) return false;
    const double S = 1.0 - F.v;
    if (!(S > 0.0)) return false;
    ls = chain(F, std::log1p(-F.v), -1.0 / S, -1.0 / (S * S));
    return true;
  }
  struct Work {                                          // working storage of the terms of one subject, one per thread
    std::vector<double> z, dz, Gz, Zss, Zsa, Hzz;
    std::vector<Term> terms;
  };
  // scores of all subjects with the weights as fixed (n x P), after prepare(th); false outside the support
  bool own_scores(const std::vector<double>& th, double* S) const {
    std::atomic<bool> ok{true};
    direct_for_blocks(n_, nthreads_, [&](std::size_t i0, std::size_t i1, std::size_t) {
      Eval e;
      e.H = Mat(P_);
      Work wk;
      for (std::size_t i = i0; i < i1 && ok.load(std::memory_order_relaxed); ++i) {
        e.ll = 0.0;
        e.g.assign(P_, 0.0);
        if (!contribution(th, i, e, false, wk)) { ok.store(false, std::memory_order_relaxed); return; }
        for (std::size_t a = 0; a < P_; ++a) S[i * P_ + a] = e.g[a];
      }
    });
    return ok.load();
  }
  bool contribution(const std::vector<double>& th, std::size_t i, Eval& out, bool need_hess, Work& wk) const {
    const double v = vw_of(i);
    if (!(v > 0.0)) return true;                         // weight 0: the subject is left out
    if (!base_contribution(th, i, v, out, need_hess, wk)) return false;
    if (entry_ && entry_[i] > 0.0) {                     // the row starts at e_i: - v log{1 - F_1(e_i)}
      const bool spline = s_.baseline[0] == BASE_SPLINE;
      const double* x = X_ + i * s_.p;
      const double* vr = vrow_of(i);
      const double* zr = spline ? &zent_[0][i * nb_[0]] : nullptr;
      const double* dr = spline ? &dzent_[0][i * nb_[0]] : nullptr;
      std::vector<double>&z = wk.z, &dz = wk.dz;
      std::vector<Term>& terms = wk.terms;
      D2 d;
      if (!log_surv(th, x, entry_[i], zr, dr, z, dz, d, offset_of(i, 0), vr)) return false;
      out.ll -= v * d.v;
      make_terms(0, x, spline ? zr : z.data(), spline ? dr : dz.data(), terms, vr);
      add_terms(terms, d, -v, out, need_hess, nullptr);
    }
    return true;
  }
  bool base_contribution(const std::vector<double>& th, std::size_t i, double v, Eval& out, bool need_hess, Work& wk) const {
    const double* x = X_ + i * s_.p;
    const double t = time_[i];
    const double off = offset_of(i, 0);
    const double* vr = vrow_of(i);
    const bool spline = s_.baseline[0] == BASE_SPLINE;
    const double* zr = spline ? &zrow_[0][i * nb_[0]] : nullptr;
    const double* dr = spline ? &dzrow_[0][i * nb_[0]] : nullptr;
    std::vector<double>&z = wk.z, &dz = wk.dz;
    std::vector<Term>& terms = wk.terms;
    D2 d;
    if (kind_[i] == 1) {
      D2 q[3];
      locals<D2>(th, 0, t, zr, dr, q, z, dz, vr);
      if (!direct_Ff<D2>(s_.baseline[0], t, q, alpha_var(th, 0), D2::variable(4, eta_of(th, 0, x) + off), nullptr, &d) ||
          !std::isfinite(d.v)) return false;
      out.ll += v * d.v;
      make_terms(0, x, spline ? zr : z.data(), spline ? dr : dz.data(), terms, vr);
      add_terms(terms, d, v, out, need_hess, nullptr);
      return true;
    }
    // censored, or competing event with W_g(T_i-) = 0 ("geskus" H(T_i-) = 0 when a reverse-time risk set holds only entering
    // subjects): the rows after T_i have weight 0 and the own row up to T_i remains, as fg_expand_ext
    if (kind_[i] == 0 || !(denom_[i] > 0.0)) {
      if (!(t > 0.0)) return true;                       // censored at time 0: no information
      if (!log_surv(th, x, t, zr, dr, z, dz, d, off, vr)) return false;
      out.ll += v * d.v;
      make_terms(0, x, spline ? zr : z.data(), spline ? dr : dz.data(), terms, vr);
      add_terms(terms, d, v, out, need_hess, nullptr);
      return true;
    }
    // competing event: the weighted rows after T_i, summed by parts (masses of the group of the subject)
    const double den = denom_[i] / v;
    if (!(den > 0.0)) return true;
    const bool pair = slow_ || vslow_;
    if (spline && !pair) return spline_competing(th, i, x, den, out, need_hess, wk);
    if (spline) {                                        // the local variables depend on the time point
      for (std::size_t j = first_[i]; j < ct_.size(); ++j) {
        const double mj = mu(i, j);
        if (mj == 0.0) continue;
        if (!log_surv(th, x, ct_[j], nullptr, nullptr, z, dz, d, off, vr)) return false;
        const double w = mj / den;
        out.ll += w * d.v;
        make_terms(0, x, z.data(), dz.data(), terms, vr);
        add_terms(terms, d, w, out, need_hess, nullptr);
      }
      return true;
    }
    D2 acc(0.0);
    if (!pair) {
      if (!competing_sum(th, i, x, den, acc)) return false;
    } else {
      for (std::size_t j = first_[i]; j < ct_.size(); ++j) {
        const double mj = mu(i, j);
        if (mj == 0.0 && !slow_) continue;
        if (!log_surv(th, x, ct_[j], nullptr, nullptr, z, dz, d, off, vr)) return false;
        acc = acc + (mj / den) * d;
      }
    }
    out.ll += acc.v;
    make_terms(0, x, z.data(), dz.data(), terms, vr);
    add_terms(terms, acc, 1.0, out, need_hess, nullptr);
    return true;
  }

 public:
  // the original evaluation of every (subject, support point) pair through the full automatic
  // differentiation, kept to check the fast path
  void set_reference_path(bool on) { slow_ = on; }

 private:
  // Fast exact evaluation of sum_j w_ij log{1 - F(c_j; z_i)} for a non-spline baseline.
  // log{1 - F(c; z)} = -A with A = h(u(c), alpha, eta) = log1p(alpha e^eta u) / alpha (= e^eta u at
  // alpha = 0). u(c_j) and its derivatives in the baseline parameters and alpha (local variables
  // 0-3) depend on c_j only, so they are computed once per evaluation (prepare); the pair (i, j)
  // then needs the closed-form derivatives of h in (u, alpha, eta) only. With alpha fixed at 0 (PH
  // link) A = e^eta u is linear in u and the sum over j is a suffix sum: O(1) per subject.
  void prepare(const std::vector<double>& th) const {
    if (slow_) { ph_ = false; return; }
    const std::size_t m = ct_.size();
    if (s_.baseline[0] == BASE_SPLINE) { prepare_spline(th); return; }
    U_.assign(m, D2(0.0)); ok_.assign(m + 1, 1);
    D2 q[3];
    std::vector<double> z, dz;
    locals<D2>(th, 0, 1.0, nullptr, nullptr, q, z, dz);            // the baseline variables do not depend on t
    const D2 al = alpha_var(th, 0);
    for (std::size_t j = 0; j < m; ++j) {
      D2 u;
      const int rc = base_u<D2>(s_.baseline[0], ct_[j], q, al, u, nullptr);
      if (rc != 0 || !std::isfinite(u.v)) { ok_[j] = 0; U_[j] = D2(0.0); } else U_[j] = u;
    }
    for (std::size_t j = m; j-- > 0;) ok_[j] = ok_[j] && ok_[j + 1];
    ph_ = !s_.alpha_free[0] && alpha_of(th, 0) == 0.0 && !cox_;   // suffix sums need masses common to the group
    if (ph_) {
      suf_.assign(ng_ * (m + 1), D2(0.0));
      for (std::size_t g = 0; g < ng_; ++g) {
        D2* sg = &suf_[g * (m + 1)];
        for (std::size_t j = m; j-- > 0;) sg[j] = sg[j + 1] + mass_of(g, j) * U_[j];
      }
    } else tabulate(th);
  }

  // The sums over the support as functions of the linear predictor, for links other than PH. With alpha > 0,
  //   T_gf(eta) = sum_(j >= f) mass_gj h(u_j, alpha, eta),  h = log(1 + alpha e^eta u) / alpha,
  // and its derivatives in the local variables depend on the subject through its group g, its first support point f and eta only, and are
  // analytic in eta in the strip |Im eta| < pi (the nearest zero of 1 + alpha e^eta u). They are computed at kNodes Chebyshev points of every
  // interval of eta of length 1 that holds enough subjects, for all f by one pass over the support, and interpolated to the subjects: the error is
  // of the order rho^-kNodes = 2e-18 with rho = 12.6 the parameter of the ellipse through i pi (Trefethen 2013, Approximation Theory and Approximation
  // Practice, theorem 8.2), below the rounding of the sum itself. O(m) work per node instead of per subject. A numerical device only; the pairs are summed one by
  // one where it does not apply (alpha <= 0, few subjects, Cox models for the weights).
  static constexpr int kNodes = 16;
  static constexpr int kPacked = 21;                         // value, 5 first and 15 second derivatives
  struct Band { std::size_t g; double mid; std::vector<std::size_t> who; };      // subjects by decreasing first support point
  static void band_nodes(double mid, double* eta) {
    for (int v = 0; v < kNodes; ++v) eta[v] = mid + 0.5 * std::cos(3.14159265358979323846 * (v + 0.5) / kNodes);
  }
  // the values at eta of the Lagrange polynomials of the nodes (barycentric form, Berrut & Trefethen 2004, SIAM Review 46:501-517, sec. 5)
  static void band_weights(const double* node, double eta, double* L) {
    double sum = 0.0;
    for (int v = 0; v < kNodes; ++v) {
      const double d = eta - node[v];
      if (d == 0.0) { for (int w = 0; w < kNodes; ++w) L[w] = w == v ? 1.0 : 0.0; return; }
      L[v] = (v % 2 ? -1.0 : 1.0) * std::sin(3.14159265358979323846 * (v + 0.5) / kNodes) / d;
      sum += L[v];
    }
    for (int v = 0; v < kNodes; ++v) L[v] /= sum;
  }
  // the bands of linear predictors with at least 3 kNodes subjects; `want(i)`: the subjects to be placed, `at(i)` their order
  template <class Want, class At>
  std::vector<Band> bands(const std::vector<double>& th, Want want, At at) const {
    std::vector<Band> out;
    if (cox_ || slow_ || vslow_ || s_.baseline[0] == BASE_SPLINE || !(alpha_of(th, 0) > 0.0)) return out;
    double top = -INFINITY;
    for (const D2& u : U_) top = std::fmax(top, u.v);
    std::vector<std::pair<std::pair<std::size_t, long>, std::size_t>> key;
    for (std::size_t i = 0; i < n_; ++i) {
      if (!want(i)) continue;
      const double eta = eta_of(th, 0, X_ + i * s_.p) + offset_of(i, 0);
      if (!(std::fabs(eta) < 200.0) || !std::isfinite(alpha_of(th, 0) * std::exp(eta + 1.0) * top)) continue;
      key.push_back({{grp_[i], static_cast<long>(std::floor(eta))}, i});
    }
    std::sort(key.begin(), key.end(), [&](const auto& a, const auto& b) {
      if (a.first != b.first) return a.first < b.first;
      return at(a.second) != at(b.second) ? at(a.second) > at(b.second) : a.second < b.second;
    });
    for (std::size_t a = 0; a < key.size();) {
      std::size_t b = a;
      while (b < key.size() && key[b].first == key[a].first) ++b;
      if (b - a >= 3 * static_cast<std::size_t>(kNodes)) {
        Band bd{key[a].first.first, static_cast<double>(key[a].first.second) + 0.5, {}};
        for (std::size_t q = a; q < b; ++q) bd.who.push_back(key[q].second);
        out.push_back(std::move(bd));
      }
      a = b;
    }
    return out;
  }
  void tabulate(const std::vector<double>& th) const {
    tab_at_.assign(n_, -1);
    const std::vector<Band> bd = bands(th, [&](std::size_t i) { return kind_[i] == 2 && vw_of(i) > 0.0 && denom_[i] > 0.0; }, [&](std::size_t i) { return first_[i]; });
    int rows = 0;
    for (const Band& b : bd) for (std::size_t i : b.who) tab_at_[i] = rows++;
    tab_.assign(static_cast<std::size_t>(rows) * kPacked, 0.0);
    const double a = alpha_of(th, 0), ia = 1.0 / a;
    const bool af = s_.alpha_free[0] != 0;
    const int nl = af ? 4 : 3;
    parallel_for(static_cast<int>(bd.size()), nthreads_, [&](int ib) {
      const Band& b = bd[static_cast<std::size_t>(ib)];
      double node[kNodes], E[kNodes], L[kNodes], A[kPacked][kNodes] = {};
      band_nodes(b.mid, node);
      for (int v = 0; v < kNodes; ++v) E[v] = std::exp(node[v]);
      std::size_t j = ct_.size();
      for (std::size_t i : b.who) {
        const std::size_t f = first_[i];
        if (!ok_[f]) break;                                 // refused by competing_sum(), and so are all with an earlier point
        while (j > f) {
          --j;
          const double c = -mass_of(b.g, j);
          if (c == 0.0) continue;
          const D2& u = U_[j];
          double h[kNodes], hu[kNodes], huu[kNodes], hue[kNodes], hee[kNodes];
          for (int v = 0; v < kNodes; ++v) {
            const double w = E[v] * u.v, x = a * w, op = 1.0 + x, iop = 1.0 / op;
            h[v] = c * ia * (log_normal(op) - ((op - 1.0) - x) * iop);          // log1p(x)
            const double cw = c * E[v] * iop;                // hww = -a / op^2, h_w + w h_ww = 1 / op^2
            hu[v] = cw;
            huu[v] = -a * cw * E[v] * iop;
            hue[v] = cw * iop;
            hee[v] = cw * iop * u.v;
          }
          for (int v = 0; v < kNodes; ++v) A[0][v] += h[v];
          for (int k = 0; k < nl; ++k) {
            const double gk = u.g[k];
            for (int v = 0; v < kNodes; ++v) A[1 + k][v] += hu[v] * gk;
            for (int l = 0; l <= k; ++l) {
              const double gg = gk * u.g[l], hh = u.H(k, l);
              double* to = A[6 + k * (k + 1) / 2 + l];
              for (int v = 0; v < kNodes; ++v) to[v] += huu[v] * gg + hu[v] * hh;
            }
            double* to = A[6 + 10 + k];
            for (int v = 0; v < kNodes; ++v) to[v] += hue[v] * gk;
          }
          for (int v = 0; v < kNodes; ++v) A[5][v] += hu[v] * u.v;
          for (int v = 0; v < kNodes; ++v) A[6 + 14][v] += hee[v];
          if (!af) continue;
          for (int v = 0; v < kNodes; ++v) {
            double hd[6];
            const double w = E[v] * u.v;
            h_derivs(w, a, hd);
            const double hua = c * E[v] * hd[4];
            A[4][v] += c * hd[3];
            for (int k = 0; k < 3; ++k) A[6 + 6 + k][v] += hua * u.g[k];
            A[6 + 9][v] += 2.0 * hua * u.g[3] + c * hd[5];
            A[6 + 13][v] += c * w * hd[4];
          }
        }
        band_weights(node, eta_of(th, 0, X_ + i * s_.p) + offset_of(i, 0), L);
        double* to = &tab_[static_cast<std::size_t>(tab_at_[i]) * kPacked];
        for (int q = 0; q < kPacked; ++q) {
          double v = 0.0;
          for (int k = 0; k < kNodes; ++k) v += L[k] * A[q][k];
          to[q] = v;
        }
      }
    });
  }

  bool competing_sum(const std::vector<double>& th, std::size_t i, const double* x, double den, D2& acc) const {
    const std::size_t f = first_[i], g = grp_[i];
    if (!ok_[f]) return false;
    const double eta = eta_of(th, 0, x) + offset_of(i, 0), E = std::exp(eta);
    acc = D2(0.0);
    if (ph_) {                                              // -A = -e^eta sum_j w_j u_j / den
      const D2& S = suf_[g * (ct_.size() + 1) + f];
      const double c = -E / den;
      acc.v = c * S.v;
      for (int k = 0; k < 4; ++k) {
        acc.g[k] = c * S.g[k];
        acc.H(4, k) = c * S.g[k];
        for (int l = 0; l <= k; ++l) acc.H(k, l) = c * S.H(k, l);
      }
      acc.g[4] = c * S.v; acc.H(4, 4) = c * S.v;
      return std::isfinite(acc.v);
    }
    if (tab_at_.size() == n_ && tab_at_[i] >= 0) {          // from the table of prepare()
      const double *v = &tab_[static_cast<std::size_t>(tab_at_[i]) * kPacked], c = 1.0 / den;
      acc.v = c * v[0];
      for (int k = 0; k < 5; ++k) {
        acc.g[k] = c * v[1 + k];
        for (int l = 0; l <= k; ++l) acc.H(k, l) = c * v[6 + k * (k + 1) / 2 + l];
      }
      return std::isfinite(acc.v);
    }
    const double a = alpha_of(th, 0);
    const bool af = s_.alpha_free[0] != 0;                  // local variable 3 (alpha) is live only if estimated
    const int nl = af ? 4 : 3;
    // series coefficients in v for |v| < 0.05 (13 terms: truncation error below 0.05^13 / 14 ~ 1e-18)
    static const struct Series {
      double h[13], a[13], aa[13];
      Series() {
        for (int k = 0; k < 13; ++k) {
          const double sg = (k % 2 == 0) ? 1.0 : -1.0;
          h[k] = sg / (k + 1.0);                                       // log1p(v) / v
          a[k] = -sg * (k + 1.0) / (k + 2.0);                          // {v/(1+v) - log1p(v)} / v^2
          aa[k] = sg * (k + 1.0) * (k + 2.0) / (k + 3.0);              // {-v^2/(1+v)^2 - 2(v/(1+v) - log1p(v))} / v^3
        }
      }
    } ser;
    double G[5] = {0, 0, 0, 0, 0}, Hs[5][5] = {};
    for (std::size_t j = f; j < ct_.size(); ++j) {
      const D2& u = U_[j];
      const double w = E * u.v, v = a * w;
      if (!(v > -1.0) || !std::isfinite(v)) return false;
      const double op = 1.0 + v, iop = 1.0 / op;
      double h, ha, haa;
      if (std::fabs(v) < 0.05) {
        double sh = ser.h[12], sa = ser.a[12], saa = ser.aa[12];
        for (int k = 11; k >= 0; --k) { sh = sh * v + ser.h[k]; sa = sa * v + ser.a[k]; saa = saa * v + ser.aa[k]; }
        h = w * sh; ha = w * w * sa; haa = w * w * w * saa;
      } else {
        const double l = std::log1p(v), gg = v * iop - l, ia = 1.0 / a;
        h = l * ia; ha = gg * ia * ia; haa = (-(v * v) * iop * iop - 2.0 * gg) * ia * ia * ia;
      }
      const double hw = iop, hww = -a * iop * iop, haw = -w * iop * iop;
      // derivatives of h in (u, alpha, eta) from those in (w = e^eta u, alpha)
      const double c = -mu(i, j) / den;                     // log S = -A
      const double hu = c * E * hw, huu = c * E * E * hww, hue = c * (E * hw + E * w * hww), hua = c * E * haw;
      acc.v += c * h;
      for (int k = 0; k < nl; ++k) {
        G[k] += hu * u.g[k];
        for (int l = 0; l <= k; ++l) Hs[k][l] += huu * u.g[k] * u.g[l] + hu * u.H(k, l);
        Hs[4][k] += hue * u.g[k];
      }
      G[4] += c * w * hw;
      Hs[4][4] += c * (w * hw + w * w * hww);
      if (af) {
        G[3] += c * ha;
        for (int k = 0; k < 4; ++k) Hs[3 > k ? 3 : k][3 > k ? k : 3] += hua * u.g[k];
        Hs[3][3] += hua * u.g[3] + c * haa;
        Hs[4][3] += c * w * haw;
      }
    }
    for (int k = 0; k < 5; ++k) {
      acc.g[k] = G[k];
      for (int l = 0; l <= k; ++l) acc.H(k, l) = Hs[k][l];
    }
    return std::isfinite(acc.v);
  }

  // Spline baseline: log u(c_j) = s_j = gamma'z_j, so log{1 - F} = -h(w, alpha) with
  // w = e^(eta + s_j); s_j and eta enter through w only. The gamma derivatives are linear forms
  // in the basis row z_j, accumulated per subject (O(nb^2) per pair, no automatic
  // differentiation); with alpha fixed at 0, h = w and the sums over j are suffix sums.
  void prepare_spline(const std::vector<double>& th) const {
    const std::size_t m = ct_.size(), nb = nb_[0], o = off_[0];
    if (zc_.size() != m * nb) {                           // basis rows at the support points (fixed)
      zc_.assign(m * nb, 0.0); std::vector<double> dz(nb);
      for (std::size_t j = 0; j < m; ++j) rcs_basis(s_.knots[0], std::log(ct_[j]), &zc_[j * nb], dz.data());
      dsc_.assign(m * nb, 0.0);
      for (std::size_t j = 0; j < m; ++j) rcs_basis(s_.knots[0], std::log(ct_[j]), dz.data(), &dsc_[j * nb]);
    }
    sv_.assign(m, 0.0); ok_.assign(m + 1, 1);
    for (std::size_t j = 0; j < m; ++j) {
      double sv = 0.0, dv = 0.0;
      for (std::size_t k = 0; k < nb; ++k) { sv += th[o + k] * zc_[j * nb + k]; dv += th[o + k] * dsc_[j * nb + k]; }
      sv_[j] = sv;
      if (!(dv > 0.0) || !std::isfinite(std::exp(sv))) ok_[j] = 0;   // as base_u: the log cumulative hazard must increase
    }
    for (std::size_t j = m; j-- > 0;) ok_[j] = ok_[j] && ok_[j + 1];
    ph_ = !s_.alpha_free[0] && alpha_of(th, 0) == 0.0 && !cox_;
    if (ph_) {                                            // suffix sums of mass_j e^s_j (1, z_j, z_j z_j')
      const std::size_t L = 1 + nb + nb * nb;
      ssuf_.assign(ng_ * (m + 1) * L, 0.0);
      for (std::size_t g = 0; g < ng_; ++g)
      for (std::size_t j = m; j-- > 0;) {
        const double* nx = &ssuf_[(g * (m + 1) + j + 1) * L];
        double* cu = &ssuf_[(g * (m + 1) + j) * L];
        const double e = mass_of(g, j) * std::exp(sv_[j]);
        const double* z = &zc_[j * nb];
        cu[0] = nx[0] + e;
        for (std::size_t k = 0; k < nb; ++k) {
          cu[1 + k] = nx[1 + k] + e * z[k];
          for (std::size_t l = 0; l < nb; ++l) cu[1 + nb + k * nb + l] = nx[1 + nb + k * nb + l] + e * z[k] * z[l];
        }
      }
    }
  }

  bool spline_competing(const std::vector<double>& th, std::size_t i, const double* x, double den, Eval& out,
                        bool need_hess, Work& wk) const {
    const std::size_t f = first_[i], m = ct_.size(), nb = nb_[0], o = off_[0], g = grp_[i];
    if (!ok_[f]) return false;
    const bool af = s_.alpha_free[0] != 0;
    const double eta = eta_of(th, 0, x) + offset_of(i, 0), E = std::exp(eta);
    // sums over j of c_j times: h, h_s (= h_eta), h_ss, h_sa, h_a, h_aa, and the z-weighted versions
    double S0 = 0.0, Ss = 0.0, Sss = 0.0, Ssa = 0.0, Sa = 0.0, Saa = 0.0;
    std::vector<double>&Gz = wk.Gz, &Hzz = wk.Hzz, &Zss = wk.Zss, &Zsa = wk.Zsa;
    Gz.assign(nb, 0.0); Zss.assign(nb, 0.0); Zsa.assign(nb, 0.0); Hzz.assign(nb * nb, 0.0);
    if (ph_) {
      const std::size_t L = 1 + nb + nb * nb;
      const double* su = &ssuf_[(g * (m + 1) + f) * L];
      const double c = -E / den;
      S0 = Ss = Sss = c * su[0];
      for (std::size_t k = 0; k < nb; ++k) { Gz[k] = Zss[k] = c * su[1 + k]; for (std::size_t l = 0; l < nb; ++l) Hzz[k * nb + l] = c * su[1 + nb + k * nb + l]; }
    } else {
      const double a = alpha_of(th, 0);
      for (std::size_t j = f; j < m; ++j) {
        const double w = E * std::exp(sv_[j]), v = a * w;
        if (!(v > -1.0) || !std::isfinite(v)) return false;
        double hd[6];
        h_derivs(w, a, hd);                                // h, hw, hww, ha, haw, haa
        const double c = -mu(i, j) / den;
        const double hs = hd[1] * w, hss = hd[2] * w * w + hd[1] * w, hsa = hd[4] * w;
        S0 += c * hd[0]; Ss += c * hs; Sss += c * hss; Ssa += c * hsa; Sa += c * hd[3]; Saa += c * hd[5];
        const double* z = &zc_[j * nb];
        for (std::size_t k = 0; k < nb; ++k) {
          Gz[k] += c * hs * z[k]; Zss[k] += c * hss * z[k]; Zsa[k] += c * hsa * z[k];
          if (need_hess) for (std::size_t l = 0; l <= k; ++l) Hzz[k * nb + l] += c * hss * z[k] * z[l];
        }
      }
    }
    if (!std::isfinite(S0)) return false;
    out.ll += S0;
    const std::size_t ia = o + nb, b0 = o + nb + (af ? 1 : 0), p = s_.p;
    for (std::size_t k = 0; k < nb; ++k) out.g[o + k] += Gz[k];
    if (af) out.g[ia] += Sa;
    for (std::size_t r = 0; r < p; ++r) out.g[b0 + r] += Ss * x[r];
    if (!need_hess) return true;
    for (std::size_t k = 0; k < nb; ++k) for (std::size_t l = 0; l <= k; ++l) out.H(o + k, o + l) += Hzz[k * nb + l];
    if (af) {
      for (std::size_t k = 0; k < nb; ++k) out.H(ia, o + k) += Zsa[k];
      out.H(ia, ia) += Saa;
    }
    for (std::size_t r = 0; r < p; ++r) {
      for (std::size_t k = 0; k < nb; ++k) out.H(b0 + r, o + k) += Zss[k] * x[r];
      if (af) out.H(b0 + r, ia) += Ssa * x[r];
      for (std::size_t q = 0; q <= r; ++q) out.H(b0 + r, b0 + q) += Sss * x[r] * x[q];
    }
    return true;
  }

  // h(w, alpha) = log1p(alpha w) / alpha and its derivatives: d = (h, h_w, h_ww, h_a, h_wa, h_aa).
  // A series in v = alpha w is used for |v| < 0.05 (13 terms; truncation below 1e-18).
  static void h_derivs(double w, double a, double* d) {
    static const struct Series {
      double h[13], a[13], aa[13];
      Series() {
        for (int k = 0; k < 13; ++k) {
          const double sg = (k % 2 == 0) ? 1.0 : -1.0;
          h[k] = sg / (k + 1.0); a[k] = -sg * (k + 1.0) / (k + 2.0); aa[k] = sg * (k + 1.0) * (k + 2.0) / (k + 3.0);
        }
      }
    } ser;
    const double v = a * w, iop = 1.0 / (1.0 + v);
    if (std::fabs(v) < 0.05) {
      double sh = ser.h[12], sa = ser.a[12], saa = ser.aa[12];
      for (int k = 11; k >= 0; --k) { sh = sh * v + ser.h[k]; sa = sa * v + ser.a[k]; saa = saa * v + ser.aa[k]; }
      d[0] = w * sh; d[3] = w * w * sa; d[5] = w * w * w * saa;
    } else {
      const double l = std::log1p(v), gg = v * iop - l, ia = 1.0 / a;
      d[0] = l * ia; d[3] = gg * ia * ia; d[5] = (-(v * v) * iop * iop - 2.0 * gg) * ia * ia * ia;
    }
    d[1] = iop; d[2] = -a * iop * iop; d[4] = -w * iop * iop;
  }

  bool slow_ = false;
  mutable std::vector<double> zc_, dsc_, sv_, ssuf_;
  mutable std::vector<D2> U_, suf_;
  mutable std::vector<int> tab_at_;                         // row of tab_ of a subject, -1: none
  mutable std::vector<double> tab_;
  mutable std::vector<char> ok_;
  mutable bool ph_ = false;

  // The support c_j (union over the groups) and the masses mu_gj = W_g(c_j-) - W_g(c_j) of every group, the last value of W_g
  // at the largest observed time, and for each subject with a competing event the first support point >= T_i and W_g(T_i-)
  // (the sum of the masses from there on). See the constructor for W_g.
  void build_weights(const double* time, bool ent, int kind, int grid) {
    const std::size_t n = n_, NG = ng_;
    auto vw = [&](std::size_t i) { return w_ ? w_[i] : 1.0; };
    auto en = [&](std::size_t i) { return ent ? entry_[i] : 0.0; };
    std::vector<std::vector<std::size_t>> mem(NG);
    for (std::size_t i = 0; i < n; ++i) if (vw(i) > 0.0) mem[grp_[i]].push_back(i);
    std::vector<std::vector<double>> pt(NG), ms(NG);     // per mass group: jump points (sorted) and masses
    std::vector<double> Wend(NG, 0.0);
    seg_.assign(NG, {}); segend_.assign(NG, 0);
    for (std::size_t g = 0; g < NG; ++g) segend_[g] = g;
    // W_g is unknown after the last observation of the group: the mass that remains there is placed at that time (weight 0 later, as
    // fg_expand_ext and finegray_scan.hpp)
    auto close_group = [&](std::size_t g, double last) {
      if (!(last < tmax_) || !(std::fabs(Wend[g]) > 1e-14)) return;
      pt[g].push_back(last); ms[g].push_back(Wend[g]);
      Wend[g] = 0.0;
    };
    for (std::size_t g = 0; g < NG; ++g) {
      std::vector<std::size_t>& mb = mem[g];
      if (mb.empty()) continue;
      std::sort(mb.begin(), mb.end(), [time](std::size_t a, std::size_t b) { return time[a] < time[b]; });
      if (!ent) {
        // Kaplan-Meier estimate of the censoring distribution, failures before censorings at ties
        std::vector<double> suf(mb.size() + 1, 0.0);
        for (std::size_t a = mb.size(); a-- > 0;) suf[a] = suf[a + 1] + vw(mb[a]);
        double G = 1.0;
        for (std::size_t a = 0; a < mb.size();) {
          std::size_t b = a;
          double dc = 0.0, de = 0.0;
          while (b < mb.size() && time[mb[b]] == time[mb[a]]) { if (kind_[mb[b]] == 0) dc += vw(mb[b]); else de += vw(mb[b]); ++b; }
          if (dc > 0.0) {
            const double atrisk = suf[a] - de;
            const double Gn = G * (1.0 - dc / atrisk);
            pt[g].push_back(time[mb[a]]); ms[g].push_back(G - Gn);
            if (plain_) { kc_.push_back(time[mb[a]]); kR_.push_back(atrisk); kD_.push_back(dc); kG_.push_back(Gn); }
            G = Gn;
          }
          a = b;
        }
        Wend[g] = G;
        close_group(g, time[mb.back()]);
        continue;
      }
      // weighted counts over the members of the group (WCum, expand.hpp)
      std::vector<double> ke, kt, wv, kc, wc, kl, wl, kv, wvv;
      for (std::size_t i : mb) wv.push_back(vw(i));
      wv = grid_weights(wv);                              // exact sums and differences, as fg_expand_ext
      for (std::size_t c = 0; c < mb.size(); ++c) {
        const std::size_t i = mb[c];
        ke.push_back(en(i)); kt.push_back(time[i]);
        if (kind_[i] == 0) { kc.push_back(time[i]); wc.push_back(wv[c]); } else { kv.push_back(time[i]); wvv.push_back(wv[c]); }
        if (en(i) > 0.0) { kl.push_back(en(i)); wl.push_back(wv[c]); }
      }
      const WCum Wse(ke, wv), Wst(kt, wv), Wct(kc, wc), Wlt(kl, wl), Wev(kv, wvv);
      if (kind == 1) {                                    // geskus: W = G(t-) H(t)
        std::vector<double> ct = kc, lt = kl;
        std::sort(ct.begin(), ct.end()); ct.erase(std::unique(ct.begin(), ct.end()), ct.end());
        std::sort(lt.begin(), lt.end()); lt.erase(std::unique(lt.begin(), lt.end()), lt.end());
        std::vector<double> cumG(ct.size() + 1, 1.0);
        for (std::size_t k = 0; k < ct.size(); ++k) {
          const double Y = Wse.lt(ct[k]) - Wst.lt(ct[k]) - (Wev.le(ct[k]) - Wev.lt(ct[k]));
          const double d = Wct.le(ct[k]) - Wct.lt(ct[k]);
          cumG[k + 1] = Y > 0.0 ? cumG[k] * (1.0 - d / Y) : 0.0;
        }
        std::vector<double> Hrev(lt.size() + 1, 1.0);
        for (std::size_t k = lt.size(); k-- > 0;) {
          const double R = Wse.le(lt[k]) - Wst.le(lt[k]);
          const double e = Wlt.le(lt[k]) - Wlt.lt(lt[k]);
          Hrev[k] = (R > 0.0 ? 1.0 - e / R : 0.0) * Hrev[k + 1];
        }
        auto Wr = [&](double a) { return cumG[count_le(ct, a)] * Hrev[count_le(lt, a)]; };
        auto Wl = [&](double a) { return cumG[count_lt(ct, a)] * Hrev[count_lt(lt, a)]; };
        std::vector<double> J = ct;
        J.insert(J.end(), lt.begin(), lt.end());
        std::sort(J.begin(), J.end()); J.erase(std::unique(J.begin(), J.end()), J.end());
        for (double c : J) {
          const double l = Wl(c), r = Wr(c), mu = l - r;
          if (std::fabs(mu) > 1e-14 * std::fmax(std::fabs(l), std::fabs(r))) { pt[g].push_back(c); ms[g].push_back(mu); }
        }
        Wend[g] = J.empty() ? Hrev[0] : Wr(J.back());
        close_group(g, time[mb.back()]);
      } else {                                            // zhang: W = b(t) / S(t-)
        std::vector<double> J = kt;
        J.insert(J.end(), kl.begin(), kl.end());
        std::sort(J.begin(), J.end()); J.erase(std::unique(J.begin(), J.end()), J.end());
        // An all-cause risk set that empties at u (everyone at risk has an event there, later subjects enter afterwards) makes the
        // factor of S at u zero: the weight of a subject with T_i <= u is 0 after u, and the ratio S(T_i-) / S(t-) of a subject
        // with T_i > u uses the factors after u only (as fg_expand_ext). Each stretch between such points has its own masses (a
        // further mass group, seg_ maps T_i to it).
        double S = 1.0;                                   // S just before the current point (product since the last restart)
        std::size_t cur = g;
        for (double u : J) {
          const double bl = Wse.lt(u) - Wst.lt(u);        // b(u)   = sum v I(e < u <= X)
          const double br = Wse.le(u) - Wst.le(u);        // b(u+)  = sum v I(e <= u < X)
          double Sr = S;
          bool zero = false;
          const double dA = Wev.le(u) - Wev.lt(u);
          if (dA > 0.0) { const double q = bl > 0.0 ? 1.0 - dA / bl : 0.0; if (q > 0.0) Sr = S * q; else zero = true; }
          const double l = S > 0.0 ? bl / S : 0.0;
          const double r = zero ? 0.0 : br / Sr;
          const double mu = l - r;
          if (std::fabs(mu) > 1e-12 * std::fmax(std::fabs(l), std::fabs(r))) { pt[cur].push_back(u); ms[cur].push_back(mu); }
          if (zero) {
            seg_[g].push_back({u, cur});
            cur = pt.size(); pt.emplace_back(); ms.emplace_back(); Wend.push_back(0.0);
            S = 1.0;
            continue;
          }
          S = Sr;
        }
        segend_[g] = cur;
        Wend[cur] = 0.0;                                  // nobody at risk after the last time of the group
      }
    }
    // mass groups: the censoring groups, then the further stretches of the "zhang" weights; subject i -> its mass group
    cg_ = grp_;
    ncg_ = NG;
    for (std::size_t i = 0; i < n; ++i) grp_[i] = mass_group(cg_[i], time[i]);
    ng_ = pt.size();
    const std::size_t NGm = ng_;
    // union of the support points; masses of every group on it
    std::vector<double> ct;
    for (std::size_t g = 0; g < NGm; ++g) ct.insert(ct.end(), pt[g].begin(), pt[g].end());
    std::sort(ct.begin(), ct.end()); ct.erase(std::unique(ct.begin(), ct.end()), ct.end());
    std::size_t m = ct.size();
    std::vector<double> mass(NGm * m, 0.0);
    for (std::size_t g = 0; g < NGm; ++g)
      for (std::size_t q = 0; q < pt[g].size(); ++q)
        mass[g * m + static_cast<std::size_t>(std::lower_bound(ct.begin(), ct.end(), pt[g][q]) - ct.begin())] += ms[g][q];
    if (grid > 0 && m > static_cast<std::size_t>(grid)) {
      std::vector<double> gt, gm;
      const std::size_t gg = static_cast<std::size_t>(grid);
      std::vector<std::vector<double>> part(NGm);
      for (std::size_t q = 0; q < gg; ++q) {
        const std::size_t lo = q * m / gg, hi = (q + 1) * m / gg;
        double w = 0.0, tw = 0.0;
        std::vector<double> sg(NGm, 0.0);
        for (std::size_t j = lo; j < hi; ++j)
          for (std::size_t g = 0; g < NGm; ++g) {
            const double a = mass[g * m + j];
            w += std::fabs(a); tw += std::fabs(a) * ct[j]; sg[g] += a;
          }
        if (w > 0.0) { gt.push_back(tw / w); for (std::size_t g = 0; g < NGm; ++g) part[g].push_back(sg[g]); }
      }
      ct.swap(gt);
      m = ct.size();
      mass.assign(NGm * m, 0.0);
      for (std::size_t g = 0; g < NGm; ++g) for (std::size_t j = 0; j < m; ++j) mass[g * m + j] = part[g][j];
    }
    bool tail = false;
    for (std::size_t g = 0; g < NGm; ++g) if (std::fabs(Wend[g]) > 1e-14) tail = true;
    tail_ = tail;
    if (tail) {                                           // mass beyond the last jump, at the largest observed time
      std::vector<double> m2(NGm * (m + 1), 0.0);
      for (std::size_t g = 0; g < NGm; ++g) {
        for (std::size_t j = 0; j < m; ++j) m2[g * (m + 1) + j] = mass[g * m + j];
        if (std::fabs(Wend[g]) > 1e-14) m2[g * (m + 1) + m] = Wend[g];
      }
      ct.push_back(tmax_); ++m;
      mass.swap(m2);
    }
    grid_ = grid > 0 && (plain_ ? m - (tail ? 1 : 0) != kc_.size() : true);
    ct_ = ct; mass_ = mass;
    std::vector<double> suffix(NGm * (m + 1), 0.0);
    for (std::size_t g = 0; g < NGm; ++g)
      for (std::size_t j = m; j-- > 0;) suffix[g * (m + 1) + j] = suffix[g * (m + 1) + j + 1] + mass_[g * m + j];
    for (std::size_t i = 0; i < n; ++i) {
      if (kind_[i] != 2 || !(vw(i) > 0.0)) continue;
      first_[i] = static_cast<std::size_t>(std::lower_bound(ct_.begin(), ct_.end(), time[i]) - ct_.begin());
      denom_[i] = suffix[grp_[i] * (m + 1) + first_[i]];
    }
  }
  double mass_of(std::size_t g, std::size_t j) const { return mass_[g * ct_.size() + j]; }
  // mass group of a subject of censoring group g with time t: the stretch of the "zhang" weights that contains t
  std::size_t mass_group(std::size_t g, double t) const {
    for (const auto& b : seg_[g]) if (t <= b.first) return b.second;
    return segend_[g];
  }
  // mass of support point j for the competing subject i, divided by W(T_i-) / denom_[i]
  double mu(std::size_t i, std::size_t j) const {
    if (!cox_) return mass_of(grp_[i], j);
    if (cached_) return cache_[coff_[i] + j - first_[i]];
    return cox_mass(i, j);
  }
  // G_i(c_j-) / G_i(T_i-) - G_i(c_j) / G_i(T_i-), G_i(t) = exp{-r_i Lambda_g(t)} (the last point: G_i(c_j-) / G_i(T_i-))
  double cox_mass(std::size_t i, std::size_t j) const {
    const std::size_t m = ct_.size(), g = grp_[i];
    const double r = crisk_[i], prev = j == 0 ? 0.0 : Lc_[g * m + j - 1], cur = Lc_[g * m + j];
    const double sv = std::exp(-r * (prev - LT_[i]));
    return std::isinf(cur) ? sv : -sv * std::expm1(-r * (cur - prev));
  }
  // Support for the Cox weights: the union of the Breslow jump times of the groups (coarsened to at most `grid` points by
  // consecutive blocks, each placed at the mean of its points weighted by the baseline masses of the groups, ADR-028 Q5), then the
  // largest observed time, where the remaining mass G_i(last jump) / G_i(T_i-) is placed (Lambda = infinity there).
  void build_cox_weights(const double* time, const SubdistCox& cx, int grid) {
    const std::size_t n = n_, NG = ng_;
    std::vector<double> J;
    for (std::size_t g = 0; g < NG; ++g) J.insert(J.end(), cx.jumps[g].begin(), cx.jumps[g].end());
    std::sort(J.begin(), J.end()); J.erase(std::unique(J.begin(), J.end()), J.end());
    std::size_t m = J.size();
    std::vector<double> L(NG * m, 0.0);
    for (std::size_t g = 0; g < NG; ++g) {
      std::size_t k = 0;
      for (std::size_t j = 0; j < m; ++j) {
        while (k < cx.jumps[g].size() && cx.jumps[g][k] <= J[j]) ++k;
        L[g * m + j] = cx.cumhaz[g][k];
      }
    }
    if (grid > 0 && m > static_cast<std::size_t>(grid)) {
      const std::size_t gg = static_cast<std::size_t>(grid);
      std::vector<double> gt, gl;
      std::vector<std::size_t> ends;
      for (std::size_t q = 0; q < gg; ++q) {
        const std::size_t lo = q * m / gg, hi = (q + 1) * m / gg;
        double w = 0.0, tw = 0.0;
        for (std::size_t j = lo; j < hi; ++j)
          for (std::size_t g = 0; g < NG; ++g) {
            const double a = std::exp(-(j == 0 ? 0.0 : L[g * m + j - 1])) - std::exp(-L[g * m + j]);
            w += a; tw += a * J[j];
          }
        if (w > 0.0) { gt.push_back(tw / w); ends.push_back(hi - 1); }
      }
      gl.assign(NG * gt.size(), 0.0);
      for (std::size_t g = 0; g < NG; ++g) for (std::size_t q = 0; q < gt.size(); ++q) gl[g * gt.size() + q] = L[g * m + ends[q]];
      J.swap(gt); L.swap(gl); m = J.size();
      grid_ = true;
    }
    // a group whose last observation is before the largest time ends there: Lambda = infinity from that point on (its remaining mass)
    std::vector<double> last(NG, 0.0);
    for (std::size_t i = 0; i < n; ++i) if (vw_of(i) > 0.0) last[grp_[i]] = std::fmax(last[grp_[i]], time[i]);
    for (std::size_t g = 0; g < NG; ++g) {
      if (!(last[g] < tmax_)) continue;
      const std::size_t at = static_cast<std::size_t>(std::lower_bound(J.begin(), J.end(), last[g]) - J.begin());
      if (at == m || J[at] != last[g]) {
        std::vector<double> gl(NG * (m + 1));
        for (std::size_t h = 0; h < NG; ++h)
          for (std::size_t j = 0; j <= m; ++j) gl[h * (m + 1) + j] = j < at ? L[h * m + j] : (j > at ? L[h * m + j - 1] : (at ? L[h * m + at - 1] : 0.0));
        J.insert(J.begin() + static_cast<std::ptrdiff_t>(at), last[g]);
        L.swap(gl); ++m;
      }
      for (std::size_t j = at; j < m; ++j) L[g * m + j] = std::numeric_limits<double>::infinity();
    }
    J.push_back(tmax_);
    tail_ = true;
    std::vector<double> L2(NG * (m + 1), std::numeric_limits<double>::infinity());
    for (std::size_t g = 0; g < NG; ++g) for (std::size_t j = 0; j < m; ++j) L2[g * (m + 1) + j] = L[g * m + j];
    ++m;
    ct_ = J; Lc_ = L2; mass_.assign(NG * m, 0.0);
    crisk_ = cx.risk;
    LT_.assign(n, 0.0); coff_.assign(n, 0);
    std::size_t tot = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (kind_[i] != 2 || !(vw_of(i) > 0.0)) continue;
      first_[i] = static_cast<std::size_t>(std::lower_bound(ct_.begin(), ct_.end(), time[i]) - ct_.begin());
      LT_[i] = first_[i] == 0 ? 0.0 : Lc_[grp_[i] * m + first_[i] - 1];
      denom_[i] = 1.0;                                    // the masses are already divided by G_i(T_i-)
      coff_[i] = tot; tot += m - first_[i];
    }
    cached_ = tot <= kCacheMax;
    if (cached_) {
      cache_.assign(tot, 0.0);
      for (std::size_t i = 0; i < n; ++i)
        if (kind_[i] == 2 && vw_of(i) > 0.0)
          for (std::size_t j = first_[i]; j < m; ++j) cache_[coff_[i] + j - first_[i]] = cox_mass(i, j);
    }
  }
  static constexpr std::size_t kCacheMax = 12000000;     // doubles (96 MB), as fg_cens_cox.hpp
  double vw_of(std::size_t i) const { return w_ ? w_[i] : 1.0; }

  std::vector<int> kind_;                 // 0 censored, 1 cause of interest, 2 competing event
  std::vector<std::size_t> first_;        // competing events: first support point >= T_i
  std::vector<double> denom_;             // competing events: W_g(T_i-)
  std::vector<std::size_t> grp_;          // mass group of each subject (its censoring group, or a stretch of it: build_weights)
  std::size_t ng_ = 1;                    // number of mass groups
  std::vector<std::size_t> cg_;           // censoring group of each subject
  std::size_t ncg_ = 1;                   // number of censoring groups
  std::vector<std::vector<std::pair<double, std::size_t>>> seg_;   // per censoring group: points where the risk set empties, mass group before
  std::vector<std::size_t> segend_;       // per censoring group: mass group of the last stretch
  bool vslow_ = false;                    // V given: the baseline depends on the subject (pairwise evaluation)
  bool plain_ = true;                     // no entry, case weights or groups: Kaplan-Meier G as before ADR-028
  std::vector<double> ct_, mass_;         // support and masses (group by group, ng_ x ct_.size()) of the weights
  std::vector<double> kc_, kR_, kD_, kG_; // exact Kaplan-Meier of censoring: times, at risk, censored, G after
  bool grid_ = false;                     // the support was coarsened
  bool cox_ = false;                      // Cox models for censoring (and entry): masses per subject (mu, cox_mass)
  bool cached_ = false;                   // the masses of the competing subjects are stored in cache_
  std::vector<double> wa_;                // case weights times 1 / H(Y_i | z_i) (Cox entry model)
  std::vector<double> Lc_, crisk_, LT_;   // Lambda_g at the support (ng_ x ct_.size()), r_i, Lambda_g(T_i-)
  std::vector<std::size_t> coff_;         // start of the masses of subject i in cache_
  std::vector<double> cache_;
  bool ent_ = false;                      // entry with Kaplan-Meier type weights
  int ekind_ = 0;                         // entry weights: 0 "zhang", 1 "geskus"
  bool tail_ = false;                     // the last support point carries the remaining mass (largest observed time)
  SubdistCox cxd_;                        // the Cox models (cox_)
  std::vector<double> vorig_;             // case weights without the factor 1 / H(Y_i | z_i) (cox_)
};

struct SubdistFit {
  FitResult fit;                          // fit.var = sandwich variance
  Mat var_model;                          // inverse of the information of the weighted likelihood
};

// cause01: 1 = cause of interest, 2 = competing event, 0 = censored (used for the start values).
// sandwich = false: fit.var keeps the inverse information (the caller forms its own sandwich, e.g. over clusters)
inline SubdistFit subdist_fit(const SubdistCIFModel& m, std::size_t n, const double* time, const int* cause12,
                              const std::vector<double>* init, int max_iter, double tol, bool sandwich = true) {
  const DirectSpec& s = m.spec();
  const std::size_t P = s.nparam();
  std::vector<double> th;
  if (init) th = *init;
  else {                                  // block of cause 1 of the joint start values
    DirectSpec s2 = s;
    s2.K = 2;
    s2.alpha_free.assign(2, s.alpha_free[0]); s2.alpha_value.assign(2, s.alpha_value[0]);
    s2.baseline.assign(2, s.baseline[0]); s2.knots.assign(2, s.knots[0]);
    s2.nv = 0; s2.vuse.clear();                         // zeta (V) starts at 0, after the block of cause 1
    const std::vector<double> th2 = direct_start(n, time, cause12, s2);
    th.assign(th2.begin(), th2.begin() + static_cast<std::ptrdiff_t>(s2.block(0)));
    th.resize(P, 0.0);
  }
  SubdistFit out;
  out.fit = staged_fit(m, th, direct_roles(s), init != nullptr, false, max_iter, tol,
                       [&s](std::vector<double>& v) { v[base_level_index(s.baseline[0])] -= 0.5; });
  out.var_model = out.fit.var;
  if (sandwich && out.fit.var.n == P) {
    Mat M;
    if (m.meat(out.fit.beta, M)) {
      Mat V(P);
      const Mat& A = out.var_model;
      std::vector<double> AM(P * P, 0.0);
      for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b) { double v = 0.0; for (std::size_t c = 0; c < P; ++c) v += A(a, c) * M(c, b); AM[a * P + b] = v; }
      for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < P; ++b) { double v = 0.0; for (std::size_t c = 0; c < P; ++c) v += AM[a * P + c] * A(c, b); V(a, b) = v; }
      out.fit.var = V;
    }
  }
  return out;
}

}  // namespace survcore
