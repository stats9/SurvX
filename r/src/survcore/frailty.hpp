// survcore: shared gamma frailty models (clustered survival data).
//
// Subjects j in cluster c share an unobserved frailty z_c ~ Gamma(mean 1, variance theta) that
// multiplies their hazards: h_j(t | z_c) = z_c h_0(t) exp(x_j' beta). Integrating z_c out gives the
// marginal likelihood of cluster c (Clayton 1978; Klein 1992, Biometrics 48:795-806):
//   L_c = prod_j h_j(t_j)^{d_j} * prod_{m=0}^{D_c-1} (1 + m theta) * (1 + theta Lambda_c)^{-(1/theta + D_c)},
// with D_c = sum_j d_j and Lambda_c = sum_j H_0(t_j) exp(x_j' beta). The posterior of z_c is
// Gamma(shape 1/theta + D_c, rate 1/theta + Lambda_c) (empirical Bayes frailty).
//
// Writing G_c(Lambda, theta) = sum_m log(1 + m theta) - (1/theta + D_c) log(1 + theta Lambda), its
// derivatives are closed form (below); theta enters as phi = log theta. Two baselines:
//  * parametric (ParFrailtyModel): any family of parametric.hpp; full Newton with exact derivatives;
//  * semi-parametric (cox_frailty_fit): Breslow baseline with jumps h_k at the distinct event times,
//    profiled out by the EM fixed point h_k = d_k / sum_{t_j >= t_k} E[z_c] exp(x_j' beta)
//    (Nielsen, Gill, Andersen & Sorensen 1992, Scand J Statist 19:25-43; Klein 1992); the profile
//    log-likelihood in (beta, phi) has the exact gradient of the full likelihood at the profiled
//    baseline (envelope theorem) and is maximised by Newton with the Hessian from central
//    differences of that gradient; its inverse is the variance (profile likelihood, Murphy & van der
//    Vaart 2000, JASA 95:449-465), which accounts for the estimation of theta.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "linalg.hpp"
#include "newton.hpp"
#include "parametric.hpp"

namespace survcore {

// derivatives of G_c with respect to Lambda and phi = log theta
struct FrailtyG {
  double G = 0, GL = 0, GLL = 0, Gp = 0, Gpp = 0, GLp = 0;
};

// g(x) = log(1 + x)/x^2 - 1/(x (1 + x)) and its derivative; below 0.05, where the closed forms lose digits by cancellation,
// by the series sum_k (-x)^k (k + 1)/(k + 2) (the difference of the series of log(1 + x) and of 1/(1 + x))
inline void frailty_gfun(double x, double& g, double& dg) {
  if (x < 0.05) {
    g = 0.0; dg = 0.0;
    for (int k = 15; k >= 0; --k) {
      const double c = (k % 2 ? -1.0 : 1.0) * (k + 1.0) / (k + 2.0);
      g = g * x + c;
      if (k > 0) dg = dg * x + k * c;
    }
  } else {
    const double l = std::log1p(x);
    g = l / (x * x) - 1.0 / (x * (1.0 + x));
    dg = 1.0 / ((1.0 + x) * x * x) - 2.0 * l / (x * x * x) + (1.0 + 2.0 * x) / (x * x * (1.0 + x) * (1.0 + x));
  }
}

// D is the (weighted) number of events of the cluster. For a whole number the products are summed; for another value (a case weight that is
// not a whole number: extension, project rule 10(c)) the same expressions are written with the gamma function,
// prod_{m<D} (1 + m theta) = theta^D Gamma(1/theta + D) / Gamma(1/theta), and its derivatives with digamma and trigamma.
// Near theta = 0 these are small differences of large numbers. There, with k = floor(D) and f = D - k, the product is
// prod_{m<k} {1 + (f + m) theta} times theta^f Gamma(1/theta + f) / Gamma(1/theta), and the logarithm of the last factor is
// sum_n (-1)^(n+1) {B_{n+1}(f) - B_{n+1}} theta^n / {n (n + 1)}, B the Bernoulli polynomials and numbers (NIST DLMF, eqs. 5.11.8, 24.2.5).
inline void frailty_gamma_ratio(double f, double theta, double& s0, double& s1, double& s2) {   // adds log, d/dtheta and -d2/dtheta2
  static const double B[15] = {1.0, -0.5, 1.0 / 6.0, 0.0, -1.0 / 30.0, 0.0, 1.0 / 42.0, 0.0, -1.0 / 30.0, 0.0, 5.0 / 66.0, 0.0, -691.0 / 2730.0, 0.0, 7.0 / 6.0};
  double pw = 1.0;                                          // theta^(n - 1)
  for (int n = 1; n <= 13; ++n) {
    double diff = 0.0, binom = 1.0;                         // sum_{j <= n} C(n + 1, j) B_j f^(n + 1 - j), by Horner's rule
    for (int j = 0; j <= n; ++j) { diff = (diff + binom * B[j]) * f; binom *= (n + 1.0 - j) / (j + 1.0); }
    const double c = (n % 2 ? 1.0 : -1.0) * diff / (n * (n + 1.0));
    s0 += c * pw * theta;
    s1 += c * n * pw;
    if (n > 1) s2 -= c * n * (n - 1.0) * pw / theta;
    pw *= theta;
  }
}

inline FrailtyG frailty_G(double Lambda, double D, double theta) {
  FrailtyG r;
  const double x = theta * Lambda, opx = 1.0 + x;
  double s1 = 0, s2 = 0, s0 = 0;
  if (D == std::floor(D) && D < 1e6) {
    for (int m = 1; m < static_cast<int>(D); ++m) { const double a = 1.0 + m * theta; s0 += std::log(a); s1 += m / a; s2 += static_cast<double>(m) * m / (a * a); }
  } else if (theta < 0.05 && D < 1e6) {
    const double k = std::floor(D), f = D - k;
    for (int j = 0; j < static_cast<int>(k); ++j) { const double m = f + j, a = 1.0 + m * theta; s0 += std::log1p(m * theta); s1 += m / a; s2 += m * m / (a * a); }
    frailty_gamma_ratio(f, theta, s0, s1, s2);
  } else {
    const double a = 1.0 / theta + D, b = 1.0 / theta, dpsi = sx_digamma(a) - sx_digamma(b), dtri = sx_trigamma(a) - sx_trigamma(b);
    s0 = D * std::log(theta) + lgamma_mt(a) - lgamma_mt(b);
    s1 = D / theta - dpsi / (theta * theta);
    s2 = D / (theta * theta) - 2.0 * dpsi / (theta * theta * theta) - dtri / (theta * theta * theta * theta);
  }
  r.G = s0 - (1.0 / theta + D) * std::log1p(x);
  r.GL = -(1.0 + theta * D) / opx;
  r.GLL = theta * (1.0 + theta * D) / (opx * opx);
  double g, dg;
  frailty_gfun(x, g, dg);
  const double Gt = s1 + Lambda * Lambda * g - D * Lambda / opx;
  const double Gtt = -s2 + Lambda * Lambda * Lambda * dg + D * Lambda * Lambda / (opx * opx);
  const double GLt = -(D - Lambda) / (opx * opx);
  r.Gp = theta * Gt;
  r.Gpp = theta * theta * Gtt + theta * Gt;
  r.GLp = theta * GLt;
  return r;
}

// ------------------------------------------------------------------------------------------------
// parametric baseline; parameters (b0, b, shape, zeta, phi): the parameters of the family, the coefficients zeta of the
// covariates V of the shape parameters (layout of ParData, parametric.hpp), and phi = log theta last; cluster: 0-based ids,
// C clusters. Modifiers (docs/PARAM_DIRECT_SIGNATURES.md, sec. 3, sc_par_frailty2):
//  * offset: added to u = b0 + x'b of the subject (ADR-026);
//  * V, vuse: shape parameter j of subject i is s_j + sum_c vuse[j, c] V[i, c] zeta_jc (strata, flexsurv `anc`);
//  * case weights w_i: the subject enters Lambda_c with w_i H_i(t_i), D_c with w_i d_i and the product of hazards with
//    h_i(t_i)^{w_i d_i}. For a whole-number weight this is the likelihood of w_i copies of the subject in its cluster (the copies
//    share the frailty); for other weights frailty_G uses its gamma-function form. Extension of the likelihood of Klein (1992)
//    to case weights (project rule 10(c)), as the row weights of sc_cox_frailty_ext; checked by replicated rows.
// ------------------------------------------------------------------------------------------------
struct ParFrailtyModel {
  ParSpec sp;
  ParData dat;
  const int* cluster = nullptr;
  int C = 0;
  int nfam() const { return sp.npar() + dat.nzeta(sp.nshape()); }   // parameters before phi
  // shape parameters of subject i (zeta applied) and its u, offset included
  const double* subject(int i, const std::vector<double>& th, double* shi, double& u) const {
    const int p = sp.p, ns = sp.nshape();
    const double* sh = th.data() + 1 + p;
    u = par_u(sp, dat.X + static_cast<std::size_t>(i) * p, th);
    if (dat.offset) u += dat.offset[i];
    if (!dat.vuse || dat.nv <= 0) return sh;
    int k = sp.npar();
    for (int j = 0; j < ns; ++j) {
      shi[j] = sh[j];
      for (int c = 0; c < dat.nv; ++c)
        if (dat.vuse[j * dat.nv + c]) shi[j] += dat.V[static_cast<std::size_t>(i) * dat.nv + c] * th[k++];
    }
    return shi;
  }
  void eval(const std::vector<double>& th, Eval& ev, bool hess) const {
    const int P0 = nfam(), P = P0 + 1, PF = sp.npar(), p = sp.p, ns = sp.nshape(), q = 1 + ns;
    const double phi = th[P0], theta = std::exp(phi);
    ev.ll = 0.0; ev.g.assign(P, 0.0);
    if (hess) ev.H = Mat(P);
    std::vector<double> Lam(C, 0.0), gL(static_cast<std::size_t>(C) * P0, 0.0), HL;
    std::vector<double> D(C, 0.0);
    if (hess) HL.assign(static_cast<std::size_t>(C) * P0 * P0, 0.0);
    std::vector<double> x(p + 1), g0(q), H0(q * q), g1(q), H1(q * q), gg(P0), hh(static_cast<std::size_t>(P0) * P0), shi(ns + 1);
    std::vector<int> zj, zc;                        // shape and column of every zeta parameter
    if (P0 > PF) for (int j = 0; j < ns; ++j) for (int c = 0; c < dat.nv; ++c) if (dat.vuse[j * dat.nv + c]) { zj.push_back(j); zc.push_back(c); }
    const double* vr = nullptr;
    double l0, l1;
    auto to_global = [&](const std::vector<double>& gl, const std::vector<double>& Hl, double sign) {
      std::fill(gg.begin(), gg.end(), 0.0);
      for (int a = 0; a <= p; ++a) gg[a] = sign * gl[0] * x[a];
      for (int c = 1; c < q; ++c) gg[p + c] = sign * gl[c];
      // chain rule for zeta_k: d shape_j / d zeta_k = V[i, c_k] when j = j_k
      for (std::size_t k = 0; k < zj.size(); ++k) gg[PF + k] = sign * gl[1 + zj[k]] * vr[zc[k]];
      if (!hess) return;
      std::fill(hh.begin(), hh.end(), 0.0);
      for (int a = 0; a <= p; ++a) {
        for (int b = 0; b <= p; ++b) hh[a * P0 + b] = sign * Hl[0] * x[a] * x[b];
        for (int c = 1; c < q; ++c) { hh[(p + c) * P0 + a] = sign * Hl[c] * x[a]; hh[a * P0 + p + c] = hh[(p + c) * P0 + a]; }
      }
      for (int c = 1; c < q; ++c) for (int e = 1; e < q; ++e) hh[(p + c) * P0 + p + e] = sign * Hl[c * q + e];
      for (std::size_t k = 0; k < zj.size(); ++k) {
        const int a = 1 + zj[k], r = PF + static_cast<int>(k);
        const double v = vr[zc[k]];
        for (int b = 0; b <= p; ++b) { hh[r * P0 + b] = sign * Hl[a * q] * v * x[b]; hh[b * P0 + r] = hh[r * P0 + b]; }
        for (int e = 1; e < q; ++e) { hh[r * P0 + p + e] = sign * Hl[a * q + e] * v; hh[(p + e) * P0 + r] = hh[r * P0 + p + e]; }
        for (std::size_t k2 = 0; k2 < zj.size(); ++k2) hh[r * P0 + PF + static_cast<int>(k2)] = sign * Hl[a * q + 1 + zj[k2]] * v * vr[zc[k2]];
      }
    };
    for (int i = 0; i < dat.n; ++i) {
      const double w = dat.weights ? dat.weights[i] : 1.0;
      if (w == 0.0) continue;
      const double* xr = dat.X + static_cast<std::size_t>(i) * p;
      x[0] = 1.0; for (int j = 0; j < p; ++j) x[j + 1] = xr[j];
      if (!zj.empty()) vr = dat.V + static_cast<std::size_t>(i) * dat.nv;
      double u;
      const double* sh = subject(i, th, shi.data(), u);
      const int c = cluster[i];
      // H_i = -log S(t_i): from the contribution without an event
      par_local_all(sp, 0.0, dat.time[i], 0, u, sh, l0, g0.data(), H0.data());
      if (!std::isfinite(l0)) { ev.ll = -INFINITY; return; }
      if (dat.weights) {
        Lam[c] += w * -l0;
        for (int k = 0; k < q; ++k) g0[k] *= w;
        for (int k = 0; k < q * q; ++k) H0[k] *= w;
      } else {
        Lam[c] += -l0;
      }
      to_global(g0, H0, -1.0);
      for (int a = 0; a < P0; ++a) gL[static_cast<std::size_t>(c) * P0 + a] += gg[a];
      if (hess) for (int a = 0; a < P0 * P0; ++a) HL[static_cast<std::size_t>(c) * P0 * P0 + a] += hh[a];
      if (dat.status[i]) {
        // log h_i = l1 - l0 (unweighted l0 again: g0, H0 may carry the weight)
        par_local_all(sp, 0.0, dat.time[i], 1, u, sh, l1, g1.data(), H1.data());
        if (!std::isfinite(l1)) { ev.ll = -INFINITY; return; }
        if (dat.weights) {
          D[c] += w;
          ev.ll += w * (l1 - l0);
          for (int k = 0; k < q; ++k) g1[k] = w * g1[k] - g0[k];
          for (int k = 0; k < q * q; ++k) H1[k] = w * H1[k] - H0[k];
        } else {
          D[c] += 1.0;
          ev.ll += l1 - l0;
          for (int k = 0; k < q; ++k) g1[k] -= g0[k];
          for (int k = 0; k < q * q; ++k) H1[k] -= H0[k];
        }
        to_global(g1, H1, 1.0);
        for (int a = 0; a < P0; ++a) ev.g[a] += gg[a];
        if (hess) for (int a = 0; a < P0; ++a) for (int b = 0; b <= a; ++b) ev.H(a, b) -= hh[a * P0 + b];
      }
    }
    for (int c = 0; c < C; ++c) {
      const FrailtyG f = frailty_G(Lam[c], D[c], theta);
      if (!std::isfinite(f.G)) { ev.ll = -INFINITY; return; }
      ev.ll += f.G;
      const double* gc = &gL[static_cast<std::size_t>(c) * P0];
      for (int a = 0; a < P0; ++a) ev.g[a] += f.GL * gc[a];
      ev.g[P0] += f.Gp;
      if (hess) {
        const double* Hc = &HL[static_cast<std::size_t>(c) * P0 * P0];
        for (int a = 0; a < P0; ++a) {
          for (int b = 0; b <= a; ++b) ev.H(a, b) -= f.GLL * gc[a] * gc[b] + f.GL * Hc[a * P0 + b];
          ev.H(P0, a) -= f.GLp * gc[a];
        }
        ev.H(P0, P0) -= f.Gpp;
      }
    }
    if (!std::isfinite(ev.ll)) ev.ll = -INFINITY;
    if (hess) for (int a = 0; a < P; ++a) for (int b = a + 1; b < P; ++b) ev.H(a, b) = ev.H(b, a);
  }
  // posterior Gamma(shape, rate) of every cluster at th
  void posterior(const std::vector<double>& th, std::vector<double>& shape, std::vector<double>& rate) const {
    const int P0 = nfam(), ns = sp.nshape(), q = 1 + ns;
    const double theta = std::exp(th[P0]);
    std::vector<double> Lam(C, 0.0), g0(q), H0(q * q), shi(ns + 1), D(C, 0.0);
    double l0, u;
    for (int i = 0; i < dat.n; ++i) {
      const double w = dat.weights ? dat.weights[i] : 1.0;
      if (w == 0.0) continue;
      const double* sh = subject(i, th, shi.data(), u);
      par_local_all(sp, 0.0, dat.time[i], 0, u, sh, l0, g0.data(), H0.data());
      if (dat.weights) {
        Lam[cluster[i]] += w * -l0;
        D[cluster[i]] += dat.status[i] ? w : 0.0;
      } else {
        Lam[cluster[i]] += -l0;
        D[cluster[i]] += dat.status[i] ? 1 : 0;
      }
    }
    shape.resize(C); rate.resize(C);
    for (int c = 0; c < C; ++c) { shape[c] = 1.0 / theta + D[c]; rate[c] = 1.0 / theta + Lam[c]; }
  }
};

// ------------------------------------------------------------------------------------------------
// semi-parametric (Breslow) baseline
// ------------------------------------------------------------------------------------------------
struct CoxFrailtyData {
  int n = 0, p = 0, C = 0, K = 0;
  std::vector<double> time, X;             // sorted by time (ascending), X row-major
  std::vector<double> off;                 // known offset o_j of the linear predictor (ADR-011), sorted like X; empty: 0
  std::vector<int> status, cluster;
  std::vector<double> tk;                  // distinct event times
  std::vector<double> dk;                  // (weighted) events at each
  std::vector<int> idx;                    // number of distinct event times <= time_j
  std::vector<int> first;                  // first sorted row with time >= tk[k]
  std::vector<double> D;                   // (weighted) events per cluster
  // optional counting-process rows (start, time] and row weights (Fine-Gray expansion: Katsahian et al. 2006): sorted like time
  std::vector<double> start, wt;           // entry and weight of each row; empty: no entry / all weights 1
  std::vector<int> idxs;                   // number of distinct event times <= start_r
  std::vector<int> ord_s, firsts;          // rows by increasing start; per event time k the first position with start >= tk[k]
  // Fine-Gray without materialised rows (Katsahian et al. 2006; weights of Fine & Gray 1999): a subject with a competing event
  // T_i stays in the risk set at every later event time t_k with weight G(t_k-)/G(T_i-). invG[r] = 1/G(T_r-) for such a row
  // (0 otherwise), gk[k] = G(t_k-). The extra rows are never built: their contribution to the risk-set sums and to the
  // cluster sums is a prefix sum over the event times, so a fit costs O(n + K) per EM step instead of O(n K).
  std::vector<double> invG, gk;
};

// start (rows enter the risk set after start) and weight (case weight of the row in the risk sets and in the cluster sums;
// the weight of an event row is its number of repetitions in the cluster) may be null. Sources: Klein 1992 / Nielsen et al. 1992 as above; the weighted risk set of
// the subdistribution hazard with a random effect is Katsahian, Resche-Rigon, Chevret and Porcher (2006), Stat Med 25:4267-4278,
// eqs. (3), (6), (7), there with a normal random effect fitted by penalised partial likelihood; the gamma frailty here
// (extension of the EM fixed point to a weighted counting-process risk set, project rule 10(c): validated against the
// penalised partial likelihood of survival::coxph(frailty) and by Monte Carlo).
inline CoxFrailtyData cox_frailty_data(int n, int p, const double* time, const int* status, const double* X, const int* cluster, int C,
                                      const double* offset = nullptr, const double* start = nullptr, const double* weight = nullptr,
                                      const int* competing = nullptr) {
  CoxFrailtyData d;
  d.n = n; d.p = p; d.C = C;
  std::vector<int> o(n);
  for (int i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return time[a] < time[b]; });
  d.time.resize(n); d.status.resize(n); d.cluster.resize(n); d.X.resize(static_cast<std::size_t>(n) * p);
  if (offset) d.off.resize(n);
  if (start) d.start.resize(n);
  if (weight) d.wt.resize(n);
  for (int r = 0; r < n; ++r) {
    const int i = o[r];
    if (offset) d.off[r] = offset[i];
    if (start) d.start[r] = start[i];
    if (weight) d.wt[r] = weight[i];
    d.time[r] = time[i]; d.status[r] = status[i] ? 1 : 0; d.cluster[r] = cluster[i];
    for (int j = 0; j < p; ++j) d.X[static_cast<std::size_t>(r) * p + j] = X[static_cast<std::size_t>(i) * p + j];
  }
  for (int r = 0; r < n; ++r) {
    if (!d.status[r]) continue;
    const double wr = weight ? d.wt[r] : 1.0;
    if (d.tk.empty() || d.time[r] > d.tk.back()) { d.tk.push_back(d.time[r]); d.dk.push_back(wr); }
    else d.dk.back() += wr;
  }
  d.K = static_cast<int>(d.tk.size());
  d.idx.resize(n);
  int k = 0;
  for (int r = 0; r < n; ++r) { while (k < d.K && d.tk[k] <= d.time[r]) ++k; d.idx[r] = k; }
  d.first.resize(d.K);
  int r = 0;
  for (int kk = 0; kk < d.K; ++kk) { while (r < n && d.time[r] < d.tk[kk]) ++r; d.first[kk] = r; }
  d.D.assign(C, 0.0);
  for (int rr = 0; rr < n; ++rr) d.D[d.cluster[rr]] += d.status[rr] ? (weight ? d.wt[rr] : 1.0) : 0.0;
  if (competing) {
    // Kaplan-Meier estimate of the censoring distribution (censoring status 1 = censored in `competing[i] < 0`); the caller passes
    // competing[i] = 1 for a competing event, 0 for the event of interest or a censoring, -1 for a censoring
    std::vector<double> ct;
    for (int r2 = 0; r2 < n; ++r2) if (competing[o[r2]] < 0) ct.push_back(d.time[r2]);
    std::vector<double> cu = ct;
    std::sort(cu.begin(), cu.end()); cu.erase(std::unique(cu.begin(), cu.end()), cu.end());
    std::vector<double> cumG(cu.size() + 1, 1.0);
    for (std::size_t j = 0; j < cu.size(); ++j) {
      const double Y = static_cast<double>(n - (std::lower_bound(d.time.begin(), d.time.end(), cu[j]) - d.time.begin()));
      const double dj = static_cast<double>(std::count(ct.begin(), ct.end(), cu[j]));
      cumG[j + 1] = cumG[j] * (1.0 - dj / Y);
    }
    auto Gleft = [&](double a) { return cumG[std::lower_bound(cu.begin(), cu.end(), a) - cu.begin()]; };
    d.invG.assign(n, 0.0);
    for (int r2 = 0; r2 < n; ++r2) if (competing[o[r2]] > 0) { const double g = Gleft(d.time[r2]); d.invG[r2] = g > 0.0 ? 1.0 / g : 0.0; }
    d.gk.resize(d.K);
    for (int kk = 0; kk < d.K; ++kk) d.gk[kk] = Gleft(d.tk[kk]);
  }
  if (start) {
    d.idxs.resize(n);
    for (int rr = 0; rr < n; ++rr) d.idxs[rr] = static_cast<int>(std::upper_bound(d.tk.begin(), d.tk.end(), d.start[rr]) - d.tk.begin());
    d.ord_s.resize(n);
    for (int rr = 0; rr < n; ++rr) d.ord_s[rr] = rr;
    std::stable_sort(d.ord_s.begin(), d.ord_s.end(), [&](int a, int b) { return d.start[a] < d.start[b]; });
    d.firsts.resize(d.K);
    int q = 0;
    for (int kk = 0; kk < d.K; ++kk) { while (q < n && d.start[d.ord_s[q]] < d.tk[kk]) ++q; d.firsts[kk] = q; }
  }
  return d;
}

// The factor rho by which the baseline hazard is multiplied to maximise the likelihood along (rho h), the other quantities fixed: the root of
// sum_c D_c - sum_c rho Lambda_c (1 + theta D_c) / (1 + theta rho Lambda_c) = 0, the derivative in log(rho) of sum_k d_k log(rho h_k) + sum_c G(rho Lambda_c).
// The EM moves very slowly in this direction (the common scale of the baseline and of the frailties) when the clusters have many events: its number of
// iterations grew with the events per cluster. At the fixed point of the EM rho = 1, so that the estimates are the same. A device of the search, not of the
// estimator (extension, project rule 10(c)); the function is monotone, and the root exists because sum_c (1/theta + D_c) > sum_c D_c.
inline double cox_frailty_scale(const std::vector<double>& D, const std::vector<double>& Lam, double theta) {
  double u = 0.0;
  for (int it = 0; it < 60; ++it) {
    const double rho = std::exp(u);
    double f = 0.0, df = 0.0;
    for (std::size_t c = 0; c < D.size(); ++c) {
      const double m = rho * Lam[c], q = 1.0 + theta * m, v = m * (1.0 + theta * D[c]) / q;
      f += D[c] - v; df += v / q;
    }
    double step = f / df;
    if (!std::isfinite(step)) return 1.0;
    step = std::fmax(-2.0, std::fmin(2.0, step));
    u += step;
    if (std::fabs(step) < 1e-15 + 1e-9 * std::fabs(u)) return std::exp(u);
  }
  return 1.0;
}

struct CoxFrailtyState {
  std::vector<double> h;        // baseline hazard jumps
  std::vector<double> Lam, a;   // per cluster: Lambda_c and E[z_c]
  std::vector<double> e, H;     // per row: exp(x beta), H_0(t)
  int em_iter = 0;
};

// profile out the baseline at (beta, theta) by the EM fixed point; theta = 0: the Cox model
inline bool cox_frailty_profile(const CoxFrailtyData& d, const double* beta, double theta, CoxFrailtyState& s,
                                int max_em = 20000, double tol = 1e-13) {
  const int n = d.n, p = d.p, K = d.K, C = d.C;
  s.e.resize(n); s.H.resize(n); s.Lam.assign(C, 0.0); s.a.assign(C, 1.0);
  const bool ent = !d.start.empty(), wtd = !d.wt.empty(), fgx = !d.invG.empty();
  std::vector<double> pcum(fgx ? K + 1 : 0);
  // increment of the cumulative baseline over the interval (start, time] of row r, times its weight; for a subject with a competing
  // event also its extension over the later event times, sum_k h_k G(t_k-) / G(T-)
  auto rowH = [&](const std::vector<double>& cm, int r) {
    double h = ent ? cm[d.idx[r]] - cm[d.idxs[r]] : cm[d.idx[r]];
    if (wtd) h *= d.wt[r];
    if (fgx && d.invG[r] > 0.0) h += d.invG[r] * (pcum[K] - pcum[d.idx[r]]);
    return h;
  };
  auto set_pcum = [&](const std::vector<double>& hh) {
    if (!fgx) return;
    pcum[0] = 0.0;
    for (int k = 0; k < K; ++k) pcum[k + 1] = pcum[k] + hh[k] * d.gk[k];
  };
  for (int r = 0; r < n; ++r) {
    double eta = d.off.empty() ? 0.0 : d.off[r];   // eta = x beta + offset (ADR-011)
    for (int j = 0; j < p; ++j) eta += d.X[static_cast<std::size_t>(r) * p + j] * beta[j];
    s.e[r] = std::exp(eta);
    if (!std::isfinite(s.e[r])) return false;
  }
  if (static_cast<int>(s.h.size()) != K) s.h.assign(K, 0.0);
  std::vector<double> cum(K + 1), w(n), hn(K);
  bool first_pass = s.h.empty() || s.h[0] <= 0.0;
  double best_change = std::numeric_limits<double>::infinity();
  int stall = 0;
  for (int it = 0; it < max_em; ++it) {
    s.em_iter = it + 1;
    if (!first_pass) {
      cum[0] = 0.0;
      for (int k = 0; k < K; ++k) cum[k + 1] = cum[k] + s.h[k];
      set_pcum(s.h);
      std::fill(s.Lam.begin(), s.Lam.end(), 0.0);
      for (int r = 0; r < n; ++r) { s.H[r] = rowH(cum, r); s.Lam[d.cluster[r]] += s.e[r] * s.H[r]; }
      if (theta > 0.0) {                               // the scale of the baseline, maximised directly (cox_frailty_scale)
        const double rho = cox_frailty_scale(d.D, s.Lam, theta);
        for (double& v : s.Lam) v *= rho;
        for (double& v : cum) v *= rho;
      }
      for (int c = 0; c < C; ++c) s.a[c] = theta > 0 ? (1.0 + theta * d.D[c]) / (1.0 + theta * s.Lam[c]) : 1.0;
    }
    // reverse cumulative risk sums: rows with time >= t_k minus rows with start >= t_k (those have not entered)
    double run = 0.0, runs = 0.0;
    std::vector<double> S(K), psx;
    if (fgx) {                                         // prefix sums over the rows of the competing-event extension weights
      psx.assign(n + 1, 0.0);
      for (int r2 = 0; r2 < n; ++r2) psx[r2 + 1] = psx[r2] + (d.invG[r2] > 0.0 ? d.invG[r2] * s.a[d.cluster[r2]] * s.e[r2] : 0.0);
    }
    int r = n - 1, q = n - 1;
    for (int k = K - 1; k >= 0; --k) {
      while (r >= d.first[k]) { run += (wtd ? d.wt[r] : 1.0) * s.a[d.cluster[r]] * s.e[r]; --r; }
      if (ent) while (q >= d.firsts[k]) { const int rr = d.ord_s[q]; runs += (wtd ? d.wt[rr] : 1.0) * s.a[d.cluster[rr]] * s.e[rr]; --q; }
      S[k] = run - runs;
      if (ent && S[k] < 1e-3 * run) {                  // much of the sum has not entered yet: formed anew, without its rounding error (as phtest.hpp)
        run = runs = 0.0;
        for (int rr = r + 1; rr < n; ++rr) if (d.start[rr] < d.tk[k]) run += (wtd ? d.wt[rr] : 1.0) * s.a[d.cluster[rr]] * s.e[rr];
        S[k] = run;
      }
      if (fgx) S[k] += d.gk[k] * psx[d.first[k]];      // competing-event subjects with T_i < t_k, weight G(t_k-) / G(T_i-)
    }
    // Stopping rule: relative change of the cumulative baseline hazard at every jump (the quantity that enters the likelihood, Lambda and the
    // E step). The change of every single jump h_k is not used: a jump with a very small risk set (the tail of a stratum) converges at a rate close
    // to one and held the EM at its iteration limit while changing no later cumulative hazard by more than the tolerance (project rule 3).
    double change = 0.0, cnew = 0.0;
    for (int k = 0; k < K; ++k) {
      hn[k] = d.dk[k] / S[k];
      cnew += hn[k];
      if (!first_pass) change = std::fmax(change, std::fabs(cnew - cum[k + 1]) / cnew);
    }
    s.h = hn;
    if (theta <= 0.0 && !first_pass) break;          // Cox: the Breslow estimator in one step
    if (!first_pass && change < tol) break;
    // Round-off floor: the risk-set sums are differences of two large sums (rows with time >= t_k minus rows not yet entered), so that a jump with a
    // very small risk set carries an absolute error of about 1e-16 times the large sums and the change cannot fall below that level. When the change has
    // not decreased for 200 iterations and is already below 1e-9 the EM has reached this floor (a slowly converging EM decreases its change steadily).
    if (!first_pass) {
      if (change < 0.999 * best_change) { best_change = change; stall = 0; } else ++stall;
      if (stall >= 200 && change < 1e-9) break;
    }
    first_pass = false;
  }
  // final H, Lambda, a at h
  cum[0] = 0.0;
  for (int k = 0; k < K; ++k) cum[k + 1] = cum[k] + s.h[k];
  set_pcum(s.h);
  std::fill(s.Lam.begin(), s.Lam.end(), 0.0);
  for (int r = 0; r < n; ++r) { s.H[r] = rowH(cum, r); s.Lam[d.cluster[r]] += s.e[r] * s.H[r]; }
  for (int c = 0; c < C; ++c) s.a[c] = theta > 0 ? (1.0 + theta * d.D[c]) / (1.0 + theta * s.Lam[c]) : 1.0;
  return true;
}

// profile log-likelihood and its gradient in (beta, phi); theta = 0 (phi = -Inf): the Cox model
inline double cox_frailty_value(const CoxFrailtyData& d, const double* beta, double theta, CoxFrailtyState& s,
                                std::vector<double>* grad) {
  if (!cox_frailty_profile(d, beta, theta, s)) return -INFINITY;
  const int n = d.n, p = d.p, K = d.K, C = d.C;
  double ll = 0.0;
  for (int k = 0; k < K; ++k) ll += d.dk[k] * std::log(s.h[k]);
  for (int r = 0; r < n; ++r) if (d.status[r]) ll += (d.wt.empty() ? 1.0 : d.wt[r]) * std::log(s.e[r]);
  std::vector<double> GL(C, -1.0);
  double gphi = 0.0;
  for (int c = 0; c < C; ++c) {
    if (theta > 0) {
      const FrailtyG f = frailty_G(s.Lam[c], d.D[c], theta);
      ll += f.G; GL[c] = f.GL; gphi += f.Gp;
    } else {
      ll -= s.Lam[c];
    }
  }
  if (grad) {
    grad->assign(p + 1, 0.0);
    for (int r = 0; r < n; ++r) {
      const double wr = (d.status[r] ? (d.wt.empty() ? 1.0 : d.wt[r]) : 0.0) + GL[d.cluster[r]] * s.e[r] * s.H[r];
      for (int j = 0; j < p; ++j) (*grad)[j] += wr * d.X[static_cast<std::size_t>(r) * p + j];
    }
    (*grad)[p] = gphi;
  }
  return ll;
}

struct CoxFrailtyResult {
  std::vector<double> est;      // beta, phi
  Mat var;
  double ll = -INFINITY;
  int iterations = 0, flags = 0;
  bool converged = false;
  CoxFrailtyState state;
};

// Newton on the profile log-likelihood in (beta, phi), Hessian by central differences of the gradient
inline CoxFrailtyResult cox_frailty_fit(const CoxFrailtyData& d, std::vector<double> est, int max_iter, double tol) {
  CoxFrailtyResult r;
  const int p = d.p, P = p + 1;
  CoxFrailtyState s;
  std::vector<double> g, gp, gm;
  auto value = [&](const std::vector<double>& v, std::vector<double>* gr) {
    return cox_frailty_value(d, v.data(), std::exp(v[p]), s, gr);
  };
  auto hessian = [&](const std::vector<double>& v, Mat& Hm) -> bool {
    Hm = Mat(P);
    const std::vector<double> h_keep = s.h;
    for (int a = 0; a < P; ++a) {
      const double st = 1e-4 * std::fmax(1.0, std::fabs(v[a]));
      std::vector<double> vp = v, vm = v;
      vp[a] += st; vm[a] -= st;
      s.h = h_keep; if (!std::isfinite(value(vp, &gp))) return false;
      s.h = h_keep; if (!std::isfinite(value(vm, &gm))) return false;
      for (int b = 0; b < P; ++b) Hm(a, b) = -(gp[b] - gm[b]) / (2.0 * st);
    }
    s.h = h_keep;
    for (int a = 0; a < P; ++a) for (int b = 0; b < a; ++b) { const double m = 0.5 * (Hm(a, b) + Hm(b, a)); Hm(a, b) = m; Hm(b, a) = m; }
    return true;
  };
  double ll = value(est, &g);
  if (!std::isfinite(ll)) { r.flags |= FIT_NONFINITE; r.est = est; return r; }
  Mat Hm;
  for (int it = 1; it <= max_iter; ++it) {
    r.iterations = it;
    if (!hessian(est, Hm)) { r.flags |= FIT_NONFINITE; break; }
    ll = value(est, &g);
    std::vector<double> step;
    bool ok = false;
    double lambda = 0.0;
    for (int k = 0; k < 30 && !ok; ++k) {
      Mat L = Hm;
      if (lambda > 0) for (int j = 0; j < P; ++j) L(j, j) += lambda * std::fmax(std::fabs(Hm(j, j)), 1.0);
      if (cholesky(L)) { step = g; chol_solve(L, step); ok = true; }
      else lambda = lambda == 0.0 ? 1e-6 : lambda * 10.0;
    }
    if (!ok) { r.flags |= FIT_INFO_NOT_PD; break; }
    // keep phi steps moderate
    if (std::fabs(step[p]) > 2.0) { const double f = 2.0 / std::fabs(step[p]); for (double& v : step) v *= f; }
    double scale = 1.0, lt = -INFINITY;
    std::vector<double> trial(P);
    const std::vector<double> h_keep = s.h;
    bool acc = false;
    for (int hh = 0; hh < 40; ++hh) {
      for (int j = 0; j < P; ++j) trial[j] = est[j] + scale * step[j];
      s.h = h_keep;
      lt = value(trial, nullptr);
      if (std::isfinite(lt) && lt >= ll - 1e-12 * (std::fabs(ll) + 1.0)) { acc = true; break; }
      scale *= 0.5;
    }
    if (!acc) { s.h = h_keep; r.flags |= FIT_NONFINITE; break; }
    est = trial;
    const double dll = lt - ll;
    ll = lt;
    if (std::fabs(dll) <= tol * (std::fabs(ll) + tol) || est[p] < std::log(1e-8)) { r.converged = true; break; }
  }
  r.ll = value(est, &g);
  if (hessian(est, Hm)) {
    Mat L = Hm;
    if (cholesky(L)) r.var = chol_inverse(L); else r.flags |= FIT_INFO_NOT_PD;
  }
  value(est, &g);
  r.est = est;
  r.state = s;
  if (!r.converged && r.flags == FIT_OK) r.flags |= FIT_MAX_ITER;
  return r;
}

}  // namespace survcore
