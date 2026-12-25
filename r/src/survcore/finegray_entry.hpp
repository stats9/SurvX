// survcore: Fine-Gray pseudo-likelihood with delayed entry on the original subjects, without the weighted counting-process rows.
//
// Model and weights are those of fg_expand_ext (expand.hpp): Geskus (2011), Biometrics 67:39-49, eq. (11) ("geskus") and Zhang, Zhang &
// Fine (2011), Stat Med 30:1933-1951, eq. (5) ("zhang"), with case weights, model strata, offset and censoring groups (extensions, ADR-012);
// Breslow form for tied events. The rows are n x (event times) in number; here a value costs O(n p^2 + m p log m), m the number of event times.
//
// How: the weight of a competing subject i at an event time t_j > X_i is a product over the jumps between X_i and t_j,
//      W_i(t_j) = first_i rho_{h+1} ... rho_j b_j,   h the first event time after X_i,
// (rho_j the factor between two event times, b_j the number at risk for "zhang", 1 for "geskus"), so that the sums over the competing
// subjects obey c_j = rho_j c_{j-1} + (subjects with h = j), and the sums over later event times the reversed recursion (as the
// forward-backward scan of Kawaguchi, Shen, Suchard & Li 2021, J Comput Graph Stat 30:685-693, for the weights without entry). No factor
// leaves the range of a double unless a weight itself does. The subjects under observation are at risk at the event times of an interval
// [lo, hi); sums over such intervals are formed by additions only: an interval is cut at the middle of the smallest dyadic block that
// contains it, into the end of the left half and the beginning of the right half, whose sums are running sums (class Intervals; layout only).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <vector>
#include "expand.hpp"
#include "fg_psh.hpp"
#include "intervals.hpp"
#include "newton.hpp"

namespace survcore {

class FineGrayEntryScan {
 public:
  // entry null: 0. weights, offset, strata, grp (censoring groups) may be null; kind 0 "zhang", 1 "geskus". X is kept by pointer.
  FineGrayEntryScan(std::size_t n, std::size_t p, const double* entry, const double* time, const int* status, const double* X, int cause,
                    const double* weights, const double* offset, const int* strata, const int* grp, int kind)
      : p_(p), X_(X) {
    std::shared_ptr<Layout> L(new Layout());
    L->n = n;
    L->w.assign(n, 1.0); L->off.assign(n, 0.0); L->first.assign(n, 0.0); L->event.assign(n, 0); L->hi.assign(n, 0);
    std::vector<double> ent(n, 0.0);
    std::vector<std::size_t> str(n, 0), gr(n, 0);
    std::size_t ns = 1, ng = 1;
    for (std::size_t i = 0; i < n; ++i) {
      if (weights) L->w[i] = weights[i];
      if (offset) L->off[i] = offset[i];
      if (entry) ent[i] = entry[i];
      if (strata) { str[i] = static_cast<std::size_t>(strata[i]); ns = std::max(ns, str[i] + 1); }
      if (grp) { gr[i] = static_cast<std::size_t>(grp[i]); ng = std::max(ng, gr[i] + 1); }
      if (L->w[i] > 0.0) L->act.push_back(i);
      if (L->w[i] > 0.0 && status[i] == cause && time[i] > ent[i]) { L->event[i] = 1; ++L->nev; }
    }
    std::vector<Group> G(ng);
    {
      std::vector<std::vector<std::size_t>> mem(ng);
      for (std::size_t i : L->act) mem[gr[i]].push_back(i);
      for (std::size_t g = 0; g < ng; ++g) if (!mem[g].empty()) G[g].build(mem[g], ent, time, status, L->w, kind);
    }
    L->st.resize(ns);
    std::vector<std::vector<std::size_t>> sk(ns);
    for (std::size_t i : L->act) sk[str[i]].push_back(i);
    for (std::size_t s = 0; s < ns; ++s) {
      Stratum& T = L->st[s];
      std::stable_sort(sk[s].begin(), sk[s].end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
      T.sub = sk[s];
      for (std::size_t i : T.sub) {
        if (!L->event[i]) continue;
        if (T.t.empty() || T.t.back() != time[i]) { T.t.push_back(time[i]); T.d.push_back(0.0); }
        T.d.back() += L->w[i];
      }
      const std::size_t m = T.t.size();
      if (m == 0) continue;
      std::vector<Intervals::Item> items;
      std::vector<std::vector<std::size_t>> comp(ng);
      for (std::size_t i : T.sub) {
        const std::size_t lo = count_le(T.t, ent[i]), hi = L->hi[i] = count_le(T.t, time[i]);
        if (lo < hi) items.push_back({i, lo, hi - 1});
        if (status[i] != 0 && status[i] != cause && hi < m) comp[gr[i]].push_back(i);
      }
      T.iv.build(m, items);
      for (std::size_t g = 0; g < ng; ++g) {
        if (comp[g].empty()) continue;
        Cell C;
        C.b.resize(m); C.rho.assign(m, 0.0);
        std::vector<std::size_t> at(m);
        for (std::size_t j = 0; j < m; ++j) {
          at[j] = G[g].position(T.t[j]);
          C.b[j] = G[g].level(T.t[j]);
          if (j > 0) C.rho[j] = G[g].ratio(at[j - 1], at[j]);
        }
        for (std::size_t i : comp[g]) {
          const double f = G[g].ratio(G[g].position(time[i]), at[L->hi[i]]) * G[g].inverse_level(time[i]);
          if (f > 0.0) { L->first[i] = f; C.sub.push_back(i); }
        }
        if (!C.sub.empty()) T.cell.push_back(std::move(C));
      }
    }
    L_ = L;
  }
  // the same data with other covariates (n x p row-major, kept by pointer)
  FineGrayEntryScan(const FineGrayEntryScan& base, std::size_t p, const double* X) : p_(p), X_(X), L_(base.L_) {}

  std::size_t n_events() const { return L_->nev; }

  // log pseudo-likelihood, score and information (Breslow ties)
  void eval(const std::vector<double>& beta, Eval& out, bool need_hess) const { evaluate(beta, out, need_hess, false); }
  // value and gradient as a sum over the subjects, without the sums of the covariates at every event time; for centred covariates and many columns
  void eval_by_subject(const std::vector<double>& beta, Eval& out) const { evaluate(beta, out, false, true); }

  // Breslow baseline cumulative subdistribution hazard per stratum at covariates zref (null: 0) and offset 0
  void baseline(const std::vector<double>& beta, const double* zref, std::vector<int>& stratum, std::vector<double>& time,
                std::vector<double>& cumhaz) const {
    double c;
    const std::vector<double> e = risk(beta, zref, c);
    std::vector<double> S;
    for (std::size_t s = 0; s < L_->st.size(); ++s) {
      const Stratum& T = L_->st[s];
      if (T.t.empty()) continue;
      sums(T, e, nullptr, 0, S);
      double H = 0.0;
      for (std::size_t j = 0; j < T.t.size(); ++j) {
        H += T.d[j] / S[j] * std::exp(-c);
        stratum.push_back(static_cast<int>(s)); time.push_back(T.t[j]); cumhaz.push_back(H);
      }
    }
  }

  // score residuals of the subjects with the weights treated as known, times the case weight (n x p; zero for weight 0): the sums over the
  // rows of a subject of the residuals of the weighted counting-process form
  void score_residuals(const std::vector<double>& beta, std::vector<double>& res) const {
    const std::size_t p = p_, q = p + 1;
    double c;
    const std::vector<double> e = risk(beta, nullptr, c);
    res.assign(L_->n * p, 0.0);
    std::vector<double> S, f;
    for (const Stratum& T : L_->st) {
      const std::size_t m = T.t.size();
      if (m == 0) continue;
      sums(T, e, X_, p, S);
      f.assign(m * q, 0.0);                                                // dLambda and dLambda E
      for (std::size_t j = 0; j < m; ++j) {
        f[j * q] = T.d[j] / S[j * q];
        for (std::size_t a = 0; a < p; ++a) f[j * q + 1 + a] = f[j * q] * (S[j * q + 1 + a] / S[j * q]);
      }
      for (std::size_t i : T.sub) {
        if (!L_->event[i]) continue;
        const double* E = S.data() + (L_->hi[i] - 1) * q;
        for (std::size_t a = 0; a < p; ++a) res[i * p + a] += L_->w[i] * (X_[i * p + a] - E[1 + a] / E[0]);
      }
      auto take = [&](std::size_t i, double r, const double* h) {
        for (std::size_t a = 0; a < p; ++a) res[i * p + a] -= r * (X_[i * p + a] * h[0] - h[1 + a]);
      };
      T.iv.collect(q, f, [&](std::size_t i, const double* a, const double* b) {
        const double r = L_->w[i] * e[i];
        take(i, r, a);
        if (b) take(i, r, b);
      });
      tails(T, q, f, [&](std::size_t i, const double* u) { take(i, L_->w[i] * e[i] * L_->first[i], u); });
    }
  }

  // The sums of the test of proportional subdistribution hazards (Zhou, Fine & Laird 2013, sec. 2; formulas and notation: psh_sums() in
  // fg_psh.hpp, of which this is the form without rows). gpool empty: only the event times.
  void psh(const double* beta, const std::vector<double>& gpool, PshSums& out) const {
    const std::size_t p = p_, q = 2 * p;
    const std::vector<Stratum>& st = L_->st;
    out.st.clear(); out.et.clear();
    for (const Stratum& T : st) { out.st.push_back(T.t); out.et.insert(out.et.end(), T.t.begin(), T.t.end()); }
    std::sort(out.et.begin(), out.et.end());
    out.et.erase(std::unique(out.et.begin(), out.et.end()), out.et.end());
    if (gpool.size() != out.et.size()) return;
    double c;
    const std::vector<double> e = risk(std::vector<double>(beta, beta + p), nullptr, c);
    out.U.assign(q, 0.0);
    out.info.assign(q * q, 0.0);
    std::vector<double> I(3 * p * p, 0.0), Xc(L_->n * p, 0.0), S, f, ctr(p), xb(p);
    struct Ev { double t; std::size_t id, slot; std::vector<double> res; };
    std::vector<Ev> evs;
    for (const Stratum& T : st) {
      const std::size_t m = T.t.size();
      if (m == 0) continue;
      std::fill(ctr.begin(), ctr.end(), 0.0);                              // covariates centred within the stratum
      double sw = 0.0;
      for (std::size_t i : T.sub) { sw += L_->w[i]; for (std::size_t a = 0; a < p; ++a) ctr[a] += L_->w[i] * X_[i * p + a]; }
      for (std::size_t i : T.sub) for (std::size_t a = 0; a < p; ++a) Xc[i * p + a] = X_[i * p + a] - ctr[a] / sw;
      sums(T, e, Xc.data(), p, S);
      f.assign(m * 3, 0.0);
      std::vector<std::size_t> slot(m);
      for (std::size_t j = 0; j < m; ++j) {
        const double* Sj = S.data() + j * (p + 1);
        slot[j] = count_lt(out.et, T.t[j]);
        const double g = gpool[slot[j]], h[3] = {T.d[j], T.d[j] * g, T.d[j] * g * g};
        for (std::size_t a = 0; a < p; ++a) xb[a] = Sj[1 + a] / Sj[0];
        for (std::size_t k = 0; k < 3; ++k) {
          f[j * 3 + k] = h[k] / Sj[0];
          for (std::size_t a = 0; a < p; ++a) for (std::size_t b = 0; b <= a; ++b) I[(k * p + a) * p + b] -= h[k] * xb[a] * xb[b];
        }
      }
      std::vector<double> B(L_->n * 3, 0.0);
      T.iv.collect(3, f, [&](std::size_t i, const double* a, const double* b) { for (std::size_t k = 0; k < 3; ++k) B[i * 3 + k] = a[k] + (b ? b[k] : 0.0); });
      tails(T, 3, f, [&](std::size_t i, const double* u) { for (std::size_t k = 0; k < 3; ++k) B[i * 3 + k] += L_->first[i] * u[k]; });
      for (std::size_t i : T.sub) {
        const double* x = Xc.data() + i * p;
        for (std::size_t k = 0; k < 3; ++k) {
          const double v = L_->w[i] * e[i] * B[i * 3 + k];
          for (std::size_t a = 0; a < p; ++a) for (std::size_t b = 0; b <= a; ++b) I[(k * p + a) * p + b] += v * x[a] * x[b];
        }
        if (!L_->event[i]) continue;
        const std::size_t j = L_->hi[i] - 1;
        const double* Sj = S.data() + j * (p + 1);
        Ev ev{T.t[j], i, slot[j], std::vector<double>(p)};
        for (std::size_t a = 0; a < p; ++a) {
          ev.res[a] = x[a] - Sj[1 + a] / Sj[0];
          out.U[a] += L_->w[i] * ev.res[a];
          out.U[p + a] += L_->w[i] * gpool[slot[j]] * ev.res[a];
        }
        evs.push_back(std::move(ev));
      }
    }
    for (std::size_t a = 0; a < p; ++a)
      for (std::size_t b = 0; b <= a; ++b) {
        const double v0 = I[a * p + b], v1 = I[(p + a) * p + b], v2 = I[(2 * p + a) * p + b];
        out.info[a * q + b] = out.info[b * q + a] = v0;
        out.info[(p + a) * q + p + b] = out.info[(p + b) * q + p + a] = v2;
        out.info[(p + a) * q + b] = out.info[b * q + p + a] = out.info[a * q + p + b] = out.info[(p + b) * q + a] = v1;
      }
    std::stable_sort(evs.begin(), evs.end(), [](const Ev& u, const Ev& v) { return u.t != v.t ? u.t < v.t : u.id < v.id; });
    out.ev_id.clear(); out.ev_time.clear(); out.ev_res.clear(); out.ev_slot.clear();
    for (const Ev& ev : evs) {
      out.ev_id.push_back(static_cast<int>(ev.id)); out.ev_time.push_back(ev.t); out.ev_slot.push_back(ev.slot);
      out.ev_res.insert(out.ev_res.end(), ev.res.begin(), ev.res.end());
    }
  }

  // 1 - S(t_j-), the product-limit estimate of the weighted risk set at beta = 0 (psh_km() of fg_psh.hpp); for a scan without strata
  std::vector<double> km() const {
    const Stratum& T = L_->st[0];
    std::vector<double> S, out(T.t.size());
    sums(T, std::vector<double>(L_->n, 1.0), nullptr, 0, S);
    double s = 1.0;
    for (std::size_t j = 0; j < out.size(); ++j) { out[j] = 1.0 - s; s *= 1.0 - T.d[j] / S[j]; }
    return out;
  }

 private:
  // the estimated distributions of one censoring group (definitions: fg_expand_ext)
  struct Group {
    int kind = 0;
    double last = 0.0;
    WCum Wse, Wst;                                                         // weights by entry and by time
    std::vector<double> J, ct, lt, cumG, Hrev;                             // "zhang": jumps; "geskus": censoring and entry times, G and H
    std::vector<double> mant;                                              // "zhang": products of the factors, mantissa and exponent
    std::vector<int> ex, bad;
    Group() : Wse({}, {}), Wst({}, {}) {}
    void build(const std::vector<std::size_t>& mem, const std::vector<double>& ent, const double* time, const int* status,
               const std::vector<double>& w, int kind_) {
      kind = kind_;
      std::vector<double> ke, kt, wv, kc, wc, kl, wl, kv, wvv;
      for (std::size_t i : mem) wv.push_back(w[i]);
      wv = grid_weights(wv);
      for (std::size_t c = 0; c < mem.size(); ++c) {
        const std::size_t i = mem[c];
        ke.push_back(ent[i]); kt.push_back(time[i]);
        if (status[i] == 0) { kc.push_back(time[i]); wc.push_back(wv[c]); } else { kv.push_back(time[i]); wvv.push_back(wv[c]); }
        if (ent[i] > 0) { kl.push_back(ent[i]); wl.push_back(wv[c]); }
      }
      Wse = WCum(ke, wv); Wst = WCum(kt, wv);
      last = Wst.key.back();
      const WCum Wct(kc, wc), Wlt(kl, wl), Wev(kv, wvv);
      auto distinct = [](std::vector<double> v) { v.erase(std::unique(v.begin(), v.end()), v.end()); return v; };
      if (kind == 1) {
        ct = distinct(Wct.key); lt = distinct(Wlt.key);
        cumG.assign(ct.size() + 1, 1.0);
        for (std::size_t k = 0; k < ct.size(); ++k)
          cumG[k + 1] = cumG[k] * (1.0 - (Wct.le(ct[k]) - Wct.lt(ct[k])) / (Wse.lt(ct[k]) - Wst.lt(ct[k])));
        Hrev.assign(lt.size() + 1, 1.0);
        for (std::size_t k = lt.size(); k-- > 0;)
          Hrev[k] = (1.0 - (Wlt.le(lt[k]) - Wlt.lt(lt[k])) / (Wse.le(lt[k]) - Wst.le(lt[k]))) * Hrev[k + 1];
        J = ct; J.insert(J.end(), lt.begin(), lt.end());
        std::sort(J.begin(), J.end());
        J = distinct(J);
        mant.assign(J.size() + 1, 0.0);                                    // G(t-) H(t-) for t after k of the jumps
        for (std::size_t k = 0; k <= J.size(); ++k)
          mant[k] = k == 0 ? Hrev[0] : cumG[count_le(ct, J[k - 1])] * Hrev[count_le(lt, J[k - 1])];
      } else {
        J = distinct(Wev.key);
        mant.assign(J.size() + 1, 1.0); ex.assign(J.size() + 1, 0); bad.assign(J.size() + 1, 0);
        for (std::size_t k = 0; k < J.size(); ++k) {
          const double q = 1.0 - (Wev.le(J[k]) - Wev.lt(J[k])) / (Wse.lt(J[k]) - Wst.lt(J[k]));
          const bool ok = q > 0;
          int e = 0;
          mant[k + 1] = std::frexp(mant[k] * (ok ? 1.0 / q : 1.0), &e);
          ex[k + 1] = ex[k] + e;
          bad[k + 1] = bad[k] + (ok ? 0 : 1);
        }
      }
    }
    std::size_t position(double t) const { return count_lt(J, t); }         // number of jumps < t
    // factor of the weight for the jumps from position a up to position b
    double ratio(std::size_t a, std::size_t b) const {
      if (kind == 1) return mant[a] > 0.0 ? mant[b] / mant[a] : 0.0;
      return bad[a] == bad[b] ? std::ldexp(mant[b] / mant[a], ex[b] - ex[a]) : 0.0;
    }
    double at_risk(double t) const { return Wse.lt(t) - Wst.lt(t); }        // b(t), entry < t <= time
    double level(double t) const { return kind == 1 ? (t <= last ? 1.0 : 0.0) : at_risk(t); }
    double inverse_level(double x) const {
      if (kind == 1) return 1.0;
      const double b = at_risk(x);
      return b > 0 ? 1.0 / b : 0.0;
    }
  };
  struct Cell { std::vector<double> rho, b; std::vector<std::size_t> sub; };   // competing subjects of a stratum and a group, by time
  struct Stratum { std::vector<double> t, d; std::vector<std::size_t> sub; Intervals iv; std::vector<Cell> cell; };
  struct Layout {
    std::size_t n = 0, nev = 0;
    std::vector<double> w, off, first;
    std::vector<char> event;
    std::vector<std::size_t> act, hi;                                      // hi: number of event times of the stratum <= time
    std::vector<Stratum> st;
  };

  // exp(eta_i - c), c the largest eta_i = (x_i - zref) beta + offset_i of the active rows
  std::vector<double> risk(const std::vector<double>& beta, const double* zref, double& c, std::vector<double>* eta = nullptr) const {
    std::vector<double> e(L_->n, 0.0);
    c = -INFINITY;
    for (std::size_t i : L_->act) {
      double v = L_->off[i];
      for (std::size_t a = 0; a < p_; ++a) v += (X_[i * p_ + a] - (zref ? zref[a] : 0.0)) * beta[a];
      e[i] = v;
      c = std::fmax(c, v);
    }
    if (eta) *eta = e;
    for (std::size_t i : L_->act) e[i] = std::exp(e[i] - c);
    return e;
  }

  // S0 and S1 of every event time, rows of 1 + p values
  void sums(const Stratum& T, const std::vector<double>& e, const double* X, std::size_t p, std::vector<double>& S) const {
    const std::size_t m = T.t.size(), q = p + 1;
    S.assign(m * q, 0.0);
    auto put = [&](std::size_t i, double u, double* row) {
      row[0] += u;
      for (std::size_t a = 0; a < p; ++a) row[1 + a] += u * X[i * p + a];
    };
    T.iv.spread(q, [&](std::size_t i, double* row) { put(i, L_->w[i] * e[i], row); }, S);
    std::vector<double> run(q);
    for (const Cell& C : T.cell) {
      std::fill(run.begin(), run.end(), 0.0);
      std::size_t at = 0;
      for (std::size_t j = 0; j < m; ++j) {
        if (at > 0) for (double& r : run) r *= C.rho[j];
        for (; at < C.sub.size() && L_->hi[C.sub[at]] == j; ++at) put(C.sub[at], L_->w[C.sub[at]] * e[C.sub[at]] * L_->first[C.sub[at]], run.data());
        if (at > 0) for (std::size_t a = 0; a < q; ++a) S[j * q + a] += C.b[j] * run[a];
      }
    }
  }

  // for every competing subject the sum over the later event times of W_i f / first_i (f: m x q)
  template <class Get>
  void tails(const Stratum& T, std::size_t q, const std::vector<double>& f, const Get& get) const {
    std::vector<double> u(q);
    for (const Cell& C : T.cell) {
      std::fill(u.begin(), u.end(), 0.0);
      std::size_t at = C.sub.size();
      for (std::size_t j = T.t.size(); j-- > 0 && at > 0;) {
        for (std::size_t a = 0; a < q; ++a) u[a] = (j + 1 < T.t.size() ? C.rho[j + 1] * u[a] : 0.0) + C.b[j] * f[j * q + a];
        for (; at > 0 && L_->hi[C.sub[at - 1]] == j; --at) get(C.sub[at - 1], u.data());
      }
    }
  }

  void evaluate(const std::vector<double>& beta, Eval& out, bool need_hess, bool by_subject) const {
    const std::size_t p = p_, ps = by_subject ? 0 : p, q = ps + 1;
    out.ll = 0.0;
    out.g.assign(p, 0.0);
    if (by_subject) out.H.n = 0;
    else { if (out.H.n != p) out.H = Mat(p); out.H.zero(); }
    double c;
    std::vector<double> eta;
    const std::vector<double> e = risk(beta, nullptr, c, &eta);
    std::vector<double> S, f, B(need_hess || by_subject ? L_->n : 0, 0.0), xb(p);
    for (const Stratum& T : L_->st) {
      const std::size_t m = T.t.size();
      if (m == 0) continue;
      sums(T, e, X_, ps, S);
      f.assign(m, 0.0);
      for (std::size_t j = 0; j < m; ++j) {
        const double d = T.d[j], *Sj = S.data() + j * q;
        out.ll -= d * (c + std::log(Sj[0]));
        f[j] = d / Sj[0];
        if (by_subject) continue;
        for (std::size_t a = 0; a < p; ++a) { xb[a] = Sj[1 + a] / Sj[0]; out.g[a] -= d * xb[a]; }
        if (need_hess) for (std::size_t a = 0; a < p; ++a) for (std::size_t b = 0; b <= a; ++b) out.H(a, b) -= d * xb[a] * xb[b];
      }
      if (need_hess || by_subject) {
        T.iv.collect(1, f, [&](std::size_t i, const double* a, const double* b) { B[i] = a[0] + (b ? b[0] : 0.0); });
        tails(T, 1, f, [&](std::size_t i, const double* u) { B[i] += L_->first[i] * u[0]; });
      }
      for (std::size_t i : T.sub) {
        const double* x = X_ + i * p;
        double r = 0.0;
        if (L_->event[i]) { out.ll += L_->w[i] * eta[i]; r = L_->w[i]; }
        const double h = need_hess || by_subject ? L_->w[i] * e[i] * B[i] : 0.0;
        if (by_subject) r -= h;
        if (r != 0.0) for (std::size_t a = 0; a < p; ++a) out.g[a] += r * x[a];
        if (need_hess && h != 0.0)
          for (std::size_t a = 0; a < p; ++a) { const double v = h * x[a]; for (std::size_t b = 0; b <= a; ++b) out.H(a, b) += v * x[b]; }
      }
    }
    if (need_hess) for (std::size_t a = 0; a < p; ++a) for (std::size_t b = a + 1; b < p; ++b) out.H(a, b) = out.H(b, a);
  }

  std::size_t p_;
  const double* X_;
  std::shared_ptr<const Layout> L_;
};

}  // namespace survcore
