// survcore: Cox partial likelihood with effects that change with time, without splitting the follow-up.
//   log h(t | x) = log h0(t) + o + beta' x + sum_a gamma_a x[src_a] b_a(t)
// The partial likelihood is the one of the data split at every event time (Therneau & Grambsch 2000, Modeling Survival Data, sec. 6.2 and
// 6.5; survival::coxph(tt = )): at the event time t the linear predictor is x' c(t), c(t) = beta + (gamma_a b_a(t)) added at src_a, so that the
// moments of the risk set are needed in the space of the p covariates only, and the design of the products follows from them, x[src] b(t).
// Ties: Breslow (1974, Biometrics 30:89-99) and Efron (1977, JASA 72:557-565); strata, delayed entry, weights and offset as in cox.hpp;
// score residuals: Therneau & Grambsch (2000), sec. 4.5, for the variance of Lin & Wei (1989, JASA 84:1074-1078).
//
// Numerical notes: consecutive event times of a stratum with the same values b(t) are one group (a step function has two); the subjects at
// risk during a whole group are summed once, the others by intervals.hpp. Sums are made by additions only. Cost of one evaluation: the
// number of pairs (group, subject at risk) times p^2 / 2, plus the event times times P^2.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "cox.hpp"
#include "exp_nonpos.hpp"
#include "intervals.hpp"
#include "newton.hpp"
#include "scaling.hpp"
#include "sorting.hpp"

namespace survcore {

class CoxTimeVarying {
 public:
  // X n x p; et (m, increasing) the event times at which B (m x nb) holds the functions of time; the P = p + q columns of the design are x and
  // x[src[k]] * B[, bcol[k]]. An event of positive weight at a time that is not in et: ok() is false.
  CoxTimeVarying(std::size_t n, std::size_t p, const double* entry, const double* time, const int* status, const int* strata, const double* X,
                 const double* weights, const double* offset, Ties ties, std::size_t m, const double* et, std::size_t nb, const double* B,
                 std::size_t q, const int* src, const int* bcol)
      : n_(n), p_(p), q_(q), ties_(ties), status_(status), X_(X), w_(weights), off_(offset), f_(m * q), lead_(q * p, 0.0), src_(src, src + q) {
    for (std::size_t j = 0; j < m; ++j) for (std::size_t k = 0; k < q; ++k) f_[j * q + k] = B[j * nb + static_cast<std::size_t>(bcol[k])];
    for (std::size_t k = 0; k < q; ++k) lead_[k * p + static_cast<std::size_t>(src[k])] = 1.0;
    build(entry, time, strata, m, et);
  }
  bool ok() const { return ok_; }
  std::size_t n_events() const { std::size_t d = 0; for (std::size_t i = 0; i < n_; ++i) d += status_[i] != 0 && wt(i) > 0.0; return d; }

  // Conditioning (scaling.hpp): the covariates, and for every covariate the functions of time that multiply it. The partial likelihood does not
  // change with the origin of a covariate, and the origin of a function of time moves into beta.
  void condition() {
    cs_ = condition_columns(n_, p_, X_);
    if (cs_.any) {
      if (!cs_.R.empty())
        for (std::size_t k = 0; k < q_; ++k) for (std::size_t a = 0; a < p_; ++a) lead_[k * p_ + a] = cs_.R[a * p_ + src_[k]];
      X_ = cs_.data(X_);
      unit_ = cs_.R.empty();
    }
    const std::size_t m = q_ ? f_.size() / q_ : 0;
    for (std::size_t j = 0; j < p_; ++j) {
      TimeScale t;
      for (std::size_t k = 0; k < q_; ++k) if (static_cast<std::size_t>(src_[k]) == j) t.k.push_back(k);
      if (t.k.empty()) continue;
      const std::size_t r = t.k.size();
      std::vector<double> b(m * r);
      for (std::size_t i = 0; i < m; ++i) for (std::size_t a = 0; a < r; ++a) b[i * r + a] = f_[i * q_ + t.k[a]];
      t.src = j;
      t.cs = condition_columns(m, r, b.data());
      const double* v = t.cs.data(b.data());
      for (std::size_t i = 0; i < m; ++i) for (std::size_t a = 0; a < r; ++a) f_[i * q_ + t.k[a]] = v[i * r + a];
      times_.push_back(t);
    }
  }
  // the coefficients of the data from those of the conditioned problem
  void back(double* th) const {
    if (cs_.any) {
      for (std::size_t k = 0; k < q_; ++k) th[p_ + k] /= cs_.s[static_cast<std::size_t>(src_[k])];
      coef_from_scaled(cs_, 0, th);
    }
    std::vector<double> g;
    for (const TimeScale& t : times_) {
      if (!t.cs.any) continue;
      g.assign(1, 0.0);                                                        // the shift of the functions, then their coefficients
      for (std::size_t k : t.k) g.push_back(th[p_ + k]);
      coef_from_scaled(t.cs, 1, g.data());
      th[t.src] += g[0];
      for (std::size_t a = 0; a < t.k.size(); ++a) th[p_ + t.k[a]] = g[a + 1];
    }
  }
  void back_variance(Mat& V) const {
    const std::size_t P = p_ + q_;
    std::vector<double> r(P);
    for (int side = 0; side < 2; ++side)
      for (std::size_t a = 0; a < P; ++a) {
        for (std::size_t b = 0; b < P; ++b) r[b] = side ? V(b, a) : V(a, b);
        back(r.data());
        for (std::size_t b = 0; b < P; ++b) (side ? V(b, a) : V(a, b)) = r[b];
      }
    for (std::size_t a = 0; a < P; ++a) for (std::size_t b = 0; b < a; ++b) V(a, b) = V(b, a) = 0.5 * (V(a, b) + V(b, a));
  }

  void eval(const std::vector<double>& th, Eval& out, bool hess) const {
    const std::size_t p = p_, P = p + q_;
    out.ll = 0.0;
    out.g.assign(P, 0.0);
    if (out.H.n != P) out.H = Mat(P);
    out.H.zero();
    std::vector<double> a1(p), C(p * p), LC(q_ * p);
    visit(th, hess, [&](const At& s) {
      const double* f = q_ ? f_.data() + s.j * q_ : nullptr;
      for (std::size_t r = s.d0; r < s.d1; ++r) {
        const std::size_t k = dead_[r];
        const double w = wt(k), *x = X_ + k * p;
        out.ll += w * predictor(k, s.c);
        for (std::size_t a = 0; a < p; ++a) out.g[a] += w * x[a];
        for (std::size_t b = 0; b < q_; ++b) out.g[p + b] += w * f[b] * lead(b, x);
      }
      const std::size_t d = s.d1 - s.d0, terms = ties_ == EFRON ? d : 1;
      const double wq = ties_ == EFRON ? s.dw / static_cast<double>(d) : s.dw;
      for (std::size_t e = 0; e < terms; ++e) {
        const double fr = ties_ == EFRON ? static_cast<double>(e) / static_cast<double>(d) : 0.0;
        const double a0 = s.S[0] - fr * s.D[0];
        out.ll -= wq * (s.shift + std::log(a0));
        for (std::size_t a = 0; a < p; ++a) { a1[a] = (s.S[1 + a] - fr * s.D[1 + a]) / a0; out.g[a] -= wq * a1[a]; }
        for (std::size_t b = 0; b < q_; ++b) out.g[p + b] -= wq * f[b] * lead(b, a1.data());
        if (!hess) continue;
        for (std::size_t a = 0, u = 1 + p; a < p; ++a)
          for (std::size_t b = 0; b <= a; ++b, ++u) {
            C[a * p + b] = C[b * p + a] = (s.S[u] - fr * s.D[u]) / a0 - a1[a] * a1[b];
            out.H(a, b) += wq * C[a * p + b];
          }
        for (std::size_t b = 0; b < q_; ++b) {
          for (std::size_t a = 0; a < p; ++a) { LC[b * p + a] = lead(b, &C[a * p]); out.H(p + b, a) += wq * f[b] * LC[b * p + a]; }
          for (std::size_t c = 0; c <= b; ++c) out.H(p + b, p + c) += wq * f[b] * f[c] * lead(c, &LC[b * p]);
        }
      }
    });
    for (std::size_t a = 0; a < P; ++a) for (std::size_t b = a + 1; b < P; ++b) out.H(a, b) = out.H(b, a);
  }

  // cumulative baseline hazard at x = 0 at the event times of every stratum (by stratum, then time), Breslow or Efron increments as in cox.hpp;
  // for the matrix X as given (before condition())
  void baseline(const std::vector<double>& th, std::vector<double>& times, std::vector<double>& cumhaz, std::vector<int>& strata) const {
    std::vector<double> inc(when_.size());
    visit(th, false, [&](const At& s) {
      const std::size_t d = s.d1 - s.d0;
      double v = 0.0;
      if (ties_ == EFRON) for (std::size_t e = 0; e < d; ++e) v += s.dw / static_cast<double>(d) / (s.S[0] - static_cast<double>(e) / static_cast<double>(d) * s.D[0]);
      else v = s.dw / s.S[0];
      inc[s.at] = v * std::exp(-s.shift);
    });
    times.clear(); cumhaz.clear(); strata.clear();
    for (const Stratum& s : str_) {
      double H = 0.0;
      for (std::size_t k = s.k0; k < s.k1; ++k) { H += inc[k]; times.push_back(when_[k].t); cumhaz.push_back(H); strata.push_back(s.code); }
    }
  }

  // score residuals of the rows (n x P) at th, summed over the event times of a row; X as given (before condition())
  void score_residuals(const std::vector<double>& th, std::vector<double>& U) const {
    const std::size_t p = p_, P = p + q_, K = when_.size(), q = 1 + p;
    U.assign(n_ * P, 0.0);
    std::vector<double> A(K * q), AD(K * q), bar(K * p), shift(K), a1(p);      // sums over the terms of dN / S0 (1, mean of x), and for the tied events
    visit(th, false, [&](const At& s) {
      const std::size_t d = s.d1 - s.d0, terms = ties_ == EFRON ? d : 1;
      const double wq = ties_ == EFRON ? s.dw / static_cast<double>(d) : s.dw;
      double *u = &A[s.at * q], *v = &AD[s.at * q], *m = &bar[s.at * p];
      shift[s.at] = s.shift;
      for (std::size_t e = 0; e < terms; ++e) {
        const double fr = ties_ == EFRON ? static_cast<double>(e) / static_cast<double>(d) : 0.0;
        const double a0 = s.S[0] - fr * s.D[0], g = wq / a0;
        u[0] += g; v[0] += g * (1.0 - fr);
        for (std::size_t a = 0; a < p; ++a) {
          const double x = (s.S[1 + a] - fr * s.D[1 + a]) / a0;
          u[1 + a] += g * x; v[1 + a] += g * (1.0 - fr) * x; m[a] += x / static_cast<double>(terms);
        }
      }
    });
    std::vector<double> c(p);
    auto put = [&](std::size_t i, const double* f, double r, const double* s) {          // - r (x s_0 - s_1..p) in the coordinates of the design
      const double* x = X_ + i * p;
      double* u = &U[i * P];
      for (std::size_t a = 0; a < p; ++a) { a1[a] = -r * (x[a] * s[0] - s[1 + a]); u[a] += a1[a]; }
      for (std::size_t b = 0; b < q_; ++b) u[p + b] += f[b] * lead(b, a1.data());
    };
    std::vector<double> sum(q);
    std::vector<std::size_t> full;                                             // the rows at risk during the whole group, from group to group
    std::vector<char> in(n_, 0);
    for (std::size_t gi = 0; gi < grp_.size(); ++gi) {
      const Group& g = grp_[gi];
      if (gi > 0) {
        for (std::size_t i : grp_[gi - 1].add) in[i] = 0;
        full.erase(std::remove_if(full.begin(), full.end(), [&](std::size_t i) { return !in[i]; }), full.end());
      }
      for (std::size_t i : g.drop) { full.push_back(i); in[i] = 1; }
      const std::size_t len = g.k1 - g.k0;
      const double* f = q_ ? f_.data() + when_[g.k0].j * q_ : nullptr;
      at_time(th, when_[g.k0].j, c);
      const double sh = shift[g.k0];
      std::fill(sum.begin(), sum.end(), 0.0);
      for (std::size_t k = g.k0; k < g.k1; ++k) for (std::size_t a = 0; a < q; ++a) sum[a] += A[k * q + a];
      for (std::size_t i : full) put(i, f, wt(i) * std::exp(predictor(i, c) - sh), sum.data());
      if (!g.part.empty()) {
        std::vector<double> F(A.begin() + static_cast<std::ptrdiff_t>(g.k0 * q), A.begin() + static_cast<std::ptrdiff_t>(g.k1 * q)), t(q);
        Intervals iv;
        iv.build(len, g.part);
        iv.collect(q, F, [&](std::size_t i, const double* a, const double* b) {
          for (std::size_t z = 0; z < q; ++z) t[z] = a[z] + (b ? b[z] : 0.0);
          put(i, f, wt(i) * std::exp(predictor(i, c) - sh), t.data());
        });
      }
      for (std::size_t k = g.k0; k < g.k1; ++k)
        for (std::size_t r = when_[k].d0; r < when_[k].d1; ++r) {
          const std::size_t i = dead_[r];
          for (std::size_t z = 0; z < q; ++z) sum[z] = AD[k * q + z] - A[k * q + z];
          put(i, f, wt(i) * std::exp(predictor(i, c) - sh), sum.data());
          const double* x = X_ + i * p;
          for (std::size_t a = 0; a < p; ++a) { a1[a] = wt(i) * (x[a] - bar[k * p + a]); U[i * P + a] += a1[a]; }
          for (std::size_t b = 0; b < q_; ++b) U[i * P + p + b] += f[b] * lead(b, a1.data());
        }
    }
  }

 private:
  struct When { double t, dw; std::size_t j, d0, d1; };                         // an event time of a stratum: its row of B and its events in dead_
  struct Stratum { int code; std::size_t k0, k1, g0, g1; };
  // consecutive event times k0..k1-1 with the same functions of time; add: rows at risk in all of it but not in the next group; drop: rows that are
  // at risk in all of it but not in the group before; part: rows at risk at some of its times
  struct Group { std::size_t k0 = 0, k1 = 0; std::vector<std::size_t> add, drop; std::vector<Intervals::Item> part; };
  struct TimeScale { std::size_t src = 0; std::vector<std::size_t> k; ColumnScale cs; };
  // what visit() hands over at an event time: the sums over the risk set and its events (1, x, x x' by rows of the lower triangle), relative to exp(shift)
  struct At { std::size_t at, j, d0, d1; double dw, shift; const double *S, *D; const std::vector<double>& c; };

  double wt(std::size_t i) const { return w_ ? w_[i] : 1.0; }
  double lead(std::size_t k, const double* x) const {
    if (unit_) return x[src_[k]];
    double s = 0.0;
    for (std::size_t a = 0; a < p_; ++a) s += lead_[k * p_ + a] * x[a];
    return s;
  }
  double predictor(std::size_t i, const std::vector<double>& c) const {
    double e = off_ ? off_[i] : 0.0;
    const double* x = X_ + i * p_;
    for (std::size_t a = 0; a < p_; ++a) e += x[a] * c[a];
    return e;
  }
  void at_time(const std::vector<double>& th, std::size_t j, std::vector<double>& c) const {   // c(t)
    std::copy(th.begin(), th.begin() + static_cast<std::ptrdiff_t>(p_), c.begin());
    for (std::size_t k = 0; k < q_; ++k) {
      const double g = th[p_ + k] * f_[j * q_ + k];
      if (unit_) c[static_cast<std::size_t>(src_[k])] += g; else for (std::size_t a = 0; a < p_; ++a) c[a] += g * lead_[k * p_ + a];
    }
  }

  void build(const double* entry, const double* time, const int* strata, std::size_t m, const double* et) {
    std::vector<std::size_t> ord(n_);
    for (std::size_t i = 0; i < n_; ++i) ord[i] = i;
    struct Code { const int* s; double operator[](std::size_t i) const { return static_cast<double>(s[i]); } };
    stable_order(ord, time);
    if (strata) stable_order(ord, Code{strata});
    std::vector<double> t;
    for (std::size_t a = 0; a < n_;) {
      std::size_t b = a;
      const int code = strata ? strata[ord[a]] : 0;
      while (b < n_ && (!strata || strata[ord[b]] == code)) ++b;
      Stratum s{code, when_.size(), 0, grp_.size(), 0};
      for (std::size_t i = a; i < b;) {                                        // the event times
        std::size_t e = i;
        When w{time[ord[i]], 0.0, 0, dead_.size(), 0};
        for (; e < b && time[ord[e]] == w.t; ++e) if (status_[ord[e]] != 0 && wt(ord[e]) > 0.0) { dead_.push_back(ord[e]); w.dw += wt(ord[e]); }
        w.d1 = dead_.size();
        i = e;
        if (!(w.dw > 0.0)) { dead_.resize(w.d0); continue; }                   // events without weight add nothing
        w.j = static_cast<std::size_t>(std::lower_bound(et, et + m, w.t) - et);
        if (w.j == m || et[w.j] != w.t) { ok_ = false; return; }
        when_.push_back(w);
      }
      s.k1 = when_.size();
      std::vector<std::size_t> of(s.k1 - s.k0);                                // the group of every event time
      for (std::size_t k = s.k0; k < s.k1; ++k) {
        bool same = k > s.k0;
        for (std::size_t c = 0; same && c < q_; ++c) same = f_[when_[k].j * q_ + c] == f_[when_[k - 1].j * q_ + c];
        if (!same) { Group g; g.k0 = k; grp_.push_back(g); }
        grp_.back().k1 = k + 1;
        of[k - s.k0] = grp_.size() - 1;
      }
      s.g1 = grp_.size();
      t.clear();
      for (std::size_t k = s.k0; k < s.k1; ++k) t.push_back(when_[k].t);
      for (std::size_t r = a; r < b; ++r) {                                    // the event times of a row: entry < t <= time
        const std::size_t i = ord[r];
        if (!(wt(i) > 0.0)) continue;
        const std::size_t hi = static_cast<std::size_t>(std::upper_bound(t.begin(), t.end(), time[i]) - t.begin());
        const std::size_t lo = entry ? static_cast<std::size_t>(std::upper_bound(t.begin(), t.end(), entry[i]) - t.begin()) : 0;
        if (lo >= hi) continue;
        std::size_t g = of[lo], h = of[hi - 1] + 1;                            // the groups it is at risk in: g..h-1
        auto cut = [&](std::size_t z) {
          Group& G = grp_[z];
          const std::size_t u = std::max(lo + s.k0, G.k0), v = std::min(hi + s.k0, G.k1);
          G.part.push_back({i, u - G.k0, v - 1 - G.k0});
        };
        const bool first = lo + s.k0 > grp_[g].k0, last = hi + s.k0 < grp_[h - 1].k1;
        if (g + 1 == h) { if (first || last) { cut(g); continue; } }
        else { if (first) cut(g++); if (last) cut(--h); }
        if (g < h) { grp_[h - 1].add.push_back(i); grp_[g].drop.push_back(i); }
      }
      str_.push_back(s);
      a = b;
    }
  }

  static double total(const double* a, std::size_t n) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    std::size_t i = 0;
    for (; i + 4 <= n; i += 4) { s0 += a[i]; s1 += a[i + 1]; s2 += a[i + 2]; s3 += a[i + 3]; }
    for (; i < n; ++i) s0 += a[i];
    return (s0 + s1) + (s2 + s3);
  }
  static double dot(const double* a, const double* b, std::size_t n) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    std::size_t i = 0;
    for (; i + 4 <= n; i += 4) { s0 += a[i] * b[i]; s1 += a[i + 1] * b[i + 1]; s2 += a[i + 2] * b[i + 2]; s3 += a[i + 3] * b[i + 3]; }
    for (; i < n; ++i) s0 += a[i] * b[i];
    return (s0 + s1) + (s2 + s3);
  }

  // calls see(At) at every event time of every stratum, from the last to the first
  template <class F>
  void visit(const std::vector<double>& th, bool hess, F&& see) const {
    const std::size_t p = p_, Q = 1 + p + (hess ? p * (p + 1) / 2 : 0), CH = 256;
    std::vector<double> x(n_ * p), w(n_), o(n_), eta(n_), c(p), base(Q), D(Q), r(CH), rx(CH), part, S(Q), pe;      // x: a block of n_ per covariate
    std::vector<std::size_t> id(n_), pos(n_);
    auto moments = [&](std::size_t i, double v, double* out) {
      const double* z = X_ + i * p;
      out[0] += v;
      for (std::size_t a = 0; a < p; ++a) out[1 + a] += v * z[a];
      if (hess) for (std::size_t a = 0, u = 1 + p; a < p; ++a) { const double vz = v * z[a]; for (std::size_t b = 0; b <= a; ++b, ++u) out[u] += vz * z[b]; }
    };
    for (const Stratum& s : str_) {
      std::size_t N = 0;                                                       // the rows at risk during the whole group, stored together
      for (std::size_t gi = s.g1; gi-- > s.g0;) {
        const Group& g = grp_[gi];
        for (std::size_t i : g.add) {
          for (std::size_t a = 0; a < p; ++a) x[a * n_ + N] = X_[i * p + a];
          w[N] = wt(i); o[N] = off_ ? off_[i] : 0.0; id[N] = i; pos[i] = N++;
        }
        at_time(th, when_[g.k0].j, c);
        for (std::size_t l = 0; l < N; ++l) eta[l] = o[l];
        for (std::size_t a = 0; a < p; ++a) { const double b = c[a], *z = &x[a * n_]; for (std::size_t l = 0; l < N; ++l) eta[l] += b * z[l]; }
        double top = -INFINITY;
        for (std::size_t l = 0; l < N; ++l) top = eta[l] > top ? eta[l] : top;
        pe.resize(g.part.size());
        for (std::size_t l = 0; l < pe.size(); ++l) { pe[l] = predictor(g.part[l].id, c); top = pe[l] > top ? pe[l] : top; }
        std::fill(base.begin(), base.end(), 0.0);
        for (std::size_t from = 0; from < N; from += CH) {
          const std::size_t len = std::min(CH, N - from);
          const double *e = &eta[from], *v = &w[from];
          for (std::size_t l = 0; l < len; ++l) r[l] = v[l] * exp_nonpos(e[l] - top);
          base[0] += total(r.data(), len);
          for (std::size_t a = 0, u = 1 + p; a < p; ++a) {
            const double* z = &x[a * n_ + from];
            if (!hess) { base[1 + a] += dot(r.data(), z, len); continue; }
            for (std::size_t l = 0; l < len; ++l) rx[l] = r[l] * z[l];
            base[1 + a] += total(rx.data(), len);
            for (std::size_t b = 0; b <= a; ++b, ++u) base[u] += dot(rx.data(), &x[b * n_ + from], len);
          }
        }
        const std::size_t len = g.k1 - g.k0;
        if (!g.part.empty()) {
          part.assign(len * Q, 0.0);
          std::vector<Intervals::Item> it = g.part;
          for (std::size_t l = 0; l < it.size(); ++l) it[l].id = l;
          Intervals iv;
          iv.build(len, it);
          iv.spread(Q, [&](std::size_t l, double* out) { const std::size_t i = g.part[l].id; moments(i, wt(i) * std::exp(pe[l] - top), out); }, part);
        }
        for (std::size_t k = g.k1; k-- > g.k0;) {
          const When& e = when_[k];
          for (std::size_t u = 0; u < Q; ++u) S[u] = base[u] + (g.part.empty() ? 0.0 : part[(k - g.k0) * Q + u]);
          std::fill(D.begin(), D.end(), 0.0);
          if (ties_ == EFRON && e.d1 - e.d0 > 1) for (std::size_t l = e.d0; l < e.d1; ++l) moments(dead_[l], wt(dead_[l]) * std::exp(predictor(dead_[l], c) - top), D.data());
          see(At{k, e.j, e.d0, e.d1, e.dw, top, S.data(), D.data(), c});
        }
        for (std::size_t i : g.drop) {                                         // not at risk in the whole of the group before
          const std::size_t l = pos[i], z = --N;
          if (l != z) { for (std::size_t a = 0; a < p; ++a) x[a * n_ + l] = x[a * n_ + z]; w[l] = w[z]; o[l] = o[z]; id[l] = id[z]; pos[id[l]] = l; }
        }
      }
    }
  }

  std::size_t n_, p_, q_;
  Ties ties_;
  const int* status_;
  const double* X_;
  const double *w_, *off_;
  std::vector<double> f_, lead_;                                               // m x q functions of time; q x p: the product k is f_k times lead_k' x
  std::vector<int> src_;
  bool unit_ = true, ok_ = true;
  ColumnScale cs_;
  std::vector<TimeScale> times_;
  std::vector<When> when_;
  std::vector<std::size_t> dead_;
  std::vector<Group> grp_;
  std::vector<Stratum> str_;
};

}  // namespace survcore
