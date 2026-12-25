// survcore: non-parametric maximum likelihood estimation (NPMLE) of a survival function from
// interval-censored data.
//
// Data: subject i is known to have the event in (L_i, R_i]; L_i = R_i is an exact time, R_i = Inf
// right censoring at L_i, L_i = 0 left censoring at R_i.
//
// Support (Turnbull 1976, JRSS B 38:290-295; Peto 1973, Appl Statist 22:86-91): the NPMLE puts all
// its mass on the innermost intervals, the intervals (q, p] whose left end q is a left end point and
// whose right end p is a right end point of the data with no other end point in between. For the
// ordering of tied end points, an exact time t is the closed set [t, t]: its left end sorts just
// before t, a closed right end at v before an open left end at v (an interval (v, .] does not contain
// v). Every subject covers a contiguous block a_i..b_i of innermost intervals.
//
// Estimation: the self-consistency (EM) algorithm of Turnbull (1976),
//   p_j <- p_j / W sum_i w_i 1{a_i <= j <= b_i} / P_i,   P_i = sum_{j = a_i}^{b_i} p_j,
// in O(n + m) per step with prefix sums, alternated with a step of the iterative convex minorant
// algorithm (Groeneboom & Wellner 1992; Jongbloed 1998, J Comput Graph Statist 7:310-321, sec. 2-3): a
// Newton step for the distribution function with the diagonal of the Hessian as weights (Jongbloed 1998,
// sec. 4), projected on the monotone functions by weighted isotonic regression, with the line search of the
// modified ICM algorithm (Jongbloed 1998, eq. (3.1) and sec. 3.1, eps = 0.01), whose global convergence is
// Theorem 1 there. The hybrid (an ICM step, then an EM step; Wellner & Zhan
// 1997, JASA 92:945-959, sec. 4) converges quickly also with thousands of innermost intervals, where EM alone stalls. Convergence is checked on the
// Kuhn-Tucker conditions of the concave problem (Gentleman & Geyer 1994, Biometrika 81:618-623):
// d_j = sum_i w_i 1{a_i <= j <= b_i} / P_i <= W for every j, with equality where p_j > 0; the reported
// value max_j d_j / W - 1 is zero at the NPMLE.
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace survcore {

struct ICKey {
  double v; int o;   // o: 0 left end of an exact time, 1 closed right end, 2 open left end
  bool operator<(const ICKey& b) const { return v < b.v || (v == b.v && o < b.o); }
  bool operator<=(const ICKey& b) const { return !(b < *this); }
};

struct TurnbullSupport {
  std::vector<double> lo, hi;     // innermost intervals (lo, hi]; lo = hi: a point mass at an exact time
  std::vector<int> a, b;          // block of innermost intervals covered by subject i (0-based)
  std::vector<ICKey> klo, khi;
  // the distinct blocks (a, b), and the block of every subject: the likelihood depends on the data only through the number (or the sum of the
  // case weights) of the subjects of every block, so that the iteration runs over the blocks and not over the subjects
  std::vector<int> ua, ub;
  std::vector<std::size_t> block;
};

inline ICKey ic_left_key(double L, double R) { return L == R ? ICKey{L, 0} : ICKey{L, 2}; }
inline ICKey ic_right_key(double R) { return ICKey{R, 1}; }

inline TurnbullSupport turnbull_support(int n, const double* L, const double* R) {
  struct E { ICKey k; int left; };
  std::vector<E> e; e.reserve(2 * static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) { e.push_back({ic_left_key(L[i], R[i]), 1}); e.push_back({ic_right_key(R[i]), 0}); }
  std::sort(e.begin(), e.end(), [](const E& x, const E& y) {
    if (x.k < y.k) return true;
    if (y.k < x.k) return false;
    return x.left > y.left;
  });
  TurnbullSupport s;
  for (std::size_t m = 0; m + 1 < e.size(); ++m) {
    if (e[m].left && !e[m + 1].left) {
      s.klo.push_back(e[m].k); s.khi.push_back(e[m + 1].k);
      s.lo.push_back(e[m].k.v); s.hi.push_back(e[m + 1].k.v);
    }
  }
  const int J = static_cast<int>(s.lo.size());
  s.a.resize(n); s.b.resize(n);
  for (int i = 0; i < n; ++i) {
    const ICKey kl = ic_left_key(L[i], R[i]), kr = ic_right_key(R[i]);
    // first innermost interval whose left end is at or after the subject's left end
    int lo = 0, hi = J;
    while (lo < hi) { const int mid = (lo + hi) / 2; if (s.klo[mid] < kl) lo = mid + 1; else hi = mid; }
    s.a[i] = lo;
    // last innermost interval whose right end is at or before the subject's right end
    lo = 0; hi = J;
    while (lo < hi) { const int mid = (lo + hi) / 2; if (s.khi[mid] <= kr) lo = mid + 1; else hi = mid; }
    s.b[i] = lo - 1;
  }
  // distinct blocks by two passes of a counting sort (by b, then by a)
  const std::size_t N = static_cast<std::size_t>(n);
  std::vector<std::size_t> o1(N), o2(N), at(static_cast<std::size_t>(J) + 3, 0);
  for (std::size_t i = 0; i < N; ++i) ++at[static_cast<std::size_t>(s.b[i]) + 2];
  for (std::size_t j = 1; j < at.size(); ++j) at[j] += at[j - 1];
  for (std::size_t i = 0; i < N; ++i) o1[at[static_cast<std::size_t>(s.b[i] + 1)]++] = i;
  std::fill(at.begin(), at.end(), 0);
  for (std::size_t i = 0; i < N; ++i) ++at[static_cast<std::size_t>(s.a[i]) + 1];
  for (std::size_t j = 1; j < at.size(); ++j) at[j] += at[j - 1];
  for (std::size_t q = 0; q < N; ++q) o2[at[static_cast<std::size_t>(s.a[o1[q]])]++] = o1[q];
  s.block.resize(N);
  for (std::size_t q = 0; q < N; ++q) {
    const std::size_t i = o2[q];
    if (q == 0 || s.a[i] != s.ua.back() || s.b[i] != s.ub.back()) { s.ua.push_back(s.a[i]); s.ub.push_back(s.b[i]); }
    s.block[i] = s.ua.size() - 1;
  }
  return s;
}

struct TurnbullResult {
  std::vector<double> p;
  double loglik = -INFINITY, kkt = INFINITY;
  int iterations = 0;
  bool converged = false;
};

namespace ic_detail {

inline double ic_loglik(const std::vector<double>& p, const std::vector<int>& a, const std::vector<int>& b,
                        const double* w, std::vector<double>& cum) {
  const std::size_t J = p.size();
  cum.assign(J + 1, 0.0);
  for (std::size_t j = 0; j < J; ++j) cum[j + 1] = cum[j] + p[j];
  double ll = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (w && w[i] == 0.0) continue;
    const double P = cum[b[i] + 1] - cum[a[i]];
    if (!(P > 0.0)) return -INFINITY;
    ll += (w ? w[i] : 1.0) * std::log(P);
  }
  return ll;
}

// d_j = sum_i w_i 1{a_i <= j <= b_i} / P_i; with ll non-null, the log-likelihood at p is returned in the same pass
inline void ic_gradient(const std::vector<double>& p, const std::vector<int>& a, const std::vector<int>& b,
                        const double* w, std::vector<double>& cum, std::vector<double>& d, double* ll = nullptr) {
  const std::size_t J = p.size();
  cum.assign(J + 1, 0.0);
  for (std::size_t j = 0; j < J; ++j) cum[j + 1] = cum[j] + p[j];
  std::vector<double> diff(J + 1, 0.0);
  double l = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (w && w[i] == 0.0) continue;
    const double P = cum[b[i] + 1] - cum[a[i]];
    const double wi = w ? w[i] : 1.0;
    const double v = wi / std::fmax(P, 1e-300);
    diff[a[i]] += v; diff[b[i] + 1] -= v;
    if (ll) l = P > 0.0 ? l + wi * std::log(P) : -INFINITY;
  }
  if (ll) *ll = l;
  d.assign(J, 0.0);
  double run = 0.0;
  for (std::size_t j = 0; j < J; ++j) { run += diff[j]; d[j] = run; }
}

inline void ic_em(std::vector<double>& p, const std::vector<int>& a, const std::vector<int>& b, const double* w, double W,
                  std::vector<double>& cum, std::vector<double>& d) {
  ic_gradient(p, a, b, w, cum, d);
  double s = 0.0;
  for (std::size_t j = 0; j < p.size(); ++j) { p[j] *= d[j] / W; s += p[j]; }
  if (s > 0.0) for (double& v : p) v /= s;
}

// weighted isotonic (non-decreasing) regression by pool-adjacent-violators, in place
inline void pava(std::vector<double>& y, const std::vector<double>& w) {
  const std::size_t m = y.size();
  std::vector<double> val, wt; std::vector<std::size_t> cnt;
  val.reserve(m); wt.reserve(m); cnt.reserve(m);
  for (std::size_t j = 0; j < m; ++j) {
    val.push_back(y[j]); wt.push_back(w[j]); cnt.push_back(1);
    while (val.size() > 1 && val[val.size() - 2] > val.back()) {
      const std::size_t k = val.size() - 1;
      const double ww = wt[k - 1] + wt[k];
      val[k - 1] = (wt[k - 1] * val[k - 1] + wt[k] * val[k]) / ww;
      wt[k - 1] = ww; cnt[k - 1] += cnt[k];
      val.pop_back(); wt.pop_back(); cnt.pop_back();
    }
  }
  std::size_t j = 0;
  for (std::size_t b = 0; b < val.size(); ++b) for (std::size_t c = 0; c < cnt[b]; ++c) y[j++] = val[b];
}

}  // namespace ic_detail

// NPMLE on the innermost intervals of `s`; cw (may be null) are case weights of the subjects (bootstrap counts)
inline TurnbullResult turnbull_fit(const TurnbullSupport& s, const double* cw, int max_iter, double tol) {
  using namespace ic_detail;
  const std::size_t J = s.lo.size(), n = s.ua.size();
  TurnbullResult r;
  std::vector<double> wb(n, 0.0);                        // the weight of every distinct block
  for (std::size_t i = 0; i < s.block.size(); ++i) wb[s.block[i]] += cw ? cw[i] : 1.0;
  const double* w = wb.data();
  double W = 0.0;
  for (double v : wb) W += v;
  if (!J || !(W > 0.0)) return r;
  // start: equal mass on the innermost intervals covered by at least one (weighted) subject
  std::vector<double> p(J, 0.0), cum, d;
  {
    std::vector<int> cov(J + 1, 0);
    for (std::size_t i = 0; i < n; ++i) if (w[i] > 0.0) { cov[s.ua[i]] += 1; cov[s.ub[i] + 1] -= 1; }
    int run = 0; double tot = 0.0;
    for (std::size_t j = 0; j < J; ++j) { run += cov[j]; p[j] = run > 0 ? 1.0 : 0.0; tot += p[j]; }
    for (double& v : p) v /= tot;
  }
  double ll = ic_loglik(p, s.ua, s.ub, w, cum);
  std::vector<double> F(J), Fn(J), Ft(J), g(J), h(J), pt(J);
  for (int it = 1; it <= max_iter; ++it) {
    r.iterations = it;
    // ICM step on the distribution function F_j = p_0 + ... + p_j, j < J - 1 (F_{J-1} = 1)
    if (J > 1) {
      double run = 0.0;
      for (std::size_t j = 0; j < J; ++j) { run += p[j]; F[j] = run; }
      F[J - 1] = 1.0;
      std::fill(g.begin(), g.end(), 0.0); std::fill(h.begin(), h.end(), 0.0);
      bool ok = true;
      for (std::size_t i = 0; i < n; ++i) {
        const double wi = w[i];
        if (wi == 0.0) continue;
        const int a = s.ua[i], b = s.ub[i];
        const double P = F[b] - (a > 0 ? F[a - 1] : 0.0);
        if (!(P > 0.0)) { ok = false; break; }
        const double u = wi / P, v = wi / (P * P);
        if (b < static_cast<int>(J) - 1) { g[b] += u; h[b] += v; }
        if (a > 0) { g[a - 1] -= u; h[a - 1] += v; }
      }
      if (ok) {
        const std::size_t m = J - 1;
        std::vector<double> y(m), wt(m);
        for (std::size_t j = 0; j < m; ++j) { wt[j] = h[j] > 0.0 ? h[j] : 1e-12; y[j] = F[j] + g[j] / wt[j]; }
        ic_detail::pava(y, wt);
        for (std::size_t j = 0; j < m; ++j) Fn[j] = std::fmin(std::fmax(y[j], 0.0), 1.0);
        Fn[m] = 1.0;
        // Line search of the modified ICM algorithm (Jongbloed 1998, sec. 3, map C of eq. (3.1) and the binary search
        // of sec. 3.1, written for the maximisation of ll): with D = grad ll(F)'(Fn - F) > 0 (Lemma 1) and
        // L(lambda) = ll(F + lambda (Fn - F)), the full step is taken when L(1) > ll + eps D; otherwise lambda is
        // found by bisection with ll + eps lambda D <= L(lambda) <= ll + (1 - eps) lambda D. eps = 0.01 as in
        // Jongbloed (1998), sec. 5.
        constexpr double eps = 0.01;
        double D = 0.0;
        for (std::size_t j = 0; j < m; ++j) D += g[j] * (Fn[j] - F[j]);
        auto eval = [&](double lam) {
          double prev = 0.0;
          for (std::size_t j = 0; j < J; ++j) {
            Ft[j] = F[j] + lam * (Fn[j] - F[j]);
            pt[j] = std::fmax(Ft[j] - prev, 0.0);
            prev = Ft[j];
          }
          return ic_loglik(pt, s.ua, s.ub, w, cum);
        };
        if (D > 0.0) {
          double lam = 1.0, lt = eval(lam);
          bool found = std::isfinite(lt) && lt > ll + eps * D;
          double best_lam = (std::isfinite(lt) && lt > ll) ? lam : 0.0, best_l = best_lam > 0.0 ? lt : ll;
          // the bisection stops when the expected change lambda D reaches the round-off level of ll, where the two
          // conditions can no longer be told apart (the best point found is then taken; the EM step follows)
          const double tiny = 64.0 * std::numeric_limits<double>::epsilon() * (1.0 + std::fabs(ll));
          for (double st = 0.5; !found && st > 1e-12 && lam * D > tiny; st *= 0.5) {
            const bool fin = std::isfinite(lt);
            if (fin && lt > ll + (1.0 - eps) * lam * D) lam += st;         // condition (I): longer step
            else lam -= st;                                                // condition (II): shorter step
            lt = eval(lam);
            if (std::isfinite(lt) && lt > best_l) { best_l = lt; best_lam = lam; }
            found = std::isfinite(lt) && lt >= ll + eps * lam * D && lt <= ll + (1.0 - eps) * lam * D;
          }
          if (!found && best_lam > 0.0) lt = eval(best_lam), found = true;  // round-off near the optimum
          if (found) {
            double tot = 0.0;
            for (double v : pt) tot += v;
            for (std::size_t j = 0; j < J; ++j) p[j] = pt[j] / tot;
            ll = lt - W * std::log(tot);                                 // every P_i is divided by tot
          }
        }
      }
    }
    // EM step (also gives the gradient for the Kuhn-Tucker check)
    ic_em(p, s.ua, s.ub, w, W, cum, d);
    double lnew;
    ic_gradient(p, s.ua, s.ub, w, cum, d, &lnew);
    const double dll = lnew - ll;
    ll = lnew;
    double mx = 0.0;
    for (std::size_t j = 0; j < J; ++j) mx = std::fmax(mx, d[j] / W);
    r.kkt = mx - 1.0;
    // the change of the log-likelihood is compared on the relative scale: with 10^5 subjects its round-off alone exceeds an
    // absolute 1e-10 and the iteration would run to max_iter although the Kuhn-Tucker condition holds (stopping rule
    // of the implementation, not of the cited sources)
    if (r.kkt < 1e-8 && std::fabs(dll) < tol * std::fmax(1.0, std::fabs(ll))) { r.converged = true; break; }
  }
  // masses that the algorithm drives to zero only asymptotically
  {
    std::vector<double> pz = p;
    double tot = 0.0;
    for (double& v : pz) { if (v < 1e-12) v = 0.0; tot += v; }
    for (double& v : pz) v /= tot;
    if (std::isfinite(ic_loglik(pz, s.ua, s.ub, w, cum))) p.swap(pz);
  }
  r.loglik = ic_loglik(p, s.ua, s.ub, w, cum);
  ic_gradient(p, s.ua, s.ub, w, cum, d);
  double mx = 0.0;
  for (std::size_t j = 0; j < J; ++j) mx = std::fmax(mx, d[j] / W);
  r.kkt = mx - 1.0;
  r.p = p;
  return r;
}

}  // namespace survcore
