// survcore: coherent cumulative incidences. The predicted curves F_1..F_K of one subject, from models fitted one cause at a
// time, are replaced by the nearest curves G_k that are non-decreasing, non-negative and add up to at most one, in the sum over
// the causes of the squared L2 distance on [0, tau] (Lebesgue measure).
//
// Sources:
//   * projection on a closed convex set: Zarantonello (1971); the improvement ||G - F0|| <= ||F - F0|| for every coherent F0
//     is a property of every such projection; order restrictions: Robertson, Wright & Dykstra (1988), ch. 1-2;
//   * closed form G_k = min(F_k, c_k) with one common removed area for the levels c_k > 0 and a sum of the levels of one:
//     EXTENSION (ADR-036, project rule 10(c)), Karush-Kuhn-Tucker conditions of the problem above, checked against the
//     quadratic programme (validation/coherent_fg/closed_form.R);
//   * directional derivative of the projection: the projection of the direction on the critical cone (Zarantonello 1971; Fang
//     & Santos 2019, Rev. Econ. Stud. 86:377-412, Remark 4.2); estimate with constraints within kappa standard errors of
//     equality taken as active: Fang & Santos (2019), eq. (44)-(45);
//   * symmetric interval G +- q |derivative|: the form of Hong & Li (2018), J. Econometrics 206:379-398, sec. 5.1;
//   * multiplier draws of the influence functions: Lin, Wei & Ying (1993), Biometrika 80:557-572.
#pragma once
#include "parallel.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <vector>
#include "area_test.hpp"   // area_detail::draw_multiplier

namespace survcore {
namespace coherent {

// the level c with removed area sum_t w_t (F_t - c)_+ = lambda; v values in decreasing order with their weights, P, Q the
// prefix sums of w v and w; 0 when the whole area is at most lambda
struct Curve {
  std::vector<double> v, P, Q;
  void set(const double* F, const double* w, std::size_t T) {
    std::vector<std::size_t> o(T);
    for (std::size_t t = 0; t < T; ++t) o[t] = T - 1 - t;               // F non-decreasing: already in decreasing order
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return F[a] > F[b]; });
    v.resize(T);
    P.assign(T + 1, 0.0);
    Q.assign(T + 1, 0.0);
    for (std::size_t j = 0; j < T; ++j) {
      v[j] = F[o[j]];
      P[j + 1] = P[j] + w[o[j]] * v[j];
      Q[j + 1] = Q[j] + w[o[j]];
    }
  }
  double level(double lambda) const {
    const std::size_t T = v.size();
    if (!(P[T] > lambda)) return 0.0;
    std::size_t lo = 1, hi = T;                                         // number of values above the level
    while (lo < hi) {
      const std::size_t j = (lo + hi) / 2;                              // area at the level v[j] (the j values above it)
      if (P[j] - v[j] * Q[j] > lambda) hi = j; else lo = j + 1;
    }
    const double c = (P[lo] - lambda) / Q[lo];
    return c > 0.0 ? c : 0.0;
  }
};

// F: K x T row-major (curve k at t), w: T weights. G (K x T), c (K levels); returns the common removed area (0: nothing cut).
inline double project(std::size_t K, std::size_t T, const double* F, const double* w, double* G, double* c) {
  double total = 0.0;
  for (std::size_t k = 0; k < K; ++k) {
    double m = 0.0;
    for (std::size_t t = 0; t < T; ++t) m = std::max(m, F[k * T + t]);
    c[k] = m;
    total += m;
  }
  double lambda = 0.0;
  if (total > 1.0) {
    std::vector<Curve> cu(K);
    double hi = 0.0, lo = 0.0;
    for (std::size_t k = 0; k < K; ++k) { cu[k].set(F + k * T, w, T); hi = std::max(hi, cu[k].P[T]); }
    for (int it = 0; it < 200; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (mid <= lo || mid >= hi) break;
      double s = 0.0;
      for (std::size_t k = 0; k < K; ++k) s += cu[k].level(mid);
      if (s > 1.0) lo = mid; else hi = mid;
    }
    lambda = hi;
    for (std::size_t k = 0; k < K; ++k) c[k] = cu[k].level(lambda);
  }
  for (std::size_t k = 0; k < K; ++k)
    for (std::size_t t = 0; t < T; ++t) G[k * T + t] = total > 1.0 ? std::min(F[k * T + t], c[k]) : F[k * T + t];
  return lambda;
}

// constraints taken as active: per cause the times above the level and at the level; slack: the total is below one
struct Active {
  std::vector<std::vector<std::size_t>> above, tied;
  std::vector<char> positive;
  bool slack = false;
};

// the derivative at one direction h (K x T). out (K x T), d (K changes of the levels). work: scratch per cause.
struct Work {
  struct One {
    double WA = 0.0, HA = 0.0;
    std::vector<std::pair<double, double>> tv;   // tied values of h (decreasing) with their weights
    std::vector<double> P, Q;
    // change d of the level with removed area change lam, and -slope
    double d(double lam, double& slope) const {
      std::size_t lo = 0, hi = tv.size();
      while (lo < hi) {                            // largest j with area(value j) <= lam
        const std::size_t j = (lo + hi) / 2;
        if (HA - tv[j].first * WA + (P[j] - tv[j].first * Q[j]) <= lam) lo = j + 1; else hi = j;
      }
      const std::size_t j = (lo == 0 && !(WA > 0.0)) ? 1 : lo;
      const double den = WA + Q[j];
      slope = 1.0 / den;
      return (HA + P[j] - lam) / den;
    }
  };
  std::vector<One> one;
};

inline void derivative(std::size_t K, std::size_t T, const double* h, const double* w, const Active& a, double* out, double* d,
                       Work& wk) {
  std::copy(h, h + K * T, out);
  if (a.slack) {
    for (std::size_t k = 0; k < K; ++k) d[k] = h[k * T + T - 1];
    return;
  }
  wk.one.resize(K);
  bool lacking = false;
  for (std::size_t k = 0; k < K; ++k) {
    d[k] = 0.0;
    if (!a.positive[k]) continue;
    Work::One& o = wk.one[k];
    const double* hk = h + k * T;
    o.WA = 0.0;
    o.HA = 0.0;
    for (std::size_t t : a.above[k]) { o.WA += w[t]; o.HA += w[t] * hk[t]; }
    o.tv.clear();
    for (std::size_t t : a.tied[k]) o.tv.push_back({hk[t], w[t]});
    std::sort(o.tv.begin(), o.tv.end(), [](const std::pair<double, double>& x, const std::pair<double, double>& y) { return x.first > y.first; });
    o.P.assign(o.tv.size() + 1, 0.0);
    o.Q.assign(o.tv.size() + 1, 0.0);
    for (std::size_t j = 0; j < o.tv.size(); ++j) {
      o.P[j + 1] = o.P[j] + o.tv[j].second * o.tv[j].first;
      o.Q[j + 1] = o.Q[j] + o.tv[j].second;
    }
    if (!(o.WA > 0.0)) lacking = true;
    if (!(o.WA > 0.0) && o.tv.empty()) return;     // no point at or above the level: nothing to project
  }
  auto total = [&](double lam, double& slope) {
    double s = 0.0;
    slope = 0.0;
    for (std::size_t k = 0; k < K; ++k) {
      if (!a.positive[k]) continue;
      double sl;
      d[k] = wk.one[k].d(lam, sl);
      s += d[k];
      slope += sl;
    }
    return s;
  };
  double lam = 0.0, slope = 0.0, s = total(0.0, slope);
  bool free = false;                               // a cause without a point above keeps h (multiplier zero)
  if (lacking && s <= 0.0) free = true;
  else {
    // sum of the changes of the levels is convex and decreasing in lam: Newton steps reach the root
    for (int it = 0; it < 200; ++it) {
      const double step = s / slope;
      if (!(std::abs(step) > 1e-15 * (1.0 + std::abs(lam)))) break;
      lam += step;
      if (lacking && lam < 0.0) lam = 0.0;
      s = total(lam, slope);
    }
  }
  for (std::size_t k = 0; k < K; ++k) {
    double* g = out + k * T;
    if (!a.positive[k]) { for (std::size_t t = 0; t < T; ++t) g[t] = 0.0; continue; }
    if (free && !(wk.one[k].WA > 0.0)) continue;
    for (std::size_t t : a.above[k]) g[t] = d[k];
    for (std::size_t t : a.tied[k]) g[t] = std::min(g[t], d[k]);
  }
}

// quantile of type 7 (Hyndman & Fan 1996) of the values (reordered)
inline double quantile7(std::vector<double>& x, double p) {
  std::sort(x.begin(), x.end());
  const double h = (static_cast<double>(x.size()) - 1.0) * p;
  const std::size_t i = static_cast<std::size_t>(h);
  if (i + 1 >= x.size()) return x.back();
  return x[i] + (h - static_cast<double>(i)) * (x[i + 1] - x[i]);
}

// Interval of the projected curves of one subject. F, G, c from project(); draws: B x K x T estimation errors; at: nt grid
// indices of the report times; q (K x nt): the level quantile of |derivative|; returns the tolerance kappa.
inline double interval(std::size_t K, std::size_t T, std::size_t B, const double* F, const double* c, const double* draws,
                       const double* w, double gamma, double level, std::size_t nt, const std::size_t* at, double* q, int nthreads = 1) {
  const double eps = 1e-12;
  double total = -1.0;
  std::vector<double> top(K, 0.0);
  for (std::size_t k = 0; k < K; ++k) {
    for (std::size_t t = 0; t < T; ++t) top[k] = std::max(top[k], F[k * T + t]);
    total += top[k];
  }
  auto sd_of = [&](const std::function<double(std::size_t)>& x) {
    double m = 0.0, v = 0.0;
    for (std::size_t b = 0; b < B; ++b) m += x(b);
    m /= static_cast<double>(B);
    for (std::size_t b = 0; b < B; ++b) { const double e = x(b) - m; v += e * e; }
    return std::sqrt(v / (static_cast<double>(B) - 1.0));
  };
  auto h_tot = [&](std::size_t b) {
    double s = 0.0;
    for (std::size_t k = 0; k < K; ++k) s += draws[(b * K + k) * T + T - 1];
    return s;
  };
  const double s_tot = sd_of(h_tot);
  auto active = [&](double kappa, const std::vector<double>& s) {
    Active a;
    a.above.resize(K);
    a.tied.resize(K);
    a.positive.assign(K, 0);
    for (std::size_t k = 0; k < K; ++k) {
      a.positive[k] = c[k] > 0.0;
      for (std::size_t t = 0; t < T; ++t) {
        const double u = F[k * T + t] - c[k], tol = kappa * s[k * T + t] + eps;
        if (u > tol) a.above[k].push_back(t);
        else if (std::abs(u) <= tol) a.tied[k].push_back(t);
      }
    }
    a.slack = total < -(kappa * s_tot + eps);
    return a;
  };
  // the draws are independent: they are cut into one share for every thread, each with its own work space
  const int nw = static_cast<int>(std::max<std::size_t>(1, std::min<std::size_t>(static_cast<std::size_t>(std::max(nthreads, 1)), B)));
  auto each_draw = [&](const std::function<void(std::size_t, const double*, const double*)>& use, const Active& a) {
    parallel_for(nw, nw, [&](int worker) {
      Work wk;
      std::vector<double> out(K * T), d(K);
      for (std::size_t b = static_cast<std::size_t>(worker); b < B; b += static_cast<std::size_t>(nw)) {
        derivative(K, T, draws + b * K * T, w, a, out.data(), d.data(), wk);
        use(b, out.data(), d.data());
      }
    });
  };
  const std::vector<double> zero(K * T, 0.0);
  double kappa = 0.0;
  if (gamma >= 0.0) {
    // deviation of every constraint F_k(t) <= c_k from the derivative without tolerance, studentised over the draws
    const Active a0 = active(0.0, zero);
    std::vector<double> d0(B * K);
    each_draw([&](std::size_t b, const double*, const double* d) {
      for (std::size_t k = 0; k < K; ++k) d0[b * K + k] = d[k];
    }, a0);
    // standard deviation of every deviation over the draws, then the largest studentised deviation of every draw; both
    // passes run along the draws in memory order
    std::vector<double> s(K * T, 0.0), mean(K * T, 0.0), inv(K * T, 0.0), mx(B, 0.0);
    for (std::size_t b = 0; b < B; ++b)
      for (std::size_t k = 0; k < K; ++k) {
        const double* h = draws + (b * K + k) * T;
        for (std::size_t t = 0; t < T; ++t) mean[k * T + t] += h[t] - d0[b * K + k];
      }
    for (auto& x : mean) x /= static_cast<double>(B);
    for (std::size_t b = 0; b < B; ++b)
      for (std::size_t k = 0; k < K; ++k) {
        const double* h = draws + (b * K + k) * T;
        for (std::size_t t = 0; t < T; ++t) {
          const double e = h[t] - d0[b * K + k] - mean[k * T + t];
          s[k * T + t] += e * e;
        }
      }
    for (std::size_t t = 0; t < K * T; ++t) {
      s[t] = std::sqrt(s[t] / (static_cast<double>(B) - 1.0));
      inv[t] = s[t] > eps ? 1.0 / s[t] : 0.0;
    }
    for (std::size_t b = 0; b < B; ++b)
      for (std::size_t k = 0; k < K; ++k) {
        const double* h = draws + (b * K + k) * T;
        double top_b = mx[b];
        for (std::size_t t = 0; t < T; ++t) top_b = std::max(top_b, std::abs(h[t] - d0[b * K + k]) * inv[k * T + t]);
        mx[b] = top_b;
      }
    for (std::size_t b = 0; b < B; ++b) mx[b] = std::max(mx[b], std::abs(h_tot(b)) / std::max(s_tot, eps));
    kappa = quantile7(mx, 1.0 - gamma);
    const Active a = active(kappa, s);
    std::vector<double> abs_d(B * K * nt);
    each_draw([&](std::size_t b, const double* out, const double*) {
      for (std::size_t k = 0; k < K; ++k)
        for (std::size_t j = 0; j < nt; ++j) abs_d[(k * nt + j) * B + b] = std::abs(out[k * T + at[j]]);
    }, a);
    parallel_for(static_cast<int>(K * nt), nthreads, [&](int r_) {
      const std::size_t r = static_cast<std::size_t>(r_);
      std::vector<double> col(abs_d.begin() + static_cast<std::ptrdiff_t>(r * B), abs_d.begin() + static_cast<std::ptrdiff_t>((r + 1) * B));
      q[r] = quantile7(col, level);
    });
  }
  return kappa;
}

}  // namespace coherent
}  // namespace survcore
