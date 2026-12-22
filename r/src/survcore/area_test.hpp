// survcore: two-sample test of equality of the cumulative incidence of one cause based on the area
// between the Aalen-Johansen curves, with a wild bootstrap null distribution; independent left
// truncation (delayed entry) and right censoring are allowed.
//
// Source: Mack, Ditzhaus, Munko & Pauly (2026), "Inference for competing risks based on area between
// curves statistics", arXiv:2601.16368 (preprint, not peer reviewed at the time of writing):
//   statistic     T = sqrt(n) * integral_{t1}^{t2} | F1(t) - F2(t) | dt,  n = n1 + n2   (their eq. 6),
//   null limit    integral |U(t)| dt with U a centred Gaussian process (their Theorem 2),
//   bootstrap     the same functional of the wild bootstrap processes V_j(t) = sum_i G_i [ ... ] with
//                 multipliers G_i independent of the data, E G = 0, Var G = 1, E G^4 < infinity
//                 (their Theorems 4-6, after Dobler, Beyersmann & Pauly 2017, Biometrika 104:699-711, eq. (3.1):
//                 the wild bootstrap of the Aalen-Johansen process with i.i.d. multipliers on the counting-process terms).
// The integrand of the bootstrap process is the influence function of the Aalen-Johansen estimator
// (Andersen et al. 1993, sec. IV.4.2) with the counting process increment dN_i of subject i in place of
// the martingale increment dM_i, as in the paper: for an event of subject i at time u (cause c),
//   a_i(t) = S(u-) 1{c = k} / Y(u)  -  ( F(t) - F(u) ) / ( Y(u) (1 - dLambda(u)) ),   t >= u,
// which is the derivative of F_k(t) with respect to the hazard increments used for the variance in
// nonparametric.hpp (for continuous time it equals the integrand printed in the paper).
// The causes other than k are pooled as one competing event; the groups are two.
// Not implemented: the small-sample rescaling of the multipliers by (1 + r_n) reported in the paper
// (formula not verified against the source); more than two groups.
// P-value: (1 + #{T* >= T}) / (B + 1), the Monte Carlo p-value of the bootstrap statistics (the paper
// uses the (1 - alpha) quantile of T*, which is the same test).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "compare.hpp"
#include "summaries.hpp"

namespace survcore {

namespace area_detail {

// one group: Aalen-Johansen jumps of cause k and the per-subject coefficients of the influence
struct Group {
  std::vector<double> ut, uF;            // distinct event times (any cause) and F_k just after them
  std::vector<double> st, c1, c2, c2F;   // event subjects in time order: time, c1, c2 and c2 * F_k(own time)
  std::vector<double> ent, tim;          // sorted entry and observation times (for the risk-set check)
  bool has_entry = false;
};

inline Group make_group(const std::vector<double>& time, const std::vector<int>& status,
                        const std::vector<double>* entry, int cause) {
  Group g;
  const std::size_t n = time.size();
  g.has_entry = entry != nullptr;
  g.tim = time; std::sort(g.tim.begin(), g.tim.end());
  if (entry) { g.ent = *entry; std::sort(g.ent.begin(), g.ent.end()); }
  std::vector<std::size_t> ord(n);
  for (std::size_t i = 0; i < n; ++i) ord[i] = i;
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
  double S = 1.0, F = 0.0, left = 0.0;
  std::size_t ne = 0;
  for (std::size_t i = 0; i < n;) {
    const double t = time[ord[i]];
    double dall = 0.0, dk = 0.0;
    std::size_t j = i;
    for (; j < n && time[ord[j]] == t; ++j) {
      if (status[ord[j]] >= 1) { dall += 1.0; if (status[ord[j]] == cause) dk += 1.0; }
    }
    double Y;
    if (entry) { while (ne < n && g.ent[ne] < t) ++ne; Y = static_cast<double>(ne) - left; }
    else Y = static_cast<double>(n) - left;
    if (dall > 0.0 && Y > 0.0) {
      const double Sb = S;                              // S(u-)
      F += Sb * dk / Y;                                 // Aalen & Johansen (1978)
      const bool full = !(Y > dall);
      const double Gj = full ? 0.0 : Y / (Y - dall);    // 1 / (1 - dLambda(u))
      for (std::size_t q = i; q < j; ++q) {
        if (status[ord[q]] < 1) continue;
        const double c1 = (status[ord[q]] == cause ? Sb : 0.0) / Y;
        const double c2 = Gj / Y;
        g.st.push_back(t); g.c1.push_back(c1); g.c2.push_back(c2); g.c2F.push_back(c2 * F);
      }
      S *= 1.0 - dall / Y;
      g.ut.push_back(t); g.uF.push_back(F);
    }
    left += static_cast<double>(j - i);
    i = j;
  }
  return g;
}

inline double F_at(const Group& g, double s) {
  const std::size_t k = static_cast<std::size_t>(std::upper_bound(g.ut.begin(), g.ut.end(), s) - g.ut.begin());
  return k ? g.uF[k - 1] : 0.0;
}
inline std::size_t nev_at(const Group& g, double s) {       // event subjects with time <= s
  return static_cast<std::size_t>(std::upper_bound(g.st.begin(), g.st.end(), s) - g.st.begin());
}
// subjects under observation just after s: entry <= s < time
inline double at_risk_after(const Group& g, double s) {
  const double ne = g.has_entry ? static_cast<double>(std::upper_bound(g.ent.begin(), g.ent.end(), s) - g.ent.begin())
                                : static_cast<double>(g.tim.size());
  const double nt = static_cast<double>(std::upper_bound(g.tim.begin(), g.tim.end(), s) - g.tim.begin());
  return ne - nt;
}

// multipliers: 0 standard normal, 1 Rademacher, 2 centred Poisson(1) (E G = 0, Var G = 1)
inline double draw_multiplier(std::uint64_t& s, int type) {
  if (type == 1) return draw_index(s, 2) == 0 ? -1.0 : 1.0;
  const double N = 1073741824.0;                          // 2^30
  const double u = (static_cast<double>(draw_index(s, static_cast<std::size_t>(N))) + 0.5) / N;
  if (type == 0) return qnorm_p(u);
  double p = std::exp(-1.0), cum = p;                    // Poisson(1) by inversion
  int k = 0;
  while (u > cum && k < 60) { ++k; p /= k; cum += p; }
  return static_cast<double>(k) - 1.0;
}

}  // namespace area_detail

struct AreaTestResult {
  double stat = 0.0;                // T
  double p_value = 1.0;
  std::vector<double> boot;         // T* of every replication
};

// time/status/entry per group (status 0 censored, 1..K causes); cause = the cause of interest.
// Requires at least one subject under observation just after every node of [t1, t2); returns false when not.
inline bool area_test(const std::vector<double>& time1, const std::vector<int>& status1, const std::vector<double>* entry1,
                      const std::vector<double>& time2, const std::vector<int>& status2, const std::vector<double>* entry2,
                      int cause, double t1, double t2, int B, int multiplier, std::uint64_t seed, AreaTestResult& out) {
  using namespace area_detail;
  const Group g1 = make_group(time1, status1, entry1, cause);
  const Group g2 = make_group(time2, status2, entry2, cause);
  std::vector<double> nodes;
  nodes.push_back(t1);
  for (const Group* g : {&g1, &g2})
    for (double u : g->ut) if (u > t1 && u < t2) nodes.push_back(u);
  std::sort(nodes.begin(), nodes.end());
  nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
  const std::size_t r = nodes.size();
  std::vector<double> width(r), Fa(r), Fb(r);
  std::vector<std::size_t> na(r), nb(r);
  for (std::size_t i = 0; i < r; ++i) {
    width[i] = (i + 1 < r ? nodes[i + 1] : t2) - nodes[i];
    if (!(at_risk_after(g1, nodes[i]) > 0.0) || !(at_risk_after(g2, nodes[i]) > 0.0)) return false;
    Fa[i] = F_at(g1, nodes[i]); Fb[i] = F_at(g2, nodes[i]);
    na[i] = nev_at(g1, nodes[i]); nb[i] = nev_at(g2, nodes[i]);
  }
  const double sn = std::sqrt(static_cast<double>(time1.size() + time2.size()));
  double area = 0.0;
  for (std::size_t i = 0; i < r; ++i) area += std::fabs(Fa[i] - Fb[i]) * width[i];
  out.stat = sn * area;
  out.boot.assign(static_cast<std::size_t>(B > 0 ? B : 0), 0.0);
  std::uint64_t s = seed;
  const std::size_t m1 = g1.st.size(), m2 = g2.st.size();
  std::vector<double> P1a(m1 + 1), P2a(m1 + 1), P3a(m1 + 1), P1b(m2 + 1), P2b(m2 + 1), P3b(m2 + 1);
  std::size_t ge = 0;
  for (int b = 0; b < B; ++b) {
    for (int grp = 0; grp < 2; ++grp) {
      const Group& g = grp == 0 ? g1 : g2;
      std::vector<double>& P1 = grp == 0 ? P1a : P1b;
      std::vector<double>& P2 = grp == 0 ? P2a : P2b;
      std::vector<double>& P3 = grp == 0 ? P3a : P3b;
      P1[0] = P2[0] = P3[0] = 0.0;
      for (std::size_t q = 0; q < g.st.size(); ++q) {
        const double G = draw_multiplier(s, multiplier);
        P1[q + 1] = P1[q] + G * g.c1[q];
        P2[q + 1] = P2[q] + G * g.c2[q];
        P3[q + 1] = P3[q] + G * g.c2F[q];
      }
    }
    double ar = 0.0;
    for (std::size_t i = 0; i < r; ++i) {
      const double W1 = P1a[na[i]] - Fa[i] * P2a[na[i]] + P3a[na[i]];
      const double W2 = P1b[nb[i]] - Fb[i] * P2b[nb[i]] + P3b[nb[i]];
      ar += std::fabs(W1 - W2) * width[i];
    }
    const double tb = sn * ar;
    out.boot[static_cast<std::size_t>(b)] = tb;
    if (tb >= out.stat) ++ge;
  }
  out.p_value = B > 0 ? (1.0 + static_cast<double>(ge)) / (static_cast<double>(B) + 1.0) : std::nan("");
  return true;
}

}  // namespace survcore
