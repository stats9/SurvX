// survcore: simultaneous confidence band for the cumulative incidence function of one cause (Aalen-Johansen
// estimator), by the multiplier (wild bootstrap) resampling of the estimator's martingale representation.
// Delayed entry (independent left truncation) and right censoring are allowed.
//
// Sources:
//   Lin DY (1997), Statistics in Medicine 16:901-910, sec. 2: process W~(t) of the resampling (equation after eq. (3)),
//     transformed process B(t) = g(t) phi'(F(t)) W~(t) with phi(x) = log{-log(1 - x)}, weights g1 (equal precision) and
//     g2 (Hall-Wellner), sigma^2(t) = xi(t, t) / {1 - F(t)}^2 with xi from eq. (3), band phi(F) +- q / {n^{1/2} g(t)},
//     range restrictions (first and last event of the cause; equal precision further restricted to
//     c_lo <= sigma^2 / (1 + sigma^2) <= c_hi, 0.01 and 0.99 in Lin (1997); the defaults of the R interface are 0.15 and 0.85, ADR-032);
//   Beyersmann, Di Termini & Pauly (2013), Scand J Stat 40:387-402 (validity of the wild bootstrap with any
//     zero-mean, unit-variance multipliers);
//   Dobler, Beyersmann & Pauly (2017), Biometrika 104:699-711, sec. 2 and 4.1 (the same process under delayed entry,
//     with Y(u) the number under observation, and the band 1 - (1 - F)^{exp(+- q / (n^{1/2} g))}).
// Form used here: the integrand of the process is the one of area_test.hpp (the derivative of the Aalen-Johansen
// estimator with respect to the hazard increments of the event subjects, with tied times and discrete jumps handled
// exactly); in continuous time it equals the integrand of Lin (1997), {1 - F2(u)} - F1(t) for an event of the cause
// and F1(u) - F1(t) for a competing event, divided by Y(u). The variance sigma^2(t) is the conditional variance of the
// resampling process, sum over the event subjects of the squared integrand times n (Lin 1997, eq. (3) with t1 = t2 = t).
// Misprints of the printed equations (squares, upper limits, signs) are listed in docs/STEP8_DIRECT_CHECKS_DESIGN.md.
// Quantile: the ceil(B (1 - alpha))-th smallest of the B suprema.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "survcore/rounding.hpp"
#include "area_test.hpp"

namespace survcore {

struct AJBandResult {
  std::vector<double> time, F, sigma2, lower, upper;   // over the distinct event times (any cause); NaN outside the band range
  double q = std::nan("");                             // the boundary value
  double range[2] = {std::nan(""), std::nan("")};      // first and last time used
  std::vector<double> sup;                             // the B suprema
};

// type 0 = equal precision, 1 = Hall-Wellner; t1, t2 optional limits (NaN = none); multiplier as area_detail::draw_multiplier.
// Returns 0, or 3 when the band has no usable time (no event of the cause, or F never in (0, 1) on the range).
inline int aj_band(const std::vector<double>& time, const std::vector<int>& status, const std::vector<double>* entry, int cause,
                   int type, double alpha, double c_lo, double c_hi, double t1, double t2, int B, int multiplier, std::uint64_t seed, AJBandResult& out) {
  using namespace area_detail;
  const double n = static_cast<double>(time.size());
  const Group g = make_group(time, status, entry, cause);
  const std::size_t m = g.ut.size(), ne = g.st.size();
  out.time = g.ut; out.F = g.uF;
  out.sigma2.assign(m, std::nan("")); out.lower.assign(m, std::nan("")); out.upper.assign(m, std::nan(""));
  // prefix sums over the event subjects of the squared integrand: a = d - c2 F(t), d = c1 + c2 F(own time)
  std::vector<double> D(ne + 1, 0.0), E(ne + 1, 0.0), H(ne + 1, 0.0);
  for (std::size_t q = 0; q < ne; ++q) {
    const double d = g.c1[q] + g.c2F[q];
    D[q + 1] = D[q] + d * d; E[q + 1] = E[q] + d * g.c2[q]; H[q + 1] = H[q] + g.c2[q] * g.c2[q];
  }
  // first and last event time of the cause
  double tfirst = std::nan(""), tlast = std::nan("");
  {
    std::vector<double> ct;
    for (std::size_t i = 0; i < time.size(); ++i) if (status[i] == cause) ct.push_back(time[i]);
    if (ct.empty()) return 3;
    tfirst = *std::min_element(ct.begin(), ct.end()); tlast = *std::max_element(ct.begin(), ct.end());
  }
  if (!std::isnan(t1)) tfirst = std::max(tfirst, t1);
  if (!std::isnan(t2)) tlast = std::min(tlast, t2);
  std::vector<std::size_t> use, cnt(m);   // grid indices in the range
  std::vector<double> h(m, 0.0), cw(m, 0.0);   // |g phi'| and the half width factor 1 / (n^{1/2} |g|)
  for (std::size_t i = 0; i < m; ++i) {
    const double t = g.ut[i], F = g.uF[i];
    cnt[i] = nev_at(g, t);
    const double v = (D[cnt[i]] - 2.0 * F * E[cnt[i]] + F * F * H[cnt[i]]) * n;
    const double s2 = v / ((1.0 - F) * (1.0 - F));
    out.sigma2[i] = s2;
    if (!(t >= tfirst && t <= tlast) || !(F > 0.0) || !(F < 1.0) || !(s2 > 0.0) || !std::isfinite(s2)) continue;
    const double c = s2 / (1.0 + s2);
    if (type == 0 && (c < c_lo || c > c_hi)) continue;
    // |g phi'(F)|: equal precision 1 / {(1 - F) sigma}; Hall-Wellner 1 / {(1 - F)(1 + sigma^2)}
    h[i] = type == 0 ? 1.0 / ((1.0 - F) * std::sqrt(s2)) : 1.0 / ((1.0 - F) * (1.0 + s2));
    cw[i] = 1.0 / (std::sqrt(n) * h[i] * (1.0 - F) * std::fabs(std::log1p(-F)));
    use.push_back(i);
  }
  if (use.empty()) return 3;
  out.range[0] = g.ut[use.front()]; out.range[1] = g.ut[use.back()];
  out.sup.assign(static_cast<std::size_t>(B > 0 ? B : 0), 0.0);
  std::uint64_t s = seed;
  std::vector<double> P1(ne + 1), P2(ne + 1), P3(ne + 1);
  const double sn = std::sqrt(n);
  for (int b = 0; b < B; ++b) {
    P1[0] = P2[0] = P3[0] = 0.0;
    for (std::size_t q = 0; q < ne; ++q) {
      const double G = draw_multiplier(s, multiplier);
      P1[q + 1] = P1[q] + G * g.c1[q]; P2[q + 1] = P2[q] + G * g.c2[q]; P3[q + 1] = P3[q] + G * g.c2F[q];
    }
    double sup = 0.0;
    for (std::size_t i : use) {
      const double W = sn * (P1[cnt[i]] - g.uF[i] * P2[cnt[i]] + P3[cnt[i]]);
      sup = std::max(sup, std::fabs(h[i] * W));
    }
    out.sup[static_cast<std::size_t>(b)] = sup;
  }
  if (B > 0) {
    std::vector<double> srt = out.sup;
    std::sort(srt.begin(), srt.end());
    std::size_t k = static_cast<std::size_t>(ceil_near(static_cast<double>(B) * (1.0 - alpha)));
    k = std::min(std::max<std::size_t>(k, 1), srt.size());
    out.q = srt[k - 1];
    for (std::size_t i : use) {
      const double F = g.uF[i], c = out.q * cw[i];
      out.lower[i] = 1.0 - std::pow(1.0 - F, std::exp(-c));   // phi(F) - c, back-transformed: 1 - F = (1 - F-hat)^{exp(-c)}
      out.upper[i] = 1.0 - std::pow(1.0 - F, std::exp(c));
    }
  }
  return 0;
}

// ---------------------------------------------------------------------------------------------------------------
// Band for the difference of the cumulative incidence functions of two independent groups, and the test of equality of
// Kolmogorov-Smirnov type.
// Source: Lin DY (1997), Statistics in Medicine 16:901-910, sec. 2 ("two-sample problem"): D(t) = K(t)[{F1-hat(t) - F2-hat(t)} -
//   {F1(t) - F2(t)}], resampled with the independent processes of the two groups (W~ of sec. 2 for each group), test statistic
//   Q = sup_t K(t) |F1-hat(t) - F2-hat(t)|, and the band F1-hat - F2-hat +- q / K(t) with q the (1 - alpha) quantile of
//   sup_t |K(t) {W1(t) - W2(t)}|. The weight K = 1 is the one of the example of Lin (1997) (sec. 4); the weight is not a free
//   argument. Delayed entry and the multipliers: as for aj_band (Dobler, Beyersmann & Pauly 2017, sec. 4.1). The p-value is
//   (1 + #{sup* >= Q}) / (B + 1) as in area_test.hpp (extension of the resampling distribution to the test: Lin 1997 gives the
//   test but not the exact form of the p-value).
// The supremum is taken over the event times of the cause in [t1, t2] at which both groups have somebody under observation,
// the only times at which either estimate jumps.
struct AJDiffBandResult {
  std::vector<double> time, diff, lower, upper;   // over the event times of the cause (either group) in the range
  double stat = 0.0, p_value = std::nan(""), q = std::nan("");
  double range[2] = {std::nan(""), std::nan("")};
  std::vector<double> sup;
};

// t1, t2: limits (NaN = default: the larger of the two smallest entry times, or 0; the smaller of the two largest times).
// Returns 0, or 3 when no event time of the cause lies in the range with both groups under observation.
inline int aj_diff_band(const std::vector<double>& time1, const std::vector<int>& status1, const std::vector<double>* entry1,
                        const std::vector<double>& time2, const std::vector<int>& status2, const std::vector<double>* entry2,
                        int cause, double t1, double t2, double alpha, int B, int multiplier, std::uint64_t seed, AJDiffBandResult& out) {
  using namespace area_detail;
  const Group g1 = make_group(time1, status1, entry1, cause);
  const Group g2 = make_group(time2, status2, entry2, cause);
  if (std::isnan(t1)) t1 = entry1 ? std::max(g1.ent.front(), g2.ent.front()) : 0.0;
  if (std::isnan(t2)) t2 = std::min(g1.tim.back(), g2.tim.back());
  std::vector<double> nodes;
  for (std::size_t g = 0; g < 2; ++g) {
    const std::vector<double>& tm = g == 0 ? time1 : time2;
    const std::vector<int>& st = g == 0 ? status1 : status2;
    for (std::size_t i = 0; i < tm.size(); ++i) if (st[i] == cause && tm[i] >= t1 && tm[i] <= t2) nodes.push_back(tm[i]);
  }
  std::sort(nodes.begin(), nodes.end());
  nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
  std::vector<double> nd, Fa, Fb;
  std::vector<std::size_t> na, nb;
  for (double t : nodes) {
    if (!(at_risk_after(g1, t) > 0.0) || !(at_risk_after(g2, t) > 0.0)) continue;
    nd.push_back(t); Fa.push_back(F_at(g1, t)); Fb.push_back(F_at(g2, t)); na.push_back(nev_at(g1, t)); nb.push_back(nev_at(g2, t));
  }
  const std::size_t r = nd.size();
  if (r == 0) return 3;
  out.time = nd; out.diff.resize(r); out.lower.assign(r, std::nan("")); out.upper.assign(r, std::nan(""));
  out.range[0] = nd.front(); out.range[1] = nd.back();
  out.stat = 0.0;
  for (std::size_t i = 0; i < r; ++i) { out.diff[i] = Fa[i] - Fb[i]; out.stat = std::max(out.stat, std::fabs(out.diff[i])); }
  out.sup.assign(static_cast<std::size_t>(B > 0 ? B : 0), 0.0);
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
        P1[q + 1] = P1[q] + G * g.c1[q]; P2[q + 1] = P2[q] + G * g.c2[q]; P3[q + 1] = P3[q] + G * g.c2F[q];
      }
    }
    double sup = 0.0;
    for (std::size_t i = 0; i < r; ++i) {
      const double W1 = P1a[na[i]] - Fa[i] * P2a[na[i]] + P3a[na[i]];
      const double W2 = P1b[nb[i]] - Fb[i] * P2b[nb[i]] + P3b[nb[i]];
      sup = std::max(sup, std::fabs(W1 - W2));
    }
    out.sup[static_cast<std::size_t>(b)] = sup;
    if (sup >= out.stat) ++ge;
  }
  if (B > 0) {
    out.p_value = (1.0 + static_cast<double>(ge)) / (static_cast<double>(B) + 1.0);
    std::vector<double> srt = out.sup;
    std::sort(srt.begin(), srt.end());
    std::size_t k = static_cast<std::size_t>(ceil_near(static_cast<double>(B) * (1.0 - alpha)));
    k = std::min(std::max<std::size_t>(k, 1), srt.size());
    out.q = srt[k - 1];
    for (std::size_t i = 0; i < r; ++i) { out.lower[i] = std::max(-1.0, out.diff[i] - out.q); out.upper[i] = std::min(1.0, out.diff[i] + out.q); }
  }
  return 0;
}

}  // namespace survcore
