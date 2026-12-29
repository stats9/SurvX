// survcore: kernel-smoothed hazard rate from the Nelson-Aalen increments.
//
//   h(x) = sum_j b^-1 K_x((x - t_j) / b) dH_j,   dH_j = d_j / Y_j
//   Var h(x) = sum_j b^-2 K_x((x - t_j) / b)^2 d_j / Y_j^2
// (Ramlau-Hansen 1983, Ann Stat 11:453-466; as given in Klein & Moeschberger 2003, eqs. (6.2.4)-(6.2.5)).
// K is the Epanechnikov kernel (eq. (6.2.2) there); near the ends of the
// follow-up, x < b or x > R - b with R the largest event time, the boundary kernels of Mueller and
// Wang (1994, Biometrics 50:61-76, estimator (2.2) with the kernels of (2.3), here with a constant bandwidth b(x) = b) keep the
// estimate free of the bias of the plain kernel; the Epanechnikov boundary kernel is the one of their Table 1 (mu = 1):
//   K_+(q, z) = 12 (1+q)^-4 (z+1) [z(1-2q) + (3q^2-2q+1)/2],  -1 <= z <= q,  q = x/b,
// (checked numerically as well: integral 1 and first moment 0 on [-1, q] for every q in [0, 1]; equal to K at q = 1),
// and K_-(q, z) = K_+(q, -z) at the right end, q = (R - x)/b (their eq. (2.3)). The bandwidth minimises the least-squares cross-validation criterion
// of Patil (1993, Ann Stat 21:1792-1810) on [0, tau], where the risk set is not small; of its local
// minima the largest is taken (Hall & Marron 1991, sec. 2.3, p. 249, shown there for the least-squares cross-validation
// of the kernel density estimator; Patil's criterion has the same least-squares form for the hazard; extension, ADR-022,
// Monte Carlo in validation/hazard_bandwidth/).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace survcore {

inline double epan(double z) { return std::fabs(z) <= 1.0 ? 0.75 * (1.0 - z * z) : 0.0; }

// left boundary kernel; for the right end call with -z
inline double epan_boundary(double z, double q) {
  if (q >= 1.0) return epan(z);
  if (z < -1.0 || z > q) return 0.0;
  const double c = 12.0 / std::pow(1.0 + q, 4);
  return c * (z + 1.0) * (z * (1.0 - 2.0 * q) + (3.0 * q * q - 2.0 * q + 1.0) / 2.0);
}

// kernel weight of an event at t for the estimate at x with bandwidth b; R = right end of support
inline double kernel_weight(double x, double t, double b, double R, bool boundary) {
  const double z = (x - t) / b;
  if (!boundary) return epan(z);
  if (x < b) return epan_boundary(z, x / b);
  if (x > R - b) return epan_boundary(-z, (R - x) / b);
  return epan(z);
}

// et: distinct event times, d: events, Y: number at risk (length m). Estimates at the grid x (length nx).
inline void kernel_hazard(int m, const double* et, const double* d, const double* Y, double b, bool boundary,
                          int nx, const double* x, double* out_h, double* out_se) {
  const double R = m ? et[m - 1] : 0.0, reach = b * (1.0 + 1e-9);       // no weight beyond one bandwidth; kernel_weight() decides at its end
  for (int i = 0; i < nx; ++i) {
    double h = 0.0, v = 0.0;
    for (int j = static_cast<int>(std::lower_bound(et, et + m, x[i] - reach) - et); j < m && et[j] <= x[i] + reach; ++j) {
      const double k = kernel_weight(x[i], et[j], b, R, boundary);
      if (k == 0.0) continue;
      h += k * d[j] / Y[j];
      v += k * k * d[j] / (Y[j] * Y[j]);
    }
    out_h[i] = h / b;
    if (out_se) out_se[i] = std::sqrt(v) / b;
  }
}

// End of the region where the hazard is estimated reliably: the last event time at which at least
// max(10, 10% of the initial risk set) subjects are at risk. Beyond it the estimate rests on a
// handful of subjects; the cross-validation and the default plotting range stop there, as in the
// weighted criterion of Patil (1993), whose weight function vanishes in the right tail.
inline double hazard_support_end(int m, const double* et, const double* Y) {
  const double need = std::fmax(10.0, 0.1 * Y[0]);
  double end = et[0];
  for (int j = 0; j < m; ++j) if (Y[j] >= need) end = et[j];
  return end;
}

// The kernel estimate at a sequence of non-decreasing points in O(m + number of points) operations. Every kernel used here is a
// polynomial of degree 2 in z = (x - t_j)/b on its support, c0 + c1 z + c2 z^2, so that
//   sum_j K((x - t_j)/b) a_j = c0 S0 + c1 (x S0 - S1)/b + c2 (x^2 S0 - 2 x S1 + S2)/b^2,   S_r = sum_{j in window} t_j^r a_j,
// and S_r is a difference of two cumulative sums (algebra of the definition, no other estimator). Times are in units of R.
// Used for the criterion only, where the rounding (relative 5e-10 at most in 2398 data sets, the same bandwidth in every one) is far
// below the differences between bandwidths; the estimate itself is summed directly.
class KernelSums {
 public:
  KernelSums(int m, const double* et, const double* d, const double* Y) : m_(m), et_(et), R_(et[m - 1]), s_(3 * (static_cast<std::size_t>(m) + 1), 0.0) {
    for (int j = 0; j < m; ++j) {
      const double a = d[j] / Y[j], u = et[j] / R_;
      s_[3 * j + 3] = s_[3 * j] + a; s_[3 * j + 4] = s_[3 * j + 1] + a * u; s_[3 * j + 5] = s_[3 * j + 2] + a * u * u;
    }
  }
  void start() { lo_ = hi_ = 0; }
  // sum_j K((x - t_j)/b) a_j; x must not decrease between two calls of start()
  double at(double x, double b, bool boundary) {
    while (lo_ < m_ && et_[lo_] < x - b) ++lo_;
    while (hi_ < m_ && et_[hi_] <= x + b) ++hi_;
    double c0 = 0.75, c1 = 0.0, c2 = -0.75;
    if (boundary && (x < b || x > R_ - b)) {
      const bool left = x < b;
      const double q = left ? x / b : (R_ - x) / b, c = 12.0 / std::pow(1.0 + q, 4), e = (3.0 * q * q - 2.0 * q + 1.0) / 2.0;
      c0 = c * e; c1 = c * (1.0 - 2.0 * q + e) * (left ? 1.0 : -1.0); c2 = c * (1.0 - 2.0 * q);      // (z + 1){z(1 - 2q) + e}
    }
    const double *p = &s_[3 * static_cast<std::size_t>(lo_)], *q = &s_[3 * static_cast<std::size_t>(hi_)];
    const double S0 = q[0] - p[0], S1 = q[1] - p[1], S2 = q[2] - p[2], u = x / R_, g = R_ / b;
    return c0 * S0 + c1 * g * (u * S0 - S1) + c2 * g * g * (u * u * S0 - 2.0 * u * S1 + S2);
  }

 private:
  int m_;
  const double* et_;
  double R_;
  std::vector<double> s_;
  int lo_ = 0, hi_ = 0;
};

// least-squares cross-validation criterion of Patil (1993) at bandwidth b on [0, tau]:
//   CV(b) = int_0^tau h_b(x)^2 dx - 2 sum_{t_i <= tau} h_b^(-i)(t_i) dH_i,
// where h_b^(-i) leaves out the events at t_i (the tied events at t_i other than one are kept:
// weight (d_i - 1)/d_i). The integral by the trapezoidal rule on 401 points.
inline double hazard_cv(KernelSums& sums, int m, const double* et, const double* d, const double* Y, double b, bool boundary, double tau) {
  const double R = et[m - 1];
  const int ng = 401;
  double integral = 0.0, x0 = 0.0, h0 = 0.0;
  sums.start();
  for (int i = 0; i < ng; ++i) {
    const double x = tau * i / (ng - 1), h = sums.at(x, b, boundary) / b;
    if (i) integral += 0.5 * (h * h + h0 * h0) * (x - x0);
    x0 = x; h0 = h;
  }
  double cross = 0.0;
  sums.start();
  for (int i = 0; i < m && et[i] <= tau; ++i) {
    const double a = d[i] / Y[i], own = kernel_weight(et[i], et[i], b, R, boundary) * a / d[i];      // one event of t_i is left out
    cross += (sums.at(et[i], b, boundary) - own) / b * a;
  }
  return integral - 2.0 * cross;
}

// Bandwidth: 40 values log-spaced from tau/50 to tau/2; the largest local minimiser of the CV
// criterion, which is far more stable than the global minimiser (Hall & Marron 1991, J R Stat Soc B
// 53:245-252).
inline double hazard_bandwidth(int m, const double* et, const double* d, const double* Y, bool boundary) {
  const double tau = hazard_support_end(m, et, Y);
  if (!(tau > 0.0) || m < 3) return tau > 0.0 ? tau / 4.0 : 1.0;
  const int nb = 40;
  KernelSums sums(m, et, d, Y);
  std::vector<double> bs(nb), cv(nb);
  for (int i = 0; i < nb; ++i) { bs[i] = tau / 50.0 * std::pow(25.0, i / (nb - 1.0)); cv[i] = hazard_cv(sums, m, et, d, Y, bs[i], boundary, tau); }
  int best = -1;
  for (int i = 0; i < nb; ++i) {
    if (!std::isfinite(cv[i])) continue;
    const bool left = i == 0 || !std::isfinite(cv[i - 1]) || cv[i] <= cv[i - 1];
    const bool right = i == nb - 1 || !std::isfinite(cv[i + 1]) || cv[i] <= cv[i + 1];
    if (left && right) best = i;
  }
  return best >= 0 ? bs[best] : tau / 4.0;
}

}  // namespace survcore
