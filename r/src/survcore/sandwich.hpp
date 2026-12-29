// survcore: robust (sandwich) variance over clusters, shared by the parametric fits.
// var_robust = H^-1 (sum_c U_c U_c') H^-1, U_c the summed (weighted) subject scores of cluster c:
// Lin DY, Wei LJ (1989), JASA 84:1074-1078, stated in Therneau & Grambsch (2000), sec. 7.2.
#ifndef SURVCORE_SANDWICH_HPP
#define SURVCORE_SANDWICH_HPP

#include <algorithm>
#include <cstddef>
#include <limits>
#include <vector>

namespace survcore {

// out (p x p, row-major) = sum_c S_c S_c^T over the m rows of S (m x p, row-major). The rows are read once, in memory order: the same sums in
// the same order as entry by entry, several times faster when S is larger than the cache.
inline void sum_outer(std::size_t m, std::size_t p, const double* S, double* out) {
  std::fill(out, out + p * p, 0.0);
  for (std::size_t c = 0; c < m; ++c) {
    const double* s = S + c * p;
    for (std::size_t a = 0; a < p; ++a) {
      const double sa = s[a];
      double* o = out + a * p;
      for (std::size_t b = a; b < p; ++b) o[b] += sa * s[b];
    }
  }
  for (std::size_t a = 0; a < p; ++a) for (std::size_t b = 0; b < a; ++b) out[a * p + b] = out[b * p + a];
}

// S: n x PP subject scores; cluster null: each subject its own cluster (C = n). U receives C x PP cluster scores.
// var_robust may be null; Hinv null (no model variance): var_robust is NaN.
inline void cluster_sandwich(int n, std::size_t PP, const double* S, const int* cluster, int C, const double* Hinv,
                             double* var_robust, std::vector<double>& U) {
  U.assign(static_cast<std::size_t>(C) * PP, 0.0);
  for (int i = 0; i < n; ++i) {
    const std::size_t c = static_cast<std::size_t>(cluster ? cluster[i] : i);
    for (std::size_t a = 0; a < PP; ++a) U[c * PP + a] += S[static_cast<std::size_t>(i) * PP + a];
  }
  if (!var_robust) return;
  if (!Hinv) { for (std::size_t j = 0; j < PP * PP; ++j) var_robust[j] = std::numeric_limits<double>::quiet_NaN(); return; }
  std::vector<double> D(static_cast<std::size_t>(C) * PP, 0.0);    // D_c = U_c H^-1
  for (int c = 0; c < C; ++c)
    for (std::size_t a = 0; a < PP; ++a) {
      double s = 0.0;
      for (std::size_t b = 0; b < PP; ++b) s += U[static_cast<std::size_t>(c) * PP + b] * Hinv[b * PP + a];
      D[static_cast<std::size_t>(c) * PP + a] = s;
    }
  sum_outer(static_cast<std::size_t>(C), PP, D.data(), var_robust);
}

}  // namespace survcore

#endif
