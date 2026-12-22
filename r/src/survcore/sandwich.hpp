// survcore: robust (sandwich) variance over clusters, shared by the parametric fits.
// var_robust = H^-1 (sum_c U_c U_c') H^-1, U_c the summed (weighted) subject scores of cluster c:
// Lin DY, Wei LJ (1989), JASA 84:1074-1078, stated in Therneau & Grambsch (2000), sec. 7.2.
#ifndef SURVCORE_SANDWICH_HPP
#define SURVCORE_SANDWICH_HPP

#include <cstddef>
#include <limits>
#include <vector>

namespace survcore {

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
  for (std::size_t a = 0; a < PP; ++a)
    for (std::size_t b = 0; b < PP; ++b) {
      double s = 0.0;
      for (int c = 0; c < C; ++c) s += D[static_cast<std::size_t>(c) * PP + a] * D[static_cast<std::size_t>(c) * PP + b];
      var_robust[a * PP + b] = s;
    }
}

}  // namespace survcore

#endif
