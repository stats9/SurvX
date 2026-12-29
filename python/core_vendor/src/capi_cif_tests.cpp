// SurvX: C API of the Pepe-Mori tests and of the fixed-time test (survcore/cif_tests.hpp).
#include "survcore/survcore.h"

#include <cmath>
#include <vector>

#include "survcore/cif_tests.hpp"

using namespace survcore;

extern "C" {

int sc_pepe_mori(int n, const double* time, const int* status, const int* group, int cause, double tau, int weight, int type,
                 double* out) try {
  if (n < 2 || !time || !status || !group || !out || cause < 1 || weight < 0 || weight > 2 || type < 0 || type > 1) return -1;
  std::vector<double> tm[2];
  std::vector<int> st[2];
  double mx[2] = {-INFINITY, -INFINITY};
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(time[i]) || time[i] < 0.0) return -2;
    if (status[i] < 0 || (group[i] != 0 && group[i] != 1)) return -2;
    const int g = group[i];
    tm[g].push_back(time[i]); st[g].push_back(status[i]);
    mx[g] = std::fmax(mx[g], time[i]);
  }
  if (tm[0].empty() || tm[1].empty()) return -4;
  // tau: default the smaller of the two largest observation times (Pintilie 2006, appendix B.3.2), so that someone is
  // under observation in both groups on [0, tau) as Theorem 1 requires (y(tau) > 0); a larger tau is refused
  const double tmax = std::fmin(mx[0], mx[1]);
  if (std::isnan(tau)) tau = tmax;
  if (!std::isfinite(tau) || !(tau > 0.0)) return -2;
  if (tau > tmax) return -3;
  PepeMoriResult r;
  if (!pepe_mori(tm, st, cause, tau, weight, type, r)) return -5;
  out[0] = r.stat; out[1] = r.var; out[2] = r.z; out[3] = r.z * r.z; out[4] = r.p; out[5] = r.tau; out[6] = r.area;
  return 0;
} catch (...) { return -9; }

int sc_fixed_time_chisq(int K, const double* theta, const double* v, double* out) try {
  if (K < 2 || !theta || !v || !out) return -1;
  double chisq = 0.0, p = 0.0;
  if (!fixed_time_chisq(K, theta, v, chisq, p)) return -2;
  out[0] = chisq; out[1] = static_cast<double>(K - 1); out[2] = p;
  return 0;
} catch (...) { return -9; }

}  // extern "C"
