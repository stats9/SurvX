// SurvX: C API of separable effects (survcore/separable.hpp).
#include "survcore/survcore.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "survcore/separable.hpp"

using namespace survcore;

namespace {
// two times that differ by rounding error only (rule of time_fix(), expand.hpp: the gap is at most sqrt(machine precision) of the larger one):
// the end points of a grid such as 0.1, 0.2, ... and the recorded times are the results of different operations
bool same_time(double a, double b) { return std::fabs(a - b) <= 1.4901161193847656e-08 * std::fmax(std::fabs(a), std::fabs(b)); }
bool finite_all(const double* x, std::size_t m) {
  for (std::size_t i = 0; i < m; ++i) if (!std::isfinite(x[i])) return false;
  return true;
}
// checks of the arrays shared by the two functions, and the input of the estimator
int sep_check(int nrow, int nsub, int nk, const int* sub, const int* k, const int* y, const int* d, const int* c, const int* a, int py, const double* Xy,
              const double* Xy0, const double* Xy1, int pd, const double* Xd, const double* Xd0, const double* Xd1, int pc, const double* Xc,
              const double* Xc0, const double* Xc1, int pa, const double* Xa, const double* w, int method, const double* tsens, SepInput& in) {
  if (nrow < 1 || nsub < 1 || nk < 1 || py < 1 || pd < 1 || pc < 0 || pa < 0) return -1;
  if (method < 0 || method > 3) return -1;
  if (!sub || !k || !y || !d || !c || !a || !Xy || !Xy0 || !Xy1 || !Xd || !Xd0 || !Xd1) return -1;
  if (pc > 0 && (!Xc || !Xc0 || !Xc1)) return -1;
  if (pa > 0 && !Xa) return -1;
  if (tsens && (method == 1 || method == 2)) return -1;
  const std::size_t R = static_cast<std::size_t>(nrow), S = static_cast<std::size_t>(nsub), K = static_cast<std::size_t>(nk);
  const std::size_t G = S * K;
  for (std::size_t i = 0; i < S; ++i) if (a[i] != 0 && a[i] != 1) return -2;
  for (std::size_t r = 0; r < R; ++r) {
    if (sub[r] < 0 || sub[r] >= nsub || k[r] < 0 || k[r] >= nk) return -2;
    if ((c[r] != 0 && c[r] != 1) || (d[r] != 0 && d[r] != 1) || (y[r] != 0 && y[r] != 1)) return -2;
  }
  if (!finite_all(Xy, R * py) || !finite_all(Xy0, G * py) || !finite_all(Xy1, G * py)) return -2;
  if (!finite_all(Xd, R * pd) || !finite_all(Xd0, G * pd) || !finite_all(Xd1, G * pd)) return -2;
  if (pc > 0 && (!finite_all(Xc, R * pc) || !finite_all(Xc0, G * pc) || !finite_all(Xc1, G * pc))) return -2;
  if (pa > 0 && !finite_all(Xa, S * pa)) return -2;
  if (tsens && !finite_all(tsens, 2 * G)) return -2;
  if (w) {
    double tot = 0.0;
    for (std::size_t i = 0; i < S; ++i) { if (!std::isfinite(w[i]) || !(w[i] >= 0.0)) return -2; tot += w[i]; }
    if (!(tot > 0.0)) return -2;
  }
  // person-interval structure (Appendix E of Stensrud et al. 2021): the intervals of a subject are 0..m without gaps or repeats,
  // and only the last one may carry an event or censoring
  std::vector<int> nrows(S, 0), kmax(S, -1);
  std::vector<unsigned char> seen(G, 0);
  for (std::size_t r = 0; r < R; ++r) {
    const std::size_t i = static_cast<std::size_t>(sub[r]), q = i * K + static_cast<std::size_t>(k[r]);
    if (seen[q]) return -3;
    seen[q] = 1; ++nrows[i];
    if (k[r] > kmax[i]) kmax[i] = k[r];
  }
  for (std::size_t i = 0; i < S; ++i) if (nrows[i] != kmax[i] + 1) return -3;
  // a subject whose rows stop before the last interval must stop with an event or censoring
  bool censored = false;
  std::vector<unsigned char> ended(S, 0);
  for (std::size_t r = 0; r < R; ++r) {
    const bool ends = c[r] == 1 || d[r] == 1 || y[r] == 1;
    if (ends && k[r] != kmax[static_cast<std::size_t>(sub[r])]) return -3;
    if (ends) ended[static_cast<std::size_t>(sub[r])] = 1;
    if (c[r] == 1) censored = true;
  }
  for (std::size_t i = 0; i < S; ++i) if (nrows[i] > 0 && !ended[i] && kmax[i] != nk - 1) return -3;
  if (method != 1 && censored && pc == 0) return -4;

  in.nrow = R; in.nsub = S; in.nk = K;
  in.sub = sub; in.k = k; in.y = y; in.d = d; in.c = c; in.a = a;
  in.py = static_cast<std::size_t>(py); in.pd = static_cast<std::size_t>(pd); in.pc = static_cast<std::size_t>(pc);
  in.Xy = Xy; in.Xy0 = Xy0; in.Xy1 = Xy1; in.Xd = Xd; in.Xd0 = Xd0; in.Xd1 = Xd1; in.Xc = Xc; in.Xc0 = Xc0; in.Xc1 = Xc1;
  in.pa = static_cast<std::size_t>(pa); in.Xa = Xa;
  in.w = w;
  in.t = tsens;
  return 0;
}
}  // namespace

int sc_sep_discrete(int nrow, int nsub, int nk, const int* sub, const int* k, const int* y, const int* d, const int* c,
                    const int* a, int py, const double* Xy, const double* Xy0, const double* Xy1, int pd, const double* Xd,
                    const double* Xd0, const double* Xd1, int pc, const double* Xc, const double* Xc0, const double* Xc1,
                    int pa, const double* Xa, const double* w, int method, double* cif, double* coef_y, double* coef_d, double* coef_c,
                    double* coef_a, int* iterations, double* wmax, const double* tsens) try {
  if (!cif || !coef_y || !coef_d) return -1;
  SepInput in;
  const int rc = sep_check(nrow, nsub, nk, sub, k, y, d, c, a, py, Xy, Xy0, Xy1, pd, Xd, Xd0, Xd1, pc, Xc, Xc0, Xc1, pa, Xa, w, method, tsens, in);
  if (rc != 0) return rc;
  SepModels m;
  sep_models(in, method, nullptr, nullptr, nullptr, nullptr, m);
  return sep_estimate(in, m, method, cif, coef_y, coef_d, pc > 0 ? coef_c : nullptr, pa > 0 ? coef_a : nullptr, iterations, wmax);
} catch (...) { return -9; }

// Bootstrap of the estimates (Efron & Tibshirani 1993, An Introduction to the Bootstrap, ch. 6): a subject drawn m times has the frequency weight m.
int sc_sep_boot(int nrow, int nsub, int nk, const int* sub, const int* k, const int* y, const int* d, const int* c, const int* a, int py,
                const double* Xy, const double* Xy0, const double* Xy1, int pd, const double* Xd, const double* Xd0, const double* Xd1, int pc,
                const double* Xc, const double* Xc0, const double* Xc1, int pa, const double* Xa, const double* w, int method, const double* tsens,
                const double* start_y, const double* start_d, const double* start_c, const double* start_a, int nb, const int* count, double* cif,
                int* rcs) try {
  if (nb < 1 || !count || !cif || !rcs) return -1;
  SepInput in;
  const int rc = sep_check(nrow, nsub, nk, sub, k, y, d, c, a, py, Xy, Xy0, Xy1, pd, Xd, Xd0, Xd1, pc, Xc, Xc0, Xc1, pa, Xa, w, method, tsens, in);
  if (rc != 0) return rc;
  const std::size_t S = in.nsub, size = (method == 0 ? 12u : 4u) * in.nk;
  for (std::size_t q = 0; q < static_cast<std::size_t>(nb) * S; ++q) if (count[q] < 0) return -2;
  SepModels m;
  sep_models(in, method, start_y, start_d, start_c, start_a, m);
  std::vector<double> wb(S), by(in.py), bd(in.pd), bc(in.pc);
  in.w = wb.data();
  for (int b = 0; b < nb; ++b) {
    double tot = 0.0;
    for (std::size_t i = 0; i < S; ++i) tot += wb[i] = (w ? w[i] : 1.0) * count[static_cast<std::size_t>(b) * S + i];
    double* out = cif + static_cast<std::size_t>(b) * size;
    rcs[b] = tot > 0.0 ? sep_estimate(in, m, method, out, by.data(), bd.data(), pc > 0 ? bc.data() : nullptr, nullptr, nullptr, nullptr) : -2;
    if (rcs[b] != 0) for (std::size_t q = 0; q < size; ++q) out[q] = std::numeric_limits<double>::quiet_NaN();
  }
  return 0;
} catch (...) { return -9; }

// Person-interval layout of Stensrud et al. (2021), Lifetime Data Anal 27:588-631, Appendix E: within an interval censoring comes
// first, then the competing event, then the event of interest; follow-up ends with the last interval. Bookkeeping only.
int sc_sep_expand(int n, const double* time, const int* status, int cause, int nb, const double* breaks, int cap, int* sub, int* k,
                  int* y, int* d, int* c, int* nrow) try {
  if (n < 1 || nb < 2 || cause < 1 || cap < 0 || !time || !status || !breaks || !nrow) return -1;
  if (cap > 0 && (!sub || !k || !y || !d || !c)) return -1;
  for (int j = 0; j < nb; ++j) if (!std::isfinite(breaks[j])) return -2;
  if (!(breaks[0] >= 0.0)) return -2;
  for (int j = 1; j < nb; ++j) if (!(breaks[j] > breaks[j - 1])) return -2;
  const int nk = nb - 1;
  std::vector<int> last(static_cast<std::size_t>(n));
  long total = 0;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(time[i]) || time[i] < breaks[0] || status[i] < 0) return -2;
    int j = nk;                                            // nk: beyond the last interval
    for (int q = 0; q < nk; ++q) if (time[i] <= breaks[q + 1] || same_time(time[i], breaks[q + 1])) { j = q; break; }
    // censored exactly at the end of interval j: observed free of both events through interval j, censored in interval j + 1
    if (j < nk && status[i] == 0 && same_time(time[i], breaks[j + 1])) ++j;
    last[static_cast<std::size_t>(i)] = j;
    total += (j == nk) ? nk : j + 1;
  }
  if (total > 2147483647L) return -1;
  *nrow = static_cast<int>(total);
  if (cap == 0) return 0;
  if (cap < total) return -1;
  int r = 0;
  for (int i = 0; i < n; ++i) {
    const int j = last[static_cast<std::size_t>(i)], m = (j == nk) ? nk : j + 1;
    for (int q = 0; q < m; ++q, ++r) {
      sub[r] = i; k[r] = q; y[r] = 0; d[r] = 0; c[r] = 0;
      if (q == j) {
        if (status[i] == 0) c[r] = 1;
        else if (status[i] == cause) y[r] = 1;
        else d[r] = 1;
      }
    }
  }
  return 0;
} catch (...) { return -9; }

// Rows of time-varying covariates in force at the start of each interval: L_j of the person-interval layout of Stensrud et al.
// (2021), Appendix E (temporal order C_k, D_k, Y_k, L_k: the hazards of interval j are conditional on the covariates measured up to
// its start). Bookkeeping only.
int sc_sep_cover(int nr, const int* id, const double* start, const double* stop, int nsub, int nb, const double* breaks, int* row) try {
  if (nr < 1 || nsub < 1 || nb < 2 || !id || !start || !stop || !breaks || !row) return -1;
  for (int j = 0; j < nb; ++j) if (!std::isfinite(breaks[j])) return -2;
  for (int j = 1; j < nb; ++j) if (!(breaks[j] > breaks[j - 1])) return -2;
  for (int r = 0; r < nr; ++r) {
    if (!std::isfinite(start[r]) || !std::isfinite(stop[r]) || !(stop[r] > start[r])) return -2;
    if (id[r] < 0 || id[r] >= nsub) return -2;
  }
  const int nk = nb - 1;
  std::vector<int> first(static_cast<std::size_t>(nsub), -1), last(static_cast<std::size_t>(nsub), -1);
  for (int r = 0; r < nr; ++r) {
    const std::size_t i = static_cast<std::size_t>(id[r]);
    if (r > 0 && id[r] < id[r - 1]) return -3;                     // rows grouped by subject, codes non-decreasing
    if (first[i] < 0) { first[i] = r; if (start[r] > breaks[0]) return -3; }
    else if (!same_time(start[r], stop[r - 1])) return -3;                   // contiguous rows
    last[i] = r;
  }
  for (int i = 0; i < nsub; ++i) {
    const std::size_t ii = static_cast<std::size_t>(i);
    if (first[ii] < 0) return -3;                                  // a subject without rows
    int r = first[ii];
    for (int j = 0; j < nk; ++j) {
      while (r < last[ii] && (!(breaks[j] < stop[r]) || same_time(breaks[j], stop[r]))) ++r;   // the row with start <= breaks[j] < stop, else the last
      row[ii * static_cast<std::size_t>(nk) + static_cast<std::size_t>(j)] = r;
    }
  }
  return 0;
} catch (...) { return -9; }
