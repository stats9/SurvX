// SurvX core: group-sequential designs for survival data, stage S7 of plan step R8b (`docs/R8B_POWER_DESIGN.md`, section 7.4).
// Sources: Jennison & Turnbull (2025, "J&T") sec. 17.2, eq. (17.1)-(17.2) and sec. 4.5, eq. (4.8)-(4.9) (statistic and information of the
// log-rank test, canonical joint distribution, eq. (3.1)); Schoenfeld (1983), Biometrics 39:499-503, eq. (1) (information
// I = d q (1 - q) for the share q of one group; J&T sec. 17.2 gives q = 1/2, I = d / 4); Pintilie (2002) eq. (5)-(7) and Schoenfeld (1983)
// sec. 2.1 (probability of an event under uniform accrual, in `power.hpp`).
// Extensions (project rule 10(c); validated by simulation in stage S10): (1) the calendar time of a look is the time at which the
// expected number of events reaches the planned events (J&T sec. 8.2.3 and eq. (8.9) use calendar times only as the scale of spending
// and give no formula for them); (2) the expected quantity at the end of a sequential test is the sum, over the analyses, of the
// probability of stopping there times the quantity planned there (J&T sec. 2.2 and 4.1, expected sample size).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "survcore/gsdesign.hpp"
#include "survcore/power.hpp"

namespace survcore {
namespace gs {

// Expected number of events by calendar time T for n_total subjects entering uniformly over [0, a] (a = 0: all at time 0), a share q
// allocated to the experimental group whose hazards are hr times those of the control group (one cause, proportional hazards; loss
// hazards equal in both groups). The subjects that have entered by T are n_total min(1, T / a); those who entered at time s are
// followed for T - s, so the probability of an event is that of `power_event_prob` with accrual min(a, T) and follow-up max(0, T - a).
inline int expected_events(std::size_t m, const double* cut, const double* haz, const double* loss, double hr, double q, double a,
                           double n_total, int integ, double T, double* events, double* enrolled) {
  if (!(T > 0.0)) { *events = 0.0; *enrolled = 0.0; return 0; }
  const double ae = a > 0.0 ? std::min(a, T) : 0.0, fe = a > 0.0 ? std::max(0.0, T - a) : T;
  const double share = a > 0.0 ? std::min(1.0, T / a) : 1.0;
  std::vector<double> hE(m);
  for (std::size_t j = 0; j < m; ++j) hE[j] = hr * haz[j];
  double pc = 0.0, pe = 0.0;
  if (int e = power_event_prob(m, cut, haz, 1, loss, ae, fe, integ, 1.0, &pc)) return e;
  if (int e = power_event_prob(m, cut, hE.data(), 1, loss, ae, fe, integ, 1.0, &pe)) return e;
  *events = n_total * share * ((1.0 - q) * pc + q * pe);
  *enrolled = n_total * share;
  return 0;
}

}  // namespace gs
}  // namespace survcore
