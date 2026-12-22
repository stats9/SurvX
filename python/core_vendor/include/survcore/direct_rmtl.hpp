#pragma once
// Model-based restricted mean time lost of the direct parametric models of the cumulative incidence (directcif).
//
// RMTL_k(tau | z) = int_0^tau F_k(t | z) dt, the area under the cumulative incidence of cause k up to tau, equal to
// E{(tau - min(T, tau)) I(cause = k)} (Conner & Trinquart 2021, Stat Med 40:2177-2196, sec. 2 and Appendix 1; Andersen 2013,
// stated in Conner & Trinquart 2021). Here F_k is the fitted parametric curve (Jeong & Fine 2007, Biostatistics 8:184-196,
// eq. (3.6); Shi, Cheng & Jeong 2013 for the constrained model), and the standard error is the multivariate delta method of
// Jeong & Fine (2007, eq. (5.1)) applied to the integral: the gradient of RMTL in the parameters is the integral of the
// gradient of F_k, taken at the same quadrature nodes, so the standard error is that of the computed quadrature.
//
// Quadrature (numerical method, as par_cif in parametric.hpp): the horizons are sorted; each interval between
// consecutive horizons is first cut at the break points where F_k is less smooth (exp of the knots of a spline baseline, where
// the restricted cubic spline in log t has a jump in its third derivative), and each part into pieces of length at most
// tau_max / 10, each integrated by 20-point Gauss-Legendre. Because F_k is a function of log t (singular at t = 0), a piece
// [a, b] with b > 4a is cut geometrically at a, 4a, 16a, ... so that every piece lies at a distance from zero of at least a
// third of its length. The
// first piece [0, w] is graded geometrically, [w 4^-(j+1), w 4^-j], at least four times and until F_k(c) is below a hundredth of F_k(tau_max) (at most 40 times), and
// the rest [0, c] is integrated after the substitution t = c v^3, because F_k may behave as t^gamma near zero (Weibull-type and spline baselines). Every
// piece is refined adaptively (see rule and rec below).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>
#include "survcore/parametric.hpp"

namespace survcore {

// cg(t, g) returns F(t) and writes its gradient (P entries) into g. Writes R[j] and G[j * P + a] for the horizons taus[j]
// in the caller's order. Horizons must be finite and >= 0 (checked by the caller). breaks: break points in time, any order.
template <class CG>
void rmtl_integrate(CG&& cg, std::size_t P, int nt, const double* taus, const std::vector<double>& breaks, std::vector<double>& R,
                    std::vector<double>& G) {
  R.assign(static_cast<std::size_t>(nt), 0.0);
  G.assign(static_cast<std::size_t>(nt) * P, 0.0);
  std::vector<int> ord(static_cast<std::size_t>(nt));
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return taus[a] < taus[b]; });
  const double tmax = taus[ord.back()];
  if (!(tmax > 0.0)) return;
  const double* gx = par_detail::gl20_nodes();
  const double* gw = par_detail::gl20_weights();
  double acc = 0.0;
  std::vector<double> gacc(P, 0.0), g, gv(20 * P);
  const double scale = std::max(std::fabs(cg(tmax, g)), 1e-6);
  // 20-point rule on [a, b], the value and the gradient at the same nodes. A piece is halved when the Legendre tail of the values of
  // F_k (par_detail::gl20_tail) exceeds 1e-8 times F_k at the largest horizon, or when F_k differs between an end of the piece and the
  // nearest node by more than a tenth of it (a rise hidden in the gap) (numerical method; at most 50 halvings of a piece and 4000 per
  // curve). The gradient follows the same pieces.
  int budget = 4000;
  auto rec = [&](auto&& self, double a, double b, double Fa, double Fb, int depth) -> void {
    const double c = 0.5 * (a + b), h = 0.5 * (b - a);
    double v[20], sum = 0.0;
    for (int i = 0; i < 10; ++i)
      for (int s = 0; s < 2; ++s) {
        const int j = 2 * i + s;
        v[j] = cg(c + (s ? h : -h) * gx[i], g);
        sum += gw[i] * v[j];
        std::copy(g.begin(), g.begin() + static_cast<std::ptrdiff_t>(P), gv.begin() + static_cast<std::ptrdiff_t>(j * P));
      }
    const bool gap = std::fabs(Fa - v[18]) > 0.1 * scale || std::fabs(v[19] - Fb) > 0.1 * scale;
    if (depth >= 50 || budget <= 0 || (!gap && !(par_detail::gl20_tail(v) > 1e-8 * scale))) {
      acc += h * sum;
      for (int i = 0; i < 10; ++i)
        for (std::size_t q = 0; q < P; ++q) gacc[q] += h * gw[i] * (gv[2 * i * P + q] + gv[(2 * i + 1) * P + q]);
      return;
    }
    --budget;
    const double Fm = cg(c, g);
    self(self, a, c, Fa, Fm, depth + 1);
    self(self, c, b, Fm, Fb, depth + 1);
  };
  double last_x = -1.0, last_F = 0.0;                 // neighbouring pieces share an end
  auto value = [&](double x) {
    if (x != last_x) { last_x = x; last_F = cg(x, g); }
    return last_F;
  };
  auto piece = [&](double a, double b) {
    if (!(b > a)) return;
    const double Fa = value(a), Fb = value(b);
    rec(rec, a, b, Fa, Fb, 0);
  };
  // [0, c] with t = c v^3, dt = 3 c v^2 dv, v in [0, 1]
  auto origin = [&](double c) {
    for (int i = 0; i < 10; ++i)
      for (int s = -1; s <= 1; s += 2) {
        const double v = 0.5 + s * 0.5 * gx[i];
        const double F = cg(c * v * v * v, g);
        const double w = 0.5 * gw[i] * 3.0 * c * v * v;
        acc += w * F;
        for (std::size_t q = 0; q < P; ++q) gacc[q] += w * g[q];
      }
  };
  std::vector<double> bk;
  for (double b : breaks) if (b > 0.0 && b < tmax) bk.push_back(b);
  std::sort(bk.begin(), bk.end());
  double prev = 0.0;
  bool first = true;
  std::vector<double> pts;
  for (int idx : ord) {
    const double t = taus[idx];
    if (t > prev) {
      pts.assign(1, prev);
      for (double b : bk) if (b > prev && b < t) pts.push_back(b);
      pts.push_back(t);
      for (std::size_t q = 0; q + 1 < pts.size(); ++q) {
        const double lo0 = pts[q], hi0 = pts[q + 1];
        const int m = std::max(1, static_cast<int>(std::ceil(10.0 * (hi0 - lo0) / tmax - 1e-12)));
        const double w = (hi0 - lo0) / m;
        for (int j = 0; j < m; ++j) {
          const double a = lo0 + j * w, b = (j == m - 1) ? hi0 : lo0 + (j + 1) * w;
          if (first) {
            double hi = b;
            for (int r = 0; r < 40 && (r < 4 || value(hi) > 0.01 * scale); ++r) { const double lo = hi * 0.25; piece(lo, hi); hi = lo; }
            origin(hi);
            first = false;
          } else if (b > 4.0 * a) {                  // F_k is a function of log t: keep each piece at a distance from t = 0
            double lo = a;
            for (; 4.0 * lo < b; lo *= 4.0) piece(lo, 4.0 * lo);
            piece(lo, b);
          } else {
            piece(a, b);
          }
        }
      }
      prev = t;
    }
    R[static_cast<std::size_t>(idx)] = acc;
    std::copy(gacc.begin(), gacc.end(), G.begin() + static_cast<std::ptrdiff_t>(static_cast<std::size_t>(idx) * P));
  }
}

// sqrt(g' V g) for P parameters (NaN when negative by round-off of an indefinite V)
inline double rmtl_delta_se(const double* g, const double* var, std::size_t P) {
  double v = 0.0;
  for (std::size_t a = 0; a < P; ++a) {
    if (g[a] == 0.0) continue;
    for (std::size_t b = 0; b < P; ++b) v += g[a] * var[a * P + b] * g[b];
  }
  return v >= 0.0 ? std::sqrt(v) : std::numeric_limits<double>::quiet_NaN();
}

// RMTL for n_new rows (cgi(i, t, g) as cg above for row i): average 0, out n_new x nt row-major; average 1, out nt, the mean
// over the rows, with the gradient averaged over the rows for its standard error. out_se may be null.
template <class CGI>
void rmtl_rows(CGI&& cgi, std::size_t P, int n_new, int nt, const double* taus, const std::vector<double>& breaks, int average,
               const double* var, double* out, double* out_se) {
  std::vector<double> R, G, Rs(average ? static_cast<std::size_t>(nt) : 0, 0.0), Gs(average ? static_cast<std::size_t>(nt) * P : 0, 0.0);
  for (int i = 0; i < n_new; ++i) {
    rmtl_integrate([&](double t, std::vector<double>& g) { return cgi(i, t, g); }, P, nt, taus, breaks, R, G);
    if (average) {
      for (std::size_t j = 0; j < R.size(); ++j) Rs[j] += R[j];
      for (std::size_t j = 0; j < G.size(); ++j) Gs[j] += G[j];
      continue;
    }
    for (int j = 0; j < nt; ++j) {
      const std::size_t c = static_cast<std::size_t>(i) * nt + j;
      out[c] = R[static_cast<std::size_t>(j)];
      if (out_se) out_se[c] = rmtl_delta_se(G.data() + static_cast<std::size_t>(j) * P, var, P);
    }
  }
  if (!average) return;
  for (int j = 0; j < nt; ++j) {
    out[j] = Rs[static_cast<std::size_t>(j)] / n_new;
    if (out_se) {
      double* gj = Gs.data() + static_cast<std::size_t>(j) * P;
      for (std::size_t a = 0; a < P; ++a) gj[a] /= n_new;
      out_se[j] = rmtl_delta_se(gj, var, P);
    }
  }
}

}  // namespace survcore
