// survcore: Wald and score statistics for a subset of the parameters of a fitted likelihood model
// (H0: theta_q = theta_q0, the other parameters theta_r free).
//   Wald:  X2 = (theta_q - theta_q0)' [V_qq]^-1 (theta_q - theta_q0), V the model or the robust variance:
//          Klein & Moeschberger (2003), sec. 8.5, eq. (8.5.1); with the sandwich variance the robust Wald test of
//          Lin & Wei (1989), JASA 84:1074, sec. 1.
//   Score: at the restricted estimate (theta_q0, theta_r(theta_q0)), U the score and I the observed information of the full
//          model, X2 = U_q' [I^qq] U_q with I^qq the q x q block of I^-1: Klein & Moeschberger (2003), sec. 8.5, eq. (8.5.3).
//          Robust form: X2 = U_q' [sum_c r_c r_c']^-1 U_q, r_c = U_cq - I_qr I_rr^-1 U_cr, U_c the score of subject c:
//          Lin & Wei (1989), sec. 1 (one parameter, independent subjects). Several parameters and sums over clusters:
//          extension, project rule 10(c), ADR-031.
// Both statistics have q degrees of freedom; sc_chisq_upper gives the upper probability.
#ifndef SURVCORE_SCORE_TEST_HPP
#define SURVCORE_SCORE_TEST_HPP

#include <cmath>
#include <cstddef>
#include <vector>
#include "survcore/linalg.hpp"

namespace survcore {

// Indices idx (0-based, distinct, < P): the tested parameters. Returns 0, -4 when a matrix that must be inverted is not
// positive definite (never repaired), -2 for non-finite input.
inline int wald_subset(std::size_t P, const double* theta, const double* V, const std::vector<std::size_t>& idx,
                       const double* theta0, double& stat) {
  const std::size_t q = idx.size();
  Mat A(q);
  std::vector<double> d(q), b(q);
  for (std::size_t a = 0; a < q; ++a) {
    d[a] = theta[idx[a]] - theta0[a];
    if (!std::isfinite(d[a])) return -2;
    for (std::size_t c = 0; c < q; ++c) {
      A(a, c) = V[idx[a] * P + idx[c]];
      if (!std::isfinite(A(a, c))) return -2;
    }
  }
  ScaledCholesky F;
  if (!F.factor(A)) return -4;
  b = d;
  F.solve(b);
  double s = 0.0;
  for (std::size_t a = 0; a < q; ++a) s += d[a] * b[a];
  stat = s;
  return 0;
}

// U: score (P), H: observed information (P x P), Uc: C x P scores of the subjects or clusters (robust only, else null).
inline int score_subset(std::size_t P, const std::vector<double>& U, const Mat& H, const std::vector<std::size_t>& idx,
                        bool robust, const double* Uc, int C, double& stat) {
  const std::size_t q = idx.size();
  for (std::size_t a = 0; a < P; ++a) if (!std::isfinite(U[a])) return -2;
  for (std::size_t j = 0; j < P * P; ++j) if (!std::isfinite(H.a[j])) return -2;
  std::vector<char> tested(P, 0);
  for (std::size_t a = 0; a < q; ++a) tested[idx[a]] = 1;
  std::vector<std::size_t> rest;
  for (std::size_t a = 0; a < P; ++a) if (!tested[a]) rest.push_back(a);
  const std::size_t r = rest.size();
  std::vector<double> Uq(q);
  for (std::size_t a = 0; a < q; ++a) Uq[a] = U[idx[a]];
  Mat M(q);                                   // matrix whose inverse weights the quadratic form
  if (!robust) {
    // I^qq = (I_qq - I_qr I_rr^-1 I_rq)^-1 (block inversion), so M = I_qq - I_qr I_rr^-1 I_rq
    for (std::size_t a = 0; a < q; ++a) for (std::size_t c = 0; c < q; ++c) M(a, c) = H(idx[a], idx[c]);
  }
  // B = I_rr^-1 I_rq (r x q), column by column
  std::vector<double> B(r * q, 0.0);
  if (r > 0) {
    Mat L(r);
    for (std::size_t a = 0; a < r; ++a) for (std::size_t c = 0; c < r; ++c) L(a, c) = H(rest[a], rest[c]);
    ScaledCholesky F;
    if (!F.factor(L)) return -4;
    std::vector<double> col(r);
    for (std::size_t j = 0; j < q; ++j) {
      for (std::size_t a = 0; a < r; ++a) col[a] = H(rest[a], idx[j]);
      F.solve(col);
      for (std::size_t a = 0; a < r; ++a) B[a * q + j] = col[a];
    }
  }
  if (!robust) {
    for (std::size_t a = 0; a < q; ++a)
      for (std::size_t c = 0; c < q; ++c) {
        double s = 0.0;
        for (std::size_t k = 0; k < r; ++k) s += H(idx[a], rest[k]) * B[k * q + c];
        M(a, c) -= s;
      }
  } else {
    if (!Uc || C < 1) return -1;
    std::vector<double> rc(q);
    for (int c = 0; c < C; ++c) {
      const double* u = Uc + static_cast<std::size_t>(c) * P;
      for (std::size_t a = 0; a < q; ++a) {
        double s = u[idx[a]];
        for (std::size_t k = 0; k < r; ++k) s -= B[k * q + a] * u[rest[k]];   // (I_qr I_rr^-1)_ak = B_ka (I symmetric)
        if (!std::isfinite(s)) return -2;
        rc[a] = s;
      }
      for (std::size_t a = 0; a < q; ++a) for (std::size_t b = 0; b < q; ++b) M(a, b) += rc[a] * rc[b];
    }
  }
  ScaledCholesky FM;
  if (!FM.factor(M)) return -4;
  std::vector<double> b = Uq;
  FM.solve(b);
  double s = 0.0;
  for (std::size_t a = 0; a < q; ++a) s += Uq[a] * b[a];
  stat = s;
  return 0;
}

}  // namespace survcore

#endif
