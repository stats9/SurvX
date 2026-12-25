// survcore: the Fine-Gray log pseudo-likelihood without delayed entry for a path of penalised models (penfg.hpp): many evaluations with
// changing sets of columns. The estimator, its weights and its sources are those of FineGrayScan (finegray_scan.hpp); only the order of the
// computations differs. The columns lie one after the other in memory, a coefficient of zero costs nothing, the gradient of a column is one
// scalar product, and the information matrix is kept at a reference point and grows by the columns that are asked for.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>
#include "finegray_scan.hpp"
#include "pairs.hpp"
#include "penfg.hpp"

namespace survcore {

class FineGrayColumns : public PathLik, private FineGrayScan {
 public:
  // X: n x p, one column after the other, kept by pointer; the other arguments as in FineGrayScan
  FineGrayColumns(std::size_t n, std::size_t p, const double* time, const int* cause, const double* X, int interest,
                  const double* weights, const double* offset, const int* strata, const int* grp)
      : FineGrayScan(n, p, time, cause, X, interest, weights, offset, strata, grp), C_(X), at_(p, 0.0), r_(n, 0.0), D_(n, 0.0),
        rD_(n, 0.0), v_(n, 0.0), rv_(n, 0.0), we_(n, 0.0), gi_(n, 0.0), slot_(p, 0), pos_(n, 0), cpos_(n, 0) {
    // Every sum over risk sets is a cumulative sum over the event times of what the subjects add at one place: a subject under observation
    // at the place of the last event time it reaches (pos_), a competing subject at that of the first event time after its own (cpos_, one
    // set of places per censoring group; the others add zero). No branch on the kind of a subject is left in the loops.
    first_.assign(ns_ + 1, 0);
    std::size_t nc = 0;
    for (std::size_t s = 0; s < ns_; ++s) {
      first_[s + 1] = first_[s] + et_[s].size() + 1;
      cfirst_.push_back(nc);
      nc += cg_[s].size() * (et_[s].size() + 1);
    }
    cells_ = nc;
    for (std::size_t k : act_) {
      const std::size_t s = str_[k];
      pos_[k] = first_[s] + jle_[k];
      if (kind_[k] == 1) we_[k] = w_[k];
      if (kind_[k] == 2 && !et_[s].empty()) {
        gi_[k] = 1.0 / gminus_[k];
        cpos_[k] = cfirst_[s] + cell(s, grp_[k]) * (et_[s].size() + 1) + jle_[k];
      }
    }
  }

  // log pseudo-likelihood at beta, which becomes the present point; its derivatives r_k with respect to the linear predictors are kept
  double value(const std::vector<double>& beta, const std::vector<std::size_t>&) override {
    if (have_ && beta == at_) return ll_;
    have_ = true;
    at_ = beta;
    std::vector<double> e(off_);
    std::vector<std::size_t> nz;
    for (std::size_t j = 0; j < p_; ++j) if (beta[j] != 0.0) nz.push_back(j);
    std::size_t a = 0;
    for (; a + 4 <= nz.size(); a += 4) {
      const double *x0 = col(nz[a]), *x1 = col(nz[a + 1]), *x2 = col(nz[a + 2]), *x3 = col(nz[a + 3]);
      const double b0 = beta[nz[a]], b1 = beta[nz[a + 1]], b2 = beta[nz[a + 2]], b3 = beta[nz[a + 3]];
      std::size_t k = 0;
#ifdef SURVCORE_SSE2
      const __m128d c0 = _mm_set1_pd(b0), c1 = _mm_set1_pd(b1), c2 = _mm_set1_pd(b2), c3 = _mm_set1_pd(b3);
      for (; k + 2 <= n_; k += 2) {
        const __m128d u = _mm_add_pd(_mm_mul_pd(_mm_loadu_pd(x0 + k), c0), _mm_mul_pd(_mm_loadu_pd(x1 + k), c1));
        const __m128d v = _mm_add_pd(_mm_mul_pd(_mm_loadu_pd(x2 + k), c2), _mm_mul_pd(_mm_loadu_pd(x3 + k), c3));
        _mm_storeu_pd(&e[k], _mm_add_pd(_mm_loadu_pd(&e[k]), _mm_add_pd(u, v)));
      }
#endif
      for (; k < n_; ++k) e[k] += (x0[k] * b0 + x1[k] * b1) + (x2[k] * b2 + x3[k] * b3);
    }
    for (; a < nz.size(); ++a) add_scaled(n_, beta[nz[a]], col(nz[a]), e.data());
    double c = -INFINITY;
    ll_ = 0.0;
    for (std::size_t k = 0; k < n_; ++k) { c = e[k] > c ? e[k] : c; ll_ += we_[k] * e[k]; }
    exp_all(e, c);
    for (std::size_t k = 0; k < n_; ++k) v_[k] = w_[k] * e[k];
    risk(v_.data(), nullptr, S0_);
    P_.assign(first_[ns_], 0.0);                                 // sums of d_j / S0_j over t_j <= x and, per cell, of d_j G(t_j-) / S0_j over
    Q_.assign(cells_, 0.0);                                      // t_j > x (eval_by_subject())
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::size_t m = et_[s].size();
      if (m == 0) continue;
      const double* S0 = S0_.data() + first_[s];
      ll_ -= sum_log(ed_[s], S0, c);
      double* P = P_.data() + first_[s];
      for (std::size_t j = 0; j < m; ++j) P[j + 1] = P[j] + ed_[s][j] / S0[j];
      for (std::size_t cc = 0; cc < cg_[s].size(); ++cc) {
        double* Q = Q_.data() + cfirst_[s] + cc * (m + 1);
        for (std::size_t j = m; j-- > 0;) Q[j] = Q[j + 1] + ed_[s][j] * eg_[s][cc][j] / S0[j];
      }
    }
    if (cells_) for (std::size_t k = 0; k < n_; ++k) D_[k] = v_[k] * (P_[pos_[k]] + gi_[k] * Q_[cpos_[k]]);
    else for (std::size_t k = 0; k < n_; ++k) D_[k] = v_[k] * P_[pos_[k]];
    for (std::size_t k = 0; k < n_; ++k) r_[k] = we_[k] - D_[k];
    return ll_;
  }

  // gradient of the columns at the present point
  void grad(const std::vector<std::size_t>& cols, std::vector<double>& g) override {
    g.resize(cols.size());
    dots(r_.data(), n_, cols.size(), [&](std::size_t a) { return col(cols[a]); }, g.data());
  }

  // Information matrix of the columns at the reference point: sum_k D_k x_k x_k' - sum_j d_j a_j a_j', a_j = S1_j / S0_j (the matrix of
  // FineGrayScan::eval()), D_k the sum of the weights with which k enters the terms. renew: the present point becomes the reference. True
  // when the reference is the present point.
  bool info(const std::vector<std::size_t>& cols, Mat& H, bool renew) override {
    if (renew || !ref_) {
      if (!ref_ || at_ != rat_) {
        ref_ = true;
        rat_ = at_;
        rD_ = D_;
        rv_ = v_;
        rS_ = S0_;
        known_.clear();
        std::fill(slot_.begin(), slot_.end(), 0);
        A_.clear();
        G_.clear();
      }
    }
    const std::size_t m = first_[ns_];
    std::vector<double> u(n_), h, h2;
    for (std::size_t j : cols) {
      if (slot_[j]) continue;
      const double* x = col(j);
      known_.push_back(j);
      slot_[j] = known_.size();
      A_.emplace_back();
      std::vector<double>& A = A_.back();                        // sqrt(d_j) S1_j / S0_j
      risk(rv_.data(), x, A);
      for (std::size_t s = 0; s < ns_; ++s)
        for (std::size_t i = 0; i < et_[s].size(); ++i) A[first_[s] + i] *= std::sqrt(ed_[s][i]) / rS_[first_[s] + i];
      for (std::size_t k = 0; k < n_; ++k) u[k] = rD_[k] * x[k];
      const std::size_t K = known_.size();
      h.resize(K);
      h2.resize(K);
      dots(u.data(), n_, K, [&](std::size_t a) { return col(known_[a]); }, h.data());
      dots(A_.back().data(), m, K, [&](std::size_t a) { return A_[a].data(); }, h2.data());
      for (std::size_t a = 0; a < K; ++a) h[a] -= h2[a];
      G_.push_back(h);                                           // row of the lower triangle, in the order of known_
    }
    const std::size_t q = cols.size();
    if (H.n != q) H = Mat(q);
    for (std::size_t a = 0; a < q; ++a)
      for (std::size_t b = 0; b < q; ++b) {
        const std::size_t i = slot_[cols[a]] - 1, l = slot_[cols[b]] - 1;
        H(a, b) = i >= l ? G_[i][l] : G_[l][i];
      }
    return at_ == rat_;
  }

 private:
  // e_k = exp(e_k - c), e_k <= c, for all rows
  static void exp_all(std::vector<double>& e, double c) {
    std::size_t k = 0;
#ifdef SURVCORE_SSE2
    // exp_series() for four values at a time, with the same operations: the whole number of its first line is read from the last bits of the
    // shifted value
    const __m128d lo = _mm_set1_pd(-700.0), cc = _mm_set1_pd(c), shift = _mm_set1_pd(6755399441055744.0), one = _mm_set1_pd(1.0);
    const __m128d l2 = _mm_set1_pd(1.4426950408889634), h = _mm_set1_pd(6.93147180369123816490e-01), l = _mm_set1_pd(1.90821492927058770002e-10);
    static const double q[13] = {1.0 / 479001600.0, 1.0 / 39916800.0, 1.0 / 3628800.0, 1.0 / 362880.0, 1.0 / 40320.0, 1.0 / 5040.0,
                                 1.0 / 720.0, 1.0 / 120.0, 1.0 / 24.0, 1.0 / 6.0, 0.5, 1.0, 1.0};
    for (; k + 4 <= e.size(); k += 4) {
      const __m128d x = _mm_sub_pd(_mm_loadu_pd(&e[k]), cc), y = _mm_sub_pd(_mm_loadu_pd(&e[k + 2]), cc);
      if (_mm_movemask_pd(_mm_and_pd(_mm_cmpgt_pd(x, lo), _mm_cmpgt_pd(y, lo))) != 3) {
        for (std::size_t i = 0; i < 4; ++i) e[k + i] = exp_series(e[k + i] - c);
        continue;
      }
      const __m128d zx = _mm_add_pd(_mm_mul_pd(x, l2), shift), zy = _mm_add_pd(_mm_mul_pd(y, l2), shift);
      const __m128d kx = _mm_sub_pd(zx, shift), ky = _mm_sub_pd(zy, shift);
      const __m128d rx = _mm_sub_pd(_mm_sub_pd(x, _mm_mul_pd(kx, h)), _mm_mul_pd(kx, l));
      const __m128d ry = _mm_sub_pd(_mm_sub_pd(y, _mm_mul_pd(ky, h)), _mm_mul_pd(ky, l));
      __m128d sx = _mm_set1_pd(1.0 / 6227020800.0), sy = sx;
      for (double a : q) {
        const __m128d v = _mm_set1_pd(a);
        sx = _mm_add_pd(_mm_mul_pd(sx, rx), v);
        sy = _mm_add_pd(_mm_mul_pd(sy, ry), v);
      }
      const __m128i b = _mm_castpd_si128(one);                       // the bits of 1: exponent 0
      const __m128d px = _mm_castsi128_pd(_mm_add_epi64(_mm_slli_epi64(_mm_castpd_si128(zx), 52), b));
      const __m128d py = _mm_castsi128_pd(_mm_add_epi64(_mm_slli_epi64(_mm_castpd_si128(zy), 52), b));
      _mm_storeu_pd(&e[k], _mm_mul_pd(sx, px));
      _mm_storeu_pd(&e[k + 2], _mm_mul_pd(sy, py));
    }
#endif
    for (; k < e.size(); ++k) e[k] = exp_series(e[k] - c);
  }

  const double* col(std::size_t j) const { return C_ + j * n_; }

  // scalar products of v with K vectors, four at a time
  template <class F>
  static void dots(const double* v, std::size_t n, std::size_t K, F vec, double* out) {
    std::size_t a = 0;
    for (; a + 4 <= K; a += 4) dot4(n, v, vec(a), vec(a + 1), vec(a + 2), vec(a + 3), out + a);
    for (; a < K; ++a) {
      const double* x = vec(a);
      double s[4] = {0.0, 0.0, 0.0, 0.0};
      std::size_t k = 0;
      for (; k + 4 <= n; k += 4) { s[0] += v[k] * x[k]; s[1] += v[k + 1] * x[k + 1]; s[2] += v[k + 2] * x[k + 2]; s[3] += v[k + 3] * x[k + 3]; }
      for (; k < n; ++k) s[0] += v[k] * x[k];
      out[a] = (s[0] + s[1]) + (s[2] + s[3]);
    }
  }

  // sums of v_k (x_k) over the weighted risk set at every event time (risk_sums()); place first_[s] + j of out, the last of a stratum is 0
  void risk(const double* v, const double* x, std::vector<double>& out) const {
    std::vector<double> R(first_[ns_], 0.0), A(cells_, 0.0);
    if (x) for (std::size_t k = 0; k < n_; ++k) R[pos_[k]] += v[k] * x[k];
    else for (std::size_t k = 0; k < n_; ++k) R[pos_[k]] += v[k];
    if (cells_) {
      if (x) for (std::size_t k = 0; k < n_; ++k) A[cpos_[k]] += v[k] * gi_[k] * x[k];
      else for (std::size_t k = 0; k < n_; ++k) A[cpos_[k]] += v[k] * gi_[k];
    }
    out.assign(first_[ns_], 0.0);
    for (std::size_t s = 0; s < ns_; ++s) {
      const std::size_t m = et_[s].size(), f = first_[s];
      double run = 0.0;
      for (std::size_t j = m; j-- > 0;) { run += R[f + j + 1]; out[f + j] = run; }
      for (std::size_t cc = 0; cc < cg_[s].size(); ++cc) {
        const double* a = A.data() + cfirst_[s] + cc * (m + 1);
        run = 0.0;
        for (std::size_t j = 0; j < m; ++j) { run += a[j]; out[f + j] += eg_[s][cc][j] * run; }
      }
    }
  }

  const double* C_;
  std::vector<double> at_, r_, D_;                               // present point; derivatives and diagonal weights of the subjects
  std::vector<double> S0_, P_, Q_;
  double ll_ = 0.0;
  bool have_ = false, ref_ = false;
  std::vector<double> rat_, rD_, v_, rv_, rS_;                   // r: at the reference point; v = weight times exp(linear predictor)
  std::vector<double> we_, gi_;                                  // weight of an event of interest; 1 / G(X-) of a competing subject
  std::vector<std::vector<double>> A_, G_;
  std::vector<std::size_t> known_, slot_;                        // columns in the information matrix and their place in it (from 1)
  std::vector<std::size_t> first_, cfirst_, pos_, cpos_;
  std::size_t cells_ = 0;
};

}  // namespace survcore
