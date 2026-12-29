// SurvCore: cumulative incidences of cause-specific proportional hazards over many event times at once.
#ifndef SURVCORE_CIF_SERIES_HPP
#define SURVCORE_CIF_SERIES_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace survcore {

// Within a range of event times u_1 < ... < u_L the increments of a subject with hazard ratios e_1, ..., e_K are
//   Delta F_k = S(start) sum_j h_kj e_k s_(j-1)(e),   s_j(e) = exp(-sum_k d_kj e_k)  or  prod_(i <= j) (1 - sum_k h_ki e_k),
// h_kj the baseline increments and d_kj their running sums (Kalbfleisch & Prentice 2002, sec. 8.2; Benichou & Gail 1990). s_j is a power series in e whose
// coefficients do not depend on the subject; the terms of degree n are together at most x^n / n!, x = sum_k d_kL e_k. With x <= kX = 0.1 and the
// terms up to degree kDegree = 9 the remainder is below 0.1^10 / 10! = 3e-17, less than the rounding of the sum over the event times.
// The coefficients of a range are computed once for all subjects, so the work per subject depends on the cumulative hazard, not on the number of
// event times. The stretches between the requested times are halved down to kMinLength event times, and a shorter range with a smaller x takes fewer
// degrees, as many as the same bound of the remainder needs. A numerical device only: the estimator is unchanged.
class CifSeries {
 public:
  static constexpr double kX = 0.1;
  static constexpr int kDegree = 9;
  static constexpr std::size_t kMinLength = 8;

  // the number of monomials of K variables up to the degree, capped at `most` + 1
  static std::size_t n_terms(std::size_t K, std::size_t most) {
    double v = 1.0;
    for (std::size_t i = 1; i <= K; ++i) v = v * static_cast<double>(static_cast<std::size_t>(kDegree) + i) / static_cast<double>(i);
    return v > static_cast<double>(most) ? most + 1 : static_cast<std::size_t>(v + 0.5);
  }

  // dH: M x K increments, `used` of the M rows are needed; low: K hazard ratios, the least of all subjects: ranges with x > kX there are never used;
  // stops: increasing numbers of event times at which values are needed, the last one is `used`
  CifSeries(std::size_t K, std::size_t used, const double* dH, bool product_limit, const std::vector<double>& low, const std::vector<std::size_t>& stops)
      : K_(K), cum_((used + 1) * K, 0.0), head_(used + 1, 0) {
    for (std::size_t j = 0; j < used; ++j) for (std::size_t k = 0; k < K; ++k) cum_[(j + 1) * K + k] = cum_[j * K + k] + dH[j * K + k];
    // monomials by degree; each is a former one times a variable
    std::vector<std::size_t> pw(K, 0);
    add(0, 0, 1.0);
    std::vector<std::vector<std::size_t>> all(1, pw);
    std::size_t from = 0;
    std::vector<std::size_t> top(1, 0);              // the largest variable of a monomial: it is extended by this or a later one only
    for (int d = 1; d <= kDegree; ++d) {
      const std::size_t to = all.size();
      for (std::size_t i = from; i < to; ++i)
        for (std::size_t k = top[i]; k < K; ++k) {
          std::vector<std::size_t> v = all[i];
          ++v[k];
          add(i, k, static_cast<double>(v[k]));
          all.push_back(v);
          top.push_back(k);
        }
      from = to;
      ends_[d] = all.size();
    }
    double fact = 1.0;                               // the largest x for which the terms up to degree d suffice: x^(d+1) / (d+1)! = 3e-17
    for (int d = 1; d < kDegree; ++d) { fact *= d + 1; limit_[d] = std::pow(3e-17 * fact, 1.0 / (d + 1)); }
    limit_[kDegree] = kX;
    const std::size_t T = parent_.size();
    if (product_limit) {                             // the place of a monomial divided by variable k
      down_.assign(T * K, T);
      for (std::size_t i = 0; i < T; ++i)
        for (std::size_t k = 0; k < K; ++k) {
          if (all[i][k] == 0) continue;
          std::vector<std::size_t> v = all[i];
          --v[k];
          for (std::size_t q = 0; q < i; ++q) if (all[q] == v) { down_[i * K + k] = q; break; }
        }
    }
    std::vector<double> s(T), d(K);
    auto range = [&](std::size_t a, std::size_t len, std::vector<double>& c) {
      c.assign(T * (K + (product_limit ? 1 : 0)), 0.0);
      std::fill(s.begin(), s.end(), 0.0);
      s[0] = 1.0;
      for (std::size_t j = a; j < a + len; ++j) {
        const double* h = dH + j * K;
        for (std::size_t k = 0; k < K; ++k) {
          const double hk = h[k];
          double* ck = c.data() + k * T;
          if (hk != 0.0) for (std::size_t i = 0; i < T; ++i) ck[i] += hk * s[i];
        }
        if (product_limit) {
          for (std::size_t i = T; i-- > 1;)
            for (std::size_t k = 0; k < K; ++k) if (down_[i * K + k] < T) s[i] -= h[k] * s[down_[i * K + k]];
        } else {
          for (std::size_t k = 0; k < K; ++k) d[k] = cum_[a * K + k] - cum_[(j + 1) * K + k];
          for (std::size_t i = 1; i < T; ++i) s[i] = s[parent_[i]] * d[var_[i]] * inv_[i];
        }
      }
      if (product_limit) std::copy(s.begin(), s.end(), c.begin() + static_cast<std::ptrdiff_t>(K * T));
    };
    // halving; the ranges with the same start follow each other, the longest first
    std::vector<std::pair<std::size_t, std::size_t>> open;
    std::size_t start = 0;
    for (std::size_t stop : stops) {
      if (stop > start) open.push_back({start, stop});
      while (!open.empty()) {
        const auto [a, b] = open.back();
        open.pop_back();
        if (b - a < kMinLength) continue;
        if (size(a, b - a, low.data()) <= kX) {
          if (head_[a] == 0) head_[a] = ranges_.size() + 1;
          ranges_.push_back({a, b - a, {}});
          range(a, b - a, ranges_.back().coef);
        }
        const std::size_t mid = a + (b - a) / 2;
        open.push_back({mid, b});
        open.push_back({a, mid});                    // taken next
      }
      start = std::max(start, stop);
    }
  }

  std::size_t terms() const { return parent_.size(); }

  // mono: terms() x R values, the monomials of R subjects; e: K x R hazard ratios
  template <int R>
  void monomials(const double* e, double* mono) const {
    for (int r = 0; r < R; ++r) mono[r] = 1.0;
    for (std::size_t i = 1; i < parent_.size(); ++i) {
      const double *a = mono + parent_[i] * R, *b = e + var_[i] * R;
      double* to = mono + i * R;
      for (int r = 0; r < R; ++r) to[r] = a[r] * b[r];
    }
  }

  // the longest range that starts at event time j and has x <= kX for the hazard ratios `high`, with the number of monomials it needs; 0: none
  std::size_t longest(std::size_t j, const double* high, const double*& coef, std::size_t& used) const {
    if (head_[j] == 0) return 0;
    for (std::size_t i = head_[j] - 1; i < ranges_.size() && ranges_[i].start == j; ++i) {
      const double x = size(j, ranges_[i].len, high);
      if (!(x <= kX)) continue;
      int d = 1;
      while (d < kDegree && x > limit_[d]) ++d;
      used = ends_[d];
      coef = ranges_[i].coef.data();
      return ranges_[i].len;
    }
    return 0;
  }

  // sum_k (H_k at the end - H_k at the start) e_k of R subjects
  template <int R>
  void hazard(std::size_t j, std::size_t len, const double* e, double* out) const {
    for (int r = 0; r < R; ++r) out[r] = 0.0;
    for (std::size_t k = 0; k < K_; ++k) {
      const double d = cum_[(j + len) * K_ + k] - cum_[j * K_ + k];
      for (int r = 0; r < R; ++r) out[r] += d * e[k * R + r];
    }
  }

  // sum over the first `used` monomials of coef x mono, the terms of the highest degree first
  template <int R>
  void value(const double* coef, const double* mono, std::size_t used, double* out) const {
    for (int r = 0; r < R; ++r) out[r] = 0.0;
    for (std::size_t i = used; i-- > 0;) {
      const double c = coef[i], *x = mono + i * R;
      for (int r = 0; r < R; ++r) out[r] += c * x[r];
    }
  }

 private:
  struct Range { std::size_t start, len; std::vector<double> coef; };
  void add(std::size_t parent, std::size_t var, double power) {
    parent_.push_back(parent); var_.push_back(var); inv_.push_back(1.0 / power);
  }
  double size(std::size_t j, std::size_t len, const double* e) const {
    double x = 0.0;
    for (std::size_t k = 0; k < K_; ++k) x += (cum_[(j + len) * K_ + k] - cum_[j * K_ + k]) * e[k];
    return x;
  }

  std::size_t K_;
  std::vector<double> cum_;                          // (used + 1) x K, the baseline hazards before every event time
  std::vector<std::size_t> parent_, var_, down_;
  std::vector<double> inv_;                          // 1 / the power of the variable by which a monomial extends its parent
  std::size_t ends_[kDegree + 1] = {1};              // number of monomials up to a degree
  double limit_[kDegree + 1] = {0.0};
  std::vector<Range> ranges_;
  std::vector<std::size_t> head_;                    // 1 + place of the first range that starts at an event time, 0: none
};

}  // namespace survcore

#endif
