// survcore: reverse-mode differentiation of a short scalar program recorded on a tape. Each operation stores its value and the
// partial derivatives with respect to its (at most two) arguments; one backward sweep applies the chain rule and gives the
// derivatives of a weighted sum of the recorded quantities with respect to every input at once (with a vector of P weights per
// quantity, P derivatives per input). Used to differentiate estimated censoring and entry weights with respect to the case weights
// (infinitesimal jackknife, directcif_weighted.hpp). Bookkeeping of the chain rule only: no statistical method (project rule 10(d)).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace survcore {

class RevTape {
 public:
  RevTape() { zero_ = leaf(0.0); one_ = leaf(1.0); }
  int zero() const { return zero_; }
  int one() const { return one_; }
  double val(int x) const { return v_[static_cast<std::size_t>(x)]; }
  std::size_t size() const { return v_.size(); }
  int leaf(double x) { return push(x, -1, 0.0, -1, 0.0); }                     // input or constant
  int add(int x, int y) { return push(val(x) + val(y), x, 1.0, y, 1.0); }
  int sub(int x, int y) { return push(val(x) - val(y), x, 1.0, y, -1.0); }
  int mul(int x, int y) { return push(val(x) * val(y), x, val(y), y, val(x)); }
  int div(int x, int y) { const double q = val(x) / val(y); return push(q, x, 1.0 / val(y), y, -q / val(y)); }
  int scale(int x, double c) { return push(c * val(x), x, c, -1, 0.0); }
  int exp(int x) { const double e = std::exp(val(x)); return push(e, x, e, -1, 0.0); }
  int one_minus(int x) { return push(1.0 - val(x), x, -1.0, -1, 0.0); }
  // Backward sweep: adj holds P values per node (size() x P, row-major), seeded by the caller on the recorded quantities; on
  // return the rows of the inputs hold the derivatives.
  void sweep(std::vector<double>& adj, std::size_t P) const {
    for (std::size_t i = v_.size(); i-- > 0;) {
      const double* ai = &adj[i * P];
      bool nz = false;
      for (std::size_t c = 0; c < P; ++c) if (ai[c] != 0.0) { nz = true; break; }
      if (!nz) continue;
      if (a_[i] >= 0) { double* t = &adj[static_cast<std::size_t>(a_[i]) * P]; for (std::size_t c = 0; c < P; ++c) t[c] += da_[i] * ai[c]; }
      if (b_[i] >= 0) { double* t = &adj[static_cast<std::size_t>(b_[i]) * P]; for (std::size_t c = 0; c < P; ++c) t[c] += db_[i] * ai[c]; }
    }
  }

 private:
  int push(double v, int a, double da, int b, double db) {
    v_.push_back(v); a_.push_back(a); da_.push_back(da); b_.push_back(b); db_.push_back(db);
    return static_cast<int>(v_.size() - 1);
  }
  std::vector<double> v_, da_, db_;
  std::vector<int> a_, b_;
  int zero_ = 0, one_ = 1;
};

// Weighted counts sum_k w_k 1(key_k <= a) and 1(key_k < a) with the weights as tape nodes (as WCum, expand.hpp).
struct TapeCum {
  std::vector<double> key;
  std::vector<int> cum;                     // prefix sums (nodes), cum[0] = zero
  TapeCum(RevTape& t, const std::vector<double>& k, const std::vector<int>& w) {
    std::vector<std::size_t> o(k.size());
    for (std::size_t i = 0; i < o.size(); ++i) o[i] = i;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return k[a] < k[b]; });
    key.resize(k.size()); cum.assign(k.size() + 1, t.zero());
    for (std::size_t i = 0; i < o.size(); ++i) { key[i] = k[o[i]]; cum[i + 1] = t.add(cum[i], w[o[i]]); }
  }
  int lt(double a) const { return cum[static_cast<std::size_t>(std::lower_bound(key.begin(), key.end(), a) - key.begin())]; }
  int le(double a) const { return cum[static_cast<std::size_t>(std::upper_bound(key.begin(), key.end(), a) - key.begin())]; }
};

}  // namespace survcore
