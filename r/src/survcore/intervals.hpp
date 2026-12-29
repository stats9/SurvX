// survcore: sums over intervals of positions, by additions only (layout; no statistical source needed). An interval is cut at the middle of
// the smallest dyadic block that contains it, into the end of the left half and the beginning of the right half of the block; both sums
// are running sums inside the halves. Cost: O(n + m log m) for n intervals on m positions; no subtraction, hence no cancellation.
#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>

namespace survcore {

// intervals [lo, hi) of the positions 0..m-1, ordered by the level of the block in which they are cut
class Intervals {
 public:
  struct Item { std::size_t id, lo, last; };
  void build(std::size_t m, const std::vector<Item>& items) {
    m_ = m;
    lev_.clear();
    for (const Item& it : items) {
      std::size_t l = 0;
      for (std::size_t x = it.lo ^ it.last; x > 1; x >>= 1) ++l;
      if (it.lo == it.last) l = 0; else ++l;                              // level 0: one position; level l: halves of length 2^(l-1)
      if (lev_.size() <= l) lev_.resize(l + 1);
      lev_[l].push_back(it);
    }
  }
  // out (m x q) += for every position the sum of the values (q each) of the intervals that contain it; add(id, row) adds the value of an interval
  template <class Add>
  void spread(std::size_t q, const Add& add, std::vector<double>& out) const {
    std::vector<double> acc;
    for (std::size_t l = 0; l < lev_.size(); ++l) {
      if (lev_[l].empty()) continue;
      if (l == 0) { for (const Item& it : lev_[0]) add(it.id, out.data() + it.lo * q); continue; }
      acc.assign(m_ * q, 0.0);
      for (const Item& it : lev_[l]) { add(it.id, acc.data() + it.lo * q); add(it.id, acc.data() + it.last * q); }
      sweep(l - 1, q, acc, true);
      for (std::size_t k = 0; k < m_ * q; ++k) out[k] += acc[k];
    }
  }
  // the sum of f (m x q) over every interval: get(id, a, b) receives two rows whose sum it is (b null: one row)
  template <class Get>
  void collect(std::size_t q, const std::vector<double>& f, const Get& get) const {
    std::vector<double> t;
    for (std::size_t l = 0; l < lev_.size(); ++l) {
      if (lev_[l].empty()) continue;
      if (l == 0) { for (const Item& it : lev_[0]) get(it.id, f.data() + it.lo * q, static_cast<const double*>(nullptr)); continue; }
      t = f;
      sweep(l - 1, q, t, false);
      for (const Item& it : lev_[l]) get(it.id, t.data() + it.lo * q, t.data() + it.last * q);
    }
  }

 private:
  // running sums inside the halves of length 2^h: away from the start of an interval to the cut (up) or from the cut to its ends
  void sweep(std::size_t h, std::size_t q, std::vector<double>& a, bool up) const {
    const std::size_t len = std::size_t{1} << h;
    for (std::size_t from = 0, k = 0; from < m_; from += len, ++k) {
      const std::size_t to = std::min(m_, from + len);
      if ((k % 2 == 0) == up) {
        for (std::size_t j = from + 1; j < to; ++j) for (std::size_t c = 0; c < q; ++c) a[j * q + c] += a[(j - 1) * q + c];
      } else {
        for (std::size_t j = to - 1; j-- > from;) for (std::size_t c = 0; c < q; ++c) a[j * q + c] += a[(j + 1) * q + c];
      }
    }
  }
  std::size_t m_ = 0;
  std::vector<std::vector<Item>> lev_;
};

}  // namespace survcore
