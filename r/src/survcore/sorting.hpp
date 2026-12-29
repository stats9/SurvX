// Stable ordering of indices by a double key: the result of std::stable_sort with `<`, in linear time.
//   Knuth (1998), The Art of Computer Programming, vol. 3, 2nd ed., Sec. 5.2.5 (sorting by distribution, least significant digit first).
// The bit pattern of a finite or infinite double, with the sign bit inverted (positive numbers) or all bits inverted (negative numbers), is an
// unsigned integer in the same order; -0 and 0 are made equal first. A missing key (NaN) has no order: the callers have checked their data.
#ifndef SURVCORE_SORTING_HPP
#define SURVCORE_SORTING_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace survcore {

namespace sort_detail {
inline std::uint64_t key_of(double v) {
  const double z = v + 0.0;                                         // -0 becomes 0
  std::uint64_t u; std::memcpy(&u, &z, sizeof u);
  return (u >> 63) ? ~u : (u | (std::uint64_t(1) << 63));
}
inline double value_of(std::uint64_t k) {
  const std::uint64_t u = (k >> 63) ? (k & ~(std::uint64_t(1) << 63)) : ~k;
  double v; std::memcpy(&v, &u, sizeof v);
  return v;
}
// One pass of counting per digit of 11 bits over the lowest `bits` bits of the items, stable; a digit shared by all items is skipped
inline void radix(std::vector<std::uint64_t>& a, int from, int bits) {
  constexpr int kBits = 11, kSize = 1 << kBits;
  const std::size_t n = a.size();
  const int passes = (bits + kBits - 1) / kBits;
  std::vector<std::size_t> count(static_cast<std::size_t>(passes) * kSize, 0);
  for (std::uint64_t k : a) for (int p = 0; p < passes; ++p) ++count[static_cast<std::size_t>(p) * kSize + ((k >> (from + p * kBits)) & (kSize - 1))];
  std::vector<std::uint64_t> b(n);
  for (int p = 0; p < passes; ++p) {
    std::size_t* c = count.data() + static_cast<std::size_t>(p) * kSize;
    const int shift = from + p * kBits;
    if (c[(a[0] >> shift) & (kSize - 1)] == n) continue;
    std::size_t at = 0;
    for (int d = 0; d < kSize; ++d) { const std::size_t m = c[d]; c[d] = at; at += m; }
    for (std::uint64_t k : a) b[c[(k >> shift) & (kSize - 1)]++] = k;
    a.swap(b);
  }
}
inline int width(std::uint64_t v) { int b = 0; while (v) { ++b; v >>= 1; } return b; }
}  // namespace sort_detail

constexpr std::size_t kRadixFrom = 4000;                            // below this size the comparison sort is as fast

// Order the indices `ord` by x[index], ties in their present order. The first 32 bits in which the keys differ and the index are kept in one word of
// 64 bits, so that three passes over 8 bytes per item are enough; items whose first bits agree are then put in order by the whole key.
template <class Values> void stable_order(std::vector<std::size_t>& ord, const Values& x) {
  using sort_detail::key_of;
  const std::size_t n = ord.size();
  std::uint64_t lo = ~std::uint64_t(0), hi = 0;
  std::size_t top = 0;
  const bool small = n < kRadixFrom;
  if (!small) for (std::size_t i : ord) { const std::uint64_t k = key_of(x[i]); lo = std::min(lo, k); hi = std::max(hi, k); top = std::max(top, i); }
  if (small || top > 0xFFFFFFFFu) {
    std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });
    return;
  }
  const int bits = sort_detail::width(hi - lo), cut = std::max(0, bits - 32);
  if (bits == 0) return;
  std::vector<std::uint64_t> item(n);
  std::uint64_t lost = 0;                                           // the bits that are left out, of any item
  for (std::size_t i = 0; i < n; ++i) {
    const std::uint64_t k = key_of(x[ord[i]]) - lo;
    lost |= k & ((std::uint64_t(1) << cut) - 1);
    item[i] = ((k >> cut) << 32) | ord[i];
  }
  sort_detail::radix(item, 32, std::min(bits, 32));
  for (std::size_t i = 0; i < n; ++i) ord[i] = static_cast<std::size_t>(item[i] & 0xFFFFFFFFu);
  if (lost == 0) return;
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i + 1;
    while (j < n && (item[j] >> 32) == (item[i] >> 32)) ++j;
    if (j - i > 1) {
      const auto less = [&](std::size_t a, std::size_t b) { return key_of(x[a]) < key_of(x[b]); };
      const auto b = ord.begin() + static_cast<std::ptrdiff_t>(i), e = ord.begin() + static_cast<std::ptrdiff_t>(j);
      if (!std::is_sorted(b, e, less)) std::stable_sort(b, e, less);
    }
    i = j;
  }
}

// the same with the largest value first (ties in the reverse of their present order)
template <class Values> void stable_order_down(std::vector<std::size_t>& ord, const Values& x) {
  stable_order(ord, x);
  std::reverse(ord.begin(), ord.end());
}

// sort the values themselves: by the first 33 bits in which they differ, then the runs in which these agree
inline void sort_values(std::vector<double>& v) {
  const std::size_t n = v.size();
  if (n < kRadixFrom) { std::sort(v.begin(), v.end()); return; }
  std::vector<std::uint64_t> k(n);
  std::uint64_t lo = ~std::uint64_t(0), hi = 0;
  for (std::size_t i = 0; i < n; ++i) { k[i] = sort_detail::key_of(v[i]); lo = std::min(lo, k[i]); hi = std::max(hi, k[i]); }
  const int bits = sort_detail::width(hi - lo), cut = std::max(0, bits - 33);
  for (std::uint64_t& u : k) u -= lo;
  if (bits > 0) sort_detail::radix(k, cut, std::min(bits, 33));
  if (cut > 0)
    for (std::size_t i = 0; i < n;) {
      std::size_t j = i + 1;
      bool sorted = true;
      while (j < n && (k[j] >> cut) == (k[i] >> cut)) { sorted = sorted && k[j - 1] <= k[j]; ++j; }
      if (!sorted) std::sort(k.begin() + static_cast<std::ptrdiff_t>(i), k.begin() + static_cast<std::ptrdiff_t>(j));
      i = j;
    }
  for (std::size_t i = 0; i < n; ++i) v[i] = sort_detail::value_of(k[i] + lo);
}

}  // namespace survcore

#endif
