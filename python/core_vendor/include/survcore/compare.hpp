// survcore: random indices and cross-validation folds. (Models are compared by the front ends with the measures of
// assess.hpp.)
// Cross-validation: Stone (1974) JRSS-B 36:111-147, in the K-fold form of Hastie, Tibshirani & Friedman (2009),
// sec. 7.10.1.
#pragma once
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>
#include "cox.hpp"
#include "directcif.hpp"
#include "directcif_constrained.hpp"
#include "directcif_weighted.hpp"
#include "finegray.hpp"
#include "metrics.hpp"

namespace survcore {

inline std::uint64_t splitmix64(std::uint64_t& s) {       // Steele, Lea & Flood (2014), OOPSLA
  std::uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

// ---- source of random indices -------------------------------------------------------------------
// Every random draw of the core is a uniform index in 0..n-1. By default it comes from splitmix64
// started at the seed of the call. A front end can install its own source instead (R installs
// R_unif_index, so that set.seed() and RNGkind() govern every draw and a bootstrap resample is
// exactly sample.int(n, n, replace = TRUE)). The core is single-threaded where it draws.
using IndexSource = double (*)(double n);                 // returns an integer value in [0, n)
inline IndexSource& index_source() { static IndexSource f = nullptr; return f; }

inline std::size_t draw_index(std::uint64_t& s, std::size_t n) {
  if (IndexSource f = index_source()) {
    const double v = f(static_cast<double>(n));
    const std::size_t j = v > 0 ? static_cast<std::size_t>(v) : 0;
    return j < n ? j : n - 1;
  }
  const std::uint64_t u = splitmix64(s), m = static_cast<std::uint64_t>(n);
  return static_cast<std::size_t>((m & (m - 1)) == 0 ? u & (m - 1) : u % m);      // the same remainder without a division for a power of two
}

// a random permutation of 0..n-1 by the algorithm of R's sample(n): with R's source installed,
// x[perm] equals sample(x) in R for the same state of the generator
inline std::vector<std::size_t> random_permutation(std::uint64_t& s, std::size_t n) {
  std::vector<std::size_t> x(n), y(n);
  for (std::size_t i = 0; i < n; ++i) x[i] = i;
  std::size_t rem = n;
  for (std::size_t i = 0; i < n; ++i) { const std::size_t j = draw_index(s, rem); y[i] = x[j]; x[j] = x[--rem]; }
  return y;
}

// Fold (0-based) of every subject: subject perm[q] gets fold q mod folds
inline std::vector<int> cv_folds(std::size_t n, int folds, std::uint64_t seed) {
  std::uint64_t s = seed;
  const std::vector<std::size_t> perm = random_permutation(s, n);
  std::vector<int> f(n);
  for (std::size_t q = 0; q < n; ++q) f[perm[q]] = static_cast<int>(q % static_cast<std::size_t>(folds));
  return f;
}

}  // namespace survcore
