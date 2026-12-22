// Independent iterations on several threads (no statistics).
#ifndef SURVCORE_PARALLEL_HPP
#define SURVCORE_PARALLEL_HPP

#include <algorithm>
#include <thread>
#include <vector>

namespace survcore {

// runs f(t) for t in [0, n) on nthreads threads; the results do not depend on the number of threads
template <class F>
inline void parallel_for(int n, int nthreads, F f) {
  const int k = std::max(1, std::min(nthreads, n));
  if (k == 1) { for (int t = 0; t < n; ++t) f(t); return; }
  std::vector<std::thread> th;
  th.reserve(k);
  for (int w = 0; w < k; ++w) th.emplace_back([=, &f] { for (int t = w; t < n; t += k) f(t); });
  for (auto& x : th) x.join();
}

}  // namespace survcore

#endif
