// Independent iterations on several threads (no statistics).
#ifndef SURVCORE_PARALLEL_HPP
#define SURVCORE_PARALLEL_HPP

#include <algorithm>
#include <cstddef>
#include <exception>
#include <system_error>
#include <thread>
#include <vector>

namespace survcore {

// runs f(t) for t in [0, n) on nthreads threads; the results do not depend on the number of threads. An exception of f (for example no
// memory) is thrown again in the calling thread after all threads have ended; the share of a thread that the system cannot start is
// done by the calling thread.
template <class F>
inline void parallel_for(int n, int nthreads, F f) {
  const int k = std::max(1, std::min(nthreads, n));
  if (k == 1) { for (int t = 0; t < n; ++t) f(t); return; }
  std::vector<std::exception_ptr> err(static_cast<std::size_t>(k));
  auto share = [&](int w) noexcept {
    try { for (int t = w; t < n; t += k) f(t); } catch (...) { err[static_cast<std::size_t>(w)] = std::current_exception(); }
  };
  std::vector<std::thread> th;
  th.reserve(static_cast<std::size_t>(k));
  int started = 0;
  try { for (; started < k; ++started) th.emplace_back(share, started); } catch (const std::system_error&) {}
  for (int w = started; w < k; ++w) share(w);
  for (auto& x : th) x.join();
  for (const auto& e : err) if (e) std::rethrow_exception(e);
}

}  // namespace survcore

#endif
