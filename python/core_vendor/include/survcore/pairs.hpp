// survcore: scalar products and additions of long vectors, two values at a time where the processor has registers for them (SSE2, part of
// every x86-64 processor). The plain loops make the same operations in the same order, so that the results do not depend on the choice.
#pragma once
#include <cstddef>
#if defined(__SSE2__) || defined(_M_X64)
#include <emmintrin.h>
#define SURVCORE_SSE2
#endif

namespace survcore {

// y + d x
inline void add_scaled(std::size_t n, double d, const double* x, double* y) {
  std::size_t k = 0;
#ifdef SURVCORE_SSE2
  const __m128d dd = _mm_set1_pd(d);
  for (; k + 2 <= n; k += 2) _mm_storeu_pd(y + k, _mm_add_pd(_mm_loadu_pd(y + k), _mm_mul_pd(dd, _mm_loadu_pd(x + k))));
#endif
  for (; k < n; ++k) y[k] += d * x[k];
}

// scalar products of v with four vectors: sums over the even and over the odd places
inline void dot4(std::size_t n, const double* v, const double* x0, const double* x1, const double* x2, const double* x3, double* out) {
  double s[4], t[4];
  std::size_t k = 0;
#ifdef SURVCORE_SSE2
  __m128d a0 = _mm_setzero_pd(), a1 = a0, a2 = a0, a3 = a0;
  for (; k + 2 <= n; k += 2) {
    const __m128d w = _mm_loadu_pd(v + k);
    a0 = _mm_add_pd(a0, _mm_mul_pd(w, _mm_loadu_pd(x0 + k)));
    a1 = _mm_add_pd(a1, _mm_mul_pd(w, _mm_loadu_pd(x1 + k)));
    a2 = _mm_add_pd(a2, _mm_mul_pd(w, _mm_loadu_pd(x2 + k)));
    a3 = _mm_add_pd(a3, _mm_mul_pd(w, _mm_loadu_pd(x3 + k)));
  }
  _mm_storel_pd(&s[0], a0); _mm_storel_pd(&s[1], a1); _mm_storel_pd(&s[2], a2); _mm_storel_pd(&s[3], a3);
  _mm_storeh_pd(&t[0], a0); _mm_storeh_pd(&t[1], a1); _mm_storeh_pd(&t[2], a2); _mm_storeh_pd(&t[3], a3);
#else
  for (std::size_t i = 0; i < 4; ++i) s[i] = t[i] = 0.0;
  for (; k + 2 <= n; k += 2) {
    s[0] += v[k] * x0[k]; s[1] += v[k] * x1[k]; s[2] += v[k] * x2[k]; s[3] += v[k] * x3[k];
    t[0] += v[k + 1] * x0[k + 1]; t[1] += v[k + 1] * x1[k + 1]; t[2] += v[k + 1] * x2[k + 1]; t[3] += v[k + 1] * x3[k + 1];
  }
#endif
  if (k < n) { s[0] += v[k] * x0[k]; s[1] += v[k] * x1[k]; s[2] += v[k] * x2[k]; s[3] += v[k] * x3[k]; }
  for (std::size_t i = 0; i < 4; ++i) out[i] = s[i] + t[i];
}

}  // namespace survcore
