// Random forests: tree growing (design note docs/R8D_FOREST_DESIGN.md, section 12; project rule 10).
//
// Algorithm: Breiman (2001), sec. 2-5 (bootstrap aggregation, random feature selection, random linear combinations); survival
//   forests Ishwaran, Kogalur, Blackstone & Lauer (2008), sec. 2; competing risks Ishwaran et al. (2014), sec. 2-3.
// Split rules:
//   log-rank: Ishwaran et al. (2008), appendix; cause-specific log-rank and composite: Ishwaran et al. (2014), eqs. 3.1-3.2;
//   modified Gray risk set (competing events stay at risk up to the largest observed time): Ishwaran et al. (2014), sec. 3.3.2;
//   log-rank scores: Hothorn & Lausen (2003) as in Ishwaran et al. (2008), appendix, and Wright, Dankowski & Ziegler (2017), sec. 2;
//   maximally selected rank statistics with the p-value approximations of Lausen & Schumacher (1992) and Lausen et al. (1994):
//     Wright et al. (2017), sec. 2;
//   C index: Schmid, Wright & Ziegler (2016), sec. 3;
//   Brier score gradient: the rule as defined by randomForestSRC 3.10.0 (Ishwaran & Kogalur; src/splitSurv.c, brierScoreGradient1,
//     and src/splitUtilSurv.c, stackAndGetLocalGamma), independent implementation through centred scores of the node members;
//   conservation of events: the rule as defined by randomSurvivalForest 3.6.4 (Ishwaran & Kogalur; src/rsfSplit.c, conserveEvents),
//     independent implementation;
//   variance and Gini: Breiman et al. (1984) as stated in Hastie, Tibshirani & Friedman (2009), sec. 9.2; covariance weighted
//     multivariate: Segal & Xiao (2011), eq. 2; mixed responses: Tang & Ishwaran (2017), sec. 2;
//   Hellinger distance: O'Brien & Ishwaran (2019), sec. 4;
//   conditional inference: Hothorn, Hornik & Zeileis (2006), eqs. 1-4;
//   gradient pseudo-outcomes: Athey, Tibshirani & Wager (2019), eqs. 7-9 and 20; Cui et al. (2023), sec. 2.
// Random cut points: Ishwaran et al. (2008) (nsplit) and Geurts, Ernst & Wehenkel (2006) (uniform cut points). Oblique survival
//   splits by one Newton step of the Cox partial likelihood: Jaeger et al. (2024), sec. 2. Honesty and little-bag groups:
//   Athey et al. (2019), sec. 2.4 and 4. Missing values at splitting: adaptive tree imputation, Ishwaran et al. (2008), sec. 8.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <thread>
#include "parallel.hpp"
#include <vector>

#include "survcore/special.hpp"

namespace survcore {
namespace rf {

constexpr double PI = 3.14159265358979323846;

enum Family { SURVIVAL = 0, COMPETING = 1, REGRESSION = 2, CLASSIFICATION = 3, MIXED = 4, MOMENT = 5 };
enum Rule {
  LOGRANK = 0, LOGRANKSCORE = 1, MAXSTAT = 2, CINDEX = 3, BSGRADIENT = 4, CONSERVE = 5, GRAY = 6, LOGRANKCR = 7,
  VARIANCE = 8, GINI = 9, HELLINGER = 10, MAHALANOBIS = 11, CTREE = 12
};
// gradient moment of family MOMENT
enum Moment { MOMENT_QUANTILE = 0, MOMENT_CAUSAL = 1, MOMENT_IV = 2, MOMENT_SCORE = 3 };

// positions of the integer and double options
enum IOpt { I_MTRY, I_NODESIZE, I_MINEVENT, I_DEPTH, I_NSPLIT, I_SAMPLE, I_HONEST, I_GROUP, I_UNIFORM, I_OBLIQUE, I_NCAUSE,
            I_MOMENT, I_NPROB, I_LEN };
enum DOpt { D_FRACTION, D_HONEST, D_ALPHA, D_MINPROP, D_PROB };  // D_PROB: first of I_NPROB probabilities

// ---- random numbers: splitmix64 (Steele, Lea & Flood 2014) ----
struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed) {}
  std::uint64_t next() {
    std::uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  double unif() { return (static_cast<double>(next() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
  int below(int n) { const int k = static_cast<int>(unif() * n); return k < n ? k : n - 1; }
  // uniform on (0, 1) determined by the arguments (missing values in prediction: the same row always takes the same branch)
  static double hashed(std::uint64_t a, std::uint64_t b, std::uint64_t c) {
    Rng r(a * 0x9E3779B97F4A7C15ULL ^ (b << 32) ^ c);
    return r.unif();
  }
};

struct Data {
  int n = 0, p = 0, q = 0;
  const double* X = nullptr;   // n x p row-major, NaN missing
  const int* xtype = nullptr;  // 0 numeric, 1 ordered, k >= 2 nominal with levels 0..k-1
  const double* Y = nullptr;   // n x q row-major; survival families: time, status, entry
  const int* ytype = nullptr;  // q; 0 numeric, k >= 2 classes 0..k-1
  const int* id = nullptr;     // subject of a row or null
  const int* cluster = nullptr;
  const double* w = nullptr;   // sampling weights or null
  const int* rank = nullptr;   // n x p row-major position of each value in its column (equal values: equal rank), or null
  const int* time_rank = nullptr;  // survival families without entry times: position of the time of a row among the distinct times, or null
  int ntime = 0;                   // number of distinct times
  double x(int i, int j) const { return X[static_cast<std::size_t>(i) * p + j]; }
  double y(int i, int j) const { return Y[static_cast<std::size_t>(i) * q + j]; }
};

struct Options {
  int family = 0, rule = 0;
  int mtry = 1, nodesize = 1, minevent = 0, depth = -1, nsplit = 0, sample = 0, honest = 0, group = 1, uniform = 0, oblique = 0,
      ncause = 1, moment = 0, nprob = 0;
  double fraction = 0.632, honest_fraction = 0.5, alpha = 0.05, minprop = 0.1;
  const double* prob = nullptr;
  const double* cause_w = nullptr;
};

// One tree as flat arrays. var: -1 terminal, >= 0 covariate, -2 linear combination (coef), -3 never used.
struct Tree {
  std::vector<int> var, left, right, coef_start, coef_n, level_start;
  std::vector<double> cut, miss;  // miss: share of the non-missing node members sent left
  std::vector<double> gain;       // split statistic of the node (split importance)
  std::vector<int> coef_var;
  std::vector<double> coef_val;
  std::vector<std::uint32_t> level_bits;
  int add() {
    var.push_back(-1); left.push_back(-1); right.push_back(-1); coef_start.push_back(-1); coef_n.push_back(0);
    level_start.push_back(-1); cut.push_back(0.0); miss.push_back(0.5); gain.push_back(0.0);
    return static_cast<int>(var.size()) - 1;
  }
};

// Read-only view of one stored tree.
struct TreeView {
  const int *var, *left, *right, *coef_start, *coef_n, *level_start, *coef_var;
  const double *cut, *miss, *coef_val;
  const std::uint32_t* level_bits;
};

// side of value v of covariate j at node h: true left
inline bool go_left(const TreeView& t, const int* xtype, int h, int j, double v) {
  if (xtype[j] >= 2) {
    const int k = static_cast<int>(v);
    if (k < 0 || k >= xtype[j]) return false;
    return (t.level_bits[t.level_start[h] + k / 32] >> (k % 32)) & 1U;
  }
  return v <= t.cut[h];
}

// terminal node of row i of X (p columns). force: covariate whose splits are replaced (mode 1: random daughter, mode 2: opposite
// daughter); value: replacement of covariate force (mode 3).
inline int drop_row(const TreeView& t, const int* xtype, const double* row, std::uint64_t key, int force = -1, int mode = 0,
                    double value = 0.0, Rng* rng = nullptr) {
  int h = 0;
  while (t.var[h] != -1) {
    bool left;
    const int j = t.var[h];
    if (j == -2) {
      double s = 0.0;
      bool na = false, touched = false;
      for (int k = 0; k < t.coef_n[h]; ++k) {
        const int v = t.coef_var[t.coef_start[h] + k];
        double x = row[v];
        if (v == force) { touched = true; if (mode == 3) x = value; }
        if (std::isnan(x)) na = true;
        s += t.coef_val[t.coef_start[h] + k] * x;
      }
      left = na ? Rng::hashed(key, h, 1) < t.miss[h] : s <= t.cut[h];
      if (touched && mode == 1) left = rng->unif() < 0.5;
      if (touched && mode == 2) left = !left;
    } else {
      double v = row[j];
      if (j == force && mode == 3) v = value;
      left = std::isnan(v) ? Rng::hashed(key, h, static_cast<std::uint64_t>(j) + 2) < t.miss[h] : go_left(t, xtype, h, j, v);
      if (j == force && mode == 1) left = rng->unif() < 0.5;
      if (j == force && mode == 2) left = !left;
    }
    h = left ? t.left[h] : t.right[h];
  }
  return h;
}

// ---- in-bag sampling ----
// code[i]: 0 out of bag, v > 0 used v times; with honesty v > 0 splitting sample, v < 0 estimation sample.
inline void draw_sample(const Data& d, const Options& o, std::uint64_t tree_seed, std::uint64_t group_seed, int* code) {
  const int n = d.n;
  // units: clusters, else subjects, else rows
  const int* unit = d.cluster ? d.cluster : d.id;
  int nu = n;
  if (unit) { nu = 0; for (int i = 0; i < n; ++i) nu = std::max(nu, unit[i] + 1); }
  std::vector<double> uw(nu, d.w ? 0.0 : 1.0);
  if (d.w) for (int i = 0; i < n; ++i) { const int u = unit ? unit[i] : i; uw[u] = std::max(uw[u], d.w[i]); }
  std::vector<int> cnt(nu, 0);
  Rng rng(tree_seed);
  std::vector<int> pool(nu);
  std::iota(pool.begin(), pool.end(), 0);
  double fraction = o.fraction;
  if (o.group > 1) {  // little bags: the trees of a group subsample one half sample
    Rng g(group_seed);
    for (int i = 0; i < nu / 2; ++i) std::swap(pool[i], pool[i + g.below(nu - i)]);
    pool.resize(std::max(1, nu / 2));
    fraction = std::min(1.0, 2.0 * o.fraction);
  }
  const int m = static_cast<int>(pool.size());
  if (o.sample == 2) {
    for (int u : pool) cnt[u] = 1;
  } else if (o.sample == 3) {
    // balanced sampling of class imbalance: from every class as many rows as the rarest class has, with replacement (balanced
    // random forest of Chen, Liaw & Breiman 2004, as stated by O'Brien & Ishwaran 2019); classification without units or weights
    std::vector<std::vector<int>> members;
    for (int u : pool) {
      const std::size_t k = static_cast<std::size_t>(d.y(u, 0));
      if (k >= members.size()) members.resize(k + 1);
      members[k].push_back(u);
    }
    std::size_t rarest = pool.size();
    for (const auto& c : members)
      if (!c.empty()) rarest = std::min(rarest, c.size());
    for (const auto& c : members)
      if (!c.empty())
        for (std::size_t i = 0; i < rarest; ++i) ++cnt[c[rng.below(static_cast<int>(c.size()))]];
  } else {
    const int size = std::max(1, std::min(o.sample == 1 ? m : std::numeric_limits<int>::max(),
                                          static_cast<int>(std::llround(fraction * m))));
    if (o.sample == 0) {  // with replacement, probabilities proportional to the weights
      std::vector<double> cum(m);
      double s = 0.0;
      for (int i = 0; i < m; ++i) { s += uw[pool[i]]; cum[i] = s; }
      for (int k = 0; k < size; ++k) {
        const std::size_t i = std::upper_bound(cum.begin(), cum.end(), rng.unif() * s) - cum.begin();
        ++cnt[pool[std::min<std::size_t>(i, m - 1)]];
      }
    } else if (!d.w) {
      for (int i = 0; i < size; ++i) { std::swap(pool[i], pool[i + rng.below(m - i)]); cnt[pool[i]] = 1; }
    } else {  // weighted, without replacement: the largest keys u^(1/w) (Efraimidis & Spirakis 2006)
      std::vector<std::pair<double, int>> key(m);
      for (int i = 0; i < m; ++i)
        key[i] = {uw[pool[i]] > 0 ? std::log(rng.unif()) / uw[pool[i]] : -std::numeric_limits<double>::infinity(), pool[i]};
      std::partial_sort(key.begin(), key.begin() + size, key.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
      for (int i = 0; i < size; ++i) if (uw[key[i].second] > 0) cnt[key[i].second] = 1;
    }
  }
  if (o.honest) {
    std::vector<int> in;
    for (int u = 0; u < nu; ++u) if (cnt[u]) in.push_back(u);
    const int k = static_cast<int>(in.size());
    const int ns = std::max(1, std::min(k - 1, static_cast<int>(std::llround(o.honest_fraction * k))));
    for (int i = 0; i < ns; ++i) std::swap(in[i], in[i + rng.below(k - i)]);
    for (int i = ns; i < k; ++i) cnt[in[i]] = -cnt[in[i]];
  }
  for (int i = 0; i < n; ++i) code[i] = cnt[unit ? unit[i] : i];
}

// ---- two-sided upper tail of the maximally selected rank statistic (Lausen & Schumacher 1992; Lausen et al. 1994) ----
// b: the maximum; nl: left sizes of all candidate cut points, ascending; n: node size; e1 < e2 the extreme shares.
inline double maxstat_pvalue(double b, const std::vector<double>& nl, double n, double e1, double e2) {
  if (!(b > 0.0)) return 1.0;
  const double phi = std::exp(-0.5 * b * b) / std::sqrt(2.0 * PI);
  double p1 = 1.0;
  if (e1 > 0.0 && e2 < 1.0 && e2 > e1 && b > 1.0)
    p1 = 4.0 * phi / b + phi * (b - 1.0 / b) * std::log(e2 * (1.0 - e1) / ((1.0 - e2) * e1));
  double D = 0.0;
  for (std::size_t k = 0; k + 1 < nl.size(); ++k) {
    const double i = nl[k], j = nl[k + 1];
    const double r = 1.0 - i * (n - j) / ((n - i) * j);
    if (!(r > 0.0)) continue;
    const double t = std::sqrt(r);
    D += std::exp(-0.5 * b * b) / PI * (t - (b * b / 4.0 - 1.0) * t * t * t / 6.0);
  }
  const double p2 = std::erfc(b / std::sqrt(2.0)) + D;
  return std::max(0.0, std::min(1.0, std::min(p1 > 0 ? p1 : 1.0, p2 > 0 ? p2 : 1.0)));
}

// log-rank scores a_i = delta_i - sum_{t_k <= T_i} d_k / (n - #{T < t_k}) of the members (Wright et al. 2017, sec. 2, with the
// counts Gamma_k of observations with time up to Z_k replaced by the risk set at each distinct event time)
inline void logrank_scores(const std::vector<double>& time, const std::vector<int>& event, const std::vector<int>& mult,
                           std::vector<double>& a) {
  const int m = static_cast<int>(time.size());
  std::vector<int> o(m);
  std::iota(o.begin(), o.end(), 0);
  std::sort(o.begin(), o.end(), [&](int i, int j) { return time[i] < time[j]; });
  double atrisk = 0.0;
  for (int i = 0; i < m; ++i) atrisk += mult[i];
  double H = 0.0;
  for (int i = 0; i < m;) {
    int k = i;
    double d = 0.0, c = 0.0;
    while (k < m && time[o[k]] == time[o[i]]) { c += mult[o[k]]; d += event[o[k]] ? mult[o[k]] : 0; ++k; }
    if (d > 0) H += d / atrisk;
    for (int r = i; r < k; ++r) a[o[r]] = (event[o[r]] ? 1.0 : 0.0) - H;
    atrisk -= c;
    i = k;
  }
}

// a sum of squares about the mean is more than the rounding error of the raw values (sum of squares raw of N values), whatever
// the unit of the values
inline bool varies(double about_mean, double raw, double N) {
  const double e = 16.0 * std::numeric_limits<double>::epsilon();
  return about_mean > N * e * e * raw;
}

// inverse of a symmetric positive definite matrix in place (d x d); false when singular. floor: smallest scale of a diagonal
// element that counts, 1 for standardised columns, 0 for columns in the units of the data
inline bool spd_inverse(std::vector<double>& A, int d, double floor = 1.0) {
  std::vector<double> L(A);
  for (int j = 0; j < d; ++j) {
    double s = L[j * d + j];
    for (int k = 0; k < j; ++k) s -= L[j * d + k] * L[j * d + k];
    if (!(s > 1e-12 * std::max(floor, std::fabs(A[j * d + j])))) return false;
    L[j * d + j] = std::sqrt(s);
    for (int i = j + 1; i < d; ++i) {
      double v = L[i * d + j];
      for (int k = 0; k < j; ++k) v -= L[i * d + k] * L[j * d + k];
      L[i * d + j] = v / L[j * d + j];
    }
  }
  std::vector<double> Li(static_cast<std::size_t>(d) * d, 0.0);
  for (int j = 0; j < d; ++j) {
    Li[j * d + j] = 1.0 / L[j * d + j];
    for (int i = j + 1; i < d; ++i) {
      double v = 0.0;
      for (int k = j; k < i; ++k) v -= L[i * d + k] * Li[k * d + j];
      Li[i * d + j] = v / L[i * d + i];
    }
  }
  for (int i = 0; i < d; ++i)
    for (int j = 0; j < d; ++j) {
      double v = 0.0;
      for (int k = std::max(i, j); k < d; ++k) v += Li[k * d + i] * Li[k * d + j];
      A[i * d + j] = v;
    }
  return true;
}

// ---- outcome of one node, prepared once and used for every candidate covariate ----
struct Node {
  std::vector<int> row, mult;  // members of the splitting sample
  int m = 0;                   // distinct rows
  double N = 0.0;              // members counted with multiplicity
  // score outcomes: r[i * d + k]
  int d = 0;
  std::vector<double> r;
  double ss = 0.0;             // total sum of squares about the mean (all columns)
  // counts: distinct event times of the node
  std::vector<double> times;
  std::vector<int> first, last, cause;  // member i is at risk at times k in [first, last); cause of its event or 0
  std::vector<int> work;                // ranks of the event times (prepare_node)
  int K = 0, events = 0;
  std::vector<double> arm;  // treatment indicator of the members (causal moments with a third column), else empty
};

inline bool is_count_rule(int rule) { return rule == LOGRANK || rule == CINDEX || rule == CONSERVE || rule == GRAY || rule == LOGRANKCR; }

// centres the columns of the scores; a column that does not vary beyond rounding becomes exactly zero
inline void prepare_scores(Node& nd) {
  std::vector<double> mean(nd.d, 0.0), raw(nd.d, 0.0), ss(nd.d, 0.0);
  for (int i = 0; i < nd.m; ++i)
    for (int k = 0; k < nd.d; ++k) {
      const double v = nd.r[static_cast<std::size_t>(i) * nd.d + k];
      mean[k] += nd.mult[i] * v;
      raw[k] += nd.mult[i] * v * v;
    }
  for (int k = 0; k < nd.d; ++k) mean[k] /= nd.N;
  for (int i = 0; i < nd.m; ++i)
    for (int k = 0; k < nd.d; ++k) {
      double& v = nd.r[static_cast<std::size_t>(i) * nd.d + k];
      v -= mean[k];
      ss[k] += nd.mult[i] * v * v;
    }
  nd.ss = 0.0;
  for (int k = 0; k < nd.d; ++k) {
    if (varies(ss[k], raw[k], nd.N)) { nd.ss += ss[k]; continue; }
    for (int i = 0; i < nd.m; ++i) nd.r[static_cast<std::size_t>(i) * nd.d + k] = 0.0;
  }
}

// Kaplan-Meier of the node: event times, or censoring times when reverse
inline void node_km(const std::vector<double>& time, const std::vector<int>& status, const std::vector<int>& mult, bool reverse,
                    std::vector<double>& t, std::vector<double>& S) {
  const int m = static_cast<int>(time.size());
  std::vector<int> o(m);
  std::iota(o.begin(), o.end(), 0);
  std::sort(o.begin(), o.end(), [&](int i, int j) { return time[i] < time[j]; });
  double n = 0.0;
  for (int i = 0; i < m; ++i) n += mult[i];
  double s = 1.0;
  t.clear(); S.clear();
  for (int i = 0; i < m;) {
    int k = i;
    double d = 0.0, c = 0.0;
    while (k < m && time[o[k]] == time[o[i]]) {
      c += mult[o[k]];
      if ((status[o[k]] > 0) != reverse) d += mult[o[k]];
      ++k;
    }
    if (d > 0) { s *= 1.0 - d / n; t.push_back(time[o[i]]); S.push_back(s); }
    n -= c;
    i = k;
  }
}

inline double step_value(const std::vector<double>& t, const std::vector<double>& S, double x, bool left_limit) {
  const auto it = left_limit ? std::lower_bound(t.begin(), t.end(), x) : std::upper_bound(t.begin(), t.end(), x);
  return it == t.begin() ? 1.0 : S[static_cast<std::size_t>(it - t.begin()) - 1];
}

// builds the node outcome; false when the node cannot be split
// Conditional inference with several score columns (classes, several responses). The quadratic form of Hothorn et al. (2006),
// sec. 2, is c = (t - mu) Sigma^+ (t - mu)', with the generalised inverse of the covariance of the linear statistic, and the
// same form ranks the cut points (two-sample statistic, sec. 3). The centred scores are therefore transformed by L^-1, where
// L L' is the covariance of the scores in the node (Cholesky factorisation, dependent columns such as the last class indicator
// set to zero): afterwards the columns are uncorrelated with unit variance and the sums of squares are those quadratic forms.
inline void whiten_scores(Node& nd) {
  const int d = nd.d;
  std::vector<double> V(static_cast<std::size_t>(d) * d, 0.0), L(V.size(), 0.0), x(d);
  for (int i = 0; i < nd.m; ++i) {
    const double* r = &nd.r[static_cast<std::size_t>(i) * d];
    for (int a = 0; a < d; ++a)
      for (int b = 0; b <= a; ++b) V[static_cast<std::size_t>(a) * d + b] += nd.mult[i] * r[a] * r[b] / nd.N;
  }
  std::vector<char> keep(d, 0);
  for (int a = 0; a < d; ++a) {
    double s = V[static_cast<std::size_t>(a) * d + a];
    for (int k = 0; k < a; ++k) s -= L[static_cast<std::size_t>(a) * d + k] * L[static_cast<std::size_t>(a) * d + k];
    if (!(s > 1e-10 * V[static_cast<std::size_t>(a) * d + a])) continue;
    keep[a] = 1;
    L[static_cast<std::size_t>(a) * d + a] = std::sqrt(s);
    for (int b = a + 1; b < d; ++b) {
      double t = V[static_cast<std::size_t>(b) * d + a];
      for (int k = 0; k < a; ++k) t -= L[static_cast<std::size_t>(b) * d + k] * L[static_cast<std::size_t>(a) * d + k];
      L[static_cast<std::size_t>(b) * d + a] = t / L[static_cast<std::size_t>(a) * d + a];
    }
  }
  for (int i = 0; i < nd.m; ++i) {
    double* r = &nd.r[static_cast<std::size_t>(i) * d];
    for (int a = 0; a < d; ++a) {
      if (!keep[a]) { x[a] = 0.0; continue; }
      double t = r[a];
      for (int k = 0; k < a; ++k) t -= L[static_cast<std::size_t>(a) * d + k] * x[k];
      x[a] = t / L[static_cast<std::size_t>(a) * d + a];
    }
    std::copy(x.begin(), x.end(), r);
  }
}

inline bool prepare_node(const Data& dat, const Options& o, Node& nd) {
  const int m = nd.m;
  if ((o.family == SURVIVAL || o.family == COMPETING) && dat.time_rank && is_count_rule(o.rule)) {
    // the same positions of the node members among the event times of the node from the ranks of the times
    nd.events = 0;
    nd.first.assign(m, 0); nd.last.resize(m); nd.cause.resize(m);
    nd.work.clear();
    for (int i = 0; i < m; ++i) {
      nd.cause[i] = static_cast<int>(dat.y(nd.row[i], 1));
      if (nd.cause[i] > 0) { nd.events += nd.mult[i]; nd.work.push_back(dat.time_rank[nd.row[i]]); }
    }
    if (nd.events == 0) return false;
    if (m > dat.ntime / 8) {                   // a large node: one pass over all distinct times
      std::vector<int> upto(dat.ntime, 0);
      for (int r : nd.work) upto[r] = 1;
      int s = 0;
      for (int& u : upto) { s += u; u = s; }
      nd.K = s;
      for (int i = 0; i < m; ++i) nd.last[i] = upto[dat.time_rank[nd.row[i]]];
    } else {
      std::sort(nd.work.begin(), nd.work.end());
      nd.work.erase(std::unique(nd.work.begin(), nd.work.end()), nd.work.end());
      nd.K = static_cast<int>(nd.work.size());
      for (int i = 0; i < m; ++i) nd.last[i] = static_cast<int>(std::upper_bound(nd.work.begin(), nd.work.end(), dat.time_rank[nd.row[i]]) - nd.work.begin());
    }
    return true;
  }
  if (o.family == SURVIVAL || o.family == COMPETING) {
    std::vector<double> time(m), entry(m, -std::numeric_limits<double>::infinity());
    std::vector<int> status(m);
    nd.events = 0;
    for (int i = 0; i < m; ++i) {
      time[i] = dat.y(nd.row[i], 0);
      status[i] = static_cast<int>(dat.y(nd.row[i], 1));
      if (dat.q > 2) entry[i] = dat.y(nd.row[i], 2);
      if (status[i] > 0) nd.events += nd.mult[i];
    }
    if (nd.events == 0) return false;
    if (is_count_rule(o.rule)) {
      nd.times.clear();
      for (int i = 0; i < m; ++i) if (status[i] > 0) nd.times.push_back(time[i]);
      std::sort(nd.times.begin(), nd.times.end());
      nd.times.erase(std::unique(nd.times.begin(), nd.times.end()), nd.times.end());
      nd.K = static_cast<int>(nd.times.size());
      nd.first.resize(m); nd.last.resize(m); nd.cause = status;
      for (int i = 0; i < m; ++i) {
        nd.first[i] = static_cast<int>(std::upper_bound(nd.times.begin(), nd.times.end(), entry[i]) - nd.times.begin());
        nd.last[i] = static_cast<int>(std::upper_bound(nd.times.begin(), nd.times.end(), time[i]) - nd.times.begin());
      }
      return true;
    }
    if (o.rule == BSGRADIENT) {
      std::vector<double> t, S, tc, G;
      node_km(time, status, nd.mult, false, t, S);
      node_km(time, status, nd.mult, true, tc, G);
      nd.d = o.nprob;
      nd.r.assign(static_cast<std::size_t>(m) * nd.d, 0.0);
      for (int q = 0; q < nd.d; ++q) {
        // the quantile time: the last event time with S(t) > 1 - prob (as in randomForestSRC, stackAndGetQETime)
        int k = 0;
        while (k < static_cast<int>(t.size()) && S[k] > 1.0 - o.prob[q]) ++k;
        if (k == 0) continue;
        const double tau = t[k - 1];
        const double Gt = step_value(tc, G, tau, true);
        const double Gprev = k >= 2 ? step_value(tc, G, t[k - 2], true) : 1.0;
        std::vector<double> w(m, 0.0);
        double den = 0.0, num = 0.0;
        bool bad = false;
        for (int i = 0; i < m; ++i) {
          if (time[i] > tau) { if (Gt > 0) w[i] = 1.0 / Gt; else bad = true; }
          else if (status[i] > 0) { if (Gprev > 0) w[i] = 1.0 / Gprev; else bad = true; }
          den += nd.mult[i] * w[i];
          if (time[i] > tau) num += nd.mult[i] * w[i];
        }
        if (bad || !(den > 0)) return false;
        const double f = num / den;
        for (int i = 0; i < m; ++i)
          nd.r[static_cast<std::size_t>(i) * nd.d + q] = -2.0 * w[i] * ((time[i] > tau ? 1.0 : 0.0) - f);
      }
      prepare_scores(nd);
      return nd.ss > 0.0;
    }
    // log-rank scores (log-rank score, maximally selected, conditional inference)
    nd.d = 1;
    nd.r.assign(m, 0.0);
    logrank_scores(time, status, nd.mult, nd.r);
    prepare_scores(nd);
    return nd.ss > 0.0;
  }
  if (o.family == MOMENT) {
    if (o.moment == MOMENT_QUANTILE) {
      // classes of the response cut at the node quantiles (Athey et al. 2019, sec. 5)
      std::vector<std::pair<double, int>> v(m);
      for (int i = 0; i < m; ++i) v[i] = {dat.y(nd.row[i], 0), i};
      std::sort(v.begin(), v.end());
      std::vector<double> q(o.nprob);
      for (int k = 0; k < o.nprob; ++k) {
        double c = 0.0;
        int i = 0;
        while (i < m - 1 && c + nd.mult[v[i].second] < o.prob[k] * nd.N) c += nd.mult[v[i++].second];
        q[k] = v[i].first;
      }
      nd.d = o.nprob + 1;
      nd.r.assign(static_cast<std::size_t>(m) * nd.d, 0.0);
      for (int i = 0; i < m; ++i) {
        const double y = dat.y(nd.row[i], 0);
        int c = 0;
        while (c < o.nprob && y > q[c]) ++c;
        nd.r[static_cast<std::size_t>(i) * nd.d + c] = 1.0;
      }
    } else {
      // columns of Y: causal (Y, W), instrumental (Y, W, Z), score (numerator, denominator)
      nd.d = 1;
      nd.r.assign(m, 0.0);
      // optional third column of the causal and score moments: the treatment indicator, used by search_cut
      nd.arm.clear();
      if ((o.moment == MOMENT_CAUSAL || o.moment == MOMENT_SCORE) && dat.q >= 3)
        for (int i = 0; i < m; ++i) nd.arm.push_back(dat.y(nd.row[i], 2));
      if (o.moment == MOMENT_SCORE) {
        double a = 0.0, b = 0.0;
        for (int i = 0; i < m; ++i) { a += nd.mult[i] * dat.y(nd.row[i], 0); b += nd.mult[i] * dat.y(nd.row[i], 1); }
        if (!(std::fabs(b) > 0)) return false;
        const double tau = a / b, A = b / nd.N;
        for (int i = 0; i < m; ++i) nd.r[i] = (dat.y(nd.row[i], 0) - tau * dat.y(nd.row[i], 1)) / A;
      } else {
        const int zc = o.moment == MOMENT_IV ? 2 : 1;
        double ym = 0, wm = 0, zm = 0;
        for (int i = 0; i < m; ++i) {
          ym += nd.mult[i] * dat.y(nd.row[i], 0); wm += nd.mult[i] * dat.y(nd.row[i], 1); zm += nd.mult[i] * dat.y(nd.row[i], zc);
        }
        ym /= nd.N; wm /= nd.N; zm /= nd.N;
        double num = 0, A = 0, zz = 0, ww = 0, zraw = 0, wraw = 0;
        for (int i = 0; i < m; ++i) {
          const double z = dat.y(nd.row[i], zc) - zm, w = dat.y(nd.row[i], 1) - wm;
          zz += nd.mult[i] * z * z; zraw += nd.mult[i] * dat.y(nd.row[i], zc) * dat.y(nd.row[i], zc);
          ww += nd.mult[i] * w * w; wraw += nd.mult[i] * dat.y(nd.row[i], 1) * dat.y(nd.row[i], 1);
          num += nd.mult[i] * z * (dat.y(nd.row[i], 0) - ym);
          A += nd.mult[i] * z * (dat.y(nd.row[i], 1) - wm);
        }
        if (!varies(zz, zraw, nd.N) || !varies(ww, wraw, nd.N) || !(std::fabs(A) > 1e-12 * std::sqrt(zz) * std::sqrt(ww))) return false;
        const double tau = num / A;
        A /= nd.N;
        for (int i = 0; i < m; ++i)
          nd.r[i] = (dat.y(nd.row[i], zc) - zm) * (dat.y(nd.row[i], 0) - ym - (dat.y(nd.row[i], 1) - wm) * tau) / A;
      }
    }
    prepare_scores(nd);
    return nd.ss > 0.0;
  }
  // numeric and class responses: dummy columns per class; in several responses each numeric column is scaled to unit node
  // variance (Tang & Ishwaran 2017, sec. 2)
  std::vector<int> start(dat.q + 1, 0);
  for (int j = 0; j < dat.q; ++j) start[j + 1] = start[j] + (dat.ytype[j] >= 2 ? dat.ytype[j] : 1);
  nd.d = start[dat.q];
  nd.r.assign(static_cast<std::size_t>(m) * nd.d, 0.0);
  for (int j = 0; j < dat.q; ++j) {
    if (dat.ytype[j] >= 2) {
      for (int i = 0; i < m; ++i) nd.r[static_cast<std::size_t>(i) * nd.d + start[j] + static_cast<int>(dat.y(nd.row[i], j))] = 1.0;
    } else {
      double scale = 1.0;
      if (dat.q > 1 && o.rule != MAHALANOBIS) {
        double s = 0, raw = 0, s2 = 0;
        for (int i = 0; i < m; ++i) { const double y = dat.y(nd.row[i], j); s += nd.mult[i] * y; raw += nd.mult[i] * y * y; }
        for (int i = 0; i < m; ++i) { const double e = dat.y(nd.row[i], j) - s / nd.N; s2 += nd.mult[i] * e * e; }
        scale = varies(s2, raw, nd.N) ? 1.0 / std::sqrt(s2 / nd.N) : 0.0;
      }
      for (int i = 0; i < m; ++i) nd.r[static_cast<std::size_t>(i) * nd.d + start[j]] = scale * dat.y(nd.row[i], j);
    }
  }
  prepare_scores(nd);
  if (!(nd.ss > 0.0)) return false;
  if (o.rule == MAHALANOBIS && nd.d > 1) {  // Segal & Xiao (2011), eq. 2: whiten with the node covariance of the responses
    const int d = nd.d;
    std::vector<double> V(static_cast<std::size_t>(d) * d, 0.0);
    for (int i = 0; i < m; ++i)
      for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) V[a * d + b] += nd.mult[i] * nd.r[static_cast<std::size_t>(i) * d + a] * nd.r[static_cast<std::size_t>(i) * d + b] / nd.N;
    if (!spd_inverse(V, d, 0.0)) return true;  // singular covariance: the unweighted criterion
    std::vector<double> L(static_cast<std::size_t>(d) * d, 0.0);
    for (int j = 0; j < d; ++j) {
      double s = V[j * d + j];
      for (int k = 0; k < j; ++k) s -= L[j * d + k] * L[j * d + k];
      L[j * d + j] = std::sqrt(std::max(s, 0.0));
      for (int i = j + 1; i < d; ++i) {
        double v = V[i * d + j];
        for (int k = 0; k < j; ++k) v -= L[i * d + k] * L[j * d + k];
        L[i * d + j] = L[j * d + j] > 0 ? v / L[j * d + j] : 0.0;
      }
    }
    std::vector<double> z(d);
    nd.ss = 0.0;
    for (int i = 0; i < m; ++i) {
      double* r = &nd.r[static_cast<std::size_t>(i) * d];
      for (int k = 0; k < d; ++k) { double v = 0; for (int a = k; a < d; ++a) v += L[a * d + k] * r[a]; z[k] = v; }
      for (int k = 0; k < d; ++k) { r[k] = z[k]; nd.ss += nd.mult[i] * z[k] * z[k]; }
    }
  }
  return true;
}

// ---- accumulator of the left daughter ----
struct Accum {
  const Node& nd;
  const Options& o;
  double nl = 0.0;
  std::vector<double> S;                          // score sums
  std::vector<double> start, stop, comp, ev;      // counts of the left daughter and (all) of the node
  std::vector<double> Y, D;                       // node risk sets and events (per cause: D[c * K + k])
  std::vector<double> Yg;                         // node modified risk sets per cause
  // log-rank rules: with l at risk on the left, the expected events are h l and the hypergeometric variance is g l - q l^2,
  // where h = D / Y, g = D (Y - D) / {Y (Y - 1)}, q = g / Y; the three do not depend on the cut
  std::vector<double> h, g, q;
  int nc = 1;
  Accum(const Node& node, const Options& opt) : nd(node), o(opt) {
    if (!is_count_rule(o.rule)) { S.assign(nd.d, 0.0); return; }
    nc = o.family == COMPETING ? o.ncause : 1;
    const int K = nd.K;
    start.assign(K + 1, 0.0); stop.assign(K + 1, 0.0); comp.assign(static_cast<std::size_t>(nc) * (K + 1), 0.0);
    ev.assign(static_cast<std::size_t>(nc) * K, 0.0);
    for (int i = 0; i < nd.m; ++i) push(i);
    Y.assign(K, 0.0); D = ev;
    Yg.assign(static_cast<std::size_t>(nc) * K, 0.0);
    risk(Y.data(), Yg.data());
    if (o.rule == LOGRANK || o.rule == LOGRANKCR || o.rule == GRAY) {
      h.assign(static_cast<std::size_t>(nc) * K, 0.0); g = h; q = h;
      for (int j = 0; j < nc; ++j)
        for (int k = 0; k < K; ++k) {
          const std::size_t a = static_cast<std::size_t>(j) * K + k;
          const double y = o.rule == GRAY ? Yg[a] : Y[k], d = D[a];
          if (d == 0.0 || y <= 0.0) continue;
          h[a] = d / y;
          if (y > 1.0) { g[a] = h[a] * (y - d) / (y - 1.0); q[a] = g[a] / y; }
        }
    }
    clear();
  }
  void clear() {
    nl = 0.0;
    std::fill(S.begin(), S.end(), 0.0);
    std::fill(start.begin(), start.end(), 0.0); std::fill(stop.begin(), stop.end(), 0.0);
    std::fill(comp.begin(), comp.end(), 0.0); std::fill(ev.begin(), ev.end(), 0.0);
  }
  void push(int i) {
    const double w = nd.mult[i];
    nl += w;
    if (!is_count_rule(o.rule)) {
      for (int k = 0; k < nd.d; ++k) S[k] += w * nd.r[static_cast<std::size_t>(i) * nd.d + k];
      return;
    }
    const int a = nd.first[i], b = nd.last[i], c = nd.cause[i];
    if (b <= a) return;
    start[a] += w; stop[b] += w;
    if (c > 0) {
      const int cc = o.family == COMPETING ? c - 1 : 0;
      ev[static_cast<std::size_t>(cc) * nd.K + b - 1] += w;
      if (o.rule == GRAY)  // at risk for the other causes after the competing event
        for (int j = 0; j < nc; ++j) if (j != cc) comp[static_cast<std::size_t>(j) * (nd.K + 1) + b] += w;
    }
  }
  void risk(double* y, double* yg) const {
    double s = 0.0;
    for (int k = 0; k < nd.K; ++k) { s += start[k] - stop[k]; y[k] = s; }
    if (o.rule == GRAY)
      for (int j = 0; j < nc; ++j) {
        double c = 0.0;
        for (int k = 0; k < nd.K; ++k) { c += comp[static_cast<std::size_t>(j) * (nd.K + 1) + k]; yg[static_cast<std::size_t>(j) * nd.K + k] = y[k] + c; }
      }
  }
  // statistic of the current split, larger is better; negative: not admissible
  double score(std::vector<double>& work) const {
    const double N = nd.N, nr = N - nl;
    if (!is_count_rule(o.rule)) {
      if (o.rule == HELLINGER) {
        // two classes: S holds centred class sums; the raw counts are recovered from the node proportions
        double n1 = 0, l1 = 0;
        for (int i = 0; i < nd.m; ++i) n1 += nd.mult[i] * (nd.r[static_cast<std::size_t>(i) * 2 + 1] > 0 ? 1 : 0);
        const double pbar = n1 / N;
        l1 = S[1] + nl * pbar;
        const double n0 = N - n1, l0 = nl - l1;
        if (!(n1 > 0 && n0 > 0)) return -1.0;
        const double a = std::sqrt(std::max(l1, 0.0) / n1) - std::sqrt(std::max(l0, 0.0) / n0);
        const double b = std::sqrt(std::max(n1 - l1, 0.0) / n1) - std::sqrt(std::max(n0 - l0, 0.0) / n0);
        return std::sqrt(a * a + b * b);
      }
      double s = 0.0;
      for (int k = 0; k < nd.d; ++k) s += S[k] * S[k];
      return s * N / (nl * nr);  // between-daughter sum of squares (the scores are centred)
    }
    const int K = nd.K;
    work.resize(static_cast<std::size_t>(K) * (nc + 1));
    double* yl = work.data();
    double* ylg = yl + K;
    risk(yl, ylg);
    if (o.rule == CINDEX) {
      // Harrell's C of the daughter indicator (left as higher risk), ties in the indicator 1/2 (Schmid et al. 2016, sec. 3)
      double conc = 0, pairs = 0;
      for (int k = 0; k < K; ++k) {
        double d = 0, dl = 0;
        for (int j = 0; j < nc; ++j) { d += D[static_cast<std::size_t>(j) * K + k]; dl += ev[static_cast<std::size_t>(j) * K + k]; }
        const double later = Y[k] - d, later_l = yl[k] - dl, later_r = later - later_l;
        pairs += d * later;
        conc += dl * (later_r + 0.5 * later_l) + (d - dl) * 0.5 * later_r;
      }
      return pairs > 0 ? std::fabs(conc / pairs - 0.5) : -1.0;
    }
    if (o.rule == CONSERVE) {
      auto side = [&](bool left, double& n1) {
        double H = 0.0, sum = 0.0;
        for (int k = 0; k < K; ++k) {
          const double y = left ? yl[k] : Y[k] - yl[k], d = left ? ev[k] : D[k] - ev[k];
          const double next = k + 1 < K ? (left ? yl[k + 1] : Y[k + 1] - yl[k + 1]) : 0.0;
          if (y > 0) H += d / y;
          if (k + 1 < K) sum += (y - next) * next * H;
          if (k == 0) n1 = y;
        }
        return sum;
      };
      double a = 0, b = 0;
      const double l = side(true, a), r = side(false, b);
      return a + b > 0 ? 1.0 / (1.0 + (a * l + b * r) / (a + b)) : -1.0;
    }
    double num = 0.0, var = 0.0, wmax = 0.0;
    for (int j = 0; j < nc; ++j) {
      const double wj = o.family == COMPETING && o.cause_w ? o.cause_w[j] : 1.0;
      if (wj == 0.0) continue;
      wmax = std::max(wmax, std::fabs(wj));
      const std::size_t at = static_cast<std::size_t>(j) * K;
      const double *l = o.rule == GRAY ? ylg + at : yl, *e = ev.data() + at, *hj = h.data() + at, *gj = g.data() + at, *qj = q.data() + at;
      double seen = 0.0, expected = 0.0, V = 0.0;
      for (int k = 0; k < K; ++k) {
        seen += e[k];
        expected += hj[k] * l[k];
        V += l[k] * (gj[k] - qj[k] * l[k]);
      }
      const double U = seen - expected;
      num += wj * U;
      var += wj * wj * V;
    }
    return var > 1e-12 * wmax * wmax ? std::fabs(num) / std::sqrt(var) : -1.0;
  }
};

struct Split {
  double score = -1.0, p = 2.0, cut = 0.0, miss = 0.5;
  int var = -1;
  std::vector<std::uint32_t> bits;
  std::vector<int> cvar;
  std::vector<double> cval;
};

// working arrays of the cut search, owned by the tree being grown (one per thread of work) and reused at every node
struct CutBuffers {
  std::vector<std::pair<double, int>> v;
  std::vector<std::uint64_t> key, spare;
  std::vector<double> work;
};

// uniform random cut points of a score rule: neither the order of the values nor their ranks are needed
inline bool cuts_without_order(const Options& o) {
  return o.uniform && o.nsplit > 0 && o.rule != MAXSTAT && o.rule != CTREE && o.rule != HELLINGER && !is_count_rule(o.rule);
}

// the value that a criterion must exceed to replace the best one. Cut points that divide the members equally well have the same criterion up to rounding;
// without the margin the last bit, which depends on the compiler and the processor, would choose between them (numerical extension: the first one is kept)
inline double beyond(double best) { return best > 0.0 ? best * (1.0 + 1e-10) : best; }

// cut point between two neighbouring values a < b: the midpoint, or a when the midpoint is not below b (two neighbouring floating-point numbers such as
// 0.3 and 0.1 + 0.2, whose midpoint is rounded to one of them); otherwise b would go to the left and a daughter could be empty
inline double between(double a, double b) { const double m = 0.5 * (a + b); return m < b ? m : a; }

// best cut point of one covariate or of one linear combination z of the node members (NaN: missing)
inline void search_cut(const Node& nd, const Options& o, Accum& acc, const std::vector<double>& z, int nlevel, int var,
                       double minchild, Rng& rng, Split& best, CutBuffers& mem, const Data* dat = nullptr) {
  const int m = nd.m;
  // uniform random cut points of a score rule (Geurts et al. 2006, Table 1): the range and one pass for each cut, no sorting
  if (nlevel < 2 && nd.arm.empty() && nd.d <= 2 && cuts_without_order(o)) {
    double lo = std::numeric_limits<double>::infinity(), hi = -lo, total = 0.0;
    for (int i = 0; i < m; ++i) {              // the comparisons are false for a missing value
      const double x = z[i];
      lo = x < lo ? x : lo;
      hi = x > hi ? x : hi;
      total += x == x ? nd.mult[i] : 0.0;
    }
    if (!(lo < hi)) return;
    for (int s = 0; s < o.nsplit; ++s) {
      const double u = lo + rng.unif() * (hi - lo);
      double c = 0.0, s0 = 0.0, s1 = 0.0;
      if (nd.d == 1) {
        for (int i = 0; i < m; ++i) { const double w = z[i] <= u ? nd.mult[i] : 0.0; c += w; s0 += w * nd.r[i]; }
      } else {
        for (int i = 0; i < m; ++i) {
          const double w = z[i] <= u ? nd.mult[i] : 0.0;
          c += w; s0 += w * nd.r[static_cast<std::size_t>(i) * 2]; s1 += w * nd.r[static_cast<std::size_t>(i) * 2 + 1];
        }
      }
      if (c < minchild || total - c < minchild || c <= 0.0 || total - c <= 0.0) continue;
      const double score = (s0 * s0 + s1 * s1) * nd.N / (c * (nd.N - c));
      if (score > beyond(best.score)) { best.score = score; best.var = var; best.cut = u; best.miss = c / total; best.bits.clear(); }
    }
    return;
  }
  std::vector<std::pair<double, int>>& v = mem.v;
  std::vector<std::uint64_t>& key = mem.key;
  v.clear();
  const bool ranked = dat && dat->rank && var >= 0 && nlevel < 2;
  if (ranked) {  // the order of (value, member) from the ranks of the column: one integer comparison per pair
    key.clear();
    for (int i = 0; i < m; ++i)
      if (!std::isnan(z[i]))
        key.push_back(static_cast<std::uint64_t>(dat->rank[static_cast<std::size_t>(nd.row[i]) * dat->p + var]) << 32 | static_cast<std::uint32_t>(i));
    // the members were listed in order, so a stable radix sort on the rank alone gives the order of (rank, member)
    const std::size_t len = key.size();
    if (len < 192) {
      std::sort(key.begin(), key.end());
    } else {
      std::vector<std::uint64_t>& buf = mem.spare;
      buf.resize(len);
      for (int shift = 32; (static_cast<std::uint64_t>(dat->n - 1) >> (shift - 32)) != 0; shift += 8) {
        std::size_t count[257] = {0};
        for (std::uint64_t e : key) ++count[((e >> shift) & 255U) + 1];
        for (int b = 0; b < 256; ++b) count[b + 1] += count[b];
        for (std::uint64_t e : key) buf[count[(e >> shift) & 255U]++] = e;
        key.swap(buf);
      }
    }
    for (std::uint64_t e : key) { const int i = static_cast<int>(e & 0xffffffffU); v.push_back({z[i], i}); }
  } else {
    for (int i = 0; i < m; ++i) if (!std::isnan(z[i])) v.push_back({z[i], i});
  }
  const int k = static_cast<int>(v.size());
  if (k < 2) return;
  // nominal: the levels ordered by the mean outcome of their members (Hastie et al. 2009, sec. 9.2.4)
  std::vector<int> level_order;
  if (nlevel >= 2) {
    std::vector<double> s(nlevel, 0.0), c(nlevel, 0.0);
    for (const auto& e : v) {
      const int l = static_cast<int>(e.first), i = e.second;
      double val;
      if (is_count_rule(o.rule)) val = (nd.cause[i] > 0 ? 1.0 : 0.0) / std::max(1, nd.last[i]);
      else val = nd.r[static_cast<std::size_t>(i) * nd.d + (o.rule == GINI || o.rule == HELLINGER ? std::min(1, nd.d - 1) : 0)];
      s[l] += nd.mult[i] * val; c[l] += nd.mult[i];
    }
    for (int l = 0; l < nlevel; ++l) if (c[l] > 0) level_order.push_back(l);
    std::sort(level_order.begin(), level_order.end(), [&](int a, int b) { return s[a] / c[a] < s[b] / c[b]; });
    std::vector<double> rank(nlevel, -1.0);
    for (std::size_t r = 0; r < level_order.size(); ++r) rank[level_order[r]] = static_cast<double>(r);
    for (auto& e : v) e.first = rank[static_cast<int>(e.first)];
  }
  if (!ranked) std::sort(v.begin(), v.end());
  double total = 0.0;
  for (const auto& e : v) total += nd.mult[e.second];
  // causal splits: each daughter keeps at least minchild members of each treatment arm (Wager & Athey 2018, Definition 4b
  // and Procedure 1). arms(c, a) is asked for increasing positions a, with c members on the left of the cut
  const bool balanced = !nd.arm.empty();
  double treated = 0.0, treated_left = 0.0;
  int counted = 0;
  if (balanced)
    for (const auto& e : v) treated += nd.mult[e.second] * nd.arm[e.second];
  auto arms = [&](double c, int a) {
    if (!balanced) return true;
    for (; counted <= a; ++counted) treated_left += nd.mult[v[counted].second] * nd.arm[v[counted].second];
    return treated_left >= minchild && c - treated_left >= minchild && treated - treated_left >= minchild &&
           total - c - (treated - treated_left) >= minchild;
  };
  // every cut point of a score rule: one pass over the sorted values
  if (o.nsplit <= 0 && o.rule != MAXSTAT && o.rule != CTREE && !is_count_rule(o.rule)) {
    std::vector<double>& work = mem.work;
    double c = 0.0, bs = -1.0, limit = -1.0, bcut = 0.0, bleft = 0.0;
    auto keep = [&](int a, double s) { if (s > limit) { bs = s; limit = beyond(s); bcut = between(v[a].first, v[a + 1].first); bleft = c; } };
    auto admissible = [&](int a) { return v[a].first != v[a + 1].first && c >= minchild && total - c >= minchild && arms(c, a); };
    const double N = nd.N;
    if (nd.d == 1 && o.rule != HELLINGER) {  // the same sums and criterion as Accum::score, without its loops
      double s0 = 0.0;
      for (int a = 0; a + 1 < k; ++a) {
        const int i = v[a].second;
        c += nd.mult[i]; s0 += nd.mult[i] * nd.r[i];
        if (admissible(a)) keep(a, s0 * s0 * N / (c * (N - c)));
      }
    } else if (nd.d == 2 && o.rule != HELLINGER) {
      double s0 = 0.0, s1 = 0.0;
      for (int a = 0; a + 1 < k; ++a) {
        const int i = v[a].second;
        const double m_i = nd.mult[i];
        c += m_i; s0 += m_i * nd.r[static_cast<std::size_t>(i) * 2]; s1 += m_i * nd.r[static_cast<std::size_t>(i) * 2 + 1];
        if (admissible(a)) keep(a, (s0 * s0 + s1 * s1) * N / (c * (N - c)));
      }
    } else {
      acc.clear();
      for (int a = 0; a + 1 < k; ++a) {
        c += nd.mult[v[a].second];
        acc.push(v[a].second);
        if (admissible(a)) keep(a, acc.score(work));
      }
    }
    if (bs < 0 || bs <= beyond(best.score)) return;
    best.score = bs; best.var = var; best.cut = bcut; best.miss = bleft / total;
    best.bits.clear();
    if (nlevel >= 2) {
      best.bits.assign((nlevel + 31) / 32, 0U);
      for (std::size_t r = 0; r < level_order.size(); ++r)
        if (static_cast<double>(r) <= bcut) best.bits[level_order[r] / 32] |= 1U << (level_order[r] % 32);
    }
    return;
  }
  // admissible positions: after member a when the next value differs
  std::vector<int> pos;
  std::vector<double> left;
  {
    double c = 0.0;
    for (int a = 0; a + 1 < k; ++a) {
      c += nd.mult[v[a].second];
      if (v[a].first == v[a + 1].first) continue;
      if (c < minchild || total - c < minchild || !arms(c, a)) continue;
      if (o.rule == MAXSTAT && (c < o.minprop * total || c > (1.0 - o.minprop) * total)) continue;
      pos.push_back(a);
      left.push_back(c);
    }
  }
  if (pos.empty()) return;
  std::vector<double> cuts(pos.size());
  for (std::size_t j = 0; j < pos.size(); ++j) cuts[j] = between(v[pos[j]].first, v[pos[j] + 1].first);
  const bool all = o.nsplit <= 0 || o.rule == MAXSTAT || o.rule == CTREE;
  std::vector<int> use;
  if (!all && o.uniform && nlevel < 2) {  // uniform random cut points (Geurts et al. 2006)
    const double lo = v.front().first, hi = v.back().first;
    for (int s = 0; s < o.nsplit; ++s) {
      const double u = lo + rng.unif() * (hi - lo);
      for (std::size_t j = 0; j < pos.size(); ++j)
        if (u >= v[pos[j]].first && u < v[pos[j] + 1].first) { use.push_back(static_cast<int>(j)); cuts[j] = u; break; }
    }
  } else if (!all && static_cast<int>(pos.size()) > o.nsplit) {  // nsplit of the observed cut points
    std::vector<int> id(pos.size());
    std::iota(id.begin(), id.end(), 0);
    for (int s = 0; s < o.nsplit; ++s) { std::swap(id[s], id[s + rng.below(static_cast<int>(id.size()) - s)]); use.push_back(id[s]); }
  } else {
    use.resize(pos.size());
    std::iota(use.begin(), use.end(), 0);
  }
  if (!all) std::sort(use.begin(), use.end());
  acc.clear();
  std::vector<double> work;
  double bs = -1.0;
  int bj = -1, a = 0;
  for (int j : use) {
    while (a <= pos[j]) acc.push(v[a++].second);
    const double s = acc.score(work);
    if (s > beyond(bs)) { bs = s; bj = j; }
  }
  if (bj < 0 || bs < 0) return;
  double stat = bs, pval = 0.0;
  if (o.rule == MAXSTAT) {  // compare covariates on the p-value scale (Wright et al. 2017)
    const double var_a = nd.ss / (nd.N - 1.0);
    // bs = S^2 N / (nl nr); T^2 = S^2 / (nl nr var_a / N)
    const double T = std::sqrt(bs / var_a);
    pval = maxstat_pvalue(T, left, total, o.minprop, 1.0 - o.minprop);
    stat = T;
    if (pval > best.p || (pval == best.p && stat <= best.score)) return;
  } else if (stat <= beyond(best.score)) {
    return;
  }
  best.score = stat;
  best.p = o.rule == MAXSTAT ? pval : best.p;
  best.var = var;
  best.cut = cuts[bj];
  best.miss = left[bj] / total;
  best.bits.clear();
  if (nlevel >= 2) {
    best.bits.assign((nlevel + 31) / 32, 0U);
    for (std::size_t r = 0; r < level_order.size(); ++r)
      if (static_cast<double>(r) <= cuts[bj]) best.bits[level_order[r] / 32] |= 1U << (level_order[r] % 32);
  }
}

// logarithm of the upper tail of the chi-square distribution. Where the probability itself leaves the range of a double, the
// asymptotic expansion of the incomplete gamma function (Abramowitz & Stegun 1964, 6.5.32) is used, so that covariates with
// very small p-values are still ordered.
inline double log_chisq_sf(double x, double df) {
  const double p = chisq_sf(x, df);
  if (p > 1e-280) return std::log(p);
  const double a = 0.5 * df, y = 0.5 * x;
  double term = 1.0, sum = 1.0;
  for (int k = 1; k <= 8; ++k) { term *= (a - k) / y; sum += term; }
  return (a - 1.0) * std::log(y) - y - lgamma_mt(a) + std::log(sum);
}

// logarithm of the p-value of the independence test of covariate and node scores (Hothorn et al. 2006, eqs. 1-4; asymptotic
// quadratic form); 1 (not a logarithm of a probability) when there is nothing to test
inline double ctree_pvalue(const Node& nd, const std::vector<double>& z, int nlevel) {
  double N = 0.0;
  std::vector<double> hm(nd.d, 0.0);
  for (int i = 0; i < nd.m; ++i)
    if (!std::isnan(z[i])) {
      N += nd.mult[i];
      for (int k = 0; k < nd.d; ++k) hm[k] += nd.mult[i] * nd.r[static_cast<std::size_t>(i) * nd.d + k];
    }
  if (N < 2) return 1.0;
  for (double& h : hm) h /= N;
  std::vector<double> V(nd.d, 0.0);  // diagonal of the influence covariance
  for (int i = 0; i < nd.m; ++i)
    if (!std::isnan(z[i]))
      for (int k = 0; k < nd.d; ++k) {
        const double e = nd.r[static_cast<std::size_t>(i) * nd.d + k] - hm[k];
        V[k] += nd.mult[i] * e * e / N;
      }
  double stat = 0.0;
  int df = 0;
  if (nlevel >= 2) {
    std::vector<double> c(nlevel, 0.0), s(static_cast<std::size_t>(nlevel) * nd.d, 0.0);
    for (int i = 0; i < nd.m; ++i)
      if (!std::isnan(z[i])) {
        const int l = static_cast<int>(z[i]);
        c[l] += nd.mult[i];
        for (int k = 0; k < nd.d; ++k) s[static_cast<std::size_t>(l) * nd.d + k] += nd.mult[i] * (nd.r[static_cast<std::size_t>(i) * nd.d + k] - hm[k]);
      }
    int used = 0;
    for (int l = 0; l < nlevel; ++l) used += c[l] > 0;
    for (int k = 0; k < nd.d; ++k) {
      if (!(V[k] > 0) || used < 2) continue;
      for (int l = 0; l < nlevel; ++l)
        if (c[l] > 0) stat += s[static_cast<std::size_t>(l) * nd.d + k] * s[static_cast<std::size_t>(l) * nd.d + k] / c[l] * (N - 1.0) / (N * V[k]);
      df += used - 1;
    }
  } else {
    double gm = 0.0, g2 = 0.0;
    for (int i = 0; i < nd.m; ++i) if (!std::isnan(z[i])) gm += nd.mult[i] * z[i];
    gm /= N;
    for (int i = 0; i < nd.m; ++i) if (!std::isnan(z[i])) g2 += nd.mult[i] * (z[i] - gm) * (z[i] - gm);
    for (int k = 0; k < nd.d; ++k) {
      if (!(V[k] > 0) || !(g2 > 0)) continue;
      double T = 0.0;
      for (int i = 0; i < nd.m; ++i) if (!std::isnan(z[i])) T += nd.mult[i] * (z[i] - gm) * (nd.r[static_cast<std::size_t>(i) * nd.d + k] - hm[k]);
      stat += T * T * (N - 1.0) / (N * V[k] * g2);
      ++df;
    }
  }
  if (df == 0) return 1.0;
  return log_chisq_sf(stat, df);
}

// coefficients of a linear combination of the numeric covariates cand. Survival outcomes: one Newton step of the Cox partial
// likelihood from zero (Jaeger et al. 2024, sec. 2). Other outcomes: the same step for a normal likelihood, that is the least
// squares fit of one column of the node scores (drawn at random when there are several) on the standardised covariates
// (extension of Jaeger et al. 2024 to these outcomes, project rule 10c). A singular system: uniform random coefficients
// (Breiman 2001, sec. 5).
inline bool combination(const Data& dat, const Options& o, const Node& nd, const std::vector<int>& cand, Rng& rng,
                        std::vector<double>& beta) {
  const int d = static_cast<int>(cand.size());
  beta.assign(d, 0.0);
  std::vector<double> mean(d, 0.0), sd(d, 0.0);
  for (int a = 0; a < d; ++a) {
    double s = 0, s2 = 0, n = 0;
    for (int i = 0; i < nd.m; ++i) {
      const double x = dat.x(nd.row[i], cand[a]);
      if (std::isnan(x)) continue;
      s += nd.mult[i] * x; s2 += nd.mult[i] * x * x; n += nd.mult[i];
    }
    if (n < 2) return false;
    mean[a] = s / n;
    double ss = 0.0;
    for (int i = 0; i < nd.m; ++i) {
      const double x = dat.x(nd.row[i], cand[a]);
      if (!std::isnan(x)) ss += nd.mult[i] * (x - mean[a]) * (x - mean[a]);
    }
    sd[a] = varies(ss, s2, n) ? std::sqrt(ss / n) : 0.0;
  }
  if (o.family != SURVIVAL && o.family != COMPETING) {
    const int column = nd.d > 1 ? rng.below(nd.d) : 0;
    std::vector<double> A(static_cast<std::size_t>(d) * d, 0.0), g(d, 0.0), z(d);
    double ybar = 0.0;
    for (int i = 0; i < nd.m; ++i) ybar += nd.mult[i] * nd.r[static_cast<std::size_t>(i) * nd.d + column] / nd.N;
    for (int i = 0; i < nd.m; ++i) {
      for (int a = 0; a < d; ++a) {
        const double v = dat.x(nd.row[i], cand[a]);
        z[a] = std::isnan(v) || !(sd[a] > 0) ? 0.0 : (v - mean[a]) / sd[a];
      }
      const double e = nd.r[static_cast<std::size_t>(i) * nd.d + column] - ybar;
      for (int a = 0; a < d; ++a) {
        g[a] += nd.mult[i] * z[a] * e;
        for (int c = 0; c < d; ++c) A[a * d + c] += nd.mult[i] * z[a] * z[c];
      }
    }
    if (spd_inverse(A, d)) {
      for (int a = 0; a < d; ++a) {
        double v = 0;
        for (int c = 0; c < d; ++c) v += A[a * d + c] * g[c];
        beta[a] = sd[a] > 0 ? v / sd[a] : 0.0;
      }
    } else {
      for (int a = 0; a < d; ++a) beta[a] = sd[a] > 0 ? (2.0 * rng.unif() - 1.0) / sd[a] : 0.0;
    }
    return true;
  }
  const int m = nd.m;
  std::vector<int> ord(m);
  std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(), [&](int i, int j) { return dat.y(nd.row[i], 0) > dat.y(nd.row[j], 0); });
  std::vector<double> s1(d, 0.0), s2(static_cast<std::size_t>(d) * d, 0.0), U(d, 0.0), I(static_cast<std::size_t>(d) * d, 0.0), x(d);
  double s0 = 0.0;
  for (int i = 0; i < m;) {
    int k = i;
    const double t = dat.y(nd.row[ord[i]], 0);
    while (k < m && dat.y(nd.row[ord[k]], 0) == t) {
      const int r = ord[k];
      for (int a = 0; a < d; ++a) {
        const double v = dat.x(nd.row[r], cand[a]);
        x[a] = std::isnan(v) || !(sd[a] > 0) ? 0.0 : (v - mean[a]) / sd[a];
      }
      s0 += nd.mult[r];
      for (int a = 0; a < d; ++a) {
        s1[a] += nd.mult[r] * x[a];
        for (int b = 0; b < d; ++b) s2[a * d + b] += nd.mult[r] * x[a] * x[b];
      }
      ++k;
    }
    for (int e = i; e < k; ++e) {
      const int r = ord[e];
      if (!(dat.y(nd.row[r], 1) > 0)) continue;
      for (int a = 0; a < d; ++a) {
        const double v = dat.x(nd.row[r], cand[a]);
        const double xa = std::isnan(v) || !(sd[a] > 0) ? 0.0 : (v - mean[a]) / sd[a];
        U[a] += nd.mult[r] * (xa - s1[a] / s0);
        for (int b = 0; b < d; ++b) I[a * d + b] += nd.mult[r] * (s2[a * d + b] / s0 - s1[a] * s1[b] / (s0 * s0));
      }
    }
    i = k;
  }
  if (!spd_inverse(I, d)) return false;
  for (int a = 0; a < d; ++a) {
    double v = 0;
    for (int b = 0; b < d; ++b) v += I[a * d + b] * U[b];
    beta[a] = sd[a] > 0 ? v / sd[a] : 0.0;
  }
  return true;
}

// one tree on the splitting sample of code[] (see draw_sample)
inline void grow_tree(const Data& dat, const Options& o, const int* code, std::uint64_t seed, Tree& tree) {
  Rng rng(seed ^ 0xD1B54A32D192ED03ULL);
  struct Job { int node, depth; std::vector<int> row, mult; };
  std::vector<Job> stack(1);
  stack[0].node = tree.add();
  stack[0].depth = 0;
  for (int i = 0; i < dat.n; ++i)
    if (code[i] > 0) { stack[0].row.push_back(i); stack[0].mult.push_back(code[i]); }
  std::vector<int> vars(dat.p);
  CutBuffers mem;
  while (!stack.empty()) {
    Job job = std::move(stack.back());
    stack.pop_back();
    Node nd;
    nd.row = std::move(job.row);
    nd.mult = std::move(job.mult);
    nd.m = static_cast<int>(nd.row.size());
    for (int c : nd.mult) nd.N += c;
    if (nd.m < 2 || nd.N < 2.0 * o.nodesize || (o.depth >= 0 && job.depth >= o.depth)) continue;
    if (!prepare_node(dat, o, nd)) continue;
    if ((o.family == SURVIVAL || o.family == COMPETING) && nd.events < 2 * o.minevent) continue;
    if (o.rule == CTREE && nd.d > 1) whiten_scores(nd);
    Accum acc(nd, o);
    Split best;
    std::iota(vars.begin(), vars.end(), 0);
    const int mtry = std::max(1, std::min(o.mtry, dat.p));
    for (int a = 0; a < mtry; ++a) std::swap(vars[a], vars[a + rng.below(dat.p - a)]);
    std::vector<double> z(nd.m);
    auto column = [&](int j) { for (int i = 0; i < nd.m; ++i) z[i] = dat.x(nd.row[i], j); };
    const double minchild = o.nodesize;
    if (o.oblique >= 2) {
      // linear combinations of o.oblique numeric covariates among the mtry candidates; nominal ones are searched alone
      std::vector<int> numeric;
      for (int a = 0; a < mtry; ++a) {
        if (dat.xtype[vars[a]] >= 2) { column(vars[a]); search_cut(nd, o, acc, z, dat.xtype[vars[a]], vars[a], minchild, rng, best, mem); }
        else numeric.push_back(vars[a]);
      }
      for (std::size_t first = 0; first < numeric.size(); first += o.oblique) {
        std::vector<int> cand(numeric.begin() + first, numeric.begin() + std::min(numeric.size(), first + o.oblique));
        std::vector<double> beta;
        if (!combination(dat, o, nd, cand, rng, beta)) continue;
        for (int i = 0; i < nd.m; ++i) {
          double s = 0;
          for (std::size_t a = 0; a < cand.size(); ++a) s += beta[a] * dat.x(nd.row[i], cand[a]);
          z[i] = s;
        }
        const double before = best.score, pbefore = best.p;
        search_cut(nd, o, acc, z, 0, -2, minchild, rng, best, mem);
        if (best.score != before || best.p != pbefore) { best.cvar = cand; best.cval = beta; }
      }
    } else if (o.rule == CTREE) {
      double pmin = 1.0;      // smallest log p-value
      int jmin = -1;
      for (int a = 0; a < mtry; ++a) {
        column(vars[a]);
        const double p = ctree_pvalue(nd, z, dat.xtype[vars[a]]);
        if (p < pmin) { pmin = p; jmin = vars[a]; }
      }
      // Bonferroni adjustment over the candidates (Hothorn et al. 2006, sec. 3)
      if (jmin >= 0 && -std::expm1(mtry * std::log1p(-std::min(std::exp(pmin), 1.0))) <= o.alpha) {
        column(jmin);
        search_cut(nd, o, acc, z, dat.xtype[jmin], jmin, minchild, rng, best, mem, &dat);
      }
    } else {
      for (int a = 0; a < mtry; ++a) {
        column(vars[a]);
        search_cut(nd, o, acc, z, dat.xtype[vars[a]] >= 2 ? dat.xtype[vars[a]] : 0, vars[a], minchild, rng, best, mem, &dat);
      }
    }
    if (best.var == -1 || (o.rule == MAXSTAT && best.p > o.alpha)) continue;
    const int h = job.node;
    tree.var[h] = best.var;
    tree.cut[h] = best.cut;
    tree.miss[h] = best.miss;
    tree.gain[h] = best.score;
    if (best.var == -2) {
      tree.coef_start[h] = static_cast<int>(tree.coef_var.size());
      tree.coef_n[h] = static_cast<int>(best.cvar.size());
      tree.coef_var.insert(tree.coef_var.end(), best.cvar.begin(), best.cvar.end());
      tree.coef_val.insert(tree.coef_val.end(), best.cval.begin(), best.cval.end());
    } else if (!best.bits.empty()) {
      tree.level_start[h] = static_cast<int>(tree.level_bits.size());
      tree.level_bits.insert(tree.level_bits.end(), best.bits.begin(), best.bits.end());
    }
    Job l, r;
    l.node = tree.add();
    r.node = tree.add();
    l.depth = r.depth = job.depth + 1;
    tree.left[h] = l.node;
    tree.right[h] = r.node;
    for (Job* j : {&l, &r}) { j->row.reserve(nd.m); j->mult.reserve(nd.m); }
    for (int i = 0; i < nd.m; ++i) {
      bool left;
      if (best.var == -2) {
        double s = 0;
        for (std::size_t a = 0; a < best.cvar.size(); ++a) s += best.cval[a] * dat.x(nd.row[i], best.cvar[a]);
        left = std::isnan(s) ? rng.unif() < best.miss : s <= best.cut;
      } else {
        const double v = dat.x(nd.row[i], best.var);
        if (std::isnan(v)) left = rng.unif() < best.miss;
        else if (dat.xtype[best.var] >= 2) {
          const int k = static_cast<int>(v);
          left = (best.bits[k / 32] >> (k % 32)) & 1U;
        } else left = v <= best.cut;
      }
      Job& j = left ? l : r;
      j.row.push_back(nd.row[i]);
      j.mult.push_back(nd.mult[i]);
    }
    stack.push_back(std::move(r));
    stack.push_back(std::move(l));
  }
}

}  // namespace rf
}  // namespace survcore
