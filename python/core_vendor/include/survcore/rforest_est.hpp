// Random forests: estimators from the terminal nodes, their variance, error, variable importance, minimal depth, partial
// dependence and proximity (design note docs/R8D_FOREST_DESIGN.md, section 12; project rule 10).
//
//   terminal-node Nelson-Aalen and ensemble cumulative hazard: Ishwaran, Kogalur, Blackstone & Lauer (2008), sec. 3; ensemble
//     mortality: sec. 4; terminal-node Aalen-Johansen, cumulative incidence and years lost: Ishwaran et al. (2014), sec. 2-3;
//   pooled Kaplan-Meier of the leaf members (bagged survival trees): Hothorn et al. (2004), sec. 2;
//   forest weights and quantiles: Meinshausen (2006), sec. 3; local moment estimates (causal, instrumental variable, score):
//     Athey, Tibshirani & Wager (2019), eqs. 2-3, 16 and 20;
//   variance: infinitesimal jackknife and jackknife-after-bootstrap, Wager, Hastie & Efron (2014), eqs. 5-7; subsampling
//     correction n (n - 1) / (n - s)^2, Wager & Athey (2018), eq. 8; little bags, Athey et al. (2019), sec. 4.1;
//   permutation importance: Breiman (2001), sec. 10; random and opposite (anti) daughter assignment: Ishwaran (2007), sec. 2;
//     conditional permutation: Strobl et al. (2008); delete-d jackknife and subsampling variance: Ishwaran & Lu (2019), sec. 3;
//   minimal depth and its threshold: Ishwaran et al. (2010), eq. 6 and sec. 2.4;
//   partial dependence: Friedman (2001), sec. 8.2; individual conditional expectation: Goldstein et al. (2015);
//   proximity: Shi & Horvath (2006), sec. 2.
//   order of the rows of a proximity map: average linkage by the recurrence of Lance & Williams (1967), port of
//     stats::hclust(method = "average") of R (src/library/stats/src/hclust.f).
#pragma once

#include "survcore/rforest.hpp"

namespace survcore {
namespace rf {

// A stored forest: the trees are concatenated; tree b owns the nodes start[b] .. start[b + 1] - 1 (children are numbered within
// the tree), coefficient and level offsets are global.
struct Forest {
  int ntree = 0;
  const int *start = nullptr, *var = nullptr, *left = nullptr, *right = nullptr, *coef_start = nullptr, *coef_n = nullptr,
            *level_start = nullptr, *coef_var = nullptr;
  const double *cut = nullptr, *miss = nullptr, *gain = nullptr, *coef_val = nullptr;
  const std::uint32_t* level_bits = nullptr;
  TreeView tree(int b) const {
    const int s = start[b];
    return {var + s, left + s, right + s, coef_start + s, coef_n + s, level_start + s, coef_var, cut + s, miss + s, coef_val, level_bits};
  }
  int nodes(int b) const { return start[b + 1] - start[b]; }
  int total() const { return start[ntree]; }
};

inline int est_count(int code, bool honest) { return honest ? (code < 0 ? -code : 0) : (code > 0 ? code : 0); }

// members of the terminal nodes of one tree used for estimation: rows ids[off[h] .. off[h+1]) with weights cnt
struct Members {
  std::vector<int> off, ids, cnt;
  void build(const int* leaf, const int* code, int n, int ntree, int b, int nnode, bool honest) {
    off.assign(nnode + 1, 0);
    for (int i = 0; i < n; ++i)
      if (est_count(code[static_cast<std::size_t>(b) * n + i], honest) > 0) ++off[leaf[static_cast<std::size_t>(i) * ntree + b] + 1];
    for (int h = 0; h < nnode; ++h) off[h + 1] += off[h];
    ids.resize(off[nnode]); cnt.resize(off[nnode]);
    std::vector<int> at(off.begin(), off.end() - 1);
    for (int i = 0; i < n; ++i) {
      const int c = est_count(code[static_cast<std::size_t>(b) * n + i], honest);
      if (c <= 0) continue;
      const int k = at[leaf[static_cast<std::size_t>(i) * ntree + b]]++;
      ids[k] = i; cnt[k] = c;
    }
  }
};

// estimands computed once per terminal node
enum Estimand {
  E_CHF = 0,        // Nelson-Aalen on the grid
  E_SURV = 1,       // Kaplan-Meier on the grid
  E_CIF = 2,        // Aalen-Johansen of every cause on the grid (ncause blocks)
  E_CSCHF = 3,      // cause-specific Nelson-Aalen on the grid (ncause blocks)
  E_MORTALITY = 4,  // sum of the Nelson-Aalen over the grid points weight[k] (the observed times with their multiplicities)
  E_YEARS_LOST = 5, // integral of every cumulative incidence up to horizon (ncause values)
  E_RESPONSE = 6    // means of numeric responses and class proportions
};

inline int estimand_width(int estimand, int ngrid, int ncause, int q, const int* ytype) {
  switch (estimand) {
    case E_CHF: case E_SURV: return ngrid;
    case E_CIF: case E_CSCHF: return ngrid * ncause;
    case E_MORTALITY: return 1;
    case E_YEARS_LOST: return ncause;
    default: {
      int d = 0;
      for (int j = 0; j < q; ++j) d += ytype[j] >= 2 ? ytype[j] : 1;
      return d;
    }
  }
}

// value[start[b] + h][d] of every terminal node; nodes without estimation members are NaN
inline void leaf_values(const Forest& f, const Data& dat, const int* leaf, const int* code, bool honest, int estimand, int ngrid,
                        const double* grid, const double* weight, double horizon, int ncause, int nthreads, double* value) {
  const int n = dat.n, d = estimand_width(estimand, ngrid, ncause, dat.q, dat.ytype);
  parallel_for(f.ntree, nthreads, [&](int b) {
    Members mem;
    mem.build(leaf, code, n, f.ntree, b, f.nodes(b), honest);
    std::vector<double> t, S, H(ncause), F(ncause), lost(ncause);
    std::vector<std::pair<double, int>> v;
    for (int h = 0; h < f.nodes(b); ++h) {
      double* out = value + static_cast<std::size_t>(f.start[b] + h) * d;
      const int lo = mem.off[h], hi = mem.off[h + 1];
      if (lo == hi) { std::fill(out, out + d, std::numeric_limits<double>::quiet_NaN()); continue; }
      std::fill(out, out + d, 0.0);
      double N = 0.0;
      for (int k = lo; k < hi; ++k) N += mem.cnt[k];
      if (estimand == E_RESPONSE) {
        int col = 0;
        for (int j = 0; j < dat.q; ++j) {
          if (dat.ytype[j] >= 2) {
            for (int k = lo; k < hi; ++k) out[col + static_cast<int>(dat.y(mem.ids[k], j))] += mem.cnt[k] / N;
            col += dat.ytype[j];
          } else {
            for (int k = lo; k < hi; ++k) out[col] += mem.cnt[k] * dat.y(mem.ids[k], j) / N;
            ++col;
          }
        }
        continue;
      }
      // times in increasing order; the risk set at time x: members with entry < x <= time
      v.clear();
      for (int k = lo; k < hi; ++k) v.push_back({dat.y(mem.ids[k], 0), k});
      std::sort(v.begin(), v.end());
      std::vector<std::pair<double, int>> in;
      if (dat.q > 2) {
        for (int k = lo; k < hi; ++k) in.push_back({dat.y(mem.ids[k], 2), k});
        std::sort(in.begin(), in.end());
      }
      double atrisk = dat.q > 2 ? 0.0 : N, surv = 1.0, prev_t = 0.0, mort = 0.0;
      std::fill(H.begin(), H.end(), 0.0); std::fill(F.begin(), F.end(), 0.0); std::fill(lost.begin(), lost.end(), 0.0);
      std::size_t e = 0;
      int g = 0;
      const std::size_t m = v.size();
      double Htot = 0.0;
      auto record = [&](int gi) {  // state just before the next event: the value at grid[gi]
        switch (estimand) {
          case E_CHF: out[gi] = Htot; break;
          case E_SURV: out[gi] = surv; break;
          case E_CIF: for (int c = 0; c < ncause; ++c) out[c * ngrid + gi] = F[c]; break;
          case E_CSCHF: for (int c = 0; c < ncause; ++c) out[c * ngrid + gi] = H[c]; break;
          case E_MORTALITY: mort += weight[gi] * Htot; break;
          default: break;
        }
      };
      std::vector<double> dc(ncause);
      for (std::size_t a = 0; a < m;) {
        const double x = v[a].first;
        while (g < ngrid && grid[g] < x) record(g++);
        while (e < in.size() && in[e].first < x) atrisk += mem.cnt[in[e++].second];
        std::fill(dc.begin(), dc.end(), 0.0);
        double events = 0.0, leaving = 0.0;
        for (; a < m && v[a].first == x; ++a) {
          const int k = v[a].second, st = static_cast<int>(dat.y(mem.ids[k], 1));
          leaving += mem.cnt[k];
          if (st > 0) { events += mem.cnt[k]; dc[dat.q > 1 ? std::min(st, ncause) - 1 : 0] += mem.cnt[k]; }
        }
        if (events > 0 && atrisk > 0) {
          if (x < horizon)
            for (int c = 0; c < ncause; ++c) lost[c] += F[c] * (x - prev_t);
          if (x < horizon) prev_t = x;
          for (int c = 0; c < ncause; ++c) { H[c] += dc[c] / atrisk; F[c] += surv * dc[c] / atrisk; }
          Htot += events / atrisk;
          surv *= std::max(0.0, 1.0 - events / atrisk);
        }
        atrisk -= leaving;
      }
      while (g < ngrid) record(g++);
      if (estimand == E_MORTALITY) out[0] = mort;
      if (estimand == E_YEARS_LOST)
        for (int c = 0; c < ncause; ++c) out[c] = lost[c] + F[c] * std::max(0.0, horizon - prev_t);
    }
  });
}

// averages the terminal values over the trees for m rows with terminal nodes new_leaf (m x ntree). oob: rows are the training
// rows and only trees with code 0 are used. out: m x d (NaN without any tree). tree_out (null allowed): ntree x m x d.
inline void average_leaves(const Forest& f, const double* value, int d, int m, const int* new_leaf, const int* code, bool oob,
                           int nthreads, double* out, double* tree_out) {
  parallel_for(m, nthreads, [&](int i) {
    double* o = out + static_cast<std::size_t>(i) * d;
    std::fill(o, o + d, 0.0);
    int used = 0;
    for (int b = 0; b < f.ntree; ++b) {
      const double* v = value + static_cast<std::size_t>(f.start[b] + new_leaf[static_cast<std::size_t>(i) * f.ntree + b]) * d;
      if (tree_out) std::memcpy(tree_out + (static_cast<std::size_t>(b) * m + i) * d, v, d * sizeof(double));
      if (oob && code[static_cast<std::size_t>(b) * m + i] != 0) continue;
      if (std::isnan(v[0])) continue;
      for (int k = 0; k < d; ++k) o[k] += v[k];
      ++used;
    }
    for (int k = 0; k < d; ++k) o[k] = used ? o[k] / used : std::numeric_limits<double>::quiet_NaN();
  });
}

// forest weights alpha_i(x) of one row (Athey et al. 2019, eqs. 2-3): alpha has n entries, the return value is the number of
// trees used
inline int forest_weights(const std::vector<Members>& mem, int ntree, const int* row_leaf, const int* code, int n, int row, bool oob,
                          std::vector<double>& alpha) {
  std::fill(alpha.begin(), alpha.end(), 0.0);
  int used = 0;
  for (int b = 0; b < ntree; ++b) {
    if (oob && code[static_cast<std::size_t>(b) * n + row] != 0) continue;
    const Members& M = mem[b];
    const int lo = M.off[row_leaf[b]], hi = M.off[row_leaf[b] + 1];
    if (lo == hi) continue;
    double N = 0.0;
    for (int k = lo; k < hi; ++k) N += M.cnt[k];
    for (int k = lo; k < hi; ++k) alpha[M.ids[k]] += M.cnt[k] / N;
    ++used;
  }
  if (used) for (double& a : alpha) a /= used;
  return used;
}

enum Weighted { W_WEIGHTS = 0, W_QUANTILE = 1, W_CAUSAL = 2, W_IV = 3, W_SCORE = 4, W_POOLED_SURV = 5 };

// estimates built from the forest weights. out: m x width (width: n weights, nq quantiles, 1 effect, ngrid survival).
// tree_out (null allowed; effects only): ntree x m influence values of the trees, whose little-bag variance is that of the
// estimate (Athey et al. 2019, sec. 4).
inline void weighted_predict(const Forest& f, const Data& dat, const int* leaf, const int* code, bool honest, int type, int m,
                             const int* new_leaf, bool oob, int ngrid, const double* grid, int nthreads, double* out,
                             double* tree_out) {
  const int n = dat.n;
  std::vector<Members> mem(f.ntree);
  for (int b = 0; b < f.ntree; ++b) mem[b].build(leaf, code, n, f.ntree, b, f.nodes(b), honest);
  const int width = type == W_WEIGHTS ? n : (type == W_QUANTILE || type == W_POOLED_SURV ? ngrid : 1);
  std::vector<int> byy;
  if (type == W_QUANTILE) {
    byy.resize(n);
    std::iota(byy.begin(), byy.end(), 0);
    std::sort(byy.begin(), byy.end(), [&](int a, int b) { return dat.y(a, 0) < dat.y(b, 0); });
  } else if (type == W_POOLED_SURV) {
    byy.resize(n);
    std::iota(byy.begin(), byy.end(), 0);
    std::sort(byy.begin(), byy.end(), [&](int a, int b) { return dat.y(a, 0) < dat.y(b, 0); });
  }
  parallel_for(m, nthreads, [&](int i) {
    std::vector<double> alpha(n);
    const int* row_leaf = new_leaf + static_cast<std::size_t>(i) * f.ntree;
    double* o = out + static_cast<std::size_t>(i) * width;
    const int used = forest_weights(mem, f.ntree, row_leaf, code, n, i, oob, alpha);
    if (!used) {                                                   // no tree leaves the row out: neither an estimate nor values of the trees
      std::fill(o, o + width, std::numeric_limits<double>::quiet_NaN());
      if (tree_out) for (int b = 0; b < f.ntree; ++b) tree_out[static_cast<std::size_t>(b) * m + i] = std::numeric_limits<double>::quiet_NaN();
      return;
    }
    if (type == W_WEIGHTS) { std::copy(alpha.begin(), alpha.end(), o); return; }
    if (type == W_QUANTILE) {
      for (int k = 0; k < ngrid; ++k) {
        double c = 0.0;
        int a = 0;
        while (a < n - 1 && c + alpha[byy[a]] < grid[k] - 1e-12) c += alpha[byy[a++]];
        o[k] = dat.y(byy[a], 0);
      }
      return;
    }
    if (type == W_POOLED_SURV) {
      double atrisk = 0.0, s = 1.0;
      for (int a = 0; a < n; ++a) atrisk += alpha[a];
      int g = 0;
      for (int a = 0; a < n;) {
        const double x = dat.y(byy[a], 0);
        while (g < ngrid && grid[g] < x) o[g++] = s;
        double d = 0.0, c = 0.0;
        for (; a < n && dat.y(byy[a], 0) == x; ++a) { c += alpha[byy[a]]; if (dat.y(byy[a], 1) > 0) d += alpha[byy[a]]; }
        // the weights sum to 1 and none is below 1 / (trees x rows): a remainder below 1e-12 is the rounding error of the subtractions, not a subject
        if (d > 0) s = atrisk - d > 1e-12 ? s * (1.0 - d / atrisk) : 0.0;
        atrisk -= c;
      }
      while (g < ngrid) o[g++] = s;
      return;
    }
    double theta, A, ym = 0, wm = 0, zm = 0;
    const int zc = type == W_IV ? 2 : 1;
    if (type == W_SCORE) {
      double a = 0, b = 0;
      for (int r = 0; r < n; ++r) { a += alpha[r] * dat.y(r, 0); b += alpha[r] * dat.y(r, 1); }
      theta = a / b; A = b;
    } else {
      for (int r = 0; r < n; ++r) { ym += alpha[r] * dat.y(r, 0); wm += alpha[r] * dat.y(r, 1); zm += alpha[r] * dat.y(r, zc); }
      double num = 0; A = 0;
      for (int r = 0; r < n; ++r) {
        const double z = dat.y(r, zc) - zm;
        num += alpha[r] * z * (dat.y(r, 0) - ym);
        A += alpha[r] * z * (dat.y(r, 1) - wm);
      }
      theta = num / A;
    }
    o[0] = theta;
    if (!tree_out) return;
    for (int b = 0; b < f.ntree; ++b) {
      const Members& M = mem[b];
      const int lo = M.off[row_leaf[b]], hi = M.off[row_leaf[b] + 1];
      double s = 0.0, N = 0.0;
      for (int k = lo; k < hi; ++k) {
        const int r = M.ids[k];
        const double psi = type == W_SCORE
                               ? dat.y(r, 0) - theta * dat.y(r, 1)
                               : (dat.y(r, zc) - zm) * (dat.y(r, 0) - ym - (dat.y(r, 1) - wm) * theta);
        s += M.cnt[k] * psi; N += M.cnt[k];
      }
      tree_out[static_cast<std::size_t>(b) * m + i] = N > 0 ? theta + s / N / A : std::numeric_limits<double>::quiet_NaN();
    }
  });
}

enum VarianceMethod { V_IJ = 0, V_JAB = 1, V_LITTLE_BAGS = 2 };

// variance of the forest estimate at m points from the tree values (ntree x m) and the in-bag codes (ntree x n)
inline void forest_variance(int B, int m, int n, const double* tree, const int* code, int method, int group, bool subsample,
                            int nthreads, double* var) {
  std::vector<double> mean_n(n, 0.0);
  double size = 0.0;
  for (int b = 0; b < B; ++b)
    for (int i = 0; i < n; ++i) { const double c = std::abs(code[static_cast<std::size_t>(b) * n + i]); mean_n[i] += c / B; size += c / B; }
  // Monte Carlo bias of the infinitesimal jackknife: sum over the rows of Var*(N_bi) times the variance of the tree values,
  // divided by B (Wager, Hastie & Efron 2014, eq. 11 and remark 4.1.1). Var*(N_bi) is 1 for a bootstrap of n draws, m / n
  // for m draws with replacement and s / n (1 - s / n) for subsamples of s rows: it is taken from the in-bag counts.
  double count_var = 0.0;
  if (method == V_IJ)
    for (int b = 0; b < B; ++b)
      for (int i = 0; i < n; ++i) { const double e = std::abs(code[static_cast<std::size_t>(b) * n + i]) - mean_n[i]; count_var += e * e / B; }
  parallel_for(m, nthreads, [&](int j) {
    std::vector<double> t(B);
    std::vector<char> ok(B, 0);
    double tbar = 0.0;
    int used = 0;
    for (int b = 0; b < B; ++b) {
      t[b] = tree[static_cast<std::size_t>(b) * m + j];
      ok[b] = !std::isnan(t[b]);
      if (ok[b]) { tbar += t[b]; ++used; }
    }
    if (used < 2) { var[j] = std::numeric_limits<double>::quiet_NaN(); return; }
    tbar /= used;
    double s2 = 0.0;
    for (int b = 0; b < B; ++b) if (ok[b]) s2 += (t[b] - tbar) * (t[b] - tbar);
    s2 /= used;
    if (method == V_LITTLE_BAGS) {
      double between = 0.0, within = 0.0;
      int G = 0;
      for (int g = 0; g + group <= B; g += group) {
        double gm = 0.0;
        int k = 0;
        for (int b = g; b < g + group; ++b) if (ok[b]) { gm += t[b]; ++k; }
        if (k < 2) continue;
        gm /= k;
        double w = 0.0;
        for (int b = g; b < g + group; ++b) if (ok[b]) w += (t[b] - gm) * (t[b] - gm);
        between += (gm - tbar) * (gm - tbar);
        within += w / (k - 1) / k;
        ++G;
      }
      // an estimate that the Monte Carlo correction leaves non-positive although the trees differ is missing, not zero
      const double diff = G > 1 ? between / G - within / G : 0.0;
      var[j] = G > 1 && (diff > 0.0 || s2 == 0.0) ? std::max(diff, 0.0) : std::numeric_limits<double>::quiet_NaN();
      return;
    }
    double v = 0.0;
    for (int i = 0; i < n; ++i) {
      if (method == V_IJ) {
        double c = 0.0;
        for (int b = 0; b < B; ++b) if (ok[b]) c += (std::abs(code[static_cast<std::size_t>(b) * n + i]) - mean_n[i]) * (t[b] - tbar);
        c /= used;
        v += c * c;
      } else {
        double s = 0.0;
        int k = 0;
        for (int b = 0; b < B; ++b) if (ok[b] && code[static_cast<std::size_t>(b) * n + i] == 0) { s += t[b]; ++k; }
        if (k) v += (s / k - tbar) * (s / k - tbar);
      }
    }
    if (method == V_JAB) v = v * (n - 1.0) / n - (std::exp(1.0) - 1.0) * n / used * s2;
    else v -= count_var * s2 / used;
    if (subsample && method == V_IJ && size < n) v *= n * (n - 1.0) / ((n - size) * (n - size));
    var[j] = v > 0.0 || s2 == 0.0 ? std::max(v, 0.0) : std::numeric_limits<double>::quiet_NaN();
  });
}

// ---- prediction error ----
enum Measure { M_MSE = 0, M_BRIER = 1, M_MISCLASS = 2, M_CINDEX = 3, M_GMEAN = 4, M_IBS = 5 };

// Rows of the integrated Brier score (Graf et al. 1999, sec. 4 and 6; for a cause under competing risks Gerds & Schumacher
// 2006): out (n x 2 nt) holds for every row the weights W[k n + i] (inverse probability of censoring) times the trapezoidal
// weight of time k divided by the range of the times, and then the observed state at time k: the indicator of the cause by
// time k, or (surv) its complement. M_IBS is the mean over the rows of the sum of weight times squared error.
inline void brier_rows(int n, const double* time, const int* status, int cause, int nt, const double* times, const double* W,
                       bool surv, double* out) {
  const double range = times[nt - 1] - times[0];
  for (int k = 0; k < nt; ++k) {
    const double width = nt == 1 ? 1.0
                                 : 0.5 * ((k + 1 < nt ? times[k + 1] : times[k]) - (k > 0 ? times[k - 1] : times[k])) / range;
    for (int i = 0; i < n; ++i) {
      double* row = out + static_cast<std::size_t>(i) * 2 * nt;
      const bool happened = time[i] <= times[k] && status[i] == cause;
      row[k] = width * W[static_cast<std::size_t>(k) * n + i];
      row[nt + k] = (happened != surv) ? 1.0 : 0.0;
    }
  }
}

// error of predictions pred (n x d; NaN rows skipped). y: n x q (survival: time, status, ...). col: outcome column (numeric
// response), first prediction column of the class block, or risk column; cause: event of the concordance. NaN without pairs.
inline double error_value(int measure, int n, int d, const double* pred, const double* y, int q, int col, int ycol, int nclass,
                          int cause) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  if (measure == M_CINDEX) {
    // 1 - C of Harrell et al. (1982) as in Ishwaran et al. (2008), sec. 5: pairs ordered by time; ties in the prediction 1/2.
    // The subjects enter a tree of cumulative counts (Fenwick 1994) over the ranks of the predictions from the latest time to
    // the earliest; a case is compared with those already in it: later times, and censorings at its own time. O(n log n).
    struct Member { double t, r; int s, rank; };
    std::vector<Member> v;
    v.reserve(n);
    for (int i = 0; i < n; ++i) {
      const double r = pred[static_cast<std::size_t>(i) * d + col];
      if (!std::isnan(r)) v.push_back({y[static_cast<std::size_t>(i) * q], r, static_cast<int>(y[static_cast<std::size_t>(i) * q + 1]), 0});
    }
    const int m = static_cast<int>(v.size());
    std::vector<double> level(m);
    for (int i = 0; i < m; ++i) level[i] = v[i].r;
    std::sort(level.begin(), level.end());
    level.erase(std::unique(level.begin(), level.end()), level.end());
    for (Member& a : v) a.rank = static_cast<int>(std::lower_bound(level.begin(), level.end(), a.r) - level.begin()) + 1;
    std::sort(v.begin(), v.end(), [](const Member& a, const Member& b) { return a.t != b.t ? a.t > b.t : (a.s == 0) > (b.s == 0); });
    std::vector<int> count(level.size() + 1, 0), same(level.size() + 1, 0);
    auto enter = [&](int k) { ++same[k]; for (; k < static_cast<int>(count.size()); k += k & -k) ++count[k]; };
    double conc = 0.0, pairs = 0.0;
    int in = 0;
    for (int a = 0; a < m;) {
      int b = a;
      for (; b < m && v[b].t == v[a].t && v[b].s == 0; ++b) enter(v[b].rank);
      in += b - a;
      int e = b;
      for (; e < m && v[e].t == v[a].t; ++e) {
        if (v[e].s != cause) continue;
        double below = 0.0;
        for (int k = v[e].rank - 1; k > 0; k -= k & -k) below += count[k];
        pairs += in;
        conc += below + 0.5 * same[v[e].rank];
      }
      for (int c = b; c < e; ++c) enter(v[c].rank);
      in += e - b;
      a = e;
    }
    return pairs > 0 ? 1.0 - conc / pairs : nan;
  }
  double s = 0.0, m = 0.0;
  std::vector<double> hit(std::max(nclass, 1), 0.0), tot(std::max(nclass, 1), 0.0);
  for (int i = 0; i < n; ++i) {
    const double* p = pred + static_cast<std::size_t>(i) * d + col;
    if (std::isnan(p[0])) continue;
    const double obs = y[static_cast<std::size_t>(i) * q + ycol];
    m += 1.0;
    if (measure == M_IBS) {  // y: weights in columns ycol .. ycol + nclass - 1, then the observed states
      const double* row = y + static_cast<std::size_t>(i) * q + ycol;
      for (int k = 0; k < nclass; ++k) s += row[k] * (row[nclass + k] - p[k]) * (row[nclass + k] - p[k]);
      continue;
    }
    if (measure == M_MSE) s += (obs - p[0]) * (obs - p[0]);
    else {
      const int k = static_cast<int>(obs);
      if (measure == M_BRIER) {
        for (int c = 0; c < nclass; ++c) s += ((c == k) - p[c]) * ((c == k) - p[c]);
      } else {
        const int best = static_cast<int>(std::max_element(p, p + nclass) - p);
        s += best != k;
        tot[k] += 1.0;
        hit[k] += best == k;
      }
    }
  }
  if (!(m > 0)) return nan;
  if (measure == M_GMEAN) {
    // 1 - geometric mean of the class accuracies (O'Brien & Ishwaran 2019, sec. 4)
    double g = 1.0;
    int k = 0;
    for (int c = 0; c < nclass; ++c) if (tot[c] > 0) { g *= hit[c] / tot[c]; ++k; }
    return k ? 1.0 - std::pow(g, 1.0 / k) : nan;
  }
  return s / m;
}

// out-of-bag error against the number of trees: the ensemble of the first (k + 1) * block trees, k = 0..nstep - 1
inline void error_path(int B, int n, int d, const double* tree, const int* code, int measure, const double* y, int q, int col,
                       int ycol, int nclass, int cause, int block, int nstep, double* out) {
  std::vector<double> sum(static_cast<std::size_t>(n) * d, 0.0), pred(sum.size());
  std::vector<int> used(n, 0);
  int b = 0;
  for (int k = 0; k < nstep; ++k) {
    for (const int end = std::min(B, (k + 1) * block); b < end; ++b)
      for (int i = 0; i < n; ++i) {
        const double* v = tree + (static_cast<std::size_t>(b) * n + i) * d;
        if (code[static_cast<std::size_t>(b) * n + i] != 0 || std::isnan(v[0])) continue;
        for (int a = 0; a < d; ++a) sum[static_cast<std::size_t>(i) * d + a] += v[a];
        ++used[i];
      }
    for (int i = 0; i < n; ++i)
      for (int a = 0; a < d; ++a)
        pred[static_cast<std::size_t>(i) * d + a] = used[i] ? sum[static_cast<std::size_t>(i) * d + a] / used[i] : std::numeric_limits<double>::quiet_NaN();
    out[k] = error_value(measure, n, d, pred.data(), y, q, col, ycol, nclass, cause);
  }
}

// ---- variable importance ----
enum Vimp { VI_PERMUTE = 0, VI_RANDOM = 1, VI_ANTI = 2, VI_CONDITIONAL = 3, VI_SPLIT = 4 };

struct ErrorSpec { int measure, col, ycol, nclass, cause; };

// importance of the covariate groups: group[j] in 0..G-1 (or -1) for covariate j; the covariates of a group are disturbed
// together (grouped importance). value: terminal values (total nodes x d). cond: p x p, nonzero at (j, k) when k conditions the
// permutation of j. ensemble: error of the disturbed ensemble minus that of the ensemble; else the mean over trees of the
// increase of the tree error (Breiman-Cutler). out: G x nspec.
inline void importance(const Forest& f, const Data& dat, const int* code, const double* value, int d, const std::vector<ErrorSpec>& spec,
                       int type, int G, const int* group, const int* cond, bool ensemble, const std::uint64_t* seed, int nthreads,
                       double* out) {
  const int n = dat.n, p = dat.p, B = f.ntree, ns = static_cast<int>(spec.size());
  std::fill(out, out + static_cast<std::size_t>(G) * (type == VI_SPLIT ? 1 : ns), 0.0);
  if (type == VI_SPLIT) {  // total split statistic of the nodes splitting on the covariate, per tree
    for (int b = 0; b < B; ++b)
      for (int h = f.start[b]; h < f.start[b + 1]; ++h) {
        const int j = f.var[h];
        if (j >= 0) { if (group[j] >= 0) out[group[j]] += f.gain[h] / B; }
        else if (j == -2)
          for (int k = 0; k < f.coef_n[h]; ++k) {
            const int v = f.coef_var[f.coef_start[h] + k];
            if (group[v] >= 0) out[group[v]] += f.gain[h] / B / f.coef_n[h];
          }
      }
    return;
  }
  std::vector<std::vector<int>> members(G);
  for (int j = 0; j < p; ++j) if (group[j] >= 0) members[group[j]].push_back(j);
  parallel_for(G, nthreads, [&](int g) {
    std::vector<double> sum0, sum1, a0, a1, rowbuf(p);
    std::vector<int> used;
    if (ensemble) { sum0.assign(static_cast<std::size_t>(n) * d, 0.0); sum1 = sum0; used.assign(n, 0); }
    std::vector<double> tree_err(ns, 0.0);
    std::vector<int> tree_used(ns, 0);
    for (int b = 0; b < B; ++b) {
      const TreeView t = f.tree(b);
      Rng rng(seed[b] ^ (0xA0761D6478BD642FULL * (g + 1)));
      std::vector<int> oob;
      for (int i = 0; i < n; ++i) if (code[static_cast<std::size_t>(b) * n + i] == 0) oob.push_back(i);
      const int m = static_cast<int>(oob.size());
      if (m == 0) continue;
      std::vector<int> donor(oob);
      if (type == VI_PERMUTE || type == VI_CONDITIONAL) {
        // permutation within the cells defined by the cut points of the conditioning covariates in this tree (Strobl et al. 2008)
        std::vector<std::uint64_t> cell(m, 0);
        if (type == VI_CONDITIONAL)
          for (int k = 0; k < p; ++k) {
            bool use = false;
            for (int j : members[g]) use = use || (k != j && cond[static_cast<std::size_t>(j) * p + k]);
            if (!use) continue;
            std::vector<double> cuts;
            for (int h = 0; h < f.nodes(b); ++h)
              if (t.var[h] == k && dat.xtype[k] < 2) cuts.push_back(t.cut[h]);
            std::sort(cuts.begin(), cuts.end());
            for (int a = 0; a < m; ++a) {
              const double x = dat.x(oob[a], k);
              const std::uint64_t c = dat.xtype[k] >= 2 || std::isnan(x)
                                          ? (std::isnan(x) ? ~0ULL : static_cast<std::uint64_t>(x))
                                          : static_cast<std::uint64_t>(std::lower_bound(cuts.begin(), cuts.end(), x) - cuts.begin());
              cell[a] = Rng(cell[a] * 0x100000001B3ULL ^ c).next();
            }
          }
        std::vector<int> o(m);
        std::iota(o.begin(), o.end(), 0);
        std::stable_sort(o.begin(), o.end(), [&](int x, int y) { return cell[x] < cell[y]; });
        for (int a = 0; a < m;) {
          int e = a;
          while (e < m && cell[o[e]] == cell[o[a]]) ++e;
          std::vector<int> ids;
          for (int k = a; k < e; ++k) ids.push_back(oob[o[k]]);
          for (int k = static_cast<int>(ids.size()) - 1; k > 0; --k) std::swap(ids[k], ids[rng.below(k + 1)]);
          for (int k = a; k < e; ++k) donor[o[k]] = ids[k - a];
          a = e;
        }
      }
      a0.assign(static_cast<std::size_t>(n) * d, std::numeric_limits<double>::quiet_NaN());
      a1 = a0;
      for (int a = 0; a < m; ++a) {
        const int i = oob[a];
        const double* row = dat.X + static_cast<std::size_t>(i) * p;
        const std::uint64_t key = static_cast<std::uint64_t>(i);
        const int h0 = drop_row(t, dat.xtype, row, key);
        std::copy(row, row + p, rowbuf.begin());
        int h1;
        if (type == VI_PERMUTE || type == VI_CONDITIONAL) {
          for (int j : members[g]) rowbuf[j] = dat.x(donor[a], j);
          h1 = drop_row(t, dat.xtype, rowbuf.data(), key);
        } else {
          // the first member decides for single covariates; a group is disturbed split by split
          h1 = 0;
          while (t.var[h1] != -1) {
            const int j = t.var[h1];
            bool hit = false;
            if (j >= 0) hit = group[j] == g;
            else for (int k = 0; k < t.coef_n[h1]; ++k) hit = hit || group[t.coef_var[t.coef_start[h1] + k]] == g;
            bool left;
            if (j == -2) {
              double s = 0;
              for (int k = 0; k < t.coef_n[h1]; ++k) s += t.coef_val[t.coef_start[h1] + k] * row[t.coef_var[t.coef_start[h1] + k]];
              left = std::isnan(s) ? Rng::hashed(key, h1, 1) < t.miss[h1] : s <= t.cut[h1];
            } else {
              left = std::isnan(row[j]) ? Rng::hashed(key, h1, static_cast<std::uint64_t>(j) + 2) < t.miss[h1]
                                        : go_left(t, dat.xtype, h1, j, row[j]);
            }
            if (hit) left = type == VI_RANDOM ? rng.unif() < 0.5 : !left;
            h1 = left ? t.left[h1] : t.right[h1];
          }
        }
        for (int k = 0; k < d; ++k) {
          const double u = value[static_cast<std::size_t>(f.start[b] + h0) * d + k], w = value[static_cast<std::size_t>(f.start[b] + h1) * d + k];
          if (ensemble) {
            if (!std::isnan(u) && !std::isnan(w)) { sum0[static_cast<std::size_t>(i) * d + k] += u; sum1[static_cast<std::size_t>(i) * d + k] += w; }
          } else {
            a0[static_cast<std::size_t>(i) * d + k] = u;
            a1[static_cast<std::size_t>(i) * d + k] = std::isnan(u) ? u : w;
          }
        }
        if (ensemble && !std::isnan(value[static_cast<std::size_t>(f.start[b] + h0) * d]) && !std::isnan(value[static_cast<std::size_t>(f.start[b] + h1) * d])) ++used[i];
      }
      if (!ensemble)
        for (int s = 0; s < ns; ++s) {
          const ErrorSpec& e = spec[s];
          const double u = error_value(e.measure, n, d, a0.data(), dat.Y, dat.q, e.col, e.ycol, e.nclass, e.cause);
          const double w = error_value(e.measure, n, d, a1.data(), dat.Y, dat.q, e.col, e.ycol, e.nclass, e.cause);
          if (!std::isnan(u) && !std::isnan(w)) { tree_err[s] += w - u; ++tree_used[s]; }
        }
    }
    if (ensemble)
      for (int i = 0; i < n; ++i)
        for (int k = 0; k < d; ++k) {
          const std::size_t a = static_cast<std::size_t>(i) * d + k;
          sum0[a] = used[i] ? sum0[a] / used[i] : std::numeric_limits<double>::quiet_NaN();
          sum1[a] = used[i] ? sum1[a] / used[i] : std::numeric_limits<double>::quiet_NaN();
        }
    for (int s = 0; s < ns; ++s) {
      const ErrorSpec& e = spec[s];
      out[static_cast<std::size_t>(g) * ns + s] =
          ensemble ? error_value(e.measure, n, d, sum1.data(), dat.Y, dat.q, e.col, e.ycol, e.nclass, e.cause) -
                         error_value(e.measure, n, d, sum0.data(), dat.Y, dat.q, e.col, e.ycol, e.nclass, e.cause)
                   : (tree_used[s] ? tree_err[s] / tree_used[s] : std::numeric_limits<double>::quiet_NaN());
    }
  });
}

// subsampling variance of importance (Ishwaran & Lu 2019, eq. 10; delete-d jackknife with full-sample value): sub is K x p.
// n <= b: the variance of the K values themselves (the .164 bootstrap estimator, sec. 3.1).
inline void importance_variance(int K, int p, const double* sub, const double* full, int n, int b, bool jackknife, double* var) {
  for (int j = 0; j < p; ++j) {
    double mean = 0.0;
    for (int k = 0; k < K; ++k) mean += sub[static_cast<std::size_t>(k) * p + j] / K;
    const double c = jackknife ? full[j] : mean;
    double s = 0.0;
    for (int k = 0; k < K; ++k) { const double e = sub[static_cast<std::size_t>(k) * p + j] - c; s += e * e; }
    var[j] = s / K * (n <= b ? 1.0 : (jackknife ? static_cast<double>(b) / (n - b) : static_cast<double>(b) / n));
  }
}

// minimal depth of every covariate, averaged over the trees (a covariate not used has the depth of the tree), and the mean of
// the null distribution of a weak covariate with the tree-averaged counts of split nodes (Ishwaran et al. 2010, eqs. 3 and 6)
inline void minimal_depth(const Forest& f, int p, double* depth, double* threshold) {
  std::fill(depth, depth + p, 0.0);
  std::vector<double> count;
  double maxd = 0.0;
  for (int b = 0; b < f.ntree; ++b) {
    const TreeView t = f.tree(b);
    const int nn = f.nodes(b);
    std::vector<int> dep(nn, 0), first(p, -1);
    int D = 0;
    for (int h = 0; h < nn; ++h) {
      D = std::max(D, dep[h]);
      if (static_cast<std::size_t>(dep[h]) >= count.size()) count.resize(dep[h] + 1, 0.0);
      if (t.var[h] == -1) continue;                      // a terminal node has theta = 0: only the nodes that are split count (p. 208, before eq. 3)
      count[dep[h]] += 1.0 / f.ntree;
      dep[t.left[h]] = dep[t.right[h]] = dep[h] + 1;
      auto mark = [&](int v) { if (first[v] < 0 || dep[h] < first[v]) first[v] = dep[h]; };
      if (t.var[h] >= 0) mark(t.var[h]);
      else for (int k = 0; k < t.coef_n[h]; ++k) mark(t.coef_var[t.coef_start[h] + k]);
    }
    for (int j = 0; j < p; ++j) depth[j] += static_cast<double>(first[j] < 0 ? D : first[j]) / f.ntree;
    maxd += static_cast<double>(D) / f.ntree;
  }
  const int D = static_cast<int>(std::llround(maxd));
  const double q = 1.0 - 1.0 / p;
  double L = 0.0, total = 0.0, mean = 0.0;
  for (int d = 0; d < D; ++d) {
    const double l = d < static_cast<int>(count.size()) ? count[d] : 0.0;
    const double pr = std::pow(q, L) * (1.0 - std::pow(q, l));
    total += pr;
    mean += d * pr;
    L += l;
  }
  *threshold = mean + D * std::max(0.0, 1.0 - total);
}

// partial dependence of covariate var at the values xgrid: the ensemble of the terminal values with the covariate set to the
// value, averaged over the rows. out: ngrid x d; ice (null allowed): ngrid x n x d, the curves of the rows.
inline void partial_dependence(const Forest& f, const Data& dat, const double* value, int d, int var, int ngrid, const double* xgrid,
                               int nthreads, double* out, double* ice) {
  const int n = dat.n;
  parallel_for(ngrid, nthreads, [&](int g) {
    std::vector<double> s(d), mean(d, 0.0);
    int rows = 0;
    for (int i = 0; i < n; ++i) {
      std::fill(s.begin(), s.end(), 0.0);
      int used = 0;
      for (int b = 0; b < f.ntree; ++b) {
        const int h = drop_row(f.tree(b), dat.xtype, dat.X + static_cast<std::size_t>(i) * dat.p, static_cast<std::uint64_t>(i), var, 3, xgrid[g]);
        const double* v = value + static_cast<std::size_t>(f.start[b] + h) * d;
        if (std::isnan(v[0])) continue;
        for (int k = 0; k < d; ++k) s[k] += v[k];
        ++used;
      }
      if (!used) continue;
      ++rows;
      for (int k = 0; k < d; ++k) {
        s[k] /= used;
        mean[k] += s[k];
        if (ice) ice[(static_cast<std::size_t>(g) * n + i) * d + k] = s[k];
      }
    }
    for (int k = 0; k < d; ++k) out[static_cast<std::size_t>(g) * d + k] = rows ? mean[k] / rows : std::numeric_limits<double>::quiet_NaN();
  });
}

// proximity: share of the trees in which two rows fall in the same terminal node; oob: of the trees in which both are out of bag
inline void proximity(const int* leaf, int n, int B, const int* code, bool oob, int nthreads, double* prox) {
  parallel_for(n, nthreads, [&](int i) {
    for (int j = 0; j < n; ++j) {
      int same = 0, tot = 0;
      for (int b = 0; b < B; ++b) {
        if (oob && (code[static_cast<std::size_t>(b) * n + i] != 0 || code[static_cast<std::size_t>(b) * n + j] != 0)) continue;
        ++tot;
        same += leaf[static_cast<std::size_t>(i) * B + b] == leaf[static_cast<std::size_t>(j) * B + b];
      }
      prox[static_cast<std::size_t>(i) * n + j] = i == j ? 1.0 : (tot ? static_cast<double>(same) / tot : std::numeric_limits<double>::quiet_NaN());
    }
  });
}

// the leaves of the average-linkage tree of the dissimilarities D (n x n, symmetric, overwritten), from left to right
inline void linkage_order(int n, double* D, int* out) {
  const double inf = std::numeric_limits<double>::infinity();
  auto at = [&](int i, int j) -> double& { return D[static_cast<std::size_t>(std::min(i, j)) * n + std::max(i, j)]; };
  std::vector<int> near(n, 0), size(n, 1), node(n), left(n), right(n);
  std::vector<double> dist(n, inf);
  std::vector<char> live(n, 1);
  auto nearest = [&](int i) {                                    // among the later clusters, the first one on ties
    dist[i] = inf;
    for (int j = i + 1; j < n; ++j)
      if (live[j] && at(i, j) < dist[i]) { dist[i] = at(i, j); near[i] = j; }
  };
  for (int i = 0; i < n; ++i) { node[i] = -i - 1; nearest(i); }  // negative: one row; m >= 0: the cluster of merger m
  for (int m = 0; m + 1 < n; ++m) {
    int a = -1;
    for (int i = 0; i + 1 < n; ++i)
      if (live[i] && (a < 0 || dist[i] < dist[a])) a = i;
    const int b = near[a];
    live[b] = 0;
    int l = node[a], r = node[b];                                // a single row stands left of a cluster, an earlier cluster left of a later one
    if ((l >= 0 && r < 0) || (l >= 0 && r >= 0 && l > r)) std::swap(l, r);
    left[m] = l; right[m] = r; node[a] = m;
    dist[a] = inf;
    for (int k = 0; k < n; ++k) {
      if (!live[k] || k == a) continue;
      const double d = (size[a] * at(a, k) + size[b] * at(b, k)) / (size[a] + size[b]);
      at(a, k) = d;
      if (a < k) { if (d < dist[a]) { dist[a] = d; near[a] = k; } }
      else if (d < dist[k]) { dist[k] = d; near[k] = a; }
    }
    size[a] += size[b];
    for (int i = 0; i + 1 < n; ++i)
      if (live[i] && i != a && (near[i] == a || near[i] == b)) nearest(i);
  }
  std::vector<int> todo(1, n > 1 ? n - 2 : -1);
  for (int k = 0; !todo.empty();) {
    const int t = todo.back();
    todo.pop_back();
    if (t < 0) out[k++] = -t - 1;
    else { todo.push_back(right[t]); todo.push_back(left[t]); }
  }
}

}  // namespace rf
}  // namespace survcore
