// Random forests: missing values, unsupervised forests, ordinal forests, scores of causal forests and average effects
// (design note docs/R8D_FOREST_DESIGN.md, section 12; project rule 10).
//
//   imputation from the in-bag members of the terminal nodes, repeated by the caller: Ishwaran et al. (2008), sec. 8; Tang &
//     Ishwaran (2017), sec. 2;
//   synthetic data of unsupervised forests (Addcl1: independent draws from the marginal distributions; Addcl2: uniform draws in
//     the observed ranges): Shi & Horvath (2006), sec. 3;
//   sidification and forest distance: Mantero & Ishwaran (2021), Algorithm 2 and sec. 2.4;
//   ordinal forests: score sets, performance function and combination of the best sets: Hornung (2020), sec. 2;
//   doubly robust scores of causal and causal survival forests: Cui et al. (2023), eqs. 11-14 and 27; augmented inverse
//     probability weighted average effects with cluster-robust standard errors: Athey & Wager (2019), eqs. 8-9.
#pragma once

#include "survcore/parametric.hpp"
#include "survcore/rforest_est.hpp"

namespace survcore {
namespace rf {

// one imputation step: every missing covariate value is replaced by the mean (numeric, ordered: rounded) or the most frequent
// level (nominal) of the non-missing in-bag members of its terminal nodes over the trees (oob: trees in which the row is out of
// bag when there is one). X is the data the forest was applied to, miss marks the originally missing cells.
inline void impute_step(const Data& dat, const int* miss, const int* leaf, const int* code, const Forest& f, bool honest,
                        int nthreads, double* out) {
  const int n = dat.n, p = dat.p, B = f.ntree;
  std::vector<Members> mem(B);
  for (int b = 0; b < B; ++b) mem[b].build(leaf, code, n, B, b, f.nodes(b), honest);
  std::copy(dat.X, dat.X + static_cast<std::size_t>(n) * p, out);
  parallel_for(p, nthreads, [&](int j) {
    const int k = dat.xtype[j] >= 2 ? dat.xtype[j] : 0;
    std::vector<double> count(k);
    for (int i = 0; i < n; ++i) {
      if (!miss[static_cast<std::size_t>(i) * p + j]) continue;
      double s = 0.0, w = 0.0;
      std::fill(count.begin(), count.end(), 0.0);
      for (int pass = 0; pass < 2 && w == 0.0; ++pass)
        for (int b = 0; b < B; ++b) {
          if (pass == 0 && code[static_cast<std::size_t>(b) * n + i] != 0) continue;
          const int h = leaf[static_cast<std::size_t>(i) * B + b];
          double ts = 0.0, tw = 0.0;
          for (int a = mem[b].off[h]; a < mem[b].off[h + 1]; ++a) {
            const int r = mem[b].ids[a];
            if (miss[static_cast<std::size_t>(r) * p + j]) continue;
            const double v = dat.x(r, j);
            tw += mem[b].cnt[a];
            ts += mem[b].cnt[a] * v;
          }
          if (tw == 0.0) continue;
          if (k)
            for (int a = mem[b].off[h]; a < mem[b].off[h + 1]; ++a) {
              const int r = mem[b].ids[a];
              if (!miss[static_cast<std::size_t>(r) * p + j]) count[static_cast<int>(dat.x(r, j))] += mem[b].cnt[a] / tw;
            }
          s += ts / tw;
          w += 1.0;
        }
      if (w == 0.0) continue;  // no donor: the value is kept
      double v = s / w;
      if (k) v = static_cast<double>(std::max_element(count.begin(), count.end()) - count.begin());
      else if (dat.xtype[j] == 1) v = std::round(v);
      out[static_cast<std::size_t>(i) * p + j] = v;
    }
  });
}

// synthetic rows: method 0 draws every column independently from its observed values (Addcl1), method 1 uniformly in the
// observed range, nominal columns from the levels (Addcl2)
inline void synthetic(const Data& dat, int method, std::uint64_t seed, double* out) {
  Rng rng(seed);
  const int n = dat.n, p = dat.p;
  for (int j = 0; j < p; ++j) {
    std::vector<double> v;
    for (int i = 0; i < n; ++i) if (!std::isnan(dat.x(i, j))) v.push_back(dat.x(i, j));
    const int m = static_cast<int>(v.size());
    double lo = 0.0, hi = 0.0;
    if (m) { lo = *std::min_element(v.begin(), v.end()); hi = *std::max_element(v.begin(), v.end()); }
    for (int i = 0; i < n; ++i) {
      double x = std::numeric_limits<double>::quiet_NaN();
      if (m) {
        if (method == 0 || dat.xtype[j] >= 2) x = v[rng.below(m)];
        else x = dat.xtype[j] == 1 ? std::floor(lo + rng.unif() * (hi - lo + 1.0)) : lo + rng.unif() * (hi - lo);
      }
      out[static_cast<std::size_t>(i) * p + j] = x;
    }
  }
}

// number of columns of the sidified main features (nominal columns with more than two levels become one dummy per level)
inline int sid_main_count(int p, const int* xtype) {
  int m = 0;
  for (int j = 0; j < p; ++j) m += xtype[j] > 2 ? xtype[j] : 1;
  return m;
}

// sidification (Mantero & Ishwaran 2021, Algorithm 2), delta = 1. main: n x m, inter: n x m (m - 1) / 2 row-major, interaction
// types: 4 for a pair of dummies (nominal), else numeric. dummy: m flags.
inline void sidify(const Data& dat, double delta, double* main, double* inter, int* inter_type, int* dummy) {
  const int n = dat.n, p = dat.p, m = sid_main_count(p, dat.xtype);
  std::vector<std::vector<double>> col;
  std::vector<int> isd;
  std::vector<std::pair<double, int>> numeric;  // (range, column)
  std::vector<std::vector<double>> cont;
  for (int j = 0; j < p; ++j) {
    if (dat.xtype[j] >= 2) continue;
    std::vector<double> v(n);
    for (int i = 0; i < n; ++i) v[i] = dat.x(i, j);
    cont.push_back(v);
  }
  // translation: positive values with the same maximum
  double span = 0.0;
  for (const auto& v : cont) {
    const auto mm = std::minmax_element(v.begin(), v.end());
    span = std::max(span, *mm.second - *mm.first);
  }
  const double top = span + delta;
  for (std::size_t c = 0; c < cont.size(); ++c) {
    const auto mm = std::minmax_element(cont[c].begin(), cont[c].end());
    const double range = *mm.second - *mm.first, mx = *mm.second;
    for (double& x : cont[c]) x += top - mx;
    numeric.push_back({-range, static_cast<int>(c)});
  }
  std::stable_sort(numeric.begin(), numeric.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  for (const auto& e : numeric) { col.push_back(cont[e.second]); isd.push_back(0); }
  for (int j = 0; j < p; ++j) {
    if (dat.xtype[j] < 2) continue;
    const int k = dat.xtype[j] > 2 ? dat.xtype[j] : 1;
    for (int l = 0; l < k; ++l) {
      std::vector<double> v(n);
      for (int i = 0; i < n; ++i) v[i] = dat.xtype[j] > 2 ? (static_cast<int>(dat.x(i, j)) == l) : dat.x(i, j);
      col.push_back(v);
      isd.push_back(1);
    }
  }
  // staggering: delta plus the maximum of the previous variable
  double prev = 0.0;
  for (int c = 0; c < m; ++c) {
    const double add = delta + prev;
    for (double& x : col[c]) x += add;
    prev = *std::max_element(col[c].begin(), col[c].end());
    dummy[c] = isd[c];
  }
  for (int i = 0; i < n; ++i)
    for (int c = 0; c < m; ++c) main[static_cast<std::size_t>(i) * m + c] = col[c][i];
  const int np = m * (m - 1) / 2;
  int k = 0;
  for (int a = 0; a < m; ++a)
    for (int b = a + 1; b < m; ++b, ++k) {
      const bool both = isd[a] && isd[b];
      inter_type[k] = both ? 4 : 0;
      const double amin = *std::min_element(col[a].begin(), col[a].end()), bmin = *std::min_element(col[b].begin(), col[b].end());
      for (int i = 0; i < n; ++i)
        inter[static_cast<std::size_t>(i) * np + k] =
            both ? 2.0 * (col[a][i] > amin) + (col[b][i] > bmin) : col[a][i] * col[b][i];
    }
}

// forest distance of every pair of rows: mean over the trees of S / R, the splits between the two terminal nodes through their
// lowest common ancestor over the splits through the root (Mantero & Ishwaran 2021, sec. 2.4)
inline void forest_distance(const Forest& f, const int* leaf, int n, int nthreads, double* out) {
  const int B = f.ntree;
  std::vector<std::vector<int>> parent(B), depth(B);
  for (int b = 0; b < B; ++b) {
    const TreeView t = f.tree(b);
    const int nn = f.nodes(b);
    parent[b].assign(nn, -1); depth[b].assign(nn, 0);
    for (int h = 0; h < nn; ++h)
      if (t.var[h] != -1)
        for (int c : {t.left[h], t.right[h]}) { parent[b][c] = h; depth[b][c] = depth[b][h] + 1; }
  }
  parallel_for(n, nthreads, [&](int i) {
    for (int j = 0; j < n; ++j) {
      double s = 0.0;
      for (int b = 0; b < B; ++b) {
        int u = leaf[static_cast<std::size_t>(i) * B + b], v = leaf[static_cast<std::size_t>(j) * B + b];
        if (u == v) continue;
        const int du = depth[b][u], dv = depth[b][v];
        while (u != v) {
          if (depth[b][u] >= depth[b][v]) u = parent[b][u];
          else v = parent[b][v];
        }
        const int c = depth[b][u];
        s += static_cast<double>(du - c + dv - c) / (du + dv);
      }
      out[static_cast<std::size_t>(i) * n + j] = s / B;
    }
  });
}

// candidate class borders of an ordinal forest on [0, 1] (Hornung 2020, sec. 2.1.2): border B x (J + 1), score B x J
inline void ordinal_sets(int J, int B, int nperm, std::uint64_t seed, double* border, double* score) {
  Rng rng(seed);
  std::vector<std::vector<int>> rank(B);
  std::vector<int> base(J);
  std::iota(base.begin(), base.end(), 0);
  auto shuffle = [&](std::vector<int>& v) { for (int k = static_cast<int>(v.size()) - 1; k > 0; --k) std::swap(v[k], v[rng.below(k + 1)]); };
  long long fact = 1;
  for (int j = 2; j <= J && fact <= B; ++j) fact *= j;
  if (fact < B) {
    std::vector<std::vector<int>> all;
    std::vector<int> v = base;
    do all.push_back(v); while (std::next_permutation(v.begin(), v.end()));
    for (int k = static_cast<int>(all.size()) - 1; k > 0; --k) std::swap(all[k], all[rng.below(k + 1)]);
    const int na = static_cast<int>(all.size());
    for (int b = 0; b < B; ++b) rank[b] = b < (B / na) * na ? all[b % na] : all[rng.below(na)];
  } else {
    rank[0] = base;
    shuffle(rank[0]);
    for (int b = 1; b < B; ++b) {
      double far = -1.0;
      std::vector<int> v = base;
      for (int l = 0; l < nperm; ++l) {
        shuffle(v);
        double d = 0;
        for (int j = 0; j < J; ++j) d += static_cast<double>(v[j] - rank[b - 1][j]) * (v[j] - rank[b - 1][j]);
        if (d > far) { far = d; rank[b] = v; }
      }
    }
  }
  std::vector<double> u(J + 1), width(J);
  std::vector<int> order(J);
  for (int b = 0; b < B; ++b) {
    u[0] = 0.0; u[J] = 1.0;
    for (int j = 1; j < J; ++j) u[j] = rng.unif();
    std::sort(u.begin() + 1, u.end() - 1);
    for (int j = 0; j < J; ++j) width[j] = u[j + 1] - u[j];
    std::sort(width.begin(), width.end());
    double* d = border + static_cast<std::size_t>(b) * (J + 1);
    d[0] = 0.0;
    for (int j = 0; j < J; ++j) d[j + 1] = d[j] + width[rank[b][j]];
    d[J] = 1.0;
    for (int j = 0; j < J; ++j) score[static_cast<std::size_t>(b) * J + j] = qnorm_std(0.5 * (d[j] + d[j + 1]));
  }
}

// class of a prediction z given the borders d (J + 1)
inline int ordinal_class(double z, int J, const double* d) {
  int j = 0;
  while (j < J - 1 && z > qnorm_std(d[j + 1])) ++j;
  return j;
}

// Hornung (2020), sec. 2.2: the class of every tree from its own value and the optimised borders, then plurality voting.
// tree: ntree x m values (tree after tree); code (null: every tree): in-bag codes, only trees with code 0 vote (out of bag);
// a tie goes to the lower class; -1 when no tree votes
inline void ordinal_vote(int ntree, int m, int J, const double* tree, const int* code, const double* border, int* out) {
  std::vector<int> count(J);
  for (int i = 0; i < m; ++i) {
    std::fill(count.begin(), count.end(), 0);
    int used = 0;
    for (int b = 0; b < ntree; ++b) {
      const std::size_t at = static_cast<std::size_t>(b) * m + i;
      if ((code && code[at] != 0) || std::isnan(tree[at])) continue;
      ++count[ordinal_class(tree[at], J, border)];
      ++used;
    }
    out[i] = used ? static_cast<int>(std::max_element(count.begin(), count.end()) - count.begin()) : -1;
  }
}

// performance sum_j w_j (sensitivity_j + specificity_j - 1) (Hornung 2020, eq. 1); w: class weights
inline double ordinal_performance(int n, int J, const int* y, const int* yhat, const double* w) {
  double g = 0.0;
  for (int j = 0; j < J; ++j) {
    double tp = 0, pos = 0, tn = 0, neg = 0;
    for (int i = 0; i < n; ++i) {
      if (y[i] == j) { ++pos; tp += yhat[i] == j; }
      else { ++neg; tn += yhat[i] != j; }
    }
    if (pos > 0 && neg > 0) g += w[j] * (tp / pos + tn / neg - 1.0);
  }
  return g;
}

// conditional mean of the transformed time given survival beyond each grid point (Cui et al. 2023, sec. 2.3): target 0 the time
// restricted to horizon, 1 the indicator of survival beyond horizon. S: n x K survival at the grid (a right-continuous step
// function); Q: n x K.
inline void survival_q(int n, int K, const double* grid, const double* S, double horizon, int target, double* Q) {
  for (int i = 0; i < n; ++i) {
    const double* s = S + static_cast<std::size_t>(i) * K;
    double* q = Q + static_cast<std::size_t>(i) * K;
    double sh = 1.0;
    for (int k = 0; k < K && grid[k] <= horizon; ++k) sh = s[k];
    double area = 0.0;  // integral of S from grid[k] to the horizon
    for (int k = K - 1; k >= 0; --k) {
      if (grid[k] >= horizon) { q[k] = target == 0 ? horizon : 1.0; continue; }
      const double end = k + 1 < K ? std::min(grid[k + 1], horizon) : horizon;
      area += s[k] * (end - grid[k]);
      if (target == 0) q[k] = s[k] > 0 ? grid[k] + area / s[k] : grid[k];
      else q[k] = s[k] > 0 ? sh / s[k] : 0.0;
    }
  }
}

// num and den of the doubly robust score psi = num - tau den (Cui et al. 2023, eq. 11). SC: n x K censoring survival at the
// grid (positive), Q: n x K, q0: E[y(T) | X, W] unconditionally (the value before the first grid point); e, m: propensity and
// outcome regression. time: follow-up, event: 1 observed.
inline bool causal_survival_scores(int n, int K, const double* grid, const double* SC, const double* Q, const double* q0,
                                   const double* W, const double* e, const double* m, const double* time, const int* event,
                                   double horizon, int target, double* num, double* den) {
  for (int i = 0; i < n; ++i) {
    const double u = std::min(time[i], horizon);
    const bool complete = event[i] > 0 || time[i] >= horizon;
    const double y = target == 0 ? u : (time[i] > horizon || (time[i] >= horizon && event[i] == 0) ? 1.0 : 0.0);
    const double* sc = SC + static_cast<std::size_t>(i) * K;
    const double* q = Q + static_cast<std::size_t>(i) * K;
    double S = 1.0, Lambda = 0.0, a = 0.0, b = 0.0, qu = q0[i];
    for (int k = 0; k < K && grid[k] <= u; ++k) {
      if (!(sc[k] > 0)) return false;
      const double L = -std::log(sc[k]);
      const double dL = L - Lambda;
      Lambda = L;
      S = sc[k];
      a += dL / S * (q[k] - m[i]);
      b += dL / S;
      qu = q[k];
    }
    const double w = W[i] - e[i];
    num[i] = w * ((qu - m[i] + (complete ? y - qu : 0.0)) / S - a);
    den[i] = w * w * (1.0 / S - b);
  }
  return true;
}

// average effect from the doubly robust scores Gamma_i = tau_i + (num_i - tau_i den_i) / (e_i (1 - e_i)), averaged within
// clusters and then over clusters (Athey & Wager 2019, eq. 8); keep: null or flags of the rows used
inline void average_effect(int n, const double* tau, const double* num, const double* den, const double* e, const int* cluster,
                           const int* keep, double* est, double* se, double* gamma) {
  int J = n;
  if (cluster) { J = 0; for (int i = 0; i < n; ++i) J = std::max(J, cluster[i] + 1); }
  std::vector<double> s(J, 0.0), c(J, 0.0);
  for (int i = 0; i < n; ++i) {
    const double g = tau[i] + (num[i] - tau[i] * den[i]) / (e[i] * (1.0 - e[i]));
    if (gamma) gamma[i] = g;
    if (keep && !keep[i]) continue;
    const int k = cluster ? cluster[i] : i;
    s[k] += g; c[k] += 1.0;
  }
  double mean = 0.0;
  int used = 0;
  for (int k = 0; k < J; ++k) if (c[k] > 0) { s[k] /= c[k]; mean += s[k]; ++used; }
  mean /= used;
  double v = 0.0;
  for (int k = 0; k < J; ++k) if (c[k] > 0) v += (s[k] - mean) * (s[k] - mean);
  *est = mean;
  *se = used > 1 ? std::sqrt(v / used / (used - 1)) : std::numeric_limits<double>::quiet_NaN();
}

}  // namespace rf
}  // namespace survcore
