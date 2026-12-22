// Stored trees of a forest as tables, and distances between trees for the choice of a representative tree (R9, step S5).
// Sources: Banerjee, Ding & Noone (2012), Statistics in Medicine 31:1601-1616, sec. 3, eq. (3.1)-(3.4) (distances d0, d1, d2 and the
// weighted d1; the representative tree is the tree with the smallest average distance to all other trees);
// Laabs, Westenberger & Koenig (2024), Advances in Data Analysis and Classification 18:363-380, sec. 3 (distance of the weighted
// splitting variables, d_WSV; the usage score U_i(v) = (1 / max_k l_i(k)) * sum_k 1[s_i(k) = v] / 2^(l_i(k) - 1), root at level 1,
// reproduces their example d_WSV = 1/8).
// Extensions (project rule 10(c)), recorded in the design note: (a) a node summary with several columns (several times, or the
// cumulative incidence of a cause at several times): d2 is the mean over subjects and columns of the squared difference;
// (b) an oblique split counts every covariate of its linear combination as used, with the full weight of the node, in d0 and d_WSV;
// (c) nodes without estimation members (NaN summary) are left out of d2 pair by pair.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>
#include "survcore/parallel.hpp"
#include "survcore/rforest_est.hpp"

namespace survcore {
namespace rf {

// parent (-1 for the root) and depth (root 0) of every node of tree b; children have larger indices than their parent
inline void tree_shape(const Forest& f, int b, int* parent, int* depth) {
  const TreeView t = f.tree(b);
  const int nn = f.nodes(b);
  parent[0] = -1;
  depth[0] = 0;
  for (int h = 0; h < nn; ++h) {
    if (t.var[h] == -1) continue;
    parent[t.left[h]] = h; parent[t.right[h]] = h;
    depth[t.left[h]] = depth[h] + 1; depth[t.right[h]] = depth[h] + 1;
  }
}

// rows (weighted by w, null = 1), events of any cause and events of `cause` in every node of tree b, internal nodes by adding
// the daughters. leaf: n x ntree terminal nodes (sc_rf_apply); status 0 = censored, k = cause k.
inline void tree_counts(const Forest& f, int b, int n, const int* leaf, const double* w, const int* status, int cause, const int* parent,
                        double* rows, double* ev_all, double* ev_cause) {
  const int nn = f.nodes(b);
  std::fill(rows, rows + nn, 0.0); std::fill(ev_all, ev_all + nn, 0.0); std::fill(ev_cause, ev_cause + nn, 0.0);
  for (int i = 0; i < n; ++i) {
    const int h = leaf[static_cast<std::size_t>(i) * f.ntree + b];
    const double wi = w ? w[i] : 1.0;
    rows[h] += wi;
    if (status && status[i] > 0) ev_all[h] += wi;
    if (status && status[i] == cause) ev_cause[h] += wi;
  }
  for (int h = nn - 1; h > 0; --h) {  // daughters have larger indices than their parent
    rows[parent[h]] += rows[h]; ev_all[parent[h]] += ev_all[h]; ev_cause[parent[h]] += ev_cause[h];
  }
}

// covariates used by tree b (1 = used) and the usage scores of Laabs et al. (2024)
inline void tree_usage(const Forest& f, int b, int p, const int* depth, char* used, double* U) {
  const TreeView t = f.tree(b);
  const int nn = f.nodes(b);
  std::fill(used, used + p, static_cast<char>(0));
  std::fill(U, U + p, 0.0);
  int maxl = 0;
  for (int h = 0; h < nn; ++h) if (t.var[h] != -1) maxl = std::max(maxl, depth[h] + 1);
  if (maxl == 0) return;  // a tree without splits uses nothing
  for (int h = 0; h < nn; ++h) {
    if (t.var[h] == -1) continue;
    const double wt = std::ldexp(1.0, -depth[h]) / maxl;  // 1 / 2^(l - 1) / max l with l = depth + 1
    if (t.var[h] == -2) {
      for (int k = 0; k < t.coef_n[h]; ++k) { const int v = t.coef_var[t.coef_start[h] + k]; used[v] = 1; U[v] += wt; }
    } else { used[t.var[h]] = 1; U[t.var[h]] += wt; }
  }
}

// number of pairs of rows in the same terminal node of tree b (sum over nodes of c(c-1)/2) and of trees a and b together
inline double together_pairs(int n, int ntree, const int* leaf, int a, int b, int nnode_a, std::vector<int>& order) {
  // rows sorted by (leaf in a, leaf in b); runs of equal pairs are the cells
  order.resize(n);
  for (int i = 0; i < n; ++i) order[i] = i;
  (void)nnode_a;
  std::sort(order.begin(), order.end(), [&](int x, int y) {
    const int xa = leaf[static_cast<std::size_t>(x) * ntree + a], ya = leaf[static_cast<std::size_t>(y) * ntree + a];
    if (xa != ya) return xa < ya;
    return leaf[static_cast<std::size_t>(x) * ntree + b] < leaf[static_cast<std::size_t>(y) * ntree + b];
  });
  double s = 0.0;
  int run = 1;
  for (int k = 1; k <= n; ++k) {
    const bool same = k < n && leaf[static_cast<std::size_t>(order[k]) * ntree + a] == leaf[static_cast<std::size_t>(order[k - 1]) * ntree + a] &&
                      leaf[static_cast<std::size_t>(order[k]) * ntree + b] == leaf[static_cast<std::size_t>(order[k - 1]) * ntree + b];
    if (same) ++run; else { s += 0.5 * run * (run - 1.0); run = 1; }
  }
  return s;
}

// type 0: d0, 1: d1, 2: d2, 3: d1 weighted by d0 (Banerjee et al. 2012), 4: d_WSV (Laabs et al. 2024). out: ntree x ntree.
// leaf: n x ntree (types 1, 3); pred: ntree x m x d summaries of the nodes of every tree for m rows (type 2), may contain NaN.
inline void tree_distance(const Forest& f, int type, int p, int n, const int* leaf, int m, int d, const double* pred, int nthreads,
                          double* out) {
  const int B = f.ntree;
  std::vector<char> used(static_cast<std::size_t>(B) * p, 0);
  std::vector<double> U(static_cast<std::size_t>(B) * p, 0.0);
  std::vector<double> own(B, 0.0);  // co-clustered pairs of every tree
  if (type == 0 || type == 3 || type == 4) {
    for (int b = 0; b < B; ++b) {
      std::vector<int> par(f.nodes(b)), dep(f.nodes(b));
      tree_shape(f, b, par.data(), dep.data());
      tree_usage(f, b, p, dep.data(), used.data() + static_cast<std::size_t>(b) * p, U.data() + static_cast<std::size_t>(b) * p);
    }
  }
  if (type == 1 || type == 3) {
    parallel_for(B, nthreads, [&](int b) {
      std::vector<int> cnt(f.nodes(b), 0);
      for (int i = 0; i < n; ++i) ++cnt[leaf[static_cast<std::size_t>(i) * B + b]];
      double s = 0.0;
      for (int c : cnt) s += 0.5 * c * (c - 1.0);
      own[b] = s;
    });
  }
  const double npairs = 0.5 * n * (n - 1.0);
  parallel_for(B, nthreads, [&](int a) {
    std::vector<int> order;
    out[static_cast<std::size_t>(a) * B + a] = 0.0;
    for (int b = a + 1; b < B; ++b) {
      double v = 0.0, d0 = 0.0;
      if (type == 0 || type == 3) {
        int mis = 0;
        for (int j = 0; j < p; ++j) mis += used[static_cast<std::size_t>(a) * p + j] != used[static_cast<std::size_t>(b) * p + j];
        d0 = static_cast<double>(mis) / p;
      }
      if (type == 0) v = d0;
      else if (type == 1 || type == 3) {
        // sum over pairs of |I_a - I_b| = P_a + P_b - 2 P_ab
        const double Pab = together_pairs(n, B, leaf, a, b, f.nodes(a), order);
        v = (own[a] + own[b] - 2.0 * Pab) / npairs;
        if (type == 3) v *= d0;
      } else if (type == 2) {
        double s = 0.0; long long cnt = 0;
        for (int i = 0; i < m; ++i)
          for (int k = 0; k < d; ++k) {
            const double x = pred[(static_cast<std::size_t>(a) * m + i) * d + k], y = pred[(static_cast<std::size_t>(b) * m + i) * d + k];
            if (std::isnan(x) || std::isnan(y)) continue;
            s += (x - y) * (x - y); ++cnt;
          }
        v = cnt > 0 ? s / static_cast<double>(cnt) : std::numeric_limits<double>::quiet_NaN();
      } else {
        for (int j = 0; j < p; ++j) { const double u = U[static_cast<std::size_t>(a) * p + j] - U[static_cast<std::size_t>(b) * p + j]; v += u * u; }
      }
      out[static_cast<std::size_t>(a) * B + b] = v;
      out[static_cast<std::size_t>(b) * B + a] = v;
    }
  });
}

// mean distance of every tree to the others (NaN pairs left out) and the index of the smallest (first on ties); -1 when none
inline int representative(int B, const double* dist, double* mean_out) {
  int best = -1;
  for (int a = 0; a < B; ++a) {
    double s = 0.0; int c = 0;
    for (int b = 0; b < B; ++b) {
      if (b == a) continue;
      const double v = dist[static_cast<std::size_t>(a) * B + b];
      if (!std::isnan(v)) { s += v; ++c; }
    }
    mean_out[a] = c > 0 ? s / c : std::numeric_limits<double>::quiet_NaN();
    if (c > 0 && (best < 0 || mean_out[a] < mean_out[best])) best = a;
  }
  return best;
}

}  // namespace rf
}  // namespace survcore
