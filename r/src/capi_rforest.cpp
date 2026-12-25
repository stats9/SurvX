// survcore C API: random forests (plan R8d). Algorithms and sources: survcore/rforest.hpp, rforest_est.hpp, rforest_ext.hpp.
#include "survcore/survcore.h"
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>
#include "survcore/compare.hpp"
#include "survcore/rforest_ext.hpp"
#include "survcore/treerep.hpp"

using namespace survcore;

namespace {

// seeds of the trees b0 .. b0 + nb - 1: from the index source when installed (R's generator, ADR-008), else from seed
void tree_seeds(unsigned long long seed, int b0, int nb, std::uint64_t* out) {
  for (int t = 0; t < nb; ++t) {
    if (IndexSource f = index_source()) {
      const std::uint64_t hi = static_cast<std::uint64_t>(f(2147483647.0)), lo = static_cast<std::uint64_t>(f(2147483647.0));
      out[t] = (hi << 32) ^ lo;
    } else {
      out[t] = rf::Rng(static_cast<std::uint64_t>(seed) + 0x9E3779B97F4A7C15ULL * static_cast<std::uint64_t>(b0 + t + 1)).next();
    }
  }
}

// false unless the arrays describe trees whose children and offsets stay inside their tree
bool make_forest(rf::Forest& f, int ntree, const int* start, const int* var, const int* left, const int* right, const int* coef_start,
                 const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss,
                 const double* gain, const double* coef_val, const int* level_bits) {
  if (ntree < 1 || !start || !var || !left || !right || !coef_start || !coef_n || !level_start || !cut || !miss || !gain) return false;
  for (int b = 0; b < ntree; ++b) {
    const int nn = start[b + 1] - start[b];
    if (start[b] < 0 || nn < 1) return false;
    for (int h = 0; h < nn; ++h) {
      const int a = start[b] + h;
      if (var[a] < -2) return false;
      if (var[a] != -1 && !(left[a] > h && left[a] < nn && right[a] > h && right[a] < nn)) return false;
      if (var[a] == -2 && (coef_n[a] < 1 || coef_start[a] < 0 || !coef_var || !coef_val)) return false;
    }
  }
  f.ntree = ntree; f.start = start; f.var = var; f.left = left; f.right = right; f.coef_start = coef_start; f.coef_n = coef_n;
  f.level_start = level_start; f.coef_var = coef_var; f.cut = cut; f.miss = miss; f.gain = gain; f.coef_val = coef_val;
  f.level_bits = reinterpret_cast<const std::uint32_t*>(level_bits);
  return true;
}

bool check_vars(const rf::Forest& f, int p) {
  for (int a = f.start[0]; a < f.start[f.ntree]; ++a) {
    if (f.var[a] >= p) return false;
    if (f.var[a] == -2)
      for (int k = 0; k < f.coef_n[a]; ++k)
        if (f.coef_var[f.coef_start[a] + k] < 0 || f.coef_var[f.coef_start[a] + k] >= p) return false;
  }
  return true;
}

bool check_leaves(const rf::Forest& f, const int* leaf, int m) {
  for (int i = 0; i < m; ++i)
    for (int b = 0; b < f.ntree; ++b) {
      const int h = leaf[static_cast<std::size_t>(i) * f.ntree + b];
      if (h < 0 || h >= f.nodes(b)) return false;
    }
  return true;
}

bool error_args(int n, int d, int q, int measure, int col, int ycol, int nclass) {
  if (n < 1 || d < 1 || q < 1 || measure < 0 || measure > 5 || col < 0 || col >= d || ycol < 0 || ycol >= q) return false;
  if (measure == rf::M_IBS) return nclass >= 1 && col + nclass <= d && ycol + 2 * nclass <= q;
  if (measure == rf::M_CINDEX) return q >= 2;
  if (measure == rf::M_MSE) return true;
  return nclass >= 2 && col + nclass <= d;
}

bool class_codes(int measure, int n, int q, const double* y, int ycol, int nclass) {
  if (measure == rf::M_MSE || measure == rf::M_CINDEX || measure == rf::M_IBS) return true;
  for (int i = 0; i < n; ++i) {
    const double v = y[static_cast<std::size_t>(i) * q + ycol];
    if (!(v >= 0 && v < nclass && v == std::floor(v))) return false;
  }
  return true;
}

}  // namespace

int sc_rf_grow(int family, int splitrule, int n, int p, int q, const double* X, const int* xtype, const double* Y, const int* ytype, const int* id, const int* cluster, const double* w, const double* cause_w, const int* ip, const double* dp, int b0, int nb, unsigned long long seed, int nthreads, int cap_node, int cap_coef, int cap_bits, int* tree_start, int* var, int* left, int* right, int* coef_start, int* coef_n, int* level_start, double* cut, double* miss, double* gain, int* coef_var, double* coef_val, int* level_bits, int* inbag, int* out_size) try {
  if (n < 2 || p < 1 || q < 1 || nb < 1 || b0 < 0 || !X || !xtype || !Y || !ytype || !ip || !dp || !tree_start || !var || !left ||
      !right || !coef_start || !coef_n || !level_start || !cut || !miss || !gain || !inbag || !out_size)
    return -1;
  if (family < 0 || family > 5 || splitrule < 0 || splitrule > 12) return -1;
  rf::Data d;
  d.n = n; d.p = p; d.q = q; d.X = X; d.xtype = xtype; d.Y = Y; d.ytype = ytype; d.id = id; d.cluster = cluster; d.w = w;
  rf::Options o;
  o.family = family; o.rule = splitrule;
  o.mtry = ip[rf::I_MTRY]; o.nodesize = ip[rf::I_NODESIZE]; o.minevent = ip[rf::I_MINEVENT]; o.depth = ip[rf::I_DEPTH];
  o.nsplit = ip[rf::I_NSPLIT]; o.sample = ip[rf::I_SAMPLE]; o.honest = ip[rf::I_HONEST]; o.group = ip[rf::I_GROUP];
  o.uniform = ip[rf::I_UNIFORM]; o.oblique = ip[rf::I_OBLIQUE]; o.ncause = ip[rf::I_NCAUSE]; o.moment = ip[rf::I_MOMENT];
  o.nprob = ip[rf::I_NPROB];
  o.fraction = dp[rf::D_FRACTION]; o.honest_fraction = dp[rf::D_HONEST]; o.alpha = dp[rf::D_ALPHA]; o.minprop = dp[rf::D_MINPROP];
  o.prob = dp + rf::D_PROB; o.cause_w = cause_w;
  if (o.mtry < 1 || o.nodesize < 1 || o.sample < 0 || o.sample > 3 || o.group < 1 || o.ncause < 1 || o.nprob < 0 || !(o.fraction > 0))
    return -2;
  if ((splitrule == rf::BSGRADIENT || (family == rf::MOMENT && o.moment == rf::MOMENT_QUANTILE)) && o.nprob < 1) return -2;
  if (o.sample == 3) {  // balanced sampling: plain classification with class codes 0, 1, ...
    if (family != rf::CLASSIFICATION || cluster || id || w) return -2;
    for (int i = 0; i < n; ++i)
      if (!(Y[static_cast<std::size_t>(i) * q] >= 0 && Y[static_cast<std::size_t>(i) * q] < n)) return -2;
  }
  const bool surv = family == rf::SURVIVAL || family == rf::COMPETING;
  if (surv && q != 2 && q != 3) return -1;
  if (!surv && (rf::is_count_rule(splitrule) || splitrule == rf::BSGRADIENT)) return -2;
  if (family == rf::MOMENT && o.moment != rf::MOMENT_QUANTILE && q < (o.moment == rf::MOMENT_IV ? 3 : 2)) return -1;
  for (int j = 0; j < p; ++j)
    if (xtype[j] < 0) return -2;
  for (std::size_t k = 0; k < static_cast<std::size_t>(n) * p; ++k) {
    const int t = xtype[k % p];
    if (std::isinf(X[k]) || (t >= 2 && !std::isnan(X[k]) && !(X[k] >= 0 && X[k] < t && X[k] == std::floor(X[k])))) return -2;
  }
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < q; ++j) {
      const double y = Y[static_cast<std::size_t>(i) * q + j];
      if (std::isnan(y) || y == std::numeric_limits<double>::infinity()) return -2;
      if (!surv && ytype[j] >= 2 && !(y >= 0 && y < ytype[j] && y == std::floor(y))) return -2;
    }
    if (surv) {
      const double st = Y[static_cast<std::size_t>(i) * q + 1];
      if (!(st >= 0 && st == std::floor(st) && (family == rf::SURVIVAL ? st <= 1 : st <= o.ncause))) return -2;
    }
    if (w && !(w[i] >= 0 && std::isfinite(w[i]))) return -2;
    if ((cluster && (cluster[i] < 0 || cluster[i] >= n)) || (id && (id[i] < 0 || id[i] >= n))) return -2;
  }
  std::vector<int> time_rank;
  if (surv && q <= 2) {
    std::vector<double> t(n);
    for (int i = 0; i < n; ++i) t[i] = Y[static_cast<std::size_t>(i) * q];
    std::vector<double> u = t;
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    time_rank.resize(n);
    for (int i = 0; i < n; ++i) time_rank[i] = static_cast<int>(std::lower_bound(u.begin(), u.end(), t[i]) - u.begin());
    d.time_rank = time_rank.data();
    d.ntime = static_cast<int>(u.size());
  }
  // order of every column, found once for all trees of the call
  const bool order = !(rf::cuts_without_order(o) && q == 1 && !surv && ytype[0] <= 2);
  std::vector<int> rank(order ? static_cast<std::size_t>(n) * p : 0, 0);
  if (order) {
    std::vector<std::pair<double, int>> col;
    for (int j = 0; j < p; ++j) {
      col.clear();
      for (int i = 0; i < n; ++i) if (!std::isnan(d.x(i, j))) col.push_back({d.x(i, j), i});
      std::sort(col.begin(), col.end());
      int r = 0;
      for (std::size_t k = 0; k < col.size(); ++k) {
        if (k && col[k].first != col[k - 1].first) ++r;
        rank[static_cast<std::size_t>(col[k].second) * p + j] = r;
      }
    }
  }
  d.rank = order ? rank.data() : nullptr;
  // one seed per tree and one per group of trees, from the index source (R's generator when installed)
  std::vector<std::uint64_t> seeds(nb), groups(nb);
  tree_seeds(seed, b0, nb, seeds.data());
  for (int t = 0; t < nb; ++t)
    groups[t] = o.group > 1 ? (t % o.group == 0 ? seeds[t] : groups[t - 1]) : seeds[t];
  if (o.group > 1 && (b0 % o.group != 0 || nb % o.group != 0)) return -2;
  std::vector<rf::Tree> trees(nb);
  survcore::parallel_for(nb, nthreads, [&](int t) {
    int* code = inbag + static_cast<std::size_t>(t) * n;
    rf::draw_sample(d, o, seeds[t], groups[t] ^ 0x5851F42D4C957F2DULL, code);
    rf::grow_tree(d, o, code, seeds[t], trees[t]);
  });
  long long nn = 0, nc = 0, nl = 0;
  for (const auto& t : trees) { nn += t.var.size(); nc += t.coef_var.size(); nl += t.level_bits.size(); }
  const long long big = std::numeric_limits<int>::max();
  if (nn > big || nc > big || nl > big) return -7;
  out_size[0] = static_cast<int>(nn); out_size[1] = static_cast<int>(nc); out_size[2] = static_cast<int>(nl);
  if (nn > cap_node || nc > cap_coef || nl > cap_bits) return -7;
  if ((nc > 0 && (!coef_var || !coef_val)) || (nl > 0 && !level_bits)) return -1;
  int an = 0, ac = 0, al = 0;
  for (int t = 0; t < nb; ++t) {
    const rf::Tree& r = trees[t];
    tree_start[t] = an;
    for (std::size_t h = 0; h < r.var.size(); ++h, ++an) {
      var[an] = r.var[h]; left[an] = r.left[h]; right[an] = r.right[h]; cut[an] = r.cut[h]; miss[an] = r.miss[h]; gain[an] = r.gain[h];
      coef_start[an] = r.coef_start[h] < 0 ? -1 : r.coef_start[h] + ac;
      coef_n[an] = r.coef_n[h];
      level_start[an] = r.level_start[h] < 0 ? -1 : r.level_start[h] + al;
    }
    for (std::size_t k = 0; k < r.coef_var.size(); ++k, ++ac) { coef_var[ac] = r.coef_var[k]; coef_val[ac] = r.coef_val[k]; }
    for (std::uint32_t b : r.level_bits) std::memcpy(level_bits + al++, &b, sizeof b);
  }
  tree_start[nb] = an;
  return 0;
} catch (...) { return -9; }

int sc_rf_apply(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int p, const int* xtype, int m, const double* X, int nthreads, int* leaf) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (p < 1 || m < 1 || !xtype || !X || !leaf) return -1;
  if (!check_vars(f, p)) return -1;
  survcore::parallel_for(m, nthreads, [&](int i) {
    for (int b = 0; b < f.ntree; ++b)
      leaf[static_cast<std::size_t>(i) * f.ntree + b] =
          rf::drop_row(f.tree(b), xtype, X + static_cast<std::size_t>(i) * p, static_cast<std::uint64_t>(i));
  });
  return 0;
} catch (...) { return -9; }

int sc_rf_leaf_values(int estimand, int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int q, const double* Y, const int* ytype, const int* leaf, const int* inbag, int honest, int ngrid, const double* grid, const double* weight, double horizon, int ncause, int nthreads, double* value) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (n < 1 || q < 1 || !Y || !ytype || !leaf || !inbag || !value || ncause < 1 || estimand < 0 || estimand > 6) return -1;
  if ((estimand <= rf::E_MORTALITY) && (ngrid < 1 || !grid)) return -1;
  if (estimand == rf::E_MORTALITY && !weight) return -1;
  if (estimand != rf::E_RESPONSE && q != 2 && q != 3) return -1;
  if (estimand == rf::E_YEARS_LOST && !(horizon > 0)) return -2;
  if (!check_leaves(f, leaf, n)) return -2;
  rf::Data d;
  d.n = n; d.q = q; d.Y = Y; d.ytype = ytype;
  rf::leaf_values(f, d, leaf, inbag, honest != 0, estimand, ngrid, grid, weight, horizon, ncause, nthreads, value);
  return 0;
} catch (...) { return -9; }

int sc_rf_average(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int d, const double* value, int m, const int* new_leaf, const int* inbag, int oob, int nthreads, double* out, double* tree_out) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (d < 1 || m < 1 || !value || !new_leaf || !out || (oob && !inbag)) return -1;
  if (!check_leaves(f, new_leaf, m)) return -2;
  rf::average_leaves(f, value, d, m, new_leaf, inbag, oob != 0, nthreads, out, tree_out);
  return 0;
} catch (...) { return -9; }

int sc_rf_weighted(int type, int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int q, const double* Y, const int* leaf, const int* inbag, int honest, int m, const int* new_leaf, int oob, int ngrid, const double* grid, int nthreads, double* out, double* tree_out) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (type < 0 || type > 5 || n < 1 || q < 1 || m < 1 || !Y || !leaf || !inbag || !new_leaf || !out) return -1;
  if ((type == rf::W_QUANTILE || type == rf::W_POOLED_SURV) && (ngrid < 1 || !grid)) return -1;
  if ((type == rf::W_CAUSAL || type == rf::W_SCORE || type == rf::W_POOLED_SURV) && q < 2) return -1;
  if (type == rf::W_IV && q < 3) return -1;
  if (oob && m > n) return -1;
  if (!check_leaves(f, leaf, n) || !check_leaves(f, new_leaf, m)) return -2;
  rf::Data d;
  d.n = n; d.q = q; d.Y = Y;
  rf::weighted_predict(f, d, leaf, inbag, honest != 0, type, m, new_leaf, oob != 0, ngrid, grid, nthreads, out, tree_out);
  return 0;
} catch (...) { return -9; }

int sc_rf_variance(int ntree, int m, int n, const double* tree, const int* inbag, int method, int group, int subsample, int nthreads, double* var) try {
  if (ntree < 2 || m < 1 || n < 2 || !tree || !inbag || !var || method < 0 || method > 2) return -1;
  if (method == rf::V_LITTLE_BAGS && group < 2) return -2;
  rf::forest_variance(ntree, m, n, tree, inbag, method, group, subsample != 0, nthreads, var);
  return 0;
} catch (...) { return -9; }

int sc_rf_error(int n, int d, const double* pred, int q, const double* y, int measure, int col, int ycol, int nclass, int cause, double* out) try {
  if (!error_args(n, d, q, measure, col, ycol, nclass) || !pred || !y || !out) return -1;
  if (!class_codes(measure, n, q, y, ycol, nclass)) return -2;
  *out = rf::error_value(measure, n, d, pred, y, q, col, ycol, nclass, cause);
  return 0;
} catch (...) { return -9; }

int sc_rf_error_path(int ntree, int n, int d, const double* tree, const int* inbag, int measure, int q, const double* y, int col, int ycol, int nclass, int cause, int block, int nstep, double* out) try {
  if (!error_args(n, d, q, measure, col, ycol, nclass) || ntree < 1 || block < 1 || nstep < 1 || !tree || !inbag || !y || !out) return -1;
  if (!class_codes(measure, n, q, y, ycol, nclass)) return -2;
  rf::error_path(ntree, n, d, tree, inbag, measure, y, q, col, ycol, nclass, cause, block, nstep, out);
  return 0;
} catch (...) { return -9; }

int sc_rf_vimp(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int p, const double* X, const int* xtype, int q, const double* Y, const int* inbag, int d, const double* value, int nspec, const int* spec, int type, int ngroup, const int* group, const int* cond, int ensemble, unsigned long long seed, int nthreads, double* out) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (n < 2 || p < 1 || q < 1 || d < 1 || !X || !xtype || !Y || !inbag || !value || ngroup < 1 || !group || !out || type < 0 || type > 4) return -1;
  if (!check_vars(f, p)) return -1;
  for (int j = 0; j < p; ++j) if (group[j] >= ngroup) return -2;
  if (type == rf::VI_CONDITIONAL && !cond) return -1;
  std::vector<rf::ErrorSpec> s;
  if (type != rf::VI_SPLIT) {
    if (nspec < 1 || !spec) return -1;
    for (int k = 0; k < nspec; ++k) {
      const rf::ErrorSpec e{spec[5 * k], spec[5 * k + 1], spec[5 * k + 2], spec[5 * k + 3], spec[5 * k + 4]};
      if (!error_args(n, d, q, e.measure, e.col, e.ycol, e.nclass)) return -2;
      if (!class_codes(e.measure, n, q, Y, e.ycol, e.nclass)) return -2;
      s.push_back(e);
    }
  }
  rf::Data dat;
  dat.n = n; dat.p = p; dat.q = q; dat.X = X; dat.xtype = xtype; dat.Y = Y;
  std::vector<std::uint64_t> seeds(f.ntree);
  tree_seeds(seed, 0, f.ntree, seeds.data());
  rf::importance(f, dat, inbag, value, d, s, type, ngroup, group, cond, ensemble != 0, seeds.data(), nthreads, out);
  return 0;
} catch (...) { return -9; }

int sc_rf_vimp_variance(int K, int p, const double* sub, const double* full, int n, int b, int jackknife, double* var) try {
  if (K < 2 || p < 1 || !sub || !var || (jackknife && !full) || b < 1 || (jackknife && b >= n) || n < 1) return -1;
  rf::importance_variance(K, p, sub, full, n, b, jackknife != 0, var);
  return 0;
} catch (...) { return -9; }

int sc_rf_min_depth(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int p, double* depth, double* threshold) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (p < 1 || !depth || !threshold) return -1;
  if (!check_vars(f, p)) return -1;
  rf::minimal_depth(f, p, depth, threshold);
  return 0;
} catch (...) { return -9; }

int sc_rf_partial(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int p, const double* X, const int* xtype, int d, const double* value, int xvar, int ngrid, const double* xgrid, int nthreads, double* out, double* ice) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (n < 1 || p < 1 || !X || !xtype || d < 1 || !value || xvar < 0 || xvar >= p || ngrid < 1 || !xgrid || !out) return -1;
  if (!check_vars(f, p)) return -1;
  rf::Data dat;
  dat.n = n; dat.p = p; dat.X = X; dat.xtype = xtype;
  rf::partial_dependence(f, dat, value, d, xvar, ngrid, xgrid, nthreads, out, ice);
  return 0;
} catch (...) { return -9; }

int sc_rf_proximity(int n, int ntree, const int* leaf, const int* inbag, int oob, int nthreads, double* prox) try {
  if (n < 1 || ntree < 1 || !leaf || (oob && !inbag) || !prox) return -1;
  rf::proximity(leaf, n, ntree, inbag, oob != 0, nthreads, prox);
  return 0;
} catch (...) { return -9; }

int sc_rf_linkage_order(int n, const double* D, int* out) try {
  if (n < 1 || !D || !out) return -1;
  std::vector<double> d(D, D + static_cast<std::size_t>(n) * n);
  for (double v : d) if (!std::isfinite(v)) return -2;
  rf::linkage_order(n, d.data(), out);
  return 0;
} catch (...) { return -9; }

int sc_rf_distance(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, const int* leaf, int nthreads, double* out) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (n < 1 || !leaf || !out) return -1;
  if (!check_leaves(f, leaf, n)) return -2;
  rf::forest_distance(f, leaf, n, nthreads, out);
  return 0;
} catch (...) { return -9; }

int sc_rf_tree_table(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int b, int n, const int* leaf, const double* w, const int* status, int cause, int* out_parent, int* out_depth, double* out_rows, double* out_ev_all, double* out_ev_cause) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (b < 0 || b >= ntree || n < 1 || !leaf || !out_parent || !out_depth || !out_rows || !out_ev_all || !out_ev_cause) return -1;
  if (!check_leaves(f, leaf, n)) return -2;
  if (w) for (int i = 0; i < n; ++i) if (!(w[i] >= 0.0) || !std::isfinite(w[i])) return -2;
  rf::tree_shape(f, b, out_parent, out_depth);
  rf::tree_counts(f, b, n, leaf, w, status, cause, out_parent, out_rows, out_ev_all, out_ev_cause);
  return 0;
} catch (...) { return -9; }

int sc_rf_tree_distance(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int type, int p, int n, const int* leaf, int m, int d, const double* pred, int nthreads, double* out) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (type < 0 || type > 4 || p < 1 || !out) return -1;
  if (!check_vars(f, p)) return -2;
  if (type == 1 || type == 3) {
    if (n < 2 || !leaf) return -1;
    if (!check_leaves(f, leaf, n)) return -2;
  }
  if (type == 2 && (m < 1 || d < 1 || !pred)) return -1;
  rf::tree_distance(f, type, p, n, leaf, m, d, pred, nthreads, out);
  return 0;
} catch (...) { return -9; }

int sc_rf_representative(int ntree, const double* dist, double* mean_out, int* best) try {
  if (ntree < 2 || !dist || !mean_out || !best) return -1;
  *best = rf::representative(ntree, dist, mean_out);
  return *best < 0 ? -2 : 0;
} catch (...) { return -9; }

int sc_rf_impute(int ntree, const int* tree_start, const int* var, const int* left, const int* right, const int* coef_start, const int* coef_n, const int* level_start, const int* coef_var, const double* cut, const double* miss, const double* gain, const double* coef_val, const int* level_bits, int n, int p, const double* X, const int* xtype, const int* missing, const int* leaf, const int* inbag, int honest, int nthreads, double* out) try {
  rf::Forest f;
  if (!make_forest(f, ntree, tree_start, var, left, right, coef_start, coef_n, level_start, coef_var, cut, miss, gain, coef_val, level_bits)) return -1;
  if (n < 1 || p < 1 || !X || !xtype || !missing || !leaf || !inbag || !out) return -1;
  if (!check_vars(f, p) || !check_leaves(f, leaf, n)) return -2;
  rf::Data dat;
  dat.n = n; dat.p = p; dat.X = X; dat.xtype = xtype;
  rf::impute_step(dat, missing, leaf, inbag, f, honest != 0, nthreads, out);
  return 0;
} catch (...) { return -9; }

int sc_rf_synthetic(int n, int p, const double* X, const int* xtype, int method, unsigned long long seed, double* out) try {
  if (n < 1 || p < 1 || !X || !xtype || method < 0 || method > 1 || !out) return -1;
  rf::Data dat;
  dat.n = n; dat.p = p; dat.X = X; dat.xtype = xtype;
  std::uint64_t s = 0;
  tree_seeds(seed, 0, 1, &s);
  rf::synthetic(dat, method, s, out);
  return 0;
} catch (...) { return -9; }

int sc_rf_sid_count(int p, const int* xtype) {
  if (p < 1 || !xtype) return -1;
  return rf::sid_main_count(p, xtype);
}

int sc_rf_sidify(int n, int p, const double* X, const int* xtype, double delta, double* main_out, double* inter, int* inter_type, int* dummy) try {
  if (n < 1 || p < 1 || !X || !xtype || !(delta > 0) || !main_out || !inter || !inter_type || !dummy) return -1;
  if (rf::sid_main_count(p, xtype) < 2) return -2;
  for (std::size_t k = 0; k < static_cast<std::size_t>(n) * p; ++k) if (!std::isfinite(X[k])) return -2;
  rf::Data dat;
  dat.n = n; dat.p = p; dat.X = X; dat.xtype = xtype;
  rf::sidify(dat, delta, main_out, inter, inter_type, dummy);
  return 0;
} catch (...) { return -9; }

int sc_rf_ordinal_sets(int J, int nset, int nperm, unsigned long long seed, double* border, double* score) try {
  if (J < 2 || J > 10000 || nset < 1 || nperm < 1 || !border || !score) return -1;
  std::uint64_t s = 0;
  tree_seeds(seed, 0, 1, &s);
  rf::ordinal_sets(J, nset, nperm, s, border, score);
  return 0;
} catch (...) { return -9; }

int sc_rf_ordinal_class(int n, int J, const double* z, const double* border, int* out) try {
  if (n < 1 || J < 2 || !z || !border || !out) return -1;
  for (int i = 0; i < n; ++i) out[i] = std::isnan(z[i]) ? -1 : rf::ordinal_class(z[i], J, border);
  return 0;
} catch (...) { return -9; }

int sc_rf_ordinal_vote(int ntree, int m, int J, const double* tree, const int* inbag, int oob, const double* border, int* out) try {
  if (ntree < 1 || m < 1 || J < 2 || !tree || !border || !out || (oob && !inbag)) return -1;
  rf::ordinal_vote(ntree, m, J, tree, oob ? inbag : nullptr, border, out);
  return 0;
} catch (...) { return -9; }

int sc_rf_ordinal_performance(int n, int J, const int* y, const int* yhat, const double* weight, double* out) try {
  if (n < 1 || J < 2 || !y || !yhat || !weight || !out) return -1;
  *out = rf::ordinal_performance(n, J, y, yhat, weight);
  return 0;
} catch (...) { return -9; }

int sc_rf_survival_q(int n, int K, const double* grid, const double* S, double horizon, int target, double* Q) try {
  if (n < 1 || K < 1 || !grid || !S || !Q || !(horizon > 0) || target < 0 || target > 1) return -1;
  rf::survival_q(n, K, grid, S, horizon, target, Q);
  return 0;
} catch (...) { return -9; }

int sc_rf_causal_survival(int n, int K, const double* grid, const double* SC, const double* Q, const double* q0, const double* W, const double* e, const double* m, const double* time, const int* event, double horizon, int target, double* num, double* den) try {
  if (n < 1 || K < 1 || !grid || !SC || !Q || !q0 || !W || !e || !m || !time || !event || !num || !den || !(horizon > 0) || target < 0 || target > 1) return -1;
  return rf::causal_survival_scores(n, K, grid, SC, Q, q0, W, e, m, time, event, horizon, target, num, den) ? 0 : -2;
} catch (...) { return -9; }

int sc_rf_average_effect(int n, const double* tau, const double* num, const double* den, const double* e, const int* cluster, const int* keep, double* est, double* se, double* gamma) try {
  if (n < 2 || !tau || !num || !den || !e || !est || !se) return -1;
  for (int i = 0; i < n; ++i)
    if (!(e[i] > 0 && e[i] < 1) || (cluster && (cluster[i] < 0 || cluster[i] >= n))) return -2;
  rf::average_effect(n, tau, num, den, e, cluster, keep, est, se, gamma);
  return 0;
} catch (...) { return -9; }

int sc_rf_brier_data(int n, const double* time, const int* status, int cause, int nt, const double* times, const double* W, int surv, double* out) try {
  if (n < 1 || nt < 1 || cause < 1 || !time || !status || !times || !W || !out) return -1;
  for (int k = 1; k < nt; ++k)
    if (!(times[k] > times[k - 1])) return -2;
  rf::brier_rows(n, time, status, cause, nt, times, W, surv != 0, out);
  return 0;
} catch (...) { return -9; }

int sc_rf_classify(int n, int nclass, const double* prob, const double* prior, int* out) try {
  if (n < 1 || nclass < 2 || !prob || !out) return -1;
  for (int c = 0; prior && c < nclass; ++c)
    if (!(prior[c] > 0)) return -2;
  for (int i = 0; i < n; ++i) {
    const double* p = prob + static_cast<std::size_t>(i) * nclass;
    if (std::isnan(p[0])) { out[i] = -1; continue; }
    int best = 0;
    for (int c = 1; c < nclass; ++c)
      if ((prior ? p[c] / prior[c] : p[c]) >= (prior ? p[best] / prior[best] : p[best])) best = c;
    out[i] = best;
  }
  return 0;
} catch (...) { return -9; }

int sc_rf_holdout(int n, int d_without, const double* without, int d_with, const double* with_x, int q, const double* y, int measure,
                  int col, int ycol, int nclass, int cause, double* out) try {
  if (!error_args(n, d_without, q, measure, col, ycol, nclass) || !error_args(n, d_with, q, measure, col, ycol, nclass) || !without ||
      !with_x || !y || !out)
    return -1;
  if (!class_codes(measure, n, q, y, ycol, nclass)) return -2;
  *out = rf::error_value(measure, n, d_without, without, y, q, col, ycol, nclass, cause) -
         rf::error_value(measure, n, d_with, with_x, y, q, col, ycol, nclass, cause);
  return 0;
} catch (...) { return -9; }
