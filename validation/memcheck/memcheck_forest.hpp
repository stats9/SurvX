// Memory check of the random forest functions (sc_rf_*): every family and split rule, the estimators, and invalid inputs.
#pragma once
#include "survcore/survcore.h"
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>
#include <vector>

namespace rfcheck {

struct Forest {
  int ntree = 0, n = 0, p = 0;
  std::vector<int> start, var, left, right, cs, cn, ls, cvar, bits, inbag;
  std::vector<double> cut, miss, gain, cval;
};
#define RF_ARGS(f) f.ntree, f.start.data(), f.var.data(), f.left.data(), f.right.data(), f.cs.data(), f.cn.data(), f.ls.data(), \
    f.cvar.data(), f.cut.data(), f.miss.data(), f.gain.data(), f.cval.data(), f.bits.data()

struct Tally {
  int calls = 0, failed = 0, tried = 0, refused = 0;
  void ok(int rc, const char* what) { ++calls; if (rc != 0) { ++failed; std::printf("forest call failed: %s (%d)\n", what, rc); } }
  void bad(int rc) { ++calls; ++tried; refused += rc < 0; }
};

inline int grow(Forest& f, int family, int rule, int n, int p, int q, const std::vector<double>& X, const std::vector<int>& xtype,
                const std::vector<double>& Y, const std::vector<int>& ytype, const int* cluster, const double* w, std::vector<int> ip,
                int ntree, int nthreads, double fraction = 0.632) {
  std::vector<double> dp = {fraction, 0.5, 0.99, 0.1, 0.5, 0.75};
  if (family == 5) dp = {fraction, 0.5, 0.99, 0.1, 0.25, 0.5, 0.75};
  const std::size_t cap = static_cast<std::size_t>(ntree) * 2 * n;
  f.ntree = ntree; f.n = n; f.p = p;
  f.start.assign(ntree + 1, 0); f.var.assign(cap, 0); f.left = f.right = f.cs = f.cn = f.ls = f.var;
  f.cut.assign(cap, 0); f.miss = f.gain = f.cut;
  f.cvar.assign(cap * 3, 0); f.cval.assign(cap * 3, 0); f.bits.assign(cap, 0); f.inbag.assign(static_cast<std::size_t>(ntree) * n, 0);
  int size[3] = {0, 0, 0};
  return sc_rf_grow(family, rule, n, p, q, X.data(), xtype.data(), Y.data(), ytype.data(), nullptr, cluster, w, nullptr, ip.data(),
                    dp.data(), 0, ntree, 7ULL, nthreads, static_cast<int>(cap), static_cast<int>(cap * 3), static_cast<int>(cap),
                    f.start.data(), f.var.data(), f.left.data(), f.right.data(), f.cs.data(), f.cn.data(), f.ls.data(), f.cut.data(),
                    f.miss.data(), f.gain.data(), f.cvar.data(), f.cval.data(), f.bits.data(), f.inbag.data(), size);
}

// options: mtry, nodesize, events, depth, nsplit, sampling, honesty, group, uniform, oblique, causes, moment, probabilities
inline std::vector<int> options(int mtry, int nodesize, int nsplit, int sample, int ncause = 1, int moment = 0, int nprob = 2) {
  return {mtry, nodesize, 0, -1, nsplit, sample, 0, 1, 0, 0, ncause, moment, nprob};
}

inline void run(Tally& T) {
  std::mt19937_64 gen(5);
  auto U = [&]() { return std::uniform_real_distribution<double>(0, 1)(gen); };
  const int n = 90, p = 4, ntree = 12;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<int> xtype = {0, 1, 3, 0};
  std::vector<double> X(n * p), Ys(n * 2), Yc(n * 2), Ye(n * 3), Yr(n * 2), Yk(n * 1), Ym(n * 3);
  for (int i = 0; i < n; ++i) {
    X[i * p] = U(); X[i * p + 1] = std::floor(5 * U()); X[i * p + 2] = std::floor(3 * U()); X[i * p + 3] = U();
    const double t = -std::log(U()) / (0.5 + 2 * X[i * p]), c = -std::log(U()) / 0.4;
    Ys[i * 2] = std::ceil(20 * std::min(t, c)) / 20; Ys[i * 2 + 1] = t <= c ? 1 : 0;
    Yc[i * 2] = Ys[i * 2]; Yc[i * 2 + 1] = t <= c ? (U() < 0.6 ? 1 : 2) : 0;
    Ye[i * 3] = Ys[i * 2]; Ye[i * 3 + 1] = Ys[i * 2 + 1]; Ye[i * 3 + 2] = U() < 0.5 ? 0.0 : Ys[i * 2] * 0.3;
    Yr[i * 2] = X[i * p] + U(); Yr[i * 2 + 1] = U() < X[i * p] ? 1 : 0;
    Yk[i] = Yr[i * 2 + 1];
    Ym[i * 3] = Yr[i * 2]; Ym[i * 3 + 1] = U() < 0.5 ? 1 : 0; Ym[i * 3 + 2] = U();
  }
  std::vector<double> Xna = X;
  for (int k = 0; k < n * p; k += 11) Xna[k] = nan;
  std::vector<int> cluster(n);
  for (int i = 0; i < n; ++i) cluster[i] = i / 3;
  std::vector<double> w(n);
  for (int i = 0; i < n; ++i) w[i] = 0.5 + U();
  const std::vector<int> ys = {0, 0}, yc = {0, 0}, ye = {0, 0, 0}, yr = {0, 2}, yk = {2}, ym = {0, 0, 0};
  Forest f;

  // every split rule on its family, with and without missing values, clusters, weights and threads
  for (int rule : {0, 1, 2, 3, 4, 5, 12}) {
    T.ok(grow(f, 0, rule, n, p, 2, X, xtype, Ys, ys, nullptr, nullptr, options(2, 5, 0, 1), ntree, 1), "survival");
    T.ok(grow(f, 0, rule, n, p, 2, Xna, xtype, Ys, ys, cluster.data(), w.data(), options(3, 3, 4, 0), ntree, 3), "survival mixed");
    T.ok(grow(f, 0, rule, n, p, 3, X, xtype, Ye, ye, nullptr, nullptr, options(2, 5, 3, 1), ntree, 1), "survival entry");
  }
  for (int rule : {6, 7, 0})
    T.ok(grow(f, 1, rule, n, p, 2, Xna, xtype, Yc, yc, nullptr, w.data(), options(2, 5, 5, 1, 2), ntree, 2), "competing");
  for (int rule : {8, 9, 11, 12}) T.ok(grow(f, 2, rule, n, p, 2, X, xtype, Yr, yr, nullptr, nullptr, options(2, 2, 0, 0), ntree, 2), "response");
  T.ok(grow(f, 3, 10, n, p, 1, X, xtype, Yk, yk, nullptr, nullptr, options(2, 1, 0, 0), ntree, 1), "Hellinger");
  for (int moment : {0, 1, 2, 3}) {
    std::vector<int> o = options(2, 5, 0, 1, 1, moment, 3);
    o[6] = 1; o[7] = 2;
    T.ok(grow(f, 5, 8, n, p, 3, X, xtype, Ym, ym, nullptr, nullptr, o, ntree, 2), "moment");
  }
  for (int rule : {0, 8}) {
    std::vector<int> o = options(4, 5, 0, 1);
    o[9] = 2; o[8] = 1;
    T.ok(grow(f, rule == 0 ? 0 : 2, rule, n, p, rule == 0 ? 2 : 1, Xna, xtype, rule == 0 ? Ys : Yk, rule == 0 ? ys : yr, nullptr, nullptr, o,
              ntree, 1),
         "oblique");
  }

  // estimators on a survival, a competing-risks and a response forest
  std::vector<double> grid = {0.1, 0.3, 0.6, 1.0, 2.0}, weight = {1, 2, 3, 4, 5}, q = {0.25, 0.5, 0.9};
  for (int fam : {0, 1, 2}) {
    const std::vector<double>& Y = fam == 0 ? Ys : (fam == 1 ? Yc : Yr);
    const std::vector<int>& yt = fam == 2 ? yr : ys;
    T.ok(grow(f, fam, fam == 0 ? 0 : (fam == 1 ? 6 : 8), n, p, 2, Xna, xtype, Y, yt, nullptr, nullptr, options(2, 5, 0, 1, fam == 1 ? 2 : 1), ntree, 1), "forest");
    const int nodes = f.start[ntree];
    std::vector<int> leaf(n * ntree);
    T.ok(sc_rf_apply(RF_ARGS(f), p, xtype.data(), n, Xna.data(), 2, leaf.data()), "apply");
    std::vector<double> val, pred, tree;
    const int ncause = fam == 1 ? 2 : 1;
    for (int est : (fam == 2 ? std::vector<int>{6} : std::vector<int>{0, 1, 2, 3, 4, 5})) {
      const int d = est == 6 ? 3 : (est == 4 ? 1 : (est == 5 ? ncause : (est == 2 || est == 3 ? 5 * ncause : 5)));
      val.assign(static_cast<std::size_t>(nodes) * d, 0);
      T.ok(sc_rf_leaf_values(est, RF_ARGS(f), n, 2, Y.data(), yt.data(), leaf.data(), f.inbag.data(), 0, 5, grid.data(), weight.data(),
                             1.5, ncause, 2, val.data()),
           "leaf values");
      pred.assign(static_cast<std::size_t>(n) * d, 0); tree.assign(static_cast<std::size_t>(ntree) * n * d, 0);
      T.ok(sc_rf_average(RF_ARGS(f), d, val.data(), n, leaf.data(), f.inbag.data(), 1, 2, pred.data(), tree.data()), "average");
    }
    const int d = fam == 2 ? 3 : (fam == 1 ? 2 : 1);
    val.assign(static_cast<std::size_t>(nodes) * d, 0);
    T.ok(sc_rf_leaf_values(fam == 2 ? 6 : (fam == 1 ? 5 : 4), RF_ARGS(f), n, 2, Y.data(), yt.data(), leaf.data(), f.inbag.data(), 0, 5,
                           grid.data(), weight.data(), 1.5, ncause, 1, val.data()),
         "risk values");
    pred.assign(static_cast<std::size_t>(n) * d, 0); tree.assign(static_cast<std::size_t>(ntree) * n * d, 0);
    T.ok(sc_rf_average(RF_ARGS(f), d, val.data(), n, leaf.data(), f.inbag.data(), 1, 1, pred.data(), tree.data()), "average");
    const std::vector<int> spec = fam == 2 ? std::vector<int>{0, 0, 0, 0, 0, 1, 1, 1, 2, 0} : std::vector<int>{3, 0, 0, 0, 1};
    const int ns = static_cast<int>(spec.size()) / 5;
    double err = 0;
    T.ok(sc_rf_error(n, d, pred.data(), 2, Y.data(), spec[0], spec[1], spec[2], spec[3], spec[4], &err), "error");
    std::vector<double> path(4);
    T.ok(sc_rf_error_path(ntree, n, d, tree.data(), f.inbag.data(), spec[0], 2, Y.data(), spec[1], spec[2], spec[3], spec[4], 3, 4, path.data()), "path");
    std::vector<int> group = {0, 1, 1, -1}, cond(p * p, 1);
    std::vector<double> imp(2 * ns);
    for (int type : {0, 1, 2, 3, 4})
      for (int ens : {0, 1})
        T.ok(sc_rf_vimp(RF_ARGS(f), n, p, Xna.data(), xtype.data(), 2, Y.data(), f.inbag.data(), d, val.data(), ns, spec.data(), type, 2,
                        group.data(), cond.data(), ens, 3ULL, 2, imp.data()),
             "vimp");
    std::vector<double> depth(p), part(3 * d), ice(3 * n * d), var(n), prox(n * n);
    double thr = 0;
    T.ok(sc_rf_min_depth(RF_ARGS(f), p, depth.data(), &thr), "depth");
    T.ok(sc_rf_partial(RF_ARGS(f), n, p, Xna.data(), xtype.data(), d, val.data(), 0, 3, q.data(), 2, part.data(), ice.data()), "partial");
    std::vector<double> first(static_cast<std::size_t>(ntree) * n);
    for (std::size_t k = 0; k < first.size(); ++k) first[k] = tree[k * d];
    for (int method : {0, 1, 2})
      T.ok(sc_rf_variance(ntree, n, n, first.data(), f.inbag.data(), method, 2, 1, 2, var.data()), "variance");
    T.ok(sc_rf_proximity(n, ntree, leaf.data(), f.inbag.data(), 1, 2, prox.data()), "proximity");
    T.ok(sc_rf_distance(RF_ARGS(f), n, leaf.data(), 2, prox.data()), "distance");
    std::vector<int> order(n);
    T.ok(sc_rf_linkage_order(n, prox.data(), order.data()), "linkage order");
    T.ok(sc_rf_linkage_order(1, prox.data(), order.data()), "linkage order of one row");
    T.bad(sc_rf_linkage_order(0, prox.data(), order.data()));
    T.bad(sc_rf_linkage_order(n, nullptr, order.data()));
    const double kept = prox[1];
    prox[1] = std::nan("");
    T.bad(sc_rf_linkage_order(n, prox.data(), order.data()));
    prox[1] = kept;
    std::vector<int> missing(n * p);
    for (int k = 0; k < n * p; ++k) missing[k] = std::isnan(Xna[k]);
    std::vector<double> filled(n * p);
    T.ok(sc_rf_impute(RF_ARGS(f), n, p, Xna.data(), xtype.data(), missing.data(), leaf.data(), f.inbag.data(), 0, 2, filled.data()), "impute");
    std::vector<double> wq(static_cast<std::size_t>(n) * n), tr(static_cast<std::size_t>(ntree) * n);
    T.ok(sc_rf_weighted(0, RF_ARGS(f), n, 2, Y.data(), leaf.data(), f.inbag.data(), 0, n, leaf.data(), 1, 0, nullptr, 2, wq.data(), nullptr), "weights");
    T.ok(sc_rf_weighted(1, RF_ARGS(f), n, 2, Y.data(), leaf.data(), f.inbag.data(), 0, n, leaf.data(), 0, 3, q.data(), 2, wq.data(), nullptr), "quantiles");
    T.ok(sc_rf_weighted(2, RF_ARGS(f), n, 2, Y.data(), leaf.data(), f.inbag.data(), 0, n, leaf.data(), 1, 0, nullptr, 2, wq.data(), tr.data()), "effect");
    T.ok(sc_rf_weighted(4, RF_ARGS(f), n, 2, Y.data(), leaf.data(), f.inbag.data(), 0, n, leaf.data(), 0, 0, nullptr, 2, wq.data(), tr.data()), "score");
    T.ok(sc_rf_weighted(5, RF_ARGS(f), n, 2, Y.data(), leaf.data(), f.inbag.data(), 0, n, leaf.data(), 0, 5, grid.data(), 2, wq.data(), nullptr), "pooled");
    std::vector<int> every(f.inbag.size(), 1);                     // no tree leaves a row out: the values of the trees are missing too
    T.ok(sc_rf_weighted(2, RF_ARGS(f), n, 2, Y.data(), leaf.data(), every.data(), 0, n, leaf.data(), 1, 0, nullptr, 2, wq.data(), tr.data()), "effect without a tree");
    for (double v : tr) if (!std::isnan(v)) { T.ok(-1, "missing values of the trees"); break; }
    // invalid
    std::vector<int> badleaf = leaf;
    badleaf[0] = 100000;
    T.bad(sc_rf_apply(RF_ARGS(f), 1, xtype.data(), n, Xna.data(), 1, leaf.data()));
    T.bad(sc_rf_average(RF_ARGS(f), d, val.data(), n, badleaf.data(), f.inbag.data(), 1, 1, pred.data(), nullptr));
    T.bad(sc_rf_distance(RF_ARGS(f), n, badleaf.data(), 1, prox.data()));
    T.bad(sc_rf_partial(RF_ARGS(f), n, p, Xna.data(), xtype.data(), d, val.data(), p, 3, q.data(), 1, part.data(), nullptr));
    T.bad(sc_rf_error(n, d, pred.data(), 2, Y.data(), 9, 0, 0, 0, 0, &err));
    T.bad(sc_rf_variance(1, n, n, first.data(), f.inbag.data(), 0, 2, 0, 1, var.data()));
    Forest g = f;
    g.left[0] = 1000000;
    if (g.var[0] != -1) T.bad(sc_rf_min_depth(RF_ARGS(g), p, depth.data(), &thr));
  }

  // synthetic data, sidification, ordinal and causal functions
  std::vector<double> Xs(n * p), sub = {0.1, 0.2, 0.15, 0.3, 0.2, 0.25}, full = {0.2, 0.2}, vv(2);
  for (int m : {0, 1}) T.ok(sc_rf_synthetic(n, p, Xna.data(), xtype.data(), m, 1ULL, Xs.data()), "synthetic");
  T.ok(sc_rf_vimp_variance(3, 2, sub.data(), full.data(), n, 30, 1, vv.data()), "vimp variance");
  T.ok(sc_rf_vimp_variance(3, 2, sub.data(), full.data(), n, n, 0, vv.data()), "vimp variance .164");
  std::vector<double> pr(n * 2, 0.5), prior = {0.7, 0.3};
  std::vector<int> cls2(n);
  T.ok(sc_rf_classify(n, 2, pr.data(), prior.data(), cls2.data()), "classify");

  // balanced sampling, the rows of the integrated Brier score and its error
  T.ok(grow(f, 3, 9, n, p, 1, X, xtype, Yk, yk, nullptr, nullptr, options(2, 1, 0, 3), ntree, 2), "balanced");
  T.bad(grow(f, 3, 9, n, p, 1, X, xtype, Yk, yk, cluster.data(), nullptr, options(2, 1, 0, 3), ntree, 1));
  T.bad(grow(f, 2, 8, n, p, 1, X, xtype, Yk, yk, nullptr, nullptr, options(2, 5, 0, 3), ntree, 1));
  {
    std::vector<double> time(n), W(n * 3, 1.0), rows(n * 6), risk(n * 3);
    std::vector<int> state(n);
    for (int i = 0; i < n; ++i) { time[i] = Ys[i * 2]; state[i] = static_cast<int>(Ys[i * 2 + 1]); }
    for (double& v : risk) v = U();
    const std::vector<double> at = {0.2, 0.5, 1.0}, flat = {0.5, 0.5, 1.0};
    double err = 0.0;
    for (int surv : {0, 1})
      T.ok(sc_rf_brier_data(n, time.data(), state.data(), 1, 3, at.data(), W.data(), surv, rows.data()), "brier data");
    T.ok(sc_rf_brier_data(n, time.data(), state.data(), 1, 1, at.data(), W.data(), 0, rows.data()), "brier data one time");
    T.ok(sc_rf_brier_data(n, time.data(), state.data(), 1, 3, at.data(), W.data(), 0, rows.data()), "brier data");
    T.ok(sc_rf_error(n, 3, risk.data(), 6, rows.data(), 5, 0, 0, 3, 1, &err), "integrated brier");
    T.bad(sc_rf_brier_data(n, time.data(), state.data(), 1, 3, flat.data(), W.data(), 0, rows.data()));
    T.bad(sc_rf_brier_data(n, time.data(), state.data(), 0, 3, at.data(), W.data(), 0, rows.data()));
    T.bad(sc_rf_error(n, 3, risk.data(), 6, rows.data(), 5, 1, 0, 3, 1, &err));
  }
  double diff = 0;
  T.ok(sc_rf_holdout(n, 1, Xs.data(), 1, X.data(), 2, Yr.data(), 0, 0, 0, 0, 0, &diff), "holdout");
  prior[0] = 0;
  T.bad(sc_rf_classify(n, 2, pr.data(), prior.data(), cls2.data()));
  T.bad(sc_rf_holdout(n, 1, Xs.data(), 1, X.data(), 2, Yr.data(), 1, 0, 1, 1, 0, &diff));
  const int m = sc_rf_sid_count(p, xtype.data());
  std::vector<double> mainv(n * m), inter(n * m * (m - 1) / 2);
  std::vector<int> itype(m * (m - 1) / 2), dummy(m);
  T.ok(sc_rf_sidify(n, p, X.data(), xtype.data(), 1.0, mainv.data(), inter.data(), itype.data(), dummy.data()), "sidify");
  for (int J : {3, 9}) {
    std::vector<double> border(50 * (J + 1)), score(50 * J), pw(J, 1.0 / J);
    std::vector<int> cls(n), obs(n);
    for (int i = 0; i < n; ++i) obs[i] = i % J;
    T.ok(sc_rf_ordinal_sets(J, 50, 20, 4ULL, border.data(), score.data()), "ordinal sets");
    T.ok(sc_rf_ordinal_class(n, J, X.data(), border.data(), cls.data()), "ordinal class");
    double perf = 0;
    {
      std::vector<double> tv(static_cast<std::size_t>(5) * n);
      std::vector<int> ib(static_cast<std::size_t>(5) * n, 0), vc(n);
      for (std::size_t k = 0; k < tv.size(); ++k) tv[k] = X[k % X.size()];
      T.ok(sc_rf_ordinal_vote(5, n, J, tv.data(), nullptr, 0, border.data(), vc.data()), "ordinal vote");
      T.ok(sc_rf_ordinal_vote(5, n, J, tv.data(), ib.data(), 1, border.data(), vc.data()), "ordinal vote oob");
      T.bad(sc_rf_ordinal_vote(5, n, J, tv.data(), nullptr, 1, border.data(), vc.data()));
      T.bad(sc_rf_ordinal_vote(0, n, J, tv.data(), nullptr, 0, border.data(), vc.data()));
    }
    T.ok(sc_rf_ordinal_performance(n, J, obs.data(), cls.data(), pw.data(), &perf), "performance");
  }
  const int K = 5;
  std::vector<double> S(n * K), Q(n * K), q0(n, 0.5), W(n), e(n, 0.5), mm(n, 0.4), tm(n), num(n), den(n), tau(n, 0.1), gam(n);
  std::vector<int> ev(n);
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < K; ++k) S[i * K + k] = std::exp(-0.3 * (k + 1) * U() - 0.1 * k);
    W[i] = U() < 0.5; tm[i] = Ys[i * 2]; ev[i] = static_cast<int>(Ys[i * 2 + 1]);
  }
  for (int target : {0, 1}) {
    T.ok(sc_rf_survival_q(n, K, grid.data(), S.data(), 1.5, target, Q.data()), "Q");
    T.ok(sc_rf_causal_survival(n, K, grid.data(), S.data(), Q.data(), q0.data(), W.data(), e.data(), mm.data(), tm.data(), ev.data(), 1.5,
                               target, num.data(), den.data()),
         "causal survival");
  }
  double est = 0, se = 0;
  T.ok(sc_rf_average_effect(n, tau.data(), num.data(), den.data(), e.data(), cluster.data(), nullptr, &est, &se, gam.data()), "average effect");
  std::vector<double> Xbad = X;
  Xbad[2] = 7;
  T.bad(grow(f, 0, 0, n, p, 2, Xbad, xtype, Ys, ys, nullptr, nullptr, options(2, 5, 0, 1), ntree, 1));
  T.bad(grow(f, 0, 13, n, p, 2, X, xtype, Ys, ys, nullptr, nullptr, options(2, 5, 0, 1), ntree, 1));
  T.bad(grow(f, 2, 0, n, p, 2, X, xtype, Yr, yr, nullptr, nullptr, options(2, 5, 0, 1), ntree, 1));
  T.bad(grow(f, 0, 0, n, p, 2, X, xtype, Ys, ys, nullptr, nullptr, options(0, 5, 0, 1), ntree, 1));
  T.bad(grow(f, 1, 6, n, p, 2, X, xtype, Yc, yc, nullptr, nullptr, options(2, 5, 0, 1, 1), ntree, 1));
  e[0] = 1.0;
  T.bad(sc_rf_average_effect(n, tau.data(), num.data(), den.data(), e.data(), nullptr, nullptr, &est, &se, nullptr));
  T.bad(sc_rf_sidify(n, p, Xna.data(), xtype.data(), 1.0, mainv.data(), inter.data(), itype.data(), dummy.data()));
  T.bad(sc_rf_ordinal_sets(1, 5, 5, 1ULL, mainv.data(), inter.data()));
}

#undef RF_ARGS
}  // namespace rfcheck
