// Memory and undefined-behaviour checks of the whole C API of survcore (every sc_* entry point),
// on random data of many sizes with ties, zero times, one covariate column or none, and invalid
// input. Run under AddressSanitizer + UBSan and under valgrind. Output buffers are sized as the
// R wrappers size them.
#include "survcore/survcore.h"
#include "memcheck_forest.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

using V = std::vector<double>;
using I = std::vector<int>;
static std::mt19937_64 rng(11);
static double U() { return std::uniform_real_distribution<double>(0, 1)(rng); }
static double N() { return std::normal_distribution<double>(0, 1)(rng); }
static int calls = 0, nonzero = 0;
static void tally(int rc) { ++calls; nonzero += rc != 0; }

struct Data { int n, p, K; V time, entry, X; I status, cause, group, strata, cluster; };

static Data make(int n, int p, int K, bool ties) {
  Data d; d.n = n; d.p = p; d.K = K;
  d.time.resize(n); d.entry.resize(n); d.X.resize(static_cast<size_t>(n) * (p ? p : 1)); d.status.resize(n); d.cause.resize(n);
  d.group.resize(n); d.strata.resize(n); d.cluster.resize(n);
  for (int i = 0; i < n; ++i) {
    double lp = 0;
    for (int j = 0; j < p; ++j) { const double x = j == 0 ? (U() < 0.5) : N(); d.X[static_cast<size_t>(i) * p + j] = x; lp += 0.3 * x; }
    double best = 1e300; int cb = 0;
    for (int k = 1; k <= K; ++k) { const double e = -std::log(U()) / (0.3 * k * std::exp(lp)); if (e < best) { best = e; cb = k; } }
    const double c = 4.0 * U();
    double t = std::fmin(best, c) + 1e-3;
    if (ties) t = std::ceil(t * 5) / 5;
    d.time[i] = t; d.cause[i] = best < c ? cb : 0; d.status[i] = d.cause[i] > 0;
    d.entry[i] = U() < 0.3 ? 0.5 * t * U() : 0.0;
    d.group[i] = i % 3; d.strata[i] = i % 2; d.cluster[i] = i / 4;
  }
  for (int k = 0; k <= K && k < n; ++k) { d.cause[k] = k; d.status[k] = k > 0; }   // every cause present
  return d;
}

#ifndef REPS
#define REPS 36
#endif

// Without arguments: the repetitions 0, ..., REPS - 1 and the fixed part (invalid input, random forests). With the argument k
// only repetition k, with the argument "fixed" only the fixed part, so that they can run as separate processes. Every
// repetition has its own seed: its data do not depend on which others are run. Exit status 1: an invalid input was accepted.
int main(int argc, char** argv) {
  sc_fit_info info;
  const bool fixed = argc > 1 && std::string(argv[1]) == "fixed", one = argc > 1 && !fixed;
  const int first = one ? std::atoi(argv[1]) : 0, last = fixed ? 0 : (one ? first + 1 : REPS);
  for (int rep = first; rep < last; ++rep) {
    rng.seed(11 + rep);
    const int n = 30 + (rep * 37) % 260, p = rep % 3, K = 1 + rep % 3;
    Data d = make(n, p, K, rep % 4 == 0);
    const double* X = p ? d.X.data() : nullptr;
    const int pp = p ? p : 1;
    // ---- non-parametric
    { V ot(n), nr(n), ne(n), s(n), se(n); int m = 0;
      tally(sc_kaplan_meier(n, d.time.data(), d.status.data(), nullptr, ot.data(), nr.data(), ne.data(), s.data(), se.data(), &m));
      V w(n, 1.5); tally(sc_kaplan_meier(n, d.time.data(), d.status.data(), w.data(), ot.data(), nr.data(), ne.data(), s.data(), se.data(), &m));
      V ch(n); tally(sc_nelson_aalen(n, d.time.data(), d.status.data(), nullptr, ot.data(), ch.data(), se.data(), &m));
      double mean, sem; tally(sc_rmst(n, d.time.data(), d.status.data(), 2.0, &mean, &sem));
      V sv(n), cf(static_cast<size_t>(n) * K), cse(static_cast<size_t>(n) * K);
      tally(sc_aalen_johansen(n, d.time.data(), d.cause.data(), K, ot.data(), sv.data(), cf.data(), cse.data(), &m));
      { V en(n); for (int i = 0; i < n; ++i) en[i] = d.time[i] * 0.3;
        for (int vt = 0; vt <= 2; ++vt) { tally(sc_aalen_johansen_ext(n, nullptr, d.time.data(), d.cause.data(), K, vt, ot.data(), sv.data(), cf.data(), cse.data(), &m));
          tally(sc_aalen_johansen_ext(n, en.data(), d.time.data(), d.cause.data(), K, vt, ot.data(), sv.data(), cf.data(), cse.data(), &m));
          { const double taus[3] = {0.5, 2.0, 1e9}; double rm[3], rs[3], rc9[9]; double wst, wp;
            tally(sc_rmtl(n, nullptr, d.time.data(), d.cause.data(), K, 1, vt, 3, taus, rm, rs, rc9));
            tally(sc_rmtl(n, en.data(), d.time.data(), d.cause.data(), K, K, vt, 3, taus, rm, rs, nullptr));
            { double e2[2] = {0.3, -0.2}, c2[4] = {1.0, 0.2, 0.2, 2.0}; tally(sc_wald_quadratic(2, e2, c2, &wst, &wp)); }
            { double cr2[4] = {1.0, 0.5, 0.5, 1.0}, crit, pv; tally(sc_mvn_maxabs(2, cr2, 200, 7, 0.95, 1.5, &crit, &pv)); tally(sc_mvn_maxabs(2, cr2, 200, 7, 0.95, NAN, &crit, &pv));
              double cs1[4] = {1.0, 1.0, 1.0, 1.0}; tally(sc_mvn_maxabs(2, cs1, 200, 7, 0.95, 1.0, &crit, &pv)); } } } }
      double st, pv; int df; V obs(3), ex(3), var(9);
      tally(sc_logrank(n, d.time.data(), d.status.data(), d.group.data(), 3, nullptr, 0.0, &st, &df, &pv, obs.data(), ex.data(), var.data()));
      tally(sc_logrank(n, d.time.data(), d.status.data(), d.group.data(), 3, d.strata.data(), 1.0, &st, &df, &pv, obs.data(), ex.data(), var.data()));
      { V tneg(d.time); tneg[0] = -1.0;  // a negative time is refused by both tests
        tally(sc_logrank(n, tneg.data(), d.status.data(), d.group.data(), 3, nullptr, 0.0, &st, &df, &pv, obs.data(), ex.data(), var.data()));
        V sc0(3); tally(sc_gray_test(n, tneg.data(), d.cause.data(), d.group.data(), 3, nullptr, 1, 0.0, &st, &df, &pv, sc0.data(), var.data())); }
      V sc(3);
      tally(sc_gray_test(n, d.time.data(), d.cause.data(), d.group.data(), 3, nullptr, 1, 0.0, &st, &df, &pv, sc.data(), var.data()));
      tally(sc_gray_test(n, d.time.data(), d.cause.data(), d.group.data(), 3, d.strata.data(), 1, 0.5, &st, &df, &pv, sc.data(), var.data()));
      { // area-between-curves test: two groups, cause 1, with and without entry, every multiplier, default interval
        I g2(n); for (int i = 0; i < n; ++i) g2[i] = d.group[i] % 2;
        V en(n); for (int i = 0; i < n; ++i) en[i] = d.time[i] * 0.3;
        V boot(20), rg(2); double ast, apv;
        for (int mu = 0; mu <= 2; ++mu) {
          tally(sc_area_test(n, nullptr, d.time.data(), d.cause.data(), g2.data(), 1, NAN, NAN, 20, mu, 7, &ast, &apv, boot.data(), rg.data()));
          tally(sc_area_test(n, en.data(), d.time.data(), d.cause.data(), g2.data(), 1, NAN, NAN, 20, mu, 7, &ast, &apv, boot.data(), rg.data()));
        }
        tally(sc_area_test(n, nullptr, d.time.data(), d.cause.data(), g2.data(), 1, 0.0, 0.0001, 0, 0, 7, &ast, &apv, nullptr, rg.data()));
        { V bt(n), bF(n), bs2(n), blo(n), bup(n), bsup(30), brg(2); int bm; double bq;
          for (int ty = 0; ty < 2; ++ty) for (int mu = 0; mu <= 2; ++mu) {
            tally(sc_aj_band(n, nullptr, d.time.data(), d.cause.data(), 1, ty, 0.05, 0.01, 0.99, NAN, NAN, 30, mu, 7, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()));
            tally(sc_aj_band(n, en.data(), d.time.data(), d.cause.data(), 1, ty, 0.05, 0.01, 0.99, NAN, NAN, 30, mu, 7, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()));
          }
          tally(sc_aj_band(n, nullptr, d.time.data(), d.cause.data(), 1, 1, 0.05, 0.01, 0.99, NAN, NAN, 0, 0, 7, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), nullptr)); }
        { V dt(n), dd(n), dl(n), du(n), dsup(30), drg(2); int dm; double dq, dst, dpv; std::vector<int> gg(n); for (int i = 0; i < n; ++i) gg[i] = i % 2;
          for (int mu = 0; mu <= 2; ++mu) {
            tally(sc_aj_diff_band(n, nullptr, d.time.data(), d.cause.data(), gg.data(), 1, NAN, NAN, 0.05, 30, mu, 7, &dm, dt.data(), dd.data(), dl.data(), du.data(), &dst, &dpv, &dq, drg.data(), dsup.data()));
            tally(sc_aj_diff_band(n, en.data(), d.time.data(), d.cause.data(), gg.data(), 1, NAN, NAN, 0.05, 30, mu, 7, &dm, dt.data(), dd.data(), dl.data(), du.data(), &dst, &dpv, &dq, drg.data(), dsup.data()));
          }
          tally(sc_aj_diff_band(n, nullptr, d.time.data(), d.cause.data(), gg.data(), 1, NAN, NAN, 0.05, 0, 0, 7, &dm, dt.data(), dd.data(), dl.data(), du.data(), &dst, &dpv, &dq, drg.data(), nullptr)); }
      }
      (void)sc_chisq_upper(3.2, 2.0);
    }
    // ---- Cox and Fine-Gray
    if (p) {
      V b(p, 0.0), v(static_cast<size_t>(p) * p), g(p), H(static_cast<size_t>(p) * p), ot(n), ch(n);
      int m = 0; double ll;
      for (int ties = 0; ties < 2; ++ties) {
        std::fill(b.begin(), b.end(), 0.0);
        tally(sc_coxph(n, p, d.time.data(), d.status.data(), X, nullptr, ties, 50, 1e-9, b.data(), v.data(), &info));
        tally(sc_coxph_eval(n, p, d.time.data(), d.status.data(), X, nullptr, ties, b.data(), &ll, g.data(), H.data()));
        tally(sc_coxph_baseline(n, p, d.time.data(), d.status.data(), X, nullptr, ties, b.data(), nullptr, ot.data(), ch.data(), &m));
        V b2(p, 0.0); I os(n);
        tally(sc_coxph_ext(n, p, d.entry.data(), d.time.data(), d.status.data(), d.strata.data(), X, nullptr, nullptr, ties, 50, 1e-9, b2.data(), v.data(), &info));
        tally(sc_coxph_ext_baseline(n, p, d.entry.data(), d.time.data(), d.status.data(), d.strata.data(), X, nullptr, nullptr, ties, b2.data(), nullptr,
                                    ot.data(), ch.data(), os.data(), &m));
        V mart(n), xbar(static_cast<size_t>(n) * p), Us(static_cast<size_t>(n) * p);
        tally(sc_coxph_resid(n, p, d.entry.data(), d.time.data(), d.status.data(), d.strata.data(), X, nullptr, nullptr, ties, b2.data(), mart.data(), xbar.data()));
        tally(sc_coxph_score(n, p, nullptr, d.time.data(), d.status.data(), nullptr, X, nullptr, nullptr, ties, b2.data(), Us.data()));
        // with an offset (ADR-011): same calls, a finite offset vector
        V off(n); for (int i = 0; i < n; ++i) off[i] = 0.3 * std::sin(1.0 + i);
        V b3(p, 0.0);
        tally(sc_coxph_ext(n, p, d.entry.data(), d.time.data(), d.status.data(), d.strata.data(), X, nullptr, off.data(), ties, 50, 1e-9, b3.data(), v.data(), &info));
        tally(sc_coxph_ext_baseline(n, p, d.entry.data(), d.time.data(), d.status.data(), d.strata.data(), X, nullptr, off.data(), ties, b3.data(), nullptr,
                                    ot.data(), ch.data(), os.data(), &m));
        tally(sc_coxph_resid(n, p, d.entry.data(), d.time.data(), d.status.data(), d.strata.data(), X, nullptr, off.data(), ties, b3.data(), mart.data(), xbar.data()));
        tally(sc_coxph_score(n, p, nullptr, d.time.data(), d.status.data(), nullptr, X, nullptr, off.data(), ties, b3.data(), Us.data()));
      }
      tally(sc_coxph_baseline(n, p, d.time.data(), d.status.data(), X, nullptr, 1, b.data(), nullptr, ot.data(), ch.data(), &m));
      // effects that change with time: a smooth function (one group per event time), two steps (two groups, rows that start or end inside a group) and
      // both, with and without strata, entry, weights and offset, on 1 and 3 threads
      V et; for (int i = 0; i < n; ++i) if (d.status[i] != 0) et.push_back(d.time[i]);
      std::sort(et.begin(), et.end()); et.erase(std::unique(et.begin(), et.end()), et.end());
      if (const int mt = static_cast<int>(et.size())) {
        V Bt(static_cast<size_t>(mt) * 3), tvll(4), wt(n), of(n); I tvok(4), st = {0, 0, 1, 2, 4}, src = {0, p - 1, 0, p - 1}, bc = {0, 1, 0, 2};
        for (int j = 0; j < mt; ++j) { Bt[3 * j] = std::log(et[j] + 1.0); Bt[3 * j + 1] = j > mt / 2; Bt[3 * j + 2] = j > mt / 3; }
        for (int i = 0; i < n; ++i) { wt[i] = i % 5 == 0 ? 0.0 : 0.5 + i % 3; of[i] = 0.2 * std::sin(1.0 + i); }
        V tb(4 * p + 4), tvv(4 * static_cast<size_t>((p + 2) * (p + 2))), tU(static_cast<size_t>(n) * (p + 2)), tt(n), th_(n); I ts(n); int tm = 0;
        for (int k = 0; k < 4; ++k) {
          const double *en = k & 1 ? d.entry.data() : nullptr, *ww = k & 2 ? wt.data() : nullptr, *oo = k & 2 ? of.data() : nullptr;
          const int* ss = k == 1 || k == 2 ? d.strata.data() : nullptr;
          tally(sc_coxph_tv_batch(n, p, en, d.time.data(), d.status.data(), ss, X, ww, oo, k % 2, 50, 1e-9, mt, et.data(), 3, Bt.data(), 4, st.data(),
                                  src.data(), bc.data(), 1 + 2 * (k / 2), tvll.data(), tvok.data(), k ? tb.data() : nullptr, k ? tvv.data() : nullptr));
          V b0(p + 2, 0.1);
          for (int u = 0; u < 2; ++u) {
            tally(sc_coxph_tv_score(n, p, en, d.time.data(), d.status.data(), ss, X, ww, oo, u, mt, et.data(), 3, Bt.data(), 2, src.data() + 2 * u,
                                    bc.data() + u, b0.data(), tU.data()));
            tally(sc_coxph_tv_baseline(n, p, en, d.time.data(), d.status.data(), ss, X, ww, oo, u, mt, et.data(), 3, Bt.data(), 2, src.data() + 2 * u,
                                       bc.data() + u, b0.data(), tt.data(), th_.data(), ts.data(), &tm));
          }
        }
      }
      V lp(5, 0.2), out(static_cast<size_t>(5) * m);
      tally(sc_predict_from_cumhaz(m, ch.data(), 5, lp.data(), 0, out.data()));
      tally(sc_predict_from_cumhaz(m, ch.data(), 5, lp.data(), 1, out.data()));
      V bf(p, 0.0), vm(static_cast<size_t>(p) * p), vr(static_cast<size_t>(p) * p);
      tally(sc_finegray(n, p, d.time.data(), d.cause.data(), X, 1, 50, 1e-9, bf.data(), vm.data(), vr.data(), &info));
      tally(sc_finegray_eval(n, p, d.time.data(), d.cause.data(), X, 1, bf.data(), &ll, g.data(), H.data()));
      tally(sc_finegray_baseline(n, p, d.time.data(), d.cause.data(), X, 1, bf.data(), nullptr, ot.data(), ch.data(), &m));
      if (p > 0) {   // score test of proportional subdistribution hazards, every transform, one term per column and one for all
        V cc(p), pc(p), ct(p), dt(p), pt(p), tg(n), gg(n), rs(static_cast<size_t>(n) * p); double cg, pg; I nd1(1), rw(n), to(p), to1(p, 0);
        for (int a = 0; a < p; ++a) to[a] = a;
        V wt(n), off(n), Zc(X, X + static_cast<size_t>(n) * p);
        for (int i = 0; i < n; ++i) { wt[i] = 0.5 + (i % 3); off[i] = 0.2 * std::cos(1.0 + i); }
        const int ncl = d.cluster[n - 1] + 1;
        auto psh = [&](const double* en, const double* w, const double* o, const int* st, const int* grp, int cm, const int* clu, int tr,
                       const int* tt, int nt, int cause) {
          return sc_fg_psh_test(n, p, en, d.time.data(), d.cause.data(), cause, X, w, o, st, grp, cm, cm ? p : 0, cm ? Zc.data() : nullptr,
                                0, nullptr, 0, clu, clu ? ncl : 0, 50, 1e-9, bf.data(), tr, tt, nt, cc.data(), pc.data(), ct.data(),
                                dt.data(), pt.data(), &cg, &pg, nd1.data(), rw.data(), tg.data(), gg.data(), rs.data());
        };
        for (int tr = 0; tr < 4; ++tr) {
          tally(psh(nullptr, nullptr, nullptr, nullptr, nullptr, 0, nullptr, tr, to.data(), p, 1));
          tally(psh(nullptr, nullptr, nullptr, nullptr, nullptr, 0, nullptr, tr, to1.data(), 1, 2));
          // every modifier (ADR-025): Kaplan-Meier weights without and with entry, the censoring model without and with entry
          tally(psh(nullptr, wt.data(), off.data(), d.strata.data(), d.group.data(), 0, d.cluster.data(), tr, to.data(), p, 1));
          tally(psh(d.entry.data(), wt.data(), off.data(), d.strata.data(), d.group.data(), 0, d.cluster.data(), tr, to.data(), p, 1));
          tally(psh(nullptr, wt.data(), off.data(), d.strata.data(), d.group.data(), 1, d.cluster.data(), tr, to.data(), p, 1));
          tally(psh(d.entry.data(), wt.data(), off.data(), nullptr, nullptr, 1, d.cluster.data(), tr, to.data(), p, 1));
        }
      }
      V betas(static_cast<size_t>(K) * p, 0.1); const int nn = 3;
      V cif(static_cast<size_t>(nn) * n * K);
      for (int pl = 0; pl < 2; ++pl)
        tally(sc_csc_cif(n, p, d.time.data(), d.cause.data(), X, nullptr, nullptr, K, betas.data(), pl, nn, X, nullptr, nullptr, pl, 0, nullptr, ot.data(), cif.data(), &m, nullptr));
      { // curves at requested times: unsorted, before the first event, beyond the last, repeated
        V tq = {2.0, 0.0, 0.5, 0.5, 1e9, -1.0}; V at(static_cast<size_t>(nn) * tq.size() * K);
        for (int pl = 0; pl < 2; ++pl)
          tally(sc_csc_cif(n, p, d.time.data(), d.cause.data(), X, nullptr, nullptr, K, betas.data(), pl, nn, X, nullptr, nullptr, pl,
                           static_cast<int>(tq.size()), tq.data(), ot.data(), at.data(), &m, nullptr));
      }
      { // shared + per-cause offsets (ADR-011), and every combination of null / given
        V os(n), oc(static_cast<size_t>(K) * n), osn(nn), ocn(static_cast<size_t>(K) * nn);
        for (int i = 0; i < n; ++i) os[i] = 0.2 * std::sin(i);
        for (size_t i = 0; i < oc.size(); ++i) oc[i] = 0.1 * std::cos(0.5 * i);
        for (int i = 0; i < nn; ++i) osn[i] = 0.1 * i;
        for (size_t i = 0; i < ocn.size(); ++i) ocn[i] = -0.05 * i;
        for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) for (int c = 0; c < 2; ++c) for (int e2 = 0; e2 < 2; ++e2)
          tally(sc_csc_cif(n, p, d.time.data(), d.cause.data(), X, a ? os.data() : nullptr, b ? oc.data() : nullptr, K, betas.data(), 1, nn, X,
                           c ? osn.data() : nullptr, e2 ? ocn.data() : nullptr, 0, 0, nullptr, ot.data(), cif.data(), &m, nullptr));
        V tmo = {0.5, 1.0, 2.0}; V e(nn * 3), s(nn * 3), lo(nn * 3), hi(nn * 3); int ok = 0;
        tally(sc_cif_bootstrap(1, n, p, d.time.data(), d.cause.data(), X, os.data(), oc.data(), K, 1, 1, 1, 1, nn, X, osn.data(), ocn.data(), 0, 3,
                               tmo.data(), 4, 7, 0.95, e.data(), s.data(), lo.data(), hi.data(), &ok));
        // offsets alone: p = 0
        tally(sc_cif_bootstrap(1, n, 0, d.time.data(), d.cause.data(), X, os.data(), oc.data(), K, 1, 1, 1, 1, nn, X, osn.data(), ocn.data(), 0, 3,
                               tmo.data(), 4, 7, 0.95, e.data(), s.data(), lo.data(), hi.data(), &ok));
        { V b0(1), v0(1); sc_fit_info i0; int nk = 0;
          tally(sc_coxph_ext(n, 0, nullptr, d.time.data(), d.status.data(), nullptr, X, nullptr, os.data(), 1, 50, 1e-9, b0.data(), v0.data(), &i0));
          tally(sc_cov_complete(5, 0, nullptr, nullptr, &nk)); }
      }
      V tm = {0.5, 1.0, 2.0};
      for (int model = 0; model < 2; ++model)
        for (int avg = 0; avg < 2; ++avg) {
          const int cells = avg ? 3 : nn * 3; V e(cells), s(cells), lo(cells), hi(cells); int ok = 0;
          tally(sc_cif_bootstrap(model, n, p, d.time.data(), d.cause.data(), X, nullptr, nullptr, K, 1, 1, 1, 1, nn, X, nullptr, nullptr, avg, 3, tm.data(), 5, 7, 0.95,
                                 e.data(), s.data(), lo.data(), hi.data(), &ok));
        }
    }
    // ---- prediction metrics
    { V pred(n); for (int i = 0; i < n; ++i) pred[i] = U();
      double br, bn, ipa, auc, err; int m = 0; V mp(10), ob(10), sz(10);
      tally(sc_brier(n, d.time.data(), d.cause.data(), 1, pred.data(), 1.0, &br, &bn, &ipa));
      tally(sc_auc(n, d.time.data(), d.cause.data(), 1, pred.data(), 1.0, &auc));
      tally(sc_calibration(n, d.time.data(), d.cause.data(), 1, pred.data(), 1.0, 10, mp.data(), ob.data(), sz.data(), &err, &m, nullptr));
      I fold(n); tally(sc_cv_folds(n, 5, 3, fold.data()));
    }
    // ---- direct CIF models (joint, interval-censored, weighted, constrained)
    for (int base = 0; base < 8; ++base) {
      I af(K, rep % 2), bs(K, base), nk(K, 0); V av(K, rep % 2 ? 0.5 : 0.0), kn;
      if (base == 7) for (int k = 1; k <= K; ++k) { V kk(4); int m = 0; if (sc_directcif_default_knots(n, d.time.data(), d.cause.data(), k, 3, kk.data(), &m)) goto next_base; nk[k - 1] = m; kn.insert(kn.end(), kk.begin(), kk.begin() + m); }
      {
        const int P = sc_directcif_nparam(p, K, af.data(), bs.data(), nk.data());
        V th(P), var(static_cast<size_t>(P) * P), dg(5), g(P), H(static_cast<size_t>(P) * P); double ll;
        const double* knp = kn.empty() ? nullptr : kn.data();
        tally(sc_directcif_fit(n, p, K, d.time.data(), d.cause.data(), X, af.data(), av.data(), bs.data(), nk.data(), knp, rep % 3 == 0, nullptr, 100, 1e-8,
                               th.data(), var.data(), &info, dg.data()));
        tally(sc_directcif_eval(n, p, K, d.time.data(), d.cause.data(), X, af.data(), av.data(), bs.data(), nk.data(), knp, th.data(), &ll, g.data(), H.data()));
        V tm = {0.0, 0.7, 2.0, INFINITY}; const int nn = 4; V out(nn * 4), se(nn * 4), om(4), sm(4);
        for (int k = 1; k <= K; ++k) {
          tally(sc_directcif_predict(p, K, af.data(), av.data(), bs.data(), nk.data(), knp, th.data(), var.data(), k, nn, X, 4, tm.data(), out.data(), se.data()));
          tally(sc_directcif_predict_mean(p, K, af.data(), av.data(), bs.data(), nk.data(), knp, th.data(), var.data(), k, nn, X, 4, tm.data(), om.data(), sm.data()));
        }
        // interval-censored version: every event in (0.8 t, t]
        V t1(n), t2(n);
        for (int i = 0; i < n; ++i) { t1[i] = d.cause[i] ? 0.8 * d.time[i] : d.time[i]; t2[i] = d.time[i]; if (i % 7 == 0) t1[i] = t2[i]; }
        tally(sc_directcif_fit_ic(n, p, K, t1.data(), t2.data(), d.cause.data(), X, af.data(), av.data(), bs.data(), nk.data(), knp, 0, th.data(), 50, 1e-8,
                                  th.data(), var.data(), &info, dg.data()));
        tally(sc_directcif_eval_ic(n, p, K, t1.data(), t2.data(), d.cause.data(), X, af.data(), av.data(), bs.data(), nk.data(), knp, th.data(), &ll, g.data(), H.data()));
        // sc_directcif_fit2 (joint): entry, weights, offsets per cause, V on the first baseline parameter of every cause,
        // clusters, all outputs; then with interval data and entry; sc_directcif_predict2 for single rows and the mean
        {
          int rows = 0; for (int k = 0; k < K; ++k) rows += sc_directcif_nparam(0, 1, &af[k], &bs[k], &nk[k]) - (af[k] ? 1 : 0);
          I vu(rows, 0); { int r = 0; for (int k = 0; k < K; ++k) { vu[r] = 1; r += sc_directcif_nparam(0, 1, &af[k], &bs[k], &nk[k]) - (af[k] ? 1 : 0); } }
          const int P2 = sc_directcif_nparam2(p, K, af.data(), bs.data(), nk.data(), 1, vu.data());
          V Vs(n), wt(n), of(static_cast<size_t>(n) * K);
          for (int i = 0; i < n; ++i) { Vs[i] = d.strata[i]; wt[i] = 0.5 + (i % 3); for (int k = 0; k < K; ++k) of[static_cast<size_t>(i) * K + k] = 0.1 * k * (i % 2); }
          const int C = d.cluster[n - 1] + 1;
          V t2v(P2), vm2(static_cast<size_t>(P2) * P2), vr2(vm2), va2(vm2), inf2(static_cast<size_t>(C) * P2);
          tally(sc_directcif_fit2(n, p, K, 0, 0, d.entry.data(), d.time.data(), nullptr, d.cause.data(), X, wt.data(), of.data(), 1, Vs.data(), vu.data(),
                                  af.data(), av.data(), bs.data(), nk.data(), knp, 0, nullptr, 0, 0, nullptr, 0, nullptr, 0, 0, d.cluster.data(), C,
                                  nullptr, 60, 1e-8, t2v.data(), vm2.data(), vr2.data(), va2.data(), inf2.data(), nullptr, nullptr, nullptr, nullptr, &info, dg.data(), 2));
          tally(sc_directcif_fit2(n, p, K, 0, 0, d.entry.data(), t1.data(), t2.data(), d.cause.data(), X, wt.data(), nullptr, 0, nullptr, nullptr,
                                  af.data(), av.data(), bs.data(), nk.data(), knp, 0, nullptr, 0, 0, nullptr, 0, nullptr, 0, 0, nullptr, 0,
                                  nullptr, 40, 1e-8, th.data(), var.data(), vr2.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info, nullptr, 2));
          V of4(static_cast<size_t>(nn) * K, 0.2), V4(nn, 1.0);
          for (int k = 1; k <= K; ++k)
            for (int avg = 0; avg <= 1; ++avg)
              tally(sc_directcif_predict2(p, K, af.data(), av.data(), bs.data(), nk.data(), knp, 1, vu.data(), t2v.data(), vm2.data(), k, nn, X,
                                          of4.data(), V4.data(), 4, tm.data(), avg, out.data(), se.data()));
          // sc_directcif_rmtl2: the same rows, horizons unsorted with a zero (out n_new x 4 or 4)
          { V tr = {1.5, 0.0, 0.7, 3.0};
            for (int k = 1; k <= K; ++k)
              for (int avg = 0; avg <= 1; ++avg) {
                tally(sc_directcif_rmtl2(p, K, af.data(), av.data(), bs.data(), nk.data(), knp, 1, vu.data(), t2v.data(), vm2.data(), k, nn, X,
                                         of4.data(), V4.data(), 4, tr.data(), avg, out.data(), se.data()));
                tally(sc_directcif_rmtl2(p, K, af.data(), av.data(), bs.data(), nk.data(), knp, 1, vu.data(), t2v.data(), nullptr, k, nn, X,
                                         nullptr, V4.data(), 4, tr.data(), avg, out.data(), nullptr));
              } }
          // sc_wald_subset and sc_directcif_score_test at the fitted values: one and two tested parameters, model-based and robust,
          // with and without clusters
          { const int i1[1] = {0}, i2[2] = {0, P2 - 1}; double z0[2] = {0.0, 0.0}, wst = 0.0, wpv = 0.0, sll = 0.0;
            tally(sc_wald_subset(P2, t2v.data(), vm2.data(), 1, i1, z0, &wst, &wpv));
            tally(sc_wald_subset(P2, t2v.data(), vr2.data(), 2, i2, z0, &wst, &wpv));
            for (int rob = 0; rob <= 1; ++rob) {
              tally(sc_directcif_score_test(n, p, K, d.entry.data(), d.time.data(), nullptr, d.cause.data(), X, wt.data(), of.data(), 1, Vs.data(),
                                            vu.data(), af.data(), av.data(), bs.data(), nk.data(), knp, t2v.data(), 1, i1, rob, nullptr, 0, &sll,
                                            &wst, &wpv));
              tally(sc_directcif_score_test(n, p, K, d.entry.data(), d.time.data(), nullptr, d.cause.data(), X, wt.data(), of.data(), 1, Vs.data(),
                                            vu.data(), af.data(), av.data(), bs.data(), nk.data(), knp, t2v.data(), 2, i2, rob, d.cluster.data(), C,
                                            nullptr, &wst, &wpv));
            } }
          // sc_directcif_cumres_time at the fitted values: with and without clusters, the three multipliers
          for (int cl = 0; cl <= 1; ++cl) for (int mult = 0; mult <= 2; ++mult) {
            std::vector<int> grp(static_cast<size_t>(P2), 0); V gr(6), ob(static_cast<size_t>(6) * P2), sdv(P2), sp(P2), pvv(P2), spg(1), pvg(1), sims(static_cast<size_t>(2) * 6 * P2), var(static_cast<size_t>(6) * P2);
            int mm = 0;
            tally(sc_directcif_cumres_time(n, p, K, d.entry.data(), d.time.data(), d.cause.data(), X, wt.data(), of.data(), 1, Vs.data(),
                                           vu.data(), af.data(), av.data(), bs.data(), nk.data(), knp, t2v.data(), cl ? d.cluster.data() : nullptr,
                                           cl ? C : 0, 6, grp.data(), 1, 20, mult, 7ULL, 2, &mm, gr.data(), ob.data(), sdv.data(), sp.data(),
                                           pvv.data(), spg.data(), pvg.data(), sims.data(), var.data()));
          }
          // sc_directcif_cumres_resid at the fitted values: covariate and linear predictor, with and without the time axis, with and
          // without clusters, every cause, the three multipliers
          for (int kc = 1; kc <= K; ++kc) for (int xt = 0; xt <= 1; ++xt) for (int omni = 0; omni <= 1; ++omni) for (int cl = 0; cl <= 1; ++cl) {
            if (xt == 0 && p == 0) continue;
            V gt(8), gz(12), ob(static_cast<size_t>(8) * 12), sims(static_cast<size_t>(2) * 8 * 12), var(static_cast<size_t>(8) * 12); double sp1 = 0, pv1 = 0; int mt1 = 0, mz1 = 0;
            tally(sc_directcif_cumres_resid(n, p, K, d.entry.data(), d.time.data(), d.cause.data(), X, wt.data(), of.data(), 1, Vs.data(),
                                            vu.data(), af.data(), av.data(), bs.data(), nk.data(), knp, t2v.data(), cl ? d.cluster.data() : nullptr,
                                            cl ? C : 0, kc, xt, 0, omni, 7, 12, 20, (kc + cl + omni) % 3, 7ULL, 2, &mt1, &mz1, gt.data(), gz.data(),
                                            ob.data(), &sp1, &pv1, sims.data(), var.data()));
          }
        }
        // weighted, one cause
        const int nkb = base == 7 ? nk[0] : 0; const int P1 = sc_directcif_nparam(p, 1, af.data(), bs.data(), nk.data());
        V tw(P1), vr(static_cast<size_t>(P1) * P1), vmm(static_cast<size_t>(P1) * P1), vip(static_cast<size_t>(P1) * P1), gw(P1), Hw(static_cast<size_t>(P1) * P1); int ns = 0;
        for (int grid = 0; grid <= 10; grid += 10) {
          tally(sc_subdist_fit(n, p, d.time.data(), d.cause.data(), X, 1, af[0], av[0], base, nkb, knp, grid, nullptr, 100, 1e-8, tw.data(), vr.data(), vmm.data(), &info, &ns));
          tally(sc_subdist_eval(n, p, d.time.data(), d.cause.data(), X, 1, af[0], av[0], base, nkb, knp, grid, tw.data(), &ll, gw.data(), Hw.data()));
        }
        tally(sc_subdist_var_ipcw(n, p, d.time.data(), d.cause.data(), X, 1, af[0], av[0], base, nkb, knp, tw.data(), vmm.data(), vip.data()));
        // sc_directcif_fit2 weighted (ADR-028): entry with both entry weights, censoring groups, case weights, offset, V on the first
        // baseline parameter, clusters, grid, all outputs
        {
          const int nb1 = sc_directcif_nparam(0, 1, &af[0], &bs[0], &nk[0]) - (af[0] ? 1 : 0);
          I vu1(nb1, 0); vu1[0] = 1;
          const int Pw = sc_directcif_nparam2(p, 1, af.data(), bs.data(), nk.data(), 1, vu1.data());
          V Vs(n), wt(n), of1(n); I grp(n);
          for (int i = 0; i < n; ++i) { Vs[i] = d.strata[i]; wt[i] = 0.5 + (i % 3); of1[i] = 0.1 * (i % 2); grp[i] = i % 2; }
          const int C = d.cluster[n - 1] + 1;
          V tw2(Pw), vm2(static_cast<size_t>(Pw) * Pw), vr2(vm2), va2(vm2), inf2(static_cast<size_t>(C) * Pw);
          for (int ew = 0; ew <= 1; ++ew)
            for (int mods = 0; mods <= 1; ++mods) {
              tally(sc_directcif_fit2(n, p, 1, 1, 1, d.entry.data(), d.time.data(), nullptr, d.cause.data(), X, mods ? wt.data() : nullptr,
                                      mods ? of1.data() : nullptr, mods, mods ? Vs.data() : nullptr, mods ? vu1.data() : nullptr, af.data(), av.data(),
                                      bs.data(), nk.data(), knp, 0, mods ? grp.data() : nullptr, 0, 0, nullptr, 0, nullptr, ew, mods ? 10 : 0,
                                      d.cluster.data(), C, nullptr, 60, 1e-8, tw2.data(), vm2.data(), vr2.data(), va2.data(), inf2.data(), nullptr,
                                      nullptr, nullptr, nullptr, &info, dg.data(), 2));
            }
          tally(sc_directcif_fit2(n, p, 1, 1, 1, nullptr, d.time.data(), nullptr, d.cause.data(), X, nullptr, nullptr, 0, nullptr, nullptr,
                                  af.data(), av.data(), bs.data(), nk.data(), knp, 0, nullptr, 0, 0, nullptr, 0, nullptr, 0, 0, nullptr, 0, nullptr, 60, 1e-8,
                                  tw.data(), vmm.data(), vr.data(), vip.data(), nullptr, nullptr, nullptr, nullptr, nullptr, &info, nullptr, 2));
          // Cox models for censoring (with groups without entry) and, with entry, for the entry time; all outputs
          V Zc2(static_cast<size_t>(n) * 2), Zt(n), cb(2), cv(4), tb(1), tv(1);
          for (int i = 0; i < n; ++i) { Zc2[2 * i] = (i % 3 == 0) ? 1.0 : 0.0; Zc2[2 * i + 1] = std::sin(0.7 * i); Zt[i] = std::cos(0.3 * i); }
          for (int ent = 0; ent <= 1; ++ent)
            for (int mods = 0; mods <= 1; ++mods)
              tally(sc_directcif_fit2(n, p, 1, 1, 1, ent ? d.entry.data() : nullptr, d.time.data(), nullptr, d.cause.data(), X,
                                      mods ? wt.data() : nullptr, mods ? of1.data() : nullptr, mods, mods ? Vs.data() : nullptr,
                                      mods ? vu1.data() : nullptr, af.data(), av.data(), bs.data(), nk.data(), knp, 0,
                                      (mods && !ent) ? grp.data() : nullptr, 1, 2, Zc2.data(), ent, ent ? Zt.data() : nullptr, 0, mods ? 10 : 0,
                                      d.cluster.data(), C, nullptr, 60, 1e-8, tw2.data(), vm2.data(), vr2.data(), va2.data(), inf2.data(),
                                      cb.data(), cv.data(), tb.data(), tv.data(), &info, dg.data(), 2));
          // sc_directcif_cumres_time_w and sc_directcif_cumres_resid_w at the fitted values: Kaplan-Meier and Cox weights, with and
          // without entry, case weights, offset, groups, clusters, every type, the three multipliers
          for (int ent = 0; ent <= 1; ++ent)
            for (int mods = 0; mods <= 1; ++mods)
              for (int cox = 0; cox <= 1; ++cox) {
                if (cox && mods) continue;
                const int pc = cox ? 2 : 0, pt = (cox && ent) ? 1 : 0;
                const int* gp = (mods && !cox) ? grp.data() : nullptr;
                sc_fit_info inf_{};
                if (sc_directcif_fit2(n, p, 1, 1, 1, ent ? d.entry.data() : nullptr, d.time.data(), nullptr, d.cause.data(), X, mods ? wt.data() : nullptr,
                                      mods ? of1.data() : nullptr, mods, mods ? Vs.data() : nullptr, mods ? vu1.data() : nullptr, af.data(), av.data(),
                                      bs.data(), nk.data(), knp, 0, gp, cox, pc, cox ? Zc2.data() : nullptr, pt, pt ? Zt.data() : nullptr, 0, 0,
                                      d.cluster.data(), C, nullptr, 60, 1e-8, tw2.data(), vm2.data(), vr2.data(), va2.data(), inf2.data(),
                                      nullptr, nullptr, nullptr, nullptr, &inf_, dg.data(), 2) != 0) continue;
                for (int cl = 0; cl <= 1; ++cl)
                  for (int mult = 0; mult <= 2; ++mult) {
                    std::vector<int> g0(static_cast<size_t>(Pw), 0); int mm = 0;
                    V gr(8), ob(static_cast<size_t>(8) * Pw), sdv(Pw), sp(Pw), pvv(Pw), spg(1), pvg(1), sims(static_cast<size_t>(2) * 8 * Pw), var8(static_cast<size_t>(8) * Pw);
                    tally(sc_directcif_cumres_time_w(n, p, 1, 1, ent ? d.entry.data() : nullptr, d.time.data(), d.cause.data(), X, mods ? wt.data() : nullptr,
                                                     mods ? of1.data() : nullptr, mods, mods ? Vs.data() : nullptr, mods ? vu1.data() : nullptr, af.data(),
                                                     av.data(), bs.data(), nk.data(), knp, gp, cox, pc, cox ? Zc2.data() : nullptr, pt, pt ? Zt.data() : nullptr,
                                                     0, 100, 1e-9, tw2.data(), cl ? d.cluster.data() : nullptr, cl ? C : 0, 6, g0.data(), 1, 20, mult, 7ULL,
                                                     2, &mm, gr.data(), ob.data(), sdv.data(), sp.data(), pvv.data(), spg.data(), pvg.data(), sims.data(), var8.data()));
                    if (p == 0) continue;
                    for (int xt = 0; xt <= 1; ++xt) for (int omni = 0; omni <= 1; ++omni) {
                      V gt(8), gz(12), ob2(static_cast<size_t>(8) * 12), sims2(static_cast<size_t>(2) * 8 * 12), var2(static_cast<size_t>(8) * 12); double sp1 = 0, pv1 = 0; int mt1 = 0, mz1 = 0;
                      tally(sc_directcif_cumres_resid_w(n, p, 1, 1, ent ? d.entry.data() : nullptr, d.time.data(), d.cause.data(), X, mods ? wt.data() : nullptr,
                                                        mods ? of1.data() : nullptr, mods, mods ? Vs.data() : nullptr, mods ? vu1.data() : nullptr, af.data(),
                                                        av.data(), bs.data(), nk.data(), knp, gp, cox, pc, cox ? Zc2.data() : nullptr, pt, pt ? Zt.data() : nullptr,
                                                        0, 100, 1e-9, tw2.data(), cl ? d.cluster.data() : nullptr, cl ? C : 0, xt, 0, omni, 7, 12, 20, mult, 7ULL,
                                                        2, &mt1, &mz1, gt.data(), gz.data(), ob2.data(), &sp1, &pv1, sims2.data(), var2.data()));
                    }
                  }
              }
        }
        // constrained (needs a baseline with a plateau and two or more causes)
        if (K >= 2 && base != 2 && base != 7)
          for (int fam = 0; fam < 4; ++fam) {
            const int Pc = P1 + 2; V tc(Pc), vc(static_cast<size_t>(Pc) * Pc), gc(Pc), Hc(static_cast<size_t>(Pc) * Pc);
            I c2(d.cause); for (int& c : c2) if (c > 2) c = 2;
            tally(sc_constrained_fit(n, p, d.time.data(), c2.data(), X, af[0], av[0], base, fam, nullptr, 100, 1e-8, tc.data(), vc.data(), &info));
            tally(sc_constrained_eval(n, p, d.time.data(), c2.data(), X, af[0], av[0], base, fam, tc.data(), &ll, gc.data(), Hc.data()));
            for (int k = 1; k <= 2; ++k) {
              tally(sc_constrained_predict(p, af[0], av[0], base, fam, tc.data(), vc.data(), k, nn, X, 4, tm.data(), out.data(), se.data()));
              tally(sc_constrained_predict_mean(p, af[0], av[0], base, fam, tc.data(), vc.data(), k, nn, X, 4, tm.data(), om.data(), sm.data()));
              for (int a = 0; a < 2; ++a)
                tally(sc_constrained_rmtl(p, af[0], av[0], base, fam, tc.data(), vc.data(), k, a, nn, X, 4, tm.data(), a ? om.data() : out.data(), a ? sm.data() : se.data()));
            }
            I famK(K - 1, fam); const int PK = P1 + 2 * (K - 1) + (K - 2) * (1 + p);
            V tk(PK), vk(static_cast<size_t>(PK) * PK), gk(PK), Hk(static_cast<size_t>(PK) * PK);
            tally(sc_constrainedK_fit(n, p, d.time.data(), d.cause.data(), X, K, af[0], av[0], base, famK.data(), nullptr, 100, 1e-8, tk.data(), vk.data(), &info));
            tally(sc_constrainedK_eval(n, p, d.time.data(), d.cause.data(), X, K, af[0], av[0], base, famK.data(), tk.data(), &ll, gk.data(), Hk.data()));
            for (int k = 1; k <= K; ++k) for (int a = 0; a < 2; ++a)
              tally(sc_constrainedK_predict(p, K, af[0], av[0], base, famK.data(), tk.data(), vk.data(), k, a, nn, X, 4, tm.data(), a ? om.data() : out.data(), a ? sm.data() : se.data()));
            for (int k = 1; k <= K; ++k) for (int a = 0; a < 2; ++a)
              tally(sc_constrainedK_rmtl_cov(p, K, af[0], av[0], base, famK.data(), 0, nullptr, 0, nullptr, tk.data(), vk.data(), k, a, nn, X,
                                             nullptr, nullptr, 4, tm.data(), a ? om.data() : out.data(), a ? sm.data() : se.data()));
            // sc_constrainedK_fit2 (ADR-029): entry, weights, clusters, with and without covariates of the G_k
            if (fam % 2 == 0) {
              V en(n), wt(n), Wc(n);
              for (int i = 0; i < n; ++i) { en[i] = d.time[i] > 0.0 ? d.entry[i] : 0.0; wt[i] = 0.5 + (i % 3); Wc[i] = (i % 2) ? 1.0 : 0.0; }
              const int C = d.cluster[n - 1] + 1;
              for (int cv = 0; cv < 2; ++cv) {
                I wu(K - 1, cv);
                const int PK2 = PK + 2 * cv * (K - 1);
                V t2(PK2), vm2(static_cast<size_t>(PK2) * PK2), vr2(static_cast<size_t>(PK2) * PK2);
                tally(sc_constrainedK_fit2(n, p, en.data(), d.time.data(), d.cause.data(), X, K, wt.data(), af[0], av[0], base, famK.data(),
                                           cv, cv ? Wc.data() : nullptr, cv ? wu.data() : nullptr, cv, cv ? Wc.data() : nullptr, cv ? wu.data() : nullptr,
                                           d.cluster.data(), C, nullptr, 60, 1e-8, t2.data(), vm2.data(), vr2.data(), &info, 2));
                tally(sc_constrainedK_fit2(n, p, nullptr, d.time.data(), d.cause.data(), X, K, nullptr, af[0], av[0], base, famK.data(),
                                           cv, cv ? Wc.data() : nullptr, cv ? wu.data() : nullptr, cv, cv ? Wc.data() : nullptr, cv ? wu.data() : nullptr,
                                           nullptr, 0, nullptr, 60, 1e-8, t2.data(), vm2.data(), nullptr, &info, 2));
                V Wn(nn, 1.0);
                for (int k = 1; k <= K; ++k)
                  tally(sc_constrainedK_rmtl_cov(p, K, af[0], av[0], base, famK.data(), cv, cv ? wu.data() : nullptr, cv, cv ? wu.data() : nullptr,
                                                 t2.data(), vm2.data(), k, k % 2, nn, X, cv ? Wn.data() : nullptr, cv ? Wn.data() : nullptr, 4,
                                                 tm.data(), out.data(), se.data()));
              }
            }
          }
      }
      next_base:;
    }
    // ---- further measures: all measures of three risk vectors, concordance, net benefit, smooth calibration
    {
      const int M = 3; V tm = {0.4, 1.0, 2.5}; const int nt = 3;
      V rk(static_cast<size_t>(M) * nt * n);
      for (int m = 0; m < M; ++m) for (int j = 0; j < nt; ++j) for (int i = 0; i < n; ++i)
        rk[(static_cast<size_t>(m) * nt + j) * n + i] = m == 2 ? 0.3 : std::fmin(0.999, (j + 1) * 0.2 * U() + (m == 0 ? 0.1 * d.cause[i] : 0.0));
      V out(static_cast<size_t>(M) * nt * 23); I ref(nt);
      tally(sc_assess(n, d.time.data(), d.cause.data(), 1, nt, tm.data(), M, rk.data(), 10, 1.96, out.data(), ref.data(), nullptr, 7, nullptr, nullptr, 0, 0, nullptr, nullptr));
      tally(sc_assess(n, d.time.data(), d.cause.data(), 1, nt, tm.data(), M, rk.data(), 10, 1.96, out.data(), ref.data(), nullptr, 7, nullptr, nullptr, 1, 0, nullptr, nullptr));
      for (int mk : {1, 2, 4, 3, 5, 6, 12, 15, 20, 28, 31}) tally(sc_assess(n, d.time.data(), d.cause.data(), 1, nt, tm.data(), M, rk.data(), 10, 1.96, out.data(), ref.data(), nullptr, mk, nullptr, nullptr, 0, 0, nullptr, nullptr));
      { V oi(static_cast<size_t>(M) * 9); I rf(1);
        tally(sc_assess_integrated(n, d.time.data(), d.cause.data(), 1, nt, tm.data(), M, rk.data(), 1.96, oi.data(), rf.data(), nullptr, nullptr, nullptr, 0, 0, nullptr, nullptr)); }
      { V th(n + 1), se(n + 1), sp(n + 1); int mm = 0;
        for (int j = 0; j < nt; ++j) { V pr(n); for (int i = 0; i < n; ++i) pr[i] = rk[static_cast<size_t>(j) * n + i];
          tally(sc_roc(n, d.time.data(), d.cause.data(), 1, pr.data(), tm[j], nullptr, &mm, th.data(), se.data(), sp.data(), nullptr)); } }
      V sc(n), o6(8), dfb(n);
      for (int i = 0; i < n; ++i) sc[i] = std::round(4 * N()) / 4;
      for (int uno = 0; uno < 4; ++uno) {   // bit 2: controls censored at the case time left out
        tally(sc_concordance(n, d.time.data(), d.cause.data(), 1, sc.data(), 1e300, uno, 1.96, o6.data(), dfb.data(), nullptr, nullptr, nullptr));
        tally(sc_concordance(n, d.time.data(), d.cause.data(), 1, sc.data(), 1.0, uno, 1.96, o6.data(), nullptr, nullptr, nullptr, nullptr));
      }
      V thr = {0.0, 0.05, 0.2, 0.5, 0.9}, nb(5), nba(5);
      tally(sc_net_benefit(n, d.time.data(), d.cause.data(), 1, rk.data(), 1.0, 5, thr.data(), nb.data(), nba.data(), nullptr));
      V obs(n), ici(3);
      tally(sc_smooth_calibration(n, d.time.data(), d.cause.data(), 1, rk.data(), 1.0, obs.data(), ici.data(), nullptr, 0, nullptr, nullptr));
      tally(sc_smooth_calibration(n, d.time.data(), d.cause.data(), 1, rk.data() + 2 * nt * n, 1.0, nullptr, ici.data(), nullptr, 0, nullptr, nullptr));
      {
        std::vector<int> y01(n), bcl(n), ybad(n, 1); V bw(n), bo(11), bg = {0.0, 0.3, 1.0}, bgo(3), pbad(n, 1.5);
        for (int i = 0; i < n; ++i) { y01[i] = i % 3 == 0; bcl[i] = i % 7; bw[i] = i % 4; }
        tally(sc_binary_calibration(n, y01.data(), rk.data(), 1.96, nullptr, nullptr, obs.data(), bo.data(), 3, bg.data(), bgo.data()));
        tally(sc_binary_calibration(n, y01.data(), rk.data(), 1.96, bw.data(), bcl.data(), nullptr, bo.data(), 0, nullptr, nullptr));
        V same(n, 0.5), sep(n); for (int i = 0; i < n; ++i) sep[i] = y01[i] ? 1.0 : 0.0;
        tally(sc_binary_calibration(n, y01.data(), same.data(), 1.96, nullptr, bcl.data(), obs.data(), bo.data(), 3, bg.data(), bgo.data()));
        tally(sc_binary_calibration(n, y01.data(), sep.data(), 1.96, bw.data(), nullptr, obs.data(), bo.data(), 3, bg.data(), bgo.data()));
        int refused = 0;
        refused += sc_binary_calibration(n, ybad.data(), rk.data(), 1.96, nullptr, nullptr, obs.data(), bo.data(), 0, nullptr, nullptr) != 0;
        refused += sc_binary_calibration(n, y01.data(), pbad.data(), 1.96, nullptr, nullptr, obs.data(), bo.data(), 0, nullptr, nullptr) != 0;
        refused += sc_binary_calibration(0, y01.data(), rk.data(), 1.96, nullptr, nullptr, obs.data(), bo.data(), 0, nullptr, nullptr) != 0;
        refused += sc_binary_calibration(n, y01.data(), rk.data(), 1.96, nullptr, nullptr, obs.data(), bo.data(), 2, nullptr, bgo.data()) != 0;
        if (refused != 4) { std::printf("sc_binary_calibration accepted %d invalid calls\n", 4 - refused); return 1; }
      }
      V pobs(n), pps(n), pout(4), pg = {0.0, 0.2, 0.9}, pgo(3);
      tally(sc_pseudo_calibration(n, d.time.data(), d.cause.data(), 1, rk.data(), 1.0, NAN, pobs.data(), pps.data(), pout.data(), 3, pg.data(), pgo.data()));
      tally(sc_pseudo_calibration(n, d.time.data(), d.cause.data(), 1, rk.data(), 1.0, 0.1, nullptr, nullptr, pout.data(), 0, nullptr, nullptr));
      V yc = {NAN, 0.6, 0.7, NAN, 0.65}, gc = {0.1, 0.5, 1.0, 2.0, 3.0}; double mc;
      tally(sc_mean_curve(5, gc.data(), yc.data(), &mc));
    }
    // ---- parametric models, interval censoring, cure, frailty, cause-specific parametric
    {
      const int dists[] = {0, 1, 2, 3, 4, 5, 6, 7};
      for (int di : dists) for (int aft = 0; aft < 2; ++aft) {
        if (aft && (di == 2 || di == 6 || di == 7)) continue;
        V kn; if (di == 6) kn = {std::log(0.05), std::log(0.8), std::log(4.5)}; if (di == 7) kn = {0.7, 1.6};
        const int nk = static_cast<int>(kn.size()); const double* knp = nk ? kn.data() : nullptr;
        V th(64, 0.0), var(64 * 64), out(12), se(12);
        tally(sc_par_fit(n, p, di, aft, nk, knp, rep % 2 ? d.entry.data() : nullptr, d.time.data(), d.status.data(), X, nullptr, 100, 1e-8, th.data(), var.data(), &info));
        V tm = {0.5, 1.0, INFINITY};
        for (int type = 0; type < 5; ++type) {
          V tt = type == 3 ? V{0.25, 0.5, 0.75} : (type == 4 ? V{1.0, 2.0, 3.0} : tm);
          if (type == 1 || type == 2) tt[2] = 3.0;
          for (int avg = 0; avg < 2; ++avg)
            tally(sc_par_predict(di, aft, nk, knp, p, th.data(), var.data(), 4, X, 3, tt.data(), type, avg, out.data(), se.data()));
        }
        { V res(n); for (int rt = 0; rt < 3; ++rt)
            tally(sc_par_residuals(di, aft, nk, knp, p, th.data(), n, X, d.time.data(), rep % 2 ? d.entry.data() : nullptr, d.status.data(), rt, res.data())); }
        // interval-censored: types 0..3, start from the exact fit
        V t1(n), t2(n); I ty(n);
        for (int i = 0; i < n; ++i) { ty[i] = d.status[i] ? (i % 5 == 0 ? 3 : (i % 3 == 0 ? 1 : 2)) : 0; t1[i] = ty[i] == 2 ? 0.7 * d.time[i] : d.time[i]; t2[i] = d.time[i]; }
        V th2(th), var2(64 * 64);
        tally(sc_par_fit_ic(n, p, di, aft, nk, knp, t1.data(), t2.data(), ty.data(), X, th.data(), 100, 1e-8, th2.data(), var2.data(), &info));
        // without a start: the closed-form start on the midpoints
        tally(sc_par_fit_ic(n, p, di, aft, nk, knp, t1.data(), t2.data(), ty.data(), X, nullptr, 100, 1e-8, th2.data(), var2.data(), &info));
        // sc_par_fit2: weights, offset, shape covariates, clusters, interval with entry; invalid calls refused
        {
          const int ns = di == 0 ? 0 : di == 5 ? 2 : di == 6 ? nk - 1 : di == 7 ? nk : 1;
          const int C2 = (n + 2) / 3;
          V w(n), of(n), Vv(2 * n), en2(n), sc2(static_cast<std::size_t>(n) * 80), vr(80 * 80), vm(80 * 80), th4(80, 0.0);
          I cl2(n), vu(static_cast<std::size_t>(ns) * 2, 0);
          for (int i = 0; i < n; ++i) { w[i] = 0.5 + (i % 3); of[i] = 0.1 * (i % 4); Vv[2 * i] = i % 2; Vv[2 * i + 1] = 0.2 * (i % 5); cl2[i] = i / 3; en2[i] = 0.3 * t1[i] * (ty[i] != 3); }
          if (ns) vu[0] = 1;
          tally(sc_par_fit2(n, p, di, aft, 0, nk, knp, nullptr, d.time.data(), nullptr, d.status.data(), X, nullptr, nullptr, nullptr,
                            0, nullptr, nullptr, nullptr, 0, nullptr, 100, 1e-8, th4.data(), vm.data(), nullptr, nullptr, &info));
          tally(sc_par_fit2(n, p, di, aft, 0, nk, knp, rep % 2 ? d.entry.data() : nullptr, d.time.data(), nullptr, d.status.data(), X,
                            w.data(), of.data(), nullptr, 2, Vv.data(), ns ? vu.data() : nullptr, cl2.data(), C2, nullptr, 100, 1e-8,
                            th4.data(), vm.data(), vr.data(), sc2.data(), &info));
          tally(sc_par_fit2(n, p, di, aft, 0, nk, knp, en2.data(), t1.data(), t2.data(), ty.data(), X, w.data(), nullptr, nullptr,
                            0, nullptr, nullptr, nullptr, 0, nullptr, 100, 1e-8, th4.data(), vm.data(), vr.data(), sc2.data(), &info));
          {   // prediction and residuals from the fit with shape covariates and offset
            V o2(12 * 6), s2(12 * 6), tq = {0.5, 1.0, 2.0}, res2(n);
            for (int type = 0; type < 6; ++type) for (int avg = 0; avg < 2; ++avg) {
              V tt = type == 3 ? V{0.25, 0.5, 0.75} : tq;
              tally(sc_par_predict2(di, aft, 0, nk, knp, p, 2, ns ? vu.data() : nullptr, th4.data(), vm.data(), 4, X, of.data(), Vv.data(),
                                    type == 5 ? 1 : 3, type == 5 ? nullptr : tt.data(), type, avg, o2.data(), s2.data()));
            }
            for (int rt = 0; rt < 3; ++rt)
              tally(sc_par_residuals2(di, aft, 0, nk, knp, p, 2, ns ? vu.data() : nullptr, th4.data(), n, X, of.data(), Vv.data(),
                                      d.time.data(), nullptr, d.status.data(), rt, res2.data()));
            tally(sc_par_predict2(di, aft, 0, nk, knp, p, 2, ns ? vu.data() : nullptr, th4.data(), vm.data(), 4, X, nullptr, Vv.data(),
                                  3, tq.data(), 6, 0, o2.data(), nullptr));
            tally(sc_par_predict2(di, aft, 0, nk, knp, p, 2, ns ? vu.data() : nullptr, th4.data(), vm.data(), 4, X, nullptr, nullptr,
                                  3, tq.data(), 0, 0, o2.data(), nullptr));
            tally(sc_par_predict2(di, aft, 0, nk, knp, p, 0, nullptr, th4.data(), nullptr, 4, X, nullptr, nullptr, 3, nullptr, 5, 0, o2.data(), nullptr));
            tally(sc_par_residuals2(di, aft, 2, nk, knp, p, 0, nullptr, th4.data(), n, X, nullptr, nullptr, d.time.data(), nullptr, d.status.data(), 0, res2.data()));
          }
          V wneg(w); wneg[1] = -1.0; I clb(cl2); clb[0] = C2; V ofn(of); ofn[2] = NAN; V bh(n, 0.01); I vbad(vu); if (ns) vbad[0] = 2;
          tally(sc_par_fit2(n, p, di, aft, 0, nk, knp, nullptr, d.time.data(), nullptr, d.status.data(), X, wneg.data(), nullptr, nullptr,
                            0, nullptr, nullptr, nullptr, 0, nullptr, 100, 1e-8, th4.data(), vm.data(), nullptr, nullptr, &info));
          tally(sc_par_fit2(n, p, di, aft, 0, nk, knp, nullptr, d.time.data(), nullptr, d.status.data(), X, nullptr, ofn.data(), nullptr,
                            0, nullptr, nullptr, clb.data(), C2, nullptr, 100, 1e-8, th4.data(), vm.data(), vr.data(), sc2.data(), &info));
          tally(sc_par_fit2(n, p, di, aft, 0, nk, knp, nullptr, d.time.data(), nullptr, d.status.data(), X, nullptr, nullptr, bh.data(),
                            0, nullptr, nullptr, nullptr, 0, nullptr, 100, 1e-8, th4.data(), vm.data(), nullptr, nullptr, &info));
          tally(sc_par_fit2(n, p, di, aft, 1, nk, knp, nullptr, d.time.data(), nullptr, d.status.data(), X, nullptr, nullptr, nullptr,
                            2, Vv.data(), ns ? vbad.data() : nullptr, nullptr, 0, nullptr, 100, 1e-8, th4.data(), vm.data(), nullptr, nullptr, &info));
          tally(sc_par_fit2(n, p, 8, aft, 0, 0, nullptr, nullptr, t1.data(), nullptr, ty.data(), X, nullptr, nullptr, nullptr,
                            0, nullptr, nullptr, nullptr, 0, nullptr, 100, 1e-8, th4.data(), nullptr, nullptr, nullptr, &info));
          // sc_par_frailty2: weights, offset, shape covariates; no start; with and without outputs
          {
            V shf(C2), rtf(C2);
            tally(sc_par_frailty2(n, p, di, aft, 0, nk, knp, nullptr, d.time.data(), nullptr, d.status.data(), X, w.data(), of.data(),
                                  2, Vv.data(), ns ? vu.data() : nullptr, cl2.data(), C2, nullptr, 100, 1e-8, th4.data(), vm.data(), &info,
                                  shf.data(), rtf.data()));
            tally(sc_par_frailty2(n, p, di, aft, 0, nk, knp, nullptr, d.time.data(), nullptr, d.status.data(), X, nullptr, nullptr,
                                  0, nullptr, nullptr, cl2.data(), C2, nullptr, 100, 1e-8, th4.data(), nullptr, nullptr, nullptr, nullptr));
          }
        }
        // shared gamma frailty
        const int C = (n + 3) / 4; V th3(65, 0.0), var3(65 * 65), sh(C), rt(C);
        V ini(th.begin(), th.begin() + 64); ini.push_back(std::log(0.5));
        tally(sc_par_frailty(n, p, di, aft, nk, knp, d.time.data(), d.status.data(), X, d.cluster.data(), C, ini.data(), 100, 1e-8, th3.data(), var3.data(), &info, sh.data(), rt.data()));
        // cure
        for (int mix = 0; mix < 2; ++mix) {
          V tc(64, 0.0), vc(64 * 64);
          tally(sc_cure_fit(n, p, p, di, aft, nk, knp, mix, nullptr, d.time.data(), d.status.data(), X, X, nullptr, 100, 1e-8, tc.data(), vc.data(), &info));
          {   // sc_cure_fit2: case weights and clusters, with entry on odd replicates; every output, then none but theta
            const int Cc = (n + 2) / 3; V wc(n), vr(64 * 64), scc(static_cast<std::size_t>(Cc) * 64), tc2(64, 0.0); I clc(n);
            for (int i = 0; i < n; ++i) { wc[i] = 0.5 + (i % 3); clc[i] = i / 3; }
            tally(sc_cure_fit2(n, p, p, di, aft, nk, knp, mix, rep % 2 ? d.entry.data() : nullptr, d.time.data(), d.status.data(), X, X,
                               wc.data(), clc.data(), Cc, nullptr, 100, 1e-8, tc2.data(), vc.data(), vr.data(), scc.data(), &info));
            tally(sc_cure_fit2(n, p, p, di, aft, nk, knp, mix, nullptr, d.time.data(), d.status.data(), X, X,
                               wc.data(), nullptr, 0, nullptr, 100, 1e-8, tc2.data(), nullptr, vr.data(), nullptr, nullptr));
          }
          for (int type = 0; type < 2; ++type)
            tally(sc_cure_predict(di, aft, nk, knp, p, p, mix, tc.data(), vc.data(), 4, X, X, 3, tm.data(), type, 0, out.data(), se.data()));
          V res(n); for (int rt = 0; rt < 3; ++rt)
            tally(sc_cure_residuals(di, aft, nk, knp, p, p, mix, tc.data(), n, X, X, d.time.data(), nullptr, d.status.data(), rt, res.data()));
        }
      }
      if (K >= 2) {
        I ds = {1, 3, 4}; ds.resize(K, 1); I af(K, 0), nks(K, 0);
        V th(static_cast<size_t>(K) * (2 + p), 0.1), var(th.size() * th.size(), 0.0);
        for (size_t a = 0; a < th.size(); ++a) var[a * th.size() + a] = 0.01;
        V tm = {0.5, 1.0, 2.0}, out(12), se(12);
        for (int k = 0; k <= K; ++k) for (int avg = 0; avg < 2; ++avg)
          tally(sc_parcsc_predict(K, ds.data(), af.data(), nks.data(), nullptr, p, th.data(), var.data(), k, 4, X, 3, tm.data(), 4.0, avg, out.data(), se.data()));
        // sc_parcsc_predict2: offsets K x 4 and two shape covariates on every shape parameter (cause codes 1, 3, 4: one shape each)
        I vu2; for (int c = 0; c < K; ++c) { const int nsc = ds[c] == 0 ? 0 : 1; for (int j = 0; j < nsc * 2; ++j) vu2.push_back(1); }
        V th2; for (int c = 0; c < K; ++c) { th2.insert(th2.end(), th.begin() + c * (2 + p), th.begin() + (c + 1) * (2 + p)); th2.push_back(0.05); th2.push_back(-0.05); }
        V var2(th2.size() * th2.size(), 0.0); for (size_t a = 0; a < th2.size(); ++a) var2[a * th2.size() + a] = 0.01;
        V of2(static_cast<size_t>(K) * 4), Vv2(8);
        for (size_t a = 0; a < of2.size(); ++a) of2[a] = 0.1 * std::sin(1.0 + a);
        for (size_t a = 0; a < Vv2.size(); ++a) Vv2[a] = 0.3 * std::cos(2.0 + a);
        for (int k = 0; k <= K; ++k) for (int avg = 0; avg < 2; ++avg) {
          tally(sc_parcsc_predict2(K, ds.data(), af.data(), nks.data(), nullptr, p, 2, vu2.data(), th2.data(), var2.data(), k, 4, X, of2.data(), Vv2.data(), 3, tm.data(), 4.0, avg, out.data(), se.data(), 2));
          tally(sc_parcsc_predict2(K, ds.data(), af.data(), nks.data(), nullptr, p, 0, nullptr, th.data(), var.data(), k, 4, X, of2.data(), nullptr, 3, tm.data(), 4.0, avg, out.data(), nullptr, 2));
        }
      }
      // Cox with frailty
      if (p) {
        const int C = (n + 3) / 4; V est(p + 1), var(static_cast<size_t>(p + 1) * (p + 1)), tk(n), hk(n), sh(C), rt(C); int Kout = 0;
        V ini(p + 1, 0.0); ini[p] = std::log(0.5);
        tally(sc_cox_frailty(n, p, d.time.data(), d.status.data(), X, nullptr, d.cluster.data(), C, ini.data(), 100, 1e-8, est.data(), var.data(), &info, &Kout, tk.data(), hk.data(), sh.data(), rt.data()));
        V fo(n); for (int i = 0; i < n; ++i) fo[i] = 0.2 * std::cos(2.0 + i);   // with an offset (ADR-011)
        tally(sc_cox_frailty(n, p, d.time.data(), d.status.data(), X, fo.data(), d.cluster.data(), C, ini.data(), 100, 1e-8, est.data(), var.data(), &info, &Kout, tk.data(), hk.data(), sh.data(), rt.data()));
      }
      // Cox with frailty on counting-process rows with weights (Fine-Gray expansion)
      if (p) {
        const int C = (n + 3) / 4; V est(p + 1), var(static_cast<size_t>(p + 1) * (p + 1)), tk(n), hk(n), sh(C), rt(C); int Kout = 0;
        V ini(p + 1, 0.0); ini[p] = std::log(0.5);
        V st(n), wt(n); for (int i = 0; i < n; ++i) { st[i] = 0.3 * d.time[i] * (i % 2); wt[i] = d.status[i] ? 1.0 : 0.4 + 0.1 * (i % 5); }
        tally(sc_cox_frailty_ext(n, p, st.data(), d.time.data(), d.status.data(), wt.data(), X, nullptr, d.cluster.data(), C, ini.data(), 100, 1e-8, est.data(), var.data(), &info, &Kout, tk.data(), hk.data(), sh.data(), rt.data()));
        tally(sc_cox_frailty_ext(n, p, nullptr, d.time.data(), d.status.data(), wt.data(), X, nullptr, d.cluster.data(), C, ini.data(), 100, 1e-8, est.data(), var.data(), &info, &Kout, tk.data(), hk.data(), sh.data(), rt.data()));
        tally(sc_cox_frailty_ext(n, p, st.data(), d.time.data(), d.status.data(), nullptr, X, nullptr, d.cluster.data(), C, ini.data(), 100, 1e-8, est.data(), var.data(), &info, &Kout, tk.data(), hk.data(), sh.data(), rt.data()));
      }
      // Cox with frailty and strata, and the Fine-Gray model with frailty from the subjects
      if (p) {
        const int C = (n + 3) / 4; V est(p + 1), var(static_cast<size_t>(p + 1) * (p + 1)), tk(n), hk(n), sh(C), rt(C); int Kout = 0;
        V ini(p + 1, 0.0); ini[p] = std::log(0.5);
        V st(n), wt(n), fo(n), tp(n); I sg(n), sk(n), code(n);
        for (int i = 0; i < n; ++i) {
          tp[i] = d.time[i] > 0.0 ? d.time[i] : 0.01; st[i] = 0.3 * tp[i] * (i % 2); wt[i] = 0.5 + 0.1 * (i % 5); fo[i] = 0.2 * std::cos(2.0 + i);
          sg[i] = i % 3; code[i] = d.status[i] ? 1 + i % 2 : 0;
        }
        const int S3 = n < 3 ? n : 3;
        tally(sc_cox_frailty_strata(n, p, nullptr, tp.data(), d.status.data(), nullptr, X, nullptr, d.cluster.data(), C, sg.data(), S3, ini.data(), 100, 1e-8, est.data(), var.data(), &info, &Kout, tk.data(), hk.data(), sk.data(), sh.data(), rt.data()));
        tally(sc_cox_frailty_strata(n, p, st.data(), tp.data(), d.status.data(), wt.data(), X, fo.data(), d.cluster.data(), C, sg.data(), S3, ini.data(), 100, 1e-8, est.data(), nullptr, nullptr, nullptr, tk.data(), hk.data(), sk.data(), nullptr, nullptr));
        for (int cause = 1; cause < 3; ++cause)
          tally(sc_fg_frailty(n, p, tp.data(), code.data(), cause, X, d.cluster.data(), C, ini.data(), 100, 1e-8, est.data(), var.data(), &info, &Kout, tk.data(), hk.data(), sh.data(), rt.data()));
        tally(sc_fg_frailty(n, p, tp.data(), code.data(), 1, X, d.cluster.data(), C, ini.data(), 100, 1e-8, est.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr));
      }
      // Turnbull
      { V L(n), R(n), lo(n), hi(n), mass(n), idd(2); I a(n), b(n), ii(2); int J = 0;
        for (int i = 0; i < n; ++i) { L[i] = d.status[i] ? 0.6 * d.time[i] : d.time[i]; R[i] = d.status[i] ? d.time[i] : INFINITY; if (i % 9 == 0) L[i] = 0; if (i % 11 == 0) L[i] = R[i] = d.time[i]; }
        tally(sc_turnbull(n, L.data(), R.data(), nullptr, 2000, 1e-8, &J, lo.data(), hi.data(), mass.data(), a.data(), b.data(), idd.data(), ii.data()));
        V w(n, 2.0);
        tally(sc_turnbull(n, L.data(), R.data(), w.data(), 2000, 1e-8, &J, lo.data(), hi.data(), mass.data(), a.data(), b.data(), idd.data(), ii.data()));
      }
      // kernel hazard
      { V ot(n), nr(n), ne(n), s(n), se(n); int m = 0;
        sc_kaplan_meier(n, d.time.data(), d.status.data(), nullptr, ot.data(), nr.data(), ne.data(), s.data(), se.data(), &m);
        V et, dd, Y; for (int j = 0; j < m; ++j) if (ne[j] > 0) { et.push_back(ot[j]); dd.push_back(ne[j]); Y.push_back(nr[j]); }
        V x = {0.1, 0.5, 1.0, 2.0, 3.0}, h(5), hs(5); double bw;
        for (int bnd = 0; bnd < 2; ++bnd) {
          tally(sc_kernel_hazard(static_cast<int>(et.size()), et.data(), dd.data(), Y.data(), -1.0, bnd, 5, x.data(), h.data(), hs.data(), &bw));
          tally(sc_kernel_hazard(static_cast<int>(et.size()), et.data(), dd.data(), Y.data(), 0.5, bnd, 5, x.data(), h.data(), hs.data(), &bw));
        }
      }
    }
  }
  if (one) { std::printf("repetition %d: calls %d (rc != 0: %d)\n", first, calls, nonzero); return 0; }
  { // larger data for the routines that take subjects together: series of the incidences, bands of linear predictors, classes of censoring covariates
    rng.seed(5);
    const int n = 900, p = 2, K = 2, nt = 25, P = 2 + p;
    for (int ties = 0; ties < 2; ++ties) {
      const Data d = make(n, p, K, ties == 1);
      const double* X = d.X.data();
      V b = {0.4, -0.3, 0.1, 0.5}, tq(nt), ot(n), out(static_cast<size_t>(n) * nt * K); I cap(n); int m = 0, ns = 0;
      for (int q = 0; q < nt; ++q) tq[q] = 4.0 * ((q * 7) % nt) / nt;
      for (int pl = 0; pl < 2; ++pl) for (int few : {1, nt})
        tally(sc_csc_cif(n, p, d.time.data(), d.cause.data(), X, nullptr, nullptr, K, b.data(), 1, n, X, nullptr, nullptr, pl, few, tq.data(), ot.data(), out.data(), &m, cap.data()));
      for (int free_link = 0; free_link < 2; ++free_link) {
        const size_t Q = P + free_link; V th(Q), vr(Q * Q), vm(Q * Q), vi(Q * Q);
        tally(sc_subdist_fit(n, p, d.time.data(), d.cause.data(), X, 1, free_link, 1.0, 0, 0, nullptr, 0, nullptr, 100, 1e-8, th.data(), vr.data(), vm.data(), &info, &ns));
        tally(sc_subdist_var_ipcw(n, p, d.time.data(), d.cause.data(), X, 1, free_link, 1.0, 0, 0, nullptr, th.data(), vm.data(), vi.data()));
      }
      for (int col = 0; col < 2; ++col) {            // a binary and a continuous censoring covariate
        V Z(n), be(p), vm(p * p), vr(p * p), va(p * p), infl(static_cast<size_t>(n) * p), cb(1), cv(1);
        for (int i = 0; i < n; ++i) Z[i] = X[static_cast<size_t>(i) * p + col];
        tally(sc_fg_fit(n, p, nullptr, d.time.data(), d.cause.data(), 1, X, nullptr, nullptr, nullptr, nullptr, 1, 1, Z.data(), 0, nullptr, 0, nullptr, 0, 50, 1e-9,
                        be.data(), vm.data(), vr.data(), va.data(), infl.data(), cb.data(), cv.data(), nullptr, nullptr, nullptr, &info));
      }
    }
  }
  // ---- invalid input: refused, never read or written out of bounds
  rng.seed(10);
  int refused = 0, tried = 0;
  { const int n = 10; V t(n, 1.0), o(n); I s(n, 1); int m;
    V tneg(t); tneg[3] = -1; V tnan(t); tnan[2] = NAN;
    { // sc_par_frailty2: entry, interval type, negative weight, NaN offset, flag 2 in vuse, cluster out of range, no event,
      // rp_scale 1, dist 8, C = 0, status 4
      I cl(n), clb(n), ty2(s), s0(n, 0), s4(s), vb = {2}; for (int i = 0; i < n; ++i) { cl[i] = i / 2; clb[i] = i / 2; }
      clb[9] = 5; ty2[1] = 2; s4[0] = 4; V wn(n, 1.0), ofn(n, 0.0), en(n, 0.1), Vv(n, 1.0), X1(n, 0.3), th(8), va(64); wn[2] = -1.0; ofn[4] = NAN;
      I vg = {1}; sc_fit_info inf{};
      auto fr = [&](int dist, int rps, const double* e, const int* st, const double* w, const double* of, const int* vu, const int* c, int C) {
        ++tried; refused += sc_par_frailty2(n, 1, dist, 0, rps, 0, nullptr, e, t.data(), nullptr, st, X1.data(), w, of, vu ? 1 : 0,
                                            vu ? Vv.data() : nullptr, vu, c, C, nullptr, 50, 1e-8, th.data(), va.data(), &inf, nullptr, nullptr) != 0;
      };
      fr(1, 0, en.data(), s.data(), nullptr, nullptr, nullptr, cl.data(), 5);
      fr(1, 0, nullptr, ty2.data(), nullptr, nullptr, nullptr, cl.data(), 5);
      fr(1, 0, nullptr, s.data(), wn.data(), nullptr, nullptr, cl.data(), 5);
      fr(1, 0, nullptr, s.data(), nullptr, ofn.data(), nullptr, cl.data(), 5);
      fr(1, 0, nullptr, s.data(), nullptr, nullptr, vb.data(), cl.data(), 5);
      fr(1, 0, nullptr, s.data(), nullptr, nullptr, nullptr, clb.data(), 5);
      fr(1, 0, nullptr, s0.data(), nullptr, nullptr, nullptr, cl.data(), 5);
      fr(1, 1, nullptr, s.data(), nullptr, nullptr, nullptr, cl.data(), 5);
      fr(8, 0, nullptr, s.data(), nullptr, nullptr, nullptr, cl.data(), 5);
      fr(1, 0, nullptr, s.data(), nullptr, nullptr, nullptr, cl.data(), 0);
      fr(1, 0, nullptr, s4.data(), nullptr, nullptr, nullptr, cl.data(), 5);
      tally(sc_par_frailty2(n, 1, 1, 0, 0, 0, nullptr, nullptr, t.data(), nullptr, s.data(), X1.data(), nullptr, nullptr, 1,
                            Vv.data(), vg.data(), cl.data(), 5, nullptr, 50, 1e-8, th.data(), va.data(), &inf, nullptr, nullptr));   // valid flags
    }
    { // sc_cure_fit2 in a sample large enough for the search of starting values in a subsample; without and with entry, weights and clusters
      const int m = 4100; V tt(m), en(m), x1(m), wt(m), th(8), va(64), sc(static_cast<std::size_t>(m) * 8); I st(m), cc(m); sc_fit_info inf{};
      for (int i = 0; i < m; ++i) { tt[i] = 0.05 + 0.001 * ((i * 7919) % m); en[i] = i % 3 ? 0.0 : 0.3 * tt[i]; x1[i] = ((i * 31) % 17) / 8.0 - 1.0; wt[i] = 1.0 + i % 2; st[i] = tt[i] < 2.5 && i % 4; cc[i] = i / 10; }
      for (int mix = 0; mix < 2; ++mix) for (int more = 0; more < 2; ++more)
        tally(sc_cure_fit2(m, 1, 1, 1, 0, 0, nullptr, mix, more ? en.data() : nullptr, tt.data(), st.data(), x1.data(), x1.data(), more ? wt.data() : nullptr, more ? cc.data() : nullptr,
                           more ? 410 : 0, nullptr, 50, 1e-8, th.data(), va.data(), va.data(), sc.data(), &inf));
    }
    { // sc_cure_fit2: negative and NaN weight, all event weights 0, cluster out of range, n_cluster 0, theta null
      I cl(n), clb(n), s1(n, 0); for (int i = 0; i < n; ++i) { cl[i] = i / 2; clb[i] = i / 2; } clb[9] = 5; s1[3] = 1;
      V wn(n, 1.0), wnan(n, 1.0), w0(n, 1.0), X1(n, 0.3), th(8), va(64); wn[2] = -1.0; wnan[5] = NAN; w0[3] = 0.0;
      sc_fit_info inf{};
      auto cf = [&](const int* st, const double* w, const int* c, int C, double* thp) {
        ++tried; refused += sc_cure_fit2(n, 1, 1, 1, 0, 0, nullptr, 1, nullptr, t.data(), st, X1.data(), X1.data(), w, c, C, nullptr, 50,
                                         1e-8, thp, va.data(), va.data(), nullptr, &inf) != 0;
      };
      cf(s.data(), wn.data(), nullptr, 0, th.data());
      cf(s.data(), wnan.data(), nullptr, 0, th.data());
      cf(s1.data(), w0.data(), nullptr, 0, th.data());
      cf(s.data(), nullptr, clb.data(), 5, th.data());
      cf(s.data(), nullptr, cl.data(), 0, th.data());
      cf(s.data(), nullptr, nullptr, 0, nullptr);
    }
    { // sc_parcsc_predict2: bad cause, flags of vuse, Vnew missing, times not increasing, K = 0
      I ds2 = {1, 1}, af2 = {0, 0}, nk2 = {0, 0}, vg = {1, 1}, vb = {1, 2}; V th(8, 0.1), X1(2, 0.5), Vn(2, 0.2), tm = {1.0, 2.0}, tdec = {2.0, 1.0}, ou(4);
      ++tried; refused += sc_parcsc_predict2(2, ds2.data(), af2.data(), nk2.data(), nullptr, 1, 1, vg.data(), th.data(), nullptr, 3, 2, X1.data(), nullptr, Vn.data(), 2, tm.data(), 3.0, 0, ou.data(), nullptr, 2) != 0;
      ++tried; refused += sc_parcsc_predict2(2, ds2.data(), af2.data(), nk2.data(), nullptr, 1, 1, vb.data(), th.data(), nullptr, 1, 2, X1.data(), nullptr, Vn.data(), 2, tm.data(), 3.0, 0, ou.data(), nullptr, 2) != 0;
      ++tried; refused += sc_parcsc_predict2(2, ds2.data(), af2.data(), nk2.data(), nullptr, 1, 1, vg.data(), th.data(), nullptr, 1, 2, X1.data(), nullptr, nullptr, 2, tm.data(), 3.0, 0, ou.data(), nullptr, 2) != 0;
      ++tried; refused += sc_parcsc_predict2(2, ds2.data(), af2.data(), nk2.data(), nullptr, 1, 1, vg.data(), th.data(), nullptr, 1, 2, X1.data(), nullptr, Vn.data(), 2, tdec.data(), 3.0, 0, ou.data(), nullptr, 2) != 0;
      ++tried; refused += sc_parcsc_predict2(2, ds2.data(), af2.data(), nk2.data(), nullptr, 1, 1, vg.data(), th.data(), nullptr, 1, 2, X1.data(), nullptr, Vn.data(), 2, tm.data(), 3.0, 0, ou.data(), nullptr, 0) != 0;
      ++tried; refused += sc_parcsc_predict2(0, ds2.data(), af2.data(), nk2.data(), nullptr, 1, 0, nullptr, th.data(), nullptr, 1, 2, X1.data(), nullptr, nullptr, 2, tm.data(), 3.0, 0, ou.data(), nullptr, 2) != 0;
    }
    { // score test of proportional subdistribution hazards: bad term codes, transform, cause, beta, log of zero times
      V X1(n), b1(1, 0.1), bn(1, NAN), cc(1), pc(1), ct(1), dt(1), pt(1), tg(n), gg(n), rs(n), t0(t); double cg, pg; int nd1; I rw(n), to(1, 0), tob(1, 1);
      for (int i = 0; i < n; ++i) X1[i] = i % 3;
      t0[0] = 0.0;
      auto ps = [&](const double* tm, const double* b, int tr, const int* tt, int cause) {
        return sc_fg_psh_test(n, 1, nullptr, tm, s.data(), cause, X1.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0,
                              nullptr, 0, 50, 1e-9, b, tr, tt, 1, cc.data(), pc.data(), ct.data(), dt.data(), pt.data(), &cg, &pg,
                              &nd1, rw.data(), tg.data(), gg.data(), rs.data());
      };
      ++tried; refused += ps(t.data(), b1.data(), 0, tob.data(), 1) != 0;
      ++tried; refused += ps(t.data(), b1.data(), 4, to.data(), 1) != 0;
      ++tried; refused += ps(t.data(), b1.data(), 0, to.data(), 0) != 0;
      ++tried; refused += ps(t.data(), bn.data(), 0, to.data(), 1) != 0;
      ++tried; refused += ps(tnan.data(), b1.data(), 0, to.data(), 1) != 0;
      ++tried; refused += ps(t0.data(), b1.data(), 1, to.data(), 1) != 0;
      ++tried; refused += ps(t.data(), b1.data(), 0, to.data(), 3) != 0;   // no event of the cause
      { // modifiers: negative weight, entry not before the exit time, cluster code out of range, censoring model without covariates
        V wneg(n, 1.0), enb(n, 0.0); wneg[1] = -1.0; enb[2] = 2.0; I clb(n, 0); clb[3] = 7; I s2(n, 1); s2[0] = 0; s2[5] = 2;
        auto pm = [&](const double* en, const double* w, const int* clu, int ncl, int cm, int pcz) {
          return sc_fg_psh_test(n, 1, en, t.data(), s2.data(), 1, X1.data(), w, nullptr, nullptr, nullptr, cm, pcz, cm ? X1.data() : nullptr,
                                0, nullptr, 0, clu, ncl, 50, 1e-9, b1.data(), 0, to.data(), 1, cc.data(), pc.data(), ct.data(), dt.data(),
                                pt.data(), &cg, &pg, &nd1, rw.data(), tg.data(), gg.data(), rs.data());
        };
        ++tried; refused += pm(nullptr, wneg.data(), nullptr, 0, 0, 0) != 0;
        ++tried; refused += pm(enb.data(), nullptr, nullptr, 0, 0, 0) != 0;
        ++tried; refused += pm(nullptr, nullptr, clb.data(), 2, 0, 0) != 0;
        ++tried; refused += pm(nullptr, nullptr, nullptr, 0, 1, 0) != 0;
        ++tried; refused += pm(nullptr, nullptr, clb.data(), 0, 0, 0) != 0;
      }
    }
    { // simultaneous band of the cumulative incidence: bad shape, values, type, alpha, multiplier, cause, entry, no usable time
      I c1(n, 1); V tt(n); for (int i = 0; i < n; ++i) tt[i] = 1.0 + i; V en(n, 0.5), enbad(n, 0.5); enbad[2] = 5.0;
      V bt(n), bF(n), bs2(n), blo(n), bup(n), bsup(5), brg(2); int bm; double bq; I cneg(c1); cneg[0] = -1; I c0(n, 0);
      ++tried; refused += sc_aj_band(1, nullptr, tt.data(), c1.data(), 1, 0, 0.05, 0.01, 0.99, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tnan.data(), c1.data(), 1, 0, 0.05, 0.01, 0.99, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), c1.data(), 0, 0, 0.05, 0.01, 0.99, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), c1.data(), 1, 2, 0.05, 0.01, 0.99, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), c1.data(), 1, 0, 1.5, 0.01, 0.99, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), c1.data(), 1, 0, 0.05, 0.9, 0.2, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), c1.data(), 1, 0, 0.05, 0.01, 0.99, NAN, NAN, 5, 3, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), c1.data(), 1, 0, 0.05, 0.01, 0.99, NAN, NAN, -1, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), c1.data(), 1, 0, 0.05, 0.01, 0.99, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), nullptr) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), cneg.data(), 1, 0, 0.05, 0.01, 0.99, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), c1.data(), 1, 0, 0.05, 0.01, 0.99, INFINITY, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, enbad.data(), tt.data(), c1.data(), 1, 0, 0.05, 0.01, 0.99, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += sc_aj_band(n, nullptr, tt.data(), c0.data(), 1, 0, 0.05, 0.01, 0.99, NAN, NAN, 5, 0, 1, &bm, bt.data(), bF.data(), bs2.data(), blo.data(), bup.data(), &bq, brg.data(), bsup.data()) != 0;   // no event of the cause
    }
    { // difference band and Kolmogorov-Smirnov type test: bad shape, values, groups, entry, alpha, multiplier, draws, no usable time
      I g2(n); for (int i = 0; i < n; ++i) g2[i] = i % 2; I c1(n, 1); V tt(n); for (int i = 0; i < n; ++i) tt[i] = 1.0 + i;
      V en(n, 0.5), enbad(n, 0.5); enbad[2] = 5.0; V bt(n), bd(n), blo(n), bup(n), bsup(5), brg(2); int bm; double bq, bst, bpv; I g3(g2); g3[1] = 2; I g0(n, 0); I cneg(c1); cneg[0] = -1; I c0(n, 0);
#define DB(ent, tm, st, gr, ca, t1, t2, al, B_, mu, so) sc_aj_diff_band(n, ent, tm, st, gr, ca, t1, t2, al, B_, mu, 1, &bm, bt.data(), bd.data(), blo.data(), bup.data(), &bst, &bpv, &bq, brg.data(), so)
      ++tried; refused += sc_aj_diff_band(1, nullptr, tt.data(), c1.data(), g2.data(), 1, NAN, NAN, 0.05, 5, 0, 1, &bm, bt.data(), bd.data(), blo.data(), bup.data(), &bst, &bpv, &bq, brg.data(), bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tnan.data(), c1.data(), g2.data(), 1, NAN, NAN, 0.05, 5, 0, bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tt.data(), c1.data(), g2.data(), 0, NAN, NAN, 0.05, 5, 0, bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tt.data(), c1.data(), g3.data(), 1, NAN, NAN, 0.05, 5, 0, bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tt.data(), c1.data(), g0.data(), 1, NAN, NAN, 0.05, 5, 0, bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tt.data(), c1.data(), g2.data(), 1, NAN, NAN, 1.5, 5, 0, bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tt.data(), c1.data(), g2.data(), 1, NAN, NAN, 0.05, 5, 3, bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tt.data(), c1.data(), g2.data(), 1, NAN, NAN, 0.05, -1, 0, bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tt.data(), c1.data(), g2.data(), 1, NAN, NAN, 0.05, 5, 0, nullptr) != 0;
      ++tried; refused += DB(nullptr, tt.data(), cneg.data(), g2.data(), 1, NAN, NAN, 0.05, 5, 0, bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tt.data(), c1.data(), g2.data(), 1, INFINITY, NAN, 0.05, 5, 0, bsup.data()) != 0;
      ++tried; refused += DB(enbad.data(), tt.data(), c1.data(), g2.data(), 1, NAN, NAN, 0.05, 5, 0, bsup.data()) != 0;
      ++tried; refused += DB(nullptr, tt.data(), c0.data(), g2.data(), 1, NAN, NAN, 0.05, 5, 0, bsup.data()) != 0;   // no event of the cause
#undef DB
    }
    { // area-between-curves test: bad shape, values, entry, groups, multiplier, interval
      I g2(n); for (int i = 0; i < n; ++i) g2[i] = i % 2; I c1(n, 1); V tt(n); for (int i = 0; i < n; ++i) tt[i] = 1.0 + i;
      V en(n, 0.5), enbad(n, 0.5); enbad[2] = 5.0; V bo(5), rg(2); double ast, apv; I g3(g2); g3[1] = 2; I cneg(c1); cneg[0] = -1;
      ++tried; refused += sc_area_test(1, nullptr, tt.data(), c1.data(), g2.data(), 1, 0.0, 5.0, 5, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tnan.data(), c1.data(), g2.data(), 1, 0.0, 5.0, 5, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tt.data(), c1.data(), g2.data(), 0, 0.0, 5.0, 5, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tt.data(), c1.data(), g2.data(), 1, 0.0, 5.0, 5, 3, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tt.data(), c1.data(), g2.data(), 1, 0.0, 5.0, -1, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tt.data(), c1.data(), g2.data(), 1, 0.0, 5.0, 5, 0, 1, &ast, &apv, nullptr, rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tt.data(), c1.data(), g2.data(), 1, 5.0, 5.0, 5, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tt.data(), c1.data(), g2.data(), 1, 0.0, INFINITY, 5, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tt.data(), c1.data(), g3.data(), 1, 0.0, 5.0, 5, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tt.data(), cneg.data(), g2.data(), 1, 0.0, 5.0, 5, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, enbad.data(), tt.data(), c1.data(), g2.data(), 1, 1.0, 5.0, 5, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;
      ++tried; refused += sc_area_test(n, nullptr, tt.data(), c1.data(), g2.data(), 1, 0.0, 5.0, 5, 0, 1, &ast, &apv, bo.data(), nullptr) != 0;
      ++tried; refused += sc_area_test(n, en.data(), tt.data(), c1.data(), g2.data(), 1, 0.0, 5.0, 5, 0, 1, &ast, &apv, bo.data(), rg.data()) != 0;   // empty risk set at t1 = 0
    }
    { V ot2(6), sv2(6), cf2(12), se2(12); int m2; V t3 = {1, 2, 3}; I c3 = {1, 0, 2}; V e3 = {0.5, 2.5, 1}; V e4 = {0.5, 2, 1};
      ++tried; refused += sc_aalen_johansen_ext(3, e3.data(), t3.data(), c3.data(), 2, 0, ot2.data(), sv2.data(), cf2.data(), se2.data(), &m2) != 0;
      ++tried; refused += sc_aalen_johansen_ext(3, e4.data(), t3.data(), c3.data(), 2, 0, ot2.data(), sv2.data(), cf2.data(), se2.data(), &m2) != 0;
      { V e5 = {0.5, 1, 1}; tally(sc_aalen_johansen_ext(3, e5.data(), t3.data(), c3.data(), 2, 2, ot2.data(), sv2.data(), cf2.data(), se2.data(), &m2)); }
      ++tried; refused += sc_aalen_johansen_ext(3, nullptr, t3.data(), c3.data(), 2, 3, ot2.data(), sv2.data(), cf2.data(), se2.data(), &m2) != 0; }
    { V t3 = {1, 2, 3}; I c3 = {1, 0, 2}; V e3 = {0.5, 2.5, 1}; I c3bad = {1, 0, 5}; V tau1 = {2.0}, taubad = {-1.0}, taunan = {NAN}, rm(1), rs(1);
      ++tried; refused += sc_rmtl(0, nullptr, t3.data(), c3.data(), 2, 1, 0, 1, tau1.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, nullptr, nullptr, c3.data(), 2, 1, 0, 1, tau1.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, nullptr, t3.data(), c3.data(), 2, 0, 0, 1, tau1.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, nullptr, t3.data(), c3.data(), 2, 3, 0, 1, tau1.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, nullptr, t3.data(), c3.data(), 2, 1, 3, 1, tau1.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, nullptr, t3.data(), c3.data(), 2, 1, 0, 0, tau1.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, nullptr, t3.data(), c3.data(), 2, 1, 0, 1, taubad.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, nullptr, t3.data(), c3.data(), 2, 1, 0, 1, taunan.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, nullptr, t3.data(), c3bad.data(), 2, 1, 0, 1, tau1.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, e3.data(), t3.data(), c3.data(), 2, 1, 0, 1, tau1.data(), rm.data(), rs.data(), nullptr) != 0;
      ++tried; refused += sc_rmtl(3, nullptr, t3.data(), c3.data(), 2, 1, 0, 1, tau1.data(), nullptr, rs.data(), nullptr) != 0;
      { double st, pv, e2[2] = {0.3, -0.2}, bad[4] = {1.0, 2.0, 2.0, 1.0}, nanc[4] = {1.0, 0.0, 0.0, NAN};
        ++tried; refused += sc_wald_quadratic(0, e2, bad, &st, &pv) != 0;
        ++tried; refused += sc_wald_quadratic(2, e2, bad, &st, &pv) != 0;      // not positive definite
        ++tried; refused += sc_wald_quadratic(2, e2, nanc, &st, &pv) != 0;
        ++tried; refused += sc_wald_quadratic(2, nullptr, bad, &st, &pv) != 0;
        double c1[1] = {1.0}, c2[4] = {1.0, 0.5, 0.5, 1.0}, c2s[4] = {1.0, 2.0, 2.0, 1.0}, c2d[4] = {2.0, 0.0, 0.0, 1.0}, cr;
        ++tried; refused += sc_mvn_maxabs(0, c1, 200, 1, 0.95, 1.0, &cr, &pv) != 0;
        ++tried; refused += sc_mvn_maxabs(1, c1, 50, 1, 0.95, 1.0, &cr, &pv) != 0;          // too few draws
        ++tried; refused += sc_mvn_maxabs(2, c2, 200, 1, 1.5, 1.0, &cr, &pv) != 0;          // level
        ++tried; refused += sc_mvn_maxabs(2, c2s, 200, 1, 0.95, 1.0, &cr, &pv) != 0;        // not positive semi-definite
        ++tried; refused += sc_mvn_maxabs(2, c2d, 200, 1, 0.95, 1.0, &cr, &pv) != 0;        // not a correlation matrix
        ++tried; refused += sc_mvn_maxabs(2, c2, 200, 1, 0.95, -1.0, &cr, &pv) != 0;
        ++tried; refused += sc_mvn_maxabs(2, nullptr, 200, 1, 0.95, 1.0, &cr, &pv) != 0; } }
    { // sc_ipcw_weights: the three weight types, and refusals
      const int nn = 8; double tm[8] = {1, 2, 2, 3, 4, 5, 6, 7}; int cs[8] = {1, 0, 2, 0, 1, 0, 1, 2}; double X[8] = {0.1, -0.3, 0.5, 0.2, -0.7, 0.9, 0.0, 0.4};
      int stt[8] = {0, 1, 0, 1, 0, 1, 0, 1}; double tz[2] = {2.5, 6.0}, Wd[16], gw[8]; double tbad[1] = {NAN};
      tally(sc_ipcw_weights(nn, tm, cs, 0, 0, nullptr, nullptr, 2, tz, Wd, gw, nullptr));
      tally(sc_ipcw_weights(nn, tm, cs, 1, 0, nullptr, stt, 2, tz, Wd, gw, nullptr));
      tally(sc_ipcw_weights(nn, tm, cs, 2, 1, X, nullptr, 2, tz, Wd, gw, nullptr));
      tally(sc_ipcw_weights(nn, tm, cs, 2, 1, X, stt, 2, tz, Wd, gw, nullptr));
      int allev[8] = {1, 1, 2, 1, 1, 1, 2, 1};
      tally(sc_ipcw_weights(nn, tm, allev, 2, 1, X, nullptr, 2, tz, Wd, gw, nullptr));
      ++tried; refused += sc_ipcw_weights(0, tm, cs, 0, 0, nullptr, nullptr, 2, tz, Wd, gw, nullptr) != 0;
      ++tried; refused += sc_ipcw_weights(nn, tm, cs, 3, 0, nullptr, nullptr, 2, tz, Wd, gw, nullptr) != 0;
      ++tried; refused += sc_ipcw_weights(nn, tm, cs, 2, 0, nullptr, nullptr, 2, tz, Wd, gw, nullptr) != 0;
      ++tried; refused += sc_ipcw_weights(nn, tm, cs, 1, 0, nullptr, nullptr, 2, tz, Wd, gw, nullptr) != 0;
      ++tried; refused += sc_ipcw_weights(nn, tm, cs, 0, 0, nullptr, nullptr, 1, tbad, Wd, gw, nullptr) != 0;
      ++tried; refused += sc_ipcw_weights(nn, tm, cs, 0, 0, nullptr, nullptr, 2, tz, nullptr, gw, nullptr) != 0; }
    { // sc_aiptw_cif: valid calls (with and without augmentation, both left-limit conventions, explicit hazard increments) and refusals
      const int n6 = 6, ng = 4; double grid[4] = {0, 1, 2, 3}, tau[1] = {2.0}; double tm[6] = {1, 2, 3, 1, 2, 3}; int st6[6] = {1, 0, 1, 1, 0, 1};
      int arm[6] = {0, 1, 0, 1, 0, 1}; double e6[6] = {0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
      V Fo(24, 0.1), So(24, 0.9), Go(24, 0.95), Fa6(12, 0.2), dl(24, 0.01); double psi[2], se2[2], df[1], dfs[1], rt[1], lr[1];
      for (int aug = 0; aug <= 1; ++aug) for (int sl = 0; sl <= 1; ++sl) {
        tally(sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, aug, sl, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr));
        tally(sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), dl.data(), aug, sl, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr)); }
      V Gz = Go; Gz[23] = 0.0; V e0(6, 0.5); e0[0] = 0.0; double tbad[1] = {1.5}; int arm_bad[6] = {0, 1, 0, 1, 0, 2}; double dlbad[24]; for (int i = 0; i < 24; ++i) dlbad[i] = -0.5;
      ++tried; refused += sc_aiptw_cif(1, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 1, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, nullptr, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 0, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tbad, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e0.data(), Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm_bad, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Gz.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), dlbad, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 2, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
      ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, nullptr, se2, df, dfs, rt, lr) != 0;
      { // target populations, estimated treatment model, clusters
        double Pm[12] = {0.6, 0.4, 0.3, 0.7, 0.5, 0.5, 0.2, 0.8, 0.7, 0.3, 0.4, 0.6}, Xm[12] = {1, 0.1, 1, 0.9, 1, 0.4, 1, 1.2, 1, 0.3, 1, 0.7}, wm[6], hm[6]; int cl6[6] = {0, 0, 1, 1, 2, 2}, clb[6] = {0, -1, 0, 0, 0, 0};
        for (int g = 0; g < 4; ++g) { tally(sc_balancing_weights(n6, 2, Pm, arm, g, 1, 0, wm, hm, nullptr));
          tally(sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 2, g % 2 ? Xm : nullptr, Pm, g, 1, wm, g < 2 ? cl6 : nullptr, psi, se2, df, dfs, rt, lr)); }
        ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 2, Xm, nullptr, 2, 0, wm, nullptr, psi, se2, df, dfs, rt, lr) != 0;
        ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 2, Xm, Pm, 5, 0, wm, nullptr, psi, se2, df, dfs, rt, lr) != 0;
        ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 2, Xm, Pm, 1, 2, wm, nullptr, psi, se2, df, dfs, rt, lr) != 0;
        ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, clb, psi, se2, df, dfs, rt, lr) != 0; }
      { // case weights, event times between grid times, censoring times off the grid
        double cwv[6] = {1, 2, 1, 3, 1, 2}, cwneg[6] = {1, -2, 1, 3, 1, 2}, cwz[6] = {0, 0, 0, 0, 0, 0}; double tm2[6] = {1, 2, 2.5, 1, 2, 3}, tm3[6] = {1, 1.5, 3, 1, 2, 3};
        for (int aug = 0; aug <= 1; ++aug) {
          tally(sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, aug, 1, cwv, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr));
          tally(sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm2, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, aug, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr)); }
        ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, cwneg, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
        ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, cwz, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0;
        ++tried; refused += sc_aiptw_cif(n6, 2, 1, ng, grid, tau, tm3, st6, 1, arm, e6, Fo.data(), So.data(), Go.data(), Fa6.data(), nullptr, 1, 1, nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr, psi, se2, df, dfs, rt, lr) != 0; } }
    ++tried; refused += sc_kaplan_meier(0, t.data(), s.data(), nullptr, o.data(), o.data(), o.data(), o.data(), o.data(), &m) != 0;
    ++tried; refused += sc_kaplan_meier(n, nullptr, s.data(), nullptr, o.data(), o.data(), o.data(), o.data(), o.data(), &m) != 0;
    ++tried; refused += sc_kaplan_meier(n, tneg.data(), s.data(), nullptr, o.data(), o.data(), o.data(), o.data(), o.data(), &m) != 0;
    ++tried; refused += sc_kaplan_meier(n, tnan.data(), s.data(), nullptr, o.data(), o.data(), o.data(), o.data(), o.data(), &m) != 0;
    V b(1), v(1); ++tried; refused += sc_coxph(n, 1, tnan.data(), s.data(), t.data(), nullptr, 0, 10, 1e-8, b.data(), v.data(), &info) != 0;
    I c(n, 0); ++tried; refused += sc_finegray(n, 1, t.data(), c.data(), t.data(), 1, 10, 1e-8, b.data(), v.data(), v.data(), &info) != 0;
    { // csc offsets: non-finite -> -2; offset with the Fine-Gray model -> -8 (reserved)
      V xx(n, 1.0), ob(n, 0.0), o4(4), cf(8); I cc(n, 1); int mm = 0; V ot(n), cif2(static_cast<size_t>(2) * n * 2), bb(2, 0.1);
      V onan(n, 0.0); onan[3] = NAN;
      V onn(2, 0.0); onn[1] = NAN;   // offset_new has n_new = 2 entries
      V badt = {1.0, NAN};          // requested times: non-finite or missing
      ++tried; refused += sc_csc_cif(n, 1, t.data(), cc.data(), xx.data(), nullptr, nullptr, 2, bb.data(), 0, 2, xx.data(), nullptr, nullptr, 0, 2, badt.data(), ot.data(), cif2.data(), &mm, nullptr) != 0;
      ++tried; refused += sc_csc_cif(n, 1, t.data(), cc.data(), xx.data(), nullptr, nullptr, 2, bb.data(), 0, 2, xx.data(), nullptr, nullptr, 0, 2, nullptr, ot.data(), cif2.data(), &mm, nullptr) != 0;
      ++tried; refused += sc_csc_cif(n, 1, t.data(), cc.data(), xx.data(), onan.data(), nullptr, 2, bb.data(), 0, 2, xx.data(), nullptr, nullptr, 0, 0, nullptr, ot.data(), cif2.data(), &mm, nullptr) != 0;
      ++tried; refused += sc_csc_cif(n, 1, t.data(), cc.data(), xx.data(), nullptr, nullptr, 2, bb.data(), 0, 2, xx.data(), onn.data(), nullptr, 0, 0, nullptr, ot.data(), cif2.data(), &mm, nullptr) != 0;
      V tms = {0.5}; V e1(2), s1(2), l1(2), h1(2); int ok = 0;
      ++tried; refused += sc_cif_bootstrap(0, n, 1, t.data(), cc.data(), xx.data(), ob.data(), nullptr, 2, 1, 1, 1, 1, 2, xx.data(), nullptr, nullptr, 0, 1, tms.data(), 2, 1, 0.95, e1.data(), s1.data(), l1.data(), h1.data(), &ok) != 0;
    }
    { // non-finite offset (ADR-011): refused by all four offset-carrying Cox functions
      V onan(n, 0.0), oinf(n, 0.0); onan[4] = NAN; oinf[7] = INFINITY; V xx(n); for (int i = 0; i < n; ++i) xx[i] = i % 3;
      V mt(n), xb(n), U(n);
      { V et; for (int i = 0; i < n; ++i) if (s[i] != 0) et.push_back(t[i]);
        std::sort(et.begin(), et.end()); et.erase(std::unique(et.begin(), et.end()), et.end());
        const int me = static_cast<int>(et.size());
        V Bt(n, 1.0), ll(1), late(et), U2(2 * n), b2(2, 0.1); I ok(1), st = {0, 1}, zero = {0}, out = {5}, back = {1, 0}, ks(n); int mm = 0;
        for (int j = 0; j < me; ++j) Bt[j] = j;
        auto call = [&](const double* B, const I& a, const I& s_, const I& bc, int th, const double* off) {
          return sc_coxph_tv_batch(n, 1, nullptr, t.data(), s.data(), nullptr, xx.data(), nullptr, off, 0, 10, 1e-8, me, et.data(), 1, B, 1, a.data(),
                                   s_.data(), bc.data(), th, ll.data(), ok.data(), nullptr, nullptr); };
        ++tried; refused += call(nullptr, st, zero, zero, 1, nullptr) != 0;
        ++tried; refused += call(Bt.data(), back, zero, zero, 1, nullptr) != 0;
        ++tried; refused += call(Bt.data(), st, out, zero, 1, nullptr) != 0;
        ++tried; refused += call(Bt.data(), st, zero, out, 1, nullptr) != 0;
        ++tried; refused += call(Bt.data(), st, zero, zero, 0, nullptr) != 0;
        ++tried; refused += call(Bt.data(), st, zero, zero, 1, onan.data()) != 0;
        for (double& v : late) v += 1.0;                                       // events at times that are not in et
        std::reverse(et.begin(), et.end());
        if (me < 2) et[0] = NAN;
        for (const V& e : {late, et}) {
          ++tried; refused += sc_coxph_tv_batch(n, 1, nullptr, t.data(), s.data(), nullptr, xx.data(), nullptr, nullptr, 0, 10, 1e-8, me, e.data(), 1, Bt.data(), 1,
                                                st.data(), zero.data(), zero.data(), 1, ll.data(), ok.data(), nullptr, nullptr) != 0;
          ++tried; refused += sc_coxph_tv_score(n, 1, nullptr, t.data(), s.data(), nullptr, xx.data(), nullptr, nullptr, 0, me, e.data(), 1, Bt.data(), 1, zero.data(),
                                                zero.data(), b2.data(), U2.data()) != 0;
          ++tried; refused += sc_coxph_tv_baseline(n, 1, nullptr, t.data(), s.data(), nullptr, xx.data(), nullptr, nullptr, 0, me, e.data(), 1, Bt.data(), 1, zero.data(),
                                                   zero.data(), b2.data(), mt.data(), xb.data(), ks.data(), &mm) != 0;
        } }
      ++tried; refused += sc_coxph_ext(n, 1, nullptr, t.data(), s.data(), nullptr, xx.data(), nullptr, onan.data(), 0, 10, 1e-8, b.data(), v.data(), &info) != 0;
      ++tried; refused += sc_coxph_ext(n, 1, nullptr, t.data(), s.data(), nullptr, xx.data(), nullptr, oinf.data(), 1, 10, 1e-8, b.data(), v.data(), &info) != 0;
      V ot(n), ch(n); I os(n);
      ++tried; refused += sc_coxph_ext_baseline(n, 1, nullptr, t.data(), s.data(), nullptr, xx.data(), nullptr, onan.data(), 0, b.data(), nullptr, ot.data(), ch.data(), os.data(), &m) != 0;
      ++tried; refused += sc_coxph_resid(n, 1, nullptr, t.data(), s.data(), nullptr, xx.data(), nullptr, oinf.data(), 0, b.data(), mt.data(), xb.data()) != 0;
      ++tried; refused += sc_coxph_score(n, 1, nullptr, t.data(), s.data(), nullptr, xx.data(), nullptr, onan.data(), 0, b.data(), U.data()) != 0;
    }
    V L(n, 1.0), R(n, 0.5), lo(n), hi(n), ms(n), dd(2); I a(n), bb(n), ii(2); int J;
    ++tried; refused += sc_turnbull(n, L.data(), R.data(), nullptr, 100, 1e-8, &J, lo.data(), hi.data(), ms.data(), a.data(), bb.data(), dd.data(), ii.data()) != 0;
    I cl(n, 0); V e(2), vv(4), tk(n), hk(n), sh(1), rt(1); int Ko;
    ++tried; refused += sc_cox_frailty(n, 1, t.data(), s.data(), t.data(), nullptr, cl.data(), 5, nullptr, 10, 1e-8, e.data(), vv.data(), &info, &Ko, tk.data(), hk.data(), sh.data(), rt.data()) != 0;
    { V stb(n, 0.0), wb(n, 1.0), wneg(n, 1.0); stb[0] = t[0] + 1.0; wneg[0] = -1.0; V w2(n, 0.5); w2[1] = std::nan("");
      ++tried; refused += sc_cox_frailty_ext(n, 1, stb.data(), t.data(), s.data(), nullptr, t.data(), nullptr, cl.data(), 5, e.data(), 10, 1e-8, e.data(), vv.data(), &info, &Ko, tk.data(), hk.data(), sh.data(), rt.data()) != 0;   // start after time
      ++tried; refused += sc_cox_frailty_ext(n, 1, nullptr, t.data(), s.data(), wneg.data(), t.data(), nullptr, cl.data(), 5, e.data(), 10, 1e-8, e.data(), vv.data(), &info, &Ko, tk.data(), hk.data(), sh.data(), rt.data()) != 0;   // negative weight
      ++tried; refused += sc_cox_frailty_ext(n, 1, nullptr, t.data(), s.data(), w2.data(), t.data(), nullptr, cl.data(), 5, e.data(), 10, 1e-8, e.data(), vv.data(), &info, &Ko, tk.data(), hk.data(), sh.data(), rt.data()) != 0; }   // a weight that is not finite
    { I sg(n, 0), sbad(n, 0), sk(n), cd(n, 1), c0(n, 0), cneg(n, 1), cbad(n, 0), z0(n, 0); sbad[2] = 7; cneg[1] = -1; cbad[4] = 9; V t0(n, 1.0), ini2(2, 0.0), xb2(n, 1.0); t0[3] = 0.0; xb2[5] = std::nan("");
      V late(n, 2.0);
      auto fs = [&](const double* a, const double* tt, const int* ss, const int* g, int ng) {
        ++tried; refused += sc_cox_frailty_strata(n, 1, a, tt, ss, nullptr, t.data(), nullptr, cl.data(), 1, g, ng, ini2.data(), 10, 1e-8, e.data(), vv.data(), &info, &Ko, tk.data(), hk.data(), sk.data(), sh.data(), rt.data()) != 0; };
      fs(nullptr, t.data(), s.data(), sbad.data(), 2);          // a stratum code outside 0..n_strata-1
      fs(nullptr, t.data(), s.data(), sg.data(), 0);            // no stratum
      fs(nullptr, t.data(), s.data(), nullptr, 1);              // strata missing
      fs(nullptr, t0.data(), s.data(), sg.data(), 1);           // a time that is not positive
      fs(late.data(), t.data(), s.data(), sg.data(), 1);        // start after time
      fs(nullptr, t.data(), z0.data(), sg.data(), 1);           // no event
      fs(nullptr, t.data(), nullptr, sg.data(), 1);             // status missing
      auto ff = [&](const double* tt, const int* code, int cause, const double* x, const int* clu, int nc, const double* in) {
        ++tried; refused += sc_fg_frailty(n, 1, tt, code, cause, x, clu, nc, in, 10, 1e-8, e.data(), vv.data(), &info, &Ko, tk.data(), hk.data(), sh.data(), rt.data()) != 0; };
      ff(t.data(), cd.data(), 0, t.data(), cl.data(), 1, ini2.data());      // cause below 1
      ff(t.data(), cd.data(), 2, t.data(), cl.data(), 1, ini2.data());      // no event of the cause
      ff(t.data(), c0.data(), 1, t.data(), cl.data(), 1, ini2.data());      // no event at all
      ff(t.data(), cneg.data(), 1, t.data(), cl.data(), 1, ini2.data());    // negative code
      ff(t0.data(), cd.data(), 1, t.data(), cl.data(), 1, ini2.data());     // a time that is not positive
      ff(t.data(), cd.data(), 1, xb2.data(), cl.data(), 1, ini2.data());    // a covariate that is not finite
      ff(t.data(), cd.data(), 1, t.data(), cbad.data(), 1, ini2.data());    // a cluster code out of range
      ff(t.data(), cd.data(), 1, t.data(), cl.data(), 0, ini2.data());      // no cluster
      ff(t.data(), cd.data(), 1, t.data(), cl.data(), 1, nullptr); }        // no starting values
    I bad = {9}; I af = {0}; V av = {0}; I nk = {0}; V th(8), var(64), dg(5);
    ++tried; refused += sc_directcif_fit(n, 0, 1, t.data(), s.data(), nullptr, af.data(), av.data(), bad.data(), nk.data(), nullptr, 0, nullptr, 10, 1e-8, th.data(), var.data(), &info, dg.data()) != 0;
  }
  { const int n = 10; V t(n, 1.0), r(n, 0.2), o(23 * 2), o6(8); I c(n, 1), ref(2);
    { // case weights and clusters (docs/ASSESS_WEIGHTS_CLUSTER.md): valid calls, then refusals
      V wbad(n, 1.0), wzero(n, 0.0), wok(n, 2.0), pp2(n, 0.2); I cl(n), clbad(n, 0); for (int i = 0; i < n; ++i) cl[i] = i / 3;
      wbad[3] = -1.0; clbad[4] = n; V tt1 = {1.0}; (void)tt1;
      V o1(23), ob(9); I rf(1); V a1(n + 1), a2(n + 1), a3(n + 1); int mm = 0; V thr1 = {0.1, 0.3}, nb1(2), nb2(2), obs1(n), ic1(3);
      tally(sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 7, wok.data(), cl.data(), 0, 0, nullptr, nullptr));
      tally(sc_assess_integrated(n, t.data(), c.data(), 1, 2, V{0.5, 1.0}.data(), 1, V(2 * n, 0.2).data(), 1.96, ob.data(), rf.data(), nullptr, wok.data(), cl.data(), 0, 0, nullptr, nullptr));
      {   // the estimation of the censoring distribution: valid and invalid specifications
        V Wm(n, 1.0), Xc(2 * n), Xnan(2 * n, 0.5); I sg(n, 0), sgbad(n, 0); for (int i = 0; i < n; ++i) { Xc[2 * i] = 0.1 * (i % 7); Xc[2 * i + 1] = (i % 2); sg[i] = i % 2; }
        sgbad[1] = -1; Xnan[3] = std::nan("");
        tally(sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 3, wok.data(), cl.data(), 1, 0, nullptr, nullptr));
        tally(sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), Wm.data(), 3, nullptr, nullptr, 2, 0, nullptr, sg.data()));
        tally(sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), Wm.data(), 3, wok.data(), cl.data(), 3, 2, Xc.data(), nullptr));
        tally(sc_assess_integrated(n, t.data(), c.data(), 1, 2, V{0.5, 1.0}.data(), 1, V(2 * n, 0.2).data(), 1.96, ob.data(), rf.data(), V(2 * n, 1.0).data(), nullptr, nullptr, 3, 2, Xc.data(), sg.data()));
        const int bad[][2] = {{4, 0}, {-1, 0}, {1, 1}, {2, 0}, {3, 0}};          // type, with W (1) or without (0)
        for (const auto& b : bad)
          { ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), b[1] ? Wm.data() : nullptr, 3, nullptr, nullptr, b[0], 2, Xc.data(), nullptr) != 0; }
        ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), Wm.data(), 3, nullptr, nullptr, 2, 0, nullptr, sgbad.data()) != 0;
        ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), Wm.data(), 3, nullptr, nullptr, 3, 2, Xnan.data(), nullptr) != 0;
        ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 32, nullptr, nullptr, 0, 0, nullptr, nullptr) != 0;
        ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), Wm.data(), 3, nullptr, nullptr, 3, 2, Xc.data(), sgbad.data()) != 0;
      }
      tally(sc_concordance(n, t.data(), c.data(), 1, pp2.data(), 1e300, 0, 1.96, o6.data(), nullptr, nullptr, wok.data(), cl.data()));
      tally(sc_roc(n, t.data(), c.data(), 1, pp2.data(), 1.0, nullptr, &mm, a1.data(), a2.data(), a3.data(), wok.data()));
      tally(sc_net_benefit(n, t.data(), c.data(), 1, pp2.data(), 1.0, 2, thr1.data(), nb1.data(), nb2.data(), wok.data()));
      tally(sc_smooth_calibration(n, t.data(), c.data(), 1, pp2.data(), 1.0, obs1.data(), ic1.data(), wok.data(), 0, nullptr, nullptr));
      { V gg = {0.1, 0.3, 0.6}, go(3); tally(sc_smooth_calibration(n, t.data(), c.data(), 1, pp2.data(), 1.0, obs1.data(), ic1.data(), wok.data(), 3, gg.data(), go.data()));
        ++tried; refused += sc_smooth_calibration(n, t.data(), c.data(), 1, pp2.data(), 1.0, obs1.data(), ic1.data(), wok.data(), 3, nullptr, go.data()) != 0;
        ++tried; refused += sc_smooth_calibration(n, t.data(), c.data(), 1, pp2.data(), 1.0, obs1.data(), ic1.data(), nullptr, -1, gg.data(), go.data()) != 0; }
      ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 7, wbad.data(), nullptr, 0, 0, nullptr, nullptr) != 0;
      ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 7, wzero.data(), nullptr, 0, 0, nullptr, nullptr) != 0;
      ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 7, nullptr, clbad.data(), 0, 0, nullptr, nullptr) != 0;
      ++tried; refused += sc_concordance(n, t.data(), c.data(), 1, pp2.data(), 1e300, 0, 1.96, o6.data(), nullptr, nullptr, wbad.data(), nullptr) != 0;
      ++tried; refused += sc_roc(n, t.data(), c.data(), 1, pp2.data(), 1.0, nullptr, &mm, a1.data(), a2.data(), a3.data(), wbad.data()) != 0;
      ++tried; refused += sc_net_benefit(n, t.data(), c.data(), 1, pp2.data(), 1.0, 2, thr1.data(), nb1.data(), nb2.data(), wzero.data()) != 0;
      ++tried; refused += sc_smooth_calibration(n, t.data(), c.data(), 1, pp2.data(), 1.0, obs1.data(), ic1.data(), wbad.data(), 0, nullptr, nullptr) != 0;
      { V po(4), pg = {0.2, 0.9}, pgo(2);
        tally(sc_pseudo_calibration(n, t.data(), c.data(), 1, pp2.data(), 1.0, 0.1, obs1.data(), nullptr, po.data(), 2, pg.data(), pgo.data()));
        ++tried; refused += sc_pseudo_calibration(n, t.data(), c.data(), 1, pp2.data(), 1.0, 0.1, nullptr, nullptr, nullptr, 0, nullptr, nullptr) != 0;
        ++tried; refused += sc_pseudo_calibration(n, t.data(), c.data(), 1, pp2.data(), 1.0, 0.1, nullptr, nullptr, po.data(), 2, nullptr, pgo.data()) != 0; }
      ++tried; refused += sc_assess_integrated(n, t.data(), c.data(), 1, 2, V{0.5, 1.0}.data(), 1, V(2 * n, 0.2).data(), 1.96, ob.data(), rf.data(), nullptr, wbad.data(), nullptr, 0, 0, nullptr, nullptr) != 0;
    }
    ++tried; refused += sc_assess(0, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 7, nullptr, nullptr, 0, 0, nullptr, nullptr) != 0;
    ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 0, nullptr, nullptr, 0, 0, nullptr, nullptr) != 0;      // empty mask
    ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 8, nullptr, nullptr, 0, 0, nullptr, nullptr) != 0;      // unknown bit
    ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 7, nullptr, nullptr, 2, 0, nullptr, nullptr) != 0;      // unknown cens_se
    ++tried; refused += sc_assess(n, t.data(), c.data(), 1, 1, t.data(), 1, r.data(), 10, 1.96, o.data(), ref.data(), nullptr, 7, nullptr, nullptr, -1, 0, nullptr, nullptr) != 0;
    ++tried; refused += sc_concordance(n, t.data(), c.data(), 1, nullptr, 1e300, 0, 1.96, o6.data(), nullptr, nullptr, nullptr, nullptr) != 0;
    { V gw(n, 0.8), pp3(n, 0.2);
      ++tried; refused += sc_concordance(n, t.data(), c.data(), 1, pp3.data(), 1e300, 4, 1.96, o6.data(), nullptr, nullptr, nullptr, nullptr) != 0;   // unknown bit
      ++tried; refused += sc_concordance(n, t.data(), c.data(), 1, pp3.data(), 1e300, -1, 1.96, o6.data(), nullptr, nullptr, nullptr, nullptr) != 0;
      ++tried; refused += sc_concordance(n, t.data(), c.data(), 1, pp3.data(), 1e300, 3, 1.96, o6.data(), nullptr, gw.data(), nullptr, nullptr) != 0; }   // eq. 3.4 with gown
    { V pp(n, 0.2), a1(n + 1), a2(n + 1), a3(n + 1); int mm; V tz0 = {0.0};
      ++tried; refused += sc_roc(n, t.data(), c.data(), 1, nullptr, 1.0, nullptr, &mm, a1.data(), a2.data(), a3.data(), nullptr) != 0;
      ++tried; refused += sc_roc(n, t.data(), c.data(), 0, pp.data(), 1.0, nullptr, &mm, a1.data(), a2.data(), a3.data(), nullptr) != 0;
      ++tried; refused += sc_roc(n, t.data(), c.data(), 1, pp.data(), 0.0, nullptr, &mm, a1.data(), a2.data(), a3.data(), nullptr) != 0; }
    { V tt = {1.0, 2.0}, rr(2 * n, 0.2), oo(9); I rf(1); V tdec = {2.0, 1.0}, tz = {0.0, 1.0};
      ++tried; refused += sc_assess_integrated(n, t.data(), c.data(), 1, 1, tt.data(), 1, rr.data(), 1.96, oo.data(), rf.data(), nullptr, nullptr, nullptr, 0, 0, nullptr, nullptr) != 0;
      ++tried; refused += sc_assess_integrated(n, t.data(), c.data(), 1, 2, tdec.data(), 1, rr.data(), 1.96, oo.data(), rf.data(), nullptr, nullptr, nullptr, 0, 0, nullptr, nullptr) != 0;
      ++tried; refused += sc_assess_integrated(n, t.data(), c.data(), 1, 2, tz.data(), 1, rr.data(), 1.96, oo.data(), rf.data(), nullptr, nullptr, nullptr, 0, 0, nullptr, nullptr) != 0;
      ++tried; refused += sc_assess_integrated(0, t.data(), c.data(), 1, 2, tt.data(), 1, rr.data(), 1.96, oo.data(), rf.data(), nullptr, nullptr, nullptr, 0, 0, nullptr, nullptr) != 0; }
  }
  // ---- R8c: permutation tests, multiclass AUC, power, further cut-offs and ROC curves with covariates; invalid inputs refused
  { const int n = 30; I y(n), y3(n), s(n), st(n); V x(n), x2(n), pos(n), w(n, 1.0), Z(2 * n), P(3 * n), tm(n), X(n);
    for (int i = 0; i < n; ++i) { y[i] = i % 3 == 0; y3[i] = i % 3; s[i] = i % 2; st[i] = i % 4 != 0; x[i] = (i * 7) % 11 * 0.3 + (y[i] ? 0.6 : 0.0);
      x2[i] = (i * 5) % 13 * 0.2 + 0.1 * y[i]; pos[i] = x[i] + 0.5; w[i] = 1.0 + i % 2; X[i] = (i % 7) * 0.4; Z[2 * i] = 1.0; Z[2 * i + 1] = X[i];
      tm[i] = 0.3 + (i * 11) % 17 * 0.25; for (int k = 0; k < 3; ++k) P[3 * i + k] = 0.1 + ((i + k) % 5) * 0.2 + (k == y3[i] ? 0.5 : 0.0); }
    V perm(100), a(9), Zn = {1.0, 0.0, 1.0, 1.0}, fpr = {0.0, 0.2, 0.5, 1.0}, t = {0.25, 0.5, 0.75}, sens(32), auc(4), beta(8), sig(2), ab(4), pl(n), tt = {1.0, 2.0}, Xn = {0.0, 1.0}, al(4);
    double stat, pv, M; V xbad(x); xbad[1] = NAN; I none(n, 0), sbad(s); sbad[0] = -1; V wneg(w); wneg[0] = -1;
    for (int paired = 0; paired < 2; ++paired) { tally(sc_roc_venkatraman(n, y.data(), x.data(), n, y.data(), x2.data(), paired, 0, 100, 5, &stat, &pv, perm.data()));
      tally(sc_roc_venkatraman(n, y.data(), x.data(), n, y.data(), x2.data(), paired, 0, 100, 5, &stat, &pv, nullptr)); }
    tally(sc_roc_venkatraman(n, y.data(), x.data(), n, y.data(), x2.data(), 1, 1, 100, 5, &stat, &pv, nullptr));
    ++tried; refused += sc_roc_venkatraman(n, none.data(), x.data(), n, y.data(), x2.data(), 1, 0, 100, 5, &stat, &pv, nullptr) != 0;
    ++tried; refused += sc_roc_venkatraman(n, y.data(), xbad.data(), n, y.data(), x2.data(), 1, 0, 100, 5, &stat, &pv, nullptr) != 0;
    tally(sc_roc_multiclass(n, 3, y3.data(), 3, P.data(), nullptr, a.data(), &M));
    tally(sc_roc_multiclass(n, 3, y3.data(), 1, x.data(), w.data(), a.data(), &M));
    ++tried; refused += sc_roc_multiclass(n, 3, y.data(), 1, x.data(), nullptr, a.data(), &M) != 0;   // a class without subjects
    ++tried; refused += sc_roc_multiclass(n, 3, y3.data(), 2, P.data(), nullptr, a.data(), &M) != 0;
    ++tried; refused += sc_roc_multiclass(n, 3, y3.data(), 1, x.data(), wneg.data(), a.data(), &M) != 0;
    {
      std::vector<int> mp(6);
      std::vector<double> se1(static_cast<std::size_t>(2 * n + 3)), sp1(se1.size()), se2(2 * se1.size()), sp2(se2.size());   // exactly the room stated in survcore.h
      tally(sc_roc_pairs(n, 3, y3.data(), 3, P.data(), nullptr, mp.data(), se2.data(), sp2.data()));
      tally(sc_roc_pairs(n, 3, y3.data(), 1, x.data(), w.data(), mp.data(), se1.data(), sp1.data()));
      ++tried; refused += sc_roc_pairs(n, 3, y.data(), 1, x.data(), nullptr, mp.data(), se1.data(), sp1.data()) != 0;
      ++tried; refused += sc_roc_pairs(n, 3, y3.data(), 2, P.data(), nullptr, mp.data(), se2.data(), sp2.data()) != 0;
      ++tried; refused += sc_roc_pairs(n, 3, y3.data(), 1, x.data(), wneg.data(), mp.data(), se1.data(), sp1.data()) != 0;
      ++tried; refused += sc_roc_pairs(n, 3, y3.data(), 1, x.data(), nullptr, nullptr, se1.data(), sp1.data()) != 0;
    }
    V po(8);
    for (int design = 0; design < 3; ++design) for (int method = 0; method < 2; ++method) for (int index = 0; index < 3; ++index) for (int solve = 0; solve < 3; ++solve) {
      V par = {index == 1 ? 0.06 : (index == 2 ? 0.5 : 0.7), index == 1 ? 0.12 : (index == 2 ? 0.8 : 0.85), 1.0, 1.2, 1.5, 0.05, 2.0, 0.8, 60.0,
               index == 2 ? 0.2 : 0.0, index == 1 ? 0.2 : 1.0, 0.4, 0.5};
      if (method == 0 && (index != 0 || design == 2)) { ++tried; refused += sc_roc_power(design, method, index, solve, par.data(), 13, po.data()) != 0; }
      else tally(sc_roc_power(design, method, index, solve, par.data(), 13, po.data())); }
    { V par = {0.7, 0.7, 1.0, 1.0, 1.0, 0.05, 2.0, 0.8, 0.0, 0.0, 1.0, 0.0, 0.0};
      ++tried; refused += sc_roc_power(0, 1, 0, 0, par.data(), 13, po.data()) != 0;
      ++tried; refused += sc_roc_power(0, 1, 0, 0, par.data(), 12, po.data()) != 0; }
    V co(8); double chi;
    for (int method = 0; method < 3; ++method) tally(sc_roc_cutpoint(n, y.data(), pos.data(), method, co.data()));
    ++tried; refused += sc_roc_cutpoint(n, none.data(), pos.data(), 0, co.data()) != 0;
    ++tried; refused += sc_roc_cutpoint(n, y.data(), pos.data(), 3, co.data()) != 0;
    { V se = {0.0, 0.4, 0.8, 1.0}, sp = {1.0, 0.9, 0.5, 0.0}, prm = {0.3, 1.0, 0.6, 10.0, 20.0, 0.05}; int idx;
      for (int c = 6; c <= 16; ++c) tally(sc_roc_cutoff(4, se.data(), sp.data(), c, prm.data(), &idx, &chi));
      ++tried; refused += sc_roc_cutoff(4, se.data(), sp.data(), 17, prm.data(), &idx, &chi) != 0; }
    tally(sc_roc_pmin_adjust(9.0, 0.05, &pv)); tally(sc_roc_pmin_adjust(0.2, 0.05, &pv));
    ++tried; refused += sc_roc_pmin_adjust(-1.0, 0.05, &pv) != 0;
    for (int e = 0; e < 2; ++e) {
      tally(sc_rocreg_induced(n, y.data(), x.data(), 2, Z.data(), e, 2, Zn.data(), 4, fpr.data(), beta.data(), sig.data(), sens.data(), auc.data(), ab.data()));
      for (int link = 0; link < 2; ++link) { int it;
        tally(sc_rocreg_glm(n, y.data(), x.data(), 2, Z.data(), e, link, 3, t.data(), 2, Zn.data(), 4, fpr.data(), beta.data(), sens.data(), auc.data(), &it)); } }
    for (int method = 0; method < 3; ++method) tally(sc_roc_adjusted(n, y.data(), x.data(), 2, Z.data(), s.data(), method, 4, fpr.data(), sens.data(), auc.data(), pl.data()));
    tally(sc_roc_adjusted(n, y.data(), x.data(), 2, Z.data(), s.data(), 0, 4, fpr.data(), sens.data(), auc.data(), nullptr));
    ++tried; refused += sc_roc_adjusted(n, y.data(), x.data(), 2, Z.data(), sbad.data(), 0, 4, fpr.data(), sens.data(), auc.data(), nullptr) != 0;
    ++tried; refused += sc_rocreg_induced(n, none.data(), x.data(), 2, Z.data(), 0, 2, Zn.data(), 4, fpr.data(), beta.data(), sig.data(), sens.data(), auc.data(), ab.data()) != 0;
    for (int def = 0; def < 2; ++def) {
      tally(sc_rocreg_surv(n, tm.data(), st.data(), x.data(), 1, X.data(), def, 2, tt.data(), 2, Xn.data(), 4, fpr.data(), beta.data(), al.data(), sens.data(), auc.data()));
      tally(sc_rocreg_surv(n, tm.data(), st.data(), x.data(), 0, nullptr, def, 2, tt.data(), 1, nullptr, 4, fpr.data(), beta.data(), al.data(), sens.data(), auc.data())); }
    ++tried; refused += sc_rocreg_surv(n, tm.data(), none.data(), x.data(), 1, X.data(), 0, 2, tt.data(), 2, Xn.data(), 4, fpr.data(), beta.data(), al.data(), sens.data(), auc.data()) != 0;
  }
  // ---- sc_roc_binary / sc_roc_cutoff (R8c): valid calls with ties, weights, clusters; invalid inputs refused
  { const int n = 12; I y(n), cl(n); V x(2 * n), w(n, 1.0), th(2 * (n + 1)), se(2 * (n + 1)), sp(2 * (n + 1)), au(2), cv(4); I m(2);
    for (int i = 0; i < n; ++i) { y[i] = i % 3 == 0; x[i] = (i % 4) * 0.5; x[n + i] = i; w[i] = 1.0 + i % 2; cl[i] = i / 2; }
    tally(sc_roc_binary(n, y.data(), 2, x.data(), nullptr, nullptr, m.data(), th.data(), se.data(), sp.data(), au.data(), cv.data()));
    tally(sc_roc_binary(n, y.data(), 2, x.data(), w.data(), cl.data(), m.data(), th.data(), se.data(), sp.data(), au.data(), cv.data()));
    V prm = {0.3, 1.0, 0.8}; int idx; double val;
    for (int c : {0, 1, 2, 3, 4, 5}) tally(sc_roc_cutoff(m[0], se.data(), sp.data(), c, prm.data(), &idx, &val));
    I ybad(y); ybad[1] = 2; I yall(n, 1); V xnan(x); xnan[3] = NAN; V wneg(w); wneg[0] = -1; I clbad(cl); clbad[2] = n;
    ++tried; refused += sc_roc_binary(n, ybad.data(), 2, x.data(), nullptr, nullptr, m.data(), th.data(), se.data(), sp.data(), au.data(), cv.data()) != 0;
    ++tried; refused += sc_roc_binary(n, yall.data(), 2, x.data(), nullptr, nullptr, m.data(), th.data(), se.data(), sp.data(), au.data(), cv.data()) != 0;
    ++tried; refused += sc_roc_binary(n, y.data(), 2, xnan.data(), nullptr, nullptr, m.data(), th.data(), se.data(), sp.data(), au.data(), cv.data()) != 0;
    ++tried; refused += sc_roc_binary(n, y.data(), 2, x.data(), wneg.data(), nullptr, m.data(), th.data(), se.data(), sp.data(), au.data(), cv.data()) != 0;
    ++tried; refused += sc_roc_binary(n, y.data(), 2, x.data(), nullptr, clbad.data(), m.data(), th.data(), se.data(), sp.data(), au.data(), cv.data()) != 0;
    ++tried; refused += sc_roc_binary(0, y.data(), 2, x.data(), nullptr, nullptr, m.data(), th.data(), se.data(), sp.data(), au.data(), cv.data()) != 0;
    ++tried; refused += sc_roc_binary(n, y.data(), 0, x.data(), nullptr, nullptr, m.data(), th.data(), se.data(), sp.data(), au.data(), cv.data()) != 0;
    ++tried; refused += sc_roc_binary(n, y.data(), 2, x.data(), nullptr, nullptr, m.data(), th.data(), se.data(), sp.data(), au.data(), nullptr) != 0;
    V pbad = {1.5, 1.0, 2.0};
    V czero = {0.3, 0.0, 0.8}; V grid = {0.0, 0.5, 0.9, 1.0}, at(4), gbad = {0.5, 1.5, 0.9, 1.0};
    ++tried; refused += sc_roc_cutoff(m[0], se.data(), sp.data(), 3, czero.data(), &idx, &val) != 0;
    tally(sc_roc_at_spec(m[0], se.data(), sp.data(), 4, grid.data(), at.data()));
    ++tried; refused += sc_roc_at_spec(0, se.data(), sp.data(), 4, grid.data(), at.data()) != 0;
    ++tried; refused += sc_roc_at_spec(m[0], se.data(), sp.data(), 0, grid.data(), at.data()) != 0;
    ++tried; refused += sc_roc_at_spec(m[0], se.data(), sp.data(), 4, gbad.data(), at.data()) != 0;
    ++tried; refused += sc_roc_at_spec(m[0], se.data(), sp.data(), 4, grid.data(), nullptr) != 0;
    { V pa(2);
      for (int f : {0, 1}) { tally(sc_roc_partial(m[0], se.data(), sp.data(), f, 0.8, 1.0, pa.data())); tally(sc_roc_partial(m[0], se.data(), sp.data(), f, 0.0, 1.0, pa.data())); }
      V rev(se.rbegin() + (se.size() - m[0]), se.rend()), senan(se); senan[1] = NAN;
      ++tried; refused += sc_roc_partial(0, se.data(), sp.data(), 0, 0.8, 1.0, pa.data()) != 0;
      ++tried; refused += sc_roc_partial(m[0], se.data(), sp.data(), 2, 0.8, 1.0, pa.data()) != 0;
      ++tried; refused += sc_roc_partial(m[0], se.data(), sp.data(), 0, 0.9, 0.9, pa.data()) != 0;
      ++tried; refused += sc_roc_partial(m[0], se.data(), sp.data(), 0, -0.1, 1.0, pa.data()) != 0;
      ++tried; refused += sc_roc_partial(m[0], se.data(), sp.data(), 0, 0.8, NAN, pa.data()) != 0;
      ++tried; refused += sc_roc_partial(m[0] - 1, se.data(), sp.data(), 0, 0.0, 1.0, pa.data()) != 0;   // does not reach (1, 1)
      ++tried; refused += sc_roc_partial(m[0], rev.data(), sp.data(), 0, 0.8, 1.0, pa.data()) != 0;      // wrong direction
      ++tried; refused += sc_roc_partial(m[0], senan.data(), sp.data(), 0, 0.8, 1.0, pa.data()) != 0;
      ++tried; refused += sc_roc_partial(m[0], se.data(), sp.data(), 0, 0.8, 1.0, nullptr) != 0; }
    { const int sn = 60; V x(sn), xt(sn), th(SC_ROC_SMOOTH_PTS), s1(SC_ROC_SMOOTH_PTS), s0(SC_ROC_SMOOTH_PTS), pp(SC_ROC_SMOOTH_PTS), np(SC_ROC_SMOOTH_PTS), par(8); I y(sn), y0(sn, 0), sm(1);
      for (int i = 0; i < sn; ++i) { y[i] = (i * 7) % 3 == 0; x[i] = ((i * 37) % 53) * 0.1 + 0.8 * y[i]; xt[i] = ((i * 11) % 5) * 1.0; }
      auto sr = [&](const I& yy, const V& xx, int method, double adj, double lev, int cap) {
        return sc_roc_smooth(sn, yy.data(), xx.data(), method, adj, lev, cap, sm.data(), th.data(), s1.data(), s0.data(), pp.data(), np.data(), par.data()); };
      for (int method : {1, 2}) { tally(sr(y, x, method, 1.0, 0.95, SC_ROC_SMOOTH_PTS)); tally(sr(y, xt, method, 0.3, 0.9, SC_ROC_SMOOTH_PTS)); }
      V xsep(sn), xc(sn, 1.0), xn(x); for (int i = 0; i < sn; ++i) xsep[i] = y[i] + 0.001 * i / sn; xn[3] = NAN;
      I yb(y); yb[0] = 2;
      { V fp = {0.0, 0.01, 0.3, 0.99, 1.0}, bs(5), bl(5), bu(5), th2 = {-1e300, 0.4, 2.0, INFINITY}, ko(32), po(5);
        tally(sc_roc_kernel_band(sn, y.data(), x.data(), 1.0, 0.95, 5, fp.data(), bs.data(), bl.data(), bu.data()));
        tally(sc_roc_kernel_points(sn, y.data(), x.data(), 1.0, 0.95, 4, th2.data(), ko.data()));
        for (int f : {0, 1}) { tally(sc_roc_kernel_partial(sn, y.data(), x.data(), 1.0, 0.95, f, 0.8, 1.0, 0.1, po.data()));
          tally(sc_roc_kernel_partial(sn, y.data(), x.data(), 0.05, 0.95, f, 0.0, 1.0, 0.7, po.data())); }
        V fbad = {0.1, 1.5}, tbad = {NAN};
        ++tried; refused += sc_roc_kernel_band(sn, y.data(), x.data(), 1.0, 0.95, 2, fbad.data(), bs.data(), bl.data(), bu.data()) != 0;
        ++tried; refused += sc_roc_kernel_band(sn, y.data(), x.data(), 1.0, 0.95, 0, fp.data(), bs.data(), bl.data(), bu.data()) != 0;
        ++tried; refused += sc_roc_kernel_band(sn, y0.data(), x.data(), 1.0, 0.95, 5, fp.data(), bs.data(), bl.data(), bu.data()) != 0;
        ++tried; refused += sc_roc_kernel_points(sn, y.data(), x.data(), 1.0, 0.95, 1, tbad.data(), ko.data()) != 0;
        ++tried; refused += sc_roc_kernel_points(sn, y.data(), xc.data(), 1.0, 0.95, 4, th2.data(), ko.data()) != 0;
        ++tried; refused += sc_roc_kernel_points(sn, y.data(), x.data(), -1.0, 0.95, 4, th2.data(), ko.data()) != 0;
        ++tried; refused += sc_roc_kernel_partial(sn, y.data(), x.data(), 1.0, 0.95, 2, 0.8, 1.0, 0.1, po.data()) != 0;
        ++tried; refused += sc_roc_kernel_partial(sn, y.data(), x.data(), 1.0, 0.95, 0, 0.9, 0.9, 0.1, po.data()) != 0;
        ++tried; refused += sc_roc_kernel_partial(sn, y.data(), x.data(), 1.0, 0.95, 0, 0.8, 1.0, NAN, po.data()) != 0;
        ++tried; refused += sc_roc_kernel_partial(sn, yb.data(), x.data(), 1.0, 0.95, 0, 0.8, 1.0, 0.1, po.data()) != 0; }
      ++tried; refused += sr(y, x, 3, 1.0, 0.95, SC_ROC_SMOOTH_PTS) != 0;
      ++tried; refused += sr(y, x, 2, 0.0, 0.95, SC_ROC_SMOOTH_PTS) != 0;
      ++tried; refused += sr(y, x, 2, 1.0, 1.0, SC_ROC_SMOOTH_PTS) != 0;
      ++tried; refused += sr(y, x, 2, 1.0, 0.95, 100) != 0;
      ++tried; refused += sr(y0, x, 1, 1.0, 0.95, SC_ROC_SMOOTH_PTS) != 0;
      ++tried; refused += sr(yb, x, 1, 1.0, 0.95, SC_ROC_SMOOTH_PTS) != 0;
      ++tried; refused += sr(y, xn, 1, 1.0, 0.95, SC_ROC_SMOOTH_PTS) != 0;
      ++tried; refused += sr(y, xsep, 1, 1.0, 0.95, SC_ROC_SMOOTH_PTS) != 0;   // complete separation
      ++tried; refused += sr(y, xc, 1, 1.0, 0.95, SC_ROC_SMOOTH_PTS) != 0;     // one category
      ++tried; refused += sr(y, xc, 2, 1.0, 0.95, SC_ROC_SMOOTH_PTS) != 0;     // no spread
      ++tried; refused += sc_roc_smooth(sn, y.data(), x.data(), 1, 1.0, 0.95, SC_ROC_SMOOTH_PTS, sm.data(), th.data(), s1.data(), s0.data(), pp.data(), np.data(), nullptr) != 0; }
    ++tried; refused += sc_roc_cutoff(m[0], se.data(), sp.data(), 6, prm.data(), &idx, &val) != 0;
    ++tried; refused += sc_roc_cutoff(m[0], se.data(), sp.data(), 2, pbad.data(), &idx, &val) != 0;
    ++tried; refused += sc_roc_cutoff(m[0], se.data(), sp.data(), 4, pbad.data(), &idx, &val) != 0;
    ++tried; refused += sc_roc_cutoff(0, se.data(), sp.data(), 0, prm.data(), &idx, &val) != 0;
    ++tried; refused += sc_roc_cutoff(m[0], se.data(), sp.data(), 0, nullptr, &idx, &val) != 0; }
  // ---- sc_roc_id (R8c): the three coefficients, ties, delayed entry, weights, competing events; invalid inputs refused
  { const int n = 30; V tm(n), en(n), x(2 * n), w(n), tt = {1.5, 3.0}; I ca(n);
    for (int i = 0; i < n; ++i) { tm[i] = 0.5 + (i * 7) % 11 * 0.5; en[i] = i % 4 == 0 ? tm[i] * 0.4 : 0.0; ca[i] = i % 5 == 4 ? 2 : i % 2;
      x[i] = (i % 7) * 0.3 - 0.1 * (i % 3); x[n + i] = 1.0; w[i] = i == 3 ? 0.0 : 1.0 + 0.5 * (i % 2); }
    V th(4 * (n + 1)), se(4 * (n + 1)), sp(4 * (n + 1)), au(4), ga(4), et(n), ea(2 * n), eg(2 * n), co(2); I m(4); int ne;
    auto run = [&](const double* e, const I& c, int method, double span, double tau, const double* cw, const V& xx, const V& times) {
      return sc_roc_id(n, e, tm.data(), c.data(), 1, 2, xx.data(), cw, method, span, tau, 2, times.data(), m.data(), th.data(), se.data(),
                       sp.data(), au.data(), ga.data(), &ne, et.data(), ea.data(), eg.data(), co.data()); };
    for (int method = 0; method < 3; ++method)
      for (double span : {0.3, 1.0}) {
        tally(run(nullptr, ca, method, span, 5.0, nullptr, x, tt));
        tally(run(en.data(), ca, method, span, 100.0, w.data(), x, tt));
      }
    for (int method = 0; method < 3; ++method)                // without the values at every event time
      tally(sc_roc_id(n, nullptr, tm.data(), ca.data(), 1, 2, x.data(), nullptr, method, 0.5, 5.0, 2, tt.data(), m.data(), th.data(), se.data(),
                      sp.data(), au.data(), ga.data(), &ne, et.data(), nullptr, nullptr, nullptr));
    V late = {50.0, 60.0};
    tally(run(nullptr, ca, 2, 0.5, 5.0, nullptr, x, late));   // no subject at risk: empty curves
    I cnone(n, 0); V xbad(x); xbad[2] = NAN; V wneg(w); wneg[0] = -1; V enbad(en); enbad[0] = tm[0]; V tz = {0.0, 1.0};
    ++tried; refused += run(nullptr, cnone, 0, 0.0, 5.0, nullptr, x, tt) != 0;
    ++tried; refused += run(nullptr, ca, 3, 0.5, 5.0, nullptr, x, tt) != 0;
    ++tried; refused += run(nullptr, ca, 1, 0.0, 5.0, nullptr, x, tt) != 0;
    ++tried; refused += run(nullptr, ca, 1, 0.01, 5.0, nullptr, x, tt) != 0;
    ++tried; refused += run(nullptr, ca, 2, 1.5, 5.0, nullptr, x, tt) != 0;
    ++tried; refused += run(nullptr, ca, 2, 0.01, 5.0, nullptr, x, tt) != 0;
    ++tried; refused += run(nullptr, ca, 0, 0.0, 0.0, nullptr, x, tt) != 0;
    ++tried; refused += run(nullptr, ca, 0, 0.0, 5.0, wneg.data(), x, tt) != 0;
    ++tried; refused += run(nullptr, ca, 0, 0.0, 5.0, nullptr, xbad, tt) != 0;
    ++tried; refused += run(enbad.data(), ca, 0, 0.0, 5.0, nullptr, x, tt) != 0;
    ++tried; refused += run(nullptr, ca, 0, 0.0, 5.0, nullptr, x, tz) != 0;
    ++tried; refused += sc_roc_id(n, nullptr, tm.data(), ca.data(), 1, 2, x.data(), nullptr, 0, 0.0, 5.0, 2, tt.data(), m.data(), th.data(),
                                  se.data(), sp.data(), au.data(), ga.data(), &ne, et.data(), ea.data(), eg.data(), nullptr) != 0;
  }
  // ---- sc_roc_static (R8c): both links and bases, degrees 1-3, rho 0 and 1, weights, a constant marker; invalid inputs
  { const int n = 40; V tm(n), x(2 * n), w(n), tt = {1.0, 2.0}; I st(n);
    for (int i = 0; i < n; ++i) { tm[i] = 0.25 + (i * 7) % 17 * 0.25; st[i] = i % 4 != 3; x[i] = ((i * 5) % 13) * 0.2 - 0.3 * tm[i];
      x[n + i] = 1.0; w[i] = i == 3 ? 0.0 : 1.0 + 0.5 * (i % 2); }
    V th(4 * (n + 1)), se(4 * (n + 1)), sp(4 * (n + 1)), au(4), et(n), ea(2 * n), co(6), ba(2 * n); I m(4); int ne;
    auto run = [&](const I& s, int link, int basis, int degree, double rho, double trim, double tau, const double* cw, const V& xx,
                   const V& times) {
      return sc_roc_static(n, tm.data(), s.data(), 2, xx.data(), cw, link, basis, degree, rho, trim, tau, 2, times.data(), m.data(),
                           th.data(), se.data(), sp.data(), au.data(), &ne, et.data(), ea.data(), co.data(), ba.data()); };
    for (int link = 0; link < 2; ++link)
      for (int basis = 0; basis < 2; ++basis)
        for (double rho : {0.0, 1.0}) {
          tally(run(st, link, basis, 1, rho, 0.02, 3.0, nullptr, x, tt));
          tally(run(st, link, basis, 3, rho, 0.0, 3.0, w.data(), x, tt));
        }
    tally(sc_roc_static(n, tm.data(), st.data(), 2, x.data(), nullptr, 0, 0, 1, 1.0, 0.02, 3.0, 2, tt.data(), m.data(), th.data(), se.data(),
                        sp.data(), au.data(), &ne, et.data(), nullptr, co.data(), ba.data()));
    I none(n, 0), two(st); two[0] = 2; V xbad(x); xbad[2] = NAN; V wneg(w); wneg[0] = -1; V late = {1.0, 5.0};
    ++tried; refused += run(none, 0, 0, 1, 1.0, 0.02, 3.0, nullptr, x, tt) != 0;
    ++tried; refused += run(two, 0, 0, 1, 1.0, 0.02, 3.0, nullptr, x, tt) != 0;
    ++tried; refused += run(st, 2, 0, 1, 1.0, 0.02, 3.0, nullptr, x, tt) != 0;
    ++tried; refused += run(st, 0, 2, 1, 1.0, 0.02, 3.0, nullptr, x, tt) != 0;
    ++tried; refused += run(st, 0, 0, 4, 1.0, 0.02, 3.0, nullptr, x, tt) != 0;
    ++tried; refused += run(st, 0, 0, 1, -1.0, 0.02, 3.0, nullptr, x, tt) != 0;
    ++tried; refused += run(st, 0, 0, 1, 1.0, 0.5, 3.0, nullptr, x, tt) != 0;
    ++tried; refused += run(st, 0, 0, 1, 1.0, 0.02, 100.0, nullptr, x, tt) != 0;
    ++tried; refused += run(st, 0, 0, 1, 1.0, 0.02, 3.0, wneg.data(), x, tt) != 0;
    ++tried; refused += run(st, 0, 0, 1, 1.0, 0.02, 3.0, nullptr, xbad, tt) != 0;
    ++tried; refused += run(st, 0, 0, 1, 1.0, 0.02, 3.0, nullptr, x, late) != 0;
    ++tried; refused += sc_roc_static(n, tm.data(), st.data(), 2, x.data(), nullptr, 0, 0, 1, 1.0, 0.02, 3.0, 2, tt.data(), m.data(),
                                      th.data(), se.data(), sp.data(), au.data(), &ne, et.data(), ea.data(), co.data(), nullptr) != 0;
  }
  // ---- sc_roc_cd / sc_roc_contrast (R8c): the three estimators, both control definitions, weights, clusters, censoring models;
  // invalid inputs refused
  { const int n = 20; V tm(n), x(4 * n), w(n), z(n), tt = {1.5, 3.0}; I ca(n), c1(n), cl(n), st(n);
    for (int i = 0; i < n; ++i) { tm[i] = 0.5 + (i * 7) % 11 * 0.5; ca[i] = i % 4 == 3 ? 2 : i % 2; c1[i] = i % 3 ? 1 : 0;
      x[i] = x[n + i] = (i % 5) * 0.25; x[2 * n + i] = (i * 3) % 7; x[3 * n + i] = i % 2; w[i] = i == 4 ? 0.0 : 1.0 + 0.3 * (i % 3); cl[i] = i / 2; st[i] = i % 2; z[i] = i % 6; }
    V th(4 * (n + 1)), se(4 * (n + 1)), sp(4 * (n + 1)), pp(4 * (n + 1)), np(4 * (n + 1)), au(4), cv(8), ci(6), cmp(5), aif(4 * n), lo(6), up(6), cr(3); I m(4);
    auto run = [&](const I& c, int est, double span, int ctl, const double* cw, const int* clu, int type, const double* X, const int* s) {
      return sc_roc_cd(n, tm.data(), c.data(), 1, 2, x.data(), 2, tt.data(), est, span, ctl, nullptr, cw, clu, type, type == 3 ? 1 : 0, X, s,
                       m.data(), th.data(), se.data(), sp.data(), pp.data(), np.data(), au.data(), cv.data(), aif.data()); };
    for (int ctl = 0; ctl < 2; ++ctl) {
      tally(run(ca, 0, 0.0, ctl, nullptr, nullptr, 0, nullptr, nullptr));
      tally(run(ca, 0, 0.0, ctl, w.data(), cl.data(), 1, nullptr, nullptr));
      tally(run(ca, 0, 0.0, ctl, w.data(), nullptr, 3, z.data(), st.data()));
    }
    tally(sc_roc_contrast(2, au.data(), cv.data(), 1.96, ci.data(), cmp.data()));
    tally(sc_roc_simband(n, 2, 2, aif.data(), nullptr, au.data(), 0.95, 100, 7, lo.data(), up.data(), cr.data()));
    tally(sc_roc_simband(n, 2, 2, aif.data(), cl.data(), au.data(), 0.9, 200, 7, lo.data(), up.data(), cr.data()));
    { I clbad(cl); clbad[1] = n; I one(n, 0);
      ++tried; refused += sc_roc_simband(n, 2, 2, aif.data(), nullptr, au.data(), 1.0, 100, 7, lo.data(), up.data(), cr.data()) != 0;
      ++tried; refused += sc_roc_simband(n, 2, 2, aif.data(), nullptr, au.data(), 0.95, 10, 7, lo.data(), up.data(), cr.data()) != 0;
      ++tried; refused += sc_roc_simband(1, 2, 2, aif.data(), nullptr, au.data(), 0.95, 100, 7, lo.data(), up.data(), cr.data()) != 0;
      ++tried; refused += sc_roc_simband(n, 0, 2, aif.data(), nullptr, au.data(), 0.95, 100, 7, lo.data(), up.data(), cr.data()) != 0;
      ++tried; refused += sc_roc_simband(n, 2, 2, nullptr, nullptr, au.data(), 0.95, 100, 7, lo.data(), up.data(), cr.data()) != 0;
      ++tried; refused += sc_roc_simband(n, 2, 2, aif.data(), clbad.data(), au.data(), 0.95, 100, 7, lo.data(), up.data(), cr.data()) != 0;
      ++tried; refused += sc_roc_simband(n, 2, 2, aif.data(), one.data(), au.data(), 0.95, 100, 7, lo.data(), up.data(), cr.data()) != 0; }
    for (double span : {0.02, 0.3, 0.99}) { tally(run(c1, 2, span, 0, nullptr, nullptr, 0, nullptr, nullptr)); tally(run(c1, 2, span, 0, w.data(), nullptr, 0, nullptr, nullptr)); }
    tally(run(c1, 1, 0.0, 0, nullptr, nullptr, 0, nullptr, nullptr));
    tally(run(c1, 1, 0.0, 0, w.data(), nullptr, 0, nullptr, nullptr));
    ++tried; refused += run(ca, 1, 0.0, 0, nullptr, nullptr, 0, nullptr, nullptr) != 0;   // competing events
    ++tried; refused += run(c1, 6, 0.0, 0, nullptr, nullptr, 0, nullptr, nullptr) != 0;
    for (int est : {3, 4}) { tally(run(c1, est, 0.0, 0, nullptr, nullptr, 0, nullptr, nullptr)); tally(run(c1, est, 0.0, 0, w.data(), cl.data(), 0, nullptr, nullptr));
      ++tried; refused += run(ca, est, 0.0, 0, nullptr, nullptr, 0, nullptr, nullptr) != 0; }
    tally(run(c1, 5, 0.3, 0, nullptr, nullptr, 0, nullptr, nullptr)); tally(run(c1, 5, 0.05, 0, w.data(), nullptr, 0, nullptr, nullptr));
    ++tried; refused += run(c1, 5, 0.0, 0, nullptr, nullptr, 0, nullptr, nullptr) != 0;
    ++tried; refused += run(c1, 2, 0.0, 0, nullptr, nullptr, 0, nullptr, nullptr) != 0;
    ++tried; refused += run(c1, 2, 1.0, 0, nullptr, nullptr, 0, nullptr, nullptr) != 0;
    ++tried; refused += run(c1, 0, 0.0, 2, nullptr, nullptr, 0, nullptr, nullptr) != 0;
    ++tried; refused += run(c1, 1, 0.0, 0, nullptr, nullptr, 1, nullptr, nullptr) != 0;   // censoring model without weighting
    V tbad = {0.0, 1.0}, xbad(x); xbad[3] = NAN;
    ++tried; refused += sc_roc_cd(n, tm.data(), ca.data(), 1, 2, x.data(), 2, tbad.data(), 0, 0.0, 0, nullptr, nullptr, nullptr, 0, 0, nullptr, nullptr,
                                  m.data(), th.data(), se.data(), sp.data(), pp.data(), np.data(), au.data(), cv.data(), nullptr) != 0;
    ++tried; refused += sc_roc_cd(n, tm.data(), ca.data(), 1, 2, xbad.data(), 2, tt.data(), 0, 0.0, 0, nullptr, nullptr, nullptr, 0, 0, nullptr, nullptr,
                                  m.data(), th.data(), se.data(), sp.data(), pp.data(), np.data(), au.data(), cv.data(), nullptr) != 0;
    ++tried; refused += sc_roc_cd(0, tm.data(), ca.data(), 1, 2, x.data(), 2, tt.data(), 0, 0.0, 0, nullptr, nullptr, nullptr, 0, 0, nullptr, nullptr,
                                  m.data(), th.data(), se.data(), sp.data(), pp.data(), np.data(), au.data(), cv.data(), nullptr) != 0;
    ++tried; refused += sc_roc_contrast(0, au.data(), cv.data(), 1.96, ci.data(), cmp.data()) != 0;
    ++tried; refused += sc_roc_contrast(2, au.data(), cv.data(), 0.0, ci.data(), cmp.data()) != 0;
    ++tried; refused += sc_roc_contrast(2, au.data(), cv.data(), 1.96, ci.data(), nullptr) != 0; }
  // ---- sc_power_rmst and test 5 of sc_power_sim (R8b stage 4, Q5): RMST difference, both estimators; invalid inputs refused
  { V o(45), os(11); V cut = {0.0, 1.0}, h0 = {0.3, 0.5}, hr = {0.6, 0.8}, ls = {0.05, 0.05}, taus = {1.0, 1.5, 2.0}, sw1 = {1.0},
      sw2 = {0.4, 0.6}, h12 = {0.3, 0.5, 0.2, 0.4}, hbad = {0.3, -0.5}, cbad = {0.0, 0.0}, tbad = {1.0, 9.0}, hr1 = {1.0, 1.0};
    for (int est = 0; est < 2; ++est) {
      tally(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), ls.data(), 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, 0.8, NAN, est, 200, 3, nullptr, 7,
                          o.data(), nullptr));
      tally(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), nullptr, 2.0, 0.0, 2.0, 2, taus.data(), 0.05, 1, NAN, 300.0, est, 200, 2, nullptr, 8,
                          o.data(), nullptr));
      tally(sc_power_sim(0, 5, 2, cut.data(), 1, sw1.data(), h0.data(), nullptr, hr.data(), ls.data(), nullptr, nullptr, 0.5, NAN, 0.0, 1.0,
                         1.0, 0.05, 2, NAN, 80.0, NAN, 10, 1.5, est, 9, o.data()));
    }
    tally(sc_power_sim(0, 5, 2, cut.data(), 1, sw1.data(), h0.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0,
                       1.0, 0.05, 2, NAN, 6.0, NAN, 10, 1.5, 0, 10, o.data()));                     // tiny trials: failed fits
    auto bad = [&](int rc) { ++tried; refused += rc != 0; };
    { V phi = {1.1, 1.2, 1.0, 1.05, 1.3, 1.1}; int best = -1;                                       // given factors, best horizon
      tally(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), nullptr, 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, NAN, 120.0, 0, 200, 3,
                          phi.data(), 1, o.data(), &best));
      V pbad = {1.1, -1.0, 1.0, 1.05, 1.3, 1.1};
      bad(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), nullptr, 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, NAN, 120.0, 0, 200, 3,
                        pbad.data(), 1, o.data(), &best)); }
    bad(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), nullptr, 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, 0.8, 100.0, 0, 200, 3, nullptr, 1, o.data(), nullptr));
    bad(sc_power_rmst(2, cbad.data(), h0.data(), hr.data(), nullptr, 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, 0.8, NAN, 0, 200, 3, nullptr, 1, o.data(), nullptr));
    bad(sc_power_rmst(2, cut.data(), hbad.data(), hr.data(), nullptr, 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, 0.8, NAN, 0, 200, 3, nullptr, 1, o.data(), nullptr));
    bad(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), nullptr, 1.0, 1.0, 1.0, 2, tbad.data(), 0.05, 2, 0.8, NAN, 0, 200, 3, nullptr, 1, o.data(), nullptr));
    bad(sc_power_rmst(2, cut.data(), h0.data(), hr1.data(), nullptr, 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, 0.8, NAN, 0, 200, 3, nullptr, 1, o.data(), nullptr));
    bad(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), nullptr, 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, 0.8, NAN, 2, 200, 3, nullptr, 1, o.data(), nullptr));
    bad(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), nullptr, 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, 0.8, NAN, 0, 5, 3, nullptr, 1, o.data(), nullptr));
    bad(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), nullptr, 0.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, 0.8, NAN, 0, 200, 3, nullptr, 1, o.data(), nullptr));
    bad(sc_power_rmst(2, cut.data(), h0.data(), hr.data(), nullptr, 1.0, 1.0, 1.0, 3, taus.data(), 0.05, 2, 0.8, NAN, 0, 200, 3, nullptr, 1, nullptr, nullptr));
    bad(sc_power_sim(0, 5, 2, cut.data(), 1, sw1.data(), h0.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 1.0,
                     0.05, 2, NAN, 60.0, NAN, 10, 3.0, 0, 1, o.data()));                              // tau beyond the follow-up
    bad(sc_power_sim(0, 5, 2, cut.data(), 2, sw2.data(), h12.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 1.0,
                     0.05, 2, NAN, 60.0, NAN, 10, 1.5, 0, 1, o.data()));                              // strata
    bad(sc_power_sim(0, 5, 2, cut.data(), 1, sw1.data(), h0.data(), nullptr, hr.data(), nullptr, ls.data(), nullptr, 0.5, NAN, 0.0, 1.0, 1.0,
                     0.05, 2, NAN, 60.0, NAN, 10, 1.5, 0, 1, o.data()));                              // noncompliance
    bad(sc_power_sim(0, 5, 2, cut.data(), 1, sw1.data(), h0.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 1.0,
                     0.05, 2, NAN, 60.0, NAN, 10, 1.5, 3, 1, o.data()));                              // unknown estimator
    bad(sc_power_sim(0, 5, 2, cut.data(), 1, sw1.data(), h0.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, 1.0, 0.0, 1.0, 1.0,
                     0.05, 2, NAN, 60.0, NAN, 10, 1.5, 0, 1, o.data())); }                            // covariate
  // ---- sc_power_sim (R8b stage 4): every type, test and modifier; the sample-size search; invalid inputs refused
  { V o(11); V cut = {0.0, 1.0}, sw1 = {1.0}, sw2 = {0.4, 0.6}, h1 = {0.3, 0.5}, h12 = {0.3, 0.5, 0.2, 0.4}, h2 = {0.1, 0.2},
      h22 = {0.1, 0.2, 0.1, 0.2}, hr = {0.6, 0.8}, ls = {0.05, 0.05}, nc2 = {0.05, 0.05, 0.05, 0.05}, ls4 = {0.05, 0.05, 0.05, 0.05}, hbad = {0.3, -0.5}, cbad = {0.0, 0.0},
      hr1 = {1.0, 1.0}, swbad = {0.4, 0.4};
    for (int test = 0; test < 3; ++test) {
      tally(sc_power_sim(0, test, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), ls.data(), nullptr, nullptr, 0.5, NAN, 0.0, 1.0,
                         2.0, 0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));
      tally(sc_power_sim(1, test, 2, cut.data(), 2, sw2.data(), h12.data(), h22.data(), hr.data(), nullptr, nc2.data(), nc2.data(), 0.4, NAN,
                         0.0, 0.5, 2.0, 0.05, 1, NAN, 40.0, NAN, 20, 0.0, 0, 2, o.data()));
    }
    tally(sc_power_sim(0, 2, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, 1.5, 0.4, 0.0, 2.0,
                       0.05, 2, NAN, 30.0, NAN, 20, 0.0, 0, 3, o.data()));                                   // covariate and adjustment
    tally(sc_power_sim(0, 1, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.5, 0.0, 2.0,
                       0.05, 2, NAN, 30.0, NAN, 20, 0.0, 0, 3, o.data()));
    tally(sc_power_sim(2, 3, 2, cut.data(), 2, sw2.data(), h12.data(), h22.data(), hr.data(), ls4.data(), nullptr, nullptr, 0.5, NAN, 0.0, 1.0,
                       3.0, 0.05, 2, NAN, 50.0, NAN, 20, 0.0, 0, 4, o.data()));
    tally(sc_power_sim(2, 4, 2, cut.data(), 1, sw1.data(), h1.data(), h2.data(), hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, -0.3, 0.0,
                       3.0, 0.05, 2, NAN, 50.0, NAN, 20, 0.0, 0, 4, o.data()));
    tally(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0,
                       2.0, 0.05, 2, 0.8, NAN, 80.0, 20, 0.0, 0, 5, o.data()));                              // sample-size search
    tally(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0,
                       2.0, 0.05, 2, NAN, 3.0, NAN, 20, 0.0, 0, 6, o.data()));                               // tiny trials: failed analyses
    auto bad = [&](int rc) { ++tried; refused += rc != 0; };
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, 0.8, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // power and n both given
    bad(sc_power_sim(0, 0, 2, cbad.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // cuts not increasing
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), hbad.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // negative hazard
    bad(sc_power_sim(0, 0, 2, cut.data(), 2, swbad.data(), h12.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // shares do not sum to 1
    bad(sc_power_sim(0, 3, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // Gray's test, one event type
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), h2.data(), hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // competing hazard with type 0
    bad(sc_power_sim(2, 4, 2, cut.data(), 2, sw2.data(), h12.data(), h22.data(), hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0,
                     2.0, 0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                // Fine-Gray Wald with strata
    bad(sc_power_sim(2, 3, 2, cut.data(), 1, sw1.data(), h1.data(), h2.data(), hr.data(), nullptr, ls.data(), nullptr, 0.5, NAN, 0.0, 1.0,
                     2.0, 0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                // noncompliance, subdistribution
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, 1.0, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // covariate with the log-rank test
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.3, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // adjustment with the log-rank test
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 1.0, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // share 1
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 0.0, 0.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, o.data()));                                     // no follow-up
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 1.0, NAN, 20, 0.0, 0, 1, o.data()));                                      // n below 2
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 0, 0.0, 0, 1, o.data()));                                      // no trials
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, NAN, 60.0, NAN, 20, 0.0, 0, 1, nullptr));
    bad(sc_power_sim(0, 0, 2, cut.data(), 1, sw1.data(), h1.data(), nullptr, hr1.data(), nullptr, nullptr, nullptr, 0.5, NAN, 0.0, 1.0, 2.0,
                     0.05, 2, 1.5, NAN, NAN, 10, 0.0, 0, 1, o.data()));                                      // power above 1
  }
  // ---- sc_power_events / sc_power_event_prob (R8b): valid calls; invalid inputs refused
  { V o(2), pr(2); V cut = {0.0, 1.0, 3.0}, hz = {0.1, 0.05, 0.3, 0.1, 0.2, 0.02}, ls = {0.05, 0.1, 0.02}, cbad = {0.0, 2.0, 1.0}, hneg(hz);
    hneg[2] = -0.1;
    tally(sc_power_events(0, 0.7, 0.5, 0.05, 2, 0.8, NAN, 1.0, o.data()));
    tally(sc_power_events(0, 0.7, 0.4, 0.05, 1, NAN, 150.0, 1.2, o.data()));
    tally(sc_power_events(1, 1.5, 0.5, 0.05, 2, 0.9, NAN, 1.0, o.data()));
    tally(sc_power_events(2, 2.718281828459045, 0.0977, 0.05, 1, 0.8, NAN, 1.225, o.data()));   // Hsieh & Lavori (2000) example
    tally(sc_power_events(2, 1.3, 4.0, 0.05, 2, NAN, 80.0, 1.0, o.data()));
    { V sz(10);   // sc_power_size: sample size, power from n, power from events, without probabilities, one covariate
      tally(sc_power_size(0, 0.7, 2.0, NAN, 0.0, 0.0, 0.05, 2, 0.8, NAN, NAN, 0.3, 0.25, sz.data()));
      tally(sc_power_size(1, 0.7, 1.0, NAN, 0.0, 0.0, 0.05, 1, NAN, NAN, 400.0, 0.3, 0.25, sz.data()));
      tally(sc_power_size(0, 0.7, 1.0, NAN, 0.3, 0.0, 0.05, 1, NAN, NAN, 400.0, 0.3, 0.25, sz.data()));
      tally(sc_power_size(0, 0.7, 1.0, NAN, 0.0, 0.0, 0.05, 2, NAN, 120.0, NAN, NAN, NAN, sz.data()));
      tally(sc_power_size(0, 2.718281828459045, 1.0, 0.3126, 0.0, 0.1837, 0.05, 1, 0.8, NAN, NAN, 0.738, 0.738, sz.data()));
      ++tried; refused += sc_power_size(0, 0.7, 1.0, NAN, 0.0, 0.0, 0.05, 2, 0.8, NAN, 100.0, 0.3, 0.3, sz.data()) != 0;  // two given
      ++tried; refused += sc_power_size(0, 0.7, 1.0, NAN, 0.0, 0.0, 0.05, 2, NAN, NAN, 100.0, NAN, NAN, sz.data()) != 0;  // n without P
      ++tried; refused += sc_power_size(0, 0.7, 2.0, 1.0, 0.0, 0.0, 0.05, 2, 0.8, NAN, NAN, 0.3, 0.3, sz.data()) != 0;    // sd_x, ratio 2
      ++tried; refused += sc_power_size(0, 0.7, 1.0, 1.0, 0.0, 0.0, 0.05, 2, 0.8, NAN, NAN, 0.3, 0.4, sz.data()) != 0;    // sd_x, pe != pc
      ++tried; refused += sc_power_size(0, 0.7, 1.0, NAN, 1.0, 0.0, 0.05, 2, 0.8, NAN, NAN, 0.3, 0.3, sz.data()) != 0;    // rho 1
      ++tried; refused += sc_power_size(0, 0.7, 1.0, NAN, 0.0, 1.0, 0.05, 2, 0.8, NAN, NAN, 0.3, 0.3, sz.data()) != 0;    // r2 1
      ++tried; refused += sc_power_size(0, 0.7, 1.0, NAN, 0.0, 0.0, 0.05, 2, 0.8, NAN, NAN, 1.5, 0.3, sz.data()) != 0;    // P > 1
      ++tried; refused += sc_power_size(2, 0.7, 1.0, NAN, 0.0, 0.0, 0.05, 2, 0.8, NAN, NAN, 0.3, 0.3, sz.data()) != 0;    // method
      ++tried; refused += sc_power_size(0, 0.7, 1.0, NAN, 0.0, 0.0, 0.05, 2, 0.8, NAN, NAN, 0.3, 0.3, nullptr) != 0;
    }
    tally(sc_power_event_prob(3, cut.data(), hz.data(), 2, ls.data(), 4.0, 2.0, 1, 1.0, pr.data()));
    tally(sc_power_event_prob(3, cut.data(), hz.data(), 2, nullptr, 4.0, 2.0, 0, 0.6, pr.data()));
    tally(sc_power_event_prob(3, cut.data(), hz.data(), 2, nullptr, 0.0, 2.0, 1, 0.6, pr.data()));
    tally(sc_power_event_prob(3, cut.data(), hz.data(), 2, nullptr, 4.0, 2.0, 1, 0.6, pr.data()));
    ++tried; refused += sc_power_events(0, 0.7, 0.5, 0.05, 2, 0.8, 100.0, 1.0, o.data()) != 0;   // both given
    ++tried; refused += sc_power_events(0, 0.7, 0.5, 0.05, 2, NAN, NAN, 1.0, o.data()) != 0;
    ++tried; refused += sc_power_events(0, 1.0, 0.5, 0.05, 2, 0.8, NAN, 1.0, o.data()) != 0;
    ++tried; refused += sc_power_events(0, 0.7, 1.0, 0.05, 2, 0.8, NAN, 1.0, o.data()) != 0;
    ++tried; refused += sc_power_events(0, 0.7, 0.5, 0.05, 3, 0.8, NAN, 1.0, o.data()) != 0;
    ++tried; refused += sc_power_events(0, 0.7, 0.5, 0.05, 2, 0.8, NAN, 0.5, o.data()) != 0;
    ++tried; refused += sc_power_events(2, 1.3, 0.0, 0.05, 2, 0.8, NAN, 1.0, o.data()) != 0;   // variance 0
    ++tried; refused += sc_power_events(2, 1.3, INFINITY, 0.05, 2, 0.8, NAN, 1.0, o.data()) != 0;
    ++tried; refused += sc_power_events(3, 1.3, 1.0, 0.05, 2, 0.8, NAN, 1.0, o.data()) != 0;   // unknown method
    ++tried; refused += sc_power_events(1, 0.7, 0.4, 0.05, 2, 0.8, NAN, 1.0, o.data()) != 0;      // Freedman: equal allocation only
    ++tried; refused += sc_power_events(-1, 0.7, 0.5, 0.05, 2, 0.8, NAN, 1.0, o.data()) != 0;
    ++tried; refused += sc_power_events(0, 0.7, 0.5, 0.05, 2, 0.8, NAN, 1.0, nullptr) != 0;
    ++tried; refused += sc_power_event_prob(3, cbad.data(), hz.data(), 2, nullptr, 4.0, 2.0, 1, 1.0, pr.data()) != 0;
    ++tried; refused += sc_power_event_prob(3, cut.data(), hneg.data(), 2, nullptr, 4.0, 2.0, 1, 1.0, pr.data()) != 0;
    ++tried; refused += sc_power_event_prob(3, cut.data(), hz.data(), 2, ls.data(), 4.0, 2.0, 1, 0.6, pr.data()) != 0;   // loss with sub_hr
    ++tried; refused += sc_power_event_prob(3, cut.data(), hz.data(), 2, nullptr, 0.0, 0.0, 1, 1.0, pr.data()) != 0;
    ++tried; refused += sc_power_event_prob(3, cut.data(), hz.data(), 2, nullptr, -1.0, 2.0, 1, 1.0, pr.data()) != 0;
    ++tried; refused += sc_power_event_prob(3, cut.data(), hz.data(), 2, nullptr, 4.0, 2.0, 2, 1.0, pr.data()) != 0;
    ++tried; refused += sc_power_event_prob(0, cut.data(), hz.data(), 2, nullptr, 4.0, 2.0, 1, 1.0, pr.data()) != 0;
    ++tried; refused += sc_power_event_prob(3, cut.data(), hz.data(), 2, nullptr, 4.0, 2.0, 1, 0.0, pr.data()) != 0; }
  // ---- sc_gs_* (R8b stage S5): valid calls; invalid inputs refused
  { const int k = 4; const double inf = INFINITY; V info = {1, 2, 3, 4}, t = {0.25, 0.5, 0.75, 1.0}, cs(k), b(k), a(k), up(k), lo(k), in(k), shp = {2, 1.5, 1.2, 1.0}, ia(k, -0.2), ib(k, 0.2),
      bb(k, 2.5), aa(k, -2.5), ainf(k, -inf), binf(k, inf), cum = {0.001, 0.006, 0.015, 0.025}, o1(1);
    std::vector<int> fr = {1, 1, 1, 1}, fr2 = {0, 0, 0, 1};
    for (int f = 0; f < 4; ++f) tally(sc_gs_spend(f, f == 2 ? -3.0 : (f == 3 ? 2.0 : 0.0), 0.025, k, t.data(), cs.data()));
    tally(sc_gs_probs(k, info.data(), aa.data(), bb.data(), nullptr, nullptr, 0.3, 12, up.data(), lo.data(), in.data()));
    tally(sc_gs_probs(k, info.data(), aa.data(), bb.data(), ia.data(), ib.data(), 0.0, 12, up.data(), lo.data(), in.data()));
    tally(sc_gs_probs(k, info.data(), ainf.data(), binf.data(), nullptr, nullptr, 0.0, 12, up.data(), lo.data(), in.data()));
    tally(sc_gs_bounds_spend(k, info.data(), 0, cum.data(), 12, b.data(), a.data()));
    tally(sc_gs_bounds_spend(k, info.data(), 1, cum.data(), 12, b.data(), a.data()));
    tally(sc_gs_bounds_const(k, info.data(), 1, shp.data(), fr.data(), 0.025, 12, b.data(), a.data(), o1.data()));
    tally(sc_gs_bounds_const(k, info.data(), 0, shp.data(), fr2.data(), 0.025, 12, b.data(), a.data(), o1.data()));
    V tbad = {0.5, 0.2, 0.7, 1.0}, ibad = {1, 1, 3, 4}, cbad = {0.01, 0.005, 0.02, 0.025}; std::vector<int> frbad = {0, 0, 0, 0};
    ++tried; refused += sc_gs_spend(4, 0.0, 0.025, k, t.data(), cs.data()) != 0;
    ++tried; refused += sc_gs_spend(3, -1.0, 0.025, k, t.data(), cs.data()) != 0;
    ++tried; refused += sc_gs_spend(0, 0.0, 1.5, k, t.data(), cs.data()) != 0;
    ++tried; refused += sc_gs_spend(0, 0.0, 0.025, k, tbad.data(), cs.data()) != 0;
    ++tried; refused += sc_gs_probs(k, ibad.data(), aa.data(), bb.data(), nullptr, nullptr, 0.0, 12, up.data(), lo.data(), in.data()) != 0;
    ++tried; refused += sc_gs_probs(k, info.data(), bb.data(), aa.data(), nullptr, nullptr, 0.0, 12, up.data(), lo.data(), in.data()) != 0;
    ++tried; refused += sc_gs_probs(k, info.data(), aa.data(), bb.data(), ia.data(), nullptr, 0.0, 12, up.data(), lo.data(), in.data()) != 0;
    ++tried; refused += sc_gs_probs(k, info.data(), aa.data(), bb.data(), nullptr, nullptr, 0.0, 2, up.data(), lo.data(), in.data()) != 0;
    ++tried; refused += sc_gs_probs(0, info.data(), aa.data(), bb.data(), nullptr, nullptr, 0.0, 12, up.data(), lo.data(), in.data()) != 0;
    ++tried; refused += sc_gs_bounds_spend(k, info.data(), 2, cum.data(), 12, b.data(), a.data()) != 0;
    ++tried; refused += sc_gs_bounds_spend(k, info.data(), 0, cbad.data(), 12, b.data(), a.data()) != 0;
    ++tried; refused += sc_gs_bounds_const(k, info.data(), 0, shp.data(), frbad.data(), 0.025, 12, b.data(), a.data(), o1.data()) != 0;
    ++tried; refused += sc_gs_bounds_const(k, info.data(), 0, shp.data(), fr.data(), 0.7, 12, b.data(), a.data(), o1.data()) != 0;
    // fixed families: maximum information and boundaries
    { V fq4 = {0.25, 0.5, 0.75, 1.0}, one(k, 1.0), obf = {2.0, 1.4142135623730951, 1.1547005383792515, 1.0}, bo(k), fqbad = {0.5, 0.2, 0.7, 1.0}; double im = 0.0;
      tally(sc_gs_imax_fixed(k, fq4.data(), 0, 0.4, one.data(), fr.data(), 0.025, 0.1, 10, &im, bo.data()));
      tally(sc_gs_imax_fixed(k, fq4.data(), 1, 0.4, obf.data(), fr.data(), 0.025, 0.1, 10, &im, bo.data()));
      tally(sc_gs_imax_fixed(k, fq4.data(), 0, 0.4, one.data(), fr2.data(), 0.025, 0.1, 10, &im, bo.data()));
      ++tried; refused += sc_gs_imax_fixed(k, fqbad.data(), 0, 0.4, one.data(), fr.data(), 0.025, 0.1, 10, &im, bo.data()) != 0;
      ++tried; refused += sc_gs_imax_fixed(k, fq4.data(), 0, -0.4, one.data(), fr.data(), 0.025, 0.1, 10, &im, bo.data()) != 0;
      ++tried; refused += sc_gs_imax_fixed(k, fq4.data(), 2, 0.4, one.data(), fr.data(), 0.025, 0.1, 10, &im, bo.data()) != 0;
      ++tried; refused += sc_gs_imax_fixed(k, fq4.data(), 0, 0.4, one.data(), frbad.data(), 0.025, 0.1, 10, &im, bo.data()) != 0;
      ++tried; refused += sc_gs_imax_fixed(k, fq4.data(), 0, 0.4, one.data(), fr.data(), 0.7, 0.1, 10, &im, bo.data()) != 0;
      ++tried; refused += sc_gs_imax_fixed(k, fq4.data(), 0, 0.4, one.data(), fr.data(), 0.025, 1.5, 10, &im, bo.data()) != 0;
      ++tried; refused += sc_gs_imax_fixed(k, fq4.data(), 0, 0.4, nullptr, fr.data(), 0.025, 0.1, 10, &im, bo.data()) != 0; }
    // stage S6: futility, inner wedge, maximum information
    { V ca = {0.002, 0.008, 0.017, 0.025}, cb = {0.01, 0.04, 0.08, 0.1}, fq = {0.25, 0.5, 0.75, 1.0}, cabad = {0.002, 0.001, 0.017, 0.025}, cbbad = {0.01, 0.04, 0.08, 1.2};
      int ke = 0; double im = 0.0;
      for (int md = 0; md < 3; ++md) tally(sc_gs_bounds_beta(k, info.data(), md, 0.5, ca.data(), cb.data(), 12, b.data(), a.data(), &ke));
      for (int md = 0; md < 4; ++md) tally(sc_gs_imax(k, fq.data(), md, 0.4, ca.data(), cb.data(), 12, &im));
      ++tried; refused += sc_gs_bounds_beta(k, info.data(), 3, 0.5, ca.data(), cb.data(), 12, b.data(), a.data(), &ke) != 0;
      ++tried; refused += sc_gs_bounds_beta(k, info.data(), 0, -0.5, ca.data(), cb.data(), 12, b.data(), a.data(), &ke) != 0;
      ++tried; refused += sc_gs_bounds_beta(k, info.data(), 0, 0.5, cabad.data(), cb.data(), 12, b.data(), a.data(), &ke) != 0;
      ++tried; refused += sc_gs_bounds_beta(k, info.data(), 0, 0.5, ca.data(), cbbad.data(), 12, b.data(), a.data(), &ke) != 0;
      ++tried; refused += sc_gs_bounds_beta(k, info.data(), 0, 0.5, ca.data(), cb.data(), 2, b.data(), a.data(), &ke) != 0;
      ++tried; refused += sc_gs_imax(k, info.data(), 0, 0.4, ca.data(), cb.data(), 12, &im) != 0;      // last fraction not 1
      ++tried; refused += sc_gs_imax(k, fq.data(), 4, 0.4, ca.data(), cb.data(), 12, &im) != 0;
      ++tried; refused += sc_gs_imax(k, fq.data(), 0, 0.0, ca.data(), cb.data(), 12, &im) != 0; } }
  // ---- stage S7: survival layer of the group-sequential designs; valid calls, invalid inputs refused
  { const int k = 3; V ev = {50.0, 100.0, 150.0}, evbad = {50.0, 40.0, 150.0}, cut = {0.0, 2.0}, hz = {0.1, 0.15}, ls = {0.01, 0.01}, tm = {1.0, 2.5, 5.0},
      info = {10.0, 20.0, 30.0}, bb = {3.0, 2.5, 2.0}, aa = {-INFINITY, -INFINITY, -INFINITY}, aabad = {NAN, 0.0, 0.0}, qty(2 * k, 1.0), z = {3.0, 2.0, 1.7},
      eo(k), to(k), no(k), ex(2), ps(k), po(k), ho(k);
    double nn = 0.0;
    tally(sc_gs_info_events(k, ev.data(), 0.5, 1, eo.data()));
    tally(sc_gs_info_events(k, ev.data(), 0.3, 0, eo.data()));
    for (int integ = 0; integ < 2; ++integ) {
      tally(sc_gs_survival(0, k, ev.data(), 2, cut.data(), hz.data(), ls.data(), 0.7, 0.5, 3.0, 4.0, integ, 400.0, eo.data(), to.data(), no.data(), &nn));
      tally(sc_gs_survival(1, k, tm.data(), 2, cut.data(), hz.data(), nullptr, 0.7, 0.5, 3.0, 4.0, integ, 400.0, eo.data(), to.data(), no.data(), &nn));
      tally(sc_gs_survival(2, k, ev.data(), 2, cut.data(), hz.data(), ls.data(), 0.7, 0.4, 0.0, 4.0, integ, NAN, eo.data(), to.data(), no.data(), &nn));
    }
    tally(sc_gs_expected(k, info.data(), aa.data(), bb.data(), nullptr, nullptr, 0.3, 12, 2, qty.data(), ex.data(), ps.data()));
    tally(sc_gs_scales(k, info.data(), z.data(), 0.0, po.data(), ho.data()));
    ++tried; refused += sc_gs_info_events(k, ev.data(), 1.0, 1, eo.data()) != 0;
    ++tried; refused += sc_gs_info_events(k, ev.data(), 0.5, 2, eo.data()) != 0;
    ++tried; refused += sc_gs_info_events(0, ev.data(), 0.5, 1, eo.data()) != 0;
    ++tried; refused += sc_gs_survival(3, k, ev.data(), 2, cut.data(), hz.data(), nullptr, 0.7, 0.5, 3.0, 4.0, 1, 400.0, eo.data(), to.data(), no.data(), &nn) != 0;
    ++tried; refused += sc_gs_survival(0, k, evbad.data(), 2, cut.data(), hz.data(), nullptr, 0.7, 0.5, 3.0, 4.0, 1, 400.0, eo.data(), to.data(), no.data(), &nn) != 0;
    ++tried; refused += sc_gs_survival(0, k, ev.data(), 2, cut.data(), hz.data(), nullptr, 0.7, 0.5, 3.0, 4.0, 1, 40.0, eo.data(), to.data(), no.data(), &nn) != 0;   // events not reached
    ++tried; refused += sc_gs_survival(0, k, ev.data(), 2, cut.data(), hz.data(), nullptr, -0.7, 0.5, 3.0, 4.0, 1, 400.0, eo.data(), to.data(), no.data(), &nn) != 0;
    ++tried; refused += sc_gs_survival(0, k, ev.data(), 2, cut.data(), hz.data(), nullptr, 0.7, 1.5, 3.0, 4.0, 1, 400.0, eo.data(), to.data(), no.data(), &nn) != 0;
    ++tried; refused += sc_gs_survival(0, k, ev.data(), 2, cut.data(), hz.data(), nullptr, 0.7, 0.5, 0.0, 0.0, 1, 400.0, eo.data(), to.data(), no.data(), &nn) != 0;
    ++tried; refused += sc_gs_survival(0, k, ev.data(), 2, cut.data(), hz.data(), nullptr, 0.7, 0.5, 3.0, 4.0, 2, 400.0, eo.data(), to.data(), no.data(), &nn) != 0;
    ++tried; refused += sc_gs_survival(0, k, ev.data(), 2, cut.data(), hz.data(), nullptr, 0.7, 0.5, 3.0, 4.0, 1, -1.0, eo.data(), to.data(), no.data(), &nn) != 0;
    ++tried; refused += sc_gs_survival(2, k, ev.data(), 2, cut.data(), hz.data(), nullptr, 0.7, 0.5, 3.0, 4.0, 1, NAN, eo.data(), to.data(), no.data(), nullptr) != 0;
    ++tried; refused += sc_gs_expected(k, info.data(), aabad.data(), bb.data(), nullptr, nullptr, 0.3, 12, 2, qty.data(), ex.data(), ps.data()) != 0;
    ++tried; refused += sc_gs_expected(k, info.data(), aa.data(), bb.data(), nullptr, nullptr, 0.3, 12, 0, qty.data(), ex.data(), ps.data()) != 0;
    ++tried; refused += sc_gs_expected(k, info.data(), aa.data(), bb.data(), nullptr, nullptr, 0.3, 2, 2, qty.data(), ex.data(), ps.data()) != 0;
    ++tried; refused += sc_gs_scales(k, info.data(), z.data(), NAN, po.data(), ho.data()) != 0;
    ++tried; refused += sc_gs_scales(0, info.data(), z.data(), 0.0, po.data(), ho.data()) != 0;
    // ---- S8: conditional and predictive power, curtailment boundaries
    { V ik = {10.0, 20.0, 30.0}, zz = {0.5, 1.5, -1.0}, th = {0.0, 0.1, 0.2}, cp(3), bd(3);
      for (int kind = 0; kind < 2; ++kind) for (int sd = 1; sd <= 2; ++sd) {
        tally(sc_gs_condpower(3, ik.data(), zz.data(), 40.0, 1.96, sd, kind, th.data(), cp.data()));
        for (int acc = 0; acc < 2; ++acc) { int rc = sc_gs_curtail(3, ik.data(), 40.0, 1.96, sd, kind, acc, 0.0, 0.8, bd.data());
          if (sd == 2 && acc == 1) { ++tried; refused += rc != 0; } else tally(rc); } }
      tally(sc_gs_condpower(3, ik.data(), zz.data(), 30.0, 1.96, 1, 1, nullptr, cp.data()));
      ++tried; refused += sc_gs_condpower(0, ik.data(), zz.data(), 40.0, 1.96, 1, 0, th.data(), cp.data()) != 0;
      ++tried; refused += sc_gs_condpower(3, ik.data(), zz.data(), 20.0, 1.96, 1, 0, th.data(), cp.data()) != 0;
      ++tried; refused += sc_gs_condpower(3, ik.data(), zz.data(), 40.0, 1.96, 3, 0, th.data(), cp.data()) != 0;
      ++tried; refused += sc_gs_condpower(3, ik.data(), zz.data(), 40.0, 1.96, 1, 0, nullptr, cp.data()) != 0;
      ++tried; refused += sc_gs_condpower(3, ik.data(), zz.data(), 40.0, NAN, 1, 1, nullptr, cp.data()) != 0;
      ++tried; refused += sc_gs_curtail(3, ik.data(), 40.0, 1.96, 1, 0, 0, 0.0, 0.5, bd.data()) != 0;
      ++tried; refused += sc_gs_curtail(3, ik.data(), 25.0, 1.96, 1, 0, 0, 0.0, 0.8, bd.data()) != 0;
      ++tried; refused += sc_gs_curtail(3, ik.data(), 40.0, 1.96, 2, 0, 0, 0.1, 0.8, bd.data()) != 0; }
    // ---- S9: adaptive designs (levels, conditional error function, conditional rejection probability of a group-sequential design)
    { double o3[3]; V pp = {0.0, 0.01, 0.03, 0.2, 0.6, 1.0}, ao(6);
      for (int test = 0; test < 3; ++test) for (int mode = 0; mode < 3; ++mode) {
        if (test == 2 && mode != 1) { ++tried; refused += sc_ad_levels(test, mode, 0.025, 0.5, 0.01, 1.0, 12, o3) != 0; continue; }
        const double w = test == 1 ? 0.7 : 1.0;
        int rc = sc_ad_levels(test, mode, 0.025, 0.5, 0.01, w, 12, o3);
        tally(rc);
        if (rc == 0) tally(sc_ad_cef(test, 6, pp.data(), o3[0], 0.5, o3[1], w, ao.data()));
      }
      tally(sc_ad_levels(0, 0, 0.05, 0.5, 0.02, 0.5, 12, o3)); tally(sc_ad_levels(0, 1, 0.05, 1.0, 0.0, 2.5, 12, o3));
      ++tried; refused += sc_ad_levels(0, 0, 0.025, 0.5, 0.001, 1.0, 12, o3) != 0;     // first-stage level below the intrinsic boundary (code -3)
      ++tried; refused += sc_ad_levels(3, 1, 0.025, 0.5, 0.0, 1.0, 12, o3) != 0;
      ++tried; refused += sc_ad_levels(0, 1, 1.5, 0.5, 0.0, 1.0, 12, o3) != 0;
      ++tried; refused += sc_ad_levels(0, 1, 0.025, 0.0, 0.0, 1.0, 12, o3) != 0;
      ++tried; refused += sc_ad_levels(0, 1, 0.025, 0.5, 0.0, -1.0, 12, o3) != 0;
      ++tried; refused += sc_ad_levels(1, 1, 0.025, 0.5, 0.0, 1.5, 12, o3) != 0;
      ++tried; refused += sc_ad_levels(2, 1, 0.025, 0.8, 0.0, 1.0, 12, o3) != 0;
      ++tried; refused += sc_ad_levels(0, 1, 0.025, 0.5, 0.0, 1.0, 3, o3) != 0;
      ++tried; refused += sc_ad_levels(0, 1, 0.025, 0.5, 0.0, 1.0, 12, nullptr) != 0;
      ++tried; refused += sc_ad_levels(0, 0, 0.025, 0.5, NAN, 1.0, 12, o3) != 0;
      {   // slice 4: K-stage Fisher test
        double fc[6], fP[6], fa0[5] = {0.5, 0.6, 0.7, 0.8, 0.9}, fsp[6] = {0.005, 0.01, 0.015, 0.02, 0.0225, 0.025};
        for (int K = 1; K <= 6; ++K) for (int mode = 0; mode <= 2; ++mode) { int rc = sc_ad_fisher_k(K, mode, 0.025, fa0, fsp, fc, fP); tally(rc); }
        double one[5] = {1, 1, 1, 1, 1};
        tally(sc_ad_fisher_k(4, 2, 0.025, one, nullptr, fc, fP)); tally(sc_ad_fisher_k(5, 1, 0.05, one, nullptr, fc, fP));
        tally(sc_ad_fisher_p(3, fc, fa0, fP));
        ++tried; refused += sc_ad_fisher_k(0, 1, 0.025, fa0, nullptr, fc, fP) != 0;
        ++tried; refused += sc_ad_fisher_k(7, 1, 0.025, fa0, nullptr, fc, fP) != 0;
        ++tried; refused += sc_ad_fisher_k(3, 3, 0.025, fa0, nullptr, fc, fP) != 0;
        ++tried; refused += sc_ad_fisher_k(3, 1, 1.5, fa0, nullptr, fc, fP) != 0;
        ++tried; refused += sc_ad_fisher_k(3, 1, 0.025, nullptr, nullptr, fc, fP) != 0;
        ++tried; refused += sc_ad_fisher_k(3, 1, 0.025, fa0, nullptr, nullptr, fP) != 0;
        ++tried; refused += sc_ad_fisher_k(3, 0, 0.025, fa0, nullptr, fc, fP) != 0;
        ++tried; refused += sc_ad_fisher_k(3, 0, 0.025, fa0, fsp, fc, fP) != 0;                 // spending does not end at alpha
        double bad[2] = {0.0, 0.5}; ++tried; refused += sc_ad_fisher_k(3, 1, 0.025, bad, nullptr, fc, fP) != 0;
        double cz[3] = {0.0, 0.01, 0.01}; ++tried; refused += sc_ad_fisher_p(3, cz, fa0, fP) != 0;
        ++tried; refused += sc_ad_fisher_p(3, nullptr, fa0, fP) != 0;
      }
      ++tried; refused += sc_ad_cef(0, 6, pp.data(), 0.01, 0.5, 0.005, 1.0, nullptr) != 0;
      ++tried; refused += sc_ad_cef(0, 0, pp.data(), 0.01, 0.5, 0.005, 1.0, ao.data()) != 0;
      ++tried; refused += sc_ad_cef(1, 6, pp.data(), 0.01, 0.5, 1.9, 1.2, ao.data()) != 0;
      ++tried; refused += sc_ad_cef(2, 6, pp.data(), 0.0, 0.5, 1.9, 1.0, ao.data()) != 0;
      V pbad = {0.1, 1.5}; ++tried; refused += sc_ad_cef(0, 2, pbad.data(), 0.01, 0.5, 0.005, 1.0, ao.data()) != 0;
      V inf3 = {10.0, 20.0, 30.0}, lo3 = {-INFINITY, -0.5, 1.6}, up3 = {3.0, 2.3, 1.6}, cr(2);
      for (int at = 1; at <= 2; ++at) { tally(sc_ad_crp_gs(3, inf3.data(), lo3.data(), up3.data(), at, 0.5, 0.0, 12, cr.data()));
                                       tally(sc_ad_crp_gs(3, inf3.data(), lo3.data(), up3.data(), at, 0.5, 0.2, 12, cr.data())); }
      ++tried; refused += sc_ad_crp_gs(3, inf3.data(), lo3.data(), up3.data(), 3, 0.5, 0.0, 12, cr.data()) != 0;
      ++tried; refused += sc_ad_crp_gs(3, inf3.data(), lo3.data(), up3.data(), 0, 0.5, 0.0, 12, cr.data()) != 0;
      ++tried; refused += sc_ad_crp_gs(3, inf3.data(), lo3.data(), up3.data(), 1, NAN, 0.0, 12, cr.data()) != 0;
      ++tried; refused += sc_ad_crp_gs(3, inf3.data(), lo3.data(), up3.data(), 1, 0.5, INFINITY, 12, cr.data()) != 0;
      ++tried; refused += sc_ad_crp_gs(3, inf3.data(), lo3.data(), up3.data(), 1, 0.5, 0.0, 70, cr.data()) != 0;
      ++tried; refused += sc_ad_crp_gs(3, inf3.data(), up3.data(), lo3.data(), 1, 0.5, 0.0, 12, cr.data()) != 0;
      ++tried; refused += sc_ad_crp_gs(3, nullptr, lo3.data(), up3.data(), 1, 0.5, 0.0, 12, cr.data()) != 0;
      // slice 2: conditional power, re-assessed information, futility level
      V aa = {0.0, 0.01, 0.2, 0.5, 1.0}, th = {0.3, 0.3, 0.0, -0.2, 0.3}, i2 = {10.0, 10.0, 0.0, 30.0, 10.0}, o5(5), p5(5), c5 = {0.1, 0.5, 0.9, 0.3, 0.7}, a5(5);
      tally(sc_ad_condpower(5, aa.data(), th.data(), i2.data(), o5.data()));
      tally(sc_ad_reassess(5, aa.data(), th.data(), 0.8, 1.0, 200.0, o5.data(), p5.data()));
      tally(sc_ad_reassess(5, aa.data(), th.data(), 0.8, 0.0, 0.0, o5.data(), p5.data()));
      for (int test = 0; test < 3; ++test) tally(sc_ad_cef_inv(test, 5, c5.data(), th.data(), i2.data(), 0.01, 0.5, test == 0 ? 0.005 : 1.9, test == 1 ? 0.7 : 1.0, a5.data(), o5.data()));
      ++tried; refused += sc_ad_condpower(0, aa.data(), th.data(), i2.data(), o5.data()) != 0;
      ++tried; refused += sc_ad_condpower(5, nullptr, th.data(), i2.data(), o5.data()) != 0;
      V abad = {0.1, 1.5, 0.2, 0.3, 0.4}; ++tried; refused += sc_ad_condpower(5, abad.data(), th.data(), i2.data(), o5.data()) != 0;
      V ibad = {10.0, -1.0, 0.0, 30.0, 10.0}; ++tried; refused += sc_ad_condpower(5, aa.data(), th.data(), ibad.data(), o5.data()) != 0;
      V tbad = {0.3, NAN, 0.0, -0.2, 0.3}; ++tried; refused += sc_ad_condpower(5, aa.data(), tbad.data(), i2.data(), o5.data()) != 0;
      ++tried; refused += sc_ad_reassess(5, aa.data(), th.data(), 1.0, 1.0, 200.0, o5.data(), p5.data()) != 0;
      ++tried; refused += sc_ad_reassess(5, aa.data(), th.data(), 0.0, 1.0, 200.0, o5.data(), p5.data()) != 0;
      ++tried; refused += sc_ad_reassess(5, aa.data(), th.data(), 0.8, 5.0, 1.0, o5.data(), p5.data()) != 0;
      ++tried; refused += sc_ad_reassess(5, aa.data(), th.data(), 0.8, 1.0, INFINITY, o5.data(), p5.data()) != 0;
      ++tried; refused += sc_ad_reassess(5, aa.data(), th.data(), 0.8, 1.0, 9.0, nullptr, p5.data()) != 0;
      V cbad = {0.1, 1.0, 0.9, 0.3, 0.7}; ++tried; refused += sc_ad_cef_inv(0, 5, cbad.data(), th.data(), i2.data(), 0.01, 0.5, 0.005, 1.0, a5.data(), o5.data()) != 0;
      ++tried; refused += sc_ad_cef_inv(3, 5, c5.data(), th.data(), i2.data(), 0.01, 0.5, 0.005, 1.0, a5.data(), o5.data()) != 0;
      ++tried; refused += sc_ad_cef_inv(1, 5, c5.data(), th.data(), i2.data(), 0.01, 0.5, 1.9, 1.5, a5.data(), o5.data()) != 0;
      ++tried; refused += sc_ad_cef_inv(0, 5, c5.data(), th.data(), i2.data(), 0.01, 0.5, 0.005, 1.0, nullptr, o5.data()) != 0;
      // slice 3: overall and repeated p-values, confidence bounds, point estimates
      V q1 = {0.001, 0.02, 0.1, 0.4, 0.8}, q2 = {0.2, 0.05, NAN, 0.3, 0.5}, qs(5), qa(5), qb(5);
      for (int test = 0; test < 2; ++test) for (double a0 : {0.6, 1.0}) {
        const double w = test == 0 ? 1.0 : 0.7;
        tally(sc_ad_pvalue(test, 0.025, 0.004, a0, w, 12, 5, q1.data(), q2.data(), qs.data(), qa.data(), qb.data()));
        V e1 = {0.3, 0.5, 0.1, -0.2, 0.8}, s1 = {0.2, 0.2, 0.3, 0.2, 0.2}, e2 = {0.4, NAN, 0.2, 0.1, 0.5}, s2 = {0.2, NAN, 0.2, 0.3, 0.1}, l1(5), l2(5), l3(5);
        tally(sc_ad_bound(test, 0.025, 0.004, a0, w, 12, 0.025, 5, e1.data(), s1.data(), e2.data(), s2.data(), l1.data(), l2.data(), l3.data()));
        tally(sc_ad_bound(test, 0.025, 0.004, a0, w, 12, 0.5, 5, e1.data(), s1.data(), e2.data(), s2.data(), l1.data(), l2.data(), l3.data()));
      }
      V f1 = {0.3, 0.5, 0.1}, g1 = {0.2, 0.2, 0.3}, f2 = {0.4, 0.2, 0.2}, g2 = {0.2, 0.3, 0.2}, m3(3), x3(3), d3(3);
      tally(sc_ad_estimates(3, f1.data(), g1.data(), f2.data(), g2.data(), 0.7, 0.5, m3.data(), x3.data(), d3.data()));
      // invalid calls
      ++tried; refused += sc_ad_pvalue(2, 0.025, 0.004, 0.6, 1.0, 12, 5, q1.data(), q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      ++tried; refused += sc_ad_pvalue(0, 1.5, 0.004, 0.6, 1.0, 12, 5, q1.data(), q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      ++tried; refused += sc_ad_pvalue(0, 0.025, 0.03, 0.6, 1.0, 12, 5, q1.data(), q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      ++tried; refused += sc_ad_pvalue(0, 0.025, 0.004, 0.003, 1.0, 12, 5, q1.data(), q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      ++tried; refused += sc_ad_pvalue(1, 0.025, 0.004, 0.6, 1.0, 12, 5, q1.data(), q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      ++tried; refused += sc_ad_pvalue(0, 0.025, 0.004, 0.6, -1.0, 12, 5, q1.data(), q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      ++tried; refused += sc_ad_pvalue(0, 0.025, 0.004, 0.6, 1.0, 70, 5, q1.data(), q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      V qbad = {0.001, 1.2, 0.1, 0.4, 0.8}; ++tried; refused += sc_ad_pvalue(0, 0.025, 0.004, 0.6, 1.0, 12, 5, qbad.data(), q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      V q2bad = {0.2, -0.5, NAN, 0.3, 0.5}; ++tried; refused += sc_ad_pvalue(0, 0.025, 0.004, 0.6, 1.0, 12, 5, q1.data(), q2bad.data(), qs.data(), qa.data(), qb.data()) != 0;
      ++tried; refused += sc_ad_pvalue(0, 0.025, 0.004, 0.6, 1.0, 12, 0, q1.data(), q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      ++tried; refused += sc_ad_pvalue(0, 0.025, 0.004, 0.6, 1.0, 12, 5, nullptr, q2.data(), qs.data(), qa.data(), qb.data()) != 0;
      { V e1 = {0.3, 0.5, 0.1, -0.2, 0.8}, s1 = {0.2, 0.2, 0.3, 0.2, 0.2}, e2 = {0.4, 0.3, 0.2, 0.1, 0.5}, s2 = {0.2, 0.2, 0.2, 0.3, 0.1}, l1(5), l2(5), l3(5);
        ++tried; refused += sc_ad_bound(0, 0.025, 0.004, 0.6, 1.0, 12, 0.0, 5, e1.data(), s1.data(), e2.data(), s2.data(), l1.data(), l2.data(), l3.data()) != 0;
        ++tried; refused += sc_ad_bound(0, 0.025, 0.004, 0.6, 1.0, 12, 1.0, 5, e1.data(), s1.data(), e2.data(), s2.data(), l1.data(), l2.data(), l3.data()) != 0;
        V sbad = s1; sbad[2] = -1.0; ++tried; refused += sc_ad_bound(0, 0.025, 0.004, 0.6, 1.0, 12, 0.025, 5, e1.data(), sbad.data(), e2.data(), s2.data(), l1.data(), l2.data(), l3.data()) != 0;
        V s2nan = s2; s2nan[1] = NAN; ++tried; refused += sc_ad_bound(0, 0.025, 0.004, 0.6, 1.0, 12, 0.025, 5, e1.data(), s1.data(), e2.data(), s2nan.data(), l1.data(), l2.data(), l3.data()) != 0;
        V einf = e1; einf[0] = INFINITY; ++tried; refused += sc_ad_bound(0, 0.025, 0.004, 0.6, 1.0, 12, 0.025, 5, einf.data(), s1.data(), e2.data(), s2.data(), l1.data(), l2.data(), l3.data()) != 0;
        ++tried; refused += sc_ad_bound(0, 0.025, 0.004, 0.6, 1.0, 12, 0.025, 5, e1.data(), s1.data(), e2.data(), s2.data(), nullptr, l2.data(), l3.data()) != 0; }
      ++tried; refused += sc_ad_estimates(3, f1.data(), g1.data(), f2.data(), g2.data(), 1.0, 0.5, m3.data(), x3.data(), d3.data()) != 0;
      ++tried; refused += sc_ad_estimates(3, f1.data(), g1.data(), f2.data(), g2.data(), 0.7, 0.0, m3.data(), x3.data(), d3.data()) != 0;
      V gbad = g1; gbad[1] = 0.0; ++tried; refused += sc_ad_estimates(3, f1.data(), gbad.data(), f2.data(), g2.data(), 0.7, 0.5, m3.data(), x3.data(), d3.data()) != 0;
      ++tried; refused += sc_ad_estimates(0, f1.data(), g1.data(), f2.data(), g2.data(), 0.7, 0.5, m3.data(), x3.data(), d3.data()) != 0;
      // slice 5: survival layer
      { V lr3 = {1.1, 2.4, 2.9}, d3e = {60, 150, 210}, r3 = {1, 1.5, 2}, w3 = {1, 1.2, 0.8}, dp3 = {60, 120, 180}, cr3 = {2.8, NAN, 2.0};
        V oz(3), op(3), oi(3), oh(3), oe(3), os(3), ol(3), ou(3);
        for (int mode = 0; mode < 2; ++mode) {
          tally(sc_ad_surv(3, lr3.data(), d3e.data(), r3.data(), mode ? w3.data() : nullptr, mode ? nullptr : dp3.data(), cr3.data(), oz.data(), op.data(), oi.data(), oh.data(), oe.data(), os.data(), ol.data(), ou.data()));
          tally(sc_ad_surv(1, lr3.data(), d3e.data(), r3.data(), mode ? w3.data() : nullptr, mode ? nullptr : dp3.data(), cr3.data(), oz.data(), op.data(), oi.data(), oh.data(), oe.data(), os.data(), ol.data(), ou.data())); }
        auto call = [&](int K, const V& l, const V& dd, const V& rr, const double* w, const double* dp, const V& cr, double* o1) {
          return sc_ad_surv(K, l.data(), dd.data(), rr.data(), w, dp, cr.data(), o1, op.data(), oi.data(), oh.data(), oe.data(), os.data(), ol.data(), ou.data()); };
        ++tried; refused += call(0, lr3, d3e, r3, nullptr, dp3.data(), cr3, oz.data()) != 0;
        ++tried; refused += call(3, lr3, d3e, r3, nullptr, nullptr, cr3, oz.data()) != 0;                      // neither weights nor plan
        ++tried; refused += call(3, lr3, d3e, r3, w3.data(), dp3.data(), cr3, oz.data()) != 0;                 // both
        V dbad = {60, 60, 210}; ++tried; refused += call(3, lr3, dbad, r3, nullptr, dp3.data(), cr3, oz.data()) != 0;
        V dneg = {-5, 60, 210}; ++tried; refused += call(3, lr3, dneg, r3, nullptr, dp3.data(), cr3, oz.data()) != 0;
        V rbad = {1, 0, 2}; ++tried; refused += call(3, lr3, d3e, rbad, nullptr, dp3.data(), cr3, oz.data()) != 0;
        V lbad = {1.1, NAN, 2.9}; ++tried; refused += call(3, lbad, d3e, r3, nullptr, dp3.data(), cr3, oz.data()) != 0;
        V wbad = {1, -1.2, 0.8}; ++tried; refused += call(3, lr3, d3e, r3, wbad.data(), nullptr, cr3, oz.data()) != 0;
        V pbad = {60, 50, 180}; ++tried; refused += call(3, lr3, d3e, r3, nullptr, pbad.data(), cr3, oz.data()) != 0;
        V cbad2 = {2.8, -1.0, 2.0}; ++tried; refused += call(3, lr3, d3e, r3, nullptr, dp3.data(), cbad2, oz.data()) != 0;
        ++tried; refused += call(3, lr3, d3e, r3, nullptr, dp3.data(), cr3, nullptr) != 0;
        ++tried; refused += call(65, lr3, d3e, r3, nullptr, dp3.data(), cr3, oz.data()) != 0; } } }
  {
    // ---- SIM2 slice 1: covariates with Gaussian copula
    { using IV = std::vector<int>;
      const int n = 30, p = 4;
      IV ty = {0, 1, 2, 3}, nl = {0, 0, 3, 0};
      V a = {1.0, 0.4, 0.0, -1.0}, b = {2.0, 0.0, 0.0, 3.0}, pr = {0.2, 0.3, 0.5}, R = {1, .3, .1, 0, .3, 1, 0, .2, .1, 0, 1, 0, 0, .2, 0, 1}, out(n * p);
      tally(sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nl.data(), pr.data(), R.data(), 5, out.data()));
      tally(sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nl.data(), pr.data(), nullptr, 5, out.data()));
      tally(sc_sim_cov(0, p, ty.data(), a.data(), b.data(), nl.data(), pr.data(), nullptr, 5, out.data()));
      ++tried; refused += sc_sim_cov(-1, p, ty.data(), a.data(), b.data(), nl.data(), pr.data(), nullptr, 5, out.data()) != 0;
      ++tried; refused += sc_sim_cov(n, 0, ty.data(), a.data(), b.data(), nl.data(), pr.data(), nullptr, 5, out.data()) != 0;
      ++tried; refused += sc_sim_cov(n, p, nullptr, a.data(), b.data(), nl.data(), pr.data(), nullptr, 5, out.data()) != 0;
      ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nl.data(), pr.data(), nullptr, 5, nullptr) != 0;
      { IV tb = {0, 1, 2, 9}; ++tried; refused += sc_sim_cov(n, p, tb.data(), a.data(), b.data(), nl.data(), pr.data(), nullptr, 5, out.data()) != 0; }
      { V ab = a; ab[0] = NAN; ++tried; refused += sc_sim_cov(n, p, ty.data(), ab.data(), b.data(), nl.data(), pr.data(), nullptr, 5, out.data()) != 0; }
      { V bb = b; bb[0] = 0.0; ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), bb.data(), nl.data(), pr.data(), nullptr, 5, out.data()) != 0; }
      { V ab = a; ab[1] = 1.5; ++tried; refused += sc_sim_cov(n, p, ty.data(), ab.data(), b.data(), nl.data(), pr.data(), nullptr, 5, out.data()) != 0; }
      { V bb = b; bb[3] = -3.0; ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), bb.data(), nl.data(), pr.data(), nullptr, 5, out.data()) != 0; }
      { V pb = {0.2, 0.3, 0.6}; ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nl.data(), pb.data(), nullptr, 5, out.data()) != 0; }
      { V pb = {-0.2, 0.7, 0.5}; ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nl.data(), pb.data(), nullptr, 5, out.data()) != 0; }
      { IV nb = {0, 0, 1, 0}; ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nb.data(), pr.data(), nullptr, 5, out.data()) != 0; }
      { V Rb = R; Rb[0] = 2.0; ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nl.data(), pr.data(), Rb.data(), 5, out.data()) != 0; }
      { V Rb = R; Rb[1] = 0.9; ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nl.data(), pr.data(), Rb.data(), 5, out.data()) != 0; }
      { V Rb = {1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1}; ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nl.data(), pr.data(), Rb.data(), 5, out.data()) != 0; }
      { V Rb = R; Rb[1] = Rb[4] = 1.5; ++tried; refused += sc_sim_cov(n, p, ty.data(), a.data(), b.data(), nl.data(), pr.data(), Rb.data(), 5, out.data()) != 0; }
    }
    // ---- SIM2 slice 4: frailties
    { const int n = 30, m = 3;
      V R = {1, .5, .2, .5, 1, .3, .2, .3, 1}, out(n * m);
      { std::vector<int> dist = {0, 7}, af = {8, 4}, pp = {1, 1}, xo = {0, 0}, nk = {0, 1}; V kn = {1.0}, th = {0.0, 0.2, 0.0, 0.1, 0.3}, Xa(n, 0.5), tm(n), tl(n), cl(n); std::vector<int> cs(n); int br = 0, bc = 0;
        tally(sc_sim_additive_check(n, 2, 1, dist.data(), af.data(), pp.data(), xo.data(), nk.data(), kn.data(), th.data(), Xa.data(), &br, &bc));
        tally(sc_sim_cs(n, 2, 0, 1, dist.data(), af.data(), pp.data(), xo.data(), nk.data(), kn.data(), th.data(), Xa.data(), 3.0, 5, tm.data(), cs.data(), tl.data(), cl.data()));
        ++tried; refused += sc_sim_additive_check(n, 2, 1, dist.data(), af.data(), pp.data(), xo.data(), nk.data(), kn.data(), th.data(), Xa.data(), nullptr, &bc) != 0;
        { std::vector<int> bad = {12, 4}; ++tried; refused += sc_sim_additive_check(n, 2, 1, dist.data(), bad.data(), pp.data(), xo.data(), nk.data(), kn.data(), th.data(), Xa.data(), &br, &bc) != 0; }
        { std::vector<int> d3 = {3, 7}; ++tried; refused += sc_sim_additive_check(n, 2, 1, d3.data(), af.data(), pp.data(), xo.data(), nk.data(), kn.data(), th.data(), Xa.data(), &br, &bc) != 0; } }
      { V F(n * m), risk(n, 0.3), sc(n), pr(n), thr = {0.0, 0.2, 0.5}, pc = {0.1, 0.5}, o(12), cv(2), nb(3), na(3);
        for (int i = 0; i < n; ++i) for (int g = 0; g < m; ++g) F[i * m + g] = 0.1 * (g + 1) + 0.005 * i;
        tally(sc_sim_marker(n, risk.data(), 0.5, 0.1, 0.9, 5, sc.data(), pr.data())); tally(sc_sim_marker(0, risk.data(), 0.0, 0.0, 1.0, 5, sc.data(), pr.data()));
        for (double s : {0.0, 0.01, 1.5}) tally(sc_sim_marker_truth(n, m, F.data(), s, 0.1, 0.9, 3, thr.data(), 2, pc.data(), o.data(), cv.data(), nb.data(), na.data()));
        tally(sc_sim_marker_truth(1, 1, F.data(), 0.5, 0.0, 1.0, 0, nullptr, 0, nullptr, o.data(), nullptr, nullptr, nullptr));
        ++tried; refused += sc_sim_marker(n, nullptr, 0.5, 0.0, 1.0, 5, sc.data(), pr.data()) != 0;
        ++tried; refused += sc_sim_marker(n, risk.data(), 0.001, 0.0, 1.0, 5, sc.data(), pr.data()) != 0;
        ++tried; refused += sc_sim_marker(n, risk.data(), 0.5, 0.0, 0.0, 5, sc.data(), pr.data()) != 0;
        ++tried; refused += sc_sim_marker_truth(0, m, F.data(), 0.5, 0.0, 1.0, 3, thr.data(), 2, pc.data(), o.data(), cv.data(), nb.data(), na.data()) != 0;
        ++tried; refused += sc_sim_marker_truth(n, m, F.data(), 0.5, 0.0, 1.0, 3, nullptr, 2, pc.data(), o.data(), cv.data(), nb.data(), na.data()) != 0;
        F[1] = 0.0; ++tried; refused += sc_sim_marker_truth(n, m, F.data(), 0.5, 0.0, 1.0, 3, thr.data(), 2, pc.data(), o.data(), cv.data(), nb.data(), na.data()) != 0;
        risk[0] = 1.5; ++tried; refused += sc_sim_marker(n, risk.data(), 0.5, 0.0, 1.0, 5, sc.data(), pr.data()) != 0; }
      { V lz(n, 0.2), u(n); tally(sc_sim_cluster_uniform(n, 0.5, lz.data(), 5, u.data())); tally(sc_sim_cluster_uniform(0, 0.5, lz.data(), 5, u.data()));
        ++tried; refused += sc_sim_cluster_uniform(-1, 0.5, lz.data(), 5, u.data()) != 0;
        ++tried; refused += sc_sim_cluster_uniform(n, 0.0, lz.data(), 5, u.data()) != 0;
        ++tried; refused += sc_sim_cluster_uniform(n, 0.5, nullptr, 5, u.data()) != 0;
        ++tried; refused += sc_sim_cluster_uniform(n, 0.5, lz.data(), 5, nullptr) != 0;
        lz[0] = NAN; ++tried; refused += sc_sim_cluster_uniform(n, 0.5, lz.data(), 5, u.data()) != 0; }
      tally(sc_sim_frailty(n, m, 0, 0.5, nullptr, 5, out.data()));
      tally(sc_sim_frailty(n, m, 1, 0.5, R.data(), 5, out.data()));
      tally(sc_sim_frailty(n, m, 0, 2.0, R.data(), 5, out.data()));
      tally(sc_sim_frailty(n, 1, 1, 0.3, nullptr, 5, out.data()));
      tally(sc_sim_frailty(0, m, 0, 0.5, nullptr, 5, out.data()));
      ++tried; refused += sc_sim_frailty(-1, m, 0, 0.5, nullptr, 5, out.data()) != 0;
      ++tried; refused += sc_sim_frailty(n, 0, 0, 0.5, nullptr, 5, out.data()) != 0;
      ++tried; refused += sc_sim_frailty(n, m, 0, 0.5, nullptr, 5, nullptr) != 0;
      ++tried; refused += sc_sim_frailty(n, m, 2, 0.5, nullptr, 5, out.data()) != 0;
      ++tried; refused += sc_sim_frailty(n, m, 0, 0.0, nullptr, 5, out.data()) != 0;
      ++tried; refused += sc_sim_frailty(n, m, 0, NAN, nullptr, 5, out.data()) != 0;
      { V Rb = R; Rb[0] = 2.0; ++tried; refused += sc_sim_frailty(n, m, 0, 0.5, Rb.data(), 5, out.data()) != 0; }
      { V Rb = R; Rb[1] = 0.9; ++tried; refused += sc_sim_frailty(n, m, 0, 0.5, Rb.data(), 5, out.data()) != 0; }
      { V Rb = {1, 1, 1, 1, 1, 1, 1, 1, 1}; ++tried; refused += sc_sim_frailty(n, m, 0, 0.5, Rb.data(), 5, out.data()) != 0; }
    }
    // ---- SIM3 slice 1: time-varying effects on the cause-specific hazards
    { using IV = std::vector<int>;
      const int n = 30, m = 4, nt = 4;
      IV dist = {1, 7}, aft = {0, 0}, pp = {1, 0}, xo = {0, 1}, nk = {0, 2}, tc = {0, 0, 0, 1}, ty = {0, 1, 2, 2};
      V kn = {1.0, 3.0}, th = {-1.6, 0.5, 0.3, -2.0, 0.4, 0.1}, X(n), W(n * nt), cut = {0.0, 0.0, 1.5, 2.0}, cf = {0.2, -0.3, 0.7, -0.5};
      V time(n), tl(n), cl(n), times = {0.0, 1e-12, 1.0, 6.0}, cif(n * m * 2), surv(n * m), rm(n);
      std::vector<int> cause(n);
      for (int i = 0; i < n; ++i) { X[i] = (i % 3) * 0.5 - 0.5; for (int j = 0; j < nt; ++j) W[i * nt + j] = X[i]; }
      auto gen = [&](int nn, int ntt, const int* c, const int* t, const double* cu, const double* co, const double* w, const double* thp, double tau, double* out) {
        return sc_sim_tt(nn, 2, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), kn.data(), thp, X.data(), ntt, c, t, cu, co, w, tau, 11, out, cause.data(), tl.data(), cl.data());
      };
      auto tru = [&](int nn, int ntt, const int* c, const double* cu, const double* w, const double* tm, double tau, double* out) {
        return sc_sim_tt_truth(nn, 2, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), kn.data(), th.data(), X.data(), ntt, c, ty.data(), cu, cf.data(), w, m, tm, tau, out, surv.data(), rm.data());
      };
      tally(gen(n, nt, tc.data(), ty.data(), cut.data(), cf.data(), W.data(), th.data(), 8.0, time.data()));
      tally(gen(n, 0, nullptr, nullptr, nullptr, nullptr, nullptr, th.data(), INFINITY, time.data()));
      tally(gen(0, nt, tc.data(), ty.data(), cut.data(), cf.data(), W.data(), th.data(), 8.0, time.data()));
      tally(tru(n, nt, tc.data(), cut.data(), W.data(), times.data(), 8.0, cif.data()));
      tally(tru(n, nt, tc.data(), cut.data(), W.data(), times.data(), 0.0, cif.data()));
      ++tried; refused += gen(-1, nt, tc.data(), ty.data(), cut.data(), cf.data(), W.data(), th.data(), 8.0, time.data()) != 0;
      ++tried; refused += gen(n, -1, tc.data(), ty.data(), cut.data(), cf.data(), W.data(), th.data(), 8.0, time.data()) != 0;
      ++tried; refused += gen(n, nt, nullptr, ty.data(), cut.data(), cf.data(), W.data(), th.data(), 8.0, time.data()) != 0;
      ++tried; refused += gen(n, nt, tc.data(), ty.data(), cut.data(), cf.data(), nullptr, th.data(), 8.0, time.data()) != 0;
      ++tried; refused += gen(n, nt, tc.data(), ty.data(), cut.data(), cf.data(), W.data(), th.data(), 0.0, time.data()) != 0;
      ++tried; refused += gen(n, nt, tc.data(), ty.data(), cut.data(), cf.data(), W.data(), th.data(), 8.0, nullptr) != 0;
      { IV b = tc; b[0] = 2; ++tried; refused += gen(n, nt, b.data(), ty.data(), cut.data(), cf.data(), W.data(), th.data(), 8.0, time.data()) != 0; }
      { IV b = ty; b[0] = 3; ++tried; refused += gen(n, nt, tc.data(), b.data(), cut.data(), cf.data(), W.data(), th.data(), 8.0, time.data()) != 0; }
      { V b = cut; b[2] = 0.0; ++tried; refused += gen(n, nt, tc.data(), ty.data(), b.data(), cf.data(), W.data(), th.data(), 8.0, time.data()) != 0; }
      { V b = cf; b[1] = NAN; ++tried; refused += gen(n, nt, tc.data(), ty.data(), cut.data(), b.data(), W.data(), th.data(), 8.0, time.data()) != 0; }
      { V b = W; b[5] = INFINITY; ++tried; refused += gen(n, nt, tc.data(), ty.data(), cut.data(), cf.data(), b.data(), th.data(), 8.0, time.data()) != 0; }
      { V b = cf; b[1] = 50.0; ++tried; refused += gen(n, nt, tc.data(), ty.data(), cut.data(), b.data(), W.data(), th.data(), 8.0, time.data()) != 0; }   // hazard not integrable at zero
      ++tried; refused += tru(0, nt, tc.data(), cut.data(), W.data(), times.data(), 8.0, cif.data()) != 0;
      ++tried; refused += tru(n, nt, tc.data(), cut.data(), W.data(), times.data(), -1.0, cif.data()) != 0;
      ++tried; refused += tru(n, nt, tc.data(), cut.data(), W.data(), times.data(), 8.0, nullptr) != 0;
      { V b = {1.0, 0.5, 2.0, 3.0}; ++tried; refused += tru(n, nt, tc.data(), cut.data(), W.data(), b.data(), 8.0, cif.data()) != 0; }
    }
    // ---- SIM3 slice 2: time-varying effects on the subdistribution hazard and on spline baselines of the cumulative incidence
    { using IV = std::vector<int>;
      const int n = 30, m = 3, nt = 3;
      IV dist = {1, 0}, aft = {0, 0}, pp = {0, 0}, xo = {1, 1}, nk = {0, 0}, ty = {0, 1, 2};
      V th = {0.0, 0.0, -0.7}, beta = {0.5}, X(n), W(n * nt), cut = {0.0, 0.0, 1.0}, cf = {-0.2, 0.3, 0.7}, tm(n), tl(n), cl(n), times = {0.0, 1.0, 6.0}, cif(n * m * 2), surv(n * m), rm(n);
      IV cs(n);
      for (int i = 0; i < n; ++i) { X[i] = i % 2; for (int j = 0; j < nt; ++j) W[i * nt + j] = X[i]; }
      auto gen = [&](int nn, int ntt, const double* co, const double* w, double p0, double tau, double* out) {
        return sc_sim_sd_tt(nn, 1, 0, 1, beta.data(), p0, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), ntt, ty.data(), cut.data(), co, w, tau, 7, nullptr, out, cs.data(), tl.data(), cl.data()); };
      auto tru = [&](int nn, int ntt, const double* w, const double* tt, double tau, double* out) {
        return sc_sim_sd_tt_truth(nn, 1, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), ntt, ty.data(), cut.data(), cf.data(), w, m, tt, tau, out, surv.data(), rm.data()); };
      tally(gen(n, nt, cf.data(), W.data(), 0.6, 5.0, tm.data()));
      tally(gen(n, 0, nullptr, nullptr, 0.6, INFINITY, tm.data()));
      tally(gen(0, nt, cf.data(), W.data(), 0.6, 5.0, tm.data()));
      { V up = {3.0, 0.0, 0.0}; tally(gen(n, nt, up.data(), W.data(), 0.6, 50.0, tm.data())); }
      tally(tru(n, nt, W.data(), times.data(), 5.0, cif.data()));
      tally(tru(n, nt, W.data(), times.data(), 0.0, cif.data()));
      ++tried; refused += gen(-1, nt, cf.data(), W.data(), 0.6, 5.0, tm.data()) != 0;
      ++tried; refused += gen(n, -1, cf.data(), W.data(), 0.6, 5.0, tm.data()) != 0;
      ++tried; refused += gen(n, nt, nullptr, W.data(), 0.6, 5.0, tm.data()) != 0;
      ++tried; refused += gen(n, nt, cf.data(), nullptr, 0.6, 5.0, tm.data()) != 0;
      ++tried; refused += gen(n, nt, cf.data(), W.data(), 1.0, 5.0, tm.data()) != 0;
      ++tried; refused += gen(n, nt, cf.data(), W.data(), 0.6, 0.0, tm.data()) != 0;
      ++tried; refused += gen(n, nt, cf.data(), W.data(), 0.6, 5.0, nullptr) != 0;
      { V b = {0.0, -3.0, 0.0}; ++tried; refused += gen(n, nt, b.data(), W.data(), 0.6, 5.0, tm.data()) != 0; }      // not integrable at zero
      ++tried; refused += tru(0, nt, W.data(), times.data(), 5.0, cif.data()) != 0;
      ++tried; refused += tru(n, nt, W.data(), times.data(), -1.0, cif.data()) != 0;
      ++tried; refused += tru(n, nt, W.data(), times.data(), 5.0, nullptr) != 0;
      { V b = {2.0, 1.0, 3.0}; ++tried; refused += tru(n, nt, W.data(), b.data(), 5.0, cif.data()) != 0; }

      IV af = {0, 0}, bs = {7, 7}, nkn = {3, 3}, use = {0, 1, 1, 0, 0, 0};
      V av = {0.0, 0.0}, kn = {-3.0, -0.8, 0.7, -3.0, -0.8, 0.7}, tc = {-3.5, 2.2, 0.1, 0.4, 0.5, 0.05, -4.0, 2.0, 0.0, -0.3}, pl(n * 2);
      int bad = 0;
      auto dg = [&](int nn, int K, int ntv, const double* tv, const int* u, const V& t, double tau) {
        return sc_sim_dcif_tvc(nn, 1, K, af.data(), av.data(), bs.data(), nkn.data(), kn.data(), t.data(), X.data(), ntv, tv, u, 0, 0, 0, 0, 0, nullptr, nullptr, nullptr, tau, 7, nullptr, tm.data(), cs.data(), tl.data(), cl.data(), &bad); };
      auto dt = [&](int nn, int ntv, const double* tv, const int* u, const V& t, const double* tt, double tau, double hz) {
        return sc_sim_dcif_tvc_truth(nn, 1, 2, af.data(), av.data(), bs.data(), nkn.data(), kn.data(), t.data(), X.data(), ntv, tv, u, hz, m, tt, tau, cif.data(), pl.data(), surv.data(), rm.data(), &bad); };
      V t3 = {0.3, 1.0, 2.0};
      tally(dg(n, 2, 1, X.data(), use.data(), tc, 2.0));
      tally(dg(0, 2, 1, X.data(), use.data(), tc, 2.0));
      tally(dg(n, 1, 1, X.data(), use.data(), tc, INFINITY));
      { V t0 = {-3.5, 2.2, 0.1, 0.4, -4.0, 2.0, 0.0, -0.3}; tally(dg(n, 2, 0, nullptr, nullptr, t0, 2.0)); }
      tally(dt(n, 1, X.data(), use.data(), tc, t3.data(), 2.0, 2.0));
      tally(dt(n, 1, X.data(), use.data(), tc, t3.data(), 0.0, 2.0));
      ++tried; refused += dg(n, 2, -1, X.data(), use.data(), tc, 2.0) != 0;
      ++tried; refused += dg(n, 2, 1, nullptr, use.data(), tc, 2.0) != 0;
      ++tried; refused += dg(n, 2, 1, X.data(), nullptr, tc, 2.0) != 0;
      ++tried; refused += dg(n, 2, 1, X.data(), use.data(), tc, INFINITY) == -4;
      { IV u = use; u[0] = 1; ++tried; refused += dg(n, 2, 1, X.data(), u.data(), tc, 2.0) != 0; }                    // intercept
      { V b = tc; b[4] = -5.0; ++tried; refused += dg(n, 2, 1, X.data(), use.data(), b, 2.0) == -3 && bad == 2; }     // not increasing
      ++tried; refused += dg(n, 2, 1, X.data(), use.data(), tc, 50.0) != 0;                                          // sum above one at the horizon
      ++tried; refused += dt(n, 1, X.data(), use.data(), tc, t3.data(), 2.0, 1.0) == -4;
      ++tried; refused += dt(n, 1, X.data(), use.data(), tc, t3.data(), 2.0, INFINITY) == -4;
      ++tried; refused += dt(0, 1, X.data(), use.data(), tc, t3.data(), 2.0, 2.0) != 0;
      ++tried; refused += dt(n, 1, nullptr, use.data(), tc, t3.data(), 2.0, 2.0) != 0;
    }
    // ---- SIM2 slice 5: cure models
    { using IV = std::vector<int>;
      const int n = 40, pz = 1, m = 3;
      IV dist = {1}, aft = {0}, pp = {1}, xo = {0}, nk = {0};
      V th = {-1.6, 0.5, 0.3}, X(n), Z(n), time(n), tl(n), cl(n), gam = {-0.8}, times = {0.0, 1.0, 5.0}, pi(n), surv(n * m), rm(n);
      std::vector<int> cause(n);
      for (int i = 0; i < n; ++i) { X[i] = 0.1 * (i % 7); Z[i] = i % 2; }
      for (int mix = 0; mix <= 1; ++mix) {
        tally(sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()));
        tally(sc_sim_cure(n, mix, 1, 0, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), nullptr, 3.0, nullptr, 1e300, 7, time.data(), cause.data(), tl.data(), cl.data()));
        tally(sc_sim_cure(0, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()));
        tally(sc_sim_cure_truth(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), m, times.data(), 10.0, pi.data(), surv.data(), rm.data()));
        ++tried; refused += sc_sim_cure(-1, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0;
        ++tried; refused += sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), nullptr, Z.data(), -0.8, gam.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0;
        ++tried; refused += sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), nullptr, -0.8, gam.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0;
        ++tried; refused += sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, nullptr, 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0;
        ++tried; refused += sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), 10.0, 7, nullptr, cause.data(), tl.data(), cl.data()) != 0;
        ++tried; refused += sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), 0.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0;
        ++tried; refused += sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), NAN, gam.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0;
        { V g2 = {INFINITY}; ++tried; refused += sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, g2.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0; }
        { V Xb = X; Xb[3] = NAN; ++tried; refused += sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), Xb.data(), Z.data(), -0.8, gam.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0; }
        { V Zb = Z; Zb[3] = NAN; ++tried; refused += sc_sim_cure(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Zb.data(), -0.8, gam.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0; }
        ++tried; refused += sc_sim_cure_truth(0, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), m, times.data(), 10.0, pi.data(), surv.data(), rm.data()) != 0;
        ++tried; refused += sc_sim_cure_truth(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), m, times.data(), -1.0, pi.data(), surv.data(), rm.data()) != 0;
        tally(sc_sim_cure_truth(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), m, times.data(), 0.0, pi.data(), surv.data(), rm.data()));
        ++tried; refused += sc_sim_cure_truth(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), m, times.data(), 10.0, nullptr, surv.data(), rm.data()) != 0;
        { V tb = {1.0, 0.5, 2.0}; ++tried; refused += sc_sim_cure_truth(n, mix, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), m, tb.data(), 10.0, pi.data(), surv.data(), rm.data()) != 0; }
      }
      ++tried; refused += sc_sim_cure(n, 2, 1, pz, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), Z.data(), -0.8, gam.data(), 10.0, 7, time.data(), cause.data(), tl.data(), cl.data()) != 0;
    }
    // ---- SIM2 slice 5b: calibration to targets
    { using IV = std::vector<int>;
      const int n = 60, K = 2;
      IV dist = {0}, aft = {0}, pp = {1}, xo = {0}, nk = {0}, cause(n);
      V th = {-1.0, 0.4}, X(n), time(n), sh = {2.0, 1.0}, prob(K + 1), step(K);
      double lam = 0, mn = 0, mx = 0;
      for (int i = 0; i < n; ++i) { X[i] = i % 2; time[i] = 0.1 * (i + 1); cause[i] = i % 3; }
      auto call = [&](int nn, int KK, int kind, double a, double b, double target, const double* s, const double* t, const int* c, const double* x) {
        return sc_sim_calib(nn, KK, t, c, kind, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), x, a, b, target, s, &lam, prob.data(), step.data(), &mn, &mx);
      };
      tally(call(n, K, 0, 0, 0, 0.5, sh.data(), time.data(), cause.data(), X.data()));
      tally(call(n, K, 1, 0.0, 5.0, 0.5, sh.data(), time.data(), cause.data(), X.data()));
      tally(call(n, K, -1, 0, 0, -1.0, sh.data(), time.data(), cause.data(), X.data()));
      tally(call(n, K, 0, 0, 0, -1.0, nullptr, time.data(), cause.data(), X.data()));
      ++tried; refused += call(n, K, 0, 0, 0, 0.1, nullptr, time.data(), cause.data(), X.data()) != 0;      // below the share already censored
      ++tried; refused += call(n, K, -1, 0, 0, 0.5, nullptr, time.data(), cause.data(), X.data()) != 0;
      ++tried; refused += call(0, K, 0, 0, 0, 0.5, nullptr, time.data(), cause.data(), X.data()) != 0;
      ++tried; refused += call(n, 0, 0, 0, 0, 0.5, nullptr, time.data(), cause.data(), X.data()) != 0;
      ++tried; refused += call(n, 1, 0, 0, 0, 0.5, nullptr, time.data(), cause.data(), X.data()) != 0;      // cause code above K
      ++tried; refused += call(n, K, 2, 0, 0, 0.5, nullptr, time.data(), cause.data(), X.data()) != 0;
      ++tried; refused += call(n, K, 1, 3.0, 1.0, 0.5, nullptr, time.data(), cause.data(), X.data()) != 0;
      ++tried; refused += call(n, K, 0, 0, 0, 1.0, nullptr, time.data(), cause.data(), X.data()) != 0;
      ++tried; refused += call(n, K, 0, 0, 0, 0.5, nullptr, nullptr, cause.data(), X.data()) != 0;
      ++tried; refused += call(n, K, 0, 0, 0, 0.5, nullptr, time.data(), nullptr, X.data()) != 0;
      ++tried; refused += call(n, K, 0, 0, 0, 0.5, nullptr, time.data(), cause.data(), nullptr) != 0;
      { V s0 = {1.0, 0.0}; ++tried; refused += call(n, K, 0, 0, 0, 0.5, s0.data(), time.data(), cause.data(), X.data()) != 0; }
      { V tb = time; tb[1] = INFINITY; ++tried; refused += call(n, K, 0, 0, 0, 0.5, nullptr, tb.data(), cause.data(), X.data()) != 0; }
      { V Xb = X; Xb[1] = NAN; ++tried; refused += call(n, K, 0, 0, 0, 0.5, nullptr, time.data(), cause.data(), Xb.data()) != 0; }
      { IV c1(n, 1); ++tried; refused += call(n, K, 0, 0, 0, 0.5, sh.data(), time.data(), c1.data(), X.data()) != 0; }   // cause 2 without events
    }
    // ---- SIM2 slice 2: censoring times of one mechanism
    { using IV = std::vector<int>;
      const int n = 30;
      IV dist = {1}, aft = {0}, pp = {1}, xo = {0}, nk = {0};
      V th = {-1.0, 0.5, 0.3}, X(n), out(n);
      for (int i = 0; i < n; ++i) X[i] = i % 2;
      tally(sc_sim_censor(n, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 0.0, 0.0, 5, nullptr, out.data()));
      tally(sc_sim_censor(n, 1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 1.0, 4.0, 5, nullptr, out.data()));
      tally(sc_sim_censor(0, 1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 0.0, 4.0, 5, nullptr, out.data()));
      ++tried; refused += sc_sim_censor(-1, 1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 0.0, 4.0, 5, nullptr, out.data()) != 0;
      ++tried; refused += sc_sim_censor(n, 1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 0.0, 4.0, 5, nullptr, nullptr) != 0;
      ++tried; refused += sc_sim_censor(n, 2, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 0.0, 4.0, 5, nullptr, out.data()) != 0;
      ++tried; refused += sc_sim_censor(n, 1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 4.0, 4.0, 5, nullptr, out.data()) != 0;
      ++tried; refused += sc_sim_censor(n, 1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, -1.0, 4.0, 5, nullptr, out.data()) != 0;
      ++tried; refused += sc_sim_censor(n, 1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 0.0, NAN, 5, nullptr, out.data()) != 0;
      ++tried; refused += sc_sim_censor(n, 0, 1, nullptr, aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 0.0, 0.0, 5, nullptr, out.data()) != 0;
      ++tried; refused += sc_sim_censor(n, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), nullptr, 0.0, 0.0, 5, nullptr, out.data()) != 0;
      { V tb = th; tb[1] = NAN; ++tried; refused += sc_sim_censor(n, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, tb.data(), X.data(), 0.0, 0.0, 5, nullptr, out.data()) != 0; }
      { V Xb = X; Xb[3] = INFINITY; ++tried; refused += sc_sim_censor(n, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), Xb.data(), 0.0, 0.0, 5, nullptr, out.data()) != 0; }
      { IV xb = {1}; ++tried; refused += sc_sim_censor(n, 0, 1, dist.data(), aft.data(), pp.data(), xb.data(), nk.data(), nullptr, th.data(), X.data(), 0.0, 0.0, 5, nullptr, out.data()) != 0; }
      { V cin(n, 1.5); tally(sc_sim_censor(n, 1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 1.0, 4.0, 5, cin.data(), out.data())); }
      { V cx(n, 2.0), tmv(n, 3.0), clv(n, INFINITY); std::vector<int> cav(n, 1);
        tally(sc_sim_apply_censor(n, cx.data(), tmv.data(), cav.data(), clv.data()));
        tally(sc_sim_apply_censor(0, cx.data(), tmv.data(), cav.data(), clv.data()));
        ++tried; refused += sc_sim_apply_censor(-1, cx.data(), tmv.data(), cav.data(), clv.data()) != 0;
        ++tried; refused += sc_sim_apply_censor(n, nullptr, tmv.data(), cav.data(), clv.data()) != 0;
        ++tried; refused += sc_sim_apply_censor(n, cx.data(), nullptr, cav.data(), clv.data()) != 0;
        ++tried; refused += sc_sim_apply_censor(n, cx.data(), tmv.data(), nullptr, clv.data()) != 0;
        ++tried; refused += sc_sim_apply_censor(n, cx.data(), tmv.data(), cav.data(), nullptr) != 0;
        { V cb = cx; cb[2] = NAN; ++tried; refused += sc_sim_apply_censor(n, cb.data(), tmv.data(), cav.data(), clv.data()) != 0; }
        { V cb = cx; cb[2] = 0.0; ++tried; refused += sc_sim_apply_censor(n, cb.data(), tmv.data(), cav.data(), clv.data()) != 0; } }
    }
    // ---- SIM3 slice 3: interval censoring by examination times
    { const int n = 20, m = 3;
      V vis = {1.0, 2.0, 4.0}, tl(n, 3.0), cl(n, INFINITY), lo(n), hi(n); std::vector<int> ca(n, 1), st(n), ne(n);
      tl[0] = INFINITY; ca[0] = 0;
      tally(sc_sim_interval(n, m, vis.data(), 0.2, 0.5, INFINITY, tl.data(), cl.data(), ca.data(), 7, lo.data(), hi.data(), st.data(), ne.data()));
      tally(sc_sim_interval(n, 1, vis.data(), 0.0, 0.0, 5.0, tl.data(), cl.data(), ca.data(), 7, lo.data(), hi.data(), st.data(), ne.data()));
      tally(sc_sim_interval(0, m, vis.data(), 0.0, 0.0, 5.0, tl.data(), cl.data(), ca.data(), 7, lo.data(), hi.data(), st.data(), ne.data()));
      auto bad = [&](int nn, int mm, const double* v, double mi, double ji, double ta) {
        ++tried; refused += sc_sim_interval(nn, mm, v, mi, ji, ta, tl.data(), cl.data(), ca.data(), 7, lo.data(), hi.data(), st.data(), ne.data()) != 0; };
      bad(-1, m, vis.data(), 0.0, 0.0, 5.0); bad(n, 0, vis.data(), 0.0, 0.0, 5.0); bad(n, m, nullptr, 0.0, 0.0, 5.0); bad(n, m, vis.data(), 1.0, 0.0, 5.0);
      bad(n, m, vis.data(), NAN, 0.0, 5.0); bad(n, m, vis.data(), 0.0, -1.0, 5.0); bad(n, m, vis.data(), 0.0, 0.0, 0.0);
      { V vb = {1.0, 1.0, 4.0}; bad(n, m, vb.data(), 0.0, 0.0, 5.0); }
      { V t2 = tl; t2[1] = NAN; ++tried; refused += sc_sim_interval(n, m, vis.data(), 0.0, 0.0, 5.0, t2.data(), cl.data(), ca.data(), 7, lo.data(), hi.data(), st.data(), ne.data()) != 0; }
      ++tried; refused += sc_sim_interval(n, m, vis.data(), 0.0, 0.0, 5.0, tl.data(), cl.data(), ca.data(), 7, nullptr, hi.data(), st.data(), ne.data()) != 0;
    }
    // ---- SIM3 slice 4: logistic treatment assignment and competing events in discrete time
    { const int n = 20, nk = 3;
      V br = {0.0, 1.0, 2.0, 4.0}, X(2 * n), al(2 * nk, -1.5), B(2 * nk, 0.3), tm(n), tl(n), cl(n), out(n), gm = {0.5, -0.2}, ti = {0.0, 1.0, 3.0, 9.0}; std::vector<int> ca(n);
      for (int i = 0; i < n; ++i) { X[2 * i] = i % 2; X[2 * i + 1] = i % 2; }
      V cif(n * 4 * 2), sv(n * 4), rm(n);
      tally(sc_sim_binary_logit(n, 2, X.data(), -0.3, gm.data(), 5, out.data()));
      tally(sc_sim_binary_logit(n, 0, nullptr, 0.2, nullptr, 5, out.data()));
      tally(sc_sim_binary_logit(0, 2, X.data(), -0.3, gm.data(), 5, out.data()));
      tally(sc_sim_normal_linear(n, 2, X.data(), 1.0, gm.data(), 0.5, 5, out.data()));
      tally(sc_sim_normal_linear(n, 0, nullptr, 1.0, nullptr, 0.0, 5, out.data()));
      tally(sc_sim_normal_linear(0, 2, X.data(), 1.0, gm.data(), 0.5, 5, out.data()));
      ++tried; refused += sc_sim_normal_linear(n, 2, X.data(), 1.0, gm.data(), -1.0, 5, out.data()) != 0;
      ++tried; refused += sc_sim_normal_linear(n, 2, nullptr, 1.0, gm.data(), 1.0, 5, out.data()) != 0;
      ++tried; refused += sc_sim_normal_linear(-1, 2, X.data(), 1.0, gm.data(), 1.0, 5, out.data()) != 0;
      ++tried; refused += sc_sim_normal_linear(n, 2, X.data(), std::nan(""), gm.data(), 1.0, 5, out.data()) != 0;
      ++tried; refused += sc_sim_normal_linear(n, 2, X.data(), 1.0, gm.data(), 1.0, 5, nullptr) != 0;
      tally(sc_sim_discrete(n, nk, br.data(), 1, 2, X.data(), al.data(), B.data(), INFINITY, 7, tm.data(), ca.data(), tl.data(), cl.data()));
      tally(sc_sim_discrete(n, nk, br.data(), 0, 0, nullptr, al.data(), nullptr, 2.5, 7, tm.data(), ca.data(), tl.data(), cl.data()));
      tally(sc_sim_discrete_truth(n, nk, br.data(), 1, 2, X.data(), al.data(), B.data(), 4, ti.data(), 6.0, cif.data(), sv.data(), rm.data()));
      tally(sc_sim_discrete_truth(1, nk, br.data(), 0, 0, nullptr, al.data(), nullptr, 4, ti.data(), 1.5, cif.data(), sv.data(), rm.data()));
      auto badb = [&](int nn, int q, const double* Z, double g0, const double* g, double* o) { ++tried; refused += sc_sim_binary_logit(nn, q, Z, g0, g, 5, o) != 0; };
      badb(-1, 2, X.data(), 0.0, gm.data(), out.data()); badb(n, -1, X.data(), 0.0, gm.data(), out.data()); badb(n, 2, nullptr, 0.0, gm.data(), out.data());
      badb(n, 2, X.data(), NAN, gm.data(), out.data()); badb(n, 2, X.data(), 0.0, nullptr, out.data()); badb(n, 2, X.data(), 0.0, gm.data(), nullptr);
      { V g2 = gm; g2[0] = INFINITY; badb(n, 2, X.data(), 0.0, g2.data(), out.data()); }
      { V x2 = X; x2[3] = NAN; badb(n, 2, x2.data(), 0.0, gm.data(), out.data()); }
      auto badd = [&](int nn, int k, const double* b, int p1, int p, const double* x, const double* a, const double* bb, double ta) {
        ++tried; refused += sc_sim_discrete(nn, k, b, p1, p, x, a, bb, ta, 7, tm.data(), ca.data(), tl.data(), cl.data()) != 0;
        ++tried; refused += sc_sim_discrete_truth(nn, k, b, p1, p, x, a, bb, 4, ti.data(), ta, cif.data(), sv.data(), rm.data()) != 0; };
      badd(-1, nk, br.data(), 1, 2, X.data(), al.data(), B.data(), 5.0); badd(n, 0, br.data(), 1, 2, X.data(), al.data(), B.data(), 5.0);
      badd(n, nk, nullptr, 1, 2, X.data(), al.data(), B.data(), 5.0); badd(n, nk, br.data(), 3, 2, X.data(), al.data(), B.data(), 5.0);
      badd(n, nk, br.data(), 1, 2, nullptr, al.data(), B.data(), 5.0); badd(n, nk, br.data(), 1, 2, X.data(), nullptr, B.data(), 5.0);
      badd(n, nk, br.data(), 1, 2, X.data(), al.data(), nullptr, 5.0); badd(n, nk, br.data(), 1, 2, X.data(), al.data(), B.data(), 0.0);
      { V b2 = {0.5, 1.0, 2.0, 4.0}; badd(n, nk, b2.data(), 1, 2, X.data(), al.data(), B.data(), 5.0); }
      { V b2 = {0.0, 1.0, 1.0, 4.0}; badd(n, nk, b2.data(), 1, 2, X.data(), al.data(), B.data(), 5.0); }
      { V a2 = al; a2[1] = NAN; badd(n, nk, br.data(), 1, 2, X.data(), a2.data(), B.data(), 5.0); }
      { V B2 = B; B2[1] = NAN; badd(n, nk, br.data(), 1, 2, X.data(), al.data(), B2.data(), 5.0); }
      { V x2 = X; x2[1] = NAN; badd(n, nk, br.data(), 1, 2, x2.data(), al.data(), B.data(), 5.0); }
      ++tried; refused += sc_sim_discrete(n, nk, br.data(), 1, 2, X.data(), al.data(), B.data(), 5.0, 7, nullptr, ca.data(), tl.data(), cl.data()) != 0;
      { V t2 = ti; t2[1] = -1.0; ++tried; refused += sc_sim_discrete_truth(n, nk, br.data(), 1, 2, X.data(), al.data(), B.data(), 4, t2.data(), 5.0, cif.data(), sv.data(), rm.data()) != 0; }
    }
    // ---- SIM3 slice 4: separable cumulative incidence in continuous time
    { using IV = std::vector<int>;
      IV dist = {1, 4}, aft = {0, 1}, pp = {1, 1}, xo = {0, 1}, nk = {0, 0};
      V th = {-1.0, 0.5, 0.2, 0.5, -0.3, -0.2}, X0 = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, X1 = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, w = {1.0, 2.0, 0.0}, ti = {0.0, 1.0, 3.0}, o(12);
      auto call = [&](int nx, int K, int ldx, const double* a, const double* b, const double* ww, int j, int m, const double* t, double tm, double* out) {
        return sc_sim_sep_cs(nx, K, ldx, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), a, b, ww, j, m, t, tm, out); };
      tally(call(3, 2, 2, X0.data(), X1.data(), w.data(), 0, 3, ti.data(), 3.0, o.data()));
      tally(call(3, 2, 2, X0.data(), X1.data(), w.data(), 1, 3, ti.data(), 3.0, o.data()));
      auto bad = [&](int nx, int K, int ldx, const double* a, const double* b, const double* ww, int j, int m, const double* t, double tm, double* out) {
        ++tried; refused += call(nx, K, ldx, a, b, ww, j, m, t, tm, out) != 0; };
      bad(0, 2, 2, X0.data(), X1.data(), w.data(), 0, 3, ti.data(), 3.0, o.data()); bad(3, 1, 2, X0.data(), X1.data(), w.data(), 0, 3, ti.data(), 3.0, o.data());
      bad(3, 2, 2, nullptr, X1.data(), w.data(), 0, 3, ti.data(), 3.0, o.data()); bad(3, 2, 2, X0.data(), nullptr, w.data(), 0, 3, ti.data(), 3.0, o.data());
      bad(3, 2, 2, X0.data(), X1.data(), nullptr, 0, 3, ti.data(), 3.0, o.data()); bad(3, 2, 2, X0.data(), X1.data(), w.data(), 2, 3, ti.data(), 3.0, o.data());
      bad(3, 2, 2, X0.data(), X1.data(), w.data(), 0, 0, ti.data(), 3.0, o.data()); bad(3, 2, 2, X0.data(), X1.data(), w.data(), 0, 3, nullptr, 3.0, o.data());
      bad(3, 2, 2, X0.data(), X1.data(), w.data(), 0, 3, ti.data(), 0.0, o.data()); bad(3, 2, 2, X0.data(), X1.data(), w.data(), 0, 3, ti.data(), 3.0, nullptr);
      { V w0 = {0.0, 0.0, 0.0}; bad(3, 2, 2, X0.data(), X1.data(), w0.data(), 0, 3, ti.data(), 3.0, o.data()); }
      { V wn = {1.0, -1.0, 1.0}; bad(3, 2, 2, X0.data(), X1.data(), wn.data(), 0, 3, ti.data(), 3.0, o.data()); }
      { V xn = X0; xn[2] = NAN; bad(3, 2, 2, xn.data(), X1.data(), w.data(), 0, 3, ti.data(), 3.0, o.data()); }
      { V td = {3.0, 1.0, 2.0}; bad(3, 2, 2, X0.data(), X1.data(), w.data(), 0, 3, td.data(), 3.0, o.data()); }
    }
    // ---- SIM1: generation of survival data from cause-specific parametric hazards and its truth
    { using IV = std::vector<int>;
      const int n = 40;
      IV dist = {1, 0, 1}, aft = {0, 0, 0}, pp = {1, 0, 0}, xo = {0, 0, 0}, nk = {0, 0, 0};
      V th = {-1.0, 0.5, 0.4, -1.5, -2.0, 0.2}, X(n), tm(n), tl(n), cl(n), kn;
      for (int i = 0; i < n; ++i) X[i] = i % 2;
      IV cs(n);
      tally(sc_sim_cs(n, 2, 1, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 11, tm.data(), cs.data(), tl.data(), cl.data()));
      tally(sc_sim_cs(n, 2, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), INFINITY, 11, tm.data(), cs.data(), tl.data(), cl.data()));
      tally(sc_sim_cs(0, 2, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 11, tm.data(), cs.data(), tl.data(), cl.data()));
      { IV d7 = {7, 1}, a7 = {0, 0}, p7 = {0, 0}, x7 = {0, 0}, k7 = {2, 0}; V kk = {1.0, 3.0}, t7 = {-1.0, 0.0, 0.3, -1.0, 0.2};     // piecewise exponential (2 intervals) and a Weibull
        tally(sc_sim_cs(n, 2, 0, 0, d7.data(), a7.data(), p7.data(), x7.data(), k7.data(), kk.data(), t7.data(), nullptr, 5.0, 3, tm.data(), cs.data(), tl.data(), cl.data())); }
      { IV d6 = {6}, a6 = {0}, p6 = {0}, x6 = {0}, k6 = {2}; V kk = {-1.0, 2.0}, t6 = {-0.5, 1.4};                                       // Royston-Parmar, two knots
        tally(sc_sim_cs(n, 1, 0, 0, d6.data(), a6.data(), p6.data(), x6.data(), k6.data(), kk.data(), t6.data(), nullptr, 5.0, 3, tm.data(), cs.data(), tl.data(), cl.data())); }
      V times = {0.5, 1.0, 2.0}, xr = {1.0}, cif(2 * 3), sv(3), rm(1);
      tally(sc_sim_cs_truth(1, 2, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xr.data(), 3, times.data(), 4.0, 4.0, cif.data(), sv.data(), rm.data()));
      auto call = [&](int K, int nm, double tau) { return sc_sim_cs(nm, K, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), tau, 1, tm.data(), cs.data(), tl.data(), cl.data()); };
      ++tried; refused += call(0, n, 5.0) != 0;                                          // no cause
      ++tried; refused += call(65, n, 5.0) != 0;
      ++tried; refused += call(2, n, -1.0) != 0;                                         // tau <= 0
      ++tried; refused += call(2, n, NAN) != 0;
      ++tried; refused += call(2, -1, 5.0) != 0;
      { V thn = th; thn[1] = NAN; ++tried; refused += sc_sim_cs(n, 2, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, thn.data(), X.data(), 5.0, 1, tm.data(), cs.data(), tl.data(), cl.data()) != 0; }
      { IV db = {1, 9, 1}; ++tried; refused += sc_sim_cs(n, 2, 0, 1, db.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 1, tm.data(), cs.data(), tl.data(), cl.data()) != 0; }
      { IV gd = {2, 0, 1}, ab = {1, 0, 0}; ++tried; refused += sc_sim_cs(n, 2, 0, 1, gd.data(), ab.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 1, tm.data(), cs.data(), tl.data(), cl.data()) != 0; }   // Gompertz is PH only
      { IV pb = {3, 0, 0}; ++tried; refused += sc_sim_cs(n, 2, 0, 1, dist.data(), aft.data(), pb.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 1, tm.data(), cs.data(), tl.data(), cl.data()) != 0; }   // covariates beyond ldx
      { V xb = X; xb[3] = INFINITY; ++tried; refused += sc_sim_cs(n, 2, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xb.data(), 5.0, 1, tm.data(), cs.data(), tl.data(), cl.data()) != 0; }
      ++tried; refused += sc_sim_cs(n, 2, 0, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 1, nullptr, cs.data(), tl.data(), cl.data()) != 0;
      auto tcall = [&](double tmax, double tau, const V& tt) { return sc_sim_cs_truth(1, 2, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xr.data(), static_cast<int>(tt.size()), tt.data(), tmax, tau, cif.data(), sv.data(), rm.data()); };
      ++tried; refused += tcall(0.0, 4.0, times) != 0;
      ++tried; refused += tcall(4.0, NAN, times) != 0;
      ++tried; refused += tcall(4.0, -1.0, times) != 0;
      tally(tcall(4.0, 0.0, times));
      V tdec = {2.0, 1.0, 3.0}; ++tried; refused += tcall(4.0, 4.0, tdec) != 0;
      V tneg = {-1.0, 1.0, 3.0}; ++tried; refused += tcall(4.0, 4.0, tneg) != 0;
      ++tried; refused += sc_sim_cs_truth(0, 2, 1, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xr.data(), 3, times.data(), 4.0, 4.0, cif.data(), sv.data(), rm.data()) != 0; } }
  {
    // ---- SIM1 part B: proportional subdistribution generator (Fine & Gray 1999; Beyersmann et al. 2012 sec. 5.3.6) and its truth
    { using IV = std::vector<int>;
      const int n = 40;
      IV dist = {1, 0, 0}, aft = {0, 0, 0}, pp = {0, 1, 0}, xo = {1, 1, 0}, nk = {0, 0, 0};          // G Weibull, competing exponential with one covariate, censoring exponential
      V th = {-0.5, 0.0, -0.3, 0.4, -2.0}, X(2 * n), beta = {0.8}, tm(n), tl(n), cl(n);
      for (int i = 0; i < n; ++i) { X[2 * i] = i % 2; X[2 * i + 1] = (i / 2) % 2; }
      IV cs(n);
      tally(sc_sim_sd(n, 1, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 11, nullptr, tm.data(), cs.data(), tl.data(), cl.data()));
      tally(sc_sim_sd(n, 0, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), INFINITY, 11, nullptr, tm.data(), cs.data(), tl.data(), cl.data()));
      tally(sc_sim_sd(0, 0, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 11, nullptr, tm.data(), cs.data(), tl.data(), cl.data()));
      auto call = [&](double p0, int jb, int pb, const V& bb, const IV& pq, double tau) { return sc_sim_sd(n, 0, 2, jb, pb, bb.data(), p0, dist.data(), aft.data(), pq.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), tau, 1, nullptr, tm.data(), cs.data(), tl.data(), cl.data()); };
      ++tried; refused += call(0.0, 0, 1, beta, pp, 5.0) != 0;
      ++tried; refused += call(1.0, 0, 1, beta, pp, 5.0) != 0;
      ++tried; refused += call(NAN, 0, 1, beta, pp, 5.0) != 0;
      ++tried; refused += call(0.6, 1, 2, beta, pp, 5.0) != 0;
      ++tried; refused += call(0.6, -1, 1, beta, pp, 5.0) != 0;
      ++tried; refused += call(0.6, 0, 1, beta, pp, 0.0) != 0;
      { V bn = {NAN}; ++tried; refused += call(0.6, 0, 1, bn, pp, 5.0) != 0; }
      { IV pg = {1, 1, 0}; ++tried; refused += call(0.6, 0, 1, beta, pg, 5.0) != 0; }                    // G with covariates
      { V thg = th; thg[1] = -30.0; thg[0] = -30.0; ++tried; refused += sc_sim_sd(n, 0, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, thg.data(), X.data(), 5.0, 1, nullptr, tm.data(), cs.data(), tl.data(), cl.data()) != 0; }  // improper G
      ++tried; refused += sc_sim_sd(n, 0, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 1, nullptr, nullptr, cs.data(), tl.data(), cl.data()) != 0;
      ++tried; refused += sc_sim_sd(n, 0, 2, 0, 1, nullptr, 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), X.data(), 5.0, 1, nullptr, tm.data(), cs.data(), tl.data(), cl.data()) != 0;
      V xr = {1.0, 0.0}, times = {0.0, 1.0, 3.0}, cif(6), sv(3), rm(1);
      tally(sc_sim_sd_truth(1, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xr.data(), 3, times.data(), 4.0, cif.data(), sv.data(), rm.data()));
      tally(sc_sim_sd_truth(1, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xr.data(), 3, times.data(), 0.0, cif.data(), sv.data(), rm.data()));
      ++tried; refused += sc_sim_sd_truth(1, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xr.data(), 3, times.data(), -1.0, cif.data(), sv.data(), rm.data()) != 0;
      V tdec = {2.0, 1.0, 3.0}; ++tried; refused += sc_sim_sd_truth(1, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xr.data(), 3, tdec.data(), 4.0, cif.data(), sv.data(), rm.data()) != 0;
      ++tried; refused += sc_sim_sd_truth(1, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xr.data(), 3, times.data(), NAN, cif.data(), sv.data(), rm.data()) != 0;
      ++tried; refused += sc_sim_sd_truth(0, 2, 0, 1, beta.data(), 0.6, dist.data(), aft.data(), pp.data(), xo.data(), nk.data(), nullptr, th.data(), xr.data(), 3, times.data(), 4.0, cif.data(), sv.data(), rm.data()) != 0; } }
  {
    // ---- SIM1 part B second half: generation from models of the cumulative incidence (directcif joint and constrained) and its truth
    { using IV = std::vector<int>;
      const int n = 40;
      IV af = {0, 0}, bs = {0, 3}, nkn = {0, 0}; V av = {0.0, 1.0}, X(n), tm(n), tl(n), cl(n), W(n), Z(n);
      for (int i = 0; i < n; ++i) { X[i] = i % 2; W[i] = 0.1 * i; Z[i] = 0.0; }
      IV cs(n); int bad = 0;
      V th = {-0.5, std::log(0.15), 0.7, 0.0, std::log(0.4), std::log(1.3), -0.4};          // gompertz (rho, log tau, beta) + mix_weibull (logit p, log lambda, log kappa, beta)
      auto gen = [&](int nn, int K, int cons, int fam, int nw, int nv, const IV& a, const V& al, const IV& b, const V& t, const V& x, double tau, int has, IV* c = nullptr) {
        return sc_sim_dcif(nn, 1, K, cons, fam, nw, nv, a.data(), al.data(), b.data(), nkn.data(), nullptr, t.data(), x.data(), nw ? W.data() : nullptr, nv ? W.data() : nullptr,
                           has, 0, 0, 0, 0, nullptr, V{-2.0}.data(), nullptr, tau, 5, nullptr, tm.data(), cs.data(), tl.data(), cl.data(), &bad); };
      tally(gen(n, 2, 0, 0, 0, 0, af, av, bs, th, X, 30.0, 0));
      tally(gen(n, 2, 0, 0, 0, 0, af, av, bs, th, X, 30.0, 1));
      tally(gen(0, 2, 0, 0, 0, 0, af, av, bs, th, X, 30.0, 0));
      { IV b1 = {3, 0}; IV a1 = {0}; V av1 = {0.0}; V thc = {0.0, std::log(0.4), std::log(1.3), 0.5, std::log(0.3), std::log(1.1), 0.2, -0.1};
        tally(gen(n, 2, 1, 1, 1, 1, a1, av1, b1, thc, X, 30.0, 0));
        tally(gen(n, 2, 1, 0, 0, 0, a1, av1, b1, V{0.0, std::log(0.4), std::log(1.3), 0.5, std::log(2.0), 0.3}, X, 30.0, 0)); }
      V xr = {1.0}, times = {0.0, 1.0, 3.0}, cif(6), pl(2), sv(3), rm(1); int badr = 0;
      auto tcall = [&](int K, int cons, int fam, const V& t, const V& tt, double tau) { return sc_sim_dcif_truth(1, 1, K, cons, fam, 0, 0, af.data(), av.data(), bs.data(), nkn.data(), nullptr, t.data(), xr.data(), nullptr, nullptr,
                                                                                                                  3, tt.data(), tau, cif.data(), pl.data(), sv.data(), rm.data(), &badr); };
      tally(tcall(2, 0, 0, th, times, 4.0));
      tally(tcall(2, 0, 0, th, times, 0.0));
      ++tried; refused += tcall(2, 0, 0, th, times, -1.0) != 0;
      ++tried; refused += tcall(2, 0, 0, th, V{2.0, 1.0, 3.0}, 4.0) != 0;
      ++tried; refused += tcall(2, 0, 0, th, times, NAN) != 0;
      ++tried; refused += tcall(0, 0, 0, th, times, 4.0) != 0;
      ++tried; refused += tcall(65, 0, 0, th, times, 4.0) != 0;
      ++tried; refused += tcall(3, 1, 0, th, times, 4.0) != 0;                              // constrained needs two causes
      ++tried; refused += tcall(2, 1, 9, th, times, 4.0) != 0;                              // unknown family
      { V thn = th; thn[1] = NAN; ++tried; refused += tcall(2, 0, 0, thn, times, 4.0) != 0; }
      { V big = th; big[1] = std::log(5.0); big[4] = 3.0; ++tried; refused += tcall(2, 0, 0, big, times, 4.0) != 0 && badr == 1; }   // plateaus add up to more than one
      { V xb = X; xb[3] = INFINITY; ++tried; refused += gen(n, 2, 0, 0, 0, 0, af, av, bs, th, xb, 30.0, 0) != 0; }
      ++tried; refused += gen(n, 2, 0, 0, 0, 0, af, av, bs, th, X, 0.0, 0) != 0;
      { V thn = th; thn[0] = NAN; ++tried; refused += gen(n, 2, 0, 0, 0, 0, af, av, bs, thn, X, 30.0, 0) != 0; }
      { V big = th; big[1] = std::log(5.0); big[4] = 3.0; ++tried; refused += gen(n, 2, 0, 0, 0, 0, af, av, bs, big, X, 30.0, 0) != 0; }
      { IV a1 = {0}; V av1 = {0.0}; IV bw = {2}; ++tried; refused += gen(n, 2, 1, 1, 0, 0, a1, av1, bw, V{0.0, 0.0, 0.1, 0.0, 0.0}, X, 30.0, 0) != 0; }   // weibull baseline: no plateau
      ++tried; refused += sc_sim_dcif(n, 1, 2, 0, 0, 0, 0, af.data(), av.data(), bs.data(), nkn.data(), nullptr, th.data(), X.data(), nullptr, nullptr, 0, 0, 0, 0, 0, nullptr, nullptr, nullptr, 30.0, 5, nullptr, nullptr, cs.data(), tl.data(), cl.data(), &bad) != 0; } }
  {
    // ---- S8: stage-wise analysis after a group-sequential test
    { V inf = {20.0, 40.0, 60.0}, aa = {-INFINITY, -INFINITY, -INFINITY}, bb = {3.7, 2.5, 2.0}, o(7);
      for (int t = 1; t <= 3; ++t) for (double zz : {-1.0, 2.2, 4.0}) tally(sc_gs_stagewise(t, inf.data(), aa.data(), bb.data(), zz, 0.95, 18, o.data()));
      V a2 = {-3.7, -2.5, -2.0}; tally(sc_gs_stagewise(3, inf.data(), a2.data(), bb.data(), 2.5, 0.9, 12, o.data()));
      V a3 = {-3.7, -2.5, 2.0}; tally(sc_gs_stagewise(3, inf.data(), a3.data(), bb.data(), 2.5, 0.9, 12, o.data()));
      V dec = {20.0, 20.0, 60.0}, nanb = bb; nanb[1] = NAN;
      ++tried; refused += sc_gs_stagewise(0, inf.data(), aa.data(), bb.data(), 1.0, 0.95, 18, o.data()) != 0;
      ++tried; refused += sc_gs_stagewise(3, dec.data(), aa.data(), bb.data(), 1.0, 0.95, 18, o.data()) != 0;
      ++tried; refused += sc_gs_stagewise(3, inf.data(), aa.data(), nanb.data(), 1.0, 0.95, 18, o.data()) != 0;
      ++tried; refused += sc_gs_stagewise(3, inf.data(), aa.data(), bb.data(), NAN, 0.95, 18, o.data()) != 0;
      ++tried; refused += sc_gs_stagewise(3, inf.data(), aa.data(), bb.data(), 1.0, 1.0, 18, o.data()) != 0;
      ++tried; refused += sc_gs_stagewise(3, inf.data(), aa.data(), bb.data(), 1.0, 0.95, 3, o.data()) != 0;
      ++tried; refused += sc_gs_stagewise(3, inf.data(), a3.data(), bb.data(), 1.0, 0.95, 18, nullptr) != 0;
      V a4 = {-3.7, 0.0, 2.0}; a4[1] = 2.5;   // lower limit not below the upper one at an interim analysis
      ++tried; refused += sc_gs_stagewise(3, inf.data(), a4.data(), bb.data(), 1.0, 0.95, 18, o.data()) != 0; }
  }
  // ---- S8: repeated confidence intervals (spending and fixed family), invalid inputs refused
  { V inf = {20.0, 40.0, 60.0}, fr = {1.0 / 3, 2.0 / 3, 1.0}, sh = {1.0, 1.0, 1.0}, o(2), badf = {0.5, 0.4, 1.0};
    int fx[3] = {1, 1, 1};
    for (int at = 1; at <= 3; ++at) { tally(sc_gs_rci(at, at, inf.data(), 0, 0, 0.0, fr.data(), nullptr, nullptr, 0.05, 2.1, 18, o.data()));
      tally(sc_gs_rci(3, at, inf.data(), 1, 0, 0.0, nullptr, sh.data(), fx, 0.05, -0.4, 18, o.data())); }
    tally(sc_gs_rci(3, 3, inf.data(), 0, 2, -4.0, fr.data(), nullptr, nullptr, 0.1, 5.0, 12, o.data()));
    ++tried; refused += sc_gs_rci(3, 4, inf.data(), 0, 0, 0.0, fr.data(), nullptr, nullptr, 0.05, 1.0, 18, o.data()) != 0;
    ++tried; refused += sc_gs_rci(3, 3, inf.data(), 0, 0, 0.0, fr.data(), nullptr, nullptr, 0.7, 1.0, 18, o.data()) != 0;
    ++tried; refused += sc_gs_rci(3, 3, inf.data(), 0, 0, 0.0, badf.data(), nullptr, nullptr, 0.05, 1.0, 18, o.data()) != 0;
    ++tried; refused += sc_gs_rci(3, 3, inf.data(), 0, 9, 0.0, fr.data(), nullptr, nullptr, 0.05, 1.0, 18, o.data()) != 0;
    ++tried; refused += sc_gs_rci(3, 3, inf.data(), 1, 0, 0.0, nullptr, nullptr, nullptr, 0.05, 1.0, 18, o.data()) != 0;
    ++tried; refused += sc_gs_rci(3, 3, inf.data(), 1, 0, 0.0, nullptr, sh.data(), fx, 0.05, NAN, 18, o.data()) != 0;
    ++tried; refused += sc_gs_rci(3, 3, inf.data(), 2, 0, 0.0, fr.data(), nullptr, nullptr, 0.05, 1.0, 18, o.data()) != 0; }
  // ---- sc_power_lakatos (R8b): valid calls (probabilities, hazards, accrual, strata, weights); invalid inputs refused
  { const int m = 6; V dt(m, 0.5), sw1 = {1.0}, sw2 = {0.3, 0.7}, hE(2 * m, 0.2), hC(2 * m, 0.4), ls(2 * m, 0.02), nc(2 * m, 0.03),
      di(2 * m, 0.04), acc = {0.25, 0.25, 0.25, 0.25, 0.0, 0.0}, w(m, 1.0), o(5), sq(2 * m * 14);
    tally(sc_power_lakatos(m, dt.data(), 1, sw1.data(), hE.data(), hC.data(), ls.data(), nc.data(), di.data(), 1, nullptr, nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), sq.data()));
    tally(sc_power_lakatos(m, dt.data(), 2, sw2.data(), hE.data(), hC.data(), nullptr, nullptr, nullptr, 0, acc.data(), w.data(), 0.6, 0.05, 1, NAN, 200.0, o.data(), sq.data()));
    V big(2 * m, 0.9), neg(hE), acc2(acc), sbad = {0.5, 0.6}, dbad(dt); neg[3] = -0.1; acc2[0] = 0.5; dbad[2] = 0.0;
    ++tried; refused += sc_power_lakatos(m, dt.data(), 1, sw1.data(), hE.data(), hC.data(), nullptr, nullptr, nullptr, 1, nullptr, nullptr, 0.5, 0.05, 2, 0.9, 100.0, o.data(), nullptr) != 0;  // both given
    ++tried; refused += sc_power_lakatos(m, dt.data(), 1, sw1.data(), hE.data(), big.data(), big.data(), nullptr, big.data(), 1, nullptr, nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0;  // probabilities > 1
    ++tried; refused += sc_power_lakatos(m, dt.data(), 1, sw1.data(), neg.data(), hC.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0;
    ++tried; refused += sc_power_lakatos(m, dt.data(), 1, sw1.data(), hE.data(), hC.data(), nullptr, nullptr, nullptr, 0, acc2.data(), nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0;  // accrual sum
    ++tried; refused += sc_power_lakatos(m, dt.data(), 2, sbad.data(), hE.data(), hC.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0;  // strata sum
    ++tried; refused += sc_power_lakatos(m, dbad.data(), 1, sw1.data(), hE.data(), hC.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0;
    ++tried; refused += sc_power_lakatos(m, dt.data(), 1, sw1.data(), hE.data(), hE.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0;  // no difference
    ++tried; refused += sc_power_lakatos(m, dt.data(), 1, sw1.data(), hE.data(), hC.data(), nullptr, nullptr, nullptr, 2, nullptr, nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0;
    ++tried; refused += sc_power_lakatos(m, dt.data(), 1, sw1.data(), hE.data(), hC.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr, 1.0, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0;
    ++tried; refused += sc_power_lakatos(0, dt.data(), 1, sw1.data(), hE.data(), hC.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0;
    ++tried; refused += sc_power_lakatos(m, dt.data(), 1, sw1.data(), nullptr, hC.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0.5, 0.05, 2, 0.9, NAN, o.data(), nullptr) != 0; }
  // ---- sc_fg_fit / sc_fg_fit_baseline: checks first; built in R4 (entry, weights, strata, cluster, offset, groups); -8 only for var_analytic, infl, cens_model 1
  { const int n = 10; V t(n), X(n, 0.5), w(n, 1.0), off(n, 0.0), b(1), bt(1, 0.1), ot(n), oc(n); I st(n), cl(n), sg(n, 0); int m; sc_fit_info info;
    for (int i = 0; i < n; ++i) { t[i] = 1.0 + i; st[i] = i % 3; cl[i] = i % 5; }
    tally(sc_fg_fit(n, 1, nullptr, t.data(), st.data(), 1, X.data(), w.data(), off.data(), sg.data(), sg.data(), 0, 0, nullptr, 0, nullptr, 0, cl.data(), 5, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info));
    tally(sc_fg_fit_baseline(n, 1, nullptr, t.data(), st.data(), 1, X.data(), w.data(), off.data(), sg.data(), sg.data(), 0, 0, nullptr, 0, nullptr, 0, bt.data(), nullptr, ot.data(), oc.data(), sg.data(), &m));
    V offn(off); offn[2] = NAN; V wneg(w); wneg[1] = -1; I clb(cl); clb[3] = 9; V tz(t); tz[4] = NAN;
    ++tried; refused += sc_fg_fit(n, 1, nullptr, t.data(), st.data(), 1, X.data(), nullptr, offn.data(), nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0, nullptr, 0, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
    ++tried; refused += sc_fg_fit(n, 1, nullptr, t.data(), st.data(), 1, X.data(), wneg.data(), nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0, nullptr, 0, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
    ++tried; refused += sc_fg_fit(n, 1, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0, clb.data(), 5, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
    ++tried; refused += sc_fg_fit(n, 1, nullptr, tz.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0, nullptr, 0, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
    ++tried; refused += sc_fg_fit(n, 1, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 2, 0, nullptr, 0, nullptr, 0, nullptr, 0, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
    ++tried; refused += sc_fg_fit(0, 1, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0, nullptr, 0, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
    ++tried; refused += sc_fg_fit_baseline(n, 1, nullptr, t.data(), st.data(), 1, X.data(), nullptr, offn.data(), nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0, bt.data(), nullptr, ot.data(), oc.data(), nullptr, &m) != 0;
    ++tried; refused += sc_fg_fit_baseline(n, 1, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0, nullptr, nullptr, ot.data(), oc.data(), nullptr, &m) != 0;
  }
  { const int n = 40; V t(n), e(n), X(2 * n), w(n), off(n), V1(4), V2(4), Vr(4), b(2), bt(n), ht(n), zr(2, 0.0), infl(2 * 40); I st(n), sg(n), gr(n), cl(n), os(n); int m; sc_fit_info info;
    for (int i = 0; i < n; ++i) { t[i] = 1.0 + 0.37 * i + 0.01 * (i % 4); e[i] = i % 3 == 0 ? 0.0 : 0.2 * (i % 5) * 0.9; if (e[i] >= t[i]) e[i] = 0.0;
      st[i] = i % 7 == 3 ? 0 : (i % 3 == 1 ? 2 : 1); X[2 * i] = std::sin(1.3 * i); X[2 * i + 1] = (i % 2) + 0.3 * std::cos(0.7 * i);
      w[i] = i % 9 == 4 ? 0.0 : 0.5 + (i % 3); off[i] = 0.2 * std::sin(0.4 * i); sg[i] = i % 2; gr[i] = i % 3; cl[i] = i % 8; }
    for (int kind = 0; kind <= 1; ++kind) for (int mode = 0; mode < 8; ++mode) {
      const double* en = (mode & 1) ? e.data() : nullptr; const double* ww = (mode & 2) ? w.data() : nullptr; const double* oo = (mode & 4) ? off.data() : nullptr;
      const int* ss = (mode & 2) ? sg.data() : nullptr; const int* gg = (mode & 4) ? gr.data() : nullptr; const int* cc = (mode & 1) ? cl.data() : nullptr;
      for (int cause = 1; cause <= 2; ++cause) {
        b[0] = b[1] = 0;
        tally(sc_fg_fit(n, 2, en, t.data(), st.data(), cause, X.data(), ww, oo, ss, gg, 0, 0, nullptr, 0, nullptr, kind, cc, 8, 50, 1e-9, b.data(), V1.data(), Vr.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info));
        tally(sc_fg_fit(n, 2, en, t.data(), st.data(), cause, X.data(), ww, oo, ss, gg, 0, 0, nullptr, 0, nullptr, kind, nullptr, 0, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr));
        tally(sc_fg_fit(n, 2, en, t.data(), st.data(), cause, X.data(), ww, oo, ss, gg, 0, 0, nullptr, 0, nullptr, kind, cc, 8, 50, 1e-9, b.data(), V1.data(), nullptr, V2.data(), infl.data(), nullptr, nullptr, nullptr, nullptr, nullptr, &info));
        tally(sc_fg_fit_baseline(n, 2, en, t.data(), st.data(), cause, X.data(), ww, oo, ss, gg, 0, 0, nullptr, 0, nullptr, kind, b.data(), (mode & 1) ? zr.data() : nullptr, bt.data(), ht.data(), os.data(), &m));
      }
    }
    // R6: var_analytic and infl are built (entry: exact infinitesimal jackknife; no entry: Fine-Gray sandwich); valid calls
    for (int kind = 0; kind < 2; ++kind) {
      tally(sc_fg_fit(n, 2, e.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, kind, nullptr, 0, 50, 1e-9, b.data(), V1.data(), Vr.data(), V2.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info));
      tally(sc_fg_fit(n, 2, e.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, kind, cl.data(), 8, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, infl.data(), nullptr, nullptr, nullptr, nullptr, nullptr, &info));
      tally(sc_fg_fit(n, 2, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, kind, cl.data(), 8, 50, 1e-9, b.data(), V1.data(), nullptr, V2.data(), infl.data(), nullptr, nullptr, nullptr, nullptr, nullptr, &info));
    }
    ++tried; refused += sc_fg_fit(n, 2, e.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 0, nullptr, 0, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
    ++tried; refused += sc_fg_fit_baseline(n, 2, e.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 0, nullptr, 0, nullptr, 1, b.data(), nullptr, bt.data(), ht.data(), os.data(), &m) != 0;
    I nocause(n, 0); ++tried; refused += sc_fg_fit(n, 2, nullptr, t.data(), nocause.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
  }
  // ---- ADR-013: sc_fg_fit / sc_fg_fit_baseline with a Cox model for the censoring time (cens_model 1, no entry) ----
  { const int n = 40; V t(n), e(n), X(2 * n), Z(2 * n), Zc(2 * n, 1.0), Zn, w(n), off(n), V1(4), V2(4), Vr(4), b(2), bt(n), ht(n), infl(2 * 40), cb(2), cv(4); I st(n), sg(n), gr(n), cl(n), os(n); int m; sc_fit_info info;
    for (int i = 0; i < n; ++i) { t[i] = 1.0 + 0.37 * i + 0.01 * (i % 4); e[i] = 0.0; st[i] = i % 7 == 3 ? 0 : (i % 3 == 1 ? 2 : (i % 5 == 0 ? 0 : 1));
      X[2 * i] = std::sin(1.3 * i); X[2 * i + 1] = (i % 2) + 0.3 * std::cos(0.7 * i); Z[2 * i] = std::cos(0.9 * i) + 0.1 * i; Z[2 * i + 1] = (i % 3) * 0.5;
      w[i] = i % 9 == 4 ? 0.0 : 0.5 + (i % 3); off[i] = 0.2 * std::sin(0.4 * i); sg[i] = i % 2; gr[i] = i % 3; cl[i] = i % 8; }
    Zn = Z; Zn[5] = NAN;
    for (int mode = 0; mode < 8; ++mode) {
      const double* ww = (mode & 1) ? w.data() : nullptr; const double* oo = (mode & 2) ? off.data() : nullptr; const int* ss = (mode & 1) ? sg.data() : nullptr;
      const int* gg = (mode & 4) ? gr.data() : nullptr; const int* cc = (mode & 2) ? cl.data() : nullptr;
      for (int cause = 1; cause <= 2; ++cause) {
        b[0] = b[1] = 0;
        tally(sc_fg_fit(n, 2, nullptr, t.data(), st.data(), cause, X.data(), ww, oo, ss, gg, 1, 2, Z.data(), 0, nullptr, 1, cc, 8, 50, 1e-9, b.data(), V1.data(), Vr.data(), V2.data(), infl.data(), cb.data(), cv.data(), nullptr, nullptr, nullptr, &info));
        tally(sc_fg_fit(n, 2, nullptr, t.data(), st.data(), cause, X.data(), ww, oo, ss, gg, 1, 2, Z.data(), 0, nullptr, 0, nullptr, 0, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr));
        tally(sc_fg_fit_baseline(n, 2, nullptr, t.data(), st.data(), cause, X.data(), ww, oo, ss, gg, 1, 2, Z.data(), 0, nullptr, 1, b.data(), (mode & 1) ? X.data() : nullptr, bt.data(), ht.data(), os.data(), &m));
      }
    }
    b[0] = b[1] = 0;
    // plan R8 step 2: entry with a Cox censoring model, marginal (p_trunc 0) and covariate-dependent entry law, weights, offset, cluster
    {
      std::vector<double> e2(n); for (int i = 0; i < n; ++i) e2[i] = (i % 3 == 0) ? 0.5 * t[i] : (i % 3 == 1 ? 0.2 * t[i] : 0.0);
      std::vector<double> V2b(4), Vr2(4), inf2(8 * 2), cb2(4), cv2(4), tb(2), tv(4), tw(n);
      std::vector<double> ww2(n, 1.0), oo2(n, 0.1);
      std::vector<int> cc2(n); for (int i = 0; i < n; ++i) cc2[i] = i % 8;
      tally(sc_fg_fit(n, 2, e2.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 0, nullptr, 1, cc2.data(), 8, 50, 1e-9, b.data(), V1.data(), Vr2.data(), V2b.data(), inf2.data(), cb2.data(), cv2.data(), nullptr, nullptr, tw.data(), &info));
      tally(sc_fg_fit(n, 2, e2.data(), t.data(), st.data(), 1, X.data(), ww2.data(), oo2.data(), nullptr, nullptr, 1, 2, Z.data(), 1, Z.data(), 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, V2b.data(), nullptr, cb2.data(), cv2.data(), tb.data(), tv.data(), tw.data(), &info));
      tally(sc_fg_fit(n, 2, e2.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 1, Z.data(), 1, nullptr, 0, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr));
      tally(sc_fg_fit_baseline(n, 2, e2.data(), t.data(), st.data(), 1, X.data(), ww2.data(), oo2.data(), nullptr, nullptr, 1, 2, Z.data(), 1, Z.data(), 1, b.data(), X.data(), bt.data(), ht.data(), os.data(), &m));
      tally(sc_fg_fit_baseline(n, 2, e2.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 0, nullptr, 1, b.data(), nullptr, bt.data(), ht.data(), os.data(), &m));
    }
    {                                                    // nobody censored: no censoring model, weights 1 (without and with entry)
      std::vector<double> e3(n), cb3(2), cv3(4), V3(4); std::vector<int> s3(n); sc_fit_info i3;
      for (int i = 0; i < n; ++i) { e3[i] = i % 2 ? 0.0 : 0.4 * t[i]; s3[i] = 1 + i % 2; }
      for (int ent = 0; ent < 2; ++ent) {
        b[0] = b[1] = 0;
        const int rc3 = sc_fg_fit(n, 2, ent ? e3.data() : nullptr, t.data(), s3.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 0, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, V3.data(), nullptr, cb3.data(), cv3.data(), nullptr, nullptr, nullptr, &i3);
        tally(rc3);
        if (rc3 != 0) std::printf("sc_fg_fit without censored subjects: %d\n", rc3);
      }
    }
    // invalid (also: all entries 0 with p_trunc > 0): strata with entry (-8), p_trunc without entry, Z_trunc NULL with p_trunc > 0, NaN in Z_trunc, p_trunc with Kaplan-Meier censoring
    {
      std::vector<double> e2(n); for (int i = 0; i < n; ++i) e2[i] = (i % 3 == 0) ? 0.5 * t[i] : 0.0;
      ++tried; refused += sc_fg_fit(n, 2, e.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 1, Z.data(), 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
      std::vector<int> sg2(n); for (int i = 0; i < n; ++i) sg2[i] = i % 2;
      ++tried; refused += sc_fg_fit(n, 2, e2.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, sg2.data(), nullptr, 1, 2, Z.data(), 0, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
      ++tried; refused += sc_fg_fit(n, 2, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 1, Z.data(), 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
      ++tried; refused += sc_fg_fit(n, 2, e2.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 1, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
      ++tried; refused += sc_fg_fit(n, 2, e2.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 1, Zn.data(), 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
      ++tried; refused += sc_fg_fit(n, 2, e2.data(), t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 1, Z.data(), 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;
    }
    ++tried; refused += sc_fg_fit(n, 2, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 0, Z.data(), 0, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;       // p_cens 0
    ++tried; refused += sc_fg_fit(n, 2, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, nullptr, 0, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;       // Z NULL
    ++tried; refused += sc_fg_fit(n, 2, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Zn.data(), 0, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;      // NaN in Z
    ++tried; refused += sc_fg_fit(n, 2, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Zc.data(), 0, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;      // constant Z: no fit
    ++tried; refused += sc_fg_fit(n, 2, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 0, 2, Z.data(), 0, nullptr, 1, nullptr, 0, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0;       // model 0 with Z
    ++tried; refused += sc_fg_fit_baseline(n, 2, nullptr, t.data(), st.data(), 1, X.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Zn.data(), 0, nullptr, 1, b.data(), nullptr, bt.data(), ht.data(), os.data(), &m) != 0;
  }
  // ---- ADR-014: sc_binreg_fit (direct binomial regression at one time) ----
  { const int n = 40; V t(n), X(2 * n), Z(2 * n), Zn, Zc(2 * n, 1.0), w(n), off(n), V1(4), V2(4), infl(2 * 40), cb(2), cv(4), b(2), ipw(n), wneg; I st(n), gr(n), cl(n), clb; sc_fit_info info;
    for (int i = 0; i < n; ++i) { t[i] = 1.0 + 0.37 * i + 0.01 * (i % 4); st[i] = i % 7 == 3 ? 0 : (i % 3 == 1 ? 2 : (i % 5 == 0 ? 0 : 1));
      X[2 * i] = 1.0; X[2 * i + 1] = std::sin(1.3 * i); Z[2 * i] = std::cos(0.9 * i) + 0.1 * i; Z[2 * i + 1] = (i % 3) * 0.5;
      w[i] = i % 9 == 4 ? 0.0 : 0.5 + (i % 3); off[i] = 0.2 * std::sin(0.4 * i); gr[i] = i % 3; cl[i] = i % 8; }
    Zn = Z; Zn[5] = NAN; wneg = w; wneg[3] = -1.0; clb = cl; clb[4] = 9;
    for (int mode = 0; mode < 8; ++mode)
      for (int link = 0; link <= 2; ++link) for (int pc = 0; pc <= 2; pc += 2) {
        const double* ww = (mode & 1) ? w.data() : nullptr; const double* oo = (mode & 2) ? off.data() : nullptr;
        const int* gg = (mode & 4) ? gr.data() : nullptr; const int* cc = (mode & 2) ? cl.data() : nullptr;
        b[0] = b[1] = 0;
        tally(sc_binreg_fit(n, 2, t.data(), st.data(), 1, 10.0, link, X.data(), ww, oo, gg, pc, pc ? Z.data() : nullptr, cc, 8, 50, 1e-9, b.data(), V1.data(), V2.data(), infl.data(), cb.data(), cv.data(), ipw.data(), &info));
        tally(sc_binreg_fit(n, 2, t.data(), st.data(), 2, 10.0, link, X.data(), ww, oo, gg, pc, pc ? Z.data() : nullptr, nullptr, 0, 50, 1e-9, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr));
      }
    { V Xf = X, Xo(2 * n), tt(n, 3.0);                               // a covariate far from 0, a design without a column of ones, one time only
      for (int i = 0; i < n; ++i) { Xf[2 * i + 1] += 1e6; Xo[2 * i] = X[2 * i + 1]; Xo[2 * i + 1] = Z[2 * i]; }
      for (int link = 0; link <= 2; ++link) for (const V* x : {&Xf, &Xo}) {
        b[0] = b[1] = 0;
        tally(sc_binreg_fit(n, 2, t.data(), st.data(), 1, 10.0, link, x->data(), nullptr, nullptr, gr.data(), 2, Z.data(), cl.data(), 8, 50, 1e-9, b.data(), V1.data(), V2.data(), infl.data(), cb.data(), cv.data(), ipw.data(), &info));
      }
      b[0] = b[1] = 0;
      tally(sc_binreg_fit(n, 2, tt.data(), st.data(), 1, 3.0, 0, X.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0, 50, 1e-9, b.data(), V1.data(), V2.data(), infl.data(), nullptr, nullptr, ipw.data(), &info)); }
    auto bad = [&](int cause, double tau, int link, const double* X_, const double* ww, int pc, const double* Zp, const int* cc, int ncl, int nn, const double* tt) {
      ++tried; refused += sc_binreg_fit(nn, 2, tt, st.data(), cause, tau, link, X_, ww, nullptr, nullptr, pc, Zp, cc, ncl, 50, 1e-9, b.data(), V1.data(), nullptr, nullptr, nullptr, nullptr, nullptr, &info) != 0; };
    bad(1, 10.0, 3, X.data(), nullptr, 0, nullptr, nullptr, 0, n, t.data());              // link 3
    bad(1, -1.0, 0, X.data(), nullptr, 0, nullptr, nullptr, 0, n, t.data());              // tau < 0
    bad(1, 10.0, 0, X.data(), wneg.data(), 0, nullptr, nullptr, 0, n, t.data());          // negative weight
    bad(1, 10.0, 0, X.data(), nullptr, 2, Zn.data(), nullptr, 0, n, t.data());            // NaN in Z
    bad(1, 10.0, 0, X.data(), nullptr, 2, nullptr, nullptr, 0, n, t.data());              // Z NULL
    bad(1, 10.0, 0, X.data(), nullptr, 0, nullptr, clb.data(), 8, n, t.data());           // cluster code out of range
    bad(1, 0.5, 0, X.data(), nullptr, 0, nullptr, nullptr, 0, n, t.data());               // no event by tau
    bad(0, 10.0, 0, X.data(), nullptr, 0, nullptr, nullptr, 0, n, t.data());              // cause 0
    bad(1, 10.0, 0, X.data(), nullptr, 2, Zc.data(), nullptr, 0, n, t.data());            // constant censoring covariates: no fit
    bad(1, 10.0, 0, X.data(), nullptr, 0, nullptr, nullptr, 0, 0, t.data());              // n = 0
  }
  // ---- ADR-044: sc_binjoint_fit, sc_binjoint_predict (joint model of all causes), and the log link of sc_binreg_fit ----
  { const int n = 90; V t(n), E(2 * n), Z(2 * n), C(n), w(n), ipw(3 * n), cb(1), cv(1), b(80), V1(6400), V2(6400), infl(90 * 80), ct(12), rk(90 * 9), se(90 * 9); I st(n), lv(n), gr(n), cl(n), ev(9), ef{0, 1, 2}; sc_fit_info info;
    for (int i = 0; i < n; ++i) { t[i] = 0.5 + 0.1 * ((i * 37) % n); st[i] = (i * 7) % 4; lv[i] = (i / 4 + i) % 3; E[2 * i] = Z[2 * i] = 1.0; E[2 * i + 1] = Z[2 * i + 1] = std::sin(1.3 * i); C[i] = std::cos(0.9 * i);
      w[i] = i % 9 == 4 ? 0.0 : 0.5 + (i % 3); gr[i] = i % 2; cl[i] = i % 30; }
    V tm{4.0, 6.0, 7.5};
    auto fit = [&](int J, int L, int M, int con, const I& s, const I& l, const double* times, int pe, const double* E_, const double* Z_, const double* ww, const int* gg, int pc, const double* C_, const int* cc, int nc, int thr, const int* e) {
      return sc_binjoint_fit(n, J, L, M, con, e, t.data(), s.data(), l.data(), times, pe, E_, 2, Z_, ww, gg, pc, C_, cc, nc, 60, 1e-9, thr, b.data(), V1.data(), V2.data(), infl.data(), cb.data(), cv.data(), ipw.data(), ev.data(), ct.data(), &info); };
    for (int J = 1; J <= 3; ++J) for (int L = 2; L <= 3; ++L) for (int M = 1; M <= 3; ++M) for (int con = 0; con <= 1; ++con) {
      I s(n), l(n); for (int i = 0; i < n; ++i) { s[i] = st[i] > J ? 0 : st[i]; l[i] = lv[i] % L; }
      const bool full = (J + L + M) % 2; const int pe = 1 + (M == 1);
      V E1(n, 1.0); const double* e = pe == 2 ? E.data() : E1.data();
      tally(fit(J, L, M, con, s, l, tm.data(), pe, e, Z.data(), full ? w.data() : nullptr, full ? gr.data() : nullptr, full ? 1 : 0, full ? C.data() : nullptr, con ? cl.data() : nullptr, con ? 30 : 0, 1 + J % 2, ef.data()));
      const int P = (con ? 1 : M) * J * (L - 1) * pe + M * J * 2;
      V c0(P, 0.1), Vc(static_cast<size_t>(P) * P, 0.0); for (int k = 0; k < P; ++k) Vc[static_cast<size_t>(k) * P + k] = 0.01;
      tally(sc_binjoint_predict(n, J, L, M, con, ef.data(), l.data(), pe, e, 2, Z.data(), c0.data(), Vc.data(), rk.data(), se.data()));
      tally(sc_binjoint_predict(n, J, L, M, con, ef.data(), l.data(), pe, e, 2, Z.data(), c0.data(), nullptr, rk.data(), nullptr));
      // sc_binjoint_standard: the exposure set to two levels, with subjects or clusters, weights or not, and without standard errors
      I l2(2 * n, 0); std::fill(l2.begin() + n, l2.end(), 1); V E2(e, e + n * pe), Z2(Z); E2.insert(E2.end(), e, e + n * pe); Z2.insert(Z2.end(), Z.begin(), Z.end());
      V inf(static_cast<size_t>(n) * P, 0.01), ps(2 * M * J), s1(2 * M * J), s2(M * J), s3(M * J);
      tally(sc_binjoint_standard(n, J, L, M, con, ef.data(), 2, l2.data(), pe, E2.data(), 2, Z2.data(), full ? w.data() : nullptr, c0.data(), con ? 30 : n, inf.data(), con ? cl.data() : nullptr, ps.data(), s1.data(), s2.data(), s3.data()));
      tally(sc_binjoint_standard(n, J, L, M, con, ef.data(), 2, l2.data(), pe, E2.data(), 2, Z2.data(), nullptr, c0.data(), 0, nullptr, nullptr, ps.data(), nullptr, nullptr, nullptr)); }
    { V X2(Z), h0(n, 0.0), inf(2 * n, 0.01), bb{0.1, 0.2}, off(n, 0.1), ps(2), s1(2), s2(1), s3(1), Xn(Z); X2.insert(X2.end(), Z.begin(), Z.end()); Xn.insert(Xn.end(), Z.begin(), Z.end()); Xn[7] = NAN;
      auto S = [&](int nn, int K, int link, const double* X, const double* h, const double* bt, int m, const double* D, const int* c) {
        return sc_binreg_standard(nn, 2, K, link, X, off.data(), h, bt, m, D, c, ps.data(), s1.data(), s2.data(), s3.data()); };
      for (int link = 0; link < 3; ++link) { tally(S(n, 2, link, X2.data(), nullptr, bb.data(), n, inf.data(), nullptr)); tally(S(n, 2, link, X2.data(), w.data(), bb.data(), 30, inf.data(), cl.data())); tally(S(n, 2, link, X2.data(), nullptr, bb.data(), 0, nullptr, nullptr)); }
      I cbad = cl; cbad[2] = 30; V big{800.0, 0.0}, l3(4 * n, 1.0); I lo(2 * n, 0), lx(2 * n, 7); V E1(2 * n, 1.0), c1(18, 0.1);
      const int rcs[] = {S(n, 1, 0, X2.data(), nullptr, bb.data(), n, inf.data(), nullptr), S(n, 2, 3, X2.data(), nullptr, bb.data(), n, inf.data(), nullptr), S(n, 2, 0, nullptr, nullptr, bb.data(), n, inf.data(), nullptr),
        S(n, 2, 0, Xn.data(), nullptr, bb.data(), n, inf.data(), nullptr), S(n, 2, 0, X2.data(), h0.data(), bb.data(), n, inf.data(), nullptr), S(n, 2, 0, X2.data(), nullptr, bb.data(), 5, inf.data(), nullptr),
        S(n, 2, 0, X2.data(), nullptr, bb.data(), 30, inf.data(), cbad.data()), S(n, 2, 2, X2.data(), nullptr, big.data(), n, inf.data(), nullptr), S(0, 2, 0, X2.data(), nullptr, bb.data(), 0, nullptr, nullptr),
        sc_binjoint_standard(n, 3, 3, 1, 1, ef.data(), 2, lx.data(), 1, E1.data(), 2, X2.data(), nullptr, c1.data(), 0, nullptr, nullptr, rk.data(), nullptr, nullptr, nullptr),
        sc_binjoint_standard(n, 3, 3, 1, 1, ef.data(), 1, lo.data(), 1, E1.data(), 2, X2.data(), nullptr, c1.data(), 0, nullptr, nullptr, rk.data(), nullptr, nullptr, nullptr),
        sc_binjoint_standard(n, 3, 3, 1, 1, ef.data(), 2, lo.data(), 1, E1.data(), 2, X2.data(), h0.data(), c1.data(), 0, nullptr, nullptr, rk.data(), nullptr, nullptr, nullptr),
        sc_binjoint_standard(n, 3, 3, 1, 1, ef.data(), 2, lo.data(), 1, E1.data(), 2, X2.data(), nullptr, nullptr, 0, nullptr, nullptr, rk.data(), nullptr, nullptr, nullptr)};
      for (int rc : rcs) { ++tried; refused += rc != 0; } }
    tally(sc_binjoint_fit(n, 3, 3, 1, 1, ef.data(), t.data(), st.data(), lv.data(), tm.data(), 1, V(n, 1.0).data(), 1, V(n, 1.0).data(), nullptr, nullptr, 0, nullptr, nullptr, 0, 60, 1e-9, 1, b.data(), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr));
    I sb = st, lb = lv, eb{0, 5, 1}, cb2 = cl, gb = gr; sb[3] = 4; lb[3] = 3; cb2[3] = 30; gb[3] = -1; V tb{6.0, 4.0}, tz{0.0}, te{0.2}, En = E, wn = w, Cn = C; En[5] = NAN; wn[3] = -1.0; Cn[3] = NAN;
    auto no = [&](int rc) { ++tried; refused += rc != 0; };
    const double *e = E.data(), *z = Z.data(); const int* f0 = ef.data();
    no(fit(3, 3, 1, 1, sb, lv, tm.data(), 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, f0));              // status above J
    no(fit(3, 3, 1, 1, st, lb, tm.data(), 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, f0));              // level out of range
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, eb.data()));       // unknown measure
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, nullptr));         // no measure
    no(fit(3, 3, 2, 1, st, lv, tb.data(), 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, f0));              // times not increasing
    no(fit(3, 3, 1, 1, st, lv, tz.data(), 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, f0));              // time 0
    no(fit(3, 3, 1, 1, st, lv, te.data(), 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, f0));              // no event by the time
    no(fit(3, 3, 1, 1, st, lv, nullptr, 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, f0));                // no times
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, En.data(), z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, f0));      // NaN in E
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, e, En.data(), nullptr, nullptr, 0, nullptr, nullptr, 0, 1, f0));      // NaN in Z
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, e, z, wn.data(), nullptr, 0, nullptr, nullptr, 0, 1, f0));            // negative weight
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, e, z, nullptr, gb.data(), 0, nullptr, nullptr, 0, 1, f0));            // censoring group below 0
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, e, z, nullptr, nullptr, 1, Cn.data(), nullptr, 0, 1, f0));            // NaN in the censoring covariates
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, e, z, nullptr, nullptr, 1, nullptr, nullptr, 0, 1, f0));              // no censoring covariates
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, e, z, nullptr, nullptr, 0, nullptr, cb2.data(), 30, 1, f0));          // cluster code out of range
    no(fit(3, 3, 1, 1, st, lv, tm.data(), 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 0, f0));              // threads 0
    no(fit(3, 1, 1, 1, st, lv, tm.data(), 2, e, z, nullptr, nullptr, 0, nullptr, nullptr, 0, 1, f0));              // one level
    no(sc_binjoint_predict(n, 3, 3, 1, 1, f0, lv.data(), 2, e, 2, z, nullptr, nullptr, rk.data(), nullptr));       // no coefficients
    no(sc_binjoint_predict(n, 3, 3, 1, 1, f0, lv.data(), 2, e, 2, z, b.data(), nullptr, rk.data(), se.data()));    // standard errors without a variance
    no(sc_binjoint_predict(n, 3, 3, 1, 1, f0, lb.data(), 2, e, 2, z, V(18, 0.1).data(), nullptr, rk.data(), nullptr));   // level out of range
    no(sc_binjoint_predict(n, 3, 3, 1, 1, f0, lv.data(), 2, e, 2, z, V(18, NAN).data(), nullptr, rk.data(), nullptr));   // NaN coefficient
  }
  // ---- sc_sep_discrete (R10): valid calls of the three methods, with weights and without a censoring model; invalid inputs refused
  { const int ns = 40, nk = 4, py = 3, pd = 3, pc = 2; I sub, kk, yy, dd, cc, a(ns);
    for (int i = 0; i < ns; ++i) {
      a[i] = i % 2; const int m = i % 4; const int ty = m < 3 ? 1 + i % 3 : i % 4;      // 1 censored, 2 competing, 3 event of interest
      for (int k = 0; k <= m; ++k) { sub.push_back(i); kk.push_back(k); const bool last = k == m;
        cc.push_back(last && ty == 1); dd.push_back(last && ty == 2); yy.push_back(last && ty == 3); } }
    const int nr = static_cast<int>(sub.size()), G = ns * nk;
    auto fill = [&](int p, bool grid, int av) { V X(static_cast<size_t>(grid ? G : nr) * p);
      for (int r = 0; r < (grid ? G : nr); ++r) { const int i = grid ? r / nk : sub[r], k = grid ? r % nk : kk[r];
        X[r * p] = 1.0; X[r * p + 1] = av < 0 ? a[i] : av; if (p > 2) X[r * p + 2] = 0.1 * k + 0.05 * (i % 7); } return X; };
    V Xy = fill(py, false, -1), Xy0 = fill(py, true, 0), Xy1 = fill(py, true, 1), Xd = fill(pd, false, -1), Xd0 = fill(pd, true, 0),
      Xd1 = fill(pd, true, 1), Xc = fill(pc, false, -1), Xc0 = fill(pc, true, 0), Xc1 = fill(pc, true, 1);
    V cif(12 * nk), by(py), bd(pd), bc(pc), w(ns), Xa(2 * ns); int it[3]; double wm[3], ba[2];
    for (int i = 0; i < ns; ++i) { Xa[2 * i] = 1.0; Xa[2 * i + 1] = 0.1 * (i % 7); }
    for (int i = 0; i < ns; ++i) w[i] = i % 3;
    auto call = [&](const I& s_, const I& k_, const I& y_, const I& d_, const I& c_, const I& a_, const V& xy0, const double* ww, int pc_, int meth, int nr_, int pa_ = 0, const double* ts = nullptr) {
      return sc_sep_discrete(nr_, ns, nk, s_.data(), k_.data(), y_.data(), d_.data(), c_.data(), a_.data(), py, Xy.data(), xy0.data(), Xy1.data(),
                             pd, Xd.data(), Xd0.data(), Xd1.data(), pc_, pc_ ? Xc.data() : nullptr, pc_ ? Xc0.data() : nullptr,
                             pc_ ? Xc1.data() : nullptr, pa_, pa_ ? Xa.data() : nullptr, ww, meth, cif.data(), by.data(), bd.data(), bc.data(), ba, it, wm, ts); };
    for (int meth = 0; meth <= 3; ++meth) { tally(call(sub, kk, yy, dd, cc, a, Xy0, nullptr, pc, meth, nr)); tally(call(sub, kk, yy, dd, cc, a, Xy0, w.data(), pc, meth, nr)); }
    tally(call(sub, kk, yy, dd, cc, a, Xy0, nullptr, 0, 1, nr));
    for (int meth = 0; meth <= 3; ++meth) tally(call(sub, kk, yy, dd, cc, a, Xy0, w.data(), pc, meth, nr, 2));
    V tv(2 * static_cast<size_t>(G)); for (int q = 0; q < 2 * G; ++q) tv[q] = 0.01 * ((q % 5) - 2);   // sensitivity function (ADR-024)
    tally(call(sub, kk, yy, dd, cc, a, Xy0, nullptr, pc, 3, nr, 0, tv.data())); tally(call(sub, kk, yy, dd, cc, a, Xy0, w.data(), pc, 0, nr, 2, tv.data()));
    { // sc_sep_boot: counts, weights, starting values, a sample without an event (NaN and its code); invalid inputs refused
      const int nb = 5; I cnt(static_cast<size_t>(nb) * ns), rcs(nb); V cb(static_cast<size_t>(nb) * 12 * nk);
      for (int q = 0; q < nb * ns; ++q) cnt[q] = (q * 7 + q / ns) % 3;
      for (int i = 0; i < ns; ++i) cnt[2 * ns + i] = 0;
      auto boot = [&](int meth, const double* ww, const double* sy, int nb_, const int* cn, int nr_, int pa_, const double* ts) {
        return sc_sep_boot(nr_, ns, nk, sub.data(), kk.data(), yy.data(), dd.data(), cc.data(), a.data(), py, Xy.data(), Xy0.data(), Xy1.data(), pd, Xd.data(),
                           Xd0.data(), Xd1.data(), pc, Xc.data(), Xc0.data(), Xc1.data(), pa_, pa_ ? Xa.data() : nullptr, ww, meth, ts, sy, nullptr, nullptr,
                           nullptr, nb_, cn, cb.data(), rcs.data()); };
      for (int meth = 0; meth <= 3; ++meth) { tally(boot(meth, nullptr, nullptr, nb, cnt.data(), nr, 2, nullptr)); tally(boot(meth, w.data(), by.data(), nb, cnt.data(), nr, 0, nullptr)); }
      tally(boot(3, nullptr, by.data(), nb, cnt.data(), nr, 2, tv.data()));
      I cneg(cnt); cneg[3] = -1; V sbig(py, 1e4), snan(py, NAN);
      tally(boot(0, nullptr, sbig.data(), nb, cnt.data(), nr, 2, nullptr)); tally(boot(0, nullptr, snan.data(), nb, cnt.data(), nr, 2, nullptr));
      ++tried; refused += boot(0, nullptr, nullptr, 0, cnt.data(), nr, 2, nullptr) != 0;        // no samples
      ++tried; refused += boot(0, nullptr, nullptr, nb, nullptr, nr, 2, nullptr) != 0;          // counts NULL
      ++tried; refused += boot(0, nullptr, nullptr, nb, cneg.data(), nr, 2, nullptr) != 0;      // negative count
      ++tried; refused += boot(4, nullptr, nullptr, nb, cnt.data(), nr, 2, nullptr) != 0;       // method 4
      ++tried; refused += boot(1, nullptr, nullptr, nb, cnt.data(), nr, 2, tv.data()) != 0;     // sensitivity with the g-formula
      ++tried; refused += boot(0, nullptr, nullptr, nb, cnt.data(), 0, 2, nullptr) != 0; }      // no rows
    V tnan(tv); tnan[7] = NAN; V tbig(tv); for (double& v : tbig) v = 5.0;
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, nullptr, pc, 1, nr, 0, tv.data()) != 0;     // sensitivity with the g-formula
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, nullptr, pc, 2, nr, 0, tv.data()) != 0;     // sensitivity with method 2
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, nullptr, pc, 3, nr, 0, tnan.data()) != 0;   // NaN in the sensitivity function
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, nullptr, pc, 3, nr, 0, tbig.data()) != 0;   // adjusted hazard above 1
    I abad(a); abad[0] = 2; I a1(ns, 1); I kgap(kk); kgap[1] = 2; I kdup(kk); kdup[2] = kdup[1]; I y0(nr, 0); I sbad(sub); sbad[0] = ns;
    I yearly(yy); yearly[1] = 1; I zero(nr, 0);
    V xnan(Xy0); xnan[5] = NAN; V wneg(w); wneg[3] = -1.0; V wz(ns, 0.0);
    ++tried; refused += call(sub, kk, yy, dd, cc, abad, Xy0, nullptr, pc, 1, nr) != 0;      // treatment not 0/1
    ++tried; refused += call(sub, kk, yy, dd, cc, a1, Xy0, nullptr, pc, 1, nr) != 0;        // one arm empty
    ++tried; refused += call(sub, kgap, yy, dd, cc, a, Xy0, nullptr, pc, 1, nr) != 0;       // gap in the intervals
    ++tried; refused += call(sub, kdup, yy, dd, cc, a, Xy0, nullptr, pc, 1, nr) != 0;       // repeated interval
    ++tried; refused += call(sub, kk, yearly, dd, cc, a, Xy0, nullptr, pc, 1, nr) != 0;     // event before the last row
    ++tried; refused += call(sub, kk, zero, zero, zero, a, Xy0, nullptr, pc, 1, nr) != 0;   // rows stop early without an event
    ++tried; refused += call(sbad, kk, yy, dd, cc, a, Xy0, nullptr, pc, 1, nr) != 0;        // subject out of range
    ++tried; refused += call(sub, kk, yy, dd, cc, a, xnan, nullptr, pc, 1, nr) != 0;        // NaN in a grid
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, wneg.data(), pc, 1, nr) != 0;     // negative weight
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, wz.data(), pc, 1, nr) != 0;       // all weights zero
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, nullptr, pc, 4, nr) != 0;         // method 4
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, nullptr, pc, -1, nr) != 0;        // method -1
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, nullptr, 0, 2, nr) != 0;          // censored rows, no censoring model
    ++tried; refused += call(sub, kk, y0, dd, cc, a, Xy0, nullptr, pc, 1, nr) != 0;         // no event of interest
    ++tried; refused += call(sub, kk, yy, dd, cc, a, Xy0, nullptr, pc, 1, 0) != 0;          // no rows
    ++tried; refused += sc_sep_discrete(nr, ns, nk, sub.data(), kk.data(), yy.data(), dd.data(), cc.data(), a.data(), py, Xy.data(), Xy0.data(),
                                        Xy1.data(), pd, Xd.data(), Xd0.data(), Xd1.data(), pc, Xc.data(), Xc0.data(), Xc1.data(), 0, nullptr, nullptr, 1,
                                        nullptr, by.data(), bd.data(), bc.data(), nullptr, it, wm, nullptr) != 0;   // cif NULL
    ++tried; refused += sc_sep_discrete(nr, ns, nk, sub.data(), kk.data(), yy.data(), dd.data(), cc.data(), a.data(), py, Xy.data(), Xy0.data(),
                                        Xy1.data(), pd, Xd.data(), Xd0.data(), Xd1.data(), pc, nullptr, Xc0.data(), Xc1.data(), 0, nullptr, nullptr, 2,
                                        cif.data(), by.data(), bd.data(), bc.data(), nullptr, it, wm, nullptr) != 0;  // pc > 0 with Xc NULL
    V xanan(Xa); xanan[3] = NAN;
    ++tried; refused += sc_sep_discrete(nr, ns, nk, sub.data(), kk.data(), yy.data(), dd.data(), cc.data(), a.data(), py, Xy.data(), Xy0.data(),
                                        Xy1.data(), pd, Xd.data(), Xd0.data(), Xd1.data(), pc, Xc.data(), Xc0.data(), Xc1.data(), 2, nullptr, nullptr, 2,
                                        cif.data(), by.data(), bd.data(), bc.data(), ba, it, wm, nullptr) != 0;   // pa > 0 with Xa NULL
    ++tried; refused += sc_sep_discrete(nr, ns, nk, sub.data(), kk.data(), yy.data(), dd.data(), cc.data(), a.data(), py, Xy.data(), Xy0.data(),
                                        Xy1.data(), pd, Xd.data(), Xd0.data(), Xd1.data(), pc, Xc.data(), Xc0.data(), Xc1.data(), 2, xanan.data(), nullptr, 2,
                                        cif.data(), by.data(), bd.data(), bc.data(), ba, it, wm, nullptr) != 0;   // NaN in Xa
    ++tried; refused += sc_sep_discrete(nr, ns, nk, sub.data(), kk.data(), yy.data(), dd.data(), cc.data(), a.data(), py, Xy.data(), Xy0.data(),
                                        Xy1.data(), pd, Xd.data(), Xd0.data(), Xd1.data(), pc, Xc.data(), Xc0.data(), Xc1.data(), -1, Xa.data(), nullptr, 2,
                                        cif.data(), by.data(), bd.data(), bc.data(), ba, it, wm, nullptr) != 0; }  // pa < 0
  { // ---- sc_sep_expand (R10): valid calls (events, censoring, follow-up beyond the last break); invalid inputs refused
    const int n = 30; std::vector<double> t(n); std::vector<int> st(n);
    for (int i = 0; i < n; ++i) { t[i] = 0.37 * i; st[i] = i % 4; }
    const double br[5] = {0.0, 2.0, 4.0, 6.0, 8.0};
    int nr = 0; tally(sc_sep_expand(n, t.data(), st.data(), 1, 5, br, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nr));
    std::vector<int> s1(nr), k1(nr), y1(nr), d1(nr), c1(nr);
    tally(sc_sep_expand(n, t.data(), st.data(), 1, 5, br, nr, s1.data(), k1.data(), y1.data(), d1.data(), c1.data(), &nr));
    int nr2 = 0; tally(sc_sep_expand(n, t.data(), st.data(), 2, 2, br, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nr2));
    int m = 0;
    ++tried; refused += sc_sep_expand(0, t.data(), st.data(), 1, 5, br, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &m) != 0;  // n = 0
    ++tried; refused += sc_sep_expand(n, t.data(), st.data(), 1, 1, br, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &m) != 0;  // one break
    ++tried; refused += sc_sep_expand(n, t.data(), st.data(), 0, 5, br, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &m) != 0;  // cause 0
    const double bd1[3] = {0.0, 3.0, 3.0}, bd2[3] = {-1.0, 3.0, 5.0}, bd3[3] = {0.0, NAN, 5.0}, bd4[3] = {1.0, 3.0, 5.0};
    ++tried; refused += sc_sep_expand(n, t.data(), st.data(), 1, 3, bd1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &m) != 0;  // breaks not increasing
    ++tried; refused += sc_sep_expand(n, t.data(), st.data(), 1, 3, bd2, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &m) != 0;  // negative first break
    ++tried; refused += sc_sep_expand(n, t.data(), st.data(), 1, 3, bd3, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &m) != 0;  // NaN break
    ++tried; refused += sc_sep_expand(n, t.data(), st.data(), 1, 3, bd4, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &m) != 0;  // time below first break
    std::vector<double> tn(t); tn[2] = NAN; std::vector<int> sn(st); sn[3] = -1;
    ++tried; refused += sc_sep_expand(n, tn.data(), st.data(), 1, 5, br, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &m) != 0;  // NaN time
    ++tried; refused += sc_sep_expand(n, t.data(), sn.data(), 1, 5, br, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &m) != 0;  // negative status
    ++tried; refused += sc_sep_expand(n, t.data(), st.data(), 1, 5, br, nr - 1, s1.data(), k1.data(), y1.data(), d1.data(), c1.data(), &m) != 0;  // cap too small
    ++tried; refused += sc_sep_expand(n, t.data(), st.data(), 1, 5, br, nr, nullptr, k1.data(), y1.data(), d1.data(), c1.data(), &m) != 0;  // sub NULL
    ++tried; refused += sc_sep_expand(n, t.data(), st.data(), 1, 5, br, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr) != 0;  // nrow NULL
  }
  { // ---- sc_sep_cover (R10 stage 2b): valid calls; invalid inputs refused
    const int id[6] = {0, 0, 0, 1, 2, 2}; const double st[6] = {0, 1.5, 3, 0, 0, 2}, sp[6] = {1.5, 3, 5, 4, 2, 2.5};
    const double br[5] = {0, 1, 2, 3, 4}; int rw[12];
    tally(sc_sep_cover(6, id, st, sp, 3, 5, br, rw));
    const int idb[6] = {0, 0, 1, 0, 2, 2}; const double stg[6] = {0, 1.0, 3, 0, 0, 2}, st1[6] = {0.5, 1.5, 3, 0, 0, 2}, spb[6] = {1.5, 3, 5, 4, 2, 1};
    const double bnan[5] = {0, 1, NAN, 3, 4};
    ++tried; refused += sc_sep_cover(6, idb, st, sp, 3, 5, br, rw) != 0;        // not grouped by subject
    ++tried; refused += sc_sep_cover(6, id, stg, sp, 3, 5, br, rw) != 0;        // gap in the rows of a subject
    ++tried; refused += sc_sep_cover(6, id, st1, sp, 3, 5, br, rw) != 0;        // first row starts after breaks[0]
    ++tried; refused += sc_sep_cover(6, id, st, spb, 3, 5, br, rw) != 0;        // stop <= start
    ++tried; refused += sc_sep_cover(6, id, st, sp, 4, 5, br, rw) != 0;         // a subject without rows
    ++tried; refused += sc_sep_cover(6, id, st, sp, 2, 5, br, rw) != 0;         // id out of range
    ++tried; refused += sc_sep_cover(6, id, st, sp, 3, 5, bnan, rw) != 0;       // NaN break
    ++tried; refused += sc_sep_cover(6, id, st, sp, 3, 1, br, rw) != 0;         // one break
    ++tried; refused += sc_sep_cover(6, id, st, sp, 3, 5, br, nullptr) != 0;    // row NULL
  }
  { // ---- sc_pepe_mori, sc_fixed_time_chisq (R10 group B): valid calls for every weight and type; invalid inputs refused
    const int n = 40; std::vector<double> t(n); std::vector<int> st(n), g(n);
    for (int i = 0; i < n; ++i) { t[i] = 0.1 + 0.23 * (i % 17) + 0.01 * i; st[i] = i % 3; g[i] = i % 2; }
    double o[7];
    for (int w = 0; w < 3; ++w) for (int ty = 0; ty < 2; ++ty) tally(sc_pepe_mori(n, t.data(), st.data(), g.data(), 1, NAN, w, ty, o));
    tally(sc_pepe_mori(n, t.data(), st.data(), g.data(), 2, 2.0, 0, 0, o));
    std::vector<double> tn(t); tn[5] = NAN; std::vector<int> sn(st); sn[4] = -2; std::vector<int> gb(g); gb[3] = 2;
    std::vector<int> g0(n, 0);
    ++tried; refused += sc_pepe_mori(1, t.data(), st.data(), g.data(), 1, NAN, 0, 0, o) != 0;          // n = 1
    ++tried; refused += sc_pepe_mori(n, tn.data(), st.data(), g.data(), 1, NAN, 0, 0, o) != 0;         // NaN time
    ++tried; refused += sc_pepe_mori(n, t.data(), sn.data(), g.data(), 1, NAN, 0, 0, o) != 0;          // negative status
    ++tried; refused += sc_pepe_mori(n, t.data(), st.data(), gb.data(), 1, NAN, 0, 0, o) != 0;         // group code 2
    ++tried; refused += sc_pepe_mori(n, t.data(), st.data(), g0.data(), 1, NAN, 0, 0, o) != 0;         // one group empty
    ++tried; refused += sc_pepe_mori(n, t.data(), st.data(), g.data(), 0, NAN, 0, 0, o) != 0;          // cause 0
    ++tried; refused += sc_pepe_mori(n, t.data(), st.data(), g.data(), 1, NAN, 3, 0, o) != 0;          // weight 3
    ++tried; refused += sc_pepe_mori(n, t.data(), st.data(), g.data(), 1, NAN, 0, 2, o) != 0;          // type 2
    ++tried; refused += sc_pepe_mori(n, t.data(), st.data(), g.data(), 1, 1e6, 0, 0, o) != 0;          // tau beyond follow-up
    ++tried; refused += sc_pepe_mori(n, t.data(), st.data(), g.data(), 1, -1.0, 0, 0, o) != 0;         // negative tau
    ++tried; refused += sc_pepe_mori(n, t.data(), st.data(), g.data(), 1, INFINITY, 0, 0, o) != 0;     // infinite tau
    ++tried; refused += sc_pepe_mori(n, t.data(), st.data(), g.data(), 1, NAN, 0, 0, nullptr) != 0;    // out NULL
    ++tried; refused += sc_pepe_mori(n, nullptr, st.data(), g.data(), 1, NAN, 0, 0, o) != 0;           // time NULL
    const double th[3] = {0.2, 0.3, 0.25}, v[3] = {0.001, 0.002, 0.0015}, v0[3] = {0.001, 0.0, 0.0015}, thn[3] = {0.2, NAN, 0.25};
    double oc[3];
    tally(sc_fixed_time_chisq(3, th, v, oc)); tally(sc_fixed_time_chisq(2, th, v, oc));
    ++tried; refused += sc_fixed_time_chisq(1, th, v, oc) != 0;           // one group
    ++tried; refused += sc_fixed_time_chisq(3, th, v0, oc) != 0;          // zero variance
    ++tried; refused += sc_fixed_time_chisq(3, thn, v, oc) != 0;          // NaN estimate
    ++tried; refused += sc_fixed_time_chisq(3, th, v, nullptr) != 0;      // out NULL
  }
  // ---- sc_constrainedK_fit2 (ADR-029): invalid inputs refused (entry >= time, negative / NaN entry, negative / infinite weight,
  // cluster out of range, n_cluster 0, all events of a cause with weight 0, family out of range, Weibull baseline, theta NULL)
  { const int n = 12, K = 2; V t(n), e(n, 0.1), w(n, 1.0), th(20), vm(400), vr(400); I c(n), cl(n), fam = {1}, famb = {7};
    for (int i = 0; i < n; ++i) { t[i] = 0.5 + 0.2 * i; c[i] = i % 3; cl[i] = i / 3; }
    sc_fit_info inf{};
    auto ck = [&](const double* en, const double* ww, const int* cc, int C, const int* fm, int base, double* thp) {
      ++tried; refused += sc_constrainedK_fit2(n, 0, en, t.data(), c.data(), nullptr, K, ww, 0, 0.0, base, fm, 0, nullptr, nullptr, 0, nullptr,
                                               nullptr, cc, C, nullptr, 50, 1e-8, thp, vm.data(), vr.data(), &inf, 2) != 0;
    };
    V e1(e); e1[4] = t[4]; ck(e1.data(), nullptr, nullptr, 0, fam.data(), 0, th.data());
    V e2(e); e2[5] = -0.1; ck(e2.data(), nullptr, nullptr, 0, fam.data(), 0, th.data());
    V e3(e); e3[6] = NAN; ck(e3.data(), nullptr, nullptr, 0, fam.data(), 0, th.data());
    V w1(w); w1[2] = -1.0; ck(nullptr, w1.data(), nullptr, 0, fam.data(), 0, th.data());
    V w2(w); w2[3] = INFINITY; ck(nullptr, w2.data(), nullptr, 0, fam.data(), 0, th.data());
    I cb(cl); cb[11] = 9; ck(nullptr, nullptr, cb.data(), 4, fam.data(), 0, th.data());
    ck(nullptr, nullptr, cl.data(), 0, fam.data(), 0, th.data());
    V w0(w); for (int i = 0; i < n; ++i) if (c[i] == 2) w0[i] = 0.0; ck(nullptr, w0.data(), nullptr, 0, fam.data(), 0, th.data());
    ck(e.data(), w.data(), cl.data(), 4, famb.data(), 0, th.data());
    ck(e.data(), w.data(), cl.data(), 4, fam.data(), 2, th.data());
    ck(e.data(), w.data(), cl.data(), 4, fam.data(), 0, nullptr);
  }
  // ---- sc_directcif_fit2 / sc_directcif_predict2 (ADR-027): invalid inputs refused
  { const int n = 12, K = 2; V t(n), e(n, 0.1), w(n, 1.0), of(2 * n, 0.0), Vv(n, 1.0), th(20), vv(400), o(8), se(8); I c(n), cl(n), af = {0, 0}, bs = {0, 0}, vu = {1, 0, 1, 0};
    for (int i = 0; i < n; ++i) { t[i] = 0.5 + 0.2 * i; c[i] = i % 3; cl[i] = i / 3; }
    sc_fit_info inf{};
    auto f2 = [&](int est, const double* en, const double* tt, const int* cc, const double* ww, const double* oo, int nv, const double* VV, const int* vvu,
                  const int* cg, const int* clu, int ncl, double* thp) {
      ++tried; refused += sc_directcif_fit2(n, 0, K, est, 0, en, tt, nullptr, cc, nullptr, ww, oo, nv, VV, vvu, af.data(), nullptr, bs.data(), nullptr, nullptr, 0,
                                            cg, 0, 0, nullptr, 0, nullptr, 0, 0, clu, ncl, nullptr, 20, 1e-8, thp, vv.data(), vv.data(), nullptr, nullptr,
                                            nullptr, nullptr, nullptr, nullptr, &inf, nullptr, 2) != 0;
    };
    V ebad(e); ebad[3] = t[3]; V enan(e); enan[0] = NAN; V wneg(w); wneg[1] = -1.0; V ofn(of); ofn[5] = NAN; V Vn(Vv); Vn[2] = NAN;
    I vbad = {2, 0, 1, 0}; I clb(cl); clb[0] = 9; I cnoev(n, 0); for (int i = 0; i < n; ++i) cnoev[i] = i % 2;
    V wz(w); for (int i = 0; i < n; ++i) if (c[i] == 2) wz[i] = 0.0;
    f2(1, nullptr, t.data(), c.data(), nullptr, nullptr, 0, nullptr, nullptr, nullptr, nullptr, 0, th.data());      // weighted with K = 2
    f2(2, nullptr, t.data(), c.data(), nullptr, nullptr, 0, nullptr, nullptr, nullptr, nullptr, 0, th.data());      // estimation 2
    f2(0, ebad.data(), t.data(), c.data(), nullptr, nullptr, 0, nullptr, nullptr, nullptr, nullptr, 0, th.data());  // entry = time
    f2(0, enan.data(), t.data(), c.data(), nullptr, nullptr, 0, nullptr, nullptr, nullptr, nullptr, 0, th.data());  // NaN entry
    f2(0, e.data(), t.data(), c.data(), wneg.data(), nullptr, 0, nullptr, nullptr, nullptr, nullptr, 0, th.data()); // negative weight
    f2(0, e.data(), t.data(), c.data(), wz.data(), nullptr, 0, nullptr, nullptr, nullptr, nullptr, 0, th.data());   // cause 2 only with weight 0
    f2(0, e.data(), t.data(), c.data(), nullptr, ofn.data(), 0, nullptr, nullptr, nullptr, nullptr, 0, th.data());  // NaN offset
    f2(0, e.data(), t.data(), c.data(), nullptr, nullptr, 1, Vn.data(), vu.data(), nullptr, nullptr, 0, th.data()); // NaN in V
    f2(0, e.data(), t.data(), c.data(), nullptr, nullptr, 1, Vv.data(), vbad.data(), nullptr, nullptr, 0, th.data()); // flag 2
    f2(0, e.data(), t.data(), c.data(), nullptr, nullptr, 1, nullptr, vu.data(), nullptr, nullptr, 0, th.data());   // V NULL with nv = 1
    f2(0, e.data(), t.data(), c.data(), nullptr, nullptr, 0, nullptr, nullptr, nullptr, clb.data(), 4, th.data());  // cluster out of range
    f2(0, e.data(), t.data(), c.data(), nullptr, nullptr, 0, nullptr, nullptr, nullptr, cl.data(), 0, th.data());   // n_cluster 0
    f2(0, e.data(), t.data(), c.data(), nullptr, nullptr, 0, nullptr, nullptr, cl.data(), nullptr, 0, th.data());   // cens_group for joint
    f2(0, e.data(), t.data(), cnoev.data(), nullptr, nullptr, 0, nullptr, nullptr, nullptr, nullptr, 0, th.data()); // no event of cause 2
    f2(0, e.data(), t.data(), c.data(), nullptr, nullptr, 0, nullptr, nullptr, nullptr, nullptr, 0, nullptr);        // theta NULL
    // weighted (ADR-028), K = 1
    { I af1 = {0}, bs1 = {0}; double av1 = 0.0; double Zc[12];
      for (int i = 0; i < n; ++i) Zc[i] = i % 2;
      auto fw = [&](int interest, const double* en, const double* t2, int constraint, const int* cg, int cm, int pc, const double* Z, int ew, int grid,
                    const double* ww, int pt = 0, const double* Zt = nullptr) {
        ++tried; refused += sc_directcif_fit2(n, 0, 1, 1, interest, en, t.data(), t2, c.data(), nullptr, ww, nullptr, 0, nullptr, nullptr, af1.data(), &av1,
                                              bs1.data(), nullptr, nullptr, constraint, cg, cm, pc, Z, pt, Zt, ew, grid, nullptr, 0, nullptr, 20, 1e-8,
                                              th.data(), vv.data(), vv.data(), vv.data(), nullptr, nullptr, nullptr, nullptr, nullptr, &inf, nullptr, 2) != 0;
      };
      I cgneg(n, 0); cgneg[4] = -1; V wz1(w); for (int i = 0; i < n; ++i) if (c[i] == 1) wz1[i] = 0.0;
      fw(0, nullptr, nullptr, 0, nullptr, 0, 0, nullptr, 0, 0, nullptr);            // interest 0
      fw(1, ebad.data(), nullptr, 0, nullptr, 0, 0, nullptr, 0, 0, nullptr);        // entry = time
      fw(1, nullptr, t.data(), 0, nullptr, 0, 0, nullptr, 0, 0, nullptr);           // interval data
      fw(1, nullptr, nullptr, 1, nullptr, 0, 0, nullptr, 0, 0, nullptr);           // constraint
      fw(1, nullptr, nullptr, 0, cgneg.data(), 0, 0, nullptr, 0, 0, nullptr);       // negative censoring group
      fw(1, e.data(), nullptr, 0, nullptr, 0, 0, nullptr, 2, 0, nullptr);          // entry_weights 2
      fw(1, nullptr, nullptr, 0, nullptr, 0, 0, nullptr, 0, -1, nullptr);          // grid < 0
      I cg0(n, 0); double Zn[12];
      for (int i = 0; i < n; ++i) Zn[i] = i == 3 ? NAN : 1.0 * (i % 2);
      fw(1, e.data(), nullptr, 0, cg0.data(), 1, 1, Zc, 0, 0, nullptr);            // Cox censoring model with entry and groups (-8)
      fw(1, nullptr, nullptr, 0, nullptr, 1, 1, Zn, 0, 0, nullptr);                // non-finite Z_cens
      fw(1, nullptr, nullptr, 0, nullptr, 1, 1, Zc, 0, 0, nullptr, 1, Zc);         // entry model without entry
      fw(1, e.data(), nullptr, 0, nullptr, 0, 0, nullptr, 0, 0, nullptr, 1, Zc);   // entry model without a censoring model
      fw(1, e.data(), nullptr, 0, nullptr, 1, 1, Zc, 0, 0, nullptr, 1, nullptr);   // p_trunc 1 with Z_trunc NULL
      fw(1, nullptr, nullptr, 0, nullptr, 1, 0, Zc, 0, 0, nullptr);                // cens_model 1 with p_cens 0
      fw(1, nullptr, nullptr, 0, nullptr, 2, 0, nullptr, 0, 0, nullptr);           // cens_model 2
      fw(1, nullptr, nullptr, 0, nullptr, 0, 1, Zc, 0, 0, nullptr);                // Z_cens without a model
      fw(1, nullptr, nullptr, 0, nullptr, 0, 0, nullptr, 0, 0, wz1.data());        // no event of the cause with weight > 0
    }
    ++tried; refused += sc_directcif_nparam2(0, K, af.data(), bs.data(), nullptr, 1, nullptr) < 0;                 // vuse NULL
    ++tried; refused += sc_directcif_nparam2(0, K, af.data(), bs.data(), nullptr, 1, vbad.data()) < 0;             // flag 2
    double tm[2] = {1.0, 2.0}, X0[4] = {0, 0, 0, 0};
    auto p2 = [&](int k, int nv, const int* vvu, const double* Vnew, int avg, double* var) {
      ++tried; refused += sc_directcif_predict2(0, K, af.data(), nullptr, bs.data(), nullptr, nullptr, nv, vvu, th.data(), var, k, 2, X0, nullptr, Vnew, 2, tm,
                                                avg, o.data(), se.data()) != 0;
    };
    p2(3, 0, nullptr, nullptr, 0, vv.data());       // cause out of range
    p2(1, 1, vu.data(), nullptr, 0, vv.data());     // Vnew NULL with nv = 1
    p2(1, 0, nullptr, nullptr, 2, vv.data());       // average 2
    p2(1, 0, nullptr, nullptr, 0, nullptr);         // SE without var
    // sc_directcif_rmtl2, sc_constrainedK_rmtl_cov, sc_constrained_rmtl: negative, infinite, NaN horizon, nt 0, NULL taus,
    // cause out of range, average 2, SE without var, K 1 for the constrained model
    double tbad[3][2] = {{1.0, -0.5}, {1.0, INFINITY}, {NAN, 1.0}};
    auto r2 = [&](int k, int nt, const double* tt, int avg, double* var) {
      ++tried; refused += sc_directcif_rmtl2(0, K, af.data(), nullptr, bs.data(), nullptr, nullptr, 0, nullptr, th.data(), var, k, 2, X0, nullptr, nullptr,
                                             nt, tt, avg, o.data(), se.data()) != 0;
    };
    for (auto& tb : tbad) r2(1, 2, tb, 0, vv.data());
    r2(1, 0, tm, 0, vv.data());
    r2(1, 2, nullptr, 0, vv.data());
    r2(3, 2, tm, 0, vv.data());
    r2(1, 2, tm, 2, vv.data());
    r2(1, 2, tm, 0, nullptr);
    I fam2 = {0, 0};
    for (auto& tb : tbad) {
      ++tried; refused += sc_constrainedK_rmtl_cov(0, 3, 0, 0.0, 0, fam2.data(), 0, nullptr, 0, nullptr, th.data(), vv.data(), 1, 0, 2, X0, nullptr, nullptr,
                                                   2, tb, o.data(), se.data()) != 0;
      ++tried; refused += sc_constrained_rmtl(0, 0, 0.0, 0, 0, th.data(), vv.data(), 1, 0, 2, X0, 2, tb, o.data(), se.data()) != 0;
    }
    ++tried; refused += sc_constrainedK_rmtl_cov(0, 1, 0, 0.0, 0, fam2.data(), 0, nullptr, 0, nullptr, th.data(), vv.data(), 1, 0, 2, X0, nullptr, nullptr,
                                                 2, tm, o.data(), se.data()) != 0;
    ++tried; refused += sc_constrainedK_rmtl_cov(0, 3, 0, 0.0, 0, fam2.data(), 0, nullptr, 0, nullptr, th.data(), vv.data(), 4, 0, 2, X0, nullptr, nullptr,
                                                 2, tm, o.data(), se.data()) != 0;
    ++tried; refused += sc_constrained_rmtl(0, 0, 0.0, 0, 0, th.data(), nullptr, 1, 0, 2, X0, 2, tm, o.data(), se.data()) != 0;
    ++tried; refused += sc_constrained_rmtl(0, 0, 0.0, 0, 0, th.data(), vv.data(), 3, 0, 2, X0, 2, tm, o.data(), se.data()) != 0;
    // threads outside 1..1024 (sc_directcif_fit2, sc_constrainedK_fit2)
    for (int thr : {0, 1025}) {
      ++tried; refused += sc_directcif_fit2(1, 0, 1, 0, 0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 0, nullptr, nullptr, nullptr, nullptr,
                                            nullptr, nullptr, nullptr, 0, nullptr, 0, 0, nullptr, 0, nullptr, 0, 0, nullptr, 0, nullptr, 1, 1e-8, nullptr, nullptr,
                                            nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, thr) == -1;
      ++tried; refused += sc_constrainedK_fit2(1, 0, nullptr, nullptr, nullptr, nullptr, 2, nullptr, 0, 0.0, 0, nullptr, 0, nullptr, nullptr, 0, nullptr, nullptr,
                                               nullptr, 0, nullptr, 1, 1e-8, nullptr, nullptr, nullptr, nullptr, thr) == -1; }
    // sc_cond_limit: m 0, unknown family, NaN parameter, NULL output; then the limit itself and a Weibull distribution
    { const int fm[2] = {0, 1}, fbad[2] = {0, 4}; double pr[4] = {-1.0, -150.0, -1.0, -150.0}, pn[4] = {0.0, NAN, 0.0, 0.0}; int at[2] = {-1, -1};
      ++tried; refused += sc_cond_limit(0, fm, pr, at) != 0;
      ++tried; refused += sc_cond_limit(2, fbad, pr, at) != 0;
      ++tried; refused += sc_cond_limit(2, fm, pn, at) != 0;
      ++tried; refused += sc_cond_limit(2, fm, pr, nullptr) != 0;
      ++tried; refused += sc_cond_limit(2, fm, pr, at) == 0 && at[0] == 1 && at[1] == 0; }
    // sc_wald_subset: nq 0, nq > P, index out of range, repeated index, NaN variance, not positive definite, NULL outputs
    { double thw[2] = {0.5, 0.2}, vw[4] = {1.0, 0.0, 0.0, 1.0}, vnan[4] = {1.0, 0.0, 0.0, NAN}, vnpd[4] = {1.0, 2.0, 2.0, 1.0}, z0[2] = {0, 0}, st = 0, pv = 0;
      const int ia[2] = {0, 1}, ib[2] = {0, 2}, ic[2] = {1, 1};
      ++tried; refused += sc_wald_subset(2, thw, vw, 0, ia, z0, &st, &pv) != 0;
      ++tried; refused += sc_wald_subset(2, thw, vw, 3, ia, z0, &st, &pv) != 0;
      ++tried; refused += sc_wald_subset(2, thw, vw, 2, ib, z0, &st, &pv) != 0;
      ++tried; refused += sc_wald_subset(2, thw, vw, 2, ic, z0, &st, &pv) != 0;
      ++tried; refused += sc_wald_subset(2, thw, vnan, 2, ia, z0, &st, &pv) != 0;
      ++tried; refused += sc_wald_subset(2, thw, vnpd, 2, ia, z0, &st, &pv) != 0;
      ++tried; refused += sc_wald_subset(2, thw, vw, 2, ia, z0, nullptr, &pv) != 0; }
    // sc_directcif_score_test: nq 0, nq = P, index out of range, repeated index, robust 2, NaN or NULL theta, cluster out of
    // range, entry = time, NULL outputs
    { V ths(4, 0.1); ths[0] = -0.5; ths[2] = -0.5; V thn(ths); thn[1] = NAN; double st = 0, pv = 0;
      const int i1[1] = {1}, i4[4] = {0, 1, 2, 3}, iout[1] = {4}, irep[2] = {1, 1};
      auto sct = [&](const double* en, const double* thp, int nq, const int* ii, int rob, const int* clu, int ncl, double* stp) {
        ++tried; refused += sc_directcif_score_test(n, 0, K, en, t.data(), nullptr, c.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr,
                                                    af.data(), nullptr, bs.data(), nullptr, nullptr, thp, nq, ii, rob, clu, ncl, nullptr, stp, &pv) != 0;
      };
      sct(nullptr, ths.data(), 0, i1, 0, nullptr, 0, &st);
      sct(nullptr, ths.data(), 4, i4, 0, nullptr, 0, &st);
      sct(nullptr, ths.data(), 1, iout, 0, nullptr, 0, &st);
      sct(nullptr, ths.data(), 2, irep, 0, nullptr, 0, &st);
      sct(nullptr, ths.data(), 1, i1, 2, nullptr, 0, &st);
      sct(nullptr, thn.data(), 1, i1, 0, nullptr, 0, &st);
      sct(nullptr, nullptr, 1, i1, 0, nullptr, 0, &st);
      sct(nullptr, ths.data(), 1, i1, 1, clb.data(), 4, &st);
      sct(ebad.data(), ths.data(), 1, i1, 0, nullptr, 0, &st);
      sct(nullptr, ths.data(), 1, i1, 0, nullptr, 0, nullptr); }
    // sc_directcif_cumres_time: max_grid 1, B < 0, multiplier 3, nkeep < 0, NULL theta, NULL outputs, group code out of range,
    // cluster out of range, entry = time, fewer than three event times
    { V ths(4, 0.1); ths[0] = -0.5; ths[2] = -0.5; V thn(ths); thn[1] = NAN;
      const int g0[4] = {0, 0, 0, 0}, gbad[4] = {0, 0, 0, 5};
      V gr(8), ob(32), sdv(4), sp(4), pvv(4), spg(1), pvg(1), sims(64), var(32); int mm = 0;
      auto cr = [&](const double* en, const double* thp, int mg, const int* grp, int B, int mult, int nkeep, const int* clu, int ncl, double* outg) {
        ++tried; refused += sc_directcif_cumres_time(n, 0, K, en, t.data(), c.data(), nullptr, nullptr, nullptr, 0, nullptr, nullptr, af.data(),
                                                    nullptr, bs.data(), nullptr, nullptr, thp, clu, ncl, mg, grp, 1, B, mult, 3ULL, nkeep, &mm, outg,
                                                    ob.data(), sdv.data(), sp.data(), pvv.data(), spg.data(), pvg.data(), sims.data(), var.data()) != 0;
      };
      cr(nullptr, ths.data(), 1, g0, 10, 0, 1, nullptr, 0, gr.data());
      cr(nullptr, ths.data(), 8, g0, -1, 0, 1, nullptr, 0, gr.data());
      cr(nullptr, ths.data(), 8, g0, 10, 3, 1, nullptr, 0, gr.data());
      cr(nullptr, ths.data(), 8, g0, 10, 0, -1, nullptr, 0, gr.data());
      cr(nullptr, nullptr, 8, g0, 10, 0, 1, nullptr, 0, gr.data());
      cr(nullptr, thn.data(), 8, g0, 10, 0, 1, nullptr, 0, gr.data());
      cr(nullptr, ths.data(), 8, g0, 10, 0, 1, nullptr, 0, nullptr);
      cr(nullptr, ths.data(), 8, gbad, 10, 0, 1, nullptr, 0, gr.data());
      cr(nullptr, ths.data(), 8, g0, 10, 0, 1, clb.data(), 4, gr.data());
      cr(ebad.data(), ths.data(), 8, g0, 10, 0, 1, nullptr, 0, gr.data()); }
    // sc_directcif_cumres_resid: kcause 0 and K + 1, xtype 2, xcol out of range, grids < 2, B < 0, multiplier 3, nkeep < 0, NULL theta, NULL
    // outputs, cluster out of range, entry = time, omnibus 2
    { V ths(4, 0.1); ths[0] = -0.5; ths[2] = -0.5; V thn(ths); thn[1] = NAN; V Xc(n); for (int i = 0; i < n; ++i) Xc[i] = 0.1 * i;
      V gt(8), gz(12), ob(96), sims(192), var(96); double sp1 = 0, pv1 = 0; int mt1 = 0, mz1 = 0;
      auto cr = [&](const double* en, const double* thp, int kc, int xt, int xcol, int omni, int mgt, int mgz, int B, int mult, int nkeep, const int* clu, int ncl, double* outp) {
        ++tried; refused += sc_directcif_cumres_resid(n, 1, K, en, t.data(), c.data(), Xc.data(), nullptr, nullptr, 0, nullptr, nullptr, af.data(),
                                                     nullptr, bs.data(), nullptr, nullptr, thp, clu, ncl, kc, xt, xcol, omni, mgt, mgz, B, mult, 3ULL,
                                                     nkeep, &mt1, &mz1, gt.data(), gz.data(), ob.data(), &sp1, outp, sims.data(), var.data()) != 0;
      };
      (void)ths; (void)thn;
      V thp(static_cast<size_t>(sc_directcif_nparam(1, K, af.data(), bs.data(), nullptr)), 0.1); V thq(thp); thq[0] = NAN;
      cr(nullptr, thp.data(), 0, 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), K + 1, 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), 1, 2, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), 1, 0, 1, 0, 7, 12, 10, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), 1, 0, 0, 3, 7, 12, 10, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), 1, 0, 0, 0, 1, 12, 10, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), 1, 0, 0, 0, 7, 1, 10, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), 1, 0, 0, 0, 7, 12, -1, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), 1, 0, 0, 0, 7, 12, 10, 3, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), 1, 0, 0, 0, 7, 12, 10, 0, -1, nullptr, 0, &pv1);
      cr(nullptr, nullptr, 1, 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thq.data(), 1, 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, &pv1);
      cr(nullptr, thp.data(), 1, 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, nullptr);
      cr(nullptr, thp.data(), 1, 0, 0, 0, 7, 12, 10, 0, 1, clb.data(), 4, &pv1);
      cr(ebad.data(), thp.data(), 1, 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, &pv1); }
    // sc_directcif_cumres_resid_w and sc_directcif_cumres_time_w: interest 0 and K + 1, K != 1, xtype 2, xcol out of range, grids < 2, B < 0,
    // multiplier 3, nkeep < 0, NULL theta, NULL outputs, cluster out of range, entry out of range, max_iter 0, bad censoring model, group out of range
    { V Xc(n); for (int i = 0; i < n; ++i) Xc[i] = 0.1 * i;
      V gt(8), gz(12), ob(96), sims(192), var(96), grd(8), sd(4), sp(4), pv(4), spg(1), pvg(1); double sp1 = 0, pv1 = 0; int mt1 = 0, mz1 = 0, mm = 0;
      const int Kw = 1; V thp(static_cast<size_t>(sc_directcif_nparam(1, Kw, af.data(), bs.data(), nullptr)), 0.1); V thq(thp); thq[0] = NAN;
      I g0(thp.size(), 0), g9(thp.size(), 0); g9[0] = 5;
      auto rw = [&](int Kx, int interest, const double* en, const double* thv, int xt, int xcol, int omni, int mgt, int mgz, int B, int mult, int nkeep,
                    const int* clu, int ncl, int cm, int mi, double* outp) {
        ++tried; refused += sc_directcif_cumres_resid_w(n, 1, Kx, interest, en, t.data(), c.data(), Xc.data(), nullptr, nullptr, 0, nullptr, nullptr,
                                                       af.data(), nullptr, bs.data(), nullptr, nullptr, nullptr, cm, 0, nullptr, 0, nullptr, 0, mi, 1e-9, thv,
                                                       clu, ncl, xt, xcol, omni, mgt, mgz, B, mult, 3ULL, nkeep, &mt1, &mz1, gt.data(), gz.data(), ob.data(),
                                                       &sp1, outp, sims.data(), var.data()) != 0;
      };
      rw(Kw, 0, nullptr, thp.data(), 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, K + 1, nullptr, thp.data(), 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(2, 1, nullptr, thp.data(), 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 2, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 0, 1, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 3, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 0, 1, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 0, 7, 1, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 0, 7, 12, -1, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 0, 7, 12, 10, 3, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 0, 7, 12, 10, 0, -1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, nullptr, 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thq.data(), 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, nullptr);
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 0, 7, 12, 10, 0, 1, clb.data(), 4, 0, 100, &pv1);
      rw(Kw, 1, ebad.data(), thp.data(), 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 100, &pv1);
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 2, 100, &pv1);    // censoring model 2
      rw(Kw, 1, nullptr, thp.data(), 0, 0, 0, 7, 12, 10, 0, 1, nullptr, 0, 0, 0, &pv1);      // max_iter 0
      auto tw = [&](int Kx, int interest, const double* en, const double* thv, const int* gr, int G, int mg, int B, int mult, int nkeep, const int* clu, int ncl, double* outp) {
        ++tried; refused += sc_directcif_cumres_time_w(n, 1, Kx, interest, en, t.data(), c.data(), Xc.data(), nullptr, nullptr, 0, nullptr, nullptr,
                                                      af.data(), nullptr, bs.data(), nullptr, nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0, 100, 1e-9, thv,
                                                      clu, ncl, mg, gr, G, B, mult, 3ULL, nkeep, &mm, grd.data(), ob.data(), sd.data(), sp.data(), outp,
                                                      spg.data(), pvg.data(), sims.data(), var.data()) != 0;
      };
      tw(Kw, 0, nullptr, thp.data(), g0.data(), 1, 6, 10, 0, 1, nullptr, 0, pv.data());
      tw(2, 1, nullptr, thp.data(), g0.data(), 1, 6, 10, 0, 1, nullptr, 0, pv.data());
      tw(Kw, 1, nullptr, thp.data(), g0.data(), 1, 1, 10, 0, 1, nullptr, 0, pv.data());
      tw(Kw, 1, nullptr, thp.data(), g0.data(), 1, 6, -1, 0, 1, nullptr, 0, pv.data());
      tw(Kw, 1, nullptr, thp.data(), g0.data(), 1, 6, 10, 3, 1, nullptr, 0, pv.data());
      tw(Kw, 1, nullptr, thp.data(), g0.data(), 1, 6, 10, 0, -1, nullptr, 0, pv.data());
      tw(Kw, 1, nullptr, thp.data(), g9.data(), 1, 6, 10, 0, 1, nullptr, 0, pv.data());     // group code out of range
      tw(Kw, 1, nullptr, thp.data(), nullptr, 1, 6, 10, 0, 1, nullptr, 0, pv.data());       // groups NULL
      tw(Kw, 1, nullptr, nullptr, g0.data(), 1, 6, 10, 0, 1, nullptr, 0, pv.data());
      tw(Kw, 1, nullptr, thq.data(), g0.data(), 1, 6, 10, 0, 1, nullptr, 0, pv.data());
      tw(Kw, 1, nullptr, thp.data(), g0.data(), 1, 6, 10, 0, 1, nullptr, 0, nullptr);
      tw(Kw, 1, nullptr, thp.data(), g0.data(), 1, 6, 10, 0, 1, clb.data(), 4, pv.data());
      tw(Kw, 1, ebad.data(), thp.data(), g0.data(), 1, 6, 10, 0, 1, nullptr, 0, pv.data()); }
    ++tried; refused += sc_constrained_rmtl(0, 0, 0.0, 0, 0, th.data(), vv.data(), 1, 2, 2, X0, 2, tm, o.data(), se.data()) != 0;
  }
  {   // trial layout, changes of arm, hazards that differ by row, draws from curves and measures of a simulation study
    const double inf = INFINITY, nan_ = NAN;
    const int n = 40, K = 2, ldx = 1;
    const int dist[2] = {1, 2}, aft[2] = {0, 0}, np[2] = {1, 1}, xoff[2] = {0, 0}, nk[2] = {0, 0};      // Weibull and Gompertz causes
    const int bad_dist[2] = {99, 2};
    std::vector<double> th = {std::log(0.2), -0.4, std::log(1.2), std::log(0.05), 0.3, 0.1}, X0(n), X1(n), rate(n), time(n), sw(n), tm = {0.0, 1.0, 4.0};
    std::vector<int> cause(n);
    for (int i = 0; i < n; ++i) { X0[i] = i % 2; X1[i] = 1 - i % 2; rate[i] = i % 3 ? 0.2 : 0.0; }
    tm = {0.5, 1.0, 4.0};
    auto bad = [&](int rc) { ++tried; refused += rc != 0; };
    tally(sc_sim_piece(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), 0.0, 3.0, 7, time.data(), cause.data()));
    tally(sc_sim_piece(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), 3.0, inf, 7, time.data(), cause.data()));
    std::vector<double> dF(n * K), sv(n), rm(n);
    tally(sc_sim_piece_truth(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), 0.0, 3.0, dF.data(), sv.data(), rm.data()));
    tally(sc_sim_piece(0, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), 0.0, 3.0, 7, time.data(), cause.data()));
    bad(sc_sim_piece(n, K, ldx, bad_dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), 0.0, 3.0, 7, time.data(), cause.data()));
    bad(sc_sim_piece(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), 3.0, 1.0, 7, time.data(), cause.data()));
    bad(sc_sim_piece(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), 0.0, 3.0, 7, nullptr, cause.data()));
    bad(sc_sim_piece_truth(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), 0.0, inf, dF.data(), sv.data(), rm.data()));
    bad(sc_sim_piece_truth(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), 0.0, 3.0, dF.data(), nullptr, rm.data()));

    tally(sc_sim_switch(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), rate.data(), 7, time.data(), cause.data(), sw.data()));
    tally(sc_sim_switch(0, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), rate.data(), 7, time.data(), cause.data(), sw.data()));
    bad(sc_sim_switch(n, K, ldx, bad_dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), rate.data(), 7, time.data(), cause.data(), sw.data()));
    { std::vector<double> r2 = rate; r2[1] = -1.0; bad(sc_sim_switch(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), r2.data(), 7, time.data(), cause.data(), sw.data())); }
    bad(sc_sim_switch(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), nullptr, rate.data(), 7, time.data(), cause.data(), sw.data()));
    const int m = 3;
    std::vector<double> cif(n * m * K), surv(n * m), rmst(n);
    tally(sc_sim_switch_truth(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), rate.data(), m, tm.data(), 6.0, 5.0, cif.data(), surv.data(), rmst.data()));
    tally(sc_sim_switch_truth(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), rate.data(), m, tm.data(), 6.0, 0.0, cif.data(), surv.data(), rmst.data()));
    bad(sc_sim_switch_truth(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), rate.data(), 0, tm.data(), 6.0, 5.0, cif.data(), surv.data(), rmst.data()));
    bad(sc_sim_switch_truth(n, K, ldx, bad_dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), rate.data(), m, tm.data(), 6.0, 5.0, cif.data(), surv.data(), rmst.data()));
    bad(sc_sim_switch_truth(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), rate.data(), m, tm.data(), 6.0, -1.0, cif.data(), surv.data(), rmst.data()));
    bad(sc_sim_switch_truth(n, K, ldx, dist, aft, np, xoff, nk, nullptr, th.data(), X0.data(), X1.data(), rate.data(), m, tm.data(), 6.0, 5.0, cif.data(), surv.data(), nullptr));

    std::vector<double> acc_cut = {0.0, 2.0, 6.0}, acc_rate = {1.0, 3.0}, entry(n);
    tally(sc_trial_accrual(n, 2, acc_cut.data(), acc_rate.data(), 7, entry.data()));
    tally(sc_trial_accrual(0, 2, acc_cut.data(), acc_rate.data(), 7, entry.data()));
    bad(sc_trial_accrual(n, 0, acc_cut.data(), acc_rate.data(), 7, entry.data()));
    { std::vector<double> c2 = {0.0, 6.0, 2.0}; bad(sc_trial_accrual(n, 2, c2.data(), acc_rate.data(), 7, entry.data())); }
    bad(sc_trial_accrual(n, 2, acc_cut.data(), acc_rate.data(), 7, nullptr));
    std::vector<double> tt(n), to(n), ev = {5.0, 1000.0}, cal = {3.0, 8.0}, when(2);
    std::vector<int> counted(n), status(n), so(n), events(2), enrolled(2), reached(2);
    for (int i = 0; i < n; ++i) { tt[i] = 0.1 + 0.25 * i; counted[i] = i % 3 != 0; status[i] = i % 3; }
    tally(sc_trial_looks(n, entry.data(), tt.data(), counted.data(), 2, ev.data(), 0, nullptr, 10.0, when.data(), events.data(), enrolled.data(), reached.data()));
    tally(sc_trial_looks(n, entry.data(), tt.data(), counted.data(), 0, nullptr, 2, cal.data(), 10.0, when.data(), events.data(), enrolled.data(), reached.data()));
    bad(sc_trial_looks(0, entry.data(), tt.data(), counted.data(), 2, ev.data(), 0, nullptr, 10.0, when.data(), events.data(), enrolled.data(), reached.data()));
    bad(sc_trial_looks(n, entry.data(), tt.data(), counted.data(), 0, nullptr, 0, nullptr, 10.0, when.data(), events.data(), enrolled.data(), reached.data()));
    bad(sc_trial_looks(n, entry.data(), tt.data(), counted.data(), 2, ev.data(), 0, nullptr, 10.0, nullptr, events.data(), enrolled.data(), reached.data()));
    tally(sc_trial_cut(n, entry.data(), tt.data(), status.data(), 3.0, to.data(), so.data()));
    tally(sc_trial_cut(0, entry.data(), tt.data(), status.data(), 3.0, to.data(), so.data()));
    bad(sc_trial_cut(n, entry.data(), tt.data(), status.data(), nan_, to.data(), so.data()));
    bad(sc_trial_cut(n, entry.data(), tt.data(), status.data(), 3.0, nullptr, so.data()));

    const int J = 3;
    std::vector<double> grid = {1.0, 2.0, 5.0}, hz(n * J * K), pc(n * m * K), ps(n * m), pr(n);
    for (std::size_t i = 0; i < hz.size(); ++i) hz[i] = i % 7 ? 0.1 : 0.0;
    tally(sc_sim_pwx(n, J, K, grid.data(), hz.data(), 7, time.data(), cause.data()));
    tally(sc_sim_pwx_truth(n, J, K, grid.data(), hz.data(), m, tm.data(), 4.0, pc.data(), ps.data(), pr.data()));
    tally(sc_sim_pwx(0, J, K, grid.data(), hz.data(), 7, time.data(), cause.data()));
    bad(sc_sim_pwx(n, 0, K, grid.data(), hz.data(), 7, time.data(), cause.data()));
    { std::vector<double> h2 = hz; h2[2] = -0.1; bad(sc_sim_pwx(n, J, K, grid.data(), h2.data(), 7, time.data(), cause.data())); }
    { std::vector<double> g2 = {1.0, 1.0, 5.0}; bad(sc_sim_pwx(n, J, K, g2.data(), hz.data(), 7, time.data(), cause.data())); }
    bad(sc_sim_pwx(n, J, K, grid.data(), hz.data(), 7, nullptr, cause.data()));
    tally(sc_sim_pwx_truth(n, J, K, grid.data(), hz.data(), 0, tm.data(), 4.0, pc.data(), ps.data(), pr.data()));
    { std::vector<double> t2 = {1.0, 99.0, 4.0}; bad(sc_sim_pwx_truth(n, J, K, grid.data(), hz.data(), m, t2.data(), 4.0, pc.data(), ps.data(), pr.data())); }
    bad(sc_sim_pwx_truth(n, J, K, grid.data(), hz.data(), m, tm.data(), 4.0, nullptr, ps.data(), pr.data()));

    std::vector<double> curve(n * m * K);
    for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) for (int k = 0; k < K; ++k) curve[(i * m + j) * K + k] = 0.1 * (j + 1) * (k + 1);
    tally(sc_sim_curves(n, m, K, tm.data(), curve.data(), 0, 7, time.data(), cause.data()));
    tally(sc_sim_curves(n, m, K, tm.data(), curve.data(), 1, 7, time.data(), cause.data()));
    tally(sc_sim_curves(0, m, K, tm.data(), curve.data(), 0, 7, time.data(), cause.data()));
    bad(sc_sim_curves(n, 0, K, tm.data(), curve.data(), 0, 7, time.data(), cause.data()));
    { std::vector<double> c2 = curve; c2[0] = nan_; bad(sc_sim_curves(n, m, K, tm.data(), c2.data(), 0, 7, time.data(), cause.data())); }
    bad(sc_sim_curves(n, m, K, tm.data(), curve.data(), 0, 7, nullptr, cause.data()));

    std::vector<double> est = {0.1, 0.3, nan_, 0.2, 0.25}, se = {0.1, 0.1, 0.1, nan_, 0.2}, lo = {-0.1, 0.1, nan_, 0.0, 0.0}, up = {0.3, 0.5, nan_, 0.4, 0.5},
                        pv = {0.01, 0.2, nan_, 0.04, 0.5}, truth(5, 0.2), out(27);
    std::vector<int> seeds(10);
    tally(sc_sim_performance(5, est.data(), se.data(), lo.data(), up.data(), pv.data(), truth.data(), 0.0, 0.95, 0.05, out.data()));
    tally(sc_sim_performance(1, est.data(), se.data(), lo.data(), up.data(), pv.data(), truth.data(), 0.0, 0.95, 0.05, out.data()));
    tally(sc_sim_performance(0, est.data(), se.data(), lo.data(), up.data(), pv.data(), truth.data(), 0.0, 0.95, 0.05, out.data()));
    bad(sc_sim_performance(5, nullptr, se.data(), lo.data(), up.data(), pv.data(), truth.data(), 0.0, 0.95, 0.05, out.data()));
    bad(sc_sim_performance(5, est.data(), se.data(), lo.data(), up.data(), pv.data(), truth.data(), 0.0, 1.5, 0.05, out.data()));
    bad(sc_sim_performance(5, est.data(), se.data(), lo.data(), up.data(), pv.data(), truth.data(), 0.0, 0.95, 0.05, nullptr));
    tally(sc_sim_seeds(10, 7, seeds.data()));
    tally(sc_sim_seeds(0, 7, seeds.data()));
    bad(sc_sim_seeds(10, 7, nullptr));
    int one = 0;
    tally(sc_seed_stream(7, 0, &one));
    tally(sc_seed_stream(-7, 20000, &one));
    bad(sc_seed_stream(7, -1, &one));
    bad(sc_seed_stream(7, 1, nullptr));
    // ---- sc_fg_path (ADR-033): every penalty, data modifiers, folds, p > n; invalid input ----
    {
      const int n = 50, p = 3, nl = 4, K = 3;
      std::vector<double> t(n), e(n), X(n * p), w(n), o(n), Z(n * 2), lam = {0.2, 0.05, 0.01, 0.0}, lo(nl), be(nl * p), se(nl * p), ll(nl), df(nl),
                          kk(nl), bic(nl), cv(nl), cvse(nl), pw(p), io_(p), fac = {1.0, 0.0, 2.0};
      std::vector<int> st(n), sg(n), gg(n), fold(n), it(nl), co(nl), cx(nl), sel(3);
      int bc = 0, ne = 0;
      for (int i = 0; i < n; ++i) {
        t[i] = 1.0 + (i * 7) % 13 + 0.01 * i; e[i] = 0.1 * (i % 3); st[i] = i % 5 == 0 ? 0 : 1; if (st[i] == 1 && i % 4 == 0) st[i] = 2;
        w[i] = 1.0 + i % 3; o[i] = 0.05 * (i % 4); sg[i] = i % 2; gg[i] = (i / 2) % 2; fold[i] = 1 + i % K;
        X[i * p] = (i % 2); X[i * p + 1] = ((i * 11) % 7) / 7.0; X[i * p + 2] = ((i * 5) % 9) / 9.0 - 0.5; Z[i * 2] = X[i * p]; Z[i * 2 + 1] = X[i * p + 1];
      }
      auto path = [&](int nn, const double* en, const double* ww, const double* oo, const int* ss, const int* g_, int cm, int pc, const double* Zc,
                      int ew, int pen, const double* f, int std_, const double* lin, int nf, const double* X_, double alpha) {
        return sc_fg_path(nn, p, en, t.data(), st.data(), 1, X_, ww, oo, ss, g_, cm, pc, Zc, 0, nullptr, ew, pen, alpha, pen == 5 ? 2.7 : 3.7, f, std_,
                          nl, lin, 0.01, nullptr, 1.0, nf, nf ? fold.data() : nullptr, 100, 1e-8, 1, lo.data(), be.data(), se.data(), ll.data(),
                          df.data(), it.data(), co.data(), kk.data(), cx.data(), bic.data(), cv.data(), cvse.data(), pw.data(), io_.data(),
                          sel.data(), &bc, &ne); };
      for (int pen = 0; pen < 6; ++pen)
        for (int mode = 0; mode < 4; ++mode)
          tally(path(n, nullptr, (mode & 1) ? w.data() : nullptr, (mode & 1) ? o.data() : nullptr, (mode & 2) ? sg.data() : nullptr,
                     (mode & 2) ? gg.data() : nullptr, 0, 0, nullptr, 0, pen, mode == 3 ? fac.data() : nullptr, mode != 1,
                     mode == 2 ? lam.data() : nullptr, mode == 0 ? K : 0, X.data(), 0.5));
      tally(path(n, e.data(), w.data(), o.data(), sg.data(), gg.data(), 0, 0, nullptr, 1, 0, nullptr, 1, nullptr, K, X.data(), 0.5));
      tally(path(n, e.data(), nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 0, 4, nullptr, 1, nullptr, K, X.data(), 0.5));
      tally(path(n, nullptr, nullptr, nullptr, nullptr, nullptr, 1, 2, Z.data(), 0, 3, nullptr, 1, nullptr, 0, X.data(), 0.5));
      tally(path(2, nullptr, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 0, nullptr, 1, nullptr, 0, X.data(), 0.5));
      std::vector<double> Xc = X; for (int i = 0; i < n; ++i) Xc[i * p + 1] = 1.0;
      std::vector<double> Xn_ = X; Xn_[4] = nan_;
      std::vector<double> lbad = {0.1, 0.2, 0.05, 0.01};
      bad(path(n, nullptr, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 0, nullptr, 1, nullptr, 0, Xc.data(), 0.5));
      bad(path(n, nullptr, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 0, nullptr, 1, nullptr, 0, Xn_.data(), 0.5));
      bad(path(n, nullptr, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 9, nullptr, 1, nullptr, 0, X.data(), 0.5));
      bad(path(n, nullptr, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 2, nullptr, 1, nullptr, 0, X.data(), 2.0));
      bad(path(n, nullptr, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 0, nullptr, 1, lbad.data(), 0, X.data(), 0.5));
      bad(path(n, e.data(), nullptr, nullptr, sg.data(), nullptr, 1, 2, Z.data(), 0, 0, nullptr, 1, nullptr, 0, X.data(), 0.5));
      bad(path(0, nullptr, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 0, nullptr, 1, nullptr, 0, X.data(), 0.5));
      bad(path(n, nullptr, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 0, nullptr, 1, nullptr, 1, X.data(), 0.5));
    }
  }
  {  // ---- sc_fg_baseline_influence, sc_cif_grid, sc_cif_project, sc_cif_coherent (ADR-036) ----
    auto tally = [&](int rc) { ++calls; nonzero += rc != 0; };
    auto bad = [&](int rc) { ++tried; refused += rc != 0; };
    const int n = 40, p = 2;
    std::vector<double> t(n), e(n), X(n * p), w(n), o(n), Z(n * 1);
    std::vector<int> st(n), sg(n), gg(n), cl(n);
    for (int i = 0; i < n; ++i) {
      t[i] = 1.0 + (i * 7) % 13 + 0.01 * i; e[i] = 0.1 * (i % 3); st[i] = i % 5 == 0 ? 0 : (i % 3 == 0 ? 2 : 1);
      X[i * p] = (i % 7) - 3.0; X[i * p + 1] = i % 2; w[i] = 0.5 + (i % 3); o[i] = 0.01 * (i % 4); Z[i] = (i % 4) - 1.5;
      sg[i] = (i / 4) % 2; gg[i] = (i / 2) % 2; cl[i] = i % 10;
    }
    std::vector<double> be(p), zr(p), tm(n), H(n), IB(n * p), IH(n * n);
    std::vector<int> str(n);
    int m = 0;
    auto infl = [&](int nn, const double* en, const double* ww, const double* oo, const int* ss, const int* g_, int cm, const double* Zc,
                    const int* c_, int nc, double* out) {
      int rc = sc_fg_baseline_influence(nn, p, en, t.data(), st.data(), 1, X.data(), ww, oo, ss, g_, cm, cm, Zc, 0, nullptr, 0, c_, nc,
                                        100, 1e-10, &m, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 1);
      if (rc) return rc;
      return sc_fg_baseline_influence(nn, p, en, t.data(), st.data(), 1, X.data(), ww, oo, ss, g_, cm, cm, Zc, 0, nullptr, 0, c_, nc,
                                      100, 1e-10, &m, be.data(), zr.data(), out, str.data(), H.data(), IB.data(), IH.data(), cm ? 1 : 3); };
    for (int mode = 0; mode < 4; ++mode) {
      tally(infl(n, mode & 1 ? e.data() : nullptr, mode & 2 ? w.data() : nullptr, mode & 2 ? o.data() : nullptr,
                 mode == 2 ? sg.data() : nullptr, mode == 3 ? gg.data() : nullptr, 0, nullptr, nullptr, 0, tm.data()));
      tally(infl(n, mode & 1 ? e.data() : nullptr, mode & 2 ? w.data() : nullptr, nullptr, nullptr, nullptr, 1, Z.data(), nullptr, 0, tm.data()));
    }
    tally(infl(n, nullptr, nullptr, nullptr, nullptr, nullptr, 0, nullptr, cl.data(), 10, tm.data()));
    bad(infl(0, nullptr, nullptr, nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0, tm.data()));
    bad(infl(n, t.data(), nullptr, nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0, tm.data()));
    bad(infl(n, e.data(), nullptr, nullptr, sg.data(), nullptr, 1, Z.data(), nullptr, 0, tm.data()));
    {  // ---- sc_fg_cif_se ----
      std::vector<double> xn = {0.0, 1.0, -2.0, 0.0, 1.0, 1.0}, at = {5.0, 0.0, 2.0, 30.0}, on = {0.0, 0.1, 0.2}, ff(12), ss(12);
      std::vector<int> sn = {0, 1, 7}, sw = {0, -1, 0};
      auto cse = [&](int nn, const double* en, const double* ww, const int* str_, const int* g_, int cm, int ew, const int* c_, int nc, int n_new,
                     const double* off, const int* s_new, int nt, const double* when) {
        return sc_fg_cif_se(nn, p, en, t.data(), st.data(), 1, X.data(), ww, nullptr, str_, g_, cm, cm, cm ? Z.data() : nullptr, 0, nullptr, ew, c_, nc,
                            100, 1e-10, n_new, xn.data(), off, s_new, nt, when, ff.data(), ss.data(), cm ? 1 : 3); };
      tally(cse(n, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 3, nullptr, nullptr, 4, at.data()));
      tally(cse(n, e.data(), w.data(), sg.data(), gg.data(), 0, 0, cl.data(), 10, 3, on.data(), sn.data(), 4, at.data()));
      tally(cse(n, e.data(), w.data(), sg.data(), gg.data(), 0, 1, nullptr, 0, 3, nullptr, sn.data(), 1, at.data()));
      tally(cse(n, nullptr, w.data(), sg.data(), gg.data(), 1, 0, nullptr, 0, 3, nullptr, sn.data(), 4, at.data()));
      tally(cse(n, e.data(), nullptr, nullptr, nullptr, 1, 0, nullptr, 0, 3, nullptr, nullptr, 4, at.data()));
      tally(cse(n, nullptr, nullptr, nullptr, nullptr, 0, 0, std::vector<int>(n, 0).data(), 1, 3, nullptr, nullptr, 4, at.data()));
      bad(cse(0, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 3, nullptr, nullptr, 4, at.data()));
      bad(cse(n, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 0, nullptr, nullptr, 4, at.data()));
      bad(cse(n, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 3, nullptr, nullptr, 0, at.data()));
      bad(cse(n, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 3, nullptr, sw.data(), 4, at.data()));
      bad(cse(n, nullptr, nullptr, nullptr, nullptr, 0, 0, cl.data(), 3, 3, nullptr, nullptr, 4, at.data()));
      bad(cse(n, e.data(), nullptr, sg.data(), nullptr, 1, 0, nullptr, 0, 3, nullptr, nullptr, 4, at.data()));
      // an offset alone: p = 0
      for (int k = 0; k < 2; ++k)
        tally(sc_fg_cif_se(n, 0, k ? e.data() : nullptr, t.data(), st.data(), 1, X.data(), nullptr, t.data(), nullptr, nullptr, 0, 0, nullptr, 0, nullptr, 0, nullptr,
                           0, 100, 1e-10, 3, nullptr, on.data(), nullptr, 4, at.data(), ff.data(), ss.data(), 1));
      at[2] = -1.0;
      bad(cse(n, nullptr, nullptr, nullptr, nullptr, 0, 0, nullptr, 0, 3, nullptr, nullptr, 4, at.data()));
    }
    // two "causes": the same influence twice
    tally(infl(n, nullptr, nullptr, nullptr, nullptr, nullptr, 0, nullptr, nullptr, 0, tm.data()));
    const int K = 2, nn = 3, nt = 3;
    std::vector<int> mm = {m, m}, pp = {p, p}, strata(2 * m, 0), snew(nn * K, 0);
    std::vector<double> tt, HH, DH, DB, bb, zz, Xn, tms = {0.0, 4.0, 14.0}, onew(nn * K, 0.0);
    for (int k = 0; k < K; ++k) {
      tt.insert(tt.end(), tm.begin(), tm.begin() + m); HH.insert(HH.end(), H.begin(), H.begin() + m);
      DH.insert(DH.end(), IH.begin(), IH.begin() + n * m); DB.insert(DB.end(), IB.begin(), IB.end());
      bb.insert(bb.end(), be.begin(), be.end()); zz.insert(zz.end(), zr.begin(), zr.end());
      for (int i = 0; i < nn * p; ++i) Xn.push_back(i - 2.0);
    }
    const std::size_t R = nn * K * nt;
    std::vector<double> F(R), se(R), G(R), lo(R), hi(R), lv(nn * K), rm(nn), kp(nn);
    auto coh = [&](int KK, int B, const double* off, const int* sn, double tau, double gamma, double level, const double* times) {
      return sc_cif_coherent(KK, n, mm.data(), pp.data(), tt.data(), strata.data(), HH.data(), DH.data(), DB.data(), bb.data(), zz.data(), nn,
                             Xn.data(), off, sn, nt, times, tau, B, 7, gamma, level, F.data(), se.data(), G.data(), lo.data(), hi.data(),
                             lv.data(), rm.data(), kp.data(), B % 2 ? 1 : 3); };
    tally(coh(2, 50, nullptr, nullptr, 14.0, 0.5, 0.95, tms.data()));
    tally(coh(2, 201, nullptr, nullptr, 14.0, 0.5, 0.95, tms.data()));
    tally(coh(2, 0, onew.data(), snew.data(), 20.0, -1.0, 0.95, tms.data()));
    tally(coh(1, 0, nullptr, nullptr, 14.0, -1.0, 0.95, tms.data()));
    bad(coh(2, 1, nullptr, nullptr, 14.0, 0.5, 0.95, tms.data()));
    bad(coh(2, 50, nullptr, nullptr, 2.0, 0.5, 0.95, tms.data()));
    bad(coh(2, 50, nullptr, nullptr, 14.0, 1.5, 0.95, tms.data()));
    bad(coh(2, 50, nullptr, nullptr, 14.0, 0.5, 1.5, tms.data()));
    std::vector<int> empty(nn * K, 5), wrong(nn * K, -1);                  // a stratum without events of the cause; no stratum
    tally(coh(2, 50, nullptr, empty.data(), 14.0, 0.5, 0.95, tms.data()));
    bad(coh(2, 50, nullptr, wrong.data(), 14.0, 0.5, 0.95, tms.data()));
    std::vector<double> grid(20), tin = {1.0, 3.0, 2.0, 30.0}, FF(2 * 3 * 6), g6 = {1, 2, 3, 4, 5, 6}, out(2 * 3 * 2), outG(2 * 3 * 2),
                        l3(6), r3(2), at = {0.5, 6.0};
    int gm = 0;
    tally(sc_cif_grid(4, tin.data(), 6.0, 10, grid.data(), &gm));
    bad(sc_cif_grid(4, tin.data(), -1.0, 10, grid.data(), &gm));
    bad(sc_cif_grid(-1, tin.data(), 6.0, 10, grid.data(), &gm));
    for (int i = 0; i < 2 * 3 * 6; ++i) FF[i] = 0.12 * (1 + i % 6);
    tally(sc_cif_project(2, 3, 6, g6.data(), 6.0, FF.data(), 2, at.data(), out.data(), outG.data(), l3.data(), r3.data()));
    bad(sc_cif_project(2, 3, 6, g6.data(), 4.0, FF.data(), 2, at.data(), out.data(), outG.data(), l3.data(), r3.data()));
    FF[3] = 1.5;
    bad(sc_cif_project(2, 3, 6, g6.data(), 6.0, FF.data(), 2, at.data(), out.data(), outG.data(), l3.data(), r3.data()));
    bad(sc_cif_project(0, 3, 6, g6.data(), 6.0, FF.data(), 2, at.data(), out.data(), outG.data(), l3.data(), r3.data()));
  }
  {  // ---- R9: sc_dstat, sc_roc_at, sc_lpb_calibrate, sc_lpb_bounds, sc_rf_tree_table, sc_rf_tree_distance, sc_rf_representative ----
    auto tally = [&](int rc) { ++calls; nonzero += rc != 0; };
    auto bad = [&](int rc) { ++tried; refused += rc != 0; };
    const int n = 30;
    std::vector<double> t(n), pi(n), o(9);
    std::vector<int> st(n);
    for (int i = 0; i < n; ++i) { t[i] = 1.0 + (i * 7) % 11 + 0.01 * i; pi[i] = (i * 5) % 9 - 4.0; st[i] = i % 3 != 0; }
    tally(sc_dstat(n, t.data(), st.data(), pi.data(), 0, 0.95, o.data()));
    tally(sc_dstat(n, t.data(), st.data(), pi.data(), 1, 0.9, o.data()));
    bad(sc_dstat(2, t.data(), st.data(), pi.data(), 1, 0.95, o.data()));
    bad(sc_dstat(n, t.data(), st.data(), pi.data(), 2, 0.95, o.data()));
    bad(sc_dstat(n, t.data(), st.data(), pi.data(), 1, 1.5, o.data()));
    bad(sc_dstat(n, t.data(), st.data(), nullptr, 1, 0.95, o.data()));
    pi[3] = std::nan("");
    bad(sc_dstat(n, t.data(), st.data(), pi.data(), 1, 0.95, o.data()));
    pi[3] = 1.0;
    std::vector<int> st2(n, 0);
    bad(sc_dstat(n, t.data(), st2.data(), pi.data(), 1, 0.95, o.data()));
    std::vector<double> thr = {1e300, 0.8, 0.5, 0.2}, se = {0, .3, .7, 1}, sp = {1, .9, .6, 0}, pp = {0.5, .8, .6, .4}, np = {.5, .6, .7, .3},
                        q = {0.8, 0.6, 0.1}, ro(12);
    tally(sc_roc_at(4, thr.data(), se.data(), sp.data(), pp.data(), np.data(), 3, q.data(), ro.data()));
    bad(sc_roc_at(0, thr.data(), se.data(), sp.data(), pp.data(), np.data(), 3, q.data(), ro.data()));
    q[1] = std::nan("");
    bad(sc_roc_at(4, thr.data(), se.data(), sp.data(), pp.data(), np.data(), 3, q.data(), ro.data()));
    // lower predictive bounds
    const int g = 6, nb = 5, nl = 12;
    std::vector<double> grid = {0, 1, 2, 3, 4, 5}, be = {0, 0.1, 0.2, 0.3, 0.4}, tl(nl), F(nl * g), S(nl * g), G(nl * g), w(nb), u(nb), c(nb),
                        L(nl * nb);
    std::vector<int> sl(nl), best(3);
    for (int i = 0; i < nl; ++i) {
      tl[i] = 0.5 + (i * 3) % 6; sl[i] = i % 3;
      for (int k = 0; k < g; ++k) { F[i * g + k] = 0.08 * k; S[i * g + k] = 1.0 - 0.12 * k; G[i * g + k] = std::exp(-0.1 * k); }
    }
    auto lp = [&](double al, const double* gr, const int* ss, const double* GG, const double* H = nullptr) {
      return sc_lpb_calibrate(nl, g, gr, tl.data(), ss, F.data(), H, S.data(), GG, nb, be.data(), al, 2, w.data(), u.data(), c.data(), best.data());
    };
    tally(lp(0.1, grid.data(), sl.data(), G.data()));
    std::vector<double> H = F;
    for (double& v : H) v *= 0.7;
    tally(lp(0.1, grid.data(), sl.data(), G.data(), H.data()));
    H[5] = 1.2;
    bad(lp(0.1, grid.data(), sl.data(), G.data(), H.data()));
    H[5] = std::nan("");
    bad(lp(0.1, grid.data(), sl.data(), G.data(), H.data()));
    tally(sc_lpb_bounds(nl, g, grid.data(), F.data(), nb, be.data(), L.data()));
    bad(lp(0.0, grid.data(), sl.data(), G.data()));
    bad(lp(1.0, grid.data(), sl.data(), G.data()));
    std::vector<double> gr2 = grid; gr2[0] = 0.5;
    bad(lp(0.1, gr2.data(), sl.data(), G.data()));
    std::vector<int> s3 = sl; s3[2] = 3;
    bad(lp(0.1, grid.data(), s3.data(), G.data()));
    std::vector<double> G0 = G; G0[7] = 0.0;
    bad(lp(0.1, grid.data(), sl.data(), G0.data()));
    G0 = G; G0[4] = std::nan("");
    bad(lp(0.1, grid.data(), sl.data(), G0.data()));
    bad(sc_lpb_bounds(0, g, grid.data(), F.data(), nb, be.data(), L.data()));
    // trees: two trees of five nodes (root and one daughter split)
    int start[3] = {0, 5, 10}, var[10] = {0, 1, -1, -1, -1, 1, 0, -1, -1, -1}, lf[10] = {1, 3, -1, -1, -1, 1, 3, -1, -1, -1},
        rt[10] = {2, 4, -1, -1, -1, 2, 4, -1, -1, -1}, cs[10], cn[10] = {0}, ls[10], cv[1] = {0}, lb[1] = {0};
    for (int k = 0; k < 10; ++k) { cs[k] = -1; ls[k] = -1; }
    double cut[10] = {0.5, 0.5, 0, 0, 0, 0.5, 0.5, 0, 0, 0}, ms[10], gn[10] = {0}, cval[1] = {0};
    for (int k = 0; k < 10; ++k) ms[k] = 0.5;
    int leaf[8] = {2, 2, 3, 2, 3, 3, 4, 4}, stt[4] = {1, 0, 2, 1}, par[5], dep[5];
    double rows[5], ea[5], ec[5], dist[4], mn[2], pred[2 * 4 * 2];
    for (int k = 0; k < 16; ++k) pred[k] = 0.1 * (k % 5);
    pred[3] = std::nan("");
    int bi = 0;
    tally(sc_rf_tree_table(2, start, var, lf, rt, cs, cn, ls, cv, cut, ms, gn, cval, lb, 0, 4, leaf, nullptr, stt, 1, par, dep, rows, ea, ec));
    bad(sc_rf_tree_table(2, start, var, lf, rt, cs, cn, ls, cv, cut, ms, gn, cval, lb, 2, 4, leaf, nullptr, stt, 1, par, dep, rows, ea, ec));
    int badleaf[8] = {2, 2, 3, 2, 3, 3, 9, 4};
    bad(sc_rf_tree_table(2, start, var, lf, rt, cs, cn, ls, cv, cut, ms, gn, cval, lb, 0, 4, badleaf, nullptr, stt, 1, par, dep, rows, ea, ec));
    for (int type = 0; type <= 4; ++type)
      tally(sc_rf_tree_distance(2, start, var, lf, rt, cs, cn, ls, cv, cut, ms, gn, cval, lb, type, 2, 4, leaf, 4, 2, pred, 1, dist));
    bad(sc_rf_tree_distance(2, start, var, lf, rt, cs, cn, ls, cv, cut, ms, gn, cval, lb, 5, 2, 4, leaf, 4, 2, pred, 1, dist));
    bad(sc_rf_tree_distance(2, start, var, lf, rt, cs, cn, ls, cv, cut, ms, gn, cval, lb, 1, 2, 4, nullptr, 4, 2, pred, 1, dist));
    bad(sc_rf_tree_distance(2, start, var, lf, rt, cs, cn, ls, cv, cut, ms, gn, cval, lb, 2, 2, 4, leaf, 4, 2, nullptr, 1, dist));
    bad(sc_rf_tree_distance(2, start, var, lf, rt, cs, cn, ls, cv, cut, ms, gn, cval, lb, 0, 1, 4, leaf, 4, 2, pred, 1, dist));
    tally(sc_rf_representative(2, dist, mn, &bi));
    bad(sc_rf_representative(1, dist, mn, &bi));
  }
  {  // random forests (memcheck_forest.hpp)
    rfcheck::Tally T;
    rfcheck::run(T);
    std::printf("forest calls %d, failed %d, invalid inputs refused %d of %d\n", T.calls, T.failed, T.refused, T.tried);
    calls += T.calls; nonzero += T.failed + T.refused; tried += T.tried; refused += T.refused;
  }
  std::printf("calls %d (rc != 0: %d), invalid inputs refused %d of %d\n", calls, nonzero, refused, tried);
  return refused == tried ? 0 : 1;
}
