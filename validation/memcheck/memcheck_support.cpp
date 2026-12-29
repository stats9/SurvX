// Memory and undefined-behaviour checks of the summary entry points of the core
// (src/capi_support.cpp): distributions, quantiles, intervals, frailty, adjusted risks, Turnbull
// summaries, prediction measures, the test of proportional hazards and time-varying effects, on
// random data with ties, empty groups and invalid input. Build as memcheck_capi.cpp (see README).
#include "survcore/survcore.h"
#include <cmath>
#include <cstdio>
#include <random>
#include <algorithm>
#include <vector>

using V = std::vector<double>;
using I = std::vector<int>;
static std::mt19937_64 rng(5);
static double U() { return std::uniform_real_distribution<double>(0, 1)(rng); }
static double N() { return std::normal_distribution<double>(0, 1)(rng); }
static int calls = 0, nonzero = 0;
static void tally(int rc) { ++calls; nonzero += rc != 0; }

#ifndef REPS
#define REPS 40
#endif

int main() {
  for (int rep = 0; rep < REPS; ++rep) {
    const int n = 5 + (rep * 29) % 220, p = 1 + rep % 3, K = 2 + rep % 2;
    V time(n), entry(n), X(static_cast<size_t>(n) * p), w(n), risk(static_cast<size_t>(n) * 4);
    I status(n), cause(n), g(n), strata(n), cl(n);
    for (int i = 0; i < n; ++i) {
      time[i] = std::round((-std::log(U()) * 3 + 0.05) * 10) / 10 + 0.1;
      entry[i] = U() < 0.3 ? time[i] * U() : 0.0;
      for (int j = 0; j < p; ++j) X[static_cast<size_t>(i) * p + j] = N();
      w[i] = 0.3 + 2 * U(); cause[i] = static_cast<int>(U() * (K + 1)); status[i] = cause[i] > 0;
      g[i] = i % 3; strata[i] = i % 2; cl[i] = i / 4;
      for (int j = 0; j < 4; ++j) risk[static_cast<size_t>(i) * 4 + j] = U();
    }
    status[0] = 1; cause[0] = 1;
    // distributions, quantiles, intervals, steps
    (void)sc_qnorm(U()); (void)sc_pnorm(N()); (void)sc_pchisq_upper(3 * U(), 1 + rep % 5); (void)sc_qgamma(U(), 0.01 + 5 * U(), 1 + U());
    { V pr = {0, 0.1, 0.5, 0.9, 1, 1.5}, out(6); tally(sc_quantile(n, time.data(), 6, pr.data(), 7, out.data())); tally(sc_quantile(n, time.data(), 6, pr.data(), 1, out.data())); tally(sc_quantile(0, nullptr, 6, pr.data(), 7, out.data())); }
    { V F(n), se(n, 0.05), lo(n), hi(n); for (int i = 0; i < n; ++i) F[i] = U(); F[0] = 0; F[n - 1] = 1; tally(sc_cif_interval(n, F.data(), se.data(), 1.96, lo.data(), hi.data())); }
    { V t = {0, 1, 1, 2}, v = {0.1, 0.2, 0.3, 0.4}, s = {-1, 0.5, 1, 3, NAN}, out(5); tally(sc_step_at(4, t.data(), v.data(), 5, s.data(), 0, out.data())); }
    { V et(n), d(n), Y(n); int m = 0; tally(sc_event_counts(n, time.data(), cause.data(), 1, entry.data(), et.data(), d.data(), Y.data(), &m));
      V H(m), se(m), lo(m), hi(m); if (m) tally(sc_na_table(m, d.data(), Y.data(), 1.96, H.data(), se.data(), lo.data(), hi.data()));
      V S(m, 0.5), kl(m), ku(m); if (m) tally(sc_km_limits(m, S.data(), se.data(), 1.96, kl.data(), ku.data()));
      double md; if (m) tally(sc_first_below(m, et.data(), S.data(), 0.5, &md)); }
    // frailty
    { const int C = (n + 3) / 4; V sh(C, 2.0), rt(C, 1.5), sz(C), ev(C), mn(C), lo(C), hi(C);
      tally(sc_frailty_clusters(n, status.data(), nullptr, cl.data(), C, sh.data(), rt.data(), rep % 4 == 0, 0.95, sz.data(), ev.data(), mn.data(), lo.data(), hi.data()));
      { V w(n); for (int i = 0; i < n; ++i) w[i] = 3 * U();
        tally(sc_frailty_clusters(n, status.data(), w.data(), cl.data(), C, sh.data(), rt.data(), 0, 0.95, sz.data(), ev.data(), mn.data(), lo.data(), hi.data())); }
      double st, pv; tally(sc_frailty_lrt(-10, -11, 0, &st, &pv));
      V bt(n), bh(n, 0.01), beta(p, 0.1), tt = {0.5, 2, 9}, out(static_cast<size_t>(n) * 3), S(out.size());
      for (int i = 0; i < n; ++i) bt[i] = time[i];
      tally(sc_breslow_cumhaz(n, bt.data(), bh.data(), n, p, X.data(), nullptr, beta.data(), 3, tt.data(), out.data()));
      { V off(n, 0.2); tally(sc_breslow_cumhaz(n, bt.data(), bh.data(), n, p, X.data(), off.data(), beta.data(), 3, tt.data(), out.data())); }
      V shr(n, 2.0), rtr(n, 1.0);
      for (int mode = 0; mode < 3; ++mode) tally(sc_frailty_survival(n, 3, out.data(), 0.5, mode, shr.data(), rtr.data(), S.data())); }
    // adjusted risks
    if (n >= 12) {
      const int q = p + 1; V Xi(static_cast<size_t>(n) * q);
      for (int i = 0; i < n; ++i) { Xi[static_cast<size_t>(i) * q] = 1; for (int j = 0; j < p; ++j) Xi[static_cast<size_t>(i) * q + j + 1] = X[static_cast<size_t>(i) * p + j]; }
      I a(n); for (int i = 0; i < n; ++i) a[i] = i % K;
      V P(static_cast<size_t>(n) * K), wt(n); int it;
      tally(sc_mlogit(n, q, Xi.data(), a.data(), K, P.data(), &it, nullptr));
      V cwx(n, 1.0); for (int i = 0; i < n; ++i) cwx[i] = 1.0 + i % 3;
      { V Pw(static_cast<size_t>(n) * K), ww(n); tally(sc_mlogit(n, q, Xi.data(), a.data(), K, Pw.data(), &it, cwx.data())); tally(sc_ipw_weights(n, K, Pw.data(), a.data(), 0.0, ww.data(), cwx.data()));
        V b2(static_cast<size_t>(K - 1) * p), a2(b2.size()), z2(K), e2(K), m2(K), n2(K), x2(K); tally(sc_balance(n, p, X.data(), a.data(), K, ww.data(), Pw.data(), b2.data(), a2.data(), z2.data(), e2.data(), m2.data(), n2.data(), x2.data(), cwx.data()));
        }
      tally(sc_ipw_weights(n, K, P.data(), a.data(), rep % 2 ? 0.05 : 0.0, wt.data(), nullptr));
      V bef(static_cast<size_t>(K - 1) * p), aft(bef.size()), sz(K), ess(K), mw(K), pmn(K), pmx(K);
      tally(sc_balance(n, p, X.data(), a.data(), K, wt.data(), P.data(), bef.data(), aft.data(), sz.data(), ess.data(), mw.data(), pmn.data(), pmx.data(), nullptr));
      V tt = {0.5, 1, 3, 20}, out(4);
      tally(sc_weighted_cif(n, time.data(), cause.data(), entry.data(), wt.data(), 1, 4, tt.data(), out.data()));
      tally(sc_weighted_cif(n, time.data(), cause.data(), nullptr, wt.data(), 2, 4, tt.data(), out.data()));
      // target populations of the treatment weights
      { V h(n), w2(n), ps(static_cast<size_t>(K) * 4), se(ps.size()), ds(static_cast<size_t>(K - 1) * 4), ls(ds.size()), cnt(static_cast<size_t>(K) * 5); I cid(n);
        for (int i = 0; i < n; ++i) cid[i] = i / 3;
        for (int g = 0; g < 4; ++g) {
          tally(sc_balancing_weights(n, K, P.data(), a.data(), g, K - 1, g < 2 && rep % 2 ? 0.05 : 0.0, w2.data(), h.data(), rep % 3 ? cwx.data() : nullptr));
          tally(sc_balanced_cif(n, q, K, rep % 4 ? Xi.data() : nullptr, P.data(), a.data(), time.data(), cause.data(), rep % 2 ? entry.data() : nullptr, 1, g, K - 1, w2.data(),
                                rep % 3 ? cwx.data() : nullptr, rep % 5 ? nullptr : cid.data(), 4, tt.data(), ps.data(), se.data(), ds.data(), ls.data())); }
        tally(sc_group_histogram(n, wt.data(), a.data(), K, cwx.data(), 0, 2, 5, cnt.data())); tally(sc_group_histogram(n, wt.data(), a.data(), K, nullptr, 0, 2, 5, cnt.data()));
      }
      V dr(static_cast<size_t>(30) * 4), sd(4), lo(4), hi(4); for (auto& v : dr) v = N(); dr[5] = NAN; dr[9] = INFINITY;
      tally(sc_boot_summary(30, 4, dr.data(), 0, 0.95, sd.data(), lo.data(), hi.data()));
      tally(sc_boot_summary(30, 4, dr.data(), 1, 0.95, sd.data(), lo.data(), hi.data()));
      I rs(static_cast<size_t>(7) * n), fo(n); tally(sc_resample(rep, n, 7, rs.data())); tally(sc_stratified_folds(n, status.data(), 5, rep, fo.data()));
    }
    // Turnbull
    {
      V L(n), R(n);
      for (int i = 0; i < n; ++i) { L[i] = status[i] ? 0.6 * time[i] : time[i]; R[i] = status[i] ? time[i] : INFINITY; if (i % 7 == 0) L[i] = R[i] = time[i]; if (i % 11 == 1) L[i] = 0; }
      V lo(n), hi(n), mass(n), dd(2); I a(n), b(n), ii(2); int J = 0;
      if (sc_turnbull(n, L.data(), R.data(), nullptr, 5000, 1e-8, &J, lo.data(), hi.data(), mass.data(), a.data(), b.data(), dd.data(), ii.data()) == 0) {
        V t = {0, 0.5, 1, 2, 5, 50}, e(6), l6(6), u6(6);
        tally(sc_tb_surv(J, lo.data(), hi.data(), mass.data(), 6, t.data(), rep % 2, e.data(), l6.data(), u6.data()));
        V st(2 * (2 * J + 1)), ss(st.size()); int m = 0;
        tally(sc_tb_steps(J, lo.data(), hi.data(), mass.data(), st.data(), ss.data(), &m));
        double qv; tally(sc_tb_quantile(m, st.data(), ss.data(), 0.5, &qv));
        if (n >= 6) { const int G = 2 + rep % 2; I gg(n); for (int i = 0; i < n; ++i) gg[i] = i % G; double s1, p1; int df; V sz(G), Uv(G), sdv(G);
          tally(sc_tb_test(n, L.data(), R.data(), gg.data(), G, 5000, 1e-8, &s1, &df, &p1, sz.data(), Uv.data(), sdv.data())); }
        V grid = {0, 0.5, 1, 2, 4, 8}, bo(static_cast<size_t>(12) * 6);
        tally(sc_tb_bootstrap(n, L.data(), R.data(), 6, grid.data(), 12, rep, 2000, 1e-8, bo.data()));
        V tq = {0.7, 1, 9, -1}, lq(4), uq(4); tally(sc_grid_boot_limits(6, grid.data(), 12, bo.data(), 4, tq.data(), 0.9, 10, lq.data(), uq.data()));
        V cl6(6), cu6(6); tally(sc_column_limits(12, 6, bo.data(), 0.9, 10, cl6.data(), cu6.data()));
        double ml, mu; tally(sc_tb_median_limits(6, grid.data(), 12, bo.data(), 0.9, &ml, &mu));
        V go = {0.2, 3, 10}, ao(static_cast<size_t>(12) * 3); tally(sc_approx_rows(12, 6, grid.data(), bo.data(), 3, go.data(), ao.data()));
      }
    }
    // prediction measures and ranking
    { V tt = {1, 2, 3, 4}, b(4), b0(4), ip(4), au(4), ca(4); tally(sc_measures(n, time.data(), cause.data(), 1, 4, tt.data(), risk.data(), 10, b.data(), b0.data(), ip.data(), au.data(), ca.data()));
      double ib; tally(sc_integrate_grid(4, tt.data(), b.data(), &ib));
      V np(4); tally(sc_np_curve(n, time.data(), cause.data(), 1, 4, tt.data(), np.data())); tally(sc_np_curve(n, time.data(), status.data(), 1, 4, tt.data(), np.data()));
      V loss = {0.2, NAN, 0.19, 0.21}, fl(16); for (auto& v : fl) v = 0.2 + 0.01 * N(); I rk(4), eq(4); V df(4), se(4);
      tally(sc_rank_one_se(4, 4, loss.data(), fl.data(), rk.data(), df.data(), se.data(), eq.data())); }
    // proportional hazards
    if (n >= 10) {
      V beta(p, 0.1), vc(static_cast<size_t>(p) * p, 0.0); for (int j = 0; j < p; ++j) vc[static_cast<size_t>(j) * p + j] = 0.01;
      I term(p); for (int j = 0; j < p; ++j) term[j] = j % 2;
      const int nterm = p > 1 ? 2 : 1;
      V cc(p), pc(p), ct(nterm), dt(nterm), pt(nterm), et(n), gg(n), sc(static_cast<size_t>(n) * p); double cg, pg; int nd; I rows(n);
      for (int tr = 0; tr < 5; ++tr)
        tally(sc_ph_test(n, p, time.data(), status.data(), X.data(), beta.data(), vc.data(), rep % 2 ? w.data() : nullptr, rep % 5 ? nullptr : w.data(), rep % 3 ? nullptr : entry.data(),
                         rep % 4 ? nullptr : strata.data(), rep % 2, tr, term.data(), nterm, cc.data(), pc.data(), ct.data(), dt.data(), pt.data(), &cg, &pg, &nd,
                         rows.data(), et.data(), gg.data(), sc.data()));
      V pv = {0.01, NAN, 0.2, 0.03}, po(4); tally(sc_p_adjust_holm(4, pv.data(), po.data()));
    }
    // time-varying effects
    {
      V et; for (int i = 0; i < n; ++i) if (status[i]) et.push_back(time[i]);
      std::sort(et.begin(), et.end()); et.erase(std::unique(et.begin(), et.end()), et.end());
      double sz; tally(sc_te_split_size(n, entry.data(), time.data(), static_cast<int>(et.size()), et.data(), &sz));
      const int cap = static_cast<int>(sz); I idx(cap), st(cap); V s0(cap), s1(cap); int nr;
      tally(sc_te_split(n, entry.data(), time.data(), status.data(), static_cast<int>(et.size()), et.data(), cap, idx.data(), s0.data(), s1.data(), st.data(), &nr));
      V tt = {0.01, 0.5, 1, 3, 30}, kn = {0.2, 0.9}, br = {1.0, 2.5}, B(5 * 3);
      for (int form = 1; form <= 4; ++form)
        tally(sc_te_basis(form, 5, tt.data(), 0.1, 1.0, form == 3 ? 2 : 0, br.data(), form == 4 ? 2 : 0, kn.data(), -2.0, 2.0, B.data()));
      V b = {0.3, -0.2, 0.1, 0.05}, Vc(16, 0.0); for (int j = 0; j < 4; ++j) Vc[j * 4 + j] = 0.01; I ix = {0, 2, 3};
      V e(5), s(5), h(5), l(5), u(5), pp(5); tally(sc_te_effect(5, 2, B.data(), 4, b.data(), Vc.data(), ix.data(), 1.96, e.data(), s.data(), h.data(), l.data(), u.data(), pp.data()));
      V xs = {-3.0, -2.0, 0.1, 0.9, 2.0, 3.5, std::nan("")}, ns(xs.size() * 4);
      V bk2 = {0.0, 0.0}, nkn(3), cp(static_cast<size_t>(6) * 5);
      tally(sc_ns_knots(static_cast<int>(xs.size()), xs.data(), 3, 0, bk2.data(), nkn.data()));
      bk2 = {2.0, -2.0};
      tally(sc_ns_knots(static_cast<int>(xs.size()), xs.data(), 2, 1, bk2.data(), nkn.data()));
      for (int lv = 2; lv <= 6; ++lv) tally(sc_contr_poly(lv, cp.data()));
      for (int icpt = 0; icpt <= 1; ++icpt) {
        tally(sc_ns_basis(static_cast<int>(xs.size()), xs.data(), 2, kn.data(), -2.0, 2.0, icpt, ns.data()));
        tally(sc_ns_basis(static_cast<int>(xs.size()), xs.data(), 0, nullptr, -2.0, 2.0, icpt, ns.data()));
      }
      V tj = {0.5, 1, 2}, dH(static_cast<size_t>(3) * 4 * 3, 0.02), out(4 * 5);
      for (int mode = 0; mode < 3; ++mode) tally(sc_cum_predict(mode, 4, 3, tj.data(), mode == 2 ? 3 : 1, dH.data(), 1, rep % 2, 5, tt.data(), out.data(), nullptr));
      { std::vector<int> cap(4); std::vector<double> big(dH.size(), 3.0); tally(sc_cum_predict(2, 4, 3, tj.data(), 3, big.data(), 1, rep % 2, 5, tt.data(), out.data(), cap.data())); }
    }
  }
  // data expansions, timefix, sandwich
  for (int rep = 0; rep < REPS; ++rep) {
    const int n = 1 + (rep * 13) % 90;
    V time(n), entry(n), Sc(static_cast<size_t>(n) * 2), Vv = {0.2, 0.01, 0.01, 0.3}, out(4); I status(n), cl(n);
    for (int i = 0; i < n; ++i) { time[i] = std::round((-std::log(U()) * 3 + 0.1) * 10) / 10 + 0.1; entry[i] = U() < 0.4 ? std::round(time[i] * U() * 10) / 10 : 0.0;
      if (entry[i] >= time[i]) entry[i] = 0; status[i] = static_cast<int>(U() * 4); cl[i] = i % 5; Sc[2 * i] = N(); Sc[2 * i + 1] = N(); }
    for (int cause = 1; cause <= 2; ++cause) {
      int nr = 0; tally(sc_fg_expand(n, time.data(), status.data(), rep % 2 ? entry.data() : nullptr, cause, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nr));
      if (nr) { I id(nr), st(nr); V a(nr), b(nr), w(nr); tally(sc_fg_expand(n, time.data(), status.data(), rep % 2 ? entry.data() : nullptr, cause, nr, id.data(), a.data(), b.data(), st.data(), w.data(), &nr)); }
      for (int pt = 0; pt <= 2; pt += 2) {                       // covariate-dependent censoring (and entry) models, plan R8
        const bool en = pt > 0; int nrc = 0;
        tally(sc_fg_expand_ext(n, time.data(), status.data(), en ? entry.data() : nullptr, cause, nullptr, nullptr, 1, 0, nullptr, 2, Sc.data(), pt, en ? Sc.data() : nullptr, 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nrc));
        if (nrc) { I id(nrc), st(nrc); V a(nrc), b(nrc), w(nrc); tally(sc_fg_expand_ext(n, time.data(), status.data(), en ? entry.data() : nullptr, cause, nullptr, nullptr, 1, 0, nullptr, 2, Sc.data(), pt, en ? Sc.data() : nullptr, 50, 1e-10, nrc, id.data(), a.data(), b.data(), st.data(), w.data(), &nrc)); }
      }
      for (int pt = 0; pt <= 2; pt += 2) {                       // time-varying design with the weights of the Cox models (sc_fg_tv_var)
        std::vector<int> srcv = {0, 1, 1}; V multv(3 * 6, 1.0), thv = {0.3, -0.2, 0.1}, Vi = {1, 0, 0, 0, 1, 0, 0, 0, 1}, var9(9), inf(static_cast<size_t>(n) * 3);
        int mm = 0; V tj; for (int i = 0; i < n; ++i) if (status[i] == cause) tj.push_back(time[i]);
        std::sort(tj.begin(), tj.end()); tj.erase(std::unique(tj.begin(), tj.end()), tj.end()); mm = static_cast<int>(tj.size());
        if (mm >= 1) { multv.assign(static_cast<size_t>(3) * mm, 1.0); for (int j = 0; j < mm; ++j) multv[2 * mm + j] = std::log(1.0 + tj[j]);
          tally(sc_fg_tv_var(n, 2, Sc.data(), time.data(), status.data(), pt > 0 ? entry.data() : nullptr, cause, nullptr, nullptr, 2, Sc.data(), pt, pt > 0 ? Sc.data() : nullptr, 3, srcv.data(), mm, tj.data(), multv.data(), thv.data(), Vi.data(), nullptr, 0, 50, 1e-10, var9.data(), inf.data())); }
      }
    }
    for (int kind = 0; kind <= 1; ++kind) {                       // weights, censoring groups and both entry weights
      V vw(n); I grp(n); for (int i = 0; i < n; ++i) { vw[i] = i % 7 == 0 ? 0.0 : 0.5 + (i % 3); grp[i] = i % 3; }
      for (int cause = 1; cause <= 2; ++cause) for (int mode = 0; mode < 4; ++mode) {
        const double* ww = (mode & 1) ? vw.data() : nullptr; const int* gg = (mode & 2) ? grp.data() : nullptr;
        int nr = 0; tally(sc_fg_expand_ext(n, time.data(), status.data(), rep % 2 ? entry.data() : nullptr, cause, ww, gg, 3, kind, nullptr, 0, nullptr, 0, nullptr, 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nr));
        if (nr) { I id(nr), st(nr); V a(nr), b(nr), w(nr); tally(sc_fg_expand_ext(n, time.data(), status.data(), rep % 2 ? entry.data() : nullptr, cause, ww, gg, 3, kind, nullptr, 0, nullptr, 0, nullptr, 50, 1e-10, nr, id.data(), a.data(), b.data(), st.data(), w.data(), &nr)); }
      }
    }
    V tv = time; tv.insert(tv.end(), entry.begin(), entry.end()); tv.push_back(INFINITY); tv.push_back(NAN); int ch;
    for (size_t i = 0; i + 1 < tv.size(); i += 3) tv[i + 1] = tv[i] + 1e-12;
    tally(sc_timefix(static_cast<int>(tv.size()), tv.data(), 1.5e-8, &ch));
    tally(sc_sandwich(n, 2, Sc.data(), cl.data(), 5, Vv.data(), out.data())); tally(sc_sandwich(n, 2, Sc.data(), nullptr, 0, Vv.data(), out.data()));
  }
  // smoother, covariance, elementwise formulas, and draws from an installed index source
  for (int rep = 0; rep < REPS; ++rep) {
    const int n = 3 + (rep * 17) % 120, df = 1 + rep % 5;
    V x(n), y(n), g = {0.0, 0.5, 1.0, 2.0, 2.5}, f(5), lo(5), hi(5);
    for (int i = 0; i < n; ++i) { x[i] = rep % 7 == 0 ? std::floor(3 * U()) : 3 * U(); y[i] = N(); }
    tally(sc_ns_smooth(n, x.data(), y.data(), df, 5, g.data(), 1.96, f.data(), lo.data(), hi.data()) == -4 ? 0 : sc_ns_smooth(n, x.data(), y.data(), df, 5, g.data(), 1.96, f.data(), lo.data(), hi.data()));
    V draws(static_cast<size_t>(n) * 3), cv(9); int nok;
    for (auto& v : draws) v = U() < 0.1 ? NAN : N();
    tally(sc_cov_complete(n, 3, draws.data(), cv.data(), &nok));
    V Xs(static_cast<size_t>(n) * 2), b = {0.3, -0.2}, H = {0, 0.1, 1, 50}, out(static_cast<size_t>(n) * 4);
    for (auto& v : Xs) v = N();
    tally(sc_subdist_cif(n, 2, Xs.data(), nullptr, b.data(), 4, H.data(), out.data()));
    { V lp = {700, -3, 1e5, NAN, 650, 2, 1e6, 0}; tally(sc_limit_predictors(2, 4, lp.data())); tally(lp[0] == 600 && lp[4] == 550 && lp[2] < -8e5 && lp[6] == 600 && lp[1] == -3 ? 0 : -1);
      tally(sc_limit_predictors(0, 4, lp.data()) == -1 && sc_limit_predictors(2, 4, nullptr) == -1 ? 0 : -1); }
    { V far(Xs), oX(Xs.size()), oN(Xs.size()), B = {0.3, -0.2, 1.0, 0.0}; int sh = -1; if (rep % 2) for (auto& v : far) v += 1e6;
      tally(sc_center_covariates(n, 2, far.data(), 2, B.data(), n, Xs.data(), oX.data(), oN.data(), &sh)); tally(sh == rep % 2 ? 0 : -1);
      tally(sc_center_covariates(n, 2, far.data(), 1, B.data(), 0, nullptr, oX.data(), nullptr, &sh)); tally(sc_center_covariates(n, 0, nullptr, 1, nullptr, 0, nullptr, nullptr, nullptr, &sh));
      tally(sc_center_covariates(0, 2, far.data(), 1, B.data(), 0, nullptr, oX.data(), nullptr, &sh) == -1 && sc_center_covariates(n, 2, nullptr, 1, B.data(), 0, nullptr, oX.data(), nullptr, &sh) == -1 ? 0 : -1); }
    V e(n), se(n), l(n), u(n); for (int i = 0; i < n; ++i) { e[i] = N(); se[i] = i % 9 == 0 ? NAN : U(); }
    tally(sc_log_limits(n, e.data(), se.data(), 1.64, l.data(), u.data()));
    sc_set_index_source([](double m) { return std::floor(U() * m); });
    I rs(static_cast<size_t>(n) * 3), fo(n), st(n); for (int i = 0; i < n; ++i) st[i] = i % 3;
    tally(sc_resample(0, n, 3, rs.data())); tally(sc_stratified_folds(n, st.data(), 4, 0, fo.data()));
    int bad = 0; for (int v : rs) bad += v < 0 || v >= n; for (int v : fo) bad += v < 1 || v > 4;
    sc_set_index_source([](double m) { return m + 5.0; });             // out of range: clamped to n - 1
    tally(sc_resample(0, n, 2, rs.data())); for (int k = 0; k < 2 * n; ++k) bad += rs[k] != n - 1;
    sc_set_index_source(nullptr);
    if (bad) { std::printf("index source: %d indices out of range\n", bad); return 1; }
  }
  // toolkit: elementwise, reductions, means, running sums, predictions, tables, grids, increments
  for (int rep = 0; rep < REPS; ++rep) {
    const int n = rep % 9, nc = 1 + rep % 4;
    V x(n + 1), y(n + 1), o(n + 1), M(static_cast<size_t>(n) * nc + 1), oc(static_cast<size_t>(n) * nc + nc + n + 1);
    for (int i = 0; i <= n; ++i) { x[i] = i % 5 == 0 ? NAN : (rep % 2 ? N() : U()); y[i] = i % 7 == 3 ? 0.0 : U() + 0.1; }
    for (auto& v : M) v = U() < 0.1 ? NAN : U();
    for (int code = 1; code <= 48; ++code) tally(sc_elementwise(code, n, x.data(), y.data(), o.data()));
    double r; for (int code = 0; code <= 4; ++code) { tally(sc_reduce(code, n, x.data(), 1, &r)); tally(sc_reduce(code, n, x.data(), 0, &r)); }
    { int k; tally(sc_which_extreme(n, x.data(), 0, &k)); tally(sc_which_extreme(n, x.data(), 1, &k));
      V tk = {-1, 0, 0.5, NAN, 2}; V nr(5); tally(sc_count_at_risk(n, x.data(), 5, tk.data(), nr.data()));
      V xc(static_cast<size_t>(n) + 1); for (auto& v : xc) v = U(); tally(sc_count_at_risk(n, xc.data(), 5, tk.data(), nr.data()));
      tally(sc_count_at_risk(0, nullptr, 5, tk.data(), nr.data())); }
    { V lt(n + 1), lo(n + 1); I ls(n + 1), li(n + 1), lo2(n + 1); int lm; for (int i = 0; i <= n; ++i) { lt[i] = U() * 3; ls[i] = i % 3; }
      tally(sc_landmark_select(n, nullptr, lt.data(), ls.data(), 0.5, 0.0, li.data(), lo.data(), lo2.data(), &lm));
      V le(n + 1); for (int i = 0; i <= n; ++i) le[i] = lt[i] * 0.5;
      tally(sc_landmark_select(n, le.data(), lt.data(), ls.data(), 1.0, 1.0, li.data(), lo.data(), lo2.data(), &lm));
      tally(sc_landmark_select(n, nullptr, lt.data(), ls.data(), 1.0, 1.0, li.data(), lo.data(), lo2.data(), &lm));
      { I lid(n + 1), qi(4), qr(4); V lr(n + 1), qt = {0.1, 0.5, 1.0, 5.0}; for (int i = 0; i <= n; ++i) { lid[i] = i % 3; lr[i] = U() * 2; }
        for (int k = 0; k < 4; ++k) qi[k] = k % 3;
        tally(sc_locf_rows(n + 1, lid.data(), lr.data(), 3, 4, qi.data(), qt.data(), qr.data())); tally(sc_locf_rows(0, nullptr, nullptr, 3, 4, qi.data(), qt.data(), qr.data())); }
      { // pseudo-observations and the pseudo-observation GEE (ADR-017): valid calls
        I st(n + 1); V tm(n + 1); for (int i = 0; i <= n; ++i) { tm[i] = 0.2 + U() * 3; st[i] = i % 3; }
        V tg = {0.5, 1.0, 2.5}, th((n + 1) * 3), es(3);
        for (int ty = 0; ty < 4; ++ty) tally(sc_pseudo_obs(n + 1, tm.data(), st.data(), 2, 1, ty, 3, tg.data(), th.data(), es.data()));
        tally(sc_pseudo_obs(n + 1, tm.data(), st.data(), 2, 2, 0, 3, tg.data(), th.data(), nullptr));
        V y(n + 1), Xg(2 * (n + 1)), wg(n + 1, 1.0), ofg(n + 1, 0.0), bg(2), vr(4), vm(4); I cg(n + 1); sc_fit_info fi;
        for (int i = 0; i <= n; ++i) { y[i] = 0.1 + 0.6 * U(); Xg[2 * i] = 1.0; Xg[2 * i + 1] = U() - 0.5; cg[i] = i / 2; }
        { V Xc(2 * 2 * (n + 1)), bc = {0.2, 0.1}, vcv(4); I cc(n + 1); for (int i = 0; i < 2 * (n + 1); ++i) { Xc[2 * i] = 1.0; Xc[2 * i + 1] = U() - 0.5; } for (int i = 0; i <= n; ++i) cc[i] = i / 2;
          V tg2 = {1.0, 2.5};
          for (int ty = 0; ty < 4; ++ty) tally(sc_pseudo_var_corrected(n + 1, tm.data(), st.data(), 2, 1, ty, 2, tg2.data(), 2, Xc.data(), bc.data(), 0, nullptr, nullptr, cc.data(), n / 2 + 1, vcv.data()));
          tally(sc_pseudo_var_corrected(n + 1, tm.data(), st.data(), 2, 2, 0, 2, tg2.data(), 2, Xc.data(), bc.data(), 1, nullptr, nullptr, nullptr, 0, vcv.data())); }
        for (int lk = 0; lk < 4; ++lk) { tally(sc_pseudo_gee(n + 1, 2, y.data(), Xg.data(), lk, wg.data(), ofg.data(), cg.data(), n / 2 + 1, 50, 1e-10, bg.data(), vr.data(), vm.data(), &fi));
                                         tally(sc_pseudo_gee(n + 1, 2, y.data(), Xg.data(), lk, nullptr, nullptr, nullptr, 0, 50, 1e-10, bg.data(), nullptr, nullptr, nullptr)); }
        { const int m = n + 1;                                      // two intercepts (one per time) and a covariate far from 0
          V X3(static_cast<std::size_t>(6 * m), 0.0), y2(static_cast<std::size_t>(2 * m)), b3(3), r3(9), m3(9), tg3 = {1.0, 2.0};
          for (int i = 0; i < m; ++i) for (int e = 0; e < 2; ++e) { const int r = 2 * i + e; X3[3 * r + e] = 1.0; X3[3 * r + 2] = 1e6 + i % 7; y2[r] = 0.1 + 0.05 * (i % 5) + 0.1 * e; }
          tally(sc_pseudo_gee(2 * m, 3, y2.data(), X3.data(), 0, nullptr, nullptr, nullptr, 0, 50, 1e-10, b3.data(), r3.data(), m3.data(), &fi));
          tally(sc_pseudo_var_corrected(m, tm.data(), st.data(), 2, 1, 0, 2, tg3.data(), 3, X3.data(), b3.data(), 0, nullptr, nullptr, nullptr, 0, r3.data())); } }
      { V sl = {0.0, 0.5, 1.0}; size_t cap = 3 * static_cast<size_t>(n + 1); I si(cap), sj(cap), ss(cap); V se(cap), st(cap); int sm;
        tally(sc_landmark_stack(n, nullptr, lt.data(), ls.data(), 3, sl.data(), 0.0, si.data(), sj.data(), se.data(), st.data(), ss.data(), &sm));
        tally(sc_landmark_stack(n, le.data(), lt.data(), ls.data(), 3, sl.data(), 1.0, si.data(), sj.data(), se.data(), st.data(), ss.data(), &sm)); } }
    tally(sc_means(n, nc, M.data(), 0, 1, oc.data())); tally(sc_means(n, nc, M.data(), 1, 0, oc.data()));
    I g(n + 1); for (int i = 0; i <= n; ++i) g[i] = i % 3; V gm(3); if (n) tally(sc_group_means(n, g.data(), x.data(), 3, gm.data()));
    tally(sc_cumsum_rows(n, nc, M.data(), rep % 2 ? 1.0 : -1.0, oc.data()));
    V X(static_cast<size_t>(n) * 2 + 1), b = {0.2, -0.4}, H = {0, 0.3, 2}, Hr(static_cast<size_t>(n) * 3 + 1), pr(static_cast<size_t>(n) * 3 + 1);
    for (auto& v : X) v = N(); for (auto& v : Hr) v = U();
    tally(sc_linpred(n, 2, X.data(), nullptr, b.data(), o.data()));
    for (int mode = 0; mode < 2; ++mode) { tally(sc_ph_predict(mode, n, 2, X.data(), nullptr, b.data(), 3, H.data(), 0, pr.data())); tally(sc_ph_predict(mode, n, 2, X.data(), nullptr, b.data(), 3, Hr.data(), 1, pr.data())); }
    V d(n + 1, 1.0), Yr(n + 1); for (int i = 0; i <= n; ++i) Yr[i] = n + 1 - i;
    for (int mode = 0; mode < 3; ++mode) tally(sc_np_curve_inc(n, d.data(), Yr.data(), mode, o.data()));
    V ll(n + 1), k(n + 1, 3.0), nob(n + 1, 50.0), a1(n + 1), a2(n + 1); for (auto& v : ll) v = -100 * U();
    tally(sc_info_criteria(n, ll.data(), k.data(), nob.data(), a1.data(), a2.data())); tally(sc_info_criteria(n, ll.data(), k.data(), nullptr, a1.data(), a2.data()));
    tally(sc_lr_test(n, ll.data(), a1.data(), k.data(), a1.data(), a2.data()));
    I ex(n + 1); for (int i = 0; i <= n; ++i) ex[i] = i % 2;
    V w1(n + 1), w2(n + 1), w3(n + 1), w4(n + 1), w5(n + 1), w6(n + 1), w7(n + 1);
    tally(sc_wald_table(n, x.data(), y.data(), 1.96, ex.data(), w1.data(), w2.data(), w3.data(), w4.data(), w5.data(), w6.data(), w7.data()));
    V Vm = {0.2, 0.01, 0.01, -0.1}, se(2); tally(sc_se_diag(2, Vm.data(), se.data()));
    V S(static_cast<size_t>(n) * 2 + 1), so(static_cast<size_t>(n) * 2 + 1); for (auto& v : S) v = N();
    tally(sc_scaled_schoenfeld(n, 2, S.data(), Vm.data(), b.data(), so.data()));
    for (int sc = 0; sc < 2; ++sc) tally(sc_dfbeta(n, 2, S.data(), Vm.data(), sc, so.data()));
    I st(n + 1); for (int i = 0; i <= n; ++i) st[i] = i % 2; tally(sc_hazard_residuals(n, y.data(), st.data(), rep % 5, o.data()));
    int m; double from = rep % 3 ? 0.0 : -1.5, to = 0.5 + 40 * U();
    for (int kind = 0; kind < 3; ++kind) {
      if (sc_grid(kind, from, to, 0.3, 1 + rep % 7, 0, nullptr, &m) != 0) continue;
      V gr(m + 1); tally(sc_grid(kind, from, to, 0.3, 1 + rep % 7, m, gr.data(), &m));
    }
    V bt = {0.5, 1.0, 2.0, 0.7, 1.5}, bc = {0.1, 0.3, 0.4, 0.2, 0.6}, tj = {0.5, 0.7, 1.0, 1.5, 2.0}, LP(static_cast<size_t>(n) * 5 + 1), dH(static_cast<size_t>(n) * 5 + 1);
    I bs = {0, 0, 0, 1, 1}; for (auto& v : LP) v = N();
    tally(sc_hazard_increments(5, bt.data(), bc.data(), bs.data(), n, st.data(), 5, tj.data(), LP.data(), rep % 2, dH.data()));
  }
  // functions of formulas: the breaks and intervals of cut(), scale() and poly(), with missing, constant, infinite and duplicated values
  for (int rep = 0; rep < REPS; ++rep) {
    const int n = 1 + rep % 40, p = 1 + rep % 3, deg = 1 + rep % 4, nb = 3 + rep % 5;
    V x(n), br(nb), outb(nb), ci(p), si(p), cen(p), sca(p), sc(static_cast<size_t>(n) * p), so(sc.size());
    I code(n);
    for (int i = 0; i < n; ++i) { x[i] = rep % 6 == 0 ? 2.5 : N() * 3; if (i % 7 == 3) x[i] = NAN; if (rep % 11 == 5 && i == 0) x[i] = INFINITY; }
    tally(sc_cut_breaks(n, x.data(), nb, outb.data()));
    for (int j = 0; j < nb; ++j) br[j] = -4 + j * 2.0;
    for (int right = 0; right < 2; ++right) for (int lowest = 0; lowest < 2; ++lowest) tally(sc_bincode(n, x.data(), nb, br.data(), right, lowest, code.data()));
    for (auto& v : sc) v = U() < 0.1 ? NAN : N();
    for (int cm = 0; cm < 3; ++cm) for (int sm = 0; sm < 3; ++sm) {
      for (int j = 0; j < p; ++j) { ci[j] = N(); si[j] = 0.5 + U(); }
      tally(sc_scale(n, p, sc.data(), cm, ci.data(), sm, si.data(), so.data(), cen.data(), sca.data()));
    }
    V xp(n), pz(static_cast<size_t>(n) * deg), al(deg), n2(deg + 2), pp(pz.size());
    for (int i = 0; i < n; ++i) xp[i] = rep % 4 == 0 ? static_cast<double>(i % 3) : N() * 2 + i * 0.01;
    const int rc = sc_poly_fit(n, xp.data(), deg, pz.data(), al.data(), n2.data()); tally(rc);
    if (rc == 0) tally(sc_poly_predict(n, xp.data(), deg, al.data(), n2.data(), pp.data()));
    V xn = xp; xn[0] = NAN; tally(sc_poly_fit(n, xn.data(), deg, pz.data(), al.data(), n2.data())); tally(sc_poly_predict(n, xn.data(), deg, al.data(), n2.data(), pp.data()));
    V xi = xp; xi[0] = INFINITY; tally(sc_poly_fit(n, xi.data(), deg, pz.data(), al.data(), n2.data()));
  }
  // collinearity check, on designs with constant, duplicated and badly scaled columns
  for (int rep = 0; rep < REPS; ++rep) {
    const int n = rep % 30, p = 1 + rep % 5;
    V X(static_cast<size_t>(n) * p + 1); I dep(p);
    for (int i = 0; i < n; ++i) for (int j = 0; j < p; ++j) X[static_cast<size_t>(i) * p + j] = (j == 2 ? 2 * X[static_cast<size_t>(i) * p] : (j == 3 ? 1.0 : N() * (rep % 3 ? 1e6 : 1e-6)));
    int nd; tally(sc_collinear(n, p, X.data(), 1e-7, dep.data(), &nd));
    tally(sc_far_columns(n, p, X.data(), dep.data()));
    const int S = 1 + rep % 4; I st(n + 1); for (int i = 0; i < n; ++i) st[i] = (i * 7) % S;
    tally(sc_collinear_strata(n, p, X.data(), st.data(), S, 1e-7, dep.data(), &nd)); tally(sc_collinear_strata(n, p, X.data(), nullptr, 0, 1e-7, dep.data(), &nd));
  }
  // invalid input
  int refused = 0, tried = 0;
  { V x(4, 1.0); I far(1); ++tried; refused += sc_far_columns(0, 1, x.data(), far.data()) != 0; ++tried; refused += sc_far_columns(4, -1, x.data(), far.data()) != 0;
    ++tried; refused += sc_far_columns(4, 1, nullptr, far.data()) != 0; ++tried; refused += sc_far_columns(4, 1, x.data(), nullptr) != 0; }
  { V x(4, 1.0); I st = {0, 1, 2, 0}, dep(1); int nd;                                                 // strata: no codes, code out of range, negative code
    ++tried; refused += sc_collinear_strata(4, 1, x.data(), nullptr, 3, 1e-7, dep.data(), &nd) != 0; ++tried; refused += sc_collinear_strata(4, 1, x.data(), st.data(), 2, 1e-7, dep.data(), &nd) != 0;
    st[1] = -1; ++tried; refused += sc_collinear_strata(4, 1, x.data(), st.data(), 3, 1e-7, dep.data(), &nd) != 0; ++tried; refused += sc_collinear_strata(4, 1, x.data(), st.data(), -1, 1e-7, dep.data(), &nd) != 0; }
  { V x(3, 1.0), o(3); I s(3, 1);
    { // negative case weight refused by the weighted multinomial model and the weights
      const int n6 = 6; V Xi6 = {1, 0.1, 1, 0.5, 1, -0.2, 1, 0.9, 1, 0.3, 1, -0.7}, P6(12, 0.5), w6(6), cw6(6, 1.0); I a6 = {0, 1, 0, 1, 0, 1}; int it6 = 0; cw6[0] = -1.0;
      ++tried; refused += sc_mlogit(n6, 2, Xi6.data(), a6.data(), 2, P6.data(), &it6, cw6.data()) != 0;
      ++tried; refused += sc_ipw_weights(n6, 2, P6.data(), a6.data(), 0.0, w6.data(), cw6.data()) != 0; }
    ++tried; refused += sc_quantile(3, x.data(), 3, x.data(), 5, o.data()) != 0;
    { // a negative or non-finite case weight of sc_frailty_clusters
      I fs = {1, 0, 1}, fc = {0, 1, 1}; V fsh(2, 2.0), frt(2, 1.5), fw = {1.0, -1.0, 2.0}, f1(2), f2(2), f3(2), f4(2), f5(2);
      ++tried; refused += sc_frailty_clusters(3, fs.data(), fw.data(), fc.data(), 2, fsh.data(), frt.data(), 0, 0.95, f1.data(), f2.data(), f3.data(), f4.data(), f5.data()) != 0;
      fw[1] = NAN; ++tried; refused += sc_frailty_clusters(3, fs.data(), fw.data(), fc.data(), 2, fsh.data(), frt.data(), 0, 0.95, f1.data(), f2.data(), f3.data(), f4.data(), f5.data()) != 0; }
    { V ex(3, 1.0), eo(3); for (int code : {0, 49, 99, -1}) { ++tried; refused += sc_elementwise(code, 3, ex.data(), ex.data(), eo.data()) != 0; } }
    ++tried; refused += sc_step_at(3, nullptr, x.data(), 1, x.data(), 0, o.data()) != 0;
    ++tried; refused += sc_count_at_risk(3, nullptr, 1, x.data(), o.data()) != 0;
    { V Um(6, 0.1), Vd = {0.2, 0.0, 0.0, 0.3}, od(6); ++tried; refused += sc_dfbeta(3, -1, Um.data(), Vd.data(), 0, od.data()) != 0; ++tried; refused += sc_dfbeta(3, 2, nullptr, Vd.data(), 0, od.data()) != 0; ++tried; refused += sc_dfbeta(3, 2, Um.data(), nullptr, 1, od.data()) != 0; }
    ++tried; refused += sc_count_at_risk(3, x.data(), -1, x.data(), o.data()) != 0;
    { V lt = {1, 2, NAN}, lo(3); I ls = {1, 0, 1}, li(3), lo2(3); int lm;
      ++tried; refused += sc_landmark_select(3, nullptr, lt.data(), ls.data(), 0.5, 0.0, li.data(), lo.data(), lo2.data(), &lm) != 0;
      lt[2] = 3; ++tried; refused += sc_landmark_select(3, nullptr, lt.data(), ls.data(), -1.0, 0.0, li.data(), lo.data(), lo2.data(), &lm) != 0;
      ++tried; refused += sc_landmark_select(3, nullptr, lt.data(), ls.data(), 0.5, 0.0, li.data(), lo.data(), lo2.data(), nullptr) != 0;
      { V le = {2, 0.5, 0.5}; ++tried; refused += sc_landmark_select(3, le.data(), lt.data(), ls.data(), 0.5, 0.0, li.data(), lo.data(), lo2.data(), &lm) != 0; }
      ls[0] = -1; ++tried; refused += sc_landmark_select(3, nullptr, lt.data(), ls.data(), 0.5, 0.0, li.data(), lo.data(), lo2.data(), &lm) != 0;
      { V lt2 = {1, 2, 3}; I ls2 = {1, 0, 2}, si(9), sj(9), ss(9); V sl = {0.5, 1.0}, se(9), st(9); int sm;
        ++tried; refused += sc_landmark_stack(3, nullptr, lt2.data(), ls2.data(), 0, sl.data(), 0.0, si.data(), sj.data(), se.data(), st.data(), ss.data(), &sm) != 0;
        V bad = {0.5, -1.0}; ++tried; refused += sc_landmark_stack(3, nullptr, lt2.data(), ls2.data(), 2, bad.data(), 0.0, si.data(), sj.data(), se.data(), st.data(), ss.data(), &sm) != 0;
        ++tried; refused += sc_landmark_stack(3, nullptr, lt2.data(), ls2.data(), 2, sl.data(), 0.0, si.data(), sj.data(), se.data(), st.data(), ss.data(), nullptr) != 0;
        lt2[1] = NAN; ++tried; refused += sc_landmark_stack(3, nullptr, lt2.data(), ls2.data(), 2, sl.data(), 0.0, si.data(), sj.data(), se.data(), st.data(), ss.data(), &sm) != 0;
        { I lid = {0, 1, 5}, qi = {0}, qr(1); V lr = {1, 2, 3}, qt = {1.0}; ++tried; refused += sc_locf_rows(3, lid.data(), lr.data(), 3, 1, qi.data(), qt.data(), qr.data()) != 0;
          lid[2] = 2; lr[1] = NAN; ++tried; refused += sc_locf_rows(3, lid.data(), lr.data(), 3, 1, qi.data(), qt.data(), qr.data()) != 0;
          lr[1] = 2; qi[0] = 7; ++tried; refused += sc_locf_rows(3, lid.data(), lr.data(), 3, 1, qi.data(), qt.data(), qr.data()) != 0;
          qi[0] = 0; ++tried; refused += sc_locf_rows(3, lid.data(), lr.data(), 0, 1, qi.data(), qt.data(), qr.data()) != 0; }
        lt2[1] = 2; V en = {2, 0.5, 0.5}; ++tried; refused += sc_landmark_stack(3, en.data(), lt2.data(), ls2.data(), 2, sl.data(), 0.0, si.data(), sj.data(), se.data(), st.data(), ss.data(), &sm) != 0; } }
    ++tried; refused += sc_which_extreme(3, x.data(), 0, nullptr) != 0;
    { V bo = {0, 0.1, NAN}, bt3 = {1, 2, 3}, bh3 = {0.1, 0.1, 0.1}, X3 = {1, 2, 3}, be = {0.5}, tt1 = {2}, ov(3); ++tried; refused += sc_breslow_cumhaz(3, bt3.data(), bh3.data(), 3, 1, X3.data(), bo.data(), be.data(), 1, tt1.data(), ov.data()) != 0; }
    { int k; ++tried; refused += sc_which_extreme(-1, x.data(), 0, &k) != 0; }
    V t = {2, 1}; ++tried; refused += sc_step_at(2, t.data(), x.data(), 1, x.data(), 0, o.data()) != 0;
    { // target populations of the treatment weights
      const int n6 = 6; V P2 = {0.6, 0.4, 0.3, 0.7, 0.5, 0.5, 0.2, 0.8, 0.7, 0.3, 0.4, 0.6}, X2 = {1, 0.1, 1, 0.9, 1, 0.4, 1, 1.2, 1, 0.3, 1, 0.7}, w6(6), h6(6), t6 = {1, 2, 3, 1, 2, 3}, u6 = {2}, r2(2), q2(2), d1(1), l1(1), c4(8);
      I a6 = {0, 1, 0, 1, 0, 1}, s6 = {1, 0, 1, 1, 0, 1}, one(6, 0), c6 = {0, 0, 1, 1, -1, 2};
      auto fit = [&](int cause, int target, int focal, const int* arm, const int* cluster) { return sc_balanced_cif(n6, 2, 2, X2.data(), P2.data(), arm, t6.data(), s6.data(), nullptr, cause, target,
        focal, w6.data(), nullptr, cluster, 1, u6.data(), r2.data(), q2.data(), d1.data(), l1.data()); };
      tally(sc_balancing_weights(n6, 2, P2.data(), a6.data(), 2, 0, 0, w6.data(), h6.data(), nullptr)); tally(fit(1, 2, 0, a6.data(), nullptr));
      tried += 10;
      refused += fit(0, 0, 0, a6.data(), nullptr) != 0; refused += fit(1, 1, -1, a6.data(), nullptr) != 0; refused += fit(1, 0, 0, a6.data(), c6.data()) != 0; refused += fit(1, 0, 0, one.data(), nullptr) != 0;
      refused += sc_balancing_weights(n6, 2, P2.data(), a6.data(), 4, 0, 0, w6.data(), h6.data(), nullptr) != 0;
      refused += sc_balancing_weights(n6, 2, P2.data(), a6.data(), 1, 2, 0, w6.data(), h6.data(), nullptr) != 0;
      refused += sc_balancing_weights(n6, 2, P2.data(), a6.data(), 2, 0, 0.1, w6.data(), h6.data(), nullptr) != 0;
      refused += sc_group_histogram(n6, t6.data(), a6.data(), 2, nullptr, 2, 2, 4, c4.data()) != 0;
      refused += sc_group_histogram(n6, t6.data(), a6.data(), 1, nullptr, 0, 2, 4, c4.data()) != 0;
      refused += sc_group_histogram(n6, t6.data(), a6.data(), 2, nullptr, 0, 2, 0, c4.data()) != 0; }
    I bad = {0, 5, 1}; V P(9, 1.0 / 3); ++tried; refused += sc_ipw_weights(3, 3, P.data(), bad.data(), 0, o.data(), nullptr) != 0;
    ++tried; refused += sc_te_basis(9, 1, x.data(), 1, 1, 0, nullptr, 0, nullptr, 0, 1, o.data()) != 0;
    V kb = {1.0, 1.0}, kk(2); V kx = {1.0, 1.0, 1.0};
    ++tried; refused += sc_ns_knots(3, kx.data(), 1, 0, kb.data(), kk.data()) != 0;
    ++tried; refused += sc_ns_knots(0, kx.data(), 0, 0, kb.data(), kk.data()) != 0;
    ++tried; refused += sc_ns_knots(3, kx.data(), 0, 2, kb.data(), kk.data()) != 0;
    ++tried; refused += sc_contr_poly(1, kk.data()) != 0;
    ++tried; refused += sc_contr_poly(96, kk.data()) != 0;
    V nk = {5.0}; V nb(8);
    ++tried; refused += sc_ns_basis(1, x.data(), 1, nk.data(), -1.0, 1.0, 0, nb.data()) != 0;
    ++tried; refused += sc_ns_basis(1, x.data(), 0, nullptr, 1.0, 1.0, 0, nb.data()) != 0;
    ++tried; refused += sc_ns_basis(1, x.data(), 0, nullptr, -1.0, 1.0, 2, nb.data()) != 0;
    ++tried; refused += sc_ns_basis(1, x.data(), -1, nullptr, -1.0, 1.0, 0, nb.data()) != 0;
    { I ps = {1, 0, 2, 1}; V pt = {1, 2, 3, 4}, ptg = {1.0, 2.0}, pth(8), pe(2); V pbad = {2.0, 1.0}, pzero = {0.0, 1.0};
      ++tried; refused += sc_pseudo_obs(1, pt.data(), ps.data(), 2, 1, 0, 2, ptg.data(), pth.data(), pe.data()) != 0;
      ++tried; refused += sc_pseudo_obs(4, pt.data(), ps.data(), 2, 3, 0, 2, ptg.data(), pth.data(), pe.data()) != 0;
      ++tried; refused += sc_pseudo_obs(4, pt.data(), ps.data(), 2, 1, 7, 2, ptg.data(), pth.data(), pe.data()) != 0;
      ++tried; refused += sc_pseudo_obs(4, pt.data(), ps.data(), 2, 1, 0, 2, pbad.data(), pth.data(), pe.data()) != 0;
      ++tried; refused += sc_pseudo_obs(4, pt.data(), ps.data(), 2, 1, 0, 2, pzero.data(), pth.data(), pe.data()) != 0;
      ps[0] = 5; ++tried; refused += sc_pseudo_obs(4, pt.data(), ps.data(), 2, 1, 0, 2, ptg.data(), pth.data(), pe.data()) != 0; ps[0] = 1;
      pt[1] = NAN; ++tried; refused += sc_pseudo_obs(4, pt.data(), ps.data(), 2, 1, 0, 2, ptg.data(), pth.data(), pe.data()) != 0; pt[1] = 2;
      ++tried; refused += sc_pseudo_obs(4, pt.data(), ps.data(), 2, 1, 0, 0, ptg.data(), pth.data(), pe.data()) != 0;
      { V cX = {1, 0, 1, 1, 1, 2, 1, 3}, cb = {0.1, 0.1}, cv(4), ct = {1.0, 2.0}; I cs = {1, 0, 2, 1}; V ctm = {1, 2, 3, 4}; I ccl = {0, 7, 0, 1};
        ++tried; refused += sc_pseudo_var_corrected(1, ctm.data(), cs.data(), 2, 1, 0, 1, ct.data(), 2, cX.data(), cb.data(), 0, nullptr, nullptr, nullptr, 0, cv.data()) != 0;
        ++tried; refused += sc_pseudo_var_corrected(4, ctm.data(), cs.data(), 2, 3, 0, 1, ct.data(), 2, cX.data(), cb.data(), 0, nullptr, nullptr, nullptr, 0, cv.data()) != 0;
        ++tried; refused += sc_pseudo_var_corrected(4, ctm.data(), cs.data(), 2, 1, 0, 1, ct.data(), 2, cX.data(), cb.data(), 0, nullptr, nullptr, ccl.data(), 2, cv.data()) != 0;
        ++tried; refused += sc_pseudo_var_corrected(4, ctm.data(), cs.data(), 2, 1, 0, 1, ct.data(), 2, cX.data(), cb.data(), 9, nullptr, nullptr, nullptr, 0, cv.data()) != 0;
        cb[0] = NAN; ++tried; refused += sc_pseudo_var_corrected(4, ctm.data(), cs.data(), 2, 1, 0, 1, ct.data(), 2, cX.data(), cb.data(), 0, nullptr, nullptr, nullptr, 0, cv.data()) != 0; cb[0] = 0.1;
        V cXs = {1, 1, 1, 1, 2, 2, 2, 2}; ++tried; refused += sc_pseudo_var_corrected(4, ctm.data(), cs.data(), 2, 1, 0, 1, ct.data(), 2, cXs.data(), cb.data(), 0, nullptr, nullptr, nullptr, 0, cv.data()) != 0; }
      V gy = {0.1, 0.4, 0.2, 0.7}, gX = {1, 0, 1, 1, 1, 2, 1, 3}, gb(2), gv(4); I gc = {0, 1, 9, 1};
      ++tried; refused += sc_pseudo_gee(4, 2, gy.data(), gX.data(), 9, nullptr, nullptr, nullptr, 0, 50, 1e-10, gb.data(), gv.data(), nullptr, nullptr) != 0;
      ++tried; refused += sc_pseudo_gee(4, 2, gy.data(), gX.data(), 0, nullptr, nullptr, gc.data(), 2, 50, 1e-10, gb.data(), gv.data(), nullptr, nullptr) != 0;
      ++tried; refused += sc_pseudo_gee(4, 2, gy.data(), gX.data(), 0, nullptr, nullptr, nullptr, 0, 0, 1e-10, gb.data(), gv.data(), nullptr, nullptr) != 0;
      V gw = {1, -1, 1, 1}; ++tried; refused += sc_pseudo_gee(4, 2, gy.data(), gX.data(), 0, gw.data(), nullptr, nullptr, 0, 50, 1e-10, gb.data(), gv.data(), nullptr, nullptr) != 0;
      gy[1] = NAN; ++tried; refused += sc_pseudo_gee(4, 2, gy.data(), gX.data(), 0, nullptr, nullptr, nullptr, 0, 50, 1e-10, gb.data(), gv.data(), nullptr, nullptr) != 0; gy[1] = 0.4;
      V gXs = {1, 1, 1, 1, 2, 2, 2, 2}; ++tried; refused += sc_pseudo_gee(4, 2, gy.data(), gXs.data(), 0, nullptr, nullptr, nullptr, 0, 50, 1e-10, gb.data(), gv.data(), nullptr, nullptr) != 0;  // collinear
    }
    I badcl = {0, 3, 1}; ++tried; refused += sc_sandwich(3, 1, x.data(), badcl.data(), 2, x.data(), o.data()) != 0;
    V neg = {1, 2, 3}, en = {0, 2.5, 0}; int nfe; ++tried; refused += sc_fg_expand(3, neg.data(), s.data(), en.data(), 1, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nfe) != 0;
    { V bw = {1, -1, 1}; V nanw = {1, NAN, 1}; I bg = {0, 5, 0}; V ok1 = {1, 2, 3}; V okt = {1, 2, 3}; I okst = {1, 2, 0}; int nq;
      ++tried; refused += sc_fg_expand_ext(3, okt.data(), okst.data(), nullptr, 1, bw.data(), nullptr, 1, 1, nullptr, 0, nullptr, 0, nullptr, 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nq) != 0;
      ++tried; refused += sc_fg_expand_ext(3, okt.data(), okst.data(), nullptr, 1, nanw.data(), nullptr, 1, 1, nullptr, 0, nullptr, 0, nullptr, 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nq) != 0;
      ++tried; refused += sc_fg_expand_ext(3, okt.data(), okst.data(), nullptr, 1, ok1.data(), bg.data(), 2, 1, nullptr, 0, nullptr, 0, nullptr, 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nq) != 0;
      ++tried; refused += sc_fg_expand_ext(3, okt.data(), okst.data(), nullptr, 1, ok1.data(), nullptr, 1, 2, nullptr, 0, nullptr, 0, nullptr, 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nq) != 0;
      ++tried; refused += sc_fg_expand_ext(3, okt.data(), okst.data(), nullptr, 0, ok1.data(), nullptr, 1, 1, nullptr, 0, nullptr, 0, nullptr, 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nq) != 0; }
      { V X2 = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6}; V zc2 = {0.1, 0.5, -0.2}; V okt2 = {1, 2, 3}; I okst2 = {1, 2, 0}; I s2 = {0, 5}; I sbad = {0, 1, 2}; V tj2 = {1.0}; V m2(3, 1.0), th2 = {0.1, 0.2, 0.3}, V3 = {1, 0, 0, 0, 1, 0, 0, 0, 1}, v9(9); V tjbad = {1.5};
        ++tried; refused += sc_fg_tv_var(3, 2, X2.data(), okt2.data(), okst2.data(), nullptr, 1, nullptr, nullptr, 1, zc2.data(), 0, nullptr, 3, s2.data(), 1, tj2.data(), m2.data(), th2.data(), V3.data(), nullptr, 0, 50, 1e-10, v9.data(), nullptr) != 0;
        ++tried; refused += sc_fg_tv_var(3, 2, X2.data(), okt2.data(), okst2.data(), nullptr, 1, nullptr, nullptr, 1, zc2.data(), 0, nullptr, 3, sbad.data(), 1, tjbad.data(), m2.data(), th2.data(), V3.data(), nullptr, 0, 50, 1e-10, v9.data(), nullptr) != 0;
        ++tried; refused += sc_fg_tv_var(0, 2, X2.data(), okt2.data(), okst2.data(), nullptr, 1, nullptr, nullptr, 1, zc2.data(), 0, nullptr, 3, sbad.data(), 1, tj2.data(), m2.data(), th2.data(), V3.data(), nullptr, 0, 50, 1e-10, v9.data(), nullptr) != 0; }
      { V okt = {1, 2, 3}; I okst = {1, 2, 0}; int nq; V zc = {0.1, 0.5, -0.2}; V znan = {0.1, NAN, 0.2}; V ent = {0, 0.5, 0}; I stt = {0, 0, 1};
        ++tried; refused += sc_fg_expand_ext(3, okt.data(), okst.data(), nullptr, 1, nullptr, nullptr, 1, 1, nullptr, 1, znan.data(), 0, nullptr, 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nq) != 0;
        ++tried; refused += sc_fg_expand_ext(3, okt.data(), okst.data(), nullptr, 1, nullptr, nullptr, 1, 1, nullptr, 1, zc.data(), 1, zc.data(), 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nq) != 0;
        ++tried; refused += sc_fg_expand_ext(3, okt.data(), okst.data(), nullptr, 1, nullptr, nullptr, 1, 1, nullptr, 0, nullptr, 1, zc.data(), 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nq) != 0;
        ++tried; refused += sc_fg_expand_ext(3, okt.data(), okst.data(), ent.data(), 1, nullptr, nullptr, 1, 1, stt.data(), 1, zc.data(), 0, nullptr, 50, 1e-10, 0, nullptr, nullptr, nullptr, nullptr, nullptr, &nq) != 0; }
    ++tried; refused += sc_cum_predict(2, 1, 1, x.data(), 1, x.data(), 3, 0, 1, x.data(), o.data(), nullptr) != 0;
    I term = {7}; double d; int nd; I rows(3);
    ++tried; refused += sc_ph_test(3, 1, x.data(), s.data(), x.data(), x.data(), x.data(), nullptr, nullptr, nullptr, nullptr, 0, 0, term.data(), 1, o.data(), o.data(), o.data(), o.data(), o.data(), &d, &d, &nd, rows.data(), o.data(), o.data(), o.data()) != 0;
    { V px = {1.0, 2.0, 3.0, 4.0}, pb = {0.0, 2.0, 1.0}, pz(8), pa(2), pn(4); I pc(4); V pk = {1.0, 1.0, 1.0}, ps(3);
      ++tried; refused += sc_cut_breaks(3, px.data(), 2, pn.data()) != 0;
      ++tried; refused += sc_cut_breaks(3, nullptr, 3, pn.data()) != 0;
      V inf3 = {1.0, 2.0, INFINITY}; ++tried; refused += sc_cut_breaks(3, inf3.data(), 3, pn.data()) != 0;
      ++tried; refused += sc_bincode(4, px.data(), 3, pb.data(), 1, 0, pc.data()) != 0;
      V pb2 = {0.0, 2.0, 4.0}; ++tried; refused += sc_bincode(4, px.data(), 3, pb2.data(), 2, 0, pc.data()) != 0;
      ++tried; refused += sc_bincode(4, px.data(), 1, pb2.data(), 1, 0, pc.data()) != 0;
      ++tried; refused += sc_scale(0, 1, px.data(), 1, nullptr, 1, nullptr, pz.data(), pa.data(), pa.data()) != 0;
      ++tried; refused += sc_scale(4, 1, px.data(), 3, nullptr, 0, nullptr, pz.data(), pa.data(), pa.data()) != 0;
      ++tried; refused += sc_scale(4, 1, px.data(), 2, nullptr, 0, nullptr, pz.data(), pa.data(), pa.data()) != 0;
      ++tried; refused += sc_poly_fit(4, px.data(), 0, pz.data(), pa.data(), pn.data()) != 0;
      ++tried; refused += sc_poly_fit(4, px.data(), 51, pz.data(), pa.data(), pn.data()) != 0;
      ++tried; refused += sc_poly_fit(3, pk.data(), 1, pz.data(), pa.data(), pn.data()) != 0;
      ++tried; refused += sc_poly_fit(4, px.data(), 4, pz.data(), pa.data(), pn.data()) != 0;
      V zero4 = {1.0, 0.0, 1.0, 1.0}; ++tried; refused += sc_poly_predict(4, px.data(), 2, pa.data(), zero4.data(), pz.data()) != 0;
      ++tried; refused += sc_poly_predict(4, px.data(), 2, nullptr, zero4.data(), pz.data()) != 0; }
  }
  std::printf("calls %d (rc != 0: %d), invalid inputs refused %d of %d\n", calls, nonzero, refused, tried);
  return refused == tried ? 0 : 1;
}
