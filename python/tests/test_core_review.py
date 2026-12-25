"""Defects of the core that were corrected by the review of 2026-12: every case is compared with an equivalent analysis or an exact value."""

import numpy as np
import pytest
from scipy.stats import norm

import survx as S
from survx._lib import lib


def data(n=200, seed=1, cr=True, ties=True):
    r = np.random.default_rng(seed)
    x, z = r.normal(size=n), r.integers(0, 2, n).astype(float)
    a, b = 0.3 * np.exp(0.6 * x - 0.4 * z), 0.2 * np.exp(-0.3 * x + 0.2 * z)
    t, c = r.exponential(1 / (a + (b if cr else 0))) + 0.05, r.uniform(0.5, 6, n)
    cause = np.where(r.uniform(size=n) < a / (a + b), 1, 2) if cr else np.ones(n, int)
    if ties:
        t, c = np.ceil(t * 10) / 10, np.ceil(c * 10) / 10
    return dict(time=np.minimum(t, c), status=np.where(t <= c, cause, 0), x=x, z=z)


def part(d, i):
    return {k: v[i] for k, v in d.items()}


def coef(f):
    return np.asarray(f.coef(), float)


def se(f):
    return np.sqrt(np.diag(np.asarray(f.vcov(), float)))


def jackknife(fit, n, h=1e-3):
    """standard errors of the numerical infinitesimal jackknife: the case weight of one subject at a time is changed"""
    D = []
    for i in range(n):
        a, b = np.ones(n), np.ones(n)
        a[i] += h; b[i] -= h
        D.append((coef(fit(a)) - coef(fit(b))) / (2 * h))
    return np.sqrt((np.array(D) ** 2).sum(0))


@pytest.mark.parametrize("ties", ["efron", "breslow"])
def test_a_row_of_weight_zero_is_a_removed_row(ties):
    d = data(cr=False)
    w = np.random.default_rng(2).integers(0, 3, 200).astype(float)
    i = np.argmax(d["time"]); d["time"][i] += 5; d["status"][i] = 1; w[i] = 0          # the last event has weight 0
    k = w > 0
    a, b = S.cox("Event(time, status) ~ x + z", d, weights=w, ties=ties), S.cox("Event(time, status) ~ x + z", part(d, k), weights=w[k], ties=ties)
    np.testing.assert_allclose(coef(a), coef(b), rtol=1e-9); np.testing.assert_allclose(se(a), se(b), rtol=1e-9)
    p, q = S.ph_test(a).table, S.ph_test(b).table
    np.testing.assert_allclose(np.asarray(p["chisq"], float), np.asarray(q["chisq"], float), rtol=1e-8)
    p, q = S.assess(a, times=[1.05, 2.05], weights=w), S.assess(b, times=[1.05, 2.05], weights=w[k])
    np.testing.assert_allclose(np.asarray(p.table["calib_error"], float), np.asarray(q.table["calib_error"], float), rtol=1e-9)
    np.testing.assert_array_equal(p.events, q.events)


def test_censoring_model_and_a_stratum_without_events():
    d = data(120, ties=False)
    s = np.where(np.random.default_rng(3).uniform(size=120) < 0.3, "b", "a")
    d["status"] = np.where((s == "b") & (d["status"] == 1), 0, d["status"]); d["s"] = s
    fit = lambda w: S.fg("Event(time, status) ~ x + z + strata(s)", d, censoring="~ x", weights=w, tol=1e-13)
    np.testing.assert_allclose(se(fit(np.ones(120))), jackknife(fit, 120), rtol=1e-5)


@pytest.mark.parametrize("case", ["outlier", "order"])
def test_censoring_model_dominated_by_one_subject(case):
    d = data(120, seed=9)                                                              # the standard error was of the order 1e3 to 1e90
    if case == "outlier":
        d["x"][np.argmax(d["time"])] = 1000.0
    else:
        d["x"] = -np.argsort(np.argsort(d["time"])) * 2.0
    fit = lambda w: S.fg("Event(time, status) ~ x + z", d, censoring="~ x", weights=w, tol=1e-13)
    np.testing.assert_allclose(se(fit(np.ones(120))), jackknife(fit, 120), rtol=1e-4)


def test_directcif_with_a_censoring_model():
    d = data(80, seed=4)                                                               # hazards and risks of the censoring model on one scale
    fit = lambda w: S.directcif("Event(time, status) ~ x", d, estimation="weighted", censoring="~ x + z", weights=w, tol=1e-12)
    np.testing.assert_allclose(se(fit(np.ones(80))), jackknife(fit, 80, 1e-2), rtol=1e-3)


def test_censoring_model_without_censored_subjects():
    d = data(ties=False); d["status"] = np.where(d["status"] == 0, 1, d["status"])
    a, b = S.fg("Event(time, status) ~ x + z", d, censoring="~ x"), S.fg("Event(time, status) ~ x + z", d)
    np.testing.assert_allclose(coef(a), coef(b), rtol=1e-9); np.testing.assert_allclose(se(a), se(b), rtol=1e-9)
    e = dict(d, entry=np.zeros(200)); e["entry"][:40] = d["time"][:40] / 2
    a, b = (S.fg("Event(time, status, entry) ~ x + z", e, censoring=q) for q in ("~ x", "~ z"))       # with entry: the same weights whatever the model
    np.testing.assert_allclose(coef(a), coef(b), rtol=1e-9); np.testing.assert_allclose(se(a), se(b), rtol=1e-9)
    e["time"][0], e["status"][0] = 50.0, 0                                             # one censored subject, at risk alone: no information
    with pytest.raises(S.ConvergenceError, match="Cox model for the censoring time cannot be estimated"):
        S.fg("Event(time, status, entry) ~ x + z", e, censoring="~ x")


@pytest.mark.parametrize("baseline", ["weibull", "gengamma"])
def test_standard_errors_of_predictions_do_not_depend_on_units(baseline):
    d = data(cr=False); far = dict(d, x=d["x"] * 1e4 + 1e6)
    at, new = [0.5, 2.0], dict(x=np.array([-0.5, 1.0]), z=np.array([0.0, 1.0]))
    f = S.parsurv("Event(time, status) ~ x + z", d, baseline=baseline)
    g = S.parsurv("Event(time, status) ~ x + z", far, baseline=baseline)
    num = lambda q: np.concatenate([np.asarray(q[k], float).ravel() for k in ("est", "se")])
    np.testing.assert_allclose(num(g.predict(dict(new, x=new["x"] * 1e4 + 1e6), times=at, se=True)), num(f.predict(new, times=at, se=True)), rtol=1e-4)


def test_uncertainty_of_the_cured_fraction_far_from_zero():
    d = data(300, cr=False); d["time"], d["status"] = np.minimum(d["time"], 4.0), np.where(d["time"] > 4, 0, d["status"]); cured = np.arange(300) % 3 == 0
    d["status"][cured] = 0; d["time"][cured] = 5.0
    a, b = S.cure("Event(time, status) ~ x", d, cure="~ x"), S.cure("Event(time, status) ~ x", dict(d, x=d["x"] + 1e4), cure="~ x")
    line = lambda f: [q for q in repr(f).split("\n") if "At the mean covariate values" in q]
    assert line(a) == line(b) and "0.000 to 1.000" not in line(a)[0]


def dbl(*a):
    return np.array(a, float)


def test_group_sequential_tails():
    t, out = dbl(0.05, 0.1, 0.2, 0.5), np.zeros(4)
    lib.sc_gs_spend(0, 0.0, 0.025, 4, t, out)
    np.testing.assert_allclose(out, 2 * norm.sf(norm.isf(0.0125) / np.sqrt(t)), rtol=1e-12)
    up, lo, inner = np.zeros(2), np.zeros(2), np.zeros(2)
    lib.sc_gs_probs(2, dbl(0.1, 1), dbl(-np.inf, -np.inf), dbl(7, 2), None, None, 0.0, 18, up, lo, inner)
    np.testing.assert_allclose(up[0], norm.sf(7), rtol=1e-12)
    # an empty continuation region: nobody reaches the second analysis
    lib.sc_gs_probs(2, dbl(0.5, 1), dbl(1, -2), dbl(1, 2), None, None, 0.0, 18, up, lo, inner)
    np.testing.assert_allclose([*up, *lo], [norm.sf(1), 0, norm.cdf(1), 0], atol=1e-14)


@pytest.mark.parametrize("test", [0, 1])
def test_exact_bound_of_an_adaptive_design(test):
    def bound(e2):
        ex, r1, r2 = np.zeros(1), np.zeros(1), np.zeros(1)
        assert lib.sc_ad_bound(test, 0.025, 0.01, 0.5, np.sqrt(0.5), 18, 0.025, 1, dbl(0.2), dbl(0.12), dbl(e2), dbl(0.1), ex, r1, r2) == 0
        return ex[0]
    b = [bound(e) for e in (-10, 0.1, 0.5, 3, 10)]                                     # the bound grows with the second estimate: -0.795 at 0.5 before
    assert np.isfinite(b).all() and (np.diff(b) >= -1e-9).all()
    # in the limit of an overwhelming second stage the bound is the one at which the first stage alone passes alpha1 (W&B eq. (8.8))
    assert b[-1] == pytest.approx(b[-2], abs=1e-9)


def test_forest_separates_neighbouring_numbers():
    r = np.random.default_rng(1); g = r.integers(0, 2, 200); a, b = 0.3, 0.1 + 0.2
    d = dict(time=r.exponential(np.where(g == 1, 0.1, 10.0)), status=np.ones(200, int), x=np.where(g == 1, b, a))
    p = np.asarray(S.rforest("Event(time, status) ~ x", d, ntree=20, rng=1).predict(dict(x=np.array([a, b])), times=[1.0]), float).ravel()
    assert p[0] - p[1] > 0.5


def test_a_diverging_estimate_is_announced():
    d = data(cr=False); d["status"][d["z"] == 1] = 0
    assert "NOTE: the search ended, but an estimate is not reliable" in repr(S.cox("Event(time, status) ~ x + z", d, robust=True))


# ---- second pass of the review -------------------------------------------------------------------------------------------------------

def late_entrant(offset, n=300):
    """delayed entry; one subject with a large offset enters just before the last events"""
    r = np.random.default_rng(1)
    x, t = r.normal(size=n), r.exponential(1, n) + 0.01
    s, e = (r.random(n) < 0.7).astype(int), t * r.random(n) * 0.5
    j = np.argsort(t)[-3]; o = np.zeros(n)
    o[j] = offset; s[j] = 0; e[j] = np.sort(t)[-8]
    return dict(t=t, s=s, e=e, x=x, o=o)


@pytest.mark.parametrize("offset", [0, 20, 35, 40])
def test_cox_with_a_dominating_late_entrant(offset):
    d = late_entrant(offset)

    def score(b):                                                                       # direct sums over every risk set
        u = 0.0
        for i in np.where(d["s"] == 1)[0]:
            R = (d["e"] < d["t"][i]) & (d["t"] >= d["t"][i])
            a = b * d["x"][R] + d["o"][R]; a = np.exp(a - a.max())
            u += d["x"][i] - (a * d["x"][R]).sum() / a.sum()
        return u
    from scipy.optimize import brentq
    b = brentq(score, -2, 2, xtol=1e-14)
    assert coef(S.cox("Event(t, s, e) ~ x + offset(o)", d))[0] == pytest.approx(b, abs=1e-9)
    assert coef(S.fg("Event(t, s, e) ~ x + offset(o)", d))[0] == pytest.approx(b, abs=1e-9)


def test_groups_without_information():
    d = data(cr=False); g = np.where(d["z"] == 1, "b", "a")
    time, status = np.r_[d["time"], np.full(5, 0.001)], np.r_[d["status"], np.zeros(5, int)]          # group c: censored before the first event
    a, b = S.logrank_test(time, status, np.r_[g, np.repeat("c", 5)]), S.logrank_test(d["time"], d["status"], g)
    assert a.df == b.df == 1 and a.statistic == pytest.approx(b.statistic, rel=1e-12) and a.p_value == pytest.approx(b.p_value, rel=1e-12)
    d = data()
    time, status = np.r_[d["time"], np.full(5, 0.001)], np.r_[d["status"], np.zeros(5, int)]
    a, b = S.gray_test(time, status, np.r_[g, np.repeat("c", 5)]), S.gray_test(d["time"], d["status"], g)
    assert a.df == b.df == 1 and a.statistic == pytest.approx(b.statistic, rel=1e-10)


def test_median_of_a_curve_that_reaches_one_half():
    for n in range(2, 80, 2):
        k = S.km("Event(t, s) ~ 1", dict(t=np.arange(1.0, n + 1), s=np.ones(n, int)))
        assert float(np.ravel(k.counts["median"])[0]) == n / 2


def test_gamma_tail_at_special_arguments():
    assert lib.sc_pchisq_upper(np.inf, 2.0) == 0.0 and np.isnan(lib.sc_pchisq_upper(np.nan, 2.0)) and lib.sc_pchisq_upper(0.0, 2.0) == 1.0


def test_area_of_the_logistic_curve():
    from scipy.integrate import quad
    from scipy.special import expit
    r = np.random.default_rng(4); y = np.repeat([0, 1], 150); x = np.where(y == 1, r.normal(1.5, 4, 300), r.normal(0, 1, 300))
    n, nt = 300, 9
    t = np.arange(1, 10) / 10; Z = np.ones(n); c = np.zeros(2); s = np.zeros(1); a = np.zeros(1); it = np.zeros(1, np.int32)
    assert lib.sc_rocreg_glm(n, y.astype(np.int32), x, 1, Z, 0, 1, nt, t, 1, np.ones(1), 1, np.array([0.5]), c, s, a, it) == 0
    exact = quad(lambda u: expit(c[0] + c[1] * u) * expit(u) * expit(-u), -50, 50, epsabs=1e-14, limit=400)[0]
    assert 0 < c[1] < 1 and a[0] == pytest.approx(exact, abs=1e-13)


@pytest.mark.parametrize("scale", [1e-3, 1e-9])
def test_the_scale_of_case_weights_has_no_effect(scale):
    d = data(300, cr=False); w = np.random.default_rng(3).uniform(0.1, 2, 300); w *= 0.9 / w.mean()
    for b in ("lognormal", "weibull", "loglogistic"):
        f = [coef(S.parsurv("Event(time, status) ~ x", d, baseline=b, weights=v)) for v in (w, w * scale)]
        np.testing.assert_allclose(f[1], f[0], atol=1e-8)
    X = np.c_[np.ones(300), d["x"]].ravel(); a = d["z"].astype(np.int32)
    P = [np.zeros(600), np.zeros(600)]
    for p, v in zip(P, (w, w * scale)):
        assert lib.sc_mlogit(300, 2, X, a, 2, p, np.zeros(1, np.int32), v) == 0
    np.testing.assert_allclose(P[1], P[0], atol=1e-9)
    out = []
    for v in (w, w * scale):                                                            # balance table
        o = [np.zeros(k) for k in (1, 1, 2, 2, 2, 2, 2)]
        assert lib.sc_balance(300, 1, d["x"], a, 2, np.ones(300), P[0], *o, v) == 0
        out.append([o[0][0], o[1][0]])                                          # the standardised differences
    assert np.isfinite(out).all(); np.testing.assert_allclose(out[1], out[0], rtol=1e-10)
    m = S.cox("Event(time, status) ~ x", d)
    q = [S.assess(m, times=[1.05], weights=v).table for v in (w, w * scale)]
    for name in ("e50", "e90", "ici"):
        np.testing.assert_allclose(np.asarray(q[1][name], float), np.asarray(q[0][name], float), rtol=2e-2)


def test_frailty_with_many_events_per_cluster():
    """The scale of the baseline is maximised directly: values of the plain EM search (2294 iterations), and at the solution sum_c D_c = sum_c a_c Lambda_c."""
    r = np.random.default_rng(7); n = 3000
    g = r.integers(0, 6, n); u = r.gamma(2, 0.5, 6)[g]; x = r.normal(size=n)
    t, k = r.exponential(1 / (u * np.exp(0.5 * x))), r.exponential(2, n)
    d = dict(t=np.minimum(t, k), s=(t <= k).astype(int), x=x, g=g)
    f = S.cox("Event(t, s) ~ x + frailty(g)", d)
    b, theta = coef(f)[0], float(np.ravel(f.theta)[0])
    o = np.argsort(d["t"]); T, s, e, c = d["t"][o], d["s"][o], np.exp(b * x[o]), g[o]
    D, a = np.bincount(c, s, 6), np.ones(6)
    for _ in range(6000):                                                              # the plain EM of Klein (1992) at the estimates
        h = s / np.cumsum((a[c] * e)[::-1])[::-1]
        L = np.bincount(c, e * np.cumsum(h), 6)
        a = (1 + theta * D) / (1 + theta * L)
    from scipy.special import gammaln
    ll = np.log(h[s == 1]).sum() + (b * x[o])[s == 1].sum() + (gammaln(1 / theta + D) - gammaln(1 / theta) + D * np.log(theta) - (1 / theta + D) * np.log1p(theta * L)).sum()
    assert float(np.ravel(f.loglik)[0]) == pytest.approx(ll, abs=1e-7)
