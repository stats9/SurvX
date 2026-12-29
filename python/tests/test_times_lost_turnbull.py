"""rmtl(), rmtl_test(), fixed_time_test() and turnbull(): against independent code, behaviour of the results, and the figures."""
import copy
import pickle

import matplotlib
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx
from plot_checks import check

FORMULA = "Event(time, status) ~ arm"


def data(n=200, G=2, names=None, seed=3):
    r = np.random.default_rng(seed)
    g = np.arange(n) % G
    t1, t2, c = r.exponential(1 / (0.12 * (1 + 0.5 * g))), r.exponential(8, n), r.uniform(1, 12, n)
    t = np.minimum.reduce([t1, t2, c])
    seen, names = t1 < c, np.array(names or list("ABCDEFGH")[:G], dtype=object)
    return {"time": t, "status": np.where(t == c, 0, np.where(t1 < t2, 1, 2)), "arm": names[g], "entry": np.where(np.arange(n) % 4 < 2, 0, np.minimum(r.uniform(0, 3, n), 0.7 * t)),
            "L": np.where(seen, np.floor(t1), c), "R": np.where(seen, np.floor(t1) + 1, np.inf), "exact": np.minimum(t1, c), "to": np.where(seen, t1, np.inf), "one": seen.astype(int)}


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def curve(t, s, cause, tau):
    """Aalen-Johansen steps of one group by hand: times, incidences and their area up to tau."""
    S, F, area, last = 1.0, 0.0, 0.0, 0.0
    for u in np.unique(t[(s > 0) & (t <= tau)]):
        Y = (t >= u).sum()
        area += F * (u - last)
        F, S, last = F + S * ((t == u) & (s == cause)).sum() / Y, S * (1 - ((t == u) & (s > 0)).sum() / Y), u
    return F, area + F * (tau - last)


@pytest.mark.parametrize("cause", [1, 2])
def test_area_by_hand_and_its_standard_error_by_the_jackknife(cause):
    d, tau = data(), 5.0
    fit = survx.rmtl(FORMULA, d, tau=tau, cause=cause)
    for i, g in enumerate("AB"):
        t, s = d["time"][d["arm"] == g], d["status"][d["arm"] == g]
        assert fit.estimates["rmtl"][i] == pytest.approx(curve(t, s, cause, tau)[1], rel=1e-12)
        left = np.array([curve(np.delete(t, j), np.delete(s, j), cause, tau)[1] for j in range(len(t))])
        assert fit.estimates["se"][i] == pytest.approx(np.sqrt((len(t) - 1) * left.var()), rel=0.05)
    k, e = fit.contrasts, fit.estimates
    assert k["difference"][0] == pytest.approx(e["rmtl"][1] - e["rmtl"][0], rel=1e-13)
    assert k["se_difference"][0] == pytest.approx(np.hypot(*e["se"]), rel=1e-13)
    assert k["ratio"][0] == pytest.approx(e["rmtl"][1] / e["rmtl"][0], rel=1e-13)


def test_times_lost_and_the_restricted_mean_add_up_to_the_horizon():
    d = data()
    lost = sum(survx.rmtl(FORMULA, d, tau=[2, 6], cause=c).estimates["rmtl"] for c in (1, 2))
    free = {g: [curve(t, np.where(s > 0, 1, 0), 1, tau)[1] for tau in (2, 6)] for g in "AB" for t, s in [(d["time"][d["arm"] == g], d["status"][d["arm"] == g])]}
    np.testing.assert_allclose(lost, [free[g][j] for j in (0, 1) for g in "AB"], rtol=1e-12)


def test_joint_test_and_simultaneous_limits_by_hand():
    d = data()
    fit, t = survx.rmtl(FORMULA, d, tau=[2, 4, 6]), survx.rmtl_test(FORMULA, d, tau=[2, 4, 6], B=20000, rng=1)
    cov = sum(c.values for c in fit.covariance.values())
    dif = fit.contrasts["difference"]
    assert t["statistic"] == pytest.approx(dif @ np.linalg.solve(cov, dif), rel=1e-9)
    z = np.random.default_rng(2).multivariate_normal(np.zeros(3), cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov))), 200000)
    assert t["max_z"]["critical"] == pytest.approx(np.quantile(np.abs(z).max(axis=1), 0.95), rel=0.02)
    assert (t["max_z"]["lower"] < fit.contrasts["lower_difference"]).all()
    one = survx.rmtl_test(FORMULA, d, tau=4)
    assert one["statistic"] == pytest.approx(dif[1] / np.sqrt(cov[1, 1]), rel=1e-12) and one["p.value"] == pytest.approx(fit.contrasts["p_difference"][1], rel=1e-12)


def test_covariance_of_the_estimates():
    fit = survx.rmtl(FORMULA, data(), tau=[2, 4])
    v = fit.vcov()
    np.testing.assert_allclose(np.sqrt(np.diag(v)), fit.estimates["se"], rtol=1e-12)
    assert v["A, tau = 2", "B, tau = 2"] == 0 and v["A, tau = 2", "A, tau = 4"] > 0
    assert (np.asarray(v) == np.asarray(v).T).all() and v.shape == (4, 4) and v == copy.deepcopy(v)


def test_fixed_time_test_by_hand():
    d = data(G=3)
    r = survx.fixed_time_test(d["time"], d["status"], d["arm"], t0=4)
    e = r["estimates"]
    F = [curve(d["time"][d["arm"] == g], d["status"][d["arm"] == g], 1, 4)[0] for g in "ABC"]
    np.testing.assert_allclose(e["cif.1"], F, rtol=1e-12)
    C = np.array([[1, -1, 0], [1, 0, -1]])
    x = C @ e["cif.1"]
    assert r["df"] == 2 and r["statistic"] == pytest.approx(x @ np.linalg.solve(C @ np.diag(e["se"] ** 2) @ C.T, x), rel=1e-10)
    assert e["at_risk"].tolist() == [((d["time"] >= 4) & (d["arm"] == g)).sum() for g in "ABC"]
    fit = survx.aj(FORMULA, d)
    np.testing.assert_allclose(fit.predict(times=4)["cif.1"], e["cif.1"], rtol=1e-13)


def test_turnbull_is_kaplan_meier_without_intervals():
    d = data()
    a, k = survx.turnbull("Interval(exact, to) ~ arm", d, B=0), survx.km("Event(exact, one) ~ arm", d)
    at = [1, 3, 5, 7]
    np.testing.assert_allclose(a.predict(at)["survival"], k.predict(times=at)["surv"], atol=1e-8)


def test_turnbull_satisfies_the_self_consistency_equations():
    d = data(80)
    f = survx.turnbull("Interval(L, R) ~ 1", d, B=0).fits["all"]
    inside = (f.left[None] >= d["L"][:, None]) & (f.right[None] <= d["R"][:, None])        # which innermost intervals a subject allows
    P = inside @ f.probability
    np.testing.assert_allclose((inside * f.probability / P[:, None]).mean(axis=0), f.probability, atol=1e-7)
    assert f.probability.sum() == pytest.approx(1, abs=1e-12) and f.loglik == pytest.approx(np.log(P).sum(), rel=1e-10)
    assert ((inside / P[:, None]).mean(axis=0) <= 1 + 1e-6).all()


def test_random_numbers_are_repeatable_and_required():
    d = data(60)
    for call in (lambda rng: survx.rmtl(FORMULA, d, tau=[2, 4], band="simultaneous", B=200, rng=rng), lambda rng: survx.rmtl_test(FORMULA, d, tau=[2, 4], B=200, rng=rng),
                 lambda rng: survx.turnbull("Interval(L, R) ~ arm", d, B=20, rng=rng)):
        assert repr(call(7)) == repr(call(7))
        call(np.random.default_rng(1))
        with pytest.raises(survx.InvalidTypeError, match="rng is required"):
            call(None)
    survx.rmtl(FORMULA, d, tau=3, band="simultaneous")               # one horizon: nothing is drawn


def test_results_are_fixed_copied_and_pickled():
    d = data(60)
    for f in (survx.rmtl(FORMULA, d, tau=[2, 4]), survx.turnbull("Interval(L, R) ~ arm", d, B=20, rng=1)):
        for g in (copy.deepcopy(f), pickle.loads(pickle.dumps(f))):
            assert repr(g) == repr(f)
        with pytest.raises(AttributeError, match="cannot be changed"):
            f.level = 0.5
        assert "<pre>" in f._repr_html_()


def test_frames():
    pytest.importorskip("pandas")
    d = data(60)
    fit = survx.turnbull("Interval(L, R) ~ arm", d, B=0)
    assert list(fit.to_frame().columns) == ["group", "time", "survival", "lower", "upper", "bound_low", "bound_high"]
    assert list(fit.to_frame("intervals").columns) == ["group", "left", "right", "probability"] and len(fit.to_frame("test")) == 2
    assert survx.turnbull("Interval(L, R) ~ 1", d, B=0).to_frame("test") is None
    r = survx.rmtl(FORMULA, d, tau=[2, 4])
    assert len(r.to_frame()) == 4 and r.vcov().to_frame().shape == (4, 4) and r.summary().tables["contrasts"].to_frame().shape[0] == 2


LONG = ["Standard chemotherapy with dose reduction", "Immunotherapy and radiotherapy, both arms", "X"]
FIGURES = {
    "rmtl one group": lambda **k: survx.rmtl("Event(time, status) ~ 1", data(), tau=[2, 4, 6]).plot(**k),
    "rmtl two groups": lambda **k: survx.rmtl(FORMULA, data(), tau=range(1, 7), band="simultaneous", B=500, rng=1).plot(**k),
    "rmtl long names": lambda **k: survx.rmtl(FORMULA, data(300, 3, LONG), tau=[1, 3, 5, 7]).plot(title="Time lost to relapse", caption="Cause 2 competes.", **k),
    "rmtl curve": lambda **k: survx.rmtl(FORMULA, data(), tau=np.arange(0.25, 8, 0.25)).plot(**k),
    "rmtl one horizon, five groups": lambda **k: survx.rmtl(FORMULA, data(600, 5), tau=5).plot(**k),
    "turnbull one group": lambda **k: survx.turnbull("Interval(L, R) ~ 1", data(), B=50, rng=1).plot(**k),
    "turnbull two groups": lambda **k: survx.turnbull("Interval(L, R) ~ arm", data(), B=50, rng=1).plot(**k),
    "turnbull long names": lambda **k: survx.turnbull("Interval(L, R) ~ arm", data(300, 3, LONG), B=0).plot(title="Time to progression", caption="Visits every unit of time.", **k),
    "turnbull five groups": lambda **k: survx.turnbull("Interval(L, R) ~ arm", data(600, 5), B=0).plot(yscale="percent", **k),
    "turnbull small": lambda **k: survx.turnbull("Interval(L, R) ~ arm", data(14), B=50, rng=1).plot(labels={"A": "Placebo"}, **k),
}


@pytest.mark.parametrize("name", FIGURES)
def test_figures_have_no_fault(name):
    check(FIGURES[name])


@pytest.mark.parametrize("name", ["rmtl long names", "turnbull long names"])
def test_figures_in_one_column(name):
    check(lambda **k: FIGURES[name](figsize=(3.35, 3.4), style={"font.size": 7}, **k))


def test_layers_of_the_figures():
    fit = survx.rmtl(FORMULA, data(), tau=[2, 4])
    assert len(fit.plot().bands) == 2 and not fit.plot(interval=False).bands
    assert "intervals" not in fit.plot(interval=False).texts["subtitle"].get_text()
    tb = survx.turnbull("Interval(L, R) ~ arm", data(), B=20, rng=1)
    assert len(tb.plot().bands) == 2 and not tb.plot(conf_int=False).bands and "arm = A" in tb.plot().lines
    assert not survx.turnbull("Interval(L, R) ~ arm", data(), B=0).plot(conf_int=True).bands
    with pytest.raises(survx.InvalidTypeError, match="conf_int"):
        tb.plot(conf_int="yes")


def test_equal_intervals_count_as_their_number():
    """The estimate from subjects with equal intervals satisfies the conditions of Gentleman and Geyer (1994) written out for every subject."""
    r = np.random.default_rng(8)
    t = np.floor(r.weibull(1.3, 600) * 6)
    d = pd.DataFrame({"l": t, "r": np.where(r.uniform(size=600) < 0.7, t + 1 + r.integers(0, 2, 600), np.inf)})
    f = survx.turnbull("Interval(l, r) ~ 1", d, B=0).fits["all"]
    cover = np.array([[a <= k <= b for k in range(len(f.probability))] for a, b in zip(f.first, f.last)])
    P = cover @ f.probability
    assert abs(np.log(P).sum() - f.loglik) < 1e-8 and (cover / P[:, None]).sum(axis=0).max() / len(P) - 1 < 1e-7 and f.converged
