"""Models that consist of an offset alone (cox, csc, fg), and risks of csc() at most 1. Checked against independent numpy code;
the comparison with the survival package is in the R tests (test-offset-only.R)."""
import warnings

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import survx


def make(n=200, seed=3):
    g = np.random.default_rng(seed)
    x = g.normal(size=n)
    t, c = g.exponential(np.exp(-0.7 * x)), g.exponential(2.5, n)
    s = np.where(c < t, 0, 1 + (g.random(n) < 0.4))
    time = np.minimum(t, c)
    return {"time": time, "s": s, "y": (s == 1) * 1, "x": x, "lp": 0.5 * x, "l2": -0.3 * x, "g": np.arange(n) % 3, "w": g.uniform(0.5, 2, n), "e": time * g.uniform(0, 0.5, n)}


D, AT = make(), [0.2, 0.5, 1.0]


def breslow(time, event, lp, weight=None):
    """Increments of the baseline cumulative hazard and the log partial likelihood; no ties. weight(i, t): weight of subject i in the risk set at t."""
    order = np.argsort(time)
    at, jump, ll = [], [], 0.0
    for i in order[event[order] == 1]:
        risk = (time >= time[i]) * 1.0 if weight is None else weight(time[i])
        s0 = np.sum(risk * np.exp(lp))
        at.append(time[i]), jump.append(1 / s0)
        ll += lp[i] - np.log(s0)
    return np.array(at), np.array(jump), ll


def test_cox():
    m = survx.cox("Event(time, y) ~ offset(lp)", D)
    at, dH, ll = breslow(D["time"], D["y"], D["lp"])
    assert m.loglik == pytest.approx(ll, rel=1e-12)
    H = np.array([dH[at <= t].sum() for t in AT])
    np.testing.assert_allclose(np.asarray(m.predict(D, times=AT)), np.exp(-np.outer(np.exp(D["lp"]), H)), rtol=1e-10)
    assert len(m.coef()) == 0 and len(m.to_frame()) == 0 and "No coefficients: the offset is the linear predictor" in repr(m)
    assert "offset(lp)" in survx.cox("Event(time, y, e) ~ offset(lp) + strata(g)", D, weights=D["w"]).formula()


def test_csc():
    m = survx.csc("Event(time, s) ~ 1", D, cause_offset={1: "~lp", 2: "~l2"}, product_limit=False)
    parts = [breslow(D["time"], (D["s"] == k) * 1, D[v]) for k, v in ((1, "lp"), (2, "l2"))]
    for i in range(5):
        grid = np.concatenate([p[0] for p in parts])
        dH = np.concatenate([p[1] * np.exp(D[v][i]) for p, v in zip(parts, ("lp", "l2"))])
        one, order = np.repeat([1, 0], [len(p[0]) for p in parts]), np.argsort(grid)
        grid, dH, one = grid[order], dH[order], one[order]
        F = np.cumsum(np.exp(-(np.cumsum(dH) - dH)) * dH * one)
        ref = [F[grid <= t][-1] for t in AT[:2]]
        row = {k: v[[i]] for k, v in D.items()}
        np.testing.assert_allclose(np.asarray(m.predict(row, times=AT[:2], cause=1)).ravel(), ref, rtol=1e-9)


def test_fg():
    time, s, lp = D["time"], D["s"], D["lp"]
    order = np.argsort(time)
    n = len(time)
    G = np.cumprod(1 - (s[order] == 0) / (n - np.arange(n)))          # censoring distribution, Kaplan and Meier

    def left(t):
        k = np.searchsorted(time[order], t, side="left")
        return np.where(k > 0, G[np.maximum(k - 1, 0)], 1.0)

    weight = lambda t: np.where(time >= t, 1.0, np.where(s == 2, left(t) / left(time), 0.0))
    at, dH, ll = breslow(time, (s == 1) * 1, lp, weight)
    m = survx.fg("Event(time, s) ~ offset(lp)", D)
    assert m.loglik == pytest.approx(ll, rel=1e-10)
    H = np.array([dH[at <= t].sum() for t in AT])
    np.testing.assert_allclose(np.asarray(m.predict(D, times=AT)), 1 - np.exp(-np.outer(np.exp(lp), H)), rtol=1e-9)


@pytest.mark.parametrize("fit", [survx.cox, survx.csc, survx.fg])
def test_refusals_and_functions(fit):
    y = "y" if fit is survx.cox else "s"
    m = fit(f"Event(time, {y}) ~ offset(lp)", D)
    for f in (survx.ph_test, survx.time_effects):
        with pytest.raises(survx.InvalidInputError, match="needs a model with covariates"):
            f(m)
    with pytest.raises(survx.InvalidInputError, match="at least one covariate or an offset"):
        fit(f"Event(time, {y}) ~ 1", D)
    m.plot()
    survx.assess(m, "time", y, D, times=[0.5])
    assert len(m.update("~ . + x").coef()) == (2 if fit is survx.csc else 1)


def test_risks_at_most_one():
    worst = 0.0
    for i in range(40):
        g = np.random.default_rng(i)
        d = {"time": g.exponential(size=30), "s": g.integers(1, 3, 30), "x": g.normal(size=30)}
        for limit in (True, False):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                worst = max(worst, np.asarray(survx.csc("Event(time, s) ~ x", d, product_limit=limit).predict(d, times=[1, 3, 10], cause=1)).max())
    assert worst <= 1


def test_frailty_landmark_bound():
    d = {**D, "id": np.arange(len(D["x"])) // 4}
    for fit, y in ((survx.cox, "y"), (survx.fg, "s")):
        a = fit(f"Event(time, {y}) ~ x + frailty(id)", d)
        d["b"] = a.coefficients.values[0] * d["x"]
        o = fit(f"Event(time, {y}) ~ offset(b) + frailty(id)", d)
        assert o.loglik == pytest.approx(a.loglik, rel=1e-9) and o.theta == pytest.approx(a.theta, rel=1e-5, abs=1e-7)
        assert "Offset: offset(b)" in repr(o) and "The model has no covariates." in repr(o)
    d["ev"] = d.pop("s")
    lm = lambda rhs: survx.landmark(f"Event(time, ev) ~ {rhs}", d, landmarks=[0.1, 0.2], horizon=1, model="csc")
    np.testing.assert_allclose(np.asarray(lm("x + offset(lp)").predict(d, 0.2)), np.asarray(lm("x").predict(d, 0.2)), rtol=1e-7)
    assert "No coefficients" in repr(lm("offset(lp)"))
    a = survx.csc("Event(time, ev) ~ x", d)
    d["b1"], d["b2"] = (m.coefficients.values[0] * d["x"] for m in a.models.values())
    o = survx.csc("Event(time, ev) ~ 1", d, cause_offset={1: "~b1", 2: "~b2"})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        np.testing.assert_array_equal(*(survx.predictive_bound(m, d, "time", "ev", horizon=1.0).bound for m in (a, o)))
    assert len(o.simulate(newdata=d, rng=1)) > 0

