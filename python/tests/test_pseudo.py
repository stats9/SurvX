"""pseudo_glm(): the pseudo-observations, the estimating equation and the variance against independent numpy code, hard data, refusals and the figure."""
import copy
import pickle

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx
from reference import aj_cif

TWO = "Event(time, status) ~ x + z"
LINKS = ("identity", "log", "cloglog", "logit")


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def sample(n=140, seed=4, digits=None):
    g = np.random.default_rng(seed)
    x, z = g.normal(size=n), g.integers(0, 2, n).astype(float)
    a, b, c = g.exponential(3 * np.exp(-0.4 * x)), g.exponential(6, n), g.exponential(8, n)
    time = np.minimum(np.minimum(a, b), c)
    status = np.where(time == c, 0, np.where(time == a, 1, 2))
    return {"time": time if digits is None else np.maximum(np.round(time, digits), 0.1), "status": status, "x": x, "z": z, "w": g.uniform(0.5, 2, n), "id": np.arange(n) % 35,
            "arm": np.array(["control", "new", "other"])[np.arange(n) % 3], "o": g.normal(size=n) / 20}


def measure(time, status, type, cause, t):
    """Aalen-Johansen or Kaplan-Meier at t, or the area up to t, from the definition."""
    seen = np.unique(time[(status != 0) & (time <= t)])
    if type in ("cuminc", "rmtl"):
        value = lambda u: aj_cif(time, status, cause, u)
    else:
        def value(u):
            s = 1.0
            for k in seen[seen <= u]:
                s *= 1 - ((time == k) & (status != 0)).sum() / (time >= k).sum()
            return s
    if type in ("cuminc", "survival"):
        return value(t)
    at = np.r_[0, seen[seen < t], t]
    return sum((b - a) * value(a) for a, b in zip(at, at[1:]))


@pytest.mark.parametrize("type", ["cuminc", "survival", "rmst", "rmtl"])
@pytest.mark.parametrize("digits", [None, 0])
def test_the_pseudo_observations_are_the_jackknife(type, digits):
    d = sample(45, digits=digits)
    f = survx.pseudo_glm(TWO, d, times=[1, 2.5], type=type)
    n = len(d["time"])
    for j, t in enumerate((1, 2.5)):
        full = measure(d["time"], d["status"], type, 1, t)
        own = [n * full - (n - 1) * measure(np.delete(d["time"], i), np.delete(d["status"], i), type, 1, t) for i in range(n)]
        assert np.allclose(f.theta.values[:, j], own, rtol=0, atol=1e-11) and abs(f.estimate.values[j] - full) < 1e-13


def mean(link, e):
    return {"identity": lambda: (e, np.ones(len(e))), "log": lambda: (np.exp(e), np.exp(e)), "cloglog": lambda: (-np.expm1(-np.exp(e)), np.exp(e - np.exp(e))),
            "logit": lambda: (1 / (1 + np.exp(-e)), np.exp(-e) / (1 + np.exp(-e)) ** 2)}[link]()


@pytest.mark.parametrize("link", LINKS)
def test_the_root_of_the_estimating_equation_and_its_sandwich(link):
    d = sample()
    f = survx.pseudo_glm(TWO + " + offset(o) + cluster(id)", d, times=[1, 2.5], link=link, weights=d["w"])
    n = len(d["time"])
    X = np.column_stack([np.tile([1.0, 0], n), np.tile([0, 1.0], n), np.repeat(d["x"], 2), np.repeat(d["z"], 2)])
    assert np.array_equal(f.model_matrix().values, X) and f.coef().names == ["time=1.0", "time=2.5", "x", "z"]
    m, dm = mean(link, X @ f.coef().values + np.repeat(d["o"], 2))
    w = np.repeat(d["w"], 2)
    U = X * (w * dm * (f.theta.values.reshape(-1) - m))[:, None]
    assert np.abs(U.sum(0)).max() < 1e-9
    A = np.linalg.inv((X * (w * dm ** 2)[:, None]).T @ X)
    G = np.column_stack([np.bincount(np.repeat(d["id"], 2), u) for u in U.T])
    assert np.allclose(f.vcov().values, A @ G.T @ G @ A, rtol=1e-9, atol=0)
    assert np.allclose(f.predict().values.reshape(-1), m, rtol=1e-12)


def test_with_complete_data_the_identity_link_is_least_squares_on_the_indicator():
    g = np.random.default_rng(7)
    x, t = g.normal(size=80), g.exponential(2, 80)
    f = survx.pseudo_glm("Event(time) ~ x", {"time": t, "x": x}, times=2)
    X, y = np.column_stack([np.ones(80), x]), (t <= 2).astype(float)
    assert np.allclose(f.theta.values[:, 0], y, atol=1e-13) and np.allclose(f.coef().values, np.linalg.lstsq(X, y, rcond=None)[0], atol=1e-12)
    s = survx.pseudo_glm("Event(time) ~ x", {"time": t, "x": x}, times=2, type="survival")
    assert np.allclose(s.coef()["x"], -f.coef()["x"], atol=1e-12)


@pytest.mark.parametrize("type,cause", [("cuminc", 1), ("survival", 1), ("rmst", 1), ("rmtl", 2)])
def test_the_corrected_variance_is_the_numerical_second_order_influence(type, cause):
    """Overgaard, Parner and Pedersen (2017): for the identity link and one time the estimate is linear in the pseudo-observations, and its influence
    of subject i is A x_i e_i plus the mean over j of A x_j times the second-order influence of the pair (i, j), here from differences of the estimate
    with two case weights (mixed differences of the functional)."""
    d = sample(40)
    t, s, n = d["time"], d["status"], 40
    kind = {"cuminc": 0, "survival": 1, "rmst": 2, "rmtl": 3}[type]

    def functional(w):
        """The estimate with case weights: product-limit on weighted counts."""
        S, F, area, last = 1.0, 0.0, 0.0, 0.0
        for u in np.unique(t[(s != 0) & (t <= 2.5)]):
            area += (u - last) * (S if kind == 2 else F)
            r = w[t >= u].sum()
            F += S * w[(t == u) & (s == cause)].sum() / r
            S *= 1 - w[(t == u) & (s != 0)].sum() / r
            last = u
        return {0: F, 1: S, 2: area + (2.5 - last) * S, 3: area + (2.5 - last) * F}[kind]
    h, one, E = 1e-3, np.ones(n), np.eye(n)
    up, down = np.array([functional(one + h * E[i]) for i in range(n)]), np.array([functional(one - h * E[i]) for i in range(n)])
    first = n * (up - down) / (2 * h)
    second = np.empty((n, n))
    for i in range(n):
        for j in range(i, n):
            v = [functional(one + h * (a * E[i] + b * E[j])) for a, b in ((1, 1), (1, -1), (-1, 1), (-1, -1))]
            second[i, j] = second[j, i] = n * n * (v[0] - v[1] - v[2] + v[3]) / (4 * h * h)
    second += first[:, None] + first[None, :]             # weights that do not add up to n: from raw weights to a mixture of distributions
    f = survx.pseudo_glm("Event(time, status) ~ x", d, times=2.5, type=type, cause=cause, variance="corrected")
    X = np.column_stack([np.ones(n), d["x"]])
    A = np.linalg.inv(X.T @ X)
    b = f.coef().values
    e = functional(one) + first - X @ b
    H = X * e[:, None] + second.T @ X / n
    got = f.vcov().values
    assert np.allclose(got, A @ (H.T @ H) @ A, rtol=0.02, atol=0)
    assert abs(got[1, 1] / f.vcov_robust.values[1, 1] - 1) > 1e-4


@pytest.mark.parametrize("link", LINKS)
@pytest.mark.parametrize("times", [1, [0.5, 1, 2]])
@pytest.mark.parametrize("variance", ["robust", "corrected"])
def test_the_origin_and_the_scale_of_a_covariate_do_not_matter(link, times, variance):
    d = sample()
    f, k = survx.pseudo_glm("Event(time, status) ~ x + o", d, times=times, link=link, variance=variance), np.size(times)
    for a, b in ((1, 1e6), (1e8, 0), (1e-8, 0)):
        g = survx.pseudo_glm("Event(time, status) ~ x + o", {**d, "x": a * d["x"] + b}, times=times, link=link, variance=variance)
        assert g.converged and np.isclose(g.coef()["x"] * a, f.coef()["x"], rtol=1e-6)
        assert np.isclose(np.sqrt(g.vcov().values[k, k]) * a, np.sqrt(f.vcov().values[k, k]), rtol=1e-6) and np.allclose(g.predict().values, f.predict().values, atol=1e-7)


def test_weights_offset_missing_rows_and_the_unit_of_time():
    d = sample()
    fit = lambda q=d, rhs="x + z", **k: survx.pseudo_glm(f"Event(time, status) ~ {rhs}", q, **{"times": 2, "link": "cloglog", **k})
    f = fit()
    assert np.allclose(fit(weights=np.full(140, 3.0)).coef().values, f.coef().values, atol=1e-10)
    assert np.allclose(fit({**d, "two": np.full(140, 2.0)}, "x + z + offset(two)").coef().values + [2, 0, 0], f.coef().values, atol=1e-9)
    assert np.allclose(fit({**d, "time": 1e6 * d["time"]}, times=2e6).coef().values, f.coef().values, atol=1e-9)
    hole = np.where(np.arange(140) < 20, np.nan, d["x"])
    keep = {k: v[20:] for k, v in d.items()}
    m = fit({**d, "x": hole}, weights=d["w"])
    assert m.n == 120 and np.allclose(m.coef().values, fit(keep, weights=d["w"][20:]).coef().values, atol=1e-12)


def test_predictions_and_new_data():
    d = sample()
    f = survx.pseudo_glm("Event(time, status) ~ x + arm + offset(o)", d, times=[1, 2], link="logit")
    new = {"x": [0, 1, np.nan], "arm": ["new", "other", "new"], "o": [0, 0.1, 0]}
    p, lp = f.predict(new).values, f.predict(new, type="lp").values
    assert np.isnan(p[2]).all() and np.allclose(p[:2], 1 / (1 + np.exp(-lp[:2]))) and f.predict(new).columns == ["1", "2"]
    assert np.array_equal(f.predict(new, times=2).values[:2, 0], p[:2, 1]) and np.array_equal(f.predict(new, times=[2, 1]).values[:2], p[:2, ::-1])
    c = f.coef()
    assert np.isclose(lp[1, 1], c["time=2"] + c["x"] + c["armother"] + 0.1)
    for bad, what in ((dict(times=3), "among the times"), (dict(cause=2), "cause"), (dict(type="risk"), "type must be one of"), (dict(times="a"), "times must be numbers")):
        with pytest.raises(survx.SurvXError, match=what):
            f.predict(new, **bad)
    with pytest.raises(survx.SurvXError, match="arm"):
        f.predict({**new, "arm": ["new", "none", "new"]})


def test_refusals():
    d = sample()
    fit = lambda rhs="x", lhs="Event(time, status)", **k: survx.pseudo_glm(f"{lhs} ~ {rhs}", {**d, "none": np.zeros(140, int), "dup": 2 * d["x"], "entry": d["time"] / 2}, **{"times": 1, **k})
    for args, what in ((dict(times=-1), "times must be"), (dict(times=[]), "times must be"), (dict(times=np.inf), "times must be"), (dict(max_iter=0), "max_iter"), (dict(cause=2.5), "cause must be"),
                       (dict(cause=7), "no event of cause 7 up to time 1"), (dict(type="rmst", link="logit"), "needs a measure"), (dict(rhs="x + strata(z)"), r"strata\(\) is not available"),
                       (dict(rhs="x + dup"), "dup"), (dict(rhs="x + frailty(id)"), "frailty"), (dict(lhs="Event(time, status, entry)"), "delayed entry"), (dict(lhs="Event(time, none)"), "no event"),
                       (dict(weights=-d["w"]), "weights"), (dict(times=1e-9, type="survival"), "no event up to time")):
        with pytest.raises(survx.SurvXError, match=what):
            fit(**args)
    assert issubclass(survx.NoEventsError, survx.SurvXError)
    f = fit()
    for name, what in (("logLik", "no likelihood"), ("AIC", "no likelihood"), ("BIC", "no likelihood"), ("residuals", "fit.theta"), ("simulate", "event times"), ("anova", "no likelihood")):
        with pytest.raises(survx.UndefinedMethodError, match=what):
            f.anova(f) if name == "anova" else getattr(f, name)()


def test_methods_of_the_fit():
    d = sample()
    f = survx.pseudo_glm(TWO, d, times=[1, 2], link="log", cause=2)
    text = repr(f)
    for line in ("Pseudo-observation regression of the cumulative incidence of cause 2 (log link)", "times: 1, 2", "robust sandwich over subjects", "log ratio of the cumulative incidence", "Andersen, Klein"):
        assert line in text
    e = survx.estimates(f)
    assert e["role"].tolist() == ["intercept", "intercept", "beta", "beta"] and np.isnan(e["exp_estimate"][:2]).all() and np.allclose(e["exp_estimate"][2:], np.exp(f.coef().values[2:]))
    assert f.update("~ . - z").coef().names == ["time=1", "time=2", "x"] and f.update(times=1).coef().names == ["(Intercept)", "x", "z"]
    for g in (copy.deepcopy(f), pickle.loads(pickle.dumps(f))):
        assert repr(g) == text and np.array_equal(g.predict().values, f.predict().values)
    assert "One intercept per time" in repr(f.summary()) and f.nobs() == 140 and f.formula() == TWO


def test_the_figure():
    d = sample()
    f = survx.pseudo_glm("Event(time, status) ~ x + arm", d, times=2)
    fig = f.plot(level=0.9)
    p, e = fig.plot_data(), survx.estimates(f, level=0.9)
    assert np.array_equal(p["estimate"], e["estimate"][1:]) and np.array_equal(p["lower"], e["lower"][1:]) and fig.ax.get_xscale() == "linear"
    assert fig.texts["xlab"].get_text() == "difference in the cumulative incidence" and "90%" in fig.texts["subtitle"].get_text()
    with pytest.raises(survx.InvalidInputError, match="identity"):
        f.plot(xscale="log")
    g = f.update(link="log").plot(title="Relapse", subtitle=None, interval=False, reference=False, col="k")
    assert np.allclose(g.plot_data()["estimate"], np.exp(f.update(link="log").coef().values[1:])) and not g.bands and g.ax.get_xscale() == "log" and "subtitle" not in g.texts
    with pytest.raises(survx.InvalidInputError, match="no covariate effect"):
        survx.pseudo_glm("Event(time, status) ~ 1", d, times=2).plot()
