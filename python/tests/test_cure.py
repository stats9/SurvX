"""cure() against independent numpy code: the likelihoods of the mixture and of the non-mixture model written out from their definitions, the sandwich variance,
the delta method, and what the figure and the objects must do. The comparison with R is in test_golden_p3_cure.py."""
import copy
import pickle

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx


def make(n=600, seed=4):
    g = np.random.default_rng(seed)
    x, z = np.round(g.normal(size=n), 3), g.integers(0, 2, n)
    never = g.uniform(size=n) < 1 / (1 + np.exp(0.7 - 0.8 * z))
    t = np.where(never, np.inf, 2 * (g.exponential(size=n) * np.exp(-0.5 * x)) ** (1 / 1.4))
    c = g.uniform(1, 10, n)
    time = np.minimum(t, c)
    return {"time": time, "status": (t <= c).astype(int), "x": x, "z": z, "id": np.arange(n) // 5, "entry": np.where(np.arange(n) % 3 == 0, 0.3 * time, 0.0),
            "w": np.tile([1.0, 2.0, 0.5, 1.5], n // 4)}


D, F = make(), "Event(time, status) ~ x"
expit = lambda v: 1 / (1 + np.exp(-v))


def latency(dist, t, u, s):
    """log hazard and cumulative hazard of the uncured: Weibull and Gompertz proportional hazards."""
    if dist == "weibull":
        return u + s + (np.exp(s) - 1) * np.log(t), np.exp(u) * t ** np.exp(s)
    return u + s * t, np.exp(u) * np.expm1(s * t) / s


def population(th, dist, mixture, t, x, z):
    """Survival and density of the population."""
    h, H = latency(dist, t, th[0] + th[1] * x, th[2])
    pi, S = expit(th[3] + th[4] * z), np.exp(-H)
    f = np.exp(h) * S
    if mixture:
        return pi + (1 - pi) * S, (1 - pi) * f
    return pi ** (1 - S), -np.log(pi) * f * pi ** (1 - S)


def loglik(th, dist, mixture, d=D, w=1.0, entry=False, each=False):
    S, f = population(th, dist, mixture, d["time"], d["x"], d["z"])
    out = np.log(np.where(d["status"] == 1, f, S))
    if entry:
        with np.errstate(divide="ignore", invalid="ignore"):
            out = out - np.where(d["entry"] > 0, np.log(population(th, dist, mixture, np.maximum(d["entry"], 1e-300), d["x"], d["z"])[0]), 0)
    return w * out if each else np.sum(w * out)


def central(fn, th, h=1e-5):
    return np.array([(np.asarray(fn(th + e)) - np.asarray(fn(th - e))) / (2 * h) for e in h * np.eye(len(th))])


@pytest.mark.parametrize("dist", ["weibull", "gompertz"])
@pytest.mark.parametrize("kind", ["mixture", "nonmixture"])
@pytest.mark.parametrize("extra", ["", "entry", "weights"])
def test_the_fit_maximises_the_likelihood(dist, kind, extra):
    f = survx.cure("Event(time, status, entry) ~ x" if extra == "entry" else F, D, cure="~ z", baseline=dist, type=kind, weights=D["w"] if extra == "weights" else None)
    value = lambda th: loglik(th, dist, kind == "mixture", w=D["w"] if extra == "weights" else 1.0, entry=extra == "entry")
    th = np.asarray(f.coef())
    assert f.converged and f.flags == 0
    np.testing.assert_allclose(f.loglik, value(th), rtol=1e-11)
    assert np.abs(central(value, th)).max() < 1e-3
    information = -central(lambda v: central(value, v, 1e-4), th, 1e-4)
    np.testing.assert_allclose(f.vcov_model.values, np.linalg.inv(information), rtol=1e-4, atol=1e-7)


@pytest.mark.parametrize("kind", ["mixture", "nonmixture"])
@pytest.mark.parametrize("cluster", [False, True])
def test_the_robust_variance_is_the_sandwich_of_the_scores(kind, cluster):
    f = survx.cure(F + (" + cluster(id)" if cluster else ""), D, cure="~ z", type=kind, robust=True, weights=D["w"])
    U = central(lambda v: loglik(v, "weibull", kind == "mixture", w=D["w"], each=True), np.asarray(f.coef())).T
    if cluster:
        U = np.array([U[D["id"] == k].sum(axis=0) for k in np.unique(D["id"])])
    V = f.vcov_model.values
    np.testing.assert_allclose(f.vcov().values, V @ U.T @ U @ V, rtol=1e-5)


@pytest.mark.parametrize("kind", ["mixture", "nonmixture"])
def test_predictions_follow_the_formula_and_the_delta_method(kind):
    f, mix = survx.cure(F, D, cure="~ z", type=kind), kind == "mixture"
    new, at = {"x": np.array([-1.0, 0.7]), "z": np.array([0, 1])}, np.array([0.5, 3.0])
    th, V = np.asarray(f.coef()), f.vcov().values

    def curve(what, v):
        S, dens = np.array([population(v, "weibull", mix, at, a, b) for a, b in zip(new["x"], new["z"])]).transpose(1, 0, 2)
        Su = np.array([np.exp(-latency("weibull", at, v[0] + v[1] * a, v[2])[1]) for a in new["x"]])
        return {"survival": S, "hazard": dens / S, "cumhaz": -np.log(S), "uncured": Su}[what]
    for what in ("survival", "hazard", "cumhaz", "uncured"):
        p = f.predict(new, times=at, type=what, se=True)
        np.testing.assert_allclose(np.asarray(p["est"]), curve(what, th), rtol=1e-10)
        J = central(lambda v: curve(what, v), th).reshape(len(th), -1)
        np.testing.assert_allclose(np.asarray(p["se"]).reshape(-1), np.sqrt(np.einsum("ij,ik,kj->j", J, V, J)), rtol=1e-5)
    p = f.predict(new, type="cured", se=True)
    own = lambda v: expit(v[3] + v[4] * new["z"])
    np.testing.assert_allclose(np.asarray(p["est"]).reshape(-1), own(th), rtol=1e-12)
    J = central(own, th)
    np.testing.assert_allclose(np.asarray(p["se"]).reshape(-1), np.sqrt(np.einsum("ij,ik,kj->j", J, V, J)), rtol=1e-6)
    far = np.asarray(f.predict(new, times=[0, np.inf]))
    np.testing.assert_allclose(far, np.c_[np.ones(2), own(th)], rtol=1e-12)          # 1 at time 0, the cured fraction in the limit
    mean = np.asarray(f.predict(times=at, average=True)).reshape(-1)
    np.testing.assert_allclose(mean, np.asarray(f.predict(times=at)).mean(axis=0), rtol=1e-12)


def test_the_limits_of_the_hazard():
    e = survx.cure(F, D, baseline="exponential")
    th = np.asarray(e.coef())
    np.testing.assert_allclose(np.asarray(e.predict({"x": [0.0]}, times=[0, np.inf], type="hazard"))[0], [(1 - expit(th[2])) * np.exp(th[0]), 0], rtol=1e-12)


def test_weights_are_repeated_rows():
    twice = np.where(np.arange(len(D["x"])) % 4 == 0, 2, 1)
    long = {k: np.repeat(v, twice) for k, v in D.items()}
    for kind in ("mixture", "nonmixture"):
        a, b = survx.cure(F, D, cure="~ z", type=kind, weights=twice), survx.cure(F, long, cure="~ z", type=kind)
        np.testing.assert_allclose(a.coef(), b.coef(), atol=1e-8)
        np.testing.assert_allclose(a.vcov().values, b.vcov().values, rtol=1e-6)


@pytest.mark.parametrize("dist", ["weibull", "gompertz", "lognormal", "gengamma"])
def test_units_of_time_and_covariates_change_nothing(dist):
    base = survx.cure(F, D, cure="~ z", baseline=dist)
    events = D["status"].sum()
    for c in (1e-9, 1e9):
        f = survx.cure(F, {**D, "time": D["time"] * c}, cure="~ z", baseline=dist)
        np.testing.assert_allclose(f.loglik, base.loglik - events * np.log(c), rtol=1e-10)
        np.testing.assert_allclose([f.coef()["x"], f.coef()["cure: z"]], [base.coef()["x"], base.coef()["cure: z"]], rtol=1e-4)
    for new in ({"x": D["x"] + 1e6, "z": D["z"] + 1e6}, {"x": D["x"] * 1e8}):
        f = survx.cure(F, {**D, **new}, cure="~ z", baseline=dist)
        np.testing.assert_allclose(f.loglik, base.loglik, rtol=1e-10)
        np.testing.assert_allclose(f.coef()["cure: z"], base.coef()["cure: z"], rtol=1e-4)


def test_nearly_collinear_covariates_are_fitted_and_collinear_ones_refused():
    noise = np.random.default_rng(2).normal(size=len(D["x"]))
    a = survx.cure(F + " + v", {**D, "v": noise}, cure="~ z")
    b = survx.cure(F + " + v", {**D, "v": D["x"] + 1e-5 * noise}, cure="~ z")
    np.testing.assert_allclose(b.loglik, a.loglik, rtol=1e-10)
    np.testing.assert_allclose(b.coef()["v"], a.coef()["v"] * 1e5, rtol=1e-4)
    for own in ({"formula": F + " + v", "cure": None}, {"formula": F, "cure": "~ x + v"}):
        with pytest.raises(survx.SurvXError, match="v"):
            survx.cure(own["formula"], {**D, "v": 2 * D["x"]}, cure=own["cure"])


def test_a_large_sample_reaches_the_maximum_found_from_other_starts():
    """The distant starting values are searched in a subsample of a large sample; no maximum may be lost."""
    d = make(6000, seed=9)
    f = survx.cure(F, d, cure="~ z")
    th = np.asarray(f.coef())
    np.testing.assert_allclose(f.loglik, loglik(th, "weibull", True, d), rtol=1e-11)
    for a, b in ((-6, -2), (-6, 2), (0, 2), (0, -2)):
        g = survx.cure(F, d, cure="~ z", init=np.r_[th[:3], a, b])
        assert not g.converged or g.loglik <= f.loglik + 1e-6


def test_a_cured_fraction_without_information_is_reported():
    d = {**D, "time": np.minimum(D["time"], 0.7), "status": np.where(D["time"] < 0.7, D["status"], 0)}
    f = survx.cure(F, d, cure="~ z")                                                 # no plateau: the follow-up ends before the curve levels off
    assert f.flags & 8 and "a parameter is diverging" in repr(f)
    with pytest.raises(survx.SurvXError, match="every subject has the event"):
        survx.cure(F, {**D, "status": np.ones(len(D["x"]), int)})


def test_missing_covariates_of_the_cured_fraction_remove_their_rows():
    z = D["z"].astype(float)
    z[[3, 10]] = np.nan
    keep = ~np.isnan(z)
    a, b = survx.cure(F, {**D, "z": z}, cure="~ z", weights=D["w"]), survx.cure(F, {k: v[keep] for k, v in D.items()}, cure="~ z", weights=D["w"][keep])
    assert a.n == b.n == keep.sum() and a._record.removed == 2
    np.testing.assert_allclose(a.coef(), b.coef(), rtol=1e-12)


def test_nested_models():
    small, full = survx.cure(F, D, cure="~ 1"), survx.cure(F, D, cure="~ z")
    t = small.anova(full)
    np.testing.assert_allclose(np.asarray(t["Chisq"])[1], 2 * (full.loglik - small.loglik), rtol=1e-10)
    for other in (survx.cure(F, D, cure="~ x"), survx.cure(F, D, cure="~ z", type="nonmixture"), survx.cure(F, D, cure="~ z", weights=D["w"])):
        with pytest.raises(survx.SurvXError):
            full.anova(other)


def test_the_figure():
    f = survx.cure(F, D, cure="~ z")
    r = f.plot()
    assert len(r.ax.lines) == 3 and [t.get_text() for t in r.legend.get_texts()] == ["cure model", "Kaplan-Meier", "cured fraction"]
    np.testing.assert_allclose(r.ax.lines[-1].get_ydata()[-1], expit(np.asarray(f.coef())[3] + np.asarray(f.coef())[4] * D["z"]).mean(), rtol=1e-12)
    assert len(f.plot(cured=False).ax.lines) == 2 and len(f.plot(reference=False).ax.lines) == 2 and len(f.plot(reference=False, cured=False).ax.lines) == 1
    r = f.plot(title="A", subtitle=None, xlab="Years", ylab="S", legend=False, times=[3, 1, 2, 2], col="red", lwd=3)
    assert r.legend is None and r.ax.get_xlabel() == "Years" and r.ax.get_ylabel() == "S" and r.texts["title"].get_text() == "A" and "subtitle" not in r.texts
    assert "non-mixture" in survx.cure(F, D, type="nonmixture").plot().texts["subtitle"].get_text()
    for bad in ({"times": [0]}, {"times": [np.nan]}, {"cured": 2}, {"newdata": {"x": [1]}}):
        with pytest.raises((survx.SurvXError, TypeError)):
            f.plot(**bad)
    plt.close("all")


def test_copies_and_updates():
    f = survx.cure(F + " + cluster(id)", D, cure="~ z", weights=D["w"])
    for g in (copy.deepcopy(f), pickle.loads(pickle.dumps(f)), f.update()):
        np.testing.assert_array_equal(g.coef(), f.coef())
        assert repr(g) == repr(f)
        np.testing.assert_array_equal(np.asarray(g.predict({"x": [0], "z": [1]}, times=2)), np.asarray(f.predict({"x": [0], "z": [1]}, times=2)))
    assert f.update(cure="~ 1").coef().names[-1] == "cure: (Intercept)" and f.update(cure=None).coef().names[-1] == "cure: x"      # None: the covariates of the latency
