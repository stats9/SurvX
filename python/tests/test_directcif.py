"""directcif() against independent numpy and scipy code: the likelihoods of the three estimators written out from their definitions, the sandwich variance, the
delta method, the mean time lost by quadrature, and what the figures and the objects must do. The comparison with R is in test_golden_p3_directcif.py."""
import copy
import pickle

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx

integrate, optimize = pytest.importorskip("scipy.integrate"), pytest.importorskip("scipy.optimize")


def make(n=500, seed=3):
    g = np.random.default_rng(seed)
    x, z = np.round(g.normal(size=n), 3), g.integers(0, 2, n)
    first = g.uniform(size=n) < 1 / (1 + np.exp(0.3 - 0.5 * x))
    t = np.where(first, g.exponential(2, n), 3 * g.weibull(1.6, n))
    c = np.minimum(g.exponential(11, n), 9)
    time, own = np.minimum(t, c), np.where(t <= c, np.where(first, 1, 2), 0)
    left = np.floor(2 * time) / 2
    return {"time": time, "status": own, "x": x, "z": z, "id": np.arange(n) // 5, "entry": np.where(np.arange(n) % 3 == 0, 0.3 * time, 0.0), "o": np.round(g.normal(size=n) / 4, 3),
            "w": np.tile([1.0, 2.0, 0.5, 1.5], n // 4), "left": np.where(own > 0, left, time), "right": np.where(own > 0, left + 0.5, np.inf)}


D, E = make(), "Event(time, status)"


def u(t, rho, log_tau):
    """The Gompertz baseline of Jeong and Fine (2006)."""
    return np.exp(log_tau) * np.expm1(rho * t) / rho


def incidence(t, eta, rho, log_tau, a=0.0):
    v = np.exp(eta) * u(t, rho, log_tau)
    return -np.expm1(-v) if a == 0 else 1 - (1 + a * v) ** (-1 / a)


def log_density(t, eta, rho, log_tau, a=0.0):
    v, dv = np.exp(eta) * u(t, rho, log_tau), eta + log_tau + rho * t
    return dv - v if a == 0 else dv - (1 / a + 1) * np.log1p(a * v)


def joint(th, d, terms, a=(0, 0), w=1.0, entry=None, off=0.0, each=False):
    """The log-likelihood of both causes: th holds rho, log tau and the effects of cause 1, then those of cause 2."""
    X = np.column_stack([d[k] for k in terms])
    b = np.reshape(th, (2, -1))
    F = lambda t: sum(incidence(t, X @ v[2:] + off, v[0], v[1], q) for v, q in zip(b, a))
    out = np.zeros(len(X))
    for k, (v, q) in enumerate(zip(b, a), 1):
        i = d["status"] == k
        out[i] = log_density(d["time"], X @ v[2:] + off, v[0], v[1], q)[i]
    with np.errstate(invalid="ignore"):
        out[d["status"] == 0] = np.log(1 - F(d["time"]))[d["status"] == 0]
    if entry is not None:
        with np.errstate(invalid="ignore"):
            out -= np.log(1 - F(entry))
    return w * out if each else np.sum(w * out)


def central(fn, th, h=1e-5):
    return np.array([(np.asarray(fn(th + e)) - np.asarray(fn(th - e))) / (2 * h) for e in h * np.eye(len(th))])


@pytest.mark.parametrize("link, a", [("PH", 0), ("PO", 1), (0.5, 0.5)])
@pytest.mark.parametrize("extra", ["", "entry", "weights", "offset"])
def test_the_joint_fit_maximises_the_likelihood(link, a, extra):
    f = survx.directcif(("Event(time, status, entry)" if extra == "entry" else E) + " ~ x + z" + (" + offset(o)" if extra == "offset" else ""), D, link=link,
                        weights=D["w"] if extra == "weights" else None)
    value = lambda th: joint(th, D, ["x", "z"], (a, a), D["w"] if extra == "weights" else 1.0, D["entry"] if extra == "entry" else None, D["o"] if extra == "offset" else 0.0)
    th = np.asarray(f.coef())
    assert f.converged
    np.testing.assert_allclose(value(th), f.loglik, rtol=1e-10)
    assert np.abs(central(value, th)).max() < 1e-3
    n = len(D["x"])                                                  # the mean log-likelihood: a first step of the size of the parameters
    far = lambda v: 1e3 if np.isnan(value(v)) else -value(v) / n     # the incidences sum to more than 1
    best = optimize.minimize(far, th - 0.02, jac=lambda v: -central(value, v) / n, method="BFGS", options={"gtol": 1e-7})
    assert np.abs(best.x - th + 0.02).max() > 0.01                  # it has moved from its start
    np.testing.assert_allclose(best.x, th, atol=1e-4)


def test_the_variances_of_the_joint_fit():
    f = survx.directcif(E + " ~ x + cluster(id)", D)
    th = np.asarray(f.coef())
    H = -central(lambda v: central(lambda s: joint(s, D, ["x"]), v, 1e-4), th, 1e-4)
    np.testing.assert_allclose(f.vcov_model.values, np.linalg.inv(H), rtol=1e-3, atol=1e-7)
    U = central(lambda v: joint(v, D, ["x"], each=True), th).T
    U = np.array([U[D["id"] == k].sum(axis=0) for k in np.unique(D["id"])])
    np.testing.assert_allclose(f.vcov().values, f.vcov_model.values @ U.T @ U @ f.vcov_model.values, rtol=1e-5, atol=1e-9)


def test_strata_have_their_own_baselines():
    f = survx.directcif(E + " ~ x + strata(z)", D)

    def value(th):
        """The parameters of a cause: rho, log tau, x, and the shifts of rho and log tau in the second stratum."""
        b, out = np.reshape(th, (2, 5)), 0.0
        for s in (0, 1):
            d = {k: v[D["z"] == s] for k, v in D.items()}
            out += joint([v for r in b for v in (r[0] + s * r[3], r[1] + s * r[4], r[2])], d, ["x"])
        return out
    np.testing.assert_allclose(value(np.asarray(f.coef())), f.loglik, rtol=1e-10)
    assert np.abs(central(value, np.asarray(f.coef()))).max() < 1e-3


def test_interval_censored_times():
    f = survx.directcif("Interval(left, right, status) ~ x", D)

    def value(th):
        b, F = np.reshape(th, (2, 3)), lambda t, v: incidence(t, D["x"] * v[2], v[0], v[1])
        out = np.log(1 - sum(F(D["left"], v) for v in b))
        for k, v in enumerate(b, 1):
            i = D["status"] == k
            out[i] = np.log((F(np.where(i, D["right"], 1.0), v) - F(D["left"], v))[i])
        return out.sum()
    np.testing.assert_allclose(value(np.asarray(f.coef())), f.loglik, rtol=1e-10)
    assert np.abs(central(value, np.asarray(f.coef()))).max() < 1e-3


@pytest.mark.parametrize("link, a", [("PH", 0), ("PO", 1)])
def test_the_weighted_fit_maximises_the_pseudo_likelihood(link, a):
    """Fine and Gray (1999, section 3): a subject with a competing event stays at risk with the weight G(t-) / G(X-)."""
    f = survx.directcif(E + " ~ x", D, estimation="weighted", link=link)
    t, s, end = D["time"], D["status"], D["time"].max()
    jumps = np.unique(t[s == 0])
    G = np.cumprod([1 - ((t == c) & (s == 0)).sum() / ((t > c) | (t == c) & (s == 0)).sum() for c in jumps])        # events before censorings at a tie
    after = lambda v: np.r_[1.0, G][np.searchsorted(jumps, v, side="right")]
    before = lambda v: np.r_[1.0, G][np.searchsorted(jumps, v, side="left")]

    def value(th):
        H = lambda v, x: -np.log(1 - incidence(v, x * th[2], th[0], th[1], a))
        own = s == 1
        out = np.sum((log_density(t, D["x"] * th[2], th[0], th[1], a) + H(t, D["x"]))[own]) - np.sum(H(t, D["x"]))
        for i in np.flatnonzero(s == 2):
            cut = np.r_[t[i], jumps[(jumps > t[i]) & (jumps < end)], end]
            out -= np.sum(np.diff(H(cut, D["x"][i])) * after(cut[:-1]) / before(t[i]))
        return out
    th = np.asarray(f.coef())
    np.testing.assert_allclose(value(th), f.loglik, rtol=1e-9)
    assert np.abs(central(value, th)).max() < 1e-3
    fg = survx.fg(E + " ~ x", D)                                    # the same estimand as the model of Fine and Gray
    assert link == "PO" or abs(th[2] - fg.coef()[0]) < 0.05


def weibull(t, log_lambda, log_kappa):
    v = (np.exp(log_lambda) * t) ** np.exp(log_kappa)
    return -np.expm1(-v), log_kappa + np.exp(log_kappa) * (log_lambda + np.log(t)) - np.log(t) - v


@pytest.mark.parametrize("timing", [False, True])
def test_the_constrained_fit_maximises_the_likelihood(timing):
    """Shi, Cheng and Jeong (2013): F_2(t) = (1 - F_1(inf)) G(t), here with a time ratio exp(eta x) of G."""
    f = survx.directcif(E + " ~ x", D, estimation="constrained", cond="weibull", timing="~ x" if timing else None)
    t, s, x = D["time"], D["status"], D["x"]

    def value(th):
        long = -np.expm1(np.exp(th[1] + x * th[2]) / th[0])                              # rho < 0: 1 - exp(tau e^{bx} / rho)
        G, g = weibull(t, th[3] - (th[5] * x if timing else 0), th[4])
        F1 = incidence(t, x * th[2], th[0], th[1])
        return np.sum(np.where(s == 1, log_density(t, x * th[2], th[0], th[1]), np.where(s == 2, np.log(1 - long) + g, np.log(1 - F1 - (1 - long) * G))))
    th = np.asarray(f.coef())
    assert f.converged and f.coef().names[3:] == ["2:log_lambda", "2:log_kappa", *(["2:time_x"] if timing else [])]
    np.testing.assert_allclose(value(th), f.loglik, rtol=1e-10)
    assert np.abs(central(value, th)).max() < 1e-3
    p = [f.predict({"x": [-1.0, 0.5]}, times=np.inf, cause=k) for k in (1, 2)]
    np.testing.assert_allclose(np.asarray(p[0]) + np.asarray(p[1]), 1, rtol=1e-12)


def test_predictions_follow_the_formula_and_the_delta_method():
    f, x, at = survx.directcif(E + " ~ x", D, link="PO"), np.array([-1.0, 0.7]), np.array([0.5, 3.0])
    th, V = np.asarray(f.coef()), f.vcov().values
    F = lambda v, k, t: np.array([[incidence(s, e * v[3 * k + 2], v[3 * k], v[3 * k + 1], 1) for s in t] for e in x])
    for k in (0, 1):
        p = f.predict({"x": x}, times=at, cause=k + 1, se=True)
        np.testing.assert_allclose(p.cif.values, F(th, k, at), rtol=1e-10)
        J = central(lambda v: F(v, k, at), th).reshape(len(th), -1)
        np.testing.assert_allclose(p.se.values.reshape(-1), np.sqrt(np.einsum("ij,ik,kj->j", J, V, J)), rtol=1e-6)
        lost = lambda v: np.array([[integrate.quad(lambda s: incidence(s, e * v[3 * k + 2], v[3 * k], v[3 * k + 1], 1), 0, tau, epsabs=1e-12)[0] for tau in at] for e in x])
        r = f.predict({"x": x}, times=at, cause=k + 1, se=True, type="rmtl")
        np.testing.assert_allclose(r.rmtl.values, lost(th), rtol=1e-8)
        J = central(lost, th).reshape(len(th), -1)
        np.testing.assert_allclose(r.se.values.reshape(-1), np.sqrt(np.einsum("ij,ik,kj->j", J, V, J)), rtol=1e-5)
    assert f.predict(times=[1, 2]).shape == (f.n, 2)


def test_weights_are_repeated_rows():
    twice = np.where(np.arange(len(D["x"])) % 4 == 0, 2, 1)
    long = {k: np.repeat(v, twice) for k, v in D.items()}
    for own in ({}, {"estimation": "weighted"}, {"estimation": "constrained", "cond": "weibull"}):
        a, b = survx.directcif(E + " ~ x", D, weights=twice, **own), survx.directcif(E + " ~ x", long, **own)
        np.testing.assert_allclose(a.coef(), b.coef(), atol=1e-6)
        np.testing.assert_allclose(a.loglik, b.loglik, rtol=1e-9)


def test_far_covariates_change_nothing_but_the_baseline():
    far = {**D, "x": D["x"] + 1e4}
    for own in ({}, {"estimation": "weighted"}):
        a, b = survx.directcif(E + " ~ x", D, **own), survx.directcif(E + " ~ x", far, **own)
        np.testing.assert_allclose(a.loglik, b.loglik, rtol=1e-9)
        np.testing.assert_allclose(a.predict({"x": [0.5]}, times=[1, 4]).values, b.predict({"x": [1e4 + 0.5]}, times=[1, 4]).values, rtol=1e-6)
    with pytest.warns(UserWarning, match="lies far from 0"):
        survx.directcif(E + " ~ x", far, baseline="mix_weibull", estimation="weighted")


def test_the_weighted_curve_of_another_cause_is_that_of_its_own_fit():
    f = survx.directcif(E + " ~ x + offset(o)", D, estimation="weighted", cause_offset={1: "~ log(w)"})
    own = survx.directcif(E + " ~ x + offset(o)", D, estimation="weighted", cause=2)
    at = np.array([1.0, 4.0])
    for new in (None, {"x": [0.3, 1.0], "o": [0.1, 0.0], "w": [2.0, 3.0]}):
        np.testing.assert_allclose(f._curves([2], "profile", new, at, True, 0.95)["cif"], own._curves([2], "profile", new, at, True, 0.95)["cif"], rtol=1e-6)


def test_abbreviated_names_and_dicts_by_cause():
    a = survx.directcif(E + " ~ x", D, estimation="con", cond="weib", timing={"2": "~ x"})
    b = survx.directcif(E + " ~ x", D, estimation="constrained", cond=["weibull"], timing="~ x")
    assert a.cond == ["weibull"] and np.array_equal(a.coef(), b.coef())
    k = [np.log([0.1, 1, 8]).tolist(), np.log([0.2, 2, 8]).tolist()]
    a, b = (survx.directcif(E + " ~ x", D, baseline="spline", knots=v) for v in (k, {1: k[0], 2: k[1]}))
    assert np.array_equal(a.coef(), b.coef()) and [v.tolist() for v in a.knots] == k


@pytest.mark.parametrize("own, words", [
    (dict(timing="~ x"), "timing and shape"), (dict(estimation="constrained", timing=3), "timing must be a one-sided formula"), (dict(estimation="constrained", timing={}), "timing must be"),
    (dict(tvc={1: "~ x", "1": "~ x"}, baseline="spline"), "named twice"), (dict(tvc="x ~ z", baseline="spline"), "tvc must be a one-sided"), (dict(cond="log"), "cond must be one of"), (dict(cond=[]), "cond must be"),
    (dict(cause=[1, 2]), "cause must be"), (dict(link=[None]), "link must be"), (dict(link=float("nan")), "a numeric link"), (dict(link=True), "link must be"), (dict(baseline={1: "weibull"}), "baseline must be the name"),
    (dict(knots=[0, 1], baseline="spline"), "knots must be a list"), (dict(knots=[[1, 0], [0, 1]], baseline="spline"), "knots must be a list"), (dict(knots={1: [0, 1]}, baseline="spline"), "knots must be a list"),
    (dict(entry_weights="zhang"), "entry_weights is for"), (dict(weights=D["w"][:10]), "one value per row"), (dict(init=[0, 1]), "init must have length 6"), (dict(df=None, baseline="spline"), "df must be")])
def test_invalid_input_is_refused_with_its_name(own, words):
    with pytest.raises(survx.SurvXError, match=words):
        survx.directcif(E + " ~ x", D, **own)


FITS = {"joint": {}, "weighted": {"estimation": "weighted"}, "constrained": {"estimation": "constrained", "cond": "weibull", "timing": "~ x"}}


@pytest.mark.parametrize("name", FITS)
def test_figures(name):
    f = survx.directcif(E + " ~ x + z", D, **FITS[name])
    new = {"x": [0.0, 1.0], "z": [0, 1]}
    for own in ({}, {"newdata": new, "cause": 1}, {"type": "marginal", "reference": True}, {"type": "unadjusted", "layout": "overlay"}, {"layout": "stacked"}, {"times": [1, 2, 3], "conf_int": False, "percent": True}):
        r = f.plot(**own)
        d = r.plot_data()
        assert set(d["cause"]) == ({1} if "cause" in own else {1, 2}) and np.nanmax(d["cif"]) <= 1
        plt.close(r.fig)
    r = f.plot(newdata=new, labels=["low", "high"], title="A", xlab="Years", legend=False)
    assert set(r.plot_data()["curve"]) == {"low", "high"}
    plt.close(r.fig)


def test_strata_and_interval_censored_figures():
    r = survx.directcif(E + " ~ x + strata(z)", D).plot(cause=1)
    assert len(set(r.plot_data()["curve"])) == 2
    f = survx.directcif("Interval(left, right, status) ~ x", D)
    plt.close(r.fig)
    plt.close(f.plot().fig)
    with pytest.raises(survx.InvalidInputError, match="interval-censored"):
        f.plot(reference=True)


def test_copies_and_updates():
    f = survx.directcif(E + " ~ x", D)
    for g in (copy.deepcopy(f), pickle.loads(pickle.dumps(f))):
        assert repr(g) == repr(f) and np.array_equal(g.predict({"x": [1]}, times=2), f.predict({"x": [1]}, times=2))
        assert g.update("~ . + z", data=D).coef().names[:4] == ["1:rho", "1:log_tau", "1:x", "1:z"]
    assert f.update(estimation="weighted").estimation == "weighted" and f.update(link="PO").link == ["PO", "PO"]
    with pytest.raises(survx.UndefinedMethodError, match="predict"):
        f.residuals()
    with pytest.raises(survx.SurvXError, match="gives every cause"):
        f.coef(cause=1)
    with pytest.raises(survx.SurvXError, match="no rows"):
        f.predict({"x": []}, times=1)


def test_a_stored_fine_gray_fit_keeps_its_default_variance():
    f = survx.fg(E + " ~ x", D)
    assert pickle.loads(pickle.dumps(f)).update("Event(time, status, entry) ~ .", data=D).variance == "analytic" == f.update("Event(time, status, entry) ~ .").variance


@pytest.mark.parametrize("own", [{}, {"baseline": "mix_weibull"}, {"estimation": "weighted"}, {"estimation": "constrained", "cond": "weibull"}])
def test_nearly_collinear_covariates_equal_well_separated_ones(own):
    e = np.random.default_rng(1).normal(size=len(D["x"]))
    a = survx.directcif(E + " ~ x + e", {**D, "e": e}, **own)
    b = survx.directcif(E + " ~ x + y", {**D, "y": D["x"] + 1e-5 * e}, **own)             # x b1 + y b2 = x (b1 + b2) + e (1e-5 b2)
    if not a.converged:
        pytest.skip("no maximum on these data")
    np.testing.assert_allclose(a.loglik, b.loglik, rtol=1e-10)
    i = a.coef().names.index("1:x")
    c, d = np.asarray(a.coef())[i:i + 2], np.asarray(b.coef())[i:i + 2]
    np.testing.assert_allclose([d.sum(), 1e-5 * d[1]], c, atol=1e-5)
    np.testing.assert_allclose(1e-5 * np.sqrt(b.vcov().values[i + 1, i + 1]), np.sqrt(a.vcov().values[i + 1, i + 1]), rtol=1e-4)


@pytest.mark.parametrize("own", [{}, {"estimation": "weighted"}, {"estimation": "constrained", "cond": "weibull"}])
def test_the_unit_of_time_changes_nothing(own):
    a = survx.directcif(E + " ~ x", D, **own)
    for unit in (1e-9, 1e12):
        b = survx.directcif(E + " ~ x", {**D, "time": D["time"] * unit}, **own)
        assert b.converged and b.iterations <= a.iterations + 3
        np.testing.assert_allclose(b.coef()["1:x"], a.coef()["1:x"], rtol=1e-8)
        np.testing.assert_allclose(b.predict({"x": [0.5]}, times=2 * unit).values, a.predict({"x": [0.5]}, times=2).values, rtol=1e-8)


def test_a_modified_logistic_timing_at_its_exponential_limit_is_named():
    rng = np.random.default_rng(3)
    n = 800
    x = rng.normal(size=n)
    a, b, c = rng.exponential(1 / (0.15 * np.exp(0.3 * x))), rng.exponential(10, n), rng.uniform(2, 12, n)
    t = np.minimum(np.minimum(a, b), c)
    d = {"time": t, "status": np.where(c < np.minimum(a, b), 0, np.where(a < b, 1, 2)), "x": x}
    text = {cond: str(survx.directcif("Event(time, status) ~ x", d, estimation="constrained", cond=cond)) for cond in ("logistic", "weibull")}
    assert "2:c runs to minus infinity: the timing of cause 2 is close to exponential" in text["logistic"] and 'use cond = "weibull"' in text["logistic"]
    assert "did NOT converge" not in text["weibull"] and "minus infinity" not in text["weibull"]


@pytest.mark.parametrize("estimation", ["joint", "weighted", "constrained"])
def test_the_number_of_threads_does_not_change_the_results(estimation):
    big = make(2600, 5)
    a, b = (survx.directcif("Event(time, status) ~ x + z", big, estimation=estimation, threads=k) for k in (1, 5))
    assert np.array_equal(a.coefficients.values, b.coefficients.values) and np.array_equal(a.vcov().values, b.vcov().values) and a.loglik == b.loglik
    assert estimation != "constrained" or list(a.cond) == ["weibull"]
    with pytest.raises(survx.SurvXError, match="threads"):
        survx.directcif("Event(time, status) ~ x", big, threads=0)
