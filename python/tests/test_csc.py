"""csc() against independent numpy and scipy code: Cox fits of the causes, the product-limit incidence, Weibull causes by numerical integration, the
residuals, the bootstrap of the clusters, and what the figures and the objects must do. The comparison with R is in test_golden_p3_csc.py."""
import copy
import pickle

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx

integrate, optimize = pytest.importorskip("scipy.integrate"), pytest.importorskip("scipy.optimize")


def make(n=300, seed=5):
    g = np.random.default_rng(seed)
    x, z = g.normal(size=n), g.integers(0, 2, n)
    t1, t2, c = g.exponential(1 / (0.12 * np.exp(0.5 * x))), g.exponential(1 / (0.09 * np.exp(-0.4 * z))), g.uniform(1, 14, n)
    time = np.minimum(np.minimum(t1, t2), c)
    return {"time": time, "status": np.where(time == c, 0, np.where(t1 < t2, 1, 2)), "x": x, "z": z, "id": np.arange(n) // 5, "entry": np.where(np.arange(n) % 3 == 0, 0.3 * time, 0.0), "o": g.normal(size=n) / 4}


D = make()
E = "Event(time, status)"


def partial(beta, d, k, X, off=0.0, entry=None):
    """Minus the log partial likelihood of cause k (no ties), delayed entry by the definition of the risk set."""
    eta, out = X @ beta + off, 0.0
    for i in np.flatnonzero(d["status"] == k):
        at_risk = (d["time"] >= d["time"][i]) & (True if entry is None else entry < d["time"][i])
        out -= eta[i] - np.log(np.exp(eta[at_risk]).sum())
    return out


@pytest.mark.parametrize("entry", [False, True])
def test_every_cause_maximises_its_partial_likelihood(entry):
    f = survx.csc(("Event(time, status, entry)" if entry else E) + " ~ x + z + offset(o)", D, cause_offset={2: "~ 0.5 * z"}, ties="breslow")
    X = np.column_stack([D["x"], D["z"]])
    for k in (1, 2):
        off = D["o"] + (0.5 * D["z"] if k == 2 else 0)
        best = optimize.minimize(partial, np.zeros(2), (D, k, X, off, D["entry"] if entry else None), method="BFGS", options={"gtol": 1e-7})
        np.testing.assert_allclose(f.coef()[f"cause{k}"], best.x, atol=1e-6)
        np.testing.assert_allclose(f.models[f"cause{k}"].loglik, -best.fun, rtol=1e-12)


def test_the_incidence_is_the_product_limit_sum_of_the_breslow_increments():
    f, new = survx.csc(E + " ~ x", D, ties="breslow"), {"x": np.array([-1.0, 0.7])}
    event = np.sort(D["time"][D["status"] > 0])
    for row, x in enumerate(new["x"]):
        S, F = 1.0, np.zeros(2)
        for t in event[event <= 6]:
            dh = np.array([((D["time"] == t) & (D["status"] == k)).sum() / np.exp((D["x"][D["time"] >= t] - x) * f.coef()[f"cause{k}"][0]).sum() for k in (1, 2)])
            F, S = F + S * dh, S * (1 - dh.sum())
        for k in (1, 2):
            np.testing.assert_allclose(f.predict(new, times=6, cause=k)[row, 0], F[k - 1], rtol=1e-10)


def test_weibull_causes_by_numerical_integration():
    f, x = survx.csc(E + " ~ x", D, baseline="weibull"), 0.7
    b = {k: np.asarray(m.coef()) for k, m in f.models.items()}                  # log rate, x, log shape
    H = {k: lambda t, v=v: np.exp(v[0] + v[1] * x) * t ** np.exp(v[2]) for k, v in b.items()}
    h = {k: lambda t, v=v: np.exp(v[0] + v[1] * x + v[2]) * t ** (np.exp(v[2]) - 1) for k, v in b.items()}
    S = lambda t: np.exp(-sum(g(t) for g in H.values()))
    F = [integrate.quad(lambda t, k=k: h[k](t) * S(t), 0, 6, epsabs=1e-12)[0] for k in b]
    p = [f.predict({"x": [x]}, times=6, cause=k)[0, 0] for k in (1, 2)]
    np.testing.assert_allclose(p, F, rtol=1e-9)
    np.testing.assert_allclose(sum(p) + f.predict({"x": [x]}, times=6, type="survival")[0, 0], 1, rtol=1e-12)
    for k in (1, 2):                                                            # each cause is the model of parsurv() with the other cause censored
        one = survx.parsurv("Event(time, own) ~ x", {**D, "own": (D["status"] == k).astype(int)})
        np.testing.assert_allclose(f.coef()[f"cause{k}"], one.coef(), rtol=1e-10)


def test_martingale_residuals_sum_to_zero_and_follow_their_definition():
    f = survx.csc(E + " ~ x", D, baseline="weibull")
    for k, r in f.residuals("martingale").items():
        b = np.asarray(f.models[k].coef())
        np.testing.assert_allclose(r, (D["status"] == int(k[-1])) - np.exp(b[0] + b[1] * D["x"]) * D["time"] ** np.exp(b[2]), atol=1e-12)
    for r in survx.csc(E + " ~ x", D).residuals("martingale").values():
        assert abs(np.sum(r)) < 1e-10


@pytest.mark.parametrize("rhs, group", [("x", "1"), ("x + strata(z)", "z")])
def test_unadjusted_curves_are_those_of_aj(rhs, group):
    a = survx.aj("Event(time, status, entry) ~ " + group, D)                    # with strata() one curve per stratum
    f, at = survx.csc("Event(time, status, entry) ~ " + rhs, D), np.array([1.0, 3, 6])
    u = f._curves([1, 2], "unadjusted", None, at, True, 0.95, 0)
    for k in (1, 2):
        np.testing.assert_allclose(u["cif"][u["cause"] == k], a.predict(times=at)[f"cif.{k}"], rtol=1e-12)


def test_the_bootstrap_resamples_whole_clusters():
    g = np.random.default_rng(2)
    u = np.repeat(g.gamma(0.7, 1 / 0.7, 60), 5)
    d = make(300, 9)
    d["time"] = np.minimum(d["time"] / (u + 0.05), 12)
    f = survx.csc(E + " ~ x + cluster(id)", d)
    se = f._curves([1], "profile", {"x": [0.0]}, np.array([3.0]), True, 0.95, 400, 1)["se"][0]
    draws = []
    for _ in range(200):
        i = np.concatenate([np.arange(5) + 5 * c for c in g.integers(0, 60, 60)])
        draws.append(survx.csc(E + " ~ x", {k: v[i] for k, v in d.items()}).predict({"x": [0.0]}, times=3)[0, 0])
    np.testing.assert_allclose(se, np.std(draws, ddof=1), rtol=0.2)


@pytest.mark.parametrize("baseline", ["cox", ["weibull", "rp"]])
def test_objects_are_copied_and_the_inputs_stay(baseline):
    d = {k: v.copy() for k, v in D.items()}
    f = survx.csc(E + " ~ x + z", d, baseline=baseline)
    for g in (copy.deepcopy(f), pickle.loads(pickle.dumps(f))):
        np.testing.assert_array_equal(g.predict({"x": [0.1], "z": [1]}, times=[1, 5]), f.predict({"x": [0.1], "z": [1]}, times=[1, 5]))
        assert repr(g) == repr(f)
    assert all(np.array_equal(d[k], D[k]) for k in D)


@pytest.mark.parametrize("baseline", ["cox", "weibull"])
def test_the_figure_and_its_options(baseline):
    f = survx.csc(E + " ~ x + z", D, baseline=baseline)
    new = {"x": [-1.0, 1.0], "z": [0, 1]}
    more = {"rng": 3, "B": 20} if baseline == "cox" else {}
    ax = f.plot(newdata=new, title="T", xlab="years", ylab=None, caption=None, **more)
    assert any(a.get_xlabel() == "years" for a in ax.fig.axes) or ax.fig.get_supxlabel() == "years"
    plt.close("all")


def test_the_bootstrap_of_cox_baselines_needs_rng():
    f = survx.csc(E + " ~ x", D)
    with pytest.raises(survx.SurvXError, match="rng"):
        f.plot(conf_int=True)
    f.plot()
    a, b = (f._curves([1], "profile", None, np.array([2.0]), True, 0.95, 50, s)["se"] for s in (1, 1))
    np.testing.assert_array_equal(a, b)
    plt.close("all")


def test_a_list_of_knots_is_refused_and_a_falling_spline_is_no_fit():
    with pytest.raises(survx.SurvXError, match="knots"):
        survx.csc(E + " ~ x", D, baseline="rp", knots=[[2.0], [3.0]])
    d = {k: v[:120] for k, v in D.items()}
    f = survx.csc("Event(time, status, entry) ~ x + strata(z)", d, baseline="rp", df=3)
    assert float(f.logLik()) < 0                                   # exp(H(entry) - H(time)) has no bound where the spline falls


@pytest.mark.parametrize("fit", [survx.csc, survx.fg, survx.aj])
def test_the_number_at_risk_at_time_zero_is_that_of_the_subjects_followed_from_zero(fit):
    f = fit("Event(time, status, entry) ~ " + ("1" if fit is survx.aj else "x"), D)
    shown = [t.get_text() for a in f.plot().fig.axes for t in a.texts] + [t.get_text() for t in f.plot().fig.texts]
    assert str(int(np.sum(D["entry"] == 0))) in shown
    plt.close("all")
