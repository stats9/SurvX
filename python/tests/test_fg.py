"""fg() against a pseudo-likelihood written independently in numpy, its variance and the standard errors of its predictions against numerical
derivatives in the case weights and the jackknife, the kinds of data accepted, the bootstrap, and the figures."""
import copy
import pickle
from math import lgamma

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx
from plot_checks import problems
from reference import fine_gray_loglik, num_grad, num_hessian

LHS, ENTRY = "Event(time, status) ~ ", "Event(time, status, entry) ~ "


def make(n=140, seed=5):
    r = np.random.default_rng(seed)
    x, z, id = r.normal(size=n), r.integers(0, 2, n), np.arange(n) % 28
    u = r.gamma(2, 0.5, 28)[id]
    t1, t2, c = r.exponential(6 * np.exp(-0.6 * x) / u), r.exponential(9 * np.exp(0.3 * z)), r.uniform(1, 12, n)
    time = np.minimum(np.minimum(t1, t2), c)
    return {"time": time, "status": np.where(time == c, 0, np.where(time == t1, 1, 2)), "entry": np.where(r.uniform(size=n) < 0.5, 0.5 * r.uniform(size=n) * time, 0.0),
            "x": x, "z": z, "arm": np.array(["a", "b"])[z], "g": np.array(["u", "v"])[np.arange(n) // 3 % 2], "site": np.arange(n) % 3, "id": id,
            "w": r.uniform(0.5, 2, n), "o": r.normal(0, 0.3, n)}


D = make()
NEW = {"x": [-1, 0, 1.5], "arm": ["a", "b", "a"], "g": ["u", "v", "u"], "o": [0, 0.2, -0.1]}
OPTIONS = {"plain": (), "strata": ("strata",), "weights": ("weights",), "groups": ("groups",), "offset": ("offset",), "entry": ("entry",), "entry and strata": ("entry", "strata"),
           "all": ("entry", "strata", "weights", "groups", "offset")}


def call(options, data=D, formula="x + arm", weights=None, **more):
    w = data["w"] if "weights" in options else None
    if weights is not None:
        w = weights if w is None else w * weights
    return survx.fg((ENTRY if "entry" in options else LHS) + formula + (" + strata(g)" if "strata" in options else "") + (" + offset(o)" if "offset" in options else ""), data,
                    weights=w, censoring_strata="~ site" if "groups" in options else None, **more)


@pytest.mark.parametrize("cause,entry_weights", [(1, "zhang"), (2, "zhang"), (1, "geskus")])
@pytest.mark.parametrize("options", OPTIONS.values(), ids=OPTIONS)
def test_coefficients_maximise_an_independent_pseudo_likelihood(options, cause, entry_weights):
    f = call(options, cause=cause, entry_weights=entry_weights)
    on = lambda k, v: v if k in options else None
    X = np.column_stack([D["x"], D["z"]]).astype(float)
    ll = lambda b: fine_gray_loglik(b, X, D["time"], D["status"], cause, on("entry", D["entry"]), on("weights", D["w"]), on("strata", D["g"]), on("groups", D["site"]), on("offset", D["o"]))
    b = np.asarray(f.coef())
    assert np.abs(num_grad(ll, b)).max() < 1e-4
    assert ll(b) == pytest.approx(f.loglik, abs=1e-8) and ll(np.zeros(2)) == pytest.approx(f.loglik_null, abs=1e-8)
    np.testing.assert_allclose(np.linalg.inv(-num_hessian(ll, b)), f.vcov_model.values, rtol=1e-4)


MODELS = {**{k: (v, {}) for k, v in OPTIONS.items()}, "censoring model": ((), {"censoring": "~ x"}), "entry model": (("entry",), {"censoring": "~ x", "truncation": "~ z"}),
          "all, geskus": (OPTIONS["all"], {"entry_weights": "geskus"})}


@pytest.mark.parametrize("options,more", MODELS.values(), ids=MODELS)
def test_influence_and_standard_errors_are_derivatives_in_the_case_weights(options, more):
    """The infinitesimal jackknife: d/dw_i of the coefficients and of the incidences, for every subject, by central differences."""
    small = {k: v[:60] for k, v in D.items()}
    n, h, times = 60, 1e-4, [1.0, 3.0, 6.0]
    more = {"censoring": None, **more, "tol": 1e-13, "max_iter": 100}
    f = call(options, small, variance="analytic", **more)
    B, F = np.empty((n, 2)), np.empty((n, 9))
    for i in range(n):
        up, down = np.ones(n), np.ones(n)
        up[i], down[i] = 1 + h, 1 - h
        a, b = (call(options, small, weights=v, **more) for v in (up, down))
        B[i] = (np.asarray(a.coef()) - np.asarray(b.coef())) / (2 * h)
        F[i] = (a.predict(NEW, times=times).values - b.predict(NEW, times=times).values).reshape(-1) / (2 * h)
    # with delayed entry or a censoring model the analytic form is exact; without them it is that of Fine and Gray (1999, sec. 4), equal to first order
    exact = "entry" in options or more["censoring"] is not None
    np.testing.assert_allclose(f.residuals().values, B, atol=(1e-6 if exact else 0.03) * np.abs(B).max())
    np.testing.assert_allclose(np.sqrt(np.diag(f.vcov().values)), np.sqrt((B ** 2).sum(0)), rtol=1e-6 if exact else 5e-3)
    np.testing.assert_allclose(f.predict(NEW, times=times, se=True)["se"].values.reshape(-1), np.sqrt((F ** 2).sum(0)), rtol=1e-6 if exact else 0.02)


def test_censoring_groups_end_with_their_last_observation():
    """A group has weight 0 after its last observation, whichever way the model is fitted (delayed entry of 0 is the counting-process fit)."""
    f, g = call(("groups",)), survx.fg("Event(time, status, zero) ~ x + arm", {**D, "zero": np.zeros(140)}, censoring_strata="~ site", variance="model")
    last = [D["time"][D["site"] == k].max() for k in range(3)]
    assert min(last) < D["time"][D["status"] == 1].max()
    np.testing.assert_allclose(f.coef(), g.coef(), rtol=1e-9)
    assert f.loglik == pytest.approx(g.loglik, abs=1e-9)
    id, start, stop, status, w = f._rows().expand(50, 1e-10)
    late = start >= D["time"][id]
    assert (stop[late] <= np.array(last)[D["site"][id[late]]] + 1e-12).all()


def test_analytic_variance_is_near_the_jackknife_and_the_bootstrap():
    f = call(("entry",), variance="analytic")
    n = len(D["x"])
    J = np.array([np.asarray(call(("entry",), {k: np.delete(v, i) for k, v in D.items()}, variance="model").coef()) for i in range(n)])
    V = (n - 1) / n * (J - J.mean(0)).T @ (J - J.mean(0))
    np.testing.assert_allclose(np.sqrt(np.diag(f.vcov().values)), np.sqrt(np.diag(V)), rtol=0.06)
    b = call(("entry",), variance="bootstrap", B=400, rng=1)
    np.testing.assert_allclose(np.sqrt(np.diag(f.vcov().values)), np.sqrt(np.diag(b.vcov().values)), rtol=0.15)


def test_bootstrap_needs_a_generator_and_is_reproducible():
    with pytest.raises(survx.InvalidTypeError, match="rng is required"):
        call((), variance="bootstrap")
    a, b = (call((), variance="bootstrap", B=20, rng=np.random.default_rng(3)) for _ in range(2))
    np.testing.assert_array_equal(a.vcov().values, b.vcov().values)
    assert a.vcov_boot.attrs["B"] == 20 and "bootstrap of the subjects (20 samples)" in repr(a)
    np.testing.assert_array_equal(a.coef(), call(()).coef())


def test_the_default_variance_depends_on_delayed_entry():
    assert call(()).variance == "robust" and call(("entry",)).variance == "analytic"
    assert call(("entry",), variance="robust").variance == "robust"
    assert call(("entry",), variance="rob").variance == "robust"
    f = call(("entry",))
    assert f.update("~ . - arm").variance == "analytic"
    assert call(("entry",), variance="robust").update("~ . - arm").variance == "robust"


def test_robust_variance_is_the_sum_over_clusters():
    f = call((), formula="x + arm + cluster(id)")
    U = call(()).residuals().values
    S = np.array([U[D["id"] == k].sum(0) for k in dict.fromkeys(D["id"])])
    np.testing.assert_allclose(f.residuals().values, S, atol=1e-10)
    np.testing.assert_allclose(f.vcov().values, S.T @ S, rtol=1e-9)
    assert f.residuals().names == [str(k) for k in range(28)]


def test_a_whole_number_weight_is_a_repeated_row():
    k = np.arange(len(D["x"])) % 3
    many = {c: np.repeat(v, k) for c, v in D.items()}
    for options in ((), ("entry", "strata")):
        a, b = call(options, weights=k.astype(float), variance="model"), call(options, many, variance="model")
        np.testing.assert_allclose(a.coef(), b.coef(), rtol=1e-8)
        np.testing.assert_allclose(a.vcov().values, b.vcov().values, rtol=1e-8)
        np.testing.assert_allclose(a.predict(NEW, times=[2, 5]).values, b.predict(NEW, times=[2, 5]).values, rtol=1e-8)


def test_without_competing_events_it_is_the_cox_model():
    d = {**D, "status": (D["status"] == 1).astype(int)}
    f, c = call((), d, variance="model"), survx.cox(LHS + "x + arm", d, ties="breslow")
    np.testing.assert_allclose(f.coef(), c.coef(), rtol=1e-9)
    np.testing.assert_allclose(f.predict(NEW, times=[2, 5]).values, 1 - c.predict(NEW, times=[2, 5]).values, rtol=1e-9)


def test_a_stratum_without_the_event_has_no_incidence():
    d = {**D, "status": np.where((D["g"] == "v") & (D["status"] == 1), 0, D["status"])}
    p = call(("strata",), d).predict(NEW, times=[2, 5], se=True)
    assert (p["cif"].values[1] == 0).all() and (p["se"].values[1] == 0).all() and (p["se"].values[[0, 2]] > 0).all()


@pytest.mark.parametrize("options", [(), ("weights",), ("offset",), ("weights", "offset")], ids=["plain", "weights", "offset", "both"])
def test_frailty_maximises_the_marginal_likelihood(options):
    """The marginal likelihood of Klein (1992) over the weighted risk sets of Katsahian et al. (2006) with the baseline increments of the fit."""
    f = call(options, formula="x + frailty(id)")
    assert isinstance(f, survx.FrailtyFit) and f.fg_cause == 1
    t, d, x, id = D["time"], D["status"], D["x"], D["id"]
    w, o = D["w"] if "weights" in options else np.ones(len(t)), D["o"] if "offset" in options else np.zeros(len(t))
    bt, bh = f.basehaz["time"], f.basehaz["hazard"]
    G = lambda s: np.prod([1 - w[i] / w[t >= t[i]].sum() for i in np.flatnonzero((d == 0) & (t < s))])
    at, own = np.array([G(s) for s in bt]), np.array([G(s) for s in t])
    H = np.array([(bh * np.where(bt <= t[i], 1.0, at / own[i] if d[i] == 2 else 0.0)).sum() for i in range(len(t))])
    h0 = np.array([bh[bt == s].sum() if e == 1 else 1.0 for s, e in zip(t, d)])
    ev = w * (d == 1)

    def ll(p):
        a, eta, out = np.exp(-p[1]), p[0] * x + o, 0.0
        for k in range(28):
            i = id == k
            dk = ev[i].sum()
            out += (ev[i] * (np.log(h0[i]) + eta[i])).sum() + lgamma(a + dk) - lgamma(a) + a * np.log(a) - (a + dk) * np.log(a + (w[i] * H[i] * np.exp(eta[i])).sum())
        return out
    p = np.array([np.asarray(f.coef())[0], np.log(f.theta)])
    assert ll(p) == pytest.approx(f.loglik, abs=1e-6)
    assert np.abs(num_grad(ll, p)).max() < 2e-3
    # without frailty: events x log(jump of the Breslow estimate) plus the linear predictor, minus the number of events
    g = call(options, formula="x")
    jump = np.diff(np.r_[0, -np.log(1 - g.predict({"x": [0], "o": [0]}, times=np.unique(t[d == 1])).values[0])])
    at_event = jump[np.searchsorted(np.unique(t[d == 1]), t[d == 1])]
    assert (ev[d == 1] * (np.log(at_event) + (np.asarray(g.coef())[0] * x + o)[d == 1])).sum() - ev.sum() == pytest.approx(f.loglik0, abs=1e-6)
    assert f.lrt["statistic"] == pytest.approx(2 * (f.loglik - f.loglik0), abs=1e-9)


def test_predictions_of_a_frailty_model():
    f = call((), formula="x + frailty(id)")
    q = {"x": [0.0, 1.0], "id": [0, 27]}
    for who in ("marginal", "conditional", "cluster"):
        F, S, H = (f.predict(q, times=[1, 4], type=k, frailty=who).values for k in ("cif", "survival", "cumhaz"))
        np.testing.assert_allclose(F, 1 - S, rtol=1e-12)
        np.testing.assert_allclose(H, -np.log(S), rtol=1e-9)
        np.testing.assert_array_equal(f.predict(q, times=[1, 4], frailty=who).values, F)
    with pytest.raises(survx.InvalidInputError, match="cause 1 and cannot predict cause 2"):
        f.predict(q, times=1, cause=2)
    assert "SHR" in repr(f) and "cause 1" in repr(f)


def test_kinds_of_data_give_the_same_fit():
    want = np.asarray(call(("weights",)).coef())
    pd = pytest.importorskip("pandas")
    frame = pd.DataFrame(D)
    for data in (frame, frame.set_index(np.arange(len(frame))[::-1]), frame.assign(arm=frame["arm"].astype("category")), {k: v.tolist() for k, v in D.items()}):
        np.testing.assert_array_equal(np.asarray(call(("weights",), data).coef()), want)
    p = call(("strata",), frame).predict(pd.DataFrame(NEW), times=[2, 5], se=True)
    np.testing.assert_array_equal(p["se"].values, call(("strata",)).predict(NEW, times=[2, 5], se=True, threads=3)["se"].values)


def test_polars_data():
    pl = pytest.importorskip("polars")
    np.testing.assert_array_equal(call((), pl.DataFrame(D)).coef(), call(()).coef())


def test_a_fit_can_be_copied_and_stored():
    f = call(("strata", "weights", "offset"), censoring="~ x")
    for g in (pickle.loads(pickle.dumps(f)), copy.deepcopy(f)):
        assert repr(g) == repr(f)
        np.testing.assert_array_equal(g.predict(NEW, times=2, se=True)["se"].values, f.predict(NEW, times=2, se=True)["se"].values)
    assert f.to_frame().shape[0] == 2 and f.model_matrix().shape == (140, 2)


# ---------------------------------------------------------------------------------------------- figures
FITS = {"plain": lambda: call(()), "strata": lambda: call(("strata", "offset")), "entry": lambda: call(("entry",)), "frailty": lambda: call((), formula="x + frailty(id)"),
        "spline": lambda: call((), formula="splines::ns(x, 3) * arm")}
MANY = {k: [v[i % 3] for i in range(6)] for k, v in NEW.items()} | {"x": [-2, -1, 0, 1, 2, 3]}
FIGURES = [("plain", {}), ("plain", {"newdata": NEW, "mark_times": [3, 6]}), ("plain", {"newdata": NEW, "labels": ["a very long name of a profile", "b", "c"], "percent": True, "grid": True}),
           ("plain", {"newdata": NEW, "conf_int": False, "risk_table": False}), ("strata", {}), ("entry", {"newdata": NEW, "level": 0.5}), ("spline", {"newdata": MANY, "conf_int": False}),
           ("plain", {"newdata": NEW, "times": [0, 2, 4, 6], "legend": False}), ("frailty", {}), ("frailty", {"which": "survival"}), ("frailty", {"which": "survival", "newdata": NEW, "percent": True})]


@pytest.mark.parametrize("name,args", FIGURES)
def test_figures_are_without_fault(name, args):
    result = FITS[name]().plot(**args)
    assert problems(result) == [] and len(result.plot_data()) > 0
    plt.close("all")


def test_the_figure_shows_the_predictions():
    f = call(())
    t = f.plot(newdata=NEW, times=[1, 3, 6], level=0.9).plot_data()
    p = f.predict(NEW, times=[1, 3, 6], se=True, level=0.9)
    for a, b in (("cif", "cif"), ("lower", "lower"), ("upper", "upper")):
        np.testing.assert_array_equal(t[a], p[b].values.reshape(-1))
    r = f.plot(title="T", subtitle=None, xlab="X", ylab="Y", caption="C")
    assert r.ax.get_xlabel() == "X" and r.ax.get_ylabel() == "Y" and r.texts["title"].get_text() == "T"
    plt.close("all")


def test_large_risks_that_leave_the_risk_set():
    """The solution of the score equation with 60 digits (weights by their definitions, sums over all pairs) is 0.4480613206537453."""
    r = np.random.default_rng(398)
    n = int(r.integers(8, 60))
    x = r.normal(size=n)
    t = r.exponential(1 / np.exp(0.4 * x))
    e = t * r.uniform(0, 1, n) * (r.uniform(size=n) < 1)
    d = {"time": t, "entry": e, "status": r.choice([0, 1, 2, 3], n, p=[0.25, 0.35, 0.3, 0.1]), "x": x, "g": r.integers(0, 2, n), "h": r.integers(0, 3, n)}
    d["o"] = 30 * r.normal(size=n) * 0.5
    w = r.uniform(0.001, 900, n)
    fit = survx.fg(ENTRY + "x + strata(g) + offset(o)", d, weights=w, censoring_strata="~h", entry_weights="geskus")
    assert fit.converged
    np.testing.assert_allclose(np.asarray(fit.coef(), dtype=float).reshape(-1), [0.4480613206537453], rtol=1e-6)
