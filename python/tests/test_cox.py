"""cox(), frailty() and tt_effect() against likelihoods written independently in numpy, the kinds of data accepted, the offsets of the formula
layer, and the figures."""
import copy
import pickle

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx
from plot_checks import problems
from reference import cox_loglik, num_grad, num_hessian
from survx._formula import sx_cause_offsets, sx_frame, sx_new_cause_offset, sx_new_offset, terms_formula, update_formula
from survx._rlang import FormulaError, parse_formula

LHS = "Event(time, status) ~ "


def make(n=150, seed=3, ties=False):
    r = np.random.default_rng(seed)
    x, z, id = r.normal(size=n), r.integers(0, 2, n), np.arange(n) % 25
    t, c = r.exponential(4 * np.exp(-0.6 * x) / r.gamma(2, 0.5, 25)[id]), r.uniform(1, 9, n)
    time = np.minimum(t, c)
    time = np.ceil(time) if ties else time
    return {"time": time, "status": (t <= c).astype(int), "entry": 0.4 * r.uniform(size=n) * np.minimum(time, 1), "x": x, "z": z, "arm": np.array(["a", "b"])[z],
            "g": np.array(["u", "v", "w"])[np.arange(n) % 3], "id": id, "w": r.uniform(0.5, 2, n), "o": r.normal(0, 0.3, n)}


D, T = make(), make(ties=True)


@pytest.mark.parametrize("ties", ["efron", "breslow"])
@pytest.mark.parametrize("data", [D, T], ids=["distinct", "tied"])
@pytest.mark.parametrize("extra", ["", "strata", "entry", "w", "all"])
def test_coefficients_maximise_an_independent_partial_likelihood(ties, data, extra):
    has = lambda k: extra in (k, "all")
    f = survx.cox(("Event(time, status, entry) ~ " if has("entry") else LHS) + "x + arm" + (" + strata(g)" if has("strata") else ""), data, ties=ties,
                  weights=data["w"] if has("w") else None)
    X = np.column_stack([data["x"], data["z"]]).astype(float)
    ll = lambda b: cox_loglik(b, X, data["time"], data["status"], strata=data["g"] if has("strata") else None, entry=data["entry"] if has("entry") else None,
                              w=data["w"] if has("w") else None, ties=ties)
    b = np.asarray(f.coef())
    assert np.abs(num_grad(ll, b)).max() < 1e-4
    assert ll(b) == pytest.approx(f.loglik, abs=1e-9) and ll(np.zeros(2)) == pytest.approx(f.loglik_null, abs=1e-9)
    np.testing.assert_allclose(np.linalg.inv(-num_hessian(ll, b)), f.vcov().values, rtol=1e-4)


def test_an_offset_moves_the_linear_predictor():
    f = survx.cox(LHS + "x + offset(0.5 * x)", D)
    g = survx.cox(LHS + "x", D)
    assert np.asarray(f.coef())[0] == pytest.approx(np.asarray(g.coef())[0] - 0.5, abs=1e-9) and f.loglik == pytest.approx(g.loglik, abs=1e-9)
    new = {"x": [0.0, 1.0]}
    np.testing.assert_allclose(f.predict(new, times=[1, 3]).values, g.predict(new, times=[1, 3]).values, rtol=1e-9)
    np.testing.assert_allclose(f.predict(new), g.predict(new), atol=1e-9)


def test_robust_variance_is_the_sum_over_clusters():
    f = survx.cox(LHS + "x + arm + cluster(id)", D)
    infl = f.residuals("dfbeta").values
    by = np.array([infl[D["id"] == k].sum(0) for k in np.unique(D["id"])])
    np.testing.assert_allclose(by.T @ by, f.vcov().values, rtol=1e-10)
    np.testing.assert_allclose(survx.cox(LHS + "x + arm", D, robust=True).vcov().values, infl.T @ infl, rtol=1e-10)
    np.testing.assert_allclose(f.vcov_model.values, survx.cox(LHS + "x + arm", D).vcov().values)


def test_a_whole_number_weight_is_a_repeated_row_with_breslow_ties():
    k = np.arange(len(D["time"])) % 3
    rep = {c: np.repeat(v, k) for c, v in D.items()}
    a, b = survx.cox(LHS + "x + arm", D, weights=k, ties="breslow"), survx.cox(LHS + "x + arm", rep, ties="breslow")
    np.testing.assert_allclose(a.coef(), b.coef(), rtol=1e-8)
    np.testing.assert_allclose(a.vcov().values, b.vcov().values, rtol=1e-8)


def test_survival_is_the_breslow_estimator():
    f = survx.cox(LHS + "x", D)
    b, x, t, d = np.asarray(f.coef())[0], D["x"], D["time"], D["status"]
    H = lambda s: sum(1 / np.exp(b * x[t >= u]).sum() for u in t[(d == 1) & (t <= s)])
    for s in (0.5, 2.0, 5.0):
        np.testing.assert_allclose(f.predict({"x": [0, 1]}, times=s).values[:, 0], np.exp(-H(s) * np.exp(b * np.array([0, 1]))), rtol=1e-10)
    np.testing.assert_allclose(f.residuals(), d - np.array([H(s) for s in t]) * np.exp(b * x), atol=1e-10)
    assert f.predict(times=[1, 2]).values.shape == (150, 2) and f.predict({"x": [0]}, times=0).values[0, 0] == 1


def test_tt_is_the_likelihood_with_a_covariate_that_changes_in_time():
    f = survx.cox(LHS + "x + tt(x)", D, tt=np.log)
    x, t, d = D["x"], D["time"], D["status"]

    def ll(b):
        return sum((b[0] + b[1] * np.log(u)) * xi - np.log(np.exp((b[0] + b[1] * np.log(u)) * x[t >= u]).sum()) for u, xi in zip(t[d == 1], x[d == 1]))
    b = np.asarray(f.coef())
    assert ll(b) == pytest.approx(f.loglik, abs=1e-9) and np.abs(num_grad(ll, b)).max() < 1e-4
    e, V = survx.tt_effect(f, times=[1, 3]), f.vcov().values
    g = np.log([1, 3])
    np.testing.assert_allclose(e["log_hr"], b[0] + b[1] * g, atol=1e-12)
    np.testing.assert_allclose(e["se"], np.sqrt(V[0, 0] + g ** 2 * V[1, 1] + 2 * g * V[0, 1]), rtol=1e-12)


def test_functions_of_time_are_checked():
    fit = lambda g, rhs="x + tt(x)": survx.cox(LHS + rhs, D, tt=g)
    with pytest.raises(survx.InvalidTypeError, match="time only"):
        fit(lambda x, t: x * t)
    with pytest.raises(survx.InvalidInputError, match="finite value for every time"):
        fit(lambda t: np.where(t > 1, np.inf, t))
    with pytest.raises(survx.InvalidInputError, match="finite value for every time"):
        fit(lambda t: 1.0)
    with pytest.raises(survx.InvalidTypeError, match="must be a function"):
        fit("log")
    import math
    with pytest.raises(survx.InvalidTypeError, match="one numpy array"):
        fit(math.log)
    a, b = fit([np.log, np.sqrt], "tt(x) + tt(z)"), fit({"x": np.log, "z": np.sqrt}, "tt(x) + tt(z)")
    np.testing.assert_array_equal(a.coef(), b.coef())


def test_frailty_maximises_the_marginal_likelihood():
    """The marginal likelihood of Klein (1992) with the baseline increments of the fit is stationary in the coefficients and theta."""
    from math import lgamma
    f = survx.cox(LHS + "x + frailty(id)", D)
    x, t, d, id = D["x"], D["time"], D["status"], D["id"]
    bt, bh = f.basehaz["time"], f.basehaz["hazard"]
    H0 = np.array([bh[bt <= s].sum() for s in t])
    h0 = np.array([bh[bt == s].sum() if e else 1.0 for s, e in zip(t, d)])

    def ll(p):
        beta, th = p[0], np.exp(p[1])
        a, eta, out = 1 / th, beta * x, 0.0
        for k in range(25):
            i = id == k
            dk = d[i].sum()
            out += (d[i] * (np.log(h0[i]) + eta[i])).sum() + lgamma(a + dk) - lgamma(a) + a * np.log(a) - (a + dk) * np.log(a + (H0[i] * np.exp(eta[i])).sum())
        return out
    p = np.array([np.asarray(f.coef())[0], np.log(f.theta)])
    assert ll(p) == pytest.approx(f.loglik, abs=1e-6)
    assert np.abs(num_grad(ll, p)).max() < 1e-3
    c = f._clusters()
    dk = np.array([d[id == k].sum() for k in range(25)])
    Hk = np.array([(H0[id == k] * np.exp(p[0] * x[id == k])).sum() for k in range(25)])
    np.testing.assert_allclose(c["frailty"], (1 / f.theta + dk) / (1 / f.theta + Hk), rtol=1e-6)
    S = np.exp(-H0[0] * np.exp(p[0]))
    got = [f.predict({"x": [1.0]}, times=t[0], frailty=k).values[0, 0] for k in ("conditional", "marginal")]
    np.testing.assert_allclose(got, [S, (1 - f.theta * np.log(S)) ** (-1 / f.theta)], rtol=1e-9)
    assert list(f.to_frame(what="frailty").columns) == ["cluster", "n", "events", "frailty", "lower", "upper"] and len(f.to_frame()) == 1


def test_kinds_of_data_give_the_same_fit():
    want = np.asarray(survx.cox(LHS + "x + arm", D).coef())
    pd = pytest.importorskip("pandas")
    frame = pd.DataFrame(D)
    shuffled = frame.set_index(np.arange(len(frame))[::-1])
    for data in (frame, shuffled, frame.assign(arm=frame["arm"].astype("category")), {k: v.tolist() for k, v in D.items()}):
        np.testing.assert_array_equal(np.asarray(survx.cox(LHS + "x + arm", data).coef()), want)
    late = frame.assign(arm=pd.Categorical(frame["arm"], categories=["b", "a"]))
    assert survx.cox(LHS + "x + arm", late).coef().names == ["x", "arma"]


def test_polars_data():
    pl = pytest.importorskip("polars")
    np.testing.assert_array_equal(survx.cox(LHS + "x + arm", pl.DataFrame(D)).coef(), survx.cox(LHS + "x + arm", D).coef())


def test_a_fit_can_be_copied_and_stored():
    f = survx.cox(LHS + "x + arm + strata(g) + offset(o)", D)
    new = {"x": [0, 1], "arm": ["a", "b"], "g": ["u", "w"], "o": [0, 0]}
    for g in (pickle.loads(pickle.dumps(f)), copy.deepcopy(f)):
        assert repr(g) == repr(f)
        np.testing.assert_array_equal(g.predict(new, times=2).values, f.predict(new, times=2).values)
    assert f.update("~ . - arm").coef().names == ["x"] and f.update("~ .", ties="breslow").ties == "breslow"


def test_simulate_needs_the_covariates_and_a_seed():
    fit = survx.cox(LHS + "x", D)
    with pytest.raises(survx.SurvXError, match="newdata"):
        fit.simulate(rng=1)
    with pytest.raises(survx.SurvXError, match="rng"):
        fit.simulate(newdata={"x": [0, 1]})


# ---------------------------------------------------------------------------------------------- offsets of the formula layer
def test_offsets_leave_the_design_matrix():
    t = terms_formula(parse_formula("y ~ a + offset(w) + b:offset(v)"))
    assert t.term_labels == ["a"] and [t.var_names[i] for i in t.offset] == ["offset(w)", "offset(v)"]
    f = sx_frame(LHS + "x + offset(o) + offset(log(w))", D, offset_ok=True)
    assert f.colnames == ["x"]
    np.testing.assert_allclose(f.offset, D["o"] + np.log(D["w"]), rtol=1e-14)
    np.testing.assert_allclose(sx_new_offset(f, {"x": [1, 2], "o": [0, 1], "w": [1, 1]}), [0, 1])
    with pytest.raises(FormulaError, match=r"offset\(\) is not supported in SurvX formulas: offset\(o\)"):
        sx_frame(LHS + "x + offset(o)", D)


def test_offsets_of_single_causes():
    f = sx_frame(LHS + "x", D, offset_ok=True)
    values, formulas = sx_cause_offsets({2: "~ log(w)"}, D, f, 2)
    assert values[0] is None and formulas[0] is None
    np.testing.assert_allclose(values[1], np.log(D["w"]), rtol=1e-14)
    np.testing.assert_allclose(sx_new_cause_offset(formulas[1], 2, {"w": [1, np.e]}), [0, 1], atol=1e-15)
    for bad, text in (({3: "~ o"}, "1, ..., 2"), ({"a": "~ o"}, "cause numbers"), ({1: "y ~ o"}, "one-sided"), ([1], "must be a dict"), ({1: "~ o", "1": "~ w"}, "twice")):
        with pytest.raises(FormulaError, match=text):
            sx_cause_offsets(bad, D, f, 2)


@pytest.mark.parametrize("old,new,want", [("y ~ a + b", "~ . - b", "y ~ a"), ("y ~ a", "log(.) ~ .", None), ("y ~ a + offset(w)", ". ~ . + b", "y ~ a + b + offset(w)"), ("y ~ a", ". ~ . - 1", "y ~ a - 1"),
                                          ("y ~ a", "z ~ .:b", "z ~ a:b"), ("y ~ a", "~ 1", "y ~ 1"), ("y ~ a + b", "~ .^2", "y ~ a + b + a:b")])
def test_update_of_formulas(old, new, want):
    if want is not None:
        assert update_formula(old, new) == want


# ---------------------------------------------------------------------------------------------- figures
FITS = {"cox": lambda: survx.cox(LHS + "x + arm", D), "strata": lambda: survx.cox(LHS + "x + strata(g)", T), "frailty": lambda: survx.cox(LHS + "x + frailty(id)", D),
        "many": lambda: survx.cox(LHS + "x + frailty(pair)", {**D, "pair": np.arange(150) // 3})}
NEW = {"x": [-1, 0, 1, 2], "arm": ["a", "b", "a", "b"], "g": ["u", "v", "w", "u"]}
FIGURES = [("cox", {}), ("cox", {"newdata": NEW}), ("cox", {"newdata": NEW, "labels": ["a very long name of a profile", "b", "c", "a second long name"], "percent": True}),
           ("cox", {"newdata": NEW, "legend": False, "times": [0, 1, 2, 4], "grid": True}), ("strata", {}), ("strata", {"newdata": NEW}), ("frailty", {}), ("frailty", {"interval": False, "reference": False}),
           ("many", {}), ("frailty", {"which": "survival"}), ("frailty", {"which": "survival", "newdata": NEW, "percent": True})]


@pytest.mark.parametrize("name,args", FIGURES)
def test_figures_are_without_fault(name, args):
    result = FITS[name]().plot(**args)
    assert problems(result) == [] and len(result.plot_data()["time" if "time" in result.plot_data().names else "frailty"]) > 0
    plt.close("all")


def test_texts_of_the_figures_can_be_changed():
    for name, args in (("cox", {}), ("frailty", {}), ("frailty", {"which": "survival"})):
        r = FITS[name]().plot(title="T", subtitle=None, xlab="X", ylab="Y", caption="C", **args)
        assert r.ax.get_xlabel() == "X" and r.ax.get_ylabel() == "Y" and r.texts["title"].get_text() == "T"
        plt.close("all")
