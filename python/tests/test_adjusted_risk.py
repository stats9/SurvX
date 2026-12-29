"""adjusted_risk(): the three estimators against formulas written here with numpy, invariances, the bootstrap, kinds of data, figures, report() and refused calls."""
import pickle
import warnings

import numpy as np
import pytest

import survx

pytest.importorskip("matplotlib").use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_checks import problems  # noqa: E402

ONE, TWO = "Event(time, event) ~ trt + z", "Event(time, status) ~ trt + z"


@pytest.fixture(scope="module")
def data():
    r = np.random.default_rng(3)
    n, z = 300, None
    z = r.normal(size=n)
    trt = np.where(r.uniform(size=n) < 1 / (1 + np.exp(-0.8 * z)), "b", "a")
    a, b, c = r.exponential(4 * np.exp(-0.4 * z + 0.4 * (trt == "b"))), r.exponential(9, n), r.uniform(1, 9, n)
    t = np.minimum(np.minimum(a, b), c)
    s = np.where(c < np.minimum(a, b), 0, np.where(a < b, 1, 2))
    return {"time": t, "status": s, "event": (s > 0).astype(int), "trt": trt, "z": z, "id": np.repeat(np.arange(60), 5), "w": r.integers(1, 4, n).astype(float)}


def logistic(X, y):
    b = np.zeros(X.shape[1])
    for _ in range(50):
        p = 1 / (1 + np.exp(-X @ b))
        b = b + np.linalg.solve(X.T @ (X * (p * (1 - p))[:, None]), X.T @ (y - p))
    return 1 / (1 + np.exp(-X @ b))


def weighted_cif(t, s, w, cause, at):
    S, F, out = 1.0, 0.0, {}
    for u in np.unique(t[s > 0]):
        Y = w[t >= u].sum()
        F += S * w[(t == u) & (s == cause)].sum() / Y
        S *= 1 - w[(t == u) & (s > 0)].sum() / Y
        out[u] = F
    keys = np.array(list(out))
    return np.array([0.0 if not (keys <= v).any() else out[keys[keys <= v].max()] for v in at])


def risks(x, method):
    own = x.risk["method"] == method
    return x.risk["risk"][own].reshape(len(x.levels), -1)


@pytest.mark.parametrize("cause", [1, 2])
def test_weighting_by_hand(data, cause):
    x = survx.adjusted_risk(survx.csc(TWO, data), data, "trt", times=[1, 3], cause=cause, method="ipw", B=0)
    b = data["trt"] == "b"
    p = logistic(np.column_stack([np.ones(300), data["z"]]), b.astype(float))
    w = np.where(b, b.mean() / p, (1 - b.mean()) / (1 - p))
    want = [weighted_cif(data["time"][k], data["status"][k], w[k], cause, [1, 3]) for k in (~b, b)]
    np.testing.assert_allclose(risks(x, "ipw"), want, rtol=1e-9)
    ess = [w[k].sum() ** 2 / (w[k] ** 2).sum() for k in (~b, b)]
    np.testing.assert_allclose(x.ps.weights["ess"], ess, rtol=1e-9)
    np.testing.assert_allclose(x.ps.ps_range["max"], [(1 - p).max(), p.max()], rtol=1e-9)


def test_standardisation_by_hand(data):
    fit = survx.cox(ONE, data)
    x = survx.adjusted_risk(fit, data, "trt", times=[1, 3], B=0)
    want = [1 - np.asarray(fit.predict({**data, "trt": np.full(300, v)}, times=[1, 3], type="survival")).mean(axis=0) for v in "ab"]
    np.testing.assert_allclose(risks(x, "gformula"), want, rtol=1e-12)
    np.testing.assert_allclose(x.contrast["ratio"], np.divide(want[1], want[0]), rtol=1e-12)


def test_without_augmentation_by_hand(data):
    """Bai et al. (2013): m + 1(A = a)/e {1(T <= t, cause)/G(T-) - m}, G the Kaplan-Meier estimate of the censoring distribution."""
    fit = survx.csc(TWO, data)
    x = survx.adjusted_risk(fit, data, "trt", times=[1, 3], method="aiptw", censoring="~ 1", augment=False, B=0)
    b, t, s = data["trt"] == "b", data["time"], data["status"]
    p = logistic(np.column_stack([np.ones(300), data["z"]]), b.astype(float))
    G = np.array([np.prod([1 - 1 / (t >= u).sum() for u in t[(s == 0) & (t < v)]]) for v in t])
    for k, (own, e, name) in enumerate([(~b, 1 - p, "a"), (b, p, "b")]):
        m = np.asarray(fit.predict({**data, "trt": np.full(300, name)}, times=[1, 3], cause=1))
        y = ((t[:, None] <= [1, 3]) & (s == 1)[:, None]) / G[:, None]
        phi = m + (own / e)[:, None] * (y - m)
        np.testing.assert_allclose(risks(x, "aiptw")[k], phi.mean(axis=0), rtol=1e-9)
        se = x.risk["se"].reshape(2, -1)[k]
        np.testing.assert_allclose(se, phi.std(axis=0) / np.sqrt(300), rtol=1e-9)


def test_case_weights_are_repeated_rows(data):
    again = np.repeat(np.arange(300), data["w"].astype(int))
    long = {k: v[again] for k, v in data.items()}
    for fn, f, o in ((survx.cox, ONE, {"ties": "breslow"}), (survx.fg, TWO, {})):                # Efron's correction treats repeated rows as ties
        a = survx.adjusted_risk(fn(f, data, weights=data["w"], **o), data, "trt", times=[1, 3], method="both", B=0)
        b = survx.adjusted_risk(fn(f, long, **o), long, "trt", times=[1, 3], method="both", B=0)
        np.testing.assert_allclose(a.risk["risk"], b.risk["risk"], rtol=1e-6)


def test_the_result_of_time_effects_is_used(data):
    fit = survx.cox(ONE, data)
    te = survx.time_effects(fit, fix={"trt": "log"})
    a, b = (survx.adjusted_risk(f, data, "trt", times=[1, 3], method="all", B=0) for f in (te, fit))
    want = [1 - np.asarray(te.predict({**data, "trt": np.full(300, v)}, times=[1, 3])).mean(axis=0) for v in "ab"]
    np.testing.assert_allclose(risks(a, "gformula"), want, rtol=1e-12)
    np.testing.assert_allclose(risks(a, "ipw"), risks(b, "ipw"), rtol=1e-12)
    assert abs(risks(a, "aiptw") - risks(b, "aiptw")).max() > 1e-6


def test_kinds_of_data(data):
    pd, fit = pytest.importorskip("pandas"), survx.cox(ONE, data)
    want = survx.adjusted_risk(fit, data, "trt", times=3, method="all", B=20, rng=1)
    frame = pd.DataFrame(data)
    frame["trt"] = pd.Categorical(frame["trt"], categories=["a", "b"])
    one = survx.adjusted_risk(survx.cox(ONE, frame), frame, "trt", times=3, method="all", B=20, rng=1)
    np.testing.assert_allclose(one.risk["upper"], want.risk["upper"], rtol=1e-9)
    assert one.levels == ["a", "b"]
    frame["trt"] = pd.Categorical(frame["trt"].astype(str), categories=["b", "a"])                     # the first level is the reference
    assert survx.adjusted_risk(survx.cox(ONE, frame), frame, "trt", times=3, B=0).levels == ["b", "a"]
    logical = {**data, "trt": data["trt"] == "b"}
    two = survx.adjusted_risk(survx.cox(ONE, logical), logical, "trt", times=3, method="all", B=0)
    np.testing.assert_allclose(two.risk["risk"], want.risk["risk"], rtol=1e-9)
    order = np.random.default_rng(1).permutation(300)
    mixed = {k: v[order] for k, v in data.items()}
    np.testing.assert_allclose(survx.adjusted_risk(survx.cox(ONE, mixed), mixed, "trt", times=3, method="all", B=0).risk["risk"], want.risk["risk"], rtol=1e-9)


def test_the_bootstrap_resamples_clusters_and_is_reproducible(data):
    fit = survx.cox(ONE + " + cluster(id)", data)
    a, b, c = (survx.adjusted_risk(fit, data, "trt", times=3, B=20, rng=k) for k in (4, 4, 5))
    assert np.array_equal(a.risk["se"], b.risk["se"]) and not np.array_equal(a.risk["se"], c.risk["se"])
    assert a.ok == 20 and a.settings.seed == 4
    plain = survx.adjusted_risk(survx.cox(ONE, data), data, "trt", times=3, B=20, rng=4)
    assert not np.array_equal(a.risk["se"], plain.risk["se"])
    assert np.isfinite(survx.adjusted_risk(fit, data, "trt", times=3, B=20, rng=np.random.default_rng(1)).risk["se"]).all()


def test_a_perfectly_separated_treatment_is_named(data):
    d = {**data, "trt": np.where(data["z"] > 0.1, "b", "a")}
    with pytest.warns(UserWarning, match="separate the treatment values completely"):
        survx.adjusted_risk(survx.cox(ONE, d), d, "trt", times=3, method="ipw", B=0)
    d = {**data, "code": (data["trt"] == "b").astype(float)}
    with pytest.warns(UserWarning, match="separate the treatment values completely"):
        survx.adjusted_risk(survx.cox(ONE, d), d, "trt", times=3, method="ipw", ps_formula="trt ~ code", B=0)


@pytest.mark.parametrize("case", ["both", "aiptw", "gformula", "three"])
def test_figures(data, case):
    d = {**data, "arm": np.array(["low", "middle dose of the drug", "high"])[np.random.default_rng(2).integers(0, 3, 300)]}
    fit, t = (survx.csc("Event(time, status) ~ arm + z", d), "arm") if case == "three" else (survx.cox(ONE, d), "trt")
    x = survx.adjusted_risk(fit, d, t, times=[1, 3], method="all" if case == "three" else case, B=20, rng=1)
    f = x.plot()
    assert problems(f) == []
    assert set(f.plot_data().names) >= {"method", "level", "time", "risk", "lower", "upper"}
    axes = [a for a in f.fig.axes if a.get_visible()]
    assert len(axes) == {"both": 2, "three": 3}.get(case, 1)
    assert len({a.get_ylim() for a in axes}) == 1                              # one scale for the panels
    bare = x.plot(interval=False, reference=False, legend=False, title="T", subtitle=None, xlab="u", ylab="v", caption=None, col=["black"] * len(x.levels))
    assert not any(a.collections for a in bare.fig.axes)
    assert problems(bare) == []
    plt.close("all")


def test_report_and_pickle(data, tmp_path):
    x = survx.adjusted_risk(survx.csc(TWO, data), data, "trt", times=[1, 3], method="all", B=20, rng=1)
    survx.report(x, tmp_path / "a.html")
    page = (tmp_path / "a.html").read_text(encoding="utf-8")
    for text in ("<!DOCTYPE html>", "data:image/png;base64", "Adjusted absolute risks", "Balance", "Aalen-Johansen", "20 bootstrap samples", "Causal interpretation", "Robins"):
        assert text in page, text
    assert repr(pickle.loads(pickle.dumps(x))) == repr(x)
    assert list(x.to_frame("contrast").columns)[:4] == ["method", "level", "reference", "time"]
    assert "coef() is not defined for the result of adjusted_risk()" in str(pytest.raises(survx.UndefinedMethodError, x.coef).value)


def test_refusals(data):
    fit = survx.cox(ONE, data)
    go = lambda f=fit, d=data, t="trt", **k: survx.adjusted_risk(f, d, t, **{"B": 0, **k})
    cases = [(lambda: go(B=20), "rng"), (lambda: go(survx.km("Event(time, event) ~ trt", data)), "takes a model fitted by cox"), (lambda: go(t=1), "name of a column"),
             (lambda: go(survx.roc_curve(data["z"], data["time"], data["event"], times=2)), "describes the accuracy"), (lambda: go(d={k: v for k, v in data.items() if k != "z"}), "does not have the variables of the model: z"),
             (lambda: go(survx.landmark(TWO, data, model="csc", landmarks=[0, 1], horizon=2)), "landmark"), (lambda: go(method="odds"), "method"), (lambda: go(censoring=3, method="aiptw"), "one-sided"),
             (lambda: go().to_frame("balance"), "no treatment model"), (lambda: go(method="both").plot(method="aiptw"), "one or several of the methods"), (lambda: go(cause=[1, 2]), "cause")]
    for f, text in cases:
        with pytest.raises(survx.SurvXError, match=text), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            f()
    with pytest.warns(UserWarning, match="threads = has no effect"):
        go(threads=1)


def test_the_memory_limit_is_told(data, monkeypatch):
    monkeypatch.setattr(survx.adjusted_risk, "MAX_CELLS", 1e4)
    with pytest.raises(survx.InvalidInputError, match="needs about .* MB .*300 subjects"):
        survx.adjusted_risk(survx.cox(ONE, data), data, "trt", times=3, method="aiptw", B=0)


def test_the_treatment_model_does_not_depend_on_the_units(data):
    def go(z):
        d = {**data, "z": z}
        return survx.adjusted_risk(survx.cox(ONE, d), d, "trt", times=3, method="ipw", B=0).risk["risk"]
    want = go(data["z"])
    for z in (data["z"] * 1e-8, data["z"] * 1e8, data["z"] + 1e6):
        np.testing.assert_allclose(go(z), want, rtol=1e-9)
    p = logistic(np.column_stack([np.ones(300), data["z"]]), (data["trt"] == "b").astype(float))
    d = {**data, "z": data["z"] * 1e-8}
    x = survx.adjusted_risk(survx.cox(ONE, d), d, "trt", times=3, method="ipw", B=0)
    np.testing.assert_allclose(x.ps.ps_range["max"][1], p.max(), rtol=1e-9)


# ---------------------------------------------------------------------------------------------- other target populations
def balancing(estimand, e, b):
    """Weights of a binary treatment from the probability e of b (Li, Morgan and Zaslavsky 2018, Table 1; Li and Greene 2013, eq. 2)."""
    h = {"ATT": e, "ATC": 1 - e, "overlap": e * (1 - e), "matching": np.minimum(e, 1 - e)}[estimand]
    return h / np.where(b, e, 1 - e), h


BALANCED = ["ATT", "ATC", "overlap", "matching"]


@pytest.mark.parametrize("estimand", BALANCED)
def test_target_populations_by_hand(data, estimand):
    at, b, fit = [2.0, 4.0], data["trt"] == "b", survx.csc(TWO, data)
    x = survx.adjusted_risk(fit, data, "trt", times=at, method="both", B=0, estimand=estimand)
    w, h = balancing(estimand, logistic(np.column_stack([np.ones(300), data["z"]]), b.astype(float)), b)
    np.testing.assert_allclose(x.weights(), w, rtol=1e-8)
    np.testing.assert_allclose(risks(x, "ipw"), [weighted_cif(data["time"][k], data["status"][k], w[k], 1, at) for k in (~b, b)], rtol=1e-8)
    h = {"ATT": b, "ATC": ~b}.get(estimand, h)
    want = [np.average(np.asarray(fit.predict({**data, "trt": np.full(300, v)}, times=at, cause=1)).reshape(300, 2), axis=0, weights=h) for v in "ab"]
    np.testing.assert_allclose(risks(x, "gformula"), want, rtol=1e-8)
    assert x.focal == {"ATT": "b", "ATC": "a"}.get(estimand)


@pytest.mark.parametrize("estimand", ["ATE", *BALANCED])
def test_the_standard_error_is_the_infinitesimal_jackknife(data, estimand):
    """The derivative of the weighted estimate with respect to the case weight of each subject, treatment model included, by central differences."""
    at, b, n = 3.0, data["trt"] == "b", 300
    X = np.column_stack([np.ones(n), data["z"]])

    def estimate(c):
        beta = np.zeros(2)
        for _ in range(30):
            p = 1 / (1 + np.exp(-X @ beta))
            beta = beta + np.linalg.solve(X.T @ (X * (c * p * (1 - p))[:, None]), X.T @ (c * (b - p)))
        p = 1 / (1 + np.exp(-X @ beta))
        w = c * (1 / np.where(b, p, 1 - p) if estimand == "ATE" else balancing(estimand, p, b)[0])
        return np.array([weighted_cif(data["time"][k], data["status"][k], w[k], 1, [at])[0] for k in (~b, b)])
    step, move = 1e-4, np.eye(n)
    slope = np.array([(estimate(1 + step * m) - estimate(1 - step * m)) / (2 * step) for m in move])
    x = survx.adjusted_risk(survx.csc(TWO, data), data, "trt", times=at, method="ipw", B=0, estimand=estimand)
    np.testing.assert_allclose(x.risk["se"], np.sqrt((slope ** 2).sum(axis=0)), rtol=1e-5)
    np.testing.assert_allclose(x.contrast["se"], np.sqrt(((slope[:, 1] - slope[:, 0]) ** 2).sum()), rtol=1e-5)


def test_overlap_weights_balance_the_covariates_exactly(data):
    x = survx.adjusted_risk(survx.cox(ONE, data), data, "trt", times=3, method="ipw", B=0, estimand="overlap")
    assert np.max(np.abs(x.ps.smd["after"])) < 1e-10                              # Li, Morgan and Zaslavsky (2018), Theorem 3


def test_weights_in_other_models_and_missing_rows(data):
    z = data["z"].copy()
    z[[4, 9]] = np.nan
    d = {**data, "z": z}
    x = survx.adjusted_risk(survx.cox(ONE, d), d, "trt", times=3, method="ipw", B=0, estimand="overlap")
    w = x.weights()
    assert len(w) == 300 and list(np.flatnonzero(np.isnan(w))) == [4, 9]
    t = x.table("weights")
    assert t.names == ["row", "level", "ps_a", "ps_b", "weight"] and list(t["row"][:5]) == [0, 1, 2, 3, 5]
    np.testing.assert_allclose(t["ps_a"] + t["ps_b"], 1)
    keep = ~np.isnan(w)
    own = {k: v[keep] for k, v in data.items()}
    m = survx.cox("Event(time, event) ~ trt + cluster(id)", own, weights=w[keep])
    assert np.isfinite(m.coef()).all()


def test_clusters_enter_the_analytic_standard_errors(data):
    """Clusters of identical subjects: the standard error is that of the subjects alone."""
    twice = {k: np.concatenate([v, v]) for k, v in data.items()} | {"pair": np.tile(np.arange(300), 2)}
    for method in ("ipw", "aiptw"):
        for estimand in ("ATE", "overlap"):
            one, two = (survx.adjusted_risk(survx.cox(f, d, ties="breslow"), d, "trt", times=3, method=method, B=0, estimand=estimand, censoring="~ 1" if method == "aiptw" else None)
                        for f, d in ((ONE, data), (ONE + " + cluster(pair)", twice)))
            np.testing.assert_allclose(two.risk["se"], one.risk["se"], rtol=1e-6)


@pytest.mark.parametrize("which", ["propensity", "balance"])
@pytest.mark.parametrize("case", ["two", "three", "four", "many"])
def test_figures_of_the_treatment_model(data, which, case):
    r = np.random.default_rng(2)
    arms = ["low", "middle dose of the drug", "high", "none"][: {"three": 3, "four": 4}.get(case, 2)]
    d = {**data, "arm": np.array(arms, dtype=object)[r.integers(0, len(arms), 300)], "a_very_long_name_of_a_covariate_of_the_model": r.normal(size=300)}
    d |= {f"v{i}": r.normal(size=300) for i in range(34)} if case == "many" else {}
    more = " + ".join(["z", *(k for k in d if k.startswith(("v", "a_v")))])
    x = survx.adjusted_risk(survx.cox(f"Event(time, event) ~ arm + {more}", d), d, "arm", times=3, method="ipw", B=0, estimand="overlap")
    f = x.plot(which=which)
    assert problems(f) == []
    assert len(f.fig.axes) == ({"three": 3, "four": 4}.get(case, 1) if which == "propensity" else len(arms) - 1)
    table = f.plot_data()
    if which == "propensity" and case == "two":
        assert table["before"].sum() == 300 and np.isclose(table["after"].sum(), x.ps.weight.sum())
    bare = x.plot(which=which, reference=False, legend=False, title="T", subtitle=None, xlab="u", ylab="v", caption=None, col="black")
    assert problems(bare) == []
    plt.close("all")


def test_refusals_of_the_target_population(data):
    fit = survx.cox(ONE, data)
    call = lambda **a: survx.adjusted_risk(fit, data, "trt", times=3, B=0, **a)
    for a, text in (({"estimand": "ATO"}, "estimand"), ({"focal": "b"}, "it has no meaning"), ({"estimand": "ATT", "focal": ["b"]}, "focal must be one of"),
                    ({"estimand": "matching", "trim": 0.1, "method": "ipw"}, "no extreme values")):
        with pytest.raises(survx.SurvXError, match=text):
            call(**a)
    x = call()
    for f in (x.weights, lambda: x.table("weights"), lambda: x.plot(which="balance")):
        with pytest.raises(survx.InvalidInputError, match="no treatment model|has none"):
            f()
    with pytest.raises(survx.SurvXError, match="which must be one of"):
        x.plot(which="ps")
    with pytest.raises(survx.InvalidInputError, match="no covariates"):
        survx.adjusted_risk(survx.cox("Event(time, event) ~ trt", data), data, "trt", times=3, method="ipw", B=0).plot(which="balance")


def test_report_of_a_target_population(data, tmp_path):
    x = survx.adjusted_risk(survx.csc(TWO, data), data, "trt", times=3, method="all", B=0, estimand="ATT")
    survx.report(x, tmp_path / "a.html")
    page = (tmp_path / "a.html").read_text(encoding="utf-8")
    for text in ("over the target population: the subjects with trt = b", "balancing weights", "Augmented propensity score weighting", "Zeng S, Li F"):
        assert text in page, text
    assert "Inverse probability of treatment weighting" not in page


def test_the_two_forms_of_the_weighted_variance():
    """Without clusters the squares are written out, with clusters the influences are formed one by one: clusters of one subject must give the same standard errors."""
    from survx._lib import lib
    for seed in range(40):
        r = np.random.default_rng(seed)
        n, K = 150, 2 + seed % 3
        X, arm = np.c_[np.ones(n), r.normal(size=(n, 2))], r.integers(0, K, n).astype(np.int32)
        P, w, h = np.empty(n * K), np.empty(n), np.empty(n)
        lib.sc_mlogit(n, 3, X, arm, K, P, np.zeros(1, np.int32), None)
        lib.sc_balancing_weights(n, K, P, arm, seed % 4, 0, 0.0, w, h, None)
        t, s = np.ceil(r.exponential(size=n) * 9) / 9, r.integers(0, 3, n).astype(np.int32)
        entry, at = t * r.uniform(size=n) * 0.6 if seed % 2 else None, np.array([1.0, 0.0, 0.3, 9.0, 0.7])
        made = []
        for cluster in (None, np.arange(n, dtype=np.int32)):
            out = [np.empty(k * 5) for k in (K, K, K - 1, K - 1)]
            assert lib.sc_balanced_cif(n, 3, K, X, P, arm, t, s, entry, 1, seed % 4, 0, w, None, cluster, 5, at, *out) == 0
            made.append(np.concatenate(out))
        np.testing.assert_allclose(made[0], made[1], rtol=0, atol=1e-11)
