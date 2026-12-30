"""model_guide(): the table of what each function accepts against the functions, the calls to run, the family step by hand, forms of the data, figures."""
import sys
import warnings

import numpy as np
import pytest

import survx

E1, E2 = "Event(time, status) ~ ", "Event(time, s) ~ "


@pytest.fixture(scope="module")
def data():
    r, n = np.random.default_rng(3), 300
    x, z, g = r.normal(size=n), r.normal(size=n), r.choice(["a", "b"], n)
    t1, t2, c = r.exponential(4 * np.exp(-0.5 * x)), 5 * r.weibull(1.5, n), r.uniform(1, 9, n)
    time = np.minimum(np.minimum(t1, t2), c)
    s = np.where(time == c, 0, np.where(time == t1, 1, 2))
    return {"time": time, "status": (s > 0).astype(int), "s": s, "x": x, "z": z, "g": g, "id": np.arange(n) % 50, "e0": 0.3 * time, "L": np.maximum(time - 0.2, 0), "R": time + 0.2}


def fails(call):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            call()
        except survx.SurvXError:
            return True
    return False


def test_what_each_function_accepts(data):
    tables, d = sys.modules["survx._guide_tables"], data
    right = dict(entry="x", cluster="x + cluster(id)", strata="x + strata(g)", offset="x + offset(z)", frailty="x + frailty(id)", interval="x")
    whole = {"km", "aj", "hazard_np", "turnbull", "rmtl", "landmark1", "rmst"}
    more = {"turnbull": dict(B=0), "rmtl": dict(tau=2), "landmark1": dict(landmarks=[0.3], horizon=2), "landmark": dict(landmarks=[0.3], horizon=2, model="fg"), "cifreg_binom": dict(time=2),
            "fg_path": dict(nlambda=5, folds=3, rng=1), "rforest": dict(ntree=20, rng=1)}
    for kind, status in (("single", "status"), ("competing", "s")):
        for name, accepts in tables.CAPS[kind].items():
            if name in ("causal_forest", "rmst"):
                continue
            key = "landmark1" if name == "landmark" and kind == "single" else name
            for feature, ok in accepts.items():
                left = "Interval(L, R)" if feature == "interval" else f"Event(time, {status}, entry=e0)" if feature == "entry" else f"Event(time, {status})"
                extra = {"times": 1, "type": "survival" if kind == "single" else "cuminc"} if name == "pseudo_glm" else more.get(key, {})
                call = lambda: getattr(survx, name)(f"{left} ~ {'g' if key in whole else right[feature]}", d, **extra)
                assert fails(call) == (not ok), (kind, name, feature)


@pytest.mark.parametrize("goal", ["effect", "prediction", "extrapolation", "description"])
def test_every_call_runs(data, goal):
    for formula, more in ((E1 + "x + g", {}), (E2 + "x + g", dict(estimand="both"))):
        t = survx.model_guide(formula, data, goal=goal, **more).table("models")
        said = [c.replace("<landmark times>", "[0.5]").replace("<treatment column>", "'arm'") for c, r in zip(t["call"], t["role"]) if r in ("recommended", "alternative")]
        assert said and all(said)
        for c in said:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                eval(c, {**vars(survx), "np": np, "data": {**{k: data[k] for k in data}, "arm": np.arange(len(data["x"])) % 2}})
        assert not any(c for c, r in zip(t["call"], t["role"]) if r.startswith("not"))


def test_family_step_by_hand(data):
    g = survx.model_guide(E1 + "x", data, goal="extrapolation", horizon=30, times=2)
    t = g.table("families")
    b = survx.parsurv(E1 + "x", data, baseline="weibull")
    k = len(b.coefficients)
    np.testing.assert_allclose([t["aic"][1], t["bic"][1]], [2 * k - 2 * b.loglik, np.log(data["status"].sum()) * k - 2 * b.loglik], rtol=1e-12)
    np.testing.assert_allclose(t["S(2)"][1], np.asarray(b.predict({"x": [data["x"].mean()]}, times=[2]))[0, 0], rtol=1e-12)
    n, stats = g.table("nested"), pytest.importorskip("scipy.stats")
    np.testing.assert_allclose(n["p"], stats.chi2.sf(n["statistic"], n["df"]), rtol=1e-9)
    # competing events: the hazard of one cause, the others censored
    t = survx.model_guide(E2 + "x", data, goal="description", estimand="rate", cause=2).table("families")
    np.testing.assert_allclose(t["loglik"][1], survx.parsurv(E1 + "x", {**data, "status": (data["s"] == 2).astype(int)}).loglik, rtol=1e-10)


def test_status_and_data_in_every_form(data):
    pd = pytest.importorskip("pandas")
    want = survx.model_guide(E2 + "x + g", data, goal="extrapolation", estimand="both", horizon=20)
    text = pd.Categorical.from_codes(data["s"], ["censored", "relapse", "death"])
    for formula, d in ((E2 + "x + g", pd.DataFrame(data)), ("Event(status=s, time=time) ~ x + g", data), (E2 + "x + g", {**data, "s": text}),
                       (E2 + ".", {k: data[k] for k in ("time", "s", "x", "g")})):
        got = survx.model_guide(formula, d, goal="extrapolation", estimand="both", horizon=20)
        np.testing.assert_allclose(got.families["aic"], want.families["aic"], rtol=1e-10)
        np.testing.assert_allclose(got.direct["aic"], want.direct["aic"], rtol=1e-8)
        assert repr(got).count("\n") == repr(want).count("\n") and got.profile["value"].tolist() == pytest.approx(want.profile["value"].tolist(), nan_ok=True)
    few = {**data, "x": np.where(np.arange(300) < 4, np.nan, data["x"])}
    assert survx.model_guide(E1 + "x", few, goal="effect").n == 296


def test_figures(data):
    plt = pytest.importorskip("matplotlib.pyplot")
    one = survx.model_guide(E1 + "x + g", data, goal="extrapolation", horizon=20)
    many = survx.model_guide(E2 + "x + g", data, goal="effect", estimand="both")
    f = one.plot()
    assert "Kaplan-Meier" in f.lines and f.texts["title"].get_text().startswith("Survival")
    t = f.plot_data()
    k = next(iter(survx.km(E1 + "1", data).curves.values()))
    own = t["curve"] == "Kaplan-Meier"
    np.testing.assert_allclose(t["value"][own][1:1 + len(k["surv"])], k["surv"])
    t = one.plot(what="loglog", interval=False).plot_data()
    line = t["curve"] == "Weibull fit"
    np.testing.assert_allclose(np.diff(np.diff(t["value"][line]) / np.diff(t["x"][line])), 0, atol=1e-6)
    assert set(one.plot(what="hazard", families="all").lines) == {"Observed (smoothed)", *one.fits}
    assert set(one.plot(what="hazard", families=["weibull"], followup=False).lines) == {"Observed (smoothed)", "weibull"}
    assert list(one.plot(what="survival", fitted=False, atrisk=False, title=None).lines) == ["Kaplan-Meier"]
    assert len(many.plot().lines) == 4
    r = many.plot(what="ratios").plot_data()
    np.testing.assert_allclose(r["estimate"][(r["curve"] == "cause-specific, cause 1") & (r["term"] == "x")], np.exp(survx.csc(E2 + "x + g", data).coef()["cause1"]["x"]))
    np.testing.assert_allclose(r["upper"][(r["curve"] == "subdistribution, cause 2") & (r["term"] == "x")], np.exp(np.asarray(survx.fg(E2 + "x + g", data, cause=2).confint())[0, 1]))
    assert not many.plot(what="ratios", interval=False, reference=False).bands
    entry = survx.model_guide("Event(time, status, entry=e0) ~ x", data, goal="effect")
    assert entry.plot().texts["title"].get_text().startswith("Observed")
    interval = survx.model_guide("Interval(L, R) ~ x", data, goal="extrapolation", horizon=20)
    none = survx.model_guide(E2 + "1", data, goal="effect", estimand="rate")
    for x, what, text in ((one, "ratios", "competing events"), (many, "survival", "one event type"), (entry, "loglog", "delayed entry"), (interval, "auto", "interval-censored"), (none, "ratios", "no covariates")):
        with pytest.raises(survx.InvalidInputError, match=text):
            x.plot(what=what)
    with pytest.raises(survx.InvalidInputError, match="not fitted by the guide"):
        one.plot(families="cox")
    plt.close("all")


def test_with_other_functions(data):
    g = survx.model_guide(E1 + "x", data, goal="effect")
    assert g.nobs() == 300 and survx.methods_used(g) is not None
    for call in (g.predict, g.coef, g.vcov, g.confint, g.logLik, g.residuals, g.update, g.formula, g.model_matrix, g.AIC):
        with pytest.raises(survx.UndefinedMethodError, match="guide"):
            call()
    with pytest.raises(survx.SurvXError, match="table of recommendations"):
        survx.assess(g, data=data, times=1)
    with pytest.raises(survx.InvalidInputError, match="only with scan=True"):
        survx.model_guide(E1 + "x", data, goal="effect", families="cox")
    with pytest.raises(survx.InvalidInputError, match="no 'families' table"):
        g.to_frame("families")


def test_calls_with_non_proportional_covariates():
    """The calls take the covariates without proportional hazards into account, and they run."""
    r = np.random.default_rng(4)
    n = 500
    x, g = r.normal(size=n), r.choice(["a", "b"], n)
    t = 2 * r.exponential(size=n) ** (np.where(g == "a", 1.4, 0.5) * np.exp(0.6 * x))              # the shape of the hazard depends on x and g
    data = {"x": x, "z": r.normal(size=n), "g": g, "time": t, "status": r.binomial(1, 0.85, n)}
    guide = survx.model_guide("Event(time, status) ~ x + z + g", data, goal="effect")
    call = dict(zip(guide.table("models")["model"], guide.table("models")["call"]))
    assert "tt(x)" in call["cox"] and "strata(g)" in call["cox"] and "anc=" in call["parsurv"]
    for name in ("cox", "parsurv"):
        eval(call[name], {**vars(survx), "np": np, "data": data})
    assert 'baseline="rp", df=3, anc={"gamma1": "~ x"}' in call["parsurv"]
    assert "In short:" in str(guide) and "one hazard ratio does not describe" in str(guide)


def test_without_covariates_no_regression_model(data):
    for goal in ("effect", "prediction"):
        t = survx.model_guide(E1 + "1", data, goal=goal).table("models")
        k = list(t["model"]).index("cox")
        assert t["role"][k] == "not for this data" and "at least one covariate" in t["why"][k]


def test_report(tmp_path):
    import pandas as pd
    g, n = np.random.default_rng(5), 200
    x = g.normal(size=n)
    a, b, c = g.exponential(1 / (0.3 * np.exp(0.6 * x))), g.exponential(1 / 0.15, n), g.uniform(0.5, 6, n)
    time = np.minimum(np.minimum(a, b), c)
    s = np.where(time == c, 0, np.where(time == a, 1, 2))
    d = pd.DataFrame({"x": x, "time": time, "s": s, "e": (s == 1).astype(int), "en": time / 3, "l": np.maximum(time - 0.3, 0), "r": np.where(s == 1, time + 0.3, np.inf)})
    f = tmp_path / "g.html"
    for formula, options, figures in (("Event(time, e) ~ x", dict(goal="extrapolation", horizon=10), 3), ("Event(time, s) ~ x", dict(goal="effect", estimand="rate"), 2),
                                      ("Event(time, s) ~ 1", dict(goal="description", estimand="risk"), 1), ("Event(time, e, entry = en) ~ x", dict(goal="effect"), 1),
                                      ("Interval(l, r) ~ x", dict(goal="effect"), 0)):
        q = survx.model_guide(formula, d, **options)
        survx.report(q, f)
        p = f.read_text(encoding="utf-8")
        assert p.count("data:image/png;base64,") == figures and "Figure not drawn" not in p and p.rstrip().endswith("</html>") and "Functions of the package for this question" in p
        assert q.model_call == f"model_guide({formula!r}, data, " + ", ".join(f"{k}={v!r}" for k, v in options.items()) + ")"
    assert "exact or right-censored times" in p


def test_prediction_without_proportional_hazards():
    """The spline model with effects changing over time comes first, and the parsurv() call of every family runs."""
    from survx.model_guide import _calls
    r = np.random.default_rng(4)
    n = 500
    x = r.normal(size=n)
    data = {"x": x, "z": r.normal(size=n), "time": 2 * r.exponential(size=n) ** np.exp(0.6 * x), "status": r.binomial(1, 0.85, n)}
    f = "Event(time, status) ~ x + z"
    guide = survx.model_guide(f, data, goal="prediction", compare=True, folds=2, rng=1)
    m = guide.table("models")
    role, call = dict(zip(m["model"], m["role"])), dict(zip(m["model"], m["call"]))
    assert role["parsurv"] == "recommended" and role["cox"] == "alternative"
    assert 'baseline="rp", df=3, anc={"gamma1": "~ x"}' in call["parsurv"]
    assert "effects changing with time (rp3)" in set(guide.comparison.to_frame()["model"])
    for b in (None, "exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma", "rp2", "rp4"):
        text = _calls(f, f, 1, 1, 1.0, b, None, False, {"cox": {"num": ["x"], "fac": []}}, False)["parsurv"]
        fit = eval(text, {**vars(survx), "data": data})
        assert np.asarray(fit.predict({"x": [0.0], "z": [0.0]}, times=1)).shape == (1, 1)
