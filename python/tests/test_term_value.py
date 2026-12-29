"""term_value(): the tests and criteria by hand (partial likelihood in numpy), the bootstrap and the folds against fits made one by one, forms of the data, figure."""
import copy

import numpy as np
import pytest

import survx

F = "Event(time, status) ~ x + z + u"


@pytest.fixture(scope="module")
def data():
    r, n = np.random.default_rng(5), 200
    x, z, u = r.normal(size=(3, n))
    t, c = r.exponential(1 / (0.4 * np.exp(0.6 * x + 0.3 * z))), r.uniform(0.5, 8, n)
    return {"time": np.minimum(t, c), "status": (t <= c).astype(int), "x": x, "z": z, "u": u, "id": np.arange(n) % 25, "g": r.choice(["a", "b"], n), "w": r.integers(1, 4, n).astype(float)}


def partial(d, names):
    """The maximum of the partial likelihood without ties, by Newton's method."""
    o = np.argsort(-d["time"])
    X, e = np.column_stack([d[k][o] for k in names]), d["status"][o] == 1
    b = np.zeros(len(names))
    for _ in range(30):
        w = np.exp(X @ b)
        s0, s1 = np.cumsum(w), np.cumsum(X * w[:, None], axis=0)
        s2 = np.cumsum(np.einsum("i,ij,ik->ijk", w, X, X), axis=0)
        m = s1 / s0[:, None]
        U = (X - m)[e].sum(axis=0)
        J = (s2 / s0[:, None, None] - np.einsum("ij,ik->ijk", m, m))[e].sum(axis=0)
        b = b + np.linalg.solve(J, U)
    return float((X @ b - np.log(np.cumsum(np.exp(X @ b))))[e].sum()), b


def test_likelihood_ratio_and_criteria_by_hand(data):
    f = survx.term_value(survx.cox(F, data), prediction=False).fit
    full, _ = partial(data, "xzu")
    events = data["status"].sum()
    for i, v in enumerate("xzu"):
        less, _ = partial(data, "xzu".replace(v, ""))
        np.testing.assert_allclose([f["chisq"][i], f["aic_diff"][i], f["bic_diff"][i]], [2 * (full - less), 2 - 2 * (full - less), np.log(events) - 2 * (full - less)], rtol=1e-7)
    last = survx.term_value(survx.cox("Event(time, status) ~ x", data), prediction=False).fit
    at_risk = np.array([(data["time"] >= t).sum() for t in data["time"][data["status"] == 1]])
    np.testing.assert_allclose(last["loglik_new"], -np.log(at_risk).sum(), rtol=1e-10)


def test_bootstrap_by_hand(data):
    tv = survx.term_value(survx.cox(F, data), drop="u", prediction=False, B=20, rng=3)
    a, b = [], []
    for draw in survx._core.resample(200, 20, 3):
        d = {k: v[draw] for k, v in data.items()}
        p, q = survx.cox(F, d), survx.cox("Event(time, status) ~ x + z", d)
        a.append(p.AIC() - q.AIC())
        b.append(p.coefficients["x"] - q.coefficients["x"])
    np.testing.assert_allclose([tv.bootstrap["aic_diff_lower"][0], tv.bootstrap["aic_diff_upper"][0]], np.quantile(a, [0.025, 0.975]), rtol=1e-7)
    i = tv.inference
    np.testing.assert_allclose([i["boot_lower"][0], i["boot_upper"][0]], np.quantile(b, [0.025, 0.975]), rtol=1e-6)
    np.testing.assert_allclose(i["boot_p"][0], min(1, 2 * (min((np.array(b) <= 0).sum(), (np.array(b) >= 0).sum()) + 1) / 21))


def test_a_cluster_drawn_twice_is_two_clusters(data):
    """With frailty: against fits on data made by hand with a new cluster number for every draw."""
    f = "Event(time, status) ~ x + z + frailty({})"
    tv = survx.term_value(survx.cox(f.format("id"), data), drop="z", prediction=False, B=20, rng=8)
    diffs = []
    for draw in survx._core.resample(25, 20, 8):
        rows = np.concatenate([np.flatnonzero(data["id"] == c) for c in draw])
        d = {k: v[rows] for k, v in data.items()} | {"id": np.repeat(np.arange(25), [(data["id"] == c).sum() for c in draw])}
        diffs.append(survx.cox(f.format("id"), d).AIC() - survx.cox("Event(time, status) ~ x + frailty(id)", d).AIC())
    np.testing.assert_allclose(tv.bootstrap["aic_diff_lower"][0], np.quantile(diffs, 0.025), rtol=1e-5)
    again = survx.term_value(survx.cox(f.format("factor(id)"), data), drop="z", prediction=False, B=20, rng=8)
    np.testing.assert_allclose(again.bootstrap["aic_diff_upper"], tv.bootstrap["aic_diff_upper"], rtol=1e-6)


def test_prediction_is_that_of_compare_models(data):
    fit = survx.cox(F, data)
    tv = survx.term_value(fit, drop=["u", "x"], folds=3, rng=2, times=[1, 2])
    cm = survx.compare_models(F, data, times=[1, 2], folds=3, rng=2, models={"all": survx.sx_model("cox"), "u": lambda formula, data: survx.cox("Event(time, status) ~ x + z", data),
                                                                              "x": lambda formula, data: survx.cox("Event(time, status) ~ z + u", data)})
    np.testing.assert_allclose(tv.comparison["model"].table["brier_cv"], cm.table["brier_cv"], rtol=1e-10)
    p, i = tv.prediction, tv.comparison["model"].integrated["ibs_cv"]
    np.testing.assert_allclose(p["difference"][(p["measure"] == "ibs") & (p["data"] == "cv")], [i[0] - i[1], i[0] - i[2]], rtol=1e-8)


def test_weights_and_forms_of_the_data(data):
    pd = pytest.importorskip("pandas")
    fit = lambda d, f=F, **k: survx.term_value(survx.cox(f, d, **k), prediction=False).fit
    want = fit(data)
    np.testing.assert_allclose(fit(pd.DataFrame(data))["chisq"], want["chisq"], rtol=1e-12)
    few = {k: data[k] for k in ("time", "status", "x", "z", "u")}
    np.testing.assert_allclose(fit(few, "Event(time, status) ~ .")["chisq"], want["chisq"], rtol=1e-12)
    again = np.repeat(np.arange(200), data["w"].astype(int))
    a, b = fit(data, weights=data["w"], ties="breslow"), fit({k: v[again] for k, v in data.items()}, ties="breslow")
    np.testing.assert_allclose(a["chisq"][:3], b["chisq"], rtol=1e-7)
    assert a["change"][3] == "drop weights" and np.isnan(a["p"][3])
    dot = survx.cox("Event(time, status) ~ .", few).update("~ . - u")
    assert dot.coefficients.names == ["x", "z"]


def test_changed_and_missing_data(data):
    d = {k: v.copy() for k, v in data.items()}
    fit = survx.cox(F, d)
    with pytest.raises(survx.SurvXError, match="does not hold its data"):
        survx.term_value(copy.deepcopy(fit), prediction=False)
    d["x"][:] = d["x"][::-1].copy()
    with pytest.raises(survx.SurvXError, match="the data have changed since the fit"):
        survx.term_value(fit, prediction=False)


def test_print_and_other_functions(data, capsys):
    tv = survx.term_value({"a": survx.cox(F, data), "b": survx.cox("Event(time, status) ~ x + z", data)}, folds=0)
    assert tv.print(change=[0, "drop z"]) is tv
    said = capsys.readouterr().out
    assert said.count("Table 1.") == 3 and "=== [b] drop z (model)" in said
    for bad in (9, -1, 1.5, True, "nope", [], None and 0):
        if bad is not None:
            with pytest.raises(survx.InvalidInputError, match="change"):
                tv.print(change=bad)
    assert tv.nobs() == 200 and survx.methods_used(tv) is not None
    for call in (tv.predict, tv.coef, tv.AIC, tv.anova, tv.simulate, tv.formula):
        with pytest.raises(survx.UndefinedMethodError, match="value of terms"):
            call()
    with pytest.raises(survx.SurvXError, match="table of the change of fit"):
        survx.assess(tv, data=data, times=1)
    with pytest.raises(survx.InvalidInputError, match="use B ="):
        tv.to_frame("bootstrap")


def test_figure(data):
    plt = pytest.importorskip("matplotlib.pyplot")
    tv = survx.term_value({"a": survx.cox(F, data), "b": survx.cox("Event(time, status) ~ x + z", data)}, folds=3, rng=1, B=20, times=[0.3, 1])
    for m in ("brier", "auc", "ibs", "aic", "bic"):
        f = tv.plot(measure=m)
        assert len(f.lines) == 5 and len(f.bands) == (0 if m == "bic" else 5)
        assert len(f.plot_data()["change"]) == 5
    assert not tv.plot(interval=False, reference=False, title=None).bands
    np.testing.assert_allclose(tv.plot(time=3 * 0.1).plot_data()["difference"], tv.plot().plot_data()["difference"])
    for bad in (dict(measure="d"), dict(time=5), dict(time="x")):
        with pytest.raises(survx.SurvXError):
            tv.plot(**bad)
    plt.close("all")
