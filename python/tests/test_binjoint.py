"""cifreg_binom(exposure=): the joint model of all causes against its definition, its estimating equation and numerical derivatives, options, messages, figure;
and the log link of the model of one cause."""
import copy
import pickle

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

import survx

F2 = "Event(time, status) ~ x"
LINK = {"RR": np.log, "OR": lambda p: np.log(p / (1 - p)), "SHR": lambda p: np.log(-np.log1p(-p))}


def sample(n=400, seed=4):
    g = np.random.default_rng(seed)
    x, z, k = g.normal(size=n), g.normal(size=n), g.integers(0, 3, n)
    a, b, c = g.exponential(4 * np.exp(-0.4 * x - 0.3 * (k == 1))), g.exponential(6 * np.exp(0.3 * (k == 2))), g.exponential(10 * np.exp(-0.3 * x))
    time = np.minimum(np.minimum(a, b), c)
    return {"time": time, "status": np.where(time == c, 0, np.where(time == a, 1, 2)), "x": x, "z": z, "g": np.array(["a", "b", "c"])[k], "arm": (k > 0).astype(int),
            "id": np.arange(n) % (n // 2), "s": np.arange(n) % 2, "w": g.uniform(0.5, 2, n)}


def shifted(f, b):
    """The fit with other coefficients."""
    g = copy.copy(f)
    g.__dict__["coefficients"] = survx.NamedVector(np.asarray(b, dtype=float), f.coef().names)
    return g


@pytest.mark.parametrize("effect", [["RR", "RR"], ["OR", "SHR"], ["SHR", "RR"]])
def test_definition_of_the_model_and_root_of_the_equation(effect):
    d = sample()
    f = survx.cifreg_binom(F2, d, time=[1.5, 3], exposure="g", effect=effect, modifiers="~ z")
    b = f.coef().values
    P = [np.column_stack([f.predict({**d, "g": [a] * 400}, cause=j).values[:, 1] for a in "abc"]) for j in (1, 2)]
    q = 1 - P[0] - P[1]
    assert f.converged and (q > 0).all()
    for j in range(2):
        h, i = LINK[effect[j]], 4 * j
        assert np.allclose(h(P[j][:, 1]) - h(P[j][:, 0]), b[i] + b[i + 1] * d["z"], rtol=0, atol=1e-10)
        assert np.allclose(h(P[j][:, 2]) - h(P[j][:, 0]), b[i + 2] + b[i + 3] * d["z"], rtol=0, atol=1e-10)
        assert np.allclose(np.log(P[j]).sum(axis=1) - np.log(q).sum(axis=1), b[12 + 2 * j] + b[13 + 2 * j] * d["x"], rtol=0, atol=1e-10)

    def loglik(b):
        r, v = shifted(f, b), 0.0
        p = np.stack([r.predict(cause=j).values for j in (1, 2)])
        for m, t in enumerate((1.5, 3)):
            Y = np.stack([(d["status"] == j) & (d["time"] <= t) for j in (1, 2)]) * f.ipcw[:, m]
            v += (Y * np.log(p[:, :, m])).sum() + ((1 - Y.sum(axis=0)) * np.log(1 - p[:, :, m].sum(axis=0))).sum()
        return v
    grad = [(loglik(b + h) - loglik(b - h)) / 2e-4 for h in 1e-4 * np.eye(len(b))]
    assert np.abs(grad).max() < 1e-5


@pytest.mark.parametrize("options", [dict(time=3, effect=["RR", "OR"], censoring="~ x"), dict(time=[1.5, 2.5], effect="SHR", constant=False, censoring_strata="~ s")])
def test_influence_is_the_jackknife_of_the_case_weights(options):
    d = sample(200)
    fit = lambda w: survx.cifreg_binom(F2, d, exposure="arm", weights=w, tol=1e-13, **options)
    f = fit(d["w"])
    D = f.residuals().values
    for i in (0, 17, 90):
        b = [fit(np.where(np.arange(200) == i, d["w"] * (1 + h), d["w"])).coef().values for h in (1e-4, -1e-4)]
        assert np.allclose(D[i], (b[0] - b[1]) / 2e-4, rtol=0, atol=1e-7)
    assert np.allclose(D.T @ D, f.vcov().values, rtol=1e-7)
    c = survx.cifreg_binom(F2 + " + cluster(id)", d, exposure="arm", **options)
    assert c.residuals().names == [str(k) for k in range(100)] and np.allclose(c.residuals().values.T @ c.residuals().values, c.vcov().values, rtol=1e-6)


def test_times_threads_and_tests_of_constancy():
    d = sample()
    f = survx.cifreg_binom(F2, d, time=[1.5, 3], exposure="arm", constant=False)
    one = survx.cifreg_binom(F2, d, time=3, exposure="arm")
    late = f.index["time"] == 3
    assert np.allclose(f.coef().values[late], one.coef().values, atol=1e-7) and np.allclose(f.vcov().values[np.ix_(late, late)], one.vcov().values, atol=1e-7)
    R = np.array([[-1, 0, 1, 0], [0, -1, 0, 1.0]])
    v, W = R @ f.coef().values[:4], R @ f.vcov().values[:4, :4] @ R.T
    assert np.allclose(f.constancy["statistic"], [v[0] ** 2 / W[0, 0], v[1] ** 2 / W[1, 1], v @ np.linalg.solve(W, v)], rtol=1e-8) and f.constancy["df"].tolist() == [1, 1, 2]
    a, b = (survx.cifreg_binom(F2, d, time=[1.5, 3], exposure="arm", threads=k) for k in (1, 4))
    assert a.constancy is None and len(a.coef()) == 10 and np.array_equal(a.coef().values, b.coef().values) and np.array_equal(a.vcov().values, b.vcov().values)


def test_standard_errors_of_the_risks():
    d = sample()
    f = survx.cifreg_binom(F2, d, time=[1.5, 3], exposure="g", effect=["OR", "RR"])
    new = {"x": [0.0, 1.0, np.nan, 0.5], "g": ["a", "b", "c", None]}
    p = f.predict(new, times=3, cause=2, se=True)
    G = np.column_stack([(shifted(f, f.coef().values + h).predict(new, cause=2).values[:, 1] - shifted(f, f.coef().values - h).predict(new, cause=2).values[:, 1]) / 2e-5
                         for h in 1e-5 * np.eye(len(f.coef()))])
    assert np.allclose(p["se"].values[:2, 0], np.sqrt(((G @ f.vcov().values) * G).sum(axis=1))[:2], rtol=1e-6)
    assert np.isnan(p["cif"].values[2:]).all() and p["cif"].columns == ["t=3"]


def test_messages():
    d = sample()
    d["z_na"] = np.where(np.arange(400) == 3, np.nan, d["z"])
    fit = lambda formula=F2, data=d, time=3, exposure="g", **k: survx.cifreg_binom(formula, data, time=time, exposure=exposure, **k)
    for call, text in [(dict(link="cloglog"), "link belongs to the model of one cause"), (dict(cause=2), "cause cannot be given"), (dict(time=[3, 2]), "increasing order"),
                       (dict(effect="HR"), "effect must be"), (dict(effect=5), "effect must be"), (dict(effect=["RR"] * 3), "one for each of the 2 causes"), (dict(modifiers="~ g"), "cannot modify"),
                       (dict(modifiers="x"), "one-sided formula"), (dict(modifiers="~ z_na"), "missing or non-finite"), (dict(exposure="nope"), "is not a column"),
                       (dict(exposure=2), "name of one column"), (dict(exposure="z"), "numeric with more than two values"), (dict(exposure="x"), "also in the formula"),
                       (dict(formula=F2 + " + offset(z)"), "offset"), (dict(exposure=None, effect="OR"), "effect needs exposure"),
                       (dict(exposure=None, constant=False), "constant needs exposure"), (dict(exposure=None, time=[1, 2]), "single positive number")]:
        with pytest.raises(survx.SurvXError, match=text):
            fit(**call)
    f = fit()
    for call, text in [(dict(times=2), "at time 3 only"), (dict(cause=3), "between 1 and 2"), (dict(newdata={"x": [1.0], "g": ["q"]}), "not fitted to"), (dict(newdata={"x": [1.0]}), "'g'")]:
        with pytest.raises(survx.SurvXError, match=text):
            f.predict(**call)
    for k in ("logLik", "AIC", "BIC"):
        with pytest.raises(survx.SurvXError, match="no likelihood"):
            getattr(f, k)()


def test_with_the_rest_of_the_package():
    d = sample()
    f = survx.cifreg_binom(F2, d, time=[1.5, 3], exposure="g", modifiers="~ z")
    a = survx.assess(f, data=d)
    assert sorted(set(a.table["time"].tolist())) == [1.5, 3]
    assert np.isclose(a.table["auc"][1], survx.auc_t(d["time"], d["status"], f.predict(times=3).values[:, 0], 3))
    joint = lambda formula, data: survx.cifreg_binom(F2, data, time=3, exposure="g")
    c = survx.compare_models(F2 + " + g", d, {"joint": joint, "fg": survx.sx_model("fg")}, times=3, folds=3, rng=1)
    assert np.isfinite(c.table["brier"]).all()
    g = pickle.loads(pickle.dumps(f))
    assert repr(g) == repr(f) and np.array_equal(g.predict(d).values, f.predict().values)
    u = f.update(". ~ . + s", time=3)
    assert np.allclose(u.coef().values, survx.cifreg_binom(F2 + " + s", d, time=3, exposure="g", modifiers="~ z").coef().values)


def test_figure():
    f = survx.cifreg_binom(F2, sample(), time=3, exposure="g", effect=["OR", "SHR"])
    r = f.plot(title="T", caption=None, reference=False, interval=False)
    assert r.texts["title"].get_text() == "T" and r.texts["xlab"].get_text() == "Ratio (measure in brackets, log scale)" and len(r.plot_data()["estimate"]) == 4
    matplotlib.pyplot.close("all")


def test_the_log_link():
    d = sample()
    f = survx.cifreg_binom(F2 + " + g", d, time=3, link="log")
    X, mu = np.column_stack([np.ones(400), d["x"], d["g"] == "b", d["g"] == "c"]), f.predict()
    assert f.converged and np.abs(X.T @ (((d["status"] == 1) & (d["time"] <= 3)) * f.ipcw - mu)).max() < 1e-7
    assert np.allclose(mu, np.exp(X @ f.coef().values)) and "risk ratio (RR)" in repr(f)
    assert f.plot().texts["xlab"].get_text() == "Risk ratio of the cumulative incidence (log scale)"
    matplotlib.pyplot.close("all")
