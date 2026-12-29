"""fg_path(): the optimality conditions and the choice of lambda against independent numpy code, options of the data, refusals and the figure."""
import copy
import pickle
import warnings

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx
from reference import fine_gray_loglik

ALL = "Event(time, status) ~ a + b + c + d + e"
P = ("a", "b", "c", "d", "e")


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def sample(n=150, seed=2, more=0):
    g = np.random.default_rng(seed)
    X = g.normal(size=(n, 5 + more))
    t1, t2, c = g.exponential(2 * np.exp(-0.7 * X[:, 0] + 0.5 * X[:, 1])), g.exponential(4, n), g.uniform(0, 6, n)
    time = np.minimum(np.minimum(t1, t2), c)
    return {"time": time, "status": np.where(time == c, 0, np.where(time == t1, 1, 2)), **{k: X[:, j] for j, k in enumerate(P)}, **{f"v{j}": X[:, 5 + j] for j in range(more)},
            "w": g.integers(1, 3, n).astype(float), "o": g.normal(size=n) / 4, "g": np.arange(n) % 2, "id": np.arange(n) % 40, "entry": time * g.uniform(0, 0.5, n)}


def gradient(d, beta, X, h=1e-5, **options):
    f = lambda b: fine_gray_loglik(b, X, d["time"], d["status"], 1, **options)
    return np.array([(f(beta + h * u) - f(beta - h * u)) / (2 * h) for u in np.eye(len(beta))])


def slope(penalty, t, lam, alpha, gamma):
    """The derivative of the penalty at t > 0."""
    if penalty in ("lasso", "alasso"):
        return lam
    if penalty == "ridge":
        return lam * t
    if penalty == "enet":
        return lam * (alpha + (1 - alpha) * t)
    if penalty == "scad":
        return lam if t <= lam else max(gamma * lam - t, 0) / (gamma - 1)
    return max(lam - t / gamma, 0)


@pytest.mark.parametrize("penalty", ["lasso", "ridge", "enet", "alasso", "scad", "mcp"])
@pytest.mark.parametrize("options", [False, True])
def test_the_optimality_conditions(penalty, options):
    d = sample(90)
    given = dict(weights=d["w"]) if options else {}
    f = survx.fg_path("Event(time, status, entry) ~ a + b + c + d + e + offset(o) + strata(g)" if options else ALL, d, penalty=penalty, nlambda=12, select="none", alpha=0.4, tol=1e-10,
                      penalty_factor=[1, 1, 0.5, 2, 0] if options else None, **given)
    X = np.column_stack([d[k] for k in P])
    w = d["w"] if options else np.ones(90)
    centred = X - w @ X / w.sum()
    sd = np.sqrt(w @ centred ** 2 / w.sum())
    q = f.pen_weight.values
    for i in (2, 6, 9):
        b = np.ascontiguousarray(f.beta.values[i])
        U = gradient(d, b, X, **(dict(entry=d["entry"], w=w, strata=d["g"], offset=d["o"]) if options else {})) / w.sum() / sd
        for j in range(5):
            t = abs(b[j]) * sd[j]
            s = q[j] * slope(penalty, t, f.lambda_[i], 0.4, {"scad": 3.7, "mcp": 2.7}.get(penalty))
            if b[j] != 0:
                assert abs(U[j] - np.sign(b[j]) * s) < 2e-7, (penalty, i, j)
            else:
                assert abs(U[j]) <= f.lambda_[i] * q[j] * (0.4 if penalty == "enet" else 1) + 2e-7
    assert f.converged.all() and f.kkt.max() <= 1e-10


@pytest.mark.parametrize("extra", ["", " + strata(g) + offset(o)"])
def test_without_a_penalty_it_is_fg(extra):
    d = sample()
    f, own = survx.fg_path(ALL + extra, d, lambda_=[0], select="none", tol=1e-10), survx.fg(ALL + extra, d)
    assert np.allclose(f.coef(0).values, own.coef().values, atol=1e-7) and abs(f.loglik[0] - own.loglik) < 1e-8
    new = {**{k: [0.2, 1] for k in P}, "o": [0, 0.1], "g": [0, 1]}
    assert np.allclose(f.predict(new, [1, 3]).values, own.predict(new, [1, 3]).values, atol=1e-7)


def test_integer_weights_are_repeated_rows():
    d = sample(100)
    i = np.repeat(np.arange(100), d["w"].astype(int))
    a = survx.fg_path(ALL, d, weights=d["w"], select="none", nlambda=10, tol=1e-10)
    b = survx.fg_path(ALL, {k: v[i] for k, v in d.items()}, select="none", nlambda=10, tol=1e-10)
    assert np.allclose(a.lambda_, b.lambda_, rtol=1e-9) and np.allclose(a.beta.values, b.beta.values, atol=1e-7)


def test_cross_validation_is_the_criterion_of_simon_et_al():
    d, tol = sample(80), 1e-10
    f = survx.fg_path(ALL, d, nlambda=8, folds=4, rng=3, tol=tol)
    X, k = np.column_stack([d[k] for k in P]), np.bincount(f.folds - 1, minlength=4)
    assert k.max() - k.min() <= 3 and all(abs(np.bincount(f.folds[d["status"] == s] - 1, minlength=4) - (d["status"] == s).sum() / 4).max() < 1 for s in (0, 1, 2))
    parts = np.empty((4, 8))
    for v in range(4):
        i = f.folds != v + 1
        train = {k: x[i] for k, x in d.items()}
        g = survx.fg_path(ALL, train, lambda_=f.lambda_, select="none", tol=tol)
        for m, b in enumerate(np.ascontiguousarray(g.beta.values)):
            parts[v, m] = fine_gray_loglik(b, X, d["time"], d["status"], 1) - fine_gray_loglik(b, X[i], train["time"], train["status"], 1)
    assert np.allclose(f.cv, parts.sum(0), atol=1e-6)
    best = int(np.argmax(f.cv))
    assert f.index["min"] == best and f.index["1se"] == int(np.flatnonzero(f.cv >= f.cv[best] - f.cvse[best])[0])
    assert np.array_equal(f.coef().values, f.beta.values[best]) and np.array_equal(f.coef("1se").values, f.beta.values[f.index["1se"]])
    assert np.array_equal(f.coef(f.lambda_[3]).values, f.beta.values[3]) and f.coef("all").values.shape == (5, 8)
    c = survx.fg_path(ALL + " + cluster(id)", d, nlambda=5, folds=4, rng=3)
    assert all(len(set(c.folds[d["id"] == u])) == 1 for u in range(40)) and np.isnan(c.se.values).all()


def test_bic_and_information_criteria():
    d = sample()
    f = survx.fg_path(ALL, d, select="bic", nlambda=30)
    df = np.count_nonzero(f.beta.values, axis=1)
    assert np.array_equal(f.df, df) and np.allclose(f.bic, -2 * f.loglik + np.log(150) * df) and f.index["bic"] == np.argmin(f.bic) and f.index["min"] is None
    v = f.logLik()
    assert v.df == df[f.index["bic"]] and np.isclose(f.BIC(), f.bic.min()) and np.isclose(f.AIC(), -2 * float(v) + 2 * v.df)
    assert np.isfinite(survx.fg_path(ALL, d, penalty="ridge", select="bic", nlambda=5).bic).all() and np.isnan(survx.fg_path(ALL, d, penalty="ridge", select="none", nlambda=5).bic).all()


def test_the_scale_of_a_covariate_does_not_matter():
    d = sample()
    f = survx.fg_path(ALL, d, select="none", nlambda=20, tol=1e-10)
    for k, s in ((1e8, 0), (1e-8, 0), (1, 1e5)):
        g = survx.fg_path(ALL, {**d, "a": k * d["a"] + s}, select="none", nlambda=20, tol=1e-10)
        assert np.allclose(g.beta.values[:, 0] * k, f.beta.values[:, 0], atol=1e-6) and np.allclose(g.beta.values[:, 1:], f.beta.values[:, 1:], atol=1e-6)
        new = {p: [0.3, -1] for p in P}
        assert np.allclose(g.predict({**new, "a": [0.3 * k + s, -k + s]}, 2, lambda_=g.lambda_[-1]).values, f.predict(new, 2, lambda_=f.lambda_[-1]).values, atol=1e-6)


def test_more_columns_than_subjects_and_collinear_ones():
    d = sample(60, more=80)
    d["twin"] = d["a"].copy()
    drop = ("time", "status", "w", "o", "g", "id", "entry")
    use = {k: v for k, v in d.items() if k not in drop[2:]}
    f = survx.fg_path("Event(time, status) ~ .", use, rng=1, folds=5)
    assert len(f.beta.columns) == 86 and f.converged.all() and np.isclose(f.lambda_[-1] / f.lambda_[0], 0.05) and "columns have a non-zero coefficient" in repr(f)
    r = survx.fg_path("Event(time, status) ~ a + twin + b", d, penalty="ridge", select="none", nlambda=5)
    assert np.allclose(r.beta["a"], r.beta["twin"], atol=1e-7)


def test_the_random_folds_need_a_seed():
    d = sample()
    a, b = (survx.fg_path(ALL, d, rng=1, nlambda=10) for _ in range(2))
    assert np.array_equal(a.folds, b.folds) and np.array_equal(a.cv, b.cv)
    with pytest.raises(survx.InvalidTypeError, match="rng is required"):
        survx.fg_path(ALL, d)
    survx.fg_path(ALL, d, select="bic", nlambda=5)


def test_refusals():
    d = {**sample(), "const": np.ones(150)}
    fit = lambda rhs="a + b", **k: survx.fg_path(f"Event(time, status) ~ {rhs}", d, **{"select": "none", "nlambda": 5, **k})
    for args, what in ((dict(alpha=0), "alpha"), (dict(alpha=1.2), "alpha"), (dict(penalty="scad", gamma=2), "gamma"), (dict(penalty="mcp", gamma=1), "gamma"), (dict(nu=0), "nu"),
                       (dict(max_iter=0), "max_iter"), (dict(tol=0), "tol"), (dict(lambda_=[-1]), "lambda_"), (dict(lambda_=[]), "lambda_"), (dict(nlambda=1), "nlambda"), (dict(cause=9), "no events of cause 9"),
                       (dict(lambda_min_ratio=1), "lambda_min_ratio"), (dict(select="cv", folds=1, rng=1), "folds"), (dict(select="cv", folds=200, rng=1), "number of subjects"),
                       (dict(penalty_factor=[1]), "penalty_factor"), (dict(penalty_factor=[1, -1]), "penalty_factor"), (dict(rhs="a + const"), "const"), (dict(rhs="a + frailty(id)"), "frailty"), (dict(rhs="1"), "covariate"),
                       (dict(truncation="~ a"), "delayed entry"), (dict(penalty="best"), "penalty must be one of")):
        with pytest.raises(survx.SurvXError, match=what):
            fit(**args)
    f = fit()
    for call, what in ((lambda: f.predict(None, 1), "give lambda_"), (lambda: f.logLik("all"), "one value"), (lambda: f.coef("min"), 'needs select = "cv"'), (lambda: f.coef(0.123), "value of the path"),
                       (lambda: f.coef("best"), "lambda_ must be"), (lambda: f.coef(cause=2), "cause"), (lambda: f.predict(None, None, 1), "times"), (lambda: f.to_frame("all"), "what must be one of")):
        with pytest.raises(survx.SurvXError, match=what):
            call()
    for name in ("vcov", "confint", "residuals", "anova", "simulate"):
        with pytest.raises(survx.UndefinedMethodError, match=r"not defined for fg_path\(\)"):
            getattr(f, name)()


def test_methods_of_the_fit():
    d = sample()
    f = survx.fg_path(ALL, d, penalty="scad", rng=1, nlambda=20)
    text = repr(f)
    for line in ("Penalised Fine-Gray regression (SCAD, gamma = 3.7), cause 1", "20 values of lambda", "10-fold cross-validation (largest criterion)", "se (conditional)", "Fan and Li"):
        assert line in text or line.replace(" and ", " & ") in text
    t, c = f.to_frame(), f.to_frame("coef")
    assert list(t.columns) == ["lambda", "nonzero", "df", "loglik", "bic", "converged", "convex", "cv", "cvse"] and len(c) == 100 and np.array_equal(c["coef"], f.beta.values.reshape(-1))
    assert "min" in repr(f.summary()) and f.nobs() == 150 and f.formula() == ALL and f.model_matrix().columns == list(P)
    u = f.update("~ . - e", penalty="lasso", lambda_=[0.1, 0.01], select="none")
    assert u.beta.columns == list(P[:4]) and u.lambda_.tolist() == [0.1, 0.01]
    for g in (copy.deepcopy(f), pickle.loads(pickle.dumps(f))):
        assert repr(g) == text and np.array_equal(g.predict(None, 2).values, f.predict(None, 2).values)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        slow = survx.fg_path(ALL, d, select="none", nlambda=5, max_iter=1, tol=1e-13)
    assert (slow.converged.all() and not w) or "did not converge" in str(w[0].message)


def test_the_figure():
    d = sample()
    f = survx.fg_path(ALL, d, rng=1, nlambda=25)
    fig = f.plot()
    p = fig.plot_data()
    assert len(fig.ax) == 2 and list(fig.lines) == [*P, "cross-validated log pseudo-likelihood"] and len(p) == 150 and all(a.get_xscale() == "log" for a in fig.ax)
    assert np.array_equal(p["value"][:25], f.beta["a"]) and np.allclose(p["upper"][-25:] - p["lower"][-25:], 2 * f.cvse)
    assert "\u03bb of the one-standard-error rule" in [t.get_text() for t in fig.legend.get_texts()]
    s = f.plot("select", interval=False, reference=False, legend=False)
    assert not s.bands and s.legend is None and len(s.ax.lines) == 1
    b = survx.fg_path(ALL, d, select="bic", nlambda=10)
    assert b.plot("path", col=["k"] * 5).texts["ylab"].get_text() == "log subdistribution hazard ratio" and "BIC" in b.plot("select").texts["ylab"].get_text()
    r = survx.fg_path(ALL, d, penalty="ridge", select="none", nlambda=5)
    assert len(np.atleast_1d(r.plot().ax)) == 1
    with pytest.raises(survx.InvalidInputError, match="no criterion"):
        r.plot("select")
    with pytest.raises(survx.InvalidInputError, match="nothing to plot"):
        survx.fg_path(ALL, d, select="none", lambda_=0).plot()
    many = sample(100, more=20)
    big = survx.fg_path("Event(time, status) ~ .", {k: v for k, v in many.items() if k not in ("w", "o", "g", "id", "entry")}, rng=1, nlambda=20).plot("path")
    assert sum(t.get_text() in big.lines for t in big.legend.get_texts()) == 10 and len(big.lines) == 25
