"""ph_test(), link_test() and cum_resid_test() against formulas written here, and what every result and figure answers."""
import warnings

import numpy as np
import pytest

import survx

pytest.importorskip("matplotlib").use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


@pytest.fixture(scope="module")
def data():
    r = np.random.default_rng(12)
    n = 260
    x, z, u, end = r.integers(0, 2, n).astype(float), r.uniform(-1, 1, n), r.uniform(size=n), r.uniform(0, 8, n)
    e1, e2 = np.exp(0.6 * x + 0.4 * z), np.exp(0.3 * z - 0.3 * x)
    F1, F2 = 1 - np.exp(-0.35 * e1), 1 - np.exp(-0.25 * e2)
    t = np.full(n, np.inf)
    one, two = u < F1, (u >= F1) & (u < F1 + F2)
    t[one], t[two] = -np.log1p(np.log1p(-u[one]) / (0.35 * e1[one])) / 0.5, -np.log1p(np.log1p(F1[two] - u[two]) / (0.25 * e2[two])) / 0.6
    d = {"time": np.minimum(t, end), "status": np.where(t <= end, np.where(one, 1, 2), 0), "x": x, "z": z}
    return {**d, "event": (d["status"] == 1).astype(int), "entry": d["time"] * r.uniform(0, 0.6, n), "s": r.integers(0, 2, n)}


@pytest.fixture(autouse=True)
def closed():
    yield
    plt.close("all")


def chisq(U, V):
    return float(U @ np.linalg.solve(V, U))


@pytest.mark.parametrize("strata", [False, True])
@pytest.mark.parametrize("transform", ["identity", "log", "rank"])
def test_the_cox_test_by_hand(data, transform, strata):
    """Grambsch and Therneau (1994), eq. (6) and (7), with delayed entry; no ties."""
    fit = survx.cox("Event(time, event, entry=entry) ~ x + z" + (" + strata(s)" if strata else ""), data, tol=1e-12)
    X, b, t, e = np.column_stack([data["x"], data["z"]]), fit.coef().values, data["time"], data["entry"]
    rows = np.flatnonzero(data["event"])[np.argsort(t[data["event"] == 1])]
    res, info = [], []
    for i in rows:
        at = (t >= t[i]) & (e < t[i]) & ((data["s"] == data["s"][i]) | (not strata))
        w = np.exp(X[at] @ b)
        m = w @ X[at] / w.sum()
        res.append(X[i] - m)
        info.append((X[at] - m).T @ ((X[at] - m) * w[:, None]) / w.sum())
    g = {"identity": t[rows], "log": np.log(t[rows]), "rank": np.argsort(np.argsort(t))[rows] + 1.0}[transform]
    g = g - g.mean()
    U, I = (g[:, None] * np.array(res)).sum(0), np.array(info)
    I0, I1, I2 = (np.einsum("i,ijk->jk", v, I) for v in (np.ones(len(g)), g, g * g))
    A = I2 - I1 @ np.linalg.solve(I0, I1)
    # the chi-square of one coefficient tests it with the others kept constant
    np.testing.assert_allclose(survx.ph_test(fit, transform).table["chisq"], [U[0] ** 2 / A[0, 0], U[1] ** 2 / A[1, 1], chisq(U, A)], rtol=1e-7)


def test_nothing_depends_on_origin_or_unit(data):
    forms = [data, {**data, "z": data["z"] + 1e6}, {**data, "z": data["z"] * 1e-8}, {**data, "time": data["time"] * 1e9}]
    for call in (lambda d: survx.ph_test(survx.cox("Event(time, event) ~ x + z", d)), lambda d: survx.ph_test(survx.fg("Event(time, status) ~ x + z", d)),
                 lambda d: survx.cum_resid_test(survx.directcif("Event(time, status) ~ x + z", d), B=100, rng=3, max_grid=15),
                 lambda d: survx.cum_resid_test(survx.directcif("Event(time, status) ~ x + z", d, estimation="weighted"), "omnibus", B=100, rng=3, max_grid=15, max_grid_t=4)):
        first, *rest = (call(d).table["p"] for d in forms)
        for p in rest:
            np.testing.assert_allclose(p, first, rtol=1e-4)


def test_link_statistics_by_hand(data):
    formula = "Event(time, status) ~ x + z"
    fit = survx.directcif(formula, data, link="GOR", tol=1e-12)
    assert fit.converged
    for null, a0 in (("PH", 0.0), ("PO", 1.0)):
        t = survx.link_test(fit, null).table
        at = np.flatnonzero(fit.index["role"] == "alpha")
        d, V = fit.coef().values[at] - a0, fit.vcov().values[np.ix_(at, at)]
        np.testing.assert_allclose(t["wald"], [d[0] ** 2 / V[0, 0], d[1] ** 2 / V[1, 1], chisq(d, V)], rtol=1e-8)
        for i, link in enumerate(([a0, "GOR"], ["GOR", a0], [a0, a0])):
            assert t["lr"][i] == pytest.approx(2 * (fit.loglik - survx.directcif(formula, data, link=link).loglik), abs=1e-6)
        # the three statistics have the same limit
        assert t["cause"].tolist() == ["1", "2", "all"] and (t["p_score"] > 0).all()


def test_the_processes_of_one_event_type_by_hand(data):
    """Without competing events every weight is 1: N - Lambda with the Gompertz hazard tau exp(rho t + x'b); the score process with the part of the baseline
    parameters removed, by numerical derivatives."""
    d = {"time": data["time"], "status": data["event"], "z": data["z"]}
    fit = survx.directcif("Event(time, status) ~ z", d, estimation="weighted", tol=1e-12)
    th, t, z, event = fit.coef().values, d["time"], d["z"], d["status"] == 1
    cum = lambda th, s: np.exp(th[1] + th[2] * z) * np.expm1(th[0] * s) / th[0]
    r = survx.cum_resid_test(fit, "covariate", B=100, rng=1).observed[0]
    res = event - cum(th, t)
    np.testing.assert_allclose(r.observed[0], [res[z <= v].sum() for v in r.grid_z], atol=1e-8)

    def score(at, th=th):
        ll = lambda th: np.sum(np.where(event & (t <= at), th[1] + th[2] * z + th[0] * t, 0) - cum(th, np.minimum(t, at)))
        return np.array([(ll(th + h) - ll(th - h)) / 2e-5 for h in 1e-5 * np.eye(3)])
    H = -np.array([(score(np.inf, th + h) - score(np.inf, th - h)) / 2e-4 for h in 1e-4 * np.eye(3)])
    x = survx.cum_resid_test(fit, B=100, rng=1, max_grid=10)
    want = [score(at)[2] - H[2, :2] @ np.linalg.solve(H[:2, :2], score(at)[:2]) for at in x.grid]
    np.testing.assert_allclose(x.observed[:, 2] / x.sd.values[2], want, atol=2e-4)
    assert x.sd.values[2] == pytest.approx(np.sqrt(np.linalg.inv(H)[2, 2]), rel=1e-5)


def test_a_cause_without_a_test_and_a_diverging_model(data):
    once = {**data, "time": np.where(data["status"] == 1, 0.5, data["time"])}
    with pytest.warns(UserWarning, match="cause 1 cannot be tested: all events are at one time"):
        x = survx.ph_test(survx.csc("Event(time, status) ~ x + z", once))
    assert np.isnan(x.table["p"][:3]).all() and np.isfinite(x.table["p"][3:]).all() and "Not tested: all events" in repr(x)
    with pytest.raises(survx.SurvXError, match="cause 1 was not tested"):
        x.plot()
    x.plot(cause=2)
    apart = {**data, "status": np.where((data["x"] == 1) & (data["status"] == 1), 0, data["status"])}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = survx.fg("Event(time, status) ~ x + z", apart)
    with pytest.warns(UserWarning, match="diverging"):
        survx.ph_test(fit)


def test_figures_and_generics(data):
    direct = survx.directcif("Event(time, status) ~ x + z", data)
    x = survx.ph_test(survx.csc("Event(time, status) ~ x + z", data))
    f = x.plot(var="z", cause=2, interval=False, points=False, reference=False, title="T", xlab=None, col="black", lwd=3)
    assert len(f.ax.lines) == 1 and not f.bands and f.ax.get_ylabel() == "Beta(t) for z" and f.ax.get_xlabel() == "" and f.lines["spline smooth"][0].get_linewidth() == 3
    for bad in (dict(var="nope"), dict(var=[]), dict(cause=3), dict(df=0), dict(level=1)):
        with pytest.raises(survx.SurvXError):
            x.plot(**bad)
    for kind in ("time", "covariate", "omnibus", "link"):
        for keep in (0, 1, 3):
            r = survx.cum_resid_test(direct, kind, B=100, rng=1, nkeep=keep, max_grid=20, max_grid_t=4)
            ax = np.atleast_1d(r.plot().ax)[0]
            assert len(ax.lines) == keep + 2
        assert len(ax.lines) - len(np.atleast_1d(r.plot(paths=False, reference=False).ax)[0].lines) == 4
        for bad in (dict(term="nope"), dict(cause=[1, 9]), dict(cause=1.5), dict(term=2)):
            with pytest.raises(survx.SurvXError):
                r.plot(**bad)
    one = survx.cum_resid_test(direct, B=100, rng=1).plot(term="z", cause=2)
    assert one.ax.get_title() == "z (cause 2)"
    link = survx.link_test(survx.directcif("Event(time, status) ~ x + z", data, link="GOR", estimation="weighted"))
    for obj in (x, r, link):
        for name in ("coef", "vcov", "confint", "logLik", "AIC", "nobs", "predict", "residuals", "formula", "update", "model_matrix"):
            with pytest.raises(survx.UndefinedMethodError, match="is not defined for the result of"):
                getattr(obj, name)()
        assert "Methods:" in repr(obj) and len(repr(survx.sx_references(obj))) > 100 and len(repr(survx.methods_used(obj))) > 50
    with pytest.raises(survx.UndefinedMethodError, match="cif_plot"):
        link.plot()
    pytest.importorskip("pandas")
    assert list(x.to_frame().columns) == ["cause", "term", "chisq", "df", "p"] and len(r.to_frame()) == len(r.table)
