"""cifreg_binom(): the estimating equation, the weights and both variances against independent numpy code, identities, hard data and the figure."""
import copy
import pickle

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx

TWO = "Event(time, status) ~ x + z"


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def sample(n=160, seed=3):
    g = np.random.default_rng(seed)
    x, z = g.normal(size=n), g.integers(0, 2, n).astype(float)
    a, b, c = g.exponential(4 * np.exp(-0.5 * x)), g.exponential(8, n), g.exponential(6 * np.exp(-0.4 * z))
    time = np.minimum(np.minimum(a, b), c)
    return {"time": time, "status": np.where(time == c, 0, np.where(time == a, 1, 2)), "x": x, "z": z, "w": g.uniform(0.5, 2, n), "id": np.arange(n) % 40,
            "arm": np.array(["control", "new", "other"])[np.arange(n) % 3], "o": g.normal(size=n) / 5, "site": np.arange(n) % 2}


# ------------------------------------------------------------------------------------------- independent code
def weights(time, status, tau, w, Z=None):
    """1 / G(min(T, tau)-) of the subjects whose status at tau is known: Breslow estimate after a Cox model fitted by Newton-Raphson on the full sums."""
    n = len(time)
    risk = time[None, :] >= time[:, None]                             # row i: who is at risk at the time of i
    gamma = np.zeros(0 if Z is None else Z.shape[1])
    cens = np.flatnonzero(status == 0)
    for _ in range(30 if len(gamma) else 0):
        r = w * np.exp(Z @ gamma)
        U, info = np.zeros(len(gamma)), np.zeros((len(gamma),) * 2)
        for i in cens:
            p = risk[i] * r / (risk[i] @ r)
            m = p @ Z
            U += w[i] * (Z[i] - m)
            info += w[i] * ((Z.T * p) @ Z - np.outer(m, m))
        gamma = gamma + np.linalg.solve(info, U)
    r = np.exp(Z @ gamma) if len(gamma) else np.ones(n)
    jump = np.array([w[i] / (risk[i] @ (w * r)) if status[i] == 0 else 0.0 for i in range(n)])
    t = np.minimum(time, tau)
    H = np.array([jump[time < t[i]].sum() * r[i] for i in range(n)])
    return np.where(((status != 0) & (time <= tau)) | (time >= tau), np.exp(H), 0.0)


def solve(time, status, X, tau, link, w, off=0.0, Z=None):
    """The root of sum w g(eta) (Y / G - mu) x by Newton's method with a numerical Jacobian."""
    Y = weights(time, status, tau, w, Z) * ((status == 1) & (time <= tau))

    def U(b):
        eta = X @ b + off
        mu = 1 / (1 + np.exp(-eta)) if link == "logit" else -np.expm1(-np.exp(eta))
        g = 1.0 if link == "logit" else np.exp(eta) / mu
        return X.T @ (w * g * (Y - mu))
    b = np.zeros(X.shape[1])
    b[0] = -0.5
    for _ in range(60):
        J = np.column_stack([(U(b + h) - U(b - h)) / 2e-6 for h in 1e-6 * np.eye(len(b))])
        step = np.linalg.solve(J, U(b))
        b = b - step
        if np.abs(step).max() < 1e-13:
            break
    return b


@pytest.mark.parametrize("link", ["logit", "cloglog"])
@pytest.mark.parametrize("censoring", [None, "~ z"])
def test_the_root_of_the_estimating_equation(link, censoring):
    d = sample()
    X, Z = np.column_stack([np.ones(160), d["x"], d["z"]]), None if censoring is None else d["z"][:, None]
    f = survx.cifreg_binom(TWO + " + offset(o)", d, time=3, link=link, censoring=censoring, weights=d["w"])
    assert np.allclose(f.ipcw, weights(d["time"], d["status"], 3, d["w"], Z), rtol=1e-10, atol=0)
    assert np.allclose(f.coef().values, solve(d["time"], d["status"], X, 3, link, d["w"], d["o"], Z), rtol=0, atol=1e-9)


@pytest.mark.parametrize("link", ["logit", "cloglog"])
def test_the_analytic_influence_is_the_jackknife_of_the_case_weights(link):
    d = sample(90)
    X = np.column_stack([np.ones(90), d["x"], d["z"]])
    f = survx.cifreg_binom(TWO, d, time=3, link=link, censoring="~ z", weights=d["w"])
    D = f.residuals().values
    for i in (0, 11, 47, 80):
        b = []
        for h in (1e-4, -1e-4):
            w = d["w"].copy()
            w[i] *= 1 + h
            b.append(solve(d["time"], d["status"], X, 3, link, w, 0.0, d["z"][:, None]))
        assert np.allclose(D[i], (b[0] - b[1]) / 2e-4, rtol=0, atol=1e-7)
    assert np.allclose(D.T @ D, f.vcov().values, rtol=1e-10)
    assert np.allclose(f.residuals("dfbetas").values, D / np.sqrt(np.diag(f.vcov().values)), rtol=1e-12)


def test_the_robust_variance_is_the_sandwich_with_known_weights():
    d = sample()
    X = np.column_stack([np.ones(160), d["x"], d["z"]])
    f = survx.cifreg_binom(TWO, d, time=3, variance="robust")
    mu = f.predict()
    A = (X.T * (mu * (1 - mu))) @ X
    r = X * (f.ipcw * ((d["status"] == 1) & (d["time"] <= 3)) - mu)[:, None]
    B = np.linalg.solve(A, r.T)
    assert np.allclose(f.vcov().values, B @ B.T, rtol=1e-9) and f.vcov().values.tolist() == f.vcov_robust.values.tolist()
    c = survx.cifreg_binom(TWO + " + cluster(id)", d, time=3, variance="robust")
    G = np.column_stack([np.bincount(d["id"], b) for b in B])
    assert np.allclose(c.vcov().values, G.T @ G, rtol=1e-9)
    assert c.residuals().names == [str(k) for k in range(40)]


def test_without_censoring_it_is_logistic_regression():
    g = np.random.default_rng(5)
    x, t = g.normal(size=200), g.exponential(3, 200)
    f = survx.cifreg_binom("Event(time) ~ x", {"time": t, "x": x}, time=2)
    X, y, b = np.column_stack([np.ones(200), x]), (t <= 2).astype(float), np.zeros(2)
    for _ in range(30):
        p = 1 / (1 + np.exp(-X @ b))
        b = b + np.linalg.solve((X.T * (p * (1 - p))) @ X, X.T @ (y - p))
    assert np.allclose(f.coef().values, b, atol=1e-10) and (f.ipcw == 1).all()


def test_identities_of_weights_groups_and_offsets():
    d = sample()
    fit = lambda data, rhs="x + z", **k: survx.cifreg_binom(f"Event(time, status) ~ {rhs}", data, time=3, **k)
    times = 1 + np.arange(160) % 3
    rows = lambda i: {k: v[i] for k, v in d.items()}
    assert np.allclose(fit(d, weights=times).coef().values, fit(rows(np.repeat(np.arange(160), times))).coef().values, atol=1e-9)
    keep = np.arange(160) >= 10
    assert np.allclose(fit(d, weights=keep.astype(float)).coef().values, fit(rows(keep)).coef().values, atol=1e-9)
    shifted = fit({**d, "two": np.full(160, 2.0)}, "x + z + offset(two)").coef().values
    assert np.allclose(shifted + [2, 0, 0], fit(d).coef().values, atol=1e-9)
    # a model of its own in every group of the censoring: the groups do not share anything
    one = fit(d, censoring_strata="~ site").ipcw
    for s in (0, 1):
        assert np.allclose(one[d["site"] == s], weights(*(d[k][d["site"] == s] for k in ("time", "status")), 3, np.ones(80)), rtol=1e-12)


@pytest.mark.parametrize("link", ["logit", "cloglog"])
def test_the_origin_the_scale_and_the_unit_of_time_do_not_matter(link):
    d = sample()
    f = survx.cifreg_binom(TWO, d, time=3, link=link)
    se = lambda m: np.sqrt(np.diag(m.vcov().values))
    for name, x, slope in (("far", 1e6 + d["x"], 1), ("year", 2000 + 3 * d["x"], 3), ("large", 1e9 * d["x"], 1e9), ("small", 1e-9 * d["x"], 1e-9)):
        g = survx.cifreg_binom(TWO, {**d, "x": x}, time=3, link=link, censoring=None)
        assert g.converged and np.allclose(g.coef().values[1:] * [slope, 1], f.coef().values[1:], rtol=1e-7), name
        assert np.allclose(se(g)[1:] * [slope, 1], se(f)[1:], rtol=1e-7) and np.allclose(g.predict(), f.predict(), rtol=1e-8), name
        assert np.allclose(g.residuals().values[:, 1] * slope, f.residuals().values[:, 1], atol=1e-8), name
    near = survx.cifreg_binom("Event(time, status) ~ x + u + z", {**d, "u": d["x"] + 1e-5 * d["o"]}, time=3, link=link)
    apart = survx.cifreg_binom("Event(time, status) ~ x + o + z", d, time=3, link=link)
    assert near.converged and np.allclose(near.predict(), apart.predict(), rtol=1e-6)
    for unit in (1e-9, 1e12):
        assert np.allclose(survx.cifreg_binom(TWO, {**d, "time": d["time"] * unit}, time=3 * unit, link=link).coef().values, f.coef().values, rtol=1e-10)


def test_separation_is_reported():
    d = sample()
    d["x"] = ((d["status"] == 1) & (d["time"] <= 3)).astype(float)
    for link in ("logit", "cloglog"):
        f = survx.cifreg_binom("Event(time, status) ~ x", d, time=3, link=link)
        assert not f.converged and "did NOT converge" in repr(f) and np.isnan(f.vcov().values).all()
        assert f.plot() is not None                                    # the figure leaves out what is not finite


def test_predictions_and_methods():
    d = sample()
    f = survx.cifreg_binom("Event(time, status) ~ x + arm", d, time=3, link="cloglog")
    new = {"x": [0.0, np.nan, 1e4, -1e4], "arm": ["new"] * 4}
    p = f.predict(new)
    assert np.isnan(p[1]) and p[2:].tolist() == [1.0, 0.0] and p[0] == pytest.approx(-np.expm1(-np.exp(f.coef()["(Intercept)"] + f.coef()["armnew"])), rel=1e-12)
    assert f.predict(new, times=3).tolist()[0] == p[0]
    for call, text in ((lambda: f.predict(new, times=4), "at time 3 only"), (lambda: f.predict(new, cause=2), "cannot predict cause 2"), (f.logLik, "no likelihood"), (f.AIC, "no likelihood"),
                       (f.BIC, "no likelihood"), (lambda: f.anova(f), "no likelihood"), (f.simulate, "not the event times"), (lambda: f.vcov(cause=2), "cause")):
        with pytest.raises(survx.SurvXError, match=text):
            call()
    assert f.update("~ . - arm").coef().names == ["(Intercept)", "x"] and f.nobs() == 160 and f.formula() == "Event(time, status) ~ x + arm"
    again = pickle.loads(pickle.dumps(copy.deepcopy(f)))
    assert again.predict(new).tolist()[0] == p[0] and repr(again) == repr(f)
    assert list(f.to_frame()["term"]) == ["(Intercept)", "x", "armnew", "armother"] and "Scheike" in repr(survx.sx_references(f))
    assert survx.methods_used(f).table["setting"].tolist()[0] and "NULL" in repr(survx.methods_used(f))


@pytest.mark.parametrize("change, text", [
    ({"time": 0}, "single positive number"), ({"time": [1, 2]}, "single positive number"), ({"time": None}, "time must be"), ({"time": np.inf}, "single positive number"), ({"cause": 1.5}, "cause must be"),
    ({"cause": 4}, "no event of cause 4 up to time 3"), ({"time": 1e-9}, "no event of cause 1 up to time 1e-09"), ({"max_iter": 0}, "max_iter must be a whole number, 1"), ({"link": "probit"}, "link"),
    ({"censoring": "~ 1"}, "has no covariate"), ({"censoring": "~ strata(z)"}, "are not allowed"), ({"censoring_strata": "site"}, "one-sided formula"), ({"weights": np.zeros(160)}, "all weights are zero"),
    ({"formula": TWO + " + strata(site)"}, "censoring_strata"), ({"formula": "Event(time, status, entry=time / 2) ~ x"}, "delayed entry")])
def test_refused_calls(change, text):
    with pytest.raises(survx.SurvXError, match=text):
        survx.cifreg_binom(**{"formula": TWO, "data": sample(), "time": 3, **change})


# ------------------------------------------------------------------------------------------- the figure
def test_the_forest_plot():
    d = sample()
    f = survx.cifreg_binom("Event(time, status) ~ x + z + arm", d, time=3)
    e, p = survx.estimates(f, level=0.8), f.plot(level=0.8)
    names = ["x", "z", "arm: new vs control", "arm: other vs control"]
    assert list(p.lines) == names == list(p.bands) and [t.get_text() for t in p.ax.get_yticklabels()] == names
    for i, k in enumerate(names):
        assert p.lines[k][0].get_xydata().tolist() == [[e["exp_estimate"][i + 1], 4 - i]]
        assert p.bands[k][0].get_segments()[0].tolist() == [[e["exp_lower"][i + 1], 4 - i], [e["exp_upper"][i + 1], 4 - i]]
    assert p.ax.get_xscale() == "log" and p.texts["subtitle"].get_text() == "Cause 1, time 3: effects with 80% intervals" and p.legend is None
    assert all(float(t.get_text()) == pytest.approx(v) for t, v in zip(p.ax.get_xticklabels(), p.ax.get_xticks()))
    q = f.plot(interval=False, reference=False, xscale="linear", col=["k", "r", "g", "b"], marker="s", lty=":", lwd=[1, 2, 3, 4], title="T", subtitle=None, xlab="ratio", caption="note")
    assert q.ax.get_xscale() == "linear" and not q.bands and len(q.ax.get_lines()) == 4 and q.lines["z"][0].get_color() == "r"
    assert {k: v.get_text() for k, v in q.texts.items()} == {"title": "T", "xlab": "ratio", "caption": "note"}
    fig, ax = plt.subplots()
    assert f.plot(ax=ax, xticks=[0.5, 1, 2], xlim=(0.2, 5)).ax is ax and ax.get_xlim() == (0.2, 5) and list(ax.get_xticks()) == [0.5, 1, 2]
    with pytest.raises(survx.SurvXError, match="no covariate effect"):
        survx.cifreg_binom("Event(time, status) ~ 1", d, time=3).plot()
    with pytest.raises(survx.SurvXError, match="col has 3 values"):
        f.plot(col=["k", "r", "g"])


def test_long_names_stay_on_the_page():
    d = sample()
    d["arm"] = np.where(d["arm"] == "control", "standard treatment without any further intervention", d["arm"])
    p = survx.cifreg_binom("Event(time, status) ~ x + arm", d, time=3).plot()
    p.fig.draw_without_rendering()
    for t in p.ax.get_yticklabels():
        b = t.get_window_extent()
        assert b.x0 >= 0 and b.x1 <= p.ax.get_window_extent().x0 + 1
    assert any("\n" in t.get_text() for t in p.ax.get_yticklabels())
