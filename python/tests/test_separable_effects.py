"""separable_effects() against an independent implementation in numpy (hazards by Newton's method, the estimators as sums over subjects: Stensrud et al. 2020,
eq. 10-12; 2021, sec. 7.3), identities, the forms of the data, the report and the figure."""
import numpy as np
import pytest

import survx

F = "Event(time, status) ~ z + x"
K = 10


def expit(v):
    return 1 / (1 + np.exp(-v))


def logistic(X, y):
    b = np.zeros(X.shape[1])
    for _ in range(50):
        p = expit(X @ b)
        b = b + np.linalg.solve(X.T @ (X * (p * (1 - p))[:, None]), X.T @ (y - p))
    return b


@pytest.fixture(scope="module")
def data():
    r, n = np.random.default_rng(11), 500
    z, x = r.normal(size=n), r.integers(0, 2, n).astype(float)
    a = (r.uniform(size=n) < expit(0.7 * z)).astype(int)
    time, status, on = np.full(n, float(K)), np.zeros(n, dtype=int), np.ones(n, dtype=bool)
    for k in range(K):
        for event, eta, end in ((0, -3 + 0.3 * z, k + 0.5), (2, -2.4 + 0.8 * a + 0.4 * z, k + 1.0), (1, -2.4 - 0.7 * a + 0.3 * z + 0.5 * x, k + 1.0)):
            hit = on & (r.uniform(size=n) < expit(eta))
            time[hit], status[hit] = end, event
            on &= ~hit
    return {"time": time, "status": status, "a": a, "z": z, "x": x, "w": r.integers(1, 4, n).astype(float)}


def by_hand(d, ps=True, t=0.0):
    """Cumulative incidences: method, combination 2 a_Y + a_D, interval."""
    n = len(d["time"])
    sub, k, y, c, e = [], [], [], [], []
    for i in range(n):
        j = min(int(np.ceil(d["time"][i])) - 1, K - 1)
        for q in range(j + 1):
            s = d["status"][i] if q == j else -1
            sub.append(i), k.append(q), y.append(s == 1), e.append(s == 2), c.append(s == 0 and d["time"][i] < K)
    sub, k, y, c, e = (np.array(v) for v in (sub, k, y, c, e))
    X = lambda i, q, a: np.column_stack([np.ones(len(i)), q, q ** 2, q ** 3, a, d["z"][i], d["x"][i]]).astype(float)
    full = X(sub, k, d["a"][sub])
    own = ~c & ~e
    by, bd, bc = logistic(full[own], y[own]), logistic(full[~c], e[~c]), logistic(full, c)
    gi, gk = np.repeat(np.arange(n), K), np.tile(np.arange(K), n)
    hy, hd, hc = ([expit(X(gi, gk, np.full(n * K, a)) @ b).reshape(n, K) for a in (0, 1)] for b in (by, bd, bc))
    v = np.ones(n)
    if ps:
        A = np.column_stack([np.ones(n), d["z"], d["x"]])
        p = expit(A @ logistic(A, d["a"]))
        v = 1 / np.where(d["a"] == 1, p, 1 - p)
    out = np.zeros((3, 4, K))
    for ay in (0, 1):
        for ad in (0, 1):
            q = 2 * ay + ad
            Sy = np.cumprod(1 - hy[ay], axis=1)
            out[0, q] = np.cumsum(hy[ay] * np.cumprod(1 - hd[ad], axis=1) * np.column_stack([np.ones(n), Sy[:, :-1]]), axis=1).mean(axis=0)
            for m, arm in ((1, ay), (2, ad)):
                for i in np.flatnonzero((d["a"] == arm) & (d["status"] == 1)):
                    s = int(np.ceil(d["time"][i])) - 1
                    W = v[i] / np.prod(1 - hc[arm][i, :s + 1])
                    if m == 1:
                        W *= np.prod((1 - hd[ad][i, :s + 1]) / (1 - hd[ay][i, :s + 1]))
                    else:
                        h = hy[ay][i] + (0 if ay == ad else (-1) ** ad * t)
                        W *= h[s] / hy[ad][i, s] * np.prod((1 - h[:s]) / (1 - hy[ad][i, :s]))
                    out[m, q, s:] += W
                out[m, q] /= v[d["a"] == arm].sum()
    return out


def curves(x):
    return x.estimates["risk"].reshape(-1, 4, K)


@pytest.mark.parametrize("ps", [True, False])
def test_three_estimators_by_hand(data, ps):
    x = survx.separable_effects(F, data, "a", breaks=range(K + 1), method="all", randomized=not ps, B=0)
    np.testing.assert_allclose(curves(x), by_hand(data, ps), rtol=1e-8)
    e = x.effects
    pick = lambda k: e["difference"][e["effect"] == k]
    np.testing.assert_allclose(pick("total"), pick("direct (a_D = 0)") + pick("indirect (a_Y = 1)"), atol=1e-14)
    np.testing.assert_allclose(pick("total"), pick("direct (a_D = 1)") + pick("indirect (a_Y = 0)"), atol=1e-14)


def test_sensitivity_by_hand(data):
    want = by_hand(data, t=0.004)[2]
    for t in (0.004, lambda k, a_y, data: np.full(len(k), 0.004)):
        x = survx.separable_effects(F, data, "a", breaks=range(K + 1), method="ipw_y", sensitivity=t, B=0)
        np.testing.assert_allclose(curves(x)[0], want, rtol=1e-8)
    seen = []

    def bias(k, a_y, data):
        seen.append((a_y, k[:3].tolist(), sorted(data), data["z"][:K + 1:K].tolist()))
        return 0 * k
    survx.separable_effects(F, data, "a", breaks=range(K + 1), method="ipw_y", sensitivity=bias, B=0)
    assert [s[0] for s in seen] == [0, 1] and seen[0][1] == [0, 1, 2] and seen[0][2] == sorted([*data, "k"]) and seen[0][3] == data["z"][:2].tolist()


def test_weights_are_repeated_subjects(data):
    again = np.repeat(np.arange(500), data["w"].astype(int))
    a = survx.separable_effects(F, data, "a", breaks=range(K + 1), method="all", weights=data["w"], B=0)
    b = survx.separable_effects(F, {k: v[again] for k, v in data.items()}, "a", breaks=range(K + 1), method="all", B=0)
    np.testing.assert_allclose(a.estimates["risk"], b.estimates["risk"], rtol=1e-8)


def test_units_and_kinds_of_data(data):
    pd = pytest.importorskip("pandas")
    fit = lambda d, a="a", f=F, **k: survx.separable_effects(f, d, a, breaks=range(K + 1), method="all", B=0, **k).estimates["risk"]
    want = fit(data)
    for shift, scale in ((0, 1e-8), (0, 1e8), (1e6, 1)):
        np.testing.assert_allclose(fit({**data, "z": data["z"] * scale + shift}), want, rtol=1e-7)
    text = np.where(data["a"] == 1, "treated", "control")
    for v in (text, pd.Categorical(text), data["a"] == 1, data["a"] * 7.5 + 2.5):
        np.testing.assert_allclose(fit(pd.DataFrame({**data, "a": v})), want, rtol=1e-9)
    back = pd.Categorical(text, categories=["treated", "control"])
    np.testing.assert_allclose(fit(pd.DataFrame({**data, "a": back})).reshape(3, 4, K), want.reshape(3, 4, K)[:, ::-1], rtol=1e-9)
    inter = fit(data, f="Event(time, status) ~ z + a:k")
    np.testing.assert_allclose(fit({**data, "a": text}, f="Event(time, status) ~ z + a:k"), inter, rtol=1e-9)
    tenth = survx.separable_effects(F, {**data, "time": data["time"] / 10}, "a", breaks=np.arange(K + 1) * 0.1, times=[0.3, 0.7], method="all", B=0)
    np.testing.assert_allclose(tenth.estimates["risk"], want, rtol=1e-9)


def test_rows_split_without_a_change_of_covariates(data):
    """Counting-process rows with the same covariates give the result of one row per subject, in any order of the subjects."""
    rows = [(i, 0.0, 3.0, 0) for i in range(500) if data["time"][i] > 3] + [(i, 3.0 if t > 3 else 0.0, t, s) for i, (t, s) in enumerate(zip(data["time"], data["status"]))]
    i, start, stop, status = (np.array(v) for v in zip(*rows))
    long = {"id": i, "start": start, "stop": stop, "status": status, **{k: data[k][i] for k in "azx"}}
    a = survx.separable_effects("Event(stop, status, entry = start) ~ z + x", long, "a", breaks=range(K + 1), id="id", method="all", B=20, rng=1)
    b = survx.separable_effects(F, data, "a", breaks=range(K + 1), method="all", B=20, rng=1)
    np.testing.assert_allclose(a.estimates["risk"], b.estimates["risk"], rtol=1e-9)
    assert a.ok == 20 and a.n == 500


def test_bootstrap_by_hand(data):
    x = survx.separable_effects(F, data, "a", breaks=range(K + 1), times=[5], method="ipw_y", B=20, rng=4)
    y = survx.separable_effects(F, data, "a", breaks=range(K + 1), times=[5], method="ipw_y", B=20, rng=4)
    np.testing.assert_array_equal(x.estimates["se"], y.estimates["se"])
    draws = survx._core.resample(500, 20, 4)
    rep = np.array([curves(survx.separable_effects(F, {k: v[d] for k, v in data.items()}, "a", breaks=range(K + 1), method="ipw_y", B=0))[0] for d in draws])
    np.testing.assert_allclose(x.estimates["se"], rep.std(axis=0, ddof=1).reshape(-1), rtol=1e-6)
    np.testing.assert_allclose(x.estimates["upper"], np.quantile(rep, 0.975, axis=0).reshape(-1), rtol=1e-6)
    e = x.effects
    np.testing.assert_allclose(e["lower"][0], np.quantile(rep[:, 3, 4] - rep[:, 0, 4], 0.025), rtol=1e-5)
    np.testing.assert_allclose(e["ratio_upper"][1], np.exp(np.quantile(np.log(rep[:, 2, 4] / rep[:, 0, 4]), 0.975)), rtol=1e-6)


def test_other_functions_refuse_the_result(data):
    x = survx.separable_effects(F, data, "a", breaks=range(K + 1), B=0)
    for call in (x.predict, x.coef, x.vcov, x.residuals, x.formula):
        with pytest.raises(survx.UndefinedMethodError, match=r"separable_effects\(\)"):
            call()
    with pytest.raises(survx.SurvXError, match="four combinations"):
        survx.assess(x, data=data, times=5)
    with pytest.raises(survx.SurvXError, match="takes a model fitted by"):
        survx.adjusted_risk(x, data, "a", B=0)
    with pytest.raises(survx.SurvXError, match='what must be one of "risk", "effect", "curve"'):
        x.to_frame("balance")
    assert "separable_effects" in repr(survx.methods_used(x))


def test_report_and_figure(data, tmp_path):
    plt = pytest.importorskip("matplotlib.pyplot")
    x = survx.separable_effects(F, data, "a", breaks=range(K + 1), method="all", B=20, rng=1)
    page = open(survx.report(x, tmp_path / "x.html"), encoding="utf-8").read()
    assert "Separable direct and indirect effects" in page and "data:image/png" in page and "<code>" not in page and "None" not in page
    f = x.plot()
    assert np.size(f.ax) == 3 and len(f.lines) == 4 and len(f.bands) == 4 and f.legend is not None
    assert len({a.get_ylim() for a in f.ax}) == 1
    g = x.plot(method="ipw_d", interval=False, legend=False, title="A", caption=None)
    assert np.size(g.ax) == 1 and not g.bands and g.legend is None and g.texts["title"].get_text() == "A"
    with pytest.raises(survx.InvalidInputError, match="must be one or several of the methods"):
        x.plot(method="ipw")
    plt.close("all")
