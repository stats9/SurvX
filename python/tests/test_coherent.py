"""cif_coherent(): the projection and the influence functions against independent numpy code, every kind of model, refusals and the figure."""
import copy
import pickle

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx

F = "Event(time, status) ~ x"


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def sample(n=250, seed=1, K=2):
    g = np.random.default_rng(seed)
    x = g.normal(size=n)
    t = np.column_stack([g.exponential(s * np.exp(-b * x)) for s, b in ((5, 0.8), (8, -0.6), (9, 0.4))[:K]])
    c = g.uniform(0, 15, n)
    time = np.minimum(t.min(1), c)
    return {"time": time, "status": np.where(time == c, 0, 1 + t.argmin(1)), "x": x, "o": g.normal(size=n) / 5, "arm": np.array(["a", "b"])[np.arange(n) % 2], "id": np.arange(n) % 50}


@pytest.fixture(scope="module")
def data():
    return sample()


@pytest.fixture(scope="module")
def fits(data):
    return [survx.fg(F, data, cause=k) for k in (1, 2)]


NEW = {"x": [0.0, 2.5, -2.5]}


def project(F, step, horizon_value):
    """The nearest coherent curves of one subject: F is causes x times (right-continuous steps of the given widths). G_k = min(F_k, c_k), the levels
    add up to one and every curve with a positive level loses the same area; two nested bisections on that area."""
    K = len(F)
    if F[:, -1].sum() <= 1:
        return F, 0.0

    def level(k, area):
        if (F[k] * step).sum() <= area:
            return 0.0
        lo, hi = 0.0, horizon_value[k]
        for _ in range(80):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if (np.maximum(F[k] - m, 0) * step).sum() > area else (lo, m)
        return hi
    lo, hi = 0.0, max((f * step).sum() for f in F)
    for _ in range(80):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if sum(level(k, m) for k in range(K)) > 1 else (lo, m)
    return np.minimum(F, np.array([level(k, hi) for k in range(K)])[:, None]), hi


@pytest.mark.parametrize("K", [2, 3])
def test_the_projection(K):
    d = sample(300, 3, K)
    models = [survx.fg(F, d, cause=k + 1) for k in range(K)]
    new, times = {"x": np.linspace(-3, 3, 7)}, np.array([1.0, 4.0, 9.0])
    r = survx.cif_coherent(*models, newdata=new, times=times, tau=12, interval=False)
    at = np.unique(np.r_[0, d["time"][d["time"] < 12], times])
    step = np.diff(np.r_[at, 12])
    curves = np.stack([m.predict(new, at).values for m in models], axis=1)
    changed = 0
    for i in range(7):
        # the area below the last level is unbounded only at the horizon itself: the value at tau closes the curve
        G, area = project(curves[i], step, curves[i][:, -1])
        own = r.estimates["coherent"].reshape(7, K, 3)[i]
        assert np.allclose(own, G[:, np.isin(at, times)], atol=1e-9)
        assert abs(r.removed[i] - area) < 1e-8 and np.allclose(r.estimates["cif"].reshape(7, K, 3)[i], curves[i][:, np.isin(at, times)], atol=1e-13)
        changed += area > 0
    assert changed >= 2 and (r.removed == 0).any()
    total = r.estimates["coherent"].reshape(7, K, 3).sum(1)
    assert total.max() <= 1 + 1e-12 and np.allclose(r.levels.values[r.removed > 0].sum(1), 1)


def test_intervals_of_the_separate_curves_and_of_subjects_that_are_not_changed(data, fits):
    r = survx.cif_coherent(*fits, newdata=NEW, times=[1, 3, 6], B=4000, rng=5)
    p = [f.predict(NEW, [1, 3, 6], se=True) for f in fits]
    for k in ("cif", "se", "lower", "upper"):
        assert np.allclose(r.estimates[k].reshape(3, 2, 3), np.stack([q[k].values for q in p], axis=1), rtol=1e-9)
    flat = r.removed == 0
    assert flat.any() and (~flat).any()
    e = {k: r.estimates[k].reshape(3, 2, 3)[flat] for k in ("cif", "coherent", "se", "coherent_lower", "coherent_upper")}
    assert np.array_equal(e["cif"], e["coherent"])
    # symmetric limits: the normal quantile times the standard error where no constraint is near, up to the error of 4000 draws
    half = (e["coherent_upper"] - e["coherent_lower"]) / 2
    assert np.allclose(half / e["se"], 1.96, atol=0.12)


def test_random_numbers(data, fits):
    call = lambda **k: survx.cif_coherent(*fits, newdata=NEW, times=[1, 6], B=200, **k).estimates
    a, b = call(rng=1), call(rng=1, threads=3)
    assert all(np.array_equal(a[k], b[k], equal_nan=True) for k in a.names)
    assert not np.array_equal(a["coherent_lower"], call(rng=2)["coherent_lower"])
    g = survx.cif_coherent(*fits, newdata=NEW, times=[1, 6], B=200, rng=np.random.default_rng(3))
    assert np.array_equal(g.estimates["coherent_upper"], call(rng=int(np.random.default_rng(3).integers(0, 2 ** 64, dtype=np.uint64)))["coherent_upper"])
    with pytest.raises(survx.InvalidTypeError, match="rng is required"):
        call()
    survx.cif_coherent(*fits, newdata=NEW, times=[1, 6], interval=False)


def test_every_kind_of_model(data, fits):
    ask = lambda *m, **k: survx.cif_coherent(*m, newdata=NEW, times=[1, 6], **k)
    base = ask(*fits, interval=False)
    csc, par, direct = survx.csc(F, data), survx.csc(F, data, baseline="weibull"), survx.directcif(F, data)
    path = survx.fg_path(F, data, cause=2, select="none", lambda_=0)
    r = ask(fits[0], path)
    assert r.models == ["Fine-Gray", "penalised Fine-Gray"] and not r.interval and np.allclose(r.estimates["coherent"], base.estimates["coherent"], atol=1e-6)
    for m, label in ((csc, "cause-specific Cox"), (par, "parametric cause-specific"), (direct, "directcif")):
        r = ask(m)
        assert r.models == [label] * 2
        both = np.stack([m.predict(NEW, [1, 6], cause=k).values for k in (1, 2)], axis=1)
        assert np.allclose(r.estimates["cif"], both.reshape(-1), atol=1e-12)
        if m is not direct:
            assert np.allclose(r.removed, 0, atol=1e-9)                       # coherent by construction
        mixed = ask(fits[0], {2: m})
        assert mixed.models == ["Fine-Gray", label] and np.allclose(mixed.estimates["cif"].reshape(3, 2, 2)[:, 1], both[:, 1], atol=1e-12)
        assert ask({"2": m, 1: fits[0]}, interval=False).models == mixed.models
    frail = survx.fg(F + " + frailty(id)", data, cause=2)
    assert ask(fits[0], frail).models[1] == "Fine-Gray with frailty"
    with pytest.raises(survx.InvalidInputError, match="given once only"):
        ask(fits[0], csc)
    with pytest.raises(survx.InvalidInputError, match="survival function"):
        ask(fits[0], survx.cox("Event(time, status > 0) ~ x + frailty(id)", data))


def test_options_of_the_fits(data):
    d = {**data, "w": 0.5 + (np.arange(250) % 3), "entry": data["time"] * 0.3}
    f = [survx.fg("Event(time, status, entry) ~ x + strata(arm) + offset(o) + cluster(id)", d, cause=k, weights=d["w"]) for k in (1, 2)]
    new = {"x": [0, 2.0], "arm": ["b", "a"], "o": [0.1, 0]}
    r = survx.cif_coherent(*f, newdata=new, times=[2, 5], B=200, rng=1)
    p = [m.predict(new, [2, 5], se=True) for m in f]
    assert np.allclose(r.estimates["se"].reshape(2, 2, 2), np.stack([q["se"].values for q in p], axis=1), rtol=1e-9)


def test_refusals(data, fits):
    ok = dict(newdata=NEW, times=[1, 6], B=200, rng=1)
    ask = lambda *m, **k: survx.cif_coherent(*m, **{**ok, **k})
    short = survx.fg(F, {**data, "x": np.where(np.arange(250) == 3, np.nan, data["x"])}, cause=2)
    for m, k, what in (((), {}, "needs fitted models"), ((fits[0],), {}, "at least two causes"), ((fits[0], fits[0]), {}, "given once only"), (fits, dict(times=[-1]), "negative"),
                       (fits, dict(times=[]), "times"), (fits, dict(tau=2), "tau must be"), (fits, dict(gamma=2), "gamma"), (fits, dict(B=50), "at least 100"), (fits, dict(level=2), "level"),
                       (fits, dict(interval="yes"), "interval must be"), (fits, dict(newdata=None), "newdata"), (fits, dict(newdata={"x": []}), "no rows"), (fits, dict(threads=0), "threads"),
                       (fits, dict(newdata={"x": [np.nan]}), "missing"), (fits, dict(newdata={"x": [np.nan]}, interval=False), "missing"), ((fits[0], short), {}, "same subjects"),
                       (({2: fits[0]}, fits[1]), {}, "fitted for cause 1"), ((fits[0], {5: survx.csc(F, data)}), {}, "no cause 5"), (({"b": fits[0]}, fits[1]), {}, "numbers of the causes"),
                       ((fits[0], {2: survx.csc(F, data)}), dict(interval=True), "every model is an fg"), ((fits[0], "model"), {}, "is not one"),
                       ((fits[0], survx.cifreg_binom(F, data, time=3)), {}, "predicted curves"), ((fits[0], survx.pseudo_glm(F, data, times=3)), {}, "predicted curves")):
        with pytest.raises(survx.SurvXError, match=what):
            ask(*m, **k)


def test_methods_of_the_result(fits):
    r = survx.cif_coherent(*fits, newdata=NEW, times=[1, 6], B=200, rng=1)
    s, text = r.summary(), repr(r)
    assert s.names == ["subject", "changed", "removed_area", "level.1", "level.2", "kappa"] and s["subject"].tolist() == [1, 2, 3]
    assert "Coherent cumulative incidences of 2 causes up to tau = 6" in text and "95% intervals" in text and "seed" in repr(survx.methods_used(r))
    ci = r.confint([2])
    assert ci["subject"].tolist() == [2] * 4 and ci.names[-1] == "coherent_upper" and len(r.confint()) == 12 and len(r.to_frame()) == 12
    for k, what in ((dict(level=0.9), "again"), (dict(parm=[9]), "numbers of subjects")):
        with pytest.raises(survx.InvalidInputError, match=what):
            r.confint(**k)
    with pytest.raises(survx.InvalidInputError, match="no intervals"):
        survx.cif_coherent(*fits, newdata=NEW, times=[1, 6], interval=False).confint()
    for name in ("coef", "vcov", "logLik", "predict", "residuals", "nobs", "formula", "update", "model_matrix", "simulate"):
        with pytest.raises(survx.UndefinedMethodError, match="not defined for"):
            getattr(r, name)()
    for q in (copy.deepcopy(r), pickle.loads(pickle.dumps(r))):
        assert repr(q) == text


def test_the_figure(fits):
    r = survx.cif_coherent(*fits, newdata=NEW, times=range(1, 11), B=200, rng=1)
    i = 1 + int(np.argmax(r.removed))
    fig = r.plot(subject=i)
    d = fig.plot_data()
    assert list(fig.lines) == ["Cause 1", "Cause 2", "Cause 1 (separate)", "Cause 2 (separate)", "Total (coherent)", "Total (separate)"] and len(fig.bands) == 2
    own = r.estimates["subject"] == i
    assert np.array_equal(d["value"][:20], r.estimates["coherent"][own]) and np.allclose(d["value"][40:50], r.estimates["coherent"][own].reshape(2, 10).sum(0))
    assert f"subject {i}" in fig.texts["subtitle"].get_text()
    small = r.plot(subject=i, conf_int=False, original=False, total=False, reference=False, legend=False)
    assert list(small.lines) == ["Cause 1", "Cause 2"] and not small.bands and small.legend is None and len(small.ax.lines) == 2
    one = survx.cif_coherent(*fits, newdata=NEW, times=5, B=200, rng=1).plot()
    assert all(a[0].get_marker() != "None" for a in one.lines.values())
    for bad in (0, 4, 1.5, "a", True):
        with pytest.raises(survx.SurvXError, match="subject must be"):
            r.plot(subject=bad)
