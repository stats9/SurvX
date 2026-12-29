"""time_effects(): the final models against the partial likelihood written here, the choice, the bootstrap, the notes, the figures and report()."""
import math
import pickle
import warnings

import numpy as np
import pytest

import survx

pytest.importorskip("matplotlib").use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_checks import problems  # noqa: E402

ONE, TWO = "Event(time, event) ~ x + z", "Event(time, status) ~ x + z"


@pytest.fixture(scope="module")
def data():
    r = np.random.default_rng(4)
    n = 300
    x, z = r.integers(0, 2, n) * 1.0, r.normal(size=n)
    t, end = 3 * np.exp(-0.3 * z) * r.weibull(np.where(x == 1, 0.7, 1.4)), r.uniform(0, 6, n)
    event = (t <= end).astype(int)
    return {"time": np.minimum(t, end), "event": event, "status": event * (1 + (r.random(n) < 0.4)), "x": x, "z": z, "entry": np.minimum(t, end) * r.uniform(0, 0.6, n),
            "group": np.array(["standard of care", "intensified regimen", "other"], dtype=object)[r.integers(0, 3, n)]}


@pytest.fixture(autouse=True)
def closed():
    yield
    plt.close("all")


def first(x):
    return next(iter(x.units.values()))


@pytest.mark.parametrize("form", ["constant", "log", "piecewise", "spline"])
def test_the_final_model_by_hand(data, form):
    """The partial log-likelihood from the hazard ratios at every event time, and that no small change of the coefficient of z improves it."""
    fit, ev = survx.cox(ONE, data), np.sort(data["time"][data["event"] == 1])
    x = survx.time_effects(fit, fix={"x": form}, times=ev)
    effects, u = x.table("effects"), first(x)
    b = np.log(np.asarray(effects["hr"])[np.asarray(effects["term"]) == "x"]) if form != "constant" else np.full(len(ev), u.final.coefficients["x"])
    assert len(b) == len(ev)

    def loglik(bz):
        out = 0.0
        for t, bx in zip(ev, b):
            at = data["time"] >= t
            eta = bx * data["x"] + bz * data["z"]
            out += eta[data["time"] == t][0] - math.log(np.exp(eta[at]).sum())
        return out
    bz = u.final.coefficients["z"]
    best = loglik(bz)
    want = float(fit.logLik()) if form == "constant" else [r for r in np.asarray(x.table("forms")["loglik"])]
    assert np.min(np.abs(np.atleast_1d(want) - best)) < 1e-7
    assert best > max(loglik(bz + 1e-3), loglik(bz - 1e-3))


def test_the_log_form_is_the_tt_term_of_cox(data):
    a = first(survx.time_effects(survx.cox(ONE, data), fix={"x": "log"})).final.coefficients
    b = survx.cox(ONE + " + tt(x)", data, tt=np.log).coef()
    np.testing.assert_allclose([a["x:log"], a["z"]], [b["tt(x)"], b["z"]], rtol=1e-7)


@pytest.mark.parametrize("model", ["cox", "csc", "fg"])
def test_constant_effects_give_the_model_back(data, model):
    fit = getattr(survx, model)(ONE if model == "cox" else TWO, data)
    x = survx.time_effects(fit, forms="constant")
    new, times = {"x": [0.0, 1.0], "z": [0.2, -1.0]}, [0.5, 1, 3]
    np.testing.assert_allclose(np.asarray(x.predict(new, times)), np.asarray(fit.predict(new, times)), rtol=1e-6)


def test_every_bootstrap_sample_counts(data):
    """A sample in which no effect is flagged has a constant effect; it is not left out of the shares."""
    x = survx.time_effects(survx.cox("Event(time, event) ~ z + group", data), bootstrap=24, rng=3)
    (b,) = x.bootstrap.values()
    assert b.ok == b.B == 24
    again = survx.time_effects(survx.cox("Event(time, event) ~ z + group", data), bootstrap=24, rng=3)
    assert repr(again.table("stability")) == repr(x.table("stability"))


def test_a_kaplan_meier_scale_that_ends_early_is_named(data):
    d = {k: v.copy() for k, v in data.items()}
    k = np.flatnonzero(d["event"])[0]
    d["time"], d["entry"] = d["time"] + 0.01, d["entry"] + 0.001
    d["time"][k], d["entry"][k] = 1e-4, 0.0
    fit = survx.cox("Event(time, event, entry=entry) ~ x + z", d)
    with pytest.warns(UserWarning, match="falls to 0 at t = 1e-04"):
        test = survx.ph_test(fit)
    assert np.isnan(np.asarray(test.table["p"], dtype=float)).all()              # no value made of rounding errors
    x = survx.time_effects(fit)
    assert "falls to 0" in repr(x) and 'transform = "rank"' in repr(x)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert np.isfinite(np.asarray(survx.ph_test(fit, "rank").table["p"], dtype=float)).all()
        assert "falls to 0" not in repr(survx.time_effects(fit, transform="rank"))


@pytest.mark.parametrize("case", ["log", "steps", "causes", "constant", "layers", "own axis"])
def test_figures(data, case):
    fit = survx.cox(ONE, data)
    if case == "causes":
        p = survx.time_effects(survx.csc("Event(time, status) ~ x + group", data), screen="all").plot(term="group")
        assert len([a for a in p.fig.axes if a.lines]) == 4
    elif case == "constant":
        p = survx.time_effects(survx.cox("Event(time, event) ~ z + group", data)).plot()
    elif case == "layers":
        p = survx.time_effects(fit, fix={"x": "log"}).plot(scale="log", residuals=False, rug=False, interval=False, legend=False, title="A", subtitle=None, caption="B")
        ax = p.fig.axes[0]
        assert not ax.collections and p.fig.texts and not p.fig.legends
    elif case == "own axis":
        ax = plt.figure(figsize=(5, 4)).add_subplot()
        survx.time_effects(fit, fix={"x": "log"}).plot(term="x", ax=ax)
        assert ax.lines
        return
    else:
        p = survx.time_effects(fit, fix={"x": "log" if case == "log" else "piecewise"}).plot()
        lo, hi = p.fig.axes[0].get_ylim()
        assert 0 < lo < 1 < hi < 5000                                             # not the range of a curve that is unbounded near time 0
    assert problems(p) == []


def test_report_and_pickle(data, tmp_path):
    x = survx.time_effects(survx.csc(TWO, data), screen="all")
    survx.report(x, tmp_path / "a.html")
    page = (tmp_path / "a.html").read_text(encoding="utf-8")
    assert page.startswith("<!DOCTYPE html>") and "data:image/png;base64" in page and "Cause 2" in page
    assert repr(pickle.loads(pickle.dumps(x))) == repr(x)


def test_refusals(data):
    fit = survx.cox(ONE, data)
    for f, text in [(lambda: survx.time_effects(survx.parsurv(ONE, data)), "class ParSurvFit"), (lambda: survx.time_effects(fit, bootstrap=20), "rng"),
                    (lambda: survx.time_effects(fit, terms="w"), "w"), (lambda: survx.time_effects(fit, fix={"x": "cubic"}), "cubic"),
                    (lambda: survx.assess(survx.time_effects(fit), times=1), "assess\\(\\) the model"), (lambda: survx.time_effects(fit).table("stability"), "bootstrap = 200"),
                    (lambda: survx.report(fit, "a.html"), "report\\(\\) takes the result")]:
        with pytest.raises(survx.SurvXError, match=text):
            f()


def test_fine_gray_weights_with_tied_times():
    """Without delayed entry the screening and both routes of the frailty model use the weights of fg(), also when times are tied."""
    r = np.random.default_rng(11)
    n = 300
    d = {"x": r.normal(size=n), "z": r.normal(size=n), "id": np.repeat(np.arange(60), 5), "zero": np.zeros(n)}
    t, end = r.exponential(3 * np.exp(-0.4 * d["x"])), r.uniform(1, 8, n)
    d["time"], d["status"] = np.maximum(np.ceil(4 * np.minimum(t, end)), 1) / 4, (t <= end) * (1 + (r.random(n) < 0.4))
    fit = survx.fg("Event(time, status) ~ x + z", d)
    np.testing.assert_allclose(survx.time_effects(fit, rng=1).table("screening")["chisq"][:2], survx.ph_test(fit).table["chisq"][:2], rtol=1e-8)
    a, b = (survx.fg("Event(time, status) ~ x + z + frailty(id)" + more, d) for more in ("", " + offset(zero)"))
    np.testing.assert_allclose(b.coefficients.values, a.coefficients.values, rtol=1e-6)
