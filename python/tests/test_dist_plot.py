"""dist_plot() against formulas written here, and the choices of the figure."""
from statistics import NormalDist

import numpy as np
import pytest

import survx

pytest.importorskip("matplotlib").use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


@pytest.fixture(scope="module")
def data():
    r = np.random.default_rng(8)
    n = 240
    x, c = r.normal(size=n), r.uniform(0.5, 6, n)
    a, b = 3 * r.weibull(1.5, n) * np.exp(-0.3 * x), r.exponential(6, n)
    t = np.round(np.minimum(np.minimum(a, b), c), 2) + 0.01
    two = np.where((c <= a) & (c <= b), 0, np.where(a <= b, 1, 2))
    return {"time": t, "two": two, "event": (two > 0).astype(int), "x": x, "g": np.where(np.arange(n) % 3 == 0, "a", "b"), "entry": t * r.uniform(0, 0.6, n)}


@pytest.fixture(autouse=True)
def closed():
    yield
    plt.close("all")


def nelson(time, event, entry=None):
    at = np.unique(time[event])
    risk = [np.sum((time >= t) & ((entry < t) if entry is not None else True)) for t in at]
    return at, np.cumsum([np.sum((time == t) & event) for t in at] / np.array(risk, dtype=float))


@pytest.mark.parametrize("entry", [False, True])
@pytest.mark.parametrize("cause", [1, 2])
def test_the_four_panels_by_hand(data, cause, entry):
    f = survx.dist_plot("Event(time, two, entry=entry) ~ g" if entry else "Event(time, two) ~ g", data, cause=cause)
    for i, g in enumerate("ab"):
        own = data["g"] == g
        t, H = nelson(data["time"][own], data["two"][own] == cause, data["entry"][own] if entry else None)
        F = 1 - np.exp(-H)
        for ax, x, y in zip(f.ax, (t, np.log(t), np.log(t), np.log(t)), (H, np.log(H), [NormalDist().inv_cdf(p) for p in F], np.log(np.expm1(H)))):
            np.testing.assert_allclose(ax.lines[i].get_xdata(), x, rtol=1e-13)
            np.testing.assert_allclose(ax.lines[i].get_ydata(), y, rtol=1e-9, atol=1e-12)
        rows = f.plot_data()["group"] == g
        np.testing.assert_allclose(f.plot_data()["H"][rows], H, rtol=1e-13)
        np.testing.assert_allclose(f.plot_data()["S"][rows], 1 - F, rtol=1e-13)


def test_a_weibull_sample_is_a_line_with_the_slope_of_its_shape():
    n = 4000
    t = 2 * (-np.log(1 - (np.arange(1, n + 1) - 0.5) / n)) ** (1 / 1.7)               # quantiles: no sampling error
    f = survx.dist_plot("Event(time, status) ~ 1", {"time": t, "status": np.ones(n, int)})
    line = f.ax[1].lines[0]
    x, y = line.get_xdata()[200:-40], line.get_ydata()[200:-40]
    slope, first = np.polyfit(x, y, 1)
    assert slope == pytest.approx(1.7, abs=0.01) and np.abs(y - first - slope * x).max() < 0.02
    x, y = (v[200:-40] for v in f.ax[2].lines[0].get_data())
    assert np.abs(y - np.polyval(np.polyfit(x, y, 1), x)).max() > 0.1                  # and not in the log-normal panel


def test_cox_snell_residuals_by_hand(data):
    f = survx.parsurv("Event(time, event) ~ x", data, baseline="weibull")
    b = f.coef().values                                                                # log rate, x, log shape
    r = np.exp(b[0] + b[1] * data["x"]) * data["time"] ** np.exp(b[2])
    t, H = nelson(r, data["event"] == 1)
    p = survx.dist_plot(f)
    np.testing.assert_allclose(p.plot_data()["residual"], t, rtol=1e-9)
    np.testing.assert_allclose(p.plot_data()["cumhaz"], H, rtol=1e-12)
    late = survx.parsurv("Event(time, event, entry=entry) ~ x", data, baseline="weibull")
    b = late.coef().values                                                             # with entry: the hazard from the entry on
    r = np.exp(b[0] + b[1] * data["x"]) * (data["time"] ** np.exp(b[2]) - data["entry"] ** np.exp(b[2]))
    np.testing.assert_allclose(survx.dist_plot(late).plot_data()["residual"], nelson(r, data["event"] == 1)[0], rtol=1e-8)


def test_the_residuals_of_every_cause(data):
    for baseline in ("cox", "weibull"):
        f = survx.csc("Event(time, two) ~ x", data, baseline=baseline)
        for k in (1, 2):
            t, H = nelson(f.residuals("coxsnell")[f"cause{k}"], data["two"] == k)
            p = survx.dist_plot(f, cause=k).plot_data()
            np.testing.assert_allclose(p["residual"], t, rtol=1e-13)
            np.testing.assert_allclose(p["cumhaz"], H, rtol=1e-12)


def test_residuals_that_differ_by_rounding_only_are_tied():
    # subjects with the same covariate, an event and a later censoring before the next event, have the same residual
    r = np.random.default_rng(3)
    n = 400
    d = {"time": np.round(r.exponential(size=n), 3) + 0.001, "status": r.integers(0, 2, n), "x": np.round(r.normal(size=n) * 2) / 7}
    f = survx.cox("Event(time, status) ~ x", d)
    u = np.array([float(f"{v:.9e}") for v in f.residuals("coxsnell")])
    t, H = nelson(u, d["status"] == 1)
    assert len(np.unique(u)) < len(np.unique(f.residuals("coxsnell")))                 # the data have such pairs
    np.testing.assert_allclose(survx.dist_plot(f).plot_data()["cumhaz"], H, rtol=1e-12)


def test_the_texts_and_layers_can_be_changed(data):
    f = survx.dist_plot("Event(time, event) ~ g", data)
    assert [a.get_title() for a in f.ax] == [f"{k}: straight line?" for k in ("exponential", "Weibull", "log-normal", "log-logistic")]
    assert [" ".join(a.get_ylabel().split()) for a in f.ax] == ["Cumulative hazard H(t)", "log H(t)", "probit(1 - S(t))", "logit(1 - S(t))"]
    assert [a.get_xlabel() for a in f.ax] == ["Time", "log time", "log time", "log time"]
    assert f.ax[0].get_xlim()[0] == 0 and f.ax[0].get_ylim()[0] == 0
    assert len({tuple(np.atleast_1d(a.get_linestyle())) for a in f.ax[0].lines}) == 2 and f.legend is not None
    f = survx.dist_plot("Event(time, event) ~ g", data, xlab=None, ylab="H", title="T", subtitle=None, caption="C", labels={"a": "first"}, legend=False, lty="--",
                        col=["k", "r"], xlim=(0, 1))
    assert not any(a.get_xlabel() for a in f.ax) and {a.get_ylabel() for a in f.ax} == {"H", ""} and "subtitle" not in f.texts
    assert f.texts["title"].get_text() == "T" and list(f.lines) == ["first", "b"] and f.legend is None and f.ax[2].get_xlim() == (0, 1)
    c = survx.cox("Event(time, event) ~ x", data)
    assert len(survx.dist_plot(c).ax.lines) == 2 and len(survx.dist_plot(c, reference=False).ax.lines) == 1


@pytest.mark.parametrize("scale", [dict(xscale="log", yscale="log"), dict(xscale="log"), dict(yscale="log")])
def test_the_diagonal_on_log_axes(data, scale):
    f = survx.dist_plot(survx.cox("Event(time, event) ~ x", data), **scale)
    f.fig.canvas.draw()
    x, y = f.ax.lines[1].get_data()
    np.testing.assert_allclose(x, y)
    assert min(f.ax.get_xlim()) >= 0


def test_the_axes_of_the_user(data):
    fig, axes = plt.subplots(2, 2)
    assert survx.dist_plot("Event(time, event) ~ 1", data, ax=axes).fig is fig
    with pytest.raises(survx.InvalidInputError, match="4 panels"):
        survx.dist_plot("Event(time, event) ~ 1", data, ax=axes[0, 0])


def test_refused_calls(data):
    c = survx.cox("Event(time, event) ~ x", data)
    for call, text in ((lambda: survx.dist_plot("Event(time, event) ~ g"), "needs data"), (lambda: survx.dist_plot(c, data), "with a formula only"),
                       (lambda: survx.dist_plot("Event(time, event) ~ g", data, xscale="log"), "transformed already"), (lambda: survx.dist_plot(c, cause=2), "cause must be 1"),
                       (lambda: survx.dist_plot(survx.km("Event(time, event) ~ g", data)), "a formula or a model"), (lambda: survx.dist_plot("Event(time, event) ~ x", data), "continuous variable"),
                       (lambda: survx.dist_plot("Event(time, event) ~ 1", {"time": np.ones(5), "event": np.ones(5, int)}), "two different times")):
        with pytest.raises(survx.SurvXError, match=text):
            call()
    assert plt.get_fignums() == []
