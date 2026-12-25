"""hazard_plot() against formulas written here, and the choices of the figure."""
import warnings

import numpy as np
import pandas as pd
import pytest

import survx

pytest.importorskip("matplotlib").use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REF = "non-parametric (all subjects)"


@pytest.fixture(scope="module")
def data():
    r = np.random.default_rng(5)
    n = 250
    x, a, b, c = r.normal(size=n), r.weibull(1.5, n), r.exponential(6, n), r.uniform(0, 6, n)
    a = 3 * a * np.exp(-0.3 * x)
    t = np.minimum(np.minimum(a, b), c)
    two = np.where(t == c, 0, np.where(t == a, 1, 2))
    return pd.DataFrame({"time": t, "two": two, "event": (two > 0).astype(int), "x": x, "w": r.uniform(0.5, 2, n)})


@pytest.fixture(scope="module")
def fits(data):
    return {k: survx.parsurv("Event(time, event) ~ x", data, baseline=k) for k in ("weibull", "exponential")}


@pytest.fixture(scope="module")
def causes(data):
    return survx.csc("Event(time, two) ~ x", data, baseline="weibull")


@pytest.fixture(autouse=True)
def closed():
    yield
    plt.close("all")


def test_weibull_curves_and_limits_by_hand(fits):
    f = fits["weibull"]
    b, V = f.coef().values, f.vcov().values                                        # log rate, x, log shape: H = exp(b0 + b1 x) t^p
    at = np.array([0.5, 1.0, 3.0])
    p, z = np.exp(b[2]), 1.959963984540054
    H = np.exp(b[0] + 0.7 * b[1]) * at ** p
    for type, want, last in (("cumhaz", H, p * np.log(at)), ("hazard", H * p / at, 1 + p * np.log(at))):
        t = survx.hazard_plot(f, {"x": [0.7]}, type=type, times=at, reference=False).plot_data()
        G = np.column_stack([np.ones(3), np.full(3, 0.7), last])
        se = np.sqrt(np.einsum("ij,jk,ik->i", G, V, G))                              # of the logarithm
        np.testing.assert_allclose(t["value"], want, rtol=1e-10)
        np.testing.assert_allclose(t["lower"], want * np.exp(-z * se), rtol=1e-8)
        np.testing.assert_allclose(t["upper"], want * np.exp(z * se), rtol=1e-8)


def test_the_reference_is_the_estimate_without_a_model(data, fits, causes):
    of = lambda t: {c: t[c][t["curve"] == REF] for c in t.names}
    k = survx.km("Event(time, event) ~ 1", data)
    got = of(survx.hazard_plot(fits, type="survival").plot_data())
    at = data.time[data.event == 1].sort_values().unique()
    want = np.cumprod([1 - (data.time[data.event == 1] == s).sum() / (data.time >= s).sum() for s in at])
    np.testing.assert_allclose(got["value"][1:len(at) + 1], want, rtol=1e-12)
    assert got["value"][0] == 1 and got["time"][-1] == data.time.max() and k is not None
    h = survx.hazard_np("Event(time, two) ~ 1", data)
    got = of(survx.hazard_plot(causes).plot_data())
    for cause, curve in enumerate(h.hazard.values(), 1):
        np.testing.assert_array_equal(got["value"][got["cause"] == cause], curve["hazard"])
    got = of(survx.hazard_plot(causes, type="cumhaz", cause=2).plot_data())
    np.testing.assert_array_equal(got["value"][1:len(list(h.cumhaz.values())[1]["cumhaz"]) + 1], list(h.cumhaz.values())[1]["cumhaz"])


def test_the_hazards_of_the_causes_give_the_survival(causes):
    at = np.linspace(0.1, 5, 9)
    H = survx.hazard_plot(causes, type="cumhaz", times=at, reference=False, conf_int=False).plot_data()
    S = survx.hazard_plot(causes, type="survival", times=at, reference=False).plot_data()
    np.testing.assert_allclose(S["value"], np.exp(-H["value"].reshape(2, -1).sum(axis=0)), rtol=1e-9)


def test_names_of_the_curves(fits, causes):
    w, e = fits.values()
    legend = lambda r: [t.get_text() for t in r.legend.get_texts()]
    assert legend(survx.hazard_plot(fits)) == ["weibull", "exponential", REF]
    assert legend(survx.hazard_plot([w, w, e])) == ["Weibull PH (model 1)", "Weibull PH (model 2)", "exponential PH", REF]
    assert legend(survx.hazard_plot(fits, {"x": [0, 1]}, reference=False)) == ["weibull | x = 0", "weibull | x = 1", "exponential | x = 0", "exponential | x = 1"]
    assert legend(survx.hazard_plot(x=w, newdata={"x": [0, 1]}, labels=["low", "high"])) == ["low", "high", REF]
    r = survx.hazard_plot(causes, cause_names=["Relapse", "Death"])
    assert [a.get_title() for a in r.ax] == ["Relapse", "Death"] and r.ax[0].get_ylabel() == "Hazard (events per unit time)"


def test_what_is_drawn_can_be_chosen(fits):
    r = survx.hazard_plot(fits, conf_int=False, reference=False, legend=False, title="A", subtitle=None, xlab="Years", ylim=(0, 2), col=["black", "red"])
    assert not r.bands and r.legend is None and r.ax.get_ylim() == (0, 2) and r.texts["title"].get_text() == "A" and "subtitle" not in r.texts and r.ax.get_xlabel() == "Years"
    assert set(r.plot_data()["curve"]) == set(fits) and np.isnan(r.plot_data()["lower"]).all()
    _, ax = plt.subplots()
    assert survx.hazard_plot(fits, ax=ax).ax is ax


def test_the_reference_ends_with_the_times_of_the_figure(fits):
    for type in ("hazard", "cumhaz", "survival"):
        t = survx.hazard_plot(fits, type=type, times=[1, 2]).plot_data()
        assert t["time"].max() == 2


def test_calls_without_a_meaning(data, fits, causes):
    w = fits["weibull"]
    for call, text in [(lambda: survx.hazard_plot({}), "hazard_plot\\(\\) takes models"), (lambda: survx.hazard_plot([w, 3]), "takes models"), (lambda: survx.hazard_plot(), "x"),
                       (lambda: survx.hazard_plot(survx.cox("Event(time, event) ~ x", data)), "takes models"), (lambda: survx.hazard_plot([w, causes]), "different event types"),
                       (lambda: survx.hazard_plot(w, {"x": [np.nan, 1]}), "missing values in row\\(s\\) 1$"), (lambda: survx.hazard_plot(w, {"x": []}), "no rows|empty"),
                       (lambda: survx.hazard_plot(causes, {"x": [0, np.nan]}, type="survival"), "row\\(s\\) 2$"), (lambda: survx.hazard_plot(w, times=[0, 1]), "at least two"),
                       (lambda: survx.hazard_plot(causes, type="survival", cause=1), "all causes"), (lambda: survx.hazard_plot(w, interval=False), "interval"),
                       (lambda: survx.hazard_plot(survx.parsurv("Event(time, event) ~ frailty(id)", data.assign(id=np.arange(250) % 25))), "takes models")]:
        with pytest.raises(survx.SurvXError, match=text):
            call()


def test_models_of_other_data(data, fits):
    other = survx.parsurv("Event(time, event) ~ x", data.iloc[:100])
    with pytest.warns(UserWarning, match="'b' was not fitted to the times and events of 'a'"):
        survx.hazard_plot({"a": fits["weibull"], "b": other})
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        survx.hazard_plot({"a": fits["weibull"], "b": other}, reference=False)
