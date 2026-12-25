"""cif_plot(): against the curves of cif_data() and the figures of the fits, numbers counted here, and the choices of the figure."""
import warnings

import numpy as np
import pandas as pd
import pytest

import survx

pytest.importorskip("matplotlib").use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from plot_checks import problems  # noqa: E402

E, NEW = "Event(time, status) ~ ", {"x": [-1.0, 1.0]}
LEGEND = lambda r: [t.get_text() for t in r.legend.get_texts()]


@pytest.fixture(scope="module")
def d():
    g = np.random.default_rng(12)
    n = 220
    x = g.normal(size=n)
    a, b, c = g.exponential(4 * np.exp(-0.6 * x)), g.exponential(5 * np.exp(-0.5 * x)), g.uniform(1, 9, n)
    time = np.minimum(np.minimum(a, b), c)
    return pd.DataFrame({"time": time, "status": np.where(time == c, 0, np.where(time == a, 1, 2)), "x": x, "g": np.where(np.arange(n) % 2 == 0, "a", "b"), "entry": 0.4 * time * (np.arange(n) % 3 > 0),
                         "left": np.floor(time), "right": np.where(time == c, np.inf, np.floor(time) + 1)})


@pytest.fixture(scope="module")
def fits(d):
    return {"direct": survx.directcif(E + "x", d), "Fine-Gray": survx.fg(E + "x", d), "Cox": survx.csc(E + "x", d), "Weibull": survx.csc(E + "x", d, baseline="weibull")}


@pytest.fixture(scope="module")
def groups(d):
    return survx.aj(E + "g", d, band="ep", B=100, rng=1)


@pytest.fixture(autouse=True)
def closed():
    yield
    plt.close("all")


def test_the_figure_draws_the_rows_of_cif_data(fits):
    want = survx.cif_data(fits, NEW, times=[1, 2, 6], B=20, rng=3)
    r = survx.cif_plot(fits, NEW, times=[1, 2, 6], B=20, rng=3)
    t = r.plot_data()
    for k in want.names:
        np.testing.assert_array_equal(t[k], want[k])
    names = list(dict.fromkeys(t["curve"]))
    assert names[:2] == ["direct: x = -1", "direct: x = 1"] and len(names) == 8 and LEGEND(r) == names
    for panel, ax in enumerate(r.ax):
        for name in names:
            own = (t["curve"] == name) & (t["cause"] == panel + 1)
            line = next(v for v in r.lines[name] if v.axes is ax)
            np.testing.assert_array_equal(line.get_xdata(), t["time"][own])
            np.testing.assert_array_equal(line.get_ydata(), t["cif"][own])
            assert (line.get_drawstyle() == "steps-post") == bool(t["step"][own][0])


def test_the_figure_of_one_fit_is_that_of_its_method(fits, groups):
    for r, s in ((survx.cif_plot(fits["direct"], NEW), fits["direct"].plot(NEW)), (survx.cif_plot(fits["Cox"], rng=2, B=20), fits["Cox"].plot(rng=2, B=20)),
                 (survx.cif_plot(groups), groups.plot()), (survx.cif_plot(groups, layout="stacked"), groups.plot(layout="stacked"))):
        t, u = r.plot_data(), s.plot_data()
        for k in ("curve", "cause", "time", "cif"):
            np.testing.assert_array_equal(t[k], u[k])
        if r.bands:
            np.testing.assert_allclose(t["lower"], u["lower"], rtol=1e-12)
        assert [len(a.lines) for a in np.atleast_1d(r.ax)] == [len(a.lines) for a in np.atleast_1d(s.ax)] and len(r.bands) == len(s.bands)


def test_intervals_without_random_numbers(fits):
    r = survx.cif_plot(fits)
    assert not r.bands and np.isnan(r.plot_data()["lower"]).all() and "intervals" not in r.texts["subtitle"].get_text()
    r = survx.cif_plot({k: fits[k] for k in ("direct", "Weibull")})
    assert len(r.bands) == 2 and "95% pointwise intervals" in " ".join(r.texts["subtitle"].get_text().split())
    with pytest.raises(survx.SurvXError, match="rng"):
        survx.cif_plot(fits["Fine-Gray"], conf_int=True)
    assert not survx.cif_plot(fits["Fine-Gray"], conf_int=True, B=1).bands


def numbers(r):
    return [t.get_text() for t in r.fig.texts + [t for a in r.fig.axes for t in a.texts] if t.get_text().isdigit()]


def test_numbers_at_risk_by_counting(d, fits, groups):
    count = lambda keep, at: str(int((keep & (d.time >= at) & (d.entry < at if at > 0 else d.entry == 0)).sum()))
    late = survx.csc("Event(time, status, entry) ~ x", d)
    r = survx.cif_plot(late, cause=1, xticks=[0, 2, 4])
    assert numbers(r)[:3] == [count(d.x < np.inf, u) for u in (0, 2, 4)]
    r = survx.cif_plot(groups, cause=1, xticks=[0, 3])
    want = {str(int(((d.g == g) & (d.time >= u)).sum())) for g in "ab" for u in (0, 3)}
    assert set(numbers(r)) == want
    assert not numbers(survx.cif_plot(groups, cause=1, risk_table=False))


def test_the_reference_is_the_estimate_of_all_subjects(d, fits):
    t = survx.cif_plot(fits["direct"], reference=True).plot_data()
    own = t["curve"] == "Aalen-Johansen, all subjects"
    want = survx.cif_data(survx.aj(E + "1", d))
    for k in ("cause", "time", "cif", "se", "lower", "upper"):
        np.testing.assert_allclose(t[k][own], want[k], rtol=1e-12)
    late = "Event(time, status, entry) ~ "
    t = survx.cif_plot(survx.csc(late + "x", d), reference=True).plot_data()
    np.testing.assert_allclose(t["cif"][t["model"] == "Aalen-Johansen"], survx.cif_data(survx.aj(late + "1", d))["cif"], rtol=1e-12)


def test_a_curve_ends_with_its_group(d):
    r = survx.cif_plot(survx.aj(E + "g", d[(d.g == "a") | (d.time < 4)]), times=[1, 3, 8])
    t = r.plot_data()
    assert t["time"][t["profile"] == "a"].tolist() == [1, 3, 8] * 2 and t["time"][t["profile"] == "b"].tolist() == [1, 3] * 2


def test_stacked_incidences_above_1_are_told(fits):
    f = fits["Fine-Gray"]
    far = {"x": [4.0]}
    with pytest.warns(UserWarning, match="add up to more than 1"):
        r = survx.cif_plot(f, far, layout="stacked")
    t = survx.cif_data(f, far, conf_int=False, cause=1)
    u = survx.cif_data(f, far, conf_int=False, cause=2)
    start = t["time"][np.flatnonzero(t["cif"] + u["cif"] > 1)[0]]
    said = r.texts["caption"].get_text().replace("\n", " ")
    assert f"more than 1 from t = {start:.3g};" in said and LEGEND(r)[-1] == "No event yet"
    assert "caption" not in survx.cif_plot(fits["Cox"], layout="stacked").texts
    assert LEGEND(survx.cif_plot(fits["Cox"], layout="stacked", cause=1)) == ["Cause 1", "No event of these causes"]


def test_values_at_marked_times_are_exact(d, fits):
    at, big = [1.03, 2.77], pd.concat([d.assign(time=d.time * (1 + 1e-4 * k)) for k in range(6)], ignore_index=True)
    models = [fits["direct"], fits["Weibull"], fits["Fine-Gray"], survx.csc(E + "x", big), survx.fg(E + "x", big), survx.aj(E + "1", big)]
    for f in models:
        new = {} if isinstance(f, survx.AJFit) else dict(newdata={"x": [0.5]})
        want = [f"{v:.3f}" for v in survx.cif_data(f, times=at, cause=1, conf_int=False, **new)["cif"]]
        for r in (survx.cif_plot(f, cause=1, mark_times=at[::-1], **new), f.plot(mark_times=at, **new, **({} if isinstance(f, survx.FineGrayFit) else dict(cause=1)))):
            assert [t.get_text() for t in np.atleast_1d(r.ax)[0].texts if t.get_text().startswith("0.")] == want
    r = survx.cif_plot(fits["direct"], cause=1, mark_times=[2.77, 50], reference=True)
    want = [survx.cif_data(f, times=2.77, cause=1)["cif"][0] for f in (fits["direct"], survx.aj(E + "1", d))]
    assert [t.get_text() for t in r.ax.texts if t.get_text().startswith("0.")] == [f"{v:.3f}" for v in want]


def test_what_is_drawn_can_be_chosen(fits, groups):
    r = survx.cif_plot(groups, band=False, conf_int=False, legend=False, title="A", subtitle=None, xlab="Years", ylab=None, caption="note", cause_names={2: "Death"}, labels={"a": "Group A"})
    assert not r.bands and r.legend is None and r.texts["title"].get_text() == "A" and "subtitle" not in r.texts and r.ax[0].get_xlabel() == "Years" and r.ax[0].get_ylabel() == ""
    assert [a.get_title() for a in r.ax] == ["Cause 1", "Death"] and set(r.plot_data()["curve"]) == {"Group A", "b"} and r.texts["caption"].get_text() == "note"
    dotted = survx.cif_plot({"m": fits["direct"], "aj": groups}).texts["subtitle"].get_text()
    assert "dotted: 95% simultaneous band (equal precision)" in " ".join(dotted.split())
    r = survx.cif_plot(fits["direct"], layout="overlay", mark_times=[2, 50], percent=True, col=["black", "red"], lwd=3, ylim=(0, 1))
    assert r.ax.get_ylim() == (0, 1) and r.lines["Cause 2"][0].get_color() == "red" and sum("%" in t.get_text() for t in r.ax.texts) == 2
    _, ax = plt.subplots(1, 2)
    assert survx.cif_plot(fits["direct"], ax=ax, risk_table=False).ax[1] is ax[1]


@pytest.mark.parametrize("make", [lambda f, a: survx.cif_plot(f, NEW, reference=True, layout="overlay"), lambda f, a: survx.cif_plot(a, reference=True, cause_names=["A cause with a very long name", "D"]),
                                  lambda f, a: survx.cif_plot({"m": f["direct"], "a model with a long name for the legend of the figure": f["Weibull"]}, NEW, layout="stacked"),
                                  lambda f, a: survx.cif_plot(f, times=[3]), lambda f, a: survx.cif_plot(f["direct"], NEW, mark_times=[1, 2, 3, 4], figsize=(5, 4))])
def test_pages_without_a_fault(fits, groups, make):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert problems(make(fits, groups)) == []


def test_calls_without_a_meaning(d, fits, groups):
    f = fits["direct"]
    ic = survx.directcif("Interval(left, right, status) ~ x", d)
    for call, text in [(lambda: survx.cif_plot({}), "x must be a fitted model"), (lambda: survx.cif_plot(survx.cox("Event(time, status == 1) ~ x", d)), "takes models"), (lambda: survx.cif_plot(), "x"),
                       (lambda: survx.cif_plot(ic, reference=True), "interval-censored"), (lambda: survx.cif_plot(f, times=0), "later than 0"), (lambda: survx.cif_plot(f, cause=3), "1 to 2"),
                       (lambda: survx.cif_plot(groups, NEW), "no covariates"), (lambda: survx.cif_plot(f, NEW, labels=["a", "a"]), "labels must differ"), (lambda: survx.cif_plot(f, labels=["a", "b"]), "1 elements"),
                       (lambda: survx.cif_plot(f, cause_names=["a", "a"]), "cause_names must differ"), (lambda: survx.cif_plot(f, cause_names=["a"]), "one name for each cause"),
                       (lambda: survx.cif_plot(f, layout="grid"), "layout"), (lambda: survx.cif_plot(f, shade=False), "shade"), (lambda: survx.cif_plot(f, {"x": [np.nan]}), "missing values")]:
        with pytest.raises(survx.SurvXError, match=text):
            call()
    assert not numbers(survx.cif_plot(ic)) and not plt.close("all")
