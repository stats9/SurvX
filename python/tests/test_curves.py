"""km() and aj(): estimates against independent code, behaviour of the results, and the figures."""
import copy
import pickle

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import survx
from plot_checks import check, problems

KM, AJ = "Event(time, one) ~ ", "Event(time, status) ~ "


def data(n=200, G=2, names=None, seed=3, ties=False):
    r = np.random.default_rng(seed)
    g = np.arange(n) % G
    t1, t2, c = r.exponential(1 / (0.12 * (1 + 0.5 * g))), r.exponential(8, n), r.uniform(1, 12, n)
    t = np.minimum.reduce([t1, t2, c])
    s = np.where(t == c, 0, np.where(t1 < t2, 1, 2))
    if ties:
        t = np.maximum(np.round(t), 1)
    names = np.array(names or list("ABCDEFGH")[:G], dtype=object)
    return {"time": t, "status": s, "one": (s == 1).astype(int), "arm": names[g], "entry": np.where(np.arange(n) % 4 < 2, 0, np.minimum(r.uniform(0, 3, n), 0.7 * t))}


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


@pytest.mark.parametrize("ties", [False, True])
def test_kaplan_meier_by_hand(ties):
    d = data(ties=ties)
    fit = survx.km(KM + "arm", d)
    for g, cv in fit.curves.items():
        t, e = d["time"][d["arm"] == g], d["one"][d["arm"] == g]
        at = np.unique(t[e == 1])
        Y, D = np.array([(t >= u).sum() for u in at]), np.array([((t == u) & (e == 1)).sum() for u in at])
        S = np.cumprod(1 - D / Y)
        with np.errstate(divide="ignore", invalid="ignore"):
            se = np.sqrt(np.cumsum(D / (Y * (Y - D))))
        np.testing.assert_array_equal(cv["time"], at)
        np.testing.assert_array_equal(cv["n.risk"], Y)
        np.testing.assert_allclose(cv["surv"], S, rtol=1e-13, atol=1e-15)
        ok = S > 1e-12
        np.testing.assert_allclose(cv["se"][ok], S[ok] * se[ok], rtol=1e-12)
        np.testing.assert_allclose(cv["lower"][ok], (S * np.exp(-1.959963984540054 * se))[ok], rtol=1e-12)
        below = at[S <= 0.5]
        m = fit.counts["median"][list(fit.curves).index(g)]
        assert m == below[0] if len(below) else np.isnan(m)


@pytest.mark.parametrize("ties, late", [(False, False), (True, False), (False, True)])
def test_aalen_johansen_by_hand(ties, late):
    d = data(ties=ties)
    fit = survx.aj("Event(time, status, entry) ~ 1" if late else AJ + "1", d)
    cv, t, s, e = fit.curves["All patients"], d["time"], d["status"], d["entry"] if late else np.full(200, -1.0)
    S, F, out = 1.0, np.zeros(2), []
    for u in np.unique(t[s > 0]):
        Y = ((t >= u) & (e < u)).sum()
        D = np.array([((t == u) & (s == k)).sum() for k in (1, 2)])
        F, S = F + S * D / Y, S * (1 - D.sum() / Y)
        out.append([u, S, *F])
    np.testing.assert_allclose(np.column_stack([cv[k] for k in ("time", "surv", "cif.1", "cif.2")]), out, rtol=1e-12, atol=1e-14)
    np.testing.assert_allclose(cv["surv"] + cv["cif.1"] + cv["cif.2"], 1, atol=1e-13)
    if late:
        assert fit.predict(times=[2, 5])["n.risk"].tolist() == [((t >= u) & (e < u)).sum() for u in (2, 5)]


def test_one_event_type_gives_one_minus_kaplan_meier_also_for_the_band():
    d = data()
    a, k = survx.aj(KM + "1", d, band="ep", B=200, rng=5), survx.km(KM + "1", d, band="ep", B=200, rng=5)
    a, k = a.curves["All patients"], k.curves["All patients"]
    np.testing.assert_allclose(a["cif.1"], 1 - k["surv"], atol=1e-13)
    np.testing.assert_allclose(a["band.lower.1"], 1 - k["band.upper"], atol=1e-12)


def test_random_numbers():
    d = data()
    f = lambda rng: survx.aj(AJ + "arm", d, test="ks", band="hw", B=100, rng=rng)
    assert repr(f(7)) == repr(f(7)) and repr(f(7)) != repr(f(8))
    big = f(2 ** 40)
    assert repr(big) == repr(f(2 ** 40)) and repr(big) != repr(f(2 ** 40 + 1))
    drawn = f(np.random.default_rng(1))
    used = dict(zip(*(survx.methods_used(drawn).table[k] for k in ("setting", "object"))))
    assert used["seed chosen by"] == "the generator given as rng" and repr(f(int(used["seed"]))) == repr(drawn)
    with pytest.raises(survx.InvalidTypeError, match="rng is required"):
        f(None)
    state = np.random.default_rng(1)
    survx.km(KM + "arm", d, rng=state)                       # nothing is drawn without a band
    assert state.random() == np.random.default_rng(1).random()


def test_results_are_fixed_copied_and_pickled():
    for f in (survx.km(KM + "arm", data(), band="hw", B=100, rng=1), survx.aj(AJ + "arm", data(), test="ks", B=100, rng=1)):
        for g in (pickle.loads(pickle.dumps(f)), copy.deepcopy(f)):
            assert repr(g) == repr(f) and repr(g.summary()) == repr(f.summary())
        with pytest.raises(AttributeError):
            f.level = 0.5
        assert f.curves["A"]["time"] is not None and "<pre>" in f._repr_html_()


def test_tables_and_frames():
    pytest.importorskip("pandas")
    f = survx.km(KM + "arm", data())
    frame = f.to_frame()
    assert list(frame.columns) == ["group", "time", "n.risk", "n.event", "surv", "se", "lower", "upper"] and len(frame) == sum(map(len, f.curves.values()))
    np.testing.assert_array_equal(f.curves["A"]["n_risk"], f.curves["A"]["n.risk"])
    with pytest.raises(KeyError, match="the columns are"):
        f.curves["A"]["nothing"]
    assert f.summary().to_frame().equals(f.counts.to_frame())
    for bad in (lambda: f.predict(cause=2), lambda: f.predict(times=[-1]), lambda: f.predict(newdata=1), lambda: survx.aj(AJ + "1", data()).predict(cause=1)):
        with pytest.raises(survx.SurvXError):
            bad()


# ------------------------------------------------------------------------------------------------------------------------------ figures
LONG = ["Standard chemotherapy with dose reduction", "Immunotherapy and radiotherapy, both arms", "X"]
FEW = {"time": np.array([1., 2, 2, 3, 5, 6, 6, 7]), "one": np.array([0, 0, 0, 1, 0, 1, 0, 0]), "status": np.array([0, 0, 0, 1, 0, 2, 0, 0]), "arm": np.array(["x", "y"] * 4, dtype=object)}
FIGURES = {
    "km one": lambda **a: survx.km(KM + "1", data()).plot(median=True, **a),
    "km two": lambda **a: survx.km(KM + "arm", data()).plot(mark_times=[2, 5], conf_int=True, **a),
    "km long names": lambda **a: survx.km(KM + "arm", data(G=3, names=LONG)).plot(median=True, title="A title", caption="A note", **a),
    "km eight": lambda **a: survx.km(KM + "arm", data(800, 8)).plot(percent=True, grid=True, mark_times=[3, 6], **a),
    "km without events": lambda **a: survx.km(KM + "arm", FEW).plot(conf_int=True, **a),
    "km large numbers": lambda **a: survx.km(KM + "arm", data(60000, 2)).plot(figsize=(3.35, 3.4), **a),
    "km band": lambda **a: survx.km(KM + "arm", data(), band="ep", B=100, rng=1).plot(conf_int=True, **a),
    "aj one": lambda **a: survx.aj(AJ + "1", data()).plot(**a),
    "aj band": lambda **a: survx.aj(AJ + "arm", data(), band="ep", B=100, rng=1).plot(mark_times=[4], cause_names=["Relapse", "Death without relapse"], **a),
    "aj overlay": lambda **a: survx.aj(AJ + "arm", data()).plot(layout="overlay", conf_int=False, **a),
    "aj overlay one": lambda **a: survx.aj(AJ + "1", data()).plot(layout="overlay", cause_names={2: "Death"}, **a),
    "aj stacked": lambda **a: survx.aj(AJ + "arm", data(G=3, names=LONG)).plot(layout="stacked", **a),
    "aj entry": lambda **a: survx.aj("Event(time, status, entry) ~ arm", data()).plot(cause=1, reference=True, percent=True, **a),
    "aj without events": lambda **a: survx.aj(AJ + "arm", FEW).plot(**a),
}


@pytest.mark.parametrize("name", FIGURES)
def test_figures_have_no_fault(name):
    check(FIGURES[name])


@pytest.mark.parametrize("name", ["km long names", "aj band"])
def test_figures_in_one_column(name):
    check(FIGURES[name], figsize=(3.35, 4.4), style={"font.size": 7})


def text_of(p):
    return [t.get_text() for t in p.ax.texts]


def test_curves_end_at_the_last_observed_time_with_a_mark_at_every_censored_time():
    d = data()
    p = survx.km(KM + "arm", d).plot()
    for g in "AB":
        t, e = d["time"][d["arm"] == g], d["one"][d["arm"] == g]
        assert p.lines[g][0].get_xdata()[-1] == t.max()
        marks = [m for m in p.ax.lines if m.get_marker() == "+" and m.get_color() == p.lines[g][0].get_color()]
        np.testing.assert_array_equal(marks[0].get_xdata(), np.unique(t[e == 0]))
    p = survx.km(KM + "arm", FEW).plot()                     # a group without an event is a line at 1
    assert p.lines["x"][0].get_xdata().tolist() == [0, 6] and p.lines["x"][0].get_ydata().tolist() == [1, 1]


@pytest.mark.parametrize("late", [False, True])
def test_numbers_at_risk_of_the_figure(late):
    d = data()
    p = survx.aj(("Event(time, status, entry)" if late else "Event(time, status)") + " ~ arm", d).plot(cause=1, xticks=[0, 3, 6])
    e = d["entry"] if late else np.zeros(200)
    want = [str(int(((d["time"] >= u) & ((e < u) | (e == 0) & (u == 0)) & (d["arm"] == g)).sum())) for g in "AB" for u in (0, 3, 6)]
    assert text_of(p) == ["Number at risk", *want, "A", "B"]


def test_layers_of_the_figures():
    f = survx.km(KM + "arm", data())
    full = f.plot(conf_int=True, median=True, mark_times=[3])
    assert len(full.bands) == 2 and len(full.lines) == 2
    assert not f.plot().bands and not f.plot(risk_table=False).ax.texts and f.plot(legend=False).legend is None
    assert not [m for m in f.plot(censor_marks=False).ax.lines if m.get_marker() == "+"]
    assert text_of(f.plot(risk_table=False, mark_times=[3])) == [f"{v:.3f}" for v in f.predict(times=[3])["surv"]]
    p = f.plot(labels={"A": "Control"}, col=["red", "blue"], lty="-")
    assert list(p.lines) == ["Control", "B"] and p.lines["B"][0].get_color() == "blue"
    a = survx.aj(AJ + "arm", data(), band="hw", B=100, rng=2, level=0.9)
    assert "90% pointwise" in a.plot().texts["subtitle"].get_text() and "simultaneous" in a.plot().texts["subtitle"].get_text()
    assert "simultaneous" not in a.plot(band=False).texts["subtitle"].get_text() and not a.plot(band=False, conf_int=False).bands
    assert [t.get_text() for t in a.plot(layout="stacked").legend.get_texts()] == ["Cause 1", "Cause 2", "No event yet"]
    np.testing.assert_allclose(a.plot(level=0.8, times=[2, 4]).plot_data()["cif"], np.concatenate([a.curves[g][f"cif.{k}"][np.searchsorted(a.curves[g]["time"], [2, 4], side="right") - 1]
                                                                                                    for g in "AB" for k in (1, 2)]))


def test_simultaneous_band_in_the_figure_of_km():
    f = survx.km(KM + "arm", data(), band="hw", B=100, rng=2)
    p = f.plot()
    assert "95% simultaneous band (Hall-Wellner)" in p.texts["subtitle"].get_text().replace("\n", " ") and [len(p.bands[g]) for g in "AB"] == [2, 2]
    cv, low = f.curves["A"], p.bands["A"][0]
    at = np.searchsorted(low.get_xdata(), cv["time"])
    np.testing.assert_array_equal(low.get_ydata()[at], cv["band.lower"])
    assert not f.plot(band=False).bands and "simultaneous" not in f.plot(band=False).texts["subtitle"].get_text()


def test_axes_of_the_user():
    fig, ax = plt.subplots(1, 2, figsize=(10, 5), layout="constrained")
    p, q = survx.km(KM + "arm", data()).plot(ax=ax[0]), survx.km(KM + "1", data()).plot(ax=ax[1], mark_times=[4])
    assert p.fig is fig and problems(p) == [] and problems(q) == []


@pytest.mark.parametrize("fn, args, message", [
    ("km", dict(labels=["a"]), "labels must have 2 elements"), ("km", dict(labels={"Z": "a"}), "labels names 'Z', which is no group"),
    ("km", dict(labels=["a", "a"]), "differ from each other"), ("km", dict(mark_times=[-1]), "mark_times must be None or finite"), ("km", dict(mark_times="a"), "mark_times"),
    ("km", dict(cause=2), "cause"), ("km", dict(conf_int="yes"), "conf_int must be"), ("km", dict(risk_table=1), "risk_table must be True or False"),
    ("aj", dict(cause=3), "cause must be a whole number from 1 to 2"), ("aj", dict(cause=0), "cause"), ("aj", dict(layout="grid"), "layout must be one of"),
    ("aj", dict(level=2), "level must be"), ("aj", dict(cause_names=["a"]), "cause_names must be"), ("aj", dict(cause_names={5: "a"}), "cause_names must be"),
    ("aj", dict(times=[-1]), "times")])
def test_messages_of_the_figures(fn, args, message):
    f = survx.km(KM + "arm", data()) if fn == "km" else survx.aj(AJ + "arm", data())
    with pytest.raises(survx.SurvXError, match=message):
        f.plot(**args)
    assert not plt.get_fignums()
