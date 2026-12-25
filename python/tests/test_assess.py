"""assess() and landmark() against independent numpy code, their use with every model and with objects of other packages, and their figures."""
import os
import tempfile
import warnings

import matplotlib
import numpy as np
import pandas as pd
import pytest

import survx
from plot_checks import problems
from reference import aj_cif, auc_ref, brier_ref, calibration_ref, cox_loglik, num_grad

matplotlib.use("agg")
TWO, ONE = "Event(time, status) ~ x + z", "Event(time, event) ~ x + z"


@pytest.fixture(scope="module")
def d():
    g, n = np.random.default_rng(11), 260
    x, z = g.normal(size=n), g.uniform(-1, 1, n)
    a, b, c = g.exponential(1 / (0.3 * np.exp(0.8 * x))), g.exponential(1 / (0.15 * np.exp(0.5 * z))), g.uniform(0.2, 7, n)
    time = np.minimum(np.minimum(a, b), c)
    status = np.where(time == c, 0, np.where(a < b, 1, 2))
    return pd.DataFrame({"time": time, "status": status, "event": (status == 1).astype(int), "x": x, "z": z, "arm": np.where(np.arange(n) % 2, "b", "a"), "hosp": np.arange(n) % 26,
                         "w": np.arange(n) % 3 + 1})


@pytest.fixture(scope="module")
def two(d):
    return {"FG": survx.fg(TWO, d), "CSC": survx.csc("Event(time, status) ~ x", d)}


def test_measures_equal_independent_code(d, two):
    times = [1.0, 2.5, 4.0]
    a = survx.assess(two, times=times, data=d, measures=["brier", "ibs", "auc", "calibration"], groups=5)
    row = 0
    for name, fit in two.items():
        risk = np.asarray(fit.predict(d, times=times, **({"cause": 1} if name == "CSC" else {})))
        b = []
        for j, t in enumerate(times):
            b.append(np.ravel(brier_ref(d.time.values, d.status.values, 1, risk[:, j], t))[0])
            assert a.table["source"][row] == name and a.table["time"][row] == t
            assert a.table["brier"][row] == pytest.approx(b[-1], abs=1e-12)
            assert a.table["auc"][row] == pytest.approx(np.ravel(auc_ref(d.time.values, d.status.values, 1, risk[:, j], t))[0], abs=1e-12)
            row += 1
        whole = sum((times[k + 1] - times[k]) * (b[k] + b[k + 1]) / 2 for k in range(2)) / (times[2] - times[0])
        assert a.integrated["ibs"][list(two).index(name)] == pytest.approx(whole, abs=1e-12)


def test_values_at_a_cutoff_are_weighted_counts(d, two):
    t, cut = 2.0, 0.35
    r = survx.assess(two["FG"], times=t, data=d, measures="threshold", cutoffs=cut, B=20, rng=1).threshold
    risk, T, S = np.asarray(two["FG"].predict(d, times=t))[:, 0], d.time.values, d.status.values
    G = lambda u: np.prod([1 - np.sum((T == s) & (S == 0)) / np.sum(T >= s) for s in np.unique(T[(S == 0) & (T <= u)])])
    before = lambda u: np.prod([1 - np.sum((T == s) & (S == 0)) / np.sum(T >= s) for s in np.unique(T[(S == 0) & (T < u)])])
    w = np.array([1 / before(u) if u <= t and s > 0 else 1 / G(t) if u > t else 0 for u, s in zip(T, S)])
    case, up = (T <= t) & (S == 1), risk >= cut
    control = (T > t) | (S == 2)
    want = {"sens": w[case & up].sum() / w[case].sum(), "spec": w[control & ~up].sum() / w[control].sum(), "ppv": w[case & up].sum() / w[(case | control) & up].sum(),
            "npv": w[control & ~up].sum() / w[(case | control) & ~up].sum()}
    names = {"sens": "sensitivity", "spec": "specificity"}
    for k, v in want.items():
        assert r[names.get(k, k)][0] == pytest.approx(v, abs=1e-10), k


def test_weights_are_repeated_subjects(d):
    fit, long = survx.fg(TWO, d), d.loc[np.repeat(d.index, d.w)].reset_index(drop=True)
    kw = dict(times=[1, 3], measures=["brier", "auc", "ibs", "cindex"])
    a, b = survx.assess(fit, data=d, weights="w", **kw), survx.assess(fit, data=long, **kw)
    for k in ("brier", "auc"):
        np.testing.assert_allclose(a.table[k], b.table[k], atol=1e-11)
    assert a.integrated["ibs"][0] == pytest.approx(b.integrated["ibs"][0], abs=1e-11)


def test_cross_validation_by_hand(d):
    """The pooled risks of the folds give the validated Brier score; leaving the data as they are gives the apparent one."""
    seen = []

    def fit(data):
        seen.append(len(data["time"]))
        return survx.fg(TWO, data)
    a = survx.assess(survx.fg(TWO, d), times=2, data=d, measures="brier", validation="cv", folds=5, fit=fit, rng=3)
    t = a.validation["table"]
    held = [len(d) - k for k in seen if k < len(d)]
    assert sum(held[-5:]) == len(d)
    numbers = [float(np.ravel(t[k])[0]) for k in t.names if "brier" in k]
    assert numbers[0] == pytest.approx(a.table["brier"][0], abs=1e-12) and numbers[1] > numbers[0]


class Curve:
    """As StepFunction of scikit-survival."""

    def __init__(self, x, y):
        self.x, self.y = x, y


class SkSurv:
    """The interface of the models of scikit-survival: a matrix of features, one step function for each subject."""
    feature_names_in_ = np.array(["x", "z"], dtype=object)

    def __init__(self, fit, grid):
        self.fit, self.grid = fit, grid

    def predict_survival_function(self, X, return_array=False):
        assert list(X.columns) == ["x", "z"]
        return np.array([Curve(self.grid, v) for v in np.asarray(self.fit.predict(X, times=self.grid, type="survival"))])


class Lifelines(SkSurv):
    """The interface of lifelines: a data frame with one row for each time."""

    def predict_survival_function(self, X, times=None):
        return pd.DataFrame(np.asarray(self.fit.predict(X, times=times, type="survival")).T, index=times)


@pytest.mark.parametrize("kind", [SkSurv, Lifelines])
def test_models_of_other_packages(d, kind):
    fit = survx.cox(ONE, d)
    a = survx.assess({"own": fit, "other": kind(fit, np.unique(d.time))}, times=[1, 2], data=d, time="time", status="event", measures=["brier", "auc"])
    np.testing.assert_allclose(a.table["brier"][:2], a.table["brier"][2:], atol=1e-12)
    b = survx.assess(object(), times=[1, 2], data=d, time="time", status="event", measures="brier", predict=lambda o, newdata, times: 1 - np.asarray(fit.predict(newdata, times=times, type="survival")))
    np.testing.assert_allclose(b.table["brier"], a.table["brier"][:2], atol=1e-12)
    with pytest.raises(survx.SurvXError):
        survx.assess(object(), times=1, data=d, time="time", status="event")


MODELS = {"cox": lambda d: survx.cox(ONE, d), "parsurv": lambda d: survx.parsurv(ONE, d), "cure": lambda d: survx.cure(ONE, d, cure="~ z"), "fg": lambda d: survx.fg(TWO, d),
          "csc": lambda d: survx.csc(TWO, d), "csc_par": lambda d: survx.csc(TWO, d, baseline="weibull"), "direct": lambda d: survx.directcif(TWO, d),
          "weighted": lambda d: survx.directcif(TWO, d, estimation="weighted"), "binreg": lambda d: survx.cifreg_binom(TWO, d, time=2), "pseudo": lambda d: survx.pseudo_glm(TWO, d, times=2, link="logit"),
          "path": lambda d: survx.fg_path(TWO, d, nlambda=10, rng=1), "input": lambda d: survx.risk_input(1 / (1 + np.exp(-d.x.values)), 2)}


@pytest.mark.parametrize("name", MODELS)
def test_every_model_is_evaluated_and_drawn(d, name):
    fit = MODELS[name](d)
    one = name in ("cox", "parsurv", "cure")
    a = survx.assess(fit, times=None if name == "input" else 2, data=d, measures=["brier", "auc", "calibration", "roc", "decision"], **({"time": "time", "status": "status"} if name == "input" else {}))
    assert 0 < a.table["brier"][0] < 0.35 and a.n == len(d) and a.events[0] == np.sum((d.event if one else d.status == 1) & (d.time <= 2))
    for what in ("calibration", "brier", "auc", "roc", "risk", "decision"):
        r = a.plot(what=what)
        assert problems(r) == [], what
        matplotlib.pyplot.close(r.fig)


@pytest.mark.parametrize("make", [lambda d: survx.km("Event(time, event) ~ arm", d), lambda d: survx.aj("Event(time, status) ~ arm", d), lambda d: survx.logrank_test(d.time, d.event, d.arm),
                                  lambda d: survx.landmark("Event(time, status) ~ 1", d, landmarks=1), lambda d: survx.hazard_np("Event(time, event) ~ 1", d), lambda d: 5, lambda d: {}])
def test_objects_without_a_risk_for_each_subject_are_refused(d, make):
    with pytest.raises(survx.SurvXError):
        survx.assess(make(d), data=d, times=1)


LONG = "A model with a very long name for the legend of the figure"


@pytest.mark.parametrize("labels", [["A"], ["A", "B"], [LONG + " 1", LONG + " 2"], list("ABCDEF")])
@pytest.mark.parametrize("times", [[2.0], [1.0, 2.0, 3.0, 4.0]])
def test_figures_have_no_fault(d, two, labels, times):
    fits = [*two.values(), survx.csc("Event(time, status) ~ arm", d), survx.fg("Event(time, status) ~ z", d), survx.fg("Event(time, status) ~ x", d), survx.csc(TWO, d)]
    single = len(times) == 1
    a = survx.assess(dict(zip(labels, fits)), times=times, data=d, measures=["brier", "auc", "calibration"] + ["roc", "decision"] * single)
    for what in ["calibration", "brier", "auc", "risk"] + ["roc", "decision"] * single:
        for kw in ({}, {"legend": False, "reference": False, "interval": False, "caption": None, "title": None}, {"title": "Own", "xlab": "x", "ylab": "y", "col": "black", "lwd": 1}):
            r = a.plot(what=what, **kw)
            assert problems(r) == [], (what, kw)
            if "caption" in kw:
                assert r.legend is None and "caption" not in {k for k, t in r.texts.items() if t is not None and t.get_text()}
            matplotlib.pyplot.close(r.fig)
    ax = matplotlib.pyplot.figure().gca()
    assert a.plot(what="brier", ax=ax).ax is ax
    matplotlib.pyplot.close("all")
    with pytest.raises(survx.SurvXError, match="nothing to draw"):
        a.plot(what="calibration", points=False, smooth=False)


def test_the_roc_curve_has_the_area_of_the_auc_also_with_ties(d):
    a = survx.assess(survx.risk_input(np.where(d.arm == "a", 0.3, 0.6), 2), time=d.time, status=d.status, measures=["roc", "auc"])
    line, = a.plot(what="roc").lines.values()
    line = line[0] if isinstance(line, list) else line
    x, y = map(np.asarray, line.get_data())
    o = np.argsort(x, kind="stable")
    assert line.get_drawstyle() == "default" and abs(np.trapezoid(y[o], x[o]) - a.table["auc"][0]) < 1e-12
    matplotlib.pyplot.close("all")


def test_landmark_estimates_are_those_of_the_subjects_at_risk(d):
    f = survx.landmark("Event(time, status) ~ 1", d, landmarks=[0, 1, 2], horizon=2)
    for s in (0.0, 1.0, 2.0):
        k = d.time.values > s if s else np.ones(len(d), bool)
        t, c = d.time.values[k] - s, d.status.values[k]
        p = f.fits[f"{s:g}"].predict(times=[0.5, 1.5])
        for cause in (1, 2):
            np.testing.assert_allclose(p[f"cif.{cause}"], [aj_cif(t, c, cause, 0.5), aj_cif(t, c, cause, 1.5)], atol=1e-12)


def test_the_supermodel_solves_the_score_equation_of_the_stacked_data(d):
    marks, w = [0.0, 1.0, 2.0], 2.0
    f = survx.landmark(TWO, d, landmarks=marks, horizon=w, model="csc", landmark_effect="~ s", ties="breslow")
    X, t, c, e = [], [], [], []
    for s in marks:
        k = d.time.values > s
        x = d.loc[k, ["x", "z"]].values
        X.append(np.column_stack([x, np.full(k.sum(), s), x * s]))
        t.append(np.minimum(d.time.values[k], s + w)); e.append(np.full(k.sum(), s))
        c.append(np.where(d.time.values[k] > s + w, 0, d.status.values[k]))
    X, t, c, e = np.vstack(X), np.concatenate(t), np.concatenate(c), np.concatenate(e)
    names = list(f.coef()[1].names) if 1 in f.coef() else list(next(iter(f.coef().values())).names)
    assert len(names) == 5 and f.n_stacked == len(t)
    order = [names.index(k) for k in names]
    col = {"x": 0, "z": 1, "s": 2}
    place = [col[k] if k in col else 3 + ("z" in k) for k in names]
    for cause, b in enumerate(f.coef().values(), 1):
        g = num_grad(lambda v: cox_loglik(v, X[:, place], t, (c == cause).astype(int), entry=e, ties="breslow"), np.asarray(b)[order])
        assert np.abs(g).max() < 1e-3


def test_landmark_evaluation_uses_the_subjects_at_risk(d):
    fit = survx.csc(TWO, d)
    a = survx.assess(fit, data=d, landmark=1, times=2, measures=["brier", "auc"])
    k = d.time.values > 1
    F = [np.asarray(fit.predict(d[k], times=[1.0, 3.0], cause=j)) for j in (1, 2)]
    risk = (F[0][:, 1] - F[0][:, 0]) / (1 - F[0][:, 0] - F[1][:, 0])
    assert a.table["brier"][0] == pytest.approx(np.ravel(brier_ref(d.time.values[k] - 1, d.status.values[k], 1, risk, 2.0))[0], abs=1e-10)


def test_supermodels_draw_no_curve_and_say_so(d):
    f = survx.landmark(TWO, d, landmarks=[0, 1], horizon=2, model="fg")
    for call in (f.plot, lambda: survx.cif_plot(f, times=[1, 2]), lambda: survx.ph_test(f), lambda: survx.cif_coherent(f, f, newdata=d[:2], times=1)):
        with pytest.raises(survx.SurvXError):
            call()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert survx.assess(f, data=d, time="time", status="status", landmark=1, measures="brier").table["time"][0] == 2


@pytest.mark.parametrize("kind", ["dict", "polars"])
def test_other_containers(d, kind):
    data = {k: d[k].tolist() for k in d} if kind == "dict" else pytest.importorskip("polars").DataFrame({k: d[k].tolist() for k in d})
    a, b = survx.assess(survx.fg(TWO, data), times=2, data=data, censoring="~ strata(arm)", cluster="hosp"), survx.assess(survx.fg(TWO, d), times=2, data=d, censoring="~ strata(arm)", cluster="hosp")
    np.testing.assert_allclose(a.table["brier_se"], b.table["brier_se"], rtol=1e-12)
    m = survx.landmark(TWO, data, landmarks=[0, 1], horizon=2, model="binom")
    np.testing.assert_allclose(np.asarray(m.coef()), np.asarray(survx.landmark(TWO, d, landmarks=[0, 1], horizon=2, model="binom").coef()), rtol=1e-12)


def test_report(tmp_path, d, two):
    f = tmp_path / "a.html"

    def page(x, figures, **size):
        survx.report(x, f, **size)
        p = f.read_text(encoding="utf-8")
        assert p.count("data:image/png;base64,") == figures and "Figure not drawn" not in p and p.rstrip().endswith("</html>")
        assert all(p.count(f"<h2>{k}</h2>") == 1 for k in ("Summary", "Figures", "Methods", "Settings", "Code", "References"))
        return p
    a = survx.assess({"A": two["FG"], "a <b> & c": two["CSC"]}, times=[1, 2], measures=["brier", "auc", "calibration", "cindex"], tau=3)
    p = page(a, 5)
    assert "a &lt;b&gt; &amp; c" in p and "<b>" not in p and f"<td>{a.table['brier'][0]:.4f}</td>" in p and "Harrell et al. (1982)" in p and "method of Holm" in p
    assert a.model_call == "assess({'A': <FineGrayFit>, 'a <b> & c': <CSCFit>}, times=[1, 2], measures=['brier', 'auc', 'calibration', 'cindex'], tau=3)"
    page(survx.assess(two["CSC"], times=2), 6)
    page(survx.assess(two["FG"], times=2, measures="cindex"), 1, width=5, height=4)
    q = 1 / (1 + np.exp(-d.x.to_numpy()))
    p = page(survx.assess(q, outcome=d.event.to_numpy()), 6)
    assert "DeLong et al. (1988)" in p and "Kaplan-Meier" not in p
    for args, text in (((a, tmp_path), "is a folder"), ((a, f, 0), "positive"), ((a, f, np.nan), "positive")):
        with pytest.raises(survx.SurvXError, match=text):
            survx.report(*args)


def test_report_without_a_file_name(tmp_path, monkeypatch, capsys, two):
    monkeypatch.chdir(tmp_path)
    a = survx.assess(two["FG"], times=2, measures="brier")
    name = survx.report(a)
    folder = os.path.realpath(tempfile.gettempdir())
    assert os.path.realpath(name).startswith(folder) and os.path.getsize(name) > 1000 and "temporary" in capsys.readouterr().out
    assert survx.report(a) != name and not list(tmp_path.iterdir())
    survx.report(a, "kept.html")
    assert [f.name for f in tmp_path.iterdir()] == ["kept.html"]
