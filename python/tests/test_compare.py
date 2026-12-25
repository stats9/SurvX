"""compare_models(), sx_model(), model_scan() and report() against independent code, their use with every model, with models of other packages and with the other
functions, and their figures."""
import pickle
import warnings

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import survx
from plot_checks import check
from reference import auc_ref, brier_ref

matplotlib.use("agg")
TWO, ONE = "Event(time, status) ~ x + z", "Event(time, event) ~ x + z"
M = survx.sx_model


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


@pytest.fixture(scope="module")
def d():
    g, n = np.random.default_rng(12), 260
    x, z = g.normal(size=n), g.uniform(-1, 1, n)
    a, b, c = g.exponential(1 / (0.3 * np.exp(0.8 * x))), g.exponential(1 / (0.15 * np.exp(0.5 * z))), g.uniform(0.2, 7, n)
    time = np.minimum(np.minimum(a, b), c)
    status = np.where(time == c, 0, np.where(a < b, 1, 2))
    return pd.DataFrame({"time": time, "status": status, "event": (status == 1).astype(int), "x": x, "z": z, "hosp": np.arange(n) % 26, "o": 0.2 * z})


@pytest.fixture(scope="module")
def two(d):
    return survx.compare_models(TWO, d, times=[1, 3], folds=3, rng=5, models=[M("fg"), M("csc")])


@pytest.fixture(scope="module")
def scan(d):
    return survx.model_scan(TWO, d, folds=3, rng=5, depth="quick", goal="effect")


def folds(d, k, seed):
    """The folds that the package makes, from the core alone: the test below checks that they are balanced and that every subject is left out once."""
    from survx._crossfit import folds_of
    return folds_of(d.status.to_numpy(dtype=np.int32), None, k, seed)


def test_folds_are_balanced(d):
    f = folds(d, 3, 5)
    for s in range(3):
        n = np.bincount(f[d.status == s], minlength=4)[1:]
        assert n.max() - n.min() <= 1
    g = d.hosp.to_numpy(dtype=np.int32)
    from survx._crossfit import folds_of
    k = folds_of(d.status.to_numpy(dtype=np.int32), g, 4, 1)
    assert all(len(set(k[g == c])) == 1 for c in range(26))


def test_cross_validated_measures_equal_refits_by_hand(d, two):
    f, t = folds(d, 3, 5), 3.0
    for name, fit in (("Fine-Gray", lambda e: survx.fg(TWO, e).predict(d, times=t)), ("cause-specific Cox", lambda e: survx.csc(TWO, e).predict(d, times=t, cause=1))):
        out = np.empty(len(d))
        for k in (1, 2, 3):
            out[f == k] = np.asarray(fit(d[f != k]))[f == k, 0]
        row = (two.table["model"] == name) & (two.table["time"] == t)
        assert two.table["brier_cv"][row][0] == pytest.approx(np.ravel(brier_ref(d.time.values, d.status.values, 1, out, t))[0], abs=1e-12)
        assert two.table["auc_cv"][row][0] == pytest.approx(np.ravel(auc_ref(d.time.values, d.status.values, 1, out, t))[0], abs=1e-12)


def test_equal_models_are_the_same_and_have_no_p_value(d):
    f = survx.compare_models(ONE, d, times=[1, 3], folds=3, rng=1, models={"Cox": M("cox"), "FG": M("fg"), "again": lambda formula, data: survx.cox(formula, data)})
    t, D = f.table, f.to_frame("differences")
    for k in ("brier_diff", "brier_diff_cv", "auc_diff", "auc_diff_cv"):
        assert (t[k] == 0).all()
    assert np.isnan(t["brier_diff_p_cv"]).all() and set(t["reference"]) == {"Cox"} and D["p"].isna().all() and (D["difference"] == 0).all()
    assert repr(f).count("the same") == 6 and "p 0" not in repr(f)


class Toy:
    """A model of the user: a constant risk."""
    def __init__(self, share):
        self.share = share

    def predict(self, newdata, times, cause):
        return np.tile(self.share * np.asarray(times) / (1 + np.asarray(times)), (len(newdata), 1))


def test_models_of_the_user(d, two):
    f = survx.compare_models(TWO, d, times=[1, 3], folds=3, rng=5, models={"Fine-Gray": M("fg"), "mine": lambda formula, data: survx.fg(formula, data), "toy": lambda formula, data: Toy(0.4)})
    t = f.table
    for k in ("brier", "brier_cv", "auc_cv", "ici_cv"):
        assert np.array_equal(t[k][t["model"] == "mine"], t[k][t["model"] == "Fine-Gray"]) and np.array_equal(t[k][:2], two.table[k][:2])
    assert t["auc"][t["model"] == "toy"] == pytest.approx([0.5, 0.5])
    lm = survx.compare_models(ONE, d, times=[1], folds=2, rng=5, landmark=1, models={"toy": lambda formula, data: Toy(0.4), "Cox": M("cox")})
    assert np.isfinite(lm.table["brier_cv"]).all()
    for bad, text in ((lambda formula, data: {"a": 1}, "did not return a fitted model"), (lambda formula, data: Toy(9.0), "not probabilities"), (lambda formula, data: object(), "no method predict"),
                      (lambda formula, data: None, "returned nothing"), (lambda formula, data: 1 / 0, "division by zero")):
        with pytest.warns(UserWarning, match=text):
            r = survx.compare_models(TWO, d, times=1, folds=2, rng=1, models={"bad": bad, "good": M("fg")})
        assert np.isnan(r.table["brier"][0]) and np.isfinite(r.table["brier"][1]) and r.fit["converged"].tolist() == [None, True]


def test_a_failed_fold_is_counted(d):
    calls = []

    def sometimes(formula, data):
        calls.append(len(data))
        if len(calls) == 3:
            raise ValueError("no fit")
        return survx.fg(formula, data)
    f = survx.compare_models(TWO, d, times=1, folds=3, rng=1, models={"a": sometimes, "b": M("fg")})
    assert f.fit["folds_failed"].tolist() == [1, 0] and np.isnan(f.table["brier_cv"][0]) and np.isfinite(f.table["brier"][0]) and "failed in 1 fold(s)" in repr(f)


def test_models_of_other_packages(d):
    sk = pytest.importorskip("sksurv.linear_model")

    class Wrapped:
        def __init__(self, data):
            self.fit = sk.CoxPHSurvivalAnalysis(ties="breslow").fit(data[["x", "z"]].to_numpy(), np.array(list(zip(data.event == 1, data.time)), dtype=[("e", bool), ("t", float)]))

        def predict(self, newdata, times, cause):
            return 1 - np.array([s(times) for s in self.fit.predict_survival_function(newdata[["x", "z"]].to_numpy())])
    f = survx.compare_models(ONE, d, times=[1, 3], folds=2, rng=1, models={"Cox": M("cox"), "sksurv": lambda formula, data: Wrapped(data)})
    b = f.table["brier_cv"].reshape(2, 2)
    assert b[0] == pytest.approx(b[1], abs=2e-3)


def test_a_dot_and_missing_values(d):
    e = d[["time", "status", "x", "z"]].copy()
    e.loc[3, "x"] = np.nan
    a = survx.compare_models("Event(time, status) ~ .", e, times=1, folds=2, rng=1, models=[M("fg")])
    b = survx.compare_models(TWO, e.dropna(), times=1, folds=2, rng=1, models=[M("fg")])
    assert np.array_equal(a.table["brier_cv"], b.table["brier_cv"])
    columns = survx.compare_models(TWO, {k: v.to_numpy() for k, v in e.dropna().items()}, times=1, folds=2, rng=1, models=[M("fg")])
    assert np.array_equal(columns.table["brier_cv"], b.table["brier_cv"])


def test_no_rng_only_without_folds(d):
    assert survx.compare_models(TWO, d, times=1, folds=0, models=[M("fg")]).table["brier_cv"].size == 1
    with pytest.raises(survx.SurvXError, match="rng is required"):
        survx.compare_models(TWO, d, times=1, models=[M("fg")])


def test_sx_model():
    m = M("directcif", link="PO", estimation="weighted")
    assert repr(m) == "Model for compare_models(): direct gompertz PO, weighted\n  directcif(formula, data, link='PO', estimation='weighted')"
    assert pickle.loads(pickle.dumps(m)).args == m.args and M("fg", name="A").name == "A"
    for a, k, text in (("rforest", {"trees": 3}, "no argument trees"), ("glm", {}, "must be one of"), ("fg", {"link": 1}, "no argument link"), ("fg", {"weights": 1}, "cannot follow"),
                       ("fg", {"cause": 1}, "given to compare_models"), ("parsurv", {"baseline": 3}, "wrong type")):
        with pytest.raises(survx.SurvXError, match=text):
            M(a, **k)


def test_scan_ranks_by_the_folds(d, scan):
    """The integrated Brier score of a fold and the one-standard-error rule, by hand."""
    t, grid, f = scan.table, scan.grid, folds(d, 3, 5)
    loss = {}
    for name, fit in (("Fine-Gray", lambda e, u: survx.fg(TWO, e).predict(u, times=grid)), ("cause-specific Cox", lambda e, u: survx.csc(TWO, e).predict(u, times=grid, cause=1)),
                      ("cause-specific Weibull", lambda e, u: survx.csc(TWO, e, baseline="weibull").predict(u, times=grid, cause=1))):
        out = np.empty((len(d), len(grid)))
        for k in (1, 2, 3):
            out[f == k] = np.asarray(fit(d[f != k], d[f == k]))

        def ibs(rows):
            y = np.r_[0, [np.ravel(brier_ref(d.time.values[rows], d.status.values[rows], 1, out[rows, j], v))[0] for j, v in enumerate(grid)]]
            return np.sum(np.diff(np.r_[0, grid]) * (y[1:] + y[:-1]) / 2) / grid[-1]
        assert t["ibs_cv"][t["model"] == name][0] == pytest.approx(ibs(np.arange(len(d))), abs=1e-12)
        loss[name] = np.array([ibs(np.flatnonzero(f == k)) for k in (1, 2, 3)])
    best = t["model"][0]
    if best in loss:
        for name in loss:
            if name != best:
                assert t["se_diff"][t["model"] == name][0] == pytest.approx(np.std(loss[name] - loss[best], ddof=1) / np.sqrt(3), rel=1e-9)
    assert (np.diff(t["ibs_cv"]) >= 0).all() and t["rank"][0] == 1 and (t["equivalent"] == (t["rank"] == 1)).all()
    assert (np.asarray(t["diff_best"]) <= np.nan_to_num(t["se_diff"]))[t["rank"] == 1].all()


def test_scan_measures_equal_compare_models(d, scan):
    c = survx.compare_models(TWO, d, times=scan.times, folds=3, rng=5, models=[M("fg"), M("csc")]).table
    p = scan.per_time
    for name in ("Fine-Gray", "cause-specific Cox"):
        for a, b in (("brier_cv", "brier_cv"), ("auc_cv", "auc_cv"), ("calib_cv", "calib_error_cv"), ("brier_se_cv", "brier_se_cv")):
            assert np.array_equal(p[a][p["model"] == name], c[b][c["model"] == name])


def test_scan_keeps_an_offset_when_clusters_are_ignored(d):
    s = survx.model_scan("Event(time, event) ~ x + offset(o) + frailty(hosp)", d, folds=2, rng=1, depth="quick")
    assert s.fits["Cox, clusters ignored"].coefficients.values == pytest.approx(survx.cox("Event(time, event) ~ x + offset(o)", d).coefficients.values)
    assert s.cluster_var == "hosp" and "folds of whole clusters" in repr(s)


def test_results_with_the_other_functions(d, two, scan):
    for x in (two, scan):
        assert len(survx.sx_references(x)) and survx.methods_used(x).recorded
        pickle.loads(pickle.dumps(x.to_frame()))
        for f in (x.coef, x.predict, x.logLik):
            with pytest.raises(survx.UndefinedMethodError, match="not defined"):
                f()
        with pytest.raises(survx.SurvXError):
            survx.assess({"a": x}, d, times=1)
    assert isinstance(survx.assess({"a": scan.fits["Fine-Gray"]}, data=d, times=1), survx.RiskAssessment)
    with pytest.raises(survx.SurvXError, match="models must be"):
        survx.compare_models(TWO, d, times=1, models=scan, rng=1)


def test_report(tmp_path, d, two, scan):
    f = tmp_path / "scan.html"
    s = survx.model_scan(TWO, d, folds=2, rng=1, depth="quick", families="fg", models={"a <b> & c": M("csc")}, measures=["auc", "threshold"], cutoffs=0.3)
    for x, figures in ((scan, 4), (s, 4)):
        assert survx.report(x, f, width=5, height=4) == str(f)
        page = f.read_text(encoding="utf-8")
        assert page.count("data:image/png;base64,") == figures and page.count("<table>") >= 2 and "Hastie" in page and page.rstrip().endswith("</html>")
    assert "a &lt;b&gt; &amp; c" in page and "a <b>" not in page and "index of prediction accuracy" not in page
    for args, text in (((scan, tmp_path / "no" / "x.html"), "does not exist"), ((scan, tmp_path), "is a folder"), ((scan, 3), "name of one file"), (({}, f), "takes the result of assess")):
        with pytest.raises(survx.SurvXError, match=text):
            survx.report(*args)


def test_report_of_the_comparison(tmp_path, d, two):
    f = tmp_path / "c.html"
    survx.report(two, f)
    page = f.read_text(encoding="utf-8")
    assert "not drawn" not in page and "data:image/png;base64," in page and page.rstrip().endswith("</html>")
    for part in ("Summary", "Figures", "Tables", "Methods", "Settings", "Code", "References"):
        assert page.count(f"<h2>{part}</h2>") == 1
    x = survx.compare_models(ONE, d, times=1, models=[M("cox", name="a <b>"), M("parsurv", scale="AFT")], folds=0, measures="threshold", cutoffs=0.3)
    assert "sx_model('cox', name='a <b>')" in x.model_call and "sx_model('parsurv', scale='AFT')" in x.model_call and "folds=0" in x.model_call and "cutoffs=0.3" in x.model_call
    survx.report(x, f)
    page = f.read_text(encoding="utf-8")
    assert "no figure is drawn" in page and "a &lt;b&gt;" in page and "<b>" not in page and "Every model was fitted once" in page
    for args, text in (((x, tmp_path / "no" / "x.html"), "does not exist"), ((x, f, 0), "positive"), ((x, f, 5, -1), "positive")):
        with pytest.raises(survx.SurvXError, match=text):
            survx.report(*args)


@pytest.mark.parametrize("measure", ["ipa", "brier", "auc", "calib_error", "ici", "oe", "ibs"])
def test_figure_of_the_comparison(two, measure):
    check(two.plot, measure=measure)
    p = two.plot(measure, title="T", caption=None, interval=False, reference=False, highlight=False)
    assert p.texts["title"].get_text() == "T" and "caption" not in p.texts and not p.bands


def test_figure_shows_the_table(d, two):
    p = two.plot("auc", times=3).plot_data()
    t = two.table
    row = (t["model"] == p["model"][0]) & (t["time"] == 3)
    assert p["value"][0] == t["auc_cv"][row][0] and p["lower"][0] == t["auc_lower_cv"][row][0] and p["best"].sum() == 1
    names = {k * r: M("fg", name=k * r) for k, r in (("a", 1), ("long name of a model ", 6))}
    check(survx.compare_models(TWO, d, times=[1, 2, 3, 4], folds=0, models=names).plot, measure="brier")
    with pytest.raises(survx.SurvXError, match="not among the times"):
        two.plot(times=2)
    with pytest.raises(survx.SurvXError, match="no measure that is drawn"):
        survx.compare_models(TWO, d, times=1, folds=0, models=[M("fg")], measures="threshold", cutoffs=0.2).plot()


@pytest.mark.parametrize("which", ["ranking", "fit", "brier", "calibration"])
def test_figures_of_the_scan(scan, which):
    check(scan.plot, which=which)
    check(scan.plot, which=which, top=8, figsize=(3.4, 4.5))
    assert "caption" not in scan.plot(which, caption=None, legend=False, reference=False, interval=False).texts


def test_scan_of_one_event_and_one_model(d):
    s = survx.model_scan(ONE, d, folds=2, rng=1, families="cox", depth="quick")
    assert "the only model with a cross-validated score" in repr(s)
    for which in ("ranking", "fit", "brier", "calibration"):
        check(s.plot, which=which)


def test_verbose_names_the_models(d, capsys):
    survx.model_scan(ONE, d, folds=2, rng=1, families="cox", verbose=True)
    assert capsys.readouterr().out == "model_scan: Cox\n"


def test_warnings_of_the_folds_are_silent(d):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        survx.model_scan(TWO, d, folds=2, rng=1)
