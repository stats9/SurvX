"""landmark() against R (golden/p4_landmark.json, written by tools/export_golden_p4_landmark.R): the landmark Aalen-Johansen estimate and the three
supermodels with every option, their predictions, generics, prints, warnings and the refused calls."""
import json
import os
import warnings
from pathlib import Path

import matplotlib
import numpy as np
import pytest

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column, lines
from test_golden_p2 import refused, same_cells
from test_golden_p2 import reworded as p2_words
from test_golden_p3_tests import told

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P4_LANDMARK", Path(__file__).parent / "golden" / "p4_landmark.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
FN, RTOL = "landmark", 1e-8


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def arguments(a):
    a = {k: value(v) for k, v in a.items()}
    if "seed" in a:
        a["rng"] = a.pop("seed")
    return a.pop("formula"), DATA[a.pop("data")], a


def make(a):
    formula, data, more = arguments(a)
    return survx.landmark(formula, data, **more)


def reworded(s):
    s = s.replace("Use summary(x, times = ...) or predict(x, times = ...) for", "Use fit.summary(times=...) or fit.predict(times=...) for")
    s = s.replace("predict(fit, newdata, landmark) gives absolute", "fit.predict(newdata, landmark) gives absolute").replace("use predict(fit, newdata, landmark) for", "use predict(newdata, landmark) for")
    return p2_words(s)


def same_text(got, want):
    assert lines(got.splitlines()) == [reworded(s) for s in lines(want)]


def same_table(case, key, got, want, rtol=RTOL):
    assert got.names == list(want)
    for k in got.names:
        if got[k].dtype.kind in "OU":
            assert got[k].tolist() == [v for v in want[k]], k
        else:
            close(FN, case, f"{key} {k}", got[k], want[k], rtol)


def matrix(case, key, got, want, rtol=RTOL):
    assert list(got.columns) == [str(k) for k in (want["columns"] if isinstance(want["columns"], list) else [want["columns"]] if want["columns"] else [])]
    close(FN, case, key, np.asarray(got).reshape(-1), want["values"], rtol)


def same_references(f, r):
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in r["references"] if s)


@pytest.mark.parametrize("case", of("aj"))
def test_the_landmark_estimate_equals_r(case):
    a, r = case["args"], case["result"]
    f = told(lambda: make(a["call"]), r["warnings"])
    at = None if a["at"] is None else value(a["at"])
    assert isinstance(f, survx.LandmarkFit) and list(f.fits) == r["names"] and f.K == one(r["K"])
    close(FN, case, "landmarks", f.landmarks, r["landmarks"])
    same_table(case, "predict", f.predict(times=at), r["predict"])
    frame = f.to_frame()
    same_table(case, "curves", survx.Table({k: frame[k].to_numpy() for k in frame.columns}), r["frame"])
    same_text(repr(f), r["print"])
    same_text(repr(f.summary(times=at)), r["summary"])
    same_references(f, r)


@pytest.mark.parametrize("case", of("super"))
def test_supermodels_equal_r(case):
    a, r = case["args"], case["result"]
    f = told(lambda: make(a["call"]), r["warnings"])
    assert isinstance(f, {"fg": survx.LandmarkSuperFit, "csc": survx.LandmarkSuperCSCFit, "binom": survx.LandmarkSuperBinFit}[one(a["call"]["model"])])
    b, V = f.coef(), f.vcov()
    pairs = [(b, V, r["coef"], r["vcov"])] if not isinstance(b, dict) else [(b[k], V[k], r["coef"][k], r["vcov"][k]) for k in b]
    for bk, Vk, rb, rv in pairs:
        assert bk.names == [*rb["names"]] if isinstance(rb["names"], list) else bk.names == ([rb["names"]] if rb["names"] else [])
        close(FN, case, "coefficients", bk, rb["values"], 1e-7)
        matrix(case, "vcov", Vk, rv, 1e-6)
    e = survx.estimates(f, level=0.9)
    for k, v in r["estimates"].items():
        if e[k].dtype.kind in "OU":
            assert e[k].tolist() == (v if isinstance(v, list) else [v]), k
        else:
            close(FN, case, f"estimates {k}", e[k], v, 1e-5 if k in ("p", "z") else 1e-6)
    assert [f.nobs(), f.n_subjects, f.n_stacked, f.effect_text] == [one(r[k]) for k in ("n", "subjects", "stacked", "effect")]
    assert f.stacked_per_landmark == r["per"] and f.formula() == one(r["formula"])
    same_text(repr(f), r["print"])
    same_text("\n".join(f._report(0.8, False)), r["print80"])
    same_text(repr(f.summary()), r["summary"])
    same_references(f, r)
    used = survx.methods_used(f).table
    mine, theirs = dict(zip(used["setting"], used["object"])), dict(zip(r["settings"], r["used"]))
    for k in ("SurvX version", "R version", "RNGkind", "rng"):
        theirs.pop(k, None)
    theirs = {k: v.replace("SurvX::", "").replace("Event(time, status)~.", "Event(time, status) ~ .") for k, v in theirs.items()}
    assert {k: mine.get(k, "").replace("~ ", "~") for k in theirs} == {k: v.replace("~ ", "~") for k, v in theirs.items()}
    at, s, new = value(a["at"]), value(a["s"]), DATA["G"]
    for k, want in r["predict"].items():
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            if one(a["call"]["model"]) == "binom":
                close(FN, case, f"predict {k}", f.predict(new, s, type=k), want, 1e-7)
            else:
                matrix(case, f"predict {k}", f.predict(new, s, times=at, **({"cause": {"first": 1, "second": 2}[k]} if k != "cif" else {})), want, 1e-7)
        assert {str(w.message) for w in seen} == {one(w) for w in r["predict_warnings"]}


@pytest.mark.parametrize("case", of("update"))
def test_update(case):
    a, r = case["args"], case["result"]
    b = make(a["call"]).update(one(a["new"])).coef()
    for got, want in [(b, r["coef"])] if not isinstance(b, dict) else [(b[k], r["coef"][k]) for k in b]:
        assert got.names == [*want["names"]]
        close(FN, case, "coefficients", got, want["values"], 1e-7)


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    refused(lambda: make(case["args"]), case)


@pytest.mark.parametrize("case", of("generic"))
def test_generics_without_a_meaning(case):
    a = case["args"]
    f, g = make(a["call"]), one(a["generic"])
    more = {k: DATA["G"] if one(v) == "G" else value(v) for k, v in (a["more"] or {}).items()}
    method = getattr(f, g, None) if g in ("coef", "vcov", "logLik", "residuals", "simulate", "predict") else None
    with pytest.raises(survx.SurvXError) as e:
        method(**more) if method is not None else getattr(survx, g)(f, **more)
    want = one(case["result"]["message"])
    assert str(e.value) == want.replace("as.data.frame()", "to_frame()")


def test_figures_one_for_every_landmark():
    f = survx.landmark("Event(time, status) ~ arm", DATA["M"], landmarks=[0.5, 1, 2], horizon=3)
    figures = f.plot(risk_table=False)
    assert list(figures) == ["0.5", "1", "2"] and figures["1"].texts["title"].get_text() == "Landmark 1" and figures["1"].texts["xlab"].get_text() == "Time since landmark"
    one_only = f.plot(which=2, title="Two", cause=1)
    assert isinstance(one_only.fig, matplotlib.figure.Figure) and one_only.texts["title"].get_text() == "Two"
    for wrong in ({"which": 3}, {"which": []}, {"ax": matplotlib.pyplot.figure().gca()}, {"colour": "red"}):
        with pytest.raises(survx.SurvXError):
            f.plot(**wrong)
    matplotlib.pyplot.close("all")
