"""assess() against R (golden/p4_assess.json, written by tools/export_golden_p4_assess.R): every measure, kind of source, weighting, landmark and validation
by refitting, with the blocks, prints, references, warnings and refused calls."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column, lines
from test_golden_p3_tests import told

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P4_ASSESS", Path(__file__).parent / "golden" / "p4_assess.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
FN, RTOL = "assess", 1e-7
# numbers behind an iterative fit that both languages make again, or a p-value in the far tail
LOOSE = {"brier_diff_p": 1e-6, "auc_diff_p": 1e-6, "diff_p": 1e-6, "p": 1e-6, "p_holm": 1e-6}
WORDS = (('as.data.frame(x, what = "validation_threshold")', 'x.to_frame(what="validation_threshold")'), ('as.data.frame(x, what = "differences")', 'x.to_frame(what="differences")'),
         ('See plot(), as.data.frame(x, what = "decision")', 'See x.plot(what="decision"), x.to_frame(what="decision")'), ('plot(fit, what = "roc")', 'x.plot(what="roc")'),
         ("risk_input(matrix, times = )", "risk_input(matrix, times=...)"), ("cutoffs = c(0.1, 0.2)", "cutoffs = [0.1, 0.2]"))


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def source(s):
    s = {k: value(v) for k, v in s.items()}
    if "prob" in s:                                           # probabilities of a binary outcome
        return DATA["M"][s["prob"]]
    if "risk" in s:
        names = np.atleast_1d(s.pop("risk"))
        return survx.risk_input(np.column_stack([DATA["M"][k] for k in names])[:s.pop("rows", None)], **s)
    return getattr(survx, s.pop("fn"))(s.pop("formula"), DATA["M"], **s)


def make(a):
    a = dict(a)
    x = a.pop("x")
    score = a.pop("score", None)
    a = {k: value(v) for k, v in a.items()}
    if "seed" in a:
        a["rng"] = a.pop("seed")
    if "data" in a:
        a["data"] = DATA[a["data"]]
    if score is not None:
        a["score"] = {k: DATA["M"][one(v)] for k, v in score.items()} if isinstance(score, dict) else DATA["M"][one(score)]
    return survx.assess(source(x) if {"fn", "risk", "prob"} & set(x) else {k: source(v) for k, v in x.items()}, **a)


def reworded(s):
    for a, b in WORDS:
        s = s.replace(a, b)
    return s


def same_text(got, want):
    assert lines(got.splitlines()) == [reworded(s) for s in lines(want)]


@pytest.mark.parametrize("case", of("assess"))
def test_assess_equals_r(case):
    r = case["result"]
    f = told(lambda: make(case["args"]), r["warnings"])
    assert isinstance(f, survx.RiskAssessment)
    as_list = lambda v: v if isinstance(v, list) else [v]
    assert f.measures == as_list(r["measures"]) and f.labels == as_list(r["labels"]) and [f.n, f.groups] == [one(r["n"]), one(r["groups"])]
    assert ([] if f.by is None else [f.by]) == (as_list(r["by"]) if r["by"] else [])
    close(FN, case, "times", f.times, r["times"])
    close(FN, case, "events", f.events, r["events"])
    for what, want in r["blocks"].items():
        if want is None:
            with pytest.raises(survx.SurvXError):
                f.to_frame(what)
            continue
        got = f._block(what)
        assert got.names == list(want), what
        for k in got.names:
            if got[k].dtype.kind in "OU":
                assert got[k].tolist() == [None if v == "NA" else v for v in as_list(want[k])], f"{what} {k}"
            else:
                close(FN, case, f"{what} {k}", got[k], want[k], LOOSE.get(k, RTOL))
    assert list(f.to_frame().columns) == as_list(r["first"])
    if r["smooth"] is not None:
        for v, w in zip(f.calibration.values(), r["smooth"]):
            for cc, k in zip(v, w):
                assert (cc.attrs["smooth"] is None, cc.attrs["band"] is None) == (k["smooth"] is None, k["band"] is None)
                if k["smooth"] is not None:
                    close(FN, case, "smooth curve", cc.attrs["smooth"]["observed"].sum(), k["smooth"], RTOL)
                if k["band"] is not None:
                    close(FN, case, "band", [cc.attrs["band"][c].sum() for c in ("lower", "upper")], k["band"], 1e-6)
    if f.outcome is not None:
        assert f.censoring is None
    elif f.censoring["check"] is None or f.censoring["check"]["tested"] in (True, False):
        close(FN, case, "largest censoring weight", f.censoring["max_weight"], r["max_weight"], RTOL)
    same_text(repr(f), r["print"])
    same_text(repr(f.summary()), r["summary"])
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in r["references"] if s)


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    with pytest.raises(survx.SurvXError) as e, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        make(case["args"])
    if one(case["result"]["exact"]):
        assert str(e.value) == reworded(one(case["result"]["message"]))
