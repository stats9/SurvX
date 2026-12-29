"""cindex(), decision_curve() and risk_input() against R (golden/p4_measures.json, written by tools/export_golden_p4_measures.R): numeric scores with every
option, every class of model that predicts risks, the prints, the warnings and the refused calls."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, num, one, value
from test_golden_p1 import column, lines
from test_golden_p2 import refused
from test_golden_p3_tests import told

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P4_MEASURES", Path(__file__).parent / "golden" / "p4_measures.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
RTOL = 1e-6                                   # the fits of the two front ends stop within rounding error of each other


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(a):
    a = {k: value(v) for k, v in a.items()}
    data = DATA[a.pop("data")]
    if a.get("tt") == "log":
        a["tt"] = np.log
    if a["model"] == "fg_path":
        a["rng"] = a.pop("seed")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return getattr(survx, a.pop("model"))(a.pop("formula"), data, **a)


def real(v, data):
    """What an argument of the R script stands for: a column, a data set, a fitted model, several of them, or itself."""
    if isinstance(v, dict):
        if "col" in v:
            return DATA[data][one(v["col"])]
        if "set" in v:
            return DATA[one(v["set"])]
        return fitted(v) if "model" in v else {k: real(u, data) for k, u in v.items()}
    return value(v)


def call(case, fn, first):
    a = case["args"]
    data = one(a["data"])
    more = {k: real(v, data) for k, v in (a["more"] or {}).items()}
    if a.get("given"):
        more["data"] = DATA[one(a["given"])]
    x = real(a[first], data)
    return told(lambda: getattr(survx, fn)(x, **more), case["result"]["warnings"])


def rows_equal(fn, case, got, want):
    assert got.names == list(want)
    for k in got.names:
        if got[k].dtype.kind in "OU":
            assert got[k].tolist() == list(want[k]), k
        else:
            close(fn, case, k, got[k], want[k], RTOL)


@pytest.mark.parametrize("case", of("cindex"))
def test_cindex_equals_r(case):
    x, r = call(case, "cindex", "object"), case["result"]
    close("cindex", case, "index, se and interval", [x.concordance, x.se, x.lower, x.upper], r["value"], RTOL)
    close("cindex", case, "pairs", list(x.counts.values()), r["counts"], RTOL)
    close("cindex", case, "influence", x.dfbeta, r["dfbeta"], RTOL)
    assert x.n == x.nobs() == one(r["n"])
    assert lines(repr(x).splitlines()) == lines(r["print"])
    frame = x.to_frame()
    assert list(frame.columns) == list(r["frame"])


@pytest.mark.parametrize("case", of("decision_curve"))
def test_decision_curve_equals_r(case):
    x, r = call(case, "decision_curve", "risks"), case["result"]
    rows_equal("decision_curve", case, x.table, r["table"])
    assert x.n == x.nobs() == one(r["n"])
    assert lines(repr(x).splitlines()) == lines(r["print"])


@pytest.mark.parametrize("case", of("risk_input"))
def test_risk_input_equals_r(case):
    a, r = case["args"], case["result"]
    risk = num(a["risk"]).reshape(-1, one(a["columns"]))
    x = survx.risk_input(risk[:, 0] if risk.shape[1] == 1 else risk, value(a["times"]), **{k: value(v) for k, v in (a["more"] or {}).items()})
    assert lines(repr(x).splitlines()) == lines(r["print"])
    assert x.label == one(r["label"])
    f = x.to_frame()
    assert list(f.columns) == list(r["frame"])
    np.testing.assert_array_equal(f.to_numpy(), risk)


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    a = case["args"]
    more = {k: real(v, one(a["data"])) for k, v in a["more"].items()}
    refused(lambda: getattr(survx, one(a["call"]))(**more), case)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 150
