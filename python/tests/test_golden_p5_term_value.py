"""term_value() against R (golden/p5_term_value.json, written by tools/export_golden_p5_term_value.R): tables, prints, notes, references and refused calls."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, one
from test_golden_p1 import column, lines
from test_golden_p3_tests import told
from test_golden_p5_time_effects import compare, plain

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P5_TERM_VALUE", Path(__file__).parent / "golden" / "p5_term_value.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
BLOCKS = ("changes", "fit", "prediction", "inference", "complexity", "bootstrap")
TEXT = (("print(x, change = ", "x.print(change="), ('Tables: as.data.frame(x, what = "fit", ', 'Tables: x.to_frame("fit"), '), ("\"complexity\"); figure: plot(x).", "\"complexity\"; figure: x.plot()."),
        ("?term_value", "help(survx.term_value)"))


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(m):
    m = dict(m)
    data, fn, formula = DATA[m.pop("on", "D")], m.pop("fn"), m.pop("formula")
    if "weights" in m:
        m["weights"] = data[m["weights"]]
    if "tt" in m:
        m["tt"] = lambda t: np.log(t + 1)
    if fn == "fg_path":
        m["rng"] = 1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return getattr(survx, fn)(formula, data, **m)


def make(args):
    a, m = plain(args.get("options") or {}), plain(args["models"])
    fit = fitted(m) if "fn" in m else {k: fitted(v) for k, v in m.items()}
    if "seed" in a:
        a["rng"] = a.pop("seed")
    elif a.get("prediction", True) and a.get("folds", 5) >= 2:
        a["rng"] = 1
    if isinstance(a.get("add"), dict):                                 # list("u", entry = "t0"): the element without a name is "term" in the file
        a["add"] = [v if k == "term" else {k: v} for k, v in a["add"].items()]
    return lambda: survx.term_value(fit, **a)


def written(text):
    for a, b in TEXT:
        text = text.replace(a, b)
    return text.rstrip()


@pytest.mark.parametrize("case", of("tv"))
def test_result_equals_r(case):
    r = case["result"]
    x = told(make(case["args"]), [one(w) for w in r["warnings"]])
    for what in BLOCKS:
        have = getattr(x, what)
        assert (have is None) == (r[what] is None), what
        if have is not None:
            assert have.names == list(r[what])
            compare(case, what, have, r[what], 1e-6)
    assert x.summary().names == list(r["summary"])
    close("term_value", case, "times", x.times, r["times"], 1e-10)
    assert (x.cause, x.n) == (one(r["cause"]), one(r["n"]))
    assert x.notes == [one(v) for v in r["notes"] or []]
    change = one(case["args"].get("change")) if case["args"].get("change") else 0
    for got, want in ((x._lines(), r["print"]), (x._lines(change), r["one"])):
        assert [v.rstrip() for v in got] == [written(one(v)) for v in want]
    assert set(lines(repr(survx.sx_references(x)).splitlines())) == set(lines(r["references"]))


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    call = make(case["args"])
    with pytest.raises(survx.SurvXError) as e:
        call()
    if one(case["result"]["exact"]):
        assert str(e.value) == one(case["result"]["message"])
