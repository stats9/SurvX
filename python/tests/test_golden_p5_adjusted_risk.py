"""adjusted_risk() against R (golden/p5_adjusted_risk.json, written by tools/export_golden_p5_adjusted_risk.R): tables, weights, balance, prints, references and refused calls."""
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

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P5_ADJUSTED_RISK", Path(__file__).parent / "golden" / "p5_adjusted_risk.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
ITERATED = ("weibull", "parsurv", "cure", "directcif", "frailty")            # fits found by an iteration with a tolerance


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def make(args):
    m, a = plain(args["model"]), plain(args.get("options") or {})
    name, te, fn = m.pop("data", "D"), m.pop("te", None), getattr(survx, m.pop("fn"))
    data = DATA[name]
    if isinstance(m.get("weights"), str):
        m["weights"] = data[m["weights"]]
    if "tt" in m:
        m["tt"] = np.log
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = fn(m.pop("formula"), data, **m)
        if te:
            fit = survx.time_effects(fit, **te)
    if "seed" in a:
        a["rng"] = a.pop("seed")
    return lambda: survx.adjusted_risk(fit, DATA[a.pop("on", name)], a.pop("treatment", "trt"), **a)


@pytest.mark.parametrize("case", of("ar"))
def test_result_equals_r(case):
    r, m = case["result"], json.dumps(case["args"]["model"])
    tol = 1e-5 if any(k in m for k in ITERATED) else 1e-8
    x = told(make(case["args"]), [one(w) for w in r["warnings"]])
    for what in ("risk", "contrast", "curve"):
        compare(case, what, x.table(what), r[what], tol)
    assert (x.kind, x.cause, x.ok, x.levels) == (one(r["kind"]), one(r["cause"]), one(r["ok"]), [one(v) for v in r["levels"]])
    close("adjusted_risk", case, "times", x.times, r["times"], 1e-12)
    for what in ("ps_range", "weights", "smd"):
        if r[what] is None:
            assert x.ps is None or x.ps[what] is None
        else:
            compare(case, what, x.ps[what], r[what], 1e-8)
    if r["weight"] is not None:
        close("adjusted_risk", case, "weight", x.ps.weight, r["weight"], 1e-8)
    if r["ps_formula"] is not None:
        assert x.ps_formula == one(r["ps_formula"])
    assert lines(repr(x).splitlines()) == lines(r["print"])
    assert lines(repr(x.summary()).splitlines()) == lines(r["summary"])
    assert set(lines(repr(survx.sx_references(x)).splitlines())) == set(lines(r["references"]))


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    with pytest.raises(survx.SurvXError) as e, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        make(case["args"])()
    if one(case["result"]["exact"]):
        assert str(e.value) == one(case["result"]["message"])
