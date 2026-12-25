"""separable_effects() against R (golden/p5_separable.json, written by tools/export_golden_p5_separable.R): tables, coefficients, prints, references and refused calls."""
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

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P5_SEPARABLE", Path(__file__).parent / "golden" / "p5_separable.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
BIAS = {"slope": lambda k, a_y, data: 0.0005 * k + 0.001 * a_y + 0.0005 * data["z"], "short": lambda k, a_y, data: 0.01}


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def make(args):
    a = plain(args.get("options") or {})
    data = DATA[a.pop("on", "W")]
    if isinstance(a.get("weights"), str):
        a["weights"] = data[a["weights"]]
    if isinstance(a.get("sensitivity"), str):
        a["sensitivity"] = BIAS[a["sensitivity"]]
    if "seed" in a:
        a["rng"] = a.pop("seed")
    return lambda: survx.separable_effects(one(args["formula"]), data, a.pop("treatment", "trt"), a.pop("breaks", range(13)), **a)


@pytest.mark.parametrize("case", of("sep"))
def test_result_equals_r(case):
    r = case["result"]
    x = told(make(case["args"]), [one(w) for w in r["warnings"]])
    for what in ("risk", "effect", "curve"):
        assert x.table(what).names == list(r[what])
        compare(case, what, x.table(what), r[what], 1e-8)
    for k in "ydca":
        assert (x.coefficients[k] is None) == (r["coefficients"].get(k) is None)
        if x.coefficients[k] is not None:
            compare(case, k, x.coefficients[k], r["coefficients"][k], 1e-7)
    g = x.diagnostics
    close("separable_effects", case, "times", x.times, r["times"], 1e-12)
    assert (x.levels, x.ok, x.n, g.time_varying) == ([one(v) for v in r["levels"]], one(r["ok"]), one(r["n"]), [one(v) for v in r["varying"] or []])
    assert dict(g.counts) == {k: one(v) for k, v in r["counts"].items()}
    np.testing.assert_allclose(g.empty, np.array(r["empty"] or [], dtype=float))
    for got, want in ((g.wmax, r["wmax"]), (g.ps_range or {}, r["ps_range"])):
        assert list(got) == list(want or {})
        np.testing.assert_allclose(list(got.values()), [one(v) for v in (want or {}).values()], rtol=1e-8)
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
