"""time_effects() against R (golden/p5_time_effects.json, written by tools/export_golden_p5_time_effects.R): tables, prints, predictions, notes, references and refused calls."""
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

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P5_TIME_EFFECTS", Path(__file__).parent / "golden" / "p5_time_effects.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
OWN = {"sqrt": np.sqrt, "hump": lambda t: np.column_stack([t, t ** 2]), "bad": lambda t: np.log(t - 1), "text": lambda t: 1.0}


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def plain(v):
    return {k: plain(x) for k, x in v.items()} if isinstance(v, dict) else value(v)


def make(args):
    m, a = plain(args["model"]), plain(args.get("options") or {})
    data, fn = DATA[m.pop("data", "D")], getattr(survx, m.pop("fn"))
    if isinstance(m.get("weights"), str):
        m["weights"] = data[m["weights"]]
    if "cause_offset" in m:
        m["cause_offset"] = {int(k): v for k, v in m["cause_offset"].items()}
    if "tt" in m:
        m["tt"] = np.log
    fit = fn(m.pop("formula"), data, **m)
    if "seed" in a:
        a["rng"] = a.pop("seed")
    if "own" in a:
        forms = a.get("forms", [])
        a["forms"] = [*([forms] if isinstance(forms, str) else forms), {a["own"]: OWN[a["own"]]}]
        del a["own"]
    with np.errstate(all="ignore"):
        return survx.time_effects(fit, **a)


def compare(case, what, got, want, tol):
    for k, v in want.items():
        g = got[k]
        if g.dtype.kind in "OUb":
            assert [one(x) for x in v] == g.tolist(), (what, k)
        else:
            close("time_effects", case, f"{what} {k}", g, v, tol)


@pytest.mark.parametrize("case", of("te"))
def test_result_equals_r(case):
    r = case["result"]
    x = told(lambda: make(case["args"]), [one(w) for w in r["warnings"]])
    units = list(x.units.values())
    for what in ("effects", "screening", "forms", "coefficients", "stability"):
        if r[what] is not None:
            compare(case, what, x.table(what), r[what], 1e-6)
    compare(case, "curve", units[0].curve, r["curve"], 1e-6)
    for u, notes, g, chosen, words in zip(units, r["notes"], r["global"], r["selected"], r["describe"]):
        assert u.notes == [one(n) for n in notes]
        assert u.selected == {k: one(v) for k, v in chosen.items()}
        assert [m.basis.describe for m in u.final["map"] if m.tv] == [one(w) for w in words]
        close("time_effects", case, "global", [u["global"].chisq, u["global"].df, u["global"].p], g, 1e-6)
    if r["bootstrap"] is not None:
        for b, want in zip(x.bootstrap.values(), r["bootstrap"]):
            assert b.ok == one(want["ok"])
            compare(case, "bootstrap", b.ci, want["ci"], 1e-6)
    close("time_effects", case, "model variance", units[0].final.vcov_model.values.reshape(-1), r["vcov_model"], 1e-6)
    close("time_effects", case, "residuals", units[0].resid.y.values[:, 0], r["resid"], 1e-6)
    cause = case["args"].get("cause")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = x.predict(DATA["N"], [0.3, 1, 2.5, 9], cause=None if cause is None else one(cause))
    close("time_effects", case, "predicted", p.values.reshape(-1), r["predicted"], 1e-6)
    assert p.columns == [one(c) for c in r["columns"]]
    assert lines(repr(x).splitlines()) == lines(r["print"])
    assert lines(repr(x.summary()).splitlines()) == lines(r["summary"])
    assert set(lines(repr(survx.sx_references(x)).splitlines())) == set(lines(r["references"]))


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    with pytest.raises(survx.SurvXError) as e, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        make(case["args"])
    if one(case["result"]["exact"]):
        assert str(e.value) == one(case["result"]["message"])
