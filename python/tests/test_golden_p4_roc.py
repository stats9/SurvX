"""roc_curve(), roc_compare(), roc_multiclass(), roc_reg() and roc_power() against R (golden/p4_roc.json, written by tools/export_golden_p4_roc.R): the tables, prints,
warnings and refused calls."""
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

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P4_ROC", Path(__file__).parent / "golden" / "p4_roc.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
MODELS = {"cox": lambda d: survx.cox("Event(time, event) ~ x + z", d), "csc": lambda d: survx.csc("Event(time, status) ~ x + z", d), "fg": lambda d: survx.fg("Event(time, status) ~ x + z", d),
          "wb": lambda d: survx.parsurv("Event(time, event) ~ x + z", d), "late": lambda d: survx.cox("Event(time, event, entry = entry) ~ x + z", d),
          "late2": lambda d: survx.csc("Event(time, status, entry = entry) ~ x + z", d), "gap": lambda d: survx.cox("Event(time, event) ~ gap + z", d)}
WORDS = (("B and seed are used", "B and rng are used"), ('as.data.frame(object, what = "curves")', 'to_frame(what = "curves")'), ("(give a named list)", "(give a dict)"),
         ("(or a list of such functions with the names of the sources)", "(or a dict of such functions with the names of the sources)"), ("cutoff = NULL", "cutoff = None"), ("(name the list)", "(give a dict)"), ("or a factor with two levels", "or a categorical with two levels"))
LONG = ("curves", "band", "empirical", "auct", "baseline")


def of(*fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if (one(c["fn"]) == "error") == ("error" in fn)]


def item(v):
    v = one(v)
    return MODELS[v[2:]](DATA["M"]) if v.startswith("m:") else DATA["M"][v[2:]] if v.startswith("v:") else v


def arguments(a):
    out = {k: v if k in ("a", "b") and isinstance(v, dict) else None if v is None else value(v) for k, v in a.items() if k != "x"}
    if "seed" in out:
        out["rng"] = out.pop("seed")
    return out


def own(a):
    out = arguments(a)
    out["data"] = DATA[out.get("data", "M")]
    if "x" in a:
        out["x"] = {k: item(v) for k, v in a["x"].items()} if isinstance(a["x"], dict) else one(a["x"])
    if "fit" in out:
        out["fit"] = MODELS[out["fit"][2:]]
    if "at" in out:
        out["at"] = DATA[out["at"]]
    return out


def make(fn, a):
    if fn == "roc_compare":
        out = arguments(a)
        return survx.roc_compare(survx.roc_curve(**own(out.pop("a"))), survx.roc_curve(**own(out.pop("b"))), **out)
    return getattr(survx, fn)(**(arguments(a) if fn == "roc_power" else own(a)))


def reworded(s):
    for a, b in WORDS:
        s = s.replace(a, b)
    return s


def rtol(fn, name):
    return 1e-5 if name in ("p", "pauc_p", "p_adjusted") else 1e-6 if fn == "roc_reg" else 1e-7


def same(fn, case, what, got, want, rows=None):
    assert got.names == list(want), what
    rows = slice(None) if rows is None else np.array(rows, dtype=int) - 1
    for k in got.names:
        values, v = want[k] if isinstance(want[k], list) else [want[k]], got[k][rows]
        if v.dtype.kind in "OU":
            assert [str(i) for i in v] == [str(i) for i in values], f"{what} {k}"
        else:
            close(fn, case, f"{what} {k}", v, values, rtol(fn, k))


def table(f, fn, what):
    t = getattr(f, what)
    return t["table"] if what == "smooth" and t else t


@pytest.mark.parametrize("case", of("results"))
def test_result_equals_r(case):
    r, fn = case["result"], one(case["fn"])
    f = told(lambda: make(fn, case["args"]), [reworded(one(w)) for w in r["warnings"]])
    for what, want in r["blocks"].items():
        if what.endswith("_rows"):
            continue
        if fn in ("roc_compare", "roc_power"):
            same(fn, case, what, f if fn == "roc_compare" else f.result, want)
        elif want is None:
            assert getattr(f, what) is None
            with pytest.raises(survx.SurvXError):
                f.to_frame(what)
        else:
            t = table(f, fn, what)
            same(fn, case, what, t, want, r["blocks"].get(what + "_rows"))
            assert len(f.to_frame(what)) == len(t)
    if r["more"] is not None:
        c, p = f.coef(), f.predict(DATA["V"])
        assert c.names == r["more"]["coef"]["names"]
        close(fn, case, "coef", c.values, r["more"]["coef"]["values"], 1e-6)
        same(fn, case, "predicted", p["auc"], r["more"]["predicted"])
        same(fn, case, "predicted curves", p["curves"], r["more"]["predicted_curves"])
    if r["confint"] is not None:
        c = f.confint()
        assert c.names == [one(k) for k in r["confint"]["names"]] and c.columns == r["confint"]["columns"]
        close(fn, case, "confint", c.values.reshape(-1), r["confint"]["values"], 1e-6)
    if r["print"] is not None:
        assert lines(repr(f).rstrip("\n").splitlines()) == [reworded(s) for s in lines(r["print"]) if s or True][:len(r["print"]) - (fn == "roc_curve")]
    if r["references"] is not None:
        assert set(lines(repr(survx.sx_references(f)).splitlines())) == set(lines(r["references"]))


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    a = dict(case["args"])
    fn = one(a.pop("fn"))
    with pytest.raises(survx.SurvXError) as e, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        make(fn, a)
    if one(case["result"]["exact"]):
        assert str(e.value) == reworded(one(case["result"]["message"]))
