"""compare_models(), sx_model() and model_scan() against R (golden/p4_compare.json, written by tools/export_golden_p4_compare.R): the tables, prints, warnings
and refused calls."""
import json
import os
import re
import warnings
from pathlib import Path

import pytest

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column, lines
from test_golden_p3_tests import told

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P4_COMPARE", Path(__file__).parent / "golden" / "p4_compare.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
RTOL = 1e-7
# p-values and small differences between two iterative fits that both languages make again
LOOSE = {"p": 1e-5, "p_holm": 1e-5, "difference": 1e-6, "diff": 1e-6, "diff_cv": 1e-6, "diff_best": 1e-6, "se_diff": 1e-6}
WORDS = (('as.data.frame(x, what = "differences")', 'x.to_frame(what="differences")'), ("(see ?compare_models)", "(see the help of compare_models)"), ("c(0.1, 0.2)", "[0.1, 0.2]"),
         ("time_effects(fit) shows how the effects change over time (fits in x@fits)", "time_effects(fit) shows how the effects change over time (fits in x.fits)"),
         (" (decision of 2026-12-03)", ""))


def of(*fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) in fn]


def make(fn, a):
    a = dict(a)
    models = a.pop("models", None)
    a = {k: value(v) for k, v in a.items()}
    if "seed" in a:
        a["rng"] = a.pop("seed")
    if models is not None:
        a["models"] = [survx.sx_model(**{k: value(v) for k, v in m.items()}) for m in models]
    return getattr(survx, fn)(a.pop("formula"), DATA["M"], **a)


def reworded(s):
    for a, b in WORDS:
        s = s.replace(a, b)
    return s


def one_form(v):
    v = re.sub(r"\s*=\s*", "=", " ".join(v))
    v = v.replace('as.data.frame(x, what="per_time")', 'x.to_frame("per_time")')
    return re.sub(r"\s+", " ", re.sub(r'x@fits\[\[(".*?")\]\]', r"x.fits[\1]", v))


def same_text(got, want):
    """The same lines; after the title "Reading" the same words, because calls in the syntax of the language break the lines elsewhere."""
    a, b = lines(got.splitlines()), [reworded(s) for s in lines(want)]
    i, j = (v.index("Reading") if "Reading" in v else len(v) for v in (a, b))
    assert a[:i] == b[:j]
    assert one_form(a[i:]) == one_form(b[j:])


@pytest.mark.parametrize("case", of("compare_models", "model_scan"))
def test_comparison_equals_r(case):
    r, fn = case["result"], one(case["fn"])
    f = told(lambda: make(fn, case["args"]), [reworded(one(w)) for w in r["warnings"]])
    assert f.measures == [one(k) for k in r["measures"]]
    for what, want in r["blocks"].items():
        if want is None:
            if what in ("effects", "brier", "nonparametric"):
                assert getattr(f, what) is None
            else:
                with pytest.raises(survx.SurvXError):
                    f.to_frame(what)
            continue
        got = getattr(f, what) if fn == "model_scan" else f._block(what)
        assert got.names == list(want), what
        for k in got.names:
            values = want[k] if isinstance(want[k], list) else [want[k]]
            if got[k].dtype.kind in "OUb":
                assert got[k].tolist() == [None if v == "NA" else reworded(v) if isinstance(v, str) else v for v in values], f"{what} {k}"
            else:
                close(fn, case, f"{what} {k}", got[k], values, LOOSE.get(k, 1e-5 if k.endswith(("_p", "_p_cv")) else RTOL))
        assert len(f.to_frame(what)) == len(got) if what in ("table", "integrated", "per_time") else True
    same_text(repr(f), r["print"])
    if r["summary"] is not None:
        same_text(repr(f.summary()), r["summary"])


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    a = dict(case["args"])
    fn = one(a.pop("fn"))
    with pytest.raises(survx.SurvXError) as e, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        make(fn, a)
    if one(case["result"]["exact"]):
        assert str(e.value) == reworded(one(case["result"]["message"]))
