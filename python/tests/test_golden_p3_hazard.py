"""hazard_np() with every option against R (golden/p3_hazard.json, written by tools/export_golden_p3_hazard.R)."""
import json
import os
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column
from test_golden_p2 import refused

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_HAZARD", Path(__file__).parent / "golden" / "p3_hazard.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v, dtype=bool) if isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(args):
    a = {k.replace(".", "_"): value(v) for k, v in args.items() if v is not None}
    a.pop("model")
    return survx.hazard_np(a.pop("formula"), DATA[a.pop("data")], **a)


def words(text):
    """The words of R that name its own functions, arguments and missing values."""
    for a, b in (("plot(x, type = \"cumhaz\")", "plot(type=\"cumhaz\")"), ("plot(x)", "plot()"), ("conf.type = ", "conf_type="), ("the confidence limits are NA there", "the confidence limits are NaN there")):
        text = text.replace(a, b)
    return text.replace("\u2018", "'").replace("\u2019", "'")


def same_lines(got, want):
    assert [s.rstrip() for s in got.splitlines()] == [words(s).rstrip() for s in want]


def same(case, what, got, want):
    assert got.names == list(want), what
    for k, v in want.items():
        if got[k].dtype.kind == "O":
            assert got[k].tolist() == v, f"{what} {k}"
        else:
            close("hazard_np", case, f"{what} {k}", got[k], v)


@pytest.mark.parametrize("case", of("hazard"))
def test_hazard_np_equals_r(case):
    r = case["result"]
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        f = fitted(case["args"])
    assert [str(w.message) for w in seen] == [words(one(w)) for w in r["warnings"]]
    assert f.K == one(r["K"])
    for part in ("cumhaz", "hazard"):
        got, want = getattr(f, part), r[part] or {}
        assert list(got) == list(want)
        for k in want:
            same(case, f"{part} {k}", got[k], want[k])
    if r["bandwidth"] is None:
        assert f.bandwidth is None
    else:
        same(case, "bandwidth", f.bandwidth, r["bandwidth"])
    same_lines(repr(f), r["print"])
    same_lines(repr(f.summary()), r["summary"])
    for k, t in f.summary(times=[0, 0.5, 2, 5, 30]).tables.items():
        same(case, f"summary {k}", t, r["at"][k])
    same_lines(repr(survx.sx_references(f)) + "\n\n", r["references"])
    kept = {s.strip(): u.strip() for s, u in zip(r["settings"], r["used"]) if not re.search("version|removed|seed|random", s)}
    mine = {s: u for s, u in (line.split(None, 1) for line in repr(survx.methods_used(f)).splitlines()[3:] if line.strip())}
    assert {k.replace(".", "_"): v for k, v in kept.items() if k not in ("class",)}.items() <= {k: v.strip() for k, v in mine.items()}.items()


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    refused(lambda: fitted(case["args"]), case)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 30
