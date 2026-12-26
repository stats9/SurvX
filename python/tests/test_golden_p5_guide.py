"""model_guide() against R (golden/p5_guide.json, written by tools/export_golden_p5_guide.R): tables, calls to run, prints, notes, references and refused calls."""
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, one
from test_golden_p1 import column, lines
from test_golden_p3_tests import told
from test_golden_p5_time_effects import compare, plain

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P5_GUIDE", Path(__file__).parent / "golden" / "p5_guide.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v) if isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
RUN = re.compile(r"\b(\w+)\((Event|Interval)(.*?), data = data")


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def make(args):
    a = plain(args.get("options") or {})
    if "seed" in a:
        a["rng"] = a.pop("seed")
    return lambda: survx.model_guide(one(args["formula"]), DATA[one(args["on"])], **a)


def python_call(text):
    """A call of R in the syntax of Python."""
    if text.startswith("with(data, rmst("):
        t, s, h = re.match(r"with\(data, rmst\((.*?), (.*), tau = (.*?)\)\)$", text).groups()
        return f"rmst({f'data["{t}"]' if t.isidentifier() else '<times>'}, {f'data["{s}"]' if s.isidentifier() else '<status>'}, tau={h})"
    text = RUN.sub(r'\1("\2\3", data', text)
    head, tail = text.split('", data', 1)
    tail = tail.replace("function(t) log(t)", "np.log")
    seed = ", rng=1" if text.split("(")[0] in ("turnbull", "fg_path", "rforest", "causal_forest") else ""
    return f'{head}", data{tail.replace(" = ", "=")[:-1]}{seed})' if "anc = " not in tail else \
        f'{head}", data' + re.sub(r"list\(shape = (.*?)\)\)$", r'{"shape": "\1"})', tail).replace(" = ", "=")


def words(text):
    """The words of a print or a message in one form for both languages."""
    text = " ".join(text) if isinstance(text, list) else text
    text = re.sub(r"\s*=\s*", "=", text).replace("TRUE", "True").replace("NULL", "None").replace("x@", "x.").replace('as.data.frame(x, what="route"', 'x.to_frame("route"').replace('as.data.frame(x.comparison, what="differences")', 'x.comparison.to_frame("differences")')
    return re.sub(r"\s+", " ", text)


def report(text):
    """The words of a report without the calls to run (compared in the table) and without its last line, which names the methods of the language."""
    return words([v for v in text[:-1] if not v.lstrip().startswith("run: ") and "Not for this question: " not in v])


@pytest.mark.parametrize("case", of("guide"))
def test_result_equals_r(case):
    r = case["result"]
    x = told(make(case["args"]), [one(w) for w in r["warnings"]])
    assert (x.n, x.K) == (one(r["n"]), one(r["K"]))
    close("model_guide", case, "times", x.times, r["times"], 1e-12)
    close("model_guide", case, "horizon", [x.horizon], r["horizon"], 1e-12)
    for what, want in r["tables"].items():
        have = getattr(x, what)
        assert (have is None) == (want is None), what
        if want is None:
            continue
        assert have.names == list(want), what
        if what == "models":
            assert [v for v in have["call"]] == [python_call(one(v)) if one(v) else "" for v in want["call"]]
            for k in ("model", "role", "why", "source", "check"):
                assert [words(v) for v in have[k]] == [words(one(v)) for v in want[k]], k
        elif what == "route":
            for k in have.names:
                assert [words(v) for v in have[k]] == [words(one(v)) for v in want[k]], k
        else:
            if what == "direct":   # a fit marked as not converged stops where the rounding of the compiler ends it: only the size is compared
                want = {k: list(v) for k, v in want.items()}
                for i in (i for i, v in enumerate(want["converged"]) if v is False):
                    for k in ("cif_horizon", "sum_horizon"):
                        assert have[k][i] == pytest.approx(want[k][i], rel=1e-3), k
                        want[k][i] = have[k][i]
            compare(case, what, have, want, 1e-5)
    if r["comparison"] is not None:
        compare(case, "comparison", x.comparison.table, r["comparison"], 1e-5)
    assert [words(v) for v in x.advice] == [words(one(v)) for v in r["advice"] or []]
    assert [words(v) for v in x.notes] == [words(one(v)) for v in r["notes"]]
    if x.scan is None:
        assert report(x._lines(False)) == report([one(v) for v in r["print"]])
        assert report(x._lines(True)) == report([one(v) for v in r["summary"]])
    assert set(lines(repr(survx.sx_references(x)).splitlines())) == set(lines(r["references"]))


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    call = make(case["args"])
    with pytest.raises(survx.SurvXError) as e:
        call()
    if one(case["result"]["exact"]):
        assert str(e.value) == one(case["result"]["message"])
