"""gs_design() and the analysis of a running group-sequential trial against R (golden/p7_gs.json, written by tools/export_golden_p7_gs.R)."""
from functools import lru_cache

import pytest

import survx
from p7_golden import arguments, load, same, words
from survx import SurvXError
from survx.gs_design import _crossing, _expected_share, _limits_on, _power_curve, _spending_curves

CASES = {c["id"]: c for c in load("p7_gs")}
pytestmark = pytest.mark.skipif(not CASES, reason="no golden file")
FIGURES = {"z": lambda x: _limits_on(x, "z", False), "p": lambda x: _limits_on(x, "p", False), "hr": lambda x: _limits_on(x, "hr", False), "z_time": lambda x: _limits_on(x, "z", True),
           "spending": _spending_curves, "crossing": _crossing, "expected": _expected_share, "power": _power_curve}


@lru_cache(maxsize=None)
def run(name):
    c = CASES[name]
    extra = {"design": run(c["design"])} if isinstance(c.get("design"), str) else {}
    return getattr(survx, c["fn"])(**arguments(c["args"]), **extra)


def cases(kind):
    return [pytest.param(k, id=k) for k, c in CASES.items() if kind == ("error" if "error" in c else "design" if "kind" in c else "analysis")]


@pytest.mark.parametrize("name", cases("design"))
def test_the_designs_equal_r(name):
    r, case = run(name), CASES[name]
    assert r.kind == case["kind"]
    same(r.table, case["table"], 1e-8, 1e-8)
    same(r.result, case["result"], 1e-8, 1e-8)
    assert words(repr(r)) == words(case["print"])
    assert words(repr(r.summary())) == words(case["summary"])
    for what, want in case["figures"].items():
        if "error" in want:
            with pytest.raises(SurvXError) as e:
                FIGURES[what](r)
            assert words(str(e.value)) == words(want["error"])
        else:
            same(FIGURES[what](r), want, 1e-8, 1e-8)


@pytest.mark.parametrize("name", cases("analysis"))
def test_the_analyses_equal_r(name):
    r, case = run(name), CASES[name]
    same(r, case["table"], 1e-8, 1e-8)
    for k, want in case["attrs"].items():
        if want is None or want == {}:
            assert r.attrs[k] is None
        else:
            same(r.attrs[k], want, 1e-8, 1e-8)
    if case["figure"]:
        texts = {k: v.get_text() for k, v in survx.monitor_plot(r).texts.items()}
        want = case["figure"]
        assert [texts[k] for k in ("title", "xlab", "ylab")] == [want[k] for k in ("title", "xlab", "ylab")]
        if case["fn"] != "gs_derived":                                                          # the note on the reference lines is a caption in Python
            assert words(texts["subtitle"]) == words(want["sub"])


@pytest.mark.parametrize("name", cases("error"))
def test_the_refused_calls_equal_r(name):
    with pytest.raises(SurvXError) as e:
        run(name)
    assert words(str(e.value)) == words(CASES[name]["error"])
