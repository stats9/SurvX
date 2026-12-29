"""The functions for adaptive designs against R (golden/p7_adaptive.json, written by tools/export_golden_p7_adaptive.R)."""
import contextlib
from functools import lru_cache

import pytest

import survx
from p7_golden import NUMBERS, arguments, load, same, words
from survx import SurvXError

CASES = {c["id"]: c for c in load("p7_adaptive")}
pytestmark = pytest.mark.skipif(not CASES, reason="no golden file")
PLANNED = {"gs1": dict(hr=0.7, sides=1, k=3), "gs2": dict(hr=0.7, k=4), "gsf": dict(hr=0.7, sides=1, alpha=0.025, k=3, futility="non_binding"), "gsm": dict(hr=1, margin=1.3, sides=1, k=3),
           "gsw": dict(hr=0.7, futility="inner_wedge")}


def _numbers(v):
    """The marks of missing values of the file as numbers."""
    return [NUMBERS.get(k, k) if isinstance(k, str) else k for k in v] if isinstance(v, list) else NUMBERS.get(v, v) if isinstance(v, str) else v


@lru_cache(maxsize=None)
def run(name):
    if name in PLANNED:
        return survx.gs_design(**PLANNED[name])
    c = CASES[name]
    extra = {"design": run(c["design"])} if isinstance(c.get("design"), str) else {}
    with pytest.warns(UserWarning, match="second-stage data are ignored") if c.get("warning") else contextlib.nullcontext():
        return getattr(survx, c["fn"])(**{k: _numbers(v) for k, v in arguments(c["args"]).items()}, **extra)


@pytest.mark.parametrize("name", [k for k, c in CASES.items() if "error" not in c])
def test_the_results_equal_r(name):
    r, case = run(name), CASES[name]
    if "value" in case:
        return same(r, case["value"])
    if "table" in case:
        same(r, case["table"], 1e-8, 1e-8)
        if case["level"]:
            assert r.attrs["level"] == pytest.approx(case["level"], rel=1e-12)
        want = case["figure"]
        if want is None or "table" in want or want == {}:
            return
        if "error" in want:
            if isinstance(r, survx.Table) and ("p_value" in r or "z_combined" in r):
                with pytest.raises(SurvXError) as e:
                    survx.adaptive_plot(r)
                assert words(str(e.value)) == words(want["error"])
            return
        f = survx.adaptive_plot(r)
        texts = {k: v.get_text() for k, v in f.texts.items()}
        assert [words(texts[k]) for k in ("title", "subtitle", "xlab", "ylab")] == [words(want["texts"][k]) for k in ("title", "sub", "xlab", "ylab")]
        got = f.plot_data()
        for column, k in zip(got.names, ("x", "y")):
            same(got[column], want["data"][k], 1e-8, 1e-8)
        return
    result = {k: v for k, v in r.result.items() if k != "table"}
    same({k: result[k] for k in case["result"]}, case["result"], 1e-8, 1e-8)
    same(r.result["table"] if "table" in r.result else r._table(), case["frame"], 1e-8, 1e-8)
    assert words(repr(r)) == words(case["print"])
    assert words(repr(r.summary())) == words(case["summary"])
    for what, want in case["figures"].items():
        draw = (lambda: {k: v for k, v in r._curves()[0].items() if k != "series"}) if what == "cp" else lambda: r._curve(what)
        if "error" in want:
            with pytest.raises(SurvXError) as e:
                draw()
            assert words(str(e.value)) == words(want["error"])
        else:
            same(draw(), want, 1e-8, 1e-8)


@pytest.mark.parametrize("name", [k for k, c in CASES.items() if "error" in c])
def test_the_refused_calls_equal_r(name):
    with pytest.raises(SurvXError) as e:
        run(name)
    assert words(str(e.value)).replace("NaN", "NA") == words(CASES[name]["error"])
