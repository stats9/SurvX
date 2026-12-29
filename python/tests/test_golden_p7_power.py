"""sample_size_surv() and power_surv() against R (golden/p7_power.json, written by tools/export_golden_p7_power.R): the tables, prints, curves of the figures and refused calls."""
import pytest

from p7_golden import call, load, same, words
from survx import SurvXError
from survx.power import _grid

CASES = load("p7_power")
pytestmark = pytest.mark.skipif(not CASES, reason="no golden file")


@pytest.mark.parametrize("case", [pytest.param(c, id=c["id"]) for c in CASES if "error" not in c])
def test_the_calls_equal_r(case):
    r = call(case)
    assert r.kind == case["kind"]
    # the standard errors of type "rmst" are numerical derivatives with a step of 1e-4 standard errors: rounding leaves about 1e-9 of them
    loose = {"rtol": 1e-7} if case["args"].get("type") in ("rmst", ["rmst"]) else {}
    same(r.result, case["result"], **loose)
    assert (r.details is None) == (case["details"] is None)
    if r.details is not None:
        same(r.details, case["details"], **loose)
    assert words(repr(r)) == words(case["print"])
    for what, want in case["plots"].items() if case["plots"] else ():
        if "error" in want:
            with pytest.raises(SurvXError) as e:
                _grid(r, what)
            assert words(str(e.value)) == words(want["error"])
            with pytest.raises(SurvXError):
                r.plot(what=what)
        else:
            got = _grid(r, what)
            same({k: got[k] for k in want}, want)


@pytest.mark.parametrize("case", [pytest.param(c, id=c["id"]) for c in CASES if "error" in c])
def test_the_refused_calls_equal_r(case):
    with pytest.raises(SurvXError) as e:
        call(case)
    assert words(str(e.value)) == words(case["error"])
