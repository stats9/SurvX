"""ph_test(), link_test() and cum_resid_test() against R (golden/p3_tests.json, written by tools/export_golden_p3_tests.R): the statistics, the prints, the
curves of the figures, the warnings and the refused calls."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, num, one, value
from test_golden_p1 import column, lines
from test_golden_p2 import refused

pytest.importorskip("matplotlib").use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_TESTS", Path(__file__).parent / "golden" / "p3_tests.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v, dtype=bool) if v and isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
RTOL = 1e-6                                   # the fits of the two front ends stop within rounding error of each other; a test multiplies that error


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(a):
    a = {k: [value(u) for u in v] if k == "link" and len(v) > 1 else value(v) for k, v in a.items()}
    data = DATA[a.pop("data")]
    if "weights" in a:
        a["weights"] = data[a["weights"]]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return getattr(survx, a.pop("model"))(a.pop("formula"), data, **a)


def told(call, want):
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        out = call()
    assert [str(w.message) for w in seen] == [one(w) for w in want]
    return out


def same_table(fn, case, got, want):
    assert got.names == list(want)
    for k in got.names:
        if got[k].dtype.kind in "OU":
            missing = [None if v in (None, "NA") else v for v in want[k]]
            assert got[k].tolist() == missing, k
        else:
            close(fn, case, k, got[k], want[k], RTOL)


def same_print(x, want):
    assert lines(repr(x).splitlines()) == lines(want)


@pytest.fixture(autouse=True)
def closed():
    yield
    plt.close("all")


@pytest.mark.parametrize("case", of("ph_test"))
def test_ph_test_equals_r(case):
    a, r = case["args"], case["result"]
    fit = fitted(a["fit"])
    x = told(lambda: survx.ph_test(fit, **{k: value(v) for k, v in (a["more"] or {}).items()}), r["warnings"])
    same_table("ph_test", case, x.table, r["table"])
    same_print(x, r["print"])
    close("ph_test", case, "residuals", x.tests[0].y.reshape(-1), r["y"], RTOL)
    close("ph_test", case, "transformed times", x.tests[0].x, r["g"], RTOL)
    f = x.plot(cause=value(a["cause"]))
    assert " ".join(f.texts["subtitle"].get_text().split()) == one(r["subtitle"])
    t = f.plot_data()
    close("ph_test", case, "x of the smooth", t["x"], r["line"]["x"], RTOL)
    for k, w in (("fit", r["line"]["y"]), ("lower", r["band"]["lo"]), ("upper", r["band"]["hi"])):
        np.testing.assert_allclose(t[k], num(w), rtol=RTOL, atol=1e-6 * np.abs(num(w)).max(), err_msg=k)


@pytest.mark.parametrize("case", of("link_test"))
def test_link_test_equals_r(case):
    a, r = case["args"], case["result"]
    fit = fitted(a["fit"])
    x = told(lambda: survx.link_test(fit, **{k: value(v) for k, v in (a["more"] or {}).items()}), r["warnings"])
    same_table("link_test", case, x.table, r["table"])
    same_print(x, r["print"])


@pytest.mark.parametrize("case", of("cum_resid_test"))
def test_cum_resid_test_equals_r(case):
    a, r = case["args"], case["result"]
    more = {k: value(v) for k, v in a["more"].items()}
    x = survx.cum_resid_test(fitted(a["fit"]), rng=more.pop("seed"), **more)
    same_table("cum_resid_test", case, x.table, r["table"])
    same_print(x, r["print"])
    if x.type == "time":
        got = dict(grid=x.grid, observed=x.observed, variance=x.variance, path=x.simulated[1], sd=x.sd.values)
    else:
        join = lambda k: np.concatenate([np.ravel(o[k]) for o in x.observed])
        got = dict(grid=join("grid_z"), grid_t=join("grid_t"), observed=join("observed"), variance=join("variance"), path=np.concatenate([o.simulated[1].ravel() for o in x.observed]))
        got["grid_t"], r["grid_t"] = got["grid_t"].tolist(), num(r["grid_t"]).tolist()
        assert got.pop("grid_t") == r["grid_t"]
    for k, v in got.items():
        w = num(r[k])
        np.testing.assert_allclose(np.ravel(v), w, rtol=RTOL, atol=RTOL * np.abs(w).max(), err_msg=k)
    f = x.plot()
    assert " ".join(f.texts["subtitle"].get_text().split()) == one(r["subtitle"])
    assert [ax.get_title() for ax in np.atleast_1d(f.ax)] == list(r["panels"])


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    a = case["args"]
    fit, more = fitted(a["fit"]), {k: value(v) for k, v in (a["more"] or {}).items()}
    if more.pop("rng", None):
        more["rng"] = more.pop("seed")
    refused(lambda: getattr(survx, one(a["call"]))(fit, **more), case)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 100
