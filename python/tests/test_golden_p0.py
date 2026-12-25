"""The options, prints, tables and messages of the first functions against R (golden/p0.json, written by tools/export_golden.R)."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from conftest import record_agreement
from survx.methods import est_frame

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P0", Path(__file__).parent / "golden" / "p0.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "shared": {}}
RTOL, ATOL = 1e-12, 1e-14
ITERATED = 1e-8                                    # results of an iterative fit (the smooth calibration model)


def one(v):
    return v[0] if isinstance(v, list) and len(v) == 1 else v


def num(v):
    special = {None: np.nan, "NaN": np.nan, "Inf": np.inf, "-Inf": -np.inf}
    return np.array([special[x] if x is None or isinstance(x, str) else float(x) for x in (v if isinstance(v, list) else [v])], dtype=float)


def value(v):
    """An argument of R as one of Python: a vector of length 1 is a scalar, whole numbers stay whole."""
    if isinstance(v, dict) and "ref" in v:
        return value(DOC["shared"][one(v["ref"])])
    if not isinstance(v, list):
        return v
    if any(isinstance(x, str) and x not in ("Inf", "-Inf", "NaN") for x in v) or any(isinstance(x, bool) for x in v):
        return one(v)
    a = num(v)
    a = a.astype(int) if np.isfinite(a).all() and (a == a.astype(int)).all() else a
    return a[0].item() if len(a) == 1 else a


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def args_of(case):
    return {k: value(v) for k, v in case["args"].items() if v is not None}


def close(fn, case, key, got, want, rtol=RTOL):
    got, want = np.atleast_1d(np.asarray(got, dtype=float)), num(want)
    assert got.shape == want.shape, f"{key}: {got.shape} values, R has {want.shape}"
    assert np.array_equal(np.isnan(got), np.isnan(want)), f"{key}: missing values differ"
    ok = np.isfinite(want)
    assert np.array_equal(got[~ok & ~np.isnan(want)], want[~ok & ~np.isnan(want)]), f"{key}: infinities differ"
    d = np.abs(got[ok] - want[ok])
    if d.size:
        record_agreement(fn, one(case["id"]), key, float(d.max()), float((d / np.maximum(np.abs(want[ok]), 1e-8)).max()))
    np.testing.assert_allclose(got[ok], want[ok], rtol=rtol, atol=max(ATOL, rtol * 1e-2), err_msg=key)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 300


@pytest.mark.parametrize("case", of("brier_score") + of("auc_t"))
def test_measures_with_every_option(case):
    fn = one(case["fn"])
    got, want = getattr(survx, fn)(**args_of(case)), case["result"]["value"]
    names = [one(want["names"])] if len(want["names"]) == 1 else want["names"]
    if names != ["value"]:
        assert got.names == names
    close(fn, case, "value", got, want["values"])


@pytest.mark.parametrize("case", of("calibration"))
def test_calibration_with_every_option(case):
    res, a = case["result"], args_of(case)
    cal = survx.calibration(**a)
    for k, v in res["table"].items():
        close("calibration", case, k, cal[k], v)
    assert [s.rstrip() for s in repr(cal).splitlines()] == [s.rstrip() for s in res["print"]]
    for k in ("error", "oe"):
        close("calibration", case, k, cal.attrs[k], res[k])
    rtol = RTOL if a.get("smoother") == "pseudo" else ITERATED
    for k in ("ici", "e50", "e90"):
        close("calibration", case, k, cal.attrs[k], res[k], rtol)
    for table in ("smooth", "band"):
        if res[table] is None:
            assert cal.attrs[table] is None, table
            continue
        assert cal.attrs[table].names == list(res[table])
        for k, v in res[table].items():
            close("calibration", case, f"{table} {k}", cal.attrs[table][k], v, rtol)
    if res["band"] is not None:
        assert cal.attrs["band"].attrs["failed"] == one(res["failed"]) and cal.attrs["seed"] == a["rng"]
    if res["bandwidth"] is not None:
        close("calibration", case, "bandwidth", cal.attrs["bandwidth"], res["bandwidth"])
    # the record of methods_used(): every argument with the text of R; the versions and the generator belong to each language
    mine = survx.methods_used(cal).table
    mine = dict(zip(mine["setting"], mine["object"]))
    theirs = dict(zip(res["settings"], res["used"]))
    for k in ("SurvX version", "R version", "RNGkind", "rng"):
        theirs.pop(k)
    if theirs["seed chosen by"] == "the user" and res["band"] is None:      # given but not needed: no curve, no draws
        theirs["seed"], theirs["seed chosen by"] = "NULL", "nobody: no random numbers were used"
    assert {k: mine.get(k) for k in theirs} == theirs


@pytest.mark.parametrize("case", of("print"))
def test_prints_equal_those_of_r(case):
    a = args_of(case)
    got = repr(getattr(survx, a.pop("call"))(**a)).splitlines()
    assert [s.rstrip() for s in got] == [s.rstrip() for s in case["result"]["print"]]


@pytest.mark.parametrize("case", of("est_frame"))
def test_table_of_estimates(case):
    a = args_of(case)
    got = est_frame(1, list("abcd"), "beta", "log hazard ratio", a["est"], a["se"], a["level"], a["expo"])
    for k, v in case["result"]["table"].items():
        close("est_frame", case, k, got[k], v)


@pytest.mark.parametrize("case", of("sx_references"))
def test_references_print_as_in_r(case):
    got = repr(survx.sx_references(one(case["args"]["x"]))).splitlines()
    assert [s.rstrip() for s in got if s] == [s.rstrip() for s in case["result"]["print"] if s]


@pytest.mark.parametrize("case", of("error"))
def test_python_stops_where_r_stops(case):
    a = args_of(case)
    fn = a.pop("call")
    if fn == "brier_score" and "level" in a:
        a.pop("level")
        with pytest.raises(survx.SurvXError, match="unexpected keyword argument 'level'"):
            survx.brier_score(**a, level="a")
        return
    if "seed" in a:
        a["rng"] = a.pop("seed")
    with pytest.raises(survx.SurvXError) as info, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        getattr(survx, fn)(**a)
    if one(case["result"]["exact"]):
        assert str(info.value) == one(case["result"]["message"]).replace("TRUE", "True").replace("FALSE", "False")
