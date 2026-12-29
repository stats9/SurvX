"""Kaplan-Meier, Aalen-Johansen and Turnbull estimates, restricted mean times lost and the tests of these curves against R (golden/p1.json, written by tools/export_golden.R)."""
import json
import os
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, num, one, value

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P1", Path(__file__).parent / "golden" / "p1.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}, "shared": {}}


def column(v):
    if any(isinstance(x, str) and x not in ("NaN", "Inf", "-Inf") for x in v):
        return np.array(v, dtype=object)
    a = num(v)
    return a.astype(int) if np.isfinite(a).all() and (a == a.astype(int)).all() else a


DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}


def of(*fns):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) in fns]


def argument(v):
    return value(DOC["shared"][one(v["ref"])]) if isinstance(v, dict) and "ref" in v else value(v)


def fit(case, **more):
    a = {k: argument(v) for k, v in case["args"].items() if v is not None}
    fn = a.pop("call", one(case["fn"]))
    if "band_range" in a and np.ndim(a["band_range"]):
        a["band_range"] = tuple(a["band_range"].tolist())
    return getattr(survx, fn)(a.pop("formula"), DATA[a.pop("data")], **a, **more)


def same_table(fn, case, what, got, want):
    names = [k for k in got.names]
    assert names == list(want), what
    for k, v in want.items():
        g = got[k]
        if g.dtype.kind in "OU":
            assert g.tolist() == v, f"{what} {k}"
        else:
            close(fn, case, f"{what} {k}", g, v)


def lines(x):
    return [s.rstrip() for s in x]


def reworded(line):
    """The words of R that name its own functions."""
    return line.replace("of as.data.frame()", "of to_frame()").replace("Use summary(x, times = ...) for", "Use fit.summary(times=...) for")


@pytest.mark.parametrize("case", of("km", "aj"))
def test_fits_equal_those_of_r(case):
    fn, res = one(case["fn"]), case["result"]
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        f = fit(case)
    assert [str(w.message) for w in seen] == (res["warnings"] or [])
    assert list(f.curves) == res["groups"]
    same_table(fn, case, "curves", survx.results.stack(f.curves), res["curves"])
    same_table(fn, case, "counts", f.counts, res["counts"])
    test = f.test if fn == "km" else f.tests
    if res["test"] is None:
        assert test is None
    else:
        for k, v in res["test"].items():
            close(fn, case, f"test {k}", test[k], v)
    band = f.curves.attrs.get("band")
    if res["band"] is None:
        assert band is None
    else:
        q = band["q"].values if fn == "km" else band["q"]
        close(fn, case, "boundary", q.reshape(-1, order="F"), res["band"]["q"])
        close(fn, case, "range", band["range"].reshape(-1, order="F"), res["band"]["range"])
    if res["diff"] is not None:
        close(fn, case, "difference q", test.attrs["diff_band"]["q"], res["diff"]["q"])
        same_table(fn, case, "difference", test.attrs["diff_band"]["curves"], res["diff"]["curves"])
    assert lines(repr(f).splitlines()) == [reworded(s) for s in lines(res["print"])]
    assert lines(repr(f.summary()).splitlines()) == lines(res["summary"])
    assert lines(repr(f.summary(times=num(res["times"]))).splitlines()) == lines(res["summary_at"])
    same_table(fn, case, "predict", f.predict(times=num(res["times"])), res["predict"])
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in res["references"] if s)
    used = survx.methods_used(f).table
    mine, theirs = dict(zip(used["setting"], used["object"])), dict(zip(res["settings"], res["used"]))
    for k in ("SurvX version", "R version", "RNGkind", "rng"):
        theirs.pop(k, None)
    theirs["class"] = theirs["class"].replace("SurvX::", "")
    assert {k: mine.get(k) for k in theirs} == theirs
    if res["drawn"] is not None:                     # the numbers that the figure draws are those of cif_data()
        import matplotlib.pyplot as plt
        drawn = f.plot().plot_data()
        plt.close("all")
        for k, v in res["drawn"].items():
            k = k.replace("band_", "band.")
            if drawn[k].dtype.kind in "OUb":
                assert drawn[k].tolist() == v, k
            else:
                close(fn, case, f"figure {k}", drawn[k], v)


@pytest.mark.parametrize("case", of("area_test", "pepe_mori_test", "fixed_time_test"))
def test_tests_equal_those_of_r(case):
    fn, res = one(case["fn"]), case["result"]
    r = getattr(survx, fn)(**{k: argument(v) for k, v in case["args"].items() if v is not None})
    assert [k for k in r if k != "boot"] == list(res["value"])
    for k, v in res["value"].items():
        if isinstance(r[k], (str, list)):
            assert r[k] == one(v), k
        elif k == "estimates":
            same_table(fn, case, k, r[k], v)
        else:
            close(fn, case, k, r[k], v)
    if res["boot"]:
        close(fn, case, "boot", r["boot"], res["boot"])
    assert lines(repr(r).splitlines()) == lines(res["print"])


def same_used(f, res):
    used = survx.methods_used(f).table
    mine, theirs = dict(zip(used["setting"], used["object"])), dict(zip(res["settings"], res["used"]))
    for k in ("SurvX version", "R version", "RNGkind", "rng"):
        theirs.pop(k, None)
    theirs["class"] = theirs["class"].replace("SurvX::", "")
    if mine["seed chosen by"].startswith("nobody"):             # R records a seed that was given but not needed
        theirs.update({k: mine[k] for k in ("seed", "seed chosen by")})
    assert {k: mine.get(k) for k in theirs} == theirs
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in res["references"] if s)


def caught(case):
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        f = fit(case)
    assert [str(w.message) for w in seen] == (case["result"]["warnings"] or [])
    return f


@pytest.mark.parametrize("case", of("rmtl"))
def test_mean_times_lost_equal_those_of_r(case):
    res, f = case["result"], caught(case)
    same_table("rmtl", case, "estimates", f.estimates, res["estimates"])
    if res["contrasts"] is None:
        assert f.contrasts is None
    else:
        same_table("rmtl", case, "contrasts", f.contrasts, res["contrasts"])
    same_table("rmtl", case, "counts", f.counts, res["counts"])
    assert f.band == one(res["band"])
    close("rmtl", case, "tau", f.tau, res["tau"])
    close("rmtl", case, "critical", f.critical, res["critical"])
    v = f.vcov()
    assert v.names == res["names"]
    close("rmtl", case, "vcov", v.values.reshape(-1), res["vcov"])
    assert lines(repr(v).splitlines()) == lines(res["print_vcov"])
    assert lines(repr(f).splitlines()) == lines(res["print"])
    assert lines(repr(f.summary()).splitlines()) == lines(res["summary"])
    same_used(f, res)


@pytest.mark.parametrize("case", of("rmtl_test"))
def test_tests_of_mean_times_lost_equal_those_of_r(case):
    res, r = case["result"], fit(case)
    assert list(r) == list(res["value"])
    assert r["estimate"].names == res["estimate_names"]
    for k, v in res["value"].items():
        if k == "method":
            assert r[k] == one(v)
        elif k == "by_tau":
            same_table("rmtl_test", case, k, r[k], v)
        elif k == "max_z":
            assert list(r[k]) == list(v)
            for q, x in v.items():
                close("rmtl_test", case, f"max_z {q}", r[k][q], x)
        else:
            close("rmtl_test", case, k, np.asarray(r[k]).reshape(-1), v)
    assert lines(repr(r).splitlines()) == lines(res["print"])


@pytest.mark.parametrize("case", of("turnbull"))
def test_turnbull_estimates_equal_those_of_r(case):
    res, f = case["result"], caught(case)
    assert f.groups == res["groups"] and f.variable == one(res["variable"]) and f.n == one(res["n"])
    close("turnbull", case, "times", f.times, res["times"])
    same_table("turnbull", case, "survival", f._table("survival"), res["survival"])
    same_table("turnbull", case, "intervals", f._table("intervals"), res["intervals"])
    if res["test"] is None:
        assert f.test is None and f._table("test") is None
    else:
        same_table("turnbull", case, "test", f._table("test"), res["test"])
    for mine, theirs in zip(f.fits.values(), res["fits"], strict=True):
        for k, v in theirs.items():
            assert getattr(mine, k) == one(v) if isinstance(one(v), (bool, int)) else close("turnbull", case, k, getattr(mine, k), v) is None
    same_table("turnbull", case, "predict", f.predict(num(res["at"])), res["predict"])
    assert lines(repr(f).splitlines()) == lines(res["print"])
    assert lines(repr(f.summary()).splitlines()) == lines(res["summary"])
    same_used(f, res)


@pytest.mark.parametrize("case", of("fit_error"))
def test_python_stops_where_r_stops(case):
    with pytest.raises(survx.SurvXError) as info:
        fit(case)
    if one(case["result"]["exact"]):
        assert str(info.value) == one(case["result"]["message"])


@pytest.mark.parametrize("case", of("error"))
def test_tests_stop_where_r_stops(case):
    a = {k: argument(v) for k, v in case["args"].items() if v is not None}
    with pytest.raises(survx.SurvXError) as info:
        getattr(survx, a.pop("call"))(**a)
    if one(case["result"]["exact"]):
        assert str(info.value) == one(case["result"]["message"]).replace("NULL", "None")


@pytest.mark.parametrize("case", of("undefined"))
def test_generics_without_a_meaning_say_what_to_use(case):
    a = {k: one(v) for k, v in case["args"].items()}
    f = {"km": lambda: survx.km("Event(time, single) ~ two", DATA["D"]), "aj": lambda: survx.aj("Event(time, status) ~ two", DATA["D"]),
         "rmtl": lambda: survx.rmtl("Event(time, status) ~ two", DATA["D"], tau=3), "turnbull": lambda: survx.turnbull("Interval(L, R) ~ two", DATA["I"], B=0)}[a["call"]]()
    with pytest.raises(survx.UndefinedMethodError) as info:
        getattr(f, a["generic"].replace(".", "_"))()
    plain = lambda s: re.sub(r"[^a-z(]", "", s.replace("as.data.frame", "to_frame").replace("'", "").replace(", data", "").replace("model_matrix", "model.matrix").lower())
    assert plain(str(info.value)) == plain(one(case["result"]["message"]))
