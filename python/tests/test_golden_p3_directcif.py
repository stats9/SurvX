"""directcif() with its three estimators, its predictions and curves of the cumulative incidence, against R (golden/p3_directcif.json, written by
tools/export_golden_p3_directcif.R)."""
import json
import os
import warnings
from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

import survx
from test_golden_p0 import close, num, one, value
from test_golden_p1 import column
from test_golden_p2 import lines, matrix, refused, same_text

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_DIRECTCIF", Path(__file__).parent / "golden" / "p3_directcif.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v, dtype=bool) if v and isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
AT, RTOL = [0.5, 2, 6], 1e-7
# not converged (a plateau that the data do not show): the last iterate depends on the rounding of the compiler
FLAT = {"joint_mix_lognormal", "joint_logistic3"}
BY_CAUSE = ("cause_offset", "timing", "shape", "tvc")


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(args):
    a = {}
    for k, v in args.items():
        if v is None or k in ("model", "new"):
            continue
        a[k] = {int(s): one(f) for s, f in v.items()} if k in BY_CAUSE and isinstance(v, dict) else [np.atleast_1d(value(z)).tolist() if k == "knots" else value(z) for z in v] if v and isinstance(
            v, list) and isinstance(v[0], list) else value(v)
    a = {k: v.tolist() if isinstance(v, np.ndarray) and k != "init" else v for k, v in a.items()}
    if isinstance(a.get("weights"), str):
        a["weights"] = DATA[one(args["data"])][a["weights"]]
    return survx.directcif(a.pop("formula"), DATA[a.pop("data")], **a)


def pair(case, name, got, want, key):
    matrix("directcif", case, name, got[key], want["value"], RTOL)
    matrix("directcif", case, f"se of the {name}", got["se"], want["se"], RTOL * 100)


def same_curves(case, name, got, want):
    assert got["profile"].tolist() == want["profile"] and got["cause"].tolist() == [int(k) for k in want["cause"]]
    for k in ("time", "cif", "se", "lower", "upper"):
        close("directcif", case, f"{name} {k}", got[k], want[k], RTOL if k in ("time", "cif") else RTOL * 100)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 160


def close_where_determined(fn, case, key, got, want, rtol):
    """Values above 1e10 come from a parameter that the data do not determine (joint_mix_weibull: standard error 1e14, a singular information matrix); their
    digits depend on the rounding of the compiler, so that only the size is compared."""
    got, want = np.atleast_1d(np.asarray(got, dtype=float)), num(want)
    large = np.abs(want) > 1e10
    close(fn, case, key, got[~large], want[~large].tolist(), rtol)
    np.testing.assert_allclose(got[large], want[large], rtol=1e-3, err_msg=key)


@pytest.mark.parametrize("case", of("fit"))
def test_fits_equal_r(case):
    r, fn = case["result"], "directcif"
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        f = fitted(case["args"])
    assert [str(w.message) for w in told] == (r["told"] or [])
    if one(case["id"]) in FLAT:
        close(fn, case, "loglik of a fit without a maximum", f.loglik, r["loglik"], 1e-3)
        assert not f.converged and not one(r["converged"])
        return
    assert f.coef().names == [*r["coef"]["names"]] and f.index["role"].tolist() == [*r["role"]]
    close(fn, case, "coefficients", f.coef(), r["coef"]["values"], RTOL)
    for k, got in {"vcov": f.vcov(), "vcov_model": f.vcov_model, "vcov_robust": f.diagnostics.get("vcov_robust"), "vcov_ipcw": f.diagnostics.get("vcov_ipcw"), "confint": f.confint(level=0.9)}.items():
        assert (got is None) == (r[k] is None), k
        if got is not None:
            names = r[k]["names"]
            assert got.columns == r[k]["columns"] and (names is None or got.names == ([names] if isinstance(names, str) else names)), k
            close_where_determined(fn, case, k, got.values.reshape(-1), r[k]["values"], RTOL * 10)
    e = survx.estimates(f, level=0.9)
    assert e.names == list(r["estimates"])
    for k, v in r["estimates"].items():
        if e[k].dtype.kind in "OU":
            assert e[k].tolist() == v, k
        else:
            close_where_determined(fn, case, f"estimates {k}", e[k], v, 1e-5 if k == "p" else RTOL * 10)
    ll = f.logLik()
    for k, v in {"loglik": f.loglik, "aic": f.AIC(), "bic": f.BIC()}.items():
        close(fn, case, k, v, r[k], 1e-11)
    assert [f.n, f.nevent, f.nobs(), ll.df, ll.nobs, f.converged, f.flags, f.robust] == [one(r[k]) for k in ("n", "nevent", "nobs", "df", "bic_nobs", "converged", "flags", "robust")]
    assert f.formula() == one(r["formula"]) and f.baseline == [*r["baseline"]] and f.link == [*r["link"]]
    for mine, theirs in zip(f.knots, r["knots"], strict=True):
        close(fn, case, "knots", mine, theirs)
    d = f.diagnostics
    close(fn, case, "sums of the incidences", [d[k] for k in ("n_exceed_range", "max_sum_range", "n_exceed_inf", "max_sum_inf", "first_crossing_time")], r["exceed"], RTOL)
    assert d.get("variance") == one(r["variance"])
    for mine, theirs in ((f.cens_coefficients, r["cens"]), (f.trunc_coefficients, r["trunc"])):
        assert (mine is None) == (theirs is None)
        if mine is not None:
            assert mine.names == [*theirs["names"]]
            close(fn, case, "coefficients of the weights", mine, theirs["values"], RTOL)
    same_text(repr(f), r["print"])
    same_text("\n".join(f._report(0.8, False)), r["print80"])
    same_text(repr(f.summary()), r["summary"])
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in r["references"] if s)
    new = DATA["P"]
    for i, k in enumerate(np.atleast_1d(value(r["causes"])).tolist()):
        pair(case, "cumulative incidence", f.predict(new, times=[*AT, np.inf], cause=k, se=True), r["cif"][i], "cif")
        pair(case, "mean time lost", f.predict(new, times=AT, cause=k, se=True, type="rmtl"), r["rmtl"][i], "rmtl")
    matrix(fn, case, "own rows", f.predict(times=2), r["own"], RTOL)
    if isinstance(r["hole"], dict):
        matrix(fn, case, "a missing covariate", f.predict(DATA["hole"], times=[1, np.inf]), r["hole"], RTOL)
    else:
        with pytest.raises(survx.SurvXError, match="missing or non-finite"):
            f.predict(DATA["hole"], times=[1, np.inf])
    if "curves" in r:
        causes, first = list(range(1, f.K + 1)), int(np.atleast_1d(value(r["causes"]))[0])
        last = int(np.atleast_1d(value(r["causes"]))[-1])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                   # a weighted model that cannot be fitted for another cause, and what the refit tells
            same_curves(case, "profile curve", f._curves(causes, "profile", None, np.array([1.0, 4, 9]), True, 0.95), r["curves"])
            same_curves(case, "curve of new data", f._curves([first], "profile", new, np.array([1.0, 4]), True, 0.9), r["curves_new"])
            same_curves(case, "average curve", f._curves([last], "marginal", None, np.array([1.0, 4]), True, 0.95), r["curves_mean"])
            same_curves(case, "curve without covariates", f._curves(causes, "unadjusted", None, np.array([1.0, 4]), True, 0.95), r["curves_alone"])
    used = survx.methods_used(f).table
    mine, theirs = dict(zip(used["setting"], used["object"])), dict(zip(r["settings"], r["used"]))
    for k in ("SurvX version", "R version", "RNGkind", "rng", *BY_CAUSE, "knots", "weights", "init", "entry_weights"):
        theirs.pop(k, None)
    theirs.update({k: v.replace("~", "~ ", 1) for k, v in theirs.items() if k in ("censoring_strata", "censoring", "truncation")})
    theirs["class"] = theirs["class"].replace("SurvX::", "")
    assert {k: mine.get(k) for k in theirs} == theirs


@pytest.mark.parametrize("case", of("nest"))
def test_nested_models_equal_r(case):
    a, *others = [fitted(k) for k in case["args"]["fits"]]
    t = a.anova(*others)
    for k, v in case["result"]["table"].items():
        close("anova", case, k, t[k], v, 1e-6)
    same_text("\n".join(s for s in repr(t).splitlines() if s), [s for s in case["result"]["print"] if s])


@pytest.mark.parametrize("case", of("bad_nest"))
def test_models_that_are_not_nested(case):
    a, *others = [fitted(k) for k in case["args"]["fits"]]
    refused(lambda: a.anova(*others), case)


@pytest.mark.parametrize("case", of("update"))
def test_update_equals_r(case):
    f = fitted(case["args"]).update(one(case["args"]["new"]))
    assert f.coef().names == case["result"]["coef"]["names"]
    close("directcif", case, "coefficients", f.coef(), case["result"]["coef"]["values"], RTOL)
    matrix("directcif", case, "vcov", f.vcov(), case["result"]["vcov"], RTOL * 10)


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    refused(lambda: fitted(case["args"]), case)


@pytest.mark.parametrize("case", of("use"))
def test_refused_uses_of_a_fit(case):
    f, a = fitted(case["args"]["fit"]), case["args"]
    more = {k: value(v) for k, v in (a["more"] or {}).items()}
    if a["data"] is not None:
        more["newdata"] = DATA[one(a["data"])]
    name = {"cif_plot": "plot"}.get(one(a["call"]), one(a["call"]))
    refused(lambda: getattr(f, name)(**more), case)
