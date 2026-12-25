"""csc() with Cox and with parametric baselines, its predictions, residuals and curves of the cumulative incidence, against R (golden/p3_csc.json,
written by tools/export_golden_p3_csc.R)."""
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
from test_golden_p2 import lines, matrix, refused, same_cells, same_text

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_CSC", Path(__file__).parent / "golden" / "p3_csc.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v, dtype=bool) if isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
AT, RTOL = [5, 0.5, 2], 1e-9
# one level of a stratum has no event of a cause: the maximum lies at infinity and the last iterate depends on the rounding of the compiler
FLAT = {"par_gengamma_strata_entry", "par_rp_strata_entry", "par_pwexp_strata_entry"}


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(args):
    a = {k: {int(s): one(f) for s, f in v.items()} if k == "cause_offset" else value(v) for k, v in args.items() if v is not None and k not in ("model", "use", "newdata", "new")}
    return survx.csc(a.pop("formula"), DATA[a.pop("data")], **a)


def loose(case):
    """The delta method takes a numerical gradient, whose rounding the generalized gamma enlarges."""
    return "gengamma" in np.atleast_1d(np.array(value(case["args"].get("baseline")), dtype=object)).tolist()


def by_cause(case, f):
    r, fn = case["result"], "csc"
    assert list(f.coef()) == list(r["coef"]) == list(f.vcov()) == list(f.confint()) == list(f.models)
    ci = f.confint(level=0.9)
    for k, b in f.coef().items():
        assert b.names == [*r["coef"][k]["names"]]
        close(fn, case, "coefficients", b, r["coef"][k]["values"], RTOL)
        matrix(fn, case, "vcov", f.vcov()[k], r["vcov"][k], RTOL)
        matrix(fn, case, "confint", ci[k], r["confint"][k], RTOL)
        m, want = f.models[k], r["parts"][k]
        assert [m.nevent, m.iterations, m.converged, m.flags] == [one(want[v]) for v in ("nevent", "iterations", "converged", "flags")]
        close(fn, case, "loglik of a cause", [m.loglik, m.loglik_null], [*want["loglik"], *want["loglik_null"]], 1e-11)
        matrix(fn, case, "vcov_model", m.vcov_model, want["vcov_model"], RTOL)
    e = survx.estimates(f, level=0.9)
    assert e.names == list(r["estimates"])
    for k, v in r["estimates"].items():
        if e[k].dtype.kind in "OU":
            assert e[k].tolist() == v, k
        else:
            close(fn, case, f"estimates {k}", e[k], v, 1e-7 if k == "p" else RTOL)
    ll = f.logLik()
    for k, v in {"loglik": ll, "aic": f.AIC(), "bic": f.BIC()}.items():
        close(fn, case, k, float(v), r[k], 1e-11)
    assert [f.n, f.K, f.robust, f.nobs(), ll.df, ll.nobs] == [one(r[k]) for k in ("n", "K", "robust", "nobs", "df", "bic_nobs")]
    assert f.formula() == one(r["formula"]) and f.strata_levels == r["strata_levels"]
    assert (f.offset is None) == (r["offset"] is None) and (f.cause_offset is None) == (r["cause_offset"] is None)
    if f.offset is not None:
        close(fn, case, "offset", f.offset, r["offset"])
    for mine, theirs in zip(f.cause_offset or [], r["cause_offset"] or []):
        assert (mine is None) == (theirs is None)
        if mine is not None:
            close(fn, case, "offset of a cause", mine, theirs)
    same_text(repr(f), r["print"])
    same_text("\n".join(f._report(0.8, False)), r["print80"])
    same_text(repr(f.summary()).replace("use predict() or plot() for", "use predict() or cif_plot() for"), r["summary"])
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in r["references"] if s)
    used = survx.methods_used(f).table
    mine, theirs = dict(zip(used["setting"], used["object"])), dict(zip(r["settings"], r["used"]))
    for k in ("SurvX version", "R version", "RNGkind", "rng", "cause_offset"):
        theirs.pop(k, None)
    theirs["class"] = theirs["class"].replace("SurvX::", "")
    assert {k: mine.get(k) for k in theirs} == theirs


def same_curves(case, got, want, rtol=1e-8):
    assert got["profile"].tolist() == want["profile"] and got["cause"].tolist() == num(want["cause"]).tolist() and got["step"].tolist() == want["step"]
    for k in ("time", "cif", "se", "lower", "upper"):
        close("csc", case, f"curve {k}", got[k], want[k], rtol if k != "cif" else 1e-8)


@pytest.mark.parametrize("case", of("cox"))
def test_cox_baselines_equal_r(case):
    r, f = case["result"], fitted(case["args"])
    assert isinstance(f, survx.CSCFit)
    by_cause(case, f)
    new = DATA[one(r["newdata"])]
    for k, want in enumerate(r["predict"], 1):
        matrix("csc", case, "cumulative incidence", f.predict(new, times=AT, cause=k), want, RTOL)
    matrix("csc", case, "own rows", f.predict(times=2), r["own"], RTOL)
    for kind, want in r["residuals"].items():
        for k, v in f.residuals(kind).items():
            np.testing.assert_allclose(np.asarray(getattr(v, "values", v)).reshape(-1), num(want[k]), rtol=1e-8, atol=1e-10)


@pytest.mark.parametrize("case", of("par"))
def test_parametric_baselines_equal_r(case):
    r, f, rtol = case["result"], fitted(case["args"]), 1e-5 if loose(case) else 1e-8
    assert isinstance(f, survx.ParCSCFit)
    if one(case["id"]) in FLAT:
        close("csc", case, "loglik", float(f.logLik()), r["loglik"], 1e-7)
        for k, want in enumerate(r["predict"][1:], 1):
            matrix("csc", case, "cumulative incidence", f.predict(DATA[one(r["newdata"])], times=AT, cause=k), want["est"], 1e-5)
        return
    by_cause(case, f)
    assert f.dist == [*np.atleast_1d(value(r["dist"]))] and f.scale == [*np.atleast_1d(value(r["scale"]))]
    new = DATA[one(r["newdata"])]

    def four(key, got, want):
        for k in ("est", "se", "lower", "upper"):
            matrix("csc", case, f"{key} {k}", got[k], want[k], 1e-8 if k == "est" else rtol)
    four("survival", f.predict(new, times=AT, type="survival", se=True), r["predict"][0])
    for k, want in enumerate(r["predict"][1:], 1):
        four("cumulative incidence", f.predict(new, times=AT, cause=k, se=True, level=0.9), want)
    four("average", f.predict(new, times=AT, se=True, average=True), r["average"])
    matrix("csc", case, "own rows", f.predict(times=2), r["own"], 1e-8)
    for name, m in f.models.items():
        close("csc", case, "knots", m.knots, r["parts"][name]["knots"])
        same_text(repr(m), r["parts"][name]["print"])
    for kind, want in r["residuals"].items():
        for k, v in f.residuals(kind).items():
            np.testing.assert_allclose(v, num(want[k]), rtol=1e-8, atol=1e-10)
    causes = list(range(1, f.K + 1))
    same_curves(case, f._curves(causes, "profile", None, np.array([1.0, 4, 9]), True, 0.95), r["curves"], rtol)
    same_curves(case, f._curves([1], "profile", new, np.array([1.0, 4]), True, 0.9), r["curves_new"], rtol)
    same_curves(case, f._curves([f.K], "marginal", None, np.array([1.0, 4]), True, 0.95), r["curves_mean"], rtol)
    same_curves(case, f._curves(causes, "unadjusted", None, np.array([1.0, 4]), True, 0.95), r["curves_alone"], rtol)


@pytest.mark.parametrize("case", of("curves"))
def test_bootstrap_curves_equal_r(case):
    f, use = fitted(case["args"]), {k: value(v) for k, v in (case["args"]["use"] or {}).items()}
    new = None if case["args"]["newdata"] is None else DATA[one(case["args"]["newdata"])]
    B = use.get("B", 200)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                       # samples that could not be fitted
        got = f._curves(list(range(1, f.K + 1)), use.get("type", "profile"), new, np.array([0.5, 2, 5, 9]), True, use.get("level", 0.95), B, 11, use.get("interval", "cloglog"))
    same_curves(case, got, case["result"]["curves"], 1e-6)
    assert list(dict.fromkeys(got["method"])) == [s.replace(", refitted in R", "") for s in np.atleast_1d(value(case["result"]["method"]))]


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
    for k, b in f.coef().items():
        assert b.names == case["result"]["coef"][k]["names"]
        close("csc", case, "coefficients", b, case["result"]["coef"][k]["values"], RTOL)
        matrix("csc", case, "vcov", f.vcov()[k], case["result"]["vcov"][k], RTOL)


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    refused(lambda: fitted(case["args"]), case)


@pytest.mark.parametrize("case", of("use"))
def test_refused_uses_of_a_fit(case):
    f, a = fitted(case["args"]["fit"]), case["args"]
    more = {k: value(v) for k, v in (a["more"] or {}).items()}
    if a["data"] is not None:
        more["newdata"] = DATA[one(a["data"])]
    refused(lambda: getattr(f, one(a["call"]))(**more), case)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 130
