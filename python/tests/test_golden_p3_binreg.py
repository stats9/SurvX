"""cifreg_binom() with both links and all options, its predictions, residuals, figure and messages, against R (golden/p3_binreg.json, written by
tools/export_golden_p3_binreg.R)."""
import json
import os
from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column
from test_golden_p2 import lines, matrix, refused, same_text

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_BINREG", Path(__file__).parent / "golden" / "p3_binreg.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
RTOL, FN = 1e-9, "cifreg_binom"
LOOSE = {"near": 1e-6}               # almost collinear covariates: the single coefficients are determined less well than their sum


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(args):
    a = {k: value(v) for k, v in args.items() if v is not None and k not in ("new", "predict", "method")}
    if isinstance(a.get("weights"), str):
        a["weights"] = DATA[one(args["data"])][a["weights"]]
    return survx.cifreg_binom(a.pop("formula"), DATA[a.pop("data")], **a)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 60


@pytest.mark.parametrize("case", of("fit"))
def test_fits_equal_r(case):
    r, f = case["result"], fitted(case["args"])
    rtol = LOOSE.get(one(case["id"]), RTOL)
    names = r["coef"]["names"]
    assert f.coef().names == ([names] if isinstance(names, str) else [*names])
    assert [f.n, f.nevent, f.nobs(), f.converged, f.flags, f.formula()] == [one(r[k]) for k in ("n", "nevent", "nobs", "converged", "flags", "formula")]
    assert f.model_matrix().columns == ([r["design"]] if isinstance(r["design"], str) else r["design"])
    close(FN, case, "coefficients", f.coef(), r["coef"]["values"], rtol)
    close(FN, case, "weights 1/G", f.ipcw, r["ipcw"], rtol)
    for k, got in {"vcov": f.vcov(), "robust": f.vcov_robust, "exact": f.vcov_analytic, "confint": f.confint(level=0.9), "dfbeta": f.residuals(),
                   "dfbetas": f.residuals("dfbetas")}.items():
        matrix(FN, case, k, got, r[k], rtol * 10)
    if r["cens_vcov"]:
        close(FN, case, "censoring model", f.cens_coefficients, r["cens_coef"]["values"], rtol)
        matrix(FN, case, "variance of the censoring model", f.cens_vcov, r["cens_vcov"], rtol * 10)
    assert (f.cens_levels or None) == (r["cens_levels"] or None)
    e = survx.estimates(f, level=0.9)
    assert e.names == list(r["estimates"])
    for k, v in r["estimates"].items():
        if e[k].dtype.kind in "OU":
            assert e[k].tolist() == (v if isinstance(v, list) else [v]), k
        else:
            close(FN, case, f"estimates {k}", e[k], v, 1e-6 if k == "p" else rtol * 100)
    same_text(repr(f), r["print"])
    same_text("\n".join(f._report(0.8, False)), r["print80"])
    same_text(repr(f.summary()), r["summary"])
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in r["references"] if s)
    for k, got in {"risk": f.predict(DATA["P"]), "lp": f.predict(DATA["P"], type="lp"), "own": f.predict()}.items():
        close(FN, case, k, got, r[k], rtol)
    if len(f.coef()) == 1:
        with pytest.raises(survx.SurvXError, match="no covariate effect to plot"):
            f.plot()
        return
    fig = f.plot(level=0.9)
    assert [fig.texts[k].get_text() for k in ("subtitle", "xlab")] == [one(r[k]) for k in ("subtitle", "xlab")]
    d = fig.plot_data()
    for k in ("estimate", "lower", "upper"):
        assert np.array_equal(d[k], e[f"exp_{k}"][1:], equal_nan=True)
    matplotlib.pyplot.close("all")


@pytest.mark.parametrize("case", of("joint"))
def test_joint_models_equal_r(case):
    r, f = case["result"], fitted(case["args"])
    names = r["coef"]["names"]
    assert f.coef().names == [*names] and [f.n, f.converged, f.flags] == [one(r[k]) for k in ("n", "converged", "flags")]
    assert np.atleast_1d(f.nevent).tolist() == np.atleast_1d(r["nevent"]).tolist()
    close(FN, case, "coefficients", f.coef(), r["coef"]["values"], RTOL)
    p = f.predict(DATA["P"], cause=f.K, se=True)
    for k, got in {"vcov": f.vcov(), "robust": f.vcov_robust, "events": f.events, "dfbetas": f.residuals("dfbetas"), "cif": p["cif"], "se": p["se"], "own": f.predict(times=f.times[-1])}.items():
        matrix(FN, case, k, got, r[k], RTOL * 100)
    close(FN, case, "weights 1/G", f.ipcw.reshape(-1), r["ipcw"]["values"], RTOL)
    assert (f.constancy is None) == (not r["constancy"])
    if f.constancy is not None:
        for k, name in (("statistic", "statistic"), ("df", "df"), ("p", "p_value")):
            close(FN, case, f"constancy {k}", f.constancy[name], r["constancy"][k], 1e-6)
    e = survx.estimates(f, level=0.9)
    for k, v in r["estimates"].items():
        if e[k].dtype.kind in "OU":
            assert e[k].tolist() == v, k
        else:
            close(FN, case, f"estimates {k}", e[k], v, 1e-6)
    same_text(repr(f), r["print"])
    same_text(repr(f.summary()), r["summary"])
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in r["references"] if s)
    fig = f.plot(level=0.9)
    assert [fig.texts[k].get_text() for k in ("subtitle", "xlab")] == [one(r[k]) for k in ("subtitle", "xlab")]
    matplotlib.pyplot.close("all")


@pytest.mark.parametrize("case", of("bad"))
def test_refused_calls(case):
    refused(lambda: fitted(case["args"]), case)


@pytest.mark.parametrize("case", of("new"))
def test_refused_new_data(case):
    a = case["args"]
    f = fitted(a)
    refused(lambda: f.predict(DATA[one(a["new"])], **{k: value(v) for k, v in (a["predict"] or {}).items()}), case)


@pytest.mark.parametrize("case", of("undefined"))
def test_methods_without_a_meaning(case):
    f, method = fitted(case["args"]), one(case["args"]["method"])
    refused(lambda: f.anova(f) if method == "anova" else getattr(f, method)(), case)


@pytest.mark.parametrize("case", of("holes"))
def test_missing_values_give_missing_predictions(case):
    f, r = fitted(case["args"]), case["result"]
    close(FN, case, "missing covariate", f.predict(DATA["hole"]), r["x"], RTOL)


@pytest.mark.parametrize("case", of("update"))
def test_update(case):
    u = fitted(case["args"]).update(". ~ . + arm", link="cloglog")
    assert u.coef().names == [*case["result"]["coef"]["names"]] and u.link == "cloglog"
    close(FN, case, "coefficients", u.coef(), case["result"]["coef"]["values"], RTOL)
