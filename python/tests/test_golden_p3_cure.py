"""cure() with every latency and both types, its predictions, residuals, figure, tests of nested models and messages, against R (golden/p3_cure.json, written
by tools/export_golden_p3_cure.R)."""
import json
import os
import warnings
from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column
from test_golden_p2 import lines, matrix, refused, same_text

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_CURE", Path(__file__).parent / "golden" / "p3_cure.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v, dtype=bool) if v and isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
RTOL, FN = 1e-7, "cure"
# almost collinear covariates: the two coefficients are determined to about 1e-6 of their size, their sum and the predictions to rounding
LOOSE = {"near": 1e-5, "near_cure": 1e-5}


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(args):
    a = {k: value(v) for k, v in args.items() if v is not None and k not in ("model", "new", "predict")}
    a = {k: v.tolist() if isinstance(v, np.ndarray) and k != "init" else v for k, v in a.items()}
    if isinstance(a.get("weights"), str):
        a["weights"] = DATA[one(args["data"])][a["weights"]]
    return survx.cure(a.pop("formula"), DATA[a.pop("data")], **a)


def four(case, name, got, want, rtol):
    matrix(FN, case, name, got["est"], want["est"], rtol)
    for k in ("se", "lower", "upper"):                                  # without names of the columns in R
        close(FN, case, f"{name} {k}", got[k].values.reshape(-1), want[k]["values"], rtol * 100)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 100


@pytest.mark.parametrize("case", of("fit"))
def test_fits_equal_r(case):
    r, f = case["result"], fitted(case["args"])
    rtol = LOOSE.get(one(case["id"]), RTOL)
    assert f.coef().names == [*r["coef"]["names"]] and [f.n, f.nevent, f.nobs(), f.converged, f.flags, f.robust, f.n_latency] == [
        one(r[k]) for k in ("n", "nevent", "nobs", "converged", "flags", "robust", "n_latency")]
    close(FN, case, "loglik", f.loglik, r["loglik"], 1e-11)
    close(FN, case, "coefficients", f.coef(), r["coef"]["values"], rtol)
    close(FN, case, "knots", f.knots, r["knots"] or [])
    for k, got in {"vcov": f.vcov(), "vcov_model": f.vcov_model, "confint": f.confint(level=0.9)}.items():
        matrix(FN, case, k, got, r[k], rtol * 10)
    e, ll = survx.estimates(f, level=0.9), f.logLik()
    assert e.names == list(r["estimates"])
    for k, v in r["estimates"].items():
        if e[k].dtype.kind in "OU":
            assert e[k].tolist() == v, k
        else:
            close(FN, case, f"estimates {k}", e[k], v, 1e-5 if k == "p" else rtol * 10)
    for k, v in {"aic": f.AIC(), "bic": f.BIC()}.items():
        close(FN, case, k, v, r[k], 1e-11)
    assert [ll.df, ll.nobs, f.formula()] == [one(r["df"]), one(r["bic_nobs"]), one(r["formula"])]
    same_text(repr(f), r["print"])
    if one(case["id"]) != "far":                                      # covariate about 1e6: its interval holds four digits, and its last printed digit is a tie of rounding
        same_text("\n".join(f._report(0.8, False)), r["print80"])
    same_text(repr(f.summary()), r["summary"])
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in r["references"] if s)
    if one(case["id"]) == "far":
        rtol = 1e-5                                                   # a covariate about 1e6: standard errors of predictions hold about four digits
    new = DATA["P"]
    for k, want in r["predictions"].items():
        t = np.array([float(c.removeprefix("t=")) for c in want["est"]["columns"]])
        four(case, k, f.predict(new, times=t, type=k, se=True, level=0.9), want, max(1e-6, rtol) if k == "hazard" else rtol)
    t = np.array([float(c.removeprefix("t=")) for c in r["average"]["est"]["columns"]])
    four(case, "cured fraction", f.predict(new, type="cured", se=True), r["cured"], rtol)
    four(case, "average", f.predict(times=t, average=True, se=True), r["average"], rtol)
    matrix(FN, case, "average cured fraction", f.predict(type="cured", average=True), r["average_cured"], rtol)
    matrix(FN, case, "own rows", f.predict(times=t[1]), r["own"], rtol)
    for k, want in r["residuals"].items():
        close(FN, case, f"{k} residuals", f.residuals(k), want, rtol * 10)
    fig = f.plot()
    drawn, d = r["layers"], fig.plot_data()
    drawn = [*drawn.values()] if isinstance(drawn, dict) else drawn
    of_curve = lambda name: (d["time"][d["curve"] == name], d["surv"][d["curve"] == name])
    assert one(r["subtitle"]).replace("\n", " ") == fig.texts["subtitle"].get_text().replace("\n", " ")
    for name, want in zip(("Kaplan-Meier", "cure model", "cured fraction"), drawn, strict=True):
        t, s = (v[: len(want["x"])] for v in of_curve(name))
        close(FN, case, f"figure: times of {name}", t, want["x"], RTOL)
        close(FN, case, f"figure: values of {name}", s, want["y"], rtol)
    matplotlib.pyplot.close("all")


@pytest.mark.parametrize("case", of("nest"))
def test_nested_models_equal_r(case):
    r, fits = case["result"], [fitted(a) for a in case["args"]["fits"]]
    t = fits[0].anova(*fits[1:])
    for k, v in r["table"].items():
        close(FN, case, k, t[k], v, 1e-6)
    same_text("\n".join(s for s in repr(t).splitlines() if s), [s for s in r["print"] if s])


@pytest.mark.parametrize("case", of("bad_nest"))
def test_models_that_are_not_nested_are_refused(case):
    fits = [fitted(a) for a in case["args"]["fits"]]
    refused(lambda: fits[0].anova(*fits[1:]), case)


@pytest.mark.parametrize("case", of("bad"))
def test_refused_calls(case):
    refused(lambda: fitted(case["args"]), case)


@pytest.mark.parametrize("case", of("new"))
def test_refused_new_data(case):
    a = case["args"]
    f = fitted(a)
    refused(lambda: f.predict(DATA[one(a["new"])], **{k: value(v) for k, v in (a["predict"] or {}).items()}), case)


@pytest.mark.parametrize("case", of("holes"))
def test_missing_covariates_give_missing_predictions(case):
    f, r = fitted(case["args"]), case["result"]
    matrix(FN, case, "missing in the latency", f.predict(DATA["hole"], times=[1, 5]), r["x"], RTOL)
    matrix(FN, case, "missing in the cured fraction", f.predict(DATA["hole_age"], times=[1, 5]), r["age"], RTOL)
    matrix(FN, case, "cured fraction without the latency", f.predict(DATA["hole"], type="cured"), r["cured"], RTOL)


@pytest.mark.parametrize("case", of("update"))
def test_update(case):
    u = fitted(case["args"]).update(". ~ . + arm", cure="~ 1")
    assert u.coef().names == [*case["result"]["coef"]["names"]]
    close(FN, case, "coefficients", u.coef(), case["result"]["coef"]["values"], RTOL)
