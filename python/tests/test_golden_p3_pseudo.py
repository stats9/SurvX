"""pseudo_glm(), cif_coherent() and fg_path() with their options, predictions, reports, figures and messages, against R (golden/p3_pseudo.json, written by
tools/export_golden_p3_pseudo.R)."""
import json
import os
from pathlib import Path

import matplotlib
import matplotlib.pyplot
import numpy as np
import pytest

matplotlib.use("Agg")

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column
from test_golden_p2 import lines, matrix, refused, same_text

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_PSEUDO", Path(__file__).parent / "golden" / "p3_pseudo.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
P = DATA.get("P")
RTOL = 1e-9
PATH = 1e-7                          # the solutions of a path satisfy the optimality conditions up to tol = 1e-8


@pytest.fixture(autouse=True)
def close_figures():
    yield
    matplotlib.pyplot.close("all")


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def arguments(args, *without):
    a = {k: value(v) for k, v in args.items() if v is not None and k not in without}
    if "seed" in a:
        a.pop("rng")                                               # "core" in R: the same draws with that seed
        a["rng"] = a.pop("seed")
    if "lambda" in a:
        a["lambda_"] = a.pop("lambda")
    return a


def fitted(fn, args):
    a = arguments(args, "model")
    data = DATA[a.pop("data")]
    if isinstance(a.get("weights"), str):
        a["weights"] = data[a["weights"]]
    return getattr(survx, fn)(a.pop("formula"), data, **a)


def together(specs):
    """The models of cif_coherent(): a model of all causes gives the cause that it is asked for."""
    fits = [fitted(one(s["fn"]), s["args"]) for s in specs]
    return [{k + 1: f} if one(s["both"]) else f for k, (f, s) in enumerate(zip(fits, specs))]


def table(fn, case, what, got, want, rtol=RTOL):
    assert got.names == list(want)
    for k, v in want.items():
        v = v if isinstance(v, list) else [v]
        if got[k].dtype.kind in "OU":
            assert got[k].tolist() == v, k
        else:
            close(fn, case, f"{what} {k}", got[k], v, 1e-6 if k == "p" else rtol)


def reports(f, r):
    same_text(repr(f), [s.replace("NaN", " NA") for s in r["print"]])     # Python has one missing value
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in r["references"] if s)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 120


@pytest.mark.parametrize("case", of("pseudo"))
def test_pseudo_glm_equals_r(case):
    fn, r, f = "pseudo_glm", case["result"], fitted("pseudo_glm", case["args"])
    named = lambda v: [v] if isinstance(v, str) else [*v]
    assert f.coef().names == named(r["coef"]["names"]) and f.model_matrix().columns == named(r["design"])
    assert [f.n, f.nevent, f.nobs(), f.converged, f.flags, f.formula()] == [one(r[k]) for k in ("n", "nevent", "nobs", "converged", "flags", "formula")]
    if not f.converged:                                            # the first step of an iteration: only the report counts
        reports(f, r)
        return
    close(fn, case, "coefficients", f.coef(), r["coef"]["values"], 1e-8)
    close(fn, case, "estimates of the sample", f.estimate, r["estimate"]["values"])
    matrix(fn, case, "pseudo-observations", f.theta, r["theta"])
    for k, got in {"vcov": f.vcov(), "robust": f.vcov_robust, "corrected": f.vcov_corrected, "model": f.vcov_model, "confint": f.confint(level=0.9)}.items():
        assert (got is None) == (r[k] is None)
        if got is not None:
            matrix(fn, case, k, got, r[k], 1e-7)
    e = survx.estimates(f, level=0.9)
    table(fn, case, "estimates", e, r["estimates"], 1e-7)
    reports(f, r)
    same_text("\n".join(f._report(0.8, False)), r["print80"])
    same_text(repr(f.summary()), r["summary"])
    for k, got in {"risk": f.predict(P), "lp": f.predict(P, type="lp"), "own": f.predict()}.items():
        close(fn, case, k, got.values.T.reshape(-1), r[k], 1e-8)
    assert f.predict(P).columns == named(r["columns"])
    if r["subtitle"]:
        fig = f.plot(level=0.9)
        assert [fig.texts[k].get_text() for k in ("subtitle", "xlab")] == [one(r[k]) for k in ("subtitle", "xlab")]


@pytest.mark.parametrize("case", of("path"))
def test_fg_path_equals_r(case):
    fn, r, f = "fg_path", case["result"], fitted("fg_path", case["args"])
    k = None if r["at"] is None else f.lambda_[-1]
    assert [f.nevent, *f.index.values()] == [one(r["nevent"]), *(None if one(v) is None else one(v) - 1 for v in r["index"])]
    assert (f.folds is None and r["folds"] is None) or f.folds.tolist() == r["folds"]
    assert f.converged.tolist() == r["converged"] and f.convex.tolist() == r["convex"]
    for name, got in {"lambda": f.lambda_, "loglik": f.loglik, "df": f.df, "bic": f.bic, "cv": f.cv, "cvse": f.cvse, "pen_weight": f.pen_weight, "init": f.init}.items():
        want = (r[name]["values"] if isinstance(r[name], dict) else r[name]) or None
        assert (got is None) == (want is None), name
        if got is not None:
            close(fn, case, name, got, want, 1e-6 if name in ("cvse", "cv", "init", "pen_weight") else PATH)
    scale = np.array([1e8 if c == "big" else 1.0 for c in f.beta.columns])
    for name, got in {"beta": f.beta, "se": f.se}.items():
        want = np.array([np.nan if v in (None, "NaN") else v for v in r[name]["values"]], dtype=float).reshape(got.values.shape)
        assert got.columns == r[name]["columns"] and np.array_equal(np.isnan(got.values), np.isnan(want))
        assert np.nanmax(np.abs(got.values - want) * scale, initial=0) < 1e-7, name
    close(fn, case, "risk", f.predict(P, [1, 4], lambda_=k).values.T.reshape(-1), r["risk"], PATH)
    v = f.logLik(k)
    close(fn, case, "df of logLik", v.df, r["ll_df"], 1e-6)
    close(fn, case, "logLik", float(v), r["logLik"], PATH)
    if r["aic"]:
        close(fn, case, "AIC", f.AIC(), r["aic"], PATH)
    c = f.coef(k)
    assert c.names == r["coef"]["names"]
    reports(f, r)
    same_text(repr(f.summary()), r["summary"])
    d = f.to_frame()
    assert list(d.columns) == list(r["path"]) and d["nonzero"].tolist() == [int(v) for v in r["path"]["nonzero"]]
    assert f.plot("path").texts["subtitle"].get_text() == one(r["subtitle"])


@pytest.mark.parametrize("case", of("coherent"))
def test_cif_coherent_equals_r(case):
    fn, r = "cif_coherent", case["result"]
    f = survx.cif_coherent(*together(case["args"]["models"]), **{**arguments(case["args"], "models", "newdata"), "newdata": P})
    loose = 1e-6 if any(one(s["fn"]) in ("directcif", "fg_path") or "frailty" in one(s["args"]["formula"]) for s in case["args"]["models"]) else 1e-8
    table(fn, case, "estimates", f.estimates, r["estimates"], loose)
    matrix(fn, case, "levels", f.levels, r["levels"], loose)
    close(fn, case, "removed", f.removed, r["removed"], loose)
    if r["kappa"]:
        close(fn, case, "kappa", f.kappa, r["kappa"], loose)
    assert [f.causes.tolist(), f.models, f.tau, f.interval, f.B] == [r["causes"], r["models"], one(r["tau"]), one(r["interval"]), one(r["B"])]
    table(fn, case, "summary", f.summary(), r["summary"], loose)
    reports(f, r)
    text = f.plot(subject=2).texts["subtitle"].get_text()
    assert text.lower().startswith("cumulative incidences made coherent: " + one(r["subtitle"]).lower())


@pytest.mark.parametrize("case", of("bad"))
def test_refused_calls(case):
    refused(lambda: fitted(one(case["args"]["model"]), case["args"]), case)


@pytest.mark.parametrize("case", of("bad_coherent"))
def test_refused_calls_of_cif_coherent(case):
    a = case["args"]
    refused(lambda: survx.cif_coherent(*together(a["models"]), **{**arguments(a, "models", "newdata"), "newdata": DATA[one(a["newdata"])]}), case)


USES = {"anova": lambda f: f.anova(f), "other_times": lambda f: f.predict(P, times=4), "other_cause": lambda f: f.predict(P, 3, cause=2),
        "no_x": lambda f: f.predict(DATA["no_x"], *([1, f.lambda_[0]] if hasattr(f, "lambda_") else []))}


@pytest.mark.parametrize("case", of("use"))
def test_refused_uses(case):
    fn, what = one(case["args"]["model"]), one(case["args"]["what"])
    f = survx.cif_coherent(*together(case["args"]["fit"]), newdata=P, times=3, interval=False) if fn == "cif_coherent" else fitted(fn, case["args"]["fit"])
    for a, b in (("fit@theta", "fit.theta"), ("x@se and print(x)", "fit.se and print(fit)"), ("for a penalised Fine-Gray path", "for fg_path()")):
        case["result"]["message"] = [one(case["result"]["message"]).replace(a, b)]
    refused(lambda: USES[what](f) if what in USES else getattr(f, what)(), case)
