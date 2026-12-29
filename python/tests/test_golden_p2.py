"""cox() and fg() with every option, shared frailty and tt_effect() against R (golden/p2.json, written by tools/export_golden_p2.R)."""
import json
import os
import warnings
from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

import survx
from survx._models import LogLik
from test_golden_p0 import close, num, one, value
from test_golden_p1 import column, lines, same_table

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P2", Path(__file__).parent / "golden" / "p2.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}, "at": []}
DATA = {k: {c: np.array(v, dtype=bool) if isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
AT = num(DOC["at"])
FUNCTIONS = {"log": np.log, "identity": lambda t: t, "after2": lambda t: t > 2, "log1p": np.log1p, "root": np.sqrt}
RTOL = 1e-9                                   # results of iterative fits
PROFILE = 1e-6                                # variances of the frailty model: numerical second derivatives of the profile likelihood
FLAT = {"cox_one_event"}                      # the likelihood has no maximum: the last iterate depends on the rounding of the compiler


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(args):
    a = {k: v if k == "tt" else value(v) for k, v in args.items() if v is not None}
    data = DATA[a.pop("data")]
    if isinstance(a.get("weights"), str):
        a["weights"] = data[a["weights"]]
    if "tt" in a:
        f = [FUNCTIONS[k] for k in a["tt"]]
        a["tt"] = f[0] if len(f) == 1 else f
    if "seed" in a:
        a.pop("rng")                               # "core" in R: the same draws with that seed
        a["rng"] = a.pop("seed")
    return getattr(survx, a.pop("model", "cox"))(a.pop("formula"), data, **a)


def matrix(fn, case, key, got, want, rtol=RTOL):
    assert got.columns == (want["columns"] or []), key
    if want["names"] is not None:
        assert got.names == ([want["names"]] if isinstance(want["names"], str) else want["names"]), key
    close(fn, case, key, got.values.reshape(-1), want["values"], rtol)


def reworded(text):
    """The words of R that name its own functions."""
    for a, b in (("SurvX::", ""), ("absolute risks with predict(fit, newdata, times, type = \"survival\")", "absolute risks with fit.predict(newdata, times, type=\"survival\")"),
                 ("predict(fit, newdata, times, frailty = \"marginal\")", "fit.predict(newdata, times, frailty=\"marginal\")"),
                 (" (options(survx.frailty_entry = TRUE) switches this check off for validation work only.)", ""), ("predict(fit, newdata, times).", "fit.predict(newdata, times)."), ("predict() and cif_plot() give", "fit.predict() and fit.plot() give"),
                 ("with AIC(fit1, fit2) and check the fit with hazard_plot(fit).", "with fit1.AIC() and fit2.AIC(), and check the fit with fit.plot()."),
                 ("hazard_plot(fit, type = \"survival\")", "fit.plot()"), ("(see cif_plot())", "(see fit.plot())"), ("(check plot(fit)).", "(check fit.plot())."),
                 ("Predictions: predict(fit, newdata, times, type = \"survival\" | \"uncured\" | \"hazard\"), and type = \"cured\".",
                  "Predictions: fit.predict(newdata, times, type=\"survival\" | \"uncured\" | \"hazard\"), and type=\"cured\".")):
        text = text.replace(a, b)
    return text


def same_text(got, want):
    got, want = [s.replace("\u2018", "'").replace("\u2019", "'") for s in lines(got.splitlines())], lines(want)
    assert got == [reworded(s) for s in want]


def same_cells(got, want):
    """A printed matrix: the same names and numbers at the same places; the last digit may differ where the numbers are equal up to rounding."""
    a, b = got.split(), " ".join(want).split("attr(,")[0].replace("NaN", "NA").split()
    return len(a) == len(b) and all(x == y or len(x) == len(y) and abs(float(x) - float(y)) <= 2e-8 * abs(float(y)) for x, y in zip(a, b))


def common(fn, case, f):
    r, RTOL = case["result"], PROFILE if fn == "frailty" else 1e-9
    assert f.coef().names == [*(r["coef"]["names"] or [])]                     # none: an offset alone
    close(fn, case, "coefficients", f.coef(), r["coef"]["values"], RTOL)
    matrix(fn, case, "vcov", f.vcov(), r["vcov"], RTOL)
    matrix(fn, case, "confint", f.confint(level=0.9), r["confint"], RTOL)
    assert f.confint().columns == r["names95"]
    e = survx.estimates(f, level=0.9)
    assert e.names == list(r["estimates"])
    for k, v in r["estimates"].items():
        if e[k].dtype.kind in "OU":
            assert e[k].tolist() == v, k
        else:
            close(fn, case, f"estimates {k}", e[k], v, max(1e-7, RTOL) if k == "p" else RTOL)
    ll = f.logLik()
    assert isinstance(ll, LogLik)
    for k, v in {"loglik": f.loglik, "loglik_null": f.loglik_null, "aic": f.AIC(), "bic": f.BIC()}.items():
        close(fn, case, k, v, r[k], 1e-11)
    assert [f.n, f.nevent, f.nobs(), ll.df, ll.nobs, f.converged, f.flags] == [one(r[k]) for k in ("n", "nevent", "nobs", "df", "bic_nobs", "converged", "flags")]
    assert f.formula() == one(r["formula"])
    assert repr(ll) == one(r["loglik_print"]) and (fn == "frailty" or same_cells(repr(f.vcov()), r["vcov_print"]))
    assert f.strata_levels == r["strata_levels"]
    if r["offset"] is None:
        assert f.offset is None
    else:
        close(fn, case, "offset", f.offset, r["offset"])
    same_text(repr(f), r["print"])
    same_text("\n".join(f._report(0.8, False)), r["print80"])
    same_text(repr(f.summary()), r["summary"])
    assert lines(s for s in repr(survx.sx_references(f)).splitlines() if s) == lines(s for s in r["references"] if s)
    used = survx.methods_used(f).table
    mine, theirs = dict(zip(used["setting"], used["object"])), dict(zip(r["settings"], r["used"]))
    for k in ("SurvX version", "R version", "RNGkind", "rng"):                       # one argument `rng` in place of seed and rng
        theirs.pop(k, None)
    for k in {"weights", "tt"} & set(theirs):                                    # kinds of vectors and functions are written in the words of each language
        assert (mine[k] == "NULL") == (theirs.pop(k) == "NULL")
    theirs["class"] = theirs["class"].replace("SurvX::", "")
    assert {k: mine.get(k) for k in theirs} == theirs


@pytest.mark.parametrize("case", of("cox"))
def test_cox_equals_r(case):
    r = case["result"]
    f = fitted(case["args"])
    assert isinstance(f, survx.CoxFit)
    if one(case["id"]) in FLAT:
        assert f.converged == one(r["converged"]) and f.flags == one(r["flags"])
        close("cox", case, "loglik", f.loglik, r["loglik"])
        return
    common("cox", case, f)
    assert f.iterations == one(r["iterations"]) and f.robust == one(r["robust"])
    matrix("cox", case, "vcov_model", f.vcov_model, r["vcov_model"])
    if "lp" not in r:
        same_table("tt_effect", case, "effect", survx.tt_effect(f), r["effect"])
        same_table("tt_effect", case, "effect at", survx.tt_effect(f, times=[0.5, 3, 20], level=0.8), r["effect_at"])
        return
    new = DATA[one(r["newdata"])]
    close("cox", case, "lp", f.predict(), r["lp"], RTOL)
    close("cox", case, "lp new", f.predict(new), r["lp_new"], RTOL)
    matrix("cox", case, "survival", f.predict(new, times=AT), r["surv"])
    matrix("cox", case, "survival at one time", f.predict(new, times=2), r["one_time"])
    figure = f.plot()
    matplotlib.pyplot.close("all")
    close("cox", case, "average curve", figure.plot_data()["surv"], r["average"], RTOL)
    for kind, want in r.get("residuals", {}).items():
        got = f.residuals(kind)
        if "columns" in want:
            if kind.startswith("dfbeta"):
                assert got.names is None
            else:
                close("cox", case, f"times of {kind}", got.attrs["time"], want["time"])
            matrix("cox", case, kind, got, want, 1e-7)
        else:
            np.testing.assert_allclose(got, num(want["values"]), rtol=1e-8, atol=1e-10)


@pytest.mark.parametrize("case", of("frailty"))
def test_frailty_equals_r(case):
    r = case["result"]
    f = fitted(case["args"])
    assert isinstance(f, survx.FrailtyFit)
    common("frailty", case, f)
    close("frailty", case, "theta", [f.theta, f.theta_se, f.loglik0], [*r["theta"], *r["theta_se"], *r["loglik0"]], PROFILE)
    close("frailty", case, "lrt", [f.lrt["statistic"], f.lrt["p.value"]], r["lrt"], 1e-8)
    if not f.boundary:                                 # at the boundary the row of log(theta) is that of a parameter without information
        matrix("frailty", case, "vcov_full", f.vcov_full, r["vcov_full"], PROFILE)
    assert f.boundary == one(r["boundary"]) and f.cluster == r["cluster"] and f.cluster_var == one(r["cluster_var"])
    assert (f.cluster_index + 1).tolist() == r["cluster_index"]
    same = lambda what, t, want: [close("frailty", case, f"{what} {k}", t[k], v, RTOL) for k, v in want.items() if t[k].dtype.kind != "O"]
    same("baseline", f.basehaz, r["basehaz"])
    same("clusters", f._clusters(0.9), r["clusters"])
    if r["vcov_boot"] if "vcov_boot" in r else False:
        assert f.vcov_boot.attrs["B"] == one(r["boot"])
    for name, want in r["predict"].items():
        kind, of_whom = name.split("_")
        matrix("frailty", case, name, f.predict(DATA[one(r["newdata"])], times=AT, type=kind, frailty=of_whom), want)
    drawn = f.plot(which="survival", newdata=None if f.offset is None else DATA[one(r["newdata"])])
    matplotlib.pyplot.close("all")
    table = drawn.plot_data()
    curve, first = (table["surv"], 1) if f.fg_cause is None else (table["cif"], 0)
    close("frailty", case, "curves", curve, [first, *r["curves"]["conditional"], first, *r["curves"]["marginal"]], RTOL)
    assert drawn.texts["subtitle"].get_text() == one(r["curves"]["sub"])


@pytest.mark.filterwarnings("ignore:.*bootstrap samples:RuntimeWarning")
@pytest.mark.parametrize("case", of("fg"))
def test_fg_equals_r(case):
    r = case["result"]
    f = fitted(case["args"])
    assert isinstance(f, survx.FineGrayFit)
    common("fg", case, f)
    assert [f.iterations, f.variance, f.scan] == [one(r[k]) for k in ("iterations", "variance", "scan")]
    for k in ("vcov_model", "vcov_robust", "vcov_analytic", "vcov_boot"):
        got = getattr(f, k)
        assert (got is None) == (r[k] is None), k
        if got is not None:
            matrix("fg", case, k, got, r[k])
    if f.vcov_boot is not None:
        assert f.vcov_boot.attrs["B"] == one(r["boot"])
    for k in ("cens_levels", "cens_text", "entry_weights", "cens_formula", "trunc_formula"):
        got = getattr(f, k)
        assert got == (r[k] if isinstance(got, list) or r[k] is None else one(r[k])), k
    assert r["cens_group"] is None and f.cens_group is None or f.cens_group.tolist() == r["cens_group"]
    for part in ("cens", "trunc"):
        b, V = getattr(f, f"{part}_coefficients"), getattr(f, f"{part}_vcov")
        assert (b is None) == (r[f"{part}_coefficients"] is None)
        if b is not None:
            assert b.names == [*r[f"{part}_coefficients"]["names"]]
            close("fg", case, part, b, r[f"{part}_coefficients"]["values"], RTOL)
            close("fg", case, f"{part} vcov", V.values.reshape(-1), r[f"{part}_vcov"], RTOL)
    assert (f.trunc_weight is None) == (r["trunc_weight"] is None)
    if f.trunc_weight is not None:
        close("fg", case, "entry weights", f.trunc_weight, r["trunc_weight"], RTOL)
    new = DATA[one(r["newdata"])]
    p = f.predict(new, times=AT, se=True, level=0.9)
    for k in ("cif", "se", "lower", "upper"):
        matrix("fg", case, k, p[k], r["cif"][k], 1e-8)
    assert np.array_equal(p["cif"].values, f.predict(new, times=AT).values)
    matrix("fg", case, "own rows", f.predict(times=[1, 4]), r["own"])
    for kind, want in r["residuals"].items():
        matrix("fg", case, kind, f.residuals(kind), want, 1e-7)


def fits(case):
    more = {k: v for k, v in case["args"].items() if k not in ("formulas", "data")}
    return [fitted({"formula": f, "data": case["args"].get("data", "D"), **more}) for f in case["args"]["formulas"]]


@pytest.mark.parametrize("case", of("anova"))
def test_anova_equals_r(case):
    a, *others = fits(case)
    t = a.anova(*others)
    for k, v in case["result"]["table"].items():
        close("anova", case, k, t[k], v, 1e-7)
    same_text("\n".join(s for s in repr(t).splitlines() if s), [s for s in case["result"]["print"] if s])


@pytest.mark.parametrize("case", of("update"))
def test_update_equals_r(case):
    a = {k: v for k, v in case["args"].items() if k not in ("old", "new")}
    f = fitted({"formula": case["args"]["old"], "data": "D", **a}).update(one(case["args"]["new"]))
    assert f._call[1] == one(case["result"]["written"])
    assert f.coef().names == case["result"]["coef"]["names"]
    close("cox", case, "coefficients", f.coef(), case["result"]["coef"]["values"], RTOL)
    matrix("cox", case, "vcov", f.vcov(), case["result"]["vcov"])


def refused(call, case):
    with pytest.raises(survx.SurvXError) as e, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        call()
    if one(case["result"]["exact"]):
        assert str(e.value) == reworded(one(case["result"]["message"]))


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    refused(lambda: fitted(case["args"]), case)


@pytest.mark.parametrize("case", of("bad_anova"))
def test_refused_tests_of_models(case):
    a, *others = fits(case)
    refused(lambda: a.anova(*others), case)


@pytest.mark.parametrize("case", of("use"))
def test_refused_uses_of_a_fit(case):
    f, a = fitted(case["args"]["fit"]), case["args"]
    more = {k: value(v) for k, v in (a["more"] or {}).items()}
    if a["data"] is not None:
        more["newdata"] = DATA[one(a["data"])]
    name = one(a["call"])
    refused(lambda: survx.tt_effect(f, **more) if name == "tt_effect" else getattr(f, name)(**more), case)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 100
