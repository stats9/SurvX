"""parsurv() with every option, for right-censored, delayed-entry and interval-censored times and with frailty, against R (golden/p3.json, written by
tools/export_golden_p3.R)."""
import json
import os
from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

import survx
from test_golden_p0 import close, num, one, value
from test_golden_p1 import column
from test_golden_p2 import RTOL, common, matrix, refused, same_text

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3", Path(__file__).parent / "golden" / "p3.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}, "at": []}
DATA = {k: {c: np.array(v, dtype=bool) if isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
AT = num(DOC["at"])


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(args):
    a = {k: {s: one(f) for s, f in v.items()} if k == "anc" else value(v) for k, v in args.items() if v is not None}
    data = DATA[a.pop("data")]
    if isinstance(a.get("weights"), str):
        a["weights"] = data[a["weights"]]
    return getattr(survx, a.pop("model"))(a.pop("formula"), data, **a)


def four(case, key, got, want):
    # the delta method takes a numerical gradient; the generalized gamma enlarges its rounding, which on Windows differs between R and Python (x87 precision)
    gengamma = value(case["args"].get("baseline")) == "gengamma"
    for k in ("est", "se", "lower", "upper"):
        matrix("parsurv", case, f"{key} {k}", got[k], want[k], 1e-5 if gengamma and k != "est" else 1e-8)


@pytest.mark.parametrize("case", of("par"))
def test_parsurv_equals_r(case):
    r = case["result"]
    f = fitted(case["args"])
    assert isinstance(f, survx.ParSurvFit)
    common("parsurv", case, f)
    assert [f.iterations, f.robust, f.dist, f.scale, f.dist_code, f.aft] == [one(r[k]) for k in ("iterations", "robust", "dist", "scale", "dist_code", "aft")]
    matrix("parsurv", case, "vcov_model", f.vcov_model, r["vcov_model"], RTOL)
    close("parsurv", case, "knots", f.knots, r["knots"])
    new, at = DATA[one(r["newdata"])], [0.5, 2, 5]
    for kind, want in r["predict"].items():
        four(case, kind, f.predict(new, times=at, type=kind, se=True, level=0.9), want)
        assert np.array_equal(f.predict(new, times=at, type=kind).values, f.predict(new, times=at, type=kind, se=True)["est"].values)
    four(case, "quantile", f.predict(new, type="quantile", p=[0.1, 0.5], se=True), r["quantile"])
    matrix("parsurv", case, "mean", f.predict(new, type="mean"), r["mean"], 1e-8)
    four(case, "average", f.predict(new, times=at, se=True, average=True), r["average"])
    matrix("parsurv", case, "own rows", f.predict(times=2), r["own"], RTOL)
    for kind, want in r.get("residuals", {}).items():
        np.testing.assert_allclose(f.residuals(kind), num(want), rtol=1e-8, atol=1e-10)
    if "interval" in r:
        assert f.interval["type"].tolist() == r["interval"]["type"]
    drawn = f.plot()
    matplotlib.pyplot.close("all")
    t, w = drawn.plot_data(), r["curves"]
    fit, gengamma = t["curve"] != "non-parametric", f.dist == "gengamma"
    for k, name in (("time", "time"), ("surv", "value"), ("lower", "lower"), ("upper", "upper")):
        close("parsurv", case, f"curve {k}", t[k][fit], w[name], 1e-5 if gengamma else 1e-8)
    assert list(dict.fromkeys(t["curve"][fit])) == list(dict.fromkeys(w["profile"]))


@pytest.mark.parametrize("case", of("parfrailty"))
def test_parametric_frailty_equals_r(case):
    r = case["result"]
    f = fitted(case["args"])
    assert isinstance(f, survx.FrailtyFit) and f.kind == "parametric"
    common("frailty", case, f)
    close("frailty", case, "theta", [f.theta, f.theta_se, f.loglik0], [*r["theta"], *r["theta_se"], *r["loglik0"]], 1e-6)
    close("frailty", case, "lrt", [f.lrt["statistic"], f.lrt["p.value"]], r["lrt"], 1e-7)
    if not f.boundary:
        matrix("frailty", case, "vcov_full", f.vcov_full, r["vcov_full"], 1e-6)
    assert f.boundary == one(r["boundary"]) and f.cluster == r["cluster"] and f.cluster_var == one(r["cluster_var"])
    assert (f.cluster_index + 1).tolist() == r["cluster_index"]
    clusters = f._clusters(0.9)
    for k, v in r["clusters"].items():
        if clusters[k].dtype.kind != "O":
            close("frailty", case, f"clusters {k}", clusters[k], v, 1e-7)
    new = DATA[one(r["newdata"])]
    for name, want in r["predict"].items():
        kind, of_whom = name.split("_")
        matrix("frailty", case, name, f.predict(new, times=AT, type=kind, frailty=of_whom), want, 1e-7)
    drawn = f.plot(which="survival", newdata=None if f.offset is None else new)
    f.plot()
    matplotlib.pyplot.close("all")
    close("frailty", case, "curves", drawn.plot_data()["surv"], [1, *r["curves"]["conditional"], 1, *r["curves"]["marginal"]], 1e-7)
    assert drawn.texts["subtitle"].get_text() == one(r["curves"]["sub"])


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
    a = {k: v for k, v in case["args"].items() if k not in ("old", "new")}
    f = fitted({"formula": case["args"]["old"], "data": "D", **a}).update(one(case["args"]["new"]))
    assert f.coef().names == case["result"]["coef"]["names"]
    close("parsurv", case, "coefficients", f.coef(), case["result"]["coef"]["values"], 1e-6 if hasattr(f, "theta") else RTOL)
    matrix("parsurv", case, "vcov", f.vcov(), case["result"]["vcov"], 1e-6 if hasattr(f, "theta") else RTOL)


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
    assert len(DOC["cases"]) > 150
