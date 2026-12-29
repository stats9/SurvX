"""predictive_bound() against R (golden/p4_bound.json, written by tools/export_golden_p4_bound.R): levels, calibration curves, bounds, prints, warnings and refused calls;
and the coverage of the bounds on new subjects with a known truth."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column, lines
from test_golden_p3_tests import told

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P4_BOUND", Path(__file__).parent / "golden" / "p4_bound.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
CR = "Event(time, status) ~ x + z"
MODELS = {"csc": lambda d: survx.csc(CR, d), "wb": lambda d: survx.csc(CR, d, baseline="weibull"), "fg": lambda d: survx.fg(CR, d), "fg2": lambda d: survx.fg(CR, d, cause=2),
          "dc": lambda d: survx.directcif(CR, d), "path": lambda d: survx.fg_path(CR, d, select="bic"), "cox": lambda d: survx.cox("Event(time, any) ~ x + z", d),
          "ps": lambda d: survx.parsurv("Event(time, any) ~ x", d), "cens": lambda d: survx.cox("Event(time, cens) ~ x", d), "km": lambda d: survx.km("Event(time, any) ~ 1", d),
          "weighted": lambda d: survx.fg(CR, d, weights=d["w"]), "strata": lambda d: survx.cox("Event(time, any) ~ x + strata(g)", d),
          "frail": lambda d: survx.cox("Event(time, any) ~ x + frailty(g)", d), "cluster": lambda d: survx.csc("Event(time, status) ~ x + cluster(g)", d)}


def of(*fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) in fn]


def make(args):
    a = {k: None if v is None else value(v) for k, v in args.items()}
    train, a["data"] = DATA[a.pop("train", "T")], DATA[a.get("data", "C")]
    for k in ("fit", "survival", "censoring", "incidence"):
        if isinstance(a.get(k), str) and a[k].startswith("m:"):
            a[k] = MODELS[a[k][2:]](train)
    if "seed" in a:
        a["rng"] = a.pop("seed")
    a.setdefault("horizon", 4)
    if a["horizon"] is None or a["horizon"] != a["horizon"]:
        a["horizon"] = None
    return survx.predictive_bound(**a)


@pytest.mark.parametrize("case", of("bound"))
def test_result_equals_r(case):
    r = case["result"]
    f = told(lambda: make(case["args"]), [one(w) for w in r["warnings"]])
    for k, want in r["curves"].items():
        close("predictive_bound", case, f"curves {k}", getattr(f, k), want, 1e-7)
    assert [one(m) for m in r["summary"]["method"]] == list(f.summary()["method"]) and r["summary"]["chosen"] == f.summary()["chosen"].tolist()
    close("predictive_bound", case, "levels", f.beta_all, r["summary"]["beta"], 1e-12)
    close("predictive_bound", case, "bounds", f.bound, r["bound"], 1e-12)
    close("predictive_bound", case, "grid", f.grid, r["grid"], 1e-12)
    close("predictive_bound", case, "predicted", f.predict(DATA["V"]), r["predicted"], 1e-12)
    assert [f.n, f.n_event, f.n_censored] == r["n"] and f.cause == one(r["cause"])
    assert (None if f.split_n is None else list(f.split_n)) == r["split_n"]
    assert [f.survival_source, f.censoring_source] == r["sources"]
    assert lines(repr(f).splitlines()) == lines(r["print"])
    assert set(lines(repr(survx.sx_references(f)).splitlines())) == set(lines(r["references"]))


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    with pytest.raises(survx.SurvXError) as e, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        make(case["args"])
    if one(case["result"]["exact"]):
        assert str(e.value) == one(case["result"]["message"])


def sample(n, seed):
    r = np.random.default_rng(seed)
    x = r.normal(size=n)
    a, b, c = r.exponential(2.5 * np.exp(-0.5 * x)), r.exponential(1 / 0.3, n), r.exponential(1 / 0.15, n)
    time = np.minimum(np.minimum(a, b), c)
    return {"x": x, "time": time, "status": np.where(time == c, 0, np.where(time == a, 1, 2))}, np.where(a < b, a, np.inf)


@pytest.mark.parametrize("method", ["aipcw", "ipcw", "cor"])
def test_coverage_on_new_subjects(method):
    f = survx.predictive_bound(survx.csc("Event(time, status) ~ x", sample(1200, 1)[0]), sample(1200, 2)[0], horizon=6, method=method)
    new, truth = sample(15000, 3)
    assert 0.88 < np.mean(truth >= f.predict(new)) < 0.93


@pytest.mark.parametrize("local", [False, True])
def test_calibration_equals_an_independent_computation(local):
    """The estimating functions of Farina et al. (2026), secs. 3.2-3.4, written with numpy from the predicted curves; local: the outcome model is not the model of the bounds."""
    calib = sample(150, 5)[0]
    train = sample(300, 4)[0]
    fit = survx.csc("Event(time, status) ~ x", train)
    source = sample(300, 6)[0]
    old = survx.csc("Event(time, status) ~ x", {**source, "time": 2 * source["time"], "x": -source["x"]}) if local else fit
    f = survx.predictive_bound(old, calib, horizon=5, beta=np.linspace(0, 1, 21), incidence=fit if local else None)
    u, t, s = f.grid, calib["time"], calib["status"]
    Q = old.predict(calib, u, cause=1).values
    F1, F2 = (fit.predict(calib, u, cause=k).values for k in (1, 2))
    S = np.maximum(1 - F1 - F2, 1e-8)
    k, = survx.km("Event(time, c) ~ 1", {"time": train["time"], "c": (train["status"] == 0).astype(int)}).curves.values()
    G = np.array([1.0, *k["surv"]])[np.searchsorted(k["time"], u, side="right")]
    for j, beta in enumerate(f.beta):
        W, U, C = [], [], []
        for i in range(len(t)):
            hit = np.flatnonzero(Q[i] >= beta)
            il = hit[0] if len(hit) else len(u) - 1
            iy = np.searchsorted(u, t[i], side="right") - 1
            iv = min(il, iy)
            known = iy >= il or s[i] > 0
            xi = 0.0 if iy < il and s[i] == 1 else 1.0
            m = np.clip(1 - (F1[i, il] - F1[i, :iv + 1]) / S[i, :iv + 1], 0, 1)
            jump = np.concatenate([[0], 1 - G[1:iv + 1] / G[:iv]])
            W.append((xi - 0.9) / G[iv] if known else 0.0)
            U.append(W[-1] + (0 if known else (m[iv] - 0.9) / G[iv]) - np.sum((m - 0.9) / G[:iv + 1] * jump))
            C.append(1 - F1[i, il])
        np.testing.assert_allclose([f.mean_ipcw[j], f.mean_aipcw[j], f.coverage_cor[j]], [np.mean(W), np.mean(U), np.mean(C)], atol=1e-12)


def test_methods_and_figure():
    pytest.importorskip("matplotlib").use("Agg")
    f = survx.predictive_bound("Event(time, status) ~ x", sample(400, 7)[0], horizon=4, split=0.5, rng=np.random.default_rng(1))
    assert f.nobs() == f.n == f.split_n[1] and f.formula() == "Event(time, status) ~ x" and len(f.to_frame()) == 201
    p = f.plot(caption=None, chosen=False, reference=False, legend=False)
    assert len(p.plot_data()) == 603
    for generic in ("coef", "vcov", "confint", "logLik", "residuals", "update", "model_matrix", "simulate"):
        with pytest.raises(survx.UndefinedMethodError, match="predictive bound"):
            getattr(f, generic)()
    with pytest.raises(survx.SurvXError, match="assess\\(\\) the model it is built on"):
        survx.assess(f, times=2)
