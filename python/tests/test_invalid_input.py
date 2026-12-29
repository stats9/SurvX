"""Values without a meaning that were once accepted, or refused with a message that did not name the argument (sweep of 2026-12-25,
validation/suite/invalid_inputs.py). Every message names the argument. r/tests/testthat/test-invalid-input.R holds the same cases."""
import re

import numpy as np
import pandas as pd
import pytest

import survx

ONE, TWO = "Event(time, event) ~ x", "Event(time, status) ~ x"


@pytest.fixture(scope="module")
def d():
    r = np.random.default_rng(1)
    n = 120
    x = r.normal(size=n)
    p = 1 / (1 + np.exp(-x))
    return pd.DataFrame({"time": r.exponential(5 * np.exp(-0.5 * x)), "status": r.integers(0, 3, n), "event": r.binomial(1, 0.7, n), "x": x, "z": r.normal(size=n),
                         "g": ["a", "b"] * (n // 2), "risk": p, "y": r.binomial(1, p)})


def risk(d):
    return survx.risk_input(d["risk"].to_numpy(), times=2)


def scored(d):
    return survx.assess(risk(d), time=d["time"], status=d["event"])


CASES = {
    # a value that the core cannot take is refused with the limit
    "cause": (lambda d: survx.gray_test(d["time"], d["status"], d["g"], cause=1e10), "cause must be a whole number"),
    "max_iter": (lambda d: survx.cox(ONE, d, max_iter=1e10), "max_iter must be a whole number"),
    "fg max_iter": (lambda d: survx.fg(TWO, d, max_iter=0), "max_iter must be a whole number, 1 or larger"),
    "df": (lambda d: survx.parsurv(ONE, d, baseline="spline", df=1e10), "df must be a whole number, 1 or larger (at most 10000)"),
    "threads": (lambda d: survx.rforest(ONE, d, ntree=5, threads=1e10, rng=1), "threads must be a whole number, 1 or larger (at most 1024)"),
    "nodedepth": (lambda d: survx.rforest(ONE, d, ntree=5, nodedepth=1e10, rng=1), "nodedepth must be"),
    "nodesize": (lambda d: survx.rforest(ONE, d, ntree=5, nodesize=1e10, rng=1), "nodesize must be"),
    "grid": (lambda d: survx.hazard_np(ONE, d, grid=1e10), "grid must be"),
    "bootstrap": (lambda d: survx.time_effects(survx.cox(ONE, d), bootstrap=1e10, rng=1), "bootstrap must be"),
    "levels": (lambda d: survx.sim_categorical(1e10), "levels must be"),
    "n": (lambda d: survx.sim_surv(n=1e10, causes=dict(baseline="exponential", rate=1), rng=1), "n (one positive whole number, at most 1e8)"),
    # a name that is no column is reported with its argument
    "time column": (lambda d: survx.assess(risk(d), time="zzz", status="event", data=d), "time = 'zzz' is not a column of data"),
    "status column": (lambda d: survx.assess(risk(d), time="time", status="zzz", data=d), "status = 'zzz' is not a column of data"),
    "outcome column": (lambda d: survx.assess(d["risk"].to_numpy(), outcome="zzz", data=d), "outcome = 'zzz' is not a column of data"),
    "outcome, no data": (lambda d: survx.assess(d["risk"].to_numpy(), outcome="zzz"), "outcome = 'zzz' is not a column of data (no data was given)"),
    "roc time": (lambda d: survx.roc_curve("x", time="zzz", status="event", data=d, times=2), "time = 'zzz' is not a column of data"),
    "roc x": (lambda d: survx.roc_curve("zzz", time="time", status="event", data=d, times=2), "x = 'zzz' is not a column of data"),
    "multiclass outcome": (lambda d: survx.roc_multiclass("x", outcome="zzz", data=d), "outcome = 'zzz' is not a column of data"),
    "multiclass bytes": (lambda d: survx.roc_multiclass("x", outcome=b"abc", data=d), "outcome must be"),
    # the evaluators
    "score": (lambda d: survx.assess(risk(d), time=d["time"], status=d["event"], score=np.arange(5.0)), "score must have one value for each of the 120 subjects"),
    "decision time": (lambda d: survx.decision_curve({"m": survx.cox(ONE, d)}, time=d["time"], t=2, data=d), "both time and status"),
    "decision status": (lambda d: survx.decision_curve({"m": survx.cox(ONE, d)}, status=d["event"], t=2, data=d), "both time and status"),
    "cindex times": (lambda d: survx.cindex(survx.cox(ONE, d), newdata=d, times=0), "times must be positive"),
    "auc_t time": (lambda d: survx.auc_t(d["time"][:5], d["event"], d["risk"], 2), "time, status and risk"),
    "auc_t level": (lambda d: survx.auc_t(d["time"], d["event"], d["risk"], 2, se=True, level=5), "level must be"),
    "cif_data level": (lambda d: survx.cif_data(survx.csc(TWO, d), level=5), "level must be"),
    "report width": (lambda d: survx.report(scored(d), "never.html", width=1e10), "width must be"),
    "report height": (lambda d: survx.report(scored(d), "never.html", height=-1), "height must be"),
    # the models
    "csc scale": (lambda d: survx.csc(TWO, d, scale="zzz"), "scale must be"),
    "csc baseline": (lambda d: survx.csc(TWO, d, baseline=lambda t: t), "baseline must be"),
    "constraint": (lambda d: survx.directcif(TWO, d, estimation="weighted", constraint=True), 'constraint = True is used only with estimation = "joint"'),
    "link of a cause not modelled": (lambda d: survx.directcif(TWO, d, estimation="weighted", link=[1, float("nan")]), "link"),
    "knots": (lambda d: survx.parsurv(ONE, d, baseline="spline", knots={}), "knots must be"),
    "ties": (lambda d: survx.cox(ONE, d, ties="zzz"), 'ties must be one of "efron", "breslow"'),
    "depth": (lambda d: survx.model_guide(ONE, d, goal="effect", scan=True, depth="zzz", rng=1), "depth must be one of"),
    "guide cause": (lambda d: survx.model_guide(ONE, d, goal="effect", cause=0), "cause must be"),
    "pseudo_time": (lambda d: survx.rforest(ONE, d, ntree=5, pseudo_time=-1, rng=1), "pseudo_time must be"),
    "rmtl B": (lambda d: survx.rmtl_test("Event(time, status) ~ g", d, tau=[1, 2], B=0, rng=1), "B must be a whole number >= 100"),
    "references": (lambda d: survx.sx_references(["cox", "km"]), "x must be one name"),
    "variable": (lambda d: survx.partial_dependence(survx.rforest(ONE, d, ntree=5, rng=1), np.ones((2, 2))), "variable must be"),
    # tests and designs
    "one group": (lambda d: survx.logrank_test(d["time"], d["event"], np.ones(120)), "group: at least two groups are needed"),
    "one time": (lambda d: survx.logrank_test(d["time"][:1], d["event"], d["g"]), "time, status and group must have the same length"),
    "time matrix": (lambda d: survx.logrank_test(d["time"].to_numpy().reshape(60, 2), d["event"], d["g"]), "time must be"),
    "t1": (lambda d: survx.area_test(d["time"], d["status"], d["g"], t1=1e10, rng=1), "t1 must be earlier than the last observed time"),
    "t2": (lambda d: survx.area_test(d["time"], d["status"], d["g"], t2=0, rng=1), "t2 must be later than t1"),
    "spending_par": (lambda d: survx.gs_design(hr=0.7, k=3, spending="hsd", spending_par=float("nan")), "spending_par"),
    "boundary_par": (lambda d: survx.gs_design(hr=0.7, k=3, boundary="obf", boundary_par=1), "boundary_par"),
    "info2_max": (lambda d: survx.adaptive_analysis(survx.adaptive_design(), p1=0.1, info2=1, theta=0.1, cp=0.8, info2_min=9, info2_max=5), "info2_max is below info2_min"),
    "info1": (lambda d: survx.adaptive_analysis(survx.adaptive_design(), p1=0.1, info1=[1, 2], info2=1), "info1"),
    "est1": (lambda d: survx.adaptive_inference(survx.adaptive_design(), est1=1e10, se1=1), "est1 is too large for se1"),
}


@pytest.mark.parametrize("name", CASES)
def test_the_message_names_the_argument(d, name):
    call, text = CASES[name]
    with pytest.raises(survx.SurvXError, match=re.escape(text)):
        call(d)


def test_the_weights_of_adjusted_risk(d):
    x = survx.adjusted_risk(survx.cox("Event(time, event) ~ g + x", d), d, "g", times=2, method="ipw", ps_formula="g ~ x", B=0)
    assert len(x.weights()) == 120
