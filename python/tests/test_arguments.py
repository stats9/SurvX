"""Every argument of every public function and of every method of a result, replaced by values that have no meaning, one at a time, starting from a
valid call (the counterpart of validation/suite/arguments.R): the value is refused with an error of the package, never by an internal error and
never accepted without a message. ACCEPTED lists the values that are valid although they are in the list of bad ones, with the reason."""
import contextlib
import functools
import inspect
import io
import os
import tempfile
import warnings

import numpy as np
import pandas as pd
import pytest

import survx
from survx import SurvXError
from survx._plot._figure import COMMON
from survx._result import GENERICS

pytest.importorskip("matplotlib").use("Agg")

NAN, INF = float("nan"), float("inf")
BAD = {"None": None, "nan": NAN, "-1": -1, "0": 0, "2.5": 2.5, "inf": INF, "-inf": -INF, "text": "zzz", "empty text": "", "vector": [1, 2, 3], "[]": [], "{}": {},
       "True": True, "empty frame": pd.DataFrame(), "object": object(), "category": pd.Categorical(["a"]), "nan vector": np.full(3, NAN)}
TEXTS = {"None", "text", "empty text", "True"}
TIMES = {"0", "2.5", "vector"}
# argument -> (values, reason); "function.argument" for one function only
def _design():
    return survx.gs_design(hr=0.7, k=3)


SIZES = {
    "survival": ({"2.5"}, "a hazard rate"), "accrual": ({"0", "2.5"}, "a length of time"), "followup": ({"0", "2.5"}, "a length of time"), "loss": ({"0", "2.5"}, "a hazard rate"),
    "power_surv.n": ({"2.5", "vector"}, "numbers of subjects"), "events": ({"2.5", "vector"}, "numbers of events"), "events2": ({"2.5", "vector"}, "numbers of events"), "ratio": ({"2.5"}, "an allocation ratio"),
    **{f"{f}.hr": ({"2.5"}, "a hazard ratio") for f in ("sample_size_surv", "power_surv", "cond_power", "curtail_bounds")},
    "cond_error.p1": ({"0"}, "a p-value"), "adaptive_crp.z": ({"-1", "0", "2.5"}, "a statistic"), "adaptive_crp.hr": ({"2.5"}, "a hazard ratio"),
    "cp_futility.hr": ({"2.5", "vector"}, "hazard ratios"), "adaptive_analysis.theta": ({"-1", "0", "2.5", "vector"}, "effects"), "info2": ({"2.5", "vector"}, "information"),
    **{a: ({"2.5"}, "information") for a in ("info1", "info2_min", "info2_max")}, **{a: ({"2.5"}, "a standard error") for a in ("se1", "se2")},
    "est1": ({"-1", "0", "2.5", "vector"}, "an estimate"), "est2": ({"-1", "0", "2.5"}, "an estimate"),
    **{f"adaptive_plot.{a}": ({"vector"} | ({"2.5"} if a == "lwd" else {"0", "empty text"}), "one for each curve") for a in ("lwd", "marker")},
    **{f"{f}.z": ({"-1", "0", "2.5", "vector"}, "statistics") for f in ("cond_power", "gs_monitor", "gs_rci", "gs_derived")},
}
ACCEPTED = {
    "sim_normal.mean": ({"-1", "2.5"}, "a mean"), "sd": ({"2.5"}, "a standard deviation"), **{f"{f}.coef": ({"-1", "0", "2.5", "vector"}, "log ratios, compared with the formula when the data are drawn")
                                                                                                for f in ("sim_binary", "cens_dependent")},
    "sim_uniform.min": ({"-1"}, "a limit"), "cens_uniform.min": ({"2.5"}, "a limit"), "max": ({"2.5"}, "a limit"), "sim_fixed.values": ({"vector", "category"}, "values of a covariate"),
    "cens_administrative.time": ({"2.5"}, "a time"), "cens_exponential.rate": ({"2.5"}, "a rate"), "cens_informative.rate": ({"2.5"}, "a rate"), "shape": ({"2.5"}, "a shape"),
    "cens_weibull.scale": ({"2.5"}, "a scale"), "strength": ({"-1", "0", "2.5"}, "an exponent"), "sim_trial.count": ({"text"}, "a cause, compared with the causes by sim_surv()"),
    "sim_trial.treatment": ({"text"}, "a covariate, compared with the data by sim_surv()"), "cor": ({"0"}, "no correlation"), "tmax": ({"2.5"}, "a time"), "sim_study.file": ({"text"}, "a file name"), "expand_scenarios.fixed": ({"{}"}, "nothing fixed"),
    **SIZES,
    **{a: (TEXTS, "a text of the figure, None removes it, True keeps the text of the package") for a in ("title", "subtitle", "xlab", "ylab", "caption")},
    "adjusted_risk.trim": ({"0"}, "no truncation"), "B": ({"0"}, "no resampling"), "rng": ({"0"}, "a seed"), "max_iter": ({"0"}, "no iteration: reported as not converged"),
    "times": (TIMES, "times"), "predict.times": (TIMES | {"inf"}, "the value after the last event time"), "mark_times": (TIMES | {"[]"}, "times, or none"),
    "t": ({"2.5"}, "a time"), "t0": ({"2.5"}, "a time"), "t1": ({"0", "2.5"}, "a time"), "t2": ({"2.5"}, "a time"), "tau": ({"2.5"}, "a time"),
    "rmtl.tau": ({"2.5", "vector"}, "times"), "rho": ({"-1", "2.5"}, "the exponent of the weights"), "parm": ({"-1", "0", "vector"}, "positions of coefficients"),
    "bw": ({"2.5"}, "a bandwidth"), "hazard_plot.cause_names": ({"text", "empty text"}, "the name of the only cause"),
    "fg.max_iter": (set(), "at least one iteration"), "knots": ({"-1", "0", "2.5", "vector"}, "no effect unless the baseline is a spline, as the help states"),
    "cuts": ({"-1", "0", "2.5", "vector"}, "no effect unless the baseline is piecewise, as the help states"),
    "directcif.link": ({"0", "2.5"}, "the parameter of the generalized odds link, 0 is proportional hazards"),
    "labels": ({"text", "empty text", "category"}, "the name of the only curve"), "alpha": ({"0"}, "transparent"), "marker": ({"0", "empty text"}, "markers of matplotlib"),
    "lwd": ({"2.5"}, "a width"), "legend": ({"{}"}, "no option changed"), "style": ({"{}"}, "no setting changed"),
    "xticks": ({"vector", "[]", "{}"}, "positions, or none"), "yticks": ({"vector", "[]", "{}"}, "positions, or none"),
    "landmarks": (TIMES, "landmark times"), "horizon": ({"2.5"}, "a time"), "landmark": ({"0", "2.5"}, "a landmark time"),
    "assess.thresholds": ({"0"}, "a threshold"), "compare_models.folds": ({"0"}, "no cross-validation"), "sx_model.name": ({"text"}, "a name"), "report.file": ({"text"}, "a file name"),
    "report.width": ({"2.5"}, "inches"), "report.height": ({"2.5"}, "inches"), "model_guide.folds": ({"0"}, "no cross-validation"), "term_value.folds": ({"0"}, "no cross-validation"), "change": ({"0"}, "the first change"), "assess.folds": ({"0"}, "no effect unless the validation is cv, as the help states"), "which": ({"0"}, "the first landmark"),
    "cifreg_binom.time": ({"2.5", "vector"}, "a time, or increasing times with exposure"), "decision_curve.thresholds": ({"0"}, "a threshold"), "risk_input.label": ({"text"}, "a name"),
    "predictive_bound.censoring": ({"None"}, "Kaplan-Meier, as in R"),
    "roc_curve.cutoff": ({"None", "[]"}, "no threshold is chosen"), "ratio": ({"2.5"}, "a ratio of numbers"), "b": ({"2.5"}, "a ratio of standard deviations"),
    "b_null": ({"2.5"}, "a ratio of standard deviations"),
    "assess_register.class_": ({"text"}, "the name of a class"), "assess_unregister.class_": ({"text"}, "the name of a class, registered below"),
    "fg_path.gamma": ({"-1", "0", "2.5"}, "no effect unless the penalty is SCAD or MCP, as the help states"), "fg_path.nu": ({"2.5"}, "an exponent"),
    "fg_path.lambda_": ({"0", "2.5", "vector"}, "values of the penalty, 0 is no penalty"), "nkeep": ({"0"}, "no path kept"), "cum_resid_test.max_grid_t": ({"0"}, "no effect unless the type is omnibus, as the help states"), "cif_coherent.interval": ({"True"}, "intervals are possible with these models"),
    "nsplit": ({"0"}, "all cut points"), "ntime": ({"None"}, "every event time"), "pseudo_time": ({"2.5", "vector"}, "times"), "hide": ({"[]"}, "nothing is left out"),
    "plot.rows": ({"0", "vector"}, "row numbers"), "max_depth": ({"0"}, "the root only"), "average_effect.subset": ({"vector"}, "row numbers"),"causal_forest.horizon": ({"2.5"}, "a time"), "breaks": ({"2.5", "vector"}, "times"), "max_rows": ({"2.5", "inf"}, "a limit, or none"),
    "sx_references.x": (set(BAD) - {"text", "empty text"}, "any object: the print says that no references are stored for it")}


@pytest.fixture(autouse=True)
def folder(tmp_path, monkeypatch):
    """A file name that is accepted is written in a temporary folder."""
    monkeypatch.chdir(tmp_path)


@pytest.fixture(scope="module", autouse=True)
def _register_left_as_found():
    before = set(survx.assess_registered())
    yield
    for name in set(survx.assess_registered()) - before:
        survx.assess_unregister(name)


@pytest.fixture(scope="module")
def data():
    g = np.random.default_rng(1)
    n = 120
    x, z = g.normal(size=n), g.normal(size=n)
    a, b, c = g.exponential(3 * np.exp(-0.4 * x)), g.exponential(5, size=n), g.uniform(1, 8, n)
    time = np.minimum(np.minimum(a, b), c)
    status = np.where(time == c, 0, np.where(time == a, 1, 2))
    return pd.DataFrame({"time": time, "status": status, "event": (status == 1).astype(int), "x": x, "z": z, "g": np.where(np.arange(n) % 2 == 0, "a", "b"),
                         "id": np.arange(n) % 20, "left": np.floor(time), "right": np.floor(time) + 1, "risk": 1 / (1 + np.exp(-x))})


ONE, TWO = "Event(time, event) ~ x + z", "Event(time, status) ~ x + z"
WEIBULL = dict(baseline="weibull", rate=0.2, shape=1.2, formula="~ x", coef=0.5)
CALLS = {
    "sim_normal": lambda d: {}, "sim_binary": lambda d: dict(p=0.3, formula="~ x", coef=0.4), "sim_uniform": lambda d: {}, "sim_categorical": lambda d: dict(levels=["a", "b"], prob=[0.4, 0.6]),
    "sim_fixed": lambda d: dict(values=[1, 2, 3]), "cens_administrative": lambda d: dict(time=2), "cens_exponential": lambda d: dict(rate=1), "cens_weibull": lambda d: dict(shape=1, scale=2),
    "cens_uniform": lambda d: dict(min=0, max=3), "cens_informative": lambda d: dict(rate=1), "cens_dependent": lambda d: dict(formula="~ x", coef=0.5, rate=1),
    "sim_trial": lambda d: dict(accrual=2, followup=3, events=[10, 20]), "sim_look": lambda d: dict(x=_trial(), look=1), "sim_describe": lambda d: dict(x=_simulated()),
    "sim_surv": lambda d: dict(n=40, covariates=dict(x=survx.sim_normal()), causes=WEIBULL, censoring=survx.cens_exponential(0.1), tau=8, rng=1),
    "expand_scenarios": lambda d: dict(n=[50, 100], causes=[WEIBULL]), "sim_study": lambda d: dict(scenarios=_scenario(), methods=dict(cox=dict(fit="cox", formula="Event(time, status) ~ x")), nrep=2, rng=1),
    "Event": lambda d: dict(time=d.time, status=d.status), "Interval": lambda d: dict(left=d.left, right=d.right),
    "km": lambda d: dict(formula="Event(time, event) ~ g", data=d), "aj": lambda d: dict(formula="Event(time, status) ~ g", data=d),
    "area_test": lambda d: dict(time=d.time, status=d.status, group=d.g, B=20, rng=1), "pepe_mori_test": lambda d: dict(time=d.time, status=d.status, group=d.g),
    "fixed_time_test": lambda d: dict(time=d.time, status=d.status, group=d.g, t0=2), "logrank_test": lambda d: dict(time=d.time, status=d.event, group=d.g),
    "gray_test": lambda d: dict(time=d.time, status=d.status, group=d.g), "rmst": lambda d: dict(time=d.time, status=d.event, tau=2),
    "rmtl": lambda d: dict(formula="Event(time, status) ~ g", data=d, tau=3), "rmtl_test": lambda d: dict(formula="Event(time, status) ~ g", data=d, tau=3, B=20, rng=1),
    "turnbull": lambda d: dict(formula="Interval(left, right) ~ g", data=d, B=10, rng=1), "cox": lambda d: dict(formula=ONE, data=d),
    "fg": lambda d: dict(formula=TWO, data=d), "parsurv": lambda d: dict(formula=ONE, data=d), "csc": lambda d: dict(formula=TWO, data=d),
    "directcif": lambda d: dict(formula=TWO, data=d), "cure": lambda d: dict(formula=ONE, data=d), "hazard_np": lambda d: dict(formula="Event(time, status) ~ g", data=d),
    "hazard_plot": lambda d: dict(x=survx.parsurv(ONE, d)), "cif_data": lambda d: dict(x=survx.csc(TWO, d), times=[1.0, 2.0], B=5, rng=1),
    "cifreg_binom": lambda d: dict(formula=TWO, data=d, time=3, exposure="g"),
    "cif_plot": lambda d: dict(x=survx.directcif(TWO, d), times=[1.0, 2.0], cause=1),
    "pseudo_glm": lambda d: dict(formula=TWO, data=d, times=3), "fg_path": lambda d: dict(formula=TWO, data=d, nlambda=5, rng=1, folds=3),
    "cif_coherent": lambda d: dict(newdata=d[:3], times=[1, 3], B=100, rng=1),
    "dist_plot": lambda d: dict(x="Event(time, status) ~ g", data=d),
    "ph_test": lambda d: dict(fit=survx.csc(TWO, d)), "link_test": lambda d: dict(fit=survx.directcif(TWO, d, link="GOR", estimation="weighted")),
    "cum_resid_test": lambda d: dict(fit=survx.directcif(TWO, d, estimation="weighted"), B=100, rng=1),
    "brier_score": lambda d: dict(time=d.time, status=d.event, risk=d.risk, t=2), "auc_t": lambda d: dict(time=d.time, status=d.event, risk=d.risk, t=2),
    "calibration": lambda d: dict(time=d.time, status=d.event, risk=d.risk, t=2),
    "cindex": lambda d: dict(object=d.risk, time=d.time, status=d.event), "decision_curve": lambda d: dict(risks=d.risk, time=d.time, status=d.event, t=2),
    "risk_input": lambda d: dict(risk=d.risk, times=2), "assess_register": lambda d: dict(class_="Toy", predict=lambda object, newdata: None, replace=True),
    "assess_unregister": lambda d: dict(class_=_toy()), "assess_registered": lambda d: dict(),
    "landmark": lambda d: dict(formula=TWO, data=d, model="fg", landmarks=[0, 1], horizon=2), "assess": lambda d: dict(x=survx.fg(TWO, d), times=2, data=d, B=20, rng=1),
    "rforest": lambda d: dict(formula=ONE, data=d, ntree=20, rng=1), "importance": lambda d: dict(object=_forest(d)), "min_depth": lambda d: dict(object=_forest(d)),
    "partial_dependence": lambda d: dict(object=_forest(d), variable="z"), "proximity": lambda d: dict(object=_forest(d)),
    "forest_tree": lambda d: dict(object=_forest(d)), "representative_tree": lambda d: dict(object=_forest(d)), "average_effect": lambda d: dict(object=_effects()),
    "causal_forest": lambda d: dict(formula="Event(time, event) ~ x + z", data=d, treatment="g", horizon=1, ntree=60, nuisance_trees=50, rng=1),
    "model_guide": lambda d: dict(formula="Event(time, event) ~ x + z", data=d, goal="extrapolation", horizon=20, times=1),
    "term_value": lambda d: dict(fit=survx.cox("Event(time, event) ~ x + z", d), folds=3, rng=1, times=1),
    "separable_effects": lambda d: dict(formula=TWO, data=d, treatment="g", breaks=[0, 0.5, 1, 1.5, 2, 3], B=20, rng=1),
    "adjusted_risk": lambda d: dict(fit=survx.cox("Event(time, event) ~ g + z", d), data=d, treatment="g", times=2, B=20, rng=1),
    "time_effects": lambda d: dict(fit=survx.cox(ONE, d), bootstrap=20, rng=1), "sx_model": lambda d: dict(model="fg"), "compare_models": lambda d: dict(formula=TWO, data=d, models=[survx.sx_model("fg")], times=[1, 2], folds=2, rng=1),
    "model_scan": lambda d: dict(formula=TWO, data=d, families="fg", folds=2, rng=1), "report": lambda d: dict(x=_scan(d), file=os.path.join(tempfile.gettempdir(), "survx_report.html")),
    "roc_curve": lambda d: dict(x=d.risk, time=d.time, status=d.event, times=2),
    "roc_compare": lambda d: dict(a=survx.roc_curve(d.risk, d.time, d.event, times=2), b=survx.roc_curve(d.z, d.time, d.event, times=2)),
    "roc_multiclass": lambda d: dict(x=d.risk, outcome=d.status, B=100, rng=1), "roc_power": lambda d: dict(auc=0.7, cases=50),
    "gs_design": lambda d: dict(hr=0.7, k=3), "cond_power": lambda d: dict(z=1.2, events=131, events_final=263, hr=0.7), "curtail_bounds": lambda d: dict(events=131, events_final=263, hr=0.7),
    "adaptive_design": lambda d: {}, "cond_error": lambda d: dict(design=survx.adaptive_design(), p1=0.1), "adaptive_crp": lambda d: dict(design=_design(), z=1),
    "adaptive_analysis": lambda d: dict(design=survx.adaptive_design(), p1=0.1, info1=10, info2=10, theta=0.2, cp=0.8, info2_max=60),
    "cp_futility": lambda d: dict(design=survx.adaptive_design(), cp0=0.2, hr=0.7, events2=100), "adaptive_inference": lambda d: dict(design=survx.adaptive_design(), est1=0.3, se1=0.2, est2=0.4, se2=0.2),
    "adaptive_logrank": lambda d: dict(lr=[1, 2], events=[40, 80], design=survx.adaptive_design()),
    "adaptive_plot": lambda d: dict(x=survx.adaptive_inference(survx.adaptive_design(), est1=0.3, se1=0.2, est2=0.4, se2=0.2)),
    "gs_monitor": lambda d: dict(design=_design(), z=[1.1, 2]), "gs_rci": lambda d: dict(design=_design(), z=[1.1, 2]), "gs_derived": lambda d: dict(design=_design(), z=[1.1, 2], hr=0.7, alpha=0.02, beta=0.1),
    "monitor_plot": lambda d: dict(x=survx.gs_rci(_design(), z=[1.1, 2])),
    "sample_size_surv": lambda d: dict(hr=0.7, accrual=1, followup=2, survival=0.2), "power_surv": lambda d: dict(n=300, hr=0.7, accrual=1, followup=2, survival=0.2),
    "predictive_bound": lambda d: dict(fit=survx.csc(TWO, d.iloc[:60]), data=d.iloc[60:], horizon=2),
    "roc_reg": lambda d: dict(formula="x ~ z", data=d, outcome="event", B=100, rng=1),
    "tt_effect": lambda d: dict(fit=survx.cox("Event(time, event) ~ x + tt(x)", d, tt=np.log), times=1),
    "estimates": lambda d: dict(object=survx.cox(ONE, d)), "methods_used": lambda d: dict(x=survx.cox(ONE, d)), "sx_references": lambda d: dict(x="cox")}
FITS = {
    "simulated": lambda d: _simulated(), "description": lambda d: survx.sim_describe(_simulated()),
    "study": lambda d: survx.sim_study(_scenario(), dict(cox=dict(fit="cox", formula="Event(time, status) ~ x"), breslow=dict(fit="cox", formula="Event(time, status) ~ x", ties="breslow")), nrep=5, rng=1),
    "km": lambda d: survx.km("Event(time, event) ~ g", d), "aj": lambda d: survx.aj("Event(time, status) ~ g", d),
    "rmtl": lambda d: survx.rmtl("Event(time, status) ~ g", d, tau=3), "turnbull": lambda d: survx.turnbull("Interval(left, right) ~ g", d, B=10, rng=1),
    "cox": lambda d: survx.cox(ONE, d), "cox_frailty": lambda d: survx.cox("Event(time, event) ~ x + frailty(id)", d), "fg": lambda d: survx.fg(TWO, d),
    "fg_frailty": lambda d: survx.fg("Event(time, status) ~ x + frailty(id)", d), "parsurv": lambda d: survx.parsurv(ONE, d),
    "par_frailty": lambda d: survx.parsurv("Event(time, event) ~ x + frailty(id)", d), "csc": lambda d: survx.csc(TWO, d),
    "csc_par": lambda d: survx.csc(TWO, d, baseline="weibull"), "direct": lambda d: survx.directcif(TWO, d),
    "direct_weighted": lambda d: survx.directcif(TWO, d, estimation="weighted"), "direct_constrained": lambda d: survx.directcif(TWO, d, estimation="constrained", cond="weibull"),
    "cure": lambda d: survx.cure(ONE, d, cure="~ z"), "binreg": lambda d: survx.cifreg_binom(TWO, d, time=3), "binjoint": lambda d: survx.cifreg_binom("Event(time, status) ~ x", d, time=[2, 3], exposure="g"),
    "hazard": lambda d: survx.hazard_np("Event(time, status) ~ g", d), "test": lambda d: survx.logrank_test(d.time, d.event, d.g), "summary": lambda d: survx.cox(ONE, d).summary(),
    "pseudo": lambda d: survx.pseudo_glm(TWO, d, times=3), "fg_path": lambda d: survx.fg_path(TWO, d, nlambda=5, rng=1, folds=3),
    "ph_test": lambda d: survx.ph_test(survx.csc(TWO, d)), "link_test": lambda d: survx.link_test(survx.directcif(TWO, d, link="GOR", estimation="weighted")),
    "cindex": lambda d: survx.cindex(d.risk, d.time, d.event), "decision_curve": lambda d: survx.decision_curve(d.risk, d.time, d.event, t=2),
    "landmark": lambda d: survx.landmark("Event(time, status) ~ g", d, landmarks=[0, 1], horizon=2), "super_fg": lambda d: survx.landmark(TWO, d, model="fg", landmarks=[0, 1], horizon=2),
    "super_csc": lambda d: survx.landmark(TWO, d, model="csc", landmarks=[0, 1], horizon=2), "super_binom": lambda d: survx.landmark(TWO, d, model="binom", landmarks=[0, 1], horizon=2),
    "assess": lambda d: survx.assess(survx.fg(TWO, d), times=[1, 2]), "compare_models": lambda d: survx.compare_models(TWO, d, [survx.sx_model("fg")], times=[1, 2], folds=0),
    "model_scan": lambda d: _scan(d), "time_effects": lambda d: survx.time_effects(survx.csc(TWO, d), screen="all"),
    "forest": lambda d: _forest(d), "forest_numbers": lambda d: survx.rforest("z ~ x + g", d, ntree=60, rng=1), "forest_classes": lambda d: survx.rforest("g ~ x + z", d, ntree=60, rng=1), "importance": lambda d: survx.importance(_forest(d)),
    "min_depth": lambda d: survx.min_depth(_forest(d)), "partial": lambda d: survx.partial_dependence(_forest(d), "z", ice=True),
    "forest_tree": lambda d: survx.forest_tree(_forest(d)), "representative_tree": lambda d: survx.representative_tree(_forest(d)), "causal_forest": lambda d: _effects(),
    "model_guide": lambda d: survx.model_guide("Event(time, event) ~ x + z", d, goal="extrapolation", horizon=20),
    "term_value": lambda d: survx.term_value(survx.cox("Event(time, event) ~ x + z", d), folds=3, rng=1, times=1, B=20),
    "separable": lambda d: survx.separable_effects("Event(time, status) ~ z", d, "g", breaks=[0, 0.5, 1, 1.5, 2, 3], method="all", B=20, rng=1),
    "adjusted_risk": lambda d: survx.adjusted_risk(survx.cox("Event(time, event) ~ g + z", d), d, "g", times=2, method="both", B=0),
    "roc": lambda d: survx.roc_curve(d.risk, d.time, d.event, times=[1, 2]), "roc_binary": lambda d: survx.roc_curve(d.risk, outcome=d.event),
    "bound": lambda d: survx.predictive_bound(survx.csc(TWO, d.iloc[:60]), d.iloc[60:], horizon=2),
    "roc_reg": lambda d: survx.roc_reg("x ~ z", d, outcome="event", B=100, rng=1), "roc_multiclass": lambda d: survx.roc_multiclass(d.risk, d.status, B=100, rng=1),
    "adaptive_design": lambda d: survx.adaptive_design(futility=0.5), "adaptive_analysis": lambda d: survx.adaptive_analysis(survx.adaptive_design(), p1=0.1, events1=50, events2=60, hr=0.7),
    "gs_design": lambda d: _design(), "roc_power": lambda d: survx.roc_power(auc=0.7, cases=50), "sample_size": lambda d: survx.sample_size_surv(hr=0.7, accrual=1, followup=2, survival=0.2),
    "risk_input": lambda d: survx.risk_input(d.risk, 2), "cum_resid": lambda d: survx.cum_resid_test(survx.directcif(TWO, d, estimation="weighted"), B=100, rng=1), "coherent": lambda d: survx.cif_coherent(survx.fg(TWO, d), survx.fg(TWO, d, cause=2), newdata=d[:3], times=[1, 3], B=100, rng=1)}


def _simulated():
    return survx.sim_surv(n=40, covariates=dict(x=survx.sim_normal()), causes=WEIBULL, censoring=survx.cens_exponential(0.1), rng=1)


def _trial():
    return survx.sim_surv(n=40, causes=dict(baseline="exponential", rate=0.5), trial=survx.sim_trial(accrual=2, followup=3, events=[10, 20]), rng=1)


def _scenario():
    return dict(one=dict(n=50, covariates=dict(x=survx.sim_normal()), causes=WEIBULL, censoring=survx.cens_exponential(0.1)))


def _raw():
    return data.__wrapped__() if hasattr(data, "__wrapped__") else data.__pytest_wrapped__.obj()


@functools.lru_cache(1)
def _grown():
    return survx.rforest(TWO, _raw(), ntree=60, rng=1)


def _forest(d):
    return _grown()


@functools.lru_cache(1)
def _effects():
    return survx.causal_forest("Event(time, event) ~ x + z", _raw(), "g", horizon=1, ntree=60, nuisance_trees=50, rng=1)


def _scan(d):
    return survx.model_scan(TWO, d, families="fg", folds=2, rng=1)


def _toy():
    for name in ("Toy", "zzz"):
        survx.assess_register(name, lambda object, newdata: None, replace=True)
    return "Toy"


def outcome(f, kw):
    import matplotlib.pyplot as plt
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            repr(f(**kw))
        except SurvXError:
            return "refused"
        except Exception as e:
            return f"internal error: {type(e).__name__}: {e}"
        finally:
            plt.close("all")
    return "accepted"


def sweep(name, f, base, skip=()):
    """The arguments that failed: an internal error, or a value accepted without a reason in ACCEPTED."""
    assert outcome(f, base) == "accepted", f"{name}: the valid call"
    wrong = []
    for a, p in inspect.signature(f).parameters.items():
        if a == "self" or a in skip or p.kind in (p.VAR_KEYWORD, p.VAR_POSITIONAL):
            continue
        flag = isinstance(p.default, bool) or a == "conf_int"
        fine = ACCEPTED.get(f"{name.split('.')[-1]}.{a}", ACCEPTED.get(a, (set(),)))[0] | ({"True"} if flag else set())
        for k, v in BAD.items():
            if v is p.default or (type(v) is type(p.default) and not isinstance(v, (np.ndarray, pd.DataFrame)) and v == p.default) or k in fine:
                continue
            got = outcome(f, {**base, a: v})
            if got != "refused":
                wrong.append(f"{name}({a} = {k}): {got}")
    return wrong


def test_every_public_function_has_a_valid_call_here():
    names = {n for n in survx.__all__ if getattr(getattr(survx, n), "__survx_r_name__", None)}
    assert names <= set(CALLS)


@pytest.mark.parametrize("name", CALLS)
def test_functions_refuse_values_without_a_meaning(data, name):
    f = getattr(survx, name)
    if name == "cif_coherent":                                     # its models come before the named arguments
        f = functools.partial(f, survx.fg(TWO, data), survx.fg(TWO, data, cause=2))
    assert sweep(name, f, CALLS[name](data)) == []


def test_the_model_of_one_cause_refuses_values_without_a_meaning(data):
    assert [k for k in sweep("cifreg_binom", survx.cifreg_binom, dict(formula=TWO, data=data, time=3)) if "threads" not in k] == []


def test_standardised_risks_of_the_joint_model_refuse_values_without_a_meaning(data):
    fit = survx.cifreg_binom("Event(time, status) ~ x", data, time=[2, 3], exposure="g")
    assert sweep("adjusted_risk", survx.adjusted_risk, dict(fit=fit, data=data, treatment="g", cause=2, B=0)) == []


@pytest.mark.parametrize("name", FITS)
def test_methods_refuse_values_without_a_meaning(data, name):
    fit, wrong = FITS[name](data), []
    for method in GENERICS.values():
        f = getattr(fit, method)
        if getattr(f, "__survx_undefined__", False):
            with pytest.raises(SurvXError):
                f()
            continue
        if method == "residuals" and name in ("forest", "forest_classes"):              # numbers only
            assert outcome(f, {}) == "refused"
            continue
        if method == "anova":                                      # compares models: refused without another one
            assert outcome(f, {}) == "refused"
            continue
        base = {"times": 3 if name in ("binreg", "binjoint", "pseudo") else [1, 2]} if method == "predict" and name not in ("super_binom", "roc_reg", "bound", "causal_forest") else {}
        if method == "predict" and name.startswith("super"):
            base["landmark"] = 1
        if method == "predict" and "coef" in dir(fit) and name not in ("km", "aj", "turnbull", "landmark"):
            base["newdata"] = data.iloc[:3]
        if method == "simulate" and name == "direct_weighted":     # one cause only: refused with the reason
            assert outcome(f, {"newdata": data.iloc[:3], "rng": 1}) == "refused"
            continue
        if method == "simulate":
            base = {"newdata": data.iloc[:3], "rng": 1}
        # the arguments common to every figure pass through the same code: checked once, on two figures
        wrong += sweep(f"{name}.{method}", f, base, COMMON if method == "plot" and name not in ("km", "cox") else ())
    assert wrong == []


@pytest.mark.parametrize("column, value, functions", [
    ("time", -1.0, "all"), ("time", INF, "all"), ("time", "text", "all"), ("x", INF, "models"), ("x", "dates", "models"), ("x", "complex", "models"), ("event", 2.5, "one"),
    ("event", 0, "one"), ("status", 2.5, "two"), ("status", 0, "two"), ("status", -1, "two")])
def test_data_without_a_meaning_are_refused(data, column, value, functions):
    d = data.copy()
    if value == "text":
        d[column] = [str(v) for v in d[column]]
    elif value == "dates":
        d[column] = pd.date_range("2020-01-01", periods=len(d))
    elif value == "complex":
        d[column] = d[column] + 1j
    elif value == 0:
        d[column] = 0
    else:
        d[column] = d[column].astype(float)
        d.loc[2, column] = value
    fits = {"one": [lambda: survx.cox(ONE, d), lambda: survx.parsurv(ONE, d), lambda: survx.cure(ONE, d, cure="~ z")], "two": [lambda: survx.fg(TWO, d), lambda: survx.csc(TWO, d), lambda: survx.directcif(TWO, d), lambda: survx.directcif(TWO, d, estimation="weighted"), lambda: survx.cifreg_binom(TWO, d, time=3), lambda: survx.pseudo_glm(TWO, d, times=3), lambda: survx.fg_path(TWO, d, select="none", nlambda=3)]}
    calls = fits["one"] + fits["two"] if functions in ("models", "all") else fits[functions]
    if functions == "all":
        calls += [lambda: survx.km("Event(time, event) ~ g", d), lambda: survx.aj("Event(time, status) ~ g", d)]
    for f in calls:
        assert outcome(f, {}) == "refused"


@pytest.mark.parametrize("name", ["cox", "fg", "parsurv", "csc", "csc_par", "direct", "direct_weighted", "direct_constrained", "cure", "fg_path"])
def test_new_data_without_a_meaning_are_refused(data, name):
    fit, new = FITS[name](data), data.iloc[:3]
    for bad, text in [(new[["x"]], "'z'"), (new.assign(x=INF), "infinite values in 'x'"), (new.assign(x="a"), "'x' was numeric"), (5, "newdata must be")]:
        with pytest.raises(SurvXError, match=text):
            fit.predict(bad, times=1)
    assert np.isnan(fit.predict(new.assign(x=NAN), times=1).values).all()              # a missing covariate gives a missing prediction


@pytest.mark.parametrize("name", ["cox", "fg", "parsurv", "directcif", "cure", "cifreg_binom", "pseudo_glm", "fg_path"])
def test_weights_without_a_meaning_are_refused(data, name):
    f, w = getattr(survx, name), np.ones(len(data))
    formula = "Event(time, status) ~ x" if name in ("fg", "directcif", "cifreg_binom") else "Event(time, event) ~ x"
    for bad in (np.r_[-1, w[1:]], np.r_[NAN, w[1:]], [1, 2], "a", 0 * w):
        assert outcome(f, dict(formula=formula, data=data, weights=bad, **({"time": 3} if name == "cifreg_binom" else {}))) == "refused"


def test_the_messages_name_the_argument(data):
    fit, two = survx.cox(ONE, data), survx.csc(TWO, data)
    curves = survx.km("Event(time, event) ~ g", data)
    for f, text in [(lambda: fit.confint(level=2.5), "level must be a number between 0 and 1"), (lambda: two.predict(data, 1, cause=1.5), "cause must be a whole number"),
                    (lambda: curves.plot(labels=5), "labels must be texts"), (lambda: curves.plot(labels=["a"]), "labels must have 2 elements"),
                    (lambda: survx.parsurv(ONE, data, init="a"), "init must be finite numbers"), (lambda: survx.cox(ONE, data, weights=np.zeros(120)), "all weights are zero"),
                    (lambda: fit.confint([]), "parm chooses no coefficient"), (lambda: survx.cox(ONE, data, tt=[1]), "tt must be")]:
        with pytest.raises(SurvXError, match=text):
            f()


def _polars(v):
    import polars as pl
    return pl.DataFrame({k: v[k].to_numpy() for k in v}) if isinstance(v, pd.DataFrame) else v


@pytest.mark.parametrize("name", [k for k in CALLS if k not in ("report", "cif_coherent")])
def test_polars_data_give_the_same_result(data, name):
    """Every function that takes data gives the printed result of the pandas data frame."""
    pytest.importorskip("polars")
    args = CALLS[name](data)
    if not any(isinstance(v, pd.DataFrame) for v in args.values()):
        pytest.skip("takes no data frame")
    out = []
    for given in (args, {k: _polars(v) for k, v in args.items()}):
        with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = getattr(survx, name)(**given)
            out.append(repr(r.plot_data()) if hasattr(r, "plot_data") else repr(r))
    pytest.importorskip("matplotlib.pyplot").close("all")
    assert out[0] == out[1]


def test_the_levels_of_an_enum_of_polars_keep_their_order(data):
    pl = pytest.importorskip("polars")
    d = _polars(data).with_columns(pl.col("g").cast(pl.Enum(["b", "a"])))
    fit = survx.cox("Event(time, event) ~ x + g", d)
    assert fit.coefficients.names == ["x", "ga"]
    np.testing.assert_allclose(np.asarray(fit.predict(d[:5], times=2)), np.asarray(fit.predict({k: d[k][:5] for k in d.columns}, times=2)))

