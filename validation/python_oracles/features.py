"""Table of features: every "yes" is a call that has to run on a small data set; every empty cell is the statement that no public function of the named
version was found for the task (names and signatures of the modules read, 2026-12-26).
    python validation/python_oracles/features.py <folder>      writes python_features.csv and python_features_versions.txt
"""
import contextlib
import csv
import importlib.metadata
import io
import pathlib
import sys
import warnings

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
warnings.simplefilter("ignore")
import comprisk  # noqa: E402
import comprisk.evaluation  # noqa: E402
import comprisk.metrics  # noqa: E402
import lifelines  # noqa: E402
import lifelines.statistics  # noqa: E402
import lifelines.utils  # noqa: E402
import pycmprsk  # noqa: E402
import sksurv.compare  # noqa: E402
import sksurv.ensemble  # noqa: E402
import sksurv.linear_model  # noqa: E402
import sksurv.metrics  # noqa: E402
import sksurv.nonparametric  # noqa: E402
import statsmodels.duration.api as smd  # noqa: E402
import surpyval  # noqa: E402
import surpyval.ml  # noqa: E402
import surpyval.test_planning  # noqa: E402

import survx  # noqa: E402

g = np.random.default_rng(1)
n = 300
d = pd.DataFrame({"x": g.normal(size=n), "z": g.normal(size=n), "g": g.integers(0, 2, n), "id": np.repeat(np.arange(100), 3), "entry": g.uniform(0, 0.1, n)})
d["time"] = d["entry"] + g.exponential(np.exp(-0.3 * d["x"])) + 1e-3
d["status"] = g.integers(0, 3, n)
d["ev"] = (d["status"] > 0).astype(int)
d["L"], d["R"] = d["time"], d["time"] + 0.5
t, s, ev, x, grp, entry = (d[k].to_numpy() for k in ("time", "status", "ev", "x", "g", "entry"))
X, c = d[["x", "z"]].to_numpy(), 1 - ev
cause = np.where(s == 0, None, s.astype(object))
y = np.array(list(zip(ev.astype(bool), t)), dtype=[("e", bool), ("t", float)])
risk = 1 / (1 + np.exp(-x))
F, one = "Event(time, status) ~ x + z", "Event(time, ev) ~ x + z"
ll, sk, sp, cr, py = lifelines, sksurv, surpyval, comprisk, pycmprsk

PACKAGES = {"survx": "survx", "lifelines": "lifelines", "scikit-survival": "scikit-survival", "statsmodels": "statsmodels", "surpyval": "surpyval", "comprisk": "comprisk", "pycmprsk": "pycmprsk"}
PROBE = {
    "Kaplan-Meier estimate and log-rank test": {
        "survx": lambda: (survx.km("Event(time, ev) ~ g", d), survx.logrank_test(t, ev, grp)),
        "lifelines": lambda: (ll.KaplanMeierFitter().fit(t, ev), ll.statistics.multivariate_logrank_test(t, grp, ev)),
        "scikit-survival": lambda: (sk.nonparametric.kaplan_meier_estimator(ev.astype(bool), t), sk.compare.compare_survival(y, grp)),
        "statsmodels": lambda: (smd.SurvfuncRight(t, ev), smd.survdiff(t, ev, grp)),
        "surpyval": lambda: (sp.KaplanMeier.fit(t, c), sp.logrank(t, grp, c))},
    "Cox regression": {
        "survx": lambda: survx.cox(one, d), "lifelines": lambda: ll.CoxPHFitter().fit(d[["time", "ev", "x", "z"]], "time", "ev"),
        "scikit-survival": lambda: sk.linear_model.CoxPHSurvivalAnalysis().fit(X, y), "statsmodels": lambda: smd.PHReg(t, X, ev).fit(),
        "surpyval": lambda: sp.CoxPH.fit(t, X, c)},
    "  with a shared frailty": {
        "survx": lambda: survx.cox("Event(time, ev) ~ x + frailty(id)", d), "surpyval": lambda: sp.CoxFrailty.fit(t, X, c, groups=d["id"].to_numpy())},
    "Parametric survival regression": {
        "survx": lambda: survx.parsurv(one, d), "lifelines": lambda: ll.WeibullAFTFitter().fit(d[["time", "ev", "x", "z"]], "time", "ev"),
        "surpyval": lambda: sp.WeibullPH.fit(t, X, c)},
    "Interval-censored times": {
        "survx": lambda: survx.turnbull("Interval(L, R) ~ 1", d, B=20, rng=1), "lifelines": lambda: ll.WeibullFitter().fit_interval_censoring(d["L"], d["R"]),
        "surpyval": lambda: sp.Turnbull.fit(xl=d["L"].to_numpy(), xr=d["R"].to_numpy())},
    "Mixture cure model with covariates": {
        "survx": lambda: survx.cure(one, d), "surpyval": lambda: sp.WeibullMixtureCure.fit(t, X, c)},
    "Cumulative incidence (Aalen-Johansen)": {
        "survx": lambda: survx.aj("Event(time, status) ~ g", d), "lifelines": lambda: ll.AalenJohansenFitter().fit(t, s, 1),
        "scikit-survival": lambda: sk.nonparametric.cumulative_incidence_competing_risks(s, t), "statsmodels": lambda: smd.CumIncidenceRight(t, s),
        "surpyval": lambda: sp.CompetingRisks.fit(t, cause, c), "comprisk": lambda: cr.CumulativeIncidence().fit(t, s), "pycmprsk": lambda: py.cuminc(t, s)},
    "Gray's test": {
        "survx": lambda: survx.gray_test(t, s, grp), "surpyval": lambda: sp.gray_test(t, cause, grp, 1, c), "comprisk": lambda: cr.gray_test(t, s, grp),
        "pycmprsk": lambda: py.cuminc(t, s, grp).tests + 0},
    "Cause-specific Cox models": {
        "survx": lambda: survx.csc(F, d).predict(d.iloc[:2], times=[0.5], cause=1), "surpyval": lambda: sp.CompetingRisksProportionalHazards.fit(t, X, cause, c),
        "comprisk": lambda: [cr.CauseSpecificCox(cause=k).fit(X, t, s) for k in (1, 2)]},
    "Fine-Gray regression": {
        "survx": lambda: survx.fg(F, d), "surpyval": lambda: sp.FineGray.fit(t, X, cause, c, event=1), "comprisk": lambda: cr.FineGrayRegression().fit(X, t, s),
        "pycmprsk": lambda: py.crr(t, s, X)},
    "  with delayed entry": {
        "survx": lambda: survx.fg("Event(time, status, entry=entry) ~ x + z", d), "surpyval": lambda: sp.FineGray.fit(t, X, cause, c, event=1, tl=entry)},
    "  with a lasso penalty": {
        "survx": lambda: survx.fg_path(F, d, select="bic"), "surpyval": lambda: sp.FineGray.fit(t, X, cause, c, event=1, penalizer=0.01, l1_ratio=1.0),
        "comprisk": lambda: cr.PenalizedFineGrayRegression(n_lambda=10).fit(X, t, s)},
    "Direct parametric model of the incidence": {"survx": lambda: survx.directcif(F, d, estimation="weighted")},
    "Adjusted (standardised) absolute risks with competing risks": {
        "survx": lambda: survx.adjusted_risk(survx.csc("Event(time, status) ~ factor(g) + x", d), d, treatment="g", times=0.5, B=0)},
    "Brier score and AUC with competing risks": {
        "survx": lambda: survx.assess(survx.risk_input(risk, times=0.5), time=t, status=s, cause=1),
        "surpyval": lambda: (sp.brier_score(t, c, risk[:, None], [0.5], e=cause, cause=1), sp.auc_td(t, c, risk, [0.5], e=cause, cause=1)),
        "comprisk": lambda: cr.evaluation.score_cr({"m": risk[:, None]}, t, s, np.array([0.5]))},
    "Calibration with competing risks": {
        "survx": lambda: survx.calibration(t, s, risk, t=0.5), "comprisk": lambda: cr.evaluation.calibration_cr({"m": risk[:, None]}, t, s, np.array([0.5]))},
    "Decision curve with competing risks": {"survx": lambda: survx.decision_curve({"m": risk}, t, s, t=0.5)},
    "Random forest for competing risks": {
        "survx": lambda: survx.rforest(F, d, ntree=20, rng=1), "surpyval": lambda: surpyval.ml.RandomSurvivalForest.fit(t, X, c, n_trees=20, e=cause, random_state=1),
        "comprisk": lambda: cr.CompetingRiskForest(20).fit(X, t, s)},
    "Causal survival forest": {"survx": lambda: survx.causal_forest(one, d, treatment="g", horizon=0.5, ntree=60, bags=20, rng=1)},
    "Group-sequential design": {
        "survx": lambda: survx.gs_design(hr=0.7, k=3), "surpyval": lambda: surpyval.test_planning.logrank_group_sequential(0.7, 3)},
    "Adaptive two-stage design with its analysis": {
        "survx": lambda: survx.adaptive_inference(survx.adaptive_design(), est1=0.3, se1=0.2, est2=0.4, se2=0.2)},
    "Guidance on the choice of a model": {"survx": lambda: survx.model_guide(F, d, goal="prediction", estimand="risk", horizon=0.5)},
    "Simulation that returns the true incidences": {
        "survx": lambda: survx.sim_surv(50, covariates={"x": survx.sim_normal()}, causes=[{"baseline": "weibull", "rate": 0.2, "shape": 1, "formula": "~ x", "coef": 1},
                                                                                         {"baseline": "weibull", "rate": 0.2, "shape": 1}], times=[1], rng=1)},
    "Multi-state models beyond competing risks": {
        "surpyval": lambda: sp.MultiState.fit([1.0, 2.0, 1.5, 3.0, 2.5], ["ill", "dead", "dead", None, "dead"], ["well", "ill", "well", "well", "well"], tl=[0, 1.0, 0, 0, 0], i=[1, 1, 2, 3, 4])},
    "Recurrent events": {"surpyval": lambda: sp.NonParametricCounting.fit([1.0, 2.0, 1.5, 3.0], i=[1, 1, 2, 2])},
}


def main():
    folder = pathlib.Path(sys.argv[1])
    folder.mkdir(parents=True, exist_ok=True)
    bad = 0
    with open(folder / "python_features.csv", "w", newline="", encoding="utf-8") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(["task", *PACKAGES])
        for task, calls in PROBE.items():
            row = []
            for package in PACKAGES:
                if package not in calls:
                    row.append("")
                    continue
                try:
                    with contextlib.redirect_stdout(io.StringIO()):
                        calls[package]()
                    row.append("yes")
                except Exception as error:  # noqa: BLE001
                    bad += 1
                    row.append("ERR")
                    print(f"{task} / {package}: {type(error).__name__}: {str(error)[:300]}")
            out.writerow([task, *row])
    text = "; ".join(f"{p} {survx.__version__ if p == 'survx' else importlib.metadata.version(p)}" for p in PACKAGES)
    (folder / "python_features_versions.txt").write_text(text + "\n", encoding="utf-8")
    print(text, f"{len(PROBE)} tasks, {bad} calls failed", sep="\n")
    raise SystemExit(bool(bad))


if __name__ == "__main__":
    main()
