"""Growth of the computing time with the number of subjects: seconds at n and 4n (minimum of two runs) and the exponent of n between them.

An exponent near 2 or above marks an algorithm that is quadratic in n. python validation/identities/scaling.py [name pattern] [n]
"""
import re
import sys
import time
import warnings

import numpy as np

import survx as S
from identities import E1, E2, make

warnings.simplefilter("ignore")
T = [0.5, 1.5, 3.0]
R = lambda d: 1 / (1 + np.exp(-d["x"]))
rhs = " ~ x + z"
F = {
    "km": lambda d, c: S.km(E1 + "~ g", c), "aj": lambda d, c: S.aj(E1 + "~ g", d), "aj entry": lambda d, c: S.aj(E2 + "~ g", d), "aj jackknife": lambda d, c: S.aj(E1 + "~ g", d, variance="ij"),
    "gray": lambda d, c: S.gray_test(d["time"], d["status"], d["g"]), "logrank": lambda d, c: S.logrank_test(c["time"], c["status"], c["g"]),
    "rmtl": lambda d, c: S.rmtl(E1 + "~ g", d, 3.0), "rmtl entry": lambda d, c: S.rmtl(E2 + "~ g", d, 3.0), "hazard_np": lambda d, c: S.hazard_np(E1 + "~ 1", c),
    "cox": lambda d, c: S.cox(E1 + rhs, c), "cox robust entry": lambda d, c: S.cox(E2 + rhs, c, robust=True), "fg": lambda d, c: S.fg(E1 + rhs, d), "fg entry": lambda d, c: S.fg(E2 + rhs, d),
    "fg cens cox": lambda d, c: S.fg(E1 + rhs, d, censoring="~ x"), "fg cens cox entry": lambda d, c: S.fg(E2 + rhs, d, censoring="~ x"), "csc": lambda d, c: S.csc(E1 + rhs, d), "csc weibull": lambda d, c: S.csc(E1 + rhs, d, baseline="weibull"),
    "parsurv rp": lambda d, c: S.parsurv(E1 + rhs, c, baseline="rp"), "parsurv gengamma": lambda d, c: S.parsurv(E1 + rhs, c, baseline="gengamma"), "directcif joint": lambda d, c: S.directcif(E1 + rhs, d),
    "directcif weighted": lambda d, c: S.directcif(E1 + rhs, d, estimation="weighted"), "cure": lambda d, c: S.cure(E1 + rhs, c, cure="~ z"), "frailty": lambda d, c: S.cox(E1 + rhs + " + frailty(k)", c),
    "pseudo": lambda d, c: S.pseudo_glm(E1 + rhs, d, times=T), "cifreg": lambda d, c: S.cifreg_binom(E1 + rhs, d, time=1.5),
    "cindex": lambda d, c: S.cindex(d["x"], d["time"], d["status"]), "cindex uno": lambda d, c: S.cindex(d["x"], d["time"], d["status"], method="uno", tau=3.0), "auc se": lambda d, c: S.auc_t(d["time"], d["status"], R(d), 1.5, se=True),
    "brier se": lambda d, c: S.brier_score(d["time"], d["status"], R(d), 1.5, se=True), "calibration": lambda d, c: S.calibration(d["time"], d["status"], R(d), 1.5), "dca": lambda d, c: S.decision_curve(R(d), d["time"], d["status"], t=1.5),
    "assess cox": lambda d, c: S.assess(S.cox(E1 + rhs, c), times=T), "assess csc": lambda d, c: S.assess(S.csc(E1 + rhs, d), times=T), "assess weights": lambda d, c: S.assess(S.cox(E1 + rhs, c), times=T, weights=c["w"] + 1),
    "assess censoring": lambda d, c: S.assess(S.cox(E1 + rhs, c), times=T, censoring="~ x"), "roc": lambda d, c: S.roc_curve(d["x"], d["time"], d["status"], times=T), "roc nne": lambda d, c: S.roc_curve(c["x"], c["time"], c["status"], times=T, estimator="nne", span=0.05),
    "roc incident local": lambda d, c: S.roc_curve(c["x"], c["time"], c["status"], times=T, definition="incident", estimator="local", span=0.3),
    "ph_test": lambda d, c: S.ph_test(S.cox(E1 + rhs, c)), "ph_test fg": lambda d, c: S.ph_test(S.fg(E1 + rhs, d)), "time_effects": lambda d, c: S.time_effects(S.cox(E1 + rhs, c), forms=["constant", "log"]),
    "adjusted gformula": lambda d, c: S.adjusted_risk(S.csc(E1 + "~ z + x", d), d, "z", times=T, B=0), "adjusted aiptw": lambda d, c: S.adjusted_risk(S.csc(E1 + "~ z + x", d), d, "z", times=T, method="aiptw", ps_formula="z ~ x", B=0),
    "adjusted aiptw weibull": lambda d, c: S.adjusted_risk(S.csc(E1 + "~ z + x", d, baseline="weibull"), d, "z", times=T, method="aiptw", ps_formula="z ~ x", B=0),
    "adjusted fg": lambda d, c: S.adjusted_risk(S.fg(E1 + "~ z + x", d), d, "z", times=T, B=0), "predict csc": lambda d, c: S.csc(E1 + rhs, d).predict(d, times=T), "predict fg se": lambda d, c: S.fg(E1 + rhs, d).predict(d, times=T, se=True),
    "predict rp se": lambda d, c: S.parsurv(E1 + rhs, c, baseline="rp").predict(c, times=T, se=True), "predict gengamma quantile": lambda d, c: S.parsurv(E1 + rhs, c, baseline="gengamma").predict(c, type="quantile"),
    "forest": lambda d, c: S.rforest(E1 + "~ x + z + g", d, ntree=50, rng=1), "landmark": lambda d, c: S.landmark(E1 + "~ z", d, [0.55, 1.05], horizon=1.5), "turnbull": lambda d, c: S.turnbull("Interval(lo, hi) ~ 1", d, B=0, test=False),
    "model_guide": lambda d, c: S.model_guide(E1 + rhs, d, goal="effect", estimand="risk"),
    "area_test": lambda d, c: S.area_test(d["time"], d["status"], d["z"], B=200, rng=1), "pepe_mori": lambda d, c: S.pepe_mori_test(d["time"], d["status"], d["z"]), "fixed_time": lambda d, c: S.fixed_time_test(d["time"], d["status"], d["g"], 1.5),
    "aj band": lambda d, c: S.aj(E1 + "~ g", d, band="ep", B=200, rng=1), "aj ks": lambda d, c: S.aj(E1 + "~ z", d, test="ks", B=200, rng=1), "rmtl_test": lambda d, c: S.rmtl_test(E1 + "~ z", d, 3.0, B=200, rng=1),
    "cum_resid": lambda d, c: S.cum_resid_test(S.directcif(E1 + rhs, d, estimation="weighted", cause=1), B=100, rng=1), "fg_path": lambda d, c: S.fg_path(E1 + rhs, d, nlambda=20, folds=5, rng=1),
    "separable": lambda d, c: S.separable_effects(E1 + "~ x", d, treatment="z", breaks=[0, 0.5, 1, 1.5, 2, 3], time_terms="~ poly(k, 2)", randomized=True, B=0), "importance": lambda d, c: S.importance(S.rforest(E1 + "~ x + z", d, ntree=30, rng=1), rng=1),
    "proximity": lambda d, c: S.proximity(S.rforest(E1 + "~ x + z", d, ntree=10, rng=1)), "partial_dependence": lambda d, c: S.partial_dependence(S.rforest(E1 + "~ x + z", d, ntree=10, rng=1), "x", ngrid=5), "causal_forest": lambda d, c: S.causal_forest(E1 + "~ x", c, "z", horizon=2.0, ntree=60, nuisance_trees=60, rng=1),
    "representative_tree": lambda d, c: S.representative_tree(S.rforest(E1 + "~ x + z", c, ntree=10, rng=1)), "cif_coherent": lambda d, c: S.cif_coherent(S.fg(E1 + rhs, d), S.fg(E1 + rhs, d, cause=2), newdata={k: v[:200] for k, v in d.items()}, times=T, interval=True, rng=1),
    "roc_reg": lambda d, c: S.roc_reg("x ~ z", d, outcome=(d["status"] == 1).astype(int), B=100, rng=1), "roc_multiclass": lambda d, c: S.roc_multiclass(d["x"], d["status"], B=100, rng=1), "roc residual": lambda d, c: S.roc_curve(c["x"], c["time"], c["status"], times=T, definition="incident", estimator="schoenfeld", span=0.3),
    "roc incident cox": lambda d, c: S.roc_curve(c["x"], c["time"], c["status"], times=T, definition="incident", estimator="cox"), "predictive_bound": lambda d, c: S.predictive_bound(E1 + rhs, c, horizon=2.0, split=0.5, rng=1), "compare_models": lambda d, c: S.compare_models(E1 + rhs, c, times=T, folds=3, rng=1),
    "term_value": lambda d, c: S.term_value(S.cox(E1 + rhs, c), times=T, folds=3, rng=1), "sim_surv": lambda d, c: S.sim_surv(len(d["time"]), causes=dict(baseline="weibull", rate=0.3, shape=1.2), rng=1), "link_test": lambda d, c: S.link_test(S.directcif(E1 + rhs, d, link="GOR")),
    "supermodel": lambda d, c: S.landmark(E1 + "~ z", d, [0.55, 1.05], horizon=1.5, model="fg"),
}


def main():
    pattern, n = (sys.argv[1:] + ["."])[0], int((sys.argv[2:] + ["2000"])[0])
    D = {}
    for m in (n, 4 * n):
        d, c = make(n=m, ties=False), make(n=m, ties=False, cr=False)
        for q in (d, c):
            q["entry"] = np.where(np.arange(m) % 2 == 0, q["time"] * 0.3, 0.0); q["k"] = np.arange(m) % 50
            q["lo"] = np.floor(q["time"] * 20) / 20; q["hi"] = q["lo"] + 0.05
        D[m] = (d, c)
    for name, f in F.items():
        if not re.search(pattern, name):
            continue
        s = []
        try:
            for m in (n, 4 * n):
                best = np.inf
                for _ in range(2):
                    a = time.perf_counter(); f(*D[m]); best = min(best, time.perf_counter() - a)
                    if best > 5:
                        break
                s.append(best)
                if best > 8:
                    break
            if len(s) == 2:
                e = np.log(s[1] / s[0]) / np.log(4)
                print("%-26s %8.3f s %8.3f s   n^%.2f %s" % (name, *s, e, "<--" if e > 1.45 and s[1] > 0.1 or s[1] > 3 else ""), flush=True)
            else:
                print("%-26s %8.3f s   <-- longer than 8 s at the first size" % (name, s[0]), flush=True)
        except Exception as e:
            print("%-26s stopped: %s" % (name, str(e)[:120]), flush=True)


if __name__ == "__main__":
    main()
