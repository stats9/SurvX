"""The case study of the article with the Python package, compared number by number with the results of the R package.

    python validation/article/case_study.py <folder>

The folder is that of validation/article/case_study.R, which writes the data and case_study_R.csv. Every call of the R program is repeated on the same data;
written are case_study_python.csv (quantity, index, value of R, value of Python, differences) and case_study_agreement.csv (largest differences by quantity)."""
import pathlib
import sys
import warnings

import numpy as np
import pandas as pd

import survx

warnings.filterwarnings("ignore")
OUT = pathlib.Path(sys.argv[1])
FOUND = {}
AT = [5, 10, 20]


def keep(name, values):
    FOUND[name] = np.atleast_1d(np.asarray(values, dtype=float)).ravel()


def tab(name, table, columns):
    for k in columns:
        keep(f"{name}: {k}", table[k])


def frame(x, **more):
    return x.to_frame(**more)


def incidence():
    d = pd.read_csv(OUT / "data_mgus.csv")
    d["spike"] = pd.Categorical(d["spike"], ["low", "high"], ordered=True)
    f = "Event(years, status) ~ age10 + sex + mspike + hgb"
    two = pd.DataFrame({"age10": [0, 0], "sex": ["F", "F"], "mspike": [0.5, 2.5], "hgb": [13, 13]})
    tables = survx.aj("Event(years, status) ~ 1", d).summary(times=AT).tables
    tab("Aalen-Johansen", next(iter(tables.values())),
        ["time", "n.risk", "cif.1", "se.1", "lower.1", "upper.1", "cif.2", "se.2", "lower.2", "upper.2"])
    rate, risk = survx.csc(f, d), survx.fg(f, d, cause=1)
    direct = survx.directcif(f, d, baseline="gompertz", estimation="weighted", cause=1)
    fits = {"cause-specific Cox": rate, "Fine-Gray": risk, "direct Gompertz": direct}
    for k, m in fits.items():
        tab(f"effects, {k}", survx.estimates(m), ["estimate", "se", "lower", "upper"])
    tab("proportional hazards test", survx.ph_test(risk).table, ["chisq", "p"])
    te = survx.time_effects(risk)
    tab("effects over time", frame(te), ["time", "log_hr", "se"])
    tab("effects over time, screening", frame(te, what="screening"), ["chisq", "p"])
    for k, m in fits.items():
        keep(f"predicted risk, {k}", m.predict(two, times=AT, cause=1))
    ci = risk.predict(two, times=AT, se=True)
    keep("predicted risk, Fine-Gray: lower", ci["lower"])
    keep("predicted risk, Fine-Gray: upper", ci["upper"])
    std = survx.adjusted_risk(survx.csc("Event(years, status) ~ age10 + sex + spike + hgb", d), d, treatment="spike", times=[10, 20], cause=1, B=200, rng=1)
    tab("adjusted risk", frame(std, what="risk"), ["risk", "lower", "upper"])
    contrast = frame(std, what="contrast")
    tab("adjusted risk, contrast", contrast, [k for k in contrast.columns if pd.api.types.is_numeric_dtype(contrast[k])])
    death = survx.fg(f, d, cause=2)
    total = np.asarray(risk.predict(d, times=[10, 20])) + np.asarray(death.predict(d, times=[10, 20]))
    keep("sum of the incidences above 1", (total > 1).sum(axis=0))
    joint = survx.cif_coherent({1: risk, 2: death}, newdata=d.iloc[[int(total[:, 1].argmax())]], times=AT, rng=1)
    tab("coherent incidences", frame(joint), ["cif", "coherent", "coherent_lower", "coherent_upper"])
    cv = survx.compare_models(f, d, times=10, cause=1, folds=5, rng=1,
                              models={"csc": survx.sx_model("csc"), "fg": survx.sx_model("fg"), "directcif": survx.sx_model("directcif", estimation="weighted")})
    tab("cross-validation", frame(cv), ["brier_cv", "ipa_cv", "auc_cv", "oe_cv", "ici_cv", "brier_diff_p_cv"])
    tab("model scan", frame(survx.model_scan(f, d, cause=1, goal="prediction", times=[5, 10], depth="quick", rng=1)), ["rank", "ibs_cv", "auc_cv"])


def validation():
    dev, val = (pd.read_csv(OUT / f"data_{k}.csv") for k in ("development", "validation"))
    h = "Event(years, event) ~ age + meno + size + grade3 + lnodes + lpgr + hormon"
    cox, lognormal = survx.cox(h, dev), survx.parsurv(h, dev, baseline="lognormal")
    tab("breast cancer, Cox", survx.estimates(cox), ["estimate", "se"])
    tab("breast cancer, log-normal", survx.estimates(lognormal), ["estimate", "se"])
    x = survx.assess({"Cox": cox, "Log-normal": lognormal}, data=val, time="years", status="event", times=5, thresholds=np.arange(20, 81) / 100)
    tab("external validation", frame(x), ["brier", "ipa", "auc", "oe", "ici"])
    tab("external validation, differences", frame(x, what="differences"), ["difference", "p_holm"])
    tab("external validation, decision curve", frame(x, what="decision"), ["net_benefit"])
    tab("value of the covariates", frame(survx.term_value(cox, times=5, rng=1)), ["aic_diff", "p", "max_coef_change", "brier_cv", "p_holm_brier"])


def main():
    incidence()
    validation()
    r = pd.read_csv(OUT / "case_study_R.csv")
    rows, bad = [], []
    for name, g in r.groupby("quantity", sort=False):
        a, b = g["value"].to_numpy(dtype=float), FOUND.pop(name, np.empty(0))
        if len(a) != len(b) or not np.array_equal(np.isnan(a), np.isnan(b)):
            bad.append(f"{name}: {len(a)} numbers in R ({np.isnan(a).sum()} missing), {len(b)} in Python ({np.isnan(b).sum()} missing)")
            continue
        rows.append(pd.DataFrame({"quantity": name, "index": g["index"], "R": a, "python": b, "abs_diff": abs(a - b), "rel_diff": abs(a - b) / np.maximum(abs(a), 1e-3)}))
    bad += [f"{name}: not in the results of R" for name in FOUND]
    every = pd.concat(rows)
    every.to_csv(OUT / "case_study_python.csv", index=False)
    by = every.groupby("quantity", sort=False).agg(numbers=("R", "size"), max_abs=("abs_diff", "max"), max_rel=("rel_diff", "max"))
    by.to_csv(OUT / "case_study_agreement.csv")
    print(by.to_string(float_format=lambda v: f"{v:.1e}"))
    print(f"\n{len(every)} numbers of {len(by)} quantities; largest absolute difference {every.abs_diff.max():.1e}, largest relative difference {every.rel_diff.max():.1e}")
    for b in bad:
        print("NOT COMPARED:", b)
    # estimates of closed form agree up to rounding, iterated ones up to the stopping rule
    return int(bool(bad) or every.rel_diff.max() > 1e-6)


if __name__ == "__main__":
    sys.exit(main())
