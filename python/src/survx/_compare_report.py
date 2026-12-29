"""The printed report of compare_models() (print of ModelComparison in r/R/zz-output.R)."""
import numpy as np

from . import _ew
from . import _format as fmt
from ._evaluate import text
from ._render import method_lines, num, pval, table_lines

BY = {"brier": "lowest Brier score", "auc": "highest AUC", "ibs": "lowest integrated Brier score"}


def order(v, decreasing=False):
    """The order of the values, equal ones (to rounding, 1e-10: models with the same predictions) as they stand and missing ones last."""
    v = np.asarray(_ew.ew(_ew.ROUND_DIGITS, np.asarray(v, dtype=np.float64), 10))
    return np.array(sorted(range(len(v)), key=lambda i: (np.isnan(v[i]), 0.0 if np.isnan(v[i]) else -v[i] if decreasing else v[i])), dtype=np.int64)


def percent(v, digits=1):
    """Shares as percentages with fixed decimals."""
    return num(_ew.ew(_ew.MUL, np.asarray(v, dtype=np.float64), 100), digits)


def _with_se(est, se, digits):
    return [f"{a} ({b})" if np.isfinite(s) else a for a, b, s in zip(num(est, digits), num(se, digits), se)]


def _from_best(d, p, model, best):
    return [f"{a} (p {b})" if np.isfinite(q) else ("best" if m == r else "the same") if v == 0 else "-" for a, b, v, q, m, r in zip(num(d, 4), pval(p), d, p, model, best)]


def _at_times(x, end, has):
    tab, by = x.table, x.by or ("calib_error" if "calibration" in has else None)
    if by is None:
        return []
    out = []
    for t in dict.fromkeys(tab["time"].tolist()):
        at = np.flatnonzero(tab["time"] == t)
        if by == "ibs":
            score = dict(zip(x.integrated["model"], x.integrated["ibs" + end]))
            at = at[order([score[m] for m in tab["model"][at]])]
        else:
            at = at[order(tab[by + end][at], by == "auc")]

        def v(k):
            return tab[k + end][at]
        cols = {"model (best first)": tab["model"][at]}
        if "brier" in has:
            cols.update({"Brier (SE)": _with_se(v("brier"), v("brier_se"), 4), "difference from best": _from_best(v("brier_diff"), v("brier_diff_p"), tab["model"][at], v("reference")), "IPA %": percent(v("ipa"))})
        if "auc" in has:
            cols.update({"AUC (SE)": _with_se(v("auc"), v("auc_se"), 3),
                         "AUC difference": [f"{a} (p {b})" if np.isfinite(q) else "-" for a, b, q in zip(num(v("auc_diff"), 4), pval(v("auc_diff_p")), v("auc_diff_p"))]})
        if "calibration" in has:
            cols.update({"calibration error": num(v("calib_error")), "O/E": num(v("oe"), 2), "ICI": num(v("ici"))})
        if "d" in has:
            cols.update({"D (CI)": [f"{a} ({b} to {c})" if np.isfinite(d) else "-" for a, b, c, d in zip(num(v("d")), num(v("d_lower")), num(v("d_upper")), v("d"))], "R2_D": num(v("r2_d"))})
        out += ["", f"Time horizon {text(t)}", *table_lines(cols)]
    return out


def _integrated(x, end):
    ib = x.integrated
    if ib is None:
        return []
    o = order(ib["ibs" + end])

    def v(k):
        return ib[k + end][o]
    return ["", f"Over the times {text(min(x.table['time']))} to {text(max(x.table['time']))}",
            *table_lines({"model (best first)": ib["model"][o], "integrated Brier (SE)": _with_se(v("ibs"), v("se"), 4), "difference from best": _from_best(v("diff"), v("diff_p"), ib["model"][o], v("reference")),
                          "IPA %": percent(v("ipa"))})]


def _at_cutoffs(x, end):
    th, out = x.threshold, []
    if th is None:
        return out
    models = list(dict.fromkeys(th["model"].tolist()))
    for t in dict.fromkeys(th["time"].tolist()):
        at = np.flatnonzero(th["time"] == t)
        at = np.array(sorted(at.tolist(), key=lambda i: (th["cutoff"][i], models.index(th["model"][i]))))
        out += ["", f"At risk cutoffs, time horizon {text(t)}{' (cross-validated)' if end else ''}",
                *table_lines({"cutoff": fmt.format_real(th["cutoff"][at]), "model": th["model"][at], "positive": [v + "%" for v in percent(th["positive" + end][at])],
                              **{label: num(th[k + end][at]) for label, k in (("sensitivity", "sensitivity"), ("specificity", "specificity"), ("PPV", "ppv"), ("NPV", "npv"))}})]
    return [*out, "Positive: share of subjects with a predicted risk at least the cutoff. Sensitivity: share of cases called positive; specificity: share of non-cases called negative; PPV: "
            "share of those called positive who are cases; NPV: share of those called negative who are not. The models are read at the same cutoff, so compare the share of positives with the "
            "other values. No interval or test: assess() gives intervals."]


def _notes(ft):
    out = []
    for ok, failed, lost in zip(ft["converged"], ft["folds_failed"], ft["folds_not_converged"]):
        if np.isnan(failed):
            out.append("left out (see the warning)")               # a model that could not be fitted or could not predict
            continue
        note = f"failed in {int(failed)} fold(s)" if failed > 0 else f"not converged in {int(lost)} fold(s)" if lost > 0 else ""
        out.append(note if ok else f"{note} full-data fit not converged".strip())
    return out


def lines(x):
    has, end = set(x.measures), "_cv" if x.folds >= 2 else ""
    several = len(set(x.table["model"].tolist())) > 1
    out = [f"Comparison of prediction models for cause {x.cause}: " + (f"{x.folds}-fold cross-validation" if end else "apparent performance (no cross-validation)")]
    if x.landmark is not None:
        out.append(f"From the landmark {text(x.landmark['s'])}: {x.landmark['n']} subjects event-free and under observation then; times and risks are those of the window after it")
    out.append(f"  Measures: {', '.join(x.measures)}")
    if x.by and several:
        out.append(f"  Best model (the one the differences are taken from): {BY[x.by]}")
    out += [*_at_times(x, end, has), *_integrated(x, end), *_at_cutoffs(x, end), ""]
    ft, note = x.fit, _notes(x.fit)
    likelihood = bool(np.isfinite(ft["aic"]).any())
    if likelihood or any(note):
        out += ["Fit to the full data", *table_lines({"model": ft["model"], **({"AIC": num(ft["aic"], 1)} if likelihood else {}), "": note}), ""]
    if x.lr is not None:
        lr = x.lr
        out += ["Nested models: likelihood-ratio tests on the full data (the test of whether the added terms or parameters matter)",
                *table_lines({"model": lr["smaller"], "within": lr["larger"], "chi-square": num(lr["chisq"], 2), "df": lr["df"], "p": pval(lr["p"])}),
                "For nested models the paired tests of the Brier score and AUC on the same data are unreliable; rely on this test.", ""]
    tested = bool(has & {"brier", "ibs", "auc"})
    said = [("brier" in has, "Brier: mean squared error of the predicted risk (smaller is better)."),
            ("brier" in has, "IPA: gain over a prediction that ignores the covariates, in percent (larger is better; 0 = no gain)."),
            ("ibs" in has, "Integrated Brier: the average of the Brier score over the times (smaller is better)."),
            ("auc" in has, "AUC: probability that a subject with the event by that time has the higher predicted risk."),
            ("calibration" in has, "Calibration error: mean absolute difference between predicted and observed risk in risk groups."),
            ("d" in has, "D: separation of the predicted risks (the normal scores of the risk at that time in a Cox model, Collett 2015, sec. 3.12.1); R2_D: explained variation; larger is "
                         "better, no test of a difference between models."),
            (has & {"brier", "ibs"}, "Difference from best: the score minus that of the best model, with the p-value of the paired test."),
            ("auc" in has, "AUC difference: AUC minus that of the best model (negative = worse)."),
            (several, 'Every pair of models, with p-values adjusted for the number of pairs (Holm): x.to_frame(what="differences")'),
            (tested, "Standard errors and p-values include the estimation of the censoring distribution (Blanche et al. 2013)." if x.se == "estimated" else
                     'Standard errors and p-values take the censoring weights as known (se = "conservative").'),
            ("calibration" in has, "O/E: observed (Aalen-Johansen) over mean predicted risk (1 = calibrated in the large); ICI: mean absolute"),
            ("calibration" in has, "difference between the predicted risk and a smooth calibration curve (Austin et al. 2020)."),
            (True, "The C index is not shown: it is not a proper measure for risks at a time horizon (see the help of compare_models)."),
            (likelihood, "AIC is shown for models fitted by a full likelihood of the data: joint and constrained direct models,"),
            (likelihood, "parametric and cure models; it can be compared among these models only.")]
    return [*out, *(s for ok, s in said if ok), "", *method_lines(x._method_keys())]
