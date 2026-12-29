"""The printed report of assess() (.assess_lines of r/R/zzc-assess.R)."""
import numpy as np

from . import _render
from . import _format as fmt
from ._evaluate import CURVE, shown, text
from ._render import ci_text, num, pval, table_lines

BY = {"brier": "lowest Brier score", "auc": "highest AUC", "ibs": "lowest integrated Brier score"}
VALIDATED = (("Brier", "brier", 4), ("IPA", "ipa", 3), ("AUC", "auc", 3), ("O/E", "oe", 3), ("ICI", "ici", 4), ("slope", "slope", 3), ("D", "d", 3), ("R2_D", "r2_d", 3), ("C", "cindex", 3))


def weighted(x):
    """The censoring weights are part of the Brier score, the AUC and the ROC curve only."""
    return x.censoring is not None and bool({"brier", "ibs", "auc", "roc"} & set(x.measures))


def lines(x, detail=False):
    """The report as lines; detail: with the calibration table of every source and time."""
    ci, M, tb = f"{_render.pct(x.level)} CI", len(x.labels), x.table
    plain = x.outcome is not None                                                                                        # a binary outcome: no times and no censoring
    out = [f"Assessment of predicted probabilities of a binary outcome: {M} source{'s' if M > 1 else ''}, {x.n} subjects", f"  Outcome: {x.outcome['name']}, the case is {x.outcome['case']} "
           f"({shown(x.events)} cases)", f"  Measures: {', '.join(x.measures)}"] if plain else [f"Assessment of predicted risks of cause {x.cause}: {M} source{'s' if M > 1 else ''}, {x.n} subjects"
           + ("" if x.landmark is None else f" at risk at the landmark {text(x.landmark)} (times counted from it)"),
           f"  Times: {shown(x.times)}   subjects with the cause by each time: {shown(x.events)}", f"  Measures: {', '.join(x.measures)}"]
    out += ([f"  Censoring weights: {x.censoring['label']}"] if weighted(x) else []) + [""]

    def block(heading, columns):
        out.extend([heading, *table_lines(columns), ""])

    def first(t):
        return {"source": t["source"]} if plain else {"source": t["source"], "time": fmt.format_real(t["time"])}
    if "brier" in x.measures:
        block("Brier score: LOWER is better (0 = perfect; the null model gives everyone the same risk). IPA = 1 - Brier/null Brier: HIGHER is better (0 = no better than the null model, "
              "negative = worse)", {**first(tb), "brier": num(tb["brier"], 4), "null model": num(tb["brier_null"], 4), "IPA": num(tb["ipa"]),
                                    ci: ci_text(tb["brier_lower"], tb["brier_upper"], 4)})
    ib = x.integrated
    if ib is not None:
        low, high = (text(v) for v in ib.attrs["range"])
        block(f"Integrated Brier score over times {low} to {high}: LOWER is better (the average of the Brier score over the times; IPA: HIGHER is better)",
              {"source": ib["source"], "IBS": num(ib["ibs"], 4), "null model": num(ib["ibs_null"], 4), "IPA": num(ib["ipa"]), ci: ci_text(ib["lower"], ib["upper"], 4)})
        if ib.attrs["reference"] is not None:
            block(f"Reference for the integrated differences (lowest IBS): {ib.attrs['reference']}", {"source": ib["source"], "IBS diff": num(ib["diff"], 4), "p": pval(ib["diff_p"])})
    if "auc" in x.measures:
        block(f"{'AUC (area under the ROC curve)' if plain else 'Time-dependent AUC'}: HIGHER is better (1 = perfect ranking, 0.5 = no better than chance)",
              {**first(tb), "AUC": num(tb["auc"]), ci: ci_text(tb["auc_lower"], tb["auc_upper"], 3)})
    if "calibration" in x.measures:
        block("Calibration: O/E (observed/expected) closest to 1 is best (below 1: risks predicted too high; above 1: too low); ICI, E50, E90 (mean, median and 90th percentile of the "
              "absolute calibration error): LOWER is better, 0 = perfect",
              {**first(tb), "O/E": num(tb["oe"]), ci: ci_text(tb["oe_lower"], tb["oe_upper"], 3), "ICI": num(tb["ici"], 4), "E50": num(tb["e50"], 4), "E90": num(tb["e90"], 4)})
        if detail:
            for k in x.labels:
                for t, cc in zip(x.times, x.calibration[k]):
                    out += [f"  {k}{'' if plain else f', time {text(t)}'}: predicted and observed risk by group",
                            *table_lines({"group": cc["group"], "n": cc["n"], "predicted": num(cc["predicted"]), "observed": num(cc["observed"])}, 4), ""]
    if x.slope is not None:
        block("Calibration slope: closest to 1 is best (below 1: the predicted risks are too extreme, above 1: too moderate)",
              {**first(x.slope), "slope": num(x.slope["slope"]), ci: ci_text(x.slope["lower"], x.slope["upper"], 3)})
        if plain:
            block("Calibration in the large: closest to 0 is best (below 0: the probabilities are too high on average, above 0: too low)",
                  {**first(x.slope), "intercept": num(x.slope["in_the_large"]), ci: ci_text(x.slope["in_the_large_lower"], x.slope["in_the_large_upper"], 3)})
    if x.validation is not None:
        vt, th = x.validation["table"], x.validation["threshold"]
        cols = first(vt)
        for label, k, digits in VALIDATED:
            if k in vt:
                cols[label], cols[label + " validated"] = num(vt[k], digits), num(vt[k + "_validated"], digits)
        block(f"Validation by refitting ({x.validation['info']}). A validated value that is worse than the apparent one shows how much the apparent value was too optimistic.", cols)
        if th is not None:
            block('Validated sensitivity, specificity and predictive values at the cutoffs: x.to_frame(what="validation_threshold")',
                  {**first(th), "cutoff": fmt.format_real(th["cutoff"]),
                   **{k[:4].upper(): [f"{a} (validated {b})" for a, b in zip(num(th[k]), num(th[k + "_validated"]))] for k in CURVE}})
    if x.roc is not None:
        out += [f"ROC curve{'' if plain else f' at time {text(x.roc.attrs["time"])}'} computed for {', '.join(x.labels)}: x.plot(what=\"roc\") (the area is the AUC above)", ""]
    if M > 1 and {"brier", "auc"} & set(x.measures):
        times, nt = fmt.format_real(x.times), len(x.times)
        named = tb["reference"][0] if plain else "; ".join(f"t = {t}: {'NA' if r is None else r}" for t, r in zip(times, tb["reference"][:nt]))
        out.append(f"Reference for the differences ({BY[x.by or 'brier']}): {named}")
        if "brier" in x.measures:
            block("Brier score minus the reference: positive = worse than the reference, negative = better; p tests the difference",
                  {**first(tb), "Brier diff": num(tb["brier_diff"], 4), "p": pval(tb["brier_diff_p"])})
        if "auc" in x.measures:
            block("AUC minus that of the reference: negative = worse than the reference; p tests the difference",
                  {**first(tb), "AUC diff": num(tb["auc_diff"], 4), "p": pval(tb["auc_diff_p"])})
        out += ['Every pair of sources, with p-values adjusted for the number of pairs (Holm): x.to_frame(what="differences")', ""]
    if x.decision is not None:
        out += [f"Decision curve{'' if plain else f' at time {text(x.decision.t)}'}: net benefit, HIGHER is better; a source helps at the thresholds where its curve is above both treating everyone and treating "
                'no one (net benefit 0). See x.plot(what="decision"), x.to_frame(what="decision")', ""]
    if x.concordance is not None:
        cc, how = x.concordance, x.cindex_info
        kind = f"Uno's C (censoring-weighted), pairs with the first time up to tau = {text(how['tau'])}" if how["method"] == "uno" else "Harrell's C"
        kind += ", controls censored at the case's time left out" if how["tied_censoring"] == "exclude" else ""
        block(f"Concordance index, {kind} (ranking over the whole follow-up): HIGHER is better (1 = perfect, 0.5 = no better than chance)",
              {"source": cc["source"], "C": num(cc["concordance"]), ci: ci_text(cc["lower"], cc["upper"], 3)})
    if x.threshold is not None:
        th = x.threshold
        block("Sensitivity (share of cases called positive), specificity (share of non-cases called negative), PPV (share of those called positive who are cases) and NPV (share of those "
              "called negative who are not) of the predicted risk at the cutoffs (positive: predicted risk >= cutoff), with bootstrap intervals",
              {**first(th), "cutoff": fmt.format_real(th["cutoff"]),
               **{k[:4].upper(): [f"{a} ({b})" for a, b in zip(num(th[k]), ci_text(th[k + "_lower"], th[k + "_upper"], 3))] for k in CURVE}})
    if x.dstat is not None:
        ds = x.dstat
        block("Royston-Sauerbrei D (separation of the prognostic index) and R2_D (explained variation): HIGHER is better (D = 0: no separation)",
              {"source": ds["source"], "D": num(ds["D"]), ci: ci_text(ds["lower"], ds["upper"], 3), "R2_D": num(ds["r2"]), f"R2_D {ci}": ci_text(ds["r2_lower"], ds["r2_upper"], 3)})
    if len(x.skipped):
        out += ["Measures not computed:", *(f"  - {m}: {r}" for m, r in zip(x.skipped["measure"], x.skipped["reason"])), ""]
    if x.notes:
        out += ["Notes:", *(f"  - {s}" for s in x.notes), ""]
    if weighted(x) and "marginal" in x.censoring["label"]:
        out.append("The Brier score, the AUC and the ROC curve weight by the inverse probability of censoring (Kaplan-Meier); this assumes that censoring does not depend on covariates "
                   "(censoring = gives other weights).")
    return [*out, "", *_render.method_lines(x._method_keys())]
