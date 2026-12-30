"""The printed report of model_scan() and the HTML file of report() (.scan_lines and report() of r/R/scan.R)."""
import datetime
import functools
import textwrap

import numpy as np

from . import _ew
from . import _format as fmt
from ._evaluate import shown, text
from ._html import STYLE, escape, html_table, image
from ._references import BIB, TOPICS
from ._render import ci_text, num, pval, table_lines
from ._result import Generics
from ._risk import fixed_time
from .references import _order


def rounded3(v):
    return text(float(_ew.ew(_ew.SIGNIF, v, 3)))


def _dropped(measures):
    return {*(["IPA %"] if "brier" not in measures else []), *(["AUC", "iAUC"] if "auc" not in measures else []), *(["calib", "ICI", "calibration"] if "calibration" not in measures else [])}


def wrap(text, indent=2, exdent=6):
    """strwrap(width = 110)."""
    return textwrap.wrap(" ".join(text.split()), 109, initial_indent=" " * indent, subsequent_indent=" " * exdent, break_long_words=False, break_on_hyphens=False)


def near(tab):
    return np.array(["-" if e is None else "yes" if e else "no" for e in tab["equivalent"]], dtype=object)


def _percent(ipa):
    return num(_ew.ew(_ew.MUL, 100, ipa), 1)


def lines(x, top=10, detail=False):
    tab, single, has, counts = x.table, x.type == "single", x.measures, x.counts
    events = f"events: {counts[1]}" if single else "   ".join(f"cause {k}: {counts[k]}" for k in range(1, x.K + 1))
    at = [s for k, s in (("auc", "AUC"), ("calibration", "calibration error and ICI"), ("d", "D and R2_D"), ("threshold", "values at the cutoffs")) if k in has]
    fitted = np.flatnonzero(tab["fitted"].astype(bool))
    out = ["Model scan: " + ("one event type" if single else f"competing risks, {x.K} causes, cause of interest {x.cause}"),
           f"  Subjects: {x.n}   censored: {counts[0]}   {events}",
           f"  Models fitted: {len(fitted)} of {len(tab)}   depth: {x.depth}   {x.folds}-fold cross-validation",
           f"  Integrated Brier score{' and time-averaged AUC (iAUC)' if 'auc' in has else ''} over (0, {rounded3(x.grid[-1])}]"
           + (f"; {', '.join(at)} at t = {', '.join(text(v) for v in x.times)}" if at else "")]
    if single and x.plateau:
        out.append("  The Kaplan-Meier curve levels off: cure models were included.")
    if x.cluster_var is not None:
        out.append(f"  Shared frailty ({x.cluster_var}): folds of whole clusters; predictions for a new cluster (frailty integrated out)")
    rows = fitted if detail else fitted[:top]
    place = {m: i for i, m in enumerate(tab["model"][rows].tolist())}
    chosen = lambda d: sorted((k for k, m in enumerate(d["model"]) if m in place), key=lambda k: place[d["model"][k]])
    v = lambda k: tab[k][rows]
    cols = {"model": v("model"), "IBS": num(v("ibs_cv"), 4),
            "from best (SE)": ["-" if not np.isfinite(d) else "best" if d == 0 else f"{a} ({b})" for a, b, d in zip(num(v("diff_best"), 4), num(v("se_diff"), 4), v("diff_best"))],
            "near best": near(tab)[rows], "IPA %": _percent(v("ipa_cv")), "AUC": num(v("auc_cv")), "iAUC": num(v("iauc_cv")), "calib": num(v("calib_cv")), "ICI": num(v("ici_cv")), "dAIC": num(v("delta_aic"), 1),
            "checks": v("checks")}
    out += ["", "Cross-validated prediction, the smallest error (IBS) first", *table_lines({k: c for k, c in cols.items() if k not in _dropped(has)})]
    if len(rows) < len(fitted):
        out.append(f"  ... and {len(fitted) - top} more (summary() shows all)")
    if "d" in has and x.per_time is not None:
        d = x.per_time
        i = chosen(d)
        out += ["", "Royston-Sauerbrei D and R2_D, cross-validated",
                *table_lines({"model": d["model"][i], "time": fmt.format_real(d["time"][i]), "D": num(d["d_cv"][i]), "R2_D": num(d["r2_d_cv"][i])})]
    if x.threshold is not None:
        d = x.threshold
        i = chosen(d)
        out += ["", "Values at the risk cutoffs, cross-validated",
                *table_lines({"model": d["model"][i], "time": fmt.format_real(d["time"][i]), "cutoff": fmt.format_real(d["cutoff"][i]),
                              **{h: num(d[k + "_cv"][i]) for h, k in (("positive",) * 2, ("sensitivity",) * 2, ("specificity",) * 2, ("PPV", "ppv"), ("NPV", "npv"))}})]
    out += ["", "Reading", *_reading(x, tab)]
    if x.effects is not None:
        e = x.effects
        order = {m: i for i, m in enumerate(tab["model"])} if detail else place
        i = sorted((k for k, m in enumerate(e["model"]) if m in order), key=lambda k: order[e["model"][k]])
        out += ["", "Effects of the covariates by model (exp(coefficient), 95% CI; the scale names the ratio of each model)",
                *table_lines({"model": e["model"][i], "term": e["term"][i], "scale": e["scale"][i], "estimate": num(e["estimate"][i]), "ci": ci_text(e["lower"][i], e["upper"][i], 3),
                              "p": pval(e["p"][i])})]
    return [*out, "", "Columns", *_columns(x, tab), "", "NOTE: confidence intervals of a model chosen from this table do not account for the choice."]


def _reading(x, tab):
    """What the table says, in words."""
    out, equal = [], [k for k, e in enumerate(tab["equivalent"]) if e is True]
    names, last = lambda i: "; ".join(tab["model"][i]), float(np.max(x.time))
    late, far = bool(x.grid[-1] > last), x.times[x.times > last]
    end = f"beyond the last observed time ({text(last)})"
    if late:                                                      # no subject under observation at the horizon: no order can be read from the scores
        out.append(f"NOT RELIABLE: the horizon ({rounded3(x.grid[-1])}) is {end}, where nobody is under observation: neither the scores nor the order of the models can be interpreted. Give a "
                   "horizon up to that time.")
    elif len(equal) > 1:
        out.append(f"{len(equal)} models cannot be told apart by their prediction (near best = yes: at most one standard error from the best): {names(equal)}. Choose among them on the question, "
                   "the assumptions and simplicity.")
    elif equal:
        out.append(f"Best prediction: {names(equal)}" + ("; the others are more than one standard error worse." if np.count_nonzero(np.isfinite(tab["ibs_cv"])) > 1 else
                                                         " (the only model with a cross-validated score)."))
    fixed = [k for k in range(len(tab["model"])) if tab["fitted"][k] and fixed_time(x.fits[tab["model"][k]])]
    if fixed:
        out.append(f"No integrated score and no rank for {names(fixed)}: a model of the risk at chosen times gives no risk between them. Compare its Brier score, AUC and calibration at the "
                   'times: x.to_frame("per_time").')
    if len(far) and set(x.measures) & {"auc", "calibration", "d", "threshold"}:
        out.append(f"NOT RELIABLE: t = {', '.join(text(v) for v in far)} is {end}: the columns that are means over the times include it. Give times up to the last observed time.")
    ipa = tab["ipa_cv"][np.isfinite(tab["ipa_cv"])]
    if not late and len(ipa) and ipa.max() < 0.01:
        out.append(f"No model predicts clearly better than no covariates (largest IPA {_percent(ipa.max())[0]}%): the covariates carry little prognostic information here."
                   + ('' if x.goal == "effect" else ' Compare the models on their effects (goal = "effect"), not on prediction.'))
    elif not late and len(ipa):
        weak = [k for k in equal if tab["ipa_cv"][k] <= 0]
        if weak:
            out.append(f"Predicts no better than no covariates (IPA 0 or below), although near the best: {names(weak)}. The difference from the best has a large standard error; it is not small.")
    judged = [k for k in equal if np.isfinite(tab["delta_aic"][k])]
    worse = [k for k in judged if tab["delta_aic"][k] > 10]
    if not late and len(judged) > 1 and worse:
        out.append(f"Among the models near the best, AIC clearly disfavours {names(worse)} (dAIC > 10): similar predictions, but a worse description of the data.")
    fitted = tab["fitted"].astype(bool)
    doubtful = [k for k in np.flatnonzero(fitted) if "PH doubtful" in tab["checks"][k]]
    if doubtful:
        one = [tab["model"][k] for k in doubtful if not isinstance(x.fits[tab["model"][k]], (list, tuple))]        # not the coherent combination of several models
        out.append(f"Proportional hazards are doubtful for {names(doubtful)}" + (f': time_effects(x.fits["{one[0]}"]) shows how the effects change over time.' if one else "."))
    if any("sum of CIFs > 1" in v for v in tab["checks"]):
        out.append("sum of CIFs > 1: for these subjects the model gives incidences of all causes that add up to more than 1, which is impossible; do not use such a fit for their absolute risks "
                   '(directcif(estimation="constrained") keeps the sum at most 1).')
    if x.type == "competing":
        out.append("Cause-specific models describe the rate of the event, Fine-Gray and direct models its cumulative incidence (the risk): for the effect of a covariate on the rate use the "
                   "first, on the risk the second" + ("" if x.goal == "effect" else ' (goal = "effect" shows the effects in every model)') + ".")
    out += [f"Not fitted: {tab['model'][k]}: {tab['checks'][k].removesuffix('.')}." for k in np.flatnonzero(~fitted)]
    return [v for s in out for v in wrap(s, 2, 4)]


def _columns(x, tab):
    """What the columns of the table are."""
    m = x.measures
    out = ["IBS: error of the predicted risk, averaged over time (integrated Brier score; smaller is better).",
           "from best (SE): IBS minus that of the best model, and its standard error over the folds; near best: at most one standard error."]
    if "brier" in m:
        out.append("IPA %: gain over a prediction without covariates (larger is better; 0 = no gain, negative = worse).")
    if "auc" in m:
        out.append("AUC: probability that a subject with the event by t has the higher predicted risk (0.5 = chance), mean over the times; iAUC: averaged over the whole range.")
    if "calibration" in m:
        out.append("calib, ICI: mean absolute difference between predicted and observed risk, in ten risk groups and by a smooth curve, mean over the times (smaller is better).")
    if np.isfinite(tab["aic"]).any():
        out.append("dAIC: AIC minus the smallest, for models with a full likelihood of the same data (" + ("parametric and cure models" if x.type == "single" else
                   "parametric cause-specific, joint and constrained direct models") + "); the others have no comparable likelihood (-).")
    if any("constant effects not tested" in v for v in tab["checks"]):
        out.append("checks: constant effects not tested = the model assumes covariate effects that do not change with time, and no test of this is made here; it is not a finding "
                   "against the model.")
    return [v for s in out for v in wrap(s, 2, 4)]


# ---------------------------------------------------------------------------------------------- report()
AT_TIMES = ("brier_cv", "brier_se_cv", "brier_diff_p_cv", "ipa_cv", "auc_cv", "auc_se_cv", "calib_cv", "oe_cv", "ici_cv", "d_cv", "r2_d_cv")


def method_keys(x):
    """The references of what this scan has used."""
    m, keys = x.measures, ["graf1999", "gerds2006"]
    for k, more in (("brier", ["kattan2018"]), ("auc", ["blanche2013", "heagerty2005"]), ("calibration", ["gerds2014", "austin2020"]), ("d", ["collett2015"]), ("threshold", ["heagerty2000"])):
        keys += more if k in m else []
    keys += ["hastie2009", "akaike1974", "burnham2002", *(["putter2007", "latouche2013"] if x.type == "competing" else []),
             *(TOPICS["cif_coherent"] if "coherent Fine-Gray" in x.table["model"] else []), *(["clayton1978", "klein1992"] if x.cluster_var is not None else [])]
    for name, family in zip(x.table["model"], x.table["family"]):  # penalised models and models of the user: the references of their own methods
        if family in ("penalised", "user") and isinstance(x.fits.get(name), Generics) and hasattr(x.fits[name], "_method_keys"):
            keys += x.fits[name]._method_keys()
    return list(dict.fromkeys(keys))


def _methods(x):
    m, end = x.measures, rounded3(x.grid[-1])
    scored = [f"the integrated Brier score over (0, {end}] with inverse probability of censoring weights (Graf et al. 1999; Gerds and Schumacher 2006)",
              *(s for k, s in (("brier", "the index of prediction accuracy (IPA, 1 minus the ratio to the model without covariates; Kattan and Gerds 2018)"),
                               ("auc", "the time-dependent AUC (Blanche et al. 2013)"),
                               ("calibration", "the calibration error (size-weighted mean absolute difference between predicted and observed risk in ten risk groups; Gerds et al. 2014)"),
                               ("d", "D and R2_D of Royston and Sauerbrei (Collett 2015, Section 3.12.1)"),
                               ("threshold", "the sensitivity, specificity and predictive values at the risk cutoffs (Heagerty et al. 2000)")) if k in m)]
    listed = scored[0] if len(scored) == 1 else f"{', '.join(scored[:-1])} and {scored[-1]}"
    how = "folds stratified by event status" if x.cluster_var is None else (f"folds of whole clusters of {escape(x.cluster_var)}; models with a shared gamma frailty predicted the risk of a "
                                                                          "subject from a new cluster, with the frailty integrated out")
    return (f"<p>Every candidate model was fitted to the full data and in {x.folds}-fold cross-validation ({how}; seed {x.seed}, generator of the C++ core). Prediction was assessed on the "
            f"pooled out-of-fold predictions of the probability of {'the event' if x.type == 'single' else f'cause {x.cause}'}: {listed}"
            f"{f' at t = {shown(x.times)}' if set(m) & {'auc', 'calibration', 'd', 'threshold'} else ''}. The standard error of the difference from the best model is the standard deviation "
            "of the fold-wise differences divided by the square root of the number of folds; models within one standard error of the best are marked as near the best (one-standard-error rule; Hastie "
            "et al. 2009, Section 7.10). AIC (Akaike 1974) is reported only for the models with a full likelihood of the same data. The distance to the non-parametric estimate is the largest "
            f"absolute difference between the average predicted risk and the {'Kaplan-Meier' if x.type == 'single' else 'Aalen-Johansen'} estimate on the evaluation grid.</p>")


def page(x, width, height):
    from . import __version__
    t = x.table
    every = {"model": t["model"], "family": t["family"], "near best": near(t), "IBS": num(t["ibs_cv"], 4), "diff": num(t["diff_best"], 4), "SE": num(t["se_diff"], 4), "IPA %": _percent(t["ipa_cv"]),
             "AUC": num(t["auc_cv"]), "calibration": num(t["calib_cv"]), "distance to non-parametric": num(t["np_distance"]), "dAIC": num(t["delta_aic"], 1), "checks": t["checks"]}
    out = ["<!DOCTYPE html><html><head><meta charset='utf-8'><title>SurvX model scan</title>", STYLE, "</head><body>", "<h1>Model scan</h1>",
           f"<p>survx {__version__} (Python), {datetime.datetime.now():%Y-%m-%d %H:%M}</p>", "<h2>Summary</h2>", f"<pre>{escape(chr(10).join(lines(x, detail=True)))}</pre>",
           "<h2>All models</h2>", html_table({k: v for k, v in every.items() if k not in _dropped(x.measures)}), "<h2>Figures</h2>",
           *(image(functools.partial(x.plot, k), k, width, height) for k in ("ranking", "fit", "brier", "calibration"))]
    if x.per_time is not None:
        p = x.per_time
        out += ["<h2>Measures at each time</h2>",
                html_table({"model": p["model"], "time": p["time"], **{k: pval(p[k]) if k == "brier_diff_p_cv" else num(p[k], 4 if k.startswith("brier") else 3) for k in AT_TIMES if k in p}})]
    if x.effects is not None:
        e = x.effects
        out += ["<h2>Effects of the covariates</h2>",
                html_table({"model": e["model"], "term": e["term"], "scale": e["scale"], **{k: num(e[k]) for k in ("estimate", "lower", "upper")}, "p": pval(e["p"])})]
    refs = sorted((BIB[k][1] for k in method_keys(x)), key=_order)
    return "\n".join([*out, "<h2>Methods</h2>", _methods(x), "<h2>References</h2>", *(f"<p>{escape(r)}</p>" for r in refs), "</body></html>"])
