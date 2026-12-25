"""The pages of report() for assess(), compare_models() and model_guide() (r/R/zzz-report.R): the printed summary, the figures, the tables, the methods in
words, the settings, the call and the references. Layout only: every number is one of the result."""
import datetime
import functools
import re

import numpy as np

from . import _assess_report, _compare_report, _scan_report
from ._errors import InvalidInputError
from ._html import escape
from ._html import image as picture
from ._references import BIB
from ._render import ci_text, num, pct, pval, trimmed
from .references import _order

STYLE = ("<style>body{font-family:system-ui,sans-serif;max-width:1150px;margin:2em auto;padding:0 1em;color:#222;line-height:1.5}"
         "table{border-collapse:collapse;font-size:13px;margin:1em 0;display:block;overflow-x:auto}th,td{border-bottom:1px solid #ddd;padding:4px 8px;text-align:right;vertical-align:top}"
         "td{white-space:nowrap}th.t,td.t{text-align:left;white-space:normal}pre{background:#f6f6f6;padding:1em;white-space:pre-wrap;font-size:12px}img{max-width:100%}</style>")
WORDS = {"brier": "Brier", "null": "null model", "ipa": "IPA", "auc": "AUC", "oe": "O/E", "ici": "ICI", "e50": "E50", "e90": "E90", "calib": "calibration", "diff": "difference", "ibs": "IBS",
         "se": "SE", "npar": "parameters", "aic": "AIC", "bic": "BIC", "loglik": "log-likelihood", "holm": "(Holm)", "concordance": "C index", "d": "D", "r2": "R2_D", "ppv": "PPV", "npv": "NPV",
         "lr": "LR", "chisq": "chi-square", "conv": "converged", "cv": "(cross-validated)", "validated": "(validated)"}
COUNTS = {"n", "npar", "df", "pairs", "group", "cause", "cond", "folds_failed", "folds_not_converged"}
HOLM = "The p-values of the differences between all pairs are adjusted within a measure and time by the method of Holm (1979)."


def heading(name):
    """The name of a column in words, part by part: brier_diff_p_cv is "Brier difference p (cross-validated)"."""
    return " ".join(WORDS.get(k, k) for k in ("dAIC" if name == "d_aic" else name.replace("r2_d", "r2")).split("_"))


def cells(v, name):
    v = np.asarray(v)
    if name in ("converged", "valid") or v.dtype.kind == "b":
        return ["-" if k is None or k != k else "yes" if k else "no" for k in v.tolist()]
    if is_text(v):
        return ["-" if k is None or k != k or k == "" else heading(k) if name == "measure" else str(k) for k in v.tolist()]
    if name in COUNTS:
        return num(v, 0)
    if name in ("time", "cutoff", "threshold", "tau"):
        return trimmed(np.asarray(v, dtype=np.float64), missing="-")
    if re.search(r"(^|_)p(_|$)", name):
        return pval(v)
    return num(v, 4 if re.match(r"brier|ibs|difference|se$", name) else 2 if re.match(r"aic|bic|d_aic|loglik|chisq|statistic", name) else 3)


def is_text(v):
    v = np.asarray(v)
    return v.dtype.kind in "US" or v.dtype == object and any(isinstance(k, str) for k in v.tolist())


def table(cols, level=0.95, drop=()):
    """A dict of columns as an HTML table: limits as one column "95% CI" behind their estimate in place of the standard error, texts to the left, numbers to the right."""
    cols = {k: cols[k] for k in cols if k not in drop}
    low = [k for k in cols if re.search(r"(^|_)lower(_cv)?$", k) and k.replace("lower", "upper") in cols]
    gone = {k.replace("lower", w) for k in low for w in ("upper", "se")}
    of = {k.replace("_lower", ""): k for k in low if "_lower" in k and k.replace("_lower", "") in cols}      # brier_lower_cv belongs to brier_cv
    order = [w for k in cols if k not in gone and k not in of.values() for w in ((k, of[k]) if k in of else (k,))]
    head, body, side = [], [], []
    for k in order:
        if k in low:
            digits = 4 if k.startswith("brier") or "ibs" in cols else 3
            lower = np.asarray(cols[k], dtype=np.float64)
            body.append(["-" if m else t for t, m in zip(ci_text(lower, cols[k.replace("lower", "upper")], digits), np.isnan(lower))])
            head.append(heading(k.replace("lower", f"{pct(level)} CI")).strip())
        else:
            body.append(cells(cols[k], k))
            head.append(heading(k))
        side.append(" class='t'" if is_text(cols[k]) else "")
    row = lambda v, tag: "<tr>" + "".join(f"<{tag}{s}>{escape(c)}</{tag}>" for c, s in zip(v, side)) + "</tr>"
    return "<table>" + row(head, "th") + "".join(row(r, "td") for r in zip(*body)) + "</table>"


def columns(t):
    return {k: t[k] for k in t.names}


def tables(get, blocks, level=0.95, drop=None):
    """The blocks of a result that exist, each with its title."""
    out = []
    for k, title in blocks.items():
        try:
            t = get(k)
        except InvalidInputError:
            continue
        if t is not None and len(t):
            out += [f"<h3>{escape(title)}</h3>", table(columns(t), level, (drop or {}).get(k, ()))]
    return out


def listed(v):
    v = list(v)
    return v[0] if len(v) == 1 else f"{', '.join(v[:-1])} and {v[-1]}"


def by_times(times):
    return f"by the time{'s' if len(times) > 1 else ''} {listed(trimmed(times))}"


def page(x, title, summary, figures, parts, methods, keys):
    from . import __version__
    from .methods import methods_used
    used = methods_used(x).table
    refs = sorted((BIB[k][1] for k in dict.fromkeys(keys)), key=_order)
    return "\n".join(["<!DOCTYPE html>", f"<html lang='en'><head><meta charset='utf-8'><title>SurvX: {escape(title)}</title>", STYLE, "</head><body>", f"<h1>{escape(title)}</h1>",
                      f"<p>survx {__version__} (Python), {datetime.datetime.now():%Y-%m-%d %H:%M}</p>", "<h2>Summary</h2>", f"<pre>{escape(chr(10).join(summary))}</pre>",
                      "<h2>Figures</h2>", *figures, *(["<h2>Tables</h2>", *parts] if parts else []), "<h2>Methods</h2>", *(f"<p>{escape(m)}</p>" for m in methods if m),
                      "<h2>Settings</h2>", table({"setting": used["setting"], "value": used["object"]}), "<h2>Code</h2>", "<p>The arguments that differ from their defaults; a text in angle brackets stands for an object of the session.</p>", f"<pre>{escape(x.model_call)}</pre>",
                      "<h2>References</h2>", *(f"<p>{escape(r)}</p>" for r in refs), "</body></html>"])


def measures(m, groups=10):
    """The measures of time to an event in words, shared by assess() and compare_models()."""
    return [text for k, text in (
        ("brier", "The Brier score is the mean squared difference between the outcome and the predicted risk, weighted by the inverse probability of censoring (Graf et al. 1999; Gerds and "
                  "Schumacher 2006); the index of prediction accuracy (IPA) is 1 minus its ratio to the score of a prediction without covariates (Kattan and Gerds 2018)."),
        ("ibs", "The integrated Brier score (IBS) is the average of the Brier score over the range of the times."),
        ("auc", "The time-dependent AUC is the probability that a subject with the event by the time has a higher predicted risk than a subject without it (Blanche et al. 2013)."),
        ("roc", "The ROC curve uses the same definition of cases and controls and the same weights."),
        ("calibration", f"Calibration compares predicted and observed risk: observed over expected (O/E), {groups} groups by predicted risk (Gerds et al. 2014), and the mean (ICI), median (E50) and "
                        "90th percentile (E90) of the absolute difference from a smooth calibration curve (Austin et al. 2020)."),
        ("slope", "The calibration slope is the coefficient of the complementary log-log of the predicted risk in a Cox model for the event (the model of the smooth calibration curve; Austin et "
                  "al. 2020)."),
        ("d", "D and R2_D are the measures of prognostic separation and explained variation of Royston and Sauerbrei (Collett 2015, Section 3.12.1)."),
        ("threshold", "Sensitivity, specificity and the predictive values classify a subject as positive when the predicted risk reaches the cutoff (Heagerty et al. 2000)."),
        ("decision", "The decision curve gives the net benefit of treating the subjects whose predicted risk reaches a threshold, against treating all and treating none (Vickers and Elkin 2006; "
                     "Vickers et al. 2008).")) if k in m]


def sources(m):
    return ["graf1999", "gerds2006", *(["kattan2018"] if "brier" in m else []), *(["blanche2013"] if {"auc", "roc"} & set(m) else []), *(["gerds2014"] if "calibration" in m else []),
            *(["austin2020"] if {"calibration", "slope"} & set(m) else []), *(["collett2015"] if "d" in m else []), *(["heagerty2000"] if "threshold" in m else []),
            *(["vickers2006", "vickers2008"] if "decision" in m else [])]


def _assess_binary(x, m, pairs):
    each = (("brier", "The Brier score is the mean squared difference between the outcome and the predicted probability; the index of prediction accuracy (IPA) is 1 minus its ratio to the score of a "
                      "prediction without covariates (Kattan and Gerds 2018)."),
            ("auc", "The AUC is the probability that a subject with the event has a higher predicted probability than a subject without it; its variance and the tests are those of DeLong et al. "
                    "(1988)."),
            ("calibration", f"Calibration compares predicted and observed probability: observed over expected (O/E), {x.groups} groups by predicted probability, and the mean (ICI), median (E50) and "
                            "90th percentile (E90) of the absolute difference from a smooth curve of a logistic model (Austin et al. 2020; Agresti 2013)."),
            ("slope", "The calibration slope and the calibration in the large come from logistic models of the outcome on the logit of the predicted probability (Steyerberg et al. 2004)."),
            ("threshold", "Sensitivity, specificity and the predictive values classify a subject as positive when the predicted probability reaches the cutoff."),
            ("decision", "The decision curve gives the net benefit of treating the subjects whose predicted probability reaches a threshold, against treating all and treating none (Vickers and Elkin "
                         "2006)."))
    return ([f"The predicted probabilities of a binary outcome ({x.outcome['name']}, event: {x.outcome['case']}) were evaluated in {x.n} subjects.", *(t for k, t in each if k in m),
             HOLM.replace(" and time", "") if pairs else "", f"Validation: {x.validation['info']}." if x.validation is not None else "", f"Intervals have level {pct(x.level)}."],
            [*x._method_keys(), *(["kattan2018"] if "brier" in m else []), *(["holm1979"] if pairs else [])])


def _assess_methods(x):
    m = list(x.measures)
    pairs = len(x.labels) > 1 and bool({"brier", "auc", "ibs"} & set(m))
    if x.outcome is not None:
        return _assess_binary(x, m, pairs)
    c = x.cindex_info if "cindex" in m else None
    uno = c is not None and c["method"] == "uno"
    late = "" if x.landmark is None else f" still at risk at the landmark time {trimmed([x.landmark])[0]}"
    return ([f"The predicted risk of cause {x.cause} {by_times(x.times)} was evaluated in {x.n} subjects{late}.", *measures(m, x.groups),
             "" if c is None else f"The concordance index is that of {'Uno et al. (2011), weighted by the inverse probability of censoring' if uno else 'Harrell et al. (1982)'}; it ranks over the whole "
                                  "follow-up and is no measure of the risk at one time (Blanche et al. 2019).",
             f"Censoring weights: {x.censoring['label']}.", HOLM if pairs else "", f"Validation: {x.validation['info']}." if x.validation is not None else "", f"Intervals have level {pct(x.level)}."],
            [*x._method_keys(), *sources(m), *([] if c is None else ["uno2011" if uno else "harrell1982", "blanche2019"]), *(["holm1979"] if pairs else []),
             *([] if x.validation is None else ["hastie2009", *(["efron1983", "harrell1996"] if x.validation["method"] == "bootstrap" else [])])])


def assessment(x, width, height):
    plain, m, figures = x.outcome is not None, x.measures, []

    def show(what, name, **more):
        figures.append(picture(functools.partial(x.plot, what, **more), name, width, height, say=True))
    if x.calibration is not None:
        for u in [None] if plain else x.times:
            show("calibration", "calibration" if plain else f"calibration at time {trimmed([u])[0]}", **({} if plain else {"time": u}))
    for k, name in (("brier", "Brier score"), ("auc", "AUC"), ("roc", "ROC curve"), ("decision", "decision curve")):
        if (getattr(x, k) is not None) if k in ("roc", "decision") else k in m:
            show(k, name)
    show("risk", "distribution of the predicted risks")
    names = x.table.names
    blocks = {"table": "Measures", "integrated": "Integrated Brier score", "concordance": "Concordance index", **({"slope": "Calibration slope and calibration in the large"} if plain else {}),
              "d": "D and R2_D", "threshold": "Values at the cutoffs", "differences": "Differences between the sources", "validation": "Validation",
              "validation_threshold": "Validated values at the cutoffs"}
    if len(names) <= (1 if plain else 2):
        del blocks["table"]
    drop = {"table": [k for k in names if "_diff" in k or k == "reference" or plain and k.startswith("slope")], "integrated": ("diff", "diff_se", "diff_p")}
    return page(x, "Assessment of predicted risks", _assess_report.lines(x, True), figures, tables(x._block, blocks, x.level, drop), *_assess_methods(x))


def comparison(x, width, height):
    m, cv, t = x.measures, x.folds >= 2, x.table
    figures = [picture(functools.partial(x.plot, k), name, width, height, say=True) for k, name, of in (("ipa", "IPA", "brier"), ("auc", "AUC", "auc"),
               ("calib_error", "calibration error", "calibration"), ("ibs", "integrated Brier score", "ibs")) if of in m] or ["<p>The measures of this comparison are tables; no figure is drawn.</p>"]
    differs = lambda v, key="_diff": [k for k in v if key in k or k.startswith("reference")]
    diffs = differs(t.names)
    crossed = [k for k in t.names if k.endswith("_cv") and k not in diffs]
    apparent = [k for k in t.names if k not in ("model", "time", *crossed, *diffs)]
    parts = []
    if crossed:
        parts += ["<h3>Cross-validated measures</h3>", table({re.sub("_cv$", "", k): v for k, v in columns(t).items() if k not in apparent and k not in diffs})]
    if apparent:
        parts += ["<h3>Apparent measures (the data of the fit)</h3>", table(columns(t), drop=[*crossed, *diffs])]
    parts += tables(x._block, {"integrated": "Integrated Brier score", "threshold": "Values at the cutoffs", "differences": "Differences between the models",
                               "lr": "Likelihood-ratio tests of nested models", "fit": "Fits to the full data"}, drop={"integrated": [] if x.integrated is None else differs(x.integrated.names, "diff")})
    pairs = len(x.fit) > 1 and bool({"brier", "auc", "ibs"} & set(m))
    late = "" if x.landmark is None else f", in the {x.landmark['n']} subjects still at risk at the landmark time {trimmed([x.landmark['s']])[0]}"
    times = np.array(list(dict.fromkeys(np.asarray(t["time"], dtype=np.float64).tolist())))
    methods = [f"The models were compared by the predicted risk of cause {x.cause} {by_times(times)}{late}.",
               f"Every model was fitted to the full data and refitted in {x.folds}-fold cross-validation; the cross-validated measures use the predictions for the subjects left out, pooled over the folds "
               "(Hastie et al. 2009, Section 7.10). Apparent measures use the data of the fit and are too favourable." if cv else
               "Every model was fitted once; the measures are apparent (the data of the fit) and too favourable for a model with many parameters: cross-validation (folds = 5) corrects this.",
               *measures(m), HOLM if pairs else "", "Censoring weights: Kaplan-Meier estimate of the censoring distribution."]
    return page(x, "Comparison of prediction models", _compare_report.lines(x), figures, parts, methods, [*sources(m), *(["hastie2009"] if cv else []), *(["holm1979"] if pairs else [])])


def guide(x, width, height):
    from .model_guide import _event_parts
    from ._formula import terms_formula
    from ._rlang import parse_formula
    outcome = _event_parts(parse_formula(x.call_formula))
    if outcome is None:
        what = []
    elif x.K > 1:
        what = ["incidence", *(["ratios"] if terms_formula(parse_formula(x.call_formula), data_names=list(x.call_data)).term_labels else [])]
    else:
        what = ["hazard"] if "entry" in outcome else [*(["survival"] if x.fits else []), "hazard", "loglog"]
    names = {"survival": "survival", "hazard": "hazard", "loglog": "log cumulative hazard", "incidence": "cumulative incidence", "ratios": "hazard ratios"}
    figures = [picture(functools.partial(x.plot, k), names[k], width, height, say=True) for k in what]
    if x.comparison is not None:
        figures.append(picture(x.comparison.plot, "cross-validated comparison", width, height, say=True))
    if x.scan is not None:
        figures.append(picture(functools.partial(x.scan.plot, "ranking"), "ranking of the scan", width, height, say=True))
    parts = tables(x.table, {"models": "Functions of the package for this question", "route": "Kind of model", "families": "Parametric families", "nested": "Likelihood-ratio tests of nested families",
                             "directcif": "Parametric cumulative incidence", "checks": "Tests of proportional hazards"}, drop={"checks": ["cause"] if x.K == 1 else []})
    if x.scan is not None:
        parts += ["<h3>Scan of candidate models (model_scan())</h3>", f"<pre>{escape(chr(10).join(_scan_report.lines(x.scan)))}</pre>"]
    methods = ["The question (the aim and, with competing events, the estimand) was stated by the user and was not read from the data. The kind of model follows from published rules: Latimer (2011) and "
               "Rutherford et al. (2020) for extrapolation and the choice of a parametric family, Austin et al. (2016), Austin and Fine (2017) and Latouche et al. (2013) for competing events.",
               f"Proportional hazards were tested for every covariate of the models that answer the question; the p-values are adjusted by the method of Holm (1979) and compared with {trimmed([x.alpha])[0]}."
               if x.checks is not None else "",
               "Parametric models were fitted by maximum likelihood and compared by the AIC; models within 2 of the smallest have substantial support (Burnham and Anderson 2004). The fit to the observed "
               "data does not show that an extrapolation is plausible." if x.families is not None or x.direct is not None else "",
               "Predictions were compared by cross-validation." if x.comparison is not None or x.scan is not None else "",
               "The guide gives reasons and does not decide. Inference after the choice of a model on the same data has none of the guarantees of a model chosen in advance (Berk et al. 2013)."]
    return page(x, "Model guide", x._lines(True), figures or ["<p>The figures of a guide need exact or right-censored times; turnbull() draws the curve of interval-censored times.</p>"], parts, methods,
                x._method_keys())
