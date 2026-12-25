"""The printed report of roc_curve() (.roc_lines of r/R/zzf-roc.R)."""
import numpy as np

from . import _format as fmt
from ._evaluate import text
from ._render import ci_text, num, pct, pval, table_lines

ESTIMATORS = {"ipcw": "inverse probability of censoring weighting", "km": "Kaplan-Meier", "nne": "nearest neighbour", "recursive": "recursive estimator",
              "weighted": "weighting of the censored subjects", "cox": "Cox model", "schoenfeld": "smoothed Schoenfeld residuals", "local": "local partial likelihood",
              "regression": "binary regression of the ROC curve", "binormal": "binormal maximum likelihood", "kernel": "kernel smoothing", "empirical": "empirical"}
DESIGNS = {"incident": "incident cases, dynamic controls", "static": "incident cases, static controls", "survival": "cumulative cases, dynamic controls"}


def incidentlike(x):
    """The definitions without predictive values, with AUC(t) at every event time."""
    return x.kind in ("incident", "static")


def general(v, missing="-"):
    """formatC(v, format = "g", digits = 4)."""
    return [missing if np.isnan(k) else f"{k:.4g}" if np.isfinite(k) else "Inf" if k > 0 else "-Inf" for k in np.asarray(v, dtype=float).tolist()]


def _has_intervals(x):
    return not incidentlike(x) and x.interval != "none" or bool(np.isfinite(x.auc["lower"]).any())


def _compared(m):
    return [f"{a} - {b}" for a, b in zip(m["source1"], m["source2"])]


def lines(x):
    binary, lv, a, m, k = x.kind == "binary", pct(x.level), x.auc, x.compare, x.cutoffs

    def when(t):
        return {} if binary else {"time": fmt.format_real(t["time"])}
    out = ([f"ROC analysis of a binary outcome: {x.n} subjects, {x.events} cases", ""] if binary else
           [f"Time-dependent ROC analysis ({DESIGNS[x.kind]}), cause {x.cause}: {x.n} subjects", f"  Estimator: {ESTIMATORS[x.estimator]}" + (f", span {text(x.span)}" if x.span is not None else ""),
            f"  Times: {', '.join(fmt.format_real(x.times))}   subjects with the cause by each time: {', '.join(fmt.format_real(x.events))}", ""])

    def block(head, columns):
        out.extend([head, *table_lines(columns), ""])
    d = {"source": a["source"], **when(a), "AUC": num(a["auc"])}
    if _has_intervals(x):
        d[f"{lv} CI"] = ci_text(a["lower"], a["upper"], 3)
    if "band_lower" in a:
        d["simultaneous band"] = ci_text(a["band_lower"], a["band_upper"], 3)
    block("Area under the ROC curve: HIGHER is better (1 = perfect separation, 0.5 = none)", d)
    if m is not None:
        d = {"comparison": _compared(m), **when(m), "difference": num(m["diff"])}
        if _has_intervals(x) and (x.smooth is None or np.isfinite(m["se"]).any()):
            d.update({f"{lv} CI": ci_text(m["lower"], m["upper"], 3), "p": pval(m["p"])})
        if "band_lower" in m:
            d["simultaneous band"] = ci_text(m["band_lower"], m["band_upper"], 3)
        if "venkatraman" in m:
            d["p (Venkatraman, equal curves)"] = pval(m["venkatraman_p"])
        block("Paired differences of the AUC (same subjects)", d)
    if x.smooth is not None:
        s, normal = x.smooth["table"], x.smooth["method"] == "binormal"
        parts = ({"a": num(s["a"]), "SE(a)": num(s["a_se"]), "b": num(s["b"]), "SE(b)": num(s["b_se"])} if normal else
                 {"bandwidth, controls": general(s["bandwidth_controls"]), "bandwidth, cases": general(s["bandwidth_cases"])})
        block("Binormal curve: TPF = Phi(a + b Phi^-1(FPF))" if normal else "Kernel-smoothed curve", {"source": s["source"], **parts, "empirical AUC": num(s["empirical_auc"])})
    if x.partial is not None:
        p = x.partial
        d = {"source": a["source"], **when(a), "pAUC": num(a["pauc"], 4), "standardised": num(a["pauc_std"])}
        if "pauc_lower" in a:
            d.update({f"{lv} CI of pAUC": ci_text(a["pauc_lower"], a["pauc_upper"], 4), f"{lv} CI of standardised": ci_text(a["pauc_std_lower"], a["pauc_std_upper"], 3)})
        block(f"Partial area for {p['focus']} between {text(p['lo'])} and {text(p['hi'])} (standardised: 1 = perfect, 0.5 = none; McClish 1989)", d)
        if m is not None:
            d = {"comparison": _compared(m), **when(m), "difference": num(m["pauc_diff"], 4)}
            if "pauc_lower" in m:
                d.update({f"{lv} CI": ci_text(m["pauc_lower"], m["pauc_upper"], 4), "p": pval(m["pauc_p"])})
            block("Paired differences of the partial area (same subjects)", d)
    if x.validation is not None:
        v = x.validation
        block("Validated AUC (the model refitted)", {"source": v["source"], "time": fmt.format_real(v["time"]), "apparent": num(v["auc"]), "validated": num(v["auc_validated"])})
    if x.concordance is not None:
        c = x.concordance
        block(f"Concordance index up to time {fmt.format_real(c['tau'][:1], 4)[0]} (AUC(t) weighted over the event times; HIGHER is better)", {"source": c["source"], "C": num(c["concordance"])})
    if x.coefficients is not None:
        c, s = x.coefficients, x.censoring
        block(f"Event time in the sensitivity: {s['link']} model, controls event free at {fmt.format_real([s['tau']], 4)[0]}, rho {text(s['rho'])}",
              {"source": c["source"], "term": c["term"], "estimate": num(c["estimate"])})
    if k is not None:
        first = {"source": k["source"], **when(k), "criterion": k["criterion"]}
        scaled = x.estimator != "binormal"                     # a binormal curve has no thresholds on the scale of the predictor
        d = {**first, **({"threshold": general(k["threshold"])} if scaled else {}), "sens": num(k["sensitivity"]), "spec": num(k["specificity"])}
        if not incidentlike(x):
            d.update({"PPV": num(k["ppv"]), "NPV": num(k["npv"])})
        if "p_adjusted" in k:
            d["adjusted p"] = [p if c == "min_p" else "" for c, p in zip(k["criterion"], pval(k["p_adjusted"]))]
        block("Cut-offs (positive: predictor >= threshold), chosen and evaluated on the same data (optimistic)" if scaled else
              "Chosen points of the curve, chosen and evaluated on the same data (optimistic)", d)
        if "sensitivity_lower" in k:
            drawn = "threshold_lower" in k
            d = dict(first)
            if scaled and drawn:
                fixed = fmt.format_real([float(v) for v in general(k["threshold"], "nan")], trim=True)
                d["threshold"] = [f if np.isnan(low) else f"({a}, {b})" for f, low, a, b in zip(fixed, k["threshold_lower"], general(k["threshold_lower"]), general(k["threshold_upper"]))]
            elif scaled:
                d["threshold"] = general(k["threshold"])
            d.update({"sens": ci_text(k["sensitivity_lower"], k["sensitivity_upper"], 3), "spec": ci_text(k["specificity_lower"], k["specificity_upper"], 3)})
            block(lv + (" confidence rectangles at the thresholds (Zou et al. 1997)" if not drawn else
                        " intervals: bootstrap for the chosen cut-offs, rectangles of Zou et al. (1997) for the given thresholds" if (k["criterion"] == "threshold").any() else
                        " bootstrap intervals of the cut-offs"), d)
    if x.notes:
        out += ["Notes:", *(f"  - {v}" for v in x.notes), ""]
    return out


def method_keys(x):
    """The references of the methods that were used (r/R/references.R)."""
    used = set() if x.cutoffs is None else set(x.cutoffs["criterion"])
    points = ("sens_spec", "max_min", "product", "odds_ratio", "kappa", "minimax", "ppv", "npv", "ppv_npv", "proc01")
    if x.kind == "binary":
        how = ["delong1988"]
    elif x.kind == "survival":
        how = {"ipcw": ["blanche2013", "uno2007", "gerds2006"], "km": ["heagerty2000", "zheng2008"], "nne": ["heagerty2000", "akritas1994", "zheng2008"], "recursive": ["chambless2006"],
               "cox": ["chambless2006", "cox1972"], "weighted": ["li2018"]}[x.estimator]
    else:
        how = {"cox": ["heagerty2005", "saha2010"], "schoenfeld": ["heagerty2005", "saha2010", "grambsch1994"], "local": ["heagerty2005", "saha2010", "cai_sun2003"],
               "regression": ["cai2003"]}[x.estimator]
    return [*(["venkatraman1996"] if x.compare is not None and "venkatraman" in x.compare else []), *(["altman1994"] if "min_p" in used else []),
            *(["thiele2021"] if "youden_bagged" in used else []), *(["fluss2005"] if used & {"youden_normal", "youden_boxcox", "youden_kernel"} else []),
            *(["lopezraton2014"] if used & set(points) else []), *how, *(["youden1950"] if "youden" in used else []), *(["perkins2006"] if "topleft" in used else []),
            *(["lopezraton2014"] if "cost" in used else []), *(["fluss2005"] if x.B and used else []), *(["mcclish1989"] if x.partial is not None else []),
            *(["metz1998"] if x.estimator == "binormal" else []), *(["zou1997"] if x.estimator == "kernel" else []), *(["efron1993"] if x.B else []),
            *(["saha2010"] if x.band is not None and x.kind != "binary" else []), *(["hastie2009", "efron1983"] if x.validation is not None else [])]
