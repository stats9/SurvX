"""The candidate models of model_scan() (.scan_candidates and .scan_select of r/R/scan.R). Every candidate is a call of a function of the package."""
from collections import namedtuple

import numpy as np

from . import _core, _ew
from ._crossfit import model_risk
from ._errors import InvalidInputError, InvalidTypeError
from ._rlang import Call, call_name, deparse, parse_formula
from .coherent import cif_coherent
from .compare import sx_model
from .cox import cox
from .csc import csc
from .cure import cure
from .directcif import directcif
from .fg_path import PENALTIES
from .rforest import SPLITS
from .finegray import fg
from .nonparametric import km
from .parametric import LABELS, parsurv

FAMILIES = ("cox", "parsurv", "cure", "csc", "fg", "directcif", "cif_coherent", "rforest", "fg_path")
Model = namedtuple("Model", "name family lik fit kind risk", defaults=(None,))
SEMI, FULL, DIRECT = "semi-parametric", "parametric (full likelihood)", "direct, weighted"
RICH = 50                                                         # events of the cause for the flexible models
PAR = (("exponential", "PH"), ("weibull", "PH"), ("gompertz", "PH"), ("lognormal", "AFT"), ("loglogistic", "AFT"))
KINDS = {"cox_frailty": "cox", "parsurv_frailty": "parsurv", "csc_par": "csc", "coherent": "cif_coherent", "direct_joint": "directcif", "direct_weighted": "directcif",
         "direct_constrained": "directcif"}


def without(formula, terms, one_sided=False):
    """The formula without the additive terms that are calls of the given names."""
    node = parse_formula(formula)

    def strip(x):
        if isinstance(x, Call) and call_name(x) in ("+", "(") and x.args:
            kept = [k for k in map(strip, x.args) if k is not None]
            return kept[0] if len(kept) == 1 else Call("+", kept) if kept else None
        return None if isinstance(x, Call) and call_name(x) in terms else x
    right = strip(node.args[-1])
    right = "1" if right is None else deparse(right)
    return "~ " + right if one_sided else f"{deparse(node.args[0])} ~ {right}"


def plateau(time, status):
    """A plateau of the Kaplan-Meier curve (a screening rule, not a test): flat over the last fifth of follow-up or more, at least 10% of the subjects event-free at
    its end, and at least 10 subjects censored after the last event."""
    any_event = (status > 0).astype(np.int32)
    last, end = _core.reduce(_core.MAX, time[status > 0]), _core.reduce(_core.MAX, time)
    curves = km("Event(time, status) ~ 1", {"time": time, "status": any_event}).curves
    left = next(iter(curves.values()))["surv"][-1]
    return bool(_ew.ew(_ew.GE, _ew.ew(_ew.SUB, end, last), _ew.ew(_ew.MUL, 0.2, end))) and bool(left >= 0.1) and int(np.count_nonzero(time > last)) >= 10


def coherent_risk(fits, d, times, cause):
    """The incidence of the cause from the Fine-Gray models of all causes, made coherent."""
    e = cif_coherent(*fits, newdata=d, times=times, interval=False).estimates
    return e["coherent"][e["cause"] == cause].reshape(-1, len(times))


def _single(depth, ev, level, frailty):
    rich, out = ev >= RICH, []
    if frailty:                                                  # shared frailty, and for comparison the models with the clusters ignored; the risks are those of a new cluster
        plain = lambda f: without(f, ("frailty",))
        out += [Model("Cox + frailty", SEMI, "partial", lambda f, d: cox(f, d), "cox_frailty"), Model("Cox, clusters ignored", SEMI, "partial", lambda f, d: cox(plain(f), d), "cox")]
        out += [Model(f"parametric {LABELS[b]} ({s}) + frailty", FULL, "full", lambda f, d, b=b, s=s: parsurv(f, d, baseline=b, scale=s), "parsurv_frailty")
                for b, s in (*PAR, *([("rp", "PH")] if depth != "quick" and rich else []))]
        out.append(Model("parametric Weibull (PH), clusters ignored", FULL, "full", lambda f, d: parsurv(plain(f), d, baseline="weibull", scale="PH"), "parsurv"))
        if level:
            out.append(Model("cure mixture Weibull, clusters ignored", FULL, "full", lambda f, d: cure(plain(f), d, baseline="weibull", type="mixture"), "cure"))
        return out
    out.append(Model("Cox", SEMI, "partial", lambda f, d: cox(f, d), "cox"))
    more = [*([("gengamma", "AFT"), ("rp", "PH")] if depth != "quick" and rich else []), *([("pwexp", "PH")] if depth == "full" and rich else [])]
    out += [Model(f"parametric {LABELS[b]} ({s})", FULL, "full", lambda f, d, b=b, s=s: parsurv(f, d, baseline=b, scale=s), "parsurv") for b, s in (*PAR, *more)]
    if level:
        every = ["weibull"] if depth == "quick" else list(LABELS) if depth == "full" and rich else ["weibull", "lognormal"]
        out += [Model(f"cure {t} {LABELS[b]}", FULL, "full", lambda f, d, b=b, t=t: cure(f, d, baseline=b, type=t), "cure")
                for b in every for t in (("mixture", "nonmixture") if depth == "full" else ("mixture",))]
    return out


def _competing(cause, depth, ev, K):
    rich = ev >= RICH
    every = depth == "full" and rich                              # every distribution, link and estimator of the package
    out = [Model("cause-specific Cox", SEMI, "partial", lambda f, d: csc(f, d), "csc"), Model("Fine-Gray", SEMI, "pseudo", lambda f, d: fg(f, d, cause=cause), "fg")]
    out += [Model(f"cause-specific {LABELS[b]}", FULL, "full", lambda f, d, b=b: csc(f, d, baseline=b), "csc_par")
            for b in (["weibull"] if depth == "quick" else list(LABELS) if every else ["weibull", "lognormal", *(["rp"] if rich else [])])]
    direct = [("gompertz", "PH", "joint"), ("gompertz", "PO", "joint"), ("gompertz", "PH", "weighted"), ("gompertz", "PO", "weighted")]
    if depth != "quick":
        direct += [("gompertz", "PH", "constrained"), *([("gompertz", "GOR", "weighted"), ("mix_weibull", "PH", "weighted")] if rich else [])]
    direct = [(*s, "weibull" if s[2] == "constrained" else "logistic") for s in direct]
    if every:
        for b in ("gompertz", "gompertz3", "weibull", "mix_weibull", "mix_loglogistic", "mix_lognormal", "logistic3", "spline"):
            direct += [(b, link, e, "logistic") for link in ("PH", "PO", "GOR") for e in ("joint", "weighted")]
            if b not in ("weibull", "spline"):                    # the constrained model needs a plateau
                direct.append((b, "PH", "constrained", "weibull"))
        direct += [("gompertz", "PH", "constrained", g) for g in ("logistic", "loglogistic", "lognormal")]
    for b, link, e, g in dict.fromkeys(direct):
        out.append(Model(f"direct {b} {link}, {e}" + (f" (G {g})" if e == "constrained" and g != "weibull" else ""), DIRECT if e == "weighted" else FULL,
                         "pseudo" if e == "weighted" else "full",
                         lambda f, d, b=b, link=link, e=e, g=g: directcif(f, d, baseline=b, link=link, estimation=e, cause=cause, cond=g), "direct_" + e))
    if depth == "full":
        out.append(Model("coherent Fine-Gray", SEMI, "pseudo", lambda f, d: [fg(f, d, cause=k) for k in range(1, K + 1)], "coherent", coherent_risk))
    if depth != "quick" and rich:                                 # time ratios of the competing causes for all covariates
        out.append(Model("direct gompertz PH, constrained, timing", FULL, "full",
                         lambda f, d: directcif(f, d, baseline="gompertz", link="PH", estimation="constrained", cause=cause, cond="weibull",
                                                timing=without(f, ("offset", "strata", "cluster"), one_sided=True)), "direct_constrained"))
    return out


def select(families, single, cause, depth, ev, level, K, frailty, seed):
    """The candidates of families =: "auto" (those of the depth), "none" (only models =), or names of families, which keep their candidates only."""
    said = '"auto", "none" or any of ' + ", ".join(f'"{k}"' for k in FAMILIES)
    families = [families] if isinstance(families, str) else families
    if not isinstance(families, (list, tuple, np.ndarray)) or not len(families) or not all(isinstance(k, str) for k in families):
        raise InvalidTypeError("families must be " + said)
    families = [str(k) for k in families]
    if families == ["none"]:
        return []
    auto = families == ["auto"]
    if not auto:
        fits = (("cox", "parsurv", "cure") if frailty else ("cox", "parsurv", "cure", "rforest", "fg_path") if single else
                ("csc", "fg", "directcif", "cif_coherent", "rforest", "fg_path"))
        for k in families:
            if k not in FAMILIES:
                raise InvalidInputError(f'families: "{k}" is not a model family; give {said}')
        for k in families:
            if k not in fits:
                raise InvalidInputError(f'families: "{k}" does not apply to {"a formula with frailty()" if frailty else "one event type" if single else "competing risks"}; the families '
                                        "for these data are " + ", ".join(f'"{f}"' for f in fits))
    every = _single(depth, ev, level or "cure" in families, frailty) if single else _competing(cause, depth, ev, K)
    if "cif_coherent" in families and depth != "full":           # a family with one model is complete at every depth
        every += [m for m in _competing(cause, "full", ev, K) if m.kind == "coherent"]
    if not auto:
        every = [m for m in every if KINDS.get(m.kind, m.kind) in families]
    if "rforest" in families or auto and depth == "full" and not frailty:
        for v in SPLITS if depth == "full" else (None,):
            spec = sx_model("rforest", rng=seed, **({} if v is None else {"splitmethod": v}))
            every.append(Model(spec.name if v is None else f"random forest ({v} splits)", "random forest", "none", lambda f, d, spec=spec: spec(f, d, cause=cause), "user"))
    if "fg_path" in families or auto and depth == "full" and not frailty:
        for v in PENALTIES if depth == "full" else (None,):
            spec = sx_model("fg_path", rng=seed, **({} if v is None else {"penalty": v}))
            every.append(Model(spec.name, "penalised", "pseudo", lambda f, d, spec=spec: spec(f, d, cause=cause), "user"))
    return every


def risk_of(model, fit, d, times, cause):
    return (model.risk or model_risk)(fit, d, times, cause)
