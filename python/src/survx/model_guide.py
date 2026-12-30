"""model_guide() (r/R/zzl-model-guide.R, zzm-model-guide-plot.R): the question (goal, estimand) is asked, never read from the data; the result is a route with the rule and the
evidence, a table of every model of the package for that question with the calls to run, the family step of a parametric model, and the checks that were run. Orchestration only:
every fit and every number comes from a public function. The tables of the models are generated from the R package (_guide_tables.py).
Sources: Latimer (2011, 2013) = NICE DSU TSD 14; Rutherford et al. (2020) = NICE DSU TSD 21; Austin, Lee and Fine (2016), Table 3; Austin and Fine (2017); Latouche et al. (2013);
Andersen et al. (2012); Cox et al. (2007); Burnham and Anderson (2004); Berk et al. (2013)."""
import warnings

import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._args import public
from ._crossfit import complete_data, converged
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check
from ._formula import _all_vars, sx_frame, terms_formula
from ._guide_tables import CAPS, DIRECT, ROWS, SHAPES
from ._lib import lib
from ._plot._curves import numbers_at_risk
from ._plot._figure import LINES, MARKERS, PALETTE, _Ruler, figure
from ._plot._forest import axis_of_ratios
from ._references import TOPICS
from ._result import Result
from ._render import num
from ._reval import Env
from ._rlang import Call, Sym, call_name, deparse, parse_formula
from ._rng import resolve_seed
from ._rvalues import Factor, as_factor, column_names
from ._scan_candidates import plateau as has_plateau
from ._scan_report import wrap as _wrap
from ._settings import Record, call_text
from ._validate import scalar, whole
from .compare import compare_models, sx_model, without
from .cox import cox
from .csc import csc
from .directcif import directcif
from .finegray import fg
from .hazard import hazard_np
from .methods import estimates
from .nonparametric import aj, km
from .parametric import parsurv
from .ph_test import ph_test
from .results import Table
from .scan import ScanSummary, model_scan

GOALS = ("effect", "prediction", "extrapolation", "description")
ROLES = {"R": "recommended", "A": "alternative", "N": "not for this question"}
TITLES = {"km": "Kaplan-Meier curve", "hazard_np": "smoothed hazard", "cox": "Cox proportional hazards regression", "parsurv": "parametric survival model", "cure": "cure model",
          "turnbull": "survival curve from interval-censored times", "rmst": "restricted mean survival time", "pseudo_glm": "regression at fixed times", "landmark": "dynamic prediction",
          "rforest": "random forest", "causal_forest": "differences in the effect of a treatment", "aj": "cumulative incidence curves", "csc": "cause-specific hazards, the rate of each event",
          "fg": "Fine-Gray model of the cumulative incidence", "directcif": "parametric model of the cumulative incidence", "cifreg_binom": "effects on the cumulative incidence at chosen times",
          "rmtl": "restricted mean time lost", "fg_path": "penalised Fine-Gray model"}
AIMS = {"effect": "the effect of a covariate or treatment", "prediction": "the risk of new subjects", "extrapolation": "beyond the follow-up", "description": "describe the data"}
WORDS = {"entry": "delayed entry", "interval": "interval-censored times", "cluster": "cluster()", "strata": "strata()", "offset": "offset()", "frailty": "frailty()"}
ORDER = ("recommended", "alternative", "not for this data", "not for this question")
FRAMES = {"models": "models", "route": "route", "profile": "profile", "families": "families", "nested": "nested", "checks": "checks", "directcif": "direct"}
FIGURES = ("auto", "loglog", "hazard", "survival", "incidence", "ratios")
NAN = float("nan")
STATUS = ".mg_s"


# ---------------------------------------------------------------------------------------------- numbers and tables
def _num(v, digits=4):
    """format(signif(v, digits)); a dash for a missing value."""
    return "-" if v is None or np.isnan(v) else fmt.format_real([float(_ew.ew(_ew.SIGNIF, float(v), digits))])[0]


def _nums(x, digits=4):
    return [_num(v, digits) for v in x]


def _is(code, a, b):
    return bool(_ew.ew(code, a, b))


def _table(rows, text):
    """A table from its rows (dicts with the same names); None without a row."""
    return Table({k: np.array([r[k] for r in rows], dtype=object if k in text else float) for k in rows[0]}) if rows else None


def _holm(p):
    p = np.asarray(p, dtype=np.float64)
    out, ok = np.full(len(p), NAN), ~np.isnan(p)
    if ok.any():
        some = np.empty(int(np.count_nonzero(ok)))
        check(lib.sc_p_adjust_holm(len(some), np.ascontiguousarray(p[ok]), some), "p-value adjustment")
        out[ok] = some
    return out


# ---------------------------------------------------------------------------------------------- formulas
def _event_parts(node):
    """The arguments of Event() in the response by name: time, status, entry, timefix; None for another response."""
    left = node.args[0]
    if call_name(left) != "Event":
        return None
    out = {k: a for k, a in zip(left.names, left.args) if k is not None}
    free = iter([k for k in ("time", "status", "entry", "timefix") if k not in out])
    return out | {next(free): a for k, a in zip(left.names, left.args) if k is None}


def _cause_formula(formula):
    """The formula with the response made 0/1 for one cause; the status is the column STATUS of the data."""
    node = parse_formula(formula)
    parts = _event_parts(node) | {"status": Sym(STATUS)}
    return deparse(Call("~", [Call("Event", list(parts.values()), list(parts)), node.args[1]]))


def _group_formula(formula, data):
    """The formula for the estimators without covariates: the first factor, text or logical covariate gives the groups, otherwise one group."""
    node, env = parse_formula(formula), Env(data, train=False)
    group = next((v for v in _all_vars(node.args[1]) if v in env.names and _is_group(env.get(v))), None)
    return deparse(Call("~", [node.args[0], Sym(group) if group else parse_formula("~ 1").args[-1]])), group


def _is_group(v):
    return isinstance(v, Factor) or np.asarray(v).dtype.kind in "bOUS"


def _typical(formula, data):
    """Typical covariate values (numeric: mean; factor or text: first level, as in the model matrix; logical: False) for the predicted curves."""
    env, out = Env(data, train=False), {}
    for v in _all_vars(parse_formula(formula).args[1]):
        if v in env.names:
            x = env.get(v)
            logical = isinstance(x, Factor) and x.logical or not isinstance(x, Factor) and np.asarray(x).dtype.kind == "b"
            out[v] = np.array([False]) if logical else np.array([as_factor(x).levels[0]], dtype=object) if _is_group(x) else _core.col_means(np.asarray(x, dtype=np.float64).reshape(-1, 1))
    return out or {"row": np.array([1.0])}                        # no covariates: every subject is the typical one


# ---------------------------------------------------------------------------------------------- the steps
def _quiet(call):
    """The value of a call without its warnings, or the error."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            return call()
        except SurvXError as e:
            return e


def _support(d_aic):
    """Within 2 of the smallest AIC: substantial support, above 10 essentially none (Burnham and Anderson 2004, Table 1 and p. 271)."""
    return [None if np.isnan(v) else "substantial" if _is(_ew.LE, v, 2) else "less" if _is(_ew.LE, v, 10) else "essentially none" for v in d_aic]


def _differences(aic, groups=None):
    out, groups = np.full(len(aic), NAN), np.zeros(len(aic)) if groups is None else np.asarray(groups)
    for g in dict.fromkeys(groups.tolist()):
        i = (groups == g) & ~np.isnan(aic)
        if i.any():
            out[i] = _ew.ew(_ew.SUB, aic[i], _core.reduce(_core.MIN, aic[i]))
    return out


def _criteria(m, events):
    """Parameters (with frailty() its variance too), log-likelihood, AIC and BIC with the number of events."""
    v = m.logLik()
    return int(v.df), float(v), *_core.info_criteria(float(v), v.df, events)


def _family_fit(b, formula, data):
    return parsurv(formula, data, baseline="rp", df=int(b[2:])) if b.startswith("rp") else parsurv(formula, data, baseline=b)


def _family_step(formula, data, K, cause, times, events, status):
    if K > 1:
        formula, data = _cause_formula(formula), {**{str(k): data[k] for k in column_names(data)}, STATUS: (status == cause).astype(np.int32)}
    typical, fits, rows = _typical(formula, data), {}, []
    for b in SHAPES:
        m = _quiet(lambda: _family_fit(b, formula, data))
        r = dict(family=b, hazard=SHAPES[b], npar=NAN, loglik=NAN, aic=NAN, bic=NAN, converged=None, note="")
        rows.append(r)
        if isinstance(m, SurvXError):
            r["note"] = str(m)
            continue
        fits[b] = m
        r.update(zip(("npar", "loglik", "aic", "bic"), _criteria(m, events)), converged=converged(m))
    cols = {**_table(rows, ("family", "hazard", "converged", "note")).to_dict()}
    cols["d_aic"] = _differences(cols["aic"])
    cols["support"] = np.array(_support(cols["d_aic"]), dtype=object)
    S = np.full((len(rows), len(times)), NAN)
    for i, b in enumerate(SHAPES):
        s = _quiet(lambda: fits[b].predict(typical, times=times, type="survival")) if b in fits else None
        if s is not None and not isinstance(s, SurvXError):
            S[i] = np.asarray(s, dtype=np.float64)[0]
    return Table({**cols, **{f"S({fmt.format_real([t])[0]})": S[:, j] for j, t in enumerate(times)}}), fits


def _direct_step(formula, data, K, cause, horizon, events):
    """The parametric cumulative incidence of every cause, joint likelihood of all causes (Jeong and Fine 2006, 2007), and constrained with a logistic or a Weibull distribution
    of the time of the other causes. The incidences of all causes of a typical subject must add up to at most 1 at the horizon."""
    typical, rows = _typical(formula, data), []
    for baseline, link, estimation, cond in DIRECT:
        more = {"cond": cond} if cond else {}
        m = _quiet(lambda: directcif(formula, data, baseline=baseline, link=link, estimation=estimation, cause=cause, **more))
        r = dict(baseline=baseline, link=link, estimation=estimation, cond=cond, npar=NAN, loglik=NAN, aic=NAN, bic=NAN, converged=None, cif_horizon=NAN, sum_horizon=NAN, note="")
        rows.append(r)
        if isinstance(m, SurvXError):
            r["note"] = str(m)
            continue
        r.update(zip(("npar", "loglik", "aic", "bic"), _criteria(m, events)), converged=converged(m))
        cif = [_quiet(lambda: m.predict(typical, times=[horizon], cause=k)) for k in range(1, K + 1)]
        cif = np.array([NAN if isinstance(v, SurvXError) else float(np.asarray(v)[0, 0]) for v in cif])
        r.update(cif_horizon=cif[cause - 1], sum_horizon=NAN if np.isnan(cif).any() else _core.reduce(_core.SUM, cif))
    cols = _table(rows, ("baseline", "link", "estimation", "cond", "converged", "note")).to_dict()
    # the difference of AIC is taken inside each estimation and form of the other causes: the constrained likelihood has a restricted parameter space
    cols["d_aic"] = _differences(cols["aic"], [f"{r['estimation']} {r['cond']}" for r in rows])
    cols["support"] = np.array(_support(cols["d_aic"]), dtype=object)
    cols["valid"] = np.array([None if np.isnan(v) else _is(_ew.LE, v, 1 + 1e-8) for v in cols["sum_horizon"]], dtype=object)
    return Table(cols)


def _nested(families):
    """Nested pairs only: inside the generalized gamma the Weibull is Q = 1, the log-normal Q = 0 and the exponential Q = 1 with scale 1 (Cox et al. 2007, sec. 2; Prentice 1974);
    the exponential is the Weibull with shape 1. Never between different distributions (Latimer 2011, sec. 3.3)."""
    ll = {b: v if c is True and not np.isnan(v) else None for b, v, c in zip(families["family"], families["loglik"], families["converged"])}
    rows = []
    for large, small, df in (("gengamma", "weibull", 1), ("gengamma", "lognormal", 1), ("gengamma", "exponential", 2), ("weibull", "exponential", 1)):
        r = dict(larger=large, smaller=small, df=df, statistic=NAN, p=NAN, note="")
        rows.append(r)
        if ll[large] is None or ll[small] is None:
            r["note"] = "a model did not converge"
        elif _is(_ew.LT, ll[large], _ew.ew(_ew.SUB, ll[small], 1e-6)):
            r["note"] = "the larger model has the smaller likelihood (not converged to the maximum)"
        else:
            (r["statistic"],), (r["p"],) = _core.lr_test(ll[large], ll[small], df)
    return _table(rows, ("larger", "smaller", "note"))


def _checks(formula, data, K, estimand, cause):
    """Tests of proportional hazards of the models that answer the question (Latouche et al. 2013: check them for both models)."""
    rows, notes, fg_fit = [], [], None
    calls = {"cox()": lambda: cox(formula, data)} if K == 1 else \
        {**({"csc()": lambda: csc(formula, data)} if estimand != "risk" else {}), **({"fg()": lambda: fg(formula, data, cause=cause)} if estimand != "rate" else {})}
    for label, call in calls.items():
        m = _quiet(call)
        if isinstance(m, SurvXError):
            notes.append(f"{label} not fitted for the check: {m}")
            continue
        fg_fit = m if label == "fg()" else fg_fit
        try:
            t = ph_test(m).table
        except SurvXError as e:
            notes.append(f"proportional hazards of {label} not tested: {e}")
            continue
        rows += [dict(model=label, cause=float(cause) if label == "fg()" else t["cause"][i], term=v, chisq=t["chisq"][i], df=t["df"][i], p=t["p"][i]) for i, v in enumerate(t["term"]) if v != "GLOBAL"]
    out = _table(rows, ("model", "term"))
    # several tests are read together, so the verdict uses the p-values adjusted by the method of Holm (1979) over all of them
    return None if out is None else Table({**out.to_dict(), "p_holm": _holm(out["p"])}), notes, fg_fit


def _fg_sum(fit, formula, data, K, cause, horizon):
    """Separate Fine-Gray models of all causes put no bound on the sum of their incidences (Austin et al. 2022): the share of the subjects for whom they add up to more
    than 1 at the horizon, as a sentence; None when there is none or a model cannot be fitted."""
    if fit is None:
        return None
    total = None
    for k in range(1, K + 1):
        m = fit if k == cause else _quiet(lambda k=k: fg(formula, data, cause=k))
        if isinstance(m, SurvXError):
            return None
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r = np.ascontiguousarray(m.predict(times=horizon), dtype=np.float64).reshape(-1)
        except SurvXError:
            return None
        total = r if total is None else _ew.ew(_ew.ADD, total, r)
    s = total[np.isfinite(total)]
    over = _ew.ew(_ew.GT, s, 1 + 1e-8)
    if not over.any():
        return None
    share = _ew.ew(_ew.MUL, _ew.ew(_ew.DIV, np.count_nonzero(over), len(s)), 100)
    return (f"Separate fg() models of all causes give incidences that add up to more than 1 at time {_num(horizon)} for {_num(share, 3)}% of the subjects (largest sum "
            f"{_num(_core.reduce(_core.MAX, s), 3)}), which is impossible (Austin et al. 2022): do not report absolute risks of several causes from them; cifreg_binom(exposure=) and "
            'directcif(estimation="constrained") keep the sum below 1, and cif_coherent() repairs it.')


# ---------------------------------------------------------------------------------------------- the tables of the guide
def _relax(formula, data, terms):
    """What can be done about the covariates whose effect is not proportional: a numeric column of the data can have an effect that changes with time (tt(), or a covariate in the
    shape of the parametric model), a categorical one can be a stratum. Terms that are not a column of the data (interactions, transformations) are left to the user."""
    labels, env = terms_formula(parse_formula(formula)).term_labels, Env(data, train=False)
    one = [v for v in labels if v in env.names and not any(v in _all_vars(parse_formula("~" + b)) for b in labels if b != v)]
    number = [v for v in one if not _is_group(env.get(v))]
    groups = [v for v in one if v not in number and any(v + str(k) in terms for k in ("TRUE", *as_factor(env.get(v)).levels))]
    if not [b for b in labels if b not in groups and not b.startswith(("strata(", "cluster(", "frailty("))]:
        groups = []                                               # nothing would be left to estimate
    exposure = None                                               # a categorical variable (or a number with two values) of which cifreg_binom(exposure=) can estimate the effect
    for v in one:
        levels = as_factor(env.get(v)).levels
        if v in number and len(levels) != 2:
            continue
        if (v in terms if v in number else any(v + str(k) in terms for k in ("TRUE", *levels))):
            exposure = v
            break
    return dict(terms=list(terms), num=[v for v in number if v in terms], fac=groups, exposure=exposure)


def _binom_first(K, goal, features, relax):
    """Rule G3 with competing events and the risk asked: subdistribution hazards that are not proportional have no single ratio to report, so the model of the incidence at chosen
    times comes first, unless the formula has what it cannot take."""
    return K > 1 and goal == "effect" and "fg" in relax and not {"entry", "strata", "frailty"} & set(features)


def _flex_first(K, goal, features, relax):
    """Rule G3 with one event type and the prediction asked: cox() with tt() has no predict(), so the model whose effects change with time and that predicts, the flexible
    parametric one, comes first (TSD 21, sec. 3.2; Royston and Parmar 2002), unless it does not take the data."""
    return K == 1 and goal == "prediction" and "cox" in relax and bool(relax["cox"]["num"]) and all(CAPS["single"]["parsurv"].get(k, True) for k in features)


def _bent_family(b):
    """The baseline of parsurv() with covariates on a shape parameter: families without one, and no family chosen, take the spline."""
    return "rp3" if b in (None, "exponential", "pwexp") else b


def _bent_par(b):
    return "gamma1" if b.startswith("rp") else "shape" if b in ("weibull", "gompertz") else "scale"


def _stratified(formula, groups):
    """The formula with the covariates `groups` as strata()."""
    def walk(e):
        if isinstance(e, Sym) and e.name in groups:
            return Call(Sym("strata"), (e,))
        return Call(e.fn, tuple(walk(a) for a in e.args)) if isinstance(e, Call) and call_name(e) == "+" else e
    if not groups:
        return formula
    f = parse_formula(formula)
    return deparse(Call(f.fn, (*f.args[:-1], walk(f.args[-1]))))


def _relax_text(model, relax, failed, goal, tt_ok):
    v, what = ", ".join, []
    if relax["fac"]:
        what.append(f"the call below is stratified by {v(relax['fac'])} (no hazard ratio of its own then"
                    + (f"; if its effect is the question, use {'rmst()' if model == 'cox' else 'cifreg_binom()'} or pseudo_glm()" if goal == "effect" else "") + ")")
    if relax["num"]:
        x = v(relax["num"])
        what.append(f"the hazard ratio of {x} is an average over the follow-up; cifreg_binom() and pseudo_glm() give effects at chosen times without this assumption" if model != "cox" else
                    f"the call below lets the effect of {x} change with time; tt_effect(fit, times=) then gives the hazard ratio at chosen times" if goal == "effect" and tt_ok else
                    f"in the parsurv() call the effect of {x} changes with time" + (" (predict() is not available with tt() in cox())" if tt_ok else ""))
    if not what:
        what.append("stratify" + (", add a time-varying effect (tt())" if model == "cox" else "") + ", or use a measure that needs no proportionality")
    return f" [proportional hazards not supported for {v(relax['terms'])} at alpha = {_num(failed[1], 7)} (smallest Holm-adjusted p = {_num(failed[0], 3)}): {'; '.join(what)}]"


def _models(K, goal, estimand, p, plateau, features, failed, relax):
    caps, rows, binom = CAPS["single" if K == 1 else "competing"], [], _binom_first(K, goal, features, relax)
    flex = _flex_first(K, goal, features, relax)
    for model, roles, why, source, check_, type_ in ROWS["single" if K == 1 else "competing"]:
        role = ROLES[roles[GOALS.index(goal)]]
        if K == 1 and model == "cox" and goal == "extrapolation":
            why = "a semiparametric model has no baseline beyond the last event: it cannot extrapolate"
        if K == 1 and model == "cure" and plateau and role == ROLES["N"]:
            role = "alternative"                                  # as the route (rule G6)
        if K == 1 and "interval" in features and (model == "parsurv" or model == "turnbull" and goal != "extrapolation"):
            role = "recommended"                                  # the regression model for such times, and the curve, which stops at the last interval
        if K == 1 and "interval" in features and model == "turnbull":
            why = "survival curve by group from event times known only to lie in intervals; no effect of a covariate"
        if K == 1 and model == "cure" and goal == "extrapolation" and not plateau:
            role, why = "not for this question", ("the Kaplan-Meier curve does not level off (no plateau in the last fifth of the follow-up with at least 10% event-free), so there is nothing "
                                                  "for a cure fraction to describe")
        if K > 1 and type_ and estimand != "both" and type_ != estimand and role == "recommended":
            role, why = "alternative", f"{why} (answers the other question: the estimand asked is the {estimand})"
        if binom and model == "cifreg_binom":
            role = "recommended"
            why += (f" [subdistribution hazards are not proportional for {', '.join(relax['fg']['terms'])}, so one subdistribution hazard ratio does not describe the effect on the "
                    "incidence]")
        if binom and model == "fg":
            role = "alternative"
        if flex and model in ("parsurv", "cox"):
            role = "recommended" if model == "parsurv" else "alternative"
        if model == "fg_path" and p == 0:
            role = "not for this question"
        if role != "not for this question":
            bad = [k for k in features if not caps.get(model, {}).get(k, True)]
            if bad:
                role, why = "not for this data", f"does not accept {', '.join(WORDS[k] for k in bad)}, which your formula has; {why}"
            elif p == 0 and model in (("rforest",) if "offset" in features else ("cox", "csc", "fg", "rforest")):
                role, why = "not for this data", f"needs at least one covariate, and your formula has none; {why}"
        if role in ORDER[:2] and model in relax:
            why += _relax_text(model, relax[model], failed, goal, "frailty" not in features)
        if role in ORDER[:2] and model == "parsurv" and "cox" in relax and relax["cox"]["num"]:
            why += f" [in the call below the effect of {', '.join(relax['cox']['num'])} changes with time: it acts on the shape of the hazard too]"
        rows.append(dict(model=model, role=role, why=why, source=source, check=check_))
    return sorted(rows, key=lambda r: ORDER.index(r["role"]))


def _calls(formula, group, K, cause, horizon, family, direct, extrapolate, relax, tt, offset=False):
    """The call to run for each model, with the formula, the cause and the horizon of the user; <...> marks a value only the user knows."""
    f, g, h, cs = f'"{formula}"', f'"{group}"', _num(horizon), f", cause={cause}" if K > 1 else ""
    spec = lambda b: f'baseline="rp", df={b[2:]}' if b.startswith("rp") else f'baseline="{b}"'
    base = spec(family or "weibull")
    loose = lambda m: f'"{_stratified(formula, relax[m]["fac"] if m in relax else [])}"'
    bent = relax["cox"]["num"] if "cox" in relax else []
    c = f"cox({loose('cox')}, data)" if not (tt and bent) else f"cox({loose('cox')[:-1]}{''.join(f' + tt({v})' for v in bent)}\", data, tt=np.log)"
    curve = _bent_family(family)
    bent_base = f'{spec(curve)}, anc={{"{_bent_par(curve)}": "~ {" + ".join(bent)}"}}' if bent else base
    parts = _event_parts(parse_formula(formula)) or {}
    column = lambda v, name: f'data["{v.name}"]' if isinstance(v, Sym) else f"<{name}>"
    best = "" if direct is None else f', baseline="{direct[0]}", link="{direct[1]}"' + ("" if direct[2] == "joint" else f', estimation="{direct[2]}", cond="{direct[3]}"')
    own = None if offset or "fg" not in relax else relax["fg"]["exposure"]
    binom = f"cifreg_binom({f}, data, time={h}{cs})" if own is None else f'cifreg_binom("{without(formula, own)}", data, time={h}, exposure="{own}")'
    return {"km": f"km({g}, data)", "hazard_np": f"hazard_np({g}, data)", "aj": f"aj({g}, data)", "cox": c, "csc": f"csc({loose('csc')}, data{', ' + base if extrapolate else ''})",
            "fg": f"fg({loose('fg')}, data{cs})", "parsurv": f"parsurv({f}, data, {bent_base})", "cure": f"cure({f}, data)", "turnbull": f"turnbull({g}, data, rng=1)",
            "rmst": f"rmst({column(parts.get('time'), 'times')}, {column(parts.get('status'), 'status')}, tau={h})", "rmtl": f"rmtl({g}, data, tau={h}{cs})",
            "pseudo_glm": f'pseudo_glm({f}, data, times={h}{cs}, type="{"cuminc" if K > 1 else "survival"}")', "cifreg_binom": binom,
            "directcif": f"directcif({f}, data{cs}{best})", "landmark": f'landmark({f if K > 1 else g}, data, landmarks=<landmark times>, horizon={h}, model="{"fg" if K > 1 else "aj"}"{cs})',
            "fg_path": f"fg_path({f}, data{cs}, rng=1)", "rforest": f"rforest({f}, data, rng=1)",
            "causal_forest": f"causal_forest({f}, data, treatment=<treatment column>, horizon={h}, rng=1)"}


def _route(K, goal, estimand, extrap, interval, plateau, p, alpha, families, flex_first=False):
    """The route by the rules G0 to G7: one row for each route with the verdict, the rule and the reason. p: the smallest adjusted p-value of the checks."""
    rows, flexible = [], None
    add = lambda route, verdict, rule, because: rows.append(dict(route=route, verdict=verdict, rule=rule, because=because))
    if families is not None:
        aic = dict(zip(families["family"], families["aic"]))
        spline = np.array([v for b, v in aic.items() if b.startswith("rp") and not np.isnan(v)])
        if not np.isnan(aic["weibull"]) and len(spline):
            flexible = _is(_ew.GT, _ew.ew(_ew.SUB, aic["weibull"], _core.reduce(_core.MIN, spline)), 2)
    failed, level = p is not None and _is(_ew.LT, p, alpha), _num(alpha, 7)
    said = "not tested" if p is None else f"smallest Holm-adjusted p = {_num(p, 3)}" + (f" < alpha = {level}" if failed else f" >= alpha = {level}")
    say = "proportional hazards not tested" if p is None else f"no evidence against proportional hazards ({said})"
    if interval:
        add("parametric or non-parametric for interval-censored times", "recommended", "G6", "event times lie only in intervals: parsurv() (a parametric regression model) and turnbull() (a survival curve by "
            "group); cox(), km() and the other estimators need exact or right-censored times")
    if interval and goal in ("effect", "prediction") and not extrap:
        pass                                                      # no semiparametric model for such times in the package: the row above is the whole route
    elif goal == "extrapolation" or extrap:
        if K > 1 and estimand == "risk":
            add("parametric", "recommended", "G1", "a cumulative incidence beyond the follow-up needs a parametric model: directcif(), or csc() with a parametric baseline")
        else:
            add("flexible parametric" if flexible else "parametric (standard family)", "recommended", "G1, G4" if flexible else "G1",
                ("the horizon is beyond the follow-up" if extrap else "the aim is extrapolation") + " and a semiparametric model has no baseline beyond the last event"
                + ("" if flexible is None else "; a Royston-Parmar fit has an AIC more than 2 below the Weibull, so a standard family may not describe the observed hazard" if flexible else
                   "; the Weibull is within 2 of the best Royston-Parmar fit, so a standard family is not rejected by the data"))
        add("semiparametric", "not for this question", "G1", "no baseline beyond the last event: it cannot extrapolate (TSD 14 sec. 5 items 2-3; TSD 21 sec. 7)")
        add("non-parametric", "not for this question", "G1", "the Kaplan-Meier and Aalen-Johansen curves stop at the last follow-up (TSD 14 sec. 3.5)")
    elif goal == "description":
        add("non-parametric", "recommended", "G0", "observed curves and smoothed hazards with no model assumed (TSD 14 sec. 3.2; TSD 21 sec. 7 I)")
        add("parametric", "alternative", "G4", "smooth curves and a hazard function: compare the families (family step)")
    elif failed and flex_first:
        add("flexible parametric, with effects that change over time", "recommended", "G3", f"proportional hazards are not supported ({said}) and the risk of new subjects is asked: a spline "
            "model whose covariate effects change with time gives it (TSD 21 sec. 3.2); cox() with tt() has no predict()")
        add("semiparametric, with the proportionality relaxed", "alternative", "G3", "stratify, or use a measure at the horizon that needs no proportionality (pseudo_glm); a Cox model with "
            "constant effects can still predict well: compare it (compare=True)")
    elif failed:
        add("semiparametric, with the proportionality relaxed", "recommended", "G3", f"proportional hazards are not supported ({said}): stratify, add a time-varying effect, or use a measure that "
            f"needs no proportionality ({'rmst, pseudo_glm' if K == 1 else 'cifreg_binom, rmtl, pseudo_glm'})")
        add("parametric or flexible parametric", "alternative", "G3", "a parametric model with the effect allowed to change over time (TSD 21 sec. 3.2)")
    elif goal == "effect":
        add("semiparametric", "recommended", "G2", f"the effect of covariates within the follow-up is asked; {say} (TSD 14 sec. 5 item 5)")
        add("parametric", "alternative", "G4", "gives the baseline too, and smooth curves; compare the families")
    else:
        add("semiparametric or parametric", "recommended", "G7", "prediction within the follow-up: neither route is required by the aim, the data decide by cross-validation (compare=True; TSD 14 "
            f"sec. 3.4); {say}")
    if plateau and K == 1:
        add("cure model", "alternative", "G6", "the Kaplan-Meier curve levels off; use only if cure is plausible, and look at the cautions of TSD 21 sec. 7 (XI)")
    if K > 1:
        add({"rate": "cause-specific hazards", "risk": "cumulative incidence (subdistribution or direct)", "both": "both: cause-specific hazards and cumulative incidence"}[estimand],
            "recommended", "G5", f"the estimand asked is: {estimand} (Austin et al. 2016, Table 3; Austin and Fine 2017)")
    return _table(sorted(rows, key=lambda r: ORDER.index(r["verdict"])), ("route", "verdict", "rule", "because"))


def _advice(K, estimand, goal, extrap):
    out = []
    if K > 1 and estimand != "rate":
        out.append("Say 'incidence' or 'probability' for the cumulative incidence and 'rate' for a hazard; a subdistribution hazard ratio gives the direction of the effect on the incidence, its "
                   "size only approximately (Austin and Fine 2017).")
    if K > 1 and estimand == "both":
        out.append("Report all cause-specific hazard ratios, the subdistribution hazard ratios of the event and of the competing event, check proportional hazards of both models, give the "
                   "cumulative incidences of every cause by group, and read them together (Latouche et al. 2013).")
    if K > 1:
        out.append("Estimate the incidence with the cumulative incidence, never with one minus the Kaplan-Meier curve (Austin et al. 2016, Table 3).")
    if goal == "extrapolation" or extrap:
        out.append("Show the Kaplan-Meier curve with the numbers at risk, the fitted and extrapolated survival and hazard of every plausible family, and present the alternatives as scenarios "
                   "(TSD 14 sec. 5 items 4 and 11; TSD 21 sec. 7 I).")
    return out


def _comparison(formula, data, K, estimand, families, exposure=None, bent=None, **kw):
    """The semiparametric model against the best standard family and the best Royston-Parmar fit, or fg() against directcif(); exposure: also cifreg_binom() of it at the times."""
    if K > 1 and estimand != "rate":
        models = [sx_model("fg", name="semiparametric (fg)"), sx_model("directcif", name="parametric (directcif)")]
        if exposure is not None:
            models.append(sx_model("cifreg_binom", name="at chosen times (cifreg_binom)", exposure=exposure))
    else:
        fn, names = ("cox", ("parsurv", "", "")) if K == 1 else ("csc", ("csc", "csc, ", ""))
        models = [sx_model(fn, name=f"semiparametric ({fn})")]
        for spline, word in ((False, "parametric"), (True, "flexible"))[:2 if K == 1 else 1]:
            i = [k for k, b in enumerate(families["family"]) if b.startswith("rp") == spline and not np.isnan(families["aic"][k])]
            if i:
                b = families["family"][i[int(np.argmin(families["aic"][i]))]]
                spec = {"baseline": "rp", "df": int(b[2:])} if spline else {"baseline": b}
                models.append(sx_model(names[0], name=f"{word} ({names[1]}{b})", **spec))
        if bent is not None:                                      # the recommended model: the call of the table
            b, numbers = bent
            spec = {"baseline": "rp", "df": int(b[2:])} if b.startswith("rp") else {"baseline": b}
            models.append(sx_model("parsurv", name=f"effects changing with time ({b})", **spec, anc={_bent_par(b): "~ " + " + ".join(numbers)}))
    with warnings.catch_warnings(record=True) as said:
        warnings.simplefilter("always")
        try:
            out, notes = compare_models(formula, data, models=models, **kw), []
        except SurvXError as e:
            out, notes = None, [f"compare=True did not run: {e}"]
    return out, [*(f"comparison: {v}" for v in dict.fromkeys(str(w.message) for w in said if w.category is UserWarning)), *notes]


# ---------------------------------------------------------------------------------------------- printing
def _frame(**cols):
    """print() of a data frame without row names, its lines not broken at the width of the console."""
    n = len(next(iter(cols.values())))
    return fmt.print_frame(list(cols), list(cols.values()), [""] * n, width=200).split("\n")


def _compared(t):
    """Which model has the smallest cross-validated Brier score at each time."""
    best = {}
    for at in np.unique(t["time"]):
        i = np.flatnonzero((t["time"] == at) & np.isfinite(t["brier_cv"]))
        if len(i):
            best.setdefault(t["model"][i[int(np.argmin(t["brier_cv"][i]))]], []).append(fmt.format_real([at])[0])
    if not best:
        return []
    said = "; ".join(m if len(best) == 1 else f"{m} at t = {', '.join(at)}" for m, at in best.items())
    return _wrap(f'Smallest prediction error (Brier score): {said}. Whether the difference is more than chance: x.comparison.to_frame("differences").', 2, 4)


def _strings(values, missing):
    return np.array([missing if v is None else v for v in values], dtype=object)


# ---------------------------------------------------------------------------------------------- the result
class SurvXModelGuide(Result):
    """The result of :func:`model_guide`. Attributes: ``goal``, ``estimand``, ``cause``, ``K`` (number of event types), ``n``, ``alpha``, ``horizon``, ``times``, the tables ``profile``,
    ``route``, ``models``, ``families``, ``nested``, ``checks`` and ``direct`` (None where not computed; see :meth:`to_frame`), ``fits`` (the parametric fits of the family step by name),
    ``comparison`` (the result of compare_models()), ``scan`` (that of model_scan()), ``advice``, ``notes``, ``call_formula``, ``call_data``, ``seed``, ``settings`` and ``model_call``."""
    _r_class = "SurvXModelGuide"
    _slots = ("settings", "model_call", "call_formula", "call_data", "goal", "estimand", "cause", "K", "n", "alpha", "profile", "route", "models", "families", "nested", "checks", "scan",
              "comparison", "direct", "fits", "horizon", "times", "advice", "notes", "seed", "rng")
    _WHY = {"coef": "it is a guide, not a model; use coef() of the model it recommends", "vcov": "it is a guide, not a model; use vcov() of the model it recommends",
            "confint": "it is a guide, not a model; use confint() of the model it recommends", "logLik": 'the log-likelihoods of the families are in x.to_frame("families")',
            "residuals": "it is a guide, not a model", "update": "call model_guide() again", "formula": "the formula is in x.call_formula", "model.matrix": "it is a guide, not a model",
            "predict": "it is a guide, not a model; fit the model it recommends and use its predict()"}

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for the result of model_guide(): {self._WHY.get(generic, 'it is a guide, not a model')}"

    def _method_keys(self):
        return list(TOPICS["model_guide"])

    def nobs(self):
        """The number of subjects."""
        return self.n

    def table(self, what="models"):
        """One of the tables as a :class:`Table`; see :meth:`to_frame`."""
        if not isinstance(what, str) or what not in FRAMES:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in FRAMES))
        out = getattr(self, FRAMES[what])
        if out is None:
            raise InvalidInputError(f"there is no '{what}' table: " + {
                "families": 'the family step runs for goal="extrapolation" or "description", or a horizon beyond the follow-up (and, with competing events, estimand="rate" or "both")',
                "nested": "the family step did not fit two families",
                "directcif": 'the directcif step runs with competing events, estimand="risk" or "both", and goal="extrapolation" or "description" or a horizon beyond the follow-up',
                "checks": 'the tests of proportional hazards run with at least one covariate, exact event times, and goal other than "description"'}[what])
        return out

    def to_frame(self, what="models"):
        """A table of the guide as a pandas data frame.

        what: "models" (every function with its role, reason, source, check and call), "route", "profile" (what the data contain), "families" and "nested" (the family step),
        "checks" (tests of proportional hazards) or "directcif" (the parametric cumulative incidences).
        """
        return self.table(what).to_frame()

    def __repr__(self):
        return "\n".join(self._lines(False))

    def summary(self):
        """The report with every row and its reason, as text that is printed."""
        return ScanSummary("\n".join(self._lines(True)))

    # ---- the report
    def _report_page(self, width, height):
        from . import _report
        return _report.guide(self, width, height)

    def _short(self):
        """The answer first: what to fit, whether proportional hazards hold, which family, how far the data reach."""
        m, c, t = self.models, self.checks, self.families
        own = [v for v, r in zip(m["model"], m["role"]) if r == "recommended"]
        out = [f"Recommended: {'; '.join(f'{v}() ({TITLES[v]})' for v in own)}." if own else
               "No function of the package is recommended for this question with these data; see the alternatives and the reasons below."]
        if c is not None and not np.isnan(c["p_holm"]).all():
            bad = {}
            for v, k, p in zip(c["term"], c["model"], c["p_holm"]):
                if not np.isnan(p) and _is(_ew.LT, p, self.alpha) and v not in bad.setdefault(k, []):
                    bad[k].append(v)
            bad = [f"{', '.join(v)} in {k}" for k, v in bad.items() if v]
            out.append("No evidence against proportional hazards (no evidence is not proof, above all with few events)." if not bad else
                       f"Proportional hazards are not supported for {'; '.join(bad)}: one hazard ratio does not describe the whole follow-up."
                       + (" The calls below take this into account." if any("the call below" in v for v in m["why"]) else ""))
        if t is not None and not np.isnan(t["d_aic"]).all():
            b = t["family"][int(np.nanargmin(t["d_aic"]))]
            two = [v for v, s in zip(t["family"], t["support"]) if s == "substantial" and v != b]
            out.append(f"Parametric family with the smallest AIC: {b}" + (f"; as well supported by the data: {', '.join(two)}" if two else "") + ".")
        if _is(_ew.GT, self.horizon, self.profile["value"][list(self.profile["item"]).index("longest follow-up")]):
            out.append(f"The horizon {_num(self.horizon)} is beyond the follow-up: the answer rests on the extrapolation, which the data cannot check.")
        if "cure model" in self.route["route"]:
            out.append("The Kaplan-Meier curve levels off: consider cure() if cure is plausible.")
        return [v for s in out for v in _wrap("- " + s, 2, 4)]

    def _lines(self, detail):
        pr = dict(zip(self.profile["item"], self.profile["value"]))
        whole, yes = lambda k: str(int(pr[k])), lambda k: "yes" if pr[k] > 0 else "no"
        per = pr["events of the cause of interest per coefficient"]
        out = ["Model guide: " + ("one event type" if self.K == 1 else f"competing risks, {self.K} causes, cause of interest {self.cause}"),
               f"  Question asked: goal = {self.goal} ({AIMS[self.goal]}){'' if self.estimand == 'none' else f', estimand = {self.estimand}'}",
               f"  Subjects: {whole('subjects')}   censored: {whole('censored')} ({_num(_ew.ew(_ew.MUL, 100, pr['share censored']), 3)}%)   "
               + "   ".join(f"cause {k}: {whole(f'events of cause {k}')}" for k in range(1, self.K + 1)),
               f"  Coefficients: {whole('coefficients')}{'' if np.isnan(per) else f'   events per coefficient: {_num(per, 3)}'}   longest follow-up: {_num(pr['longest follow-up'])}"
               f"   horizon: {_num(self.horizon)}",
               f"  Delayed entry: {yes('delayed entry')}   interval censoring: {yes('interval censoring')}   clusters or frailty: {yes('clusters or frailty')}   "
               f"tied event times: {whole('tied event times')}", "", "In short:", *self._short(), "", "Kind of model:"]
        r = self.route
        for route, verdict, because in zip(*(r[k] for k in ("route", "verdict", "because"))):
            if detail or verdict != "not for this question":
                out += _wrap(f"{verdict}: {route}: {because}")
        out.append("")
        rows = [dict(zip(self.models.names, v)) for v in zip(*self.models.to_dict().values())]
        for role in ORDER[:2]:
            own = [m for m in rows if m["role"] == role]
            more = own[3:] if not detail and role == "alternative" else []
            if not own:
                continue
            out.append(role.capitalize() + ":")
            for m in own[:len(own) - len(more)]:
                out += _wrap(f"{m['model']}(): {m['why']} ({m['source']})") + ([f"      check: {m['check']}"] if m["check"] else []) + [f"      run:   {m['call']}"]
            if more:
                out.append(f"  and {len(more)} more: {', '.join(m['model'] + '()' for m in more)}   (summary() lists them with their calls)")
            out.append("")
        own = [m for m in rows if m["role"] == "not for this data"]
        if own:
            out += ["Not for this data (the function cannot be used with your formula):", *(v for m in own for v in _wrap(f"{m['model']}(): {m['why']}")), ""]
        own = [m for m in rows if m["role"] == "not for this question"]
        if own and detail:
            out += ["Not for this question:", *(v for m in own for v in _wrap(f"{m['model']}(): {m['why']} ({m['source']})")), ""]
        elif own:
            out += [*_wrap(f"Not for this question: {', '.join(m['model'] + '()' for m in own)} (summary() gives the reasons)", 0, 4), ""]
        out += self._family_lines(detail) + self._direct_lines(detail)
        if self.checks is not None:
            c = self.checks
            out += ["Tests of proportional hazards of the models that answer the question:",
                    *_frame(model=c["model"], **({} if self.K == 1 else {"cause": c["cause"]}), term=c["term"], chisq=_nums(c["chisq"]), df=c["df"], p=_nums(c["p"], 3), p_holm=_nums(c["p_holm"], 3)),
                    *_wrap(f"A small p-value speaks against proportional hazards; p_holm is adjusted for the number of tests and compared with alpha = {_num(self.alpha, 7)}.", 2, 4), ""]
        if self.comparison is not None:
            t = self.comparison.table
            out += ["Cross-validated comparison (compare_models(), x.comparison):",
                    *_frame(model=t["model"], time=t["time"], **{h: num(_ew.ew(_ew.MUL, 100, t[k]) if k == "ipa_cv" else t[k], d)
                                                                 for h, k, d in (("Brier", "brier_cv", 4), ("IPA %", "ipa_cv", 1), ("AUC", "auc_cv", 3)) if k in t}), *_compared(t), ""]
        if self.scan is not None:
            out += ["Cross-validated ranking of candidate models (model_scan(), x.scan):", *repr(self.scan).split("\n"), ""]
        if self.advice:
            out += ["How to report:", *(v for a in self.advice for v in _wrap("- " + a, 2, 4)), ""]
        for n in self.notes:
            out += _wrap("Note: " + n, 0, 6)
        return [*out, 'Tables: x.to_frame("route"), "models", "profile", "families", "nested", "checks", "directcif"; figures: x.plot(what=).']

    def _family_lines(self, detail):
        t = self.families
        if t is None:
            return []
        at = [k for k in t.names if k.startswith("S(")]
        cols = dict(family=t["family"], npar=t["npar"], AIC=_nums(t["aic"], 6), dAIC=_nums(t["d_aic"], 3), BIC=_nums(t["bic"], 6),
                    support=["not fitted" if s is None else s for s in t["support"]])
        cols |= {"hazard": t["hazard"]} if detail else {at[-1]: _nums(t[at[-1]], 3)}
        out = ["Family step: parametric families fitted to these data (BIC counts events):", *_frame(**cols),
               *_wrap("support: substantial = AIC within 2 of the smallest; less = within 10; essentially none = above 10 (Burnham and Anderson 2004). Weak support from the data alone is not proof "
                      "that a family is wrong: judge the extrapolation with what is known outside the data.", 2, 4)]
        for v in dict.fromkeys(n for n in t["note"] if n):
            out += _wrap(f"not fitted: {', '.join(b for b, n in zip(t['family'], t['note']) if n == v)}: {v}", 2, 4)
        if not detail:
            return [*out, "  (summary() adds the survival at every time, the shape of each hazard and the likelihood-ratio tests)", ""]
        out += ["", "Survival of a typical subject (the divergence of the extrapolations):", *_frame(family=t["family"], **{k: _nums(t[k], 3) for k in at}), ""]
        n = self.nested
        if n is not None:
            out += ["Likelihood-ratio tests of nested families (never between different distributions):",
                    *_frame(larger=n["larger"], smaller=n["smaller"], df=n["df"], statistic=_nums(n["statistic"]), p=_nums(n["p"], 3), note=n["note"]), ""]
        return out

    def _direct_lines(self, detail):
        t = self.direct
        if t is None:
            return []
        cols = dict(baseline=t["baseline"], link=t["link"], estimation=[e if e == "joint" else "c-" + c[:4] for e, c in zip(t["estimation"], t["cond"])], npar=t["npar"], AIC=_nums(t["aic"], 6),
                    dAIC=_nums(t["d_aic"], 3), support=_strings(t["support"], "not fitted"), conv=["-" if v is None else "yes" if v else "NO" for v in t["converged"]],
                    cif=_nums(t["cif_horizon"], 3), all_causes=_nums(t["sum_horizon"], 3))
        fitted = ~np.isnan(t["aic"])
        left = int(np.count_nonzero(~fitted))
        if not detail:
            cols = {k: np.asarray(v, dtype=object if k != "npar" else float)[fitted] for k, v in cols.items()}
        return [*_wrap(f"directcif step (cumulative incidence of every cause, joint likelihood; at the horizon {_num(self.horizon)} for a typical subject: cif = cause {self.cause}, all_causes = sum "
                       "over causes, which must not exceed 1):", 0, 4), *(_frame(**cols) if detail or fitted.any() else []),
                *([f"  ({left} combinations not fitted: see the notes; summary() lists them)"] if left and not detail else []), ""]

    # ---- the figures
    @figure()
    def plot(self, d, what="auto", fitted=True, followup=True, atrisk=True, families=None):
        """One figure of the guide.

        Parameters
        ----------
        what : {"auto", "loglog", "hazard", "survival", "incidence", "ratios"}
            One event type: "loglog", the log of the cumulative hazard of the Kaplan-Meier estimate by group against log time, with the Weibull fit as a straight line; "hazard", the smoothed
            hazard of all subjects with the fitted hazards of a typical subject; "survival", the Kaplan-Meier curve with the fitted survival to the horizon. Competing events: "incidence", the
            Aalen-Johansen estimate of every cause by group; "ratios", the cause-specific and subdistribution hazard ratios of every cause. "auto": "survival" after the family step, "loglog"
            without it, "hazard" with delayed entry, and "incidence" with competing events.
        fitted : bool
            The fitted curves of "loglog", "hazard" and "survival".
        followup : bool
            The lines at the end of follow-up and at the horizon ("hazard", "survival").
        atrisk : bool
            The numbers at risk under "survival".
        families : str, list of str or None
            The fitted families that are drawn: None, those within 2 of the smallest AIC; "all"; or names.
        interval : bool
            The confidence bands and intervals.
        reference : bool
            The line at a hazard ratio of 1.
        legend, title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, shade, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            ``plot_data()`` has the numbers drawn.
        """
        if not isinstance(what, str) or what not in FIGURES:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in FIGURES))
        for k, v in (("fitted", fitted), ("followup", followup), ("atrisk", atrisk)):
            if not isinstance(v, (bool, np.bool_)):
                raise InvalidTypeError(f"{k} must be True or False")
        parts = _event_parts(parse_formula(self.call_formula))
        if parts is None:
            raise InvalidInputError("plot(): the figures of a guide need exact or right-censored times, not interval-censored times; use turnbull() for the curve")
        late, one = "entry" in parts, ("loglog", "hazard", "survival")
        if what == "auto":
            what = "incidence" if self.K > 1 else "hazard" if late else "survival" if self.fits else "loglog"
        if self.K == 1 and what not in one:
            raise InvalidInputError(f'plot(): what="{what}" is a figure of competing events; this guide has one event type: use what="loglog", "hazard" or "survival"')
        if self.K > 1 and what in one:
            raise InvalidInputError(f'plot(): what="{what}" is a figure of one event type; this guide has competing events: use what="incidence" (cumulative incidence of every cause) or "ratios" '
                                    "(cause-specific and subdistribution hazard ratios of every cause)")
        if late and what in ("loglog", "survival"):
            raise InvalidInputError(f'plot(): what="{what}" uses the Kaplan-Meier curve, which is not available with delayed entry; use what="hazard"')
        chosen = self._chosen(families)                           # an unknown name is refused in every figure
        return {"loglog": lambda: self._loglog(d, fitted), "hazard": lambda: self._hazard(d, chosen if fitted else [], followup),
                "survival": lambda: self._survival(d, chosen if fitted else [], followup, atrisk), "incidence": lambda: self._incidence(d), "ratios": lambda: self._ratios(d)}[what]()

    def _chosen(self, families):
        """The families drawn with the data: those with substantial support unless the user names them."""
        t = self.families
        own = [] if t is None else [b for b, v in zip(t["family"], t["aic"]) if not np.isnan(v)]
        if families is None or not own and families == "all":
            return [b for b, s in zip(t["family"], t["support"]) if s == "substantial"] if own else []
        if isinstance(families, str) and families == "all":
            return own
        given = [families] if isinstance(families, str) else list(families) if isinstance(families, (list, tuple, np.ndarray)) else [None]
        if not given or not all(isinstance(b, str) for b in given):
            raise InvalidTypeError('families must be None, "all" or names of fitted families')
        bad = [b for b in given if b not in own]
        if bad:
            raise InvalidInputError(f"plot(): families not fitted by the guide: {', '.join(bad)}; fitted: {', '.join(own) or 'none'}")
        return list(dict.fromkeys(given))

    def _curves_of(self, names, times, type):
        """The fitted curves of a typical subject by family."""
        typical = _typical(self.call_formula, self.call_data)
        out = {b: _quiet(lambda: self.fits[b].predict(typical, times=times, type=type)) for b in names}
        return {b: np.asarray(v, dtype=np.float64)[0] for b, v in out.items() if not isinstance(v, SurvXError)}

    def _everyone(self):
        return deparse(Call("~", [parse_formula(self.call_formula).args[0], parse_formula("~ 1").args[-1]]))

    def _marks(self, d, ax, places):
        """Dotted lines at the end of follow-up and the horizon with their names."""
        for x, name in places:
            ax.axvline(x, color="#666666", linewidth=0.8, linestyle=(0, (1, 2)), zorder=0.5)
            ax.annotate(name, (x, 0.02), (-3, 0), xycoords=("data", "axes fraction"), textcoords="offset points", rotation=90, ha="right", va="bottom", fontsize=7, color="#4D4D4D")

    def _loglog(self, d, fitted):
        formula, group = _group_formula(self.call_formula, self.call_data)
        k = km(formula, self.call_data)
        names, rows = list(map(str, k.curves)) if len(k.curves) > 1 else ["Kaplan-Meier"], []
        times = _core.seq(_core.reduce(_core.MIN, k.time[k.time > 0]), _core.reduce(_core.MAX, k.time), 100)
        line = self._curves_of(["weibull"], times, "cumhaz") if fitted and "weibull" in self.fits else {}
        d.series([*names, *(["Weibull fit"] if line else [])])
        ax, = d.panels()
        loglog = lambda s: _ew.ew(_ew.LOG, _ew.ew(_ew.NEGLOG, s))
        for i, (name, cv) in enumerate(zip(names, k.curves.values())):
            inside = lambda v: (v > 0) & (v < 1)
            ok = (cv["time"] > 0) & inside(cv["surv"])
            x, y = _ew.ew(_ew.LOG, cv["time"][ok]), loglog(cv["surv"][ok])
            both = inside(cv["lower"][ok]) & inside(cv["upper"][ok])
            lower, upper = (np.full(len(x), NAN) for _ in range(2))
            lower[both], upper[both] = loglog(cv["upper"][ok][both]), loglog(cv["lower"][ok][both])
            if both.any():
                d.band(ax, i, x[both], lower[both], upper[both])
            d.line(ax, i, x, y)
            rows.append((name, x, y, lower, upper))
        for v in line.values():
            d.line(ax, len(names), _ew.ew(_ew.LOG, times), _ew.ew(_ew.LOG, v))
            rows.append(("Weibull fit", _ew.ew(_ew.LOG, times), _ew.ew(_ew.LOG, v)))
        y = np.concatenate([r[2] for r in rows])                  # a band that runs far beyond the curves does not set the limits
        if len(y):
            low, high = float(y.min()), float(y.max())
            ax.set_ylim(low - 0.05 * (high - low or 1), high + 0.05 * (high - low or 1))
        d.texts(title="Log cumulative hazard against log time", subtitle=f"Kaplan-Meier estimate{f', by {group}' if len(names) > 1 else ''}; {len(k.time)} subjects",
                xlab="Time (log scale; the axis shows log of the time)", ylab="Log cumulative hazard",
                caption="Straight lines: a Weibull distribution (the slope is its shape; slope 1 is exponential); parallel lines: proportional hazards between groups; lines that bend: a standard "
                        "family does not fit and a flexible or piecewise model may (Latimer 2011, sec. 3.2 and 6, step 1)"
                        + (". Shaded: pointwise confidence band of the Kaplan-Meier curve" if d.on("interval") else ""))
        return _long(rows)

    def _hazard(self, d, families, followup):
        h = hazard_np(self._everyone(), self.call_data)
        own, end = next(iter(h.hazard.values())), _core.reduce(_core.MAX, h.time)
        upto = max(end, self.horizon)
        at = _core.seq(_ew.ew(_ew.DIV, upto, 300), upto, 200)
        fits, observed = self._curves_of(families, at, "hazard"), "Observed (smoothed)"
        d.series([observed, *fits])
        ax, = d.panels()
        rows = [(observed, own["time"], own["hazard"], own["lower"], own["upper"]), *((b, at, v) for b, v in fits.items())]
        d.band(ax, 0, *(own[c] for c in ("time", "lower", "upper")))
        for i, r in enumerate(rows):
            d.line(ax, i, r[1], r[2])
        if followup and upto > end:
            self._marks(d, ax, [(end, "end of follow-up")])
        high = np.concatenate([r[2] for r in rows] + ([own["upper"]] if d.on("interval") else []))
        high = high[np.isfinite(high)]
        ax.set_xlim(0, 1.02 * upto)
        ax.set_ylim(0, 1.04 * float(high.max()) if len(high) and high.max() > 0 else 1)
        d.texts(title="Observed and fitted hazard", subtitle=f"Observed: kernel-smoothed hazard of all subjects; fitted: {', '.join(fits) or 'no family'} at typical covariate values",
                xlab="Time", ylab="Hazard (events per unit time)",
                caption="A fitted hazard should follow the observed one where many subjects are at risk and its shape (rising, falling, bathtub) should be plausible beyond the data (Rutherford et "
                        "al. 2020, sec. 7 I). The observed curve is for all subjects and the fitted curves for a typical subject: they agree when the covariates have little effect"
                        + (". Shaded: confidence band of the observed hazard" if d.on("interval") else ""))
        return _long(rows)

    def _survival(self, d, families, followup, atrisk):
        k = km(self._everyone(), self.call_data)
        cv, end = next(iter(k.curves.values())), _core.reduce(_core.MAX, k.time)
        upto = max(end, self.horizon)
        at = np.r_[0.0, _core.seq(_ew.ew(_ew.DIV, upto, 300), upto, 200)]
        fits = self._curves_of(families, at, "survival")
        d.series(["Kaplan-Meier", *fits])
        if atrisk:
            count = numbers_at_risk(k.time)
            d.risk_table([[("Kaplan-Meier", count)]])
        ax, = d.panels(xmax=upto)
        on = [end] if len(cv) and cv["time"][-1] < end else []           # the curve runs on, flat, to the last observation
        t = np.r_[0.0, cv["time"], on]
        s, lower, upper = (np.r_[v, v[-1:]] if on else v for v in (np.r_[1.0, cv[c]] for c in ("surv", "lower", "upper")))
        d.band(ax, 0, t, lower, upper, step=True)
        d.step(ax, 0, t, s)
        for i, v in enumerate(fits.values(), 1):
            d.line(ax, i, at, v)
        if followup:
            self._marks(d, ax, [(end, "end of follow-up"), *([(self.horizon, "horizon")] if self.horizon > end else [])])
        ax.set_xlim(0, 1.02 * upto)
        ax.set_ylim(0, 1.02)
        d.texts(title="Survival: Kaplan-Meier curve and fitted extrapolations",
                subtitle="Kaplan-Meier of all subjects" + (f"; fitted: {', '.join(fits)} at typical covariate values" if fits else ""), xlab="Time", ylab="Survival probability",
                caption="Beyond the end of follow-up the curves are extrapolations: the data do not choose between them and their plausibility must come from outside the data (Latimer 2011, sec. 5 "
                        "items 4 and 11; Rutherford et al. 2020, sec. 4.4). Few subjects remain at risk in the tail, as the numbers at risk show"
                        + (". Shaded: pointwise confidence band of the Kaplan-Meier curve" if d.on("interval") else ""))
        return _long([("Kaplan-Meier", t, s, lower, upper), *((b, at, v) for b, v in fits.items())])

    def _incidence(self, d):
        formula, group = _group_formula(self.call_formula, self.call_data)
        curves, rows = aj(formula, self.call_data).curves, []
        several, causes = len(curves) > 1, range(1, self.K + 1)
        d.series([f"cause {k}" + (f", {g}" if several else "") for g in curves for k in causes], col=[PALETTE[(k - 1) % len(PALETTE)] for _ in curves for k in causes],
                 lty=[LINES[i % len(LINES)] for i in range(len(curves)) for _ in causes])
        ax, = d.panels()
        for i, cv in enumerate(curves.values()):
            for k in causes:
                j = i * self.K + k - 1
                t, F, lower, upper = np.r_[0.0, cv["time"]], *(np.r_[0.0, cv[f"{c}.{k}"]] for c in ("cif", "lower", "upper"))
                d.band(ax, j, t, lower, upper, step=True)
                d.step(ax, j, t, F)
                rows.append((d.names[j], t, F, lower, upper))
        high = np.concatenate([v for r in rows for v in (r[2:] if d.on("interval") else r[2:3])])
        ax.set_xlim(left=0)
        ax.set_ylim(0, min(1.02, 1.06 * float(np.nanmax(high)) or 1))
        d.texts(title="Cumulative incidence of every cause", xlab="Time", ylab="Cumulative incidence",
                subtitle=f"Aalen-Johansen estimate{f', by {group}' if several else ''}; colour: cause{', line type: group' if several else ''}",
                caption="Read the causes together: a covariate can raise the incidence of one cause only because it lowers another (Latouche et al. 2013). One minus the Kaplan-Meier curve of a cause "
                        "would overestimate its incidence (Austin et al. 2016)" + (". Shaded: pointwise confidence band" if d.on("interval") else ""))
        return _long(rows)

    def _ratios(self, d):
        if self.profile["value"][self.profile["item"].tolist().index("coefficients")] == 0:
            raise InvalidInputError('plot(what="ratios"): the formula has no covariates, so there is no ratio to show')
        f, data, causes, rows = self.call_formula, self.call_data, range(1, self.K + 1), []
        found = {}
        for word, fits in (("cause-specific", {k: csc for k in causes}), ("subdistribution", {k: fg for k in causes})):
            whole = estimates(csc(f, data)) if word == "cause-specific" else None
            for k in fits:
                e = whole if whole is not None else estimates(fg(f, data, cause=k))
                keep = [i for i, r in enumerate(e["role"]) if r == "beta" and (whole is None or e["cause"][i] == k)]
                found[f"{word}, cause {k}"] = {e["term"][i]: tuple(float(e[c][i]) for c in ("exp_estimate", "exp_lower", "exp_upper")) for i in keep}
        terms = list(dict.fromkeys(t for v in found.values() for t in v))
        S, n = len(found), len(terms)
        if d.o["ax"] is None and d.o["figsize"] is None:
            d.o["figsize"] = (6.3, max(3.4, 2.4 + 0.16 * n * S))
        if d.o["yscale"] is not None:
            raise InvalidInputError("yscale: the vertical axis holds the names of the covariates")
        d.series(list(found), col=[PALETTE[(k - 1) % len(PALETTE)] for _ in range(2) for k in causes], lty=[v for v in ("-", "--") for _ in causes])
        d.marker = [m or MARKERS[i // self.K] for i, m in enumerate(d.marker)]
        ax, = d.panels()
        d.reference_line(ax, x=1.0)
        for i, (name, own) in enumerate(found.items()):
            y = np.array([n - terms.index(t) + 0.3 - (0.6 * i / (S - 1) if S > 1 else 0.3) for t in own])
            est, lower, upper = np.array(list(own.values())).T
            if d.on("interval"):
                ok = np.isfinite(lower) & np.isfinite(upper) & (lower > 0)
                d._keep(d.bands, i, ax.hlines(y[ok], lower[ok], upper[ok], color=d.col[i], linestyle=d.lty[i], linewidth=d.lwd[i], zorder=2))
            a, = ax.plot(est, y, linestyle="none", color=d.col[i], marker=d.marker[i], markersize=5, zorder=2.2)
            d._keep(d.lines, i, a)
            rows += [(name, t, *own[t]) for t in own]
        seen = np.array([v for r in rows for v in (r[2:] if d.on("interval") else r[2:3])] + ([1.0] if d.on("reference") else []))
        seen = seen[np.isfinite(seen) & (seen > 0)]
        low, high = float(seen.min()), float(seen.max())
        low, high = (low / 2, high * 2) if low == high else (low / (high / low) ** 0.04, high * (high / low) ** 0.04)
        ax.set_xlim(low, high)
        if d.scale["x"] in (None, "log") and d.ticks["x"] is None:
            d.scale["x"] = None                                   # the axis is set here, with ticks in plain numbers
            axis_of_ratios(ax, *(d.limits["x"] or (low, high)))
        ruler, font = _Ruler(d.fig), ax.yaxis.get_major_ticks()[0].label1.get_fontproperties()
        ax.set_yticks(range(n, 0, -1), [ruler.wrap(str(t), 0.42 * ax.get_window_extent(ruler.renderer).width, font) for t in terms] if d.own else terms)
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(0.5, n + 0.5)
        d.texts(title="Hazard ratios of every cause", xlab="Hazard ratio (log scale)",
                subtitle="Cause-specific (solid, circle) and subdistribution (dashed) hazard ratios" + (" with confidence intervals" if d.on("interval") else "") + "; colour: cause",
                caption="A ratio above 1 raises the rate; for the subdistribution ratio it raises the incidence in direction, its size only approximately (Austin and Fine 2017). Report both and read "
                        "them together: the cause-specific ratios of the other causes explain why the incidence of the cause of interest moves (Latouche et al. 2013)")
        return Table({k: np.array(v, dtype=object if i < 2 else float) for i, (k, v) in enumerate(zip(("curve", "term", "estimate", "lower", "upper"), zip(*rows)))})


def _long(rows):
    """The numbers of a figure: curve, x, value, lower, upper."""
    fill = lambda r, j: r[j] if len(r) > j else np.full(len(r[1]), NAN)
    return Table({"curve": np.repeat(np.array([r[0] for r in rows], dtype=object), [len(r[1]) for r in rows]),
                  **{k: np.concatenate([fill(r, j) for r in rows]) for j, k in enumerate(("x", "value", "lower", "upper"), 1)}})


# ---------------------------------------------------------------------------------------------- model_guide()
@public()
def model_guide(formula, data, goal=None, estimand=None, cause=1, times=None, horizon=None, alpha=0.05, compare=False, scan=False, folds=5, rng=None, depth=None, families=None):
    """Guide to the choice of a model for a survival question.

    For a stated question (the aim and, with competing events, the estimand) it gives the route (non-parametric, semiparametric, parametric, flexible parametric) with the rule and the
    evidence, lists every model of the package as recommended, alternative or not for that question and for the features of the data, each with its reason, its source and the call to run;
    for a parametric model it fits the standard and the Royston-Parmar families and compares them; it runs the tests of proportional hazards of the models that answer the question. It assists
    and does not decide: the aim and the estimand are asked and never read from the data, and the result is a table of reasons, not a single best model.

    Use it when it is not clear which function answers the question, or before a parametric model is chosen for an extrapolation. To rank candidate models by prediction use
    :func:`model_scan`, to compare given models :func:`compare_models`, to judge one term of a model :func:`term_value`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ covariates"`` (``~ 1`` for no covariates), or ``"Interval(left, right) ~ covariates"`` for interval-censored times. With competing events the status is 0 for
        censored and 1, 2, ... for the causes.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    goal : {"effect", "prediction", "extrapolation", "description"}
        The aim, always given: the effect of a covariate or treatment, the risk of new subjects, survival beyond the follow-up, or curves of the data.
    estimand : {"rate", "risk", "both"}
        Needed with competing events, without effect with one event type: the cause-specific hazard (aetiology), the cumulative incidence (incidence and prognosis), or both. The data cannot
        decide it (Austin et al. 2016, Table 3; Andersen et al. 2012).
    cause : int
        The cause of interest with competing events.
    times : float, array-like or None
        Times at which the fitted families are compared, positive. None: the quartiles of the event times.
    horizon : float or None
        The time to which the model is to be used. None: the smaller of the 90th percentiles of the event times of the cause and of all times. A horizon beyond the follow-up is an extrapolation
        whatever the `goal`: the route, the models and the calls are then those of an extrapolation.
    alpha : float
        The level at which the test of proportional hazards counts as evidence against proportionality. No source fixes it; the p-value is always shown.
    compare : bool
        True also compares, by cross-validation with :func:`compare_models`, the semiparametric model, the best standard family and the best Royston-Parmar fit.
    scan : bool
        True also runs :func:`model_scan`.
    folds, rng
        For `compare` and `scan`, as in :func:`compare_models` and :func:`model_scan` (``folds=0``: `compare` without cross-validation; the scan needs at least 2); `rng` is then required.
        Without effect otherwise.
    depth, families
        For ``scan=True`` only: which models the scan tries, as in :func:`model_scan`.

    Returns
    -------
    SurvXModelGuide
        Printed as the answer in short, the kind of model with the evidence and the models to use with their calls, ``summary()`` as every row with its reason; ``to_frame(what)`` gives "models", "route", "profile", "families", "nested", "checks" and
        "directcif"; ``plot(what)`` draws the figures; :func:`report` writes the whole guide to one HTML file.

    Notes
    -----
    Rules of the route: G0, description without a model; G1, a horizon beyond the follow-up needs a parametric model, because a semiparametric model has no baseline beyond the last event; G2,
    inside the follow-up, with the effect of covariates the aim and proportional hazards supported, a semiparametric model; G3, proportional hazards not supported (the smallest p-value,
    adjusted by the method of Holm over all covariates and models, is below `alpha`): stratify, allow a time-varying effect, or use a measure without proportionality; with competing events, the risk asked
    and the effect the aim, :func:`cifreg_binom` then comes before :func:`fg`, with the variable whose effect is not proportional as its `exposure` when it is categorical; G4, a Royston-Parmar fit
    with an AIC more than 2 below the Weibull: a standard family may not describe the hazard; G5, competing events: the estimand decides; G6, interval-censored data and a plateau; G7,
    prediction inside the follow-up: the data decide by cross-validation (Latimer 2011, sec. 5-6; Rutherford et al. 2020, sec. 7; Austin et al. 2016; Austin and Fine 2017).

    A function that does not accept a feature of the formula (delayed entry, interval censoring, ``cluster()``, ``strata()``, ``offset()``, ``frailty()``) is listed as "not for this data", as are the
    regression models when the formula has no covariates. For interval-censored times :func:`parsurv` is the regression model and :func:`turnbull` gives curves by group.

    Where proportional hazards are not supported for a covariate, the calls to run take it into account: :func:`cox` with ``tt(x)`` and the logarithm of time for a numeric covariate
    (goal "effect"), ``strata()`` for a categorical one, and :func:`parsurv` with the covariate in the shape of the hazard (``anc=``; a Royston-Parmar spline unless a family was chosen). With one
    event type and the goal "prediction" that spline model is the recommended one, because a Cox model with ``tt()`` has no ``predict()``; the Cox model with constant effects becomes an
    alternative. Interactions and transformed covariates are left as they
    are, and the text says what can be done.

    Family step (goal "extrapolation" or "description", or a horizon beyond the follow-up): the exponential, Weibull, Gompertz, log-normal, log-logistic and generalized gamma families and
    the Royston-Parmar family with 2 to 4 degrees of freedom, fitted by :func:`parsurv`; with competing events for the cause of interest, the other events being censored. AIC and BIC (with the
    number of events) compare them: a difference of 2 or less means substantial support for both (Burnham and Anderson 2004). Likelihood-ratio tests are given for nested families only (Cox et
    al. 2007). The directcif step does the same for the cumulative incidence with :func:`directcif`, by the joint and by the constrained estimation (Jeong and Fine 2006, 2007; Shi, Cheng and
    Jeong 2013), and marks fits whose incidences of all causes add up to more than 1 at the horizon.

    The fit to the observed data says nothing about the plausibility of the extrapolated part, which must be judged from outside the data (Latimer 2011, sec. 3.5-3.6). Inference after a model
    was chosen on the same data has none of the guarantees of a model chosen in advance (Berk et al. 2013).

    References
    ----------
    Latimer N (2011) NICE DSU Technical Support Document 14: Survival analysis for economic evaluations alongside clinical trials. Rutherford MJ et al. (2020) NICE DSU Technical Support
    Document 21: Flexible methods for survival analysis. Austin PC, Lee DS, Fine JP (2016) Introduction to the analysis of survival data in the presence of competing risks. Circulation
    133:601-609.

    All references: ``sx_references("model_guide")``.

    See Also
    --------
    model_scan, compare_models, term_value, parsurv, ph_test

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x": r.normal(size=200), "time": r.exponential(5, 200), "status": r.binomial(1, 0.8, 200)}
    >>> g = survx.model_guide("Event(time, status) ~ x", data, goal="extrapolation", horizon=60)
    >>> g.table("route")["route"].tolist()
    ['parametric (standard family)', 'semiparametric', 'non-parametric']
    >>> g.table("families")["family"].tolist()[:3]
    ['exponential', 'weibull', 'gompertz']
    """
    typed = dict(locals())
    if goal is None:
        raise InvalidInputError('model_guide(): say what the model is for, goal="effect", "prediction", "extrapolation" or "description"; the aim is a question, not a property of the data, so it is '
                                "never chosen for you")
    for name, v, valid in (("goal", goal, GOALS), ("estimand", estimand, ("rate", "risk", "both")), ("depth", depth, ("standard", "quick", "full"))):
        if v is not None and not (isinstance(v, str) and v in valid):
            raise (InvalidInputError if isinstance(v, str) else InvalidTypeError)(f"{name} must be one of " + ", ".join(f'"{k}"' for k in valid))
    if not 0 < alpha < 1:
        raise InvalidInputError("alpha must be a number between 0 and 1")
    if not scan and (depth is not None or families is not None):
        raise InvalidInputError("depth and families choose the models of the scan: they are used only with scan=True")
    folds = whole(folds, "folds")
    if folds < 0 or folds == 1:
        raise InvalidInputError("folds must be 0 (no cross-validation) or a whole number of at least 2")
    seed = resolve_seed(rng) if scan or compare else None
    formula, data = complete_data(formula, data)
    f = sx_frame(formula, data, what="model_guide()", frailty_ok=True, specials_ok=True, offset_ok=True, entry_ok=True, interval_ok=True)
    n, K, p = len(f.time), int(f.status.max(initial=0)), f.X.shape[1]
    if K < 1:
        raise InvalidInputError("no events")
    if K > 1 and estimand is None:
        raise InvalidInputError('model_guide(): with competing events say whether the question is about the rate (estimand="rate", the cause-specific hazard: aetiology), the risk ("risk", the '
                                "cumulative incidence: incidence and prognosis) or both; the data cannot decide it (Austin et al. 2016, Table 3)")
    asked, estimand = estimand, "none" if K == 1 else estimand
    if K == 1 and cause != 1:
        raise InvalidInputError("with one event type, cause must be 1")
    # an interval-censored event has happened by its right limit; the left limit can be 0, which is no time to compare the families at
    seen = f.time if f.time2 is None else np.ascontiguousarray(np.where(f.status > 0, f.time2, f.time))
    own = seen[f.status == cause]
    if not len(own):
        raise InvalidInputError(f"no events of cause {cause}")
    longest = _core.reduce(_core.MAX, seen)
    at = np.unique(_ew.ew(_ew.SIGNIF, _core.quantile(own, [0.25, 0.5, 0.75]), 3) if times is None else np.atleast_1d(np.asarray(times, dtype=np.float64)))
    if not len(at) or not np.isfinite(at).all() or (at <= 0).any():
        raise InvalidInputError("times must be positive, finite numbers (or None: the quartiles of the event times)")
    horizon = None if horizon is None else scalar(horizon, "horizon")
    if horizon is not None and not (np.isfinite(horizon) and horizon > 0):
        raise InvalidInputError("horizon must be one positive number")
    asked_horizon, horizon = horizon, min(float(_core.quantile(v, [0.9])[0]) for v in (own, seen)) if horizon is None else float(horizon)
    features = [k for k, v in (("entry", f.entry), ("interval", f.time2), ("cluster", f.cluster), ("strata", f.strata), ("offset", f.offset), ("frailty", f.frailty))
                if v is not None and (k != "offset" or np.any(v != 0))]
    interval = "interval" in features
    plateau = K == 1 and not interval and has_plateau(f.time, f.status)
    events, count = int(np.count_nonzero(f.status > 0)), [int(np.count_nonzero(f.status == k)) for k in range(K + 1)]
    of_events = f.time[f.status > 0]
    profile = {"subjects": n, "censored": count[0], "share censored": _ew.ew(_ew.DIV, count[0], n), **{f"events of cause {k}": count[k] for k in range(1, K + 1)}, "coefficients": p,
               "events of the cause of interest per coefficient": _ew.ew(_ew.DIV, count[cause], p) if p else NAN, "longest follow-up": longest, "horizon": horizon,
               "delayed entry": "entry" in features, "interval censoring": interval, "clusters or frailty": "cluster" in features or "frailty" in features,
               "tied event times": len(of_events) - len(np.unique(of_events))}
    notes, extrap = [], _is(_ew.GT, horizon, longest)
    if extrap:
        beyond = _ew.ew(_ew.MUL, 100, _ew.ew(_ew.DIV, _ew.ew(_ew.SUB, horizon, longest), longest))
        notes.append(f"The horizon {_num(horizon)} is beyond the longest follow-up {_num(longest)} ({_num(beyond, 2)}% beyond it): the model must extrapolate. The fit to the observed data says nothing "
                     "about the extrapolated part; its plausibility (external data, expert opinion, background mortality) counts more than the fit when censoring is heavy (Latimer 2011, sec. 3.5-3.6). "
                     "The package has none of these: settle them outside.")
    elif goal == "extrapolation":
        notes.append('goal="extrapolation" but the horizon is within the follow-up: give horizon= beyond the follow-up to see the extrapolation.')
    if K > 1:
        notes.append("A cause-specific analysis needs no independence assumption between the causes (Andersen et al. 2012).")

    curves = goal in ("extrapolation", "description") or extrap
    all_times = np.unique(np.r_[at, horizon])
    step = lambda: _family_step(formula, data, K, cause, all_times, int(count[cause]), f.status)
    table = nested = direct = best_direct = best = None
    fits = {}
    if curves and not (K > 1 and estimand == "risk"):
        table, fits = step()
        if np.count_nonzero(~np.isnan(table["loglik"])) >= 2:
            nested = _nested(table)
        if any(v is False for v in table["converged"]):
            notes.append("A family did not converge: its row is not to be trusted.")
        notes.append("Families within 2 of the smallest AIC have substantial support (Burnham and Anderson 2004); the AIC is a guide, never the only basis for an extrapolation (TSD 21 sec. 3.2.3): "
                     "choose among them by what is known outside the data.")
        if not np.isnan(table["aic"]).all():
            best = table["family"][int(np.nanargmin(table["aic"]))]
    elif goal in ("extrapolation", "description"):
        notes.append('estimand="risk": the parametric families of the cause-specific hazard are a family step for estimand="rate" or "both"; the cumulative incidence is compared in the directcif '
                     "step.")
    if curves and K > 1 and estimand != "rate":
        direct = _direct_step(formula, data, K, cause, float(all_times[-1]), events)
        good = [i for i, (a, c, v) in enumerate(zip(direct["aic"], direct["converged"], direct["valid"])) if not np.isnan(a) and c is True and v is True]
        if good:                                                  # the best fit that converged and is a possible distribution at the horizon
            i = good[int(np.argmin(direct["aic"][good]))]
            best_direct = [direct[k][i] for k in ("baseline", "link", "estimation", "cond")]
        else:
            notes.append("directcif step: no fit both converged and is a possible distribution at the horizon: the call to run for directcif() is not narrowed to a baseline.")
        notes += [f"directcif step, not fitted: {m}." for m in dict.fromkeys(v for v in direct["note"] if v)]
        bad = sum(v is False for v in direct["converged"])
        if bad:
            notes.append(f"directcif step: {bad} fits did not converge (conv = NO): their standard errors and incidences are not to be used; see directcif() for the reason.")
        bad = sum(v is False for v in direct["valid"])
        if bad:
            notes.append(f"directcif step: {bad} of {len(direct)} fits give incidences of all causes that add up to more than 1 at the horizon for a typical subject: they are not possible "
                         'distributions there; do not use them for that horizon (estimation="constrained" keeps the sum at most 1; est. c-logi = constrained with the modified logistic for the '
                         "other causes, c-weib = with the Weibull).")
        notes.append("directcif step: the baselines with a plateau (gompertz, the mixtures, logistic3) and those without (weibull, spline) extrapolate differently; the data inside the follow-up "
                     "cannot tell them apart, so choose with what is known outside it (Jeong and Fine 2006, 2007).")
    checks = smallest = None
    if p and not interval and goal != "description":
        checks, more, fg_fit = _checks(formula, data, K, estimand, cause)
        above = None if extrap else _fg_sum(fg_fit, formula, data, K, cause, horizon)
        notes += [*more, *([above] if above else [])]
        if checks is not None and not np.isnan(checks["p_holm"]).all():
            smallest = _core.reduce(_core.MIN, checks["p_holm"][~np.isnan(checks["p_holm"])])
    failed = (smallest, alpha) if smallest is not None and _is(_ew.LT, smallest, alpha) else None
    group, _ = _group_formula(formula, data)
    # a horizon beyond the follow-up is an extrapolation whatever the aim: route and models say the same
    aim, relax = "extrapolation" if extrap else goal, {}
    if failed and aim != "extrapolation":                         # the covariates whose effect is not proportional, for each model that was tested
        for label in dict.fromkeys(checks["model"]):
            bad = list(dict.fromkeys(v for v, k, q in zip(checks["term"], checks["model"], checks["p_holm"]) if k == label and not np.isnan(q) and _is(_ew.LT, q, alpha)))
            relax |= {label[:-2]: _relax(formula, data, bad)} if bad else {}
    rows = _models(K, aim, estimand, p, plateau, features, failed, relax)
    calls = _calls(formula, group, K, cause, horizon, best, best_direct, extrap or goal == "extrapolation", relax, aim == "effect" and "frailty" not in features,
                   "offset" in features)
    for r in rows:
        r["call"] = calls[r["model"]] if r["role"] in ORDER[:2] else ""

    comparison = ranking = None
    if compare:
        comparison, more = _comparison(formula, data, K, estimand, step()[0] if table is None and not (K > 1 and estimand != "rate") else table,
                                       relax["fg"]["exposure"] if _binom_first(K, aim, features, relax) and "offset" not in features else None,
                                       (_bent_family(best), relax["cox"]["num"]) if _flex_first(K, aim, features, relax) else None, times=at, cause=cause, folds=folds, rng=seed)
        notes += more
    if scan:
        try:
            ranking = model_scan(formula, data, cause=cause, goal="effect" if goal == "effect" else "prediction", times=at, horizon=horizon, folds=folds, rng=seed, depth=depth or "standard",
                                 families="auto" if families is None else families)
        except SurvXError as e:
            if depth is not None or families is not None:         # the user asked for particular models: a failure of the scan stops
                raise
            notes.append(f"scan=True did not run: {e}")           # the guide itself stands, as with compare
    notes.append("Choosing a model on the same data makes later confidence intervals too narrow: inference after selection has none of the guarantees of a model chosen in advance (Berk et al. "
                 "2013).")
    names = _all_vars(parse_formula(formula))
    shown = {"goal": goal, "estimand": asked, "cause": cause, "times": None if times is None else at, "horizon": asked_horizon, "alpha": alpha, "compare": compare, "scan": scan, "folds": folds}
    record = Record("model_guide", {"formula": formula, "data": None, **shown, "rng": None, "depth": depth, "families": families}, seed=seed,
                    seed_from=None if seed is None else "generator" if isinstance(rng, np.random.Generator) else "user")
    return SurvXModelGuide(settings=record, _record=record, model_call=call_text(model_guide, typed), call_formula=formula, call_data={str(k): data[k] for k in column_names(data) if str(k) in names}, goal=goal, estimand=estimand,
                           cause=cause, K=K, n=n, alpha=alpha, profile=Table({"item": np.array(list(profile), dtype=object), "value": np.array(list(profile.values()), dtype=float)}),
                           route=_route(K, goal, estimand, extrap, interval, plateau, smallest, alpha, table, _flex_first(K, aim, features, relax)), models=_table(rows, tuple(rows[0])), families=table, nested=nested, checks=checks,
                           scan=ranking, comparison=comparison, direct=direct, fits=fits, horizon=horizon, times=at, advice=_advice(K, estimand, goal, extrap), notes=notes, seed=seed,
                           rng=None if seed is None else "core")
