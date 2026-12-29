"""gs_design(): group-sequential designs of the log-rank statistic, and the class of their results (r/R/gs_design.R)."""
import inspect
import math

import numpy as np

from . import _core, _ew, _gs, _render
from . import _format as fmt
from ._args import Unset, _numbers, public
from ._design import _get, check_power, hazard, number, share, two_or_one
from ._errors import InvalidInputError
from ._plot._figure import figure
from ._plot._forest import axis_of_ratios
from ._result import Result
from ._settings import Record
from .results import FitSummary, Table
from .roc import panel

FAMILIES = {"obf": 0, "pocock": 1, "hsd": 2, "kim_demets": 3}
FAMILY = {"obf": "Lan-DeMets O'Brien-Fleming type", "pocock": "Lan-DeMets Pocock type", "hsd": "Hwang-Shih-DeCani", "kim_demets": "Kim-DeMets"}
BOUNDARY = {"pocock": "Pocock boundaries", "obf": "O'Brien-Fleming boundaries", "wang_tsiatis": "Wang-Tsiatis boundaries", "haybittle_peto": "Haybittle-Peto boundaries"}
BOUNDARIES = ("spending", "pocock", "obf", "wang_tsiatis", "haybittle_peto")
FUTILITY = ("none", "non_binding", "binding", "inner_wedge")
MODES = {"binding": 0, "non_binding": 1, "inner_wedge": 2}
WHAT = ("z", "p", "hr", "spending", "crossing", "expected", "timeline", "power")
SPENDING = Unset("obf")
INF, NAN = math.inf, math.nan


# ---------------------------------------------------------------------------------------------- texts
def short(v, digits=4):
    """format(signif(v, digits)) of one number."""
    return fmt.format_real([_ew.ew(_ew.SIGNIF, v, digits)])[0]


def count_text(k, one="analysis", several="analyses"):
    return f"{k} {one if k == 1 else several}"


def is_equivalence(s):
    return math.isfinite(s["equiv"])


def rule_text(s, spending_word=True):
    """The rule of the efficacy boundaries."""
    b = s["boundary"]
    if b == "spending":
        return FAMILY[s["spending"]] + (" spending" if spending_word else "") + (f", parameter {short(s['spending_par'])}" if s["spending"] in ("hsd", "kim_demets") else "")
    return BOUNDARY[b] + {"wang_tsiatis": f" (Delta = {short(s['boundary_par'])})", "haybittle_peto": f" (Z = {short(s['boundary_par'])} before the last analysis)"}.get(b, "")


def _names(s):
    """The words of the figures: those of a test of a hazard ratio, or of an equivalence design, where the inner wedge declares equivalence."""
    if is_equivalence(s):
        return {"boundary": ("Non-equivalence boundary", "Equivalence boundary"), "stop": ("Stop: non-equivalence declared", "Stop: equivalence declared"),
                "scenario": ("At the margin", "At hazard ratio 1"), "analysis": ("Analysis at the margin", "Analysis at hazard ratio 1"),
                "error": ("Failing to declare equivalence at hazard ratio 1", "Declaring equivalence at the margin"), "one": "Hazard ratio 1 (equal hazards)"}
    return {"boundary": ("Efficacy boundary", "Futility boundary"), "stop": ("Stop for efficacy", "Stop for futility"),
            "scenario": ("Under the alternative", "Under the null hypothesis"), "analysis": ("Analysis under the alternative", "Analysis under the null hypothesis"),
            "error": ("Type I error", "Type II error"), "one": "No effect (hazard ratio 1)"}


def _head(s):
    """The first part of the subtitles."""
    n = count_text(len(s["frac"]))
    if is_equivalence(s):
        return (f"{n}; equivalence margin {short(s['equiv'])} on the hazard ratio; risk at the margin {short(_ew.ew(_ew.COMPLEMENT, s['power']))}, power at hazard ratio 1 "
                f"{short(_ew.ew(_ew.COMPLEMENT, s['alpha']))}")
    return f"{n}; {'two' if s['sides'] == 2 else 'one'}-sided alpha = {short(s['alpha'])}"


def _lines(x):
    s, r, t, eq, power = x.settings, x.result, x.table, is_equivalence(x.settings), _ew.ew(_ew.COMPLEMENT, x.settings["alpha"])
    kind = "equivalence" if eq else "two-sided" if s["sides"] == 2 else "one-sided"
    out = [f"{'Power' if x.kind == 'power' else 'Design'} of a group-sequential {kind} test of the log-rank statistic, {count_text(len(s['frac']))}"]
    if eq:
        out.append(f"Equivalent when the hazard ratio lies between {short(_ew.ew(_ew.DIV, 1, s['equiv']))} and {short(s['equiv'])}; risk of declaring equivalence at the margin "
                   f"{short(_ew.ew(_ew.COMPLEMENT, s['power']))}, power at hazard ratio 1 {short(power)} ({rule_text(s, False)}; {FAMILY[s['futility_spending']]} spending for the "
                   f"declaration of equivalence); allocation ratio {short(s['ratio'])}")
    else:
        rule = {"none": "no futility rule", "non_binding": "non-binding futility, spending of the type II error", "binding": "binding futility, spending of the type II error",
                "inner_wedge": "inner wedge (stopping to accept the null hypothesis)"}[s["futility"]]
        out.append(f"Type I error {short(s['alpha'])} ({rule_text(s, False)}); {rule}; hazard ratio {short(s['hr'])}"
                   + (f" against the margin {short(s['margin'])}" if s["margin"] > 1 else "") + f"; allocation ratio {short(s['ratio'])}")
    names = {"z_efficacy": "z_nonequiv", "z_futility": "z_equiv", "p_efficacy": "p_nonequiv", "hr_efficacy": "hr_nonequiv", "hr_futility": "hr_equiv"} if eq else {}
    show = [k for k in ("analysis", "fraction", "events", "subjects", "time", "z_efficacy", "z_futility", "p_efficacy", "hr_efficacy", *(("hr_futility",) if eq else ()))
            if k in t and not (k == "z_futility" and np.isnan(t[k]).all())]
    out += ["", *fmt.print_frame([names.get(k, k) for k in show], [_ew.ew(_ew.SIGNIF, t[k].astype(np.float64), 4) for k in show], [""] * len(t)).split("\n"), "",
            f"Maximum information {short(r['max_information'])} ({short(r['inflation'])} times the fixed-sample information); final events {short(r['events_final'])} "
            f"({short(r['events_final_rounded'], 6)} rounded up)"]
    subjects = "n_total" in r
    if subjects:
        out.append(f"Subjects {short(r['n_total'])} ({short(r['n_total_rounded'], 6)} rounded up); last analysis at time {short(r['time_final'])}")
    if eq:
        out += ["Declare equivalence when |Z| is below z_equiv, non-equivalence when |Z| is at least z_nonequiv; the hazard-ratio limits are for the estimate (reciprocals below 1).",
                f"Risk of declaring equivalence at the margin achieved {short(r['consumer_risk'])}; probability of declaring equivalence at hazard ratio 1 {short(r['power_achieved'])}"]
    else:
        out.append(f"Type I error achieved {short(r['alpha_achieved'])}; power achieved {short(r['power_achieved'])}")
    e1, e0 = r["expected_h1"], r["expected_h0"]
    out.append(f"Expected events: {short(e1['events'])} {'at the margin' if eq else 'under the alternative'}, {short(e0['events'])} "
               f"{'at hazard ratio 1' if eq else 'under the null hypothesis'}"
               + (f"; subjects {short(e1['subjects'])} and {short(e0['subjects'])}; time {short(e1['time'])} and {short(e0['time'])}" if subjects else ""))
    return out


# ---------------------------------------------------------------------------------------------- checks of the arguments
def _parameter(family, par, hsd, name):
    if par is None:
        return {"hsd": hsd, "kim_demets": 2.0}.get(family, 0.0)
    if family in ("obf", "pocock"):
        raise InvalidInputError(f"{name}: {family} has no parameter")
    v = _numbers(par)
    if v is None or len(v) != 1 or not math.isfinite(v[0]):
        raise InvalidInputError(f"{name} must be one finite number (the parameter of the spending function)")
    if family == "kim_demets" and v[0] <= 0:
        raise InvalidInputError("the parameter of the Kim-DeMets family (rho) must be positive")
    return v[0]


def _fractions(k, timing):
    if timing is None:
        v = _numbers(k)
        if v is None or len(v) != 1 or not v[0].is_integer() or not 1 <= v[0] <= 50:
            raise InvalidInputError("k (the number of analyses) must be a whole number from 1 to 50")
        return _ew.ew(_ew.DIV, np.arange(1, int(v[0]) + 1, dtype=np.float64), v[0])
    v = _numbers(timing)
    if not v or not all(0 < t <= 1 for t in v) or any(a >= b for a, b in zip(v, v[1:])) or _ew.ew(_ew.ABSDIFF, v[-1], 1) > 1e-12:
        raise InvalidInputError("timing must be increasing information fractions in (0, 1] with the last equal to 1")
    return np.array(v)


def _one(x, ok, message):
    v = _numbers(x)
    if v is None or len(v) != 1 or not math.isfinite(v[0]) or not ok(v[0]):
        raise InvalidInputError(message)
    return v[0]


def _settings(hr, power, alpha, sides, k, timing, spending, spending_par, futility, futility_spending, futility_par, margin, ratio, survival, accrual, followup, loss, integration, grid,
              boundary="spending", boundary_par=None, equivalence=None):
    """The checked arguments of a design (.gs_settings)."""
    hr = _one(hr, lambda v: v > 0, "hr must be one positive finite number")
    margin = _one(margin, lambda v: v >= 1, "margin must be one number >= 1")
    power = _one(power, lambda v: 0 < v < 1, "power must be in (0, 1)")
    alpha = _one(alpha, lambda v: 0 < v < 1, "alpha must be in (0, 1)")
    sides, equiv = two_or_one(sides), NAN
    if equivalence is not None:
        # Two-sided equivalence (Jennison and Turnbull 2025, sec. 7.4): the inner-wedge test of ch. 6 with the roles exchanged. The wedge's null hypothesis is theta = 0 (equal
        # hazards), its alternative theta = +/- log(equivalence); its acceptance is the declaration of equivalence. Type I error of the wedge = risk of failing to declare
        # equivalence at hazard ratio 1 (1 - power), its power = 1 - risk of declaring equivalence at the margin (1 - alpha).
        equiv = _one(equivalence, lambda v: v > 1, "equivalence (the margin on the hazard ratio) must be one number above 1: the groups are equivalent when the hazard ratio lies between "
                     "1/margin and margin")
        if hr != 1:
            raise InvalidInputError("an equivalence design is planned for equal hazards: leave hr out or give hr = 1")
        if margin != 1:
            raise InvalidInputError("margin (non-inferiority) cannot be combined with equivalence: the equivalence margin is the argument equivalence")
        if sides != 2:
            raise InvalidInputError("an equivalence design is two-sided: use sides = 2")
        if futility not in ("none", "inner_wedge"):
            raise InvalidInputError('an equivalence design has the inner wedge as its rule for stopping to declare equivalence: leave futility out or use "inner_wedge"')
        if boundary != "spending":
            raise InvalidInputError('an equivalence design uses error spending: boundary must be "spending"')
        alpha, power, hr = _ew.ew(_ew.COMPLEMENT, power), _ew.ew(_ew.COMPLEMENT, alpha), _ew.ew(_ew.DIV, 1, equiv)
        if len(_fractions(k, timing)) >= 2:
            futility = "inner_wedge"
    if margin > 1 and sides != 1:
        raise InvalidInputError("a non-inferiority margin needs a one-sided test: use sides = 1")
    if hr >= margin:
        raise InvalidInputError("hr must be below margin (1 for a test of superiority): the experimental group is the one expected to do better; swap the groups for a hazard ratio above 1")
    tail = _ew.ew(_ew.DIV, alpha, 2) if sides == 2 else alpha
    if math.isfinite(equiv) and power <= tail:
        raise InvalidInputError("no equivalence design has such large risks: decrease alpha or increase power")
    check_power(power, alpha, sides)
    if futility in ("binding", "non_binding") and sides != 1:
        raise InvalidInputError(f'futility = "{futility}" is defined for one-sided tests; for two-sided tests use "inner_wedge"')
    if futility == "inner_wedge" and sides != 2:
        raise InvalidInputError('futility = "inner_wedge" is defined for two-sided tests; for one-sided tests use "binding" or "non_binding"')
    frac = _fractions(k, timing)
    if futility != "none" and len(frac) < 2:
        raise InvalidInputError("a futility rule needs at least two analyses")
    ratio = _one(ratio, lambda v: v > 0, "ratio must be one positive number")
    grid = int(_one(grid, lambda v: 6 <= v <= 64 and v.is_integer(), "grid must be a whole number from 6 to 64"))
    par = NAN
    if boundary != "spending":
        if futility != "none":
            raise InvalidInputError(f'a fixed boundary family (boundary = "{boundary}") has no futility rule: use boundary = "spending" with futility')
        if boundary in ("pocock", "obf") and boundary_par is not None:
            raise InvalidInputError(f"boundary_par: {boundary} has no parameter")
        if boundary == "wang_tsiatis":
            par = _one(boundary_par, lambda v: -0.5 <= v <= 0.5,
                       'boundary = "wang_tsiatis" needs boundary_par (Delta) between -0.5 and 0.5: 0 gives O\'Brien-Fleming and 0.5 Pocock boundaries')
        if boundary == "haybittle_peto":
            par = _one(3 if boundary_par is None else boundary_par, lambda v: v > 0,
                       'boundary_par of boundary = "haybittle_peto" (the constant limit of the earlier analyses on the Z scale) must be one positive number')
            if len(frac) < 2:
                raise InvalidInputError('boundary = "haybittle_peto" needs at least two analyses')
    elif boundary_par is not None:
        raise InvalidInputError("boundary_par is used with a fixed boundary family only")
    spending_par, futility_value = _parameter(spending, spending_par, -4.0, "spending_par"), _parameter(futility_spending, futility_par, -2.0, "futility_par")
    if futility == "none" and futility_par is not None:
        raise InvalidInputError("futility_par is used with a futility rule only")
    s = {"hr": hr, "power": power, "alpha": alpha, "sides": sides, "tail": tail, "frac": frac, "spending": spending, "spending_par": spending_par, "futility": futility,
         "futility_spending": futility_spending, "futility_par": futility_value, "margin": margin, "ratio": ratio, "q": share(ratio), "boundary": boundary, "boundary_par": par, "grid": grid,
         "survival": None, "accrual": None, "followup": None, "loss": None, "integration": integration, "equiv": equiv}
    if survival is not None:
        _follow(s, survival, accrual, followup, loss)
    elif followup is not None or _numbers(accrual) != [0.0] or _numbers(loss) != [0.0]:
        raise InvalidInputError("accrual, followup and loss are used with survival only")
    return s


def _follow(s, survival, accrual, followup, loss):
    """The survival of the control group and the calendar of a design."""
    if followup is None:
        raise InvalidInputError("followup is needed with survival")
    s["survival"], s["accrual"], s["followup"], s["loss"] = hazard(survival, "survival"), number(accrual, "accrual"), number(followup, "followup"), number(loss, "loss")
    if s["accrual"] == 0 and s["followup"] == 0:
        raise InvalidInputError("accrual + followup must be positive")


# ---------------------------------------------------------------------------------------------- computation, by the core
def drift(s):
    return _ew.ew(_ew.LOG, _ew.ew(_ew.DIV, s["margin"], s["hr"]))


def boundary_shape(boundary, par, frac):
    """Shape of a fixed family: b_k = c shape_k (free) or b_k = shape_k (Jennison and Turnbull 2025, sec. 2.7.1; Wang-Tsiatis shape (I_k / I_K)^(Delta - 1/2))."""
    K = len(frac)
    if boundary == "haybittle_peto":
        return np.array([par] * (K - 1) + [1.0]), [False] * (K - 1) + [True]
    return np.ones(K) if boundary == "pocock" else _ew.ew(_ew.POW, frac, -0.5 if boundary == "obf" else _ew.ew(_ew.SUB, par, 0.5)), [True] * K


def _regions(s, b):
    """The continuation regions in the form of the core: lower and upper limits, and the inner wedge or None."""
    if s["futility"] != "inner_wedge":
        return b["lower"], b["upper"], None
    ok = np.isfinite(b["lower"]) & (b["lower"] >= 0)
    return _ew.ew(_ew.NEG, b["upper"]), b["upper"], {"lower": np.where(ok, _ew.ew(_ew.NEG, b["lower"]), NAN), "upper": np.where(ok, b["lower"], NAN)}


def running(x):
    """Cumulative sums."""
    out = [float(x[0])]
    for v in x[1:].tolist():
        out.append(_ew.ew(_ew.ADD, out[-1], v))
    return np.array(out)


def _build(call, s, given):
    """The boundaries and the maximum information of a design (.gs_build)."""
    frac, r, two = s["frac"], s["grid"], s["sides"] == 2
    theta, beta = drift(s), _ew.ew(_ew.COMPLEMENT, s["power"])
    cum_alpha = _gs.spend(FAMILIES[s["spending"]], s["spending_par"], s["alpha"] if s["futility"] == "inner_wedge" else s["tail"], frac)
    cum_beta = _gs.spend(FAMILIES[s["futility_spending"]], s["futility_par"], beta, frac)
    if s["boundary"] != "spending":
        imax, upper = _gs.imax_fixed(frac, theta, *boundary_shape(s["boundary"], s["boundary_par"], frac), s["tail"], beta, two, r)
        info = _ew.ew(_ew.MUL, frac, imax)
        b, cum_alpha = {"upper": upper, "lower": _ew.ew(_ew.NEG, upper) if two else np.full(len(frac), -INF)}, None
    elif s["futility"] == "none":
        info = _ew.ew(_ew.MUL, frac, _gs.imax(frac, theta, cum_alpha, cum_beta, 3, r))
        b = _gs.bounds_spend(info, cum_alpha, two, r)
    else:
        mode = MODES[s["futility"]]
        info = _ew.ew(_ew.MUL, frac, _gs.imax(frac, theta, cum_alpha, cum_beta, mode, r))
        b = _gs.bounds_beta(info, theta, cum_alpha, cum_beta, mode, r)
        if b["kend"] < len(frac):
            raise InvalidInputError("the futility rule ends the test before the last analysis for these spending functions; use fewer analyses or another spending function")
    return _finish(call, s, info, b, theta, cum_alpha, given)


def _finish(call, s, info, b, theta, cum_alpha, given, kind="design", n_total=None):
    """Everything that follows from the information and the boundaries; also for the power of a given design (.gs_finish)."""
    K, q, r, futility = len(info), s["q"], s["grid"], s["futility"]
    lower, upper, inner = _regions(s, b)
    up1, lo1, _ = _gs.probs(info, lower, upper, theta, inner, r)
    # type I error: without the futility boundary for a non-binding rule (Jennison and Turnbull 2025, sec. 5.3), with it otherwise
    up0 = _gs.probs(info, np.full(K, -INF) if futility == "non_binding" else lower, upper, 0.0, inner, r)[0]
    events, shift, none = _gs.info_events(info, q, False), _ew.ew(_ew.LOG, s["margin"]) if s["margin"] > 1 else 0.0, np.full(K, NAN)
    p, hr = _gs.scales(info, upper, shift)
    z_fut, p_fut, hr_fut = none, none, none
    if futility in ("binding", "non_binding"):
        z_fut, (p_fut, hr_fut) = lower, _gs.scales(info, lower, shift)
    wedge = np.isfinite(b["lower"]) & (b["lower"] >= 0) if futility == "inner_wedge" else np.zeros(K, dtype=bool)
    if futility == "inner_wedge":
        z_fut, p_fut = b["lower"], none.copy()
    if wedge.any():
        p_fut[wedge], hr_wedge = _gs.scales(info[wedge], b["lower"][wedge])
    if is_equivalence(s):
        # the limits on the hazard-ratio scale are those of the estimate, above 1; the lower limits are their reciprocals
        hr, hr_fut = _ew.ew(_ew.DIV, 1, hr), none.copy()
        if wedge.any():
            hr_fut[wedge] = _ew.ew(_ew.DIV, 1, hr_wedge)
    t = {"analysis": np.arange(1, K + 1), "fraction": _ew.ew(_ew.DIV, info, info[-1]), "information": info, "events": events, "z_efficacy": upper, "p_efficacy": p, "hr_efficacy": hr,
         "z_futility": z_fut, "p_futility": p_fut, "hr_futility": hr_fut, "cum_alpha": running(_ew.ew(_ew.MUL, up0, s["sides"])), "cum_power": running(up1)}
    subjects = s["survival"] is not None
    if subjects:
        def times(mode, hazard_ratio, n=1.0):
            return _gs.survival(mode, events, s["survival"], s["loss"], hazard_ratio, q, s["accrual"], s["followup"], s["integration"] == "exact", n)
        if n_total is None and is_equivalence(s):
            # the subjects are those for which the planned events are reached when the hazards are equal; at the margin there are more events, so every analysis is reached
            n_total = times(2, s["margin"])["n"]
            alternative = times(0, s["equiv"], n_total)
        elif n_total is None:
            alternative = times(2, s["hr"])
            n_total = alternative["n"]
        else:
            alternative = times(0, s["hr"], n_total)
        null = times(0, s["margin"], n_total)
        t.update(subjects=alternative["enrolled"], time=alternative["times"], time_null=null["times"], subjects_null=null["enrolled"])
    names = ("events", *(("subjects", "time") if subjects else ()))
    e1, stop1 = _gs.expected(info, lower, upper, theta, [events, *((t["subjects"], t["time"]) if subjects else ())], inner, r)
    # stopping and expected size under the null hypothesis follow every boundary, also a non-binding one (Jennison and Turnbull 2025, sec. 5.3)
    e0, stop0 = _gs.expected(info, lower, upper, 0.0, [events, *((t["subjects_null"], t["time_null"]) if subjects else ())], inner, r)
    last = float(events[-1])
    out = {"drift": theta, "max_information": float(info[-1]), "alpha_achieved": float(t["cum_alpha"][-1]), "power_achieved": float(t["cum_power"][-1]), "events_final": last,
           "events_final_rounded": _ew.ew(_ew.CEILING, last), "expected_h1": dict(zip(names, e1.tolist())), "expected_h0": dict(zip(names, e0.tolist())), "stop_h1": stop1, "stop_h0": stop0}
    if subjects:
        out.update(n_total=n_total, n_total_rounded=_ew.ew(_ew.CEILING, n_total), time_final=float(t["time"][-1]))
    if is_equivalence(s):
        out["producer_risk"] = out["alpha_achieved"]
        out["consumer_risk"] = out["alpha_achieved"] = _ew.ew(_ew.COMPLEMENT, float(running(_ew.ew(_ew.ADD, up1, lo1))[-1]))
        out["power_achieved"] = _ew.ew(_ew.COMPLEMENT, out["producer_risk"])
    # maximum information over that of the fixed design with the same type I error and power (Jennison and Turnbull 2025, sec. 4.5)
    z = _ew.ew(_ew.ADD, _ew.ew(_ew.QNORM_COMP, s["tail"]), _ew.ew(_ew.QNORM_COMP, _ew.ew(_ew.COMPLEMENT, s["power"])))
    out["fixed_information"] = _ew.ew(_ew.DIV, _ew.ew(_ew.MUL, z, z), _ew.ew(_ew.MUL, theta, theta))
    out["inflation"] = _ew.ew(_ew.DIV, float(info[-1]), out["fixed_information"])
    return SurvXGSDesign(model_call=call, kind=kind, settings=s, table=Table(t), result=out, bounds={"lower": lower, "upper": upper, "inner": inner, "cum_alpha": cum_alpha}, info=info,
                         _record=Record(call.split("(")[0], given))


# ---------------------------------------------------------------------------------------------- sample_size_surv(design=) and power_surv(design=)
def check_design(design):
    if not isinstance(design, SurvXGSDesign):
        raise InvalidInputError("design must be a design from gs_design()")
    return design


def _template(design, fn):
    if not isinstance(design, SurvXGSDesign):
        raise InvalidInputError("design must be the result of gs_design(), which gives the boundaries and the spending functions to use")
    if is_equivalence(design.settings):
        raise InvalidInputError(f"{fn}(): design is an equivalence design (gs_design(equivalence = {short(design.settings['equiv'])})), whose error rates are not those of a test of a hazard "
                                "ratio; change its arguments in gs_design() itself")
    return design.settings


def size_of_design(call, design, hr, power, plan, given):
    """The design with the values of the call in place of its own (.gs_sample_size)."""
    d = _template(design, "sample_size_surv")
    if "sides" in plan and two_or_one(plan["sides"]) != d["sides"]:
        raise InvalidInputError(f"sides differs from that of design ({d['sides']}); give a design made with the sides you need")
    own = {k: d[k] if d["survival"] is not None else none for k, none in (("survival", None), ("accrual", 0), ("followup", None), ("loss", 0))}
    v = {**own, "alpha": d["alpha"], "ratio": d["ratio"], "integration": d["integration"], **plan}
    fixed = ("obf", "pocock")
    s = _settings(hr, power, v["alpha"], d["sides"], len(d["frac"]), d["frac"], d["spending"], None if d["spending"] in fixed else d["spending_par"], d["futility"], d["futility_spending"],
                  None if d["futility"] == "none" or d["futility_spending"] in fixed else d["futility_par"], d["margin"], v["ratio"], v["survival"], v["accrual"], v["followup"], v["loss"],
                  v["integration"], d["grid"], d["boundary"], d["boundary_par"] if d["boundary"] in ("wang_tsiatis", "haybittle_peto") else None)
    return _build(call, s, given)


def power_of_design(call, design, hr, n, events, plan, given):
    """The power of the planned boundaries for n subjects or a number of final events (.gs_power)."""
    d = _template(design, "power_surv")
    if hr >= d["margin"]:
        raise InvalidInputError("hr must be below the margin of the design (1 for superiority)")
    s = {**d, "hr": hr}
    if "ratio" in plan:
        s["ratio"] = number(plan["ratio"], "ratio", 0, True)
        s["q"] = share(s["ratio"])
    calendar = {k: plan[k] for k in ("accrual", "followup", "loss") if k in plan}
    if "survival" in plan and plan["survival"] is not None or calendar:
        if plan.get("survival") is None and d["survival"] is None:
            raise InvalidInputError("accrual, followup and loss are used with survival only")
        own = {k: d[k] if d["survival"] is not None else none for k, none in (("accrual", 0), ("followup", None), ("loss", 0))}
        _follow(s, _get(plan, "survival") or d["survival"], **{**own, **calendar})
    if "integration" in plan:
        s["integration"] = plan["integration"]
    if n is not None and s["survival"] is None:
        raise InvalidInputError("n needs survival, accrual and followup (here or in the design) to give the events; or give events")
    total = None
    if s["survival"] is not None:
        by_n = n is not None
        at = _ew.ew(_ew.ADD, s["accrual"], s["followup"]) if by_n else events
        o = _gs.survival(1 if by_n else 2, at, s["survival"], s["loss"], s["hr"], s["q"], s["accrual"], s["followup"], s["integration"] == "exact", n if by_n else 1.0)
        events, total = (float(o["events"][0]), n) if by_n else (events, o["n"])
    # the planned limits are kept, the inner limits of a wedge too
    b = {"lower": design.table["z_futility"] if s["futility"] == "inner_wedge" else design.bounds["lower"], "upper": design.bounds["upper"]}
    return _finish(call, s, _ew.ew(_ew.MUL, s["frac"], _gs.info_events(events, s["q"], True)), b, drift(s), design.bounds["cum_alpha"], given, "power", total)


# ---------------------------------------------------------------------------------------------- the numbers of the figures
def _limits_on(x, what, time):
    """The boundaries on one scale (.gs_plot_data)."""
    t, s = x.table, x.settings
    if time and "time" not in t:
        raise InvalidInputError('x_axis = "time" needs a design with survival, accrual and followup')
    efficacy, futility, wedge = t[f"{what}_efficacy"], t[f"{what}_futility"], s["futility"] == "inner_wedge"
    out = {"x": t["time"] if time else t["fraction"], "efficacy": efficacy, "futility": futility}
    if what == "z" and s["sides"] == 2:
        out["lower"] = _ew.ew(_ew.NEG, efficacy)
        if wedge:
            out["futility_lower"] = _ew.ew(_ew.NEG, futility)
    if what == "hr" and is_equivalence(s):
        out.update(lower=_ew.ew(_ew.DIV, 1, efficacy), futility_lower=_ew.ew(_ew.DIV, 1, futility))
    return out


def _steps(x):
    """The increase of a cumulative probability at each analysis."""
    return np.array([float(x[0]), *(_ew.ew(_ew.SUB, b, a) for a, b in zip(x.tolist(), x[1:].tolist()))])


def _crossing(x):
    """Probability of stopping at each analysis, by rule and hypothesis (.gs_cross_data)."""
    s, t, r, K = x.settings, x.table, x.result, len(x.table)
    d1, d0 = _steps(t["cum_power"]), _steps(t["cum_alpha"])
    if s["futility"] == "non_binding":                                                          # cum_alpha ignores a non-binding rule, the probabilities of stopping do not
        d0 = _gs.probs(x.info, x.bounds["lower"], x.bounds["upper"], 0.0, None, s["grid"])[0]
    f1, f0 = (np.zeros(K) if s["futility"] == "none" else _ew.ew(_ew.PMAX, _ew.ew(_ew.SUB, r[k], d), 0) for k, d in (("stop_h1", d1), ("stop_h0", d0)))
    return {"analysis": np.tile(t["analysis"], 4), "scenario": np.repeat(np.array(["Alternative", "Null hypothesis"], dtype=object), 2 * K),
            "rule": np.tile(np.repeat(np.array(["Efficacy", "Futility"], dtype=object), K), 2), "prob": np.concatenate([d1, f1, d0, f0])}


def _expected_share(x):
    """Expected events, subjects and time, in percent of the planned maximum (.gs_expected_data)."""
    r, rows = x.result, []
    for k, name, top in (("events", "Events", "events_final"), ("subjects", "Subjects", "n_total"), ("time", "Calendar time", "time_final")):
        if top in r:
            rows += [(name, h, r[e][k], _ew.ew(_ew.MUL, _ew.ew(_ew.DIV, r[e][k], r[top]), 100), r[top]) for h, e in (("Alternative", "expected_h1"), ("Null hypothesis", "expected_h0"))]
    return {k: np.array(v, dtype=object if j < 2 else np.float64) for j, (k, v) in enumerate(zip(("quantity", "scenario", "value", "percent", "maximum"), zip(*rows)))}


def _power_curve(x, points=25):
    """Power of the planned boundaries against the final number of events (.gs_power_data)."""
    if is_equivalence(x.settings):
        raise InvalidInputError('what = "power" is not available for an equivalence design (its error rates are not those of a test of a hazard ratio)')
    events = _ew.ew(_ew.MUL, x.result["events_final"], _core.seq(0.4, 1.6, points))
    return {"events": events, "power": np.array([power_of_design("power_surv()", x, x.settings["hr"], None, e, {}, {}).result["power_achieved"] for e in events.tolist()])}


def _spending_curves(x, points=101):
    """The spending functions (.gs_spend_curve)."""
    s = x.settings
    if s["boundary"] != "spending":
        raise InvalidInputError(f'a design with fixed boundaries ({s["boundary"]}) has no spending function to draw; the cumulative type I error spent is in to_frame()["cum_alpha"]')
    t = _core.seq(0, 1, points)
    out = {"t": t, "alpha": _gs.spend(FAMILIES[s["spending"]], s["spending_par"], s["alpha"] if s["futility"] == "inner_wedge" else s["tail"], t)}
    if s["futility"] != "none":
        out["beta"] = _gs.spend(FAMILIES[s["futility_spending"]], s["futility_par"], _ew.ew(_ew.COMPLEMENT, s["power"]), t)
    return out


class SurvXGSDesign(Result):
    """A group-sequential design. Attributes: ``table`` (one row for each analysis), ``result`` (a dict with the maximum information, final events, subjects, expected sizes and
    achieved error rates), ``bounds`` (the limits on the Z scale), ``info`` (the information of the analyses), ``kind`` ("design", or "power" for a given size), ``settings`` and
    ``model_call``."""
    _r_class = "SurvXGSDesign"
    _slots = ("model_call", "kind", "settings", "table", "result", "bounds", "info")

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for the result of gs_design(), which is a design and not a regression model; use summary(), to_frame() and plot()"

    def _method_keys(self):
        s = self.settings
        rule = {"obf": ["lan_demets1983"], "pocock": ["lan_demets1983"], "hsd": ["hwang1990"], "kim_demets": ["kim_demets1987"]}[s["spending"]] if s["boundary"] == "spending" else {
            "pocock": ["pocock1977"], "obf": ["obrien_fleming1979"], "wang_tsiatis": ["wang_tsiatis1987"], "haybittle_peto": ["haybittle1971", "peto1976"]}[s["boundary"]]
        return ["jennison_turnbull2025", "schoenfeld1983", *(["pintilie2002"] if s["survival"] is not None else []), *rule]

    def __repr__(self):
        return "\n".join([*_lines(self), "", *_render.method_lines(self._method_keys())])

    def summary(self):
        """The printed report with the probability of stopping at each analysis."""
        names = ("at_margin", "at_hr_1") if is_equivalence(self.settings) else ("alternative", "null")
        stop = {"analysis": self.table["analysis"], names[0]: self.result["stop_h1"], names[1]: self.result["stop_h0"]}
        return FitSummary(model_call=self.model_call, coefficients=self.table, tables={"table": self.table, "stopping": Table(stop)},
                          text=[*_lines(self), "", "Probability of stopping at each analysis", fmt.print_frame(list(stop), list(stop.values()), [""] * len(self.table))])

    def to_frame(self):
        """The table of the analyses as a pandas data frame."""
        return self.table.to_frame()

    @figure(omit=("shade", "alpha", "interval"), what=WHAT, x_axis=("information", "time"))
    def plot(self, d, what="z", x_axis="information", grid=False):
        """The boundaries, the spending functions, or the probabilities and sizes that follow from the design.

        Parameters
        ----------
        what : {"z", "p", "hr", "spending", "crossing", "expected", "timeline", "power"}
            "z", "p", "hr": the boundaries as standardised statistics, one-sided p-values or hazard ratios. "spending": the spending functions with the planned analyses.
            "crossing": probability of stopping at each analysis under the alternative and the null hypothesis. "expected": expected events, subjects and time in percent of the
            planned maximum. "timeline": accrual, follow-up and analyses in calendar time (needs `survival`). "power": power of the planned boundaries against the final number of
            events.
        x_axis : {"information", "time"}
            For the boundaries: information fraction or calendar time.
        reference : bool
            The line of no effect, the nominal level, the planned maximum or the planned power.
        grid : bool
            Light grid lines.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        if what in ("z", "p", "hr"):
            return self._draw_limits(d, what, x_axis == "time", grid)
        return {"spending": self._draw_spending, "crossing": self._draw_crossing, "expected": self._draw_expected, "timeline": self._draw_timeline, "power": self._draw_power}[what](d, grid)

    def _subtitle(self, more=""):
        s = self.settings
        return f"{_head(s)}; {rule_text(s)}{more}"

    def _with_effect(self):
        return self._subtitle("" if is_equivalence(self.settings) else f"; hazard ratio {short(self.settings['hr'])}")

    def _draw_limits(self, d, what, time, grid):
        s, v, names = self.settings, _limits_on(self, what, time), _names(self.settings)
        futility = np.isfinite(v["futility"]).any()
        d.series(names["boundary"][:1 + int(futility)])
        ax = panel(d, grid)
        level, label, ylab, title = {
            "z": (0, "No effect (Z = 0)", "Standardised log-rank statistic (Z)", "Stopping boundaries"),
            "p": (s["tail"], "Nominal one-sided level", "One-sided p-value", "Stopping boundaries on the p-value scale"),
            "hr": (1, names["one"], "Hazard ratio at the boundary (experimental over control)", "Stopping boundaries on the hazard-ratio scale")}[what]
        d.reference_line(ax, y=level, label=label)
        seen = []
        for i, keys in enumerate((("efficacy", "lower"), ("futility", "futility_lower"))[:1 + int(futility)]):
            d.marker[i] = d.marker[i] or "o^"[i]
            for k in keys:
                if k in v:
                    y = np.where(np.isfinite(v[k]) & ((v[k] > 0) | (what == "z")), v[k], NAN)
                    seen.append(y)
                    d.line(ax, i, v["x"], y)
        seen = np.concatenate([*seen, [level]])
        if d.scale["y"] is None and what == "hr" and np.isfinite(seen).any():
            axis_of_ratios(ax, float(np.nanmin(seen)), float(np.nanmax(seen)), "y")
        elif d.scale["y"] is None and what == "p":
            ax.set_yscale("log")
        rule = {"none": "no futility rule", "non_binding": "non-binding futility", "binding": "binding futility",
                "inner_wedge": "inner wedge declares equivalence" if is_equivalence(s) else "inner wedge"}[s["futility"]]
        d.texts(title=title, subtitle=self._subtitle(f"; {rule}"), xlab="Calendar time of the analysis" if time else "Information fraction", ylab=ylab)
        return Table(v)

    def _draw_spending(self, d, grid):
        s, v, t = self.settings, _spending_curves(self), self.table
        d.series(_names(s)["error"][:len(v) - 1])
        ax = panel(d, grid)
        for i, k in enumerate(list(v)[1:]):
            d.line(ax, i, v["t"], v[k])
        at = {"alpha": self.bounds["cum_alpha"]}
        if "beta" in v:
            at["beta"] = _gs.spend(FAMILIES[s["futility_spending"]], s["futility_par"], _ew.ew(_ew.COMPLEMENT, s["power"]), t["fraction"])
        for i, k in enumerate(at):
            d.points(ax, i, t["fraction"], at[k], marker="o^"[i], size=5)
        first, second = FAMILY[s["spending"]], FAMILY[s["futility_spending"]]
        d.texts(title="Spending functions", xlab="Information fraction", ylab="Cumulative error spent", caption="Points: the planned analyses.",
                subtitle=f"{first} (failing to declare equivalence at hazard ratio 1) and {second} (declaring equivalence at the margin)" if is_equivalence(s) and "beta" in v
                else first + (f" (type I) and {second} (type II)" if "beta" in v else ""))
        return Table(v)

    def _draw_crossing(self, d, grid):
        v, names, K = _crossing(self), _names(self.settings), len(self.table)
        futility = (v["prob"][v["rule"] == "Futility"] > 0).any()
        d.series(names["stop"][:1 + int(futility)])
        axes = d.panels(titles=names["scenario"])
        p, top = v["prob"].reshape(4, K), 0.0
        for j, ax in enumerate(axes):
            if grid:
                ax.grid(axis="y", color="#E6E6E6", linewidth=0.6)
                ax.set_axisbelow(True)
            d.bars(ax, 0, v["analysis"][:K], p[2 * j])
            total = p[2 * j]
            if futility:
                d.bars(ax, 1, v["analysis"][:K], p[2 * j + 1], base=p[2 * j])
                total = _ew.ew(_ew.ADD, p[2 * j], p[2 * j + 1])
            top = max(top, float(total.max()))
        for ax in axes:
            ax.set_ylim(0, top * 1.06)
            ax.set_xlim(0.4, K + 0.6)
            ax.set_xticks(range(1, K + 1) if K <= 12 else range(1, K + 1, 5))
        d.texts(title="Probability of stopping at each analysis", subtitle=self._with_effect(), xlab="Analysis", ylab="Probability of stopping")
        return Table(v)

    def _draw_expected(self, d, grid):
        v, names = _expected_share(self), _names(self.settings)
        d.series(names["scenario"])
        ax = panel(d, False)
        if grid:
            ax.grid(axis="y", color="#E6E6E6", linewidth=0.6)
            ax.set_axisbelow(True)
        m = len(v["value"]) // 2
        at = np.arange(m, dtype=np.float64)
        for i in range(2):
            x, y = at + (i - 0.5) * 0.36, v["percent"][i::2]
            d.bars(ax, i, x, y, width=0.34)
            for a, b, c in zip(x, y, v["value"][i::2].tolist()):
                ax.annotate(short(c, 3), (a, b), (0, 2), textcoords="offset points", ha="center", va="bottom", fontsize=8)
        d.reference_line(ax, y=100, label="Planned maximum")
        ax.set_xticks(at, v["quantity"][::2].tolist())
        ax.set_xlim(-0.6, m - 0.4)
        ax.set_ylim(0, 115)
        d.texts(title="Expected size of the trial as a share of the planned maximum", subtitle=self._with_effect(), ylab="Expected value, percent of the planned maximum",
                caption="Above each bar: the expected value in original units.")
        return Table(v)

    def _draw_timeline(self, d, grid):
        s, t, names = self.settings, self.table, _names(self.settings)
        if "time" not in t:
            raise InvalidInputError('what = "timeline" needs a design with survival, accrual and followup (the calendar time of the analyses)')
        d.series(names["analysis"])
        ax, end, K = panel(d, False), float(t["time"][-1]), len(t)
        if grid:
            ax.grid(axis="x", color="#E6E6E6", linewidth=0.6)
            ax.set_axisbelow(True)
        ax.barh([1], [min(s["accrual"], end)], height=0.4, color="#8C8C8C")
        ax.barh([2], [max(end - s["accrual"], 0)], left=[min(s["accrual"], end)], height=0.4, color="#C9C9C9")
        top, right = 3.3 + 0.3 * np.arange(K), max(end, float(t["time_null"].max())) * 1.04                     # the texts are stairs, so that they never overlap
        ax.vlines(t["time"], 0.6, top, color="#8C8C8C", linewidth=0.6, linestyle=(0, (1, 2)), zorder=0.5)
        for i, (k, y) in enumerate((("time", 3.0), ("time_null", 2.7))):
            d.marker[i] = d.marker[i] or "D^"[i]
            d.lty[i] = "none"
            d.line(ax, i, t[k], np.full(K, y))
        for i, (a, e) in enumerate(zip(t["time"].tolist(), t["events"].tolist())):
            left = a > 0.16 * right                                          # the lines of the earlier analyses end below the text
            ax.annotate(f"{i + 1}: {short(e, 3)} events", (a, top[i]), (-3 if left else 3, 0), textcoords="offset points", ha="right" if left else "left", va="center", fontsize=8)
        ax.set_yticks([1, 2, 3], ["Accrual", "Follow-up", "Analyses"])
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(0.6, top[-1] + 0.3)
        ax.set_xlim(0, right)
        d.texts(title="Calendar-time layout of accrual, follow-up and analyses", subtitle=self._with_effect(), xlab="Calendar time since the first subject enters",
                caption="Beside each analysis: its number and the events planned.")
        return Table({"analysis": t["analysis"], "time": t["time"], "time_null": t["time_null"], "events": t["events"], "subjects": t["subjects"]})

    def _draw_power(self, d, grid):
        v, r = _power_curve(self), self.result
        d.series(["Power of the design"])
        ax = panel(d, grid)
        d.reference_line(ax, y=self.settings["power"], label="Planned power")
        d.line(ax, 0, v["events"], v["power"])
        ax.plot([r["events_final"]], [r["power_achieved"]], "o", color="#D55E00", markersize=6, zorder=3)
        ax.set_ylim(-0.02, 1.02)
        d.texts(title="Power against the number of events", subtitle=self._with_effect(), xlab="Final number of events (limits as planned)",
                ylab="Power (probability of crossing an efficacy boundary)", caption="Point: the planned design.")
        return Table(v)


@public(spending=tuple(FAMILIES), futility=FUTILITY, futility_spending=("hsd", "obf", "pocock", "kim_demets"), integration=("exact", "simpson"), boundary=BOUNDARIES)
def gs_design(hr=None, power=0.9, alpha=0.05, sides=2, k=3, timing=None, spending=SPENDING, spending_par=None, futility="none", futility_spending="hsd", futility_par=None, margin=1,
              ratio=1, survival=None, accrual=0, followup=None, loss=0, integration="exact", grid=18, boundary="spending", boundary_par=None, equivalence=None):
    """Group-sequential design of the log-rank test.

    Boundaries, maximum information and events of a trial with interim analyses and, when the control survival is given, its subjects and the calendar times of the analyses, with
    the expected events, subjects and time under the null hypothesis and the alternative.

    Use it when a trial compares two groups by the log-rank test (or the score test of the Cox model with one binary covariate) under proportional hazards and may be stopped early
    for efficacy, futility or both; with `equivalence`, when the groups are to be shown equivalent.

    Use something else when one analysis only is planned (:func:`sample_size_surv`, :func:`power_surv`), when the effect is a cause-specific or subdistribution hazard ratio or a
    restricted mean (the fixed-sample designs of :func:`sample_size_surv`), when the design may change after an interim analysis (:func:`adaptive_design`), or when the trial has
    already given data (:func:`gs_monitor`, :func:`gs_rci`).

    Parameters
    ----------
    hr : float
        Hazard ratio of the alternative (experimental over control), positive and below `margin`; swap the groups for a hazard ratio above 1. Left out, or 1, with `equivalence`.
    power : float
        Power at `hr`, in (0, 1).
    alpha : float
        Type I error, in (0, 1); the total over both tails when ``sides=2``.
    sides : {2, 1}
        Two-sided designs are symmetric: the type I error is spent equally in the two tails.
    k : int
        Number of analyses, 1 to 50; one analysis is the fixed design. Without effect when `timing` is given.
    timing : sequence of floats, optional
        Information fractions of the analyses: increasing, in (0, 1], the last equal to 1. Default: equally spaced.
    spending : {"obf", "pocock", "hsd", "kim_demets"}
        Spending function of the type I error: that of Lan and DeMets which approximates the O'Brien-Fleming or the Pocock boundaries, Hwang-Shih-DeCani (parameter gamma), or the
        power family of Kim and DeMets (parameter rho). Used with ``boundary="spending"`` only.
    spending_par : float, optional
        gamma of "hsd" (default -4; negative values spend late) or rho of "kim_demets" (positive, default 2). The other two families have none.
    futility : {"none", "non_binding", "binding", "inner_wedge"}
        "non_binding", "binding": one-sided tests. "inner_wedge": two-sided tests, stopping when the statistic is small in absolute value. Needs at least two analyses.
    futility_spending : {"hsd", "obf", "pocock", "kim_demets"}
        Spending function of the type II error; without effect when there is no futility rule.
    futility_par : float, optional
        Its parameter (default -2 for "hsd"); with a futility rule only.
    margin : float
        Non-inferiority margin on the hazard ratio, at least 1 (1: a test of superiority). Above 1 the test is one-sided and `hr` may be 1.
    ratio : float
        Experimental subjects per control subject.
    survival : float or dict, optional
        Hazard of the control group, as in :func:`sample_size_surv`: a constant rate, ``{"rate": ..., "cut": ...}``, ``{"median": ...}`` or ``{"time": ..., "surv": ...}``. Without it
        the design gives information and events only.
    accrual, followup : float
        Duration of the uniform entry of the subjects and of the follow-up after it; `followup` is needed with `survival`, and both are used with `survival` only.
    loss : float
        Hazard of loss to follow-up, equal in both groups; with `survival` only.
    integration : {"exact", "simpson"}
        Probability of an event, as in :func:`sample_size_surv`; without effect when `survival` is not given.
    grid : int
        Grid parameter of the numerical integration, 6 to 64 (18: errors below 1e-8).
    boundary : {"spending", "pocock", "obf", "wang_tsiatis", "haybittle_peto"}
        Rule of the efficacy boundaries: error spending, or a fixed family: constant on the Z scale, proportional to 1/sqrt(t), proportional to t^(Delta - 1/2), or one limit before the
        last analysis. A fixed family has no futility rule.
    boundary_par : float, optional
        Delta of "wang_tsiatis" (required, -0.5 to 0.5: 0 is O'Brien-Fleming, 0.5 is Pocock), or the limit Z of the earlier analyses of "haybittle_peto" (default 3).
    equivalence : float, optional
        Equivalence margin on the hazard ratio, above 1: the groups are equivalent when the hazard ratio lies between ``1/equivalence`` and `equivalence`. The design is two-sided, planned
        for equal hazards, uses error spending and the inner wedge. `alpha` is then the risk of declaring equivalence at the margin and `power` the probability of declaring it at the
        hazard ratio 1.

    Returns
    -------
    SurvXGSDesign
        ``to_frame()`` (and ``table``) has one row for each analysis: information, events, the boundaries as Z, one-sided p-value and hazard ratio, the cumulative type I error and
        power and, with `survival`, the subjects and calendar times. ``result`` has the maximum information, final events and subjects, the error rates achieved, the expected sizes under
        both hypotheses, the probabilities of stopping and ``inflation``, the maximum information over that of the fixed design. Methods: ``summary()`` (adds the probabilities of
        stopping), ``plot()``.

    Raises
    ------
    InvalidInputError
        For an argument outside its domain and for a combination without meaning, such as a futility rule with a fixed family, or `accrual` without `survival`.

    Notes
    -----
    The statistics of the analyses are jointly normal with mean theta sqrt(I_j) and covariance sqrt(I_j / I_l), theta = log(margin) - log(hr) and I = d q (1 - q) for d events with
    the share q in the experimental group (Schoenfeld 1983; Jennison and Turnbull 2025, eq. 3.1, 17.1-17.2). The boundaries spend the type I error f(t_j) - f(t_(j-1)) at analysis j
    (Lan and DeMets 1983); the lower boundaries, or the inner wedge, spend the type II error in the same way. With "non_binding" the type I error ignores the futility boundaries.
    The maximum information is the value for which the last boundaries meet at the stated power. The number of subjects is the final events divided by the probability of an event
    by the end of follow-up, and the time of an analysis is when the expected events reach the planned ones (an extension of the sources). An equivalence design is the inner-wedge
    test with the roles of the hypotheses exchanged (Jennison and Turnbull 2025, sec. 7.4); its use for the log-rank statistic is an extension.

    Interpreting the result. The trial stops for efficacy when the statistic (positive when the experimental group does better) reaches ``z_efficacy``, and for futility when it is
    below ``z_futility``; ``hr_efficacy`` is the estimated hazard ratio on that boundary. The expected events under the alternative are below the maximum because the trial may stop
    early; ``inflation`` is the price of the interim analyses.

    Assumptions: proportional hazards (check with :func:`ph_test` on pilot data), uniform entry, constant loss, and a control hazard that is a good guess: the planned events and times
    move with it, the boundaries do not.

    References
    ----------
    Jennison C, Turnbull BW (2025) Group Sequential and Adaptive Methods for Clinical Trials, 2nd ed. Chapman and Hall/CRC.

    Lan KKG, DeMets DL (1983) Discrete sequential boundaries for clinical trials. Biometrika 70:659-663.

    All references: ``sx_references("gs_design")``.

    See Also
    --------
    gs_monitor, gs_rci, gs_derived, cond_power, sample_size_surv, power_surv

    Examples
    --------
    >>> import survx
    >>> d = survx.gs_design(hr=0.7, alpha=0.05, sides=1, k=3, survival={"median": 12}, accrual=12, followup=18)
    >>> d.table["z_efficacy"].round(2).tolist()
    [3.2, 2.14, 1.69]
    >>> round(d.result["n_total"], 1)
    402.7
    """
    values = dict(locals())
    given = {a: v for a, v in values.items() if v is not DEFAULTS[a]}
    if hr is None:
        if equivalence is None:
            raise InvalidInputError("hr is required: the hazard ratio of the experimental to the control group (only a design with equivalence is planned without it)")
        values["hr"] = 1
    if boundary != "spending" and (spending is not SPENDING or spending_par is not None):
        raise InvalidInputError('spending and spending_par are used with boundary = "spending" only')
    values["spending"] = str(spending)
    return _build(f"gs_design({', '.join(f'{a}={v!r}' for a, v in given.items())})", _settings(**values), given)


DEFAULTS = {a: p.default for a, p in inspect.signature(gs_design).parameters.items()}
