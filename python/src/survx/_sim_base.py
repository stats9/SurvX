"""Baselines of a cause from a table of the cumulative hazard, a fitted Cox model or a function of time (r/R/simulate_base.R).

All are turned into a piecewise exponential specification before the generator runs: the hazard is constant between two successive times,
h_j = {H(t_j) - H(t_{j-1})} / (t_j - t_{j-1}), t_0 = 0, H(0) = 0, which is the linear interpolation of the table and, for a Cox model, the assumption of
Breslow (1974). After the last time nothing is known, so the study must end there at the latest.
"""
import math

import numpy as np

from . import _core, _ew
from ._design import increasing
from ._sim_spec import INF, ew, f7, finite, gap, grid_of, listed, middle, sig, stop, user_values

KEYS = ("baseline", "times", "cumhaz", "fit", "stratum", "cause", "cuts", "rates", "hazard", "grid")


def is_base(sp):
    return isinstance(sp, dict) and sp.get("baseline") in ("table", "cox", "user") if isinstance(sp, dict) and isinstance(sp.get("baseline"), str) else False


def mean_hazard(f, a, b, what):
    """The mean of the hazard over each interval (a, b): three-point Gauss-Legendre rule (Abramowitz and Stegun 1964, table 25.4)."""
    m, h = middle(a, b), ew(_ew.DIV, ew(_ew.SUB, b, a), 2)
    d = ew(_ew.MUL, h, ew(_ew.SQRT, 0.6))
    v1, v2, v3 = (user_values(f, t, what, "hazard") for t in (ew(_ew.SUB, m, d), m, ew(_ew.ADD, m, d)))
    if (v1 < 0).any() or (v2 < 0).any() or (v3 < 0).any():
        stop(f"{what}: 'hazard' must not be negative")
    return ew(_ew.DIV, ew(_ew.ADD, ew(_ew.MUL, ew(_ew.ADD, v1, v3), 5), ew(_ew.MUL, v2, 8)), 18)


def of_function(sp, what):
    """A user baseline as a table: times, cumulative hazard and the largest error of the survival at the middle of the intervals."""
    hz, ch = sp.get("hazard"), sp.get("cumhaz")
    if (hz is None) == (ch is None) or not callable(ch if hz is None else hz):
        stop(f"{what}: a user baseline needs one of 'hazard' or 'cumhaz', a function of time (covariates act through 'formula', 'coef' and 'tt')")
    t = grid_of(sp.get("grid"), what)
    a = np.concatenate([[0.0], t[:-1]])
    mid = middle(a, t)
    if hz is None:
        H, Hm = user_values(ch, t, what, "cumhaz"), user_values(ch, mid, what, "cumhaz")
        before = np.concatenate([[0.0], H[:-1]])
    else:
        H = _core.cumulate(ew(_ew.MUL, mean_hazard(hz, a, t, what), ew(_ew.SUB, t, a)))
        before = np.concatenate([[0.0], H[:-1]])
        Hm = ew(_ew.ADD, before, ew(_ew.MUL, mean_hazard(hz, a, mid, what), ew(_ew.SUB, mid, a)))
    survival = lambda h: ew(_ew.EXP, ew(_ew.MUL, h, -1))
    return t, H, _core.reduce(_core.MAXABS, ew(_ew.SUB, survival(Hm), survival(middle(before, H))))


def of_fit(sp, what):
    """The increasing points (time, cumulative hazard) of a model of cox() or csc()."""
    from .cox import CoxFit
    from .csc import CSCFit
    fit, k, s = sp.get("fit"), sp.get("cause"), sp.get("stratum")
    if not isinstance(fit, (CoxFit, CSCFit)):
        stop(f"{what}: 'fit' must be a model fitted by cox() or by csc() with the Cox baseline; for a parametric fit give 'baseline' with 'theta' = fit.coef(), and for a frailty fit give "
             "the table of its baseline (baseline = \"table\")")
    if isinstance(fit, CSCFit):
        if isinstance(k, bool) or k not in range(1, fit.K + 1):
            stop(f"{what}: a csc() fit needs 'cause' (the number of the cause whose baseline is taken, 1 to {fit.K})")
        t, H, code = fit._cause_baseline(int(k))
    else:
        if k is not None:
            stop(f"{what}: 'cause' belongs to a csc() fit")
        if fit.tt is not None:
            stop(f"{what}: a cox() fit with time-varying coefficients (tt()) has no single baseline; give the effect through 'tt' of the cause and the baseline as a table")
        t, H, code = fit._rows().baseline(fit.coefficients.values)
    if len(H) and not (H > 0).any():
        stop(f"{what}: the baseline hazard of the fit at covariate values 0 is below the smallest number, because the covariates are far from 0; measure them from a central value "
             "(I(year - 2000), say) and fit again")
    if fit.strata is not None:
        lev = [str(a) for a in fit.strata_levels]
        if s is None or str(s) not in lev:
            stop(f"{what}: the fit has a baseline by stratum: give 'stratum', one of {listed(lev)}")
        keep = code == lev.index(str(s))
        t, H = t[keep], H[keep]
    elif s is not None:
        stop(f"{what}: 'stratum' was given but the fit has no strata()")
    up = H > np.concatenate([[0.0], H[:-1]])                 # the failure times: where the cumulative hazard increases
    if not up.any() or t[up][0] <= 0:
        stop(f"{what}: the fit has no failure time after 0")
    return t[up], H[up]


class Piecewise(dict):
    """A converted specification, with where it came from."""
    origin = None


def convert_one(sp, what):
    kind = sp["baseline"]
    wrong = lambda *names: any(sp.get(k) is not None for k in names)
    if wrong("rate", "shape", "location", "Q", "theta", "knots", "cuts", "rates"):
        stop(f"{what}: a {kind} baseline takes no parameters of a parametric family (rate, shape, location, Q, theta, knots, cuts, rates)")
    if sp.get("scale") not in (None, "PH", "PO", "additive", "subdistribution"):
        stop(f"{what}: a {kind} baseline is a hazard and is not available with scale = \"AFT\"")
    error = None
    if kind == "user":
        if wrong("fit", "stratum", "cause", "times"):
            stop(f"{what}: 'times', 'fit', 'stratum' and 'cause' do not belong to baseline = \"user\"")
        t, H, error = of_function(sp, what)
    elif wrong("hazard", "grid"):
        stop(f"{what}: 'hazard' and 'grid' belong to baseline = \"user\"")
    elif kind == "table":
        if wrong("fit", "stratum", "cause"):
            stop(f"{what}: 'fit', 'stratum' and 'cause' belong to baseline = \"cox\"")
        t, H = finite(sp.get("times")), finite(sp.get("cumhaz"))
        if t is None or H is None or len(t) != len(H) or (t <= 0).any() or (H <= 0).any():
            stop(f"{what}: a table baseline needs 'times' and 'cumhaz' (the cumulative hazard at those times), positive numbers of the same length; time 0 with value 0 is implied")
    else:
        if wrong("times", "cumhaz"):
            stop(f"{what}: 'times' and 'cumhaz' belong to baseline = \"table\"")
        t, H = of_fit(sp, what)
    if not increasing(t) or not increasing(H) or H[0] <= 0:
        stop(f"{what}: 'times' and 'cumhaz' must both be strictly increasing (a hazard of zero over an interval is not available)")
    step = lambda v: ew(_ew.SUB, v, np.concatenate([[0.0], v[:-1]]))
    r = ew(_ew.DIV, step(H), step(t))
    out = Piecewise({"baseline": "exponential", "rate": r[0]} if len(t) == 1 else {"baseline": "pwexp", "cuts": t[:-1], "rates": r})
    out.update({k: v for k, v in sp.items() if k not in KEYS})
    out.origin = {"kind": kind, "points": len(t), "last": float(t[-1]), "stratum": sp.get("stratum"), "cause": sp.get("cause"), "error": error}
    return out


def convert(causes, lab):
    """The causes with piecewise exponential baselines, and the smallest of the last times (inf without any)."""
    last, out = INF, []
    for sp, name in zip(causes, lab):
        what, by = f"cause '{name}'", sp.get("by")
        if isinstance(by, dict) and by and all(isinstance(b, dict) for b in by.values()):              # the parameters of a level replace those of the cause
            full = {k: {**{a: v for a, v in sp.items() if a not in ("strata", "by")}, **b} for k, b in by.items()}
            if any(map(is_base, full.values())):
                full = {k: convert_one(z, f"{what} (stratum '{k}')") if is_base(z) else z for k, z in full.items()}
                last = min([last, *(z.origin["last"] for z in full.values() if isinstance(z, Piecewise))])
                sp = {**{a: v for a, v in sp.items() if a not in (*KEYS, "rate", "shape", "location", "Q", "theta", "knots")}, "by": full}
        elif is_base(sp):
            sp = convert_one(sp, what)
            last = min(last, sp.origin["last"])
        out.append(sp)
    return out, last


def origin_text(causes, lab):
    """One printed line for every cause whose baseline came from a table, a fit or a function."""
    out = []
    for sp, name in zip(causes, lab):
        by = sp.get("by")
        for level, part in (by.items() if isinstance(by, dict) else [(None, sp)]):
            o = getattr(part, "origin", None)
            if o is None:
                continue
            source = {"user": "a function on a grid", "table": "a table"}.get(o["kind"]) or "a fitted Cox model" + (f" (cause {o['cause']} of csc)" if o["cause"] is not None else "") + (
                f", stratum '{o['stratum']}'" if o["stratum"] is not None else "")
            out.append(f"Baseline of cause '{name}'" + (f" in stratum '{level}'" if by is not None else "") + f": piecewise constant hazard from {source}, {o['points']} interval(s), known up to "
                       f"time {f7(o['last'])}" + (f"; largest difference of the baseline survival from that of the function {sig(o['error'], 2)}" if o["error"] is not None else ""))
    return out


def functions_of_time(causes):
    """The functions g(t) of 'tt': their last grid time and a line on the approximation."""
    last, text = INF, []
    for sp in causes:
        tt = sp.get("tt")
        for el in [tt] if isinstance(tt, dict) else tt if isinstance(tt, (list, tuple)) else ():
            if not isinstance(el, dict) or not callable(el.get("g")):
                continue
            grid = grid_of(el.get("grid"), "'tt'")
            e = gap(el["g"], user_values(el["g"], grid, "'tt'", "g"), grid, "'tt'")
            last = min(last, float(grid[-1]))
            text.append(f"Function g(t) of 'tt': linear between {len(grid)} grid times from {f7(grid[0])} to {f7(grid[-1])}, constant outside; largest difference at the middle of the intervals "
                        f"{sig(e, 2)}")
    return last, text


def check_end(tau, times, last):
    """The study may not run past the last time that is known."""
    if not tau <= last or times is not None and len(times) and not times[-1] <= last:
        stop(f"a baseline from a table, a fitted model or a function, and a function g(t), are known up to time {last!r}: give tau (or administrative censoring) no larger than that, and times "
             "and tmax within it")


__all__ = ["check_end", "convert", "functions_of_time", "is_base", "math", "mean_hazard", "origin_text"]
