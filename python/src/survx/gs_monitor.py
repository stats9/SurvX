"""Analysis of a running group-sequential trial: cond_power(), curtail_bounds(), gs_monitor(), gs_rci(), gs_derived() and monitor_plot() (r/R/gs_monitor.R, r/R/gs_monitor_plot.R)."""
import math

import numpy as np

from . import _ew, _gs
from . import _format as fmt
from ._args import _numbers, public
from ._design import increasing, positive, positive_one, share, two_or_one
from ._errors import InvalidInputError
from ._plot._figure import figure
from ._plot._forest import axis_of_ratios
from ._settings import Record
from .gs_design import FAMILIES, MODES, boundary_shape, check_design, drift, is_equivalence
from .results import Table
from .roc import panel

INF, NAN = math.inf, math.nan
OBSERVED = "events differ from the planned events and the design uses a fixed boundary family: observed events need a spending design"
SOURCES = "x must be the result of gs_rci(), curtail_bounds(), gs_derived() or cond_power()"


def _statistics(z, message="z must be finite numbers"):
    v = _numbers(z)
    if not v or not all(map(math.isfinite, v)):
        raise InvalidInputError(message)
    return np.array(v)


def _between(x, low, high, message):
    v = _numbers(x)
    if v is None or len(v) != 1 or not low < v[0] < high:
        raise InvalidInputError(message)
    return v[0]


def _reference(events, events_final, alpha, sides, ratio, n=None):
    """The checked fixed-sample test at the end of the trial (.gm_check)."""
    events = positive(events, "events")
    if n is not None and len(events) not in (1, n):
        raise InvalidInputError("events must have one value or one per statistic in z")
    final = _numbers(events_final)
    if final is None or len(final) != 1 or not math.isfinite(final[0]) or final[0] <= 0:
        raise InvalidInputError("events_final must be one positive number: the events at the final analysis of the reference test")
    if any(e >= final[0] for e in events):
        raise InvalidInputError("events must be below events_final (the trial has not reached the final analysis of the reference test)")
    alpha = positive(alpha, "alpha", True)
    if len(alpha) != 1:
        raise InvalidInputError("alpha must be one number")
    sides, q = two_or_one(sides), share(positive_one(ratio, "ratio"))
    return {"events": np.array(events * n if n is not None and len(events) == 1 else events), "sides": sides, "q": q, "crit": _ew.ew(_ew.QNORM_COMP, _ew.ew(_ew.DIV, alpha[0], sides)),
            "info_final": _gs.info_events(final[0], q, True), "final": final[0]}


def _effect(hr):
    return None if hr is None else _ew.ew(_ew.NEGLOG, positive_one(hr, "hr"))


def _attributes(s, type):
    return {"information_final": s["info_final"], "events_final": s["final"], "critical_value": s["crit"], "sides": s["sides"], "type": type}


@public(type=("conditional", "predictive"))
def cond_power(z, events, events_final, alpha=0.05, sides=2, ratio=1, hr=None, type="conditional"):
    """Conditional and predictive power of a log-rank test at an interim analysis.

    The probability that a fixed-sample reference test rejects at its final analysis, given the statistic of an interim analysis: at chosen hazard ratios (conditional power), or
    averaged over the hazard ratios that the data support (predictive power).

    Use it when an interim statistic is available and the chance of a significant final analysis is asked, to inform investigators or to judge futility.

    Use something else when the boundaries of a group-sequential design are to be applied (:func:`gs_monitor`), or when the effect is not a hazard ratio.

    Parameters
    ----------
    z : float or sequence of floats
        Log-rank statistics observed at interim analyses (positive when the experimental group has fewer events than expected).
    events : float or sequence of floats
        Events observed at those analyses, one number or one for each statistic; below `events_final`.
    events_final : float
        Events at the final analysis of the reference test.
    alpha : float
        Type I error of the reference test, in (0, 1); the total over both tails when ``sides=2``.
    sides : {2, 1}
        Sides of the reference test.
    ratio : float
        Experimental subjects per control subject.
    hr : float, optional
        Hazard ratio of the alternative (experimental over control): adds the conditional power at it. Without effect with ``type="predictive"``.
    type : {"conditional", "predictive"}
        Which power.

    Returns
    -------
    Table
        One row for each analysis: ``events``, ``information``, ``z``, ``hr_estimate`` and ``power_null``, ``power_alternative`` (with `hr`), ``power_estimate``, or ``power`` for the
        predictive power. ``attrs``: ``information_final``, ``events_final``, ``critical_value``, ``sides``, ``type``. :func:`monitor_plot` draws it.

    Raises
    ------
    InvalidInputError
        For an argument outside its domain, and for events that are not below `events_final`.

    Notes
    -----
    Given Z_k = z, the final statistic is normal with mean z sqrt(I_k / I_K) + theta (I_K - I_k) / sqrt(I_K) and variance 1 - I_k / I_K (Jennison and Turnbull 2025, eq. 11.2),
    theta = -log(hr). The conditional power is evaluated at the hazard ratio 1, at `hr` and at the current estimate; the predictive power averages it over the posterior of theta under a
    flat prior (eq. 11.6-11.12).

    Interpreting the result. A power near 1 without an effect supports stopping for efficacy; a power near 0 at the planned effect supports stopping for futility.

    Assumptions: proportional hazards (:func:`ph_test`), and one fixed-sample test at `events_final`.

    References
    ----------
    Jennison C, Turnbull BW (2025) Group Sequential and Adaptive Methods for Clinical Trials, 2nd ed., sec. 11.2-11.3. Chapman and Hall/CRC.

    All references: ``sx_references("cond_power")``.

    See Also
    --------
    curtail_bounds, gs_monitor, monitor_plot

    Examples
    --------
    >>> import survx
    >>> p = survx.cond_power(z=-1.15, events=131, events_final=263, sides=1, hr=0.7)
    >>> round(float(p["power_alternative"][0]), 3)
    0.078
    """
    z = _statistics(z)
    s, theta = _reference(events, events_final, alpha, sides, ratio, len(z)), _effect(hr)
    info = _gs.info_events(s["events"], s["q"], True)
    out = {"events": s["events"], "information": info, "z": z, "hr_estimate": _gs.scales(info, z)[1]}

    def power(**kw):
        return _gs.condpower(info, z, s["info_final"], s["crit"], s["sides"], **kw)
    if type == "predictive":
        out["power"] = power(predictive=True)
    else:
        out["power_null"] = power()
        if theta is not None:
            out["power_alternative"] = power(theta=np.full(len(z), theta))
        out["power_estimate"] = power(theta=_ew.ew(_ew.DIV, z, _ew.ew(_ew.SQRT, info)))
    given = dict(events=events, events_final=events_final, alpha=alpha, sides=sides, ratio=ratio, hr=hr, type=type)
    return Table(out, _attributes(s, type), Record("cond_power", given))


@public(type=("conditional", "predictive"))
def curtail_bounds(events, events_final, alpha=0.05, sides=2, ratio=1, hr=None, type="conditional", gamma=0.8):
    """Stopping boundaries of stochastic curtailment for a log-rank test.

    The values of the interim statistic at which the conditional (or predictive) power of a fixed-sample reference test reaches a chosen level.

    Use it when stopping rules are wanted that hold for any timing of the interim analyses, with a bound on the error rates.

    Use something else when the trial has a group-sequential design (:func:`gs_design`), or when the power at an observed statistic is asked (:func:`cond_power`).

    Parameters
    ----------
    events : float or sequence of floats
        Events at the interim analyses; below `events_final`.
    events_final : float
        Events at the final analysis of the reference test.
    alpha : float
        Type I error of the reference test, in (0, 1); the total over both tails when ``sides=2``.
    sides : {2, 1}
        Sides of the reference test.
    ratio : float
        Experimental subjects per control subject.
    hr : float, optional
        Hazard ratio of the alternative: needed for the boundary that stops to accept the null hypothesis (one-sided conditional power); without effect otherwise.
    type : {"conditional", "predictive"}
        Which power the rule uses.
    gamma : float
        Level of the rule, between 0.5 and 1; 0.8 or 0.9 are recommended by Jennison and Turnbull (2025).

    Returns
    -------
    Table
        One row for each analysis: ``events``, ``information``, ``z_reject``, ``hr_reject`` and, for one-sided tests where it applies, ``z_accept``, ``hr_accept``. ``attrs`` as in
        :func:`cond_power`. :func:`monitor_plot` draws it.

    Raises
    ------
    InvalidInputError
        For an argument outside its domain, and for events that are not below `events_final`.

    Notes
    -----
    The rule of Lan, Simon and Halperin (1982) stops and rejects when the conditional power at the hazard ratio 1 is at least `gamma` (Jennison and Turnbull 2025, eq. 11.4) and,
    one-sided, stops and accepts when the power at `hr` is at most ``1 - gamma`` (eq. 11.5); eq. 11.10-11.12 are the same rules with the predictive power. The type I error with
    conditional power is at most ``alpha / gamma`` whatever the timing; no such bound holds for predictive power.

    Interpreting the result. Stop when the statistic at that number of events is beyond the boundary.

    Assumptions: as :func:`cond_power`.

    References
    ----------
    Lan KKG, Simon R, Halperin M (1982) Stochastically curtailed tests in long-term clinical trials. Sequential Analysis 1:207-219.

    All references: ``sx_references("curtail_bounds")``.

    See Also
    --------
    cond_power, gs_design, monitor_plot

    Examples
    --------
    >>> import survx
    >>> b = survx.curtail_bounds(events=[66, 131, 197], events_final=263, sides=1, hr=0.7)
    >>> b["z_reject"].round(2).tolist()
    [4.74, 3.18, 2.39]
    """
    s = _reference(events, events_final, alpha, sides, ratio)
    gamma, theta, predictive = _between(gamma, 0.5, 1, "gamma must be one number between 0.5 and 1 (exclusive)"), _effect(hr), type == "predictive"
    info = _gs.info_events(s["events"], s["q"], True)

    def bound(accept, effect):
        z = _gs.curtail(info, s["info_final"], s["crit"], s["sides"], predictive, accept, effect, gamma)
        return z, _gs.scales(info, z)[1]
    out = {"events": s["events"], "information": info}
    out["z_reject"], out["hr_reject"] = bound(False, 0.0)
    if s["sides"] == 1 and (predictive or theta is not None):
        out["z_accept"], out["hr_accept"] = bound(True, 0.0 if predictive else theta)
    given = dict(events=events, events_final=events_final, alpha=alpha, sides=sides, ratio=ratio, hr=hr, type=type, gamma=gamma)
    return Table(out, _attributes(s, type), Record("curtail_bounds", given))


def _close(events, planned):
    """Are the observed events the planned ones?"""
    apart = _ew.ew(_ew.ABSDIFF, events, planned)
    return not (_ew.ew(_ew.GT, apart, _ew.ew(_ew.MUL, planned, 1e-8)) > 0).any()


def _observed_bounds(design, events):
    """The boundaries of a spending design at the observed information: the spending functions at the observed fraction of the planned maximum information (Lan and DeMets 1983;
    Jennison and Turnbull 2025, sec. 8.2.2-8.2.3); the later analyses keep their planned information."""
    s, info, t = design.settings, design.info, len(events)
    K = len(info)
    if s["boundary"] != "spending":
        raise InvalidInputError(OBSERVED)
    info = np.concatenate([_gs.info_events(events, s["q"], True), info[t:]])
    if not increasing(info.tolist()):
        raise InvalidInputError("events must be increasing and below the planned events of the later analyses")
    frac = _ew.ew(_ew.DIV, info, design.info[-1])
    frac[-1] = 1                                                                                # the last analysis spends all that remains
    if K > 1 and frac[-2] >= 1:
        raise InvalidInputError("events must be below the planned events of the final analysis")
    cum_alpha = _gs.spend(FAMILIES[s["spending"]], s["spending_par"], s["tail"], frac)
    if s["futility"] == "none":
        return _gs.bounds_spend(info, cum_alpha, s["sides"] == 2, s["grid"]), info
    cum_beta = _gs.spend(FAMILIES[s["futility_spending"]], s["futility_par"], _ew.ew(_ew.COMPLEMENT, s["power"]), frac)
    b = _gs.bounds_beta(info, drift(s), cum_alpha, cum_beta, MODES[s["futility"]], s["grid"])
    if b["kend"] < K:
        raise InvalidInputError("the futility rule ends the test before the last analysis at the observed information")
    return b, info


@public()
def gs_monitor(design, z, events=None, level=0.95):
    """Result of a group-sequential trial on stopping.

    The decision of a design at the last analysis made and, once the trial has stopped, the p-value, the confidence interval of the hazard ratio and the median unbiased estimate that
    account for the interim analyses (stage-wise ordering).

    Use it when a trial planned with :func:`gs_design` has stopped or reached its final analysis: the usual p-value and interval ignore the repeated looks and are biased.

    Use something else when an interval is wanted at every analysis (:func:`gs_rci`), when only the chance of a significant final result is asked (:func:`cond_power`), or for a
    fixed-sample trial (:func:`logrank_test`).

    Parameters
    ----------
    design : SurvXGSDesign
        The design, one-sided or two-sided, without an inner wedge.
    z : float or sequence of floats
        The statistics observed at analyses 1, 2, ... (positive when the experimental group does better), one for each analysis.
    events : sequence of floats, optional
        Events observed at those analyses, increasing and below the planned events of the next one. Default: the planned events. Others need a design with a spending function, whose
        boundaries are computed again at the observed events.
    level : float
        Confidence level, in (0, 1).

    Returns
    -------
    Table
        One row: ``analysis``, ``decision`` ("continue", "reject (efficacy)", "stop (futility)", "final: rejected" or "final: not rejected"), ``z``, ``information``, ``p_upper``,
        ``p_lower``, ``p_two_sided``, ``hr_mle``, ``hr_median_unbiased``, ``hr_lower``, ``hr_upper``; the inference is NaN while the decision is "continue".

    Raises
    ------
    InvalidInputError
        For a statistic before the last that lies outside its boundaries, observed events with a fixed boundary family, or a design with an inner wedge.

    Notes
    -----
    Outcomes are ordered stage-wise: an earlier crossing of the upper boundary is above every later outcome (Jennison and Turnbull 2025, sec. 9.4). The p-value is the probability of an
    outcome at or beyond the observed one under the null hypothesis, the interval the values of theta for which the outcome is in neither tail (eq. 9.10-9.14), and the median
    unbiased estimate the value with probability 0.5 (sec. 9.6). With a non-inferiority margin the hazard ratios are margin times exp(-theta). Observed events use the spending function
    at the observed information (Lan and DeMets 1983; sec. 8.2).

    Interpreting the result. The p-value is below the level of the design exactly when the design rejects. The interval is not symmetric about the maximum likelihood estimate; the
    median unbiased estimate is nearer to no effect after an early stop.

    Assumptions: proportional hazards (:func:`ph_test`), and a stopping rule that depends on the statistics only.

    References
    ----------
    Jennison C, Turnbull BW (2025) Group Sequential and Adaptive Methods for Clinical Trials, 2nd ed., ch. 9. Chapman and Hall/CRC.

    All references: ``sx_references("gs_monitor")``.

    See Also
    --------
    gs_design, gs_rci, gs_derived

    Examples
    --------
    >>> import survx
    >>> d = survx.gs_design(hr=0.7, k=3)
    >>> str(survx.gs_monitor(d, z=[1.1, 3.0])["decision"][0])
    'reject (efficacy)'
    """
    check_design(design)
    z = _statistics(z, "z must be finite numbers, one per analysis up to the last one observed")
    K, t, s = len(design.info), len(z), design.settings
    if t > K:
        raise InvalidInputError(f"z has more values ({t}) than the design has analyses ({K})")
    level = _between(level, 0, 1, "level must be one number in (0, 1)")
    if design.bounds["inner"] is not None:
        raise InvalidInputError("the design has an inner wedge: the stage-wise ordering needs interval continuation regions (not offered)")
    b, info = design.bounds, design.info
    if events is not None:
        events = np.array(positive(events, "events"))
        if len(events) != t:
            raise InvalidInputError("events must have one value per statistic in z")
        if not _close(events, design.table["events"][:t]):
            b, info = _observed_bounds(design, events)
    lower, upper = np.where(np.isfinite(b["lower"]), b["lower"], -INF), np.where(np.isfinite(b["upper"]), b["upper"], INF)
    if ((z[:-1] <= lower[:t - 1]) | (z[:-1] >= upper[:t - 1])).any():
        raise InvalidInputError("a statistic before the last lies outside its continuation region: the trial should have stopped at that analysis")
    last, above, below = float(z[-1]), z[-1] >= upper[t - 1], z[-1] <= lower[t - 1]
    if t == K:
        decision = "final: rejected" if above or below and s["sides"] == 2 else "final: not rejected"
        if s["sides"] == 1 and math.isfinite(lower[-1]) and lower[-1] < upper[-1]:
            raise InvalidInputError("the last boundary of the design is not a single value")
    else:
        decision = "reject (efficacy)" if above else "stop (futility)" if below else "continue"
    out = {"analysis": t, "decision": decision, "z": last, "information": float(info[t - 1]),
           **dict.fromkeys(("p_upper", "p_lower", "p_two_sided", "hr_mle", "hr_median_unbiased", "hr_lower", "hr_upper"), NAN)}
    if decision != "continue":
        o = _gs.stagewise(info[:t], lower[:t], upper[:t], last, level, s["grid"])
        shift = _ew.ew(_ew.LOG, s["margin"]) if s["margin"] > 1 else 0.0                      # theta = log(margin) - log(hr) (Jennison and Turnbull 2025, sec. 7.2)
        out.update(p_upper=o["p_upper"], p_lower=o["p_lower"], p_two_sided=o["p_two"], **{
            k: _ew.ew(_ew.EXP, _ew.ew(_ew.SUB, shift, o[v])) for k, v in (("hr_mle", "mle"), ("hr_median_unbiased", "mue"), ("hr_lower", "ci_hi"), ("hr_upper", "ci_lo"))})
    return Table({k: np.array([v], dtype=object if k == "decision" else None) for k, v in out.items()}, {"level": level, "ordering": "stage-wise"},
                 Record("gs_monitor", dict(z=z, events=events, level=level)))


def _intervals(design, z, events, level):
    """The columns of gs_rci()."""
    check_design(design)
    s = design.settings
    if s["sides"] != 2 or s["futility"] != "none" or is_equivalence(s):
        raise InvalidInputError("needs a two-sided design without futility, inner wedge or equivalence test (the parent test of the intervals)")
    z = _statistics(z, "z must be finite numbers, one per analysis")
    K, t, spending, planned = len(design.info), len(z), s["boundary"] == "spending", design.table["events"]
    if t > K and not spending:
        raise InvalidInputError("z has more values than the design has analyses")
    level = _between(_ew.ew(_ew.COMPLEMENT, s["alpha"]) if level is None else level, 0.5, 1, "level must be one number between 0.5 and 1")
    if events is None:
        if t > K:
            raise InvalidInputError(f"z has more values ({t}) than the design has analyses ({K}): give events")
        events = planned[:t]
    else:
        events = np.array(positive(events, "events"))
        if len(events) != t:
            raise InvalidInputError("events must have one value per statistic in z")
        if not spending and not _close(events, planned[:t]):
            raise InvalidInputError(OBSERVED)
        if not increasing(events.tolist()):
            raise InvalidInputError("events must be increasing")
    info, alpha = _gs.info_events(events, s["q"], True), _ew.ew(_ew.COMPLEMENT, level)
    frac = _ew.ew(_ew.DIV, info, design.info[-1])
    if spending:
        rows = [_gs.rci(info[:k], k, _gs.SPENDING, FAMILIES[s["spending"]], s["spending_par"], frac[:k], np.ones(k), [True] * k, alpha, float(z[k - 1]), s["grid"]) for k in range(1, t + 1)]
    else:
        shape, free = boundary_shape(s["boundary"], s["boundary_par"], s["frac"])
        rows = [_gs.rci(design.info, k, _gs.CONSTANT, 0, 0.0, s["frac"], shape, free, alpha, float(z[k - 1]), s["grid"]) for k in range(1, t + 1)]
    crit, p = (np.array(v) for v in zip(*rows))
    se = _ew.ew(_ew.DIV, 1, _ew.ew(_ew.SQRT, info))
    theta, half = _ew.ew(_ew.MUL, z, se), _ew.ew(_ew.MUL, crit, se)
    return {"analysis": np.arange(1, t + 1), "events": events, "information": info, "z": z, "critical_value": crit, "hr_mle": _ew.ew(_ew.EXP_NEG, theta),
            "hr_lower": _ew.ew(_ew.EXP_NEG, _ew.ew(_ew.ADD, theta, half)), "hr_upper": _ew.ew(_ew.EXP_NEG, _ew.ew(_ew.SUB, theta, half)), "p_repeated": p}, level


@public()
def gs_rci(design, z, events=None, level=None):
    """Repeated confidence intervals and p-values at the analyses of a group-sequential trial.

    A sequence of intervals that contain the true hazard ratio at all analyses together with the chosen probability, whatever the rule by which the trial is stopped.

    Use it when a monitoring committee wants an interval and a p-value at every analysis that are protected against the repeated looks, also when the boundaries are guidelines only.

    Use something else when the trial has stopped by its rule and the result is reported once (:func:`gs_monitor`, whose interval is narrower), or when only one analysis is made.

    Parameters
    ----------
    design : SurvXGSDesign
        A two-sided design without futility rule, inner wedge or equivalence test: it gives the parent test of the intervals.
    z : float or sequence of floats
        The statistics observed at analyses 1, 2, ... (positive when the experimental group does better), one for each analysis.
    events : sequence of floats, optional
        Events observed at those analyses, increasing. Default: the planned events. Others need a design with a spending function.
    level : float, optional
        Simultaneous coverage, between 0.5 and 1. Default: 1 minus the type I error of the design.

    Returns
    -------
    Table
        One row for each analysis: ``analysis``, ``events``, ``information``, ``z``, ``critical_value``, ``hr_mle``, ``hr_lower``, ``hr_upper``, ``p_repeated`` (between 1e-12 and 0.99).
        ``attrs``: ``level``, ``alpha_design``. :func:`monitor_plot` draws it.

    Raises
    ------
    InvalidInputError
        For a design that has no such parent test, and for observed events with a fixed boundary family.

    Notes
    -----
    The interval at analysis k is the estimate of theta = -log(HR) plus or minus c_k / sqrt(I_k), with the critical values c_k of the two-sided group-sequential test of type I error
    ``1 - level`` (Jennison and Turnbull 2025, eq. 10.3-10.6). The repeated p-value is the level at which one limit equals no effect (sec. 10.4).

    Interpreting the result. All intervals are valid together. They are wide at early analyses and nearly as wide as the usual one at the last. A repeated p-value is not the
    stage-wise p-value of :func:`gs_monitor`.

    Assumptions: proportional hazards (:func:`ph_test`).

    References
    ----------
    Jennison C, Turnbull BW (1989) Interim analyses: the repeated confidence interval approach. Journal of the Royal Statistical Society B 51:305-361.

    All references: ``sx_references("gs_rci")``.

    See Also
    --------
    gs_design, gs_monitor, gs_derived, monitor_plot

    Examples
    --------
    >>> import survx
    >>> r = survx.gs_rci(survx.gs_design(hr=0.7, k=3), z=[1.2, 2.0, 2.4])
    >>> r["hr_upper"].round(2).tolist()
    [1.61, 1.07, 0.96]
    """
    out, used = _intervals(design, z, events, level)
    return Table(out, {"level": used, "alpha_design": design.settings["alpha"]}, Record("gs_rci", dict(z=z, events=events, level=used)))


@public(type=("one_sided", "two_sided", "equivalence"))
def gs_derived(design, z, events=None, type="one_sided", hr=None, alpha=None, beta=None, margin=None, procedure=2):
    """Group-sequential tests derived from repeated confidence intervals.

    Decision rules built from the intervals of :func:`gs_rci`: a one-sided test with early acceptance, a two-sided test with early acceptance, and a test of equivalence. The intervals
    stay valid whatever decision is taken.

    Use it when a formal rule to stop or continue is wanted from the intervals that a monitoring committee sees, with a rule for lack of effect or for equivalence.

    Use something else when the boundaries of the planned test are enough, or an exact p-value is wanted (:func:`gs_monitor`).

    Parameters
    ----------
    design : SurvXGSDesign
        A two-sided design without futility rule; it fixes the parent test of the intervals.
    z : float or sequence of floats
        The statistics observed at analyses 1, 2, ... (positive when the experimental group does better), one for each analysis.
    events : sequence of floats, optional
        Observed events, as in :func:`gs_rci`.
    type : {"one_sided", "two_sided", "equivalence"}
        The derived test.
    hr : float, optional
        Hazard ratio of the alternative, in (0, 1); needed for "one_sided" and "two_sided", refused for "equivalence".
    alpha : float, optional
        One-sided type I error, in (0, 0.5); needed for "one_sided" and "equivalence", refused for "two_sided", whose level is that of the design.
    beta : float, optional
        Type II error ("one_sided", "two_sided" with ``procedure=2``) or the error of the second sequence ("equivalence"), in (0, 0.5); refused for "two_sided" with ``procedure=1``.
    margin : float, optional
        Equivalence margin on the hazard ratio, above 1; needed for "equivalence", refused otherwise.
    procedure : {2, 1}
        Which rule of "two_sided" and "equivalence"; without effect for "one_sided".

    Returns
    -------
    Table
        One row for each analysis: ``analysis``, ``events``, ``z``, ``hr_mle``, the intervals of the two levels ``hr_lower_1``, ``hr_upper_1``, ``hr_lower_2``, ``hr_upper_2`` and
        ``decision``. ``attrs``: ``type``, ``stopped_at``, ``levels``, ``procedure``, ``hr_reference``, ``information_needed`` (information and events at which the half-widths of the final
        intervals add up to the distance to the alternative; None for the rules with one level) and ``decision``. :func:`monitor_plot` draws it.

    Raises
    ------
    InvalidInputError
        For an argument that is missing, or has no meaning with `type`.

    Notes
    -----
    "one_sided": intervals of levels 1 - 2 alpha and 1 - 2 beta; stops when the first excludes the hazard ratio 1 (reject) or the second excludes `hr` (accept; Jennison and Turnbull
    2025, sec. 10.3.2-10.3.3). "two_sided", procedure 1: one interval of the level of the design; rejects when it lies beyond `hr` or ``1/hr``, accepts when it lies between them;
    procedure 2: rejects when it excludes 1, accepts when the interval of level 1 - 2 beta lies between them (sec. 10.3.1). "equivalence": declared when the interval of level
    1 - 2 alpha lies within the margins; rejected when it lies outside (procedure 1) or when the interval of level 1 - beta excludes 1 (procedure 2; sec. 10.3.4). The last planned
    analysis always decides.

    Interpreting the result. The first row whose decision is not "continue" is where the rule stops; later rows are for information. The error rates are at most the stated ones.

    Assumptions: as :func:`gs_rci`; the maximum information must be large enough for the final intervals to decide.

    References
    ----------
    Jennison C, Turnbull BW (2025) Group Sequential and Adaptive Methods for Clinical Trials, 2nd ed., sec. 10.3. Chapman and Hall/CRC.

    All references: ``sx_references("gs_derived")``.

    See Also
    --------
    gs_rci, gs_monitor, monitor_plot

    Examples
    --------
    >>> import survx
    >>> d = survx.gs_design(hr=0.7, k=3)
    >>> survx.gs_derived(d, z=[1.0, 3.5], type="two_sided", hr=0.7, procedure=2, beta=0.1).attrs["decision"]
    'reject H0'
    """
    check_design(design)

    def risk(x, name):
        if x is None:
            raise InvalidInputError(f"{name} is needed")
        return _between(x, 0, 0.5, f"{name} must be one number in (0, 0.5)")

    def unused(x, name, why):
        if x is not None:
            raise InvalidInputError(f"{name} has no meaning with {why}")
    if type != "two_sided":
        alpha = risk(alpha, "alpha")
    if _numbers(procedure) not in ([1.0], [2.0]):
        raise InvalidInputError("procedure must be 1 or 2")
    procedure = int(procedure)
    if type == "equivalence":
        unused(hr, "hr", 'type = "equivalence": the margin is given in margin')
    else:
        unused(margin, "margin", f'type = "{type}": the hazard ratio is given in hr')
    if type == "two_sided":
        unused(alpha, "alpha", 'type = "two_sided": the level is that of design')
        if procedure == 1:
            unused(beta, "beta", 'type = "two_sided" and procedure = 1: the rule uses the intervals of the level of design only')
    if type != "two_sided" or procedure == 2:
        beta = risk(beta, "beta")
    if type == "equivalence":
        high = _between(margin, 1, INF, "margin must be greater than 1")
        low = _ew.ew(_ew.DIV, 1, high)
    else:
        low = _between(hr, 0, 1, "hr must be in (0, 1)")
        high = _ew.ew(_ew.DIV, 1, low)

    def twice(a):
        return _ew.ew(_ew.COMPLEMENT, _ew.ew(_ew.MUL, a, 2))

    def below(x, v):
        return _ew.ew(_ew.LT, x, v) > 0

    def above(x, v):
        return _ew.ew(_ew.GT, x, v) > 0

    def needed(first, second, delta):
        """Eq. 10.16 of Jennison and Turnbull (2025) in information form: (c_K(level 1) + c_K(level 2)) / sqrt(I_K) = delta."""
        c = [float(_intervals(design, np.zeros(len(design.info)), None, v)[0]["critical_value"][-1]) for v in (first, second)]
        i = _ew.ew(_ew.POW, _ew.ew(_ew.DIV, _ew.ew(_ew.ADD, *c), delta), 2)
        return {"information": i, "events": _gs.info_events(i, design.settings["q"], False)}
    if type == "two_sided":
        levels = _ew.ew(_ew.COMPLEMENT, design.settings["alpha"]), twice(beta) if procedure == 2 else NAN
    else:
        levels = twice(alpha), (_ew.ew(_ew.COMPLEMENT, beta) if procedure == 2 else NAN) if type == "equivalence" else twice(beta)
    a, _ = _intervals(design, z, events, levels[0])
    b = _intervals(design, z, events, levels[1])[0] if not math.isnan(levels[1]) else a
    need = None if math.isnan(levels[1]) else needed(*levels, _ew.ew(_ew.LOG, high) if type == "equivalence" else _ew.ew(_ew.NEGLOG, low))
    outside = below(a["hr_upper"], low) | above(a["hr_lower"], high)
    if type == "one_sided":
        reject, accept = below(a["hr_upper"], 1), above(b["hr_lower"], low)
    elif type == "two_sided":
        reject = outside if procedure == 1 else above(a["hr_lower"], 1) | below(a["hr_upper"], 1)
        accept = above(b["hr_lower"], low) & below(b["hr_upper"], high)
    else:
        accept = above(a["hr_lower"], low) & below(a["hr_upper"], high)
        reject = outside if procedure == 1 else above(b["hr_lower"], 1) | below(b["hr_upper"], 1)
    t, K, stopped, decision = len(a["z"]), len(design.info), None, []
    for k in range(t):
        if stopped is not None:
            decision.append("(after stop)")
            continue
        if type == "equivalence":
            now = "declare equivalence" if accept[k] else "reject equivalence" if reject[k] or k + 1 == K else "continue"
        else:
            now = "reject H0" if reject[k] else "accept H0" if accept[k] or k + 1 == K else "continue"
        decision.append(now)
        if now != "continue":
            stopped = k + 1
    out = {"analysis": a["analysis"], "events": a["events"], "z": a["z"], "hr_mle": a["hr_mle"], "hr_lower_1": a["hr_lower"], "hr_upper_1": a["hr_upper"], "hr_lower_2": b["hr_lower"],
           "hr_upper_2": b["hr_upper"], "decision": np.array(decision, dtype=object)}
    attrs = {"type": type, "stopped_at": stopped, "levels": levels, "procedure": procedure,
             "hr_reference": {"one_sided": (1.0, low), "two_sided": (low, 1.0, high), "equivalence": (low, high)}[type], "information_needed": need,
             "decision": "continue" if stopped is None else decision[stopped - 1]}
    return Table(out, attrs, Record("gs_derived", dict(z=z, events=events, type=type, hr=hr, alpha=alpha, beta=beta, margin=margin, procedure=procedure)))


# ---------------------------------------------------------------------------------------------- the figures
def _kind(x):
    if isinstance(x, Table):
        has = lambda *k: all(c in x for c in k)
        if has("hr_lower", "hr_upper", "hr_mle", "critical_value") and "level" in x.attrs:
            return "rci"
        if has("decision", "hr_lower_1", "hr_upper_1", "hr_lower_2", "hr_upper_2") and "hr_reference" in x.attrs:
            return "derived"
        if has("events", "information", "z", "hr_estimate") and (has("power_null") or has("power")):
            return "cond"
        if has("z_reject", "events") and "events_final" in x.attrs:
            return "curtail"
    raise InvalidInputError(SOURCES)


def percent(level):
    return fmt.format_real([_ew.ew(_ew.MUL, level, 100)], trim=True)[0] + "%"


def draw_intervals(d, ax, i, x, lower, upper):
    """Confidence intervals of series i as lines with end marks. They are drawn as one line, so that the legend shows them."""
    if d.on("interval"):
        gap = np.full(len(x), NAN)
        a, = ax.plot(np.column_stack([x, x, gap]).reshape(-1), np.column_stack([lower, upper, gap]).reshape(-1), color=d.col[i], linestyle=d.lty[i], linewidth=d.lwd[i], marker="_",
                     markersize=7, solid_capstyle="butt", zorder=2)
        return d._keep(d.lines, i, a)


def ratio_axis(d, ax, *values):
    """A logarithmic axis of hazard ratios around the finite values."""
    if d.scale["y"] is None:
        v = np.concatenate([np.atleast_1d(k) for k in values])
        v = v[np.isfinite(v) & (v > 0)]
        axis_of_ratios(ax, float(v.min()), float(v.max()), "y")


def _spread_out(ax, x):
    low, high = float(x.min()), float(x.max())
    room = 0.08 * (high - low) if high > low else 0.1 * high
    ax.set_xlim(low - room, high + room)
    return high - low + 2 * room


@figure(omit=("alpha",))
def monitor_plot(x, d, grid=False):
    """Figure of the analysis of a running group-sequential trial.

    Draws the result of :func:`gs_rci`, :func:`gs_derived`, :func:`cond_power` or :func:`curtail_bounds` against the number of events.

    Use it when the repeated intervals, the power of the final test or the curtailment boundaries are to be shown to a monitoring committee.

    Use something else for the boundaries of the design itself (its ``plot()``) or for the survival curves (:func:`cif_plot`).

    Parameters
    ----------
    x : Table
        The result of one of the four functions.
    interval : bool
        The confidence intervals of the first two figures; without effect in the others.
    reference : bool
        The lines at the hazard ratios (or the statistic) of comparison.
    shade : bool
        Without effect: the figure has no shaded range.
    grid : bool
        Light grid lines.
    title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, ax, figsize, style
        As for the figure of :func:`km`.

    Returns
    -------
    FigureResult
        With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.

    Notes
    -----
    Interpreting the result. A repeated interval that excludes 1 means that the parent test would have stopped at that analysis. For derived tests the dashed lines are the hazard ratios
    that the rule compares with, and the second interval is drawn beside the first. Conditional power near 1 without an effect supports stopping for efficacy, near 0 at the planned
    effect stopping for futility. A statistic beyond a curtailment boundary means that the final result is nearly decided.

    References
    ----------
    Jennison C, Turnbull BW (2025) Group Sequential and Adaptive Methods for Clinical Trials, 2nd ed., ch. 10 and 11. Chapman and Hall/CRC.

    All references: ``sx_references("monitor_plot")``.

    See Also
    --------
    gs_rci, gs_derived, cond_power, curtail_bounds

    Examples
    --------
    >>> import survx
    >>> r = survx.gs_rci(survx.gs_design(hr=0.7, k=3), z=[0.8, 1.9, 2.4])
    >>> f = survx.monitor_plot(r)  # doctest: +SKIP
    """
    kind, events = _kind(x), x["events"]
    if kind == "rci":
        pct = percent(x.attrs["level"])
        d.series(["Estimate", f"{pct} repeated interval"], col=["#D55E00", "#0072B2"], lty=["none", "-"])
        ax = panel(d, grid)
        d.reference_line(ax, y=1, label="No effect (hazard ratio 1)")
        d.marker[0] = d.marker[0] or "o"
        d.line(ax, 0, events, x["hr_mle"], zorder=3)
        draw_intervals(d, ax, 1, events, x["hr_lower"], x["hr_upper"])
        ratio_axis(d, ax, [1], x["hr_mle"], *((x["hr_lower"], x["hr_upper"]) if d.on("interval") else ()))
        _spread_out(ax, events)
        d.texts(title="Repeated confidence intervals", xlab="Events at the analysis", ylab="Hazard ratio (log scale)",
                subtitle=f"{pct} repeated confidence intervals for the hazard ratio, valid at all analyses together (group-sequential parent test); below 1 favours the experimental group")
    elif kind == "derived":
        a = x.attrs
        two = not math.isnan(a["levels"][1]) and any((_ew.ew(_ew.ABSDIFF, x[f"{k}_1"], x[f"{k}_2"]) > 1e-12).any() for k in ("hr_lower", "hr_upper"))
        names = [f"{percent(v)} interval" for v in a["levels"][:1 + int(two)]]
        if two and names[0] == names[1]:
            names = [f"First {names[0]}", f"Second {names[1]}"]
        d.series(["Estimate", *names], col=["#D55E00", "#0072B2", "#009E73"][:2 + int(two)], lty=["none", "-", (0, (5, 2))][:2 + int(two)])
        ax = panel(d, grid)
        for k, v in enumerate(a["hr_reference"]):
            d.reference_line(ax, y=v, label=None if k else "Hazard ratios of the rule")
        d.marker[0] = d.marker[0] or "o"
        off = 0.012 * _spread_out(ax, events) if two else 0.0
        d.line(ax, 0, events, x["hr_mle"], zorder=3)
        draw_intervals(d, ax, 1, events - off, x["hr_lower_1"], x["hr_upper_1"])
        if two:
            draw_intervals(d, ax, 2, events + off, x["hr_lower_2"], x["hr_upper_2"])
        ratio_axis(d, ax, a["hr_reference"], x["hr_mle"], *((x[k] for k in ("hr_lower_1", "hr_upper_1", "hr_lower_2", "hr_upper_2")) if d.on("interval") else ()))
        d.texts(title={"one_sided": "One-sided derived test", "two_sided": "Two-sided derived test", "equivalence": "Equivalence derived test"}[a["type"]], xlab="Events at the analysis",
                ylab="Hazard ratio (log scale)", caption="Dashed lines: the hazard ratios that the rule compares with." if d.on("reference") else "",
                subtitle=f"{' and '.join(percent(v) for v in a['levels'][:1 + int(two)])} repeated interval{'s' if two else ''} for the hazard ratio. "
                + ("No decision yet." if a["decision"] == "continue" else f"Decision: {a['decision']} at analysis {a['stopped_at']}."))
    elif kind == "cond":
        labels = {"power_null": "If there is no effect (hazard ratio 1)", "power_alternative": "If the planned effect holds", "power_estimate": "If the current trend continues",
                  "power": "Predictive power (flat prior)"}
        have = [k for k in labels if k in x]
        d.series([labels[k] for k in have])
        ax, order = panel(d, grid), np.argsort(events, kind="stable")
        for i, k in enumerate(have):
            d.marker[i] = d.marker[i] or "so^D"[i]
            d.line(ax, i, events[order], x[k][order])
        ax.set_ylim(-0.02, 1.02)
        _spread_out(ax, events)
        d.texts(title="Predictive power at the interim analysis" if have == ["power"] else "Conditional power at the interim analysis", xlab="Events at the interim analysis",
                ylab="Probability that the final test rejects",
                subtitle="Chance, given the data so far, that the planned final test is significant, " + ("averaged over the effects that the data support" if have == ["power"] else
                                                                                                     "under each assumption about the true effect"))
    else:
        a, futility = x.attrs, "z_accept" in x
        d.series(["Stop for efficacy: reject if above", "Stop for futility: accept if below"][:1 + int(futility)])
        ax, order = panel(d, grid), np.argsort(events, kind="stable")
        d.reference_line(ax, y=0, label="Z = 0 (no difference)")
        for i, k in enumerate(("z_reject", "z_accept")[:1 + int(futility)]):
            d.marker[i] = d.marker[i] or "so"[i]
            d.line(ax, i, events[order], x[k][order])
        _spread_out(ax, events)
        d.texts(title="Stochastic curtailment boundaries", xlab="Events at the interim analysis", ylab="Interim log-rank Z",
                subtitle=f"{'Predictive' if a['type'] == 'predictive' else 'Conditional'}-power curtailment of the fixed-sample test at {fmt.format_real([a['events_final']], 4)[0]} events at the "
                f"end ({a['sides']}-sided); positive Z favours the experimental group")
    return Table({k: x[k] for k in x.names})
