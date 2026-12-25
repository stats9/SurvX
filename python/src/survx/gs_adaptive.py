"""Adaptive designs: adaptive_design(), cond_error(), adaptive_crp(), adaptive_analysis(), cp_futility(), adaptive_inference(), adaptive_logrank() and adaptive_plot()
(r/R/gs_adaptive.R, r/R/gs_adaptive_plot.R)."""
import math

import numpy as np

from . import _core, _ew, _gs, _render
from . import _format as fmt
from ._args import Unset, _numbers, public
from ._design import increasing, positive, positive_one, share
from ._errors import InvalidInputError, warn
from ._plot._figure import figure
from ._result import Result
from ._settings import Record
from .gs_design import FAMILIES, SurvXGSDesign, _parameter, running, short
from .gs_monitor import _spread_out, draw_intervals, percent, ratio_axis
from .results import FitSummary, Table
from .roc import panel

TESTS = {"inverse_normal": 1, "fisher": 0, "circular": 2}
LABEL = {"inverse_normal": "weighted inverse normal combination test", "fisher": "Fisher's product combination test",
         "circular": "circular conditional error function (Proschan and Hunsberger)"}
MODES = {"user": 0, "equal_alpha": 1, "full_alpha": 2}
BOUNDARY, METHOD = Unset("obf"), Unset("equal_alpha")
NAN, INF = math.nan, math.inf


def _finite_one(x, name, message=None):
    v = _numbers(x)
    if v is None or len(v) != 1 or not math.isfinite(v[0]):
        raise InvalidInputError(message or f"{name} must be one finite number")
    return v[0]


def _in_unit(x, name):
    """One number in (0, 1)."""
    v = _numbers(x)
    if v is None or len(v) != 1 or not 0 < v[0] < 1:
        raise InvalidInputError(f"{name} must be one number in (0, 1)")
    return v[0]


def _several(v):
    """format(signif(v, 4)) of a vector: the same number of decimals for all."""
    return fmt.format_real(_ew.ew(_ew.SIGNIF, np.asarray(v, dtype=np.float64), 4))


def _second(w):
    """The weight of the second stage, sqrt(1 - w^2)."""
    return _ew.ew(_ew.SQRT, _ew.ew(_ew.COMPLEMENT, _ew.ew(_ew.MUL, w, w)))


# ---------------------------------------------------------------------------------------------- the design
def _checked_grid(grid):
    v = _numbers(grid)
    if v is None or len(v) != 1 or not v[0].is_integer() or not 6 <= v[0] <= 64:
        raise InvalidInputError("grid must be a whole number from 6 to 64")
    return int(v[0])


def _checked_alpha(alpha):
    alpha = _finite_one(alpha, "alpha")
    if not 0 < alpha < 0.5:
        raise InvalidInputError("alpha must be in (0, 0.5): a one-sided level")
    return alpha


def _design_k(k, test, alpha, futility, weights, grid, boundary, boundary_par, method, cum_alpha):
    """Designs with more than two stages (Wassmer and Brannath 2016, sec. 6.5, eq. 6.17-6.19)."""
    alpha = _checked_alpha(alpha)
    if test == "circular":
        raise InvalidInputError("the circular conditional error function exists only for two stages: use k = 2")
    grid = _checked_grid(grid)
    a0 = [1.0] if futility is None else _numbers(futility)
    if not a0 or not all(0 < v <= 1 for v in a0):
        raise InvalidInputError("futility must be numbers in (0, 1]")
    a0 = a0 * (k - 1) if len(a0) == 1 else a0
    if len(a0) != k - 1:
        raise InvalidInputError(f"futility must have one value or {k - 1} values (one per interim analysis)")
    if test == "fisher":
        if weights is not None:
            raise InvalidInputError("weights belongs to the inverse normal test; Fisher's product test has no weights")
        if boundary is not BOUNDARY or boundary_par is not None:
            raise InvalidInputError("boundary and boundary_par belong to the inverse normal test; Fisher's test takes method")
        if method == "user":
            v = _numbers(cum_alpha)
            if v is None or len(v) != k or not v[0] > 0 or not all(b >= a for a, b in zip(v, v[1:])) or v[-1] != alpha:
                raise InvalidInputError(f'with method = "user" cum_alpha must be {k} non-decreasing positive numbers, the last equal to alpha')
            cum_alpha = v
        elif cum_alpha is not None:
            raise InvalidInputError('cum_alpha is used only with method = "user"')
        crit, errors = _gs.fisher_levels(k, MODES[method], alpha, a0, cum_alpha)
        result = {"k": k, "crit": crit, "alpha_k": errors, "alpha0": np.array([*a0, 1.0]), "alpha1": float(crit[0]), "alpha2": NAN}
    else:
        if min(a0) < 1:
            raise InvalidInputError("stopping for futility is not built for the inverse normal test with more than two stages (use futility = None); Fisher's test accepts one retention level "
                                    "per interim analysis")
        if method is not METHOD or cum_alpha is not None:
            raise InvalidInputError("method and cum_alpha belong to Fisher's test; the inverse normal test takes boundary")
        w = [_ew.ew(_ew.SQRT, _ew.ew(_ew.DIV, 1, k))] * k if weights is None else _numbers(weights)
        if w is None or len(w) != k or not all(v > 0 for v in w):
            raise InvalidInputError(f"weights must be {k} positive numbers")
        weights = np.array(w)
        frac = running(_ew.ew(_ew.MUL, weights, weights))
        if not _ew.ew(_ew.ABSDIFF, float(frac[-1]), 1) <= 1e-10:
            raise InvalidInputError("weights must satisfy sum(weights^2) = 1 (the weights are fixed before the first interim analysis)")
        frac[-1] = 1.0                                                                          # also when the sum of the squares is so only up to rounding
        upper = _gs.bounds_spend(frac, _gs.spend(FAMILIES[boundary], _parameter(boundary, boundary_par, -4.0, "boundary_par"), alpha, frac), False, grid)["upper"]
        errors = _gs.probs(frac, np.full(k, -INF), upper, 0.0, None, grid)[0]
        result = {"k": k, "crit": upper, "alpha_k": errors, "alpha0": np.ones(k), "alpha1": float(_gs.scales([1.0], upper[0])[0][0]), "alpha2": NAN, "fraction": frac}
    settings = {"test": test, "alpha": alpha, "futility": np.array(a0), "alpha1": None, "equal_levels": False, "weight": 1.0 if test == "fisher" else float(weights[0]), "weights": weights,
                "mode": None, "grid": grid, "k": k, "method": str(method if test == "fisher" else boundary), "boundary": str(boundary), "boundary_par": boundary_par}
    return settings, result


def _design_two(test, alpha, futility, alpha1, equal_levels, weight, grid):
    """Two stages: the levels of Wassmer and Brannath (2016), eq. 6.1."""
    alpha = _checked_alpha(alpha)
    futility = _finite_one((0.5 if test == "circular" else 1.0) if futility is None else futility, "futility")
    if not 0 < futility <= 1:
        raise InvalidInputError("futility must be in (0, 1]")
    if test == "circular" and futility > 0.5:
        raise InvalidInputError("futility must be at most 0.5 for the circular conditional error function")
    if alpha1 is not None:
        alpha1 = _finite_one(alpha1, "alpha1")
        if not 0 < alpha1 < alpha:
            raise InvalidInputError("alpha1 must be in (0, alpha)")
        if equal_levels:
            raise InvalidInputError("alpha1 and equal_levels cannot both be given")
    if test == "circular":
        if alpha1 is not None or equal_levels:
            raise InvalidInputError("the circular conditional error function has no free first-stage level: alpha1 and equal_levels are not available")
        if weight is not None:
            raise InvalidInputError("weight is not used by the circular conditional error function")
        weight = 1.0
    else:
        weight = _finite_one((1.0 if test == "fisher" else _ew.ew(_ew.SQRT, 0.5)) if weight is None else weight, "weight")
        if test == "fisher" and weight <= 0:
            raise InvalidInputError("weight (the exponent of the weighted Fisher test) must be positive")
        if test == "inverse_normal" and not 0 < weight < 1:
            raise InvalidInputError("weight (the first-stage weight of the inverse normal test) must be in (0, 1)")
    grid = _checked_grid(grid)
    mode = 0 if alpha1 is not None else 2 if equal_levels else 1
    levels = _gs.levels(TESTS[test], mode, alpha, futility, alpha1 or 0.0, weight, grid)
    if levels is None:
        raise InvalidInputError("no adaptive design with these arguments: " + (
            "the first-stage level is below the intrinsic boundary c of the product test (it would reject at the first stage whatever the second stage), or futility is too small"
            if test == "fisher" and mode == 0 else "futility is too small for the test to reach alpha"))
    return {"test": test, "alpha": alpha, "futility": futility, "alpha1": alpha1, "equal_levels": bool(equal_levels), "weight": weight, "mode": mode, "grid": grid}, levels


@public(test=tuple(TESTS), boundary=tuple(FAMILIES), method=("equal_alpha", "full_alpha", "user"))
def adaptive_design(test="inverse_normal", alpha=0.025, futility=None, alpha1=None, equal_levels=False, weight=None, grid=18, k=2, weights=None, boundary=BOUNDARY, boundary_par=None,
                    method=METHOD, cum_alpha=None):
    """Adaptive design with a combination test or a conditional error function.

    The levels of the first stage and the critical value of the combination of the stage-wise p-values for a one-sided hypothesis, such that the type I error is `alpha` whatever rule
    changes the later stages after an interim analysis.

    Use it when the later stages (for example the number of events) may be changed after seeing the interim data, and the stages give independent p-values (for survival data
    :func:`adaptive_logrank`).

    Use something else when the design is fixed in advance: :func:`gs_design` is more efficient. For the power of a running group-sequential trial see :func:`cond_power`.

    Parameters
    ----------
    test : {"inverse_normal", "fisher", "circular"}
        The weighted inverse normal test, Fisher's product test, or the circular conditional error function of Proschan and Hunsberger (two stages only).
    alpha : float
        One-sided type I error, in (0, 0.5).
    futility : float or sequence of floats, optional
        The trial stops and retains the null hypothesis when the stage-wise p-value exceeds it. Default 1 (no stopping), and 0.5, the largest possible, for "circular". With more than two
        stages one value or one for each interim analysis, for Fisher's test only.
    alpha1 : float, optional
        First-stage level of rejection; by default it follows from the level condition. Not for "circular", nor with more than two stages.
    equal_levels : bool
        Equal local levels at the two stages (Pocock type). Not with `alpha1`, "circular" or more than two stages.
    weight : float, optional
        Two stages: the first-stage weight of the inverse normal test, in (0, 1) (default sqrt(1/2)), or the positive exponent of the weighted Fisher test (default 1).
    grid : int
        Grid parameter of the numerical integration of the inverse normal test, 6 to 64; without effect for the other tests.
    k : int
        Number of stages, 2 to 6.
    weights : sequence of floats, optional
        Inverse normal test with more than two stages: the weights, with squares that sum to 1, fixed before the first interim analysis (default: equal).
    boundary : {"obf", "pocock", "hsd", "kim_demets"}
        Inverse normal test with more than two stages: the spending function of the boundaries, as in :func:`gs_design`.
    boundary_par : float, optional
        Its parameter ("hsd", "kim_demets").
    method : {"equal_alpha", "full_alpha", "user"}
        Fisher's test with more than two stages: equal local levels, the full level at the last stage, or the cumulative errors `cum_alpha`.
    cum_alpha : sequence of floats, optional
        With ``method="user"``: the error spent up to each stage, the last equal to `alpha`.

    Returns
    -------
    SurvXAdaptiveDesign
        ``result`` has the levels (``alpha1``, ``crit``, ``alpha2``; with more stages ``crit``, ``alpha_k``, ``alpha0``). ``to_frame()`` gives one row, or one for each stage;
        ``summary()`` adds the conditional error function; ``plot()`` draws the rejection region or the conditional error function (two stages).

    Raises
    ------
    InvalidInputError
        For an argument outside its domain, one that does not belong to the test or the number of stages, and levels that no design reaches.

    Notes
    -----
    With stage-wise p-values p1 and p2 the tests reject after the second stage when p1 p2^w <= c (Bauer and Koehne 1994), when w1 qnorm(1 - p1) + w2 qnorm(1 - p2) >= u (Lehmacher and
    Wassmer 1999), or when p2 <= A(p1) = 1 - pnorm(sqrt(u^2 - z1^2)) (Proschan and Hunsberger 1995). The levels solve condition (6.1) of Wassmer and Brannath (2016): the
    probability of rejecting at either stage is `alpha` when p1 and p2 are independent and uniform. Stopping for futility is binding. More stages: eq. 6.17-6.19.

    Interpreting the result. The second stage may be redesigned in any way as long as its p-value comes from new independent data and is compared with A(p1) (:func:`cond_error`).

    Assumptions: independent stages; the weights and levels are fixed before the interim data are seen.

    References
    ----------
    Wassmer G, Brannath W (2016) Group Sequential and Confirmatory Adaptive Designs in Clinical Trials, ch. 6. Springer.

    All references: ``sx_references("adaptive_design")``.

    See Also
    --------
    adaptive_analysis, adaptive_inference, adaptive_logrank, cond_error, cp_futility, gs_design

    Examples
    --------
    >>> import survx
    >>> d = survx.adaptive_design("fisher", alpha=0.05, futility=0.5)
    >>> round(d.result["alpha1"], 4), round(d.result["crit"], 4)
    (0.0233, 0.0087)
    """
    defaults = adaptive_design.__wrapped__.__defaults__
    given = {a: v for (a, v), z in zip(locals().copy().items(), defaults) if v is not z}
    call = f"adaptive_design({', '.join(f'{a}={v!r}' for a, v in given.items())})"
    stages = _numbers(k)
    if stages is None or len(stages) != 1 or not stages[0].is_integer() or not 2 <= stages[0] <= 6:
        raise InvalidInputError("k must be a whole number from 2 to 6 (the number of stages)")
    k = int(stages[0])
    if k > 2:
        if alpha1 is not None or equal_levels or weight is not None:
            raise InvalidInputError("with k greater than 2 the arguments alpha1, equal_levels and weight are not used: use method, cum_alpha and weights")
        settings, result = _design_k(k, test, alpha, futility, weights, grid, boundary, boundary_par, method, cum_alpha)
    else:
        if weights is not None or boundary is not BOUNDARY or boundary_par is not None or method is not METHOD or cum_alpha is not None:
            raise InvalidInputError("weights, boundary, boundary_par, method and cum_alpha are used only with k greater than 2")
        settings, result = _design_two(test, alpha, futility, alpha1, equal_levels, weight, grid)
    return SurvXAdaptiveDesign(model_call=call, kind=test, settings=settings, result=result, _record=Record("adaptive_design", given))


def _stages(design):
    return design.settings.get("k", 2)


def _adaptive(design, fn=None):
    """A design from adaptive_design(), with two stages when the name of a function is given."""
    if not isinstance(design, SurvXAdaptiveDesign):
        raise InvalidInputError("design must be a design from adaptive_design()")
    if fn and _stages(design) > 2:
        raise InvalidInputError(f"{fn}() is available only for two-stage designs: this design has {_stages(design)} stages (the conditional error function of a later stage depends on all "
                                "earlier p-values); use adaptive_design(k = 2) for the interim analysis and its inference, or to_frame() for the stage-wise levels of this design")
    return design


def _cef(design, p1):
    s, r = design.settings, design.result
    return _gs.cef(TESTS[s["test"]], p1, r["alpha1"], s["futility"], r["crit"], s["weight"])


class SurvXAdaptiveDesign(Result):
    """An adaptive design. Attributes: ``result`` (a dict with the levels and critical values), ``settings``, ``kind`` (the test) and ``model_call``."""
    _r_class = "SurvXAdaptiveDesign"
    _slots = ("model_call", "kind", "settings", "result")

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for the result of adaptive_design(), which is a design and not a regression model; use summary(), to_frame(), plot() and cond_error()"

    def _method_keys(self):
        return ["wassmer_brannath2016", *{"fisher": ["bauer_kohne1994", "bauer_roehmel1995"], "inverse_normal": ["lehmacher_wassmer1999"],
                                          "circular": ["proschan_hunsberger1995"]}[self.settings["test"]]]

    def _lines(self):
        s, r, test = self.settings, self.result, self.settings["test"]
        if _stages(self) > 2:
            fisher = test == "fisher"
            head = (f"sum of log p-values (product of the first j p-values) <= c_j; thresholds by '{s['method']}'" if fisher else
                    f"weighted inverse normal statistic of the first j stages >= z_j; boundaries from the {s['boundary']} spending function; weights {', '.join(_several(s['weights']))}")
            crit, retain, spent = _several(r["crit"]), _several(r["alpha0"]), _several(r["alpha_k"])
            return [f"{s['k']}-stage adaptive design: {LABEL[test]}", f"One-sided type I error alpha = {short(s['alpha'])}; {head}",
                    *(f"Stage {j + 1}: reject if {'p1...pj <=' if fisher else 'the combined z >='} {crit[j]}"
                      + (f"; retain if p_j > {retain[j]}" if fisher and r["alpha0"][j] < 1 else "") + f"; error spent here {spent[j]}" for j in range(s["k"]))]
        w, crit = s["weight"], short(r["crit"])
        weights = f"; weights w1 = {short(w)}, w2 = {short(_second(w))}" if test == "inverse_normal" else f"; exponent w = {short(w)}" if test == "fisher" and w != 1 else ""
        rule = {"fisher": f"p1 * p2{f'^{short(w)}' if w != 1 else ''} <= {crit}", "inverse_normal": f"w1 * qnorm(1 - p1) + w2 * qnorm(1 - p2) >= {crit}",
                "circular": f"p2 <= A(p1) = 1 - pnorm(sqrt({crit}^2 - qnorm(1 - p1)^2))"}[test]
        out = [f"Two-stage adaptive design: {LABEL[test]}{weights}", f"One-sided type I error alpha = {short(s['alpha'])}; stage-wise p-values p1 and p2",
               f"Stage 1: reject H0 if p1 <= {short(r['alpha1'])}{' (no early rejection)' if r['alpha1'] == 0 else ''}; retain H0 if p1 > {short(s['futility'])}"
               f"{' (no stopping for futility)' if s['futility'] >= 1 else ' (binding)'}; otherwise continue", f"Stage 2: reject H0 if {rule}"]
        if test != "circular":
            out.append(f"Second-stage local level (probability under H0 that the statistic reaches its critical value): {short(r['alpha2'])}")
        return out

    def __repr__(self):
        return "\n".join([*self._lines(), "", *_render.method_lines(self._method_keys())])

    def _table(self):
        s, r = self.settings, self.result
        if _stages(self) > 2:
            return Table({"stage": np.arange(1, s["k"] + 1), "critical_value": r["crit"], "alpha0": r["alpha0"], "stage_error": r["alpha_k"], "cumulative_error": running(r["alpha_k"]),
                          "test": np.array([s["test"]] * s["k"], dtype=object)})
        return Table({"test": np.array([s["test"]], dtype=object), **{k: np.array([v]) for k, v in (
            ("alpha", s["alpha"]), ("alpha1", r["alpha1"]), ("alpha0", s["futility"]), ("critical_value", r["crit"]), ("alpha2", r["alpha2"]),
            ("weight", NAN if s["test"] == "circular" else s["weight"]))}})

    def summary(self):
        """The printed report with the conditional error function (two stages) or the table of the stages."""
        table = self._table()
        if _stages(self) > 2:
            more, tables = ["", _frame(table)], {"table": table}
        else:
            p = [self.result["alpha1"], *_ew.ew(_ew.MUL, _core.seq(0, 1, 11)[1:], self.settings["futility"]).tolist()]
            p = np.array([v for v in dict.fromkeys(p) if v > 0])
            cef = Table({"p1": p, "conditional_error": _cef(self, p)})
            more, tables = ["", "Conditional error function A(p1): probability under H0 of rejecting at the end, given the first-stage p-value", _frame(cef)], {"table": table, "conditional_error": cef}
        return FitSummary(model_call=self.model_call, coefficients=table, tables=tables, text=[*self._lines(), *more])

    def to_frame(self):
        """The levels and critical values as a pandas data frame: one row, or one for each stage of a design with more than two."""
        return self._table().to_frame()

    def _curve(self, what):
        """The conditional error against the first-stage p-value or statistic (.ad_plot_data)."""
        _adaptive(self, "plot")
        s, r = self.settings, self.result
        if what == "region":
            p = np.array(sorted({*_core.seq(0, s["futility"], 401).tolist(), r["alpha1"], s["futility"]}))
            return {"x": p, "y": _cef(self, p)}
        low = _ew.ew(_ew.QNORM_COMP, s["futility"]) if s["futility"] < 1 else -3.0
        high = _ew.ew(_ew.QNORM_COMP, r["alpha1"] if r["alpha1"] > 0 else s["alpha"])
        z = _core.seq(_ew.ew(_ew.SUB, low, 0.6), _ew.ew(_ew.ADD, high, 0.6), 401)
        p = _gs.scales(np.ones(len(z)), z)[0]
        return {"x": z, "y": _cef(self, p), "p": p}

    @figure(omit=("alpha", "interval"), what=("region", "cef"))
    def plot(self, d, what="region", grid=False):
        """The rejection region in the plane of the two p-values, or the conditional error function; for designs with two stages.

        Parameters
        ----------
        what : {"region", "cef"}
            "region": the pairs of stage-wise p-values that reject, below the curve. "cef": the conditional error against the first-stage statistic.
        shade : bool
            The shaded region of ``what="region"``.
        reference : bool
            The first-stage level of early rejection.
        grid : bool
            Light grid lines.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        v, s, a1 = self._curve(what), self.settings, self.result["alpha1"]
        stop, region = s["futility"] < 1, what == "region"
        d.series([("Reject if (p1, p2) is below the curve" if region else "Conditional error A(p1)"), *(["Stop and retain H0 beyond this p1" if region else "Futility level"] if stop else [])])
        ax = panel(d, grid)
        if a1 > 0:
            d.reference_line(ax, x=a1 if region else _ew.ew(_ew.QNORM_COMP, a1), label="Early rejection level")
        if region and d.on("shade"):
            d.area(ax, 0, v["x"], np.zeros(len(v["x"])), v["y"])
        d.line(ax, 0, v["x"], v["y"])
        if stop:
            d.line(ax, 1, [s["futility"] if region else _ew.ew(_ew.QNORM_COMP, s["futility"])] * 2, [0.0, 1.0])
        ax.set_ylim(0, 1.02)
        if region:
            ax.set_xlim(0, s["futility"] * 1.04)
        d.texts(title="Rejection region of the adaptive design" if region else "Conditional error function", subtitle=f"{LABEL[s['test']]}; one-sided alpha = {short(s['alpha'])}",
                xlab="First-stage p-value p1" if region else "First-stage z-score, z1 = qnorm(1 - p1)", ylab="Second-stage p-value p2" if region else "Conditional error A(p1)",
                **({"caption": "Reject if (p1, p2) is below the curve."} if region and not stop and a1 == 0 else {}))
        return Table(v)


def _frame(t, digits=None):
    """print(data frame, row.names = FALSE), the numbers rounded to `digits` significant ones."""
    columns = [t[k] for k in t.names]
    if digits:
        columns = [v if v.dtype == object else _ew.ew(_ew.SIGNIF, v.astype(np.float64), digits) for v in columns]
    return fmt.print_frame(t.names, columns, [""] * len(t))


@public()
def cond_error(design, p1):
    """Conditional error function of an adaptive design.

    The probability under the null hypothesis that the trial rejects at the end, given the first-stage p-value: the level that the second-stage p-value must meet.

    Use it when the second stage was redesigned after the interim analysis: reject when p2 <= A(p1).

    Use something else for a group-sequential design (:func:`adaptive_crp`) or a fixed-sample test (:func:`cond_power`).

    Parameters
    ----------
    design : SurvXAdaptiveDesign
        A design with two stages.
    p1 : float or sequence of floats
        First-stage p-values, in [0, 1].

    Returns
    -------
    numpy.ndarray
        One value for each p-value: 1 where the first stage rejects, 0 where it stops for futility.

    Raises
    ------
    InvalidInputError
        For p-values outside [0, 1] and designs with more than two stages.

    Notes
    -----
    min(1, (c / p1)^(1/w)) for Fisher's test, 1 - pnorm((u - w1 z1) / w2) for the inverse normal test and 1 - pnorm(sqrt(u^2 - z1^2)) for the circular function (Wassmer and Brannath
    2016, eq. 6.10-6.11, sec. 6.3.2).

    References
    ----------
    Wassmer G, Brannath W (2016) Group Sequential and Confirmatory Adaptive Designs in Clinical Trials, sec. 6.3. Springer.

    All references: ``sx_references("cond_error")``.

    See Also
    --------
    adaptive_design, adaptive_analysis, adaptive_crp

    Examples
    --------
    >>> import survx
    >>> d = survx.adaptive_design("inverse_normal", alpha=0.05, futility=0.5)
    >>> survx.cond_error(d, [0.01, 0.1, 0.6]).round(3).tolist()
    [0.5, 0.148, 0.0]
    """
    _adaptive(design, "cond_error")
    v = _numbers(p1)
    if not v or not all(0 <= p <= 1 for p in v):
        raise InvalidInputError("p1 must be numbers in [0, 1]")
    return _cef(design, np.array(v))


@public()
def adaptive_crp(design, z, at=1, hr=None):
    """Conditional rejection probability of a group-sequential design.

    Given the statistic of an interim analysis, the probability that the planned design rejects at a later analysis, under the null hypothesis or a chosen hazard ratio.

    Use it when a group-sequential design must be changed at an interim analysis: the remainder is then tested at a conditional level of at most this value under the null hypothesis
    (Mueller and Schaefer 2001).

    Use something else for a design planned as a combination test (:func:`cond_error`) or a fixed-sample reference test (:func:`cond_power`).

    Parameters
    ----------
    design : SurvXGSDesign
        A design without inner wedge.
    z : float
        The statistic at analysis `at` (positive when the experimental group does better).
    at : int
        The number of the analysis, before the last.
    hr : float, optional
        Hazard ratio of the probability. Default: the null hypothesis, 1 or the margin of a non-inferiority design.

    Returns
    -------
    Table
        One row: ``analysis``, ``z``, ``information``, ``reject`` (both tails for a two-sided design), ``futility`` (probability of stopping for futility later) and ``hr``.

    Raises
    ------
    InvalidInputError
        For a statistic at which the trial would have stopped, and a design with an inner wedge.

    Notes
    -----
    After analysis k the design is a canonical process with information I_j - I_k that starts from the observed score; its boundaries are (b_j sqrt(I_j) - z sqrt(I_k)) /
    sqrt(I_j - I_k) (Wassmer and Brannath 2016, eq. 6.14, sec. 6.3.3).

    Interpreting the result. Under the null hypothesis: the largest level of the modified remainder. At the planned hazard ratio: the conditional power of the planned design.

    Assumptions: proportional hazards (:func:`ph_test`).

    References
    ----------
    Wassmer G, Brannath W (2016) Group Sequential and Confirmatory Adaptive Designs in Clinical Trials, sec. 6.3.3. Springer.

    All references: ``sx_references("adaptive_crp")``.

    See Also
    --------
    gs_design, cond_power, cond_error

    Examples
    --------
    >>> import survx
    >>> d = survx.gs_design(hr=0.7, sides=1, k=3)
    >>> round(float(survx.adaptive_crp(d, z=1.2)["reject"][0]), 3)
    0.121
    """
    if not isinstance(design, SurvXGSDesign):
        raise InvalidInputError("design must be a design from gs_design()")
    if design.bounds["inner"] is not None:
        raise InvalidInputError("the design has an inner wedge (or tests equivalence): the conditional rejection probability is not offered for it")
    K, s = len(design.info), design.settings
    z, k = _finite_one(z, "z"), _numbers(at)
    if k is None or len(k) != 1 or not k[0].is_integer() or not 1 <= k[0] < K:
        raise InvalidInputError(f"at must be a whole number from 1 to {K - 1} (the analyses before the last)")
    k = int(k[0])
    hr = _numbers(s["margin"] if hr is None else hr)
    if hr is None or len(hr) != 1 or not 0 < hr[0] < INF:
        raise InvalidInputError("hr must be one positive number")
    hr, lower, upper = hr[0], design.bounds["lower"], design.bounds["upper"]
    lower, upper = np.where(np.isfinite(lower), lower, -INF), np.where(np.isfinite(upper), upper, INF)
    if not lower[k - 1] < z < upper[k - 1]:
        raise InvalidInputError(f"z lies outside its continuation region at analysis {k}: the trial would already have stopped")
    # theta = log(margin) - log(HR) (Jennison and Turnbull 2025, sec. 7.2)
    theta = _ew.ew(_ew.SUB, _ew.ew(_ew.LOG, s["margin"]), _ew.ew(_ew.LOG, hr)) if s["margin"] > 1 else _ew.ew(_ew.NEGLOG, hr)
    up, down = _gs.rejection_given(design.info, lower, upper, k, z, theta, s["grid"])
    none, two = s["futility"] == "none", s["sides"] == 2 and s["futility"] == "none"
    out = {"analysis": k, "z": z, "information": float(design.info[k - 1]), "reject": _ew.ew(_ew.ADD, up, down) if two else up, "futility": 0.0 if none else down, "hr": hr}
    return Table({a: np.array([v]) for a, v in out.items()}, record=Record("adaptive_crp", dict(z=z, at=k, hr=hr)))


# ---------------------------------------------------------------------------------------------- the interim analysis
def _scale(info1, events1, info2, events2, info2_min, events2_min, info2_max, events2_max, hr, theta, ratio):
    """The information scale or the log-rank scale of the arguments (.ad_scale)."""
    ev, inf = (any(v is not None for v in k) for k in ((events1, events2, events2_min, events2_max, hr), (info1, info2, info2_min, info2_max, theta)))
    if ev and inf:
        raise InvalidInputError("give the information scale (info1, info2, info2_min, info2_max, theta) or the log-rank scale (events1, events2, events2_min, events2_max, hr), not both")
    if not ev and not inf:
        raise InvalidInputError("give info2 (information) or events2 (log-rank events) for the second stage")
    ratio = positive_one(ratio, "ratio")
    if ev:
        q = share(ratio)

        def to(x, name):
            return None if x is None else _gs.info_events(positive(x, name), q, True)
        out = {"info1": to(events1, "events1"), "info2": to(events2, "events2"), "min2": to(events2_min, "events2_min"), "max2": to(events2_max, "events2_max"),
               "theta": None if hr is None else _ew.ew(_ew.NEGLOG, np.array(positive(hr, "hr")))}
    else:
        q = None

        def to(x, name):
            return None if x is None else np.array(positive(x, name))
        out = {"info1": to(info1, "info1"), "info2": to(info2, "info2"), "min2": to(info2_min, "info2_min"), "max2": to(info2_max, "info2_max"), "theta": None}
        if theta is not None:
            v = _numbers(theta)
            if not v or not all(map(math.isfinite, v)):
                raise InvalidInputError("theta must be finite numbers")
            out["theta"] = np.array(v)
    if out["info2"] is None:
        raise InvalidInputError(f"give {'events2' if ev else 'info2'} (the second-stage {'events' if ev else 'information'})")
    if out["info1"] is not None and len(out["info1"]) != 1:
        raise InvalidInputError(("events1: the first-stage events" if ev else "info1: the first-stage information") + " must be one number")
    return {**out, "events": ev, "q": q}


def _ratios(theta):
    return _ew.ew(_ew.EXP, _ew.ew(_ew.NEG, theta))


def _with_events(out, scale, name, info):
    """A column of information and, on the log-rank scale, the events behind it."""
    out[f"information2{name}"] = info
    if scale["events"]:
        out[f"events2{name}"] = _gs.info_events(info, scale["q"], False)


@public()
def adaptive_analysis(design, p1=None, z1=None, info1=None, events1=None, info2=None, events2=None, hr=None, theta=None, cp=None, info2_min=None, info2_max=None, events2_min=None,
                      events2_max=None, ratio=1):
    """Interim analysis of a two-stage adaptive design.

    The decision after the first stage, the conditional error that the second stage must meet, the conditional power of the second stage at chosen effects, and the size of the second
    stage that reaches a target conditional power.

    Use it when an adaptive design is running and the interim analysis decides whether and how to continue.

    Use something else for a group-sequential design with a fixed-sample reference test (:func:`cond_power`), or whose remainder is changed (:func:`adaptive_crp`).

    Parameters
    ----------
    design : SurvXAdaptiveDesign
        A design with two stages.
    p1, z1 : float, optional
        The first-stage one-sided p-value or statistic qnorm(1 - p1); one of them.
    info1, events1 : float, optional
        First-stage information, or events of a log-rank test: adds the interim estimate of the effect.
    info2, events2 : float or sequence of floats
        Second-stage information or events; one of the two scales must be used for all arguments.
    hr, theta : float or sequence of floats, optional
        Effects of the conditional power: hazard ratios (log-rank scale) or drifts per unit of information. Needed without the first-stage information.
    cp : float, optional
        Target conditional power of the re-assessment.
    info2_min, info2_max, events2_min, events2_max : float, optional
        Bounds of the re-assessed size, with `cp` only; the upper bound is needed, the lower one is 0 by default.
    ratio : float
        Experimental subjects per control subject; without effect on the information scale.

    Returns
    -------
    SurvXAdaptiveAnalysis
        ``result``: ``decision`` ("reject", "stop (retain)" or "continue"), ``conditional_error``, ``conditional_error_futility`` and ``table``. ``to_frame()`` gives one row for each
        effect and size: ``scenario``, ``theta``, ``hr``, ``information2``, ``events2``, ``conditional_power``, the re-assessed size with its power, and ``cp_at_futility``. ``plot()``
        draws the conditional power against the size.

    Raises
    ------
    InvalidInputError
        For arguments of both scales, bounds without `cp`, and designs with more than two stages.

    Notes
    -----
    The conditional power is 1 - pnorm(qnorm(1 - A(p1)) - theta sqrt(I2)) (Wassmer and Brannath 2016, eq. 7.2); the information that reaches `cp` is
    ((qnorm(cp) + qnorm(1 - A(p1))) / theta)^2 within the bounds (eq. 7.4, 7.6); the interim estimate is max(z1 / sqrt(I1), 0) (sec. 7.4.2). For the log-rank test theta = -log(hr) and
    I = d r / (1 + r)^2.

    Interpreting the result. A re-assessed size at the upper bound means that the target is not reached within the bounds. The interim estimate is noisy, so the choice of the bound
    may decide the outcome.

    Assumptions: as :func:`adaptive_design`; for the log-rank test proportional hazards (:func:`ph_test`).

    References
    ----------
    Wassmer G, Brannath W (2016) Group Sequential and Confirmatory Adaptive Designs in Clinical Trials, ch. 7. Springer.

    All references: ``sx_references("adaptive_analysis")``.

    See Also
    --------
    adaptive_design, cp_futility, adaptive_inference

    Examples
    --------
    >>> import survx
    >>> d = survx.adaptive_design("inverse_normal", alpha=0.025, futility=0.5)
    >>> a = survx.adaptive_analysis(d, p1=0.1, events2=60, hr=0.7, cp=0.8, events2_max=240)
    >>> a.result["decision"], round(float(a.result["table"]["conditional_power"][0]), 3)
    ('continue', 0.457)
    """
    given = {a: v for a, v in locals().items() if v is not None and a != "design"}
    _adaptive(design, "adaptive_analysis")
    if (p1 is None) == (z1 is None):
        raise InvalidInputError("give one of p1 and z1 (the first-stage p-value or statistic)")
    if p1 is not None:
        p1 = _in_unit(p1, "p1")
        z1 = _ew.ew(_ew.QNORM_COMP, p1)
    else:
        z1 = _finite_one(z1, "z1")
        p1 = float(_gs.scales([1.0], z1)[0][0])
    c = _scale(info1, events1, info2, events2, info2_min, events2_min, info2_max, events2_max, hr, theta, ratio)
    unit = "events" if c["events"] else "info"
    if cp is not None:
        cp = _in_unit(cp, "cp")
        if c["max2"] is None:
            raise InvalidInputError(f"{'events2_max' if c['events'] else 'info2_max'} is required with cp: the second stage needs an upper bound")
        if c["min2"] is None:
            c["min2"] = np.zeros(1)
        if len(c["min2"]) != 1 or len(c["max2"]) != 1:
            raise InvalidInputError(f"{unit}2_min and {unit}2_max must be single numbers, the bounds of the second stage")
        c["min2"], c["max2"] = float(c["min2"][0]), float(c["max2"][0])
        if c["max2"] < c["min2"]:
            raise InvalidInputError(f"{unit}2_max is below {unit}2_min")
    elif c["min2"] is not None or c["max2"] is not None:
        raise InvalidInputError(f"{unit}2_min and {unit}2_max are used only with cp")
    if c["theta"] is None and c["info1"] is None:
        raise InvalidInputError(f"the interim estimate needs {'events1' if c['events'] else 'info1'}: give it or give {'hr' if c['events'] else 'theta'}")
    s, r = design.settings, design.result
    error = float(_cef(design, [p1])[0])
    decision = "reject" if _ew.ew(_ew.LE, p1, r["alpha1"]) else "stop (retain)" if _ew.ew(_ew.GT, p1, s["futility"]) else "continue"
    at_futility = float(_cef(design, [s["futility"]])[0]) if s["futility"] < 1 else NAN
    effects, names = ([], []) if c["theta"] is None else (c["theta"].tolist(), ["given"] * len(c["theta"]))
    if c["info1"] is not None:                                                                  # max(z1 / sqrt(I1), 0): Wassmer and Brannath (2016), sec. 7.4.2
        effects.append(_ew.ew(_ew.PMAX, _ew.ew(_ew.DIV, z1, _ew.ew(_ew.SQRT, float(c["info1"][0]))), 0))
        names.append("estimate")
    m, sizes = len(effects), len(c["info2"])
    effect, info = np.tile(effects, sizes), np.repeat(c["info2"], m)
    out = {"scenario": np.array(names * sizes, dtype=object), "theta": effect}
    if c["events"]:
        out["hr"] = _ratios(effect)
    _with_events(out, c, "", info)
    out["conditional_power"] = _gs.second_stage_power(error, effect, info)
    if cp is not None:
        needed, achieved = _gs.reassess(error, effects, cp, c["min2"], c["max2"])
        _with_events(out, c, "_reassessed", np.tile(needed, sizes))
        out["conditional_power_reassessed"] = np.tile(achieved, sizes)
    out["cp_at_futility"] = np.full(m * sizes, NAN) if math.isnan(at_futility) else _gs.second_stage_power(at_futility, effect, info)
    call = f"adaptive_analysis({', '.join(f'{a}={v!r}' for a, v in given.items())})"
    return SurvXAdaptiveAnalysis(model_call=call, design=design, settings={"p1": p1, "z1": z1, "info1": None if c["info1"] is None else float(c["info1"][0]), "events": c["events"], "q": c["q"],
                                                                           "ratio": ratio, "cp": cp, "min2": c["min2"], "max2": c["max2"]},
                                 result={"decision": decision, "conditional_error": error, "conditional_error_futility": at_futility, "table": Table(out)},
                                 _record=Record("adaptive_analysis", given))


class SurvXAdaptiveAnalysis(Result):
    """The interim analysis of a two-stage adaptive design. Attributes: ``result`` (a dict with the decision, the conditional error and the table of the conditional power), ``design``,
    ``settings`` and ``model_call``."""
    _r_class = "SurvXAdaptiveAnalysis"
    _slots = ("model_call", "design", "settings", "result")

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for the result of adaptive_analysis(), which is the analysis of a design and not a regression model; use summary(), to_frame() and plot()"

    def _method_keys(self):
        return ["wassmer_brannath2016", "cui_hung_wang1999", "proschan_hunsberger1995"]

    def _lines(self):
        s, r, d = self.settings, self.result, self.design.settings
        out = [f"Interim analysis of a two-stage adaptive design ({LABEL[d['test']]})", f"First stage: p1 = {short(s['p1'])} (z1 = {short(s['z1'])}); decision: {r['decision']}",
               f"Conditional error A(p1) = {short(r['conditional_error'])}" + (": reject if the second-stage p-value is at most this" if r["decision"] == "continue" else "")]
        if not math.isnan(r["conditional_error_futility"]):
            out.append(f"Futility level {short(d['futility'])} corresponds to conditional error {short(r['conditional_error_futility'])}")
        return [*out, "", "Conditional power of the second stage", *_frame(r["table"], 4).split("\n"), "", *_render.method_lines(self._method_keys())]

    def __repr__(self):
        return "\n".join(self._lines())

    def summary(self):
        """The printed report with the table behind it."""
        t = self.result["table"]
        return FitSummary(model_call=self.model_call, coefficients=t, tables={"table": t}, text=self._lines())

    def to_frame(self):
        """The conditional power for each effect and second-stage size as a pandas data frame."""
        return self.result["table"].to_frame()

    def _curves(self):
        """Conditional power against the second-stage size for each effect (.aa_plot_spec)."""
        s, t = self.settings, self.result["table"]
        if self.result["decision"] != "continue":
            raise InvalidInputError(f"the interim decision of this analysis is '{self.result['decision']}': the trial does not continue, so there is no second stage whose conditional power could "
                                    "be drawn")
        sizes = np.concatenate([t["information2"], *([t["information2_reassessed"]] if "information2_reassessed" in t else []), *([[s["max2"]]] if s["max2"] is not None else [])])
        top = _ew.ew(_ew.MUL, float(np.nanmax(sizes)), 1.35)
        info = _core.seq(_ew.ew(_ew.DIV, top, 80), top, 80)
        labels, rows = [], []
        for i, (name, theta) in enumerate(zip(t["scenario"], t["theta"].tolist())):
            value = f"hazard ratio {short(t['hr'][i], 3)}" if s["events"] else f"effect {short(theta, 3)}"
            label = f"{'Interim estimate' if name == 'estimate' else 'Assumed effect'} ({value})"
            if label not in labels:
                labels.append(label)
                rows.append((label, theta))
        x = _gs.info_events(info, s["q"], False) if s["events"] else info
        return {"x": np.tile(x, len(rows)), "y": np.concatenate([_gs.second_stage_power(self.result["conditional_error"], np.full(80, theta), info) for _, theta in rows]),
                "series": np.repeat(np.array([k for k, _ in rows], dtype=object), 80)}, labels

    @figure(omit=("shade", "alpha", "interval"))
    def plot(self, d, grid=False):
        """The conditional power against the size of the second stage, for each effect; only when the interim decision is to continue.

        Parameters
        ----------
        reference : bool
            The line of the target conditional power (`cp`).
        grid : bool
            Light grid lines.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        v, labels = self._curves()
        s, t, unit = self.settings, self.result["table"], "events2" if self.settings["events"] else "information2"
        d.series(labels)
        ax = panel(d, grid)
        if s["cp"] is not None:
            d.reference_line(ax, y=s["cp"], label="Target conditional power")
        m = len(labels)
        for i in range(m):
            d.line(ax, i, v["x"][80 * i:80 * (i + 1)], v["y"][80 * i:80 * (i + 1)])
            d.points(ax, i, t[unit][i::m], t["conditional_power"][i::m], marker="so^D"[i % 4], size=6)
            if s["cp"] is not None:
                ax.plot(t[unit + "_reassessed"][i:i + 1], t["conditional_power_reassessed"][i:i + 1], "D", markerfacecolor="none", markeredgecolor=d.col[i], markeredgewidth=1.4, markersize=9,
                        zorder=2.6)
        ax.set_ylim(-0.02, 1.02)
        ax.set_xlim(left=0)
        d.texts(title="Conditional power of the second stage", xlab="Events in the second stage" if s["events"] else "Information in the second stage", ylab="Conditional power",
                subtitle=f"Chance that the combined test rejects, given the interim result (conditional error {short(self.result['conditional_error'], 3)}), for each assumed effect; "
                         f"{LABEL[self.design.settings['test']]}",
                caption="Filled symbols: the planned second stage." + (" Open diamonds: the re-assessed size." if s["cp"] is not None else ""))
        return Table(v)


@public()
def cp_futility(design, cp0, hr=None, theta=None, info2=None, events2=None, ratio=1):
    """Futility level that corresponds to a conditional power.

    The first-stage p-value at which the conditional power of the second stage equals a threshold.

    Use it when the stopping rule is stated as a conditional power but the design needs the level of a p-value (`futility` of :func:`adaptive_design`).

    Use something else for the conditional power at an observed p-value (:func:`adaptive_analysis`).

    Parameters
    ----------
    design : SurvXAdaptiveDesign
        A design with two stages.
    cp0 : float or sequence of floats
        Thresholds of the conditional power, in (0, 1).
    hr, theta : float or sequence of floats
        The effect: hazard ratio (log-rank scale) or drift (information scale).
    info2, events2 : float or sequence of floats
        The size of the second stage, on the same scale.
    ratio : float
        Experimental subjects per control subject; without effect on the information scale.

    Returns
    -------
    Table
        ``cp0``, ``theta``, ``hr``, ``information2``, ``events2``, ``conditional_error``, the level ``p1`` with its statistic ``z1`` (NaN when the design has no such level) and
        ``design_futility``.

    Raises
    ------
    InvalidInputError
        For arguments of both scales and designs with more than two stages.

    Notes
    -----
    The conditional error pnorm(qnorm(cp0) - theta sqrt(I2)) is inverted by the conditional error function of the design (Wassmer and Brannath 2016, eq. 7.2, sec. 7.2).

    Interpreting the result. Stopping when p1 exceeds the level is stopping when the conditional power is below `cp0`. Build the design with ``futility=`` this value.

    References
    ----------
    Wassmer G, Brannath W (2016) Group Sequential and Confirmatory Adaptive Designs in Clinical Trials, sec. 7.2. Springer.

    All references: ``sx_references("cp_futility")``.

    See Also
    --------
    adaptive_design, adaptive_analysis

    Examples
    --------
    >>> import survx
    >>> d = survx.adaptive_design("fisher", alpha=0.05, futility=0.5)
    >>> survx.cp_futility(d, cp0=[0.3, 0.4], hr=0.7, events2=80)["p1"].round(3).tolist()
    [0.511, 0.27]
    """
    _adaptive(design, "cp_futility")
    v = _numbers(cp0)
    if not v or not all(0 < k < 1 for k in v):
        raise InvalidInputError("cp0 must be numbers in (0, 1)")
    c = _scale(None, None, info2, events2, None, None, None, None, hr, theta, ratio)
    if c["theta"] is None:
        raise InvalidInputError(f"give the effect: {'hr' if c['events'] else 'theta'}")
    s, r, nt, ni = design.settings, design.result, len(c["theta"]), len(c["info2"])
    power, effect, info = np.tile(v, nt * ni), np.tile(np.repeat(c["theta"], len(v)), ni), np.repeat(c["info2"], len(v) * nt)
    a, p1 = _gs.cef_inverse(TESTS[s["test"]], power, effect, info, r["alpha1"], s["futility"], r["crit"], s["weight"])
    p1[~((p1 >= r["alpha1"]) & (p1 <= 1))] = NAN
    out = {"cp0": power, "theta": effect}
    if c["events"]:
        out["hr"] = _ratios(effect)
    _with_events(out, c, "", info)
    out.update(conditional_error=a, p1=p1, z1=np.where(np.isnan(p1), NAN, _ew.ew(_ew.QNORM_COMP, np.where(np.isnan(p1), 0.5, p1))), design_futility=np.full(len(p1), s["futility"]))
    return Table(out, record=Record("cp_futility", dict(cp0=cp0, hr=hr, theta=theta, info2=info2, events2=events2, ratio=ratio)))


# ---------------------------------------------------------------------------------------------- the final analysis
def _inference_k(design, p, level):
    """Final inference of a multi-stage inverse normal design: the combined statistic of the first j stages is a group-sequential statistic with the information fractions cumsum(w^2)
    (Wassmer and Brannath 2016, eq. 6.17-6.18), so the stage-wise ordering of Brannath, Posch and Bauer (2002; sec. 8.1.1, 8.4) gives the p-value, estimates and interval of
    Jennison and Turnbull (2025), sec. 9.4-9.6. Extension to adaptive sample sizes: the weights are fixed in advance."""
    s, r, K = design.settings, design.result, design.settings["k"]
    if s["test"] != "inverse_normal":
        raise InvalidInputError(f"adaptive_inference() for a design with {K} stages is built for the inverse normal test only: the overall p-value of a multi-stage Fisher test has no stage-wise "
                                "ordering in the source (Wassmer and Brannath 2016, sec. 8.4 states the general multi-stage case as open); use a two-stage Fisher design or the inverse normal test")
    v = _numbers(p)
    if not v or len(v) > K or not all(0 < k < 1 for k in v):
        raise InvalidInputError(f"p must be the stage-wise p-values observed up to the stopping stage: 1 to {K} numbers in (0, 1)")
    level = 0.95 if level is None else _in_unit(level, "level")
    t, frac = len(v), r["fraction"][:len(v)]
    z = _ew.ew(_ew.DIV, running(_ew.ew(_ew.MUL, s["weights"][:t], _ew.ew(_ew.QNORM_COMP, np.array(v)))), _ew.ew(_ew.SQRT, frac))
    crit = r["crit"][:t]
    if (z[:-1] >= crit[:-1]).any():
        raise InvalidInputError(f"the trial would have stopped with rejection at an earlier stage (combined statistic {', '.join(_several(z[:-1]))} against the boundaries "
                                f"{', '.join(_several(crit[:-1]))}): give the p-values up to the stopping stage")
    o = _gs.stagewise(frac, np.full(t, -INF), crit, float(z[-1]), level, s["grid"])
    return Table({k: np.array([v], dtype=object if k == "decision" else None) for k, v in (
        ("stage", t), ("combined_z", float(z[-1])), ("boundary", float(crit[-1])), ("decision", "reject" if z[-1] >= crit[-1] else "retain"), ("p_overall", o["p_upper"]),
        ("estimate_mle", o["mle"]), ("estimate_mue", o["mue"]), ("ci_lo", o["ci_lo"]), ("ci_hi", o["ci_hi"]), ("level", level))})


def _column(x, name, n=None):
    """Numbers, NaN allowed; one value for all trials or one for each when n is given."""
    v = _numbers(x)
    if not v or any(map(math.isinf, v)):
        raise InvalidInputError(f"{name} must be numbers")
    if n is not None and len(v) not in (1, n):
        raise InvalidInputError(f"{name} must have one value, or one for each of the {n} first-stage values")
    return np.array(v * n if n is not None and len(v) == 1 else v)


def _stage_p(est, se):
    return _gs.scales(np.ones(len(est)), _ew.ew(_ew.DIV, est, se))[0]


@public()
def adaptive_inference(design, p1=None, p2=None, est1=None, se1=None, est2=None, se2=None, level=None, w1=None, rho=None, p=None):
    """Final inference after an adaptive design: p-values, lower confidence bounds and estimates.

    The overall and the repeated p-value, the exact and the repeated lower bound of the effect, and point estimates that stay valid whatever rule changed the second stage.

    Use it when an adaptive trial has ended, or its interim result is reported: the usual p-value, interval and estimate ignore the stopping rule and the data-driven second stage.

    Use something else for a group-sequential design without adaptation (:func:`gs_monitor`, :func:`gs_rci`) or for the interim decision (:func:`adaptive_analysis`).

    Parameters
    ----------
    design : SurvXAdaptiveDesign
        An inverse normal or Fisher design.
    p1, p2 : float or sequence of floats, optional
        Stage-wise p-values, one for each trial; `p2` is left out, or NaN, while the second stage is missing.
    est1, se1, est2, se2 : float or sequence of floats, optional
        Instead of the p-values: stage-wise estimates (positive is a benefit) and standard errors. They add the bounds and the estimates.
    level : float, optional
        Confidence level of the lower bounds (default 1 minus the level of the design); with `p` that of the two-sided interval (default 0.95). Without effect with `p1` and `p2`.
    w1 : float, optional
        First-stage weight of the adaptively weighted estimate (default: the weight of the design, sqrt(1/2) for Fisher's test); with estimates only.
    rho : float, optional
        First-stage weight of the fixed weighted estimate, fixed before the data (default `w1` squared); with estimates only.
    p : sequence of floats, optional
        Inverse normal design with more than two stages: the p-values up to the stopping stage, the only data argument then.

    Returns
    -------
    Table
        One row for each trial: ``stage``, ``decision``, ``p_value``, ``p_repeated`` and, with estimates, ``lower_bound``, ``lower_bound_repeated``, ``estimate_median_unbiased``,
        ``estimate_adaptive``, ``estimate_fixed``, ``estimate_ml``; NaN where a quantity does not exist. With `p` one row: ``stage``, ``combined_z``, ``boundary``, ``decision``,
        ``p_overall``, ``estimate_mle``, ``estimate_mue``, ``ci_lo``, ``ci_hi``, ``level``. :func:`adaptive_plot` draws the result with estimates.

    Raises
    ------
    InvalidInputError
        For data in both forms, arguments that do not belong to the number of stages, and the circular function, which has no combination statistic.

    Notes
    -----
    The overall p-value is that of the stage-wise ordering (Wassmer and Brannath 2016, eq. 8.1-8.2), the exact bound the effect at which it equals 1 - level (eq. 8.7-8.8), and the
    median unbiased estimate the bound at level 0.5. The repeated p-value and bound (eq. 8.3-8.5, 8.10) use the family of tests that keeps the ratios of the levels of the design; this
    choice is an extension. The adaptively weighted estimate is that of eq. 8.14. With more than two stages the combined statistic is a group-sequential one (sec. 8.4).

    Interpreting the result. The test rejects exactly when ``p_value`` is at most the level of the design, or the exact bound at the default level is positive. The repeated quantities
    are the only valid ones when the trial left its stopping rule. The maximum likelihood estimate may be biased.

    Assumptions: independent stages with normal estimates.

    References
    ----------
    Wassmer G, Brannath W (2016) Group Sequential and Confirmatory Adaptive Designs in Clinical Trials, ch. 8. Springer.

    All references: ``sx_references("adaptive_inference")``.

    See Also
    --------
    adaptive_design, adaptive_logrank, adaptive_plot

    Examples
    --------
    >>> import survx
    >>> d = survx.adaptive_design("fisher", alpha=0.025)
    >>> r = survx.adaptive_inference(d, p1=0.06, p2=0.03)
    >>> str(r["decision"][0]), round(float(r["p_value"][0]), 4)
    ('reject', 0.0138)
    """
    given = {k: v for k, v in locals().items() if v is not None and k != "design"}
    record = Record("adaptive_inference", given)
    _adaptive(design)
    K = _stages(design)
    if K > 2:
        wrong = [k for k in given if k not in ("level", "p")]
        if wrong:
            raise InvalidInputError(f"{', '.join(wrong)} belong{'s' if len(wrong) == 1 else ''} to a design with two stages: this design has {K} stages, give the stage-wise p-values in p")
        out = _inference_k(design, p, level)
        out._record = record
        return out
    if p is not None:
        raise InvalidInputError("p belongs to a design with more than two stages: give p1 and p2")
    s, r = design.settings, design.result
    if s["test"] == "circular":
        raise InvalidInputError("the circular conditional error function has no combination function, so no overall p-value of the stage-wise ordering, repeated p-value or confidence bound exists "
                                "for it (W&B ch. 8 treats combination tests); use the inverse normal or Fisher's test in adaptive_design()")
    by_p, by_est = (any(k in given for k in names) for names in (("p1", "p2"), ("est1", "se1", "est2", "se2")))
    if by_p == by_est:
        raise InvalidInputError("give the p-values (p1, p2) or the estimates (est1, se1, est2, se2), not both and not neither")
    if by_p:
        if w1 is not None or rho is not None:
            raise InvalidInputError("w1 and rho belong to the point estimates: give est1, se1, est2 and se2")
        if p1 is None:
            raise InvalidInputError("give p1 (the first-stage p-value)")
        p1 = _column(p1, "p1")
        n = len(p1)
        if not ((p1 > 0) & (p1 < 1)).all():
            raise InvalidInputError("p1 must be numbers in (0, 1)")
        p2 = np.full(n, NAN) if p2 is None else _column(p2, "p2", n)
        if ((p2 <= 0) | (p2 >= 1)).any():
            raise InvalidInputError("p2 must be numbers in (0, 1) (NaN while the second stage is missing)")
    else:
        if est1 is None or se1 is None:
            raise InvalidInputError("give est1 and se1 (the first-stage estimate and standard error)")
        est1 = _column(est1, "est1")
        n = len(est1)
        se1 = _column(se1, "se1", n)
        if np.isnan(est1).any() or not (se1 > 0).all():
            raise InvalidInputError("est1 must be numbers and se1 positive numbers")
        if (est2 is None) != (se2 is None):
            raise InvalidInputError("give both est2 and se2 or neither")
        est2, se2 = (np.full(n, NAN) if v is None else _column(v, k, n) for k, v in (("est2", est2), ("se2", se2)))
        both = ~np.isnan(est2)
        if (both == np.isnan(se2)).any() or (se2 <= 0).any():
            raise InvalidInputError("est2 and se2 must be given together, se2 positive")
        p1, p2 = _stage_p(est1, se1), np.where(both, _stage_p(np.where(both, est2, 0), np.where(both, se2, 1)), NAN)
        for k, v in (("1", p1), ("2", p2)):
            if ((v <= 0) | (v >= 1)).any():
                raise InvalidInputError(f"est{k} is too large for se{k}: the p-value of the stage is 0 or 1 in double precision")
    level = _ew.ew(_ew.COMPLEMENT, s["alpha"]) if level is None else _in_unit(level, "level")
    weight = w1 if w1 is not None else s["weight"] if s["test"] == "inverse_normal" else _ew.ew(_ew.SQRT, 0.5)
    if by_est:
        weight = _in_unit(weight, "w1")
        rho = _ew.ew(_ew.MUL, weight, weight) if rho is None else _in_unit(rho, "rho")
    shared = (TESTS[s["test"]], s["alpha"], r["alpha1"], s["futility"], s["weight"], s["grid"])
    stopped, second = (_ew.ew(_ew.LE, p1, r["alpha1"]) > 0) | (_ew.ew(_ew.GT, p1, s["futility"]) > 0), ~np.isnan(p2)
    if (stopped & second).any():
        warn("second-stage data are ignored for the trials that the first stage stops (p1 <= alpha1 or p1 > alpha0)")
    overall, rep1, rep2 = _gs.pvalues(*shared, p1, p2)
    value = np.where(stopped, p1, overall)
    known = ~np.isnan(value)
    reject = _ew.ew(_ew.LE, np.where(known, value, 1), s["alpha"]) > 0
    stage = np.where(stopped, 1.0, np.where(second, 2.0, NAN))
    out = {"stage": stage if np.isnan(stage).any() else stage.astype(np.int64), "decision": np.where(~known, "continue", np.where(reject, "reject", "retain")).astype(object), "p_value": value,
           "p_repeated": np.where(stopped | ~second, rep1, rep2)}
    attrs = {"level": level}
    if by_est:
        data = (est1, se1, est2, se2)
        exact, low1, low2 = _gs.lower_bounds(*shared, _ew.ew(_ew.COMPLEMENT, level), *data)
        ml, fixed, adaptive = _gs.estimates(est1, se1, np.where(both, est2, est1), np.where(both, se2, se1), weight, rho)
        out.update(lower_bound=exact, lower_bound_repeated=np.where(stopped | ~both, low1, low2), estimate_median_unbiased=_gs.lower_bounds(*shared, 0.5, *data)[0],
                   **{f"estimate_{k}": np.where(stopped, est1, np.where(both, v, NAN)) for k, v in (("adaptive", adaptive), ("fixed", fixed), ("ml", ml))})
        attrs["input"] = {"design": design, "est1": est1, "se1": se1, "est2": est2, "se2": se2}
    return Table(out, attrs, record)


@public()
def adaptive_logrank(lr, events, ratio=1, planned_events=None, weights=None, design=None, crit=None):
    """Stage-wise statistics of an adaptive survival trial.

    Turns the cumulative log-rank statistics of the analyses into independent stage-wise statistics and p-values, with the inverse normal statistic, the hazard ratio and its repeated
    confidence interval.

    Use it when a survival trial has an adaptive design: the log-rank statistic of all data to date is not independent of the earlier one, so it is no stage-wise statistic.

    Use something else when the trial is group-sequential and its events are as planned (:func:`gs_monitor` takes the cumulative statistics).

    Parameters
    ----------
    lr : float or sequence of floats
        Cumulative log-rank statistics of the analyses made (positive when the experimental group does better).
    events : float or sequence of floats
        Cumulative events of both groups at the same analyses, increasing.
    ratio : float or sequence of floats
        Experimental subjects per control subject, one number or one for each analysis.
    planned_events : sequence of floats, optional
        Planned cumulative events, from which the weights follow. One of `planned_events`, `weights` and `design` must be given.
    weights : sequence of floats, optional
        Weights of the inverse normal statistic, positive.
    design : SurvXAdaptiveDesign, optional
        An inverse normal design, whose weights and critical values are used.
    crit : sequence of floats, optional
        Critical values of the stages for the repeated interval, NaN for a stage without one. Default: those of `design`.

    Returns
    -------
    Table
        One row for each analysis: ``stage``, ``events``, ``lr``, ``z``, ``p``, ``weight``, ``z_combined``, ``hr``, ``hr_lower``, ``hr_upper`` (NaN without critical values), and ``est``,
        ``se``, the stage-wise estimate of minus the log hazard ratio for :func:`adaptive_inference`. :func:`adaptive_plot` draws it.

    Raises
    ------
    InvalidInputError
        For events that do not increase, and more analyses than the design has stages.

    Notes
    -----
    Z_k = (sqrt(d_k) LR_k - sqrt(d_(k-1)) LR_(k-1)) / sqrt(d_k - d_(k-1)) (Wassmer and Brannath 2016, eq. 9.1); the inverse normal statistic is eq. 9.2 with weights from the planned
    events (eq. 9.3), the hazard ratio eq. 9.5 and its interval eq. 9.7. The estimate of a single stage applies eq. 9.6 to the increment, an extension.

    Interpreting the result. ``z_combined`` is compared with the boundary of the inverse normal test. The interval is valid at every analysis after any change of the design.

    Assumptions: proportional hazards (:func:`ph_test`); the weights are fixed before the interim data are seen.

    References
    ----------
    Wassmer G, Brannath W (2016) Group Sequential and Confirmatory Adaptive Designs in Clinical Trials, ch. 9. Springer.

    All references: ``sx_references("adaptive_logrank")``.

    See Also
    --------
    adaptive_design, adaptive_analysis, adaptive_inference

    Examples
    --------
    >>> import survx
    >>> d = survx.adaptive_design("inverse_normal", alpha=0.025, alpha1=0.0102)
    >>> survx.adaptive_logrank([1.1, 2.4], [60, 160], design=d)["z"].round(3).tolist()
    [1.1, 2.184]
    """
    given = {k: v for k, v in locals().items() if v is not None and k != "design"}

    def finite(x, name):
        v = _numbers(x)
        if not v or not all(map(math.isfinite, v)):
            raise InvalidInputError(f"{name} must be finite numbers")
        return np.array(v)
    lr = finite(lr, "lr")
    K = len(lr)
    if K > 64:
        raise InvalidInputError("at most 64 analyses")
    events = finite(events, "events")
    if len(events) != K:
        raise InvalidInputError(f"events must have one value per analysis, like lr ({K})")
    if (events <= 0).any() or not increasing(events.tolist()):
        raise InvalidInputError("the cumulative events must be positive and events must increase from one analysis to the next")
    ratio = finite(ratio, "ratio")
    if (ratio <= 0).any() or len(ratio) not in (1, K):
        raise InvalidInputError("ratio must be positive numbers, one or one per analysis")
    ratio = np.repeat(ratio, K) if len(ratio) == 1 else ratio
    if sum(v is not None for v in (planned_events, weights, design)) != 1:
        raise InvalidInputError("give exactly one of planned_events, weights and design (the weights of the inverse normal statistic are fixed before the trial)")
    w, planned, limits = None, None, np.full(K, NAN)
    if design is not None:
        s, r, stages = _adaptive(design).settings, design.result, _stages(design)
        if s["test"] != "inverse_normal":
            raise InvalidInputError(f"the weights of this function belong to the inverse normal test: this design is a {LABEL[s['test']]} (built for the inverse normal test only); use the p column "
                                    "with adaptive_inference() or adaptive_analysis()")
        if K > stages:
            raise InvalidInputError(f"the design has {stages} stages but {K} analyses were given")
        w = np.array([s["weight"], _second(s["weight"])] if stages == 2 else s["weights"])[:K]
        limits = np.array([_ew.ew(_ew.QNORM_COMP, r["alpha1"]) if r["alpha1"] > 0 else NAN, r["crit"]] if stages == 2 else r["crit"])[:K]
    elif weights is not None:
        w = finite(weights, "weights")
        if len(w) != K or (w <= 0).any():
            raise InvalidInputError(f"weights must be {K} positive numbers (one per analysis)")
    else:
        planned = finite(planned_events, "planned_events")
        if len(planned) < K:
            raise InvalidInputError(f"planned_events must give the planned cumulative events of at least the {K} analyses made")
        if planned[0] <= 0 or not increasing(planned.tolist()):
            raise InvalidInputError("planned_events must be positive and increasing")
        planned = planned[:K]
    if crit is not None:
        v = _numbers(crit)
        if v is None or len(v) != K or any(math.isinf(k) or k <= 0 for k in v):
            raise InvalidInputError(f"crit must be {K} positive critical values (NaN for a stage without one)")
        limits = np.array(v)
    o = _gs.stage_statistics(lr, events, ratio, w, planned, limits)
    if w is None:
        w = _ew.ew(_ew.SQRT, _ew.ew(_ew.SUB, planned, np.concatenate([[0.0], planned[:-1]])))
    return Table({"stage": np.arange(1, K + 1), "events": events, "lr": lr, "z": o["z"], "p": o["p"], "weight": w, "z_combined": o["z_combined"], "hr": o["hr"], "hr_lower": o["lower"],
                  "hr_upper": o["upper"], "est": o["est"], "se": o["se"]}, record=Record("adaptive_logrank", given))


# ---------------------------------------------------------------------------------------------- adaptive_plot()
def _p_function(x, row):
    """The overall p-value against the effect: the lower bound at confidence 1 - gamma is the effect whose p-value is gamma (Wassmer and Brannath 2016, sec. 8.2.1, eq. 8.7-8.8), so
    the curve is the set of points (bound(gamma), gamma)."""
    given = x.attrs.get("input")
    if given is None:
        raise InvalidInputError("the p-value function needs the estimates: call adaptive_inference() with est1, se1 (and est2, se2), not with p-values")
    v = _numbers(row)
    if v is None or len(v) != 1 or not v[0].is_integer() or not 1 <= v[0] <= len(x):
        raise InvalidInputError(f"row must be one row number of x (1 to {len(x)})")
    i = int(v[0]) - 1
    data = [given[k][i:i + 1] for k in ("est1", "se1", "est2", "se2")]
    e1, s1, e2, s2 = (float(k[0]) for k in data)
    last = (e1, s1) if math.isnan(e2) else (e2, s2)
    low, median = float(x["lower_bound"][i]), float(x["estimate_median_unbiased"][i])
    anchor = [k for k in (0.0, low, median, last[0]) if math.isfinite(k)]
    room = _ew.ew(_ew.MUL, last[1], 1.5)
    a, b = _ew.ew(_ew.SUB, min(anchor), room), _ew.ew(_ew.ADD, max(anchor), room)
    s, r, level = given["design"].settings, given["design"].result, x.attrs["level"]
    gamma = np.array(sorted({*_ew.ew(_ew.EXP, _core.seq(_ew.ew(_ew.LOG, 1e-4), _ew.ew(_ew.LOG, 0.9999), 160)).tolist(), _ew.ew(_ew.COMPLEMENT, level), 0.5}))
    at = np.array([_gs.lower_bounds(TESTS[s["test"]], s["alpha"], r["alpha1"], s["futility"], s["weight"], s["grid"], g, *data)[0][0] for g in gamma.tolist()])
    ok = np.isfinite(at) & (at >= a) & (at <= b)
    if not ok.any():
        raise InvalidInputError("the p-value function cannot be drawn for this row: " + (
            "the second stage is not yet analysed (give est2 and se2 to adaptive_inference(), or use a trial that stopped at the first stage)" if math.isnan(e2) and not math.isfinite(low)
            else "the exact bound is not defined on the grid"))
    return {"x": at[ok], "y": gamma[ok]}, low, median, level


@figure(omit=("alpha",))
def adaptive_plot(x, d, row=1, grid=False):
    """Figure of the final analysis of an adaptive trial.

    Draws the overall p-value against the effect (:func:`adaptive_inference` with estimates), or the hazard ratios of the analyses with their repeated intervals
    (:func:`adaptive_logrank`).

    Use it when the result of an adaptive trial is to be shown.

    Use something else for the rejection region (``plot()`` of the design), the conditional power (``plot()`` of :func:`adaptive_analysis`) or a trial without adaptation
    (:func:`monitor_plot`).

    Parameters
    ----------
    x : Table
        The result of one of the two functions.
    row : int
        The trial to draw, counted from 1, for the p-value function; without effect for the hazard ratios.
    interval : bool
        The repeated intervals; without effect for the p-value function.
    reference : bool
        The line of no effect.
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
    Interpreting the result. The curve gives the one-sided p-value for each value of the effect; it meets 1 - level at the exact lower bound and 0.5 at the median unbiased estimate. An
    interval below 1 shows a benefit at that analysis.

    References
    ----------
    Wassmer G, Brannath W (2016) Group Sequential and Confirmatory Adaptive Designs in Clinical Trials, sec. 8.2 and 9.1. Springer.

    All references: ``sx_references("adaptive_plot")``.

    See Also
    --------
    adaptive_inference, adaptive_logrank

    Examples
    --------
    >>> import survx
    >>> d = survx.adaptive_design("inverse_normal", alpha=0.025, alpha1=0.0102)
    >>> f = survx.adaptive_plot(survx.adaptive_logrank([1.1, 2.4], [60, 160], design=d))  # doctest: +SKIP
    """
    has = lambda *k: isinstance(x, Table) and all(c in x for c in k)
    if has("stage", "decision", "p_value", "p_repeated"):
        v, low, median, level = _p_function(x, row)
        g = _ew.ew(_ew.COMPLEMENT, level)
        points = [(low, g, f"Exact lower bound (p = {short(g, 3)})", "s"), (median, 0.5, "Median unbiased estimate (p = 0.5)", "D")]
        points = [k for k in points if math.isfinite(k[0])]
        d.series(["Overall p-value", *(k[2] for k in points)], lty=["-"] + ["none"] * len(points))
        ax = panel(d, grid)
        d.reference_line(ax, x=0, label="No effect")
        d.line(ax, 0, v["x"], v["y"])
        for i, (a, b, _, shape) in enumerate(points, 1):
            d.marker[i] = d.marker[i] or shape
            d.line(ax, i, [a], [b], zorder=3)
        ax.set_ylim(-0.02, 1.02)
        d.texts(title="Overall p-value as a function of the effect", xlab="Treatment effect (the scale of the estimates)", ylab="Overall one-sided p-value for the effect",
                subtitle=f"Stage-wise ordering of the combination test; the exact {percent(level)} lower bound is where the curve crosses {short(g, 3)} and the median unbiased estimate where it "
                         "crosses 0.5")
        return Table(v)
    if not has("stage", "events", "lr", "z_combined", "hr", "hr_lower", "hr_upper"):
        raise InvalidInputError("x must be the result of adaptive_inference() (called with est1, se1, ...) or adaptive_logrank()")
    events, some = x["events"], not np.isnan(x["hr_lower"]).all()
    d.series(["Hazard ratio", *(["Repeated interval"] if some else [])], col=["#D55E00", "#0072B2"][:1 + int(some)], lty=["none", "-"][:1 + int(some)])
    ax = panel(d, grid)
    d.reference_line(ax, y=1, label="No effect (hazard ratio 1)")
    d.marker[0] = d.marker[0] or "o"
    d.line(ax, 0, events, x["hr"], zorder=3)
    if some:
        draw_intervals(d, ax, 1, events, x["hr_lower"], x["hr_upper"])
    ratio_axis(d, ax, [1], x["hr"], *((x["hr_lower"], x["hr_upper"]) if d.on("interval") else ()))
    _spread_out(ax, events)
    d.texts(title="Stage-wise hazard ratio of an adaptive survival trial", xlab="Cumulative events at the analysis", ylab="Hazard ratio (log scale)",
            subtitle="Hazard ratio from the cumulative log-rank statistic; " + ("bars: repeated confidence intervals of the weighted combination (valid for any data-dependent second stage); "
                                                                              if some else "no critical values given, so no intervals; ") + "below 1 favours the experimental group")
    return Table({"events": events, "hr": x["hr"], "hr_lower": x["hr_lower"], "hr_upper": x["hr_upper"]})
