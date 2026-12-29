"""separable_effects(): separable direct and indirect effects of a treatment with a competing event (r/R/zze-separable.R; core: separable.hpp). The layout
of the person-intervals, the models, estimates, weights and bootstrap samples are computed by the core."""
import datetime

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import _numbers, public
from ._errors import InvalidInputError, InvalidTypeError, check, warn
from ._formula import _absent, _all_vars, check_collinear, formula_text, model_frame, model_matrix, refuse_offset, terms_formula, x_levels
from ._html import STYLE, escape, html_table, image
from ._lib import lib
from ._plot._figure import figure
from ._references import BIB
from ._result import Result
from ._reval import Env, evaluate
from ._rlang import Call, FormulaError, Sym, deparse, parse_expression, parse_formula
from ._rng import resolve_seed
from ._rvalues import Char, Factor, as_factor, column_names, droplevels, length, level_text, row_na, take
from ._settings import Record
from ._validate import numeric_vector
from .adjusted_risk import _arms, _Columns, _Sample, _set_arm, _some, _summary
from .event import Event
from .references import _order
from .results import RList, Table

METHODS = ("gformula", "ipw_d", "ipw_y", "all")
ESTIMATORS = ("gformula", "ipw_d", "ipw_y")
FRAMES = ("risk", "effect", "curve")
NAMES = {"gformula": "parametric g-formula (Stensrud et al. 2020, eq. 10)", "ipw_d": "weighted, weights from the hazard of the competing event (eq. 11)",
         "ipw_y": "weighted, weights from the hazard of the event of interest (eq. 12)"}
SHORT = {"gformula": "g-formula", "ipw_d": "weighted (hazard of the competing event)", "ipw_y": "weighted (hazard of cause)"}
PAIRS = ((0, 0), (0, 1), (1, 0), (1, 1))                   # (a_Y, a_D): row 2 a_Y + a_D of the estimates of the core
# effect, contrast, first and second combination; the difference is the first minus the second
EFFECTS = (("total", "(1,1) vs (0,0)", 3, 0), ("direct (a_D = 0)", "(1,0) vs (0,0)", 2, 0), ("direct (a_D = 1)", "(1,1) vs (0,1)", 3, 1),
           ("indirect (a_Y = 0)", "(0,1) vs (0,0)", 1, 0), ("indirect (a_Y = 1)", "(1,1) vs (1,0)", 3, 2))
READ = ("total", "direct (a_D = 0)", "indirect (a_Y = 1)")
SPECIALS = {"strata": "the pooled logistic models have no strata; enter the variable as a covariate, factor() for a number",
            "cluster": "the intervals come from a bootstrap of the subjects", "frailty": "the pooled logistic models have no random effect",
            "tt": "for an effect that changes with time use an interaction with the interval index, for example trt:k"}
CHUNK = 25                                                 # bootstrap samples in one call of the core; an interrupt is possible between the calls
FAILED = {-5: "a hazard model has no event, or no subject without the event, among its rows (too few events of the cause or of the competing event in an arm)",
          -6: "a treatment arm has no subject",
          -8: 'one arm has no event of interest within the grid: "ipw_y" weights the events of the arm a_D, so that it has no estimate; use method = "ipw_d" or "gformula"',
          -7: "sensitivity: the hazard of the event of interest plus or minus t falls outside [0, 1] for some subjects and intervals; t is a difference of two probabilities "
              "(Stensrud et al. 2021, sec. 7.3) and must keep the adjusted hazard a probability: use a smaller t",
          -2: "the design of a model has a value that is not finite (check the covariates)"}


# ---------------------------------------------------------------------------------------------- formulas
def _terms(node, names, what):
    """The terms of one of the formulas; functions of the outcome models that have no meaning here are refused by name."""
    tt = terms_formula(node, specials=tuple(SPECIALS), data_names=names)
    refuse_offset(tt)
    used = [k for k in SPECIALS if tt.specials.get(k)]
    if used:
        raise FormulaError(f"{used[0]}() is not supported in {what} of separable_effects(): {SPECIALS[used[0]]}")
    return tt


def _sided(given, sides, message):
    try:
        node = parse_formula(given)
    except (FormulaError, InvalidTypeError):
        node = None
    if node is None or len(node.args) != sides:
        raise FormulaError(message)
    return node


def _joined(*labels):
    """The one-sided formula with the given term labels (stats::reformulate)."""
    return parse_formula("~ " + (" + ".join(v for part in labels for v in part) or "1"))


# ---------------------------------------------------------------------------------------------- person-intervals
def _expand(time, status, cause, breaks):
    """The person-interval rows: subject, interval, and the indicators of the event of interest, the competing event and censoring."""
    n, m = len(time), np.zeros(1, dtype=np.int32)
    empty = np.empty(1, dtype=np.int32)
    if lib.sc_sep_expand(n, time, status, cause, len(breaks), breaks, 0, *[empty] * 5, m) != 0:
        raise InvalidInputError("separable_effects(): times must be finite and not below 0, status a whole number >= 0")
    out = [np.empty(int(m[0]), dtype=np.int32) for _ in range(5)]
    check(lib.sc_sep_expand(n, time, status, cause, len(breaks), breaks, int(m[0]), *out, m), "person-interval rows")
    return RList(zip(("sub", "k", "y", "d", "c"), out))


def _design(node, rows, grid, treatment, levels, sizes, what):
    """The fitting rows and the two grids (treatment set to the first and to the second value) of a one-sided formula."""
    tt = terms_formula(node, data_names=rows.keys())
    try:
        mf = model_frame(tt, rows, na_action="pass")
        X, names, _, _ = model_matrix(mf.terms, mf)
    except (InvalidInputError, InvalidTypeError, FormulaError) as e:
        raise InvalidInputError(f"the {what} cannot be evaluated on the intervals with subjects at risk ({e}); a polynomial of degree 3 in time_terms needs at least 4 such intervals: "
                                "use ~ poly(k, 2) or ~ factor(k), with two intervals ~ k and with one ~ 1") from None
    check_collinear(X, names, f"terms of the {what}", skip=[j for j, v in enumerate(names) if v == "(Intercept)"])
    out, levels_x = [X], x_levels(mf.terms, mf)
    for v in levels:
        try:
            G, gn, _, _ = model_matrix(mf.terms, model_frame(mf.terms, _set_arm(grid, treatment, v, sizes), train=False, na_action="pass", xlev=levels_x))
        except (InvalidInputError, InvalidTypeError, FormulaError) as e:
            raise InvalidInputError(f"the {what} cannot be evaluated on the grid of intervals ({e}); with time_terms = ~ factor(k) every interval of breaks needs subjects at "
                                    "risk") from None
        if gn != names:
            raise InvalidInputError(f"the {what} cannot be evaluated on the grid of intervals; with time_terms = ~ factor(k) every interval of breaks needs subjects at risk")
        out.append(G)
    return [np.ascontiguousarray(v, dtype=np.float64) for v in out], names


class _Problem:
    """The arrays of the core for one data set."""

    def __init__(self, rows, n, nk, arm, hazard, censoring, treatment, method, w, sensitivity):
        none = [None, None, None]
        self.n, self.nk, self.w = n, nk, w
        self.sizes = hazard[0].shape[1], 0 if censoring is None else censoring[0].shape[1], 0 if treatment is None else treatment.shape[1]
        py, pc, pa = self.sizes
        self.code = 0 if method == "all" else METHODS.index(method) + 1
        self.first = (len(rows["k"]), n, nk, rows["sub"], rows["k"], rows["y"], rows["d"], rows["c"], arm, py, *hazard, py, *hazard, pc, *(censoring or none), pa, treatment)
        self.sensitivity = sensitivity
        self.shape = (3 if self.code == 0 else 1, 4, nk)

    def fit(self):
        py, pc, pa = self.sizes
        cif, it, largest = np.empty(self.shape), np.empty(3, dtype=np.int32), np.empty(3)
        self.coef = [np.empty(max(1, p)) for p in (py, py, pc, pa)]
        rc = lib.sc_sep_discrete(*self.first, self.w, self.code, cif.reshape(-1), *self.coef, it, largest, self.sensitivity)
        if rc != 0:
            raise InvalidInputError(FAILED.get(rc, f"internal error code {rc}"))
        return cif, largest

    def bootstrap(self, counts):
        """The estimates for each row of counts (how often every subject was drawn), without the samples in which a model could not be fitted."""
        nb = len(counts)
        cif, rcs, (cy, cd, cc, ca) = np.empty((nb, *self.shape)), np.empty(nb, dtype=np.int32), self.coef
        check(lib.sc_sep_boot(*self.first, self.w, self.code, self.sensitivity, cy, cd, cc if self.sizes[1] else None, ca if self.sizes[2] else None, nb,
                              np.ascontiguousarray(counts, dtype=np.int32), cif.reshape(-1), rcs), "separable_effects(): bootstrap")
        return cif[(rcs == 0) & np.isfinite(cif).all(axis=(1, 2, 3))]


def _subjects(d, y, columns, treatment, breaks, w):
    """Rows of a counting-process form: grouped by subject in the order of first appearance. Returns the rows in that order, the first row of each subject, its
    code on every row, the row in force at the start of each interval, the times, states and weights of the subjects."""
    if y.shape[1] < 3:
        raise FormulaError("with id, the response is Event(stop, status, entry = start): one row per interval (start, stop] of a subject")
    seen = {}
    code = np.array([seen.setdefault(level_text(v), len(seen)) for v in columns], dtype=np.int32)
    order = np.argsort(code, kind="stable")
    code, y = code[order], y[order]
    first = np.flatnonzero(np.concatenate([[True], code[1:] != code[:-1]]))
    last = np.concatenate([first[1:] - 1, [len(code) - 1]])
    status = _ew.ew(_ew.ROUND, y[:, 1]).astype(np.int32)
    if np.count_nonzero(np.delete(status, last)):
        raise InvalidInputError("with id, status must be 0 on every row of a subject except the last")
    row = np.empty(len(first) * (len(breaks) - 1), dtype=np.int32)
    rc = lib.sc_sep_cover(len(code), code, np.ascontiguousarray(y[:, 2]), np.ascontiguousarray(y[:, 0]), len(first), len(breaks), breaks, row)
    if rc == -3:
        raise InvalidInputError("with id, the rows of each subject must be contiguous intervals (start, stop] in time order, the first starting at 0")
    check(rc, "rows of the subjects")
    d = _Sample(d, order)
    if not _same(d[treatment], first, code):
        raise InvalidInputError("the treatment must be the same on every row of a subject (a baseline treatment)")
    if w is not None:
        w = w[order]
        if (w != w[first][code]).any():
            raise InvalidInputError("weights must be the same on every row of a subject")
        w = w[first]
    return d, first, code, row, np.ascontiguousarray(y[last, 0]), status[last], w


def _same(v, first, code):
    """Whether a column has one value on all rows of every subject."""
    v = v if isinstance(v, np.ndarray) and v.ndim == 1 else as_factor(v).codes
    return bool((v == v[first][code]).all())


def _bias(sensitivity, grid, k, m):
    """The sensitivity function t_k(l_k, a_y) on the grid, the values for a_y = 0 and then those for a_y = 1."""
    if not callable(sensitivity):
        return np.full(2 * m, float(sensitivity))
    out = []
    for a_y in (0, 1):
        v = sensitivity(k=k.copy(), a_y=a_y, data=grid)
        try:
            x = numeric_vector(v, "sensitivity")
        except (InvalidInputError, InvalidTypeError):
            x = None
        if x is None or len(x) != m or not np.isfinite(x).all():
            got = type(v).__name__ if x is None else f"{len(x)} values{'' if np.isfinite(x).all() else ' with missing or infinite ones'}"
            raise InvalidInputError(f"sensitivity(k, a_y, data) must return {m} finite numbers (one per row of data: subject and interval); a_y = {a_y} gave {got}")
        out.append(x)
    return np.concatenate(out)


# ---------------------------------------------------------------------------------------------- tables
def _tables(cif, boot, blocks, breaks, times, at, level):
    """The estimates at every end point of the grid and the effects at the times. cif: method, combination, interval; boot: samples first, or None."""
    est, eff, tk, missing = [], [], breaks[1:], lambda k: [np.full(k, np.nan)] * 3
    word = lambda v, k: np.full(k, v, dtype=object)
    for b, m in blocks:
        R = cif[b]
        for q, (ay, ad) in enumerate(PAIRS):
            se, lower, upper = missing(len(tk)) if boot is None else _summary(boot[:, b, q, :], level)
            est.append({"method": word(m, len(tk)), "a_y": np.full(len(tk), ay), "a_d": np.full(len(tk), ad), "time": tk, "risk": R[q], "se": se, "lower": lower, "upper": upper})
        for name, contrast, q1, q0 in EFFECTS:
            x, y = R[q1][at], R[q0][at]
            se, lower, upper = missing(len(at))
            low, high = lower, upper
            if boot is not None:
                bx, by = boot[:, b, q1][:, at], boot[:, b, q0][:, at]
                se, lower, upper = _summary(_ew.ew(_ew.SUB, bx, by), level)
                _, low, high = _summary(_ew.ew(_ew.LOGRATIO, bx, by), level, True)
                low, high = _ew.ew(_ew.EXP, low), _ew.ew(_ew.EXP, high)
            eff.append({"method": word(m, len(at)), "effect": word(name, len(at)), "contrast": word(contrast, len(at)), "time": times, "difference": _ew.ew(_ew.SUB, x, y), "se": se,
                        "lower": lower, "upper": upper, "ratio": _ew.ew(_ew.DIV, x, y), "ratio_lower": low, "ratio_upper": high})
    joined = lambda parts: Table({k: np.concatenate([p[k] for p in parts]) for k in parts[0]})
    return joined(est), joined(eff)


# ---------------------------------------------------------------------------------------------- the printed result
def _pair(e):
    return [f"({a}, {b})" for a, b in zip(e["a_y"], e["a_d"])]


def _lines(x, detail=False):
    num, g, c, lv, shown = _render.num, x.diagnostics, x.diagnostics.counts, _render.pct(x.level), x._has_intervals()
    time, percent, methods = lambda v: fmt.format_real(v), lambda v: num(_ew.ew(_ew.MUL, v, 100), 1)[0], x._methods()
    ci = lambda a, b, digits=2: _render.ci_text(a, b, digits) if shown else ["-"] * len(a)
    out = [f"Separable effects of {x.treatment} on cause {x.cause} with a competing event (all other causes)",
           f"  Treatment: {x.treatment} (a = 0: {x.levels[0]}, a = 1: {x.levels[1]})   subjects: {c['subjects']}   events within the grid: {c['event']} of interest, "
           f"{c['competing']} competing, {c['censored']} censored",
           f"  Grid: {len(x.breaks) - 1} intervals from 0 to {time(x.breaks[-1:])[0]}; hazards: pooled logistic on {x._hazard_text()}"]
    if x.method != "gformula":
        out.append("  Weighted estimators: " + ("randomised treatment (no treatment model, as in the sources)" if x.randomized else
                                                f"inverse probability of treatment weights, model {g.ps_formula} (extension, ADR-023)"))
    if g.sensitivity is not None:
        out.append("  Sensitivity analysis (Stensrud et al. 2021, sec. 7.3; ipw_y only): bias function t of dismissible condition (14) = "
                   + ("user function" if isinstance(g.sensitivity, str) else time([g.sensitivity])[0])
                   + "; the cross combinations use the hazard of arm a_Y plus (-1)^a_D t (corrected form of eq. (26), extension, ADR-024)")
    out += [f"  Intervals: percentile bootstrap, {x.ok} of {x.B} samples (models refitted in every sample)" if shown else "  Intervals: none (B = 0); use B = 200 or more", ""]
    risk = x.table("risk")
    for m in methods:
        e, f = _some(risk, risk["method"] == m), _some(x.effects, (x.effects["method"] == m) & (detail | np.isin(x.effects["effect"].astype(str), READ)))
        out += [f"Cumulative incidence of cause {x.cause}, {NAMES[m]}",
                *_render.table_lines({"time": time(e["time"]), "(a_Y, a_D)": _pair(e), "risk": num(e["risk"]), f"{lv} CI": ci(e["lower"], e["upper"], 3)}), "",
                "Effects (risk difference and risk ratio)",
                *_render.table_lines([("time", time(f["time"])), ("effect", f["effect"]), ("contrast", f["contrast"]), ("difference", num(f["difference"])),
                                      (f"{lv} CI", ci(f["lower"], f["upper"], 3)), ("ratio", num(f["ratio"], 2)), (f"{lv} CI ", ci(f["ratio_lower"], f["ratio_upper"]))]), ""]
    last = x.times[-1]
    own = (x.effects["method"] == methods[0]) & (x.effects["time"] == last)
    signed = {k: ("+" if v >= 0 else "") + percent(v) for k, v in zip(x.effects["effect"][own], x.effects["difference"][own])}
    out += ["Reading:",
            f"- At t = {time([last])[0]} the total effect is {signed['total']} percentage points = direct effect {signed['direct (a_D = 0)']} (through the component acting on cause "
            f"{x.cause}) + indirect effect {signed['indirect (a_Y = 1)']} (through the component acting on the competing event).",
            "- The indirect effect is the part of the effect that arises because the treatment changes the risk of the competing event."]
    if len(methods) > 1:
        r = [x.estimates["risk"][x.estimates["method"] == m] for m in methods]
        most = _core.reduce(_core.MAXABS, np.concatenate([_ew.ew(_ew.SUB, r[0], v) for v in r[1:]]), na_rm=True)
        out.append(f"- The estimators differ by at most {percent(most)} percentage points: "
                   + ("they agree, so the conclusion does not hinge on one set of models." if most < 0.02 else
                      "they rest on different models (hazard of the event of interest, of the competing event, censoring, treatment): check them."))
    if g.wmax or g.ps_range is not None:
        out += ["", "Weights:"]
        if g.wmax:
            out.append("  largest weight relative to the mean weight of its arm: " + ", ".join(f"{k} {num(v, 1)[0]}" for k, v in g.wmax.items()))
        if g.ps_range is not None:
            out.append(f"  predicted Pr({x.treatment} = {x.levels[1]} | L): {num(g.ps_range['min'])[0]} to {num(g.ps_range['max'])[0]}")
    if detail:
        out += ["", "Fitted models (pooled logistic; treatment model logistic):"]
        for k, title in (("y", f"hazard of cause {x.cause}"), ("d", "hazard of the competing event"), ("c", "censoring hazard"), ("a", "treatment model")):
            if x.coefficients[k] is not None:
                t = x.coefficients[k]
                out += [f"  {title}", *_render.table_lines({"term": t["term"], "coefficient": num(t["coefficient"], 4)}, 4)]
    out += ["", "Assumptions (Stensrud et al. 2020, sec. 5):",
            "- Dismissible component conditions: one component of the treatment acts on the event of interest only, the other on the competing event only (not testable in a two-arm "
            "study).",
            "- The two components exist at least as hypothetical treatments that could be given in the four combinations.",
            "- The covariates contain the common causes of treatment and the events and of the two events; positivity.",
            "- Correct pooled logistic models (hazards; for the weighted estimators also censoring and, unless randomised, treatment)."]
    if g.time_varying:
        out.append(f"- Time-varying covariates ({', '.join(g.time_varying)}): ipw_d assumes that the component acting on the competing event does not affect them, ipw_y that the "
                   "component acting on the event of interest does not affect them (Stensrud et al. 2021, sec. 7.1).")
    if len(g.empty):
        out.append(f"- No subject is followed in the interval(s) ending at {', '.join(time(g.empty))}: the estimates there extrapolate the time function.")
    return [*out, "", *_render.method_lines(x._method_keys())]


def _methods_text(x):
    g, ms = x.diagnostics, x._methods()
    return "<p>" + "".join([
        f"Separable effects (Stensrud et al. 2020; Stensrud et al. 2021) split the effect of {escape(x.treatment)} on the cumulative incidence of cause {x.cause} into a direct part, "
        "through a component A<sub>Y</sub> acting on the event of interest, and an indirect part, through a component A<sub>D</sub> acting on the competing event. Time was divided "
        f"into {len(x.breaks) - 1} intervals; discrete hazards were fitted by pooled logistic regression ({escape(x._hazard_text())}). ",
        "The parametric g-formula (Stensrud et al. 2020, eq. 10) combined the hazard of the event of interest under a<sub>Y</sub> with that of the competing event under "
        "a<sub>D</sub>, averaged over the covariates. " if "gformula" in ms else "",
        "The weighted estimators (Stensrud et al. 2020, eqs. 11 and 12) reweighted one arm by the ratio of the hazards of the competing event or of the event of interest and by inverse "
        "probability of censoring weights" + ("; the treatment was taken as randomised, as in the sources. " if x.randomized else
                                              "; inverse probability of treatment weights (Robins, Hernan and Brumback 2000) from the model "
                                              f"{escape(g.ps_formula)} were added (extension, ADR-023). ") if x.method != "gformula" else "",
        f"Time-varying covariates ({escape(', '.join(g.time_varying))}) entered the hazards with the value in force at the start of each interval (Stensrud et al. 2021, sec. 7.1). "
        if g.time_varying else "",
        "A sensitivity analysis of the dismissible condition (Stensrud et al. 2021, sec. 7.3) used the bias function t = "
        f"{'a user function' if isinstance(g.sensitivity, str) else fmt.format_real([g.sensitivity])[0]} in the corrected form of eq. (26) (extension, ADR-024). "
        if g.sensitivity is not None else "",
        f"Percentile intervals come from {x.ok} of {x.B} bootstrap samples in which every model was refitted (Efron and Tibshirani 1993)." if x._has_intervals() else
        "No bootstrap was run (B = 0), so no intervals are given."]) + "</p>"


# ---------------------------------------------------------------------------------------------- the class
class SurvXSeparable(Result):
    """The result of :func:`separable_effects`. Attributes: ``estimates`` (method, a_y, a_d, time, risk, se, lower, upper at every end point of the grid), ``effects``
    (method, effect, contrast, time, difference, se, lower, upper, ratio, ratio_lower, ratio_upper), ``coefficients`` (the models ``y``, ``d``, ``c``, ``a`` of the two
    hazards, of censoring and of the treatment: tables, or None), ``diagnostics`` (``wmax``, ``ps_range``, ``counts``, ``empty``, ``time_varying``, ``hazard_formula``,
    ``ps_formula``, ``sensitivity``), ``model_formula``, ``treatment``, ``levels`` (a = 0 first), ``cause``, ``method``, ``randomized``, ``breaks``, ``times``, ``B``, ``ok``
    (bootstrap samples that could be analysed), ``level`` and ``n``."""
    _r_class = "SurvXSeparable"
    _report_size = (9.0, 4.5)
    _slots = ("model_call", "settings", "model_formula", "treatment", "levels", "cause", "method", "randomized", "breaks", "times", "estimates", "effects", "coefficients", "diagnostics", "B",
              "ok", "level", "n")

    def _undefined_text(self, generic):
        return (f"{generic}() is not defined for the result of separable_effects(), which is an estimator or a table and not a regression model; "
                "use summary(), to_frame(), plot() and report()")

    def _methods(self):
        return list(dict.fromkeys(self.estimates["method"]))

    def _has_intervals(self):
        return self.B > 0 and bool(np.isfinite(self.estimates["lower"]).any())

    def _hazard_text(self):
        return self.diagnostics.hazard_formula[1:].strip()

    def _method_keys(self):
        return ["stensrud2020", "stensrud2021", *(["robins2000"] if self.method != "gformula" and not self.randomized else []), *(["efron1993"] if self.B else [])]

    def __repr__(self):
        return "\n".join(_lines(self))

    def summary(self):
        """The printed result with all five effects and the coefficients of the models, as text that is printed."""
        return SeparableSummary("\n".join(_lines(self, detail=True)))

    def table(self, what="risk"):
        """One of the tables as a :class:`Table`; see :meth:`to_frame`."""
        if not isinstance(what, str) or what not in FRAMES:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in FRAMES))
        if what == "effect":
            return self.effects
        return self.estimates if what == "curve" else Table(_some(self.estimates, np.isin(self.estimates["time"], self.times)))

    def to_frame(self, what="risk"):
        """A table of the result as a pandas data frame.

        what: "risk" (the four combinations at the requested times), "effect" (differences and ratios) or "curve" (the four combinations at every end point of the grid).
        """
        return self.table(what).to_frame()

    @figure(omit=("shade", "reference"))
    def plot(self, d, method=None):
        """The cumulative incidence under the four combinations of the treatment components with their pointwise bands, one panel per method.

        Parameters
        ----------
        method : str, list of str or None
            "gformula", "ipw_d" or "ipw_y", or several of them; None: every method of the result.
        interval : bool
            The pointwise confidence bands (where the result has intervals).
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            ``plot_data()`` has the curves.
        """
        have = self._methods()
        ms = have if method is None else [method] if isinstance(method, str) else list(method) if isinstance(method, (list, tuple, np.ndarray)) else [method]
        if not ms or not all(isinstance(m, str) and m in have for m in ms):
            raise InvalidInputError("method must be one or several of the methods of the result: " + ", ".join(f'"{m}"' for m in have))
        ms = list(dict.fromkeys(ms))
        e = _some(self.estimates, np.isin(self.estimates["method"].astype(str), ms))
        bands = d.on("interval") and bool(np.isfinite(e["lower"]).any())
        d.texts(xlab="Time", ylab=f"Cumulative incidence, cause {self.cause}",
                subtitle=f"Cumulative incidence of cause {self.cause} under the four treatment combinations (separable effects)" + (", pointwise intervals" if bands else "")
                + (f"; {SHORT[ms[0]]}" if len(ms) == 1 else ""))
        d.series([f"(a_Y, a_D) = ({a}, {b})" for a, b in PAIRS], col=["#0072B2", "#56B4E9", "#E69F00", "#D55E00"])          # blue: a_Y = 0, orange: a_Y = 1
        high = _core.reduce(_core.MAX, np.concatenate([e["risk"], *([e["upper"]] if bands else [])]), na_rm=True)
        zero = lambda v: np.concatenate([[0.0], v])
        for ax, m in zip(d.panels([SHORT[m] for m in ms] if len(ms) > 1 else (None,)), ms):
            for i, (a, b) in enumerate(PAIRS):
                own = (e["method"] == m) & (e["a_y"] == a) & (e["a_d"] == b)
                t, y, lower, upper = (zero(e[k][own]) for k in ("time", "risk", "lower", "upper"))
                if bands:
                    d.band(ax, i, t, lower, upper, step=True)
                d.step(ax, i, t, y)
            ax.set_xlim(0, float(self.breaks[-1]))
            ax.set_ylim(0, high * 1.04 if high > 0 else 1.0)                       # one scale, so that the methods can be compared
        return Table(e)

    # ---- report()
    def _report_page(self, width, height):
        from . import __version__
        num, r, c, time = _render.num, self.table("risk"), self.effects, lambda v: fmt.format_real(v)
        refs = sorted((BIB[k][1] for k in dict.fromkeys(self._method_keys())), key=_order)
        notes = ["Dismissible component conditions: A<sub>Y</sub> acts on the event of interest only and A<sub>D</sub> on the competing event only (not testable in a two-arm study).",
                 "The two components exist at least as hypothetical treatments that could be given in the four combinations.",
                 "The covariates contain the common causes of treatment and the events and of the two events; positivity.",
                 "Correct pooled logistic models (hazards; for the weighted estimators also censoring and, unless randomised, treatment)."]
        if self.diagnostics.time_varying:
            notes.append("With time-varying covariates: ipw_d assumes that A<sub>D</sub> does not affect them, ipw_y that A<sub>Y</sub> does not (Stensrud et al. 2021, sec. 7.1).")
        return "\n".join([
            "<!DOCTYPE html><html><head><meta charset='utf-8'><title>SurvX separable effects</title>", STYLE, "</head><body>", "<h1>Separable direct and indirect effects</h1>",
            f"<p>survx {__version__} (Python), {datetime.datetime.now():%Y-%m-%d %H:%M}</p>", "<h2>Summary</h2>", f"<pre>{escape(chr(10).join(_lines(self)))}</pre>",
            "<h2>Figure</h2>", image(self.plot, "cumulative incidence under the four combinations", width, height), "<h2>Cumulative incidence under the four combinations</h2>",
            html_table({"method": r["method"], "time": time(r["time"]), "(a_Y, a_D)": _pair(r), **{k: num(r[k]) for k in ("risk", "se", "lower", "upper")}}), "<h2>Effects</h2>",
            html_table({"method": c["method"], "time": time(c["time"]), "effect": c["effect"], "contrast": c["contrast"],
                        **{k: num(c[k]) for k in ("difference", "se", "lower", "upper", "ratio")}, "ratio lower": num(c["ratio_lower"]), "ratio upper": num(c["ratio_upper"])}),
            "<h2>Methods</h2>", _methods_text(self), "<div class='note'><p><b>Assumptions</b></p><ul>", *(f"<li>{v}</li>" for v in notes), "</ul></div>",
            "<h2>Code</h2>", f"<pre>{escape(self.model_call)}</pre>", "<h2>References</h2>", *(f"<p>{escape(v)}</p>" for v in refs), "</body></html>"])


class SeparableSummary(str):
    """The text of ``summary()``: printed as it is."""

    def __repr__(self):
        return str(self)


# ---------------------------------------------------------------------------------------------- the function
@public(method=METHODS)
def separable_effects(formula, data, treatment, breaks, times=None, cause=1, method="gformula", randomized=False, ps_formula=None, time_terms="~ poly(k, 3)", censoring=None, weights=None,
                      id=None, sensitivity=None, B=200, level=0.95, rng=None):
    """Separable direct and indirect effects of a treatment with a competing event.

    A treatment A that changes the risk of a competing event (death from other causes, say) changes the cumulative incidence of the event of interest also through it. The
    separable effects (Stensrud et al. 2020, 2021) split the total effect: the treatment is thought of as two components, A_Y acting on the event of interest only and A_D acting
    on the competing event only, and the cumulative incidence is estimated under the four combinations (a_Y, a_D) in discrete time. Changing a_Y alone gives the direct effect,
    changing a_D alone the indirect one.

    Use it when the question is how much of the effect on the event of interest works through the competing event. For the total effect alone use :func:`adjusted_risk`, or
    :func:`aj` by arm. If the components cannot be described as two real or hypothetical treatments, the separable effects are not defined.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ covariates"``; status 0 is censored, ``cause`` the event of interest, every other value the competing event. The covariates are the common causes of
        the two events (and of the treatment and the events). The treatment is added to the models (as 0/1 if it is a category or text); terms may contain it and the
        interval index ``k``, for example ``trt:k`` for an effect that changes with time.
    data : pandas or polars data frame, or dict of columns
        One row per subject (several with ``id``); rows with a missing value in a variable of the models are left out.
    treatment : str
        The name of the treatment, a column of data with exactly two values; the first level is the reference, a = 0.
    breaks : array-like
        The end points of the intervals of the grid, starting at 0; no default, since the estimates depend on them. An event at an end point belongs to the interval that ends
        there; a subject censored at an end point was followed through that interval. Follow-up beyond the last value is not used.
    times : array-like or None
        End points at which estimates and effects are printed; None: four of them spread over the grid. ``to_frame("curve")`` has all.
    cause : int
        The status of the event of interest.
    method : {"gformula", "ipw_d", "ipw_y", "all"}
        The parametric g-formula; the weighted estimator with weights from the hazard of the competing event; the one with weights from the hazard of the event of interest; the
        three side by side.
    randomized : bool
        True for a randomised treatment: the weighted estimators of the sources. False: with inverse probability of treatment weights in addition. Without effect for
        ``method="gformula"``.
    ps_formula : str or None
        The treatment model with ``randomized=False``, ``"treatment ~ covariates"``; None: the terms of the formula without the treatment and ``k``.
    time_terms : str
        The time function of the hazards, a one-sided formula in the interval index ``k``: the cubic polynomial of the source (at least 4 intervals), ``"~ factor(k)"`` for one
        intercept per interval, ``"~ 1"`` for a constant hazard.
    censoring : str or None
        The covariates of the censoring hazard of the weighted estimators, a one-sided formula (``time_terms`` are added); None: the terms of the hazard models.
    weights : array-like or None
        Frequency weights, one per row of data: a subject with weight 2 counts as two; with ``id`` the same on every row of a subject.
    id : str or None
        The name of the subject identifier, for covariates that change over the follow-up: data then has several rows per subject,
        ``"Event(stop, status, entry = start) ~ ..."``, with contiguous intervals from 0 and status 0 on every row but the last. Weighted estimators only.
    sensitivity : float, callable or None
        The bias t of a sensitivity analysis of the assumption behind ``"ipw_y"`` (Notes): one number, or a function ``(k, a_y, data)`` that returns t for every row of data (one
        row per subject and interval, a dict of arrays; a_y is 0 or 1).
    B : int
        Bootstrap samples, at least 20; 0: estimates only.
    level : float
        Confidence level.
    rng : int or numpy.random.Generator
        Source of the bootstrap samples, required with B > 0. The same number gives the draws of the R package with ``rng = "core"``.

    Returns
    -------
    SurvXSeparable
        With ``estimates`` and ``effects`` (tables), ``coefficients``, ``diagnostics``, ``print()``, ``summary()`` (all five effects, the fitted models), ``to_frame(what)``,
        ``plot()``, and :func:`report` for an HTML report.

    Notes
    -----
    Within an interval censoring comes first, then the competing event, then the event of interest. The discrete hazards are pooled logistic regressions on ``time_terms``, the
    treatment and the covariates. The g-formula averages over the subjects the cumulative incidence built from the hazard of the event of interest under a_Y and that of the
    competing event under a_D (Stensrud et al. 2020, eq. 10). The weighted estimators average the events of one arm, weighted by the inverse probability of remaining uncensored and
    by a ratio of the hazards of the competing event (eq. 11, arm a_Y) or of the event of interest (eq. 12, arm a_D). The estimators rest on different models: agreement is
    reassuring, disagreement points to a wrong model.

    Treatment weights (``randomized=False``) are an extension of the sources, checked by a simulation with known truth: without them the weighted estimators are biased when the
    treatment depends on the covariates. With a randomised treatment they cost a little precision.

    With ``id``, ``"ipw_d"`` assumes that A_D does not affect the time-varying covariates, ``"ipw_y"`` that A_Y does not (Stensrud et al. 2021, sec. 7.1). This is a statement about the
    mechanism and cannot be checked from the data. The treatment model uses the first row of each subject.

    Sensitivity: t is the difference between the hazards of the event of interest under a_D = 0 and a_D = 1 given a_Y, 0 when the assumption holds (sec. 7.3). Repeat the call over a
    range of values. A value that moves a hazard out of [0, 1] is refused. The weight has the sign that follows from the definition of t, not the one printed in the source.

    Intervals: percentiles of bootstrap samples of the subjects in which every model is fitted again; samples that cannot be fitted are skipped and counted.

    Interpretation: the risk is the cumulative incidence had everyone received component a_Y and component a_D; (0, 0) and (1, 1) are the two arms, the others are hypothetical. The
    total effect is the sum of one direct and one indirect effect. The assumptions: the components act on one event each (not testable in a two-arm study), no unmeasured common
    causes, positivity and correct models.

    Refused with a reason: ``offset()``, ``strata()``, ``cluster()``, ``frailty()``, ``tt()``, delayed entry without ``id``, data without a competing event, ``"ipw_y"`` with an arm without an
    event of interest. An arm without a competing event gives a warning.

    Validation: equal to the R package; agrees with an independent implementation, and a simulation with known truth shows no bias. No other package has these estimators.

    See Also
    --------
    adjusted_risk, aj, csc, report

    References
    ----------
    Stensrud, Young, Didelez, Robins and Hernan (2020), J Am Stat Assoc, doi:10.1080/01621459.2020.1765783. Stensrud, Hernan, Tchetgen Tchetgen, Robins, Didelez and Young (2021),
    Lifetime Data Anal 27:588. Robins, Hernan and Brumback (2000), Epidemiology 11:550. Efron and Tibshirani (1993), An Introduction to the Bootstrap. All:
    ``survx.sx_references("separable_effects")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(3)
    >>> n = 600
    >>> age, trt = r.normal(size=n), r.integers(0, 2, n)
    >>> def expit(v): return 1 / (1 + np.exp(-v))
    >>> d = r.geometric(expit(-3.2 + 0.5 * trt + 0.4 * age))                # month of the competing event: more often with treatment
    >>> y = r.geometric(expit(-3.0 - 0.6 * trt + 0.3 * age))                # month of the event of interest: less often
    >>> month = np.minimum(np.minimum(d, y), 24)
    >>> status = np.where(month < np.minimum(d, y), 0, np.where(d <= y, 2, 1))
    >>> data = {"time": month, "status": status, "trt": trt, "age": age}
    >>> x = survx.separable_effects("Event(time, status) ~ age", data, "trt", breaks=range(25), randomized=True, method="all", B=0)
    >>> e = x.effects
    >>> bool((e["difference"][e["effect"] == "direct (a_D = 0)"] < 0).all())  # fewer events of interest from the component acting on them
    True
    >>> b = survx.separable_effects("Event(time, status) ~ age", data, "trt", breaks=range(25), times=[12, 24], B=20, rng=1)
    >>> figure = b.plot()                                                    # doctest: +SKIP
    """
    node = _sided(formula, 2, "formula must be Event(time, status) ~ covariates")
    names = [str(k) for k in column_names(data)]
    if not isinstance(treatment, str) or treatment not in names:
        raise (InvalidInputError if isinstance(treatment, str) else InvalidTypeError)('treatment: the name of a column of data, for example treatment = "arm"')
    if breaks is None:
        raise InvalidInputError("breaks: give the end points of the intervals of the discrete-time grid, starting at 0, for example breaks = range(37) for monthly intervals over three "
                                "years (the estimates depend on the grid, so there is no default)")
    breaks = _numbers(breaks)
    if breaks is None or len(breaks) < 2 or not np.isfinite(breaks).all():
        raise InvalidInputError("breaks must be at least two finite numbers")
    breaks = np.array(breaks, dtype=np.float64)
    if not (breaks[1:] > breaks[:-1]).all():
        raise InvalidInputError("breaks must be strictly increasing")
    if breaks[0] != 0:
        raise InvalidInputError("breaks must start at 0 (the start of follow-up)")
    c = _numbers(cause)
    if c is None or len(c) != 1 or not np.isfinite(c[0]) or c[0] < 1 or c[0] != int(c[0]):
        raise InvalidInputError("cause must be a single whole number >= 1")
    cause = int(c[0])
    if randomized and ps_formula is not None:
        raise InvalidInputError("ps_formula is the treatment model of randomized = FALSE; a randomised treatment needs none")
    tnode = _sided(time_terms, 1, "time_terms must be a one-sided formula in k, for example ~ poly(k, 3)")
    if any(v != "k" for v in _all_vars(tnode.args[0])):
        raise FormulaError("time_terms must be a formula in the interval index k only, for example ~ poly(k, 3) or ~ factor(k)")
    ttime = _terms(tnode, ["k"], "time_terms")
    cnode = None if censoring is None else _sided(censoring, 1, "censoring must be a one-sided formula, for example ~ age + sex")
    if not 0 < level < 1:
        raise InvalidInputError("level must be between 0 and 1")
    B = int(B)
    if 0 < B < 20:
        raise InvalidInputError("B: use at least 20 bootstrap samples (200 or more for intervals)")
    seed = resolve_seed(rng) if B else None
    columns = _Columns(data)
    total = length(columns[names[0]])
    if weights is not None:
        w = numeric_vector(weights, "weights", allow_bool=True)
        if len(w) != total or not np.isfinite(w).all() or (w < 0).any():
            raise InvalidInputError("weights must be finite non-negative numbers, one per row of data")
        if not (w > 0).any():
            raise InvalidInputError("weights: at least one weight must be above 0")
    if id is not None and (not isinstance(id, str) or id not in names):
        raise (InvalidInputError if isinstance(id, str) else InvalidTypeError)('id: the name of the column of data that identifies the subjects, for example id = "patient"')
    if sensitivity is not None:
        if not callable(sensitivity):
            v = _numbers(sensitivity)
            if v is None or len(v) != 1 or not np.isfinite(v[0]):
                raise InvalidInputError("sensitivity must be NULL, one finite number (the bias t on the probability scale) or a function(k, a_y, data) returning t for every row of data")
            sensitivity = float(v[0])
        if method not in ("ipw_y", "all"):
            raise InvalidInputError("sensitivity applies to the weighted estimator with weights from the hazard of the event of interest (Stensrud et al. 2021, sec. 7.3, eq. (26)): "
                                    'use method = "ipw_y" or "all"')

    # ---- formulas and the rows with every variable known
    tt = _terms(node, [v for v in names if v != id], "formula")
    rhs = tt.term_labels
    outcome = _all_vars(node.args[0])
    if "k" in names and "k" in _all_vars(tt.rhs):
        raise InvalidInputError("the name k is the interval index of the grid; rename the column 'k' of data")
    others = [v for v in names if v != id and v not in outcome]
    tcens = None if cnode is None else _terms(cnode, others, "censoring")
    tps = None
    if ps_formula is not None:
        pnode = _sided(ps_formula, 2, "ps_formula must be a two-sided formula with the treatment on the left: treatment ~ covariates")
        if _all_vars(pnode.args[0]) != [treatment]:
            raise FormulaError("ps_formula must be a two-sided formula with the treatment on the left: treatment ~ covariates")
        if treatment in _all_vars(pnode.args[1]):
            raise FormulaError("ps_formula: the treatment cannot be a covariate of its own model")
        tps = _terms(pnode, others, "ps_formula")
        if "k" in _all_vars(tps.rhs):
            raise FormulaError("ps_formula: k is the interval index of the grid; the treatment model takes covariates at the start of follow-up only")
    used = [*outcome, *_all_vars(tt.rhs), treatment, *([id] if id is not None else []), *([] if tcens is None else _all_vars(tcens.rhs)), *([] if tps is None else _all_vars(tps.rhs))]
    used = [v for v in dict.fromkeys(used) if v != "k"]
    miss = [v for v in used if v not in names]
    if miss:
        raise InvalidInputError(f"data does not have the variables: {', '.join(miss)}")
    bad = np.any([np.asarray(row_na(columns[v]), dtype=bool) for v in used], axis=0)
    if bad.all():
        raise InvalidInputError("no complete rows in data")
    keep = np.flatnonzero(~bad)
    d = _Sample(columns, keep if bad.any() else None)
    # text as factors with the values of all subjects: the grids hold one treatment value, or other rows than the fit
    d = d.with_(**{v: as_factor(d[v]) for v in used if v != id and isinstance(d[v], Char)})
    w = None if weights is None else np.ascontiguousarray(w[keep])
    y = evaluate(node.args[0], Env(d))
    if not isinstance(y, Event):
        raise FormulaError("the left-hand side of the formula must be Event(time, status)")
    y = np.asarray(y.values, dtype=np.float64)
    if id is None and y.shape[1] >= 3:
        raise FormulaError("separable_effects() without id (one row per subject) does not support delayed entry (left truncation) yet; use cox(), csc() or parsurv(), or remove 'entry' "
                           "from Event()")

    # ---- subjects
    cover, varying = None, []
    if id is None:
        base, time, status, raw_rows = d, np.ascontiguousarray(y[:, 0]), _ew.ew(_ew.ROUND, y[:, 1]).astype(np.int32), keep
    else:
        key = d[id]
        key = key if isinstance(key, np.ndarray) else np.array(as_factor(key).levels, dtype=object)[as_factor(key).codes]
        d, first, code, cover, time, status, w = _subjects(d, y, key, treatment, breaks, w)
        base, raw_rows = _Sample(d, first), keep[d.rows]
        varying = [v for v in dict.fromkeys(_all_vars(tt.rhs)) if v not in ("k", treatment) and not _same(d[v], first, code)]
        if varying and method == "gformula":
            raise InvalidInputError(f"with covariates that change over follow-up ({', '.join(varying)}) the g-formula needs models of the covariate distribution (Stensrud et al. 2021, "
                                    'eq. (20)), which are not provided: use method = "ipw_y" or "ipw_d" (sec. 7.1)')
    n = len(time)
    if not (status == cause).any():
        raise InvalidInputError(f"cause {cause} does not occur in the data")
    if not ((status > 0) & (status != cause)).any():
        raise InvalidInputError(f"there is no competing event (status other than 0 and {cause}); separable effects need one: use adjusted_risk() for the total effect")
    a = base[treatment]
    levels = list(droplevels(a).levels) if isinstance(a, Factor) and not a.logical else list(as_factor(a).levels)
    if len(levels) != 2:
        raise InvalidInputError(f"the treatment must have exactly two values (it has {len(levels)}); the separable effects of the sources are defined for a binary treatment")
    arm = _arms(a, levels)

    # ---- the grid: person-interval rows, and one row per subject and interval
    nk, end = len(breaks) - 1, breaks[1:]
    rows = _expand(time, status, cause, breaks)
    if times is None:
        at = np.unique(_ew.ew(_ew.PMAX, _ew.ew(_ew.ROUND, _ew.ew(_ew.MUL, [0.25, 0.5, 0.75, 1.0], nk)), 1).astype(np.int64)) - 1
    else:                                                               # compared to 10 significant digits: 0.3 and 3 * 0.1 differ in the last one
        t = _numbers(times)
        place = {v: i for i, v in enumerate(_ew.ew(_ew.SIGNIF, end, 10).tolist())}
        at = [None] if t is None or not len(t) else [place.get(v) for v in np.atleast_1d(_ew.ew(_ew.SIGNIF, np.array(t, dtype=np.float64), 10)).tolist()]
        if None in at:
            raise InvalidInputError("times must be end points of the intervals (values of breaks after the first)")
        at = np.unique(np.array(at, dtype=np.int64))
    times = end[at]
    of_grid = np.repeat(np.arange(n), nk) if cover is None else cover
    of_rows = rows["sub"] if cover is None else cover[rows["sub"].astype(np.int64) * nk + rows["k"]]
    index = np.tile(np.arange(nk, dtype=np.float64), n)
    fitting, grid = _Sample(d, of_rows, {"k": rows["k"].astype(np.float64)}), _Sample(d, of_grid, {"k": index})
    # a treatment given as a factor or text enters the models as the 0/1 variable a: an interaction such as trt:k then has one column, not one for each value
    coded = levels
    if isinstance(a, Factor):
        coded = ["0", "1"]
        fitting, grid = fitting.with_(**{treatment: arm[rows["sub"]].astype(np.float64)}), grid.with_(**{treatment: np.repeat(arm, nk).astype(np.float64)})
    hz = _joined(ttime.term_labels, [deparse(Sym(treatment))], rhs)
    hazard, terms_h = _design(hz, fitting, grid, treatment, coded, n * nk, "hazard models")
    cens = terms_c = Xa = terms_a = psf = P = None
    if method != "gformula" and rows["c"].any():
        cens, terms_c = (hazard, terms_h) if tcens is None else _design(_joined(ttime.term_labels, tcens.term_labels), fitting, grid, treatment, coded, n * nk, "censoring model")
    if method != "gformula" and not randomized:
        if tps is None:
            own = [v for v in rhs if not {treatment, "k", *varying} & set(_all_vars(parse_expression(v)))]
            psf = f"{deparse(Sym(treatment))} ~ {' + '.join(own) or '1'}"
            tps = terms_formula(parse_formula(psf))
        else:
            psf = formula_text(tps)
        tp = terms_formula(Call("~", [tps.rhs]))
        mf = model_frame(tp, base, na_action="pass")
        Xa, terms_a, _, _ = model_matrix(mf.terms, mf)
        check_collinear(Xa, terms_a, "terms of the treatment model", skip=[j for j, v in enumerate(terms_a) if v == "(Intercept)"])
        Xa, P = np.ascontiguousarray(Xa, dtype=np.float64), np.empty(2 * n)
        check(lib.sc_mlogit(n, Xa.shape[1], Xa, arm, 2, P, np.zeros(1, dtype=np.int32), w), "treatment model")
    bias = None
    if sensitivity is not None:
        raw = {v: np.asarray(data[v])[raw_rows[of_grid]] for v in column_names(data)} if callable(sensitivity) else None
        if raw is not None:
            raw["k"] = index.copy()
        bias = _bias(sensitivity, raw, index, n * nk)
    core = _Problem(rows, n, nk, arm, hazard, cens, Xa, method, w, bias)
    cif, largest = core.fit()
    shown = list(ESTIMATORS) if method == "all" else [method]
    blocks = [(i, m) for i, m in enumerate(shown) if m != "gformula" or not varying]        # time-varying covariates: weighted estimators only

    # ---- bootstrap: a subject drawn m times enters with the frequency weight m
    boot, ok = None, 0
    if B:
        draws, parts = _core.resample(n, B, seed), []
        for s in range(0, B, CHUNK):
            counts = np.zeros((len(draws[s:s + CHUNK]), n), dtype=np.int32)
            for row, draw in zip(counts, draws[s:s + CHUNK]):
                who, often = np.unique(draw, return_counts=True)
                row[who] = often
            parts.append(core.bootstrap(counts))
        boot = np.concatenate(parts)
        ok = len(boot)
        if ok < max(10, B // 2):
            warn(f"only {ok} of {B} bootstrap samples could be fitted; no intervals")
            boot = None
    estimates, effects = _tables(cif, boot, blocks, breaks, times, at, float(level))

    # ---- diagnostics and warnings on problems that can be checked
    empty = np.flatnonzero(~np.isin(np.arange(nk), rows["k"]))
    if len(empty):
        warn(f"no subject is followed in {len(empty)} interval(s) of the grid (from {fmt.format_real(breaks[empty[:1]], trim=True)[0]}); the estimates there extrapolate time_terms: end "
             "breaks at the last follow-up time")
    for kind, what in (("y", "the event of interest"), ("d", "the competing event")):
        have = set(arm[rows["sub"][rows[kind] == 1]].tolist())
        for g in {0, 1} - have:
            warn(f"no subject with {treatment} = {levels[g]} has {what} within the grid: its hazard is estimated as 0 there, and the effects that rest on it cannot be estimated from "
                 "these data")
    ps_range = None
    if P is not None:
        p1 = P.reshape(n, 2)[:, 1]
        ps_range = RList(min=float(_core.reduce(_core.MIN, p1)), max=float(_core.reduce(_core.MAX, p1)))
        if ps_range["min"] < 0.025 or ps_range["max"] > 0.975:
            warn(f"some predicted treatment probabilities are near 0 or 1 ({_render.num(ps_range['min'])[0]} to {_render.num(ps_range['max'])[0]}): positivity is doubtful and the weighted "
                 'estimators are unstable; compare with method = "gformula"')
    wmax = RList((m, float(largest[ESTIMATORS.index(m)])) for _, m in blocks if m != "gformula")
    if any(not v <= 50 for v in wmax.values()):
        warn(f"the largest weight of a weighted estimator is {_render.num(max(wmax.values()), 1)[0]} times the mean weight of its arm; the estimate rests on few subjects (compare with "
             'method = "gformula")')
    fitted = lambda terms, v: None if terms is None else Table({"term": np.array(terms, dtype=object), "coefficient": v})
    cy, cd, cc, ca = core.coef
    coefficients = RList(y=fitted(terms_h, cy), d=fitted(terms_h, cd), c=fitted(terms_c, cc), a=fitted(terms_a, ca))
    seen = time <= breaks[-1]
    counts = RList(subjects=n, event=int(np.count_nonzero((status == cause) & seen)), competing=int(np.count_nonzero((status > 0) & (status != cause) & seen)),
                   censored=int(np.count_nonzero(rows["c"])), rows=len(rows["k"]))
    diagnostics = RList(wmax=wmax, ps_range=ps_range, counts=counts, empty=end[empty], time_varying=varying, hazard_formula=f"~{deparse(hz.args[0])}", ps_formula=psf,
                        sensitivity=None if sensitivity is None else "function" if callable(sensitivity) else sensitivity)
    text = formula_text(tt)
    given = dict(formula=text, treatment=treatment, breaks=breaks, times=times, cause=cause, method=method, randomized=bool(randomized), ps_formula=psf, time_terms=time_terms,
                 censoring=censoring, id=id, sensitivity=diagnostics.sensitivity, B=B, level=float(level))
    record = Record("separable_effects", given, removed=int(np.count_nonzero(bad)), seed=seed, seed_from=None if not B else "generator" if isinstance(rng, np.random.Generator) else "user")
    call = [repr(text), "data", repr(treatment), f"breaks={breaks.tolist()}", f"times={times.tolist()}", *(f"{k}={v!r}" for k, v, same in (
        ("cause", cause, cause == 1), ("method", method, method == "gformula"), ("randomized", bool(randomized), not randomized), ("ps_formula", ps_formula, ps_formula is None),
        ("time_terms", time_terms, time_terms == "~ poly(k, 3)"), ("censoring", censoring, censoring is None), ("id", id, id is None), ("B", B, B == 200),
        ("level", float(level), level == 0.95), ("rng", rng, not B or not isinstance(rng, int))) if not same)]
    if weights is not None:
        call.append("weights=...")
    if sensitivity is not None:
        call.append("sensitivity=..." if callable(sensitivity) else f"sensitivity={sensitivity!r}")
    return SurvXSeparable(model_call=f"separable_effects({', '.join(call)})", settings=record, _record=record, model_formula=text, treatment=treatment, levels=levels, cause=cause, method=method,
                          randomized=bool(randomized), breaks=breaks, times=times, estimates=estimates, effects=effects, coefficients=coefficients, diagnostics=diagnostics, B=B, ok=ok,
                          level=float(level), n=n)
