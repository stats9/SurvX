"""turnbull(): the non-parametric estimate of the survival function for interval-censored times (r/R/turnbull.R)."""
import math
import textwrap

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, check, warn
from ._formula import model_frame, refuse_offset, terms_formula
from ._lib import lib
from ._plot._curves import group_names, percent_text
from ._plot._figure import figure
from ._result import Result
from ._reval import Env
from ._rlang import FormulaError, parse_formula
from ._rvalues import Factor, as_factor, droplevels, interaction
from .event import Interval
from .nonparametric import _call_text, _Draws, _record
from .results import FitSummary, Table

TOO_FEW = 10                         # bootstrap values below which no limit is given


class NPMLE:
    """The estimate of one group: the innermost intervals (left, right), their probabilities, the algorithm (loglik, kkt, iterations, converged) and
    the data (L, R)."""
    __slots__ = ("left", "right", "probability", "first", "last", "loglik", "kkt", "iterations", "converged", "L", "R")

    def __init__(self, L, R, max_iter, tol):
        n = len(L)
        J, lo, hi, mass = np.zeros(1, dtype=np.int32), np.empty(n), np.empty(n), np.empty(n)
        a, b, info, count = np.empty(n, dtype=np.int32), np.empty(n, dtype=np.int32), np.zeros(2), np.zeros(2, dtype=np.int32)
        check(lib.sc_turnbull(n, L, R, None, max_iter, tol, J, lo, hi, mass, a, b, info, count), "Turnbull estimate")
        J = int(J[0])
        self.left, self.right, self.probability, self.first, self.last = lo[:J].copy(), hi[:J].copy(), mass[:J].copy(), a, b
        self.loglik, self.kkt, self.iterations, self.converged = float(info[0]), float(info[1]), int(count[0]), bool(count[1])
        self.L, self.R = L, R

    def survival(self, times):
        """P(T > t) with the probability of an innermost interval spread evenly over it, and the limits over all ways to spread it."""
        out = [np.empty(len(times)) for _ in range(3)]
        check(lib.sc_tb_surv(len(self.left), self.left, self.right, self.probability, len(times), times, 0, *out), "Turnbull survival")
        return out

    def steps(self):
        """The curve as a line through (time, survival): at every end of an interval the limit from the left and the value."""
        J = len(self.left)
        t, s, m = np.empty(4 * J + 2), np.empty(4 * J + 2), np.zeros(1, dtype=np.int32)
        check(lib.sc_tb_steps(J, self.left, self.right, self.probability, t, s, m), "Turnbull curve")
        return t[:int(m[0])].copy(), s[:int(m[0])].copy()


def _test(L, R, g, max_iter, tol):
    """The log-rank test with the scores of Finkelstein (1986) and the permutational variance (Fay and Shaw 2010)."""
    G = len(g.levels)
    stat, df, p, size, U, sd = np.zeros(1), np.zeros(1, dtype=np.int32), np.zeros(1), np.empty(G), np.empty(G), np.empty(G)
    check(lib.sc_tb_test(len(L), L, R, g.codes, G, max_iter, tol, stat, df, p, size, U, sd), "Turnbull test")
    return {"statistic": float(stat[0]), "df": int(df[0]), "p.value": float(p[0]),
            "table": Table({"group": np.array(g.levels, dtype=object), "n": size.astype(np.int64), "score": U, "sd": sd})}


class TurnbullFit(Result):
    """The result of :func:`turnbull`. Attributes: ``groups`` (their names; "all" without groups), ``variable`` (the name of the grouping variable),
    ``fits`` (a dict with one estimate per group: left, right, probability, loglik, kkt, iterations, converged), ``times`` (the grid of the bootstrap),
    ``boot`` (a dict with one B x times array of survival curves per group, or None), ``B``, ``level``, ``test`` (statistic, df, p.value and table, or None)
    and ``n``."""
    _r_class = "TurnbullFit"
    _slots = ("settings", "model_call", "groups", "variable", "fits", "times", "boot", "B", "level", "test", "n", "print_times")

    def _undefined_text(self, generic):
        if generic == "simulate":
            return "simulate() is not defined for a Turnbull estimate: the distribution inside its intervals is not identified; use parsurv() with Interval()"
        return (f"{generic}() is not defined for the result of turnbull(), which is an estimator or a table and not a regression model; "
                "use summary(), predict(), to_frame() and plot()")

    def _method_keys(self):
        return ["turnbull1976", "peto1973", "wellner_zhan1997", "groeneboom_wellner1992", "jongbloed1998", "gentleman_geyer1994",
                *(["finkelstein1986", "fay_shaw2010"] if self.test is not None else []), *(["efron1993"] if self.B > 0 else [])]

    def _survival_table(self, times, boot=None, grid=None):
        boot, grid, parts = self.boot if boot is None else boot, self.times if grid is None else grid, []
        n = len(times)
        for g in self.groups:
            est, low, high = self.fits[g].survival(times)
            lower, upper = np.full(n, math.nan), np.full(n, math.nan)
            if boot is not None:
                check(lib.sc_grid_boot_limits(len(grid), grid, len(boot[g]), boot[g].reshape(-1), n, times, self.level, TOO_FEW, lower, upper), "Turnbull bootstrap limits")
            parts.append((np.full(n, g, dtype=object), times, est, lower, upper, low, high))
        return Table({k: np.concatenate(v) for k, v in zip(("group", "time", "survival", "lower", "upper", "bound_low", "bound_high"), zip(*parts))})

    def _medians(self):
        """The time at which the curve of every group comes to 0.5, with bootstrap limits."""
        out = []
        for g in self.groups:
            t, s = self.fits[g].steps()
            m, lower, upper = np.zeros(1), np.full(1, math.nan), np.full(1, math.nan)
            check(lib.sc_tb_quantile(len(t), t, s, 0.5, m), "Turnbull quantile")
            if self.boot is not None:
                check(lib.sc_tb_median_limits(len(self.times), self.times, len(self.boot[g]), self.boot[g].reshape(-1), self.level, lower, upper), "Turnbull median")
            out.append((float(m[0]), float(lower[0]), float(upper[0])))
        return out

    def _lines(self, detail=False):
        fits, grouped = list(self.fits.values()), self.variable != ""
        L, R = np.concatenate([f.L for f in fits]), np.concatenate([f.R for f in fits])
        right = ~np.isfinite(R)
        exact, left = ~right & (L == R), ~right & (L != R) & (L == 0)
        kinds = [np.count_nonzero(v) for v in (~right & ~exact & ~left, left, right, exact)]
        out = ["Turnbull non-parametric estimate (NPMLE) of the survival function, interval-censored data",
               "  Subjects: {}   interval-censored: {}   left-censored: {}   right-censored: {}   exact: {}".format(len(L), *kinds)]
        if grouped:
            out.append(f"  Groups ({self.variable}): " + ", ".join(f"{g} (n = {len(f.L)})" for g, f in self.fits.items()))
        t = self._survival_table(self.print_times)
        shown = {"group": t["group"]} if grouped else {}
        shown.update({"time": _render.num(t["time"]), "survival": _render.num(t["survival"])})
        ci = f"{_render.pct(self.level)} CI"
        if self.boot is not None:
            shown[f"{ci} (bootstrap, B = {self.B})"] = [c if math.isfinite(v) else "-" for c, v in zip(_render.ci_text(t["lower"], t["upper"], 3), t["lower"])]
        width = _ew.ew(_ew.SUB, t["bound_high"], t["bound_low"])
        shown["identified range"] = ["exact" if abs(w) < 1e-10 else c for w, c in zip(width, _render.ci_text(t["bound_low"], t["bound_high"], 3))]
        out += ["", "Survival probability", *_render.table_lines(shown), ""]
        medians = [(f"{g}: " if grouped else "") + (_render.num(m, 2)[0] if math.isfinite(m) else "not reached")
                   + (f" ({ci} {_render.ci_text(a, b, 2)[0]})" if math.isfinite(a) else "") for g, (m, a, b) in zip(self.groups, self._medians())]
        out.append("Median time to the event: " + "; ".join(medians))
        if self.test is not None:
            ts, tb = self.test, self.test["table"]
            out += ["", "Test of equal survival (logrank scores for interval-censored data, Finkelstein 1986;", "permutational variance, Fay & Shaw 2010):",
                    f"  chi-square = {_render.num(ts['statistic'], 2)[0]} on {ts['df']} df, p = {_render.pval(ts['p.value'])[0]}"]
            if ts["p.value"] < 0.05:
                first, last = (tb["group"][i(tb["score"])] for i in (np.nanargmax, np.nanargmin))
                out.append(f"  Reading: the survival curves differ; events happen earliest in {self.variable} = {first} and latest in {self.variable} = {last}.")
            else:
                out.append("  Reading: no evidence that the survival curves differ.")
            if detail:
                out += _render.table_lines({"group": tb["group"], "n": tb["n"], "score": _render.num(tb["score"], 2), "sd": _render.num(tb["sd"], 2)}, 4)
        places = np.count_nonzero(np.concatenate([f.probability > 0 for f in fits]))
        wide = np.count_nonzero(np.concatenate([(f.probability > 0) & (f.left < f.right) for f in fits]))
        note = (f"Note: the NPMLE puts its probability on {places} innermost (Turnbull) intervals or exact times; within the {wide} intervals of positive length "
                "the data do not say how the probability is spread (the 'identified range' column), and the curve is drawn linearly there.")
        out += ["", *textwrap.wrap(note, 99, break_long_words=False, break_on_hyphens=False)]
        gap = _core.reduce(_core.MAX, [f.kkt for f in fits])
        out.append(f"Algorithm: EM-ICM hybrid, {'converged' if all(f.converged for f in fits) else 'NOT converged'} ({', '.join(str(f.iterations) for f in fits)} iterations; "
                   f"Kuhn-Tucker gap {fmt.format_real([_ew.ew(_ew.SIGNIF, gap, 2)])[0]}).")
        if detail:
            for g, f in self.fits.items():
                k = f.probability > 0
                a, b = _render.num(f.left[k]), _render.num(f.right[k])
                out += ["", f"Innermost intervals{f' ({g})' if grouped else ''} and their probabilities:",
                        *_render.table_lines({"interval": [x if same else f"({x}, {y}]" for x, y, same in zip(a, b, f.left[k] == f.right[k])],
                                              "probability": _render.num(f.probability[k], 4)}, 4)]
        return [*out, "", *_render.method_lines(self._method_keys())]

    def __repr__(self):
        return "\n".join(self._lines())

    @public()
    def summary(self):
        """The printed report with the scores of the test and the innermost intervals; ``coef()`` and ``to_frame()`` give the survival on the grid."""
        return FitSummary(model_call=self.model_call, coefficients=self._survival_table(self.times), tables={}, text=self._lines(True))

    @public()
    def predict(self, times):
        """Survival at the given times: group, time, survival, the bootstrap limits lower and upper, and the identified range (identified_low, identified_high)."""
        times, boot, grid = np.atleast_1d(np.asarray(times, dtype=np.float64)), self.boot, self.times
        if boot is not None and not np.isin(times, grid).all():          # the bootstrap curves at the new times, interpolated linearly on the grid
            grid, boot = np.unique(np.r_[self.times, times]), {}
            for g, curves in self.boot.items():
                out = np.empty(len(curves) * len(grid))
                check(lib.sc_approx_rows(len(curves), len(self.times), self.times, curves.reshape(-1), len(grid), grid, out), "interpolation")
                boot[g] = out.reshape(len(curves), len(grid))
        names = {"bound_low": "identified_low", "bound_high": "identified_high"}
        return Table({names.get(k, k): v for k, v in self._survival_table(times, boot, grid).to_dict().items() if k != "group" or self.variable})

    def _table(self, what):
        if what == "survival":
            return self._survival_table(self.times)
        if what == "intervals":
            f = self.fits
            return Table({"group": np.array([g for g in f for _ in f[g].left], dtype=object), **{k: np.concatenate([getattr(v, k) for v in f.values()])
                                                                                                  for k in ("left", "right", "probability")}})
        if self.test is None:
            return None
        t = self.test["table"]
        return Table({**t.to_dict(), **{k: np.full(len(t), self.test[k]) for k in ("statistic", "df", "p.value")}})

    @public(what=("survival", "intervals", "test"))
    def to_frame(self, what="survival"):
        """A pandas data frame of the survival on the grid, of the innermost intervals with their probabilities, or of the test (None without one)."""
        table = self._table(what)
        return None if table is None else table.to_frame()

    @figure(omit=("interval", "reference", "shade"))
    def plot(self, d, conf_int=None, labels=None):
        """The survival curves, linear inside the innermost intervals, where the data do not say how the probability is spread.

        Parameters
        ----------
        conf_int : bool or None
            Pointwise bootstrap intervals as shaded bands; None: when the fit has bootstrap curves.
        labels : dict, list of str or None
            Names of the groups.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        if conf_int is not None and not isinstance(conf_int, (bool, np.bool_)):
            raise InvalidTypeError("conf_int must be True, False or None")
        interval = self.boot is not None and conf_int is not False
        names = group_names(labels, self.groups)
        d.o["interval"] = interval
        d.texts(xlab="Time", ylab="Survival probability", subtitle="Turnbull estimate of the survival function (interval-censored data)"
                + (f", {percent_text(self.level)} pointwise bootstrap intervals" if interval else ""))
        d.series(names if labels is not None or not self.variable else [f"{self.variable} = {g}" for g in names])
        ax, = d.panels()
        parts, end = [], 0.0
        for i, g in enumerate(self.groups):
            t, s = self.fits[g].steps()
            if interval:
                boot, m = self.boot[g], len(self.times)
                lower, upper = np.empty(m), np.empty(m)
                check(lib.sc_column_limits(len(boot), m, boot.reshape(-1), self.level, TOO_FEW, lower, upper), "bootstrap limits")
                d.band(ax, i, self.times, lower, upper)
            d.line(ax, i, t, s)
            end = max(end, t[-1])
            parts.append((np.full(len(t), g, dtype=object), t, s))
        ax.set_xlim(0, 1.02 * end)
        ax.set_ylim(0, 1.02)
        return Table({k: np.concatenate(v) for k, v in zip(("group", "time", "survival"), zip(*parts))})


@public()
def turnbull(formula, data, times=None, B=200, level=0.95, test=True, rng=None, max_iter=100000, tol=1e-10):
    """Non-parametric survival curves for interval-censored times (Turnbull 1976), with bootstrap limits, medians and a test of equal survival.

    The counterpart of :func:`km` when the event is only known to have happened between two visits; with exact and right-censored times it is the
    Kaplan-Meier estimate.

    Parameters
    ----------
    formula : str
        ``"Interval(left, right) ~ 1"`` for one curve or ``"Interval(left, right) ~ group"`` for one per group; several variables on the right give one
        curve per combination.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value are removed, and rows with left = 0 and right = inf, which hold no information.
    times : array-like or None
        Times of the printed table; None: about five round times over the follow-up.
    B : int
        Bootstrap samples of the subjects within the groups for the limits; 0 for none.
    level : float
        Confidence level.
    test : bool
        With groups, the log-rank test for interval-censored data (Finkelstein 1986; Fay and Shaw 2010).
    rng : int or numpy.random.Generator
        Required when ``B`` is above 0. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.
    max_iter : int
        Largest number of iterations of the EM-ICM algorithm.
    tol : float
        Tolerance of the Kuhn-Tucker conditions of the maximum.

    Returns
    -------
    TurnbullFit
        With ``summary()``, ``predict(times)``, ``plot()`` and ``to_frame(what)``.

    Notes
    -----
    The probability lies on the innermost intervals of the data. How it is spread inside an interval is not identified: the curve is linear there and the
    identified range gives the limits over all ways to spread it. Visits must be unrelated to the event. Sources: ``sx_references("turnbull")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> event, visit = r.weibull(1.5, 100) * 8, r.uniform(1, 6, 100)
    >>> data = {"L": np.where(event > visit, visit, 0), "R": np.where(event > visit, np.inf, visit)}
    >>> fit = survx.turnbull("Interval(L, R) ~ 1", data, B=0)
    >>> fit.predict([2, 5]).names
    ['time', 'survival', 'lower', 'upper', 'identified_low', 'identified_high']
    """
    B, draws = int(B), _Draws(rng)
    if not isinstance(level, (int, float, np.number)) or isinstance(level, bool) or not 0 < level < 1:
        raise InvalidInputError("level must be in (0, 1)")
    args = {"times": times, "B": B, "level": level, "test": test, "rng": None, "max_iter": max_iter, "tol": tol}
    tt = terms_formula(parse_formula(formula), data_names=Env(data).names)
    refuse_offset(tt)
    mf = model_frame(tt, data, specials=False, train=True)
    y = mf.columns[0] if mf.columns else None
    if not isinstance(y, Interval):
        raise FormulaError("the left-hand side of the formula must be Interval(left, right); for exact or right-censored times use km()")
    L, R = y.left.astype(np.float64), y.right.astype(np.float64)
    if (y.status > 1).any():
        raise InvalidInputError("turnbull() is for one event; the cause is ignored only when it is 1")
    parts, variable = mf.columns[1:], ", ".join(tt.var_names[1:])
    g = Factor(np.zeros(len(L), dtype=np.int32), ["all"]) if not parts else droplevels(as_factor(parts[0]) if len(parts) == 1 else interaction(parts, drop=True, sep=", "))
    keep = ~((L == 0) & ~np.isfinite(R))
    L, R, g = L[keep].copy(), R[keep].copy(), droplevels(Factor(g.codes[keep], g.levels))
    if not len(L):
        raise InvalidInputError("no informative rows: every subject has left = 0 and right = inf")
    level, max_iter, groups = float(level), int(max_iter), [str(k) for k in g.levels]
    fits = {}
    for k, name in enumerate(groups):
        own = g.codes == k
        f = fits[name] = NPMLE(L[own], R[own], max_iter, float(tol))
        if not f.converged:
            warn(f"turnbull(): the algorithm did not converge for {f'group {name}' if variable else 'the data'} (Kuhn-Tucker gap "
                          f"{fmt.as_character_num(_ew.ew(_ew.SIGNIF, f.kkt, 2))}); increase max_iter")
    last = _core.reduce(_core.MAX, np.r_[L, R[np.isfinite(R)]])
    shown = np.array([t for t in _core.pretty(0, last) if 0 < t <= last]) if times is None else np.atleast_1d(np.asarray(times, dtype=np.float64))
    grid, boot = np.unique(np.r_[_core.seq(0, last, 201), shown]), None
    if B > 0:
        boot = {}
        for k, name in enumerate(groups):
            f, out = fits[name], np.empty(B * len(grid))
            check(lib.sc_tb_bootstrap(len(f.L), f.L, f.R, len(grid), grid, B, draws.stream(k), max_iter, 1e-8, out), "Turnbull bootstrap")
            boot[name] = out.reshape(B, len(grid))
    result = _test(L, R, g, max_iter, float(tol)) if test and len(groups) > 1 else None
    record = _record("turnbull", formula, args, draws)
    defaults = {"times": None, "B": 200, "level": 0.95, "test": True, "max_iter": 100000, "tol": 1e-10}
    return TurnbullFit(settings=record, _record=record, model_call=_call_text("turnbull", formula, args, defaults), groups=groups, variable=variable, fits=fits,
                       times=grid, boot=boot, B=B, level=level, test=result, n=len(L), print_times=shown)
