"""km(), aj(), logrank_test(), gray_test() and rmst(): ports of r/R/nonparametric.R, with the methods of KMFit and AJFit of r/R/zz-output.R."""
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, NoEventsError, SurvXError, check, warn
from ._formula import sx_groups
from ._lib import lib
from ._plot._curves import band_text, cause_texts, chosen_causes, draw_cif, draw_km, grid_step, group_names, mark_values, marked_rows, numbers_at_risk, percent_text
from ._plot._figure import figure
from ._result import Result
from ._rng import resolve_seed
from ._settings import Record
from ._validate import factor, finite, no_missing, numeric_vector, same_length, scalar, status_cause, whole
from .cif_tests import area_test, pepe_mori_test
from .event import timefix_values
from .methods import upper_quantile
from .results import Curves, FitSummary, NamedVector, SurvXTest, Table, stack


def _no_formula(x, fn, use):
    if isinstance(x, str) and "~" in x:
        raise InvalidTypeError(f"{fn}() takes vectors, {fn}(time, status, group); for a formula use {use}, which reports the test")


def _times(time, timefix, name="time"):
    t = numeric_vector(time, name)
    if len(t) == 0:
        raise InvalidInputError(f"{name} is empty: at least one subject is needed")
    finite(t, name)
    if timefix:
        t, _ = timefix_values(t)
    return t


def _rho(rho):
    r = scalar(rho, "rho")
    if not math.isfinite(r):
        raise InvalidInputError("rho must be one finite number")
    return r


def _groups_strata(group, strata, n):
    codes, labels = factor(group, "group", n)
    if len(labels) < 2:
        raise InvalidInputError("group: at least two groups are needed")
    if strata is None:
        st = None
    else:
        st, _ = factor(strata, "strata", n)
    return codes, labels, st


@public()
def logrank_test(time, status, group, strata=None, rho=0, timefix=True):
    """K-sample log-rank test (G-rho family of Harrington and Fleming), optionally stratified.

    Same arguments, defaults and result as R's logrank_test(): `status > 0` is an event, `group` (any vector;
    levels are the sorted distinct values, or the categories of a pandas categorical) and `strata` define the
    groups and the strata, `rho = 0` is the log-rank test and `rho = 1` the Peto-Peto version, and times that
    differ only by rounding error are tied when `timefix` is true.

    Returns a SurvXTest: method, statistic, df, p.value (p_value), observed, expected (named by the group levels).

    Examples
    --------
    >>> import survx
    >>> test = survx.logrank_test([1, 2, 3, 4, 5, 6], [1, 1, 0, 1, 1, 1], ["a", "a", "a", "b", "b", "b"])
    >>> test.method, test.df
    ('log-rank test', 1)
    """
    _no_formula(time, "logrank_test", "km('Event(time, status) ~ group', data)")
    t = _times(time, timefix)
    n = len(t)
    if any(np.size(v) != n for v in (status, group)):
        raise InvalidInputError("time, status and group must have the same length")
    s = numeric_vector(status, "status", allow_bool=True)
    same_length(n, s, "status")
    no_missing(s, "status")
    ev = (s > 0).astype(np.int32)
    g, labels, st = _groups_strata(group, strata, n)
    rho = _rho(rho)
    K = len(labels)
    stat, p, df = np.zeros(1), np.zeros(1), np.zeros(1, dtype=np.int32)
    obs, exp, var = np.zeros(K), np.zeros(K), np.zeros(K * K)
    check(lib.sc_logrank(n, t, ev, g, K, st, rho, stat, df, p, obs, exp, var), "logrank_test")
    method = "log-rank test" if rho == 0 else "G-rho test, rho = " + fmt.as_character_num(rho)
    return SurvXTest(method=method, statistic=float(stat[0]), df=int(df[0]), **{"p.value": float(p[0])},
                 observed=NamedVector(obs, labels), expected=NamedVector(exp, labels))


@public()
def gray_test(time, status, group, cause=1, strata=None, rho=0, timefix=True):
    """Gray's K-sample test for the cumulative incidence of cause `cause` (status 0 censored, 1, 2, ...).

    Same arguments, defaults and result as R's gray_test(). Returns a SurvXTest: method, cause, statistic, df, p.value.
    """
    _no_formula(time, "gray_test", "aj('Event(time, status) ~ group', data)")
    t = _times(time, timefix)
    n = len(t)
    if any(np.size(v) != n for v in (status, group)):
        raise InvalidInputError("time, status and group must have the same length")
    c = status_cause(status, "status", n)
    interest = whole(cause, "cause", 1)
    g, labels, st = _groups_strata(group, strata, n)
    rho = _rho(rho)
    K = len(labels)
    stat, p, df = np.zeros(1), np.zeros(1), np.zeros(1, dtype=np.int32)
    score, var = np.zeros(K), np.zeros(K * K)
    check(lib.sc_gray_test(n, t, c, g, K, st, interest, rho, stat, df, p, score, var), "gray_test")
    return SurvXTest(method="Gray's test", cause=interest, statistic=float(stat[0]), df=int(df[0]), **{"p.value": float(p[0])})


@public()
def rmst(time, status, tau):
    """Restricted mean survival time up to `tau` and its standard error from the Kaplan-Meier curve
    (`status > 0` is an event). Returns a named vector `rmst`, `se`, as R's rmst()."""
    t = numeric_vector(time, "time")
    n = len(t)
    if n == 0:
        raise InvalidInputError("time is empty: at least one subject is needed")
    if np.size(status) != n:
        raise InvalidInputError("time and status must have the same length")
    s = numeric_vector(status, "status", allow_bool=True)
    same_length(n, s, "status")
    no_missing(s, "status")
    finite(t, "time")
    if np.any(t < 0):
        raise InvalidInputError(f"time must be non-negative (first negative value at position {int(np.flatnonzero(t < 0)[0])})")
    tau = scalar(tau, "tau")
    if not (math.isfinite(tau) and tau > 0):
        raise InvalidInputError(f"tau must be a finite number greater than 0, got {tau!r}")
    mean, se = np.zeros(1), np.zeros(1)
    check(lib.sc_rmst(n, t, (s > 0).astype(np.int32), tau, mean, se), "rmst")
    return NamedVector([mean[0], se[0]], ["rmst", "se"])


# ---------------------------------------------------------------------------------------------- km() and aj()
BANDS, VARIANCES, AJ_TESTS = ("none", "ep", "hw"), _core.VARIANCES, ("gray", "area", "pepe_mori", "ks")
BAND_RANGE = (0.15, 0.85)            # range of the equal-precision band in terms of sigma^2 / (1 + sigma^2) (ADR-032)
MIN_RISK = 10                        # the risk set at the first event time below which aj() warns under delayed entry


def _band_range(v):
    if v is None:
        return math.nan, math.nan
    ok = isinstance(v, (tuple, list, np.ndarray)) and len(v) == 2 and all(isinstance(k, (int, float, np.number)) and not isinstance(k, bool) for k in v)
    if not ok or not all(math.isfinite(k) for k in v) or not v[0] < v[1]:
        raise InvalidInputError("band_range must be None or two finite numbers (from, to) with from < to")
    return float(v[0]), float(v[1])


def _enough_draws(B, what):
    if B < 100:
        raise InvalidInputError(f"{what}: B must be a whole number >= 100 (the boundary value is a quantile of B resampled suprema)")


class _Draws:
    """The seed of a call, taken from rng when the first random numbers are needed, and the record of it."""

    def __init__(self, rng):
        self.rng, self.seed, self.source = rng, None, None

    def stream(self, k):
        if self.seed is None:
            self.seed, self.source = resolve_seed(self.rng), "generator" if isinstance(self.rng, np.random.Generator) else "user"
        return _core.stream(self.seed, k)


def _call_text(fn, formula, args, defaults):
    """The call as text, with the arguments that differ from their default."""
    given = [f"{k}={v.tolist() if isinstance(v, np.ndarray) else v!r}" for k, v in args.items() if k != "rng" and not np.array_equal(v, defaults[k])]
    return f"{fn}({', '.join([repr(formula) if isinstance(formula, str) else str(formula), 'data', *given])})"


def _record(fn, formula, args, draws):
    return Record(fn, {"formula": formula, **args}, seed=draws.seed, seed_from=draws.source)


def _aj_band(entry, time, status, cause, band, level, limits, B, seed):
    """The simultaneous band of one cumulative incidence: times, lower, upper, boundary value and range; None without a usable time."""
    n = len(time)
    m, t, F, sigma2, lower, upper = np.zeros(1, dtype=np.int32), np.empty(n), np.empty(n), np.empty(n), np.empty(n), np.empty(n)
    q, span, sup = np.zeros(1), np.zeros(2), np.empty(B)
    rc = lib.sc_aj_band(n, entry, time, status, cause, BANDS.index(band) - 1, _ew.ew(_ew.COMPLEMENT, level), *BAND_RANGE, *limits, B, 0, seed,
                        m, t, F, sigma2, lower, upper, q, span, sup)
    if rc == -3:
        return None
    check(rc, "simultaneous band")
    k = int(m[0])
    return t[:k], lower[:k], upper[:k], float(q[0]), span


class _CurveFit(Result):
    """What km() and aj() have in common."""

    def _undefined_text(self, generic):
        return (f"{generic}() is not defined for the result of {self._fn}(), which is an estimator or a table and not a regression model; "
                "use summary(), to_frame() and plot()")

    def _at_risk(self, group, times, figure=False):
        """The numbers at risk of one group (None: of all); with delayed entry only those who have entered before the time. In a figure the
        number at time 0 is that of the subjects who are followed from 0 on."""
        own = slice(None) if group is None else self.group.codes == self.group.levels.index(group)
        entry = getattr(self, "entry", None)
        entry = None if entry is None else entry[own]
        if figure:
            return numbers_at_risk(self.time[own], entry)(times)
        y = _core.n_at_risk(self.time[own], times)
        return y if entry is None else np.atleast_1d(_ew.ew(_ew.SUB, y, _core.n_at_risk(entry, times)))

    def _times(self, times):
        if times is not None:
            t = np.atleast_1d(np.asarray(times, dtype=np.float64))
            if not np.isfinite(t).all():
                raise InvalidInputError("times: give finite, non-negative times")
            return t
        last = _core.reduce(_core.MAX, self.time)
        return np.array([t for t in _core.pretty(0, last) if 0 < t <= last])

    def to_frame(self):
        """All curves in one pandas data frame, with a column ``group``."""
        return stack(self.curves).to_frame()


class KMFit(_CurveFit):
    """The result of :func:`km`. Attributes: ``curves`` (a dict with one table per group: time, n.risk, n.event, surv, se, lower, upper and,
    with a band, band.lower and band.upper), ``counts`` (group, n, events, median, median.lower, median.upper), ``test`` (the log-rank test or None),
    ``level``, and the data (``time``, ``status``, ``group``)."""
    _r_class, _fn = "KMFit", "km"
    _slots = ("settings", "model_call", "curves", "counts", "test", "level", "time", "status", "group")

    def _undefined_text(self, generic):
        if generic == "simulate":
            return ("simulate() is not defined for a Kaplan-Meier estimate: use sim_surv() with baseline = \"table\" (the times and the cumulative "
                    "hazard of the estimate)")
        return super()._undefined_text(generic)

    def _method_keys(self):
        return ["kaplan_meier1958", "greenwood1926", "brookmeyer1982", *(["mantel1966"] if self.test is not None else []),
                *(["lin1997", "dobler2017"] if "band" in self.curves.attrs else [])]

    def _test_line(self):
        t = self.test
        return [] if t is None else [f"Log-rank test: chi-square = {'NaN' if math.isnan(t['statistic']) else format(t['statistic'], '.2f')} on {t['df']} df, p = {_render.pval(t['p.value'])[0]}"]

    def __repr__(self):
        c = self.counts
        interval = [f"{a} to {b}" for a, b in zip(_render.trimmed(c["median.lower"], "-"), _render.trimmed(c["median.upper"], "not reached"))]
        columns = {"group": c["group"], "n": c["n"], "events": c["events"], "median survival": _render.trimmed(c["median"], "not reached"),
                   f"{_render.pct(self.level)} CI": interval}
        if len(c) == 1:
            del columns["group"]
        out = ["Kaplan-Meier estimate of the survival function", *_render.table_lines(columns), *self._test_line()]
        b = self.curves.attrs.get("band")
        if b is not None:
            columns = {"group": b["q"].names, "boundary": _render.num(b["q"].values), "from": _render.num(b["range"][:, 0]), "to": _render.num(b["range"][:, 1])}
            if len(c) == 1:
                del columns["group"]
            out += [f"Simultaneous {_render.pct(b['level'])} band, {'equal precision' if b['type'] == 'ep' else 'Hall-Wellner'} (multiplier resampling, "
                    f"B = {b['B']}); columns band.lower and band.upper of to_frame()", *_render.table_lines(columns)]
        return "\n".join(out + ["", *_render.method_lines(self._method_keys())])

    def _tables(self, times):
        out = {}
        for g, cv in self.curves.items():
            at = lambda name, left: _core.step_at(cv["time"], cv[name], times, left)
            out[g] = Table({"time": times, "n.risk": self._at_risk(g, times), "surv": at("surv", 1), "se": at("se", 0), "lower": at("lower", 1), "upper": at("upper", 1)})
        return out

    @public()
    def summary(self, times=None):
        """Survival with its interval at chosen times (None: round times over the follow-up), one block per group, and the log-rank test."""
        tables = self._tables(self._times(times))
        ci = f"{_render.pct(self.level)} CI"
        text = ["Kaplan-Meier estimate of the survival function"]
        for g, t in tables.items():
            text += (["", f"Group: {g}"] if len(tables) > 1 else []) + _render.table_lines(
                {"time": _render.trimmed(t["time"]), "at risk": t["n.risk"], "survival": _render.num(t["surv"]), ci: _render.ci_text(t["lower"], t["upper"], 3)})
        text += ["", *self._test_line()] if self.test is not None else []
        return FitSummary(model_call=self.model_call, coefficients=self.counts, tables=tables, text=text)

    @public()
    def predict(self, times=None, cause=None):
        """The values of summary() as one table: group, time, n.risk, surv, se, lower, upper."""
        if cause is not None and cause != 1:
            raise InvalidInputError("the model has one event type: cause must be 1")
        return stack(self._tables(self._times(times)))

    @figure(omit=("interval", "reference", "shade"))
    def plot(self, d, conf_int=None, risk_table=True, band=True, mark_times=None, percent=False, grid=False, median=False, censor_marks=True, labels=None):
        """Survival curves with the numbers at risk.

        Parameters
        ----------
        conf_int : bool or None
            Pointwise confidence intervals as shaded bands; None: with one curve only.
        risk_table : bool
            Numbers at risk below the curves, at the ticks of the time axis.
        band : bool
            The simultaneous band of ``km(band=...)`` as dotted lines.
        mark_times : array-like or None
            Times at which the survival is marked and written.
        percent : bool
            Probabilities as percentages.
        grid : bool
            Light horizontal lines.
        median : bool
            Lines to the median survival of every group that reached it.
        censor_marks : bool
            A small cross at every censored time.
        labels : dict, list of str or None
            Names of the groups in the legend and the risk table.
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale, yscale
            Limits, ticks (numbers, or a dict from numbers to texts) and scales ("linear", "log", "percent") of the axes.
        legend : bool or dict
            False: no legend; a dict sets loc ("below", "above", "right" or a place of matplotlib), ncol, title, labels, order, lwd, fontsize.
        col, lty, lwd, marker : one value or one for every curve
            Colour, line type, line width and marker.
        alpha : float
            Opacity of the bands.
        ax, figsize, style
            Axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        draw_km(d, self, conf_int, risk_table, band, mark_times, percent, grid, median, censor_marks, labels)
        return stack(self.curves)


class AJFit(_CurveFit):
    """The result of :func:`aj`. Attributes: ``curves`` (a dict with one table per group: time, surv and, for every cause k, cif.k, se.k, lower.k, upper.k
    and, with a band, band.lower.k, band.upper.k), ``K`` (number of causes), ``counts`` (group, n, censored, cause.k), ``tests`` (cause, statistic, df,
    p.value; its ``attrs`` hold the method and the band of the difference), ``level``, ``variance`` and the data."""
    _r_class, _fn = "AJFit", "aj"
    _slots = ("settings", "model_call", "curves", "K", "counts", "tests", "level", "time", "status", "group", "entry", "variance")

    def _undefined_text(self, generic):
        if generic == "simulate":
            return "simulate() is not defined for an Aalen-Johansen estimate: use csc('Event(time, status) ~ 1', data, baseline='weibull') and simulate() of that fit"
        return super()._undefined_text(generic)

    def _method_keys(self):
        test = {"area": ["mack2026", "dobler2017"], "ks": ["lin1997", "dobler2017"], "pepe_mori": ["pepe_mori1993"], "gray": ["gray1988"]}
        return ["aalen_johansen1978", "andersen1993", "kalbfleisch2002", *(["lin1997", "beyersmann2013", "dobler2017"] if "band" in self.curves.attrs else []),
                *([] if self.tests is None else test[self.tests.attrs["method"]])]

    def _test_lines(self):
        t = self.tests
        if t is None:
            return []
        method, p = t.attrs["method"], _render.pval(t["p.value"])
        if method == "area":
            return ["Area-between-curves test (wild bootstrap) for equal cumulative incidence across groups",
                    *_render.table_lines({"cause": t["cause"], "T": _render.num(t["statistic"]), "p": p})]
        if method == "ks":
            b = t.attrs["diff_band"]
            width = ["+-" + q if b["curves"] is not None and k in b["curves"]["cause"] else "" for k, q in zip(t["cause"], _render.num(b["q"].values))]
            return [f"Kolmogorov-Smirnov type test (Lin 1997, wild bootstrap) for equal cumulative incidence; Q = sup |F({b['groups'][0]}) - F({b['groups'][1]})|",
                    *_render.table_lines({"cause": t["cause"], "Q": _render.num(t["statistic"]), "p": p, f"{_render.pct(b['level'])} band of the difference": width}),
                    *([f"Band: difference of the curves F({b['groups'][0]}) - F({b['groups'][1]}) +- this value, for all times together; if Q is above it, "
                       "the band leaves out 0 at some time (the curves differ)."] if any(width) else [])]
        title = ("Pepe and Mori test (weighted area between the curves, weight from the censoring times) for equal cumulative incidence" if method == "pepe_mori"
                 else "Gray's test for equal cumulative incidence across groups")
        df = ["NA" if math.isnan(v) else f"{v:.0f}" for v in t["df"]]
        return [title, *_render.table_lines({"cause": t["cause"], "chi-square": _render.num(t["statistic"], 2), "df": df, "p": p})]

    def __repr__(self):
        c = {k.replace("cause.", "cause "): v for k, v in self.counts.to_dict().items()}
        if len(self.counts) == 1:
            del c["group"]
        out = ["Aalen-Johansen estimate of the cumulative incidence functions", *_render.table_lines(c), *self._test_lines()]
        b = self.curves.attrs.get("band")
        if b is not None:
            G, K = b["q"].shape
            columns = {"group": b["groups"] * K, "cause": np.repeat(np.arange(1, K + 1), G), "boundary": _render.num(b["q"].T.reshape(-1)),
                       "from": _render.num(b["range"][:, :, 0].T.reshape(-1)), "to": _render.num(b["range"][:, :, 1].T.reshape(-1))}
            if G == 1:
                del columns["group"]
            out += [f"Simultaneous {_render.pct(b['level'])} band, {'equal precision' if b['type'] == 'ep' else 'Hall-Wellner'} (multiplier resampling, "
                    f"B = {b['B']}); columns band.lower.k and band.upper.k of to_frame()", *_render.table_lines(columns)]
        return "\n".join(out + ["Use fit.summary(times=...) for the cumulative incidence at chosen times.", "", *_render.method_lines(self._method_keys())])

    def _tables(self, times):
        out = {}
        for g, cv in self.curves.items():
            columns = {"time": times, "n.risk": self._at_risk(g, times)}
            for k in range(1, self.K + 1):
                for name, left in (("cif", 0), ("se", 0), ("lower", math.nan), ("upper", math.nan)):
                    columns[f"{name}.{k}"] = _core.step_at(cv["time"], cv[f"{name}.{k}"], times, left)
            out[g] = Table(columns)
        return out

    @public()
    def summary(self, times=None):
        """Cumulative incidence of every cause with its interval at chosen times (None: round times over the follow-up), one block per group, and the test."""
        tables = self._tables(self._times(times))
        text = ["Aalen-Johansen estimate of the cumulative incidence functions"]
        for g, t in tables.items():
            columns = {"time": _render.trimmed(t["time"]), "at risk": t["n.risk"]}
            for k in range(1, self.K + 1):
                columns[f"cause {k}"] = _render.num(t[f"cif.{k}"])
                columns[f"{_render.pct(self.level)} CI ({k})"] = _render.ci_text(t[f"lower.{k}"], t[f"upper.{k}"], 3)
            text += (["", f"Group: {g}"] if len(tables) > 1 else []) + _render.table_lines(columns)
        text += ["", *self._test_lines()] if self.tests is not None else []
        return FitSummary(model_call=self.model_call, coefficients=self.counts, tables=tables, text=text)

    @public()
    def predict(self, times=None, cause=None):
        """The values of summary() as one table: group, time, n.risk and, for every cause k, cif.k, se.k, lower.k, upper.k."""
        if cause is not None:
            raise InvalidInputError("predict() of aj() gives every cause; take the cause from the result instead of cause =")
        return stack(self._tables(self._times(times)))

    def _cif_table(self, causes, grid, level, reference, names, extend):
        """The rows that are drawn (cif_data() of an Aalen-Johansen estimate, each curve up to the last observed time of its group; extend: with that
        time as the last point) and the names of the curves."""
        zq = upper_quantile(level)
        parts, curve, has_band = [], [], "band" in self.curves.attrs
        fits = dict(zip(names, self.curves.values()))
        if reference:
            fits["all subjects"] = _aj_curve(self.entry, self.time, self.status, self.K, "greenwood", zq)
        for name, cv in fits.items():
            profile = "all subjects" if name not in names else list(self.curves)[names.index(name)]
            last = _core.reduce(_core.MAX, self.time if name not in names else self.time[self.group.codes == names.index(name)])
            times = np.unique(np.r_[grid[grid <= last], last]) if extend else grid[grid <= last]
            for k in causes:
                F, se = (_core.step_at(cv["time"], cv[f"{v}.{k}"], times, 0) for v in ("cif", "se"))
                lower, upper = _core.cif_interval(F, se, zq)
                n = len(times)
                own = {"model": np.full(n, "Aalen-Johansen", dtype=object), "cause": np.full(n, k), "profile": np.full(n, profile, dtype=object), "time": times,
                       "cif": F, "se": se, "lower": lower, "upper": upper, "step": np.full(n, True), "method": np.full(n, "delta method", dtype=object)}
                if has_band:
                    for v in ("lower", "upper"):
                        missing = f"band.{v}.{k}" not in cv
                        own[f"band.{v}"] = np.full(n, math.nan) if missing else _core.step_at(cv["time"], cv[f"band.{v}.{k}"], times, math.nan)
                parts.append(own)
                curve += [name] * n
        return Table({k: np.concatenate([p[k] for p in parts]) for k in parts[0]} | {"curve": np.array(curve, dtype=object)}), list(fits)

    @figure(omit=("interval", "shade"), layout=("panels", "overlay", "stacked"))
    def plot(self, d, cause=None, layout="panels", times=None, conf_int=True, level=None, risk_table=True, band=True, reference=False, mark_times=None,
             percent=False, grid=False, labels=None, cause_names=None):
        """Cumulative incidence curves with the numbers at risk.

        Parameters
        ----------
        cause : int, list of int or None
            The causes that are drawn; None: all.
        layout : {"panels", "overlay", "stacked"}
            One panel per cause, all causes in one panel, or the causes of a group on top of each other (one panel per group; no intervals).
        times : array-like or None
            Times at which the curves are evaluated; None: every event time.
        conf_int : bool
            Pointwise confidence intervals as shaded bands.
        level : float or None
            Level of these intervals; None: that of the fit.
        risk_table : bool
            Numbers at risk below the curves, at the ticks of the time axis; with delayed entry only subjects who have entered.
        band : bool
            The simultaneous band of ``aj(band=...)`` as dotted lines.
        reference : bool
            The curve of all subjects together.
        mark_times : array-like or None
            Times at which the cumulative incidence is marked and written.
        percent, grid : bool
            Probabilities as percentages; light horizontal lines.
        labels : dict, list of str or None
            Names of the groups.
        cause_names : list of str, dict or None
            Names of the causes: one for every cause of the data, or a dict from the number of a cause to its name.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax`` (an array for several panels), ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        causes = chosen_causes(cause, self.K)
        level = self.level if level is None else level
        if isinstance(level, (bool, str)) or np.ndim(level) or not 0 < level < 1:
            raise InvalidInputError("level must be a number between 0 and 1")
        texts = cause_texts(cause_names, self.K)
        last = _core.reduce(_core.MAX, self.time)
        at = grid_step(self.time, self.status, last) if times is None else np.unique(self._times(times))
        table, names = self._cif_table(causes, at, level, reference, group_names(labels, self.curves), times is None)
        interval = conf_int and layout != "stacked"
        b = self.curves.attrs.get("band") if band and layout != "stacked" else None
        d.texts(xlab="Time", ylab="Cumulative incidence" if layout != "stacked" else "Probability",
                subtitle="Aalen-Johansen estimate of the cumulative incidence" + (f", {percent_text(level)} pointwise intervals" if interval else "")
                + band_text(b))
        risk = None
        if risk_table:
            rows = dict(zip(names, self.curves))
            risk = [(name, lambda t, g=g: self._at_risk(g, t, True)) for name, g in rows.items()]
            if reference:
                risk.append(("all subjects", lambda t: self._at_risk(None, t, True)))
        marks, marked = mark_values(mark_times), None
        if marks is not None:
            marked = self._cif_table(causes, marks, level, reference, names[:len(self.curves)], False)[0]
        draw_cif(d, table, names, causes, [texts[k] for k in causes], layout, interval, b is not None, marks, percent, grid, risk, last, len(causes) == self.K, marked)
        return table


@public(band=BANDS)
def km(formula, data, level=0.95, band="none", band_range=None, B=1000, rng=None):
    """Kaplan-Meier estimate of the survival function, one curve per group, with intervals, medians and the log-rank test.

    Use it for one type of event. With competing events 1 - S(t) overestimates the risk of an event: use :func:`aj`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ 1"`` for one curve or ``"Event(time, status) ~ group"`` for one per group; several variables on the right give one
        curve per combination. The status must be 0 or 1.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing time, status or group are removed.
    level : float
        Confidence level of the intervals.
    band : {"none", "ep", "hw"}
        A simultaneous confidence band by multiplier resampling (Lin 1997): equal precision or Hall-Wellner. It is added to the curves as the
        columns band.lower and band.upper.
    band_range : (float, float) or None
        The time range of the band; None: from the first to the last event time (further restricted for "ep").
    B : int
        Draws for the band, at least 100.
    rng : int or numpy.random.Generator
        Required with a band. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.

    Returns
    -------
    KMFit
        With ``summary(times)``, ``predict(times)``, ``plot()`` and ``to_frame()``.

    Notes
    -----
    The variance is that of Greenwood (1926) and the interval is computed on the log scale and cut at 1. The median is the first time at which
    the curve is at or below 0.5, its limits those of the two confidence limits (Brookmeyer and Crowley 1982); it is missing when the curve stays above
    0.5. Censoring must be unrelated to the risk of the event. Sources: ``sx_references("km")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"time": r.exponential(5, 200), "status": r.integers(0, 2, 200), "arm": np.repeat(["A", "B"], 100)}
    >>> fit = survx.km("Event(time, status) ~ arm", data)
    >>> list(fit.curves), fit.counts["n"].tolist()
    (['A', 'B'], [100, 100])
    >>> fit.predict(times=[1, 3])["group"].tolist()
    ['A', 'A', 'B', 'B']
    """
    limits, B = _band_range(band_range), int(B)
    if band != "none":
        _enough_draws(B, "band")
    args = {"level": level, "band": band, "band_range": band_range, "B": B, "rng": None}
    f = sx_groups(formula, data, what="this estimator")
    if (f.status > 1).any():
        raise InvalidInputError("km() needs a 0/1 status; use aj() for competing risks")
    level, zq, draws = float(level), upper_quantile(level), _Draws(rng)
    curves, counts, boundary, span = {}, [], [], []
    for g, name in enumerate(f.group.levels):
        own = f.group.codes == g
        t, s = (f.time, f.status) if own.all() else (f.time[own], f.status[own])
        n = len(t)
        out, m = [np.empty(n) for _ in range(5)], np.zeros(1, dtype=np.int32)
        check(lib.sc_kaplan_meier(n, t, s, None, *out, m), "km")
        k = int(m[0])
        time, risk, events, surv, se = (v[:k].copy() for v in out)
        lower, upper = np.empty(k), np.empty(k)
        check(lib.sc_km_limits(k, surv, se, zq, lower, upper), "km")
        columns = {"time": time, "n.risk": risk, "n.event": events, "surv": surv, "se": se, "lower": lower, "upper": upper}
        if band != "none":                      # one minus the band of the cumulative incidence without a competing event
            seed = draws.stream(g)
            b = _aj_band(None, t, s, 1, band, level, limits, B, seed) if s.any() else None
            low, high = np.full(k, math.nan), np.full(k, math.nan)
            if b is not None:
                at = np.searchsorted(time, b[0])
                low[at], high[at] = _ew.ew(_ew.COMPLEMENT, b[2]), _ew.ew(_ew.COMPLEMENT, b[1])
            columns.update({"band.lower": low, "band.upper": high})
            boundary.append(math.nan if b is None else b[3])
            span.append([math.nan, math.nan] if b is None else b[4])
        curves[str(name)] = Table(columns)
        first = np.zeros(1)
        row = [str(name), n, int(np.count_nonzero(s))]
        for v in (surv, lower, upper):
            check(lib.sc_first_below(k, time, v, 0.5, first), "km")
            row.append(float(first[0]))
        counts.append(row)
    attrs = {} if band == "none" else {"band": {"type": band, "level": level, "B": B, "q": NamedVector(boundary, list(curves)), "range": np.array(span),
                                                "band_range": band_range}}
    kinds = (object, np.int64, np.int64, float, float, float)
    counts = Table({c: np.array(v, dtype=t) for c, t, v in zip(("group", "n", "events", "median", "median.lower", "median.upper"), kinds, zip(*counts))})
    # the times of Event() are already corrected for rounding (or left as they are on purpose): no second time in the test
    test = logrank_test(f.time, f.status, f.group.codes, timefix=False) if len(curves) > 1 else None
    record = _record("km", formula, args, draws)
    return KMFit(settings=record, _record=record, model_call=_call_text("km", formula, args, {"level": 0.95, "band": "none", "band_range": None, "B": 1000}),
                 curves=Curves(curves, attrs), counts=counts, test=test, level=level, time=f.time, status=f.status, group=f.group)


def _aj_curve(entry, time, status, K, variance, zq):
    """The Aalen-Johansen curves of all causes with their standard errors and limits, as one table."""
    t, surv, F, s = _core.aalen_johansen(entry, time, status, K, variance)
    lower, upper = _core.cif_interval(F, s, zq)
    columns = {"time": t, "surv": surv}
    for name, v in (("cif", F), ("se", s), ("lower", lower), ("upper", upper)):
        columns.update({f"{name}.{j + 1}": v[:, j].copy() for j in range(K)})
    return Table(columns)


@public(variance=VARIANCES, test=AJ_TESTS, band=BANDS)
def aj(formula, data, level=0.95, variance="greenwood", test="gray", band="none", band_range=None, B=1000, rng=None):
    """Aalen-Johansen estimate of the cumulative incidence of every cause with competing risks, one set of curves per group.

    The cumulative incidence F_k(t) is the probability of having had event k by time t when other events compete with it. It replaces 1 minus the
    Kaplan-Meier estimate, which overestimates that probability.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ 1"`` or ``"Event(time, status) ~ group"``; several variables on the right give one set of curves per combination.
        Status 0 is censored, 1, 2, ... the cause. Delayed entry (``Event(time, status, entry)``) is supported.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing time, status or group are removed.
    level : float
        Confidence level of the intervals (log(-log) scale).
    variance : {"greenwood", "aalen", "ij"}
        Delta method with the binomial or the Poisson variance of the hazard increments, or the infinitesimal jackknife.
    test : {"gray", "area", "pepe_mori", "ks"}
        Test of equal cumulative incidence across the groups: Gray's test (not given with delayed entry); or, for two groups, the area between the curves
        (:func:`area_test`), Pepe and Mori (:func:`pepe_mori_test`), or the Kolmogorov-Smirnov type test of Lin (1997) with a band of the difference.
    band : {"none", "ep", "hw"}
        A simultaneous confidence band by multiplier resampling: equal precision or Hall-Wellner (columns band.lower.k and band.upper.k).
    band_range : (float, float) or None
        The time range of the band, and of the supremum with ``test="ks"``.
    B : int
        Draws for ``test="area"``, ``test="ks"`` and ``band`` (at least 100 for the last two).
    rng : int or numpy.random.Generator
        Required when random numbers are drawn. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.

    Returns
    -------
    AJFit
        With ``summary(times)``, ``predict(times)``, ``plot()`` and ``to_frame()``.

    Notes
    -----
    At every time the cumulative incidences of all causes and the probability of no event add up to one. With delayed entry a warning is given when fewer
    than 10 subjects are at risk at the first event time of a group. Sources: ``sx_references("aj")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"time": r.exponential(5, 200), "status": r.integers(0, 3, 200), "arm": np.repeat(["A", "B"], 100)}
    >>> fit = survx.aj("Event(time, status) ~ arm", data)
    >>> fit.K, fit.tests["cause"].tolist()
    (2, [1, 2])
    """
    limits, B = _band_range(band_range), int(B)
    if band != "none":
        _enough_draws(B, "band")
    args = {"level": level, "variance": variance, "test": test, "band": band, "band_range": band_range, "B": B, "rng": None}
    f = sx_groups(formula, data, what="this estimator", entry_ok=True)
    groups = [str(k) for k in f.group.levels]
    if test != "gray" and len(groups) != 2:
        raise InvalidInputError(f'test = "{test}" needs exactly two groups')
    if test == "ks":
        _enough_draws(B, 'test = "ks"')
    if test == "pepe_mori" and f.entry is not None:
        raise InvalidInputError('test = "pepe_mori" is not defined with delayed entry (Pepe and Mori 1993 assume no left truncation); use test = "area"')
    draws = _Draws(rng)
    parts = _aj_build(f, float(level), variance, test, band, limits, band_range, B, draws)
    record = _record("aj", formula, args, draws)
    defaults = {"level": 0.95, "variance": "greenwood", "test": "gray", "band": "none", "band_range": None, "B": 1000}
    return AJFit(settings=record, _record=record, model_call=_call_text("aj", formula, args, defaults), level=float(level), time=f.time, status=f.status,
                 group=f.group, entry=f.entry, variance=variance, **parts)


def _aj_build(f, level, variance="greenwood", test="gray", band="none", limits=(math.nan, math.nan), band_range=None, B=1000, draws=None, K=None):
    """The Aalen-Johansen fit of prepared data (.aj_build): the attributes curves, K, counts and tests of the fit."""
    K = int(f.status[np.argmax(f.status)]) if K is None else K
    if K < 1:
        raise NoEventsError("no events")
    names, codes = [str(k) for k in f.group.levels], f.group.codes
    G, zq = len(names), upper_quantile(level)
    rows = [codes == g for g in range(G)] if G > 1 else None
    of = lambda v, g: v if v is None or rows is None else v[rows[g]]
    curves = {name: _aj_curve(of(f.entry, g), of(f.time, g), of(f.status, g), K, variance, zq) for g, name in enumerate(names)}
    attrs = {}
    if band != "none":
        q, span = np.full((G, K), math.nan), np.full((G, K, 2), math.nan)
        for g, name in enumerate(names):
            cv = curves[name]
            low, high = np.full((len(cv), K), math.nan), np.full((len(cv), K), math.nan)
            for j in range(K):
                seed = draws.stream(g * K + j)
                b = _aj_band(of(f.entry, g), of(f.time, g), of(f.status, g), j + 1, band, level, limits, B, seed) if j + 1 in of(f.status, g) else None
                if b is not None:               # without a usable time the band stays missing
                    at = np.searchsorted(cv["time"], b[0])
                    low[at, j], high[at, j], q[g, j], span[g, j] = b[1], b[2], b[3], b[4]
            curves[name] = Table({**cv.to_dict(), **{f"band.lower.{j + 1}": low[:, j] for j in range(K)}, **{f"band.upper.{j + 1}": high[:, j] for j in range(K)}})
        attrs["band"] = {"type": band, "level": level, "B": B, "q": q, "range": span, "groups": names, "band_range": band_range}
    counts = {"group": np.array(names, dtype=object), "n": np.array([len(of(f.time, g)) for g in range(G)])}
    for k in range(K + 1):
        counts["censored" if k == 0 else f"cause.{k}"] = np.array([np.count_nonzero(of(f.status, g) == k) for g in range(G)])
    if f.entry is not None:                     # with a tiny risk set one event can set the survival to zero for the rest of the follow-up
        for g, name in enumerate(names):
            if not len(curves[name]):
                continue
            first = curves[name]["time"][:1]
            y = _ew.ew(_ew.SUB, _core.n_at_risk(of(f.time, g), first), _core.n_at_risk(of(f.entry, g), first))[0]
            if y < MIN_RISK:
                warn(f"delayed entry: only {y:.0f} subject(s) at risk at the first event time{f' in group {name}' if G > 1 else ''}"
                              "; the estimates and intervals are unstable at the earliest times (consider a later start with a landmark)")
    return {"curves": Curves(curves, attrs), "K": K, "counts": Table(counts), "tests": _aj_tests(f, names, K, level, test, limits, B, draws)}


def _aj_tests(f, names, K, level, test, limits, B, draws):
    """One row per cause; a cause for which the test cannot be computed has missing values."""
    if len(names) < 2 or test == "gray" and f.entry is not None:
        return None
    stat, p, df = np.full(K, math.nan), np.full(K, math.nan), np.full(K, math.nan)
    codes, attrs = f.group.codes, {"method": test}
    if test == "ks":
        n, q, parts = len(f.time), np.full(K, math.nan), []
        for j in range(K):
            m, out = np.zeros(1, dtype=np.int32), [np.empty(n) for _ in range(4)]
            one, span, sup = [np.zeros(1) for _ in range(3)], np.zeros(2), np.empty(B)
            rc = lib.sc_aj_diff_band(n, f.entry, f.time, f.status, codes, j + 1, *limits, _ew.ew(_ew.COMPLEMENT, level), B, 0, draws.stream(j), m, *out, *one, span, sup)
            if rc == -3:                        # nobody under observation at the event times of this cause
                continue
            check(rc, "aj")
            k = int(m[0])
            stat[j], p[j], q[j] = (float(v[0]) for v in one)
            parts.append([np.full(k, j + 1), *(v[:k].copy() for v in out)])
        curves = Table({c: np.concatenate(v) for c, v in zip(("cause", "time", "diff", "lower", "upper"), zip(*parts))}) if parts else None
        attrs["diff_band"] = {"level": level, "B": B, "q": NamedVector(q, [f"cause.{j + 1}" for j in range(K)]), "groups": names, "curves": curves}
    else:
        for j in range(K):
            seed = draws.stream(j) if test == "area" else None
            try:                                # the times of Event() are already corrected for rounding
                if test == "area":
                    r = area_test(f.time, f.status, codes, cause=j + 1, entry=f.entry, B=B, rng=seed, timefix=False)
                elif test == "pepe_mori":
                    r = pepe_mori_test(f.time, f.status, codes, cause=j + 1, timefix=False)
                else:
                    r = gray_test(f.time, f.status, codes, cause=j + 1, timefix=False)
            except SurvXError:
                continue
            stat[j], p[j], df[j] = r["statistic"], r["p.value"], r.get("df", math.nan)
    return Table({"cause": np.arange(1, K + 1), "statistic": stat, "df": df, "p.value": p}, attrs=attrs)
