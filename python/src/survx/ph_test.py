"""ph_test(): tests and plots of proportional hazards and of proportional subdistribution hazards (r/R/diagnostics.R)."""
import re

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import _numbers, public
from ._errors import ConvergenceError, InvalidInputError, InvalidTypeError, check, warn
from ._lib import lib
from ._models import codes_of, need_covariates, no_supermodel
from ._plot._curves import percent_text
from ._plot._figure import GREY, figure
from ._result import Result
from ._settings import Record
from .cox import CoxFit
from .csc import CauseRows, CSCFit
from .finegray import FineGrayFit
from .frailty import FrailtyFit
from .methods import upper_quantile
from .results import RList, Table

TRANSFORMS = ("km", "rank", "identity", "log")
CODES = {"identity": 0, "log": 1, "rank": 2, "km": 3}
ONE_TIME = "all events are at one time (or no event has another subject at risk), so a change over time cannot be seen"
MONOTONE = 8                                 # flag of the core: a coefficient that may be diverging (separation)


class _Untestable(ConvergenceError):
    """A cause whose test cannot be computed; the test of a csc() fit goes on with the other causes."""

    def __init__(self, why):
        super().__init__(f"the test of proportional hazards cannot be computed ({why})")
        self.why = why


class _Outputs:
    """The arrays that both tests of the core fill, in their order: every coefficient, every term, all together, then one row per event."""

    def __init__(self, n, p):
        self.p = p
        self.col, self.p_col, self.term, self.df_term, self.p_term = (np.empty(p) for _ in range(5))
        self.all, self.p_all, self.nd, self.rows = np.empty(1), np.empty(1), np.zeros(1, dtype=np.int32), np.empty(n, dtype=np.int32)
        self.time, self.g, self.resid = np.empty(n), np.empty(n), np.empty(n * p)

    def args(self):
        return (self.col, self.p_col, self.term, self.df_term, self.p_term, self.all, self.p_all, self.nd, self.rows, self.time, self.g, self.resid)

    def result(self, names, transform, beta, label, **own):
        m = int(self.nd[0])
        return RList(table=_table(names, np.r_[self.col, self.all], np.r_[self.p_col, self.p_all]), x=self.g[:m].copy(), y=self.resid[: m * self.p].reshape(m, self.p).copy(),
                     names=list(names), time=self.time[:m].copy(), transform=transform, beta=beta, label=label, **own)


def km_zero(time, g):
    """With delayed entry the Kaplan-Meier estimate can be 0 long before the last event (the only subject at risk has the event): every later event time then
    has the same value g = 1 on the scale "km". The text of the warning, or None."""
    same = g >= 1 - 1e-12
    later = len(np.unique(time[same]))
    if later < 2:
        return None
    return (f"with delayed entry the Kaplan-Meier estimate falls to 0 at t = {fmt.format_real([max(time[~same])], trim=True)[0]}, where the only subject at risk has the event. The "
            f'{later} later event times have one value on the time scale "km", so a change of an effect after that time is not seen; use transform = "rank"')


def _table(names, chisq, p):
    k = len(names)
    return Table({"term": np.array([*names, "GLOBAL"], dtype=object), "chisq": chisq, "df": np.r_[np.ones(k, dtype=np.int64), k], "p": p})


def _cox_test(time, status, X, beta, vcov, transform, weights, entry, strata, offset, ties, names, label):
    """The score test of Grambsch and Therneau (1994) of one Cox model."""
    n, p = X.shape
    out = _Outputs(n, p)
    rc = lib.sc_ph_test(n, p, time, status, np.ascontiguousarray(X), beta, np.ascontiguousarray(vcov), weights, None if offset is None else np.ascontiguousarray(offset), entry,
                        strata, int(ties == "efron"), CODES[transform], np.arange(p, dtype=np.int32), p, *out.args())
    if rc in (-3, -4):
        raise _Untestable(ONE_TIME if rc == -3 else "singular information or no events")
    check(rc, "test of proportional hazards")
    return out.result(names, transform, beta, label)


def _fg_test(fit, transform):
    """The score test of Zhou, Fine and Laird (2013) on the estimating equation of a Fine-Gray fit; with modifiers the extension of ADR-025."""
    rows, p = fit._rows(), fit.X.shape[1]
    out, (code, nc) = _Outputs(rows.n, p), (None, 0) if fit.cluster is None else codes_of(fit.cluster)
    rc = lib.sc_fg_psh_test(*rows.args(), code, nc, 50, 1e-10, fit.coefficients.values, CODES[transform], np.arange(p, dtype=np.int32), p, *out.args())
    cannot = "the test of proportional subdistribution hazards cannot be computed"
    if rc == -2 and transform == "log":
        raise InvalidInputError('transform = "log" needs positive event times; use transform = "km" or "rank"')
    if rc == -3:
        raise ConvergenceError(f"{cannot}: all events are at one time, so a change over time cannot be seen")
    if rc == -4:
        raise ConvergenceError(f"{cannot} (singular information, no events, or a censoring model that did not converge)")
    if rc == -8:
        raise InvalidInputError("the test of proportional subdistribution hazards is not available for a censoring model with delayed entry and strata() or "
                                "censoring_strata (fg() does not fit this combination either)")
    check(rc, "test of proportional subdistribution hazards")
    used = {"delayed entry": fit.entry, "case weights": fit.weights, "strata()": fit.strata, "cluster()": fit.cluster, "offset()": fit.offset,
            "censoring_strata": fit.cens_group, "a censoring model": fit.cens_z, "an entry model": fit.trunc_z}
    return out.result(fit.coefficients.names, transform, fit.coefficients.values, f"cause {fit.cause} (subdistribution)", kind="fg",
                      extended=[k for k, v in used.items() if v is not None])


def _converged(fit):
    if not fit.converged:
        raise ConvergenceError("ph_test(): the fit did not converge, so its residuals cannot be used; see the warnings of the fit")
    _diverging(fit.flags)


def _diverging(flags, of=""):
    if flags & MONOTONE:
        warn(f"ph_test(): a coefficient of the model{of} is diverging (a covariate separates events from non-events), so its test has no meaning; "
             "see the warnings of the fit")


def _csc_tests(fit, transform):
    """The test of every cause; a cause that cannot be tested has a table of missing values and the reason."""
    data, tests, names = CauseRows(fit.X, None, fit.offset, fit.cause_offset), [], fit.models["cause1"].coefficients.names
    for k, m in enumerate(fit.models.values(), 1):
        beta = m.coefficients.values
        try:
            if not m.converged:
                raise _Untestable("the model of this cause did not converge")
            _diverging(m.flags, f" of cause {k}")
            tests.append(_cox_test(fit.time, (fit.status == k).astype(np.int32), fit.X, beta, m.vcov_model.values, transform, None, fit.entry, fit.strata, data.total(k),
                                   fit.ties, names, f"cause {k}"))
        except _Untestable as e:
            none = np.full(len(names) + 1, np.nan)
            tests.append(RList(table=_table(names, none, none), x=np.empty(0), y=np.empty((0, len(names))), names=list(names), time=np.empty(0), transform=transform, beta=beta,
                               label=f"cause {k}", why=e.why))
    no = [k for k, r in enumerate(tests) if "why" in r]
    if len(no) == len(tests):
        raise ConvergenceError(f"ph_test(): no cause can be tested (cause 1: {tests[0].why})")
    for k in no:
        warn(f"ph_test(): cause {k + 1} cannot be tested: {tests[k].why}")
    return tests


class PHTest(Result):
    """The result of :func:`ph_test`. Attributes: ``table`` (cause, term, chisq, df, p; the row GLOBAL tests all covariates of a cause together), ``tests``
    (for every cause its table, the transformed event times ``x``, the residuals ``y`` with one column per name in ``names``, the event times ``time``, the
    coefficients ``beta`` and ``label``) and ``transform``."""
    _r_class = "PHTest"
    _slots = ("tests", "transform", "table")

    def _undefined_text(self, generic):
        if generic == "predict":
            return "predict() is not defined for the result of ph_test(); use to_frame() and plot()"
        return (f"{generic}() is not defined for the result of ph_test(), which is an estimator or a table and not a regression model; "
                "use to_frame() and plot()")

    @property
    def _fg(self):
        return self.tests[0].get("kind") == "fg"

    def _method_keys(self):
        return ["zhou2013", "fine_gray1999"] if self._fg else ["grambsch1994", "therneau2000"]

    def __repr__(self):
        fg, sub = self._fg, "subdistribution " if self._fg else ""
        out = [("Test of proportional subdistribution hazards (score test of Zhou, Fine and Laird" if fg else
                "Test of proportional hazards (score test of Grambsch and Therneau") + f"; time scale: {self.transform})"]
        if fg:
            out.append(f"Fine-Gray model of {self.tests[0].label}")
            if self.tests[0].extended:
                out.append(f"Test extended to {', '.join(self.tests[0].extended)} (beyond the published test; the variance includes the estimation of the weights)")
        for r in self.tests:
            t = r.table
            out += ["", *([f"Cause {r.label.replace('cause ', '')}"] if len(self.tests) > 1 else []),
                    *_render.table_lines({"": t["term"], "chi-square": _render.num(t["chisq"], 2), "df": t["df"], "p": _render.pval(t["p"])})]
            if "why" in r:
                out.append(f"Not tested: {r.why}.")
                continue
            p, names = t["p"][:-1], t["term"][:-1]
            bad, none = names[p < 0.05].tolist(), names[np.isnan(p)].tolist()
            if none:
                out.append("Not tested (no variation of the covariate among the subjects at risk at different event times): " + ", ".join(none) + ".")
            if len(none) == len(names):
                continue
            out.append(f"Reading: the effect of {', '.join(bad)} changes over time (p < 0.05); proportional {sub}hazards are doubtful for "
                       f"{'these covariates' if len(bad) > 1 else 'this covariate'}. " if bad else f"Reading: no evidence against proportional {sub}hazards (all p >= 0.05). ")
        out += ["", "plot(x, var) shows the Schoenfeld-type residuals: a flat trend around zero supports proportional subdistribution hazards." if fg else
                "plot(x, var) shows the scaled Schoenfeld residuals: a flat trend supports proportional hazards."]
        if (self.table["p"][self.table["term"] != "GLOBAL"] < 0.05).any():
            out.append("time_effects(fit) compares forms of the change over time and refits the model with them.")
        return "\n".join([*out, "", *_render.method_lines(self._method_keys())])

    def to_frame(self):
        """The table as a pandas data frame: cause, term, chisq, df and p."""
        return self.table.to_frame()

    def _pick(self, cause):
        K = len(self.tests)
        own = list(range(1, K + 1)) if K > 1 else sorted({1, *map(int, re.findall(r"^cause (\d+)", self.tests[0].label))})
        v = _numbers(cause)
        if not v or len(v) != 1 or v[0] not in own:
            raise InvalidInputError("plot(): cause must be " + (f"one of the tested causes ({', '.join(map(str, own))})" if K > 1 else f"{own[-1]} (the test has one model)"))
        r = self.tests[int(v[0]) - 1 if K > 1 else 0]
        if "why" in r:
            raise InvalidInputError(f"plot(): cause {int(v[0])} was not tested ({r.why})")
        return r

    @figure(omit=("shade", "xscale", "yscale"))
    def plot(self, d, var=None, cause=1, df=4, level=0.95, points=True, grid=False):
        """The residuals behind the test against time, one panel per covariate, with a natural spline smooth and its pointwise limits.

        For a Cox model the points are scaled Schoenfeld residuals: their smooth estimates the effect of the covariate over time, and the dashed line is the
        coefficient of the fit. For a Fine-Gray model they are the residuals of Fine and Gray, to be compared with zero. A horizontal smooth supports
        proportional hazards.

        Parameters
        ----------
        var : str, list of str or None
            Covariates that are drawn, by the names of their coefficients; None: all.
        cause : int
            The cause, for a model of :func:`csc`.
        df : int
            Degrees of freedom of the natural spline; no more than the number of different event times less one is used.
        level : float
            Confidence level of the limits.
        points : bool
            The residuals as points.
        grid : bool
            Light grid lines.
        interval, reference : bool
            The limits of the smooth; the dashed reference line.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`; ``lwd``, ``col`` and ``lty`` are those of the smooth.

        Returns
        -------
        FigureResult
            ``plot_data()`` has the smooth: covariate, x (transformed time), fit, lower and upper.
        """
        r, zq = self._pick(cause), upper_quantile(level)
        names = r.names if var is None else [var] if isinstance(var, str) else list(var) if isinstance(var, (list, tuple, np.ndarray)) else []
        if not names or not all(isinstance(v, str) and v in r.names for v in names):
            raise InvalidInputError(f"plot(): var must name covariates of the model: {', '.join(r.names)}")
        names, fg = list(dict.fromkeys(names)), self._fg
        d.texts(xlab=f"Time ({r.transform} scale)", subtitle=("Schoenfeld-type residuals" if fg else "Scaled Schoenfeld residuals") + " against time with a spline smooth" +
                (f" and {percent_text(level)} limits" if d.on("interval") else "") + f"; a horizontal smooth supports proportional {'subdistribution ' if fg else ''}hazards")
        d.series(["spline smooth"])
        d.axis_texts = [("", ("Schoenfeld-type residual for " if fg else "Beta(t) for ") + v) for v in names]
        rows = {k: [] for k in ("covariate", "x", "fit", "lower", "upper")}
        d.listed = []
        for ax, v in zip(d.panels([r.label if len(self.tests) > 1 else None] * len(names)), names):
            j = r.names.index(v)
            if grid:
                ax.grid(color="#E6E6E6", linewidth=0.6)
                ax.set_axisbelow(True)
            ok = np.isfinite(r.x) & np.isfinite(r.y[:, j])
            x, y = r.x[ok], r.y[ok, j]
            if points:
                ax.plot(x, y, linestyle="none", marker="o", markersize=2.2, markeredgewidth=0, color="#4D4D4D", alpha=0.5, zorder=1)
            sm = ns_smooth(x, y, min(int(df), len(np.unique(x)) - 1), zq)
            if sm is not None:
                if d.on("interval"):
                    d.band(ax, 0, sm[0], sm[2], sm[3])
                d.line(ax, 0, sm[0], sm[1])
                for k, c in zip(rows, ([v] * len(sm[0]), *sm)):
                    rows[k] += list(c)
            if d.on("reference"):
                ax.axhline(0.0 if fg else r.beta[j], color=GREY, linewidth=0.8, linestyle=(0, (4, 3)), zorder=1.5)
        return Table({k: np.array(v, dtype=object if k == "covariate" else np.float64) for k, v in rows.items()})


def ns_smooth(x, y, df, zq, size=101):
    """Natural spline regression of y on x with pointwise limits at `size` points; None when it cannot be fitted."""
    if df < 1:
        return None
    grid, fit, lower, upper = _core.seq(_core.reduce(_core.MIN, x), _core.reduce(_core.MAX, x), size), *(np.empty(size) for _ in range(3))
    rc = lib.sc_ns_smooth(len(x), x, np.ascontiguousarray(y), df, size, grid, zq, fit, lower, upper)
    if rc == -4:
        return None
    check(rc, "smoother")
    return grid, fit, lower, upper


@public(transform=TRANSFORMS)
def ph_test(fit, transform="km"):
    """Test of the proportional hazards assumption.

    Tests whether the effect of each covariate is constant over time, for every covariate and for all of them together. A Cox model (:func:`cox`) and every
    cause of a cause-specific Cox model (:func:`csc`) are tested with the score test of Grambsch and Therneau (1994), a Fine-Gray model (:func:`fg`) with the
    score test of proportional subdistribution hazards of Zhou, Fine and Laird (2013).

    Use it after every such fit whose hazard ratios are to be reported: they are averages over time when the assumption fails. :func:`tt_effect` and ``tt()``
    in :func:`cox` model an effect that changes.

    Parameters
    ----------
    fit : CoxFit, CSCFit or FineGrayFit
        A converged model without ``frailty()`` and ``tt()``.
    transform : {"km", "rank", "identity", "log"}
        The time scale on which a linear change of the effect is looked for: one minus the Kaplan-Meier estimate, ranks of the times, time, or its logarithm.
        Late events have less weight with the first two.

    Returns
    -------
    PHTest
        With ``table`` (cause, term, chisq, df, p), ``to_frame()`` and ``plot(var, cause)``, which draws the residuals with a smooth.

    Notes
    -----
    A small p-value is evidence that the effect changes; a large one is no proof that it does not, above all with few events. With many events unimportant
    changes become significant: look at the plot. The results do not depend on the origin or the unit of a covariate, nor on the unit of time.

    The variance of the test of a Fine-Gray model includes the estimation of the censoring distribution. With delayed entry, case weights, strata, clusters, an
    offset, censoring groups or censoring models the same test is computed on the estimating equation of the fit; this goes beyond the published test, and the
    printed result says so. A cause of :func:`csc` whose test cannot be computed (all its events at one time, or no convergence) is left out with a
    warning. With delayed entry the Kaplan-Meier estimate can fall to 0 at an early time at which only one subject is at risk; the scale "km" then does not see later
    changes, and a warning recommends "rank". A model with a diverging coefficient is tested with a warning, because the test of that coefficient has no meaning. Parametric models have no
    such test. Sources: ``sx_references("ph_test")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(2)
    >>> x = r.integers(0, 2, 400)
    >>> time = np.where(x == 1, r.weibull(2, 400), r.exponential(1, 400))        # the hazards are not proportional
    >>> fit = survx.cox("Event(time, status) ~ x", {"time": time, "status": np.ones(400, int), "x": x})
    >>> test = survx.ph_test(fit)
    >>> bool(test.table["p"][0] < 0.001)
    True
    >>> figure = test.plot()                                                     # doctest: +SKIP
    """
    no_supermodel(fit, "ph_test()", "check proportional hazards in the model fitted to the original data")
    if isinstance(fit, FrailtyFit):
        raise InvalidInputError("ph_test() is not available for models with frailty() (there is no standard test of proportional hazards given a frailty); check the model "
                                "without frailty() instead")
    if isinstance(fit, (CoxFit, CSCFit, FineGrayFit)):
        need_covariates(fit, "ph_test()")
    if isinstance(fit, CoxFit):
        fit._no_tt("ph_test()")
        _converged(fit)
        tests = [_cox_test(fit.time, fit.status, fit.X, fit.coefficients.values, (fit.vcov_model or fit.vcov_matrix).values, transform, fit.weights, fit.entry, fit.strata,
                           fit.offset, fit.ties, fit.coefficients.names, "the event")]
    elif isinstance(fit, CSCFit):
        tests = _csc_tests(fit, transform)
    elif isinstance(fit, FineGrayFit):
        _converged(fit)
        tests = [_fg_test(fit, transform)]
    else:
        raise InvalidTypeError("ph_test() takes a model fitted by cox(), csc() with a Cox baseline, or fg()")
    several, size = len(tests) > 1, len(tests[0].table)
    for r in tests if transform == "km" else ():
        why = km_zero(r.time, r.x)
        if why:
            warn(f"ph_test(){f', {r.label}' if several else ''}: {why}")
    cause = np.repeat(np.arange(1, len(tests) + 1), size) if several else np.full(size, np.nan)
    table = Table({"cause": cause, **{c: np.concatenate([r.table[c] for r in tests]) for c in ("term", "chisq", "df", "p")}})
    return PHTest(tests=tests, transform=transform, table=table, _record=Record("ph_test", {"transform": transform}))
