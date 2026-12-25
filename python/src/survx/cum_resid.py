"""cum_resid_test(): tests of a direct model of the cumulative incidence by cumulative residuals (r/R/cum_resid.R)."""
import ctypes

import numpy as np

from . import _render
from ._args import _numbers, public
from ._errors import ConvergenceError, InvalidInputError, InvalidTypeError, NoEventsError, check
from ._lib import lib
from ._plot._figure import GREY, figure
from ._result import Result
from ._rng import resolve_seed
from ._settings import Record
from .directcif import DirectCIFFit
from .results import NamedVector, RList, Table

TYPES = ("time", "covariate", "link", "omnibus")
NOT_PD = "cum_resid_test(): the information matrix of the fit is not positive definite"
SUMS = "Check the sum of the fitted incidences (cif_plot()) and refit with a model whose incidences add to at most 1"
SOURCE = "Cumulative-residual check of a direct parametric model of the cumulative incidence (Li, Scheike and Zhang 2015)"
WHAT = {"covariate": ("Cumulative residuals over each continuous covariate", "a functional form of the covariate that the model does not capture"),
        "link": ("Cumulative residuals over the linear predictor", "a link or linear form that does not fit"),
        "omnibus": ("Omnibus process over time and each continuous covariate", "a functional form or an effect that changes with time")}


class _Call:
    """The process of a joint or weighted fit in the core; the draws are the same for every process of one test."""

    def __init__(self, fit, type, B, seed, nkeep, max_grid, max_grid_t):
        self.weighted, self.type = fit.estimation == "weighted", type
        (n, p, K), model, clusters = fit._model_args()
        theta = fit.coefficients.values
        if self.weighted:
            cz, tz = fit.cens_z, fit.trunc_z
            pc, pt = (0 if z is None else z.shape[1] for z in (cz, tz))
            self.head = (n, p, 1, fit.interest, *model, fit.cens_group, int(pc > 0), pc, cz, pt, tz, int(fit.entry_weights == "geskus"), 500, 1e-10, theta, *clusters)
        else:
            self.head = (n, p, K, *model, theta, *clusters)
        self.P, self.draws, self.nkeep, self.grid, self.grid_t = len(theta), (B, 0, ctypes.c_ulonglong(seed), nkeep), nkeep, max_grid, max_grid_t

    def _check(self, rc, cause, term):
        t, w = self.type, self.weighted
        if rc == -3:
            raise NoEventsError(f'cum_resid_test(type = "{t}"): the fit has fewer than three events of the cause of interest, or the covariate has fewer than three distinct '
                                "values" if w else "cum_resid_test(): fewer than three distinct event times" if t == "time" else
                                f'cum_resid_test(type = "{t}"): cause {cause} has fewer than three events, or {term} has fewer than three distinct values')
        if rc == -4:
            raise ConvergenceError(NOT_PD)
        if rc == -5:
            raise InvalidInputError(
                "cum_resid_test(): the likelihood of the weighted fit could not be evaluated for the process, or the estimated censoring and entry weights could not be "
                "differentiated (a weight that is zero or undefined); check the weights of the fit" if w else
                "cum_resid_test(): the likelihood of the data censored at some event time is not defined for this fit: the fitted cumulative incidences of the causes add to "
                f"more than 1 for some subject before that time, so the all-cause hazard implied by the model is not defined there. {SUMS}" if t == "time" else
                f"cum_resid_test(): the cause-specific hazard of cause {cause} is not defined for this fit: the fitted cumulative incidences of the causes add to 1 or more for "
                f"some subject, so the hazard implied by the model is not defined there. {SUMS}")
        if rc == -8:
            raise InvalidInputError("cum_resid_test(): this combination of censoring groups and entry times is not supported by the fit either")
        check(rc, "cum_resid_test")

    def over_time(self, group, G):
        """The score process of every parameter: grid, process and variance (time x parameter), scale, suprema and p-values of the parameters and of the groups,
        and the kept null paths (path x time x parameter)."""
        P, m, g = self.P, np.zeros(1, dtype=np.int32), self.grid
        grid, obs, sd, sup, p, sup_g, p_g = (np.empty(k) for k in (g, g * P, P, P, P, max(G, 1), max(G, 1)))
        sims, var = np.empty(max(self.nkeep, 1) * g * P), np.empty(g * P)
        f = lib.sc_directcif_cumres_time_w if self.weighted else lib.sc_directcif_cumres_time
        self._check(f(*self.head, g, group, G, *self.draws, m, grid, obs, sd, sup, p, sup_g, p_g, sims, var), None, None)
        k = int(m[0])
        kept = sims[: self.nkeep * k * P].reshape(self.nkeep, k, P).copy()
        return grid[:k].copy(), obs[: k * P].reshape(k, P).copy(), var[: k * P].reshape(k, P).copy(), sd, sup, p, sup_g, p_g, kept

    def over_values(self, cause, column, term):
        """The process over a covariate, or over the linear predictor (column None); "omnibus": over time as well."""
        gt, gz, mt, mz = self.grid_t + 1, self.grid, np.zeros(1, dtype=np.int32), np.zeros(1, dtype=np.int32)
        at, az, obs, sup, p, sims, var = (np.empty(k) for k in (gt, gz, gt * gz, 1, 1, max(self.nkeep, 1) * gt * gz, gt * gz))
        f = lib.sc_directcif_cumres_resid_w if self.weighted else lib.sc_directcif_cumres_resid
        self._check(f(*self.head, *(() if self.weighted else (cause,)), int(column is None), column or 0, int(self.type == "omnibus"), self.grid_t, gz, *self.draws, mt, mz, at, az,
                      obs, sup, p, sims, var), cause, term)
        a, b = int(mt[0]), int(mz[0])
        return RList(cause=cause, term=term, grid_t=at[:a].copy(), grid_z=az[:b].copy(), observed=obs[: a * b].reshape(a, b).copy(), variance=var[: a * b].reshape(a, b).copy(),
                     simulated=sims[: self.nkeep * a * b].reshape(self.nkeep, a, b).copy()), float(sup[0]), float(p[0])


def _several(name, v, whole):
    """The values given for a choice of panels as a list, or None."""
    if v is None:
        return None
    x = _numbers(v) if whole else [v] if isinstance(v, str) else list(v) if isinstance(v, (list, tuple, np.ndarray)) else None
    if not x or not all(k >= 1 and k.is_integer() if whole else isinstance(k, str) for k in x):
        raise InvalidInputError(f"{name} must be " + ("a whole number, 1 or larger" if whole else "names of coefficients or processes of the test"))
    return [int(k) for k in x] if whole else x


class CumResidTest(Result):
    """The result of :func:`cum_resid_test`. Attributes: ``table`` (cause, term, stat, p), ``type``, ``estimation``, ``B``, ``index`` (cause, term and role of
    the parameters). For ``type="time"``: ``grid`` (times), ``observed`` and ``variance`` (time x parameter; standardised by ``sd``) and ``simulated`` (path x
    time x parameter). For the other types ``observed`` is a list with, for every cause and covariate, ``cause``, ``term``, ``grid_t``, ``grid_z``, ``observed``,
    ``variance`` (time x value) and ``simulated`` (path x time x value)."""
    _r_class = "CumResidTest"
    _slots = ("settings", "table", "type", "estimation", "B", "grid", "observed", "variance", "simulated", "sd", "index")

    def _undefined_text(self, generic):
        if generic == "predict":
            return "predict() is not defined for the result of cum_resid_test(); use print(), plot() and to_frame()"
        return (f"{generic}() is not defined for the result of cum_resid_test(), which is an estimator or a table and not a regression model; "
                "use print(), plot() and to_frame()")

    def _method_keys(self):
        return ["li2015", "lin_wei_ying1993", "jeong_fine2007"]

    def summary(self):
        """The object itself: the print is the summary."""
        return self

    def to_frame(self):
        """The table as a pandas data frame: cause, term, stat and p."""
        return self.table.to_frame()

    def __repr__(self):
        t, time = self.table, self.type == "time"
        out = [SOURCE, f"Score process over time, supremum test, {self.B} multiplier realisations, {len(self.grid)} time points; {self.estimation} fit" if time else
               f"{WHAT[self.type][0]}, supremum test, {self.B} multiplier realisations; {self.estimation} fit", ""]
        out += _render.table_lines({"cause": t["cause"], "term": t["term"], "sup": _render.num(t["stat"], 3), "p": _render.pval(t["p"])})
        bad = [(k, v) for k, v, p in zip(t["cause"], t["term"], t["p"]) if p < 0.05]
        names = ", ".join(f"all coefficients of cause {k}" if time and v == "all" else f"{v} (cause {k})" for k, v in bad)
        if time:
            said = (f"evidence of an effect that changes with time for {names} (p < 0.05); plot() shows when." if bad else
                    "no evidence of an effect that changes with time (all p >= 0.05).")
        else:
            said = f"evidence of {WHAT[self.type][1]} for {names} (p < 0.05); plot() shows where." if bad else "no evidence of misfit (all p >= 0.05)."
        return "\n".join([*out, "", f"Reading: {said}", "", *_render.method_lines(self._method_keys())])

    def _processes(self, term, cause):
        """Title, name on the axis, grid, process and null paths of every panel."""
        if self.type == "time":
            at = np.flatnonzero(self.index["role"] == "beta").tolist()
            all_ = [(self.index["term"][j], int(self.index["cause"][j]), self.grid, self.observed[:, j], self.simulated[:, :, j]) for j in at]
        else:                                                    # the omnibus process is drawn over the covariate at the last time
            all_ = [(r.term, int(r.cause), r.grid_z, r.observed[-1], r.simulated[:, -1]) for r in self.observed]
        term, cause = _several("term", term, False), _several("cause", cause, True)
        lost = [v for v in term or [] if v not in {a[0] for a in all_}]
        if lost:
            raise InvalidInputError(f"plot(): no coefficient or process of the test has the term {', '.join(lost)}; terms: {', '.join(dict.fromkeys(a[0] for a in all_))}")
        lost = [str(k) for k in cause or [] if k not in {a[1] for a in all_}]
        if lost:
            raise InvalidInputError(f"plot(): cause {', '.join(lost)} was not tested; causes: {', '.join(dict.fromkeys(str(a[1]) for a in all_))}")
        out = [(f"{v} (cause {k})", *rest) for v, k, *rest in all_ if (term is None or v in term) and (cause is None or k in cause)]
        if not out:
            raise InvalidInputError("plot(): no " + ("coefficient" if self.type == "time" else "process") + " matches term and cause")
        return out

    @figure(omit=("interval", "shade", "xscale", "yscale"))
    def plot(self, d, term=None, cause=None, paths=True, grid=False):
        """The observed process against paths simulated under the model, one panel per coefficient, or per cause and covariate.

        The model fits when the observed process looks like one of the simulated paths; where it leaves them, the place on the axis shows when the effect
        changes, or for which values of the covariate the form is wrong.

        Parameters
        ----------
        term : str, list of str or None
            Coefficients or covariates that are drawn; None: all.
        cause : int, list of int or None
            Causes that are drawn; None: all.
        paths : bool
            The simulated paths (``nkeep`` of :func:`cum_resid_test`).
        grid : bool
            Light grid lines.
        reference : bool
            The line at zero.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`; ``col``, ``lty`` and ``lwd`` are those of the observed process.

        Returns
        -------
        FigureResult
            ``plot_data()`` has the observed processes: panel, x and process.
        """
        time, shown = self.type == "time", self._processes(term, cause)
        d.texts(subtitle="Observed score process (solid) against simulated null paths (dashed): the observed path should stay inside the bundle" if time else
                f"Cumulative residuals over the {'linear predictor' if self.type == 'link' else 'covariate'}{' at the last time of the omnibus process' if self.type == 'omnibus' else ''}"
                " (solid) against simulated null paths (dashed)",
                xlab="Time" if time else "Value of the linear predictor" if self.type == "link" else "Value of the covariate of the panel",
                ylab="Standardised score process" if time else "Cumulative residual")
        d.series(["observed process"])
        d.listed = []
        how = "default" if time else "steps-post"
        for ax, (_, x, y, sims) in zip(d.panels([s[0] for s in shown]), shown):
            if grid:
                ax.grid(color="#E6E6E6", linewidth=0.6)
                ax.set_axisbelow(True)
            if paths:
                for s in sims:
                    ax.plot(x, s, color="#7F7F7F", alpha=0.6, linewidth=0.6, linestyle=(0, (4, 3)), drawstyle=how, zorder=1)
            d.line(ax, 0, x, y, step=not time)
            if d.on("reference"):
                ax.axhline(0, color=GREY, linewidth=0.8, linestyle=":", zorder=0.5)
        return Table({"panel": np.repeat(np.array([s[0] for s in shown], dtype=object), [len(s[1]) for s in shown]), "x": np.concatenate([s[1] for s in shown]),
                      "process": np.concatenate([s[2] for s in shown])})


@public(type=TYPES)
def cum_resid_test(fit, type="time", B=1000, rng=None, max_grid=200, nkeep=20, max_grid_t=20):
    """Tests of a direct model of the cumulative incidence by cumulative residuals.

    The residuals of a :func:`directcif` fit are summed over time, over the values of a covariate or of the linear predictor, or over both. Under the model
    the sum stays near zero; its largest absolute value is compared with simulated paths (Li, Scheike and Zhang 2015). The type says what is looked for: an
    effect that changes with time ("time"), a wrong form of a covariate ("covariate"), a wrong link ("link"), or any of them ("omnibus").

    Use it after :func:`directcif`, before the effects are reported. For a Fine-Gray model use :func:`ph_test`.

    Parameters
    ----------
    fit : DirectCIFFit
        A converged fit with ``estimation="joint"`` or ``"weighted"`` and without interval-censored times.
    type : {"time", "covariate", "link", "omnibus"}
        The process. "covariate" and "omnibus" use every covariate with more than two distinct values.
    B : int
        Number of simulated paths, 100 or more.
    rng : int or numpy.random.Generator
        Required. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.
    max_grid : int
        Largest number of points of the process, 2 or more: event times, or values of the covariate.
    nkeep : int
        Number of simulated paths kept for the figure.
    max_grid_t : int
        Largest number of times of the omnibus process. No effect on the other types.

    Returns
    -------
    CumResidTest
        With ``table`` (cause, term, stat, p), ``to_frame()`` and ``plot(term, cause)``.

    Notes
    -----
    p is (1 + number of simulated suprema at least as large as the observed one) / (B + 1). For "time" there is one test per coefficient and, for a cause with
    several, the test "all" of their sum. The process of a coefficient is the efficient score: the part that the parameters of the baseline explain is
    removed, so the test does not depend on the origin of the covariates. This, and the use of the published processes for a parametric model, are extensions
    that were checked against the jackknife and by simulation.

    In a joint fit a wrong model of one cause can also reject the other cause, because both share one likelihood; the weighted fit tests the cause of interest
    alone and includes the estimation of the censoring and entry weights. A joint fit whose incidences add to more than 1 for some subject implies no hazard and
    is refused. The tests over covariates are slightly conservative in small samples. Sources: ``sx_references("cum_resid_test")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(4)
    >>> x, end = r.uniform(-1, 1, 300), r.uniform(0, 8, 300)
    >>> relapse, death = r.exponential(6 * np.exp(-0.5 * x)), r.exponential(9, 300)
    >>> time = np.minimum(np.minimum(relapse, death), end)
    >>> data = {"time": time, "status": np.where(time == end, 0, np.where(relapse < death, 1, 2)), "x": x}
    >>> fit = survx.directcif("Event(time, status) ~ x", data, estimation="weighted")
    >>> test = survx.cum_resid_test(fit, B=200, rng=1)
    >>> bool(0 < test.table["p"][0] <= 1)
    True
    >>> figure = test.plot()                                                     # doctest: +SKIP
    """
    if not isinstance(fit, DirectCIFFit):
        raise InvalidTypeError(f"cum_resid_test() takes a directcif() fit (an object of class '{fit.__class__.__name__}' was given); for a Fine-Gray model use ph_test()")
    if fit.estimation == "constrained":
        raise InvalidInputError('cum_resid_test() is available for estimation = "joint" and "weighted" (the fit has estimation = "constrained"); the likelihood of the '
                                "constrained model has no counting-process residual to cumulate")
    if not fit.converged:
        raise ConvergenceError("cum_resid_test(): the fit did not converge, so its estimate cannot be checked")
    if fit.interval is not None:
        raise InvalidInputError("cum_resid_test(): the fit has interval-censored times; the process needs exact event times")
    B, max_grid, nkeep, max_grid_t = int(B), int(max_grid), int(nkeep), int(max_grid_t)
    if B < 100:
        raise InvalidInputError("B must be a whole number of at least 100")
    for name, v in (("max_grid", max_grid), *((("max_grid_t", max_grid_t),) if type != "time" else ())):
        if v < 2:
            raise InvalidInputError(f"{name} must be a whole number of at least 2")
    nkeep, seed = min(nkeep, B), resolve_seed(rng)
    if fit.X.shape[1] == 0:
        raise InvalidInputError("cum_resid_test(): the model has no covariates, so there is no effect to check")
    core, index = _Call(fit, type, B, seed, nkeep, max_grid, max_grid_t), fit.index
    record = Record("cum_resid_test", {"type": type, "B": B, "rng": None, "max_grid": max_grid, "nkeep": nkeep, "max_grid_t": max_grid_t}, seed=seed,
                    seed_from="generator" if isinstance(rng, np.random.Generator) else "user")
    common = dict(settings=fit.settings, type=type, estimation=fit.estimation, B=B, index=index, _record=record)
    beta = index["role"] == "beta"
    causes = [fit.interest] if fit.estimation == "weighted" else np.unique(index["cause"][beta]).tolist()
    if type == "time":
        several, group = fit.X.shape[1] > 1, np.full(len(beta), -1, dtype=np.int32)
        for g, k in enumerate(causes if several else []):
            group[beta & (index["cause"] == k)] = g
        grid, obs, var, sd, sup, p, sup_g, p_g, sims = core.over_time(group, len(causes) if several else 0)
        rows = []
        for g, k in enumerate(causes):
            rows += [(k, index["term"][j], sup[j], p[j]) for j in np.flatnonzero(beta & (index["cause"] == k))] + ([(k, "all", sup_g[g], p_g[g])] if several else [])
        out = dict(grid=grid, observed=obs, variance=var, simulated=sims, sd=NamedVector(sd, fit.coefficients.names))
    else:
        columns = [None] if type == "link" else [j for j in range(fit.X.shape[1]) if len(np.unique(fit.X[:, j])) > 2]
        if not columns:
            raise InvalidInputError(f'cum_resid_test(type = "{type}"): the model has no continuous covariate (a covariate with more than two distinct values); the process over a '
                                    'covariate is defined for continuous covariates. Use type = "time" or "link"')
        parts = [core.over_values(k, j, "linear predictor" if j is None else fit._frame.colnames[j]) for k in causes for j in columns]
        rows, out = [(r.cause, r.term, stat, p) for r, stat, p in parts], dict(grid=np.empty(0), observed=[r for r, _, _ in parts])
    cause, term, stat, p = zip(*rows)
    table = Table({"cause": np.array(cause, dtype=np.int64), "term": np.array(term, dtype=object), "stat": np.array(stat), "p": np.array(p)})
    return CumResidTest(table=table, **out, **common)
