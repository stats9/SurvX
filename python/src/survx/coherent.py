"""cif_coherent(): port of r/R/zzi-coherent.R, coherent cumulative incidences from separately fitted models (ADR-036)."""
import math

import numpy as np

from . import _core
from . import _format as fmt
from ._args import _finite, _numbers, public
from ._errors import InvalidInputError, InvalidTypeError, check
from ._formula import some_rows, sx_new_offset, sx_new_strata, sx_new_x
from ._lib import lib
from ._models import codes_of, no_supermodel
from ._plot._curves import percent_text
from ._plot._figure import MARKERS, PALETTE, figure
from ._references import TOPICS
from ._result import Result
from ._rng import resolve_seed
from ._settings import Record
from .binjoint import BinRegJointFit
from .binreg import BinRegFit
from .csc import CSCFit, ParCSCFit
from .directcif import DirectCIFFit
from .fg_path import SurvXFGPath
from .rforest import SurvXForest
from .finegray import FineGrayFit
from .frailty import FrailtyFit
from .methods import upper_quantile
from .metrics import _level
from .pseudo import PseudoGLMFit
from .results import NamedMatrix, Table

GRID = 500                                   # equally spaced times added to those of the data for the projection without intervals
SAME = ("time", "status", "entry", "weights", "cluster")
REFUSED = {"coef": "the models are not changed; use coef() of each fit", "vcov": "the models are not changed; use vcov() of each fit",
           "logLik": "there is no likelihood", "predict": "call cif_coherent() with the new data", "residuals": "use residuals() of each fit",
           "nobs": "use nobs() of each fit", "formula": "use formula() of each fit", "update": "update the fits and call cif_coherent() again",
           "model.matrix": "use model.matrix() of each fit"}
SEPARATE, TOTALS = "Cause {} (separate)", ("Total (coherent)", "Total (separate)")


# ---------------------------------------------------------------------------------------------- the causes of the models
def _parts(fit, cause):
    """The causes that one model gives, as (fit, cause, label); cause: the one asked for, or None."""
    def own(k, label):
        if cause is not None and cause != k:
            raise InvalidInputError(f"the model named '{cause}' was fitted for cause {k}, not for cause {cause}")
        return [(fit, int(k), label)]

    def many(ks, label):
        if cause is not None:
            if cause not in ks:
                raise InvalidInputError(f"{label}: there is no cause {cause}")
            ks = [cause]
        return [(fit, int(k), label) for k in ks]
    no_supermodel(fit, "cif_coherent()")
    if isinstance(fit, FineGrayFit):
        return own(fit.cause, "Fine-Gray")
    if isinstance(fit, FrailtyFit):
        if fit.fg_cause is None:
            raise InvalidInputError("cif_coherent() takes cumulative incidences; this frailty model is a model of the survival function. Fit fg() with frailty()")
        return own(fit.fg_cause, "Fine-Gray with frailty")
    if isinstance(fit, DirectCIFFit):
        return many([fit.interest] if fit.estimation == "weighted" else range(1, fit.K + 1), "directcif")
    if isinstance(fit, CSCFit):
        return many(range(1, fit.K + 1), "cause-specific Cox")
    if isinstance(fit, ParCSCFit):
        return many(range(1, fit.K + 1), "parametric cause-specific")
    if isinstance(fit, SurvXForest):
        if fit.family != "competing":
            raise InvalidInputError("cif_coherent() takes a random forest only when it was fitted to competing risks")
        return many(range(1, fit.ncause + 1), "random forest")
    if isinstance(fit, SurvXFGPath):
        return own(fit.cause, "penalised Fine-Gray")
    if isinstance(fit, (BinRegFit, BinRegJointFit, PseudoGLMFit)):
        raise InvalidTypeError("cif_coherent() needs predicted curves; cifreg_binom() and pseudo_glm() model the risk at chosen times only. Use fg() or directcif()")
    raise InvalidTypeError(f"cif_coherent() takes models of cumulative incidences (fg(), directcif(), csc(), rforest()); an object of class '{type(fit).__name__}' is not one")


def _curve(part, newdata, at):
    fit, cause, _ = part
    if isinstance(fit, (FineGrayFit, SurvXFGPath)):
        return fit.predict(newdata, at).values
    if isinstance(fit, SurvXForest):
        return fit.predict(newdata, times=at, type="cif", cause=cause).values
    return (fit.predict(newdata, at, type="cif") if isinstance(fit, FrailtyFit) else fit.predict(newdata, at, cause=cause)).values


# ---------------------------------------------------------------------------------------------- calls of the core
def _influence(fit, threads):
    """The influence of the case weights of an fg() fit on its baseline and coefficients (Zhang, Zhang and Fine 2011)."""
    rows, (code, nc) = fit._rows(), (None, 0) if fit.cluster is None else codes_of(fit.cluster)
    p, units, m = rows.p, nc or rows.n, np.zeros(1, dtype=np.int32)

    def call(size, query):
        out = dict(beta=np.zeros(p), zref=np.zeros(p), time=None if query else np.empty(size), stratum=np.zeros(max(size, 1), dtype=np.int32), cumhaz=np.empty(max(size, 1)),
                   infl_beta=np.empty(1 if query else units * p), infl_cumhaz=np.empty(1 if query else units * size))
        check(lib.sc_fg_baseline_influence(*rows.args(), code, nc, 100, 1e-10, m, *out.values(), threads), "influence of the Fine-Gray baseline")
        return out
    call(0, True)
    return {**call(int(m[0]), False), "m": m.copy(), "p": np.array([p], dtype=np.int32), "units": units}


def _with_intervals(fits, newdata, times, tau, B, seed, gamma, level, threads):
    """Estimates, standard errors and intervals of K fg() fits for the rows of newdata (sc_cif_coherent)."""
    K, nt = len(fits), len(times)
    inf = [_influence(f, threads) for f in fits]
    frames = [f._frame for f in fits]
    X = [np.ascontiguousarray(sx_new_x(f, newdata)[0]) for f in frames]
    if not all(np.isfinite(x).all() for x in X):
        raise InvalidInputError("newdata has missing values in the covariates of a model")
    nn = len(X[0])
    # offsets and strata: one row per subject, one column per model
    offset, strata = [sx_new_offset(f, newdata) for f in frames], [sx_new_strata(f, newdata) for f in frames]
    offset = None if all(o is None for o in offset) else np.column_stack([np.zeros(nn) if o is None else np.asarray(o, dtype=np.float64) for o in offset]).reshape(-1)
    strata = None if all(s is None for s in strata) else np.column_stack([np.zeros(nn, dtype=np.int32) if s is None else np.asarray(s, dtype=np.int32) for s in strata]).reshape(-1)
    of = lambda key: np.concatenate([i[key] for i in inf])
    out = [np.empty(nn * K * nt) for _ in range(5)] + [np.empty(nn * K), np.empty(nn), np.empty(nn)]
    check(lib.sc_cif_coherent(K, inf[0]["units"], of("m"), of("p"), of("time"), of("stratum"), of("cumhaz"), of("infl_cumhaz"), of("infl_beta"), of("beta"), of("zref"),
                              nn, np.concatenate([x.reshape(-1) for x in X]), offset, strata, nt, times, tau, B, seed, gamma, level, *out, threads), "coherent cumulative incidences")
    return dict(zip(("F", "se", "G", "lower", "upper", "levels", "removed", "kappa"), out))


def _projected(parts, newdata, times, tau):
    """The separate and the coherent incidences without intervals (sc_cif_project), from the curves at the times of the data and a regular grid."""
    used = np.ascontiguousarray(np.concatenate([times, *(np.asarray(f.time, dtype=np.float64) for f, _, _ in parts if getattr(f, "time", None) is not None)]))
    grid, m = np.empty(len(used) + GRID), np.zeros(1, dtype=np.int32)
    check(lib.sc_cif_grid(len(used), used, tau, GRID, grid, m), "time grid")
    grid = grid[:int(m[0])].copy()
    A = np.ascontiguousarray(np.stack([_curve(p, newdata, grid) for p in parts], axis=1))         # subjects x causes x times
    if not np.isfinite(A).all():
        raise InvalidInputError("a model gave missing predictions for newdata")
    nn, K, nt = len(A), len(parts), len(times)
    F, G, levels, removed = np.empty(nn * K * nt), np.empty(nn * K * nt), np.empty(nn * K), np.empty(nn)
    check(lib.sc_cif_project(nn, K, len(grid), grid, tau, A.reshape(-1), nt, times, F, G, levels, removed), "coherent cumulative incidences")
    return dict(F=F, G=G, levels=levels, removed=removed)


# ---------------------------------------------------------------------------------------------- the class
class SurvXCoherentCIF(Result):
    """The result of :func:`cif_coherent`. Attributes: ``estimates`` (a table with one row per subject, cause and time: ``cif``, ``se``, ``lower``,
    ``upper`` of the separate model and ``coherent``, ``coherent_lower``, ``coherent_upper``), ``levels`` (subjects by causes), ``removed`` (the removed
    area of every subject; 0: nothing changed), ``kappa``, ``causes``, ``models``, ``times``, ``tau``, ``level``, ``interval``, ``B``, ``gamma`` and ``n``."""
    _r_class = "SurvXCoherentCIF"
    _slots = ("settings", "model_call", "estimates", "levels", "removed", "kappa", "causes", "models", "times", "tau", "level", "interval", "B", "gamma", "n")

    def _undefined_text(self, generic):
        if generic in REFUSED:
            return f"{generic}() is not defined for coherent incidences: {REFUSED[generic]}"
        if generic == "simulate":
            return ("simulate() is not defined for the result of cif_coherent(), which is not a model of the event times; use simulate() of a fitted model "
                    "or sim_surv()")
        return super()._undefined_text(generic)

    def _method_keys(self):
        return list(TOPICS["cif_coherent"])

    @property
    def _changed(self):
        return self.removed > 0

    def __repr__(self):
        show, n = 12, len(self.estimates)
        out = [f"Coherent cumulative incidences of {len(self.causes)} causes up to tau = {fmt.format_real([self.tau])[0]} ",
               "Models: " + "; ".join(f"cause {k}: {m}" for k, m in zip(self.causes, self.models)),
               f"{np.count_nonzero(self._changed)} of {self.n} subject(s) had incidences that add up to more than 1 and were changed",
               f"{percent_text(self.level)} intervals (coherent: symmetric, {self.B} multiplier draws)" if self.interval else "No intervals", ""]
        names = [k for k in self.estimates.names if self.interval or k in ("subject", "cause", "time", "cif", "coherent")]
        cells = [np.array(fmt.format_column(self.estimates[k][:show], 4), dtype=object) for k in names]
        out.append(fmt.print_frame(names, cells, [""] * min(n, show)))
        if n > show:
            out.append(f"... {n - show} more rows in as.data.frame()")
        return "\n".join(out)

    def summary(self):
        """A table with one row per subject: whether its incidences were changed, the removed area, the level of every cause and, with intervals, kappa."""
        d = {"subject": np.arange(1, self.n + 1), "changed": self._changed, "removed_area": self.removed,
             **{f"level.{k}": self.levels.values[:, j] for j, k in enumerate(self.causes)}}
        return Table({**d, "kappa": self.kappa} if self.interval else d)

    def to_frame(self):
        """The estimates as a pandas data frame."""
        return self.estimates.to_frame()

    @public()
    def confint(self, parm=None, level=None):
        """The intervals of the coherent incidences: a table with subject, cause, time, coherent, coherent_lower and coherent_upper.

        parm: numbers of subjects; None: all. level: only the level of the call is available.
        """
        if not self.interval:
            raise InvalidInputError("this result has no intervals (they need fg() fits and interval = TRUE)")
        if level is not None and _level(level) != self.level:
            raise InvalidInputError(f"the intervals were computed at level {fmt.as_character_num(self.level)}; call cif_coherent(level = ...) again")
        rows = np.ones(len(self.estimates), dtype=bool)
        if parm is not None:
            x = None if isinstance(parm, (bool, np.bool_)) else _numbers(parm)
            if not _finite(x) or not all(k.is_integer() and 1 <= k <= self.n for k in x):
                raise InvalidInputError(f"parm must be numbers of subjects (rows of newdata), from 1 to {self.n}")
            rows = np.isin(self.estimates["subject"], x)
        return Table({k: self.estimates[k][rows] for k in ("subject", "cause", "time", "coherent", "coherent_lower", "coherent_upper")})

    # ---- the figure
    @figure(omit=("interval", "shade"))
    def plot(self, d, subject=1, conf_int=True, original=True, total=True):
        """The curves of one subject: the separate and the coherent incidence of every cause, and their totals.

        Parameters
        ----------
        subject : int
            The number of the subject as in the column ``subject`` of the estimates: the row of newdata, counted from 1.
        conf_int : bool
            Bands with the intervals of the coherent curves, where they were computed.
        original : bool
            The curves of the separate models (dashed).
        total : bool
            The sums over the causes (dotted); that of the coherent curves cannot exceed 1.
        reference : bool
            The line at an incidence of 1.
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale, yscale
            Limits, ticks and scales of the axes.
        legend : bool or dict
            False: no legend; a dict sets loc, ncol, title, labels, order, lwd, fontsize.
        col, lty, lwd, marker : one value or one for every curve
            Colour, line type, width and marker of the curves in the order of the legend.
        alpha, ax, figsize, style
            Opacity of the bands, axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        x = None if isinstance(subject, (bool, np.bool_)) else _numbers(subject)
        if not _finite(x) or len(x) != 1 or not x[0].is_integer() or not 1 <= x[0] <= self.n:
            raise InvalidInputError(f"subject must be one row number of newdata, from 1 to {self.n}")
        e, K, nt, t = self.estimates, len(self.causes), len(self.times), self.times
        rows = e["subject"] == int(x[0])
        part = lambda name: np.ascontiguousarray(e[name][rows].reshape(K, nt))
        sep, coh, band = part("cif"), part("coherent"), conf_int and self.interval
        names = [f"Cause {k}" for k in self.causes] + ([SEPARATE.format(k) for k in self.causes] if original else [])
        curves, colours = [*coh, *(sep if original else ())], [PALETTE[k % len(PALETTE)] for k in range(K)] * (2 if original else 1)
        lines = ["-"] * K + [(0, (5, 2))] * (K if original else 0)
        if total:
            for name, M, colour in ((TOTALS[0], coh, "#000000"), (TOTALS[1], sep, "#8C8C8C"))[:2 if original else 1]:
                names.append(name)
                curves.append(_totals(M))
                colours.append(colour)
                lines.append((0, (1, 1.4)))
        d.o["interval"] = band
        d.texts(xlab="Time", ylab="Cumulative incidence",
                subtitle=f"Cumulative incidences made coherent: subject {int(x[0])}, horizon {fmt.format_real([self.tau], trim=True)[0]}"
                + (f", {percent_text(self.level)} intervals of the coherent curves" if band else ""))
        d.series(names, col=colours, lty=lines)
        ax, = d.panels()
        d.reference_line(ax, y=1)
        for i, y in enumerate(curves):
            if i < K and band:
                lower, upper = part("coherent_lower")[i], part("coherent_upper")[i]
                if nt > 1:
                    d.band(ax, i, t, lower, upper, step=True)
                else:
                    d._keep(d.bands, i, ax.vlines(t, lower, upper, color=d.col[i], linewidth=d.lwd[i]))
            if nt == 1:
                d.marker[i] = d.marker[i] or MARKERS[i % len(MARKERS)]
            d.step(ax, i, t, y)
        if d.limits["x"] is None and d.scale["x"] != "log":
            ax.set_xlim(left=0)
        if d.limits["y"] is None and d.scale["y"] != "log":
            ax.set_ylim(0, max(1.02, ax.get_ylim()[1]))
        n = len(names)
        return Table({"curve": np.repeat(np.array(names, dtype=object), nt), "time": np.tile(t, n), "value": np.concatenate(curves),
                      "lower": np.concatenate([part("coherent_lower").reshape(-1), np.full((n - K) * nt, np.nan)]),
                      "upper": np.concatenate([part("coherent_upper").reshape(-1), np.full((n - K) * nt, np.nan)])})


def _totals(M):
    """The sums over the causes (rows) at every time."""
    T = np.ascontiguousarray(M.T)
    out = np.empty(T.size)
    check(lib.sc_cumsum_rows(*T.shape, T.reshape(-1), -1.0, out), "running sums")
    return out.reshape(T.shape)[:, -1]


# ---------------------------------------------------------------------------------------------- the function
@public()
def cif_coherent(*fits, newdata, times, tau=None, interval=None, level=0.95, B=2000, gamma=0.5, rng=None, threads=1):
    """Coherent cumulative incidences from separately fitted models.

    Incidences predicted by models fitted one cause at a time, such as one :func:`fg` model per cause, can add up to more than one, which is impossible.
    The predicted curves of every subject are replaced by the nearest curves that are non-decreasing and add up to at most one up to the horizon tau. The
    models and their coefficients are not changed.

    Use it when separate models of the cumulative incidence are reported together as risks of one subject (Austin et al. 2022). When only coherent risks
    are needed and the subdistribution hazard ratios are not, use :func:`csc`, which is coherent by construction.

    Parameters
    ----------
    *fits : fits
        Two or more fitted models of different causes: :func:`fg` (also with ``frailty()``), :func:`fg_path` at its chosen lambda, :func:`rforest` of competing risks, :func:`directcif`,
        :func:`csc`. A dict such as ``{2: fit}`` takes that cause of a model that holds several causes; otherwise all its causes are used. A part of the
        causes of the data is allowed.
    newdata : data frame or dict of columns
        The subjects, one per row, with the variables of every model.
    times : array-like
        Non-negative times at which the incidences are returned.
    tau : float or None
        Horizon up to which the curves are made coherent, at least the largest of the times. None: the largest of the times.
    interval : bool or None
        Confidence intervals: possible only when every model is an :func:`fg` fit without ``frailty()``, all fitted to the same rows. None: yes in that
        case.
    level : float
        Confidence level.
    B : int
        Number of multiplier draws of the intervals, at least 100.
    gamma : float
        Constant of the rule that decides which constraints are treated as active in the intervals (Fang and Santos 2019), between 0 and 1.
    rng : int or numpy.random.Generator
        Required for the intervals. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.
    threads : int
        Number of threads for the intervals, at most 1024; the results do not depend on it.

    Returns
    -------
    SurvXCoherentCIF
        With ``estimates``, ``levels``, ``removed``, ``summary()``, ``confint()``, ``to_frame()`` and ``plot(subject)``. It is not a fitted model:
        ``coef()``, ``vcov()``, ``predict()`` and the like stop with a message; use them on the fits.

    Notes
    -----
    The coherent curves are G_k(t) = min(F_k(t), c_k) with levels c_k that add up to one; every curve with a level above zero loses the same area. The
    result is a projection on a closed convex set (Zarantonello 1971): for any coherent true incidences the summed integrated squared error of G is not
    larger than that of F. Subjects whose incidences at tau add up to at most one are not changed; a large removed area means that the models disagree
    and should be checked. The separate incidences have complementary log-log limits, the coherent ones symmetric limits from multiplier draws. A curve
    that is set to zero altogether has missing limits. Sources: ``sx_references("cif_coherent")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> x = r.normal(size=300)
    >>> t1, t2, end = r.exponential(7 * np.exp(-0.8 * x)), r.exponential(10 * np.exp(0.5 * x)), r.uniform(0, 15, 300)
    >>> time = np.minimum(np.minimum(t1, t2), end)
    >>> data = {"time": time, "status": np.where(time == end, 0, np.where(t1 < t2, 1, 2)), "x": x}
    >>> f1, f2 = (survx.fg("Event(time, status) ~ x", data, cause=k) for k in (1, 2))
    >>> res = survx.cif_coherent(f1, f2, newdata={"x": [0, 2.5]}, times=range(1, 13), B=200, rng=1)
    >>> len(res.estimates), res.levels.values.shape
    (48, (2, 2))
    """
    if not fits:
        raise InvalidInputError("cif_coherent() needs fitted models")
    parts = []
    for f in fits:
        if isinstance(f, dict) and not hasattr(f, "_r_class"):
            for k, v in f.items():
                name = _numbers(int(k)) if isinstance(k, str) and k.isdigit() else None if isinstance(k, (str, bool)) else _numbers(k)
                if not _finite(name) or not name[0].is_integer():
                    raise InvalidInputError(f"a dict of fits has the numbers of the causes as its keys, such as {{2: fit}}, not {k!r}")
                parts += _parts(v, int(name[0]))
        else:
            parts += _parts(f, None)
    if len(parts) < 2:
        raise InvalidInputError("cif_coherent() needs the incidences of at least two causes")
    causes = [k for _, k, _ in parts]
    if len(set(causes)) < len(causes):
        raise InvalidInputError(f"every cause may be given once only; given: {', '.join(map(str, causes))}")
    parts = sorted(parts, key=lambda p: p[1])
    causes = np.array(sorted(causes), dtype=np.int64)
    if newdata is None:
        raise InvalidInputError("newdata must be a data frame with at least one row")
    newdata = some_rows(newdata)
    t = _numbers(times)
    if not _finite(t) or any(v < 0 for v in t):
        raise InvalidInputError("times must be finite numbers that are not negative")
    times = np.unique(np.array(t, dtype=np.float64))
    h = [float(times[-1])] if tau is None else _numbers(tau)
    if not _finite(h) or len(h) != 1 or not (h[0] > 0 and h[0] >= times[-1]):
        raise InvalidInputError("tau must be a positive number not smaller than the largest of the times")
    tau, all_fg = h[0], all(isinstance(f, FineGrayFit) for f, _, _ in parts)
    if interval is not None and not isinstance(interval, (bool, np.bool_)):
        raise InvalidTypeError("interval must be True, False or None")
    if interval and not all_fg:
        raise InvalidInputError("confidence intervals are available only when every model is an fg() fit without frailty(); use interval = FALSE for the point estimates")
    interval = all_fg if interval is None else bool(interval)
    B, K, nt, kappa, seed, source = int(B), len(parts), len(times), None, None, None
    if interval:
        seed, source = resolve_seed(rng), "generator" if isinstance(rng, np.random.Generator) else "user"
        if B < 100:
            raise InvalidInputError("B must be a whole number of at least 100")
        models = [f for f, _, _ in parts]
        for s in SAME:
            first = getattr(models[0], s)
            if not all((getattr(f, s) is None) == (first is None) and (first is None or np.array_equal(getattr(f, s), first)) for f in models[1:]):
                raise InvalidInputError(f"intervals need all models fitted to the same subjects: the {s} of the fits differ (missing values in the covariates of one model "
                                        "remove rows from it only)")
        r = _with_intervals(models, newdata, times, tau, B, seed, float(gamma), float(level), int(threads))
        lower, upper = _core.cif_interval(r["F"], r["se"], upper_quantile(level))
        est, kappa = {"cif": r["F"], "se": r["se"], "lower": lower, "upper": upper, "coherent": r["G"], "coherent_lower": r["lower"], "coherent_upper": r["upper"]}, r["kappa"]
    else:
        r = _projected(parts, newdata, times, tau)
        none = np.full(len(r["F"]), math.nan)
        est = {"cif": r["F"], "se": none, "lower": none, "upper": none, "coherent": r["G"], "coherent_lower": none, "coherent_upper": none}
    nn, labels = len(r["removed"]), [m for _, _, m in parts]
    table = Table({"subject": np.repeat(np.arange(1, nn + 1), K * nt), "cause": np.tile(np.repeat(causes, nt), nn), "time": np.tile(times, nn * K), **est})
    given = {"newdata": newdata, "times": times, "tau": tau, "interval": interval, "level": float(level), "B": B, "gamma": float(gamma), "threads": int(threads), "rng": None}
    record = Record("cif_coherent", given, extra={"models": [f"cause {k}: {m}" for k, m in zip(causes, labels)]}, seed=seed, seed_from=source)
    shown = {"times": times.tolist() if nt <= 12 else f"<{nt} times>", "tau": tau, "interval": interval, "level": float(level), "B": B, "gamma": float(gamma)}
    call = f"cif_coherent({', '.join(['*fits', 'newdata=newdata', *(f'{k}={v}' for k, v in shown.items())])})"
    return SurvXCoherentCIF(settings=record, _record=record, model_call=call, estimates=table, levels=NamedMatrix(r["levels"].reshape(nn, K), None, [f"cause {k}" for k in causes]),
                            removed=r["removed"], kappa=kappa, causes=causes, models=labels, times=times, tau=tau, level=float(level), interval=interval,
                            B=B if interval else 0, gamma=float(gamma), n=nn)
