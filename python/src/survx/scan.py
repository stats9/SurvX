"""model_scan() (r/R/scan.R): every suitable model of the package fitted to one data set and compared. Orchestration only; the candidates are in
_scan_candidates.py, the folds and tables in _crossfit.py, the printed report and the HTML file in _scan_report.py."""
import warnings

import numpy as np

from . import _core, _crossfit, _ew, _scan_report
from ._args import public
from ._crossfit import Candidate
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check, warn
from ._evaluate import text
from ._lib import lib
from ._models import codes_of
from ._plot._figure import LINES, MARKERS, PALETTE, figure
from ._plot._rows import draw_rows
from ._references import TOPICS
from ._render import pval
from ._result import Generics, Result, UndefinedMethodError
from ._risk import fixed_time
from ._rng import resolve_seed
from ._scan_candidates import Model, coherent_risk, plateau, risk_of, select
from ._settings import Record
from ._validate import scalar, whole
from .compare import SXModel, no_model
from .cox import CoxFit
from .csc import CSCFit
from .finegray import FineGrayFit
from .frailty import FrailtyFit
from .methods import estimates
from .metrics import calibration
from .ph_test import ph_test
from .results import Table
from .rforest import SurvXForest

FIGURES = ("ranking", "fit", "brier", "calibration")
FRAMES = ("table", "per_time", "threshold")


# ---------------------------------------------------------------------------------------------- calls of the core
def _integral(grid, y):
    """The trapezoidal integral of y on the grid, y(0) = 0, divided by the last grid point."""
    out = np.empty(1)
    check(lib.sc_integrate_grid(len(grid), grid, np.ascontiguousarray(y), out), "integrated Brier score")
    return float(out[0])


def _mean_curve(grid, y):
    """The time average of a curve over the grid points where it is defined (integrated AUC; Heagerty and Zheng 2005, with uniform weights)."""
    out = np.empty(1)
    check(lib.sc_mean_curve(len(grid), grid, np.ascontiguousarray(y), out), "time-averaged AUC")
    return float(out[0])


def _observed(time, status, cause, at):
    """The non-parametric estimate of the probability of the event (Kaplan-Meier or Aalen-Johansen) at the times."""
    out = np.empty(len(at))
    check(lib.sc_np_curve(len(time), time, status, cause, len(at), np.ascontiguousarray(at), out), "non-parametric estimate")
    return out


def _measures(time, status, risk, times, cause):
    """The Brier score, that of the model without covariates and the AUC at the times."""
    nt = len(times)
    out = [np.empty(nt) for _ in range(5)]
    check(lib.sc_measures(len(time), time, status, cause, nt, times, np.ascontiguousarray(risk), 10, *out), "prediction measures")
    return out[0], out[1], out[3]


def _global_p(fit):
    """The p-values of the global tests of ph_test(); nan where the model cannot be tested."""
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            t = ph_test(fit).table
        return np.asarray(t["p"], dtype=float)[[v == "GLOBAL" for v in t["term"]]]
    except SurvXError:
        return np.array([np.nan])


def _checks(fit, kind, n, covariates=True):
    """What is doubtful about a model: convergence, a frailty variance of 0, incidences that add up to more than one, and effects constant over time: tested where
    ph_test() has a test (Cox and Fine-Gray models), otherwise said to be untested; a forest and the models of the risk at chosen times do not assume them."""
    out = [] if _crossfit.converged(fit) else ["did not converge"]
    parts = list(fit) if isinstance(fit, (list, tuple)) else [fit]
    of = lambda cls: all(isinstance(m, cls) for m in parts)
    if not of(Generics):
        out.append("assumptions not checked")
    elif covariates and not of(SurvXForest) and not fixed_time(fit):
        p = np.concatenate([_global_p(m) for m in parts]) if (of(CoxFit) or of(CSCFit) or of(FineGrayFit)) and not of(FrailtyFit) else np.empty(0)
        if (p < 0.05).any():
            v = pval(np.nanmin(p))[0]
            out.append(f"PH doubtful (global p {'< ' + v[1:] if v[0] == '<' else '= ' + v})")
        if not len(p) or np.isnan(p).any():
            out.append("constant effects not tested")
    if kind in ("cox_frailty", "parsurv_frailty") and getattr(fit, "boundary", False):
        out.append("frailty variance estimated at 0 (no clustering effect)")
    if kind == "direct_joint" and fit.diagnostics.n_exceed_range > 0:
        share = _ew.ew(_ew.MUL, 100, _ew.ew(_ew.DIV, fit.diagnostics.n_exceed_range, n))
        out.append(f"sum of CIFs > 1 for {float(share):.0f}% within follow-up")
    return "; ".join(out) or "ok"


# ---------------------------------------------------------------------------------------------- the result
def short(names, n=34):
    """Long names for a legend: the middle is left out, because the ends tell the models apart; full names where two would be equal."""
    k = (n - 3) // 2
    out = [f"{s[:n - 3 - k]}...{s[-k:]}" if len(s) > n else s for s in names]
    return list(names) if len(set(out)) < len(out) else out


class ModelScan(Result):
    """The result of :func:`model_scan`. Attributes: ``table`` (one row for each model, the best first), ``per_time`` (the measures at each of ``times``),
    ``threshold``, ``brier`` (the Brier score on the grid), ``effects`` (with goal = "effect"; None where not computed), ``fits`` (the models fitted to the full
    data, by name), ``nonparametric``, ``type``, ``K``, ``cause``, ``goal``, ``depth``, ``times``, ``grid``, ``folds``, ``seed``, ``rng``, ``n``, ``counts``, ``plateau``,
    ``measures``, ``cluster_var``, ``data``, ``time``, ``status``, ``settings`` and ``model_call``."""
    _r_class = "ModelScan"
    _slots = ("settings", "model_call", "type", "K", "cause", "goal", "depth", "times", "grid", "folds", "seed", "rng", "n", "counts", "plateau", "table", "per_time", "measures", "threshold", "brier",
              "effects", "fits", "nonparametric", "data", "time", "status", "cluster_var")

    def _undefined_text(self, generic):
        return no_model(self, generic, "model_scan()") + "; the fitted models are in .fits"

    def _method_keys(self):
        return list(TOPICS["model_scan"])

    def _report_page(self, width, height):
        return _scan_report.page(self, width, height)

    def __repr__(self):
        return "\n".join(_scan_report.lines(self))

    def summary(self):
        """The report of all models, with goal = "effect" the effects of the covariates too, as text that is printed."""
        return ScanSummary("\n".join(_scan_report.lines(self, detail=True)))

    def to_frame(self, what="table"):
        """One of the tables as a pandas data frame.

        Parameters
        ----------
        what : {"table", "per_time", "threshold"}
            One row for each model, the measures at each of the times, or the values at the cutoffs.
        """
        if not isinstance(what, str) or what not in FRAMES:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in FRAMES))
        out = getattr(self, what)
        if out is None:
            raise InvalidInputError(f'to_frame(what="{what}"): not computed in this scan')
        return out.to_frame()

    def _risk(self, name, times):
        """The risk of the subjects of the scan by a fitted model; None where it cannot be predicted."""
        fit = self.fits[name]
        try:
            return np.ascontiguousarray((coherent_risk if isinstance(fit, list) else _crossfit.model_risk)(fit, self.data, times, self.cause), dtype=np.float64)
        except Exception:                                         # an object of the user that cannot predict at these times has no curve
            return None

    @figure(omit=("shade", "alpha"))
    def plot(self, d, which="ranking", top=4):
        """One figure of the scan.

        Parameters
        ----------
        which : {"ranking", "fit", "brier", "calibration"}
            "ranking": the integrated Brier score of every model with the standard error of its difference from the best. "fit": the average predicted risk against
            the Kaplan-Meier or Aalen-Johansen curve. "brier": the cross-validated Brier score over time. "calibration": observed against predicted risk in ten
            groups at the middle one of ``times`` (models fitted to the full data).
        top : int
            Number of models, the best first, in the last three.
        interval : bool
            The standard-error bars of "ranking".
        reference : bool
            The line at the best score of "ranking" and the diagonal of "calibration".
        legend, title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        if not isinstance(which, str) or which not in FIGURES:
            raise (InvalidInputError if isinstance(which, str) else InvalidTypeError)("which must be one of " + ", ".join(f'"{k}"' for k in FIGURES) + ": one figure for each call")
        top, t = whole(top, "top", 1), self.table
        rows = np.flatnonzero(np.isfinite(t["ibs_cv"]))
        if not len(rows):
            raise InvalidInputError("no model has a cross-validated integrated Brier score to rank")
        if which == "ranking":
            return self._ranking(d, rows[np.argsort(t["ibs_cv"][rows], kind="stable")])
        names = t["model"][rows][:top].tolist()
        return getattr(self, "_" + which)(d, names, short(names))

    def _ranking(self, d, rows):
        t = self.table
        v, se = t["ibs_cv"][rows], np.where(np.isfinite(t["se_diff"][rows]), t["se_diff"][rows], 0.0)
        low, high = np.asarray(_ew.ew(_ew.SUB, v, se)), np.asarray(_ew.ew(_ew.ADD, v, se))
        equal = [t["equivalent"][i] is True for i in rows]
        if d.o["yscale"] is not None:
            raise InvalidInputError("yscale: the vertical axis holds the names of the models")
        draw_rows(d, t["model"][rows].tolist(), [(None, v, low, high)], float(v[0]), None, [not e for e in equal])
        said = ["Filled circles: models within one standard error of the best" + ("; open circles: the others" if not all(equal) else "")]
        said += ["bars: standard error of the difference from the best"] if d.on("interval") else []
        said += ["dashed line: the best model"] if d.on("reference") else []
        d.texts(title="Ranking", xlab=f"Integrated Brier score, {self.folds}-fold cross-validated (smaller is better)", caption="; ".join(said) + ".")
        return Table({"model": t["model"][rows], "ibs_cv": v, "lower": low, "upper": high, "equivalent": np.array(equal)})

    def _curves(self, d, first, look, names):
        """The curve that the models are compared with, in grey or black, and the models by colour and line type."""
        d.series([first, *names], col=[look[0], *(PALETTE[i % len(PALETTE)] for i in range(len(names)))], lty=[look[1], *(LINES[(i + 1) % len(LINES)] for i in range(len(names)))])
        return d.panels()[0]

    def _fit(self, d, names, shown):
        at = np.r_[0.0, _core.seq(0.0, float(self.grid[-1]), 60)[1:]]
        observed = np.r_[0.0, _observed(self.time, self.status, self.cause, at[1:])]
        curves = {s: np.r_[0.0, _core.col_means(r)] for m, s in zip(names, shown) if (r := self._risk(m, at[1:])) is not None}
        first = "Kaplan-Meier" if self.type == "single" else "Aalen-Johansen"
        ax = self._curves(d, first, ("black", "-"), list(curves))
        d.step(ax, 0, at, observed, zorder=2.1)
        for i, v in enumerate(curves.values(), 1):
            d.line(ax, i, at, v)
        ax.set_xlim(0, 1.02 * at[-1])
        ax.set_ylim(0, 1.1 * max(1e-6, observed.max(), *(v.max() for v in curves.values())))
        d.texts(title="Fit: average prediction", xlab="Time", ylab="Probability of the event" if self.type == "single" else f"Cumulative incidence of cause {self.cause}")
        return _long(at, {first: observed, **curves}, "risk")

    def _brier(self, d, names, shown):
        b = self.brier
        null = b["brier_null"][b["model"] == names[0]]            # the same for every model: it has no covariates
        curves = {s: b["brier_cv"][b["model"] == m] for m, s in zip(names, shown)}
        ax = self._curves(d, "no covariates", ("#666666", ":"), shown)
        for i, v in enumerate([null, *curves.values()]):
            d.line(ax, i, self.grid, v)
        ax.set_ylim(0, 1.05 * max(np.nanmax(v) for v in (null, *curves.values())))
        d.texts(title="Prediction error", xlab="Time", ylab=f"Brier score, {self.folds}-fold cross-validated")
        return _long(self.grid, {"no covariates": null, **curves}, "brier_cv")

    def _calibration(self, d, names, shown):
        t0 = self.times[(len(self.times) + 1) // 2 - 1]
        parts = {}
        for m, s in zip(names, shown):
            r = self._risk(m, np.array([t0]))
            try:
                g = None if r is None else calibration(self.time, self.status, r[:, 0], float(t0), cause=self.cause)
            except SurvXError:
                g = None
            if g is not None:
                parts[s] = g["predicted"], g["observed"]
        if not parts:
            raise InvalidInputError("no model of this scan has a calibration curve at this time")
        n = len(parts)
        d.series(list(parts), lty=[LINES[(i + 1) % len(LINES)] for i in range(n)])
        d.marker = [k or MARKERS[i % len(MARKERS)] for i, k in enumerate(d.marker)]
        ax = d.panels()[0]
        d.reference_line(ax)
        for i, (p, o) in enumerate(parts.values()):
            d.line(ax, i, p, o)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        d.texts(title=f"Calibration, t = {text(t0)}", xlab="Predicted risk", ylab="Observed risk",
                caption="Ten risk groups; models fitted to the full data" + ("; dashed diagonal: perfect calibration." if d.on("reference") else "."))
        return Table({"model": np.repeat(np.array(list(parts), dtype=object), [len(p) for p, _ in parts.values()]), "predicted": np.concatenate([p for p, _ in parts.values()]),
                      "observed": np.concatenate([o for _, o in parts.values()])})


class ScanSummary(str):
    """The text of ``summary()``, shown as it is printed."""
    def __repr__(self):
        return str(self)


def _long(at, curves, value):
    return Table({"curve": np.repeat(np.array(list(curves), dtype=object), len(at)), "time": np.tile(at, len(curves)), value: np.concatenate(list(curves.values()))})


# ---------------------------------------------------------------------------------------------- model_scan()
def _effects(names, fits, cause):
    rows = []
    for name, fit in zip(names, fits):
        try:
            e = estimates(fit)
        except (SurvXError, UndefinedMethodError):
            continue
        for i, (role, k) in enumerate(zip(e["role"], e["cause"].tolist())):
            if role == "beta" and (k != k or k == cause):
                rows.append((name, e["term"][i], e["scale"][i].removeprefix("log "), *(float(e[c][i]) for c in ("exp_estimate", "exp_lower", "exp_upper", "p"))))
    names = ("model", "term", "scale", "estimate", "lower", "upper", "p")
    return Table({k: np.array(v, dtype=object if i < 3 else float) for i, (k, v) in enumerate(zip(names, zip(*rows)))}) if rows else None


def _ranked(cols, folds, fold_ibs):
    """Rank, difference from the best and its paired standard error over the folds (one-standard-error rule; Hastie et al. 2009, sec. 7.10)."""
    M, loss = len(fold_ibs), cols["ibs_cv"]
    rank, diff, se, equal = np.empty(M, dtype=np.int32), np.empty(M), np.empty(M), np.empty(M, dtype=np.int32)
    check(lib.sc_rank_one_se(M, folds, loss, np.ascontiguousarray(fold_ibs), rank, diff, se, equal), "ranking")
    ok = np.isfinite(loss)
    cols.update(rank=np.where(ok, rank, np.nan), diff_best=np.where(ok, diff, np.nan), se_diff=np.where(ok, se, np.nan),
                equivalent=np.array([bool(e) if k else None for e, k in zip(equal, ok)], dtype=object))
    order = sorted(range(M), key=lambda i: (not ok[i], loss[i] if ok[i] else 0.0))     # the order of the score itself; the rule is in rank and equivalent
    return Table({k: v[order] for k, v in cols.items()})


@public(goal=("prediction", "effect"), depth=("standard", "quick", "full"), se=("estimated", "conservative"))
def model_scan(formula, data, cause=1, goal="prediction", times=None, horizon=None, folds=5, rng=None, depth="standard", models=None, verbose=False, families="auto", measures="auto",
               cutoffs=None, se="estimated"):
    """Fit and compare all suitable models for a data set.

    Fits every model of the package that suits the data (one event type or competing risks) and compares them on criteria that are valid for the comparison at
    hand: cross-validated prediction for all models, the likelihood only within the models that share one, and checks of the assumptions of every model. The result
    is a ranking by prediction error in which the models near the best are marked, a reading in plain words, figures and, with :func:`report`, an HTML report.

    Use it for an overview before a model is chosen, or to show that a conclusion does not depend on the model. For chosen models and times use
    :func:`compare_models`, for given predictions :func:`assess`. It does not choose: models whose prediction errors differ by less than the standard error of the
    difference are equally good for prediction, and confidence intervals of a model chosen from the table do not account for the choice.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ covariates"`` with at least one covariate or an offset(); status 0/1, or 0, 1, ..., K for competing risks. No delayed entry. With one event type
        ``frailty(id)`` may be added: the candidates are then models with a shared gamma frailty and, for comparison, models with the clusters ignored; the folds
        keep every cluster whole and the risks are those of a subject from a new cluster.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    cause : int
        Competing risks: the cause of interest.
    goal : {"prediction", "effect"}
        "effect": in addition, the printed result, ``summary()`` and the report show the effect of every covariate in every model, on the scale of each model.
    times : float, array-like or None
        Times of the AUC and the calibration. None: the quartiles of the event times of the cause.
    horizon : float or None
        Upper limit of the integrated Brier score, not before the first event. None: the smaller of the 90th percentiles of the event times of the cause and of all
        times.
    folds : int
        Number of cross-validation folds, at least 2.
    rng : int or numpy.random.Generator
        Required. A whole number gives the folds of R with ``rng = "core"`` and that seed.
    depth : {"standard", "quick", "full"}
        How many models: "quick" the basic ones, "standard" more, "full" every form of model that can be ranked (a longer run). Flexible models are tried with 50 events of the cause or
        more.
    models : list, dict or None
        Additional models, as in :func:`compare_models`. A model of the risk at chosen times (``cifreg_binom``, ``pseudo_glm``) must be fitted at the ``times`` of the scan, as
        ``sx_model("cifreg_binom", exposure=...)`` is; it is scored at these times only and gets no integrated score and no rank.
    verbose : bool
        Print the name of every model while it is fitted.
    families : str or list of str
        "auto" (those that suit the data), "none" (only `models`), or any of "cox", "parsurv", "cure" (one event type), "csc", "fg", "directcif", "cif_coherent"
        (competing risks) and "rforest", "fg_path" (both; "auto" has them with depth = "full"). "cure" named here is fitted without a plateau too.
    measures : str or list of str
        The measures besides the integrated Brier score, as in :func:`compare_models`. The ranking is always by the integrated Brier score, so that the criterion
        cannot be chosen after the results are seen.
    cutoffs : float, array-like or None
        Risk cutoffs of measures = "threshold".
    se : {"estimated", "conservative"}
        As in :func:`compare_models`, for the standard errors at `times`.

    Returns
    -------
    ModelScan
        ``table`` has one row for each model: family, likelihood ("full", "partial", "pseudo"), fitted, converged, loglik, npar, aic, delta_aic, ibs_cv, ipa_cv,
        auc_cv, calib_cv and ici_cv (means over `times`), iauc_cv (AUC averaged over the grid), np_distance, folds_failed, checks, rank, diff_best, se_diff and
        equivalent. ``fits`` holds the models fitted to the full data.

    Notes
    -----
    Models. One event type: Cox; parametric models (exponential, Weibull, Gompertz, log-normal, log-logistic; "standard" adds the generalized gamma and the
    Royston-Parmar spline, "full" the piecewise exponential); cure models when the Kaplan-Meier curve levels off (flat over the last fifth of follow-up or more, at
    least 10% event-free, 10 subjects or more censored after the last event). Competing risks: cause-specific Cox and parametric models, Fine-Gray and direct models.

    Ranking. Every model is fitted in K-fold cross-validation. The models are ranked by the integrated Brier score of the pooled out-of-fold predictions over (0,
    horizon]; the standard error of the difference from the best model is the standard deviation of the differences by fold divided by the square root of the number
    of folds, and every model within one standard error is near the best (``equivalent``; ``rank`` 1; Hastie et al. 2009, sec. 7.10). The rows are in the order of
    the integrated Brier score.

    AIC is given for the models with a full likelihood of the same data only. Cox models have a partial, Fine-Gray and weighted direct models a weighted
    pseudo-likelihood. ``checks`` names what is doubtful: convergence, proportional hazards of the Cox and cause-specific Cox models and
    proportional subdistribution hazards of the Fine-Gray models (:func:`ph_test`: "PH doubtful" when the global test has p < 0.05), incidences that add up to more
    than one. The other models with covariate effects that are constant over time (parametric, cure, frailty, direct and penalised models) have no such test here:
    "constant effects not tested" is neither a problem nor a confirmation. "assumptions not checked": a model of another package. "ok": every check that applies was
    made and found nothing.

    A model that fails is listed under "Not fitted". Every model is fitted folds + 1 times: use ``depth="quick"`` first.

    References
    ----------
    Hastie T, Tibshirani R, Friedman J (2009) The Elements of Statistical Learning, 2nd ed. Springer, Section 7.10.

    Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999) Assessment and comparison of prognostic classification schemes for survival data. Stat Med 18:2529-2545.

    All references: ``sx_references("model_scan")``.

    See Also
    --------
    compare_models, report, assess, ph_test

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(1)
    >>> x, z = g.integers(0, 2, 300), g.normal(size=300)
    >>> t, c = g.weibull(1.4, 300) * np.exp(1 - 0.5 * x + 0.3 * z), g.uniform(0, 5, 300)
    >>> data = {"time": np.minimum(t, c), "status": (t <= c).astype(int), "x": x, "z": z}
    >>> scan = survx.model_scan("Event(time, status) ~ x + z", data, depth="quick", folds=3, rng=1)
    >>> len(scan.table)
    6
    >>> scan.fits["Cox"].coefficients.names
    ['x', 'z']
    """
    fn = "model_scan()"
    chosen = _crossfit.check_measures(measures, fn) or ["brier", "ibs", "auc", "calibration"]
    q = _crossfit.check_cutoffs(cutoffs, "threshold" in chosen, fn)
    seed = resolve_seed(rng)
    cause, folds = _crossfit.check_cause(cause), int(folds)
    ts = None if times is None else _crossfit.check_times(times, "times must be positive, finite numbers")
    end = None if horizon is None else scalar(horizon, "horizon")
    if end is not None and not (np.isfinite(end) and end > 0):
        raise InvalidInputError("horizon must be one positive time")
    given = formula
    formula, d = _crossfit.complete_data(formula, data)
    f = _crossfit.frame_of(formula, d, fn)
    n, K, frailty = len(f.time), int(f.status.max()), f.frailty is not None
    if f.X.shape[1] < 1 and f.offset is None:
        raise InvalidInputError("model_scan() needs at least one covariate or an offset()")
    if K < 1:
        raise InvalidInputError("no events")
    if K == 1 and cause != 1:
        raise InvalidInputError("with one event type, cause must be 1")
    if not (f.status == cause).any():
        raise InvalidInputError(f"no events of cause {cause}")
    if folds < 2:
        raise InvalidInputError("folds must be at least 2")
    single, group = K == 1, _crossfit.groups_of(f)
    if frailty and not single:
        raise InvalidInputError("frailty() in model_scan() is for one event type (Cox and parametric models with a shared frailty); for competing risks remove frailty()")
    tc = f.time[f.status == cause]
    if ts is None:
        ts = np.unique(_ew.ew(_ew.SIGNIF, _core.quantile(tc, [0.25, 0.5, 0.75]), 3))
    if end is None:
        end = min(float(_core.quantile(tc, [0.9])[0]), float(_core.quantile(f.time, [0.9])[0]))
    else:
        first, last = _core.reduce(_core.MIN, tc), _core.reduce(_core.MAX, f.time)
        if end < first:
            raise InvalidInputError(f"horizon: nobody has the event by time {text(end)}; the first event is at {text(first)}")
        if end > last:
            warn(f"{fn}: horizon = {text(end)} is beyond the last observed time ({text(last)}): the Brier score cannot be estimated there, and the ranking rests partly on such values; give a "
                 "horizon up to that time")
    _crossfit.tell_late(ts, f.time, fn)
    grid = _core.seq(_ew.ew(_ew.DIV, end, 10), end, 10)
    at = np.unique(np.r_[grid, ts])
    ig, it = np.searchsorted(at, grid), np.searchsorted(at, ts)
    if "d" in chosen and (not single or group is not None):
        raise InvalidInputError(f'{fn}: measures = "d": D and R2_D are defined for one type of event without clusters or frailty terms (Royston and Sauerbrei 2004; Collett 2015, sec. 3.12.1)')
    level = single and plateau(f.time, f.status)
    cand = select(families, single, cause, depth, int(np.count_nonzero(f.status == cause)), level, K, frailty, seed)
    if models is not None:
        cand += [Model(k, "user", "unknown", (lambda formula, data, m=m: m(formula, data, cause=cause, times=ts)) if isinstance(m, SXModel) else m, "user")
                 for k, m in _crossfit.model_list(models, SXModel).items()]
    if not cand:
        raise InvalidInputError('model_scan(): no candidate model: families = "none" needs models =')
    names, M, nt = [m.name for m in cand], len(cand), len(ts)
    _crossfit.unique_names(names)

    # the fits, and the integrated Brier score over the grid from the pooled out-of-fold risks and in every fold
    fold = _crossfit.folds_of(f.status, group, folds, seed)

    def risk(m, fit, nd):
        if not fixed_time(fit):
            return risk_of(m, fit, nd, at, cause)
        r = np.asarray(risk_of(m, fit, nd, ts, cause), dtype=np.float64)
        out = np.full((len(r), len(at)), np.nan)                 # a model of chosen times has no risk on the grid of the integrated score
        out[:, it] = r
        return out
    res = _crossfit.crossfit(formula, d, [Candidate(m.name, lambda formula, data, m=m: (m.fit(formula, data), None), lambda both, nd, m=m: risk(m, both[0], nd)) for m in cand],
                             len(at), folds, fold, quiet=True, verbose="model_scan" if verbose else None, fixed=it)
    observed = _observed(f.time, f.status, cause, at)
    column = lambda values, dtype=object: np.array(list(values), dtype=dtype)
    fold_ibs, scores = np.full((M, folds), np.nan), {k: np.full(M, np.nan) for k in ("ibs_cv", "ipa_cv", "auc_cv", "iauc_cv", "calib_cv", "ici_cv", "np_distance")}
    curves, cv = [], [None] * M
    for m, r in enumerate(res):
        if not r.fitted:
            continue
        for k in range(folds):
            own = np.flatnonzero(fold == k + 1)
            if not np.isnan(r.pooled[own]).any():
                fold_ibs[m, k] = _integral(grid, _measures(f.time[own], f.status[own], r.pooled[own][:, ig], grid, cause)[0])
        fixed = fixed_time(r.fit)
        shown = it if fixed else ig
        if not r.failed:
            cv[m] = np.ascontiguousarray(r.pooled[:, it])
        if not r.failed and not fixed:
            brier, null, auc = _measures(f.time, f.status, r.pooled[:, ig], grid, cause)
            scores["ibs_cv"][m] = _integral(grid, brier)
            if "brier" in chosen:
                scores["ipa_cv"][m] = _ew.ew(_ew.COMPLEMENT, _ew.ew(_ew.DIV, scores["ibs_cv"][m], _integral(grid, null)))
            if "auc" in chosen:
                scores["iauc_cv"][m] = _mean_curve(grid, auc)
            curves.append((names[m], brier, null))
        scores["np_distance"][m] = _core.reduce(_core.MAXABS, _ew.ew(_ew.SUB, _core.col_means(np.ascontiguousarray(r.app[:, shown])), observed[shown]))
    if not any(r.fitted for r in res):
        raise InvalidInputError("model_scan(): no model could be compared. " + ". ".join(f"Model '{k}' {r.why}" for k, r in zip(names, res)))

    # the measures at the times, as compare_models() computes them
    per_time = threshold = None
    has = [m for m in range(M) if cv[m] is not None]
    if has:
        app = [np.ascontiguousarray(r.app[:, it]) if r.fitted else None for r in res]
        cluster, cens = None if group is None else codes_of(group)[0], {"type": 1} if se == "estimated" else None
        cols = _crossfit.measure_table(names, f.time, f.status, ts, cause, app, cv, 10, cluster, cens, chosen)
        if "d" in chosen:
            _crossfit.add_d(cols, f.time, f.status, ts, app, cv)
        keep = np.isin(np.repeat(np.arange(M), nt), has)
        cv_only = lambda cols, first, keep: Table({"calib_cv" if k == "calib_error_cv" else k: v[keep] for k, v in cols.items() if k in first or k.endswith("_cv")})
        per_time = cv_only(cols, ("model", "time"), keep)
        for k, block in (("auc_cv", "auc"), ("calib_cv", "calibration"), ("ici_cv", "calibration")):
            for m in has if block in chosen else ():
                v = per_time[k][per_time["model"] == names[m]]
                scores[k][m] = _core.reduce(_core.MEAN, v, True) if np.isfinite(v).any() else np.nan
        if q is not None:
            cut = _crossfit.threshold_table(names, f.time, f.status, ts, cause, app, cv, q)
            threshold = cv_only(cut, ("model", "time", "cutoff"), np.isin(np.repeat(np.arange(M), nt * len(q)), has))
    ll, npar = (column(v, float) for v in zip(*(_crossfit.loglik(r.fit) if r.fitted else (np.nan, np.nan) for r in res)))
    full = np.array([m.lik == "full" and r.fitted for m, r in zip(cand, res)]) & np.isfinite(ll)
    aic = np.where(full, _crossfit.aic(ll, npar), np.nan)
    delta = np.asarray(_ew.ew(_ew.SUB, aic, _core.reduce(_core.MIN, aic, True))) if full.any() else np.full(M, np.nan)
    table = _ranked({"model": column(names), "family": column(m.family for m in cand), "likelihood": column(m.lik for m in cand), "fitted": column((r.fitted for r in res), bool),
                     "converged": column(_crossfit.converged(r.fit) if r.fitted else None for r in res), "loglik": ll, "npar": npar, "ibs_cv": scores["ibs_cv"], "ipa_cv": scores["ipa_cv"],
                     "auc_cv": scores["auc_cv"], "calib_cv": scores["calib_cv"], "np_distance": scores["np_distance"],
                     "folds_failed": column((r.failed if r.fitted else np.nan for r in res), float),
                     "checks": column(_checks(r.fit, m.kind, n, f.X.shape[1] > 0) if r.fitted else r.why for m, r in zip(cand, res)), "iauc_cv": scores["iauc_cv"], "ici_cv": scores["ici_cv"], "aic": aic,
                     "delta_aic": delta}, folds, fold_ibs)
    record = Record("model_scan", {"formula": given, "cause": cause, "goal": goal, "times": ts, "horizon": end, "folds": folds, "rng": None, "depth": depth,
                                   "models": None if models is None else [m.name for m in cand if m.family == "user"], "verbose": verbose, "families": families, "measures": chosen,
                                   "cutoffs": q, "se": se}, seed=seed, seed_from="generator" if isinstance(rng, np.random.Generator) else "user")
    return ModelScan(settings=record, _record=record, model_call=f"model_scan({given!r}, data, cause={cause}, folds={folds}, depth={depth!r}, families={families!r})",
                     type="single" if single else "competing", K=K, cause=cause, goal=goal, depth=depth, times=ts, grid=grid, folds=folds, seed=seed, rng="core", n=n,
                     counts=[int(np.count_nonzero(f.status == k)) for k in range(K + 1)], plateau=level, table=table, per_time=per_time, measures=chosen, threshold=threshold,
                     brier=Table({"model": np.repeat(column(c[0] for c in curves), 10), "time": np.tile(grid, len(curves)), "brier_cv": np.concatenate([c[1] for c in curves]),
                                  "brier_null": np.concatenate([c[2] for c in curves])}) if curves else None,
                     effects=_effects([k for k, r in zip(names, res) if r.fitted], [r.fit for r in res if r.fitted], cause) if goal == "effect" else None,
                     fits={k: r.fit for k, r in zip(names, res) if r.fitted}, nonparametric=Table({"time": at, "risk": observed}), data=d, time=f.time, status=f.status,
                     cluster_var=f.frailty_var[len("frailty("):-1] if frailty else None)
