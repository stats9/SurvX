"""brier_score(), auc_t() and calibration(): ports of r/R/metrics.R (prediction performance at a horizon t)."""
import math
import warnings

import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check
from ._lib import lib
from ._reval import Env
from ._rng import resolve_seed
from ._settings import Record
from ._validate import factor, finite, numeric_vector, scalar, status_cause, whole
from .methods import upper_quantile
from .results import NamedVector, Table

# the 23 columns of sc_assess, in the order of .assess_cols in r/R/assess.R
ASSESS_COLS = ("brier", "brier_null", "ipa", "auc", "calib_error", "brier_se", "auc_se", "oe", "oe_lower", "oe_upper",
               "ici", "e50", "e90", "brier_diff", "brier_diff_se", "brier_diff_p", "auc_diff", "auc_diff_se",
               "auc_diff_p", "brier_lower", "brier_upper", "auc_lower", "auc_upper")
ALL_MEASURES, BRIER, AUC, GROUPS = 7, 1, 2, 28                            # GROUPS: the calibration block without the groups and the smooth curve


def _inputs(fn, time, status, risk, t, cause):
    """The checks of .sx_check_horizon: outcome, predicted risks and horizon."""
    tm = numeric_vector(time, "time")
    n = len(tm)
    if n == 0:
        raise InvalidInputError("time is empty: at least one subject is needed")
    r = numeric_vector(risk, "risk")
    if len(r) != n:
        raise InvalidInputError(f"{fn}: time, status and risk must have one value per subject")
    c = status_cause(status, "status", n)
    finite(tm, "time")
    if (tm < 0).any():
        raise InvalidInputError(f"{fn}: time must be non-negative finite numbers without missing values")
    finite(r, "risk")
    if ((r < 0) | (r > 1)).any():
        raise InvalidInputError(f"{fn}: risk must be probabilities in [0, 1] without missing values (the risk of the event, or the cumulative incidence of the "
                                "cause, by time t)")
    tt = scalar(t, "t") if np.size(t) == 1 else math.nan
    if not (math.isfinite(tt) and tt > 0):
        raise InvalidInputError(f"{fn}: t must be one positive finite time")
    last = _core.reduce(_core.MAX, tm)
    if tt > last:
        shown = [fmt.format_real([v], trim=True)[0] for v in (tt, last)]
        warnings.warn(f"{fn}(): t = {shown[0]} is beyond the last observed time ({shown[1]}): no subject is under observation there and the value "
                      "cannot be interpreted", RuntimeWarning, stacklevel=4)
    return tm, c, r, tt, whole(cause, "cause", 1)


def _level(level):
    lv = scalar(level, "level")
    if not (0.0 < lv < 1.0):
        raise InvalidInputError(f"level must be a number strictly between 0 and 1, got {lv!r}")
    return lv


def _column(v, data, what, fn):
    """weights or cluster given as the name of a column of the data."""
    if not isinstance(v, str) or data is None:
        return v
    env = Env(data, train=False)
    if v not in env.names:
        raise InvalidInputError(f"{fn}(): {what} = '{v}' is not a column of data")
    v = env.get(v)
    return v if isinstance(v, np.ndarray) else np.asarray(v.labels(), dtype=object) if hasattr(v, "labels") else np.asarray(v.values)


def _design(weights, cluster, n, fn, data=None):
    """Case weights and cluster codes 0, 1, ... (.assess_design): each None where not given. data: where a column name is looked up."""
    weights, cluster = _column(weights, data, "weights", fn), _column(cluster, data, "cluster", fn)
    for v, what in ((weights, "weights"), (cluster, "cluster")):
        if isinstance(v, str):
            raise InvalidTypeError(f"{fn}(): {what} = '{v}' is not a column of data (no data was given)")
        if v is not None and np.size(v) != n:
            raise InvalidInputError(f"{fn}(): {what} has {np.size(v)} values but {n} subjects are evaluated; give one value per subject")
    if weights is not None:
        weights = numeric_vector(weights, "weights")
        if not np.isfinite(weights).all() or (weights < 0).any():
            raise InvalidInputError(f"{fn}(): weights must be finite, non-negative numbers without missing values")
        if not (weights > 0).any():
            raise InvalidInputError(f"{fn}(): every weight is zero")
    if cluster is not None:
        cluster, labels = factor(cluster, "cluster", n)
        if len(labels) < 2:
            raise InvalidInputError(f"{fn}(): at least two clusters are needed for a standard error")
    return weights, cluster


def _assess(time, c, risk, t, interest, groups=10, level=0.95, mask=ALL_MEASURES, weights=None, cluster=None, estimated=False):
    """All prediction measures of one model at one time (.sx_assess of R): a dict by column name (NaN: not defined).
    estimated: the standard errors include the estimation of the Kaplan-Meier censoring distribution."""
    out, ref = np.zeros(len(ASSESS_COLS)), np.zeros(1, dtype=np.int32)
    check(lib.sc_assess(len(time), time, c, interest, 1, np.array([t]), 1, np.ascontiguousarray(risk), groups, upper_quantile(level), out, ref, None, mask,
                        weights, cluster, int(estimated), 0, None, None), "prediction measures")
    return dict(zip(ASSESS_COLS, out.tolist()))


@public(se_type=("estimated", "conservative"))
def brier_score(time, status, risk, t, cause=1, se=False, weights=None, cluster=None, se_type="estimated"):
    """Brier score and index of prediction accuracy at a time horizon.

    The Brier score is the mean squared error of the predicted risk; the index of prediction accuracy (IPA) compares it with a model
    without covariates. For one event type, or one cause with competing risks, under right censoring.

    Use it when the predicted risks by one time are already available as numbers, one per subject. The data may be right censored; delayed
    entry is not taken into account. Ideally the subjects were not used to fit the model.

    Parameters
    ----------
    time, status : array_like
        Follow-up time and status (0 = censored, 1..K = cause) of the subjects whose risks are assessed.
    risk : array_like
        Predicted probability of the event (or of the cause of interest) by time `t`, one per subject.
    t : float
        The time horizon.
    cause : int
        Cause of interest.
    se : bool
        Also return the standard error (see Notes).
    weights, cluster : array_like, optional
        Case weights and clusters, one value per subject. With whole-number weights the result is that of the data set in which every
        subject is repeated; the standard error uses influence functions summed within clusters.
    se_type : {"estimated", "conservative"}
        How the standard error treats the censoring weights: ``"estimated"`` includes the estimation of the Kaplan-Meier censoring
        distribution, ``"conservative"`` takes the weights as known.

    Returns
    -------
    NamedVector
        ``brier``, ``brier_null`` (Aalen-Johansen prediction for everyone) and ``ipa = 1 - brier / brier_null``, and with ``se=True``
        ``se``.

    Notes
    -----
    The squared errors are weighted by the inverse probability of censoring from the Kaplan-Meier estimate of the censoring distribution:
    1/G(T_i-) for subjects with an event (of any cause) by t, 1/G(t) for those still at risk, and 0 for those censored before t (Graf et
    al. 1999; Gerds and Schumacher 2006; IPA: Kattan and Gerds 2018). The standard error is sd(psi_i)/sqrt(n), psi_i the influence function
    of subject i.

    References
    ----------
    All references: ``sx_references("brier_score")``.

    See Also
    --------
    auc_t : discrimination at a time horizon.
    calibration : predicted against observed risk.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(3)
    >>> x = r.normal(size=400)
    >>> t1, t2, cens = r.exponential(1 / (0.3 * np.exp(0.8 * x))), r.exponential(5, 400), r.uniform(0, 5, 400)
    >>> time = np.minimum(np.minimum(t1, t2), cens)
    >>> status = np.where(time == cens, 0, np.where(t1 < t2, 1, 2))
    >>> risk = 1 - np.exp(-0.3 * np.exp(0.8 * x) * 2)
    >>> survx.brier_score(time, status, risk, t=2, se=True).names
    ['brier', 'brier_null', 'ipa', 'se']
    """
    tm, c, r, tt, interest = _inputs("brier_score", time, status, risk, t, cause)
    w, cl = _design(weights, cluster, len(tm), "brier_score")
    estimated = se_type == "estimated"
    if w is not None or cl is not None:              # case weights and clusters: the whole computation is that of assess()
        a = _assess(tm, c, r, tt, interest, mask=BRIER, weights=w, cluster=cl, estimated=estimated)
        vals = [a["brier"], a["brier_null"], a["ipa"]]
        extra = a["brier_se"]
    else:
        b, b0, ipa = np.zeros(1), np.zeros(1), np.zeros(1)
        check(lib.sc_brier(len(tm), tm, c, interest, r, tt, b, b0, ipa), "brier_score")
        vals = [b[0], b0[0], ipa[0]]
        extra = _assess(tm, c, r, tt, interest, mask=BRIER, estimated=estimated)["brier_se"] if se else None
    names = ["brier", "brier_null", "ipa"]
    return NamedVector(vals + [extra], names + ["se"]) if se else NamedVector(vals, names)


@public(se_type=("estimated", "conservative"))
def auc_t(time, status, risk, t, cause=1, se=False, level=0.95, weights=None, cluster=None, se_type="estimated"):
    """Time-dependent area under the ROC curve at a time horizon.

    The probability that a subject with the event of interest by `t` has a higher predicted risk than a subject without it. Subjects with a
    competing event before `t` count as controls ("definition 2" of Blanche et al. 2013); ties in the predicted risk count one half.

    Parameters
    ----------
    time, status, risk, t, cause, weights, cluster, se_type
        As in :func:`brier_score`.
    se : bool
        Also return the standard error and the interval.
    level : float
        Confidence level of the interval.

    Returns
    -------
    float or NamedVector
        The AUC; with ``se=True`` a named vector with ``auc``, ``se``, ``lower`` and ``upper``.

    References
    ----------
    All references: ``sx_references("auc_t")``.

    See Also
    --------
    brier_score, calibration

    Examples
    --------
    >>> import survx
    >>> survx.auc_t([1, 2, 3, 4], [1, 1, 0, 1], [0.9, 0.7, 0.4, 0.2], t=2.5)
    1.0
    """
    tm, c, r, tt, interest = _inputs("auc_t", time, status, risk, t, cause)
    lv = _level(level)
    w, cl = _design(weights, cluster, len(tm), "auc_t")
    weighted = w is not None or cl is not None
    a = {}
    if weighted or se:
        a = _assess(tm, c, r, tt, interest, level=lv, mask=AUC, weights=w, cluster=cl, estimated=se_type == "estimated")
    if weighted:
        value = a["auc"]
    else:
        auc = np.zeros(1)
        check(lib.sc_auc(len(tm), tm, c, interest, r, tt, auc), "auc_t")
        value = float(auc[0])
    return NamedVector([value, a["auc_se"], a["auc_lower"], a["auc_upper"]], ["auc", "se", "lower", "upper"]) if se else value


@public(smoother=("spline", "pseudo", "none"))
def calibration(time, status, risk, t, cause=1, groups=10, level=0.95, weights=None, cluster=None, band=0, rng=None, smoother="spline", bandwidth=None):
    """Calibration of predicted risks at a time horizon.

    Predicted against observed risk in risk groups (do predicted risks of 20% come true for 20% of the subjects?), the observed/expected
    ratio and the integrated calibration index of a smooth calibration curve.

    Parameters
    ----------
    time, status, risk, t, cause
        As in :func:`brier_score`.
    groups : int
        Number of risk groups (at least 2).
    level : float
        Confidence level of the interval of the observed/expected ratio and of the band.
    weights, cluster : array_like, optional
        Case weights and clusters, one value per subject. The group means and the Aalen-Johansen estimates are weighted; the interval of
        the observed/expected ratio uses influence functions summed within clusters.
    band : int
        Number of bootstrap replicates (at least 20) of a pointwise percentile band for the smooth calibration curve; 0: no band. Whole
        clusters are resampled when `cluster` is given.
    rng : int or numpy.random.Generator
        Seed or generator of the bootstrap; required with ``band > 0``. A whole number gives the draws of R's
        ``calibration(seed = , rng = "core")``.
    smoother : {"spline", "pseudo", "none"}
        The smooth curve behind the ICI: the regression model of Austin, Harrell and van Klaveren (2020), or jackknife pseudo-values
        averaged over neighbourhoods of the predicted risk (Gerds, Andersen and Kattan 2014), which assumes no form of the curve. "none" leaves
        the curve out: only the groups, the calibration error and the observed/expected ratio are computed, which takes a fraction of the time
        with large data.
    bandwidth : float, optional
        With ``smoother="pseudo"``, the size of the neighbourhoods, a number in (0, 1] on the scale of the empirical distribution of the
        predicted risks. None: the direct plug-in choice (Sheather and Jones 1991).

    Returns
    -------
    Table
        ``group``, ``n``, ``predicted`` and ``observed`` (Aalen-Johansen risk) of every group. ``attrs`` holds ``error`` (size-weighted mean
        absolute difference), ``oe`` (observed/expected ratio with its interval, which takes the mean predicted risk as fixed and is a little wide when the
        risks differ much between subjects: 97% instead of 95% coverage in simulated data), ``ici``, ``e50``, ``e90``, ``smooth`` (a Table of the
        predicted and calibrated risks ordered by predicted risk, None when the calibration model cannot be fitted) and ``band`` (a Table
        of predicted, observed, lower and upper, or None); with a band ``seed``, with ``smoother="pseudo"`` also ``smoother`` and
        ``bandwidth`` (the value used). With ``smoother="none"``, ``smooth`` is None and ``ici``, ``e50`` and ``e90`` are missing.

    Notes
    -----
    The spline curve is a Cox model (with competing risks a Fine-Gray model) of the outcome on a natural cubic spline of log(-log(1 - risk))
    with knots at its 10th, 50th and 90th percentiles; ICI, E50 and E90 are the mean, median and 90th percentile of the absolute difference
    between the calibrated and the predicted risk. When that model does not hold, the three measures keep a bias however large the sample.
    The curve by pseudo-values makes no assumption on the shape, but it is rougher, its values may lie slightly outside [0, 1] and the
    measures are biased upwards in small samples; the censoring must not depend on the predicted risk or on the covariates, and case
    weights are not accepted.

    References
    ----------
    All references: ``sx_references("calibration")``.

    See Also
    --------
    brier_score, auc_t, methods_used

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(3)
    >>> risk = r.uniform(0.05, 0.9, 500)
    >>> time = r.exponential(-2 / np.log1p(-risk))
    >>> cal = survx.calibration(time, np.ones(500), risk, t=2, groups=5, band=50, rng=1)
    >>> cal.names, len(cal.attrs["oe"]), cal.attrs["band"].names
    (['group', 'n', 'predicted', 'observed'], 3, ['predicted', 'observed', 'lower', 'upper'])
    """
    tm, c, r, tt, interest = _inputs("calibration", time, status, risk, t, cause)
    if isinstance(groups, (dict, list, tuple, np.ndarray)) or groups is None or groups < 2:
        raise InvalidInputError("calibration: groups must be a whole number >= 2")
    g, lv, n = whole(groups, "groups"), _level(level), len(tm)
    if bandwidth is not None:
        if smoother != "pseudo":
            raise InvalidInputError("calibration: 'bandwidth' belongs to smoother = \"pseudo\"" + ("; the spline smoother has fixed knots" if smoother == "spline" else ""))
        bandwidth = scalar(bandwidth, "calibration: 'bandwidth'")
        if not 0 < bandwidth <= 1:
            raise InvalidInputError("calibration: 'bandwidth' must be one number in (0, 1], a share of the subjects ordered by predicted risk")
    if smoother == "pseudo" and weights is not None:
        raise InvalidInputError("calibration: smoother = \"pseudo\" is not defined for case weights (jackknife pseudo-values of weighted data have no published "
                                "form); use smoother = \"spline\", which accepts 'weights'")
    if isinstance(band, (bool, np.bool_)):
        raise InvalidTypeError("the number of bootstrap replicates of the band must be a whole number >= 20")
    if smoother == "none" and band:
        raise InvalidInputError("calibration: 'band' is the band of the smooth calibration curve, which smoother = \"none\" leaves out; use smoother = \"spline\" or \"pseudo\"")
    w, cl = _design(weights, cluster, n, "calibration")
    pred, obs, size = np.zeros(g), np.zeros(g), np.zeros(g)
    err, m = np.zeros(1), np.zeros(1, dtype=np.int32)
    check(lib.sc_calibration(n, tm, c, interest, r, tt, g, pred, obs, size, err, m, w), "calibration")
    k = int(m[0])
    a = _assess(tm, c, r, tt, interest, g, lv, mask=GROUPS, weights=w, cluster=cl)
    if smoother == "none":
        fitted, columns, measures = False, None, np.full(3, np.nan)
    else:
        o = np.argsort(r, kind="stable")
        fitted, observed, _, measures, pseudo = _smooth(tm, c, r, tt, interest, w, smoother, bandwidth)
        columns = {"predicted": r[o], "observed": observed[o]}
    if smoother == "pseudo":
        bandwidth = float(measures[3])
        columns["pseudo"] = pseudo[o]
    a["ici"], a["e50"], a["e90"] = measures[:3].tolist()
    seed = limits = None
    if band and fitted:
        seed = resolve_seed(rng)
        limits = _band(tm, c, r, tt, interest, w, cl, whole(band, "band"), seed, lv, smoother, bandwidth)
    attrs = {"error": float(err[0]), "oe": np.array([a["oe"], a["oe_lower"], a["oe_upper"]]), "ici": a["ici"], "e50": a["e50"], "e90": a["e90"],
             "smooth": Table(columns) if fitted else None, "band": limits}
    if smoother == "pseudo":
        attrs.update(smoother=smoother, bandwidth=bandwidth)
    if limits is not None:
        attrs["seed"] = seed
    used = None if limits is None else "generator" if isinstance(rng, np.random.Generator) else "user"
    record = Record("calibration", {"t": tt, "cause": interest, "groups": g, "level": lv, "band": band, "rng": None, "smoother": smoother, "bandwidth": bandwidth},
                    seed=seed if used else None, seed_from=used)
    return Table({"group": np.arange(1, k + 1), "n": size[:k], "predicted": pred[:k], "observed": obs[:k]}, attrs=attrs, record=record)


def _smooth(time, c, risk, t, interest, weights, smoother, bandwidth, grid=None):
    """The smooth calibration curve (.sx_pseudo_calibration, .sx_smooth_at): (fitted, value of every subject, values on the grid, measures,
    pseudo-values). fitted is False when the curve cannot be fitted."""
    n, ng = len(time), 0 if grid is None else len(grid)
    observed, pseudo, on_grid = np.zeros(n), np.zeros(n), np.zeros(max(ng, 1))
    if smoother == "pseudo":
        out = np.zeros(4)
        rc = lib.sc_pseudo_calibration(n, time, c, interest, risk, t, math.nan if bandwidth is None else bandwidth, observed, pseudo, out, ng, grid, on_grid)
    else:
        out = np.zeros(3)
        rc = lib.sc_smooth_calibration(n, time, c, interest, risk, t, observed, out, weights, ng, grid, on_grid)
    if rc < 0:
        check(rc, "calibration")
    return rc == 0, observed, on_grid[:ng], out, pseudo


def _band(time, c, risk, t, interest, weights, cluster, B, seed, level, smoother, bandwidth):
    """The band of the smooth calibration curve of calibration()."""
    def curve(rows, grid):
        ok, _, at, _, _ = _smooth(time[rows], c[rows], risk[rows], t, interest, None if weights is None else weights[rows], smoother, bandwidth, grid)
        return ok, at
    return bootstrap_band(curve, risk, cluster, B, seed, level)


def bootstrap_band(curve, risk, cluster, B, seed, level):
    """Pointwise percentile bootstrap band of a smooth calibration curve (.calibration_band of r/R/zzc-assess-band.R): a Table on a grid of predicted risks (the 2% to
    98% quantiles), or None when the curve cannot be fitted. curve(rows, grid): whether it could be fitted to these subjects, and its values. The draws, the fits and
    the quantiles are the core's."""
    if B < 20:
        raise InvalidInputError("the number of bootstrap replicates of the band must be a whole number >= 20")
    n = len(risk)
    grid = np.unique(_core.quantile(risk, _core.seq(0.02, 0.98, 49)))
    fitted, point = curve(slice(None), grid)
    if not fitted or np.isnan(point).any():
        return None
    units = [np.array([i]) for i in range(n)] if cluster is None else [np.flatnonzero(cluster == g) for g in range(int(cluster[np.argmax(cluster)]) + 1)]
    draws = _core.resample(len(units), B, seed)
    curves = []
    for b in range(B):
        rows = draws[b] if cluster is None else np.concatenate([units[u] for u in draws[b]])
        try:
            ok, value = curve(rows, grid)
        except SurvXError:                          # a sample in which the curve cannot be fitted is left out and counted
            continue
        if ok and not np.isnan(value).any():
            curves.append(value.copy())
    if len(curves) < 20:
        return None
    tail = _tails(level)
    limits = np.array([_core.quantile(v, tail) for v in np.array(curves).T])
    return Table({"predicted": grid, "observed": point, "lower": limits[:, 0], "upper": limits[:, 1]}, attrs={"failed": B - len(curves), "B": B})


def _tails(level):
    """The two probabilities a = (1 - level) / 2 and 1 - a."""
    a = _ew.ew(_ew.DIV, _ew.ew(_ew.COMPLEMENT, level), 2)
    return [a, _ew.ew(_ew.COMPLEMENT, a)]
