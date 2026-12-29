"""fg(): port of r/R/finegray.R, of the standard errors of the predictions (r/R/zzi-coherent.R) and of the methods of FineGrayFit."""
import ctypes

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import Unset, public
from ._errors import ConvergenceError, InvalidInputError, SurvXError, check, warn
from ._formula import (FormulaError, _one_sided, check_collinear, model_frame, model_matrix, some_rows, sx_frame, sx_new_offset, sx_new_strata, sx_new_x,
                       terms_formula)
from ._lib import lib
from ._marshal import FitInfo
from ._models import OFFSET_ONLY, SurvXFit, cif_reading_lines, codes_of, complete_rows, effect_lines, own_cause, profile, status_lines, time_columns
from ._plot._curves import draw_cif, grid_step, group_names, mark_values, marked_rows, percent_text, numbers_at_risk
from ._plot._figure import figure
from ._reval import Env, evaluate
from ._rlang import Call, call_name, deparse
from ._rng import resolve_seed
from ._rvalues import as_factor, droplevels, length, row_na, take
from ._settings import Record
from ._validate import numeric_vector
from .cox import _labels, light_frame
from .methods import est_frame, estimates, upper_quantile
from .nonparametric import _call_text
from .results import NamedMatrix, NamedVector, RList, Table

VARIANCES = ("robust", "model", "bootstrap", "analytic")
ROBUST = Unset("robust")                     # the default: "robust", or "analytic" with delayed entry
BAND_CELLS = 2e7                             # rows x event times up to which plot() computes intervals without being asked


# ---------------------------------------------------------------------------------------------- calls of the core
class FGRows:
    """The rows of a Fine-Gray fit and its modifiers, in the order of the arguments of the core; what is None is absent. Weights of competing
    events by Kaplan-Meier within the censoring groups, or from Cox models with the covariates cens_z and trunc_z."""
    VECTORS = ("time", "status", "entry", "weights", "offset", "strata", "group", "cens_z", "trunc_z")

    def __init__(self, time, status, X, cause, entry=None, weights=None, offset=None, strata=None, group=None, entry_weights="zhang", cens_z=None, trunc_z=None):
        self.n, self.p = X.shape
        self.X, self.cause = np.ascontiguousarray(X), int(cause)
        self.time, self.status, self.entry, self.weights, self.offset, self.strata, self.group = time, status, entry, weights, offset, strata, group
        self.cens_z, self.trunc_z = (None if z is None else np.ascontiguousarray(z) for z in (cens_z, trunc_z))
        self.geskus, self.entry_weights = int(entry_weights == "geskus"), entry_weights
        self.pc, self.pt = (0 if z is None else z.shape[1] for z in (cens_z, trunc_z))

    @property
    def scan(self):
        """True without any modifier: the forward-backward scan of the core."""
        return all(v is None for v in (self.entry, self.weights, self.offset, self.strata, self.group, self.cens_z))

    def at(self, i):
        """The rows i, for a bootstrap sample."""
        own = {k: None if getattr(self, k) is None else getattr(self, k)[i] for k in self.VECTORS}
        return FGRows(X=self.X[i], cause=self.cause, entry_weights=self.entry_weights, **own)

    def args(self):
        return (self.n, self.p, self.entry, self.time, self.status, self.cause, self.X, self.weights, self.offset, self.strata, self.group,
                int(self.pc > 0), self.pc, self.cens_z, self.pt, self.trunc_z, self.geskus)

    def fit(self, max_iter, tol, cluster=None, analytic=False, influence=False):
        """The unified estimator of the core (ADR-012)."""
        p, (code, nc) = self.p, (None, 0) if cluster is None else codes_of(cluster)
        beta, model, robust, info = np.zeros(p), np.zeros(p * p), np.zeros(p * p), FitInfo()
        exact = np.zeros(p * p) if analytic else None
        infl = np.zeros((nc or self.n) * p) if influence else None
        cb, cv, tb, tv = np.zeros(max(self.pc, 1)), np.zeros(max(self.pc, 1) ** 2), np.zeros(max(self.pt, 1)), np.zeros(max(self.pt, 1) ** 2)
        tw = np.zeros(self.n)
        rc = lib.sc_fg_fit(*self.args(), code, nc, int(max_iter), float(tol), beta, model, robust, exact, infl, cb, cv, tb, tv, tw, ctypes.byref(info))
        if self.pc and rc == -4:
            raise ConvergenceError(f"fg(): the Cox model for the {'censoring or entry' if self.pt else 'censoring'} time cannot be estimated (too few censored subjects "
                                   "for its covariates, or separation); use fewer covariates in censoring")
        check(rc, "fg")
        return dict(beta=beta, info=info, model=model.reshape(p, p), robust=robust.reshape(p, p), analytic=None if exact is None else exact.reshape(p, p),
                    influence=None if infl is None else infl.reshape(nc or self.n, p), cens=(cb, cv.reshape(len(cb), -1)) if self.pc else None,
                    trunc=(tb, tv.reshape(len(tb), -1)) if self.pt else None, trunc_weight=tw if self.pc and self.entry is not None else None)

    def fit_scan(self, max_iter, tol):
        p = self.p
        beta, model, robust, info = np.zeros(p), np.zeros(p * p), np.zeros(p * p), FitInfo()
        check(lib.sc_finegray(self.n, p, self.time, self.status, self.X, self.cause, int(max_iter), float(tol), beta, model, robust, ctypes.byref(info)), "fg")
        return dict(beta=beta, info=info, model=model.reshape(p, p), robust=robust.reshape(p, p), analytic=None, cens=None, trunc=None, trunc_weight=None)

    def expand(self, max_iter, tol):
        """The weighted (start, stop] rows: subject (from 0), start, stop, status and weight."""
        ng = 1 if self.group is None else int(self.group.max()) + 1

        def call(cap):
            id, st, m = np.empty(max(cap, 1), dtype=np.int32), np.empty(max(cap, 1), dtype=np.int32), np.zeros(1, dtype=np.int32)
            start, stop, w = (np.empty(max(cap, 1)) for _ in range(3))
            check(lib.sc_fg_expand_ext(self.n, self.time, self.status, self.entry, self.cause, self.weights, self.group, ng, self.geskus, self.strata, self.pc,
                                       self.cens_z, self.pt, self.trunc_z, int(max_iter), float(tol), cap, id, start, stop, st, w, m), "Fine-Gray weights")
            return int(m[0]), (id, start, stop, st, w)
        m, _ = call(0)
        return tuple(v[:m] for v in call(m)[1])

    def baseline(self, beta):
        """The cumulative baseline subdistribution hazard at x = 0 and offset 0: times, values and stratum codes."""
        t, H, s, m = np.empty(self.n), np.empty(self.n), np.zeros(self.n, dtype=np.int32), np.zeros(1, dtype=np.int32)
        if self.scan:
            rc = lib.sc_finegray_baseline(self.n, self.p, self.time, self.status, self.X, self.cause, beta, None, t, H, m)
        else:
            rc = lib.sc_fg_fit_baseline(*self.args(), beta, None, t, H, s, m)
        check(rc, "baseline subdistribution hazard")
        k = int(m[0])
        return t[:k], H[:k], s[:k]

    def baseline_for(self, beta, X):
        """The baseline as it enters the predictions of the rows X, and these rows, both measured from the means of the fit where the covariates lie far from 0."""
        given = self.X
        self.X, X = _core.centred(given, beta, X)
        try:
            return self.baseline(beta), X
        finally:
            self.X = given

    def incidence_errors(self, cluster, X, offset, strata, times, threads):
        """Standard errors of the incidences for the rows of X at the times (Zhang, Zhang and Fine 2011, Appendix C)."""
        code, nc = (None, 0) if cluster is None else codes_of(cluster)
        F, se = np.empty(len(X) * len(times)), np.empty(len(X) * len(times))
        check(lib.sc_fg_cif_se(*self.args(), code, nc, 100, 1e-10, len(X), np.ascontiguousarray(X), offset, strata, len(times), times, F, se, threads),
              "standard errors of the incidences")
        return se.reshape(len(X), -1)


def _cif(X, beta, base, times, strata, offset):
    """Cumulative incidences 1 - exp(-H0(t) exp(lp)), one row per row of X with the baseline of its stratum."""
    t, H, s = base
    out = np.zeros((len(X), len(times)))
    codes = np.zeros(len(X), dtype=np.int32) if strata is None else strata
    for k in np.unique(codes):
        rows, own = codes == k, s == k
        Z, o = np.ascontiguousarray(X[rows]), None if offset is None else np.ascontiguousarray(offset[rows])
        F = np.empty(len(Z) * len(times))
        check(lib.sc_subdist_cif(*Z.shape, Z, o, beta, len(times), _core.step_at(t[own], H[own], times, 0.0), F), "prediction")
        out[rows] = F.reshape(len(Z), -1)
    return out


# ---------------------------------------------------------------------------------------------- arguments
def _calls(node):
    return ([call_name(node)] if isinstance(node, Call) else []) + [s for a in getattr(node, "args", ()) for s in _calls(a)]


def _model_covariates(given, data, f, arg, what=None):
    """The design matrix of censoring = or truncation =, on the rows of the model frame: (X, names, text), or None."""
    if given is None:
        return None
    try:
        node = _one_sided(given, arg)
    except FormulaError:
        raise FormulaError(f"{arg} must be a one-sided formula such as ~ age + sex") from None
    text = deparse(node)
    if {"strata", "cluster", "offset"} & set(_calls(node)):
        raise FormulaError(f"{arg} ({text}): strata(), cluster() and offset() are not allowed; censoring groups are set by censoring_strata (or the model strata)")
    try:
        tt = terms_formula(Call("~", [node]), data_names=Env(data).names)
        X, names, _, _ = model_matrix(tt, model_frame(tt, data, na_action="pass"))
    except SurvXError as e:
        raise FormulaError(f"{arg} ({text}): {e}") from None
    keep = [j for j, name in enumerate(names) if name != "(Intercept)"]
    if not keep:
        raise FormulaError(f"{arg} ({text}) has no covariate")
    if len(X) != len(f.time) + len(f.mf.omitted):
        raise FormulaError(f"{arg} ({text}) does not have one row per row of data")
    X, names = np.delete(X, f.mf.omitted, axis=0)[:, keep], [names[j] for j in keep]
    if not np.isfinite(X).all():
        raise FormulaError(f"{arg} ({text}) has missing or non-finite values in the rows used by the model")
    check_collinear(X, names, what=what or f"covariates of the {arg} model")
    return np.ascontiguousarray(X), names, text


def _case_weights(weights, f):
    if weights is None:
        return None
    n, w = len(f.time), numeric_vector(weights, "weights", allow_bool=True)
    if len(f.mf.omitted) and len(w) == n + len(f.mf.omitted):
        w = np.delete(w, f.mf.omitted)
    if len(w) != n:
        raise InvalidInputError("weights must have one value per row of data")
    if not np.isfinite(w).all() or (w < 0).any():
        raise InvalidInputError("weights must be finite and not negative")
    if not (w > 0).any():
        raise InvalidInputError("all weights are zero")
    return np.ascontiguousarray(w)


def _censoring_groups(given, data, f):
    """The groups in which the censoring and entry distributions are estimated: codes, levels and text; by default the model strata."""
    if given is None:
        return f.strata, f.strata_levels, None
    try:
        node = _one_sided(given, "censoring_strata")
    except FormulaError:
        raise FormulaError("censoring_strata must be a one-sided formula such as ~ site or ~ strata(site, sex)") from None
    text = deparse(node)
    try:
        x = evaluate(node, Env(data, specials=True))
    except SurvXError as e:
        raise FormulaError(f"censoring_strata ({text}): {e}") from None
    n = len(f.time) + len(f.mf.omitted)
    if length(x) != n:
        raise FormulaError(f"censoring_strata ({text}) has {length(x)} values but the data have {n} rows")
    x = take(x, np.delete(np.arange(n), f.mf.omitted))
    if row_na(x).any():
        raise FormulaError(f"censoring_strata ({text}) has missing values in the rows used by the model")
    g = droplevels(as_factor(x))
    return g.codes.astype(np.int32), [str(v) for v in g.levels], text


def bootstrap_variance(coef_of, units, B, seed, names):
    """The covariance matrix of the coefficients over B samples of the units (arrays of rows); coef_of(b, chosen units) gives the coefficients of
    one sample, or None when it cannot be fitted (Efron and Tibshirani 1993)."""
    est = np.full((B, len(names)), np.nan)
    for b, draw in enumerate(_core.resample(len(units), B, seed)):
        try:
            v = coef_of([units[k] for k in draw])
        except SurvXError:
            v = None
        if v is not None:
            est[b] = v
    V, ok = np.empty(len(names) ** 2), np.zeros(1, dtype=np.int32)
    check(lib.sc_cov_complete(B, len(names), est, V, ok), "bootstrap variance")
    nok = int(ok[0])
    if nok < 10 or 2 * nok < B:
        raise InvalidInputError(f"the bootstrap failed: only {nok} of {B} samples could be fitted")
    if nok < B:
        warn(f"{B - nok} of {B} bootstrap samples could not be fitted and were left out")
    return NamedMatrix(V.reshape(len(names), len(names)), names, attrs={"B": nok})


def rows_by(codes, C):
    """The rows of every cluster 0..C-1, in the order of the data."""
    order = np.argsort(codes, kind="stable")
    return np.split(order, np.searchsorted(codes[order], np.arange(1, C)))


# ---------------------------------------------------------------------------------------------- the class
class FineGrayFit(SurvXFit):
    """The result of :func:`fg`. Attributes: ``coefficients``, ``vcov_matrix`` (as chosen by variance; also ``vcov()``), ``vcov_robust``,
    ``vcov_model``, ``vcov_analytic``, ``vcov_boot``, ``loglik`` (log pseudo-likelihood), ``loglik_null``, ``cause``, ``n``, ``nevent``,
    ``converged``, ``cens_coefficients`` and ``trunc_coefficients`` (of the models for censoring and entry), ``trunc_weight`` and the data."""
    _r_class = "FineGrayFit"
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "coefficients", "vcov", "loglik", "n", "nevent", "iterations", "converged",
              "flags", "time", "status", "X", "cause", "variance", "vcov_model", "vcov_robust", "loglik_null", "entry", "expanded", "vcov_boot",
              "vcov_analytic", "weights", "offset", "offset_terms", "strata", "strata_levels", "strata_vars", "cluster", "cens_group", "cens_levels",
              "cens_text", "entry_weights", "scan", "cens_z", "cens_formula", "cens_coefficients", "cens_vcov", "trunc_z", "trunc_formula",
              "trunc_coefficients", "trunc_vcov", "trunc_weight")

    def _undefined_text(self, generic):
        if generic == "simulate":
            return ("simulate() is not defined for a Fine-Gray model: it models the incidence of one cause only, so the competing events of new data are not "
                    "specified; use csc() or directcif()")
        return super()._undefined_text(generic)

    def _method_keys(self):
        entry, v = self.entry is not None, self.variance
        return ["fine_gray1999", *(["geskus2011", "andersen_gill1982"] if entry else []), *(["lin_wei1989" if entry else "white1982"] if v == "robust" else []),
                *(["efron1993"] if v == "bootstrap" else []), *(["scheike_zhang_gerds2008", "scheike_zhang2011", "breslow1974"] if self.cens_z is not None else []),
                *(["vakulenko2022", "wang_ying_xu2024"] if self.trunc_z is not None else [])]

    def _cause(self, cause):
        own_cause(self.cause, cause)

    def _loglik_nobs(self):
        return self.nevent                                    # Volinsky and Raftery (2000), section 3

    def _anova_ok(self):
        raise InvalidInputError("anova: the Fine-Gray model maximises a weighted pseudo-likelihood, so likelihood-ratio tests are not valid; "
                                "use the Wald tests of summary()")

    def _estimates(self, level):
        return est_frame(self.cause, self.coefficients.names, "beta", "log subdistribution hazard ratio", self.coefficients.values,
                         _core.se_of(self.vcov_matrix.values), level, True)

    def _rows(self):
        return FGRows(self.time, self.status, self.X, self.cause, self.entry, self.weights, self.offset, self.strata, self.cens_group,
                      self.entry_weights or "zhang", self.cens_z, self.trunc_z)

    # ---- the report
    def _report(self, level, detail):
        e, count = estimates(self, level=level), np.count_nonzero
        units = "subjects" if self.cluster is None else "clusters"
        model = lambda v: ", ".join(f"{a} = {b}" for a, b in zip(v.names, fmt.format_real(v.values, 3)))
        out = [f"Fine-Gray regression for the cumulative incidence of cause {self.cause}",
               f"  Subjects: {self.n}   events of cause {self.cause}: {self.nevent}   other events: {count((self.status != 0) & (self.status != self.cause))}   "
               f"censored: {count(self.status == 0)}"]
        if self.entry is not None:
            out.append("  Delayed entry: " + ("case weights 1/H of the entry model with Cox censoring weights" if self.cens_z is not None else
                                              "censoring and truncation weights of Geskus (2011)" if self.entry_weights == "geskus" else
                                              "weights of Zhang, Zhang and Fine (2011)"))
        if self.weights is not None:
            out.append("  Case weights: the censoring and entry distributions are estimated with the weights")
        if self.strata is not None:
            out.append(f"  Model strata: {', '.join(self.strata_vars)} ({len(self.strata_levels)} levels)")
        if self.cens_text is not None:
            out.append(f"  Censoring groups: {self.cens_text} ({len(self.cens_levels)} levels)")
        elif self.cens_group is not None:
            out.append("  Censoring groups: the model strata")
        if self.cens_z is not None:
            out.append(f"  Censoring model: Cox regression on {self.cens_formula} (Breslow baseline; coefficients {model(self.cens_coefficients)})")
        if self.trunc_z is not None:
            out.append(f"  Entry model: Cox regression in reversed time on {self.trunc_formula} (case weights 1/H; coefficients {model(self.trunc_coefficients)})")
        elif self.cens_z is not None and self.entry is not None:
            out.append("  Entry model: marginal distribution of the entry time (case weights 1/H)")
        if self.trunc_weight is not None:
            q = _core.quantile(self.trunc_weight, [0, 0.5, 0.9, 1])
            out.append("  Entry weights 1/H: " + ", ".join(f"{k} {fmt.format_real([v], 3)[0]}" for k, v in zip(("min", "median", "90%", "max"), q)))
            if q[3] > 10:
                out.append("  Warning: some entry weights exceed 10; the estimate and its standard error are then unstable (heavy tail); variance = \"bootstrap\" is available")
        if self.offset is not None:
            out.append("  Offset: " + " + ".join(self.offset_terms))
        out.append("  Standard errors: " + (
            "model-based" if self.variance == "model" else
            f"bootstrap of the subjects ({self.vcov_boot.attrs['B']} samples)" if self.variance == "bootstrap" else
            f"analytic over {units} (infinitesimal jackknife; includes the estimated weights)" if self.variance == "analytic" else
            "robust sandwich (Fine & Gray 1999)" if self.scan else
            f"robust sandwich over {units} (Fine & Gray 1999, with the estimated censoring distribution)" if self.entry is None else
            f"robust sandwich over {units} (Lin & Wei 1989), censoring weights taken as known"))
        if self.entry is not None and self.variance == "robust":
            out.append("  Note: these standard errors can be too small because the estimation of the weights is ignored; variance = \"bootstrap\" accounts for it")
        if self.variance == "bootstrap" and self.cluster is not None:
            out.append("  The bootstrap resamples whole clusters")
        out += ["", *(["Effect of covariates: subdistribution hazard ratio (sHR)", *effect_lines(e, "sHR", level, self.xlevels), ""] if len(self.coefficients)
                                                    else [OFFSET_ONLY]),
                *cif_reading_lines(e, self.xlevels, f"cause {self.cause}", level)]
        if detail:
            out += ["", f"Log pseudo-likelihood: {self.loglik:.3f} (null model: {self.loglik_null:.3f}); iterations: {self.iterations}"]
        if detail and len(self.coefficients):
            out += ["sHR > 1: higher cumulative incidence of this cause at every time; sHR < 1: lower.",
                    "The size of an sHR is not a ratio of risks; use predict() for absolute risks.",
                    "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level."]
        return [*out, *status_lines(self.converged, self.flags), "", *_render.method_lines(self._method_keys())]

    # ---- predictions
    def _standard_errors(self, X, times, strata, offset, threads):
        """Standard errors of the incidences from the influence of the case weights (Zhang, Zhang and Fine 2011; ADR-036)."""
        if not np.isfinite(X).all():
            raise InvalidInputError("newdata has missing values in the covariates of a model")
        return self._rows().incidence_errors(self.cluster, X, offset, strata, times, threads)

    def _incidence(self, X, times, strata, offset):
        beta = self.coefficients.values
        base, X = self._rows().baseline_for(beta, X)
        return _cif(X, beta, base, times, strata, offset)

    @public()
    def predict(self, newdata=None, times=None, se=False, level=0.95, threads=1, cause=None):
        """The cumulative incidence of the cause at chosen times.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of strata() and offset(); None: the rows of the fit.
        times : array-like
            The times, required.
        se : bool
            True: also standard errors and confidence limits; needs newdata.
        level : float
            Confidence level of the limits.
        threads : int
            Number of threads for the standard errors; the result does not depend on it.
        cause : int or None
            Only the cause of the fit is accepted.

        Returns
        -------
        NamedMatrix or RList
            One row per row of newdata and one column per time. With ``se=True`` the matrices ``cif``, ``se``, ``lower`` and ``upper``: limits on
            the complementary log-log scale, standard errors from the infinitesimal jackknife of the coefficients and of the baseline, the
            estimation of the weights included (Zhang, Zhang and Fine 2011).
        """
        self._cause(cause)
        if times is None:
            raise InvalidInputError("predict(): times are needed: the cumulative incidence is predicted at given times")
        if se and newdata is None:
            raise InvalidInputError("se = TRUE needs newdata")
        times = np.ascontiguousarray(np.atleast_1d(np.asarray(times, dtype=np.float64)))
        f = self._frame
        X, strata, offset = sx_new_x(f, newdata)[0], sx_new_strata(f, newdata), sx_new_offset(f, newdata)
        named = lambda M: NamedMatrix(M, None, time_columns(times))
        F = self._incidence(X, times, strata, offset)
        if not se:
            return named(F)
        s = self._standard_errors(X, times, strata, offset, int(threads))
        lower, upper = _core.cif_interval(F, s, upper_quantile(level))
        return RList(cif=named(F), se=named(s), lower=named(lower), upper=named(upper))

    @public(type=("dfbeta", "dfbetas"))
    def residuals(self, type="dfbeta", cause=None):
        """The influence of every subject (every cluster with cluster()) on the coefficients.

        type: "dfbeta", or "dfbetas" in units of the standard errors. The estimation of the censoring distribution is included; with delayed
        entry the values are the infinitesimal jackknife of the case weights.
        """
        self._cause(cause)
        r = self._rows().fit(50, 1e-10, self.cluster, influence=True)
        D = r["influence"]
        if type == "dfbetas":
            D = _ew.ew(_ew.DIV, D.reshape(-1), np.tile(_core.se_of(r["model"]), len(D))).reshape(D.shape)
        names = None if self.cluster is None else [fmt.as_character_num(v) if isinstance(v, (float, np.floating)) else str(v) for v in dict.fromkeys(self.cluster.tolist())]
        return NamedMatrix(D, names, self.coefficients.names)

    @figure(omit=("interval", "reference", "shade"))
    def plot(self, d, newdata=None, times=None, conf_int=None, level=0.95, risk_table=True, mark_times=None, percent=False, grid=False, labels=None):
        """Predicted cumulative incidence curves, one per row of ``newdata``; without it one for typical covariate values (in every stratum).

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, one curve per row. None: means of numeric covariates and most frequent levels, the offset at its mean.
        times : array-like or None
            Times at which the curves are computed; None: every event time.
        conf_int : bool or None
            Pointwise confidence intervals as shaded bands, with the standard errors of ``predict(se=True)``. None: yes, unless the data are so
            large that they take long (more than 20 million pairs of a subject and an event time).
        level : float
            Level of the intervals.
        risk_table : bool
            The number of subjects of the fit at risk of any event below the curves.
        mark_times : array-like or None
            Times at which the cumulative incidence is marked and written.
        percent, grid : bool
            Probabilities as percentages; light horizontal lines.
        labels : list of str or None
            Names of the curves in the legend.
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale, yscale
            Limits, ticks and scales of the axes.
        legend : bool or dict
            False: no legend; a dict sets loc, ncol, title, labels, order, lwd, fontsize.
        col, lty, lwd, marker : one value or one for every curve
            Colour, line type, line width and marker.
        alpha, ax, figsize, style
            Opacity of the bands, axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        last = _core.reduce(_core.MAX, self.time)
        at = grid_step(self.time, self.status, last) if times is None else np.unique(np.asarray(times, dtype=np.float64))
        f = self._frame
        if newdata is None:
            X, offset, strata = profile(self), None, None
            names, sub = ["typical covariate values"], "typical covariate values"
            if self.strata is not None:
                names, strata = list(self.strata_levels), np.arange(len(self.strata_levels), dtype=np.int32)
                X = np.repeat(X, len(names), axis=0)
            if self.offset is not None:
                offset, sub = np.repeat(_core.col_means(self.offset.reshape(-1, 1)), len(X)), sub + ", offset at its mean"
        else:
            X, strata, offset = sx_new_x(f, some_rows(newdata))[0], sx_new_strata(f, newdata), sx_new_offset(f, newdata)
            complete_rows(len(X), X, offset)
            index = getattr(newdata, "index", None)
            plain = index is None or callable(index) or type(index).__name__ == "RangeIndex" or len(set(map(str, index))) < len(X)
            names, sub = [f"profile {i + 1}" for i in range(len(X))] if plain else [str(v) for v in index], "given covariate values"
        names = group_names(labels, names)
        F = self._incidence(X, at, strata, offset)
        if conf_int is None:
            conf_int = float(self.n) * self.nevent <= BAND_CELLS
        lower = upper = np.full(F.shape, np.nan)
        if conf_int:
            lower, upper = _core.cif_interval(F, self._standard_errors(X, at, strata, offset, 1), upper_quantile(level))
        d.texts(xlab="Time", ylab=f"Cumulative incidence of cause {self.cause}",
                subtitle=f"Fine-Gray model: {sub}" + (f", {percent_text(level)} pointwise intervals" if conf_int else ""))
        nr, nt = F.shape
        table = Table({"curve": np.repeat(np.array(names, dtype=object), nt), "cause": np.full(nr * nt, self.cause), "time": np.tile(at, nr), "cif": F.reshape(-1),
                       "lower": lower.reshape(-1), "upper": upper.reshape(-1), "step": np.ones(nr * nt, dtype=bool)})
        risk = None
        if risk_table:
            risk = [("all subjects", numbers_at_risk(self.time, self.entry))]
        marks, marked = mark_values(mark_times), None
        if marks is not None:
            P = self._incidence(X, marks, strata, offset)
            marked = marked_rows(names, [self.cause], marks, lambda i, k: P[i])
        draw_cif(d, table, names, [self.cause], [f"Cause {self.cause}"], "overlay", bool(conf_int), False, marks, percent, grid, risk, last, marked=marked)
        return table


# ---------------------------------------------------------------------------------------------- the function
@public(variance=VARIANCES, entry_weights=("zhang", "geskus"))
def fg(formula, data, cause=1, variance=ROBUST, max_iter=50, tol=1e-10, B=200, rng=None, weights=None, censoring_strata=None, entry_weights="zhang",
       censoring=None, truncation=None):
    """Fine-Gray regression for the cumulative incidence of a competing risk.

    The proportional subdistribution hazards model of Fine and Gray (1999): the effect of covariates on the probability of having the event of
    one cause by time t when other events compete with it. Strata, clusters, case weights, offsets, delayed entry, groups or covariates of the
    censoring distribution and a shared gamma frailty are supported, together.

    Use it when there are several event types and the question is how covariates change the risk of one of them. For the rate of the event among
    those still event-free use cause-specific hazards; with one event type use :func:`cox`; without covariates :func:`aj` and :func:`gray_test`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ x + g"``; the status is 0 (censored) or the number of the event type. ``"Event(time, status, entry) ~ ..."`` for
        delayed entry. Special terms on the right: ``strata(v)`` (a baseline for every level), ``cluster(id)`` (correlated rows), ``offset(v)``
        and ``frailty(id)`` (a shared gamma frailty; the result is then a FrailtyFit).
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    cause : int
        The event type of interest; all other non-zero codes are competing events.
    variance : {"robust", "model", "bootstrap", "analytic"}
        The standard errors. Not given: "robust", with delayed entry "analytic". "robust": the sandwich of Fine and Gray (1999), with the estimated
        censoring distribution; with delayed entry it takes the weights as known. "analytic": the infinitesimal jackknife of the case weights,
        which includes the estimation of all weights. "bootstrap": the subjects (or clusters) are resampled ``B`` times; the most accurate choice
        with delayed entry in small samples (below about 300). "model": the inverse information, for comparison only.
    max_iter : int
        Largest number of Newton-Raphson iterations.
    tol : float
        Iteration stops when the relative change of the log pseudo-likelihood is below tol.
    B : int
        Number of bootstrap samples.
    rng : int or numpy.random.Generator
        Required for the bootstrap. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.
    weights : array-like or None
        Non-negative case weights, one per row of data; whole numbers are repetitions of the row.
    censoring_strata : str or None
        ``"~ site"`` or ``"~ strata(site, sex)"``: the groups in which the censoring (and entry) distributions are estimated. None: the model strata.
    entry_weights : {"zhang", "geskus"}
        The weights of competing events with delayed entry (Zhang, Zhang and Fine 2011; Geskus 2011); equal without tied times.
    censoring : str or None
        ``"~ age + sex"``: covariates of a Cox model for the censoring time. None: Kaplan-Meier, censoring does not depend on covariates.
    truncation : str or None
        With delayed entry and ``censoring``: covariates of a Cox model in reversed time for the entry time.

    Returns
    -------
    FineGrayFit
        With ``summary()``, ``coef()``, ``vcov()``, ``confint()``, ``logLik()``, ``AIC()``, ``BIC()``, ``predict(newdata, times, se)``,
        ``residuals(type)``, ``plot(newdata)``, ``update("~ . - x")`` and ``to_frame()``. With frailty(): a FrailtyFit.

    Notes
    -----
    The effect is the subdistribution hazard ratio (sHR): above 1 the cumulative incidence of the cause is higher at every time. Its size is not a
    ratio of risks; report ``predict()`` next to it. Subjects with a competing event stay in the risk set with weights G(t-)/G(T-), G the censoring
    distribution; tied event times are handled by the method of Breslow. Weights, strata, clusters and censoring groups are extensions of the
    published methods. The standard errors with frailty() come from the profile pseudo-likelihood with the weights taken as known, or from a
    bootstrap of the clusters; delayed entry is refused there. The likelihood is a pseudo-likelihood: ``anova()`` stops. Models fitted separately
    for each cause can give incidences that add up to more than one. Collinear covariates stop the fit with their names.
    Sources: ``sx_references("fg")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> x, arm = r.normal(size=400), np.repeat(["control", "new"], 200)
    >>> relapse, death = r.exponential(10 * np.exp(-0.5 * x)), r.exponential(20, 400)
    >>> end = r.uniform(0, 12, 400)
    >>> time = np.minimum(np.minimum(relapse, death), end)
    >>> data = {"time": time, "status": np.where(time == end, 0, np.where(relapse < death, 1, 2)), "x": x, "arm": arm}
    >>> fit = survx.fg("Event(time, status) ~ x + arm", data, cause=1)
    >>> fit.coef().names
    ['x', 'armnew']
    >>> risk = fit.predict({"x": [0, 0], "arm": ["control", "new"]}, times=[2, 5], se=True)
    >>> risk["cif"].shape
    (2, 2)
    """
    args = {"cause": int(cause), "variance": variance, "max_iter": int(max_iter), "tol": float(tol), "B": int(B), "rng": rng, "weights": weights,
            "censoring_strata": censoring_strata, "entry_weights": entry_weights, "censoring": censoring, "truncation": truncation}
    defaults = {"cause": 1, "variance": "robust", "max_iter": 50, "tol": 1e-10, "B": 200, "rng": None, "weights": None, "censoring_strata": None,
                "entry_weights": "zhang", "censoring": None, "truncation": None}
    cause, max_iter, B, given = args["cause"], args["max_iter"], args["B"], variance is not ROBUST
    variance, seed, source = str(variance), None, None
    if variance == "bootstrap":
        seed, source = resolve_seed(rng), "generator" if isinstance(rng, np.random.Generator) else "user"
    f = sx_frame(formula, data, entry_ok=True, what="fg()", specials_ok=True, offset_ok=True, frailty_ok=True)
    names, n = f.colnames, len(f.time)
    if not names and f.offset is None:
        raise InvalidInputError("at least one covariate or an offset() is needed")
    if not given and f.entry is not None:
        variance = "analytic"
    w = _case_weights(weights, f)
    group, levels, text = _censoring_groups(censoring_strata, data, f)
    cz, tz = _model_covariates(censoring, data, f, "censoring"), _model_covariates(truncation, data, f, "truncation")
    if tz is not None and f.entry is None:
        raise InvalidInputError("truncation = ~ ... needs delayed entry: use Event(time, status, entry = entry)")
    if tz is not None and cz is None:
        raise InvalidInputError("truncation = ~ ... needs a censoring model as well (censoring = ~ ...); the Kaplan-Meier weights assume that the entry time does "
                                "not depend on covariates")
    if cz is not None and f.entry is not None and (f.strata is not None or group is not None):
        raise InvalidInputError("censoring = ~ ... with delayed entry is not available with model strata or censoring_strata yet")
    rows = FGRows(f.time, f.status, f.X, cause, f.entry, w, f.offset, f.strata, group, entry_weights, cz and cz[0], tz and tz[0])
    record = Record("fg", {"formula": formula, **args, "variance": variance, "rng": None}, removed=len(f.mf.omitted), seed=seed, seed_from=source)
    common = dict(settings=record, _record=record, model_call=_call_text("fg", formula, args, defaults), _data=data, _call=(fg, formula, args if given else {k: v for k, v in args.items() if k != "variance"}),
                  _frame=light_frame(f), terms=f.terms, xlevels=f.xlevels, contrasts=f.contrasts, time=f.time, X=f.X, offset=f.offset,
                  offset_terms=f.offset_terms, strata=f.strata, strata_levels=f.strata_levels, strata_vars=f.strata_vars, n=n)
    if f.frailty is not None:
        from .frailty import fg_frailty
        return fg_frailty(f, rows, common, variance, given, max_iter, tol, B, seed)
    cluster = None if f.cluster is None else _labels(f.cluster)
    scan = rows.scan and cluster is None
    r = rows.fit_scan(max_iter, tol) if scan else rows.fit(max_iter, tol, cluster, analytic=variance == "analytic")
    exact = None if variance != "analytic" else r["robust"] if scan else r["analytic"]
    V, boot = {"model": r["model"], "analytic": exact}.get(variance, r["robust"]), None
    if variance == "bootstrap":
        if B < 2:
            raise InvalidInputError("B must be at least 2")

        def coef_of(units):
            own = rows.at(np.concatenate(units))
            s = own.fit_scan(max_iter, tol) if scan else own.fit(max_iter, tol)
            return s["beta"] if s["info"].converged else None
        units = list(np.arange(n).reshape(-1, 1)) if cluster is None else rows_by(*codes_of(cluster))
        boot = bootstrap_variance(coef_of, units, B, seed, names)
        V = boot.values
    info, matrix = r["info"], lambda M, k=names: None if M is None else NamedMatrix(M, k)
    part = lambda z, k: (None, None) if z is None else (NamedVector(r[k][0], z[1]), NamedMatrix(r[k][1], z[1]))
    (cb, cv), (tb, tv) = part(cz, "cens"), part(tz, "trunc")
    return FineGrayFit(**common, status=f.status, coefficients=NamedVector(r["beta"], names), vcov=matrix(V), loglik=info.loglik, loglik_null=info.loglik_init,
                       nevent=int(np.count_nonzero(f.status == cause)), iterations=info.iterations, converged=bool(info.converged), flags=info.flags, cause=cause,
                       variance=variance, vcov_model=matrix(r["model"]), vcov_robust=matrix(r["robust"]), vcov_analytic=matrix(exact), vcov_boot=boot,
                       entry=f.entry, expanded=None, weights=w, cluster=cluster, cens_group=group, cens_levels=levels, cens_text=text,
                       entry_weights=None if f.entry is None or cz is not None else entry_weights, scan=scan, cens_z=cz and cz[0], cens_formula=cz and cz[2],
                       cens_coefficients=cb, cens_vcov=cv, trunc_z=tz and tz[0], trunc_formula=tz and tz[2], trunc_coefficients=tb, trunc_vcov=tv,
                       trunc_weight=r["trunc_weight"])
