"""parsurv(): parametric survival regression, a port of r/R/parametric.R with the methods of ParSurvFit of r/R/zz-output.R and r/R/diagnostics.R."""
import ctypes
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check
from ._formula import (Frame, FormulaError, _absent, _all_vars, _kinds, _newdata_types, _one_sided, check_collinear, delete_response, model_frame, model_matrix, refuse_offset,
                       sx_frame, sx_new_offset, sx_new_strata, sx_new_x, terms_formula, x_levels, some_rows)
from ._lib import lib
from ._marshal import FitInfo
from ._models import (SurvXFit, codes_of, complete_rows, concordance_line, effect_lines, newdata_labels, profile, reading_lines, single_cause, status_lines, test_text)
from ._plot._curves import axes_of_time, group_names, percent_text
from ._plot._figure import figure
from ._reval import Env
from ._rlang import Call, deparse
from ._settings import Record
from ._sim_method import simulator
from ._validate import numeric_vector
from .cox import _labels, light_frame
from .methods import est_frame, estimates, upper_quantile
from .nonparametric import _call_text
from .results import NamedMatrix, NamedVector, RList, Table

DISTRIBUTIONS = ("exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma", "rp", "pwexp")          # the codes 0 to 7 of the core
LABELS = {"exponential": "exponential", "weibull": "Weibull", "gompertz": "Gompertz", "lognormal": "log-normal", "loglogistic": "log-logistic",
          "gengamma": "generalized gamma", "rp": "Royston-Parmar spline", "pwexp": "piecewise exponential"}
SCALES = {"exponential": ("PH", "AFT"), "weibull": ("PH", "AFT"), "gompertz": ("PH",), "lognormal": ("AFT",), "loglogistic": ("AFT",),
          "gengamma": ("AFT",), "rp": ("PH",), "pwexp": ("PH",)}
TYPES = ("survival", "hazard", "cumhaz", "quantile", "rmst", "mean")                # the codes 0 to 5 of the core
RESIDUALS = ("martingale", "deviance", "coxsnell")
HALF = 0.5                                       # the default of p: predict() tells it from a number given by the user
NO_ANC = "anc must be a dict of one-sided formulas, for example anc={'%s': '~ x'}"


# ---------------------------------------------------------------------------------------------- the distribution
def distribution(baseline):
    if not isinstance(baseline, str):
        raise InvalidTypeError("baseline must be one name; fit one model per distribution and compare them with AIC(), or use model_scan()")
    b = baseline.lower()
    if b not in DISTRIBUTIONS:
        raise InvalidInputError("baseline must be one of " + ", ".join(f'"{k}"' for k in DISTRIBUTIONS))
    return b


def effect_scale(dist, scale):
    """The scale of the covariates, PH or AFT, checked against what the distribution supports."""
    allowed = SCALES[dist]
    if scale is None:
        return allowed[0]
    sc = scale.upper() if isinstance(scale, str) else None
    if sc not in ("PH", "AFT"):
        raise InvalidInputError('scale must be "PH" or "AFT"')
    if sc not in allowed:
        raise InvalidInputError(f"the {LABELS[dist]} distribution is available on the {' and '.join(allowed)} scale only "
                                f"({'proportional hazards' if sc == 'PH' else 'accelerated failure time'} was requested)")
    return sc


def baseline_knots(dist, time, status, df, knots, cuts):
    """The knots of the spline model on the log time scale, with the boundary knots at the smallest and largest event time and the internal ones at
    equally spaced quantiles of the log event times; the cut points of the piecewise exponential model, by default the quartiles of the event times."""
    events = time[status == 1]
    if dist == "rp":
        lt = np.atleast_1d(_ew.ew(_ew.LOG, events))
        if len(np.unique(lt)) < 2:
            raise InvalidInputError("the spline model needs at least two distinct event times")
        if knots is not None:
            knots = np.atleast_1d(np.asarray(knots, dtype=np.float64))
            if not len(knots) or not (np.isfinite(knots) & (knots > 0)).all():
                raise InvalidInputError("knots must be positive, finite times")
            inner = np.sort(_ew.ew(_ew.LOG, knots))
        else:
            if df is None:
                raise InvalidInputError("df must be a whole number of at least 1")
            inner = _core.quantile(lt, _core.seq(0, 1, int(df) + 1)[1:-1]) if df > 1 else np.empty(0)
        low, high = _core.reduce(_core.MIN, lt), _core.reduce(_core.MAX, lt)
        if ((inner <= low) | (inner >= high)).any():
            raise InvalidInputError("internal knots must lie strictly between the smallest and the largest event time")
        return np.r_[low, inner, high]
    if dist == "pwexp":
        if cuts is None:
            return np.array(list(dict.fromkeys(_core.quantile(events, [0.25, 0.5, 0.75]).tolist()))) if len(events) else np.empty(0)
        cuts = np.unique(np.asarray(cuts, dtype=np.float64))
        if not (np.isfinite(cuts) & (cuts > 0)).all():
            raise InvalidInputError("cuts must be positive and finite")
        return cuts
    return np.empty(0)


class Baseline:
    """A distribution with its scale and knots: the names of its shape parameters and the first arguments of the core functions."""

    def __init__(self, dist, scale, knots):
        self.dist, self.scale, self.knots = dist, scale, knots
        self.code, self.aft = DISTRIBUTIONS.index(dist), int(scale == "AFT")
        if dist == "gengamma":
            self.shape = ["log(scale)", "Q"]
        elif dist == "rp":
            self.shape = [f"gamma{j}" for j in range(1, len(knots))]
        elif dist == "pwexp":
            at = [fmt.as_character_num(_ew.ew(_ew.SIGNIF, k, 4)) for k in knots]
            self.shape = [f"log rate ratio ({a}, {b}]" for a, b in zip(at, [*at[1:], "Inf"])]
        elif dist == "exponential":
            self.shape = []
        else:
            self.shape = ["log(scale)" if self.aft else "shape" if dist == "gompertz" else "log(shape)"]
        # the names of anc: those of the coefficients without log(); for the piecewise exponential model the number of the interval
        self.anc_names = [f"interval{j + 2}" for j in range(len(self.shape))] if dist == "pwexp" else [
            s[4:-1] if s.startswith("log(") else s for s in self.shape]

    @property
    def label(self):
        return f"{LABELS[self.dist]}, {'accelerated failure time (AFT)' if self.aft else 'proportional hazards (PH)'}"

    def args(self):
        return self.code, self.aft, 0, len(self.knots), self.knots if len(self.knots) else np.zeros(1)


# ---------------------------------------------------------------------------------------------- the design: strata, shape covariates, offset
class Anc:
    """The covariates of the shape parameters (Jackson 2016, section 3.3): the formulas as given, one block of columns per named parameter in ``V``
    with the names ``names``, the parameter of every column in ``block``, and which column acts on which parameter in ``vuse``."""

    def __init__(self, given, base, data, rows):
        ok = base.anc_names
        if not ok:
            raise InvalidInputError(f"anc: the {LABELS[base.dist]} model has no shape parameter")
        if not isinstance(given, dict) or not given or not all(isinstance(k, str) and k for k in given):
            raise InvalidTypeError(NO_ANC % ok[0])
        try:
            nodes = {k: _one_sided(v, "anc") for k, v in given.items()}
        except FormulaError:
            raise InvalidInputError(NO_ANC % ok[0]) from None
        bad = [k for k in given if k not in ok]
        if bad:
            raise InvalidInputError(f"anc: {', '.join(map(repr, bad))} is not a shape parameter of the {base.label} model; its shape parameters are "
                                    + ", ".join(map(repr, ok)))
        self.formulas, self._frames, parts, self.names, self.block = dict(given), {}, [], [], []
        for k, node in nodes.items():
            tt = terms_formula(Call("~", [node]), specials=("strata", "cluster", "tt", "frailty"), data_names=Env(data).names)
            refuse_offset(tt)
            if any(tt.specials.values()):
                raise InvalidInputError(f"anc: the formula of '{k}' may contain ordinary covariates only (no strata(), cluster(), tt() or frailty())")
            try:
                mf = model_frame(tt, data, na_action="pass")
            except FormulaError as e:
                raise InvalidInputError(f"anc: the formula of '{k}': {e}") from None
            M, names, _, contrasts = model_matrix(tt, mf)
            keep = [j for j, c in enumerate(names) if c != "(Intercept)"]
            if not keep:
                raise InvalidInputError(f"anc: the formula of '{k}' has no covariate")
            M, names = np.ascontiguousarray(M[rows][:, keep]), [names[j] for j in keep]
            if not np.isfinite(M).all():
                raise InvalidInputError(f"anc: the covariates of '{k}' have missing or non-finite values in rows used by the model; remove or correct those rows")
            check_collinear(M, names, f"covariates of the shape parameter '{k}'")
            self._frames[k] = Frame(terms=mf.terms, xlevels=x_levels(tt, mf), contrasts=contrasts, kinds=_kinds(mf))
            parts.append(M)
            self.names += names
            self.block += [k] * len(names)
        self.V = np.concatenate(parts, axis=1)
        self.vuse = np.array([[int(b == s) for b in self.block] for s in ok], dtype=np.int32)

    def terms(self):
        """The terms of every shape parameter, for the comparison of nested models."""
        return {k: set(f.terms.term_labels) for k, f in self._frames.items()}

    def new(self, newdata):
        """The columns for new data."""
        out, env = [], Env(newdata, train=False)
        for k, f in self._frames.items():
            tt = delete_response(f.terms)
            miss = _absent([deparse(v) for v in tt.variables], env)
            if miss:
                raise InvalidInputError(f"newdata does not have the variable(s) of anc (covariates of the shape parameter '{k}'): " + ", ".join(map(repr, miss)))
            mf = model_frame(tt, newdata, train=False, na_action="pass", xlev=f.xlevels)
            _newdata_types(f.kinds, mf)
            M, names, _, _ = model_matrix(tt, mf, contrasts_arg=f.contrasts)
            out.append(M[:, [j for j, c in enumerate(names) if c != "(Intercept)"]])
        return np.concatenate(out, axis=1)


def written_anc(anc):
    """The formulas of anc as R writes them, for the record of the call; what is not a dict of formulas is refused later."""
    try:
        return {k: deparse(Call("~", [_one_sided(v, "anc")])) for k, v in anc.items()}
    except (FormulaError, AttributeError):
        return anc


class Design:
    """The rows of a fit or a prediction: covariates and stratum indicators X, the offset, and the columns V acting on the shape parameters, which are
    those of anc and then the stratum indicators on every shape parameter."""

    def __init__(self, base, X, offset, S, Va, vuse_a):
        self.X, self.offset = np.ascontiguousarray(X if S is None else np.concatenate([X, S], axis=1)), offset
        ns, parts = len(base.shape), [v for v in (Va, S) if v is not None]
        self.V = self.vuse = None
        if ns and parts:
            self.V = np.ascontiguousarray(np.concatenate(parts, axis=1))
            self.vuse = np.concatenate([*([] if Va is None else [vuse_a]), *([] if S is None else [np.ones((ns, S.shape[1]), dtype=np.int32)])], axis=1)
        self.nv = 0 if self.V is None else self.V.shape[1]

    def row(self, i):
        out = object.__new__(Design)
        out.X, out.offset = self.X[i:i + 1], None if self.offset is None else self.offset[i:i + 1]
        out.V, out.vuse, out.nv = None if self.V is None else self.V[i:i + 1], self.vuse, self.nv
        return out

    def uses(self):
        return self.nv, None if self.V is None else np.ascontiguousarray(self.vuse.reshape(-1), dtype=np.int32)


def stratum_names(levels, variables):
    """The names of those indicators."""
    return [f"{', '.join(variables)}={v}" for v in levels[1:]]


def stratum_columns(codes, levels):
    """Indicators of the strata after the first one."""
    return None if codes is None or len(levels) < 2 else (codes[:, None] == np.arange(1, len(levels))).astype(np.float64)


def case_weights(weights, f):
    """The case weights of the rows of the fit (R: .par_weights); None: not given."""
    if weights is None:
        return None
    w = numeric_vector(weights, "weights", allow_bool=False)
    if len(w) != f.mf.nrow_data:
        raise InvalidInputError("weights must have one value per row of data")
    w = np.ascontiguousarray(w[f.mf.rows])
    if not np.isfinite(w).all() or (w < 0).any():
        raise InvalidInputError("weights must be finite and non-negative")
    return w


class Modifiers:
    """What a fit has besides time, status and covariates: weights, offset, strata, shape covariates, clusters."""

    def __init__(self, f, data, anc, weights, robust, base, checked=False):
        rows, self.names, self.cluster = f.mf.rows, list(f.colnames), None if f.cluster is None else _labels(f.cluster)
        self.weights = case_weights(weights, f)
        self.anc = None if anc is None else Anc(anc, base, data, rows)
        S = stratum_columns(f.strata, f.strata_levels)
        s_names = [] if S is None else stratum_names(f.strata_levels, f.strata_vars)
        a = self.anc
        self._parts = base, f.offset, S, None if a is None else a.V, None if a is None else a.vuse
        self.design = Design(base, f.X, *self._parts[1:])
        self.without = Design(base, f.X[:, :0], *self._parts[1:])                    # the model without covariates keeps all the rest
        v_names = [*([] if a is None else a.names), *s_names]
        zeta = [f"{s}:{c}" for j, s in enumerate(base.shape) for c, u in zip(v_names, () if self.design.vuse is None else self.design.vuse[j]) if u]
        self.names = ["(Intercept)", *self.names, *s_names, *base.shape, *zeta]
        self.code, self.n_cluster = (None, 0) if self.cluster is None else codes_of(self.cluster)
        self.robust = robust or self.cluster is not None


class ParFit:
    """One maximum likelihood fit by the core. kind: 0 right-censored, 1 event, 2 in (time, time2], 3 in (0, time2]."""

    def __init__(self, base, m, D, time, kind, entry=None, time2=None, init=None, max_iter=200, tol=1e-10, robust=False):
        n, p = D.X.shape
        nv, vuse = D.uses()
        P = 1 + p + len(base.shape) + (0 if vuse is None else int(np.count_nonzero(vuse)))
        if init is not None:
            init = np.ascontiguousarray(np.atleast_1d(init), dtype=np.float64)
            if len(init) != P:
                raise InvalidInputError(f"init must have {P} values (intercept, covariates, strata, shape parameters, covariates of the shape parameters)")
        C = m.n_cluster or n
        self.theta, V, info = np.empty(P), np.empty(P * P), FitInfo()
        R, U = (np.empty(P * P), np.empty(C * P)) if robust else (None, None)
        check(lib.sc_par_fit2(n, p, *base.args(), entry, time, time2, kind, D.X, m.weights, D.offset, None, nv, D.V, vuse, m.code if robust else None,
                              C if robust else 0, init, max_iter, tol, self.theta, V, R, U, ctypes.byref(info)), "parametric fit")
        self.var_model = V.reshape(P, P)
        self.var = R.reshape(P, P) if robust else self.var_model
        d = np.diag(self.var)
        # a fit whose estimates or standard errors are not finite is never reported as converged
        ok = np.isfinite(self.theta).all() and np.isfinite(d).all() and (d >= 0).all() and math.isfinite(info.loglik)
        self.loglik, self.iterations, self.converged = info.loglik, info.iterations, bool(info.converged and ok)
        self.flags, self.nevent = info.flags, info.n_events


# ---------------------------------------------------------------------------------------------- pieces of the reports
def n_strata_columns(m):
    return max(len(m.strata_levels or ()) - 1, 0)


def par_estimates(m, cause, level):
    est, names, p, nS = m.coefficients.values, m.coefficients.names, m.X.shape[1], n_strata_columns(m)
    ns = len(m._baseline.shape)
    role = ["baseline", *["beta"] * p, *["stratum"] * nS, *["shape"] * ns, *["anc"] * (len(est) - 1 - p - nS - ns)]
    aft = m.scale == "AFT"
    origin = "log time scale" if aft else "log baseline rate"
    effect = "log time ratio" if aft else "log hazard ratio" if cause is None else "log cause-specific hazard ratio"
    scale = [{"beta": effect, "baseline": origin, "stratum": f"difference in {origin} from the first stratum", "anc": f"change in {s.split(':')[0]}"}.get(r, s)
             for r, s in zip(role, names)]
    return est_frame(cause, names, role, scale, est, _core.se_of(m.vcov_matrix.values), level, [r == "beta" for r in role])


def extra_lines(e, level):
    """Strata and covariates of the shape parameters, on the scale of estimation."""
    k = np.isin(e["role"], ["stratum", "anc"])
    if not k.any():
        return []
    return ["", "Strata and covariates of the shape parameters (scale of estimation; the shape parameters above are those of",
            "the first stratum with every shape covariate 0)",
            *_render.table_lines({"": e["term"][k], "estimate": _render.num(e["estimate"][k]), f"{_render.pct(level)} CI": _render.ci_text(e["lower"][k], e["upper"][k], 3),
                                  "p": _render.pval(e["p"][k])})]


def natural_baseline(m, level, e=None):
    """The baseline parameters on their natural scale, with the Wald limits of the estimation scale; e: the table of estimates, if it exists."""
    e, dist, aft = par_estimates(m, None, level) if e is None else e, m.dist, m.scale == "AFT"
    out = []
    for role, term, *v in zip(*(e[k] for k in ("role", "term", "estimate", "lower", "upper"))):
        if role not in ("baseline", "shape"):
            continue
        expo = True
        if role == "baseline":
            expo = dist != "rp"
            name = {"rp": "gamma0 (intercept of the spline)", "pwexp": "rate in the first interval exp(intercept)"}.get(
                dist, "time scale exp(intercept)" if aft else "baseline rate exp(intercept)") + ", all covariates 0"
        elif dist == "rp":
            name, expo = f"{term} (spline coefficient)", False
        elif dist == "pwexp":
            name = term.replace("log rate ratio", "rate ratio against the first interval,", 1)
        elif term == "Q":
            name, expo = "Q (0: log-normal, 1: Weibull, equal to sigma: gamma)", False
        elif term == "shape":
            name, expo = "Gompertz shape a (a < 0: a fraction never fails)", False
        elif term == "log(shape)":
            name = "Weibull shape (1: constant hazard, > 1 rising, < 1 falling)"
        else:
            name = "scale sigma of log time" + (" (Weibull shape = 1/sigma)" if dist == "weibull" else "")
        out.append((name, *(_ew.ew(_ew.EXP, x) if expo else x for x in v)))
    name, est, lower, upper = zip(*out)
    return _render.table_lines({"": list(name), "estimate": _render.num(est), f"{_render.pct(level)} CI": _render.ci_text(lower, upper, 3)})


def fit_lines(m):
    P, df = len(m.coefficients), m.X.shape[1]
    out = [f"Fit: log-likelihood {m.loglik:.2f} | AIC {m.AIC():.2f} | BIC {m.BIC():.2f} | {P} parameters"]
    if df and m.robust:
        out.append("     likelihood ratio test not shown: the standard errors are robust; the Wald tests above use them")
    elif df and math.isfinite(m.loglik_null):
        (stat,), (p,) = _core.lr_test(m.loglik, m.loglik_null, df)
        out.append(f"     likelihood ratio test against no covariates: chi-square {stat:.2f} on {df} df, p {test_text(p)}")
    return out


def anc_text(m):
    """The shape parameters with covariates, for the line of what the model includes."""
    names = [] if m.anc is None else list(dict.fromkeys(m.anc.block))
    return [f"covariates of the shape parameter{'s' if len(names) > 1 else ''} {', '.join(names)}"] if names else []


def distribution_keys(dist):
    return [*(["royston_parmar2002"] if dist == "rp" else []), *(["friedman1982"] if dist == "pwexp" else []),
            *(["prentice1974", "cox2007"] if dist == "gengamma" else [])]


# ---------------------------------------------------------------------------------------------- the class
class ParSurvFit(SurvXFit):
    """The result of :func:`parsurv`. Attributes: ``coefficients`` (intercept, covariates, strata, shape parameters, covariates of the shape
    parameters), ``vcov_matrix`` (robust when asked for; also ``vcov()``), ``vcov_model`` (inverse of the observed information), ``loglik``,
    ``loglik_null`` (without covariates), ``n``, ``nevent``, ``iterations``, ``converged``, ``dist``, ``scale``, ``knots`` (log times of the spline, or
    cut points), ``anc``, ``strata_levels``, ``cluster``, ``interval`` (left, right and type of interval-censored times) and the data."""
    _r_class = "ParSurvFit"
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "coefficients", "vcov", "loglik", "n", "nevent", "iterations", "converged", "flags",
              "time", "status", "X", "dist", "scale", "dist_code", "aft", "entry", "loglik_null", "event_label", "knots", "interval", "weights", "offset",
              "offset_terms", "cluster", "robust", "vcov_model", "strata", "strata_levels", "strata_vars", "anc")

    simulate = simulator(step=False, competing=False)

    @property
    def _baseline(self):
        return Baseline(self.dist, self.scale, self.knots)

    def _method_keys(self):
        return ["kalbfleisch2002", "lawless2003", *distribution_keys(self.dist), *([] if self.entry is None else ["klein2003"]),
                *([] if self.interval is None else ["lindsey_ryan1998", "sun2006"]), *(["lin_wei1989"] if self.robust else []),
                *([] if self.anc is None else ["jackson2016"]), "casella2002"]

    def _estimates(self, level):
        return par_estimates(self, None, level)

    def _design(self, newdata=None):
        """The design of new data, or that of the fit."""
        f, a = self._frame, self.anc
        X = sx_new_x(f, some_rows(newdata))[0]
        S = stratum_columns(sx_new_strata(f, newdata), self.strata_levels) if n_strata_columns(self) else None
        return Design(self._baseline, X, sx_new_offset(f, newdata), S, None if a is None else a.V if newdata is None else a.new(newdata), None if a is None else a.vuse)

    def _profile(self):
        """Typical covariate values, one row per stratum, with shape covariates and offset at their mean, and the names of the rows."""
        k, a = n_strata_columns(self) + 1, self.anc
        X = np.repeat(profile(self) if self.X.shape[1] else np.empty((1, 0)), k, axis=0)
        S = stratum_columns(np.arange(k), self.strata_levels) if k > 1 else None
        offset = None if self.offset is None else np.repeat(_core.col_means(self.offset.reshape(-1, 1)), k)
        Va = None if a is None else np.repeat(_core.col_means(a.V).reshape(1, -1), k, axis=0)
        more = ("" if a is None else ", shape covariates at their mean") + ("" if offset is None else ", offset at its mean")
        return Design(self._baseline, X, offset, S, Va, None if a is None else a.vuse), [
            f"typical covariate values{f', stratum {s}' if k > 1 else ''}{more}" for s in (self.strata_levels if k > 1 else [""])]

    def _predict(self, D, at, type, se=False, level=0.95, average=False):
        """The estimates, or (with se) the estimates, standard errors and limits, as arrays with one row per row of D."""
        n, p = D.X.shape
        nv, vuse = D.uses()
        nt, nr = len(at), 1 if average else n
        V = self.vcov_matrix.values
        V = np.ascontiguousarray(V).reshape(-1) if se and np.isfinite(V).all() else None
        est, s = np.empty(nr * nt), np.full(nr * nt, np.nan)
        check(lib.sc_par_predict2(*self._baseline.args(), p, nv, vuse, self.coefficients.values, V, n, D.X, D.offset, D.V, nt, at, TYPES.index(type), int(average),
                                  est, None if V is None else s), "predict")
        if not se:
            return est.reshape(nr, nt)
        z = upper_quantile(level)
        if type == "survival":
            lower, upper = _core.cif_interval(est, s, z)
        else:
            lower, upper = _core.log_limits(est, s, z)
        return tuple(v.reshape(nr, nt) for v in (est, s, lower, upper))

    def _report(self, level, detail):
        e, nS = estimates(self, level=level), n_strata_columns(self)
        out = [f"Parametric survival regression: {self._baseline.label}"]
        if self.interval is not None:
            size = [int(np.count_nonzero(self.interval["type"] == k)) for k in range(4)]
            out.append(f"  Subjects: {self.n}   interval-censored: {size[2]}   left-censored: {size[3]}   right-censored: {size[0]}   exact: {size[1]}")
        else:
            out.append(f"  Subjects: {self.n}   events: {self.nevent}   censored: {np.count_nonzero(self.status == 0)}{'' if self.entry is None else '   delayed entry: yes'}")
        parts = [*(["case weights"] if self.weights is not None else []), *(["offset"] if self.offset is not None else []),
                 *([f"{nS + 1} strata ({', '.join(self.strata_vars)})"] if nS else []), *anc_text(self)]
        if parts:
            out.append(f"  Model includes: {'; '.join(parts)}")
        if self.robust:
            out.append("  Standard errors: robust sandwich (Lin & Wei 1989)" if self.cluster is None else
                       f"  Standard errors: robust, clustered on {len(set(self.cluster.tolist()))} clusters (Lin & Wei 1989)")
        beta = e["role"] == "beta"
        if beta.any():
            short, words = ("TR", "time ratio (TR)") if self.aft else ("HR", "hazard ratio (HR)")
            out += ["", f"Effect of covariates: {words}", *effect_lines(Table({k: e[k][beta] for k in e.names}), short, level, self.xlevels), "",
                    *reading_lines(e, self.xlevels, self.scale, self.event_label, level)]
        out += extra_lines(e, level)
        if detail:
            out += ["", "Baseline distribution (natural scale)", *natural_baseline(self, level)]
        out += ["", *fit_lines(self)]
        if self.interval is None and self.entry is None and beta.any():
            try:
                out += concordance_line(_ew.ew(_ew.COMPLEMENT, self._predict(self._design(), _core.quantile(self.time, [0.5]), "survival")[:, 0]), self.time, self.status)
            except SurvXError:
                pass
        if detail:
            out += ["", "TR > 1: the event happens later (times are stretched); TR < 1: earlier." if self.aft else
                    "HR > 1: the event occurs at a higher rate at every time; HR < 1: at a lower rate.",
                    "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
                    "Compare distributions with fit1.AIC() and fit2.AIC(), and check the fit with fit.plot()."]
        return [*out, *status_lines(self.converged, self.flags), "", *_render.method_lines(self._method_keys())]

    @public(type=TYPES)
    def predict(self, newdata=None, times=None, type="survival", p=HALF, se=False, level=0.95, average=False, cause=None):
        """Survival, hazard, cumulative hazard, quantiles and means of the survival time.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of strata(), offset() and anc; None: the rows of the fit.
        times : array-like or None
            Times of "survival", "hazard" and "cumhaz"; for "rmst" the end of the period.
        type : {"survival", "hazard", "cumhaz", "quantile", "rmst", "mean"}
            "quantile": the time by which a share p has had the event; "rmst": the mean time up to a limit; "mean": the mean survival time, infinite
            where a part never has the event.
        p : float or array-like
            Probabilities of "quantile"; 0.5 is the median.
        se : bool
            Also standard errors (delta method) and pointwise limits: on the log(-log) scale for survival, on the log scale for the others.
        level : float
            Level of the limits.
        average : bool
            The mean over the rows of newdata in place of one row per row.

        Returns
        -------
        NamedMatrix, or with se a dict of est, se, lower and upper
            One row per row of newdata and one column per time or probability.
        """
        single_cause(cause)
        if times is not None and type in ("quantile", "mean"):
            raise InvalidInputError(f'times is not used with type = "{type}", which does not depend on time{" (the probability is p)" if type == "quantile" else ""}')
        if p is not HALF and type != "quantile":
            raise InvalidInputError('p is used only with type = "quantile"')
        at = p if type == "quantile" else 0.0 if type == "mean" else times
        if at is None or not np.size(at):
            raise InvalidInputError('times must be given (p for type = "quantile")')
        at = np.ascontiguousarray(np.atleast_1d(at), dtype=np.float64)
        if type == "quantile" and not ((at > 0) & (at < 1)).all():
            raise InvalidInputError("p must be between 0 and 1")
        columns = ["mean"] if type == "mean" else [f"{'p' if type == 'quantile' else 't'}={fmt.as_character_num(v)}" for v in at]
        out = self._predict(self._design(newdata), at, type, se, level, average)
        return RList({k: NamedMatrix(v, None, columns) for k, v in zip(("est", "se", "lower", "upper"), out)}) if se else NamedMatrix(out, None, columns)

    @public(type=RESIDUALS)
    def residuals(self, type="martingale", cause=None):
        """Residuals, one value per row: "martingale" (events minus cumulative hazard), "deviance" (made symmetric around 0) or "coxsnell" (the
        cumulative hazard at the own time, with entry minus that at entry)."""
        single_cause(cause)
        if self.interval is not None:
            raise InvalidInputError("residuals() is not available for interval-censored data (Interval()); compare the fit with the Turnbull estimate: fit.plot()")
        D, out = self._design(), np.empty(self.n)
        nv, vuse = D.uses()
        check(lib.sc_par_residuals2(*self._baseline.args(), D.X.shape[1], nv, vuse, self.coefficients.values, self.n, D.X, D.offset, D.V, self.time, self.entry,
                                    self.status, ("coxsnell", "martingale", "deviance").index(type), out), "residuals")
        return out

    def _reference(self):
        """The non-parametric survival curve of all subjects: times, values, whether it is a step function, and its name."""
        if self.interval is not None:
            from .turnbull import NPMLE
            t, s = NPMLE(self.interval["left"], self.interval["right"], 100000, 1e-10).steps()
            return t, s, False, "Turnbull NPMLE (all subjects)"
        from .hazard import event_counts
        et, d, Y = event_counts(self.time, self.status, 1, self.entry)
        s = np.empty(len(et))
        check(lib.sc_np_curve_inc(len(et), d, Y, 2, s), "survival curve")
        return np.r_[0.0, et], np.r_[1.0, s], True, "non-parametric (all subjects)"

    @figure(omit=("interval", "shade"))
    def plot(self, d, newdata=None, times=None, conf_int=True, level=0.95, percent=False, grid=False, labels=None):
        """Fitted survival curves with the non-parametric curve of all subjects.

        Without newdata the curve is that of typical covariate values (in every stratum). The non-parametric curve is an average over the covariates,
        so it need not agree with the curve of one profile; without covariates the two estimate the same quantity.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, one curve per row. None: means of numeric covariates and most frequent levels, offset and shape covariates at their mean.
        times : array-like or None
            Times at which the curves are computed; None: 201 times from 0 to the last observed time.
        conf_int : bool
            Pointwise confidence intervals as shaded bands.
        level : float
            Level of the intervals.
        percent, grid : bool
            Probabilities as percentages; light horizontal lines.
        labels : list of str or None
            Names of the fitted curves in the legend.
        reference : bool
            The non-parametric curve: Kaplan-Meier (with delayed entry if there is any), or Turnbull for interval-censored times.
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
        end = _core.reduce(_core.MAX, self.time)
        at = _core.seq(0, end, 201) if times is None else np.unique(np.asarray(times, dtype=np.float64))
        D, names = self._profile() if newdata is None else (self._design(newdata), None)
        complete_rows(len(D.X), D.X, D.offset, D.V)
        names = group_names(labels, newdata_labels(self, newdata, len(D.X)) if names is None else names)
        est, _, lower, upper = self._predict(D, at, "survival", True, level)
        d.o["interval"] = conf_int
        d.texts(xlab="Time", ylab="Survival probability", subtitle=f"Fitted {LABELS[self.dist]} model ({self.scale})" + (f", {percent_text(level)} pointwise intervals" if conf_int else ""))
        d.series(names)
        ax, = d.panels()
        axes_of_time(d, ax, _core.reduce(_core.MAX, at), 1.02, percent, grid)
        t = value = np.empty(0)
        if d.on("reference"):
            t, value, step, name = self._reference()
            keep = t <= at[-1]
            t, value = t[keep], value[keep]
            if step and len(t) and t[-1] < min(at[-1], end):                # the step curve goes on to the last observed time
                t, value = np.r_[t, min(at[-1], end)], np.r_[value, value[-1]]
            d.entries[name], = ax.plot(t, value, color="#737373", linewidth=1.2, linestyle=(0, (4, 2)), drawstyle="steps-post" if step else "default", zorder=1.8)
        for i in range(len(names)):
            d.band(ax, i, at, lower[i], upper[i])
            d.line(ax, i, at, est[i])
        nan = np.full(len(t), np.nan)
        return Table({"curve": np.concatenate([np.repeat(np.array(names, dtype=object), len(at)), np.full(len(t), "non-parametric", dtype=object)]),
                      "time": np.r_[np.tile(at, len(names)), t], "surv": np.r_[est.reshape(-1), value], "lower": np.r_[lower.reshape(-1), nan],
                      "upper": np.r_[upper.reshape(-1), nan]})


# ---------------------------------------------------------------------------------------------- the function
def par_object(common, f, r, m, base, loglik_null, time, status, interval=None, event_label="the event"):
    names = m.names
    return ParSurvFit(**common, coefficients=NamedVector(r.theta, names), vcov=NamedMatrix(r.var, names), vcov_model=NamedMatrix(r.var_model, names), loglik=float(r.loglik),
                      n=len(time), nevent=int(r.nevent), iterations=int(r.iterations), converged=bool(r.converged), flags=int(r.flags), time=time, status=status,
                      dist=base.dist, scale=base.scale, dist_code=base.code, aft=base.aft, entry=f.entry, loglik_null=float(loglik_null), event_label=event_label,
                      knots=base.knots, interval=interval, weights=m.weights, cluster=m.cluster, robust=m.robust, anc=m.anc)


def _tried(fn):
    """The result of a fit, or None where it stops."""
    try:
        return fn()
    except SurvXError:
        return None


def _interval_fit(f, make, init, max_iter, tol):
    """Interval-censored times. The model without covariates is fitted first, from the start of the core on the midpoints of the intervals, and starts the
    full model; a fit that does not converge from there is repeated from the fit to the midpoints. The estimates are those of the interval-censored
    likelihood either way."""
    L, R = f.time, f.time2
    kind = np.where(~np.isfinite(R), 0, np.where(L == R, 1, np.where(L == 0, 3, 2))).astype(np.int32)
    if not (kind > 0).any():
        raise InvalidInputError("no events: every subject is right-censored")
    mid, event, p = np.ascontiguousarray(_ew.ew(_ew.IC_MID, L, R)), (kind > 0).astype(np.int32), f.X.shape[1]
    base, m = make(mid, event)

    def fit(D, start, robust=False):
        return ParFit(base, m, D, L, kind, None, R, start, max_iter, tol, robust)

    def start_of(D):                                                                  # a start only: a looser tolerance saves the last steps
        s = _tried(lambda: ParFit(base, m, D, mid, event, None, None, None, max_iter, max(tol, 1e-6)))
        if s is None or not np.isfinite(s.theta).all():
            raise InvalidInputError("no starting values: the model could not be fitted to the midpoints of the intervals; give init")
        return s.theta

    good = lambda r: r is not None and r.converged
    r0 = None
    if p:
        r0 = _tried(lambda: fit(m.without, None))
        if not good(r0):
            r0 = _tried(lambda: fit(m.without, start_of(m.without))) or r0
    if init is not None:
        r = fit(m.design, init, m.robust)
    else:
        r = _tried(lambda: fit(m.design, None, m.robust)) if not p else _tried(
            lambda: fit(m.design, np.r_[r0.theta[:1], np.zeros(p), r0.theta[1:]], m.robust)) if good(r0) else None
        if not good(r):
            r = fit(m.design, start_of(m.design), m.robust)
    null = r.loglik if not p else math.nan if r0 is None else r0.loglik
    return r, null, base, m, np.where(np.isfinite(R), R, L), event, {"left": L, "right": R, "type": kind}


@public()
def parsurv(formula, data, baseline="weibull", scale=None, df=3, knots=None, cuts=None, anc=None, weights=None, robust=False, init=None, max_iter=200, tol=1e-10):
    """Parametric survival regression.

    A fully parametric model for the time to one event: exponential, Weibull, Gompertz, log-normal, log-logistic, generalized gamma, piecewise
    exponential, or a flexible spline (Royston-Parmar), for right-censored times with or without delayed entry and for interval-censored times.
    Covariates act on the hazard (scale "PH") or on the time (scale "AFT"), and with anc on the shape of the distribution. Weights, robust variance,
    strata, an offset and a shared gamma frailty are supported.

    Use it when the shape of the hazard matters, smooth or extrapolated curves are wanted, or the effect of interest is a time ratio. When only the
    effects of covariates matter and no assumption about the baseline is wanted, use :func:`cox`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ x + g"`` with status 0 or 1, ``"Event(time, status, entry) ~ ..."`` for delayed entry, or ``"Interval(left, right) ~ ..."``.
        Special terms on the right: ``strata(g)`` (a baseline for every level), ``cluster(id)`` (robust variance over clusters), ``offset(o)`` (a known term
        of the linear predictor) and ``frailty(id)`` (a shared gamma frailty; the result is then a FrailtyFit).
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    baseline : str
        "weibull" (PH or AFT, monotone hazard), "exponential" (PH or AFT, constant), "gompertz" (PH, rising or falling exponentially), "lognormal" and
        "loglogistic" (AFT, rising then falling), "gengamma" (AFT, contains Weibull, log-normal and gamma), "rp" (PH, spline of the log cumulative hazard,
        any smooth shape) or "pwexp" (PH, constant between cut points).
    scale : {"PH", "AFT"} or None
        None: "PH" where the distribution has it, else "AFT".
    df : int
        Spline: degrees of freedom, the number of internal knots plus one (at most 10000); 1 is the Weibull model. 2 to 5 are usually enough.
    knots : array-like or None
        Spline: internal knots on the time scale in place of df, inside the range of the event times.
    cuts : array-like or None
        Piecewise exponential: cut points of the time axis; None: the quartiles of the event times.
    anc : dict or None
        Covariates of the shape parameters, for example ``{"shape": "~ treat"}``. The names are "shape" (Weibull PH, Gompertz), "scale" (sigma of the AFT
        models), "Q" (generalized gamma), "gamma1", "gamma2", ... (spline) and "interval2", "interval3", ... (piecewise exponential).
    weights : array-like or None
        Non-negative case weights, one per row of data. With weights that are not frequencies also set ``robust=True``.
    robust : bool
        The robust (sandwich) variance of Lin and Wei (1989). It is used without asking when the formula has cluster().
    init : array-like or None
        Starting values for difficult fits: intercept, covariates, strata, shape parameters, covariates of the shape parameters (with frailty() also the
        log of the frailty variance).
    max_iter : int
        Largest number of Newton-Raphson iterations.
    tol : float
        Iteration stops when the relative change of the log-likelihood is below tol.

    Returns
    -------
    ParSurvFit
        With ``summary()``, ``coef()``, ``vcov()``, ``confint()``, ``logLik()``, ``AIC()``, ``BIC()``, ``predict(newdata, times, type)``, ``residuals(type)``,
        ``plot(newdata)``, ``anova(larger)``, ``update("~ . - x")`` and ``to_frame()``. With frailty(): a FrailtyFit.

    Notes
    -----
    With eta = b0 + x b, PH models have the cumulative hazard exp(eta) H0(t), where H0(t) is t (exponential), t^k (Weibull, coefficient log(shape) = log k)
    or (exp(a t) - 1) / a (Gompertz, coefficient shape = a; a < 0 leaves a part that never has the event); exp(b) is a hazard ratio. AFT models are
    log T = eta + sigma W (coefficient log(scale) = log sigma), and exp(b) is a time ratio: above 1 the event comes later. The spline model is that of
    Royston and Parmar (2002), the generalized gamma has the parameters of Prentice (1974). The likelihood is maximised by Newton-Raphson; standard errors
    come from the observed information. With delayed entry every row is conditional on survival to its entry. With strata() the levels after the first have
    their own terms in the linear predictor and in every shape parameter. Beyond the follow-up a curve rests on the distribution alone. Collinear
    covariates stop the fit with their names. Sources: ``sx_references("parsurv")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> treat = r.integers(0, 2, 300)
    >>> event, censored = 4 * np.exp(0.4 * treat) * r.weibull(1.5, 300), r.uniform(0, 8, 300)
    >>> data = {"time": np.minimum(event, censored), "status": (event <= censored).astype(int), "treat": treat}
    >>> fit = survx.parsurv("Event(time, status) ~ treat", data, scale="AFT")
    >>> fit.coef().names
    ['(Intercept)', 'treat', 'log(scale)']
    >>> fit.predict({"treat": [0, 1]}, type="quantile", p=0.5).shape          # median time without and with treatment
    (2, 1)
    """
    given = {"baseline": baseline, "scale": scale, "df": df, "knots": knots, "cuts": cuts, "anc": anc, "weights": weights, "robust": robust, "init": init,
             "max_iter": max_iter, "tol": tol}
    dist = distribution(baseline)
    scale = effect_scale(dist, scale)
    max_iter, robust, tol = int(max_iter), bool(robust), float(tol)
    f = sx_frame(formula, data, entry_ok=True, what="parsurv()", interval_ok=True, frailty_ok=True, specials_ok=True, offset_ok=True)
    defaults = {"baseline": "weibull", "scale": None, "df": 3, "knots": None, "cuts": None, "anc": None, "weights": None, "robust": False, "init": None,
                "max_iter": 200, "tol": 1e-10}
    record = Record("parsurv", {"formula": formula, **given, "scale": scale, "anc": written_anc(anc)}, removed=len(f.mf.omitted))
    common = dict(settings=record, _record=record, model_call=_call_text("parsurv", formula, given, defaults), _data=data, _call=(parsurv, formula, given),
                  _frame=light_frame(f), terms=f.terms, xlevels=f.xlevels, contrasts=f.contrasts, X=f.X, offset=f.offset, offset_terms=f.offset_terms,
                  strata=f.strata, strata_levels=f.strata_levels, strata_vars=f.strata_vars)

    def make(time, status):
        base = Baseline(dist, scale, baseline_knots(dist, time, status, df, knots, cuts))
        return base, Modifiers(f, data, anc, weights, robust, base)

    if f.frailty is not None:
        from .frailty import par_frailty
        if robust:
            raise InvalidInputError("frailty() cannot be combined with robust = TRUE in parsurv(): the frailty is itself the model of the dependence within clusters; "
                                    "use frailty() alone or cluster() with the robust variance")
        return par_frailty(f, make, common, init, max_iter, tol)
    if f.time2 is not None:
        if (f.status > 1).any():
            raise InvalidInputError("parsurv() is for one event; for interval-censored competing risks use directcif()")
        r, null, base, m, time, status, interval = _interval_fit(f, make, init, max_iter, tol)
        return par_object(common, f, r, m, base, null, time, status, interval)
    if (f.status > 1).any():
        raise InvalidInputError(f'parsurv() is for one event (status 0/1); for competing risks use csc(..., baseline = "{dist}")')
    if (f.time <= 0).any():
        raise InvalidInputError("times must be positive for parametric models")
    base, m = make(f.time, f.status)
    r = ParFit(base, m, m.design, f.time, f.status, f.entry, None, init, max_iter, tol, m.robust)
    null = r if not f.X.shape[1] else _tried(lambda: ParFit(base, m, m.without, f.time, f.status, f.entry, None, None, max_iter, tol))
    return par_object(common, f, r, m, base, math.nan if null is None else null.loglik, f.time, f.status)
