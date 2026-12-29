"""adjusted_risk(): absolute risks under each value of a treatment and their contrasts (r/R/adjusted_risk.R, r/R/zzc-aiptw.R): standardisation of an outcome
model, inverse probability of treatment weighting and the augmented estimator. The models, weights, estimates and intervals are computed by the core."""
import datetime
import warnings

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import UnsetInt, _numbers, public
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check, warn
from ._formula import _absent, _all_vars, _one_sided, formula_text, model_frame, model_matrix, refuse_offset, sx_new_x, terms_formula
from ._html import STYLE, escape, html_table, image
from ._lib import lib
from ._models import codes_of
from ._plot._figure import MARKERS, _Ruler, figure
from ._references import BIB
from ._result import Result
from ._reval import Env
from ._rlang import FormulaError, Sym, deparse, parse_expression, parse_formula
from ._rng import resolve_seed
from ._rvalues import Factor, as_column, as_factor, column_names, droplevels, level_text, row_na, take
from ._settings import Record
from .binjoint import CODES, BinRegJointFit, design
from .binreg import BinRegFit
from .coherent import SurvXCoherentCIF
from .cox import CoxFit, cox
from .csc import CSCFit, ParCSCFit
from .cure import CureFit
from .directcif import DirectCIFFit
from .finegray import FineGrayFit, rows_by
from .frailty import FrailtyFit
from .rforest import EVENTS, SurvXForest
from .landmark import LandmarkFit
from .methods import class_name, upper_quantile
from .parametric import ParSurvFit
from .pseudo import PseudoGLMFit
from .references import _order
from .results import RList, Table
from .roc import SurvXROC
from .rocreg import SurvXROCReg
from .rocx import SurvXMultiROC
from .time_effects import TimeEffects, time_effects

METHODS = ("gformula", "ipw", "both", "aiptw", "all")
ESTIMATORS = ("gformula", "ipw", "aiptw")
FRAMES = ("risk", "contrast", "curve", "balance", "weights")
ESTIMANDS = ("ATE", "ATT", "ATC", "overlap", "matching")
FIGURES = ("risk", "propensity", "balance")
NO_MODEL = 'use method = "ipw", "both", "aiptw" or "all"'
NAMES = {"gformula": "standardisation (g-formula)", "ipw": "inverse probability of treatment weighting",
         "aiptw": "augmented inverse probability of treatment weighting (AIPTW)"}
WEIGHTS = {"ATE": "inverse probability weights", "ATT": "ATT weights", "ATC": "ATC weights", "overlap": "overlap weights", "matching": "matching weights"}
SHORT = {"gformula": "g-formula", "ipw": "IPW", "aiptw": "AIPTW"}
SHORT_BALANCED = {"gformula": "g-formula", "ipw": "Weighting", "aiptw": "Augmented weighting"}
MAX_CELLS = 1.5e8                            # values that the nuisance functions of AIPTW may hold (R: option survx.aiptw_max_cells)
THREADS = UnsetInt(2)                        # the default of threads: tells whether the user gave a number
CAPPED = "cumulative incidence: for "        # the beginning of the warning of the predictions of csc()
SEPARATED = 1e-3                             # every subject has more than 1 - SEPARATED as the probability of the own treatment: no finite estimate exists


# ---------------------------------------------------------------------------------------------- the data
class _Columns:
    """The columns of the data as model-frame values, each converted once."""

    def __init__(self, data):
        self.data, self.names, self.done = data, [str(k) for k in column_names(data)], {}

    def keys(self):
        return self.names

    def __getitem__(self, name):
        if name not in self.done:
            self.done[name] = as_column(name, self.data[name])
        return self.done[name]


class _Sample:
    """Some rows of the data (rows None: all), some columns replaced by others."""

    def __init__(self, columns, rows=None, own=None):
        self.columns, self.rows, self.own = columns, rows, dict(own or {})

    def keys(self):
        return [*self.columns.keys(), *(k for k in self.own if k not in self.columns.keys())]

    def __getitem__(self, name):
        if name not in self.own:
            v = self.columns[name]
            self.own[name] = v if self.rows is None else take(v, self.rows)
        return self.own[name]

    def with_(self, **own):
        return _Sample(self, None, own)


def _set_arm(d, treatment, level, n):
    """The data with the treatment set to one value for every subject."""
    v = d[treatment]
    if isinstance(v, Factor):
        new = Factor(np.full(n, v.levels.index(level), dtype=np.int32), v.levels, v.ordered, v.logical)
    else:
        text = as_factor(v)
        new = take(v, np.full(n, np.flatnonzero(text.codes == text.levels.index(level))[0]))
    return d.with_(**{treatment: new})


# ---------------------------------------------------------------------------------------------- the target population
class _Target:
    """The population that the estimates refer to: the code of the core (balancing.hpp) and, for the effect in one treatment group, its position and name."""

    def __init__(self, estimand, focal, levels, treatment, trim):
        if focal is not None:
            if estimand != "ATT":
                raise InvalidInputError(f'focal names the treated group of estimand = "ATT"; it has no meaning with estimand = "{estimand}"')
            if np.ndim(focal) != 0 or isinstance(focal, (dict, set)) or level_text(focal) not in levels:
                raise InvalidInputError(f"focal must be one of: {', '.join(levels)}")
        elif estimand == "ATT" and len(levels) > 2:
            raise InvalidInputError(f"estimand = \"ATT\" with more than two values of '{treatment}' needs focal, the value whose subjects are the target population; one of: "
                                    + ", ".join(levels))
        if trim > 0 and estimand in ("overlap", "matching"):
            raise InvalidInputError(f'trim must be 0 with estimand = "{estimand}": these weights are between 0 and 1 and have no extreme values to truncate')
        self.code = {"ATE": 0, "ATT": 1, "ATC": 1, "overlap": 2, "matching": 3}[estimand]
        self.name = (levels[1] if focal is None else level_text(focal)) if estimand == "ATT" else levels[0] if estimand == "ATC" else None
        self.focal = 0 if self.name is None else levels.index(self.name)


def _name(m, estimand):
    """The name of a method; with another target population than all subjects it names the weights."""
    if estimand == "ATE" or m == "gformula":
        return NAMES[m]
    return f"{'propensity score weighting' if m == 'ipw' else 'augmented propensity score weighting'} ({estimand} weights)"


def _population(x):
    return {"ATE": "all subjects (average treatment effect, ATE)", "ATT": f"the subjects with {x.treatment} = {x.focal} (effect in the treated, ATT)",
            "ATC": f"the subjects with {x.treatment} = {x.focal} (effect in the controls, ATC)",
            "overlap": "the subjects who could have received any of the treatments (overlap weights, ATO)",
            "matching": "the subjects whom matching on the propensity score would keep (matching weights, ATM)"}[x.estimand]


# ---------------------------------------------------------------------------------------------- what the model is and how it predicts
class _Info:
    """The outcome model: ``kind`` ("single" or "competing"), the cause, its data, and the predicted risks of the cause."""

    def __init__(self, fit, cause, threads):
        base = self.base = fit.fit if isinstance(fit, TimeEffects) else fit
        if getattr(base, "_landmark", None) or isinstance(base, LandmarkFit):
            raise InvalidInputError("adjusted_risk() does not take a landmark() result: it standardises the risk from the start of follow-up, and a landmark model predicts in "
                                    "the window after a landmark; predict(fit, newdata, landmark = ) gives the risks of a supermodel, and a model of the whole follow-up (cox(), "
                                    "csc(), fg()) gives adjusted risks")
        if isinstance(base, PseudoGLMFit):
            raise InvalidInputError("adjusted_risk() does not take a pseudo_glm() fit; cifreg_binom() models the cumulative incidence at the same times, and its fits are standardised here")
        joint, binom = isinstance(base, BinRegJointFit), isinstance(base, (BinRegFit, BinRegJointFit))
        if not binom and not isinstance(base, (CoxFit, FineGrayFit, CSCFit, ParCSCFit, DirectCIFFit, ParSurvFit, CureFit, FrailtyFit, SurvXForest)):
            raise InvalidTypeError("adjusted_risk() takes a model fitted by cox(), fg(), csc(), directcif(), cifreg_binom(), parsurv(), cure() (also with frailty()), rforest() (survival or competing risks) or "
                                   f"time_effects(); this is an object of class {class_name(base)}")
        if isinstance(base, SurvXForest):
            if base.family not in EVENTS:
                raise InvalidInputError("adjusted_risk() needs a forest of an Event() response; for a numeric outcome and a treatment see causal_forest()")
            if base.id is not None:
                raise InvalidInputError("adjusted_risk() does not support a forest with time-varying covariates (id)")
        if base.terms.var_names[0].startswith("Interval("):
            raise InvalidInputError("adjusted_risk() is not available for interval-censored data (Interval())")
        self.fit, self.te, self.threads = fit, isinstance(fit, TimeEffects), int(threads)
        self.frailty = isinstance(base, FrailtyFit)
        own = base.fg_cause if self.frailty else base.cause if isinstance(base, (FineGrayFit, BinRegFit)) else None
        single = isinstance(base, (CoxFit, ParSurvFit, CureFit)) or self.frailty and own is None or isinstance(base, SurvXForest) and base.family == "survival"
        if isinstance(base, CoxFit) and base.tt is not None:
            raise InvalidInputError("models with tt() terms are not supported; use time_effects() and give its result instead")
        self.kind, self.cause = "single" if single else "competing", 1 if single else int(cause if own is None else own)
        if joint and self.cause not in range(1, base.K + 1):
            raise InvalidInputError(f"cause must be the number of one cause, between 1 and {base.K}")
        self.at = base.times if joint else np.array([base.horizon], dtype=np.float64) if binom else None          # a model of chosen times
        nodes = [*base.terms.variables, *map(parse_expression, getattr(base, "strata_vars", None) or ())]
        if self.frailty:
            nodes.append(parse_expression(base.cluster_var))
        inner = base.base if self.frailty and base.base is not None else base
        if isinstance(inner, ParSurvFit) and inner.anc is not None:         # covariates of the shape parameters
            nodes += [n for v in inner.anc.formulas.values() for n in [_one_sided(v, "anc") if isinstance(v, str) else v]]
        if isinstance(base, CureFit):                                       # covariates of the cured fraction
            nodes += base.cure_terms.variables
        own = [base.exposure, *(base.modifiers or ())] if joint else []
        self.vars = list(dict.fromkeys([*(v for n in nodes for v in _all_vars(n)), *own]))
        self.cluster = None if self.clusters() is None else np.ascontiguousarray(codes_of(self.clusters())[0], dtype=np.int32)
        self.time, self.status, self.entry, self.weights = base.time, base.status, getattr(base, "entry", None), getattr(base, "weights", None)

    def survival(self, d, times):
        """All-cause survival of a model with one event type; a frailty is integrated out."""
        if self.te:
            p = self.fit.predict(d, times=times)
        elif self.frailty:
            p = self.fit.predict(d, times=times, type="survival", frailty="marginal")
        else:
            p = self.fit.predict(d, times=times, type="survival")
        return np.asarray(p, dtype=np.float64).reshape(-1, len(times))

    def incidence(self, d, times, cause):
        if isinstance(self.base, ParCSCFit):
            p = self.fit.predict(d, times=times, cause=cause, threads=self.threads)
        elif self.frailty:
            p = self.fit.predict(d, times=times, type="cif", frailty="marginal")
        elif isinstance(self.base, BinRegFit):
            p = self.fit.predict(d)
        else:
            p = self.fit.predict(d, times=times, cause=cause)
        return np.asarray(p, dtype=np.float64).reshape(-1, len(times))

    def clusters(self):
        """The clusters of cluster() or frailty() of the outcome model, or None."""
        v = self.base.cluster_index if self.frailty else getattr(self.base, "cluster", None)
        return None if v is None else np.asarray(v)

    def risk(self, d, times):
        """The risk of the event (cumulative incidence of the cause) by the times, one row per row of d."""
        return _ew.ew(_ew.COMPLEMENT, self.survival(d, times)) if self.kind == "single" else self.incidence(d, times, self.cause)


def _ps_formula(given, info, treatment):
    """The model of the treatment: given, or the treatment on the other terms of the outcome model."""
    if given is not None:
        f = parse_formula(given)
        if len(f.args) != 2:
            raise FormulaError("ps_formula must be a two-sided formula: treatment ~ covariates")
        if _all_vars(f.args[0]) != [treatment]:
            raise FormulaError("the left-hand side of ps_formula must be the treatment")
        if treatment in _all_vars(f.args[1]):
            raise FormulaError("ps_formula: the treatment cannot be a covariate of its own model")
        refuse_offset(terms_formula(f, specials=("strata",)))
        return given
    base = info.base
    labels = [*base.terms.term_labels, *(base.cure_terms.term_labels if isinstance(base, CureFit) else ()), *(getattr(base, "strata_vars", None) or ())]
    labels = [v for v in dict.fromkeys(labels) if treatment not in _all_vars(parse_expression(v))]
    return f"{deparse(Sym(treatment))} ~ {' + '.join(labels) or '1'}"


def _complete(node, d, what):
    """The variables of a nuisance model must be columns of the data and known for every subject of the outcome model."""
    env = Env(d, train=False)
    lost = _absent([deparse(node)], env)
    if lost:
        raise InvalidInputError(f"{what}: not a column of data: {', '.join(lost)}")
    bad = [v for v in dict.fromkeys(_all_vars(node)) if np.asarray(row_na(d[v])).any()]
    if bad:
        raise InvalidInputError(f"{what}: missing values in {', '.join(bad)} for subjects of the outcome model; fit the outcome model to the rows without missing values and give the "
                                "same rows in data")


# ---------------------------------------------------------------------------------------------- estimation on one data set
def _weighted_means(M, w):
    """Means of the columns of the risks, weighted by the case weights."""
    ok = ~np.isnan(M).any(axis=1)
    if w is None:
        if ok.all():
            return _core.col_means(M)
        return np.array([_core.reduce(_core.MEAN, c, na_rm=True) for c in M.T])          # as colMeans(na.rm = TRUE)
    M, w = M[ok], w[ok]
    return _core.col_means(_ew.ew(_ew.MUL, M, np.repeat(_ew.ew(_ew.DIV, w, _core.reduce(_core.MEAN, w)).reshape(-1, 1), M.shape[1], axis=1)))


def _treatment_model(d, arm, levels, psf, trim, w, target):
    """The (multinomial) logistic model of the treatment, the weights for the target population, and their diagnostics (core: adjust.hpp)."""
    node = parse_formula(psf)
    _complete(node.args[1], d, "ps_formula")
    mf = model_frame(terms_formula(node, specials=("strata",), data_names=list(d.keys())), d, specials=True, na_action="pass")
    X, names, _, _ = model_matrix(mf.terms, mf)
    n, K, X = len(arm), len(levels), np.ascontiguousarray(X, dtype=np.float64)
    P, weight, h, it = np.empty(n * K), np.empty(n), np.empty(n), np.zeros(1, dtype=np.int32)
    check(lib.sc_mlogit(n, X.shape[1], X, arm, K, P, it, w), "treatment model")
    if (P.reshape(n, K)[np.arange(n), arm] > 1 - SEPARATED).all():
        warn(f"treatment model: the covariates of {psf} separate the treatment values completely: no subject could have received another value (positivity does not hold), and the "
             "weights cannot adjust for them; leave the covariate that determines the treatment out")
    check(lib.sc_balancing_weights(n, K, P, arm, target.code, target.focal, float(trim), weight, h, w), "treatment weights")
    keep = [j for j, v in enumerate(names) if v != "(Intercept)"]
    q, Xc = len(keep), np.ascontiguousarray(X[:, keep])
    before, after = np.empty(max(1, (K - 1) * q)), np.empty(max(1, (K - 1) * q))
    size, ess, largest, low, high = (np.empty(K) for _ in range(5))
    check(lib.sc_balance(n, q, Xc, arm, K, weight, P, before, after, size, ess, largest, low, high, w), "balance")
    smd = None if not q else Table({"covariate": np.array([names[j] for j in keep] * (K - 1), dtype=object), "level": np.repeat(np.array(levels[1:], dtype=object), q),
                                    "before": before, "after": after})
    text = np.array(levels, dtype=object)
    return _Weights(weight, h, P, X), RList(ps_range=Table({"level": text, "min": low, "max": high}),
                         weights=Table({"level": text, "n": size.astype(np.int64), "ess": ess, "max_weight": largest}), smd=smd, trim=float(trim), weight=weight,
                         propensity=P.reshape(n, K))


class _Weights:
    """The treatment model of one data set: weights, tilting function, probabilities (n x K, by rows) and design matrix."""

    def __init__(self, w, h, P, X):
        self.w, self.h, self.P, self.X = w, h, P, X


def _balanced_cif(info, ps, arm, K, tt, target):
    """The weighted Aalen-Johansen estimates of all treatment values with the standard errors of their influence functions (core: balancing.hpp)."""
    nt = len(tt)
    psi, se = np.empty(K * nt), np.empty(K * nt)
    diff_se, lratio_se = np.empty((K - 1) * nt), np.empty((K - 1) * nt)
    check(lib.sc_balanced_cif(len(arm), ps.X.shape[1], K, ps.X, ps.P, arm, info.time, info.status, None if info.entry is None else np.ascontiguousarray(info.entry, float), info.cause, target.code, target.focal, ps.w, info.weights,
                              info.cluster, nt, tt, psi, se, diff_se, lratio_se), "weighted cumulative incidence")
    return psi.reshape(K, nt), RList(se=se.reshape(K, nt), diff_se=diff_se.reshape(K - 1, nt), lratio_se=lratio_se.reshape(K - 1, nt))


def _weighted_cif(time, status, entry, w, cause, tt):
    """The weighted Aalen-Johansen estimate (one event type: 1 - Kaplan-Meier) of the cause at the times tt."""
    out = np.empty(len(tt))
    check(lib.sc_weighted_cif(len(time), time, status, entry, w, cause, len(tt), tt, out), "weighted cumulative incidence")
    return out


def _standard(info, d, treatment, levels, tt, h):
    """Standardised risks of a cifreg_binom() fit at its times with the standard errors of the influence function (core: standardise.hpp); h: the weight of every subject in the
    target population (None: 1)."""
    b, K, n = info.base, len(levels), len(info.time)
    D = np.ascontiguousarray(b.residuals().values, dtype=np.float64)
    h = None if h is None else np.ascontiguousarray(h, dtype=np.float64)
    arms = [_set_arm(d, treatment, v, n) for v in levels]
    joint = isinstance(b, BinRegJointFit)
    nt = len(b.times) * b.K if joint else 1
    out = np.empty(K * nt), np.empty(K * nt), np.empty((K - 1) * nt), np.empty((K - 1) * nt)
    if joint:
        lv, E, Z = (np.ascontiguousarray(np.concatenate(v)) for v in zip(*(b._rows(a) for a in arms)))
        rc = lib.sc_binjoint_standard(n, b.K, len(b.exposure_levels), len(b.times), int(b.constant), np.array([CODES[m] for m in b.effect], dtype=np.int32), K, lv, E.shape[1], E,
                                      Z.shape[1], Z, h, b.coefficients.values, len(D), D, info.cluster, *out)
        at = np.searchsorted(b.times, tt)
        pick = lambda v: v.reshape(-1, len(b.times), b.K)[:, at, info.cause - 1]
    else:
        X = np.ascontiguousarray(np.concatenate([design(sx_new_x(b._frame, a)[0]) for a in arms]))
        rc = lib.sc_binreg_standard(n, X.shape[1], K, ("logit", "cloglog", "log").index(b.link), X, b.offset, h, b.coefficients.values, len(D), D, info.cluster, *out)
        pick = lambda v: v.reshape(-1, 1)
    check(rc, "standardised risks")
    psi, se, diff, ratio = map(pick, out)
    return psi, RList(se=se, diff_se=diff, lratio_se=ratio)


def _estimate(info, d, arm, levels, treatment, tt, method, psf, trim, censoring, augment, target, analytic=False):
    """The estimates of the methods; analytic: with the standard errors of the influence functions (not needed for the samples of the bootstrap)."""
    out = {"analytic": {}}
    n = len(arm)
    if psf is not None:
        ps, out["ps"] = _treatment_model(d, arm, levels, psf, trim, info.weights, target)
    if method in ("gformula", "both", "all"):
        w = None if target.code == 0 else (arm == target.focal).astype(float) if target.code == 1 else ps.h        # the subjects of the target population
        w = info.weights if w is None else w if info.weights is None else _ew.ew(_ew.MUL, w, info.weights)
        if analytic and info.at is not None and target.code < 2:          # overlap and matching: the weights are estimated, only the bootstrap covers it
            out["gformula"], out["analytic"]["gformula"] = _standard(info, d, treatment, levels, tt, w)
        else:
            out["gformula"] = np.array([_weighted_means(info.risk(_set_arm(d, treatment, v, n), tt), w) for v in levels])
    if method != "gformula":
        if method in ("ipw", "both", "all") and analytic:
            out["ipw"], out["analytic"]["ipw"] = _balanced_cif(info, ps, arm, len(levels), tt, target)
        elif method in ("ipw", "both", "all"):
            ww = ps.w if info.weights is None else _ew.ew(_ew.MUL, ps.w, info.weights)      # case weight times treatment weight
            own = [np.flatnonzero(arm == k) for k in range(len(levels))]
            out["ipw"] = np.array([_weighted_cif(info.time[i], info.status[i], None if info.entry is None else info.entry[i], ww[i], info.cause, tt) for i in own])
        if method in ("aiptw", "all"):
            out["aiptw"], out["analytic"]["aiptw"] = _aiptw(info, d, arm, levels, treatment, tt, ps, censoring, augment, target, analytic)
    return out


# ---------------------------------------------------------------------------------------------- the augmented estimator (core: aiptw.hpp)
def _aiptw_check(info, augment):
    base = info.base
    if info.frailty:
        raise InvalidInputError('method = "aiptw" does not take an outcome model with frailty(): the augmentation needs the all-cause survival of the subject given the covariates. '
                                'Use method = "gformula" or "ipw".')
    if isinstance(base, (SurvXForest, BinRegFit, BinRegJointFit)):
        raise InvalidInputError('method = "aiptw" takes an outcome model fitted by cox(), csc(), parsurv(), cure(), a parametric competing-risks model, or (with augment = FALSE) fg() or '
                                'directcif(); for this model use method = "gformula" or "ipw"')
    if isinstance(base, (FineGrayFit, DirectCIFFit)) and augment:
        raise InvalidInputError('method = "aiptw" with an outcome model fitted by fg() or directcif(): these models give the cumulative incidence of one cause only, not the all-cause '
                                "survival that the augmentation by the censoring martingale needs. Use csc() (the cause-specific hazards of every cause), or augment = FALSE for the "
                                "estimator without the augmentation (outcome model, treatment weights and censoring weights; consistent when the outcome model is right, or when the "
                                "treatment model and the censoring model are right).")
    if info.entry is not None:
        raise InvalidInputError('method = "aiptw" does not support delayed entry (left truncation): no augmented estimator for left-truncated data is derived in the literature that the '
                                'package cites. Use method = "gformula" (the outcome model carries the entry) or method = "ipw" (the weighted estimate uses the entry of the outcome '
                                "model).")


def _aiptw_grid(info, tt, augment):
    """The times of the nuisance functions: the evaluation times, the censoring times (the only jumps of the censoring survival) and the observed time just below
    each of them, for the left limit of the survival of a step model."""
    ct = info.time[(info.status == 0) & (info.time <= tt[-1])]
    before = np.empty(0)
    if augment and len(ct):
        ut = np.unique(info.time)
        k = np.searchsorted(ut, ct, side="left")
        before = ut[k[k > 0] - 1]
    return np.unique(np.concatenate([[0.0], tt, ct, before]))


def _aiptw_risks(info, d, times, augment):
    """The cumulative incidence of the cause and, for the augmentation, the all-cause survival."""
    if not augment:
        return info.risk(d, times), None
    if info.kind == "single":
        S = info.survival(d, times)
        return _ew.ew(_ew.COMPLEMENT, S), S
    F = [info.incidence(d, times, k) for k in range(1, info.base.K + 1)]
    S = _ew.ew(_ew.COMPLEMENT, F[0])
    for v in F[1:]:
        S = _ew.ew(_ew.SUB, S, v)
    return F[info.cause - 1], S


def _censoring_model(info, d, grid, censoring):
    """The survival of the censoring time of every subject at the grid times, from a Cox model or, without covariates, the Kaplan-Meier estimate, whose hazard
    increments are the second value."""
    n, base, event = len(info.time), info.base, (info.status == 0).astype(np.int32)
    if censoring is None:
        labels = [*base.terms.term_labels, *(getattr(base, "strata_vars", None) or ()), *(base.cure_terms.term_labels if isinstance(base, CureFit) else ())]
    else:
        try:
            node = parse_formula(censoring)
            if len(node.args) != 1:
                raise FormulaError
        except (FormulaError, InvalidTypeError):
            raise FormulaError("censoring must be a one-sided formula such as ~ age + sex (or ~ 1 for the marginal censoring distribution)") from None
        tt = terms_formula(node, data_names=list(d.keys()))
        refuse_offset(tt)
        _complete(node.args[0], d, "censoring")
        labels = tt.term_labels
    if np.count_nonzero(event) < 2:
        raise InvalidInputError('method = "aiptw": fewer than two censored observations; there is nothing to estimate in the censoring model')
    labels = list(dict.fromkeys(labels))
    if labels:
        own = d.with_(**{".sx_ct": info.time, ".sx_cs": event.astype(np.float64)})
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            f = cox(f"Event(.sx_ct, .sx_cs) ~ {' + '.join(labels)}", own, weights=info.weights)
        return np.asarray(f.predict(own, times=grid, type="survival"), dtype=np.float64).reshape(n, len(grid)), None
    rows = lambda v: np.repeat(np.asarray(v).reshape(1, -1), n, axis=0)
    if info.weights is not None:
        G = _ew.ew(_ew.COMPLEMENT, _weighted_cif(info.time, event, None, info.weights, 1, grid))
        return rows(G), rows(_ew.ew(_ew.COMPLEMENT, _ew.ew(_ew.DIV, G, np.concatenate([[1.0], G[:-1]]))))
    t, risk, events, S, se = (np.empty(n) for _ in range(5))
    m = np.zeros(1, dtype=np.int32)
    check(lib.sc_kaplan_meier(n, info.time, event, None, t, risk, events, S, se, m), "Kaplan-Meier estimate of the censoring distribution")
    t, risk, events, S = (v[: int(m[0])] for v in (t, risk, events, S))
    dH, at = np.zeros(len(grid)), np.flatnonzero(np.isin(grid, t))
    k = np.searchsorted(t, grid[at])
    dH[at] = _ew.ew(_ew.DIV, events[k], risk[k])
    return rows(_core.step_at(t, S, grid, 1.0)), rows(dH)


def _memory(cells):
    b = 8 * cells
    return f"{fmt.as_character_num(round(b / 2 ** 30, 1))} GB" if b >= 2 ** 30 else f"{fmt.as_character_num(round(b / 2 ** 20, 1))} MB"


def _aiptw(info, d, arm, levels, treatment, tt, ps, censoring, augment, target, analytic):
    """The AIPTW estimate for every treatment value (rows) and time, and the standard errors from its influence function."""
    _aiptw_check(info, augment)
    n, K, nt, w = len(arm), len(levels), len(tt), info.weights
    grid = _aiptw_grid(info, tt, augment)
    ng = len(grid)
    cells = n * ng * (2 * K + 3 if augment else K + 2)
    if cells > adjusted_risk.MAX_CELLS:
        raise InvalidInputError(f'method = "aiptw" needs about {_memory(cells)} for the nuisance functions ({n} subjects x {ng} times); the limit is {_memory(adjusted_risk.MAX_CELLS)}. Use '
                                "augment = FALSE (needs no survival matrices) or fewer subjects, or raise the limit survx.adjusted_risk.MAX_CELLS (the number of values held, 8 bytes "
                                "each).")
    Fobs = Sobs = None
    if augment:
        Fobs, Sobs = np.empty((n, ng)), np.empty((n, ng))
    Fa, at = np.empty((n, K, nt)), np.searchsorted(grid, tt)
    for k, v in enumerate(levels):
        F, S = _aiptw_risks(info, _set_arm(d, treatment, v, n), grid, augment)
        Fa[:, k, :] = F[:, at]
        if augment:
            own = arm == k
            Fobs[own], Sobs[own] = F[own], S[own]
    G, dH = _censoring_model(info, d, grid, censoring)
    if w is None:
        share = _ew.ew(_ew.DIV, np.array([float(np.count_nonzero(arm == k)) for k in range(K)]), n)
    else:
        share = _ew.ew(_ew.DIV, np.array([_core.reduce(_core.SUM, w[arm == k]) for k in range(K)]), _core.reduce(_core.SUM, w))
    # P(A = A_i | Z_i) from the stabilised weights (truncated ones included); another target population uses its weights themselves
    e = _ew.ew(_ew.DIV, share[arm], ps.w) if target.code == 0 else np.ones(n)
    design = target.code > 0 and analytic                       # the variance with the estimation of the treatment model
    out = [np.empty(K * nt) for _ in range(2)] + [np.empty((K - 1) * nt) for _ in range(4)]
    dummy = np.empty(1)
    check(lib.sc_aiptw_cif(n, K, nt, ng, grid, tt, info.time, info.status, info.cause, arm, e, dummy if Fobs is None else Fobs, dummy if Sobs is None else Sobs,
                           np.ascontiguousarray(G), Fa, None if dH is None else np.ascontiguousarray(dH), int(augment), int(isinstance(info.base, (CoxFit, CSCFit))), w,
                           ps.X.shape[1] if design else 0, ps.X if design else None, ps.P, target.code, target.focal, ps.w, info.cluster if analytic else None, *out),
          "AIPTW estimate")
    psi, se, _, diff_se, _, lratio_se = out
    return psi.reshape(K, nt), RList(se=se.reshape(K, nt), diff_se=diff_se.reshape(K - 1, nt), lratio_se=lratio_se.reshape(K - 1, nt))


# ---------------------------------------------------------------------------------------------- bootstrap
def _refit(fit, d, weights):
    """The call of the model made again on other rows; the case weights are values of the call and go with their rows."""
    if isinstance(fit, TimeEffects):
        return time_effects(_refit(fit.fit, d, weights), **{**fit._given, "bootstrap": 0})
    fn, formula, args = fit._call
    if args.get("weights") is not None:
        args = {**args, "weights": weights}
    return fn(formula, d, **args)


def _bootstrap(info, d, treatment, levels, tt, method, psf, trim, censoring, augment, target, B, seed):
    """The estimates in B samples of the subjects or whole clusters, every model fitted again (Efron and Tibshirani 1993)."""
    base, n = info.base, len(info.time)
    if info.weights is None and (base._call[2].get("weights") is not None):
        raise InvalidInputError("the model does not hold its case weights, so that they cannot follow the rows of a bootstrap sample; use B = 0")
    cluster = info.clusters()
    groups = None if cluster is None else rows_by(*codes_of(cluster))
    renamed = base.cluster_var if info.frailty and base.cluster_var in d.keys() else None        # a cluster drawn twice enters the refit as two
    out = []
    for draw in _core.resample(n if groups is None else len(groups), B, seed):
        rows = draw if groups is None else np.concatenate([groups[g] for g in draw])
        one = _Sample(d, rows)
        if renamed is not None:
            one = one.with_(**{renamed: np.repeat(np.arange(1.0, len(draw) + 1), [len(groups[g]) for g in draw])})
        arm = _arms(one[treatment], levels)
        if len(np.unique(arm)) < len(levels):
            continue
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                again = _Info(_refit(info.fit, one, None if info.weights is None else info.weights[rows]), info.cause, info.threads)
                e = _estimate(again, one, arm, levels, treatment, tt, method, psf, trim, censoring, augment, target)
        except SurvXError:                                                                       # a sample in which a model cannot be fitted
            continue
        out.append({k: e[k] for k in ESTIMATORS if k in e})
    return out


def _arms(v, levels):
    f = as_factor(v)
    pos = {t: i for i, t in enumerate(levels)}
    return np.array([pos.get(t, -1) for t in f.levels], dtype=np.int32)[f.codes]


# ---------------------------------------------------------------------------------------------- tables
def _summary(draws, level, finite_only=False):
    """Standard deviation and percentile limits of the columns of the draws."""
    draws = np.ascontiguousarray(draws)
    sd, lower, upper = (np.empty(draws.shape[1]) for _ in range(3))
    check(lib.sc_boot_summary(len(draws), draws.shape[1], draws.reshape(-1), int(finite_only), level, sd, lower, upper), "bootstrap summary")
    return sd, lower, upper


def _tables(est, boot, B, levels, times, tt, level):
    zq, at = upper_quantile(level), np.searchsorted(tt, times)
    usable = boot is not None and len(boot) >= 10 and 2 * len(boot) >= B

    def wald(v, se, low, high):                                 # the intervals from the influence function, within the range of the quantity
        half = _ew.ew(_ew.MUL, se, zq)
        return _ew.ew(_ew.PMAX, _ew.ew(_ew.SUB, v, half), low), _ew.ew(_ew.PMIN, _ew.ew(_ew.ADD, v, half), high)
    curve, contrast = [], []
    text = lambda v, k: np.full(k, v, dtype=object)
    for m in [k for k in ESTIMATORS if k in est]:
        R = est[m]
        draws = np.array([b[m] for b in boot]) if usable else None
        an = est["analytic"].get(m) if boot is None else None
        for i, v in enumerate(levels):
            if usable:
                se, lower, upper = _summary(draws[:, i, :], level)
            elif an is not None:
                se = an.se[i]
                lower, upper = wald(R[i], se, 0.0, 1.0)
            else:
                se = lower = upper = np.full(len(tt), np.nan)
            curve.append({"method": text(m, len(tt)), "level": text(v, len(tt)), "time": tt, "risk": R[i], "se": se, "lower": lower, "upper": upper})
        for i, v in list(enumerate(levels))[1:]:
            a, b = R[i][at], R[0][at]
            dd, rr = _ew.ew(_ew.SUB, a, b), _ew.ew(_ew.DIV, a, b)
            if usable:
                se, lower, upper = _summary(_ew.ew(_ew.SUB, draws[:, i, at], draws[:, 0, at]), level)
                _, low, high = _summary(_ew.ew(_ew.LOGRATIO, draws[:, i, at], draws[:, 0, at]), level, True)
                low, high = _ew.ew(_ew.EXP, low), _ew.ew(_ew.EXP, high)
            elif an is not None:
                se = an.diff_se[i - 1][at]
                lower, upper = wald(dd, se, -1.0, 1.0)
                half = _ew.ew(_ew.MUL, an.lratio_se[i - 1][at], zq)
                low, high = _ew.ew(_ew.MUL, rr, _ew.ew(_ew.EXP, _ew.ew(_ew.NEG, half))), _ew.ew(_ew.MUL, rr, _ew.ew(_ew.EXP, half))
            else:
                se = lower = upper = low = high = np.full(len(at), np.nan)
            p = _ew.ew(_ew.PVALUE, dd, se) if usable or an is not None else se
            contrast.append({"method": text(m, len(at)), "level": text(v, len(at)), "reference": text(levels[0], len(at)), "time": times, "difference": dd, "se": se, "lower": lower,
                             "upper": upper, "ratio": rr, "ratio_lower": low, "ratio_upper": high, "p": p})
    joined = lambda parts: Table({k: np.concatenate([p[k] for p in parts]) for k in parts[0]})
    return joined([{k: v[at] for k, v in c.items()} for c in curve]), joined(contrast), joined(curve)


# ---------------------------------------------------------------------------------------------- the printed result
def _some(table, own):
    return {k: table[k][own] for k in table.names}


def _lines(x, detail=False):
    num, risk, ms = _render.num, "risk" if x.kind == "single" else "cumulative incidence", list(dict.fromkeys(x.risk["method"]))
    pc, time = lambda v: num(_ew.ew(_ew.MUL, v, 100), 1), lambda v: fmt.format_real(v)
    lv, ref, ate = _render.pct(x.level), x.levels[0], x.estimand == "ATE"
    known = lambda m: bool(np.isfinite(x.risk["se"][x.risk["method"] == m]).any())                 # an interval was computed for this method
    fits = [*(["g-formula: with the estimation of the outcome model and of its censoring weights"] if known("gformula") else []), *([f"{'IPW' if ate else 'weighting'}: with the estimation of the treatment model"] if "ipw" in ms else []),
            *(["AIPTW: the models treated as known" if ate else "augmented weighting: with the estimation of the treatment model"] if "aiptw" in ms else [])]
    out = [f"Adjusted absolute risks: {'risk of the event (1 - survival)' if x.kind == 'single' else f'cumulative incidence of cause {x.cause}'}",
           f"  Treatment: {x.treatment} ({', '.join(x.levels)}; reference {ref})   subjects: {x.n}",
           f"  Method: {' and '.join(_name(m, x.estimand) for m in ESTIMATORS if m in ms)}", f"  Target population: {_population(x)}"]
    if isinstance(x.fit, FrailtyFit) and "gformula" in ms:
        out.append(f"  Outcome model with shared frailty ({x.fit.cluster_var}): risks averaged over the frailty distribution (marginal); clusters resampled whole in the bootstrap")
    out += [f"  Intervals: percentile bootstrap, {x.ok} of {x.B} samples (models refitted in every sample)" if x.B else
            f"  Intervals: Wald from the influence function ({'; '.join(fits)}){'; none for the g-formula' if 'gformula' in ms and not known('gformula') else ''} (B = 0); use B = 200 or more for bootstrap intervals"
            if fits else "  Intervals: none (B = 0); use B = 200 or more", ""]
    for m in ms:
        shown = x.B > 0 or known(m)
        ci = lambda a, b, digits: _render.ci_text(a, b, digits) if shown else ["-"] * len(a)
        r, c = _some(x.risk, x.risk["method"] == m), _some(x.contrast, x.contrast["method"] == m)
        out += [f"Risk by treatment, {_name(m, x.estimand)}", *_render.table_lines({"time": time(r["time"]), "level": r["level"], "risk": num(r["risk"]), f"{lv} CI": ci(r["lower"], r["upper"], 3)}), "",
                "Risk difference and risk ratio",
                *_render.table_lines([("time", time(c["time"])), ("contrast", [f"{a} vs {b}" for a, b in zip(c["level"], c["reference"])]), ("difference", num(c["difference"])),
                                      (f"{lv} CI", ci(c["lower"], c["upper"], 3)), ("ratio", num(c["ratio"], 2)), (f"{lv} CI ", ci(c["ratio_lower"], c["ratio_upper"], 2)),
                                      ("p", _render.pval(c["p"]))]), ""]
    last, shown = x.times[-1], x.B > 0 or known(ms[0])                # the reading at the last time
    r = _some(x.risk, (x.risk["method"] == ms[0]) & (x.risk["time"] == last))
    c = _some(x.contrast, (x.contrast["method"] == ms[0]) & (x.contrast["time"] == last))
    out += ["Reading:", *(f"- At t = {time([last])[0]}, had everyone {"" if ate else "in the target population "}had {x.treatment} = {a}, the {risk} would have been {b}%." for a, b in zip(r["level"], pc(r["risk"])))]
    for i, (d, lo, hi) in enumerate(zip(pc(c["difference"]), pc(c["lower"]), pc(c["upper"]))):
        a, b = c["lower"][i], c["upper"][i]
        out.append(f"- {c['level'][i]} vs {c['reference'][i]}: {'+' if c['difference'][i] >= 0 else ''}{d} percentage points" + (f" ({lv} CI {lo} to {hi})" if shown else "")
                   + ("" if not shown or not np.isfinite(a) else "; the interval excludes 0" if a > 0 or b < 0 else "; the interval includes 0, so no difference is shown") + ".")
    if len(ms) > 1:
        first = x.risk["risk"][x.risk["method"] == ms[0]]
        most = _core.reduce(_core.MAXABS, np.concatenate([_ew.ew(_ew.SUB, first, x.risk["risk"][x.risk["method"] == m]) for m in ms[1:]]), na_rm=True)
        out.append(f"- The methods differ by at most {pc(most)[0]} percentage points: "
                   + ("they agree, so the conclusion does not hinge on the outcome or the treatment model." if most < 0.02 else
                      "they agree reasonably; the methods rest on different models (outcome vs treatment)." if most < 0.05 else
                      "a notable difference; the methods rest on different models, so check both (ph_test(), time_effects(), balance)."))
        if x.ps.smd is None:
            out.append("- There are no other covariates, so IPW is the unadjusted Kaplan-Meier / Aalen-Johansen estimate by group; a difference from the g-formula reflects the fit of the "
                       "outcome model (for example proportional hazards).")
    if x.ps is not None:
        w, s, p = x.ps.weights, x.ps.smd, x.ps.ps_range
        out += ["", "Treatment model: balance and weights",
                *_render.table_lines({"level": w["level"], "n": w["n"], "effective n": num(w["ess"], 0), "largest weight": num(w["max_weight"], 1)})]
        if s is not None:
            largest = [num(_core.reduce(_core.MAXABS, s[k], na_rm=True), 2)[0] for k in ("before", "after")]
            out.append(f"  largest standardised mean difference: {largest[0]} before, {largest[1]} after weighting (below 0.1 is usually taken as balanced)")
            if detail:
                out += _render.table_lines({"covariate": s["covariate"], "level": s["level"], "before": num(s["before"]), "after": num(s["after"])})
        if (p["min"] < 0.025).any() or (p["max"] > 0.975).any():
            out.append("  Note: some propensity scores are near 0 or 1; those subjects have almost no weight in this target population." if x.estimand in ("overlap", "matching") else
                       '  Note: some propensity scores are near 0 or 1 (positivity is doubtful); consider trim = 0.01 or estimand = "overlap".')
    out += ["", "Assumptions:", "- No unmeasured confounding: the covariates of the model include every common cause of treatment and outcome.",
            "- Positivity: every subject could have received every treatment." if ate else
            f"- Positivity: every subject with {x.treatment} = {x.focal} could have received every other treatment." if x.focal is not None else
            "- Positivity: some subjects could have received every treatment; those who could not count little or not at all.",
            "- A correct treatment model: it defines the target population, so that no method is doubly robust here; the outcome model of the augmented estimator makes it more precise."
            if x.estimand in ("overlap", "matching") else
            '- A correct outcome model (g-formula) or treatment model (IPW); method = "both" compares the two. AIPTW stays consistent when the outcome model or the treatment model is wrong, '
            "provided the other one and the censoring model are right."]
    if x.kind == "competing":
        out.append("- The contrast is on the cumulative incidence (total effect through all causes), not on a rate.")
    return [*out, "", *_render.method_lines(x._method_keys())]


def _methods_text(x):
    ms, single = set(x.risk["method"]), x.kind == "single"
    trim = 0 if x.ps is None else x.ps.trim
    percent = lambda v: fmt.as_character_num(_ew.ew(_ew.MUL, v, 100))
    ate, people = x.estimand == "ATE", escape(_population(x))
    source = {"matching": "Li and Greene 2013", "overlap": "Li, Morgan and Zaslavsky 2018; Li and Li 2019"}.get(x.estimand, "Li, Morgan and Zaslavsky 2018")
    balanced = (f"Propensity score weighting: a {'logistic' if len(x.levels) == 2 else 'multinomial logistic'} model of the treatment ({escape(x.ps_formula or '')}) gave balancing "
                f"weights for the target population: {people} ({source})"
                + (f", truncated at the {percent(trim)}th and {percent(_ew.ew(_ew.COMPLEMENT, trim))}th percentiles" if trim > 0 else "")
                + f"; the weighted {'Kaplan-Meier' if single else 'Aalen-Johansen'} estimate was computed in each treatment group. Balance was checked by standardised mean differences "
                "(Austin and Stuart 2015). ")
    return "<p>" + "".join([
        "Standardisation (the parametric g-formula; Robins 1986): the fitted outcome model predicted, for every subject, the risk under each treatment value with the other covariates as "
        "observed, and the predictions were averaged" + ("" if ate else f" over the target population: {people}") + ". " if "gformula" in ms else "",
        balanced if "ipw" in ms and not ate else "",
        f"Inverse probability of treatment weighting (Cole and Hernan 2004): a {'logistic' if len(x.levels) == 2 else 'multinomial logistic'} model of the treatment ({escape(x.ps_formula)}) "
        "gave stabilised weights" + (f", truncated at the {percent(trim)}th and {percent(_ew.ew(_ew.COMPLEMENT, trim))}th percentiles" if trim > 0 else "")
        + f"; the weighted {'Kaplan-Meier' if single else 'Aalen-Johansen'} estimate was computed in each treatment group (Neumann and Billionnet 2016 for competing risks). Balance was "
        "checked by standardised mean differences (Austin and Stuart 2015). " if "ipw" in ms and ate else "",
        "Augmented propensity score weighting (Mao, Li and Greene 2019; Zeng et al. 2023): the predictions of the outcome model averaged over the target population were corrected by the "
        "weighted residuals, with a Cox model of the censoring time. " if "aiptw" in ms and not ate else "",
        "Augmented inverse probability of treatment weighting (Bang and Robins 2005; Bai et al. 2013; Ozenne et al. 2020): the outcome model, the treatment model and a Cox model of the "
        f"censoring time were combined in the efficient influence function (Tsiatis 2006), which also gives the standard errors{'' if x.B else ' of the intervals'}. " if "aiptw" in ms and ate else "",
        f"Percentile intervals come from {x.ok} bootstrap samples in which the models were refitted (Efron and Tibshirani 1993)." if x.B else ""]) + "</p>"


# ---------------------------------------------------------------------------------------------- the class
class AdjustedRisk(Result):
    """The result of :func:`adjusted_risk`. Attributes: ``risk`` (method, level, time, risk, se, lower, upper), ``contrast`` (method, level, reference, time, difference,
    se, lower, upper, ratio, ratio_lower, ratio_upper, p), ``curve`` (the risks on a grid over the follow-up), ``ps`` (the treatment model: ``ps_range``, ``weights``,
    ``smd``, ``trim``, and for the subjects used, in the order of the rows ``rows`` of the data, ``weight``, ``propensity`` and ``arm``; None without a treatment model),
    ``ps_formula``, ``estimand``, ``focal`` (the group of the effect in the treated or in the controls), ``fit``, ``treatment``, ``levels`` (the reference first), ``times``, ``cause``, ``kind`` ("single" or
    "competing"), ``method``, ``B``, ``ok`` (bootstrap samples that could be analysed), ``level`` and ``n``."""
    _r_class = "AdjustedRisk"
    _report_size = (8.0, 4.5)
    _slots = ("model_call", "settings", "fit", "treatment", "levels", "times", "cause", "kind", "method", "risk", "contrast", "curve", "ps", "B", "ok", "level", "n", "ps_formula", "estimand", "focal")

    def _undefined_text(self, generic):
        return (f"{generic}() is not defined for the result of adjusted_risk(), which is an estimator or a table and not a regression model; "
                "use summary(), to_frame(), plot() and report()")

    def _method_keys(self):
        m, several = self.method, self.kind == "competing"
        return list(dict.fromkeys([*(["robins1986"] if m in ("gformula", "both", "all") else []),
                *(["ozenne2020", "tanaka_scheike2026" if isinstance(self.fit, BinRegJointFit) else "scheike_zhang_gerds2008"] if self._fixed() else []),
                *(["cole_hernan2004", *(["neumann2016"] if several else []), "austin_stuart2015"] if m != "gformula" else []),
                *(["bang_robins2005", "tsiatis2006", "bai2013", *(["ozenne2020"] if several else [])] if m in ("aiptw", "all") else []),
                *(["li_morgan_zaslavsky2018", *(["li_li2019"] if len(self.levels) > 2 else []),
                   *(["li_greene2013", *(["yoshida2017"] if len(self.levels) > 2 else [])] if self.estimand == "matching" else [])] if self.estimand != "ATE" else []),
                *(["mao_li_greene2019", "zeng2023", *(["chernozhukov2018"] if self.focal is not None else [])] if self.estimand != "ATE" and m in ("aiptw", "all") else []),
                "hernan_robins2020", *(["efron1993"] if self.B else [])]))

    def __repr__(self):
        return "\n".join(_lines(self))

    def summary(self):
        """The printed result with the balance of every covariate, as text that is printed."""
        return AdjustedRiskSummary("\n".join(_lines(self, detail=True)))

    def table(self, what="risk"):
        """One of the tables as a :class:`Table`; see :meth:`to_frame`."""
        if not isinstance(what, str) or what not in FRAMES:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in FRAMES))
        if what not in ("balance", "weights"):
            return getattr(self, what)
        if self.ps is None:
            raise InvalidInputError(f"no treatment model: {NO_MODEL}")
        if what == "weights":
            text = np.array(self.levels, dtype=object)
            return Table({"row": self.ps.rows, "level": text[self.ps.arm], **{f"ps_{v}": self.ps.propensity[:, k] for k, v in enumerate(self.levels)}, "weight": self.ps.weight})
        if self.ps.smd is None:
            raise InvalidInputError("the treatment model has no covariates, so there is no balance to show")
        return self.ps.smd

    def to_frame(self, what="risk"):
        """A table of the result as a pandas data frame.

        what: "risk" (by treatment value and time), "contrast" (differences and ratios against the reference), "curve" (the risks over the follow-up), "balance"
        (standardised mean differences of the covariates before and after weighting) or "weights" (for every subject used: the row of the data, the treatment value, the
        estimated probability of each value and the weight).
        """
        return self.table(what).to_frame()

    def weights(self):
        """The weights of the treatment model, one for every row of the data (nan: a row that the model did not use), for the argument ``weights`` of a model. They do not
        contain the case weights of the outcome model."""
        if self.ps is None:
            raise InvalidInputError(f"no treatment model, so no weights: {NO_MODEL}")
        w = np.full(self.ps.nrow, np.nan)
        w[self.ps.rows] = self.ps.weight
        return w

    @figure(omit=("shade",))
    def plot(self, d, method=None, which="risk"):
        """The adjusted risk curves of the treatment values with their pointwise bands, one panel per method; or the propensity scores or the balance of the covariates.

        Parameters
        ----------
        method : str, list of str or None
            "gformula", "ipw" or "aiptw", or several of them; None: every method of the result. Without effect for the other figures.
        which : {"risk", "propensity", "balance"}
            The risk curves (with a model of :func:`cifreg_binom` points with intervals at its times); mirrored histograms of the propensity scores before (lines) and after weighting (filled); the absolute standardised mean differences of the
            covariates before and after weighting.
        interval : bool
            The pointwise confidence bands (where the result has intervals).
        reference : bool
            The dotted vertical lines at the times of the tables; for the balance, the dashed line at 0.1.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            ``plot_data()`` has the curves.
        """
        if not isinstance(which, str) or which not in FIGURES:
            raise (InvalidInputError if isinstance(which, str) else InvalidTypeError)("which must be one of " + ", ".join(f'"{k}"' for k in FIGURES))
        if which != "risk":
            return self._figure_balance(d) if which == "balance" else self._figure_propensity(d)
        have = list(dict.fromkeys(self.curve["method"]))
        ms = have if method is None else [method] if isinstance(method, str) else list(method) if isinstance(method, (list, tuple, np.ndarray)) else [method]
        if not ms or not all(isinstance(m, str) and m in have for m in ms):
            raise InvalidInputError("method must be one or several of the methods of the result: " + ", ".join(f'"{m}"' for m in have))
        ms = list(dict.fromkeys(ms))
        if self._fixed():
            return self._points(d, ms)
        c = _some(self.curve, np.isin(self.curve["method"].astype(str), ms))
        single, bands = self.kind == "single", d.on("interval") and bool(np.isfinite(c["lower"]).any())
        d.texts(xlab="Time", ylab="Adjusted risk" if single else f"Adjusted cumulative incidence, cause {self.cause}",
                subtitle=f"Adjusted {'risk' if single else f'cumulative incidence of cause {self.cause}'} by {self.treatment}{self._where()}" + (", pointwise intervals" if bands else "")
                + (f"; {_name(ms[0], self.estimand)}" if len(ms) == 1 else ""))
        d.series([f"{self.treatment} = {v}" for v in self.levels])
        high = _core.reduce(_core.MAX, np.concatenate([c["risk"], *([c["upper"]] if bands else [])]), na_rm=True)
        zero = lambda v: np.concatenate([[0.0], v])
        for ax, m in zip(d.panels([(SHORT if self.estimand == "ATE" else SHORT_BALANCED)[m] for m in ms] if len(ms) > 1 else (None,)), ms):
            for i, v in enumerate(self.levels):
                own = (c["method"] == m) & (c["level"] == v)
                t, y, lower, upper = (zero(c[k][own]) for k in ("time", "risk", "lower", "upper"))
                if np.isfinite(lower).all():
                    d.band(ax, i, t, lower, upper)
                d.line(ax, i, t, y)
            if d.on("reference"):
                for t in self.times:
                    ax.axvline(t, color="#B3B3B3", linewidth=0.8, linestyle=":", zorder=0.5)
            ax.set_xlim(0, float(c["time"][-1]))
            ax.set_ylim(0, high * 1.04 if high > 0 else 1.0)                       # one scale, so that the methods can be compared
        return Table(c)

    def _fixed(self):
        """A model of chosen times has no curve between them."""
        return isinstance(self.fit, (BinRegFit, BinRegJointFit))

    def _points(self, d, ms):
        """The standardised risks at the times of a cifreg_binom() model with their intervals, one group of points per time."""
        r = _some(self.risk, np.isin(self.risk["method"].astype(str), ms))
        bars = d.on("interval") and bool(np.isfinite(r["lower"]).any())
        d.texts(xlab="Time", ylab=f"Adjusted cumulative incidence, cause {self.cause}",
                subtitle=f"Adjusted cumulative incidence of cause {self.cause} by {self.treatment}{self._where()}" + (f", {_render.pct(self.level)} intervals" if bars else "")
                + (f"; {_name(ms[0], self.estimand)}" if len(ms) == 1 else ""))
        d.series([f"{self.treatment} = {v}" for v in self.levels])
        shown = list(d.lty)                                                        # the line types of the user are those of the intervals
        K, place = len(self.levels), np.arange(1.0, len(self.times) + 1)
        high = _core.reduce(_core.MAX, np.concatenate([r["risk"], *([r["upper"][np.isfinite(r["upper"])]] if bars else [])]), na_rm=True)
        for ax, m in zip(d.panels([(SHORT if self.estimand == "ATE" else SHORT_BALANCED)[m] for m in ms] if len(ms) > 1 else (None,)), ms):
            for i, v in enumerate(self.levels):
                own = (r["method"] == m) & (r["level"] == v)
                x = place + 0.1 * (i - (K - 1) / 2)                                # the groups of one time side by side
                if bars and np.isfinite(r["lower"][own]).all():
                    d._keep(d.bands, i, ax.vlines(x, r["lower"][own], r["upper"][own], color=d.col[i], linewidth=d.lwd[i], linestyle="-" if d.o["lty"] is None else shown[i], zorder=2))
                d.marker[i], d.lty[i] = d.marker[i] or MARKERS[i % len(MARKERS)], "none"
                d.line(ax, i, x, r["risk"][own], zorder=2.5)
            ax.set_xticks(place, [fmt.format_real([t])[0] for t in self.times])
            ax.set_xlim(0.5, len(place) + 0.5)
            ax.set_ylim(0, high * 1.03 if high > 0 else 1.0)
        return Table(r)

    def _where(self):
        """The target population in the subtitle of a figure."""
        return "" if self.estimand == "ATE" else f" in the subjects with {self.treatment} = {self.focal}" if self.focal is not None else f" in the {self.estimand} population"

    def _treatment_figure(self, which):
        if self.ps is None:
            raise InvalidInputError(f'which = "{which}" shows the treatment model, and this result has none: {NO_MODEL}')

    def _figure_propensity(self, d, bins=20):
        """Mirrored histogram of the propensity scores before and after weighting (Li and Greene 2013, sec. 7, Figure 2)."""
        self._treatment_figure("propensity")
        K, cw = len(self.levels), _Info(self.fit, self.cause, 1).weights
        shown, two = [1] if K == 2 else list(range(K)), K == 2
        names = [f"{self.treatment} = {v}" for v in self.levels[::-1]] if two else ["subjects with the treatment of the panel", "subjects with another treatment"]
        same = ("The filled shapes above and below zero mirror each other when the weights balance the groups." if two and self.estimand != "ATE" else
                "When the weights balance the groups, the filled shapes above and below zero have the same form (their heights may differ).")
        d.texts(xlab=f"estimated probability of {self.treatment} = {self.levels[1]}" if two else "estimated probability of the treatment of the panel",
                ylab="subjects" if cw is None else "subjects (sum of the case weights)",
                subtitle=f"Propensity scores by treatment, before and after weighting ({WEIGHTS[self.estimand]})", caption=f"Lines: subjects before weighting. Filled: sums of the weights. {same}")
        d.series(names)
        edge = _core.seq(0.0, 1.0, bins + 1)
        w, rows, high = self.ps.weight if cw is None else _ew.ew(_ew.MUL, self.ps.weight, cw), [], [0.0, 0.0]
        axes = d.panels((None,) if two else [f"{self.treatment} = {v}" for v in self.levels])
        for ax, k in zip(axes, shown):
            e, other = np.ascontiguousarray(self.ps.propensity[:, k]), (self.ps.arm != k).astype(np.int32)
            count = []
            for v in (cw, w):
                out = np.empty(2 * bins)
                check(lib.sc_group_histogram(len(e), e, other, 2, v, 0.0, 1.0, bins, out), "histogram of the propensity scores")
                count.append(out.reshape(2, bins))
            for i, sign in enumerate((1, -1)):
                corners = np.r_[0.0, np.repeat(edge, 2)[1:-1], 1.0]
                raw, filled = (np.r_[0.0, np.repeat(sign * c[i], 2), 0.0] for c in count)
                ax.fill_between(corners, 0, filled, color=d.col[i], alpha=0.45, linewidth=0, zorder=1)
                d.line(ax, i, corners, raw)
                rows.append({"panel": np.full(bins, self.levels[k], dtype=object), "group": np.full(bins, names[i], dtype=object), "from": edge[:-1], "to": edge[1:],
                             "before": count[0][i], "after": count[1][i]})
                high[i] = max(high[i], *(float(c[i].max()) for c in count))
            ax.axhline(0, color="#4D4D4D", linewidth=0.8, zorder=3)
        for ax in axes:
            ax.set_xlim(-0.03, 1.03)
            if not two:
                ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
            ax.set_ylim(-high[1] - 0.05 * sum(high), high[0] + 0.05 * sum(high))
            ax.yaxis.set_major_formatter(lambda v, _: f"{abs(v):g}")
        return Table({c: np.concatenate([r[c] for r in rows]) for c in rows[0]})

    def _figure_balance(self, d, most=30):
        """Absolute standardised mean differences before and after weighting (Austin and Stuart 2015)."""
        self._treatment_figure("balance")
        s = self.table("balance")
        size = {k: _ew.ew(_ew.ABS, s[k]) for k in ("before", "after")}
        largest = {}
        for name, v in zip(s["covariate"], size["before"]):
            largest[name] = max(largest.get(name, -1.0), float(v) if np.isfinite(v) else -1.0)
        order = sorted(largest, key=lambda v: -largest[v])
        cut, order = len(order) > most, order[:most]
        d.texts(xlab="absolute standardised mean difference", ylab=None, subtitle=f"Balance of the covariates before and after weighting ({WEIGHTS[self.estimand]})",
                caption="Dashed line: 0.1, below which a covariate is usually taken as balanced." + (f" The {most} covariates with the largest differences are shown." if cut else ""))
        d.series(["before weighting", "after weighting"], lty=["none", "none"])
        others, k = self.levels[1:], len(order)
        if d.o["ax"] is None and d.o["figsize"] is None:
            columns = min(len(others), 3 if len(others) != 4 else 2)
            d.o["figsize"] = (6.3 if len(others) < 3 else 7.2, max(2.6, 1.4 + -(-len(others) // columns) * (0.5 + (0.3 if k <= 12 and max(map(len, order)) > 24 else 0.22) * k)))
        for i, m in enumerate("o^"):
            d.marker[i] = d.marker[i] or m
        axes, place = d.panels((None,) if len(others) == 1 else [f"{v} vs {self.levels[0]}" for v in others]), {v: k - i for i, v in enumerate(order)}
        far = max([0.1, *(float(v) for c in size.values() for v in c if np.isfinite(v))])
        labels = [c if k <= 12 or len(c) <= 28 else f"{c[:14]}...{c[-11:]}" for c in order]
        if d.own and k <= 12:
            ruler, font = _Ruler(d.fig), axes[0].yaxis.get_major_ticks()[0].label1.get_fontproperties()
            labels = [ruler.wrap(c, 0.28 * d.fig.bbox.width, font) for c in order]
        for j, (ax, v) in enumerate(zip(axes, others)):
            own = np.flatnonzero((s["level"] == v) & np.isin(s["covariate"].astype(str), order))
            y = np.array([place[c] for c in s["covariate"][own]])
            d.reference_line(ax, x=0.1)
            for i, c in enumerate(("before", "after")):
                d.line(ax, i, size[c][own], y, zorder=2 + i)
            ax.hlines(range(1, k + 1), 0, 1, transform=ax.get_yaxis_transform(), color="#EBEBEB", linewidth=0.8, zorder=0.1)
            ax.set_yticks(range(k, 0, -1), labels if j % d.ncol == 0 or not d.own else [""] * k)
            ax.tick_params(axis="y", length=0)
            ax.set_xlim(-0.05 * far, 1.05 * far)
            ax.set_ylim(0.5, k + 0.5)
        return Table({"covariate": s["covariate"], "level": s["level"], **size})

    # ---- report()
    def _report_page(self, width, height):
        from . import __version__
        num, r, c = _render.num, self.risk, self.contrast
        time = lambda v: fmt.format_real(v)
        out = ["<h2>Risks</h2>", html_table({"method": r["method"], "time": time(r["time"]), "level": r["level"], "risk": num(r["risk"]), "lower": num(r["lower"]), "upper": num(r["upper"])}),
               "<h2>Contrasts</h2>",
               html_table({"method": c["method"], "time": time(c["time"]), "contrast": [f"{a} vs {b}" for a, b in zip(c["level"], c["reference"])],
                           **{k: num(c[k]) for k in ("difference", "lower", "upper", "ratio")}, "ratio lower": num(c["ratio_lower"]), "ratio upper": num(c["ratio_upper"]),
                           "p": _render.pval(c["p"])})]
        if self.ps is not None and self.ps.smd is not None:
            s = self.ps.smd
            out += ["<h2>Balance</h2>", html_table({"covariate": s["covariate"], "level": s["level"], "before": num(s["before"]), "after": num(s["after"])})]
        refs = sorted((BIB[k][1] for k in dict.fromkeys(self._method_keys())), key=_order)
        return "\n".join(["<!DOCTYPE html><html><head><meta charset='utf-8'><title>SurvX adjusted risks</title>", STYLE, "</head><body>", "<h1>Adjusted absolute risks</h1>",
                          f"<p>survx {__version__} (Python), {datetime.datetime.now():%Y-%m-%d %H:%M}</p>", "<h2>Summary</h2>", f"<pre>{escape(chr(10).join(_lines(self, detail=True)))}</pre>",
                          "<h2>Figure</h2>", image(self.plot, "adjusted risks", width, height), *out, "<h2>Methods</h2>", _methods_text(self),
                          "<p><b>Causal interpretation</b> requires no unmeasured confounding, positivity and a correct model; with competing risks the contrast is a total effect on the "
                          "cumulative incidence.</p>", "<h2>Code</h2>", f"<pre>{escape(self.model_call)}</pre>", "<h2>References</h2>", *(f"<p>{escape(v)}</p>" for v in refs),
                          "</body></html>"])


class AdjustedRiskSummary(str):
    """The text of ``summary()``: printed as it is."""

    def __repr__(self):
        return str(self)


# ---------------------------------------------------------------------------------------------- the function
def _refuse_results(fit):
    for cls, name in ((SurvXROC, "roc_curve()"), (SurvXMultiROC, "roc_multiclass()"), (SurvXROCReg, "roc_reg()")):
        if isinstance(fit, cls):
            raise InvalidTypeError(f"adjusted_risk() needs a fitted outcome model (cox(), fg(), csc(), parsurv() or directcif()); the result of {name} describes the accuracy of a "
                                   "predictor and has no treatment to adjust for")
    if isinstance(fit, SurvXCoherentCIF):
        raise InvalidTypeError("adjusted_risk() needs a fitted outcome model; the result of cif_coherent() holds predicted curves: apply adjusted_risk() to the fit of one cause")


def _caught(f, *args):
    """f(*args), and whether the predicted incidences of the causes had to be limited to 1; other warnings are passed on."""
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        out = f(*args)
    for w in told:
        if not str(w.message).startswith(CAPPED):
            warnings.warn(w.message, w.category, stacklevel=5)
    return out, any(str(w.message).startswith(CAPPED) for w in told)


@public(method=METHODS, estimand=ESTIMANDS)
def adjusted_risk(fit, data, treatment, times=None, cause=1, method="gformula", ps_formula=None, trim=0.0, B=200, rng=None, level=0.95, reference=None, censoring=None, augment=True,
                  threads=THREADS, estimand="ATE", focal=None):
    """Adjusted absolute risks and causal contrasts between treatments.

    Estimates, for each value of a treatment (or exposure), the absolute risk of the event, or the cumulative incidence of a cause, that would have been seen had everyone in
    the data received that value, and the differences and ratios between treatments, at chosen times and as curves over the follow-up. Three methods can be compared:
    standardisation of a fitted outcome model (the g-formula), inverse probability of treatment weighting, and the augmented estimator (AIPTW), which combines both and stays
    valid if one of the two models is wrong. Intervals come from a bootstrap in which the models are refitted or, for the two weighting methods, from the influence function. The
    population can be all subjects, the treated, the controls, or the subjects for whom the choice of treatment was open (overlap and matching weights), which remains stable
    where some subjects could hardly receive one of the treatments.

    Use it when the question is how much the risk would change if everyone were treated rather than not, in an observational study, or to turn the hazard ratios of a trial into
    absolute risks adjusted for covariates. For the risk of one patient use ``predict()`` of the model; for a summary without a model :func:`km` or :func:`aj` by group.

    Parameters
    ----------
    fit : fitted model
        The outcome model: a fit of :func:`cox`, :func:`fg`, :func:`csc`, :func:`directcif`, :func:`cifreg_binom`, :func:`parsurv` or :func:`cure`, or the result of :func:`time_effects`. The
        treatment must be a covariate (or a stratum) of it, and the confounders should be. A model with ``frailty(id)`` is standardised with the frailty integrated out; in the
        bootstrap its clusters are resampled whole, and a cluster drawn twice enters the refit as two.
    data : pandas or polars data frame, or dict of columns
        The data the model was fitted to; rows with a missing value in a variable of the model are left out, as in the fit.
    treatment : str
        The name of the treatment, a column of data with 2 to 10 values.
    times : array-like or None
        Times of the tables; None: the quartiles of the event times of the cause, to two significant digits. The curves are computed on a grid in addition.
        A model of :func:`cifreg_binom` gives the risks at the times of its fit only: None means all of them, and there is no curve between them.
    cause : int
        Competing risks: the cause; a model of :func:`fg` has its own.
    method : {"gformula", "ipw", "both", "aiptw", "all"}
        Standardisation of the outcome model; inverse probability weighting with a model of the treatment; both side by side; the augmented estimator (outcome models of
        :func:`cox`, :func:`csc`, :func:`parsurv` and :func:`cure`); the three side by side.
    ps_formula : str or None
        The model of the treatment, ``"treatment ~ covariates"``; None: the other terms of the outcome model. Without effect for ``method="gformula"``, except with
        overlap and matching weights, whose population it defines.
    trim : float
        Truncation of the weights at the trim and 1 - trim quantiles, for example 0.01; 0: none. Without effect for ``method="gformula"``; refused with overlap and
        matching weights, which have no extreme values.
    B : int
        Bootstrap samples, at least 20; 0: no bootstrap, with intervals from the influence function for the weighting methods and, with a model of :func:`cifreg_binom`, for the
        g-formula (not with overlap and matching weights); none for the g-formula of the other models.
    rng : int or numpy.random.Generator
        Source of the bootstrap samples, required with B > 0. The same number gives the draws of the R package with ``rng = "core"``.
    level : float
        Confidence level.
    reference : value or None
        The treatment value that the others are compared with; None: the first level.
    censoring : str or None
        AIPTW: the model of the censoring time, a one-sided formula such as ``"~ age + sex"`` fitted by a Cox model; None: the covariates of the outcome model; ``"~ 1"``: the
        Kaplan-Meier estimate of the censoring distribution.
    augment : bool
        AIPTW: the augmentation by the censoring martingale (the efficient estimator). False: censoring weights alone, the only choice for a model of :func:`fg` or
        :func:`directcif`.
    threads : int
        Threads for the predictions of a parametric :func:`csc` model; the results do not depend on it. With another model it has no effect, and a warning says so.
    estimand : {"ATE", "ATT", "ATC", "overlap", "matching"}
        The target population: all subjects; those who received the treatment ``focal``; those with the reference value; the subjects who could have received any of the
        treatments (overlap weights); the subjects whom one-to-one matching on the propensity score would keep (matching weights). Every method takes every estimand.
    focal : value or None
        ``estimand="ATT"`` only: the treatment value whose subjects are the target population. None: with two values the one that is not the reference; required with more.

    Returns
    -------
    AdjustedRisk
        With ``risk``, ``contrast`` and ``curve`` (tables), ``ps`` (propensity scores, weights and balance), ``print()``, ``summary()`` (with the balance of every covariate),
        ``to_frame(what)``, ``weights()`` (one weight for every row of the data, for the argument ``weights`` of a model), ``plot()`` (also ``which="propensity"`` and
        ``which="balance"``), and :func:`report` for an HTML report.

    Notes
    -----
    Standardisation: for each treatment value a the model predicts the risk F(t | a, z_i) of every subject with the treatment set to a, and the predictions are averaged (Robins
    1986; Hernan and Robins 2020, chapter 13).

    Weighting: a logistic model (more than two values: multinomial) gives the probability e_a(z) of each treatment. Every subject gets the stabilised weight P(A = a) / e_A(z),
    and the weighted Kaplan-Meier or Aalen-Johansen estimate is computed in each group (Cole and Hernan 2004; Neumann and Billionnet 2016). Balance is shown by standardised mean
    differences, the weights by the effective sample size and the largest weight (Austin and Stuart 2015).

    AIPTW: the prediction of the outcome model is corrected by the weighted residual of the censoring-weighted outcome, and with ``augment`` by an integral against the martingale
    of the censoring process (Bang and Robins 2005; Tsiatis 2006; Bai et al. 2013; Ozenne et al. 2020). It is consistent if the treatment and the censoring model are right, or if
    the outcome model is right. The standard errors for ``B=0`` treat the models as known (with another ``estimand`` only the outcome and
    the censoring model). Delayed entry is not available with it.

    Target population: the weights are h(z) / e_A(z), and a subject counts h(z) times: h = 1 for all subjects (stabilised), e_f(z) for the group f, 1 / sum_k 1/e_k(z) for overlap
    weights (with two treatments the probability of the other treatment; they balance the means of the covariates exactly) and min_k e_k(z) for matching weights (Li, Morgan and
    Zaslavsky 2018; Li and Li 2019; Li and Greene 2013; Yoshida et al. 2017; Cheng et al. 2022). The g-formula averages the predictions over the same population, and the augmented
    estimator corrects that average (Mao, Li and Greene 2019; Zeng et al. 2023; Chernozhukov et al. 2018). For "overlap" and "matching" the treatment model defines the population and
    must be right; for "ATT" and "ATC" the augmented estimator stays consistent when the outcome model or the treatment model is right.

    Standard errors of the weighting for ``B=0``: the influence function of the weighted estimate with the estimation of the treatment model, clusters, entry and case weights; for
    censored data with competing risks or entry, and with ``trim``, an extension of the published sandwich estimators, validated by numerical derivatives, the bootstrap and simulation.
    They need a right treatment model.

    Standard errors of the g-formula for ``B=0`` with a model of :func:`cifreg_binom`: the influence function of the standardised risk, with the estimation of the coefficients and of
    the censoring weights (Scheike et al. 2008; Ozenne et al. 2020); for the joint model of all causes (``exposure``) an extension by the same formula, validated by the numerical
    infinitesimal jackknife.

    SurvX does not match subjects: weights and matched sets of another package go into a model with ``weights`` and ``cluster(subclass)``.

    Case weights of the outcome model weight every estimate, as if each subject were repeated as often as its weight; for sampling weights use ``B > 0``. Bootstrap samples in
    which a treatment value is missing or a model fails are skipped and counted; with fewer than half of them (or fewer than 10) no intervals are given.

    Interpretation: the risk that would have been observed had everyone received the treatment, in a population with the covariates of the data. With competing risks the contrast
    is a total effect: a treatment that prevents the competing event can increase the incidence of the cause. The estimates are causal only without unmeasured confounding, if every
    subject could have received every treatment (look at the propensity scores and the largest weights) and if the models are right (:func:`ph_test`, :func:`time_effects`, balance).
    A large difference between the methods means that at least one model is wrong.

    Refused with a reason: models with ``tt()`` (give the result of :func:`time_effects`), landmark models, interval-censored data, AIPTW with delayed entry or ``frailty()``,
    AIPTW with a model of :func:`cifreg_binom`, a model of :func:`cifreg_binom` that did not converge (choose an earlier time, fewer covariates or fewer levels of the exposure), and fits of
    ``pseudo_glm``.

    Validation: equal to the R package; with a treatment alone both methods are the Kaplan-Meier or Aalen-Johansen estimate of each group; AIPTW agrees with
    ``riskRegression::ate`` in R; the g-formula of :func:`cifreg_binom` with ``mets::binregG`` (estimates and standard errors); the weights with causallib and zepid (1e-10), estimates and standard errors of every target population with ``PSweight`` in R.

    See Also
    --------
    time_effects, ph_test, km, aj, report

    References
    ----------
    Robins (1986), Math Model 7:1393. Hernan and Robins (2020), Causal Inference: What If. Cole and Hernan (2004), Comput Methods Programs Biomed 75:45. Neumann and Billionnet
    (2016), Comput Methods Programs Biomed 129:63. Austin and Stuart (2015), Stat Med 34:3661. Bang and Robins (2005), Biometrics 61:962. Tsiatis (2006), Semiparametric Theory and
    Missing Data. Bai, Tsiatis and O'Brien (2013), Biometrics 69:830. Ozenne et al. (2020), Biom J 62:751. Li, Morgan and Zaslavsky (2018), J Am Stat Assoc
    113:390. Li and Li (2019), Ann Appl Stat 13:2389. Li and Greene (2013), Int J Biostat 9:215. Yoshida et al. (2017), Epidemiology 28:387. Mao, Li and Greene (2019), Stat Methods
    Med Res 28:2439. Cheng et al. (2022), Am J Epidemiol 191:1140. Zeng et al. (2023), Stat Sin 33:2161. Chernozhukov et al. (2018), Econom J 21:C1. All: ``survx.sx_references("adjusted_risk")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(2)
    >>> age = r.normal(size=400)
    >>> trt = np.where(r.uniform(size=400) < 1 / (1 + np.exp(-0.8 * age)), "treated", "control")     # older patients treated more often
    >>> t, c = r.exponential(5 * np.exp(0.5 * (trt == "treated") - 0.7 * age)), r.uniform(0, 8, 400)
    >>> d = {"time": np.minimum(t, c), "status": (t <= c).astype(int), "trt": trt, "age": age}
    >>> fit = survx.cox("Event(time, status) ~ trt + age", d)
    >>> a = survx.adjusted_risk(fit, d, "trt", times=[2, 5], method="both", B=0)
    >>> bool((a.contrast["difference"] < 0).all())                                                  # treatment lowers the risk
    True
    >>> b = survx.adjusted_risk(fit, d, "trt", times=[2, 5], B=20, rng=1)
    >>> o = survx.adjusted_risk(fit, d, "trt", times=[2, 5], method="ipw", B=0, estimand="overlap")   # the patients whose treatment was open
    >>> hr = survx.cox("Event(time, status) ~ trt", d, weights=o.weights())                         # the marginal hazard ratio in the same population
    >>> figure = o.plot(which="balance")                                                            # doctest: +SKIP
    >>> figure = b.plot()                                                                           # doctest: +SKIP
    """
    _refuse_results(fit)
    names = [str(k) for k in column_names(data)]
    if not isinstance(treatment, str) or treatment not in names:
        raise (InvalidInputError if isinstance(treatment, str) else InvalidTypeError)('treatment: the name of a column of data, for example treatment = "arm"')
    if not 0 <= trim < 0.5:
        raise InvalidInputError("trim must be a number in [0, 0.5)")
    if censoring is not None and method not in ("aiptw", "all"):
        raise InvalidInputError('censoring is the censoring model of method = "aiptw"')
    if censoring is not None and not isinstance(censoring, str):
        raise InvalidTypeError("censoring must be a one-sided formula such as ~ age + sex (or ~ 1 for the marginal censoring distribution)")
    if not 0 < level < 1:
        raise InvalidInputError("level must be between 0 and 1")
    B = int(B)
    if 0 < B < 20:
        raise InvalidInputError("B: use at least 20 bootstrap samples (200 or more for intervals)")
    seed = resolve_seed(rng) if B else None
    if threads is not THREADS and not isinstance(fit, ParCSCFit):
        warn("threads = has no effect here: only the predictions of a parametric csc() fit are computed on several threads")
    x = _numbers(cause)
    if x is None or len(x) != 1:
        raise InvalidInputError("cause must be the number of a cause")
    info = _Info(fit, int(x[0]), threads)
    if info.at is not None and not info.base.converged:
        raise InvalidInputError("the cifreg_binom() model did not converge, so its risks cannot be standardised: fit it at an earlier time, with fewer covariates or modifiers, or with fewer "
                                "levels of the exposure; print(fit) gives the reason")
    miss = [v for v in info.vars if v not in names]
    if miss:
        raise InvalidInputError(f"data does not have the variables of the model: {', '.join(miss)}")
    if treatment not in info.vars:
        raise InvalidInputError(f"the treatment '{treatment}' is not a covariate of the model")
    columns = _Columns(data)
    bad = np.any([np.asarray(row_na(columns[v]), dtype=bool) for v in info.vars], axis=0)
    n = int(np.count_nonzero(~bad))
    if n != len(info.time):
        raise InvalidInputError(f"data does not match the model: {n} complete rows, {len(info.time)} in the model. Give the data frame the model was fitted to.")
    d = _Sample(columns, np.flatnonzero(~bad) if bad.any() else None)
    a = d[treatment]
    levels = list(droplevels(a).levels) if isinstance(a, Factor) and not a.logical else sorted(as_factor(a).levels)
    if len(levels) < 2:
        raise InvalidInputError("the treatment has fewer than two values")
    if len(levels) > 10:
        raise InvalidInputError("the treatment has more than 10 values; adjusted_risk() is for a categorical treatment")
    if reference is not None:
        first = level_text(reference)
        if first not in levels:
            raise InvalidInputError(f"reference must be one of: {', '.join(levels)}")
        levels = [first, *(v for v in levels if v != first)]
    target = _Target(estimand, focal, levels, treatment, trim)
    ev = info.time[info.status == info.cause]
    if len(ev) < 5:
        raise InvalidInputError("too few events of the cause of interest")
    if info.at is not None:                                     # a model of chosen times: the risks at these times, no curve between them
        given = info.at if times is None else np.array(_numbers(times))
        if not np.isin(given, info.at).all():
            raise InvalidInputError(f"times: the cifreg_binom() model was fitted for the cumulative incidence at time{'s' if len(info.at) > 1 else ''} "
                                    f"{', '.join(fmt.format_real(info.at, trim=True))} only; leave times out, or fit the model at the times you need")
        times = given
    times = np.unique(_ew.ew(_ew.SIGNIF, _core.quantile(ev, [0.25, 0.5, 0.75], kind=1), 2) if times is None else np.array(_numbers(times)))
    if not (np.isfinite(times) & (times > 0)).all():
        raise InvalidInputError("times must be positive numbers")
    tt = times if info.at is not None else np.unique(np.concatenate([times, _core.seq(0, _core.reduce(_core.MAX, ev), 61)[1:]]))
    # the g-formula needs the treatment model where it defines the target population
    psf = None if method == "gformula" and target.code < 2 else _ps_formula(ps_formula, info, treatment)
    more = (levels, treatment, tt, method, psf, float(trim), censoring, augment, target)
    arm = _arms(a, levels)
    est, capped = _caught(_estimate, info, d, arm, *more, B == 0)
    if "ps" in est:
        est["ps"].update(rows=np.flatnonzero(~bad), nrow=len(bad), arm=arm)
    boot = _bootstrap(info, d, treatment, levels, tt, method, psf, float(trim), censoring, augment, target, B, seed) if B else None
    if capped:
        if _caught(info.risk, d, times)[1]:                     # does the limit touch the requested times themselves?
            warn("cumulative incidence: at some of the requested times the incidences of the causes together passed 1 for some subjects and were limited to 1 (large hazard increments "
                 "where very few subjects are at risk); those estimates are not reliable")
        else:
            warn("cumulative incidence: the incidences of the causes together passed 1 for some subjects at late times of the plotted curve (after most of the follow-up, where very few "
                 "subjects are at risk) and were limited to 1; the risks at the requested times are not affected, the end of the curve is not reliable")
    risk, contrast, curve = _tables(est, boot, B, levels, times, tt, float(level))
    given = dict(treatment=treatment, times=times, cause=info.cause, method=method, ps_formula=psf, trim=float(trim), B=B, level=float(level), reference=levels[0], censoring=censoring,
                 augment=bool(augment), threads=int(threads), estimand=estimand, focal=target.name)
    record = Record("adjusted_risk", given, removed=int(np.count_nonzero(bad)), seed=seed, seed_from=None if not B else "generator" if isinstance(rng, np.random.Generator) else "user")
    call = [repr(treatment), f"times={times.tolist()}", *(f"{k}={v!r}" for k, v, same in (
        ("cause", info.cause, info.cause == 1), ("method", method, method == "gformula"), ("ps_formula", ps_formula, ps_formula is None), ("trim", float(trim), trim == 0),
        ("B", B, B == 200), ("rng", rng, not B or not isinstance(rng, int)), ("level", float(level), level == 0.95), ("reference", reference, reference is None),
        ("censoring", censoring, censoring is None), ("augment", augment, augment),
        ("estimand", estimand, estimand == "ATE"), ("focal", focal, focal is None)) if not same)]
    return AdjustedRisk(model_call=f"adjusted_risk(fit, data, {', '.join(call)})", settings=record, _record=record, fit=fit, treatment=treatment, levels=levels, times=times,
                        cause=info.cause, kind=info.kind, method=method, risk=risk, contrast=contrast, curve=curve, ps=est.get("ps"), B=B, ok=0 if boot is None else len(boot),
                        level=float(level), n=n, ps_formula=psf, estimand=estimand, focal=target.name)


adjusted_risk.MAX_CELLS = MAX_CELLS                 # the module and the function have one name: the limit is set on the function
