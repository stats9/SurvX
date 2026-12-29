"""The predicted risk and the outcome of a fitted model, as every evaluator needs them (.cv_predict, .cv_refuse, .sx_need_probability of
r/R/compare.R and the outcome part of r/R/assess.R)."""
import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._errors import InvalidInputError
from ._formula import _all_vars, sx_frame
from ._models import SurvXFit, own_cause
from ._reval import Env
from ._rlang import parse_expression
from ._rvalues import row_na
from .binjoint import BinRegJointFit
from .binreg import BinRegFit
from .cox import CoxFit
from .cure import CureFit, _Rows as Rows  # noqa: F401  (Rows: the data with some of the rows)
from .fg_path import SurvXFGPath
from .finegray import FineGrayFit
from .frailty import FrailtyFit
from .nonparametric import AJFit, KMFit
from .parametric import ParSurvFit
from .pseudo import PseudoGLMFit
from .results import SurvXTest
from .rforest import EVENTS, NAMES, SurvXForest

MODELS = (SurvXFit, SurvXFGPath, SurvXForest)
ROUNDING = 1e-8                              # a prediction this far outside [0, 1] is rounding error


def fixed_time(fit):
    """A model of the risk at chosen times, which gives no risk at another time."""
    return isinstance(fit, (BinRegFit, BinRegJointFit, PseudoGLMFit))


def risk_forest(fit, name=""):
    """A forest of numbers, classes or pseudo-values predicts no risk of an event over time."""
    if isinstance(fit, SurvXForest) and fit.family not in EVENTS:
        raise InvalidInputError(f"{name}a {NAMES[fit.family]} predicts no risk of an event over time; fit rforest() with Event(time, status) as the response and without pseudo_time")


def refuse(fit, cause):
    """Stops for an object that gives no risk of the event from the start of follow-up for each subject."""
    if isinstance(fit, SurvXTest):
        raise InvalidInputError("the function of this model did not return a fitted model but a plain list (as logrank_test() does)")
    if getattr(fit, "_landmark", None):
        raise InvalidInputError("a landmark model predicts from a landmark time, not from the start of follow-up, so it cannot be compared here; evaluate a landmark "
                                "supermodel with assess(fit, time = , status = , data = , landmark = )")
    risk_forest(fit)
    if getattr(fit, "_r_class", None) == "SurvXCausalForest":
        raise InvalidInputError("a causal forest predicts the effect of a treatment, not the risk of an event; compare regression models or rforest()")
    if isinstance(fit, (KMFit, AJFit)):
        raise InvalidInputError("km() and aj() give curves of groups, not a prediction for each subject; compare regression models")
    if isinstance(fit, PseudoGLMFit) and fit.type == "survival":
        pseudo_survival(fit)
    elif isinstance(fit, PseudoGLMFit) and fit.type != "cuminc":
        raise InvalidInputError(f'pseudo_glm(type = "{fit.type}") does not model the risk of an event; use type = "cuminc"')
    if isinstance(fit, (FineGrayFit, BinRegFit, PseudoGLMFit, SurvXFGPath)):
        own_cause(fit.cause, cause)
    if isinstance(fit, FrailtyFit) and fit.fg_cause is not None:
        own_cause(fit.fg_cause, cause)


def one_type(fit):
    """The model was fitted to one type of event (competing events, if any, were censored or left out)."""
    if isinstance(fit, MODELS):
        s = getattr(fit, "status", None)
        return s is not None and len(s) > 0 and not (np.asarray(s) > 1).any()
    return callable(getattr(fit, "predict_survival_function", None))                      # lifelines and scikit-survival have one type of event


def one_type_text(name):
    return (f"{name}: the model was fitted with one type of event, but the outcome has competing events. A risk that treats them as censored is too high as a cumulative incidence of the "
            "cause (Austin et al. 2016); use csc(), fg() or directcif() with every type of event in Event(time, status)")


def pseudo_survival(fit, pre=""):
    if not one_type(fit):
        raise InvalidInputError(f'{pre}pseudo_glm(type = "survival") models the survival free of any event; with competing events it does not give the risk of one cause: use type = "cuminc"')


BELOW_HALF = 0.499999      # an AUC of 0.5 (the same prediction for everybody) comes out as 0.5 up to rounding and is no wrong direction


def reversed_text(name, times, auc, upper):
    """An AUC whose whole interval is below 0.5: the predictions rank the subjects in the wrong direction. The usual reasons are survival probabilities given as
    risks and a status coded 1 = censored, 2 = event. None: not so."""
    auc, upper = np.asarray(auc, dtype=float), np.asarray(upper, dtype=float)
    j = np.flatnonzero(np.isfinite(upper) & (upper < BELOW_HALF))
    if not len(j):
        return None
    return (f"{name}: the AUC at time {', '.join(fmt.format_real(np.asarray(times, dtype=float)[j]))} is {', '.join(f'{v:.3f}' for v in auc[j])}, with its whole interval below 0.5: the subjects "
            "with the event have LOWER predicted risks than the others. Check that the predictions are risks and not survival probabilities (then give 1 - survival), and that status is coded "
            "0 = censored, 1, 2, ... = the causes")


def predicted_risk(fit, newdata, times, cause):
    """The probability of the event (of the cause) by each time, one row per subject; newdata None: the subjects of the fit."""
    refuse(fit, cause)
    times = np.atleast_1d(np.asarray(times, dtype=np.float64))
    if isinstance(fit, (CoxFit, ParSurvFit, CureFit, FrailtyFit)):
        return np.asarray(_ew.ew(_ew.COMPLEMENT, np.asarray(fit.predict(newdata, times=times, type="survival")))).reshape(-1, len(times))
    r = np.asarray(fit.predict(newdata, times=times, cause=cause), dtype=np.float64)
    r = r.reshape(-1, len(times))
    v = r[np.isfinite(r)]
    if len(v):
        low, high = _core.reduce(_core.MIN, v), _core.reduce(_core.MAX, v)
        if low < -ROUNDING or high > 1 + ROUNDING:
            raise InvalidInputError("predict() of this model gives values outside [0, 1], which are not probabilities of the event")
        if isinstance(fit, PseudoGLMFit) and (low < 0 or high > 1):
            raise InvalidInputError(f'the pseudo-observation model with link "{fit.link}" predicts values outside [0, 1], which are not probabilities; '
                                    'refit it with link = "logit", "cloglog" or "log"')
    if isinstance(fit, PseudoGLMFit) and fit.type == "survival":                 # one type of event: the risk is one minus the survival
        return np.asarray(_ew.ew(_ew.COMPLEMENT, r.reshape(-1))).reshape(r.shape)
    return r


def used_variables(fit, response=True):
    """The names of the variables that the model reads from its data: outcome (without it for response False), covariates, strata, offsets."""
    texts = [*(getattr(fit, "strata_vars", None) or ()), *(getattr(fit, "offset_terms", None) or ())]
    if isinstance(fit, BinRegJointFit):
        texts += [f"`{fit.exposure}`", *([] if fit.modifiers is None else [fit.modifiers])]
    nodes = [*fit.terms.variables[0 if response else 1:], *map(parse_expression, texts)]              # the names of the terms carry no backticks and cannot be parsed again
    return list(dict.fromkeys(v for node in nodes for v in _all_vars(node)))


def complete(fits, data, response=True):
    """True for the rows of the data without a missing value in a variable of any of the models."""
    env = Env(data, train=False)
    names = [v for f in fits for v in used_variables(f, response) if v in env.names]
    bad = None
    for v in dict.fromkeys(names):
        na = np.asarray(row_na(env.get(v)), dtype=bool)
        bad = na if bad is None else bad | na
    if bad is None and not response:                              # no covariate of the models is a column of the data
        return None
    if bad is None:
        raise InvalidInputError("data holds none of the variables of the model")
    return ~bad


def refuse_entry(fn, entry):
    """The measures of performance follow every subject from time 0: delayed entry is named, never silently left out."""
    if entry is not None and len(entry) and _core.reduce(_core.MAX, entry) > 0:
        raise InvalidInputError(f"{fn}(): the data have delayed entry, which these measures from time 0 cannot take into account; use assess(model, data = , landmark = s) "
                                '(measures = "cindex" for concordance) or roc_curve(definition = "incident")')


def refuse_interval(fn, fit):
    """Interval-censored outcomes have no exact times to rank or to weight."""
    if fit.terms.var_names[0].startswith("Interval("):
        raise InvalidInputError(f"{fn}(): the model was fitted to interval-censored times; this measure needs exact or right-censored times, given as time and status "
                                "with the predicted risks as numbers")


def outcome(fn, fit, data, entry_ok=False):
    """Time and status of the subjects of the data by the left-hand side of the formula of the model. entry_ok: delayed entry is dealt with by the caller."""
    refuse_interval(fn, fit)
    f = sx_frame(f"{fit.terms.var_names[0]} ~ 1", data, entry_ok=True, what=f"{fn}()")
    if not entry_ok:
        refuse_entry(fn, f.entry)
    return f.time, f.status
