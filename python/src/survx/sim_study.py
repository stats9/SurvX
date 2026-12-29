"""Simulation studies: expand_scenarios() and sim_study() (r/R/simulate_study.R). The performance measures and the seeds of the replicates are computed by the core
(survcore/simulate_study.hpp); this module runs the scenarios and lays out the results."""
import inspect
import itertools
import json
import math
import numbers
import os
import pickle
import sys
import time
import warnings

import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check, warn
from ._lib import lib
from ._plot._figure import MARKERS, figure
from ._references import TOPICS
from ._result import Result
from ._rng import resolve_seed
from ._rvalues import Char, Factor, column_names, is_data
from ._settings import Record
from ._sim_spec import cause_list, design, ew, finite, listed, stop, vec, whole
from .results import Columns, NamedVector, Table
from .sim_describe import source

FITS = ("cox", "fg", "csc", "parsurv", "directcif", "cure", "turnbull", "km", "aj", "cifreg_binom", "pseudo_glm", "rmst", "logrank_test", "gray_test")
TARGETS = ("coef", "survival", "cif", "rmst", "test", "loglik")
NA = math.nan
ROW = ("scenario", "method", "rep", "target", "term", "estimate", "se", "lower", "upper", "p", "truth", "null", "converged", "seconds", "error")
NUMBERS = ROW[5:12]
MEASURES = ("nsim", "mean_estimate", "n_truth", "bias", "bias_mcse", "relative_bias", "relative_bias_mcse", "empirical_se", "empirical_se_mcse", "mse", "mse_mcse", "rmse", "rmse_mcse",
            "mean_model_se", "mean_model_se_mcse", "model_se_error_pct", "model_se_error_pct_mcse", "coverage", "coverage_mcse", "be_coverage", "be_coverage_mcse", "rejection",
            "rejection_mcse", "n_interval", "n_p", "n_se", "truth")
WHOLE = ("nsim", "n_truth", "n_interval", "n_p", "n_se")


# ---------------------------------------------------------------------------------------------- scenarios and methods
class Scenarios(dict):
    """The scenarios made by :func:`expand_scenarios`: a dict from their names to the arguments of :func:`sim_surv`; ``factors`` holds the varying values, one row per scenario."""

    def __init__(self, items=(), factors=None):
        super().__init__(items)
        self.factors = factors

    def __reduce__(self):
        return Scenarios, (dict(self), self.factors)


def _is_dict(v):
    return isinstance(v, dict) and all(isinstance(k, str) and k for k in v)


def _label(name, value, i):
    if name:
        return str(name)
    if isinstance(value, str):
        return value
    if isinstance(value, (bool, np.bool_)):
        return str(bool(value))
    if isinstance(value, numbers.Real):
        return fmt.format_real([float(value)])[0]
    return f"#{i}"


@public()
def expand_scenarios(fixed=None, build=None, **varying):
    """The scenarios of a simulation study from the combinations of factors.

    Builds one dict of arguments of :func:`sim_surv` for every combination of the stated alternatives.

    Use it when a study varies several factors, such as sample size, effect and censoring.

    Use something else when the scenarios are few: write them as a dict.

    Parameters
    ----------
    fixed : dict, optional
        Arguments of :func:`sim_surv` added to every scenario.
    build : callable, optional
        A function of the varying values that returns the arguments of :func:`sim_surv`; without it the names of the factors are taken as those arguments.
    **varying
        The factors: a list of alternatives for each, or a dict whose keys label the alternatives. A single dict that is itself an alternative must stand in a list.

    Returns
    -------
    Scenarios
        A dict from the names of the scenarios to their arguments; ``factors`` holds the values of the factors, one row per scenario.

    Notes
    -----
    Messages and common problems. "build must return a dict": return the arguments of :func:`sim_surv` by name.

    References
    ----------
    Morris TP, White IR, Crowther MJ (2019) Using simulation studies to evaluate statistical methods. Statistics in Medicine 38:2074-2102.

    All references: ``sx_references("expand_scenarios")``.

    See Also
    --------
    sim_study

    Examples
    --------
    >>> import survx
    >>> list(survx.expand_scenarios(n=[100, 500], tau=[5, 10]))
    ['n=100, tau=5', 'n=500, tau=5', 'n=100, tau=10', 'n=500, tau=10']
    """
    if not varying:
        stop("expand_scenarios() needs named arguments, each a list of alternatives, for example expand_scenarios(n=[200, 500])")
    if fixed is not None and not _is_dict(fixed):
        raise InvalidTypeError("fixed must be a dict of arguments of sim_surv()")
    if build is not None and not callable(build):
        raise InvalidTypeError("build must be a function of the varying arguments that returns the arguments of sim_surv()")
    alternatives, labels = {}, {}
    for k, v in varying.items():
        if isinstance(v, dict):
            names, values = list(v), list(v.values())
        else:
            values = [v] if isinstance(v, str) or callable(v) or not hasattr(v, "__iter__") else [x.item() if isinstance(x, np.generic) else x for x in v]
            names = [None] * len(values)
        if not values:
            stop("every argument of expand_scenarios() needs at least one alternative")
        alternatives[k], labels[k] = values, [_label(a, b, i) for i, (a, b) in enumerate(zip(names, values), 1)]
    grid = np.array([k[::-1] for k in itertools.product(*(range(len(v)) for v in reversed(alternatives.values())))])                      # the first argument varies fastest
    out = {}
    for row in grid:
        value = {k: alternatives[k][i] for k, i in zip(alternatives, row)}
        one = value if build is None else build(**value)
        if not _is_dict(one) or not one:
            raise InvalidTypeError("build must return a dict of arguments of sim_surv()")
        name = ", ".join(f"{k}={labels[k][i]}" for k, i in zip(alternatives, row))
        if name in out:
            stop(f"two alternatives have the same name ({name}); give their names in a dict")
        out[name] = {**one, **{k: v for k, v in (fixed or {}).items() if k not in one}}
    factors = Columns({k: Factor(grid[:, j].astype(np.int32), tuple(labels[k])) for j, k in enumerate(alternatives)}, len(grid))
    return Scenarios(out, factors)


def _scenarios(s):
    if hasattr(s, "columns") and hasattr(s, "iloc"):
        cols = {str(k): list(s[k]) for k in s.columns}
        s = [{k: v[i].item() if isinstance(v[i], np.generic) else v[i] for k, v in cols.items()} for i in range(len(s))]
    elif isinstance(s, dict) and s.get("causes") is not None:
        s = [s]
    named = isinstance(s, dict)
    ok = isinstance(s, (dict, list, tuple)) and len(s) and all(_is_dict(z) and z.get("causes") is not None for z in (s.values() if named else s))
    if not ok:
        raise InvalidTypeError("scenarios must be a dict (or list) of dicts of arguments of sim_surv(), each with causes, the result of expand_scenarios(), or one such dict")
    s = {(str(k) if k else f"scenario {i}") if named else f"scenario {i}": dict(z) for i, (k, z) in enumerate(s.items() if named else enumerate(s), 1)}
    if any("rng" in z or "seed" in z for z in s.values()):
        stop("a scenario must not set rng: sim_study() gives every replicate its own seed")
    return s


def _gives(method):
    """The targets that a method of the package can give; type of pseudo_glm() decides which measure it models."""
    kind = method["fit"]
    if kind in ("logrank_test", "gray_test"):
        return ["test"]
    return [*(["coef"] if kind not in ("km", "aj", "turnbull", "rmst") else []), *(["loglik"] if kind not in ("km", "aj", "rmst", "cifreg_binom", "pseudo_glm") else []),
            *(["survival"] if kind in ("cox", "parsurv", "cure", "km", "turnbull") else []), *(["cif"] if kind in ("fg", "csc", "directcif", "aj", "cifreg_binom") else []),
            *(["rmst"] if kind in ("rmst", "parsurv") else []),
            *([{"cuminc": "cif", "survival": "survival", "rmst": "rmst"}.get(method.get("type", "cuminc"), "none")] if kind == "pseudo_glm" else [])]


def _check_targets(methods, targets):
    """Before the first replicate: a method that gives none of the targets, and a target that no method gives, have no rows in the tables: said in a warning; a study without any
    result stops."""
    own = {k: m for k, m in methods.items() if not callable(m)}
    if any(callable(t) for t in targets) or not own:
        return
    quoted = lambda v: ", ".join(f'"{t}"' for t in v if t != "none")
    none = [k for k, m in own.items() if not set(targets) & set(_gives(m))]
    said = []
    for k in none:
        m = own[k]
        kind = f', type = "{m["type"]}"' if m["fit"] == "pseudo_glm" and m.get("type") is not None else ""
        said.append(f"method '{k}' ({m['fit']}(){kind}) gives {quoted(_gives(m))}")
    if len(none) == len(methods):
        stop(f"no method gives any of the targets asked ({quoted(targets)}): {'; '.join(said)}. Name another target, or give a function of (fit, truth) as a target")
    if none:
        warn(f"the tables have no rows of {'; '.join(said)}, not the targets asked ({quoted(targets)})")
    lost = [t for t in targets if not any(t in _gives(m) for m in own.values())]
    if lost and len(own) == len(methods):
        warn(f"no method gives the target {quoted(lost)}: the tables have no rows of it")


def _fixed_times(fitted, known, kind, arg, truth):
    """The positions, among the times of the truth, of the times at which a model of fixed times was fitted (cifreg_binom(), pseudo_glm())."""
    at = np.flatnonzero(np.isin(known, fitted))
    if not len(at):
        say = lambda v: ", ".join(fmt.format_real(np.atleast_1d(v), trim=True))
        stop(f'method "{kind}" is a model of the time{"s" if np.size(fitted) > 1 else ""} {say(fitted)} only, and the truth of the scenario is known at {say(known)}: give {arg} of the method '
             f"and {truth} of the scenario (or of sim_study()) a time in common")
    return at


def _methods(m):
    if callable(m):
        m = {"method": m}
    if isinstance(m, dict) and m.get("fit") is not None and not isinstance(m["fit"], dict) and not callable(m["fit"]):
        m = [m]
    if not isinstance(m, (dict, list, tuple)) or not len(m):
        raise InvalidTypeError("methods must be a dict, each element dict(fit=\"cox\", formula=...) or a function of the data")
    out = {}
    for i, (k, z) in enumerate(m.items() if isinstance(m, dict) else ((None, v) for v in m), 1):
        if not callable(z) and not (_is_dict(z) and isinstance(z.get("fit"), str) and z["fit"] in FITS):
            stop(f"method {i}: give a function of the data, or a dict with fit = one of " + ", ".join(f'"{v}"' for v in FITS))
        k = str(k) if k else f"method {i}" if callable(z) else z["fit"]
        if k in out:
            stop("the names of methods must be distinct")
        out[k] = z if callable(z) else dict(z)
        if not callable(z):
            known = inspect.signature(getattr(_package(), z["fit"])).parameters
            bad = [a for a in z if a != "fit" and a not in known]
            if bad:
                stop(f"method \"{k}\": {z['fit']}() has no argument {listed(bad)}")
    return out


def _package():
    return sys.modules[__package__]


# ---------------------------------------------------------------------------------------------- the truth
def _named(v):
    if isinstance(v, NamedVector):
        v = dict(zip(v.names, v.values))
    return isinstance(v, dict) and bool(v) and all(isinstance(k, str) and k for k in v) and all(
        isinstance(x, numbers.Real) and not isinstance(x, (bool, np.bool_)) and not math.isnan(x) for x in v.values())


def _check_truth(truth):
    if truth is None or callable(truth) or _named(truth):
        return
    if isinstance(truth, dict) and truth and all(callable(z) or _named(z) for z in truth.values()):
        return
    raise InvalidTypeError("truth must be a dict from terms to numbers, a dict of such dicts by scenario name, a function of the sim_surv() result, or None")


def _pairs(v):
    return {} if v is None else dict(zip(v.names, v.values)) if isinstance(v, NamedVector) else dict(v)


def _user_truth(truth, sim, scenario):
    if truth is None:
        return {}
    if not callable(truth) and not _named(truth):
        truth = truth.get(scenario)
    if callable(truth):
        truth = truth(sim)
        if truth is not None and not _named(truth):
            raise InvalidTypeError("the function given as truth must return a dict from terms to numbers")
    return _pairs(truth)


def _coef_truth(sim, method, k):
    """The coefficients of cause k of the generator when they are the truth for the fitted model; None when the model is on another scale, so that no number is compared with a
    quantity it does not estimate."""
    a = sim.settings["spec"]
    causes = cause_list(a.causes)[0]
    if k > len(causes):
        return {}
    c = causes[k - 1]
    if c.get("formula") is None or c.get("coef") is None or c.get("tt") is not None or c.get("anc") is not None or a.cure is not None or a.frailty is not None:
        return {}
    default = lambda b: "AFT" if b in ("lognormal", "loglogistic", "gengamma") else "PH"
    base = c.get("baseline") or "weibull"
    scale, fit, own = c.get("scale") or default(base), method["fit"], method.get("baseline")
    semi = fit == "cox" or (fit == "csc" and own in (None, "cox"))
    if semi:
        ok = scale == "PH"
    elif fit == "fg":
        ok = scale == "subdistribution" and k == 1
    elif fit in ("parsurv", "csc"):
        own = own or "weibull"
        ok = isinstance(own, str) and own == base and (method.get("scale") or default(own)) == scale
    else:
        ok = False
    if not ok:
        return {}
    if isinstance(c["coef"], (dict, NamedVector)):
        return _pairs(c["coef"])
    b = np.atleast_1d(vec(c["coef"]))
    names = design(c["formula"], Columns(sim.data, sim.data.nrow), sim.data.nrow, "the truth").names
    return dict(zip(names, map(float, b))) if len(names) == len(b) else {}


# ---------------------------------------------------------------------------------------------- one replicate
def _numbers(v, n, what):
    a = np.full(1, NA) if v is None else np.atleast_1d(np.asarray(v, dtype=np.float64)).reshape(-1)
    if len(a) not in (1, n):
        raise InvalidInputError(f"{len(a)} values of {what} for {n} estimate{'s' if n > 1 else ''}")
    return [float(x) for x in a] * (n if len(a) == 1 else 1)


def _rows(target, term, estimate, se=None, lower=None, upper=None, p=None, truth=None, null=None):
    n = len(term)
    cols = [_numbers(v, n, k) for k, v in zip(NUMBERS, (estimate, se, lower, upper, p, truth, null))]
    target = [str(target)] * n if isinstance(target, str) else [str(t) for t in target]
    return [(target[i], str(term[i]), *(c[i] for c in cols)) for i in range(n)]


FIELDS = {"term", "estimate", "se", "lower", "upper", "p", "truth", "null", "target", "converged"}


def _from_user(r, target, user):
    """The result of a user method or target: a dict or table with term, estimate and optionally se, lower, upper, p, truth, null; or numbers by term."""
    if r is None:
        return []
    if isinstance(r, NamedVector):
        r = {"term": r.names, "estimate": r.values}
    elif hasattr(r, "columns") and hasattr(r, "shape"):
        r = {str(k): np.asarray(r[k]) for k in r.columns}
    elif isinstance(r, Table):
        r = r.to_dict()
    elif not isinstance(r, dict):
        r = {"estimate": r}
    elif not FIELDS & set(r):
        r = {"term": list(r), "estimate": list(r.values())}
    est, term = r.get("estimate"), r.get("term")
    if isinstance(est, (dict, NamedVector)):
        term = list(_pairs(est)) if term is None else term
        est = list(_pairs(est).values())
    try:
        est = None if est is None else np.atleast_1d(np.asarray(est, dtype=np.float64)).reshape(-1)
    except (TypeError, ValueError):
        raise InvalidTypeError("a function of the study must return numbers: a dict with term, estimate and optionally se, lower, upper, p, truth, null and converged, or a dict from terms to "
                               "numbers") from None
    if term is None:
        term = ["test"] if est is None else ["estimate"] if len(est) == 1 else [f"estimate {i}" for i in range(1, len(est) + 1)]
    term = [term] if isinstance(term, str) else [str(t) for t in term]
    truth = r.get("truth")
    if truth is None and user:
        truth = [user.get(t, NA) for t in term]
    if est is not None and len(est) not in (1, len(term)):
        raise InvalidInputError(f"{len(est)} estimates for {len(term)} terms")
    own = r.get("target")
    return _rows(target if own is None else own if isinstance(own, str) else list(own), term, est, r.get("se"), r.get("lower"), r.get("upper"), r.get("p"), truth, r.get("null"))


def _extract(fit, method, targets, sim, cause, user):
    """The estimates of one fitted object for the requested targets."""
    tr, kind, out = sim.truth, method["fit"], []
    parametric = kind == "csc" and method.get("baseline") not in (None, "cox")
    if kind in ("fg", "cifreg_binom", "pseudo_glm") and getattr(fit, "cause", None) is not None:
        cause = int(fit.cause)                                            # a model of one cause is compared with the truth of its own cause

    def pick(term, default):
        return [user.get(t, default.get(t, NA)) for t in term]
    for target in targets:
        if callable(target):
            out += _from_user(target(fit, tr), "user", user)
        elif kind in ("logrank_test", "gray_test"):
            if target == "test":
                out += _rows("test", [kind], fit.statistic, p=fit.p_value)
        elif target == "loglik":
            try:
                v = float(fit.logLik())
            except (SurvXError, AttributeError, TypeError):
                v = NA
            out += _rows("loglik", ["loglik"], v)
        elif target == "coef":
            if kind not in ("km", "aj", "turnbull", "rmst"):
                if kind == "csc":
                    m = list(fit.models.values())[cause - 1]
                    b, v = m.coefficients, m.vcov
                    v = v() if callable(v) else v
                else:
                    b, v = fit.coef(), fit.vcov()
                names = list(b.names)
                if names:
                    se = ew(_ew.SQRT, np.asarray(v, dtype=np.float64)[np.arange(len(names)), np.arange(len(names))])
                    null = [NA if t == "(Intercept)" or t.startswith("log(") else 0.0 for t in names]                  # no test of a baseline parameter
                    out += _rows("coef", names, np.asarray(b.values), se=se, truth=pick(names, _coef_truth(sim, method, cause)), null=null)
        elif target != "test":
            if tr.get("times") is None:
                stop(f'target "{target}" needs the truth of the scenario: give times (and keep truth = True)')
            times, at = tr["times"], tr["at"] if tr["at"] else None
            nr, gives = len(tr["survival"]), target in _gives(method)
            if target == "cif" and gives and cause > np.shape(tr["cif"])[2]:
                stop(f'target "cif": the scenario has no cause {cause}')
            if target == "rmst" and gives:
                tau = tr["tau_rmst"]
                term = [f"row {i}, tau={fmt.format_real([tau])[0]}" for i in range(nr)]
                truth = pick(term, dict(zip(term, map(float, tr["rmst"]))))
                if kind == "rmst":
                    if nr != 1:
                        stop('method "rmst" has no covariates: the truth must have one row')
                    if ew(_ew.SUB, method["tau"], tau) > 1e-8 or ew(_ew.SUB, tau, method["tau"]) > 1e-8:
                        stop(f'method "rmst": tau must equal the tau of the truth of the scenario ({fmt.format_real([tau])[0]})')
                    out += _rows("rmst", term, fit["rmst"], se=fit["se"], truth=truth)
                elif kind == "pseudo_glm":
                    _fixed_times(fit.times, np.atleast_1d(tau), kind, "times", "tau_rmst")
                    out += _rows("rmst", term, _flat(fit.predict(at, times=tau), nr), truth=truth)
                else:
                    out += _rows("rmst", term, _flat(fit.predict(at, times=tau, type="rmst"), nr), truth=truth)
            elif gives:
                M = tr["survival"] if target == "survival" else tr["cif"][:, :, cause - 1]
                joint = kind == "cifreg_binom" and method.get("exposure") is not None
                if kind in ("cifreg_binom", "pseudo_glm"):
                    own = _fixed_times(fit.horizon if kind == "cifreg_binom" and not joint else fit.times, np.asarray(times), kind, "times" if kind == "pseudo_glm" else "time", "times")
                    M, times = np.asarray(M).reshape(nr, -1)[:, own], np.asarray(times)[own]
                when = fmt.format_real(times, trim=True)
                term = [("" if target == "survival" else f"cause {cause}, ") + f"row {i}, t={t}" for t in when for i in range(nr)]
                se = lower = upper = None
                if kind in ("km", "aj", "turnbull"):
                    if nr != 1:
                        stop(f'method "{kind}" has no covariates: the truth must have one row (give truth_at of one row, or a scenario without covariates)')
                    p = fit.predict(times)
                    if len(set(map(str, p["group"]))) > 1:
                        stop(f'method "{kind}" must be fitted without groups (formula ... ~ 1) to be compared with the truth')
                    col = [f"{k}.{cause}" for k in ("cif", "se", "lower", "upper")] if kind == "aj" else ["surv" if "surv" in p else "survival", "se", "lower", "upper"]
                    est, se, lower, upper = (p[k] if k in p else None for k in col)
                else:
                    how = {} if kind in ("fg", "pseudo_glm") or kind == "cifreg_binom" and not joint else {"type": "survival"} if target == "survival" else \
                        {"cause": cause, "se": True} if kind == "directcif" or parametric or joint else {"cause": cause}
                    est = fit.predict(at, times=times, **how)
                    if isinstance(est, dict):                             # directcif(): cif, se; parametric csc(): est, se, lower, upper
                        se, lower, upper = (_flat(est[k], nr) if k in est else None for k in ("se", "lower", "upper"))
                        est = est["est"] if "est" in est else est["cif"]
                    est = _flat(est, nr)
                out += _rows(target, term, est, se=se, lower=lower, upper=upper, truth=pick(term, dict(zip(term, _flat(M, nr)))))
    return out


def _flat(v, nr):
    """Predictions with one row per covariate row, time after time; without covariates every row of the prediction is the same."""
    a = np.atleast_1d(np.asarray(v, dtype=np.float64))
    a = a.reshape(nr, -1) if a.ndim == 1 else a[:nr]
    return a.reshape(-1, order="F")


def _interval(formula):
    return isinstance(formula, str) and "Interval" in formula.split("~")[0]


def _fit(method, data, level, cause, seed):
    if callable(method):
        return method(data)
    args, kind = {k: v for k, v in method.items() if k != "fit"}, method["fit"]
    f = args.get("formula")
    if "time" not in data and not _interval(f):
        stop(f'method "{kind}" needs a column time, and the data of this scenario have none (interval-censored data have left and right); fit them with turnbull() or parsurv() on '
             '"Interval(left, right) ~ ...", or give a function of the data')
    if _interval(f) and not {"left", "right"} <= set(data):
        stop(f'method "{kind}" is fitted to interval-censored data (columns left and right), and the data of this scenario are not; use "Event(time, status) ~ ..." or give the scenario '
             "interval = dict(visits=...)")
    fn = getattr(_package(), kind)
    if kind in ("rmst", "logrank_test", "gray_test"):
        own = (np.asarray(data["status"]) == cause).astype(np.int32)
        if kind == "rmst":
            if args.get("tau") is None:
                stop('method "rmst" needs tau')
            return fn(data["time"], own, args["tau"])
        if args.get("group") is None:
            stop(f'method "{kind}" needs group, the name of a column of the data')
        for k in ("group", "strata"):
            if args.get(k) is not None:
                if not isinstance(args[k], str) or args[k] not in data:
                    stop(f'method "{kind}": {k} must be the name of a column of the data')
                args[k] = data[args[k]]
        if kind == "gray_test":
            args["cause"] = cause
        return fn(data["time"], own if kind == "logrank_test" else data["status"], **args)
    if f is None:
        stop(f'method "{kind}" needs formula')
    one_cause = kind in ("fg", "directcif") or kind == "cifreg_binom" and args.get("exposure") is None or kind == "pseudo_glm" and args.get("type", "cuminc") in ("cuminc", "rmtl")
    if one_cause and args.get("cause") is None:
        args["cause"] = cause
    if kind in ("km", "aj"):
        args["level"] = level
    if "rng" in inspect.signature(fn).parameters and args.get("rng") is None:                     # resampling inside a method: numbers of their own for every replicate
        args["rng"] = seed
    return fn(data=data, **args)


def _one(task, study):
    """One replicate of one scenario: one row per method, target and term (a failed method is a row with its message)."""
    from .simulate import sim_surv
    scenarios, methods, targets, times, truth_at, truth, cause, level, on_error = study
    name, rep, seed = task
    args = dict(scenarios[name])
    if times is not None and args.get("times") is None:
        args["times"] = times
    if truth_at is not None and args.get("truth_at") is None:
        args["truth_at"] = truth_at

    def fail(e):
        if on_error == "stop":
            raise SurvXError(f"scenario '{name}', replicate {rep}: {e}") from e
        return str(e) or type(e).__name__

    def rows(method, r, converged, seconds, error):
        return [(name, method, rep, *v, converged, seconds, error) for v in r or [("none", None, *[NA] * 7)]]
    out = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            sim = sim_surv(**args, rng=seed)
        except Exception as e:                                     # noqa: BLE001 - every failure of a scenario is a result of the study
            text = "sim_surv(): " + fail(e)
            return [r for m in methods for r in rows(m, None, False, NA, text)]
        for m, method in methods.items():
            started, seconds = time.perf_counter(), NA
            try:
                fit = _fit(method, sim.data, level, cause, _core.stream(seed, 60000))
                seconds = float(ew(_ew.SUB, time.perf_counter(), started))
                user = _user_truth(truth, sim, name)
                if callable(method):
                    c = fit.get("converged") if isinstance(fit, dict) else None
                    r, converged = _from_user(fit, "user", user), True if c is None else bool(c)
                else:
                    c = getattr(fit, "converged", None)
                    r, converged = _extract(fit, method, targets, sim, cause, user), True if c is None or callable(c) else bool(np.all(np.asarray(c)))
                out += rows(m, r, converged, seconds, None)
            except Exception as e:                                 # noqa: BLE001 - see above
                out += rows(m, None, False, seconds, fail(e))
    return out


# ---------------------------------------------------------------------------------------------- the study
_STUDY = None


def _start(study):
    global _STUDY
    _STUDY = pickle.loads(study)


def _work(task):
    return _one(task, _STUDY)


def _identity(v):
    """The content of an argument as plain text and numbers: equal for the same study."""
    if v is None or isinstance(v, (bool, int, float, str)):
        return v
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, (Char, Factor)):
        return [type(v).__name__, repr(v.__dict__ if hasattr(v, "__dict__") else v)]
    if isinstance(v, NamedVector):
        return _identity(_pairs(v))
    if isinstance(v, dict):
        return {str(k): _identity(x) for k, x in v.items()}
    if hasattr(v, "columns") and hasattr(v, "shape"):
        return {str(k): _identity(list(v[k])) for k in v.columns}
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, (list, tuple)):
        return [_identity(x) for x in v]
    if callable(v) and hasattr(v, "__code__"):
        return source(v)
    if hasattr(v, "__dict__"):
        return [type(v).__name__, _identity(vars(v))]
    return repr(v)


def _saved(file):
    try:
        with open(file, encoding="utf-8") as f:
            saved = json.load(f)
        if saved["kind"] != "survx.sim_study":
            raise KeyError
        saved["results"] = [tuple(r) for r in saved["results"]]
        return saved
    except (OSError, ValueError, KeyError, TypeError):
        raise InvalidInputError(f"file exists and is not a result file of sim_study(): {file}") from None


@public(on_error=("record", "stop"))
def sim_study(scenarios, methods, nrep, targets="coef", times=None, truth_at=None, truth=None, cause=1, alpha=0.05, level=0.95, rng=None, workers=1, progress=False, file=None,
              on_error="record"):
    """Run a simulation study: scenarios of :func:`sim_surv` against estimation methods.

    Generates data for every scenario and replicate, applies every method to them and compares the estimates with the truth of the generator. The performance measures and their Monte Carlo
    standard errors are those of Morris, White and Crowther (2019, Table 6).

    Use it when the bias, precision, coverage, error rate, power or run time of estimators or tests is wanted under data whose truth is known.

    Use something else when one data set is wanted (:func:`sim_surv`), a description of how it was made (:func:`sim_describe`), new outcomes from a fitted model (its method ``simulate()``) or
    the sample size of a trial by formula (:func:`sample_size_surv`).

    Parameters
    ----------
    scenarios : dict, list or data frame
        The data-generating mechanisms: a dict (or list) of dicts of arguments of :func:`sim_surv`, each with ``causes``, the result of :func:`expand_scenarios`, a data frame with one row per
        scenario, or one dict of arguments. ``rng`` must not be set in a scenario.
    methods : dict
        From the names of the methods to a dict with ``fit``, the name of a function of the package ("cox", "fg", "csc", "parsurv", "directcif", "cure", "turnbull", "km", "aj",
        "cifreg_binom", "pseudo_glm", "rmst", "logrank_test", "gray_test"), and its arguments (tests: ``group`` and ``strata`` name columns of the data); or to a function of the data that
        returns a dict with ``term``, ``estimate`` and optionally ``se``, ``lower``, ``upper``, ``p``, ``truth``, ``null`` and ``converged``, or a dict from terms to estimates.
    nrep : int
        The number of replicates per scenario.
    targets : str, callable or list of these
        What is compared: "coef" (coefficients with standard errors; of the cause `cause` for ``csc``), "survival", "cif" (at the times and covariate rows of the truth), "rmst"
        (``parsurv`` and ``rmst``), "test" and "loglik", or functions of the fit and the truth that return what a user method returns. A target that a method does not estimate is left out for
        it, with a warning when the method gives none of the targets or no method gives the target; a study in which no method gives any target stops before it starts. The argument does not
        act on user methods.
    times, truth_at : optional
        The times and covariate rows of the truth, given to every scenario that does not set its own.
    truth : dict or callable, optional
        The true values of coefficients or user terms: a dict from terms to numbers, a dict of such dicts by scenario name, or a function of the :func:`sim_surv` result. By default the truth of
        a coefficient is that of the generator when the fitted model is on the same scale (proportional cause-specific hazards for ``cox`` and ``csc``; proportional subdistribution hazard for
        ``fg``; the same family and scale for ``parsurv``), without time-varying effects, frailty or cure; otherwise it is missing and no bias is reported.
    cause : int
        The cause of interest of competing-risks methods and targets.
    alpha : float
        The level at which a p-value counts as a rejection.
    level : float
        The level of the intervals.
    rng : int or numpy.random.Generator
        Required, except when `file` holds a study to be continued. The seed of replicate b depends on this number and on b only, so that all scenarios use the same random numbers and a study
        can be extended by a larger `nrep`. The same whole number gives the replicates of the R package with ``rng = "core"``.
    workers : int
        The number of parallel processes. Functions of a scenario or a method must then come from a module that can be imported (no lambda), and a script must call ``sim_study()`` below
        ``if __name__ == "__main__":``.
    progress : bool
        Report the number of replicates run.
    file : str or path, optional
        A file (JSON) in which the results are saved as the study runs. A later call with the same study continues from it.
    on_error : {"record", "stop"}
        A failed fit is a row with its message, or stops the study.

    Returns
    -------
    SurvXSimStudy
        ``results`` (one row per scenario, method, replicate, target and term), ``measures`` (one row per scenario, method, target and term: ``nsim``, ``mean_estimate``, ``bias``,
        ``relative_bias``, ``empirical_se``, ``mse``, ``rmse``, ``mean_model_se``, ``model_se_error_pct``, ``coverage``, ``be_coverage`` (bias-eliminated), ``rejection``, each with its
        ``_mcse``, and ``failures``, ``converged``, ``time_mean``, ``time_min`` in seconds) and ``settings``. ``summary()`` gives the measures, with the messages of failures in
        ``attrs["failures"]``; ``to_frame()`` the replicates; ``plot(type)`` draws "bias", "coverage", "rejection" or "time".

    Notes
    -----
    Interpreting the result. ``bias`` is the mean of estimate minus truth on the scale of the term (a coefficient on the log scale, a probability for survival). A bias smaller than about two
    Monte Carlo standard errors (``bias_mcse``) is not distinguishable from zero with this number of replicates. ``coverage`` 0.95 with ``coverage_mcse`` 0.007 (1000 replicates) agrees with
    95% intervals. ``rejection`` is the type I error when the truth is the null hypothesis and the power otherwise. In the figures the bars are 95% Monte Carlo intervals and the dashed line is
    zero bias, the nominal coverage or the level of the test.

    Messages and common problems. "a scenario must not set rng": remove it. 'target "cif" needs the truth of the scenario': give `times`. 'method "km" has no covariates': give a truth of one
    row (`truth_at`). "file holds the results of another study": the scenarios, methods, targets or `rng` changed.

    Works with. The data of :func:`sim_surv` and the models named under `methods`. Intervals of curves are those of ``km`` and ``aj``, the limits that parametric ``csc`` returns and the Wald
    intervals of the standard errors of ``directcif``; for ``cox``, ``parsurv``, ``cure``, ``fg`` and semiparametric ``csc`` no coverage of curves is reported (a user method can return
    ``lower`` and ``upper``). ``cifreg_binom`` and ``pseudo_glm`` are models of chosen times: "cif" (for ``pseudo_glm`` the measure of its ``type``) is compared with the truth at the
    times of the fit that are also in ``times``; ``cifreg_binom`` with ``exposure`` has standard errors and coverage. A model of one cause is compared with the truth of its own cause. A method that resamples gets random numbers of its own for every replicate unless it states ``rng``.

    Validation. The replicates and measures equal those of the R package, whose measures agree with ``rsimsum::simsum()`` on the same replicates to 1e-10. Run times are not part of that
    comparison.

    References
    ----------
    Morris TP, White IR, Crowther MJ (2019) Using simulation studies to evaluate statistical methods. Statistics in Medicine 38:2074-2102.

    All references: ``sx_references("sim_study")``.

    See Also
    --------
    sim_surv, sim_describe, expand_scenarios

    Examples
    --------
    >>> import survx
    >>> sc = survx.expand_scenarios(n=[100, 200], build=lambda n: dict(n=n, covariates=dict(x=survx.sim_normal()), censoring=survx.cens_exponential(0.05),
    ...                             causes=dict(baseline="weibull", rate=0.1, shape=1.2, formula="~ x", coef=0.5)))
    >>> res = survx.sim_study(sc, dict(cox=dict(fit="cox", formula="Event(time, status) ~ x")), nrep=20, rng=1)
    >>> [float(v) for v in res.measures["truth"]]
    [0.5, 0.5]
    """
    from .simulate import call_text
    given = dict(locals())
    given.pop("call_text")
    _check_truth(truth)
    if truth_at is not None and not (is_data(truth_at) and column_names(truth_at) and len(truth_at[column_names(truth_at)[0]])):
        raise InvalidTypeError("truth_at must be a data frame or dict of covariate values (one row each), or None")
    if times is not None and (finite(times) is None or (finite(times) < 0).any() or (finite(times)[1:] < finite(times)[:-1]).any()):
        raise InvalidInputError("times must be increasing non-negative numbers")
    factors = getattr(scenarios, "factors", None)
    scenarios, methods = _scenarios(scenarios), _methods(methods)
    count = {}
    for k, v in (("nrep", nrep), ("workers", workers), ("cause", cause)):
        count[k] = whole(v)
        if count[k] is None or count[k] >= 2**31:
            stop(f"{k} must be one positive whole number")
    nrep, workers, cause = count.values()
    for k, v in (("alpha", alpha), ("level", level)):
        if not isinstance(v, numbers.Real) or isinstance(v, bool) or not 0 < v < 1:
            stop(f"{k} must be one number between 0 and 1")
    targets = [targets] if callable(targets) or isinstance(targets, str) else list(targets) if isinstance(targets, (list, tuple)) else [None]
    if not targets or any(not callable(t) and t not in TARGETS for t in targets):
        stop("targets must be among " + ", ".join(f'"{t}"' for t in TARGETS) + " or functions of (fit, truth)")
    if file is not None:
        try:
            file = os.fspath(file)
        except TypeError:
            file = None
        if not isinstance(file, str) or not file:
            raise InvalidTypeError("file must be one file name")
        if os.path.isdir(file) or not os.path.isdir(os.path.dirname(file) or "."):
            stop(f"file: {file} cannot be written (it is a folder, or its folder does not exist)")
    _check_targets(methods, targets)
    study = (scenarios, methods, targets, times, truth_at, truth, cause, level, on_error)
    signature = None if file is None else json.dumps(_identity(study[:8]))
    done, seed = [], None
    if file is not None and os.path.exists(file):
        old = _saved(file)
        seed = old["seed"] if rng is None else resolve_seed(rng)
        if old["signature"] != signature or old["seed"] != seed:
            stop("file holds the results of another study (scenarios, methods, targets or rng differ); give another file name")
        done = old["results"]
    if seed is None:
        seed = resolve_seed(rng)
    seeds = np.empty(nrep, dtype=np.int32)
    check(lib.sc_sim_seeds(nrep, seed, seeds), "sim_study()")
    have = {(r[0], r[2]) for r in done}
    tasks = [(s, b, int(seeds[b - 1])) for s in scenarios for b in range(1, nrep + 1) if (s, b) not in have]
    pool = None
    if workers > 1 and tasks:
        try:
            packed = pickle.dumps(study)
        except Exception as e:                                     # noqa: BLE001 - pickle raises several kinds
            raise InvalidTypeError(f"with workers > 1 the functions of a scenario or a method go to other processes: define them with def in a module that can be imported (a lambda cannot be sent), or use "
                                   f"workers = 1 ({e})") from None
        import multiprocessing
        from concurrent.futures import ProcessPoolExecutor
        pool = ProcessPoolExecutor(min(workers, len(tasks)), mp_context=multiprocessing.get_context("spawn"), initializer=_start, initargs=(packed,))
    chunk = len(tasks) if file is None and not progress else 10 * workers
    try:
        for i in range(0, len(tasks), max(chunk, 1)):
            part = tasks[i:i + chunk]
            for r in (_one(t, study) for t in part) if pool is None else pool.map(_work, part, chunksize=max(1, len(part) // (4 * workers))):
                done += r
            if file is not None:
                with open(file + ".tmp", "w", encoding="utf-8") as f:
                    json.dump({"kind": "survx.sim_study", "signature": signature, "seed": seed, "results": done}, f)
                os.replace(file + ".tmp", file)
            if progress:
                print(f"sim_study: {i + len(part)} of {len(tasks)} replicates run", file=sys.stderr)
    except Exception as e:
        if type(e).__name__ != "BrokenProcessPool":
            raise
        raise SurvXError("the parallel processes of sim_study() could not work: a script that uses workers > 1 must call sim_study() below the line  if __name__ == \"__main__\":  and functions of a "
                         "scenario or method must come from a module that can be imported; or use workers = 1") from None
    finally:
        if pool is not None:
            pool.shutdown(cancel_futures=True)
    place = {k: i for i, k in enumerate(scenarios)}, {k: i for i, k in enumerate(methods)}
    done = sorted((r for r in done if r[2] <= nrep and r[0] in place[0]), key=lambda r: (place[0][r[0]], place[1][r[1]], r[2]))
    results = Table({k: np.array([r[i] for r in done], dtype=object if k in ("scenario", "method", "target", "term", "error") else bool if k == "converged" else np.int64 if k == "rep" else np.float64)
                     for i, k in enumerate(ROW)})
    settings = dict(scenarios=list(scenarios), methods=list(methods), nrep=nrep, seed=seed, alpha=alpha, level=level, factors=factors, file=file)
    given = {k: v for k, v in given.items() if v is not None and (k in ("scenarios", "methods", "nrep") or v is not inspect.signature(sim_study).parameters[k].default)}
    return SurvXSimStudy(model_call=call_text("sim_study", given), results=results, measures=_summary(results, level, alpha), settings=settings,
                         _record=Record("sim_study", dict(nrep=nrep, cause=cause, alpha=alpha, level=level, workers=workers), seed=seed,
                                        seed_from="generator" if isinstance(rng, np.random.Generator) else "user"))


def _summary(res, level, alpha):
    """One row per scenario, method, target and term; the failed replicates of a method count in 'failures' of all its rows."""
    of_method, of_term = {}, {}
    for i, (s, m, t, k) in enumerate(zip(res["scenario"], res["method"], res["target"], res["term"])):
        of_method.setdefault((s, m), []).append(i)
        if k is not None:
            of_term.setdefault((s, m, t, k), []).append(i)
    per = {}
    for key, i in of_method.items():
        i = np.array(i)
        first = i[np.unique(res["rep"][i], return_index=True)[1]]
        ok = np.array([e is None for e in res["error"][first]])
        sec = res["seconds"][first][ok]
        sec = sec[~np.isnan(sec)]
        per[key] = (len(first), int(np.count_nonzero(~ok)), int(np.count_nonzero(res["converged"][first] & ok)), _core.reduce(_core.MEAN, sec) if len(sec) else NA,
                    _core.reduce(_core.MIN, sec) if len(sec) else NA)
    rows = []
    for key, i in of_term.items():
        v = np.empty(27)
        cols = [np.ascontiguousarray(res[k][i]) for k in ("estimate", "se", "lower", "upper", "p", "truth")]
        check(lib.sc_sim_performance(len(i), *cols, float(res["null"][i[0]]), float(level), float(alpha), v), "sim_study()")
        rows.append((*key, *v, *per[key[:2]]))
    have = {key[:2] for key in of_term}
    rows += [(*key, None, None, *[NA] * 27, *v) for key, v in per.items() if key not in have]               # a method without any estimate still has its line
    names = ("scenario", "method", "target", "term", *MEASURES, "replicates", "failures", "converged", "time_mean", "time_min")
    kind = lambda i: object if i < 4 else np.int64 if names[i] in ("replicates", "failures", "converged") else np.float64
    return Table({k: np.array([r[i] for r in rows], dtype=kind(i)) for i, k in enumerate(names)})


COLUMN = {"bias": "bias", "coverage": "coverage", "rejection": "rejection", "time": "time_mean"}


class SurvXSimStudy(Result):
    """The result of :func:`sim_study`.

    Attributes: ``results`` (one row per scenario, method, replicate, target and term), ``measures`` (the performance measures, also given by ``summary()``), ``settings`` and
    ``model_call``. Methods: ``print(digits=3)``, ``summary()``, ``to_frame()`` (the replicates) and ``plot(type)``."""
    _r_class = "SurvXSimStudy"
    _slots = ("model_call", "results", "measures", "settings")

    def _failed(self, *names):
        r = self.results
        return list(dict.fromkeys(tuple(r[k][i] for k in names) for i, e in enumerate(r["error"]) if e is not None))

    def _text(self, digits=3):
        s, st = self.measures, self.settings
        out = [f"Simulation study: {len(st['scenarios'])} scenario(s), {len(st['methods'])} method(s), {st['nrep']} replicates (seed {st['seed']})"]
        cols = ["scenario", "method", "target", "term", "nsim", "bias", "bias_mcse", "empirical_se", "mean_model_se", "coverage", "rejection", "failures"]
        empty = lambda v: all(x is None for x in v) if v.dtype == object else v.dtype.kind == "f" and np.isnan(v).all()
        cols = [k for k in cols if not empty(s[k]) and not (k == "scenario" and len(st["scenarios"]) == 1)]
        shown = [np.array(["NA" if x is None else x for x in s[k][:40]], dtype=object) if s[k].dtype == object else np.array(fmt.format_real(s[k][:40], digits), dtype=object) for k in cols]
        out += fmt.print_frame(cols, shown, [""] * len(shown[0])).split("\n")
        if len(s) > 40:
            out.append(f"... {len(s) - 40} more rows: x.summary()")
        out.append(f"bias_mcse: Monte Carlo standard error; coverage of {fmt.as_character_num(ew(_ew.MUL, st['level'], 100))}% intervals; rejection at level {fmt.as_character_num(st['alpha'])}")
        bad = self._failed("scenario", "method", "rep")
        if bad:
            out.append(f'{len(bad)} fit(s) failed; their messages: x.summary().attrs["failures"]')
        return "\n".join(out)

    def __repr__(self):
        return self._text()

    def print(self, digits=3):
        """Prints the study with the given number of significant digits and returns it."""
        n = whole(digits)
        if n is None or n > 15:
            stop("digits must be one whole number from 1 to 15")
        print(self._text(n))
        return self

    def summary(self):
        """The table of the performance measures; the messages of failed fits are in ``attrs["failures"]`` (failure, replicates)."""
        attrs, count = {}, {}
        for r in self._failed("scenario", "method", "rep", "error"):
            key = f"{r[1]}: {r[3]}"
            count[key] = count.get(key, 0) + 1
        if count:
            keys = sorted(count)
            attrs["failures"] = Table({"failure": np.array(keys, dtype=object), "replicates": np.array([count[k] for k in keys])})
        return Table(self.measures.to_dict(), attrs, self._record)

    def to_frame(self):
        """The replicates as a pandas data frame."""
        return self.results.to_frame()

    def _method_keys(self):
        return TOPICS["sim_study"]

    def _undefined_text(self, generic):
        return (f"{generic}() is not defined for the result of sim_study(), which holds the performance of methods over simulated data sets and no fitted model; use summary() for the measures "
                "and to_frame() for the replicates")

    @figure(omit=("shade", "alpha", "xscale"), type=("bias", "coverage", "rejection", "time"))
    def plot(self, d, type="bias", target=None, term=None):
        """One performance measure by scenario and method, one panel per target and term.

        Parameters
        ----------
        type : {"bias", "coverage", "rejection", "time"}
            The bias, the coverage of the intervals, the proportion of rejected null hypotheses, or the mean time of one fit in seconds.
        target, term : str or list of str, optional
            The targets and the terms that are drawn; None: all (at most 12 panels).
        interval : bool
            The 95% Monte Carlo intervals.
        reference : bool
            The dashed line: no bias, the nominal coverage, or the level of the tests.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, yscale, legend, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`. The scenarios are at 1, 2, ... of the horizontal axis.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        s, st, col = self.measures, self.settings, COLUMN[type]
        keep = ~np.isnan(s[col])
        for name, want in (("target", target), ("term", term)):
            if want is None:
                continue
            want = [want] if isinstance(want, str) else list(want) if isinstance(want, (list, tuple)) else [None]
            known = list(dict.fromkeys(v for v in s[name] if v is not None))
            if not want or any(w not in known for w in want):
                raise InvalidInputError(f"{name} must be among {listed(known, quote=True)}")
            keep &= np.isin(s[name].astype(str), want)
        i = np.flatnonzero(keep)
        if type == "time":
            i = np.array(list({(s["scenario"][k], s["method"][k]): k for k in i[::-1]}.values()), dtype=np.int64)[::-1]
        if not len(i):
            raise InvalidInputError(f"there is nothing to plot: these results have no {type}" + (" (no estimate with a known truth)" if type in ("bias", "coverage") else ""))
        panel = np.array(["" if type == "time" else f"{s['target'][k]} {s['term'][k]}" for k in i], dtype=object)
        panels = list(dict.fromkeys(panel))
        if len(panels) > 12:
            raise InvalidInputError(f"{len(panels)} panels would be drawn: choose with target and term")
        y = s[col][i]
        lower = upper = y
        if type != "time":
            half = ew(_ew.MUL, s[col + "_mcse"][i], ew(_ew.QNORM_COMP, 0.025))
            half = np.where(np.isnan(half), 0.0, half)
            lower, upper = ew(_ew.SUB, y, half), ew(_ew.ADD, y, half)
            if type != "bias":
                lower, upper = ew(_ew.PMAX, lower, 0.0), ew(_ew.PMIN, upper, 1.0)
        scenarios, methods = st["scenarios"], st["methods"]
        ref = {"bias": 0.0, "coverage": st["level"], "rejection": st["alpha"], "time": None}[type]
        told = [f"{st['nrep']} replicates"]
        if type != "time" and d.on("interval"):
            told.append("bars: 95% Monte Carlo intervals")
        if type != "time" and d.on("reference"):
            told.append({"bias": "dashed line: no bias", "coverage": f"dashed line: nominal {ref:g}", "rejection": f"dashed line: level {ref:g}"}[type])
        d.texts(title={"bias": "Bias", "coverage": "Coverage of the intervals", "rejection": "Rejection of the null hypothesis", "time": "Time per fit"}[type], subtitle="; ".join(told),
                xlab="Scenario" if len(scenarios) > 1 else "", ylab={"bias": "Bias (estimate minus truth)", "coverage": "Proportion of intervals with the truth", "rejection": "Proportion rejected",
                                       "time": "Mean elapsed time (seconds)"}[type])
        d.series(methods, lty=["none"] * len(methods))
        d.marker = [m or MARKERS[j % len(MARKERS)] for j, m in enumerate(d.marker)]
        x = np.array([scenarios.index(k) for k in s["scenario"][i]]) + 1.0
        who = np.array([methods.index(k) for k in s["method"][i]])
        x = x + (who - (len(methods) - 1) / 2) * min(0.18, 0.6 / len(methods))                    # the methods stand side by side
        long = len(scenarios) > 3 or max(map(len, scenarios)) * len(scenarios) > 60
        for ax, name in zip(d.panels([k or None for k in panels]), panels):
            if ref is not None:
                d.reference_line(ax, y=ref)
            for j in range(len(methods)):
                k = np.flatnonzero((panel == name) & (who == j))
                if len(k):
                    if d.on("interval") and type != "time":
                        d._keep(d.bands, j, ax.vlines(x[k], lower[k], upper[k], color=d.col[j], linewidth=d.lwd[j], zorder=2))
                    d.line(ax, j, x[k], y[k], zorder=2.2)
            ax.set_xlim(0.5, len(scenarios) + 0.5)
            if d.o["xticks"] is None:
                ax.set_xticks(np.arange(1, len(scenarios) + 1), scenarios if len(scenarios) > 1 else [""], rotation=35 if long else 0, ha="right" if long else "center",
                              rotation_mode="anchor" if long else "default")
        out = {"scenario": s["scenario"][i], "method": s["method"][i], "target": s["target"][i], "term": s["term"][i], "x": x, col: y}
        return Table(out if type == "time" else {**out, "lower": lower, "upper": upper})
