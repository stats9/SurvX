"""The checks that every public function makes of its arguments (r/R/aaa-check-args.R).

The kind of an argument follows from its default, as in R: a flag has a logical default, a count has one of the names of COUNT, a choice
is declared with the words it accepts. ``public`` reads the signature once, checks the arguments that differ from their default on every
call, completes an abbreviated choice as match.arg() does, and marks the function as part of the interface that tests/test_contract.py
compares with R. Values are only compared with limits here; nothing is computed.
"""
import functools
import inspect
import math
import numbers
import threading

import numpy as np

from ._errors import InvalidInputError, InvalidTypeError, warn
from ._rvalues import column_names, is_data
from ._rng import resolve_seed
from ._validate import _is_pandas_categorical

COUNT = frozenset(("B", "folds", "nkeep", "max_grid", "max_grid_t", "groups", "ntree", "ngrid", "max_ice", "nsim", "nrep", "nsplit", "ntime",
                   "bags", "band", "calibration_band", "max_iter", "nlambda", "phi_reps", "phi_size", "censoring_grid"))
VECTOR = frozenset(("power", "p", "ratio", "hr", "n", "survival", "followup", "accrual", "events", "z",
                    "lwd"))               # lwd: one for every curve of a figure
DOMAIN = frozenset(("rng", "tau", "sides", "ratio", "tol", "df", "knots", "cuts", "lwd", "cex", "nimpute", "bs_prob", "quantiles", "ps_formula",
                    "tt", "threads"))
INT_MAX = 2**31 - 1                       # the largest whole number that the routines of the core take
THREADS_MAX = 1024
TEXT = frozenset(("title", "subtitle", "xlab", "ylab", "caption", "main"))
NAMED = frozenset(("times", "cause", "reference", "scale", "baseline", "grid", "horizon", "t", "mtry", "tree", "level", "cure", "terms", "col", "labels", "cause_names", "conf_int", "init", "newdata"))
# arguments whose range only some functions leave to this check; the others give their own, more specific messages
DOMAIN_OF = {
    "level": frozenset(("aj", "auc_t", "average_effect", "brier_score", "cif_coherent", "cindex", "estimates", "hazard_np", "hazard_plot", "importance", "km", "tt_effect")),
    "cause": frozenset(("adjusted_risk", "auc_t", "brier_score", "calibration", "cif_data", "cifreg_binom", "cif_plot", "cindex", "decision_curve", "directcif", "dist_plot", "fg", "fg_path", "gray_test", "landmark", "model_guide",
                        "partial_dependence", "predictive_bound", "pseudo_glm")),
    "bw": frozenset(("hazard_np",)),
    "max_iter": frozenset(("cifreg_binom", "cox", "csc", "cure", "directcif", "fg", "parsurv", "pseudo_glm", "turnbull")),
    "gamma": frozenset(("cif_coherent",)),
}


class _Auto:
    """The default of a text argument: the text that the package writes itself (R: .sx_auto)."""

    def __repr__(self):
        return "<text of the package>"

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self

    def __reduce__(self):
        return "AUTO"


AUTO = _Auto()


def _stop(name, what, value=None):
    wrong_type = value is None or isinstance(value, (str, bytes, bool, np.bool_, dict)) or callable(value)
    raise (InvalidTypeError if wrong_type else InvalidInputError)(f"{name} must be {what}")


def _is_bool(v):
    return isinstance(v, (bool, np.bool_))


def _numbers(v):
    """The values of a numeric scalar or vector as a list of floats (None and NaN: nan), or None when v is not numeric."""
    if _is_bool(v) or v is None or isinstance(v, (str, bytes, dict)) or callable(v) or _is_pandas_categorical(v):
        return None
    if isinstance(v, numbers.Real):
        return [float(v)]
    a = np.asarray(v)
    if a.ndim > 1 or a.dtype.kind not in "iufO":
        return None
    if a.dtype.kind != "O":
        return a.reshape(-1).astype(float).tolist()
    out = []
    for x in a.reshape(-1).tolist():
        if x is None:
            out.append(math.nan)
        elif isinstance(x, numbers.Real) and not isinstance(x, bool):
            out.append(float(x))
        else:
            return None
    return out


def _finite(x):
    return x is not None and len(x) > 0 and all(math.isfinite(a) for a in x)


def _whole(x, low, high=INT_MAX):
    return _finite(x) and len(x) == 1 and x[0].is_integer() and low <= x[0] <= high


def _check_domain(a, v, fname):
    """The range of values of the arguments with the same meaning in every function that has them (R: .sx_check_domain)."""
    x = _numbers(v)
    if a == "level":
        if x is not None and not all(0 < k < 1 for k in x):
            _stop(a, "a number between 0 and 1", v)
    elif a == "cause":
        if x is not None and not all(1 <= k <= INT_MAX and k.is_integer() for k in x):
            _stop(a, "a whole number, 1 or larger", v)
    elif a == "max_iter":
        low = 1 if fname == "fg" else 0
        if not _whole(x, low):
            _stop(a, "a whole number, 1 or larger" if low else "a whole number, zero or larger", v)
    elif a == "gamma":
        if not (_finite(x) and len(x) == 1 and 0 < x[0] < 1):
            _stop(a, "a number between 0 and 1", v)
    elif a == "bw":
        if v is not None and not (_finite(x) and len(x) == 1 and x[0] > 0):
            _stop(a, "one positive number, or None", v)
    elif a == "rng":
        if v is not None and not isinstance(v, np.random.Generator):
            resolve_seed(v)                                  # stops with the reason; nothing is drawn from a number
    elif a == "tol":
        if not (_finite(x) and len(x) == 1 and 0 < x[0] < 1):
            _stop(a, "one positive number below 1 (a relative tolerance)", v)
    elif a == "tau":
        if v is not None and fname not in ("sample_size_surv", "power_surv") and not (x and all(k > 0 for k in x)):
            _stop(a, "positive times (inf: the whole follow-up)", v)
    elif a == "sides":
        if x not in ([1.0], [2.0]):
            _stop(a, "1 or 2", v)
    elif a == "ratio":
        if not (_finite(x) and all(k > 0 for k in x)):
            _stop(a, "positive, finite numbers", v)
    elif a == "df":
        if v is not None and not _whole(x, 1, 10000):
            _stop(a, "a whole number, 1 or larger (at most 10000)", v)
    elif a == "threads":
        if not _whole(x, 1, THREADS_MAX):
            _stop(a, "a whole number, 1 or larger (at most 1024)", v)
    elif a == "nimpute":
        if not _whole(x, 1):
            _stop(a, "a whole number, 1 or larger", v)
    elif a in ("knots", "cuts"):
        by_cause = isinstance(v, dict) and len(v) > 0 or isinstance(v, (list, tuple)) and any(k is None or isinstance(k, (list, tuple, np.ndarray)) for k in v)
        if v is not None and not by_cause and not _finite(x):
            _stop(a, "finite numbers, or None", v)
    elif a in ("lwd", "cex"):
        if not (_finite(x) and all(0 < k <= 100 for k in x)):
            _stop(a, "positive numbers (at most 100)", v)
    elif a == "bs_prob":
        if not (_finite(x) and len(x) == 1 and 0 < x[0] <= 1):
            _stop(a, "a number above 0 and up to 1", v)
    elif a == "quantiles":
        if not (_finite(x) and all(0 < k < 1 for k in x)):
            _stop(a, "numbers between 0 and 1", v)
    elif a == "ps_formula":
        if v is not None and not (isinstance(v, str) and "~" in v):
            _stop(a, "a formula, or None", v)
    elif a == "tt":
        if v is not None and not callable(v) and not (isinstance(v, (dict, list, tuple)) and len(v) and all(map(callable, v.values() if isinstance(v, dict) else v))):
            raise InvalidTypeError("tt must be a function, several functions, or None")


def _is_text(v):
    return isinstance(v, str) or isinstance(v, (list, tuple, np.ndarray)) and len(v) > 0 and all(isinstance(k, str) for k in v)


def _is_plain(v):
    """One or several numbers, texts or logicals without a missing value."""
    if v is None or isinstance(v, dict) or callable(v):
        return False
    a = np.asarray(v, dtype=object).reshape(-1)
    return len(a) > 0 and not any(k is None or isinstance(k, float) and math.isnan(k) for k in a)


def is_colour(v):
    """One colour of matplotlib: a name, a hexadecimal code, a cycle position C0, C1, ... or a tuple of 3 or 4 numbers."""
    from matplotlib.colors import is_color_like
    return is_color_like(v) and not (isinstance(v, (list, tuple, np.ndarray)) and any(isinstance(k, numbers.Real) and math.isnan(k) for k in v))


def _check_named(a, v, default, names, required):
    """Arguments with the same meaning in every function that has them (R: .sx_check_named)."""
    x = _numbers(v)
    number_default = isinstance(default, numbers.Real) and not _is_bool(default)
    if a == "times":
        if not x or any(math.isnan(k) for k in x):
            _stop(a, "numbers, without missing values", v)
        if any(k < 0 for k in x):
            _stop(a, "non-negative numbers (a time is counted from the origin of the follow-up)", v)
        if ("B" in names or "xlim" in names) and not _finite(x):           # a prediction accepts inf, a figure does not
            _stop(a, "finite numbers", v)
    elif a == "grid":
        if not _finite(x) or len(x) == 1 and x[0] <= 0 or number_default and len(x) != 1:
            _stop(a, "positive, finite numbers", v)
        if number_default and not (x[0].is_integer() and x[0] <= 1e6):
            _stop(a, "a whole number of time points (at most 1000000)", v)
    elif a == "horizon":
        if not (_finite(x) and all(k > 0 for k in x)):
            _stop(a, "positive, finite numbers", v)
    elif a == "t":
        if not _finite(x):
            _stop(a, "finite numbers", v)
    elif a in ("mtry", "tree"):
        if not (_finite(x) and len(x) == 1 and x[0] <= INT_MAX):
            _stop(a, "one whole number, 1 or larger", v)
    elif a == "level":
        if not (x and len(x) == 1 and not math.isnan(x[0])):
            _stop(a, "one number", v)
        if names[0] in ("self", "object") and not 0 < x[0] < 1:                    # the methods of a fit
            _stop(a, "a number between 0 and 1", v)
    elif a == "cause":
        if _finite(x) and (names[0] == "self" and not all(k >= 1 and k.is_integer() for k in x) or any(k > INT_MAX for k in x)):
            _stop(a, "a whole number, 1 or larger", v)
        if number_default and (x is None or len(x) != 1) or not (_finite(x) or "nrep" in names and _is_plain(v)):
            _stop(a, "the number of a cause", v)
    elif a == "reference":
        if not (_is_plain(v) and np.asarray(v, dtype=object).size == 1):
            _stop(a, "one value", v)
    elif a == "scale":
        if ("baseline" in names or isinstance(default, str)) and not _is_text(v):
            _stop(a, "text", v)
    elif a == "baseline":
        if (isinstance(default, str) or default is None) and not (callable(v) or isinstance(v, dict) and v or _is_text(v)):
            _stop(a, "the name of a baseline", v)
    elif a == "cure":
        if "formula" in names and not (isinstance(v, str) and v.lstrip().startswith("~")):
            _stop(a, "a one-sided formula such as '~ x'", v)
    elif a == "labels":                                        # how many are needed is known to the figure only
        if not (_is_text(v) or isinstance(v, dict) and v and all(isinstance(k, str) for k in v.values())
                or _is_pandas_categorical(v) and len(v) and all(isinstance(k, str) for k in v)):
            _stop(a, "texts, one for each curve, or a dict from the groups to texts", v)
    elif a == "cause_names":
        if not (_is_text(v) or isinstance(v, dict) and v and all(isinstance(k, str) for k in v.values())):
            _stop(a, "texts, one for each cause, or a dict from the numbers of the causes to texts", v)
    elif a == "conf_int":
        if not _is_bool(v):
            _stop(a, "True, False or None", v)
    elif a == "init":
        if not _finite(x):
            _stop(a, "finite numbers, or None", v)
    elif a == "newdata":
        if not is_data(v):
            raise InvalidTypeError(f"newdata must be a data frame (pandas or polars) or a dict of columns, not {type(v).__name__}")
        if not column_names(v):
            raise InvalidInputError("newdata has no columns")
    elif a == "terms":
        if not _is_text(v):
            _stop(a, "the names of model terms", v)
    elif a == "col":
        if v is not None and not is_colour(v) and not (isinstance(v, (list, tuple, np.ndarray)) and len(v) and all(k is not None and is_colour(k) for k in v)):
            _stop(a, "colours of matplotlib: names, hexadecimal codes or tuples", v)


def _check_data(v):
    if hasattr(v, "_as_data"):                               # the result of sim_surv() stands for its data
        v = v._as_data()
    if not is_data(v):
        raise InvalidTypeError(f"data must be a data frame (pandas or polars) or a dict of columns, not {type(v).__name__}")
    names = column_names(v)
    if not names:
        raise InvalidInputError("data has no columns")
    if not len(v[names[0]]):
        raise InvalidInputError("data has no rows")
    return v


class _Kind:
    def __init__(self, name, p, choices, fname):
        self.name, self.default = name, p.default
        self.required = p.default is inspect.Parameter.empty
        d = None if self.required else p.default
        self.choices = choices
        self.flag = _is_bool(d)
        self.number = isinstance(d, numbers.Real) and not self.flag
        self.count = name in COUNT and (self.number or d is None)
        self.text = name in TEXT
        self.data = name == "data"
        self.named = name in NAMED
        self.domain = name in DOMAIN or fname in DOMAIN_OF.get(name, ())
        self.checked = any((choices, self.flag, self.number, self.count, self.text, self.data, self.named, self.domain))

    def check(self, v, names, fname):
        a, d = self.name, self.default
        if self.choices:
            return self.choose(v)
        if a == "newdata" and hasattr(v, "_as_data"):
            v = v._as_data()
        if self.domain:
            _check_domain(a, v, fname)
        if self.flag:
            if not _is_bool(v) and not (a == "legend" and isinstance(v, dict)):       # a dict: place, columns and texts of the legend
                _stop(a, "True or False" + (", or a dict of its options" if a == "legend" else ""), v)
        elif self.count:
            if v is None and (d is None or a == "ntime") or a == "groups" and isinstance(v, (dict, list, tuple)) and len(v):
                return v
            if _is_bool(v) and a in ("band", "calibration_band"):
                return v
            if not (_whole(_numbers(v), 0) and _numbers(v)[0] <= 1e8):
                _stop(a, "a whole number, zero or larger", v)
        elif self.named:
            if not (v is None and not self.required and d is None):
                _check_named(a, v, d, names, self.required)
        elif self.number:
            x = [float(v)] if _is_bool(v) else _numbers(v)
            if not x or any(math.isnan(k) for k in x) or len(x) != 1 and a not in VECTOR:
                _stop(a, "numbers" if a in VECTOR else "one number", v)
        elif self.text:
            if not (v is None or v is AUTO or isinstance(v, str) or _is_bool(v)):
                raise InvalidTypeError(f"{a} must be one text, or None to leave it out")
        elif self.data:
            if not (v is None and not self.required and d is None):
                v = _check_data(v)
        return v

    def choose(self, v):
        """match.arg(): one of the words, or an unambiguous beginning of one."""
        words = self.choices
        if v is None and self.default is None:
            return v
        if isinstance(v, str):
            if v in words:
                return v
            begin = [w for w in words if v and w.startswith(v)]
            if len(begin) == 1:
                return begin[0]
        text = ", ".join(f'"{w}"' for w in words)
        raise (InvalidInputError if isinstance(v, str) else InvalidTypeError)(f"{self.name} must be one of {text}" + (f", not {v!r}" if isinstance(v, str) else ""))


class Unset(str):
    """The default word of an argument whose meaning depends on whether the user gave it (missing() in R): it equals the word, and
    `value is DEFAULT` tells that nothing was given."""


class UnsetInt(int):
    """The same for a default number."""


class UnsetFloat(float):
    """The same for a default number that is not whole."""


# the arguments of a function that hold fitted models: a model that did not converge is told once per call of the user. The functions with () report
# the convergence of their own fits in the result (R: .sx_fit_args)
FIT_ARGS = {"adjusted_risk": ("fit",), "assess": ("x",), "cif_coherent": ("fits",), "cif_data": ("x",), "cif_plot": ("x",), "cindex": ("object",), "decision_curve": ("risks",),
            "hazard_plot": ("x",), "predictive_bound": ("fit", "survival", "censoring", "incidence"), "roc_curve": ("x",), "term_value": ("fit",), "tt_effect": ("fit",),
            "plot": ("self",), "predict": ("self",), "simulate": ("self",), "compare_models": (), "model_guide": (), "model_scan": (), "sim_study": ()}


class _Calls(threading.local):
    """The public functions being run: the depth, and whether one of them has looked at its models."""
    depth, seen = 0, False


_calls = _Calls()


def _converged(v):
    if not hasattr(v, "_r_class") or v._r_class == "SurvXFGPath":         # a path is chosen from among its converged fits
        return True
    if v._r_class == "LandmarkFit":
        return all(map(_converged, v.fits.values()))
    if isinstance(getattr(v, "models", None), dict):                     # one model for each cause
        return all(bool(getattr(m, "converged", True)) for m in v.models.values())
    ok = getattr(v, "converged", True)
    return bool(np.all(ok))


def _warn_converged(given, names):
    """The warning about models that did not converge, unless a function outside this one has given it (R: .sx_warn_converged)."""
    if _calls.seen:
        return
    _calls.seen, bad = True, []
    for a in names:
        v = given.get(a)
        if isinstance(v, (dict, list, tuple)):
            named = isinstance(v, dict)
            out = [f"'{k}'" if named else str(k) for k, m in (v.items() if named else enumerate(v, 1)) if not _converged(m)]
            if out:
                bad.append(f"model{'s' if len(out) > 1 else ''} {', '.join(out)}")
        elif v is not None and not _converged(v):
            bad.append(f"the model given as {a}" if a in ("survival", "censoring", "incidence") else "the model")
    if bad:
        warn(f"{' and '.join(bad)} did not converge: the estimates are not a solution, so neither they nor the results computed from them should be used; "
             "print() of the model gives the reason")


def public(r_name=None, **choices):
    """Marks a function that has an R counterpart and checks its arguments on every call (R: .sx_check_args()).

    r_name: the name in R when it differs. choices: the words that an argument accepts, in the order of R (the first is the default).
    """
    def wrap(fn):
        sig = inspect.signature(fn)
        names = tuple(sig.parameters)
        several = any(p.kind in (inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD) for p in sig.parameters.values())   # objects one after the other, or arguments passed on
        unknown = set(choices) - set(names)
        if unknown:
            raise TypeError(f"{fn.__name__}() has no argument {sorted(unknown)}")
        name = r_name or fn.__name__
        kinds = [_Kind(a, p, choices.get(a), name) for a, p in sig.parameters.items() if p.kind not in (inspect.Parameter.VAR_KEYWORD, inspect.Parameter.VAR_POSITIONAL)]
        kinds = [k for k in kinds if k.checked]
        fits = FIT_ARGS.get(fn.__name__) if fn.__name__ in ("plot", "predict", "simulate") or names[:1] != ("self",) else None

        @functools.wraps(fn)
        def call(*args, **kwargs):
            try:
                bound = sig.bind(*args, **kwargs)
            except TypeError as e:
                raise InvalidTypeError(f"{fn.__name__}(): {e}") from None
            given = bound.arguments
            for k in kinds:
                if k.name in given and given[k.name] is not k.default:
                    given[k.name] = k.check(given[k.name], names, name)
            if not _calls.depth:
                _calls.seen = False
            _calls.depth += 1
            try:
                if fits is not None:
                    _warn_converged(given, fits)
                return fn(*bound.args, **bound.kwargs) if several else fn(**given)
            finally:
                _calls.depth -= 1

        call.__survx_r_name__, call.__survx_choices__ = name, {k: tuple(v) for k, v in choices.items()}
        return call
    return wrap
