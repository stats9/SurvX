"""methods_used() and estimates(): the record of a result and the table of coefficients of a model (r/R/zzn-methods-used.R, r/R/zz-output.R)."""
import numpy as np

from . import _ew
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, check
from ._lib import lib
from ._result import Result, UndefinedMethodError
from .results import Table


# ---------------------------------------------------------------------------------------------- estimates()
def upper_quantile(level):
    """The normal quantile of a two-sided interval: qnorm(1 - (1 - level) / 2). Every interval passes here: no level outside (0, 1) has a quantile."""
    if not (np.ndim(level) == 0 and isinstance(level, (float, int, np.number)) and not isinstance(level, bool) and 0 < level < 1):
        raise InvalidInputError("level must be a number between 0 and 1")
    tail = _ew.ew(_ew.DIV, _ew.ew(_ew.COMPLEMENT, level), 2)
    return lib.sc_qnorm(_ew.ew(_ew.COMPLEMENT, tail))


def est_frame(cause, term, role, scale, est, se, level, expo):
    """One row per coefficient with the Wald interval and test (R: .est_frame); expo: which rows get the exponentiated columns.
    cause None: the model has no cause (NA in R)."""
    n = len(term)
    spread = lambda v, dtype: np.array(list(v) if isinstance(v, (list, tuple, np.ndarray)) else [v] * n, dtype=dtype)
    est, se = np.ascontiguousarray(est, dtype=np.float64), np.ascontiguousarray(se, dtype=np.float64)
    out = [np.empty(n) for _ in range(7)]
    check(lib.sc_wald_table(n, est, se, upper_quantile(level), spread(expo, np.int32), *out), "Wald table")
    lo, hi, z, p, eest, elo, ehi = out
    return Table({"cause": spread(np.nan if cause is None else cause, np.float64 if cause is None else np.int64), "term": spread(term, object), "role": spread(role, object),
                  "scale": spread(scale, object), "estimate": est.copy(), "se": se.copy(), "lower": lo, "upper": hi, "z": z, "p": p,
                  "exp_estimate": eest, "exp_lower": elo, "exp_upper": ehi})


@public()
def estimates(object, level=0.95):
    """Table of the coefficients of a regression model with Wald intervals and tests.

    Parameters
    ----------
    object : regression model
        A fit with coefficients. Any other result stops with the reason.
    level : float
        Confidence level of the intervals.

    Returns
    -------
    Table
        One row per coefficient: cause, term, role, scale (what the coefficient measures), estimate, se, lower, upper, z, p, and the
        exponentiated estimate and limits (exp_estimate, exp_lower, exp_upper) where they have a meaning.
    """
    own = getattr(object, "_estimates", None)
    if not callable(own):
        raise UndefinedMethodError("estimates() takes a regression model (cox(), csc(), fg(), directcif(), parsurv(), cure(), cifreg_binom(), pseudo_glm(), "
                                   f"or a model with frailty()); an object of class '{class_name(object)}' has no table of coefficients (use summary() and to_frame())")
    return own(level)


def class_name(x):
    return getattr(x, "_r_class", None) or type(x).__name__


# ---------------------------------------------------------------------------------------------- methods_used()
class SurvXMethodsUsed(Result):
    """The table of what was run: ``table`` (setting, one column per object and, for several objects, differs), ``objects`` (their names),
    ``classes`` and ``recorded`` (False where an object kept no settings)."""
    _r_class = "SurvXMethodsUsed"
    _slots = ("table", "objects", "classes", "recorded")

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for the result of methods_used(): it is a record of settings, not a model; use {generic}() of the fit itself"

    def to_frame(self):
        """The table as a pandas data frame."""
        return self.table.to_frame()

    def summary(self):
        """Prints the table, as print()."""
        return self.print()

    def __repr__(self):
        names = self.table.names
        cells = [[n] + ["-" if v is None else v for v in self.table[n]] for n in names]
        width = [max(map(len, c)) for c in cells]
        lines = ["Methods used (what was run; the sources of the methods: sx_references(fit))", ""]
        lines += ["".join(" " + c[i].ljust(w) for c, w in zip(cells, width)) for i in range(len(cells[0]))]
        missing = [o for o, r in zip(self.objects, self.recorded) if not r]
        if missing:
            lines += ["", f"No settings were recorded for: {', '.join(missing)} (made before settings were kept)."]
        if len(names) > 3:
            lines += ["", "'differs' marks the settings that are not the same in all objects."]
        return "\n".join(lines)


def _has_record(x):
    return getattr(x, "_record", None) is not None or isinstance(x, Result)


def _rows(x):
    record = getattr(x, "_record", None)
    head = {"class": getattr(x, "_r_class", None) or "data.frame", "function": None if record is None else record.fn}
    if record is None:
        return {**head, "note": "no settings were recorded for this object"}
    return {**head, **record.rows()}


@public()
def methods_used(x):
    """What was run: the settings of a fit or result.

    Shows the record of what was run to produce a fitted model or a result: the versions, the function, every argument as it was
    resolved when the object was built (defaults filled in) and the seed. Given a dict of results it makes one table and marks the
    settings that differ.

    Use it when a result is to be reported or reproduced: the table states what the Methods section of an article needs, and the recorded
    seed given as ``rng`` reproduces the random draws of the call. The published sources of the methods are listed by
    :func:`sx_references`.

    Parameters
    ----------
    x : fit, result or dict
        A fit or result of survx, or a dict of them with their names as keys.

    Returns
    -------
    SurvXMethodsUsed
        The table in ``table`` (columns setting, one column per object and, for several objects, differs with a star where the objects
        differ). ``to_frame()`` returns it as a pandas data frame.

    Notes
    -----
    Nothing is recomputed: the table states what was done. Data and long vectors (weights, clusters) are recorded by their kind and length.
    With a whole number given as ``rng`` that number is recorded ("the user"); with a numpy.random.Generator the number that the call drew
    from it is recorded, and the call with that number as ``rng`` gives the same draws. The row seed is NULL where no random numbers
    were used. Values are written as R writes them (TRUE, NULL), so that the records of the two packages can be compared.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> time, risk = r.exponential(2, 200), r.uniform(size=200)
    >>> cal = survx.calibration(time, r.integers(0, 2, 200), risk, t=2, band=50, rng=7)
    >>> used = survx.methods_used(cal)
    >>> dict(zip(used.table["setting"], used.table["object"]))["seed"]
    '7'
    """
    if isinstance(x, SurvXMethodsUsed):
        raise InvalidTypeError("methods_used(): 'x' must be a survx fit or result, or a dict of them (not SurvXMethodsUsed)")
    if _has_record(x):
        x = {"object": x}
    elif isinstance(x, dict) and not hasattr(x, "_r_class"):
        if not x:
            raise InvalidInputError("methods_used(): 'x' is an empty dict; give a fitted model or a dict of fitted models")
        if not all(isinstance(k, str) and k for k in x):
            raise InvalidInputError("methods_used(): a dict of fits needs non-empty names as keys ({'a': fit1, 'b': fit2})")
        if not all(_has_record(o) and not isinstance(o, SurvXMethodsUsed) for o in x.values()):
            raise InvalidTypeError("methods_used(): every element of the dict must be a survx fit or result")
    else:
        raise InvalidTypeError(f"methods_used(): 'x' must be a survx fit or result, or a dict of them (not {class_name(x)})")
    rows = [_rows(o) for o in x.values()]
    keys = list(dict.fromkeys(k for r in rows for k in r))
    columns = {"setting": np.array(keys, dtype=object)}
    for name, r in zip(x, rows):
        columns[name] = np.array([r.get(k) for k in keys], dtype=object)
    if len(rows) > 1:
        columns["differs"] = np.array(["*" if len({r.get(k) for r in rows}) > 1 else "" for k in keys], dtype=object)
    return SurvXMethodsUsed(table=Table(columns), objects=list(x), classes=[r["class"] for r in rows], recorded=["note" not in r for r in rows])
