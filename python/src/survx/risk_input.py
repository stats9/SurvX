"""risk_input() and the register of prediction functions of assess(): ports of the first part of r/R/zzc-assess.R and of r/R/zzc-assess-register.R."""
import inspect

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError
from ._rvalues import column_names, is_data
from ._plot._figure import figure
from ._result import Result
from ._validate import numeric_vector, whole
from .results import Table


class SurvXRisk(Result):
    """Predicted risks of any source, made by :func:`risk_input`. Attributes: ``risk`` (one row per subject, one column per time), ``times``, ``cause``,
    ``label`` and ``n``."""
    _r_class = "SurvXRisk"
    _slots = ("risk", "times", "cause", "label", "n")

    def _undefined_text(self, generic):
        use = "assess(), summary(), to_frame() and plot()"
        if generic == "predict":
            return f"predict() is not defined for the result of risk_input(); use {use}"
        return f"{generic}() is not defined for the result of risk_input(), which is an estimator or a table and not a regression model; use {use}"

    def _method_keys(self):
        from ._references import TOPICS
        return TOPICS["risk_input"]

    def summary(self):
        """The object itself: the print is the summary."""
        return self

    def _table(self):
        names = [f"t={v}" for v in fmt.format_real(self.times, trim=True)]
        return Table({k: self.risk[:, j] for j, k in enumerate(names)})

    def to_frame(self):
        """The risks as a pandas data frame, one column for each time."""
        return self._table().to_frame()

    def __repr__(self):
        times = fmt.format_real(self.times)
        rows = np.array([[_core.reduce(_core.MIN, v), _core.quantile(v, [0.5])[0], _core.reduce(_core.MEAN, v), _core.reduce(_core.MAX, v)] for v in self.risk.T])
        return "\n".join([f"Predicted risks of cause {self.cause} ({self.label}): {self.n} subjects, {len(times)} time{'s' if len(times) > 1 else ''} ({', '.join(times)})",
                          *_render.table_lines({"time": times, **{k: _render.num(rows[:, j]) for j, k in enumerate(("min", "median", "mean", "max"))}}),
                          "Use assess() to evaluate them against the observed outcome."])

    @figure(omit=("interval", "reference", "shade", "legend", "lty", "lwd", "marker", "alpha"))
    def plot(self, d, grid=False):
        """Histograms of the predicted risks, one panel for each time.

        Parameters
        ----------
        grid : bool
            Light horizontal lines.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, col, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax`` (an array for several times), ``texts``, ``plot_data()`` (time, lower and upper limit and count of every bar) and
            ``save(file)``.
        """
        d.texts(subtitle=f"Distribution of the predicted risks of {self.label}", xlab="Predicted risk", ylab="Number of subjects")
        d.series([self.label])
        texts, parts = fmt.format_real(self.times, trim=True), []
        for ax, t, name, v in zip(d.panels([f"t = {k}" for k in texts]), self.times, texts, self.risk.T):
            low, high, count = _histogram(v)
            ax.bar(low, count, width=_ew.ew(_ew.SUB, high, low), align="edge", color=d.col[0], edgecolor="white", linewidth=0.6)
            if grid:
                ax.grid(axis="y", color="#E6E6E6", linewidth=0.6)
                ax.set_axisbelow(True)
            parts.append((np.repeat(t, len(low)), low, high, count))
        return Table(dict(zip(("time", "lower", "upper", "count"), (np.concatenate(k) for k in zip(*parts)))))


def _histogram(v):
    """The classes and counts of hist() of R: Sturges' number of classes, round limits, classes closed on the right."""
    size = int(_ew.ew(_ew.CEILING, _ew.ew(_ew.ADD, _ew.ew(_ew.LOG2, len(v)), 1)))
    low, high = _core.reduce(_core.MIN, v), _core.reduce(_core.MAX, v)
    if low == high:                              # one value for all: a class around it
        low, high = max(0.0, _ew.ew(_ew.SUB, low, 0.05)), min(1.0, _ew.ew(_ew.ADD, high, 0.05))
    limits = _core.pretty(low, high, size)
    fuzz = _ew.ew(_ew.MUL, 1e-7, _ew.ew(_ew.SUB, limits[1], limits[0]))
    up_to = _core.n_at_risk(np.asarray(_ew.ew(_ew.NEG, v)), np.asarray(_ew.ew(_ew.NEG, _ew.ew(_ew.ADD, limits[1:], fuzz))))       # how many are <= each limit
    return limits[:-1], limits[1:], np.asarray(_ew.ew(_ew.SUB, up_to, np.r_[0.0, up_to[:-1]]))


@public()
def risk_input(risk, times, cause=1, label=None):
    """Predicted risks from any source.

    Wraps predicted risks that were not produced by a model of this package (another package, a machine-learning model), so that they are evaluated with the same
    measures. The function checks and labels the predictions; it computes nothing.

    Parameters
    ----------
    risk : array_like or data frame
        Predicted probabilities that the event of interest has occurred by the times: a vector (one time), or a matrix or data frame with one row per subject and one
        column per time. For competing risks give the cumulative incidence of the cause, not one minus the survival.
    times : float or array_like
        The times (horizons) of the columns: positive, increasing, one per column.
    cause : int
        The cause the risks refer to; 1 with one event type.
    label : str, optional
        A name for the source, used in tables and figures; None: "risk".

    Returns
    -------
    SurvXRisk
        With ``risk``, ``times``, ``cause``, ``label``, ``n``, ``to_frame()`` and ``plot()``.

    Notes
    -----
    Sources: ``sx_references("risk_input")``.

    See Also
    --------
    brier_score, auc_t, calibration, decision_curve

    Examples
    --------
    >>> import survx
    >>> survx.risk_input([[0.1, 0.2], [0.3, 0.5]], times=[1, 2], label="my model").n
    2
    """
    whole(cause, "cause", 1)
    if hasattr(risk, "columns") and is_data(risk):
        risk = np.column_stack([numeric_vector(risk[k], "risk") for k in column_names(risk)]) if column_names(risk) else None
    kind = "risk must be numeric: a vector (one time) or a matrix with one column per time"
    if risk is None or isinstance(risk, (str, bytes, dict)) or callable(risk):
        raise InvalidTypeError(kind)
    try:
        r = np.asarray(risk.to_numpy() if hasattr(risk, "to_numpy") else risk)
    except ValueError:
        raise InvalidInputError("risk must be a vector or a matrix (subjects in rows, times in columns)") from None
    if r.dtype.kind not in "iuf":
        raise InvalidTypeError(kind)
    if r.ndim == 0:
        r = r.reshape(1)
    if r.ndim not in (1, 2):
        raise InvalidInputError("risk must be a vector or a matrix (subjects in rows, times in columns)")
    if len(r) < 2:
        raise InvalidInputError("risk needs at least two subjects")
    r = np.array(r.reshape(len(r), -1 if r.size else 0), dtype=np.float64, order="C")
    tm = np.array(numeric_vector(np.atleast_1d(times) if np.isscalar(times) else times, "times"))
    if len(tm) != r.shape[1]:
        raise InvalidInputError(f"times has {len(tm)} values but risk has {r.shape[1]} columns")
    if not np.isfinite(tm).all() or (tm <= 0).any():
        raise InvalidInputError("times must be positive and finite")
    if (tm[1:] <= tm[:-1]).any():
        raise InvalidInputError("times must be strictly increasing")
    if not np.isfinite(r).all():
        raise InvalidInputError("risk has missing or non-finite values: remove or impute them first")
    if (r < 0).any() or (r > 1).any():
        raise InvalidInputError("risk must be probabilities in [0, 1] (for a competing-risks cause: its cumulative incidence by each time)")
    if label is not None and not isinstance(label, str):
        raise InvalidTypeError("label must be one non-empty string")
    if label == "":
        raise InvalidInputError("label must be one non-empty string")
    return SurvXRisk(risk=r, times=tm, cause=int(cause), label=label or "risk", n=len(r))


# ------------------------------------------------------------------------------------------------------- the register of assess()
_REGISTRY = {}


def _class_name(c, fn):
    if inspect.isclass(c):
        return f"{c.__module__}.{c.__qualname__}"
    if not isinstance(c, str):
        raise InvalidTypeError(f"{fn}(): class_ must be a class or the name of one")
    if not c.strip():
        raise InvalidInputError(f"{fn}(): class_ must be a class or the name of one")
    return c


def _registered(x):
    """The entry of the first class of the object, in the order of inheritance, that is registered, or None."""
    for c in type(x).__mro__:
        for name in (f"{c.__module__}.{c.__qualname__}", c.__name__):
            if name in _REGISTRY:
                return _REGISTRY[name]
    return None


def _takes_nothing(f):
    try:
        return not inspect.signature(f).parameters
    except (TypeError, ValueError):                              # a function written in C without a signature
        return False


@public()
def assess_register(class_, predict, score=None, replace=False):
    """Register the predicted risks of a model class for assess().

    Stores, for the session, the function that gives the predicted risks of a class of models that this package does not know, so that it need not be given in
    every call.

    Parameters
    ----------
    class_ : type or str
        The class, or its name with or without the module ("Model" or "package.module.Model"); the function is used for every object that inherits from it.
    predict : callable
        ``function(object, newdata, times, cause)`` that returns the predicted cumulative incidence of the cause: one row per row of newdata and one column per
        time, or a vector when there is one time. Arguments that the function does not have are not passed.
    score : callable, optional
        ``function(object, newdata, cause)`` that returns a score that does not depend on time (a linear predictor), for the concordance index.
    replace : bool
        Allows replacing the function of a class that is registered already.

    Returns
    -------
    list of str
        The names registered, in alphabetical order; also returned by ``assess_unregister(class_)``, which removes an entry, and by ``assess_registered()``.

    Examples
    --------
    >>> import survx
    >>> class Toy: pass
    >>> survx.assess_register("Toy", lambda object, newdata, times: None)
    ['Toy']
    >>> survx.assess_unregister("Toy")
    []
    """
    name = _class_name(class_, "assess_register")
    if not callable(predict):
        raise InvalidTypeError("assess_register(): predict must be a function(object, newdata, times, cause) that returns the predicted risks")
    if _takes_nothing(predict):
        raise InvalidInputError("assess_register(): predict takes no argument; it must be a function(object, newdata, times, cause)")
    if score is not None and not callable(score):
        raise InvalidTypeError("assess_register(): score must be None or a function(object, newdata, cause)")
    if name in _REGISTRY and not replace:
        raise InvalidInputError(f"assess_register(): the class '{name}' is already registered; use replace = True to replace it, or assess_unregister() first")
    _REGISTRY[name] = {"predict": predict, "score": score}
    return sorted(_REGISTRY)


@public()
def assess_unregister(class_):
    """Removes a class from the register of :func:`assess_register` and returns the names that are left."""
    name = _class_name(class_, "assess_unregister")
    if name not in _REGISTRY:
        raise InvalidInputError(f"assess_unregister(): the class '{name}' is not registered")
    del _REGISTRY[name]
    return sorted(_REGISTRY)


@public()
def assess_registered():
    """The names of the classes registered with :func:`assess_register`, in alphabetical order."""
    return sorted(_REGISTRY)
