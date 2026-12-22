"""Argument matching and the value helpers shared by the evaluator of formula variables (_reval.py) and the base and
stats functions it offers (_rfunctions.py)."""
import numpy as np

from ._errors import InvalidInputError, InvalidTypeError
from ._rlang import FormulaError, deparse
from ._rvalues import Factor, as_numeric, describe

_REQ = object()
_MISSING = object()


def bind(node, args, names, sig):
    """R's matching of evaluated arguments to (name, default) pairs: exact names first, then by position."""
    out = {}
    formals = [s for s, _ in sig]
    for a, n in zip(args, names):
        if n is not None:
            if n not in formals:
                raise FormulaError(f"unused argument ({n} = ...) in {deparse(node)}")
            if n in out:
                raise FormulaError(f"formal argument '{n}' matched by multiple actual arguments in {deparse(node)}")
            out[n] = a
    free = [s for s in formals if s not in out]
    for a, n in zip(args, names):
        if n is None:
            if not free:
                raise FormulaError(f"unused argument in {deparse(node)}")
            out[free.pop(0)] = a
    for s, d in sig:
        if s not in out:
            if d is _REQ:
                raise FormulaError(f"argument '{s}' is missing, with no default, in {deparse(node)}")
            out[s] = d
    return out


def _is_scalar(v):
    return isinstance(v, (bool, int, float, np.integer, np.floating, np.bool_))


def _real(v, what, node=None):
    """A float64 vector (or a float) from numbers and logicals."""
    if _is_scalar(v):
        return float(v)
    if isinstance(v, np.ndarray) and v.ndim == 1:
        return v
    if isinstance(v, Factor) and v.logical:
        return as_numeric(v)
    raise InvalidTypeError(f"{what}: a number is needed, not a {describe(v)}")


def _vector(v):
    """_real() as an array (a scalar becomes length 1)."""
    r = v if isinstance(v, np.ndarray) else np.array([v], dtype=np.float64)
    return r


def _flag(v, what):
    if isinstance(v, (bool, np.bool_)) or (_is_scalar(v) and float(v) in (0.0, 1.0)):
        return bool(v)
    raise FormulaError(f"{what} must be TRUE or FALSE")


def _whole(v, what):
    if not _is_scalar(v) or float(v) != round(float(v)):
        raise FormulaError(f"{what} must be a whole number")
    return int(round(float(v)))


def _num_operand(v, op):
    if _is_scalar(v):
        return float(v)
    if isinstance(v, np.ndarray) and v.ndim == 1:
        return v
    if isinstance(v, Factor) and v.logical:
        return as_numeric(v)
    if isinstance(v, Factor):
        raise InvalidTypeError(f"'{op}' is not meaningful for factors")
    raise InvalidTypeError(f"non-numeric argument to binary operator '{op}' ({describe(v)})")


def _same_length(a, b, op):
    la = a.shape[0] if isinstance(a, np.ndarray) else 1
    lb = b.shape[0] if isinstance(b, np.ndarray) else 1
    if la != lb and la != 1 and lb != 1:
        raise InvalidInputError(f"the operands of '{op}' differ in length ({la} and {lb})")


def _logical_from_float(a):
    """A logical vector from the 0, 1 or NaN the core returns (no arithmetic: the values are only stored as codes)."""
    a = np.atleast_1d(np.asarray(a, dtype=np.float64))
    return Factor(np.where(np.isnan(a), -1, a).astype(np.int32), ["FALSE", "TRUE"], logical=True)


def _math_arg(v):
    if _is_scalar(v) or (isinstance(v, np.ndarray) and v.ndim == 1) or (isinstance(v, Factor) and v.logical):
        return _real(v, "math")
    raise InvalidTypeError("non-numeric argument to mathematical function")
