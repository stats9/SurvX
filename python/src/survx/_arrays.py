"""Conversion at the boundary: one float64 / int32 C-contiguous array per argument."""
import numpy as np

from ._errors import InvalidInputError, NonFiniteError


def vec(x, name, n=None, optional=False):
    if x is None:
        if optional:
            return None
        raise InvalidInputError(f"{name} is required")
    a = np.ascontiguousarray(np.asarray(x, dtype=np.float64))
    if a.ndim != 1:
        raise InvalidInputError(f"{name} must be one-dimensional")
    if n is not None and a.shape[0] != n:
        raise InvalidInputError(f"{name} has length {a.shape[0]}, expected {n}")
    return a


def ivec(x, name, n=None, optional=False):
    if x is None:
        if optional:
            return None
        raise InvalidInputError(f"{name} is required")
    a = np.asarray(x)
    if a.dtype.kind == "b":
        a = a.astype(np.int32)
    a = np.asarray(a, dtype=np.float64)
    if a.ndim != 1:
        raise InvalidInputError(f"{name} must be one-dimensional")
    if n is not None and a.shape[0] != n:
        raise InvalidInputError(f"{name} has length {a.shape[0]}, expected {n}")
    if not np.all(np.isfinite(a)):
        raise NonFiniteError(f"{name} contains missing or non-finite values")
    if np.any(a != np.floor(a)):
        raise InvalidInputError(f"{name} must hold integer codes")
    return np.ascontiguousarray(a.astype(np.int32))


def codes(x, name, n=None):
    """Arbitrary labels to 0, 1, ... codes (sorted label order)."""
    a = np.asarray(x)
    if a.ndim != 1:
        raise InvalidInputError(f"{name} must be one-dimensional")
    if n is not None and a.shape[0] != n:
        raise InvalidInputError(f"{name} has length {a.shape[0]}, expected {n}")
    labels, inv = np.unique(a, return_inverse=True)
    return np.ascontiguousarray(inv.astype(np.int32).ravel()), labels


def matrix(X, name="X", n=None):
    names = None
    cols = getattr(X, "columns", None)
    if cols is not None:
        names = [str(c) for c in cols]
    a = np.asarray(X, dtype=np.float64)
    if a.ndim == 1:
        a = a.reshape(-1, 1)
    if a.ndim != 2:
        raise InvalidInputError(f"{name} must be two-dimensional")
    if n is not None and a.shape[0] != n:
        raise InvalidInputError(f"{name} has {a.shape[0]} rows, expected {n}")
    return np.ascontiguousarray(a), names


def step_values(times, values, query, before):
    """Right-continuous step function evaluated at `query`; `before` ahead of the first time."""
    q = np.atleast_1d(np.asarray(query, dtype=np.float64))
    idx = np.searchsorted(times, q, side="right") - 1
    out = np.full(q.shape + values.shape[1:], before, dtype=np.float64)
    ok = idx >= 0
    out[ok] = values[idx[ok]]
    return out


def exp_safe(x):
    with np.errstate(over="ignore"):
        return np.exp(x)
