"""Argument checks shared by the functions: numeric vectors, whole numbers, factors. Messages follow R's."""
import math
import numbers

import numpy as np

from ._errors import InvalidInputError, InvalidTypeError
from ._format import as_character_num


def _is_pandas_categorical(x):
    return hasattr(x, "dtype") and getattr(x.dtype, "name", "") == "category"


def numeric_vector(x, name, allow_bool=False):
    """x as a 1-d float64 array (NaN for a missing value). Strings, categories and nested data are errors."""
    if _is_pandas_categorical(x):
        raise InvalidTypeError(f"{name} must be numeric, not a categorical (factor)")
    if hasattr(x, "to_numpy") and not isinstance(x, np.ndarray):
        try:
            raw = x.to_numpy()
            text = raw.dtype.kind in "USOT" and any(isinstance(v, str) for v in raw.reshape(-1))         # numbers written as text are not numbers
            x = raw if text else x.to_numpy(dtype=float, na_value=np.nan)
        except (TypeError, ValueError):
            x = x.to_numpy()
    a = np.asarray(x) if not isinstance(x, (str, bytes)) else None
    if a is None:
        raise InvalidTypeError(f"{name} must be numeric, not a string")
    if a.ndim == 0:
        a = a.reshape(1)
    if a.ndim != 1:
        raise InvalidInputError(f"{name} must be a one-dimensional vector, got {a.ndim} dimensions")
    k = a.dtype.kind
    if k == "b":
        if not allow_bool:
            raise InvalidTypeError(f"{name} must be numeric, not logical")
        return a.astype(np.float64)
    if k in "iuf":
        return a.astype(np.float64, copy=True)
    if k == "O":
        out = np.empty(len(a))
        for i, v in enumerate(a):
            if v is None:
                out[i] = np.nan
            elif isinstance(v, (bool, np.bool_)):
                if not allow_bool:
                    raise InvalidTypeError(f"{name} must be numeric, not logical")
                out[i] = float(v)
            elif isinstance(v, numbers.Real):
                out[i] = float(v)
            else:
                raise InvalidTypeError(f"{name} must be numeric: element {i} is a {type(v).__name__} ({v!r})")
        return out
    raise InvalidTypeError(f"{name} must be numeric, not of type {a.dtype}")


def scalar(x, name):
    """A single number (R would silently use the first element of a longer vector; here it is an error)."""
    if isinstance(x, (str, bytes, bool, np.bool_)) or x is None:
        raise InvalidTypeError(f"{name} must be a single number")
    a = np.asarray(x)
    if a.size != 1 or a.dtype.kind not in "iuf":
        raise InvalidInputError(f"{name} must be a single number")
    return float(a.reshape(-1)[0])


def whole(x, name, minimum=None):
    """A single whole number (int, or a float with an integer value)."""
    v = scalar(x, name)
    if not math.isfinite(v) or v != round(v):
        raise InvalidInputError(f"{name} must be a single whole number, got {x!r}")
    v = int(v)
    if minimum is not None and v < minimum:
        raise InvalidInputError(f"{name} must be at least {minimum}, got {v}")
    return v


def same_length(n, x, name, what="subject"):
    if len(x) != n:
        raise InvalidInputError(f"{name} must have one value per {what}: length {len(x)}, expected {n}")


def no_missing(a, name):
    bad = np.flatnonzero(np.isnan(a))
    if len(bad):
        raise InvalidInputError(f"{name} has missing values (first at position {int(bad[0])}); remove or fill them")


def finite(a, name):
    bad = np.flatnonzero(~np.isfinite(a))
    if len(bad):
        i = int(bad[0])
        raise InvalidInputError(f"{name} must be finite: position {i} is {a[i]!r}")


def status_cause(x, name, n=None):
    """Event codes as int32: whole numbers, none missing, none negative (0 = censored)."""
    a = numeric_vector(x, name, allow_bool=True)
    if n is not None:
        same_length(n, a, name)
    no_missing(a, name)
    if np.any(~np.isfinite(a)) or np.any(a != np.round(a)):
        raise InvalidInputError(f"{name} must be whole numbers 0, 1, 2, ... (0 = censored)")
    if np.any(a < 0):
        raise InvalidInputError(f"{name} must not be negative (0 = censored, 1, 2, ... = event types)")
    if np.any(a > np.iinfo(np.int32).max):
        raise InvalidInputError(f"{name} has values beyond the integer range")
    return a.astype(np.int32)


def level_label(v):
    if isinstance(v, (bool, np.bool_)):
        return "TRUE" if v else "FALSE"
    if isinstance(v, numbers.Real) and not isinstance(v, str):
        return as_character_num(v)
    return str(v)


def factor(x, name, n=None):
    """as.factor() + droplevels(): (codes int32 starting at 0, labels). Levels are the sorted distinct values
    (the categories in their order for a pandas categorical). Missing values are an error."""
    if _is_pandas_categorical(x):
        s = x if hasattr(x, "cat") else None
        cats = list(x.cat.categories) if s is not None else list(x.categories)
        codes = np.asarray(x.cat.codes if s is not None else x.codes)
        if np.any(codes < 0):
            raise InvalidInputError(f"{name} has missing values; remove or fill them")
        if n is not None:
            same_length(n, codes, name)
        used = np.unique(codes)
        remap = {int(c): i for i, c in enumerate(used)}
        return (np.array([remap[int(c)] for c in codes], dtype=np.int32), [level_label(cats[int(c)]) for c in used])
    if hasattr(x, "to_numpy") and not isinstance(x, np.ndarray):
        x = x.to_numpy()
    a = np.asarray(x)
    if a.ndim == 0:
        a = a.reshape(1)
    if a.ndim != 1:
        raise InvalidInputError(f"{name} must be a one-dimensional vector, got {a.ndim} dimensions")
    if n is not None:
        same_length(n, a, name)
    if a.dtype.kind == "O":
        if any(v is None or (isinstance(v, float) and math.isnan(v)) for v in a):
            raise InvalidInputError(f"{name} has missing values; remove or fill them")
        try:
            a = np.array(list(a))
        except Exception:
            raise InvalidTypeError(f"{name} must hold numbers, strings or booleans")
    if a.dtype.kind == "f" and np.any(np.isnan(a)):
        raise InvalidInputError(f"{name} has missing values (first at position {int(np.flatnonzero(np.isnan(a))[0])}); remove or fill them")
    if a.dtype.kind not in "biufUS":
        raise InvalidTypeError(f"{name} must hold numbers, strings or booleans, not {a.dtype}")
    u, inv = np.unique(a, return_inverse=True)
    return inv.astype(np.int32).reshape(-1), [level_label(v) for v in u.tolist()]
