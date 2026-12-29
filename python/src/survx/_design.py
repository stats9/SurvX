"""The checks and the input forms shared by the functions for planned trials (r/R/zzd-power.R, the .pw_* helpers)."""
import math

import numpy as np

from . import _core, _ew
from ._args import _numbers
from ._errors import InvalidInputError


def positive(x, name, probability=False):
    """Finite positive numbers, or numbers between 0 and 1."""
    v = _numbers(x)
    if not v or not all(map(math.isfinite, v)):
        raise InvalidInputError(f"{name} must be finite numbers")
    if probability and not all(0 < k < 1 for k in v):
        raise InvalidInputError(f"{name} must be between 0 and 1 (exclusive)")
    if not all(k > 0 for k in v):
        raise InvalidInputError(f"{name} must be positive")
    return v


def positive_one(x, name, message=None):
    v = positive(x, name)
    if len(v) != 1:
        raise InvalidInputError(message or f"{name} must be one number")
    return v[0]


def number(x, name, lower=0, strict=False, upper=math.inf):
    """One finite number from `lower` (above it with strict) to `upper`."""
    v = _numbers(x)
    if v is None or len(v) != 1 or not math.isfinite(v[0]) or (v[0] <= lower if strict else v[0] < lower) or v[0] > upper:
        raise InvalidInputError(f"{name} must be a single finite number {'>' if strict else '>='} {lower}" + (f" and <= {upper}" if math.isfinite(upper) else ""))
    return v[0]


def one_finite(x):
    """The number, or None when x is not one finite number."""
    v = _numbers(x)
    return v[0] if v is not None and len(v) == 1 and math.isfinite(v[0]) else None


def whole_number(x, name, low, high, shown):
    v = one_finite(x)
    if v is None or not v.is_integer() or not low <= v <= high:
        raise InvalidInputError(f"{name} must be a whole number between {shown}")
    return int(v)


def two_or_one(x):
    v = _numbers(x)
    if v not in ([1.0], [2.0]):
        raise InvalidInputError("sides must be 1 or 2")
    return int(v[0])


def share(ratio):
    """The share of the experimental group from the allocation ratio."""
    return _ew.ew(_ew.DIV, ratio, _ew.ew(_ew.ADD, ratio, 1))


def increasing(v):
    return all(a < b for a, b in zip(v, v[1:]))


def check_power(power, alpha, sides):
    """A power at or below the one-sided type I error is reached without any effect: no size belongs to it."""
    if (_ew.ew(_ew.LE, np.atleast_1d(power), _ew.ew(_ew.DIV, alpha, sides)) > 0).any():
        raise InvalidInputError("power must be larger than the type I error in the direction of the effect (alpha / sides), which is the power without any effect")


def _get(x, key):
    """An entry of a dict; None when it is missing."""
    return x[key] if key in x else None


def hazard(x, name):
    """A piecewise-constant hazard {"cut", "rate"} from a rate, {"rate", "cut"}, {"median"} or {"time", "surv"}."""
    def bad(text):
        raise InvalidInputError(f"{name}: {text}")
    if not isinstance(x, dict):
        v = _numbers(x)
        if v is None:
            bad("give a hazard rate, or a dict with rate (and cut), median, or time and surv")
        if len(v) != 1 or not math.isfinite(v[0]) or v[0] < 0:
            bad("a single number is a constant hazard rate and must be finite and >= 0")
        return {"cut": [0.0], "rate": v}
    if "median" in x:
        m = one_finite(x["median"])
        if m is None or m <= 0:
            bad("median must be a single positive number")
        return {"cut": [0.0], "rate": [_ew.ew(_ew.DIV, _ew.ew(_ew.LOG, 2), m)]}                              # exponential: S(median) = 1/2
    if "rate" in x:
        r, ct = _numbers(x["rate"]), [0.0] if _get(x, "cut") is None else _numbers(x["cut"])
        if not r or not all(math.isfinite(k) and k >= 0 for k in r):
            bad("rate must be finite numbers >= 0")
        if ct is None or len(ct) != len(r) or not all(map(math.isfinite, ct)) or ct[0] != 0 or not increasing(ct):
            bad("cut must start at 0, increase, and have one value per rate")
        return {"cut": ct, "rate": r}
    if "time" in x and "surv" in x:
        t, sv = _numbers(x["time"]), _numbers(x["surv"])
        if (not t or not sv or len(t) != len(sv) or not all(map(math.isfinite, t + sv)) or t[0] <= 0 or not increasing(t) or any(b > a for a, b in zip(sv, sv[1:]))
                or not all(0 < k < 1 for k in sv)):
            bad("time must be positive and increasing, surv strictly between 0 and 1 and not increasing")
        # constant hazard between the points: rate_j = (-log S_j + log S_{j-1}) / (t_j - t_{j-1}), S_0 = 1 at t_0 = 0
        H = _ew.ew(_ew.NEGLOG, np.array(sv)).tolist()
        rate = _ew.ew(_ew.DIV, _ew.ew(_ew.SUB, np.array(H), np.array([0.0, *H[:-1]])), _ew.ew(_ew.SUB, np.array(t), np.array([0.0, *t[:-1]])))
        return {"cut": [0.0, *t[:-1]], "rate": rate.tolist()}
    bad("give a hazard rate, or a dict with rate (and cut), median, or time and surv")


def rates_at(h, cuts):
    """The rates of a hazard in the pieces that start at `cuts`."""
    return _core.step_at(h["cut"], h["rate"], cuts)
