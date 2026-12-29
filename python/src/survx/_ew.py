"""The arithmetic of formulas and model matrices, computed by the core (``sc_elementwise``).

Python only lays the operands out (a scalar is repeated to the length of the other operand); every number is produced by
the core, with R's rules for ``^``, ``%%``, ``%/%``, NaN (= NA) and the logical operators. Codes: ``survcore.h``.
"""
import numpy as np

from ._errors import check
from ._lib import lib

EXP, LOG, PLOGIS, LOGIT, SQRT, SUB, DIV, MUL, ADD, ROUND, COMPLEMENT, SIGNIF = 1, 2, 3, 4, 16, 8, 9, 15, 17, 23, 6, 22
NEGLOG, EXP_SE, IC_MID, NEGLOG_FLOOR, QNORM_COMP, LOGIT_COMP, ABSDIFF, EXP_NEG = 7, 12, 13, 14, 18, 19, 21, 20
POW, MOD, IDIV, LOG1P, LOG2, LOG10, LOGBASE, ABS = 24, 25, 26, 27, 28, 29, 30, 31
EQ, NE, LT, GT, LE, GE, AND, OR, NOT, NEG = 32, 33, 34, 35, 36, 37, 38, 39, 40, 41
ROUND_DIGITS, FLOOR, CEILING, PMIN, PMAX, PMIN_NARM, PMAX_NARM = 42, 43, 44, 45, 46, 47, 48
LOGRATIO, PVALUE = 10, 11


def _operand(v, n):
    a = np.atleast_1d(np.asarray(v, dtype=np.float64))
    if a.shape[0] != n:
        a = np.full(n, a[0])
    return np.ascontiguousarray(a)


def ew(code, x, y=None):
    """f(x) or f(x, y) elementwise by the core; scalars give a float, arrays a float64 array of the same shape (the other operand: that shape or one number)."""
    shape = next((np.shape(v) for v in (x, y) if v is not None and np.ndim(v) > 1), None)
    if shape is not None:
        x, y = (v if v is None or np.ndim(v) == 0 else np.broadcast_to(np.asarray(v, dtype=np.float64), shape).reshape(-1) for v in (x, y))
        return ew(code, x, y).reshape(shape)
    xa = np.atleast_1d(np.asarray(x, dtype=np.float64))
    ya = None if y is None else np.atleast_1d(np.asarray(y, dtype=np.float64))
    n = 0 if (xa.shape[0] == 0 or (ya is not None and ya.shape[0] == 0)) else max(xa.shape[0], 1 if ya is None else ya.shape[0])
    out = np.empty(n)
    xs = _operand(xa, n) if n else np.empty(0)
    ys = _operand(ya, n) if (ya is not None and n) else (np.empty(0) if ya is not None else None)
    check(lib.sc_elementwise(code, n, xs, ys if ys is not None else xs, out), "elementwise arithmetic")
    scalar = np.ndim(x) == 0 and (y is None or np.ndim(y) == 0)
    return float(out[0]) if scalar else out
