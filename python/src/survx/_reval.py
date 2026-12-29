"""Evaluation of the variables of a formula on the data.

Variables are read from ``data`` only (there is no formula environment in Python). The functions that R would
look up are a fixed list: I, factor, as.factor, as.numeric, as.integer, log, log2, log10, log1p, exp, sqrt, abs, c, ns /
splines::ns, round, floor, ceiling, pmin, pmax, ifelse, cut, scale, poly, interaction, droplevels (_rfunctions.py),
Event, Interval, and, where the caller allows them, strata, cluster, frailty and tt.
"""
import difflib
import warnings

import numpy as np

from . import _ew
from ._errors import InvalidInputError, InvalidTypeError, check
from ._lib import lib
from ._rlang import FormulaError, Lit, Num, Str, Sym, call_name, deparse, qualified_name
from ._rargs import (_MISSING, _REQ, _flag, _is_scalar, _logical_from_float, _math_arg, _num_operand, _real, _same_length, _vector,
                     _whole, bind)
from ._rvalues import (Char, Factor, Matrix, as_column, as_factor, as_numeric, column_names, describe, factor_fn, interaction,
                       level_text)
from ._rfunctions import FUNCS as _BASE_FUNCS, NAMES as _BASE_NAMES
from .event import Event, Interval

_LIT = {"TRUE": True, "FALSE": False, "NA": np.nan, "NULL": None, "Inf": np.inf, "NaN": np.nan}


class Env:
    """The data a formula is evaluated on, the stored state of data-dependent bases and the functions allowed."""

    def __init__(self, data, specials=False, state=None, train=True):
        if data is None:
            raise InvalidInputError("data is required: the variables of the formula are read from data only")
        try:
            self.names = [str(k) for k in column_names(data)]
            self._get = lambda k: data[k]
        except AttributeError:
            raise InvalidTypeError("data must be a pandas DataFrame or a dict of columns, not "
                                   f"{type(data).__name__}") from None
        self._raw = {str(k): k for k in column_names(data)}
        self.specials, self.train = specials, train
        self.top = None            # the expression of the variable being evaluated: only a call that IS the variable stores or uses state
        self.state = {} if state is None else state
        self._cache = {}

    def get(self, name):
        if name not in self._cache:
            if name not in self._raw:
                near = difflib.get_close_matches(name, self.names, n=1, cutoff=0.6)
                shown = ", ".join(self.names[:12]) + (", ..." if len(self.names) > 12 else "")
                raise FormulaError(f"variable '{name}' not found in data" + (f"; did you mean '{near[0]}'?" if near else "")
                                   + f" (columns: {shown})")
            self._cache[name] = as_column(name, self._get(self._raw[name]))
        return self._cache[name]


def _label(node):
    return qualified_name(node) or deparse(node.fn)


# ---------------------------------------------------------------------------------------------- operators
_ARITH = {"+": _ew.ADD, "-": _ew.SUB, "*": _ew.MUL, "/": _ew.DIV, "^": _ew.POW, "%%": _ew.MOD, "%/%": _ew.IDIV}
_CMP = {"==": _ew.EQ, "!=": _ew.NE, "<": _ew.LT, ">": _ew.GT, "<=": _ew.LE, ">=": _ew.GE}


def _is_text(v):
    return isinstance(v, (str, Char)) or (isinstance(v, Factor) and not v.logical)


def _text_items(v):
    if isinstance(v, str):
        return v
    if isinstance(v, Char):
        return v.values
    if isinstance(v, Factor):
        return v.labels()
    a = np.atleast_1d(np.asarray(v, dtype=np.float64))
    return np.array([None if np.isnan(x) else level_text(float(x)) for x in a], dtype=object)


def _compare(op, a, b):
    if _is_text(a) or _is_text(b):
        if op not in ("==", "!="):
            raise InvalidTypeError(f"'{op}' is not supported for character and factor operands; use == or !=")
        xs = np.atleast_1d(np.asarray(_text_items(a), dtype=object))
        ys = np.atleast_1d(np.asarray(_text_items(b), dtype=object))
        _same_length(xs, ys, op)
        xs, ys = np.broadcast_arrays(xs, ys)
        na = np.array([p is None or q is None for p, q in zip(xs, ys)], dtype=bool)
        eq = np.array([p == q for p, q in zip(xs, ys)], dtype=bool)
        res = eq if op == "==" else ~eq
        return Factor(np.where(na, -1, res.astype(np.int32)), ["FALSE", "TRUE"], logical=True)
    x, y = _num_operand(a, op), _num_operand(b, op)
    _same_length(x, y, op)
    return _logical_from_float(_ew.ew(_CMP[op], x, y))


def _logic_operand(v, op):
    if isinstance(v, Factor) and v.logical:
        return as_numeric(v)
    if _is_scalar(v) or (isinstance(v, np.ndarray) and v.ndim == 1):
        return np.atleast_1d(np.asarray(v, dtype=np.float64))
    raise InvalidTypeError(f"operations are possible only for numeric and logical types, not for a {describe(v)} ('{op}')")


def _logic(op, a, b):
    x, y = _logic_operand(a, op), _logic_operand(b, op)
    _same_length(x, y, op)
    return _logical_from_float(_ew.ew(_ew.AND if op == "&" else _ew.OR, x, y))


def _in(a, b):
    if _is_text(a) or _is_text(b):
        x = np.atleast_1d(np.asarray(_text_items(a), dtype=object))
        tbl = set(np.atleast_1d(np.asarray(_text_items(b), dtype=object)).tolist())
        res = np.array([p in tbl for p in x])
    else:
        x = np.atleast_1d(np.asarray(_num_operand(a, "%in%"), dtype=np.float64))
        t = np.atleast_1d(np.asarray(_num_operand(b, "%in%"), dtype=np.float64))
        tset, has_na = set(t[~np.isnan(t)].tolist()), bool(np.isnan(t).any())
        res = np.array([(has_na if np.isnan(p) else p in tset) for p in x])
    return Factor(res.astype(np.int32), ["FALSE", "TRUE"], logical=True)


def _combine(args):
    """c(...): numbers and logicals give a numeric vector, any string gives a character vector."""
    args = [a for a in args if a is not None]
    if any(_is_text(a) for a in args):
        items = []
        for a in args:
            it = _text_items(a)
            items += list(np.atleast_1d(np.asarray(it, dtype=object)))
        return Char(np.array(items, dtype=object))
    parts = [np.atleast_1d(np.asarray(_num_operand(a, "c"), dtype=np.float64)) for a in args]
    return np.concatenate(parts) if parts else np.empty(0)


# ---------------------------------------------------------------------------------------------- functions
def _warn_nan(out, x, node):
    new = np.isnan(out) & ~np.isnan(x)
    if np.any(new):
        warnings.warn(f"NaNs produced in {deparse(node)}", RuntimeWarning, stacklevel=3)


def _unary_math(code, warn=True):
    def run(env, node, args, names):
        x = _math_arg(bind(node, args, names, [("x", _REQ)])["x"])
        out = _ew.ew(code, x)
        if warn:
            _warn_nan(np.atleast_1d(out), np.atleast_1d(x), node)
        return out
    return run


def _log(env, node, args, names):
    b = bind(node, args, names, [("x", _REQ), ("base", _MISSING)])
    x = _math_arg(b["x"])
    out = _ew.ew(_ew.LOG, x) if b["base"] is _MISSING else _ew.ew(_ew.LOGBASE, x, _math_arg(b["base"]))
    _warn_nan(np.atleast_1d(out), np.atleast_1d(x), node)
    return out


def _identity(env, node, args, names):
    return bind(node, args, names, [("x", _REQ)])["x"]


def _as_factor(env, node, args, names):
    return as_factor(bind(node, args, names, [("x", _REQ)])["x"])


def _factor(env, node, args, names):
    b = bind(node, args, names, [("x", _REQ), ("levels", None), ("labels", None), ("exclude", _MISSING), ("ordered", None)])
    if b["exclude"] is not _MISSING and not (isinstance(b["exclude"], float) and np.isnan(b["exclude"])):
        raise FormulaError("factor(): only exclude = NA is supported")
    x = b["x"]
    if _is_scalar(x):
        x = np.array([float(x)])
    return factor_fn(x, b["levels"], b["labels"], None if b["ordered"] is None else _flag(b["ordered"], "ordered"))


def _as_numeric(env, node, args, names):
    return as_numeric(bind(node, args, names, [("x", _REQ)])["x"], deparse(node))


def _as_integer(env, node, args, names):
    """R's as.integer(): the number without its decimals, towards zero."""
    x = as_numeric(bind(node, args, names, [("x", _REQ)])["x"], deparse(node))
    if np.isinf(x).any() or (np.abs(np.nan_to_num(x)) >= 2 ** 31).any():
        raise FormulaError(f"{deparse(node)}: as.integer() takes numbers below 2^31")
    return np.where(x < 0, _ew.ew(_ew.CEILING, x), _ew.ew(_ew.FLOOR, x))


def _ns(env, node, args, names):
    """splines::ns(x, df, knots, intercept, Boundary.knots), the basis computed by the core (sc_ns_basis).

    Fitting stores the knots, the boundary knots and the intercept flag under the text of the call; evaluation on new
    data uses them (R's predvars / makepredictcall)."""
    b = bind(node, args, names, [("x", _REQ), ("df", None), ("knots", None), ("intercept", False), ("Boundary.knots", _MISSING)])
    x = _vector(_real(b["x"], "ns(): x"))
    key = deparse(node)
    top = env.top is node                      # R's makepredictcall sees only the call that is the variable itself
    if not env.train and top:
        st = env.state.get(key)
        if st is None:
            raise FormulaError(f"no stored basis for {key}: it was not part of the fitted formula")
        knots, bk, intercept = st["knots"], st["boundary"], st["intercept"]
    else:
        intercept = _flag(b["intercept"], "intercept")
        has_bk = b["Boundary.knots"] is not _MISSING
        bk = np.array(_vector(_real(b["Boundary.knots"], "ns(): Boundary.knots")), dtype=np.float64) if has_bk else np.zeros(2)
        if bk.shape != (2,):
            raise FormulaError(f"{key}: Boundary.knots must have two values")
        nik = 0
        if b["df"] is not None and b["knots"] is None:
            nik = _whole(b["df"], "df") - 1 - int(intercept)
            if nik < 0:
                warnings.warn(f"'df' was too small; have used {1 + int(intercept)}", RuntimeWarning, stacklevel=2)
                nik = 0
        knots = np.empty(nik)
        rc = lib.sc_ns_knots(len(x), np.ascontiguousarray(x), nik, int(has_bk), bk, knots)
        if rc == -2:
            raise FormulaError(f"{key}: the knots cannot be placed: x is constant, has no finite values or none inside the boundary "
                               "knots, or the boundary knots are not finite and distinct")
        check(rc, "natural spline knots")
        if b["knots"] is not None:
            knots = np.array(_vector(_real(b["knots"], "ns(): knots")), dtype=np.float64)
    q = len(knots) + 1 + int(intercept)
    out = np.empty((len(x), q))
    rc = lib.sc_ns_basis(len(x), np.ascontiguousarray(x), len(knots), np.ascontiguousarray(knots, dtype=np.float64),
                         float(bk[0]), float(bk[1]), int(intercept), out)
    if rc == -2:
        raise FormulaError(f"{key}: the knots must be distinct and strictly inside the boundary knots "
                           f"[{bk[0]:g}, {bk[1]:g}] (knots: {', '.join(f'{k:g}' for k in knots) or 'none'}); "
                           "use a smaller df, or give knots")
    check(rc, "natural spline basis")
    if env.train and top:
        env.state[key] = {"knots": np.array(knots, dtype=np.float64), "boundary": np.array(bk, dtype=np.float64),
                          "intercept": intercept}
    return Matrix(out, [str(i + 1) for i in range(q)], cls="ns")


def _time_vector(v, what):
    if _is_scalar(v) or (isinstance(v, np.ndarray) and v.ndim == 1):
        return _vector(_real(v, what))
    if isinstance(v, Factor) and v.logical:
        return as_numeric(v)
    raise InvalidTypeError(f"{what} must be numeric, not a {describe(v)}")


def _status_vector(v, what):
    if isinstance(v, Factor) and not v.logical:                  # a factor: the first level is censoring
        out = v.codes.astype(np.float64)
        out[v.codes < 0] = np.nan
        return out
    return _time_vector(v, what)


def _event(env, node, args, names):
    b = bind(node, args, names, [("time", _REQ), ("status", None), ("entry", None), ("timefix", True)])
    return Event(_time_vector(b["time"], "time"),
                 None if b["status"] is None else _status_vector(b["status"], "status"),
                 None if b["entry"] is None else _time_vector(b["entry"], "entry"),
                 timefix=_flag(b["timefix"], "timefix"))


def _interval(env, node, args, names):
    b = bind(node, args, names, [("left", _REQ), ("right", _REQ), ("cause", None)])
    cause = None
    if b["cause"] is not None:
        c = b["cause"]
        cause = (_status_vector(c, "cause") + 1.0) if isinstance(c, Factor) and not c.logical else _time_vector(c, "cause")
    return Interval(_time_vector(b["left"], "left"), _time_vector(b["right"], "right"), cause)


def _offset(env, node, args, names):
    return bind(node, args, names, [("object", _REQ)])["object"]


def _strata(env, node, args, names):
    sep, parts = ", ", []
    for a, n in zip(args, names):
        if n == "sep":
            if not isinstance(a, str):
                raise FormulaError("strata(): sep must be a string")
            sep = a
        else:
            parts.append(a)
    if not parts:
        raise FormulaError("strata() needs at least one variable")
    return as_factor(parts[0]) if len(parts) == 1 else interaction(parts, drop=True, sep=sep)


def _cluster(env, node, args, names):
    return bind(node, args, names, [("x", _REQ)])["x"]


def _tt(env, node, args, names):
    x = bind(node, args, names, [("x", _REQ)])["x"]
    if _is_scalar(x) or (isinstance(x, np.ndarray) and x.ndim == 1) or (isinstance(x, Factor) and x.logical):
        return x if isinstance(x, np.ndarray) else (np.array([float(x)]) if _is_scalar(x) else as_numeric(x))
    raise FormulaError("tt() needs a numeric covariate; for a factor, create 0/1 indicator variables")


_FUNCS = {"I": _identity, "offset": _offset, "as.factor": _as_factor, "factor": _factor, "as.numeric": _as_numeric, "as.integer": _as_integer,
          "as.double": _as_numeric, "log": _log, "log2": _unary_math(_ew.LOG2), "log10": _unary_math(_ew.LOG10),
          "log1p": _unary_math(_ew.LOG1P), "exp": _unary_math(_ew.EXP, warn=False), "sqrt": _unary_math(_ew.SQRT),
          "abs": _unary_math(_ew.ABS, warn=False), "ns": _ns, "splines::ns": _ns, "Event": _event, "Interval": _interval}
_FUNCS.update(_BASE_FUNCS)
_SPECIALS = {"strata": _strata, "cluster": _cluster, "frailty": _cluster, "tt": _tt}


def supported_functions(specials):
    names = ["I", "factor", "as.factor", "as.numeric", "as.integer", "log", "log2", "log10", "log1p", "exp", "sqrt", "abs", "c",
             "ns (or splines::ns)", *_BASE_NAMES, "Event", "Interval"]
    return names + (["strata", "cluster", "frailty", "tt"] if specials else [])


_OPERATORS = set(_ARITH) | {"(", "==", "!=", "<", ">", "<=", ">=", "&", "|", "!", "%in%"}


def evaluate(node, env):
    """The value of an expression: float or bool scalar, float array, Factor, Char, Matrix, Event or Interval."""
    if isinstance(node, Sym):
        return env.get(node.name)
    if isinstance(node, Num):
        return node.value
    if isinstance(node, Str):
        return node.value
    if isinstance(node, Lit):
        return _LIT[node.name]
    name, q = call_name(node), qualified_name(node)
    plain = all(n is None for n in node.names)
    if name == "c":
        return _combine([evaluate(a, env) for a in node.args])
    if name in _OPERATORS and plain:
        args = [evaluate(a, env) for a in node.args]
        if name == "(" and len(args) == 1:
            return args[0]
        if name in _ARITH and len(args) == 2:
            x, y = _num_operand(args[0], name), _num_operand(args[1], name)
            _same_length(x, y, name)
            return _ew.ew(_ARITH[name], x, y)
        if name in ("==", "!=", "<", ">", "<=", ">=") and len(args) == 2:
            return _compare(name, args[0], args[1])
        if name in ("&", "|") and len(args) == 2:
            return _logic(name, args[0], args[1])
        if name == "!" and len(args) == 1:
            return _logical_from_float(_ew.ew(_ew.NOT, _logic_operand(args[0], "!")))
        if name == "%in%" and len(args) == 2:
            return _in(args[0], args[1])
    if name in ("-", "+") and len(node.args) in (1, 2) and plain:
        args = [_num_operand(evaluate(a, env), name) for a in node.args]
        if len(args) == 2:
            _same_length(args[0], args[1], name)
            return _ew.ew(_ARITH[name], args[0], args[1])
        return _ew.ew(_ew.NEG, args[0]) if name == "-" else args[0]
    handler = _FUNCS.get(q) or (_SPECIALS.get(q) if env.specials else None)
    if handler is None:
        raise FormulaError(f"could not find function \"{q or deparse(node.fn)}\" in {deparse(node)}; the functions available in "
                           f"a formula are {', '.join(supported_functions(env.specials))}")
    return handler(env, node, [evaluate(a, env) for a in node.args], list(node.names))
