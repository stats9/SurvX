"""The base and stats functions a formula may call, besides the arithmetic of _reval.py: round, floor, ceiling, pmin, pmax,
ifelse, cut, scale, poly, interaction and droplevels.

Every number is produced by the core (ADR-010): round, floor, ceiling, pmin and pmax by ``sc_elementwise``, the breaks and
the intervals of cut by ``sc_cut_breaks`` and ``sc_bincode``, scale by ``sc_scale``, poly by ``sc_poly_fit`` and
``sc_poly_predict``. What stays here is the choosing and the layout: ifelse picks values, the labels of cut are text,
interaction and droplevels work on factor levels. scale and poly store what R's ``makepredictcall`` stores (centres and scales,
the coefficients of the polynomials) under the text of the call, so that new data are transformed with the fitted values.
"""
import numpy as np

from . import _ew
from ._errors import InvalidInputError, InvalidTypeError, check
from ._lib import lib
from ._rargs import _MISSING, _REQ, _flag, _is_scalar, _logical_from_float, _math_arg, _real, _same_length, _vector, _whole, bind
from ._rlang import FormulaError, deparse
from ._rvalues import Char, Factor, Matrix, _as_list, as_numeric, describe, droplevels, factor_fn, interaction, level_text


def _length(v):
    return v.shape[0] if isinstance(v, np.ndarray) else 1


# ---------------------------------------------------------------------------------------------- round, floor, ceiling
def _round(env, node, args, names):
    b = bind(node, args, names, [("x", _REQ), ("digits", 0.0)])
    x, d = _math_arg(b["x"]), _math_arg(b["digits"])
    _same_length(x, d, "round")
    return _ew.ew(_ew.ROUND_DIGITS, x, d)


def _unary(code):
    def run(env, node, args, names):
        return _ew.ew(code, _math_arg(bind(node, args, names, [("x", _REQ)])["x"]))
    return run


# ---------------------------------------------------------------------------------------------- pmin, pmax
def _pminmax(is_max):
    fname = "pmax" if is_max else "pmin"

    def run(env, node, args, names):
        narm, vals = False, []
        for a, n in zip(args, names):
            if n == "na.rm":
                narm = _flag(a, "na.rm")
            else:
                vals.append(a)
        if not vals:
            raise FormulaError("no arguments")
        xs = []
        for v in vals:
            if not (_is_scalar(v) or (isinstance(v, np.ndarray) and v.ndim == 1) or (isinstance(v, Factor) and v.logical)):
                raise InvalidTypeError(f"{fname}() in a formula takes numbers and logicals, not a {describe(v)}")
            xs.append(_real(v, fname))
        lens = {_length(x) for x in xs} - {1}
        if len(lens) > 1:
            raise InvalidInputError(f"the arguments of '{fname}' differ in length ({', '.join(str(k) for k in sorted(lens))})")
        if 0 in lens:
            return np.empty(0)
        code = (_ew.PMAX_NARM if is_max else _ew.PMIN_NARM) if narm else (_ew.PMAX if is_max else _ew.PMIN)
        out = xs[0]
        for x in xs[1:]:
            out = _ew.ew(code, out, x)
        return out
    return run


# ---------------------------------------------------------------------------------------------- ifelse
_TEXT_LOGICAL = {"TRUE": 1.0, "true": 1.0, "True": 1.0, "T": 1.0, "FALSE": 0.0, "false": 0.0, "False": 0.0, "F": 0.0}


def _test_values(v):
    """R's coercion of the test of ifelse() to logical: 0, 1 or NaN (the comparison with 0 is the core's)."""
    if isinstance(v, Factor) and v.logical:
        return as_numeric(v)
    if _is_scalar(v) or (isinstance(v, np.ndarray) and v.ndim == 1):
        a = np.atleast_1d(np.asarray(v, dtype=np.float64))
        return _ew.ew(_ew.NE, a, np.zeros(1)) if a.shape[0] else a
    if isinstance(v, (str, Char)):
        items = [v] if isinstance(v, str) else list(v.values)
        return np.array([np.nan if s is None else _TEXT_LOGICAL.get(s, np.nan) for s in items])
    raise InvalidTypeError(f"ifelse(): the test must be logical or numeric, not a {describe(v)}")


def _branch(v, what):
    """(type, values) of a branch of ifelse(): logical < numeric < character; a factor gives its integer codes."""
    if isinstance(v, Factor):
        a = as_numeric(v)
        return ("lgl" if v.logical else "num"), a
    if isinstance(v, (bool, np.bool_)):
        return "lgl", np.array([float(v)])
    if _is_scalar(v):
        return "num", np.array([float(v)])
    if isinstance(v, np.ndarray) and v.ndim == 1:
        return "num", v
    if isinstance(v, str):
        return "chr", np.array([v], dtype=object)
    if isinstance(v, Char):
        return "chr", v.values
    raise InvalidTypeError(f"ifelse(): '{what}' must be logical, numeric or character, not a {describe(v)}")


def _recycle(vals, n):
    if len(vals) == 0:
        return np.full(n, np.nan) if vals.dtype != object else np.full(n, None, dtype=object)
    return vals[np.arange(n) % len(vals)]


def _ifelse(env, node, args, names):
    b = bind(node, args, names, [("test", _REQ), ("yes", _REQ), ("no", _REQ)])
    t = _test_values(b["test"])
    n = t.shape[0]
    is_t, is_f = t == 1.0, t == 0.0
    ty, yv = _branch(b["yes"], "yes")
    tn, nv = _branch(b["no"], "no")
    used = ["lgl"] + ([ty] if is_t.any() else []) + ([tn] if is_f.any() else [])
    rank = {"lgl": 0, "num": 1, "chr": 2}
    kind = max(used, key=rank.get)
    yy, nn = _recycle(yv, n), _recycle(nv, n)
    if kind == "chr":
        def text(vals, typ):
            if typ == "chr":
                return vals
            if typ == "lgl":
                return np.array([None if np.isnan(x) else ("TRUE" if x else "FALSE") for x in vals], dtype=object)
            return np.array([None if np.isnan(x) else level_text(float(x)) for x in vals], dtype=object)
        out = np.full(n, None, dtype=object)
        out[is_t] = text(yy, ty)[is_t]
        out[is_f] = text(nn, tn)[is_f]
        return Char(out)
    out = np.full(n, np.nan)
    out[is_t] = yy[is_t].astype(np.float64)
    out[is_f] = nn[is_f].astype(np.float64)
    return _logical_from_float(out) if kind == "lgl" else out


# ---------------------------------------------------------------------------------------------- cut
def _formatc(values, digits):
    """formatC(values, digits = digits, width = 1): C's %g; R writes the special values together, padded to one width
    (so the break Inf next to -Inf becomes " Inf")."""
    out = ["%.*g" % (max(int(digits), 0), v + 0.0) if np.isfinite(v) else None for v in values]
    special = [("NaN" if np.isnan(v) else ("Inf" if v > 0 else "-Inf")) for v, o in zip(values, out) if o is None]
    width = max((len(s) for s in special), default=0)
    padded = iter(s.rjust(width) for s in special)
    return [o if o is not None else next(padded) for o in out]


def _cut(env, node, args, names):
    b = bind(node, args, names, [("x", _REQ), ("breaks", _REQ), ("labels", None), ("include.lowest", False), ("right", True),
                                 ("dig.lab", 3), ("ordered_result", False)])
    x = b["x"]
    if isinstance(x, (bool, np.bool_)) or not (_is_scalar(x) or (isinstance(x, np.ndarray) and x.ndim == 1)):
        raise FormulaError("'x' must be numeric")
    xv = np.ascontiguousarray(_vector(x), dtype=np.float64)
    right, lowest = _flag(b["right"], "right"), _flag(b["include.lowest"], "include.lowest")
    ordered = _flag(b["ordered_result"], "ordered_result")
    dig_lab = _whole(b["dig.lab"], "dig.lab")
    br = b["breaks"]
    if not (_is_scalar(br) or (isinstance(br, np.ndarray) and br.ndim == 1)):
        raise InvalidTypeError(f"cut(): breaks must be numeric, not a {describe(br)}")
    bv = _vector(_real(br, "cut(): breaks"))
    if bv.shape[0] == 1:
        k = float(bv[0])
        if np.isnan(k) or k < 2:
            raise FormulaError("invalid number of intervals")
        nb = int(k + 1)
        breaks = np.empty(nb)
        rc = lib.sc_cut_breaks(len(xv), xv, nb, breaks)
        if rc in (-2, -3):
            raise FormulaError(f"'{'from' if rc == -2 else 'to'}' must be a finite number")
        check(rc, "cut breaks")
    else:
        breaks = np.sort(bv[~np.isnan(bv)]).astype(np.float64)
        nb = breaks.shape[0]
        if nb < 2:
            raise FormulaError("cut(): breaks must have at least two values")
        if nb > 1 and (_ew.ew(_ew.EQ, breaks[1:], breaks[:-1]) == 1.0).any():
            raise FormulaError("'breaks' are not unique")
    codes_only, labels = False, b["labels"]
    if labels is None:
        ok, ch = False, []
        for dig in range(dig_lab, max(12, dig_lab) + 1):
            ch = _formatc(breaks, dig)
            ok = all(ch[i] != ch[i + 1] for i in range(nb - 1))
            if ok:
                break
        if ok:
            lo, hi = ("(", "]") if right else ("[", ")")
            labels = [f"{lo}{ch[i]},{ch[i + 1]}{hi}" for i in range(nb - 1)]
            if lowest:
                if right:
                    labels[0] = "[" + labels[0][1:]
                else:
                    labels[-1] = labels[-1][:-1] + "]"
        else:
            labels = [f"Range_{i + 1}" for i in range(nb - 1)]
    elif isinstance(labels, (bool, np.bool_)):
        if labels:
            raise FormulaError("number of intervals and length of 'labels' differ")
        codes_only = True
    else:
        labels = _as_list(labels)
        if len(labels) != nb - 1:
            raise FormulaError("number of intervals and length of 'labels' differ")
    out = np.empty(len(xv), dtype=np.int32)
    check(lib.sc_bincode(len(xv), xv, nb, np.ascontiguousarray(breaks), int(right), int(lowest), out), "cut intervals")
    code = np.where(out < 0, np.nan, out.astype(np.float64) + 1.0)
    if codes_only:
        return code
    return factor_fn(code, np.arange(1, nb, dtype=np.float64), labels, ordered)


# ---------------------------------------------------------------------------------------------- scale
def _scale_spec(v, p, what):
    """(mode, values) of the center or scale argument: 0 FALSE, 1 TRUE, 2 numbers (one per column)."""
    if isinstance(v, (bool, np.bool_)):
        return (1 if v else 0), np.zeros(p)
    if _is_scalar(v) or (isinstance(v, np.ndarray) and v.ndim == 1):
        a = np.ascontiguousarray(_vector(v), dtype=np.float64)
        if a.shape[0] != p:
            raise FormulaError(f"length of '{what}' must equal the number of columns of 'x'")
        return 2, a
    raise InvalidTypeError(f"scale(): {what} must be TRUE, FALSE or numbers, not a {describe(v)}")


def _scale(env, node, args, names):
    b = bind(node, args, names, [("x", _REQ), ("center", True), ("scale", True)])
    x, key = b["x"], deparse(node)
    cls = x.cls if isinstance(x, Matrix) else None
    stateful = env.top is node and cls is None         # makepredictcall.default stores for a call that is the variable and has no class
    if isinstance(x, Matrix):
        M, cn = x.values, x.colnames
    elif _is_scalar(x) or (isinstance(x, np.ndarray) and x.ndim == 1) or (isinstance(x, Factor) and x.logical):
        M, cn = _vector(_real(x, "scale(): x")).reshape(-1, 1), None
    else:
        raise InvalidTypeError("'x' must be numeric or complex")
    n, p = M.shape
    if n < 1:
        raise InvalidInputError("scale(): 'x' has no rows")
    if env.train or not stateful:
        cmode, cval = _scale_spec(b["center"], p, "center")
        smode, sval = _scale_spec(b["scale"], p, "scale")
    else:
        st = env.state.get(key)
        if st is None:
            raise FormulaError(f"no stored centre and scale for {key}: it was not part of the fitted formula")
        cmode, cval = (2, st["center"]) if st["center"] is not None else (0, np.zeros(p))
        smode, sval = (2, st["scale"]) if st["scale"] is not None else (0, np.zeros(p))
        if (cmode == 2 and cval.shape[0] != p) or (smode == 2 and sval.shape[0] != p):
            raise FormulaError(f"{key}: the stored centre and scale do not fit the {p} columns of the new data")
    out, cout, sout = np.empty((n, p)), np.zeros(p), np.zeros(p)
    check(lib.sc_scale(n, p, np.ascontiguousarray(M, dtype=np.float64), cmode, cval, smode, sval, out, cout, sout), "scale")
    if env.train and stateful:
        env.state[key] = {"center": cout.copy() if cmode else None, "scale": sout.copy() if smode else None}
    return Matrix(out, cn, cls=cls)


# ---------------------------------------------------------------------------------------------- poly
def _poly_values(x, degree, raw, st):
    """The n x degree matrix of poly(x, degree) and the coefficients to store (None for raw)."""
    n = x.shape[0]
    if raw:
        pw = _ew.ew(_ew.POW, np.repeat(x, degree), np.tile(np.arange(1.0, degree + 1), n))
        return pw.reshape(n, degree), None
    out = np.empty((n, degree))
    xc = np.ascontiguousarray(x, dtype=np.float64)
    if st is None:
        alpha, norm2 = np.empty(degree), np.empty(degree + 2)
        rc = lib.sc_poly_fit(n, xc, degree, out, alpha, norm2)
        if rc == -3:
            raise FormulaError("'degree' must be less than number of unique points")
        if rc == -4:
            raise FormulaError("NA/NaN/Inf in foreign function call (arg 1)")
        check(rc, "poly")
        return out, {"alpha": alpha, "norm2": norm2}
    alpha, norm2 = st["alpha"], st["norm2"]
    if alpha.shape[0] != degree or norm2.shape[0] != degree + 2:
        raise FormulaError("poly(): the stored coefficients do not fit the degree")
    check(lib.sc_poly_predict(n, xc, degree, alpha, norm2, out), "poly")
    return out, st


def _poly_vector(v):
    if _is_scalar(v) or (isinstance(v, np.ndarray) and v.ndim == 1) or (isinstance(v, Factor) and v.logical):
        return _vector(_real(v, "poly(): x")).astype(np.float64)
    raise InvalidTypeError(f"poly(): 'x' must be numeric, not a {describe(v)}")


def _poly(env, node, args, names):
    x, dots, kw, pos = None, [], {}, []
    for a, nm in zip(args, names):
        if nm is None:
            pos.append(a)
        elif nm in ("degree", "coefs", "raw", "simple"):
            if nm in kw:
                raise FormulaError(f"formal argument '{nm}' matched by multiple actual arguments in {deparse(node)}")
            kw[nm] = a
        elif nm == "x":
            x = a
        else:
            dots.append(a)
    if x is None:
        if not pos:
            raise FormulaError(f"argument 'x' is missing, with no default, in {deparse(node)}")
        x = pos.pop(0)
    dots = pos + dots
    if kw.get("coefs") is not None:
        raise FormulaError("poly(): coefs cannot be given in a formula; the fit stores them for new data")
    raw = _flag(kw.get("raw", False), "raw")
    _flag(kw.get("simple", False), "simple")
    degree = kw.get("degree", 1.0)
    if len(dots) == 1 and _length(dots[0]) == 1 and (_is_scalar(dots[0]) or isinstance(dots[0], np.ndarray)):
        degree, dots = dots[0], []
    degree = _whole(degree, "degree")
    if degree < 1:
        raise FormulaError("'degree' must be at least 1")
    if degree > 50:
        raise FormulaError("poly(): 'degree' must be at most 50")
    key = deparse(node)
    cols = [x] + dots if not isinstance(x, Matrix) else [x.values[:, j] for j in range(x.values.shape[1])] + dots
    cols = [_poly_vector(c) for c in cols]
    n = cols[0].shape[0]
    if any(c.shape[0] != n for c in cols):
        raise FormulaError("arguments must have the same length")
    top = env.top is node
    fitting = env.train or not top                     # new data use the stored coefficients only for a call that is the variable
    if fitting and not raw and any(np.isnan(c).any() for c in cols):
        raise FormulaError("missing values are not allowed in 'poly'")      # R 4.6 allows them with coefs given and with raw = TRUE
    stored = None if fitting else env.state.get(key)
    if not fitting and not raw and stored is None:
        raise FormulaError(f"no stored coefficients for {key}: it was not part of the fitted formula")
    if len(cols) == 1:
        vals, st = _poly_values(cols[0], degree, raw, stored)
        if env.train and top and st is not None:
            env.state[key] = st
        return Matrix(vals, [str(i + 1) for i in range(degree)], cls="poly")
    nd = len(cols)
    combos = []
    for idx in range((degree + 1) ** nd):                    # expand.grid(0:degree, ...): the first variable varies fastest
        e = [(idx // (degree + 1) ** j) % (degree + 1) for j in range(nd)]
        if 0 < sum(e) <= degree:
            combos.append(e)
    z = np.array(combos, dtype=np.int64)
    res, new_state = None, []
    for i, c in enumerate(cols):
        vals, st = _poly_values(c, degree, raw, None if stored is None else stored[i])
        new_state.append(st)
        part = np.column_stack([np.ones(n), vals])[:, z[:, i]]
        res = part if res is None else _ew.ew(_ew.MUL, res.ravel(), part.ravel()).reshape(res.shape)
    if env.train and top and not raw:
        env.state[key] = new_state
    return Matrix(res, [".".join(str(int(k)) for k in row) for row in z], cls="poly")


# ---------------------------------------------------------------------------------------------- interaction, droplevels
def _interaction(env, node, args, names):
    parts, opts = [], {}
    for a, nm in zip(args, names):
        if nm in ("drop", "sep", "lex.order"):
            opts[nm] = a
        else:
            parts.append(a)
    sep = opts.get("sep", ".")
    if not isinstance(sep, str):
        raise FormulaError("interaction(): sep must be a string")
    for p in parts:
        if isinstance(p, Matrix):
            raise InvalidTypeError("interaction(): a matrix cannot be a factor")
    return interaction(parts, drop=_flag(opts.get("drop", False), "drop"), sep=sep, lex_order=_flag(opts.get("lex.order", False), "lex.order"))


def _droplevels(env, node, args, names):
    x, exclude = _MISSING, _MISSING
    pos = []
    for a, nm in zip(args, names):
        if nm == "exclude":
            exclude = a
        elif nm == "x" or (nm is None and x is _MISSING and not pos):
            x = a
        elif nm is None:
            pos.append(a)
    if x is _MISSING:
        raise FormulaError(f"argument \"x\" is missing, with no default, in {deparse(node)}")
    if exclude is _MISSING and pos:
        exclude = pos[0]
    if exclude is not _MISSING and not (isinstance(exclude, float) and np.isnan(exclude)):
        raise FormulaError("droplevels(): only exclude = NA is supported")
    if isinstance(x, Factor) and not x.logical:
        return droplevels(x)
    cls = "logical" if isinstance(x, (Factor, bool, np.bool_)) else ("character" if isinstance(x, (str, Char)) else "c('double', 'numeric')")
    raise FormulaError(f"no applicable method for 'droplevels' applied to an object of class \"{cls}\"")


FUNCS = {"round": _round, "floor": _unary(_ew.FLOOR), "ceiling": _unary(_ew.CEILING), "pmin": _pminmax(False), "pmax": _pminmax(True),
         "ifelse": _ifelse, "cut": _cut, "scale": _scale, "poly": _poly, "interaction": _interaction, "droplevels": _droplevels}
FUNCS.update({f"base::{k}": v for k, v in list(FUNCS.items()) if k != "poly"})
FUNCS["stats::poly"] = _poly
NAMES = ["round", "floor", "ceiling", "pmin", "pmax", "ifelse", "cut", "scale", "poly", "interaction", "droplevels"]
