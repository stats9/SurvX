"""Text output identical to R's: format(), as.character() of numbers, print() of vectors, named vectors,
data frames and lists (options(digits = 7, width = 80, scipen = 0)).

Based on formatReal() of R's src/main/format.c: the number of significant digits (at most `digits`) that every
finite value needs is found, the common number of decimals follows, and fixed notation is used unless
scientific is narrower.
"""
import math

import numpy as np

WIDTH = 80
DIGITS = 7


def _parts(x, digits):
    """(kpower, nsig) of |x| rounded to `digits` significant digits."""
    if x == 0.0:
        return 0, 1
    mant, ex = f"{abs(x):.{digits - 1}e}".split("e")
    sig = mant.replace(".", "").rstrip("0")
    return int(ex), max(1, len(sig))


def format_real(values, digits=DIGITS, trim=False, na="NA"):
    """format() of a numeric vector: strings of a common width (right-justified) unless trim."""
    xs = [float(v) for v in values]
    fin = [x for x in xs if math.isfinite(x)]
    neg = 0
    rgt = mxsl = mxns = 0
    mxe, mne = -10 ** 9, 10 ** 9
    mxl = -10 ** 9
    have = False
    for x in fin:
        k, nsig = _parts(x, digits)
        ng = 1 if x < 0 else 0
        left = k + 1
        sleft = ng + (1 if left <= 0 else left)
        rgt = max(rgt, nsig - k - 1)
        mxl = max(mxl, left)
        mxsl = max(mxsl, sleft) if have else sleft
        mxns = max(mxns, nsig)
        mxe, mne = max(mxe, k), min(mne, k)
        neg = max(neg, ng)
        have = True
    out = []
    if have:
        if mxl < 0:
            mxsl = 1 + neg
        rgt = max(rgt, 0)
        wF = mxsl + rgt + (1 if rgt else 0)
        e = 2 if (mxe >= 100 or mne <= -100) else 1
        d = mxns - 1
        wE = neg + (1 if d > 0 else 0) + d + 4 + e
        fixed = wF <= wE
    for x in xs:
        if math.isnan(x):
            s = na          # one NaN in NumPy: a missing value (R's NA) prints as NA
        elif math.isinf(x):
            s = "Inf" if x > 0 else "-Inf"
        elif fixed:
            s = f"{x:.{rgt}f}"
        else:
            s = f"{x:.{d}e}"
        out.append(s)
    if trim:
        return out
    w = max((len(s) for s in out), default=0)
    return [s.rjust(w) for s in out]



def as_character_num(x):
    """as.character() of one number (15 significant digits, scientific when it is narrower)."""
    x = float(x)
    if math.isnan(x):
        return "NA"
    if 1e-3 <= abs(x) < 1e5:                         # never scientific in this range; the shortest decimals, when there are at most 15 digits
        s = repr(x)
        if len(s) <= 16:
            return s.removesuffix(".0")
    return format_real([x], digits=15, trim=True)[0]


def _quote(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def print_strings(strs, quote=False, width=WIDTH):
    """print() of a character vector."""
    strs = [_quote(s) if quote else s for s in strs]
    n = len(strs)
    if n == 0:
        return "character(0)"
    w = max(len(s) for s in strs)
    lab = len(f"[{n}]")
    per = max(1, (width - lab) // (w + 1))
    lines = []
    for i in range(0, n, per):
        row = "".join(" " + s.ljust(w) for s in strs[i:i + per])
        lines.append(f"[{i + 1}]".rjust(lab) + row)
    return "\n".join(lines)


def print_numeric(values, width=WIDTH, digits=DIGITS):
    """print() of a numeric vector."""
    strs = format_real(values, digits)
    n = len(strs)
    if n == 0:
        return "numeric(0)"
    w = len(strs[0])
    lab = len(f"[{n}]")
    per = max(1, (width - lab) // (w + 1))
    return "\n".join(f"[{i + 1}]".rjust(lab) + "".join(" " + s for s in strs[i:i + per]) for i in range(0, n, per))


def print_named(values, names, width=WIDTH, digits=DIGITS):
    """print() of a named numeric vector."""
    strs = format_real(values, digits)
    n = len(strs)
    if n == 0:
        return "named numeric(0)"
    w = max(max(len(s) for s in strs), max(len(str(a)) for a in names))
    per = max(1, width // (w + 1))
    lines = []
    for i in range(0, n, per):
        lines.append("".join(str(a).rjust(w) + " " for a in names[i:i + per]))
        lines.append("".join(s.rjust(w) + " " for s in strs[i:i + per]))
    return "\n".join(lines)


def format_column(col, digits=DIGITS):
    a = np.asarray(col)
    if a.dtype.kind == "f":
        return format_real(a, digits)
    if a.dtype.kind in "iu":
        s = [str(int(v)) for v in a]
    elif a.dtype.kind == "b":
        s = ["TRUE" if v else "FALSE" for v in a]
    else:
        s = [str(v) for v in a]
    w = max((len(x) for x in s), default=0)
    return [x.rjust(w) for x in s]


def print_frame(names, columns, rownames, width=WIDTH, digits=DIGITS):
    """print() of a data frame: right-justified columns, left-justified row names, wrapped before a line would reach the width."""
    n = len(rownames)
    if not names:
        return f"data frame with 0 columns and {n} rows"
    if n == 0:
        return "[1] " + " ".join(names) + "\n<0 rows> (or 0-length row.names)"
    cells = [format_column(c, digits) for c in columns]
    widths = [max(len(nm), max(len(x) for x in c)) for nm, c in zip(names, cells)]
    rw = max(len(r) for r in rownames)
    blocks, cur, used = [], [], rw
    for j, w in enumerate(widths):
        if cur and used + 1 + w >= width:
            blocks.append(cur); cur, used = [], rw
        cur.append(j); used += 1 + w
    blocks.append(cur)
    lines = []
    for b in blocks:
        lines.append(" " * rw + "".join(" " + names[j].rjust(widths[j]) for j in b))
        for i in range(n):
            lines.append(rownames[i].ljust(rw) + "".join(" " + cells[j][i].rjust(widths[j]) for j in b))
    return "\n".join(lines)
