"""The pieces of the printed reports of fits: tables, numbers with fixed decimals, intervals, p-values and the line of the methods
(r/R/zz-output.R, .method_lines of r/R/references.R)."""
import math

import numpy as np

from . import _ew
from . import _format as fmt
from ._references import BIB


def text(v):
    """as.character() of a column."""
    a = np.asarray(v)
    if a.dtype.kind == "f":
        return [fmt.as_character_num(x) for x in a]
    return [str(x) for x in a.tolist()]


def table_lines(columns, indent=2):
    """A table as lines: the first column to the left, the others to the right, two spaces between. columns: dict from heading to values,
    or pairs where a heading occurs twice."""
    cells = [[name, *text(v)] for name, v in (columns.items() if isinstance(columns, dict) else columns)]
    if len(cells[0]) == 1:
        return []
    width = [max(map(len, c)) for c in cells]
    return [" " * indent + "  ".join(c[i].rjust(w) if j else c[i].ljust(w) for j, (c, w) in enumerate(zip(cells, width))) for i in range(len(cells[0]))]


def num(x, digits=3):
    """Fixed decimals; a value of 1e7 or more in absolute size in scientific notation (a diverging hazard ratio has hundreds of digits)."""
    return ["-" if not math.isfinite(v) else f"{v:.2e}" if abs(v) >= 1e7 else f"{v:.{digits}f}" for v in np.atleast_1d(np.asarray(x, dtype=np.float64)).tolist()]


def pct(level):
    return fmt.format_real([_ew.ew(_ew.MUL, level, 100)], trim=True)[0] + "%"


def pval(p):
    return ["-" if math.isnan(v) else "<0.001" if v < 0.001 else f"{v:.3f}" for v in np.atleast_1d(np.asarray(p, dtype=np.float64)).tolist()]


def ci_text(lower, upper, digits=2):
    return [f"{a} to {b}" for a, b in zip(num(lower, digits), num(upper, digits))]


def trimmed(x, missing="NA"):
    """format(x, trim = TRUE), a missing value as `missing`."""
    return fmt.format_real(x, trim=True, na=missing)


def method_lines(keys):
    """The sources in short form, wrapped as strwrap(width = 100) does with unbreakable citations (their inner spaces have no width there)."""
    short = [BIB[k][0].replace(" ", "\x01") for k in dict.fromkeys(keys) if k in BIB]
    if not short:
        return []
    lines, now, width = [], "", 0
    for word in f"Methods: {'; '.join(short)}. Full references: sx_references(fit).".split(" "):
        size = len(word) - word.count("\x01")
        if now and width + 1 + size > 99:
            lines.append(now)
            now, width = "  " + word, 2 + size
        else:
            now, width = (f"{now} {word}", width + 1 + size) if now else (word, size)
    return [s.replace("\x01", " ") for s in [*lines, now]]
