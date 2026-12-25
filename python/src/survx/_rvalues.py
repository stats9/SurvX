"""Values of model-frame variables and the factor operations R applies to them (as.factor, factor, interaction)."""
import numbers
import warnings

import numpy as np

from ._errors import InvalidInputError, InvalidTypeError
from ._format import as_character_num
from .event import _Matrix as Outcome


class Factor:
    """A factor (or an R logical, ``logical=True``): int32 codes starting at 0, -1 for a missing value."""
    __slots__ = ("codes", "levels", "ordered", "logical")

    def __init__(self, codes, levels, ordered=False, logical=False):
        self.codes = np.asarray(codes, dtype=np.int32)
        self.levels = list(levels)
        self.ordered, self.logical = bool(ordered), bool(logical)

    def __len__(self):
        return len(self.codes)

    def is_na(self):
        return self.codes < 0

    def take(self, idx):
        return Factor(self.codes[idx], self.levels, self.ordered, self.logical)

    def labels(self):
        """The level of every element as a string (None for a missing value)."""
        lv = np.array(self.levels + [None], dtype=object)
        return lv[np.where(self.codes < 0, len(self.levels), self.codes)]


class Char:
    """A character vector: an object array of str, None for a missing value."""
    __slots__ = ("values",)

    def __init__(self, values):
        self.values = np.asarray(values, dtype=object)

    def __len__(self):
        return len(self.values)

    def is_na(self):
        return np.array([v is None for v in self.values], dtype=bool)

    def take(self, idx):
        return Char(self.values[idx])


class Matrix:
    """A numeric matrix variable (a spline basis): n x k floats and optional column names."""
    __slots__ = ("values", "colnames", "cls")

    def __init__(self, values, colnames=None, cls=None):
        self.values = np.asarray(values, dtype=np.float64)
        self.colnames = None if colnames is None else list(colnames)
        self.cls = cls                                    # "ns" or "poly" for the bases of those functions: R keeps the class

    def __len__(self):
        return self.values.shape[0]

    def is_na(self):
        return np.isnan(self.values).any(axis=1)

    def take(self, idx):
        return Matrix(self.values[idx], self.colnames)


def is_na_scalar(v):
    return v is None or (isinstance(v, float) and v != v) or type(v).__name__ in ("NAType", "NaTType")


def level_text(v):
    if isinstance(v, (bool, np.bool_)):
        return "TRUE" if v else "FALSE"
    if isinstance(v, numbers.Real):
        return as_character_num(float(v))
    return str(v)


def _logical(flags):
    """Factor of an R logical from True/False/None items."""
    codes = np.array([-1 if f is None else int(bool(f)) for f in flags], dtype=np.int32)
    return Factor(codes, ["FALSE", "TRUE"], logical=True)


def describe(v):
    if isinstance(v, Factor):
        return "logical" if v.logical else ("ordered factor" if v.ordered else "factor")
    if isinstance(v, Char):
        return "character"
    if isinstance(v, Matrix):
        return "matrix"
    if isinstance(v, np.ndarray):
        return "numeric"
    return type(v).__name__


def column_names(data):
    """The names of the columns of the data: a data frame of pandas, a dict or the like has keys(), a data frame of polars has columns only."""
    return list(data.keys() if hasattr(data, "keys") else data.columns)


def is_data(v):
    """A data frame of pandas or polars, or a dict of columns (or another object with keys())."""
    return hasattr(v, "keys") or type(v).__module__.split(".")[0] == "polars" and hasattr(v, "get_columns")


def as_column(name, raw):
    """A user's data column as a model-frame value: float64 array, Factor, Char, Matrix or an Event/Interval."""
    if isinstance(raw, (Outcome, Factor, Char, Matrix)):
        return raw
    dtype = getattr(raw, "dtype", None)
    if dtype is not None and getattr(dtype, "name", "") == "category":
        cat = raw.cat if hasattr(raw, "cat") else raw
        codes = np.asarray(cat.codes, dtype=np.int32)
        return Factor(codes, [level_text(c) for c in cat.categories], bool(cat.ordered))
    if type(dtype).__module__.split(".")[0] == "polars" and hasattr(dtype, "categories") and type(dtype).__name__ == "Enum":       # its categories are the levels, in their order
        levels = [str(v) for v in dtype.categories]
        place = {v: i for i, v in enumerate(levels)}
        return Factor(np.array([-1 if v is None else place[v] for v in raw.to_list()], dtype=np.int32), levels, False)
    if hasattr(raw, "to_numpy") and not isinstance(raw, np.ndarray):
        raw = raw.to_numpy()
    if isinstance(raw, (str, bytes)):
        raw = [raw]
    a = np.asarray(raw)
    if a.ndim == 0:
        a = a.reshape(1)
    k = a.dtype.kind
    if a.ndim == 2 and k in "iuf":
        return Matrix(a.astype(np.float64))
    if a.ndim != 1:
        raise InvalidTypeError(f"invalid type for variable '{name}': an array with {a.ndim} dimensions")
    if k in "iuf":
        return a.astype(np.float64)
    if k == "b":
        return _logical(a.tolist())
    if k in "US":
        return Char(a.astype(object))
    if k == "O":
        items = a.tolist()
        present = [v for v in items if not is_na_scalar(v)]
        if not present:
            return np.full(len(items), np.nan)
        if all(isinstance(v, (bool, np.bool_)) for v in present):
            return _logical([None if is_na_scalar(v) else bool(v) for v in items])
        if all(isinstance(v, numbers.Real) and not isinstance(v, (bool, np.bool_)) for v in present):
            return np.array([np.nan if is_na_scalar(v) else float(v) for v in items])
        if all(isinstance(v, str) for v in present):
            return Char(np.array([None if is_na_scalar(v) else v for v in items], dtype=object))
    raise InvalidTypeError(f"invalid type ({a.dtype}) for variable '{name}': use numbers, booleans, strings or categoricals")


def length(v):
    if isinstance(v, np.ndarray):
        return v.shape[0]
    if isinstance(v, (Factor, Char, Matrix, Outcome)):
        return len(v)
    return 1


def row_na(v):
    """True for the rows with a missing value (R's is.na on a matrix variable: any column)."""
    if isinstance(v, np.ndarray):
        return np.isnan(v)
    if isinstance(v, Outcome):
        na = np.isnan(np.asarray(v.values))
        return na.any(axis=1) if na.any() else np.zeros(len(na), dtype=bool)
    return v.is_na()


def take(v, idx):
    if isinstance(v, np.ndarray):
        return v[idx]
    if isinstance(v, Outcome):
        return v[np.asarray(idx)]
    return v.take(idx)


# ---------------------------------------------------------------------------------------------- factors
def sorted_levels(values):
    """Distinct non-missing values in R's sort order (numbers by value, strings by code point) as text."""
    u = sorted(set(values))
    return [level_text(v) for v in u]


def as_factor(v):
    """R's as.factor(): a factor stays as it is, a logical keeps the levels that occur."""
    if isinstance(v, Factor) and not v.logical:
        return v
    if isinstance(v, Factor):
        used = sorted(set(int(c) for c in v.codes if c >= 0))
        remap = {c: i for i, c in enumerate(used)}
        return Factor([remap.get(int(c), -1) for c in v.codes], [v.levels[c] for c in used])
    if isinstance(v, Char):
        keys = [x for x in v.values if x is not None]
        levels = sorted_levels(keys)
        pos = {lv: i for i, lv in enumerate(levels)}
        return Factor([-1 if x is None else pos[x] for x in v.values], levels)
    if isinstance(v, np.ndarray) and v.ndim == 1:
        ok = ~np.isnan(v)
        u = np.unique(v[ok])
        codes = np.full(len(v), -1, dtype=np.int32)
        codes[ok] = np.searchsorted(u, v[ok])
        return Factor(codes, [as_character_num(float(x)) for x in u])
    raise InvalidTypeError(f"cannot make a factor from a {describe(v)}")


def factor_fn(x, levels=None, labels=None, ordered=None):
    """R's factor(x, levels, labels, ordered) (exclude = NA)."""
    is_fac = isinstance(x, Factor)
    if isinstance(x, Factor) and x.logical:
        text, na = x.labels(), x.codes < 0
        base_levels = ["FALSE", "TRUE"]
    elif is_fac:
        text, na, base_levels = x.labels(), x.codes < 0, list(x.levels)
    elif isinstance(x, Char):
        text, na = x.values, x.is_na()
        base_levels = None
    elif isinstance(x, np.ndarray) and x.ndim == 1:
        na = np.isnan(x)
        text = np.array([None if n else as_character_num(float(v)) for v, n in zip(x, na)], dtype=object)
        base_levels = None
    else:
        raise InvalidTypeError(f"cannot make a factor from a {describe(x)}")
    if levels is None:
        if is_fac:
            used = sorted(set(int(c) for c in x.codes if c >= 0))
            lev = [base_levels[c] for c in used]
        elif isinstance(x, Char):
            lev = sorted_levels([v for v in x.values if v is not None])
        else:
            lev = [as_character_num(float(v)) for v in np.unique(x[~na])]
    else:
        lev = [level_text(v) for v in _as_list(levels)]
        if len(set(lev)) < len(lev):
            dup = next(v for i, v in enumerate(lev) if v in lev[:i])
            raise InvalidInputError(f"factor level {dup!r} is duplicated")
    pos = {}
    for i, lv in enumerate(lev):
        pos.setdefault(lv, i)
    codes = np.array([-1 if (n or t is None or t not in pos) else pos[t] for t, n in zip(text, na)], dtype=np.int32)
    if labels is None:
        out_labels = lev
    else:
        lab = [level_text(v) for v in _as_list(labels)]
        if len(lab) == len(lev):
            out_labels = lab
        elif len(lab) == 1:
            out_labels = [f"{lab[0]}{i + 1}" for i in range(len(lev))]
        else:
            raise InvalidInputError(f"invalid 'labels': length {len(lab)} should be 1 or {len(lev)}")
    uniq = list(dict.fromkeys(out_labels))
    if len(uniq) < len(out_labels):
        merge = np.array([uniq.index(lb) for lb in out_labels], dtype=np.int32)
        codes = np.where(codes < 0, -1, merge[np.maximum(codes, 0)]).astype(np.int32)
        out_labels = uniq
    return Factor(codes, out_labels, bool(ordered) if ordered is not None else bool(is_fac and x.ordered))


def _as_list(v):
    if isinstance(v, Char):
        return list(v.values)
    if isinstance(v, Factor):
        return list(v.labels())
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, (list, tuple)):
        return list(v)
    return [v]


def droplevels(f):
    known = f.codes >= 0
    if len(f.levels) == 1 and known.any():
        return f
    used = np.unique(f.codes[known])
    if len(used) == len(f.levels):
        return f
    codes = np.where(f.codes < 0, -1, np.searchsorted(used, f.codes))
    return Factor(codes, [f.levels[c] for c in used], f.ordered, f.logical)


def interaction(parts, drop=False, sep=".", lex_order=False):
    """R's interaction(): the levels vary fastest in the first factor (in the last with `lex_order`); `drop` removes the
    combinations that do not occur."""
    facs = [as_factor(p) for p in parts]
    if not facs:
        raise InvalidInputError("No factors specified")
    if drop:
        facs = [droplevels(f) for f in facs]
    n = len(facs[0])
    if any(len(f) != n for f in facs):
        raise InvalidInputError("the factors differ in length")
    labels = list(facs[0].levels)
    codes = facs[0].codes.astype(np.int64)
    na = facs[0].codes < 0
    for f in facs[1:]:
        k, m = len(labels), len(f.levels)
        if lex_order:
            labels = [f"{a}{sep}{b}" for a in labels for b in f.levels]
            codes = codes * m + f.codes.astype(np.int64)
        else:
            labels = [f"{a}{sep}{b}" for b in f.levels for a in labels]
            codes = codes + k * f.codes.astype(np.int64)
        na = na | (f.codes < 0)
    uniq = list(dict.fromkeys(labels))
    if len(uniq) < len(labels):
        merge = np.array([uniq.index(lb) for lb in labels], dtype=np.int64)
        codes = merge[np.where(na, 0, codes)]
        labels = uniq
    codes = np.where(na, -1, codes)
    out = Factor(codes, labels)
    return droplevels(out) if drop else out


def as_numeric(v, node_text=""):
    """R's as.numeric(): factor codes (1, 2, ...), logicals as 0/1, numbers as they are, strings parsed."""
    if isinstance(v, np.ndarray) and v.ndim == 1:
        return v
    if isinstance(v, Factor):
        out = v.codes.astype(np.float64) + (0.0 if v.logical else 1.0)
        out[v.codes < 0] = np.nan
        return out
    if isinstance(v, Char):
        out = np.full(len(v), np.nan)
        bad = False
        for i, s in enumerate(v.values):
            if s is None:
                continue
            try:
                out[i] = float(s)
            except ValueError:
                bad = True
        if bad:
            warnings.warn(f"NAs introduced by coercion{(' in ' + node_text) if node_text else ''}", RuntimeWarning, stacklevel=2)
        return out
    raise InvalidTypeError(f"cannot coerce a {describe(v)} to numeric")
