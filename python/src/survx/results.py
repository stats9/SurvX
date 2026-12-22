"""Result containers that print as R prints the same objects (a named vector, a data frame, a list)."""
from collections.abc import Mapping

import numpy as np

from . import _format as fmt


class NamedVector:
    """A named numeric vector (R: c(brier = 0.2, brier_null = 0.25, ipa = 0.2))."""

    def __init__(self, values, names):
        self.values = np.asarray(values, dtype=np.float64)
        self.names = [str(a) for a in names]
        if self.values.ndim != 1 or len(self.values) != len(self.names):
            raise ValueError("values and names must have the same length")

    def __len__(self):
        return len(self.values)

    def __iter__(self):
        return iter(self.values)

    def __array__(self, dtype=None, copy=None):
        return self.values if dtype is None else self.values.astype(dtype)

    def __getitem__(self, key):
        if isinstance(key, str):
            if key not in self.names:
                raise KeyError(key)
            return float(self.values[self.names.index(key)])
        return self.values[key]

    def to_dict(self):
        return {a: float(v) for a, v in zip(self.names, self.values)}

    def __eq__(self, other):
        return isinstance(other, NamedVector) and self.names == other.names and np.array_equal(self.values, other.values, equal_nan=True)

    __hash__ = None

    def __repr__(self):
        return fmt.print_named(self.values, self.names)


class Table:
    """A data frame: named columns of equal length, row names 1..n, and R-style attributes (`attrs`)."""

    def __init__(self, columns, attrs=None):
        self._cols = {str(k): np.asarray(v) for k, v in columns.items()}
        n = {len(v) for v in self._cols.values()}
        if len(n) > 1:
            raise ValueError("columns differ in length")
        self.attrs = dict(attrs or {})

    @property
    def names(self):
        return list(self._cols)

    def __len__(self):
        return len(next(iter(self._cols.values()))) if self._cols else 0

    @property
    def shape(self):
        return (len(self), len(self._cols))

    def __getitem__(self, key):
        return self._cols[key]

    def __contains__(self, key):
        return key in self._cols

    def to_dict(self):
        return {k: v.copy() for k, v in self._cols.items()}

    def to_frame(self):
        import pandas as pd
        df = pd.DataFrame(self.to_dict())
        df.index = pd.RangeIndex(1, len(df) + 1)
        df.attrs.update({k: v for k, v in self.attrs.items()})
        return df

    def __repr__(self):
        n = len(self)
        return fmt.print_frame(self.names, [self._cols[k] for k in self.names], [str(i + 1) for i in range(n)])


class RList(dict):
    """A named list (R: list(method = ..., statistic = ...)). Keys are R's names, such as "p.value";
    the attribute form replaces the dot: result.p_value."""

    def __getattr__(self, name):
        for key in (name, name.replace("_", ".")):
            if key in self:
                return self[key]
        raise AttributeError(name)

    def __repr__(self):
        out = []
        for k, v in self.items():
            out.append(f"${k}\n{_print_value(v)}\n")
        return "\n".join(out)


def _print_value(v):
    if isinstance(v, NamedVector):
        return repr(v)
    if isinstance(v, str):
        return fmt.print_strings([v], quote=True)
    if isinstance(v, (bool, np.bool_)):
        return "[1] " + ("TRUE" if v else "FALSE")
    if isinstance(v, (int, np.integer)):
        return f"[1] {int(v)}"
    if isinstance(v, (float, np.floating)):
        return fmt.print_numeric([v])
    if isinstance(v, Mapping):
        return repr(v)
    if v is None:
        return "NULL"
    return repr(v)
