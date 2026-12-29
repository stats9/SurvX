"""Result containers that print as R prints the same objects (a named vector, a data frame, a list)."""
from collections.abc import Mapping

import numpy as np

from . import _ew
from . import _format as fmt
from ._rvalues import Char, Factor, length, take
from ._result import Generics, Result, UndefinedMethodError


def need_pandas(what):
    try:
        import pandas
    except ImportError:
        raise ImportError(f"{what} returns a pandas data frame and pandas is not installed: pip install pandas. "
                          "Without it, the columns are read with table['name'] or table.to_dict()") from None
    return pandas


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


class NamedMatrix:
    """A matrix with names of its rows and columns, such as the covariance matrix of a fit; ``to_frame()`` gives a pandas data frame.
    ``names`` is None when the rows have no names (one row per subject). ``attrs`` holds what belongs to the matrix, such as the times of its rows."""

    def __init__(self, values, names, columns=None, attrs=None):
        self.values = np.asarray(values, dtype=np.float64)
        self.names, self.columns = None if names is None else [str(a) for a in names], [str(a) for a in (names if columns is None else columns)]
        self.attrs = dict(attrs or {})
        if self.values.shape != (len(self.values) if names is None else len(self.names), len(self.columns)):
            raise ValueError("values and names must have the same size")

    @property
    def shape(self):
        return self.values.shape

    def __len__(self):
        return len(self.values)

    def __array__(self, dtype=None, copy=None):
        return self.values if dtype is None else self.values.astype(dtype)

    def __getitem__(self, key):
        if isinstance(key, str):                             # a column, as in a data frame
            return self.values[:, self.columns.index(key)]
        if isinstance(key, tuple) and len(key) == 2:
            row, col = (names.index(k) if isinstance(k, str) else k for k, names in zip(key, (self.names, self.columns)))
            return self.values[row, col]
        return self.values[key]

    def to_frame(self):
        return need_pandas("to_frame()").DataFrame(self.values, index=self.names, columns=self.columns)

    def __eq__(self, other):
        return (isinstance(other, NamedMatrix) and self.names == other.names and self.columns == other.columns
                and np.array_equal(self.values, other.values, equal_nan=True))

    __hash__ = None

    def __repr__(self):
        if self.values.size == 0 and len(self.columns) == 0:
            return "<0 x 0 matrix>"                                              # as print() in R
        return fmt.print_frame(self.columns, list(self.values.T), [f"[{i + 1},]" for i in range(len(self))] if self.names is None else self.names)


class Table:
    """A data frame: named columns of equal length, row names 1..n, and R-style attributes (`attrs`)."""

    _record = None           # what was run (methods_used()), for a table that is the result of a function

    def __init__(self, columns, attrs=None, record=None):
        self._record = record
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
        """A column by its name in R ("n.risk"), or with the dots replaced (n_risk)."""
        if key not in self._cols and isinstance(key, str):
            for k in self._cols:
                if k.replace(".", "_") == key:
                    return self._cols[k]
            raise KeyError(f"{key!r}; the columns are {', '.join(self._cols)}")
        return self._cols[key]

    def __contains__(self, key):
        return key in self._cols

    def to_dict(self):
        return {k: v.copy() for k, v in self._cols.items()}

    def to_frame(self):
        """The table as a pandas data frame (row names 1, 2, ...), its attributes in ``attrs``."""
        pd = need_pandas("to_frame()")
        df = pd.DataFrame(self.to_dict())
        df.index = pd.RangeIndex(1, len(df) + 1)
        df.attrs.update({k: v for k, v in self.attrs.items()})
        return df

    def __repr__(self):
        n = len(self)
        return fmt.print_frame(self.names, [self._cols[k] for k in self.names], [str(i + 1) for i in range(n)])


class Columns(dict):
    """The columns of a data set, a dict from the name to the values: numbers in a numpy array, a categorical with its levels in their order, texts. It is
    accepted as ``data`` by every function of the package; ``to_frame()`` gives a pandas data frame."""

    def __init__(self, columns=(), nrow=None):
        super().__init__(columns)
        self.nrow = length(next(iter(self.values()))) if self else int(nrow or 0)

    def take(self, rows):
        """Some rows, by their positions or by a mask."""
        rows = np.asarray(rows)
        return Columns({k: take(v, rows) for k, v in self.items()}, np.count_nonzero(rows) if rows.dtype.kind == "b" else len(rows))

    def without(self, names):
        return Columns({k: v for k, v in self.items() if k not in names}, self.nrow)

    def to_frame(self):
        """The data as a pandas data frame; a categorical keeps its levels."""
        pd = need_pandas("to_frame()")

        def one(v):
            if isinstance(v, Factor):
                if v.logical:
                    return v.codes == 1 if (v.codes >= 0).all() else pd.array(v.codes == 1, dtype="boolean")
                return pd.Categorical.from_codes(v.codes, categories=v.levels, ordered=v.ordered)
            return v.values if isinstance(v, Char) else v
        return pd.DataFrame({k: one(v) for k, v in self.items()}, index=pd.RangeIndex(self.nrow))

    def shown(self, rows=None, numbers=True):
        """The rows as lines, as print() of R writes a data frame."""
        d = self if rows is None else self.take(rows)
        cols = [["NA" if a is None else a for a in v.labels()] if isinstance(v, Factor) else ["<NA>" if a is None else a for a in v.values] if isinstance(v, Char) else v for v in d.values()]
        return fmt.print_frame(list(d), cols, [str(i + 1) if numbers else "" for i in range(d.nrow)])

    def __repr__(self):
        if self.nrow <= 20 or not self:
            return self.shown()
        return self.shown(np.arange(10)) + f"\n... ({self.nrow} rows, {len(self)} columns)"


def stack(tables, label="group"):
    """One table below the other, with the name of each in the first column unless label is None (R: do.call(rbind, ...) of the curves of a fit)."""
    parts = list(tables.values())
    first = {} if label is None else {label: np.array([k for k, t in tables.items() for _ in range(len(t))], dtype=object)}
    return Table({**first, **{c: np.concatenate([t[c] for t in parts]) for c in parts[0].names}})


class Curves(dict):
    """The curves of a fit: a dict from the group to its Table; ``attrs`` holds what belongs to all of them (the simultaneous band)."""

    def __init__(self, tables=(), attrs=None):
        super().__init__(tables)
        self.attrs = dict(attrs or {})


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


class SurvXTest(Generics, RList):
    """The result of a test (R: class SurvXTest): a named list, printed as a short report. The elements are read by name:
    result["p.value"] or result.p_value."""
    _r_class = "SurvXTest"

    def to_frame(self):
        raise UndefinedMethodError('as.data.frame() is not defined for the result of a test; take its elements, e.g. result["statistic"] and result["p.value"]')

    to_frame.__survx_undefined__ = True

    def __repr__(self):
        return "\n".join(_test_lines(self))


class FitSummary(Result):
    """The result of ``summary()`` of a fit: ``text`` (the lines that are printed), ``tables`` (a dict of the tables behind them),
    ``coefficients`` (the table returned by ``coef()`` and ``to_frame()``) and ``model_call``."""
    _r_class = "FitSummary"
    _slots = ("model_call", "coefficients", "tables", "text")

    def __repr__(self):
        return "\n".join(self.text)

    def coef(self):
        """The table of the estimates."""
        return self.coefficients

    def to_frame(self):
        """The table of the estimates as a pandas data frame."""
        return self.coefficients.to_frame()


def _pval(p, digits=4):
    """format.pval(p, digits, eps = 1e-4)."""
    if np.isnan(p):
        return "not computed"
    return "< 1e-04" if p < 1e-4 else fmt.format_real([p], digits, trim=True)[0]


def _test_lines(x, digits=4):
    """print.SurvXTest of r/R/tests-print.R."""
    num = lambda v: fmt.format_real(np.atleast_1d(_ew.ew(_ew.SIGNIF, np.atleast_1d(np.asarray(v, dtype=np.float64)), digits)))       # format(signif(v, digits))
    out = [x["method"]]
    if x.get("cause") is not None:
        out.append(f"  cause: {x['cause']} ")
    if x.get("t0") is not None:
        out.append(f"  time t0: {num(x['t0'])[0]} ")
    if x.get("statistic") is not None:
        out.append("  statistic = " + ", ".join(num(x["statistic"])) + (f" on {x['df']} df" if x.get("df") is not None else "")
                   + (f", p = {_pval(x['p.value'])}" if np.size(x["p.value"]) == 1 else ""))
    if x.get("observed") is not None:
        obs, exp = x["observed"], x["expected"]
        out += ["", fmt.print_frame(["group", "observed", "expected"], [np.array(obs.names, dtype=object), obs.values, np.array(num(exp.values), dtype=object)],
                                    [""] * len(obs))]
    if x.get("estimates") is not None:
        t = x["estimates"]
        out += ["", fmt.print_frame(t.names, [t[k] for k in t.names], [""] * len(t), digits=digits)]
    if x.get("z") is not None:                       # Pepe and Mori test
        out.append(f"  difference of the weighted areas = {num(x['estimate'])[0]} (se {num(x['se'])[0]}), integrated up to {num(x['tau'])[0]}; "
                   f"groups {' and '.join(x['groups'])}")
    if x.get("interval") is not None:                # area between the curves
        out.append(f"  integrated from {num(x['interval'][0])[0]} to {num(x['interval'][1])[0]}; {x['B']} bootstrap replicates ({x['multiplier']} multipliers)")
    if x.get("difference") is not None:              # restricted mean times lost
        e, level = x["estimate"], fmt.format_real([_ew.ew(_ew.MUL, x["level"], 100)])[0] + "% interval"
        out += ["", "  restricted mean time lost:", repr(NamedVector(_ew.ew(_ew.SIGNIF, e.values, digits), e.names))]
        if np.size(x["tau"]) == 1:
            low, high = x["conf.int"]
            out.append(f"  difference = {num(x['difference'])[0]} (se {num(x['se'])[0]}), {level} {num(low)[0]} to {num(high)[0]}")
        else:
            t, m = x["by_tau"], x["max_z"]
            out += ["", f"  difference at each horizon ({level}s):", fmt.print_frame(t.names, [t[k] for k in t.names], [""] * len(t), digits=digits),
                    f"  largest |z| = {num(m['statistic'])[0]}, p = {_pval(m['p.value'])} ({m['B']} simulated draws); critical value of the simultaneous bands "
                    f"{num(m['critical'])[0]}"]
    return out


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
