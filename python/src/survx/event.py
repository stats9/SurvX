"""Event() and Interval(): the outcome objects of the model formulas (r/R/event.R)."""
import numpy as np

from . import _format as fmt
from ._errors import InvalidInputError, InvalidTypeError, check
from ._lib import lib
from ._validate import _is_pandas_categorical, numeric_vector

_TOL = float(np.sqrt(np.finfo(float).eps))      # sqrt(.Machine$double.eps)


def timefix_values(v, tol=_TOL):
    """Times that differ only by rounding error are made equal (relative to the two times themselves; time_fix() of the core); returns (values, changed)."""
    v = np.ascontiguousarray(v, dtype=np.float64).copy()
    changed = np.zeros(1, dtype=np.int32)
    check(lib.sc_timefix(len(v), v, float(tol), changed), "time values")
    return v, bool(changed[0])


def _status_values(status, n_time):
    if _is_pandas_categorical(status):           # a factor: the first level is censoring
        codes = np.asarray(status.cat.codes if hasattr(status, "cat") else status.codes).astype(float)
        codes[codes < 0] = np.nan
        return codes
    return numeric_vector(status, "status", allow_bool=True)


class _Matrix:
    """Shared row/column behaviour of Event and Interval: an n x k float matrix with column names."""
    _cols = ()

    def __init__(self, values):
        self.values = np.asarray(values, dtype=np.float64)

    def __len__(self):
        return self.values.shape[0]

    @property
    def columns(self):
        return list(self._cols_now())

    def _cols_now(self):
        return self._cols

    def to_numpy(self):
        return self.values.copy()

    def __array__(self, dtype=None, copy=None):
        return self.values if dtype is None else self.values.astype(dtype)

    def _col_index(self, j):
        names = self._cols_now()
        def one(c):
            if isinstance(c, str):
                if c not in names:
                    raise KeyError(f"no column {c!r}; columns are {list(names)}")
                return names.index(c)
            return c
        if isinstance(j, (list, tuple)):
            return [one(c) for c in j]
        return one(j)

    def __getitem__(self, key):
        """x[i]: the rows (an object of the same class); x[i, j]: those columns as a plain matrix (R's drop = FALSE)."""
        if isinstance(key, tuple):
            i, j = key
            rows = self.values[[int(i)] if isinstance(i, (int, np.integer)) else i]
            jj = self._col_index(j)
            return rows[:, [jj] if isinstance(jj, (int, np.integer)) else jj]
        if isinstance(key, (int, np.integer)):
            return self._new(self.values[[int(key)]])
        if isinstance(key, (list, np.ndarray)) and np.asarray(key).dtype == bool and len(key) != len(self):
            raise InvalidInputError(f"a logical index must have one value per row: length {len(key)}, expected {len(self)}")
        return self._new(self.values[key])

    def _new(self, values):
        obj = object.__new__(type(self))
        obj.values = np.asarray(values, dtype=np.float64).reshape(-1, self.values.shape[1])
        obj._post_new(self)
        return obj

    def _post_new(self, parent):
        pass

    def is_na(self):
        """is.na(): one logical per row, TRUE if any column is missing."""
        return np.isnan(self.values).any(axis=1)

    def __str__(self):
        return repr(self)

    def print(self):
        """Prints the object and returns it."""
        print(self)
        return self


class Event(_Matrix):
    """The outcome of a model formula: observed time, status (0 censored, 1, 2, ... event types) and optional
    delayed entry. Event(time, status, entry=None, timefix=True) is R's Event(); `status=None` is R's missing status
    (every subject has the event). A pandas categorical status is a factor whose first level is censoring.

    Rows are selected with ev[i] (Python indices); ev[i, j] gives those columns as a matrix.
    """
    _r_class, __survx_r_name__, __survx_choices__ = "SurvXEvent", "Event", {}

    def __init__(self, time, status=None, entry=None, timefix=True):
        t = numeric_vector(time, "time")
        n = len(t)
        s = np.ones(n) if status is None else _status_values(status, n)
        if len(t) != len(s):
            raise InvalidInputError("time and status differ in length")
        ok = ~np.isnan(t) & ~np.isnan(s)
        complete = bool(ok.all())
        t_ok, s_ok = (t, s) if complete else (t[ok], s[ok])
        if (t_ok < 0).any():
            raise InvalidInputError("negative times")
        if (s_ok < 0).any() or (s_ok != np.round(s_ok)).any():
            raise InvalidInputError("status must be 0, 1, 2, ..."
                                    + ("; delayed entry is written Event(time, status, entry = entry), with the entry time last" if entry is not None else ""))
        cols = [t, s]
        self._has_entry = entry is not None
        if entry is not None:
            try:
                e = numeric_vector(entry, "entry")
            except InvalidTypeError:
                raise InvalidInputError("entry must be numeric and as long as time") from None
            if len(e) != n:
                raise InvalidInputError("entry must be numeric and as long as time")
            ok = ok & ~np.isnan(e)
            if np.any(e[ok] < 0):
                raise InvalidInputError("negative entry times")
            if np.any(e[ok] >= t[ok]):
                raise InvalidInputError("entry must be smaller than time for every subject")
            cols.append(e)
        y = np.column_stack(cols)
        if not isinstance(timefix, (bool, np.bool_)):
            raise InvalidTypeError("timefix must be True or False")
        if timefix:
            y = self._timefix(y)
        super().__init__(y)

    def _cols_now(self):
        return ("time", "status", "entry")[: self.values.shape[1]]

    @staticmethod
    def _timefix(y):
        k = 3 if y.shape[1] >= 3 else 1
        cols = [0, 2][:1] if k == 1 else [0, 2]
        v, changed = timefix_values(np.concatenate([y[:, c] for c in cols]))
        if not changed:
            return y
        y = y.copy()
        n = y.shape[0]
        for q, c in enumerate(cols):
            y[:, c] = v[q * n:(q + 1) * n]
        if y.shape[1] >= 3:
            ok = np.isfinite(y[:, 2]) & np.isfinite(y[:, 0])
            if np.any(y[ok, 2] >= y[ok, 0]):
                raise InvalidInputError("entry and time differ only by rounding error for some subject (an interval of length 0); "
                                        "correct the data or use Event(..., timefix=False)")
        return y

    @property
    def time(self):
        return self.values[:, 0]

    @property
    def status(self):
        return self.values[:, 1]

    @property
    def entry(self):
        return self.values[:, 2] if self.values.shape[1] >= 3 else None

    def format(self):
        """The strings print() shows: 8+ (censored), 5 (event), 3 (2) (a cause when there are several),
        (65, 71] with delayed entry."""
        y = self.values
        st = y[:, 1]
        n = len(y)
        mx = np.nanmax(st) if np.any(~np.isnan(st)) else -np.inf
        s = []
        for v in st:
            if np.isnan(v):
                s.append("NA")                       # R: ifelse(NA, ...) is NA, pasted as "NA"
            elif v == 0:
                s.append("+")
            elif v == 1 and mx <= 1:
                s.append("")
            else:
                s.append(" (" + fmt.as_character_num(v) + ")")
        tt = fmt.format_real(y[:, 0])
        if y.shape[1] >= 3:
            en = fmt.format_real(y[:, 2])
            tt = ["(" + en[i] + ", " + tt[i].strip() + "]" for i in range(n)]
        return [tt[i] + s[i] for i in range(n)]

    def __repr__(self):
        return fmt.print_strings(self.format()) if len(self) else "SurvXEvent(0 rows)"


class Interval(_Matrix):
    """Interval-censored event times: left = last event-free time, right = first time with the event
    (None/NaN/inf: right-censored; left 0 or NaN: left-censored; right == left: exact). `cause` (1, 2, ...) is the
    event type of the subjects with an event. Columns: left, right, status."""
    _cols = ("left", "right", "status")
    _r_class, __survx_r_name__, __survx_choices__ = "SurvXInterval", "Interval", {}

    def __init__(self, left, right, cause=None):
        L = numeric_vector(left, "left")
        R = numeric_vector(right, "right")
        if len(L) != len(R):
            raise InvalidInputError("left and right differ in length")
        L = np.where(np.isnan(L), 0.0, L)
        R = np.where(np.isnan(R), np.inf, R)
        if np.any(L < 0) or np.any(R < 0):
            raise InvalidInputError("negative times")
        if np.any(~np.isfinite(L)):
            raise InvalidInputError("left must be finite (use right = Inf for right censoring)")
        if np.any(R < L):
            raise InvalidInputError("right must be at least left for every subject")
        if np.any(R == 0):
            raise InvalidInputError("an event at time 0 (right = 0): times must be positive")
        ev = np.isfinite(R)
        st = ev.astype(np.float64)
        if cause is not None:
            if _is_pandas_categorical(cause):
                c = np.asarray(cause.cat.codes if hasattr(cause, "cat") else cause.codes).astype(float) + 1.0
                c[c < 1] = np.nan
            else:
                c = numeric_vector(cause, "cause", allow_bool=True)
            if len(c) != len(L):
                raise InvalidInputError("cause must be as long as left")
            ce = c[ev]
            if np.any(np.isnan(ce) | (ce < 1) | (ce != np.round(ce))):
                raise InvalidInputError("cause must be 1, 2, ... for every subject with an event (finite right)")
            st[ev] = ce
        super().__init__(np.column_stack([L, R, st]))

    @property
    def left(self):
        return self.values[:, 0]

    @property
    def right(self):
        return self.values[:, 1]

    @property
    def status(self):
        return self.values[:, 2]

    def format(self):
        """as R's format(): 4+ right-censored, 3 exact, (2, 5] interval, (0, 5] left-censored; ' (k)' with causes."""
        L, R, s = self.values[:, 0], self.values[:, 1], self.values[:, 2]
        if not len(L):
            return []
        fl = fmt.format_real(L, trim=True)
        fr = fmt.format_real(R, trim=True)
        out = []
        for i in range(len(L)):
            if not np.isfinite(R[i]):
                out.append(fl[i] + "+")
            elif L[i] == R[i]:
                out.append(fl[i])
            else:
                out.append("(" + fl[i] + ", " + fr[i] + "]")
        if max(float(np.max(s)), 0.0) > 1:
            out = [out[i] + " (" + fmt.as_character_num(s[i]) + ")" if s[i] > 0 else out[i] for i in range(len(out))]
        return out

    def as_character(self):
        return self.format()

    def __repr__(self):
        return fmt.print_strings(self.format()) if len(self) else "SurvXInterval(0 rows)"
