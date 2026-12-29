"""landmark(): dynamic prediction by landmarking; ports of r/R/zzc-landmark.R and r/R/zzc-landmark-super.R (ADR-016)."""
import math
import re

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import Unset, UnsetInt, public
from ._errors import InvalidInputError, InvalidTypeError, NoEventsError, check, warn
from ._formula import FormulaError, _all_vars, _one_sided, formula_text, sx_frame, sx_groups, sx_new_offset, sx_new_strata, sx_new_x, terms_formula
from ._lib import lib
from ._models import codes_of, own_cause, time_columns
from ._result import _no
from ._reval import Env, evaluate
from ._rlang import Call, Sym, deparse, parse_expression, parse_formula, symbols
from ._rvalues import Char, Factor, as_column, column_names, droplevels, row_na, take
from ._settings import Record
from ._validate import numeric_vector, scalar, whole
from .binreg import BinRegFit, cifreg_binom
from .csc import CSCFit, csc
from .event import Event
from .finegray import FineGrayFit, _cif, fg
from .nonparametric import VARIANCES as AJ_VARIANCES
from .nonparametric import AJFit, _aj_build, _call_text, _CurveFit
from .results import FitSummary, NamedMatrix, Table, stack

MODELS = ("aj", "fg", "csc", "binom")
OWN = (".lm_time", ".lm_status", ".lm_entry", ".lm_id", ".lm_s")               # the columns of the stacked data


# defaults that model = "aj" does not have (cause) or that depend on the call: `cause is CAUSE` tells that nothing was given
CAUSE, VARIANCE = UnsetInt(1), Unset("greenwood")


def _text(v):
    """format() of one number."""
    return fmt.format_real([v], trim=True)[0]


# ---------------------------------------------------------------------------------------------- the landmark Aalen-Johansen estimate
class LandmarkFit(_CurveFit):
    """The result of :func:`landmark` with ``model="aj"``. Attributes: ``landmarks``, ``horizon`` (or None), ``fits`` (a dict from the text of each landmark
    to its :class:`AJFit`, with the times counted from the landmark), ``K`` (number of causes) and ``level``."""
    _r_class, _fn, _landmark = "LandmarkFit", "landmark", "estimate"
    _slots = ("settings", "model_call", "landmarks", "horizon", "fits", "K", "level")

    def _undefined_text(self, generic):
        return (f"{generic}() is not defined for the result of landmark(), which is an estimator or a table and not a regression model; "
                "use summary(), predict(), to_frame() and plot()")

    def _method_keys(self):
        tested = any(f.tests is not None for f in self.fits.values())
        return ["vanhouwelingen2007", "putter_spitoni2018", "aalen_johansen1978", "andersen1993", *(["gray1988"] if tested else [])]

    def _label(self):
        return ("Landmark Aalen-Johansen estimate of the cumulative incidence given event-free at the landmark"
                + ("" if self.horizon is None else f" (window {_text(self.horizon)})"))

    def __repr__(self):
        out = [self._label()]
        for name, f in self.fits.items():
            c = {k.replace("cause.", "cause "): v for k, v in f.counts.to_dict().items()}
            if len(f.counts) == 1:
                del c["group"]
            out += ["", f"Landmark {name}: subjects at risk and events after it", *_render.table_lines(c)]
        return "\n".join([*out, "", "Use fit.summary(times=...) or fit.predict(times=...) for the cumulative incidence at times since the landmark.", "",
                          *_render.method_lines(self._method_keys())])

    @public()
    def summary(self, times=None):
        """Cumulative incidence of every cause with its interval at chosen times since the landmark (None: round times), one block per landmark."""
        tables, text = {}, [self._label()]
        for name, f in self.fits.items():
            s = f.summary(times=times)
            tables[name] = s.tables
            text += ["", f"Landmark {name}", *s.text[1:]]
        return FitSummary(model_call=self.model_call, coefficients=None, tables=tables, text=text)

    def _stack(self, table_of):
        parts = [table_of(f) for f in self.fits.values()]
        first = np.repeat(self.landmarks, [len(p) for p in parts])
        return Table({"landmark": first, **{k: np.concatenate([p[k] for p in parts]) for k in parts[0].names}})

    @public()
    def predict(self, times=None):
        """The values of summary() as one table: landmark, group, time (since the landmark), n.risk and, for every cause k, cif.k, se.k, lower.k, upper.k."""
        return self._stack(lambda f: f.predict(times=times))

    def to_frame(self):
        """All curves in one pandas data frame, with the columns ``landmark`` and ``group``; the times are counted from the landmark."""
        return self._stack(lambda f: stack(f.curves)).to_frame()

    def plot(self, which=None, **kwargs):
        """Cumulative incidence curves after each landmark, one figure per landmark.

        Parameters
        ----------
        which : float, array-like or None
            Landmark times of the fit that are drawn; None: all.
        **kwargs
            The arguments of the figure of :func:`aj` (cause, layout, risk_table, reference, title, xlab, legend, ax, ...). By default the title names the
            landmark and the horizontal axis is the time since the landmark.

        Returns
        -------
        FigureResult or dict
            The figure when one landmark is drawn, otherwise a dict from the text of each landmark to its figure.
        """
        names = list(self.fits)
        if which is not None:
            v = numeric_vector(np.atleast_1d(which) if np.isscalar(which) else which, "which")
            at = [np.flatnonzero(self.landmarks == k) for k in v]
            if not at or not all(len(k) for k in at):
                raise InvalidInputError(f"which: landmark times of the fit ({', '.join(names)})")
            names = [names[int(k[0])] for k in at]
        if len(names) > 1 and kwargs.get("ax") is not None:
            raise InvalidInputError("ax holds one figure: choose one landmark with which =")
        out = {k: self.fits[k].plot(**{"title": f"Landmark {k}", "xlab": "Time since landmark", **kwargs}) for k in names}
        return out[names[0]] if len(names) == 1 else out


# ---------------------------------------------------------------------------------------------- the supermodels on stacked data
class _With:
    """New data with the landmark time as the column s (the name used by landmark_effect)."""

    def __init__(self, data, s):
        self._data, self._s = data, s

    def keys(self):
        return list(dict.fromkeys([*column_names(self._data), "s"]))

    def __getitem__(self, name):
        if name != "s":
            return self._data[name]
        return np.full(len(self._data[column_names(self._data)[0]]), self._s)


class _Stacked:
    """The stacked data: the columns of the user at the given rows, and the columns of the stacking."""

    def __init__(self, data, rows, own):
        self._data, self._rows, self._own = data, rows, own

    def keys(self):
        return [*(k for k in column_names(self._data) if k not in self._own), *self._own]

    def __getitem__(self, name):
        return self._own[name] if name in self._own else take(as_column(str(name), self._data[name]), self._rows)


class _Super:
    """What the three supermodels have in common: the report, the checks of a prediction, and the generics without a meaning."""
    EXTRA = ("landmarks", "horizon", "effect_text", "n_subjects", "n_stacked", "stacked_per_landmark")
    _landmark = "supermodel"                     # what _models.no_supermodel() asks for
    _window = True                               # the design line names the window

    @classmethod
    def _of(cls, fit, **values):
        """The fit of the stacked data with the design of the landmarks."""
        self = cls.__new__(cls)
        self.__dict__.update(fit.__dict__)
        self.__dict__.update(values)
        return self

    def _undefined_text(self, generic):
        if generic == "plot":
            return "plot() is not defined for a landmark supermodel (its baseline is on the original time scale); use predict(newdata, landmark, times)"
        return super()._undefined_text(generic)

    plot = _no("plot", "plot")

    def _report(self, level, detail):
        """The landmark design, then the report of the model on the stacked rows in the terms of the landmark analysis."""
        window = "" if self.horizon is None or not self._window else f"; window {_text(self.horizon)}"
        head = [f"Landmark supermodel ({self._what()})", f"Landmarks: {', '.join(fmt.format_real(self.landmarks))}{window}",
                f"Subjects {self.n_subjects}, stacked rows {self.n_stacked} (per landmark: {', '.join(map(str, self.stacked_per_landmark))})"]
        if self.effect_text is not None:
            head.append(f"Landmark effect: {self.effect_text} (covariate effects and {'baseline' if self._window else 'intercept'} vary with the landmark time s)")
        head += [f"Variance clustered on the subject ({getattr(self, 'variance', 'robust')})", ""]
        body = []
        for line in super()._report(level, detail):
            line = re.sub(r"^  (Subjects|Rows): ", "  Stacked rows: ", line)
            line = line.replace("  Censoring groups: .lm_s ", "  Censoring groups: the landmarks ")
            line = line.replace("fit.predict() and fit.plot() give absolute risks", "fit.predict(newdata, landmark) gives absolute risks")
            line = line.replace("use predict() for absolute risks", "use predict(newdata, landmark) for absolute risks")
            line = line.replace("predict(fit, newdata)", "predict(fit, newdata, landmark)")
            if line != "Check proportional hazards with ph_test(fit).":
                body.append(line)
        return head + body

    def _at(self, newdata, landmark):
        """The new data at the landmark, and the landmark."""
        if newdata is None:
            raise InvalidInputError("newdata is needed: the covariate values at the landmark")
        s = scalar(landmark, "landmark") if np.size(landmark) == 1 else math.nan
        if not math.isfinite(s) or s < 0:
            raise InvalidInputError("landmark: one finite, non-negative landmark time")
        low, high = self.landmarks[0], self.landmarks[-1]
        if s < low or s > high:
            warn(f"landmark {_text(s)} is outside the landmarks of the fit ({_text(low)} to {_text(high)}): the prediction extrapolates")
        return newdata if self.effect_text is None else _With(newdata, s), s

    def _since(self, times):
        """The times since the landmark; None: the window of the fit."""
        if times is None:
            times = self.horizon
        if times is None:
            raise InvalidInputError("times: the times since the landmark (no horizon was set in the fit)")
        t = np.ascontiguousarray(np.atleast_1d(times), dtype=np.float64)
        if (t <= 0).any():
            raise InvalidInputError("times must be positive")
        if self.horizon is not None and (t > self.horizon).any():
            warn(f"times beyond the horizon of the fit ({_text(self.horizon)}) are extrapolated")
        return t


class LandmarkSuperFit(_Super, FineGrayFit):
    """The result of :func:`landmark` with ``model="fg"``: a :class:`FineGrayFit` on the stacked landmark data, with ``landmarks``, ``horizon``,
    ``effect_text``, ``n_subjects``, ``n_stacked`` and ``stacked_per_landmark``."""
    _r_class = "LandmarkSuperFit"
    _slots = FineGrayFit._slots + _Super.EXTRA

    def _method_keys(self):
        return ["liu2019", "vanhouwelingen2007", "fine_gray1999", "geskus2011", "zhang2011", "lin_wei1989"]

    def _what(self):
        return f"Fine-Gray model for cause {self.cause} on stacked landmark data"

    @public()
    def predict(self, newdata, landmark, times=None, cause=None):
        """The risk of the cause in (landmark, landmark + times] of subjects who are event-free at the landmark (Liu et al. 2019, eq. 4).

        Parameters
        ----------
        newdata : data frame or dict of columns
            Covariate values at the landmark, with the variables of strata() and offset().
        landmark : float
            The landmark time. Outside the landmarks of the fit the prediction extrapolates, with a warning.
        times : array-like or None
            Times since the landmark; None: the horizon of the fit.
        cause : int or None
            Only the cause of the fit is accepted.

        Returns
        -------
        NamedMatrix
            One row per row of newdata and one column per time.
        """
        own_cause(self.cause, cause)
        nd, s = self._at(newdata, landmark)
        u = self._since(times)
        f = self._frame
        X, offset, strata = sx_new_x(f, nd)[0], sx_new_offset(f, nd), sx_new_strata(f, nd)
        beta = self.coefficients.values
        (t, H, g), X = self._rows().baseline_for(beta, X)
        H = H.copy()
        for k in np.unique(g):                                  # H0 counted from the landmark: H0(v) - H0(s-)
            own = np.flatnonzero(g == k)
            before = own[t[own] < s]
            if len(before):
                H[own] = _ew.ew(_ew.SUB, H[own], H[before[-1]])
        return NamedMatrix(_cif(X, beta, (t, H, g), np.asarray(_ew.ew(_ew.ADD, u, s)), strata, offset), None, time_columns(u))


class LandmarkSuperCSCFit(_Super, CSCFit):
    """The result of :func:`landmark` with ``model="csc"``: a :class:`CSCFit` on the stacked landmark data, with ``landmarks``, ``horizon``, ``effect_text``,
    ``n_subjects``, ``n_stacked``, ``stacked_per_landmark`` and ``cause_interest`` (the cause that predict() gives by default)."""
    _r_class = "LandmarkSuperCSCFit"
    _slots = (*CSCFit._slots, *_Super.EXTRA, "cause_interest")

    def _undefined_text(self, generic):
        if generic == "simulate":
            return ("simulate() is not defined for a landmark supermodel: its curves are conditional on survival to a landmark time, so they do not define one "
                    "distribution of the event time; use csc()")
        return super()._undefined_text(generic)

    simulate = _no("simulate", "simulate")

    def _method_keys(self):
        return ["liu2019", "vanhouwelingen2007", "cox1972", "breslow1974", "efron1977", "lin_wei1989", "andersen_gill1982"]

    def _what(self):
        return "cause-specific Cox models on stacked landmark data"

    @public()
    def predict(self, newdata, landmark, times=None, cause=None):
        """The risk of a cause in (landmark, landmark + times] of subjects who are event-free at the landmark, from the hazards of all causes after the landmark
        (van Houwelingen 2007, eq. 24; Benichou and Gail 1990).

        Parameters
        ----------
        newdata : data frame or dict of columns
            Covariate values at the landmark, with the variables of strata().
        landmark : float
            The landmark time. Outside the landmarks of the fit the prediction extrapolates, with a warning.
        times : array-like or None
            Times since the landmark; None: the horizon of the fit.
        cause : int or None
            The cause; None: that given to :func:`landmark`.

        Returns
        -------
        NamedMatrix
            One row per row of newdata and one column per time.
        """
        k = self.cause_interest if cause is None else whole(cause, "cause")
        if not 1 <= k <= self.K:
            raise InvalidInputError(f"cause: an integer from 1 to {self.K}")
        nd, s = self._at(newdata, landmark)
        u = self._since(times)
        F = self._data_of().incidence(self._betas(), self._rows_of(nd), np.asarray(_ew.ew(_ew.ADD, u, s)), k, after=s)
        return NamedMatrix(F, None, time_columns(u))


class LandmarkSuperBinFit(_Super, BinRegFit):
    """The result of :func:`landmark` with ``model="binom"``: a :class:`BinRegFit` on the stacked landmark data (``horizon`` is the window), with
    ``landmarks``, ``effect_text``, ``n_subjects``, ``n_stacked`` and ``stacked_per_landmark``."""
    _r_class, _window = "LandmarkSuperBinFit", False
    _slots = BinRegFit._slots + tuple(k for k in _Super.EXTRA if k != "horizon")

    def _method_keys(self):
        return ["vanhouwelingen2007", "scheike_zhang_gerds2008", "scheike_zhang2011", "breslow1974", "lin_wei1989"]

    def _what(self):
        return f"direct binomial regression of the risk of cause {self.cause} in a window of length {_text(self.horizon)}"

    @public(type=("risk", "lp"))
    def predict(self, newdata, landmark, type="risk", times=None, cause=None):
        """The risk of the cause in (landmark, landmark + horizon] of subjects who are event-free at the landmark.

        Parameters
        ----------
        newdata : data frame or dict of columns
            Covariate values at the landmark, with the variables of offset().
        landmark : float
            The landmark time. Outside the landmarks of the fit the prediction extrapolates, with a warning.
        type : {"risk", "lp"}
            The risk, or the linear predictor.
        times : None
            Not available: the model describes the window of the fit only.
        cause : int or None
            Only the cause of the fit is accepted.

        Returns
        -------
        numpy.ndarray
            One value per row; missing where a covariate is missing.
        """
        own_cause(self.cause, cause)
        if times is not None:
            raise InvalidInputError(f"times cannot be given: a direct binomial supermodel predicts the risk over the window of the fit ({_text(self.horizon)}); fit "
                                    "another window to change it")
        nd, _ = self._at(newdata, landmark)
        return BinRegFit.predict(self, nd, type=type)


# ---------------------------------------------------------------------------------------------- stacking
def _effect(landmark_effect, names):
    """The expression of landmark_effect, a function of s."""
    if landmark_effect is None:
        return None
    try:
        node = _one_sided(landmark_effect, "landmark_effect")
    except FormulaError:
        raise FormulaError("landmark_effect must be a one-sided formula in `s`, the landmark time, such as ~ s or ~ s + I(s^2)") from None
    if "s" in names:
        raise InvalidInputError("landmark_effect uses the name `s` for the landmark time, but `data` has a column `s`: rename it")
    used = set(_all_vars(node))
    if "s" not in used:
        raise InvalidInputError("landmark_effect must contain the landmark time `s`")
    if used != {"s"}:
        raise InvalidInputError("landmark_effect may contain only `s`")
    return node


def _outcomes(formula, data, id, rtime, names):
    """Data with several records of a subject: the outcome of every subject, and the subject and time of every record."""
    for v, name in ((id, "id"), (rtime, "rtime")):
        if not isinstance(v, str) or v not in names:
            raise InvalidInputError(f"{name}: the name of a column of data")
    at = as_column(rtime, data[rtime])
    if not isinstance(at, np.ndarray) or not np.isfinite(at.astype(np.float64)).all():
        raise InvalidInputError("rtime must be numeric and finite")
    who = as_column(id, data[id])
    if np.asarray(row_na(who)).any():
        raise InvalidInputError("id has missing values")
    code, n = codes_of(who.codes if isinstance(who, Factor) else np.asarray(who.values, dtype=str) if isinstance(who, Char) else who)
    y = evaluate(formula.args[0], Env(data, specials=True))
    if not isinstance(y, Event):
        raise FormulaError("the left-hand side of the formula must be Event(time, status)")
    v = np.asarray(y.values, dtype=np.float64)
    if np.isnan(v).any():
        raise InvalidInputError("the outcome has missing values")
    first = np.empty(n, dtype=np.int64)
    first[code[::-1]] = np.arange(len(code))[::-1]
    if any(np.asarray(_ew.ew(_ew.NE, v[:, j], v[first[code], j])).any() for j in range(v.shape[1])):
        raise InvalidInputError("the outcome (time, status, entry) must be the same in every record of a subject")
    v = v[first]
    return v[:, 0].copy(), np.asarray(_ew.ew(_ew.ROUND, v[:, 1])).astype(np.int32), v[:, 2].copy() if v.shape[1] >= 3 else None, code, at.astype(np.float64)


def _super(formula, data, landmarks, horizon, cause, landmark_effect, id, rtime, more, model):
    """Stacks the landmark data sets and fits the model with delayed entry at each landmark, administrative censoring at s + horizon, the censoring
    distribution estimated within each landmark and the variance clustered on the subject: Liu, Tang, Costantino and Chang (2019), arXiv:1904.09002, sec. 2.4;
    van Houwelingen (2007) sec. 2, eqs. (19)-(22), and sec. 4 (supermodel); weights: Geskus (2011) / Zhang, Zhang and Fine (2011) within each landmark
    (extension, ADR-016)."""
    fn = f'landmark(model = "{model}")'
    if model == "binom" and horizon is None:
        raise InvalidInputError(f"{fn} needs `horizon`: the risk in (s, s + horizon] is modelled")
    fixed = {"csc": ("baseline", "cause_offset", "robust"), "binom": ("time",)}.get(model, ())
    joint = [k for k in more if k in ("exposure", "effect", "modifiers", "constant", "threads")] if model == "binom" else []
    if joint:
        raise InvalidInputError(f"{fn}: `{'`, `'.join(joint)}` belong{'s' if len(joint) == 1 else ''} to the joint model of all causes of cifreg_binom(), which is not "
                                "available for stacked landmark data; put the exposure into the formula")
    bad = [k for k in more if k in ("weights", "censoring_strata", "cluster", *fixed)]
    if bad:
        raise InvalidInputError(f"{fn}: `{'`, `'.join(bad)}` cannot be set: the censoring distribution is estimated within each landmark and the variance is "
                                "clustered on the subject")
    names = Env(data).names
    taken = [k for k in OWN if k in names]
    if taken:
        raise InvalidInputError(f"{fn}: the column name `{taken[0]}` of data is used for the stacked data; rename the column")
    f = parse_formula(formula)
    if len(f.args) != 2:
        raise FormulaError("the left-hand side of the formula must be Event(time, status)")
    long = id is not None
    if not long and rtime is not None:
        raise InvalidInputError("rtime needs id: give the column that identifies the subject in the long data")
    if long and rtime is None:
        raise InvalidInputError("id needs rtime: the column with the time of each measurement")
    if "." in symbols(f):                        # "." stands for the columns of the data of the user, not for those of the stacked data
        f = parse_formula(formula_text(terms_formula(f, data_names=[k for k in names if k not in (id, rtime)])))
    effect = _effect(landmark_effect, names)
    if long:
        time, status, entry, code, at = _outcomes(f, data, id, rtime, names)
        subject = np.arange(len(time))
    else:
        fr = sx_frame(deparse(f), data, entry_ok=True, what=fn, specials_ok=True, offset_ok=True)
        if fr.cluster is not None:
            raise InvalidInputError(f"{fn}: cluster() cannot be used, the variance is clustered on the subject")
        if not fr.colnames and fr.offset is None and effect is None:
            raise InvalidInputError("at least one covariate or an offset() is needed")
        time, status, entry = fr.time, fr.status, fr.entry
        subject = np.delete(np.arange(len(time) + len(fr.mf.omitted)), fr.mf.omitted)          # the row of the data of every subject
    if not (status == cause).any():
        raise NoEventsError(f"no events of cause {cause}")
    n, L = len(time), len(landmarks)
    idx, lm, os = (np.empty(n * L, dtype=np.int32) for _ in range(3))
    oe, ot, m = np.empty(n * L), np.empty(n * L), np.zeros(1, dtype=np.int32)
    check(lib.sc_landmark_stack(n, entry, time, status, L, landmarks, horizon or 0.0, idx, lm, oe, ot, os, m), "landmark")
    k = int(m[0])
    idx, lm, oe, ot, os = (v[:k] for v in (idx, lm, oe, ot, os))
    if long:                                     # covariates at a landmark: the last record with rtime <= s
        row = np.empty(max(k, 1), dtype=np.int32)
        check(lib.sc_locf_rows(len(code), code.astype(np.int32), at, n, k, idx.copy(), oe.copy(), row), "last observation carried forward")
        have = row[:k] >= 0
        idx, lm, oe, ot, os, rows = (v[have] for v in (idx, lm, oe, ot, os, row[:k]))
    else:
        rows = subject[idx]
    per = np.array([np.count_nonzero(lm == j) for j in range(L)])
    if (per == 0).any():
        raise InvalidInputError(f"landmark {_text(landmarks[np.flatnonzero(per == 0)[0]])}: no subject is under observation and event-free at this time")
    for j in range(L):
        if not (os[lm == j] == cause).any():
            raise NoEventsError(f"landmark {_text(landmarks[j])}: no event of cause {cause} happens after this time"
                                + ("" if horizon is None else f" and within the horizon {_text(horizon)}"))
    if model == "binom":                         # time since the landmark; a follow-up cut at the horizon is set to it exactly
        cut = np.asarray(_ew.ew(_ew.GE, ot, _ew.ew(_ew.ADD, oe, horizon))) == 1
        ot = np.where(cut, horizon, _ew.ew(_ew.SUB, ot, oe))
    own = {".lm_time": ot, ".lm_status": os, ".lm_entry": oe, ".lm_id": subject[idx], ".lm_s": oe}
    if effect is not None:
        own["s"] = oe
    stacked = _Stacked(data, rows, own)
    rhs = f.args[1]
    if effect is not None:                       # the terms in s and their interactions with every ordinary term; none with strata() and offset()
        tt = terms_formula(f, specials=("strata",), data_names=names)
        groups = {i for i in tt.specials.get("strata") or ()}
        labels = [lab for j, lab in enumerate(tt.term_labels) if not any(tt.factors[i, j] > 0 for i in groups)]
        inside = Call("(", [effect])
        rhs = Call("+", [rhs, inside])
        if labels:
            rhs = Call("+", [rhs, Call(":", [Call("(", [parse_expression(" + ".join(labels))]), inside])])
    rhs = Call("+", [rhs, Call("cluster", [Sym(".lm_id")])])
    left = "Event(.lm_time, .lm_status)" if model == "binom" else "Event(.lm_time, .lm_status, entry = .lm_entry)"
    text = f"{left} ~ {deparse(rhs)}"
    design = dict(landmarks=landmarks, effect_text=None if effect is None else deparse(effect), n_subjects=len(np.unique(own[".lm_id"])), n_stacked=len(rows),
                  stacked_per_landmark=[int(v) for v in per], horizon=horizon)
    if model == "fg":
        fit = fg(text, stacked, **{"variance": "robust", **more}, cause=cause, censoring_strata="~ .lm_s")
        return LandmarkSuperFit._of(fit, **design)
    if model == "binom":
        return LandmarkSuperBinFit._of(cifreg_binom(text, stacked, time=horizon, cause=cause, censoring_strata="~ .lm_s", **more), **design)
    return LandmarkSuperCSCFit._of(csc(text, stacked, **more), **design, cause_interest=cause)


@public(model=MODELS)
def landmark(formula, data, landmarks, horizon=None, level=0.95, variance=VARIANCE, model="aj", cause=CAUSE, landmark_effect=None, id=None, rtime=None, **kwargs):
    """Dynamic prediction by landmarking.

    For each landmark time s, the cumulative incidence of each cause given that the subject is still under observation and event-free at s, as a function of
    the time since s.

    Use it when the question is "what is the risk from now on, for patients who have survived event-free to time s". For the risk from time zero use
    :func:`aj`, or a regression model such as :func:`fg`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ 1"`` or ``"Event(time, status) ~ group"`` with ``model="aj"``; the covariates with the other models, where ``.`` stands for
        the other columns of data. Delayed entry (``Event(time, status, entry)``) is supported: a subject is at risk at s when entry <= s < time.
    data : pandas or polars data frame, or dict of columns
        The names ``.lm_time``, ``.lm_status``, ``.lm_entry``, ``.lm_id`` and ``.lm_s`` are reserved for the stacked data of the supermodels.
    landmarks : float or array-like
        One or more distinct landmark times (finite, not negative).
    horizon : float or None
        Length of the prediction window: the follow-up is cut at s + horizon. None: no cut. Required with ``model="binom"``.
    level : float
        Confidence level of the intervals of ``model="aj"``.
    variance : str
        ``model="aj"``: "greenwood", "aalen" or "ij", as in :func:`aj`. Other models: the variance of :func:`fg` (default "robust") or :func:`cifreg_binom`
        (default "analytic"); :func:`csc` has none.
    model : {"aj", "fg", "csc", "binom"}
        "aj": the landmark Aalen-Johansen estimate. The others are landmark supermodels, fitted once to the stacked landmark data sets: "fg" a Fine-Gray model,
        "csc" one Cox model per cause, "binom" a direct binomial regression of the risk in the window (s, s + horizon].
    cause : int
        Supermodels: the cause of interest; with ``model="csc"`` the cause predicted by default.
    landmark_effect : str or None
        Supermodels: ``"~ s"`` or ``"~ s + I(s^2)"``, a function of the landmark time s with which the covariate effects and the baseline vary; strata() and
        offset() terms have no interaction with s. None: they are the same at every landmark.
    id, rtime : str or None
        Supermodels with covariates measured over time: the columns with the subject and the time of each measurement, one row per measurement, the outcome
        repeated in every row of a subject. The covariates at s are the last values measured at or before s; a subject without one is left out of that landmark.
    **kwargs
        Supermodels: further arguments of :func:`fg` (entry_weights, B, rng, ...), :func:`csc` (ties, product_limit) or :func:`cifreg_binom` (link, censoring, ...).
        weights, censoring_strata and cluster cannot be given: the censoring distribution is estimated within each landmark, the variance is clustered on the subject.

    Returns
    -------
    LandmarkFit, LandmarkSuperFit, LandmarkSuperCSCFit or LandmarkSuperBinFit
        "aj": ``summary(times)``, ``predict(times)``, ``to_frame()`` and ``plot(which)``; one :class:`AJFit` per landmark in ``fits``. The supermodels have the
        methods of their model and ``predict(newdata, landmark, times)``, the risk in (landmark, landmark + times]; they have no figure.

    Notes
    -----
    Subjects at risk at several landmarks appear several times in the stacked data, which is why the variance is clustered. The estimates at different
    landmarks use overlapping subjects and are not tested against each other. The censoring weights within each landmark and the clustered variance on
    stacked data are extensions of the published methods. A landmark at which no subject is left, or after which no event happens, is an error that names it.
    Sources: ``sx_references("landmark")``.

    See Also
    --------
    aj, fg, csc, cifreg_binom

    Examples
    --------
    >>> import survx
    >>> data = {"time": [2, 3, 5, 6, 8, 9, 12, 14], "status": [1, 2, 1, 0, 2, 1, 0, 1], "x": [1, 0, 0, 1, 1, 0, 1, 0]}
    >>> fit = survx.landmark("Event(time, status) ~ 1", data, landmarks=[0, 4], horizon=8)
    >>> fit.predict(times=4)["n.risk"].tolist()
    [6.0, 4.0]
    >>> model = survx.landmark("Event(time, status) ~ x", data, landmarks=[0, 4], horizon=8, model="csc")
    >>> model.n_subjects, model.n_stacked
    (8, 14)
    """
    v = np.array(numeric_vector(np.atleast_1d(landmarks) if np.isscalar(landmarks) else landmarks, "landmarks"), dtype=np.float64)
    if not len(v) or not np.isfinite(v).all() or (v < 0).any():
        raise InvalidInputError("landmarks: give one or more finite, non-negative times")
    v = np.sort(v)
    if (v[1:] == v[:-1]).any():
        raise InvalidInputError("landmarks: the times must be distinct")
    w = None if horizon is None else scalar(horizon, "horizon")
    if not 0 < level < 1:
        raise InvalidInputError("level: a number between 0 and 1")
    if model == "aj" and (cause is not CAUSE or landmark_effect is not None or id is not None or rtime is not None or kwargs):
        raise InvalidInputError('cause, landmark_effect, id, rtime and further arguments belong to model = "fg", "csc" or "binom"')
    if not isinstance(variance, str):
        raise InvalidTypeError("variance must be one text")
    given = {"landmarks": v.tolist(), "horizon": w, "level": level, **({} if variance is VARIANCE else {"variance": variance}), "model": model,
             **({} if cause is CAUSE else {"cause": int(cause)}), "landmark_effect": landmark_effect, "id": id, "rtime": rtime, **kwargs}
    defaults = {**dict.fromkeys(given), "level": 0.95, "model": "aj"}
    call = _call_text("landmark", formula, given, defaults)
    if model != "aj":
        if variance is not VARIANCE:
            if variance in AJ_VARIANCES:
                raise InvalidInputError('variance = "greenwood", "aalen" and "ij" belong to model = "aj"; the other models take the variance of fg() ("robust", '
                                        '"analytic", "bootstrap", "model") or cifreg_binom() ("analytic", "robust")')
            kwargs["variance"] = variance
        fit = _super(formula, data, v, w, int(cause), landmark_effect, id, rtime, kwargs, model)
        r = fit._record
        own = {"formula": formula, "landmarks": v, "horizon": w, "landmark_effect": landmark_effect, "id": id, "rtime": rtime, "model": model, "cause": int(cause)}
        kept = {k: a for k, a in r.args.items() if k not in (*own, "weights", "censoring_strata", "time", "cause_offset", "robust", "baseline")}
        record = Record("landmark", {**own, **kept}, extra=r.extra, removed=r.removed, seed=r.seed, seed_from=r.seed_from)
        fit.__dict__.update(settings=record, _record=record, model_call=call, _data=data, _call=(landmark, formula, given))
        return fit
    if variance not in AJ_VARIANCES:
        raise InvalidInputError(f"variance must be one of {', '.join(map(repr, AJ_VARIANCES))}, not {variance!r}")
    f = sx_groups(formula, data, what="landmark()", entry_ok=True)
    n, K = len(f.time), int(f.status[np.argmax(f.status)])
    if K < 1:
        raise NoEventsError("no events")
    record = Record("landmark", {"formula": formula, **given, "variance": str(variance), "cause": 1})
    names = [_text(s) for s in v]
    if len(set(names)) < len(names):                                     # landmarks that differ only in later digits
        names = [fmt.format_real([s], digits=17, trim=True)[0] for s in v]
    fits = {}
    for name, s in zip(names, v):
        idx, st, t, m = np.empty(n, dtype=np.int32), np.empty(n, dtype=np.int32), np.empty(n), np.zeros(1, dtype=np.int32)
        check(lib.sc_landmark_select(n, f.entry, f.time, f.status, s, w or 0.0, idx, t, st, m), "landmark")
        k = int(m[0])
        if not k:
            raise InvalidInputError(f"landmark {name}: no subject is under observation and event-free at this time")
        if not (st[:k] > 0).any():
            raise NoEventsError(f"landmark {name}: no event happens after this time" + ("" if w is None else f" and within the horizon {_text(w)}"))
        own = type(f)(t[:k].copy(), st[:k].copy(), droplevels(f.group.take(idx[:k])), None)
        fits[name] = AJFit(settings=record, _record=record, model_call=call, level=float(level), time=own.time, status=own.status, group=own.group, entry=None,
                           variance=str(variance), **_aj_build(own, float(level), str(variance), K=K))
    return LandmarkFit(settings=record, _record=record, model_call=call, landmarks=v, horizon=w, fits=fits, K=K, level=float(level))
