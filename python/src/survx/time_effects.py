"""time_effects(): how the effects of a Cox, cause-specific Cox or Fine-Gray model change over time (r/R/time_effects.R): screening, choice of the form,
final model, effects over time and a bootstrap of the whole procedure. The fits, tests and curves are computed by the core."""
import datetime
import functools
import itertools
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import _numbers, public
from ._errors import ConvergenceError, InvalidInputError, InvalidTypeError, NoEventsError, SurvXError, check
from ._formula import sx_new_offset, sx_new_strata, sx_new_x
from ._html import STYLE, escape, html_table, image
from ._lib import lib
from ._models import codes_of, need_covariates, no_supermodel, own_cause, pretty_terms, time_columns
from ._plot._curves import percent_text
from ._plot._figure import GREY, figure
from ._plot._forest import axis_of_ratios
from ._references import BIB
from ._result import Result
from ._rng import resolve_seed
from ._settings import Record
from .cox import CoxFit, Rows
from .csc import CauseRows, CSCFit, _capped
from .finegray import FGRows, FineGrayFit, rows_by
from .frailty import FrailtyFit
from .methods import class_name, upper_quantile
from .ph_test import CODES, TRANSFORMS, _Outputs, km_zero
from .references import _order
from .results import NamedMatrix, NamedVector, RList, Table

BUILTIN = ("constant", "log", "linear", "piecewise", "spline")
FRAMES = ("effects", "screening", "forms", "coefficients", "stability")
EFFECTS = ("column", "term", "form", "time", "log_hr", "se", "hr", "lower", "upper", "p")
KM_WEIGHTED = 4                              # time scale of the test: the weighted product-limit estimate of the rows of a Fine-Gray model
ITERATIONS, TOLERANCE = 50, 1e-9
RATIO = {"cox": "HR", "csc": "cause-specific HR", "fg": "sHR"}


# ---------------------------------------------------------------------------------------------- the fitted model
def _centred(X, M):
    """The rows M less the means of the columns of X that lie far from 0 (above 16 standard deviations, as in the fits). The products x B(t) of such a
    covariate are otherwise almost collinear; the partial likelihood does not change, because at every event time the shift is common to the subjects at risk."""
    X, far, M = np.ascontiguousarray(X), np.zeros(X.shape[1], dtype=np.int32), np.array(M, dtype=np.float64, order="C")
    check(lib.sc_far_columns(*X.shape, X, far), "covariates")
    for j in np.flatnonzero(far):
        M[:, j] = _ew.ew(_ew.SUB, M[:, j], _core.col_means(X[:, [j]])[0])
    return M


class _Data:
    """The rows of the fit, or of a bootstrap sample of them."""
    ROWS = ("time", "status", "X", "entry", "weights", "strata", "offset")

    def __init__(self, kind, term_of, ties, robust, cluster, fg=None, offsets=None, **rows):
        self.kind, self.term_of, self.ties, self.robust, self.cluster, self.fg, self.offsets = kind, term_of, ties, robust, cluster, fg, offsets
        for k in self.ROWS:
            setattr(self, k, rows[k])
        self.n, self.terms = len(self.time), list(dict.fromkeys(term_of))
        code = {t: i for i, t in enumerate(self.terms)}
        self.term_code = np.array([code[t] for t in term_of], dtype=np.int32)

    def at(self, i, cluster):
        own = lambda v: None if v is None else v[i]
        return _Data(self.kind, self.term_of, self.ties, self.robust, cluster, None if self.fg is None else self.fg.at(i),
                     None if self.offsets is None else [own(v) for v in self.offsets], **{k: own(getattr(self, k)) for k in self.ROWS})

    def unit(self, k):
        """The counting-process rows of one analysis: (rows, subject of every row, cluster of every row, entry times used)."""
        if self.kind == "fg":                                   # weighted rows of Geskus (2011), section 3
            i, start, stop, status, w = self.fg.expand(ITERATIONS, 1e-10)
            own = lambda v: None if v is None else v[i]
            return Rows(stop, status, self.X[i], start, own(self.strata), w, own(self.offset), self.ties), i, i if self.cluster is None else self.cluster[i], True
        status = (self.status == k).astype(np.int32) if self.kind == "csc" else self.status
        offset = self.offset if self.offsets is None else self.offsets[k - 1]
        start = np.zeros(self.n) if self.entry is None else self.entry
        return Rows(self.time, status, self.X, start, self.strata, self.weights, offset, self.ties), np.arange(self.n), self.cluster, self.entry is not None


def _data_of(fit):
    """The data of a fit and the numbers of its analyses (None: the event of a Cox model)."""
    no_supermodel(fit, "time_effects()", "describe the change of its effects with the landmark time by landmark_effect = in landmark(), or give time_effects() a model of the "
                  "whole follow-up (cox(), csc(), fg())")
    if isinstance(fit, FrailtyFit):
        raise InvalidInputError("time_effects() is not available for models with frailty(); give it the model without frailty()")
    offsets = None
    if isinstance(fit, CoxFit):
        if fit.tt is not None:
            raise InvalidInputError("fit already has tt() terms; give time_effects() the model without them")
        kind, units, ties, robust = "cox", [None], fit.ties, bool(fit.robust)
    elif isinstance(fit, CSCFit):
        kind, units, ties, robust = "csc", list(range(1, fit.K + 1)), fit.ties, bool(fit.robust)
        data = CauseRows(fit.X, None, fit.offset, fit.cause_offset)
        offsets = [data.total(k) for k in units]
    elif isinstance(fit, FineGrayFit):
        kind, units, ties, robust = "fg", [int(fit.cause)], "breslow", True
    else:
        raise InvalidTypeError(f"time_effects() takes a model fitted by cox(), by csc() with a Cox baseline, or by fg(); this is an object of class {class_name(fit)}")
    need_covariates(fit, "time_effects()")
    if not np.isfinite(fit.time).all() or (fit.time <= 0).any():
        raise InvalidInputError("time_effects() needs positive event and censoring times")
    X, fg = _centred(fit.X, fit.X), None
    if kind == "fg":
        fg = fit._rows()
        fg.X = X
    labels = fit.terms.term_labels
    cluster = None if fit.cluster is None else np.asarray(fit.cluster)
    return _Data(kind, [labels[a] for a in fit._frame.assign], ties, robust, cluster, fg, offsets, time=fit.time, status=fit.status, X=X, entry=fit.entry,
                 weights=None if kind == "csc" else fit.weights, strata=fit.strata, offset=None if kind == "csc" else fit.offset), units


# ---------------------------------------------------------------------------------------------- the forms: beta(t) = beta + gamma' B(t)
class Form:
    """A form of the change over time: its name, its kind (a built-in form or "user") and the function of time of the user."""

    def __init__(self, name, kind, fun=None):
        self.name, self.kind, self.fun = name, kind, fun


def _forms(forms):
    if callable(forms):
        raise InvalidTypeError('forms: give a list, for example ["constant", {"sqrt": numpy.sqrt}]')
    out = []
    for v in [forms] if isinstance(forms, (str, dict)) else forms if isinstance(forms, (list, tuple, np.ndarray)) else [forms]:
        if isinstance(v, str):
            if v not in BUILTIN:
                raise InvalidInputError(f"unknown form '{v}'; built-in forms: {', '.join(BUILTIN)}; your own forms are functions of time, for example {{\"sqrt\": numpy.sqrt}}")
            out.append(Form(v, v))
        elif isinstance(v, dict) and v and all(isinstance(k, str) and k and callable(g) for k, g in v.items()):
            for k, g in v.items():
                if k in BUILTIN:
                    raise InvalidInputError(f"forms: '{k}' is the name of a built-in form; choose another name")
                out.append(Form(k, "user", g))
        elif callable(v):
            raise InvalidTypeError('forms: a function of time needs a name, for example {"sqrt": numpy.sqrt}')
        else:
            raise InvalidTypeError("forms: every element must be the name of a built-in form or a dict from names to functions of time")
    if not out:
        raise InvalidInputError('forms: give at least one form of the change over time, for example ["constant", "log"]')
    if len({f.name for f in out}) < len(out):
        raise InvalidInputError("forms: names must be unique")
    return out if any(f.name == "constant" for f in out) else [Form("constant", "constant"), *out]


def _sig3(v):
    """Values with three significant digits, as text."""
    return fmt.format_real(np.atleast_1d(_ew.ew(_ew.SIGNIF, np.atleast_1d(v), 3)))


class Basis:
    """The functions B(t) of a form for the event times of one analysis; called with times it gives one row per time. The built-in forms are evaluated by the
    core (survcore/timeeffects.hpp)."""
    CORE = {"log": 1, "linear": 2, "piecewise": 3, "spline": 4}

    def __init__(self, form, et, df, breaks, step=None):
        self.name, self.kind, self.fun = form.name, form.kind, form.fun
        self.tmin, self.median = float(et[0]), float(_core.quantile(et, [0.5])[0])
        self.breaks = self.knots = np.empty(0)
        self.boundary, self.extra, self.q = (0.0, 1.0), 0, 1
        kind = form.kind
        if kind == "constant":
            self.q, self.label, self.describe = 0, "constant", "constant over time (proportional hazards)"
        elif kind in ("log", "linear"):
            self.label = f"{'log-' if kind == 'log' else ''}linear in time"
            self.describe = f"log hazard ratio changes linearly in {'log(time)' if kind == 'log' else 'time'}; centred at t = {_sig3(self.median)[0]}"
        elif kind == "piecewise":
            self.breaks = np.unique(np.atleast_1d(np.asarray(breaks if step is None else step, dtype=np.float64)))
            self.q, self.extra, at = len(self.breaks), int(step is not None), _sig3(self.breaks)      # a change point taken from the data counts as a parameter
            self.label = f"step at t = {at[0]}" if self.q == 1 else "steps"
            self.describe = f"one hazard ratio before and one after t = {', '.join(at)}" + (" (change point chosen from the data)" if self.extra else "")
        elif kind == "spline":                                  # Hess (1994): knots at quantiles of the log event times
            lt = _ew.ew(_ew.LOG, et)
            self.knots = _core.quantile(lt, _ew.ew(_ew.DIV, np.arange(1, df), df)) if df > 1 else np.empty(0)
            self.boundary, self.q, self.label = (float(lt[0]), float(lt[-1])), df, f"spline in log time ({df} df)"
            self.describe = f"smooth change: natural cubic spline in log(time) with {df} degrees of freedom"
        else:
            self.label, self.describe = f"user form '{form.name}'", f"your function of time '{form.name}'"
            m = self._user(et)
            if m is None or m.shape[0] != len(et) or m.shape[1] < 1 or not np.isfinite(m).all():
                raise InvalidInputError(f"form '{form.name}': the function must return one finite value (or row) per time; log(t) needs t > 0")
            self.q = m.shape[1]

    def _user(self, t):
        try:
            m = np.asarray(self.fun(t.copy()), dtype=np.float64)
        except SurvXError:
            raise
        except Exception as e:
            raise InvalidInputError(f"form '{self.name}': the function stopped with {type(e).__name__}: {e}") from e
        return m.reshape(-1, 1) if m.ndim == 1 else m if m.ndim == 2 else None

    def __call__(self, t):
        t = np.ascontiguousarray(t, dtype=np.float64)
        if self.kind == "user":
            m = self._user(t)
            if m is None or m.shape != (len(t), self.q):
                raise InvalidInputError(f"form '{self.name}': the function must return one value (or row) per time for any times")
            return np.ascontiguousarray(m)
        out = np.empty(len(t) * self.q)
        if self.q:
            check(lib.sc_te_basis(self.CORE[self.kind], len(t), t, self.tmin, self.median, len(self.breaks), self.breaks, len(self.knots), self.knots, *self.boundary, out),
                  "time function")
        return out.reshape(len(t), self.q)


# ---------------------------------------------------------------------------------------------- fits and tests
def _cox(rows):
    """The coefficients, their variance and the log-likelihood of the partial likelihood; None when the fit failed."""
    try:
        beta, V, info = rows.fit(ITERATIONS, TOLERANCE)
    except SurvXError:
        return None
    return RList(beta=beta, vcov=V, loglik=info.loglik) if info.converged and math.isfinite(info.loglik) and np.isfinite(beta).all() else None


def _tables(out, data, names):
    q, m = len(data.terms), int(out.nd[0])
    return RList(columns=Table({"column": np.array(names, dtype=object), "term": np.array(data.term_of, dtype=object), "chisq": out.col, "df": np.ones(len(names), dtype=np.int64),
                                "p": out.p_col}),
                 terms=Table({"term": np.array(data.terms, dtype=object), "chisq": out.term[:q], "df": out.df_term[:q].astype(np.int64), "p": out.p_term[:q]}),
                 **{"global": RList(chisq=float(out.all[0]), df=len(names), p=float(out.p_all[0]))}, scale=(out.time[:m].copy(), out.g[:m].copy()))


def _screen(data, k, rows, entry_used, base, transform, names, keep):
    """The score test of a constant effect of every term, and the scaled Schoenfeld residuals for the figure: the test of Grambsch and Therneau (1994), for a
    Fine-Gray model that of Zhou, Fine and Laird (2013), section 2, with the extension of ADR-025. (None, None) where it cannot be computed."""
    p, q, fg, test, resid = rows.p, len(data.terms), data.kind == "fg", None, None
    if not fg or keep:
        out = _Outputs(rows.n, p)
        rc = lib.sc_ph_test(rows.n, p, rows.time, rows.status, rows.X, base.beta, np.ascontiguousarray(base.vcov), rows.weights, rows.offset, rows.entry if entry_used else None,
                            rows.strata, rows.efron, KM_WEIGHTED if fg and transform == "km" else CODES[transform], data.term_code, q, *out.args())
        if rc == 0:
            m, test = int(out.nd[0]), None if fg else _tables(out, data, names)
            resid = RList(time=out.time[:m].copy(), g=out.g[:m].copy(), y=NamedMatrix(out.resid[: m * p].reshape(m, p).copy(), None, names))
    if fg:
        out, (code, nc) = _Outputs(data.n, p), (None, 0) if data.cluster is None else codes_of(data.cluster)
        rc = lib.sc_fg_psh_test(*data.fg.args(), code, nc, ITERATIONS, 1e-10, base.beta, CODES[transform], data.term_code, q, *out.args())
        test = _tables(out, data, names) if rc == 0 else None
    return test, resid


def _split_size(rows, et):
    size = np.empty(1)
    check(lib.sc_te_split_size(rows.n, rows.entry, rows.time, len(et), et, size), "splitting of follow-up")
    return float(size[0])


class _Timed:
    """The rows of an analysis with functions of time: Cox models with the terms x[, src] B[, col](t), fitted by the core without splitting the follow-up
    (Therneau and Grambsch 2000, sections 6.2 and 6.5). et: the event times; at: the times at which the functions are evaluated for them."""

    def __init__(self, rows, et, at):
        self.rows, self.et, self.at = rows, et, at

    def functions(self, basis):
        """The functions of time of a form for every event time; steps, which cost the same for every number of times, at the event times themselves."""
        return basis(self.et if basis.kind == "piecewise" else self.at)

    def args(self, B):
        r, B = self.rows.args(), np.ascontiguousarray(B)
        return r, (len(self.et), self.et, B.shape[1], B)

    def fits(self, B, jobs, threads):
        """Many models in one call, jobs: for every model src and the columns of B. The log-likelihoods, which fits converged, and the coefficients and variances."""
        src, col = (np.array([v for job in jobs for v in job[i]], dtype=np.int32) for i in (0, 1))
        start = np.array([0, *itertools.accumulate(len(job[0]) for job in jobs)], dtype=np.int32)
        size = [self.rows.p + len(job[0]) for job in jobs]
        loglik, converged, beta, var = np.empty(len(jobs)), np.zeros(len(jobs), dtype=np.int32), np.empty(sum(size)), np.empty(sum(v * v for v in size))
        rows, time = self.args(B)
        check(lib.sc_coxph_tv_batch(*rows, ITERATIONS, TOLERANCE, *time, len(jobs), start, src, col, threads, loglik, converged, beta, var), "time_effects")
        return loglik, converged == 1, beta, var

    def model(self, chosen, bases, term_of, names):
        """The chosen form of every column. map: for every column its form, the positions of its products (tv) and its functions of time."""
        maps, blocks, src, more, at = [], [], [], [], len(names)
        for j, t in enumerate(term_of):
            b = bases[t].get(chosen[t])
            if b is None or not b.q:
                maps.append(RList(col=j, form="constant", tv=[], basis=None))
                continue
            blocks.append(self.functions(b))
            src += [j] * b.q
            maps.append(RList(col=j, form=chosen[t], tv=list(range(at, at + b.q)), basis=b))
            more += [f"{names[j]}:{chosen[t]}{i + 1 if b.q > 1 else ''}" for i in range(b.q)]
            at += b.q
        self.src, self.names, self.map = np.array(src, dtype=np.int32), [*names, *more], maps
        self.B = np.ascontiguousarray(np.concatenate(blocks, axis=1)) if blocks else np.empty((len(self.et), 0))

    def _own(self):
        rows, time = self.args(self.B)
        return *rows, *time, len(self.src), self.src, np.arange(len(self.src), dtype=np.int32)

    def fit(self):
        """The model of model(); None when the fit failed."""
        try:
            (loglik,), (good,), beta, var = self.fits(self.B, [(self.src, range(len(self.src)))], 1)
        except SurvXError:
            return None
        return RList(beta=beta, vcov=var.reshape(len(beta), len(beta)), loglik=float(loglik)) if good else None

    def robust(self, beta, V, cluster):
        """The variance of Lin and Wei (1989) from the score residuals summed over the rows of a cluster."""
        n, P = self.rows.n, len(beta)
        U, out, (code, nc) = np.empty(n * P), np.empty(P * P), codes_of(cluster)
        check(lib.sc_coxph_tv_score(*self._own(), beta, U), "score residuals")
        check(lib.sc_sandwich(n, P, U, code, nc, np.ascontiguousarray(V).reshape(-1), out), "robust variance")
        return out.reshape(P, P)

    def baseline(self, beta):
        """The cumulative baseline hazard: times, values and stratum codes."""
        n = self.rows.n
        t, H, k, m = np.empty(n), np.empty(n), np.empty(n, dtype=np.int32), np.zeros(1, dtype=np.int32)
        check(lib.sc_coxph_tv_baseline(*self._own(), beta, t, H, k, m), "baseline hazard")
        m = int(m[0])
        return t[:m].copy(), H[:m].copy(), k[:m].copy()


def _effects(beta, V, maps, names, term_of, times, level):
    """exp(beta + gamma' B(t)) of every column at the times, with the standard error of the delta method."""
    nt, P, zq, V = len(times), len(beta), upper_quantile(level), np.ascontiguousarray(V)
    parts = {k: [] for k in EFFECTS}
    for m in maps:
        q, j = len(m.tv), m["col"]
        B = m.basis(times) if q else np.empty((nt, 0))
        out = [np.empty(nt) for _ in range(6)]
        check(lib.sc_te_effect(nt, q, B, P, beta, V, np.array([j, *m.tv], dtype=np.int32), zq, *out), "time-varying effect")
        for k, v in zip(EFFECTS, ([names[j]] * nt, [term_of[j]] * nt, [m.form] * nt, times, *out)):
            parts[k].append(np.array(v, dtype=object if k in ("column", "term", "form") else np.float64))
    return Table({k: np.concatenate(v) for k, v in parts.items()})


def _weights_variance(data, k, beta, timed, naive):
    """The variance of a final Fine-Gray model whose weights come from Cox models for the censoring (and entry) time, their estimation included (core,
    sc_fg_tv_var). The design at the event time t of column a is x[src[a]] times mult[a]: 1, or B(t) for the products of a form."""
    P, fg, et, maps = len(beta), data.fg, timed.et, timed.map
    src, mult = np.zeros(P, dtype=np.int32), np.ones((P, len(et)))
    for m in maps:
        src[m["col"]] = m["col"]
        if m.tv:
            src[m.tv], mult[m.tv] = m["col"], timed.B[:, [v - len(maps) for v in m.tv]].T
    code, nc = (None, 0) if data.cluster is None else codes_of(data.cluster)
    out = np.empty(P * P)
    check(lib.sc_fg_tv_var(data.n, data.X.shape[1], data.X, data.time, data.status, data.entry, k, data.weights, data.offset, fg.pc, fg.cens_z, fg.pt, fg.trunc_z, P, src, len(et),
                           et, np.ascontiguousarray(mult), beta, np.ascontiguousarray(naive), code, nc, ITERATIONS, 1e-10, out, None), "variance of the time-varying effects")
    return out.reshape(P, P)


# ---------------------------------------------------------------------------------------------- one analysis
def _candidates(data, spec, timed, considered, keep):
    """The forms to be compared for every term: for each (term, form, numbers of its fits, their functions of time), and the fits themselves."""
    et, jobs, blocks, seen, plan, width = timed.et, [], [], {}, [], 0
    for t in data.terms:
        if not considered[t] and not (keep and t in spec.terms):
            continue
        cols = np.flatnonzero(data.term_code == data.terms.index(t)).tolist()
        for i, form in enumerate(spec.forms):
            search = form.kind == "piecewise" and spec.breaks is None
            if form.kind == "constant":
                plan.append((t, form, None, [Basis(form, et, spec.df, spec.breaks)]))
                continue
            if search:                                          # change points at the 20th to 80th percentiles of the event times
                steps = np.unique(_core.quantile(et, spec.search, kind=1)).tolist()
            own = []
            for b, step in enumerate(steps if search else [None]):
                if (i, b) not in seen:
                    basis = Basis(form, et, spec.df, spec.breaks, step)
                    blocks.append(timed.functions(basis))
                    seen[i, b] = basis, range(width, width + basis.q)
                    width += basis.q
                basis, at = seen[i, b]
                own.append(basis)
                jobs.append(([j for j in cols for _ in at], [c for _ in cols for c in at]))
            plan.append((t, form, range(len(jobs) - len(own), len(jobs)), own))
    fits = timed.fits(np.concatenate(blocks, axis=1), jobs, spec.threads) if jobs else None
    return plan, jobs, fits


def _least(values):
    """The position of the smallest value, the first one of equal values; None without a finite value."""
    i = [j for j, v in enumerate(values) if math.isfinite(v)]
    return min(i, key=lambda j: values[j]) if i else None


def _compare(data, spec, timed, base, nev, considered, keep):
    """Every form of every examined term with the other terms constant, against the constant form (likelihood ratio, AIC or BIC)."""
    plan, jobs, fits = _candidates(data, spec, timed, considered, keep)
    p, bases = len(base.beta), {t: {} for t in data.terms}
    cc = {k: [] for k in ("term", "form", "label", "loglik", "npar", "extra", "converged")}
    for t, form, ids, own in plan:
        ll, good, npar, b, extra = base.loglik, True, p, own[0], 0
        if ids is not None:
            extra, i, label = int(form.kind == "piecewise" and spec.breaks is None), 0, b.label
            if extra:                                           # the change point of the highest likelihood
                i = _least([_ew.ew(_ew.NEG, fits[0][j]) if fits[1][j] else math.nan for j in ids])
                label = "step" if i is None else own[i].label
            b, good = None if i is None else own[i], i is not None and bool(fits[1][ids[i]])
            ll, npar = (float(fits[0][ids[i]]), p + len(jobs[ids[i]][0])) if good else (math.nan, math.nan)
        if b is not None:
            bases[t][form.name] = b
        for k, v in zip(cc, (t, form.name, "constant" if ids is None else label, ll, npar, extra, good)):
            cc[k].append(v)
    n = len(cc["term"])
    text, real = (lambda k: np.array(cc[k], dtype=object)), (lambda v: np.array(v, dtype=np.float64))
    k = real([a + b for a, b in zip(cc["npar"], cc["extra"])])
    ic = real([_core.info_criteria(ll, a, nev)[int(spec.criterion == "bic")] if ok else math.nan for ll, a, ok in zip(cc["loglik"], k, cc["converged"])])
    lr_df = real([a - p for a in k])
    lr, p_lr = _core.lr_test(real(cc["loglik"]), np.full(n, base.loglik), lr_df) if n else (np.empty(0), np.empty(0))
    delta = np.full(n, np.nan)
    for t in dict.fromkeys(cc["term"]):
        i = text("term") == t
        delta[i] = _ew.ew(_ew.SUB, ic[i], _core.reduce(_core.MIN, ic[i], True))
    return Table({"term": text("term"), "form": text("form"), "label": text("label"), "loglik": real(cc["loglik"]), "npar": real(cc["npar"]), "extra": np.array(cc["extra"], dtype=np.int64),
                  "converged": np.array(cc["converged"], dtype=bool), "k": k, "ic": ic, "lr_df": lr_df, "lr": lr, "p_lr": np.where((lr_df > 0) & np.isfinite(lr), p_lr, np.nan),
                  "delta": delta}), bases


def _with(table, **columns):
    return Table({**table.to_dict(), **columns})


def _grid(rows, et, max_rows):
    """The times at which the functions of time are evaluated for the event times et: et, or the next one of some quantiles of et where the subjects at risk at
    all event times together are more than max_rows; also the number of quantiles, or None."""
    if _split_size(rows, et) <= max_rows:
        return et, None
    m = 3200
    while True:
        cut = np.unique(_core.quantile(et, _core.seq(0, 1, m), kind=1))
        if _split_size(rows, cut) <= max_rows or m <= 25:
            return cut[np.searchsorted(cut, et)], len(cut)
        m //= 2


def _unit(data, k, spec, times, keep=True):
    """One analysis: the Cox model, one cause of a cause-specific model, or the Fine-Gray model. keep = False: only what a bootstrap sample needs."""
    names, term_of = spec.names, data.term_of
    label = "the event" if data.kind == "cox" else f"cause {k}" + (" (subdistribution)" if data.kind == "fg" else "")
    rows, subject, cluster, entry_used = data.unit(k)
    event = rows.status == 1 if rows.weights is None else (rows.status == 1) & (rows.weights > 0)
    nev = int(np.count_nonzero(event))
    if nev < 5:
        raise NoEventsError(f"{label}: too few events ({nev})")
    first = Rows(rows.time, rows.status, rows.X, rows.entry if entry_used else None, rows.strata, rows.weights, rows.offset, data.ties)
    base0 = _cox(first)
    if base0 is None:
        raise ConvergenceError(f"{label}: the model with constant effects did not converge")
    test, resid = _screen(data, k, rows, entry_used, base0, spec.transform, names, keep)
    notes = []
    if test is None:
        notes.append('the test of a constant effect could not be computed, so no term was flagged by it; use screen = "all"')
    elif spec.transform == "km" and km_zero(*test.scale):
        notes.append(f"the test of a constant effect: {km_zero(*test.scale)}")
    # 1. which terms may change over time; the adjustment is that of Holm (1979)
    none = np.full(len(data.terms), np.nan)
    scr = Table({"term": np.array(data.terms, dtype=object), "chisq": none, "df": none, "p": none}) if test is None else test.terms
    holm = none.copy()
    if not np.isnan(scr["p"]).all():
        check(lib.sc_p_adjust_holm(len(holm), np.ascontiguousarray(scr["p"]), holm), "p-value adjustment")
    flagged = {"holm": holm < spec.alpha, "unadjusted": scr["p"] < spec.alpha, "all": np.ones(len(none), dtype=bool)}[spec.screen]
    considered = {t: t in spec.fix or bool(f) and t in spec.terms for t, f in zip(data.terms, flagged)}
    scr = _with(scr, p_holm=holm, considered=np.array(list(considered.values()), dtype=bool))
    # 2. the forms
    et, base = np.unique(rows.time[event]), base0
    at, grid = _grid(rows, et, spec.max_rows)
    timed = _Timed(rows, et, at)
    if cluster is None and data.robust:
        cluster = subject
    comp, bases = _compare(data, spec, timed, base, nev, considered, keep)
    chosen = {}
    for t in data.terms:
        i = np.flatnonzero(comp["term"] == t)
        if t in spec.fix:
            chosen[t] = spec.fix[t]
        else:
            best = _least(comp["ic"][i].tolist()) if considered[t] else None
            chosen[t] = "constant" if best is None else comp["form"][i[best]]
    # 3. the final model; where it does not converge the term that gains least is kept constant
    ic = {(t, f): v for t, f, v in zip(comp["term"], comp["form"], comp["ic"])}
    while True:
        timed.model(chosen, bases, term_of, names)
        final = timed.fit()
        if final is not None:
            break
        free = [t for t, f in chosen.items() if f != "constant" and t not in spec.fix]
        if not free:
            raise ConvergenceError(f"{label}: the final model did not converge")
        drop = free[_least([_ew.ew(_ew.SUB, ic[t, "constant"], ic[t, chosen[t]]) for t in free]) or 0]
        notes.append(f"the joint model with all chosen forms did not converge; '{drop}' was kept constant")
        chosen[drop] = "constant"
    comp = _with(comp, chosen=np.array([f == chosen[t] for t, f in zip(comp["term"], comp["form"])], dtype=bool))
    V = naive = final.vcov
    if cluster is not None:
        V = timed.robust(final.beta, naive, cluster)
    if keep and data.kind == "fg" and data.fg.cens_z is not None:
        known = "the standard errors treat the weights of the censoring model as known"
        if data.strata is not None or data.fg.group is not None:
            notes.append(known + " (not available with model strata or censoring groups)")
        else:
            try:
                V = _weights_variance(data, k, final.beta, timed, naive)
                notes.append("the standard errors include the estimation of the Cox models for the censoring time (and the entry time)")
            except SurvXError as e:
                notes.append(f"{known} ({e})")
    lr_df = len(final.beta) - len(base.beta)
    (lr,), (p,) = _core.lr_test(final.loglik, base.loglik, lr_df)
    if data.kind == "fg":
        notes.append(f"the Fine-Gray log-likelihood is a weighted pseudo-likelihood: {spec.criterion.upper()} and likelihood ratio tests are guides, not exact tests")
    if grid:
        notes.append(f"smooth forms change at {grid} quantiles of the event times instead of every event time (more than max_rows subjects at risk, summed over the event times)")
    # 4. the effects
    columns, maps = timed.names, timed.map
    at = np.unique(_ew.ew(_ew.SIGNIF, _core.quantile(et, [0.1, 0.25, 0.5, 0.75, 0.9], kind=1), 2) if times is None else times)
    of = functools.partial(_effects, final.beta, V, maps, names, term_of, level=spec.level)
    if not keep:
        return RList(selected=chosen, effects=of(at))
    named = lambda M, n: NamedMatrix(M, n)
    return RList(label=label, cause=k, kind=data.kind, n=data.n, nevent=nev, term_of=term_of, screening=scr, screening_columns=None if test is None else test.columns,
                 **{"global": None if test is None else test["global"]}, comparison=comp, selected=chosen,
                 final=RList(coefficients=NamedVector(final.beta, columns), vcov=named(V, columns), vcov_model=named(naive, columns), loglik=final.loglik, loglik_constant=base.loglik,
                             lr=float(lr), lr_df=lr_df, p=float(p) if lr_df else math.nan, robust=cluster is not None, map=maps),
                 effects=of(at), curve=of(_core.seq(et[0], et[-1], 101)), times=at, event_times=et, any_tv=any(f != "constant" for f in chosen.values()), notes=notes,
                 constant=RList(coefficients=NamedVector(base.beta, names), vcov=named(base.vcov, names)), grid=grid is not None, resid=resid, rows=timed)


def _bootstrap(data, spec, units, numbers, B, seed):
    """The whole procedure in B samples of the subjects or clusters (Efron and Tibshirani 1993): how often every form is chosen, and percentile limits."""
    if data.cluster is None:
        groups = None
    else:
        groups = rows_by(*codes_of(data.cluster))
    kept = [[] for _ in units]
    for draw in _core.resample(data.n if groups is None else len(groups), B, seed):
        if groups is None:
            one = data.at(draw, None)
        else:
            one = data.at(np.concatenate([groups[g] for g in draw]), np.repeat(np.arange(len(draw)), [len(groups[g]) for g in draw]))
        for q, (u, k) in enumerate(zip(units, numbers)):
            try:
                kept[q].append(_unit(one, k, spec, u.times, keep=False))
            except SurvXError:                                  # a sample without enough events, or without convergence
                pass
    upper = _core_upper(spec.level)
    out = {}
    for u, rr in zip(units, kept):
        out[u.label] = one = RList(B=B, ok=len(rr), freq=None, ci=None)
        if len(rr) < 10 or 2 * len(rr) < B:
            continue
        forms = list(dict.fromkeys(f for r in rr for f in r.selected.values()))
        cells = [(t, f, _core.reduce(_core.MEAN, [r.selected[t] == f for r in rr])) for t in u.selected for f in forms]
        cells = [c for c in cells if c[2] > 0]
        one["freq"] = Table({"term": np.array([c[0] for c in cells], dtype=object), "form": np.array([c[1] for c in cells], dtype=object), "share": np.array([c[2] for c in cells])})
        L = np.array([r.effects["log_hr"] for r in rr])         # the columns and times are those of the fit
        limits = np.array([_core.quantile(v, [_ew.ew(_ew.COMPLEMENT, upper), upper]) for v in L.T])
        one["ci"] = Table({"column": u.effects["column"], "time": u.effects["time"], "lower": _ew.ew(_ew.EXP, limits[:, 0]), "upper": _ew.ew(_ew.EXP, limits[:, 1])})
    return out


def _core_upper(level):
    """1 - (1 - level) / 2."""
    return _ew.ew(_ew.COMPLEMENT, _ew.ew(_ew.DIV, _ew.ew(_ew.COMPLEMENT, level), 2))


# ---------------------------------------------------------------------------------------------- the report
def _title(s):
    return s[:1].upper() + s[1:]


def _share(v):
    return f"{fmt.as_character_num(_ew.ew(_ew.ROUND, _ew.ew(_ew.MUL, v, 100)))}%"


def _counts(v):
    return ["NA" if math.isnan(k) else str(int(k)) for k in np.asarray(v, dtype=np.float64).tolist()]


def _reading(x, u):
    """One sentence for every column whose effect changes over time."""
    ratio, out = RATIO[x.kind], []
    one = lambda v: fmt.format_real([v], trim=True)[0]
    for m in u.final["map"]:
        if not m.tv:
            continue
        name = x._names[m["col"]]
        e, cv = ({c: t[c][t["column"] == name] for c in EFFECTS[3:]} for t in (u.effects, u.curve))
        a, b = ({c: float(v[i]) for c, v in e.items()} for i in (0, -1))
        clear = lambda r: r["lower"] > 1 or r["upper"] < 1       # the interval excludes 1
        far = lambda r: _ew.ew(_ew.ABSDIFF, r["log_hr"], 0)
        side = lambda r: "above" if r["log_hr"] > 0 else "below"
        if np.sign(a["log_hr"]) != np.sign(b["log_hr"]) and clear(a) and clear(b):
            inside = (cv["time"] >= a["time"]) & (cv["time"] <= b["time"])
            t, s = cv["time"][inside], np.sign(cv["log_hr"][inside])
            cross = np.flatnonzero(s[:-1] != s[1:])
            shape = f"changes direction (from {side(a)} 1 to {side(b)} 1)" + (f" near t = {one(_ew.ew(_ew.SIGNIF, t[cross[0] + 1], 2))}" if len(cross) else "")
        elif _ew.ew(_ew.ABSDIFF, b["log_hr"], a["log_hr"]) < 0.05:
            shape = "hardly changes between these times"
        else:
            shape = "moves towards 1 (the effect weakens)" if far(b) < far(a) else "moves away from 1 (the effect strengthens)"
        text = [f"{_render.num(r['hr'], 2)[0]} ({_render.ci_text(r['lower'], r['upper'])[0]}) at t = {one(r['time'])}" for r in (a, b)]
        out.append(f"- {x._pretty([name])[0]} ({m.basis.label}): {ratio} {text[0]}, {text[1]}; the {ratio} {shape}.")
    return out


def _screening_columns(x, u):
    sc = u.screening
    return {"term": x._pretty(sc["term"]), "chi-square": _render.num(sc["chisq"], 2), "df": _counts(sc["df"]), "p": _render.pval(sc["p"]), "p (Holm)": _render.pval(sc["p_holm"]),
            "considered": ["yes" if c else "no" for c in sc["considered"]]}


def _stability_lines(x, u, bt):
    if bt.freq is None:
        return ["", f"Bootstrap: only {bt.ok} of {bt.B} samples could be analysed; no stability results"]
    fq, order = bt.freq, {t: i for i, t in enumerate(u.selected)}
    rows = sorted(range(len(fq)), key=lambda i: (order[fq["term"][i]], -fq["share"][i]))
    out = ["", f"Stability of the choice ({bt.ok} of {bt.B} bootstrap samples)",
           *_render.table_lines({"term": x._pretty(fq["term"][rows]), "form": fq["form"][rows], "chosen in": [_share(v) for v in fq["share"][rows]]})]
    varying = [t for t, f in u.selected.items() if f != "constant"]
    if varying:
        shares = [_share(_core.reduce(_core.SUM, fq["share"][(fq["term"] == t) & (fq["form"] != "constant")])) for t in varying]
        out.append(f"  Share of the samples with a time-varying effect: {', '.join(f'{n} {s}' for n, s in zip(x._pretty(varying), shares))}.")
        weak = [t for t in sorted(varying) if max(fq["share"][fq["term"] == t]) < 0.5]
        if weak:
            out.append(f"  The form is not well determined for {', '.join(x._pretty(weak))} (no form chosen in half of the samples): report the hazard ratios at a few times, "
                       "with the bootstrap intervals, rather than the form.")
    return out


def _unit_lines(x, u, detail):
    ratio, ci = RATIO[x.kind], f"{_render.pct(x.level)} CI"
    bt = None if x.bootstrap is None else x.bootstrap[u.label]
    out = [f"== {_title(u.label)} =="] if len(x.units) > 1 else []
    out += [f"Test of a constant effect ({u.nevent} events)", *_render.table_lines(_screening_columns(x, u))]
    g = u["global"]
    if g is not None:
        out.append(f"  global: chi-square {_render.num(g.chisq, 2)[0]} on {g.df} df, p {_render.pval(g.p)[0]}")
    considered = set(u.screening["term"][u.screening["considered"]]) if detail else ()
    c = u.comparison
    i = [k for k, t in enumerate(c["term"]) if u.selected[t] != "constant" or t in considered]
    if i:
        out += ["", "Comparison of forms (LR: against a constant effect)",
                *_render.table_lines({"term": x._pretty(c["term"][i]), "form": c["label"][i], "log-lik": _render.num(c["loglik"][i], 2), "par": _counts(c["k"][i]), "LR": _render.num(c["lr"][i], 2),
                                      "p": _render.pval(c["p_lr"][i]), f"d{x.settings.args['criterion'].upper()}": _render.num(c["delta"][i], 1), "chosen": ["<-" if v else "" for v in c["chosen"][i]]})]
    varying = {t: f for t, f in u.selected.items() if f != "constant"}
    out += ["", "Chosen: " + "; ".join(f"{n} = {f}" for n, f in zip(x._pretty(varying), varying.values())) if varying else "Chosen: every effect constant (proportional hazards kept)."]
    e = u.effects
    if u.any_tv:
        out.append(f"Final model: likelihood ratio test of all time-varying terms {_render.num(u.final.lr, 2)[0]} on {u.final.lr_df} df, p {_render.pval(u.final.p)[0]}"
                   + ("; robust standard errors" if u.final.robust else ""))
        i = np.flatnonzero(e["form"] != "constant")
        cols = {"term": x._pretty(e["column"][i]), "time": fmt.format_real(e["time"][i]), ratio: _render.num(e["hr"][i], 2), ci: _render.ci_text(e["lower"][i], e["upper"][i]),
                "p": _render.pval(e["p"][i])}
        if bt is not None and bt.ci is not None:
            cols[f"bootstrap {ci}"] = _render.ci_text(bt.ci["lower"][i], bt.ci["upper"][i])
        out += ["", f"{ratio} over time", *_render.table_lines(cols), "", "Reading:", *_reading(x, u)]
    i = [k * len(u.times) for k, m in enumerate(u.final["map"]) if not m.tv]
    if detail and i:
        out += ["", "Constant effects in the final model",
                *_render.table_lines({"term": x._pretty(e["column"][i]), ratio: _render.num(e["hr"][i], 2), ci: _render.ci_text(e["lower"][i], e["upper"][i]), "p": _render.pval(e["p"][i])})]
    if bt is not None:
        out += _stability_lines(x, u, bt)
    return [*out, *(["", *(f"Note: {n}" for n in u.notes)] if u.notes else []), ""]


def _lines(x, detail=False):
    s = x.settings.args
    screen = {"holm": f"Holm-adjusted p < {fmt.as_character_num(s['alpha'])}", "unadjusted": f"p < {fmt.as_character_num(s['alpha'])}", "all": "every term considered"}[s["screen"]]
    out = [f"Time-varying effects in a {dict(cox='Cox model', csc='cause-specific Cox model', fg='Fine-Gray model')[x.kind]}",
           f"  Screening: {'Zhou-Fine-Laird' if x.kind == 'fg' else 'Grambsch-Therneau'} score test per term (time scale {s['transform']}), {screen}",
           f"  Forms compared: {', '.join(x.forms)}; chosen by {s['criterion'].upper()}", ""]
    for u in x.units.values():
        out += _unit_lines(x, u, detail)
    return [*out, "Cautions:", "- The forms were chosen from the same data; the intervals of the final model do not include that choice.",
            "  Use bootstrap = 200 for intervals and a stability check that include it." if x.bootstrap is None else "  The bootstrap intervals include the screening and the choice of the forms.",
            "- A non-significant test is not proof of proportional hazards; with few events the test has little power.", "- Judge the size of the change on plot(x), not only the p-values.",
            "", *_render.method_lines(x._method_keys())]


def _methods_text(x):
    """The methods in words, for the HTML report."""
    s = x.settings.args
    alpha = fmt.as_character_num(s["alpha"])
    fg = x.kind == "fg"
    return (f"<p>For every term the proportional {'subdistribution ' if fg else ''}hazards assumption was tested with the score test of "
            f"{'Zhou, Fine and Laird (2013)' if fg else 'Grambsch and Therneau (1994)'} (time scale: {s['transform']}), "
            + {"holm": f"and terms with a Holm (1979) adjusted p-value below {alpha} were considered for a time-varying effect. ",
               "unadjusted": f"and terms with a p-value below {alpha} were considered for a time-varying effect. ", "all": "and every term was considered for a time-varying effect. "}[s["screen"]]
            + f"For each such term the log hazard ratio was modelled as beta + gamma'B(t) with the forms {escape(', '.join(x.forms))} (log-linear: B(t) = log(t / median event time); step: an "
            "indicator of t after a change point chosen by profile likelihood among the 20th to 80th percentiles of the event times, counted as one extra parameter; spline: a natural cubic "
            f"spline in log t with {int(s['df'])} degrees of freedom, as in Hess (1994)), each fitted by partial likelihood with the form evaluated at {'quantiles of the event times' if any(u.grid for u in x.units.values()) else 'every event time'} (Therneau and Grambsch 2000, "
            f"Chapter 6), and the form with the smallest {s['criterion'].upper()} was chosen {'(Akaike 1974)' if s['criterion'] == 'aic' else '(Schwarz 1978)'}. The final model contains all "
            "chosen forms together. "
            + ("For the Fine-Gray model the same was done on the weighted counting-process data of Geskus (2011), with robust standard errors (Lin and Wei 1989). " if fg else "")
            + ("" if x.bootstrap is None else f"The whole procedure was repeated in {next(iter(x.bootstrap.values())).B} bootstrap samples of the subjects (Efron and Tibshirani 1993); the "
               "percentile intervals and the frequencies with which each form was chosen include the screening and the choice. ") + "</p>")


class TimeEffects(Result):
    """The result of :func:`time_effects`. Attributes: ``kind`` ("cox", "csc" or "fg"), ``fit`` (the model it was made from), ``forms``, ``level`` and ``units``, a
    dict with one element per analysis (the event, or every cause) that holds ``screening`` (term, chisq, df, p, p_holm, considered), ``comparison`` (one row per
    term and form: loglik, k, ic, delta, lr, lr_df, p_lr, converged, chosen), ``selected`` (the form of every term), ``final`` (coefficients, vcov, the likelihood
    ratio test lr, lr_df, p of all time-varying terms), ``effects`` (hazard ratios at ``times``), ``curve`` (the same over the follow-up) and ``notes``.
    ``bootstrap``: for every analysis the frequencies of the choice ``freq`` and the percentile limits ``ci``, or None."""
    _r_class = "TimeEffects"
    _slots = ("model_call", "fit", "kind", "units", "settings", "forms", "bootstrap", "level")

    def _undefined_text(self, generic):
        return (f"{generic}() is not defined for the result of time_effects(), which is an estimator or a table and not a regression model; "
                "use summary(), predict(), to_frame() and plot()")

    def _method_keys(self):
        s, f = self.settings.args, self.forms
        return ["zhou2013" if self.kind == "fg" else "grambsch1994", "therneau2000", *(["holm1979"] if s["screen"] == "holm" else []), *(["hess1994", "gray1992"] if "spline" in f else []),
                "akaike1974" if s["criterion"] == "aic" else "schwarz1978", "buchholz2011", *(["fine_gray1999", "geskus2011", "lin_wei1989"] if self.kind == "fg" else []),
                *(["prentice1978"] if self.kind == "csc" else []), *(["efron1993"] if self.bootstrap is not None else [])]

    @property
    def _names(self):
        return self.fit._frame.colnames

    def _pretty(self, terms):
        return pretty_terms(list(terms), self.fit.xlevels)

    def __repr__(self):
        return "\n".join(_lines(self))

    def summary(self):
        """The printed result with the comparison for every screened term and the constant effects, as text that is printed."""
        return TimeEffectsSummary("\n".join(_lines(self, detail=True)))

    def table(self, what="effects"):
        """One of the tables as a :class:`Table`; see :meth:`to_frame`."""
        if not isinstance(what, str) or what not in FRAMES:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in FRAMES))
        if what == "stability" and self.bootstrap is None:
            raise InvalidInputError("no bootstrap: use time_effects(..., bootstrap = 200)")
        parts = []
        for u in self.units.values():
            if what == "coefficients":
                b, se = u.final.coefficients, _core.se_of(u.final.vcov.values)
                w = _core.wald(b.values, se, upper_quantile(0.95))
                d = Table({"term": np.array(b.names, dtype=object), "estimate": b.values, "se": se, "z": w["z"], "p": w["p"]})
            elif what == "forms":
                d = Table({k: u.comparison[k] for k in ("term", "form", "label", "loglik", "k", "ic", "delta", "lr", "lr_df", "p_lr", "converged", "chosen")})
            else:
                d = u.effects if what == "effects" else u.screening if what == "screening" else self.bootstrap[u.label].freq
            if d is not None and len(d):
                parts.append(d if len(self.units) == 1 else Table({"cause": np.full(len(d), u.cause), **d.to_dict()}))
        if not parts:
            raise InvalidInputError("the bootstrap has no stability results: fewer than half of its samples could be analysed")
        return Table({c: np.concatenate([p[c] for p in parts]) for c in parts[0].names})

    def to_frame(self, what="effects"):
        """A table of the result as a pandas data frame.

        what: "effects" (hazard ratios at the chosen times), "screening" (the tests of a constant effect), "forms" (the comparison of the forms), "coefficients" (of
        the final model) or "stability" (how often the bootstrap chose every form). With several causes the first column is the cause.
        """
        return self.table(what).to_frame()

    # ---- prediction
    def _increments(self, u, Xn, strata, offset):
        """The hazard increments of the rows Xn at the event times of one analysis: dH0(t) exp(x'b + sum_j x_j B_j(t)'b_j)."""
        timed, b, nr = u.rows, u.final.coefficients.values, len(Xn)
        t, H, s = timed.baseline(b)
        at = np.unique(t)
        p = Xn.shape[1]
        LP = np.repeat(np.atleast_1d(_core.linpred(Xn, b[:p].copy(), offset)).reshape(nr, 1), len(at), axis=1)
        for m in u.final["map"]:
            if m.tv:
                g = _core.linpred(timed.B[np.searchsorted(timed.et, at)][:, [v - p for v in m.tv]], b[m.tv])
                LP = _ew.ew(_ew.ADD, LP, _ew.ew(_ew.MUL, np.repeat(Xn[:, [m["col"]]], len(at), axis=1), np.repeat(np.atleast_1d(g).reshape(1, -1), nr, axis=0)))
        out = np.empty(nr * len(at))
        check(lib.sc_hazard_increments(len(t), t, H, s, nr, strata, len(at), at, np.ascontiguousarray(LP), 1, out), "hazard increments")
        return at, out.reshape(nr, len(at))

    @public()
    def predict(self, newdata=None, times=None, cause=None):
        """Survival (from :func:`cox`) or cumulative incidence (from :func:`csc` and :func:`fg`) with the time-varying effects of the final model.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of strata() and of the offsets; None: the rows of the fit.
        times : array-like
            The times, required.
        cause : int or None
            For a model of :func:`csc` the cause, None: the first one. A Fine-Gray model predicts the cause it was fitted for.

        Returns
        -------
        NamedMatrix
            One row per row of newdata and one column per time.
        """
        if times is None:
            raise InvalidInputError("times are needed")
        fit, units = self.fit, list(self.units.values())
        if self.kind == "csc":
            if np.size(cause) != 1:
                raise InvalidInputError("cause must be the number of a cause")
            cause = fit._one(1 if cause is None else cause)
        else:
            own_cause(1 if self.kind == "cox" else fit.cause, cause)
        times = np.ascontiguousarray(np.atleast_1d(times), dtype=np.float64)
        Xn, strata = _centred(fit.X, sx_new_x(fit._frame, newdata)[0]), sx_new_strata(fit._frame, newdata)
        nr, K = len(Xn), len(units)
        strata = np.zeros(nr, dtype=np.int32) if strata is None else np.ascontiguousarray(strata, dtype=np.int32)
        if self.kind == "csc":
            new = fit._rows_of(newdata)
            offsets = [new.total(k) for k in range(1, K + 1)]
        else:
            offsets = [sx_new_offset(fit._frame, newdata)]
        parts = [self._increments(u, Xn, strata, o) for u, o in zip(units, offsets)]
        at = np.unique(np.concatenate([t for t, _ in parts]))
        dH = np.zeros((K, nr, len(at)))
        for k, (t, d) in enumerate(parts):
            dH[k][:, np.searchsorted(at, t)] = d
        out, capped = np.empty(nr * len(times)), np.zeros(nr, dtype=np.int32)
        mode = {"cox": 0, "fg": 1, "csc": 2}[self.kind]
        check(lib.sc_cum_predict(mode, nr, len(at), at, K, dH.reshape(-1), cause - 1 if mode == 2 else 0, int(mode == 2 and bool(fit.product_limit)), len(times), times, out, capped),
              "prediction")
        if mode == 2:
            _capped(capped)
        return NamedMatrix(out.reshape(nr, len(times)), None, time_columns(times))

    # ---- the figure
    def _panels(self, term, cause):
        units = list(self.units.values())
        if cause is not None:
            v = _numbers(cause)
            if v is None or len(v) != 1:
                raise InvalidInputError("cause must be the number of a cause")
            units = [u for u in units if (1 if u.cause is None else u.cause) == v[0]]
            if not units:
                raise InvalidInputError(f"cause {fmt.as_character_num(v[0])} is not in the result")
        if term is not None:
            term = [term] if isinstance(term, str) else list(term) if isinstance(term, (list, tuple, np.ndarray)) else []
            known = {*self._names, *units[0].term_of}
            if not term or not all(isinstance(t, str) and t in known for t in term):
                raise InvalidInputError(f"term not in the model: {', '.join(str(t) for t in term if t not in known) or 'nothing given'}; available: {', '.join(dict.fromkeys(units[0].term_of))}")
        pick = lambda u, m: bool(m.tv) if term is None else self._names[m["col"]] in term or u.term_of[m["col"]] in term
        out = [(u, m) for u in units for m in u.final["map"] if pick(u, m)]
        return (out, True) if out else ([(u, m) for u in units for m in u.final["map"]], False)

    @figure(omit=("shade", "xscale", "yscale"), scale=("ratio", "log"))
    def plot(self, d, term=None, cause=None, residuals=True, scale="ratio", rug=True, grid=False):
        """The effect of every covariate with a time-varying form over the follow-up, one panel per covariate (and cause).

        The solid line is the hazard ratio of the final model with its pointwise band, the dashed line the constant effect of the model with proportional hazards,
        the dotted line no effect. Grey points are the scaled Schoenfeld residuals, which scatter around the true change; those outside the range of the axis are
        not shown. The axis covers the curve and its band over the central 95% of the event times, because a form in log(t) grows without bound near time 0;
        ``ylim`` sets another range. When every effect is constant the residuals of all covariates are drawn.

        Parameters
        ----------
        term : str, list of str or None
            Terms, or names of coefficients; None: those whose effect changes.
        cause : int or None
            One cause of a model of :func:`csc`; None: all.
        residuals : bool
            The scaled Schoenfeld residuals.
        scale : {"ratio", "log"}
            The hazard ratio on a logarithmic axis, or its logarithm.
        rug : bool
            Ticks at the event times.
        grid : bool
            Light grid lines.
        interval, reference : bool
            The band; the lines of the constant effect and of no effect.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`; ``lwd``, ``col`` and ``lty`` are those of the chosen form.

        Returns
        -------
        FigureResult
            ``plot_data()`` has the curves: panel, time, estimate, lower and upper on the scale of the axis.
        """
        panels, varying = self._panels(term, cause)
        ratio, name = scale == "ratio", RATIO[self.kind] if scale == "ratio" else f"log {RATIO[self.kind]}"
        to = (lambda v: _ew.ew(_ew.EXP, v)) if ratio else (lambda v: v)
        shown = residuals and any(u.resid is not None for u, _ in panels)
        d.texts(xlab="Time", ylab=name, subtitle=("" if varying else "Every effect is constant. ") + f"Effect over time ({name}) with its chosen form"
                + (f" and pointwise {percent_text(self.level)} band" if d.on("interval") else "") + ("; grey points: scaled Schoenfeld residuals" if shown else ""))
        d.series(["chosen form"])
        titles = [f"{self._pretty([self._names[m['col']]])[0]}: {m.basis.label if m.tv else 'constant'}" + (f" ({u.label})" if len(self.units) > 1 else "") for u, m in panels]
        if d.on("reference"):
            from matplotlib.lines import Line2D
            d.entries["constant effect (proportional hazards)"] = Line2D([], [], color="#333333", linestyle="--", linewidth=1.1)
            d.entries["no effect"] = Line2D([], [], color=GREY, linestyle=":", linewidth=1.3)
        rows = {k: [] for k in ("panel", "time", "estimate", "lower", "upper")}
        for ax, (u, m), title in zip(d.panels(titles, ncol=min(len(panels), 2 if len(panels) < 7 else 3)), panels, titles):
            col, b0, own = self._names[m["col"]], float(u.constant.coefficients.values[m["col"]]), u.curve["column"] == self._names[m["col"]]
            t, est, lower, upper = u.curve["time"][own], u.curve["log_hr"][own], *(_ew.ew(_ew.LOG, u.curve[k][own]) for k in ("lower", "upper"))
            first, last = _core.quantile(u.event_times, [0.025, 0.975], kind=1)
            mid = (t >= first) & (t <= last)                        # a form in log(t) is unbounded near time 0: the axis shows the range of the central event times
            ends = np.array([*lower[mid], *upper[mid], b0, 0.0]) if d.on("interval") else np.array([*est[mid], b0, 0.0])
            ends = ends[np.isfinite(ends)]
            low, high = _core.reduce(_core.MIN, ends), _core.reduce(_core.MAX, ends)
            room = _ew.ew(_ew.DIV, max(high - low, 0.1), 2)         # half of the range above and below, for the residuals
            low, high = to(low - room), to(high + room)
            if grid:
                ax.grid(color="#E6E6E6", linewidth=0.6)
                ax.set_axisbelow(True)
            if residuals and u.resid is not None:
                y = to(u.resid.y[col])
                ax.plot(u.resid.time, y, linestyle="none", marker="o", markersize=2.2, markeredgewidth=0, color="#4D4D4D", alpha=0.4, zorder=0.8)
            y, lo, hi = to(est), to(lower), to(upper)
            step = m.tv and m.basis.kind == "piecewise"
            d.band(ax, 0, t, lo, hi, step=step)
            d.line(ax, 0, t, y, step=step, zorder=2.2)
            if d.on("reference"):
                ax.axhline(to(b0), color="#333333", linewidth=0.9, linestyle="--", zorder=1.6)
                ax.axhline(to(0.0), color=GREY, linewidth=1.1, linestyle=":", zorder=1.5)
            if rug:
                ax.vlines(u.event_times, 0, 0.025, transform=ax.get_xaxis_transform(), color="#7F7F7F", linewidth=0.5, zorder=1)
            if ratio:
                axis_of_ratios(ax, *(d.limits["y"] or (low, high)), which="y")
            ax.set_ylim(low, high)
            for k, v in zip(rows, ([title] * len(t), t, y, lo, hi)):
                rows[k] += list(v)
        return Table({k: np.array(v, dtype=object if k == "panel" else np.float64) for k, v in rows.items()})

    # ---- report()
    def _report_page(self, width, height):
        from . import __version__
        ratio, num, pval, out = RATIO[self.kind], _render.num, _render.pval, []
        figures = []
        for u in self.units.values():
            c, e = u.comparison, u.effects
            if len(self.units) > 1:
                out.append(f"<h3>{escape(_title(u.label))}</h3>")
            out += ["<h4>Test of a constant effect</h4>", html_table(_screening_columns(self, u)), "<h4>Comparison of forms</h4>",
                    html_table({"term": self._pretty(c["term"]), "form": c["label"], "log-likelihood": num(c["loglik"], 2), "parameters": _counts(c["k"]), "LR vs constant": num(c["lr"], 2),
                                "p": pval(c["p_lr"]), "delta": num(c["delta"], 1), "chosen": ["yes" if v else "" for v in c["chosen"]]}),
                    f"<h4>{ratio} at chosen times (final model)</h4>",
                    html_table({"term": self._pretty(e["column"]), "form": e["form"], "time": fmt.format_real(e["time"], trim=True), "ratio": num(e["hr"]), "lower": num(e["lower"]),
                                "upper": num(e["upper"]), "p": pval(e["p"])})]
            for m in u.final["map"]:
                if m.tv:
                    col = self._names[m["col"]]
                    figures.append(image(functools.partial(self.plot, col, u.cause), col, width, height))
        if figures:
            figures = ["<h2>Figures</h2>", "<p>Solid line and band: the chosen form with its pointwise confidence band; dashed: the constant (proportional hazards) fit; dotted: no effect; grey "
                       "points: scaled Schoenfeld residuals.</p>", *figures]
        choice = ("; rerun with <code>bootstrap = 200</code> for intervals and a stability check that do." if self.bootstrap is None else
                  "; the bootstrap intervals and selection frequencies do.")
        refs = sorted((BIB[k][1] for k in dict.fromkeys(self._method_keys())), key=_order)
        return "\n".join(["<!DOCTYPE html><html><head><meta charset='utf-8'><title>SurvX time-varying effects</title>", STYLE, "</head><body>", "<h1>Time-varying effects</h1>",
                          f"<p>survx {__version__} (Python), {datetime.datetime.now():%Y-%m-%d %H:%M}</p>", "<h2>Summary</h2>", f"<pre>{escape(chr(10).join(_lines(self, detail=True)))}</pre>",
                          "<h2>Tables</h2>", *out, *figures, "<h2>Methods</h2>", _methods_text(self),
                          f"<p><b>Cautions.</b> The forms were chosen from the same data, so the model-based intervals do not include that choice{choice} A non-significant test is not evidence of "
                          "proportional hazards when there are few events.</p>", "<h2>Code</h2>", f"<pre>{escape(self.model_call)}</pre>", "<h2>References</h2>",
                          *(f"<p>{escape(r)}</p>" for r in refs), "</body></html>"])


class TimeEffectsSummary(str):
    """The text of ``summary()``: printed as it is."""

    def __repr__(self):
        return str(self)


# ---------------------------------------------------------------------------------------------- the function
def _some_times(name, v, what):
    if v is None:
        return None
    x = _numbers(v)
    if not x or not all(math.isfinite(k) and k > 0 for k in x):
        raise InvalidInputError(f"{name} must be positive numbers{what}")
    return np.array(x)


def _checked_terms(terms, data):
    if terms is None:
        return data.terms
    terms = [terms] if isinstance(terms, str) else list(terms)
    bad = [t for t in terms if t not in data.terms]
    if bad:
        raise InvalidInputError(f"terms not in the model: {', '.join(map(str, bad))}; available: {', '.join(data.terms)}")
    return terms


def _checked_fix(fix, data, forms):
    if fix is None:
        return {}
    if not isinstance(fix, dict) or not fix or not all(isinstance(k, str) for k in fix):
        raise InvalidTypeError('fix must be a dict from terms to forms, for example {"age": "log"}')
    bad = [t for t in fix if t not in data.terms]
    if bad:
        raise InvalidInputError(f"fix: terms not in the model: {', '.join(bad)}")
    bad = [str(f) for f in fix.values() if not isinstance(f, str) or f not in [k.name for k in forms]]
    if bad:
        raise InvalidInputError(f"fix: forms not among 'forms': {', '.join(bad)}")
    return dict(fix)


class _Spec:
    """The choices of the procedure."""

    def __init__(self, **values):
        self.__dict__.update(values)


@public(screen=("holm", "unadjusted", "all"), criterion=("aic", "bic"), transform=TRANSFORMS)
def time_effects(fit, forms=("constant", "log", "piecewise", "spline"), terms=None, fix=None, screen="holm", alpha=0.05, criterion="aic", transform="km", df=3, breaks=None, times=None,
                 level=0.95, bootstrap=0, rng=None, max_rows=5e7, threads=2):
    """Time-varying effects: detect them, choose their form and refit the model.

    Checks whether the effect of each covariate of a Cox, cause-specific Cox or Fine-Gray model changes over the follow-up, compares several forms of the change, refits the
    model with the chosen forms and reports the hazard ratio as a function of time, in a table, in plain words and in a figure.

    Use it when :func:`ph_test` has flagged a covariate, or as a routine check of hazard ratios that are to be reported. When the form is known in advance write it in the
    formula with ``tt()`` of :func:`cox`; for a test alone use :func:`ph_test`. The tests, the comparison and the final model are reported separately, so that every step can
    be checked, and ``fix`` sets the form of a covariate instead of choosing it.

    Parameters
    ----------
    fit : CoxFit, CSCFit or FineGrayFit
        A model of :func:`cox` without ``tt()``, of :func:`csc` with the Cox baseline, or of :func:`fg`. Its strata, delayed entry, (start, stop] rows, case weights,
        clusters, offsets and censoring models are used.
    forms : list of str and dict
        The forms of the log hazard ratio beta(t) to compare: "constant" (always included), "log", "linear", "piecewise", "spline", and functions of time of your own as a
        dict from names to functions, for example ``["constant", "log", {"sqrt": numpy.sqrt}]``. A function receives an array of times and returns one value (or one row of a
        matrix) for each.
    terms : list of str or None
        The terms of the formula that are examined; None: all. The others keep a constant effect.
    fix : dict or None
        The forms of terms that are set and not chosen, for example ``{"treatment": "piecewise"}``.
    screen : {"holm", "unadjusted", "all"}
        The terms that may get a time-varying form: those with a Holm-adjusted p-value of the test below alpha, those with a p-value below alpha, or every term.
    alpha : float
        Level of the tests.
    criterion : {"aic", "bic"}
        How the form is chosen among the candidates of a term. The penalty of "bic" is the logarithm of the number of events.
    transform : {"km", "rank", "identity", "log"}
        Time scale of the test, as in :func:`ph_test`.
    df : int
        Degrees of freedom of the spline, 1 to 8.
    breaks : float, list of float or None
        Times at which the "piecewise" effect may step; None: one change point chosen from the data.
    times : float, list of float or None
        Times at which the hazard ratios are reported; None: the 10th, 25th, 50th, 75th and 90th percentiles of the event times, with two significant digits.
    level : float
        Confidence level.
    bootstrap : int
        Number of bootstrap samples of the subjects (or clusters) in which the whole procedure is repeated: 0, or 20 to 1000000. 200 or more give percentile intervals that
        include the choice of the forms, and the frequency with which every form is chosen.
    rng : int or numpy.random.Generator
        Random numbers of the bootstrap, required with ``bootstrap``. The number that R takes as ``seed`` with ``rng = "core"`` gives the same samples.
    max_rows : float
        Largest number of subjects at risk, summed over the event times, for which the forms change at every event time (inf: no limit). Beyond it all forms but the steps change at up to 3200
        quantiles of the event times, a close approximation, and a note says so.
    threads : int
        Threads (at most 1024) on which the models of the forms are fitted; the results do not depend on it.

    Returns
    -------
    TimeEffects
        With ``summary()``, ``to_frame(what)``, ``plot(term, cause)``, ``predict(newdata, times, cause)`` and :func:`report`. ``units`` holds the tables of every analysis.

    Notes
    -----
    The log hazard ratio of a column x is beta(t) = beta + gamma' B(t): B = log(t / m) with the median event time m ("log"), t - m ("linear"), the indicator of t after a change
    point ("piecewise"), or a natural cubic spline in log t with knots at quantiles of the log event times ("spline"; Hess 1994). A change point chosen from the data is the one
    of the highest likelihood among the 20th to 80th percentiles of the event times and counts as one parameter; its likelihood ratio test is approximate. A factor has one
    changing term per level. Every model is fitted by the partial likelihood of the rows split at every event time (which are not made), as with ``tt()`` (Therneau and Grambsch 2000, chapter 6).

    The steps for every analysis: the score test of a constant effect of every term (Grambsch and Therneau 1994; for a Fine-Gray model Zhou, Fine and Laird 2013), as in
    :func:`ph_test`; the comparison of the forms of every term with the other terms constant; the final model with all chosen forms, in which the term that gains least is made
    constant when it does not converge (a note says so); the hazard ratios with Wald intervals. These intervals do not include the choice of the forms; those of
    ``bootstrap`` do.

    For a Fine-Gray model the weighted rows of Geskus (2011) are used, with standard errors clustered on the subject (Lin and Wei 1989). With a censoring model the standard
    errors include its estimation, unless the fit has strata or censoring groups (a note says so). The log-likelihood is then a
    pseudo-likelihood, so that the criterion is a guide.

    With delayed entry the time scale "km" of the test can end at an early time at which only one subject is at risk; a note then recommends ``transform="rank"``.

    With fewer than about ten events per parameter the comparison is unreliable and the test has little power. A form chosen in less than half of the bootstrap samples is not
    well determined: report the hazard ratios at a few times rather than the form. Sources: ``sx_references("time_effects")``.

    Models of :func:`parsurv`, :func:`cure`, :func:`directcif`, :func:`cifreg_binom`, :func:`pseudo_glm`, models with ``frailty()`` and landmark supermodels are refused.

    See Also
    --------
    ph_test, cox, tt_effect, fg, csc, model_scan, rmst, report

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(4)
    >>> x, z = r.integers(0, 2, 400), r.normal(size=400)
    >>> t = 3 * np.exp(-0.3 * z) * r.weibull(np.where(x == 1, 0.7, 1.4))
    >>> c = r.uniform(0, 6, 400)
    >>> d = {"time": np.minimum(t, c), "status": (t <= c).astype(int), "x": x, "z": z}
    >>> fit = survx.cox("Event(time, status) ~ x + z", d)
    >>> te = survx.time_effects(fit)
    >>> te.units["the event"].selected["x"] != "constant"
    True
    >>> risk = te.predict({"x": [0, 1], "z": [0, 0]}, times=[1, 2, 4])
    >>> fixed = survx.time_effects(fit, fix={"x": "piecewise"}, breaks=1)
    >>> own = survx.time_effects(fit, forms=["constant", "log", {"sqrt": np.sqrt}])
    >>> figure = te.plot()                                                       # doctest: +SKIP
    """
    if isinstance(max_rows, (bool, np.bool_)) or max_rows < 1:
        raise InvalidInputError("max_rows must be one number, 1 or larger (inf: no limit)")
    if not 0 < alpha < 1:
        raise InvalidInputError("alpha must be a number between 0 and 1")
    if not 0 < level < 1:
        raise InvalidInputError("level must be a number between 0 and 1")
    if not 1 <= df <= 8:
        raise InvalidInputError("df must be an integer from 1 to 8")
    if not float(bootstrap).is_integer() or not 0 <= bootstrap <= 10**6:
        raise InvalidInputError("bootstrap must be 0 or a number of resamples (at most 1000000)")
    if 0 < bootstrap < 20:
        raise InvalidInputError("bootstrap: use at least 20 resamples (200 or more for intervals)")
    seed = resolve_seed(rng) if bootstrap else None
    times, breaks = _some_times("times", times, ""), _some_times("breaks", breaks, " (times at which the effect may change)")
    data, numbers = _data_of(fit)
    specs, given = _forms(forms), dict(forms=forms, terms=terms, fix=fix, screen=screen, alpha=alpha, criterion=criterion, transform=transform, df=int(df), breaks=breaks, times=times,
                                       level=level, bootstrap=int(bootstrap), max_rows=max_rows, threads=int(threads))
    grid, m = np.empty(16), np.zeros(1, dtype=np.int32)
    check(lib.sc_grid(1, 0.2, 0.8, 0.1, 0, len(grid), grid, m), "grid")
    spec = _Spec(forms=specs, fix=_checked_fix(fix, data, specs), terms=_checked_terms(terms, data), screen=screen, alpha=alpha, criterion=criterion, transform=transform, df=int(df),
                 breaks=breaks, level=level, max_rows=max_rows, threads=int(threads), search=grid[: int(m[0])].copy(), names=fit._frame.colnames)
    units = [_unit(data, k, spec, times) for k in numbers]
    boot = _bootstrap(data, spec, units, numbers, int(bootstrap), seed) if bootstrap else None
    record = Record("time_effects", {**given, "forms": [f.name for f in specs], "terms": spec.terms}, seed=seed,
                    seed_from=None if not bootstrap else "generator" if isinstance(rng, np.random.Generator) else "user")
    out = TimeEffects(model_call=_call(given, rng if bootstrap else None), fit=fit, kind=data.kind, units=RList({u.label: u for u in units}), settings=record, forms=[f.name for f in specs],
                       bootstrap=boot, level=float(level), _record=record)
    out.__dict__["_given"] = given                          # the arguments, for a refit of the whole procedure (adjusted_risk())
    return out


def _call(given, rng):
    """The call as text, with the arguments that differ from their default."""
    defaults = dict(forms=("constant", "log", "piecewise", "spline"), terms=None, fix=None, screen="holm", alpha=0.05, criterion="aic", transform="km", df=3, breaks=None, times=None, level=0.95,
                    bootstrap=0, max_rows=5e7, threads=2)
    text = lambda v: repr(v.tolist() if isinstance(v, np.ndarray) else v)
    same = lambda a, b: a is b or not isinstance(a, np.ndarray) and (list(a) == list(b) if isinstance(a, (list, tuple)) and isinstance(b, tuple) else a == b)
    own = [f"{k}={text(v)}" for k, v in given.items() if not same(v, defaults[k])]
    return f"time_effects({', '.join(['fit', *own, *([f'rng={rng!r}'] if isinstance(rng, int) else [])])})"
