"""The numbers behind assess() for several sources and times: arrays go to the core and come back, nothing is computed here (.sx_assess,
.sx_assess_integrated, .sx_dstat, .sx_roc, .assess_slope, .sx_pair_diffs, .sx_rebase and .sx_best of r/R/assess.R, .assess_weights and
.assess_censoring_check of r/R/zzc-assess.R, .assess_threshold of r/R/zzc-assess-threshold.R)."""
import warnings

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._errors import ConvergenceError, InvalidInputError, InvalidTypeError, SurvXError, check
from ._formula import FormulaError, _one_sided, check_collinear, sx_frame
from ._lib import lib
from ._reval import Env
from ._rlang import Call, call_name, deparse, symbols
from ._rvalues import Char, Factor, column_names, row_na
from .cox import cox
from .finegray import fg
from .methods import estimates, upper_quantile
from .metrics import ASSESS_COLS
from .results import Table

COL = {k: i for i, k in enumerate(ASSESS_COLS)}
CURVE = ("sensitivity", "specificity", "ppv", "npv")
IBS_COLS = ("ibs", "se", "lower", "upper", "ibs_null", "ipa", "diff", "diff_se", "diff_p")
DIFFS = ("brier_diff", "brier_diff_se", "brier_diff_p", "auc_diff", "auc_diff_se", "auc_diff_p")


def shown(v):
    """paste(format(v), collapse = ", ")."""
    return ", ".join(fmt.format_real(np.atleast_1d(np.asarray(v, dtype=np.float64))))


def text(v):
    """format() of one number."""
    return fmt.format_real([v])[0]


def _by_column(M):
    return np.ascontiguousarray(np.asarray(M, dtype=np.float64).T).reshape(-1)


def _stacked(risks):
    return np.concatenate([_by_column(r) for r in risks])


def _censoring(cens):
    """The four arguments of the core that say how the censoring weights were estimated; None: they are taken as known."""
    if cens is None:
        return 0, 0, None, None
    X = cens.get("X")
    return cens["type"], 0 if X is None else X.shape[1], X, cens.get("strata")


def measures(time, c, risks, times, cause, groups=10, level=0.95, W=None, mask=7, weights=None, cluster=None, cens=None):
    """The 23 measures of M sources at the times: an array [source, time, measure], and the reference source of every time (-1: none)."""
    M, nt = len(risks), len(times)
    out, ref = np.empty(len(ASSESS_COLS) * nt * M), np.zeros(nt, dtype=np.int32)
    check(lib.sc_assess(len(time), time, c, cause, nt, times, M, _stacked(risks), groups, upper_quantile(level), out, ref, None if W is None else _by_column(W), mask,
                        weights, cluster, *_censoring(cens)), "prediction measures")
    return out.reshape(M, nt, len(ASSESS_COLS)), ref


def integrated(time, c, risks, times, cause, level=0.95, W=None, weights=None, cluster=None, cens=None):
    """The integrated Brier score: one row per source with IBS_COLS, and the reference source (-1: none)."""
    M = len(risks)
    out, ref = np.empty(9 * M), np.zeros(1, dtype=np.int32)
    check(lib.sc_assess_integrated(len(time), time, c, cause, len(times), times, M, _stacked(risks), upper_quantile(level), out, ref, None if W is None else _by_column(W),
                                   weights, cluster, *_censoring(cens)), "integrated Brier score")
    return out.reshape(M, 9), int(ref[0])


def dstat(time, status, index, level=0.95):
    """D and R2_D of a prognostic index: D, se, lower, upper, R2_D, its lower and upper limit."""
    out = np.empty(9)
    rc = lib.sc_dstat(len(time), time, status, np.ascontiguousarray(index, dtype=np.float64), 1, level, out)
    if rc == -4:
        raise InvalidInputError("D needs at least two events")
    if rc == -3:
        raise ConvergenceError("D: the Cox model of the normal scores did not converge")
    check(rc, "D and R2_D")
    return out[:7]


def roc(time, c, risk, t, cause, w=None, weights=None):
    """The time-dependent ROC curve of the risks at t: thr, sens, spec, ppv, npv; None without a case or a control."""
    n = len(time)
    m, curve, auc, cov = np.zeros(1, dtype=np.int32), [np.empty(n + 1) for _ in range(5)], np.empty(1), np.empty(1)
    check(lib.sc_roc_cd(n, time, c, cause, 1, np.ascontiguousarray(risk, dtype=np.float64), 1, np.array([t], dtype=np.float64), 0, 0.0, 0, w, weights, None, 0, 0, None, None,
                        m, *curve, auc, cov, None), "ROC curve")
    k = int(m[0])
    return None if k < 1 else [v[:k] for v in curve]


def at_cutoffs(time, c, risk, t, cause, w, weights, cutoffs):
    """Sensitivity, specificity, PPV and NPV (columns) at every cutoff (rows); missing when there is no curve."""
    r = roc(time, c, risk, t, cause, w, weights)
    out = np.full(4 * len(cutoffs), np.nan)
    if r is not None:
        check(lib.sc_roc_at(len(r[0]), *r, len(cutoffs), cutoffs, out), "values at the cutoffs")
    return out.reshape(-1, 4)


def slope(time, c, risk, cause, zq, weights=None, cluster=None):
    """The calibration slope at one time: the coefficient of the complementary log-log of the predicted risk in a Fine-Gray model (a Cox model without
    competing events): slope, se, lower, upper; missing when the model cannot be fitted."""
    lost = np.full(4, np.nan)
    r = _ew.ew(_ew.PMIN, _ew.ew(_ew.PMAX, risk, 1e-10), 1 - 1e-10)
    lp = _ew.ew(_ew.LOG, _ew.ew(_ew.NEGLOG, _ew.ew(_ew.COMPLEMENT, r)))
    if _core.reduce(_core.MIN, lp) == _core.reduce(_core.MAX, lp):
        return lost
    data = {"time": time, "status": c, "lp": lp, **({} if cluster is None else {".cl": cluster})}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            f = fg("Event(time, status) ~ lp" + ("" if cluster is None else " + cluster(.cl)"), data, cause=cause, weights=weights)
    except SurvXError:
        return lost
    b, se = float(f.coefficients.values[0]), float(_core.se_of(f.vcov_matrix.values)[0])
    wide = _ew.ew(_ew.MUL, zq, se)
    return np.array([b, se, _ew.ew(_ew.SUB, b, wide), _ew.ew(_ew.ADD, b, wide)])


# ---------------------------------------------------------------------------------------------- differences between sources
def pair_differences(labels, time, c, times, cause, risks, chosen, W, weights, cluster, cens):
    """The differences of every pair of sources; the reference of a pair is the one with the lower Brier score, and the p-values are adjusted within a measure
    and time (Holm 1979). None: there are none."""
    M, blocks, rows = len(risks), [b for b in ("brier", "auc") if b in chosen], []
    for two in ((a, b) for a in range(M) for b in range(a + 1, M)):
        pair = [risks[k] for k in two]
        if blocks:
            A, ref = measures(time, c, pair, times, cause, W=W, mask=1 + 2 * ("auc" in blocks), weights=weights, cluster=cluster, cens=cens)
            for j, r in enumerate(ref.tolist()):
                if r >= 0:
                    rows += [(b, times[j], labels[two[1 - r]], labels[two[r]], *(A[1 - r, j, COL[b + k]] for k in ("_diff", "_diff_se", "_diff_p"))) for b in blocks]
        if "ibs" in chosen and len(times) > 1:
            a, r = integrated(time, c, pair, times, cause, 0.95, W, weights, cluster, cens)
            if r >= 0:
                rows.append(("ibs", np.nan, labels[two[1 - r]], labels[two[r]], *a[1 - r, 6:9]))
    if not rows:
        return None
    place = {"brier": 0, "auc": 1, "ibs": 2}
    rows.sort(key=lambda r: (place[r[0]], 0.0 if np.isnan(r[1]) else r[1]))
    col = list(zip(*rows))
    out = {"measure": np.array(col[0], dtype=object), "time": np.array(col[1], dtype=float), "model": np.array(col[2], dtype=object),
           "reference": np.array(col[3], dtype=object), **{k: np.array(v, dtype=float) for k, v in zip(("difference", "se", "p"), col[4:])}}
    holm = np.empty(len(rows))
    keys = np.array([f"{r[0]} {r[1]!r}" for r in rows])
    for k in dict.fromkeys(keys.tolist()):
        i = np.flatnonzero(keys == k)
        adjusted = np.empty(len(i))
        check(lib.sc_p_adjust_holm(len(i), out["p"][i], adjusted), "p-value adjustment")
        holm[i] = adjusted
    return Table({**out, "p_holm": holm})


def best(by, values, M, nt):
    """The index of the best source at every time (-1: none) by the values of the table, or over all times (values: one per source) for the integrated score."""
    if by == "ibs":
        return np.full(nt, -1 if np.isnan(values).all() else int(np.nanargmin(values)))
    v = np.asarray(values).reshape(M, nt)
    return np.array([-1 if np.isnan(k).all() else int(np.nanargmax(k) if by == "auc" else np.nanargmin(k)) for k in v.T])


def rebase(tab, winner, time, c, times, cause, risks, W, weights, cluster, cens):
    """The differences of the table (a dict of columns, changed in place) taken from the source that is best at each time. The core takes them from the one with
    the lowest Brier score: every other source is compared in a call of two, and the sign is turned where the core took the other direction."""
    nt, labels = len(times), tab["source"][::len(times)]
    for b in sorted({k for k in winner.tolist() if k >= 0}):
        where = np.flatnonzero(winner == b)
        for m in range(len(risks)):
            A, ref = measures(time, c, [risks[b], risks[m]], times, cause, W=W, mask=3, weights=weights, cluster=cluster, cens=cens)
            for j in where:
                if ref[j] >= 0:
                    turn = m != b and ref[j] != 0
                    slot = ref[j] if m == b else 0 if turn else 1
                    for k in DIFFS:
                        if k in tab:
                            v = A[slot, j, COL[k]]
                            tab[k][m * nt + j] = _ew.ew(_ew.NEG, v) if turn and k in ("brier_diff", "auc_diff") else v
                tab["reference"][m * nt + j] = labels[b]


# ---------------------------------------------------------------------------------------------- values at cutoffs with bootstrap intervals
def thresholds(risks, labels, times, time, c, cause, cutoffs, W, weights, cluster, level, B, seed):
    """Sensitivity, specificity, PPV and NPV at the cutoffs with percentile bootstrap intervals (Efron and Tibshirani 1993; ADR-034), and the note."""
    n, M, nt, nq = len(time), len(risks), len(times), len(cutoffs)
    def values(i):
        return np.array([[at_cutoffs(time[i], c[i], risks[k][i, j], times[j], cause, None if W is None else np.ascontiguousarray(W[i, j]),
                                     None if weights is None else weights[i], cutoffs) for j in range(nt)] for k in range(M)])
    point = values(np.arange(n))
    units = [np.array([i]) for i in range(n)] if cluster is None else [np.flatnonzero(cluster == g) for g in range(len(np.unique(cluster)))]
    draws = _core.resample(len(units), B, seed)
    sample = np.full((B, point.size), np.nan)
    for b in range(B):
        i = draws[b] if cluster is None else np.concatenate([units[u] for u in draws[b]])
        try:
            sample[b] = values(i).reshape(-1)
        except SurvXError:                                     # a sample without a curve is left out of the interval
            continue
    sd, lower, upper = (np.empty(point.size) for _ in range(3))
    check(lib.sc_boot_summary(B, point.size, sample.reshape(-1), 1, level, sd, lower, upper), "bootstrap summary")
    lower, upper = lower.reshape(point.shape), upper.reshape(point.shape)
    out = {"source": np.repeat(np.array(labels, dtype=object), nt * nq), "time": np.tile(np.repeat(times, nq), M), "cutoff": np.tile(cutoffs, M * nt)}
    for s, k in enumerate(CURVE):
        out.update({k: point[..., s].reshape(-1), f"{k}_lower": lower[..., s].reshape(-1), f"{k}_upper": upper[..., s].reshape(-1)})
    competing = ((c > 0) & (c != cause)).any()
    return Table(out), ("sensitivity, specificity, PPV and NPV at the cutoffs: the cumulative/dynamic ROC curve at each time (Heagerty et al. 2000"
                        f"{'; Blanche et al. 2013 with competing risks' if competing else ''}) read at the smallest observed risk not below the cutoff, a subject being positive when the "
                        "predicted risk is at least the cutoff; the predictive values are those of the curve, with the prevalence of the sample; intervals: "
                        f"{_render.pct(level)} percentile bootstrap ({B} replicates, resampling {'subjects' if cluster is None else 'whole clusters'}; Efron and Tibshirani 1993, no "
                        "published study of its coverage for these values), the models are not refitted and the censoring weights are not estimated again")


# ---------------------------------------------------------------------------------------------- censoring weights
MARGINAL = "Kaplan-Meier estimate of the censoring distribution (marginal)"
ASK = 'censoring must be None, "km", a one-sided formula ("~ x1 + x2", "~ strata(g)"), a matrix of weights or a function(data, times, time, status)'


class _Outcome:
    """The data with two more columns: a time and a status."""

    def __init__(self, data, time, status):
        self._data, self._own = data, {".sx_ct": time, ".sx_cs": status}

    def keys(self):
        return [*(str(k) for k in column_names(self._data)), *self._own]

    def __getitem__(self, name):
        return self._own[name] if name in self._own else self._data[name]


def _calls(node):
    """The names of the functions called in an expression."""
    return {call_name(node)}.union(*map(_calls, node.args)) if isinstance(node, Call) else set()


def _model_of_censoring(formula, time, status, data):
    """The covariates and strata of a formula for the censoring distribution."""
    if data is None:
        raise InvalidInputError(f"censoring = {formula} needs data = (the columns of the formula)")
    try:
        node = _one_sided(formula, "censoring")
    except FormulaError:
        raise InvalidInputError('censoring = formula must be one-sided, for example "~ age + sex" or "~ strata(centre)"') from None
    written = "~" + deparse(node)
    if "." in symbols(node):
        raise InvalidInputError(f'censoring = {written}: name the columns; "." would take the outcome into the censoring model')
    special = next((k for k in ("cluster", "frailty", "tt", "offset") if k in _calls(node)), None)
    if special:
        raise InvalidInputError(f"censoring = {written}: {special}() has no meaning in a model for the censoring distribution")
    try:
        f = sx_frame(f"Event(.sx_ct, .sx_cs) ~ {deparse(node)}", _Outcome(data, time, (status == 0).astype(np.int32)), what="censoring", specials_ok=True, collinear_ok=True)
        if f.X.shape[1]:
            check_collinear(f.X, f.colnames, "covariates of the censoring model")
    except SurvXError as e:
        raise InvalidInputError(f"censoring = {written}: {e}") from None
    if len(f.time) != len(time):
        raise InvalidInputError(f"censoring: the covariates of the censoring model have missing values ({len(time) - len(f.time)} subjects); the censoring model needs complete data")
    return np.ascontiguousarray(f.X) if f.X.shape[1] else None, f.strata, written


def _weights_given(w, n, times):
    nt = len(times)
    if isinstance(w, dict) and not hasattr(w, "columns"):
        w = next(iter(w.values()), None)
    try:
        a = np.asarray(w.to_numpy() if hasattr(w, "to_numpy") else w, dtype=np.float64)
    except (TypeError, ValueError):
        raise InvalidTypeError(ASK) from None
    a = a.reshape(-1, 1) if a.ndim == 1 else a
    if a.ndim != 2 or a.shape != (n, nt):
        raise InvalidInputError(f"censoring: the weights must be a numeric matrix with {n} rows (subjects) and {nt} columns (times {shown(times)}); got "
                                f"{' x '.join(map(str, a.shape)) or 'one value'}")
    if not np.isfinite(a).all() or (a < 0).any():
        raise InvalidInputError("censoring: the weights must be finite and not negative (0 for a subject censored before the time)")
    return a


def censoring_weights(censoring, time, c, data, times, test, weights, call):
    """How the inverse probability of censoring weights are made: a dict of W (None: the marginal Kaplan-Meier estimate, made in the core), info, notes and
    cens (what the standard errors need; None: weights taken as known)."""
    n, nt, notes, W, cens = len(time), len(times), [], None, {"type": 1}
    info = {"label": MARGINAL, "max_weight": np.nan, "check": None}
    if censoring is None or isinstance(censoring, str) and censoring == "km":
        if test and data is not None:
            info["check"] = found = censoring_check(data, time, c)
            notes += [found["message"]] if found.get("message") else []
    elif isinstance(censoring, str):
        if "~" not in censoring:
            raise InvalidInputError(ASK)
        X, strata, written = _model_of_censoring(censoring, time, c, data)
        kind = 2 if X is not None else 1 if strata is not None else 0
        out = np.empty(n * nt)
        rc = lib.sc_ipcw_weights(n, time, c, kind, 0 if X is None else X.shape[1], X, strata, nt, times, out, np.empty(n), weights)
        if rc == -5:
            raise ConvergenceError(f"censoring = {written}: the Cox model for the censoring time did not converge (too few censored subjects for the number of covariates, or "
                                   "separation); use fewer covariates or ~ strata()")
        if rc == -7:
            raise InvalidInputError(f"censoring = {written}: the estimated probability of remaining uncensored is zero for some subject, so its weight is infinite; the covariates "
                                    "predict censoring too well (a positivity problem)")
        check(rc, "inverse probability of censoring weights")
        if kind:
            W = out.reshape(nt, n).T
            info["label"] = (f"Kaplan-Meier estimate of the censoring distribution within strata ({written})" if kind == 1 else f"Cox model for the censoring time: {written}")
        cens = {"type": kind + 1, "X": X, "strata": strata}
    elif isinstance(censoring, (bool, np.bool_)) or np.ndim(censoring) == 0 and not callable(censoring) and not hasattr(censoring, "keys"):
        raise InvalidTypeError(ASK)
    elif not callable(censoring) and not len(censoring):
        raise InvalidInputError("censoring holds nothing; use \"km\", a one-sided formula, weights or a model")
    else:
        if callable(censoring):
            try:
                censoring = call(censoring, data=data, times=times, time=time, status=c)
            except Exception as e:
                raise InvalidInputError(f"censoring: the function failed: {e}") from e
        W, cens, info["label"] = _weights_given(censoring, n, times), None, "weights supplied by the user (censoring model of the user)"
        notes.append("the weights of the censoring model were supplied: they are used as given and assumed to be 1/G(T-) for subjects with an event by the time, 1/G(t) for those "
                     "at risk after it and 0 for those censored before it")
    if W is not None:
        info["max_weight"] = top = np.array([_core.reduce(_core.MAX, v) for v in W.T])
        if (top > 20).any():
            notes.append(f"some censoring weights are very large (largest {text(_ew.ew(_ew.ROUND_DIGITS, _core.reduce(_core.MAX, top), 1))} at time {text(times[int(np.argmax(top))])}): "
                         "the probability of remaining uncensored is small there, so the Brier score and AUC at that time rest on few subjects and are unstable")
    return {"W": W, "info": info, "notes": notes, "cens": cens}


def _columns_to_test(data, time, c):
    """The numeric, logical and factor columns that vary, are complete, are not the outcome or the status under another coding, and do not number the subjects."""
    env, out, rows = Env(data, train=False), [], [np.flatnonzero(c == s) for s in np.unique(c)]
    for name in env.names:
        try:
            v = env.get(name)
        except SurvXError:                                      # a column of a type that no model takes, such as dates
            continue
        if isinstance(v, Char) or getattr(v, "ndim", 1) != 1 or len(v) != len(time) or np.asarray(row_na(v)).any():
            continue
        code = v.codes if isinstance(v, Factor) else np.asarray(v, dtype=np.float64)
        size = len(np.unique(code))
        if size < 2 or not isinstance(v, Factor) and not np.isfinite(code).all():
            continue
        if not isinstance(v, Factor) and any(np.allclose(code, k, rtol=1.5e-8, atol=0) for k in (time, c)):
            continue
        count = size == len(code) and (isinstance(v, Factor) or (code % 1 == 0).all())
        pairs = sum(len(np.unique(code[i])) for i in rows)
        if not count and pairs != len(rows) and not (pairs == size and 5 * size <= len(code)):       # a few values, each with one status only: a finer coding of the status
            out.append(name)
    return out[:30]


def _model(names):
    return f"Event(.sx_ct, .sx_cs) ~ {' + '.join(f'`{k}`' for k in names)}"


def _independent(data, names):
    """The columns without those that are a linear combination of the others (collinearity check of the core)."""
    try:
        f = sx_frame(_model(names), data, collinear_ok=True)
    except SurvXError:
        return names
    n, p = f.X.shape
    out, count = np.zeros(p, dtype=np.int32), np.zeros(1, dtype=np.int32)
    if n != len(data[".sx_ct"]) or lib.sc_collinear_strata(n, p, np.ascontiguousarray(f.X, dtype=np.float64), None, 0, 1e-7, out, count):
        return names
    gone = {int(f.assign[k]) for k in out[:int(count[0])]}
    return [k for j, k in enumerate(names) if j not in gone]


def _p_text(p):
    v = _render.pval(p)[0]
    return "p < " + v[1:] if v.startswith("<") else "p = " + v


def censoring_check(data, time, c):
    """Does censoring depend on the columns of the data? The likelihood-ratio test of a Cox model for the censoring time."""
    nothing = {"tested": False}
    if np.count_nonzero(c == 0) < 20:
        return nothing
    names = _columns_to_test(data, time, c)
    if not names:
        return nothing
    own = _Outcome(data, time, (c == 0).astype(np.int32))

    def test_on(names):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                return cox(_model(names), own)
        except SurvXError:
            return None
    fit = test_on(names)
    if fit is None:                                             # a column that is a linear combination of the others (a risk and its complement) adds nothing to the test
        left = _independent(own, names)
        if left and len(left) < len(names):
            names, fit = left, test_on(left)
    if fit is None or not fit.converged:
        return nothing
    (_,), (p,) = _core.lr_test(fit.loglik, fit.loglik_null, len(fit.coefficients))
    out = {"tested": True, "p": float(p), "df": len(fit.coefficients), "message": None}
    if np.isfinite(p) and p < 0.01:
        e = estimates(fit)
        k = None if np.isnan(e["p"]).all() else int(np.nanargmin(e["p"]))
        strongest = "" if k is None else f"; strongest: {e['term'][k]}, {_p_text(e['p'][k])}"
        out["message"] = (f"censoring depends on the covariates (likelihood-ratio test of a Cox model for the censoring time on {len(names)} column{'s' if len(names) > 1 else ''} of data: "
                          f"{_p_text(p)}{strongest}). The Kaplan-Meier censoring weights assume that it does not, so the "
                          f"Brier score and AUC may be biased: give censoring = ~ {' + '.join(names[:5])}{' + ...' if len(names) > 5 else ''} (a Cox model for the censoring) or your own weights")
    return out
