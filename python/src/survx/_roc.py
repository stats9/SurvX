"""The numbers behind roc_curve(): calls of the core for every estimator, the tables of the curves, areas and cut-offs, and the bootstrap
(the helpers of r/R/zzf-roc.R and r/R/zzg-rocx.R). Everything is computed in core/include/survcore/roc*.hpp; only the layout is made here.

The estimate of a sample is an Estimate: one slot for every source and time, source by source. The analysis itself is built up in a plain
namespace `x` (curves, auc, compare, cutoffs, notes, ...) whose tables are dicts of columns; roc.py makes the result from it."""
from itertools import combinations
from types import SimpleNamespace

import numpy as np

from . import _core, _ew, _render
from ._errors import ConvergenceError, InvalidInputError, SurvXError, check
from ._evaluate import _censoring, _stacked, text
from ._lib import lib
from .methods import upper_quantile
from .results import Table

# the criteria of the points of a curve, in the order of the codes of the core
CRITERIA = ("youden", "topleft", "accuracy", "cost", "sens", "spec", "sens_spec", "max_min", "product", "odds_ratio", "kappa", "minimax", "ppv", "npv", "ppv_npv", "proc01", "min_p")
MODEL_CRITERIA = ("youden_normal", "youden_boxcox", "youden_kernel", "youden_bagged")            # from a model of the marker among cases and controls
CUMULATIVE = ("ipcw", "km", "nne", "recursive", "cox", "weighted")
INCIDENT = ("cox", "schoenfeld", "local")
LINKS, BASES, FOCUS = ("probit", "logit"), ("log", "linear"), ("specificity", "sensitivity")
SMOOTH_SIZE = 5200                                             # the largest number of points of a smoothed curve
PVALUE = 11                                                    # of _ew: the two-sided p-value of an estimate and its standard error


class Estimate:
    """The curves of one sample: arrays with one row per slot, of which the first m[slot] values are used."""
    prevalence = None                                          # the share of the cases of a binary outcome
    counts = (0.0, 0.0)                                        # its cases and controls

    ppv = npv = None                                           # the predictive values, where the estimator gives them

    def __init__(self, slots, size, predictive=False):
        self.m = np.zeros(slots, dtype=np.int32)
        self.thr, self.sens, self.spec = (np.empty((slots, size)) for _ in range(3))
        if predictive:
            self.ppv, self.npv = np.empty((slots, size)), np.empty((slots, size))
        self.auc = np.empty(slots)

    def flat(self, *names):
        return [getattr(self, k).reshape(-1) for k in names]


def _joined(values):
    return np.concatenate([np.ascontiguousarray(v) for v in values])


# ---------------------------------------------------------------------------------------------- the estimators
def cumulative(time, c, cause, values, times, estimator="ipcw", span=None, event_free=False, W=None, weights=None, cluster=None, cens=None, influence=False):
    """Cumulative cases and dynamic controls. values: for every source a matrix of subjects and times. Adds cov and, with influence, aif."""
    n, M, nt = len(time), len(values), len(times)
    r = Estimate(M * nt, n + 1, predictive=True)
    r.cov = np.empty(M * M * nt)
    r.aif = np.empty(n * M * nt) if influence else None
    check(lib.sc_roc_cd(n, time, c, cause, M, _stacked(values), nt, times, CUMULATIVE.index(estimator), span or 0.0, int(event_free), None if W is None else _stacked([W]), weights,
                        cluster, *_censoring(cens), r.m, *r.flat("thr", "sens", "spec", "ppv", "npv"), r.auc, r.cov, r.aif), "ROC curve")
    return r


def incident(entry, time, c, cause, values, weights, estimator, span, tau, times, all_times=True):
    """Incident cases and dynamic controls. all_times: also AUC(t) and the coefficient at every event time (etime, eauc, egamma) and the concordance index (conc)."""
    n, M, nt = len(time), len(values), len(times)
    r, ne, etime = Estimate(M * nt, n + 1), np.zeros(1, dtype=np.int32), np.empty(n)
    eauc, egamma, r.conc = (np.empty(M * n), np.empty(M * n), np.empty(M)) if all_times else (None, None, None)
    rc = lib.sc_roc_id(n, entry, time, c, cause, M, _joined(values), weights, INCIDENT.index(estimator), span or 0.0, tau, nt, times, r.m, *r.flat("thr", "sens", "spec"), r.auc,
                       np.empty(M * nt), ne, etime, eauc, egamma, r.conc)
    if rc == -4:
        raise ConvergenceError("the Cox model of the marker cannot be fitted (no variation of the marker at the event times, or no convergence)")
    if rc == -2 and estimator != "cox":
        raise InvalidInputError("span is too small for the number of event times of the cause")
    check(rc, "incident/dynamic ROC curve")
    if all_times:
        k = int(ne[0])
        r.etime, r.eauc, r.egamma = etime[:k], eauc.reshape(M, n)[:, :k], egamma.reshape(M, n)[:, :k]
    return r


def static(time, c, values, weights, how, times, all_times=True):
    """Incident cases and static controls. how: link, basis, degree, rho, trim, tau. Adds coef, base and, with all_times, etime and eauc."""
    n, M, nt = len(time), len(values), len(times)
    r, ne, etime, eauc = Estimate(M * nt, n + 1), np.zeros(1, dtype=np.int32), np.empty(n), np.empty(M * n) if all_times else None
    r.coef, r.base = np.empty(M * how["degree"]), np.empty(M * n)
    rc = lib.sc_roc_static(n, time, c, M, _joined(values), weights, LINKS.index(how["link"]), BASES.index(how["basis"]), how["degree"], how["rho"], how["trim"], how["tau"], nt, times,
                           r.m, *r.flat("thr", "sens", "spec"), r.auc, ne, etime, eauc, r.coef, r.base)
    if rc == -4:
        raise ConvergenceError(f'the regression model of definition = "static" cannot be estimated: too few distinct event times for degree = {how["degree"]}, or a marker that separates '
                               "the event times completely")
    check(rc, "incident/static ROC curve")
    if all_times:
        k = int(ne[0])
        r.etime, r.eauc = etime[:k], eauc.reshape(M, n)[:, :k]
    return r


def _total(v):
    return _core.reduce(_core.SUM, v) if len(v) else 0.0


def binary(y, X, weights=None, cluster=None):
    """The empirical curves of a binary outcome (columns of X: the markers), their areas and the covariances of these."""
    n, M = X.shape
    r = Estimate(M, n + 1)
    r.cov = np.empty(M * M)
    check(lib.sc_roc_binary(n, y, M, _joined(X.T), weights, cluster, r.m, *r.flat("thr", "sens", "spec"), r.auc, r.cov), "ROC curve")
    w = np.ones(n) if weights is None else weights
    cases, everyone = _total(w[y == 1]), _total(w)
    r.prevalence, r.counts = _ew.ew(_ew.DIV, cases, everyone), (cases, _ew.ew(_ew.SUB, everyone, cases))
    return r


SMOOTH_WHY = {-4: "the binormal maximum likelihood estimate does not exist or was not reached (complete separation of cases and controls, too few distinct values, or a curve that runs to "
                  'the corner of the plot); use smooth = "none" or "kernel"',
              -5: "a kernel estimate needs at least two different values among the cases and among the controls", -3: "the outcome needs at least one case and one control"}


def smoothed(y, X, labels, method, adjust, level):
    """The curves smoothed as binormal ones (Metz et al. 1998) or by kernels (Zou et al. 1997). Adds par: 8 parameters of every source."""
    n, M = X.shape
    r = Estimate(M, SMOOTH_SIZE, predictive=True)
    r.par = np.empty((M, 8))
    for s in range(M):
        rc = lib.sc_roc_smooth(n, y, np.ascontiguousarray(X[:, s]), ("binormal", "kernel").index(method) + 1, adjust, level, SMOOTH_SIZE, r.m[s:s + 1],
                               r.thr[s], r.sens[s], r.spec[s], r.ppv[s], r.npv[s], r.par[s])
        if rc:
            raise InvalidInputError(f'smooth = "{method}", {labels[s]}: {SMOOTH_WHY.get(rc, f"internal error code {rc}")}')
    r.auc = r.par[:, 0].copy()
    r.prevalence = _ew.ew(_ew.DIV, float(np.count_nonzero(y)), n)
    return r


# ---------------------------------------------------------------------------------------------- the tables
def objects(v):
    return np.array(list(v), dtype=object)


def rows(keys, each):
    """A dict of columns from a list of rows; texts stay texts."""
    return {k: objects(v) if any(isinstance(a, str) for a in v) else np.array(v, dtype=float) for k, v in zip(keys, zip(*each))}


def joined(parts):
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def curve_table(r, labels, times):
    nt, parts = len(times), []
    for slot, m in enumerate(r.m.tolist()):
        if m > 0:
            parts.append({"source": np.full(m, labels[slot // nt], dtype=object), "time": np.full(m, times[slot % nt]), "threshold": r.thr[slot, :m], "sensitivity": r.sens[slot, :m],
                          "specificity": r.spec[slot, :m], **{k: np.full(m, np.nan) if getattr(r, k) is None else getattr(r, k)[slot, :m] for k in ("ppv", "npv")}})
    if not parts:
        raise InvalidInputError("no curve can be computed: at every time there is no case or no control")
    return joined(parts)


def area_tables(auc, cov, labels, times, level):
    """The areas with standard errors and intervals, and the paired differences (None for one source). auc: by source and time; cov: by time."""
    M, nt, z = len(labels), len(times), upper_quantile(level)
    A, pairs = auc.reshape(M, nt), list(combinations(range(M), 2))
    ci, cmp = np.empty((nt, 3 * M)), np.empty((nt, 5 * max(len(pairs), 1)))
    for j in range(nt):
        check(lib.sc_roc_contrast(M, np.ascontiguousarray(A[:, j]), np.ascontiguousarray(cov[j * M * M:(j + 1) * M * M]), z, ci[j], cmp[j]), "AUC intervals")
    ci = ci.reshape(nt, M, 3).transpose(1, 0, 2).reshape(-1, 3)
    table = {"source": np.repeat(objects(labels), nt), "time": np.tile(times, M), "auc": A.reshape(-1).copy(), **dict(zip(("se", "lower", "upper"), ci.T.copy()))}
    if M < 2:
        return table, None
    each = [(times[j], labels[a], labels[b]) for j in range(nt) for a, b in pairs]
    return table, {**rows(("time", "source1", "source2"), each), **dict(zip(("diff", "se", "lower", "upper", "p"), cmp.reshape(-1, 5).T.copy()))}


def of_curve(x, source, time):
    """The rows of one curve in the table of the curves (time: missing for a binary outcome)."""
    here = x.curves["source"] == source
    return np.flatnonzero(here if np.isnan(time) else here & (x.curves["time"] == time))


# ---------------------------------------------------------------------------------------------- cut-offs
def prevalence_of(ppv, npv):
    """The proportion of cases among cases and controls: ppv when everyone is positive, npv when no one is. Missing for incident cases."""
    a, b = float(ppv[-1]), float(npv[0])
    return _ew.ew(_ew.DIV, a, _ew.ew(_ew.ADD, a, b))


def pick(sens, spec, criterion, prevalence, opt, counts=(0.0, 0.0)):
    """The position of the chosen point on one curve (-1: none) and the value of the criterion there."""
    index, value = np.zeros(1, dtype=np.int32), np.empty(1)
    par = np.array([0.0 if np.isnan(prevalence) else prevalence, opt.cost, 0.0 if opt.target is None else opt.target, *counts, opt.eps], dtype=np.float64)
    check(lib.sc_roc_cutoff(len(sens), sens, spec, CRITERIA.index(criterion), par, index, value), "cut-off")
    return int(index[0]), float(value[0])


CUT_COLS = ("source", "time", "criterion", "threshold", "sensitivity", "specificity", "ppv", "npv")


def cutoffs(x, opt, prevalence=None, counts=(0.0, 0.0)):
    """The chosen point of every curve. prevalence: that of a binary outcome, NaN for incident cases, or None (from the predictive values of the curve)."""
    wanted, each = [k for k in opt.cutoff if k in CRITERIA], []
    if not wanted:
        return None
    for source, time in zip(x.auc["source"], x.auc["time"]):
        i = of_curve(x, source, time)
        if not len(i):
            continue
        sens, spec, ppv, npv, thr = (x.curves[k][i] for k in ("sensitivity", "specificity", "ppv", "npv", "threshold"))
        p = prevalence_of(ppv, npv) if prevalence is None else prevalence
        for k in wanted:
            j, _ = pick(sens, spec, k, p, opt, counts)
            each.append((source, time, k, *((v[j] if j >= 0 else np.nan) for v in (thr, sens, spec, ppv, npv))))
    return rows(CUT_COLS, each)


def predictive(sens, spec, p):
    """The predictive values of a point from sensitivity, specificity and prevalence (Bayes)."""
    mul, rest, q = (lambda a, b: _ew.ew(_ew.MUL, a, b)), (lambda a: _ew.ew(_ew.COMPLEMENT, a)), _ew.ew(_ew.COMPLEMENT, p)
    tp, fp, tn, fn = mul(sens, p), mul(rest(spec), q), mul(spec, q), mul(rest(sens), p)
    return _ew.ew(_ew.DIV, tp, _ew.ew(_ew.ADD, tp, fp)), _ew.ew(_ew.DIV, tn, _ew.ew(_ew.ADD, tn, fn))


CUTPOINT_WHY = {-2: "the Box-Cox transformation needs a positive marker", -4: "the mean of the marker is not larger among the cases",
                -5: "a kernel estimate needs at least two different values among the cases and among the controls"}


def model_cutoffs(x, y, X, prevalence, opt):
    """The Youden thresholds from a model of the marker (Fluss et al. 2005; the bagged one is filled in by the bootstrap), and the p-value of the minimum p-value
    criterion corrected for the choice (Altman et al. 1994)."""
    models, each = [k for k in opt.cutoff if k in MODEL_CRITERIA], []
    for s, name in enumerate(x.labels):
        for k in models:
            out = np.full(8, np.nan)
            if k != "youden_bagged":
                rc = lib.sc_roc_cutpoint(len(y), y, np.ascontiguousarray(X[:, s]), MODEL_CRITERIA.index(k), out)
                if rc:
                    raise InvalidInputError(f'cutoff = "{k}", {name}: {CUTPOINT_WHY.get(rc, f"internal error code {rc}")}')
            sens, spec = float(out[2]), float(out[3])
            each.append((name, np.nan, k, out[0], sens, spec, *(predictive(sens, spec, prevalence) if np.isfinite(sens) else (np.nan, np.nan))))
    if each:
        new = rows(CUT_COLS, each)
        x.cutoffs = new if x.cutoffs is None else joined([x.cutoffs, new])
        if models != ["youden_bagged"]:
            x.notes.append("model-based cut-offs: sensitivity and specificity are those of the fitted distributions, not the proportions observed at the threshold (Fluss et al. 2005)")
    if "min_p" in opt.cutoff:
        k, counts = x.cutoffs, (float(np.count_nonzero(y == 1)), float(np.count_nonzero(y == 0)))
        k["p_adjusted"] = np.full(len(k["source"]), np.nan)
        for name in x.labels:
            i = of_curve(x, name, np.nan)
            j, value = pick(x.curves["sensitivity"][i], x.curves["specificity"][i], "min_p", prevalence, opt, counts)
            if j >= 0:
                p = np.empty(1)
                check(lib.sc_roc_pmin_adjust(value, opt.eps, p), "corrected p-value")
                k["p_adjusted"][(k["source"] == name) & (k["criterion"] == "min_p")] = p[0]
        x.notes.append('cutoff = "min_p": p_adjusted is the p-value of the largest chi-square corrected for the choice of the threshold (Altman et al. 1994), fractions of positives between '
                       f"{text(opt.eps)} and {text(_ew.ew(_ew.COMPLEMENT, opt.eps))}")


def bagged(x, y, X, weights, prevalence):
    """The sensitivity and specificity observed at the bagged threshold (Thiele and Hirschfeld 2021), which the bootstrap has set."""
    k = x.cutoffs
    at = [] if k is None else np.flatnonzero(k["criterion"] == "youden_bagged").tolist()
    if not at:
        return
    w = np.ones(len(y)) if weights is None else weights
    for i in at:
        if np.isfinite(k["threshold"][i]):
            above = X[:, x.labels.index(k["source"][i])] >= k["threshold"][i]
            sens, spec = (_ew.ew(_ew.DIV, _total(w[(y == v) & (above == bool(v))]), _total(w[y == v])) for v in (1, 0))
            for name, v in zip(("sensitivity", "specificity", "ppv", "npv"), (sens, spec, *predictive(sens, spec, prevalence))):
                k[name][i] = v
    x.notes.append(f'cutoff = "youden_bagged": the threshold is the mean of the Youden thresholds of the {x.B} bootstrap samples (Thiele & Hirschfeld 2021); its limits are percentiles of these')


# ---------------------------------------------------------------------------------------------- the partial area
def partial(sens, spec, p):
    """The partial area of one curve and its standardised value (McClish 1989); missing when a part of the curve is."""
    out = np.full(2, np.nan)
    if len(sens) and not np.isnan(sens).any() and not np.isnan(spec).any():
        check(lib.sc_roc_partial(len(sens), sens, spec, FOCUS.index(p["focus"]), p["lo"], p["hi"], out), "partial area")
    return out


def _cells(x, table, name="source"):
    """The slot of every row of a table."""
    nt = max(len(x.times), 1)
    j = np.searchsorted(x.times, table["time"]) if len(x.times) else 0
    return np.array([x.labels.index(k) for k in table[name]], dtype=int) * nt + j


def add_partial(x, opt):
    a, m = x.auc, x.compare
    each = np.array([partial(*(x.curves[k][i] for k in ("sensitivity", "specificity")), opt.partial) for i in (of_curve(x, s, t) for s, t in zip(a["source"], a["time"]))])
    a["pauc"], a["pauc_std"] = each[:, 0].copy(), each[:, 1].copy()
    if m is not None:
        m["pauc_diff"] = _ew.ew(_ew.SUB, a["pauc"][_cells(x, m, "source1")], a["pauc"][_cells(x, m, "source2")])
    x.partial = opt.partial
    if (a["pauc_std"] < 0.5).any():
        x.notes.append("a partial area is below that of the chance line: its standardised value is below 0.5, outside the bounds of McClish (1989)")
    if x.kind != "binary":
        x.notes.append("the partial area of a time-dependent curve is that of McClish (1989) applied to the curve at each time (an extension)")
    if opt.interval != "bootstrap" and not (opt.smooth == "kernel" and opt.interval == "if"):
        x.notes.append('no standard error or confidence interval is computed for the partial area; interval = "bootstrap" gives them')


# ---------------------------------------------------------------------------------------------- bands and resampling
def simultaneous(x, aif, n, cluster, opt):
    """The simultaneous bands of AUC(t) and of the paired differences over the times (Blanche et al. 2013, sec. 3.7)."""
    M, nt = len(x.labels), len(x.times)
    S = M + len(list(combinations(range(M), 2)))
    lower, upper = np.empty(S * nt), np.empty(S * nt)
    check(lib.sc_roc_simband(n, M, nt, aif, cluster, x.auc["auc"], x.level, opt.B, opt.seed, lower, upper, np.empty(S)), "simultaneous band")
    x.auc["band_lower"], x.auc["band_upper"] = lower[:M * nt].copy(), upper[:M * nt].copy()
    if x.compare is not None:                                  # the table goes time by time, the core pair by pair
        for name, v in (("band_lower", lower), ("band_upper", upper)):
            x.compare[name] = v[M * nt:].reshape(-1, nt).T.reshape(-1).copy()
    x.B = opt.B
    x.notes.append(f"simultaneous {_render.pct(x.level)} band of AUC(t) over the {nt} times from {opt.B} multiplier draws (Blanche et al. 2013)"
                   + ("; one multiplier per cluster (an extension)" if cluster is not None else ""))


def _summary(draws, level):
    """Standard deviation and percentile limits of every column of the replicates, over those with a value (Efron and Tibshirani 1993)."""
    B, size = draws.shape
    out = [np.empty(size) for _ in range(3)]
    if size:
        check(lib.sc_boot_summary(B, size, np.ascontiguousarray(draws).reshape(-1), 1, level, *out), "bootstrap summary")
    return out


def _p_values(diff, se):
    p, use = np.full(len(diff), np.nan), np.isfinite(se) & (se > 0)
    if use.any():
        p[use] = _ew.ew(PVALUE, diff[use], se[use])
    return p


def resample(x, refit, n, cluster, opt, prevalence=None):
    """The percentile bootstrap (subjects, or whole clusters, drawn with replacement) of the areas, their differences, the chosen cut-offs (Fluss et al. 2005) and
    the curve at fixed false positive rates (Saha and Heagerty 2010, sec. 5). refit(rows): the Estimate of a sample. prevalence: NaN for incident cases, None: that
    of the sample."""
    if opt.interval == "none":
        for table, names in ((x.auc, ("se", "lower", "upper")), (x.compare, ("se", "lower", "upper", "p"))):
            if table is not None:
                table.update({k: np.full(len(table["time"]), np.nan) for k in names})
    if not opt.resampled:
        return
    B, slots, own = opt.B, len(x.labels) * max(len(x.times), 1), opt.interval == "bootstrap"
    code = None if cluster is None else [np.flatnonzero(cluster == g) for g in dict.fromkeys(cluster.tolist())]
    draws = _core.resample(n if code is None else len(code), B, opt.seed)
    cuts = list(opt.cutoff)
    fpr = _ew.ew(_ew.DIV, np.arange(101.0), 100)
    grid = np.asarray(_ew.ew(_ew.COMPLEMENT, fpr))
    banded, parted = opt.band == "pointwise", opt.partial is not None and own
    auc, points = np.full((B, slots), np.nan), np.full((B, slots, len(cuts), 3), np.nan)
    band = np.full((B, slots, len(grid)), np.nan) if banded else None
    area = np.full((B, slots, 2), np.nan)
    for b in range(B):
        try:
            r = refit(draws[b] if code is None else np.concatenate([code[g] for g in draws[b]]))
        except SurvXError:                                     # no case, no control or no fit in this sample
            continue
        auc[b] = r.auc
        if not (cuts or banded or parted):
            continue
        for slot, m in enumerate(r.m.tolist()):
            sens, spec = r.sens[slot, :m], r.spec[slot, :m]
            if m < 1 or np.isnan(sens).any() or np.isnan(spec).any():
                continue
            if parted:
                area[b, slot] = partial(sens, spec, opt.partial)
            p = prevalence if prevalence is not None else r.prevalence if r.prevalence is not None else np.nan if r.ppv is None else prevalence_of(r.ppv[slot, :m], r.npv[slot, :m])
            for q, k in enumerate(cuts):
                if k in MODEL_CRITERIA and k != "youden_bagged" or k in ("accuracy", "cost") and np.isnan(p):
                    continue
                j, _ = pick(sens, spec, "youden" if k == "youden_bagged" else k, p, opt, r.counts)
                if j >= 0:
                    points[b, slot, q] = r.thr[slot, j], sens[j], spec[j]
            if banded:
                check(lib.sc_roc_at_spec(m, sens, spec, len(grid), grid, band[b, slot]), "ROC band")
    failed, short = int(np.count_nonzero(~np.isfinite(auc).all(axis=1))), False
    a, m, k = x.auc, x.compare, x.cutoffs
    if own:
        ok = np.isfinite(a["auc"])
        for name, v in zip(("se", "lower", "upper"), _summary(auc, x.level)):
            a[name] = np.where(ok, v, np.nan)
        short = bool((ok & ~np.isfinite(a["se"])).any())
        if m is not None:
            i, j = _cells(x, m, "source1"), _cells(x, m, "source2")
            for name, v in zip(("se", "lower", "upper"), _summary(_ew.ew(_ew.SUB, auc[:, i], auc[:, j]), x.level)):
                m[name] = np.where(np.isfinite(m["diff"]), v, np.nan)
            m["p"] = _p_values(m["diff"], m["se"])
        if parted:
            a["pauc_se"], a["pauc_lower"], a["pauc_upper"] = _summary(area[..., 0], x.level)
            _, a["pauc_std_lower"], a["pauc_std_upper"] = _summary(area[..., 1], x.level)
            if m is not None:
                m["pauc_se"], m["pauc_lower"], m["pauc_upper"] = _summary(_ew.ew(_ew.SUB, area[:, i, 0], area[:, j, 0]), x.level)
                m["pauc_p"] = _p_values(m["pauc_diff"], m["pauc_se"])
    if k is not None and cuts:
        at = _cells(x, k), np.array([cuts.index(c) if c in cuts else -1 for c in k["criterion"]])       # -1: a given threshold, not a chosen one
        if own:
            for s, name in enumerate(("threshold", "sensitivity", "specificity")):
                _, lower, upper = _summary(points[:, at[0], at[1], s], x.level)
                ok = (np.isfinite(k[name]) | (k["criterion"] == "youden_bagged")) & (at[1] >= 0)
                k[name + "_lower"], k[name + "_upper"] = np.where(ok, lower, np.nan), np.where(ok, upper, np.nan)
        for i in np.flatnonzero(k["criterion"] == "youden_bagged"):
            v = points[:, at[0][i], at[1][i], 0]
            v = np.ascontiguousarray(v[np.isfinite(v)])
            k["threshold"][i] = _core.reduce(_core.MEAN, v) if len(v) else np.nan
    if banded:
        _, lower, upper = _summary(band.reshape(B, -1), x.level)
        have, ng = [len(of_curve(x, s, t)) > 0 for s, t in zip(a["source"], a["time"])], len(grid)
        keep = np.repeat(have, ng)
        x.band = {"source": np.repeat(a["source"], ng)[keep], "time": np.repeat(a["time"], ng)[keep], "fpr": np.tile(fpr, slots)[keep], "lower": lower[keep], "upper": upper[keep]}
    x.B = B
    what = [*(["standard errors and percentile intervals"] if own else []), *(["pointwise band of the curve"] if banded else [])]
    x.notes.append(f"{' and '.join(what)} from {B} bootstrap samples of the {'subjects' if cluster is None else 'clusters'}")
    if failed:
        x.notes.append(f"{failed} of {B} bootstrap samples gave no estimate at some time (no case, no control or no fit) and were left out there")
    if short:
        x.notes.append("too few bootstrap samples gave an estimate at some time: its interval is missing")


# ---------------------------------------------------------------------------------------------- kernel curves
def kernel_points(y, v, adjust, level, thresholds):
    """Sensitivity, specificity, the predictive values and the four limits (columns) of the kernel curve at thresholds (rows)."""
    out, thresholds = np.empty(8 * len(thresholds)), np.ascontiguousarray(thresholds, dtype=np.float64)
    check(lib.sc_roc_kernel_points(len(y), y, np.ascontiguousarray(v), adjust, level, len(thresholds), thresholds, out), "ROC curve")
    return out.reshape(-1, 8)


def kernel_intervals(x, y, X, opt):
    """The intervals of Zou et al. (1997): confidence rectangles at the thresholds and, with the analytic intervals, the band (eq. 4-6) and the partial area (eq. 8)."""
    k, own, cols = x.cutoffs, opt.interval == "if", ("sensitivity_lower", "sensitivity_upper", "specificity_lower", "specificity_upper")
    take = np.zeros(0, dtype=bool) if k is None else np.ones(len(k["source"]), dtype=bool) if own else k["criterion"] == "threshold"
    if take.any():
        for c in cols:
            k.setdefault(c, np.full(len(take), np.nan))
        for s, name in enumerate(x.labels):
            i = np.flatnonzero(take & (k["source"] == name) & ~np.isnan(k["threshold"]))
            if len(i):
                for c, v in zip(cols, kernel_points(y, X[:, s], opt.adjust, x.level, k["threshold"][i])[:, 4:].T):
                    k[c][i] = v
        x.notes.append(f"confidence rectangles of (1 - specificity, sensitivity) at a threshold (Zou et al. 1997): each side is a {_render.pct(x.level)} interval, so the rectangle has a lower "
                       "coverage (about its square); a threshold chosen from the data is taken as fixed")
    if opt.band == "analytic":
        fpr, parts = np.asarray(_ew.ew(_ew.DIV, np.arange(101.0), 100)), []
        for s, name in enumerate(x.labels):
            lower, upper = np.empty(101), np.empty(101)
            check(lib.sc_roc_kernel_band(len(y), y, np.ascontiguousarray(X[:, s]), opt.adjust, x.level, 101, fpr, np.empty(101), lower, upper), "ROC band")
            parts.append({"source": np.full(101, name, dtype=object), "time": np.full(101, np.nan), "fpr": fpr, "lower": lower, "upper": upper})
        x.band = joined(parts)
        x.notes.append(f"pointwise {_render.pct(x.level)} band: the vertical intervals of Zou et al. (1997), none where the smoothed sensitivity is 0 or 1; they are unreliable near the corners")
    if own and x.partial is not None:
        a, p = x.auc, x.partial
        q = np.full((len(x.labels), 5), np.nan)
        for s, area in enumerate(a["pauc"].tolist()):
            if not np.isnan(area):
                check(lib.sc_roc_kernel_partial(len(y), y, np.ascontiguousarray(X[:, s]), opt.adjust, x.level, FOCUS.index(p["focus"]), p["lo"], p["hi"], area, q[s]), "partial area")
        a.update(zip(("pauc_se", "pauc_lower", "pauc_upper", "pauc_std_lower", "pauc_std_upper"), q.T.copy()))
        x.notes.append("standard error and interval of the partial area: the variance of Zou et al. (1997) on the scale -log(width - area)")


# ---------------------------------------------------------------------------------------------- permutation test
def venkatraman(y1, x1, y2, x2, paired, B, seed):
    """The statistic and p-value of the test of equal curves: paired (Venkatraman and Begg 1996) or of two samples (Venkatraman 2000)."""
    stat, p = np.empty(1), np.empty(1)
    check(lib.sc_roc_venkatraman(len(y1), y1, np.ascontiguousarray(x1), len(y2), y2, np.ascontiguousarray(x2), int(paired), 0, B, seed, stat, p, None), "Venkatraman test")
    return float(stat[0]), float(p[0])


def venkatraman_pairs(x, y, X, B, seed):
    if x.compare is None:
        raise InvalidInputError('test = "venkatraman" compares predictors: give at least two')
    at = [[X[:, x.labels.index(k)] for k in x.compare[c]] for c in ("source1", "source2")]
    x.compare["venkatraman"], x.compare["venkatraman_p"] = np.array([venkatraman(y, a, y, b, True, B, seed) for a, b in zip(*at)]).T.copy()
    x.notes.append(f"Venkatraman test of equal curves: {B} permutations within subjects (Venkatraman & Begg 1996)")


def tables(x):
    """The dicts of columns of the analysis as Tables."""
    for k in ("curves", "auc", "compare", "cutoffs", "auct", "concordance", "coefficients", "baseline", "band", "empirical"):
        v = getattr(x, k)
        setattr(x, k, None if v is None else Table(v))
    return x


def analysis(**values):
    empty = dict.fromkeys(("compare", "cutoffs", "auct", "concordance", "coefficients", "baseline", "band", "validation", "partial", "smooth", "empirical", "span", "censoring", "data"))
    return SimpleNamespace(**{**empty, "B": 0, "controls": "all", **values})
