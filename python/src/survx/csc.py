"""csc(): cause-specific hazard models, a port of csc() of r/R/finegray.R (Cox baselines) and .pcsc() of r/R/parametric.R (parametric baselines),
with their methods (r/R/zz-output.R, r/R/diagnostics.R) and the curves of the cumulative incidence of r/R/cif.R."""
import copy
import warnings
from types import SimpleNamespace

import numpy as np

from . import _core, _ew, _render
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check, warn
from ._formula import some_rows, sx_cause_offsets, sx_frame, sx_new_cause_offset, sx_new_offset, sx_new_strata, sx_new_x
from ._lib import lib
from ._models import (OFFSET_ONLY, SurvXFit, codes_of, complete_rows, concordance_line, design_keys, design_lines, effect_lines, newdata_labels, profile, reading_lines, status_lines,
                      test_text, time_columns, wald_limits)
from ._plot._curves import cause_texts, chosen_causes, draw_cif, grid_step, group_names, mark_values, marked_rows, percent_text, numbers_at_risk
from ._plot._figure import figure
from ._rng import resolve_seed
from ._settings import Record
from ._sim_method import simulator
from .cox import RESIDUALS, Rows, _labels, light_frame
from .methods import est_frame, estimates, upper_quantile
from .nonparametric import _aj_curve, _call_text
from .parametric import RESIDUALS as PAR_RESIDUALS
from .parametric import (Baseline, Design, Modifiers, ParFit, _tried, baseline_knots, distribution, distribution_keys, effect_scale, extra_lines, fit_lines,
                         n_strata_columns, natural_baseline, par_estimates, par_object, stratum_columns)
from .results import NamedMatrix, NamedVector, RList, Table

BLOCK = 2_000_000                            # rows x event times taken at once by a prediction with strata or delayed entry
CURVES = ("profile", "marginal", "unadjusted")
COHERENT = "Check: the cumulative incidences of all causes and the event-free probability add up to one (coherent by construction)."


# ---------------------------------------------------------------------------------------------- covariate rows
class CauseRows:
    """Covariate rows of a prediction: X, the stratum codes, the offset of all causes and the list of the offsets of single causes (None where absent)."""

    def __init__(self, X, strata=None, offset=None, by_cause=None):
        self.X, self.strata, self.offset, self.by_cause = np.ascontiguousarray(X), strata, offset, by_cause

    def total(self, k):
        """The offset of cause k: shared plus that of the cause."""
        own = None if self.by_cause is None else self.by_cause[k - 1]
        return own if self.offset is None else self.offset if own is None else _ew.ew(_ew.ADD, self.offset, own)

    def stacked(self, K, own=False):
        """K x n offsets, cause by cause: the totals, or (own) those of the single causes; None without any."""
        parts = [None if self.by_cause is None else self.by_cause[k] for k in range(K)] if own else [self.total(k + 1) for k in range(K)]
        return None if all(v is None for v in parts) else np.concatenate([np.zeros(len(self.X)) if v is None else v for v in parts])

    def columns(self, K):
        """The totals as an n x K matrix; None without any."""
        v = self.stacked(K)
        return None if v is None else np.ascontiguousarray(v.reshape(K, -1).T)

    def take(self, i):
        of = lambda v: None if v is None else v[i]
        return CauseRows(self.X[i], of(self.strata), of(self.offset), None if self.by_cause is None else [of(v) for v in self.by_cause])


def bootstrap_curves(curve_of, n, cluster, B, seed, level, size):
    """Nonparametric bootstrap of a curve (Efron and Tibshirani 1993): the subjects, or whole clusters, are drawn with replacement; curve_of(rows) gives the
    `size` values of one sample. The number of samples that could be fitted, their standard deviation and percentile limits."""
    fitted, se, lower, upper = 0, *(np.empty(size) for _ in range(3))
    if B < 2:
        return fitted, se, lower, upper
    code, m = (np.arange(n), n) if cluster is None else codes_of(cluster)
    members = np.argsort(code, kind="stable")                       # the rows cluster by cluster
    groups = None if cluster is None else np.split(members, np.flatnonzero(code[members][1:] != code[members][:-1]) + 1)
    draws = np.full((B, size), np.nan)
    for b, drawn in enumerate(_core.resample(m, B, seed)):
        try:
            draws[b] = curve_of(drawn if groups is None else np.concatenate([groups[g] for g in drawn])).reshape(-1)
            fitted += 1
        except SurvXError:                                          # a sample without events of a cause, or without a stratum of the rows
            pass
    check(lib.sc_boot_summary(B, size, draws.reshape(-1), 1, level, se, lower, upper), "bootstrap")
    return fitted, se, lower, upper


def _capped(capped):
    if capped.any():
        warn(f"cumulative incidence: for {np.count_nonzero(capped)} row(s) the estimated incidences of the causes together passed 1 and were limited to 1 (large "
             "hazard increments where very few subjects are at risk, for example at the first event times with delayed entry); the estimates of these rows are "
             "not reliable")


# ---------------------------------------------------------------------------------------------- Cox baselines
class CoxCauses:
    """The data of a cause-specific Cox model: its fits, and the cumulative incidence they give (Benichou and Gail 1990)."""

    def __init__(self, time, status, rows, K, ties, product_limit, entry):
        self.time, self.status, self.rows, self.K, self.ties, self.product_limit, self.entry = time, status, rows, K, ties, product_limit, entry

    def of_cause(self, k):
        return Rows(self.time, (self.status == k).astype(np.int32), self.rows.X, self.entry, self.rows.strata, None, self.rows.total(k), self.ties)

    def take(self, i):
        return CoxCauses(self.time[i], self.status[i], self.rows.take(i), self.K, self.ties, self.product_limit, None if self.entry is None else self.entry[i])

    def refit(self):
        """The coefficients of every cause fitted again (bootstrap); stops where a cause has no events."""
        return [self.of_cause(k).fit(50, 1e-9)[0] for k in range(1, self.K + 1)]

    def incidence(self, betas, new, times, cause, tell=True, after=None):
        """The cumulative incidence of a cause, one row per row of new and one column per time. after: only the hazards after this time count, for subjects who
        are event-free then (landmark prediction)."""
        if self.rows.strata is None and self.entry is None and after is None:
            n, p, m = len(self.time), len(betas[0]), len(new.X)
            t, F, size, capped = np.empty(n), np.empty(m * len(times) * self.K), np.zeros(1, dtype=np.int32), np.zeros(m, dtype=np.int32)
            check(lib.sc_csc_cif(n, p, self.time, self.status, self.rows.X, self.rows.offset, self.rows.stacked(self.K, True), self.K, np.concatenate(betas),
                                 int(self.ties == "efron"), m, new.X, new.offset, new.stacked(self.K, True), int(self.product_limit), len(times), times, t, F, size,
                                 capped), "csc prediction")
            if tell:
                _capped(capped)
            return F.reshape(m, len(times), self.K)[:, :, cause - 1]
        own, Xnew = _core.centred(self.rows.X, betas, new.X)
        bases = []
        for k, b in enumerate(betas, 1):
            data = self.of_cause(k)
            data.X = own
            bases.append(data.baseline(b))
        at, m = np.unique(np.concatenate([b[0] for b in bases])), len(new.X)
        out, cut = np.zeros((m, len(times))), np.zeros(m, dtype=np.int32)
        code = np.zeros(m, dtype=np.int32) if new.strata is None else np.ascontiguousarray(new.strata, dtype=np.int32)
        eta = np.ascontiguousarray([_core.linpred(Xnew, b, new.total(k)) for k, b in enumerate(betas, 1)], dtype=np.float64).reshape(self.K, m)
        check(lib.sc_limit_predictors(self.K, m, eta), "linear predictors")
        size = max(1, BLOCK // max(1, len(at)))
        for first in range(0, m if len(at) else 0, size):
            i = slice(first, min(m, first + size))
            r = i.stop - first
            dH = np.empty((self.K, r * len(at)))                         # increments of the hazards on the common times, 0 where a stratum has none
            for k, (t, H, s) in enumerate(bases):
                check(lib.sc_hazard_increments(len(t), t, H, s, r, code[i].copy(), len(at), at, eta[k][i].copy(), 0, dH[k]), "hazard increments")
            if after is not None:
                dH.reshape(self.K, r, len(at))[:, :, at <= after] = 0.0
            F, capped = np.empty(r * len(times)), np.zeros(r, dtype=np.int32)
            check(lib.sc_cum_predict(2, r, len(at), at, self.K, dH.reshape(-1), cause - 1, int(self.product_limit), len(times), times, F, capped),
                  "cumulative incidence")
            out[i], cut[i] = F.reshape(r, -1), capped
        if tell:
            _capped(cut)
        return out


# ---------------------------------------------------------------------------------------------- parametric baselines
class ParCauses:
    """The parametric models of all causes: one tuple (Baseline, coefficients, covariance matrix) each."""

    def __init__(self, models, end):
        self.models, self.end = models, end

    def incidence(self, X, S, offset, times, cause, se=False, level=0.95, average=False, threads=2):
        """The cumulative incidence of a cause (0: the probability of no event), with (se) standard errors by the delta method and limits; arrays with
        one row per row of X, or one row (average). S: stratum indicators, which act on every shape parameter; offset: K x n values, or None."""
        base, theta, V = zip(*self.models)
        order = np.argsort(times, kind="stable")
        at, X = times[order], np.ascontiguousarray(X if S is None else np.concatenate([X, S], axis=1))
        (n, p), nv, nt = X.shape, 0 if S is None else S.shape[1], len(at)
        nr = 1 if average else n
        ints = lambda v: np.array(v, dtype=np.int32)
        use = None if not nv else ints([1] * (nv * sum(len(b.shape) for b in base)))
        V = np.concatenate([v.reshape(-1) for v in V]) if se and all(np.isfinite(v).all() for v in V) else None
        F, s = np.empty(nr * nt), np.full(nr * nt, np.nan)
        check(lib.sc_parcsc_predict2(len(base), ints([b.code for b in base]), ints([b.aft for b in base]), ints([len(b.knots) for b in base]),
                                     np.concatenate([*(b.knots for b in base), np.zeros(1)]), p, nv, use, np.concatenate(theta), V, cause, n, X, offset,
                                     None if S is None else np.ascontiguousarray(S), nt, at, max(self.end, at[-1]), int(average), F, None if V is None else s,
                                     threads), "predict")
        back = np.argsort(order, kind="stable")
        F, s = F.reshape(nr, nt)[:, back], s.reshape(nr, nt)[:, back]
        return (F, s, *(v.reshape(nr, nt) for v in _core.cif_interval(F.reshape(-1), s.reshape(-1), upper_quantile(level)))) if se else F


# ---------------------------------------------------------------------------------------------- the classes
class CurvesByCause:
    """The curves of a model for every cause, from its covariate rows and the curves of one cause (_curves_of)."""

    @property
    def _mean_offset(self):
        return "" if self.offset is None and self.cause_offset is None else ", offset at its mean"

    def _rows_of(self, newdata=None):
        """Covariate rows of new data, or those of the fit. Every variable of strata() and of the offsets must be there."""
        f = self._frame
        X, strata, offset = sx_new_x(f, newdata)[0], sx_new_strata(f, newdata), sx_new_offset(f, newdata)
        own = self.cause_offset if newdata is None or self.cause_offset is None else [
            sx_new_cause_offset(fm, k, newdata) for k, fm in enumerate(self.cause_offset_formulas, 1)]
        return CauseRows(X, strata, offset, own)

    def _typical(self):
        """Typical covariate values, one row per stratum, with the offsets at their mean, and the names of the rows."""
        mean = lambda v: None if v is None else np.repeat(_core.col_means(v.reshape(-1, 1)), n)
        n = 1 if self.strata is None else len(self.strata_levels)
        X = np.repeat(profile(self) if self.X.shape[1] else np.empty((1, 0)), n, axis=0)
        rows = CauseRows(X, None if self.strata is None else np.arange(n, dtype=np.int32), mean(self.offset),
                         None if self.cause_offset is None else [mean(v) for v in self.cause_offset])
        if self._steps:
            return rows, ["typical covariate values" + ("" if self.strata is None else f", {s}") for s in self.strata_levels or [""]]
        return rows, [f"typical covariate values{f', stratum {s}' if n > 1 else ''}{self._mean_offset}" for s in self.strata_levels or [""]]

    def _with_strata(self, rows, labels):
        """Rows without a stratum, once for every stratum."""
        if self.strata is None or rows.strata is not None:
            return rows, labels
        L = self.strata_levels
        i = np.repeat(np.arange(len(rows.X)), len(L))
        out = rows.take(i)
        out.strata = np.tile(np.arange(len(L), dtype=np.int32), len(rows.X))
        return out, [f"{k}, {s}" for k in labels for s in L]

    def _curves(self, causes, type, newdata, times, conf_int, level, B=0, seed=0, interval="cloglog", name=None):
        """The curves of cif_data(): one row per cause, profile and time. type "newdata" is chosen by new data; name: that of the model, for warnings."""
        if newdata is not None:
            rows = self._rows_of(some_rows(newdata))
            complete_rows(len(rows.X), rows.X, rows.offset, *(rows.by_cause or ()))
            labels = newdata_labels(self, newdata, len(rows.X))
        elif type == "profile":
            rows, labels = self._typical()
        else:
            rows, labels = None, ["average over the sample" if type == "marginal" else "without covariates"]
            if type == "unadjusted":
                rows = CauseRows(np.zeros((1, self.X.shape[1])))
        parts = []
        for k in causes:
            own = self._curves_of(k, rows, labels, type == "unadjusted" and newdata is None, times, conf_int, level, B, seed, interval, name)
            if own is None:                                  # a cause for which the model could not be fitted; the user was told
                continue
            names, F, se, lower, upper, method = own
            nr, nt = F.shape
            parts.append({"cause": np.full(nr * nt, k), "profile": np.repeat(np.array(names, dtype=object), nt), "time": np.tile(times, nr), "cif": F.reshape(-1),
                          "se": se.reshape(-1), "lower": lower.reshape(-1), "upper": upper.reshape(-1), "step": np.full(nr * nt, self._steps),
                          "method": np.full(nr * nt, method, dtype=object)})
        return Table({k: np.concatenate([p[k] for p in parts]) for k in parts[0]}) if parts else None


class IncidenceFit(CurvesByCause, SurvXFit):
    """A model of the cumulative incidence of every cause: its covariate rows, curves and figure."""

    def _one(self, cause):
        cause = int(cause)
        if not 1 <= cause <= self.K:
            raise InvalidInputError(f"cause {cause} does not occur in the data")
        return cause

    def _default_times(self):
        end = _core.reduce(_core.MAX, self.time)
        return grid_step(self.time, self.status, end) if self._steps else _core.seq(0, end, 201)

    def _figure(self, d, newdata, cause, type, layout, times, conf_int, level, B, seed, interval, risk_table, reference, mark_times, percent, grid, labels, cause_names,
                model, limits):
        causes, texts = chosen_causes(cause, self.K), cause_texts(cause_names, self.K)
        end = _core.reduce(_core.MAX, self.time)
        at = self._default_times() if times is None else np.unique(np.asarray(times, dtype=np.float64))
        conf_int = bool(conf_int) and layout != "stacked"
        t = self._curves(causes, type, newdata, at, conf_int, level, B, seed, interval)
        if t is None:
            raise InvalidInputError("no curve could be computed")
        causes = [k for k in causes if (t["cause"] == k).any()]
        of_fit = list(dict.fromkeys(t["profile"]))
        names = group_names(labels, of_fit)
        shown = dict(zip(of_fit, names))
        table = {k: t[k] for k in ("cause", "time", "cif", "lower", "upper", "step")} | {"curve": np.array([shown[k] for k in t["profile"]], dtype=object)}
        marks = mark_values(mark_times)
        marked = None
        if marks is not None:
            with warnings.catch_warnings():                 # the messages about these curves were given above
                warnings.simplefilter("ignore")
                m = self._curves(causes, type, newdata, marks, False, level, 0, 0, interval)
            marked = {k: m[k] for k in ("cause", "time", "cif")} | {"curve": np.array([shown[k] for k in m["profile"]], dtype=object)}
        if reference:                                       # the Aalen-Johansen estimate of all subjects, which takes no account of covariates
            name, zq = "Aalen-Johansen, all subjects", upper_quantile(level)
            cv, tg = _aj_curve(self.entry, self.time, self.status, self.K, "greenwood", zq), grid_step(self.time, self.status, end)
            for k in causes:
                F, se = (_core.step_at(cv["time"], cv[f"{v}.{k}"], tg, 0) for v in ("cif", "se"))
                lower, upper = _core.cif_interval(F, se, zq) if conf_int else (np.full(len(tg), np.nan),) * 2
                own = {"cause": np.full(len(tg), k), "time": tg, "cif": F, "lower": lower, "upper": upper, "step": np.ones(len(tg), dtype=bool),
                       "curve": np.full(len(tg), name, dtype=object)}
                table = {v: np.concatenate([table[v], own[v]]) for v in table}
            names = [*names, name]
            if marks is not None:
                own = marked_rows([name], causes, marks, lambda i, k: _core.step_at(cv["time"], cv[f"cif.{k}"], marks, 0))
                marked = {v: np.concatenate([marked[v], own[v]]) for v in marked}
        table = Table({k: table[k] for k in ("curve", "cause", "time", "cif", "lower", "upper", "step")})
        what = "given covariate values" if newdata is not None else {"profile": f"typical covariate values{self._mean_offset}", "marginal": "average over the sample",
                                                                    "unadjusted": "without covariates"}[type]
        d.texts(xlab="Time", ylab="Probability" if layout == "stacked" else "Cumulative incidence",
                subtitle=f"{model}: {what}" + (f", {percent_text(level)} {limits}" if conf_int else ""))
        risk = None
        if risk_table:
            risk = [("all subjects", numbers_at_risk(self.time, self.entry))]
        draw_cif(d, table, names, causes, [texts[k] for k in causes], layout, conf_int, False, marks, percent, grid, risk, end, len(causes) == self.K, marked)
        return table

    def _cause_offset_text(self):
        """The line of the offsets in the printed report."""
        if self.offset is None and self.cause_offset is None:
            return []
        own = [f"cause {k}: {fm[1:]}" for k, fm in enumerate(self.cause_offset_formulas or (), 1) if fm is not None]
        return ["  Offset: " + "; ".join([*([] if self.offset is None else [f"{' + '.join(self.offset_terms)} (all causes)"]), *own])]


class _CauseFit(IncidenceFit):
    """What the cause-specific models have in common, whatever their baseline."""

    @staticmethod
    def _every(cause, what):
        if cause is not None:
            raise InvalidInputError(f"{what} gives every cause; take the cause from the result instead of cause =")

    @property
    def loglik(self):
        """The log-likelihood of all causes together, the sum of those of the causes (Prentice et al. 1978)."""
        return _core.reduce(_core.SUM, np.array([m.loglik for m in self.models.values()]))

    def _df(self):
        return sum(len(m.coefficients) for m in self.models.values())

    def _anova_ok(self):
        if self.robust:
            warn("anova: the likelihood-ratio test ignores the clustering of the robust variance")

    def coef(self, cause=None):
        """The coefficients of every cause, by the names cause1, cause2, ..."""
        self._every(cause, "coef()")
        return RList({k: m.coefficients for k, m in self.models.items()})

    def _covariances(self):
        raise NotImplementedError

    def vcov(self, cause=None):
        """The covariance matrix of the coefficients of every cause."""
        self._every(cause, "vcov()")
        return RList(self._covariances())

    @public()
    def confint(self, parm=None, level=0.95, cause=None):
        """Wald confidence limits of the coefficients of every cause.

        parm: names or positions (from 0) of coefficients; None: all. level: confidence level.
        """
        self._every(cause, "confint()")
        V = self._covariances()
        return RList({k: wald_limits(m.coefficients, V[k], parm, level) for k, m in self.models.items()})


class CSCFit(_CauseFit):
    """The result of :func:`csc` with Cox baselines. Attributes: ``models`` (for every cause "cause1", "cause2", ... its ``coefficients``, ``vcov``,
    ``vcov_model``, ``loglik``, ``loglik_null``, ``nevent``, ``iterations``, ``converged`` and ``flags``), ``K`` (number of causes), ``ties``,
    ``product_limit``, ``n``, ``robust``, ``strata_levels``, ``cluster``, ``cause_offset`` and the data (``time``, ``status``, ``X``, ``entry``,
    ``offset``)."""
    _r_class, _steps = "CSCFit", True
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "models", "K", "ties", "product_limit", "n", "time", "status", "X", "entry", "strata",
              "strata_levels", "strata_vars", "cluster", "robust", "offset", "offset_terms", "cause_offset", "cause_offset_formulas")
    simulate = simulator(step=True, competing=True)

    def _method_keys(self):
        return ["prentice1978", "cox1972", *(["efron1977"] if self.ties == "efron" else []), "breslow1974", "benichou1990", *design_keys(self)]

    def _loglik_nobs(self):
        return sum(m.nevent for m in self.models.values())

    def _covariances(self):
        return {k: m["vcov"] for k, m in self.models.items()}

    def _estimates(self, level):
        parts = [est_frame(k, m.coefficients.names, "beta", "log cause-specific hazard ratio", m.coefficients.values, _core.se_of(m["vcov"].values), level, True)
                 for k, m in enumerate(self.models.values(), 1)]
        return Table({c: np.concatenate([p[c] for p in parts]) for c in parts[0].names})

    def _data_of(self):
        return CoxCauses(self.time, self.status, CauseRows(self.X, self.strata, self.offset, self.cause_offset), self.K, self.ties, self.product_limit, self.entry)

    def _betas(self):
        return [m.coefficients.values for m in self.models.values()]

    def _cause_baseline(self, k):
        """The cumulative baseline hazard of a cause at covariate values 0: times, values, stratum codes."""
        return self._data_of().of_cause(k).baseline(self._betas()[k - 1])

    def _report(self, level, detail):
        e = estimates(self, level=level)
        out = [f"Cause-specific Cox regression ({self.ties} method for ties)",
               f"  {'Subjects' if self.entry is None else 'Rows'}: {self.n}   censored: {np.count_nonzero(self.status == 0)}", *design_lines(self),
               *self._cause_offset_text()]
        for k, m in enumerate(self.models.values(), 1):
            ek, df = Table({c: e[c][e["cause"] == k] for c in e.names}), len(m.coefficients)
            (stat,), (p,) = _core.lr_test(m.loglik, m.loglik_null, df)
            out += ["", f"Cause {k} ({m.nevent} events)" + (": cause-specific hazard ratio (csHR)" if df else ""), *(effect_lines(ek, "csHR", level, self.xlevels) if df else [OFFSET_ONLY]),
                    *reading_lines(ek, self.xlevels, "PH", f"cause {k} among subjects still event-free", level, "csHR"),
                    f"Fit: log partial likelihood {m.loglik:.2f} | AIC {_core.info_criteria(m.loglik, df, m.nevent)[0]:.2f}" + (
                        f" | LR test {stat:.2f} on {df} df, p {test_text(p)}" if df else "")]
            if df and self.entry is None and self.strata is None:
                out += concordance_line(_core.linpred(self.X, m.coefficients.values), self.time, (self.status == k).astype(np.int32), ", other causes as censored")
            out += status_lines(m.converged, m.flags)
        if detail and len(e["cause"]):
            out += ["", "csHR: effect on the rate of one cause among subjects who are still event-free.",
                    "A covariate can raise the rate of a cause and still lower its cumulative incidence,",
                    "because the incidence also depends on the other causes; use predict() for absolute risks.",
                    "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
                    "Check proportional hazards with ph_test(fit)."]
        return [*out, "", COHERENT, "", *_render.method_lines(self._method_keys())]

    @public()
    def predict(self, newdata=None, times=None, cause=1):
        """The cumulative incidence of a cause.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of strata(), offset() and cause_offset; None: the rows of the fit.
        times : array-like
            Times of the prediction.
        cause : int
            The cause.

        Returns
        -------
        NamedMatrix
            One row per row of newdata and one column per time. The value is 0 before the first event time and constant after the last one. Intervals:
            ``plot(newdata, rng=...)`` computes them by the bootstrap.
        """
        if times is None:
            raise InvalidInputError("predict(): times are needed: the cumulative incidence is predicted at given times")
        cause, times = self._one(cause), np.ascontiguousarray(np.atleast_1d(times), dtype=np.float64)
        return NamedMatrix(self._data_of().incidence(self._betas(), self._rows_of(newdata), times, cause), None, time_columns(times))

    @public(type=RESIDUALS)
    def residuals(self, type="martingale", cause=None):
        """Residuals of the model of every cause, by the names cause1, cause2, ...

        type: "martingale", "deviance" or "coxsnell" (one value per row); "schoenfeld" or "scaledsch" (one row per event of the cause, the times in
        ``attrs["time"]``); "dfbeta" or "dfbetas" (the influence of every row on the coefficients).
        """
        self._every(cause, "residuals()")
        data = self._data_of()
        return RList({name: data.of_cause(k).residuals(m.coefficients.values, m.vcov_model.values, type, m.coefficients.names)
                      for k, (name, m) in enumerate(self.models.items(), 1)})

    def _curves_of(self, k, rows, labels, unadjusted, times, conf_int, level, B, seed, interval, name=None):
        """Curves of one cause with bootstrap limits (Efron and Tibshirani 1993): rows of the data, or whole clusters, are drawn with replacement."""
        data, B = self._data_of(), int(B) if conf_int else 0
        average = rows is None
        if unadjusted:                                      # no covariates and offsets: with these settings the Aalen-Johansen estimate
            data = CoxCauses(self.time, self.status, CauseRows(np.zeros_like(self.X), self.strata), self.K, "breslow", True, self.entry)
            rows, labels = self._with_strata(rows, labels)
        betas = [np.zeros(self.X.shape[1])] * self.K if unadjusted else self._betas()
        if self.strata is None and self.entry is None and self.cluster is None:
            new = data.rows if average else rows
            m, nt, own = 1 if average else len(new.X), len(times), data.rows
            F, se, lower, upper, ok = *(np.empty(m * nt) for _ in range(4)), np.zeros(1, dtype=np.int32)
            check(lib.sc_cif_bootstrap(1, self.n, self.X.shape[1], self.time, self.status, own.X, own.offset, own.stacked(self.K, True), self.K, k,
                                       int(data.ties == "efron"), int(data.product_limit), int(not unadjusted), len(new.X), new.X, new.offset,
                                       new.stacked(self.K, True), int(average), nt, times, B, seed, level, F, se, lower, upper, ok), "cif_data")
            fitted, F = int(ok[0]), F.reshape(m, nt)
        else:
            def curves(data, betas, tell=False):
                P = data.incidence(betas, data.rows if average else rows, times, k, tell)
                return _core.col_means(P).reshape(1, -1) if average else P
            F = curves(data, betas, True)
            m, nt = F.shape
            fitted, se, lower, upper = bootstrap_curves(lambda i: curves(s := data.take(i), betas if unadjusted else s.refit()), self.n, self.cluster, B, seed, level, m * nt)
        if B > 0 and fitted < B:
            warn(f"{name + ', ' if name else ''}cause {k}: {B - fitted} of {B} bootstrap samples could not be fitted")
        if B < 2:
            se, lower, upper = (np.full(m * nt, np.nan) for _ in range(3))
        elif interval == "cloglog":
            lower, upper = _core.cif_interval(F.reshape(-1), se, upper_quantile(level))
        return labels, F, se, lower, upper, f"bootstrap ({fitted} samples)" if B > 1 else "none"

    @figure(omit=("interval", "reference", "shade"), type=CURVES, layout=("panels", "overlay", "stacked"), interval=("cloglog", "percentile"))
    def plot(self, d, newdata=None, cause=None, type="profile", layout="panels", times=None, conf_int=None, level=0.95, B=200, rng=None, interval="cloglog",
             risk_table=True, reference=False, mark_times=None, percent=False, grid=False, labels=None, cause_names=None):
        """Predicted cumulative incidence curves of every cause.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, one curve per row; it takes the place of type.
        cause : int, list of int or None
            The causes that are drawn; None: all.
        type : {"profile", "marginal", "unadjusted"}
            Without newdata: typical covariate values (means of numeric covariates, most frequent levels, offsets at their mean; one curve per stratum), the
            average of the curves of all subjects, or the model without covariates.
        layout : {"panels", "overlay", "stacked"}
            One panel per cause, all causes in one panel, or the causes of a profile on top of each other (no intervals).
        times : array-like or None
            Times at which the curves are computed; None: every event time.
        conf_int : bool or None
            Pointwise confidence intervals by the bootstrap, which needs rng. None: yes when rng is given.
        level : float
            Level of the intervals.
        B : int
            Number of bootstrap samples; clusters are drawn as a whole.
        rng : int or numpy.random.Generator
            The random numbers of the bootstrap. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.
        interval : {"cloglog", "percentile"}
            Limits from the bootstrap standard error on the log(-log) scale, or the percentiles of the bootstrap curves.
        risk_table : bool
            The number of subjects of the fit at risk of any event below the curves.
        reference : bool
            The Aalen-Johansen estimate of all subjects, which takes no account of covariates.
        mark_times : array-like or None
            Times at which the cumulative incidence is marked and written.
        percent, grid : bool
            Probabilities as percentages; light horizontal lines.
        labels : list of str or None
            Names of the curves in the legend.
        cause_names : list of str, dict or None
            Names of the causes: one for every cause of the data, or a dict from the number of a cause to its name.
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale, yscale
            Limits, ticks and scales of the axes.
        legend : bool or dict
            False: no legend; a dict sets loc, ncol, title, labels, order, lwd, fontsize.
        col, lty, lwd, marker : one value or one for every curve
            Colour, line type, line width and marker.
        alpha, ax, figsize, style
            Opacity of the bands, axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        if conf_int is None:
            conf_int = rng is not None
        seed = resolve_seed(rng) if conf_int and int(B) > 0 and layout != "stacked" else 0
        return self._figure(d, newdata, cause, type, layout, times, conf_int and int(B) > 1, level, B, seed, interval, risk_table, reference, mark_times, percent, grid,
                            labels, cause_names, "Cause-specific Cox model", "bootstrap intervals")


class ParCSCFit(_CauseFit):
    """The result of :func:`csc` with parametric baselines. Attributes: ``models`` (for every cause "cause1", "cause2", ... a :class:`ParSurvFit`), ``K``
    (number of causes), ``dist``, ``scale`` and ``knots`` (one per cause), ``n``, ``robust``, ``strata_levels``, ``cluster``, ``cause_offset`` and the data
    (``time``, ``status``, ``X``, ``entry``, ``offset``)."""
    _r_class, _steps = "ParCSCFit", False
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "models", "K", "dist", "scale", "n", "time", "status", "entry", "X", "offset",
              "offset_terms", "cause_offset", "cause_offset_formulas", "strata", "strata_levels", "strata_vars", "cluster", "robust")
    simulate = simulator(step=False, competing=True)

    def _rows_of(self, newdata=None):
        return super()._rows_of(some_rows(newdata))

    @property
    def knots(self):
        return [m.knots for m in self.models.values()]

    def _method_keys(self):
        keys = [k for name in ("rp", "pwexp", "gengamma") if name in self.dist for k in distribution_keys(name)]
        return ["prentice1978", "hinchliffe2013", "kalbfleisch2002", "lawless2003", *keys, *([] if self.entry is None else ["klein2003"]),
                *(["lin_wei1989"] if self.robust else []), "casella2002"]

    def _covariances(self):
        return {k: m.vcov_matrix for k, m in self.models.items()}

    def _estimates(self, level):
        parts = [par_estimates(m, k, level) for k, m in enumerate(self.models.values(), 1)]
        return Table({c: np.concatenate([p[c] for p in parts]) for c in parts[0].names})

    def _report(self, level, detail):
        e, nS = estimates(self, level=level), n_strata_columns(self)
        out = ["Parametric cause-specific hazards",
               f"  Subjects: {self.n}   censored: {np.count_nonzero(self.status == 0)}{'' if self.entry is None else '   delayed entry: yes'}", *self._cause_offset_text()]
        if nS:
            out.append(f"  Strata: {', '.join(self.strata_vars)} ({nS + 1} levels; a separate baseline per stratum for every cause)")
        if self.robust:
            out.append("  Standard errors: robust sandwich (Lin & Wei 1989)" if self.cluster is None else
                       f"  Standard errors: robust, clustered on {len(set(self.cluster.tolist()))} clusters (Lin & Wei 1989)")
        for k, m in enumerate(self.models.values(), 1):
            ek = Table({c: e[c][e["cause"] == k] for c in e.names})
            beta = ek["role"] == "beta"
            out += ["", f"Cause {k} ({m.nevent} events): {m._baseline.label}"]
            if beta.any():
                short, words = ("TR", "time ratio (TR)") if m.aft else ("csHR", "cause-specific hazard ratio (csHR)")
                out += [f"  {words}", *effect_lines(Table({c: ek[c][beta] for c in ek.names}), short, level, self.xlevels),
                        *reading_lines(ek, self.xlevels, m.scale, f"cause {k} among subjects still event-free", level, "csHR")]
            out += [*extra_lines(ek, level), *(natural_baseline(m, level) if detail else []), *fit_lines(m), *status_lines(m.converged, m.flags)]
        out += ["", f"All causes: log-likelihood {self.loglik:.2f} | AIC {self.AIC():.2f}", COHERENT]
        if detail:
            out += ["", "csHR: effect on the rate of one cause among subjects who are still event-free.",
                    "A covariate can raise the rate of a cause and still lower its cumulative incidence,",
                    "because the incidence also depends on the other causes; use predict() or plot() for absolute risks."]
        return [*out, "", *_render.method_lines(self._method_keys())]

    def _engine(self):
        return ParCauses([(m._baseline, m.coefficients.values, m.vcov_matrix.values) for m in self.models.values()], _core.reduce(_core.MAX, self.time))

    def _incidence(self, rows, times, cause, se=False, level=0.95, average=False, threads=2):
        S = stratum_columns(rows.strata, self.strata_levels) if n_strata_columns(self) else None
        return self._engine().incidence(rows.X, S, rows.stacked(self.K), times, cause, se, level, average, threads)

    @public(type=("cif", "survival"))
    def predict(self, newdata=None, times=None, cause=1, type="cif", se=False, level=0.95, average=False, threads=2):
        """The cumulative incidence of a cause, or the probability of being free of all events.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of strata(), offset() and cause_offset; None: the rows of the fit.
        times : array-like
            Times of the prediction.
        cause : int
            The cause; not used with type "survival".
        type : {"cif", "survival"}
            "survival": the probability of no event of any cause by the time.
        se : bool
            Also standard errors (delta method) and pointwise limits on the log(-log) scale.
        level : float
            Level of the limits.
        average : bool
            The mean over the rows of newdata in place of one row per row.
        threads : int
            Number of threads; the result does not depend on it.

        Returns
        -------
        NamedMatrix, or with se a dict of est, se, lower and upper
            One row per row of newdata and one column per time.
        """
        if times is None:
            raise InvalidInputError("predict(): times are needed: the cumulative incidence is predicted at given times")
        times = np.ascontiguousarray(np.atleast_1d(times), dtype=np.float64)
        if not np.isfinite(times).all():
            raise InvalidInputError("times must be finite and non-negative")
        out = self._incidence(self._rows_of(newdata), times, 0 if type == "survival" else self._one(cause), se, level, average, int(threads))
        columns = time_columns(times)
        return RList({k: NamedMatrix(v, None, columns) for k, v in zip(("est", "se", "lower", "upper"), out)}) if se else NamedMatrix(out, None, columns)

    @public(type=PAR_RESIDUALS)
    def residuals(self, type="martingale", cause=None):
        """Residuals of the model of every cause, by the names cause1, cause2, ...; one value per row: "martingale" (events of the cause minus its
        cumulative hazard), "deviance" or "coxsnell"."""
        self._every(cause, "residuals()")
        return RList({k: m.residuals(type) for k, m in self.models.items()})

    def _curves_of(self, k, rows, labels, unadjusted, times, conf_int, level, B, seed, interval, name=None):
        """Curves of one cause with limits by the delta method (Hinchliffe and Lambert 2013)."""
        if unadjusted:
            out = self._alone().incidence(np.empty((1, 0)), None, None, times, k, True, level)
        else:
            out = self._incidence(self._rows_of() if rows is None else rows, times, k, True, level, rows is None)
        F, se, lower, upper = out
        if not conf_int:
            se = lower = upper = np.full(F.shape, np.nan)
        return labels, F, se, lower, upper, "delta method"

    def _alone(self):
        """The same distributions, with the knots of the fit, without covariates, strata and offsets."""
        end, out = _core.reduce(_core.MAX, self.time), []
        none = SimpleNamespace(n_cluster=0, weights=None, code=None)
        for k, m in enumerate(self.models.values(), 1):
            D = Design(m._baseline, np.empty((self.n, 0)), None, None, None, None)
            r = ParFit(m._baseline, none, D, self.time, (self.status == k).astype(np.int32), self.entry)
            out.append((m._baseline, r.theta, r.var))
        return ParCauses(out, end)

    @figure(omit=("interval", "reference", "shade"), type=CURVES, layout=("panels", "overlay", "stacked"))
    def plot(self, d, newdata=None, cause=None, type="profile", layout="panels", times=None, conf_int=True, level=0.95, risk_table=True, reference=False,
             mark_times=None, percent=False, grid=False, labels=None, cause_names=None):
        """Predicted cumulative incidence curves of every cause.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, one curve per row; it takes the place of type.
        cause : int, list of int or None
            The causes that are drawn; None: all.
        type : {"profile", "marginal", "unadjusted"}
            Without newdata: typical covariate values (means of numeric covariates, most frequent levels, offsets at their mean; one curve per stratum), the
            average of the curves of all subjects, or the model fitted without covariates.
        layout : {"panels", "overlay", "stacked"}
            One panel per cause, all causes in one panel, or the causes of a profile on top of each other (no intervals).
        times : array-like or None
            Times at which the curves are computed; None: 201 times from 0 to the last observed time.
        conf_int : bool
            Pointwise confidence intervals by the delta method as shaded bands.
        level : float
            Level of the intervals.
        risk_table : bool
            The number of subjects of the fit at risk of any event below the curves.
        reference : bool
            The Aalen-Johansen estimate of all subjects, which takes no account of covariates; with type "marginal" or "unadjusted" it shows how well the
            distributions fit.
        mark_times, percent, grid, labels, cause_names, title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of a fit with Cox baselines (:class:`CSCFit`).

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        return self._figure(d, newdata, cause, type, layout, times, conf_int, level, 0, 0, "cloglog", risk_table, reference, mark_times, percent, grid, labels, cause_names,
                            "Parametric cause-specific hazards", "pointwise intervals")


# ---------------------------------------------------------------------------------------------- the function
def _per_cause(name, v, K):
    """One value for every cause: a single value is repeated."""
    v = [v] if isinstance(v, str) or v is None else list(v)
    if len(v) not in (1, K):
        raise InvalidInputError(f"{name} must have one value, or one for each of the {K} causes of the data (it has {len(v)})")
    return v * K if len(v) == 1 else v


def _of_cause(k, fn):
    """The fit of cause k; an error names the cause."""
    try:
        return fn()
    except SurvXError as e:
        raise type(e)(f"cause {k}: {e}") from None


def _cox_causes(common, f, K, ties, product_limit, max_iter, tol, robust):
    cluster = None if f.cluster is None else _labels(f.cluster)
    data = CoxCauses(f.time, f.status, CauseRows(f.X, f.strata, f.offset, common["cause_offset"]), K, ties, product_limit, f.entry)

    def fit(k):
        if not (f.status == k).any():
            raise InvalidInputError("no events of this cause in the data; number the causes of the data 1, 2, ... without a gap")
        rows, names = data.of_cause(k), f.colnames
        beta, V, info = rows.fit(max_iter, tol)
        return RList(coefficients=NamedVector(beta, names), vcov=NamedMatrix(rows.robust(beta, V, cluster) if robust else V, names), loglik=info.loglik,
                     loglik_null=info.loglik_init, nevent=info.n_events, iterations=info.iterations, converged=bool(info.converged), flags=info.flags,
                     vcov_model=NamedMatrix(V, names))
    return CSCFit(**common, models=RList({f"cause{k}": _of_cause(k, lambda: fit(k)) for k in range(1, K + 1)}), ties=ties, product_limit=product_limit, cluster=cluster,
                  robust=robust)


def _par_causes(common, f, K, dist, scale, df, knots, cuts, max_iter, tol, robust):
    S = stratum_columns(f.strata, f.strata_levels)
    shared = {k: v for k, v in common.items() if k not in ("K", "n", "status", "time", "entry", "offset", "offset_terms", "cause_offset", "cause_offset_formulas", "_frame")}
    rows = CauseRows(f.X, None, f.offset, common["cause_offset"])

    def fit(k):
        own, status = copy.copy(f), (f.status == k).astype(np.int32)
        if not status.any():
            raise InvalidInputError("no events of this cause in the data; number the causes of the data 1, 2, ... without a gap")
        own.offset = rows.total(k)
        if rows.by_cause is not None and rows.by_cause[k - 1] is not None:                # shared + cause k; only the shared part has terms in the formula
            own.offset_terms = [*(f.offset_terms or []), f"cause_offset[{k}]"]
        base = Baseline(dist[k - 1], scale[k - 1], baseline_knots(dist[k - 1], f.time, status, df, knots, cuts))
        m = Modifiers(own, None, None, None, robust, base, checked=True)
        r = ParFit(base, m, m.design, f.time, status, f.entry, None, None, max_iter, tol, m.robust)
        null = r if not f.X.shape[1] else _tried(lambda: ParFit(base, m, m.without, f.time, status, f.entry, None, None, max_iter, tol))
        return par_object({**shared, "offset": own.offset, "offset_terms": own.offset_terms, "_frame": light_frame(own)}, own, r, m, base,
                          np.nan if null is None else null.loglik, f.time, status, event_label=f"cause {k}")
    models = RList({f"cause{k}": _of_cause(k, lambda: fit(k)) for k in range(1, K + 1)})
    return ParCSCFit(**common, models=models, dist=dist, scale=scale, cluster=models["cause1"].cluster, robust=robust)


@public(ties=("efron", "breslow"))
def csc(formula, data, ties="efron", product_limit=True, baseline="cox", scale=None, df=3, knots=None, cuts=None, max_iter=200, tol=1e-10, robust=False,
        cause_offset=None):
    """Cause-specific hazard models for competing risks.

    One hazard model per cause, each describing the rate of that cause among subjects still free of all events, combined into the cumulative incidence
    of every cause. The hazards are Cox models, or with a parametric baseline the models of :func:`parsurv`.

    Use it when events compete and the question is how a covariate changes the rate of each cause, or when absolute risks of all causes are needed that
    never add up to more than 1. For the effect on the cumulative incidence of one cause as a single number use :func:`fg`; with one type of event
    :func:`cox` or :func:`parsurv`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ x + g"``; the status is 0 (censored) or the number of the cause, 1, 2, ..., K. ``"Event(time, status, entry) ~ ..."`` for
        delayed entry and, with Cox baselines, for (start, stop] rows of time-varying covariates. Special terms on the right: ``strata(v)`` (a baseline for
        every level and cause), ``cluster(id)`` (robust variance) and ``offset(v)`` (a known term of the linear predictor of every cause).
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    ties : {"efron", "breslow"}
        Cox baselines: how tied event times are handled, as in :func:`cox`.
    product_limit : bool
        Cox baselines: the probability of no event as the product of 1 minus the hazard increments (True), or as exp(-cumulative hazard). They differ only
        where few subjects are at risk.
    baseline : str or list of str
        "cox", or a distribution of :func:`parsurv` ("exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma", "rp", "pwexp"); a list
        gives one distribution per cause.
    scale : {"PH", "AFT"}, list or None
        Parametric baselines: the scale of the covariates, one value or one per cause; None as in :func:`parsurv`. No effect with baseline="cox", but another word is refused.
    df, knots, cuts
        Baselines "rp" and "pwexp": as in :func:`parsurv`, the same for every cause; by default they follow the events of each cause.
    max_iter : int
        Largest number of Newton-Raphson iterations.
    tol : float
        Iteration stops when the relative change of the log-likelihood is below tol.
    robust : bool
        The robust (sandwich) variance of Lin and Wei (1989) for every cause. It is used without asking when the formula has cluster().
    cause_offset : dict or None
        Offsets of single causes, for example ``{1: "~ o1", 2: "~ log(w)"}``. The linear predictor of a cause is x b + offset() + its own offset.

    Returns
    -------
    CSCFit or ParCSCFit
        With Cox or with parametric baselines. Both have ``summary()``, ``coef()``, ``vcov()``, ``confint()`` (one element per cause), ``logLik()``, ``AIC()``,
        ``BIC()`` (all causes together), ``predict(newdata, times, cause)``, ``residuals(type)``, ``plot(newdata)``, ``anova(larger)``,
        ``update("~ . - x")``, ``to_frame()`` and ``models``, the fit of every cause.

    Notes
    -----
    The likelihood is a product over the causes, so each model is fitted to the events of its cause with the other causes censored at their time. The effect
    is the cause-specific hazard ratio (csHR): the factor on the rate of the cause among those still event-free. It is not an effect on the risk: a covariate
    that lowers the rate of another cause raises the cumulative incidence of this one. Read the effects on all causes together, with the predicted cumulative
    incidences, F_k(t) = int S(u-) h_k(u) du with S the probability of no event of any cause. With Cox baselines the integral is a sum over the event times
    (Benichou and Gail 1990), with parametric ones it is computed by quadrature, with standard errors by the delta method. Collinear covariates stop the fit
    with their names. Sources: ``sx_references("csc")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(2)
    >>> treat = r.integers(0, 2, 300)
    >>> t1, t2, censored = 3 * np.exp(0.4 * treat) * r.weibull(1.3, 300), 5 * r.weibull(0.9, 300), r.uniform(0, 6, 300)
    >>> time = np.minimum(np.minimum(t1, t2), censored)
    >>> data = {"time": time, "status": np.where(time == censored, 0, np.where(t1 < t2, 1, 2)), "treat": treat}
    >>> fit = survx.csc("Event(time, status) ~ treat", data)
    >>> list(fit.coef())
    ['cause1', 'cause2']
    >>> fit.predict({"treat": [0, 1]}, times=[1, 3], cause=1).shape          # risk of cause 1 without and with treatment
    (2, 2)
    >>> weibull = survx.csc("Event(time, status) ~ treat", data, baseline="weibull")
    >>> sorted(weibull.predict({"treat": [0, 1]}, times=3, cause=1, se=True))
    ['est', 'lower', 'se', 'upper']
    """
    given = {"ties": ties, "product_limit": product_limit, "baseline": baseline, "scale": scale, "df": df, "knots": knots, "cuts": cuts, "max_iter": max_iter, "tol": tol,
             "robust": robust, "cause_offset": cause_offset}
    defaults = {"ties": "efron", "product_limit": True, "baseline": "cox", "scale": None, "df": 3, "knots": None, "cuts": None, "max_iter": 200, "tol": 1e-10,
                "robust": False, "cause_offset": None}
    if callable(baseline) or isinstance(baseline, dict):
        raise InvalidTypeError('baseline must be "cox" or the names of parametric distributions, one for all causes or one per cause')
    asked = [baseline] if isinstance(baseline, str) else list(baseline)
    if scale is not None and any(str(s).upper() not in ("PH", "AFT") for s in ([scale] if isinstance(scale, str) else scale)):
        raise InvalidInputError('scale must be "PH" or "AFT", one for all causes or one per cause')
    parametric = any(b != "cox" for b in asked)
    if parametric and "cox" in asked:
        raise InvalidInputError("baseline: 'cox' cannot be mixed with parametric distributions")
    f = sx_frame(formula, data, entry_ok=True, what="csc()", specials_ok=True, offset_ok=True)
    K = int(f.status.max(initial=0))
    if K < 1:
        raise InvalidInputError("no events")
    values, formulas = sx_cause_offsets(cause_offset, data, f, K)
    robust = bool(robust) or f.cluster is not None
    record = Record("csc", {"formula": formula, **given, "robust": robust, "cause_offset": None if formulas is None else {
        str(k): fm for k, fm in enumerate(formulas, 1) if fm is not None}}, removed=len(f.mf.omitted))
    common = dict(settings=record, _record=record, model_call=_call_text("csc", formula, given, defaults), _data=data, _call=(csc, formula, given), _frame=light_frame(f),
                  terms=f.terms, xlevels=f.xlevels, contrasts=f.contrasts, K=K, n=len(f.time), time=f.time, status=f.status, X=f.X, entry=f.entry, strata=f.strata,
                  strata_levels=f.strata_levels, strata_vars=f.strata_vars, offset=f.offset, offset_terms=f.offset_terms, cause_offset=values,
                  cause_offset_formulas=formulas)
    if not parametric:
        if not f.colnames and f.offset is None and cause_offset is None:
            raise InvalidInputError("at least one covariate or an offset() is needed")
        return _cox_causes(common, f, K, ties, bool(product_limit), int(max_iter), float(tol), robust)
    if (f.time <= 0).any():
        raise InvalidInputError("times must be positive for parametric models")
    for name, v in (("knots", knots), ("cuts", cuts)):
        if isinstance(v, dict) or v is not None and np.asarray(v, dtype=object).ndim > 1:
            raise InvalidInputError(f"{name} must be a list of times, the same for every cause")
    dist = [distribution(b) for b in _per_cause("baseline", asked, K)]
    scale = [effect_scale(b, s) for b, s in zip(dist, _per_cause("scale", scale, K))]
    return _par_causes(common, f, K, dist, scale, df, knots, cuts, int(max_iter), float(tol), robust)
