"""Shared gamma frailty models: port of r/R/frailty.R, for the models of cox(), fg() and parsurv()."""
import ctypes
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import Unset, public
from ._errors import InvalidInputError, InvalidTypeError, check
from ._formula import sx_new_offset, sx_new_strata, sx_new_x
from ._lib import lib
from ._marshal import FitInfo
from ._models import SurvXFit, complete_rows, effect_lines, profile, reading_lines, own_cause, single_cause, status_lines, test_text, time_columns
from ._plot._curves import axes_of_time
from ._plot._figure import figure
from ._reval import Env
from ._rvalues import as_factor, droplevels
from .methods import estimates, upper_quantile
from .results import NamedMatrix, NamedVector, Table

SURVIVAL = Unset("survival")                 # the default type of predict(): "survival", or "cif" for a model of fg()
BOUNDARY = 1e-5                              # a frailty variance below this value is reported as 0


def _survival(H, theta, mode, shape=None, rate=None):
    """Survival from conditional cumulative hazards: marginal (mode 0), given frailty 1 (1) or given the data of the cluster (2)."""
    n, nt = H.shape
    out, none = np.empty(n * nt), np.zeros(1)
    check(lib.sc_frailty_survival(n, nt, np.ascontiguousarray(H).reshape(-1), theta, mode, none if shape is None else shape, none if rate is None else rate, out),
          "frailty prediction")
    return out.reshape(n, nt)


class FrailtyFit(SurvXFit):
    """A model with ``frailty(id)`` in the formula. Attributes: ``coefficients``, ``vcov_matrix`` (also ``vcov()``), ``theta`` (variance of the frailty),
    ``theta_se``, ``vcov_full`` (with log(theta)), ``boundary`` (True: the variance is 0), ``loglik`` (marginal), ``loglik0`` (without frailty), ``lrt``
    (statistic and p.value of theta = 0), ``cluster`` (the clusters), ``cluster_index`` (0-based, one per row), ``shape`` and ``rate`` (of the
    posterior gamma distributions), ``kind`` ("cox" or "parametric"), ``basehaz`` (the increments of the baseline hazard; None for a parametric model),
    ``base`` (parametric: the ParSurvFit given frailty 1) and the data."""
    _r_class = "FrailtyFit"
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "coefficients", "vcov", "loglik", "n", "nevent", "iterations", "converged",
              "flags", "time", "status", "X", "kind", "base", "theta", "theta_se", "vcov_full", "boundary", "loglik0", "lrt", "cluster", "cluster_index",
              "cluster_var", "shape", "rate", "basehaz", "loglik_null", "offset", "offset_terms", "fg_cause", "vcov_boot", "strata", "strata_levels",
              "strata_vars", "weights")

    def _undefined_text(self, generic):
        return {"residuals": "residuals() are not available for models with frailty(); use to_frame(what=\"frailty\") for the estimated frailty of every "
                             "cluster, or the residuals of the model without frailty()",
                "simulate": "simulate() is not defined for a frailty model: new data need new cluster effects, which predict() does not draw; use "
                            "sim_surv(frailty=...) with the estimated variance"}.get(generic) or super()._undefined_text(generic)

    def _method_keys(self):
        if self.base is not None:
            from .parametric import distribution_keys
            return ["clayton1978", "kalbfleisch2002", *distribution_keys(self.base.dist), "self_liang1987", "duchateau2008"]
        return ["clayton1978", *([] if self.fg_cause is None else ["katsahian2006", "fine_gray1999"]), "klein1992", "nielsen1992", "murphy_vdv2000", "breslow1974", "therneau2000", "hougaard2000", "self_liang1987", "duchateau2008"]

    def _cause(self, cause):
        single_cause(cause) if self.fg_cause is None else own_cause(self.fg_cause, cause)

    def _df(self):
        return len(self.coefficients) + 1

    def _loglik_nobs(self):
        return self.nevent if self.base is None else self.n

    def _estimates(self, level):
        return super()._estimates(level) if self.base is None else self.base._estimates(level)

    def _clusters(self, level=0.95):
        """The posterior mean and interval of the frailty of every cluster."""
        C = len(self.cluster)
        size, events, mean, lower, upper = (np.empty(C) for _ in range(5))
        check(lib.sc_frailty_clusters(self.n, self.status if self.fg_cause is None else (self.status == self.fg_cause).astype(np.int32), None if self.base is None else self.base.weights, self.cluster_index, C, self.shape, self.rate, int(self.boundary), level,
                                      size, events, mean, lower, upper), "cluster frailties")
        return Table({"cluster": np.array(self.cluster, dtype=object), "n": size.astype(np.int64), "events": events, "frailty": mean, "lower": lower, "upper": upper})

    @public(what=("coefficients", "frailty"))
    def to_frame(self, what="coefficients", level=0.95):
        """The table of the coefficients, or with ``what="frailty"`` the estimated frailty of every cluster with its posterior interval, as a
        pandas data frame."""
        return (self._clusters(level) if what == "frailty" else estimates(self, level=level)).to_frame()

    def _report(self, level, detail):
        e, zq, k, boot = estimates(self, level=level), upper_quantile(level), self.fg_cause, self.vcov_boot
        base = self.base
        aft = base is not None and base.scale == "AFT"
        label, what = ("TR" if aft else "HR", "the event") if k is None else ("SHR", f"cause {k}")
        size = np.unique(self.cluster_index, return_counts=True)[1]
        out = ["Shared gamma frailty model: " + (base._baseline.label if base is not None else f"Cox (Breslow baseline{'' if self.strata is None else ' for each stratum'})" if k is None else
                                               f"Fine-Gray subdistribution hazard of cause {k} (Breslow baseline, censoring weights)"),
               f"  Subjects: {self.n}   events: {self.nevent}   clusters ({self.cluster_var}): {len(self.cluster)}   cluster size {size.min()} to {size.max()}, "
               f"median {fmt.as_character_num(_core.quantile(size, [0.5])[0])}"]
        if self.strata is not None:
            out.append(f"  Strata ({', '.join(self.strata_vars)}): {len(self.strata_levels)} levels, a separate baseline hazard in each and one frailty distribution")
        if base is not None:
            from .parametric import anc_text, extra_lines, natural_baseline
            parts = [*(["case weights (the posterior frailties use the weighted events)"] if base.weights is not None else []),
                     *([" + ".join(base.offset_terms)] if base.offset is not None else []), *anc_text(base)]
            if parts:
                out.append(f"  Model includes: {'; '.join(parts)}")
        elif self.offset is not None:
            out.append("  Offset: " + " + ".join(self.offset_terms))
        effects = Table({c: e[c][e["role"] == "beta"] for c in e.names})
        out += ["", "The model has no covariates."] if not len(effects["term"]) else ["", f"Effect of covariates given the frailty: {'time' if aft else 'hazard' if k is None else 'subdistribution hazard'} ratio ({label})",
                *effect_lines(effects, label, level, self.xlevels), "", *reading_lines(e, self.xlevels, "AFT" if aft else "PH", what, level),
                "  These ratios compare subjects of the same cluster (conditional effects); for a new cluster",
                "  the population-average effect is closer to 1: fit.predict(newdata, times, frailty=\"marginal\")."]
        if k is not None:
            out.append("  " + ("Standard errors treat the censoring weights as known (as variance = \"model\" of fg())" if boot is None else
                               "Standard errors come from a bootstrap of the clusters that re-estimates the censoring weights")
                       + "; the cumulative incidence is fit.predict(newdata, times).")
        if base is not None:
            out += extra_lines(e, level)
        out += ["", "Frailty: heterogeneity between clusters"]
        if self.boundary:
            out += ["  The frailty variance is at the boundary (0): no heterogeneity between clusters is seen;", "  the fit is the model without frailty."]
        else:
            th = self.theta
            lower, upper = _core.log_limits(th, self.theta_se, zq)
            a = _ew.ew(_ew.DIV, 1, th)
            ratio = _ew.ew(_ew.DIV, lib.sc_qgamma(0.75, a, a), lib.sc_qgamma(0.25, a, a))
            out += [f"  variance theta = {_render.num(th)[0]} ({_render.pct(level)} CI {_render.ci_text(lower, upper, 3)[0]})",
                    f"  likelihood ratio test of theta = 0: chi-square = {_render.num(self.lrt['statistic'], 2)[0]}, p {test_text(self.lrt['p.value'])} "
                    "(half chi-square, Self & Liang 1987)",
                    f"  Kendall's tau between two members of a cluster: {_render.num(_ew.ew(_ew.DIV, th, _ew.ew(_ew.ADD, th, 2)))[0]}",
                    f"  A cluster at the 75th percentile of the frailty has {_render.num(ratio, 2)[0]} times the hazard of a cluster at the 25th percentile.",
                    "  Reading: clusters differ in their risk beyond the covariates; members of a cluster are correlated." if self.lrt["p.value"] < 0.05 else
                    "  Reading: no evidence of heterogeneity between clusters."]
        out += ["", f"Fit: marginal log-likelihood {self.loglik:.2f} | AIC {self.AIC():.2f} | {self._df()} parameters (with theta)",
                f"     without frailty: log-likelihood {self.loglik0:.2f}",
                "     standard errors from the observed information (theta estimated)" if base is not None else "     ties: Breslow; standard errors from the profile likelihood (theta estimated)" if k is None else
                "     weighted pseudo-likelihood of the subdistribution hazard; Breslow baseline; standard errors of the coefficients from "
                + ("the profile pseudo-likelihood" if boot is None else f"a bootstrap of the clusters ({boot.attrs['B']} samples)")]
        if detail and base is not None:
            out += ["", "Baseline (given frailty 1):", *natural_baseline(base, level)]
        if detail:
            t = self._clusters(level)
            order = np.argsort(t["frailty"], kind="stable")
            pick = np.array(list(dict.fromkeys([*order[:3], *order[-3:]])))
            out += ["", "Clusters with the lowest and the highest estimated frailty (posterior mean, 95% interval):",
                    *_render.table_lines({"cluster": t["cluster"][pick], "events": t["events"][pick], "frailty": _render.num(t["frailty"][pick], 2),
                                          "interval": _render.ci_text(t["lower"][pick], t["upper"][pick], 2)}, 4)]
        return [*out, *status_lines(self.converged, self.flags), "", *_render.method_lines(self._method_keys())]

    def _cumhaz(self, X, times, offset, strata):
        """The cumulative hazard given frailty 1, one row per row of X; every stratum has its own baseline hazard."""
        b, own = self.basehaz, [None] if strata is None else np.unique(strata)
        out = np.zeros((len(X), len(times)))
        for k in own:
            at, rows = (slice(None), slice(None)) if k is None else (b["stratum"] == k, strata == k)
            t, h, Z = b["time"][at], b["hazard"][at], np.ascontiguousarray(X[rows])
            if len(t):                                                            # a stratum without events: cumulative hazard 0
                H = np.empty(len(Z) * len(times))
                check(lib.sc_breslow_cumhaz(len(t), np.ascontiguousarray(t), np.ascontiguousarray(h), *Z.shape, Z,
                                            None if offset is None else np.ascontiguousarray(offset[rows]), self.coefficients.values, len(times), times, H), "cumulative hazard")
                out[rows] = H.reshape(len(Z), len(times))
        if np.isnan(out[~np.isnan(X).any(axis=1)]).any():
            raise InvalidInputError("the prediction cannot be computed: the covariates are far from 0, where the baseline hazard is below the smallest number; measure them "
                                    "from a central value (I(year - 2000), say) and fit again")
        return out

    @public(type=("survival", "cumhaz", "cif"), frailty=("marginal", "conditional", "cluster"))
    def predict(self, newdata=None, times=None, type=SURVIVAL, frailty="marginal", cause=None):
        """Survival, cumulative hazard or, for a model of fg(), cumulative incidence at chosen times.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of strata(), offset() and anc; None: the rows of the fit.
        times : array-like
            The times, required.
        type : {"survival", "cumhaz", "cif"}
            What is predicted. Not given: "cif" for a model of fg(), else "survival". "cif" is for fg() only.
        frailty : {"marginal", "conditional", "cluster"}
            "marginal": a new cluster, the frailty integrated out; "conditional": frailty 1, the average cluster; "cluster": an observed
            cluster given its data, named in a column of newdata as in the formula.

        Returns
        -------
        NamedMatrix
            One row per row of newdata and one column per time.
        """
        self._cause(cause)
        if type is SURVIVAL and self.fg_cause is not None:
            type = "cif"
        if type == "cif" and self.fg_cause is None:
            raise InvalidInputError('type = "cif" is for fg() models with frailty(); use type = "survival" for the survival function')
        if times is None:
            raise InvalidTypeError("times (numeric) is required")
        times = np.atleast_1d(np.asarray(times, dtype=np.float64))
        f = self._frame
        if self.base is None:
            H = self._cumhaz(sx_new_x(f, newdata)[0], times, sx_new_offset(f, newdata), sx_new_strata(f, newdata))
        else:
            H = self.base._predict(self.base._design(newdata), times, "cumhaz")
        shape = rate = None
        mode = 1 if frailty == "conditional" or self.boundary else 0 if frailty == "marginal" else 2
        if mode == 2:
            env = None if newdata is None else Env(newdata, train=False)
            if env is None or self.cluster_var not in env.names:
                raise InvalidInputError(f'frailty = "cluster" needs the cluster in a column \'{self.cluster_var}\' of newdata')
            place = {c: i for i, c in enumerate(self.cluster)}
            wanted = as_factor(env.get(self.cluster_var)).labels()
            unknown = list(dict.fromkeys(str(c) for c in wanted if c not in place))
            if unknown:
                raise InvalidInputError(f"unknown cluster(s) in newdata: {', '.join(unknown)}")
            k = np.array([place[c] for c in wanted])
            shape, rate = self.shape[k], self.rate[k]
        S = _survival(H, self.theta, mode, shape, rate)
        if type != "survival":
            S = np.atleast_1d(_ew.ew(_ew.NEGLOG if type == "cumhaz" else _ew.COMPLEMENT, S.reshape(-1))).reshape(S.shape)
        return NamedMatrix(S, None, time_columns(times))

    @figure(omit=("shade",), which=("frailty", "survival"))
    def plot(self, d, which="frailty", newdata=None, level=0.95, percent=False, grid=False):
        """The estimated frailties of the clusters, or survival curves (cumulative incidence curves for a model of fg()).

        Parameters
        ----------
        which : {"frailty", "survival"}
            "frailty": the posterior mean and interval of every cluster, in increasing order. "survival": the curve of the average cluster
            (frailty 1) and that of a new cluster (marginal).
        newdata : data frame or dict of columns, or None
            For "survival": the first row gives the covariate values; None: typical values (means, most frequent levels) in the first stratum.
        level : float
            Level of the posterior intervals.
        percent : bool
            Probabilities as percentages.
        grid : bool
            Light horizontal lines.
        interval, reference : bool
            The intervals and the line at frailty 1 of "frailty".
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale, yscale
            Limits, ticks and scales of the axes.
        legend : bool or dict
            False: no legend; a dict sets loc, ncol, title, labels, order, lwd, fontsize.
        col, lty, lwd, marker : one value or one for every curve
            Colour, line type, line width and marker.
        alpha, ax, figsize, style
            Opacity, axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        if which == "frailty" and newdata is not None:
            raise InvalidInputError('newdata is used only with which = "survival"')
        return self._plot_clusters(d, level, grid) if which == "frailty" else self._plot_survival(d, newdata, percent, grid)

    def _plot_clusters(self, d, level, grid):
        t = self._clusters(level)
        order = np.argsort(t["frailty"], kind="stable")
        t = Table({k: t[k][order] for k in t.names})
        d.texts(subtitle=f"Estimated frailty of the clusters: posterior mean{f' and {_render.pct(level)} interval' if d.on('interval') else ''}",
                xlab="Frailty (log scale)", ylab=f"Cluster ({self.cluster_var}), ordered")
        d.series(["cluster"])
        ax, = d.panels()
        y = np.arange(1, len(t) + 1)
        if d.scale["x"] is None:
            d.scale["x"] = "log"
        if d.on("interval"):
            d._keep(d.bands, 0, ax.hlines(y, t["lower"], t["upper"], color=d.col[0], linewidth=0.9, alpha=0.5, zorder=1))
        d.reference_line(ax, x=1)
        d.marker[0] = d.marker[0] or "o"
        d.lty[0] = d.o["lty"] and d.lty[0] or "none"
        d.line(ax, 0, t["frailty"], y, zorder=2)
        ax.set_ylim(0, len(t) + 1)
        if d.scale["x"] == "log" and d.ticks["x"] is None:                        # plain numbers instead of powers of ten
            low, high = (_core.reduce(k, np.r_[1.0, t["lower"], t["upper"]] if d.on("interval") else np.r_[1.0, t["frailty"]]) for k in (_core.MIN, _core.MAX))
            marks = [float(f"{m}e{k}") for k in range(-6, 7) for m in (1, 2, 5)]
            marks = [m for m in marks if low <= m <= high]
            if len(marks) > 1:
                d.ticks["x"] = marks, [f"{m:g}" for m in marks]
        if grid:
            ax.grid(axis="x", color="#E6E6E6", linewidth=0.6)
        if d.ticks["y"] is None:
            ax.set_yticks(y if len(t) <= 40 else [], t["cluster"] if len(t) <= 40 else [])
        if d.legend_options is not None and not d.legend_options:
            d.legend_options = None                                               # one kind of point: the axes say what it is
        return t

    def _plot_survival(self, d, newdata, percent, grid):
        f = self._frame
        if newdata is None and self.offset is not None:
            raise InvalidInputError('plot(which="survival") needs newdata for a model with an offset()')
        last = _core.reduce(_core.MAX, self.time)
        times = _core.seq(0, last, 201)[1:]
        if self.base is not None:
            D = self.base._profile()[0] if newdata is None else self.base._design(newdata)
            H = self.base._predict(D.row(0), times, "cumhaz")
        else:
            X = profile(self) if newdata is None else sx_new_x(f, newdata)[0]
            offset, strata = (None if v is None else v[:1] for v in (None if newdata is None else sx_new_offset(f, newdata), sx_new_strata(f, newdata)))
            if strata is not None and newdata is None:
                strata = np.zeros(1, dtype=np.int32)
            H = self._cumhaz(X[:1], times, offset, strata)
        complete_rows(1, H)                                           # the first row is drawn
        average = _survival(H, self.theta, 1)[0]
        new = average if self.boundary else _survival(H, self.theta, 0)[0]
        start, name = 1.0, "Survival probability"
        if self.fg_cause is not None:
            average, new = (_ew.ew(_ew.COMPLEMENT, v) for v in (average, new))
            start, name = 0.0, f"Cumulative incidence of cause {self.fg_cause}"
        sub = "Covariate values given in newdata" if newdata is not None else "Typical covariate values" + (
            "" if self.strata is None else f", stratum {self.strata_levels[0]}")
        names = ["average cluster (frailty 1)", "new cluster (marginal)"]
        d.texts(subtitle=sub, xlab="Time", ylab=name)
        d.series(names)
        ax, = d.panels()
        axes_of_time(d, ax, last, 1.02, percent, grid)
        t = np.r_[0.0, times]
        curves = [np.r_[start, average], np.r_[start, new]]
        for i, s in enumerate(curves):
            d.line(ax, i, t, s, step=self.base is None)
        return Table({"curve": np.repeat(np.array(names, dtype=object), len(t)), "time": np.tile(t, 2), "surv" if self.fg_cause is None else "cif": np.concatenate(curves)})


def _clusters_of(f):
    g = droplevels(as_factor(f.frailty))
    if len(g.levels) < 2:
        raise InvalidInputError("frailty(): at least two clusters are needed")
    return g


def _fit_rows(rows, max_iter, tol, code, C, init):
    """The marginal likelihood of the weighted (start, stop] rows, a dict of their columns; start and weight may be None."""
    m, p = rows["X"].shape
    est, var, info, K = np.empty(p + 1), np.empty((p + 1) ** 2), FitInfo(), np.zeros(1, dtype=np.int32)
    tk, hk, sk, shape, rate = np.empty(m), np.empty(m), np.zeros(m, dtype=np.int32), np.empty(C), np.empty(C)
    data = (m, p, rows["start"], rows["stop"], rows["status"], rows["weight"], rows["X"], rows["offset"], code, C)
    if rows["strata"] is None:
        rc = lib.sc_cox_frailty_ext(*data, init, max_iter, tol, est, var, ctypes.byref(info), K, tk, hk, shape, rate)
    else:
        rc = lib.sc_cox_frailty_strata(*data, rows["strata"], rows["n_strata"], init, max_iter, tol, est, var, ctypes.byref(info), K, tk, hk, sk, shape, rate)
    check(rc, "Fine-Gray model with frailty")
    return est, var, info, int(K[0]), tk, hk, sk, shape, rate


def _fg_fit(rows, n_strata, code, C, max_iter, tol):
    """One Fine-Gray fit with frailty on the rows of an FGRows object: the output of the core and the fit without frailty."""
    more = max(max_iter, 100)
    if rows.scan:                                     # the rows of competing events are never built
        r0 = rows.fit_scan(50, 1e-10)
        init = np.r_[r0["beta"], _ew.ew(_ew.LOG, 0.5)]
        n, p = rows.n, rows.p
        est, var, info, K = np.empty(p + 1), np.empty((p + 1) ** 2), FitInfo(), np.zeros(1, dtype=np.int32)
        tk, hk, shape, rate = np.empty(n), np.empty(n), np.empty(C), np.empty(C)
        check(lib.sc_fg_frailty(n, p, rows.time, rows.status, rows.cause, rows.X, code, C, init, more, tol, est, var, ctypes.byref(info), K, tk, hk, shape, rate),
              "Fine-Gray model with frailty")
        return (est, var, info, int(K[0]), tk, hk, None, shape, rate), r0
    id, start, stop, status, weight = rows.expand(max_iter, tol)
    r0, own = rows.fit(max_iter, tol), lambda v: None if v is None else np.ascontiguousarray(v[id])
    wide = {"start": start, "stop": stop, "status": status, "weight": weight, "X": own(rows.X), "offset": own(rows.offset), "strata": own(rows.strata), "n_strata": n_strata}
    return _fit_rows(wide, more, tol, own(code), C, np.r_[r0["beta"], _ew.ew(_ew.LOG, 0.5)]), r0


def fg_frailty(f, rows, common, variance, given, max_iter, tol, B, seed):
    """fg() with frailty(): the weighted risk set of Katsahian et al. (2006) with a gamma frailty and the marginal likelihood of Klein (1992)."""
    from .finegray import bootstrap_variance, rows_by
    if given and variance not in ("model", "bootstrap"):
        raise InvalidInputError("fg() with frailty(): the standard errors come from the profile likelihood (variance = \"model\", the default) or from a bootstrap of "
                                "the clusters (variance = \"bootstrap\"); other variance forms are not available")
    if f.entry is not None:
        raise InvalidInputError("fg() with frailty(): delayed entry is not available. Simulations with a known truth (60 to 400 clusters) gave estimates of the "
                                "coefficient and of the frailty variance that do not approach the truth as the number of clusters grows, and intervals that cover too "
                                "rarely (the estimator is the same as that of frailtyEM::emfrail, which shows the same behaviour). Use fg() without frailty() and with "
                                "cluster() for delayed entry, or drop the entry times if the subjects were observed from time 0.")
    g, names, n_strata = _clusters_of(f), f.colnames, len(f.strata_levels or ())
    C, p, code, event = len(g.levels), len(names), g.codes.astype(np.int32), (f.status == rows.cause).astype(np.int32)
    if not event.any():
        raise InvalidInputError(f"no subject has the cause {rows.cause}")
    (est, var, info, K, tk, hk, sk, shape, rate), r0 = _fg_fit(rows, n_strata, code, C, max_iter, tol)
    full = NamedMatrix(var.reshape(p + 1, p + 1), [*names, "log(theta)"])
    theta, ll, ll0 = _ew.ew(_ew.EXP, est[p]), info.loglik, info.loglik_init
    boundary = bool(theta < BOUNDARY)
    if boundary:
        beta, V, theta, theta_se, ll = r0["beta"], r0["model"], 0.0, math.nan, ll0
    else:
        beta, V, theta_se = est[:p].copy(), full.values[:p, :p].copy(), _ew.ew(_ew.EXP_SE, est[p], full.values[p, p])
    boot = None
    if variance == "bootstrap":
        if B < 2:
            raise InvalidInputError("B must be at least 2")

        def coef_of(units):
            own = np.repeat(np.arange(len(units), dtype=np.int32), [len(u) for u in units])
            r, s = _fg_fit(rows.at(np.concatenate(units)), n_strata, own, len(units), max_iter, tol)
            return None if not r[2].converged else s["beta"] if _ew.ew(_ew.EXP, r[0][p]) < BOUNDARY else r[0][:p]
        boot = bootstrap_variance(coef_of, rows_by(code, C), B, seed, names)
        V = boot.values
    base = {"time": tk[:K].copy(), "hazard": hk[:K].copy(), **({} if f.strata is None else {"stratum": sk[:K].copy()})}
    return FrailtyFit(**common, status=f.status, weights=rows.weights, coefficients=NamedVector(beta, names), vcov=NamedMatrix(V, names), loglik=float(ll), nevent=int(np.count_nonzero(event)),
                      iterations=info.iterations, converged=bool(info.converged) and (boundary or bool(np.isfinite(np.diag(full.values)).all())), flags=info.flags,
                      kind="cox", theta=float(theta), theta_se=float(theta_se), vcov_full=full, boundary=boundary, loglik0=float(ll0), lrt=_lrt(ll, ll0, boundary),
                      cluster=[str(v) for v in g.levels], cluster_index=code, cluster_var=f.frailty_var[len("frailty("):-1], shape=shape, rate=rate,
                      basehaz=Table(base), loglik_null=r0["info"].loglik_init, fg_cause=rows.cause, vcov_boot=boot)


def _lrt(ll, ll0, boundary):
    stat, p = np.empty(1), np.empty(1)
    check(lib.sc_frailty_lrt(ll, ll0, int(boundary), stat, p), "frailty test")
    return {"statistic": float(stat[0]), "p.value": float(p[0])}


def cox_frailty(f, common, max_iter, tol):
    """The Cox model with a shared gamma frailty: Breslow baseline profiled out, marginal likelihood maximised over the coefficients and log(theta)."""
    from .cox import Rows
    if f.entry is not None:
        raise InvalidInputError("frailty() cannot be combined with delayed entry")
    g = _clusters_of(f)
    C, n, names = len(g.levels), len(f.time), f.colnames
    p = len(names)
    if p < 1 and f.offset is None:
        raise InvalidInputError("at least one covariate or an offset() is needed")
    beta0, V0, info0 = Rows(f.time, f.status, f.X, None, f.strata, None, f.offset, "breslow").fit(50, 1e-10)
    # the marginal likelihood at theta = 0 is that of the Cox model with the Breslow baseline; d: events at every (stratum, time)
    ev = f.status == 1
    key = np.column_stack([np.zeros(np.count_nonzero(ev)) if f.strata is None else f.strata[ev], f.time[ev]])
    d = np.unique(key, axis=0, return_counts=True)[1].astype(np.float64)
    total = _core.reduce(_core.SUM, _ew.ew(_ew.MUL, d, _ew.ew(_ew.LOG, d)))
    ll0 = _ew.ew(_ew.SUB, _ew.ew(_ew.ADD, info0.loglik, total), info0.n_events)
    code, init = g.codes.astype(np.int32), np.r_[beta0, _ew.ew(_ew.LOG, 0.5)]
    est, var, info, K = np.empty(p + 1), np.empty((p + 1) ** 2), FitInfo(), np.zeros(1, dtype=np.int32)
    tk, hk, sk, shape, rate = np.empty(n), np.empty(n), np.zeros(n, dtype=np.int32), np.empty(C), np.empty(C)
    X = np.ascontiguousarray(f.X)
    if f.strata is None:
        rc = lib.sc_cox_frailty(n, p, f.time, f.status, X, f.offset, code, C, init, max_iter, tol, est, var, ctypes.byref(info), K, tk, hk, shape, rate)
    else:
        rc = lib.sc_cox_frailty_strata(n, p, None, f.time, f.status, None, X, f.offset, code, C, f.strata, len(f.strata_levels), init, max_iter, tol, est, var,
                                       ctypes.byref(info), K, tk, hk, sk, shape, rate)
    check(rc, "frailty model")
    full = NamedMatrix(var.reshape(p + 1, p + 1), [*names, "log(theta)"])
    theta, ll = _ew.ew(_ew.EXP, est[p]), info.loglik
    boundary = theta < BOUNDARY
    if boundary:
        beta, V, theta, theta_se, ll = beta0, V0, 0.0, math.nan, ll0
    else:
        beta, V, theta_se = est[:p].copy(), full.values[:p, :p].copy(), _ew.ew(_ew.EXP_SE, est[p], full.values[p, p])
    k = int(K[0])
    base = {"time": tk[:k].copy(), "hazard": hk[:k].copy(), **({} if f.strata is None else {"stratum": sk[:k].copy()})}
    return FrailtyFit(**common, coefficients=NamedVector(beta, names), vcov=NamedMatrix(V, names), loglik=float(ll), n=n, nevent=info0.n_events,
                      iterations=info.iterations, converged=bool(info.converged) and (boundary or bool(np.isfinite(np.diag(full.values)).all())), flags=info.flags,
                      kind="cox", theta=float(theta), theta_se=float(theta_se), vcov_full=full, boundary=bool(boundary), loglik0=float(ll0),
                      lrt=_lrt(ll, ll0, boundary), cluster=[str(v) for v in g.levels], cluster_index=code,
                      cluster_var=f.frailty_var[len("frailty("):-1], shape=shape, rate=rate, basehaz=Table(base), loglik_null=info0.loglik_init)


def par_frailty(f, make, common, init, max_iter, tol):
    """A parametric baseline: the marginal likelihood (Klein 1992) maximised over all parameters and log(theta)."""
    from .parametric import ParFit, par_object
    if f.entry is not None:
        raise InvalidInputError("frailty() cannot be combined with delayed entry")
    if f.time2 is not None:
        raise InvalidInputError("frailty() is not available for interval-censored data")
    if (f.status > 1).any():
        raise InvalidInputError("frailty() needs a 0/1 status")
    g = _clusters_of(f)
    if (f.time <= 0).any():
        raise InvalidInputError("times must be positive for parametric models")
    base, m = make(f.time, f.status)
    D, C, n = m.design, len(g.levels), len(f.time)
    b0 = ParFit(base, m, D, f.time, f.status, max_iter=max_iter, tol=tol)          # without frailty: the start, the test of theta = 0, the fit at the boundary
    P = len(b0.theta)
    start = np.r_[b0.theta, _ew.ew(_ew.LOG, 0.5)] if init is None else np.ascontiguousarray(np.atleast_1d(init), dtype=np.float64)
    if len(start) != P + 1:
        raise InvalidInputError(f"init must have length {P + 1} (the parameters of the model and log(theta))")
    nv, vuse = D.uses()
    code, est, var, info, shape, rate = g.codes.astype(np.int32), np.empty(P + 1), np.empty((P + 1) ** 2), FitInfo(), np.empty(C), np.empty(C)
    check(lib.sc_par_frailty2(n, D.X.shape[1], *base.args(), None, f.time, None, f.status, D.X, m.weights, D.offset, nv, D.V, vuse, code, C, start, max_iter, tol,
                              est, var, ctypes.byref(info), shape, rate), "frailty model")
    full = NamedMatrix(var.reshape(P + 1, P + 1), [*m.names, "log(theta)"])
    theta, ll, ll0 = _ew.ew(_ew.EXP, est[P]), info.loglik, b0.loglik
    boundary = bool(theta < BOUNDARY)
    r = b0
    if boundary:
        theta, theta_se, ll = 0.0, math.nan, ll0
    else:
        r.theta, r.var, theta_se = est[:P].copy(), full.values[:P, :P].copy(), _ew.ew(_ew.EXP_SE, est[P], full.values[P, P])
        r.var_model = r.var
    r.loglik, r.iterations, r.converged, r.flags = ll, info.iterations, bool(info.converged), info.flags
    inner = par_object(common, f, r, m, base, math.nan, f.time, f.status)
    if len(f.strata_levels or ()) < 2:
        common = {**common, "strata": None, "strata_levels": None, "strata_vars": None}
    return FrailtyFit(**common, coefficients=inner.coefficients, vcov=inner.vcov_matrix, loglik=float(ll), n=n, nevent=int(b0.nevent), iterations=info.iterations,
                      converged=bool(info.converged) and (boundary or bool(np.isfinite(np.diag(full.values)).all())), flags=info.flags, time=f.time, status=f.status, weights=inner.weights,
                      kind="parametric", base=inner, theta=float(theta), theta_se=float(theta_se), vcov_full=full, boundary=boundary, loglik0=float(ll0),
                      lrt=_lrt(ll, ll0, boundary), cluster=[str(v) for v in g.levels], cluster_index=code, cluster_var=f.frailty_var[len("frailty("):-1],
                      shape=shape, rate=rate, loglik_null=math.nan)
