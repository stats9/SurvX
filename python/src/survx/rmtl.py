"""rmtl() and rmtl_test(): restricted mean time lost to a cause with competing risks (r/R/zzc-rmtl.R)."""
import math

import numpy as np

from . import _core, _ew, _render
from ._args import public
from ._errors import InvalidInputError, NoEventsError, check, warn
from ._formula import sx_groups
from ._lib import lib
from ._plot._curves import percent_text
from ._plot._figure import figure
from ._result import Result
from ._validate import whole
from .methods import upper_quantile
from .nonparametric import MIN_RISK, VARIANCES, _call_text, _Draws, _record
from .results import FitSummary, NamedMatrix, NamedVector, SurvXTest, Table

FEW = 12                             # up to this number of horizons the figure shows points with bars, above it a curve with a band


def _horizons(tau):
    ok = not isinstance(tau, (str, bytes, bool, dict)) and tau is not None
    try:
        v = np.atleast_1d(np.asarray(tau, dtype=np.float64)) if ok else np.empty(0)
    except (TypeError, ValueError):
        v = np.empty(0)
    if v.ndim != 1 or not len(v) or not np.isfinite(v).all() or (v <= 0).any():
        raise InvalidInputError("tau must be one or several positive finite numbers")
    return np.unique(v)


def _max_abs(cov, se, B, seed, level, observed):
    """The critical value of max |Z|, Z normal with the correlation of the estimates, and the simulated p-value of `observed`."""
    p = len(se)
    if np.isnan(se).any() or not (se > 0).all():
        raise InvalidInputError("a standard error is zero or missing at some horizon (no event of the cause up to it?): simultaneous inference needs positive standard errors")
    if B < 100:
        raise InvalidInputError("B must be a whole number >= 100")
    corr = _ew.ew(_ew.DIV, cov.reshape(-1), _ew.ew(_ew.MUL, np.tile(se, p), np.repeat(se, p)))
    crit, pv = np.zeros(1), np.zeros(1)
    rc = lib.sc_mvn_maxabs(p, corr, B, seed, level, observed, crit, pv)
    if rc == -4:
        raise InvalidInputError("the estimated covariance of the areas at the horizons is not a valid covariance matrix (not positive semi-definite)")
    check(rc, "rmtl")
    return float(crit[0]), float(pv[0])


def _root_sum(a, b):
    """sqrt(a^2 + b^2) of the core."""
    return _ew.ew(_ew.SQRT, _ew.ew(_ew.ADD, _ew.ew(_ew.MUL, a, a), _ew.ew(_ew.MUL, b, b)))


class RMTLFit(Result):
    """The result of :func:`rmtl`. Attributes: ``estimates`` (a table: group, tau, rmtl, se, lower, upper), ``contrasts`` (for several groups a table with
    the difference and the ratio against the first group, their standard errors, limits and p-values; otherwise None), ``tau``, ``cause``, ``K``, ``level``,
    ``variance``, ``counts``, ``covariance`` (a dict with one matrix per group: the covariance of the areas between the horizons), ``band`` and
    ``critical`` (the critical value of the intervals of every group)."""
    _r_class = "RMTLFit"
    _slots = ("settings", "model_call", "estimates", "contrasts", "tau", "cause", "K", "level", "variance", "counts", "covariance", "band", "critical")

    def _undefined_text(self, generic):
        if generic == "predict":
            return "predict() is not defined for the result of rmtl(); use summary(), to_frame() and plot()"
        if generic == "simulate":
            return "simulate() is not defined for the result of rmtl(), which is not a model of the event times; use simulate() of a fitted model or sim_surv()"
        return (f"{generic}() is not defined for the result of rmtl(), which is an estimator or a table and not a regression model; "
                "use summary(), to_frame() and plot()")

    def _method_keys(self):
        from ._references import TOPICS
        return TOPICS["rmtl"]

    def _lines(self):
        e, tau = self.estimates, lambda t: _render.trimmed(t["tau"])
        columns = {"group": e["group"], "tau": tau(e), "RMTL": _render.num(e["rmtl"]), "se": _render.num(e["se"]), "CI": _render.ci_text(e["lower"], e["upper"], 3)}
        if len(self.counts) == 1:
            del columns["group"]
        out = [f"Restricted mean time lost to cause {self.cause} (area under the Aalen-Johansen cumulative incidence), {_render.pct(self.level)} confidence intervals",
               *(["Simultaneous (max-|z|) bands over the horizons within each group"] if self.band == "simultaneous" else []), "", *_render.table_lines(columns)]
        k = self.contrasts
        if k is not None:
            out += ["", "Contrasts with the first group (difference of the areas, ratio of the areas):", *_render.table_lines({
                "group": [f"{a} vs {b}" for a, b in zip(k["group"], k["reference"])], "tau": tau(k), "difference": _render.num(k["difference"]),
                "CI": _render.ci_text(k["lower_difference"], k["upper_difference"], 3), "p": _render.pval(k["p_difference"]), "ratio": _render.num(k["ratio"]),
                "ratio_CI": _render.ci_text(k["lower_ratio"], k["upper_ratio"], 3)})]
        return out

    def __repr__(self):
        return "\n".join([*self._lines(), "", *_render.method_lines(self._method_keys())])

    @public()
    def summary(self):
        """The printed tables, with the tables behind them in ``tables`` (estimates and, for several groups, contrasts)."""
        tables = {"estimates": self.estimates, **({} if self.contrasts is None else {"contrasts": self.contrasts})}
        return FitSummary(model_call=self.model_call, coefficients=None, tables=tables, text=self._lines())

    def to_frame(self):
        """The estimates as a pandas data frame; the contrasts are ``fit.contrasts.to_frame()``."""
        return self.estimates.to_frame()

    def vcov(self):
        """The covariance matrix of the estimates: one block per group over its horizons, zero between the groups."""
        e = self.estimates
        names = [f"{g}, tau = {t}" for g, t in zip(e["group"], _render.trimmed(e["tau"]))]
        out = np.zeros((len(e), len(e)))
        for g, cov in self.covariance.items():
            at = np.flatnonzero(e["group"] == g)
            out[np.ix_(at, at)] = cov.values                 # the horizons of a group are in increasing order in both
        return NamedMatrix(out, names)

    @figure(omit=("reference", "shade"))
    def plot(self, d, labels=None):
        """The restricted mean time lost by horizon, one curve per group.

        Up to 12 horizons are drawn as points with bars (the groups side by side), more as a curve with a shaded band.

        Parameters
        ----------
        labels : dict, list of str or None
            Names of the groups.
        interval : bool
            The confidence intervals.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        from ._plot._curves import group_names
        e, groups = self.estimates, list(self.covariance)
        names, few = group_names(labels, groups), len(self.tau) <= FEW
        d.texts(xlab="Horizon tau", ylab=f"Restricted mean time lost to cause {self.cause}",
                subtitle=f"Restricted mean time lost to cause {self.cause} by horizon" + (f", {percent_text(self.level)} {self.band} intervals" if d.on("interval") else ""))
        d.series(names)
        ax, = d.panels()
        for i, g in enumerate(groups):
            own = np.flatnonzero(e["group"] == g)
            t, m, lower, upper = (e[k][own] for k in ("tau", "rmtl", "lower", "upper"))
            if few:
                d.intervals(ax, i, t, m, lower, upper)
            else:
                d.band(ax, i, t, lower, upper)
                d.line(ax, i, t, m)
        shown = np.concatenate([e["rmtl"], *([e["lower"], e["upper"]] if d.on("interval") else [])])
        low, high = _core.reduce(_core.MIN, np.r_[0.0, shown], na_rm=True), _core.reduce(_core.MAX, shown, na_rm=True)
        ax.set_ylim(low * 1.06, high * 1.06 if high > 0 else 1.0)
        if few:
            ax.set_xticks(self.tau, _render.trimmed(self.tau))
            pad = 0.08 * (self.tau[-1] - self.tau[0]) if len(self.tau) > 1 else 0.5 * self.tau[0]
            ax.set_xlim(self.tau[0] - pad, self.tau[-1] + pad)
        return e


@public(variance=VARIANCES, band=("pointwise", "simultaneous"), scale=("identity", "log"))
def rmtl(formula, data, tau, cause=1, level=0.95, variance="greenwood", band="pointwise", scale="identity", B=10000, rng=None):
    """Restricted mean time lost to a cause with competing risks: the expected time, out of the first ``tau``, that a subject loses to the cause.

    It is the area under the Aalen-Johansen cumulative incidence of the cause up to ``tau`` (Andersen 2013), for every group, with the difference and the
    ratio of each group against the first. No proportional hazards are assumed and the effect is in units of time.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ group"``, or ``~ 1`` for one group; status 0 is censored, 1, 2, ... the cause. ``Event(time, status, entry)`` gives
        delayed entry.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing time, status or group are removed.
    tau : float or list of float
        One or several horizons, chosen before looking at the results and not beyond the follow-up: after the last observed time the curve is
        extended with its last value.
    cause : int
        The cause whose time lost is estimated; the others are competing events.
    level : float
        Confidence level.
    variance : {"greenwood", "aalen", "ij"}
        The form of the variance of the hazard increments, as in :func:`aj`.
    band : {"pointwise", "simultaneous"}
        With several horizons "simultaneous" gives, within each group, intervals that hold jointly over all horizons (Hothorn, Bretz and Westfall 2008).
    scale : {"identity", "log"}
        Limits estimate -+ c se, or estimate * exp(-+ c se / estimate): always positive and with better coverage in small samples.
    B : int
        Simulated normal vectors for the simultaneous critical value, at least 100.
    rng : int or numpy.random.Generator
        Required with ``band="simultaneous"`` and several horizons. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.

    Returns
    -------
    RMTLFit
        With ``summary()``, ``plot()``, ``vcov()`` and ``to_frame()``.

    Notes
    -----
    The standard error is the delta method applied to the integral of the cumulative incidence (Andersen et al. 1993, section IV.4). The times lost to
    all causes and the restricted mean survival time add up to ``tau``. Sources: ``sx_references("rmtl")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"time": r.exponential(5, 200), "status": r.integers(0, 3, 200), "arm": np.repeat(["A", "B"], 100)}
    >>> fit = survx.rmtl("Event(time, status) ~ arm", data, tau=[3, 5])
    >>> fit.estimates["group"].tolist(), fit.contrasts["tau"].tolist()
    (['A', 'B', 'A', 'B'], [3.0, 5.0])
    """
    given, tau, B = tau, _horizons(tau), int(B)
    if not isinstance(level, (int, float, np.number)) or isinstance(level, bool) or not 0 < level < 1:
        raise InvalidInputError("level must be a single number in (0, 1)")
    k = whole(cause, "cause", 1)
    args = {"tau": given, "cause": k, "level": level, "variance": variance, "band": band, "scale": scale, "B": B, "rng": None}
    f = sx_groups(formula, data, what="rmtl()", entry_ok=True)
    K = int(f.status[np.argmax(f.status)])
    if K < 1:
        raise NoEventsError("no events")
    if k > K:
        raise InvalidInputError(f"cause {k} does not occur in the data (largest status: {K})")
    names, G, nt, level, draws = [str(g) for g in f.group.levels], len(f.group.levels), len(tau), float(level), _Draws(rng)
    mean, se, covs = np.empty((G, nt)), np.empty((G, nt)), {}
    counts = {"group": np.array(names, dtype=object), "n": np.empty(G, dtype=np.int64)}
    counts.update({"censored" if j == 0 else f"cause.{j}": np.empty(G, dtype=np.int64) for j in range(K + 1)})
    for g, name in enumerate(names):
        own = f.group.codes == g
        t, s, entry = f.time[own], f.status[own], None if f.entry is None else f.entry[own]
        cov = np.empty(nt * nt)
        check(lib.sc_rmtl(len(t), entry, t, s, K, k, VARIANCES.index(variance), nt, tau, mean[g], se[g], cov), "rmtl")
        covs[name] = NamedMatrix(cov.reshape(nt, nt), _render.trimmed(tau))
        if entry is not None and (s > 0).any():                  # a tiny risk set at the first event time makes the area unstable
            first = np.array([_core.reduce(_core.MIN, t[s > 0])])
            y = _ew.ew(_ew.SUB, _core.n_at_risk(t, first), _core.n_at_risk(entry, first))[0]
            if y < MIN_RISK:
                warn(f"delayed entry: only {y:.0f} subject(s) at risk at the first event time{f' in group {name}' if G > 1 else ''}"
                              "; the area under the curve is unstable (consider a later start with a landmark)")
        counts["n"][g] = len(t)
        for j in range(K + 1):
            counts["censored" if j == 0 else f"cause.{j}"][g] = np.count_nonzero(s == j)
    zq = upper_quantile(level)
    m, s = mean.T.reshape(-1), se.T.reshape(-1)
    w = _core.wald(m, s, zq)
    lower, upper = w["lower"], w["upper"]
    if scale == "log":
        w = _core.wald(_ew.ew(_ew.LOG, m), _ew.ew(_ew.DIV, s, m), zq, True)
        lower, upper = w["exp_lower"], w["exp_upper"]
    critical, simultaneous = np.full(G, zq), band == "simultaneous" and nt > 1
    group = np.array(names * nt, dtype=object)
    if simultaneous:
        for g, name in enumerate(names):
            critical[g] = _max_abs(covs[name].values, se[g], B, draws.stream(g), level, math.nan)[0]
            own = np.arange(g, G * nt, G)
            if scale == "log":
                q = _ew.ew(_ew.MUL, _ew.ew(_ew.DIV, s[own], m[own]), critical[g])
                lower[own], upper[own] = (_ew.ew(_ew.MUL, m[own], _ew.ew(_ew.EXP, v)) for v in (_ew.ew(_ew.NEG, q), q))
            else:
                q = _ew.ew(_ew.MUL, s[own], critical[g])
                lower[own], upper[own] = _ew.ew(_ew.SUB, m[own], q), _ew.ew(_ew.ADD, m[own], q)
    contrasts = None
    if G > 1:
        m1, s1 = mean[1:].T.reshape(-1), se[1:].T.reshape(-1)
        m0, s0 = np.repeat(mean[0], G - 1), np.repeat(se[0], G - 1)
        dif, dse = _ew.ew(_ew.SUB, m1, m0), _root_sum(s1, s0)
        lse = _root_sum(_ew.ew(_ew.DIV, s1, m1), _ew.ew(_ew.DIV, s0, m0))
        a, r = _core.wald(dif, dse, zq), _core.wald(_ew.ew(_ew.LOG, _ew.ew(_ew.DIV, m1, m0)), lse, zq, True)
        contrasts = Table({"group": np.array(names[1:] * nt, dtype=object), "reference": np.array([names[0]] * len(dif), dtype=object), "tau": np.repeat(tau, G - 1),
                           "difference": dif, "se_difference": dse, "lower_difference": a["lower"], "upper_difference": a["upper"], "p_difference": a["p"],
                           "ratio": r["exp_estimate"], "lower_ratio": r["exp_lower"], "upper_ratio": r["exp_upper"], "p_ratio": r["p"]})
    record = _record("rmtl", formula, {**args, "tau": tau}, draws)
    defaults = {"cause": 1, "level": 0.95, "variance": "greenwood", "band": "pointwise", "scale": "identity", "B": 10000, "tau": None}
    return RMTLFit(settings=record, _record=record, model_call=_call_text("rmtl", formula, args, defaults),
                   estimates=Table({"group": group, "tau": np.repeat(tau, G), "rmtl": m, "se": s, "lower": lower, "upper": upper}), contrasts=contrasts,
                   tau=tau, cause=k, K=K, level=level, variance=variance, counts=Table(counts), covariance=covs,
                   band="simultaneous" if simultaneous else "pointwise", critical=NamedVector(critical, names))


@public(variance=VARIANCES)
def rmtl_test(formula, data, tau, cause=1, level=0.95, variance="greenwood", B=10000, rng=None):
    """Test of equal restricted mean time lost to a cause in two groups.

    With one horizon a Wald test of the difference; with several the joint chi-square test of no difference at any of them, and the max-|z| test, which
    also says at which horizons the groups differ (Hothorn, Bretz and Westfall 2008).

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ group"`` with exactly two groups; ``Event(time, status, entry)`` gives delayed entry.
    data, tau, cause, level, variance
        As for :func:`rmtl`.
    B : int
        Simulated normal vectors for the max-|z| test, at least 100.
    rng : int or numpy.random.Generator
        Required with several horizons. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.

    Returns
    -------
    SurvXTest
        method, cause, tau, estimate, difference (second group minus first), se, statistic, p.value, conf.int and level; with several horizons also by_tau (a
        table), df and max_z (statistic, p.value, critical, B, lower, upper: simultaneous limits of the differences).

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"time": r.exponential(5, 200), "status": r.integers(0, 3, 200), "arm": np.repeat(["A", "B"], 100)}
    >>> test = survx.rmtl_test("Event(time, status) ~ arm", data, tau=5)
    >>> 0 < test.p_value <= 1
    True
    """
    if np.size(tau) > 1 and B < 100:
        raise InvalidInputError("B must be a whole number >= 100: with several values of tau the p-value of the largest difference is simulated")
    given, B, draws = tau, int(B), _Draws(rng)
    fit = rmtl(formula, data, tau=tau, cause=cause, level=level, variance=variance)
    k = fit.contrasts
    if len(fit.counts) != 2:
        raise InvalidInputError("rmtl_test() needs exactly two groups")
    e, nt = fit.estimates, len(fit.tau)
    dif, se = k["difference"], k["se_difference"]
    z = _ew.ew(_ew.DIV, dif, se)
    first_or_all = (lambda v: float(v[0])) if nt == 1 else (lambda v: v)
    limits = np.array([k["lower_difference"], k["upper_difference"]])
    out = {"method": "Wald test of the difference of restricted mean times lost", "cause": fit.cause, "tau": first_or_all(fit.tau),
           "estimate": NamedVector(e["rmtl"], [f"{g}, tau = {t}" for g, t in zip(e["group"], _render.trimmed(e["tau"]))]), "difference": first_or_all(dif),
           "se": first_or_all(se), "statistic": first_or_all(z), "p.value": first_or_all(k["p_difference"]), "conf.int": limits[:, 0] if nt == 1 else limits, "level": fit.level}
    if nt > 1:
        first, second = fit.covariance.values()                  # independent groups: the covariance of the differences is the sum of the two
        cov = _ew.ew(_ew.ADD, second.values.reshape(-1), first.values.reshape(-1))
        stat, p = np.zeros(1), np.zeros(1)
        rc = lib.sc_wald_quadratic(nt, dif, cov, stat, p)
        if rc == -4:
            raise InvalidInputError("the covariance matrix of the differences at the horizons is singular (horizons too close, or no events between them): use fewer horizons")
        check(rc, "rmtl_test")
        out["by_tau"] = Table({"tau": k["tau"], "difference": dif, "se": se, "z": z, "p.value": k["p_difference"], "lower": limits[0], "upper": limits[1]})
        out.update({"statistic": float(stat[0]), "df": nt, "p.value": float(p[0]),
                    "method": "Joint Wald test (chi-square) of equal restricted mean times lost at several horizons"})
        largest = _core.reduce(_core.MAXABS, z)
        crit, pmax = _max_abs(cov, se, B, draws.stream(0), fit.level, largest)
        q = _ew.ew(_ew.MUL, se, crit)
        out["max_z"] = {"statistic": largest, "p.value": pmax, "critical": crit, "B": B, "lower": _ew.ew(_ew.SUB, dif, q), "upper": _ew.ew(_ew.ADD, dif, q)}
    result = SurvXTest(out)
    result._record = _record("rmtl_test", formula, {"tau": given, "cause": fit.cause, "level": level, "variance": variance, "B": B, "rng": None}, draws)
    return result
