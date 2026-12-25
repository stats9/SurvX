"""Hazard functions h(t, x), the marker with known accuracy, and trials with staggered entry, analyses and switching (r/R/simulate_hx.R, simulate_marker.R,
simulate_trial.R). Layout only; every number comes from the core, except the values of the functions of the user."""
import inspect
import math

import numpy as np

from . import _core, _ew
from ._errors import InvalidTypeError, SurvXError, check
from ._lib import lib
from ._rvalues import Factor, as_factor
from ._sim_base import mean_hazard
from ._sim_run import RESERVED, Args, check_names, Out, covariates_of, latent, outcome, same_levels, simulate, subjects
from ._sim_spec import (INF, Draw, cause_list, censoring_groups, censoring_times, columns, distinct, draw_covariates, ew, f7, finite, grid_of, has, is_fixed, is_informative, listed,
                        mechanisms, model_mechanism, number, reference_row, scaled, sig, signif, spaced, stop, truth_rows, vec, whole)
from ._sim_time import Pieces, cause_position
from .metrics import auc_t, brier_score
from .results import Columns, RList, Table


# ---------------------------------------------------------------------------------------------- hazards that are functions of time and covariates
def of_covariates(sp):
    """A user hazard with the covariates as its second argument: h(t, x)."""
    if not isinstance(sp, dict) or sp.get("baseline") != "user" or not callable(sp.get("hazard")):
        return False
    try:
        names = [k for k, p in inspect.signature(sp["hazard"]).parameters.items() if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)]
    except (TypeError, ValueError):
        return False
    return len(names) >= 2 and names[1] == "x"


def hazard_functions(causes):
    items = [causes] if isinstance(causes, dict) and causes.get("baseline") is not None else causes.values() if isinstance(causes, dict) else causes if isinstance(causes, (list, tuple)) else ()
    return any(map(of_covariates, items))


def one_row(x, i):
    """The covariates of a row as the function of the user gets them: numbers and texts by name."""
    return RList((k, v.labels()[i] if isinstance(v, Factor) else v.values[i] if hasattr(v, "values") else float(v[i])) for k, v in x.items())


def rates_of(causes, lab, x, grid):
    """The mean hazards of every row in every interval of the grid (rows x intervals x causes); equal rows are evaluated once."""
    a = np.concatenate([[0.0], grid[:-1]])
    first, place = distinct(x)
    out = np.empty((len(first), len(grid), len(causes)))
    for k, (c, name) in enumerate(zip(causes, lab)):
        f = c["hazard"]
        if not of_covariates(c):
            out[:, :, k] = mean_hazard(f, a, grid, f"cause '{name}'")
            continue
        for r, i in enumerate(first):
            xi = one_row(x, i)
            out[r, :, k] = mean_hazard(lambda t, xi=xi: f(t, xi), a, grid, f"cause '{name}'")
    return np.ascontiguousarray(out[place])


def run_functions(a):
    """The function is evaluated for every distinct row on a stated grid; the hazard is constant in every interval at its mean there (.sim_surv_hx)."""
    causes, lab = cause_list(a.causes)
    K = len(causes)
    for c, name in zip(causes, lab):
        if c.get("baseline") != "user" or not callable(c.get("hazard")):
            stop("with a hazard function h(t, x), every cause needs baseline = \"user\" and 'hazard' (a function of t, or of t and x)")
        extra = [k for k in c if k not in ("baseline", "hazard", "grid")]
        if extra:
            stop(f"cause '{name}': with a hazard function of the covariates only 'baseline', 'hazard' and 'grid' are used; put {listed(extra, quote=True)} into the function")
    grid = np.unique(np.concatenate([grid_of(c.get("grid"), f"cause '{name}'") for c, name in zip(causes, lab)]))
    last, J = float(grid[-1]), len(grid)
    n, data = subjects(a)
    if data is None:
        stop("a hazard function of the covariates needs data or covariates")
    check_names(data, RESERVED)
    if math.isfinite(a.tau) and a.tau > last:
        stop(f"tau may not pass the last time of 'grid' ({f7(last)}): the hazard function is evaluated on the grid only")
    if is_informative(a.censoring):
        stop("cens_informative() needs frailty, which is not offered with a hazard function h(t, x)")
    o = Draw(n)
    rc = lib.sc_sim_pwx(n, J, K, grid, rates_of(causes, lab, data, grid), a.seed, o.time, o.cause)
    if rc == -2:
        stop("the hazards must be finite and not negative at every grid interval")
    check(rc, "simulation from hazard functions")
    o.clat[:], o.tlat = INF, np.where(o.cause > 0, o.time, INF)
    tau, cx, kinds = min(a.tau, last), None, None
    if a.censoring is not None:
        tau, cx, kinds = censoring_times(mechanisms(a.censoring) or [model_mechanism(a.censoring)], data, n, a.seed, tau)
        o.censor(cx)
    o.end(tau)
    truth = RList()
    if a.truth:
        at = truth_rows(a.truth_at if a.truth_at is not None or a.covariates is None else reference_row(a.covariates), data)
        times = a.times
        if times is None:
            end = tau if a.tmax is None else number(a.tmax)
            if end is None or end <= 0:
                stop("tmax must be one positive number")
            times = ew(_ew.MUL, ew(_ew.DIV, np.arange(1.0, 101.0), 100), end)
            times[-1] = end
        times = finite(times)
        if times is None or (times <= 0).any() or (times > last).any():
            stop(f"times must be positive and within the grid (up to {f7(last)})")
        times = np.sort(times)
        nx, m = at.nrow, len(times)
        cif, surv, rmst = np.empty(nx * m * K), np.empty(nx * m), np.empty(nx)
        check(lib.sc_sim_pwx_truth(nx, J, K, grid, rates_of(causes, lab, same_levels(at, data), grid), m, times, tau, cif, surv, rmst), "truth of the simulated data")
        truth = RList(times=times, at=at, cif=cif.reshape(nx, m, K), survival=surv.reshape(nx, m), rmst=rmst, tau_rmst=tau)
    truth["latent"] = latent(o, None, lab)
    origin = f"hazards that are functions of time and covariates, constant on the {J} intervals of a grid up to {f7(last)}"
    return Out(outcome(o.time, o.cause, data, None), truth,
               RList(causes=lab, K=K, n=n, covariates=None if a.covariates is None else list(a.covariates), censoring=cx is not None, mechanisms=kinds, tau=tau, seed=a.seed, baselines=["user"] * K,
                     subdistribution=False, plateau=None, origin=[origin], grid=grid, spec=a.but(causes=dict(zip(lab, causes)))))


# ---------------------------------------------------------------------------------------------- the marker
MEASURES = ("prevalence", "auc", "cindex", "brier", "brier_null", "ipa", "oe", "ici", "e50", "e90", "calibration_intercept", "calibration_slope")


class Marker:
    """A simulated marker with a stated relation to the event, and the true values of the measures of its predicted risks."""

    def __init__(self, a, last):
        g, known = a.marker, ("time", "cause", "noise", "intercept", "slope", "thresholds", "rows")
        of = lambda k: f"marker[\"{k}\"]"
        if not isinstance(g, dict) or not g or set(g) - set(known):
            raise InvalidTypeError(f"marker must be a dict with the elements {listed(known)} (time is required)")
        self.time = number(g.get("time"))
        if self.time is None or self.time <= 0:
            stop(f"{of('time')} (the horizon of the predicted risk) must be one positive number")
        if self.time > a.tau:
            stop(f"{of('time')} must not exceed tau: follow-up ends there, so no measure at a later horizon could be estimated from the data")
        if self.time > last:
            stop(f"{of('time')} must not exceed the last time of the baseline table or grid ({f7(last)})")
        if a.entry is not None:
            stop("marker is not offered with entry: the evaluation measures of the package are defined for samples without truncation, and the observed subjects are a selected part of the population")
        if a.time_covariates is not None or a.measure_times is not None:
            stop("marker is not offered with time_covariates: the marker is a value at time 0 and the true risk would depend on the later history of the covariates")
        causes, lab = cause_list(a.causes)
        if scaled(causes, "discrete"):
            stop("marker is not offered with scale = \"discrete\": the concordance of tied event times needs a convention that the stored truth does not have")
        if a.frailty is not None and not (isinstance(a.frailty, dict) and a.frailty.get("type") == "marginal"):
            stop("marker is not offered with a frailty that multiplies the hazard: the risk of a subject then depends on the unobserved frailty (use frailty[\"type\"] = \"marginal\", where it is "
                 "available, or no frailty)")
        par, names = {}, None
        for k, default in (("noise", 1.0), ("intercept", 0.0), ("slope", 1.0)):
            v = default if g.get(k) is None else g[k]
            own = [str(b) for b in v] if isinstance(v, dict) else getattr(v, "names", None)
            x = finite(list(v.values()) if isinstance(v, dict) else getattr(v, "values", v) if own else v)
            if x is None:
                stop(f"{of(k)} must be finite numbers")
            par[k] = (x, own)
            names = own if names is None else names
        if any(0 < abs(x) < 0.01 or x < 0 for x in par["noise"][0]):
            stop(f"{of('noise')} (standard deviation of the error on the logit scale) must be 0 or at least 0.01")
        if (par["slope"][0] <= 0).any():
            stop(f"{of('slope')} (calibration slope) must be positive")
        size = [len(x) for x, _ in par.values()]
        m = max(size)
        if any(s not in (1, m) for s in size):
            stop(f"{of('noise')}, {of('intercept')} and {of('slope')} must have one value or one per marker")
        if names is None and m > 1:
            stop("several markers need names, for example noise={\"good\": 0.5, \"poor\": 2}")
        self.names = names or ["marker"]
        if len(self.names) != m or len(set(self.names)) < m or not all(self.names) or {"true_risk", "treat all", "treat none"} & set(self.names):
            stop("the names of the markers must be distinct, one per marker, and not \"true_risk\", \"treat all\" or \"treat none\"")
        for k, (x, own) in par.items():
            if own is not None and len(x) > 1:
                if set(own) != set(self.names):
                    stop(f"{of('noise')}, {of('intercept')} and {of('slope')} must use the same names")
                x = x[[own.index(b) for b in self.names]]
            setattr(self, k, np.resize(x, m))
        self.thresholds = _core.seq(0, 0.5, 51) if g.get("thresholds") is None else finite(g["thresholds"])
        if self.thresholds is None or (self.thresholds < 0).any() or (self.thresholds >= 1).any():
            stop(f"{of('thresholds')} must be risk thresholds in [0, 1)")
        self.rows = whole(5000 if g.get("rows") is None else g["rows"])
        if self.rows is None or not 100 <= self.rows <= 20000:
            stop(f"{of('rows')} (covariate rows over which the truth is integrated) must be a whole number from 100 to 20000")
        self.k = cause_position(1 if g.get("cause") is None else g["cause"], lab, of("cause"))
        self.cause = lab[self.k]

    def risk(self, causes, cure, x, times):
        """The true cumulative incidence of the cause for every row at the times, by the truth routine of the generator itself. The quadrature is accurate when the first of the times
        is close to 0 (a hazard such as t^0.3 has an unbounded derivative there), so the times are graded towards 0."""
        end = float(times[-1])
        return simulate(Args(causes=causes, data=x, cure=cure, tau=end, times=times, tmax=end, truth_at=x, seed=1, every=True)).truth["cif"][:, :, self.k]

    def apply(self, out, a):
        s, d = out.settings, out.data
        causes = a.causes if s.get("target") is None else s["target"]["causes"]
        x = covariates_of(d)
        if vec(a.cluster) is not None:
            x = x.without(("cluster",))
        if not x:
            stop("marker needs covariates (covariates or data): without them every subject has the same true risk")
        cols = [k for b in self.names for k in (b, f"{b}_risk")]
        bad = [k for k in cols if k in (*d, "weight", "left", "right")]
        if bad:
            stop(f"the data already use the column name(s) {listed(bad)}; name the markers differently (noise={{name: ...}})")
        near0 = ew(_ew.MUL, ew(_ew.POW, np.full(8, 4.0), -np.arange(8.0, 0.0, -1.0)), self.time)                   # t0 4^-8, ..., t0 / 4
        risk = np.ascontiguousarray(self.risk(causes, a.cure, x, np.append(near0, self.time))[:, 8])
        n = d.nrow
        for j, b in enumerate(self.names):
            score, pred = np.empty(n), np.empty(n)
            check(lib.sc_sim_marker(n, risk, self.noise[j], self.intercept[j], self.slope[j], a.stream(601 + j), score, pred), "draw of the marker")
            d[b], d[f"{b}_risk"] = score, pred
        s["marker"] = RList(names=self.names, time=self.time, noise=self.noise, intercept=self.intercept, slope=self.slope, rows=self.rows, cause=self.cause, code=self.k + 1)
        if not a.truth:
            return
        # the covariate distribution: a large sample from the specifications when they are known, else the rows of the data
        pop = None
        if a.covariates is not None and not is_fixed(a.covariates):
            pop = draw_covariates(a.covariates, a.cor, self.rows, a.stream(599))
            pop = Columns({k: pop[k] for k in x}, self.rows) if all(k in pop for k in x) else None
        drawn = pop is not None
        pop = pop if drawn else x.take(spaced(n, self.rows))
        N, G = pop.nrow, 100
        frac = ew(_ew.DIV, np.arange(1.0, G + 1.0), G)
        grid = ew(_ew.MUL, ew(_ew.MUL, frac, frac), self.time)                              # closer together near time 0; the last one is the horizon
        grid[-1] = self.time
        F, at, thr = np.ascontiguousarray(self.risk(causes, a.cure, pop, grid)), _core.seq(0.01, 0.99, 99), self.thresholds
        who, res = ["true_risk", *self.names], []
        for par in [(0.0, 0.0, 1.0), *zip(self.noise, self.intercept, self.slope)]:
            r = np.empty(12), np.empty(len(at)), np.empty(len(thr)), np.empty(len(thr))
            check(lib.sc_sim_marker_truth(N, G, F, *par, len(thr), thr, len(at), at, *r), "truth of the marker")
            res.append(r)
        word = lambda v, k: np.full(k, v, dtype=object)
        ok = [np.isfinite(r[1]) for r in res]
        out.truth["marker"] = RList(
            time=self.time, cause=self.cause, rows=N, rows_drawn=drawn,
            summary=Table({"marker": np.array(who, dtype=object), **{k: np.array([r[0][i] for r in res]) for i, k in enumerate(MEASURES)}}),
            calibration=Table({"marker": np.concatenate([word(b, np.count_nonzero(k)) for b, k in zip(who, ok)]), "predicted": np.concatenate([at[k] for k in ok]),
                               "observed": np.concatenate([r[1][k] for r, k in zip(res, ok)])}),
            net_benefit=Table({"model": np.concatenate([word(b, len(thr)) for b in (*who, "treat all", "treat none")]), "threshold": np.tile(thr, len(who) + 2),
                               "net_benefit": np.concatenate([*(r[2] for r in res), res[0][3], np.zeros(len(thr))])}),
            true_risk=risk)


def marker_line(m):
    if m is None:
        return []
    return [f"Marker(s) of the risk of '{m['cause']}' by time {sig(m['time'])}: " + "; ".join(
        f"{b} (noise {sig(u)}, intercept {sig(v)}, slope {sig(w)}; columns {b}, {b}_risk)" for b, u, v, w in zip(m["names"], m["noise"], m["intercept"], m["slope"]))]


def marker_table(out):
    """The true values, and the AUC and Brier score estimated from the sample by auc_t() and brier_score()."""
    tm, s, d = out.truth.get("marker"), out.settings.get("marker"), out.data
    tb = tm["summary"]
    show = {"marker": tb["marker"], **{k: signif(tb[c]) for k, c in (("AUC", "auc"), ("C", "cindex"), ("Brier", "brier"), ("IPA", "ipa"), ("OE", "oe"), ("ICI", "ici"),
                                                                     ("intercept", "calibration_intercept"), ("slope", "calibration_slope"))}}
    if out.settings.get("interval") is None:
        def est(f, p):
            try:
                return float(np.asarray(f(d["time"], d["status"], p, s["time"], cause=s["code"])).reshape(-1)[0])
            except SurvXError:
                return math.nan
        pred = [tm["true_risk"] if b == "true_risk" else d[f"{b}_risk"] for b in tb["marker"]]
        show["AUC_sample"] = signif([est(auc_t, p) for p in pred])
        show["Brier_sample"] = signif([est(brier_score, p) for p in pred])
    return Table(show)


# ---------------------------------------------------------------------------------------------- trials
class Trial:
    """The design of a simulated trial, made by sim_trial()."""

    def __init__(self, **values):
        self.__dict__.update(values)

    def __repr__(self):
        return "sim_trial(" + ", ".join(f"{k}={v!r}" for k, v in self.__dict__.items() if v is not None) + ")"


class TrialRun:
    """One trial: the entry times, the events of the ordinary generator, switching, the analyses and the data of the last one."""

    def __init__(self, a, disc):
        self.trial = t = a.trial
        if not isinstance(t, Trial):
            raise InvalidTypeError("trial must be made by sim_trial()")
        if any(v is not None for v in (a.entry, a.interval, a.round, a.target, a.time_covariates, a.separable)) or disc or math.isfinite(a.tau):
            stop("trial is not offered with entry, interval, round, target, time_covariates, separable, tau or discrete time: the trial sets entry (accrual) and the end of follow-up (the analyses)")
        size = finite(a.cluster) if a.cluster is not None and not isinstance(a.cluster, str) else None
        n = whole(a.n) if a.n is not None else columns(a.data).nrow if a.data is not None else whole(size[0] * size[1]) if size is not None and len(size) == 2 else None
        if n is None:
            stop("give n (one positive whole number, at most 1e8) or data")
        self._enter(n, a)
        self.switching = t.noncompliance > 0 or t.dropin > 0

    def _enter(self, n, a):
        g, follow = self.trial.accrual, self.trial.followup
        if callable(g):
            e = finite(g(n))
            if e is None or len(e) != n or (e < 0).any():
                stop(f"accrual (function): it must return {n} non-negative entry times")
            self.entry, self.end, self.text = e, ew(_ew.ADD, _core.reduce(_core.MAX, e), follow), "entry times from a function"
        elif not isinstance(g, dict) and g == 0:
            self.entry, self.end, self.text = np.zeros(n), follow, "all subjects enter at time 0"
        else:
            cut, rate = (g["cut"], g["rate"]) if isinstance(g, dict) else (np.array([0.0, g]), np.ones(1))
            self.entry = np.empty(n)
            check(lib.sc_trial_accrual(n, len(rate), cut, rate, a.stream(30001), self.entry), "entry times of the trial")
            self.end, self.text = ew(_ew.ADD, cut[-1], follow), f"{'piecewise uniform' if isinstance(g, dict) else 'uniform'} entry over {f7(cut[-1])}"

    def args(self, a):
        """The arguments of the generator: follow-up to the study end; under switching the censoring is applied afterwards."""
        return a.but(tau=float(self.end), **(dict(censoring=None, censoring_strata=None) if self.switching else {}))

    def apply(self, out, a):
        t, lab = self.trial, out.settings["causes"]
        if self.switching:
            self.switch(out, a)
        d, k = out.data, None if t.count is None else cause_position(t.count, lab, "count") + 1
        looks = self.looks(d["time"], d["status"], k)
        out.data = cut_at(Columns({"accrual": self.entry, **d}, d.nrow), float(looks["calendar"][-1]))
        out.settings.update(n=out.data.nrow, tau=INF, trial=RList(looks=looks, end=float(self.end), accrual=self.text, followup=t.followup, planned=len(self.entry), noncompliance=t.noncompliance,
                                                                  dropin=t.dropin, treatment=t.treatment, count=None if k is None else lab[k - 1]))

    def looks(self, time, status, k):
        """The calendar time, events, subjects entered and information fraction of every analysis."""
        t, end = self.trial, float(self.end)
        cal, target = t.calendar, t.events
        if cal is None and target is None:
            cal = np.array([end])
        if cal is not None and (cal > end).any():
            stop(f"calendar has an analysis after the end of the study (accrual + followup = {f7(end)})")
        size = len(cal if target is None else target)
        counted = ((status > 0) if k is None else (status == k)).astype(np.int32)
        when, events, enrolled, reached = np.empty(size), *(np.empty(size, dtype=np.int32) for _ in range(3))
        check(lib.sc_trial_looks(len(time), self.entry, time, counted, 0 if target is None else size, np.zeros(1) if target is None else target, 0 if cal is None else size,
                                 np.zeros(1) if cal is None else cal, end, when, events, enrolled, reached), "analyses of the trial")
        out = {"look": np.arange(1, size + 1), "calendar": when, "enrolled": enrolled, "events": events, "information": ew(_ew.DIV, events.astype(np.float64), float(events[-1]))}
        if target is not None:
            out.update(target=target, reached=reached == 1)
        return Table(out)

    def switch(self, out, a):
        """The events under switching between the arms, and the truth under switching at the rows of truth_at (intention to treat)."""
        t, s, end = self.trial, out.settings, float(self.end)
        causes, lab = cause_list(a.causes)
        if a.cure is not None or a.frailty is not None:
            stop("switching between arms (noncompliance, dropin) is not offered with cure or frailty")
        if has(causes, "tt", "strata") or scaled(causes, "cif", "cif_conditional", "subdistribution", "discrete"):
            stop("switching between arms needs cause-specific hazards without 'tt' and 'strata': a subject who changes arm takes the other hazard from that time on")
        d, K = out.data, len(lab)
        x = d.without(("time", "status", "cluster"))
        if t.treatment not in x:
            stop(f"treatment = \"{t.treatment}\" is not a covariate of the data")
        g = as_factor(x[t.treatment])
        used = np.unique(g.codes)
        if len(used) != 2:
            stop(f"treatment must take exactly two values in the data (it takes {len(used)}); the second is the experimental arm")
        row = [int(np.flatnonzero(g.codes == k)[0]) for k in used]
        values = Columns({t.treatment: x[t.treatment]}).take(row)

        def arms(z):
            second = as_factor(z[t.treatment]).labels() == g.levels[used[1]]
            y = Columns({**z, t.treatment: values.take(np.where(second, 0, 1))[t.treatment]}, z.nrow)
            q0, q1 = Pieces(causes, lab, z, None), Pieces(causes, lab, y, None)
            return *q0.args(), np.ascontiguousarray(q1.X.values), np.where(second, t.noncompliance, t.dropin).astype(np.float64)

        n, o = d.nrow, Draw(d.nrow)
        moved = np.empty(n)
        check(lib.sc_sim_switch(*arms(x), a.stream(30002), o.time, o.cause, moved), "simulation with switching between arms")
        o.clat[:] = INF
        o.end(end)
        if a.censoring is not None:
            tau, cx, kinds = censoring_groups(a.censoring, a.censoring_strata, x, n, a.seed, end) if a.censoring_strata is not None else censoring_times(
                mechanisms(a.censoring) or [model_mechanism(a.censoring)], x, n, a.seed, end)
            o.censor(cx).end(tau)
            s["mechanisms"], s["censoring"] = kinds, True
        d["time"], d["status"] = o.time, o.cause.astype(np.int64)
        d["switch_time"] = np.where(moved < o.time, moved, np.nan)
        tr = out.truth
        if tr.get("times") is None:
            return
        at = tr["at"]
        if t.treatment not in at:
            stop(f"truth_at must give the treatment covariate '{t.treatment}'")
        nx, times = at.nrow, tr["times"]
        m = len(times)
        cif, surv, rmst = np.empty(nx * m * K), np.empty(nx * m), np.empty(nx)
        check(lib.sc_sim_switch_truth(*arms(same_levels(at, x)), m, times, end, tr["tau_rmst"], cif, surv, rmst), "truth under switching between arms")
        tr.update(cif=cif.reshape(nx, m, K), survival=surv.reshape(nx, m), rmst=rmst, switching="intention to treat: cumulative incidence and survival by assigned arm, including noncompliance and "
                                                                                              "drop-in")
        tr.pop("population", None)                           # an average over covariates without switching would not be the truth of these data


def cut_at(d, c):
    """The data of the analysis at calendar time c: the subjects entered, with the follow-up they have then."""
    n = d.nrow
    time, status = np.empty(n), np.empty(n, dtype=np.int32)
    check(lib.sc_trial_cut(n, d["accrual"], d["time"], d["status"].astype(np.int32), c, time, status), "data of an analysis")
    new = Columns({**d, "time": time, "status": status.astype(np.int64)}, n)
    if "switch_time" in d:
        new["switch_time"] = np.where(d["switch_time"] > time, np.nan, d["switch_time"])
    return new.take(~np.isnan(time))


def trial_lines(t):
    if t is None:
        return []
    lk = t["looks"]
    out = [f"Trial: {t['accrual']}, follow-up {f7(t['followup'])} after it (study end {sig(t['end'])}); data of the analysis at calendar time {sig(lk['calendar'][-1])} ({lk['enrolled'][-1]} of "
           f"{t['planned']} subjects entered)",
           "Analyses (calendar time: events" + (f" of '{t['count']}'" if t.get("count") is not None else "") + "): "
           + "; ".join(f"{c}: {e}" for c, e in zip(_shown(lk["calendar"]), lk["events"]))
           + (f"; {np.count_nonzero(~lk['reached'])} event target(s) not reached by the study end" if "reached" in lk and not lk["reached"].all() else "")]
    if t["noncompliance"] > 0 or t["dropin"] > 0:
        out.append(f"Switching on '{t['treatment']}': noncompliance rate {f7(t['noncompliance'])}, drop-in rate {f7(t['dropin'])}; the stored truth is that of the assigned arm (intention to treat)")
    return out


def _shown(v):
    from . import _format as fmt
    return fmt.format_real(np.atleast_1d(signif(v, 4)), trim=True)
