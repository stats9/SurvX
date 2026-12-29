"""Competing events in discrete time, covariates that change over follow-up, and the truth of separable effects (r/R/simulate_sep.R, simulate_tv.R, simulate_tvc.R).

Layout only: the design matrices of every interval are built here; every draw, hazard and sum comes from the core. The data structure and the temporal order within an
interval (censoring, competing event, event of interest, covariates) are those of Stensrud et al. (2021), sec. 2 and 6.3; the truth is the g-formula (19) of the same
article, evaluated by Monte Carlo over covariate histories.
"""
import math

import numpy as np

from . import _core, _ew
from ._design import increasing
from ._errors import InvalidTypeError, check
from ._lib import lib
from ._rvalues import Char, as_factor, level_text
from ._sim_run import Out, latent, outcome, same_levels
from ._sim_spec import (INF, Draw, Mat, Pack, Population, TermPack, aligned, all_columns, binary_logit, cause_list, columns, design, distinct, empty, ew, f7, finite, formula_columns, formula_vars, has,
                        join, listed, matrix, multiplied, number, one_sided, population_rows, scale_of, scaled, show_times, sig, spaced, spec, stop, time_effects, truth_rows, truth_times, unknown)
from .results import Columns, RList, Table
from .separable_effects import _tables

ARMS = ((0, 0), (0, 1), (1, 0), (1, 1))                      # (a_Y, a_D): row 2 a_Y + a_D, as the estimates of separable_effects()
OUTCOME = ("id", "start", "stop", "status", "k")
SPEC = ("scale", "breaks", "intercept", "formula", "coef")


def check_discrete(a):
    """The discrete scale allows the options that have a meaning for it; the others stop before anything is drawn."""
    causes = list(a.causes.values()) if isinstance(a.causes, dict) else list(a.causes) if isinstance(a.causes, (list, tuple)) else []
    disc = [isinstance(c, dict) and scale_of(c) == "discrete" for c in causes]
    if not any(disc) and not (isinstance(a.causes, dict) and scale_of(a.causes) == "discrete"):
        return
    if len(causes) != 2 or not all(disc):
        stop("scale = \"discrete\" is given to exactly two causes: the first is the event of interest, the second the competing event")
    for k, why in (("entry", "an entry inside an interval has no place in the discrete model"), ("round", "the times are already the ends of the intervals"),
                   ("interval", "the times are already grouped into the intervals of 'breaks'"), ("cluster", "no source defines clusters for these discrete hazards"),
                   ("frailty", "a multiplicative frailty is not defined for logistic discrete hazards"), ("cure", "cure needs one cause")):
        if getattr(a, k) is not None:
            stop(f"{k} is not offered with scale = \"discrete\": {why}")


# ---------------------------------------------------------------------------------------------- the hazards of discrete time
def discrete_columns(f, data, n, what):
    if f is None:
        return empty(n)
    if one_sided(f) is None:
        stop(f"{what}: 'formula' must be one-sided, for example \"~ trt + age\"")
    if data is None:
        stop(f"{what}: 'formula' needs data or covariates")
    return design(f, data, n, what)


class Logistic:
    """One logistic hazard: the intercept of every interval and the coefficients (columns x intervals)."""

    def __init__(self, sp, nk, X, what):
        self.formula, self.names, self.what = sp.get("formula"), X.names, what
        a, p, cf = finite(sp.get("intercept")), X.p, sp.get("coef")
        if a is None or len(a) not in (1, nk):
            stop(f"{what}: 'intercept' (the log odds of the hazard when every covariate is zero) must be one finite number or one per interval ({nk})")
        self.alpha = np.resize(a, nk)
        if not p:
            if cf is not None and np.size(cf):
                stop(f"{what}: 'coef' was given but there is no 'formula'")
            self.B = np.empty((0, nk))
            return
        M = None if isinstance(cf, dict) else matrix(cf)
        v = finite(list(cf.values())) if isinstance(cf, dict) else finite(cf)
        if not (M is not None and M.shape == (p, nk) or v is not None and len(v) == p):
            stop(f"{what}: 'coef' needs one finite value per covariate column ({listed(X.names)}), or a {p} x {nk} matrix with one column per interval")
        if isinstance(cf, dict):
            if set(map(str, cf)) != set(X.names):
                stop(f"{what}: the names of 'coef' must be the covariate columns ({listed(X.names)})")
            v = np.array([v[list(map(str, cf)).index(k)] for k in X.names])
        self.B = np.repeat(v.reshape(p, 1), nk, axis=1) if M is None else M

    def rows(self, data, n, what=None):
        """The design rows; the columns must be those of the first data."""
        X = discrete_columns(self.formula, data, n, what or self.what)
        if X.p != len(self.names):
            stop(f"truth_at does not give the covariate columns of {self.what} (a factor level may be missing)" if what else
                 f"{self.what}: the formula does not give the same columns in every interval (a factor level may be missing)")
        return X


def read_breaks(causes, lab):
    br = finite(causes[0].get("breaks"))
    if br is None or not 2 <= len(br) <= 1001 or br[0] != 0 or not increasing(br):
        stop(f"cause '{lab[0]}': 'breaks' (the end points of the intervals) must be increasing numbers that start at 0, at most 1000 intervals, for example range(25)")
    return br


def logistic(sp, br, data, n, what, known=SPEC):
    unknown(sp, known, what, "with scale = \"discrete\" the elements are")
    if sp.get("breaks") is not None and not np.array_equal(finite(sp["breaks"]), br):
        stop(f"{what}: 'breaks' must be the same for both causes (it may be left out of the second one)")
    X = discrete_columns(sp.get("formula"), data, n, what)
    return Logistic(sp, len(br) - 1, X, what), X


def discrete_args(br, y, d, Xy, Xd):
    """The arguments of the core for two hazards at some rows."""
    X = join([Xy, Xd])
    return X.n, len(br) - 1, br, Xy.p, X.p, X.values, np.concatenate([y.alpha, d.alpha]), np.ascontiguousarray(np.vstack([y.B, d.B]))


def discrete_times(times, last):
    times = truth_times(times)
    if times[-1] > last:
        stop(f"the discrete model ends at the last value of 'breaks' ({f7(last)}): times must not exceed it")
    return times


def run_discrete(a, n, causes, lab, data, cx, settings):
    br = read_breaks(causes, lab)
    (y, Xy), (d2, Xd) = (logistic(c, br, data, n, f"cause '{b}'") for c, b in zip(causes, lab))
    last, tau, o = float(br[-1]), min(a.tau, float(br[-1])), Draw(n)
    check(lib.sc_sim_discrete(*discrete_args(br, y, d2, Xy, Xd), tau, a.seed, *o.args()), "simulation of competing events in discrete time")
    o.censor(cx)
    d, truth = outcome(o.time, o.cause, data, None), RList()
    if a.truth:
        times = discrete_times(a.times if a.times is not None else br if a.tmax is None else br[br <= _end(a.tmax)], last)
        at = truth_rows(a.truth_at, data)
        nx, m, rows = at.nrow, len(times), same_levels(at, data)
        cif, surv, rmst = np.empty(nx * m * 2), np.empty(nx * m), np.empty(nx)
        args = discrete_args(br, y, d2, *(h.rows(rows, nx, f"truth_at, {h.what}") for h in (y, d2)))
        check(lib.sc_sim_discrete_truth(*args, m, times, tau, cif, surv, rmst), "truth of the simulated data")
        truth = RList(times=times, at=at, cif=cif.reshape(nx, m, 2), survival=surv.reshape(nx, m), rmst=rmst, tau_rmst=tau)
        i = population_rows(d, at, False)
        if i is not None:
            t = times[show_times(m)]
            truth["population"] = Population("sc_sim_discrete_truth", len(i), 2, t, (*discrete_args(br, y, d2, Xy.rows(i), Xd.rows(i)), len(t), t, tau))
    truth["latent"] = latent(o, None, lab)
    s = settings(tt=None, baselines=["discrete logistic"] * 2, plateau=None, discrete=RList(breaks=br))
    s["tau"] = tau
    return Out(d, truth, s)


def _end(tmax):
    v = number(tmax)
    if v is None or v <= 0:
        stop("tmax must be one positive number")
    return v


# ---------------------------------------------------------------------------------------------- covariates that change over follow-up
class Changing:
    """The models of one time-varying covariate: ``step`` for an interval given the past and ``initial`` for time 0."""

    def __init__(self, name, sp):
        what = self.what = f"time-varying covariate '{name}'"
        sp = {k: v for k, v in sp.items() if v is not None}
        unknown(sp, ("type", "intercept", "formula", "coef", "sd", "initial", "component"), what)
        self.name, self.type, self.component = name, sp.get("type"), sp.get("component")
        if self.type not in ("binary", "normal"):
            stop(f"{what}: 'type' must be \"binary\" or \"normal\"")
        first = sp.get("initial")
        if first is None:
            first = {"intercept": sp.get("intercept"), "sd": sp.get("sd")}
        else:
            if not isinstance(first, dict) or set(first) - {"intercept", "formula", "coef", "sd"}:
                stop(f"{what}: 'initial' is a dict of intercept, formula, coef and (type \"normal\") sd")
            if self.type == "normal" and first.get("sd") is None:
                first = {**first, "sd": sp.get("sd")}
        if self.component not in (None, "Y", "D"):
            stop(f"{what}: 'component' (the component of the treatment that acts on this covariate) must be \"Y\" or \"D\"")
        self.step, self.initial = self._model(sp, what), self._model(first, f"{what}, 'initial'")

    def _model(self, z, what):
        def one(k):
            v = number(z.get(k))
            if v is None:
                stop(f"{what}: '{k}' must be one finite number")
            return v
        sd = 0.0
        if self.type == "normal":
            sd = one("sd")
            if sd < 0:
                stop(f"{what}: 'sd' must not be negative")
        elif z.get("sd") is not None:
            stop(f"{what}: 'sd' belongs to type = \"normal\"")
        if z.get("formula") is not None and one_sided(z["formula"]) is None:
            stop(f"{what}: 'formula' must be one-sided")
        return RList(intercept=one("intercept"), formula=z.get("formula"), coef=z.get("coef"), sd=sd)

    def draw(self, model, frame, seed):
        X, g = formula_columns(model["formula"], frame, frame.nrow, self.what, model["coef"])
        what = "draw of a time-varying covariate"
        if self.type == "binary":
            return binary_logit(X.values, model["intercept"], g, seed, what)
        out = np.empty(X.n)
        check(lib.sc_sim_normal_linear(X.n, X.p, X.values, model["intercept"], np.ascontiguousarray(g), model["sd"], seed, out), what)
        return out


class History:
    """The covariates that change over follow-up, in the order in which they are drawn."""

    def __init__(self, given, base, seed):
        self.items, self.seed = [], seed
        if given is None:
            return
        if not isinstance(given, dict) or not given or not all(isinstance(k, str) and k for k in given) or not all(isinstance(v, dict) for v in given.values()):
            raise InvalidTypeError("time_covariates must be a dict with one dict per covariate, for example {\"bp\": dict(type=\"normal\", intercept=0, formula=\"~ bp_lag + trt\", coef=[0.7, -0.4], sd=1)}")
        names = list(given)
        if len(names) > 98:
            stop("at most 98 time-varying covariates")
        bad = [k for k in names if k in (*base, *OUTCOME)] or [k for k in names if k.endswith("_lag")]
        if bad:
            stop(f"time_covariates: the name(s) {listed(bad, quote=True)} are taken (a baseline covariate, a column of the data, 'k' or the ending '_lag' of a previous value)")
        self.items = [Changing(k, v) for k, v in given.items()]
        # a formula may use the current value of a covariate listed before it, and the previous value (name_lag) of any
        for c, z in enumerate(self.items):
            for part in ("step", "initial"):
                used = formula_vars(getattr(z, part)["formula"])
                late = [k for k in used if k in names[c:]]
                if late:
                    stop(f"{z.what}: the current value of '{late[0]}' is not drawn yet; use {late[0]}_lag (its previous value) or list '{late[0]}' before '{z.name}'")
                past = [k for k in used if k in [f"{b}_lag" for b in names]]
                if part == "initial" and past:
                    stop(f"{z.what}, 'initial': there is no previous value at time 0 ({past[0]})")

    @property
    def names(self):
        return [z.name for z in self.items]

    def measure(self, bases, before, k, start=0):
        """The values measured at the start of interval k (1, 2, ...) and the values before them. bases: the baseline covariates seen by each covariate."""
        first, now = k == 1, {}
        offset = start + (19900 if first else 20000 + 100 * k)
        for c, z in enumerate(self.items):
            f = frame(bases[c] if isinstance(bases, list) else bases, now, {} if first else before, k)
            now[z.name] = z.draw(z.initial if first else z.step, f, _core.stream(self.seed, offset + 2 + c))
        return now, now if first else before


def frame(base, now, before, k):
    """The values of the covariates in the frame of the formulas: baseline, current and previous values, number of the interval."""
    return Columns({**base, **now, **{f"{a}_lag": v for a, v in before.items()}, "k": np.full(base.nrow, float(k))}, base.nrow)


def with_levels(data, n):
    """Texts as categoricals, so that every part of the data has the same levels."""
    return Columns({}, n) if data is None else Columns({k: as_factor(v) if isinstance(v, Char) else v for k, v in data.items()}, n)


class DiscreteModels:
    """The two hazards and the censoring hazard of discrete time, with the columns read off the first interval."""

    def __init__(self, causes, censoring, lab, base, history):
        self.br = read_breaks(causes, lab)
        self.nk = len(self.br) - 1
        now, before = history.measure(base, {}, 1)
        f = frame(base, now, before, 1)
        read = lambda sp, what, known=SPEC: logistic(sp, self.br, f, base.nrow, what, known)[0]
        self.y, self.d = (read(c, f"cause '{b}'") for c, b in zip(causes, lab))
        self.c = None if censoring is None else read({k: v for k, v in censoring.items() if v is not None}, "censoring", ("scale", "intercept", "formula", "coef"))

    def interval(self, j, f_y, f_d):
        """The arguments of the core for interval j (0, 1, ...) as one interval of length 1."""
        Xy, Xd = self.y.rows(f_y, f_y.nrow), self.d.rows(f_d, f_d.nrow)
        X = join([Xy, Xd])
        return X.n, 1, np.array([0.0, 1.0]), Xy.p, X.p, X.values, np.array([self.y.alpha[j], self.d.alpha[j]]), np.concatenate([self.y.B[:, j], self.d.B[:, j]])


def person_rows(parts, n_columns=None):
    """The rows of all intervals, ordered by subject and time."""
    out = {k: np.concatenate([p[k].codes if hasattr(p[k], "codes") else p[k] for p in parts]) for k in parts[0]}
    order = np.lexsort((out["start"], out["id"]))
    for k, v in parts[0].items():
        out[k] = type(v)(out[k][order], v.levels, v.ordered, v.logical) if hasattr(v, "codes") else out[k][order]
    return Columns(out, len(order))


def run_histories(a, n, causes, lab, data, censoring, cx, settings):
    """The generator interval by interval: censoring, competing event, event of interest, then the covariates measured at the end of the interval."""
    base = with_levels(data, n)
    history = History(a.time_covariates, base, a.seed)
    bad = [k for k in base if k in OUTCOME] if history.items else []
    if bad:
        stop(f"with time_covariates the data have the columns id, start, stop and status: rename the covariate(s) {listed(bad)}")
    q = DiscreteModels(causes, censoring, lab, base, history)
    br, last = q.br, float(q.br[-1])
    tau = min(a.tau, last)
    end = np.full(n, tau) if cx is None else ew(_ew.PMIN, cx, tau)
    alive, now, parts = np.ones(n, dtype=bool), {}, []
    for j in range(q.nk):
        now, before = history.measure(base, now, j + 1)
        f, off = frame(base, now, before, j + 1), 20000 + 100 * (j + 1)
        o = Draw(n)
        check(lib.sc_sim_discrete(*q.interval(j, f, f), 1.0, _core.stream(a.seed, off), *o.args()), "simulation of competing events in discrete time")
        cens = np.zeros(n, dtype=bool)
        if q.c is not None:
            cens = binary_logit(q.c.rows(f, n).values, q.c.alpha[j], q.c.B[:, j], _core.stream(a.seed, off + 1), "censoring in discrete time") == 1
        at = np.flatnonzero(alive)
        if not len(at):
            continue
        # censoring by the continuous mechanisms or tau before the end of the interval, then censoring of the interval (at its middle), then the events
        early = end[at] < br[j + 1]
        inside = ~early & cens[at]
        status, stop_t = np.where(early | inside, 0, o.cause[at]), np.full(len(at), br[j + 1])
        stop_t[inside] = ew(_ew.DIV, ew(_ew.ADD, br[j], br[j + 1]), 2)
        stop_t[early] = end[at][early]
        parts.append(Columns({"id": at + 1.0, "start": np.full(len(at), br[j]), "stop": stop_t, "status": status.astype(np.int64), **base.take(at), **{k: v[at] for k, v in now.items()}}))
        alive[at] = ~(early | inside | (status > 0) | (end[at] <= br[j + 1]))
    d = person_rows(parts)
    if not history.items:                                    # one row per subject, as for the other scales
        final = np.append(d["id"][1:] != d["id"][:-1], True)
        d = outcome(d["stop"][final], d["status"][final], data, None)
    truth = histories_truth(a, q, history, lab, base, data, tau) if a.truth else RList()
    s = settings(tt=None, baselines=["discrete logistic"] * 2, plateau=None, discrete=RList(breaks=br), time_covariates=history.names or None, truth_paths=a.truth_paths if a.truth else None)
    s["tau"] = tau
    if q.c is not None:
        s["mechanisms"] = [*(s["mechanisms"] or []), "discrete logistic hazard"]
    return Out(d, truth, s)


def mean_and_se(x):
    """The mean over the histories and its Monte Carlo standard error."""
    N = len(x)
    m = ew(_ew.DIV, _core.reduce(_core.SUM, x), N)
    v = ew(_ew.SUB, ew(_ew.DIV, _core.reduce(_core.SUM, ew(_ew.MUL, x, x)), N), ew(_ew.MUL, m, m))
    return m, ew(_ew.SQRT, ew(_ew.DIV, max(v, 0.0), N))


def paths(q, history, base, seen=None):
    """The g-formula (19) of Stensrud et al. (2021) by Monte Carlo: covariate histories are drawn from their models and the hazards of every history accumulated exactly.
    seen: None, or the baseline covariates seen by the hazard of Y, by that of D and by every covariate. The means of F_1, F_2, S and the error of F_1 by interval."""
    N = base.nrow
    base_y, base_d, by = (base, base, base) if seen is None else seen
    S, F1, F2, now, out = np.ones(N), np.zeros(N), np.zeros(N), {}, np.empty((4, q.nk))
    for j in range(q.nk):
        now, before = history.measure(by, now, j + 1, 1000000)
        cif, surv, rm = np.empty(2 * N), np.empty(N), np.empty(N)
        check(lib.sc_sim_discrete_truth(*q.interval(j, frame(base_y, now, before, j + 1), frame(base_d, now, before, j + 1)), 1, np.ones(1), 1.0, cif, surv, rm), "truth of the simulated data")
        F1, F2 = ew(_ew.ADD, F1, ew(_ew.MUL, S, cif[::2])), ew(_ew.ADD, F2, ew(_ew.MUL, S, cif[1::2]))
        S = ew(_ew.MUL, S, surv)
        out[0, j], out[3, j] = mean_and_se(F1)
        out[1, j], out[2, j] = mean_and_se(F2)[0], mean_and_se(S)[0]
    return out


def at_ends(br, v, start, times):
    """A step function given at the ends of the intervals."""
    return np.concatenate([[start], v])[np.searchsorted(br[1:], times, side="right")]


def histories_of(at, base, i, N):
    """N copies of row i of the truth, with the levels of the data."""
    miss = [k for k in base if k not in at]
    if miss:
        stop(f"truth_at must give every baseline covariate; missing: {listed(miss)}")
    return with_levels(at.take(np.full(N, i)), N) if at else Columns({}, N)


def histories_truth(a, q, history, lab, base, data, tau):
    br, tv = q.br, bool(history.items)
    times = discrete_times(a.times if a.times is not None else br if a.tmax is None else br[br <= _end(a.tmax)], float(br[-1]))
    at = truth_rows(a.truth_at, data)
    nx, m, rows, error = at.nrow, len(times), same_levels(at, base), 0.0
    N = max(2000, a.truth_paths // nx) if tv else 1          # without time-varying covariates one history per row is exact
    cif, surv, rmst = np.empty((nx, m, 2)), np.empty((nx, m)), np.empty(nx)
    width = ew(_ew.PMAX, ew(_ew.SUB, ew(_ew.PMIN, br[1:], tau), br[:-1]), 0)
    for i in range(nx):
        F1, F2, S, se = paths(q, history, histories_of(rows, base, i, N))
        cif[i, :, 0], cif[i, :, 1], surv[i] = at_ends(br, F1, 0.0, times), at_ends(br, F2, 0.0, times), at_ends(br, S, 1.0, times)
        rmst[i] = _core.reduce(_core.SUM, ew(_ew.MUL, np.concatenate([[1.0], S[:-1]]), width))
        error = max(error, float(se.max()))
    return RList(times=times, at=at, cif=cif, survival=surv, rmst=rmst, tau_rmst=tau, **({"mcse": error} if tv else {}))


# ---------------------------------------------------------------------------------------------- covariates that change, hazards in continuous time
class Pieces:
    """The causes with the covariates of one interval, as the core reads them."""

    def __init__(self, causes, lab, f, log_frailty):
        self.K, specs = len(causes), []
        for k, (c, b) in enumerate(zip(causes, lab)):
            s = spec(c, f, f.nrow, f"cause '{b}'", anc_ok=True)
            specs.append(s if log_frailty is None else multiplied(s, log_frailty(k), f"cause '{b}'"))
        self.X, self.pack, self.p = all_columns(specs), Pack(specs), [s.p for s in specs]

    def args(self):
        return self.X.n, self.K, self.X.p, *self.pack.args(), self.X.values


def run_continuous(a, n, causes, lab, data, cx, frailty, clusters, settings):
    """Hazards in continuous time: within an interval the event is drawn by the core by inversion of the cumulative hazard (Beyersmann et al. 2009, sec. 3.2 and 4.5; the
    step-function covariate is an extension)."""
    br = finite(a.measure_times)
    if br is None or len(br) > 1000 or br[0] != 0 or not increasing(br):
        stop("measure_times (the times at which the covariates are measured) must be increasing numbers that start at 0, at most 1000")
    K, tau = len(causes), a.tau
    if has(causes, "tt") or scaled(causes, "cif", "cif_conditional", "subdistribution", "discrete"):
        stop("with time_covariates in continuous time every cause is a cause-specific hazard without 'tt' (a model of the cumulative incidence has no meaning for covariates that depend on the "
             "subject's own history)")
    base = with_levels(data, n)
    history = History(a.time_covariates, base, a.seed)
    bad = [k for k in base if k in OUTCOME[:4]]
    if bad:
        stop(f"with time_covariates the data have the columns id, start, stop and status: rename the covariate(s) {listed(bad)}")
    own = {"cluster": clusters.code + 1.0} if clusters is not None and "cluster" not in base else {}
    end = np.full(n, tau) if cx is None else ew(_ew.PMIN, cx, tau)
    alive, now, parts, size = np.ones(n, dtype=bool), {}, [], None
    upper = np.append(br[1:], INF)
    for j in range(len(br)):
        now, before = history.measure(base, now, j + 1)
        q = Pieces(causes, lab, frame(base, now, before, j + 1), None if frailty is None else frailty.of)
        if size is not None and size != q.p:
            stop("the formulas of the causes do not give the same columns in every interval (a factor level may be missing)")
        size, time, cause = q.p, np.empty(n), np.empty(n, dtype=np.int32)
        check(lib.sc_sim_piece(*q.args(), br[j], upper[j], _core.stream(a.seed, 20000 + 100 * (j + 1)), time, cause), "simulation with covariates that change over follow-up")
        at = np.flatnonzero(alive)
        if not len(at):
            continue
        stop_t = np.atleast_1d(ew(_ew.PMIN, end[at], upper[j]))
        event = (cause[at] > 0) & (time[at] <= stop_t)
        stop_t[event] = time[at][event]
        never = np.count_nonzero(np.isinf(stop_t))
        if never:
            stop(f"{never} subject(s) never fail and are not censored: give tau or a censoring model")
        parts.append(Columns({"id": at + 1.0, "start": np.full(len(at), br[j]), "stop": stop_t, "status": np.where(event, cause[at], 0).astype(np.int64), **{k: v[at] for k, v in own.items()},
                              **base.take(at), **{k: v[at] for k, v in now.items()}}))
        alive[at] = ~event & (end[at] > upper[j])
    d = person_rows(parts)
    truth = pieces_truth(a, causes, lab, base, data, history, br, tau, d["stop"], frailty is not None) if a.truth else RList()
    out = Out(d, truth, settings(tt=None, baselines=[c.get("baseline") or "weibull" for c in causes], plateau=None, time_covariates=history.names, measure_times=br,
                                 truth_paths=a.truth_paths if a.truth else None))
    if frailty is not None:
        out.settings["frailty"] = frailty.text()
    return out


def pieces_truth(a, causes, lab, base, data, history, br, tau, observed, frail):
    """The probabilities of every covariate history, accumulated over the pieces of a grid made of the measurement times and the requested times, and their mean."""
    K, times = len(causes), a.times
    if times is None:
        tm = _end(a.tmax) if a.tmax is not None else tau if math.isfinite(tau) else float(_core.quantile(observed, [0.99])[0])
        times = np.unique(np.concatenate([br[br < tm], _core.seq(0, tm, 11)]))
    times = truth_times(times)
    last, m = float(times[-1]), len(times)
    at = truth_rows(a.truth_at, data)
    nx, rows, grid = at.nrow, same_levels(at, base), np.unique(np.concatenate([[0.0], br[br < last], times]))
    N, error = max(2000, a.truth_paths // nx), 0.0
    cif, surv, rmst = np.zeros((nx, m, K)), np.ones((nx, m)), np.empty(nx)
    zero = (lambda k: np.zeros(N)) if frail else None        # the truth is conditional on a frailty of one
    for i in range(nx):
        one = histories_of(rows, base, i, N)
        S, F, area, now, j, q = np.ones(N), [np.zeros(N)] * K, np.zeros(N), {}, 0, None
        for lo, hi in zip(grid[:-1], grid[1:]):
            while j < len(br) and br[j] <= lo:
                j += 1
                now, before = history.measure(one, now, j, 1000000)
                q = Pieces(causes, lab, frame(one, now, before, j), zero)
            dF, s, r = np.empty(N * K), np.empty(N), np.empty(N)
            check(lib.sc_sim_piece_truth(*q.args(), lo, hi, dF, s, r), "truth of the simulated data")
            F = [ew(_ew.ADD, F[k], ew(_ew.MUL, S, dF[k::K])) for k in range(K)]
            area, S = ew(_ew.ADD, area, ew(_ew.MUL, S, r)), ew(_ew.MUL, S, s)
            for u in np.flatnonzero(times == hi):
                cif[i, u] = [mean_and_se(f)[0] for f in F]
                surv[i, u], se = mean_and_se(S)
                error = max(error, float(se))
        rmst[i] = mean_and_se(area)[0]
    return RList(times=times, at=at, cif=cif, survival=surv, rmst=rmst, tau_rmst=last, mcse=error)


# ---------------------------------------------------------------------------------------------- the truth of separable effects
def separable_request(a, causes, lab):
    """separable = dict(treatment=, cause=1), checked before anything is drawn: the treatment and the position of the cause."""
    from ._sim_spec import Covariate
    sep, K = a.separable, len(causes)
    if not isinstance(sep, dict) or not sep or set(sep) - {"treatment", "cause"}:
        raise InvalidTypeError("separable must be a dict: dict(treatment=\"the name of the treatment covariate\", cause=1)")
    tn = sep.get("treatment")
    if not isinstance(tn, str) or not tn:
        stop("separable[\"treatment\"] must be the name of the treatment covariate")
    if not a.truth:
        stop("separable asks for a truth: it cannot be combined with truth=False")
    if K < 2:
        stop("separable effects need an event of interest and a competing event: give at least two causes")
    if scaled(causes, "cif", "cif_conditional", "subdistribution"):
        stop("separable effects change the hazard of one event and keep that of the other; with scale = \"cif\", \"cif_conditional\" or \"subdistribution\" the model is not given by the two "
             "cause-specific hazards. Use cause-specific hazards or scale = \"discrete\"")
    j = cause_position(1 if sep.get("cause") is None else sep["cause"], lab, "separable[\"cause\"]")
    if scaled(causes, "discrete") and j:
        stop("with scale = \"discrete\" the event of interest is the first cause (the second one precedes it within an interval)")
    names = columns(a.data) if a.data is not None else a.covariates if isinstance(a.covariates, dict) else ()
    if tn not in names:
        stop(f"separable[\"treatment\"] = \"{tn}\" is not a covariate: name a column of data or an element of covariates")
    # a covariate drawn from the treatment is a consequence of it, and the effects below hold the covariates fixed
    after = [k for k, c in (a.covariates or {}).items() if isinstance(c, Covariate) and tn in formula_vars(c.formula)]
    if after:
        stop(f"covariate(s) {listed(after, quote=True)} depend on the treatment '{tn}': the separable effects are defined for covariates measured before treatment")
    return tn, j


def cause_position(cause, lab, what):
    """The position of a cause given by its number or its name."""
    if isinstance(cause, str) and cause in lab:
        return lab.index(cause)
    k = None if isinstance(cause, str) else number(cause)
    if k is None or k not in range(1, len(lab) + 1):
        stop(f"{what} must be one of the causes: its number (1 to {len(lab)}) or its name ({listed(lab)})")
    return int(k) - 1


def two_levels(d, tn):
    lev = [level_text(k) if not isinstance(k, str) else k for k in np.array(as_factor(d[tn]).levels, dtype=object)[np.unique(as_factor(d[tn]).codes)]]
    if len(lev) != 2:
        stop(f"separable[\"treatment\"] = \"{tn}\" must take exactly two values in the generated data (it takes {len(lev)})")
    return lev


def set_arm(d, tn, level):
    """The data with the treatment set to one value for every row."""
    v = as_factor(d[tn])
    i = int(np.flatnonzero(v.codes == v.levels.index(level))[0])
    return Columns({**d, tn: Columns({tn: d[tn]}).take(np.full(d.nrow, i))[tn]}, d.nrow)


def effects_of(cif, times):
    """The tables of separable_effects(): the risks under the four combinations and the effects."""
    m = len(times)
    risk, effects = _tables(np.asarray(cif).reshape(1, 4, m), None, [(0, "truth")], np.concatenate([[0.0], times]), times, np.arange(m), 0.95)
    return RList(risk=Table({k: risk[k] for k in ("a_y", "a_d", "time", "risk")}), effects=Table({k: effects[k] for k in ("effect", "contrast", "time", "difference", "ratio")}))


def separable_truth(out, request, a):
    if a.time_covariates is not None:
        return separable_histories(out, request, a)
    tn, j = request
    s, d = out.settings, out.data
    K, lab, times = s["K"], s["causes"], out.truth["times"]
    lev, m = two_levels(d, tn), len(times)
    causes = cause_list(a.causes)[0] if s.get("target") is None else list(s["target"]["causes"].values())
    # at most 20000 covariate rows; 2000 with a time-varying effect, whose cumulative hazard needs a quadrature of its own in every row
    rows = spaced(d.nrow, 2000 if has(causes, "tt") else 20000)
    N, fr = len(rows), s.get("frailty")
    base = d.take(rows)
    arm = [set_arm(base, tn, k) for k in lev]

    def mean_cif(cif, nr, w):
        v = cif.reshape(nr, m, K)[:, :, j]
        return np.array([ew(_ew.DIV, _core.reduce(_core.SUM, ew(_ew.MUL, v[:, i], w)), N) for i in range(m)])

    def once(*parts):
        """Identical design rows are evaluated once and weighted by their number."""
        M = np.hstack(parts)
        if not M.shape[1]:
            return np.zeros(1, dtype=np.int64), np.array([float(N)])
        first, place = distinct(Columns({str(i): v for i, v in enumerate(M.T)}))
        return first, np.unique(place, return_counts=True)[1].astype(np.float64)

    if s.get("discrete") is not None:
        br = read_breaks(causes, lab)
        (y, _), (h, _) = (logistic(c, br, base, N, f"cause '{b}'") for c, b in zip(causes, lab))
        Xy, Xd = ([g.rows(x, N) for x in arm] for g in (y, h))
        i, w = once(*(x.values for x in (*Xy, *Xd)))
        cif = []
        for ay, ad in ARMS:
            f = np.empty(len(i) * m * 2)
            check(lib.sc_sim_discrete_truth(*discrete_args(br, y, h, Xy[ay].rows(i), Xd[ad].rows(i)), m, times, s["tau"], f, np.empty(len(i) * m), np.empty(len(i))),
                  "truth of the separable effects")
            cif.append(mean_cif(f, len(i), w))
    else:
        z = None if fr is None else [ew(_ew.LOG, out.truth["latent"]["frailty" if fr["shared"] else f"frailty_{b}"][rows]) for b in lab]
        specs = []
        for x in arm:
            own = [spec(c, x, N, f"cause '{b}'", tt_ok=True, anc_ok=True) for c, b in zip(causes, lab)]
            specs.append(own if z is None else [multiplied(g, z[k], f"cause '{lab[k]}'") for k, g in enumerate(own)])
        X, pk = [all_columns(g) for g in specs], Pack(specs[0])
        if has(causes, "tt"):
            tv = [TermPack([g.tt for g in one], N) for one in specs]
            i, w = once(X[0].values, X[1].values, tv[0].W, tv[1].W)
            own, cif = tv[0].cause == j, []                  # terms of the event of interest follow a_Y, the others a_D
            for ay, ad in ARMS:
                x = join([specs[ay if k == j else ad][k].full for k in range(K)]).rows(i)
                f = np.empty(len(i) * m * K)
                check(lib.sc_sim_tt_truth(len(i), K, x.p, *pk.args(), x.values, *tv[0].args(W=np.where(own, tv[ay].W, tv[ad].W)[i]), m, times, 0.0, f, np.empty(len(i) * m), np.empty(len(i))),
                      "truth of the separable effects")
                cif.append(mean_cif(f, len(i), w))
        else:
            i, w = once(X[0].values, X[1].values)
            cif = np.empty(4 * m)
            check(lib.sc_sim_sep_cs(len(i), K, X[0].p, *pk.args(), X[0].rows(i).values, X[1].rows(i).values, w, j, m, times, float(times[-1]), cif), "truth of the separable effects")
    known = fr is None or not fr["shared"] and (fr["cor"] is None or not np.delete(fr["cor"][j], j).any())
    return RList(treatment=tn, levels=lev, cause=lab[j], rows=N, identified=bool(known), **effects_of(cif, times))


def separable_histories(out, request, a):
    """The g-formula (19) under the four combinations (a_Y, a_D), with the same random numbers for all four. The hazard of the event of interest and the covariates of
    component "Y" see a_Y, the hazard of the competing event and the covariates of component "D" see a_D."""
    tn, s = request[0], out.settings
    if a.data is not None:
        base = columns(a.data)
    else:
        base = subjects_of(out)
        base = base.without({*OUTCOME, "time", *(s.get("time_covariates") or ())})
    base = with_levels(base, base.nrow)
    lev, history = two_levels(base, tn), History(a.time_covariates, base, a.seed)
    tv, names = history.items, history.names
    probe = base.take(np.arange(min(base.nrow, 1000)))
    now, _ = history.measure(probe, {}, 1)
    arms = [frame(set_arm(base, tn, k).take(np.arange(probe.nrow)), now, now, 2) for k in lev]

    def uses(z):
        """The covariate depends on the treatment: a column of its model that changes with the treatment has a coefficient other than zero."""
        if tn not in formula_vars(z.step["formula"]):
            return False
        (x0, g), (x1, _) = (formula_columns(z.step["formula"], f, f.nrow, z.what, z.step["coef"]) for f in arms)
        return bool((((x0.values != x1.values).any(axis=0)) & (g != 0)).any())

    on = [uses(z) for z in tv]
    for z, u in zip(tv, on):
        if tn in formula_vars(z.initial["formula"]):
            stop(f"{z.what}: the value at time 0 precedes the treatment and cannot depend on it (Stensrud et al. 2021, sec. 2)")
        if u and z.component is None:
            stop(f"{z.what} depends on the treatment: say with component = \"Y\" or \"D\" which component of the treatment acts on it")
    after = []                                               # a covariate of component "D" is drawn before those of component "Y" (equation (19)): it may not use their current values
    for z, u in zip(tv, on):
        prior = any(after[names.index(k)] for k in formula_vars(z.step["formula"]) if k in names[:len(after)])
        after.append(z.component == "Y" and u or prior)
        if z.component == "D" and u and prior:
            stop(f"{z.what} of component \"D\" uses the current value of a covariate that follows component \"Y\": the g-formula draws the covariates of component \"D\" first (Stensrud et al. 2021, "
                 "eq. (19)); use the previous value (_lag)")
    n = base.nrow
    N = max(a.truth_paths, 2000) if tv else min(n, 20000)
    base = base.take(spaced(n, N) if n >= N else np.resize(np.arange(n), N))
    causes, lab = cause_list(a.causes)
    q = DiscreteModels(causes, a.censoring if isinstance(a.censoring, dict) and scale_of(a.censoring) == "discrete" else None, lab, base, history)
    arm, times = [set_arm(base, tn, k) for k in lev], out.truth["times"]
    res = [paths(q, history, base, (arm[ay], arm[ad], [arm[ad if z.component == "D" else ay] for z in tv])) for ay, ad in ARMS]
    dy, dd = (any(u and z.component == k for z, u in zip(tv, on)) for k in "YD")
    return RList(treatment=tn, levels=lev, cause=lab[0], rows=N, identified=True,
                 estimators=["gformula", "ipw_d", "ipw_y"] if not tv else [*([] if dd else ["ipw_d"]), *([] if dy else ["ipw_y"])],
                 mcse=float(max(r[3].max() for r in res)) if tv else None, **effects_of(np.concatenate([at_ends(q.br, r[0], 0.0, times) for r in res]), times))


def subjects_of(out):
    """One row per subject: the data themselves, or the last interval of every subject when covariates change over follow-up."""
    d = out.data
    if out.settings.get("time_covariates") is None:
        return d
    d = d.take(np.append(d["id"][1:] != d["id"][:-1], True))
    return Columns({**d, "time": d["stop"]}, d.nrow)


# ---------------------------------------------------------------------------------------------- printing
def separable_lines(sp):
    if sp is None:
        return []
    out = [f"Separable effects of {sp['treatment']} (a = 0: {sp['levels'][0]}, a = 1: {sp['levels'][1]}) on '{sp['cause']}': truth in truth[\"separable\"], averaged over {sp['rows']} covariate rows"]
    if sp.get("mcse") is not None:
        ok = sp["estimators"]
        out.append(f"Separable effects by Monte Carlo (largest standard error of a risk {sig(sp['mcse'], 2)}); estimators of separable_effects() that are consistent for this mechanism: "
                   + (listed(ok) if ok else "none (both components act on time-varying covariates; the g-formula with covariate models would be needed)"))
    if not sp["identified"]:
        out.append("Note: the frailty is an unobserved common cause of the events, so these effects are not identified from the covariates: estimates of separable_effects() are biased on these data")
    return out


def separable_table(sp):
    """The risks under the four combinations and the three effects of one decomposition, at three times of the truth grid."""
    risk, effects = sp["risk"], sp["effects"]
    times = np.unique(risk["time"])
    shown = times[show_times(len(times))]
    three = lambda v: np.atleast_1d(ew(_ew.SIGNIF, v, 3))
    out, pick = {"time": three(shown)}, lambda d, keep, col: three(d[col][keep][np.searchsorted(d["time"][keep], shown)])
    for ay, ad in ARMS:
        out[f"({ay},{ad})"] = pick(risk, (risk["a_y"] == ay) & (risk["a_d"] == ad), "risk")
    for name, word in (("total", "total"), ("direct", "direct (a_D = 0)"), ("indirect", "indirect (a_Y = 1)")):
        out[name] = pick(effects, effects["effect"] == word, "difference")
    return Table(out)


