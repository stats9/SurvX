"""simulate() of a fitted model: new outcomes for given covariates from the curves that predict() of the model gives, drawn by the core
(survcore/simulate_curves.hpp; r/R/simulate_fit.R). Every option of a fit that predict() honours is honoured. Layout only."""
import numpy as np

from . import _core, _ew
from ._errors import InvalidInputError, check
from ._lib import lib
from ._rng import resolve_seed
from ._settings import Record
from ._sim_run import outcome
from ._sim_spec import INF, Draw, columns, distinct, ew, mechanisms, model_mechanism, censoring_times, number, stop, whole


BLOCK = 500                                                  # rows of one block, each with its own stream



def grid_of_curves(time, status, tmax, step):
    """The times at which the curves are asked for: the event times of the fit (step curves), or a grid graded towards zero."""
    tmax = _core.reduce(_core.MAX, time) if tmax is None else number(tmax)
    if tmax is None or tmax <= 0:
        stop("tmax must be one positive number")
    if not step:
        g = ew(_ew.MUL, ew(_ew.POW, ew(_ew.DIV, np.arange(1.0, 1001.0), 1000), 2), tmax)
        g[-1] = tmax
        return g, tmax
    g = np.unique(time[(status > 0) & (time <= tmax)])
    if not len(g):
        stop("the fit has no event time up to tmax")
    return g if g[-1] >= tmax else np.append(g, tmax), tmax


def draw_sets(fit, curve, K, step, nsim, newdata, censoring, tmax, rng):
    """curve(rows, times, k): the cumulative incidence of cause k for some rows of the new data (R: .sx_simulate_curves)."""
    nsim = whole(nsim, high=10**6)
    if nsim is None:
        stop("nsim must be one positive whole number (at most 1000000)")
    if newdata is None:
        raise InvalidInputError("simulate() needs newdata, the data frame of covariates to draw outcomes for (give the data of the fit for a parametric bootstrap)")
    d = columns(newdata, "newdata")
    if not d.nrow:
        stop("simulate() needs newdata with at least one row")
    grid, tmax = grid_of_curves(fit.time, fit.status, tmax, step)
    seed = resolve_seed(rng)
    mech = None if censoring is None else mechanisms(censoring) or [model_mechanism(censoring)]
    d = d.without(("time", "status")) if not {"time", "status"} & set(getattr(fit, "_covariate_names", ())) else d
    # the curves are asked for once per distinct row; subjects with the same covariates share them
    first, place = distinct(d)
    m, n = len(grid), d.nrow
    F = np.empty((len(first), m, K))
    for b in range(0, len(first), BLOCK):
        rows = d.take(first[b:b + BLOCK])
        for k in range(K):
            F[b:b + BLOCK, :, k] = np.asarray(curve(rows, grid, k + 1), dtype=np.float64).reshape(rows.nrow, m)
    if np.isnan(F).any():
        stop("predict() of the model gives missing values for some rows of newdata (missing covariates?)")
    time, cause = np.empty((nsim, n)), np.empty((nsim, n), dtype=np.int32)
    for b, i in enumerate(range(0, n, BLOCK), 1):
        part = np.ascontiguousarray(F[place[i:i + BLOCK]])
        for r in range(nsim):
            t, c = np.empty(len(part)), np.empty(len(part), dtype=np.int32)
            check(lib.sc_sim_curves(len(part), m, K, grid, part, int(step), _core.stream(seed, 40000 + 1000 * r + b), t, c), "simulate()")
            time[r, i:i + BLOCK], cause[r, i:i + BLOCK] = t, c
    out = []
    for r in range(nsim):
        o = Draw(n)
        o.time, o.cause, o.clat[:] = time[r].copy(), cause[r].copy(), INF
        if mech is not None:
            tau, cx, _ = censoring_times(mech, d, n, _core.stream(seed, 50000 + 1000 * r), tmax)
            o.censor(cx)
            if tau < tmax:
                o.end(tau)
        x = outcome(o.time, o.cause, None, None)
        out.append(type(d)({**d, **x}, n))
    record = Record("simulate", dict(nsim=nsim, tmax=tmax), seed=seed, seed_from="generator" if isinstance(rng, np.random.Generator) else "user")
    for x in out:
        x._record = record
    return out[0] if nsim == 1 else out
