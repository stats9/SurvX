"""area_test(), pepe_mori_test() and fixed_time_test(): groups compared by their cumulative incidences (r/R/area_test.R, r/R/cif_tests.R)."""
import math

import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, check
from ._lib import lib
from ._rng import resolve_seed
from ._settings import Record
from ._validate import factor, no_missing, numeric_vector, status_cause, whole
from .event import timefix_values
from .results import SurvXTest, Table


def _data(fn, time, status, group, entry, timefix):
    """Time, cause, codes of the groups with their names, and entry, checked together."""
    if isinstance(time, str) and "~" in time:
        raise InvalidTypeError(f"{fn}() takes vectors, {fn}(time, status, group), not a formula")
    t = numeric_vector(time, "time")
    n = len(t)
    if not n:
        raise InvalidInputError("time is empty: at least one subject is needed")
    no_missing(t, "time")
    for name, v in (("status", status), ("group", group)):
        if not hasattr(v, "__len__") or isinstance(v, str) or len(v) != n:
            raise InvalidInputError("time, status and group must have the same length")
    c = status_cause(status, "status", n)
    if entry is not None:
        entry = numeric_vector(entry, "entry")
        if len(entry) != n:
            raise InvalidInputError("entry must have the same length as time")
        no_missing(entry, "entry")
    if timefix:
        t, _ = timefix_values(t)
    codes, labels = factor(group, "group", n)
    used = np.unique(codes)
    if len(used) < len(labels):
        codes, labels = np.searchsorted(used, codes).astype(np.int32), [labels[i] for i in used]
    return t, c, codes, labels, entry


def _limit(v, name, text):
    if v is None:
        return math.nan
    if isinstance(v, (bool, str)) or np.ndim(v) or not isinstance(v, (int, float, np.number)) or not math.isfinite(v) or v < 0:
        raise InvalidInputError(f"{name} must be None or a single finite, non-negative time{text}")
    return float(v)


MULTIPLIERS = ("poisson", "rademacher", "normal")


@public(multiplier=MULTIPLIERS)
def area_test(time, status, group, cause=1, entry=None, t1=None, t2=None, B=1000, multiplier="poisson", rng=None, timefix=True):
    """Test of equal cumulative incidence of one cause in two groups: the area between the curves with a wild bootstrap.

    The statistic grows with every difference of the two Aalen-Johansen curves, also with curves that cross, where Gray's test has
    little power. Delayed entry is allowed (Mack, Ditzhaus, Munko and Pauly 2026).

    Parameters
    ----------
    time, status, group : array-like
        Time, status (0 censored, 1, 2, ... the cause) and group (exactly two) of every subject. Missing values are refused.
    cause : int
        The cause that is compared.
    entry : array-like or None
        Time of delayed entry of every subject.
    t1, t2 : float or None
        Limits of the interval of integration; None: the whole range with both groups under observation. t1 must be earlier than the last observed time and t2 later than t1.
    B : int
        Bootstrap replications; 0 gives the statistic without a p-value.
    multiplier : {"poisson", "rademacher", "normal"}
        Distribution of the multipliers: centred Poisson, random signs or normal.
    rng : int or numpy.random.Generator
        Required when ``B`` is above 0. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.
    timefix : bool
        Times that differ only by rounding error are tied.

    Returns
    -------
    SurvXTest
        method, cause, statistic, p.value, interval, B, multiplier and boot (the bootstrap statistics).

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> time, group = r.exponential(1, 100), np.repeat(["a", "b"], 50)
    >>> test = survx.area_test(time, r.integers(0, 3, 100), group, rng=1)
    >>> 0 < test.p_value <= 1
    True
    """
    t, c, g, labels, entry = _data("area_test", time, status, group, entry, timefix)
    interest = whole(cause, "cause", 1)
    low, high = _limit(t1, "t1", ""), _limit(t2, "t2", "")
    B = int(B)
    if t1 is not None and low >= _core.reduce(_core.MAX, t):
        raise InvalidInputError("t1 must be earlier than the last observed time")
    if t2 is not None and high <= (0 if t1 is None else low):
        raise InvalidInputError("t2 must be later than t1, the start of the interval")
    if len(labels) != 2:
        raise InvalidInputError("exactly two groups are needed")
    if interest not in c:
        raise InvalidInputError("no event of the cause")
    seed = resolve_seed(rng) if B > 0 else 0
    stat, p, boot, interval = np.zeros(1), np.zeros(1), np.zeros(max(B, 1)), np.zeros(2)
    rc = lib.sc_area_test(len(t), entry, t, c, g, interest, low, high, B, ("normal", "rademacher", "poisson").index(multiplier), seed, stat, p, boot, interval)
    if rc == -3:
        raise InvalidInputError("nobody is under observation in one of the groups somewhere on [t1, t2): choose a shorter interval")
    check(rc, "area_test")
    out = SurvXTest(method="area between cumulative incidence curves (wild bootstrap)", cause=interest, statistic=float(stat[0]),
                    **{"p.value": float(p[0]) if B else math.nan}, interval=interval, B=B, multiplier=multiplier, boot=boot[:B])
    used = None if not B else "generator" if isinstance(rng, np.random.Generator) else "user"
    out._record = Record("area_test", {"cause": interest, "t1": t1, "t2": t2, "B": B, "multiplier": multiplier, "rng": None, "timefix": timefix},
                         seed=seed if used else None, seed_from=used)
    return out


@public(weight=("censoring", "censoring_competing", "one"), type=("cif", "conditional"))
def pepe_mori_test(time, status, group, cause=1, tau=None, weight="censoring", type="cif", timefix=True):
    """Test of Pepe and Mori (1993): the weighted area between the cumulative incidences, or the conditional probabilities, of two groups.

    Parameters
    ----------
    time, status, group : array-like
        Time, status (0 censored, 1, 2, ... the cause) and group (exactly two) of every subject. Missing values are refused.
    cause : int
        The cause that is compared.
    tau : float or None
        End of the integration; None: the smaller of the two largest observation times.
    weight : {"censoring", "censoring_competing", "one"}
        Weight of the difference: from the censoring times, from these with the competing events counted as censored, or none.
    type : {"cif", "conditional"}
        The cumulative incidence, or the conditional probability F1 / (1 - F2).
    timefix : bool
        Times that differ only by rounding error are tied.

    Returns
    -------
    SurvXTest
        method, cause, type, weight, groups, statistic (chi-square, 1 df), df, p.value, z, estimate, se, area and tau.
    """
    t, c, g, labels, _ = _data("pepe_mori_test", time, status, group, None, timefix)
    interest = whole(cause, "cause", 1)
    if tau is not None and np.size(tau) != 1:
        raise InvalidInputError("tau must be None or a single finite number")
    end = _limit(tau, "tau", "")
    if len(labels) != 2:
        raise InvalidInputError(f"pepe_mori_test() compares exactly two groups ({len(labels)} given)")
    if interest not in c:
        raise InvalidInputError(f"no event of cause {interest}")
    o = np.zeros(7)
    rc = lib.sc_pepe_mori(len(t), t, c, g, interest, end, ("censoring", "censoring_competing", "one").index(weight), ("cif", "conditional").index(type), o)
    if rc == -3:
        raise InvalidInputError("tau is beyond the follow-up of one group (the smaller of the two largest observation times)")
    if rc == -5:
        raise InvalidInputError("the variance of Pepe and Mori (1993) cannot be computed: "
                                + ("the competing events reach a cumulative incidence of 1 before tau, or " if type == "conditional" else "")
                                + "fewer than two subjects are at risk at an event time before tau; choose a smaller tau")
    check(rc, "pepe_mori_test")
    return SurvXTest(method=f"Pepe and Mori test ({'cumulative incidence' if type == 'cif' else 'conditional probability'}, weight {weight})", cause=interest,
                     type=type, weight=weight, groups=labels, statistic=float(o[3]), df=1, **{"p.value": float(o[4])}, z=float(o[2]), estimate=float(o[0]),
                     se=_ew.ew(_ew.SQRT, float(o[1])), area=float(o[6]), tau=float(o[5]))


@public(variance=_core.VARIANCES)
def fixed_time_test(time, status, group, t0, cause=1, entry=None, variance="greenwood", timefix=True):
    """Test of equal survival, or of equal cumulative incidence of one cause, of two or more groups at one fixed time.

    A Wald test of the Kaplan-Meier or Aalen-Johansen estimates at ``t0`` (Klein and Moeschberger 2003, eq. 7.8.5), for a time chosen before looking at
    the results. It says nothing about the curves at other times.

    Parameters
    ----------
    time, status, group : array-like
        Time, status (0 censored, 1, 2, ... the cause) and group of every subject. Missing values are refused.
    t0 : float
        The time of the comparison, not beyond the follow-up of any group.
    cause : int
        The cause that is compared. With one type of event the survival probabilities are compared.
    entry : array-like or None
        Time of delayed entry of every subject.
    variance : {"greenwood", "aalen", "ij"}
        Variance of the estimates, as in :func:`aj`.
    timefix : bool
        Times that differ only by rounding error are tied.

    Returns
    -------
    SurvXTest
        method, cause, t0, statistic (chi-square), df, p.value and estimates (a table: group, the estimate at t0, se, at_risk).

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> time, group = r.exponential(5, 200), np.repeat(["a", "b"], 100)
    >>> test = survx.fixed_time_test(time, r.integers(0, 3, 200), group, t0=3, cause=1)
    >>> test["df"], test["estimates"].names
    (1, ['group', 'cif.1', 'se', 'at_risk'])
    """
    if t0 is None or isinstance(t0, (bool, str)) or np.ndim(t0) or not isinstance(t0, (int, float, np.number)) or not math.isfinite(t0):
        raise InvalidInputError("t0 must be a single finite number")
    t, c, g, labels, entry = _data("fixed_time_test", time, status, group, entry, timefix)
    k, G, K = whole(cause, "cause", 1), len(labels), int(c[np.argmax(c)])
    if G < 2:
        raise InvalidInputError("fixed_time_test() needs at least two groups")
    if k > K:
        raise InvalidInputError(f"no event of cause {k}")
    at, est, se, risk = np.array([t0], dtype=np.float64), np.empty(G), np.empty(G), np.empty(G)
    for j, name in enumerate(labels):
        own = g == j
        last = _core.reduce(_core.MAX, t[own])
        if t0 > last:
            raise InvalidInputError(f"t0 = {fmt.format_real(at)[0]} is beyond the follow-up of group {name} (largest observation time {fmt.format_real([last])[0]})")
        own_entry = None if entry is None else entry[own]
        times, _, F, s = _core.aalen_johansen(own_entry, t[own], c[own], K, variance)
        est[j], se[j] = (_core.step_at(times, v[:, k - 1].copy(), at)[0] for v in (F, s))
        y = _core.n_at_risk(t[own], at)
        risk[j] = (y if entry is None else _ew.ew(_ew.SUB, y, _core.n_at_risk(own_entry, at)))[0]
    v, out = _ew.ew(_ew.MUL, se, se), np.zeros(3)
    rc = lib.sc_fixed_time_chisq(G, est, v, out)
    if rc == -2:
        bad = ", ".join(name for name, x in zip(labels, v) if not x > 0)
        raise InvalidInputError(f"the variance of the estimate at t0 is 0 in group(s) {bad} (no event of cause {k} before t0, or no subject left without it): "
                                "the test is not defined at this t0")
    check(rc, "fixed_time_test")
    what = "survival" if K == 1 else f"cumulative incidence of cause {k}"
    table = Table({"group": np.array(labels, dtype=object), "survival" if K == 1 else f"cif.{k}": _ew.ew(_ew.COMPLEMENT, est) if K == 1 else est, "se": se,
                   "at_risk": risk})
    return SurvXTest(method=f"Test of equal {what} at t0 = {fmt.format_real(at)[0]} (Klein and Moeschberger 2003, eq. 7.8.5)", cause=k, t0=float(t0),
                     statistic=float(out[0]), df=int(out[1]), **{"p.value": float(out[2])}, estimates=table)
