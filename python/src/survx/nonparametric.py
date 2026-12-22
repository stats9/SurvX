"""logrank_test(), gray_test() and rmst(): ports of r/R/nonparametric.R."""
import math

import numpy as np

from . import _format as fmt
from ._errors import InvalidInputError, check
from ._lib import lib
from ._validate import factor, finite, no_missing, numeric_vector, same_length, scalar, status_cause, whole
from .event import timefix_values
from .results import NamedVector, RList


def _times(time, timefix, name="time"):
    t = numeric_vector(time, name)
    if len(t) == 0:
        raise InvalidInputError(f"{name} is empty: at least one subject is needed")
    finite(t, name)
    if timefix:
        t, _ = timefix_values(t)
    return t


def _rho(rho):
    r = scalar(rho, "rho")
    if math.isnan(r):
        raise InvalidInputError("rho must be a number, not missing")
    return r


def _groups_strata(group, strata, n):
    codes, labels = factor(group, "group", n)
    if len(labels) < 2:
        raise InvalidInputError("at least two groups are needed")
    if strata is None:
        st = None
    else:
        st, _ = factor(strata, "strata", n)
    return codes, labels, st


def logrank_test(time, status, group, strata=None, rho=0, timefix=True):
    """K-sample log-rank test (G-rho family of Harrington and Fleming), optionally stratified.

    Same arguments, defaults and result as R's logrank_test(): `status > 0` is an event, `group` (any vector;
    levels are the sorted distinct values, or the categories of a pandas categorical) and `strata` define the
    groups and the strata, `rho = 0` is the log-rank test and `rho = 1` the Peto-Peto version, and times that
    differ only by rounding error are tied when `timefix` is true.

    Returns an RList: method, statistic, df, p.value (p_value), observed, expected (named by the group levels).
    """
    t = _times(time, timefix)
    n = len(t)
    s = numeric_vector(status, "status", allow_bool=True)
    same_length(n, s, "status")
    no_missing(s, "status")
    ev = (s > 0).astype(np.int32)
    g, labels, st = _groups_strata(group, strata, n)
    rho = _rho(rho)
    K = len(labels)
    stat, p, df = np.zeros(1), np.zeros(1), np.zeros(1, dtype=np.int32)
    obs, exp, var = np.zeros(K), np.zeros(K), np.zeros(K * K)
    check(lib.sc_logrank(n, t, ev, g, K, st, rho, stat, df, p, obs, exp, var), "logrank_test")
    method = "log-rank test" if rho == 0 else "G-rho test, rho = " + fmt.as_character_num(rho)
    return RList(method=method, statistic=float(stat[0]), df=int(df[0]), **{"p.value": float(p[0])},
                 observed=NamedVector(obs, labels), expected=NamedVector(exp, labels))


def gray_test(time, status, group, cause=1, strata=None, rho=0, timefix=True):
    """Gray's K-sample test for the cumulative incidence of cause `cause` (status 0 censored, 1, 2, ...).

    Same arguments, defaults and result as R's gray_test(). Returns an RList: method, cause, statistic, df, p.value.
    """
    t = _times(time, timefix)
    n = len(t)
    c = status_cause(status, "status", n)
    interest = whole(cause, "cause", 1)
    g, labels, st = _groups_strata(group, strata, n)
    rho = _rho(rho)
    K = len(labels)
    stat, p, df = np.zeros(1), np.zeros(1), np.zeros(1, dtype=np.int32)
    score, var = np.zeros(K), np.zeros(K * K)
    check(lib.sc_gray_test(n, t, c, g, K, st, interest, rho, stat, df, p, score, var), "gray_test")
    return RList(method="Gray's test", cause=interest, statistic=float(stat[0]), df=int(df[0]), **{"p.value": float(p[0])})


def rmst(time, status, tau):
    """Restricted mean survival time up to `tau` and its standard error from the Kaplan-Meier curve
    (`status > 0` is an event). Returns a named vector `rmst`, `se`, as R's rmst()."""
    t = numeric_vector(time, "time")
    n = len(t)
    if n == 0:
        raise InvalidInputError("time is empty: at least one subject is needed")
    s = numeric_vector(status, "status", allow_bool=True)
    same_length(n, s, "status")
    no_missing(s, "status")
    finite(t, "time")
    if np.any(t < 0):
        raise InvalidInputError(f"time must be non-negative (first negative value at position {int(np.flatnonzero(t < 0)[0])})")
    tau = scalar(tau, "tau")
    if not (math.isfinite(tau) and tau > 0):
        raise InvalidInputError(f"tau must be a finite number greater than 0, got {tau!r}")
    mean, se = np.zeros(1), np.zeros(1)
    check(lib.sc_rmst(n, t, (s > 0).astype(np.int32), tau, mean, se), "rmst")
    return NamedVector([mean[0], se[0]], ["rmst", "se"])
