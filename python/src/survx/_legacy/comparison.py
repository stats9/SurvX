import numpy as np

from .._arrays import codes, ivec, vec
from .._errors import check
from .._lib import core_version, lib
from ..references import references
from .results import TestResult


def logrank_test(time, event, group, *, strata=None, rho=0.0):
    """K-sample log-rank test (Fleming-Harrington G(rho) family; rho = 0 is the log-rank test)."""
    t = vec(time, "time")
    n = t.shape[0]
    e = ivec(event, "event", n)
    g, labels = codes(group, "group", n)
    K = len(labels)
    st = codes(strata, "strata", n)[0] if strata is not None else None
    stat, df, p = np.zeros(1), np.zeros(1, dtype=np.int32), np.zeros(1)
    obs, exp, var = np.zeros(K), np.zeros(K), np.zeros(K * K)
    check(lib.sc_logrank(n, t, e, g, K, st, float(rho), stat, df, p, obs, exp, var), "logrank")
    return TestResult(float(stat[0]), int(df[0]), float(p[0]), observed=obs, expected=exp,
                      variance=var.reshape(K, K),
                      references=references(("mantel1966", "peto1972", "harrington1982")),
                      core_version=core_version)


def gray_test(time, cause, group, *, interest=1, strata=None, rho=0.0):
    """Gray's K-sample test for the cumulative incidence of the cause of interest."""
    t = vec(time, "time")
    n = t.shape[0]
    c = ivec(cause, "cause", n)
    g, labels = codes(group, "group", n)
    K = len(labels)
    st = codes(strata, "strata", n)[0] if strata is not None else None
    stat, df, p = np.zeros(1), np.zeros(1, dtype=np.int32), np.zeros(1)
    score, var = np.zeros(K), np.zeros(K * K)
    check(lib.sc_gray_test(n, t, c, g, K, st, int(interest), float(rho), stat, df, p, score, var),
          "gray_test")
    return TestResult(float(stat[0]), int(df[0]), float(p[0]), score=score, variance=var.reshape(K, K),
                      references=references(("gray1988",)), core_version=core_version)
