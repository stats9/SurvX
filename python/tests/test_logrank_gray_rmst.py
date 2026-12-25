import numpy as np
import pytest
from scipy.stats import chi2

import survx
from conftest import make_cr, make_data
import reference as ref


def _groups(d, k=2, seed=0):
    return np.random.default_rng(seed).integers(0, k, len(d["time"]))


@pytest.mark.parametrize("k,rho,strat", [(2, 0, False), (3, 0, False), (2, 1, False), (3, 0.5, False), (2, 0, True), (3, 1, True)])
def test_logrank_matches_independent_implementation(k, rho, strat):
    d = make_data(n=300, seed=40 + k, ties=True)
    g = _groups(d, k, 1)
    s = np.random.default_rng(2).integers(0, 3, 300) if strat else None
    r = survx.logrank_test(d["time"], d["event"], g, strata=s, rho=rho)
    stat, df, O, E = ref.logrank_k(d["time"], d["event"], g, s, rho)
    assert r.df == df == k - 1
    np.testing.assert_allclose(r.statistic, stat, rtol=1e-10)
    np.testing.assert_allclose(r["p.value"], chi2.sf(stat, df), rtol=1e-9)
    if rho == 0:
        np.testing.assert_allclose(np.asarray(r.observed), O, rtol=1e-12)
        np.testing.assert_allclose(np.asarray(r.expected), E, rtol=1e-10)
    assert r.method == ("log-rank test" if rho == 0 else "G-rho test, rho = " + ("1" if rho == 1 else "0.5"))
    assert r.observed.names == [str(i) for i in range(k)]


def test_logrank_uses_status_greater_than_zero_and_levels_of_any_vector():
    d = make_cr(seed=41)
    g = np.where(d["x"] > 0, "treated", "control")
    r = survx.logrank_test(d["time"], d["status"], g)
    assert r.observed.names == ["control", "treated"]
    r2 = survx.logrank_test(d["time"], (d["status"] > 0).astype(int), d["x"] > 0)
    assert r2.observed.names == ["FALSE", "TRUE"] and r2.statistic == r.statistic
    r3 = survx.logrank_test(d["time"], d["status"] * 3, g)          # any positive code is an event
    assert r3.statistic == r.statistic


def test_logrank_timefix_ties_times_that_differ_by_rounding():
    t = np.array([1 / 3, 1 - 2 / 3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5])
    s = np.array([1, 1, 0, 1, 1, 0, 1, 1])
    g = np.array([0, 1, 0, 1, 0, 1, 0, 1])
    a = survx.logrank_test(t, s, g)                                  # timefix = TRUE ties the first two times
    b = survx.logrank_test(t, s, g, timefix=False)
    c = survx.logrank_test(np.round(t, 10), s, g, timefix=False)
    assert a.statistic == c.statistic and a.statistic != b.statistic


def test_pandas_categorical_group_keeps_its_level_order():
    pd = pytest.importorskip("pandas")
    d = make_data(n=200, seed=42)
    g = pd.Categorical(np.where(d["X"][:, 0] > 0, "b", "a"), categories=["b", "a", "unused"])
    r = survx.logrank_test(d["time"], d["event"], g)
    assert r.observed.names == ["b", "a"]                            # unused level dropped, order kept


def test_gray_without_competing_events_score_equals_logrank_o_minus_e_and_properties():
    d = make_data(n=300, seed=43, ties=False)
    g = (d["X"][:, 0] > 0).astype(int)
    gr = survx.gray_test(d["time"], d["event"], g)
    lr = survx.logrank_test(d["time"], d["event"], g)
    assert gr.df == 1 and gr.cause == 1 and gr.method == "Gray's test" and 0 <= gr["p.value"] <= 1
    assert abs(gr.statistic / lr.statistic - 1) < 0.05


def test_gray_competing_invariances():
    d = make_cr(seed=44, n=500)
    g = (d["x"] > 0).astype(int)
    a = survx.gray_test(d["time"], d["status"], g, cause=1)
    b = survx.gray_test(d["time"], d["status"], 1 - g, cause=1)      # relabelled groups
    c = survx.gray_test(d["time"], d["status"], g, cause=1, strata=np.zeros(500, int))
    np.testing.assert_allclose(a.statistic, b.statistic, rtol=1e-12)
    np.testing.assert_allclose(a.statistic, c.statistic, rtol=1e-12)
    e = survx.gray_test(d["time"], d["status"], g, cause=2)
    assert e.cause == 2 and e.statistic != a.statistic
    g3 = np.random.default_rng(1).integers(0, 3, 500)
    assert survx.gray_test(d["time"], d["status"], g3).df == 2


def test_rmst_matches_independent_implementation():
    d = make_data(n=300, seed=7)
    for tau in (0.5, 1.5, 3.0):
        r = survx.rmst(d["time"], d["event"], tau)
        m, se = ref.rmst_km(d["time"], d["event"], tau)
        np.testing.assert_allclose([r["rmst"], r["se"]], [m, se], rtol=1e-10)
    assert r.names == ["rmst", "se"]


@pytest.mark.parametrize("call,exc,text", [
    (lambda d: survx.logrank_test(d["time"], d["status"], np.zeros(400)), survx.InvalidInputError, "at least two groups are needed"),
    (lambda d: survx.logrank_test(d["time"], d["status"], d["x"][:-1] > 0), survx.InvalidInputError, "time, status and group must have the same length"),
    (lambda d: survx.logrank_test(d["time"], d["status"][:-1], d["x"] > 0), survx.InvalidInputError, "time, status and group must have the same length"),
    (lambda d: survx.logrank_test(d["time"], d["status"], np.where(np.arange(400) == 2, np.nan, d["x"] > 0)), survx.InvalidInputError, "group has missing values"),
    (lambda d: survx.logrank_test(d["time"], d["status"], d["x"] > 0, strata=np.where(np.arange(400) == 7, np.nan, 1.0)), survx.InvalidInputError, "strata has missing values"),
    (lambda d: survx.logrank_test(np.where(np.arange(400) == 3, np.inf, d["time"]), d["status"], d["x"] > 0), survx.InvalidInputError, "time must be finite: position 3"),
    (lambda d: survx.logrank_test(d["time"], d["status"], d["x"] > 0, rho=np.nan), survx.InvalidInputError, "rho must be one number"),
    (lambda d: survx.logrank_test(d["time"], d["status"], d["x"] > 0, rho=[0, 1]), survx.InvalidInputError, "rho must be one number"),
    (lambda d: survx.logrank_test(d["time"], ["x"] * 400, d["x"] > 0), survx.InvalidTypeError, "status must be numeric"),
    (lambda d: survx.gray_test(d["time"], d["status"], d["x"] > 0, cause=0), survx.InvalidInputError, "cause must be a whole number, 1 or larger"),
    (lambda d: survx.gray_test(d["time"], d["status"] - 1, d["x"] > 0), survx.InvalidInputError, "status must not be negative"),
    (lambda d: survx.rmst(d["time"], d["status"], 0), survx.InvalidInputError, "tau must be positive times"),
    (lambda d: survx.rmst(d["time"], d["status"], np.inf), survx.InvalidInputError, "tau must be a finite number greater than 0"),
    (lambda d: survx.rmst(-d["time"], d["status"], 1), survx.InvalidInputError, "time must be non-negative"),
    (lambda d: survx.rmst([], [], 1), survx.InvalidInputError, "time is empty"),
])
def test_precise_errors(call, exc, text):
    with pytest.raises(exc, match=text):
        call(make_cr(seed=45))


def test_result_is_a_named_list_with_a_short_report():
    d = make_cr(seed=46)
    r = survx.logrank_test(d["time"], d["status"], d["x"] > 0)
    assert isinstance(r, dict) and list(r) == ["method", "statistic", "df", "p.value", "observed", "expected"] and r.p_value == r["p.value"]
    assert repr(r).startswith("log-rank test\n  statistic = ")
