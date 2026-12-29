import numpy as np
import pytest

import survx
from conftest import make_cr
import reference as ref


@pytest.mark.parametrize("seed,ties,ncause", [(3, False, 2), (4, True, 2), (5, True, 1)])
def test_brier_auc_match_independent_implementation(seed, ties, ncause):
    d = make_cr(seed=seed, ties=ties)
    st = np.where(d["status"] > ncause, 0, d["status"]) if ncause == 1 else d["status"]
    for t in (0.5, 2.0, 4.0):
        b = survx.brier_score(d["time"], st, d["risk"], t)
        rb = ref.brier_ref(d["time"], st, 1, d["risk"], t)
        np.testing.assert_allclose(np.asarray(b), rb, rtol=1e-11, atol=1e-13)
        a = survx.auc_t(d["time"], st, d["risk"], t)
        np.testing.assert_allclose(a, ref.auc_ref(d["time"], st, 1, d["risk"], t), rtol=1e-11)


def test_calibration_matches_independent_implementation():
    d = make_cr(seed=6, ties=True)
    cal = survx.calibration(d["time"], d["status"], d["risk"], 2.0, groups=7)
    rows, err = ref.calibration_ref(d["time"], d["status"], 1, d["risk"], 2.0, 7)
    np.testing.assert_allclose(cal["n"], rows[:, 0])
    np.testing.assert_allclose(cal["predicted"], rows[:, 1], rtol=1e-12)
    np.testing.assert_allclose(cal["observed"], rows[:, 2], rtol=1e-11, atol=1e-13)
    np.testing.assert_allclose(cal.attrs["error"], err, rtol=1e-11)
    assert list(cal["group"]) == list(range(1, 8))
    assert cal.names == ["group", "n", "predicted", "observed"]


def test_se_names_and_intervals():
    d = make_cr(seed=7)
    b = survx.brier_score(d["time"], d["status"], d["risk"], 2.0, se=True)
    assert b.names == ["brier", "brier_null", "ipa", "se"] and b["se"] > 0
    a = survx.auc_t(d["time"], d["status"], d["risk"], 2.0, se=True, level=0.9)
    assert a.names == ["auc", "se", "lower", "upper"]
    z = 1.6448536269514722
    np.testing.assert_allclose([a["lower"], a["upper"]], [a["auc"] - z * a["se"], a["auc"] + z * a["se"]], rtol=1e-9)
    assert isinstance(survx.auc_t(d["time"], d["status"], d["risk"], 2.0), float)


def test_se_is_close_to_bootstrap_sanity_only():
    # not an exactness test: the influence-function SE takes the censoring weights as known (conservative), so it is
    # compared with the bootstrap SD within a wide band
    d = make_cr(seed=8, n=500)
    rng = np.random.default_rng(1)
    se = survx.brier_score(d["time"], d["status"], d["risk"], 2.0, se=True)["se"]
    bs = []
    for _ in range(300):
        i = rng.integers(0, 500, 500)
        bs.append(survx.brier_score(d["time"][i], d["status"][i], d["risk"][i], 2.0)["brier"])
    assert 0.7 < se / np.std(bs, ddof=1) < 1.5


def test_calibration_attributes():
    d = make_cr(seed=9)
    cal = survx.calibration(d["time"], d["status"], d["risk"], 2.0)
    assert set(cal.attrs) == {"error", "oe", "ici", "e50", "e90", "smooth", "band"}
    assert len(cal.attrs["oe"]) == 3 and cal.attrs["oe"][1] < cal.attrs["oe"][0] < cal.attrs["oe"][2]
    sm = cal.attrs["smooth"]
    assert sm is not None and np.all(np.diff(sm["predicted"]) >= 0) and len(sm) == len(d["time"])
    assert 0 <= cal.attrs["e50"] <= cal.attrs["e90"]


def test_ipa_is_one_minus_ratio_and_perfect_model_has_small_brier():
    d = make_cr(seed=10)
    b = survx.brier_score(d["time"], d["status"], d["risk"], 2.0)
    np.testing.assert_allclose(b["ipa"], 1 - b["brier"] / b["brier_null"], rtol=1e-13)
    assert b["ipa"] > 0


def test_status_may_be_bool_and_lists_work():
    d = make_cr(seed=11)
    ev = (d["status"] > 0)
    b1 = survx.brier_score(d["time"].tolist(), ev, d["risk"].tolist(), 2.0, cause=1)
    b2 = survx.brier_score(d["time"], ev.astype(int), d["risk"], 2.0)
    assert b1 == b2


@pytest.mark.parametrize("call,exc,text", [
    (lambda d: survx.brier_score(d["time"], d["status"], d["risk"][:-1], 2.0), survx.InvalidInputError, "risk must have one value per subject"),
    (lambda d: survx.brier_score(d["time"], d["status"][:-1], d["risk"], 2.0), survx.InvalidInputError, "status must have one value per subject"),
    (lambda d: survx.brier_score(d["time"], d["status"], np.where(np.arange(400) == 5, np.nan, d["risk"]), 2.0), survx.InvalidInputError, "risk must be finite: position 5"),
    (lambda d: survx.brier_score(np.where(np.arange(400) == 3, np.nan, d["time"]), d["status"], d["risk"], 2.0), survx.InvalidInputError, "time must be finite: position 3"),
    (lambda d: survx.brier_score(d["time"], d["status"] - 1, d["risk"], 2.0), survx.InvalidInputError, "status must not be negative"),
    (lambda d: survx.brier_score(d["time"], d["status"] + 0.5, d["risk"], 2.0), survx.InvalidInputError, "whole numbers"),
    (lambda d: survx.brier_score(d["time"], d["status"], d["risk"], [1.0, 2.0]), survx.InvalidInputError, "t must be one positive finite time"),
    (lambda d: survx.brier_score(d["time"], d["status"], d["risk"], np.nan), survx.InvalidInputError, "t must be finite numbers"),
    (lambda d: survx.brier_score(d["time"], d["status"], d["risk"], 2.0, cause=0), survx.InvalidInputError, "cause must be a whole number, 1 or larger"),
    (lambda d: survx.brier_score(d["time"], d["status"], d["risk"], 2.0, cause=1.5), survx.InvalidInputError, "cause must be a whole number, 1 or larger"),
    (lambda d: survx.brier_score(d["time"], d["status"], d["risk"], "2"), survx.InvalidTypeError, "t must be finite numbers"),
    (lambda d: survx.brier_score(d["time"], ["a"] * 400, d["risk"], 2.0), survx.InvalidTypeError, "status must be numeric"),
    (lambda d: survx.auc_t(d["time"], d["status"], d["risk"], 2.0, se=True, level=1.5), survx.InvalidInputError, "level must be a number between 0 and 1"),
    (lambda d: survx.auc_t(d["time"], d["status"], d["risk"], np.inf, se=True), survx.InvalidInputError, "t must be finite numbers"),
    (lambda d: survx.calibration(d["time"], d["status"], d["risk"], 2.0, groups=0), survx.InvalidInputError, "groups must be a whole number >= 2"),
    (lambda d: survx.calibration([], [], [], 2.0), survx.InvalidInputError, "time is empty"),
])
def test_precise_errors(call, exc, text):
    d = make_cr(seed=12)
    with pytest.raises(exc, match=text):
        call(d)


def test_no_events_of_the_cause_gives_missing_values_not_an_error_as_in_r():
    d = make_cr(seed=13)
    z = np.zeros(400, int)
    b = survx.brier_score(d["time"], z, d["risk"], 2.0)
    assert b["brier_null"] == 0 and np.isnan(b["ipa"])
    assert np.isnan(survx.auc_t(d["time"], z, d["risk"], 2.0))
    cal = survx.calibration(d["time"], z, d["risk"], 2.0)
    assert np.isnan(cal.attrs["ici"]) and cal.attrs["smooth"] is None


def test_calibration_without_a_curve():
    r = np.random.default_rng(4)
    risk = r.uniform(0.05, 0.9, 400)
    time, status = r.exponential(-2 / np.log1p(-risk)), r.integers(0, 5, 400) > 0
    a, b = (survx.calibration(time, status, risk, 2, smoother=k) for k in ("spline", "none"))
    assert all(np.array_equal(a[k], b[k]) for k in a.names) and np.array_equal(a.attrs["oe"], b.attrs["oe"]) and a.attrs["error"] == b.attrs["error"]
    assert b.attrs["smooth"] is None and np.isnan([b.attrs[k] for k in ("ici", "e50", "e90")]).all()
    for more, text in ((dict(band=50, rng=1), "'band' is the band of the smooth"), (dict(bandwidth=0.1), "belongs to smoother")):
        with pytest.raises(survx.SurvXError, match=text):
            survx.calibration(time, status, risk, 2, smoother="none", **more)


def test_order_of_many_times_that_differ_in_their_last_digits_only():
    """The sort of the core looks at the first bits of the times first: times that agree in them, ties, 0 and very different scales give the estimate of a comparison sort."""
    r = np.random.default_rng(11)
    n = 6000
    for time in (1 + r.integers(0, 900, n) * 2.0**-52, np.where(r.uniform(size=n) < 0.5, 1e-300, 1e300) * (1 + r.integers(0, 40, n) * 2.0**-50), np.floor(r.exponential(size=n) * 9)):
        event = r.integers(0, 2, n)
        f = survx.km("Event(t, e, timefix=FALSE) ~ 1", {"t": time, "e": event}).to_frame()
        u, at = np.unique(time, return_inverse=True)
        d, left = np.bincount(at, event), np.bincount(at)
        at_risk = n - np.r_[0, np.cumsum(left)[:-1]]
        S = np.cumprod(1 - d / at_risk)
        got = f[f["time"].isin(u)]
        np.testing.assert_allclose(got["surv"], S[np.searchsorted(u, got["time"])], rtol=1e-12, atol=1e-14)
        assert len(got) > 5
