import numpy as np

import survx
import survx._legacy as legacy
from conftest import make_data
import reference as ref


def test_km_matches_independent_implementation():
    d = make_data(n=400, seed=3)
    km = legacy.KaplanMeier().fit(d["time"], d["event"])
    r = ref.km(d["time"], d["event"])
    np.testing.assert_allclose(km.time_, r[:, 0], rtol=1e-12)
    np.testing.assert_allclose(km.n_risk_, r[:, 1], rtol=1e-12)
    np.testing.assert_allclose(km.n_event_, r[:, 2], rtol=1e-12)
    np.testing.assert_allclose(km.survival_, r[:, 3], rtol=1e-12, atol=1e-14)
    np.testing.assert_allclose(km.std_err_[:-1], r[:-1, 4], rtol=1e-10)


def test_km_weighted_and_survival_at():
    d = make_data(n=200, seed=4)
    w = np.random.default_rng(0).uniform(0.5, 2.0, 200)
    km = legacy.KaplanMeier().fit(d["time"], d["event"], weights=w)
    r = ref.km(d["time"], d["event"], w)
    np.testing.assert_allclose(km.survival_, r[:, 3], rtol=1e-12, atol=1e-12)
    assert km.survival_at(0.0)[0] == 1.0
    assert km.survival_at(km.time_[3]) == km.survival_[3]
    assert km.survival_at(km.time_[3] + 1e-9) == km.survival_[3]


def test_nelson_aalen_matches():
    d = make_data(n=300, seed=5)
    na = legacy.NelsonAalen().fit(d["time"], d["event"])
    r = ref.na(d["time"], d["event"])
    np.testing.assert_allclose(na.cumhaz_, r[:, 1], rtol=1e-12)
    np.testing.assert_allclose(na.std_err_, r[:, 2], rtol=1e-10)


def test_aalen_johansen_reduces_to_km_and_sums_to_one():
    d = make_data(n=300, seed=6)
    one = legacy.AalenJohansen().fit(d["time"], d["event"])
    km = legacy.KaplanMeier().fit(d["time"], d["event"])
    np.testing.assert_allclose(one.cif_[:, 0], 1 - km.survival_, rtol=1e-12, atol=1e-14)
    rng = np.random.default_rng(2)
    cause = d["event"] * rng.integers(1, 4, 300)
    aj = legacy.AalenJohansen().fit(d["time"], cause)
    np.testing.assert_allclose(aj.survival_ + aj.cif_.sum(axis=1), 1.0, atol=1e-12)
    assert aj.cif_.shape[1] == 3 and np.all(np.diff(aj.cif_, axis=0) >= -1e-15)


def test_rmst_equals_area_under_km():
    d = make_data(n=300, seed=7)
    tau = 1.5
    res = legacy.rmst(d["time"], d["event"], tau)
    km = ref.km(d["time"], d["event"])
    tt = np.concatenate([[0.0], km[km[:, 0] < tau, 0], [tau]])
    ss = np.concatenate([[1.0], km[km[:, 0] < tau, 3]])
    assert abs(res.mean - np.sum(np.diff(tt) * ss)) < 1e-10
    assert res.se > 0
