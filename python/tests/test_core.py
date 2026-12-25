import ctypes

import numpy as np
import pytest

import survx
from survx._bindings import SIGNATURES
from survx._lib import lib


def test_version_and_abi():
    assert survx.core_version == "1.0.1"
    assert lib.sc_abi_version() == 1


def test_every_declared_function_is_bound():
    assert len(SIGNATURES) >= 136
    for name in SIGNATURES:
        assert getattr(lib, name).argtypes is not None


def test_error_messages_are_stable():
    for code in (-1, -2, -3, -4, -9):
        assert lib.sc_error_message(code)
    assert lib.sc_error_message(0) == b"success"


def test_boundary_rejects_wrong_dtype_and_layout():
    t = np.arange(1, 6, dtype=np.float64)
    ok = np.zeros(5, dtype=np.int32)
    out = [np.empty(5) for _ in range(5)]
    m = np.zeros(1, dtype=np.int32)
    with pytest.raises((TypeError, ctypes.ArgumentError)):
        lib.sc_kaplan_meier(5, t.astype(np.float32), ok, None, *out, m)
    with pytest.raises((TypeError, ctypes.ArgumentError)):
        lib.sc_kaplan_meier(5, t, ok.astype(np.int64), None, *out, m)
    with pytest.raises((TypeError, ctypes.ArgumentError)):
        lib.sc_kaplan_meier(5, np.arange(10.0)[::2], ok, None, *out, m)
    ro = np.empty(5)
    ro.flags.writeable = False
    with pytest.raises((TypeError, ctypes.ArgumentError)):
        lib.sc_kaplan_meier(5, t, ok, None, ro, *out[1:], m)


def test_errors_map_to_exceptions():
    d = {"time": np.arange(1.0, 7.0), "status": np.zeros(6, dtype=int), "x": np.arange(6.0), "bad": np.array([1.0, 2, 3, np.inf, 5, 6])}
    for f in (survx.cox, survx.fg):
        with pytest.raises(survx.SurvXError):
            f("Event(time, status) ~ x", d)
        with pytest.raises(survx.InvalidInputError):
            f("Event(time, status) ~ missing", d)
        with pytest.raises(survx.SurvXError):
            f("Event(bad, status) ~ x", d)


@pytest.mark.parametrize("f", [survx.cox, survx.fg])
def test_order_of_the_rows_and_units_of_a_covariate_do_not_matter(f):
    r = np.random.default_rng(8)
    n = 150
    d = {"time": np.ceil(r.exponential(5, n) * 4) / 4, "status": r.integers(0, 3 if f is survx.fg else 2, n), "x": r.normal(size=n), "z": r.normal(size=n)}
    a = f("Event(time, status) ~ x + z", d)
    o = r.permutation(n)
    b = f("Event(time, status) ~ x + z", {k: v[o] for k, v in d.items()})
    np.testing.assert_allclose(b.coef(), a.coef(), rtol=1e-9)
    np.testing.assert_allclose(b.vcov().values, a.vcov().values, rtol=1e-9)
    c = f("Event(time, status) ~ x + z", {**d, "x": 1e4 * d["x"]})
    np.testing.assert_allclose(np.asarray(c.coef()) * [1e4, 1], a.coef(), rtol=1e-7)
    assert c.loglik == pytest.approx(a.loglik, abs=1e-8)
