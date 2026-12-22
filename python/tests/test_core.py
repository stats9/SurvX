import ctypes

import numpy as np
import pytest

import survx
import survx._legacy as legacy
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
    t = np.array([1.0, 2.0, np.nan])
    with pytest.raises(survx.NonFiniteError):
        legacy.KaplanMeier().fit(t, [1, 0, 1])
    with pytest.raises(survx.InvalidInputError):
        legacy.KaplanMeier().fit([1.0, 2.0], [1, 0, 1])
    with pytest.raises(survx.NoEventsError):
        legacy.CoxPH().fit(np.arange(5.0).reshape(-1, 1), np.arange(1.0, 6.0), np.zeros(5))
    with pytest.raises(survx.SurvXError):
        legacy.CoxPH().fit([[1.0], [2.0]], [1.0, np.inf], [1, 1])


def test_references_exist():
    for cls in (legacy.KaplanMeier, legacy.NelsonAalen, legacy.AalenJohansen, legacy.CoxPH, legacy.FineGray):
        assert cls.references and all(isinstance(r, str) and len(r) > 20 for r in cls.references)
