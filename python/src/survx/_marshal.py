"""Argument types for the C API: dtype, layout and writability are checked at the boundary."""
import ctypes

import numpy as np


class FitInfo(ctypes.Structure):
    _fields_ = [("loglik_init", ctypes.c_double), ("loglik", ctypes.c_double),
                ("grad_maxabs", ctypes.c_double), ("iterations", ctypes.c_int),
                ("converged", ctypes.c_int), ("flags", ctypes.c_int), ("n_events", ctypes.c_int)]


def _pointer_type(label, dtype, writable):
    dtype = np.dtype(dtype)

    class Ptr:
        @classmethod
        def from_param(cls, obj):
            if obj is None:
                return ctypes.c_void_p(None)
            if not isinstance(obj, np.ndarray):
                raise TypeError(f"{label}: expected a numpy array or None, got {type(obj).__name__}")
            if obj.dtype != dtype:
                raise TypeError(f"{label}: expected dtype {dtype}, got {obj.dtype}")
            if not obj.flags.c_contiguous:
                raise TypeError(f"{label}: array must be C-contiguous")
            if writable and not obj.flags.writeable:
                raise TypeError(f"{label}: output array must be writeable")
            return ctypes.c_void_p(obj.ctypes.data)

    Ptr.__name__ = label
    return Ptr


CD = _pointer_type("const double*", np.float64, False)
D = _pointer_type("double*", np.float64, True)
CI = _pointer_type("const int*", np.int32, False)
I = _pointer_type("int*", np.int32, True)
