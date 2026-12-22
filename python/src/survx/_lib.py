"""Loads the compiled core and binds every function declared in survcore.h."""
import ctypes
from pathlib import Path

from ._bindings import bind

_NAMES = ("libsurvcore.so", "libsurvcore.dylib", "survcore.dll", "libsurvcore.dll")


def _find():
    here = Path(__file__).resolve().parent
    for name in _NAMES:
        path = here / name
        if path.exists():
            return path
    raise ImportError(f"compiled core not found in {here}; reinstall survx")


lib = bind(ctypes.CDLL(str(_find())))
core_version = lib.sc_version().decode()
