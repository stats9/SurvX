"""show_versions(): what to state in a bug report."""
import importlib.metadata
import platform
import sys

from ._lib import core_version


def show_versions():
    """Prints the versions of survx, its core, Python, the platform and the packages it can use, and returns them as a dict."""
    from . import __version__
    out = {"survx": __version__, "core": core_version, "python": sys.version.split()[0], "platform": platform.platform(), "machine": platform.machine()}
    for name in ("numpy", "pandas", "polars", "matplotlib"):
        try:
            out[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            out[name] = "not installed"
    print("\n".join(f"{k:<11}: {v}" for k, v in out.items()))
    return out
