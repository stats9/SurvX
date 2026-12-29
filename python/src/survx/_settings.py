"""The record of what was run, kept with every result and shown by methods_used() (R: .sx_settings, .sx_record, .set_value, .mu_fmt).

The record holds the arguments as they were resolved; the texts are made only when the record is shown, so keeping it costs nothing.
"""
import inspect
import platform
import re

import numpy as np

from . import _format as fmt
from ._lib import core_version


class Record:
    """fn: name of the function; args: its resolved arguments (data left out); extra: values that the function derived; removed: rows left out
    for missing values (None: not known); seed: the whole number given to the core (None: no random numbers); seed_from: "user" for a number
    given by the user, "generator" for one drawn from a numpy Generator."""
    __slots__ = ("fn", "args", "extra", "removed", "seed", "seed_from")

    def __init__(self, fn, args, extra=None, removed=None, seed=None, seed_from=None):
        self.fn, self.args, self.extra, self.removed = fn, {k: short_value(v) for k, v in args.items()}, dict(extra or {}), removed
        self.seed, self.seed_from = seed, seed_from

    def rows(self):
        from . import __version__
        out = {"survx version": __version__, "core version": core_version, "Python version": platform.python_version(),
               "NumPy version": np.__version__}
        if self.removed is not None:
            out["rows removed for missing values"] = text_value(self.removed)
        for k, v in self.args.items():
            out[k] = text_value(v)
        for k, v in self.extra.items():
            out[k] = text_value(short_value(v))
        if self.seed_from is not None or "rng" in self.args:
            out.pop("rng", None)
            out["seed"] = text_value(self.seed)
            out["seed chosen by"] = {None: "nobody: no random numbers were used", "user": "the user",
                                     "generator": "the generator given as rng"}.get(self.seed_from, self.seed_from)
        return out


def short_value(v, depth=0):
    """One argument in the short form that is kept: short vectors and texts as they are, kind and size of data and long vectors."""
    if v is None or isinstance(v, (bool, int, float, str, np.generic)):
        return v
    if isinstance(v, np.random.Generator):
        return "<numpy.random.Generator>"
    if getattr(v, "_r_class", None) == "sx_model":
        return v.code()
    if callable(v):
        return f"<function {getattr(v, '__qualname__', type(v).__name__)}>"
    if hasattr(v, "columns") and hasattr(v, "shape"):
        return f"<data frame, {v.shape[0]} x {v.shape[1]}>"
    if isinstance(v, dict):
        return f"<dict, length {len(v)}>" if depth or len(v) > 12 else {k: short_value(x, depth + 1) for k, x in v.items()}
    a = np.asarray(v) if not isinstance(v, (list, tuple)) or all(np.isscalar(x) for x in v) else None
    if a is None:
        return f"<list, length {len(v)}>" if depth or len(v) > 12 else [short_value(x, depth + 1) for x in v]
    if a.ndim > 1:
        return f"<{a.dtype} array, {' x '.join(map(str, a.shape))}>"
    return f"<{a.dtype}, length {a.shape[0]}>" if a.ndim and a.shape[0] > 20 else a.reshape(-1).tolist()


def code_value(v):
    """One argument as it is written in a call; data, fits and long vectors by their kind and size in angle brackets."""
    if getattr(v, "_r_class", None) == "sx_model":
        return v.code()
    if v is None or isinstance(v, (bool, int, float, str)):
        return repr(v)
    if isinstance(v, np.generic):
        return repr(v.item())
    if isinstance(v, dict) and len(v) <= 12:
        return "{" + ", ".join(f"{k!r}: {code_value(x)}" for k, x in v.items()) + "}"
    if isinstance(v, (list, tuple)) and len(v) <= 12:
        return "[" + ", ".join(code_value(x) for x in v) + "]"
    if getattr(v, "_r_class", None):
        return f"<{type(v).__name__}>"
    v = short_value(v)
    return v if isinstance(v, str) else repr(v)


def call_text(fn, given):
    """The call of a public function: the arguments that differ from their defaults, in the order of the signature; given: the arguments as they came in."""
    out = []
    for k, p in inspect.signature(fn).parameters.items():
        v = given[k]
        if p.default is not inspect.Parameter.empty and (v is p.default or type(v) is type(p.default) and v == p.default):
            continue
        text = "data" if k == "data" else code_value(v)
        out.append(text if k in ("x", "formula") or k == "data" and "formula" in given else f"{k}={text}")
    return f"{fn.__name__}({', '.join(out)})"


def text_value(v):
    """One value as text, written as R writes it."""
    if v is None:
        return "NULL"
    if isinstance(v, dict):
        return "list(" + ", ".join(f"{k} = {text_value(x)}" for k, x in v.items()) + ")"
    if isinstance(v, list):
        if any(isinstance(x, (list, dict)) for x in v):
            return "list(" + ", ".join(text_value(x) for x in v) + ")"
        if v and all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in v):
            items = fmt.format_real(v, digits=15, trim=True)
        else:
            items = [text_value(x) for x in v]
        return "character(0)" if not items else items[0] if len(items) == 1 else "c(" + ", ".join(items) + ")"
    if isinstance(v, (bool, np.bool_)):
        return "TRUE" if v else "FALSE"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return fmt.as_character_num(v)
    return re.sub(r"\s+", " ", str(v))
