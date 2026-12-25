"""What the golden files of the designs (P7) share: the calls, the comparison of numbers, prints and messages."""
import json
import os
import re
from pathlib import Path

import numpy as np

import survx


NUMBERS = {"NA": np.nan, "NaN": np.nan, "Inf": np.inf, "-Inf": -np.inf}


def load(name):
    path = Path(os.environ.get("SURVX_GOLDEN_" + name.upper(), Path(__file__).parent / "golden" / f"{name}.json"))
    return json.loads(path.read_text(encoding="utf-8"))["cases"] if path.exists() else []


def arguments(a):
    out = dict(a)
    if "seed" in out:
        out["rng"] = out.pop("seed")
    return out


def words(text):
    """A message or print in one form for both languages: no quotation marks, spaces and names of the types of R."""
    text = " ".join((text if isinstance(text, str) else "\n".join(text)).split())
    for a, b in (("'", ""), ('"', ""), ("TRUE", "True"), ("FALSE", "False"), ("NULL", "None"), ("strata$", "strata["), ("strata[survival]", "strata[survival"), ("strata[share]", "strata[share"), (" a list with", " a dict with"),
                 ("unknown or unnamed arguments", "unknown arguments"), ("as.data.frame()", "to_frame()"), ("1e+07", "1e7"), ("(x)", "(fit)")):
        text = text.replace(a, b)
    return re.sub(r"\s*=\s*", "=", text)


def same(got, want, rtol=1e-9, atol=1e-9, where=""):
    """Numbers, texts, dicts and lists of the golden file against those of Python."""
    if isinstance(want, dict):
        got = got if isinstance(got, dict) else {k: got[k] for k in got.names}
        assert list(got) == list(want), where
        for k in want:
            same(got[k], want[k], rtol, atol, f"{where}.{k}")
        return
    w = want if isinstance(want, list) else [want]
    if isinstance(got, dict):                                                                   # a named vector in R
        got = list(got.values())
    g = np.atleast_1d(np.asarray(got, dtype=object if got is None else None)).tolist()
    if any(isinstance(v, str) and v not in NUMBERS for v in w):
        assert [words(str(v)) for v in g] == [words(str(v)) for v in w], where
        return
    as_number = lambda v: float("nan") if v is None else NUMBERS[v] if isinstance(v, str) else float(v)
    np.testing.assert_allclose([as_number(v) for v in g], [as_number(v) for v in w], rtol=rtol, atol=atol, err_msg=where)


def call(case, **extra):
    return getattr(survx, case["fn"])(**{**arguments(case["args"]), **extra})
