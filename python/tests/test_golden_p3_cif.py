"""cif_data() for every kind of model and for lists of models, against R (golden/p3_cif.json, written by tools/export_golden_p3_cif.R)."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, num, one, value
from test_golden_p1 import column

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_CIF", Path(__file__).parent / "golden" / "p3_cif.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v, dtype=bool) if v and isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
R_NAMES = {"conf.int": "conf_int"}


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(args):
    a = {k: {int(s): one(f) for s, f in v.items()} if k == "cause_offset" else value(v) for k, v in args.items() if v is not None}
    data = DATA[a.pop("data")]
    if isinstance(a.get("weights"), str):
        a["weights"] = data[a["weights"]]
    if "seed" in a:
        a.pop("rng")                                   # "core" in R: the same draws with that seed
        a["rng"] = a.pop("seed")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return getattr(survx, a.pop("model"))(a.pop("formula"), data, **a)


def called(args):
    m, use = args["models"], {R_NAMES.get(k, k): value(v) for k, v in (args["use"] or {}).items()}
    x = {k: fitted(a) for k, a in m.items()} if isinstance(m, dict) else [fitted(a) for a in m]
    if "newdata" in use:
        use["newdata"] = DATA[use["newdata"]]
    if "seed" in use:
        use["rng"] = use.pop("seed")
    return survx.cif_data(x[0] if isinstance(x, list) and len(x) == 1 else x, **use)


@pytest.mark.parametrize("case", of("cif_data"))
def test_curves_equal_r(case):
    r, name = case["result"], one(case["id"])
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        t = called(case["args"])
    want = r["table"]
    assert t.names == list(want)
    for k, v in want.items():
        if k in ("model", "profile"):
            assert t[k].tolist() == v, k
        elif k == "method":
            assert t[k].tolist() == [s.replace(", refitted in R", "") for s in v]
        elif k == "step":
            assert t[k].tolist() == v
        else:
            rtol = 1e-9 if k in ("cause", "time") else 1e-6 if "alone_censoring" in name or "truncation" in name else 1e-7
            close("cif_data", case, k, t[k], v, rtol)
    assert t.attrs["description"] == one(r["description"]) and t.attrs["level"] == one(r["level"])
    assert t.attrs.get("seed") == one(r["seed"])
    close("cif_data", case, "risk_time", t.attrs["risk_time"], r["risk_time"])
    assert (t.attrs["risk_entry"] is None) == (r["risk_entry"] is None)
    assert (None if t.attrs["groups"] is None else t.attrs["groups"].tolist()) == r["groups"]
    texts = [str(w.message) for w in told]
    want = [s.replace("; do not read", "; do not read") for s in np.atleast_1d(value(r["told"])).tolist()] if r["told"] else []
    assert texts == want


@pytest.mark.parametrize("case", of("refused"))
def test_refused_calls_equal_r(case):
    with pytest.raises(survx.SurvXError) as e:
        called(case["args"])
    if one(case["result"]["exact"]):
        assert str(e.value).split(": a curve needs")[0].split(": ")[-1] == one(case["result"]["message"]).split(": ")[-1]
