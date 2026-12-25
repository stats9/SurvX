"""cif_plot() against R (golden/p3_cif_plot.json, written by tools/export_golden_p3_cif_plot.R): the curves with their names, limits, bands and the reference,
the panels, the subtitle, the warnings and the refused calls."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column
from test_golden_p3_cif import R_NAMES

pytest.importorskip("matplotlib").use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_CIF_PLOT", Path(__file__).parent / "golden" / "p3_cif_plot.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v, dtype=bool) if v and isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
FITTED, REFERENCE = {}, "Aalen-Johansen, all subjects"


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def fitted(args):
    key = json.dumps(args, sort_keys=True)
    if key not in FITTED:
        a = {k: value(v) for k, v in args.items() if v is not None}
        data = DATA[a.pop("data")]
        if "weights" in a:
            a["weights"] = data[a["weights"]]
        if "seed" in a:
            a.pop("rng")
            a["rng"] = a.pop("seed")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            FITTED[key] = getattr(survx, a.pop("model"))(a.pop("formula"), data, **a)
    return FITTED[key]


def drawn(args):
    m, use = args["models"], {R_NAMES.get(k, k).replace(".", "_"): value(v) for k, v in (args["use"] or {}).items()}
    x = {k: fitted(a) for k, a in m.items()} if isinstance(m, dict) else [fitted(a) for a in m]
    if "newdata" in use:
        use["newdata"] = DATA[use["newdata"]]
    if "seed" in use:
        use["rng"] = use.pop("seed")
    try:
        return survx.cif_plot(x[0] if isinstance(x, list) and len(x) == 1 else x, **use)
    finally:
        plt.close("all")


@pytest.mark.parametrize("case", of("plot"))
def test_figure_equals_r(case):
    r = case["result"]
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        f = drawn(case["args"])
    t, want = f.plot_data(), r["table"]
    reference = bool(value((case["args"]["use"] or {}).get("reference", False)))
    last = np.zeros(len(t), dtype=bool) if not reference else t["curve"] == REFERENCE
    rows = np.arange(len(t))
    if one(case["id"]) == "direct_order":                    # R draws the points in the order and number given, Python sorted and once
        want = {k: [v[i] for c in (0, 4) for i in (c + 1, c, c + 3)] for k, v in want.items()}
    assert len(t) == len(want["time"])
    for k in ("model", "profile", "step"):
        assert t[k].tolist() == want[k], k
    assert t["curve"][~last].tolist() == [c for c, own in zip(want["curve"], last) if not own]
    for k in ("cause", "time", "cif", "se", "lower", "upper", "band_lower", "band_upper"):
        if k in want and k in t:
            close("cif_plot", case, k, t[k][rows], want[k], 1e-9 if k in ("cause", "time") else 1e-7)
        elif k in want or k in t:                            # R leaves the band out when it is not drawn
            assert k in t and not any("dotted" in s.get_text() for s in [f.texts["subtitle"]])
    if len(np.atleast_1d(f.ax)) == len(r["panels"]) > 1 and "layout" not in (case["args"]["use"] or {}):
        assert [a.get_title() for a in f.ax] == r["panels"]
    said = " ".join(f.texts["subtitle"].get_text().split())
    assert said == " ".join(one(r["subtitle"][:1]).split())
    assert [str(w.message) for w in told] == (np.atleast_1d(value(r["told"])).tolist() if r["told"] else [])


@pytest.mark.parametrize("case", of("refused"))
def test_refused_calls(case):
    with pytest.raises(survx.SurvXError) as e:
        drawn(case["args"])
    if one(case["result"]["exact"]):
        assert str(e.value).split(": a curve needs")[0].split(": ")[-1] == one(case["result"]["message"]).split(": ")[-1]


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 40
