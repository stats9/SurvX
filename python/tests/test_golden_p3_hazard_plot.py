"""hazard_plot() against R (golden/p3_hazard_plot.json, written by tools/export_golden_p3_hazard_plot.R): the curves, their limits and names, the
non-parametric reference, the warnings and the refused calls."""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest

import survx
from test_golden_p0 import close, one, value
from test_golden_p1 import column
from test_golden_p2 import refused

pytest.importorskip("matplotlib").use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_HAZARD_PLOT", Path(__file__).parent / "golden" / "p3_hazard_plot.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v, dtype=bool) if v and isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}
FITTED = {}


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def model(a):
    key = json.dumps(a, sort_keys=True)
    if key not in FITTED:
        a = dict(a)
        fn, formula, data = one(a.pop("model")), one(a.pop("formula")), DATA[one(a.pop("data"))]
        more = {k: value(v) for k, v in a.items()}
        if "weights" in more:
            more["weights"] = data[more["weights"]]
        for k in ("anc", "cause_offset"):
            if k in a:
                more[k] = {int(j) if k == "cause_offset" else j: one(v) for j, v in a[k].items()}
        FITTED[key] = getattr(survx, fn)(formula, data, **more)
    return FITTED[key]


def drawn(a):
    models = a["models"]
    x = {k: model(v) for k, v in models.items()} if isinstance(models, dict) else [model(v) for v in models]
    more = {k.replace(".", "_"): value(v) for k, v in (a["more"] or {}).items()}
    if a["data"] is not None:
        more["newdata"] = DATA[one(a["data"])]
    try:
        return survx.hazard_plot(x[0] if isinstance(x, list) and len(x) == 1 else x, **more).plot_data()
    finally:
        plt.close("all")


@pytest.mark.parametrize("case", of("plot"))
def test_hazard_plot_equals_r(case):
    r = case["result"]
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        t = drawn(case["args"])
    assert [str(w.message) for w in seen] == [one(w) for w in r["warnings"]]
    ref = np.array([k.endswith("(all subjects)") for k in t["curve"]])
    order = np.argsort(np.flatnonzero(~ref), kind="stable")
    # R goes through the models and then the causes, a figure of Python through its panels
    own = {c: t[c][~ref][order] for c in t.names}
    models = list(dict.fromkeys(own["model"]))
    if "cause" not in (case["args"]["more"] or {}):
        order = np.argsort([models.index(m) for m in own["model"]], kind="stable")
        own = {c: v[order] for c, v in own.items()}
    assert len(own["time"]) == one(r["rows"])
    want = r["curves"]
    assert own["model"][::7].tolist() == want["model"] and own["profile"][::7].tolist() == want["profile"]
    assert own["cause"][::7].tolist() == want["cause"]
    for c in ("time", "value", "lower", "upper"):
        close("hazard_plot", case, c, own[c][::7], want[c], 1e-8)              # the fits of the two front ends stop within rounding error of each other
    want = r["reference"]
    assert (want is None) == (not ref.any())
    if want is None:
        return
    assert set(t["curve"][ref]) == {one(want["name"])}
    panels, causes = np.array(want["panel"], dtype=object), list(dict.fromkeys(t["cause"][ref]))
    for k, panel in zip(causes, dict.fromkeys(want["panel"])):
        mine = ref & (t["cause"] == (int(panel.split()[-1]) if panel else k))
        x, y = (np.array(want[c], dtype=float)[panels == panel] for c in "xy")
        if one(case["args"]["more"]["type"]) != "hazard" if "type" in (case["args"]["more"] or {}) else False:
            if "Turnbull" not in one(want["name"]):                         # the value on the right of every corner of the step function
                last = np.r_[x[1:] > x[:-1], True]
                x, y = x[last], y[last]
        got_x, got_y = t["time"][mine], t["value"][mine]
        close("hazard_plot", case, f"reference {k} time", got_x[:len(x)], x.tolist())
        close("hazard_plot", case, f"reference {k}", got_y[:len(y)], y.tolist())
        assert len(got_x) - len(x) in (0, 1) and (got_y[len(y):] == got_y[len(y) - 1]).all()      # Python goes on to the last observed time


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    r = case["result"]
    text = one(r["message"]).replace(' = "', '="').replace("cause = does", "cause does")
    refused(lambda: drawn(case["args"]), {**case, "result": {**r, "message": [text]}})


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 80
