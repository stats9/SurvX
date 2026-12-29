"""dist_plot() against R (golden/p3_dist_plot.json, written by tools/export_golden_p3_dist_plot.R): the estimates, the points of the panels, the subtitle, the
warnings and the refused calls."""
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

GOLDEN = Path(os.environ.get("SURVX_GOLDEN_P3_DIST_PLOT", Path(__file__).parent / "golden" / "p3_dist_plot.json"))
DOC = json.loads(GOLDEN.read_text(encoding="utf-8")) if GOLDEN.exists() else {"cases": [], "datasets": {}}
DATA = {k: {c: np.array(v, dtype=bool) if v and isinstance(v[0], bool) else column(v) for c, v in d.items()} for k, d in DOC["datasets"].items()}


def of(fn):
    return [pytest.param(c, id=one(c["id"])) for c in DOC["cases"] if one(c["fn"]) == fn]


def figure(a):
    call, more = dict(a["call"]), {k: value(v) for k, v in (a["more"] or {}).items()}
    formula, data = one(call.pop("formula")), DATA[one(call.pop("data"))]
    if "model" not in call:
        return survx.dist_plot(formula, data, **more)
    if "data" in more:
        more["data"] = DATA[more["data"]]
    fn, own = one(call.pop("model")), {k: {j: one(v) for j, v in call[k].items()} if k == "anc" else value(call[k]) for k in call}
    if "weights" in own:
        own["weights"] = data[own["weights"]]
    return survx.dist_plot(getattr(survx, fn)(formula, data, **own), **more)


@pytest.fixture(autouse=True)
def closed():
    yield
    plt.close("all")


@pytest.mark.parametrize("case", of("plot"))
def test_dist_plot_equals_r(case):
    r = case["result"]
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        f = figure(case["args"])
    assert [str(w.message) for w in seen] == [one(w) for w in r["warnings"]]
    assert " ".join(f.texts["subtitle"].get_text().split()) == " ".join(one(r["subtitle"]).split())
    t, want = f.plot_data(), r["curves"]
    assert t.names == list(want)
    for k in t.names:
        if k == "group":
            assert t[k].tolist() == want[k]
        else:
            close("dist_plot", case, k, t[k], want[k], 1e-8)                       # the fits of the two front ends stop within rounding error of each other
    shown = r["shown"]
    if shown is None:
        return
    panel, group = np.array(shown["panel"]), np.array(shown["group"], dtype=object)
    x, y = (np.array(shown[k], dtype=float) for k in "xy")
    for j, ax in enumerate(f.ax, 1):
        for name, line in zip(f.lines, ax.lines):
            own = (panel == j) & (group == name)
            close("dist_plot", case, f"panel {j} x", line.get_xdata(), x[own].tolist(), 1e-12)
            close("dist_plot", case, f"panel {j} y", line.get_ydata(), y[own].tolist(), 1e-11)


@pytest.mark.parametrize("case", of("error"))
def test_refused_calls(case):
    refused(lambda: figure(case["args"]), case)


def test_the_file_of_r_results_is_there():
    assert len(DOC["cases"]) > 50
