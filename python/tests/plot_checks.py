"""Checks of a drawn figure that are the same for every plot: nothing clipped, no text on another, the legend away from the curves,
the settings of matplotlib unchanged, and the vector and bitmap files written. Used by the tests of every plotting method."""
import io

import matplotlib
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg


def _boxes(result):
    fig = result.fig
    canvas = FigureCanvasAgg(fig) if not isinstance(fig.canvas, FigureCanvasAgg) else fig.canvas
    canvas.draw()
    r = canvas.get_renderer()
    out = []

    def add(kind, t):
        if t.get_visible() and t.get_text().strip():
            out.append((kind, t.get_text(), t.get_window_extent(r)))
    for t in fig.texts:
        add("page", t)
    for leg in fig.legends + [a.get_legend() for a in fig.axes if a.get_legend()]:
        for t in [*leg.get_texts(), leg.get_title()]:
            add("legend", t)
    for ax in fig.axes:
        if not ax.get_visible():
            continue
        for t in [ax.title, ax._left_title, ax._right_title, *ax.texts]:
            add("axes", t)
        for axis in (ax.xaxis, ax.yaxis):
            add("label", axis.label)
            lo, hi = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks():
                if lo <= tick.get_loc() <= hi:
                    add("tick", tick.label1)
    return fig, r, out


def problems(result, tol=1.0):
    """The faults of the page as texts; an empty list is a figure without a fault."""
    fig, r, boxes = _boxes(result)
    w, h = fig.bbox.width, fig.bbox.height
    bad = [f"clipped: {t!r}" for _, t, b in boxes if b.x0 < -tol or b.y0 < -tol or b.x1 > w + tol or b.y1 > h + tol]
    cut = lambda a, b: min(a.x1, b.x1) - max(a.x0, b.x0) > tol and min(a.y1, b.y1) - max(a.y0, b.y0) > tol
    for i, (_, t, a) in enumerate(boxes):
        bad += [f"on each other: {t!r} and {u!r}" for _, u, b in boxes[i + 1:] if cut(a, b)]
    for ax in fig.axes:
        panel = ax.get_window_extent(r)
        bad += [f"on a panel: {t!r}" for k, t, b in boxes if k in ("page", "label") and cut(b, panel)]
        if result.legend is not None:
            leg = result.legend.get_window_extent(r)
            for name, lines in result.lines.items():
                for line in lines:
                    if line.axes is ax:
                        p = line.get_path().interpolated(20).vertices
                        p = ax.transData.transform(p[np.isfinite(p).all(axis=1)])
                        if ((p[:, 0] > leg.x0) & (p[:, 0] < leg.x1) & (p[:, 1] > leg.y0) & (p[:, 1] < leg.y1) & (p[:, 0] < panel.x1) & (p[:, 1] < panel.y1)).any():
                            bad.append(f"the legend lies on the curve {name!r}")
    return bad


def check(draw, **args):
    """Draws, looks for faults, writes the three kinds of files, and compares the global settings before and after. Returns the figure."""
    before = dict(matplotlib.rcParams)
    result = draw(**args)
    assert dict(matplotlib.rcParams) == before, "the settings of matplotlib were changed"
    assert problems(result) == []
    for kind, start in (("pdf", b"%PDF"), ("svg", b"<?xml"), ("png", b"\x89PNG")):
        f = io.BytesIO()
        result.save(f, format=kind)
        assert f.getvalue().startswith(start)
        if kind == "pdf":
            assert b"/FontFile2" in f.getvalue() and b"/Type3" not in f.getvalue(), "fonts are embedded as TrueType"
    assert dict(matplotlib.rcParams) == before
    return result
