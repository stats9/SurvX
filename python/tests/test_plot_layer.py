"""The shared layer of the figures, on a figure of step curves with bands made for these tests."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

import survx
from plot_checks import check, problems
from survx._plot import COMMON, figure
from survx._result import Result
from survx.results import Table

LONG = "Combination chemotherapy with maintenance treatment and extended follow-up"


class Curves(Result):
    _r_class, _slots = "Curves", ("groups", "panels")

    @figure(kind=("curve", "both"))
    def plot(self, d, kind="curve", mark_times=True):
        d.texts(title="Survival probability by treatment", subtitle="Kaplan-Meier estimate with pointwise 95% confidence limits", xlab="Time (years)",
                ylab="Survival probability", caption="Dashed line: median survival. Marks: censored observations.")
        d.series(self.groups)
        for j, ax in enumerate(d.panels(self.panels or (None,))):
            for i in range(len(self.groups)):
                r = np.random.default_rng(10 * j + i)
                t = np.concatenate([[0], np.sort(r.uniform(0, 5, 40))])
                s = np.cumprod(np.concatenate([[1], np.full(40, 1 - 0.01 * (1 + i % 7))]))
                d.step(ax, i, t, s)
                d.band(ax, i, t, np.maximum(s - 0.08, 0), np.minimum(s + 0.08, 1), step=True)
            d.reference_line(ax, y=0.5, label="Median" if j == 0 else None)
            ax.set_ylim(0, 1.02)
        return Table({"time": t, "value": s})


def curves(n=2, panels=None, names=None):
    return Curves(groups=names or [f"Arm {chr(65 + i)}" for i in range(n)], panels=panels)


@pytest.fixture(autouse=True)
def close():
    yield
    plt.close("all")


CASES = {
    "one_curve": (curves(1), {}), "two_curves": (curves(2), {}), "one_letter": (curves(names=["a", "b", "c"]), {}),
    "long_names": (curves(names=[LONG, LONG.replace("Combination", "Sequential"), "Placebo"]), {}), "many": (curves(14), {}),
    "one_column": (curves(3), dict(figsize=(3.35, 3.0))), "panels": (curves(3, ["Cause 1: relapse", "Cause 2: death without relapse", "Cause 3", "Cause 4", LONG]), {}),
    "long_title": (curves(2), dict(title=" ".join([LONG] * 3), caption=" ".join([LONG] * 4), ylab=LONG + " " + LONG)), "bare": (curves(2), dict(
        title=None, subtitle=None, caption=None, xlab=None, ylab=None, legend=False)), "right": (curves(4), dict(legend={"loc": "right", "title": "Treatment"})),
    "above": (curves(4), dict(legend={"loc": "above", "ncol": 2})), "small_font": (curves(2), dict(style={"font.size": 7, "xtick.labelsize": 6})),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_page_without_a_fault(case):
    x, args = CASES[case]
    check(x.plot, **args)


def test_texts_are_replaced_and_removed():
    names = ("title", "subtitle", "xlab", "ylab", "caption")
    assert curves().plot().texts["title"].get_text() == "Survival probability by treatment"
    for k in names:
        p = curves().plot(**{k: "New"})
        assert p.texts[k].get_text() == "New" and set(p.texts) == set(names)
        assert set(curves().plot(**{k: None}).texts) == set(names) - {k}


def test_layers_are_switched_off_one_by_one():
    full = curves(3).plot()
    assert len(full.bands) == 3 and len(full.lines) == 3 and [t.get_text() for t in full.legend.get_texts()] == ["Arm A", "Arm B", "Arm C", "Median"]
    no_band, no_line, no_legend = curves(3).plot(interval=False), curves(3).plot(reference=False), curves(3).plot(legend=False)
    assert not no_band.bands and len(no_band.ax.lines) == len(full.ax.lines) and no_band.legend is not None
    assert len(no_line.ax.lines) == len(full.ax.lines) - 1 and len(no_line.bands) == 3 and len(no_line.legend.get_texts()) == 3
    assert no_legend.legend is None and len(no_legend.bands) == 3
    for p in (no_band, no_line, no_legend):
        assert np.array_equal(p.lines["Arm B"][0].get_ydata(), full.lines["Arm B"][0].get_ydata())
    assert curves(1).plot(reference=False).legend is None and curves(1).plot(reference=False, legend={"title": "Arm"}).legend is not None


def test_look_of_the_curves():
    p = curves(2).plot(col=["red", "#00FF00"], lty="--", lwd=[1, 2.5], marker="o", alpha=0.4)
    a, b = (p.lines[k][0] for k in ("Arm A", "Arm B"))
    assert (a.get_color(), b.get_color(), a.get_linestyle(), b.get_linewidth(), a.get_marker()) == ("red", "#00FF00", "--", 2.5, "o")
    assert p.bands["Arm A"][0].get_alpha() == 0.4
    looks = {(q[0].get_color(), str(q[0]._unscaled_dash_pattern)) for q in curves(40).plot(legend=False).lines.values()}
    assert len(looks) == 40


def test_axes():
    p = curves().plot(xlim=(1, 3), ylim=(0.2, 1), xticks=[1, 2, 3], yticks={0.5: "half", 1: "all"}, yscale="linear")
    assert p.ax.get_xlim() == (1, 3) and p.ax.get_ylim() == (0.2, 1) and [t.get_text() for t in p.ax.get_yticklabels()] == ["half", "all"]
    p = curves().plot(yscale="percent")
    p.fig.canvas.draw()
    assert "50%" in [t.get_text() for t in p.ax.get_yticklabels()] or "40%" in [t.get_text() for t in p.ax.get_yticklabels()]
    assert curves().plot(xscale="log", xlim=(0.1, 5)).ax.get_xscale() == "log"


def test_legend_options():
    p = curves(3).plot(legend=dict(labels={"Arm A": "Control"}, order=["Arm C", "Arm A", "Arm B"], title="Group", lwd=4, fontsize=6, ncol=2))
    assert [t.get_text() for t in p.legend.get_texts()] == ["Arm C", "Control", "Arm B", "Median"] and p.legend.get_title().get_text() == "Group"
    assert p.legend.get_lines()[0].get_linewidth() == 4 and p.legend.get_texts()[0].get_fontsize() == 6
    assert [t.get_text() for t in curves(2).plot(legend=dict(labels=["x", "y"])).legend.get_texts()][:2] == ["x", "y"]
    inside = curves(2).plot(legend=dict(loc="lower left"))
    assert inside.legend.axes is inside.ax and problems(inside) == []


def test_axes_of_the_user_keep_their_title_and_size():
    fig, ax = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
    fig.suptitle("Mine")
    ax[0].set_title("Left")
    p = curves(2).plot(ax=ax[0])
    q = curves(2).plot(ax=ax[1], title="Given", caption=None)
    assert p.fig is fig and p.ax is ax[0] and tuple(fig.get_size_inches()) == (9, 4) and fig.get_suptitle() == "Mine"
    assert ax[0].get_title() == "Left" and "title" not in p.texts and q.texts["title"].get_text() == "Given"
    assert problems(p) == [] and problems(q) == []
    fig, ax = plt.subplots(1, 2, figsize=(9, 5), layout="constrained")
    r = curves(3, ["One", "Two"]).plot(ax=ax)
    assert list(r.ax) == list(ax) and problems(r) == []


@pytest.mark.parametrize("args, message", [
    (dict(col=["red", "blue", "green"]), r"col has 3 values and the figure has 2 curves \(Arm A, Arm B\); give one value, or one for every curve"),
    (dict(col="nocolour"), "col must be colours"), (dict(lty="wavy"), "lty must be a line type"), (dict(lty=["-"]), "lty has 1 values"),
    (dict(marker="nothing"), "marker must be a marker"), (dict(lwd=-1), "lwd must be positive"), (dict(alpha=2), "alpha must be a number from 0 to 1"),
    (dict(xlim=(3, 1)), "xlim must be two finite numbers, the smaller one first"), (dict(xlim=(0, 1), xscale="log"), "xlim must be positive on a log scale"),
    (dict(ylim=3), "ylim must be two"), (dict(xticks=["a"]), "xticks must be numbers"), (dict(yscale="cubic"), "yscale must be one of"),
    (dict(legend=dict(place="top")), "legend has no option 'place'"), (dict(legend=dict(labels={"Z": "z"})), "'Z', which is no curve"),
    (dict(legend=dict(labels=["x"])), "one text for each of the 2 curves"), (dict(legend=dict(order=["Arm A"])), "every curve once"),
    (dict(legend=dict(loc="nowhere")), "loc must be one of"), (dict(legend=dict(ncol=0)), "ncol must be a whole number"), (dict(legend=3), "legend must be True or False, or a dict"),
    (dict(style={"nothing": 1}), "'nothing' is no setting of matplotlib"), (dict(style=3), "style must be a dict"), (dict(style={"font.size": "x"}), "style: "),
    (dict(figsize=3), "figsize must be two positive numbers"), (dict(figsize=(1, 1)), "too small for its texts"), (dict(ax=3), "ax must be an axes object"),
    (dict(interval="no"), "interval must be True or False"), (dict(title=3), "title must be one text"), (dict(kind="x"), "kind must be one of"),
    (dict(colour="red"), "unexpected keyword argument 'colour'")])
def test_wrong_arguments_stop_before_a_figure_is_left_behind(args, message):
    with pytest.raises(survx.SurvXError, match=message):
        curves().plot(**args)
    assert plt.get_fignums() == []


def test_a_given_axes_has_no_figsize_and_the_right_number():
    _, ax = plt.subplots(1, 2)
    with pytest.raises(survx.SurvXError, match="figsize belongs to a new figure"):
        curves().plot(ax=ax[0], figsize=(3, 3))
    with pytest.raises(survx.SurvXError, match="ax holds 2 axes and the figure has 1 panel"):
        curves().plot(ax=ax)


def test_the_returned_object():
    p = curves(2).plot()
    assert repr(p) == "<figure of survx: 2 curves, 1 panel, 6.3 x 4.4 in>" and p.plot_data().names == ["time", "value"]
    import inspect
    assert list(inspect.signature(Curves.plot).parameters) == ["self", "kind", "mark_times", *COMMON]


@pytest.mark.parametrize("legend", ["below", "above", "right"])
def test_tight_box_keeps_the_page(legend):
    """Notebooks save with bbox_inches="tight": every text stays inside the picture and nothing moves against the panels."""
    import io
    import matplotlib.pyplot as plt
    import numpy as np
    import survx
    r = np.random.default_rng(1)
    d = {"time": r.exponential(2, 90), "status": r.binomial(1, 0.7, 90), "g": np.repeat(["a", "b", "c"], 30)}
    drawn = survx.km("Event(time, status) ~ g", d).plot(title="A title", caption="A caption", legend={"loc": legend}, risk_table=True)
    fig = drawn.fig
    fig.canvas.draw()
    seen = {}

    def places():
        image = fig.canvas.get_renderer()
        panel = drawn.ax.get_window_extent(image)
        return {k: np.subtract(a.get_window_extent(image).bounds, (panel.x0, panel.y0, 0, 0)) for k, a in
                (("legend", drawn.legend), *((k, drawn.texts[k]) for k in ("title", "subtitle", "caption")))}
    before = places()
    connection = fig.canvas.mpl_connect("draw_event", lambda e: seen.update(places()))
    inches = fig.get_tightbbox()
    fig.savefig(io.BytesIO(), format="png", dpi=fig.dpi, bbox_inches="tight")
    fig.canvas.mpl_disconnect(connection)
    for k, v in before.items():
        artist = drawn.legend if k == "legend" else drawn.texts[k]
        box = artist.get_window_extent().transformed(fig.dpi_scale_trans.inverted())
        assert inches.x0 - 1e-6 <= box.x0 and box.x1 <= inches.x1 + 1e-6 and inches.y0 - 1e-6 <= box.y0 and box.y1 <= inches.y1 + 1e-6, k
        if k in seen:
            np.testing.assert_allclose(seen[k], v, atol=1.0)
    plt.close(fig)
