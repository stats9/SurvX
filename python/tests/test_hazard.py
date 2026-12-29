"""hazard_np() against its definitions written in NumPy: the Nelson-Aalen estimate, the kernel estimate with boundary kernels and the
cross-validation of the bandwidth; its figure and the combinations that are refused."""
import math
import warnings

import numpy as np
import pytest

import survx


def draw(n, seed, ties=False, entry=False):
    g = np.random.default_rng(seed)
    t, c = 3 * g.weibull(1.5, n), g.uniform(0, 6, n)
    time = np.minimum(t, c)
    time = np.ceil(10 * time) / 10 if ties else time
    return {"time": time, "status": (t <= c).astype(int), "entry": time * g.uniform(0, 0.6, n) if entry else np.zeros(n)}


def increments(d, entry=False):
    et = np.unique(d["time"][d["status"] == 1])
    dead = np.array([np.sum((d["time"] == t) & (d["status"] == 1)) for t in et], dtype=float)
    risk = np.array([np.sum((d["time"] >= t) & ((d["entry"] < t) | (not entry))) for t in et], dtype=float)
    return et, dead, risk


def weight(x, t, b, R, boundary):
    z = (x - t) / b
    q, side = (x / b, 1) if x < b else ((R - x) / b, -1) if x > R - b else (1, 1)
    if not boundary or q >= 1:
        return 0.75 * (1 - z * z) * (np.abs(z) <= 1)
    z = side * z
    return 12 / (1 + q) ** 4 * (z + 1) * (z * (1 - 2 * q) + (3 * q * q - 2 * q + 1) / 2) * ((z >= -1) & (z <= q + 1e-12))


def smooth(x, et, dead, risk, b, boundary):
    K = np.array([weight(a, et, b, et[-1], boundary) for a in x])
    return K @ (dead / risk) / b, np.sqrt(K ** 2 @ (dead / risk ** 2)) / b


def chosen_bandwidth(et, dead, risk, boundary):
    tau = et[risk >= max(10, 0.1 * risk[0])][-1]
    grid, x, inside = tau / 50 * 25 ** (np.arange(40) / 39), np.linspace(0, tau, 401), et <= tau
    cv = []
    for b in grid:
        h = smooth(x, et, dead, risk, b, boundary)[0]
        out = np.array([np.sum(weight(t, et, b, et[-1], boundary) * np.where(et == t, dead - 1, dead) / risk) / b for t in et[inside]])
        cv.append(np.sum((h[1:] ** 2 + h[:-1] ** 2) / 2 * np.diff(x)) - 2 * np.sum(out * (dead / risk)[inside]))
    cv = np.r_[math.inf, cv, math.inf]
    return grid[[i for i in range(40) if cv[i + 1] <= cv[i] and cv[i + 1] <= cv[i + 2]][-1]]


@pytest.mark.parametrize("ties", [False, True])
@pytest.mark.parametrize("entry", [False, True])
@pytest.mark.parametrize("boundary", [True, False])
@pytest.mark.parametrize("n", [40, 250])
def test_estimates_equal_their_definitions(n, ties, entry, boundary):
    for seed in range(4):
        d = draw(n, seed, ties, entry)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            f = survx.hazard_np("Event(time, status, entry) ~ 1" if entry else "Event(time, status) ~ 1", d, boundary=boundary)
        et, dead, risk = increments(d, entry)
        H = f.cumhaz["All patients"]
        np.testing.assert_allclose(H["cumhaz"], np.cumsum(dead / risk), rtol=1e-12)
        np.testing.assert_allclose(H["se"], np.sqrt(np.cumsum(dead / risk ** 2)), rtol=1e-12)
        h, b = f.hazard["All patients"], float(f.bandwidth["bandwidth"][0])
        assert b == pytest.approx(chosen_bandwidth(et, dead, risk, boundary), rel=1e-12)
        est, se = smooth(h["time"], et, dead, risk, b, boundary)
        np.testing.assert_allclose(h["hazard"], est, atol=1e-12)
        np.testing.assert_allclose(h["se"], se, atol=1e-12)
        ok = est > 1e-9
        np.testing.assert_allclose(h["upper"][ok], (est + 1.959963984540054 * se)[ok], rtol=1e-10)


def test_the_result_does_not_depend_on_the_unit_of_time():
    d = draw(300, 1)
    a = survx.hazard_np("Event(time, status) ~ 1", d)
    for u in (1e-9, 1e-4, 1e6, 1e12):
        b = survx.hazard_np("Event(time, status) ~ 1", {**d, "time": u * d["time"]})
        assert b.bandwidth["bandwidth"][0] == pytest.approx(u * a.bandwidth["bandwidth"][0], rel=1e-10)
        np.testing.assert_allclose(u * b.hazard["All patients"]["hazard"], a.hazard["All patients"]["hazard"], rtol=1e-9)


def test_figures_and_tables():
    pytest.importorskip("matplotlib").use("Agg")
    import matplotlib.pyplot as plt
    g = np.random.default_rng(3)
    d = draw(200, 3) | {"g": np.repeat(["a", "b"], 100)}
    d["status"] = d["status"] * g.integers(1, 3, 200)
    f = survx.hazard_np("Event(time, status) ~ g", d)
    p = f.plot(cause_names=["Relapse", "Death"], labels={"a": "New"}, risk_table=True, ylim=(0, 1))
    assert [a.get_title() for a in p.ax] == ["Relapse", "Death"] and list(p.lines) == ["New", "b"] and p.ax[0].get_ylim() == (0, 1)
    assert p.texts["subtitle"].get_text() == "Smoothed hazard, 95% pointwise intervals"
    q = f.plot("cumhaz", cause=2, conf_int=False)
    line = q.lines["a"][0]
    assert not q.bands and line.get_drawstyle() == "steps-post" and line.get_xydata()[0].tolist() == [0, 0]
    assert set(q.plot_data()["cause"]) == {2}
    assert len(f.to_frame()) == 4 * 201 and len(f.to_frame("cumhaz")) == len(np.unique(np.c_[d["time"], d["status"]][d["status"] > 0], axis=0))
    with pytest.raises(survx.InvalidInputError, match="from 1 to 2"):
        f.plot(cause=3)
    for generic in ("predict", "coef", "vcov", "residuals", "simulate"):
        with pytest.raises(survx.UndefinedMethodError, match="to_frame"):
            getattr(f, generic)()
    bare = survx.hazard_np("Event(time, status) ~ g", d, smooth=False)
    for call in (bare.plot, bare.to_frame):
        with pytest.raises(survx.InvalidInputError, match="cumhaz"):
            call()
    plt.close("all")


def test_bandwidth_beyond_half_of_the_follow_up():
    d = draw(100, 5)
    last = d["time"][d["status"] == 1].max()
    with pytest.raises(survx.InvalidInputError, match="at most half of the last event time"):
        survx.hazard_np("Event(time, status) ~ 1", d, bw=0.51 * last)
    survx.hazard_np("Event(time, status) ~ 1", d, bw=0.49 * last)
    survx.hazard_np("Event(time, status) ~ 1", d, bw=2 * last, boundary=False)
    with pytest.raises(survx.NoEventsError):
        survx.hazard_np("Event(time, none) ~ 1", d | {"none": np.zeros(100, int)})
