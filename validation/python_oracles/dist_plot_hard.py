"""dist_plot() on hard data: does a figure appear, is every point finite, and how long does it take; qq_plot() of lifelines for four fitted distributions and the
probability plot of a Weibull fit of surpyval on the same data.

    python validation/python_oracles/dist_plot_hard.py            about a minute
"""
import io
import sys
import time
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import lifelines  # noqa: E402
import numpy as np  # noqa: E402
import surpyval  # noqa: E402

import survx  # noqa: E402

sys.path[:0] = [str(Path(__file__).parent), str(Path(__file__).parents[2] / "python" / "tests")]
from compare import data  # noqa: E402
from plot_checks import problems  # noqa: E402

warnings.simplefilter("ignore")


def draw(fun, check=False):
    a = time.perf_counter()
    try:
        r = fun()
        (r.fig if check else plt.gcf()).savefig(io.BytesIO(), format="png", dpi=100)
        out = f"{1e3 * (time.perf_counter() - a):6.0f} ms"
        if check:
            bad = sum(int((~np.isfinite(v)).sum()) for ax in np.ravel(r.ax) for line in ax.lines for v in line.get_data())
            out += f"  {problems(r) or 'page without a fault'}, {bad} points not finite"
    except Exception as e:
        out = f"STOPS {type(e).__name__}: {str(e)[:110]}"
    plt.close("all")
    return out


def quantiles(z):
    axes = plt.subplots(2, 2)[1]
    for k, ax in zip(("ExponentialFitter", "WeibullFitter", "LogNormalFitter", "LogLogisticFitter"), axes.flat):
        lifelines.plotting.qq_plot(getattr(lifelines, k)().fit(z["t"], z["e"]), ax=ax)


d = data(300, seed=5)
few = np.zeros(300, int)
few[[3, 40]] = 1
apart = {**d, "x1": np.where(d["e"] == 1, 1.0, 0.0)}
cases = {"usual": d, "time x 1e-9": {**d, "t": d["t"] * 1e-9}, "time x 1e12": {**d, "t": d["t"] * 1e12}, "all at one time": {**d, "t": np.full(300, 2.0)}, "two events": {**d, "e": few},
         "no event": {**d, "e": 0 * d["e"]}, "no censoring": {**d, "e": 0 * d["e"] + 1}, "4 distinct times": {**d, "t": np.ceil(d["t"] / 4)}, "x of 1e6 sd": {**d, "x1": 1e6 + d["x1"]},
         "separated covariate": apart, "n = 50000": data(50000, seed=6)}
for name, z in cases.items():
    z = {k: z[k] for k in ("t", "e", "x1", "x2")}
    print(f"{name:20s}panels           {draw(lambda: survx.dist_plot('Event(t, e) ~ 1', z), True)}")
    for fit in ("cox", "parsurv"):
        print(f"{'':20s}residuals {fit:7s}{draw(lambda: survx.dist_plot(getattr(survx, fit)('Event(t, e) ~ x1 + x2', z)), True)}")
    print(f"{'':20s}lifelines        {draw(lambda: quantiles(z))}")
    print(f"{'':20s}surpyval         {draw(lambda: surpyval.Weibull.fit(z['t'], c=1 - z['e']).plot())}")
