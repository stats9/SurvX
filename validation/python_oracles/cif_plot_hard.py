"""cif_plot() on hard data: does a figure appear, are its texts apart and inside the page, and how long does it take. pycrr and lifelines draw the same estimates.

    python validation/python_oracles/cif_plot_hard.py            about a minute
"""
import io
import sys
import time
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import survx  # noqa: E402

sys.path[:0] = [str(Path(__file__).parent), str(Path(__file__).parents[2] / "python" / "tests")]
from compare import data  # noqa: E402
from plot_checks import problems  # noqa: E402

warnings.simplefilter("ignore")


def draw(fun, check):
    a = time.perf_counter()
    try:
        r = fun()
        fig = r.fig if check else r.figure
        fig.savefig(io.BytesIO(), format="png", dpi=100)
        out = f"{1e3 * (time.perf_counter() - a):6.0f} ms" + (f"  {problems(r) or 'page without a fault'}" if check else "")
    except Exception as e:
        out = f"STOPS {type(e).__name__}: {str(e)[:90]}"
    plt.close("all")
    return out


d, big = data(300, seed=5), data(50000, seed=6)
one = {**d, "s": np.where(np.arange(300) == np.flatnonzero(d["s"] == 1)[0], 1, np.where(d["s"] == 2, 2, 0))}
cases = {"usual": d, "time x 1e-9": {**d, "t": d["t"] * 1e-9}, "time x 1e12": {**d, "t": d["t"] * 1e12}, "all at one time": {**d, "t": np.full(300, 2.0)}, "one event of cause 1": one,
         "no event": {**d, "s": 0 * d["s"]}, "all events": {**d, "s": np.maximum(d["s"], 1)}, "10 groups": {**d, "grp": np.arange(300) % 10}, "n = 50000": big}
for name, z in cases.items():
    rhs = "1" if name != "10 groups" else "grp"
    print(f"{name:22s}aj      {draw(lambda: survx.cif_plot(survx.aj(f'Event(t, s) ~ {rhs}', z), mark_times=float(np.median(z['t']))), True)}")
    for fit in ("fg", "csc", "directcif"):
        print(f"{'':22s}{fit:10s}{draw(lambda: survx.cif_plot(getattr(survx, fit)('Event(t, s) ~ x1', z), dict(x1=[-1.0, 1.0]), reference=True), True)}")
    if rhs == "1":
        import lifelines
        import pycrr
        from pycrr.plot import plot_cif
        print(f"{'':22s}lifelines {draw(lambda: lifelines.AalenJohansenFitter().fit(z['t'], z['s'], event_of_interest=1).plot(), False)}")
        if len(z["t"]) < 5000:
            print(f"{'':22s}pycrr     {draw(lambda: plot_cif(pycrr.AalenJohansen().fit(z['t'], z['s']), 1, ax=plt.subplots()[1]), False)}")
