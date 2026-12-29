"""Accuracy and speed of the Python package against published Python packages.

    python validation/python_oracles/compare.py [section ...]      all sections, or those named
    python validation/python_oracles/compare.py --list             names of the sections
    python validation/python_oracles/compare.py --report           table of all stored results

Oracles: lifelines, scikit-survival, statsmodels, comprisk, pycmprsk, pycrr, insurance-competing-risks, SurvivalEVAL, survml, surpyval, gen_surv (a missing package is reported, its rows are skipped). Every section is
independent and stores results/<section>.json at once, so an interrupted run is continued by naming the sections that are left. Both sides
get the same prepared arrays; the time is the minimum of repeated runs of the call alone (building data frames is not timed). `note` gives
the settings that make both sides estimate the same quantity; the conclusions are in the register of oracles."""
import contextlib
import inspect
import io
import json
import os
import pathlib
import platform
import sys
import time
import warnings
from importlib import import_module, metadata, util

import numpy as np
import pandas as pd

import survx

warnings.filterwarnings("ignore")
HERE = pathlib.Path(__file__).parent
OUT = pathlib.Path(os.environ.get("SURVX_VALIDATION_OUT", HERE)) / "results"       # the results of a run of validate_python.py are kept apart
ROWS = []


def package(name):
    try:
        return import_module(name)
    except ImportError as e:
        print(f"  {name}: not available ({e})")
        return None


def data(n, seed=1, ties=False):
    g = np.random.default_rng(seed)
    x1, x2, grp, site = g.normal(size=n), g.binomial(1, 0.4, n).astype(float), g.integers(0, 3, n), g.integers(0, 4, n)
    h1, h2 = 0.12 * np.exp(0.5 * x1 - 0.4 * x2 + 0.1 * site), 0.07 * np.exp(-0.3 * x1 + 0.3 * x2)
    t, c = g.exponential(1 / (h1 + h2)), g.uniform(1, 15, n)
    s = np.where(t <= c, 1 + (g.uniform(size=n) > h1 / (h1 + h2)), 0)
    t = np.minimum(t, c)
    if ties:
        t = np.ceil(t * 4) / 4
    t = np.round(t, 6)                                                         # no times that differ by less than the rule for rounding error (survival::aeqSurv) used by SurvX
    entry = np.round(t * g.uniform(0, 0.4, n), 7)
    return dict(t=t, s=s, e=(s > 0).astype(int), x1=x1, x2=x2, grp=grp, site=site, entry=entry, w=g.uniform(0.5, 2, n), id=np.arange(n) // 3)


def fastest(fun, budget=0.5, most=10):
    """Minimum time over repeated runs (at least 2, at most `most`, about `budget` seconds in all)."""
    best, start, k = np.inf, time.perf_counter(), 0
    while k < 2 or (k < most and time.perf_counter() - start < budget):
        a = time.perf_counter()
        out = fun()
        best, k = min(best, time.perf_counter() - a), k + 1
        if best > 20:
            break
    return best, out


def compare(quantity, oracle, n, ours, theirs, values, note=""):
    """values(ours, theirs) -> {quantity: (survx, oracle)}."""
    try:
        ta, a = fastest(ours)
        tb, b = fastest(theirs)
        for q, (u, v) in values(a, b).items():
            u, v = np.ravel(np.asarray(u, float)), np.ravel(np.asarray(v, float))
            ok = np.isfinite(u) & np.isfinite(v)
            d = np.abs(u[ok] - v[ok])
            size = np.abs(v[ok])
            if q == "loglik":
                note = f"{note + '; ' if note else ''}loglik SurvX - oracle {(u - v)[0]:.1e}"
            ROWS.append(dict(what=quantity, quantity=q, oracle=oracle, n=n, values=int(ok.sum()), left_out=int((~ok).sum()), abs=float(d.max()) if d.size else None,
                             rel=float((d[size > 1e-10] / size[size > 1e-10]).max()) if (size > 1e-10).any() else None, survx_ms=1e3 * ta, oracle_ms=1e3 * tb, note=note))
            show(ROWS[-1])
    except Exception as e:                                                     # an oracle that stops is a result, too
        ROWS.append(dict(what=quantity, oracle=oracle, n=n, error=f"{type(e).__name__}: {str(e)[:300]}", note=note))
        show(ROWS[-1])


def show(r):
    if "methods" in r:
        for k, v in r["methods"].items():
            print(f"{r['what']:24s} n={r['n']:<6d} {r['ntree']} trees, leaf {r['leaf']:<3d} {k:26s} " + (f"ERROR {v}" if isinstance(v, str) else f"mse {v['mse']:.5f} (se {v['se']:.5f})  {v['ms']:9.1f} ms"), flush=True)
        return
    if "error" in r:
        print(f"{r['what']:24s} {r['oracle']:16s} n={r['n']:<6d} ERROR {r['error'][:150]}")
        return
    f = lambda v: "      -" if v is None else f"{v:7.0e}"
    print(f"{r['what']:24s} {r['quantity']:13s} {r['oracle']:16s} n={r['n']:<6d} abs {f(r['abs'])} rel {f(r['rel'])}  {r['survx_ms']:9.2f} ms {r['oracle_ms']:9.2f} ms  x{r['oracle_ms'] / r['survx_ms']:<7.1f}"
          f"{' left out ' + str(r['left_out']) if r['left_out'] else ''} {r['note']}")


SIZES = ((500, True), (5000, False), (50000, False))
val = lambda o: np.asarray(getattr(o, "values", o), float)
at = lambda x, y, q, first: np.r_[first, y][np.searchsorted(x, q, side="right")]        # step function


def km():
    ll, sk, sm = package("lifelines"), package("sksurv.nonparametric"), package("statsmodels.duration.api")
    for n, ties in SIZES:
        d = data(n, ties=ties)
        ours = lambda: survx.km("Event(t, e) ~ 1", d).to_frame()
        if ll:
            def lines(a, k):
                q, f = a["time"].to_numpy(), k.survival_function_.iloc[:, 0]
                return {"surv": (a["surv"], at(f.index.to_numpy(), f.to_numpy(), q, 1.0))}
            compare("km", "lifelines", n, ours, lambda: ll.KaplanMeierFitter().fit(d["t"], d["e"]), lines)
        if sk:
            compare("km", "scikit-survival", n, ours, lambda: sk.kaplan_meier_estimator(d["e"] == 1, d["t"]), lambda a, b: {"surv": (a["surv"], at(b[0], b[1], a["time"].to_numpy(), 1.0))})
        if sm:
            compare("km", "statsmodels", n, ours, lambda: sm.SurvfuncRight(d["t"], d["e"]),
                    lambda a, b: {"surv": (a["surv"], at(b.surv_times, b.surv_prob, a["time"].to_numpy(), 1.0)), "se": (a["se"], at(b.surv_times, b.surv_prob_se, a["time"].to_numpy(), 0.0))})


def aj():
    ll, sk, cr, pc, pr, ic = package("lifelines"), package("sksurv.nonparametric"), package("comprisk"), package("pycmprsk"), package("pycrr"), package("insurance_competing_risks")
    for n, ties in SIZES:
        d = data(n, ties=ties)
        ours = lambda: survx.aj("Event(t, s) ~ 1", d).to_frame()
        aalen = lambda: survx.aj("Event(t, s) ~ 1", d, variance="aalen").to_frame()
        q = lambda a: a["time"].to_numpy()
        if ll:
            compare("aj", "lifelines", n, ours, lambda: ll.AalenJohansenFitter(calculate_variance=False).fit(d["t"], d["s"], event_of_interest=1),
                    lambda a, b: {"cif": (a["cif.1"], at(b.cumulative_density_.index.to_numpy(), b.cumulative_density_.iloc[:, 0].to_numpy(), q(a), 0.0))}, "lifelines moves tied times at random" if ties else "")
        if sk:
            compare("aj", "scikit-survival", n, ours, lambda: sk.cumulative_incidence_competing_risks(d["s"], d["t"]),
                    lambda a, b: {"cif": (np.r_[a["cif.1"], a["cif.2"]], np.r_[at(b[0], b[1][1], q(a), 0.0), at(b[0], b[1][2], q(a), 0.0)])})
        if cr:
            def curves(a, b):
                v = [b.curves_[(None, k)].evaluate(q(a)) for k in (1, 2)]
                return {"cif": (np.r_[a["cif.1"], a["cif.2"]], np.r_[v[0][0], v[1][0]]), "se": (np.r_[a["se.1"], a["se.2"]], np.sqrt(np.r_[v[0][1], v[1][1]]))}
            compare("aj, aalen variance", "comprisk", n, aalen, lambda: cr.CumulativeIncidence().fit(d["t"], d["s"]), curves, "the same variance without ties only" if ties else "")
            if ties:                                                          # the variance of an increment in comprisk is d (Y - d) / {Y^2 (Y - 1)}, without covariance
                compare("formula of comprisk", "comprisk", n, lambda: delta_method_se(d["t"], d["s"], np.unique(d["t"][d["s"] > 0]), "cuminc"), lambda: cr.CumulativeIncidence().fit(d["t"], d["s"]),
                        lambda a, b: {"se": (a.T.ravel(), curves(ours(), b)["se"][1])}, "numpy, not SurvX: reproduces the variance of comprisk")
                compare("aj, greenwood", "own formula", n, ours, lambda: delta_method_se(d["t"], d["s"], np.unique(d["t"][d["s"] > 0]), "greenwood"),
                        lambda a, b: {"se": (np.r_[a["se.1"], a["se.2"]], b.T.ravel())}, "numpy, not a package")
        if pc:
            def steps(a, b):
                v = [[np.array([z[np.flatnonzero(b[key].time <= u)[-1]] for u in q(a)[:2000]]) for z in (b[key].est, b[key].var)] for key in b.keys()]
                return {"cif": (np.r_[a["cif.1"][:2000], a["cif.2"][:2000]], np.r_[v[0][0], v[1][0]]), "se": (np.r_[a["se.1"][:2000], a["se.2"][:2000]], np.sqrt(np.r_[v[0][1], v[1][1]]))}
            compare("aj, aalen variance", "pycmprsk", n, aalen, lambda: pc.cuminc(d["t"], d["s"]), steps, "first 2000 times")
        if pr and n <= 5000:
            compare("aj", "pycrr", n, ours, lambda: pr.AalenJohansen().fit(d["t"], d["s"]), lambda a, b: {"cif": (np.r_[a["cif.1"], a["cif.2"]], np.r_[b.predict(1, q(a))[1], b.predict(2, q(a))[1]])})
        if ic and n <= 5000:
            compare("aj", "insurance-competing-risks", n, ours, lambda: [ic.AalenJohansenFitter().fit(d["t"], d["s"], event_of_interest=k) for k in (1, 2)],
                    lambda a, b: {"cif": (np.r_[a["cif.1"], a["cif.2"]], np.r_[b[0].predict(q(a)), b[1].predict(q(a))])}, "at the event times; between them it interpolates")
        if ties:                                                              # without censoring the incidence is a proportion with the variance F (1 - F) / n
            z, truth = dict(t=d["t"], s=np.where(d["s"] == 0, 1, d["s"])), lambda a: np.sqrt(a["cif.1"] * (1 - a["cif.1"]) / n)
            full = lambda: survx.aj("Event(t, s) ~ 1", z).to_frame()
            compare("aj, no censoring", "F (1 - F) / n", n, full, lambda: None, lambda a, b: {"se": (a["se.1"], truth(a))}, "exact variance, not a package")
            if pr:
                compare("formula, no censoring", "pycrr", n, full, lambda: pr.AalenJohansen().fit(z["t"], z["s"]), lambda a, b: {"se": (truth(a), np.sqrt(b._tables[1]["var"][1:]))}, "exact standard error against that of the package")
            if ic:
                def own_se(b, f):                                              # from its limits: log(-log(1 - F)) -+ 1.96 se / {F (-log(1 - F))}
                    lo, up = (np.log(-np.log1p(-b.confidence_intervals_[c].to_numpy()[1:])) for c in ("lower", "upper"))
                    return (up - lo) / 2 / 1.959963984540054 * f * -np.log1p(-f)
                compare("formula, no censoring", "insurance-competing-risks", n, full, lambda: ic.AalenJohansenFitter().fit(z["t"], z["s"]),
                        lambda a, b: {"se": tuple(v[:-1] for v in (truth(a).to_numpy(), own_se(b, a["cif.1"].to_numpy())))}, "exact standard error against that of the package")


def delta_method_se(t, s, q, form):
    """Standard errors of both cumulative incidences at the times q, written out from the definition: Var F_k(t) = sum_j g' V_j g, with
    g_l = I(l = k) S(t_j-) - {F_k(t) - F_k(t_j)} / {1 - dL(t_j)} and V_j the covariance of the hazard increments d_l / Y at t_j."""
    u = np.unique(t[s > 0])
    Y = (t[None, :] >= u[:, None]).sum(1).astype(float)
    D = np.stack([((t[None, :] == u[:, None]) & (s == k)).sum(1) for k in (1, 2)], 1).astype(float)
    h = D / Y[:, None]
    S = np.r_[1.0, np.cumprod(1 - h.sum(1))]
    F = np.cumsum(S[:-1, None] * h, 0)
    if form == "greenwood":                                                   # {diag(d) Y - d d'} / Y^3
        V = (np.einsum("jk,kl->jkl", D * Y[:, None], np.eye(2)) - np.einsum("jk,jl->jkl", D, D)) / Y[:, None, None] ** 3
    else:                                                                     # diag{d_l (Y - d_l) / (Y - 1)} / Y^2: comprisk, pycmprsk and cmprsk::cuminc, no covariance of the causes
        V = np.einsum("jk,kl->jkl", D * (Y[:, None] - D) / np.maximum(Y - 1, 1)[:, None], np.eye(2)) / Y[:, None, None] ** 2
    out = np.empty((len(q), 2))
    for i, m in enumerate(np.searchsorted(u, q, side="right")):
        for k in (0, 1):
            rest = 1 - h[:m].sum(1)
            back = np.divide(F[m - 1, k] - F[:m, k], rest, out=np.zeros(m), where=rest > 0)
            g = (np.arange(2)[None, :] == k) * S[:m, None] - back[:, None]
            out[i, k] = np.sqrt(np.einsum("jk,jkl,jl->", g, V[:m], g))
    return out


def tests():
    ls, sk, sm, pc = package("lifelines.statistics"), package("sksurv.compare"), package("statsmodels.duration.survfunc"), package("pycmprsk")
    pr, ic = package("pycrr"), package("insurance_competing_risks")
    for n, ties in SIZES:
        d = data(n, ties=ties)
        lr = lambda **k: survx.logrank_test(d["t"], d["e"], d["grp"], **k)
        if ls:
            compare("logrank_test", "lifelines", n, lr, lambda: ls.multivariate_logrank_test(d["t"], d["grp"], d["e"]), lambda a, b: {"statistic": (a["statistic"], b.test_statistic), "p": (a["p.value"], b.p_value)})
            two = d["grp"] < 2
            a1, a2 = two & (d["grp"] == 0), two & (d["grp"] == 1)
            compare("fixed_time_test", "lifelines", n, lambda: survx.km("Event(t, e) ~ grp", {k: v[two] for k, v in d.items()}).to_frame(),
                    lambda: ls.survival_difference_at_fixed_point_in_time_test(5.0, ll_fit(d, a1), ll_fit(d, a2)), lambda a, b: {"statistic": (loglog_test(a, 5.0), b.test_statistic)},
                    "lifelines tests log(-log S); the same statistic from the estimates and standard errors of km()")
        if sk:
            y = np.array(list(zip(d["e"] == 1, d["t"])), dtype=[("e", bool), ("t", float)])
            compare("logrank_test", "scikit-survival", n, lr, lambda: sk.compare_survival(y, d["grp"]), lambda a, b: {"statistic": (a["statistic"], b[0]), "p": (a["p.value"], b[1])})
        if sm:
            compare("logrank_test", "statsmodels", n, lr, lambda: sm.survdiff(d["t"], d["e"], d["grp"]), lambda a, b: {"statistic": (a["statistic"], b[0]), "p": (a["p.value"], b[1])})
            compare("logrank_test, strata", "statsmodels", n, lambda: lr(strata=d["site"]), lambda: sm.survdiff(d["t"], d["e"], d["grp"], strata=d["site"]), lambda a, b: {"statistic": (a["statistic"], b[0])})
            compare("logrank_test, rho = 1", "statsmodels", n, lambda: lr(rho=1), lambda: sm.survdiff(d["t"], d["e"], d["grp"], weight_type="fh", fh_p=1), lambda a, b: {"statistic": (a["statistic"], b[0])})
        if pc:
            compare("gray_test", "pycmprsk", n, lambda: survx.gray_test(d["t"], d["s"], d["grp"]), lambda: pc.cuminc(d["t"], d["s"], d["grp"]), lambda a, b: {"statistic": (a["statistic"], b.tests[0][0]), "p": (a["p.value"], b.tests[0][1])},
                    "pycmprsk also computes the curves and the test of cause 2")
        for name, m in (("pycrr", pr), ("insurance-competing-risks", ic)):
            if m and n <= (5000 if m is pr else 500):
                compare("gray_test", name, n, lambda: survx.gray_test(d["t"], d["s"], d["grp"]), lambda: m.gray_test(d["t"], d["s"], d["grp"]), lambda a, b: {"statistic": (a["statistic"], b.statistic)}, "another statistic")


def ll_fit(d, rows):
    return package("lifelines").KaplanMeierFitter().fit(d["t"][rows], d["e"][rows])


def loglog_test(a, t0):
    r = [a[(a["group"].astype(str) == g) & (a["time"] <= t0)].iloc[-1] for g in ("0", "1")]
    z = [np.log(-np.log(v["surv"])) for v in r]
    var = [(v["se"] / v["surv"] / np.log(v["surv"])) ** 2 for v in r]
    return (z[0] - z[1]) ** 2 / (var[0] + var[1])


def rmst():
    u = package("lifelines.utils")
    if not u:
        return
    for n, ties in SIZES:
        d = data(n, ties=ties)
        compare("rmst", "lifelines", n, lambda: survx.rmst(d["t"], d["e"], 8.0), lambda: u.restricted_mean_survival_time(ll_fit(d, slice(None)), t=8.0), lambda a, b: {"rmst": (val(a)[0], b)}, "lifelines gives no standard error")


def hazard():
    """Nelson-Aalen and the smoothed hazard. lifelines has the plain Epanechnikov kernel (no boundary kernels, no choice of the bandwidth), computed at the
    observed times, with limits on the log scale. Its default spreads tied events over the risk set; nelson_aalen_smoothing=False is the usual estimate."""
    ll, sk, sp = package("lifelines"), package("sksurv.nonparametric"), package("surpyval")
    for n, ties in SIZES:
        d = data(n, ties=ties)
        frame = dict(t=d["t"], e=d["e"], entry=d["entry"])
        for entry in (False, True):
            rhs, more = ("Event(t, e, entry) ~ 1", dict(entry=d["entry"])) if entry else ("Event(t, e) ~ 1", {})
            ours = lambda: survx.hazard_np(rhs, frame, smooth=False).cumhaz["All patients"]
            what = "nelson-aalen" + (", entry" if entry else "")
            if ll:
                fit = lambda: ll.NelsonAalenFitter(nelson_aalen_smoothing=False).fit(d["t"], d["e"], **more)
                compare(what, "lifelines", n, ours, fit, lambda a, b: {"cumhaz": (a["cumhaz"], at(b.cumulative_hazard_.index.values, b.cumulative_hazard_.values[:, 0], a["time"], 0)),
                        "se": (a["se"], np.sqrt(at(b._cumulative_sq.index.values, b._cumulative_sq.values, a["time"], 0))),
                        "se, its formula": (np.sqrt(np.cumsum(a["n.event"] * (a["n.risk"] - a["n.event"]) / a["n.risk"] ** 3)), np.sqrt(at(b._cumulative_sq.index.values, b._cumulative_sq.values, a["time"], 0)))},
                        "without spreading of ties; its variance sums d(Y - d)/Y^3")
            if sk and not entry:
                compare(what, "scikit-survival", n, ours, lambda: sk.nelson_aalen_estimator(d["e"] > 0, d["t"]), lambda a, b: {"cumhaz": (a["cumhaz"], at(b[0], b[1], a["time"], 0))})
            if sp:
                left = dict(tl=d["entry"]) if entry else {}
                compare(what, "surpyval", n, ours, lambda: sp.NelsonAalen.fit(d["t"], c=1 - d["e"], **left), lambda a, b: {"cumhaz": (a["cumhaz"], b.Hf(a["time"]))})
        if ll and n <= 5000:                                                  # a matrix of all times by all event times: 50000 subjects need about 15 GB
            b, naf = 2.0, ll.NelsonAalenFitter(nelson_aalen_smoothing=False).fit(d["t"], d["e"])

            def plain():                                                     # both sides at the times of lifelines
                et, dead, risk = survx.hazard.event_counts(np.ascontiguousarray(d["t"]), d["e"].astype(np.int32), 1)
                return et, dead, risk
            x = naf.timeline
            et, dead, risk = plain()

            def ours():
                h, se, used = np.empty(len(x)), np.empty(len(x)), np.zeros(1)
                assert survx._lib.lib.sc_kernel_hazard(len(et), et, dead, risk, b, 0, len(x), np.ascontiguousarray(x, dtype=float), h, se, used) == 0
                return h, *survx._core.log_limits(h, se, 1.959963984540054)
            theirs = lambda: (naf.smoothed_hazard_(b).values[:, 0], naf.smoothed_hazard_confidence_intervals_(b).values)
            compare("smoothed hazard", "lifelines", n, ours, theirs, lambda a, o: {"hazard": (a[0], o[0]), "upper": (a[2], o[1][:, 0]), "lower": (a[1], o[1][:, 1])},
                    "plain kernel at all observed times, bandwidth 2")


def hazard_plot():
    """The curves behind hazard_plot(): hazard and cumulative hazard of a fitted distribution with their limits at 201 times (no fit in the time), and the
    whole figure of a cumulative hazard, drawn into a file in memory. lifelines has limits by the delta method on the scale of the estimate; those of
    SurvX are on the log scale, so the standard errors are compared."""
    import io

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ll, sp = package("lifelines"), package("surpyval")
    z = 1.959963984540054
    theirs = {"weibull": "WeibullFitter", "exponential": "ExponentialFitter", "lognormal": "LogNormalFitter", "loglogistic": "LogLogisticFitter"}
    parametric = {"weibull": "Weibull", "exponential": "Exponential", "lognormal": "LogNormal", "loglogistic": "LogLogistic", "gompertz": "Gompertz"}
    for n, ties in SIZES:
        d = data(n, ties=ties)
        x = np.linspace(0, d["t"].max(), 202)[1:]
        for name in parametric:
            fit = survx.parsurv("Event(t, e) ~ 1", d, baseline=name)

            def ours(limits=True):                                             # as hazard_plot() computes them
                est, se = {}, {}
                D = fit._profile()[0]
                for k in ("hazard", "cumhaz"):
                    v = fit._predict(D, x, k, limits)
                    est[k], se[k] = (v[0], v[1]) if limits else (v, None)
                return est, se
            if ll and name in theirs:
                m = getattr(ll, theirs[name])().fit(d["t"], d["e"], timeline=x)

                def curves():
                    H, h = m.confidence_interval_cumulative_hazard_.values, m.confidence_interval_hazard_.values
                    return m.hazard_at_times(x).values, (h[:, 1] - h[:, 0]) / 2 / z, m.cumulative_hazard_at_times(x).values, (H[:, 1] - H[:, 0]) / 2 / z
                compare(f"hazard_plot {name}", "lifelines", n, ours, curves, lambda a, b: {"hazard": (a[0]["hazard"], b[0]), "se hazard": (a[1]["hazard"], np.abs(b[1])),
                        "cumhaz": (a[0]["cumhaz"], b[2]), "se cumhaz": (a[1]["cumhaz"], np.abs(b[3]))}, f"loglik SurvX - lifelines {fit.loglik - m.log_likelihood_:.0e}")
            if sp:
                s = getattr(sp, parametric[name]).fit(d["t"], c=1 - d["e"])
                compare(f"hazard_plot {name}", "surpyval", n, lambda: ours(False), lambda: (s.hf(x), s.Hf(x)), lambda a, b: {"hazard": (a[0]["hazard"], b[0]), "cumhaz": (a[0]["cumhaz"], b[1])},
                        f"without limits; loglik SurvX - surpyval {fit.loglik + s.neg_ll():.0e}")
        if ll:
            fit, m = survx.parsurv("Event(t, e) ~ 1", d), ll.WeibullFitter().fit(d["t"], d["e"])

            def figure(draw):
                def run():
                    draw().savefig(io.BytesIO(), format="png", dpi=100)
                    plt.close("all")
                return run

            def lines():                                                      # the same content: the fitted curve with limits and the Nelson-Aalen estimate
                ax = m.plot_cumulative_hazard()
                ll.NelsonAalenFitter(nelson_aalen_smoothing=False).fit(d["t"], d["e"]).plot_cumulative_hazard(ax=ax, ci_show=False)
                return ax.figure
            compare("hazard_plot, figure", "lifelines", n, figure(lambda: survx.hazard_plot(fit, type="cumhaz").fig), figure(lines), lambda a, b: {"time only": ([], [])}, "drawing and saving a PNG")


def dist_plot():
    """The points of the four panels, the curve of the Cox-Snell residuals, and the whole figure. No package draws the four panels or the residual plot: its
    estimate (Nelson-Aalen) or its residuals are transformed here with scipy. plot_loglogs() of lifelines takes the Kaplan-Meier estimate instead."""
    import io

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.stats import norm
    own = sys.modules["survx.dist_plot"]
    ew = survx._ew
    ll, sk, sp, ph = package("lifelines"), package("sksurv.nonparametric"), package("surpyval"), package("statsmodels.duration.hazard_regression")
    skl = package("sksurv.linear_model")
    panels = ("H", "log H", "probit", "logit")

    def ours(rhs, d):
        c, = own._curves(rhs, d, 1).values()
        return c["time"], c["H"], ew.ew(ew.LOG, c["H"]), ew.ew(ew.QNORM_COMP, c["S"]), ew.ew(ew.LOGIT_COMP, c["S"])

    def changed(H):
        F = -np.expm1(-H)
        with np.errstate(all="ignore"):
            return H, np.log(H), np.where(F < 0.5, norm.ppf(F), -norm.ppf(np.exp(-H))), np.log(F) + H
    for n, ties in SIZES:
        d = data(n, ties=ties)
        f = dict(t=d["t"], e=d["e"], entry=d["entry"], x1=d["x1"], x2=d["x2"])
        for entry in (False, True):
            rhs, what = ("Event(t, e, entry) ~ 1", "dist_plot, entry") if entry else ("Event(t, e) ~ 1", "dist_plot")
            same = lambda get: lambda a, b: dict(zip(panels, zip(a[1:], changed(get(a, b)))))
            if ll:
                compare(what, "lifelines", n, lambda: ours(rhs, f), lambda: ll.NelsonAalenFitter(nelson_aalen_smoothing=False).fit(d["t"], d["e"], **(dict(entry=d["entry"]) if entry else {})),
                        same(lambda a, b: at(b.cumulative_hazard_.index.values, b.cumulative_hazard_.values[:, 0], a[0], 0)), "without spreading of ties")
            if sk and not entry:
                compare(what, "scikit-survival", n, lambda: ours(rhs, f), lambda: sk.nelson_aalen_estimator(d["e"] > 0, d["t"]), same(lambda a, b: at(b[0], b[1], a[0], 0)))
            if sp:
                compare(what, "surpyval", n, lambda: ours(rhs, f), lambda: sp.NelsonAalen.fit(d["t"], c=1 - d["e"], **(dict(tl=d["entry"]) if entry else {})), same(lambda a, b: b.Hf(a[0])))
        # the residuals: model fitted before, the time is that of the residuals and their Nelson-Aalen estimate
        X = pd.DataFrame(dict(x1=d["x1"], x2=d["x2"], t=d["t"], e=d["e"]))
        fits = {k: survx.cox("Event(t, e) ~ x1 + x2", f, ties=k) for k in ("breslow", "efron")}
        def curve(m):                                                          # the residuals of the subjects, and the curve at those with an event
            r = m.residuals("coxsnell")
            tied, _ = own.timefix_values(r.copy())
            t_, dead, risk = own.event_counts(tied, m.status, 1)
            return r, at(t_, own._estimate(dead, risk, 0), tied[d["e"] == 1], 0.0)

        def by_hand(r):                                                        # Nelson-Aalen estimate of the residuals; a gap of 1.5e-8 of the value or less is a tie
            o = np.argsort(r)
            first = np.r_[True, np.diff(r[o]) > 1.5e-8 * r[o][1:]]
            k = np.cumsum(first) - 1
            dead, risk = np.bincount(k, weights=d["e"][o]), len(r) - np.flatnonzero(first)
            H = np.empty(len(r))
            H[o] = np.cumsum(dead / risk)[k]
            return r, H[d["e"] == 1]
        both = lambda a, b: dict(zip(("residual", "cumhaz"), zip(a, b)))
        x, one = X[["x1", "x2"]].to_numpy(), lambda k: (lambda: curve(fits[k]))
        if ph:
            m = ph.PHReg(d["t"], x, status=d["e"], ties="breslow").fit()
            u, H0, _s = m.baseline_cumulative_hazard[0]                        # without the jump of the last event up to the time: it is added here
            risk = np.exp(x @ m.params)
            whole = lambda: by_hand(risk * at(u, np.r_[H0[1:], H0[-1] + np.sum((d["t"] == u[-1]) & (d["e"] == 1)) / risk[d["t"] >= u[-1]].sum()], d["t"], 0.0))

            def package_residuals():
                getattr(m, "_cache", {}).clear()                               # they are kept after the first call
                return by_hand(d["e"] - np.asarray(m.martingale_residuals))
            compare("cox-snell, cox", "statsmodels", n, one("breslow"), package_residuals, both,
                    f"martingale residuals of the package, their sum is {np.sum(m.martingale_residuals):.1f} instead of 0")
            compare("cox-snell, cox", "statsmodels", n, one("breslow"), whole, both, "Breslow; its baseline with the omitted last jump added, not timed")
        if skl:
            m2 = skl.CoxPHSurvivalAnalysis(ties="breslow", tol=1e-12).fit(x, np.array(list(zip(d["e"] > 0, d["t"])), dtype=[("e", bool), ("t", float)]))
            compare("cox-snell, cox", "scikit-survival", n, one("breslow"), lambda: (m2._baseline_model.fit(x @ m2.coef_, d["e"], d["t"]), by_hand(m2.cum_baseline_hazard_(d["t"]) * np.exp(m2.predict(x))))[1], both,
                    "Breslow; baseline of the package (computed again, as SurvX does) times the relative risk")
        if ll and n < 50000:
            m3 = ll.CoxPHFitter().fit(X, "t", "e", fit_options=dict(precision=1e-10))
            theirs = lambda: by_hand(d["e"] - m3.compute_residuals(X, "martingale").loc[X.index, "martingale"].to_numpy())
            compare("cox-snell, cox", "lifelines", n, one("efron"), theirs, both, "Efron" + ("; the package has a Breslow baseline under tied times" if ties else ""))
            if ties:
                def mixed():                                                   # its combination: Efron coefficients, Breslow baseline
                    r = np.exp(x @ fits["efron"].coef().values)
                    u = np.unique(d["t"][d["e"] == 1])
                    H = np.cumsum([np.sum((d["t"] == v) & (d["e"] == 1)) / r[d["t"] >= v].sum() for v in u])
                    return by_hand(r * at(u, H, d["t"], 0.0))
                compare("cox-snell, cox", "lifelines", n, mixed, theirs, both, "Efron coefficients of SurvX with a Breslow baseline computed here (its time is not that of SurvX)")
        if ll:
            w, m4 = survx.parsurv("Event(t, e) ~ x1 + x2", f), ll.WeibullAFTFitter(penalizer=0.0).fit(X, "t", "e")
            p, rho = m4.params_["lambda_"], np.exp(m4.params_["rho_"]["Intercept"])
            compare("cox-snell, weibull", "lifelines", n, lambda: curve(w), lambda: by_hand((d["t"] * np.exp(-(p["Intercept"] + p["x1"] * d["x1"] + p["x2"] * d["x2"]))) ** rho), both,
                    f"from the coefficients of lifelines; loglik SurvX - lifelines {w.loglik - m4.log_likelihood_:.0e}")

        def figure(draw):
            def run():
                draw().savefig(io.BytesIO(), format="png", dpi=100)
                plt.close("all")
            return run
        if ll:
            four = [getattr(ll, k)().fit(d["t"], d["e"]) for k in ("ExponentialFitter", "WeibullFitter", "LogNormalFitter", "LogLogisticFitter")]

            def quantiles():
                fig, axes = plt.subplots(2, 2)
                for m_, ax in zip(four, axes.flat):
                    ll.plotting.qq_plot(m_, ax=ax)
                return fig
            compare("dist_plot, figure", "lifelines", n, figure(lambda: survx.dist_plot("Event(t, e) ~ 1", f).fig), figure(quantiles), lambda a, b: {"time only": ([], [])},
                    "four panels as a PNG; qq_plot() of lifelines for the same four distributions, fits not timed")


def turnbull():
    ll = package("lifelines")
    if not ll:
        return
    for n in (200, 1000):
        d = data(n)
        lo, up = np.floor(d["t"]), np.where(d["e"] == 1, np.floor(d["t"]) + 1, np.inf)
        d |= dict(lo=lo, up=up)
        at_ = np.arange(1.0, 13.0)
        note = "intervals (left, right] in SurvX, [left, right] in lifelines: left ends moved by 1e-6 there"

        def loglik(S):                                                        # of the interval-censored data, S at 0, 1, 2, ...
            full = np.r_[1.0, S, 0.0]
            return np.log(np.maximum(full[np.minimum(lo, 13).astype(int)] - np.where(np.isinf(up), 0.0, full[np.minimum(np.where(np.isinf(up), 0, up), 13).astype(int)]), 1e-300)).sum()

        def values(a, b):
            f = b.survival_function_.min(axis=1)
            v = at(f.index.to_numpy(float), f.to_numpy(), at_, 1.0)
            return {"surv": (a, v), "loglik": (loglik(a), loglik(v))}
        compare("turnbull", "lifelines", n, lambda: survx.turnbull("Interval(lo, up) ~ 1", d, B=0, test=False).predict(times=at_)["survival"],
                lambda: ll.KaplanMeierFitter().fit_interval_censoring(lo + 1e-6, up, tol=1e-9), values, note)


def cox():
    ll, sk, sm = package("lifelines"), package("sksurv.linear_model"), package("statsmodels.duration.hazard_regression")
    for n, ties in SIZES:
        d = data(n, ties=ties)
        D, X = pd.DataFrame(d), np.column_stack([d["x1"], d["x2"]])
        F = "Event(t, e) ~ x1 + x2"
        se = lambda a: np.sqrt(np.diag(np.asarray(a.vcov())))
        full = lambda a, b: {"coef": (val(a.coef()), b.params_), "se": (se(a), b.standard_errors_), "loglik": (a.loglik, b.log_likelihood_)}
        if ll:
            fit = lambda cols=(), **k: ll.CoxPHFitter(strata=k.pop("strata", None)).fit(D[["t", "e", "x1", "x2", *cols]], "t", "e", fit_options=dict(precision=1e-10), **k)
            compare("cox, efron", "lifelines", n, lambda: survx.cox(F, d), fit, full)
            if n <= 5000: compare("cox, strata", "lifelines", n, lambda: survx.cox(F + " + strata(site)", d), lambda: fit(("site",), strata=["site"]), full)
            if n <= 5000: compare("cox, entry", "lifelines", n, lambda: survx.cox("Event(t, e, entry) ~ x1 + x2", d), lambda: fit(("entry",), entry_col="entry"), full)
            if n <= 5000: compare("cox, weights + robust", "lifelines", n, lambda: survx.cox(F, d, weights=d["w"], robust=True), lambda: fit(("w",), weights_col="w", robust=True), full)
            if n <= 5000: compare("cox, cluster", "lifelines", n, lambda: survx.cox(F + " + cluster(id)", d), lambda: fit(("id",), cluster_col="id"), full)
        if sk:
            y = np.array(list(zip(d["e"] == 1, d["t"])), dtype=[("e", bool), ("t", float)])
            for method in ("breslow", "efron"):
                compare(f"cox, {method}", "scikit-survival", n, lambda: survx.cox(F, d, ties=method), lambda: sk.CoxPHSurvivalAnalysis(ties=method, tol=1e-13).fit(X, y), lambda a, b: {"coef": (val(a.coef()), b.coef_)}, "no standard errors in scikit-survival")
        if sm:
            part = lambda a, b: {"coef": (val(a.coef()), b.params), "se": (se(a), b.bse), "loglik": (a.loglik, b.llf)}
            for method in ("breslow", "efron"):
                compare(f"cox, {method}", "statsmodels", n, lambda: survx.cox(F, d, ties=method), lambda: sm.PHReg(d["t"], X, status=d["e"], ties=method).fit(gtol=1e-10), part)
            compare("cox, strata + entry", "statsmodels", n, lambda: survx.cox("Event(t, e, entry) ~ x1 + x2 + strata(site)", d, ties="breslow"), lambda: sm.PHReg(d["t"], X, status=d["e"], entry=d["entry"] + 1e-9, strata=d["site"], ties="breslow").fit(gtol=1e-10), part,
                    "a subject who enters at an event time is not at risk then in SurvX (entry, time], but is in statsmodels: entry moved by 1e-9 there")


def csc():
    cr, ll = package("comprisk"), package("lifelines")
    for n, ties in SIZES:
        d = data(n, ties=ties)
        X, F = np.column_stack([d["x1"], d["x2"]]), "Event(t, s) ~ x1 + x2"
        both = lambda a: np.concatenate([val(a.coef()[f"cause{k}"]) for k in (1, 2)])
        ses = lambda a: np.concatenate([np.sqrt(np.diag(np.asarray(a.vcov()[f"cause{k}"]))) for k in (1, 2)])
        if cr:
            compare("csc, breslow", "comprisk", n, lambda: survx.csc(F, d, ties="breslow"), lambda: [cr.CauseSpecificCox(cause=k).fit(X, d["t"], d["s"]) for k in (1, 2)],
                    lambda a, b: {"coef": (both(a), np.concatenate([m.coef_ for m in b])), "se": (ses(a), np.concatenate([m.se_ for m in b]))}, "both causes")
        if ll:
            D = [pd.DataFrame(dict(t=d["t"], e=(d["s"] == k) * 1, x1=d["x1"], x2=d["x2"])) for k in (1, 2)]
            compare("csc, efron", "lifelines", n, lambda: survx.csc(F, d), lambda: [ll.CoxPHFitter().fit(z, "t", "e", fit_options=dict(precision=1e-10)) for z in D],
                    lambda a, b: {"coef": (both(a), np.concatenate([m.params_ for m in b])), "se": (ses(a), np.concatenate([m.standard_errors_ for m in b]))}, "both causes")


def frame(d, s="s", **more):
    """The data of insurance-competing-risks: every column besides T and E is a covariate."""
    return pd.DataFrame(dict(T=d["t"], E=d[s], x1=d["x1"], x2=d["x2"], **more))


def censoring_steps(t, s):
    """Times and values of the Kaplan-Meier estimate of the censoring distribution, from time 0."""
    u = np.unique(t[s == 0])
    return np.r_[0.0, u], np.r_[1.0, np.cumprod([1 - ((t == v) & (s == 0)).sum() / (t >= v).sum() for v in u])]


def fine_gray_by_hand(X, t, s, interpolated):
    """Coefficients and standard errors from the information matrix of the weighted partial likelihood of Fine and Gray (1999), weights G(t-) / G(T_j-) after a competing
    event. interpolated: G at t on the straight line between its jumps, as insurance-competing-risks takes it, in place of the step function."""
    x, v = censoring_steps(t, s)
    G = (lambda u: np.interp(u, x, v)) if interpolated else (lambda u: v[np.maximum(np.searchsorted(x, u, side="left") - 1, 0)])
    own, Xc, b = G(t), X - X.mean(axis=0), np.zeros(X.shape[1])
    for _ in range(50):
        U, I, r = np.zeros_like(b), np.zeros((b.size, b.size)), np.exp(Xc @ b)
        for u in np.unique(t[s == 1]):
            a = np.where(t >= u, 1.0, np.where(s > 1, G(u) / own, 0.0)) * r
            m, k = a @ Xc / a.sum(), (t == u) & (s == 1)
            U += Xc[k].sum(axis=0) - k.sum() * m
            I += k.sum() * ((Xc.T * a) @ Xc / a.sum() - np.outer(m, m))
        step = np.linalg.solve(I, U)
        b = b + step
        if np.abs(step).max() < 1e-12:
            break
    return b, np.sqrt(np.diag(np.linalg.inv(I)))


def robust_by_hand(X, t, s, b, A):
    """A (sum U_i U_i') A with the score residuals U_i of the weighted partial likelihood at b, the weights taken as known: no term for the estimated censoring distribution."""
    x, v = censoring_steps(t, s)
    G = lambda u: v[np.maximum(np.searchsorted(x, u, side="left") - 1, 0)]
    U, own, r = np.zeros_like(X), G(t), np.exp(X @ b)
    for u in np.unique(t[s == 1]):
        a = np.where(t >= u, 1.0, np.where(s > 1, G(u) / own, 0.0)) * r
        m, k = a @ X / a.sum(), (t == u) & (s == 1)
        U[k] += X[k] - m
        U -= (X - m) * (a * k.sum() / a.sum())[:, None]
    return np.sqrt(np.diag(A @ U.T @ U @ A))


def fg():
    cr, pc, pr, ic = package("comprisk"), package("pycmprsk"), package("pycrr"), package("insurance_competing_risks")
    q = np.array([2.0, 5.0, 8.0])
    for n, ties in SIZES:
        d = data(n, ties=ties)
        X, F, new = np.column_stack([d["x1"], d["x2"]]), "Event(t, s) ~ x1 + x2", dict(x1=[-1.0, 0.0, 1.0], x2=[0.0, 1.0, 1.0])
        Z = np.column_stack([new["x1"], new["x2"]])
        se = lambda a: np.sqrt(np.diag(np.asarray(a.vcov())))
        if cr:
            compare("fg", "comprisk", n, lambda: survx.fg(F, d), lambda: cr.FineGrayRegression(robust_se=True, gtol=1e-10, max_iter=50).fit(X, d["t"], d["s"]),
                    lambda a, b: {"coef": (val(a.coef()), b.coef_), "se": (se(a), b.se_), "cif": (np.asarray(a.predict(new, times=q)), b.predict_cumulative_incidence(Z, q))})
            compare("fg, censoring groups", "comprisk", n, lambda: survx.fg(F, d, censoring_strata="~ grp"), lambda: cr.FineGrayRegression(robust_se=True, gtol=1e-10, max_iter=50).fit(X, d["t"], d["s"], cengroup=d["grp"]),
                    lambda a, b: {"coef": (val(a.coef()), b.coef_), "se": (se(a), b.se_)})
        if pc and n <= 5000:
            compare("fg", "pycmprsk", n, lambda: survx.fg(F, d), lambda: pc.crr(d["t"], d["s"], X, gtol=1e-12, maxiter=50), lambda a, b: {"coef": (val(a.coef()), b.coef), "se": (se(a), np.sqrt(np.diag(b.var))), "loglik": (a.loglik, b.loglik)})
            if pr:
                compare("fg", "pycrr", n, lambda: survx.fg(F, d), lambda: pr.FineGrayModel().fit(X, d["t"], d["s"]),
                        lambda a, b: {"coef": (val(a.coef()), b.coef_), "se, model": (np.sqrt(np.diag(np.asarray(a.vcov_model))), b.standard_errors_), "se, robust": (se(a), b.robust_se_),
                                      "cif": (np.asarray(a.predict(new, times=q)), b.predict_cif(Z, q))}, "its robust variance leaves out the estimation of the censoring distribution")
                if n <= 500:
                    fit = survx.fg(F, d)
                    compare("formula, weights known", "pycrr", n, lambda: robust_by_hand(X, d["t"], d["s"], val(fit.coef()), np.asarray(fit.vcov_model)), lambda: pr.FineGrayModel().fit(X, d["t"], d["s"]),
                            lambda a, b: {"se, robust": (a, b.robust_se_)}, "numpy, not SurvX: reproduces its robust variance (it adds 1e-6 of the trace to the information)")
            if ic and n <= 500:
                D, exact = frame(d), fine_gray_by_hand(X, d["t"], d["s"], False)
                it = lambda a, b: {"coef": (val(a.coef()), b.params_), "se, model": (np.sqrt(np.diag(np.asarray(a.vcov_model))), b.summary["se(coef)"])}
                compare("fg", "insurance-competing-risks", n, lambda: survx.fg(F, d), lambda: ic.FineGrayFitter().fit(D), it, "censoring distribution interpolated between its jumps")
                compare("formula, G interpolated", "insurance-competing-risks", n, lambda: fine_gray_by_hand(X, d["t"], d["s"], True), lambda: ic.FineGrayFitter().fit(D, fit_options=dict(ftol=1e-15, gtol=1e-10)),
                        lambda a, b: {"coef": (a[0], b.params_), "se": (a[1], b.summary["se(coef)"])}, "numpy, not SurvX: reproduces its estimate")
                compare("fg", "own formula", n, lambda: survx.fg(F, d), lambda: exact, lambda a, b: {"coef": (val(a.coef()), b[0]), "se, model": (np.sqrt(np.diag(np.asarray(a.vcov_model))), b[1])}, "numpy, not a package")
            compare("fg, censoring groups", "pycmprsk", n, lambda: survx.fg(F, d, censoring_strata="~ grp"), lambda: pc.crr(d["t"], d["s"], X, cengroup=d["grp"], gtol=1e-12, maxiter=50),
                    lambda a, b: {"coef": (val(a.coef()), b.coef), "se": (se(a), np.sqrt(np.diag(b.var)))})


def cause_specific_curves(fits, Z, q, average=False):
    """F_k(t | x) = sum over the event times u <= t of S(u-) dLambda_k(u) with S = exp(-Lambda) (Kalbfleisch and Prentice 2002, sec. 8.2) from Cox models of lifelines:
    causes x rows x times. lifelines centres the covariates."""
    H = [f.baseline_cumulative_hazard_.iloc[:, 0] for f in fits]
    u = H[0].index.to_numpy(float)
    e = [np.exp((Z - f._norm_mean.to_numpy()) @ f.params_.to_numpy()) for f in fits]
    out = np.empty((2, 1 if average else len(Z), len(q)))
    parts = [np.zeros((2, len(q)))]
    dH = [np.diff(np.r_[0.0, h.to_numpy()]) for h in H]
    cum = [np.r_[0.0, h.to_numpy()[:-1]] for h in H]
    for j in range(len(Z)):
        S = np.exp(-cum[0] * e[0][j] - cum[1] * e[1][j])
        F = np.stack([at(u, np.cumsum(S * dH[k] * e[k][j]), q, 0.0) for k in (0, 1)])
        if average:
            parts[0] += F / len(Z)
        else:
            out[:, j] = F
    return parts[0] if average else out


def cif_data():
    """The curves of all causes in one table. comprisk and pycmprsk give the curves of one fitted cause, without intervals and averages; no package gives the curves of
    cause-specific Cox models, their average over the sample or bootstrap limits: these are formed here from the fits of the packages."""
    cr, pc, ll, sk, pr, ic = package("comprisk"), package("pycmprsk"), package("lifelines"), package("sksurv.nonparametric"), package("pycrr"), package("insurance_competing_risks")
    F, q, new = "Event(t, s) ~ x1 + x2", np.array([1.0, 2.0, 5.0, 8.0, 11.0]), dict(x1=[-1.0, 0.0, 1.0], x2=[0.0, 1.0, 1.0])
    Z = np.column_stack([new["x1"], new["x2"]])
    for n, ties in SIZES:
        d = data(n, ties=ties)
        X, other = np.column_stack([d["x1"], d["x2"]]), np.where(d["s"] == 0, 0, 3 - d["s"])
        cif = lambda a, b: {"cif": (a["cif"], np.ravel(b))}
        fine = lambda **k: survx.cif_data(survx.fg(F, d), times=q, conf_int=False, **k)
        if cr:
            fits = lambda t, x, *causes: [cr.FineGrayRegression(gtol=1e-10, max_iter=50).fit(x, t, s) for s in causes]
            compare("cif_data, fg", "comprisk", n, lambda: fine(newdata=new), lambda: [m.predict_cumulative_incidence(Z, q) for m in fits(d["t"], X, d["s"], other)], cif, "fits and curves of both causes")
            compare("cif_data, fg, average", "comprisk", n, lambda: fine(type="marginal"), lambda: [m.predict_cumulative_incidence(X, q).mean(axis=0) for m in fits(d["t"], X, d["s"], other)], cif, "fits and average curves of both causes")
            if n <= 5000:
                B, fit = 50, survx.fg(F, d)

                def loop():
                    draws = np.array([[m.predict_cumulative_incidence(Z, q) for m in fits(d["t"][i], X[i], d["s"][i], other[i])] for i in survx._core.resample(n, B, 3)])
                    return draws.std(axis=0, ddof=1)
                compare("cif_data, fg, bootstrap", "comprisk", n, lambda: survx.cif_data(fit, new, times=q, B=B, rng=3), loop, lambda a, b: {"se": (a["se"], b.ravel())}, "50 samples, the same rows on both sides")
        if pc and n <= 5000:
            def steps():
                out = []
                for k in (1, 2):
                    m = pc.crr(d["t"], d["s"], X, failcode=k, gtol=1e-12, maxiter=50)
                    v = pc.predict_crr(m, Z)
                    out.append([at(v[:, 0], v[:, j], q, 0.0) for j in (1, 2, 3)])
                return np.array(out)
            compare("cif_data, fg", "pycmprsk", n, lambda: fine(newdata=new), steps, cif, "fits and curves of both causes")
        if pr and n <= 5000:
            both = lambda x: [pr.FineGrayModel().fit(X, d["t"], d["s"], event_of_interest=k).predict_cif(x, q) for k in (1, 2)]
            compare("cif_data, fg", "pycrr", n, lambda: fine(newdata=new), lambda: both(Z), cif, "fits and curves of both causes")
            if n <= 500:
                compare("cif_data, fg, average", "pycrr", n, lambda: fine(type="marginal"), lambda: [m.mean(axis=0) for m in both(X)], cif, "fits and average curves of both causes")
        if ic and n <= 500:
            D = frame(d)
            jumps = [np.unique(d["t"][d["s"] == k]) for k in (1, 2)]           # between the event times it interpolates the baseline, so its curves are read at the last event time

            def interpolated():
                out = []
                for k in (1, 2):
                    m = ic.FineGrayFitter().fit(D, event_of_interest=k)
                    out.append(m.predict_cumulative_incidence(pd.DataFrame(new), times=[jumps[k - 1][jumps[k - 1] <= u][-1] for u in q]).to_numpy())
                return np.array(out)
            compare("cif_data, fg", "insurance-competing-risks", n, lambda: fine(newdata=new), interpolated, cif, "censoring distribution interpolated between its jumps")
        if ll:
            D = [pd.DataFrame(dict(t=d["t"], e=(d["s"] == k) * 1, x1=d["x1"], x2=d["x2"])) for k in (1, 2)]
            cox = lambda: [ll.CoxPHFitter().fit(z, "t", "e", fit_options=dict(precision=1e-10)) for z in D]
            ours = lambda **k: survx.cif_data(survx.csc(F, d, product_limit=False), times=q, conf_int=False, **k)
            if not ties:                                                       # with ties the baseline of lifelines is that of Breslow with the coefficients of Efron
                compare("cif_data, csc", "lifelines", n, lambda: ours(newdata=new), lambda: cause_specific_curves(cox(), Z, q), cif, "curves formed from the two fits")
                if n <= 5000:
                    compare("cif_data, csc, average", "lifelines", n, lambda: ours(type="marginal"), lambda: cause_specific_curves(cox(), X, q, True), cif, "curves formed from the two fits")
        if sk:
            def limits():
                x, y, ci = sk.cumulative_incidence_competing_risks(d["s"], d["t"], conf_type="log-log", var_type="Aalen")
                return np.array([[at(x, v, q, 0.0) for v in (y[k], ci[k][0], ci[k][1])] for k in (1, 2)])
            compare("cif_data, aj", "scikit-survival", n, lambda: survx.cif_data(survx.aj("Event(t, s) ~ 1", d, variance="aalen"), times=q), limits,
                    lambda a, b: {"cif": (a["cif"], b[:, 0].ravel()), "limits": (np.r_[a["lower"], a["upper"]], np.r_[b[:, 1].ravel(), b[:, 2].ravel()])}, "variance of Aalen" + (", with ties another formula: (Y - 1)(Y - d) in place of Y^2 (Pintilie 2006, eq. 4.5)" if n == 500 else ""))


def weighted_rows(t, s):
    """Row numbers, intervals, events and weights of the weighted likelihood of cause 1: a competing event stays at risk with the weight G(u-) / G(X-)."""
    end, jumps = t.max(), np.unique(t[s == 0])
    G = np.cumprod([1 - ((t == c) & (s == 0)).sum() / ((t > c) | ((t == c) & (s == 0))).sum() for c in jumps])
    rows = [(i, 0.0, t[i], int(s[i] == 1), 1.0) for i in range(t.size)]
    for i in np.flatnonzero(s == 2):
        cut = np.r_[t[i], jumps[(jumps > t[i]) & (jumps < end)], end]
        w = at(jumps, G, cut[:-1], 1.0) / np.r_[1.0, G][np.searchsorted(jumps, t[i])]
        rows += [(i, a, b, 0, v) for a, b, v in zip(cut[:-1], cut[1:], w) if b > a and v > 0]
    return [np.array(v) for v in zip(*rows)]


def directcif():
    """No Python package has the model with competing events. Exact counterparts: with one event type the joint fit is a parametric survival model (Weibull and
    log-logistic in lifelines, Gompertz in surpyval), and the weighted fit maximises the weighted survival likelihood of the rows of weighted_rows()."""
    ll, sp = package("lifelines"), package("surpyval")
    q, new = np.array([1.0, 4.0, 9.0]), dict(x1=[-1.0, 0.0, 1.0], x2=[0.0, 1.0, 1.0])

    def aft(f):
        """Coefficients, standard errors (delta method) and incidences of a lifelines fit in the parameters of directcif(): b = -kappa * (coefficient of log time)."""
        p, V = f.params_, f.variance_matrix_
        scale, shape = p.index.get_level_values(0)[0], p.index.get_level_values(0)[-1]
        k, b = np.exp(p[(shape, "Intercept")]), p[scale][["x1", "x2"]].to_numpy()
        J = pd.DataFrame(0.0, index=range(2), columns=p.index)
        for j, x in enumerate(("x1", "x2")):
            J.loc[j, (scale, x)], J.loc[j, (shape, "Intercept")] = -k, -k * b[j]
        J = J[list(V.columns)].to_numpy()
        return -k * b, np.sqrt(np.diag(J @ V.to_numpy() @ J.T)), 1 - f.predict_survival_function(pd.DataFrame(new), times=q).to_numpy().T

    def values(a, b, se=None):
        coef, e, F = aft(b)
        use = a.coef().names
        i = [use.index("1:x1"), use.index("1:x2")]
        V = a.vcov_model if se == "model" else a.vcov()
        return {"coef": (val(a.coef())[i], coef), "se": (np.sqrt(np.diag(val(V)))[i], e), "cif": (np.asarray(a.predict(new, times=q)), F),
                **({} if se == "model" else {"loglik": (a.loglik, b.log_likelihood_)})}
    for n, ties in SIZES:
        d = data(n, ties=ties)
        F = "Event(t, e) ~ x1 + x2"
        frame = lambda *k: pd.DataFrame({v: d[v] for v in ("t", "e", "x1", "x2", *k)})
        for name, base, link in (("WeibullAFTFitter", "weibull", "PH"), ("LogLogisticAFTFitter", "weibull", "PO")) if ll else ():
            fit = getattr(ll, name)
            compare(f"directcif joint {link}", "lifelines", n, lambda: survx.directcif(F, d, baseline=base, link=link), lambda: fit().fit(frame(), "t", "e"), values, "one event type")
        if ll:
            compare("directcif joint entry", "lifelines", n, lambda: survx.directcif("Event(t, e, entry) ~ x1 + x2", d, baseline="weibull"), lambda: ll.WeibullAFTFitter().fit(frame("entry"), "t", "e", entry_col="entry"), values, "one event type")
            i = dict(d, left=np.where(d["e"] == 1, np.floor(d["t"]), d["t"]), right=np.where(d["e"] == 1, np.floor(d["t"]) + 1, np.inf))
            box = pd.DataFrame({k: i[k] for k in ("left", "right", "x1", "x2")})
            compare("directcif joint interval", "lifelines", n, lambda: survx.directcif("Interval(left, right, e) ~ x1 + x2", i, baseline="weibull"), lambda: ll.WeibullAFTFitter().fit_interval_censoring(box, "left", "right"), values, "one event type")
        if sp:
            def gompertz(a, b):
                r = b.summary().loc["coefficients"]
                return {"coef": (val(a.coef())[2:], r["coef"]), "se": (np.sqrt(np.diag(val(a.vcov())))[2:], r["se(coef)"]), "loglik": (a.loglik, -b.neg_ll())}
            compare("directcif joint gompertz", "surpyval", n, lambda: survx.directcif(F, d), lambda: sp.PH(sp.Gompertz).fit(d["t"], np.c_[d["x1"], d["x2"]], c=1 - d["e"]), gompertz, "one event type")
    for n in (300, 600) if ll else ():
        d = data(n)
        i, a, b, e, w = weighted_rows(d["t"], d["s"])
        long = pd.DataFrame(dict(t=b, start=a, e=e, w=w, x1=d["x1"][i], x2=d["x2"][i]))
        for name, link in (("WeibullAFTFitter", "PH"), ("LogLogisticAFTFitter", "PO")):
            fit = getattr(ll, name)
            compare(f"directcif weighted {link}", "lifelines", n, lambda: survx.directcif("Event(t, s) ~ x1 + x2", d, baseline="weibull", link=link, estimation="weighted"),
                    lambda: fit().fit(long, "t", "e", entry_col="start", weights_col="w"), lambda u, v: values(u, v, "model"), f"{len(long)} weighted rows made beforehand; model-based se")


def cured_data(n, seed=1):
    """A cured fraction expit(-0.4 + 0.6 x2) and Weibull times of the others with the hazard ratio exp(0.4 x1 - 0.3 x2)."""
    g = np.random.default_rng(seed)
    x1, x2 = g.normal(size=n), g.binomial(1, 0.4, n).astype(float)
    never = g.uniform(size=n) < 1 / (1 + np.exp(0.4 - 0.6 * x2))
    t = np.where(never, np.inf, 2 * (g.exponential(size=n) * np.exp(-0.4 * x1 + 0.3 * x2)) ** (1 / 1.4))
    c = g.uniform(1, 12, n)
    e, t = (t <= c).astype(int), np.round(np.minimum(t, c), 6) + 1e-6
    return dict(t=t, e=e, x1=x1, x2=x2, entry=np.round(t * g.uniform(0, 0.4, n), 7), w=g.uniform(0.5, 2, n))


def lifelines_cure(ll, dist, mixture):
    """A regression model of lifelines with the cumulative hazard of the cure model and the parameters of cure(): lifelines gives the likelihood, its
    derivatives (automatic) and the optimiser. a: linear predictor of the latency, b: its log shape or log scale, c: logit of the cured fraction."""
    import autograd.numpy as anp
    from autograd.scipy.stats import norm

    class Model(ll.fitters.ParametricRegressionFitter):
        _fitted_parameter_names = ["a_", "b_", "c_"]

        def _cumulative_hazard(self, params, T, Xs):
            a, b, c = (anp.dot(Xs[k], params[k]) for k in self._fitted_parameter_names)
            S = anp.exp(-anp.exp(anp.clip(a + anp.exp(b) * anp.log(T), -200, 5))) if dist == "weibull" else norm.sf((anp.log(T) - a) / anp.exp(b))
            if mixture:
                p = 1 / (1 + anp.exp(-c))
                return -anp.log(p + (1 - p) * S)
            return anp.log1p(anp.exp(-c)) * (1 - S)
    return Model


def cure():
    ll, sp, sm, ic = package("lifelines"), package("surpyval"), package("survml"), package("insurance_cure")
    q = np.array([0.5, 2.0, 6.0])
    # without covariates
    for n in (500, 5000, 50000):
        d = cured_data(n)
        for name, base, fitter, other in (("weibull", "weibull", "WeibullFitter", "Weibull"), ("lognormal", "lognormal", "LogNormalFitter", "LogNormal"), ("exponential", "exponential", "ExponentialFitter", "Exponential"),
                                          ("loglogistic", "loglogistic", "LogLogisticFitter", "LogLogistic")):
            for entry in (False, True):
                F, more = f"Event(t, e{', entry' if entry else ''}) ~ 1", dict(entry=d["entry"]) if entry else {}
                ours = lambda: survx.cure(F, d, baseline=base)
                what = f"cure {name}{', entry' if entry else ''}"
                if ll:
                    compare(what, "lifelines", n, ours, lambda: ll.MixtureCureFitter(getattr(ll, fitter)()).fit(d["t"], d["e"], **more), lambda a, b: {
                        "cured": (np.asarray(a.predict(type="cured"))[0], b.cured_fraction_), "se of cured": (val(a.predict(type="cured", se=True)["se"])[0], b.summary.loc["cured_fraction_", "se(coef)"]),
                        "survival": (np.asarray(a.predict(times=q))[0], b.survival_function_at_times(q)), "loglik": (a.loglik, b.log_likelihood_)})
                if sp:
                    compare(what, "surpyval", n, ours, lambda: getattr(sp, other).fit(d["t"], c=1 - d["e"], lfp=True, **(dict(tl=d["entry"]) if entry else {})), lambda a, b: {
                        "cured": (np.asarray(a.predict(type="cured"))[0], 1 - b.lfp_p), "survival": (np.asarray(a.predict(times=q))[0], b.sf(q)), "loglik": (a.loglik, -b.neg_ll())})
    # with covariates of both parts
    for n in (500, 5000, 50000):
        d = cured_data(n)
        X, D = pd.DataFrame(dict(x1=d["x1"], x2=d["x2"])), pd.DataFrame(d)
        F = "Event(t, e) ~ x1 + x2"
        ours = lambda: survx.cure(F, d, cure="~ x2")
        if sm and n <= 5000:
            def em(a, b):
                c, V, s = val(a.coef()), np.sqrt(np.diag(val(a.vcov()))), b.summary_
                return {"coef": (np.r_[c[1:4], c[4:]], np.r_[b.latency_[["x1", "x2", "log(shape)"]], -b.incidence_]),
                        "se": (V[[1, 2, 4, 5]], s.loc[["latency: x1", "latency: x2", "incidence: intercept", "incidence: x2"], "se"]), "loglik": (a.loglik, b.loglik_)}
            compare("cure weibull, covariates", "survml", n, ours, lambda: sm.cure.MixtureCure().fit(d["t"], d["e"], Z=X[["x2"]], X=X), em, "EM")
        if ic and n <= 5000:                                                   # accelerated failure time form, logit of the susceptible fraction; standard errors only by the bootstrap
            for dist, model in (("weibull", "Weibull"), ("lognormal", "LogNormal")):
                def mixed(a, b):
                    r, c = b.result_, val(a.coef())
                    L = r.latency_params
                    return {"coef": (c, np.r_[[L[k] for k in L if k not in ("log_rho", "log_sigma")], -L["log_rho"] if "log_rho" in L else L["log_sigma"], -r.incidence_intercept, -r.incidence_coef["x2"]]), "loglik": (a.loglik, r.log_likelihood)}
                compare(f"cure {dist} mix, covariates", "insurance-cure", n, lambda: survx.cure(F, d, cure="~ x2", baseline=dist, scale="AFT"),
                        lambda: getattr(ic, model + "MixtureCure")("x2", "x1 + x2", random_state=1).fit(D, "t", "e"), mixed, "EM, defaults")
            # its promotion time model has the log link of theta, cure() the logit of the cured fraction: the same model for one binary covariate
            compare("cure weibull promotion time, x2", "insurance-cure", n, lambda: survx.cure("Event(t, e) ~ 1", d, cure="~ x2", type="nonmixture"), lambda: ic.PromotionTimeCure("x2").fit(D, "t", "e"), lambda a, b: {
                "cured": (np.asarray(a.predict(type="cured")), b.predict_cure_fraction(D)), "loglik": (a.loglik, b.result_["log_likelihood"])})
        if ll:
            for dist, mixture, extra in (("weibull", True, ""), ("lognormal", True, ""), ("weibull", False, ""), ("lognormal", False, ""), ("weibull", True, "entry"), ("weibull", False, "w")):
                if n == 50000 and extra:
                    continue
                def values(a, b):
                    p, s = b.params_, b.standard_errors_
                    k = [("a_", "Intercept"), ("a_", "x1"), ("a_", "x2"), ("b_", "Intercept"), ("c_", "Intercept"), ("c_", "x2")]
                    return {"coef": (val(a.coef()), p[k]), "se": (np.sqrt(np.diag(val(a.vcov()))), s[k]), "loglik": (a.loglik, b.log_likelihood_)}
                cols, more = ["t", "e", "x1", "x2", *([extra] if extra else [])], dict(entry_col="entry") if extra == "entry" else dict(weights_col="w") if extra else {}
                fit = lambda: lifelines_cure(ll, dist, mixture)().fit(D[cols], "t", "e", regressors={"a_": "1 + x1 + x2", "b_": "1", "c_": "1 + x2"}, initial_point=np.r_[-1.0, 0, 0, 0, 0, 0] if dist == "weibull" else np.r_[1.0, 0, 0, 0, 0, 0], **more)
                compare(f"cure {dist} {'mix' if mixture else 'non-mix'}{', ' + extra if extra else ''}", "lifelines", n,
                        lambda: survx.cure("Event(t, e, entry) ~ x1 + x2" if extra == "entry" else F, d, cure="~ x2", baseline=dist, type="mixture" if mixture else "nonmixture", weights=d["w"] if extra == "w" else None),
                        fit, values, "model written for lifelines")


def parametric():
    ll = package("lifelines")
    if not ll:
        return
    for n in (500, 5000, 50000):
        d = data(n)
        d |= dict(lo=d["t"] * 0.8, up=np.where(d["e"] == 1, d["t"] * 1.2, np.inf))
        D = pd.DataFrame(d)
        for name, fitter in (("weibull", ll.WeibullAFTFitter), ("lognormal", ll.LogNormalAFTFitter), ("loglogistic", ll.LogLogisticAFTFitter)):
            def values(a, b):                                                 # covariate effects on log time and the log-likelihood
                p, v = b.params_, b.standard_errors_
                loc = p.index.get_level_values(0)[0]
                names = [k for k in p.index if k[1] in ("x1", "x2") and k[0] == loc]
                return {"coef": (val(a.coef())[1:3], p[names]), "se": (np.sqrt(np.diag(np.asarray(a.vcov())))[1:3], v[names]), "loglik": (a.loglik, b.log_likelihood_)}
            cols = ["t", "e", "x1", "x2"]
            compare(f"parsurv {name}", "lifelines", n, lambda: survx.parsurv("Event(t, e) ~ x1 + x2", d, baseline=name, scale="AFT"), lambda: fitter().fit(D[cols], "t", "e"), values)
            if n <= 5000:
                compare(f"parsurv {name}, entry", "lifelines", n, lambda: survx.parsurv("Event(t, e, entry) ~ x1 + x2", d, baseline=name, scale="AFT"), lambda: fitter().fit(D[[*cols, "entry"]], "t", "e", entry_col="entry"), values)
                compare(f"parsurv {name}, intervals", "lifelines", n, lambda: survx.parsurv("Interval(lo, up) ~ x1 + x2", d, baseline=name, scale="AFT"),
                        lambda: fitter().fit_interval_censoring(D[["lo", "up", "x1", "x2"]], "lo", "up"), values)
        compare("parsurv gengamma, no x", "lifelines", n, lambda: survx.parsurv("Event(t, e) ~ 1", d, baseline="gengamma"), lambda: ll.GeneralizedGammaFitter().fit(d["t"], d["e"]), lambda a, b: {"loglik": (a.loglik, b.log_likelihood_)})
        compare("parsurv pwexp, no x", "lifelines", n, lambda: survx.parsurv("Event(t, e) ~ 1", d, baseline="pwexp", cuts=[2, 5]), lambda: ll.PiecewiseExponentialFitter([2, 5]).fit(d["t"], d["e"]), lambda a, b: {"loglik": (a.loglik, b.log_likelihood_)})


def cif_plot():
    """The figure of the cumulative incidences with the time of the fit left out: drawing and saving a PNG, and the values of the lines that are drawn (read from matplotlib
    at the event times of the figure). The packages draw one panel without numbers at risk. No package draws predicted curves of all causes, or several models."""
    ll, pc, pr, ic = package("lifelines"), package("pycmprsk"), package("pycrr"), package("insurance_competing_risks")
    import io

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def figure(draw):
        """The points of the lines, or of the edges of the areas, of a drawn and saved figure."""
        def run():
            fig = draw()
            fig.savefig(io.BytesIO(), format="png", dpi=100)
            out = [line.get_xydata() for a in fig.axes for line in a.lines]
            plt.close("all")
            return out
        return run

    def last_value(points, q):
        """The value of a drawn staircase just after the times q."""
        return at(points[:, 0], points[:, 1], q, 0.0)
    for n, ties in SIZES:
        if n > 5000:
            continue
        d = data(n, ties=ties)
        a, q = survx.aj("Event(t, s) ~ 1", d), np.array([1.0, 2.0, 5.0, 8.0])
        both = lambda u, v: {"drawn": (np.r_[last_value(u[0], q), last_value(u[1], q)], np.r_[last_value(v[0], q), last_value(v[1], q)])}
        ours = figure(lambda: survx.cif_plot(a, layout="overlay").fig)
        if ll:
            f = [ll.AalenJohansenFitter(calculate_variance=True).fit(d["t"], d["s"], event_of_interest=k) for k in (1, 2)]
            compare("cif_plot, figure", "lifelines", n, ours, figure(lambda: f[1].plot(ax=f[0].plot()).figure), both, "with limits" + ("; lifelines moves tied times at random" if ties else ""))
        if pc:
            r = pc.cuminc(d["t"], d["s"])
            compare("cif_plot, figure", "pycmprsk", n, figure(lambda: survx.cif_plot(a, layout="overlay", conf_int=False, risk_table=False).fig), figure(lambda: pc.plot_cuminc(r).figure), both, "without limits")
        if ic:
            g = [ic.AalenJohansenFitter().fit(d["t"], d["s"], event_of_interest=k) for k in (1, 2)]
            compare("cif_plot, figure", "insurance-competing-risks", n, ours, figure(lambda: g[1].plot(ax=g[0].plot()).figure), both, "with limits")
        if pr:
            from pycrr import plot as drawing
            b, no = pr.AalenJohansen().fit(d["t"], d["s"]), lambda u, v: {"time only": ([], [])}

            def lines():
                _, ax = plt.subplots()
                for k in (1, 2):
                    drawing.plot_cif(b, k, ax=ax)
                return ax.figure

            def stack():
                _, ax = plt.subplots()
                drawing.plot_cif_stack(b, ax=ax)
                return ax.figure
            compare("cif_plot, figure", "pycrr", n, ours, figure(lines), both, "with limits")
            compare("cif_plot, stacked", "pycrr", n, figure(lambda: survx.cif_plot(a, layout="stacked").fig), figure(stack), no, "drawing and saving a PNG")


class Risks:
    """Given risks in the form of a fitted model of pycrr."""

    def __init__(self, risk):
        self.risk = risk

    def predict_cif(self, X, times):
        return self.risk


def brier_without_competing(t, s, risk, q):
    """The Brier score without the subjects who had a competing event before the horizon (weight 0 in place of 1 / G(T-)): what pycrr and insurance-competing-risks compute."""
    x, v = censoring_steps(t, s)
    G, before = (lambda u: v[np.searchsorted(x, u, side="right") - 1]), []
    for j, u in enumerate(q):
        w = np.where(t > u, 1 / G(u), np.where(s == 1, 1 / G(t), 0.0))
        before.append((w * (risk[:, j] - ((t <= u) & (s == 1))) ** 2).mean())
    return before


def scores():
    sk, cr, pr, ic = package("sksurv.metrics"), package("comprisk"), package("pycrr"), package("insurance_competing_risks")
    q = np.array([3.0, 6.0, 9.0])
    for n, ties in SIZES:
        d = data(n, ties=ties)
        risk = 1 - np.exp(-np.outer(np.exp(0.5 * d["x1"] - 0.3 * d["x2"]), 0.15 * q))
        ours = lambda fun, st: np.array([val(fun(d["t"], d[st], risk[:, j], u)).ravel()[0] for j, u in enumerate(q)])
        if sk:
            y = np.array(list(zip(d["e"] == 1, d["t"])), dtype=[("e", bool), ("t", float)])
            compare("brier_score", "scikit-survival", n, lambda: ours(survx.brier_score, "e"), lambda: sk.brier_score(y, y, 1 - risk, q), lambda a, b: {"brier": (a, b[1])}, "three times")
            if ties:                                                          # G(T-) is the weight of an event at T (Graf et al. 1999); scikit-survival takes G(T), after the censorings at T
                early = np.array(list(zip(d["e"] == 1, d["t"] - 1e-6 * d["e"])), dtype=y.dtype)
                compare("brier_score, G(T-)", "scikit-survival", n, lambda: ours(survx.brier_score, "e"), lambda: sk.brier_score(early, early, 1 - risk, q), lambda a, b: {"brier": (a, b[1])}, "events moved 1e-6 earlier for scikit-survival")
                compare("auc_t, G(T-)", "scikit-survival", n, lambda: ours(survx.auc_t, "e"), lambda: sk.cumulative_dynamic_auc(early, early, risk, q), lambda a, b: {"auc": (a, b[0])}, "events moved 1e-6 earlier for scikit-survival")
            compare("auc_t", "scikit-survival", n, lambda: ours(survx.auc_t, "e"), lambda: sk.cumulative_dynamic_auc(y, y, risk, q), lambda a, b: {"auc": (a, b[0])}, "three times")
        if cr:
            score = lambda metric: package("comprisk.evaluation").score_cr({"m": risk}, d["t"], d["s"], q, metrics=(metric,))
            compare("brier_score, causes", "comprisk", n, lambda: ours(survx.brier_score, "s"), lambda: score("brier"), lambda a, b: {"brier": (a, b.brier["Brier"])}, "three times")
            compare("auc_t, causes", "comprisk", n, lambda: ours(survx.auc_t, "s"), lambda: score("auc"), lambda a, b: {"auc": (a, b.auc["AUC"])}, "three times")
        X = np.zeros((n, 1))
        if pr and n <= 5000:
            theirs = lambda: pr.brier_score(Risks(risk), X, d["t"], d["s"], q)[1]
            compare("brier_score, causes", "pycrr", n, lambda: ours(survx.brier_score, "s"), theirs, lambda a, b: {"brier": (a, b)}, "leaves out the subjects with a competing event")
            compare("formula, competing left out", "pycrr", n, lambda: brier_without_competing(d["t"], d["s"], risk, q), theirs, lambda a, b: {"brier": (a, b)}, "numpy, not SurvX: reproduces its score")
        if ic:
            compare("brier_score, causes", "insurance-competing-risks", n, lambda: ours(survx.brier_score, "s"), lambda: ic.metrics.competing_risks_brier_score(risk, d["t"], d["s"], d["t"], d["s"], q),
                    lambda a, b: {"brier": (a, b)}, "leaves out the subjects with a competing event; censoring distribution interpolated")


def calibration():
    ev, one, cr, sk = package("SurvivalEVAL.evaluations.calibration.single_time.integrated_calibration_index"), package("SurvivalEVAL.evaluations.calibration.single_time.one_calibration"), package("comprisk.evaluation"), package("sksurv.nonparametric")
    u = 5.0
    for n, ties in SIZES:
        d = data(n, ties=ties)
        risk = 1 - np.exp(-0.12 * u * np.exp(0.4 * d["x1"] - 0.2 * d["x2"]))   # not calibrated
        for name, st in (("one event", "e"), ("causes", "s")):
            ours = lambda: survx.calibration(d["t"], d[st], risk, u)
            groups = lambda: survx.calibration(d["t"], d[st], risk, u, smoother="none")
            bins = lambda a: a.to_frame().sort_values("predicted")
            if ev:
                theirs = (lambda: ev.integrated_calibration_index(risk, d["t"], d["e"], u)) if st == "e" else (lambda: ev.integrated_calibration_index_cr(risk, d["t"], d["s"], u))

                def smooth(a, b):
                    c = a.attrs["smooth"].to_frame()
                    g = b["curve"]["grid"]
                    near = np.clip(np.searchsorted(c["predicted"].to_numpy(), g), 1, len(c) - 1)      # the curve of SurvX is given at the predictions: linear between neighbours
                    x, y = c["predicted"].to_numpy(), c["observed"].to_numpy()
                    curve = y[near - 1] + (y[near] - y[near - 1]) * (g - x[near - 1]) / (x[near] - x[near - 1])
                    return {"ici": (a.attrs["ici"], b["ICI"]), "e50": (a.attrs["e50"], b["E50"]), "e90": (a.attrs["e90"], b["E90"]), "curve": (curve, b["curve"]["cal_pred"])}
                compare(f"calibration, {name}", "SurvivalEVAL", n, ours, theirs, smooth, "curve: SurvX interpolated at the grid of SurvivalEVAL")
                if ties and st == "s":                                        # Fine-Gray model of cmprsk::crr in SurvX: Breslow ties, a subject with an event is at risk of censoring at its time
                    code = inspect.getsource(ev)
                    for a, b in ((") / counts[groups]\n", ") * 0.0\n"), ("KaplanMeier(times, events > 0, reverse=True)", "KaplanMeier(times, events == 0)")):
                        if a not in code:
                            raise RuntimeError("the source of SurvivalEVAL has changed")
                        code = code.replace(a, b)
                    same = {}
                    exec(compile(code, "SurvivalEVAL with the tie rules of cmprsk", "exec"), same)
                    compare("calibration, causes, tie rules of cmprsk", "SurvivalEVAL", n, ours, lambda: same["integrated_calibration_index_cr"](risk, d["t"], d["s"], u), lambda a, b: {k: v for k, v in smooth(a, b).items() if k != "curve"}, "Breslow ties and the censoring curve of cmprsk put into the code of SurvivalEVAL")
            if one:
                call = (lambda: one.one_calibration(risk, d["t"], d["e"], u, num_bins=10, binning_strategy="C", method="DN")) if st == "e" else (lambda: one.one_calibration_cr(risk, d["t"], d["s"], u, num_bins=10, binning_strategy="C"))
                compare(f"calibration groups, {name}", "SurvivalEVAL", n, groups, call, lambda a, b: {"observed": (bins(a)["observed"], b[2][::-1]), "predicted": (bins(a)["predicted"], b[3][::-1])})
            if cr:
                compare(f"calibration groups, {name}", "comprisk", n, groups, lambda: cr.calibration_cr({"m": risk[:, None]}, d["t"], d[st], np.array([u])),
                        lambda a, b: {"observed": (bins(a)["observed"], b.sort_values("predicted_decile")["observed_freq"]), "predicted": (bins(a)["predicted"], b.sort_values("predicted_decile")["predicted_decile"])})
            if sk:
                risk_of = (lambda: sk.kaplan_meier_estimator(d["e"] == 1, d["t"])) if st == "e" else (lambda: sk.cumulative_incidence_competing_risks(d["s"], d["t"]))
                compare(f"calibration O/E, {name}", "scikit-survival", n, groups, risk_of, lambda a, b: {"oe": (a.attrs["oe"][0], (1 - at(b[0], b[1], u, 1.0) if st == "e" else at(b[0], b[1][1], u, 0.0)) / risk.mean())}, "estimated risk / mean predicted risk")


def ranking():
    """cindex() and decision_curve()."""
    ll, sk, cr, ev, dca = package("lifelines.utils"), package("sksurv.metrics"), package("comprisk.metrics"), package("SurvivalEVAL"), package("dcurves")
    ci = package("comprisk") if cr else None
    for n, ties in SIZES:
        d = data(n, ties=ties)
        t, e, s, x = d["t"], d["e"], d["s"], 0.5 * d["x1"] - 0.3 * d["x2"]
        tau, small = float(np.quantile(t, 0.8)) + 1e-9, n <= 5000                              # no time equals tau: < and <= agree
        one = lambda a, b: {"C": ([a.concordance], [b])}
        y = np.array(list(zip(e == 1, t)), dtype=[("e", bool), ("t", float)])
        ours = lambda st, m="harrell", **k: (lambda: survx.cindex(x, t, st, method=m, **k))
        if ll and small:
            compare("cindex", "lifelines", n, ours(e), lambda: ll.concordance_index(t, -x, e), one)
        if sk and small:
            compare("cindex", "scikit-survival", n, ours(e), lambda: sk.concordance_index_censored(e == 1, t, x)[0], one)
            compare("cindex, Uno", "scikit-survival", n, ours(e, "uno", tau=tau), lambda: sk.concordance_index_ipcw(y, y, x, tau)[0], one, "weights G(T) in place of G(T-)" if ties else "")
        if ev and small:
            compare("cindex", "SurvivalEVAL", n, ours(e), lambda: ev.concordance(-x, t, e)[0], one)
            compare("cindex, Uno", "SurvivalEVAL", n, ours(e, "uno", tau=tau), lambda: ev.concordance(-x, t, e, t, e, method="Uno", tau=tau)[0], one)
            compare("cindex, causes", "SurvivalEVAL", n, ours(s), lambda: ev.concordance_cr_per_event(x, t, s)[0], one)
            compare("cindex, causes, Uno", "SurvivalEVAL", n, ours(s, "uno", tau=tau), lambda: ev.concordance_cr_per_event(x, t, s, t, s, method="IPCW", tau=tau)[0], one)
        if cr:
            compare("cindex, causes", "comprisk", n, ours(s), lambda: cr.concordance_index_cr(s, t, x), one)
            compare("cindex, causes, Uno", "comprisk", n, ours(s, "uno", tau=tau), lambda: cr.concordance_index_uno_cr(s, t, x, cause=1, tau=tau), one, "weights of the paper with the pairs of the default" if ties else "")
            compare("cindex, causes, Uno, se", "comprisk", n, ours(s, "uno", tau=tau), lambda: ci.concordance_index_ci(s, t, x, tau=tau), lambda a, b: {"C": ([a.concordance], [b.estimate]), "se": ([a.se], [b.se])},
                    "its error includes the estimation of the censoring weights")
        pc, ic = package("pycrr.metrics"), package("insurance_competing_risks.metrics")
        if pc and small:
            m = type("Fixed", (), {"coef_": np.array([1.0])})()
            compare("cindex, causes", "pycrr", n, ours(s), lambda: pc.concordance(m, x[:, None], t, s), one, "counts every subject with the same time as later")
            if n <= 1000:                                                                        # own times without ties and without a cause: the definitions meet
                u = np.random.default_rng(5).permutation(np.arange(1.0, n + 1))
                k = np.where(np.random.default_rng(6).uniform(size=n) < 0.6, 1, 2)
                compare("cindex, causes, no ties, no censoring", "pycrr", n, lambda: survx.cindex(x, u, k), lambda: pc.concordance(m, x[:, None], u, k), one)
                o = np.ones(n, dtype=int)
                compare("auc_t, no censoring", "insurance-competing-risks (its C index)", n, lambda: survx.auc_t(u, o, 1 / (1 + np.exp(-x)), t=n / 2),
                        lambda: ic.competing_risks_c_index(x[:, None], u, o, u, o, n / 2), lambda a, b: {"AUC": ([float(a)], [b])}, "a cumulative/dynamic AUC, not a C index") if ic else None
        if dca and small:
            p = np.round(1 - np.exp(-0.6 * np.exp(x)), 3)
            q = np.arange(1, 50) / 100
            f = pd.DataFrame({"t": t, "e": e, "m": p})
            for h in (6.0,):
                compare("decision_curve", "dcurves", n, lambda: survx.decision_curve(p, t, e, t=h, thresholds=q), lambda: dca.dca(f, "e", ["m"], thresholds=q, time=h, time_to_outcome_col="t"),
                        lambda a, b: {"net benefit": (a.table["net_benefit"][:98], np.r_[b[b["model"] == "m"]["net_benefit"], b[b["model"] == "all"]["net_benefit"]])}, "one event type; 49 thresholds")
            compare("decision_curve, causes", "own formula, numpy", n, lambda: survx.decision_curve(p, t, s, t=6, thresholds=q), lambda: net_benefit_by_hand(p, t, s, 6.0, q), lambda a, b: {"net benefit": (a.table["net_benefit"][:49], b)},
                    "Aalen-Johansen among the subjects above each threshold")


def net_benefit_by_hand(p, t, s, h, thresholds):
    out = []
    for q in thresholds:
        k = p >= q
        tt, ss = t[k], s[k]
        u, first, count = np.unique(tt, return_index=False, return_inverse=True, return_counts=True)
        risk = len(tt) - np.r_[0, np.cumsum(count)[:-1]]
        d1, da = np.bincount(first, ss == 1), np.bincount(first, ss > 0)
        S = np.r_[1, np.cumprod(1 - da / np.maximum(risk, 1))[:-1]] if len(u) else np.empty(0)
        F = float(np.sum((S * d1 / np.maximum(risk, 1))[u <= h])) if len(u) else 0.0
        out.append(k.mean() * (F - (1 - F) * q / (1 - q)))
    return np.array(out)


def split(d):
    """Counting-process rows (start, stop] between the distinct event times, with x1 and x1 * log(stop)."""
    u = np.unique(d["t"][d["e"] == 1])
    start, m = np.r_[0.0, u[:-1]], np.searchsorted(u, d["t"], side="right")
    i, j = np.repeat(np.arange(len(m)), m), np.concatenate([np.arange(k) for k in m])
    return pd.DataFrame(dict(id=i, start=start[j], stop=u[j], e=((d["e"][i] == 1) & (d["t"][i] == u[j])).astype(int), x1=d["x1"][i], x1log=d["x1"][i] * np.log(u[j]), x2=d["x2"][i]))


def binomial_by_packages(d, X, tau, link, censoring=False):
    """The estimating equation of the direct binomial regression put together from packages: the cumulative hazard of censoring by lifelines (Nelson-Aalen), or
    after the Cox model of statsmodels with the covariate x2, the root by scipy. No package has the regression."""
    from lifelines import NelsonAalenFitter
    from statsmodels.duration.hazard_regression import PHReg
    from scipy.optimize import root
    from scipy.special import expit
    t, s = d["t"], d["s"]
    before = np.nextafter(np.minimum(t, tau), 0)
    if censoring:
        # lifelines has Efron's rule for ties only, so that the Cox model is that of statsmodels; its Breslow baseline is written out
        r = np.exp(d["x2"] * PHReg(t, d["x2"][:, None], status=s == 0, ties="breslow").fit(gtol=1e-12).params[0])
        o = np.argsort(t, kind="stable")
        first = np.searchsorted(t[o], t[o], side="left")
        H = at(t[o], np.cumsum((s[o] == 0) / np.cumsum(r[o][::-1])[::-1][first]), before, 0.0) * r
    else:
        m = NelsonAalenFitter(nelson_aalen_smoothing=False).fit(t, s == 0).cumulative_hazard_
        H = at(m.index.values, m.values[:, 0], before, 0.0)
    y = np.exp(H) * ((s == 1) & (t <= tau))

    def equation(b):
        eta = X @ b
        if link == "logit":
            mu = expit(eta)
            return X.T @ (y - mu), -(X.T * (mu * (1 - mu))) @ X
        u = np.exp(eta)
        mu = -np.expm1(-u)
        g = u / mu
        return X.T @ (g * y - u), (X.T * (y * g * (1 - g * np.exp(-u)) - u)) @ X
    return root(equation, np.r_[-0.5, np.zeros(X.shape[1] - 1)], jac=True, tol=1e-12).x


def binreg():
    sm = package("statsmodels.api")
    f = "Event(t, s) ~ x1 + x2"
    for n, ties in SIZES:
        d = data(n, ties=ties)
        X = np.column_stack([np.ones(n), d["x1"], d["x2"]])
        for link in ("logit", "cloglog"):
            coef = lambda a, b: {"coefficients": (a.coef(), b)}
            compare(f"cifreg_binom {link}", "lifelines+scipy", n, lambda: survx.cifreg_binom(f, d, time=4, link=link), lambda: binomial_by_packages(d, X, 4, link), coef,
                    "Nelson-Aalen estimate of the censoring distribution; root of the equation without standard errors")
            compare(f"cifreg_binom {link}, cens", "statsmodels+scipy", n, lambda: survx.cifreg_binom(f, d, time=4, link=link, censoring="~ x2"), lambda: binomial_by_packages(d, X, 4, link, True), coef,
                    "Cox model for the censoring time (Breslow baseline)")
            if sm is None:
                continue
            # without censoring before the time it is a binomial regression of the event indicator
            y = ((d["s"] == 1) & (d["t"] <= 1)).astype(float)
            u = {**d, "s": np.where(d["s"] == 0, 2, d["s"])}
            family = sm.families.Binomial(sm.families.links.Logit() if link == "logit" else sm.families.links.CLogLog())
            fit = lambda **k: sm.GLM(y, X, family=family).fit(tol=1e-12, **k)
            both = lambda a, b: {"coefficients": (a.coef(), b.params), "robust se": (np.sqrt(np.diag(a.vcov().values)), b.bse), "prediction": (a.predict(), b.fittedvalues)}
            compare(f"cifreg_binom {link}, all known", "statsmodels", n, lambda: survx.cifreg_binom(f, u, time=1, link=link, variance="robust"), lambda: fit(cov_type="HC0"), both, "GLM with cov_type='HC0'")
            compare(f"cifreg_binom {link}, clusters", "statsmodels", n, lambda: survx.cifreg_binom(f + " + cluster(id)", u, time=1, link=link, variance="robust"),
                    lambda: fit(cov_type="cluster", cov_kwds=dict(groups=d["id"], use_correction=False)), both, "GLM with cov_type='cluster', without the correction for few clusters")


def leave_one_out(t, s, q, measure):
    """Pseudo-observations by n separate estimates without one subject: lifelines (survival, restricted mean), scikit-survival (incidence)."""
    from lifelines import KaplanMeierFitter
    from sksurv.nonparametric import cumulative_incidence_competing_risks as incidence

    def estimate(t, s):
        if measure == "cuminc":
            x, y = incidence(s, t)
            return at(x, y[1], q, 0.0)
        m = KaplanMeierFitter().fit(t, s > 0).survival_function_
        x, y = m.index.values, m.values[:, 0]
        return at(x[1:], y[1:], q, 1.0) if measure == "survival" else np.array([area(np.r_[x, u][np.r_[x, u] <= u], np.r_[y, 0], 0, u) for u in q])
    n, full = len(t), estimate(t, s)
    keep = ~np.eye(n, dtype=bool)
    return np.array([n * full - (n - 1) * estimate(t[k], s[k]) for k in keep])


def pseudo():
    """pseudo_glm(): survml has the pseudo-observations, the regression and the sandwich variance; with the pseudo-observations of lifelines and scikit-survival
    the GEE of statsmodels gives them too. No package has weights, clusters or the corrected variance."""
    ps, sm = package("survml.pseudo"), package("statsmodels.api")
    f, q = "Event(t, s) ~ x1 + x2", [2.0, 5.0]
    both = lambda a, b: {"coefficients": (a.coef(), b[0]), "robust se": (np.sqrt(np.diag(a.vcov().values)), b[1])}
    for n, ties in ((500, True), (2000, False), (5000, False)):
        d = data(n, ties=ties)
        X = np.column_stack([d["x1"], d["x2"]])
        links = {"identity": sm.families.links.Identity(), "log": sm.families.links.Log(), "logit": sm.families.links.Logit(), "cloglog": sm.families.links.CLogLog()}

        def order(m):                                                          # intercepts of the times, covariates
            return np.asarray(m.coef_), np.sqrt(np.diag(m.covariance_))
        for measure, kind in (("survival", "survival"), ("cuminc", "cif")):
            for link in ("identity", "log", "cloglog"):
                if kind == "survival" and link == "cloglog" or kind == "cif" and n == 5000:
                    continue                                                   # another link: S = exp(-exp(eta)) in survml, 1 - exp(-exp(eta)) here; 5000 estimates of the incidence take 12 s
                compare(f"pseudo_glm {measure} {link}", "survml", n, lambda: survx.pseudo_glm(f, d, q, type=measure, link=link), lambda: order(ps.PseudoRegression(kind, times=q, link=link).fit(X, d["t"], d["s"])), both)
        compare("pseudo_glm rmst", "survml", n, lambda: survx.pseudo_glm(f, d, 5, type="rmst"), lambda: order(ps.PseudoRegression("rmst", tau=5).fit(X, d["t"], d["s"])), both)
        if n > 500:
            continue
        D = np.vstack([np.column_stack([np.tile(np.eye(2)[k], (n, 1)), X]) for k in (0, 1)])
        for measure, link in (("cuminc", "identity"), ("cuminc", "logit"), ("cuminc", "cloglog"), ("survival", "log"), ("rmst", "identity"), ("rmst", "log")):
            def gee():
                y = leave_one_out(d["t"], d["s"], q, measure)
                m = sm.GEE(y.T.ravel(), D, np.tile(np.arange(n), 2), family=sm.families.Gaussian(links[link], check_link=False))
                r = m.fit(maxiter=500, ctol=1e-12, start_params=np.r_[links[link](y.mean(axis=0)), 0, 0])
                return r.params, r.bse
            compare(f"pseudo_glm {measure} {link}", "lifelines/sksurv+statsmodels", n, lambda: survx.pseudo_glm(f, d, q, type=measure, link=link), gee, both, "n + 1 estimates and GEE with independence")


def fg_path():
    """fg_path(): comprisk has the same penalties for the Fine-Gray model; without competing events scikit-survival has the elastic net of the Cox model."""
    cr, sk = package("comprisk"), package("sksurv.linear_model")
    for n, p in ((500, 10), (2000, 20)):
        d = data(n)
        X = np.random.default_rng(5).normal(size=(n, p))
        X[:, 0], X[:, 1] = d["x1"], d["x2"]
        d |= {f"z{j}": X[:, j] for j in range(p)}
        F = " + ".join(f"z{j}" for j in range(p))
        top = survx.fg_path(f"Event(t, s) ~ {F}", d, select="none", nlambda=2).lambda_[0]
        grid = np.geomspace(top, top * 0.01, 50)
        note = "the same 50 values of lambda"
        if cr:
            for ours, theirs, k in (("lasso", "lasso", 1.0), ("enet", "elasticnet", 0.5), ("ridge", "ridge", 1.0), ("scad", "scad", 1.0), ("mcp", "mcp", 1.0))[:5 if n == 500 else 2]:
                compare(f"fg_path {ours}", "comprisk", n, lambda: survx.fg_path(f"Event(t, s) ~ {F}", d, penalty=ours, lambda_=grid, select="bic", gamma={"scad": 3.7, "mcp": 2.7}.get(ours)),
                        lambda: cr.PenalizedFineGrayRegression(penalty=theirs, l1_ratio=k, lambdas=grid, tol=1e-7, max_iter=10000).fit(X, d["t"], d["s"]),
                        lambda a, b: {"coefficients": (a.beta.values, np.reshape(b.coef_path_, (-1, 50)).T)}, note)
            if n == 500:
                compare("fg_path lasso, 10 folds", "comprisk", n, lambda: survx.fg_path(f"Event(t, s) ~ {F}", d, lambda_=grid, rng=1), lambda: cr.PenalizedFineGrayRegression(lambdas=grid, cv=10, cv_random_state=1, tol=1e-7, max_iter=10000).fit(X, d["t"], d["s"]),
                        lambda a, b: {"coefficients": (a.beta.values, np.reshape(b.coef_path_, (-1, 50)).T)}, note)
    # Without competing events. Coxnet stops the path when the likelihood no longer improves: both sides get the values of lambda that it reaches.
    # Its solutions violate the optimality conditions by 2e-7 at the tolerance 1e-9, those of SurvX by 5e-9.
    for n, p in ((500, 10), (2000, 20), (10000, 20), (500, 100), (2000, 200)) if sk else ():
        d = data(n)
        X = np.random.default_rng(5).normal(size=(n, p))
        X[:, 0], X[:, 1] = d["x1"], d["x2"]
        d |= {f"z{j}": X[:, j] for j in range(p)}
        F = " + ".join(f"z{j}" for j in range(p))
        y = np.array(list(zip(d["e"] == 1, d["t"])), dtype=[("e", bool), ("t", float)])
        Z = (X - X.mean(axis=0)) / X.std(axis=0)
        top = np.geomspace(1, 0.01, 50) * survx.fg_path(f"Event(t, e) ~ {F}", d, select="none", nlambda=2).lambda_[0]
        for a in (1.0, 0.5) if p <= 20 else (1.0,):
            for tol in (1e-7, 1e-9, 1e-12):
                def coxnet(grid):
                    return sk.CoxnetSurvivalAnalysis(l1_ratio=a, alphas=grid, normalize=False, tol=tol, max_iter=1000000).fit(Z, y)
                grid = top[:coxnet(top).coef_.shape[1]]
                compare(f"fg_path {'lasso' if a == 1 else 'enet'}, no competing", "scikit-survival", n,
                        lambda: survx.fg_path(f"Event(t, e) ~ {F}", d, penalty="lasso" if a == 1 else "enet", alpha=a, lambda_=grid, select="none"),
                        lambda: coxnet(grid), lambda a, b: {"coefficients": (a.beta.values[:b.coef_.shape[1]], (b.coef_ / X.std(axis=0)[:, None]).T)},
                        f"p = {p}, {len(grid)} values of lambda, its tolerance {tol:g}")


def projection(F, step, solver="bvls"):
    """The nearest coherent curves of one subject as a non-negative least squares problem (scipy): the increments of the curves and the probability of no
    event are non-negative and add up to one. No package has the method. nnls is the faster solver, but ends at a wrong solution for some
    subjects (3 of 86, up to 8e-3; optimality conditions violated by 4e-3); bvls agrees with SurvX to 5e-14."""
    from scipy.optimize import lsq_linear, nnls
    K, J = F.shape
    A = np.kron(np.eye(K), np.tril(np.ones((J, J))) * np.sqrt(step)[:, None])
    A = np.vstack([np.column_stack([A, np.zeros(K * J)]), np.full(K * J + 1, 100.0)])
    total = 1.0                                       # method of multipliers
    for _ in range(8):
        b = np.r_[(F * np.sqrt(step)).ravel(), 100.0 * total]
        x = nnls(A, b, maxiter=100 * A.shape[1])[0] if solver == "nnls" else lsq_linear(A, b, (0, np.inf), method="bvls", tol=1e-15).x
        total += 1.0 - x.sum()
        if abs(1.0 - x.sum()) < 1e-13:
            break
    return np.cumsum(x[:-1].reshape(K, J), axis=1)


def coherent():
    """cif_coherent(): the Fine-Gray curves of pycmprsk for both causes, made coherent by a quadratic programme of scipy."""
    pc = package("pycmprsk")
    four, r = dict(x1=[0.0, 2.5, 3.5, -4.0], x2=[0.0, 1.0, 0.0, 1.0]), np.random.default_rng(3)
    many = dict(x1=r.normal(0, 1.5, 200), x2=r.integers(0, 2, 200).astype(float))
    for n, new in ((100, four), (200, four), (400, four), (400, many)):
        Z = np.column_stack([new["x1"], new["x2"]])
        d = data(n, ties=True)
        X, q = np.column_stack([d["x1"], d["x2"]]), np.array([1.0, 4.0, 8.0])
        x = np.unique(np.r_[0, d["t"][(d["s"] > 0) & (d["t"] < 14)], q])
        step = np.diff(np.r_[x, 14])

        crr = [pc.crr(d["t"], d["s"], X, failcode=k, gtol=1e-12, maxiter=50) for k in (1, 2)]
        fits = [survx.fg("Event(t, s) ~ x1 + x2", d, cause=k) for k in (1, 2)]

        def theirs(solver="bvls"):
            curves = []
            for m in crr:
                v = pc.predict_crr(m, Z)
                curves.append([at(v[:, 0], v[:, 1 + j], x, 0.0) for j in range(len(Z))])
            F = np.swapaxes(np.array(curves), 0, 1)
            G = np.array([f if f[:, -1].sum() <= 1 else projection(f, step, solver) for f in F])
            return F[..., np.isin(x, q)], G[..., np.isin(x, q)]
        ours = lambda: survx.cif_coherent(*fits, newdata=new, times=q, tau=14, interval=False)
        compare("cif_coherent", "pycmprsk+scipy", n, ours, theirs, lambda a, b: {"separate": (a.estimates["cif"], b[0]), "coherent": (a.estimates["coherent"], b[1])}, f"curves of the fitted models and quadratic programme, {len(Z)} subjects")
        compare("cif_coherent", "pycmprsk+nnls", n, ours, lambda: theirs("nnls"), lambda a, b: {"separate": (a.estimates["cif"], b[0]), "coherent": (a.estimates["coherent"], b[1])}, f"curves of the fitted models and quadratic programme, {len(Z)} subjects")


def tt():
    ll, sm = package("lifelines"), package("statsmodels.duration.hazard_regression")
    q = np.array([1.0, 3.0, 8.0])
    for n, ties in ((500, True), (1000, False)):
        d = data(n, ties=ties)
        long = split(d)
        X = ["x1", "x1log", "x2"]
        ours = lambda: survx.tt_effect(survx.cox("Event(t, e) ~ x1 + tt(x1) + x2", d, tt=np.log), times=q).to_frame()

        def effect(b, V):
            a = np.c_[np.ones(3), np.log(q), np.zeros(3)]
            return a @ b, np.sqrt(np.einsum("ij,jk,ik->i", a, V, a))
        note = f"{len(long)} rows (start, stop], split before the timing"
        if ll:
            def lines(a, b):
                k = [list(b.params_.index).index(i) for i in X]               # the variance matrix of lifelines has no names
                v = effect(b.params_[X].to_numpy(), np.asarray(b.variance_matrix_)[np.ix_(k, k)])
                return {"log_hr": (a["log_hr"], v[0]), "se": (a["se"], v[1])}
            compare("tt_effect", "lifelines", n, ours, lambda: ll.CoxTimeVaryingFitter().fit(long, event_col="e", id_col="id", start_col="start", stop_col="stop"), lines, note)
        if sm:
            def stats(a, b):
                v = effect(b.params, b.cov_params())
                return {"log_hr": (a["log_hr"], v[0]), "se": (a["se"], v[1])}
            for shift, why in ((0.0, "; statsmodels counts a row at risk at its own start"), (1e-7, "; starts moved by 1e-7, so that rows are (start, stop]")):
                compare("tt_effect" + (", (start, stop]" if shift else ""), "statsmodels", n, ours, lambda: sm.PHReg(long["stop"], long[X], long["e"], entry=long["start"] + shift, ties="efron").fit(), stats, note + why)


def parametric_x():
    """Distributions with covariates: Poisson regression (the likelihood of the exponential and the piecewise exponential model up to a constant),
    the spline and the generalized gamma regression of lifelines, and the Gompertz hazard given to its general class of parametric regressions."""
    ll, glm, sp = package("lifelines"), package("statsmodels.api"), package("surpyval")
    for n in (500, 5000, 50000):
        d = data(n)
        D = pd.DataFrame({k: d[k] for k in ("t", "e", "x1", "x2")})
        last = lambda a: (val(a.coef()), np.sqrt(np.diag(np.asarray(a.vcov()))))
        if glm:
            for name, cuts in (("exponential", []), ("pwexp", [2.0, 5.0])):
                left, right = np.r_[0.0, cuts], np.r_[cuts, np.inf]
                part = [d["t"] > a for a in left]
                time_ = np.concatenate([np.minimum(d["t"][k], b) - a for k, a, b in zip(part, left, right)])
                event = np.concatenate([(d["e"][k] == 1) & (d["t"][k] <= b) for k, b in zip(part, right)]).astype(float)
                M = np.column_stack([np.ones(time_.size)] + [np.concatenate([d[v][k] for k in part]) for v in ("x1", "x2")] + [np.concatenate([np.full(k.sum(), float(i == j)) for i, k in enumerate(part)]) for j in range(1, len(part))])
                constant = float((event * np.log(time_)).sum())
                compare(f"parsurv {name}, x", "statsmodels", n, lambda: survx.parsurv("Event(t, e) ~ x1 + x2", d, baseline=name, **({"cuts": cuts} if cuts else {})),
                        lambda: glm.GLM(event, M, family=glm.families.Poisson(), offset=np.log(time_)).fit(tol=1e-12), lambda a, b: {"coef": (last(a)[0], b.params), "se": (last(a)[1], b.bse), "loglik": (a.loglik, b.llf - constant)},
                        "Poisson regression, offset log(time)" + (", rows split before the timing" if cuts else ""))
        if sp:
            Z, c, knots = np.c_[d["x1"], d["x2"]], 1 - d["e"], np.log([d["t"][d["e"] == 1].min(), 2.0, 5.0, d["t"][d["e"] == 1].max()])

            def values(a, b, sign=1.0):
                q = b.summary().loc["coefficients"]
                return {"coef": (sign * last(a)[0][1:3], q["coef"]), "se": (last(a)[1][1:3], q["se(coef)"]), "loglik": (a.loglik, -b.neg_ll())}
            for name, more, fitter, sign in (("gompertz", {}, sp.PH(sp.Gompertz), 1.0), ("rp", {"knots": [2.0, 5.0]}, sp.RoystonParmarRegression(knots=knots), 1.0), ("gengamma", {}, sp.AFT(sp.GeneralizedGamma), -1.0)):
                if n <= 5000 or name == "rp":
                    compare(f"parsurv {name}, x", "surpyval", n, lambda: survx.parsurv("Event(t, e) ~ x1 + x2", d, baseline=name, **more), lambda: fitter.fit(d["t"], Z, c=c), lambda a, b: values(a, b, sign))
                if n == 500:
                    compare(f"parsurv {name}, x, entry", "surpyval", n, lambda: survx.parsurv("Event(t, e, entry) ~ x1 + x2", d, baseline=name, **more), lambda: fitter.fit(d["t"], Z, c=c, tl=d["entry"]), lambda a, b: values(a, b, sign))
        if ll:
            from lifelines.fitters.coxph_fitter import ParametricSplinePHFitter
            from lifelines.fitters import ParametricRegressionFitter
            import autograd.numpy as anp

            class Gompertz(ParametricRegressionFitter):
                _fitted_parameter_names = ["rate_", "shape_"]

                def _cumulative_hazard(self, params, T, Xs):
                    a = params["shape_"][0]
                    return anp.exp(anp.dot(Xs["rate_"], params["rate_"])) * anp.expm1(a * T) / a

                def _create_initial_point(self, Ts, E, entries, weights, Xs):
                    return {"rate_": np.zeros(Xs["rate_"].shape[1]), "shape_": np.array([0.01])}

            def values(a, b, loc, sign=1.0):
                p, v = b.params_, b.standard_errors_
                names = [(loc, "x1"), (loc, "x2")]
                return {"coef": (sign * last(a)[0][1:3], p[names]), "se": (last(a)[1][1:3], v[names]), "loglik": (a.loglik, b.log_likelihood_)}
            compare("parsurv gompertz, x", "lifelines", n, lambda: survx.parsurv("Event(t, e) ~ x1 + x2", d, baseline="gompertz"),
                    lambda: Gompertz().fit(D, "t", "e", regressors={"rate_": "1 + x1 + x2", "shape_": "1"}), lambda a, b: values(a, b, "rate_"), "cumulative hazard written in this script, likelihood and fit of lifelines")
            inner = [2.0, 5.0]
            start = {"beta_": np.array([-1.0, 0.0, 0.0]), "phi1_": np.array([1.0]), "phi2_": np.array([0.0]), "phi3_": np.array([0.0])}
            knots = np.r_[d["t"][d["e"] == 1].min(), inner, d["t"][d["e"] == 1].max()]
            compare("parsurv rp, x", "lifelines", n, lambda: survx.parsurv("Event(t, e) ~ x1 + x2", d, baseline="rp", knots=inner),
                    lambda: ParametricSplinePHFitter(None, None, n_baseline_knots=3, knots=knots).fit(D, "t", "e", regressors={"beta_": "1 + x1 + x2", "phi1_": "1", "phi2_": "1", "phi3_": "1"}, initial_point=start), lambda a, b: values(a, b, "beta_"),
                    "the same four knots; start near a Weibull model (the default start of lifelines fails at n = 5000)")
            if n <= 5000:
                compare("parsurv gengamma, x", "lifelines", n, lambda: survx.parsurv("Event(t, e) ~ x1 + x2", d, baseline="gengamma"),
                        lambda: ll.GeneralizedGammaRegressionFitter().fit(D, "t", "e", regressors={"mu_": "1 + x1 + x2", "sigma_": "1", "lambda_": "1"}), lambda a, b: values(a, b, "mu_"), "lifelines gives the standard errors to the wrong parameters")
                if n == 500:
                    compare("parsurv gengamma, x", "numerical Hessian", n, lambda: survx.parsurv("Event(t, e) ~ x1 + x2", d, baseline="gengamma"), lambda: gengamma_se(d, last(survx.parsurv("Event(t, e) ~ x1 + x2", d, baseline="gengamma"))[0]),
                            lambda a, b: {"se": (last(a)[1], b)}, "log-likelihood written with scipy.special, not a package")


def gengamma_se(d, p):
    """Standard errors at the estimate p = (intercept, x1, x2, log scale, Q > 0) from central differences of the log-likelihood (Richardson extrapolation)."""
    from scipy.special import gammaincc, gammaln
    X, y, e = np.c_[np.ones(d["t"].size), d["x1"], d["x2"]], np.log(d["t"]), d["e"] == 1

    def ll(p):
        q, g = p[4], p[4] ** -2
        w = q * (y - X @ p[:3]) / np.exp(p[3])
        return (np.log(q) - p[3] - y + g * np.log(g) + g * (w - np.exp(w)) - gammaln(g))[e].sum() + np.log(gammaincc(g, g * np.exp(w)))[~e].sum()

    def hessian(h):
        k = np.eye(5) * h
        return np.array([[(ll(p + a + b) - ll(p + a - b) - ll(p - a + b) + ll(p - a - b)) / (4 * h * h) for a in k] for b in k])
    return np.sqrt(np.diag(np.linalg.inv((hessian(1e-3) - 4 * hessian(5e-4)) / 3)))


def area(x, y, a, b):
    """Integral from a to b of the step function with the values y from x on (0 before)."""
    g = np.r_[a, x[(x > a) & (x < b)], b]
    return (np.diff(g) * at(x, y, g[:-1], 0.0)).sum()


def areas():
    ml, sk, sp = package("survml"), package("sksurv.nonparametric"), package("surpyval")
    tau = 8.0
    for n, ties in SIZES:
        d = data(n, ties=ties)
        two = d["grp"] < 2
        t, s, e, g = d["t"][two], d["s"][two], d["e"][two], d["grp"][two]
        h = dict(t=t, s=s, e=e, g=g)
        if ml:
            compare("rmst", "survml", n, lambda: survx.rmst(d["t"], d["e"], tau), lambda: ml.rmst(d["t"], d["e"], tau), lambda a, b: {"rmst": (val(a)[0], b[0]), "se": (val(a)[1], b[1])})
            compare("rmtl", "survml", n, lambda: survx.rmtl("Event(t, s) ~ g", h, tau=tau).to_frame(), lambda: [ml.rmtl(t[g == k], s[g == k], tau) for k in (0, 1)], lambda a, b: {"rmtl": (a["rmtl"], b)}, "survml gives no standard error")
            compare("rmtl_test", "survml", n, lambda: survx.rmtl_test("Event(t, s) ~ g", h, tau=tau), lambda: ml.rmtl(t[g == 1], s[g == 1], tau) - ml.rmtl(t[g == 0], s[g == 0], tau), lambda a, b: {"difference": (a["difference"], b)})
            compare("rmtl, one event", "survml", n, lambda: survx.rmtl("Event(t, e) ~ g", h, tau=tau).to_frame(), lambda: [ml.rmst(t[g == k], e[g == k], tau) for k in (0, 1)],
                    lambda a, b: {"rmtl": (a["rmtl"], [tau - v[0] for v in b]), "se": (a["se"], [v[1] for v in b])}, "without competing events RMTL = tau - RMST")
            compare("rmtl_test, one event", "survml", n, lambda: survx.rmtl_test("Event(t, e) ~ g", h, tau=tau), lambda: ml.rmst_test(t[np.argsort(g, kind="stable")], e[np.argsort(g, kind="stable")], np.sort(g), tau),
                    lambda a, b: {"difference": (a["difference"], -b.difference), "p": (a["p.value"], b.p_value)}, "without competing events the test is rmst_test")
            if n == 500:
                def jackknife():
                    out = []
                    for k in (0, 1):
                        tk, sk_ = t[g == k], s[g == k]
                        v = np.array([ml.rmtl(np.delete(tk, i), np.delete(sk_, i), tau) for i in range(tk.size)])
                        out.append(np.sqrt((tk.size - 1) / tk.size * ((v - v.mean()) ** 2).sum()))
                    return out
                compare("rmtl, competing events", "jackknife survml", n, lambda: survx.rmtl("Event(t, s) ~ g", h, tau=tau, variance="ij").to_frame(), jackknife, lambda a, b: {"se": (a["se"], b)}, "leave-one-out jackknife of rmtl of survml: equal up to the order 1/n")
        if sp:
            groups = lambda: [sp.CompetingRisks.fit(t[g == k], np.where(s[g == k] == 0, None, s[g == k]), how="Kaplan-Meier") for k in (0, 1)]
            compare("rmtl", "surpyval", n, lambda: survx.rmtl("Event(t, s) ~ g", h, tau=tau).to_frame(), lambda: [m.rmtl(1, tau=tau) for m in groups()], lambda a, b: {k: (a[k], [v[k] for v in b]) for k in ("rmtl", "se", "lower", "upper")})
            compare("rmtl_test", "surpyval", n, lambda: survx.rmtl_test("Event(t, s) ~ g", h, tau=tau), lambda: (lambda m: sp.rmtl_diff(m[1], m[0], 1, tau=tau))(groups()),
                    lambda a, b: {"difference": (a["difference"], b["difference"]), "se": (a["se"], b["se"]), "p": (a["p.value"], b["p_value"])})
        if sk:
            def curves(cause=1):
                return [(lambda r: (r[0], r[1][cause]))(sk.cumulative_incidence_competing_risks(s[g == k], t[g == k])) for k in (0, 1)]

            def between(a, b):
                lo, hi = a["interval"]
                x = np.unique(np.r_[b[0][0], b[1][0]])
                return {"statistic": (a["statistic"], np.sqrt(t.size) * area(x, np.abs(at(*b[0], x, 0.0) - at(*b[1], x, 0.0)), lo, hi))}
            compare("area_test", "scikit-survival", n, lambda: survx.area_test(t, s, g, B=0), curves, between, "sqrt(n) times the area between the two curves of scikit-survival; no package has the test")
            compare("pepe_mori_test", "scikit-survival", n, lambda: survx.pepe_mori_test(t, s, g, tau=tau), lambda: (curves(), curves(2), [sk.kaplan_meier_estimator(s[g == k] == 0, t[g == k]) for k in (0, 1)]),
                    lambda a, b: pepe_mori(a, t, s, g, tau, *b), "the formulas of Pepe and Mori (1993) on the curves of scikit-survival; no package has the test")


def pepe_mori(a, t, s, g, tau, F, Fd, C):
    """WP, its variance (Theorem 1 (i)) and the statistic from the curves: F of the cause, Fd of the competing events, C of the censoring times."""
    x = np.r_[np.unique(t[t < tau]), tau]
    step = np.diff(x)
    n = [(g == k).sum() for k in (0, 1)]
    P, D = [at(*f, x[:-1], 0.0) for f in F], [at(*f, x[:-1], 0.0) for f in Fd]
    c = [at(C[k][0], C[k][1], x[:-1], 1.0) for k in (0, 1)]                   # censorings after events at the same time: checked by the difference
    W = c[0] * c[1] / ((n[0] * c[0] + n[1] * c[1]) / t.size)
    est = np.sqrt(n[0] * n[1] / t.size) * (W * (P[0] - P[1]) * step).sum()
    var = 0.0
    for k in (0, 1):
        tk, sk_ = t[g == k], s[g == k]
        o = np.sort(tk)
        after = lambda f: np.r_[np.cumsum((W * f * step)[::-1])[::-1], 0.0]
        whole, own, other = after(np.ones(step.size)), after(1 - P[k]), after(P[k])
        for cause, v in ((1, own), (2, other)):
            at_ = tk[(sk_ == cause) & (tk < tau)]
            Y = tk.size - np.searchsorted(o, at_, side="left")
            j = np.searchsorted(x, at_)
            inner = v[j] - (D[k][j] * whole[j] if cause == 1 else 0.0)        # int_t^tau W(u) {1 - F(u) - Fd(t)} du, int_t^tau W(u) F(u) du
            var += n[1 - k] / t.size * tk.size * (inner ** 2 / (Y * (Y - 1.0))).sum()
    return {"estimate": (a["estimate"], est), "se": (a["se"], np.sqrt(var)), "statistic": (a["statistic"], est ** 2 / var)}


def zph_by_hand(X, t, e, b):
    """Grambsch and Therneau (1994) with the event times as they are, one numpy pass over sorted times without ties: the score test of every coefficient and of
    all (the information at every event), and the form of lifelines, which puts the average information in its place (their eq. 9)."""
    o = np.argsort(-t)
    X, e, g = X[o], e[o] == 1, t[o]
    w = np.exp(X @ b)
    s0, s1, s2 = np.cumsum(w), np.cumsum(w[:, None] * X, axis=0), np.cumsum(w[:, None, None] * X[:, :, None] * X[:, None, :], axis=0)
    m = (s1 / s0[:, None])[e]
    V, res, g = (s2 / s0[:, None, None])[e] - m[:, :, None] * m[:, None, :], X[e] - m, g[e] - g[e].mean()
    U, I0, I1, I2 = g @ res, V.sum(axis=0), np.tensordot(g, V, 1), np.tensordot(g * g, V, 1)
    A = I2 - I1 @ np.linalg.solve(I0, I1)
    C = np.linalg.inv(I0)
    return np.r_[U ** 2 / np.diag(A), U @ np.linalg.solve(A, U)], len(g) * (C @ U) ** 2 / (np.diag(C) * (g @ g))


def ph_tests():
    """ph_test(): lifelines and pycrr have approximations of the two tests. Their numbers are reproduced here from their formulas."""
    ls, ll, pr = package("lifelines.statistics"), package("lifelines"), package("pycrr")

    def quiet(f):
        with contextlib.redirect_stdout(io.StringIO()):
            return f()
    for n in (500, 5000, 50000):
        d = data(n)
        d["t"] = (np.argsort(np.argsort(d["t"], kind="stable")) + 1) * 15.0 / n                   # no ties
        X, F = np.column_stack([d["x1"], d["x2"]]), "Event(t, e) ~ x1 + x2"
        fit = survx.cox(F, d)
        ours = lambda: survx.ph_test(fit, "identity")
        compare("ph_test cox", "own formula", n, ours, lambda: zph_by_hand(X, d["t"], d["e"], val(fit.coef())), lambda a, b: {"chisq": (a.table["chisq"], b[0])}, "numpy, not a package: the exact information at every event")
        if ll:
            D = pd.DataFrame(dict(t=d["t"], e=d["e"], x1=d["x1"], x2=d["x2"]))
            other = ll.CoxPHFitter().fit(D, "t", "e", fit_options=dict(precision=1e-12))
            theirs = lambda: ls.proportional_hazard_test(other, D, "identity")
            compare("ph_test cox", "lifelines", n, ours, theirs, lambda a, b: {"chisq": (a.table["chisq"][:2], b.test_statistic)}, "average information in place of the information at every event; no global test")
            compare("formula, average inform.", "lifelines", n, lambda: zph_by_hand(X, d["t"], d["e"], val(fit.coef())), theirs, lambda a, b: {"chisq": (a[1], b.test_statistic)}, "numpy, not SurvX: reproduces its statistic")
        if pr and n <= 5000:
            mine = survx.fg("Event(t, s) ~ x1 + x2", d)
            theirs = lambda: quiet(pr.FineGrayModel().fit(X, d["t"], d["s"]).check_proportionality)
            compare("ph_test fg", "pycrr", n, lambda: survx.ph_test(survx.fg("Event(t, s) ~ x1 + x2", d), "identity"), theirs, lambda a, b: {"chisq": (a.table["chisq"], b["chisq"])}, "squared correlation of residuals and time; global: their sum; fits included on both sides (its fit computes the residuals)")

            def correlation():
                T = survx.ph_test(mine, "identity").tests[0]
                r = np.array([np.corrcoef(T.x, T.y[:, j])[0, 1] for j in range(2)]) ** 2 * len(T.x)
                return np.r_[r, r.sum()]
            compare("formula, correlation", "pycrr", n, correlation, theirs, lambda a, b: {"chisq": (a, b["chisq"])}, "numpy from the residuals of ph_test(): reproduces its statistic")


def adjusted_risk():
    """adjusted_risk(): causallib (standardisation of a Cox model of lifelines; weighting with scikit-learn and the Kaplan-Meier estimate of lifelines), statsmodels (weighted incidence
    of a cause) and the influence function of pytmle, which is written with the martingales of the events instead of the one of the censoring: with the same models of the outcome, the
    treatment and the censoring, the one-step estimate from it is AIPTW. pytmle itself (targeted likelihood with cross-fitting) is another estimator."""
    import sys
    import types
    cs, lm, ll, dr = package("causallib.survival"), package("sklearn.linear_model"), package("lifelines"), package("statsmodels.duration.survfunc")
    try:
        sys.modules.setdefault("mlflow", types.ModuleType("mlflow"))                       # pytmle imports it for logging, which is not used here
        from pytmle.get_influence_curve import get_ic
    except Exception as e:  # noqa: BLE001
        print("pytmle:", e)
        get_ic = None
    at = [2.0, 5.0]
    for n in (300, 1000, 5000, 20000):
        g = np.random.default_rng(n)
        d = data(n)
        d["a"] = (g.uniform(size=n) < 1 / (1 + np.exp(-0.7 * d["x1"] + 0.3 * d["x2"]))).astype(int)
        frame = pd.DataFrame({k: d[k] for k in ("a", "x1", "x2")})
        X, a, t = frame[["x1", "x2"]], frame["a"], pd.Series(d["t"])
        cx, cc = survx.cox("Event(t, e) ~ a + x1 + x2", d), survx.csc("Event(t, s) ~ a + x1 + x2", d)
        ours = lambda m, f=cx, **k: (lambda: survx.adjusted_risk(f, d, "a", times=at, method=m, B=0, **k).risk["risk"])
        if cs and ll and lm and n <= 5000:                                                 # causallib turns the times into whole numbers: ranks, so that no ties arise
            from causallib.estimation import IPW
            r = {**d, "t": np.argsort(np.argsort(d["t"], kind="stable")) + 1.0}
            u, e, when = pd.Series(r["t"]), pd.Series(r["e"]), [n // 4, n // 2]
            own = lambda m: (lambda: survx.adjusted_risk(survx.cox("Event(t, e) ~ a + x1 + x2", r), r, "a", times=when, method=m, B=0).risk["risk"])
            here = lambda c: np.concatenate([[1 - v[k].iloc[0] for v in c] for k in (0, 1)])

            def standard():
                m = cs.StandardizedSurvival(survival_model=ll.CoxPHFitter(), stratify=False).fit(X, a, u, e, fit_kwargs=dict(fit_options=dict(precision=1e-10)))
                return [m.estimate_population_outcome(X, a, t=u, timeline_start=v, timeline_end=v) for v in when]

            def weighted():
                m = cs.WeightedSurvival(weight_model=IPW(lm.LogisticRegression(C=np.inf, tol=1e-10, max_iter=1000)), survival_model=ll.KaplanMeierFitter()).fit(X, a)
                return [m.estimate_population_outcome(X, a, u, e, timeline_start=1, timeline_end=when[1]).iloc[[v - 1]] for v in when]
            compare("adjusted_risk gformula", "causallib", n, own("gformula"), standard, lambda u, v: {"risk": (u, here(v))}, "both fit the Cox model; SurvX also gives the curve; causallib: stratify = False")
            compare("adjusted_risk ipw", "causallib", n, own("ipw"), weighted, lambda u, v: {"risk": (u, here(v))}, "SurvX also fits the Cox model and gives the balance and the curve")
        if dr and lm:
            def incidence():
                p = lm.LogisticRegression(C=np.inf, tol=1e-10, max_iter=1000).fit(X, a).predict_proba(X)
                out = []
                for k in (0, 1):
                    own = d["a"] == k
                    f = dr.CumIncidenceRight(d["t"][own], d["s"][own], freq_weights=1 / p[own, k])
                    out += [f.cinc[0][np.searchsorted(f.times, at, side="right") - 1]]
                return np.concatenate(out)
            compare("adjusted_risk ipw, competing risks", "statsmodels", n, ours("ipw", cc), incidence, lambda u, v: {"risk": (u, v)}, "weights of scikit-learn")
        if lm:                                                                             # weights of the other target populations
            from causallib.estimation import OverlapWeights
            learner = lambda: lm.LogisticRegression(C=np.inf, tol=1e-10, max_iter=1000)
            mine = lambda k: (lambda: survx.adjusted_risk(cx, d, "a", times=at, method="ipw", B=0, estimand=k).weights())
            compare("adjusted_risk weights, overlap", "causallib", n, mine("overlap"), lambda: OverlapWeights(learner()).fit(X, a).compute_weights(X, a).to_numpy(), lambda u, v: {"weight": (u, v)},
                    "SurvX also gives the risks, standard errors, balance and curve")
            sys.modules.setdefault("pkg_resources", types.SimpleNamespace(resource_filename=None))   # removed from setuptools; zepid imports it for its data sets, which are not used here
            zp = package("zepid.causal.ipw")
            for k, name in (("ATT", "exposed"), ("ATC", "unexposed")) if zp else ():
                def zepid():
                    m = zp.IPTW(frame.assign(y=0), treatment="a", outcome="y", standardize=name)
                    m.treatment_model("x1 + x2", stabilized=False, print_results=False)
                    return np.asarray(m.iptw)
                compare(f"adjusted_risk weights, {k}", "zepid", n, mine(k), zepid, lambda u, v: {"weight": (u, v)}, "SurvX also gives the risks, standard errors, balance and curve")
        if get_ic is not None and n <= 1000:
            grid = np.unique(d["t"][d["t"] <= at[-1]])
            grid = np.unique(np.r_[grid, at])
            G = np.asarray(survx.km("Event(t, z) ~ 1", {"t": d["t"], "z": (d["s"] == 0).astype(int)}).predict(times=grid)["surv"], float)
            p = lm.LogisticRegression(C=np.inf, tol=1e-12, max_iter=5000).fit(X, a).predict_proba(X)

            def onestep():
                est, se = [], []
                for k in (0, 1):
                    F = [np.asarray(cc.predict({**d, "a": np.full(n, k)}, times=grid, cause=c)) for c in (1, 2)]
                    S = 1 - F[0] - F[1]
                    lag = np.column_stack([np.ones(n), S[:, :-1]])
                    h = np.stack([np.diff(f, axis=1, prepend=0) / lag for f in F], axis=-1)
                    ic = get_ic((d["a"] == k).astype(float), h, S, 1 / (p[:, [k]] * np.r_[1.0, G[:-1]]), [1], at, d["t"], d["s"], grid)
                    for i, tau in enumerate(at):
                        v = ic.IC.to_numpy()[ic.Time.to_numpy() == tau]
                        est.append(F[0][:, np.searchsorted(grid, tau)].mean() + v.mean())
                        se.append(np.sqrt(np.mean((v - v.mean()) ** 2) / n))
                return np.array(est), np.array(se)

            def aiptw():
                r = survx.adjusted_risk(cc, d, "a", times=at, method="aiptw", censoring="~ 1", B=0).risk
                return r["risk"], r["se"]
            compare("adjusted_risk aiptw", "pytmle get_ic", n, aiptw, onestep, lambda u, v: {"risk": (u[0], v[0]), "se": (u[1], v[1])}, "the outcome model of SurvX on both sides; Kaplan-Meier censoring")
        if n <= 5000:
            compare("adjusted_risk aiptw", "SurvX, no oracle", n, ours("aiptw", cc), lambda: 0, lambda u, v: {"seconds only": (0, 0)}, "Cox model of the censoring")
        if n <= 1000:
            compare("adjusted_risk bootstrap, B = 200", "SurvX, no oracle", n, lambda: survx.adjusted_risk(cc, d, "a", times=at, method="both", B=200, rng=1), lambda: 0, lambda u, v: {"seconds only": (0, 0)}, "every model refitted")


def person_intervals(t, s, K):
    """Rows of the pooled logistic models for whole-number times 1 .. K without censoring before K: subject, interval, event of interest, competing event."""
    last = np.minimum(t, K).astype(int)
    i = np.repeat(np.arange(len(t)), last)
    k = np.concatenate([np.arange(m) for m in last])
    end = k == last[i] - 1
    return i, k, (end & (s[i] == 1)).astype(int), (end & (s[i] == 2)).astype(int)


def months(n, K=24, seed=3):
    g = np.random.default_rng(seed + n)
    x1, x2 = g.normal(size=n), g.binomial(1, 0.4, n).astype(float)
    a = (g.uniform(size=n) < 1 / (1 + np.exp(-0.5 * x1))).astype(int)
    p = lambda v: 1 / (1 + np.exp(-v))
    d, y = g.geometric(p(-3.2 + 0.5 * a + 0.4 * x1)), g.geometric(p(-3.0 - 0.6 * a + 0.3 * x1 + 0.2 * x2))
    t = np.minimum(np.minimum(d, y), K)
    return dict(t=t.astype(float), s=np.where(t < np.minimum(d, y), 0, np.where(d <= y, 2, 1)), a=a, x1=x1, x2=x2)


def separable_by_packages(d, K, fit):
    """The three estimators of Stensrud et al. (2020), eq. 10 to 12, in numpy, with the logistic models of a package: fit(X, y) returns the predicting function."""
    n, a = len(d["t"]), d["a"]
    i, k, y, e = person_intervals(d["t"], d["s"], K)
    X = lambda i, k, a: np.column_stack([k, k ** 2, k ** 3, a, d["x1"][i], d["x2"][i]]).astype(float) / [K, K ** 2, K ** 3, 1, 1, 1]
    own, gi, gk = e == 0, np.repeat(np.arange(n), K), np.tile(np.arange(K), n)
    py, pd_ = fit(X(i, k, a[i])[own], y[own]), fit(X(i, k, a[i]), e)
    hy, hd = ([p(X(gi, gk, np.full(n * K, v))).reshape(n, K) for v in (0, 1)] for p in (py, pd_))
    Z = np.column_stack([d["x1"], d["x2"]])
    p1 = fit(Z, a)(Z)
    v = 1 / np.where(a == 1, p1, 1 - p1)
    sy, sd = ([np.cumprod(1 - h, axis=1) for h in w] for w in (hy, hd))
    lag = [np.column_stack([np.ones(n), s[:, :-1]]) for s in sy]
    j = np.minimum(d["t"], K).astype(int) - 1
    out = np.empty((3, 4, K))
    for ay in (0, 1):
        for ad in (0, 1):
            q = 2 * ay + ad
            out[0, q] = np.cumsum(hy[ay] * sd[ad] * lag[ay], axis=1).mean(axis=0)
            for m, arm in ((1, ay), (2, ad)):
                who = np.flatnonzero((a == arm) & (d["s"] == 1))
                r = who, j[who]
                W = sd[ad][r] / sd[ay][r] if m == 1 else hy[ay][r] / hy[ad][r] * lag[ay][r] / lag[ad][r]
                out[m, q] = np.cumsum(np.bincount(j[who], v[who] * W, minlength=K)) / v[a == arm].sum()
    return out.reshape(-1)


def separable_effects():
    """separable_effects(): no Python package has these estimators. The oracle is the estimators written in numpy with the pooled logistic models of statsmodels and scikit-learn."""
    sm, lm = package("statsmodels.api"), package("sklearn.linear_model")

    def glm(X, y):
        f = sm.GLM(y, sm.add_constant(X, has_constant="add"), family=sm.families.Binomial()).fit(tol=1e-14, maxiter=100)
        return lambda Z: f.predict(sm.add_constant(Z, has_constant="add"))

    def learn(X, y):
        f = lm.LogisticRegression(C=np.inf, tol=1e-10, max_iter=5000, solver="newton-cholesky").fit(X, y)
        return lambda Z: f.predict_proba(Z)[:, 1]
    for n in (300, 1000, 5000, 20000):
        d = months(n)
        ours = lambda: survx.separable_effects("Event(t, s) ~ x1 + x2", d, "a", breaks=range(25), method="all", B=0).estimates["risk"]
        for name, there, f in (("statsmodels + numpy", sm, glm), ("scikit-learn + numpy", lm, learn)):
            if there:
                compare("separable_effects", name, n, ours, lambda: separable_by_packages(d, 24, f), lambda u, v: {"risk": (u, v)}, "three estimators, 24 intervals, treatment model")
        if n <= 5000:
            compare("separable_effects bootstrap, B = 200", "SurvX, no oracle", n, lambda: survx.separable_effects("Event(t, s) ~ x1 + x2", d, "a", breaks=range(25), method="all", B=200, rng=1),
                    lambda: 0, lambda u, v: {"seconds only": (0, 0)}, "every model refitted")


def term_value():
    """term_value(): every term removed in turn, as a loop over the Cox models of lifelines and statsmodels (likelihood-ratio statistic and difference of the AIC)."""
    ll, ph = package("lifelines"), package("statsmodels.duration.hazard_regression")
    X = ["x1", "x2", "grp", "site"]
    for n in (300, 1000, 5000, 20000):
        d = data(n)
        d["t"] = (np.argsort(np.argsort(d["t"], kind="stable")) + 1) * 15.0 / n                   # no ties
        frame, fit = pd.DataFrame({k: np.asarray(d[k], float) for k in ("t", "e", *X)}), survx.cox("Event(t, e) ~ x1 + x2 + grp + site", d)
        sets = [X, *([v for v in X if v != out] for out in X)]

        def result(full, *less):
            stat = np.array([2 * (full - v) for v in less])
            return np.r_[stat, 2 - stat]

        def lines():
            return result(*(ll.CoxPHFitter().fit(frame[["t", "e", *s]], "t", "e", fit_options=dict(precision=1e-10)).log_likelihood_ for s in sets))

        def stats():
            return result(*(ph.PHReg(d["t"], frame[s].to_numpy(), status=d["e"], ties="breslow").fit(gtol=1e-10).llf for s in sets))
        ours = lambda: (lambda f: np.r_[f["chisq"], f["aic_diff"]])(survx.term_value(fit, prediction=False).fit)
        for name, there, fun in (("lifelines", ll, lines), ("statsmodels", ph, stats)):
            if there and not (name == "statsmodels" and n > 5000):
                compare("term_value", name, n, ours, fun, lambda u, v: {"chisq, dAIC": (u, v)}, "5 models; SurvX also the changes of all coefficients")
        if n <= 5000:
            compare("term_value, 5 folds", "SurvX, no oracle", n, lambda: survx.term_value(fit, rng=1), lambda: 0, lambda u, v: {"seconds only": (0, 0)}, "25 models, all measures")
            compare("term_value, B = 200", "SurvX, no oracle", n, lambda: survx.term_value(fit, prediction=False, B=200, rng=1), lambda: 0, lambda u, v: {"seconds only": (0, 0)}, "1000 models")


def model_guide():
    """model_guide(): the table of the parametric families (AIC) against the loop over lifelines and surpyval that a user would write. No package gives a route, reasons or a table of models."""
    ll, sp = package("lifelines"), package("surpyval")
    for n in (300, 1000, 5000, 20000):
        d = data(n)
        frame = pd.DataFrame({k: np.asarray(d[k], float) for k in ("t", "e", "x1", "x2")})
        pick = lambda names: lambda: (lambda g: np.array([dict(zip(g["family"], g["aic"]))[k] for k in names]))(survx.model_guide("Event(t, e) ~ x1 + x2", d, goal="description").families)

        def lines():
            return np.array([getattr(ll, f"{k}AFTFitter")().fit(frame, "t", "e").AIC_ for k in ("Weibull", "LogNormal", "LogLogistic")])

        def sur():
            fits = (sp.PH(sp.Exponential), sp.AFT(sp.Weibull), sp.PH(sp.Gompertz), sp.AFT(sp.LogNormal), sp.AFT(sp.GeneralizedGamma))
            return np.array([2 * k + 2 * float(m.fit(d["t"], np.c_[d["x1"], d["x2"]], c=1 - d["e"]).neg_ll()) for m, k in zip(fits, (3, 4, 4, 4, 5))])
        for name, there, fun, own in (("lifelines", ll, lines, ("weibull", "lognormal", "loglogistic")), ("surpyval", sp, sur, ("exponential", "weibull", "gompertz", "lognormal", "gengamma"))):
            if there and not (name == "surpyval" and n > 5000):
                compare("model_guide, AIC of the families", name, n, pick(own), fun, lambda u, v: {"AIC": (u, v)}, f"{name}: {len(own)} models; SurvX: the whole guide with 9 models")
        if n <= 5000:
            compare("model_guide, competing events", "SurvX, no oracle", n, lambda: survx.model_guide("Event(t, s) ~ x1 + x2", d, goal="extrapolation", estimand="both", horizon=40), lambda: 0,
                    lambda u, v: {"seconds only": (0, 0)}, "whole guide: 9 families, all directcif models")


def time_effects():
    """time_effects(): no Python package chooses among forms. The refit of one form is a Cox model with a covariate that changes at every event time, which lifelines
    (CoxTimeVaryingFitter) and statsmodels (PHReg with entry) fit on split data; the splitting is part of the task on both sides."""
    ll, ph = package("lifelines"), package("statsmodels.duration.hazard_regression")
    for n in (300, 1000, 3000, 10000):
        d = data(n)
        d["t"] = (np.argsort(np.argsort(d["t"], kind="stable")) + 1) * 15.0 / n                   # no ties
        fit = survx.cox("Event(t, e) ~ x1 + x2", d)
        et, order = np.sort(d["t"][d["e"] == 1]), np.argsort(d["t"])
        cut = float(np.median(et))

        def split(form):
            """One row per subject and event time at which it is at risk; for a step only the two parts of the follow-up."""
            if form == "piecewise":
                late = d["t"] > cut
                i = np.r_[np.arange(n), np.flatnonzero(late)]
                start, stop = np.r_[np.zeros(n), np.full(late.sum(), cut)], np.r_[np.minimum(d["t"], cut), d["t"][late]]
                e, g = np.r_[np.where(late, 0, d["e"]), d["e"][late]], np.r_[np.zeros(n), np.ones(late.sum())]
            else:
                last = np.searchsorted(et, d["t"], side="right")
                i, k = np.repeat(np.arange(n), last), np.concatenate([np.arange(m) for m in last])
                start, stop = np.r_[0.0, et][k], et[k]
                e, g = ((d["t"][i] == stop) & (d["e"][i] == 1)).astype(int), np.log(stop)      # the time after the last event adds nothing
            return i, start, stop, e, np.column_stack([d["x1"][i], d["x2"][i], d["x1"][i] * g])
        for form in ("piecewise", "log"):
            ours = lambda: next(iter(survx.time_effects(fit, forms=("constant", form), fix={"x1": form}, breaks=cut if form == "piecewise" else None).units.values())).final

            def mine(a):
                c, e = val(a.coefficients), val(a.vcov)
                return np.r_[c[1], c[2]], np.sqrt(np.diag(e))[1:3]                     # x2 and the change of x1: free of the origin of the form
            if ll and n <= 1000:
                def lifelines():
                    i, start, stop, e, X = split(form)
                    f = ll.CoxTimeVaryingFitter().fit(pd.DataFrame(dict(id=i, start=start, stop=stop, e=e, a=X[:, 0], b=X[:, 1], c=X[:, 2])), event_col="e", id_col="id", start_col="start", stop_col="stop", fit_options=dict(precision=1e-10))
                    return f.params_.values[1:], f.standard_errors_.values[1:]
                compare(f"time_effects {form}", "lifelines", n, ours, lifelines, lambda a, b: {"coef": (mine(a)[0], b[0]), "se": (mine(a)[1], b[1])}, "refit of one form; SurvX also tests the effect, compares with a constant one and gives curves")
            if ph and n <= 1000:
                def statsmodels():
                    _, start, stop, e, X = split(form)
                    f = ph.PHReg(stop, X, status=e, entry=start + 1e-9, ties="breslow").fit(gtol=1e-10)
                    return f.params[1:], f.bse[1:]
                compare(f"time_effects {form}", "statsmodels", n, ours, statsmodels, lambda a, b: {"coef": (mine(a)[0], b[0]), "se": (mine(a)[1], b[1])}, "as above; entry + 1e-9, because it counts a row as at risk at its entry time")
        compare("time_effects, all forms", "SurvX, no oracle", n, lambda: survx.time_effects(fit, screen="all"), lambda: 0, lambda a, b: {"seconds only": (0, 0)}, "four forms for two covariates, screening, curves")


def odds_rate(d, free):
    """Joint likelihood of two causes, F = 1 - (1 + a e^{xb} H(t))^(-1/a) (a = 0: 1 - exp(-e^{xb} H)), H(t) = e^m (e^{rt} - 1) / r, maximised by scipy."""
    from scipy.optimize import minimize
    X, t, s, k = np.column_stack([d["x1"], d["x2"]]), d["t"], d["s"], 5 if free else 4

    def loss(th):
        F, ll = [], 0.0
        for j in (0, 1):
            r, m, b1, b2, *a = th[k * j: k * (j + 1)]
            eta, a = m + X @ [b1, b2], a[0] if a else 0.0
            u = np.exp(eta) * np.expm1(r * t) / r
            if a * u.min() <= -1 or a * u.max() <= -1:
                return 1e10
            S = np.exp(-u) if abs(a) < 1e-9 else (1 + a * u) ** (-1 / a)
            F.append(1 - S)
            ll += np.where(s == j + 1, eta + r * t + np.log(S) - np.log1p(a * u), 0).sum()
        left = 1 - F[0] - F[1]
        return 1e10 if (left[s == 0] <= 0).any() else -ll - np.log(left[s == 0]).sum()
    start = np.tile([-0.1, -2.5, 0.0, 0.0] + [0.1] * free, 2)
    out = minimize(loss, start, method="Nelder-Mead", options=dict(maxiter=20000, maxfev=20000, xatol=1e-5, fatol=1e-6, adaptive=True))
    return -minimize(loss, out.x, method="BFGS", options=dict(gtol=1e-6)).fun


def link():
    """link_test(): no Python package has the model or the test. The likelihood-ratio statistic from the likelihood maximised by scipy."""
    r = np.random.default_rng(11)
    for n in (400, 1000):
        x1, x2, u, end = r.normal(size=n), r.binomial(1, 0.4, n).astype(float), r.uniform(size=n), r.uniform(1, 9, n)
        e1, e2 = np.exp(0.5 * x1 - 0.4 * x2), np.exp(-0.2 * x1 + 0.3 * x2)
        F1, F2 = 1 - 1 / (1 + 0.5 * e1), 1 - 1 / (1 + 0.3 * e2)
        keep = F1 + F2 < 0.97
        x1, x2, u, end, e1, e2, F1, F2 = (v[keep] for v in (x1, x2, u, end, e1, e2, F1, F2))
        one, two, t = u < F1, (u >= F1) & (u < F1 + F2), np.full(len(u), np.inf)
        t[one], t[two] = -np.log1p(-u[one] / (1 - u[one]) / (0.5 * e1[one])) / 0.5, -np.log1p(-(u - F1)[two] / (1 - (u - F1)[two]) / (0.3 * e2[two])) / 0.4
        d = dict(t=np.minimum(t, end), s=np.where(t <= end, np.where(one, 1, 2), 0), x1=x1, x2=x2)
        compare("link_test", "own formula, scipy", len(u), lambda: survx.link_test(survx.directcif("Event(t, s) ~ x1 + x2", d, link="GOR")), lambda: 2 * (odds_rate(d, True) - odds_rate(d, False)),
                lambda a, b: {"LR, both causes": (a.table["lr"][-1:], [b])}, "fits included on both sides")


def paths_by_hand(z, t, e, fit, kind, B, at):
    """Processes of Lin, Wei and Ying (1993) for the Gompertz hazard exp(m + z b + r t), one event type, and B multiplier realisations in numpy: supremum of the
    efficient score of b over the times `at`, or of the cumulative residuals over the values `at` of z; and the p-value."""
    r, m, b = fit.coef().values
    n, one = len(z), np.ones(len(z))

    def parts(s):
        """Derivatives of the cumulative hazard at s in (r, m, b): value, gradient (n x 3) and summed Hessian."""
        A = np.expm1(r * s) / r
        A1 = (s * np.exp(r * s) - A) / r
        A2 = (s * s * np.exp(r * s) - 2 * A1) / r
        h = np.exp(m + z * b)
        W = np.column_stack([one, z])
        H = np.empty((3, 3))
        H[0, 0], H[0, 1:], H[1:, 1:] = (h * A2).sum(), (h * A1) @ W, (W * (h * A)[:, None]).T @ W
        H[1:, 0] = H[0, 1:]
        return h * A, np.column_stack([h * A1, h * A, z * h * A]), H
    score = lambda s: (e * (t <= s))[:, None] * np.column_stack([t, one, z]) - parts(np.minimum(t, s))[1]
    L, G, H = parts(t)
    U, inv = score(np.inf), np.linalg.inv(H)
    if kind == "time":
        M = np.r_[-H[2, :2] @ np.linalg.inv(H[:2, :2]), 1.0] * np.sqrt(inv[2, 2])
        obs, iid = [], []
        for s in at:
            u = score(s)
            obs.append(u.sum(axis=0) @ M)
            iid.append((u - U @ inv @ parts(np.minimum(t, s))[2]) @ M)
        obs, iid = np.array(obs), np.array(iid)
    else:
        below = (z <= at[:, None]).astype(float)
        obs, iid = below @ (e - L), below * (e - L) - below @ G @ inv @ U.T
    sup, draws = np.abs(obs).max(), np.random.default_rng(5)
    return sup, (1 + sum((np.abs(iid @ draws.normal(size=(n, 500))).max(axis=0) >= sup).sum() for _ in range(B // 500))) / (B + 1)


def residual_tests():
    """cum_resid_test(): no Python package has cumulative residuals (lifelines and statsmodels have the residuals, not the processes or their p-values)."""
    for n in (300, 1000, 5000):
        d = data(n)
        z, t, e = d["x1"], d["t"], d["e"].astype(float)
        fit = survx.directcif("Event(t, e) ~ x1", d, estimation="weighted", tol=1e-12)
        for kind in ("time", "covariate"):
            first = survx.cum_resid_test(fit, kind, B=100, rng=1)
            at = first.grid if kind == "time" else first.observed[0].grid_z
            compare(f"cum_resid_test {kind}", "own formula, numpy", n, lambda: survx.cum_resid_test(fit, kind, B=5000, rng=1), lambda: paths_by_hand(z, t, e, fit, kind, 5000, at),
                    lambda a, b: {"supremum": (a.table["stat"], [b[0]]), "p": (a.table["p"], [b[1]])}, "5000 realisations, other draws: p differs by simulation error, up to 0.02")


def assessment():
    """assess(): several sources and times in one call, against the one-call evaluations of other packages and their single functions."""
    sk, cr, ev = package("sksurv.metrics"), package("comprisk.evaluation"), package("SurvivalEVAL")
    q = np.array([2.0, 4.0, 6.0, 8.0])
    for n, ties in SIZES:
        d = data(n, ties=ties)
        lp = 0.5 * d["x1"] - 0.3 * d["x2"]
        risks = {k: 1 - np.exp(-np.outer(np.exp(v), 0.12 * q)) for k, v in (("A", lp), ("B", 0.4 * d["x1"]))}
        given = {k: survx.risk_input(v, q) for k, v in risks.items()}
        ours = lambda st, *m, se="estimated": (lambda: survx.assess(given, time=d["t"], status=d[st], measures=list(m), se=se))
        parts = lambda a, *k: np.concatenate([np.asarray(a.table[c]) for c in k])
        if cr:
            theirs = lambda *m: (lambda: cr.score_cr(risks, d["t"], d["s"], q, metrics=m))
            compare("assess: brier, auc, ibs, causes", "comprisk", n, ours("s", "brier", "auc", "ibs"), theirs("brier", "auc"),
                    lambda a, b: {"brier": (a.table["brier"], b.brier.set_index("model").loc[list(risks)]["Brier"]), "auc": (a.table["auc"], b.auc.set_index("model").loc[list(risks)]["AUC"])},
                    "two sources, four times; SurvX also gives standard errors, intervals and tests of the differences")
            if n <= 5000:
                compare("assess: with intervals, causes", "comprisk", n, ours("s", "brier", "auc", "ibs"), lambda: cr.score_cr(risks, d["t"], d["s"], q, n_bootstrap=100, random_state=1),
                        lambda a, b: {"brier": (a.table["brier"], b.brier.set_index("model").loc[list(risks)]["Brier"])}, "comprisk: 100 bootstrap replicates; SurvX: influence functions")
        if sk and n <= 5000:
            y = np.array(list(zip(d["e"] == 1, d["t"] - (1e-6 * d["e"] if ties else 0))), dtype=[("e", bool), ("t", float)])
            compare("assess: brier, auc, ibs", "scikit-survival", n, ours("e", "brier", "auc", "ibs"),
                    lambda: [(sk.brier_score(y, y, 1 - r, q)[1], sk.cumulative_dynamic_auc(y, y, r, q)[0], sk.integrated_brier_score(y, y, 1 - r, q)) for r in risks.values()],
                    lambda a, b: {"brier": (a.table["brier"], np.concatenate([v[0] for v in b])), "auc": (a.table["auc"], np.concatenate([v[1] for v in b])), "ibs": (a.integrated["ibs"], [v[2] for v in b])},
                    "events moved 1e-6 earlier for scikit-survival (G(T-))" if ties else "")


def stacked(d, marks, w):
    """The landmark data sets by hand: rows, landmark, time cut at the window, cause."""
    k = [np.flatnonzero(d["t"] > s) for s in marks]
    at, i = np.repeat(marks, [len(v) for v in k]), np.concatenate(k)
    late = d["t"][i] > at + w
    return i, at, np.where(late, at + w, d["t"][i]), np.where(late, 0, d["s"][i])


def landmarks():
    """landmark(): no Python package has it; the same estimates from the stacked data with the estimators of other packages."""
    ll, sk = package("lifelines"), package("sksurv.nonparametric")
    marks, w = np.array([0.0, 1.0, 2.0, 3.0]), 4.0
    for n, ties in SIZES:
        d = data(n, ties=ties)
        frame = pd.DataFrame({"t": d["t"], "status": d["s"], "x1": d["x1"], "x2": d["x2"]})
        if sk:
            def curves():
                i, at_, t, s = stacked(d, marks, w)
                return [sk.cumulative_incidence_competing_risks(s[at_ == m], t[at_ == m] - m) for m in marks]
            compare("landmark, aj", "scikit-survival", n, lambda: survx.landmark("Event(t, status) ~ 1", frame, landmarks=marks, horizon=w), curves,
                    lambda a, b: {"cif": ([a.fits[f"{m:g}"].predict(times=[2.0])["cif.1"][0] for m in marks], [at(x, y[1], 2.0, 0.0) for x, y in b])}, "Aalen-Johansen of the stacked data by hand; SurvX with intervals")
        if ll and n <= 5000:
            def cox():
                i, m, t, s = stacked(d, marks, w)
                f = pd.DataFrame({"m": m, "t": t, "x1": d["x1"][i], "x2": d["x2"][i], "sm": m, "x1s": d["x1"][i] * m, "x2s": d["x2"][i] * m, "id": i})
                out = []
                for c in (1, 2):
                    out.append(ll.CoxPHFitter().fit(f.assign(e=(s == c).astype(int)), "t", "e", entry_col="m", cluster_col="id", fit_options={"precision": 1e-9}))
                return out
            compare("landmark, csc", "lifelines", n, lambda: survx.landmark("Event(t, status) ~ x1 + x2", frame, landmarks=marks, horizon=w, model="csc", landmark_effect="~ s"), cox,
                    lambda a, b: {"coef": (np.sort(np.concatenate([np.asarray(v) for v in a.coef().values()])), np.sort(np.concatenate([v.params_.to_numpy() for v in b]))),
                                  "se": (np.sort(np.concatenate([np.sqrt(np.diag(v)) for v in a.vcov().values()])), np.sort(np.concatenate([v.standard_errors_.to_numpy() for v in b])))},
                    "stacked by hand; Efron ties, cluster variance")


def comparison():
    """compare_models(): two models, whole data and five folds, two or three measures, against the same steps written with the models and scores of other packages
    (no package does them in one call). Both sides use the folds of SurvX."""
    from survx._crossfit import folds_of
    sk, cr, ll = package("sksurv.metrics"), package("comprisk"), package("lifelines")
    q = np.array([2.0, 4.0, 6.0])
    M, F, F1 = survx.sx_model, "Event(t, s) ~ x1 + x2", "Event(t, e) ~ x1 + x2"
    for n, ties in SIZES[:2]:
        d = data(n, ties=ties)
        d["e"] = d["e"].astype(int)
        X = np.column_stack([d["x1"], d["x2"]])
        frame = {k: d[k] for k in ("t", "s", "e", "x1", "x2")}

        def risks(fit, fold):
            """Predictions of the models fitted to all subjects, and those for the subjects left out."""
            out = np.empty((n, len(q)))
            for k in range(1, 6):
                out[fold == k] = fit(fold != k)(fold == k)
            every = np.ones(n, bool)
            return fit(every)(every), out
        table = lambda a, k: np.concatenate([a.table[k], a.table[k + "_cv"]])
        if cr:
            def theirs():
                fold = folds_of(d["s"].astype(np.int32), None, 5, 1)
                fg = lambda r: (lambda m: lambda u: m.predict_cumulative_incidence(X[u], q))(cr.FineGrayRegression(gtol=1e-10, max_iter=50).fit(X[r], d["t"][r], d["s"][r]))
                less = lambda r: (lambda m: lambda u: m.predict_cumulative_incidence(X[u][:, :1], q))(cr.FineGrayRegression(gtol=1e-10, max_iter=50).fit(X[r][:, :1], d["t"][r], d["s"][r]))
                a, b = risks(fg, fold), risks(less, fold)
                return [cr.score_cr({"fg": a[i], "x1": b[i]}, d["t"], d["s"], q) for i in (0, 1)]
            compare("compare_models, causes", "comprisk", n, lambda: survx.compare_models(F, frame, {"fg": M("fg"), "x1": lambda formula, data: survx.fg("Event(t, s) ~ x1", data)}, times=q, folds=5, rng=1, measures=["brier", "auc"]), theirs,
                    lambda a, b: {"brier": (table(a, "brier"), np.concatenate([v.brier.set_index("model").loc[["fg", "x1"]]["Brier"] for v in b])),
                                  "auc": (table(a, "auc"), np.concatenate([v.auc.set_index("model").loc[["fg", "x1"]]["AUC"] for v in b]))},
                    "same folds; SurvX also gives standard errors, intervals and tests of the differences")
        if sk and ll:
            D = pd.DataFrame({k: d[k] for k in ("t", "e", "x1", "x2")})
            y = np.array(list(zip(d["e"] == 1, d["t"] - (1e-6 * d["e"] if ties else 0))), dtype=[("e", bool), ("t", float)])

            def one():
                fold = folds_of(d["e"].astype(np.int32), None, 5, 1)
                fit = lambda new, more: lambda r: (lambda m: lambda u: 1 - m.predict_survival_function(D[u], times=q).to_numpy().T)(new().fit(D[r], "t", "e", **more))
                return [(sk.brier_score(y, y, 1 - p, q)[1], sk.integrated_brier_score(y, y, 1 - p, q)) for new, more in ((ll.CoxPHFitter, {}), (ll.WeibullAFTFitter, dict(fit_options=dict(ftol=1e-13)))) for p in risks(fit(new, more), fold)]
            whole = lambda b, i: np.concatenate([np.atleast_1d(b[k][i]) for k in (0, 2, 1, 3)])
            compare("compare_models, one event", "lifelines, scikit-survival", n, lambda: survx.compare_models(F1, frame, [M("cox"), M("parsurv")], times=q, folds=5, rng=1, measures=["brier", "ibs"]), one,
                    lambda a, b: {"brier": (table(a, "brier"), whole(b, 0)), "ibs": (np.concatenate([a.integrated["ibs"], a.integrated["ibs_cv"]]), whole(b, 1))},
                    "same folds; lifelines: Efron coefficients with a Breslow baseline" + ("; events moved 1e-6 earlier for scikit-survival (G(T-))" if ties else ""))


def placements(y, x):
    """Areas and covariance of DeLong, DeLong and Clarke-Pearson (1988) from the placement values, by the mid-ranks of scipy (Sun and Xu 2014)."""
    from scipy.stats import rankdata
    one, zero = x[y == 1], x[y == 0]
    m, n = len(one), len(zero)
    every = rankdata(np.vstack([one, zero]), axis=0)
    v10, v01 = (every[:m] - rankdata(one, axis=0)) / n, 1 - (every[m:] - rankdata(zero, axis=0)) / m
    return v10.mean(axis=0), np.cov(v10, rowvar=False) / m + np.cov(v01, rowvar=False) / n


def roc():
    """roc_curve(), roc_multiclass(), roc_reg(), roc_power(): the parts that Python packages have. No installed package has the curves of the nearest-neighbour and incident
    definitions, the test of Venkatraman, smoothed curves, ROC regression or the sample size of an area; these are compared with R packages (validation/roc)."""
    from scipy.stats import norm
    sl, sk, cr, sm = package("sklearn.metrics"), package("sksurv.metrics"), package("comprisk.evaluation"), package("statsmodels.api")
    q = np.array([2.0, 4.0, 6.0])
    for n, ties in SIZES:
        d = data(n, ties=ties)
        y, a, b = d["x2"].astype(int), d["x1"] + 0.6 * d["x2"], np.round(0.4 * d["x1"] + d["x2"] + 0.2 * d["site"], 1)
        once = dict(cutoff=None)
        if sl:
            def points():
                fpr, tpr, cut = sl.roc_curve(y, b, drop_intermediate=False)
                return tpr[1:], 1 - fpr[1:], cut[1:], sl.roc_auc_score(y, b)

            def curve(u, v):
                k = np.isfinite(np.asarray(u.curves["threshold"], float))
                return {"sensitivity": (np.asarray(u.curves["sensitivity"])[k], v[0]), "specificity": (np.asarray(u.curves["specificity"])[k], v[1]), "threshold": (np.asarray(u.curves["threshold"])[k], v[2]), "auc": (u.auc["auc"], [v[3]])}
            compare("roc_curve, binary", "scikit-learn", n, lambda: survx.roc_curve(b, outcome=y, **once), points, curve, "SurvX also gives the variance and the interval")
            compare("roc_multiclass", "scikit-learn", n, lambda: survx.roc_multiclass(P(d), d["grp"], B=0), lambda: sl.roc_auc_score(d["grp"], P(d), multi_class="ovo", average="macro"), lambda u, v: {"auc": (u.auc["auc"], [v])}, "Hand and Till (2001)")
        compare("roc_curve, DeLong", "own formula, scipy", n, lambda: survx.roc_curve({"a": a, "b": b}, outcome=y, **once), lambda: placements(y, np.column_stack([a, b])),
                lambda u, v: {"auc": (u.auc["auc"], v[0]), "se": (u.auc["se"], np.sqrt(np.diag(v[1]))), "p": (u.compare["p"], [2 * norm.sf(abs(v[0][0] - v[0][1]) / np.sqrt(v[1][0, 0] + v[1][1, 1] - 2 * v[1][0, 1]))])}, "SurvX also gives the curves")
        if cr:
            compare("roc_curve, causes", "comprisk", n, lambda: survx.roc_curve({"a": a, "b": b}, d["t"], d["s"], times=q, **once), lambda: cr.score_cr({k: np.column_stack([v] * 3) for k, v in (("a", P1(a)), ("b", P1(b)))}, d["t"], d["s"], q, metrics=("auc",)),
                    lambda u, v: {"auc": (u.auc["auc"], v.auc.set_index("model").loc[["a", "b"]]["AUC"])}, "SurvX also gives curves, standard errors, intervals and tests")
        if sk:
            z = np.array(list(zip(d["e"] == 1, d["t"] - 1e-7 * d["e"])), dtype=[("e", bool), ("t", float)])
            compare("roc_curve, one event", "scikit-survival", n, lambda: survx.roc_curve({"a": a, "b": b}, d["t"], d["e"], times=q, **once), lambda: [sk.cumulative_dynamic_auc(z, z, v, q, tied_tol=0)[0] for v in (a, b)],
                    lambda u, v: {"auc": (u.auc["auc"], np.concatenate(v))}, "SurvX also gives curves, standard errors, intervals and tests; events moved 1e-7 earlier for scikit-survival (G(T-))")
        if sm:
            def induced():
                """The normal location-scale model with the coefficients of statsmodels: AUC(z) = Phi((mu1 - mu0) / sqrt(s1^2 + s0^2)) (Pepe 1998)."""
                X = np.column_stack([np.ones(n), d["site"]])
                f = [sm.OLS(a[y == k], X[y == k]).fit() for k in (0, 1)]
                at0 = np.array([[1.0, 0.0], [1.0, 3.0]])
                return norm.cdf(at0 @ (f[1].params - f[0].params) / np.sqrt(f[0].mse_resid + f[1].mse_resid))
            compare("roc_reg, induced", "statsmodels", n, lambda: survx.roc_reg("a ~ site", {"a": a, "site": d["site"], "y": y}, outcome="y", B=0, errors="normal", approach="induced", at={"site": [0, 3]}), induced, lambda u, v: {"auc": (u.auc["auc"], v)}, "own formula on two OLS fits")


FOREST = " ~ x1 + entry + x3 + x4"


def forest_data(n, ties=False):
    """data() with two more covariates, a number y and two classes k; the columns as an array; 200 new rows."""
    d, g = data(n, ties=ties), np.random.default_rng(3)
    d["x3"], d["x4"] = g.normal(size=n), g.normal(size=n)
    d["y"] = d["x1"] + np.sin(2 * d["x3"]) + 0.3 * g.normal(size=n)
    d["k"] = np.where(d["y"] > 0, "b", "a")
    new = dict(x1=g.normal(size=200), entry=np.abs(g.normal(size=200)), x3=g.normal(size=200), x4=g.normal(size=200))
    return d, np.column_stack([d[k] for k in new]), new, np.column_stack(list(new.values()))


def surv_y(d):
    return np.array(list(zip(d["e"] == 1, d["t"])), dtype=[("e", bool), ("t", float)])


def forest():
    """One tree on all rows with every covariate and every cut point is the same in every package with the same split rule; so are the quantities computed from it."""
    tree, sk, cr, qf, ins, fc = package("sklearn.tree"), package("sksurv.ensemble"), package("comprisk"), package("quantile_forest"), package("sklearn.inspection"), package("forestci.forestci")
    for n, ties in ((500, True), (2000, False)):
        d, X, new, Z = forest_data(n, ties)
        q = np.quantile(d["t"], [0.2, 0.5, 0.7])
        one = dict(ntree=1, mtry=4, nsplit=0, sample="none", nodesize=10, rng=1)
        grow = lambda f, **k: survx.rforest(f + FOREST, d, **{**one, **k})
        fixed = "one tree, all rows, all covariates and cut points"
        reg = lambda: grow("y").predict(new)
        compare("rforest, regression", "scikit-learn", n, reg, lambda: tree.DecisionTreeRegressor(min_samples_leaf=10).fit(X, d["y"]).predict(Z), lambda a, b: {"mean": (a, b)}, fixed)
        def classes():
            return tree.DecisionTreeClassifier(min_samples_leaf=10, random_state=order).fit(X, d["k"]).predict_proba(Z)[:, 1]
        p, order = val(grow("k").predict(new))[:, 1], 0                             # scikit-learn breaks equal splits by a random order of the covariates: the first order that gives the tree of SurvX
        while order < 500 and abs(classes() - p).max() > 1e-12:
            order += 1
        compare("rforest, classes", "scikit-learn", n, lambda: val(grow("k").predict(new))[:, 1], classes, lambda a, b: {"probability": (a, b)}, fixed + "; equal splits: the first random order of the covariates that gives the same tree")
        leaves = tree.DecisionTreeRegressor(min_samples_leaf=10).fit(X, d["y"])
        def by_leaf(method):
            """Quantiles of the training values in the leaf of every new row, by a definition of numpy."""
            a, b = leaves.apply(X), leaves.apply(Z)
            return np.array([np.quantile(d["y"][a == k], [0.1, 0.5, 0.9], method=method) for k in b])
        quantiles = lambda: val(grow("y").predict(new, type="quantile", probs=[0.1, 0.5, 0.9]))
        compare("rforest, quantiles", "own formula", n, quantiles, lambda: by_leaf("inverted_cdf"), lambda a, b: {"quantile": (a, b)}, "Meinshausen (2006): the smallest value with distribution function at least p, in the leaves of scikit-learn")
        if qf:
            qforest = lambda: qf.RandomForestQuantileRegressor(1, bootstrap=False, max_features=None, min_samples_leaf=10, max_samples_leaf=None).fit(X, d["y"]).predict(Z, quantiles=[0.1, 0.5, 0.9])
            compare("rforest, quantiles", "quantile-forest", n, quantiles, qforest, lambda a, b: {"quantile": (a, b)}, f"{fixed}; quantile-forest takes the mean of two values where the distribution function equals p")
            compare("formula of quantile-forest", "quantile-forest", n, lambda: by_leaf("averaged_inverted_cdf"), qforest, lambda a, b: {"quantile": (a, b)}, "numpy, not SurvX: the mean of the two values where the distribution function equals p (type 2 of Hyndman & Fan 1996) reproduces quantile-forest")
        if sk:
            def ours():
                f = grow("Event(t, e)", ntime=None)
                return [val(f.predict(new, type=k, times=q)) for k in ("chf", "survival")]
            def theirs():
                m = sk.RandomSurvivalForest(1, bootstrap=False, max_features=None, min_samples_leaf=10, min_samples_split=20).fit(X, surv_y(d))
                return [np.array([h(q) for h in g(Z)]) for g in (m.predict_cumulative_hazard_function, m.predict_survival_function)]
            compare("rforest, survival", "scikit-survival", n, ours, theirs, lambda a, b: {"chf": (a[0], b[0]), "surv": (a[1], b[1])}, fixed)
        if cr:
            def comp(rule, **k):
                return cr.CompetingRiskForest(1, max_depth=None, min_samples_split=20, min_samples_leaf=10, max_features=None, sampsize=1.0, random_state=1, mode="reference", n_jobs=1, splitrule=rule, **k).fit(X, d["t"], d["s"])
            for rule, other, k in (("gray", "logrankCR", {}), ("logrankcr", "logrank", dict(cause_weights=np.ones(2)))):
                compare(f"rforest, {rule}", "comprisk", n, lambda: [val(grow("Event(t, s)", ntime=None, splitrule=rule).predict(new, type="cif", times=q, cause=c)) for c in (1, 2)], lambda: comp(other, **k).predict_cif(Z, times=q),
                        lambda a, b: {"cif": (np.stack(a, axis=1), b)}, f"{fixed}; the rule that comprisk names {other}")
            f, m = grow("Event(t, s)", ntime=None), comp("logrankCR")
            names = [f"feature_{j}" for j in range(4)]
            compare("min_depth", "comprisk", n, lambda: survx.min_depth(f), lambda: m.minimal_depth(aggregation="tree"),
                    lambda a, b: {"depth": ([a["depth"][list(a["variable"]).index(v)] for v in new], b.set_index("feature").loc[names, "mean_min_depth"]), "threshold": ([a.attrs["threshold"]], b["threshold"][:1])}, "the same tree")
        t = tree.DecisionTreeRegressor(min_samples_leaf=10).fit(X, d["y"])
        r = grow("y")
        compare("forest_tree", "scikit-learn", n, lambda: survx.forest_tree(r, 1), lambda: t.tree_, lambda a, b: {"cut": (np.sort(a["cut"][~a["leaf"]]), np.sort(b.threshold[b.feature >= 0])), "n": (np.sort(a["n"]), np.sort(b.n_node_samples)),
                "estimate": (np.sort(a["estimate"][a["leaf"]]), np.sort(b.value.ravel()[b.feature < 0]))}, "scikit-learn: the table is ready after the fit")
        part = lambda: survx.partial_dependence(r, variable="x3").to_frame()
        grid = np.unique(part()["x3"])
        compare("partial_dependence", "scikit-learn", n, part, lambda: ins.partial_dependence(t, X, [2], custom_values={2: grid}, method="brute")["average"][0], lambda a, b: {"mean": (a["value"], b)}, "the same tree")
        compare("proximity", "own formula", n, lambda: survx.proximity(r), lambda: (t.apply(X)[:, None] == t.apply(X)[None]).astype(float), lambda a, b: {"share": (val(a), b)}, "the leaves of scikit-learn")
        if fc:
            many = survx.rforest("y" + FOREST, d, ntree=200, sample="bootstrap", rng=1)
            at_new, at_old, bag = val(many.predict(new, type="leaf")).astype(int), np.asarray(many.leaf).reshape(n, -1), np.asarray(many.inbag, float).reshape(200, n).T
            each = np.array([[np.average(d["y"][at_old[:, b] == at_new[i, b]], weights=bag[at_old[:, b] == at_new[i, b], b]) for b in range(200)] for i in range(len(Z))])
            def jackknife():
                c = each - each.mean(axis=1, keepdims=True)
                return np.sqrt(np.maximum(fc._bias_correction(fc._core_computation(X.shape, Z, bag, c, 200), bag, c, 200), 0))
            compare("rforest, se", "forestci", n, lambda: val(many.predict(new, se_fit=True)["se"]).ravel(), jackknife, lambda a, b: {"se": (np.nan_to_num(a), b)}, "the same trees; infinitesimal jackknife with the correction for the number of trees")


def truth_data(kind, n, seed):
    """The laws of validation/forest/accuracy.R: ten uniform covariates, a linear, a quadratic and an interaction term."""
    g = np.random.default_rng(seed)
    lp = lambda x: 1.2 * x[:, 0] - x[:, 1] ** 2 + 1.5 * x[:, 2] * (x[:, 3] > 0)
    X, Z, times = g.uniform(-1, 1, (n, 10)), np.random.default_rng(77).uniform(-1, 1, (1000, 10)), np.array([0.25, 0.75, 1.5])
    if kind == "regression":
        return X, dict(y=lp(X) + 0.5 * g.normal(size=n)), Z, lp(Z)[:, None], times
    if kind == "classification":
        return X, dict(y=(g.uniform(size=n) < P1(2 * lp(X))).astype(int)), Z, P1(2 * lp(Z))[:, None], times
    if kind == "quantile":
        s = lambda x: 0.2 + 0.8 * (x[:, 0] > 0)
        return X, dict(y=X[:, 1] + s(X) * g.normal(size=n)), Z, Z[:, [1]] + np.outer(s(Z), norm_quantile([0.1, 0.5, 0.9])), times
    h1, h2 = (lambda x: np.exp(lp(x) - 0.3 * (kind == "competing"))), (lambda x: np.exp(1.2 * x[:, 4]) * (kind == "competing"))
    a, b = g.exponential(1 / h1(X)), g.exponential(1 / np.maximum(h2(X), 1e-300))
    c = g.uniform(0, 4, n)
    t = np.minimum(np.minimum(a, b), c)
    u, v = h1(Z), h2(Z)
    risk = (u / (u + v))[:, None] * -np.expm1(-np.outer(u + v, times))
    return X, dict(time=np.round(t, 6) + 1e-6, status=np.where(c <= t, 0, np.where(a <= b, 1, 2))), Z, risk, times


def norm_quantile(p):
    from scipy.stats import norm
    return norm.ppf(p)


def forest_methods(kind, ntree, leaf):
    """name: function(X, outcome, Z, times) giving the predictions at Z; the settings are the same in all."""
    names = [f"v{j}" for j in range(10)]
    frame = lambda X: {k: X[:, j] for j, k in enumerate(names)}
    right, en, sk, cr, ta, rs, qf = " ~ " + " + ".join(names), package("sklearn.ensemble"), package("sksurv.ensemble"), package("comprisk"), package("tausurv"), package("random_survival_forest.models"), package("quantile_forest")
    def own(left, type=None, **k):
        def fit(X, y, Z, times):
            d = {**frame(X), **y}
            if kind == "classification":
                d["y"] = np.where(d["y"] == 1, "b", "a")
            f = survx.rforest(left + right, d, **{**dict(ntree=ntree, mtry=4, nodesize=leaf, sample="bootstrap", rng=1), **k})
            v = val(f.predict(frame(Z), **({} if type is None else {"type": type}), **({"times": times} if type == "risk" else {"times": times, "cause": 1} if type == "cif" else {})))
            return v[:, [1]] if kind == "classification" else v.reshape(len(Z), -1)
        return fit
    steps = lambda h, times: 1 - np.array([f(times) for f in h])
    s = lambda y: np.array(list(zip(y["status"] == 1, y["time"])), dtype=[("e", bool), ("t", float)])
    forest = dict(n_estimators=ntree, max_features=4, min_samples_leaf=leaf, random_state=1, n_jobs=1)
    out = {}
    if kind == "regression":
        out = {"SurvX": own("y"), "SurvX, all cuts": own("y", nsplit=0), "SurvX, extratrees": own("y", splitmethod="extratrees", nsplit=1, sample="none")}
        if en:
            out |= {"scikit-learn": lambda X, y, Z, t: en.RandomForestRegressor(**forest).fit(X, y["y"]).predict(Z)[:, None], "scikit-learn, extratrees": lambda X, y, Z, t: en.ExtraTreesRegressor(**forest).fit(X, y["y"]).predict(Z)[:, None]}
    if kind == "classification":
        out = {"SurvX": own("y"), "SurvX, all cuts": own("y", nsplit=0)}
        if en:
            out |= {"scikit-learn": lambda X, y, Z, t: en.RandomForestClassifier(**forest).fit(X, y["y"]).predict_proba(Z)[:, [1]]}
    if kind == "quantile":
        out = {"SurvX": own("y", "quantile"), "SurvX, all cuts": own("y", "quantile", nsplit=0), "SurvX, quantile splits": own("y", "quantile", splitrule="quantile")}
        if qf:
            out |= {"quantile-forest": lambda X, y, Z, t: qf.RandomForestQuantileRegressor(max_samples_leaf=None, **forest).fit(X, y["y"]).predict(Z, quantiles=[0.1, 0.5, 0.9])}
    if kind == "survival":
        out = {"SurvX": own("Event(time, status)", "risk"), "SurvX, all cuts": own("Event(time, status)", "risk", nsplit=0)}
        if sk:
            out |= {"scikit-survival": lambda X, y, Z, t: steps(sk.RandomSurvivalForest(min_samples_split=2 * leaf, **forest).fit(X, s(y)).predict_survival_function(Z), t)}
        if ta:
            out |= {"tausurv": lambda X, y, Z, t: tausurv_risk(ta.RandomSurvivalForest(n_estimators=ntree, min_samples_leaf=leaf, max_features=4, seed=1), X, y, Z, t)}
    if kind == "competing":
        out = {"SurvX": own("Event(time, status)", "cif"), "SurvX, all cuts": own("Event(time, status)", "cif", nsplit=0)}
        if cr:
            k = dict(max_depth=None, min_samples_split=2 * leaf, min_samples_leaf=leaf, max_features=4, samptype="swr", random_state=1, n_jobs=1)
            out |= {"comprisk": lambda X, y, Z, t: cr.CompetingRiskForest(ntree, **k).fit(X, y["time"], y["status"]).predict_cif(Z, times=t)[:, 0]}
    return out


def forest_causal(n=1000, reps=2):
    """Causal forests: the law of validation/forest/causal.R; error and 95% coverage of the individual effects, the average effect. The settings are the same in both."""
    dml, en = package("econml.dml"), package("sklearn.ensemble")
    names = [f"x{j}" for j in range(1, 7)]
    Z = np.random.default_rng(78).uniform(size=(1000, 6))
    def own(X, w, y, r):
        f = survx.causal_forest("y ~ " + " + ".join(names), {**dict(zip(names, X.T)), "w": w.astype(int), "y": y}, "w", rng=r + 1)
        p, a = f.predict(dict(zip(names, Z.T)), se_fit=True), survx.average_effect(f)
        return np.ravel(p["fit"]), np.ravel(p["se"]), a["estimate"][0], a["se"][0]
    def econml(X, w, y, r):
        k = dict(n_estimators=500, min_samples_leaf=5, max_features=1 / 3, random_state=r, n_jobs=1)
        m = dml.CausalForestDML(model_y=en.RandomForestRegressor(**k), model_t=en.RandomForestClassifier(**k), discrete_treatment=True, n_estimators=2000, min_samples_leaf=5, max_samples=0.5, random_state=r, n_jobs=1).fit(y, w, X=X)
        low, high = m.effect_interval(Z, alpha=0.05)
        return m.effect(Z), (high - low) / 2 / norm_quantile(0.975), np.ravel(m.ate_)[0], np.ravel(m.ate_stderr_)[0]
    out = {}
    for r in range(reps):
        g = np.random.default_rng(500 + r)
        X = g.uniform(size=(n, 6))
        w = (g.uniform(size=n) < 0.25 + 0.5 * X[:, 2]).astype(float)
        y = 2 * X[:, 2] + X[:, 3] + w * 2 * X[:, 0] + g.normal(size=n)
        for name, fun in {"SurvX": own, **({"econml": econml} if dml and en else {})}.items():
            best, (p, se, ate, ate_se) = fastest(lambda: fun(X, w, y, r), budget=0)
            e = p - 2 * Z[:, 0]
            out.setdefault(name, []).append([np.mean(e ** 2), np.mean(abs(e) <= norm_quantile(0.975) * se), np.mean(se), ate - 1, ate_se, 1e3 * best])
    row = dict(what="forest, causal", n=n, ntree=2000, leaf=5, reps=reps, methods={k: dict(mse=float(np.mean(np.array(v)[:, 0])), se=float(np.std(np.array(v)[:, 0], ddof=1) / np.sqrt(reps)), ms=float(np.median(np.array(v)[:, 5])),
               coverage=float(np.mean(np.array(v)[:, 1])), mean_se=float(np.mean(np.array(v)[:, 2])), ate_error=float(np.mean(np.array(v)[:, 3])), ate_se=float(np.mean(np.array(v)[:, 4])), each=np.array(v)[:, 0].tolist()) for k, v in out.items()})
    ROWS.append(row)
    show(row)
    for k, v in row["methods"].items():
        print(f"    {k}: coverage {v['coverage']:.3f}, mean standard error {v['mean_se']:.3f}, average effect: error {v['ate_error']:.3f}, standard error {v['ate_se']:.3f}")


def tausurv_risk(m, X, y, Z, times):
    m.fit(X, y["time"], y["status"] == 1)
    return np.column_stack([m.predict_risk_at(Z, float(v)) for v in times])


def forest_truth(kinds=("regression", "classification", "quantile", "survival", "competing"), sizes=((500, 100, 10), (2000, 100, 5), (10000, 10, 2))):
    """Whole forests: mean squared error against the truth (mean of the samples) and time of fit and prediction, one thread."""
    for kind in kinds:
        for n, ntree, reps in sizes:
            leaf = (5 if kind in ("regression", "quantile", "classification") else 15) * (1 if n < 10000 else 4)
            methods, mse, ms = forest_methods(kind, ntree, leaf), {}, {}
            for r in range(reps):
                X, y, Z, truth, times = truth_data(kind, n, 100 * r + n)
                for name, fun in methods.items():
                    try:
                        best, p = fastest(lambda: fun(X, y, Z, times), budget=0)
                        mse.setdefault(name, []).append(float(np.mean((np.asarray(p, float) - truth) ** 2)))
                        ms.setdefault(name, []).append(1e3 * best)
                    except Exception as e:
                        mse[name] = f"{type(e).__name__}: {str(e)[:200]}"
                        methods = {k: v for k, v in methods.items() if k != name}
            row = dict(what=f"forest, {kind}", n=n, ntree=ntree, leaf=leaf, reps=reps, methods={k: v if isinstance(v, str) else dict(mse=float(np.mean(v)), se=float(np.std(v, ddof=1) / np.sqrt(len(v))), ms=float(np.median(ms[k])), each=v) for k, v in mse.items()})
            ROWS.append(row)
            show(row)


def study_design():
    """Sizes and powers against lifelines, the recursive integration of group-sequential designs against gsdesign, spending boundaries against spotify-confidence."""
    from lifelines.statistics import power_under_cph, sample_size_necessary_under_cph
    d = dict(hr=0.7, prob_event=[0.35, 0.25], method="freedman")
    size = lambda **k: survx.sample_size_surv(power=0.8, **d).to_frame()
    compare("power: size", "lifelines", 1, size, lambda: sample_size_necessary_under_cph(0.8, 1.0, 0.25, 0.35, 0.7),
            lambda a, b: {"n": ([a["n_experimental_rounded"].iloc[0], a["n_control_rounded"].iloc[0]], b)}, "Freedman, equal groups; lifelines rounds up")
    compare("power: power", "lifelines", 1, lambda: survx.power_surv(n=842, **d).to_frame(), lambda: power_under_cph(421, 421, 0.25, 0.35, 0.7), lambda a, b: {"power": (a["power"].iloc[0], b)}, "Freedman, equal groups")
    integration = package("gsdesign.integration")
    if integration is None:
        return
    try:
        metadata.distribution("spotify-confidence")
    except metadata.PackageNotFoundError as e:
        print(f"  spotify-confidence: not available ({e})")
        return
    source = util.spec_from_file_location("spotify_solver", metadata.distribution("spotify-confidence").locate_file("spotify_confidence/analysis/frequentist/sequential_bound_solver.py"))
    solver = util.module_from_spec(source)                                                      # the file alone: the package needs its plotting libraries at import
    source.loader.exec_module(solver)
    from scipy.stats import norm

    def crossing(info, upper, theta, r):
        """The probabilities of the upper boundary by the grid functions of gsdesign."""
        out, grid = [], None
        for j, (i, b) in enumerate(zip(info, upper)):
            if grid is None:
                out.append(norm.sf(b - theta * np.sqrt(i)))
            else:
                z, _, h = grid
                rest = i - info[j - 1]
                out.append(float(np.sum(h * norm.sf((b * np.sqrt(i) - z * np.sqrt(info[j - 1]) - theta * rest) / np.sqrt(rest)))))
            if j < len(info) - 1:
                grid = integration.h1(r, theta, i, -np.inf, b) if grid is None else integration.hupdate(r, theta, i, -np.inf, b, theta, info[j - 1], grid)
        return np.array(out)
    for k in (3, 10, 30):
        g = survx.gs_design(hr=0.7, sides=1, alpha=0.025, k=k, spending="kim_demets", spending_par=2)
        info, upper = g.info, g.bounds["upper"]
        for theta in (0.0, -np.log(0.7)):
            compare(f"gs: crossing, theta {theta:.2f}", "gsdesign", k, lambda: survx._gs.probs(info, np.full(k, -np.inf), upper, theta, None, 18)[0], lambda: crossing(info, upper, theta, 18), lambda a, b: {"probability": (a, b)},
                    "the same grid, r = 18")
        fine = np.cumsum(crossing(info, upper, 0.0, 200))
        t = np.arange(1, k + 1) / k
        ROWS.append(dict(what="gs: error spent", quantity="SurvX", oracle="exact spending", n=k, values=k, left_out=0, abs=float(np.abs(fine - 0.025 * t ** 2).max()), rel=None, survx_ms=1.0, oracle_ms=1.0, note="evaluated with r = 200"))
        show(ROWS[-1])
        z = solver.bounds(t, 0.025, 2.0, 8.0, 1).df["zb"].to_numpy()
        ROWS.append(dict(ROWS[-1], quantity="spotify", abs=float(np.abs(np.cumsum(crossing(info, z, 0.0, 200)) - 0.025 * t ** 2).max())))
        show(ROWS[-1])
        compare("gs: boundaries", "spotify-confidence", k, lambda: survx.gs_design(hr=0.7, sides=1, alpha=0.025, k=k, spending="kim_demets", spending_par=2),
                lambda: solver.bounds(t, 0.025, 2.0, 8.0, 1), lambda a, b: {"z": (a.bounds["upper"], b.df["zb"])}, "error 0.025 t^2; SurvX also finds the information, power and expected sizes")


def simulator():
    """sim_surv() against gen_surv and lifelines: random numbers differ, so each sample is compared with the exact distribution (Kolmogorov distance times sqrt(n), 1.63 is the 1% point)."""
    from scipy.stats import norm
    cphm, aft, cmm = (package(f"gen_surv.{k}") for k in ("cphm", "aft", "cmm"))
    ll = package("lifelines.generate_datasets")
    exact = lambda u: np.sqrt(len(u)) * np.abs(np.sort(u) - (np.arange(len(u)) + 0.5) / len(u)).max()       # u: the exact distribution function at the times

    def row(what, oracle, n, ours, theirs, note):
        a, x = fastest(ours)
        b, y = fastest(theirs)
        ROWS.append(dict(what=f"simulator: {what}", quantity="distance to the exact distribution", oracle=oracle, n=n, values=n, left_out=0, abs=float(exact(x)), rel=float(exact(y)), survx_ms=a * 1e3, oracle_ms=b * 1e3,
                         note=note + "; abs: SurvX, rel: the oracle"))
        show(ROWS[-1])
    for n in (2000, 100000):
        z = dict(z=survx.sim_uniform(0, 2))
        never = dict(censoring=survx.cens_exponential(1e-9), truth=False, rng=1)
        if cphm:
            def ours():
                d = survx.sim_surv(n=n, covariates=z, causes=dict(baseline="exponential", rate=1, formula="~ z", coef=0.5), **never).data
                return -np.expm1(-d["time"] * np.exp(0.5 * d["z"]))

            def theirs():
                d = cphm.gen_cphm(n, "exponential", 1e9, 0.5, 2)
                return -np.expm1(-d["time"].to_numpy() * np.exp(0.5 * d["covariate"].to_numpy()))
            row("exponential Cox", "gen_surv", n, ours, theirs, "one uniform covariate, practically no censoring")
        if aft:
            def ours():
                d = survx.sim_surv(n=n, covariates=dict(a=survx.sim_normal(), b=survx.sim_normal()), causes=dict(baseline="lognormal", location=0, shape=0.8, formula="~ a + b", coef=[0.5, -0.3]), **never).data
                return norm.cdf((np.log(d["time"]) - 0.5 * d["a"] + 0.3 * d["b"]) / 0.8)

            def theirs():
                d = aft.gen_aft_log_normal(n, [0.5, -0.3], 0.8, "exponential", 1e9)
                x = d[[c for c in d.columns if c.startswith("X")]].to_numpy()
                return norm.cdf((np.log(d["time"].to_numpy()) - x @ np.array([0.5, -0.3])) / 0.8)
            row("log-normal AFT", "gen_surv", n, ours, theirs, "two normal covariates")
        if cmm:
            def ours():
                d = survx.sim_surv(n=n, covariates=z, causes=dict(a=dict(baseline="weibull", rate=0.3, shape=1.4, formula="~ z", coef=0.5), b=dict(baseline="weibull", rate=0.2, shape=0.8, formula="~ z", coef=-0.4)), **never).data
                return -np.expm1(-0.3 * np.exp(0.5 * d["z"]) * d["time"] ** 1.4 - 0.2 * np.exp(-0.4 * d["z"]) * d["time"] ** 0.8)

            def theirs():
                d = cmm.gen_cmm(n, "exponential", 1e9, [0.5, -0.4, 0], 2, [0.3, 1.4, 0.2, 0.8, 1, 1])
                x, u = d["covariate"].to_numpy(), d["stop"].to_numpy()
                return -np.expm1(-0.3 * np.exp(0.5 * x) * u ** 1.4 - 0.2 * np.exp(-0.4 * x) * u ** 0.8)
            row("two Weibull causes", "gen_surv", n, ours, theirs, "first transition of its Markov model")
        if ll:
            cuts, rates = [1.0, 3.0], [0.2, 0.6, 0.1]
            H = lambda u: 0.2 * np.minimum(u, 1) + 0.6 * np.clip(u - 1, 0, 2) + 0.1 * np.maximum(u - 3, 0)
            row("piecewise exponential", "lifelines", n, lambda: -np.expm1(-H(survx.sim_surv(n=n, causes=dict(baseline="pwexp", cuts=cuts, rates=rates), **never).data["time"])),
                lambda: -np.expm1(-H(np.asarray(ll.piecewise_exponential_survival_data(n, cuts, rates)))), "no covariates")


def P(d):
    """Class probabilities of a three-class outcome from the covariates of data()."""
    u = np.exp(np.outer(d["x1"], [0.2, -0.1, 0.4]) + 0.8 * (d["grp"][:, None] == np.arange(3)) * d["entry"][:, None])
    return u / u.sum(axis=1, keepdims=True)


def binary_outcome():
    """assess(outcome=...): probabilities of a binary outcome, against the packages for classifiers. statsmodels has the logistic calibration models, not the evaluation."""
    sl, sm, dl, dc, ci = package("sklearn.metrics"), package("statsmodels.api"), package("MLstatkit"), package("dcurves"), package("confidenceinterval")
    th = np.arange(0, 51) / 100
    for n, ties in SIZES:
        g = np.random.default_rng(n)
        x, z = g.normal(size=n), g.normal(size=n)
        y = (g.uniform(size=n) < P1(-0.7 + x + 0.4 * z)).astype(int)
        r = {"A": P1(-0.4 + 1.3 * x), "B": P1(-0.7 + 0.6 * z)}
        if ties:
            r = {k: np.round(v, 2).clip(0.01, 0.99) for k, v in r.items()}
        ours = lambda *m: (lambda: survx.assess(r, outcome=y, measures=list(m)))
        if sl:
            compare("assess, binary", "scikit-learn", n, ours("brier", "auc"), lambda: ([sl.brier_score_loss(y, v) for v in r.values()], [sl.roc_auc_score(y, v) for v in r.values()]),
                    lambda a, b: {"brier": (a.table["brier"], b[0]), "auc": (a.table["auc"], b[1])}, "SurvX also gives standard errors, intervals, the null model and the tests of the difference")
        if ci:
            compare("assess, binary: interval", "confidenceinterval", n, ours("auc"), lambda: [ci.roc_auc_score(y, v) for v in r.values()],
                    lambda a, b: {"auc": (a.table["auc"], [v[0] for v in b]), "lower": (a.table["auc_lower"], [v[1][0] for v in b]), "upper": (a.table["auc_upper"], [v[1][1] for v in b])})
        if dl:
            compare("assess, binary: DeLong", "MLstatkit", n, ours("auc"), lambda: dl.Delong_test(y, r["A"], r["B"], return_ci=False, return_auc=False),
                    lambda a, b: {"p": (np.asarray(a.to_frame(what="differences")["p"]), b[1])}, "the test alone")
        if sm:
            def logistic():
                out = []
                for v in r.values():
                    lp = np.log(v / (1 - v))
                    k = np.quantile(lp, [0.1, 0.5, 0.9])
                    cube = lambda u: np.maximum(u, 0) ** 3
                    c = (cube(lp - k[0]) - cube(lp - k[1]) * (k[2] - k[0]) / (k[2] - k[1]) + cube(lp - k[2]) * (k[1] - k[0]) / (k[2] - k[1])) / (k[2] - k[0]) ** 2
                    f = [sm.Logit(y, sm.add_constant(X)).fit(disp=0, tol=1e-14) for X in (lp, np.column_stack([lp, c]))]
                    h = sm.GLM(y, np.ones(n), family=sm.families.Binomial(), offset=lp).fit(tol=1e-14)
                    out.append((f[0].params[1], f[0].bse[1], h.params[0], h.bse[0], np.mean(abs(f[1].predict() - v))))
                return np.array(out).T
            compare("assess, binary: calibration", "statsmodels", n, ours("calibration", "slope"), logistic,
                    lambda a, b: {"slope": (a.slope["slope"], b[0]), "slope_se": (a.slope["se"], b[1]), "large": (a.slope["in_the_large"], b[2]), "large_se": (a.slope["in_the_large_se"], b[3]), "ici": (a.table["ici"], b[4])},
                    "own logistic models with statsmodels")
        if dc:
            d = pd.DataFrame({**r, "y": y})
            compare("assess, binary: decision", "dcurves", n, ours("decision"), lambda: dc.dca(d, "y", ["A", "B"], thresholds=th),
                    lambda a, b: {"net_benefit": (np.concatenate([a.decision.table["net_benefit"][a.decision.table["model"] == k][1:] for k in ("A", "B")]),
                                                  np.concatenate([b.loc[b["model"] == k, "net_benefit"].to_numpy()[1:] for k in ("A", "B")]))}, "thresholds 0.01 to 0.5")


def P1(v):
    return 1 / (1 + np.exp(-v))


SECTIONS = dict(km=km, aj=aj, hazard=hazard, hazard_plot=hazard_plot, dist_plot=dist_plot, tests=tests, rmst=rmst, turnbull=turnbull, cox=cox, csc=csc, fg=fg, cif_data=cif_data, cif_plot=cif_plot, binreg=binreg, pseudo=pseudo, fg_path=fg_path, coherent=coherent, ph_test=ph_tests, time_effects=time_effects, adjusted_risk=adjusted_risk, separable_effects=separable_effects, term_value=term_value, model_guide=model_guide, link_test=link, cum_resid=residual_tests, directcif=directcif, cure=cure, parametric=parametric, scores=scores, ranking=ranking,
                calibration=calibration, tt=tt, parametric_x=parametric_x, areas=areas, assessment=assessment, binary_outcome=binary_outcome, landmarks=landmarks, comparison=comparison, roc=roc, study_design=study_design, simulator=simulator, forest=forest, forest_causal=forest_causal, **{f"forest_{k}": (lambda k=k: forest_truth((k,))) for k in ("regression", "classification", "quantile", "survival", "competing")})


def versions():
    out = dict(python=platform.python_version(), system=platform.platform(), processor=platform.processor(), survx=survx.__version__)
    for p in ("numpy", "scipy", "pandas", "lifelines", "scikit-survival", "statsmodels", "comprisk", "pycmprsk", "SurvivalEVAL", "survml", "surpyval", "insurance-cure", "pycrr", "insurance-competing-risks", "numba", "scikit-learn", "quantile-forest", "tausurv", "forestci", "econml", "random-survival-forest", "gsdesign", "spotify-confidence", "gen_surv", "pytmle", "zepid", "causallib", "MLstatkit", "dcurves", "confidenceinterval"):
        try:
            out[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            out[p] = None
    return out


if __name__ == "__main__":
    names = sys.argv[1:]
    if names == ["--list"]:
        print(*SECTIONS)
        sys.exit()
    if names == ["--report"]:
        for s in SECTIONS:
            f = OUT / f"{s}.json"
            print(f"## {s}" + ("" if f.exists() else ": not run"))
            for row in json.loads(f.read_text(encoding="utf-8"))["rows"] if f.exists() else ():
                show(row)
        sys.exit()
    (OUT).mkdir(exist_ok=True)
    for s in names or SECTIONS:
        ROWS.clear()
        SECTIONS[s]()
        (OUT / f"{s}.json").write_text(json.dumps(dict(versions=versions(), rows=ROWS), indent=1), encoding="utf-8")
