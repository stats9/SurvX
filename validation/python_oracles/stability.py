"""Stability of the Python package on hard data, against published Python packages.

    python validation/python_oracles/stability.py [section ...]      all sections, or those named
    python validation/python_oracles/stability.py --list             names of the sections
    python validation/python_oracles/stability.py --report           all stored results

Every case is run by SurvX and by every package that has the method. Stored for each side: the values, the time, and what it said (error, warning). A case that
only changes units (time or covariate scale, shift of a covariate) also has a known answer: the fit in the usual units, transformed back ("known")."""
import contextlib
import io
import json
import os
import pathlib
import sys
import time
import warnings

import numpy as np
import pandas as pd

import survx
from compare import at, binomial_by_packages, cured_data, data, lifelines_cure, months, package, projection, separable_by_packages, val, versions

HERE = pathlib.Path(__file__).parent
OUT = pathlib.Path(os.environ.get("SURVX_VALIDATION_OUT", HERE)) / "results_stability"       # the results of a run of validate_python.py are kept apart
ROWS = []


def run(fun):
    a = time.perf_counter()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            v = np.ravel(np.asarray(fun(), float))
            said = "; ".join(dict.fromkeys(str(x.message).strip().split("\n")[0][:110] for x in w if not issubclass(x.category, (DeprecationWarning, FutureWarning))))
        except Exception as e:
            v, said = None, f"STOPS {type(e).__name__}: {str(e).strip()[:170]}"
    return v, 1e3 * (time.perf_counter() - a), said


def case(method, name, ours, others, known=None):
    """ours, others[package]: functions without arguments that return the same vector; known: the exact vector.
    A package without standard errors returns the coefficients alone, which are the first part of the vector."""
    v, ms, said = run(ours)
    row = dict(method=method, case=name, survx=None if v is None else v.tolist(), ms=ms, said=said, others={})
    if known is not None and v is not None:
        row["known"] = distance(v, known)
    for p, fun in others.items():
        if fun is None:
            continue
        u, t, s = run(fun)
        row["others"][p] = dict(values=None if u is None else u.tolist(), ms=t, said=s, diff=None if u is None or v is None else distance(v[:len(u)], u), known=None if u is None or known is None else distance(u, known[:len(u)]))
    ROWS.append(row)
    show(row)


def distance(u, v):
    u, v = np.asarray(u, float), np.asarray(v, float)
    if u.shape != v.shape:
        return float("inf")
    if (np.isfinite(u) != np.isfinite(v)).any():
        return float("inf")
    k = np.isfinite(v)
    return float((np.abs(u[k] - v[k]) / np.maximum(np.abs(v[k]), 1e-12)).max()) if k.any() else 0.0


def show(r):
    f = lambda v: "-" if v is None else f"{v:.0e}"
    head = "stops" if r["survx"] is None else "values" if np.isfinite(r["survx"]).all() else "NOT FINITE"
    print(f"{r['method']:20s} {r['case']:30s} SurvX {head}{' known ' + f(r['known']) if 'known' in r else ''} {r['ms']:.0f} ms | {r['said'][:150]}")
    for p, o in r["others"].items():
        print(f"      {p:16s} {'stops' if o['values'] is None else 'diff ' + f(o['diff'])}{' known ' + f(o['known']) if o['known'] is not None else ''} {o['ms']:.0f} ms | {o['said'][:120]}")


def hard():
    """name: (data, factors): the coefficients of x1, x2 in the usual units are the fitted ones times the factors."""
    out = {}
    base = data(400, seed=11)
    new = lambda **k: {**{a: b.copy() for a, b in base.items()}, **k}
    out["usual"] = (new(), None)
    for f in (1e-9, 1e-4, 1e6, 1e12):
        out[f"time x {f:g}"] = (new(t=base["t"] * f, entry=base["entry"] * f), (1.0, 1.0))
    for f in (1e-8, 1e-4, 1e4, 1e8):
        out[f"x1 x {f:g}"] = (new(x1=base["x1"] * f), (f, 1.0))
    for f in (1e3, 1e6, 1e8):
        out[f"x1 + {f:g}"] = (new(x1=base["x1"] + f), (1.0, 1.0))
    out["time in 4 values"] = (new(t=np.ceil(np.minimum(base["t"], 8) / 2)), None)
    g = np.random.default_rng(3)
    keep = np.zeros(400, bool)
    keep[g.choice(np.flatnonzero(base["s"] == 1), 4, replace=False)] = keep[g.choice(np.flatnonzero(base["s"] == 2), 3, replace=False)] = True
    out["7 events in 400"] = (new(s=np.where(keep, base["s"], 0), e=keep.astype(int)), None)
    one = np.zeros(400, int)
    one[np.flatnonzero(base["s"] == 1)[5]] = 1
    out["1 event"] = (new(s=one, e=one), None)
    out["no event"] = (new(s=0 * one, e=0 * one), None)
    out["all events"] = (new(s=np.maximum(base["s"], 1), e=np.ones(400, int)), None)
    for eps in (1e-3, 1e-6, 1e-9):
        out[f"x2 = x1 + {eps:g} noise"] = (new(x2=base["x1"] + eps * g.normal(size=400)), None)
    out["x2 = 2 x1"] = (new(x2=2 * base["x1"]), None)
    low = np.where(base["e"] == 1, 1.0, 0.0)
    out["x2 = 1 for events only"] = (new(x2=low), None)
    r = np.argsort(np.argsort(-base["t"])).astype(float)
    out["x1 orders all times"] = (new(x1=r / 400), None)
    out["effect 5 of x1"] = (new(t=g.exponential(np.exp(-5 * base["x1"])), s=1 + (base["x2"] > 0).astype(int), e=np.ones(400, int)), None)
    x = base["x1"].copy()
    x[7] = 500.0
    out["one x1 = 500"] = (new(x1=x), None)
    big = data(5000, seed=12)
    rare = big["s"] * (np.random.default_rng(5).uniform(size=5000) < 0.01)
    out["99.5 % censored, n = 5000"] = ({**big, "s": rare, "e": (rare > 0).astype(int)}, None)
    return out


def usual(factors, reference):
    """Known answer (coefficients, standard errors) in the units of the case."""
    if factors is None or reference is None:
        return None
    f = np.r_[factors, factors]
    return reference / f


def two(b, v):
    return np.r_[np.asarray(b, float)[:2], np.sqrt(np.diag(np.asarray(v, float)))[:2]]


def regression(method, fit, others):
    ref = None
    for name, (d, factors) in hard().items():
        if name == "usual":
            ref = np.ravel(fit(d))
        slow = ("pycrr", "insurance-competing-risks") if d["t"].size > 1000 else ()
        case(method, name, lambda: fit(d), {p: (lambda f=f: f(d)) for p, f in others.items() if p not in slow}, usual(factors, ref))


def cox():
    ll, sm = package("lifelines"), package("statsmodels.duration.hazard_regression")

    def ours(d):
        f = survx.cox("Event(t, e) ~ x1 + x2", d)
        return two(f.coef(), f.vcov())

    def lines(d):
        f = ll.CoxPHFitter().fit(pd.DataFrame({k: d[k] for k in ("t", "e", "x1", "x2")}), "t", "e")
        return np.r_[f.params_, f.standard_errors_]

    def stats(d):
        f = sm.PHReg(d["t"], np.c_[d["x1"], d["x2"]], d["e"], ties="efron").fit()
        return np.r_[f.params, f.bse]
    regression("cox", ours, {"lifelines": lines, "statsmodels": stats})


def small(d, fun):
    """For the packages whose time grows with the square of the number of subjects: not run above 1000 subjects."""
    return None if d["t"].size > 1000 else fun


def fg():
    cr, pc, pr, ic = package("comprisk"), package("pycmprsk"), package("pycrr"), package("insurance_competing_risks")

    def insurance(d):
        f = ic.FineGrayFitter().fit(pd.DataFrame(dict(T=d["t"], E=d["s"], x1=d["x1"], x2=d["x2"])))
        return f.params_

    def ours(d):
        f = survx.fg("Event(t, s) ~ x1 + x2", d)
        return two(f.coef(), f.vcov())
    regression("fg", ours, {"comprisk": lambda d: comprisk_fg(cr, d), "pycmprsk": lambda d: (lambda f: two(f.coef, f.var))(pc.crr(d["t"], d["s"], np.c_[d["x1"], d["x2"]])),
                           "pycrr": lambda d: pr.FineGrayModel().fit(np.c_[d["x1"], d["x2"]], d["t"], d["s"]).coef_,
                           "insurance-competing-risks": insurance})


def cif_data():
    """Curves of both causes at the lower and upper quartile of x1 (x2 at its median) and at four times. The curves do not depend on the scale and origin of a covariate or on
    the unit of time, so those of the usual data are the exact values of the rescaled ones."""
    cr, pc, pr = package("comprisk"), package("pycmprsk"), package("pycrr")
    exact = {}
    for name, (d, factors) in hard().items():
        q, X = np.quantile(d["t"], [0.1, 0.4, 0.7, 1.0]), np.c_[d["x1"], d["x2"]]
        new = dict(x1=np.quantile(d["x1"], [0.25, 0.75]), x2=np.repeat(np.median(d["x2"]), 2))
        Z, causes = np.c_[new["x1"], new["x2"]], range(1, max(1, d["s"].max()) + 1)
        other = lambda k: np.where(d["s"] == k, 1, np.where(d["s"] == 0, 0, 2))

        def ours(fit):
            return lambda: survx.cif_data(fit("Event(t, s) ~ x1 + x2", d), new, times=q, conf_int=False)["cif"]

        def steps():
            out = []
            for k in causes:
                v = pc.predict_crr(pc.crr(d["t"], d["s"], X, failcode=k), Z)
                out += [np.r_[0.0, v[:, j]][np.searchsorted(v[:, 0], q, side="right")] for j in (1, 2)]
            return np.concatenate(out)
        for what, fit, others in (("cif_data, fg", survx.fg, {"comprisk": lambda: np.concatenate([np.ravel(cr.FineGrayRegression().fit(X, d["t"], other(k)).predict_cumulative_incidence(Z, q)) for k in causes]),
                                                              "pycmprsk": small(d, steps),
                                                              "pycrr": small(d, lambda: np.concatenate([np.ravel(pr.FineGrayModel().fit(X, d["t"], d["s"], event_of_interest=k).predict_cif(Z, q)) for k in causes]))}), ("cif_data, csc", survx.csc, {})):
            if name == "usual":
                exact[what] = np.asarray(ours(fit)(), float)
            case(what, name, ours(fit), others, exact[what] if factors is not None or name == "usual" else None)


def comprisk_fg(cr, d):
    f = cr.FineGrayRegression(robust_se=True).fit(np.c_[d["x1"], d["x2"]], d["t"], d["s"])
    return np.r_[f.coef_, f.se_]


def csc():
    cr = package("comprisk")

    def ours(d):
        f = survx.csc("Event(t, s) ~ x1 + x2", d, ties="breslow")
        return two(f.coef()["cause1"], f.vcov()["cause1"])

    def theirs(d):
        f = cr.CauseSpecificCox(cause=1).fit(np.c_[d["x1"], d["x2"]], d["t"], d["s"])
        return np.r_[f.coef_, f.se_]
    regression("csc, cause 1", ours, {"comprisk": theirs})


def parametric():
    ll, sp = package("lifelines"), package("surpyval")
    aft = dict(weibull="WeibullAFTFitter", lognormal="LogNormalAFTFitter", loglogistic="LogLogisticAFTFitter")
    spl = dict(weibull=lambda: sp.AFT(sp.Weibull), lognormal=lambda: sp.AFT(sp.LogNormal), exponential=lambda: sp.PH(sp.Exponential), gompertz=lambda: sp.PH(sp.Gompertz), gengamma=lambda: sp.AFT(sp.GeneralizedGamma), rp=lambda: sp.RoystonParmarPH, loglogistic=lambda: sp.AFT(sp.LogLogistic))
    for name in ("exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma", "rp", "pwexp"):
        scale = "PH" if name in ("exponential", "gompertz", "rp", "pwexp") else "AFT"

        def ours(d):
            f = survx.parsurv("Event(t, e) ~ x1 + x2", d, baseline=name, scale=scale)
            return two(np.asarray(f.coef())[1:3], np.asarray(f.vcov())[1:3, 1:3])

        def lines(d):
            f = getattr(ll, aft[name])().fit(pd.DataFrame({k: d[k] for k in ("t", "e", "x1", "x2")}), "t", "e")
            loc = f.params_.index.get_level_values(0)[0]
            return np.r_[f.params_[loc][["x1", "x2"]], f.standard_errors_[loc][["x1", "x2"]]]

        def sur(d):
            q = spl[name]().fit(d["t"], np.c_[d["x1"], d["x2"]], c=1 - d["e"]).summary().loc["coefficients"]
            return np.r_[(1.0 if scale == "PH" else -1.0) * q["coef"], q["se(coef)"]]
        others = {}
        if name in aft:
            others["lifelines"] = lines
        if name in spl and sp:
            others["surpyval"] = sur
        regression(f"parsurv {name}", ours, others)


def directcif():
    """One event type, where packages have the same model; then two causes for the three estimators, where the known answers are those of the usual units."""
    ll, sp = package("lifelines"), package("surpyval")

    def of(f, names=("1:x1", "1:x2")):
        i = [f.coef().names.index(k) for k in names]
        return two(np.asarray(f.coef())[i], np.asarray(f.vcov())[np.ix_(i, i)])

    def lines(d):
        f = ll.WeibullAFTFitter().fit(pd.DataFrame({k: d[k] for k in ("t", "e", "x1", "x2")}), "t", "e")
        k, b, V = np.exp(f.params_[("rho_", "Intercept")]), f.params_["lambda_"][["x1", "x2"]].to_numpy(), f.variance_matrix_
        a = [("lambda_", "x1"), ("lambda_", "x2"), ("rho_", "Intercept")]
        J = -k * np.c_[np.eye(2), b]
        return two(-k * b, J @ V.loc[a, a].to_numpy() @ J.T)

    def sur(d):
        q = sp.PH(sp.Gompertz).fit(d["t"], np.c_[d["x1"], d["x2"]], c=1 - d["e"]).summary().loc["coefficients"]
        return np.r_[q["coef"], q["se(coef)"]]
    regression("directcif weibull", lambda d: of(survx.directcif("Event(t, e) ~ x1 + x2", d, baseline="weibull")), {"lifelines": lines} if ll else {})
    regression("directcif gompertz", lambda d: of(survx.directcif("Event(t, e) ~ x1 + x2", d)), {"surpyval": sur} if sp else {})
    for e in ("joint", "weighted", "constrained"):
        regression(f"directcif {e}", lambda d: of(survx.directcif("Event(t, s) ~ x1 + x2", d, estimation=e, cond="weibull")), {})


def binreg():
    """Coefficients and robust standard errors of the regression of the incidence at one time. statsmodels: the event indicator without censoring before the time;
    lifelines + scipy: the estimating equation with the Nelson-Aalen weights (coefficients)."""
    import statsmodels.api as sm
    base = data(400, seed=12)
    new = lambda **k: {**base, **k}
    noise = np.random.default_rng(3).normal(size=400)
    y = (base["s"] == 1) & (base["t"] <= 1)
    few = np.where(y & (np.cumsum(y) > 3), 2, base["s"])
    wild = base["x1"].copy()
    wild[7] = 500.0
    cases = {"usual": (base, 1, (1, 1, 1)), "ties": (new(t=np.ceil(base["t"])), 1, None)}
    cases |= {f"time x {f:g}": (new(t=base["t"] * f), f, (1, 1, 1)) for f in (1e-9, 1e-4, 1e4, 1e12)}
    cases |= {f"x1 x {f:g}": (new(x1=base["x1"] * f), 1, (1, f, 1)) for f in (1e-8, 1e-4, 1e4, 1e8)}
    cases |= {f"x1 + {f:g}": (new(x1=base["x1"] + f), 1, (None, 1, 1)) for f in (1e3, 1e6, 1e8)}
    cases |= {"3 events in 400": (new(s=few), 1, None), "no event": (new(s=np.where(base["s"] == 1, 2, base["s"])), 1, None), "x2 = x1 + 1e-3 noise": (new(x2=base["x1"] + 1e-3 * noise), 1, None),
              "x2 = x1 + 1e-6 noise": (new(x2=base["x1"] + 1e-6 * noise), 1, None), "x2 = 2 x1": (new(x2=2 * base["x1"]), 1, None), "x2 = 1 for events only": (new(x2=y.astype(float)), 1, None),
              "one x1 = 500": (new(x1=wild), 1, None), "all censored early": (new(t=np.where(base["s"] == 0, base["t"] / 20, base["t"])), 4, None)}
    for link in ("logit", "cloglog"):
        family = sm.families.Binomial(sm.families.links.Logit() if link == "logit" else sm.families.links.CLogLog())
        usual = {}
        for name, (d, tau, unit) in cases.items():
            X = np.column_stack([np.ones(400), d["x1"], d["x2"]])
            for kind in ("known", "censored"):
                q = d if kind == "censored" else {**d, "s": np.where(d["s"] == 0, 2, d["s"])}
                back = 1.0 if unit is None else np.tile([1.0 if u is None else u for u in unit], 2)
                keep = np.r_[1, 2, 4, 5] if unit is not None and unit[0] is None else np.arange(6)       # a shift changes the intercept

                def ours():
                    f = survx.cifreg_binom("Event(t, s) ~ x1 + x2", q, time=tau, link=link, variance="robust")
                    if not f.converged:
                        raise RuntimeError("reported as not converged")
                    return (np.r_[f.coef().values, np.sqrt(np.diag(f.vcov().values))] * back)[keep]

                def stats():
                    m = sm.GLM(((q["s"] == 1) & (q["t"] <= tau)).astype(float), X, family=family).fit(cov_type="HC0", tol=1e-12)
                    return (np.r_[m.params, m.bse] * back)[keep]
                if name == "usual":
                    usual[kind] = ours()
                known = usual[kind][keep] if unit is not None else None
                others = {"statsmodels": stats} if kind == "known" else {"lifelines+scipy": lambda: (np.r_[binomial_by_packages(q, X, tau, link), np.zeros(3)] * back)[keep][: len(keep) // 2]}
                case(f"binreg {link} {kind}", name, ours, others, known)


def hard_cases():
    """name: (data, time scale, units of x1): hard data shared by the regressions of the incidence and the penalised path."""
    base = data(300, seed=12)
    new = lambda **k: {**base, **k}
    noise = np.random.default_rng(3).normal(size=300)
    first = base["s"] == 1
    wild = base["x1"].copy()
    wild[7] = 100.0
    out = {"usual": (base, 1, 1), "ties": (new(t=np.ceil(base["t"])), 1, None)}
    out |= {f"time x {f:g}": (new(t=base["t"] * f), f, 1) for f in (1e-9, 1e4, 1e12)}
    out |= {f"x1 x {f:g}": (new(x1=base["x1"] * f), 1, f) for f in (1e-8, 1e4, 1e8)}
    out |= {f"x1 + {f:g}": (new(x1=base["x1"] + f), 1, 1) for f in (1e3, 1e6, 1e8)}
    out |= {"3 events": (new(s=np.where(first & (np.cumsum(first) > 3), 2, base["s"])), 1, None), "no event": (new(s=np.where(first, 2, base["s"])), 1, None),
            "x2 = x1 + 1e-6 noise": (new(x2=base["x1"] + 1e-6 * noise), 1, None), "x2 = 2 x1": (new(x2=2 * base["x1"]), 1, None), "one x1 = 100": (new(x1=wild), 1, None),
            "all censored early": (new(t=np.where(base["s"] == 0, base["t"] / 20, base["t"])), 1, None), "x2 = 1 for events only": (new(x2=(first & (base["t"] <= 3)).astype(float)), 1, None)}
    return out


def pseudo():
    """Coefficients and robust standard errors of x1 and x2 of the regression on pseudo-observations at time 3. survml has the method."""
    from survml.pseudo import PseudoRegression
    for link in ("identity", "log", "cloglog"):
        usual = None
        for name, (d, scale, unit) in hard_cases().items():
            back = np.array([unit or 1, 1, unit or 1, 1], float)
            X = np.column_stack([d["x1"], d["x2"]])

            def ours():
                f = survx.pseudo_glm("Event(t, s) ~ x1 + x2", d, 3 * scale, link=link)
                if not f.converged:
                    raise RuntimeError("reported as not converged")
                return np.r_[f.coef().values[1:], np.sqrt(np.diag(f.vcov().values))[1:]] * back

            def theirs():
                m = PseudoRegression("cif", times=[3 * scale], link=link).fit(X, d["t"], d["s"])
                return np.r_[m.coef_.to_numpy()[1:], np.sqrt(np.diag(m.covariance_))[1:]] * back
            usual = ours() if usual is None else usual
            case(f"pseudo_glm {link}", name, ours, {"survml": theirs}, usual if unit else None)


def fg_path():
    """Coefficients of x1, x2 and six other columns at five values of lambda. comprisk has the method."""
    from comprisk import PenalizedFineGrayRegression
    Z = np.random.default_rng(8).normal(size=(300, 6))
    more = {f"z{j}": Z[:, j] for j in range(6)}
    f = "Event(t, s) ~ x1 + x2 + " + " + ".join(more)
    grid = survx.fg_path(f, {**data(300, seed=12), **more}, select="none", nlambda=5, lambda_min_ratio=0.01).lambda_
    for ours_, theirs_ in (("lasso", "lasso"), ("ridge", "ridge"), ("mcp", "mcp")):
        usual = None
        for name, (d, scale, unit) in hard_cases().items():
            back = np.r_[unit or 1, np.ones(7)]
            d = {**d, **more}
            X = np.column_stack([d["x1"], d["x2"], Z])

            def ours():
                m = survx.fg_path(f, d, penalty=ours_, lambda_=grid, select="none")
                if not m.converged.all():
                    raise RuntimeError("reported as not converged")
                return m.beta.values * back

            def theirs():
                m = PenalizedFineGrayRegression(penalty=theirs_, lambdas=grid, tol=1e-7, max_iter=10000).fit(X, d["t"], d["s"])
                if not m.converged_path_.all():
                    raise RuntimeError("reported as not converged")
                return m.coef_path_.T * back
            usual = ours().ravel() if usual is None else usual
            case(f"fg_path {ours_}", name, ours, {"comprisk": theirs}, usual if unit else None)


def model_tests():
    """Statistics of ph_test, link_test and cum_resid_test. The known answers of the changes of units are those of the usual units. lifelines tests with the average
    information, so its values differ from SurvX (compare.py ph_test); what counts here is the agreement of each package with itself ("known")."""
    from lifelines import CoxPHFitter
    from lifelines.statistics import proportional_hazard_test
    from pycrr import FineGrayModel

    def fitted(m):
        if not m.converged:
            raise RuntimeError("reported as not converged")
        return m
    F = "Event(t, s) ~ x1 + x2"
    direct = lambda d, **k: fitted(survx.directcif(F, d, **k))

    def lifelines(d):
        D = pd.DataFrame(dict(t=d["t"], e=(d["s"] == 1) * 1, x1=d["x1"], x2=d["x2"]))
        return proportional_hazard_test(CoxPHFitter().fit(D, "t", "e"), D, "km").test_statistic

    def pycrr(d):
        with contextlib.redirect_stdout(io.StringIO()):
            return FineGrayModel().fit(np.column_stack([d["x1"], d["x2"]]), d["t"], d["s"]).check_proportionality()["chisq"]
    tests = {"ph_test cox": (lambda d: survx.ph_test(survx.cox("Event(t, s == 1) ~ x1 + x2", d)).table["chisq"], {"lifelines": lifelines}),
             "ph_test fg": (lambda d: survx.ph_test(survx.fg(F, d)).table["chisq"], {"pycrr": pycrr}),
             "link_test": (lambda d: survx.link_test(direct(d, link="GOR", estimation="weighted")).table["wald"], {}),
             "cum_resid_test time": (lambda d: survx.cum_resid_test(direct(d), B=200, rng=1).table["p"], {}),
             "cum_resid_test omnibus": (lambda d: survx.cum_resid_test(direct(d, estimation="weighted"), "omnibus", B=200, rng=1).table["p"], {})}
    for method, (ours, others) in tests.items():
        base = {name: None if f is None else run(lambda: f(hard_cases()["usual"][0]))[0] for name, f in {"SurvX": ours, **others}.items()}
        for name, (d, _, unit) in hard_cases().items():
            case(method, name, lambda: ours(d), {k: (lambda f=f: f(d)) for k, f in others.items()}, base["SurvX"] if unit else None)
            for k, o in ROWS[-1]["others"].items():                  # every package against its own values
                o["known"] = distance(o["values"], base[k]) if unit and o["values"] is not None and base[k] is not None else None
                if o["known"] is not None:
                    print(f"      {k:16s} against its own values in the usual units {o['known']:.0e}")


def adjusted_risk():
    """Risks of cause 1 at time 3 under both values of a treatment: weighting (statsmodels with the weights of its own logistic model or of scikit-learn), standardisation and AIPTW (the
    usual units are the known answer)."""
    lm, dr, sm = package("sklearn.linear_model"), package("statsmodels.duration.survfunc"), package("statsmodels.api")
    known, treat = {}, np.random.default_rng(9).uniform(size=300)
    cases = {k: (d, scale, unit, None) for k, (d, scale, unit) in hard_cases().items()}
    base = cases["usual"][0]
    cases["treatment follows x1 closely"] = (base, 1, 1, 1 / (1 + np.exp(-12 * base["x1"])))
    cases["x1 separates the treatment"] = (base, 1, None, (base["x1"] > 0).astype(float))
    cases["8 treated of 300"] = (base, 1, None, np.where(np.arange(300) % 40 == 3, 1.0, 0.0))
    for name, (d, scale, unit, p) in cases.items():
        a = (treat < (1 / (1 + np.exp(-0.7 * base["x1"])) if p is None else p)).astype(int)
        d, X, at_ = {**d, "a": a}, np.column_stack([d["x1"], d["x2"]]), 3 * scale

        def weighted(p1):
            out = []
            for k, e in ((0, 1 - p1), (1, p1)):
                own = a == k
                f = dr.CumIncidenceRight(d["t"][own], d["s"][own], freq_weights=1 / e[own])
                out.append(f.cinc[0][np.searchsorted(f.times, at_, side="right") - 1])
            return out
        others = {"scikit-learn + statsmodels": (lambda: weighted(lm.LogisticRegression(C=np.inf, tol=1e-10, max_iter=2000).fit(X, a).predict_proba(X)[:, 1])) if lm and dr else None,
                  "statsmodels": (lambda: weighted(sm.Logit(a, np.column_stack([np.ones(300), X])).fit(disp=0, maxiter=200, tol=1e-12).predict())) if sm and dr else None}
        for m in ("ipw", "gformula", "aiptw"):
            def ours():
                return survx.adjusted_risk(survx.csc("Event(t, s) ~ a + x1 + x2", d), d, "a", times=at_, method=m, B=0).risk["risk"]
            if name == "usual":
                known[m] = ours()
            case(f"adjusted_risk {m}", name, ours, others if m == "ipw" else {}, known[m] if unit and p is None else None)


def separable_effects():
    """The incidences of the three estimators at the end of the grid; the oracle: numpy with the logistic models of statsmodels or scikit-learn (the usual units are the known answer)."""
    sm, lm = package("statsmodels.api"), package("sklearn.linear_model")

    def glm(X, y):
        f = sm.GLM(y, sm.add_constant(X, has_constant="add"), family=sm.families.Binomial()).fit(tol=1e-12, maxiter=200)
        return lambda Z: f.predict(sm.add_constant(Z, has_constant="add"))

    def learn(X, y):
        f = lm.LogisticRegression(C=np.inf, tol=1e-10, max_iter=2000).fit(X, y)
        return lambda Z: f.predict_proba(Z)[:, 1]
    base, g = months(400), np.random.default_rng(5)
    cases = {"usual": base}
    for name, scale, shift in (("x1 x 1e-8", 1e-8, 0), ("x1 x 1e8", 1e8, 0), ("x1 + 1e6", 1, 1e6), ("x1 + 1e9", 1, 1e9)):
        cases[name] = {**base, "x1": base["x1"] * scale + shift}
    few = {**base, "s": np.where((base["s"] == 1) & (g.uniform(size=400) < 0.95), 2, base["s"])}
    cases.update({"few events of interest": few, "treatment follows x1 closely": {**base, "a": (g.uniform(size=400) < 1 / (1 + np.exp(-6 * base["x1"]))).astype(int)},
                  "x1 separates the treatment": {**base, "a": (base["x1"] > 0).astype(int)}, "x2 nearly x1": {**base, "x2": base["x1"] + 1e-5 * g.normal(size=400)},
                  "one x1 = 60": {**base, "x1": np.r_[60.0, base["x1"][1:]]}, "no competing event with a = 1": {**base, "s": np.where((base["a"] == 1) & (base["s"] == 2), 1, base["s"])},
                  "only the event of interest with x2 = 1": {**base, "s": np.where((base["x2"] == 1) & (base["s"] == 2), 1, base["s"])}})
    last = lambda v: np.asarray(v).reshape(3, 4, 24)[:, :, -1]
    ours = lambda d: (lambda: last(survx.separable_effects("Event(t, s) ~ x1 + x2", d, "a", breaks=range(25), method="all", B=0).estimates["risk"]))
    known = ours(base)()
    for i, (name, d) in enumerate(cases.items()):
        others = {k: (lambda f=f: last(separable_by_packages(d, 24, f))) if there else None for k, there, f in (("statsmodels", sm, glm), ("scikit-learn", lm, learn))}
        case("separable_effects", name, ours(d), others, known.ravel() if i < 5 else None)


def term_value():
    """The likelihood-ratio statistics of x1 and of x2 against lifelines (Efron ties) and statsmodels (Breslow ties, compared where there are no ties)."""
    ll, ph = package("lifelines"), package("statsmodels.duration.hazard_regression")
    ref = None
    for name, (d, factors) in hard().items():
        frame = pd.DataFrame({k: np.asarray(d[k], float) for k in ("t", "e", "x1", "x2")})
        ours = lambda: survx.term_value(survx.cox("Event(t, e) ~ x1 + x2", d), prediction=False).fit["chisq"]
        two_of = lambda f: [2 * (f(["x1", "x2"]) - f(["x2"])), 2 * (f(["x1", "x2"]) - f(["x1"]))]
        lines = lambda: two_of(lambda s: ll.CoxPHFitter().fit(frame[["t", "e", *s]], "t", "e", fit_options=dict(precision=1e-10)).log_likelihood_)
        stats = lambda: two_of(lambda s: ph.PHReg(frame["t"].to_numpy(), frame[s].to_numpy(), status=frame["e"].to_numpy(), ties="breslow").fit(gtol=1e-10).llf)
        ref = ours() if name == "usual" else ref
        ties = len(np.unique(d["t"][d["e"] == 1])) < d["e"].sum()
        case("term_value", name, ours, {"lifelines": lines if ll else None, "statsmodels": stats if ph and not ties else None}, ref if factors is not None else None)


def model_guide():
    """Hard data: the AIC of the Weibull and the log-normal model in the guide against lifelines; the known answer follows from the units of the time (AIC + 2 d log(unit))."""
    ll = package("lifelines")
    ref = None
    for name, (d, scale, units) in hard_cases().items():
        d = {**d, "e": (d["s"] == 1).astype(int)}
        frame = pd.DataFrame({k: np.asarray(d[k], float) for k in ("t", "e", "x1", "x2")})
        shift = 2 * d["e"].sum() * np.log(scale)
        ours = lambda: (lambda g: np.array([dict(zip(g["family"], g["aic"]))[k] for k in ("weibull", "lognormal")]) - shift)(survx.model_guide("Event(t, e) ~ x1 + x2", d, goal="description").families)
        lines = lambda: np.array([getattr(ll, f"{k}AFTFitter")().fit(frame, "t", "e").AIC_ for k in ("Weibull", "LogNormal")]) - shift
        ref = ours() if name == "usual" else ref
        case("model_guide", name, ours, {"lifelines": lines if ll else None}, ref if units is not None else None)


def time_effects():
    """x1 with an effect that is linear in log(t): lifelines and statsmodels on data split at every event time."""
    ll, ph = package("lifelines"), package("statsmodels.duration.hazard_regression")
    for name, (d, factors) in hard().items():
        d = {k: np.asarray(v, float) for k, v in d.items() if k in ("t", "e", "x1", "x2", "entry")}
        n, et = len(d["t"]), np.unique(d["t"][d["e"] == 1])
        if not len(et) or et[0] <= 0:
            continue
        last = np.searchsorted(et, d["t"], side="right")
        i, k = np.repeat(np.arange(n), last), np.concatenate([np.arange(m) for m in last])
        start, stop, x1, x2 = np.r_[0.0, et][k], et[k], d["x1"][i], d["x2"][i]
        e = ((d["t"][i] == stop) & (d["e"][i] == 1)).astype(int)

        def ours():
            u = next(iter(survx.time_effects(survx.cox("Event(t, e) ~ x1 + x2", d, ties="breslow"), forms=("constant", "log"), fix={"x1": "log"}).units.values()))
            return np.asarray(u.final.coefficients.values, float)[1:]

        def lifelines():                                                       # Efron ties only: compared where there are no ties
            f = ll.CoxTimeVaryingFitter().fit(pd.DataFrame(dict(id=i, start=start, stop=stop, e=e, a=x1, b=x2, c=x1 * np.log(stop))), event_col="e", id_col="id", start_col="start", stop_col="stop",
                                              fit_options=dict(precision=1e-10))
            return f.params_.values[1:]

        def statsmodels():
            return ph.PHReg(stop, np.column_stack([x1, x2, x1 * np.log(stop)]), status=e, entry=start + 1e-9 * et[0], ties="breslow").fit(gtol=1e-10).params[1:]
        ties = len(et) < d["e"].sum()
        case("time_effects", name, ours, {"lifelines": lifelines if ll and not ties else None, "statsmodels": statsmodels if ph else None})


def coherent():
    """The coherent incidences of three subjects at three times against the curves of pycmprsk and the quadratic programme of scipy (compare.projection)."""
    import pycmprsk
    usual = None
    for name, (d, scale, unit) in hard_cases().items():
        x1 = np.asarray(d["x1"])
        Z = np.column_stack([np.quantile(x1, [0.5, 0.98, 0.01]), [0.0, 1.0, 0.0]])
        X, q, tau = np.column_stack([d["x1"], d["x2"]]), np.array([1.0, 4.0, 8.0]) * scale, 14 * scale

        def ours():
            fits = [survx.fg("Event(t, s) ~ x1 + x2", d, cause=k) for k in (1, 2)]
            if not all(m.converged for m in fits):
                raise RuntimeError("reported as not converged")
            return survx.cif_coherent(*fits, newdata=dict(x1=Z[:, 0], x2=Z[:, 1]), times=q, tau=tau, interval=False).estimates["coherent"]

        def theirs():
            x = np.unique(np.r_[0, d["t"][(d["s"] > 0) & (d["t"] < tau)], q])
            F = []
            for k in (1, 2):
                v = pycmprsk.predict_crr(pycmprsk.crr(d["t"], d["s"], X, failcode=k, gtol=1e-12, maxiter=50), Z)
                F.append([at(v[:, 0], v[:, 1 + j], x, 0.0) for j in range(3)])
            F = np.swapaxes(np.array(F), 0, 1)
            G = np.array([g if g[:, -1].sum() <= 1 else projection(g, np.diff(np.r_[x, tau]) / scale) for g in F])
            return G[..., np.isin(x, q)]
        usual = ours() if usual is None else usual
        case("cif_coherent", name, ours, {"pycmprsk+scipy": theirs}, usual if unit else None)


def cure():
    """Coefficients of the latency (x1, x2) and of the logit of the cured fraction (x2), with their standard errors, on hard data of a cure model."""
    ll, sm, ic = package("lifelines"), package("survml"), package("insurance_cure")
    base = cured_data(400, seed=12)
    new = lambda **k: {**base, **k}
    e = base["e"]
    few = np.zeros(400, int)
    few[np.flatnonzero(e == 1)[::30]] = 1
    x = base["x1"].copy()
    x[7] = 500.0
    noise = np.random.default_rng(3).normal(size=400)
    cases = {"usual": (base, (1, 1, 1)), "ties": (new(t=np.ceil(base["t"] * 2) / 2), None), "time in 4 values": (new(t=np.ceil(np.minimum(base["t"], 8) / 2)), None)}
    for f in (1e-9, 1e-4, 1e4, 1e12):
        cases[f"time x {f:g}"] = (new(t=base["t"] * f), (1, 1, 1))
    for f in (1e-8, 1e-4, 1e4, 1e8):
        cases[f"x1 x {f:g}"] = (new(x1=base["x1"] * f), (f, 1, 1))
    for f in (1e3, 1e6, 1e8):
        cases[f"x1, x2 + {f:g}"] = (new(x1=base["x1"] + f, x2=base["x2"] + f), (1, 1, 1))
    cases |= {f"{few.sum()} events in 400": (new(e=few), None), "1 event": (new(e=np.eye(1, 400, int(np.flatnonzero(e)[5]), int)[0]), None), "no event": (new(e=0 * e), None),
              "all events": (new(e=0 * e + 1), None), "no plateau": (new(t=np.minimum(base["t"], 1.0), e=np.where(base["t"] < 1.0, e, 0)), None),
              "x2 = x1 + 1e-3 noise": (new(x2=base["x1"] + 1e-3 * noise), None), "x2 = x1 + 1e-6 noise": (new(x2=base["x1"] + 1e-6 * noise), None), "x2 = 2 x1": (new(x2=2 * base["x1"]), None),
              "x2 = 1 for events only": (new(x2=e.astype(float)), None), "one x1 = 500": (new(x1=x), None)}
    pick = lambda b, s: np.r_[np.asarray(b, float), np.asarray(s, float)]

    def ours(kind):
        def fit(d):
            f = survx.cure("Event(t, e) ~ x1 + x2", d, cure="~ x2", type=kind)
            i = [f.coef().names.index(k) for k in ("x1", "x2", "cure: x2")]
            return pick(np.asarray(f.coef())[i], np.sqrt(np.diag(np.asarray(f.vcov())))[i])
        return fit

    def em(d):
        X = pd.DataFrame(dict(x1=d["x1"], x2=d["x2"]))
        s = sm.cure.MixtureCure().fit(d["t"], d["e"], Z=X[["x2"]], X=X).summary_.loc[["latency: x1", "latency: x2", "incidence: x2"]]
        return pick(s["estimate"] * [1, 1, -1], s["se"])

    def insurance(d):                                                         # hazard ratios from its accelerated failure time form; no standard errors without the bootstrap
        r = getattr(ic, "Weibull" + "MixtureCure")("x2", "x1 + x2", random_state=1).fit(pd.DataFrame({k: d[k] for k in ("t", "e", "x1", "x2")}), "t", "e").result_
        L = r.latency_params
        return np.r_[-np.exp(L["log_rho"]) * np.r_[L["beta_x1"], L["beta_x2"]], -r.incidence_coef["x2"]]

    def lines(mixture):
        def fit(d):
            f = lifelines_cure(ll, "weibull", mixture)().fit(pd.DataFrame({k: d[k] for k in ("t", "e", "x1", "x2")}), "t", "e", regressors={"a_": "1 + x1 + x2", "b_": "1", "c_": "1 + x2"},
                                                             initial_point=np.r_[-1.0, 0, 0, 0, 0, 0])
            k = [("a_", "x1"), ("a_", "x2"), ("c_", "x2")]
            return pick(f.params_[k], f.standard_errors_[k])
        return fit
    for kind in ("mixture", "nonmixture"):
        fit, others = ours(kind), {**({"survml": em} if sm and kind == "mixture" else {}), **({"insurance-cure": insurance} if ic and kind == "mixture" else {}), **({"lifelines": lines(kind == "mixture")} if ll else {})}
        ref = fit(base)
        for name, (d, factors) in cases.items():
            case(f"cure {kind}", name, lambda: fit(d), {p: (lambda f=f: f(d)) for p, f in others.items()}, usual(factors, ref))


def intervals():
    """Interval-censored outcomes: narrow, early, left-censored and wide intervals, other units."""
    ll = package("lifelines")
    d = data(400, seed=11)
    shapes = {"usual": (0.8, 1.2, 1.0), "width 1e-4": (1 - 5e-5, 1 + 5e-5, 1.0), "width 1e-8": (1 - 5e-9, 1 + 5e-9, 1.0), "from 0": (0.0, 1.0, 1.0), "from 1e-9 t": (1e-9, 1.2, 1.0), "to 1e6 t": (0.8, 1e6, 1.0), "time x 1e-9": (0.8, 1.2, 1e-9), "time x 1e9": (0.8, 1.2, 1e9)}
    for name, fitter in (("exponential", None), ("weibull", "WeibullAFTFitter"), ("lognormal", "LogNormalAFTFitter"), ("loglogistic", "LogLogisticAFTFitter"), ("gengamma", None), ("gompertz", None), ("rp", None)):
        ref = None
        for label, (a, b, f) in shapes.items():
            h = dict(lo=d["t"] * a * f, up=np.where(d["e"] == 1, d["t"] * b, np.inf) * f, x1=d["x1"], x2=d["x2"])
            h["lo"] = np.where(d["e"] == 1, h["lo"], d["t"] * f)

            def ours():
                m = survx.parsurv("Interval(lo, up) ~ x1 + x2", h, baseline=name)
                return two(np.asarray(m.coef())[1:3], np.asarray(m.vcov())[1:3, 1:3])

            def lines():
                m = getattr(ll, fitter)().fit_interval_censoring(pd.DataFrame(h), "lo", "up")
                loc = m.params_.index.get_level_values(0)[0]
                return np.r_[m.params_[loc][["x1", "x2"]], m.standard_errors_[loc][["x1", "x2"]]]
            if label == "usual":
                ref = ours()
            case(f"intervals {name}", label, ours, {"lifelines": lines if fitter and name != "weibull" else None}, ref if f != 1.0 else None)


def frailty():
    """Shared gamma frailty: no Python package fits it; the known answer is the fit in the usual units."""
    fits = {"cox": lambda q: survx.cox("Event(t, e) ~ x1 + x2 + frailty(id)", q), "fg": lambda q: survx.fg("Event(t, s) ~ x1 + x2 + frailty(id)", q)}
    for b in ("weibull", "gompertz", "rp"):
        fits[b] = lambda q, b=b: survx.parsurv("Event(t, e) ~ x1 + x2 + frailty(id)", q, baseline=b)
    d = data(400, seed=11)
    d["id"] = np.arange(400) % 40
    d["t"] = d["t"] * np.exp(-0.8 * np.random.default_rng(4).normal(size=40))[d["id"]]
    for name, fit in fits.items():
        i = 1 if name not in ("cox", "fg") else 0

        def values(q):
            m = fit(q)
            return two(np.asarray(m.coef())[i:i + 2], np.asarray(m.vcov())[i:i + 2, i:i + 2])
        ref = values(d)
        case(f"frailty {name}", "usual", lambda: ref, {})
        for label, q, f in [(f"x1 x {k:g}", dict(d, x1=d["x1"] * k), k) for k in (1e-8, 1e-4, 1e4, 1e8)] + [(f"x1 + {k:g}", dict(d, x1=d["x1"] + k), 1.0) for k in (1e3, 1e6, 1e8)] + [(f"time x {k:g}", dict(d, t=d["t"] * k), 1.0) for k in (1e-2, 1e4, 1e12)]:
            case(f"frailty {name}", label, lambda: values(q) * np.array([f, 1, f, 1]), {}, ref)


def collinear():
    """x2 = x1 + eps z. Known answer: the same model written with x1 and z, whose coefficient is eps times that of x2."""
    ll, sm, cr = package("lifelines"), package("statsmodels.duration.hazard_regression"), package("comprisk")
    d = data(400, seed=11)
    z = np.random.default_rng(5).normal(size=400)
    fits = {"cox": lambda f, q: survx.cox("Event(t, e) ~ " + f, q), "fg": lambda f, q: survx.fg("Event(t, s) ~ " + f, q), "csc": lambda f, q: survx.csc("Event(t, s) ~ " + f, q, ties="breslow")}
    for b in ("exponential", "weibull", "gompertz", "gengamma", "rp", "pwexp"):
        fits[b] = lambda f, q, b=b: survx.parsurv("Event(t, e) ~ " + f, q, baseline=b)
    for eps in (1e-3, 1e-4, 1e-5, 1e-6, 2e-7):
        q = dict(d, z=z, x2=d["x1"] + eps * z)
        X = np.c_[q["x1"], q["x2"]]

        def last(name, f):
            m = fits[name](f, q)
            c, v = (m.coef()["cause1"], m.vcov()["cause1"]) if name == "csc" else (m.coef(), m.vcov())
            j = 1 if name in ("cox", "fg", "csc") else 2
            return np.array([np.asarray(c)[j], np.sqrt(np.asarray(v)[j, j])]) * (eps if "x2" in f else 1.0)

        def lines():
            m = ll.CoxPHFitter().fit(pd.DataFrame({k: q[k] for k in ("t", "e", "x1", "x2")}), "t", "e")
            return np.array([m.params_["x2"], m.standard_errors_["x2"]]) * eps

        def stats():
            m = sm.PHReg(q["t"], X, status=q["e"], ties="efron").fit()
            return np.array([m.params[1], m.bse[1]]) * eps
        others = {"cox": {"lifelines": lines, "statsmodels": stats}, "fg": {"comprisk": lambda: comprisk_fg(cr, q)[[1, 3]] * eps},
                  "csc": {"comprisk": lambda: (lambda m: np.array([m.coef_[1], m.se_[1]]) * eps)(cr.CauseSpecificCox(cause=1).fit(X, q["t"], q["s"]))}}
        for name in fits:
            case(name, f"x2 = x1 + {eps:g} z", lambda: last(name, "x1 + x2"), others.get(name, {}), last(name, "x1 + z"))


def samples():
    """name: (time, status, factor of the time): one sample for the curves."""
    d, big = data(300, seed=21), data(1000000, seed=22)
    t, s = d["t"], d["s"]
    out = {"usual": (t, s, 1.0)}
    for f in (1e-12, 1e-6, 1e6, 1e12):
        out[f"time x {f:g}"] = (t * f, s, f)
    out |= {"one subject, event": (t[:1], np.array([1]), 1.0), "one subject, censored": (t[:1], np.array([0]), 1.0), "all at one time": (np.full(50, 2.0), np.r_[np.ones(20, int), np.full(20, 2), np.zeros(10, int)], 1.0),
            "no event": (t, 0 * s, 1.0), "all events, cause 1": (t, np.ones(300, int), 1.0), "last is an event": (t, np.where(t == t.max(), 1, s), 1.0), "last is censored": (t, np.where(t == t.max(), 0, s), 1.0),
            "times differ by 1e-13": (np.round(t) + 1 + 1e-13 * np.arange(300), s, 1.0), "a time of 0": (np.r_[0.0, t], np.r_[1, s], 1.0), "n = 1000000": (big["t"], big["s"], 1.0), "n = 1000000, 60 times": (np.ceil(big["t"] * 4) / 4, big["s"], 1.0)}
    return out


def curves():
    ll, sk, sm, ml, sp = package("lifelines"), package("sksurv.nonparametric"), package("statsmodels.duration.survfunc"), package("survml"), package("surpyval")
    pr, ic = package("pycrr"), package("insurance_competing_risks")
    for name, (t, s, f) in samples().items():
        e, one = (s > 0).astype(int), np.zeros(t.size, int)
        q = np.quantile(t, [0.1, 0.3, 0.5, 0.8, 1.0])
        tau = q[3] if q[3] > 0 else 1.0

        def km():
            a = survx.km("Event(t, e) ~ 1", dict(t=t, e=e)).to_frame()
            x = a["time"].to_numpy()
            return np.r_[at(x, a["surv"].to_numpy(), q, 1.0), at(x, a["se"].to_numpy(), q, 0.0)]

        def aj():
            a = survx.aj("Event(t, s) ~ 1", dict(t=t, s=s)).to_frame()
            return np.concatenate([at(a["time"].to_numpy(), a[k].to_numpy(), q, 0.0) for k in ("cif.1", "cif.2") if k in a])

        def stats():
            m = sm.SurvfuncRight(t, e)
            return np.r_[at(m.surv_times, m.surv_prob, q, 1.0), at(m.surv_times, m.surv_prob_se, q, 0.0)]

        def lines():
            m = ll.KaplanMeierFitter().fit(t, e)
            v = m.survival_function_.iloc[:, 0].to_numpy()
            return np.r_[at(m.survival_function_.index.to_numpy(float), v, q, 1.0), at(np.ravel(m._cumulative_sq_.index).astype(float), v * np.sqrt(np.ravel(m._cumulative_sq_)), q, 0.0)]

        def sks():
            x, y = sk.cumulative_incidence_competing_risks(s, t)
            return np.concatenate([at(x, y[k], q, 0.0) for k in range(1, len(y))])
        case("km (S, se)", name, km, {"statsmodels": stats, "lifelines": lines})
        case("aj (incidence)", name, aj, {"scikit-survival": sks, "pycrr": None if t.size > 5000 else lambda: (lambda a: np.concatenate([a.predict(k, q)[1] for k in a.causes_]))(pr.AalenJohansen().fit(t, s)),
                                              "insurance-competing-risks": None if t.size > 5000 else lambda: np.concatenate([ic.AalenJohansenFitter().fit(t, s, event_of_interest=int(k)).predict(q) for k in np.unique(s[s > 0])])})
        case("rmst (value, se)", name, lambda: np.asarray(survx.rmst(t, e, tau), float), {"survml": lambda: ml.rmst(t, e, tau)})
        case("rmtl (value, se)", name, lambda: (lambda a: [a["rmtl"].iloc[0], a["se"].iloc[0]])(survx.rmtl("Event(t, s) ~ 1", dict(t=t, s=s), tau=tau).to_frame()),
             {"surpyval": None if t.size > 1e5 else lambda: (lambda r: [r["rmtl"], r["se"]])(sp.CompetingRisks.fit(t, np.where(s == 0, None, s), how="Kaplan-Meier").rmtl(1, tau=tau))})


def hazard():
    """The cumulative hazard at five times, and the smoothed hazard with the plain kernel at the bandwidth that SurvX chooses."""
    ll, sk = package("lifelines"), package("sksurv.nonparametric")
    for name, (t, s, f) in samples().items():
        e, frame = (s > 0).astype(int), dict(t=t, e=(s > 0).astype(int))
        q = np.quantile(t, [0.1, 0.3, 0.5, 0.8, 1.0])
        step = lambda x, y: at(np.asarray(x, float), np.asarray(y, float), q, 0.0)

        def ours():
            a = survx.hazard_np("Event(t, e) ~ 1", frame, smooth=False).cumhaz["All patients"]
            return step(a["time"], a["cumhaz"])

        def lines():
            m = ll.NelsonAalenFitter(nelson_aalen_smoothing=False).fit(t, e).cumulative_hazard_
            return step(m.index.values, m.values[:, 0])
        case("cumulative hazard", name, ours, {"lifelines": lines, "scikit-survival": lambda: step(*sk.nelson_aalen_estimator(e > 0, t))})
        found = {}

        def smooth():
            a = survx.hazard_np("Event(t, e) ~ 1", frame, boundary=False, grid=5)
            if not a.hazard:
                raise ValueError("no smoothed hazard (fewer than two event times)")
            h = a.hazard["All patients"]
            found.update(x=h["time"], b=float(a.bandwidth["bandwidth"][0]))
            return h["hazard"]

        def plain():
            m = ll.NelsonAalenFitter(nelson_aalen_smoothing=False).fit(t, e, timeline=np.unique(np.r_[t, found["x"]]))
            return m.smoothed_hazard_(found["b"]).iloc[:, 0].loc[found["x"]].to_numpy()
        case("smoothed hazard, plain", name, smooth, {"lifelines": plain if t.size <= 5000 and found else None})
        case("smoothed hazard, boundary", name, lambda: survx.hazard_np("Event(t, e) ~ 1", frame, grid=5).hazard["All patients"]["hazard"] if len(np.unique(t[e == 1])) > 1 else [], {})


def tests():
    sm, sk, pc, ls = package("statsmodels.duration.survfunc"), package("sksurv.compare"), package("pycmprsk"), package("lifelines.statistics")
    pr, ic = package("pycrr"), package("insurance_competing_risks")
    d, big = data(300, seed=31), data(1000000, seed=32)
    g = (d["grp"] > 0).astype(int)
    cases = {"usual": (d["t"], d["s"], g)}
    for f in (1e-12, 1e12):
        cases[f"time x {f:g}"] = (d["t"] * f, d["s"], g)
    single = np.r_[1, np.zeros(299, int)]
    cases |= {"group of 1": (d["t"], d["s"], single), "no event in a group": (d["t"], np.where(g == 1, 0, d["s"]), g), "no event": (d["t"], 0 * d["s"], g), "groups do not overlap": (d["t"] + 100 * g, np.maximum(d["s"], 1), g),
              "all at one time": (np.full(300, 2.0), d["s"], g), "strong difference": (d["t"] * np.where(g == 1, 0.05, 1.0), d["s"], g), "n = 1000000": (big["t"], big["s"], (big["grp"] > 0).astype(int)), "10 groups": (d["t"], d["s"], np.arange(300) % 10)}
    pick = lambda r: [r["statistic"], r["p.value"]]
    for name, (t, s, k) in cases.items():
        e = (s > 0).astype(int)
        y = np.array(list(zip(e == 1, t)), dtype=[("e", bool), ("t", float)])
        case("logrank_test", name, lambda: pick(survx.logrank_test(t, e, k)), {"statsmodels": lambda: sm.survdiff(t, e, k), "scikit-survival": lambda: sk.compare_survival(y, k), "lifelines": lambda: (lambda r: [r.test_statistic, r.p_value])(ls.multivariate_logrank_test(t, k, e))})
        case("gray_test", name, lambda: pick(survx.gray_test(t, s, k)), {"pycmprsk": lambda: pc.cuminc(t, s, k).tests[0][:2], **{p: None if t.size > 5000 else (lambda m=m, v=v: (lambda r: [r.statistic, getattr(r, v)])(m.gray_test(t, s, k)))
                                                                                                                        for p, m, v in (("pycrr", pr, "pvalue"), ("insurance-competing-risks", ic, "p_value"))}})
        if name != "10 groups":
            case("pepe_mori_test", name, lambda: pick(survx.pepe_mori_test(t, s, k)), {})
            case("area_test", name, lambda: [survx.area_test(t, s, k, B=0)["statistic"]], {})


def scores():
    sk, cr, ev = package("sksurv.metrics"), package("comprisk.evaluation"), package("SurvivalEVAL.evaluations.calibration.single_time.integrated_calibration_index")
    d = data(400, seed=41)
    r = 1 - np.exp(-0.12 * 5 * np.exp(0.4 * d["x1"] - 0.2 * d["x2"]))
    g = np.random.default_rng(2)
    few = np.where(g.uniform(size=400) < 0.02, d["s"], 0)
    first, last = d["t"][d["e"] == 1].min(), d["t"].max()
    cases = {"usual": (d["t"], d["s"], r, 5.0), "time x 1e-9": (d["t"] * 1e-9, d["s"], r, 5e-9), "time x 1e12": (d["t"] * 1e12, d["s"], r, 5e12), "one risk for all": (d["t"], d["s"], np.full(400, 0.3), 5.0), "two risks": (d["t"], d["s"], np.where(d["x2"] > 0, 0.2, 0.4), 5.0),
             "risks 0 and 1": (d["t"], d["s"], (d["x1"] > 0).astype(float), 5.0), "risks near 0": (d["t"], d["s"], r * 1e-12, 5.0), "risks near 1": (d["t"], d["s"], 1 - r * 1e-12, 5.0), "few events": (d["t"], few, r, 5.0),
             "before the first event": (d["t"], d["s"], r, first * 0.5), "at the last time": (d["t"], d["s"], r, last), "beyond the last time": (d["t"], d["s"], r, last * 1.1), "no event": (d["t"], 0 * d["s"], r, 5.0), "all events": (d["t"], np.maximum(d["s"], 1), r, 5.0), "10 subjects": (d["t"][:10], d["s"][:10], r[:10], 5.0)}
    for name, (t, s, p, u) in cases.items():
        e = (s > 0).astype(int)
        y = np.array(list(zip(e == 1, t)), dtype=[("e", bool), ("t", float)])
        score = lambda m: (lambda: getattr(cr.score_cr({"m": p[:, None]}, t, s, np.array([u]), metrics=(m,)), m)[{"brier": "Brier", "auc": "AUC"}[m]])
        first_of = lambda v: np.ravel(np.asarray(getattr(v, "values", v), float))[:1]
        case("brier_score", name, lambda: first_of(survx.brier_score(t, s, p, u)), {"comprisk": score("brier")})
        case("auc_t", name, lambda: first_of(survx.auc_t(t, s, p, u)), {"comprisk": score("auc")})
        case("auc_t, one event", name, lambda: first_of(survx.auc_t(t, e, p, u)), {"scikit-survival": lambda: sk.cumulative_dynamic_auc(y, y, p, [u])[0]})

        def ici():
            a = survx.calibration(t, e, p, u).attrs
            return [a["ici"], a["e50"], a["e90"]]
        case("calibration (ICI, E50, E90)", name, ici, {"SurvivalEVAL": lambda: (lambda b: [b["ICI"], b["E50"], b["E90"]])(ev.integrated_calibration_index(p, t, e, u))})


def ranking():
    ll, sk, cr, ev, dca = package("lifelines.utils"), package("sksurv.metrics"), package("comprisk.metrics"), package("SurvivalEVAL"), package("dcurves")
    d = data(400, seed=43)
    t, s, x = d["t"], d["s"], 0.5 * d["x1"] - 0.3 * d["x2"]
    p = np.round(1 - np.exp(-0.6 * np.exp(x)), 3)
    few = np.where(np.random.default_rng(2).uniform(size=400) < 0.02, s, 0)
    cases = {"usual": (t, s, x, p, 5.0), "time x 1e-9": (t * 1e-9, s, x, p, 5e-9), "time x 1e12": (t * 1e12, s, x, p, 5e12), "score x 1e-10": (t, s, x * 1e-10, p, 5.0), "score x 1e10": (t, s, x * 1e10, p, 5.0), "score + 1e6": (t, s, x + 1e6, p, 5.0),
             "one score for all": (t, s, 0 * x, 0 * p + 0.3, 5.0), "two scores": (t, s, (x > 0) * 1.0, np.where(x > 0, 0.2, 0.4), 5.0), "all at one time": (0 * t + 2, s, x, p, 1.0), "times on 5 values": (np.ceil(t / 3), s, x, p, 3.0), "few events": (t, few, x, p, 5.0),
             "no event": (t, 0 * s, x, p, 5.0), "all events": (t, np.maximum(s, 1), x, p, 5.0), "5 subjects": (t[:5], s[:5], x[:5], p[:5], 3.0), "risks 0 and 1": (t, s, x, (x > 0) * 1.0, 5.0), "beyond the last time": (t, s, x, p, t.max() * 1.1)}
    q = [0.1, 0.3, 0.45]
    usual = {m: [survx.cindex(x, t, s, method=m).concordance] for m in ("harrell", "uno")}
    for name, (a, c, r, w, h) in cases.items():
        e = (c > 0).astype(int)
        y = np.array(list(zip(e == 1, a)), dtype=[("e", bool), ("t", float)])
        known = {m: usual[m] if name.startswith(("time x", "score")) else None for m in usual}
        case("cindex, one event", name, lambda: [survx.cindex(r, a, e).concordance], {"lifelines": lambda: [ll.concordance_index(a, -r, e)], "scikit-survival": lambda: [sk.concordance_index_censored(e == 1, a, r)[0]], "SurvivalEVAL": lambda: [ev.concordance(-r, a, e)[0]]})
        case("cindex, Uno", name, lambda: [survx.cindex(r, a, e, method="uno").concordance], {"scikit-survival": lambda: [sk.concordance_index_ipcw(y, y, r)[0]], "SurvivalEVAL": lambda: [ev.concordance(-r, a, e, a, e, method="Uno")[0]]})
        case("cindex, causes", name, lambda: [survx.cindex(r, a, c).concordance], {"comprisk": lambda: [cr.concordance_index_cr(c, a, r)], "SurvivalEVAL": lambda: [ev.concordance_cr_per_event(r, a, c)[0]]}, known["harrell"])
        case("cindex, causes, Uno", name, lambda: [survx.cindex(r, a, c, method="uno").concordance], {"comprisk": lambda: [cr.concordance_index_uno_cr(c, a, r, cause=1)], "SurvivalEVAL": lambda: [ev.concordance_cr_per_event(r, a, c, a, c, method="IPCW")[0]]}, known["uno"])
        f = pd.DataFrame({"t": a, "e": e, "m": w})
        case("decision_curve", name, lambda: survx.decision_curve(w, a, e, t=h, thresholds=q).table["net_benefit"][:3], {"dcurves": lambda: dca.dca(f, "e", ["m"], thresholds=q, time=h, time_to_outcome_col="t").query("model == 'm'")["net_benefit"]})


def assessment():
    """assess() and landmark(): Brier score and AUC of two sources at two times, and the landmark estimates."""
    cr, sk = package("comprisk.evaluation"), package("sksurv.nonparametric")
    d = data(400, seed=43)
    t, s, x = d["t"], d["s"], 0.5 * d["x1"] - 0.3 * d["x2"]
    risk = lambda v: 1 - np.exp(-np.outer(np.exp(v), [0.3, 0.6]))
    p, q = risk(x), np.array([3.0, 6.0])
    few = np.where(np.random.default_rng(2).uniform(size=400) < 0.02, s, 0)
    cases = {"usual": (t, s, p, q), "time x 1e-9": (t * 1e-9, s, p, q * 1e-9), "time x 1e12": (t * 1e12, s, p, q * 1e12), "one risk for all": (t, s, 0 * p + 0.3, q), "risks 0 and 1": (t, s, (p > 0.3) * 1.0, q),
             "risks near 0": (t, s, p * 1e-12, q), "all at one time": (0 * t + 2, s, p, np.array([1.0, 3.0])), "times on 5 values": (np.ceil(t / 3), s, p, np.array([1.0, 3.0])), "few events": (t, few, p, q), "no event": (t, 0 * s, p, q),
             "all events": (t, np.maximum(s, 1), p, q), "no event of the cause": (t, np.where(s == 1, 0, s), p, q), "5 subjects": (t[:5], s[:5], p[:5], q), "beyond the last time": (t, s, p, np.array([3.0, t.max() * 1.1])),
             "heavy censoring": (np.minimum(t, 0.4 + 0 * t), np.where(t > 0.4, 0, s), p, np.array([0.1, 0.3]))}
    first = None
    for name, (a, c, r, u) in cases.items():
        def ours():
            z = survx.assess(survx.risk_input(r, u), time=a, status=c, measures=["brier", "auc"])
            return [*z.table["brier"], *z.table["auc"]]

        def theirs():
            z = cr.score_cr({"m": r}, a, c, u)
            return [*z.brier["Brier"], *z.auc["AUC"]]
        first = ours() if first is None else first
        case("assess", name, ours, {"comprisk": theirs}, first if name.startswith("time x") else None)
        m = float(np.quantile(a, 0.3))
        at_, later = a > m, float(u[-1])

        def curve():
            z = sk.cumulative_incidence_competing_risks(c[at_], a[at_] - m)
            k = np.searchsorted(z[0], later, side="right") - 1
            return [z[1][1][k] if k >= 0 else 0.0]
        case("landmark", name, lambda: [survx.landmark("Event(t, s) ~ 1", {"t": a, "s": c}, landmarks=m).predict(times=[later])["cif.1"][0]], {"scikit-survival": curve})


def comparison():
    """compare_models() with two Fine-Gray models and three folds on hard data: cross-validated Brier score and AUC at two times, against the same steps with comprisk."""
    from survx._crossfit import folds_of
    cr = package("comprisk")
    d = data(400, seed=43)
    t, s, x, z = d["t"], d["s"], d["x1"], d["x2"]
    g, q = np.random.default_rng(2), np.array([3.0, 6.0])
    few = np.where(g.uniform(size=400) < 0.03, s, 0)
    cases = {"usual": (t, s, x, z, q), "time x 1e-9": (t * 1e-9, s, x, z, q * 1e-9), "time x 1e12": (t * 1e12, s, x, z, q * 1e12), "covariate x 1e8": (t, s, x * 1e8, z, q), "covariate x 1e-8": (t, s, x * 1e-8, z, q),
             "covariate + 1e6": (t, s, x + 1e6, z, q), "times on 5 values": (np.ceil(t / 3), s, x, z, np.array([1.0, 3.0])), "few events": (t, few, x, z, q), "near-collinear": (t, s, x, x + 1e-5 * g.normal(size=400), q),
             "collinear": (t, s, x, 2 * x, q), "constant covariate": (t, s, x, 0 * x + 1, q), "separated": (t, np.where((s == 1) & (z == 0), 2, s), x, z, q), "outlier": (t, s, np.where(np.arange(400) == 7, 60.0, x), z, q),
             "no event of the cause": (t, np.where(s == 1, 0, s), x, z, q), "one event of the cause": (t, np.where((s == 1) & (np.cumsum(s == 1) > 1), 0, s), x, z, q), "all events": (t, np.maximum(s, 1), x, z, q),
             "12 subjects": (t[:12], s[:12], x[:12], z[:12], q), "heavy censoring": (np.minimum(t, 0.4), np.where(t > 0.4, 0, s), x, z, np.array([0.1, 0.3])), "beyond the last time": (t, s, x, z, np.array([3.0, t.max() * 1.1]))}
    first = None
    for name, (a, c, u, v, times) in cases.items():
        def ours():
            k = survx.compare_models("Event(t, s) ~ u + v", {"t": a, "s": c, "u": u, "v": v}, {"two": survx.sx_model("fg"), "one": lambda formula, data: survx.fg("Event(t, s) ~ u", data)}, times=times, folds=3, rng=1,
                                     measures=["brier", "auc"]).table
            return [*k["brier_cv"], *k["auc_cv"]]

        def theirs():
            fold, X = folds_of(np.asarray(c, dtype=np.int32), None, 3, 1), np.column_stack([u, v])
            out = {"two": np.empty((len(a), 2)), "one": np.empty((len(a), 2))}
            for k in (1, 2, 3):
                r = fold == k
                for m, p in (("two", X), ("one", X[:, :1])):
                    out[m][r] = cr.FineGrayRegression(gtol=1e-10, max_iter=50).fit(p[~r], a[~r], c[~r]).predict_cumulative_incidence(p[r], times)
            z = cr.score_cr(out, a, c, times)
            return [*z.brier["Brier"], *z.auc["AUC"]]
        if first is None:
            first = ours()
        case("compare_models", name, ours, {"comprisk": theirs}, first if name.startswith(("time x", "covariate")) else None)


def roc():
    """roc_curve(), roc_multiclass() and roc_reg() on hard data: areas (and the numbers of points) against scikit-learn, comprisk and own formulas."""
    from scipy.stats import norm
    sl, cr = package("sklearn.metrics"), package("comprisk.evaluation")
    g = np.random.default_rng(3)
    n = 300
    y = g.binomial(1, 0.4, n)
    x = g.normal(size=n) + 0.8 * y
    cases = {"usual": (y, x), "x 1e300": (y, x * 1e300), "x 1e-300": (y, x * 1e-300), "x + 1e15": (y, x + 1e15), "3 values": (y, np.clip(np.round(x), 0, 2)), "constant": (y, 0 * x + 1), "separated": (y, x + 100 * y),
             "reversed": (y, -x), "one case": (np.r_[1, np.zeros(n - 1, int)], x), "one control": (np.r_[0, np.ones(n - 1, int)], x), "no case": (0 * y, x), "2 subjects": (np.array([0, 1]), np.array([1.0, 2.0])),
             "rare cases": ((np.arange(200000) % 40000 == 0).astype(int), g.normal(size=200000)), "0 and -0": (y, np.where(y == 1, 0.0, -0.0)), "infinite": (y, np.where(np.arange(n) == 0, np.inf, x)), "missing": (y, np.where(np.arange(n) == 0, np.nan, x))}
    first = None
    for name, (a, v) in cases.items():
        def ours():
            r = survx.roc_curve(v, outcome=a, cutoff=None)
            return [r.auc["auc"][0], len(r.curves["threshold"])]

        def theirs():
            return [sl.roc_auc_score(a, v), len(sl.roc_curve(a, v, drop_intermediate=False)[2])]
        first = ours() if first is None else first
        case("roc_curve, binary", name, ours, {"scikit-learn": theirs if sl else None}, first if name in ("x 1e300", "x 1e-300") else None)
    d = data(400, seed=43)
    t, s, u, q = d["t"], d["s"], 0.5 * d["x1"] - 0.3 * d["x2"], np.array([3.0, 6.0])
    late = {"usual": (t, s, u, q), "time x 1e-9": (t * 1e-9, s, u, q * 1e-9), "time x 1e12": (t * 1e12, s, u, q * 1e12), "times on 5 values": (np.ceil(t / 3), s, u, np.array([1.0, 3.0])), "constant marker": (t, s, 0 * u, q),
            "few events": (t, np.where(np.random.default_rng(2).uniform(size=400) < 0.02, s, 0), u, q), "no event": (t, 0 * s, u, q), "no event of the cause": (t, np.where(s == 1, 0, s), u, q), "all events": (t, np.maximum(s, 1), u, q),
            "5 subjects": (t[:5], s[:5], u[:5], q), "beyond the last time": (t, s, u, np.array([3.0, t.max() * 1.1])), "heavy censoring": (np.minimum(t, 0.4), np.where(t > 0.4, 0, s), u, np.array([0.1, 0.3]))}
    first = None
    for name, (a, c, v, at_) in late.items():
        ours = lambda: survx.roc_curve(v, a, c, times=at_, cutoff=None).auc["auc"]
        first = ours() if first is None else first
        case("roc_curve, causes", name, ours, {"comprisk": (lambda: cr.score_cr({"m": np.column_stack([1 / (1 + np.exp(-v))] * 2)}, a, c, at_, metrics=("auc",)).auc["AUC"]) if cr else None}, first if name.startswith("time x") else None)
        for e in ("km", "nne", "recursive", "weighted", "cox"):                              # one event type; no Python package has these estimators
            case(f"roc_curve, {e}", name, lambda: survx.roc_curve(v, a, (c == 1).astype(int), times=at_, estimator=e, span=0.1 if e in ("nne", "weighted") else None, cutoff=None).auc["auc"], {})
        case("roc_curve, incident", name, lambda: survx.roc_curve(v, a, (c == 1).astype(int), times=at_, definition="incident", cutoff=None).auc["auc"], {})
        case("roc_curve, static", name, lambda: survx.roc_curve(v, a, (c == 1).astype(int), times=at_ / 2, definition="static", tau=float(at_[0]), cutoff=None).auc["auc"], {})
    k = g.integers(0, 3, n)
    p = np.exp(g.normal(size=(n, 3)) + (k[:, None] == np.arange(3)))
    p /= p.sum(axis=1, keepdims=True)
    exact = np.eye(3)[k]
    for name, (a, v) in {"usual": (k, p), "equal": (k, 0 * p + 1 / 3), "perfect": (k, exact), "wrong": (k, np.roll(exact, 1, axis=1)), "one of a class": (np.r_[2, k[1:] % 2], p), "rounded": (k, np.round(p, 1) / np.round(p, 1).sum(axis=1, keepdims=True))}.items():
        case("roc_multiclass", name, lambda: survx.roc_multiclass(v, a, B=0).auc["auc"], {"scikit-learn": (lambda: [sl.roc_auc_score(a, v, multi_class="ovo")]) if sl else None})
    z = g.normal(size=n)

    def induced(a, v, c):
        at0, c = c[0] - c.mean(), c - c.mean()
        f = [np.linalg.lstsq(np.column_stack([np.ones(m.sum()), c[m]]), v[m], rcond=None) for m in (a == 0, a == 1)]
        b = f[1][0] - f[0][0]
        return norm.cdf((b[0] + b[1] * at0) / np.sqrt(sum(r[1][0] / (m - 2) for r, m in zip(f, (np.sum(a == 0), np.sum(a == 1))))))
    usual = {k: survx.roc_reg("x ~ z", {"x": x, "z": z, "y": y}, outcome="y", approach=k, B=0, at={"z": [z[0]]}).auc["auc"] for k in ("induced", "direct")}
    usual["survival"] = survx.roc_reg("x ~ z", {"x": x, "z": z, "t": np.exp(-0.3 * x) * np.arange(1, n + 1) / n, "e": np.arange(n) % 3 > 0}, time="t", status="e", times=0.5, B=0, at={"z": [z[0]]}).auc["auc"]
    same = lambda way, name: usual[way] if name.startswith(("marker x", "covariate")) else None
    for name, (a, v, c) in {"usual": (y, x, z), "marker x 1e100": (y, x * 1e100, z), "covariate x 1e8": (y, x, z * 1e8), "covariate + 1e6": (y, x, z + 1e6), "constant covariate": (y, x, 0 * z + 1), "constant marker": (y, 0 * x, z), "separated": (y, x + 100 * y, z),
                            "3 cases": (np.r_[1, 1, 1, np.zeros(n - 3, int)], x, z), "2 cases": (np.r_[1, 1, np.zeros(n - 2, int)], x, z)}.items():
        case("roc_reg, induced", name, lambda: survx.roc_reg("x ~ z", {"x": v, "z": c, "y": a}, outcome="y", approach="induced", errors="normal", B=0, at={"z": [c[0]]}).auc["auc"], {"own formula": lambda: [induced(a, v, c)]}, same("induced", name))
        case("roc_reg, direct", name, lambda: survx.roc_reg("x ~ z", {"x": v, "z": c, "y": a}, outcome="y", approach="direct", B=0, at={"z": [c[0]]}).auc["auc"], {}, same("direct", name))
        case("roc_reg, survival", name, lambda: survx.roc_reg("x ~ z", {"x": v, "z": c, "t": np.exp(-0.3 * x) * np.arange(1, n + 1) / n, "e": np.arange(n) % 3 > 0}, time="t", status="e", times=0.5, B=0, at={"z": [c[0]]}).auc["auc"], {}, same("survival", name))


def forest():
    """One tree of all rows, covariates and cut points, so that every package has the same task; the values are predictions at 20 new rows."""
    tr, sk, cr, ta = package("sklearn.tree"), package("sksurv.tree"), package("comprisk"), package("tausurv")
    names, one = ["a", "b", "c"], dict(ntree=1, mtry=3, nodesize=10, sample="none", nsplit=0, rng=1)
    def make(n=300, seed=1):
        g = np.random.default_rng(seed)
        X = g.normal(size=(n, 3))
        t, c = g.exponential(np.exp(-X[:, 0])), g.exponential(2, size=n)
        return X, np.minimum(t, c) + 1e-3, np.where(t <= c, 1 + (g.uniform(size=n) < 0.4), 0), X[:, 0] + X[:, 1] * (X[:, 2] > 0) + g.normal(size=n)
    Z = np.random.default_rng(2).normal(size=(20, 3))
    frame = lambda X: dict(zip(names, X.T))
    def trees(name, X, t, s, y, Z, at, survival=True, regression=True, competing=True, known=(None, None, None)):
        e = (s > 0).astype(int)
        if regression:
            r = lambda: val(survx.rforest("y ~ a + b + c", {**frame(X), "y": y}, **one).predict(frame(Z)))
            case("rforest", f"regression: {name}", r, {"scikit-learn": tr and (lambda: tr.DecisionTreeRegressor(min_samples_leaf=10, random_state=1).fit(X, y).predict(Z))}, known[0])
        if survival:
            f = lambda: val(survx.rforest("Event(t, s) ~ a + b + c", {**frame(X), "t": t, "s": e}, ntime=None, **one).predict(frame(Z), type="risk", times=[at]))
            def scikit():
                m = sk.SurvivalTree(min_samples_leaf=10, min_samples_split=20, random_state=1).fit(X, np.array(list(zip(e == 1, t)), dtype=[("e", bool), ("t", float)]))
                return [1 - h(at) for h in m.predict_survival_function(Z)]
            tau = lambda: ta.RandomSurvivalForest(n_estimators=1, min_samples_leaf=10, max_features=3, seed=1).fit(X, t, e == 1).predict_risk_at(Z, float(at))
            case("rforest", f"survival: {name}", f, {"scikit-survival": sk and scikit, "tausurv (bootstrap)": ta and tau}, known[1])
        if competing:
            f = lambda: val(survx.rforest("Event(t, s) ~ a + b + c", {**frame(X), "t": t, "s": s}, ntime=None, **one).predict(frame(Z), type="cif", times=[at], cause=1))
            theirs = lambda: cr.CompetingRiskForest(1, max_depth=None, min_samples_split=20, min_samples_leaf=10, max_features=None, sampsize=1.0, random_state=1, mode="reference", n_jobs=1, splitrule="logrankCR").fit(X, t, s).predict_cif(Z, times=[at])[:, 0]
            case("rforest", f"competing: {name}", f, {"comprisk": cr and theirs}, known[2])
    X, t, s, y = make()
    d = {**frame(X), "t": t, "s": s, "e": (s > 0).astype(int), "y": y}
    base = (np.ravel(val(survx.rforest("y ~ a + b + c", d, **one).predict(frame(Z)))), np.ravel(val(survx.rforest("Event(t, e) ~ a + b + c", d, ntime=None, **one).predict(frame(Z), type="risk", times=[0.5]))),
            np.ravel(val(survx.rforest("Event(t, s) ~ a + b + c", d, ntime=None, **one).predict(frame(Z), type="cif", times=[0.5], cause=1))))
    trees("usual units", X, t, s, y, Z, 0.5, known=base)
    for k in (1e8, 1e-8):
        trees(f"times x {k:g}", X, t * k, s, y, Z, 0.5 * k, regression=False, known=(None, base[1], base[2]))
        trees(f"covariates x {k:g}", X * k, t, s, y, Z * k, 0.5, known=base)
        case("rforest", f"regression: outcome x {k:g}", lambda: val(survx.rforest("y ~ a + b + c", {**frame(X), "y": y * k}, **one).predict(frame(Z))) / k, {"scikit-learn": tr and (lambda: tr.DecisionTreeRegressor(min_samples_leaf=10, random_state=1).fit(X, y * k).predict(Z) / k)}, base[0])
    trees("covariates + 1e8", X + 1e8, t, s, y, Z + 1e8, 0.5, known=base)
    trees("times in tenths (ties)", X, np.ceil(t * 10) / 10, s, y, Z, 0.5, regression=False)
    trees("one time for all", X, np.ones(300), s, y, Z, 1.0, regression=False)
    few = np.where(np.arange(300) < 12, s, 0)
    trees("few events", X, t, few, y, Z, 0.5, regression=False)
    trees("no event", X, t, 0 * s, y, Z, 0.5, regression=False)
    trees("a cause with two events", X, t, np.where(s == 2, np.where(np.cumsum(s == 2) <= 2, 2, 0), s), y, Z, 0.5, regression=False, survival=False)
    trees("a constant covariate", np.column_stack([X[:, :2], np.ones(300)]), t, s, y, np.column_stack([Z[:, :2], np.ones(20)]), 0.5)
    trees("a covariate twice", np.column_stack([X[:, :2], X[:, 0]]), t, s, y, np.column_stack([Z[:, :2], Z[:, 0]]), 0.5)
    trees("covariates in five values", np.round(X), t, s, y, np.round(Z), 0.5)
    trees("a constant outcome", X, t, s, np.full(300, 0.1), Z, 0.5, survival=False, competing=False, known=(np.full(20, 0.1), None, None))
    trees("an outcome of 1e12 in one row", X, t, s, np.where(np.arange(300) == 7, 1e12, y), Z, 0.5, survival=False, competing=False)
    trees("fewer rows than two nodes", X[:15], t[:15], s[:15], y[:15], Z, 0.5)
    X, t, s, y = make(3000)
    trees("3000 rows, times in hundredths", X, np.round(t, 2) + 0.01, s, y, Z, 0.5)


SECTIONS = dict(cox=cox, fg=fg, csc=csc, cif_data=cif_data, parametric=parametric, binreg=binreg, pseudo=pseudo, fg_path=fg_path, model_tests=model_tests, time_effects=time_effects, adjusted_risk=adjusted_risk, separable_effects=separable_effects, term_value=term_value, model_guide=model_guide, coherent=coherent, directcif=directcif, cure=cure, intervals=intervals, frailty=frailty, collinear=collinear, curves=curves, hazard=hazard, tests=tests, scores=scores, ranking=ranking, assessment=assessment, comparison=comparison, roc=roc, forest=forest)

if __name__ == "__main__":
    names, out = sys.argv[1:], OUT
    if names == ["--list"]:
        print(*SECTIONS)
        sys.exit()
    if names == ["--report"]:
        for f in sorted(out.glob("*.json")):
            for row in json.loads(f.read_text(encoding="utf-8"))["rows"]:
                show(row)
        sys.exit()
    out.mkdir(parents=True, exist_ok=True)
    for s in names or SECTIONS:
        ROWS.clear()
        SECTIONS[s]()
        (out / f"{s}.json").write_text(json.dumps(dict(versions=versions(), rows=ROWS), indent=1), encoding="utf-8")
