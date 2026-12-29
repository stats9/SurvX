"""Identities of the functions other than the regressions: every numeric field of a result must come out of data written in another way.

Row order, time in days (each field unchanged or multiplied by a whole power of 365), the marker shifted and rescaled, weights of 0 against removed rows, weights of 2
or 3 against repeated rows (point estimates) and weights multiplied by 7. python validation/identities/functions.py [name pattern]
"""
import re
import sys
import warnings

import numpy as np

import survx as S
from identities import make, rows

warnings.simplefilter("ignore")
E1, E2 = "Event(time, status)", "Event(time, status, entry)"
K = 365.0


def flat(o, p="", out=None, depth=0):
    """the numeric fields of any result, by name"""
    out = {} if out is None else out
    if depth > 7 or isinstance(o, (str, bytes, bool)) or o is None:
        return out
    if isinstance(o, np.ndarray):
        if o.dtype.kind in "fiu":
            out[p] = o.astype(float).ravel()
        elif o.dtype.kind == "O":
            for i, v in enumerate(o.ravel()[:50]):
                flat(v, p + "/%d" % i, out, depth + 1)
    elif isinstance(o, (float, int, np.floating, np.integer)):
        out[p] = np.array([float(o)])
    elif hasattr(o, "columns"):
        for c in o.columns:
            flat(np.asarray(o[c]), p + "/" + str(c), out, depth + 1)
    elif isinstance(o, dict):
        for k, v in o.items():
            flat(v, p + "/" + str(k), out, depth + 1)
    elif type(o).__name__ == "RList" and hasattr(o, "names"):
        for i, (k, v) in enumerate(zip(o.names or range(len(o)), o)):
            flat(v, p + "/" + str(k or i), out, depth + 1)
    elif isinstance(o, (list, tuple)):
        for i, v in enumerate(o):
            flat(v, p + "/%d" % i, out, depth + 1)
    elif hasattr(o, "__dict__"):
        for k, v in vars(o).items():
            if k not in ("data", "call", "model", "formula", "frame", "terms"):
                flat(v, p + "/" + k, out, depth + 1)
    return out


T = [0.55, 1.55, 3.05]
risk = lambda d: 1 / (1 + np.exp(-d["m"]))
two = lambda d: np.where(d["g"] == "a", "a", "b")
F = {
    # name: (call(d, k, w), competing events, entry, weights); k the unit of time, w the case weights
    "km": (lambda d, k, w: S.km(E1 + " ~ g", d), False, False, False),
    "aj": (lambda d, k, w: S.aj(E1 + " ~ g", d), True, False, False),
    "aj entry": (lambda d, k, w: S.aj(E2 + " ~ g", d), True, True, False),
    "logrank": (lambda d, k, w: S.logrank_test(d["time"], d["status"], d["g"], rho=0.5), False, False, False),
    "gray": (lambda d, k, w: S.gray_test(d["time"], d["status"], d["g"]), True, False, False),
    "pepe_mori": (lambda d, k, w: S.pepe_mori_test(d["time"], d["status"], two(d)), True, False, False),
    "fixed_time": (lambda d, k, w: S.fixed_time_test(d["time"], d["status"], d["g"], 2.05 * k), True, False, False),
    "rmtl": (lambda d, k, w: S.rmtl(E1 + " ~ g", d, 3.05 * k), True, False, False),
    "rmtl entry": (lambda d, k, w: S.rmtl(E2 + " ~ g", d, 3.05 * k), True, True, False),
    "rmtl_test": (lambda d, k, w: S.rmtl_test(E1 + " ~ g", dict(d, g=two(d)), 3.05 * k), True, False, False),
    "hazard_np": (lambda d, k, w: S.hazard_np(E1 + " ~ 1", d), False, False, False),
    "cindex": (lambda d, k, w: S.cindex(d["m"], d["time"], d["status"], weights=w), True, False, True),
    "cindex uno": (lambda d, k, w: S.cindex(d["m"], d["time"], d["status"], method="uno", tau=3.05 * k, weights=w), True, False, True),
    "auc_t": (lambda d, k, w: S.auc_t(d["time"], d["status"], risk(d), 1.55 * k, se=True, weights=w), True, False, True),
    "brier": (lambda d, k, w: S.brier_score(d["time"], d["status"], risk(d), 1.55 * k, se=True, weights=w), True, False, True),
    "calibration": (lambda d, k, w: S.calibration(d["time"], d["status"], risk(d), 1.55 * k, weights=w), True, False, True),
    "dca": (lambda d, k, w: S.decision_curve(risk(d), d["time"], d["status"], t=1.55 * k, weights=w), True, False, True),
    "ph_test": (lambda d, k, w: S.ph_test(S.cox(E1 + " ~ m + z", d, weights=w, ties="breslow")), False, False, True),
    "ph_test entry": (lambda d, k, w: S.ph_test(S.cox(E2 + " ~ m + z", d, weights=w, ties="breslow")), False, True, True),
    "cum_resid": (lambda d, k, w: S.cum_resid_test(S.directcif(E1 + " ~ m + z", d, baseline="gompertz", estimation="weighted"), rng=1, B=100), True, False, False),
    "time_effects": (lambda d, k, w: S.time_effects(S.cox(E1 + " ~ m + z", d), forms=["constant", "log"]), False, False, False),
    "tt_effect": (lambda d, k, w: S.tt_effect(S.cox(E1 + " ~ tt(m) + z", d, tt=lambda t: np.log(t / k))), False, False, False),
    "assess cox": (lambda d, k, w: S.assess(S.cox(E1 + " ~ m + z", d, weights=w, ties="breslow"), times=[t * k for t in T], weights=w), False, False, True),
    "assess csc": (lambda d, k, w: S.assess(S.csc(E1 + " ~ m + z", d), times=[t * k for t in T]), True, False, False),
    "assess fg": (lambda d, k, w: S.assess(S.fg(E1 + " ~ m + z", d, weights=w), times=[t * k for t in T], weights=w), True, False, True),
    "adjusted gformula": (lambda d, k, w: S.adjusted_risk(S.csc(E1 + " ~ z + m", d), d, "z", times=[t * k for t in T], B=0), True, False, False),
    "adjusted aiptw": (lambda d, k, w: S.adjusted_risk(S.csc(E1 + " ~ z + m", d), d, "z", times=[t * k for t in T], method="aiptw", ps_formula="z ~ m", B=0), True, False, False),
    "landmark": (lambda d, k, w: S.landmark(E1 + " ~ z", d, [0.55 * k, 1.05 * k], horizon=1.5 * k), True, False, False),
    "forest": (lambda d, k, w: S.rforest(E1 + " ~ m + z + g", d, ntree=30, rng=1, nsplit=0, weights=w), True, False, False),
}
for q, kw in dict(cumulative={}, incident={"definition": "incident"}, cox={"estimator": "cox"}).items():
    F["roc " + q] = ((lambda kw: lambda d, k, w: S.roc_curve(d["m"], d["time"], d["status"], times=[t * k for t in T], weights=w, **kw))(kw), q != "cox", False, True)
for e, span in (("cox", None), ("schoenfeld", 0.3), ("local", 0.3)):
    F["roc incident " + e] = ((lambda e, span: lambda d, k, w: S.roc_curve(d["m"], d["time"], d["status"], times=[t * k for t in T], definition="incident", estimator=e, span=span))(e, span), False, False, False)

# differences with a known cause: (name, identity, field, cause)
EXPECTED = [
    (".", "weight 0|weights x 7|weight = rows", r"ici$|e50$|e90$|smooth/", "smooth calibration curve: the penalty is chosen on frequency weights, the knots at quantiles of the rows"),
    (".", "weight = rows", r"calib_error|/error$|/observed$|/oe$|/_cols/(mean|pred)", "calibration groups: a repeated row may lie on both sides of a limit, a weight does not"),
    (".", "weight 0", r"(se|lower|upper|values|/cov|/p)$", "divisor n - 1 of the variance of the influence functions counts the rows"),
    ("auc_t|brier", "weight = rows", "values", "a weight is one subject, repeated rows are several"),
    ("ph_test", "weights x 7", r"chisq$|/p$", "the statistic is that of the repeated data"),
    ("ph_test", "weight = rows", r"chisq$|/p$", "transform km: the time scale is the unweighted Kaplan-Meier estimate, as in survival::cox.zph"),
    ("roc incident|roc cox", "weight = rows", ".", "Efron ties in the model of the marker"),
    ("assess", "weight = rows", "/groups$", "at least 20 rows per calibration group"),
    ("assess", "weight = rows", "/censoring/check/", "a column that is unique per row is left out of the check of the censoring; in repeated rows it is not unique"),
    ("cum_resid", "marker|time", "/sd/|/observed|/simulated", "raw process of a parameter that is not a covariate effect; the statistics and p-values are equal"),
    ("landmark", "row order", r"/time$|/status$", "data of the rows"),
    ("forest", "time in days", r"/Y$", "data of the rows"),
    ("time_effects", "time in days", r"/times$", "round numbers chosen for display"),
    ("time_effects", "marker x 1e6", r"final/lr$", "zero"),
]
OK, BAD = {}, []


DATA = r"/X$|/_data/|/_frame/|/y$|/y/|counts/|/pairs$|log_hr|/hr|effects/|curve/|rows/|/hr"


def compare(name, identity, a, b, units=False, sort=None, skip=None, tol=1e-6):
    a, b = flat(a), flat(b)
    seen = 0
    for k, x in a.items():
        if re.search(DATA if identity != "row order" else r"/y$|/y/", k) or (skip and re.search(skip, k)):
            continue
        if k not in b or b[k].shape != x.shape:
            if not skip:
                BAD.append((name, identity, k, "shape or absent"))
            continue
        y = b[k]
        if sort and x.size % sort == 0 and x.size:
            x, y = np.sort(x), np.sort(y)
        if (np.isfinite(x) != np.isfinite(y)).any():
            BAD.append((name, identity, k, "finite and not finite")); continue
        m = np.isfinite(x)
        if not m.any():
            continue
        x, y = x[m], y[m]
        scale = max(1e-8, 1e-6 * np.abs(x).max())
        d = min(np.max(np.abs(x - y / K ** p) / (scale + np.abs(x))) for p in ((0, 1, 2, -1, -2) if units else (0,)))
        seen += 1
        if d > tol:
            j = np.argmax(np.abs(x - y))
            BAD.append((name, identity, k, "%.1e  %.8g | %.8g" % (d, x[j], y[j])))
        else:
            OK[identity] = max(OK.get(identity, 0.0), d)
    return seen


def run(name, call, cr, entry, weighted):
    d = make(n=200, entry=entry, cr=cr); d["m"] = d["x"]
    n = len(d["time"])

    def step(identity, g):
        try:
            g()
        except Exception as e:
            BAD.append((name, identity, "stopped", type(e).__name__ + ": " + str(e).split("\n")[0][:140]))
    try:
        base = call(d, 1.0, None)
    except Exception as e:
        BAD.append((name, "base", "stopped", str(e)[:200])); return
    o = np.random.default_rng(3).permutation(n)
    if name not in ("forest", "cum_resid"):                                  # the draws belong to the rows
        step("row order", lambda: compare(name, "row order", base, call(rows(d, o), 1.0, None), sort=n))
    days = dict(d, time=d["time"] * K, entry=d["entry"] * K)
    step("time in days", lambda: compare(name, "time in days", base, call(days, K, None), units=True, skip="coef|loglik|aic|bic|deviance|hess|vcov|score"))
    if not name.startswith(("adjusted", "calibration", "dca", "brier", "auc_t")):
        for lab, u, v in (("marker + 1e5", 1.0, 1e5), ("marker x 1e6", 1e6, 0.0), ("marker x 1e-6", 1e-6, 0.0)):
            step(lab, lambda: compare(name, lab, base, call(dict(d, m=d["x"] * u + v), 1.0, None), skip="coef|vcov|cut|marker|thresh|hess|var|se$|mean|center|scale|lp|score|gamma|est$|lower|upper|resid|theta|beta"))
    if weighted:
        W = d["w"]
        keep = W > 0
        step("weight 0", lambda: compare(name, "weight 0", call(rows(d, keep), 1.0, W[keep]), call(d, 1.0, W), skip="weights$|/time$|/status$|/m$|/n$|/n_|risk$"))
        step("weights x 7", lambda: compare(name, "weights x 7", call(d, 1.0, W), call(d, 1.0, 7 * W), skip="weights$|loglik|vcov|/n|risk$|events|aic|bic|score|hess"))
        dup = np.repeat(np.arange(n), W.astype(int))
        step("weight = rows", lambda: compare(name, "weight = rows", call(d, 1.0, W), call(rows(d, dup), 1.0, None), skip="se$|_se|vcov|var|lower|upper|/p|stat|weights$|/n|risk$|events|time$|status$|/m$|influence"))


def main():
    pattern = sys.argv[1] if len(sys.argv) > 1 else "."
    for name, a in F.items():
        if re.search(pattern, name):
            run(name, *a)
    for k, v in OK.items():
        print("%-16s largest agreeing difference %.1e" % (k, v))
    known = [q for q in BAD if any(re.search(a, q[0]) and re.search(b, q[1]) and re.search(c, q[2]) and "finite and not" not in q[3] for a, b, c, _ in EXPECTED)]
    BAD[:] = [q for q in BAD if q not in known]
    print("different for a known cause:", len(known))
    print("not equal or stopped:", len(BAD))
    for q in BAD:
        print("  ", " | ".join(q))
    return len(BAD)


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
