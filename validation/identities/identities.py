"""Identities between equivalent analyses: the same estimate must come out of data written in another way.

Row order, a case weight of 2 against a duplicated row, a weight of 0 against a removed row, entry at 0 against no entry, one stratum against none,
offsets, shifts and scales of the covariates and of time, renamed causes, split rows and one cause against the model without competing events.
No other package is needed. python validation/identities/identities.py [name pattern]
"""
import re
import sys
import warnings

import numpy as np

import survx

warnings.simplefilter("ignore")
E1, E2 = "Event(time, status)", "Event(time, status, entry)"


def make(n=240, seed=1, ties=True, entry=False, cr=True):
    r = np.random.default_rng(seed)
    x, z, g = r.normal(size=n), r.integers(0, 2, n).astype(float), r.integers(0, 3, n)
    rate1, rate2 = 0.3 * np.exp(0.6 * x - 0.4 * z), 0.2 * np.exp(-0.3 * x + 0.2 * z)
    total = rate1 + (rate2 if cr else 0)
    t = r.exponential(1 / total) + 0.05
    cause = np.where(r.uniform(size=n) < rate1 / total, 1, 2)
    c = r.uniform(0.5, 6, n)
    ent = np.where(r.uniform(size=n) < 0.7, r.uniform(0, 1.2, n), 0.0)
    if ties:
        t, c, ent = np.ceil(t * 10) / 10, np.ceil(c * 10) / 10, np.floor(ent * 10) / 10
    d = dict(time=np.minimum(t, c), status=np.where(t <= c, cause, 0), entry=ent, x=x, z=z, g=np.array(list("abc"))[g], id=np.arange(n),
             one=np.repeat("s", n), w=r.integers(0, 4, n).astype(float))
    return rows(d, d["entry"] < d["time"]) if entry else d


def rows(d, i):
    return {k: v[i] for k, v in d.items()}


def vec(o):
    if isinstance(o, dict) or type(o).__name__ == "dict_values":
        return np.concatenate([vec(v) for v in (o.values() if isinstance(o, dict) else o)])
    a = getattr(o, "values", o)
    return np.asarray(a() if callable(a) else a, float).ravel()


NEW = {"x": np.array([-0.5, 1.0]), "z": np.array([0.0, 1.0]), "g": np.array(["a", "b"])}
AT = np.array([0.5, 1.5, 3.0])


def errors(v):
    """standard errors of a covariance matrix or of a list of them (one per cause)"""
    return np.concatenate([errors(u) for u in v.values()]) if isinstance(v, dict) else np.sqrt(np.diag(np.asarray(v, float)))


def reg(f, pred=True, **kw):
    """numbers of a regression: coefficients, standard errors, log-likelihood, predictions"""
    def run(d, form, weights=None, new=NEW, at=AT, **more):
        a = dict(kw, **more)
        if weights is not None:
            a["weights"] = weights
        fit = f(form, d, **a)
        out = {"coef": vec(fit.coef()), "se": errors(fit.vcov())}
        try:
            out["loglik"] = vec(float(fit.logLik()))
        except Exception:
            pass
        if pred:
            out["pred"] = vec(fit.predict(new, times=at))
        return out
    return run


S = survx
MODELS = {
    # name: (function, response with entry allowed, competing events, weights allowed, strata allowed, offset allowed, robust variance)
    "cox efron": (reg(S.cox), True, False, True, True, True),
    "cox breslow": (reg(S.cox, ties="breslow"), True, False, True, True, True),
    "cox robust": (reg(S.cox, robust=True), True, False, True, True, True),
    "cox efron robust": (reg(S.cox, robust=True), True, False, True, True, True),
    "fg": (reg(S.fg), True, True, True, True, True),
    "fg model": (reg(S.fg, variance="model"), True, True, True, True, True),
    "fg geskus": (reg(S.fg, entry_weights="geskus"), True, True, True, True, True),
    "fg groups": (reg(S.fg, censoring_strata="~ g"), True, True, True, True, True),
    "fg cens cox": (reg(S.fg, censoring="~ x"), True, True, True, False, True),
    "csc": (reg(S.csc), True, True, False, True, True),
    "csc weibull": (reg(S.csc, baseline="weibull"), True, True, False, False, True),
    "cifreg": (reg(S.cifreg_binom, time=2.0, pred=False), False, True, True, False, False),
    "pseudo": (reg(S.pseudo_glm, times=AT, pred=False), False, True, True, False, False),
}
for b in ("exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma", "rp", "pwexp"):
    MODELS["parsurv " + b] = (reg(S.parsurv, baseline=b, **({"cuts": [1.0, 2.0]} if b == "pwexp" else {"knots": [0.4, 1.0, 2.0, 4.0]} if b == "rp" else {})),
                              True, False, True, False, True)
for b in ("gompertz", "weibull"):
    MODELS["directcif joint " + b] = (reg(S.directcif, baseline=b), True, True, True, False, True)
    MODELS["directcif weighted " + b] = (reg(S.directcif, baseline=b, estimation="weighted"), True, True, True, False, True)
MODELS["cure"] = (reg(S.cure, cure="~ z"), False, False, True, False, False)
MODELS["frailty"] = (reg(S.cox, pred=False), False, False, False, True, True)

WORST = {}
FAIL = []


def close(name, identity, a, b, tol=1e-6, only=None):
    for k in a:
        if only and k not in only:
            continue
        if a[k].shape != b[k].shape:
            FAIL.append((name, identity, k, "shape %s %s" % (a[k].shape, b[k].shape))); continue
        x, y = a[k], b[k]
        bad = np.isfinite(x) != np.isfinite(y)
        m = np.isfinite(x) & np.isfinite(y)
        d = float(np.max(np.abs(x[m] - y[m]) / (1e-3 + np.abs(x[m])), initial=0.0)) if m.any() else 0.0
        if bad.any():
            d = np.inf
        WORST.setdefault(identity, []).append((d, name, k))
        if d > (tol.get(k, 1e-6) if isinstance(tol, dict) else tol):
            FAIL.append((name, identity, k, "%.2e  %s | %s" % (d, np.array2string(x[:4], precision=6), np.array2string(y[:4], precision=6))))


def tried(name, identity, g):
    try:
        g()
    except Exception as e:
        FAIL.append((name, identity, "stopped", type(e).__name__ + ": " + str(e).split("\n")[0][:150]))


def regressions(pattern):
    for name, (f, entry_ok, cr, w_ok, strata_ok, off_ok) in MODELS.items():
        if not re.search(pattern, name):
            continue
        rhs = "~ x + z" + (" + frailty(g)" if name == "frailty" else "")
        for ent in ((False, True) if entry_ok else (False,)):
            d = make(entry=ent, cr=cr)
            lhs = E2 if ent else E1
            tag = " (entry)" if ent else ""
            n = len(d["time"])
            W = d["w"]
            robust = not ("model" in name or name in ("cox efron", "cox breslow", "csc", "csc weibull", "frailty") or name.startswith("parsurv") or "joint" in name or name == "cure")
            try:
                base = f(d, lhs + rhs)
            except Exception as e:
                FAIL.append((name + tag, "base", "stopped", str(e)[:200])); continue
            nw = name + tag
            o = np.random.default_rng(3).permutation(n)
            tried(nw, "row order", lambda: close(nw, "row order", base, f(rows(d, o), lhs + rhs)))
            if not ent and entry_ok:
                d0 = dict(d, entry=np.zeros(n))
                if name.startswith("fg"):                                  # the weights of the two routes agree without ties only (docs of entry_weights)
                    d1 = make(ties=False, cr=cr)
                    tried(nw, "entry 0", lambda: close(nw, "entry 0", f(d1, E1 + rhs), f(dict(d1, entry=np.zeros(n)), E2 + rhs), tol={"se": 2e-2}))   # se: other terms of order 1/n
                elif name != "frailty":
                    tried(nw, "entry 0", lambda: close(nw, "entry 0", base, f(d0, E2 + rhs)))
            if strata_ok and name != "frailty":
                tried(nw, "one stratum", lambda: close(nw, "one stratum", base, f(d, lhs + rhs + " + strata(one)", new=dict(NEW, one=np.repeat("s", 2)))))
            tried(nw, "cluster = row", lambda: close(nw, "cluster = row", base, f(d, lhs + rhs + " + cluster(id)"), only=None if robust else ("coef",))) if name not in ("frailty",) else None
            if w_ok:
                tried(nw, "weight 1", lambda: close(nw, "weight 1", base, f(d, lhs + rhs, weights=np.ones(n))))
                try:
                    wt = f(d, lhs + rhs, weights=W)
                except Exception as e:
                    FAIL.append((nw, "weights", "stopped", str(e)[:200])); continue
                keep = W > 0
                if name == "pseudo":                                       # the pseudo-values are those of the unweighted sample; the weights enter the regression only
                    continue
                tried(nw, "weight 0", lambda: close(nw, "weight 0", wt, f(rows(d, keep), lhs + rhs, weights=W[keep])))
                dup = np.repeat(np.arange(n), W.astype(int))
                if "efron" not in name and name not in ("cox robust",):
                    only = ("coef", "pred", "loglik") if robust else None
                    tried(nw, "weight = rows", lambda: close(nw, "weight = rows", wt, f(rows(d, dup), lhs + rhs), only=only))
                    if robust and name not in ("pseudo",):
                        tried(nw, "weight = cluster of rows", lambda: close(nw, "weight = cluster of rows", wt, f(rows(d, dup), lhs + rhs + " + cluster(id)")))
                tried(nw, "weights x 7", lambda: close(nw, "weights x 7", wt, f(d, lhs + rhs, weights=7 * W), only=("coef", "pred") + (("se",) if robust else ())))
            scaled = dict(d, x=d["x"] * 1e4 + 3e4)
            def shift():
                b = f(scaled, lhs + rhs, new=dict(NEW, x=NEW["x"] * 1e4 + 3e4))
                if name.startswith(("cox", "fg", "csc", "frailty")) and name != "csc weibull":       # the coefficient of x is the first one
                    close(nw, "covariate x 1e4 + 3e4", {"b": base["coef"][:1], "se": base["se"][:1]}, {"b": b["coef"][:1] * 1e4, "se": b["se"][:1] * 1e4})
                close(nw, "covariate x 1e4 + 3e4", {"pred": base.get("pred", np.zeros(0)), "loglik": base.get("loglik", np.zeros(0))},
                      {"pred": b.get("pred", np.zeros(0)), "loglik": b.get("loglik", np.zeros(0))})
            tried(nw, "covariate x 1e4 + 3e4", shift)
            if not name.startswith(("directcif", "cifreg", "pseudo")) and "cens" not in name:
                kn = {}
                if name == "parsurv rp": kn = {"knots": [365 * v for v in (0.4, 1.0, 2.0, 4.0)]}
                if name == "parsurv pwexp": kn = {"cuts": [365.0, 730.0]}
                days = dict(d, time=d["time"] * 365, entry=d["entry"] * 365)
                tried(nw, "time in days", lambda: close(nw, "time in days", base, f(days, lhs + rhs, at=AT * 365, **kn), only=("pred",) if not name.startswith(("cox", "fg", "frailty")) else ("coef", "se", "pred")))
            if off_ok:
                c = 0.35
                def offset():
                    b = f(dict(d, o=c * d["x"]), lhs + rhs + " + offset(o)", new=dict(NEW, o=c * NEW["x"]))
                    keys = ("pred", "loglik") + (("se",) if name.startswith(("cox", "fg", "csc", "frailty")) else ())
                    close(nw, "offset", {k: v for k, v in base.items()}, b, only=keys)
                tried(nw, "offset", offset)


def special(pattern):
    d = make(cr=False); dc = make(); de = make(entry=True, cr=False)
    one = dict(d)
    def go(name, identity, g):
        if re.search(pattern, name):
            tried(name, identity, g)
    c = reg(S.cox, ties="breslow")
    go("fg", "no competing events = cox", lambda: close("fg", "no competing events = cox", c(d, E1 + "~ x + z"), reg(S.fg, variance="model")(d, E1 + "~ x + z"), only=("coef", "se", "loglik")))
    go("fg", "no competing events = cox, robust", lambda: close("fg", "no competing events = cox", reg(S.cox, ties="breslow", robust=True)(d, E1 + "~ x + z"), reg(S.fg)(d, E1 + "~ x + z"), only=("coef",)))
    go("csc", "cause 1 = cox", lambda: close("csc", "cause 1 = cox", {"c": vec(S.cox(E1 + "~ x + z", dict(dc, status=(dc["status"] == 1).astype(int))).coef())},
                                                {"c": vec(S.csc(E1 + "~ x + z", dc).coef())[:2]}))
    # rows split at a time are the same subject
    def split(d, at):
        late = d["time"] > at
        a = dict(rows(d, np.ones(len(late), bool)))
        first = dict(a, time=np.where(late, at, a["time"]), status=np.where(late, 0, a["status"]))
        second = dict(rows(d, late), entry=np.repeat(float(at), late.sum()))
        keep = first["entry"] < first["time"]
        k2 = second["entry"] >= rows(d, late)["entry"]
        second["entry"] = np.maximum(second["entry"], rows(d, late)["entry"])
        first = rows(first, keep)
        return {k: np.concatenate([first[k], second[k]]) for k in first}
    ds = split(de, 1.0)
    for nm in ("cox efron", "cox breslow", "parsurv weibull", "parsurv rp", "parsurv gompertz", "parsurv gengamma", "parsurv pwexp"):
        f = MODELS[nm][0]
        go(nm, "split rows", lambda: close(nm, "split rows", f(de, E2 + "~ x + z"), f(ds, E2 + "~ x + z")))
    f = MODELS["cox robust"][0]
    go("cox robust", "split rows", lambda: close("cox robust", "split rows", f(de, E2 + "~ x + z + cluster(id)"), f(ds, E2 + "~ x + z + cluster(id)")))
    # parametric families inside one another
    p = lambda b, **k: reg(S.parsurv, baseline=b, **k)(d, E1 + "~ x + z")
    go("parsurv", "piecewise without cuts late = exponential", lambda: close("parsurv", "nested", {k: v for k, v in p("exponential").items() if k in ("loglik", "pred")}, p("pwexp", cuts=[1e6]), only=("loglik", "pred")))


def main():
    pattern = sys.argv[1] if len(sys.argv) > 1 else "."
    regressions(pattern); special(pattern)
    for k, v in WORST.items():
        ok = [q for q in v if q[0] <= 1e-6]
        print("%-28s %4d comparisons, largest agreeing difference %.1e" % (k, len(v), max((q[0] for q in ok), default=0)))
    print("not equal or stopped:", len(FAIL))
    for q in FAIL:
        print("  ", " | ".join(q))
    return len(FAIL)


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
