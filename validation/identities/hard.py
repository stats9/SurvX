"""Hard data: every model on data with ties, few events, heavy censoring, extreme scales, nearly collinear or separated covariates, outliers and late entry.

A result is accepted when it is finite, or when the function warns, prints that the fit is not reliable, or stops with a message of the package. A value that is not finite without a warning, or an
internal error, is reported. python validation/identities/hard.py [name pattern] [-v]
"""
import re
import sys
import warnings

import numpy as np

import survx as S
from functions import T, flat, risk, two
from identities import E1, E2, errors, make, rows, vec


def cases(entry, cr):
    b = lambda **k: make(n=k.pop("n", 200), entry=entry, cr=cr, **k)
    r = np.random.default_rng(9)
    out = {}
    d = b(); out["three times"] = rows(dict(d, time=np.clip(np.ceil(d["time"]), 1, 3), entry=np.minimum(d["entry"], 0.5)), slice(None))
    d = b(); s = d["status"].copy(); i = np.flatnonzero(s == 1)[3:]; s[i] = 0; out["three events"] = dict(d, status=s)
    d = b(); s = d["status"].copy(); i = np.flatnonzero(s == 1)[1:]; s[i] = 0; out["one event"] = dict(d, status=s)
    d = b(n=2000); s = np.where(r.uniform(size=len(d["time"])) < 0.97, 0, d["status"]); out["97% censored"] = dict(d, status=s)
    d = b(); out["no censoring"] = dict(d, status=np.where(d["status"] == 0, 1, d["status"]))
    d = b(); out["last is event"] = dict(d, status=np.where(d["time"] >= np.sort(d["time"])[-3], 1, d["status"]))
    d = b(); out["time x 1e-8"] = dict(d, time=d["time"] * 1e-8, entry=d["entry"] * 1e-8)
    d = b(); out["time x 1e8"] = dict(d, time=d["time"] * 1e8, entry=d["entry"] * 1e8)
    d = b(); out["x x 1e-8"] = dict(d, x=d["x"] * 1e-8)
    d = b(); out["x x 1e8"] = dict(d, x=d["x"] * 1e8)
    d = b(); out["nearly collinear"] = dict(d, z=d["x"] + 1e-5 * r.normal(size=len(d["x"])))
    d = b(); s = np.where((d["z"] == 1) & (d["status"] == 1), 0, d["status"]); out["group without events"] = dict(d, status=s)
    d = b(); o = np.argsort(np.argsort(d["time"])); out["perfect order"] = dict(d, x=-o.astype(float))
    d = b(); x = d["x"].copy(); x[0] = 60; out["outlier 60"] = dict(d, x=x)
    d = b(); x = d["x"].copy(); x[np.argmax(d["time"])] = 1000; out["outlier 1000 last"] = dict(d, x=x)
    if entry:
        d = b(); out["nobody at risk early"] = dict(d, entry=np.where(d["time"] > 0.6, np.maximum(d["entry"], 0.5), d["entry"]))
        d = b(); e = d["entry"].copy(); e[:] = np.maximum(d["time"] - 0.1, 0); out["short intervals"] = dict(d, entry=e)
    out["small"] = b(n=16)
    return out


def fit(f, pred=True, **kw):
    def run(d, form, at):
        m = f(form, d, **kw)
        out = {"coef": vec(m.coef()), "se": errors(m.vcov()), "loglik": vec(float(m.logLik())) if hasattr(m, "logLik") and f not in (S.csc, S.pseudo_glm, S.cifreg_binom) else np.zeros(1)}
        said = repr(m)
        out["said"] = "NOTE: the search ended" in said or "WARNING:" in said
        if pred:
            out["pred"] = vec(m.predict({"x": d["x"][:3], "z": d["z"][:3]}, times=at))
            if ((out["pred"] < -1e-9) | (out["pred"] > 1 + 1e-9)).any() :
                out["pred outside 0-1"] = np.array([np.nan])
        return out
    return run


M = {
    "cox efron": (fit(S.cox, pred=False), True, False), "cox breslow robust": (fit(S.cox, pred=False, ties="breslow", robust=True), True, False),
    "fg": (fit(S.fg), True, True), "fg cens cox": (fit(S.fg, censoring="~ x"), True, True), "fg groups": (fit(S.fg, censoring_strata="~ g"), True, True),
    "fg geskus": (fit(S.fg, entry_weights="geskus"), True, True), "csc": (fit(S.csc), True, True), "csc weibull": (fit(S.csc, baseline="weibull"), True, True),
    "pseudo": (fit(S.pseudo_glm, pred=False, times=None), False, True), "cifreg": (fit(S.cifreg_binom, pred=False, time=None), False, True),
    "cure": (fit(S.cure, cure="~ z"), False, False),
}
for b in ("exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma", "rp"):
    M["parsurv " + b] = (fit(S.parsurv, baseline=b), True, False)
for b in ("gompertz", "weibull"):
    for e in ("joint", "weighted"):
        M["directcif %s %s" % (e, b)] = (fit(S.directcif, baseline=b, estimation=e), True, True)
g = lambda f: lambda d, form, at: flat(f(d, at))
M.update({
    "km": (g(lambda d, at: S.km(E1 + "~ g", d)), False, False), "aj": (g(lambda d, at: S.aj(E1 + "~ g", d)), False, True),
    "gray": (g(lambda d, at: S.gray_test(d["time"], d["status"], d["g"])), False, True),
    "rmtl": (g(lambda d, at: S.rmtl(E1 + "~ g", d, at[1])), False, True),
    "cindex": (g(lambda d, at: S.cindex(d["x"], d["time"], d["status"])), False, True),
    "auc": (g(lambda d, at: S.auc_t(d["time"], d["status"], risk(dict(m=np.clip(d["x"], -30, 30))), at[1], se=True)), False, True),
    "brier": (g(lambda d, at: S.brier_score(d["time"], d["status"], risk(dict(m=np.clip(d["x"], -30, 30))), at[1], se=True)), False, True),
    "ph_test": (g(lambda d, at: S.ph_test(S.cox(E1 + "~ x + z", d))), False, False),
    "time_effects": (g(lambda d, at: S.time_effects(S.cox(E1 + "~ x + z", d), forms=["constant", "log"]).table), False, False),
    "assess": (g(lambda d, at: S.assess(S.cox(E1 + "~ x + z", d), times=at).table), False, False),
    "forest": (g(lambda d, at: S.rforest(E1 + "~ x + z + g", d, ntree=20, rng=1).predict(d, times=at)), False, True),
    "frailty": (lambda d, form, at: fit(S.cox, pred=False)(d, form + " + frailty(g)", at), False, False),
})


def main():
    a = [q for q in sys.argv[1:] if q != "-v"]
    pattern, verbose, bad, count = (a + ["."])[0], "-v" in sys.argv, 0, dict(finite=0, warned=0, stopped=0)
    for name, (f, entry, cr) in M.items():
        if not re.search(pattern, name):
            continue
        for ent in ((False, True) if entry else (False,)):
            for lab, d in cases(ent, cr).items():
                ev = np.sort(d["time"][d["status"] > 0])
                at = np.unique(ev[[len(ev) // 4, len(ev) // 2, 3 * len(ev) // 4]]) if len(ev) else np.array([1.0])
                if len(at) < 2:
                    at = np.append(at, at[-1] * 1.01)
                with warnings.catch_warnings(record=True) as w:
                    warnings.simplefilter("always")
                    try:
                        ff = f
                        if name in ("pseudo", "cifreg"):
                            ff = fit(S.pseudo_glm, pred=False, times=at) if name == "pseudo" else fit(S.cifreg_binom, pred=False, time=float(at[1]))
                        o = ff(d, (E2 if ent else E1) + " ~ x + z", at)
                        said = o.pop("said", False)
                        nf = [k for k, v in o.items() if not np.isfinite(v).all()] if "coef" in o else []
                        if "se" in o and (o["se"] > 1e4 * np.maximum(1, np.abs(o["coef"]))).any() and lab != "x x 1e-8" and not said:
                            nf.append("se without meaning")
                        own = [q for q in w if q.category.__name__ != "RuntimeWarning"]
                        np_w = [q for q in w if q.category.__name__ == "RuntimeWarning"]
                        res = "warned" if own or said else "finite"
                        text = "" if not own else str(own[0].message)[:170].replace("\n", " ")
                        fail = (bool(nf) and not own and not said) or bool(np_w)
                        extra = (" NOT FINITE: " + ",".join(nf) if nf else "") + (" NUMPY: " + str(np_w[0].message)[:60] if np_w else "")
                        big = "" if "se" not in o or not np.isfinite(o["se"]).all() else " max |b| %.3g se %.3g" % (np.abs(o["coef"]).max(initial=0), o["se"].max(initial=0))
                    except Exception as e:
                        res, extra, big = "stopped", "", ""
                        text = type(e).__name__ + ": " + str(e)[:170].replace("\n", " ")
                        fail = type(e).__module__.split(".")[0] != "survx" or "code" in str(e)
                count[res] += 1; bad += fail
                if fail or verbose:
                    print("%s %-26s %-22s %s%s%s %s" % ("BAD " if fail else "    ", name + (" (entry)" if ent else ""), lab, res, extra, big, text))
    print(count, "to be examined:", bad)
    return bad


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
