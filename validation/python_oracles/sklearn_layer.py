"""The estimators of survx.sklearn beside those of scikit-survival, lifelines and comprisk: agreement, hard data and time (about one minute).

    PYTHONPATH="build/python;<folder with the packages>" python validation/python_oracles/sklearn_layer.py
"""
import time
import warnings

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, WeibullAFTFitter
from sklearn.model_selection import KFold, cross_val_score
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.metrics import brier_score as sk_brier
from sksurv.metrics import concordance_index_censored, concordance_index_ipcw, integrated_brier_score
from sksurv.util import Surv

from survx import sklearn as sx

try:
    import comprisk
except ImportError:
    comprisk = None
warnings.simplefilter("ignore")


def data(n, p, seed, ties=False, scale=1.0):
    r = np.random.default_rng(seed)
    X = r.normal(size=(n, p))
    a, b, c = r.exponential(np.exp(-0.6 * X[:, 0] + 0.3 * X[:, 1])), r.exponential(1.5, n), r.uniform(0, 4, n)
    t = np.minimum(np.minimum(a, b), c)
    s = np.where(t == c, 0, np.where(t == a, 1, 2))
    if ties:
        t = np.ceil(t * 8) / 8
    X[:, 0] *= scale
    return X, t, s


def best(f, k=3):
    out = []
    for _ in range(k):
        start = time.perf_counter()
        v = f()
        out.append(time.perf_counter() - start)
    return min(out), v


def gap(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.abs(a - b).max(), np.abs(a - b).max() / max(np.abs(b).max(), 1e-300)


def by_hand(X, t, e, times):
    """The definitions of scikit-survival with tied times: the Breslow baseline also beside Efron coefficients, and weights 1/G(T) in place of 1/G(T-)."""
    y, ys = sx.make_outcome(t, e), Surv.from_arrays(e, t)
    efron = CoxPHSurvivalAnalysis(ties="efron", tol=1e-12, n_iter=200).fit(X, ys)
    w = np.exp(X @ efron.coef_)
    H = np.array([sum((e & (t == u)).sum() / w[t >= u].sum() for u in np.unique(t[e]) if u <= q) for q in times])
    line("by hand: Efron coefficients with Breslow baseline, scikit-survival", np.exp(-np.outer(w, H)), np.array([f(times) for f in efron.predict_survival_function(X)]))
    fit = sx.CoxSurvival(ties="breslow").fit(X, y)
    S, r, g, at, before = fit.predict_survival(X, times), fit.predict(X), 1.0, {}, {}
    for u in np.unique(t):                                                    # Kaplan-Meier estimate of the censoring, events before censorings at the same time
        before[u], left = g, (t >= u).sum() - (e & (t == u)).sum()
        g *= 1 - ((t == u) & ~e).sum() / left if left else 1
        at[u] = g
    for name, G, their, last in (("G(T), scikit-survival", at, sk_brier(ys, ys, S, times)[1], t < times[-1]),
                                 ("G(T-), survx", before, [-sx.brier_scorer(q)(fit, X, y) for q in times], t <= times[-1])):
        weight = np.array([1 / G[u] if G[u] > 0 else 0 for u in t])
        line(f"by hand: Brier score, {name}", [np.mean(np.where((t <= q) & e, S[:, j] ** 2 * weight, 0) + np.where(t > q, (1 - S[:, j]) ** 2 / at[q], 0)) for j, q in enumerate(times)], their)
        won = pairs = 0.0
        for i in np.flatnonzero(e & last):
            other = r[(t > t[i]) | ((t == t[i]) & ~e)]
            won, pairs = won + weight[i] ** 2 * ((r[i] > other).sum() + 0.5 * (r[i] == other).sum()), pairs + weight[i] ** 2 * len(other)
        value = concordance_index_ipcw(ys, ys, r, tau=times[-1])[0] if G is at else sx.concordance_scorer("uno", tau=times[-1])(fit, X, y)
        line(f"by hand: Uno's index, {name}", won / pairs, value)


def line(what, a, b):
    d, r = gap(a, b)
    print(f"  {what:68s} max |difference| {d:.1e}, relative {r:.1e}")


print("Agreement (n = 1500, 5 covariates)")
for ties in (False, True):
    X, t, s = data(1500, 5, 1, ties)
    y, ys, k = sx.make_outcome(t, s == 1), Surv.from_arrays(s == 1, t), "ties" if ties else "no ties"
    times = np.quantile(t[s == 1], [0.2, 0.4, 0.6, 0.8])
    for method in ("breslow", "efron"):
        a, b = sx.CoxSurvival(ties=method).fit(X, y), CoxPHSurvivalAnalysis(ties=method, tol=1e-12, n_iter=200).fit(X, ys)
        line(f"Cox {method}, {k}: coefficients, scikit-survival", a.coef_, b.coef_)
        line(f"Cox {method}, {k}: survival, scikit-survival", a.predict_survival(X, times), np.array([f(times) for f in b.predict_survival_function(X)]))
    a = sx.CoxSurvival(ties="breslow").fit(X, y)
    line(f"concordance, {k}, scikit-survival", a.score(X, y), concordance_index_censored(s == 1, t, a.predict(X))[0])
    line(f"concordance (Uno), {k}, scikit-survival", sx.concordance_scorer("uno", tau=times[-1])(a, X, y), concordance_index_ipcw(ys, ys, a.predict(X), tau=times[-1])[0])
    S = a.predict_survival(X, times)
    line(f"Brier score, {k}, scikit-survival", [-sx.brier_scorer(u)(a, X, y) for u in times], sk_brier(ys, ys, S, times)[1])
    line(f"integrated Brier score, {k}, scikit-survival", -sx.integrated_brier_scorer(times)(a, X, y), integrated_brier_score(ys, ys, S, times))
    d = pd.DataFrame(X, columns=list("abcde")).assign(time=t, event=(s == 1).astype(int))
    w = WeibullAFTFitter().fit(d, "time", "event")
    line(f"Weibull survival, {k}, lifelines", sx.ParametricSurvival().fit(X, y).predict_survival(X, times), w.predict_survival_function(d, times=times).T)
    if ties:
        by_hand(X, t, s == 1, times)
    if comprisk:
        yc = sx.make_outcome(t, s)
        for name, A, B in (("Fine-Gray", sx.FineGraySurvival(), comprisk.FineGrayRegression()), ("cause-specific Cox (Breslow)", sx.CauseSpecificSurvival(ties="breslow"), comprisk.CauseSpecificCox())):
            try:
                A, B = A.fit(X, yc), B.fit(X, yc)
                line(f"{name}, {k}: coefficients, comprisk", A.coef_, B.coef_)
                if hasattr(B, "predict_cumulative_incidence"):
                    line(f"{name}, {k}: incidence, comprisk", A.predict_cumulative_incidence(X, times), B.predict_cumulative_incidence(X, times))
                line(f"{name}, {k}: score(), comprisk", A.score(X, yc), B.score(X, y=yc))
            except Exception as e:
                print(f"  {name}, {k}: comprisk: {type(e).__name__}: {str(e)[:150]}")

print("Hard data: coefficients or message")
r = np.random.default_rng(2)
X, t, s = data(400, 3, 4)
hard = {"covariate times 1e6": (X * [1e6, 1, 1], s == 1), "covariate plus 1e6": (X + [1e6, 0, 0], s == 1), "nearly collinear (1e-6)": (np.c_[X[:, :2], X[:, 0] + 1e-6 * r.normal(size=400)], s == 1),
        "collinear": (np.c_[X[:, :2], X[:, 0] + X[:, 1]], s == 1), "constant column": (np.c_[X[:, :2], np.ones(400)], s == 1), "separated": (np.c_[X[:, :2], (s == 1).astype(float)], s == 1),
        "5 events": (X, (s == 1) & (np.cumsum(s == 1) <= 5))}
for name, (Z, e) in hard.items():
    print(f"  {name}")
    for who, est, y in (("survx", sx.CoxSurvival(ties="breslow"), sx.make_outcome(t, e)), ("scikit-survival", CoxPHSurvivalAnalysis(), Surv.from_arrays(e, t))):
        try:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                b = est.fit(Z, y).coef_
            print(f"    {who:16s} {np.array2string(b, precision=5)}{'  warning: ' + str(w[0].message)[:110] if w else ''}")
        except Exception as x:
            print(f"    {who:16s} {type(x).__name__}: {str(x)[:140]}")
    try:
        d = pd.DataFrame(Z, columns=list("abc")).assign(t=t, e=e.astype(int))
        print(f"    {'lifelines':16s} {np.array2string(CoxPHFitter().fit(d, 't', 'e').params_.to_numpy(), precision=5)}")
    except Exception as x:
        print(f"    {'lifelines':16s} {type(x).__name__}: {str(x)[:140]}")

print("Seconds, best of 3")
for n in (500, 2000, 8000):
    X, t, s = data(n, 10, 7)
    y, ys, yc = sx.make_outcome(t, s == 1), Surv.from_arrays(s == 1, t), sx.make_outcome(t, s)
    cv = KFold(5, shuffle=True, random_state=1)
    d = pd.DataFrame(X, columns=[f"v{j}" for j in range(10)]).assign(t=t, e=(s == 1).astype(int))
    row = {"fit survx": lambda: sx.CoxSurvival(ties="breslow").fit(X, y), "fit scikit-survival": lambda: CoxPHSurvivalAnalysis().fit(X, ys), "fit lifelines": lambda: CoxPHFitter().fit(d, "t", "e"),
           "5-fold survx": lambda: cross_val_score(sx.CoxSurvival(ties="breslow"), X, y, cv=cv), "5-fold scikit-survival": lambda: cross_val_score(CoxPHSurvivalAnalysis(), X, ys, cv=cv),
           "Fine-Gray survx": lambda: sx.FineGraySurvival().fit(X, yc)}
    if comprisk:
        row["Fine-Gray comprisk"] = lambda: comprisk.FineGrayRegression().fit(X, yc)
    print(f"  n = {n}: " + "; ".join(f"{k} {best(f)[0]:.4f}" for k, f in row.items()))
