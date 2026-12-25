"""Independent numpy implementations used as references in the tests (never imported by survx)."""
import numpy as np


def km(t, d, w=None):
    w = np.ones_like(t) if w is None else w
    times = np.unique(t[d == 1])
    S, gw, rows = 1.0, 0.0, []
    for u in times:
        Y = w[t >= u].sum()
        dd = w[(t == u) & (d == 1)].sum()
        S *= 1 - dd / Y
        gw += dd / (Y * (Y - dd)) if Y > dd else np.nan
        rows.append((u, Y, dd, S, S * np.sqrt(gw)))
    return np.array(rows)


def na(t, d):
    times = np.unique(t[d == 1])
    H, v, rows = 0.0, 0.0, []
    for u in times:
        Y = (t >= u).sum()
        dd = ((t == u) & (d == 1)).sum()
        H += dd / Y
        v += dd / Y ** 2
        rows.append((u, H, np.sqrt(v)))
    return np.array(rows)


def cox_loglik(beta, X, t, d, strata=None, entry=None, w=None, ties="efron"):
    n = len(t)
    strata = np.zeros(n, dtype=int) if strata is None else strata
    entry = np.full(n, -np.inf) if entry is None else entry
    w = np.ones(n) if w is None else w
    lp = X @ beta
    r = w * np.exp(lp)
    ll = 0.0
    for s in np.unique(strata):
        in_s = strata == s
        for u in np.unique(t[in_s & (d == 1)]):
            risk = in_s & (entry < u) & (t >= u)
            ev = in_s & (t == u) & (d == 1)
            R = r[risk].sum()
            if ties == "breslow":
                ll += (w[ev] * lp[ev]).sum() - w[ev].sum() * np.log(R)
            else:
                m = ev.sum()
                E = r[ev].sum()
                ll += (w[ev] * lp[ev]).sum() - w[ev].mean() * sum(np.log(R - k / m * E) for k in range(m))     # weights: Therneau and Grambsch (2000), section 3.3
    return ll


def num_hessian(f, x, h=1e-4):
    p = len(x)
    H = np.zeros((p, p))
    for i in range(p):
        for j in range(p):
            ei, ej = np.eye(p)[i] * h, np.eye(p)[j] * h
            H[i, j] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h * h)
    return H


def num_grad(f, x, h=1e-6):
    return np.array([(f(x + e) - f(x - e)) / (2 * h) for e in np.eye(len(x)) * h])


def logrank_two(t, d, g):
    O1 = E1 = V = 0.0
    for u in np.unique(t[d == 1]):
        risk = t >= u
        Y, Y1 = risk.sum(), (risk & (g == 0)).sum()
        dd = ((t == u) & (d == 1)).sum()
        d1 = ((t == u) & (d == 1) & (g == 0)).sum()
        O1 += d1
        E1 += dd * Y1 / Y
        if Y > 1:
            V += dd * (Y1 / Y) * (1 - Y1 / Y) * (Y - dd) / (Y - 1)
    return (O1 - E1) ** 2 / V, O1, E1, V


# ---------------------------------------------------------------- stage 1: independent references

def logrank_k(t, d, g, strata=None, rho=0.0):
    """K-sample G-rho test by Fleming and Harrington: returns (statistic, df, observed, expected)."""
    t, d = np.asarray(t, float), (np.asarray(d) > 0).astype(int)
    labels = np.unique(g)
    K = len(labels)
    gi = np.searchsorted(labels, g)
    strata = np.zeros(len(t), int) if strata is None else np.unique(strata, return_inverse=True)[1]
    U, V, O, E = np.zeros(K), np.zeros((K, K)), np.zeros(K), np.zeros(K)
    for s in np.unique(strata):
        m = strata == s
        ts, ds, gs = t[m], d[m], gi[m]
        S = 1.0
        for u in np.unique(ts[ds == 1]):
            risk = ts >= u
            n = risk.sum()
            nk = np.array([(risk & (gs == k)).sum() for k in range(K)], float)
            dd = ((ts == u) & (ds == 1))
            dtot = dd.sum()
            dk = np.array([(dd & (gs == k)).sum() for k in range(K)], float)
            w = S ** rho
            U += w * (dk - dtot * nk / n)
            if n > 1:
                V += w * w * dtot * (n - dtot) / (n - 1) * (np.diag(nk / n) - np.outer(nk, nk) / n ** 2)
            O += dk
            E += dtot * nk / n
            S *= 1 - dtot / n
    r = np.arange(K - 1)
    stat = float(U[r] @ np.linalg.solve(V[np.ix_(r, r)], U[r]))
    return stat, K - 1, O, E


def rmst_km(t, d, tau):
    """Area under the Kaplan-Meier curve up to tau and its standard error (Irwin; Greenwood-type sum)."""
    t, d = np.asarray(t, float), (np.asarray(d) > 0).astype(int)
    u = np.unique(t[(d == 1) & (t <= tau)])
    S, S_at, nr, dd = 1.0, [], [], []
    for x in u:
        n = (t >= x).sum(); e = ((t == x) & (d == 1)).sum()
        S *= 1 - e / n
        S_at.append(S); nr.append(n); dd.append(e)
    knots = np.concatenate([[0.0], u, [tau]])
    surv = np.concatenate([[1.0], S_at])
    seg = np.diff(knots) * surv
    mean = seg.sum()
    tail = np.cumsum(seg[::-1])[::-1]                    # area from knot j to tau
    var = 0.0
    for j, x in enumerate(u):
        n, e = nr[j], dd[j]
        if n > e:
            var += tail[j + 1] ** 2 * e / (n * (n - e))
    return mean, np.sqrt(var)


def km_censoring_weights(time, cause, t):
    """IPCW weights of the Brier score and AUC (Gerds-Schumacher): 1/G(X-) for an event by t, 1/G(t) after t, 0 if
    censored before t; G is the Kaplan-Meier curve of the censoring times with events before censorings at ties."""
    time = np.asarray(time, float); cause = np.asarray(cause)
    n = len(time)
    us = np.unique(time)
    G, Gm = 1.0, {}                                      # Gm[u] = G(u-)
    Gat = {}
    for u in us:
        Gm[u] = G
        atrisk = (time >= u).sum()
        ev = ((time == u) & (cause != 0)).sum()
        ce = ((time == u) & (cause == 0)).sum()
        if ce > 0:
            G *= 1 - ce / (atrisk - ev)
        Gat[u] = G
    Gt = 1.0
    for u in us:
        if u <= t:
            Gt = Gat[u]
    w = np.zeros(n)
    for i in range(n):
        if time[i] <= t:
            w[i] = 1 / Gm[time[i]] if cause[i] != 0 else 0.0
        else:
            w[i] = 1 / Gt
    return w


def aj_cif(time, cause, interest, t):
    """Aalen-Johansen cumulative incidence of `interest` at t (other causes pooled)."""
    time = np.asarray(time, float); cause = np.asarray(cause)
    S, F = 1.0, 0.0
    for u in np.unique(time[(cause != 0) & (time <= t)]):
        n = (time >= u).sum()
        d1 = ((time == u) & (cause == interest)).sum()
        dall = ((time == u) & (cause != 0)).sum()
        F += S * d1 / n
        S *= 1 - dall / n
    return F


def brier_ref(time, cause, interest, pred, t):
    w = km_censoring_weights(time, cause, t)
    y = ((np.asarray(time) <= t) & (np.asarray(cause) == interest)).astype(float)
    f0 = aj_cif(time, cause, interest, t)
    n = len(y)
    b = np.sum(w * (y - pred) ** 2) / n
    b0 = np.sum(w * (y - f0) ** 2) / n
    return b, b0, 1 - b / b0


def auc_ref(time, cause, interest, pred, t):
    w = km_censoring_weights(time, cause, t)
    time = np.asarray(time); cause = np.asarray(cause)
    case = (time <= t) & (cause == interest)
    num = den = 0.0
    for i in np.flatnonzero(case & (w > 0)):
        for j in np.flatnonzero(~case & (w > 0)):
            wt = w[i] * w[j]
            den += wt
            num += wt * (1.0 if pred[i] > pred[j] else 0.5 if pred[i] == pred[j] else 0.0)
    return num / den


def calibration_ref(time, cause, interest, pred, t, groups):
    time = np.asarray(time); cause = np.asarray(cause); pred = np.asarray(pred)
    n = len(time)
    o = np.argsort(pred, kind="stable")
    rows, err = [], 0.0
    for g in range(groups):
        lo, hi = n * g // groups, n * (g + 1) // groups
        if hi <= lo:
            continue
        idx = o[lo:hi]
        mp = pred[idx].mean()
        ob = aj_cif(time[idx], cause[idx], interest, t)
        rows.append((hi - lo, mp, ob))
        err += (hi - lo) / n * abs(mp - ob)
    return np.array(rows), err


# ---- stage 2: independent references for the formula layer (scipy and numpy only; never imported by the package)
def ns_basis_ref(x, knots, bl, br, intercept=False):
    """splines::ns(x, knots = knots, Boundary.knots = c(bl, br), intercept): B-splines, linear beyond the boundary knots, projected
    on the null space of the second derivatives at the boundary knots by a complete QR of the constraint matrix."""
    from scipy.interpolate import BSpline
    x = np.asarray(x, dtype=float)
    t = np.sort(np.r_[[bl] * 4, np.asarray(knots, dtype=float), [br] * 4])
    nall = len(t) - 4
    bs = BSpline(t, np.eye(nall), 3)
    basis = np.zeros((len(x), nall))
    for m, pivot in ((x < bl, bl), (x > br, br)):
        if m.any():
            basis[m] = bs(pivot) + (x[m, None] - pivot) * bs.derivative(1)(pivot)
    inside = (x >= bl) & (x <= br)
    basis[inside] = bs(x[inside])
    const = np.vstack([bs.derivative(2)(bl), bs.derivative(2)(br)])
    if not intercept:
        basis, const = basis[:, 1:], const[:, 1:]
    q, _ = np.linalg.qr(const.T, mode="complete")
    return (basis @ q)[:, 2:]


def quantile7_ref(x, probs):
    """stats::quantile(type = 7) as the linear interpolation between the order statistics."""
    return np.quantile(np.asarray(x, dtype=float), probs, method="linear")


def contr_poly_ref(n):
    """contr.poly(n): the orthonormal polynomial contrasts of n equally spaced levels from the three-term recurrence of the discrete
    orthogonal (Gram) polynomials, which is exact where Gram-Schmidt and QR on the monomials lose digits; monic, so every column
    has a positive leading coefficient, as R's."""
    s = np.arange(n, dtype=float) - (n - 1) / 2.0
    p = [np.ones(n)]
    for k in range(1, n):
        a = (s * p[-1] * p[-1]).sum() / (p[-1] ** 2).sum()
        nxt = s * p[-1] - a * p[-1]
        if k > 1:
            nxt = nxt - ((p[-1] ** 2).sum() / (p[-2] ** 2).sum()) * p[-2]
        p.append(nxt)
    return np.array([v / np.linalg.norm(v) for v in p[1:]]).T


def fine_gray_loglik(beta, X, time, status, cause, entry=None, w=None, strata=None, group=None, offset=None):
    """Log pseudo-likelihood of Fine and Gray (1999) for distinct times: subjects with a competing event at T stay at risk at t > T with weight
    G(t-) H(t-) / (G(T-) H(T-)), G the censoring and H the entry distribution of their group (Geskus 2011), all with case weights w;
    weight 0 after the last observation of the group (cmprsk::crr)."""
    n = len(time)
    entry, w = np.zeros(n) if entry is None else entry, np.ones(n) if w is None else w
    s = np.zeros(n) if strata is None else np.asarray(strata)
    g = s if group is None else np.asarray(group)
    eta = X @ beta + (0 if offset is None else offset)

    def GH(t, k):
        out, own = 1.0, g == k
        if t > time[own].max():
            return 0.0
        for i in np.flatnonzero(own & (status == 0) & (time < t)):
            out *= 1 - w[i] / w[own & (entry < time[i]) & (time >= time[i])].sum()
        for i in np.flatnonzero(own & (entry > 0) & (entry >= t)):
            out *= 1 - w[i] / w[own & (entry <= entry[i]) & (time >= entry[i])].sum()
        return out
    at_own = np.array([GH(time[j], g[j]) for j in range(n)])
    ll = 0.0
    for i in np.flatnonzero((status == cause) & (w > 0)):
        t = time[i]
        now = {k: GH(t, k) for k in np.unique(g)}
        r = np.where((time >= t) & (entry < t), 1.0, 0.0)
        gone = (time < t) & (status != 0) & (status != cause)
        r[gone] = [now[g[j]] / at_own[j] for j in np.flatnonzero(gone)]
        ll += w[i] * (eta[i] - np.log((w * r * np.exp(eta) * (s == s[i])).sum()))
    return ll
