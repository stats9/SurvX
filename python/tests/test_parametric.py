"""parsurv() against likelihoods written from the distributions with scipy (never through the core), and its behaviour in use."""
import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
stats = pytest.importorskip("scipy.stats")
from scipy import integrate, special

import survx
from plot_checks import problems
from reference import km, num_hessian

R = np.random.default_rng(11)
N = 240
X = np.c_[R.normal(size=N), R.integers(0, 2, N)]
T = 4 * np.exp(0.3 * X[:, 0] - 0.4 * X[:, 1]) * R.weibull(1.4, N)
C, E = R.uniform(1, 9, N), R.uniform(0, 1.0, N) * (R.uniform(size=N) < 0.5)
TIME, STATUS = np.minimum(T, C) + E, (T <= C).astype(int)
WEIGHT, OFFSET = R.choice([0.5, 1.0, 2.0], N), R.normal(0, 0.2, N)
DATA = {"time": TIME, "status": STATUS, "entry": E, "x": X[:, 0], "g": X[:, 1], "o": OFFSET, "id": np.repeat(np.arange(40), 6), "s": np.tile(["a", "b"], N // 2),
        "L": np.where(STATUS == 1, 0.8 * TIME, TIME), "R": np.where(STATUS == 1, 1.3 * TIME, np.inf)}
CUTS = [1.5, 3.0]


def gengamma(t, u, s, q):
    """log S and log h from the gamma distribution (Prentice 1974): (T / e^u)^(Q / sigma) / Q^2 is gamma with shape 1 / Q^2."""
    k, sigma = 1 / q ** 2, np.exp(s)
    z = k * np.exp(q * (np.log(t) - u) / sigma)
    tail, density = (stats.gamma.logsf, 1) if q > 0 else (stats.gamma.logcdf, 1)
    logS = tail(z, k)
    return logS, stats.gamma.logpdf(z, k) + np.log(z) + np.log(abs(q) / sigma / t) - logS


def spline(t, u, shape, knots):
    x, kmin, kmax = np.log(t), knots[0], knots[-1]
    cube, square = lambda v: np.maximum(v, 0) ** 3, lambda v: np.maximum(v, 0) ** 2
    eta, slope = u + shape[0] * x, np.full(len(t), shape[0])
    for g, k in zip(shape[1:], knots[1:-1]):
        lam = (kmax - k) / (kmax - kmin)
        eta = eta + g * (cube(x - k) - lam * cube(x - kmin) - (1 - lam) * cube(x - kmax))
        slope = slope + 3 * g * (square(x - k) - lam * square(x - kmin) - (1 - lam) * square(x - kmax))
    return -np.exp(eta), eta + np.log(slope) - x


def pieces(t, u, shape, _):
    edges, rate = np.r_[0, CUTS, np.inf], np.exp(np.r_[0, shape])
    H = sum(r * np.clip(t - a, 0, b - a) for r, a, b in zip(rate, edges[:-1], edges[1:]))
    return -np.exp(u) * H, u + np.log(rate[np.searchsorted(CUTS, t)])


def frozen(make):
    def f(t, u, shape, _):
        d = make(u, *shape)
        return d.logsf(t), d.logpdf(t) - d.logsf(t)
    return f


# every function gives (log S, log hazard) at t for the linear predictor u and the shape parameters
FAMILY = {
    ("exponential", "PH"): (0, frozen(lambda u: stats.expon(scale=np.exp(-u)))),
    ("exponential", "AFT"): (0, frozen(lambda u: stats.expon(scale=np.exp(u)))),
    ("weibull", "PH"): (1, frozen(lambda u, k: stats.weibull_min(np.exp(k), scale=np.exp(-u / np.exp(k))))),
    ("weibull", "AFT"): (1, frozen(lambda u, s: stats.weibull_min(np.exp(-s), scale=np.exp(u)))),
    ("gompertz", "PH"): (1, lambda t, u, a, _: (-np.exp(u) * np.expm1(a[0] * t) / a[0], u + a[0] * t)),
    ("lognormal", "AFT"): (1, frozen(lambda u, s: stats.lognorm(np.exp(s), scale=np.exp(u)))),
    ("loglogistic", "AFT"): (1, frozen(lambda u, s: stats.fisk(np.exp(-s), scale=np.exp(u)))),
    ("gengamma", "AFT"): (2, lambda t, u, a, _: gengamma(t, u, *a)),
    ("rp", "PH"): (2, spline),
    ("pwexp", "PH"): (2, pieces)}


def options(key):
    return {"baseline": key[0], "scale": key[1], **({"df": 2} if key[0] == "rp" else {"cuts": CUTS} if key[0] == "pwexp" else {})}


def loglik(theta, key, knots, kind):
    m = FAMILY[key][0]
    f, shape = FAMILY[key][1], theta[3:3 + m]
    u = theta[0] + X @ theta[1:3] + (OFFSET if kind == "entry" else 0)
    if kind == "interval":
        event = STATUS == 1
        out = f(DATA["L"], u, shape, knots)[0]
        upper = f(np.where(event, DATA["R"], 1.0), u, shape, knots)[0]
        return out.sum() + np.log1p(-np.exp((upper - out)[event])).sum()
    logS, logh = f(TIME, u, shape, knots)
    out = logS + STATUS * logh
    if kind == "entry":
        late = E > 0
        out = WEIGHT * (out - np.where(late, f(np.where(late, E, 1.0), u, shape, knots)[0], 0))
    return out.sum()


def fit_of(key, kind):
    f, more = {"plain": ("Event(time, status) ~ x + g", {}), "interval": ("Interval(L, R) ~ x + g", {}),
               "entry": ("Event(time, status, entry) ~ x + g + offset(o)", {"weights": WEIGHT})}[kind]
    return survx.parsurv(f, DATA, **options(key), **more)


@pytest.mark.parametrize("kind", ["plain", "entry", "interval"])
@pytest.mark.parametrize("key", list(FAMILY), ids="-".join)
def test_estimates_maximise_the_likelihood_of_the_distribution(key, kind):
    f = fit_of(key, kind)
    theta, ll = f.coef().values, lambda v: loglik(v, key, f.knots, kind)
    assert f.converged
    assert f.loglik == pytest.approx(ll(theta), rel=1e-10)
    # curvature by differences of the reference; its gradient in units of the standard errors is 0 at the maximum
    V = np.linalg.inv(-num_hessian(ll, theta, 1e-3))
    np.testing.assert_allclose(f.vcov().values, V, rtol=1e-3, atol=1e-3 * np.sqrt(np.outer(np.diag(V), np.diag(V))).max())
    h = 1e-4
    slope = np.array([(ll(theta + e) - ll(theta - e)) / (2 * h) for e in np.eye(len(theta)) * h])
    assert np.abs(slope * np.sqrt(np.diag(V))).max() < 1e-4


@pytest.mark.parametrize("key", list(FAMILY), ids="-".join)
def test_predictions_follow_the_distribution(key):
    f = fit_of(key, "plain")
    new, t = {"x": [0.0, 1.0], "g": [0, 1]}, np.array([0.4, 1.0, 2.7, 6.0])
    b, m = f.coef().values, FAMILY[key][0]
    for i, u in enumerate(b[0] + np.c_[new["x"], new["g"]] @ b[1:3]):
        g = lambda v: FAMILY[key][1](np.atleast_1d(np.asarray(v, float)), u, b[3:3 + m], f.knots)
        logS, logh = g(t)
        for kind, want in {"survival": np.exp(logS), "cumhaz": -logS, "hazard": np.exp(logh)}.items():
            np.testing.assert_allclose(f.predict(new, times=t, type=kind).values[i], want, rtol=1e-9)
        q = f.predict(new, type="quantile", p=[0.2, 0.5]).values[i]
        np.testing.assert_allclose(np.exp(g(q)[0]), [0.8, 0.5], rtol=1e-8)
        area = integrate.quad(lambda v: np.exp(g(v)[0][0]), 0, 5, points=CUTS, epsabs=1e-11, epsrel=1e-11)[0]
        assert f.predict(new, times=5, type="rmst").values[i, 0] == pytest.approx(area, rel=1e-7)


def test_residuals_and_robust_variance_by_their_definitions():
    f = survx.parsurv("Event(time, status, entry) ~ x + cluster(id)", DATA, baseline="weibull")
    b = f.coef().values
    k, u = np.exp(b[2]), b[0] + b[1] * DATA["x"]
    H = np.exp(u) * (TIME ** k - E ** k)
    np.testing.assert_allclose(f.residuals("coxsnell"), H, rtol=1e-9)
    np.testing.assert_allclose(f.residuals(), STATUS - H, rtol=1e-8, atol=1e-10)
    m = STATUS - H
    np.testing.assert_allclose(f.residuals("deviance"), np.sign(m) * np.sqrt(-2 * (m + STATUS * np.log(H))), rtol=1e-8, atol=1e-7)
    lt, le = np.log(TIME), np.log(np.where(E > 0, E, 1))
    dk = STATUS * (1 + k * lt) - np.exp(u) * k * (TIME ** k * lt - E ** k * le)
    U = np.stack([m, m * DATA["x"], dk], 1)
    by = np.stack([U[DATA["id"] == i].sum(0) for i in range(40)])
    A = f.vcov_model.values
    np.testing.assert_allclose(f.vcov().values, A @ by.T @ by @ A, rtol=1e-7)


def test_strata_are_separate_baselines_and_anc_is_an_interaction_of_the_shape():
    f = survx.parsurv("Event(time, status) ~ strata(s)", DATA)
    parts = [survx.parsurv("Event(time, status) ~ 1", {k: np.asarray(v)[DATA["s"] == g] for k, v in DATA.items()}) for g in "ab"]
    assert f.loglik == pytest.approx(sum(p.loglik for p in parts), rel=1e-10)
    b, (p, q) = f.coef().values, [p.coef().values for p in parts]
    np.testing.assert_allclose([b[0], b[0] + b[1], b[2], b[2] + b[3]], [p[0], q[0], p[1], q[1]], rtol=1e-6)
    g = survx.parsurv("Event(time, status) ~ s", DATA, anc={"shape": "~ s"})
    np.testing.assert_allclose(g.coef().values, b, rtol=1e-6)


def test_frailty_likelihood():
    f = survx.parsurv("Event(time, status) ~ x + frailty(id)", DATA)
    b, th, full = f.coef().values, f.theta, 0.0
    k, u = np.exp(b[2]), b[0] + b[1] * DATA["x"]
    H, lh = np.exp(u) * TIME ** k, u + b[2] + (k - 1) * np.log(TIME)
    for i in range(40):
        j = DATA["id"] == i
        D = STATUS[j].sum()
        full += (STATUS[j] * lh[j]).sum() + (special.gammaln(1 / th + D) - special.gammaln(1 / th) + D * np.log(th) - (1 / th + D) * np.log1p(th * H[j].sum())
                                             if th > 0 else -H[j].sum())
    assert f.loglik == pytest.approx(full, rel=1e-9)


def test_new_data_keep_the_bases_of_the_fit():
    f = survx.parsurv("Event(time, status) ~ g", DATA, anc={"shape": "~ poly(x, 2)"})
    whole = f.predict(times=2).values[:3]
    np.testing.assert_allclose(f.predict({k: v[:3] for k, v in DATA.items()}, times=2).values, whole, rtol=1e-12)


def test_the_reference_curve_is_the_product_limit_estimate():
    t = survx.parsurv("Event(time, status) ~ x", DATA).plot().plot_data()
    got, k = t["curve"] == "non-parametric", km(TIME, STATUS)
    np.testing.assert_allclose(t["time"][got][1:len(k) + 1], k[:, 0])
    np.testing.assert_allclose(t["surv"][got], np.r_[1, k[:, 3], [k[-1, 3]] * (got.sum() - 1 - len(k))], rtol=1e-12)
    t = survx.parsurv("Event(time, status, entry) ~ x", DATA).plot().plot_data()
    s, want = 1.0, [1.0]
    for u in np.unique(TIME[STATUS == 1]):
        s *= 1 - np.sum((TIME == u) & (STATUS == 1)) / np.sum((E < u) & (TIME >= u))
        want.append(s)
    np.testing.assert_allclose(t["surv"][t["curve"] == "non-parametric"][:len(want)], want, rtol=1e-12)
    matplotlib.pyplot.close("all")


@pytest.mark.parametrize("new,more", [(None, {}), ({"x": [-1, 0, 1], "g": [0, 0, 1], "s": ["a", "b", "a"]}, {"percent": True, "grid": True}),
                                      ({"x": [0], "g": [1], "s": ["b"]}, {"conf_int": False, "reference": False, "labels": ["one long name of a profile"]})])
@pytest.mark.parametrize("left", ["Event(time, status)", "Event(time, status, entry)", "Interval(L, R)"])
def test_figure(left, new, more):
    p = survx.parsurv(f"{left} ~ x + g + strata(s)", DATA).plot(new, **more)
    assert problems(p) == []
    assert bool(p.bands) == more.get("conf_int", True) and ("non-parametric" in p.plot_data()["curve"]) == more.get("reference", True)
    matplotlib.pyplot.close("all")
