"""Results near the end of a curve or near zero, where a subtraction loses digits, and the same results on processors with a fused multiply-add
(core/include/survcore/fp_contract.h). The reference values are computed here with 40 digits or from the complementary probabilities."""
from decimal import Decimal, localcontext

import numpy as np
import pytest

import survx
from survx._lib import lib as LIB

norm = pytest.importorskip("scipy.stats").norm


def residual(m, d):
    """The deviance residuals of the core from martingale residuals."""
    m, out = np.array(m, dtype=float), np.empty(len(m))
    assert LIB.sc_hazard_residuals(len(m), m, np.array(d, dtype=np.int32), 3, out) == 0
    return out


def deviance(m, d):
    """sign(M) sqrt(-2 {M + d log(d - M)}), Therneau, Grambsch & Fleming (1990), eq. (3)."""
    with localcontext() as c:
        c.prec = 60
        m = Decimal(m)
        v = -2 * (m + ((1 - m).ln() if d else 0))
        return float(v.sqrt() if m > 0 else -v.sqrt())


@pytest.mark.parametrize("m", [1e-17, -2e-14, 1e-9, -3e-6, 0.002, -0.00999, 0.0101, 0.4, -0.7, -5.0])
def test_deviance_residual_near_zero(m):
    assert residual([m], [1])[0] == pytest.approx(deviance(m, 1), rel=1e-12)


def test_deviance_residual_of_a_censored_subject():
    got = residual([-1e-17, -0.3, 0.0, 1e-17], [0, 0, 0, 0])      # 1e-17: a sum of zero after rounding
    np.testing.assert_allclose(got, [-np.sqrt(2e-17), -np.sqrt(0.6), 0.0, 0.0], rtol=1e-14)


def test_predictive_values_at_the_end_of_a_binormal_curve():
    r = np.random.default_rng(4)
    y = np.repeat([0, 1], 80)
    fit = survx.roc_curve("x", outcome="y", data={"y": y, "x": r.normal(size=160) + 0.8 * y}, smooth="binormal")
    a, b, L = fit.smooth["table"]["a"][0], fit.smooth["table"]["b"][0], 8.5
    u = -L + 2 * L * np.arange(1001) / 1000
    s = (a - u) / b
    t = np.sort(np.r_[u, s[(s > -L) & (s < L)]])[::-1]
    npv, spec = np.asarray(fit.curves["npv"])[1:-1], np.asarray(fit.curves["specificity"])[1:-1]
    assert npv.size == t.size
    np.testing.assert_allclose(npv, norm.cdf(t) / (norm.cdf(t) + norm.cdf(b * t - a)), rtol=1e-11)
    np.testing.assert_allclose(spec, norm.cdf(t), rtol=1e-11)


def test_no_information_is_no_information_on_every_processor():
    """One event whose risk set is one subject: the information is x^2 - x^2 = 0 and not 1e-17."""
    f = survx.cox("Event(time, status) ~ v", {"time": [1.0, 2.0, 3.0], "status": [0, 0, 1], "v": [0.3, 0.5, 0.9]})
    assert not f.converged and np.isnan(np.asarray(f.vcov().values)).all()


@pytest.mark.parametrize("average", [False, True])
def test_standard_error_of_a_survival_probability_near_one(average):
    """Log-normal model: S = Phi(-w), w = (log t - u) / sigma, exact gradient dS/du = phi(w) / sigma, dS/dlog(sigma) = w phi(w)."""
    rng = np.random.default_rng(8)
    x = rng.integers(0, 2, 200)
    t = np.exp(0.5 + 0.4 * x + 0.9 * rng.standard_normal(200))
    c = rng.uniform(0.5, 8, 200)
    d = {"t": np.minimum(t, c), "e": (t <= c).astype(int), "x": x}
    f = survx.parsurv("Event(t, e) ~ x", d, baseline="lognormal")
    at = np.array([1e-3, 0.01, 0.05, 0.5, 2, 6])
    b, V = np.asarray(f.coefficients, dtype=float), np.asarray(f.vcov_model, dtype=float)
    theta = np.asarray(f.predict({"x": [0, 1]}, type="quantile", p=[0.5]), dtype=float)[:, 0]          # exp(u)
    sigma = np.log(np.asarray(f.predict({"x": [0]}, type="quantile", p=[0.8413447460685429]), dtype=float)[0, 0] / theta[0])
    gradient = []
    for x0, u in zip((0, 1), np.log(theta)):
        w = (np.log(at) - u) / sigma
        phi = np.exp(-w * w / 2) / np.sqrt(2 * np.pi)
        gradient.append(np.stack([phi / sigma, x0 * phi / sigma, w * phi], axis=1))
    gradient = [np.mean(gradient, axis=0)] if average else gradient
    assert V.shape == (3, 3) and len(b) >= 1
    want = np.array([np.sqrt(np.einsum("ij,jk,ik->i", g, V, g)) for g in gradient])
    got = np.asarray(f.predict({"x": [0, 1]}, times=at, se=True, average=average)["se"], dtype=float).reshape(want.shape)
    np.testing.assert_allclose(got, want, rtol=2e-7)


EARLY = np.array([1e-9, 1e-5, 1e-3, 0.05, 0.5, 2, 6])


def weibull(theta, x, t):
    """Cumulative hazard exp(b0 + b1 x) t^exp(s) and its exact gradient in (b0, b1, s), one row per time."""
    H = np.exp(theta[0] + theta[1] * x) * t ** np.exp(theta[2])
    return H, np.stack([H, x * H, H * np.exp(theta[2]) * np.log(t)], axis=1)


def delta(gradient, V):
    return np.sqrt(np.einsum("ij,jk,ik->i", gradient, V, gradient))


def two_causes():
    rng = np.random.default_rng(11)
    x = rng.integers(0, 2, 400)
    a, b = 3 * np.exp(-0.3 * x) * rng.weibull(1.3, 400), 5 * rng.weibull(0.9, 400)
    c = rng.uniform(1, 9, 400)
    return {"t": np.minimum(np.minimum(a, b), c), "e": np.where(np.minimum(a, b) > c, 0, np.where(a < b, 1, 2)), "x": x}


@pytest.mark.parametrize("average", [False, True])
@pytest.mark.parametrize("kind", ["mixture", "nonmixture"])
def test_standard_errors_of_the_cure_model_near_one(kind, average):
    """Weibull latency: survival of the population and of the uncured, and -log S, against the exact gradient."""
    rng = np.random.default_rng(12)
    x = rng.integers(0, 2, 500)
    t = np.where(rng.random(500) < 0.3, np.inf, 2 * np.exp(-0.4 * x) * rng.weibull(1.3, 500))
    c = rng.uniform(1, 9, 500)
    f = survx.cure("Event(t, e) ~ x", {"t": np.minimum(t, c), "e": (t <= c).astype(int), "x": x}, cure="~ 1", type=kind)
    theta, V = np.asarray(f.coefficients, dtype=float), np.asarray(f.vcov(), dtype=float)
    assert V.shape == (4, 4)
    pi = 1 / (1 + np.exp(-theta[3]))
    want = {"survival": [], "uncured": [], "cumhaz": []}
    value = []
    for x0 in (0, 1):
        H, g = weibull(theta, x0, EARLY)
        Fu, zero = -np.expm1(-H), np.zeros((EARLY.size, 1))
        gu = np.hstack([np.exp(-H)[:, None] * g, zero])                                      # gradient of F_u
        if kind == "mixture":
            F = (1 - pi) * Fu
            gF = (1 - pi) * gu
            gF[:, 3] = -pi * (1 - pi) * Fu
            total, gH = -np.log1p(-F), gF / (1 - F)[:, None]
        else:
            total, gH = -np.log(pi) * Fu, -np.log(pi) * gu
            gH[:, 3] = -(1 - pi) * Fu
        value.append(total)
        want["survival"].append(-np.exp(-total)[:, None] * gH)
        want["uncured"].append(gu)
        want["cumhaz"].append(gH)
    for what, gradients in want.items():
        got = f.predict({"x": [0, 1]}, times=EARLY, type=what, se=True, average=average)
        exact = [delta(g, V) for g in ([np.mean(gradients, axis=0)] if average else gradients)]
        np.testing.assert_allclose(np.asarray(got["se"], dtype=float).reshape(-1), np.ravel(exact), rtol=2e-7, err_msg=what)
        if what == "cumhaz":
            np.testing.assert_allclose(np.asarray(got["est"], dtype=float).reshape(-1), np.ravel(np.mean(value, axis=0) if average else value), rtol=1e-12)


@pytest.mark.parametrize("average", [False, True])
def test_standard_error_of_the_overall_survival_of_a_parametric_csc(average):
    d = two_causes()
    f = survx.csc("Event(t, e) ~ x", d, baseline="weibull")
    parts = [survx.parsurv("Event(t, e) ~ x", {**d, "e": (d["e"] == k).astype(int)}, baseline="weibull") for k in (1, 2)]
    fits = []
    for p in parts:
        theta, V = np.asarray(p.coefficients, dtype=float), np.asarray(p.vcov(), dtype=float)
        assert V.shape == (3, 3)
        fits.append((V, [weibull(theta, x0, EARLY) for x0 in (0, 1)]))
    S = [np.exp(-sum(rows[i][0] for _, rows in fits)) for i in (0, 1)]
    exact = []
    for i in (0, 1):
        exact.append(np.sqrt(sum(delta(S[i][:, None] * rows[i][1], V) ** 2 for V, rows in fits)))
    if average:
        exact = [np.sqrt(sum(delta(np.mean([S[i][:, None] * rows[i][1] for i in (0, 1)], axis=0), V) ** 2 for V, rows in fits))]
    got = f.predict({"x": [0, 1]}, times=EARLY, type="survival", se=True, average=average)
    np.testing.assert_allclose(np.asarray(got["se"], dtype=float).reshape(-1), np.ravel(exact), rtol=2e-7)
