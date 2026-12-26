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
