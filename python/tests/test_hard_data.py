"""Fits on badly scaled, shifted and nearly collinear covariates, against the same model written in a well-conditioned way."""
import numpy as np
import pytest

import survx
from survx import _render


def hard():
    g = np.random.default_rng(4)
    n = 300
    x, z, i = g.normal(size=n), g.normal(size=n), np.arange(n) % 30
    t, c = g.exponential(np.exp(-0.4 * x + 0.2 * z - 0.6 * g.normal(size=30)[i])), g.exponential(2.5, size=n)
    e = (t <= c).astype(int)
    return dict(t=np.minimum(t, c) + 0.01, e=e, s=e * g.integers(1, 3, size=n), x=x, z=z, id=i)


FITS = {
    "cox": lambda f, d: survx.cox("Event(t, e) ~ " + f, d), "fg": lambda f, d: survx.fg("Event(t, s) ~ " + f, d),
    "cox_frailty": lambda f, d: survx.cox("Event(t, e) ~ " + f + " + frailty(id)", d),
    "fg_frailty": lambda f, d: survx.fg("Event(t, s) ~ " + f + " + frailty(id)", d),
    **{b: lambda f, d, b=b: survx.parsurv("Event(t, e) ~ " + f, d, baseline=b) for b in ("exponential", "weibull", "gompertz", "gengamma", "rp", "pwexp")},
    "gompertz_frailty": lambda f, d: survx.parsurv("Event(t, e) ~ " + f + " + frailty(id)", d, baseline="gompertz"),
}


def pair(name, f, d):
    m = FITS[name](f, d)
    k = 0 if name.split("_")[0] in ("cox", "fg") else 1
    return np.asarray(m.coef())[k:k + 2], np.sqrt(np.diag(np.asarray(m.vcov())))[k:k + 2]


@pytest.mark.parametrize("name", FITS)
def test_shift_and_unit_of_a_covariate(name):
    d = hard()
    b, se = pair(name, "x + z", d)
    for k in (1e3, 1e6, 1e8):
        u, v = pair(name, "x + z", dict(d, x=d["x"] + k))
        assert np.allclose(u, b, rtol=1e-5) and np.allclose(v, se, rtol=1e-5)
    for k in (1e-8, 1e8):
        u, v = pair(name, "x + z", dict(d, x=d["x"] * k))
        assert np.allclose(u * [k, 1], b, rtol=1e-5) and np.allclose(v * [k, 1], se, rtol=1e-5)


@pytest.mark.parametrize("name", FITS)
def test_nearly_collinear_covariates(name):
    d = hard()
    b, se = pair(name, "x + z", d)
    for eps in (1e-3, 1e-5, 1e-6):
        u, v = pair(name, "x + y", dict(d, y=d["x"] + eps * d["z"]))
        assert np.allclose([u[1] * eps, v[1] * eps], [b[1], se[1]], rtol=1e-5)


def test_gompertz_time_unit():
    d = hard()
    a = survx.parsurv("Event(t, e) ~ x + z", d, baseline="gompertz")
    for k in (365.25, 1e6, 1e12):
        b = survx.parsurv("Event(t, e) ~ x + z", dict(d, t=d["t"] * k), baseline="gompertz")
        assert b.converged
        u, v = np.asarray(a.coef()), np.asarray(b.coef())
        assert np.allclose(v[1:] * [1, 1, k], u[1:], rtol=1e-7) and np.isclose(b.loglik + d["e"].sum() * np.log(k), a.loglik, rtol=1e-9)


def test_huge_numbers_in_scientific_notation():
    assert _render.num([1.5, 1e6, 3164334596.6, -2e9, np.inf], 2) == ["1.50", "1000000.00", "3.16e+09", "-2.00e+09", "-"]


@pytest.mark.parametrize("eps", [1e-4, 1e-6])
@pytest.mark.parametrize("late", [False, True])
def test_ph_test_of_nearly_the_same_covariates(eps, late):
    g = np.random.default_rng(4)
    n = 300
    x1, x3, z, entry = g.normal(size=n), g.normal(size=n), g.normal(size=n), g.uniform(0, 0.05, n)
    d = dict(x1=x1, x3=x3, z=z, x2=x1 + eps * z, entry=entry, t=np.round(entry + g.exponential(np.exp(-0.5 * x1 + 0.3 * z)), 6) + 0.01, s=g.choice(3, n, p=[0.3, 0.5, 0.2]))
    end = ", entry = entry) ~ x3 + x1 + " if late else ") ~ x3 + x1 + "
    for model, out in ((survx.cox, "Event(t, s == 1"), (survx.fg, "Event(t, s")):
        a, b = (np.asarray(survx.ph_test(model(out + end + v, d)).table["chisq"])[[0, 1, 3]] for v in ("z", "x2"))
        np.testing.assert_allclose(b, a, rtol=1e-7)


def test_a_likelihood_without_information_is_reported_as_flat():
    g = np.random.default_rng(6)
    t, x = g.exponential(size=200), g.normal(size=200)
    d = dict(lo=0.8 * t, up=1e6 * t, near=1.2 * t, x=x)
    text = str(survx.parsurv("Interval(lo, up) ~ x", d, baseline="lognormal"))
    assert "did NOT converge" in text or "an estimate is not reliable" in text                    # one of the two, depending on where the search stops
    assert "flat likelihood" not in str(survx.parsurv("Interval(lo, near) ~ x", d, baseline="lognormal", weights=np.full(200, 1e-6)))
