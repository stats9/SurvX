"""Study design functions against independent code: the formulas written again with numpy and numerical integration, and properties that hold by construction."""
import math
from statistics import NormalDist

import numpy as np
import pytest

import survx

N = NormalDist()
phi = np.vectorize(N.cdf)
quantile = np.vectorize(N.inv_cdf)
GRID, WEIGHT = np.polynomial.legendre.leggauss(400)


def integral(f, a, b):
    x = 0.5 * (b - a) * GRID + 0.5 * (a + b)
    return 0.5 * (b - a) * float(np.sum(WEIGHT * f(x)))


def second(info, bounds, low, theta=0.0):
    """P(continue at 1, Z2 >= b2) and P(Z1 >= b1) of two analyses, by integration over the score of the first."""
    s1, s2 = math.sqrt(info[0]), math.sqrt(info[1] - info[0])
    f = lambda z: np.exp(-0.5 * (z - theta * s1) ** 2) / math.sqrt(2 * math.pi) * (1 - phi((bounds[1] * math.sqrt(info[1]) - z * s1) / s2 - theta * s2))
    return 1 - N.cdf(bounds[0] - theta * s1), integral(f, max(low, theta * s1 - 9), bounds[0])


@pytest.mark.parametrize("hr, ratio, power, sides", [(0.7, 1, 0.9, 2), (0.5, 2, 0.8, 1), (1.4, 0.5, 0.85, 2)])
def test_schoenfeld(hr, ratio, power, sides):
    q = ratio / (1 + ratio)
    events = (N.inv_cdf(1 - 0.05 / sides) + N.inv_cdf(power)) ** 2 / (q * (1 - q) * math.log(hr) ** 2)
    r = survx.sample_size_surv(hr=hr, power=power, ratio=ratio, sides=sides, prob_event=0.4)
    t = r.to_frame()
    assert t["events"].iloc[0] == pytest.approx(events, rel=1e-12) and t["n_total"].iloc[0] == pytest.approx(events / 0.4, rel=1e-12)
    back = survx.power_surv(hr=hr, n=events / 0.4, ratio=ratio, sides=sides, prob_event=0.4).to_frame()
    assert back["power"].iloc[0] == pytest.approx(power, abs=1e-12)


def test_the_probability_of_an_event_under_uniform_entry():
    t = survx.sample_size_surv(hr=0.7, survival=0.2, accrual=2, followup=3, loss=0.05).to_frame()
    for name, h in (("prob_control", 0.2), ("prob_experimental", 0.14)):
        want = integral(lambda u: h / (h + 0.05) * (1 - np.exp(-(h + 0.05) * (3 + u))), 0, 2) / 2
        assert t[name].iloc[0] == pytest.approx(want, rel=1e-12)


@pytest.mark.parametrize("boundary", ["obf", "pocock"])
def test_the_boundaries_spend_the_error_and_reach_the_power(boundary):
    d = survx.gs_design(hr=0.7, power=0.9, alpha=0.025, sides=1, k=2, spending=boundary)
    up, info = d.bounds["upper"], d.info
    first = 2 - 2 * N.cdf(N.inv_cdf(1 - 0.0125) / math.sqrt(0.5)) if boundary == "obf" else 0.025 * math.log(1 + (math.e - 1) * 0.5)
    a, b = second(info, up, -9)
    assert a == pytest.approx(first, abs=1e-9) and a + b == pytest.approx(0.025, abs=1e-7)
    assert sum(second(info, up, -9, -math.log(0.7))) == pytest.approx(0.9, abs=1e-6)


def test_conditional_and_predictive_power():
    info, last, crit = 25.0, 65.75, N.inv_cdf(0.975)
    t = survx.cond_power(z=1.2, events=100, events_final=263, hr=0.7)

    def power(theta):
        rest = math.sqrt(last - info)
        upper = (crit * math.sqrt(last) - 1.2 * math.sqrt(info) - theta * (last - info)) / rest
        lower = (-crit * math.sqrt(last) - 1.2 * math.sqrt(info) - theta * (last - info)) / rest
        return 1 - phi(upper) + phi(lower)
    for name, theta in (("power_null", 0.0), ("power_alternative", -math.log(0.7)), ("power_estimate", 1.2 / 5)):
        assert t[name][0] == pytest.approx(float(power(theta)), abs=1e-12)
    p = survx.cond_power(z=1.2, events=100, events_final=263, type="predictive")
    want = integral(lambda th: power(th) * np.exp(-0.5 * info * (th - 0.24) ** 2) * math.sqrt(info / (2 * math.pi)), 0.24 - 1.8, 0.24 + 1.8)
    assert p["power"][0] == pytest.approx(want, abs=1e-10)


def test_monitoring_inverts_the_stage_wise_p_value():
    d = survx.gs_design(hr=0.7, alpha=0.025, sides=1, k=2)
    t = survx.gs_monitor(d, z=[1.0, 2.2])
    b = np.array([d.bounds["upper"][0], 2.2])
    p = lambda theta: sum(second(d.info, b, -9, theta))
    assert t["p_upper"][0] == pytest.approx(p(0.0), abs=1e-7)
    assert p(-math.log(t["hr_upper"][0])) == pytest.approx(0.025, abs=1e-6) and p(-math.log(t["hr_lower"][0])) == pytest.approx(0.975, abs=1e-6)


@pytest.mark.parametrize("test, extra", [("inverse_normal", {}), ("inverse_normal", {"alpha1": 0.01, "weight": 0.6}), ("fisher", {}), ("fisher", {"weight": 0.5}), ("circular", {})])
def test_the_conditional_error_integrates_to_the_level(test, extra):
    d = survx.adaptive_design(test, alpha=0.05, futility=0.5, **extra)
    a1, c = d.result["alpha1"], d.result["crit"]
    if test == "fisher":
        w = extra.get("weight", 1.0)
        own = lambda p: np.minimum(1, (c / p) ** (1 / w))
    elif test == "circular":
        own = lambda p: 1 - phi(np.sqrt(np.maximum(c * c - quantile(1 - p) ** 2, 0)))
    else:
        w = extra.get("weight", math.sqrt(0.5))
        own = lambda p: 1 - phi((c - w * quantile(1 - p)) / math.sqrt(1 - w * w))
    p = np.linspace(a1 + 1e-6, 0.5, 9)
    np.testing.assert_allclose(survx.cond_error(d, p), own(p), atol=1e-12)
    log = lambda u: own(np.exp(u)) * np.exp(u)                                                  # smooth near the left end
    assert a1 + integral(log, math.log(max(a1, 1e-14)), math.log(0.5)) == pytest.approx(0.05, abs=1e-7)


def test_conditional_power_and_reassessment():
    d = survx.adaptive_design("inverse_normal", alpha=0.025, futility=0.5)
    a = survx.adaptive_analysis(d, p1=0.1, events1=60, events2=60, hr=0.7, cp=0.8, events2_max=400)
    t, error = a.result["table"], float(survx.cond_error(d, 0.1)[0])
    effects = np.array([-math.log(0.7), N.inv_cdf(0.9) / math.sqrt(15)])
    np.testing.assert_allclose(t["conditional_power"], 1 - phi(N.inv_cdf(1 - error) - effects * math.sqrt(15)), atol=1e-12)
    np.testing.assert_allclose(t["events2_reassessed"], 4 * ((N.inv_cdf(0.8) + N.inv_cdf(1 - error)) / effects) ** 2, rtol=1e-10)
    level = survx.cp_futility(d, cp0=0.3, hr=0.7, events2=60)["p1"][0]
    assert survx.adaptive_analysis(d, p1=level, events2=60, hr=0.7).result["table"]["conditional_power"][0] == pytest.approx(0.3, abs=1e-9)


@pytest.mark.parametrize("p1, p2", [(0.06, 0.03), (0.2, 0.01), (0.4, 0.3)])
def test_the_overall_p_value_of_fisher(p1, p2):
    d = survx.adaptive_design("fisher", alpha=0.025, futility=0.5)
    a1, q = d.result["alpha1"], p1 * p2
    want = a1 + integral(lambda p: np.minimum(1, q / p), a1, max(a1, q)) + integral(lambda u: np.full(len(u), q), math.log(max(a1, q)), math.log(0.5))
    r = survx.adaptive_inference(d, p1=p1, p2=p2)
    assert r["p_value"][0] == pytest.approx(want, rel=1e-10) and (r["decision"][0] == "reject") == (want <= 0.025)


def test_the_exact_bound_has_the_level_as_its_p_value():
    d = survx.adaptive_design("inverse_normal", alpha=0.025, alpha1=0.0077)
    r = survx.adaptive_inference(d, est1=0.32, se1=0.22, est2=0.35, se2=0.15)
    c1, w = N.inv_cdf(1 - 0.0077), math.sqrt(0.5)
    for name, p in (("lower_bound", 0.025), ("estimate_median_unbiased", 0.5)):                 # Wassmer and Brannath (2016), eq. 8.7: the p-value of the hypothesis that the effect is the bound
        shift = r[name][0]
        c = w * (0.32 - shift) / 0.22 + w * (0.35 - shift) / 0.15
        assert sum(second([0.5, 1.0], [c1 - shift / 0.22, c], -9)) == pytest.approx(p, abs=1e-7)


def test_a_design_with_three_stages_is_analysed_as_a_group_sequential_one():
    d = survx.adaptive_design(k=3, boundary="pocock")
    r = survx.adaptive_inference(d, p=[0.1, 0.05])
    z = quantile(1 - np.array([0.1, 0.05]))
    c = z.sum() / math.sqrt(2)
    assert r["combined_z"][0] == pytest.approx(c, rel=1e-12)
    assert r["p_overall"][0] == pytest.approx(sum(second([1 / 3, 2 / 3], [d.result["crit"][0], c], -9)), abs=1e-7)


def test_the_increments_of_the_log_rank_statistic():
    lr, d, w = np.array([1.1, 2.0, 2.4]), np.array([60.0, 110.0, 160.0]), np.array([1.0, 1.0, 2.0])
    r = survx.adaptive_logrank(lr, d, weights=w, crit=[3, 2.5, 2.0])
    z = np.diff(np.concatenate([[0], np.sqrt(d) * lr])) / np.sqrt(np.diff(np.concatenate([[0], d])))
    np.testing.assert_allclose(r["z"], z, rtol=1e-12)
    np.testing.assert_allclose(r["z_combined"], np.cumsum(w * z) / np.sqrt(np.cumsum(w * w)), rtol=1e-12)
    np.testing.assert_allclose(r["hr"], np.exp(-2 * lr / np.sqrt(d)), rtol=1e-12)


def test_the_conditional_rejection_probability():
    d = survx.gs_design(hr=0.7, alpha=0.025, sides=1, k=2)
    info, up = d.info, d.bounds["upper"]
    want = 1 - N.cdf((up[1] * math.sqrt(info[1]) - 1.0 * math.sqrt(info[0])) / math.sqrt(info[1] - info[0]))
    assert survx.adaptive_crp(d, z=1.0)["reject"][0] == pytest.approx(want, abs=1e-10)
