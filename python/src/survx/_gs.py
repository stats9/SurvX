"""Calls of the core for group-sequential and adaptive designs (r/R/gs_core.R): layout only, every number comes from ``sc_gs_*`` and ``sc_ad_*``."""
import numpy as np

from ._errors import InvalidInputError, check
from ._lib import lib

SPENDING, CONSTANT = 0, 1                                                                        # the kinds of parent test of rci()


def _in(x):
    return None if x is None else np.array(x, dtype=np.float64, ndmin=1)


def _out(*sizes):
    return [np.empty(n) for n in sizes]


def spend(family, par, alpha, t):
    t, (out,) = _in(t), _out(len(t))
    check(lib.sc_gs_spend(family, par, alpha, len(t), t, out), "spending function")
    return out


def probs(info, a, b, theta=0.0, inner=None, r=18):
    """Probabilities of leaving above and below at each analysis, and of ending in the inner wedge."""
    k = len(info)
    up, lo, mid = _out(k, k, k)
    check(lib.sc_gs_probs(k, _in(info), _in(a), _in(b), inner and _in(inner["lower"]), inner and _in(inner["upper"]), theta, r, up, lo, mid), "crossing probabilities")
    return up, lo, mid


def bounds_spend(info, cum_spend, two_sided=False, r=18):
    b, a = _out(len(info), len(info))
    check(lib.sc_gs_bounds_spend(len(info), _in(info), int(two_sided), _in(cum_spend), r, b, a), "boundaries from spending")
    return {"upper": b, "lower": a}


def bounds_beta(info, theta, cum_alpha, cum_beta, mode, r=18):
    b, a = _out(len(info), len(info))
    end = np.zeros(1, dtype=np.int32)
    check(lib.sc_gs_bounds_beta(len(info), _in(info), mode, theta, _in(cum_alpha), _in(cum_beta), r, b, a, end), "boundaries with futility")
    return {"upper": b, "lower": a, "kend": int(end[0])}


def imax(frac, theta, cum_alpha, cum_beta, mode, r=18):
    out, = _out(1)
    check(lib.sc_gs_imax(len(frac), _in(frac), mode, theta, _in(cum_alpha), _in(cum_beta), r, out), "maximum information")
    return float(out[0])


def imax_fixed(frac, theta, shape, free, alpha_tail, beta, two_sided=False, r=18):
    out, b = _out(1, len(frac))
    check(lib.sc_gs_imax_fixed(len(frac), _in(frac), int(two_sided), theta, _in(shape), np.array(free, dtype=np.int32), alpha_tail, beta, r, out, b),
          "maximum information of a fixed family")
    return float(out[0]), b


def info_events(x, q, to_info):
    """Information of a log-rank statistic from the events (to_info True), or the events from the information."""
    v, (out,) = _in(x), _out(np.size(x))
    check(lib.sc_gs_info_events(len(v), v, q, int(to_info), out), "information and events")
    return out if np.ndim(x) else float(out[0])


def survival(mode, x, h, loss, hr, q, accrual, followup, exact, n_total=1.0):
    """mode 0: calendar times of given events; 1: events at given times; 2: as 0, the number of subjects from the final events."""
    x = _in(x)
    k = len(x)
    events, times, enrolled, n = _out(k, k, k, 1)
    rc = lib.sc_gs_survival(mode, k, x, len(h["cut"]), _in(h["cut"]), _in(h["rate"]), np.full(len(h["cut"]), loss, dtype=np.float64) if loss > 0 else None, hr, q, accrual, followup,
                            int(exact), n_total, events, times, enrolled, n)
    if rc == -3:
        raise InvalidInputError("the planned events are not reached by the end of follow-up")
    check(rc, "calendar times of the analyses")
    return {"events": events, "times": times, "enrolled": enrolled, "n": float(n[0])}


def expected(info, a, b, theta, quantities, inner=None, r=18):
    """Expected values of the quantities (one row for each) at the end of the trial, and the probability of stopping at each analysis."""
    qty = np.ascontiguousarray(np.vstack(quantities), dtype=np.float64)
    out, stop = _out(len(qty), len(info))
    check(lib.sc_gs_expected(len(info), _in(info), _in(a), _in(b), inner and _in(inner["lower"]), inner and _in(inner["upper"]), theta, r, len(qty), qty.reshape(-1), out, stop),
          "expected quantities")
    return out, stop


def scales(info, z, null_log_hr=0.0):
    """One-sided p-values and hazard ratios of statistics."""
    z = _in(z)
    p, hr = _out(len(z), len(z))
    check(lib.sc_gs_scales(len(z), _in(info), z, null_log_hr, p, hr), "boundary scales")
    return p, hr


def condpower(info, z, info_final, crit, sides, predictive=False, theta=None):
    out, = _out(len(z))
    check(lib.sc_gs_condpower(len(z), _in(info), _in(z), info_final, crit, sides, int(predictive), np.zeros(len(z)) if theta is None else _in(theta), out), "conditional power")
    return out


def curtail(info, info_final, crit, sides, predictive, accept, theta, gamma):
    out, = _out(len(info))
    check(lib.sc_gs_curtail(len(info), _in(info), info_final, crit, sides, int(predictive), int(accept), theta, gamma, out), "curtailment boundary")
    return out


def stagewise(info, a, b, z, level, r=18):
    out, = _out(7)
    check(lib.sc_gs_stagewise(len(info), _in(info), _in(a), _in(b), z, level, r, out), "stage-wise analysis")
    return dict(zip(("p_upper", "p_lower", "p_two", "mle", "mue", "ci_lo", "ci_hi"), out.tolist()))


def rci(info, at, kind, family, par, frac, shape, free, alpha, z, r=18):
    out, = _out(2)
    check(lib.sc_gs_rci(len(info), at, _in(info), kind, family, par, _in(frac), _in(shape), np.array(free, dtype=np.int32), alpha, z, r, out), "repeated confidence interval")
    return out.tolist()


# ---- adaptive designs
def fisher_levels(k, mode, alpha, futility, cum_alpha=None):
    """Critical values and stage-wise errors of Fisher's product test with k stages."""
    c, P = _out(k, k)
    rc = lib.sc_ad_fisher_k(k, mode, alpha, _in(futility), np.full(k, alpha) if cum_alpha is None else _in(cum_alpha), c, P)
    if rc != 0:
        raise InvalidInputError(f"no multi-stage Fisher design with these arguments (code {rc})")
    return c, P


def levels(test, mode, alpha, futility, alpha1, weight, r=18):
    """First-stage level, critical value and second-stage level, or None when no design has these arguments."""
    out, = _out(3)
    rc = lib.sc_ad_levels(test, mode, alpha, futility, alpha1, weight, r, out)
    if rc == -3:
        return None
    check(rc, "levels of the adaptive design")
    return dict(zip(("alpha1", "crit", "alpha2"), out.tolist()))


def cef(test, p1, alpha1, futility, crit, weight):
    out, = _out(len(p1))
    check(lib.sc_ad_cef(test, len(p1), _in(p1), alpha1, futility, crit, weight, out), "conditional error function")
    return out


def rejection_given(info, a, b, at, z, theta, r=18):
    """Probabilities of crossing the upper and the lower boundaries after analysis `at`, given the statistic there."""
    out, = _out(2)
    check(lib.sc_ad_crp_gs(len(info), _in(info), _in(a), _in(b), at, z, theta, r, out), "conditional rejection probability")
    return out.tolist()


def second_stage_power(a, theta, info2):
    out, = _out(len(info2))
    check(lib.sc_ad_condpower(len(info2), np.full(len(info2), a), _in(theta), _in(info2), out), "conditional power")
    return out


def reassess(a, theta, cp, low, high):
    info, achieved = _out(len(theta), len(theta))
    check(lib.sc_ad_reassess(len(theta), np.full(len(theta), a), _in(theta), cp, low, high, info, achieved), "re-assessment of the second-stage information")
    return info, achieved


def cef_inverse(test, cp0, theta, info2, alpha1, futility, crit, weight):
    a, p1 = _out(len(cp0), len(cp0))
    check(lib.sc_ad_cef_inv(test, len(cp0), _in(cp0), _in(theta), _in(info2), alpha1, futility, crit, weight, a, p1), "futility level from the conditional power")
    return a, p1


def pvalues(test, alpha, alpha1, futility, weight, r, p1, p2):
    stage, rep1, rep2 = _out(len(p1), len(p1), len(p1))
    check(lib.sc_ad_pvalue(test, alpha, alpha1, futility, weight, r, len(p1), _in(p1), _in(p2), stage, rep1, rep2), "overall and repeated p-values of the adaptive design")
    return stage, rep1, rep2


def lower_bounds(test, alpha, alpha1, futility, weight, r, gamma, est1, se1, est2, se2):
    n = len(est1)
    exact, rep1, rep2 = _out(n, n, n)
    check(lib.sc_ad_bound(test, alpha, alpha1, futility, weight, r, gamma, n, _in(est1), _in(se1), _in(est2), _in(se2), exact, rep1, rep2), "confidence bounds of the adaptive design")
    return exact, rep1, rep2


def estimates(est1, se1, est2, se2, w1, rho):
    n = len(est1)
    ml, fixed, adaptive = _out(n, n, n)
    check(lib.sc_ad_estimates(n, _in(est1), _in(se1), _in(est2), _in(se2), w1, rho, ml, fixed, adaptive), "point estimates of the adaptive design")
    return ml, fixed, adaptive


def stage_statistics(lr, d, ratio, weights, planned, crit):
    """Stage-wise statistics of a survival trial with the inverse normal combination, the hazard ratios and the repeated intervals."""
    K = len(lr)
    out = _out(*[K] * 8)
    check(lib.sc_ad_surv(K, _in(lr), _in(d), _in(ratio), _in(weights), _in(planned), _in(crit), *out), "stage-wise statistics of the survival trial")
    return dict(zip(("z", "p", "z_combined", "hr", "est", "se", "lower", "upper"), out))
