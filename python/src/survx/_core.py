"""Thin calls of small core functions used by several modules: arrays in, arrays out, no computation in Python (ADR-010)."""
import numpy as np

from ._errors import check
from ._lib import lib

SUM, MEAN, MAXABS, MAX, MIN = 0, 1, 2, 3, 4


def reduce(code, x, na_rm=False):
    """sum, mean, max |x|, max or min of a vector."""
    x = np.ascontiguousarray(x, dtype=np.float64)
    out = np.empty(1)
    check(lib.sc_reduce(code, len(x), x, int(na_rm), out), "computation")
    return float(out[0])


def quantile(x, probs, kind=7):
    """stats::quantile() of type 1 or 7 with missing values dropped."""
    x, probs = np.ascontiguousarray(x, dtype=np.float64), np.ascontiguousarray(probs, dtype=np.float64)
    out = np.empty(len(probs))
    check(lib.sc_quantile(len(x), x, len(probs), probs, kind, out), "quantile")
    return out


def seq(start, stop, length):
    """seq(start, stop, length.out = length)."""
    out, m = np.empty(max(length, 1)), np.zeros(1, dtype=np.int32)
    check(lib.sc_grid(0, float(start), float(stop), 0.0, int(length), int(length), out, m), "grid")
    return out[: int(m[0])]


def group_means(x, code, ng):
    """The mean of x in every group; code: 0 .. ng-1."""
    x, code, out = np.ascontiguousarray(x, dtype=np.float64), np.ascontiguousarray(code, dtype=np.int32), np.empty(ng)
    check(lib.sc_group_means(len(x), code, x, ng, out), "group means")
    return out


def cumulate(x):
    """The running sums of a vector."""
    x = np.ascontiguousarray(x, dtype=np.float64)
    out = np.empty(len(x))
    check(lib.sc_cumsum_rows(1, len(x), x, -1.0, out), "running sums")
    return out


def resample(n, B, seed):
    """B samples (rows) of 0 .. n-1 with replacement from the generator of the core (rng = "core" in R)."""
    out = np.empty(n * B, dtype=np.int32)
    check(lib.sc_resample(seed, n, B, out), "resampling")
    return out.reshape(B, n)


def pretty(low, high, n=5):
    """pretty(c(low, high), n)."""
    out, m = np.empty(max(8 * int(n), 64)), np.zeros(1, dtype=np.int32)
    check(lib.sc_grid(2, float(low), float(high), 0.0, int(n), len(out), out, m), "grid")
    return out[: int(m[0])].copy()


def step_at(x, y, at, left=0.0):
    """The right-continuous step function with the values y from the times x on, `left` before the first one."""
    x, y, at = (np.ascontiguousarray(v, dtype=np.float64) for v in (x, y, np.atleast_1d(at)))
    if not len(x):
        return np.full(len(at), left)
    out = np.empty(len(at))
    check(lib.sc_step_at(len(x), x, y, len(at), at, float(left), out), "step function")
    return out


def n_at_risk(time, at):
    """The number of values of `time` that are at least `at`, for every element of `at`."""
    time, at = np.ascontiguousarray(time, dtype=np.float64), np.ascontiguousarray(np.atleast_1d(at), dtype=np.float64)
    out = np.empty(len(at))
    check(lib.sc_count_at_risk(len(time), time, len(at), at, out), "numbers at risk")
    return out


def cif_interval(F, se, zq):
    """Confidence limits of a cumulative incidence on the log(-log) scale; arrays of any shape."""
    F, se = np.ascontiguousarray(F, dtype=np.float64), np.ascontiguousarray(se, dtype=np.float64)
    lower, upper = np.empty(F.size), np.empty(F.size)
    check(lib.sc_cif_interval(F.size, F.reshape(-1), se.reshape(-1), zq, lower, upper), "confidence interval")
    return lower.reshape(F.shape), upper.reshape(F.shape)


def stream(seed, k):
    """The seed of the random stream k = 0, 1, ... of a call (ADR-038). Seeds up to 2**31 - 1 give the streams of R; a larger one is first
    taken to that range by the generator of the core."""
    if seed > 2 ** 31 - 1:
        first = np.zeros(1, dtype=np.int32)
        check(lib.sc_sim_seeds(1, seed, first), "stream seed")
        seed = int(first[0])
    out = np.zeros(1, dtype=np.int32)
    check(lib.sc_seed_stream(seed, k, out), "stream seed")
    return int(out[0])


VARIANCES = ("greenwood", "aalen", "ij")


def aalen_johansen(entry, time, status, K, variance):
    """Event times, survival, and the cumulative incidences of the causes 1 to K with their standard errors (times in rows)."""
    n = len(time)
    t, surv, cif, se, m = np.empty(n), np.empty(n), np.empty(n * K), np.empty(n * K), np.zeros(1, dtype=np.int32)
    check(lib.sc_aalen_johansen_ext(n, entry, time, status, K, VARIANCES.index(variance), t, surv, cif, se, m), "aj")
    k = int(m[0])
    return t[:k].copy(), surv[:k].copy(), cif[:k * K].reshape(k, K), se[:k * K].reshape(k, K)


def wald(est, se, zq, expo=False):
    """Limits, z and p-value of estimates, and with expo also their exponentials: a dict of arrays."""
    est, se = np.ascontiguousarray(est, dtype=np.float64), np.ascontiguousarray(se, dtype=np.float64)
    n = len(est)
    out = [np.empty(n) for _ in range(7)]
    check(lib.sc_wald_table(n, est, se, zq, np.full(n, int(expo), dtype=np.int32), *out), "Wald table")
    return dict(zip(("lower", "upper", "z", "p", "exp_estimate", "exp_lower", "exp_upper"), out))


# ---------------------------------------------------------------------------------------------- regression models
def linpred(X, beta, offset=None):
    """X beta + offset, one value per row."""
    out = np.empty(X.shape[0])
    check(lib.sc_linpred(*X.shape, np.ascontiguousarray(X), offset, beta, out), "linear predictor")
    return out


def centred(X, betas, Xn=None):
    """The rows X of a fit and new rows as they enter a prediction exp(x'b) H0: measured from the means of X where the covariates lie far from 0 (a calendar
    year, say), because the baseline at x = 0 is then below the smallest number. betas: one coefficient vector, or a list with one per cause."""
    X, betas = np.ascontiguousarray(X, dtype=np.float64), np.concatenate(betas) if isinstance(betas, list) else betas
    n, p = X.shape
    new = np.empty((0, p)) if Xn is None else np.ascontiguousarray(Xn, dtype=np.float64)
    if not p:
        return X, new
    a, b, shifted = np.empty((n, p)), np.empty(new.shape), np.zeros(1, dtype=np.int32)
    check(lib.sc_center_covariates(n, p, X, len(betas) // p, betas, len(new), new, a, b, shifted), "covariates of the prediction")
    return (a, b) if shifted[0] else (X, new)


def ph_predict(X, beta, H, offset=None, cif=False):
    """Survival (or cumulative incidence) of the rows of X from the cumulative baseline H: one value per time, or one row per row of X."""
    H, nr = np.ascontiguousarray(H, dtype=np.float64), X.shape[0]
    nt = H.shape[-1]
    out = np.empty(nr * nt)
    check(lib.sc_ph_predict(int(cif), nr, X.shape[1], np.ascontiguousarray(X), offset, beta, nt, H.reshape(-1), int(H.ndim == 2), out), "prediction")
    return out.reshape(nr, nt)


def col_means(M):
    M = np.ascontiguousarray(M, dtype=np.float64)
    out = np.empty(M.shape[1])
    check(lib.sc_means(*M.shape, M.reshape(-1), 0, 0, out), "means")
    return out


def se_of(V):
    """The square roots of the diagonal of a covariance matrix."""
    out = np.empty(len(V))
    check(lib.sc_se_diag(len(V), np.ascontiguousarray(V, dtype=np.float64), out), "standard errors")
    return out


def lr_test(ll1, ll0, df):
    """Twice the difference of the log-likelihoods and its chi-square p-value; vectors of one length."""
    ll1, ll0, df = (np.atleast_1d(np.ascontiguousarray(v, dtype=np.float64)) for v in (ll1, ll0, df))
    stat, p = np.empty(len(df)), np.empty(len(df))
    check(lib.sc_lr_test(len(df), ll1, ll0, df, stat, p), "likelihood ratio test")
    return stat, p


def info_criteria(loglik, k, nobs):
    """AIC and BIC."""
    aic, bic = np.empty(1), np.empty(1)
    check(lib.sc_info_criteria(1, np.array([loglik]), np.array([float(k)]), np.array([float(nobs)]), aic, bic), "information criteria")
    return float(aic[0]), float(bic[0])


def log_limits(est, se, zq):
    """Limits of positive quantities from their intervals on the log scale; numbers for a number."""
    e, s = (np.atleast_1d(np.ascontiguousarray(v, dtype=np.float64)) for v in (est, se))
    lower, upper = np.empty(len(e)), np.empty(len(e))
    check(lib.sc_log_limits(len(e), e, s, zq, lower, upper), "confidence limits")
    return (float(lower[0]), float(upper[0])) if np.ndim(est) == 0 else (lower, upper)
