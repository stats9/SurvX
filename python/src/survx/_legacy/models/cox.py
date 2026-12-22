import numpy as np

from ..._arrays import exp_safe as _exp, codes, ivec, matrix, step_values, vec
from ..._errors import InvalidInputError, check
from ..._lib import core_version, lib
from ...references import references
from ..results import Table, decode_flags

TIES = {"breslow": 0, "efron": 1}


def _fit_info():
    from ..._marshal import FitInfo
    return FitInfo()


class CoxPH:
    """Cox proportional hazards regression.

    Supports Efron or Breslow ties, case weights, strata (separate baseline hazards) and delayed
    entry (left truncation, time-varying covariates as (entry, time] rows).

    Fitted attributes: coef_, cov_, std_err_, z_, p_values_, hazard_ratio_, loglik_, loglik_null_,
    converged_, flags_, n_events_, iterations_, feature_names_.
    """

    references = references(("cox1972", "breslow1974", "efron1977", "andersen_gill1982"))

    def __init__(self, ties="efron", max_iter=50, tol=1e-9):
        if ties not in TIES:
            raise InvalidInputError(f"ties must be one of {sorted(TIES)}")
        self.ties, self.max_iter, self.tol = ties, int(max_iter), float(tol)

    def fit(self, X, time, event, *, weights=None, strata=None, entry=None, feature_names=None):
        Xa, names = matrix(X)
        n, p = Xa.shape
        t = vec(time, "time", n)
        e = ivec(event, "event", n)
        w = vec(weights, "weights", n, optional=True)
        en = vec(entry, "entry", n, optional=True)
        st = None
        if strata is not None:
            st, self.strata_labels_ = codes(strata, "strata", n)
        beta, var = np.zeros(p), np.zeros(p * p)
        info = _fit_info()
        import ctypes
        check(lib.sc_coxph_ext(n, p, en, t, e, st, Xa, w, None, TIES[self.ties], self.max_iter, self.tol,
                               beta, var, ctypes.byref(info)), "coxph")
        self.n_, self.p_ = n, p
        self.feature_names_ = list(feature_names) if feature_names is not None else (
            names or [f"x{j + 1}" for j in range(p)])
        self.coef_ = beta
        self.cov_ = var.reshape(p, p)
        self.std_err_ = np.sqrt(np.diag(self.cov_))
        self.z_ = self.coef_ / self.std_err_
        self.p_values_ = np.array([lib.sc_pchisq_upper(float(z) ** 2, 1.0) for z in self.z_])
        with np.errstate(over="ignore"):
            self.hazard_ratio_ = np.exp(self.coef_)
        self.loglik_null_, self.loglik_ = info.loglik_init, info.loglik
        self.converged_ = bool(info.converged)
        self.flags_ = decode_flags(info.flags)
        self.n_events_, self.iterations_ = info.n_events, info.iterations
        self.core_version_ = core_version
        self._data = (en, t, e, st, Xa, w)
        self._baseline = None
        return self

    def summary(self, level=0.95):
        q = lib.sc_qnorm(0.5 + level / 2.0)
        lo, hi = self.coef_ - q * self.std_err_, self.coef_ + q * self.std_err_
        return Table({"coef": self.coef_, "hr": self.hazard_ratio_, "se": self.std_err_, "z": self.z_,
                      "p": self.p_values_, "hr_lower": _exp(lo), "hr_upper": _exp(hi)},
                     index=self.feature_names_)

    def baseline_cumhaz(self):
        """Baseline cumulative hazard at covariate value 0: (time, cumhaz, stratum code)."""
        if self._baseline is None:
            en, t, e, st, Xa, w = self._data
            n = self.n_
            ot, oh = np.empty(n), np.empty(n)
            os_ = np.empty(n, dtype=np.int32)
            m = np.zeros(1, dtype=np.int32)
            check(lib.sc_coxph_ext_baseline(n, self.p_, en, t, e, st, Xa, w, None, TIES[self.ties],
                                            self.coef_, None, ot, oh, os_, m), "coxph_baseline")
            k = int(m[0])
            self._baseline = (ot[:k].copy(), oh[:k].copy(), os_[:k].copy())
        return self._baseline

    def predict_survival(self, X_new, times, stratum=0):
        """S(t | x) at `times`; `stratum` is the code of the stratum (0 when unstratified)."""
        Xn, _ = matrix(X_new, "X_new")
        if Xn.shape[1] != self.p_:
            raise InvalidInputError(f"X_new has {Xn.shape[1]} columns, expected {self.p_}")
        bt, bh, bs = self.baseline_cumhaz()
        sel = bs == stratum
        if not sel.any():
            raise InvalidInputError(f"stratum {stratum} not found")
        bt, bh = bt[sel], bh[sel]
        lp = np.ascontiguousarray(Xn @ self.coef_)
        n_new, m = Xn.shape[0], bt.shape[0]
        out = np.empty(n_new * m)
        check(lib.sc_predict_from_cumhaz(m, np.ascontiguousarray(bh), n_new, lp, 0, out), "predict")
        return step_values(bt, out.reshape(n_new, m).T, times, 1.0).T
