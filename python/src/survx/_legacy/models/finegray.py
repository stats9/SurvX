import ctypes

import numpy as np

from ..._arrays import exp_safe as _exp, ivec, matrix, step_values, vec
from ..._errors import InvalidInputError, check
from ..._lib import core_version, lib
from ...references import references
from ..results import Table, decode_flags
from .cox import _fit_info


class FineGray:
    """Fine-Gray subdistribution hazard regression.

    `cause`: 0 censored, `interest` the event of interest, other values competing events.
    Standard errors come from the robust (sandwich) variance of Fine and Gray (1999).
    Fitted attributes: coef_, cov_ (robust), cov_model_, std_err_, z_, p_values_, subhazard_ratio_.
    """

    references = references(("fine_gray1999",))

    def __init__(self, max_iter=50, tol=1e-9):
        self.max_iter, self.tol = int(max_iter), float(tol)

    def fit(self, X, time, cause, *, interest=1, feature_names=None):
        Xa, names = matrix(X)
        n, p = Xa.shape
        t = vec(time, "time", n)
        c = ivec(cause, "cause", n)
        beta, vm, vr = np.zeros(p), np.zeros(p * p), np.zeros(p * p)
        info = _fit_info()
        check(lib.sc_finegray(n, p, t, c, Xa, int(interest), self.max_iter, self.tol,
                              beta, vm, vr, ctypes.byref(info)), "finegray")
        self.n_, self.p_, self.interest_ = n, p, int(interest)
        self.feature_names_ = list(feature_names) if feature_names is not None else (
            names or [f"x{j + 1}" for j in range(p)])
        self.coef_ = beta
        self.cov_model_ = vm.reshape(p, p)
        self.cov_ = vr.reshape(p, p)
        self.std_err_ = np.sqrt(np.diag(self.cov_))
        self.z_ = self.coef_ / self.std_err_
        self.p_values_ = np.array([lib.sc_pchisq_upper(float(z) ** 2, 1.0) for z in self.z_])
        with np.errstate(over="ignore"):
            self.subhazard_ratio_ = np.exp(self.coef_)
        self.loglik_null_, self.loglik_ = info.loglik_init, info.loglik
        self.converged_ = bool(info.converged)
        self.flags_ = decode_flags(info.flags)
        self.n_events_, self.iterations_ = info.n_events, info.iterations
        self.core_version_ = core_version
        self._data = (t, c, Xa)
        self._baseline = None
        return self

    def summary(self, level=0.95):
        q = lib.sc_qnorm(0.5 + level / 2.0)
        lo, hi = self.coef_ - q * self.std_err_, self.coef_ + q * self.std_err_
        return Table({"coef": self.coef_, "shr": self.subhazard_ratio_, "se": self.std_err_, "z": self.z_,
                      "p": self.p_values_, "shr_lower": _exp(lo), "shr_upper": _exp(hi)},
                     index=self.feature_names_)

    def predict_cif(self, X_new, times):
        """Cumulative incidence of the event of interest at `times`, one row per row of X_new."""
        Xn, _ = matrix(X_new, "X_new")
        if Xn.shape[1] != self.p_:
            raise InvalidInputError(f"X_new has {Xn.shape[1]} columns, expected {self.p_}")
        if self._baseline is None:
            t, c, Xa = self._data
            n = self.n_
            ot, oh = np.empty(n), np.empty(n)
            m = np.zeros(1, dtype=np.int32)
            check(lib.sc_finegray_baseline(n, self.p_, t, c, Xa, self.interest_, self.coef_, None,
                                           ot, oh, m), "finegray_baseline")
            k = int(m[0])
            self._baseline = (ot[:k].copy(), oh[:k].copy())
        bt, bh = self._baseline
        lp = np.ascontiguousarray(Xn @ self.coef_)
        n_new, m = Xn.shape[0], bt.shape[0]
        out = np.empty(n_new * m)
        check(lib.sc_predict_from_cumhaz(m, np.ascontiguousarray(bh), n_new, lp, 1, out), "predict")
        return step_values(bt, out.reshape(n_new, m).T, times, 0.0).T
