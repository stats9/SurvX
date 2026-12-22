import numpy as np

from ..._arrays import ivec, step_values, vec
from ..._errors import check
from ..._lib import core_version, lib
from ...references import references
from ..results import RMSTResult, Table


class KaplanMeier:
    """Kaplan-Meier estimator with Greenwood standard errors and optional case weights.

    Fitted attributes: time_, n_risk_, n_event_, survival_, std_err_ (standard error of S(t)).
    """

    references = references(("kaplan_meier1958", "greenwood1926"))

    def fit(self, time, event, weights=None):
        t = vec(time, "time")
        n = t.shape[0]
        e = ivec(event, "event", n)
        w = vec(weights, "weights", n, optional=True)
        ot, onr, one, os_, ose = (np.empty(n) for _ in range(5))
        m = np.zeros(1, dtype=np.int32)
        check(lib.sc_kaplan_meier(n, t, e, w, ot, onr, one, os_, ose, m), "kaplan_meier")
        k = int(m[0])
        self.time_, self.n_risk_, self.n_event_, self.survival_, self.std_err_ = (
            a[:k].copy() for a in (ot, onr, one, os_, ose))
        self.core_version_ = core_version
        return self

    def survival_at(self, times):
        return step_values(self.time_, self.survival_[:, None], times, 1.0)[..., 0]

    def to_table(self):
        return Table({"time": self.time_, "n_risk": self.n_risk_, "n_event": self.n_event_,
                      "survival": self.survival_, "std_err": self.std_err_})

    def to_frame(self):
        return self.to_table().to_frame()


class NelsonAalen:
    """Nelson-Aalen cumulative hazard. Fitted attributes: time_, cumhaz_, std_err_."""

    references = references(("nelson1972", "aalen1978"))

    def fit(self, time, event, weights=None):
        t = vec(time, "time")
        n = t.shape[0]
        e = ivec(event, "event", n)
        w = vec(weights, "weights", n, optional=True)
        ot, oh, ose = (np.empty(n) for _ in range(3))
        m = np.zeros(1, dtype=np.int32)
        check(lib.sc_nelson_aalen(n, t, e, w, ot, oh, ose, m), "nelson_aalen")
        k = int(m[0])
        self.time_, self.cumhaz_, self.std_err_ = (a[:k].copy() for a in (ot, oh, ose))
        self.core_version_ = core_version
        return self

    def cumhaz_at(self, times):
        return step_values(self.time_, self.cumhaz_[:, None], times, 0.0)[..., 0]

    def to_frame(self):
        return Table({"time": self.time_, "cumhaz": self.cumhaz_, "std_err": self.std_err_}).to_frame()


class AalenJohansen:
    """Aalen-Johansen estimator of the cumulative incidence of K competing causes.

    `cause`: 0 censored, 1..K causes. Fitted attributes: time_, survival_ (m,), cif_ (m, K),
    std_err_ (m, K).
    """

    references = references(("aalen_johansen1978",))

    def fit(self, time, cause, n_causes=None):
        t = vec(time, "time")
        n = t.shape[0]
        c = ivec(cause, "cause", n)
        K = int(n_causes) if n_causes is not None else int(c.max(initial=0))
        ot, os_ = np.empty(n), np.empty(n)
        cif, se = np.empty(n * max(K, 1)), np.empty(n * max(K, 1))
        m = np.zeros(1, dtype=np.int32)
        check(lib.sc_aalen_johansen(n, t, c, K, ot, os_, cif, se, m), "aalen_johansen")
        k = int(m[0])
        self.n_causes_ = K
        self.time_ = ot[:k].copy()
        self.survival_ = os_[:k].copy()
        self.cif_ = cif[:k * K].reshape(k, K).copy()
        self.std_err_ = se[:k * K].reshape(k, K).copy()
        self.core_version_ = core_version
        return self

    def cif_at(self, times):
        return step_values(self.time_, self.cif_, times, 0.0)


def rmst(time, event, tau):
    """Restricted mean survival time on [0, tau] with its standard error."""
    t = vec(time, "time")
    n = t.shape[0]
    e = ivec(event, "event", n)
    mean, se = np.zeros(1), np.zeros(1)
    check(lib.sc_rmst(n, t, e, float(tau), mean, se), "rmst")
    return RMSTResult(float(mean[0]), float(se[0]), float(tau),
                      references(("irwin1949", "royston_parmar2013")), core_version)
