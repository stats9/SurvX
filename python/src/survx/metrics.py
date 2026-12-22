"""brier_score(), auc_t() and calibration(): ports of r/R/metrics.R (prediction performance at a horizon t)."""
import math

import numpy as np

from ._errors import InvalidInputError, check
from ._lib import lib
from ._validate import finite, numeric_vector, same_length, scalar, status_cause, whole
from .results import NamedVector, Table

# the 23 columns of sc_assess, in the order of .assess_cols in r/R/assess.R
ASSESS_COLS = ("brier", "brier_null", "ipa", "auc", "calib_error", "brier_se", "auc_se", "oe", "oe_lower", "oe_upper",
               "ici", "e50", "e90", "brier_diff", "brier_diff_se", "brier_diff_p", "auc_diff", "auc_diff_se",
               "auc_diff_p", "brier_lower", "brier_upper", "auc_lower", "auc_upper")


def _inputs(time, status, risk, t, cause, need_finite_t):
    tm = numeric_vector(time, "time")
    n = len(tm)
    if n == 0:
        raise InvalidInputError("time is empty: at least one subject is needed")
    r = numeric_vector(risk, "risk")
    if len(r) != n:
        raise InvalidInputError("risk must have one value per subject")
    c = status_cause(status, "status", n)
    finite(tm, "time")
    finite(r, "risk")
    tt = scalar(t, "t")
    if math.isnan(tt) or (need_finite_t and not math.isfinite(tt)):
        raise InvalidInputError("t must be a finite number" if need_finite_t else "t must be a number, not missing")
    return tm, c, r, tt, whole(cause, "cause", 1)


def _level(level):
    lv = scalar(level, "level")
    if not (0.0 < lv < 1.0):
        raise InvalidInputError(f"level must be a number strictly between 0 and 1, got {lv!r}")
    return lv


def _assess(time, c, risk, t, interest, groups=10, level=0.95):
    """All prediction measures of one model at one time (.sx_assess of R): a dict by column name (NaN: not defined)."""
    z = lib.sc_qnorm(1.0 - (1.0 - level) / 2.0)
    out, ref = np.zeros(len(ASSESS_COLS)), np.zeros(1, dtype=np.int32)
    check(lib.sc_assess(len(time), time, c, interest, 1, np.array([t]), 1, np.ascontiguousarray(risk), groups, z, out, ref, None, 7, None, None, 0, 0, None, None),
          "prediction measures")
    return dict(zip(ASSESS_COLS, out.tolist()))


def brier_score(time, status, risk, t, cause=1, se=False):
    """IPCW Brier score at time t of the predicted risks `risk` of cause `cause` (status 0 censored, 1, 2, ...).

    Returns a named vector brier, brier_null (Aalen-Johansen prediction for everyone) and ipa = 1 - brier /
    brier_null, plus `se` (influence-function standard error, censoring weights taken as known) when se is true.
    """
    tm, c, r, tt, interest = _inputs(time, status, risk, t, cause, need_finite_t=bool(se))
    b, b0, ipa = np.zeros(1), np.zeros(1), np.zeros(1)
    check(lib.sc_brier(len(tm), tm, c, interest, r, tt, b, b0, ipa), "brier_score")
    vals, names = [b[0], b0[0], ipa[0]], ["brier", "brier_null", "ipa"]
    if se:
        vals.append(_assess(tm, c, r, tt, interest)["brier_se"])
        names.append("se")
    return NamedVector(vals, names)


def auc_t(time, status, risk, t, cause=1, se=False, level=0.95):
    """Time-dependent AUC at time t (Blanche et al. 2013, subjects with a competing event are controls).

    Returns the AUC as a float; with se=True a named vector auc, se, lower, upper (confidence level `level`)."""
    tm, c, r, tt, interest = _inputs(time, status, risk, t, cause, need_finite_t=bool(se))
    auc = np.zeros(1)
    check(lib.sc_auc(len(tm), tm, c, interest, r, tt, auc), "auc_t")
    if not se:
        return float(auc[0])
    a = _assess(tm, c, r, tt, interest, level=_level(level))
    return NamedVector([auc[0], a["auc_se"], a["auc_lower"], a["auc_upper"]], ["auc", "se", "lower", "upper"])


def calibration(time, status, risk, t, cause=1, groups=10, level=0.95):
    """Calibration at time t: subjects are put in `groups` risk groups (equal sizes by rank of the predicted
    risk) and the mean predicted risk is compared with the Aalen-Johansen risk of the group.

    Returns a Table (group, n, predicted, observed) with attrs: error (size-weighted mean absolute difference),
    oe (observed/expected, lower, upper), ici, e50, e90, smooth (Table of predicted and calibrated risk, or None)."""
    tm, c, r, tt, interest = _inputs(time, status, risk, t, cause, need_finite_t=True)
    g = whole(groups, "groups", 1)
    lv = _level(level)
    n = len(tm)
    pred, obs, size = np.zeros(g), np.zeros(g), np.zeros(g)
    err, m = np.zeros(1), np.zeros(1, dtype=np.int32)
    check(lib.sc_calibration(n, tm, c, interest, r, tt, g, pred, obs, size, err, m, None), "calibration")
    k = int(m[0])
    a = _assess(tm, c, r, tt, interest, g, lv)
    observed, sm = np.zeros(n), np.zeros(3)
    rc = lib.sc_smooth_calibration(n, tm, c, interest, r, tt, observed, sm, None, 0, None, None)
    if rc < 0:
        check(rc, "calibration")
    o = np.argsort(r, kind="stable")
    smooth = Table({"predicted": r[o], "observed": observed[o]}) if rc == 0 else None
    return Table({"group": np.arange(1, k + 1), "n": size[:k], "predicted": pred[:k], "observed": obs[:k]},
                 attrs={"error": float(err[0]), "oe": np.array([a["oe"], a["oe_lower"], a["oe_upper"]]),
                        "ici": a["ici"], "e50": a["e50"], "e90": a["e90"], "smooth": smooth})
