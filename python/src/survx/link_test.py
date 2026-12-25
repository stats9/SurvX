"""link_test(): Wald, likelihood ratio and score tests of the link of a direct model of the cumulative incidence (r/R/link_test.R)."""
from dataclasses import replace

import numpy as np

from . import _core, _ew, _render
from ._args import public
from ._errors import ConvergenceError, InvalidInputError, InvalidTypeError, SurvXError, check, warn
from ._lib import lib
from ._result import Result
from ._settings import Record
from .directcif import DirectCIFFit, _fit
from .results import Table

NULLS = ("PH", "PO")
COLUMNS = ("cause", "alpha", "se", "null", "df", "wald", "p_wald", "lr", "p_lr", "score", "p_score", "score_type", "converged")
NONE = (float("nan"),) * 2


def _statistic(rc, stat, p, what, lost):
    """Statistic and p-value; missing for the return codes in lost (a matrix that is not positive definite)."""
    if rc in lost:
        return NONE
    check(rc, what)
    return float(stat[0]), float(p[0])


def _wald(theta, V, at, value):
    stat, p = np.empty(1), np.empty(1)
    rc = lib.sc_wald_subset(len(theta), theta, np.ascontiguousarray(V), len(at), np.array(at, dtype=np.int32), np.full(len(at), value), stat, p)
    return _statistic(rc, stat, p, "link_test (Wald)", (-2, -4))


def _restricted(fit, causes, value, max_iter=500, tol=1e-10):
    """The joint fit with alpha fixed for the causes, started at the full estimate; None when it fails or does not converge."""
    common, f, spec = fit._specified()
    links = [value if k in causes else v for k, v in enumerate(spec.links, 1)]
    drop = (fit.index["role"] == "alpha") & np.isin(fit.index["cause"], causes)
    try:
        out = _fit(common, f, replace(spec, links=links, init=fit.coefficients.values[~drop], max_iter=max_iter, tol=tol))
    except SurvXError:
        return None
    return out if out.converged and np.isfinite(out.loglik) else None


def _score(fit, theta, at, robust):
    size, model, clusters = fit._model_args(interval=True)
    ll, stat, p = np.empty(1), np.empty(1), np.empty(1)
    rc = lib.sc_directcif_score_test(*size, *model, theta, len(at), np.array(at, dtype=np.int32), int(robust), *clusters, ll, stat, p)
    return _statistic(rc, stat, p, "link_test (score)", (-4, -5))


class LinkTest(Result):
    """The result of :func:`link_test`. Attributes: ``table`` (one row per tested cause and, for several, the row "all": cause, alpha, se, null, df, wald,
    p_wald, lr, p_lr, score, p_score, score_type, converged), ``null``, ``estimation``, ``variance`` and ``notes``."""
    _r_class = "LinkTest"
    _slots = ("table", "null", "estimation", "variance", "notes")

    def _undefined_text(self, generic):
        if generic == "plot":
            return ("plot() is not defined for the result of link_test(), which is a table of tests; compare the fitted incidences with cif_plot() of the fits "
                    "with each link")
        if generic == "predict":
            return "predict() is not defined for the result of link_test(); use print() and to_frame()"
        return (f"{generic}() is not defined for the result of link_test(), which is an estimator or a table and not a regression model; "
                "use print() and to_frame()")

    def _method_keys(self):
        return ["jeong_fine2007", "klein2003", *(["lin_wei1989"] if self.variance == "robust" else [])]

    def summary(self):
        """The object itself: the print is the summary."""
        return self

    def to_frame(self):
        """The table as a pandas data frame."""
        return self.table.to_frame()

    def __repr__(self):
        t, num, p = self.table, _render.num, _render.pval
        name = "proportional subdistribution hazards" if self.null == "PH" else "proportional odds"
        out = ["Test of the link of a direct parametric model of the cumulative incidence (Jeong and Fine 2007)",
               f"H0: alpha = {0 if self.null == 'PH' else 1} ({name}) against the generalized odds-rate model; {self.estimation} fit, {self.variance} variance", ""]
        heads = ["cause", "alpha", "se", "df", "Wald", "p", "LR", "p", "score", "p"]
        cells = [t["cause"], num(t["alpha"]), num(t["se"]), t["df"], num(t["wald"], 2), p(t["p_wald"]), num(t["lr"], 2), p(t["p_lr"]), num(t["score"], 2), p(t["p_score"])]
        out += _render.table_lines(list(zip(heads, cells)))
        if self.notes:
            out += ["", *(f"Note: {v}" for v in self.notes)]
        used = np.where(np.isnan(t["p_lr"]), t["p_wald"], t["p_lr"])
        bad = t["cause"][used < 0.05].tolist()
        one = [k for k in bad if k != "all"]
        where = " and for ".join(([f"cause {', '.join(one)}"] if one else []) + (["all tested causes together"] if "all" in bad else []))
        out += ["", f"Reading: evidence against {name} for {where} (p < 0.05; likelihood ratio test where given, else Wald); keep the generalized odds-rate link there."
                if bad else f"Reading: no evidence against {name} (all p >= 0.05); the simpler link may be used."]
        return "\n".join([*out, "", *_render.method_lines(self._method_keys())])


@public(null=NULLS)
def link_test(fit, null="PH"):
    """Tests of the link of a direct model of the cumulative incidence.

    A model of :func:`directcif` with ``link="GOR"`` estimates the parameter alpha of the generalized odds-rate link: 0 is proportional subdistribution
    hazards, 1 is proportional odds. The function tests one of these values for every cause with an estimated alpha, and for all of them together, with the
    Wald, the likelihood ratio and the score test (Jeong and Fine 2007).

    Use it to decide whether the simpler link, whose effects are easier to report, describes the data.

    Parameters
    ----------
    fit : DirectCIFFit
        A converged fit with ``link="GOR"`` for at least one cause, ``estimation="joint"`` or ``"weighted"``.
    null : {"PH", "PO"}
        The tested value: "PH" is alpha = 0, "PO" is alpha = 1.

    Returns
    -------
    LinkTest
        With ``table`` and ``to_frame()``.

    Notes
    -----
    The likelihood ratio and score tests need the fit with alpha fixed; it is made here, started at the estimate. A row whose restricted fit does not
    converge keeps the Wald test and has missing values for the others, with a warning. A model with a robust variance or clusters has no likelihood ratio
    test, and its score test uses the scores summed within clusters. A weighted fit has no likelihood: the Wald test only. The three tests agree in large
    samples; the Wald test depends on the scale of alpha and is the least reliable with few events. Alpha is poorly determined when the incidences are
    low, because all links agree there. The constrained model has no alpha. Sources: ``sx_references("link_test")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(3)
    >>> n = 600
    >>> x, u, end = r.integers(0, 2, n), r.uniform(size=n), r.uniform(0, 8, n)
    >>> odds = 0.8 * np.exp(0.7 * x)                                      # proportional odds: the limit of the incidence is odds / (1 + odds)
    >>> event = u < odds / (1 + odds)
    >>> time = np.where(event, -np.log(np.where(event, 1 - u / ((1 - u) * odds), 1)) / 0.5, np.inf)
    >>> data = {"time": np.minimum(time, end), "status": (time <= end).astype(int), "x": x}
    >>> test = survx.link_test(survx.directcif("Event(time, status) ~ x", data, link="GOR"), null="PO")
    >>> test.table["cause"].tolist()
    ['1']
    """
    if not isinstance(fit, DirectCIFFit):
        raise InvalidTypeError(f"link_test() takes a directcif() fit (an object of class '{type(fit).__name__}' was given); it tests the link parameter alpha of the "
                               "generalized odds-rate model")
    if fit.estimation == "constrained":
        raise InvalidInputError("link_test(): the constrained model has no link parameter alpha; compare constrained fits with AIC()")
    if not fit.alpha_free.any():
        raise InvalidInputError('link_test(): no cause of the fit has an estimated alpha; refit with link = "GOR" for the causes to test')
    if not fit.converged:
        raise ConvergenceError("link_test(): the fit did not converge, so its estimate of alpha and its tests cannot be used; see the warning of summary(fit), and try "
                               'another baseline, start values (init) or estimation = "weighted"')
    weighted, robust, value = fit.estimation == "weighted", fit.estimation == "joint" and bool(fit.robust), 0.0 if null == "PH" else 1.0
    theta, V = fit.coefficients.values, fit.vcov_matrix.values
    at = np.flatnonzero(fit.index["role"] == "alpha").tolist()
    causes = fit.index["cause"][at].tolist()
    sets, rows, none = [[i] for i in range(len(at))] + ([list(range(len(at)))] if len(at) > 1 else []), [], float("nan")
    for s in sets:
        own, one = [at[i] for i in s], len(s) == 1
        row = dict(zip(COLUMNS, ("all", none, none, value, len(s), *_wald(theta, V, own, value), *NONE, *NONE, None, None)))
        if one:
            row.update(cause=str(causes[s[0]]), alpha=theta[own[0]], se=float(_ew.ew(_ew.SQRT, V[own[0], own[0]])))
        rows.append(row)
        if weighted:
            continue
        tested = [causes[i] for i in s]
        less = _restricted(fit, tested, value)
        row["converged"] = less is not None
        if less is None:
            warn(f"link_test(): the fit with alpha fixed at {int(value)} for cause {', '.join(map(str, tested))} did not converge; the likelihood ratio and score statistics "
                 "of that row are NA")
            continue
        if not robust:
            row["lr"], row["p_lr"] = (float(v[0]) for v in _core.lr_test(fit.loglik, less.loglik, len(s)))
        full = np.empty(len(theta))
        full[own] = value
        full[np.setdiff1d(np.arange(len(theta)), own)] = less.coefficients.values
        row["score"], row["p_score"] = _score(fit, full, own, robust)
        row["score_type"] = "robust" if robust else "model"
    notes = (["weighted fit (no likelihood): Wald test only"] if weighted else []) + (["robust variance: no likelihood ratio test"] if robust else [])
    table = Table({c: np.array([r[c] for r in rows], dtype=object if c in ("cause", "score_type", "converged") else None) for c in COLUMNS})
    variance = fit.diagnostics.get("variance", "ipcw") if weighted else "robust" if robust else "model"
    return LinkTest(table=table, null=null, estimation=fit.estimation, variance=variance, notes=notes, _record=Record("link_test", {"null": null}))
