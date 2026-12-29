"""cifreg_binom(exposure=): port of r/R/zzb-binjoint.R, joint direct regression of the cumulative incidences of all causes at one or several times
(Tanaka and Scheike 2026, Biometrics 82(3), ujag160; ADR-044). The computation is sc_binjoint_fit (core/include/survcore/binjoint.hpp)."""
import ctypes

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import _finite, _numbers, public
from ._errors import InvalidInputError, InvalidTypeError, NoEventsError, SurvXError, check
from ._formula import (Frame, FormulaError, _absent, _kinds, _one_sided, check_collinear, delete_response, model_frame, model_matrix, sx_new_x, terms_formula,
                       x_levels)
from ._lib import lib
from ._marshal import FitInfo
from ._models import SurvXFit, codes_of, effect_lines, pretty_terms, status_lines, time_columns
from ._plot._curves import percent_text
from ._plot._figure import figure
from ._plot._forest import draw_forest
from ._render import method_lines
from ._result import UndefinedMethodError, _no
from ._reval import Env
from ._rlang import Call, deparse, symbols
from ._rvalues import as_factor, droplevels, length, row_na, take
from .finegray import _calls, _case_weights, _censoring_groups, _model_covariates
from .methods import est_frame, estimates
from .results import NamedMatrix, NamedVector, Table

EFFECTS = {"RR": "risk ratio", "OR": "odds ratio", "SHR": "subdistribution hazard ratio"}
CODES = {name: k for k, name in enumerate(EFFECTS)}                      # as in the core
NO_LIKELIHOOD = ("logLik", "AIC", "BIC")


def design(X):
    """The design matrix with the column of the intercept (the model of one time needs a level)."""
    return np.column_stack([np.ones(len(X)), X])


def _texts(times):
    return [fmt.format_real([t])[0] for t in times]


def _exposure(exposure, data, f):
    """The exposure as codes 0..K (0: the first level, the reference) for the rows used by the model, and its levels."""
    if not isinstance(exposure, str):
        raise InvalidTypeError("exposure must be the name of one column of data")
    env = Env(data)
    if exposure not in env.names:
        raise InvalidInputError(f"cifreg_binom(): exposure = '{exposure}' is not a column of data")
    if any(exposure in symbols(v) for v in delete_response(f.terms).variables):
        raise InvalidInputError(f"exposure = '{exposure}' is also in the formula; the formula holds the other covariates only (~ 1 without any)")
    x, omitted = env.get(exposure), f.mf.omitted
    n = len(f.time) + len(omitted)
    if length(x) != n:
        raise InvalidInputError(f"exposure ('{exposure}') does not have one value per row of data")
    x = take(x, np.delete(np.arange(n), omitted))
    if row_na(x).any():
        raise InvalidInputError(f"exposure ('{exposure}') has missing values in the rows used by the model")
    if isinstance(x, np.ndarray) and len(np.unique(x)) > 2:
        raise InvalidInputError(f"exposure ('{exposure}') is numeric with more than two values: it must be categorical; use a categorical column, or cut the values into groups")
    g = droplevels(as_factor(x))
    if len(g.levels) < 2:
        raise InvalidInputError(f"exposure ('{exposure}') has one value only in the rows used by the model")
    return g.codes.astype(np.int32), [str(v) for v in g.levels]


def _modifiers(modifiers, data, f, exposure):
    """The design of the effect of the exposure, an intercept and the effect modifiers: (E, names, frame for new data, text)."""
    n = len(f.time)
    if modifiers is None:
        return np.ones((n, 1)), ["(Intercept)"], None, None
    try:
        node = _one_sided(modifiers, "modifiers")
    except FormulaError:
        raise FormulaError("modifiers must be a one-sided formula such as ~ age + sex") from None
    text = deparse(node)
    if {"strata", "cluster", "offset", "tt", "frailty"} & set(_calls(node)):
        raise FormulaError(f"modifiers ({text}): strata(), cluster(), offset(), tt() and frailty() are not allowed")
    if exposure in symbols(node):
        raise FormulaError(f"modifiers ({text}): the exposure cannot modify its own effect")
    X, names, _ = _model_covariates(modifiers, data, f, "modifiers", "effect modifiers")
    tt = terms_formula(Call("~", [node]), data_names=Env(data).names)
    mf = model_frame(tt, data, na_action="pass")
    contrasts = model_matrix(mf.terms, mf)[3]
    frame = Frame(X=X, colnames=names, assign=None, terms=mf.terms, xlevels=x_levels(tt, mf), contrasts=contrasts, kinds=_kinds(mf))
    return design(X), ["(Intercept)", *names], frame, text


def _core_fit(time, status, level, J, L, times, constant, effect, E, Z, weights, group, cens_z, cluster, max_iter, tol, threads, influence=False):
    n, M, pe, q = len(time), len(times), E.shape[1], Z.shape[1]
    P = (1 if constant else M) * J * (L - 1) * pe + M * J * q
    pc = 0 if cens_z is None else cens_z.shape[1]
    code, nc = (None, 0) if cluster is None else codes_of(cluster)
    coef, robust, exact, ipcw, events, info = np.zeros(P), np.zeros(P * P), np.zeros(P * P), np.zeros(M * n), np.zeros(M * J, dtype=np.int32), FitInfo()
    infl, cb, cv, const = np.zeros((nc or n) * P) if influence else None, np.zeros(max(pc, 1)), np.zeros(max(pc, 1) ** 2), np.zeros(3 * (J + 1))
    rc = lib.sc_binjoint_fit(n, J, L, M, int(constant), np.array([CODES[k] for k in effect], dtype=np.int32), time, status, level, times, pe, np.ascontiguousarray(E), q,
                             np.ascontiguousarray(Z), weights, group, pc, None if cens_z is None else np.ascontiguousarray(cens_z), code, nc, max_iter, tol, threads,
                             coef, robust, exact, infl, cb, cv, ipcw, events, const, ctypes.byref(info))
    events = events.reshape(M, J)
    if rc == -3:
        m, j = (int(v[0]) for v in np.nonzero(events == 0))
        raise NoEventsError(f"cifreg_binom: no event of cause {j + 1} up to time {_texts(times[[m]])[0]}")
    if rc == -4:
        raise SurvXError("cifreg_binom: the Cox model of the censoring time did not converge")
    if rc == -5:
        raise InvalidInputError(f"cifreg_binom: {M} times with {P} coefficients and {n} subjects need too much memory; give fewer times")
    check(rc, "cifreg_binom")
    return dict(coef=coef, robust=robust.reshape(P, P), exact=exact.reshape(P, P), influence=None if infl is None else infl.reshape(-1, P), info=info, events=events,
                const=const.reshape(J + 1, 3), cens=(cb, cv.reshape(pc, pc)) if pc else None, ipcw=ipcw.reshape(M, n).T.copy())


def _index(J, exposure, levels, times, constant, effect, en, zn):
    """What every coefficient is, in the order of the core: the effects (set, cause, level, modifier), then the nuisance coefficients (time, cause, covariate)."""
    M, at = len(times), [f" ({t})" for t in time_columns(times)]
    out = {k: [] for k in ("role", "cause", "term", "level", "modifier", "time", "effect", "name")}

    def add(*row):
        for k, v in zip(out, row):
            out[k].append(v)
        out["name"].append(("" if row[0] == "effect" else "nuisance ") + f"{row[1]}:{row[2]}")
    for m in range(1 if constant else M):
        for j in range(J):
            for lv in levels[1:]:
                for i, e in enumerate(en):
                    term = f"{exposure}{lv}" + (f":{e}" if i else "") + ("" if constant or M == 1 else at[m])
                    add("effect", j + 1, term, lv, e if i else None, times[m] if not constant or M == 1 else np.nan, effect[j])
    for m in range(M):
        for j in range(J):
            for z in zn:
                add("nuisance", j + 1, z + (at[m] if M > 1 else ""), None, None, times[m], None)
    return Table({k: np.array(v, dtype={"cause": np.int64, "time": np.float64}.get(k, object)) for k, v in out.items()})


class BinRegJointFit(SurvXFit):
    """The result of :func:`cifreg_binom` with ``exposure``. Attributes: ``coefficients`` (effects of the exposure, then the coefficients of the adjustment),
    ``vcov_matrix`` (as chosen by variance; also ``vcov()``), ``vcov_robust``, ``vcov_analytic``, ``times``, ``K`` (number of causes), ``effect`` (measure of every
    cause), ``exposure``, ``exposure_levels``, ``constant``, ``index`` (what every coefficient is), ``events`` (one row per time, one column per cause),
    ``constancy`` (Wald tests of equal effects at all times, or None), ``ipcw`` (one column per time), ``n``, ``converged`` and the data."""
    _r_class = "BinRegJointFit"
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "coefficients", "vcov", "loglik", "n", "nevent", "iterations", "converged", "flags", "time",
              "status", "X", "times", "constant", "K", "effect", "exposure", "exposure_levels", "exposure_codes", "E", "modifiers", "modifier_frame", "index", "events",
              "constancy", "variance", "vcov_robust", "vcov_analytic", "weights", "cluster", "cens_group", "cens_levels", "cens_text", "cens_z", "cens_formula",
              "cens_coefficients", "cens_vcov", "ipcw", "threads")

    # the parts of the frame of the modifiers under the names of R
    modifier_terms = property(lambda self: getattr(self.modifier_frame, "terms", None))
    modifier_xlevels = property(lambda self: getattr(self.modifier_frame, "xlevels", None))
    modifier_contrasts = property(lambda self: getattr(self.modifier_frame, "contrasts", None))

    def _undefined_text(self, generic):
        if generic == "simulate":
            return ("simulate() is not defined for a joint binomial regression of the incidences: it models the risks at stated times, not the event times; "
                    "use csc() or directcif()")
        if generic in NO_LIKELIHOOD:
            return "cifreg_binom() solves an estimating equation with estimated weights; it has no likelihood, so logLik(), AIC() and BIC() are not defined"
        return super()._undefined_text(generic)

    def _method_keys(self):
        return ["tanaka_scheike2026", "scheike_zhang_gerds2008", "breslow1974", "lin_wei1989", *(["cox1972"] if self.cens_z is not None else []), "white1982",
                *(["wald1943"] if self.constancy is not None else [])]

    logLik, AIC, BIC = (_no(k, k) for k in NO_LIKELIHOOD)

    def _anova_ok(self):
        raise UndefinedMethodError(self._undefined_text("logLik"))

    def model_matrix(self):
        """The design matrix of the adjustment with the intercept, one row per row used."""
        return NamedMatrix(self.X, None, ["(Intercept)", *self._frame.colnames])

    def _estimates(self, level):
        ix = self.index
        scale = [f"log {EFFECTS[k]} of the cumulative incidence" if r == "effect" else "polytomous log-odds product (nuisance)" for r, k in zip(ix["role"], ix["effect"])]
        return est_frame(ix["cause"], ix["term"], ix["role"], scale, self.coefficients.values, _core.se_of(self.vcov_matrix.values), level, ix["role"] == "effect")

    # ---- the report
    def _pretty(self, terms):
        """"trtB" becomes "trt: B vs A", also before a modifier or a time."""
        out = []
        for t in terms:
            for lv in self.exposure_levels[1:]:
                a = f"{self.exposure}{lv}"
                rest = t[len(a):]
                if t.startswith(a) and rest[:1] in ("", ":", " "):
                    t = f"{self.exposure}: {lv} vs {self.exposure_levels[0]}" + (f", times {rest[1:]}" if rest[:1] == ":" else rest)
                    break
            out.append(t)
        return np.array(out, dtype=object)

    def _times_text(self):
        return ("times " if len(self.times) > 1 else "time ") + ", ".join(_texts(self.times))

    def _report(self, level, detail):
        e, M = estimates(self, level=level), len(self.times)
        three = lambda v: fmt.format_real([v], 3)[0]
        covs, w = self._frame.colnames, self.ipcw[self.ipcw > 0]
        count = [int(np.count_nonzero(self.exposure_codes == k)) for k in range(len(self.exposure_levels))]
        out = [f"Joint direct regression for the cumulative incidence of all causes at {self._times_text()}",
               f"  Subjects: {self.n}   events by cause up to {'each time' if M > 1 else 'this time'}: "
               + "; ".join(f"cause {j + 1}: {', '.join((str(int(v)) for v in self.events.values[:, j]))}" for j in range(self.K)),
               f"  Exposure: {self.exposure} ({', '.join(f'{a}: {k}' for a, k in zip(self.exposure_levels, count))}), reference {self.exposure_levels[0]}",
               "  Adjusted for: " + (", ".join(pretty_terms(covs, self.xlevels)) if len(covs) else "no covariates")]
        if self.modifiers is not None:
            out.append(f"  Effect modifiers: {self.modifiers}")
        if M > 1:
            out.append("  Effects: constant over these times (baseline risks free at each time)" if self.constant else "  Effects: separate for each time")
        if self.weights is not None:
            out.append("  Case weights: used in the estimating equation and in the censoring model")
        if self.cens_text is not None:
            out.append(f"  Censoring groups: {self.cens_text} ({len(self.cens_levels)} levels)")
        if self.cens_z is not None:
            b = self.cens_coefficients
            out.append(f"  Censoring model: Cox regression on {self.cens_formula} (Breslow baseline; coefficients "
                       + ", ".join(f"{k} = {v}" for k, v in zip(b.names, fmt.format_real(b.values, 3))) + ")")
        else:
            out.append("  Censoring model: no covariates (Breslow estimate of the censoring distribution)")
        over = "subjects" if self.cluster is None else "clusters"
        out += [f"  Weights 1/G: median {three(_core.quantile(w, [0.5])[0])}, maximum {three(_core.reduce(_core.MAX, w))}",
                "  Standard errors: " + (f"analytic over {over} (infinitesimal jackknife; includes the estimated censoring model)" if self.variance == "analytic"
                                         else f"robust sandwich over {over}, censoring weights taken as known")]
        for j in range(self.K):
            keep = (e["role"] == "effect") & (e["cause"] == j + 1)
            ej = {k: e[k][keep] for k in e.names}
            ej["term"] = self._pretty(ej["term"])
            out += ["", f"Cause {j + 1}: {EFFECTS[self.effect[j]]} ({self.effect[j]}) of the exposure", *effect_lines(ej, self.effect[j], level, {})]
        k = self.constancy
        if k is not None:
            out += ["", "Wald tests that the effects are the same at all times",
                    *_render.table_lines({"cause": k["cause"], "chi-square": _render.num(k["statistic"], 2), "df": k["df"], "p": _render.pval(k["p_value"])})]
        if detail:
            keep = e["role"] == "nuisance"
            out += ["", "Coefficients of the adjustment (polytomous log-odds product): not effects on the risk of a cause",
                    *_render.table_lines({"cause": e["cause"][keep], "term": e["term"][keep], "estimate": _render.num(e["estimate"][keep], 4), "se": _render.num(e["se"][keep], 4)}),
                    "", "The fitted risks of the causes add up to less than 1 for every subject."]
            if self.modifiers is not None:
                out.append("With effect modifiers the first line of a level is its effect where all modifiers are 0 (or at their reference level); the others are factors on it.")
            if M > 1 and self.constant:
                out.append("To check that the effects are constant over the times fit constant = FALSE: its Wald tests compare the times.")
            out.append("Absolute risks for a patient: predict(fit, newdata, cause = ).")
        out += status_lines(self.converged, self.flags)
        if not self.converged:
            out += ["  With few subjects still at risk at the time the weighted equation may have no solution (the fitted risks of the causes run to a sum of 1):",
                    "  use an earlier time, fewer covariates or modifiers, or fewer levels of the exposure."]
        return [*out, "", *method_lines(self._method_keys())]

    # ---- predictions
    def _rows(self, newdata):
        """The level of the exposure, the design of the modifiers and that of the covariates for the rows of newdata."""
        env = Env(newdata, train=False)
        if self.exposure not in env.names:
            raise FormulaError(f"newdata does not have the variable(s) of the model: '{self.exposure}'")
        g = as_factor(env.get(self.exposure))
        codes = {k: i for i, k in enumerate(self.exposure_levels)}
        for c in dict.fromkeys(g.codes.tolist()):
            if c >= 0 and str(g.levels[c]) not in codes:
                raise FormulaError(f"newdata: {self.exposure} has the value '{g.levels[c]}', a level that the model was not fitted to (levels: {', '.join(self.exposure_levels)})")
        lv = np.array([-1 if c < 0 else codes[str(g.levels[c])] for c in g.codes.tolist()], dtype=np.int32)
        Z = design(sx_new_x(self._frame, newdata)[0]) if self._frame.colnames else np.ones((len(lv), 1))
        E = np.ones((len(lv), 1)) if self.modifier_frame is None else design(sx_new_x(self.modifier_frame, newdata)[0])
        return lv, E, Z

    @public()
    def predict(self, newdata=None, times=None, cause=1, se=False):
        """The cumulative incidence of a cause at the times of the model.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Values of the exposure, the covariates and the modifiers; None: the rows of the fit.
        times : float or array-like, or None
            Times of the fit; None: all of them. The model says nothing about other times.
        cause : int
            The cause.
        se : bool
            True: also the standard errors by the delta method.

        Returns
        -------
        NamedMatrix
            One row per row of newdata and one column per time ("t=2"); missing where a covariate is missing. With ``se=True`` a dict with ``cif`` and ``se``.
        """
        cause = 1 if cause is None else cause
        if np.size(cause) != 1 or cause not in range(1, self.K + 1):
            raise InvalidInputError(f"cause must be the number of one cause, between 1 and {self.K}")
        want = self.times if times is None else np.atleast_1d(np.asarray(times, dtype=np.float64))
        place = {t: m for m, t in enumerate(self.times.tolist())}
        other = [t for t in want.tolist() if t not in place]
        if other:
            raise InvalidInputError(f"the model was fitted for the cumulative incidence at {self._times_text()} only (no risk at {', '.join(_texts(other))}); "
                                    "fit it at the times you need")
        at = [place[t] for t in want.tolist()]
        lv, Z, E = self.exposure_codes, self.X, self.E
        if newdata is not None:
            lv, E, Z = self._rows(newdata)
        n, M, J = len(lv), len(self.times), self.K
        use = np.flatnonzero((lv >= 0) & np.isfinite(Z).all(axis=1) & np.isfinite(E).all(axis=1))        # missing for a row with a missing value
        v = self.vcov_matrix.values if se and np.isfinite(self.vcov_matrix.values).all() else None
        risk, sd = np.full((n, len(at)), np.nan), np.full((n, len(at)), np.nan)
        if len(use):
            k = len(use)
            r, s = np.empty(k * M * J), None if v is None else np.empty(k * M * J)
            rc = lib.sc_binjoint_predict(k, J, len(self.exposure_levels), M, int(self.constant), np.array([CODES[m] for m in self.effect], dtype=np.int32),
                                         np.ascontiguousarray(lv[use]), E.shape[1], np.ascontiguousarray(E[use]), Z.shape[1], np.ascontiguousarray(Z[use]),
                                         self.coefficients.values, None if v is None else np.ascontiguousarray(v), r, s)
            if rc == -3:
                raise InvalidInputError("predict(): the risks of a row cannot be computed, because its covariates are too far from the data of the fit")
            check(rc, "predict() of cifreg_binom()")
            risk[use] = r.reshape(k, M, J)[:, at, int(cause) - 1]
            if v is not None:
                sd[use] = s.reshape(k, M, J)[:, at, int(cause) - 1]
        names = time_columns(want)
        risk = NamedMatrix(risk, None, names)
        return {"cif": risk, "se": NamedMatrix(sd, None, names)} if se else risk

    @public(type=("dfbeta", "dfbetas"))
    def residuals(self, type="dfbeta"):
        """The influence of every subject (every cluster with cluster()) on the coefficients, the estimation of the censoring distribution included.

        type: "dfbeta", or "dfbetas" in units of the standard errors.
        """
        r = _core_fit(self.time, self.status, self.exposure_codes, self.K, len(self.exposure_levels), self.times, self.constant, self.effect, self.E, self.X, self.weights,
                      self.cens_group, self.cens_z, self.cluster, 50, 1e-10, self.threads, influence=True)
        D = r["influence"]
        if type == "dfbetas":
            D = _ew.ew(_ew.DIV, D.reshape(-1), np.tile(_core.se_of(r["exact"]), len(D))).reshape(D.shape)
        names = None if self.cluster is None else [fmt.as_character_num(v) if isinstance(v, (float, np.floating)) else str(v) for v in dict.fromkeys(self.cluster.tolist())]
        return NamedMatrix(D, names, self.coefficients.names)

    @figure(omit=("shade", "legend", "alpha", "yscale"))
    def plot(self, d, level=0.95):
        """The effects of the exposure on every cause as a forest plot, with Wald intervals, on a logarithmic axis.

        Parameters
        ----------
        level : float
            Level of the intervals.
        interval, reference : bool
            False leaves out the intervals, or the line of no effect.
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale
            Limits and ticks of the axes; ``xscale="linear"`` for a linear axis. The effects stand at the heights 1, 2, ... from below.
        col, lty, lwd, marker : one value or one for every effect
            Colour, line type and width of the intervals, and the symbol of the estimates.
        ax, figsize, style
            Axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``texts``, ``plot_data()`` and ``save(file)``. An effect without a finite estimate is not drawn.
        """
        e = estimates(self, level=level)
        keep = e["role"] == "effect"
        single = len(set(self.effect)) == 1
        labels = [(f"Cause {c}, " if self.K > 1 else "") + t + ("" if single else f" ({self.effect[c - 1]})") for c, t in zip(e["cause"][keep].tolist(), self._pretty(e["term"][keep]))]
        what = self._times_text()
        name = EFFECTS[self.effect[0]]
        axis = f"{name[0].upper()}{name[1:]} of the cumulative incidence" if single else "Ratio (measure in brackets"
        log = d.o["xscale"] != "linear"
        d.texts(subtitle=f"{what[0].upper()}{what[1:]}: effects of {self.exposure} with {percent_text(level)} intervals",
                xlab=axis + (" (log scale)" if log else "") if single else axis + (", log scale)" if log else ")"))
        return draw_forest(d, labels, *(e[k][keep] for k in ("exp_estimate", "exp_lower", "exp_upper")), 1.0, True)


def fit(f, data, times, exposure, effect, modifiers, constant, censoring, censoring_strata, weights, variance, max_iter, tol, threads, cluster):
    """The attributes of the fit (R: .joint_fit)."""
    if f.offset is not None:
        raise InvalidInputError("offset() is not available with exposure: the formula describes the polytomous log-odds product, not the risk of a cause, so that a known "
                                "term on the scale of the risk cannot be added to it")
    n = len(f.time)
    codes, levels = _exposure(exposure, data, f)
    E, en, frame, text = _modifiers(modifiers, data, f, exposure)
    J, L, M = int(f.status.max()), len(levels), len(times)
    if J < 1:
        raise NoEventsError("cifreg_binom: no event in the data")
    effect = ["RR"] if effect is None else [effect] if isinstance(effect, str) else list(effect) if isinstance(effect, (list, tuple, np.ndarray)) else [None]
    if not effect or not all(isinstance(k, str) and k in EFFECTS for k in effect):
        raise InvalidInputError('effect must be "RR", "OR" or "SHR"')
    if len(effect) not in (1, J):
        raise InvalidInputError(f"effect must have one value, or one for each of the {J} causes")
    effect = [str(k) for k in effect] * (J if len(effect) == 1 else 1)
    ind = np.column_stack([(codes == a).astype(np.float64) for a in range(1, L)])
    check_collinear(np.column_stack([f.X, ind]), [*f.colnames, *(f"{exposure}{lv}" for lv in levels[1:])], "covariates and exposure")
    Z = design(f.X)
    w = _case_weights(weights, f)
    group, glevels, gtext = _censoring_groups(censoring_strata, data, f)
    cz = _model_covariates(censoring, data, f, "censoring")
    used = np.ones(n, dtype=bool) if w is None else w > 0
    for m in ([M - 1] if constant else range(M)):                       # every cause needs an event in every level: by every time, or by the last one
        for j in range(1, J + 1):
            here = set(codes[used & (f.status == j) & (f.time <= times[m])].tolist())
            lack = [a for a in range(L) if a not in here]
            start = f"cifreg_binom: no event of cause {j} up to time {_texts(times[[m]])[0]}"
            if len(lack) == L:
                raise NoEventsError(start)
            if lack:
                raise NoEventsError(f"{start} with {exposure} = '{levels[lack[0]]}': the effect of the exposure on this cause has no finite estimate; "
                                    "use a later time or join levels")
    r = _core_fit(f.time, f.status, codes, J, L, times, constant, effect, E, Z, w, group, cz and cz[0], cluster, max_iter, tol, threads)
    ix = _index(J, exposure, levels, times, constant, effect, en, ["(Intercept)", *f.colnames])
    names, info = ix["name"].tolist(), r["info"]
    robust, exact = NamedMatrix(r["robust"], names), NamedMatrix(r["exact"], names)
    xlevels = {**(f.xlevels or {}), exposure: levels, **{k: v for k, v in (frame.xlevels if frame else {}).items() if k not in (f.xlevels or {})}}
    constancy = None
    if not constant and M > 1:
        c = r["const"]
        constancy = Table({"cause": np.array([*map(str, range(1, J + 1)), "all"], dtype=object), "statistic": c[:, 0].copy(), "df": c[:, 1].astype(np.int64), "p_value": c[:, 2].copy()})
    return dict(terms=f.terms, xlevels=xlevels, contrasts=f.contrasts, coefficients=NamedVector(r["coef"], names), vcov=exact if variance == "analytic" else robust,
                loglik=np.nan, n=n, nevent=r["events"][M - 1], iterations=info.iterations, converged=bool(info.converged), flags=info.flags, time=f.time, status=f.status, X=Z,
                times=times, constant=constant, K=J, effect=effect, exposure=exposure, exposure_levels=levels, exposure_codes=codes, E=E, modifiers=text, modifier_frame=frame,
                index=ix, events=NamedMatrix(r["events"], time_columns(times), [str(j) for j in range(1, J + 1)]), constancy=constancy, variance=variance,
                vcov_robust=robust, vcov_analytic=exact, weights=w, cluster=cluster, cens_group=group, cens_levels=glevels, cens_text=gtext, cens_z=cz and cz[0],
                cens_formula=cz and cz[2], cens_coefficients=cz and NamedVector(r["cens"][0], cz[1]), cens_vcov=cz and NamedMatrix(r["cens"][1], cz[1]), ipcw=r["ipcw"],
                threads=threads)


def times_of(time):
    """The times of a joint model: positive and increasing."""
    t = _numbers(time)
    if not (_finite(t) and all(v > 0 for v in t) and all(a < b for a, b in zip(t, t[1:]))):
        raise InvalidInputError("time must be one or several positive numbers in increasing order: the times at which the cumulative incidences are modelled")
    return np.array(t, dtype=np.float64)
