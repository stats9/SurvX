"""What the regression models have in common: the extractors, tests of nested models, updating, and the pieces of their printed reports
(SurvXFit and its methods in r/R/zz-output.R, .sx_anova of r/R/assess.R, .reading_lines of r/R/parametric.R, .profile of r/R/cif.R)."""
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, warn
from ._formula import _all_vars, formula_text, update_formula, written_out
from ._lib import lib
from ._result import Result
from ._reval import Env
from ._rlang import deparse, parse_formula
from ._rvalues import column_names
from .methods import est_frame, estimates, upper_quantile
from .results import FitSummary, NamedMatrix, NamedVector, Table

FLAGS = {1: "iteration limit reached", 2: "information matrix not positive definite", 4: "non-finite log-likelihood",
         8: "a parameter is diverging or drifts on a flat likelihood", 16: "sum of fitted CIFs exceeds 1 within follow-up",
         32: "sum of fitted CIFs exceeds 1 at infinity", 64: "constrained fit stopped on the boundary"}


# ---------------------------------------------------------------------------------------------- pieces of the reports
def ratio_text(ratio, lower, upper):
    """Ratios with their intervals: two decimals, three when the ratio is close to one."""
    near = np.abs(np.atleast_1d(_ew.ew(_ew.NEGLOG_FLOOR, np.atleast_1d(ratio)))) < 0.1
    digits = [3 if n and math.isfinite(r) else 2 for r, n in zip(ratio, near)]
    return [_render.num(r, d)[0] for r, d in zip(ratio, digits)], [_render.ci_text(a, b, d)[0] for a, b, d in zip(lower, upper, digits)]


def pretty_terms(terms, xlevels):
    """Readable names of the columns of the design matrix: sexM becomes "sex: M vs F"."""
    names = {f"{v}{lv}": f"{v}: {lv} vs {levels[0]}" for v, levels in xlevels.items() for lv in levels[1:]}
    return [names.get(t, t) for t in terms]


def need_covariates(fit, what):
    """Functions about coefficients: a model whose linear predictor is the offset alone has none."""
    if not fit.X.shape[1]:
        raise InvalidInputError(f"{what} needs a model with covariates: the linear predictor of this model is its offset alone, without coefficients; "
                                "to examine a known linear predictor lp, fit it as a covariate (~ lp)")


OFFSET_ONLY = "No coefficients: the offset is the linear predictor; the baseline is estimated from these data."


def effect_lines(e, label, level, xlevels):
    ratio, ci = ratio_text(e["exp_estimate"], e["exp_lower"], e["exp_upper"])
    return _render.table_lines({"": pretty_terms(e["term"], xlevels), label: ratio, f"{_render.pct(level)} CI": ci,
                                "z": _render.num(e["z"], 2), "p": _render.pval(e["p"])})


def reading_lines(e, xlevels, scale, what, level, ratio_label="HR"):
    """One sentence for every effect with p < 0.05."""
    keep = np.isfinite(e["p"]) & (e["role"] == "beta")
    if not keep.any():
        return []
    keep &= np.nan_to_num(e["p"], nan=1.0) < 0.05
    if not keep.any():
        return ["Reading:", "  No covariate effect reached p < 0.05."]
    out = ["Reading (effects with p < 0.05):"]
    names = pretty_terms(e["term"][keep], xlevels)
    ratio, ci = ratio_text(*(e[k][keep] for k in ("exp_estimate", "exp_lower", "exp_upper")))
    aft = scale == "AFT"
    for name, r, text, interval in zip(names, e["exp_estimate"][keep], ratio, ci):
        who = (name.replace(": ", " (", 1) if ": " in name and " vs " in name else f"{name} (per one-unit increase") + ")"
        if r >= 2:
            size = f"{text} times " + ("as long a" if aft else "the")
        else:
            change = int(_ew.ew(_ew.ROUND, _ew.ew(_ew.MUL, _ew.ew(_ew.ABSDIFF, r, 1), 100)))
            size = f"{change}% " + (("longer" if r > 1 else "shorter") if aft else "higher" if r > 1 else "lower")
        out.append(f"  - {who}: {size} {'time to' if aft else 'rate of'} {what} ({'time ratio' if aft else ratio_label} {text}, {_render.pct(level)} CI {interval}).")
    return out


def cif_reading_lines(e, xlevels, what, level, link="PH"):
    """One sentence for every effect on the cumulative incidence with p < 0.05, on the scale of the link: subdistribution hazard ratios ("PH"), odds
    ratios ("PO") or the generalized odds rate scale (any other)."""
    keep = np.isfinite(e["p"]) & (e["role"] == "beta")
    if not keep.any():
        return []
    keep &= np.nan_to_num(e["p"], nan=1.0) < 0.05
    if not keep.any():
        return ["Reading:", "  No covariate effect reached p < 0.05."]
    out = ["Reading (effects with p < 0.05):"]
    ratio, ci = ratio_text(*(e[k][keep] for k in ("exp_estimate", "exp_lower", "exp_upper")))
    for name, r, text, interval in zip(pretty_terms(e["term"][keep], xlevels), e["exp_estimate"][keep], ratio, ci):
        who = (name.replace(": ", " (", 1) if ": " in name and " vs " in name else f"{name} (per one-unit increase") + ")"
        side, ci_of = "higher" if r > 1 else "lower", f"{_render.pct(level)} CI {interval}"
        if link == "PO":
            size = f"{text} times the" if r >= 2 else f"{int(_ew.ew(_ew.ROUND, _ew.ew(_ew.MUL, _ew.ew(_ew.ABSDIFF, r, 1), 100)))}% {side}"
            out.append(f"  - {who}: {size} odds of having had {what} by any time (OR {text}, {ci_of}).")
        else:
            effect = f"(sHR {text}, {ci_of})" if link == "PH" else f"(exp(b) {text}, {ci_of}; generalized odds rate scale)"
            out.append(f"  - {who}: {side} cumulative incidence of {what} at every time {effect}.")
    return out if link != "PH" else [*out, "  The size of an sHR is not a ratio of risks; fit.predict() and fit.plot() give absolute risks."]


def status_lines(converged, flags):
    text = [t for bit, t in FLAGS.items() if flags & bit and bit not in (16, 32)]
    if converged and text:
        return ["NOTE: the search ended, but an estimate is not reliable: its value, standard error, interval and Wald test should not be used.", f"  reason: {'; '.join(text)}"]
    return ([] if converged else ["WARNING: the fit did NOT converge. Standard errors, intervals and tests should not be used."]) + (
        [f"  reason: {'; '.join(text)}"] if text else [])


def test_text(p):
    """"p < 0.001" or "p = 0.012" without the letter."""
    t = _render.pval(p)[0]
    return t.replace("<", "< ") if t.startswith("<") else f"= {t}"


def design_lines(x):
    """Strata, (entry, time] data and the robust variance of a fit."""
    out = []
    if x.strata is not None:
        out.append(f"  Strata: {', '.join(x.strata_vars)} ({len(x.strata_levels)} strata, each with its own baseline hazard)")
    if x.entry is not None:
        out.append("  Data: (entry, time] intervals (delayed entry or time-varying covariates; Andersen & Gill 1982)")
    if x.robust:
        out.append("  Standard errors: robust sandwich (Lin & Wei 1989)" if x.cluster is None else
                   f"  Standard errors: robust, clustered on {len(set(x.cluster.tolist()))} clusters (Lin & Wei 1989)")
    return out


def design_keys(x):
    return [*(["kalbfleisch2002"] if x.strata is not None else []), *(["andersen_gill1982"] if x.entry is not None else []),
            *(["lin_wei1989"] if x.robust else []), *(["therneau2000"] if getattr(x, "tt", None) is not None else [])]


def concordance_line(score, time, status, note=""):
    """Harrell's C of a risk score on the data of the fit; no line when it cannot be computed."""
    out = np.empty(8)
    rc = lib.sc_concordance(len(time), time, status, 1, score, math.inf, 0, upper_quantile(0.95), out, None, None, None, None)
    return [] if rc or not math.isfinite(out[0]) else [f"     concordance (Harrell's C{note}): {out[0]:.3f} (se {out[1]:.3f})"]


def no_supermodel(fit, what, use="predict(fit, newdata, landmark = ) gives the risks of the supermodel"):
    """A landmark supermodel is fitted to stacked data and predicts from a landmark time: what needs one distribution from the start of follow-up, or
    independent rows, is refused."""
    if getattr(fit, "_landmark", None) == "supermodel":
        raise InvalidInputError(f"{what} is not available for a landmark supermodel, which is fitted to stacked data and predicts from a landmark time; {use}")


def single_cause(cause):
    """cause = of a model with one event type."""
    if cause is not None and not (np.ndim(cause) == 0 and not isinstance(cause, (bool, np.bool_)) and cause == 1):
        raise InvalidInputError("the model has one event type: cause must be 1")


def own_cause(fitted, cause):
    """cause = of a model fitted for one cause."""
    if cause is None:
        return
    if isinstance(cause, (bool, np.bool_)) or np.size(cause) != 1:
        raise InvalidInputError("cause must be the number of a cause")
    if np.any(np.asarray(cause) != fitted):
        k = np.atleast_1d(cause)[0]
        raise InvalidInputError(f"the model was fitted for cause {fitted} and cannot predict cause {k}; fit it with cause = {k}")


def time_columns(times):
    return [f"t={fmt.as_character_num(t)}" for t in np.asarray(times, dtype=float).tolist()]


def codes_of(values):
    """0-based codes of the values in the order of their first appearance, and the number of distinct values."""
    _, first, code = np.unique(values, return_index=True, return_inverse=True)
    rank = np.empty(len(first), dtype=np.int32)
    rank[np.argsort(first)] = np.arange(len(first), dtype=np.int32)
    return rank[code.reshape(-1)], len(first)


# ---------------------------------------------------------------------------------------------- typical covariate values
def profile(fit):
    """The mean of numeric covariates and the most frequent level of categorical ones; other terms at the mean of their columns. One row."""
    return described_profile(fit)[0]


def described_profile(fit):
    """The typical covariate values, and the same as text."""
    X, f = fit.X, fit._frame
    row, text, other = _core.col_means(X), [], False
    for j in np.unique(f.assign):
        cols, lab = np.flatnonzero(f.assign == j), fit.terms.term_labels[j]
        if f.kinds.get(lab) in ("factor", "character", "logical", "ordered") and fit.contrasts.get(lab, "contr.treatment") == "contr.treatment":
            share = row[cols].copy()
            row[cols] = 0.0
            k, levels = int(np.argmax(share)), fit.xlevels.get(lab)
            level = levels[0] if levels else "FALSE" if f.kinds.get(lab) == "logical" else "reference"
            if share[k] > _ew.ew(_ew.COMPLEMENT, _core.reduce(_core.SUM, share)):
                row[cols[k]] = 1.0
                level = f.colnames[cols[k]][len(lab):]
            text.append(f"{lab} = {level}")
        elif len(cols) == 1 and f.kinds.get(lab) == "numeric":
            text.append(f"{lab} = {fmt.format_real([_ew.ew(_ew.SIGNIF, row[cols[0]], 3)], trim=True)[0]}")
        else:
            other = True
    return row.reshape(1, -1), ", ".join([*text, *(["other terms at their mean"] if other else [])])


def complete_rows(n, *columns):
    """Refuses rows of new data with a missing value: a curve needs every covariate."""
    bad = np.zeros(n, dtype=bool)
    for v in columns:
        if v is not None and np.size(v):
            bad |= np.isnan(np.asarray(v, dtype=np.float64).reshape(n, -1)).any(axis=1)
    if bad.any():
        raise InvalidInputError(f"newdata has missing values in row(s) {', '.join(str(i + 1) for i in np.flatnonzero(bad))}: a curve needs every covariate")


def newdata_labels(fit, newdata, n):
    """The names of the rows of new data: their index where it is not a count, else the values of the covariates that vary (.newdata_labels of r/R/cif.R)."""
    index = getattr(newdata, "index", None)
    if index is not None and not callable(index) and type(index).__name__ != "RangeIndex":
        names = [str(v) for v in index]
        if len(set(names)) == n:
            return names
    env, used = Env(newdata, train=False), [s for v in fit.terms.variables[fit.terms.response:] for s in _all_vars(v)]
    columns = {}
    for name in dict.fromkeys(v for v in used if v in env.names):
        v = env.get(name)
        text = [str(k) for k in v.labels()] if hasattr(v, "labels") else [str(k) for k in v.values] if hasattr(v, "values") else [fmt.as_character_num(k) for k in v]
        columns[name] = text if len(text) == n else text * n
    vary = [k for k, v in columns.items() if len(set(v)) > 1] or list(columns)
    names = [", ".join(f"{k} = {columns[k][i]}" for k in vary) for i in range(n)]
    return names if vary and len(set(names)) == n else [f"profile {i + 1}" for i in range(n)]


# ---------------------------------------------------------------------------------------------- the class
class LogLik(float):
    """A log-likelihood with its degrees of freedom ``df`` and the number of observations ``nobs`` in the penalty of BIC()."""

    def __new__(cls, value, df, nobs):
        self = super().__new__(cls, value)
        self.df, self.nobs = df, nobs
        return self

    def __getnewargs__(self):
        return float(self), self.df, self.nobs

    def __repr__(self):
        return f"'log Lik.' {fmt.format_real([float(self)])[0]} (df={self.df})"

    __str__ = __repr__


def _p_values(p):
    """format.pval(p, digits = 4) of R: values in fixed notation share their decimals, very small ones are written each in its own form."""
    out = [""] * len(p)
    exponent = [fmt._parts(v, 15)[0] if v > 0 else -math.inf for v in p]
    seen = [i for i, v in enumerate(p) if v >= 2.220446049250313e-16]
    fixed = [i for i in seen if exponent[i] >= -4]
    for group in (fixed, [i for i in seen if i not in fixed]):
        if group:
            for i, text in zip(group, fmt.format_real(p[group], 4, trim=True)):
                out[i] = text
    wide = max((len(out[i]) for i in seen), default=8)                      # the width of the others decides how the smallest number is written
    for i, v in enumerate(p):
        if v < 2.220446049250313e-16:
            out[i] = "< 2.2e-16" if wide >= 8 else "<2e-16" if wide <= 6 else "< 2e-16"
    return out


class AnovaTable(Table):
    """The likelihood-ratio tests of nested models: loglik, Df, Chisq and Pr(>|Chi|), one row per model."""

    def __repr__(self):
        """print.anova() with the columns of printCoefmat()."""
        ll, df, chi, p = (self[k] for k in self.names)
        top = _core.reduce(_core.MAXABS, ll)
        digits = int(_ew.ew(_ew.FLOOR, max(0.0, 5 - _ew.ew(_ew.LOG10, top)) + 0.5)) if top > 0 else 5      # zapsmall(ll, 5) of R 4.4 and later
        cells = [fmt.format_real(_ew.ew(_ew.ROUND_DIGITS, ll, digits), 5), fmt.format_real(df, 5, na=""),
                 fmt.format_real(_ew.ew(_ew.ROUND_DIGITS, chi, 4), 5, na=""),
                 _p_values(p)]
        names = list(self.names)
        stars = bool((p[1:] < 0.1).any())
        if stars:
            mark = ["" if math.isnan(v) else next(s for b, s in ((0.001, "***"), (0.01, "**"), (0.05, "*"), (0.1, "."), (math.inf, "")) if v <= b) for v in p]
            names.append("")
            cells.append([m.ljust(3) for m in mark])
        rows = [f"Model {i + 1}" for i in range(len(self))]
        out = ["Likelihood-ratio tests of nested models", "", *(f" Model {i + 1}: ~ {f}" for i, f in enumerate(self.attrs["formulas"])), "",
               fmt.print_frame(names, [np.array(c, dtype=object) for c in cells], rows)]
        if stars:
            out += ["---", "Signif. codes:  0 \u2018***\u2019 0.001 \u2018**\u2019 0.01 \u2018*\u2019 0.05 \u2018.\u2019 0.1 \u2018 \u2019 1"]
        return "\n".join(out)


WITHIN = {"exponential": ("weibull", "gompertz", "gengamma"), "weibull": ("gengamma", "rp"), "lognormal": ("gengamma",)}
WITHIN_DIRECT = {"gompertz": ("gompertz3",), "weibull": ("spline",)}                     # zeta = 0; log u(t) linear in log t


def _baselines(a, b):
    """The reason why the baseline of a is not a special case of that of b, or None; models without a distribution have none."""
    one = lambda x, name: [getattr(x, name)] if isinstance(getattr(x, name, None), str) else list(getattr(x, name, None) or ())
    da, db = one(a, "dist") or one(a, "baseline"), one(b, "dist") or one(b, "baseline")
    if not da or not db:
        return None
    if da == db:
        if getattr(a, "scale", None) != getattr(b, "scale", None):
            return "the two models put the covariates on different scales"
        knots = lambda x: [np.asarray(k).tolist() for k in x.knots] if isinstance(x.knots, (list, tuple)) else np.asarray(x.knots).tolist()
        if {"rp", "pwexp", "spline"} & set(da) and knots(a) != knots(b):
            return "the two baselines have different knots or cut points"
    else:
        within = WITHIN_DIRECT if a._r_class == "DirectCIFFit" else WITHIN
        if len(da) != len(db) or not all(x == y or y in within.get(x, ()) for x, y in zip(da, db)):
            return f"the {'/'.join(da)} distribution is not a special case of the {'/'.join(db)} distribution"
        if any(y == "rp" and x != "rp" and s != "PH" for x, y, s in zip(da, db, one(b, "scale"))):
            return "the Weibull model is a special case of the spline model on the proportional-hazards scale only"
    small, large = ({} if getattr(x, "anc", None) is None else x.anc.terms() for x in (a, b))
    if any(not t <= large.get(k, set()) for k, t in small.items()):
        return "covariates of the shape parameters (anc) are missing from the larger model"
    if a._r_class == "DirectCIFFit":
        if a.cond != b.cond:
            return "the two models have different time distributions (cond) of the competing causes"
        own = lambda x: [n for n, r in zip(x.coefficients.names, x.index["role"]) if r in ("tvc", "timing", "shape")]
        lost = [n for n in own(a) if n not in own(b)]
        if lost:
            return f"the parameters {', '.join(lost)} are missing from the larger model"
    return None


def _not_nested(a, b):
    """The reason why a likelihood-ratio test of a within b is not defined, or None (R: .sx_nested)."""
    if a._r_class != b._r_class:
        return "the two models are of different kinds"
    lost = [t for t in a.terms.term_labels if t not in b.terms.term_labels]
    if lost:
        return f"the terms {', '.join(lost)} are missing from the larger model"
    for name in ("strata_vars", "strata_levels", "offset_terms", "cause_offset_formulas", "ties", "link", "estimation", "kind", "type", "cluster_var", "constraint"):
        if getattr(a, name, None) != getattr(b, name, None):
            what = "cause_offset" if name == "cause_offset_formulas" else name.split("_")[0]
            return f"the two models differ in {what}, so their likelihoods are not nested"
    why = _baselines(getattr(a, "base", None) or a, getattr(b, "base", None) or b) or a._nested_in(b)
    if why:
        return why
    if not np.array_equal(a.time, b.time) or not np.array_equal(a.status, b.status):
        return "the two models were not fitted to the same outcome"
    return None


def chosen_rows(parm, names, what="coefficient"):
    """The numbers of the rows named (or numbered from 0) by parm."""
    rows = []
    for k in [parm] if isinstance(parm, str) or np.ndim(parm) == 0 else list(parm):
        i = names.index(k) if k in names else k
        if isinstance(i, (bool, str)) or not isinstance(i, (int, np.integer)) or not -len(names) <= i < len(names):
            raise InvalidInputError(f"parm: there is no {what} {k!r}; the {what}s are {', '.join(names)}")
        rows.append(int(i))
    if not rows:
        raise InvalidInputError(f"parm chooses no {what}")
    return rows


def wald_limits(coefficients, V, parm, level):
    """The Wald limits of the coefficients, or of those named (or numbered from 0) by parm."""
    names, w = coefficients.names, _core.wald(coefficients.values, _core.se_of(V.values), upper_quantile(level))
    tail = _ew.ew(_ew.DIV, _ew.ew(_ew.COMPLEMENT, level), 2)
    columns = [f"{t} %" for t in fmt.format_real(_ew.ew(_ew.MUL, np.array([tail, _ew.ew(_ew.COMPLEMENT, tail)]), 100), 3, trim=True)]
    out = np.column_stack([w["lower"], w["upper"]])
    if parm is None:
        return NamedMatrix(out, names, columns)
    rows = chosen_rows(parm, names)
    return NamedMatrix(out[rows], [names[i] for i in rows], columns)


class SurvXFit(Result):
    """A fitted regression model: what every model answers."""
    _data = _frame = None                       # the data as given (for update()), and what new data need: terms, levels, strata, offset
    _call = None                                # function, formula and arguments

    def __init__(self, **values):
        hidden = {k: values.pop(k) for k in ("_data", "_frame", "_call") if k in values}
        super().__init__(**values)
        if "vcov" in self._slots:
            self.__dict__["vcov_matrix"] = self.__dict__.pop("vcov")        # vcov() is the method; the matrix itself is this attribute
        self.__dict__.update(hidden)

    def __getstate__(self):
        """The data are not pickled or copied with the fit; update() of such a copy needs data."""
        return {k: v for k, v in self.__dict__.items() if k != "_data"}

    def __setstate__(self, state):
        self.__dict__.update(state)

    def _cause(self, cause):
        single_cause(cause)

    def _df(self):
        return len(self.coefficients)

    def _loglik_nobs(self):
        return self.n

    # ---- extractors
    def coef(self, cause=None):
        """The coefficients, by the names of the columns of the design matrix."""
        self._cause(cause)
        return self.coefficients

    def vcov(self, cause=None):
        """The covariance matrix of the coefficients."""
        self._cause(cause)
        return self.vcov_matrix

    def nobs(self):
        """The number of rows used."""
        return self.n

    def logLik(self):
        """The log-likelihood with its degrees of freedom ``df`` and, for the penalty of BIC(), ``nobs``."""
        return LogLik(self.loglik, self._df(), self._loglik_nobs())

    def AIC(self):
        """Akaike's information criterion."""
        return _core.info_criteria(self.loglik, self._df(), self._loglik_nobs())[0]

    def BIC(self):
        """The Bayesian information criterion; for a partial likelihood the penalty counts the events (Volinsky and Raftery 2000)."""
        return _core.info_criteria(self.loglik, self._df(), self._loglik_nobs())[1]

    def formula(self):
        """The formula with the covariate terms, as text."""
        return formula_text(self.terms)

    def model_matrix(self):
        """The design matrix, one row per row used."""
        return NamedMatrix(self.X, None, self._frame.colnames)

    @public()
    def confint(self, parm=None, level=0.95, cause=None):
        """Wald confidence limits of the coefficients.

        parm: names or positions (from 0) of coefficients; None: all. level: confidence level.
        """
        self._cause(cause)
        return wald_limits(self.coefficients, self.vcov_matrix, parm, level)

    def to_frame(self, level=0.95):
        """The table of estimates() as a pandas data frame."""
        return estimates(self, level=level).to_frame()

    # ---- refitting and tests
    def update(self, formula=None, data=None, **changes):
        """The model fitted again with changes.

        formula: a formula in which ``.`` stands for the old left or right side, for example ``"~ . - age"``; terms such as strata() and
        cluster() are kept. data: other data; None: the data of the fit. Any other argument of the function replaces the one of the fit.
        """
        fn, old, args = self._call
        if data is None:
            data = self._data
            if data is None:
                raise InvalidInputError("update(): a copied or stored fit does not hold its data; give data")
        if formula is not None:
            formula = update_formula(deparse(written_out(parse_formula(old), [str(k) for k in column_names(self._data if self._data is not None else data)])), formula)
        return fn(old if formula is None else formula, data, **{**args, **changes})

    def _anova_ok(self):
        pass

    def _nested_in(self, other):
        """A reason of the class itself why the model is not nested in the other, or None."""
        return None

    def _anova_text(self):
        """The model in the heading of the table of anova()."""
        return self.formula().split("~", 1)[1].strip()

    def anova(self, *others):
        """Likelihood-ratio tests of nested models fitted to the same data, the smallest first."""
        fits = [self, *(f for f in others if f is not None)]
        if len(fits) < 2:
            raise InvalidInputError("anova: give two or more nested models fitted to the same data, smallest first")
        for f in fits:
            if not isinstance(f, SurvXFit):
                raise InvalidTypeError(f"anova: every model must be a fitted regression model, not {type(f).__name__}")
            f._anova_ok()
        kinds = list(dict.fromkeys(f._r_class for f in fits))
        if len(kinds) > 1:
            raise InvalidInputError(f"anova: all models must be of the same kind ({', '.join(kinds)})")
        ll = [f.logLik() for f in fits]
        if len({v.nobs for v in ll}) > 1:
            raise InvalidInputError(f"anova: the models were fitted to different numbers of subjects ({', '.join(str(v.nobs) for v in ll)})")
        for k in range(1, len(fits)):
            why = _not_nested(fits[k - 1], fits[k])
            if why:
                raise InvalidInputError(f"anova: model {k} is not nested in model {k + 1} ({why}); order the models from the smallest, or compare "
                                        "models that are not nested with compare_models()")
            if not ll[k].df > ll[k - 1].df:
                raise InvalidInputError(f"anova: model {k + 1} must have more parameters than model {k}")
        value, df = np.array([float(v) for v in ll]), np.array([v.df for v in ll], dtype=np.int64)
        more = df[1:] - df[:-1]
        stat, p = _core.lr_test(value[1:], value[:-1], more)
        return AnovaTable({"loglik": value, "Df": np.r_[math.nan, more], "Chisq": np.r_[math.nan, stat], "Pr(>|Chi|)": np.r_[math.nan, p]},
                          attrs={"formulas": [f._anova_text() for f in fits]})

    # ---- reports
    def _report(self, level, detail):
        raise NotImplementedError

    def __repr__(self):
        return "\n".join(self._report(0.95, False))

    def print(self, level=0.95):
        """Prints the fit with intervals of the given level and returns it."""
        print("\n".join(self._report(level, False)))
        return self

    @public()
    def summary(self, level=0.95):
        """The report with details; ``coef()`` or ``to_frame()`` of the result gives the table of the estimates."""
        return FitSummary(model_call=self.model_call, coefficients=estimates(self, level=level), tables={}, text=self._report(level, True))

    def _estimates(self, level):
        return est_frame(None, self.coefficients.names, "beta", "log hazard ratio", self.coefficients.values, _core.se_of(self.vcov_matrix.values), level, True)
