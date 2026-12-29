"""fg_path(): port of r/R/zze-penfg.R, penalised Fine-Gray regression (ADR-033)."""
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import _finite, _numbers, public
from ._errors import InvalidInputError, NoEventsError, SurvXError, check, warn
from ._formula import formula_text, sx_frame, sx_new_offset, sx_new_strata, sx_new_x, update_formula
from ._lib import lib
from ._models import LogLik, codes_of, own_cause, time_columns
from ._plot._figure import PALETTE, figure
from ._plot._forest import axis_of_ratios
from ._result import Result
from ._rng import resolve_seed
from ._settings import Record
from .cox import _labels, light_frame
from .finegray import FGRows, _case_weights, _censoring_groups, _cif, _model_covariates
from .nonparametric import _call_text
from .results import FitSummary, NamedMatrix, NamedVector, Table

PENALTIES = {"lasso": "LASSO", "ridge": "ridge", "enet": "elastic net", "alasso": "adaptive LASSO", "scad": "SCAD", "mcp": "MCP"}
SELECT = ("cv", "bic", "none")
CHOICES = ("min", "1se", "bic")
LISTED = 12                                  # columns that a legend can name; of more columns the 10 largest are named
REFUSED = {
    "vcov": 'a penalised fit has no covariance matrix of all coefficients; for "alasso", "scad" and "mcp" conditional standard errors are in fit.se and print(fit)',
    "confint": "intervals after selection would not have their nominal level; fit fg() with the selected variables on other data for inference",
    "residuals": "fit fg() with the selected variables and use residuals() of that fit",
    "anova": "a likelihood-ratio test after selection does not have its nominal level; compare fg() fits of prespecified covariates",
    "simulate": "it models the incidence of one cause only, so the competing events of new data are not specified; use csc() or directcif()"}


def _folds(f, cause, folds, seed):
    """The fold of every subject: of whole clusters with cluster(), balanced over the status codes (over whether a cluster has the event)."""
    unit, units = (np.arange(len(f.time)), len(f.time)) if f.cluster is None else codes_of(_labels(f.cluster))
    if folds > units:
        raise InvalidInputError(f"folds must not exceed the number of {'subjects' if f.cluster is None else 'clusters'} ({units})")
    key = f.status if f.cluster is None else np.isin(np.arange(units), unit[f.status == cause])
    out = np.zeros(units, dtype=np.int32)
    check(lib.sc_stratified_folds(units, codes_of(key)[0], folds, seed, out), "folds")
    return out[unit]


def _path(rows, penalty, alpha, gamma, nu, factor, standardize, nl, grid, ratio, nfold, fold, max_iter, tol, trace, names):
    """The solutions at all values of lambda (sc_fg_path), as a dict of arrays."""
    p = rows.p
    r = {k: np.zeros(nl) for k in ("loglik", "df", "kkt", "bic", "cv", "cvse")}
    r.update(lambda_=np.zeros(nl), beta=np.zeros(nl * p), se=np.zeros(nl * p), iter=np.zeros(nl, dtype=np.int32), converged=np.zeros(nl, dtype=np.int32),
             convex=np.zeros(nl, dtype=np.int32), pen_weight=np.zeros(p), init=np.zeros(p), selected=np.zeros(3, dtype=np.int32))
    bad, events = np.zeros(1, dtype=np.int32), np.zeros(1, dtype=np.int32)
    rc = lib.sc_fg_path(*rows.args(), list(PENALTIES).index(penalty), alpha, gamma, factor, int(standardize), nl, grid, ratio, None, nu, nfold, fold, max_iter, tol,
                        int(trace), r["lambda_"], r["beta"], r["se"], r["loglik"], r["df"], r["iter"], r["converged"], r["kkt"], r["convex"], r["bic"], r["cv"], r["cvse"],
                        r["pen_weight"], r["init"], r["selected"], bad, events)
    if rc == -6:
        raise InvalidInputError(f"column '{names[int(bad[0])]}' is constant in the data used by the fit; remove it")
    if rc == -3:
        raise NoEventsError(f"no events of cause {rows.cause} in the data or in a training fold (use fewer folds, or check cause)")
    if rc == -4:
        raise SurvXError("the path cannot be computed: the censoring (entry) model or the initial fit of the adaptive LASSO did not converge, or the coefficients diverged")
    if rc == -2:
        raise InvalidInputError("invalid values, or a fold without rows of positive weight")
    check(rc, "fg_path")
    return {**r, "beta": r["beta"].reshape(nl, p), "se": r["se"].reshape(nl, p), "nevent": int(events[0])}


def _signif4(v):
    return fmt.format_real(np.atleast_1d(_ew.ew(_ew.SIGNIF, np.atleast_1d(np.asarray(v, dtype=np.float64)), 4)))


# ---------------------------------------------------------------------------------------------- the class
class SurvXFGPath(Result):
    """The result of :func:`fg_path`. Attributes: ``lambda_`` (the values, from the largest), ``beta`` and ``se`` (one row per value and one column per
    column of the design matrix; log subdistribution hazard ratios), ``loglik``, ``df``, ``bic``, ``cv``, ``cvse``, ``converged``, ``convex``, ``kkt``
    (largest violation of the optimality conditions), ``pen_weight``, ``init``, ``index`` (a dict from "bic", "min" and "1se" to positions from 0, or
    None), ``folds`` and the data."""
    _r_class = "SurvXFGPath"
    _data = _frame = _call = None
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "n", "time", "status", "X", "cause", "nevent", "entry", "weights", "offset",
              "offset_terms", "strata", "strata_levels", "strata_vars", "cluster", "cens_group", "cens_text", "entry_weights", "cens_z", "cens_formula",
              "trunc_z", "trunc_formula", "penalty", "alpha", "gamma", "nu", "standardize", "penalty_factor", "lambda_", "beta", "se", "loglik", "df",
              "iter", "converged", "kkt", "convex", "bic", "cv", "cvse", "pen_weight", "init", "select", "index", "folds")

    def __init__(self, **values):
        hidden = {k: values.pop(k) for k in ("_data", "_frame", "_call")}
        super().__init__(**values)
        self.__dict__.update(hidden)

    def __getstate__(self):
        """The data are not pickled or copied with the fit; update() of such a copy needs data."""
        return {k: v for k, v in self.__dict__.items() if k != "_data"}

    def __setstate__(self, state):
        self.__dict__.update(state)

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for fg_path(): {REFUSED[generic]}" if generic in REFUSED else super()._undefined_text(generic)

    def _method_keys(self):
        own = {"lasso": ["tibshirani1997"], "ridge": ["friedman2010"], "enet": ["zou_hastie2005"], "alasso": ["zou2006"], "scad": ["fan_li2001", "breheny2011"],
               "mcp": ["zhang2010", "breheny2011"]}[self.penalty]
        return ["fine_gray1999", "fu2017", "friedman2010", "kawaguchi2021" if self.entry is None else "geskus2011", *own, *(["simon2011"] if self.select == "cv" else [])]

    # ---- the choice of lambda
    def _index(self, lambda_, all_ok=True):
        """The position asked for: None is the choice of the fit, "min", "1se", "bic" or a value of the path; None as the answer means all values."""
        nl = len(self.lambda_)
        if lambda_ is None:
            k = {"cv": self.index["min"], "bic": self.index["bic"], "none": None}[self.select]
            if self.select != "none" and k is None:
                raise InvalidInputError("no value of lambda could be chosen (no fit converged); give lambda_")
            if k is None and not all_ok:
                if nl == 1:
                    return 0
                raise InvalidInputError('this path was fitted with select = "none": give lambda_ (a value of fit.lambda_ or "bic")')
            return k
        if isinstance(lambda_, str):
            if lambda_ == "all":
                if not all_ok:
                    raise InvalidInputError("one value of lambda_ is needed")
                return None
            word = [w for w in CHOICES if lambda_ and w.startswith(lambda_)]
            if len(word) != 1:
                raise InvalidInputError(f'lambda_ must be a value of the path, "min", "1se"{", \"bic\" or \"all\"" if all_ok else " or \"bic\""}, not {lambda_!r}')
            if self.index[word[0]] is None:
                raise InvalidInputError(f'lambda_ = "{word[0]}" needs ' + ("a converged fit" if word[0] == "bic" else 'select = "cv"'))
            return self.index[word[0]]
        x = None if isinstance(lambda_, (bool, np.bool_)) else _numbers(lambda_)
        at = np.flatnonzero(self.lambda_ == x[0]) if x and len(x) == 1 else []
        if not len(at):
            raise InvalidInputError(f'lambda_ must be a value of the path (for example fit.lambda_[{min(9, nl - 1)}]), "min", "1se" or "bic"; refit with lambda_ = for another value')
        return int(at[0])

    # ---- the methods of a fit
    @public()
    def coef(self, lambda_=None, cause=None):
        """The coefficients at one value of lambda: a named vector. lambda_: None (the choice of the fit), "min", "1se", "bic" or a value of
        ``fit.lambda_``; "all", or None with select = "none": a matrix with one column per value."""
        own_cause(self.cause, cause)
        k = self._index(lambda_)
        if k is None:
            return NamedMatrix(self.beta.values.T, self.beta.columns, [v.strip() for v in fmt.format_real(_ew.ew(_ew.SIGNIF, self.lambda_, 4), trim=True)])
        return NamedVector(self.beta.values[k], self.beta.columns)

    def nobs(self):
        """The number of subjects."""
        return self.n

    @public()
    def logLik(self, lambda_=None):
        """The log pseudo-likelihood at one value of lambda with its degrees of freedom."""
        k = self._index(lambda_, all_ok=False)
        return LogLik(self.loglik[k], self.df[k], self.n)

    def AIC(self):
        """Akaike's information criterion at the chosen lambda."""
        v = self.logLik()
        return _core.info_criteria(float(v), v.df, v.nobs)[0]

    def BIC(self):
        """The Bayesian information criterion at the chosen lambda, with the number of subjects in the penalty."""
        v = self.logLik()
        return _core.info_criteria(float(v), v.df, v.nobs)[1]

    def formula(self):
        """The formula with the covariate terms, as text."""
        return formula_text(self.terms)

    def model_matrix(self):
        """The design matrix, one row per row used."""
        return NamedMatrix(self.X, None, self.beta.columns)

    def update(self, formula=None, data=None, **changes):
        """The path fitted again with changes: a formula in which ``.`` stands for the old side, other data, or any argument of fg_path()."""
        fn, old, args = self._call
        data = self._data if data is None else data
        if data is None:
            raise InvalidInputError("update(): a copied or stored fit does not hold its data; give data")
        return fn(old if formula is None else update_formula(old, formula), data, **{**args, **changes})

    @public()
    def predict(self, newdata=None, times=None, lambda_=None, cause=None):
        """The cumulative incidence of the cause at chosen times.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of strata() and offset(); None: the rows of the fit.
        times : array-like
            The times, required.
        lambda_ : float, str or None
            None: the choice of the fit; "min", "1se", "bic", or a value of ``fit.lambda_``.
        cause : int or None
            Only the cause of the fit is accepted.

        Returns
        -------
        NamedMatrix
            One row per row of newdata and one column per time; missing where a covariate is missing.
        """
        own_cause(self.cause, cause)
        x = _numbers(times)
        if times is None or not _finite(x):
            raise InvalidInputError("predict(): times must be finite numbers")
        beta, times = np.ascontiguousarray(self.beta.values[self._index(lambda_, all_ok=False)]), np.array(x, dtype=np.float64)
        f = self._frame
        X, strata, offset = sx_new_x(f, newdata)[0], sx_new_strata(f, newdata), sx_new_offset(f, newdata)
        rows = FGRows(self.time, self.status, self.X, self.cause, self.entry, self.weights, self.offset, self.strata, self.cens_group,
                      self.entry_weights or "zhang", self.cens_z, self.trunc_z)
        base, X = rows.baseline_for(beta, X)
        return NamedMatrix(_cif(X, beta, base, times, strata, offset), None, time_columns(times))

    # ---- reports
    def _header(self):
        extra = [k for k, v in (("delayed entry", self.entry), ("case weights", self.weights), ("strata()", self.strata), ("cluster()", self.cluster),
                                ("offset()", self.offset), ("censoring groups", self.cens_group), ("a censoring model", self.cens_z), ("an entry model", self.trunc_z))
                 if v is not None]
        shape = f", alpha = {fmt.format_real([self.alpha])[0]}" if self.penalty == "enet" else f", gamma = {fmt.format_real([self.gamma])[0]}" if self.penalty in ("scad", "mcp") else ""
        return [f"Penalised Fine-Gray regression ({PENALTIES[self.penalty]}{shape}), cause {self.cause}",
                f"n = {self.n}, events of the cause = {self.nevent}, columns = {len(self.beta.columns)}; {len(self.lambda_)} values of lambda from "
                f"{_signif4(self.lambda_[0])[0]} to {_signif4(self.lambda_[-1])[0]}",
                *([f"With {', '.join(extra)} (penalised pseudo-likelihood of fg(), ADR-033)"] if extra else [])]

    def __repr__(self):
        out, k = self._header(), self._index(None)
        if k is None:
            out += ["", 'Path only (select = "none"): coef(x, lambda = ), plot(x), summary(x).']
        else:
            one = self.index["1se"]
            how = f"{len(np.unique(self.folds))}-fold cross-validation (largest criterion)" if self.select == "cv" else "smallest BIC"
            out += ["", f"lambda = {_signif4(self.lambda_[k])[0]} chosen by {how}"
                    + (f"; one-standard-error rule: {_signif4(self.lambda_[one])[0]}" if self.select == "cv" and one is not None else "")]
            b, se = self.beta.values[k], self.se.values[k]
            nz = np.flatnonzero(b != 0)
            out += ["", f"{len(nz)} of {len(b)} columns have a non-zero coefficient{':' if len(nz) else '.'}"]
            if len(nz):
                show, conditional = nz[:40], bool(np.isfinite(se[nz]).any())
                tab = {"": [self.beta.columns[j] for j in show], "coef": _render.num(b[show], 4), "sHR": _render.num(_ew.ew(_ew.EXP, b[show]), 3)}
                if conditional:
                    tab["se (conditional)"] = _render.num(se[show], 4)
                out += _render.table_lines(tab)
                if len(nz) > 40:
                    out.append(f"  ... ({len(nz) - 40} more; see coef(x))")
                if conditional:
                    out.append("The standard errors are conditional on the selected variables and on lambda.")
            if not self.convex[k]:
                out.append("Note: the objective is not locally convex at this solution; other local optima may exist.")
            if not self.converged[k]:
                out.append("Note: the fit at this lambda did not converge.")
        return "\n".join([*out, "", *_render.method_lines(self._method_keys())])

    def _path_columns(self):
        d = {"lambda": self.lambda_, "nonzero": np.count_nonzero(self.beta.values, axis=1), "df": self.df, "loglik": self.loglik, "bic": self.bic,
             "converged": self.converged, "convex": self.convex}
        return d if self.cv is None else {**d, "cv": self.cv, "cvse": self.cvse}

    def summary(self):
        """The report of the path; ``to_frame()`` of the result gives all values of lambda."""
        nl, d = len(self.lambda_), self._path_columns()
        show = np.unique([*range(0, nl, max(1, -(-nl // 12))), nl - 1, *(k for k in self.index.values() if k is not None)])
        tab = {"": [",".join(k for k, v in self.index.items() if v == i) for i in show], "lambda": _signif4(self.lambda_[show]), "nonzero": d["nonzero"][show],
               "loglik": _render.num(self.loglik[show], 3), "BIC": _render.num(self.bic[show], 2)}
        if self.cv is not None:
            tab.update({"CV": _render.num(self.cv[show], 3), "CV se": _render.num(self.cvse[show], 3)})
        text = [*self._header(), "", f"Path ({len(show)} of {nl} values; all with as.data.frame(x)):", *_render.table_lines(tab), "",
                *_render.method_lines(self._method_keys())]
        return FitSummary(model_call=self.model_call, coefficients=Table(d), tables={}, text=text)

    @public(what=("path", "coef"))
    def to_frame(self, what="path", cause=None):
        """A pandas data frame. what: "path" (one row per value of lambda) or "coef" (one row per value and column of the design matrix)."""
        own_cause(self.cause, cause)
        if what == "path":
            return Table(self._path_columns()).to_frame()
        nl, names = len(self.lambda_), self.beta.columns
        return Table({"lambda": np.repeat(self.lambda_, len(names)), "term": np.array(names * nl, dtype=object), "coef": self.beta.values.reshape(-1),
                      "se": self.se.values.reshape(-1)}).to_frame()

    # ---- the figure
    @figure(omit=("shade", "alpha"), type=("both", "path", "select"))
    def plot(self, d, type="both", cause=None):
        """The paths of the coefficients against lambda, and the criterion by which lambda was chosen.

        Parameters
        ----------
        type : {"both", "path", "select"}
            Both panels, the coefficients only, or the criterion only: the cross-validated log pseudo-likelihood with bars of one standard error
            (larger is better), or the BIC (smaller is better).
        cause : int or None
            Only the cause of the fit is accepted.
        interval, reference : bool
            False leaves out the bars of the cross-validation, or the lines at the chosen values of lambda and at a coefficient of zero.
        legend : bool or dict
            False: no legend; a dict sets loc, ncol, title, labels, order, lwd, fontsize. With more than 12 columns it names the 10 with the largest
            coefficients at the smallest lambda.
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale, yscale
            Limits, ticks and scales of the axes, the same for both panels; lambda stands on a logarithmic axis.
        col, lty, lwd, marker : one value or one for every curve
            The curves are the columns of the design matrix and, where it is drawn, the criterion as the last one.
        ax, figsize, style
            Axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``. A value of lambda of 0 has no place
            on the logarithmic axis and is not drawn.
        """
        own_cause(self.cause, cause)
        keep = self.lambda_ > 0
        if not keep.any():
            raise InvalidInputError("nothing to plot: every lambda is 0")
        crit = "cv" if self.cv is not None else "bic" if np.isfinite(self.bic).any() else None
        if crit is None and type != "path":
            if type == "select":
                raise InvalidInputError('there is no criterion to plot: the BIC of this penalty is computed with select = "bic" only')
            type = "path"
        lam, terms = self.lambda_[keep], list(self.beta.columns) if type != "select" else []
        value = {"cv": self.cv, "bic": self.bic, None: self.loglik}[crit][keep]
        own = [] if type == "path" else ["cross-validated log pseudo-likelihood" if crit == "cv" else "BIC"]
        paths = "log subdistribution hazard ratio"
        titles = {"both": ["Coefficient paths", "Cross-validation" if crit == "cv" else "Bayesian information criterion"]}.get(type, [None])
        what = {"cv": "bars: one standard error, larger is better", "bic": "BIC: smaller is better", None: ""}[crit]
        d.texts(xlab="\u03bb (log scale)", ylab=paths if terms else own[0],
                subtitle=f"{PENALTIES[self.penalty]} Fine-Gray model, cause {self.cause}" + (f"; {what}" if own else ""))
        d.axis_texts = [("", v) for v in ([paths] if terms else []) + own]
        d.series([*terms, *own], col=[*(PALETTE[j % len(PALETTE)] for j in range(len(terms))), *([PALETTE[0]] if not terms else ["#404040"])][:len(terms) + len(own)])
        if d.scale["x"] is None:
            d.scale["x"] = "log"
        axes = d.panels(titles)
        if terms:
            ax, B = axes[0], self.beta.values[keep]
            if d.on("reference"):
                ax.axhline(0, color="#A0A0A0", linewidth=0.8, zorder=0.5)
            for j in range(len(terms)):
                d.line(ax, j, lam, B[:, j])
            size = _ew.ew(_ew.ABS, B[-1])
            moved = [j for j in np.argsort(-size, kind="stable") if (B[:, j] != 0).any()]
            d.listed = [terms[j] for j in sorted(moved if len(moved) <= LISTED else moved[:10])]
        if own:
            ax, i, ok = axes[-1], len(terms), np.isfinite(value)
            if crit == "cv" and d.on("interval"):
                lower, upper = (_ew.ew(code, value[ok], self.cvse[keep][ok]) for code in (_ew.SUB, _ew.ADD))
                d._keep(d.bands, i, ax.vlines(lam[ok], lower, upper, color=d.col[i], alpha=0.35, linewidth=d.lwd[i], zorder=1))
            d.marker[i] = d.marker[i] or "o"
            a, = ax.plot(lam[ok], value[ok], linestyle="none", marker=d.marker[i], markersize=3, color=d.col[i], zorder=2)
            d._keep(d.lines, i, a)
        k, one = self._index(None) if self.select != "none" else None, self.index["1se"] if self.select == "cv" else None
        for ax in axes:
            for at, style, text in ((k, (0, (4, 3)), "chosen \u03bb"), (one, ":", "\u03bb of the one-standard-error rule")):
                if at is not None and self.lambda_[at] > 0:
                    line = d.reference_line(ax, x=self.lambda_[at], label=text)
                    if line is not None:
                        line.set_linestyle(style)
                        line.set_linewidth(1.0)
        if d.scale["x"] == "log" and d.ticks["x"] is None:
            d.scale["x"] = None
            for ax in axes:
                ax.set_xscale("log")
                if d.limits["x"]:
                    ax.set_xlim(*d.limits["x"])
                axis_of_ratios(ax, *(d.limits["x"] or ax.get_xlim()))
        out = {"panel": [], "curve": [], "lambda": [], "value": [], "lower": [], "upper": []}

        def rows(panel, name, y, lower=None, upper=None):
            none = np.full(len(y), np.nan)
            for key, v in zip(out, (np.full(len(y), panel, dtype=object), np.full(len(y), name, dtype=object), lam, y, none if lower is None else lower, none if upper is None else upper)):
                out[key].append(v)
        for j, name in enumerate(terms):
            rows("path", name, self.beta.values[keep, j])
        if own:
            rows("select", own[0], value, *((_ew.ew(c, value, self.cvse[keep]) for c in (_ew.SUB, _ew.ADD)) if crit == "cv" else ()))
        return Table({k: np.concatenate(v) for k, v in out.items()})


# ---------------------------------------------------------------------------------------------- the function
def _one(v):
    x = None if isinstance(v, (bool, np.bool_)) else _numbers(v)
    return x[0] if _finite(x) and len(x) == 1 else None


@public(penalty=tuple(PENALTIES), select=SELECT, entry_weights=("zhang", "geskus"))
def fg_path(formula, data, cause=1, penalty="lasso", alpha=0.5, gamma=None, nu=1, lambda_=None, nlambda=100, lambda_min_ratio=None, penalty_factor=None,
            standardize=True, select="cv", folds=10, rng=None, weights=None, censoring_strata=None, entry_weights="zhang", censoring=None, truncation=None,
            max_iter=1000, tol=1e-8):
    """Penalised Fine-Gray regression: LASSO, ridge, elastic net, adaptive LASSO, SCAD and MCP.

    The proportional subdistribution hazards model of Fine and Gray (1999) with a penalty on the coefficients (Fu, Parikh and Zhou 2017), for a sequence of
    values of the tuning parameter lambda, which is chosen by cross-validation or by the Bayesian information criterion.

    Use it when there are competing events and many candidate covariates, possibly correlated and possibly more than events: to select variables (LASSO,
    adaptive LASSO, SCAD, MCP) or to shrink them (ridge, elastic net). For covariates chosen in advance use :func:`fg`, for the rate of a cause
    :func:`csc`.

    Parameters
    ----------
    formula : str
        As in :func:`fg`, with ``strata()``, ``offset()``, ``cluster()`` (folds of whole clusters) and delayed entry; ``frailty()`` and ``tt()`` are refused.
        ``"Event(time, status) ~ ."`` takes all other columns. Every column of the design matrix is penalised separately.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    cause : int
        The event type of interest.
    penalty : {"lasso", "ridge", "enet", "alasso", "scad", "mcp"}
        LASSO, ridge, elastic net, adaptive LASSO, SCAD or MCP.
    alpha : float
        For "enet" only: the share of the LASSO part, in (0, 1].
    gamma : float or None
        Shape of "scad" (above 2; None: 3.7) and of "mcp" (above 1; None: 2.7); no effect on the others.
    nu : float
        For "alasso": the weights are 1 / abs(initial value) ** nu.
    lambda_ : array-like or None
        The values of lambda (``lambda`` in R, a reserved word of Python), sorted from the largest; None: a grid of nlambda values.
    nlambda : int
        Number of values of the default grid.
    lambda_min_ratio : float or None
        Smallest value of the default grid relative to the largest; None: 1e-4 with at least as many subjects as columns, 0.05 otherwise.
    penalty_factor : array-like or None
        One factor of 0 or more per column of the design matrix; 0 leaves a column unpenalised. None: 1.
    standardize : bool
        The penalty applies to columns scaled to variance 1; the coefficients are always on the scale of the data.
    select : {"cv", "bic", "none"}
        How lambda is chosen: cross-validation, BIC, or not at all (path only).
    folds : int
        Number of folds, 2 or more.
    rng : int or numpy.random.Generator
        Required for the folds of ``select="cv"``. A number up to 2**31 - 1 gives the folds of R with ``rng = "core"`` and that seed.
    weights, censoring_strata, entry_weights, censoring, truncation
        Case weights, censoring groups, form of the entry weights, and models of the censoring and entry times, as in :func:`fg`.
    max_iter : int
        Largest number of Newton steps at one lambda.
    tol : float
        Largest violation of the optimality conditions that is accepted.

    Returns
    -------
    SurvXFGPath
        With ``summary()``, ``coef(lambda_)``, ``predict(newdata, times, lambda_)``, ``plot(type)``, ``logLik()``, ``AIC()``, ``BIC()``, ``update()`` and
        ``to_frame(what)``. ``vcov()``, ``confint()``, ``residuals()``, ``anova()`` and ``simulate()`` stop with the reason.

    Notes
    -----
    The fit maximises l(beta) / N - sum q_j p(abs(beta_j)), with l the log pseudo-likelihood of :func:`fg` and N the sum of the case weights. The path is
    computed by cyclic coordinate descent, each value of lambda started at the solution before. A coefficient of 0 means that the column was not selected,
    not that it has no effect; the others are shrunk towards 0. The standard errors of "alasso", "scad" and "mcp" (Fu et al. 2017, equation 11) are
    conditional on the selected variables and on lambda and can be too small. SCAD and MCP are not convex: ``convex`` is False where other local optima
    may exist. Entry, weights, strata and offset are extensions of the published method. Sources: ``sx_references("fg_path")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(2)
    >>> X = r.normal(size=(300, 10))
    >>> t1, t2, end = r.exponential(np.exp(0.6 * X[:, 1] - 0.8 * X[:, 0])), r.exponential(2, 300), r.uniform(0, 3, 300)
    >>> time = np.minimum(np.minimum(t1, t2), end)
    >>> data = {"time": time, "status": np.where(time == end, 0, np.where(t1 < t2, 1, 2)), **{f"x{j + 1}": X[:, j] for j in range(10)}}
    >>> fit = survx.fg_path("Event(time, status) ~ .", data, rng=1)
    >>> bool(fit.coef()["x1"] > 0 > fit.coef()["x2"])
    True
    >>> fit.predict({k: v[:3] for k, v in data.items()}, times=[0.5, 1]).shape
    (3, 2)
    """
    given = {"cause": int(cause), "penalty": penalty, "alpha": alpha, "gamma": gamma, "nu": nu, "lambda_": lambda_, "nlambda": nlambda, "lambda_min_ratio": lambda_min_ratio,
             "penalty_factor": penalty_factor, "standardize": standardize, "select": select, "folds": folds, "rng": rng, "weights": weights,
             "censoring_strata": censoring_strata, "entry_weights": entry_weights, "censoring": censoring, "truncation": truncation, "max_iter": max_iter, "tol": tol}
    defaults = {"cause": 1, "penalty": "lasso", "alpha": 0.5, "gamma": None, "nu": 1, "lambda_": None, "nlambda": 100, "lambda_min_ratio": None, "penalty_factor": None,
                "standardize": True, "select": "cv", "folds": 10, "rng": None, "weights": None, "censoring_strata": None, "entry_weights": "zhang", "censoring": None,
                "truncation": None, "max_iter": 1000, "tol": 1e-8}
    a, g, power, ratio = _one(alpha), None if gamma is None else _one(gamma), _one(nu), None if lambda_min_ratio is None else _one(lambda_min_ratio)
    if a is None or not 0 < a <= 1:
        raise InvalidInputError("alpha must be a number in (0, 1]")
    if gamma is not None and (g is None or penalty == "scad" and g <= 2 or penalty == "mcp" and g <= 1):
        raise InvalidInputError('gamma must exceed 2 for "scad" and 1 for "mcp"')
    g = g if gamma is not None else 2.7 if penalty == "mcp" else 3.7
    if power is None or power <= 0:
        raise InvalidInputError("nu must be a positive number")
    if max_iter < 1:
        raise InvalidInputError("max_iter must be a positive whole number")
    grid = None
    if lambda_ is not None:
        grid = None if isinstance(lambda_, (bool, np.bool_)) else _numbers(lambda_)
        if not _finite(grid) or any(v < 0 for v in grid):
            raise InvalidInputError("lambda_ must be finite numbers >= 0")
        grid = np.sort(np.array(grid, dtype=np.float64))[::-1].copy()
    elif nlambda < 2:
        raise InvalidInputError("nlambda must be a whole number >= 2")
    if lambda_min_ratio is not None and (ratio is None or not 0 < ratio < 1):
        raise InvalidInputError("lambda_min_ratio must be a number between 0 and 1")
    if select == "cv" and folds < 2:
        raise InvalidInputError("folds must be a whole number >= 2")
    seed, source = (resolve_seed(rng), "generator" if isinstance(rng, np.random.Generator) else "user") if select == "cv" else (None, None)

    cause, f = int(cause), sx_frame(formula, data, entry_ok=True, what="fg_path()", specials_ok=True, offset_ok=True, collinear_ok=True)
    names, n = list(f.colnames), len(f.time)
    p = len(names)
    if not p:
        raise InvalidInputError("at least one covariate is needed")
    w = _case_weights(weights, f)
    group, _, text = _censoring_groups(censoring_strata, data, f)
    cz, tz = _model_covariates(censoring, data, f, "censoring"), _model_covariates(truncation, data, f, "truncation")
    if tz is not None and f.entry is None:
        raise InvalidInputError("truncation = ~ ... needs delayed entry: use Event(time, status, entry = entry)")
    if tz is not None and cz is None:
        raise InvalidInputError("truncation = ~ ... needs a censoring model as well (censoring = ~ ...)")
    if cz is not None and f.entry is not None and (f.strata is not None or group is not None):
        raise InvalidInputError("censoring = ~ ... with delayed entry is not available with model strata or censoring_strata yet")
    factor = None
    if penalty_factor is not None:
        factor = None if isinstance(penalty_factor, (bool, np.bool_)) else _numbers(penalty_factor)
        if not _finite(factor) or len(factor) != p or any(v < 0 for v in factor):
            raise InvalidInputError(f"penalty_factor must have one finite value >= 0 per column of the design matrix ({p}: {', '.join(names[:10])}{', ...' if p > 10 else ''})")
        factor = np.array(factor, dtype=np.float64)
    ratio = ratio if ratio is not None else 1e-4 if n >= p else 0.05
    fold = _folds(f, cause, int(folds), seed) if select == "cv" else None
    rows = FGRows(f.time, f.status, f.X, cause, f.entry, w, f.offset, f.strata, group, entry_weights, cz and cz[0], tz and tz[0])
    nl = int(nlambda) if grid is None else len(grid)
    r = _path(rows, penalty, a, g, power, factor, bool(standardize), nl, grid, ratio, 0 if fold is None else int(folds), fold, int(max_iter), float(tol),
              select == "bic" or penalty not in ("ridge", "enet"), names)
    if f.cluster is not None:
        r["se"][:] = np.nan                                       # the sandwich of Fu et al. (2017) does not cover clusters
    index = {k: None if v < 0 else int(v) for k, v in zip(("bic", "min", "1se"), r["selected"])}
    record = Record("fg_path", {"formula": formula, **given, "rng": None}, extra={"lambda_min_ratio": ratio, "gamma": g} if penalty in ("scad", "mcp") else {"lambda_min_ratio": ratio},
                    removed=len(f.mf.omitted), seed=seed, seed_from=source)
    ok = r["converged"].astype(bool)
    fit = SurvXFGPath(settings=record, _record=record, model_call=_call_text("fg_path", formula, given, defaults), _data=data, _call=(fg_path, formula, given),
                      _frame=light_frame(f), terms=f.terms, xlevels=f.xlevels, contrasts=f.contrasts, n=n, time=f.time, status=f.status, X=f.X, cause=cause,
                      nevent=r["nevent"], entry=f.entry, weights=w, offset=f.offset, offset_terms=f.offset_terms, strata=f.strata, strata_levels=f.strata_levels,
                      strata_vars=f.strata_vars, cluster=None if f.cluster is None else _labels(f.cluster), cens_group=group, cens_text=text,
                      entry_weights=None if f.entry is None or cz is not None else entry_weights, cens_z=cz and cz[0], cens_formula=cz and cz[2],
                      trunc_z=tz and tz[0], trunc_formula=tz and tz[2], penalty=penalty, alpha=a if penalty == "enet" else math.nan,
                      gamma=g if penalty in ("scad", "mcp") else math.nan, nu=power if penalty == "alasso" else math.nan, standardize=bool(standardize),
                      penalty_factor=factor, lambda_=r["lambda_"], beta=NamedMatrix(r["beta"], None, names), se=NamedMatrix(r["se"], None, names), loglik=r["loglik"],
                      df=r["df"], iter=r["iter"], converged=ok, kkt=r["kkt"], convex=r["convex"].astype(bool), bic=r["bic"], cv=r["cv"] if select == "cv" else None,
                      cvse=r["cvse"] if select == "cv" else None, pen_weight=NamedVector(r["pen_weight"], names),
                      init=NamedVector(r["init"], names) if penalty == "alasso" else None, select=select, index=index, folds=fold)
    bad = int(np.count_nonzero(~ok))
    if bad:
        warn(f"{bad} of {nl} values of lambda did not converge and are not chosen (increase max_iter or lambda_min_ratio; with many columns SCAD and MCP "
             "estimates can diverge at small lambda)")
    return fit
