"""sx_model() and compare_models(): the comparison of models by cross-validated prediction (r/R/compare.R). The fits, folds and tables are in _crossfit.py, the
printed report in _compare_report.py."""
import inspect

import numpy as np

from . import _compare_report, _core, _crossfit, _ew, _evaluate
from ._args import public
from ._compare_report import order
from ._crossfit import candidate
from ._errors import InvalidInputError, InvalidTypeError, warn
from ._evaluate import text
from ._models import codes_of
from ._plot._figure import figure
from ._plot._rows import draw_rows
from ._result import Result
from ._risk import one_type, one_type_text, reversed_text
from ._rlang import Call, Sym, call_name, deparse, parse_formula
from ._rng import resolve_seed
from ._settings import Record, call_text
from ._validate import scalar, whole
from .binreg import cifreg_binom
from .cox import cox
from .csc import csc
from .cure import cure
from .directcif import directcif
from .fg_path import fg_path
from .rforest import rforest
from .finegray import fg
from .parametric import LABELS, distribution, parsurv
from .pseudo import pseudo_glm
from .results import Table

FITTERS = {"cox": cox, "csc": csc, "fg": fg, "directcif": directcif, "parsurv": parsurv, "cure": cure, "fg_path": fg_path, "rforest": rforest,
           "cifreg_binom": cifreg_binom, "pseudo_glm": pseudo_glm}
AT = {"cifreg_binom": "time", "pseudo_glm": "times"}          # models of the risk at chosen times: fitted at the times of the comparison, unless their own are given
MODELS = tuple(FITTERS)
FRAMES = ("table", "integrated", "fit", "differences", "lr", "threshold")
FIGURES = {"ipa": "IPA (gain over the null model)", "brier": "Brier score (smaller is better)", "auc": "AUC (larger is better)", "calib_error": "calibration error (smaller is better)",
           "ici": "ICI, integrated calibration index (smaller is better)", "oe": "observed / expected risk (closest to 1 is best)",
           "ibs": "integrated Brier score (smaller is better)"}
USE = "summary(), to_frame() and plot()"


def no_model(self, generic, fn):
    if generic == "predict":
        return f"predict() is not defined for the result of {fn}; use {USE}"
    return f"{generic}() is not defined for the result of {fn}, which is an estimator or a table and not a regression model; use {USE}"


# ---------------------------------------------------------------------------------------------- sx_model()
def without(formula, name):
    """The formula without the covariate `name` (a term of its own)."""
    def walk(e):
        if isinstance(e, Sym) and e.name == name:
            return None
        if isinstance(e, Call) and call_name(e) == "+" and len(e.args) == 2:
            a, b = map(walk, e.args)
            return b if a is None else a if b is None else Call(e.fn, (a, b))
        return e
    f = parse_formula(formula)
    rest = walk(f.args[-1])
    return deparse(Call(f.fn, (*f.args[:-1], parse_formula("~1").args[-1] if rest is None else rest)))


class SXModel(Result):
    """A model described by :func:`sx_model`: called with a formula, data and a cause it fits the model. Attributes: ``model`` (the function), ``args`` and
    ``name``."""
    _r_class = "sx_model"
    _slots = ("model", "args", "name")

    def __call__(self, formula, data, cause=1, times=None):
        fn, args, at = FITTERS[self.model], dict(self.args), AT.get(self.model)
        joint = self.model == "cifreg_binom" and args.get("exposure") is not None
        if at is not None and args.get(at) is None:
            if times is None:
                raise InvalidInputError(f"{self.model}() needs {at}")
            if self.model == "cifreg_binom" and not joint and np.size(times) > 1:
                raise InvalidInputError("cifreg_binom() of one cause is a model of one time: compare at one time, give exposure = (all causes together, at several times), or use pseudo_glm()")
            args[at] = float(np.ravel(times)[0]) if np.size(times) == 1 and not joint else times
        if joint and isinstance(args["exposure"], str):
            formula = without(formula, args["exposure"])          # cifreg_binom() takes it as an argument, the other models as a term
        own = "cause" in inspect.signature(fn).parameters and not joint and not (self.model == "pseudo_glm" and args.get("type") == "survival")
        return fn(formula, data, **({"cause": cause} if own else {}), **args)

    def code(self):
        """The model as it is written in a call."""
        more = {**({} if self.name == _name_of(self.model, self.args) else {"name": self.name}), **self.args}
        return f"sx_model({', '.join([repr(self.model), *(f'{k}={v!r}' for k, v in more.items())])})"

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for a model that is not fitted; give it to compare_models(), or call it with a formula and data"

    def __repr__(self):
        return f"Model for compare_models(): {self.name}\n  {self.model}({', '.join(['formula', 'data', *(f'{k}={v!r}' for k, v in self.args.items())])})"


def _listed(v):
    return [v] if isinstance(v, str) else list(v)


def _formula_label(v):
    one = lambda f: deparse(parse_formula(f)) if isinstance(f, str) else str(f)
    return "; ".join(f"{k}: {one(f)}" for k, f in v.items()) if isinstance(v, dict) else one(v)


def _name_of(model, a):
    """A readable name (.sx_model_name of R)."""
    def par(b):
        return LABELS[distribution(b)]
    if model == "csc":
        b = _listed(a.get("baseline", "cox"))
        if b == ["cox"]:
            return "cause-specific Cox"
        return f"parametric {'/'.join(map(par, b))}{' (df %s)' % text(a.get('df', 3)) if 'rp' in [k.lower() for k in b] else ''} cause-specific"
    if model == "directcif":
        how = a.get("estimation", "joint")
        return (f"direct {'/'.join(_listed(a.get('baseline', 'gompertz')))} {'/'.join(_listed(a.get('link', 'PH')))}"
                + (", weighted" if how == "weighted" else f", constrained (G {'/'.join(_listed(a.get('cond', 'weibull')))})" if how == "constrained" else "")
                + "".join(f", {k} {_formula_label(a[k])}" for k in ("timing", "shape") if a.get(k) is not None))
    if model == "parsurv":
        return f"parametric {par(a.get('baseline', 'weibull'))}" + (f" ({a['scale']})" if a.get("scale") is not None else "")
    if model == "cure":
        return f"cure {a.get('type', 'mixture')} {par(a.get('baseline', 'weibull'))}"
    if model == "cifreg_binom":
        if a.get("exposure") is None:
            return f"binomial, {a.get('link', 'logit')} link"
        effect = a.get("effect")
        return f"joint binomial, {'RR' if effect is None else '/'.join(_listed(effect))} of {a['exposure']}" + ("" if a.get("constant", True) else " by time")
    if model == "pseudo_glm":
        return f"pseudo-observations, {a.get('link', 'identity')} link"
    return {"cox": "Cox", "fg": "Fine-Gray", "fg_path": f"penalised Fine-Gray ({a.get('penalty', 'lasso')})", "rforest": "random forest"}[model]


@public()
def sx_model(model, name=None, **args):
    """A model of the package with chosen arguments, for :func:`compare_models` and :func:`model_scan`.

    Use it to give those functions a model that is not among their own candidates, or one of them with other arguments. A model of another package is given to
    them as a function instead.

    Parameters
    ----------
    model : {"cox", "csc", "fg", "directcif", "parsurv", "cure", "fg_path", "rforest", "cifreg_binom", "pseudo_glm"}
        The fitting function. The last two model the risk at chosen times and are fitted at the ``times`` of the comparison, unless ``time`` (``times`` for ``pseudo_glm``) is given here;
        ``cifreg_binom`` takes several times only with ``exposure``, which is taken out of the formula of the comparison.
    name : str, optional
        The name of the model in the tables. None: a name made from the model and its arguments.
    **args
        Arguments of that function, for example ``link="PO"``. ``formula``, ``data`` and ``cause`` come from :func:`compare_models`, and a vector of ``weights``
        cannot follow the folds: these four are refused.

    Returns
    -------
    SXModel
        An object that fits the model when it is called with a formula, data and a cause.

    Notes
    -----
    The values of the arguments are checked when the model is fitted. ``fg_path`` chooses lambda again in every training set and needs
    ``rng`` for it, as does ``rforest``.

    See Also
    --------
    compare_models, model_scan

    Examples
    --------
    >>> import survx
    >>> survx.sx_model("directcif", link="PO", estimation="weighted")
    Model for compare_models(): direct gompertz PO, weighted
      directcif(formula, data, link='PO', estimation='weighted')
    """
    if not isinstance(model, str) or model not in MODELS:
        raise (InvalidInputError if isinstance(model, str) else InvalidTypeError)(
            "sx_model(): model must be one of " + ", ".join(f'"{k}"' for k in MODELS) + "; any other model is given to compare_models() as a function(formula, data)")
    if "weights" in args:
        raise InvalidInputError("sx_model(): weights is a vector for all rows and cannot follow the folds; give a function(formula, data) that takes the weights from a column of data")
    if {"formula", "data", "cause"} & set(args):
        raise InvalidInputError("sx_model(): formula, data and cause are given to compare_models()")
    bad = [k for k in args if k not in inspect.signature(FITTERS[model]).parameters]
    if bad:
        raise InvalidInputError(f"sx_model(): {model}() has no argument {', '.join(bad)}")
    if name is not None and (not isinstance(name, str) or not name):
        raise (InvalidInputError if isinstance(name, str) else InvalidTypeError)("sx_model(): name must be one string")
    if name is None:
        try:
            name = _name_of(model, args)
        except TypeError:
            raise InvalidTypeError(f"sx_model(): an argument of {model}() has the wrong type: {', '.join(f'{k}={v!r}' for k, v in args.items())}") from None
    return SXModel(model=model, args=dict(args), name=name)


def default_models(K):
    return [sx_model("directcif"), sx_model("directcif", link="PO"), sx_model("directcif", estimation="weighted"), sx_model("directcif", link="PO", estimation="weighted"),
            *([sx_model("directcif", estimation="constrained", cond="weibull")] if K >= 2 else []), sx_model("fg"), sx_model("csc")]


# ---------------------------------------------------------------------------------------------- the result
def same(v):
    """The scores without their rounding errors, so that models with the same predictions have the same place."""
    return np.asarray(_ew.ew(_ew.ROUND_DIGITS, np.ascontiguousarray(v, dtype=np.float64), 10))


def mean_ranks(keys):
    """The mean over the columns of the ranks of the rows (equal values share their mean rank, missing ones have none)."""
    out = []
    for v in keys:
        r = [np.count_nonzero(col < a) + (np.count_nonzero(col == a) + 1) / 2 for a, col in zip(v, keys.T) if not np.isnan(a)]
        out.append(_core.reduce(_core.MEAN, np.array(r)) if r else np.nan)
    return np.array(out)


class ModelComparison(Result):
    """The result of :func:`compare_models`. Attributes: ``table`` (one row for each model and time), ``integrated`` (the integrated Brier score), ``threshold``,
    ``lr`` (likelihood-ratio tests of nested pairs; None where not computed), ``fit`` (one row for each model: loglik, npar, aic, converged, folds_failed,
    folds_not_converged), ``measures``, ``by``, ``folds``, ``cause``, ``se``, ``landmark``, ``settings`` and ``model_call``."""
    _r_class = "ModelComparison"
    _report_size = (8.0, 4.5)
    _slots = ("settings", "model_call", "table", "fit", "folds", "cause", "measures", "integrated", "se", "pairs_data", "lr", "threshold", "by", "landmark")

    def _undefined_text(self, generic):
        return no_model(self, generic, "compare_models()")

    def _method_keys(self):
        return ["graf1999", "gerds2006", "kattan2018", "blanche2013", "gerds2014", "austin2020", "holm1979", *(["collett2015"] if "d" in self.measures else []),
                *(["heagerty2000"] if "threshold" in self.measures else []), *(["hastie2009"] if self.folds >= 2 else [])]

    def __repr__(self):
        return "\n".join(_compare_report.lines(self))

    def summary(self):
        """The table with one row for each model and time."""
        return self.table

    def _report_page(self, width, height):
        from . import _report
        return _report.comparison(self, width, height)

    def _block(self, what):
        if not isinstance(what, str) or what not in FRAMES:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in FRAMES))
        if what == "differences":
            p, parts = self.pairs_data, []
            for label, risks in (("cv", p["cv"]), ("apparent", p["app"])):
                has = [m for m, r in enumerate(risks or []) if r is not None]
                t = _evaluate.pair_differences([p["labels"][m] for m in has], p["time"], p["status"], p["times"], self.cause, [risks[m] for m in has], self.measures, None, None, p["cluster"],
                                               p["cens"]) if len(has) > 1 else None
                if t is not None:
                    parts.append({"data": np.array([label] * len(t), dtype=object), **t.to_dict()})
            if not parts:
                raise InvalidInputError('there are no differences: compare two or more models with measures = "brier", "auc" or "ibs"')
            return Table({k: np.concatenate([v[k] for v in parts]) for k in parts[0]})
        out = getattr(self, what)
        if out is None:
            raise InvalidInputError({"lr": "no two models are nested with a likelihood (or the data are clustered), so there is no likelihood-ratio test",
                                     "threshold": 'the values at cutoffs were not computed: use measures = "threshold" and cutoffs =',
                                     "integrated": 'the integrated Brier score was not computed: use measures = "ibs" with two or more times'}[what])
        return out

    def to_frame(self, what="table"):
        """One of the tables as a pandas data frame.

        Parameters
        ----------
        what : {"table", "integrated", "fit", "differences", "lr", "threshold"}
            The measures at each time, the integrated Brier score, the fits to the full data, the differences between every pair of models with p-values adjusted
            by the method of Holm, the likelihood-ratio tests of nested pairs, or the values at the cutoffs.
        """
        return self._block(what).to_frame()

    @figure(omit=("shade", "legend", "alpha"))
    def plot(self, d, measure=None, times=None, highlight=True):
        """One measure of every model, with a panel for each time and the best model on top.

        Parameters
        ----------
        measure : {"ipa", "brier", "auc", "calib_error", "ici", "oe", "ibs"}
            The measure; None: the first of "ipa", "auc", "calib_error" and "ibs" that was computed. "calibration" means "calib_error".
        times : array_like, optional
            Some of the times of the comparison; None: all. No effect on "ibs", which has one value over all times.
        highlight : bool
            The best model of every panel as an orange diamond.
        interval : bool
            The 95% intervals (Brier score, AUC, O/E and integrated Brier score).
        reference : bool
            The line at 0 for "ipa" and at 1 for "oe".
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`. ``col``: the colour of the other models.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        end = "_cv" if self.folds >= 2 else ""
        if measure is None:
            measure = next((k for k in ("ipa", "auc", "calib_error", "ibs") if k in self.table or k == "ibs" and self.integrated is not None), None)
            if measure is None:
                raise InvalidInputError('this comparison has no measure that is drawn: D and the values at cutoffs are tables (print(x), x.to_frame()); the figure shows "brier", "ibs", "auc" '
                                        'or "calibration" of measures =')
        measure = "calib_error" if isinstance(measure, str) and measure == "calibration" else measure
        if not isinstance(measure, str) or measure not in FIGURES:
            raise (InvalidInputError if isinstance(measure, str) else InvalidTypeError)("measure must be one of " + ", ".join(f'"{k}"' for k in FIGURES))
        tab, names = self.table, list(dict.fromkeys(self.table["model"].tolist()))
        M, every = len(names), np.array(list(dict.fromkeys(tab["time"].tolist())))
        if measure == "ibs":
            tab = self._block("integrated")
            V, L, U = (tab[k + end].reshape(M, 1) for k in ("ibs", "lower", "upper"))
            titles, at = [f"times {text(every[0])} to {text(every[-1])}"], [np.nan]
        else:
            if measure + end not in tab:
                raise InvalidInputError(f"this comparison has no {measure}: it was not asked for in measures =")
            keep = np.arange(len(every))
            if times is not None:
                asked = np.atleast_1d(np.asarray(times, dtype=np.float64))
                lost = [t for t in asked.tolist() if t not in every]
                if lost or not len(asked):
                    raise InvalidInputError(f"times: {_evaluate.shown(lost) or 'none'} is not among the times of the comparison ({_evaluate.shown(every)})")
                keep = np.flatnonzero(np.isin(every, asked))
            none = np.full(len(tab), np.nan)
            V, L, U = ((tab[k + end] if k + end in tab else none).reshape(M, -1)[:, keep] for k in (measure, measure + "_lower", measure + "_upper"))
            at = every[keep].tolist()
            titles = [f"time {text(t)}" for t in at]
        keys = same(V if measure in ("brier", "calib_error", "ici", "ibs") else _ew.ew(_ew.ABSDIFF, V, 1) if measure == "oe" else _ew.ew(_ew.NEG, V))         # smaller = better
        rows = order(mean_ranks(np.asarray(keys)), True)[::-1]
        V, L, U, keys = V[rows], L[rows], U[rows], np.asarray(keys)[rows]
        best = [-1 if np.isnan(k).all() else int(np.nanargmin(k)) for k in keys.T]
        if d.o["yscale"] is not None:
            raise InvalidInputError("yscale: the vertical axis holds the names of the models")
        draw_rows(d, [names[i] for i in rows], list(zip(titles, V.T, L.T, U.T)), {"ipa": 0.0, "oe": 1.0}.get(measure), best if highlight else None)
        bars = d.on("interval") and bool(np.isfinite(L).any())
        said = [*(["orange diamond: the best model" + (" at each time" if len(at) > 1 else "")] if highlight and max(best) >= 0 else []), *(["bars: 95% confidence intervals"] if bars else [])]
        told = "; ".join(said)
        d.texts(xlab=FIGURES[measure] + (f", {self.folds}-fold cross-validated" if end else "") + ("" if self.landmark is None else f", from time {text(self.landmark['s'])}"),
                caption=f"{told[:1].upper()}{told[1:]}." if told else None)
        k = len(at)
        return Table({"model": np.tile(np.array([names[i] for i in rows], dtype=object), k), "time": np.repeat(np.array(at, dtype=float), M), "value": V.T.reshape(-1),
                      "lower": L.T.reshape(-1), "upper": U.T.reshape(-1), "best": np.concatenate([np.arange(M) == b for b in best])})


# ---------------------------------------------------------------------------------------------- compare_models()
def _check_by(by, chosen, nt):
    have = [k for k in ("brier", "ibs", "auc") if k in chosen]
    if by is None:
        return have[0] if have else None
    if not isinstance(by, str) or by not in _compare_report.BY:
        raise (InvalidInputError if isinstance(by, str) else InvalidTypeError)(
            'compare_models(): by must be one of "brier", "auc", "ibs" (calibration has no test of a difference between models, so it cannot name the reference)')
    if by not in have:
        raise InvalidInputError(f'compare_models(): by = "{by}" names the best model by a measure that is not computed'
                                f'{" (the integrated Brier score needs two or more times)" if by == "ibs" else ""}: add it to measures =')
    return by


@public(se=("estimated", "conservative"))
def compare_models(formula, data, models=None, times=None, cause=1, folds=5, rng=None, groups=10, measures="auto", se="estimated", by=None, cutoffs=None, landmark=None):
    """Compare models by cross-validated prediction.

    Fits a set of models to the same data and compares how well they predict the probability of the event, or with competing risks the cumulative incidence of one
    cause. Every model is fitted to the full data (apparent performance) and in K-fold cross-validation, with the same folds for all. For each time the Brier
    score, the index of prediction accuracy (IPA), the AUC, the calibration error, the observed/expected ratio and the integrated calibration index are reported,
    with standard errors and the paired difference of every model from the best one.

    Use it when choosing among chosen models for predicting a risk. For an overview of all suitable models use :func:`model_scan`, for models already fitted or
    risks computed elsewhere :func:`assess`, for a test of nested models ``anova()``.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ covariates"``, given to every model. ``strata()``, ``cluster()``, ``offset()`` and ``frailty()`` are passed on; a model that
        cannot use a term is left out with a warning. A dot stands for all other columns.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    models : list, dict or None
        Models of :func:`sx_model` in a list, or a dict by name of such models and functions ``function(formula, data)`` that return a fit. The fit of a function
        is a model of this package, of a class registered with :func:`assess_register`, of lifelines or scikit-survival, or any object with a method
        ``predict(newdata, times, cause)`` that gives the risks (one row per subject, one column per time). None: direct models with a Gompertz baseline (PH and PO
        links, joint and weighted), with two or more causes the constrained PH model with a Weibull G, the Fine-Gray and the cause-specific Cox model.
    times : float or array-like
        The time horizons, positive numbers. Required.
    cause : int
        The cause of interest.
    folds : int
        Number of folds; less than 2: apparent performance only. The folds are stratified by the event status; with ``cluster()`` or ``frailty()`` they keep every
        cluster whole.
    rng : int or numpy.random.Generator
        Required for two or more folds. A whole number gives the folds of R with ``rng = "core"`` and that seed.
    groups : int
        Number of risk groups of the calibration error, at least 2.
    measures : str or list of str
        "auto", or any of "brier" (Brier score and IPA), "ibs" (integrated Brier score, two or more times), "auc", "calibration", "d" (D and R2_D of Royston and
        Sauerbrei; one type of event, no clusters) and "threshold" (with `cutoffs`). "auto": the first four.
    se : {"estimated", "conservative"}
        "estimated" includes the estimation of the censoring distribution in the standard errors (Blanche et al. 2013); "conservative" takes the weights as known.
    by : {"brier", "auc", "ibs"} or None
        The measure that names the best model, from which the differences are taken and by which the printed models are ordered; None: the first of the Brier score,
        the integrated Brier score and the AUC that is computed.
    cutoffs : float, array-like or None
        Risk values in [0, 1] for "threshold" (required there, refused otherwise): a subject is called positive when the predicted risk is at least the cutoff.
    landmark : float or None
        One time s: the models are fitted to the whole follow-up and compared on the risk in the window after s of the subjects event-free and under observation at
        s; `times` are counted from s. Needed with delayed entry.

    Returns
    -------
    ModelComparison
        ``table`` (one row for each model and time; the columns ending in ``_cv`` are cross-validated), ``fit``, ``integrated``, ``lr`` and ``threshold``;
        ``to_frame(what)`` gives them and the differences of all pairs as data frames, ``plot(measure)`` draws one measure and
        :func:`report` writes the whole result to one HTML file.

    Notes
    -----
    Columns of the table. ``brier``, ``ipa``, ``auc`` and ``calib_error`` with their standard errors (from influence functions) and 95% intervals, ``oe`` (observed
    over mean predicted risk), ``ici``, ``e50`` and ``e90`` (the smooth calibration measures of Austin et al. 2020), and the paired differences ``brier_diff`` and
    ``auc_diff`` from the model named in ``reference``. A model that fails in a fold has missing cross-validated measures; the predictions of a fold that did not
    converge are used and counted in ``fit``.

    Reading the result. Lower is better for the Brier score and the calibration measures, higher for the IPA and the AUC; O/E should be close to 1. A difference is
    evidence only when its test says so, and the p-values of many pairs need the adjustment of ``to_frame("differences")``.
    Two models with the same predictions have the difference 0 and no p-value (printed as "the same"). When one model is a special case of
    another and both have a likelihood, use the likelihood-ratio test that is printed: the paired tests of performance measures are unreliable for nested models.

    The concordance index is not shown: it is not proper for risks at a time horizon (Blanche, Kattan and Gerds 2019).

    With `landmark` the risk in the window is (F(s+t) - F(s))/(1 - F(s)); with competing events every cause is needed: :func:`csc` or a joint :func:`directcif`, and
    for :func:`fg` the other causes are fitted with the same formula and made coherent. The use with delayed entry is an extension of van Houwelingen (2007). The
    AIC refers to the fit to the whole data.

    References
    ----------
    Hastie T, Tibshirani R, Friedman J (2009) The Elements of Statistical Learning, 2nd ed. Springer, Section 7.10.

    Gerds TA, Schumacher M (2007) Efron-type measures of prediction error for survival analysis. Biometrics 63:1283-1287.

    Blanche P, Kattan MW, Gerds TA (2019) The c-index is not proper for the evaluation of t-year predicted risks. Biostatistics 20:347-357.

    All references: ``sx_references("compare_models")``.

    See Also
    --------
    sx_model, model_scan, assess, brier_score, decision_curve

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(3)
    >>> x = g.integers(0, 2, 300)
    >>> t1, t2, c = g.exponential(1 / (0.4 * np.exp(0.6 * x))), g.exponential(1 / 0.3, 300), g.uniform(0, 4, 300)
    >>> time = np.minimum(np.minimum(t1, t2), c)
    >>> data = {"time": time, "status": np.where(time == c, 0, np.where(t1 < t2, 1, 2)), "x": x}
    >>> cm = survx.compare_models("Event(time, status) ~ x", data, times=[1, 2], folds=3, rng=1,
    ...                           models={"Fine-Gray": survx.sx_model("fg"), "my model": lambda formula, data: survx.csc(formula, data)})
    >>> cm.measures
    ['brier', 'ibs', 'auc', 'calibration']
    >>> cm.to_frame()[["model", "time"]].shape
    (4, 2)
    """
    typed = dict(locals())
    fn = "compare_models()"
    s = None if landmark is None else scalar(landmark, "landmark")
    if s is not None and not (np.isfinite(s) and s >= 0):
        raise InvalidInputError("landmark must be one finite, non-negative time")
    asked = _crossfit.check_measures(measures, fn)
    q = _crossfit.check_cutoffs(cutoffs, asked is not None and "threshold" in asked, fn)
    cause, folds, groups = _crossfit.check_cause(cause), int(folds), whole(groups, "groups", 2)
    seed = resolve_seed(rng) if folds >= 2 else None
    if times is None:
        raise InvalidInputError("times: give the time horizons as positive numbers")
    ts = _crossfit.check_times(times, "times: give the time horizons as positive numbers")
    given = formula
    formula, d = _crossfit.complete_data(formula, data)
    f = _crossfit.frame_of(formula, d, fn, entry_ok=True)
    late = f.entry is not None and len(f.entry) > 0 and _core.reduce(_core.MAX, f.entry) > 0
    if late and s is None:
        raise InvalidInputError("compare_models(): with delayed entry the models are compared from a time s: give landmark = s; the subjects who entered by s and are event-free at s are "
                                "evaluated, on the risk in the window after s")
    n, K, nt = len(f.time), int(f.status.max()), len(ts)
    if not (f.status == cause).any():
        raise InvalidInputError(f"no events of cause {cause}")
    named = _crossfit.model_list(default_models(K) if models is None else models, SXModel)
    names = list(named)
    group = _crossfit.groups_of(f)
    chosen = ["brier", *(["ibs"] if nt > 1 else []), "auc", "calibration"] if asked is None else asked
    if "ibs" in chosen and nt < 2:
        raise InvalidInputError('measures = "ibs" needs two or more times (the integrated Brier score averages the Brier score over the times)')
    if "d" in chosen:
        if K > 1 or cause != 1:
            raise InvalidInputError(f'{fn}: measures = "d": {_crossfit.ONLY_ONE} (Royston and Sauerbrei 2004; Collett 2015, sec. 3.12.1) and no published definition exists for competing risks')
        if group is not None:
            raise InvalidInputError(f'{fn}: measures = "d": D and R2_D are not defined with clusters or frailty terms (no published form)')
    by = _check_by(by, chosen, nt)

    # the fits and their risks
    fits = [candidate(k, (lambda formula, data, m=m: m(formula, data, cause=cause, times=ts)) if isinstance(m, SXModel) else m, ts, cause, K, s) for k, m in named.items()]
    res = _crossfit.crossfit(formula, d, fits, nt, folds, _crossfit.folds_of(f.status, group, folds, seed) if folds >= 2 else None)
    if not any(r.fitted for r in res):
        raise InvalidInputError("compare_models(): no model could be compared. " + ". ".join(f"Model '{k}' {r.why}" for k, r in zip(names, res)))
    for k, r in zip(names, res):
        if not r.fitted:
            warn(f"model '{k}' is left out: it {r.why}")
    if ((f.status > 0) & (f.status != cause)).any():
        for k, r in zip(names, res):
            if r.fitted and one_type(r.fit):
                warn(one_type_text(f"model '{k}'"))
    app = [r.app for r in res]
    cv = [r.pooled if r.fitted and not r.failed else None for r in res] if folds >= 2 else None
    time, status = f.time, f.status
    if s is not None:                                          # fitted to the whole follow-up, scored on the subjects at risk at the landmark
        keep = np.flatnonzero((time > s) & (f.entry <= s) if late else time > s)
        if len(keep) < 20:
            raise InvalidInputError(f"landmark = {text(s)}: only {len(keep)} of {n} subjects are under observation and event-free at that time (at least 20 are needed)")
        time, status = np.ascontiguousarray(_ew.ew(_ew.SUB, time[keep], s)), status[keep]
        if not (status == cause).any():
            raise InvalidInputError(f"no events of cause {cause} after the landmark")
        app, cv = ([None if r is None else r[keep] for r in v] if v is not None else None for v in (app, cv))
        group = None if group is None else group[keep]
        n = len(keep)
    _crossfit.tell_late(ts, time, fn, s)
    cluster = None if group is None else codes_of(group)[0]
    if cluster is not None and cluster.max() < 1:
        raise InvalidInputError(f"{fn}: at least two clusters are needed for a standard error")

    # the tables
    cens = {"type": 1} if se == "estimated" else None
    cols = _crossfit.measure_table(names, time, status, ts, cause, app, cv, groups, cluster, cens, chosen)
    if "auc" in chosen:
        for i, k in enumerate(names):
            at = slice(i * nt, (i + 1) * nt)
            told = reversed_text(f"model '{k}'", ts, cols["auc"][at], cols["auc_upper"][at])
            if told:
                warn(told)
    if "d" in chosen:
        _crossfit.add_d(cols, time, status, ts, app, cv)
    ibs = _crossfit.integrated_table(names, time, status, ts, cause, app, cv, cluster, cens) if "ibs" in chosen else None
    threshold = Table(_crossfit.threshold_table(names, time, status, ts, cause, app, cv, q)) if q is not None else None
    ll, npar = (np.array(v, dtype=float) for v in zip(*(_crossfit.loglik(r.fit) if r.fitted else (np.nan, np.nan) for r in res)))
    full = np.array([r.fitted and _crossfit.has_full_likelihood(r.fit) for r in res])
    count = lambda k: np.array([np.nan if getattr(r, k) is None else getattr(r, k) for r in res], dtype=float)
    fit = Table({"model": np.array(names, dtype=object), "loglik": ll, "npar": npar, "aic": np.where(full, _crossfit.aic(ll, npar), np.nan),
                 "converged": np.array([_crossfit.converged(r.fit) if r.fitted else None for r in res], dtype=object), "folds_failed": count("failed"),
                 "folds_not_converged": count("not_converged")})
    if by not in (None, "brier"):
        _crossfit.differences_from(by, cols, ibs, names, time, status, ts, cause, app, cv, cluster, cens)
    args = {"models": named, "times": ts, "cause": cause, "folds": folds, "rng": None, "groups": groups, "measures": chosen, "se": se, "by": by, "cutoffs": q, "landmark": s}
    record = Record("compare_models", {"formula": given, **args}, seed=seed, seed_from=None if seed is None else "generator" if isinstance(rng, np.random.Generator) else "user")
    return ModelComparison(settings=record, _record=record, model_call=call_text(compare_models, typed), table=Table(cols), fit=fit,
                           folds=folds, cause=cause, measures=chosen, integrated=ibs, threshold=threshold, se=se, by=by, landmark=None if s is None else {"s": s, "n": n},
                           lr=_crossfit.nested_tests(names, [r.fit for r in res]) if group is None else None,
                           pairs_data={"labels": names, "time": time, "status": status, "times": ts, "app": app, "cv": cv, "cluster": cluster, "cens": cens})
