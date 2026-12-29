"""term_value(): the value of the terms of a fitted model (r/R/zzk-term-value.R). Orchestration only: every model is refitted by its public function with the
formula changed, the folds and the paired differences of the measures come from compare_models(), the tests from the core. The combination of the pieces is an
extension: each ingredient has its source in sx_references("term_value")."""
import re
import warnings

import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._args import public
from ._crossfit import check_measures, check_times, converged
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check
from ._formula import _all_vars, terms_formula, update_formula, written_out
from ._lib import lib
from ._models import _not_nested, codes_of
from ._plot._figure import figure
from ._plot._rows import draw_rows
from ._references import TOPICS
from ._result import Result
from ._reval import Env, evaluate
from ._risk import fixed_time
from ._rlang import Call, Sym, call_name, deparse, parse_expression, parse_formula
from ._rng import resolve_seed
from ._rvalues import as_factor, column_names, row_na
from ._settings import Record
from ._sources import n_rows, rows_of
from .compare import compare_models
from .cox import CoxFit
from .csc import CSCFit, ParCSCFit
from .cure import CureFit
from .directcif import DirectCIFFit
from .fg_path import SurvXFGPath
from .finegray import FineGrayFit
from .frailty import FrailtyFit, _lrt
from .nonparametric import aj, km
from .parametric import ParSurvFit
from .results import Table

ACCEPTED = (CoxFit, FineGrayFit, CSCFit, ParCSCFit, ParSurvFit, FrailtyFit, DirectCIFFit)
SPECIAL = ("strata", "cluster", "frailty", "tt", "offset")
FRAMES = ("summary", "fit", "prediction", "inference", "complexity", "bootstrap", "changes")
THETA = "theta (frailty variance)"
DESIGN = "a feature of the data design: the change of the estimates is shown, it is not a criterion for keeping the feature"
NAN, WIDTH = float("nan"), 110
FIT = ("base", "change", "group", "loglik_base", "loglik_new", "npar_base", "npar_new", "nobs_base", "nobs_new", "aic_diff", "bic_diff", "aic_base", "aic_new", "bic_base", "bic_new",
       "chisq", "df", "p", "test", "converged")
INFERENCE = ("base", "change", "coefficient", "estimate_base", "se_base", "p_base", "estimate_new", "se_new", "p_new", "estimate_diff", "diff_over_se", "se_ratio", "boot_lower",
             "boot_upper", "boot_p")
TEXT = {"base", "change", "group", "kind", "note", "test", "converged", "coefficient", "data", "measure"}
SCORES = {"brier": "Brier score", "auc": "AUC", "ibs": "integrated Brier score"}


def _sub(a, b):
    return float(_ew.ew(_ew.SUB, a, b))


def _frame(names, rows):
    """A table from its rows; None without a row."""
    return Table({k: np.array([r[i] for r in rows], dtype=object if k in TEXT else float) for i, k in enumerate(names)}) if rows else None


def _some(t, keep):
    return Table({k: v[keep] for k, v in t.to_dict().items()})


# ---------------------------------------------------------------------------------------------- terms of a formula
def _factors(label):
    """The factors of a term label a:b:c; colons inside brackets belong to the function call."""
    depth, cut = 0, [-1]
    for i, c in enumerate(label):
        depth += (c in "([") - (c in ")]")
        if c == ":" and depth == 0:
            cut.append(i)
    cut.append(len(label))
    return [label[a + 1:b] for a, b in zip(cut, cut[1:])]


def _kind(label):
    for k in SPECIAL:
        if label.startswith(k + "("):
            return k
    return "interaction" if len(_factors(label)) > 1 else "form" if "(" in label else "covariate"


def _terms(formula):
    """The term labels and the offset() terms of a formula."""
    tt = terms_formula(parse_formula(formula))
    return [*tt.term_labels, *(deparse(tt.variables[i]) for i in tt.offset)]


def _containing(label, labels):
    """The terms that contain the label as a proper part of their factors (marginality)."""
    own = set(_factors(label))
    return [o for o in labels if o != label and len(_factors(o)) > len(own) and own <= set(_factors(o))]


def _listed(values):
    return ", ".join(f"'{v}'" for v in values)


def _drop(formula, labels):
    node = parse_formula(formula)
    keep = [v for v in _terms(formula) if v not in labels]
    return f"{deparse(node.args[0])} ~ {' + '.join(keep) or '1'}" + ("" if terms_formula(node).intercept else " - 1")


def _add(formula, label, names):
    try:
        new = update_formula(formula, f". ~ . + {label}")
    except SurvXError:
        raise InvalidInputError(f"add: '{label}' is not a term of a formula") from None
    old, now = _terms(formula), _terms(new)
    lost, gain = [v for v in old if v not in now], [v for v in now if v not in old]
    if lost:
        raise InvalidInputError(f"add: '{label}' removes {_listed(lost)} from the model; terms to remove are given in drop =")
    if not gain:
        raise InvalidInputError(f"add: '{label}' is in the model already")
    kinds = [_kind(v) for v in gain]
    if len(gain) > 1 and set(kinds) & set(SPECIAL):
        raise InvalidInputError(f"add: '{label}': give strata(), cluster(), frailty(), tt() and offset() each as an element of its own")
    used = list(dict.fromkeys(v for g in gain for v in _all_vars(parse_expression(g))))
    outcome = _all_vars(parse_formula(formula).args[0])
    for v in used:
        if v in outcome:
            raise InvalidInputError(f"add: '{v}' is part of the outcome and cannot be a term of the model")
    for v in used:
        if v not in names:
            raise InvalidInputError(f"add: '{v}' is not a column of the data")
    return new, kinds[0] if len(gain) == 1 else "covariate"


def _swap(node, old, new):
    """One expression inside a formula replaced by another."""
    if node == old:
        return new
    return Call(node.fn, [_swap(a, old, new) for a in node.args], node.names) if isinstance(node, Call) else node


def _entry(formula):
    """The place of the entry time in Event(time, status, entry), or None."""
    left = parse_formula(formula).args[0]
    if call_name(left) != "Event":
        return None
    if "entry" in left.names:
        return left.names.index("entry")
    free = [i for i, n in enumerate(left.names) if n is None]
    order = [k for k in ("time", "status", "entry", "timefix") if k not in left.names]
    i = order.index("entry")
    return free[i] if i < len(free) else None


def _set_entry(formula, name):
    node = parse_formula(formula)
    left = node.args[0]
    if call_name(left) != "Event":
        raise InvalidInputError("delayed entry is given in the response, as Event(time, status, entry = )")
    at = _entry(formula)
    args = [(n, a) for i, (n, a) in enumerate(zip(left.names, left.args)) if i != at]
    if name is not None:
        args.append(("entry", Sym(name)))
    return deparse(Call("~", [Call("Event", [a for _, a in args], [n for n, _ in args]), node.args[1]]))


# ---------------------------------------------------------------------------------------------- the changes
class _Change:
    """One model: the change, its kind and group, the formula and the weights (True: those of the model, None: none, or the name of a column)."""

    def __init__(self, change, kind, group, formula, weights, note=None):
        self.change, self.kind, self.group, self.formula, self.weights, self.note = change, kind, group, formula, weights, note


def _check_fit(fit, name):
    pre = "term_value(): " if name is None else f"term_value(): model '{name}': "
    kind = getattr(fit, "_r_class", None) or type(fit).__name__
    if getattr(fit, "_landmark", None):
        raise InvalidInputError(f"{pre}'{kind}' cannot be used: a landmark model is fitted to the landmark data sets of several landmark times stacked together (clustered on the subject), "
                                "which this function does not rebuild for a changed formula; refit the landmark model with the terms changed and compare the fits with compare_models()")
    if isinstance(fit, ACCEPTED):
        if fit._data is None:
            raise InvalidInputError(f"{pre}a copied or stored fit does not hold its data; fit the model again")
        return
    if isinstance(fit, SurvXFGPath):
        why = "a penalised model has no terms to remove: the penalty chooses them; use fg_path() with its own selection"
    elif isinstance(fit, CureFit):
        why = "a cure model has two formulas (incidence and latency); refit it with the terms changed and compare the fits with compare_models()"
    elif fixed_time(fit):
        why = ("it models the risk at chosen times from an estimating equation and has no likelihood to compare models with; print(fit) shows the Wald test of every coefficient, and "
               "compare_models() compares the predictions with and without a term")
    elif hasattr(fit, "_call") and hasattr(fit, "model_matrix") and fit._call is not None:
        why = "it is not a regression model with a formula of terms"
    else:
        raise InvalidTypeError(f"{pre}give a model fitted by cox(), fg(), csc(), parsurv(), directcif() or a model with frailty()")
    raise InvalidInputError(f"{pre}'{kind}' cannot be used: {why}")


def _changes(fit, formula, drop, add, names):
    """Every change; None for drop and add: every removable term."""
    labels, own = _terms(formula), True if getattr(fit, "weights", None) is not None else None
    entry = _entry(formula) is not None
    design = [*(v for v in labels if _kind(v) == "cluster"), *(["weights"] if own else []), *(["entry"] if entry else [])]
    more = [v for v in design if v not in labels]

    def drop_one(label, joint):
        if label == "weights" and label not in labels:
            return _Change("drop weights", "weights", "design", formula, None, DESIGN)
        if label == "entry" and label not in labels:
            return _Change("drop entry", "entry", "design", _set_entry(formula, None), own, DESIGN)
        k = _kind(label)
        gone = [label, *(_containing(label, labels) if joint else [])]
        return _Change(f"drop {label}{' (all terms containing it)' if joint else ''}", k, "design" if k == "cluster" else "model", _drop(formula, gone), own, DESIGN if k == "cluster" else None)
    if drop is None and add is None:
        out = [drop_one(v, bool(_containing(v, labels))) for v in labels] + [drop_one(v, False) for v in more]
    else:
        out = []
        for v in drop or []:
            joint, label = v.endswith("*"), v.removesuffix("*")
            if label not in labels and label not in design:
                raise InvalidInputError(f"drop: '{label}' is not a term of the model; the terms are {_listed([*labels, *more])}")
            inner = _containing(label, labels)
            if inner and not joint:
                raise InvalidInputError(f"drop: '{label}' cannot be removed alone, because {_listed(inner)} contains it (a model with an interaction keeps its main effects). Remove the "
                                        f"interaction first (drop = '{inner[0]}'), or test that '{label}' has no effect at all, with every term that contains it: drop = '{label}*'")
            if joint and not inner:
                raise InvalidInputError(f"drop: '{v}': no other term contains '{label}'; write drop = '{label}'")
            out.append(drop_one(label, joint))
        for where, v in add or []:
            if where in ("weights", "entry") and v not in names:
                raise InvalidInputError(f"add: {where} = '{v}' is not a column of the data")
            if where == "weights":
                if own:
                    raise InvalidInputError("add: the model has weights already")
                if not isinstance(fit, (CoxFit, FineGrayFit, ParSurvFit)):
                    raise InvalidInputError("add: this model has no case weights (cox(), fg() and parsurv() have)")
                out.append(_Change(f"add weights ({v})", "weights", "design", formula, v, DESIGN))
            elif where == "entry":
                if entry:
                    raise InvalidInputError("add: the model has delayed entry already")
                out.append(_Change(f"add entry ({v})", "entry", "design", _set_entry(formula, v), own, DESIGN))
            else:
                new, k = _add(formula, v, names)
                if k == "tt" and getattr(fit, "tt", None) is None:
                    raise InvalidInputError("add: tt() needs the function tt = of cox(); fit the model with tt = and add terms to it")
                out.append(_Change(f"add {v}", k, "design" if k == "cluster" else "model", new, own, DESIGN if k == "cluster" else None))
    if not out:
        raise InvalidInputError("term_value(): the model has no term to change; give add = to try a term")
    seen = set()
    for c in out:
        if c.change in seen:
            raise InvalidInputError(f"the change '{c.change}' is given twice")
        seen.add(c.change)
    return out


# ---------------------------------------------------------------------------------------------- refitting
class _Null:
    """A Cox, cause-specific Cox or Fine-Gray model without any covariate: its (pseudo) log-likelihood is the one at beta = 0 of the model as fitted, with its
    strata, offset and weights."""
    converged = True

    def __init__(self, loglik, nobs, outcome):
        self.loglik, self.nobs, self.outcome = loglik, nobs, outcome


class _Marginal:
    """The Kaplan-Meier or Aalen-Johansen estimate as the risk of every subject."""

    def __init__(self, outcome, data):
        status = evaluate(parse_expression(outcome), Env(data)).status
        self.curve = (aj if status.max() > 1 else km)(f"{outcome} ~ 1", data)

    def predict(self, newdata, times, cause=1):
        p = self.curve.predict(times=times)
        v = _ew.ew(_ew.SUB, 1, p["surv"]) if "surv" in p else p[f"cif.{cause}"]
        return np.tile(np.asarray(v, dtype=np.float64), (n_rows(newdata), 1))


def _null(fit, formula, own):
    if isinstance(fit, (_Null, FrailtyFit)) or parse_formula(formula).args[0] != parse_formula(own).args[0]:         # another outcome (entry)
        return None
    if isinstance(fit, (CoxFit, FineGrayFit)):
        ll = fit.loglik_null
    elif isinstance(fit, CSCFit):
        ll = _core.reduce(_core.SUM, np.array([m.loglik_null for m in fit.models.values()], dtype=np.float64))
    else:
        return None
    return _Null(float(ll), _likelihood(fit)[2], deparse(parse_formula(formula).args[0]))


def _likelihood(fit):
    """log-likelihood, parameters and events."""
    if isinstance(fit, _Null):
        return fit.loglik, 0.0, fit.nobs
    v = fit.logLik()
    return float(v), float(v.df), float(v.nobs)


def _only_design(formula):
    return all(_kind(v) in ("strata", "cluster", "offset") for v in _terms(formula))


def _coefficients(fit):
    """name: (estimate, standard error, Wald p) of every coefficient; competing-risks models: one block for each cause."""
    if isinstance(fit, _Null):
        return {}
    b, V = fit.coef(), fit.vcov()
    blocks = [(f"{k}: ", b[k], V[k]) for k in b] if isinstance(b, dict) else [("", b, V)]
    out = {}
    for pre, est, v in blocks:
        se = _core.se_of(v.values)
        # Wald p-value 2 Phi(-|b / se|): the lower tail, so that a small value is not lost by cancellation
        p = _ew.ew(_ew.MUL, 2, _pnorm(_ew.ew(_ew.NEG, _ew.ew(_ew.ABS, _ew.ew(_ew.DIV, est.values, se)))))
        out.update({pre + n: (float(x), float(s), float(q)) for n, x, s, q in zip(est.names, est.values, se, p)})
    if isinstance(fit, FrailtyFit):                       # a parameter of the model on the boundary of its space: no Wald p
        out[THETA] = (float(fit.theta), float(fit.theta_se), NAN)
    return out


def _pnorm(z):
    return np.array([lib.sc_pnorm(float(v)) if not np.isnan(v) else NAN for v in np.atleast_1d(z)])


# ---------------------------------------------------------------------------------------------- the blocks of one model
class _One:
    """The model as fitted, its changes and what is computed from them."""

    def __init__(self, fit, name, several, drop, add, times):
        self.fit, self.name, self.pre = fit, name, f"[{name}] " if several else ""
        fn, given, args = fit._call
        data, names = fit._data, [str(k) for k in column_names(fit._data)]
        self.formula = deparse(written_out(parse_formula(given), names))
        self.fn, self.args = fn, {k: v for k, v in args.items() if k != "weights"}
        self.specs = [_Change("as fitted", "base", "base", self.formula, True if args.get("weights") is not None else None), *_changes(fit, self.formula, drop, add, names)]
        # the same rows for every model: the complete cases of every variable that any of them uses
        raw = {str(k): data[k] for k in column_names(data)}
        env = Env(raw, train=False)
        used = [set(_all_vars(parse_formula(s.formula))) | ({s.weights} if isinstance(s.weights, str) else set()) for s in self.specs]

        def complete(names):
            bad = np.zeros(n_rows(data), dtype=bool)
            for v in names & set(raw):
                bad |= np.asarray(row_na(env.get(v)), dtype=bool)
            return ~bad
        keep, own = complete(set().union(*used)), complete(used[0])
        if self.specs[0].weights:
            raw[".tv_w"] = np.asarray(args["weights"], dtype=np.float64)
        self.data = raw if keep.all() else rows_of(raw, np.flatnonzero(keep))
        self.n = int(np.count_nonzero(keep))
        self.notes, self.why = [], [None] * len(self.specs)
        self.fits = [self._try(0)]
        first = self.fits[0]
        if first is None:
            raise InvalidInputError(f"term_value(): the model could not be refitted to the complete cases: {self.why[0]}")
        if np.array_equal(keep, own):                                   # the data may have been changed since the fit
            a, b = float(fit.loglik if hasattr(fit, "loglik") else fit.logLik()), _likelihood(first)[0]
            if fit.n != first.n or np.isfinite([a, b]).all() and _ew.ew(_ew.ABSDIFF, a, b) > _ew.ew(_ew.MUL, 1e-6, _ew.ew(_ew.ADD, 1, _ew.ew(_ew.ABS, a))):
                raise InvalidInputError(f"term_value(): the call of the model gives another model now (log-likelihood {b:.8g}, not {a:.8g}): the data have changed since the fit; fit the "
                                        "model again")
        for i, s in enumerate(self.specs[1:], 1):
            null = _null(first, s.formula, self.formula) if s.weights == self.specs[0].weights and _only_design(s.formula) and s.kind not in ("strata", "offset") else None
            self.fits.append(self._try(i) if null is None else null)
            if self.fits[i] is None:
                self.notes.append(f"{self.pre}{s.change}: the model could not be fitted ({self.why[i]})")
        self.cause = int(getattr(fit, "cause", None) or getattr(fit, "fg_cause", None) or 1)
        time, status = np.asarray(first.time), np.asarray(first.status)
        events = time[status == self.cause]
        events = events if len(events) else time[status > 0]
        self.times = np.array(list(dict.fromkeys(_core.quantile(events, [0.25, 0.5, 0.75]).tolist()))) if times is None else times
        self.lik = [None if f is None else _likelihood(f) for f in self.fits]
        self.coefs = [None if f is None else _coefficients(f) for f in self.fits]

    def refit(self, spec, data):
        w = {} if spec.weights is None else {"weights": data[".tv_w" if spec.weights is True else spec.weights]}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return self.fn(spec.formula, data, **self.args, **w)

    def _try(self, i):
        try:
            return self.refit(self.specs[i], self.data)
        except SurvXError as e:
            self.why[i] = str(e)

    # ---- likelihood
    def pair(self, spec, base, new, lb, ln):
        """The likelihoods of both models. The model without the frailty is the fit at theta = 0, the only likelihood comparable with the marginal one (Self and Liang
        1987). Returns the frailty fit or None, and the two."""
        gone = spec.change.startswith("drop")
        f = base if gone else new
        if spec.kind != "frailty" or not isinstance(f, FrailtyFit):
            return None, lb, ln
        full = lb if gone else ln
        without = (float(f.loglik0), full[1] - 1, full[2])
        return (f, full, without) if gone else (f, without, full)

    def criteria(self, spec, lb, ln):
        """AIC and BIC of both models and their differences base - new, missing where the likelihoods are not comparable."""
        (a1, b1), (a2, b2) = (_core.info_criteria(*v) for v in (lb, ln))
        comparable = spec.group != "design" and spec.kind != "strata"
        return [_sub(a1, a2) if comparable else NAN, _sub(b1, b2) if comparable else NAN, a1, a2, b1, b2]

    def _no_test(self, spec, small, large):
        """The reason why there is no likelihood-ratio test, or None."""
        null = isinstance(small, _Null)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                if not null:
                    small._anova_ok()
                large._anova_ok()
            except SurvXError as e:
                return str(e).removeprefix("anova: ")
        if getattr(large, "robust", False) or not null and getattr(small, "robust", False):
            return "the variance is robust (clusters), and the likelihood-ratio test ignores it"
        if spec.kind == "strata":
            return "the partial likelihoods of a stratified and an unstratified model differ: judge strata() by the prediction block"
        if spec.kind == "offset":
            return "an offset() is a coefficient fixed at 1: the models are not nested"
        if _likelihood(small)[2] != _likelihood(large)[2]:
            return "the models use different numbers of events"
        return None if null else _not_nested(small, large)

    def fit_block(self):
        rows, base, lb = [], self.fits[0], self.lik[0]
        for i, s in enumerate(self.specs[1:], 1):
            f, ln = self.fits[i], self.lik[i]
            r = dict.fromkeys(FIT, NAN) | dict(base=self.name, change=s.change, group=s.group, loglik_base=lb[0], npar_base=lb[1], nobs_base=lb[2], converged=None, test=None)
            rows.append(r)
            if f is None:
                r["test"] = f"not fitted: {self.why[i]}"
                continue
            r.update(converged=isinstance(f, _Null) or converged(f), nobs_new=ln[2], loglik_new=ln[0], npar_new=ln[1])
            if s.group == "design":
                r["test"] = "none: a feature of the data design, not a selection criterion"
                r.update(zip(("aic_base", "aic_new", "bic_base", "bic_new"), self.criteria(s, lb, ln)[2:]))
                continue
            frail, b, n = self.pair(s, base, f, lb, ln)
            if frail is not None:
                r.update(loglik_base=b[0], npar_base=b[1], loglik_new=n[0], npar_new=n[1])
                lr = _lrt((lb if frail is base else ln)[0], frail.loglik0, frail.boundary)
                r.update(chisq=lr["statistic"], df=1, p=lr["p.value"], test="likelihood ratio, variance of the frailty on the boundary (half chi-square)")
            else:
                small, large, ls, ll = (f, base, ln, lb) if s.change.startswith("drop") else (base, f, lb, ln)
                why, df = self._no_test(s, small, large), ll[1] - ls[1]
                if why:
                    r["test"] = f"none: {why}"
                elif df > 0:
                    (stat,), (p,) = _core.lr_test(ll[0], ls[0], df)
                    r.update(chisq=float(stat), df=df, p=float(p), test="likelihood ratio")
                else:
                    r["test"] = "none: the change adds no parameter"
            if r["chisq"] < 0:
                r.update(chisq=NAN, df=NAN, p=NAN, test="none: the larger model has the lower likelihood (not converged, or not nested)")
            r.update(zip(("aic_diff", "bic_diff", "aic_base", "aic_new", "bic_base", "bic_new"), self.criteria(s, b, n)))
        return [[r[k] for k in FIT] for r in rows]

    def complexity(self):
        count = lambda c: NAN if c is None else sum(k != THETA for k in c)
        npar = lambda v: NAN if v is None else v[1]
        return [[self.name, s.change, npar(self.lik[0]), npar(v), npar(self.lik[0]) - npar(v), count(self.coefs[0]), count(c)] for s, v, c in zip(self.specs[1:], self.lik[1:], self.coefs[1:])]

    def inference(self, boot):
        """Every coefficient of either model, the one of the term removed or added too."""
        rows, cb, none = [], self.coefs[0], (NAN, NAN, NAN)
        for s, cn in zip(self.specs[1:], self.coefs[1:]):
            for k in {} if cn is None else dict.fromkeys([*cb, *cn]):
                a, z = cb.get(k, none), cn.get(k, none)
                both = not (np.isnan(a[0]) or np.isnan(z[0]))
                d = _sub(a[0], z[0]) if both else NAN
                rows.append([self.name, s.change, k, *a, *z, d, float(_ew.ew(_ew.DIV, d, a[1])) if both else NAN, float(_ew.ew(_ew.DIV, z[1], a[1])) if both else NAN,
                             *boot.get((s.change, k), none)])
        return rows

    # ---- prediction
    def prediction(self, measures, folds, by, seed):
        """The paired differences and the comparison of compare_models(). Design features are not judged by prediction."""
        weighted, mute = bool(self.specs[0].weights), []
        for s, f in zip(self.specs, self.fits):               # without covariates the risk is the Kaplan-Meier or Aalen-Johansen estimate, which knows no strata, offset or weights
            if isinstance(f, _Null) and (weighted or any(_kind(v) in ("strata", "offset") for v in _terms(s.formula))):
                mute.append(s.change)
        at = [i for i, (s, f) in enumerate(zip(self.specs, self.fits)) if f is not None and s.group != "design" and s.change not in mute]
        if len(at) < 2:
            return None, None
        if weighted:
            self.notes.append(f"{self.pre}the prediction measures are computed without the case weights")
        self.notes += [f"{self.pre}{v}: no measures of prediction, because the model has no covariate left and its strata, offset or weights do not enter a Kaplan-Meier estimate" for v in mute]

        def model(i):
            f, s = self.fits[i], self.specs[i]
            if isinstance(f, _Null):
                return lambda formula, data: _Marginal(f.outcome, data)
            return lambda formula, data: f if n_rows(data) == self.n else self.refit(s, data)
        formula = self.formula
        if _cluster_term(formula) is None:                                              # folds of whole clusters when a change brings in a frailty() term
            formula = next((self.specs[i].formula for i in at[1:] if _cluster_term(self.specs[i].formula, ("frailty",))), formula)
        nt = len(self.times)
        chosen = ["brier", *(["ibs"] if nt > 1 else []), "auc", "calibration"] if measures is None else [m for m in measures if m != "ibs" or nt > 1]
        with warnings.catch_warnings(record=True) as said:
            warnings.simplefilter("always")
            try:
                res = compare_models(formula, self.data, models={self.specs[i].change: model(i) for i in at}, times=self.times, cause=self.cause, folds=folds, rng=seed, measures=chosen, by=by)
            except SurvXError as e:
                self.notes.append(f"{self.pre}prediction block not computed: {e}")
                return None, None
        self.notes += [f"{self.pre}prediction: {v}" for v in dict.fromkeys(str(w.message) for w in said if w.category is UserWarning)]
        try:
            d = res._block("differences")
        except InvalidInputError:
            return None, res
        own = d["model"] == "as fitted"
        keep = own | (d["reference"] == "as fitted")
        d, own = _some(d, keep), own[keep]
        # model minus reference, turned so that the difference is always base - new
        t = {"base": np.full(len(d), self.name, dtype=object), "change": np.where(own, d["reference"], d["model"]), "data": d["data"], "measure": d["measure"], "time": d["time"],
             "difference": np.where(own, d["difference"], _ew.ew(_ew.MUL, d["difference"], -1)), "se": d["se"], "p": d["p"], "p_holm": np.full(len(d), NAN)}
        keys = [f"{a} {b} {c}" for a, b, c in zip(t["data"], t["measure"], t["time"])]
        for g in dict.fromkeys(keys):
            i = np.array([k == g for k in keys])
            out = np.empty(int(np.count_nonzero(i)))
            check(lib.sc_p_adjust_holm(len(out), np.ascontiguousarray(t["p"][i], dtype=np.float64), out), "p-value adjustment")
            t["p_holm"][i] = out
        return Table(t), res

    # ---- bootstrap of the change of the AIC and of every coefficient
    def bootstrap(self, B, seed, level):
        """Whole clusters are drawn when the model, or a change, has frailty() or cluster(); a cluster drawn twice is two clusters."""
        specs, term = self.specs, next((v for v in (_cluster_term(s.formula) for s in self.specs) if v), None)
        rows = None
        if term is not None:
            of = parse_expression(term).args[0]
            code = as_factor(evaluate(of, Env(self.data, train=False))).codes
            rows = [np.flatnonzero(code == c) for c in dict.fromkeys(code.tolist())]
            new = [(Call(k, [of]), Call(k, [Sym(".tv_c")])) for k in ("frailty", "cluster")]
            specs = []
            for s in self.specs:
                node = parse_formula(s.formula)
                for a, b in new:
                    node = _swap(node, a, b)
                specs.append(_Change(s.change, s.kind, s.group, deparse(node), s.weights))
        draws = _core.resample(self.n if rows is None else len(rows), B, seed)
        aic, coef = [[] for _ in specs], [{} for _ in specs]
        for draw in draws:
            if rows is None:
                data = rows_of(self.data, draw)
            else:
                data = rows_of(self.data, np.concatenate([rows[c] for c in draw]))
                data[".tv_c"] = np.repeat(np.arange(1, len(draw) + 1), [len(rows[c]) for c in draw])
            try:
                fb = self.refit(specs[0], data)
                lb, cb = _likelihood(fb), _coefficients(fb)
            except SurvXError:
                continue
            for i, s in enumerate(specs[1:], 1):
                try:
                    f = _null(fb, s.formula, specs[0].formula) if isinstance(self.fits[i], _Null) else self.refit(s, data)
                except SurvXError:
                    continue
                _, b, n = self.pair(s, fb, f, lb, _likelihood(f))
                aic[i].append(self.criteria(s, b, n)[0])
                cn = _coefficients(f)
                for k in cb:
                    if k in cn:
                        coef[i].setdefault(k, []).append(_sub(cb[k][0], cn[k][0]))
        alpha = _ew.ew(_ew.SUB, 1, level)
        probs = [float(_ew.ew(_ew.DIV, alpha, 2)), float(_ew.ew(_ew.SUB, 1, _ew.ew(_ew.DIV, alpha, 2)))]
        finite = lambda v: np.array([x for x in v if np.isfinite(x)], dtype=np.float64)
        limits, inference = [], {}
        for i, s in enumerate(self.specs[1:], 1):
            v = finite(aic[i])
            if s.group == "model" and len(v):
                limits.append([self.name, s.change, *_core.quantile(v, probs), float(_ew.ew(_ew.DIV, np.count_nonzero(v > 0), len(v))), len(v), B])
            for k, d in coef[i].items():
                d = finite(d)
                if len(d):                            # (count + 1) / (samples + 1): never exactly 0 (Davison and Hinkley 1997, ch. 4)
                    least = min(np.count_nonzero(d <= 0), np.count_nonzero(d >= 0)) + 1
                    inference[s.change, k] = (*_core.quantile(d, probs), float(_ew.ew(_ew.PMIN, _ew.ew(_ew.MUL, 2, _ew.ew(_ew.DIV, least, len(d) + 1)), 1)))
        return limits, inference


def _cluster_term(formula, kinds=("frailty", "cluster")):
    return next((v for v in _terms(formula) if _kind(v) in kinds), None)


# ---------------------------------------------------------------------------------------------- printing
def _num(v, digits=3):
    return "" if v is None or np.isnan(v) else fmt_g(v, digits)


def fmt_g(v, digits):
    """formatC(format = "g")."""
    return ("Inf" if v > 0 else "-Inf") if np.isinf(v) else f"{v:.{digits}g}"


def _signed(v, digits=3):
    return "" if np.isnan(v) else ("+" if v > 0 else "") + fmt_g(v, digits)


def _left(names, rows, width=WIDTH):
    """print() of a data frame of texts with right = FALSE and without row names."""
    wide = [max(len(n), *(len(r[j]) for r in rows)) for j, n in enumerate(names)]
    blocks, now, used = [], [], 0
    for j, w in enumerate(wide):
        if now and used + 1 + w >= width:
            blocks.append(now)
            now, used = [], 0
        now.append(j)
        used += 1 + w
    return ["".join(" " + r[j].ljust(wide[j]) for j in b) for b in (*blocks, now) for r in (names, *rows)]


# ---------------------------------------------------------------------------------------------- the result
class SurvXTermValue(Result):
    """The result of :func:`term_value`. Attributes: ``bases`` (names of the models), ``changes``, ``fit``, ``prediction``, ``inference``, ``complexity`` and
    ``bootstrap`` (tables, see :meth:`to_frame`; None where not computed), ``comparison`` (the result of compare_models() for each model), ``notes``, ``times``,
    ``cause``, ``folds``, ``B``, ``level``, ``n``, ``prediction_done``, ``settings`` and ``model_call``."""
    _r_class = "SurvXTermValue"
    _slots = ("settings", "model_call", "bases", "changes", "fit", "prediction", "inference", "complexity", "bootstrap", "comparison", "level", "folds", "B", "times", "cause",
              "prediction_done", "n", "notes")
    _WHY = {"coef": 'use coef() of the model, or x.to_frame("inference") for the coefficients without and with each change', "vcov": "use vcov() of the model",
            "confint": 'use confint() of the model; the bootstrap interval of the change of the AIC is x.to_frame("bootstrap")',
            "logLik": 'the log-likelihoods are in x.to_frame("fit")', "residuals": "use residuals() of the model", "update": "call term_value() again",
            "formula": "the formulas of the changes are in the call of the model", "model.matrix": "use model_matrix() of the model",
            "AIC": 'the differences of the AIC are in x.to_frame("fit")', "BIC": 'the differences of the BIC are in x.to_frame("fit")', "anova": 'the tests are in x.to_frame("fit")',
            "predict": "a table of changes; use predict() of the model itself", "simulate": "a table of changes; use simulate() of the model itself"}

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for the value of terms (term_value()): {self._WHY[generic]}"

    def _method_keys(self):
        return TOPICS["term_value"]

    def nobs(self):
        """The number of subjects."""
        return self.n

    def table(self, what="summary"):
        """One of the tables as a :class:`Table`; see :meth:`to_frame`."""
        if not isinstance(what, str) or what not in FRAMES:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in FRAMES))
        r = self.summary() if what == "summary" else getattr(self, what)
        if r is None:
            why = {"bootstrap": "use B = to bootstrap the change of the AIC", "prediction": "the prediction block could not be computed (see x.notes)",
                   "inference": "the models share no coefficient"}.get(what, "it is empty")
            raise InvalidInputError(f"there is no '{what}' block: {why}")
        return r

    def to_frame(self, what="summary"):
        """A table of the result as a pandas data frame.

        what: "summary" (one row for each change), "fit" (log-likelihoods, parameters, AIC, BIC and test), "prediction" (paired differences of the measures),
        "inference" (every coefficient of both models), "complexity", "bootstrap" (interval of the difference of the AIC) or "changes".
        """
        return self.table(what).to_frame()

    def summary(self):
        """One row for each change: parameters, differences of AIC and BIC, the test, the largest change of a coefficient and of a standard error, and the paired
        difference of the first measure with its p-value."""
        f, inf = self.fit, self.inference
        out = {k: f[k] for k in ("base", "change", "group")} | {"npar": f["npar_new"]} | {k: f[k] for k in ("aic_diff", "bic_diff", "chisq", "df", "p")}
        rows = list(zip(f["base"], f["change"]))
        if inf is not None:
            for name, col, code in (("max_coef_change", "estimate_diff", _core.MAXABS), ("max_se_ratio", "se_ratio", _core.MAX)):
                v = [inf[col][(inf["base"] == b) & (inf["change"] == c) & (inf["coefficient"] != THETA)] for b, c in rows]
                out[name] = np.array([_core.reduce(code, x[~np.isnan(x)]) if (~np.isnan(x)).any() else NAN for x in v])
        pr = self.prediction
        m = None if pr is None else next((k for k in SCORES if k in pr["measure"]), None)
        if m is not None:
            which = "cv" if self.folds >= 2 else "apparent"
            p = _some(pr, (pr["data"] == which) & (pr["measure"] == m))
            if len(p):
                p = _some(p, np.isnan(p["time"]) if np.isnan(p["time"][0]) else p["time"] == p["time"][0])
            at = {k: i for i, k in reversed(list(enumerate(zip(p["base"], p["change"]))))}
            for name, col in ((f"{m}_{which}", "difference"), (f"p_holm_{m}", "p_holm")):
                out[name] = np.array([p[col][at[k]] if k in at else NAN for k in rows], dtype=float)
        return Table(out)

    # ---- the three tables of one change
    def _general(self, base, change):
        f, c = (_some(t, (t["base"] == base) & (t["change"] == change)) for t in (self.fit, self.complexity))
        f, c = ({k: v[0] for k, v in t.to_dict().items()} for t in (f, c))
        same = not np.isnan(f["aic_diff"])

        def row(label, a, b, diff=True, p=NAN):
            return [label, _num(a, 5), _num(b, 5), _signed(_sub(a, b), 5) if diff and not np.isnan([a, b]).any() else "", _num(p, 2)]
        rows = [row("Events", f["nobs_base"], f["nobs_new"]), row("Parameters", f["npar_base"], f["npar_new"]), row("Coefficients", c["ncoef_base"], c["ncoef_new"]),
                row("Log-likelihood", f["loglik_base"], f["loglik_new"], same, f["p"]), row("AIC", f["aic_base"], f["aic_new"], same), row("BIC", f["bic_base"], f["bic_new"], same),
                ["Converged", "", "" if f["converged"] is None else "yes" if f["converged"] else "no", "", ""]]
        out = ["", "Table 1. General measures. base = the model as fitted, new = the model with the change", *_left(["measure", "base", "new", "base - new", "p"], rows)]
        if not np.isnan(f["chisq"]):
            how = "" if f["test"] == "likelihood ratio" else "; " + f["test"].removeprefix("likelihood ratio, ")
            out.append(f"Likelihood-ratio test: chi-square {_num(f['chisq'])} on {_num(f['df'], 2)} df{how}.")
        elif f["test"].startswith("none"):
            out.append(f"No test: {f['test'].removeprefix('none: ')}.")
        return out

    def _measures(self, base, change, group):
        cmp, rows = (self.comparison or {}).get(base), []
        if self.prediction_done and cmp is not None and {"as fitted", change} <= set(cmp.table["model"]):
            end, tb = ("_cv" if self.folds >= 2 else ""), cmp.table
            pr = self.prediction
            pr = None if pr is None else _some(pr, (pr["base"] == base) & (pr["change"] == change) & (pr["data"] == ("cv" if end else "apparent")))

            def add(label, a, b, measure, time):
                p = np.empty(0) if pr is None else pr["p_holm"][(pr["measure"] == measure) & (np.isnan(pr["time"]) if time is None else pr["time"] == time)]
                rows.append([label, _num(a, 5), _num(b, 5), "" if np.isnan([a, b]).any() else _signed(_sub(a, b), 5), _num(p[0], 2) if len(p) else ""])
            for m, label in (("brier", "Brier score"), ("auc", "AUC"), ("calib_error", "Calibration error"), ("ici", "ICI"), ("oe", "Observed/expected"), ("d", "D (Royston-Sauerbrei)"),
                             ("r2_d", "R2_D")):
                for t in sorted(set(tb["time"].tolist())) if m + end in tb else ():
                    a, b = (tb[m + end][(tb["model"] == k) & (tb["time"] == t)][0] for k in ("as fitted", change))
                    if not np.isnan([a, b]).all():
                        add(f"{label}, t = {fmt.format_real([t], 3)[0]}", a, b, m, t)
            if cmp.integrated is not None:
                a, b = (cmp.integrated["ibs" + end][cmp.integrated["model"] == k][0] for k in ("as fitted", change))
                add("Integrated Brier score", a, b, "ibs", None)
        if rows:
            how = f"{self.folds}-fold cross-validated" if self.folds >= 2 else "apparent, on the fitted data"
            return ["", f"Table 2. Measures of prediction ({how}), p-value of the paired difference", *_left(["measure", "base", "new", "base - new", "p (Holm)"], rows)]
        return ["", "Table 2. Measures of prediction", "Not computed: prediction = FALSE." if not self.prediction_done else
                "Not computed: a feature of the data design is not judged by prediction." if group == "design" else "Not computed (see the notes below)."]

    def _coefficients(self, base, change):
        i, rows = self.inference, []
        names = ["coefficient", "base est", "base SE", "base p", "new est", "new SE", "new p", "base - new", "diff / SE(base)"]
        if self.B:
            names += [f"bootstrap {fmt.format_real([100 * self.level])[0]}% interval", "bootstrap p"]
        for k in np.flatnonzero((i["base"] == base) & (i["change"] == change)) if i is not None else ():
            v = lambda c: i[c][k]
            r = [v("coefficient"), _num(v("estimate_base")), _num(v("se_base")), _num(v("p_base"), 2), _num(v("estimate_new")), _num(v("se_new")), _num(v("p_new"), 2),
                 _signed(v("estimate_diff")), _signed(v("diff_over_se"), 2)]
            if self.B:
                r += ["" if np.isnan(v("boot_lower")) else f"[{_num(v('boot_lower'))}, {_num(v('boot_upper'))}]", _num(v("boot_p"), 2)]
            rows.append(r)
        return ["", "Table 3. Coefficients: standard error, Wald p-value, and the difference between the two models", *(_left(names, rows) if rows else ["The models have no coefficient."])]

    def _lines(self, change=None):
        keys = list(zip(self.changes["base"], self.changes["change"], self.changes["group"]))
        chosen = keys if len(keys) == len(self.bases) else None                      # one change for each model: the three tables at once
        if change is not None:
            given = [change] if isinstance(change, str) or np.ndim(change) == 0 else list(change)
            names, chosen = [k[1] for k in keys], []
            for c in given:
                own = [k for k in keys if k[1] == c] if isinstance(c, str) else \
                    [keys[c]] if isinstance(c, (int, np.integer)) and not isinstance(c, (bool, np.bool_)) and 0 <= c < len(keys) else []
                if not own:
                    raise InvalidInputError("change: one of " + ", ".join(f'"{v}"' for v in dict.fromkeys(names)) + f" (or its position, 0 to {len(keys) - 1})")
                chosen += own
            chosen = [k for k in keys if k in chosen] if all(isinstance(c, str) for c in given) else chosen
            if not chosen:
                raise InvalidInputError("change: give the name of a change, or its position")
        out = [f"Value of the terms of a model ({self.n} subjects). Each row is ONE change (a term removed or added) compared with the model as fitted; the changes are not added up.",
               "Every difference is  base - new  =  (model as fitted) - (model with the change). Reading of the signs: help(survx.term_value)"]
        if chosen is None:
            s = self.summary()
            named = {"change": lambda v: v, "group": lambda v: v, "npar": _num, "aic_diff": _signed, "bic_diff": _signed, "chisq": _num, "df": lambda v: _num(v, 2), "p": lambda v: _num(v, 2)}
            cols = [([] if len(self.bases) < 2 else ["base"])] and [*(["base"] if len(self.bases) > 1 else []), *named, *(k for k in s.names if k not in named and k != "base")]
            show = lambda k: named.get(k, str if k == "base" else (lambda v: _num(v, 2)) if k.startswith("p_holm") else _signed)
            cells = [[show(k)(v) for v in s[k]] for k in cols]
            out += ["", *_left([{"aic_diff": "dAIC", "bic_diff": "dBIC"}.get(k, k) for k in cols], [list(r) for r in zip(*cells)]), "",
                    f'The three tables of one change (both models, their measures, all coefficients): x.print(change="{keys[0][1]}")']
        for base, name, group in chosen or ():
            out += ["", f"=== {f'[{base}] ' if len(self.bases) > 1 else ''}{name} ({group})", *self._general(base, name), *self._measures(base, name, group), *self._coefficients(base, name)]
        if not self.prediction_done:
            out.append("Prediction columns are absent: prediction = FALSE.")
        if any(k[2] == "design" for k in keys):
            out.append("Rows of group 'design' (delayed entry, cluster(), weights) only describe how the estimates move; they are no criterion for keeping the feature.")
        if chosen is None:
            f = self.fit
            out += [f"No test or AIC for '{c}': {t.removeprefix('none: ')}" for c, t, g in zip(f["change"], f["test"], f["group"]) if t.startswith("none") and g != "design"]
        return [*out, *(f"Note: {n}" for n in self.notes), 'Tables: x.to_frame("fit"), "prediction", "inference", "complexity"; figure: x.plot().']

    def __repr__(self):
        return "\n".join(self._lines())

    def print(self, change=None):
        """Prints one row for each change, or the three tables of one change (its name, or its position from 0), and returns the object."""
        print("\n".join(self._lines(change)))
        return self

    @figure(omit=("shade", "legend", "alpha"))
    def plot(self, d, measure="brier", time=None):
        """The difference (model as fitted minus model with the change) of one measure for every change of a model term.

        Parameters
        ----------
        measure : {"brier", "auc", "ibs", "aic", "bic"}
            The measure.
        time : float, optional
            For the Brier score and the AUC one of the times of the result; None: the first.
        interval : bool
            The intervals: Wald intervals of the paired difference, for "aic" the bootstrap interval (``B`` > 0).
        reference : bool
            The line at 0, no difference.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            ``plot_data()`` has the numbers drawn.
        """
        if not isinstance(measure, str) or measure not in ("brier", "auc", "ibs", "aic", "bic"):
            raise (InvalidInputError if isinstance(measure, str) else InvalidTypeError)('measure must be one of "brier", "auc", "ibs", "aic", "bic"')
        percent = f"{fmt.format_real([100 * self.level])[0]}%"
        if measure in ("aic", "bic"):
            t, big = _some(self.fit, self.fit["group"] == "model"), measure.upper()
            est, lower, upper = t[measure + "_diff"], *(np.full(len(t), NAN) for _ in range(2))
            boot = self.bootstrap if measure == "aic" else None
            if boot is not None:
                at = {k: i for i, k in enumerate(zip(boot["base"], boot["change"]))}
                for i, k in enumerate(zip(t["base"], t["change"])):
                    if k in at:
                        lower[i], upper[i] = boot["aic_diff_lower"][at[k]], boot["aic_diff_upper"][at[k]]
            d.texts(title=f"Difference of the {big} when a term is changed", xlab=f"{big} of the model as fitted minus the model with the change",
                    subtitle=f"base - new: positive means the model with the change has the lower {big} (better); model terms only",
                    caption=f"Each point is one change against the model as fitted; n = {self.n}" + (f"; bars: {percent} bootstrap interval, B = {self.B}" if boot is not None else ""))
        else:
            t = self.prediction
            if t is None:
                raise InvalidInputError('plot: the prediction block was not computed (see x.notes); use measure = "aic" or "bic"')
            which = "cv" if self.folds >= 2 else "apparent"
            t = _some(t, (t["data"] == which) & (t["measure"] == measure))
            if not len(t):
                raise InvalidInputError(f'plot: measure = "{measure}" was not computed; give it in measures =')
            when = None if measure == "ibs" else float(t["time"][0]) if time is None else time
            if when is not None:
                # a time given as the result of an operation is the time of the table up to rounding
                own = np.array([isinstance(when, (int, float, np.number)) and not isinstance(when, bool) and abs(v - when) <= 1.5e-8 * abs(v) for v in t["time"]])
                if not own.any():
                    raise InvalidInputError(f"plot: time = {when} is not one of the times: {', '.join(fmt.format_real(self.times))}")
                t = _some(t, own)
                when = float(t["time"][0])
            z = _ew.ew(_ew.MUL, t["se"], float(_ew.ew(_ew.QNORM_COMP, _ew.ew(_ew.DIV, _ew.ew(_ew.SUB, 1, self.level), 2))))
            est, lower, upper = t["difference"], _ew.ew(_ew.SUB, t["difference"], z), _ew.ew(_ew.ADD, t["difference"], z)
            name = SCORES[measure]
            d.texts(title=f"Difference of the {name} when a term is changed", xlab=f"{name[:1].upper()}{name[1:]} of the model as fitted minus the model with the change",
                    subtitle=(f"{self.folds}-fold cross-validated" if self.folds >= 2 else "apparent") + f", paired difference with {percent} interval"
                    + ("" if when is None else f", time {fmt.format_real([when], 3)[0]}"),
                    caption="base - new. " + ("Positive: the model with the change has the lower AUC (worse). " if measure == "auc" else
                                              "Positive: the model with the change has the lower score (better). ") + f"n = {self.n}.")
        if not len(t):
            raise InvalidInputError("plot: there is no change of a model term to draw (design features are not ranked)")
        if d.o["yscale"] is not None:
            raise InvalidInputError("yscale: the vertical axis holds the names of the changes")
        labels = [f"[{b}] {c}" if len(self.bases) > 1 else c for b, c in zip(t["base"], t["change"])]
        draw_rows(d, labels, [(None, est, np.asarray(lower), np.asarray(upper))], 0.0)
        return Table({"base": t["base"], "change": t["change"], "difference": est, "lower": lower, "upper": upper})


# ---------------------------------------------------------------------------------------------- term_value()
def _additions(add):
    """(None, "entry" or "weights"; text) for every element of add."""
    if add is None:
        return None
    out = []
    for v in [add] if isinstance(add, (str, dict)) else list(add) if isinstance(add, (list, tuple, np.ndarray)) else [None]:
        if isinstance(v, dict):
            for k, x in v.items():
                if k not in ("entry", "weights"):
                    raise InvalidInputError('add: a dict has only the names "entry" and "weights", with the name of a column')
                out.append((k, x))
        else:
            out.append((None, v))
    if not all(isinstance(x, str) and x for _, x in out):
        raise InvalidTypeError('add: every element is one term as text, such as "z" or "strata(g)"')
    return out


@public()
def term_value(fit, drop=None, add=None, measures="auto", times=None, folds=5, B=0, by=None, rng=None, level=0.95, prediction=True):
    """Value of the terms of a model.

    For each term of a fitted model the model is fitted again with the term removed (or with a term added), and four things are reported: what the change does to
    the likelihood (likelihood-ratio test, AIC, BIC), to the prediction of new subjects (cross-validated, paired differences of the measures of
    :func:`compare_models`), to the other coefficients and their standard errors, and to the number of parameters. Each row compares one change with the model as
    fitted, never a cumulative path.

    Use it when the question is whether a term earns its place: a covariate, an interaction, a non-linear form such as ``ns(x, 3)``, ``strata(g)``, ``tt(x)``, an
    ``offset()`` or a ``frailty()`` term. It also shows how the estimates move when delayed entry, ``cluster()`` or case weights are dropped or added. For a
    search among many models use :func:`model_scan`, for models that are not variants of one formula :func:`compare_models`, to validate one model :func:`assess`.

    Parameters
    ----------
    fit : fitted model or dict
        A model of :func:`cox`, :func:`fg`, :func:`csc`, :func:`parsurv` or :func:`directcif`, also with ``frailty()``; or a dict of such models by name, which
        gives one block of rows for each. Penalised, cure and landmark models and results that are not models are refused with the reason.
    drop : str, list of str or None
        The terms to remove, as written in the formula, and ``"weights"`` and ``"entry"`` for the data design. None: every removable term in turn. A term that is
        part of an interaction cannot be removed alone; ``"x*"`` removes ``x`` with every term that contains it (the default for such a term).
    add : str, list, dict or None
        The terms to try: ``"z"``, ``"x:z"``, ``"strata(g)"``, ``"ns(x, 3)"``. Delayed entry and case weights are given by the name of a column in a dict:
        ``["z", {"entry": "t0", "weights": "w"}]``. With `drop` None and `add` given only the additions are tried.
    measures : str or list of str
        "auto" (Brier score, integrated Brier score with two or more times, AUC, calibration) or any of "brier", "ibs", "auc", "calibration" and "d".
    times : float, array-like or None
        The horizons of the prediction measures, positive. None: the quartiles of the event times of the (first) model.
    folds : int
        Folds of the cross-validation; whole clusters are kept together. 0: the measures on the data of the fit, which favour the larger model.
    B : int
        Bootstrap samples (subjects, or whole clusters), 0 or at least 20, for an interval of the difference of the AIC and of every coefficient. Every sample fits
        the model and every change again.
    by : {"brier", "auc", "ibs"} or None
        The measure that names the reference of the paired differences; None: the first that is computed.
    rng : int or numpy.random.Generator
        Required for folds (with `prediction`) and for `B`. A whole number gives the numbers of R with ``rng = "core"`` and that seed.
    level : float
        Level of the bootstrap intervals and of the intervals of the figure.
    prediction : bool
        False leaves the prediction measures out: only the fits, tests and changes of the estimates (much faster for large data).

    Returns
    -------
    SurvXTermValue
        Printed as one row for each change, or as three tables when there is one change; ``print(change="drop x")`` gives the three tables of one change.
        ``to_frame(what)`` gives "summary", "fit", "prediction", "inference", "complexity", "bootstrap" and "changes", ``plot(measure)`` draws the differences.

    Notes
    -----
    Every difference is *base - new*: the model as fitted minus the model with the change. For AIC, BIC and the Brier scores a positive difference means that the
    model with the change is better, for the AUC that it is worse. The likelihood-ratio p-value says whether a term improves the description of this sample, the
    cross-validated difference whether it improves the prediction of new subjects; differences of the AIC below about 2 are usually not worth a decision.

    All models have the same subjects: the complete cases of every variable that any change uses. The BIC counts events (Volinsky and Raftery 2000). There is no
    test, with the reason printed, for ``strata()`` (the partial likelihoods differ), Fine-Gray models (a pseudo-likelihood), a robust variance and ``offset()``.
    The test of ``frailty()`` is the half chi-square test (Self and Liang 1987). A Cox or Fine-Gray model without its last covariate has the likelihood at beta = 0
    and predicts the Kaplan-Meier or Aalen-Johansen estimate. The p-values of the prediction measures are adjusted by the method of Holm over the changes.

    Delayed entry, ``cluster()`` and case weights (group "design") are never ranked: only the change of the estimates is shown. The measures of prediction are
    computed without the case weights. No analytic test of the difference of a coefficient between two models of the same data is offered; the bootstrap is.

    The coefficients of a Cox model change when a covariate is added or removed even if it is uncorrelated with the others (the hazard ratio is not collapsible).
    The p-values are not adjusted for terms that were chosen by looking at the same data.

    References
    ----------
    Self SG, Liang KY (1987) Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard conditions. Journal of the American
    Statistical Association 82:605-610.

    Volinsky CT, Raftery AE (2000) Bayesian information criterion for censored survival models. Biometrics 56:256-262.

    Hastie T, Tibshirani R, Friedman J (2009) The Elements of Statistical Learning, 2nd ed. Springer, Section 7.10.

    All references: ``sx_references("term_value")``.

    See Also
    --------
    compare_models, model_scan, assess, cox, fg, csc

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(1)
    >>> x, z, u = g.normal(size=(3, 200))
    >>> t, c = g.exponential(1 / (0.3 * np.exp(0.6 * x + 0.3 * z))), g.exponential(10, 200)
    >>> data = {"time": np.minimum(t, c), "status": (t <= c).astype(int), "x": x, "z": z, "u": u}
    >>> fit = survx.cox("Event(time, status) ~ x + z + u", data)
    >>> tv = survx.term_value(fit, folds=3, rng=1)
    >>> tv.to_frame("fit")["change"].tolist()
    ['drop x', 'drop z', 'drop u']
    >>> survx.term_value(fit, add="x:z", prediction=False).to_frame("fit")["df"].tolist()
    [1.0]
    """
    models = fit if isinstance(fit, dict) else {"model": fit}
    if not models or not all(isinstance(k, str) and k for k in models):
        raise InvalidInputError("term_value(): a list of models needs a name for every model: a dict by name")
    if isinstance(fit, (list, tuple)):
        raise InvalidTypeError("term_value(): several models are given as a dict by name")
    if by is not None and not (isinstance(by, str) and by in ("brier", "auc", "ibs")):
        raise InvalidInputError('by must be "brier", "auc" or "ibs" (the measure that names the reference of the paired differences), or None')
    if folds == 1:
        raise InvalidInputError("folds must be 0 (apparent values only) or a whole number of at least 2")
    if 0 < B < 20:
        raise InvalidInputError("B must be 0 (no bootstrap) or a whole number of at least 20")
    if not 0 < level < 1:
        raise InvalidInputError("level must be a number between 0 and 1")
    if drop is not None:
        drop = [drop] if isinstance(drop, str) else list(drop) if isinstance(drop, (list, tuple, np.ndarray)) else [None]
        if not all(isinstance(v, str) for v in drop):
            raise InvalidTypeError("drop: the terms to remove, as text")
    extra = _additions(add)
    asked = check_measures(measures, "term_value()")
    if asked is not None and "threshold" in asked:
        raise InvalidInputError('term_value(): measures = "threshold" needs cutoffs, which are not given here; use compare_models() for it')
    at = None if times is None else check_times(times, "times: give the time horizons as positive numbers")
    seed = resolve_seed(rng) if prediction and folds >= 2 or B else None
    several = len(models) > 1
    for k, f in models.items():
        _check_fit(f, k if several else None)
    names = ("changes", "fit", "prediction", "inference", "complexity", "bootstrap")
    blocks, comparison, notes, first = {k: [] for k in names}, {}, [], None
    for name, f in models.items():
        one = _One(f, name, several, drop, extra, at)
        first = first or one
        at = one.times                                         # the horizons of the first model serve all, so that they can stand in one table
        table, comparison[name] = one.prediction(asked, folds, by, seed) if prediction else (None, None)
        limits, boot = one.bootstrap(B, seed, level) if B else ([], {})
        blocks["changes"] += [[name, s.change, s.kind, s.group, s.note] for s in one.specs[1:]]
        blocks["fit"] += one.fit_block()
        blocks["complexity"] += one.complexity()
        blocks["inference"] += one.inference(boot)
        blocks["bootstrap"] += limits
        blocks["prediction"] += [] if table is None else [table]
        notes += one.notes
    tables = {"changes": _frame(("base", "change", "kind", "group", "note"), blocks["changes"]), "fit": _frame(FIT, blocks["fit"]), "inference": _frame(INFERENCE, blocks["inference"]),
              "complexity": _frame(("base", "change", "npar_base", "npar_new", "npar_diff", "ncoef_base", "ncoef_new"), blocks["complexity"]),
              "bootstrap": _frame(("base", "change", "aic_diff_lower", "aic_diff_upper", "share_new_better", "samples", "B"), blocks["bootstrap"]),
              "prediction": Table({k: np.concatenate([t[k] for t in blocks["prediction"]]) for k in blocks["prediction"][0].names}) if blocks["prediction"] else None}
    shown = {"drop": drop, "add": add, "measures": measures, "times": None if times is None else at, "folds": folds, "B": B, "by": by}
    record = Record("term_value", {"fit": list(models), **shown, "rng": None, "level": level, "prediction": prediction}, seed=seed,
                    seed_from=None if seed is None else "generator" if isinstance(rng, np.random.Generator) else "user")
    call = [f"{k}={v!r}" for k, v in (("drop", drop), ("add", add), ("folds", folds), ("B", B), ("prediction", prediction)) if v is not None]
    return SurvXTermValue(settings=record, _record=record, model_call=f"term_value(fit, {', '.join(call)})", bases=list(models), comparison=comparison, level=level, folds=folds, B=B, times=first.times,
                          cause=first.cause, prediction_done=prediction, n=first.n, notes=notes, **tables)
