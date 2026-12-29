"""directcif(): direct parametric regression for cumulative incidence functions, a port of r/R/directcif.R with its report (.render_direct of
r/R/zz-output.R) and its curves (.curves_direct of r/R/cif.R)."""
import ctypes
from dataclasses import dataclass, field, replace
from types import SimpleNamespace

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import Unset, public
from ._errors import ConvergenceError, InvalidInputError, InvalidTypeError, SurvXError, check, warn
from ._formula import FormulaError, _one_sided, some_rows, sx_cause_offsets, sx_frame, terms_formula
from ._lib import lib
from ._marshal import FitInfo
from ._models import cif_reading_lines, codes_of, described_profile, effect_lines, own_cause, status_lines, time_columns
from ._plot._figure import figure
from ._rlang import Call, Num
from ._settings import Record
from ._sim_method import simulator
from .cox import _labels, light_frame
from .csc import CURVES, CauseRows, IncidenceFit
from .finegray import _censoring_groups, _model_covariates
from .methods import est_frame, estimates, upper_quantile
from .nonparametric import _call_text
from .parametric import case_weights, stratum_columns, stratum_names
from .results import NamedMatrix, NamedVector, RList, Table

BASES = {"gompertz": 0, "gompertz3": 1, "weibull": 2, "mix_weibull": 3, "mix_loglogistic": 4, "mix_lognormal": 5, "logistic3": 6, "spline": 7}
BASE_LABEL = {"gompertz": "Gompertz", "gompertz3": "three-parameter Gompertz", "weibull": "Weibull", "mix_weibull": "Weibull with plateau",
              "mix_loglogistic": "log-logistic with plateau", "mix_lognormal": "log-normal with plateau", "logistic3": "modified logistic",
              "spline": "restricted cubic spline"}
RISING = ("weibull", "spline")               # baselines whose incidence goes to 1
CONDS = {"logistic": 0, "weibull": 1, "loglogistic": 2, "lognormal": 3}
COND_LABEL = {"logistic": "modified logistic", "weibull": "Weibull", "loglogistic": "log-logistic", "lognormal": "log-normal"}
OF_OTHERS = ("conditional", "share", "share_beta", "timing", "shape")          # roles of the parameters of the competing causes (constrained)
ENTRY_WEIGHTS = Unset("zhang")
NAN = float("nan")


# ---------------------------------------------------------------------------------------------- names and arguments
def base_names(baseline, n_knots):
    if baseline == "spline":
        return [f"gamma{j}" for j in range(max(n_knots, 2))]
    return {"gompertz": ["rho", "log_tau"], "gompertz3": ["rho", "log_tau", "zeta"], "weibull": ["log_lambda", "log_kappa"],
            "mix_lognormal": ["logit_p", "mu", "log_sigma"], "logistic3": ["log_b", "c", "logit_p"]}.get(baseline, ["logit_p", "log_lambda", "log_kappa"])


def cond_names(cond):
    return {"logistic": ["log_b", "c"], "lognormal": ["mu", "log_sigma"]}.get(cond, ["log_lambda", "log_kappa"])


def parse_link(link):
    """The link of one cause: (alpha estimated, value of alpha or its start, name)."""
    if isinstance(link, (int, float, np.integer, np.floating)) and not isinstance(link, bool):
        if not np.isfinite(link) or link < 0:
            raise InvalidInputError("a numeric link is the fixed alpha of the generalized odds rate family (0 = PH, 1 = PO) and must be one finite number, 0 or larger")
        return 0, float(link), f"alpha={fmt.as_character_num(float(link))}"
    if isinstance(link, str) and link in ("PH", "PO", "GOR"):
        return {"PH": (0, 0.0, "PH"), "PO": (0, 1.0, "PO"), "GOR": (1, 0.5, "GOR")}[link]
    raise InvalidInputError('link must be "PH", "PO", "GOR" or a number')


def _links(link):
    number = lambda v: isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool)
    out = [link] if isinstance(link, str) or number(link) else list(link) if isinstance(link, (list, tuple, np.ndarray)) else None
    if out is None or not all(isinstance(v, str) or number(v) for v in out):
        raise InvalidTypeError('link must be "PH", "PO", "GOR" or a number, one value for all causes or one per cause')
    for v in out:                                              # every element, also that of a cause which is not modelled
        parse_link(v)
    return out


def _baselines(baseline):
    out = [baseline] if isinstance(baseline, str) else list(baseline) if isinstance(baseline, (list, tuple, np.ndarray)) else []
    if not out or not all(isinstance(b, str) for b in out):
        raise InvalidTypeError(f"baseline must be the name of a baseline ({', '.join(BASES)}), or one name per cause")
    return [str(b) for b in out]


def _conds(cond):
    """The time distributions of the competing causes; a name may be shortened, as in R."""
    text = "cond must be one of " + ", ".join(f'"{c}"' for c in CONDS) + ", one for all competing causes or one per competing cause"
    given = [cond] if isinstance(cond, str) else list(cond) if isinstance(cond, (list, tuple, np.ndarray)) else []
    if not given or not all(isinstance(c, str) for c in given):
        raise InvalidTypeError(text)
    out = []
    for c in given:
        begin = [c] if c in CONDS else [w for w in CONDS if c and w.startswith(c)]
        if len(begin) != 1:
            raise InvalidInputError(text)
        out.append(begin[0])
    return out


def _check_causes(status, w, K, cause):
    """The causes of the data 1, ..., K without a gap for the models of all causes (cause None), and events with a positive weight."""
    if K < 1:
        return
    want = range(1, K + 1) if cause is None else [cause]
    gone = [str(k) for k in want if not (status == k).any()]
    if gone:
        raise InvalidInputError(f"no events of cause {', '.join(gone)}" + ("; number the causes of the data 1, 2, ... without a gap" if cause is None else ""))
    gone = [] if w is None else [str(k) for k in want if not ((status == k) & (w > 0)).any()]
    if gone:
        raise InvalidInputError(f"weights: the events of cause {', '.join(gone)} have the weight 0")


def _knots_ok(z):
    try:
        z = np.asarray(z, dtype=np.float64)
    except (TypeError, ValueError):
        return False
    return z.ndim == 1 and len(z) >= 2 and bool(np.isfinite(z).all()) and bool((z[1:] > z[:-1]).all())


def _tell_origin(f, baselines):
    """A baseline given as an incidence (the mixtures, the modified logistic) describes subjects with all covariates 0: a covariate far from 0 makes it an
    extrapolation. The other baselines absorb the shift, and the core centres them."""
    own = [b for b in baselines if b not in ("gompertz", "gompertz3", *RISING)]
    if not own or not f.X.shape[1]:
        return
    far = np.zeros(f.X.shape[1], dtype=np.int32)
    check(lib.sc_far_columns(*f.X.shape, f.X, far), "origin of the covariates")
    if far.any():
        names = ", ".join(n for n, v in zip(f.colnames, far) if v)
        warn(f'baseline "{own[0]}" is the incidence of a subject with every covariate equal to 0, and {names} lies far from 0 in the data (mean above 16 standard '
             "deviations): the fit depends on this origin and can be poor; centre the covariate, for example I(year - 2000)")


def _columns_of(formula, f, what):
    """The columns of the design matrix that belong to the terms of a one-sided formula; every term must be one of the model formula."""
    try:
        node = _one_sided(formula, what)
        labels = terms_formula(Call("~", [node])).term_labels
    except FormulaError:
        raise FormulaError(f"{what} must be a one-sided formula such as ~ age (or a dict of them)") from None
    same = lambda s: ":".join(sorted(s.replace(" ", "").split(":")))
    own = [same(s) for s in f.terms.term_labels]
    lost = [s for s in labels if same(s) not in own]
    if lost:
        raise FormulaError(f"{what}: {', '.join(lost)} must also be a term of the model formula")
    return np.flatnonzero(np.isin(f.assign, [own.index(same(s)) for s in labels]))


def _by_cause(spec, what, example):
    """The dict of formulas of timing =, shape = or tvc = with whole numbers as keys."""
    if not isinstance(spec, dict) or not spec:
        raise FormulaError(f"{what} must be a one-sided formula such as {example[0]}, or a dict of them from the causes, such as {example[1]}")
    out = []
    for k, v in spec.items():
        whole = isinstance(k, (int, np.integer)) and not isinstance(k, bool) or isinstance(k, str) and k.isdecimal() and str(int(k)) == k
        out.append((int(k) if whole else k, v))
    names = [k for k, _ in out]
    if len(set(names)) < len(names):
        raise FormulaError(f"{what}: a cause is named twice")
    return out


def _of_others(spec, f, other, what):
    """The columns of the design matrix that act on the time distribution of every competing cause: flags, one row per cause."""
    p = f.X.shape[1]
    use = np.zeros((len(other), p), dtype=np.int32)
    if spec is None:
        return use
    if not p:
        raise InvalidInputError(f"{what} needs covariates in the model formula")
    if isinstance(spec, str):
        use[:, _columns_of(spec, f, what)] = 1
        return use
    spec = _by_cause(spec, what, ("~ age", '{2: "~ age", 3: "~ age + sex"}'))
    lost = [str(k) for k, _ in spec if k not in other]
    if lost:
        raise FormulaError(f"{what}: {', '.join(lost)} is not a competing cause (the competing causes are {', '.join(map(str, other))})")
    for k, v in spec:
        use[other.index(k), _columns_of(v, f, what)] = 1
    return use


def _varying(tvc, f, baselines, causes):
    """The columns of X with a time-varying effect, for every cause that is modelled; None without any."""
    if tvc is None:
        return None
    if not f.X.shape[1]:
        raise InvalidInputError("tvc needs covariates in the model formula")
    if isinstance(tvc, str):
        by = [_columns_of(tvc, f, "tvc") for _ in causes]
    else:
        spec, K = dict(_by_cause(tvc, "tvc", ("~ x", '{1: "~ x"}'))), int(f.status.max())
        if any(k not in range(1, K + 1) for k in spec):
            raise FormulaError(f"tvc: the names must be causes of the data (1, ..., {K})")
        by = [_columns_of(spec[k], f, "tvc") if k in spec else np.empty(0, dtype=np.int64) for k in causes]
    for k, b, cols in zip(causes, baselines, by):
        if len(cols) and b != "spline":
            raise InvalidInputError(f'tvc: time-varying effects need baseline = "spline" (cause {k} has baseline "{b}"); they are the interaction of a covariate with '
                                    "the spline of log time")
    return by if any(map(len, by)) else None


# ---------------------------------------------------------------------------------------------- the specification of a fit
@dataclass
class Spec:
    """The model that is asked for; the rows come as a model frame."""
    estimation: str
    cause: int
    baselines: list
    links: list
    conds: list = field(default_factory=lambda: ["weibull"])
    timing: object = None
    shape: object = None
    df: int = 3
    knots: object = None
    constraint: bool = False
    grid: int = 0
    variance: str = "ipcw"
    weights: object = None
    robust: bool = False
    offsets: tuple = (None, None)            # cause_offset: values and formulas, one per cause
    tvc: object = None
    weighting: object = None                 # of the weighted estimator: group, levels, text, cz, tz, entry_weights
    init: object = None
    max_iter: int = 500
    tol: float = 1e-10
    threads: int = 2


@dataclass
class Layout:
    """The columns V that act on the baseline parameters: covariates with a time-varying effect on gamma_1, gamma_2, ... of a spline (Mozumder, Rutherford
    and Lambert 2018, eq. 21), stratum indicators on every baseline parameter. use: one row per baseline parameter, cause by cause."""
    V: object = None
    use: object = None
    names: list = field(default_factory=list)
    roles: list = field(default_factory=list)
    tvc: object = None
    strata: bool = False


def _layout(f, spec, baselines, names, causes):
    S = stratum_columns(f.strata, f.strata_levels) if f.strata is not None and len(f.strata_levels) > 1 else None
    by = _varying(spec.tvc, f, baselines, causes)
    if S is None and by is None:
        return Layout()
    cols = np.empty(0, dtype=np.int64) if by is None else np.unique(np.concatenate(by))
    nS = 0 if S is None else S.shape[1]
    use, r = np.zeros((sum(map(len, names)), len(cols) + nS), dtype=np.int32), 0
    for k, own in enumerate(names):
        use[r:r + len(own), len(cols):] = 1
        if by is not None:
            use[r + 1:r + len(own), np.isin(cols, by[k]).nonzero()[0]] = 1
        r += len(own)
    V = np.ascontiguousarray(np.concatenate([f.X[:, cols], *([] if S is None else [S])], axis=1))
    return Layout(V, use, [f.colnames[j] for j in cols] + ([] if S is None else stratum_names(f.strata_levels, f.strata_vars)), ["tvc"] * len(cols) + ["strata"] * nS,
                  None if by is None else RList(spec=spec.tvc, cols=cols.tolist(), by_cause=[c.tolist() for c in by]), S is not None)


def _index(k, f, names, free, lay, first):
    """Cause, term and role of the parameters of one directly modelled cause; first: the row of its first baseline parameter in the layout."""
    shifts = [(f"{b}:{lay.names[j]}", lay.roles[j]) for i, b in enumerate(names) for j in range(len(lay.names)) if lay.use[first + i, j]]
    rows = [*((b, "baseline") for b in names), *([("alpha", "alpha")] if free else []), *((c, "beta") for c in f.colnames), *shifts]
    return [(k, term, role) for term, role in rows]


def _default_knots(f, time, k, df):
    out, n = np.empty(df + 1), np.zeros(1, dtype=np.int32)
    check(lib.sc_directcif_default_knots(len(time), time, f.status, k, df, out, n), "directcif (knots)")
    return out[: int(n[0])].copy()


def _clusters(f):
    return (None, 0) if f.cluster is None else codes_of(f.cluster)


def _start(init, P):
    if init is None:
        return None
    init = np.ascontiguousarray(np.atleast_1d(init), dtype=np.float64)
    if len(init) != P:
        raise InvalidInputError(f"init must have length {P}")
    return init


INTS = lambda v: np.array(v, dtype=np.int32)


class DirectCall:
    """One call of sc_directcif_fit2: the joint fit of K causes, or (weighting) the weighted fit of one."""

    def __init__(self, f, spec, K, time, time2, entry, offset, lay, free, alpha, code, knots, cluster, robust, init, P, what, interest=0):
        n, p = f.X.shape
        wt = spec.weighting if interest else None
        cz, tz = (None, None) if wt is None else (wt.cz and wt.cz[0], wt.tz and wt.tz[0])
        pc, pt = (0 if z is None else z.shape[1] for z in (cz, tz))
        nv = 0 if lay.V is None else lay.V.shape[1]
        info, square = FitInfo(), lambda on=True: np.empty(P * P) if on else None
        self.theta, model, rob, ipcw = np.empty(P), square(), square(robust), square(wt is not None)
        cb, cv, tb, tv = np.empty(max(pc, 1)), np.empty(max(pc * pc, 1)), np.empty(max(pt, 1)), np.empty(max(pt * pt, 1))
        self.diag = None if interest else np.empty(5)
        code_of, nc = cluster
        rc = lib.sc_directcif_fit2(
            n, p, K, int(bool(interest)), interest, entry, time, time2, f.status, f.X, spec.weights, offset, nv, lay.V, lay.use, INTS(free),
            np.array(alpha, dtype=np.float64), INTS(code), INTS([len(k) for k in knots]), np.concatenate([*knots, np.zeros(1)]), int(spec.constraint),
            None if wt is None else wt.group, int(pc > 0), pc, cz, pt, tz, int(wt is not None and wt.entry_weights == "geskus"), int(spec.grid) if wt else 0, code_of, nc,
            init, spec.max_iter, spec.tol, self.theta, model, rob, ipcw, None, cb, cv, tb, tv, ctypes.byref(info), self.diag, spec.threads)
        if wt is not None and rc == -4:
            raise ConvergenceError(f"{what}: the Cox model for the {'censoring or entry' if pt else 'censoring'} time did not converge")
        check(rc, what)
        self.info = info
        self.model, self.robust, self.ipcw = (None if v is None else v.reshape(P, P) for v in (model, rob, ipcw))
        part = lambda z, b, v: (None, None) if not z else (NamedVector(b, z[1]), NamedMatrix(v.reshape(len(b), -1), z[1]))
        self.cens, self.trunc = ((None, None), (None, None)) if wt is None else (part(wt.cz, cb, cv), part(wt.tz, tb, tv))


def _object(common, f, spec, theta, V, info, index, **own):
    names = [f"{k}:{term}" for k, term, _ in index]
    matrix = lambda M: None if M is None else NamedMatrix(M, names)
    cause, term, role = zip(*index)
    values = dict(common, K=int(f.status.max()), n=len(f.time), nevent=int(np.count_nonzero(f.status > 0)), time=f.time, status=f.status, X=f.X, entry=f.entry,
                  weights=spec.weights, cluster=f.cluster, coefficients=NamedVector(theta, names), vcov=matrix(V), loglik=info.loglik, iterations=info.iterations,
                  converged=bool(info.converged), flags=info.flags, estimation=spec.estimation, constraint=False, robust=False,
                  index=Table({"cause": np.array(cause, dtype=np.int64), "term": np.array(term, dtype=object), "role": np.array(role, dtype=object)}))
    values["vcov_model"] = matrix(own.pop("vcov_model"))
    return DirectCIFFit(**values | own)


def _design_parts(f, spec, lay):
    """What a joint or weighted fit keeps of its strata, offsets and time-varying effects."""
    S = lay.strata
    return dict(strata=f.strata if S else None, strata_levels=f.strata_levels if S else None, strata_vars=f.strata_vars if S else None, offset=f.offset,
                offset_terms=f.offset_terms, cause_offset=spec.offsets[0], cause_offset_formulas=spec.offsets[1], tvc=lay.tvc)


def _fit_joint(common, f, spec):
    """All causes by the full likelihood (Jeong and Fine 2006, 2007)."""
    K, ic = int(f.status.max()), f.time2 is not None
    baselines, links = (v * K if len(v) == 1 else v for v in (spec.baselines, [parse_link(v) for v in spec.links]))
    free, alpha, link_names = map(list, zip(*links))
    by = spec.knots if not isinstance(spec.knots, dict) else [spec.knots.get(k, spec.knots.get(str(k))) for k in range(1, K + 1)]
    if by is not None and "spline" in baselines:
        if not isinstance(by, (list, tuple)) or len(by) != K or isinstance(spec.knots, dict) and len(spec.knots) != K or not all(
                b != "spline" or _knots_ok(z) for b, z in zip(baselines, by)):
            raise InvalidInputError(f"knots must be a list with one vector of knots for each cause ({K} here): two or more log times in increasing order, the boundary "
                                    "knots first and last")
    at = np.ascontiguousarray(_ew.ew(_ew.IC_MID, f.time, f.time2)) if ic else f.time          # one time per subject, for the knots and the start
    knots = [np.empty(0) if b != "spline" else np.array(by[k - 1], dtype=np.float64) if by is not None else _default_knots(f, at, k, spec.df)
             for k, b in enumerate(baselines, 1)]
    names = [base_names(b, len(z)) for b, z in zip(baselines, knots)]
    lay, index, first = _layout(f, spec, baselines, names, list(range(1, K + 1))), [], 0
    for k in range(K):
        index += _index(k + 1, f, names[k], free[k], lay, first)
        first += len(names[k])
    P, init, code, cluster = len(index), _start(spec.init, len(index)), [BASES[b] for b in baselines], _clusters(f)
    offset = CauseRows(f.X, None, f.offset, spec.offsets[0]).columns(K)
    robust = spec.robust or f.cluster is not None
    run = lambda time, time2, entry, cl, rob, start, what: DirectCall(f, spec, K, time, time2, entry, offset, lay, free, alpha, code, knots, cl, rob, start, P, what)
    if ic:
        if init is None:                                     # the fit to the midpoints of the intervals starts that of the intervals
            try:
                r0 = run(at, None, None, (None, 0), False, None, "directcif (start of the interval-censored fit)")
                init = r0.theta if np.isfinite(r0.theta).all() and np.isfinite(r0.info.loglik) else None
            except SurvXError:
                pass
        r = run(f.time, f.time2, None, cluster, robust, init, "directcif (interval-censored)")
    else:
        r = run(f.time, None, f.entry, cluster, robust, init, "directcif")
    d = r.diag.tolist()
    interval, time = None, f.time
    if ic:
        L, R = f.time, f.time2
        interval = RList(left=L, right=R, type=np.where(~np.isfinite(R), 0, np.where(L == R, 1, np.where(L == 0, 3, 2))).astype(np.int32))
        time = np.where(np.isfinite(R), R, L)
    return _object(common, f, spec, r.theta, r.robust if robust else r.model, r.info, index, vcov_model=r.model if robust else None, time=time, interval=interval,
                   baseline=baselines, link=link_names, base_code=INTS(code), alpha_free=INTS(free), alpha_value=np.array(alpha), knots=knots,
                   n_knots=INTS([len(z) for z in knots]), constraint=spec.constraint, robust=robust, **_design_parts(f, spec, lay),
                   diagnostics=RList(n_exceed_range=int(d[0]), max_sum_range=d[1], n_exceed_inf=int(d[2]), max_sum_inf=d[3], first_crossing_time=d[4],
                                     grad_maxabs=r.info.grad_maxabs))


def _pick(v, cause):
    return v[cause - 1] if len(v) >= cause and len(v) > 1 else v[0]


def _of_interest(f, spec):
    """Baseline and link of the cause of interest."""
    if not (f.status == spec.cause).any():
        raise InvalidInputError(f"no events of cause {spec.cause}")
    return _pick(spec.baselines, spec.cause), parse_link(_pick(spec.links, spec.cause))


NO_SUMS = {"n_exceed_range": 0, "max_sum_range": NAN, "n_exceed_inf": 0, "max_sum_inf": NAN, "first_crossing_time": NAN}


def _fit_weighted(common, f, spec):
    """The cause of interest alone by the weighted likelihood of its subdistribution on weighted counting-process rows (Fine and Gray 1999, section 3)."""
    cause, wt = spec.cause, spec.weighting
    baseline, (free, alpha, link) = _of_interest(f, spec)
    knots = np.empty(0)
    if baseline == "spline":
        z = spec.knots
        if z is None:
            knots = _default_knots(f, f.time, cause, spec.df)
        else:
            if isinstance(z, dict):
                z = z.get(cause, z.get(str(cause)))
            elif isinstance(z, (list, tuple)) and len(z) and isinstance(z[0], (list, tuple, np.ndarray)):
                z = _pick(z, cause)
            if not _knots_ok(z):
                raise InvalidInputError("knots must be two or more log times in increasing order, the boundary knots first and last")
            knots = np.array(z, dtype=np.float64)
    names = base_names(baseline, len(knots))
    lay = _layout(f, spec, [baseline], [names], [cause])
    index = _index(cause, f, names, free, lay, 0)
    offset = CauseRows(f.X, None, f.offset, spec.offsets[0]).total(cause)
    r = DirectCall(f, spec, 1, f.time, None, f.entry, None if offset is None else np.ascontiguousarray(offset), lay, [free], [alpha], [BASES[baseline]], [knots],
                _clusters(f), True, _start(spec.init, len(index)), len(index), "directcif (weighted)", cause)
    variance = spec.variance
    if variance == "ipcw" and not np.isfinite(r.ipcw).all():
        warn("the variance with the censoring term could not be computed; the robust variance is used")
        variance = "robust"
    named = [f"{k}:{t}" for k, t, _ in index]
    return _object(common, f, spec, r.theta, {"ipcw": r.ipcw, "robust": r.robust, "model": r.model}[variance], r.info, index, vcov_model=r.model,
                   nevent=int(np.count_nonzero(f.status == cause)), baseline=[baseline], link=[link], base_code=INTS([BASES[baseline]]), alpha_free=INTS([free]),
                   alpha_value=np.array([alpha]), knots=[knots], n_knots=INTS([len(knots)]), interest=cause, **_design_parts(f, spec, lay),
                   cens_group=wt.group, cens_levels=None if wt.group is None else wt.levels, cens_text=wt.text, cens_z=wt.cz and wt.cz[0], cens_formula=wt.cz and wt.cz[2],
                   trunc_z=wt.tz and wt.tz[0], trunc_formula=wt.tz and wt.tz[2], entry_weights=wt.entry_weights, cens_coefficients=r.cens[0], cens_vcov=r.cens[1],
                   trunc_coefficients=r.trunc[0], trunc_vcov=r.trunc[1],
                   diagnostics=RList(**NO_SUMS, grad_maxabs=r.info.grad_maxabs, variance=variance, vcov_robust=NamedMatrix(r.robust, named),
                                     vcov_ipcw=NamedMatrix(r.ipcw, named)))


def _fit_constrained(common, f, spec):
    """One directly modelled cause and the time distributions of the others, with long-run risks that add up to one (Shi, Cheng and Jeong 2013)."""
    cause, K, (n, p) = spec.cause, int(f.status.max()), f.X.shape
    baseline, (free, alpha, link) = _of_interest(f, spec)
    if K < 2:
        raise InvalidInputError('estimation = "constrained" needs at least two causes')
    lost = [str(k) for k in range(1, K + 1) if not (f.status == k).any()]
    if lost:
        raise InvalidInputError(f'estimation = "constrained": no events of cause {", ".join(lost)}')
    if len(spec.conds) not in (1, K - 1):
        raise InvalidInputError(f"cond must be one name for all competing causes or one per competing cause ({K - 1} here), not {len(spec.conds)} names")
    conds = spec.conds * (K - 1) if len(spec.conds) == 1 else spec.conds
    if baseline in RISING:
        raise InvalidInputError('estimation = "constrained" needs a baseline with a plateau (not weibull or spline)')
    other = [k for k in range(1, K + 1) if k != cause]                            # the first is the reference of the shares
    index = _index(cause, f, base_names(baseline, 0), free, Layout(), 0)
    index += [(k, term, "conditional") for k, c in zip(other, conds) for term in cond_names(c)]
    for k in other[1:]:
        index += [(k, "share_(Intercept)", "share"), *((k, f"share_{c}", "share_beta") for c in f.colnames)]
    w_use, v_use = (_of_others(s, f, other, what) for s, what in ((spec.timing, "timing"), (spec.shape, "shape")))
    for use, role, start in ((w_use, "timing", "time_"), (v_use, "shape", "shape_")):
        index += [(k, start + f.colnames[j], role) for k, row in zip(other, use) for j in np.flatnonzero(row)]
    covariates = bool(w_use.any() or v_use.any())
    if covariates:
        for k, a, b in zip(other, w_use, v_use):
            size, events = 2 + np.count_nonzero(a) + np.count_nonzero(b), int(np.count_nonzero(f.status == k))
            if size > 2 and events < 10 * size:
                warn(f"cause {k}: {events} events for the {size} parameters of its time distribution; the time ratios and shape effects may be poorly estimated")
    P, info = len(index), FitInfo()
    init, robust = _start(spec.init, P), spec.robust or f.cluster is not None
    theta, model, rob = np.empty(P), np.empty(P * P), np.empty(P * P) if robust else None
    status = np.zeros(n, dtype=np.int32)                                          # 1 the cause of interest, 2, ..., K the others in their order
    for j, k in enumerate([cause, *other], 1):
        status[f.status == k] = j
    family, end = INTS([CONDS[c] for c in conds]), (init, spec.max_iter, spec.tol, theta, model)
    link_of, what = (free, alpha, BASES[baseline]), "directcif (constrained, covariates of G)" if covariates else "directcif (constrained)"
    rc = lib.sc_constrainedK_fit2(n, p, f.entry, f.time, status, f.X, K, spec.weights, *link_of, family, p, f.X, w_use, p, f.X, v_use, *_clusters(f), *end, rob,
                                  ctypes.byref(info), spec.threads)
    far = [c for c in conds if c != "logistic"]
    if rc == -2 and far and (f.time == 0).any():
        raise InvalidInputError(f'estimation = "constrained": a time of 0 is not possible with cond = "{far[0]}", a distribution on the log time scale; use '
                                'cond = "logistic" (with baseline "gompertz", "gompertz3" or "logistic3") or correct the times')
    check(rc, what)
    model = model.reshape(P, P)
    return _object(common, f, spec, theta, rob.reshape(P, P) if robust else model, info, index, vcov_model=model if robust else None, baseline=[baseline], link=[link],
                   base_code=INTS([BASES[baseline]]), alpha_free=INTS([free]), alpha_value=np.array([alpha]), knots=[np.empty(0)], n_knots=INTS([0]), interest=cause,
                   cond=conds, cond_cov=RList(wuse=w_use, vuse=v_use) if covariates else None, robust=robust,
                   diagnostics=RList(**NO_SUMS, grad_maxabs=info.grad_maxabs))


def _fit(common, f, spec):
    """The fit from a model frame, also of a model fitted again without covariates or for another cause."""
    K = int(f.status.max(initial=0))
    if K < 1:
        raise InvalidInputError("no events")
    for name, v, word in (("link", spec.links, "value"), ("baseline", spec.baselines, "name")):
        if len(v) not in (1, K):
            raise InvalidInputError(f"{name} must be one {word} for all causes or one per cause ({K} causes here), not {len(v)} {word}s")
    constrained = spec.estimation == "constrained"
    if constrained:                                          # ADR-026, ADR-029
        if f.offset is not None or spec.offsets[0] is not None:
            raise InvalidInputError('offset() and cause_offset are not available with estimation = "constrained"; use estimation = "joint"')
        have = [name for name, v in (("strata()", f.strata), ("tvc", spec.tvc)) if v is not None]
        if have:
            raise InvalidInputError(f'{", ".join(have)} {"are" if len(have) > 1 else "is"} available with estimation = "joint" or "weighted" only; the constrained model has '
                                    "no stratified baseline or time-varying effects (its time distributions G_k take covariates through timing and shape)")
    bad = [b for b in dict.fromkeys(spec.baselines) if b not in BASES]
    if bad:
        raise InvalidInputError(f"unknown baseline: {', '.join(bad)}; choose from {', '.join(BASES)}")
    if f.time2 is not None and spec.estimation != "joint":
        raise InvalidInputError('interval-censored data (Interval()) are fitted with estimation = "joint" (the full likelihood); the weighted and constrained estimators '
                                "need exact event times")
    if (spec.timing is not None or spec.shape is not None) and not constrained:
        raise InvalidInputError('timing and shape (covariates of the time distributions G_k) are for estimation = "constrained"')
    _tell_origin(f, spec.baselines if spec.estimation == "joint" else [_pick(spec.baselines, spec.cause)])
    return {"joint": _fit_joint, "weighted": _fit_weighted, "constrained": _fit_constrained}[spec.estimation](common, f, spec)


# ---------------------------------------------------------------------------------------------- the class
def _link_text(link):
    return {"PH": "proportional subdistribution hazards (PH)", "PO": "proportional odds (PO)", "GOR": "generalized odds rate, alpha estimated (GOR)"}.get(
        link, f"generalized odds rate, {link}")


def _effect_name(link):
    return {"PH": ("sHR", "subdistribution hazard ratio (sHR)"), "PO": ("OR", "odds ratio of the cumulative incidence (OR)")}.get(
        link, ("exp(b)", "exp(coefficient) on the generalized odds rate scale"))


class DirectCIFFit(IncidenceFit):
    """The result of :func:`directcif`. Attributes: ``coefficients``, ``vcov_matrix`` (also ``vcov()``), ``vcov_model``, ``index`` (cause, term and role of every
    parameter), ``loglik``, ``n``, ``nevent``, ``K``, ``baseline``, ``link``, ``knots``, ``estimation``, ``interest`` (the cause of a weighted or constrained fit),
    ``cond`` and ``cond_cov`` (time distributions of the competing causes), ``diagnostics`` (sums of the fitted incidences above 1; the variances of a weighted
    fit), ``converged``, ``interval``, ``cens_coefficients`` and ``trunc_coefficients`` (models of censoring and entry), and the data."""
    _r_class, _steps = "DirectCIFFit", False
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "coefficients", "vcov", "loglik", "n", "nevent", "iterations", "converged", "flags", "time",
              "status", "X", "K", "baseline", "link", "base_code", "alpha_free", "alpha_value", "n_knots", "knots", "constraint", "diagnostics", "index", "estimation",
              "interest", "cond", "vcov_model", "interval", "cond_cov", "entry", "weights", "offset", "offset_terms", "cause_offset", "cause_offset_formulas", "cluster",
              "robust", "strata", "strata_levels", "strata_vars", "tvc", "cens_group", "cens_levels", "cens_text", "cens_z", "cens_formula", "trunc_z", "trunc_formula",
              "entry_weights", "cens_coefficients", "cens_vcov", "trunc_coefficients", "trunc_vcov")
    simulate = simulator(step=False, competing=True)

    def _undefined_text(self, generic):
        if generic == "residuals":
            return "residuals() are not defined for directcif(); use predict() for the fitted cumulative incidence"
        return super()._undefined_text(generic)

    def _method_keys(self):
        given, weighted = lambda name: getattr(self, name) is not None, self.estimation == "weighted"
        keys = {"joint": ["jeong_fine2006", "jeong_fine2007"],
                "weighted": ["jeong_fine2007", "fine_gray1999", "geskus2011", "lambert2017", "white1982", *(["zhang2011"] if given("entry") and not given("cens_z") else []),
                             *(["scheike_zhang2011", "breslow1974"] if given("cens_z") else []), *(["vakulenko2022"] if given("trunc_z") else []),
                             *(["bellach2020"] if any(map(given, ("entry", "weights", "cens_group", "cens_z"))) else []),
                             *(["lin_wei1989", "therneau2000"] if given("cluster") else [])],
                "constrained": ["shi2013", "cheng2009", *(["larson1985"] if self.K > 2 else []), *(["kalbfleisch2002"] if given("cond_cov") else [])]}[self.estimation]
        of = lambda *names: any(b in names for b in self.baseline)
        return list(dict.fromkeys([
            *keys, *(["haile2016"] if of("gompertz3") else []), *(["cheng2009"] if of("logistic3") else []), *(["royston_parmar2002"] if of("spline") else []),
            *(["larson1985"] if of("mix_weibull", "mix_loglogistic", "mix_lognormal") else []), *(["dabrowska1988"] if any(v not in ("PH", "PO") for v in self.link) else []),
            *(["hudgens2001", "sun2006"] if given("interval") else []), *(["klein2003"] if given("entry") and not weighted else []),
            *(["lin_wei1989", "therneau2000"] if self.robust else []), *(["mozumder2018"] if given("tvc") else []), "casella2002"]))

    def _cause(self, cause):
        if self.estimation == "weighted":
            own_cause(self.interest, cause)
        elif cause is not None:
            raise InvalidInputError("this method gives every cause; take the cause from the result instead of cause =")

    def _anova_ok(self):
        if self.estimation == "weighted":
            raise InvalidInputError("anova: weighted direct models maximise a pseudo-likelihood; use the Wald tests of summary()")
        if self.robust:
            warn("anova: the likelihood-ratio test ignores the clustering of the robust variance")

    def _link_of(self, k):
        return self.link[k - 1] if self.estimation == "joint" else self.link[0]

    def _baseline_of(self, k):
        return self.baseline[k - 1] if self.estimation == "joint" else self.baseline[0]

    @property
    def _name(self):
        return (f"direct {self.baseline[0]} {self.link[0]}" + ("" if self.estimation == "joint" else f", {self.estimation}")
                + ("" if self.cond_cov is None else ", timing"))

    def _estimates(self, level):
        words = {"alpha": "alpha of the generalized odds rate link", "share_beta": "odds ratio of the share of this cause",
                 "timing": "log time ratio of the events of this cause", "shape": "log factor on the shape of the time distribution of this cause"}
        of_link = {"PH": "log subdistribution hazard ratio", "PO": "log odds ratio of the cumulative incidence"}
        cause, role = self.index["cause"], self.index["role"]
        scale = [of_link.get(self._link_of(k), "log effect on the generalized odds rate scale") if r == "beta" else words.get(r, "estimation scale")
                 for k, r in zip(cause, role)]
        return est_frame(cause, self.index["term"], role, scale, self.coefficients.values, _core.se_of(self.vcov_matrix.values), level,
                         [r in ("beta", "share_beta", "timing", "shape") for r in role])

    # ---- predictions
    def _rows_of(self, newdata=None):
        return super()._rows_of(some_rows(newdata))

    def _layout_of(self, rows):
        """The columns V of the rows and their flags, from the parameters of the fit."""
        S = None if self.strata is None else stratum_columns(rows.strata, self.strata_levels)
        cols = [] if self.tvc is None else self.tvc.cols
        if S is None and not cols:
            return 0, None, None
        names = [self._frame.colnames[j] for j in cols] + ([] if S is None else stratum_names(self.strata_levels, self.strata_vars))
        V = np.ascontiguousarray(np.concatenate([rows.X[:, cols], *([] if S is None else [S])], axis=1))
        have = set(zip(self.index["cause"].tolist(), self.index["term"]))
        use = [[(k, f"{b}:{v}") in have for v in names] for k, b, r in zip(self.index["cause"].tolist(), self.index["term"], self.index["role"]) if r == "baseline"]
        return len(names), V, INTS(use)

    def _modelled(self, cause):
        """The number of a cause within the fit: that of the data (joint), 1 (weighted), or 1 the cause of interest and 2, ..., K the others."""
        if self.estimation == "weighted":
            if cause != self.interest:
                raise InvalidInputError(f"this model was fitted for cause {self.interest} only")
            return 1
        if not 1 <= cause <= self.K:
            raise InvalidInputError(f"cause must be between 1 and {self.K}")
        if self.estimation == "joint":
            return cause
        return 1 if cause == self.interest else 2 + [k for k in range(1, self.K + 1) if k != self.interest].index(cause)

    def _values(self, rows, times, cause, se, average=False, rmtl=False):
        """The cumulative incidence, or (rmtl) its integral from 0, with standard errors by the delta method: one row per row, or their mean."""
        k, (n, p), nt, average = self._modelled(cause), rows.X.shape, len(times), int(average)
        m = 1 if average else n
        V = np.ascontiguousarray(self.vcov_matrix.values).reshape(-1) if se and np.isfinite(self.vcov_matrix.values).all() else None
        F, s = np.empty(m * nt), np.full(m * nt, np.nan)
        out, theta = (F, None if V is None else s), self.coefficients.values
        if self.estimation == "constrained":
            link, cc = (int(self.alpha_free[0]), float(self.alpha_value[0]), int(self.base_code[0])), self.cond_cov
            family = INTS([CONDS[c] for c in self.cond])
            if self.K > 2 or cc is not None:
                q, w_use, v_use, X = (0, None, None, None) if cc is None else (p, cc.wuse, cc.vuse, rows.X)
                fn = lib.sc_constrainedK_rmtl_cov if rmtl else lib.sc_constrainedK_predict_cov
                rc = fn(p, self.K, *link, family, q, w_use, q, v_use, theta, V, k, average, n, rows.X, X, X, nt, times, *out)
            elif rmtl:
                rc = lib.sc_constrained_rmtl(p, *link, int(family[0]), theta, V, k, average, n, rows.X, nt, times, *out)
            else:
                rc = (lib.sc_constrained_predict_mean if average else lib.sc_constrained_predict)(p, *link, int(family[0]), theta, V, k, n, rows.X, nt, times, *out)
        else:
            nv, own, use = self._layout_of(rows)
            K = self.K if self.estimation == "joint" else 1
            offset = rows.columns(self.K) if K > 1 or self.estimation == "joint" else rows.total(self.interest)
            fn = lib.sc_directcif_rmtl2 if rmtl else lib.sc_directcif_predict2
            rc = fn(p, K, self.alpha_free, self.alpha_value, self.base_code, self.n_knots, np.concatenate([*self.knots, np.zeros(1)]), nv, use, theta, V, k, n, rows.X,
                    None if offset is None else np.ascontiguousarray(offset), own, nt, times, average, *out)
        check(rc, "directcif restricted mean time lost" if rmtl else "directcif prediction")
        return F.reshape(m, nt), s.reshape(m, nt)

    @public(type=("cif", "rmtl"))
    def predict(self, newdata=None, times=None, cause=None, se=False, type="cif"):
        """The cumulative incidence of a cause, or its restricted mean time lost.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of strata(), offset() and cause_offset; None: the rows of the fit.
        times : array-like
            Times of the prediction, inf for the long-run risk; with type "rmtl" the horizons tau, which must be finite.
        cause : int or None
            One cause. None: cause 1 of a joint fit, the cause of interest of a weighted or constrained one.
        se : bool
            Also standard errors by the delta method.
        type : {"cif", "rmtl"}
            "rmtl": the mean time lost to the cause before the horizon, the integral of the fitted cumulative incidence from 0.

        Returns
        -------
        NamedMatrix, or with se a dict of cif (or rmtl) and se
            One row per row of newdata and one column per time. A missing covariate gives a missing value. The standard errors are missing where the
            covariance matrix of the fit is not finite.
        """
        if times is None:
            raise InvalidInputError('times (the horizons tau) must be given for type = "rmtl"' if type == "rmtl" else
                                    "predict(): times are needed: the cumulative incidence is predicted at given times")
        times, lost = np.ascontiguousarray(np.atleast_1d(times), dtype=np.float64), type == "rmtl"
        if lost and not np.isfinite(times).all():
            raise InvalidInputError('times (the horizons tau) must be finite and non-negative for type = "rmtl"')
        if cause is not None and np.size(cause) != 1:
            raise InvalidInputError("cause must be the number of one cause; call predict() once for each cause")
        cause = (1 if self.estimation == "joint" else self.interest) if cause is None else int(np.reshape(cause, -1)[0])
        F, s = self._values(self._rows_of(newdata), times, cause, se, rmtl=lost)
        columns = [f"tau={fmt.as_character_num(t)}" for t in times] if lost else time_columns(times)
        return RList({type: NamedMatrix(F, None, columns), "se": NamedMatrix(s, None, columns)}) if se else NamedMatrix(F, None, columns)

    # ---- the model fitted again, for the curves
    def _refit(self, alone=False, cause=None):
        """The same model fitted again; alone and cause as in _specified()."""
        return _fit(*self._specified(alone, cause))

    def _specified(self, alone=False, cause=None):
        """What a fit of the same model needs: the common values, the frame and the specification; the model without covariates, strata, offsets and time-varying effects (alone), or for another cause (weighted). Entry times, case weights and
        the weights of the censoring and entry distributions stay."""
        own = self._frame
        names = ("time", "status", "entry", "X", "offset", "offset_terms", "strata", "strata_levels", "strata_vars", "cluster")
        f = SimpleNamespace(**{k: getattr(self, k) for k in names}, time2=None, colnames=own.colnames, assign=own.assign, terms=own.terms)
        if self.interval is not None:
            f.time, f.time2 = self.interval.left, self.interval.right
        if alone:
            f.X, f.colnames, f.assign, f.terms = np.empty((self.n, 0)), [], np.empty(0, dtype=np.int64), terms_formula(Call("~", [Num(1.0)]))
            f.offset = f.offset_terms = f.strata = f.strata_levels = f.strata_vars = f.cluster = None
        k = self.interest if cause is None else cause
        keep = "spline" in self.baseline and (self.estimation == "joint" or k == self.interest)
        links = ["GOR" if a else {0.0: "PH", 1.0: "PO"}.get(float(v), float(v)) for a, v in zip(self.alpha_free, self.alpha_value)]
        spec = Spec(self.estimation, k, self.baseline, links, self.cond or ["logistic"], knots=(self.knots if self.estimation == "joint" else self.knots[0]) if keep else None,
                    constraint=self.constraint, variance=self.diagnostics.get("variance", "ipcw"), weights=self.weights, robust=self.robust and not alone)
        if not alone:
            spec = replace(spec, offsets=(self.cause_offset, self.cause_offset_formulas), tvc=None if self.tvc is None else self.tvc.spec)
        if self.estimation == "weighted":
            model = lambda z, b, text: None if z is None else (z, b.names, text)
            spec.weighting = SimpleNamespace(group=self.cens_group, levels=self.cens_levels, text=self.cens_text, entry_weights=self.entry_weights,
                                             cz=model(self.cens_z, self.cens_coefficients, self.cens_formula), tz=model(self.trunc_z, self.trunc_coefficients, self.trunc_formula))
            if isinstance(spec.tvc, dict) and str(k) not in map(str, spec.tvc):
                spec.tvc = None
        common = {v: getattr(self, v) for v in ("settings", "model_call", "xlevels", "contrasts")}
        return (dict(common, terms=f.terms, _frame=SimpleNamespace(colnames=f.colnames, strata=f.strata, offset_terms=f.offset_terms) if alone else own), f, spec)

    def _model_args(self, interval=False):
        """The data, the modifiers and the model in the order of the tests of the core (link_test(), cum_resid_test()), then the clusters."""
        joint = self.estimation == "joint"
        own = CauseRows(self.X, None, self.offset, self.cause_offset)
        offset = own.columns(self.K) if joint else own.total(self.interest)
        times = (self.time,) if not interval else (self.time, None) if self.interval is None else (self.interval.left, self.interval.right)
        model = (np.ascontiguousarray(self.X), self.weights, None if offset is None else np.ascontiguousarray(offset), *self._layout_of(self), self.alpha_free, self.alpha_value,
                 self.base_code, self.n_knots, np.concatenate([*self.knots, np.zeros(1)]))
        return (*self.X.shape, self.K if joint else 1), (self.entry, *times, self.status, *model), _clusters(self)

    def _curves_of(self, k, rows, labels, unadjusted, times, conf_int, level, B, seed, interval, name=None):
        """Curves of one cause with limits by the delta method. A weighted model of another cause than that of the fit is fitted for it."""
        fit, other = self, self.estimation == "weighted" and k != self.interest
        if other:
            try:
                fit = self._refit(unadjusted or not self.X.shape[1], k)
            except SurvXError:
                warn(f"{name or self._name}: the weighted model could not be fitted for cause {k}")
                return None
        elif unadjusted:
            fit = self._refit(True)
        average = rows is None and not unadjusted
        if unadjusted:
            rows = CauseRows(np.empty((1, 0)))
        elif rows is None:
            rows = self._rows_of()
        F, se = fit._values(rows, times, k, conf_int, average)
        lower, upper = (v.reshape(F.shape) for v in _core.cif_interval(F.reshape(-1), se.reshape(-1), upper_quantile(level)))
        return labels, F, se, lower, upper, "delta method"

    # ---- the report
    def _typical_risk(self, k, times, level):
        """The predicted incidence at typical covariate values with its limits, or None when it cannot be computed."""
        try:
            F, se = self._values(self._typical()[0].take([0]), np.asarray(times, dtype=np.float64), k, True)
        except SurvXError:
            return None
        lower, upper = _core.cif_interval(F[0], se[0], upper_quantile(level))
        return SimpleNamespace(risk=F[0], lower=lower, upper=upper)

    def _modifier_lines(self):
        """Delayed entry, weights, strata, offsets and clusters of the fit (ADR-027 to ADR-029)."""
        out, count = [], lambda v: len(set(v.tolist()))
        if self.estimation == "weighted":
            groups = "" if self.cens_group is None else f" within {count(self.cens_group)} groups ({self.cens_text or ', '.join(self.strata_vars or ['strata'])})"
            if self.entry is not None:
                out.append("  Delayed entry: " + (
                    "case weight 1 / H(entry | z) from " + ("the marginal entry distribution" if self.trunc_formula is None else f"a Cox model for the entry time (~ {self.trunc_formula})")
                    if self.cens_formula is not None else "weights G(t-) H(t) / {G(X-) H(X)} (Geskus 2011)" if self.entry_weights == "geskus" else
                    "weights b(t) S(X-) / {b(X) S(t-)} (Zhang, Zhang & Fine 2011)"))
            if self.cens_group is not None or self.cens_formula is not None:
                out.append(f"  Censoring distribution: {'Kaplan-Meier' if self.cens_formula is None else f'Cox model (~ {self.cens_formula})'}{groups}")
        elif self.entry is not None:
            out.append("  Delayed entry: each contribution is conditional on being event-free at the entry time")
        if self.weights is not None:
            out.append("  Case weights: given")
        if self.strata is not None:
            out.append(f"  Strata: {', '.join(self.strata_vars)} ({len(self.strata_levels)} levels); each stratum has its own baseline parameters, the effects and alpha are common")
        if self.offset is not None or self.cause_offset is not None:
            out.append(f"  Offset: {', '.join([*(self.offset_terms or []), *([] if self.cause_offset is None else ['cause_offset'])])}")
        if self.estimation == "weighted":
            if self.cluster is not None:
                out.append(f"  Clusters: {count(self.cluster)}; the sandwich variances are sums over the clusters")
        elif self.robust:
            out.append("  Standard errors: robust sandwich over " + ("subjects" if self.cluster is None else f"clusters ({count(self.cluster)})"))
        return out

    def _other_lines(self, k, e, level, detail):
        """The report of a competing cause of the constrained model."""
        other = [j for j in range(1, self.K + 1) if j != self.interest]
        cond = self.cond[other.index(k)]
        timing, shape, share = (_part(e, r, s) for r, s in (("timing", "time_"), ("shape", "shape_"), ("share_beta", "share_")))
        cov = "covariates on its time scale and shape below" if len(shape) else "covariates on its time scale (accelerated failure time) below" if len(timing) else "no covariates"
        out = ["", f"Cause {k}: cumulative incidence = (1 - long-run risk of cause {self.interest}) x {'share(z) x ' if self.K > 2 else ''}G(t)",
               f"  G: {COND_LABEL[cond]} distribution of the time to a cause {k} event; {cov}"]
        if self.K > 2:
            if k == other[0]:
                out.append("  Share: reference cause of the multinomial shares")
            elif len(share):
                out += [f"  Effect of covariates on the share (odds of cause {k} rather than cause {other[0]} among subjects who do not fail from cause {self.interest}): OR",
                        *effect_lines(share, "OR", level, self.xlevels)]
        if len(timing):
            out += [f"  Effect of covariates on the timing of cause {k} events: time ratio (TR > 1: later events)", *effect_lines(timing, "TR", level, self.xlevels)]
        if len(shape):
            what = {"lognormal": "sigma", "logistic": "the steepness (rate x centre)"}.get(cond, "kappa")
            out += [f"  Effect of covariates on the shape of G: factor on {what}", *effect_lines(shape, "factor", level, self.xlevels)]
        r = self._typical_risk(k, [np.inf], level)
        if r is not None:
            out.append(f"  Long-run risk at typical covariate values: {_risk_text(r, level)}")
        if detail:
            out += ["  Parameters of G (covariates of G at zero)" if len(timing) or len(shape) else "  Parameters of G", *_natural_lines(_part(e, "conditional"))]
        return out

    def _direct_lines(self, k, e, level, detail):
        """The report of a directly modelled cause."""
        link, base = self._link_of(k), self._baseline_of(k)
        short, words = _effect_name(link)
        beta, varying, alpha = (_part(e, r) for r in ("beta", "tvc", "alpha"))
        out = ["", f"Cause {k}: baseline {BASE_LABEL[base]}, link {_link_text(link)}"]
        if len(beta):
            out += [f"  Effect of covariates: {words}", *effect_lines(beta, short, level, self.xlevels),
                    *(f"  {s}" for s in cif_reading_lines(beta, self.xlevels, f"cause {k}", level, link))]
        if len(varying):
            names = ", ".join(dict.fromkeys(t.split(":", 1)[1] for t in varying["term"]))
            out.append(f"  Time-varying effect of {names}: interaction with the spline of log time; the effect changes with time, so the coefficient above is not the effect "
                       "at every time (see fit.plot())")
        if len(alpha):
            out.append(f"  alpha = {_render.num(alpha['estimate'])[0]} ({_render.pct(level)} CI {_render.ci_text(alpha['lower'], alpha['upper'], 3)[0]}); alpha = 0 is the PH "
                       "model, alpha = 1 the PO model")
        if self.estimation == "constrained" or base not in RISING:
            r = self._typical_risk(k, [np.inf], level)
            if r is not None and np.isfinite(r.risk[0]):
                out.append(f"  Long-run risk (plateau) at typical covariate values: {_risk_text(r, level)}" if r.risk[0] < 0.9995 else
                           "  Long-run risk at typical covariate values: no plateau below 1 (the cumulative incidence keeps rising)")
        if detail:
            events = self.time[self.status == k]
            if len(events) >= 4:
                at = _ew.ew(_ew.SIGNIF, _core.quantile(events, [0.25, 0.5, 0.75]), 3)
                r = self._typical_risk(k, at, level)
                if r is not None:
                    out += ["  Predicted cumulative incidence at typical covariate values", *_render.table_lines(
                        {"time": fmt.format_real(at, trim=True), "risk": _render.num(r.risk), "ci": _render.ci_text(r.lower, r.upper, 3)}, 4)]
            out += [f"  Baseline parameters{'' if self.strata is None else f' (stratum {self.strata_levels[0]})'}", *_natural_lines(_part(e, "baseline"))]
            shift = _part(e, ("strata", "tvc"))
            if len(shift):
                out += ["  Shifts of the baseline parameters (strata; time-varying effects), estimation scale", *_render.table_lines(
                    {" ": shift["term"], "estimate": _render.num(shift["estimate"], 4), "ci": _render.ci_text(shift["lower"], shift["upper"], 4)}, 4)]
        return out

    def _hint_lines(self):
        """What a constrained fit that did not converge says of the time distributions of the other causes."""
        if self.converged or self.estimation != "constrained" or not self.flags & 10:
            return []
        i = np.flatnonzero(self.index["role"] == "conditional")
        value = fmt.format_real(_ew.ew(_ew.SIGNIF, self.coefficients.values[i], 4))
        out = ["  parameters of the time distribution of the other causes: " + ", ".join(f"{self.coefficients.names[j]} = {v}" for j, v in zip(i, value))]
        family = np.array([CONDS[c] for c in self.cond], dtype=np.int32)
        at = np.zeros(len(family), dtype=np.int32)
        ok = lib.sc_cond_limit(len(family), family, np.array(self.coefficients.values[i], dtype=np.float64), at) == 0
        limit = [i[2 * j + 1] for j in np.flatnonzero(at)] if ok else []    # c, the second parameter of each distribution
        for j in limit:
            out.append(f'  {self.coefficients.names[j]} runs to minus infinity: the timing of cause {self.index["cause"][j]} is close to exponential, which cond = "logistic" '
                       'reaches only in the limit, so the likelihood has no maximum; use cond = "weibull", which contains the exponential distribution')
        if not limit and "logistic" in self.cond:
            out.append('  a value far from the others means that the likelihood is flat there: the modified logistic (cond = "logistic") cannot follow a timing close to '
                       'exponential; try cond = "weibull" (or "loglogistic", "lognormal")')
        return out

    def _report(self, level, detail):
        e, K = estimates(self, level=level), self.K
        how = {"joint": "joint likelihood of all causes (Jeong & Fine 2006, 2007)",
               "weighted": f"weighted likelihood for cause {self.interest} alone, censoring weights as in Fine & Gray (1999)",
               "constrained": f"{K} causes with long-run risks adding up to one (Shi, Cheng & Jeong 2013, extended with multinomial shares of the competing causes)" if K > 2
               else "two causes with long-run risks adding up to one (Shi, Cheng & Jeong 2013)"}[self.estimation]
        size = [np.count_nonzero(self.status == k) for k in range(K + 1)]
        out = ["Direct parametric regression for the cumulative incidence function", f"  Estimation: {how}",
               f"  Subjects: {self.n}   censored: {size[0]}   " + "   ".join(f"cause {k}: {size[k]}" for k in range(1, K + 1))]
        if self.interval is not None:
            kind = [np.count_nonzero(self.interval.type == k) for k in range(4)]
            out.append(f"  Observed as: interval-censored: {kind[2]}   left-censored: {kind[3]}   right-censored: {kind[0]}   exact: {kind[1]}")
        out += self._modifier_lines()
        if self.estimation == "weighted":
            out.append("  Standard errors: " + {"ipcw": "sandwich with the term for the estimated censoring distribution",
                                                "robust": "sandwich, censoring distribution treated as known",
                                                "model": "inverse information of the pseudo-likelihood (censoring distribution treated as known)"}[self.diagnostics.variance])
        links = []
        for k in dict.fromkeys(self.index["cause"].tolist()):
            ek = Table({c: e[c][e["cause"] == k] for c in e.names})
            if set(ek["role"]) <= set(OF_OTHERS):
                out += self._other_lines(k, ek, level, detail)
            else:
                links.append(self._link_of(k))
                out += self._direct_lines(k, ek, level, detail)
        out.append("")
        if self.X.shape[1]:
            out.append(f"Typical covariate values: {described_profile(self)[1]} (mean of numeric, most frequent level of categorical covariates)"
                       + ("" if self.strata is None else f"; risks printed for stratum {self.strata_levels[0]}")
                       + ("" if self.offset is None and self.cause_offset is None else "; offset at its sample mean"))
        size = len(self.coefficients)
        if self.estimation == "weighted":
            out.append(f"Weighted log pseudo-likelihood: {self.loglik:.3f} on {size} parameters (compare weighted fits only)")
        else:
            out.append(f"Fit: log-likelihood {self.loglik:.2f} | AIC {self.AIC():.2f} | BIC {self.BIC():.2f} | {size} parameters")
        d = self.diagnostics
        if d.n_exceed_range > 0:
            out += [f"NOTE: for {d.n_exceed_range} of {self.n} subjects the fitted risks of all causes add up to more than 1 within follow-up",
                    f"  (largest sum {d.max_sum_range:.3f}). The joint model assumes that some subjects never fail; consider",
                    '  estimation = "weighted" or "constrained".']
        out += [*status_lines(self.converged, self.flags), *self._hint_lines()]
        if detail:
            out += ["", "How to read the effects"]
            if "PH" in links:
                out.append("  sHR > 1: higher cumulative incidence of this cause at every time; its size is not a ratio of risks.")
            if "PO" in links:
                out.append("  OR: ratio of the odds F/(1 - F) of having had the event by time t; the same at every time.")
            if set(links) - {"PH", "PO"}:
                out.append("  exp(b): effect on the generalized odds rate scale; between a hazard ratio (alpha = 0) and an odds ratio (alpha = 1).")
            out += ["  Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
                    "  Absolute risks for a patient: fit.predict(newdata, times)."]
        return [*out, "", *_render.method_lines(self._method_keys())]

    # ---- the figure
    @figure(omit=("interval", "reference", "shade"), type=CURVES, layout=("panels", "overlay", "stacked"))
    def plot(self, d, newdata=None, cause=None, type="profile", layout="panels", times=None, conf_int=True, level=0.95, risk_table=True, reference=False,
             mark_times=None, percent=False, grid=False, labels=None, cause_names=None):
        """Predicted cumulative incidence curves of every cause.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, one curve per row; it takes the place of type.
        cause : int, list of int or None
            The causes that are drawn; None: all. A weighted fit models one cause: for every other cause the same model is fitted for it.
        type : {"profile", "marginal", "unadjusted"}
            Without newdata: typical covariate values (means of numeric covariates, most frequent levels, offsets at their mean; one curve per stratum), the
            average of the curves of all subjects, or the model fitted without covariates.
        layout : {"panels", "overlay", "stacked"}
            One panel per cause, all causes in one panel, or the causes of a profile on top of each other (no intervals).
        times : array-like or None
            Times at which the curves are computed; None: 201 times from 0 to the last observed time.
        conf_int : bool
            Pointwise confidence intervals by the delta method as shaded bands.
        level : float
            Level of the intervals.
        risk_table : bool
            The number of subjects of the fit at risk of any event below the curves; not drawn for interval-censored data, where it is not defined.
        reference : bool
            The Aalen-Johansen estimate of all subjects, which takes no account of covariates; with type "marginal" or "unadjusted" it shows how well the
            baselines fit. Not available for interval-censored data.
        mark_times, percent, grid, labels, cause_names, title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`csc`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        if self.interval is not None:
            if reference:
                raise InvalidInputError("reference = True (Aalen-Johansen) is not available for interval-censored data")
            risk_table = False
        return self._figure(d, newdata, cause, type, layout, times, conf_int, level, 0, 0, "cloglog", risk_table, reference, mark_times, percent, grid, labels, cause_names,
                            f"D{self._name[1:]}", "pointwise intervals")


def _part(e, role, start=""):
    """The rows of the estimates with a role; start: the beginning of their terms that is left out."""
    keep = np.isin(e["role"], [role] if isinstance(role, str) else list(role))
    out = {c: e[c][keep] for c in e.names}
    out["term"] = np.array([t.removeprefix(start) for t in out["term"]], dtype=object)
    return Table(out)


def _risk_text(r, level):
    return f"{_render.num(r.risk)[0]} ({_render.pct(level)} CI {_render.ci_text(r.lower, r.upper, 3)[0]})"


def _natural_lines(e):
    """Baseline parameters on their natural scale: exp() of log_ and plogis() of logit_ parameters."""
    code = [_ew.EXP if t.startswith("log_") else _ew.PLOGIS if t.startswith("logit_") else None for t in e["term"]]
    est, lower, upper = ([v if c is None else _ew.ew(c, float(v)) for c, v in zip(code, e[k])] for k in ("estimate", "lower", "upper"))
    names = [t.removeprefix("log_").removeprefix("logit_") for t in e["term"]]
    return _render.table_lines({" ": names, "estimate": _render.num(est, 4), "ci": _render.ci_text(lower, upper, 4)}, 4)


# ---------------------------------------------------------------------------------------------- the function
@public(estimation=("joint", "weighted", "constrained"), variance=("ipcw", "robust", "model"), entry_weights=("zhang", "geskus"))
def directcif(formula, data, baseline="gompertz", link="PH", estimation="joint", cause=1, cond="weibull", timing=None, shape=None, df=3, knots=None, constraint=False,
              censoring_grid=0, variance="ipcw", weights=None, robust=False, cause_offset=None, tvc=None, censoring_strata=None, entry_weights=ENTRY_WEIGHTS,
              censoring=None, truncation=None, init=None, max_iter=500, tol=1e-10, threads=2):
    """Direct parametric regression for cumulative incidence functions.

    The cumulative incidence of every cause has a parametric form (Jeong and Fine 2006, 2007), F_k(t | z) = 1 - {1 + a_k exp(b_k'z) u_k(t)}^(-1/a_k): a
    generalized odds rate model with proportional subdistribution hazards for a = 0 (the Fine-Gray model with a parametric baseline) and proportional odds
    of the cumulative incidence for a = 1.

    Use it when smooth cumulative incidences are wanted (extrapolation, long-run risks, health-economic models), when the effect is better described on the odds
    scale, or when all causes are to be modelled together. Without an assumption on the shape of the incidence use :func:`fg`; for effects on the rates
    :func:`csc`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ x + g"`` (or ``~ 1``); the status is 0 (censored) or the number of the cause, 1, 2, ..., K. ``"Event(time, status, entry) ~ ..."``
        for delayed entry, ``"Interval(left, right, cause) ~ ..."`` for interval-censored times (joint estimation only). Special terms on the right:
        ``strata(v)``, ``cluster(id)`` and ``offset(v)``; the constrained estimator takes only cluster().
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    baseline : str or list of str
        One family for all causes or one per cause: "gompertz", "gompertz3", "weibull", "mix_weibull", "mix_loglogistic", "mix_lognormal", "logistic3" or
        "spline". The Gompertz families, the mixtures and "logistic3" can level off, and then estimate the long-run risk; "weibull" and "spline" go to 1.
    link : {"PH", "PO", "GOR"}, number or list
        a = 0, a = 1, a estimated, or a fixed a of 0 or larger; one value for all causes or one per cause.
    estimation : {"joint", "weighted", "constrained"}
        "joint": all causes by the full likelihood. "weighted": the cause of interest alone with censoring weights as in :func:`fg`, without a model for the
        other causes. "constrained": all causes, with long-run risks that add up to one for every covariate value (Shi, Cheng and Jeong 2013).
    cause : int
        "weighted" and "constrained": the cause of interest; not used otherwise.
    cond : str or list of str
        "constrained": the distribution of the time to a competing event given that it occurs, "weibull" (default), "logistic" (modified
        logistic, as in Shi et al.), "loglogistic" or "lognormal"; one name for all competing causes or one per competing cause, in the order of their numbers. Not used otherwise.
    timing, shape : str, dict or None
        "constrained": covariates of the time scale (an accelerated failure time model) and of the shape of these distributions, ``"~ age"`` for every competing cause
        or ``{2: "~ age", 3: "~ age + sex"}``. The terms must also be terms of the model formula.
    df : int
        Degrees of freedom of the spline baseline.
    knots : list, dict or None
        Spline baseline: the log times of the knots, increasing, boundary knots first and last; one list for every cause (or a dict from the causes). "weighted" also
        takes one list, for the cause of interest. None: chosen from the event times.
    constraint : bool
        "joint": keep the sum of the fitted incidences below 1 within the follow-up. True with another ``estimation`` is refused.
    censoring_grid : int
        "weighted": at most this many support points of the censoring distribution, for a faster fit with links other than PH; 0: all of them.
    variance : {"ipcw", "robust", "model"}
        "weighted": sandwich with the effect of the estimated weights, sandwich with the weights treated as known, or the inverse information. All three are kept in
        ``diagnostics`` and ``vcov_model``. Not used otherwise.
    weights : array-like or None
        Case weights, one per row of data, 0 or larger; whole numbers give the same fit as repeated rows.
    robust : bool
        "joint" and "constrained": the robust (sandwich) variance; used without asking when the formula has cluster().
    cause_offset : dict or None
        Offsets of single causes, for example ``{2: "~ log(w)"}``, added to offset() of the formula. "weighted": only for the cause of interest.
    tvc : str, dict or None
        Time-varying effects with a spline baseline: ``"~ x"`` for every cause or ``{1: "~ x"}``. The terms must also be terms of the model formula.
    censoring_strata, entry_weights, censoring, truncation
        "weighted": the weights of the censoring and entry distributions, as in :func:`fg`.
    init : array-like or None
        Starting values, one for each element of ``coef()``.
    max_iter : int
        Largest number of iterations.
    tol : float
        Convergence tolerance.
    threads : int
        Number of threads (1 to 1024) for the sums over the subjects; the results do not depend on it. It has an effect from 2048 subjects on; the work is shared in
        8 parts (from 9216 subjects on one part per 1024 subjects, at most 64), so more threads than parts give nothing.

    Returns
    -------
    DirectCIFFit
        With ``summary()``, ``coef()``, ``vcov()``, ``confint()``, ``logLik()``, ``AIC()``, ``BIC()``, ``predict(newdata, times, cause)`` (cumulative incidence, or
        restricted mean time lost), ``plot(newdata)``, ``anova(larger)``, ``update("~ . - x")`` and ``to_frame()``.

    Notes
    -----
    With the PH link exp(b) is a subdistribution hazard ratio, with PO the ratio of the odds F/(1 - F) at every time. The published joint model does not force the
    incidences of all causes to add up to at most 1; ``diagnostics`` counts the subjects for whom they do not. A fit is reported as converged only at a stationary
    point with a positive definite information matrix; families with a plateau are not identified when the data show none. The mixtures and "logistic3" describe
    the incidence at covariates 0 and depend on their origin: centre covariates that lie far from 0. The log-likelihood of a weighted fit is a pseudo-likelihood and
    is compared with other weighted fits only. Collinear covariates stop the fit with their names. Sources: ``sx_references("directcif")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(4)
    >>> treat = r.integers(0, 2, 400)
    >>> cause = 1 + (r.uniform(size=400) > 0.55 - 0.2 * treat)
    >>> event, censored = r.exponential(np.where(cause == 1, 2, 3)), r.uniform(1, 9, 400)
    >>> data = {"time": np.minimum(event, censored), "status": np.where(event <= censored, cause, 0), "treat": treat}
    >>> fit = survx.directcif("Event(time, status) ~ treat", data)
    >>> fit.coef().names
    ['1:rho', '1:log_tau', '1:treat', '2:rho', '2:log_tau', '2:treat']
    >>> fit.predict({"treat": [0, 1]}, times=[2, np.inf], cause=1).shape          # risks by time 2 and in the long run
    (2, 2)
    >>> odds = survx.directcif("Event(time, status) ~ treat", data, link="PO", estimation="weighted")
    >>> odds.link
    ['PO']
    """
    given = {"baseline": baseline, "link": link, "estimation": estimation, "cause": cause, "cond": cond, "timing": timing, "shape": shape, "df": df, "knots": knots,
             "constraint": constraint, "censoring_grid": censoring_grid, "variance": variance, "weights": weights, "robust": robust, "cause_offset": cause_offset,
             "tvc": tvc, "censoring_strata": censoring_strata, "entry_weights": entry_weights, "censoring": censoring, "truncation": truncation, "init": init,
             "max_iter": max_iter, "tol": tol, "threads": threads}
    defaults = {"baseline": "gompertz", "link": "PH", "estimation": "joint", "cause": 1, "cond": "weibull", "timing": None, "shape": None, "df": 3, "knots": None,
                "constraint": False, "censoring_grid": 0, "variance": "ipcw", "weights": None, "robust": False, "cause_offset": None, "tvc": None,
                "censoring_strata": None, "entry_weights": "zhang", "censoring": None, "truncation": None, "init": None, "max_iter": 500, "tol": 1e-10, "threads": 2}
    if entry_weights is ENTRY_WEIGHTS:                       # whether it was given matters, also when the call is repeated by update()
        del given["entry_weights"], defaults["entry_weights"]
    conds, baselines, links = _conds(cond), _baselines(baseline), _links(link)
    if np.size(cause) != 1:
        raise InvalidInputError("cause must be a whole number, 1 or larger")
    if df is None:
        raise InvalidTypeError("df must be a whole number, 1 or larger")
    if constraint and estimation != "joint":
        raise InvalidInputError('constraint = True is used only with estimation = "joint"')
    cause, weighted = int(np.reshape(cause, -1)[0]), estimation == "weighted"
    f = sx_frame(formula, data, entry_ok=True, what="directcif()", interval_ok=True, specials_ok=True, offset_ok=True)
    K = int(f.status.max(initial=0))
    offsets = sx_cause_offsets(cause_offset, data, f, K) if K else (None, None)
    w = case_weights(weights, f)
    _check_causes(f.status, w, K, None if estimation == "joint" else cause)
    spec = Spec(estimation, cause, baselines, links, conds, timing, shape, int(df), knots, bool(constraint), int(censoring_grid), variance, w, bool(robust), offsets, tvc,
                None, init, int(max_iter), float(tol), int(threads))
    if weighted:
        spec.weighting = _weighting(f, data, censoring_strata, entry_weights, censoring, truncation)
        _check_weighted(spec)
    else:
        extra = [k for k in ("censoring_strata", "entry_weights", "censoring", "truncation") if given.get(k) is not None]
        if extra:
            raise InvalidInputError(f'{", ".join(extra)} {"are" if len(extra) > 1 else "is"} for estimation = "weighted" (the weights of the censoring and entry '
                                    f"distributions); the {estimation} estimator has no such weights")
    f = SimpleNamespace(**{k: getattr(f, k) for k in ("time", "time2", "status", "entry", "X", "colnames", "assign", "terms", "xlevels", "contrasts", "mf", "offset",
                                                      "offset_terms", "strata", "strata_levels", "strata_vars")},
                        cluster=None if f.cluster is None else _labels(f.cluster), light=light_frame(f))
    f.X = np.ascontiguousarray(f.X)
    record = Record("directcif", {"formula": formula, **given, "cond": conds if len(conds) > 1 else conds[0]}, removed=len(f.mf.omitted))
    common = dict(settings=record, _record=record, model_call=_call_text("directcif", formula, given, defaults), _data=data, _call=(directcif, formula, given),
                  _frame=f.light, terms=f.terms, xlevels=f.xlevels, contrasts=f.contrasts)
    return _fit(common, f, spec)


def _weighting(f, data, censoring_strata, entry_weights, censoring, truncation):
    """The weights of the weighted estimator: the arguments, defaults and refusals of fg() (ADR-028)."""
    group, levels, text = _censoring_groups(censoring_strata, data, f)
    cz, tz = _model_covariates(censoring, data, f, "censoring"), _model_covariates(truncation, data, f, "truncation")
    if tz is not None and f.entry is None:
        raise InvalidInputError("truncation = ~ ... needs delayed entry: use Event(time, status, entry = entry)")
    if tz is not None and cz is None:
        raise InvalidInputError("truncation = ~ ... needs a censoring model as well (censoring = ~ ...); the Kaplan-Meier weights assume that the entry time does "
                                "not depend on covariates")
    if cz is not None and f.entry is not None and group is not None:
        raise InvalidInputError("censoring = ~ ... with delayed entry is not available with model strata or censoring_strata yet")
    return SimpleNamespace(group=group, levels=levels, text=text, cz=cz, tz=tz, entry_weights=None if f.entry is None or cz is not None else str(entry_weights))


def _check_weighted(spec):
    """The weighted estimator models one cause: its variance is chosen by variance =, and offsets and time-varying effects of other causes have nothing to act on."""
    cause = spec.cause
    if spec.robust:
        raise InvalidInputError('robust = True is for estimation = "joint" or "constrained"; with estimation = "weighted" the variance is chosen by variance = "ipcw" '
                                '(default), "robust" or "model", and with cluster() the first two are sums over the clusters')
    other = [str(k) for k, v in enumerate(spec.offsets[0] or [], 1) if v is not None and k != cause]
    if other:
        raise InvalidInputError(f'cause_offset: with estimation = "weighted" only cause {cause} is modelled; an offset of cause {", ".join(other)} has no parameter to act on')
    if isinstance(spec.tvc, dict):
        other = [str(k) for k, _ in _by_cause(spec.tvc, "tvc", ("~ x", '{1: "~ x"}')) if k != cause and isinstance(k, int)]
        if other:
            raise InvalidInputError(f'tvc: with estimation = "weighted" only cause {cause} is modelled; time-varying effects of cause {", ".join(other)} have no '
                                    "parameter to act on")


directcif.__survx_choices__["cond"] = ("weibull", *(c for c in CONDS if c != "weibull"))   # the default first, as in R; one or several names: checked by _conds()
