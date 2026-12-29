"""The specifications of the simulator: columns of data, design matrices, causes, covariates and censoring mechanisms (r/R/simulate.R).

Layout only: a specification is checked and laid out as the arrays that the generator of the core reads; every draw and every number comes from the core
(core/include/survcore/simulate.hpp).
"""
import inspect
import math

import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._args import _is_bool
from ._design import increasing
from ._errors import InvalidInputError, InvalidTypeError, check, warn
from ._formula import _all_vars, model_frame, model_matrix, terms_formula
from ._lib import lib
from ._reval import Env, evaluate
from ._rlang import FormulaError, parse_formula
from ._rvalues import Char, Factor, as_column, as_factor, column_names, is_data, length, row_na, take
from .parametric import Baseline
from .results import Columns

DIST = ("exponential", "weibull", "gompertz", "lognormal", "loglogistic", "gengamma", "rp", "pwexp")
AFT_DEFAULT = ("lognormal", "loglogistic", "gengamma")
PARAMETERS = ("rate", "shape", "location", "Q", "theta", "knots", "cuts", "rates")
INF = math.inf
ew = _ew.ew


def stop(text):
    raise InvalidInputError(text)


# ---------------------------------------------------------------------------------------------- numbers of the user
def vec(v):
    """A numeric scalar or vector as a float64 array; None for anything else (True and False are not numbers)."""
    if v is None or _is_bool(v) or isinstance(v, (str, bytes, dict, Factor, Char)) or callable(v):
        return None
    try:
        a = np.asarray(v)
    except ValueError:                                       # a ragged list
        return None
    if a.dtype.kind == "O" and a.size and all(isinstance(k, (int, float, np.integer, np.floating)) and not _is_bool(k) for k in a.reshape(-1).tolist()):
        a = a.astype(np.float64)
    if a.ndim > 1 or a.dtype.kind not in "iuf":
        return None
    return a.reshape(-1).astype(np.float64)


def number(v):
    """One finite number, or None."""
    a = vec(v)
    return float(a[0]) if a is not None and len(a) == 1 and math.isfinite(a[0]) else None


def whole(v, low=1, high=10**8):
    x = number(v)
    return int(x) if x is not None and x.is_integer() and low <= x <= high else None


def finite(v):
    a = vec(v)
    return a if a is not None and len(a) and np.isfinite(a).all() else None


def matrix(v):
    """A matrix of finite numbers, or None."""
    if isinstance(v, (dict, str)) or v is None or callable(v):
        return None
    try:
        a = np.asarray(getattr(v, "values", v))
    except ValueError:
        return None
    if a.ndim != 2 or a.dtype.kind not in "iuf" or not np.isfinite(a).all():
        return None
    return np.ascontiguousarray(a, dtype=np.float64)


def f7(v):
    """format() of one number."""
    return fmt.format_real([v], trim=True)[0]


def sig(v, digits=4):
    """format(signif(v, digits))."""
    return f7(ew(_ew.SIGNIF, float(v), digits))


def signif(v, digits=3):
    return ew(_ew.SIGNIF, np.asarray(v, dtype=np.float64), digits)


def listed(names, sep=", ", quote=False):
    return sep.join(f"'{a}'" if quote else str(a) for a in names)


def unknown(given, known, what, text="the elements are"):
    bad = [k for k in given if k not in known]
    if bad:
        stop(f"{what}: unknown element(s) {listed(bad, quote=True)}; {text} {listed(known)}")


# ---------------------------------------------------------------------------------------------- columns
def columns(data, what="data"):
    """The columns of the data of the user, each as a value of a model frame."""
    if isinstance(data, Columns):
        return data
    if not is_data(data):
        raise InvalidTypeError(f"{what} must be a data frame of covariates (pandas, polars or a dict of columns)")
    cols = {str(k): as_column(str(k), data[k]) for k in column_names(data)}
    n = {length(v) for v in cols.values()}
    if len(n) > 1:
        stop(f"{what}: the columns differ in length")
    return Columns(cols, n.pop() if n else getattr(data, "shape", (0,))[0])


def cell(v, i):
    """One value of a column as text."""
    return str(v.labels()[i] if isinstance(v, Factor) else v.values[i] if isinstance(v, Char) else fmt.as_character_num(float(v[i])))


def row_text(cols, i):
    """The covariate values of a row, for a message."""
    return "" if not cols else " (" + ", ".join(f"{k} = {cell(v, i)}" for k, v in cols.items()) + ")"


def distinct(cols, names=None):
    """The rows that occur first, in their order, and for every row the number of the one that it equals."""
    n, code = cols.nrow, np.zeros(cols.nrow, dtype=np.int64)
    for k in cols if names is None else names:
        v = cols[k]
        one = v.codes if isinstance(v, Factor) else np.unique(np.array([repr(a) for a in v.values]) if isinstance(v, Char) else v, return_inverse=True)[1]
        code = np.unique(np.stack([code, np.asarray(one, dtype=np.int64).reshape(-1)]), axis=1, return_inverse=True)[1].reshape(-1) if n else code
    _, first, inverse = np.unique(code, return_index=True, return_inverse=True)
    order = np.argsort(first, kind="stable")
    place = np.empty(len(first), dtype=np.int64)
    place[order] = np.arange(len(first))
    return first[order], place[inverse.reshape(-1)]


def spaced(n, m):
    """m row numbers equally spaced among n."""
    return np.arange(n) if n <= m else np.arange(m, dtype=np.int64) * n // m


# ---------------------------------------------------------------------------------------------- formulas and design matrices
class Mat:
    """A design matrix with the names of its columns."""
    __slots__ = ("names", "values")

    def __init__(self, names, values):
        self.names, self.values = list(names), np.ascontiguousarray(values, dtype=np.float64)

    @property
    def p(self):
        return len(self.names)

    @property
    def n(self):
        return self.values.shape[0]

    def rows(self, i):
        return Mat(self.names, self.values[i])


def empty(n):
    return Mat([], np.empty((n, 0)))


def join(parts):
    return Mat([a for m in parts for a in m.names], np.hstack([m.values for m in parts]) if len(parts) > 1 else parts[0].values)


def one_sided(f):
    """The parsed one-sided formula, or None when it is not one."""
    if not isinstance(f, str):
        return None
    try:
        node = parse_formula(f)
    except (FormulaError, InvalidInputError, TypeError):
        return None
    return node if len(node.args) == 1 else None


def formula_vars(f):
    node = None if f is None else one_sided(f)
    return [] if node is None else list(dict.fromkeys(_all_vars(node.args[0])))


def design(f, data, n, what, element=""):
    """The columns of a one-sided formula, without the intercept. offset() is refused: a model matrix has no column for it, so it would be left out
    without a word; `element` is the element of the specification that takes it."""
    node = one_sided(f)
    if "." in _all_vars(node.args[0]):
        stop(f"{what}: write out the covariates of the formula instead of the dot")
    try:
        tt = terms_formula(node)
        if tt.offset:
            stop(f"{what}: offset() cannot be used in this formula" + (f"; give the known term as the element '{element}', for example {element}=\"~ log(exposure)\"" if element else ""))
        labels = tt.term_labels
        if labels and all(k in data for k in labels):
            cols = [data[k] for k in labels]
            if all(isinstance(v, np.ndarray) and v.dtype.kind in "iuf" for v in cols) and not any(np.isnan(v).any() for v in cols if v.dtype.kind == "f"):
                return Mat(labels, np.column_stack(cols))
        mf = model_frame(tt, data, train=True)
        short = len(mf.omitted) > 0 or mf.nrow != n and bool(tt.var_names)
        if not short:
            X, names, _, _ = model_matrix(mf.terms, mf)
    except FormulaError as e:
        stop(f"{what}: the formula cannot be evaluated in 'data': {e}")
    if short:
        stop(f"{what}: the formula dropped rows with missing values; give complete covariates")
    keep = [j for j, a in enumerate(names) if a != "(Intercept)"]
    return Mat([names[j] for j in keep], X[:, keep]) if keep else empty(n)


def expression(f, data, what):
    """The value of a one-sided formula taken as one expression of the columns."""
    try:
        return evaluate(one_sided(f).args[0], Env(data, specials=True))
    except FormulaError as e:
        stop(f"{what}: {e}")


def as_numbers(v):
    return v.codes.astype(np.float64) if isinstance(v, Factor) and v.logical and not v.is_na().any() else v if isinstance(v, np.ndarray) else np.array([float(v)]) if isinstance(v, (int, float)) and not _is_bool(v) else None


def groups_of(f, data, what):
    """A grouping variable given by a one-sided formula: the levels (sorted, or in the order of a categorical; those that occur) and the code of every row."""
    v = expression(f, data, what)
    if isinstance(v, (int, float, str)):
        v = as_column("group", [v])
    if length(v) != data.nrow or row_na(v).any():
        return None
    g = as_factor(v)
    used = np.unique(g.codes)
    return [g.levels[k] for k in used], np.searchsorted(used, g.codes)


def takes_data(f, name="data"):
    try:
        return name in inspect.signature(f).parameters
    except (TypeError, ValueError):
        return False


def user_draws(f, n, data):
    """A function of n, or of n and data, of the user."""
    return f(n, data=data) if takes_data(f) else f(n)


def coefficients(cf, names, what, label="'coef'", few="needs"):
    """The coefficients in the order of the columns: a vector, or a dict by the names of the columns."""
    if isinstance(cf, dict):
        v = finite(list(cf.values()))
        if v is None:
            stop(f"{what}: {label} must be finite numbers, one per covariate column ({listed(names)})")
        if set(map(str, cf)) != set(names):
            stop(f"{what}: the names of {label} ({listed(cf)}) must be the covariate columns ({listed(names)})")
        by = dict(zip(map(str, cf), v))
        return np.array([by[a] for a in names])
    v = finite(cf)
    if v is None and not (len(names) == 0 and vec(cf) is not None and not len(vec(cf))):
        stop(f"{what}: {label} must be finite numbers, one per covariate column ({listed(names)})")
    if v is None or len(v) != len(names):
        stop(f"{what}: {label} {few} {len(names)} values ({listed(names)})")
    return v


def given(cf):
    return cf is not None and not (np.ndim(cf) > 0 and len(cf) == 0) and not (isinstance(cf, dict) and not cf)


def formula_columns(f, data, n, what, coef, prefix="", element=""):
    """The columns of a formula and their coefficients (.sim_cif_x)."""
    if f is None:
        if given(coef):
            stop(f"{what}: '{prefix}coef' was given but there is no formula")
        return empty(n), np.empty(0)
    if one_sided(f) is None:
        stop(f"{what}: the formula must be one-sided, for example \"~ x1 + x2\"")
    if data is None:
        stop(f"{what}: the formula needs 'data' with the covariates")
    X = design(f, data, n, what, "" if prefix else element)
    return X, coefficients(coef, X.names, what, f"'{prefix}coef'")


# ---------------------------------------------------------------------------------------------- functions of time of the user
def grid_of(grid, what):
    g = finite(grid)
    if g is None or len(g) < 2 or (g <= 0).any() or not increasing(g):
        stop(f"{what}: a function of time needs 'grid', at least two increasing positive times that cover the study (the finer, the closer to the function)")
    return g


def user_values(f, t, what, name):
    try:
        v = f(t.copy())
    except Exception as e:
        raise InvalidInputError(f"{what}: '{name}' failed: {e}") from e
    v = vec(v)
    if v is None or len(v) != len(t) or not np.isfinite(v).all():
        stop(f"{what}: '{name}' must be vectorised and return one finite number per time")
    return v


def middle(a, b):
    return ew(_ew.DIV, ew(_ew.ADD, a, b), 2)


def gap(f, v, grid, what):
    """The largest difference of g(t) from the line between the grid times, at the middle of the intervals."""
    return _core.reduce(_core.MAXABS, ew(_ew.SUB, user_values(f, middle(grid[:-1], grid[1:]), what, "g"), middle(v[:-1], v[1:])))


# ---------------------------------------------------------------------------------------------- time-varying effects of a hazard
class Terms:
    """The time-varying effects of one cause: a column of W, the type, cut and coefficient of every term."""

    def __init__(self, W, type, cut, coef, label):
        self.W, self.type, self.cut, self.coef, self.label = W, type, cut, coef, label


def time_effects(tt, data, n, what):
    """tt = dict(formula=, g=, coef=, cuts=) or a list of them (.sim_tt_parse). For steps the stated coefficients are the departures of each interval from the
    main coefficient, so the core, whose term is I(t > cut), receives the successive differences."""
    what = f"{what}: 'tt'"
    parts = [tt] if isinstance(tt, dict) else tt
    if not isinstance(parts, (list, tuple)) or not len(parts) or isinstance(tt, dict) and not tt:
        stop(f"{what} must be a dict (formula, g, coef, cuts) or a list of such dicts")
    W, type, cut, coef, label = [], [], [], [], []
    for el in parts:
        if not isinstance(el, dict) or set(el) - {"formula", "g", "coef", "cuts", "grid"}:
            stop(f"{what}: each time-varying effect is a dict with the elements formula, g, coef and, for g = \"step\", cuts or, for a function g, grid")
        g, user = el.get("g"), callable(el.get("g"))
        if not user and g not in ("linear", "log", "step"):
            stop(f"{what}: 'g' must be \"linear\" (effect proportional to t), \"log\" (to log t), \"step\" (constant between 'cuts') or a function of time with 'grid'")
        if not user and el.get("grid") is not None:
            stop(f"{what}: 'grid' belongs to a function g")
        if one_sided(el.get("formula")) is None:
            stop(f"{what}: 'formula' must be one-sided, for example \"~ x1\"")
        if data is None:
            stop(f"{what} needs 'data' or 'covariates'")
        X = design(el["formula"], data, n, what)
        if not X.p:
            stop(f"{what}: the formula has no covariate")
        if not user and g == "step":
            cuts = finite(el.get("cuts"))
            if cuts is None or (cuts <= 0).any() or not increasing(cuts):
                stop(f"{what}: 'cuts' must be increasing positive times")
            J, M, v = len(cuts), matrix(el.get("coef")), finite(el.get("coef"))
            if M is None and v is None:
                stop(f"{what}: 'coef' must be finite numbers")
            if M is None:
                M = v.reshape(1, J) if X.p == 1 and len(v) == J else v.reshape(-1, 1) if J == 1 and len(v) == X.p else np.empty((0, 0))
            if M.shape != (X.p, J):
                stop(f"{what}: 'coef' needs one value per covariate column ({listed(X.names)}) and interval after a cut: a {X.p} x {J} matrix")
            for j in range(X.p):
                for k in range(J):
                    W.append(X.values[:, j]); type.append(2); cut.append(cuts[k])
                    coef.append(M[j, 0] if k == 0 else ew(_ew.SUB, M[j, k], M[j, k - 1]))
                    label.append(f"{X.names[j]} x I(t > {f7(cuts[k])})")
            continue
        if el.get("cuts") is not None:
            stop(f"{what}: 'cuts' belongs to g = \"step\" only")
        if finite(list(el["coef"].values()) if isinstance(el.get("coef"), dict) else el.get("coef")) is None:
            stop(f"{what}: 'coef' must be finite numbers")
        cf = coefficients(el["coef"], X.names, what)
        if user:
            grid = grid_of(el.get("grid"), what)
            v = user_values(g, grid, what, "g")
            for j in range(X.p):
                W += [X.values[:, j]] * len(grid); type += [3] + [4] * (len(grid) - 1); cut += grid.tolist(); coef += ew(_ew.MUL, v, cf[j]).tolist()
                label.append(f"{X.names[j]} x g(t) ({len(grid)} grid points)")
        else:
            for j in range(X.p):
                W.append(X.values[:, j]); type.append(0 if g == "linear" else 1); cut.append(0.0); coef.append(cf[j])
                label.append(X.names[j] + (" x t" if g == "linear" else " x log(t)"))
    return Terms(np.column_stack(W), type, cut, coef, label)


class TermPack:
    """The time-varying effects of all causes in the layout of the core."""

    def __init__(self, terms, n):
        some = [(k, z) for k, z in enumerate(terms) if z is not None]
        self.cause = np.array([k for k, z in some for _ in z.type], dtype=np.int32)
        self.type = np.array([a for _, z in some for a in z.type], dtype=np.int32)
        self.cut, self.coef = (np.array([a for _, z in some for a in getattr(z, name)], dtype=np.float64) for name in ("cut", "coef"))
        self.W = np.ascontiguousarray(np.hstack([z.W for _, z in some]) if some else np.empty((n, 0)))
        self.label = [None if z is None else z.label for z in terms]
        self.nt = len(self.type)

    def args(self, rows=None, cause=True, W=None):
        W = self.W if W is None else W
        return (self.nt, *((self.cause,) if cause else ()), self.type, self.cut, self.coef, np.ascontiguousarray(W if rows is None else W[rows]))


# ---------------------------------------------------------------------------------------------- one cause (or the censoring model)
class Spec:
    """The distribution of one cause: code and scale, the design columns X, the parameters theta on the estimation scale, the knots and the terms A of the
    covariates of the shape parameters (one column per shape parameter)."""

    def __init__(self, dist, aft, link, X, theta, knots, tt=None):
        self.dist, self.aft, self.link, self.X, self.theta, self.knots, self.tt, self.A = dist, aft, link, X, np.asarray(theta, dtype=np.float64), np.asarray(knots, dtype=np.float64), tt, None

    @property
    def p(self):
        return self.X.p

    def with_column(self, name, values):
        """One more covariate, with the coefficient one."""
        self.theta = np.insert(self.theta, 1 + self.p, 1.0)
        self.X = join([self.X, Mat([name], values.reshape(-1, 1))])

    @property
    def full(self):
        return self.X if self.A is None else join([self.X, self.A])


def offset_column(off, data, n, what):
    """A known term of the linear predictor, evaluated as written; None without one."""
    if off is None:
        return None
    if one_sided(off) is None:
        stop(f"{what}: 'offset' must be a one-sided formula such as \"~ log(exposure)\"")
    if data is None:
        stop(f"{what}: 'offset' needs 'data' or 'covariates'")
    v = as_numbers(expression(off, data, f"{what}: 'offset' cannot be evaluated"))
    if v is None or len(v) not in (1, n) or not np.isfinite(v).all():
        stop(f"{what}: 'offset' must give one finite number per subject")
    return Mat(["offset"], np.resize(v, n).reshape(n, 1))


def shape_terms(anc, data, n, base, what):
    """anc = {parameter: {"formula": "~ z", "coef": ...}}: covariates of the shape parameters, coefficients on the estimation scale of parsurv()."""
    if anc is None:
        return None
    ok = base.anc_names
    if not ok:
        stop(f"{what}: 'anc': the {base.dist} baseline has no shape parameter")
    if not isinstance(anc, dict) or not anc or set(anc) - set(ok):
        stop(f"{what}: 'anc' must be a dict with the elements {listed(ok)}")
    if data is None:
        stop(f"{what}: 'anc' needs 'data' or 'covariates'")
    A = np.zeros((n, len(ok)))
    for name, a in anc.items():
        here = f"{what}: anc[\"{name}\"]"
        if not isinstance(a, dict) or set(a) != {"formula", "coef"} or one_sided(a["formula"]) is None:
            stop(f"{here} must be a dict with a one-sided 'formula' and 'coef'")
        M = design(a["formula"], data, n, here)
        if not M.p:
            stop(f"{here} needs at least one covariate")
        A[:, ok.index(name)] = _core.linpred(M.values, coefficients(a["coef"], M.names, here))
    return Mat(ok, A)


def spec(sp, data, n, what, tt_ok=False, anc_ok=False, link_ok=False):
    """One specification of a hazard: the distribution, its parameters on the estimation scale of parsurv() and its design matrix (.sim_spec)."""
    if not isinstance(sp, dict):
        stop(f"{what} must be a dict (baseline, scale, formula, coef, ...)")
    sp = {k: v for k, v in sp.items() if v is not None}
    unknown(sp, ("baseline", "scale", "formula", "coef", *PARAMETERS, "offset", *(["anc"] if anc_ok else []), *(["tt"] if tt_ok else [])), what)
    b = sp.get("baseline", "weibull")
    if not isinstance(b, str) or b not in DIST:
        stop(f"{what}: 'baseline' must be one of {listed(DIST)}")
    sc = sp.get("scale", "AFT" if b in AFT_DEFAULT else "PH")
    if not isinstance(sc, str) or sc not in ("PH", "AFT", "PO", "additive"):
        stop(f"{what}: 'scale' must be \"PH\", \"AFT\", \"PO\" or \"additive\"")
    link = {"PO": 1, "additive": 2}.get(sc, 0)
    if link:
        if not link_ok:
            stop(f"{what}: scale = \"{sc}\" is available for the cause-specific hazards of the causes only (not for censoring models, cure, the subdistribution or cumulative incidence scales)")
        if b in AFT_DEFAULT:
            stop(f"{what}: scale = \"{sc}\" needs a baseline with a proportional-hazards parametrisation (exponential, weibull, gompertz, rp, pwexp, table or cox)")
        if "tt" in sp:
            stop(f"{what}: 'tt' is a time-varying effect on a proportional hazard and is not offered with scale = \"{sc}\"")
        if link == 2 and "anc" in sp:
            stop(f"{what}: 'anc' is not offered with scale = \"additive\"")
    aft, tv = int(sc == "AFT"), None
    if "tt" in sp:
        if aft:
            stop(f"{what}: 'tt' is a time-varying effect on the hazard and needs a proportional-hazards baseline (exponential, weibull, gompertz, rp or pwexp with scale = \"PH\")")
        tv = time_effects(sp["tt"], data, n, what)
    if not (link or b in ("exponential", "weibull") or (b in AFT_DEFAULT) == bool(aft)):
        stop(f"{what}: the {b} baseline is not available with scale = \"{sc}\" ({b} is {'AFT' if b in AFT_DEFAULT else 'PH'} only)")
    X = empty(n)
    if "formula" in sp:
        if one_sided(sp["formula"]) is None:
            stop(f"{what}: 'formula' must be one-sided, for example \"~ x1 + x2\"")
        if data is None:
            stop(f"{what}: 'formula' needs 'data' with the covariates")
        X = design(sp["formula"], data, n, what, "offset")
    p, cf = X.p, sp.get("coef")
    if "theta" in sp:
        if cf is not None:
            stop(f"{what}: with 'theta' the coefficients of 'formula' are the values 2 to {p + 1} of 'theta'; leave 'coef' out")
    elif p:
        cf = coefficients(cf, X.names, what)
    elif given(cf):
        stop(f"{what}: 'coef' was given but there is no 'formula'")

    def value(name, positive, one=True):
        if name not in sp:
            stop(f"{what}: the {b} baseline with scale = \"{sc}\" needs '{name}'")
        v = finite(sp[name])
        if v is None or positive and (v <= 0).any():
            stop(f"{what}: '{name}' must be {'positive' if positive else 'finite'} numbers")
        if one and len(v) != 1:
            stop(f"{what}: '{name}' must be one number")
        return float(v[0]) if one else v

    def allow(*allowed):
        extra = [k for k in PARAMETERS if k in sp and k not in allowed]
        if extra:
            stop(f"{what}: '{extra[0]}' does not belong to the {b} baseline with scale = \"{sc}\"")

    knots, log = np.empty(0), lambda v: np.atleast_1d(ew(_ew.LOG, v)).tolist()
    if "theta" in sp:                                        # estimation scale, as coef() of parsurv()
        allow("theta", "knots", "cuts")
        theta = value("theta", False, False)
        if b == "rp":
            knots = value("knots", False, False)
        elif b == "pwexp":
            knots = value("cuts", True, False)
        size = 1 + p + {"exponential": 0, "gengamma": 2, "rp": len(knots) - 1, "pwexp": len(knots)}.get(b, 1)
        if len(theta) != size:
            stop(f"{what}: 'theta' needs {size} values (location, {p} coefficient(s), shape parameter(s)) on the estimation scale of parsurv()")
    else:
        if b == "exponential":
            allow("location" if aft else "rate")
            first, shape = [value("location", False)] if aft else log(value("rate", True)), []
        elif b == "weibull" and aft:
            allow("location", "shape")
            first, shape = [value("location", False)], log(ew(_ew.DIV, 1, value("shape", True)))
        elif b in ("weibull", "gompertz"):
            allow("rate", "shape")
            first, shape = log(value("rate", True)), log(value("shape", True)) if b == "weibull" else [value("shape", False)]
        elif b in ("lognormal", "loglogistic"):
            allow("location", "shape")
            first, shape = [value("location", False)], log(value("shape", True))
        elif b == "gengamma":
            allow("location", "shape", "Q")
            first, shape = [value("location", False)], log(value("shape", True)) + [value("Q", False)]
        elif b == "pwexp":
            allow("cuts", "rates")
            knots, r = value("cuts", True, False), value("rates", True, False)
            if len(r) != len(knots) + 1:
                stop(f"{what}: 'rates' needs one rate per interval ({len(knots) + 1} for {len(knots)} cut point(s))")
            first, shape = log(r[0]), log(ew(_ew.DIV, r[1:], r[0]))
        else:
            stop(f"{what}: the {b} baseline is given through 'theta' (estimation scale) and 'knots'")
        theta = [*first, *(cf if p else []), *shape]
    out = Spec(DIST.index(b), aft, link, X, theta, knots, tv)
    off = offset_column(sp.get("offset"), data, n, what)
    if off is not None:
        out.with_column("offset", off.values[:, 0])
    out.A = shape_terms(sp.get("anc"), data, n, Baseline(b, sc, out.knots), what)
    return out


class Pack:
    """The arrays of several specifications as the core reads them; `shift` columns stand before those of the first one."""

    def __init__(self, specs, shift=0):
        off, xoff = shift, []
        for s in specs:
            xoff.append(off)
            off += s.p + (0 if s.A is None else s.A.p)
        whole32 = lambda v: np.array(v, dtype=np.int32)
        self.K = len(specs)
        self.dist, self.p, self.xoff, self.nknots = whole32([s.dist for s in specs]), whole32([s.p for s in specs]), whole32(xoff), whole32([len(s.knots) for s in specs])
        self.aft = whole32([s.aft + (0 if s.A is None else 2) + 4 * s.link for s in specs])
        self.knots, self.theta = np.concatenate([s.knots for s in specs] + [np.empty(0)]), np.concatenate([s.theta for s in specs])
        if not len(self.knots):
            self.knots = np.zeros(1)

    def args(self):
        return self.dist, self.aft, self.p, self.xoff, self.nknots, self.knots, self.theta


def all_columns(specs):
    return join([s.full for s in specs])


def multiplied(s, log_frailty, what):
    """The log frailty enters the log hazard as one more covariate with the coefficient one (proportional-hazards scale only)."""
    if s.aft or s.link:
        stop(f"{what}: the frailty multiplies the hazard and needs a proportional-hazards baseline (exponential, weibull, gompertz, rp or pwexp with scale = \"PH\")")
    s.with_column("frailty", log_frailty)
    return s


def additive_check(pk, X, lab, where):
    row, cause = np.zeros(1, dtype=np.int32), np.zeros(1, dtype=np.int32)
    check(lib.sc_sim_additive_check(X.n, pk.K, X.p, *pk.args(), X.values, row, cause), "check of the additive hazards")
    if row[0] > 0:
        stop(f"cause '{lab[cause[0] - 1]}': the additive hazard h0(t) + beta'x is negative for row {row[0] - 1} {where} (beta'x must not be below minus the smallest baseline hazard, "
             "which is 0 for a Weibull of shape other than 1, a decreasing Gompertz and a spline)")


# ---------------------------------------------------------------------------------------------- the list of causes
def is_single(causes):
    """One cause given directly: a dict of its elements, not a dict of causes."""
    return isinstance(causes, dict) and any(causes.get(k) is not None for k in ("baseline", "rate", "formula", "theta")) and not all(isinstance(v, dict) for v in causes.values())


def cause_list(causes):
    """The causes as a list of dicts, and their names."""
    text = "causes must be a dict (one cause: baseline, scale, formula, coef and parameters), or a list or dict of such dicts for several causes"
    if is_single(causes) or isinstance(causes, dict) and any(causes.get(k) is not None for k in ("strata", "by")) and not all(isinstance(v, dict) for v in causes.values()):
        return [dict(causes)], ["1"]
    if not isinstance(causes, (dict, list, tuple)) or not len(causes):
        raise InvalidTypeError(text)
    items = list(causes.values()) if isinstance(causes, dict) else list(causes)
    if not all(isinstance(c, dict) for c in items):
        raise InvalidTypeError(text)
    lab = [str(k) if str(k) else str(j + 1) for j, k in enumerate(causes)] if isinstance(causes, dict) else [str(j + 1) for j in range(len(items))]
    if len(set(lab)) < len(lab):
        stop("the names of 'causes' must be distinct")
    if len(items) > 64:
        stop("at most 64 causes")
    return [{k: v for k, v in c.items() if v is not None} for c in items], lab


def scale_of(c):
    s = c.get("scale")
    return s if isinstance(s, str) else ""


def has(causes, *names):
    return any(c.get(k) is not None for c in causes for k in names)


def scaled(causes, *scales):
    return any(scale_of(c) in scales for c in causes)


# ---------------------------------------------------------------------------------------------- covariates
class Covariate:
    """The distribution of a covariate, made by sim_normal(), sim_binary(), sim_categorical(), sim_uniform() or sim_fixed() (R: class sx_simcov)."""

    def __init__(self, kind, **values):
        self.kind, self.formula, self.coef = kind, None, None
        self.__dict__.update(values)

    def _items(self):
        return {k: v for k, v in self.__dict__.items() if k != "kind" and v is not None}

    def __repr__(self):
        show = {"normal": ("mean", "sd"), "uniform": ("min", "max")}.get(self.kind)
        items = self._items()
        if show:
            items = dict(zip(show, (self.a, self.b)))
        elif self.kind == "binary":
            items = {"p": self.a, **{k: v for k, v in items.items() if k in ("formula", "coef")}}
        elif self.kind == "fixed":
            items = {"values": f"<{length(self.values)} values>"}
        return f"sim_{self.kind}({', '.join(f'{k}={np.asarray(v).tolist() if isinstance(v, np.ndarray) else v!r}' for k, v in items.items())})"


def is_fixed(covariates):
    return isinstance(covariates, dict) and any(isinstance(c, Covariate) and c.kind == "fixed" for c in covariates.values())


def draw_covariates(covariates, cor, n, seed):
    """The covariates of n subjects (.sim_covariates): the random stream 1 for the joint draw, 400 + j for a covariate that depends on others."""
    if not isinstance(covariates, dict) or not covariates or not all(isinstance(k, str) and k for k in covariates):
        raise InvalidTypeError("covariates must be a dict from the names to the covariates, each a specification (sim_normal(), sim_binary(), sim_categorical(), sim_uniform(), sim_fixed()) "
                               "or a function of n")
    names, specs = list(covariates), list(covariates.values())
    for a, c in covariates.items():
        if not isinstance(c, Covariate) and not callable(c):
            raise InvalidTypeError(f"covariate '{a}': give a specification (sim_normal(), ...) or a function of n")
    drawn = [j for j, c in enumerate(specs) if isinstance(c, Covariate) and c.kind != "fixed" and c.formula is None]
    out = dict.fromkeys(names)
    if drawn:
        p, some, R = len(drawn), [names[j] for j in drawn], None
        text = f"cor must be one correlation, or a {p} x {p} matrix over the drawn covariates ({listed(some)})"
        if cor is not None:
            rho = number(cor)
            if rho is not None:
                if not -1 < rho < 1:
                    stop("cor must be a correlation above -1 and below 1")
                R = np.full((p, p), rho)
                np.fill_diagonal(R, 1.0)
            else:
                R = matrix(cor)
                if R is None or R.shape != (p, p):
                    stop(text)
                rows, cols = getattr(cor, "index", getattr(cor, "names", None)), getattr(cor, "columns", None)
                if cols is not None and rows is not None and not callable(rows):
                    rows, cols = [str(a) for a in rows], [str(a) for a in cols]
                    if rows != cols or set(rows) != set(some):
                        stop(f"the row and column names of cor must be the drawn covariates: {listed(some)}")
                    at = [rows.index(a) for a in some]
                    R = np.ascontiguousarray(R[np.ix_(at, at)])
        cat = [specs[j].kind == "categorical" for j in drawn]
        prob = [q for j, c in zip(drawn, cat) if c for q in specs[j].prob] or [0.0]
        x = np.empty(n * p)
        rc = lib.sc_sim_cov(n, p, np.array([("normal", "binary", "categorical", "uniform").index(specs[j].kind) for j in drawn], dtype=np.int32),
                            *(np.array([0.0 if c else getattr(specs[j], k) for j, c in zip(drawn, cat)]) for k in "ab"),
                            np.array([len(specs[j].levels) if c else 0 for j, c in zip(drawn, cat)], dtype=np.int32), np.array(prob), R, _core.stream(seed, 1), x)
        if rc == -2:
            stop(f"the covariate specification was refused: check the parameters of {listed(some)} and that cor is a symmetric positive definite correlation matrix with unit diagonal")
        check(rc, "draw of covariates")
        x = x.reshape(n, p)
        for q, (j, c) in enumerate(zip(drawn, cat)):
            out[names[j]] = Factor(x[:, q].astype(np.int32) - 1, specs[j].levels) if c else x[:, q].copy()
    elif cor is not None:
        stop("cor needs at least one covariate drawn by the package (sim_normal(), sim_binary(), sim_categorical(), sim_uniform())")
    for a, c in covariates.items():
        if isinstance(c, Covariate) and c.kind != "fixed":
            continue
        fixed = isinstance(c, Covariate)
        v = c.values if fixed else c(n)
        try:
            v = as_column(a, v)
        except InvalidTypeError:
            v = None
        if v is None or isinstance(v, np.ndarray) and v.ndim != 1 or length(v) != n or row_na(v).any():
            stop(f"covariate '{a}': {'values' if fixed else 'the function'} must give {n} values without missing values (one per subject)")
        out[a] = v
    for j, c in enumerate(specs):                            # drawn from a logistic model of the others, after all the others and in the order given
        if not isinstance(c, Covariate) or c.formula is None:
            continue
        what, have = f"covariate '{names[j]}'", {k: v for k, v in out.items() if v is not None}
        miss = [v for v in formula_vars(c.formula) if v not in have]
        if miss:
            stop(f"{what}: 'formula' may use the covariates without a formula and those with one listed before it; not available: {listed(miss)}")
        Z, g = formula_columns(c.formula, Columns(have, n), n, what, c.coef)
        out[names[j]] = binary_logit(Z.values, ew(_ew.LOGIT, c.a), g, _core.stream(seed, 401 + j), "draw of covariates")
    return Columns(out, n)


def binary_logit(Z, intercept, g, seed, what):
    out = np.empty(Z.shape[0])
    check(lib.sc_sim_binary_logit(*Z.shape, Z, intercept, np.ascontiguousarray(g), seed, out), what)
    return out


def reference_row(covariates):
    """The row of the truth for drawn covariates: mean, 0, first level, midpoint; None when a fixed or user covariate is present."""
    if not all(isinstance(c, Covariate) and c.kind != "fixed" for c in covariates.values()):
        return None
    one = {"normal": lambda c: np.array([float(c.a)]), "binary": lambda c: np.zeros(1), "uniform": lambda c: np.array([middle(float(c.a), float(c.b))]),
           "categorical": lambda c: Factor([0], c.levels)}
    return Columns({k: one[c.kind](c) for k, c in covariates.items()}, 1)


# ---------------------------------------------------------------------------------------------- censoring
class Censoring:
    """A censoring mechanism made by a cens_*() function (R: class sx_simcens)."""

    def __init__(self, kind, **values):
        self.kind = kind
        self.__dict__.update(values)

    def values(self):
        return {k: v for k, v in self.__dict__.items() if k != "kind"}

    def __repr__(self):
        items = dict(self.spec) if self.kind == "dependent" else {k: v for k, v in self.__dict__.items() if k != "kind"}
        return f"cens_{self.kind}({', '.join(f'{k}={v!r}' for k, v in items.items() if v is not None)})"


def is_mechanism(m):
    return isinstance(m, Censoring) or callable(m)


def mechanisms(censoring):
    """The list of mechanisms; None when censoring is absent or the specification (a dict) of one parametric model."""
    if censoring is None:
        return None
    if is_mechanism(censoring):
        return [censoring]
    if isinstance(censoring, dict):
        return None
    if isinstance(censoring, (list, tuple)) and len(censoring) and all(map(is_mechanism, censoring)):
        return list(censoring)
    if isinstance(censoring, (list, tuple)) and any(map(is_mechanism, censoring)):
        stop("censoring mixes mechanisms with other elements: give either one specification (a dict: baseline, rate, ...) or a list of mechanisms")
    raise InvalidTypeError("censoring must be a dict (baseline, rate, ... as for a cause), a mechanism (cens_exponential(), ...), a function of n, or a list of them")


def model_mechanism(censoring):
    return Censoring("model", spec=censoring)


def is_informative(x):
    if isinstance(x, Censoring):
        return x.kind == "informative"
    return any(map(is_informative, x.values() if isinstance(x, dict) else x)) if isinstance(x, (dict, list, tuple)) else False


def is_discrete(censoring):
    return isinstance(censoring, dict) and scale_of(censoring) == "discrete"


LOG_FRAILTY = ".sx_logz"                                     # the column of the log frailty given to the censoring mechanisms


def mechanism_spec(m, data, n, what):
    if m.kind == "exponential":
        sp = {"baseline": "exponential", "rate": m.rate}
    elif m.kind == "weibull":
        sp = {"baseline": "weibull", "rate": ew(_ew.POW, m.scale, -m.shape), "shape": m.shape}
    elif m.kind == "informative":
        if data is None or LOG_FRAILTY not in data:
            stop(f"{what}: cens_informative() needs 'frailty' shared by the causes")
        sp = {"baseline": "weibull", "rate": m.rate, "shape": m.shape, "formula": f"~ {LOG_FRAILTY}", "coef": m.strength}
    else:
        sp = m.spec
    return spec(sp, data, n, what)


def censoring_times(mech, data, n, seed, tau):
    """The administrative end, the earliest censoring time of the other mechanisms (None without any) and the kinds; stream 100 + j for mechanism j."""
    kinds, cx = [], None
    for j, m in enumerate(mech, 1):
        if callable(m) and not isinstance(m, Censoring):
            kinds.append("function")
            v = vec(user_draws(m, n, data))
            if v is None or len(v) != n or np.isnan(v).any() or (v <= 0).any():
                stop(f"censoring mechanism {j} (function): it must return {n} positive times without missing values (inf for no censoring)")
            cx = v if cx is None else ew(_ew.PMIN, cx, v)
            continue
        if m.kind == "administrative":
            kinds.append(f"administrative at {f7(m.time)}")
            tau = ew(_ew.PMIN, float(tau), m.time)
            continue
        kinds.append(m.kind)
        out, s = np.empty(n), _core.stream(seed, 100 + j)
        if m.kind == "uniform":
            i, d = np.zeros(1, dtype=np.int32), np.zeros(1)
            rc = lib.sc_sim_censor(n, 1, 0, i, i, i, i, i, d, d, np.empty(0), m.min, m.max, s, cx, out)
        else:
            c = mechanism_spec(m, data, n, f"censoring mechanism {j} ({m.kind})")
            rc = lib.sc_sim_censor(n, 0, c.p, *Pack([c]).args(), c.X.values, 0.0, 0.0, s, cx, out)
        if rc == -2:
            stop(f"censoring mechanism {j} ({m.kind}) was refused: check its parameters and covariates")
        check(rc, "draw of censoring times")
        cx = out                                             # the core keeps the earliest so far
    return tau, cx, kinds


def censoring_groups(censoring, strata, data, n, seed, tau):
    """One set of mechanisms per group; every group has its own streams (7000 + 1000 k)."""
    if one_sided(strata) is None:
        stop("censoring_strata must be a one-sided formula such as \"~ group\" (evaluated in the covariates)")
    if data is None:
        stop("censoring_strata needs covariates: give 'data' or 'covariates' that contain the grouping variable")
    g = groups_of(strata, data, "censoring_strata")
    if g is None:
        stop("censoring_strata must give one non-missing group per subject")
    lev, code = g
    if len(lev) > 100:
        stop(f"censoring_strata has {len(lev)} groups; at most 100")
    if not isinstance(censoring, dict) or not censoring:
        stop(f"with censoring_strata, censoring must be a dict with one entry per group: {listed(lev)}")
    by = {fmt.as_character_num(k) if isinstance(k, (int, float)) and not _is_bool(k) else "TRUE" if k is True else "FALSE" if k is False else str(k): v for k, v in censoring.items()}
    miss, extra = [k for k in lev if k not in by], [k for k in by if k not in lev]
    if miss:
        stop(f"censoring has no entry for the group(s): {listed(miss)}")
    if extra:
        warn(f"censoring has entries for groups that do not occur: {listed(extra)}")
    cx, kinds = np.full(n, INF), []
    for k, name in enumerate(lev):
        if by[name] is None:
            kinds.append(f"{name}: none")
            continue
        idx = np.flatnonzero(code == k)
        end, v, kind = censoring_times(mechanisms(by[name]) or [model_mechanism(by[name])], data.take(idx), len(idx), _core.stream(seed, 8000 + 1000 * k), INF)
        v = np.full(len(idx), INF) if v is None else v
        cx[idx] = ew(_ew.PMIN, v, end) if math.isfinite(end) else v
        kinds.append(f"{name}: {' + '.join(kind)}")
    return tau, None if np.isinf(cx).all() else cx, kinds


class Draw:
    """The outcome of the generator: observed time and cause, latent event and censoring times."""

    def __init__(self, n):
        self.time, self.cause, self.tlat, self.clat = np.empty(n), np.empty(n, dtype=np.int32), np.empty(n), np.empty(n)

    def args(self):
        return self.time, self.cause, self.tlat, self.clat

    def censor(self, cx):
        """The observation under extra censoring times: censored where they are before the observed time."""
        if cx is not None:
            check(lib.sc_sim_apply_censor(len(cx), cx, self.time, self.cause, self.clat), "application of censoring times")
        return self

    def end(self, tau):
        """The end of the study."""
        if math.isfinite(tau):
            self.cause[self.time > tau] = 0
            self.time = ew(_ew.PMIN, self.time, tau)
        return self


# ---------------------------------------------------------------------------------------------- tied times
def rounded(time, rd):
    """round = {"step": s} (ceiling to a multiple, never 0) or {"digits": d} (a time that rounds to 0 becomes the smallest unit)."""
    if not isinstance(rd, dict) or not rd or set(rd) - {"step", "digits"}:
        stop("round must be dict(step=...) or dict(digits=...)")
    if len(rd) != 1:
        stop("round takes one of 'step' and 'digits'")
    (name, v), = rd.items()
    v = number(v)
    if v is None:
        stop(f"round[\"{name}\"] must be one finite number")
    time, fin = np.array(time, dtype=np.float64), np.isfinite(time)
    if name == "step":
        if v <= 0:
            stop("round[\"step\"] must be positive")
        time[fin] = ew(_ew.MUL, ew(_ew.CEILING, ew(_ew.DIV, time[fin], v)), v)
    else:
        if v < 0 or not v.is_integer() or v > 15:
            stop("round[\"digits\"] must be a whole number from 0 to 15")
        time[fin] = ew(_ew.PMAX, ew(_ew.ROUND_DIGITS, time[fin], v), ew(_ew.POW, 10, -v))
    return time


def tied(time, rd, tau):
    time = rounded(time, rd)
    return ew(_ew.PMIN, time, tau) if math.isfinite(tau) else time


# ---------------------------------------------------------------------------------------------- the rows and times of the truth
def truth_times(times):
    v = finite(times)
    if v is None or (v < 0).any() or not (v[1:] >= v[:-1]).all():
        stop("times must be increasing non-negative numbers")
    return v


def truth_rows(truth_at, data):
    """The covariate rows of the truth: truth_at (any number), or the distinct rows of the data (at most 50)."""
    at = columns(truth_at, "truth_at") if truth_at is not None else Columns({}, 1) if data is None else data.take(distinct(data)[0])
    if not len(at):
        at = Columns({}, 1)
    if at.nrow > 50 and truth_at is None:
        stop(f"truth_at is needed: the data have {at.nrow} distinct covariate rows (more than 50); name the rows at which the truth is wanted")
    if not at.nrow:
        stop("truth_at has no rows")
    return at


def truth_grid(times, tmax, tau, latent):
    """The times of the truth and its horizon."""
    if tmax is not None:
        end = number(tmax)
    elif math.isfinite(tau):
        end = tau
    else:
        fin = latent[np.isfinite(latent)]
        end = float(_core.quantile(fin, [0.99])[0]) if len(fin) else 1.0
    if end is None or not math.isfinite(end) or end <= 0:
        stop("tmax must be one positive number")
    times = truth_times(_core.seq(0, end, 50) if times is None else times)
    return times, max(end, float(times[-1]))


def show_times(m):
    """The positions of the three times of the truth grid that summary() shows."""
    return [i for i in dict.fromkeys((m // 4, m // 2, 3 * m // 4)) if i < m]


def matched(d, at, i):
    """The subjects with the covariate values of row i of at."""
    keep = np.ones(d.nrow, dtype=bool)
    for k, v in at.items():
        if k not in d:
            continue
        w = d[k]
        if isinstance(v, np.ndarray) and isinstance(w, np.ndarray):
            keep &= w == v[i]
        else:
            a, b = as_factor(v), as_factor(w)
            text = a.levels[a.codes[i]]
            keep &= b.codes == b.levels.index(text) if text in b.levels else False
    return keep


def population_rows(d, at, frail):
    """The rows that stand for the whole population, at most 20000; None when the rows of the truth describe the sample (each shared by at least 30 subjects)."""
    if not frail and (not len(at) or all(np.count_nonzero(matched(d, at, i)) >= 30 for i in range(min(3, at.nrow)))):
        return None
    return spaced(d.nrow, 20000)


class Population:
    """The routine of the core and its arguments for the truth of many covariate rows; computed when summary() asks for it."""

    def __init__(self, routine, rows, K, times, args, before=0, after=0, complement=False):
        self.routine, self.rows, self.K, self.times, self.args = routine, rows, K, times, args
        self.before, self.after, self.complement = before, after, complement           # outputs of the routine around cif, survival and restricted mean

    def cif(self):
        """The mean over the rows of the cumulative incidence: times x causes."""
        N, m, K = self.rows, len(self.times), self.K
        surv, rmst = np.empty(N * m), np.empty(N)
        if self.complement:                                  # a cure model: the incidence is 1 - S
            check(getattr(lib, self.routine)(*self.args, np.empty(N), surv, rmst), "truth of the population")
            cif = ew(_ew.COMPLEMENT, surv)
        else:
            cif = np.empty(N * m * K)
            more = (np.empty(N * K),) if self.before else ()
            bad = (np.zeros(1, dtype=np.int32),) if self.after else ()
            check(getattr(lib, self.routine)(*self.args, cif, *more, surv, rmst, *bad), "truth of the population")
        return _core.col_means(cif.reshape(N, m * K)).reshape(m, K)


def aligned(at, names, what, X):
    if X.names != names and X.p != len(names):
        stop(f"truth_at does not give the covariate columns of {what} (a factor level may be missing)")
    return X
