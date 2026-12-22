"""Model formulas, ported from R's stats::terms / model.frame / model.matrix and the SurvX functions built on them
(.sx_frame, .sx_newX, .sx_newstrata, .sx_groups in r/R/aab-utils.R).

Indexing is Python's: variable and term positions, ``assign`` (the term of each column) and ``tt_cols`` are 0-based, strata codes
start at 0. Variables are read from ``data`` only; the contrasts are R's defaults (treatment, polynomial for ordered factors).
"""
import warnings

import numpy as np

from . import _ew
from ._errors import InvalidInputError, check
from ._lib import lib
from ._reval import Env, evaluate
from ._rlang import Call, FormulaError, Lit, Num, Str, Sym, call_name, deparse, parse_expression, parse_formula, symbols
from ._rvalues import (Char, Factor, Matrix, as_factor, describe, droplevels, interaction, length, row_na, take)
from .event import Event, Interval

CONTRASTS = ("contr.treatment", "contr.poly")


# ---------------------------------------------------------------------------------------------- terms
class Terms:
    """What R's terms object holds: variables (the response first), the factors matrix, term labels, intercept, specials."""

    def __init__(self, lhs, rhs, variables, factors, term_labels, order, intercept, specials, predvars=None):
        self.lhs, self.rhs = lhs, rhs
        self.variables = list(variables)
        self.var_names = [v.name if isinstance(v, Sym) else deparse(v) for v in self.variables]   # model-frame names (no backticks on a symbol)
        self.var_labels = [deparse(v) for v in self.variables]                                       # the names model.matrix puts in column names
        self.factors = factors
        self.term_labels = list(term_labels)
        self.order = list(order)
        self.intercept = int(intercept)
        self.response = 0 if lhs is None else 1
        self.specials = {k: list(v) for k, v in specials.items()}
        self.predvars = {} if predvars is None else dict(predvars)

    def copy(self):
        return Terms(self.lhs, self.rhs, self.variables, self.factors.copy(), self.term_labels, self.order, self.intercept,
                     self.specials, self.predvars)


def _popcount(x):
    return bin(x).count("1")


def _trim(terms):
    seen, out = set(), []
    for t in terms:
        if t and t not in seen:
            seen.add(t)
            out.append(t)
    return out


def terms_formula(f, specials=(), data_names=None):
    """R's terms.formula for a parsed formula ``~`` call. `data_names` expands `.`."""
    lhs = f.args[0] if len(f.args) == 2 else None
    rhs = f.args[-1]
    variables = []
    dot_vars = None
    if data_names is not None:
        skip = set(symbols(lhs)) if lhs is not None else set()
        dot_vars = [Sym(n) for n in data_names if n not in skip]

    def index_of(node):
        for i, v in enumerate(variables):
            if v == node:
                return i
        return -1

    def install(node):
        if isinstance(node, (Str, Lit, Num)):
            raise FormulaError(f"invalid term in model formula: {deparse(node)}")
        i = index_of(node)
        if i < 0:
            variables.append(node)
            i = len(variables) - 1
        return i

    def is_dot(node):
        return isinstance(node, Sym) and node.name == "."

    def need_data():
        if dot_vars is None:
            raise FormulaError("'.' in the formula but no data to expand it")

    if lhs is not None:
        install(lhs)

    def extract(node):
        if is_dot(node):
            need_data()
            for s in dot_vars:
                if not (lhs is not None and s == lhs):
                    install(s)
            return
        if isinstance(node, Sym):
            install(node)
            return
        if isinstance(node, Num):
            if node.value not in (0.0, 1.0):
                raise FormulaError(f"invalid model formula: the number {deparse(node)} cannot be a term (only 0 and 1 can)")
            return
        if isinstance(node, (Str, Lit)):
            raise FormulaError(f"invalid term in model formula: {deparse(node)}")
        name, plain = call_name(node), all(n is None for n in node.names)
        if plain and name in ("+", "-", "*", ":", "/") and len(node.args) in (1, 2):
            for a in node.args:
                extract(a)
        elif plain and name == "(" and len(node.args) == 1:
            extract(node.args[0])
        elif plain and name == "^" and len(node.args) == 2:
            if not isinstance(node.args[1], Num):
                raise FormulaError(f"invalid power in formula: {deparse(node)}")
            extract(node.args[0])
        elif plain and name == "%in%":
            raise FormulaError("the operator %in% is not supported in SurvX formulas; write a:b or a/b")
        elif name == "offset":
            raise FormulaError(f"offset() is not supported in SurvX formulas: {deparse(node)}")
        else:
            install(node)

    extract(rhs)
    state = {"intercept": 1, "parity": 1}

    def encode(node):
        if isinstance(node, Num):
            if node.value == 1.0:
                state["intercept"] = 1 if state["parity"] else 0
            elif node.value == 0.0:
                state["intercept"] = 0 if state["parity"] else 1
            return []
        if is_dot(node):
            return _trim([1 << index_of(s) for s in dot_vars if index_of(s) >= 0])
        if isinstance(node, Sym):
            return [1 << index_of(node)]
        name, args = call_name(node), node.args
        plain = all(n is None for n in node.names)
        if plain and name == "+" and len(args) in (1, 2):
            return _trim(sum((encode(a) for a in args), []))
        if plain and name == "-" and len(args) in (1, 2):
            left = encode(args[0]) if len(args) == 2 else []
            state["parity"] = 1 - state["parity"]
            right = encode(args[-1])
            state["parity"] = 1 - state["parity"]
            return [t for t in left if t not in set(right)]
        if plain and name == "(" and len(args) == 1:
            return encode(args[0])
        if plain and name == ":" and len(args) == 2:
            left, right = encode(args[0]), encode(args[1])
            return _trim([a | b for a in left for b in right])
        if plain and name == "*" and len(args) == 2:
            left, right = encode(args[0]), encode(args[1])
            return _trim(left + right + [a | b for a in left for b in right])
        if plain and name == "/" and len(args) == 2:
            left, right = encode(args[0]), encode(args[1])
            whole = 0
            for a in left:
                whole |= a
            return _trim(left + [whole | b for b in right])
        if plain and name == "^" and len(args) == 2:
            left = encode(args[0])
            p = args[1].value
            if p != round(p) or p < 1:
                raise FormulaError(f"invalid power in formula: {deparse(node)}")
            right = left
            for _ in range(int(p) - 1):
                right = _trim([a | b for a in left for b in right])
            return right
        return [1 << index_of(node)]

    terms = _trim(encode(rhs))
    if lhs is not None and any(t & 1 for t in terms):
        raise FormulaError(f"the response {deparse(lhs)} also appears on the right-hand side of the formula")
    terms.sort(key=_popcount)
    nv, nt = len(variables), len(terms)
    names = [deparse(v) for v in variables]
    factors = np.zeros((nv, nt), dtype=np.int8)
    for j, t in enumerate(terms):
        for i in range(nv):
            if t >> i & 1:
                reduced = t & ~(1 << i)
                inside = reduced == 0 or any((reduced & ~terms[k]) == 0 for k in range(j))
                factors[i, j] = 1 if inside else 2
    labels = [":".join(names[i] for i in range(nv) if t >> i & 1) for t in terms]
    sp = {s: [i for i, v in enumerate(variables) if call_name(v) == s] for s in specials}
    return Terms(lhs, rhs, variables, factors, labels, [_popcount(t) for t in terms], state["intercept"],
                 {k: v for k, v in sp.items() if v})


def drop_terms(tt, dropx):
    """stats::drop.terms(tt, dropx, keep.response = TRUE): the formula is rebuilt from the remaining term labels."""
    drop = set(dropx)
    labels = [lab for k, lab in enumerate(tt.term_labels) if k not in drop]
    if not labels:
        raise InvalidInputError("drop_terms: no term would remain")
    rhs = parse_expression(labels[0])
    for lab in labels[1:]:
        rhs = Call("+", [rhs, parse_expression(lab)])
    if tt.intercept == 0:
        rhs = Call("-", [rhs, Num(1)])
    f = Call("~", [tt.lhs, rhs]) if tt.lhs is not None else Call("~", [rhs])
    new = terms_formula(f, specials=tuple(tt.specials))
    new.predvars = dict(tt.predvars)
    return new


def delete_response(tt):
    """stats::delete.response."""
    new = tt.copy()
    if tt.response:
        new.lhs, new.response = None, 0
        new.variables, new.var_names, new.var_labels = tt.variables[1:], tt.var_names[1:], tt.var_labels[1:]
        new.factors = tt.factors[1:, :]
        new.specials = {k: [i - 1 for i in v] for k, v in tt.specials.items()}
    return new


# ---------------------------------------------------------------------------------------------- model frame
class ModelFrame:
    def __init__(self, terms, names, columns, nrow, omitted):
        self.terms, self.names, self.columns, self.nrow, self.omitted = terms, list(names), list(columns), nrow, omitted

    def __getitem__(self, name):
        return self.columns[self.names.index(name)]

    def subset(self, keep):
        keep = np.asarray(keep, dtype=bool)
        return ModelFrame(self.terms, self.names, [take(v, keep) for v in self.columns], int(keep.sum()), self.omitted)


def _frame_value(v, name):
    if v is None:
        raise FormulaError(f"invalid type (NULL) for variable '{name}'")
    if isinstance(v, (bool, np.bool_)):
        return Factor([int(v)], ["FALSE", "TRUE"], logical=True)
    if isinstance(v, str):
        return Char(np.array([v], dtype=object))
    if isinstance(v, (int, float, np.integer, np.floating)):
        return np.array([float(v)])
    return v


def model_frame(tt, data, specials=False, train=True, na_action="omit", xlev=None):
    """stats::model.frame: every variable evaluated on data, the rows with a missing value omitted (or kept for new data)."""
    env = Env(data, specials=specials, state=None if train else tt.predvars, train=train)
    values = []
    for node, name in zip(tt.variables, tt.var_names):
        env.top = node
        values.append(_frame_value(evaluate(node, env), name))
    env.top = None
    n = length(values[0]) if values else (length(env.get(env.names[0])) if env.names else 0)
    for v, name in zip(values, tt.var_names):
        if length(v) != n:
            raise FormulaError(f"variable lengths differ (found for '{name}')")
    if xlev:
        for nm, xl in xlev.items():
            if nm not in tt.var_names:
                continue
            i = tt.var_names.index(nm)
            xi = as_factor(values[i]) if isinstance(values[i], Char) else values[i]
            if not isinstance(xi, Factor) or xi.logical:
                warnings.warn(f"variable '{nm}' is not a factor", RuntimeWarning, stacklevel=2)
                continue
            xi = droplevels(xi)
            new = [lv for lv in xi.levels if lv not in xl]
            if new:
                raise FormulaError(f"factor {nm} has new level{'s' if len(xi.levels) != 1 else ''} {', '.join(new)}")   # R: ngettext(length(m)), m over the levels of the new data
            remap = np.array([xl.index(lv) for lv in xi.levels] or [0], dtype=np.int32)
            codes = np.where(xi.codes < 0, -1, remap[np.maximum(xi.codes, 0)])
            values[i] = Factor(codes, xl, xi.ordered)
    omitted = np.empty(0, dtype=int)
    if na_action == "omit" and values:
        bad = np.zeros(n, dtype=bool)
        for v in values:
            bad |= row_na(v)
        omitted = np.flatnonzero(bad)
        if bad.any():
            values = [take(v, ~bad) for v in values]
            n = int((~bad).sum())
    out = tt.copy()
    out.predvars = dict(env.state) if train else dict(tt.predvars)
    return ModelFrame(out, tt.var_names, values, n, omitted)


def x_levels(tt, mf):
    """stats::.getXlevels: the levels of the factor and character variables on the right-hand side."""
    out = {}
    for i, nm in enumerate(tt.var_names):
        if i < tt.response:
            continue
        v = mf[nm]
        if isinstance(v, Factor) and not v.logical:
            out[nm] = list(v.levels)
        elif isinstance(v, Char):
            out[nm] = list(as_factor(v).levels)
    return out


# ---------------------------------------------------------------------------------------------- model matrix
def contr_treatment(levels):
    return np.eye(len(levels))[:, 1:], list(levels[1:])


def contr_poly(levels):
    n = len(levels)
    if n > 95:
        raise FormulaError(f"orthogonal polynomials cannot be represented accurately enough for {n - 1} degrees of freedom (should be < 95)")
    out = np.empty((n, max(n - 1, 0)))
    check(lib.sc_contr_poly(n, out), "polynomial contrasts")
    return out, ([".L", ".Q", ".C"] + [f"^{j}" for j in range(4, n)])[: n - 1]


def model_matrix(tt, mf, contrasts_arg=None):
    """stats::model.matrix for a model frame: (X, column names, assign, contrasts). `assign` is the 0-based term of each
    column (-1 for the intercept); `contrasts` maps every factor variable to the name of the contrasts used."""
    cols = []
    for nm in tt.var_names:
        if nm not in mf.names:
            raise FormulaError("model frame and formula mismatch in model.matrix()")
        cols.append(mf[nm])
    n, resp, nv = mf.nrow, tt.response, len(tt.var_names)
    contr = {}
    for i in range(resp, nv):
        v, nm = cols[i], tt.var_names[i]
        if isinstance(v, Char):
            v = cols[i] = as_factor(v)
        if isinstance(v, Factor):
            if len(v.levels) < 2:
                raise FormulaError(f"contrasts can be applied only to factors with 2 or more levels (variable '{nm}' has {len(v.levels)})")
            name = (contrasts_arg or {}).get(nm, "contr.poly" if v.ordered else "contr.treatment")
            if name not in CONTRASTS:
                raise FormulaError(f"contrasts {name!r} of variable '{nm}' are not supported (use {' or '.join(CONTRASTS)})")
            contr[nm] = name
        elif not isinstance(v, (np.ndarray, Matrix)):
            raise FormulaError(f"variable '{nm}' of type {describe(v)} cannot be used in a model matrix")
    for nm in (contrasts_arg or {}):
        if nm not in tt.var_names:
            warnings.warn(f"variable '{nm}' is absent, its contrasts will be ignored", RuntimeWarning, stacklevel=2)
    fac = tt.factors.copy()
    if tt.intercept == 0:                       # without an intercept the first factor is coded by indicators
        done = False
        for j in range(fac.shape[1]):
            for i in range(resp, nv):
                if isinstance(cols[i], Factor) and fac[i, j] > 0:
                    fac[i, j], done = 2, True
                    break
            if done:
                break

    def block(i, code):
        v, nm, lab = cols[i], tt.var_names[i], tt.var_labels[i]
        if isinstance(v, np.ndarray):
            return [lab], v.reshape(n, 1)
        if isinstance(v, Matrix):
            if v.values.shape[1] == 1:                      # model.matrix: a matrix of one column is named by its variable alone
                return [lab], v.values
            sub = v.colnames if v.colnames else [str(k + 1) for k in range(v.values.shape[1])]
            return [lab + c for c in sub], v.values
        na = v.codes < 0
        safe = np.maximum(v.codes, 0)
        if code == 1:
            c, cn = (contr_poly if contr[nm] == "contr.poly" else contr_treatment)(v.levels)
            m = c[safe].copy()
            names = [lab + s for s in cn]
        else:
            m = np.eye(len(v.levels))[safe]
            names = [lab + s for s in v.levels]
        m[na] = np.nan
        return names, m

    names, mats, assign = [], [], []
    if tt.intercept:
        names.append("(Intercept)")
        mats.append(np.ones((n, 1)))
        assign.append(-1)
    for j in range(fac.shape[1]):
        vs = [i for i in range(nv) if fac[i, j] > 0]
        nms, m = block(vs[0], fac[vs[0], j])
        for i in vs[1:]:
            n2, m2 = block(i, fac[i, j])
            m = np.concatenate([_ew.ew(_ew.MUL, m.ravel(), np.repeat(m2[:, c], m.shape[1])).reshape(m.shape)
                                 for c in range(m2.shape[1])], axis=1)
            nms = [f"{a}:{b}" for b in n2 for a in nms]
        names += nms
        mats.append(m)
        assign += [j] * m.shape[1]
    X = np.concatenate(mats, axis=1) if mats else np.empty((n, 0))
    return np.ascontiguousarray(X, dtype=np.float64), names, np.array(assign, dtype=np.int64), contr


# ---------------------------------------------------------------------------------------------- the SurvX front end
class Frame:
    """What R's .sx_frame returns (see sx_frame)."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


def _no_entry(y, what):
    if y.values.shape[1] >= 3:
        raise FormulaError(f"{what} does not support delayed entry (left truncation) yet; use cox(), csc() or parsurv(), "
                           "or remove 'entry' from Event()")


def check_collinear(X, colnames, what="covariates", skip=()):
    """R's .sx_check_collinear: columns that are constant or a linear combination of the others stop the fit."""
    skip = set(int(s) for s in skip)
    keep = [j for j in range(X.shape[1]) if j not in skip]
    if not keep or X.shape[0] < 1:
        return
    Xk = np.ascontiguousarray(X[:, keep], dtype=np.float64)
    if not np.isfinite(Xk).all():
        return
    n, p = Xk.shape
    out, ndep = np.zeros(p, dtype=np.int32), np.zeros(1, dtype=np.int32)
    check(lib.sc_collinear(n, p, Xk, 1e-7, out, ndep), "collinearity check")
    if not ndep[0]:
        return
    idx = [int(k) for k in out[: int(ndep[0])]]
    dep = [colnames[keep[k]] for k in idx]
    const = [colnames[keep[k]] for k in idx if len(np.unique(Xk[:, k])) <= 1]
    comb = [d for d in dep if d not in const]
    msg = []
    if const:
        msg.append("constant in the data (no information on its effect): " + ", ".join(const))
    if comb:
        msg.append(f"a linear combination of the other {what} (its effect cannot be separated from theirs): " + ", ".join(comb))
    raise FormulaError("; ".join(msg) + "; remove " + ("it" if len(dep) == 1 else "them") + " from the formula")


def sx_frame(formula, data, entry_ok=False, what="this function", specials_ok=False, tt_ok=False, interval_ok=False,
             frailty_ok=False):
    """R's .sx_frame. Returns a Frame with time, status, X, colnames, assign (0-based term of each column), terms,
    xlevels, contrasts, mf, entry, time2 (interval-censored right end), strata (0-based codes), strata_levels,
    strata_vars, cluster, cluster_var, tt_cols (0-based columns of the tt() terms), frailty and frailty_var."""
    f = parse_formula(formula)
    tt0 = terms_formula(f, specials=("strata", "cluster", "tt", "frailty"), data_names=Env(data).names)
    sp = tt0.specials
    if "frailty" in sp and not frailty_ok:
        raise FormulaError(f"frailty() (shared gamma frailty) is available in cox() and parsurv(), not in {what}")
    has_sp = any(k in sp for k in ("strata", "cluster", "frailty"))
    if "frailty" in sp and any(k in sp for k in ("strata", "cluster", "tt")):
        raise FormulaError("frailty() cannot be combined with strata(), cluster() or tt()")
    if ("strata" in sp or "cluster" in sp) and not specials_ok:
        raise FormulaError(f"strata() and cluster() are available in cox(), parsurv(), csc() and directcif() (cluster() also in cure()), not in {what}")
    if "tt" in sp and not tt_ok:
        raise FormulaError(f"tt() (time-varying coefficients) is available in cox(), not in {what}")
    mf = model_frame(tt0, data, specials=True, train=True)
    y = mf.columns[0] if mf.columns else None
    is_ic = isinstance(y, Interval)
    if is_ic:
        if not interval_ok:
            raise FormulaError(f"{what} does not support interval-censored outcomes (Interval()); use turnbull(), parsurv() or directcif()")
        yy = y.values
        keep = ~((yy[:, 0] == 0) & ~np.isfinite(yy[:, 1]))
        if not keep.all():
            mf = mf.subset(keep)
            y = mf.columns[0]
        if not mf.nrow:
            raise FormulaError("no informative rows: every subject has left = 0 and right = Inf")
    elif not isinstance(y, Event):
        raise FormulaError("the left-hand side of the formula must be Event(time, status)"
                           + (" or Interval(left, right)" if interval_ok else ""))
    if not entry_ok and not is_ic:
        _no_entry(y, what)
    tt = mf.terms
    strata = strata_levels = strata_vars = cluster = cluster_var = frailty = frailty_var = None
    if has_sp:
        fac, names = tt.factors, tt.var_names
        dropped = []
        for nm in ("strata", "cluster", "frailty"):
            ix = sp.get(nm)
            if not ix:
                continue
            for i in ix:
                tm = [k for k in range(fac.shape[1]) if fac[i, k] > 0]
                if any((fac[:, k] > 0).sum() > 1 for k in tm):
                    raise FormulaError(f"{nm}() cannot be part of an interaction")
                dropped += tm
            if nm == "strata":
                sv = [mf[names[i]] for i in ix]
                g = sv[0] if len(sv) == 1 else interaction(sv, drop=True, sep=", ")
                g = droplevels(as_factor(g))
                strata_levels, strata, strata_vars = list(g.levels), g.codes.astype(np.int32), [names[i] for i in ix]
            elif nm == "cluster":
                if len(ix) > 1:
                    raise FormulaError("only one cluster() term is allowed")
                cluster, cluster_var = mf[names[ix[0]]], names[ix[0]]
            else:
                if len(ix) > 1:
                    raise FormulaError("only one frailty() term is allowed")
                frailty, frailty_var = mf[names[ix[0]]], names[ix[0]]
        uniq = sorted(set(dropped))
        if len(uniq) == fac.shape[1]:
            tt = terms_formula(Call("~", [tt0.lhs, Num(1)]))
        else:
            tt = drop_terms(tt, uniq)
            tt.predvars = dict(mf.terms.predvars)
    X, colnames, assign, ctr = model_matrix(tt, mf)
    if tt.intercept:
        X, colnames, assign = X[:, 1:], colnames[1:], assign[1:]
    tt_cols = np.empty(0, dtype=np.int64)
    if "tt" in sp:
        lab = tt.term_labels
        tt_terms = [k for k, s in enumerate(lab) if s.startswith("tt(")]
        if any("tt(" in s and ":" in s for s in lab):
            raise FormulaError("tt() cannot be part of an interaction; write tt(x) on its own")
        tt_cols = np.flatnonzero(np.isin(assign, tt_terms))
    check_collinear(X, colnames, skip=tt_cols)
    yv = y.values
    return Frame(time=yv[:, 0].astype(np.float64), status=_ew.ew(_ew.ROUND, yv[:, 2 if is_ic else 1]).astype(np.int32), X=X,
                 colnames=colnames, assign=assign, terms=tt, xlevels=x_levels(tt, mf), contrasts=ctr, mf=mf,
                 entry=yv[:, 2].astype(np.float64) if not is_ic and yv.shape[1] >= 3 else None,
                 time2=yv[:, 1].astype(np.float64) if is_ic else None,
                 strata=strata, strata_levels=strata_levels, strata_vars=strata_vars, cluster=cluster,
                 cluster_var=cluster_var, tt_cols=tt_cols, frailty=frailty, frailty_var=frailty_var)


def sx_new_strata(frame, newdata):
    """R's .sx_newstrata: 0-based stratum codes of new data; None for unstratified fits."""
    if frame.strata is None:
        return None
    if newdata is None:
        return frame.strata
    env = Env(newdata, specials=True, train=False)
    sv = [evaluate(parse_expression(v), env) for v in frame.strata_vars]
    g = (sv[0] if len(sv) == 1 else interaction(sv, sep=", ")).labels()
    pos = {lv: i for i, lv in enumerate(frame.strata_levels)}
    code = np.array([pos.get(x, -1) if x is not None else -1 for x in g], dtype=np.int32)
    if (code < 0).any():
        bad = list(dict.fromkeys("NA" if x is None else x for x, c in zip(g, code) if c < 0))
        raise FormulaError("newdata has strata that are not in the data: " + ", ".join(bad))
    return code


def sx_new_x(frame, newdata):
    """R's .sx_newX: (X, column names) of new data without the intercept; the fitted X for newdata = None."""
    if newdata is None:
        return frame.X, frame.colnames
    tt = delete_response(frame.terms)
    mf = model_frame(tt, newdata, specials=True, train=False, na_action="pass", xlev=frame.xlevels)
    X, colnames, _, _ = model_matrix(tt, mf, contrasts_arg=frame.contrasts)
    if tt.intercept:
        X, colnames = X[:, 1:], colnames[1:]
    return X, colnames


class Groups:
    """What R's .sx_groups returns: time, status, group (a Factor), entry."""

    def __init__(self, time, status, group, entry):
        self.time, self.status, self.group, self.entry = time, status, group, entry


def sx_groups(formula, data, what="this function", entry_ok=False):
    """R's .sx_groups: one grouping factor from the right-hand side of a formula such as Event(time, status) ~ arm."""
    f = parse_formula(formula)
    tt = terms_formula(f, data_names=Env(data).names)
    mf = model_frame(tt, data, specials=False, train=True)
    y = mf.columns[0] if mf.columns else None
    if isinstance(y, Interval):
        raise FormulaError(f"{what} needs exact or right-censored times; for interval-censored data (Interval()) use turnbull()")
    if not isinstance(y, Event):
        raise FormulaError("the left-hand side of the formula must be Event(time, status)")
    if not entry_ok:
        _no_entry(y, what)
    k = len(mf.columns)
    if k > 2:
        g = interaction(mf.columns[1:], drop=True, sep=", ")
    elif k == 2:
        g = as_factor(mf.columns[1])
    else:
        g = Factor(np.zeros(mf.nrow, dtype=np.int32), ["All patients"])
    g = as_factor(g)
    if len(set(int(c) for c in g.codes if c >= 0)) < len(g.levels):
        g = droplevels(g)
    yv = y.values
    return Groups(yv[:, 0].astype(np.float64), _ew.ew(_ew.ROUND, yv[:, 1]).astype(np.int32), g,
                  yv[:, 2].astype(np.float64) if yv.shape[1] >= 3 else None)
