"""Models of the cumulative incidence in the generator: the joint and the constrained model of directcif() (r/R/simulate.R, .sim_surv_cif). Natural parameters are
taken to the estimation scale of directcif(); every draw and every number comes from the core."""
import math

import numpy as np

from . import _ew
from ._design import increasing
from ._errors import InvalidInputError, check
from ._lib import lib
from ._sim_run import Out, latent, outcome, same_levels
from ._sim_spec import (Draw, Mat, Pack, Population, aligned, design, empty, ew, finite, formula_columns, join, listed, matrix, number, offset_column, one_sided, population_rows, row_text, scale_of,
                        show_times, spec, stop, tied, truth_grid, truth_rows, unknown)
from .directcif import BASES, CONDS, parse_link
from .results import RList

NATURAL = {"gompertz": ("rho", "tau"), "gompertz3": ("rho", "tau", "zeta"), "weibull": ("lambda", "kappa"), "mix_weibull": ("p", "lambda", "kappa"), "mix_loglogistic": ("p", "lambda", "kappa"),
           "mix_lognormal": ("p", "mu", "sigma"), "logistic3": ("b", "c", "p"), "spline": ()}
KIND = {"tau": "log", "lambda": "log", "kappa": "log", "sigma": "log", "b": "log", "p": "logit"}
BASELINES, CONDITIONAL = list(BASES), list(CONDS)
KNOWN = ("scale", "baseline", "link", "formula", "coef", "theta", "knots", "rho", "tau", "zeta", "lambda", "kappa", "p", "mu", "sigma", "b", "c", "tvc", "offset")


def baseline(sp, what):
    """The name of the baseline, its parameters on the estimation scale and its knots."""
    b = sp.get("baseline", "gompertz")
    if not isinstance(b, str) or b not in BASELINES:
        stop(f"{what}: 'baseline' must be one of {listed(BASELINES)}")
    allowed = NATURAL[b]
    if sp.get("theta") is not None:
        if any(k in sp for k in allowed):
            stop(f"{what}: give either 'theta' (estimation scale) or the natural parameters, not both")
        theta, knots = finite(sp["theta"]), np.empty(0)
        if theta is None:
            stop(f"{what}: 'theta' must be finite numbers")
        if b == "spline":
            knots = finite(sp.get("knots"))
            if knots is None or len(knots) < 3 or not increasing(knots):
                stop(f"{what}: the spline baseline needs 'knots' (log-time, increasing, boundary knots first and last, at least three)")
        need = len(knots) if b == "spline" else len(allowed)
        if len(theta) != need:
            stop(f"{what}: the {b} baseline needs {need} value(s) in 'theta'")
        return b, theta, knots
    if b == "spline":
        stop(f"{what}: the spline baseline is given through 'theta' and 'knots'")
    bad = [k for k in KNOWN[7:17] if k in sp and k not in allowed]
    if bad:
        stop(f"{what}: '{bad[0]}' does not belong to the {b} baseline")
    return b, np.array([parameter(sp, k, KIND.get(k), what, f"the {b} baseline") for k in allowed]), np.empty(0)


def link_value(link, what):
    if link == "GOR":
        stop(f"{what}: the link \"GOR\" needs its value for generation: give a number (alpha >= 0; 0 is PH, 1 is PO)")
    try:
        return parse_link(link)[1]
    except InvalidInputError as e:
        stop(f"{what}: {e}")


def parameter(sp, k, kind, what, holder):
    if sp.get(k) is None:
        stop(f"{what}: {holder} needs '{k}'")
    v = number(sp[k])
    if kind == "logit" and (v is None or not 0 < v < 1):
        stop(f"{what}: '{k}' (the plateau) must be one number in (0, 1)")
    if v is None or kind == "log" and v <= 0:
        stop(f"{what}: '{k}' must be one {'positive' if kind == 'log' else 'finite'} number")
    return v if kind is None else ew(_ew.LOG if kind == "log" else _ew.LOGIT, v)


def spline_effects(tvc, data, n, M, what):
    """tvc = dict(formula=, coef=): the covariates act on the M - 1 spline coefficients; the coefficients go to the core one spline coefficient after the other."""
    what = f"{what}: 'tvc'"
    if not isinstance(tvc, dict) or set(tvc) - {"formula", "coef"} or tvc.get("formula") is None:
        stop(f"{what} must be a dict with the elements formula and coef")
    if one_sided(tvc["formula"]) is None:
        stop(f"{what}: 'formula' must be one-sided, for example \"~ x1\"")
    if data is None:
        stop(f"{what} needs data or covariates")
    X, J, cf = design(tvc["formula"], data, n, what), M - 1, tvc.get("coef")
    if not X.p:
        stop(f"{what}: the formula has no covariate")
    B, v = matrix(cf), finite(cf)
    if B is None and v is not None and X.p == 1:
        B = v.reshape(1, -1)
    if B is None or B.shape != (X.p, J):
        stop(f"{what}: 'coef' needs one finite value per covariate column ({listed(X.names)}) and spline coefficient gamma1, ..., gamma{J}: a {X.p} x {J} matrix")
    return X, B.T.reshape(-1)


def run_incidence(a, n, causes, lab, data, censoring, cx, u1, settings, clusters):
    scales, K, tau = [scale_of(c) for c in causes], len(causes), a.tau
    constrained = "cif_conditional" in scales
    if constrained:
        if scales != ["cif", "cif_conditional"]:
            stop("the constrained model is given as two causes: the first with scale = \"cif\" (cause of interest) and the second with scale = \"cif_conditional\" (the competing cause, a time "
                 "distribution 'cond' that carries the remaining mass)")
    elif any(s != "cif" for s in scales):
        stop("scale = \"cif\" is given to every cause of a joint model of the cumulative incidence (no other scale can be mixed with it)")
    same = lambda f: None if f is None else "".join(f.split()) if isinstance(f, str) else f
    if not constrained:
        for name, c in zip(lab[1:], causes[1:]):
            if same(c.get("formula")) != same(causes[0].get("formula")):
                stop(f"every cause of a joint model of the cumulative incidence has the same 'formula' (as in directcif(): the covariates are common, the coefficients differ by cause); cause "
                     f"'{name}' differs")
    bases, alpha, coef, effects, X = [], [], [], [], None
    modelled = causes[:1] if constrained else causes
    for name, sp in zip(lab, modelled):
        what = f"cause '{name}'"
        unknown(sp, KNOWN, what, "with scale = \"cif\" the elements are")
        bases.append(baseline(sp, what))
        alpha.append(link_value(sp.get("link", "PH"), what))
        M, b = formula_columns(sp.get("formula"), data, n, what, sp.get("coef"), element="offset")
        X = M if X is None else X
        coef.append(b)
        if sp.get("tvc") is not None:
            if constrained:
                stop(f"{what}: 'tvc' is a time-varying effect of a spline baseline of the joint model; the constrained model has none")
            if bases[-1][0] != "spline":
                stop(f"{what}: 'tvc' needs baseline = \"spline\": the time-varying effect is the interaction of a covariate with the spline of log time, as in directcif(tvc=...)")
        effects.append(None if sp.get("tvc") is None else spline_effects(sp["tvc"], data, n, len(bases[-1][2]), what))
    # an offset is one more column of the common design, with the coefficient one in its cause and zero in the others
    known = [k for k, c in enumerate(modelled) if c.get("offset") is not None]
    offsets = lambda d, nr, where: [offset_column(causes[k]["offset"], d, nr, f"cause '{lab[k]}'{where}") for k in known]
    plain, wnames, vnames = X.names, None, None
    if known:
        X = join([X, *offsets(data, n, "")])
        coef = [np.concatenate([b, np.array([float(j == k) for j in known])]) for k, b in enumerate(coef)]
    theta = [np.concatenate([bl[1], b, *([] if e is None else [e[1]])]) for bl, b, e in zip(bases, coef, effects)]
    spline = not constrained and any(b[0] == "spline" for b in bases)                    # through sc_sim_dcif_tvc: time-varying effects, a finite horizon for several causes
    horizon = spline and K > 1
    if horizon and not math.isfinite(tau):
        stop("several causes with a spline baseline: every incidence of a spline model tends to 1, so the data are drawn up to a finite study end; give tau (the sum of the incidences at tau must not "
             "exceed 1)")
    V, use, label = spline_pack(bases, effects, n)
    W, U, family, second = empty(n), empty(n), 0, causes[1] if constrained else {}
    if constrained:
        what, cond = f"cause '{lab[1]}'", second.get("cond")
        if not isinstance(cond, str) or cond not in CONDITIONAL:
            stop(f"{what}: 'cond' (the time distribution of the competing cause) must be one of {listed(CONDITIONAL)}")
        family = CONDITIONAL.index(cond)
        natural = {"logistic": (("rate", "log"), ("centre", None)), "lognormal": (("mu", None), ("sigma", "log"))}.get(cond, (("lambda", "log"), ("kappa", "log")))
        unknown(second, ("scale", "cond", *(k for k, _ in natural), "timing_formula", "timing_coef", "shape_formula", "shape_coef"), what, f"for cond = \"{cond}\" the elements are")
        own = [parameter(second, k, kind, what, f"cond = \"{cond}\"") for k, kind in natural]
        W, bw = formula_columns(second.get("timing_formula"), data, n, what, second.get("timing_coef"), "timing_")
        U, bv = formula_columns(second.get("shape_formula"), data, n, what, second.get("shape_coef"), "shape_")
        theta += [np.array(own), bw, bv]
        if bases[0][0] in ("weibull", "spline"):
            stop(f"cause '{lab[0]}': the constrained model needs a baseline with a plateau (not \"weibull\" or \"spline\")")
    model = None if censoring is None else spec(censoring, data, n, "the censoring model")
    theta, knots = np.concatenate(theta), np.concatenate([b[2] for b in bases])
    whole32 = lambda v: np.array(v, dtype=np.int32)
    links, codes = (whole32([0] * len(bases)), np.array(alpha, dtype=np.float64)), whole32([BASELINES.index(b[0]) for b in bases])
    nk, knots = whole32([len(b[2]) for b in bases]), knots if len(knots) else np.zeros(1)

    def refuse(rc, bad, at, where):
        if rc != -3 and bad <= 0:
            return
        r = int(bad) - 1
        shown = row_text(at, r)
        text = f"the specification is not a probability model: for the covariate values of row {r}{where}{shown}"
        if rc == -3:
            stop(f"{text} the spline log u(t) does not increase with time, so the cumulative incidence would decrease; change 'theta' or the coefficients of 'tvc'")
        stop(text + (" the incidences of the causes at tau add up to more than 1; shorten tau or lower the spline coefficients" if horizon else
                     " the plateaus F_k(inf) of the causes add up to more than 1; lower the plateau (or the coefficients) or use directcif(estimation=\"constrained\") data, which spends the "
                     "remaining mass on the competing cause"))

    def head(N, X, W, U, V):
        x = np.ascontiguousarray(X.values)
        if spline:
            return N, X.p, K, *links, codes, nk, knots, theta, x, V.shape[1], np.ascontiguousarray(V), use
        return N, X.p, K, int(constrained), family, W.p, U.p, *links, codes, nk, knots, theta, x, np.ascontiguousarray(W.values), np.ascontiguousarray(U.values)

    o, bad = Draw(n), np.zeros(1, dtype=np.int32)
    if model is None:
        tail = 0, 0, 0, 0, 0, np.zeros(1), np.zeros(1), np.empty(0)
    else:
        pk = Pack([model])
        tail = 1, model.p, int(pk.dist[0]), int(pk.aft[0]), len(model.knots), pk.knots, model.theta, model.X.values
    rc = getattr(lib, "sc_sim_dcif_tvc" if spline else "sc_sim_dcif")(*head(n, X, W, U, V), *tail, tau, a.seed, u1, *o.args(), bad)
    refuse(rc, bad[0], data, " of the data")
    check(rc, "simulation of survival data")
    o.censor(cx)
    if a.round is not None:
        o.time = tied(o.time, a.round, tau)
    d, truth = outcome(o.time, o.cause, data, clusters), RList()
    if a.truth:
        if horizon and any(v is not None and np.max(np.asarray(v, dtype=np.float64), initial=0) > tau for v in (a.tmax, a.times)):
            stop("several causes with a spline baseline: the model is defined up to tau, so times and tmax must not exceed it")
        times, tmax = truth_grid(a.times, a.tmax, tau, o.tlat)
        at = truth_rows(a.truth_at, data, a.every)
        nx, m, rows = at.nrow, len(times), same_levels(at, data)

        def cols(f, names, what):
            return empty(nx) if f is None else aligned(at, names, what, design(f, rows, nx, f"{what} (in truth_at)"))
        Xt = cols(modelled[0].get("formula"), plain, "the model")
        Xt = join([Xt, *offsets(rows, nx, " (in truth_at)")]) if known else Xt
        Wt, Ut, Vt = cols(second.get("timing_formula"), W.names, "'timing_formula'"), cols(second.get("shape_formula"), U.names, "'shape_formula'"), np.empty((nx, 0))
        if spline:
            again = [None if c.get("tvc") is None else spline_effects(c["tvc"], rows, nx, len(b[2]), f"cause '{name}'") for c, b, name in zip(causes, bases, lab)]
            Vt, _, label_t = spline_pack(bases, again, nx)
            if label_t != label:
                stop("truth_at does not give the covariate columns of 'tvc' (a factor level may be missing)")
        end = 0.0 if a.every else tau if math.isfinite(tau) else tmax
        cif, plateau, surv, rmst = np.empty(nx * m * K), np.empty(nx * K), np.empty(nx * m), np.empty(nx)
        routine = "sc_sim_dcif_tvc_truth" if spline else "sc_sim_dcif_truth"
        last = (tau,) if spline else ()
        rc = getattr(lib, routine)(*head(nx, Xt, Wt, Ut, Vt), *last, m, times, end, cif, plateau, surv, rmst, bad)
        refuse(rc, bad[0], at, " of truth_at")
        check(rc, "truth of the simulated data")
        truth = RList(times=times, at=at, cif=cif.reshape(nx, m, K), plateau=np.full((nx, K), np.nan) if horizon else plateau.reshape(nx, K), survival=surv.reshape(nx, m), rmst=rmst,
                      tau_rmst=end)
        i = population_rows(d, at, False)
        if i is not None:
            t = times[show_times(m)]
            pick = lambda M: Mat(M.names, M.values[i])
            truth["population"] = Population(routine, len(i), K, t, (*head(len(i), pick(X), pick(W), pick(U), V[i]), *last, len(t), t, 0.0), before=1, after=1)
    truth["latent"] = latent(o, None, lab)
    tt = [f"{v} x spline of log t" + (f" (cause '{name}')" if K > 1 else "") for name, e in zip(lab, label) for v in e or ()]
    return Out(d, truth, settings(tt=tt or None, baselines=[b[0] for b in bases], plateau=None, cif_model="constrained" if constrained else "joint"))


def spline_pack(bases, effects, n):
    """The covariates of the time-varying effects of all causes side by side, and the flags (parameter of the baseline x column) that the core reads."""
    size = [len(b[2]) if b[0] == "spline" else len(b[1]) for b in bases]
    q = [0 if e is None else e[0].p for e in effects]
    use, r, c = np.zeros((sum(size), sum(q)), dtype=np.int32), 0, 0
    for s, k in zip(size, q):
        use[r + 1:r + s, c:c + k] = 1
        r, c = r + s, c + k
    return np.hstack([np.empty((n, 0)), *(e[0].values for e in effects if e is not None)]), use, [None if e is None else e[0].names for e in effects]

