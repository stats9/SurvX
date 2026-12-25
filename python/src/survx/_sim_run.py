"""The generator of sim_surv() on the scales of a hazard: the order of the steps, the truth of the generating model, targets, strata, delayed entry, clusters,
frailty, cure and interval censoring (r/R/simulate.R). Layout only; every draw and every number comes from the core."""
import math

import numpy as np

from . import _core, _ew
from ._errors import InvalidTypeError, check, warn
from ._lib import lib
from ._rvalues import Char, Factor, as_factor
from ._sim_base import check_end, convert, functions_of_time, origin_text
from ._sim_spec import (AFT_DEFAULT, INF, LOG_FRAILTY, Censoring, Draw, Mat, Pack, Population, TermPack, additive_check, aligned, all_columns, as_numbers, cause_list, censoring_groups,
                        censoring_times, columns, design, distinct, draw_covariates, empty, ew, expression, f7, finite, formula_vars, groups_of, has, is_discrete, is_fixed, is_informative, join,
                        listed, matrix, mechanism_spec, mechanisms, model_mechanism, multiplied, number, offset_column, one_sided, population_rows, reference_row, rounded, scale_of, scaled,
                        shape_terms, show_times, signif, spec, stop, takes_data, tied, time_effects, truth_grid, truth_rows, unknown, user_draws, vec, whole)
from .parametric import Baseline
from .results import Columns, NamedVector, RList

INCIDENCE = ("cif", "cif_conditional")
RESERVED = ("time", "status")


class Args:
    """The arguments of one call of the generator; ``but()`` gives a copy with changes, for the calls that the generator makes itself."""

    names = ("n", "causes", "data", "covariates", "cor", "censoring", "censoring_strata", "entry", "interval", "cluster", "frailty", "cure", "target", "tau", "round", "separable", "truth",
             "times", "tmax", "truth_at", "seed", "time_covariates", "truth_paths", "weights", "measure_times", "marker", "trial", "every")

    def __init__(self, **values):
        self.__dict__.update({k: None for k in self.names})
        self.tau, self.truth, self.truth_paths, self.every = INF, True, 100000, False
        self.__dict__.update(values)

    def but(self, **changes):
        return Args(**{**self.__dict__, **changes})

    def stream(self, k):
        return _core.stream(self.seed, k)


class Out:
    """The result while it is built: the data, the truth and the settings."""

    def __init__(self, data, truth, settings):
        self.data, self.truth, self.settings = data, truth, settings


def covariates_of(d):
    return d.without(("time", "status", "left", "right"))


def subjects(a):
    """n and the covariates of a call: drawn from their specifications, given as data, or none."""
    if a.covariates is not None:
        if a.data is not None:
            stop("give data or covariates, not both")
        if whole(a.n) is None:
            stop("covariates needs n (one positive whole number, at most 1e8)")
        data = draw_covariates(a.covariates, a.cor, whole(a.n), a.seed)
        return whole(a.n), data
    if a.cor is not None:
        stop("cor is the correlation of the drawn covariates: give covariates too")
    if a.data is not None:
        data = columns(a.data)
        if a.n is not None and number(a.n) != data.nrow:
            stop(f"n ({f7(a.n)}) and the number of rows of data ({data.nrow}) differ; give one of them")
        if not data.nrow:
            stop("data has no rows")
        return data.nrow, data
    if whole(a.n) is None:
        stop("give n (one positive whole number, at most 1e8) or data")
    return whole(a.n), None


def check_names(names, taken, why="the outcome of the simulated data"):
    bad = [k for k in names if k in taken]
    if bad:
        stop(f"the covariate name(s) {listed(bad, quote=True)} are used for {why}; rename them")


def same_levels(at, data):
    """The rows of truth_at with the levels of the data, so that a formula gives the same columns for them."""
    if data is None or at is data:
        return at
    out = dict(at)
    for k, v in at.items():
        w = data.get(k)
        if isinstance(w, (Factor, Char)):
            levels, text = as_factor(w).levels, as_factor(v)
            miss = [a for a in np.array(text.levels, dtype=object)[np.unique(text.codes)] if a not in levels]
            if miss:
                stop(f"truth_at: '{k}' has the value(s) {listed(miss)}, which do not occur in the data ({listed(levels)})")
            place = np.array([levels.index(a) if a in levels else -1 for a in text.levels], dtype=np.int32)
            out[k] = Factor(place[text.codes], levels, isinstance(w, Factor) and w.ordered, isinstance(w, Factor) and w.logical)
    return Columns(out, at.nrow)


# ---------------------------------------------------------------------------------------------- clusters and frailty
class Clusters:
    """The cluster of every subject: ``own`` when the generator made them (a column is added to the data)."""

    def __init__(self, code, own):
        self.code, self.own = code, own
        size = np.unique(code, return_counts=True)[1]
        self.size = {"n": len(size), "size_min": int(size.min()), "size_max": int(size.max())}


def cluster_dims(cluster):
    v = finite(cluster)
    if v is None or len(v) != 2 or any(whole(k) is None for k in v):
        stop("cluster must be two positive whole numbers: the number of clusters and the size of each")
    return int(v[0]), int(v[1])


def clusters_of(a, data, n):
    if a.cluster is None:
        return None
    if vec(a.cluster) is not None:
        many, size = cluster_dims(a.cluster)
        if data is not None and "cluster" in data:
            stop("the data already have a column named \"cluster\"; rename it or give cluster as a formula")
        return Clusters(np.arange(many * size) // size, True)
    if one_sided(a.cluster) is None:
        raise InvalidTypeError("cluster must be (number of clusters, size of each cluster) or a one-sided formula naming a column of the covariates, such as \"~ centre\"")
    if data is None:
        stop("cluster as a formula needs data or covariates that contain the cluster column")
    g = groups_of(a.cluster, data, "cluster")
    if g is None:
        stop("cluster must give one non-missing cluster per subject")
    return Clusters(g[1], False)


class Frailty:
    """The frailties: ``log`` has one column shared by the causes, or one per cause."""

    def __init__(self, given, clusters, n, K, seed):
        if not isinstance(given, dict):
            raise InvalidTypeError("frailty must be a dict: dict(dist=\"gamma\" or \"lognormal\", variance=..., level=\"cluster\" or \"subject\", shared_across_causes=True, cor=None, "
                                   "type=\"conditional\")")
        unknown(given, ("dist", "variance", "level", "shared_across_causes", "cor", "type"), "frailty")
        of = lambda k: f"frailty[\"{k}\"]"

        def word(k, default, *words):
            v = given.get(k)
            v = default if v is None else v
            if not isinstance(v, str) or v not in words:
                stop(f"{of(k)} must be \"{words[0]}\" or \"{words[1]}\"")
            return v

        self.type, self.dist = word("type", "conditional", "conditional", "marginal"), word("dist", "gamma", "gamma", "lognormal")
        self.variance = number(given.get("variance"))
        if self.variance is None or self.variance <= 0:
            stop(f"{of('variance')} must be one positive number (the variance of the frailty, whose mean is one)")
        self.level = word("level", "subject" if clusters is None else "cluster", "cluster", "subject")
        if self.level == "cluster" and clusters is None:
            stop("frailty at the level of the cluster needs cluster (number of clusters, size) or a formula; use level=\"subject\" for one frailty per subject")
        sh = given.get("shared_across_causes")
        if sh is not None and not isinstance(sh, (bool, np.bool_)):
            stop(f"{of('shared_across_causes')} must be True or False")
        self.shared, cor = sh is None or bool(sh) or K == 1, given.get("cor")
        if self.type == "marginal":
            if self.dist != "gamma":
                stop(f"{of('type')} = \"marginal\" (the marginal cumulative incidence is kept) is defined for the gamma cluster effect: use dist=\"gamma\"")
            if self.level != "cluster":
                stop(f"{of('type')} = \"marginal\" is a dependence within clusters: give cluster (with one subject per effect there is nothing to depend on)")
            if sh is not None or cor is not None:
                stop(f"{of('shared_across_causes')} and {of('cor')} are not used with type=\"marginal\": one cluster effect acts on the cumulative incidence of the first cause")
            self.shared = True
        m, self.cor = 1 if self.shared else K, None
        if cor is not None:
            if self.shared:
                stop(f"{of('cor')} is the correlation between the frailties of different causes: it needs shared_across_causes=False and more than one cause")
            r, M = number(cor), matrix(cor)
            if r is not None and -1 < r < 1:
                self.cor = np.full((K, K), r)
                np.fill_diagonal(self.cor, 1.0)
            elif M is not None and M.shape == (K, K):
                self.cor = M
            else:
                stop(f"{of('cor')} must be a number in (-1, 1) or a {K} x {K} correlation matrix")
        units = clusters.size["n"] if self.level == "cluster" else n
        out = np.empty(units * m)
        rc = lib.sc_sim_frailty(units, m, int(self.dist == "lognormal"), self.variance, self.cor, seed, out)
        if rc == -2:
            stop(f"the frailty specification was refused: {of('cor')} must be a symmetric positive definite correlation matrix with unit diagonal")
        check(rc, "draw of frailties")
        out = out.reshape(units, m)
        self.log = out[clusters.code] if self.level == "cluster" else out

    def of(self, k):
        return self.log[:, 0 if self.shared else k]

    @property
    def conditional(self):
        return self.type == "conditional"

    def text(self):
        return RList(dist=self.dist, variance=self.variance, level=self.level, shared=self.shared, cor=self.cor, type=self.type)


# ---------------------------------------------------------------------------------------------- cure
class Cure:
    """A cure model: the cured fraction and its covariates."""

    def __init__(self, given, causes, data, n):
        if not isinstance(given, dict):
            raise InvalidTypeError("cure must be a dict: dict(type=\"mixture\" or \"nonmixture\", fraction=..., formula=..., coef=...)")
        unknown(given, ("type", "fraction", "formula", "coef"), "cure")
        self.type = "mixture" if given.get("type") is None else given["type"]
        if self.type not in ("mixture", "nonmixture"):
            stop("cure[\"type\"] must be \"mixture\" or \"nonmixture\"")
        f = number(given.get("fraction"))
        if f is None or not 0 < f < 1:
            stop("cure[\"fraction\"] must be one number in (0, 1): the cured fraction when every covariate of the cure formula is zero")
        if len(causes) != 1:
            stop(f"cure needs exactly one cause (the latency of the event of the uncured); {len(causes)} causes were given")
        if scaled(causes, *INCIDENCE, "subdistribution"):
            stop("cure is not offered with scale = \"cif\", \"cif_conditional\" or \"subdistribution\": the latency of a cure model is a hazard specification")
        s = spec({"baseline": "exponential", "rate": 1, "formula": given.get("formula"), "coef": given.get("coef")}, data, n, "cure")
        self.logit, self.Z, self.gamma, self.formula = ew(_ew.LOGIT, f), s.X, s.theta[1:], given.get("formula")

    def rows(self, at, nx):
        """The covariates of the cured fraction at the rows of the truth."""
        return empty(nx) if self.formula is None else aligned(at, self.Z.names, "the cure formula", design(self.formula, at, nx, "cure (in truth_at)"))


# ---------------------------------------------------------------------------------------------- the generator of hazards
REFUSED = {"tt": "tt: for some covariate values the cumulative hazard is infinite at every positive time: with g = \"log\" the hazard behaves like t to the power (shape - 1 + coef'z) near zero, "
                 "and this power must exceed -1"}


class Hazards:
    """The causes on the scale of a hazard, as the core generates from them and computes their truth: cause-specific hazards, with time-varying effects, with a
    cured fraction, or a subdistribution hazard of the first of two causes."""

    def __init__(self, causes, lab, data, n, frailty, cure):
        self.causes, self.lab, self.K, self.frailty, self.cure = causes, lab, len(causes), frailty, cure
        self.sub, self.tt = scaled(causes, "subdistribution"), has(causes, "tt")
        self.what = [f"cause '{a}'" for a in lab]
        if self.sub:
            self._subdistribution(data, n)
        else:
            self.specs = [spec(c, data, n, w, tt_ok=True, anc_ok=True, link_ok=cure is None) for c, w in zip(causes, self.what)]
            self.names = [s.X.names for s in self.specs]
            if frailty is not None:
                self.specs = [multiplied(s, frailty.of(k), w) for k, (s, w) in enumerate(zip(self.specs, self.what))]
            links = [s.link for s in self.specs]
            if self.tt and any(links):
                stop("tt of one cause is not offered together with scale = \"PO\" or \"additive\" of another")
            self.additive = 2 in links
        self.terms = TermPack([s.tt for s in self.specs], n) if self.tt else None
        self.X = join([*([self.first] if self.sub else []), *(s.full for s in self.specs)])
        self.pack = Pack(self.specs, self.pb if self.sub else 0)

    def _subdistribution(self, data, n):
        causes, what, self.additive = self.causes, self.what, False
        if self.K != 2 or scale_of(causes[0]) != "subdistribution" or scale_of(causes[1]) == "subdistribution":
            stop("scale = \"subdistribution\" is given to the first of exactly two causes (the cause of interest); the second is the competing cause, a cause-specific specification (more "
                 "competing causes are not offered with the subdistribution scale)")
        one = causes[0]
        self.p0 = number(one.get("plateau"))
        if self.p0 is None or not 0 < self.p0 < 1:
            stop(f"{what[0]}: 'plateau' (the limit of the baseline subdistribution, F_10(inf)) must be one number in (0, 1)")
        effect = spec({"baseline": "exponential", "rate": 1, "formula": one.get("formula"), "coef": one.get("coef"), "offset": one.get("offset")}, data, n, what[0])
        if one.get("anc") is not None:
            stop(f"{what[0]}: 'anc' is not offered for the baseline G of a subdistribution, which carries no covariates")
        if causes[1].get("tt") is not None:
            stop(f"{what[1]}: with scale = \"subdistribution\" the time-varying effect 'tt' belongs to the first cause (its subdistribution hazard); the second cause is a time distribution")
        base = {k: v for k, v in one.items() if k not in ("scale", "plateau", "formula", "coef", "tt", "offset")}
        if not base:
            stop(f"{what[0]}: give the baseline G of the subdistribution (a proper distribution, for example baseline = \"weibull\", rate = 1, shape = 1), without covariates")
        self.specs = [spec(base, data, n, f"{what[0]} (baseline of the subdistribution)"), spec(causes[1], data, n, what[1], anc_ok=True)]
        self.names = [effect.X.names, self.specs[1].X.names]
        if self.frailty is not None:
            effect.with_column("frailty", self.frailty.of(0))
            multiplied(self.specs[1], self.frailty.of(1), what[1])
        self.first, self.pb, self.beta = effect.X, effect.p, effect.theta[1:] if effect.p else np.zeros(1)
        if one.get("tt") is not None:
            self.specs[0].tt = time_effects(one["tt"], data, n, what[0])

    def draw(self, n, tau, seed, u1, censoring):
        """The latent and observed times. censoring: the parametric model drawn together with the events, or None."""
        o, X, p = Draw(n), self.X, self.pack
        if self.additive:
            additive_check(p, X, self.lab, "of the data")
        if self.tt and self.sub:
            rc = lib.sc_sim_sd_tt(n, X.p, 0, self.pb, self.beta, self.p0, *p.args(), X.values, *self.terms.args(cause=False), tau, seed, u1, *o.args())
        elif self.tt:
            rc = lib.sc_sim_tt(n, self.K, X.p, *p.args(), X.values, *self.terms.args(), tau, seed, *o.args())
        elif self.cure is not None:
            c = self.cure
            rc = lib.sc_sim_cure(n, int(c.type == "mixture"), X.p, c.Z.p, *p.args(), X.values, c.Z.values, c.logit, np.ascontiguousarray(c.gamma), tau, seed, *o.args())
        else:
            if censoring is not None:
                X = join([X, censoring.X])
                p = Pack([*self.specs, censoring], self.pb if self.sub else 0)
            if self.sub:
                rc = lib.sc_sim_sd(n, int(censoring is not None), X.p, 0, self.pb, self.beta, self.p0, *p.args(), X.values, tau, seed, u1, *o.args())
            else:
                rc = lib.sc_sim_cs(n, self.K, int(censoring is not None), X.p, *p.args(), X.values, tau, seed, *o.args())
        self.refused(rc)
        check(rc, "simulation of survival data")
        return o

    def refused(self, rc):
        if self.sub and rc == -2:
            stop(f"the specification of the subdistribution was refused: the baseline G of cause '{self.lab[0]}' must be a proper distribution without covariates (its cumulative hazard has to grow "
                 "without bound: a Gompertz baseline with a negative shape is not allowed), 'plateau' must be in (0, 1) and the covariate values and parameters must be finite")
        if self.tt and rc == -3:
            stop(REFUSED["tt"])

    # ---- the truth
    def rows(self, at):
        """The design matrix, the covariates of the time-varying effects and those of the cured fraction at the rows of the truth."""
        nx, parts = at.nrow, []
        for k, c in enumerate(self.causes):
            what = f"{self.what[k]} (in truth_at)"
            m = empty(nx) if c.get("formula") is None else design(c["formula"], at, nx, what)
            off = offset_column(c.get("offset"), at, nx, what)
            m = aligned(at, self.names[k], self.what[k], m if off is None else join([m, off]))
            parts.append(m)
            if self.frailty is not None:                     # the truth is conditional on a frailty of one
                parts.append(Mat(["frailty"], np.zeros((nx, 1))))
            s = self.specs[k]
            if s.A is not None and not (self.sub and k == 0):
                parts.append(shape_terms(c["anc"], at, nx, Baseline(c.get("baseline") or "weibull", "AFT" if s.aft else "PH", s.knots), what))
        W = None
        if self.tt:
            terms = TermPack([None if c.get("tt") is None else time_effects(c["tt"], at, nx, w) for c, w in zip(self.causes, self.what)], nx)
            if terms.label != self.terms.label:
                stop("truth_at does not give the covariate columns of 'tt' (a factor level may be missing)")
            W = terms.W
        return join(parts), W, None if self.cure is None else self.cure.rows(at, nx)

    def truth_call(self, X, W, Z, times, tmax, tau):
        """The routine of the core for the truth and its arguments."""
        N, m, p, x = X.n, len(times), self.pack, np.ascontiguousarray(X.values)
        if self.cure is not None:
            c = self.cure
            return "sc_sim_cure_truth", (N, int(c.type == "mixture"), X.p, c.Z.p, *p.args(), x, np.ascontiguousarray(Z.values), c.logit, np.ascontiguousarray(c.gamma), m, times, tau)
        if self.sub:
            head = (N, X.p, 0, self.pb, self.beta, self.p0, *p.args(), x)
            return ("sc_sim_sd_tt_truth", (*head, *self.terms.args(cause=False, W=W), m, times, tau)) if self.tt else ("sc_sim_sd_truth", (*head, m, times, tau))
        head = (N, self.K, X.p, *p.args(), x)
        return ("sc_sim_tt_truth", (*head, *self.terms.args(W=W), m, times, tau)) if self.tt else ("sc_sim_cs_truth", (*head, m, times, tmax, tau))

    def truth(self, a, data, d, at, o, tau):
        """The cumulative incidence, survival and restricted mean at the rows of the truth."""
        times, tmax = truth_grid(a.times, a.tmax, tau, o.tlat)
        X, W, Z = self.rows(same_levels(at, data))
        if self.additive:
            additive_check(self.pack, X, self.lab, "of truth_at")
        nx, m, end = at.nrow, len(times), 0.0 if a.every else tau if math.isfinite(tau) else tmax                         # every row: the true risks only
        routine, args = self.truth_call(X, W, Z, times, tmax, end)
        surv, rmst, fraction = np.empty(nx * m), np.empty(nx), None
        cif = np.empty(nx if self.cure is not None else nx * m * self.K)
        rc = getattr(lib, routine)(*args, cif, surv, rmst)
        self.refused(rc)
        check(rc, "truth of the simulated data")
        if self.cure is not None:
            fraction, cif = cif, ew(_ew.COMPLEMENT, surv)
        out = RList(times=times, at=at, cif=np.asarray(cif).reshape(nx, m, self.K), survival=surv.reshape(nx, m), rmst=rmst, tau_rmst=end)
        if self.cure is not None:
            out["cure"] = RList(type=self.cure.type, fraction=fraction)
        rows = population_rows(d, at, self.frailty is not None)
        if rows is not None:
            t = times[show_times(m)]
            routine, args = self.truth_call(Mat(X.names, self.X.values[rows][:, :X.p]), None if W is None else self.terms.W[rows], None if Z is None else self.cure.Z.rows(rows), t,
                                            ew(_ew.MUL, tmax, 5), 0.0)              # panels of the quadrature of length tmax / 10
            out["population"] = Population(routine, len(rows), self.K, t, args, complement=self.cure is not None)
        return out


def latent(o, frailty, lab):
    out = {"event": o.tlat, "censoring": o.clat}
    if frailty is not None:
        z = ew(_ew.EXP, frailty.log)
        out.update({"frailty": z[:, 0]} if frailty.shared else {f"frailty_{a}": z[:, k] for k, a in enumerate(lab)})
    return Columns(out)


def outcome(time, status, data, clusters):
    """The data: the outcome, the cluster made by the generator, and the covariates."""
    return Columns({"time": time, "status": status.astype(np.int64), **({"cluster": clusters.code + 1.0} if clusters is not None and clusters.own else {}), **(data or {})}, len(time))


# ---------------------------------------------------------------------------------------------- one call
def run(a):
    """The data and the truth of one call, without the steps that come after the events (.sim_surv_run)."""
    if a.target is not None:
        return solve_target(a)
    if a.entry is not None:
        if a.cluster is not None or a.frailty is not None:
            stop("entry (delayed entry) is not offered with cluster or frailty: the subjects discarded because their event precedes their entry would change the frailty distribution of the "
                 "subjects that remain, so that the stated variance and the truth would no longer describe the data")
        return delayed_entry(a)
    if a.cluster is not None and vec(a.cluster) is not None:
        many, size = cluster_dims(a.cluster)
        if a.n is not None and number(a.n) != many * size:
            stop(f"n ({f7(a.n)}) differs from the number of subjects given by cluster ({many} clusters of {size} = {many * size}); give one of them")
        a = a.but(n=many * size)
    if a.round is not None:
        rounded(np.ones(1), a.round)
    causes, lab = cause_list(a.causes)
    K = len(causes)
    n, data = subjects(a)
    if a.covariates is not None and a.truth_at is None:
        a = a.but(truth_at=reference_row(a.covariates))
    if data is not None:
        check_names(data, RESERVED)
    clusters = clusters_of(a, data, n)
    incidence, sub, tt, discrete = scaled(causes, *INCIDENCE), scaled(causes, "subdistribution"), has(causes, "tt"), scaled(causes, "discrete")
    informative, frailty, u1 = is_informative(a.censoring), None, None
    if a.frailty is not None:
        frailty = Frailty(a.frailty, clusters, n, K, a.stream(2))
        if not frailty.conditional:
            if not incidence and not sub:
                stop("frailty[\"type\"] = \"marginal\" is offered with scale = \"subdistribution\", \"cif\" or \"cif_conditional\"; on cause-specific hazards the frailty multiplies the hazards "
                     "(type=\"conditional\")")
            u1 = np.empty(n)
            check(lib.sc_sim_cluster_uniform(n, frailty.variance, np.ascontiguousarray(frailty.log[:, 0]), a.stream(3), u1), "clustered draw")
        elif incidence:
            stop("frailty[\"type\"] = \"conditional\" multiplies a hazard and is not offered with scale = \"cif\" or \"cif_conditional\" (multiplied incidences of several causes need not add up to "
                 "at most 1); use type=\"marginal\", which keeps the cumulative incidence of the model")
    if informative:
        if frailty is None:
            stop("cens_informative() needs frailty: the censoring depends on the unobserved frailty shared with the event")
        if not frailty.conditional:
            stop("cens_informative() needs a frailty of type \"conditional\" (it multiplies the censoring hazard by the frailty of the event)")
        if not frailty.shared:
            stop("cens_informative() needs one frailty shared by the causes (shared_across_causes=True)")
    if tt and incidence:
        stop("'tt' is a time-varying effect on a hazard and is not offered with scale = \"cif\" or \"cif_conditional\"; use 'tvc' with a spline baseline (as directcif(tvc=...))")
    if tt and a.cure is not None:
        stop("'tt' is not offered with cure: the model of the package for the cured fraction (cure()) has no time-varying effect")
    cure = None
    if a.cure is not None:
        if has(causes, "offset", "anc"):
            stop("cure is not offered with 'offset' or 'anc': the model of the package for the cured fraction (cure()) accepts neither")
        if frailty is not None:
            stop("cure is not offered with frailty: the model of the package for the cured fraction (cure()) has no frailty, and the stated truth would no longer describe the data")
        cure = Cure(a.cure, causes, data, n)
    multiplies = frailty if frailty is not None and frailty.conditional else None                   # the frailty that multiplies hazards (and conditions the stored truth)
    seen = data
    if multiplies is not None and multiplies.shared:
        seen = Columns({**(data or {}), LOG_FRAILTY: multiplies.log[:, 0]}, n)
    # ---- censoring times that are drawn before the events
    censoring, tau, cx, kinds, in_time = a.censoring, a.tau, None, None, None
    if is_discrete(censoring):
        in_time, censoring = censoring, None
    mech = None
    if a.censoring_strata is not None:
        if censoring is None:
            stop("censoring_strata needs censoring: a dict with one entry (a mechanism, a list of mechanisms or None) per group")
        tau, cx, kinds = censoring_groups(censoring, a.censoring_strata, seen, n, a.seed, tau)
        censoring = None
    else:
        mech = mechanisms(censoring)
        if mech is not None:
            tau, cx, kinds = censoring_times(mech, seen, n, a.seed, tau)
            censoring = None
    if censoring is not None and (a.measure_times is not None or tt or cure is not None or discrete):           # these generators take censoring times
        cx, censoring = censoring_times([model_mechanism(censoring)], seen, n, a.seed, tau)[1], None
    a = a.but(tau=tau)
    settings = lambda **more: RList(causes=lab, K=K, n=n, covariates=None if a.covariates is None else list(a.covariates), ties=a.round is not None, censoring=censoring is not None or cx is not None
                                    or in_time is not None, mechanisms=kinds, tau=tau, seed=a.seed, subdistribution=sub, **more)
    if a.measure_times is not None:
        from ._sim_time import run_continuous
        return run_continuous(a, n, causes, lab, data, cx, multiplies if frailty is None else frailty, clusters, settings)
    if incidence:
        from ._sim_cif import run_incidence
        out = run_incidence(a, n, causes, lab, data, censoring, cx, u1, settings, clusters)
        if frailty is not None:
            out.truth["frailty"] = out.settings["frailty"] = frailty.text()
            out.truth["latent"]["frailty"] = ew(_ew.EXP, frailty.log[:, 0])
    elif discrete:
        from ._sim_time import run_discrete, run_histories
        if a.time_covariates is not None or in_time is not None:
            return run_histories(a, n, causes, lab, data, in_time, cx, settings)
        return run_discrete(a, n, causes, lab, data, cx, settings)
    else:
        h = Hazards(causes, lab, data, n, multiplies, cure)
        model = None if censoring is None else spec(censoring, data, n, "the censoring model")
        o = h.draw(n, tau, a.seed, u1, model).censor(cx)
        never = np.count_nonzero(np.isinf(o.time))
        if never and a.interval is None:
            stop(f"{never} subject(s) never fail (the all-cause hazard stays bounded, or they are cured) and are not censored: give tau or a censoring model")
        d = outcome(o.time if a.round is None else tied(o.time, a.round, tau), o.cause, data, clusters)
        truth = RList()
        if a.truth:
            truth = h.truth(a, data, d, truth_rows(a.truth_at, data, a.every), o, tau)
        truth["latent"] = latent(o, frailty, lab)
        effects = None if not tt else [t + (f" (cause '{b}')" if K > 1 else "") for t0, b in zip([*h.terms.label, None], lab) if t0 for t in t0]
        out = Out(d, truth, settings(tt=effects, baselines=[c.get("baseline") or "weibull" for c in causes], plateau=h.p0 if sub else None))
        if cure is not None:
            out.settings["cure"] = RList(type=cure.type, cured=int(np.count_nonzero(np.isinf(o.tlat))))
        if frailty is not None:
            out.truth["frailty"] = out.settings["frailty"] = frailty.text()
    if clusters is not None:
        out.settings["clusters"] = clusters.size
    return out


# ---------------------------------------------------------------------------------------------- baselines by stratum
def stratified(a):
    """A cause with 'strata' and 'by': every level is generated for all subjects from the same stream, and each subject keeps the draw of its own level, which are
    exactly the numbers of a generator with parameters that differ between the subjects (.sim_strata)."""
    causes, lab = cause_list(a.causes)
    given = [c for c in causes if c.get("strata") is not None or c.get("by") is not None]
    forms, by = [c.get("strata") for c in given], [c.get("by") for c in given]
    if any(one_sided(f) is None for f in forms) or len({f.replace(" ", "") for f in forms}) != 1:
        stop("every stratified cause needs the same one-sided formula 'strata', for example \"~ centre\"")
    ok = lambda b: isinstance(b, dict) and b and all(isinstance(v, dict) for v in b.values())
    if not all(map(ok, by)) or len({frozenset(map(str, b)) for b in by}) != 1:
        stop("'by' must be a dict with one dict of parameters per level of 'strata' (the same levels in every stratified cause)")
    levels = [str(k) for k in by[0]]

    def group(d):
        g = groups_of(forms[0], d, "'strata'")
        if g is None or any(k not in levels for k in g[0]):
            stop(f"'strata' has values without an element in 'by' ({listed(levels)})")
        return np.array([levels.index(k) for k in g[0]])[g[1]]

    def of_level(level, times):
        cz = {}
        for name, c in zip(lab, causes):
            parts = c.get("by")
            cz[name] = c if parts is None else {**{k: v for k, v in c.items() if k not in ("strata", "by")}, **{str(k): v for k, v in parts.items()}[level]}
        return run(a.but(causes=cz, times=times))

    out = of_level(levels[0], a.times)
    times = out.truth["times"] if a.truth and a.times is None else a.times
    g = group(out.data)
    if a.truth:
        if any(v not in out.truth["at"] for v in formula_vars(forms[0])):
            stop("truth_at must contain the variable of 'strata'")
        rows = group(out.truth["at"])
    for j, level in enumerate(levels[1:], 1):
        r = of_level(level, times)
        i = g == j
        for k in ("time", "status"):
            out.data[k][i] = r.data[k][i]
        for k, v in out.truth["latent"].items():
            v[i] = r.truth["latent"][k][i]
        if a.truth:
            for k in ("cif", "survival", "rmst", "plateau"):
                if out.truth.get(k) is not None:
                    out.truth[k][rows == j] = r.truth[k][rows == j]
    out.truth.pop("population", None)                        # not offered for baselines by stratum
    out.settings["strata"] = RList(formula=forms[0], levels=levels)
    return out


# ---------------------------------------------------------------------------------------------- targets
def scaled_level(sp, logm):
    """A cause (or censoring model) with its hazard multiplied by exp(logm)."""
    if logm == 0:
        return sp
    sp, m = dict(sp), ew(_ew.EXP, logm)
    if sp.get("theta") is not None:
        theta = np.array(sp["theta"], dtype=np.float64)
        theta[0] = ew(_ew.ADD, theta[0], logm)
        sp["theta"] = theta
    else:
        k = "rates" if sp.get("baseline") == "pwexp" else "rate"
        sp[k] = ew(_ew.MUL, sp[k], m)
    return sp


def scaled_censoring(m, k):
    """A censoring mechanism with its hazard multiplied by k (for the uniform mechanism, its length divided by k)."""
    if m.kind in ("exponential", "informative"):
        return Censoring(m.kind, **{**m.values(), "rate": ew(_ew.MUL, m.rate, k)})
    if m.kind == "weibull":
        return Censoring("weibull", shape=m.shape, scale=ew(_ew.MUL, m.scale, ew(_ew.POW, k, ew(_ew.DIV, -1, m.shape))))
    if m.kind == "uniform":
        return Censoring("uniform", min=m.min, max=ew(_ew.ADD, m.min, ew(_ew.DIV, ew(_ew.SUB, m.max, m.min), k)))
    return Censoring(m.kind, spec=scaled_level(m.spec, ew(_ew.LOG, k)))


def solve_target(a):
    """The censoring parameter and the levels of the causes that give the wanted proportions, solved by the core on a sample drawn by the generator itself, with
    the same random numbers in every iteration (.sim_target)."""
    target = a.target
    if not isinstance(target, dict) or not target or set(target) - {"censored", "events"}:
        raise InvalidTypeError("target must be a dict with the elements censored (the wanted censoring proportion) and/or events (the wanted shares of the causes)")
    wanted, shares = target.get("censored"), target.get("events")
    if wanted is not None:
        wanted = number(wanted)
        if wanted is None or not 0 < wanted < 1:
            stop("target[\"censored\"] must be one number in (0, 1)")
    if a.entry is not None:
        stop("target is not offered with entry (delayed entry): the proportions among the observed subjects depend on the truncation as well")
    if a.censoring_strata is not None:
        stop("target is not offered with censoring_strata: one proportion does not determine one censoring parameter per group")
    causes, lab = cause_list(a.causes)
    K = len(causes)
    if shares is not None:
        if K < 2:
            stop("target[\"events\"] gives the shares of several causes; there is one cause")
        names = [str(k) for k in shares] if isinstance(shares, dict) else shares.names if isinstance(shares, NamedVector) else None
        v = finite(list(shares.values()) if isinstance(shares, dict) else getattr(shares, "values", shares))
        if v is None or len(v) != K or (v <= 0).any():
            stop(f"target[\"events\"] needs one positive share per cause ({listed(lab)})")
        if names is not None:
            if set(names) != set(lab):
                stop(f"the names of target[\"events\"] ({listed(names)}) must be the causes ({listed(lab)})")
            v = v[[names.index(k) for k in lab]]
        shares = v
        for c, name in zip(causes, lab):
            sc = scale_of(c) or ("AFT" if c.get("baseline") in AFT_DEFAULT else "PH")
            if sc != "PH":
                stop(f"target[\"events\"] multiplies the cause-specific hazards and needs a proportional-hazards specification for every cause; cause '{name}' has scale = \"{sc}\"")
    elif wanted is None:
        stop("target needs 'censored' or 'events'")
    mech = mechanisms(a.censoring)
    mech = ([] if a.censoring is None else [Censoring("dependent", spec=a.censoring)]) if mech is None else list(mech)
    if not all(isinstance(m, Censoring) for m in mech):
        stop("target cannot be combined with a censoring function: its parameters cannot be solved")
    random = [j for j, m in enumerate(mech) if m.kind != "administrative"]
    if len(random) > 1:
        stop(f"target solves one random censoring mechanism; {len(random)} were given (administrative censoring may accompany it)")
    if not random and wanted is not None:
        mech.append(Censoring("exponential", rate=1.0))
        random = [len(mech) - 1]
    free = mech[random[0]] if random else None
    fixed = [m for m in mech if m is not free]
    # ---- the calibration sample, under the fixed censoring only
    N, seed, data, covariates, cor = 200000, a.stream(7777), a.data, a.covariates, a.cor
    if is_fixed(covariates):
        if whole(a.n) is None:
            stop("covariates needs n (one positive whole number, at most 1e8)")
        data, covariates, cor = draw_covariates(covariates, cor, whole(a.n), seed), None, None
    if data is not None:
        data = columns(data)
        if not data.nrow:
            stop("data has no rows")
        if data.nrow < N:
            data = data.take(np.tile(np.arange(data.nrow), (N - 1) // data.nrow + 1))
    frailty = {**a.frailty, "level": "subject"} if isinstance(a.frailty, dict) else a.frailty
    level, zero = np.zeros(K), np.zeros(1)
    for _ in range(30):
        cz = {b: scaled_level(c, m) for b, c, m in zip(lab, causes, level)}
        cal = simulate(Args(n=N if data is None else None, causes=cz, data=data, covariates=covariates, cor=cor, censoring=fixed or [Censoring("administrative", time=1e300)], frailty=frailty,
                            cure=a.cure, tau=a.tau, truth=False, seed=seed))
        d, m = cal.data, cal.data.nrow
        if "frailty" in cal.truth["latent"]:
            d[LOG_FRAILTY] = ew(_ew.LOG, cal.truth["latent"]["frailty"])
        kind, low, high, args, X = -1, 0.0, 0.0, (*(np.zeros(1, dtype=np.int32),) * 5, zero, zero), empty(m)
        if free is not None and free.kind == "uniform":
            kind, low, high = 1, free.min, free.max
        elif free is not None:
            s = mechanism_spec(free, d, m, f"censoring mechanism ({free.kind})")
            if s.aft:
                stop("target multiplies the censoring hazard and needs a proportional-hazards censoring specification (scale = \"PH\")")
            kind, args, X = 0, Pack([s]).args(), s.X
        factor, prob, step, least, most = np.empty(1), np.empty(K + 1), np.empty(K), np.empty(1), np.empty(1)
        rc = lib.sc_sim_calib(m, K, d["time"], d["status"].astype(np.int32), kind, X.p, *args, X.values, low, high, -1.0 if wanted is None else wanted, shares, factor, prob, step, least, most)
        if rc == 1:
            stop(f"target[\"censored\"] = {f7(wanted)} cannot be reached: with these causes, tau, administrative censoring and cure the censoring proportion lies between {f7(signif(least[0]))} and "
                 f"{f7(signif(most[0]))} (both excluded)")
        if rc == 2:
            stop("target[\"events\"] cannot be reached: a cause has no observed event under the given censoring and tau")
        check(rc, "calibration of the simulated data")
        if shares is None or (abs(step) < 0.002).all():
            break
        level = ew(_ew.ADD, level, step)
    else:
        stop("target[\"events\"] was not reached within 30 iterations; check that the shares are compatible with the causes")
    solved = free if free is None or wanted is None else scaled_censoring(free, float(factor[0]))
    causes = {b: scaled_level(c, m) for b, c, m in zip(lab, causes, level)}
    out = simulate(a.but(target=None, causes=causes, censoring=[*fixed, *([] if solved is None else [solved])] or None, interval=None, weights=None, marker=None, trial=None))
    out.settings["target"] = RList(censored=wanted, events=shares, population=prob, multipliers=None if shares is None else NamedVector(ew(_ew.EXP, level), lab),
                                   censoring=None if wanted is None else solved, causes=causes, draws=m)
    return out


# ---------------------------------------------------------------------------------------------- delayed entry
def entry_times(entry, covs, m, seed):
    if callable(entry) and not isinstance(entry, Censoring):
        v = vec(user_draws(entry, m, covs))
        if v is None or len(v) != m or not (v >= 0).all():
            stop(f"entry (function): it must return {m} non-negative entry times without missing values (one per subject)")
        return v
    if entry.kind == "administrative":
        stop("entry: cens_administrative() is a study end, not an entry time; use cens_uniform(), cens_exponential(), cens_weibull(), cens_dependent() or a function of n")
    return censoring_times([entry], covs, m, seed, INF)[1]


def delayed_entry(a):
    """Subjects whose event or censoring precedes their entry are discarded and replaced by new draws until n are observed. The subjects form one sequence that does
    not depend on n: blocks of 1000, 2000, 4000, ... (at most 10^6), each with its own seed, drawn only as far as needed (.sim_surv_entry)."""
    entry = a.entry
    if not isinstance(entry, Censoring) and not callable(entry):
        raise InvalidTypeError("entry must be a mechanism (cens_uniform(), cens_exponential(), cens_weibull(), cens_dependent()) or a function of n (or of n and data) that returns the entry times")
    if a.data is not None:
        stop("entry is not offered with data: discarding subjects whose event precedes their entry changes the covariate distribution of the rows, so the number of rows could no longer be kept; give "
             "the covariates to draw as covariates (the discarded subjects are then redrawn)")
    if a.covariates is None and a.cor is not None:
        stop("cor is the correlation of the drawn covariates: give covariates too")
    n = whole(a.n)
    if n is None:
        stop("entry needs n (one positive whole number of observed subjects, at most 1e8)")
    if is_fixed(a.covariates):
        stop("entry is not offered with sim_fixed() covariates: the subjects are redrawn, so a vector of fixed values has no meaning; use a function of n")
    if a.truth and isinstance(a.covariates, dict) and a.truth_at is None and reference_row(a.covariates) is None:
        stop("entry with a covariate given by a function: name the covariate rows of the truth in truth_at (or give truth=False)")
    more = lambda left, rate, k: ew(_ew.ADD, ew(_ew.CEILING, ew(_ew.MUL, ew(_ew.DIV, left, ew(_ew.PMAX, rate, 0.01)), k)), 10)
    plain = a.but(entry=None, interval=None, weights=None, marker=None, trial=None, separable=None, target=None)
    first, parts, size, b, before, seen_before = None, [], 1000, 1, 0, 0
    m = int(min(size, ew(_ew.ADD, ew(_ew.CEILING, ew(_ew.MUL, n, 1.25)), 10)))
    while True:
        r = simulate(plain.but(n=m, truth=a.truth and b == 1, seed=a.stream(1000 * b)))
        if b == 1:
            first = r
        d = r.data
        e = entry_times(entry, d.without(RESERVED), m, a.stream(1000 * b + 500))
        if a.round is not None and (e > 0).any():
            e = np.array(e)
            e[e > 0] = rounded(e[e > 0], a.round)
        keep = d["time"] > e
        parts[b - 1:] = [(d, e, r.truth["latent"], keep)]
        seen, got = seen_before + m, before + int(np.count_nonzero(keep))
        if got >= n:
            break
        rate = ew(_ew.DIV, got, seen)
        if seen >= 1000 and rate < 0.001:
            stop(f"entry: fewer than 0.1% of the subjects are observed ({got} of {seen}); the entry times are too late for the event and censoring times")
        if m < size:                                         # the same block, further
            m = int(min(size, ew(_ew.ADD, m, more(n - got, rate, 1.2))))
            continue
        if b >= 60:
            stop(f"entry: fewer than {n} subjects were observed after {seen} draws; the entry times are too late for the event and censoring times (lower the entry times or give tau and censoring "
                 "that allow follow-up)")
        seen_before, before, b, size = seen, got, b + 1, min(size * 2, 1000000)
        m = int(min(size, more(n - before, rate, 1.1)))
    observed = np.flatnonzero(np.concatenate([p[3] for p in parts]))[:n]
    drawn = int(observed[-1]) + 1                            # the unobserved before the n-th observed subject are the discarded ones
    bound = lambda i: Columns({k: glued([p[i][k] for p in parts], observed) for k in parts[0][i]}, n)
    out = first
    out.data = Columns({"entry": np.concatenate([p[1] for p in parts])[observed], **bound(0)}, n)
    out.truth["latent"] = bound(2)
    if a.truth and (out.truth.get("population") is not None or a.separable is not None):           # the population without the truncation: a separate sample
        end = out.truth["tau_rmst"]
        free = simulate(Args(n=20000, causes=a.causes, covariates=a.covariates, cor=a.cor, cure=a.cure, tau=end, separable=a.separable, times=out.truth["times"], tmax=end, truth_at=a.truth_at,
                             seed=a.stream(99000)))
        if out.truth.get("population") is not None:
            out.truth["population"] = free.truth.get("population")
        out.truth["separable"] = free.truth.get("separable")
    out.settings.update(n=n, seed=a.seed, entry=entry.kind if isinstance(entry, Censoring) else "function", generated=drawn, discarded=drawn - n)
    if out.settings.get("cure") is not None:
        out.settings["cure"]["cured"] = int(np.count_nonzero(np.isinf(out.truth["latent"]["event"])))
    return out


def glued(parts, rows):
    """The values of a column over the blocks, at some rows."""
    if isinstance(parts[0], Factor):
        levels = parts[0].levels
        codes = [p.codes if p.levels == levels else np.array([levels.index(k) for k in p.levels], dtype=np.int32)[p.codes] for p in parts] if all(set(p.levels) <= set(levels) for p in parts) else None
        if codes is None:
            levels = sorted({k for p in parts for k in p.levels})
            codes = [np.array([levels.index(k) for k in p.levels], dtype=np.int32)[p.codes] for p in parts]
        return Factor(np.concatenate(codes)[rows], levels, parts[0].ordered, parts[0].logical)
    if isinstance(parts[0], Char):
        return Char(np.concatenate([p.values for p in parts])[rows])
    return np.concatenate(parts)[rows]


# ---------------------------------------------------------------------------------------------- interval censoring and case weights
class Visits:
    """The examinations: scheduled times, the probability that one is missed and the standard deviation about the schedule."""

    def __init__(self, a):
        g = a.interval
        if not isinstance(g, dict) or not g:
            raise InvalidTypeError("interval must be a dict: dict(visits=..., miss=0, jitter=0)")
        unknown(g, ("visits", "miss", "jitter"), "interval")
        v = finite(g.get("visits"))
        if v is None or (v <= 0).any() or not (v[1:] > v[:-1]).all():
            stop("interval[\"visits\"] (the scheduled examination times) must be increasing positive numbers")
        self.visits, self.miss, self.jitter = v, number(0 if g.get("miss") is None else g["miss"]), number(0 if g.get("jitter") is None else g["jitter"])
        if self.miss is None or not 0 <= self.miss < 1:
            stop("interval[\"miss\"] (the probability that an examination is missed) must be one number in [0, 1)")
        if self.jitter is None or self.jitter < 0:
            stop("interval[\"jitter\"] (the standard deviation of the examination times about the schedule) must be one number, zero or more")
        if a.entry is not None:
            stop("interval is not offered with entry: Interval() outcomes carry no entry time, so no model of the package could allow for the truncation")
        if a.round is not None:
            stop("interval is not offered with round: the examination times already group the event times (choose them in interval[\"visits\"])")
        if a.target is not None:
            stop("target is not offered with interval: the proportions it solves are those of right-censored data, and the examinations change them")
        names = columns(a.data) if a.data is not None else a.covariates if isinstance(a.covariates, dict) else ()
        check_names(names, ("left", "right"), "the outcome of interval-censored data")

    def apply(self, out):
        d, lat, n = out.data, out.truth["latent"], out.data.nrow
        left, right, status, exams = np.empty(n), np.empty(n), np.empty(n, dtype=np.int32), np.empty(n, dtype=np.int32)
        check(lib.sc_sim_interval(n, len(self.visits), self.visits, self.miss, self.jitter, out.settings["tau"], lat["event"], lat["censoring"], d["status"].astype(np.int32),
                                  _core.stream(out.settings["seed"], 3), left, right, status, exams), "interval censoring of the simulated data")
        out.data = Columns({"left": left, "right": right, "status": status.astype(np.int64), **d.without(RESERVED)}, n)
        found, early, count = right < INF, ~(left > 0), lambda v: int(np.count_nonzero(v))
        out.settings["interval"] = RList(visits=self.visits, miss=self.miss, jitter=self.jitter, left_censored=count(found & early), between=count(found & ~early), right_censored=count(~found),
                                         uninformative=count(~found & early), examinations=_core.reduce(_core.MEAN, exams))


def add_weights(out, weights):
    """Case weights: a function of the covariates only, so that they do not change the model that generated the data."""
    d = out.data
    if not callable(weights) and one_sided(weights) is None:
        raise InvalidTypeError("weights must be a one-sided formula such as \"~ w\" or a function of the data")
    if "weight" in d:
        stop("the data already have a column named \"weight\"")
    x = covariates_of(d)
    w = weights(x) if callable(weights) else as_numbers(expression(weights, x, "weights"))
    w = vec(getattr(w, "values", w) if not isinstance(w, (np.ndarray, dict)) else w)
    if w is None or len(w) not in (1, d.nrow) or not np.isfinite(w).all() or (w <= 0).any():
        stop("weights must give one positive finite number per row")
    out.data = Columns({**d, "weight": np.resize(w, d.nrow)}, d.nrow)


# ---------------------------------------------------------------------------------------------- the whole call
def simulate(a):
    """The order of the steps of sim_surv()."""
    from . import _sim_more as more
    from ._sim_time import check_discrete, separable_request, separable_truth
    check_discrete(a)
    disc, in_time = isinstance(a.causes, (dict, list, tuple)) and any(isinstance(c, dict) and scale_of(c) == "discrete" for c in (a.causes.values() if isinstance(a.causes, dict) else a.causes)), \
        is_discrete(a.censoring)
    if in_time and not disc:
        stop("censoring with scale = \"discrete\" changes between the intervals of discrete time and needs scale = \"discrete\" for both causes")
    if a.measure_times is not None and (disc or a.time_covariates is None):
        stop("measure_times gives the measurement times of time_covariates with hazards in continuous time (in discrete time they are the 'breaks' of the causes)")
    if a.time_covariates is not None and not disc:
        if a.measure_times is None:
            stop("time_covariates with hazards in continuous time needs measure_times (the times at which the covariates are measured, starting at 0)")
        if any(v is not None for v in (a.separable, a.entry, a.interval, a.round, a.cure)):
            stop("time_covariates in continuous time is not offered with separable, entry, interval, round or cure")
    if (a.time_covariates is not None or in_time) and a.target is not None:
        stop("target solves a censoring rate and hazard levels in continuous time and is not offered with time_covariates or discrete censoring: set the intercepts")
    if in_time and a.censoring_strata is not None:
        stop("censoring_strata is not offered with censoring in discrete time: put the group into the 'formula' of censoring")
    paths = whole(a.truth_paths)
    if paths is None or not 1000 <= paths <= 1e7:
        stop("truth_paths (the number of covariate histories of the truth) must be a whole number from 1000 to 1e7")
    tau = vec(a.tau)
    if tau is None or len(tau) != 1 or not tau[0] > 0:
        stop("tau must be one positive number (inf for none)")
    a = a.but(truth_paths=paths, tau=float(tau[0]))
    if more.hazard_functions(a.causes):
        if any(getattr(a, k) is not None for k in ("censoring_strata", "entry", "interval", "cluster", "frailty", "cure", "target", "round", "separable", "time_covariates", "measure_times",
                                                   "weights", "marker", "trial")):
            stop("a hazard function h(t, x) is offered with data or covariates, censoring, tau and the truth only; for the other options state the effects by 'formula', 'coef' and 'tt' with a "
                 "baseline function of time")
        return more.run_functions(a)
    causes, lab = cause_list(a.causes)
    if scaled(causes, "PO", "additive") and (a.separable is not None or a.time_covariates is not None or isinstance(a.target, dict) and a.target.get("events") is not None):
        stop("scale = \"PO\" or \"additive\" is not offered with separable, time_covariates or target[\"events\"] (they act on proportional cause-specific hazards)")
    visits = None if a.interval is None else Visits(a)
    sep = None if a.separable is None else separable_request(a, causes, lab)
    causes, last = convert(causes, lab)                      # baselines from a table, a fitted model or a function become piecewise exponential
    known, text = functions_of_time(causes)
    last, by_stratum = min(last, known), has(causes, "strata", "by")
    if by_stratum and (any(v is not None for v in (a.entry, a.target, a.separable, a.time_covariates)) or disc):
        stop("a baseline by stratum ('strata' in a cause) is not offered with entry, target, separable, time_covariates or discrete time")
    a = a.but(causes=dict(zip(lab, causes)))
    marker = None if a.marker is None else more.Marker(a, last)
    trial = None if a.trial is None else more.TrialRun(a, disc)
    b = a if trial is None else trial.args(a)
    out = (stratified if by_stratum else run)(b)
    if sep is not None and out.truth.get("separable") is None:
        out.truth["separable"] = separable_truth(out, sep, a)
    if marker is not None:
        marker.apply(out, a)
    if trial is not None:
        trial.apply(out, a)
    if visits is not None:
        visits.apply(out)
    if a.weights is not None:
        add_weights(out, a.weights)
    if math.isfinite(last):
        check_end(out.settings["tau"] if trial is None else b.tau, out.truth.get("times"), last)
        out.settings["origin"] = [*origin_text(causes, lab), *text]
    out.settings["spec"] = a
    return out

