"""sim_describe(): the written description of the data-generating mechanism of a sim_surv() result (r/R/sim_describe.R).

Text only: no number of the description is computed here, except the seeds of the random streams, which come from the core. A component for which no sentence exists stops the
builder, so that no option is left out silently. Elements reported: Morris, White & Crowther (2019), Stat Med 38:2074-2102, sec. 3.2 (data-generating mechanisms) and sec. 4.1
(seeds and states of the random-number generator)."""
import ast
import datetime
import inspect
import math
import platform
import re
import textwrap

import numpy as np

from . import _core
from . import _format as fmt
from ._args import public
from ._errors import InvalidTypeError, SurvXError
from ._html import escape, html_table
from ._references import BIB
from ._result import Result
from ._rvalues import Char, Factor, as_factor
from ._settings import Record
from ._sim_print import censoring_text
from ._sim_spec import (Censoring, cause_list, cell, design, groups_of, is_discrete, is_informative, mechanisms, model_mechanism, scale_of, signif, stop, vec)
from .directcif import parse_link
from .references import _order
from .results import Columns, FitSummary, NamedVector, Table

SCALE = {"exponential": "PH", "weibull": "PH", "gompertz": "PH", "lognormal": "AFT", "loglogistic": "AFT", "gengamma": "AFT", "rp": "PH", "pwexp": "PH"}
KNOWN = {
    "baseline": "baseline family", "scale": "scale", "formula": "covariates", "coef": "coefficients", "rate": "rate", "shape": "shape", "location": "location", "Q": "Q",
    "theta": "parameter vector on the estimation scale of parsurv() (location, coefficients, shape parameters)", "knots": "knots (log time)", "cuts": "cut points", "rates": "rates of the intervals",
    "tt": "time-varying effects", "plateau": "plateau of the baseline subdistribution", "link": "link", "rho": "rho", "tau": "tau of the baseline", "zeta": "zeta", "lambda": "lambda",
    "kappa": "kappa", "p": "plateau p of the baseline", "mu": "mu", "sigma": "sigma", "b": "b", "c": "c", "tvc": "time-varying effects of the spline", "cond": "conditional time distribution",
    "centre": "centre", "offset": "offset (known term of the linear predictor)", "anc": "covariates on the shape parameters", "timing_formula": "covariates of the timing",
    "timing_coef": "coefficients of the timing", "shape_formula": "covariates of the shape", "shape_coef": "coefficients of the shape"}
ARGUMENTS = {"n", "causes", "data", "covariates", "cor", "censoring", "censoring_strata", "entry", "interval", "cluster", "frailty", "cure", "target", "tau", "round", "separable", "truth", "times", "tmax",
             "truth_at", "time_covariates", "truth_paths", "seed", "marker", "weights", "measure_times", "trial", "every"}


def none_for(what):
    raise SurvXError(f"sim_describe(): no description exists for {what}; please report this as a defect (nothing is left out silently)")


# ---------------------------------------------------------------------------------------------- values as text
def number_text(v):
    return f"{float(v):.15g}".replace("inf", "Inf")


def num(v):
    """Numbers as written in the call, to 15 significant digits."""
    return ", ".join(number_text(k) for k in np.atleast_1d(np.asarray(vec(v) if vec(v) is not None else v, dtype=np.float64)))


def source(f):
    """The code of a user function."""
    try:
        lines = textwrap.dedent(inspect.getsource(f)).strip()
    except (OSError, TypeError):
        return f"<function {getattr(f, '__qualname__', type(f).__name__)}>"
    if getattr(f, "__name__", "") != "<lambda>":
        return " ".join(lines.split())
    for text in (lines, lines.rstrip(","), f"({lines.rstrip(',')})", "{" + lines.rstrip(",") + "}", f"f({lines.rstrip(',')})"):
        try:
            found = [n for n in ast.walk(ast.parse(text)) if isinstance(n, ast.Lambda)]
        except SyntaxError:
            continue
        same = [n for n in found if eval(compile(ast.Expression(n), "", "eval"), {}).__code__.co_code == f.__code__.co_code]       # noqa: S307 - code of the user, compiled only to be compared
        if same or found:
            return ast.unparse((same or found)[0])
    return " ".join(lines.split())


def val(v):
    if callable(v) and not isinstance(v, (Char, Factor)):
        return source(v)
    if isinstance(v, str):
        return re.sub(r"^~\s+", "~", v.strip()) if v.strip().startswith("~") else v
    if isinstance(v, NamedVector):
        return ", ".join(f"{a} = {number_text(b)}" for a, b in zip(v.names, v.values))
    if isinstance(v, dict):
        return ", ".join(f"{a} = {number_text(b)}" for a, b in v.items())
    if isinstance(v, (bool, np.bool_)):
        return str(bool(v))
    a = np.asarray(v)
    if a.ndim == 2:
        return "matrix with rows (" + "), (".join(val(r) for r in a) + ")"
    return ", ".join(number_text(k) for k in np.atleast_1d(a)) if a.dtype.kind in "iuf" else ", ".join(map(str, np.atleast_1d(a)))


def cite(key, where=None, extension=False):
    if key not in BIB:
        none_for(f"the reference '{key}'")
    return [key], BIB[key][0] + (f", {where}" if where else "") + ("; extension of the source, checked by simulation" if extension else "")


def p(*text, src=None):
    return {"type": "p", "text": "".join(text), "src": src}


def step(*text, src=None):
    return {"type": "step", "text": "".join(text), "src": src}


def formula(plain, latex):
    return {"type": "math", "text": plain, "latex": latex, "src": None}


class Parameters:
    """The table of all parameters."""

    def __init__(self):
        self.rows = []

    def add(self, *row):
        self.rows.append(row)

    def table(self):
        return Table({k: np.array([r[i] for r in self.rows], dtype=object) for i, k in enumerate(("component", "element", "parameter", "value"))})


def coef_text(f, coef, data):
    """The columns of a one-sided formula in the generated data with their coefficients."""
    if f is None:
        return ""
    try:
        names = design(f, data, data.nrow, "description").names
    except SurvXError:
        return f"coefficients {val(coef)} of the columns of the design matrix of {val(f)} without its intercept"
    if not isinstance(coef, (dict, NamedVector)) and np.ndim(coef) == 2:
        return f"columns {', '.join(names)}; coefficients {val(coef)}"
    v = [coef[k] for k in names] if isinstance(coef, dict) else np.atleast_1d(vec(coef))
    return ", ".join(f"{a}: {number_text(b)}" for a, b in zip(names, v))


def with_theta(sp, data):
    """With 'theta' the coefficients of the formula are the values after the location."""
    if sp.get("theta") is None or sp.get("formula") is None or scale_of(sp) == "cif":
        return sp
    n = design(sp["formula"], data, data.nrow, "description").p
    return {**sp, "coef": np.asarray(vec(sp["theta"]))[1:1 + n]}


# ---------------------------------------------------------------------------------------------- families
def spline_formula():
    return [p("The spline s with knots k_min < k_1 < ... < k_m < k_max (first and last value: boundary knots) and coefficients gamma_0, ..., gamma_(m+1) is", src=cite("royston_parmar2002")),
            formula("s(y) = gamma_0 + gamma_1 y + sum_j gamma_(j+1) v_j(y), v_j(y) = (y - k_j)+^3 - w_j (y - k_min)+^3 - (1 - w_j) (y - k_max)+^3, w_j = (k_max - k_j) / (k_max - k_min), (a)+ = max(a, 0)",
                    r"s(y) = \gamma_0 + \gamma_1 y + \sum_j \gamma_{j+1} v_j(y), \quad v_j(y) = (y - k_j)_+^3 - w_j (y - k_{min})_+^3 - (1 - w_j)(y - k_{max})_+^3, \quad "
                    r"w_j = \frac{k_{max} - k_j}{k_{max} - k_{min}}")]


def rp_formula():
    return [*spline_formula(), p("In the parameter vector the first value is gamma_0, the next values are the coefficients beta of the covariates (if any) and the remaining ones are gamma_1, ...")]


def offset_and_shapes(c, label, data):
    """What offset and covariates on the shape parameters change in the formulas of an event type."""
    out, b = [], c.get("baseline") or "weibull"
    sc = c.get("scale") or SCALE.get(b)
    if c.get("offset") is not None:
        o = val(c["offset"]).removeprefix("~")
        out += [p(f"Event type {label} has an offset, a known term with coefficient one: in the formulas of this event type beta'x is replaced by eta(x) = beta'x + o(x), with o(x) = {o}."),
                formula(f"eta(x) = beta'x + o(x), o(x) = {o}", r"\eta(x) = \beta^\top x + o(x)")]
    if c.get("anc") is not None:
        out.append(p(f"Event type {label} has covariates on its shape parameter(s): for a subject with covariates z the parameter is replaced as follows (the replacement is additive on the estimation "
                     "scale of parsurv())."))
        for a, el in c["anc"].items():
            if b == "pwexp":
                j = a.replace("interval", "")
                f = f"rate_{j}(z) = rate_{j} exp(gamma'z)", f"r_{{{j}}}(z) = r_{{{j}}} e^{{\\gamma^\\top z}}"
            elif b == "rp":
                j = a.replace("gamma", "")
                f = f"gamma_{j}(z) = gamma_{j} + gamma'z", f"\\gamma_{{{j}}}(z) = \\gamma_{{{j}}} + \\delta^\\top z"
            elif a == "Q":
                f = "Q(z) = Q + gamma'z", r"Q(z) = Q + \gamma^\top z"
            elif b == "gompertz" and sc != "AFT":
                f = "shape(z) = shape + gamma'z", r"\mathrm{shape}(z) = \mathrm{shape} + \gamma^\top z"
            elif sc == "AFT":
                f = "sigma(z) = sigma exp(gamma'z), sigma the scale of log T (formula above)", r"\sigma(z) = \sigma e^{\gamma^\top z}"
            else:
                f = "shape(z) = shape exp(gamma'z)", r"\mathrm{shape}(z) = \mathrm{shape}\, e^{\gamma^\top z}"
            out += [p(f"Parameter '{a}': covariates and coefficients gamma are {coef_text(el.get('formula'), el.get('coef'), data)}."), formula(*f)]
    return out


def family(sp, what):
    """The parametric family of a cause or of a censoring model: its name, its scale and its formula."""
    b = sp.get("baseline") or "weibull"
    if b not in SCALE:
        none_for(f"{what} with baseline '{b}'")
    sc = SCALE[b] if sp.get("scale") in (None, "subdistribution") else sp["scale"]
    if sc in ("PO", "additive"):
        h0 = {"exponential": "H0(t) = rate t", "weibull": "H0(t) = rate t^shape", "gompertz": "H0(t) = rate (exp(shape t) - 1) / shape", "pwexp": "h0(t) = rate_j for t in the j-th interval between the cuts",
              "rp": "log H0(t) = s(log t), s a restricted cubic spline with the knots on the log-time scale"}[b]
        if sc == "PO":
            f = formula(f"(1 - S(t | x)) / S(t | x) = exp(beta'x) (exp(H0(t)) - 1), S = exp(-H), H the cumulative hazard of this event type; {h0}",
                        r"\{1 - S(t \mid x)\}/S(t \mid x) = e^{\beta^\top x} (e^{H_0(t)} - 1)")
        else:
            f = formula(f"h(t | x) = h0(t) + beta'x, h0 = dH0/dt; {h0}", r"h(t \mid x) = h_0(t) + \beta^\top x")
    elif b == "gengamma":
        f = formula("log T = mu + sigma W, mu = location + beta'x; with Q != 0, Q^-2 exp(Q W) has a gamma distribution with shape Q^-2 (Q = 0: log-normal)",
                    r"\log T = \mu + \sigma W,\quad \mu = \mathrm{location} + \beta^\top x,\quad Q^{-2} e^{QW} \sim \mathrm{Gamma}(Q^{-2}) \ (Q = 0: W \sim N(0,1))")
    elif b == "rp":
        f = formula("log H(t | x) = s(log t) + beta'x, s a restricted cubic spline with the knots on the log-time scale", r"\log H(t \mid x) = s(\log t) + \beta^\top x")
    elif b == "pwexp":
        f = formula("h(t | x) = rate_j exp(beta'x) for t in the j-th interval between the cuts", r"h(t \mid x) = r_j \exp(\beta^\top x), \quad t \in (c_{j-1}, c_j]")
    elif sc == "AFT":
        w = {"lognormal": "standard normal", "loglogistic": "standard logistic"}.get(b, "standard minimum extreme value")
        s, t = {"weibull": (", sigma = 1 / shape", r", \ \sigma = 1/\mathrm{shape}"), "exponential": (", sigma = 1", r", \ \sigma = 1")}.get(b, (", sigma = shape", r", \ \sigma = \mathrm{shape}"))
        f = formula(f"log T = mu + sigma W, mu = location + beta'x, W {w}{s}", r"\log T = \mu + \sigma W, \quad \mu = \mathrm{location} + \beta^\top x, \quad W \text{ " + w + "}" + t)
    else:
        f = {"exponential": formula("H(t | x) = rate exp(beta'x) t", r"H(t \mid x) = \mathrm{rate}\, e^{\beta^\top x}\, t"),
             "weibull": formula("H(t | x) = rate exp(beta'x) t^shape", r"H(t \mid x) = \mathrm{rate}\, e^{\beta^\top x}\, t^{\mathrm{shape}}"),
             "gompertz": formula("H(t | x) = rate exp(beta'x) (exp(shape t) - 1) / shape (shape = 0: rate exp(beta'x) t)",
                                 r"H(t \mid x) = \mathrm{rate}\, e^{\beta^\top x}\, (e^{\mathrm{shape}\, t} - 1)/\mathrm{shape}")}[b]
    return b, sc, f


def record(P, component, element, sp, data):
    """Every element of a specification goes to the parameter table; an element without a name stops."""
    bad = [k for k in sp if k not in KNOWN]
    if bad:
        none_for(f"the element(s) {', '.join(bad)} of {component} {element}")
    of = {"coef": "formula", "timing_coef": "timing_formula", "shape_coef": "shape_formula"}
    for k, v in sp.items():
        if v is None or k in ("tt", "tvc"):
            continue
        if k == "anc":
            v = "; ".join(f"{a}, covariates {val(e.get('formula'))}: {coef_text(e.get('formula'), e.get('coef'), data)}" for a, e in v.items())
        elif k in of:
            v = coef_text(sp.get(of[k]), v, data)
        P.add(component, element, "spline coefficients gamma" if k == "theta" and scale_of(sp) == "cif" else KNOWN[k], val(v))


def time_varying(P, label, tt, data):
    if isinstance(tt, dict) and any(tt.get(k) is not None for k in ("formula", "g", "coef")):
        tt = [tt]
    out = []
    for el in tt.values() if isinstance(tt, dict) else tt:
        g, f, cf = el.get("g"), el.get("formula"), el.get("coef")
        if callable(g):
            text = f"g(t) a function supplied by the user, {val(g)}, evaluated at the grid times {num(el.get('grid'))}; it is taken linear between them and constant before the first and after the last"
            cf = coef_text(f, cf, data)
            P.add("event", label, "time-varying effect, g = user function", cf)
        elif g == "step":
            cuts = np.atleast_1d(vec(el.get("cuts")))
            v = list(cf.values()) if isinstance(cf, dict) else cf
            m = np.asarray(v, dtype=np.float64) if np.ndim(v) == 2 else np.asarray(vec(v)).reshape(-1, len(cuts), order="F")
            text = (f"g(t) = I(c_j < t <= c_(j+1)), one indicator for every interval after a cut (cuts {num(cuts)}; the last interval has no upper end), each coefficient being the departure of its "
                    "interval from the value before the first cut")
            parts = []
            for j, (lo, hi) in enumerate(zip(cuts, np.append(cuts[1:], math.inf))):
                one, iv = coef_text(f, m[:, j], data), f"({num(lo)}, {num(hi)}]"
                P.add("event", label, f"time-varying effect, g = step, interval {iv}", one)
                parts.append(f"{iv} {one}")
            cf = "; ".join(parts)
        else:
            if g not in ("linear", "log"):
                none_for(f"the form g = '{g}' of a time-varying effect")
            text, cf = {"linear": "g(t) = t", "log": "g(t) = log t"}[g], coef_text(f, cf, data)
            P.add("event", label, f"time-varying effect, g = {g}", cf)
        out.append(p(f"Time-varying effect of {val(f)} with {text}: {cf}.", src=cite("therneau2000", "sec. 6.2")))
    return out


INCIDENCE = {
    "gompertz": ("u(t) = tau (exp(rho t) - 1) / rho", r"u(t) = \tau (e^{\rho t} - 1)/\rho"),
    "gompertz3": ("u(t) = tau / (rho zeta) (exp(zeta exp(rho t)) - exp(zeta))", r"u(t) = \frac{\tau}{\rho\zeta} (e^{\zeta e^{\rho t}} - e^{\zeta})"),
    "weibull": ("u(t) = (lambda t)^kappa", r"u(t) = (\lambda t)^{\kappa}"),
    "spline": ("log u(t) = s(log t; gamma), a restricted cubic spline", r"\log u(t) = s(\log t; \gamma)"),
    "logistic3": ("F0(t) = p (exp(b (t - c)) - exp(-b c)) / (1 + exp(b (t - c)))", r"F_0(t) = p\, \frac{e^{b(t-c)} - e^{-bc}}{1 + e^{b(t-c)}}"),
    "mix_weibull": ("F0(t) = p (1 - exp(-(lambda t)^kappa))", r"F_0(t) = p\, (1 - e^{-(\lambda t)^{\kappa}})"),
    "mix_loglogistic": ("F0(t) = p (lambda t)^kappa / (1 + (lambda t)^kappa)", r"F_0(t) = p\, \frac{(\lambda t)^{\kappa}}{1 + (\lambda t)^{\kappa}}"),
    "mix_lognormal": ("F0(t) = p Phi((log t - mu) / sigma)", r"F_0(t) = p\, \Phi\{(\log t - \mu)/\sigma\}")}


def mechanism(P, m, label, data):
    if not isinstance(m, Censoring):
        P.add("censoring", label, "user function", source(m))
        return f"{label}: times returned by a function supplied by the user, whose code is listed in the table of parameters; the package cannot describe what it does."
    k = m.kind
    if k in ("dependent", "model"):
        sp = {a: b for a, b in with_theta(m.spec, data).items() if b is not None}
        b, sc, f = family(sp, "the censoring model")
        record(P, "censoring", label, sp, data)
        text = f"{b} model on the {sc} scale, {f['text']}" + (f", covariates {val(sp['formula'])}" if sp.get("formula") is not None else "") + " (parameters in the table)"
    else:
        text = {"administrative": lambda: f"every subject censored at {num(m.time)} (administrative)", "exponential": lambda: f"exponential with rate {num(m.rate)}, C = -log(1 - U) / rate",
                "weibull": lambda: f"Weibull with S(t) = exp(-(t / scale)^shape), shape {num(m.shape)}, scale {num(m.scale)}",
                "uniform": lambda: f"uniform on ({num(m.min)}, {num(m.max)}), C = min + (max - min) U",
                "informative": lambda: f"informative: hazard rate * shape * t^(shape - 1) * z^strength with rate {num(m.rate)}, shape {num(m.shape)}, strength {num(m.strength)}, z the frailty of the "
                                       "subject"}.get(k, lambda: none_for(f"the censoring mechanism '{k}'"))()
        for a, v in m.values().items():
            P.add("censoring", label, a, val(v))
    return f"{label}: {text}."


def all_mechanisms(censoring):
    return [] if censoring is None else mechanisms(censoring) or [model_mechanism(censoring)]


# ---------------------------------------------------------------------------------------------- the description
class Description:
    """The sections of the description, the table of the parameters and the references."""

    def __init__(self, x):
        self.x, self.s, self.a, self.P = x, x.settings, x.settings.get("spec"), Parameters()
        s, a = self.s, self.a
        if a is None:
            stop("this object does not store the evaluated arguments; create it again with sim_surv()")
        bad = [k for k in vars(a) if k not in ARGUMENTS]
        if bad:
            none_for(f"the argument(s) {', '.join(bad)}")
        self.d, self.K, self.lab, self.seed, self.hx = x.data, s["K"], s["causes"], s["seed"], s.get("grid") is not None
        causes, self.strata = [dict(c) for c in cause_list(a.causes)[0]], []
        for k, c in enumerate(causes):                       # a baseline by stratum: the steps describe the first stratum, a further step states what every stratum replaces
            if c.get("by") is None:
                continue
            by = c["by"]
            self.strata.append((k, c.get("strata"), by))
            causes[k] = {**{q: v for q, v in c.items() if q not in ("strata", "by")}, **next(iter(by.values()))}
            for lev, one in by.items():
                for q, v in one.items():
                    self.P.add("event", self.lab[k], f"stratum {lev}: {q}", val(v))
        self.target, censoring = s.get("target"), a.censoring
        if self.target is not None:                          # the solved values are the ones that generated the data
            causes = [dict(c) for c in self.target["causes"].values()]
            if self.target["censoring"] is not None:
                censoring = [*(m for m in all_mechanisms(censoring) if isinstance(m, Censoring) and m.kind == "administrative"), self.target["censoring"]]
        self.data, self.discrete_censoring = Columns(self.d, self.d.nrow), None
        if is_discrete(censoring):
            self.discrete_censoring, censoring = censoring, None
        self.censoring = censoring
        self.continuous = a.measure_times is not None
        self.changing = list(a.time_covariates or {})
        self.histories = not self.continuous and bool(self.changing or self.discrete_censoring is not None)
        if self.continuous or self.histories:
            self.data.update({f"{k}_lag": self.data[k] for k in self.changing})
            self.data["k"] = np.ones(self.d.nrow)
        self.trial = s.get("trial")
        self.switching = self.trial is not None and (self.trial["noncompliance"] > 0 or self.trial["dropin"] > 0)
        self.planned = s["n"] if self.trial is None else self.trial["planned"]
        self.causes = [with_theta(c, self.data) for c in causes]
        scales = [scale_of(c) for c in self.causes]
        self.cif, self.constrained, self.sub, self.disc = "cif" in scales, "cif_conditional" in scales, "subdistribution" in scales, "discrete" in scales
        self.tt = any(c.get("tt") is not None for c in self.causes)
        self.intervals = bool(self.changing)
        fr = s.get("frailty")
        self.frailty = fr["type"] if fr is not None else None
        self.functions = any(callable(c) and not hasattr(c, "kind") for c in (a.covariates or {}).values()) or callable(a.entry) and not isinstance(a.entry, Censoring)
        self.sections = {"Overview": self.overview(), "Covariates": self.covariates(), "Model of the event times": self.model(), "Algorithm": self.algorithm(), "True values": self.truth(),
                         "Reproduction": self.reproduction(), "Limitations": self.limitations()}
        self.parameters = self.P.table()
        keys = dict.fromkeys(k for blocks in self.sections.values() for b in blocks if b["src"] for k in b["src"][0])
        self.references = sorted((BIB[k][1] for k in keys), key=_order)

    def off(self, k):
        return str(_core.stream(self.seed, k))

    # ---- 1
    def overview(self):
        from . import __version__
        a, s, K = self.a, self.s, self.K
        seen = "the follow-up intervals" if self.intervals else "the time" if a.interval is None else "the limits left and right of the interval that holds the event time"
        return [p(f"A data set of {self.planned} subjects with {K} event type{'' if K == 1 else 's'} ({', '.join(self.lab)}) was simulated with sim_surv() of the Python package survx (version {__version__}, "
                  f"Python {platform.python_version()}). The observed variables are {seen}, the status (0 censored, otherwise the number of the event type)",
                  ", the entry time" if a.entry is not None else "", ", the cluster" if a.cluster is not None else "", ", the calendar time of entry (accrual)" if self.trial is not None else "",
                  ", the time of the change of arm (switch_time)" if self.switching else "", " and the covariates.",
                  f" {self.planned} subjects were generated; the data hold the {s['n']} who had entered at the last analysis." if self.trial is not None else "",
                  " Because covariates change over follow-up, the data have one row per subject and interval: id, start, stop, status (0 on every row but possibly the last) and the covariate values in force "
                  "on (start, stop]." if self.intervals else "", src=cite("morris2019", "sec. 3.2"))]

    # ---- 2
    def covariates(self):
        a, P, out = self.a, self.P, []
        if a.covariates is not None:
            drawn = []
            for j, (name, c) in enumerate(a.covariates.items(), 1):
                if not hasattr(c, "kind"):
                    P.add("covariate", name, "user function", source(c))
                    out.append(p(f"{name}: values returned by a function supplied by the user (code in the table of parameters); the package cannot describe the distribution."))
                    continue
                f = c.formula
                text = {"normal": lambda: f"normal with mean {num(c.a)} and standard deviation {num(c.b)}",
                        "binary": lambda: f"binary with P(1) = {num(c.a)}" if f is None else
                        f"binary, assigned by a logistic model of other covariates: P(1) = expit(logit({num(c.a)}) + gamma'z) with {coef_text(f, c.coef, self.data)}",
                        "uniform": lambda: f"uniform on ({num(c.a)}, {num(c.b)})",
                        "categorical": lambda: f"categorical with levels {', '.join(c.levels)} and probabilities {num(c.prob)}",
                        "fixed": lambda: "fixed values supplied by the user, reused as they are"}.get(c.kind, lambda: none_for(f"the covariate kind '{c.kind}'"))()
                P.add("covariate", name, "distribution", text)
                if c.kind != "fixed" and f is None:
                    drawn.append(name)
                out.append(p(f"{name}: {text}.") if f is None else
                           p(f"{name}: {text}. It is drawn after the covariates without a formula (in the order of the list), from its own stream with seed {self.off(400 + j)}: one number U per subject, "
                             "and the value is 1 when U > 1 - P(1).", src=cite("robins2000")))
            if drawn:
                out.append(p(f"The covariates drawn by the package use the stream with seed {self.off(1)}, in the order {', '.join(drawn)}. ",
                             "They are independent: a normal covariate is mean + sd * qnorm(U); a binary one is 1 when U > 1 - p; a uniform one is min + (max - min) U; a categorical one is the first level "
                             "whose cumulative probability reaches U." if a.cor is None else
                             "They are linked by a Gaussian copula: independent standard normal scores e = qnorm(U) are drawn for all of them, z = L e with L the lower Cholesky factor of the correlation "
                             "matrix (one number stands for the correlation of every pair), and each covariate is the quantile of its distribution at pnorm(z) (a normal one is mean + sd z; binary 1 when "
                             "pnorm(z) > 1 - p).", src=cite("beyersmann2009", "sec. 4.5", a.cor is not None)))
                if a.cor is not None:
                    P.add("covariate", "all", "correlation of the normal scores", val(a.cor))
        elif a.data is not None:
            from ._sim_spec import columns
            given = columns(a.data)
            out.append(p(f"The covariates were supplied as a data frame with {given.nrow} rows and the columns {', '.join(given)}; they were used as they are and are not random. Their origin must be "
                         "described by the user."))
        else:
            out.append(p("No covariates."))
        return out + (self.changing_covariates() if self.changing else [])

    def changing_covariates(self):
        P, tv, out = self.P, self.a.time_covariates, []
        if self.continuous:
            out.append(p(f"The following covariates change over follow-up. They are measured at the times 0 = b_1 < b_2 < ... < b_J = {num(self.a.measure_times)} and held constant until the next "
                         "measurement: interval j is (b_j, b_(j+1)], the last one without an upper end."))
        out += [p("The value in force in interval j is drawn at b_j. At each measurement the covariates are drawn in the order " if self.continuous else
                  "The following covariates change over follow-up. Value 0 is the one in force in interval 1; value j - 1, measured at the end of interval j - 1, is in force in interval j. At each measurement "
                  "they are drawn in the order ", ", ".join(tv),
                  "; a formula may use the baseline covariates, the current value of a covariate listed before, the previous value of any covariate (name_lag) and the number k of the interval in which the "
                  "value is in force. A binary covariate has P(1) = expit(intercept + gamma'z) and is 1 when U > 1 - P(1); a normal one is intercept + gamma'z + sd * qnorm(U).",
                  src=cite("stensrud2021", "sec. 2 and 6.2", self.continuous)),
                formula("binary: P(L_j = 1) = expit(a + gamma'z_j), L_j = I(U > 1 - P(L_j = 1)); normal: L_j = a + gamma'z_j + sd qnorm(U)",
                        r"\Pr(L_j = 1) = \mathrm{expit}(a + \gamma^\top z_j), \qquad L_j = a + \gamma^\top z_j + \mathrm{sd}\, \Phi^{-1}(U)")]
        for name, z in tv.items():
            first = dict(z["initial"]) if z.get("initial") is not None else {"intercept": z.get("intercept")}
            if first.get("sd") is None:
                first["sd"] = z.get("sd")
            text = lambda m: (f"intercept {num(m['intercept'])}" + (f", sd {num(m['sd'])}" if z["type"] == "normal" else "") + "; covariates: "
                              + ("none" if m.get("formula") is None else coef_text(m["formula"], m.get("coef"), self.data)))
            P.add("time covariate", name, "type", z["type"])
            P.add("time covariate", name, "value at time 0", text(first))
            P.add("time covariate", name, "later values", text(z))
            if z.get("component") is not None:
                P.add("time covariate", name, "component of the treatment", z["component"])
            out.append(p(f"{name} ({z['type']}): at time 0, {text(first)}. Later values: {text(z)}."))
        return out

    # ---- 3
    def model(self):
        s, P, lab, K, causes = self.s, self.P, self.lab, self.K, self.causes
        out = self.functions_model() if self.hx else self.discrete_model() if self.disc else self.incidence_model() if self.cif else self.subdistribution_model() if self.sub else self.hazard_model()
        if not self.hx and not self.disc:
            for c, b in zip(causes, lab):
                out += offset_and_shapes(c, b, self.data)
        if not self.hx and s.get("origin"):
            out.append(p(". ".join(s["origin"]), ". For a table of times t_j and cumulative hazards H_j the rate of interval j is (H_j - H_(j-1)) / (t_j - t_(j-1)), with t_0 = 0 and H_0 = 0; for a fitted "
                         "model the times are its failure times and H its baseline cumulative hazard. The cuts and rates used are in the table.", src=cite("breslow1974")))
        if s.get("cure") is not None:
            cu, kind = self.a.cure, s["cure"]["type"]
            bad = [k for k in cu if k not in ("type", "fraction", "formula", "coef")]
            if bad:
                none_for(f"the element(s) {', '.join(bad)} of 'cure'")
            cf = coef_text(cu.get("formula"), cu.get("coef"), self.data)
            P.add("cure", kind, "cured fraction at covariates zero", num(cu["fraction"]))
            if cf:
                P.add("cure", kind, "log odds ratios of being cured", cf)
            out += [p(f"A cured fraction pi(x) = expit(logit({num(cu['fraction'])}) + gamma'z)", f" with {cf}" if cf else "", f" is added ({kind} model); S_u is the survival function of the model above, "
                      "F_u = 1 - S_u.", src=cite("farewell1982") if kind == "mixture" else cite("chen1999", "sec. 2")),
                    formula("S(t | x) = pi(x) + (1 - pi(x)) S_u(t | x)", r"S(t \mid x) = \pi(x) + \{1 - \pi(x)\} S_u(t \mid x)") if kind == "mixture" else
                    formula("S(t | x) = pi(x)^F_u(t | x)", r"S(t \mid x) = \pi(x)^{F_u(t \mid x)}")]
        fr = s.get("frailty")
        if self.frailty == "marginal":
            v = num(fr["variance"])
            P.add("cluster effect", "gamma", "variance", v)
            out.append(p(f"The event of the first type is dependent within a cluster. Conditionally on a cluster effect z, gamma distributed with mean 1 and variance v = {v}, its cumulative incidence is "
                         "P1(t | x, z) = 1 - exp(-z psi^-1(1 - P1(t | x))), with psi(s) = (1 + v s)^(-1/v) and P1(t | x) the model above, which is therefore the marginal cumulative incidence. "
                         f"z is the quantile of its distribution at a uniform number from the stream with seed {self.off(2)} (state i for cluster i). For subject i, E = -log(U) from the stream with seed "
                         f"{self.off(3)} and U1 = 1 - (1 + v E / z)^(-1/v) is uniform on (0, 1); U1 replaces the uniform number that decides the first event type, and its time is the value at which "
                         "P1(t | x) = U1.", src=cite("scheike_sun2010", "sec. 2.1, eq. (1)", True)))
        elif fr is not None:
            out.append(self.frailty_model(fr))
        if self.a.cluster is not None:
            c = s["clusters"]
            P.add("cluster", "all", "number of clusters", num(c["n"]))
            P.add("cluster", "all", "cluster sizes", " to ".join(map(str, dict.fromkeys([c["size_min"], c["size_max"]]))))
            out.append(p(f"Subjects are grouped into {c['n']} clusters (", f"given by {val(self.a.cluster)}" if isinstance(self.a.cluster, str) else "consecutive blocks of equal size", ")",
                         "; the clusters carry no dependence." if fr is None else "."))
        return out

    def frailty_model(self, fr):
        P, K, own = self.P, self.K, self.a.frailty
        bad = [k for k in own if k not in ("dist", "variance", "level", "shared_across_causes", "cor", "type")]
        if bad:
            none_for(f"the element(s) {', '.join(bad)} of 'frailty'")
        P.add("frailty", fr["dist"], "variance", num(fr["variance"]))
        P.add("frailty", fr["dist"], "level", fr["level"])
        if K > 1:
            P.add("frailty", fr["dist"], "shared by the event types", str(bool(fr["shared"])))
        cor = own.get("cor") is not None
        if cor:
            P.add("frailty", fr["dist"], "correlation of the normal scores", val(own["cor"]))
        return p("The subdistribution hazard of the first event type and the hazard of the time distribution of the second are multiplied" if self.sub else "Every hazard is multiplied",
                 f" by an unobserved frailty z with mean 1 and variance {num(fr['variance'])}, ", "gamma distributed (shape and rate 1 / variance)" if fr["dist"] == "gamma" else
                 "log-normally distributed (log z normal with mean -s^2/2 and variance s^2 = log(1 + variance))", f", one per {fr['level']}",
                 "" if K == 1 else ", shared by the event types" if fr["shared"] else ", one per event type",
                 f". It is drawn as the quantile of its distribution at a uniform number from the stream with seed {self.off(2)}, in which the i-th state belongs to {fr['level']} i",
                 " and gives one number per event type, in their order" if K > 1 and not fr["shared"] else "",
                 "; the frailties of the event types are linked by a Gaussian copula (e = qnorm(U), z = L e with L the lower Cholesky factor of the correlation matrix, U replaced by pnorm(z); one number "
                 "stands for the correlation of every pair)" if cor else "", ".", src=cite("clayton1978" if fr["dist"] == "gamma" else "balan_putter2020", extension=cor))

    def functions_model(self):
        P, lab, grid = self.P, self.lab, self.s["grid"]
        P.add("hazard function", "all", "grid", num(grid))
        code = [val(c["hazard"]) for c in self.causes]
        for b, f in zip(lab, code):
            P.add("hazard function", b, "code of h(t, x)", f)
        return [p("The cause-specific hazards are functions h_k(t, x) of time and of the covariates of a subject, supplied by the user. Their code is:", src=cite("beyersmann2009", "sec. 3.1")),
                *(p(f"Event type {k} ({b}): {f}") for k, (b, f) in enumerate(zip(lab, code), 1)),
                p(f"The hazards that generated the data are not the functions themselves but their piecewise constant form on the grid 0 = g_0 < g_1 < ... < g_J, J = {len(grid)}, g_1, ..., g_J = {num(grid)}. "
                  "In interval j = (g_(j-1), g_j] the hazard of a subject is the mean of the function over the interval by the three-point Gauss-Legendre rule:", src=cite("abramowitz_stegun1964", "table 25.4")),
                formula("lambda_kj(x) = {5 h_k(m_j - d_j, x) + 8 h_k(m_j, x) + 5 h_k(m_j + d_j, x)} / 18, m_j = (g_(j-1) + g_j) / 2, d_j = sqrt(0.6) (g_j - g_(j-1)) / 2",
                        r"\lambda_{kj}(x) = \frac{5 h_k(m_j - d_j, x) + 8 h_k(m_j, x) + 5 h_k(m_j + d_j, x)}{18}, \quad m_j = \frac{g_{j-1} + g_j}{2}, \quad d_j = \sqrt{0.6}\,\frac{g_j - g_{j-1}}{2}")]

    def discrete_model(self):
        P, lab, br = self.P, self.lab, np.asarray(vec(self.causes[0]["breaks"]))
        nk = len(br) - 1
        P.add("event", "both", "end points of the intervals (breaks)", num(br))
        out = [p(f"Time is discrete: interval j = 1, ..., {nk} is (breaks[j], breaks[j + 1]] and an event of interval j has the time breaks[j + 1]. Within an interval the competing event (type 2, {lab[1]}) "
                 f"precedes the event of interest (type 1, {lab[0]}).", src=cite("stensrud2021", "Appendix E")),
               formula("logit h_k(j | x) = intercept_k(j) + beta_k(j)'x", r"\mathrm{logit}\, h_k(j \mid x) = \alpha_{kj} + \beta_{kj}^\top x")]
        for k, (c, b) in enumerate(zip(self.causes, lab), 1):
            bad = [q for q in c if q not in ("scale", "breaks", "intercept", "formula", "coef")]
            if bad:
                none_for(f"the element(s) {', '.join(bad)} of a discrete cause")
            P.add("event", b, "intercepts of the intervals (one value: all intervals)", num(c["intercept"]))
            cf = "none"
            if c.get("formula") is not None:
                own = c.get("coef")
                cf = coef_text(c["formula"], own, self.data) if isinstance(own, dict) or np.ndim(own) != 2 else "one set per interval: " + ", ".join(
                    f"interval {i + 1} ({coef_text(c['formula'], np.asarray(own, dtype=np.float64)[:, i], self.data)})" for i in range(nk))
                P.add("event", b, "log odds ratios of the hazard", cf)
            out.append(p(f"Event type {k} ({b}): intercepts {num(c['intercept'])}; covariates: {cf}.", src=cite("stensrud2020", "sec. 6.2")))
        return out

    def incidence_model(self):
        P, lab, data = self.P, self.lab, self.data
        out = [p("The model is specified through the cumulative incidence F_k(t | x) = P(T <= t, type k | x)", " (constrained model)." if self.constrained else " of every event type (joint model).",
                 src=cite("jeong_fine2007"))]
        for k, (c, name) in enumerate(zip(self.causes[:1] if self.constrained else self.causes, lab), 1):
            b, al = c.get("baseline") or "gompertz", 0.0 if c.get("link") is None else parse_link(c["link"])[1]
            record(P, "event", name, c, data)
            out += [p(f"Event type {k} ({name}): baseline {b}, link with alpha = {num(al)} (0: proportional subdistribution hazards, 1: proportional odds), eta = beta'x",
                      f" with {coef_text(c['formula'], c.get('coef'), data)}" if c.get("formula") is not None else " = 0", "."),
                    formula(*(INCIDENCE.get(b) or none_for(f"the baseline '{b}' of a model of the cumulative incidence"))),
                    formula("F_k(t | x) = 1 - exp(-exp(eta) u(t))", r"F_k(t \mid x) = 1 - \exp\{-e^{\eta} u(t)\}") if al == 0 else
                    formula("F_k(t | x) = 1 - (1 + alpha exp(eta) u(t))^(-1/alpha)", r"F_k(t \mid x) = 1 - \{1 + \alpha e^{\eta} u(t)\}^{-1/\alpha}")]
            if b == "spline":
                out += [p("Here s is evaluated at y = (log t - k_min) / (k_max - k_min) with the knots rescaled in the same way (so k_min becomes 0 and k_max 1); the coefficients gamma refer to this "
                          "scale."), *spline_formula()]
            if b in ("logistic3", "mix_weibull", "mix_loglogistic", "mix_lognormal"):
                out.append(formula("u(t) = ((1 - F0(t))^(-alpha) - 1) / alpha (alpha = 0: -log(1 - F0(t)))", r"u(t) = \{(1 - F_0(t))^{-\alpha} - 1\}/\alpha"))
            if c.get("tvc") is not None:
                f, J = c["tvc"].get("formula"), len(vec(c["knots"])) - 1
                m, v = np.atleast_2d(np.asarray(c["tvc"]["coef"], dtype=np.float64)), []
                for j in range(J):
                    v.append(coef_text(f, m[:, j], data))
                    P.add("event", name, f"time-varying effects on spline coefficient {j + 1}", v[j])
                out.append(p(f"The covariates of {val(f)} act on the spline coefficients, log u(t) = s(log t; gamma + delta'z): gamma_j becomes gamma_j + delta_j'z for j = 1, ..., {J} (gamma_0 is not changed), "
                             "with ", ", ".join(f"delta_{j} = ({t})" for j, t in enumerate(v, 1)), ".", src=cite("mozumder2018", "eq. (21)")))
        if self.constrained:
            c, name = self.causes[1], lab[1]
            record(P, "event", name, c, data)
            G = {"logistic": "G(t) = (1 - exp(-rate t)) / (1 + exp(-rate (t - centre)))", "weibull": "G(t) = 1 - exp(-(lambda t)^kappa)", "loglogistic": "G(t) = (lambda t)^kappa / (1 + (lambda t)^kappa)",
                 "lognormal": "G(t) = Phi((log t - mu) / sigma)"}[c["cond"]]
            out.append(p(f"Event type 2 ({name}) takes the remaining probability: F_2(t | x) = (1 - F_1(inf | x)) G(t) with {G} ({c['cond']}).",
                         " The covariates of the timing rescale time, exp(eta) being a time ratio." if c.get("timing_formula") is not None else "",
                         " The covariates of the shape are added to the logarithm of kappa (Weibull and log-logistic forms), of sigma (log-normal form) or of rate (logistic form)."
                         if c.get("shape_formula") is not None else "", src=cite("shi2013")))
        return out

    def subdistribution_model(self):
        P, lab, data = self.P, self.lab, self.data
        c, c2 = self.causes[:2]
        b, _, f = family({k: v for k, v in c.items() if k not in ("scale", "plateau", "formula", "coef", "tt")}, "the baseline of the subdistribution")
        record(P, "event", lab[0], c, data)
        out = [p(f"Event type 1 ({lab[0]}) has a proportional subdistribution hazard (Fine and Gray model) with baseline F_10(t) = p0 G(t), p0 = {num(c['plateau'])}, where G is the {b} distribution with "
                 f"{f['text']} without covariates, and eta = beta'x", f" with {coef_text(c['formula'], c.get('coef'), data)}" if c.get("formula") is not None else " = 0", ".",
                 src=cite("beyersmann2012", "eq. (5.59)")),
               formula("F_1(t | x) = 1 - (1 - p0 G(t))^exp(eta)", r"F_1(t \mid x) = 1 - \{1 - p_0 G(t)\}^{\exp(\eta)}")]
        if b == "rp":
            out += rp_formula()
        if c.get("tt") is not None:
            out += [p("The time-varying effects act on the subdistribution hazard of event type 1:"),
                    formula("lambda_1(t | x) = lambda_10(t) exp(eta + sum_j g_j(t) gamma_j'z_j), lambda_10 = p0 G'(t) / (1 - p0 G(t))",
                            r"\lambda_1(t \mid x) = \lambda_{10}(t) \exp\{\eta + \sum_j g_j(t) \gamma_j^\top z_j\}"), *time_varying(P, lab[0], c["tt"], data)]
        b, sc, f = family(c2, lab[1])
        record(P, "event", lab[1], c2, data)
        out += [p(f"Event type 2 ({lab[1]}) is the competing event; its time, given that it occurs, has the {b} distribution on the {sc} scale, covariates: ",
                  coef_text(c2.get("formula"), c2.get("coef"), data) or "none", "."), f]
        return out + (rp_formula() if b == "rp" else [])

    def hazard_model(self):
        P, data = self.P, self.data
        out = [p("The event time has the following hazard model." if self.K == 1 else "The process is specified through the cause-specific hazards h_k(t | x) = dH_k(t | x) / dt.",
                 src=cite("beyersmann2009", "sec. 3.1"))]
        for k, (c, name) in enumerate(zip(self.causes, self.lab), 1):
            b, sc, f = family(c, name)
            if sc == "PO":
                out.append(p(f"Event type {k} has proportional odds.", src=cite("royston_parmar2002", "sec. 2")))
            if sc == "additive":
                out.append(p(f"Event type {k} has additive effects on its hazard.", src=cite("lin_ying1994")))
            record(P, "event", name, c, data)
            out += [p(f"Event type {k} ({name}): {b} on the {sc} scale, covariates: {coef_text(c.get('formula'), c.get('coef'), data) or 'none'}; baseline parameters in the table."), f]
            if b == "rp":
                out += rp_formula()
            if c.get("tt") is not None:
                out += [formula("h_k(t | x) = h_k0(t | x) exp(sum_j g_j(t) gamma_j'z_j)", r"h_k(t \mid x) = h_{k0}(t \mid x) \exp\{\sum_j g_j(t) \gamma_j^\top z_j\}"), *time_varying(P, name, c["tt"], data)]
        return out

    # ---- 4
    def algorithm(self):
        a, s, tau = self.a, self.s, self.s["tau"] if self.trial is None else self.trial["end"]
        self.groups = a.censoring_strata is not None
        self.mech = [] if self.groups else all_mechanisms(self.censoring)
        every = [m for c in self.censoring.values() for m in all_mechanisms(c)] if self.groups else self.mech
        self.functions = self.functions or any(not isinstance(m, Censoring) for m in every)
        self.informative = is_informative(self.censoring)
        out = [p("The following steps are applied to every subject i = 1, ..., n. U denotes a uniform number on (0, 1); the numbers of one subject are used in the order stated. The quantile of a distribution at "
                 "U is the time at which its distribution function (not its survival function) equals U.")]
        out += self.events() + self.censoring_steps() + self.observation(tau)
        if math.isfinite(tau):
            self.P.add("censoring", "all", "administrative censoring time tau", num(tau))
        return out + self.options(tau)

    def events(self):
        if self.hx:
            return [step(f"Draw U1, U2 from the stream with seed {self.off(0)}. With the all-cause hazard lambda_j(x) = sum_k lambda_kj(x) and its cumulative value Lambda(t | x), the event time solves "
                         "Lambda(T | x) = -log(1 - U1); in the interval j that holds the solution,", src=cite("beyersmann2009", "sec. 3.2")),
                    formula("T = g_(j-1) + {-log(1 - U1) - Lambda(g_(j-1) | x)} / lambda_j(x); the type is the first k with U2 <= (lambda_1j + ... + lambda_kj) / lambda_j",
                            r"T = g_{j-1} + \frac{-\log(1 - U_1) - \Lambda(g_{j-1} \mid x)}{\lambda_j(x)}, \qquad \Pr(\text{type } k) = \lambda_{kj}(x) / \lambda_j(x)"),
                    p("When Lambda(g_J | x) is below -log(1 - U1) the subject is censored at g_J, the end of the grid.")]
        if self.continuous:
            return [step("The intervals j = 1, ..., J are processed in order; every stream gives one state to every subject, also to those whose follow-up has ended. First the covariates in force in interval j "
                         "are drawn: covariate number c of the list uses the stream seed_k, k = 19901 + c for j = 1 and k = 20001 + 100 j + c for j >= 2, one number U per subject."),
                    step("Events of interval j: from the stream seed_k, k = 20000 + 100 j, draw U1 and U2. With H(t | x_j) the all-cause cumulative hazard of the model above at the covariate values x_j of the "
                         "interval (t is the time since the origin), a subject without an event before b_j has the candidate time T that solves", src=cite("beyersmann2009", "sec. 3.2", True)),
                    formula("H(T | x_j) - H(b_j | x_j) = -log U1; the type is the first k with U2 <= (h_1(T | x_j) + ... + h_k(T | x_j)) / (h_1(T | x_j) + ... + h_K(T | x_j))",
                            r"H(T \mid x_j) - H(b_j \mid x_j) = -\log U_1, \qquad \Pr(\text{type } k) = h_k(T \mid x_j) / \textstyle\sum_l h_l(T \mid x_j)"),
                    p("With e_i the smaller of tau and the censoring time of the subject (below): the event is observed in interval j when T <= min(e_i, b_(j+1)), and the row of the interval is (start, stop] = "
                      "(b_j, T] with status equal to the type. Otherwise the row is (b_j, min(e_i, b_(j+1))] with status 0, and the next interval follows when e_i > b_(j+1). T is found by a safeguarded "
                      "Newton iteration on log t.")]
        if self.switching:
            return self.switch_steps()
        if self.histories:
            return self.interval_steps()
        if self.disc:
            return [step("For the intervals j = 1, 2, ... in order: draw U; if U < h_2(j | x) the event is of type 2 in interval j; otherwise draw U again and, if it is below h_1(j | x), the event is of type 1 "
                         "in interval j. The time of an event is the end of its interval, T = breaks[j + 1]; T is infinite when no event happens in any interval.", src=cite("stensrud2021", "Appendix E"))]
        if self.cif:
            h = self.K > 1 and any(c.get("baseline") == "spline" for c in self.causes) and all(scale_of(c) == "cif" for c in self.causes)
            return [step("Draw U1, U2, U3. ", f"Let h = tau = {num(self.s['tau'])} (finite horizon)" if h else "Let h be infinity", ". The event type is the first k with U1 < F_1(h | x) + ... + F_k(h | x); when "
                         "U1 exceeds the sum, the subject has no event", " before tau" if h else "", ".", src=cite("larson1985", "eq. (1)", h)),
                    step("The event time of type k solves F_k(T | x) = U2 F_k(h | x): closed-form inverse for the Gompertz, Weibull and mixture baselines, otherwise root finding on log t (Illinois method). U3 is "
                         "used only by a censoring model given as one specification list.", src=cite("beyersmann2012", "eq. (5.61)"))]
        if self.sub:
            return [step("Draw U1, U2. Solve the cumulative subdistribution hazard of type 1, Lambda_1(T | x) = -log U1 (numerical integration and inversion, below). When it has no solution, the subject has the "
                         "competing event, with T the quantile of its distribution at U2.", src=cite("beyersmann2012", "eq. (5.60)-(5.61)", True)) if self.tt else
                    step("Draw U1, U2, U3. With F_1(inf | x) = 1 - (1 - p0)^exp(eta): if U1 < F_1(inf | x) the event type is 1 and G(T) = (1 - (1 - U2 F_1(inf | x))^exp(-eta)) / p0; otherwise the type is 2 and "
                         "T is the quantile of its distribution at U2. U3 is used only by a censoring model given as one specification list.", src=cite("beyersmann2012", "eq. (5.61)", True))]
        if self.s.get("cure") is not None:
            mix = self.s["cure"]["type"] == "mixture"
            return [step("Draw U1, U2. The subject is cured (T infinite) when U1 < pi(x). Otherwise ", "T is the quantile of F_u at U2 (mixture model)." if mix else
                         "T solves F_u(T | x) = log(U1) / log(pi(x)) (non-mixture model; U2 is not used).", src=cite("farewell1982") if mix else cite("chen1999", "sec. 2", True))]
        K, tt = self.K, self.tt
        closed = not tt and all((c.get("baseline") or "weibull") in ("exponential", "weibull", "gompertz", "lognormal", "loglogistic") for c in self.causes)
        if closed:
            return [step("Draw U1, U2. T is the quantile of the event-time distribution at U1 (inversion); U2 is used only by a censoring model given as one specification list." if K == 1 else
                         f"Draw U1, ..., U{K + 1}. For every event type k a latent time T_k is the quantile at U_k of the distribution with survival function exp(-H_k), that is H_k(T_k | x) = -log(1 - U_k); T is "
                         f"the smallest and the type is its index; U{K + 1} is used only by a censoring model given as one specification list.", src=cite("beyersmann2009", "sec. 3.1"))]
        out = [step("Draw U1, U2", "" if tt else ", U3", ". Solve H_1(T | x) + ... + H_K(T | x) = -log U1 (safeguarded Newton iteration on log t in [-40, 40]); T is infinite when the sum never reaches -log U1. "
                    "The type is the first k with U2 <= (h_1(T) + ... + h_k(T)) / (h_1(T) + ... + h_K(T)).", "" if tt else " U3 is used only by a censoring model given as one specification list.",
                    src=cite("beyersmann2009", "sec. 3.2 and 4.5"))]
        if tt:
            out.append(p("The cumulative hazards are integrals computed with a 20-point Gauss-Legendre rule in log t on panels that break at the cuts and at the knots of the baseline. The first panel of a "
                         "subject starts at log t = -23, or lower in steps of 20 until the cumulative hazard below it is under 1e-7; below it the hazard of each event type is taken as a power of t."))
        return out

    def switch_steps(self):
        P, t = self.P, self.trial
        z, v = t["treatment"], as_factor(self.data[t["treatment"]])
        lev = [v.levels[k] for k in np.unique(v.codes)]
        P.add("switching", "all", "treatment covariate", z)
        P.add("switching", "all", "noncompliance rate (experimental arm)", num(t["noncompliance"]))
        P.add("switching", "all", "drop-in rate (other arm)", num(t["dropin"]))
        P.add("switching", "all", "arms (control, experimental)", ", ".join(map(str, lev)))
        return [step(f"Events with a change of arm. The experimental arm is {z} = {lev[1]}, the other {z} = {lev[0]}. Write H_a and h_ka for the all-cause cumulative hazard and the hazard of type k of the model "
                     f"above with the subject's covariates as they are (assigned arm), and H_o and h_ko for the same with the value of {z} exchanged. From the stream with seed {self.off(30002)} draw U1, ..., "
                     "U5.", src=cite("lakatos1988", "sec. 2", True)),
                formula("S = -log(U1) / r (infinite when r = 0), r = noncompliance rate in the experimental arm, drop-in rate in the other; T0 solves H_a(T0) = -log U2",
                        r"S = -\log(U_1)/r, \qquad H_a(T_0) = -\log U_2"),
                p("When T0 <= S there is no change of arm: T = T0 and the type is the first k with U3 <= (h_1a(T) + ... + h_ka(T)) / sum_l h_la(T). Otherwise the subject changes arm at S and, from then on, has "
                  "the hazards of the other arm:"),
                formula("H_o(T) = H_o(S) - log U4; the type is the first k with U5 <= (h_1o(T) + ... + h_ko(T)) / (h_1o(T) + ... + h_Ko(T))", r"H_o(T) = H_o(S) - \log U_4"),
                p("switch_time = S when S is before the observed time, otherwise missing.")]

    def interval_steps(self):
        P, c = self.P, self.discrete_censoring
        out = [step("The intervals j = 1, 2, ... are processed in order, each with its own streams (every stream gives one state to every subject, also to those whose follow-up has ended). ",
                    "First the covariates in force in interval j are drawn (value 0 for j = 1): covariate number c of the list uses k = 19901 + c for j = 1 and k = 20001 + 100 j + c for j >= 2."
                    if self.changing else ""),
               step("Events of interval j: from the stream k = 20000 + 100 j draw U1 and U2; if U1 < h_2(j | x) the event is of type 2, otherwise it is of type 1 when U2 < h_1(j | x). The hazards use the "
                    "covariate values in force in the interval (name_lag: the value before it; for j = 1 the value at time 0).", src=cite("stensrud2021", "Appendix E"))]
        if c is not None:
            cf = coef_text(c.get("formula"), c.get("coef"), self.data)
            P.add("censoring", "discrete", "intercepts of the intervals (one value: all intervals)", num(c["intercept"]))
            if cf:
                P.add("censoring", "discrete", "log odds ratios of the hazard", cf)
            out.append(step("Censoring of interval j: from the stream k = 20001 + 100 j draw U; the subject is censored in the interval, before both events, when U > 1 - expit(intercept(j) + gamma(j)'x); "
                            f"intercepts {num(c['intercept'])}", f", covariates {cf}" if cf else "", ".", src=cite("stensrud2021", "sec. 6.3")))
        return out

    def censoring_steps(self):
        P, a, mech = self.P, self.a, self.mech
        if self.groups:
            out = [step(f"Censoring depends on the group {val(a.censoring_strata)}; every group draws its times with its own streams (seed of group g: seed_k with k = 7000 + 1000 g, groups in the order of their "
                        "levels; in these streams the i-th state belongs to the i-th subject of the group, in the order of the data).")]
            for g, lev in enumerate(groups_of(a.censoring_strata, self.d, "censoring_strata")[0], 1):
                own, base = all_mechanisms(self.censoring.get(lev)), _core.stream(self.seed, 7000 + 1000 * g)
                if not own:
                    out.append(p(f"Group {lev}: no random censoring."))
                out += [p(f"Of {mechanism(P, m, f'group {lev} mechanism {j}', self.data)} Stream seed {_core.stream(base, 100 + j)}.") for j, m in enumerate(own, 1)]
            return out
        if not mech:
            return [] if self.discrete_censoring is not None else [step("No random censoring.")]
        if (self.target is None and len(mech) == 1 and isinstance(mech[0], Censoring) and mech[0].kind == "model" and not self.tt and not self.disc and self.s.get("cure") is None and not self.hx
                and not self.continuous and not self.switching):
            return [step(f"Censoring time C from the parametric model: {mechanism(P, mech[0], 'model', self.data)} It is the quantile of that distribution at the uniform number reserved for it in Step 1.",
                         src=cite("beyersmann2009", "sec. 3.2"))]
        out = [step("Draw one censoring time per mechanism; C is the smallest. All mechanisms are independent of each other and, given the covariates", " and the frailty" if self.informative else "",
                    ", of the event time.", src=cite("beyersmann2012", "sec. 2.1.3 and 5.1", len(mech) > 1))]
        for j, m in enumerate(mech, 1):
            stream = (" It is evaluated in Python and uses whatever random numbers the function draws." if not isinstance(m, Censoring) else "" if m.kind == "administrative" else
                      f" Stream seed {self.off(100 + j)}.")
            out.append(p(mechanism(P, m, f"mechanism {j}", self.data), stream))
        return out

    def observation(self, tau):
        P, a, limit = self.P, self.a, math.isfinite(tau)
        if self.histories:
            return [step("Follow-up of a subject ends in interval j at the first of: the censoring time c of the other mechanisms or tau", f" = {num(tau)}" if limit else "", " when it is before the end of the "
                         "interval (stop = c, status 0); censoring in discrete time in this interval (stop = middle of the interval, status 0); an event (stop = end of the interval, status = its type); c equal "
                         "to the end of the interval (stop = c, status 0). Otherwise the row of the interval has status 0 and the next interval follows.",
                         "" if self.changing else " Only the last row of every subject is kept (time = stop).")]
        if self.continuous:
            return [p("The censoring time of a subject is C", f", limited by tau = {num(tau)}" if limit else "", "; e_i above is the smaller of the two.")]
        if self.hx:
            return [step(f"Observe time = min(T, C, tau) with tau = {num(tau)}", " (tau of the call, never beyond g_J)" if a.tau != tau else "", ", and status = event type when T is not later than the censoring, "
                         "else 0.")]
        if a.interval is None:
            return [step("Observe time = min(T, C", f", tau = {num(tau)}" if limit else "", ") and status = event type when T is not later than the censoring (a tie goes to the event), else 0.")]
        iv = self.s["interval"]
        P.add("examinations", "all", "scheduled times", num(iv["visits"]))
        P.add("examinations", "all", "probability of a missed examination", num(iv["miss"]))
        P.add("examinations", "all", "standard deviation of the jitter", num(iv["jitter"]))
        end = ("min(C" + (f", tau = {num(tau)}" if limit else "") + ")") if self.mech or self.groups else f"tau = {num(tau)}" if limit else "infinity"
        return [step(f"Follow-up ends at c = {end}. The event is observed only through examinations. From the stream with seed {self.off(3)}, for the scheduled times s_j ({num(iv['visits'])}) in order, two numbers "
                     f"are drawn, W1 and W2; examination j is at v_j = s_j + {num(iv['jitter'])} qnorm(W2) and is attended when W1 >= {num(iv['miss'])}, v_j > 0 and v_j <= c. left is the largest attended v_j "
                     "before T (0 when there is none) and right the smallest attended v_j at or after T (infinity when there is none); status is the event type when right is finite, else 0.",
                     src=cite("zeng_mao_lin2016", "sec. 2", True))]

    def options(self, tau):
        a, s, P, out = self.a, self.s, self.P, []
        if a.round is not None:
            (kind, v), = a.round.items()
            P.add("ties", "all", kind, num(v))
            out.append(step("Tied times: the observed time is replaced by ", f"ceiling(time / {num(v)}) * {num(v)}" if kind == "step" else
                            f"round(time, {num(v)}) with the function round() of R, at least 10^-{num(v)}", ", never beyond tau" if math.isfinite(tau) else "", ". The times of the truth are not rounded."))
        if a.entry is not None:
            if isinstance(a.entry, Censoring):
                text = mechanism(P, a.entry, "entry", self.data).removeprefix("entry: ").replace("C =", "E =")
            else:
                P.add("entry", "all", "user function", source(a.entry))
                text = "returned by a function supplied by the user (code in the table of parameters)"
            out.append(step(f"Delayed entry (left truncation): an entry time E is drawn, {text} A subject is observed only if its observed time is later than E",
                            " (E rounded as the times)" if a.round is not None else "", f"; the others are discarded and further subjects are drawn until {s['n']} are observed ({s['discarded']} were discarded, "
                            f"{s['generated']} drawn up to the last one observed). Subjects are drawn in blocks b = 1, 2, 3, ... of 1000, 2000, 4000, ... subjects (at most 10^6 each); block b uses the base seed "
                            "seed_k with k = 1000 b (its streams are then derived from this base seed in the same way) and, for the entry times drawn by the package, stream 101 of the seed seed_k with "
                            "k = 1000 b + 500, in place of the seeds named above, which are those of a sample without truncation. The kept subjects are the first "
                            f"{s['n']} observed ones of this sequence.", src=cite("andersen1993", "sec. III.3.1")))
        tg = self.target
        if tg is not None:
            if tg["censored"] is not None:
                P.add("target", "all", "censoring proportion of the population", num(tg["censored"]))
            given = a.target.get("events")
            shares = None if tg["events"] is None else val({k: given[k] for k in self.lab} if isinstance(given, dict) else given)
            if shares is not None:
                P.add("target", "all", "shares of the event types", shares)
            out.append(p("Calibration, carried out before the steps above: ",
                         f"the parameter of the random censoring mechanism was solved so that the probability of censoring in the population is {num(tg['censored'])} (solved mechanism: "
                         f"{censoring_text(tg['censoring'])}). " if tg["censored"] is not None else "",
                         "The hazards of the event types were multiplied by " + ", ".join(f"{k} {number_text(v)}" for k, v in zip(tg["multipliers"].names, tg["multipliers"].values))
                         + f" so that the shares of the events are {shares}. " if shares is not None else "",
                         f"A calibration sample of {tg['draws']} subjects (seed {self.off(7777)}) was used with P(censored) = mean{{I(already censored) + I(event)(1 - G(T))}} and P(type k observed) = "
                         "mean{I(type k) G(T)}, G the survival function of the solved censoring time; bisection on the log of the censoring parameter, fixed-point iteration on the multipliers. The parameters in "
                         "the table are the solved ones.", src=cite("beyersmann2012", "sec. 2.1.3", True)))
        mk = s.get("marker")
        if mk is not None:
            for name, u, v, w in zip(mk["names"], mk["noise"], mk["intercept"], mk["slope"]):
                P.add("marker", name, "noise (standard deviation on the logit scale)", num(u))
                P.add("marker", name, "calibration intercept", num(v))
                P.add("marker", name, "calibration slope", num(w))
            P.add("marker", "all", "horizon", num(mk["time"]))
            out.append(step(f"Marker(s) {', '.join(mk['names'])}: with F = P(event of type {mk['cause']} by time {num(mk['time'])} | covariates) of the model above, the score is logit(F) + noise e, e standard "
                            "normal and independent of everything else, and the predicted risk (column <name>_risk) is expit((score - intercept) / slope), so that logit(F) = intercept + slope "
                            "logit(predicted risk) when the noise is zero. Marker j draws from the stream seed_k with k = 600 + j, one uniform number per subject, e = Phi^(-1)(U). The marker does not change "
                            "the event or censoring times.", src=cite("steyerberg2004", "calibration intercept and slope", True)))
        for k, f, by in self.strata:
            out.append(step(f"Baseline by stratum (event type {self.lab[k]}): the stratum of a subject is the value of {val(f)}. For a subject of stratum l the parameters of the event type are those described "
                            "above with the elements listed for stratum l in the table of parameters put in their place; the formulas above are written with the values of stratum "
                            f"'{next(iter(by))}'. The whole sample is generated once per stratum from the same random numbers, and every subject keeps the time of its own stratum.",
                            src=cite("therneau2000", "sec. 3.2")))
        if self.continuous:
            P.add("time-varying covariates", "all", "measurement times", num(a.measure_times))
        if a.weights is not None:
            w = val(a.weights)
            P.add("weights", "all", "case weights", w)
            out.append(step(f"The column 'weight' is {w} of the covariates. It does not change the model that generated the data."))
        return out + (self.trial_steps() if self.trial is not None else [])

    def trial_steps(self):
        P, st, t = self.P, self.trial, self.a.trial
        lk, g, drawn = st["looks"], t.accrual, False
        if callable(g):
            P.add("trial", "accrual", "user function", source(g))
            text = "returned by a function of n supplied by the user, whose code is listed in the table of parameters"
        elif isinstance(g, dict):
            drawn = True
            P.add("trial", "accrual", "cut points", num(g["cut"]))
            P.add("trial", "accrual", "relative rates", num(g["rate"]))
            text = ("of a piecewise uniform distribution with the relative entry rates r_j on (c_(j-1), c_j] listed in the table: with M_j = sum_(l <= j) r_l (c_l - c_(l-1)) and u = U M_m, "
                    "A = c_(j-1) + (u - M_(j-1)) / r_j in the interval j with M_(j-1) <= u < M_j")
        else:
            drawn = g > 0
            P.add("trial", "accrual", "length", num(g))
            text = f"uniform on (0, {num(g)}): A = {num(g)} U" if drawn else "0 for every subject"
        for k, v in (("follow-up after accrual", num(t.followup)), ("study end (calendar time)", num(st["end"])), ("subjects generated", str(self.planned)),
                     ("events of the analyses", None if t.events is None else num(t.events)), ("calendar times of the analyses", None if t.calendar is None else num(t.calendar)),
                     ("cause whose events are counted", st["count"]), ("realised calendar times of the analyses", num(lk["calendar"]))):
            if v is not None:
                P.add("trial", "all", k, v)
        when = (f"analysis l is at the calendar time of the d_l-th smallest A + time among the events" + (f" of type '{st['count']}'" if st["count"] is not None else "") + f" of all subjects, d = {num(t.events)}; "
                "when fewer than d_l events occur by L the analysis is at L") if t.events is not None else f"at the calendar times {num(t.calendar)}" if t.calendar is not None else "one analysis at L"
        return [step("Calendar time of entry A", f" (one number U per subject from the stream with seed {self.off(30001)})" if drawn else "", f": {text}.", src=cite("lakatos1988", "sec. 4", True)),
                step(f"The study ends at the calendar time L = (end of accrual) + (follow-up) = {num(st['end'])}; no subject is followed longer than L from entry. Analyses: {when}. Realised calendar times: "
                     f"{num(lk['calendar'])}; events at them: {num(lk['events'])}."),
                step("Data of an analysis at calendar time c: the subjects with A < c; time and status as above when A + time <= c, otherwise time = c - A and status 0. The returned data are those of the last "
                     f"analysis (c = {num(lk['calendar'][-1])}); sim_look() gives an earlier one.")]

    # ---- 5
    def truth(self):
        tr, s = self.x.truth, self.s
        out, two = [], lambda v: num(signif(v, 2))
        known = tr.get("times") is not None
        if not known:
            out.append(p("The true quantities were not computed (truth = False)."))
        else:
            m = len(tr["survival"])
            if self.hx:
                how = "the exact values for the piecewise constant hazards (formulas below)."
            elif self.switching:
                how = "the values by assigned arm, including the changes of arm (intention to treat; formulas below)."
            elif self.continuous:
                how = (f"the mean over covariate histories, evaluated by Monte Carlo (formulas below). For every covariate row, {max(2000, int(s['truth_paths']) // m)} histories are drawn from the models of the "
                       f"covariates with the streams of the data and k + 1000000, with a frailty of one. Largest Monte Carlo standard error: {two(tr['mcse'])}.")
            elif self.changing:
                how = (f"the g-formula, evaluated by Monte Carlo over {int(s['truth_paths'])} covariate histories per run (divided among the covariate rows, at least 2000 each): covariate values are drawn from their "
                       "models and the sums F_1(j) = sum_(s <= j) h_1(s) {1 - h_2(s)} S(s - 1), F_2 and S are accumulated along each history, then averaged. The histories use the streams of the data with "
                       f"k + 1000000. Largest Monte Carlo standard error: {two(tr['mcse'])}.")
            elif self.disc:
                how = ("the sums F_1(j) = sum_(s <= j) h_1(s) {1 - h_2(s)} S(s - 1), F_2(j) = sum_(s <= j) h_2(s) S(s - 1) and S(j) = prod_(s <= j) {1 - h_1(s)} {1 - h_2(s)}, as step functions of the interval "
                       "ends.")
            elif self.cif:
                how = "closed forms of the model, the restricted mean by numerical integration."
            elif s.get("cure") is not None:
                how = "closed form of S(t | x), the restricted mean by numerical integration."
            elif self.tt:
                how = "S(t) = exp(-sum_k H_k(t)) and F_k(t) = int_0^t h_k S by Gauss-Legendre quadrature in log time."
            elif self.sub:
                how = "the closed form of F_1(t | x), F_2(t | x) = (1 - F_1(inf | x)) G_2(t), the restricted mean by numerical integration."
            else:
                how = ("S(t) = exp(-sum_k H_k(t)) and F_k(t) = int_0^t h_k(u) S(u) du by composite 20-point Gauss-Legendre quadrature, each panel refined until sum_k {F_k(b) - F_k(a)} = S(a) - S(b) holds to "
                       "1e-11.")
            out.append(p(f"Stored with the data (x.truth): the cumulative incidence of every event type and the survival function at {len(tr['times'])} times up to {num(tr['times'].max())} and the restricted mean "
                         f"survival time up to {num(tr['tau_rmst'])}, at {m} covariate row(s)", ", conditional on a frailty of one" if self.frailty == "conditional" else "",
                         f". These are values of the generating model, not estimates: {how}", src=cite("beyersmann2012", "sec. 3.1")))
            if self.hx:
                out.append(formula("S(t | x) = exp{-Lambda(t | x)}; F_k(t | x) = sum over the intervals j with g_(j-1) < t of (lambda_kj / lambda_j) {S(g_(j-1)) - S(min(t, g_j))}; restricted mean = "
                                   "int_0^tau S(u | x) du",
                                   r"S(t \mid x) = e^{-\Lambda(t \mid x)}, \qquad F_k(t \mid x) = \sum_{j: g_{j-1} < t} \frac{\lambda_{kj}}{\lambda_j} \{S(g_{j-1}) - S(\min(t, g_j))\}"))
            if self.switching:
                out += [p("With r the rate of change of the assigned arm, the probabilities of being event-free without and after a change of arm are"),
                        formula("P0(t) = exp{-r t - H_a(t)}; P1(t) = int_0^t r exp{-r s - H_a(s)} exp[-{H_o(t) - H_o(s)}] ds",
                                r"P_0(t) = e^{-rt - H_a(t)}, \qquad P_1(t) = \int_0^t r e^{-rs - H_a(s)} e^{-\{H_o(t) - H_o(s)\}} ds"),
                        formula("S(t) = P0(t) + P1(t); F_k(t) = int_0^t {h_ka(u) P0(u) + h_ko(u) P1(u)} du; restricted mean = int_0^tau S(u) du",
                                r"S(t) = P_0(t) + P_1(t), \qquad F_k(t) = \int_0^t \{h_{ka}(u) P_0(u) + h_{ko}(u) P_1(u)\} du"),
                        p("The integrals are computed by 20-point Gauss-Legendre quadrature, each panel halved until sum_k {F_k(b) - F_k(a)} = S(a) - S(b) holds to 1e-11.",
                          " They do not depend on the censoring." if self.a.censoring is not None else "")]
            if self.continuous:
                out += [formula("S(t | x) = E_L exp{-int_0^t sum_k h_k(u | x, L(u)) du}; F_k(t | x) = E_L int_0^t h_k(u | x, L(u)) exp{-int_0^u sum_l h_l(v | x, L(v)) dv} du",
                                r"F_k(t \mid x) = E_L \int_0^t h_k(u \mid x, L(u)) \exp\Big\{-\int_0^u \sum_l h_l(v \mid x, L(v)) dv\Big\} du"),
                        p("L is the history of the time-varying covariates; the integrals are computed interval by interval for every history and averaged. The restricted mean is the mean of int_0^tau of the "
                          "survival function of the histories.")]
            at = tr["at"]
            if at:
                out.append(p("Covariate rows of the truth: ", " ".join("(" + ", ".join(f"{k} = {cell(v, i)}" for k, v in at.items()) + ")" for i in range(at.nrow)), "."))
        tm = tr.get("marker")
        if tm is not None:
            cs = [cite("blanche2013", "controls without the event of interest"), cite("wolbers2014", "eqs. (2.3)-(2.4)"), cite("gerds2014", "eq. (1)"), cite("austin2020", "ICI, E50, E90"),
                  cite("vickers2006", "net benefit")]
            out.append(p(f"True values of the marker(s) (x.truth[\"marker\"]), over {tm['rows']} covariate rows", " drawn from the specifications with the base seed seed_k, k = 599" if tm["rows_drawn"] else
                         " of the data", ", taken with equal probability: AUC(t) with all subjects without the event of interest by t as controls, the truncated concordance C(t), the Brier score and index of "
                         "prediction accuracy, the calibration curve observed(r) = P(event by t | predicted risk r), observed/expected, ICI, E50, E90, the logistic recalibration intercept and slope and the net "
                         "benefit. The cumulative incidence of each row is that of the model at 100 times t (g/100)^2; the integrals over the error of the marker are exact normal probabilities or the "
                         "trapezoidal rule on the scale of the score.", src=([k for c in cs for k in c[0]], "; ".join(c[1] for c in cs))))
        sp = tr.get("separable")
        if sp is None:
            return out
        head = f"Separable effects of {sp['treatment']} (a = 0: {sp['levels'][0]}, a = 1: {sp['levels'][1]}) on {sp['cause']}: "
        if self.changing:
            return [*out, p(head, f"the g-formula for time-varying covariates over {sp['rows']} histories with the same random numbers for the four combinations (a_Y, a_D). The hazard of the event of interest and the "
                            "covariates of component Y see the treatment set to a_Y, the hazard of the competing event and the covariates of component D see it set to a_D. Largest Monte Carlo standard error "
                            f"{two(sp['mcse'])}. Weighted estimators consistent for this mechanism: {', '.join(sp['estimators']) or 'none'}.", src=cite("stensrud2021", "eq. (19) and sec. 7.1", True))]
        out.append(p(head, "the cumulative incidence under (a_Y, a_D) uses the hazard of the event of interest with the treatment set to a_Y and the hazard of the competing event", "s" if self.K > 2 else "",
                     f" with the treatment set to a_D, averaged over {sp['rows']} covariate rows", " drawn without the truncation" if s.get("entry") is not None else " (equally spaced among those of the data)",
                     " with their drawn frailties" if self.frailty == "conditional" else "", ", with the sums above." if self.disc else ".",
                     src=cite("stensrud2020", "eq. (10)") if self.disc else cite("martinussen2020", "sec. 2.4")))
        if not self.disc:
            out.append(formula("P_1(t, a_Y, a_D) = E int_0^t exp{-H_1(s | a_Y, W) - H_2(s | a_D, W)} dH_1(s | a_Y, W)",
                               r"P_1(t, a_Y, a_D) = E \int_0^t \exp\{-\Lambda_1(s \mid a_Y, W) - \Lambda_2(s \mid a_D, W)\} \, d\Lambda_1(s \mid a_Y, W)"))
        if not sp["identified"]:
            out.append(p("The frailty is an unobserved common cause of the events: the separable effects are those of the generating model but are not identified from the covariates."))
        return out

    # ---- 6 and 7
    def reproduction(self):
        return [p(f"Call: {self.x.model_call}"),
                p(f"Random numbers: rng = {self.seed}. The generator is SplitMix64 of the C++ core: with 64-bit unsigned arithmetic, every output adds 0x9E3779B97F4A7C15 to the state and returns z = state after "
                  "z = (z xor (z >> 30)) * 0xBF58476D1CE4E5B9, z = (z xor (z >> 27)) * 0x94D049BB133111EB, z xor (z >> 31). A stream with seed s gives subject i the state v_i + 1, where v_i is the i-th output of "
                  "SplitMix64 started at s, taken modulo 2^52; the uniform numbers of the subject are U = (floor(w / 2^11) + 0.5) / 2^53 for the successive outputs w of SplitMix64 started at that state. "
                  "The stream k = 0 has the seed itself (modulo 2^31 - 1); the seed of stream k > 0 is the first output of SplitMix64 started at seed * 2^32 + k (seed taken modulo 2^32), modulo 2^31 - 1. Below, "
                  "seed_k denotes this number. The event times use k = 0, the covariates k = 1, the frailties k = 2, censoring mechanism j k = 100 + j, covariate j of the list when it has a formula k = 400 + j",
                  ", the entry times of the trial k = 30001" if self.trial is not None else "", ", the events with a change of arm k = 30002" if self.switching else "",
                  "; the streams of the intervals are named in the algorithm." if self.histories or self.continuous else ".", src=cite("steele2014")),
                p("With the same version of the package, the same call and seed give the same data. The R package SurvX gives the same data with seed = ", str(self.seed), " and rng = \"core\".",
                  " A function supplied by the user draws from its own generator, which this seed does not set: give it a generator with a fixed seed and report that seed too." if self.functions else "",
                  src=cite("morris2019", "sec. 4.1"))]

    def limitations(self):
        return [*([p("Functions supplied by the user are listed as code; the package does not know their distributions.")] if self.functions else []),
                *([p("The covariates were supplied as data; how they were obtained is not part of this description.")] if self.a.data is not None else []),
                *([p("The censoring is informative (it depends on the frailty of the event): estimators that assume independent censoring are biased on these data.")] if self.informative else []),
                p("This describes one data set. The aims, estimands, methods and performance measures of a simulation study, its number of repetitions and its Monte Carlo errors are to be reported by the user.",
                  src=cite("morris2019", "sec. 3"))]


# ---------------------------------------------------------------------------------------------- rendering
def tex(s):
    s = str(s).replace("\\", "\001")
    for ch in "&%$#_{}":
        s = s.replace(ch, "\\" + ch)
    for a, b in (("~", r"\textasciitilde{}"), ("^", r"\textasciicircum{}"), ("<", r"\textless{}"), (">", r"\textgreater{}"), ("|", r"\textbar{}"), ("\001", r"\textbackslash{}")):
        s = s.replace(a, b)
    return s


def markdown(s):
    return re.sub(r"([\\`*_<>|#\[\]])", r"\\\1", str(s))


def wrap(text, first=0, rest=0):
    return textwrap.wrap(re.sub(r"\s+", " ", text), width=99, initial_indent=" " * first, subsequent_indent=" " * rest, break_long_words=False, break_on_hyphens=False)


def render(sections, parameters, references, kind):
    title, out = "Data-generating mechanism of the simulated data", []
    out += [title, "=" * len(title)] if kind == "text" else [f"# {title}"] if kind == "markdown" else [f"\\section*{{{title}}}"]
    for i, (name, blocks) in enumerate(sections.items(), 1):
        out += ["", {"text": f"{i}. {name}", "markdown": f"## {i}. {name}", "latex": f"\\subsection*{{{i}. {name}}}"}[kind]]
        k = 0
        for b in blocks:
            if b["type"] == "math":
                out += [f"\\[ {b['latex']} \\]"] if kind == "latex" else ["", f"    {b['text']}"] if kind == "markdown" else wrap(b["text"], 6, 6)
                continue
            is_step = b["type"] == "step"
            k += is_step
            text = tex(b["text"]) if kind == "latex" else markdown(b["text"]) if kind == "markdown" else b["text"]
            if b["src"]:
                text += f" [{tex(b['src'][1]) if kind == 'latex' else b['src'][1]}]"
            if kind == "text":
                out += wrap((f"Step {k}. " if is_step else "") + text, 2, 10 if is_step else 2)
            else:
                out += ["", text if not is_step else f"\\paragraph{{Step {k}.}} {text}" if kind == "latex" else f"**Step {k}.** {text}"]
    rows = list(zip(*(parameters[k] for k in parameters.names)))
    if kind == "text":
        out += ["", "Parameters", *(f"  {a} [{b}] {c}: {d}" for a, b, c, d in rows), "", "References"]
        for r in references:
            out += wrap(r, 2, 4)
    elif kind == "markdown":
        out += ["", "## Parameters", "", "| component | element | parameter | value |", "|---|---|---|---|", *("| " + " | ".join(map(markdown, r)) + " |" for r in rows), "", "## References", "",
                *(f"- {markdown(r)}" for r in references)]
    else:
        out += ["", "\\subsection*{Parameters}", "\\begin{tabular}{llp{4cm}p{6cm}}", "\\hline", "component & element & parameter & value \\\\", "\\hline", *(" & ".join(map(tex, r)) + " \\\\" for r in rows),
                "\\hline", "\\end{tabular}", "", "\\subsection*{References}", "\\begin{itemize}", *(f"\\item {tex(r)}" for r in references), "\\end{itemize}"]
    return out


class SurvXSimDescription(Result):
    """The description made by :func:`sim_describe`: ``print()`` and ``str()`` give the text in the chosen ``format``, ``to_frame()`` the table of the parameters.

    Attributes: ``model_call``, ``format``, ``sections`` (the blocks of every section), ``parameters`` (component, element, parameter, value) and ``references``."""
    _r_class = "SurvXSimDescription"
    _slots = ("model_call", "format", "sections", "parameters", "references")

    def __repr__(self):
        return "\n".join(render(self.sections, self.parameters, self.references, self.format))

    __str__ = __repr__

    def summary(self):
        """The table of the parameters."""
        t = self.parameters
        return FitSummary(model_call=self.model_call, coefficients=t, tables={"parameters": t}, text=fmt.print_frame(t.names, [t[k] for k in t.names], [""] * len(t)).split("\n"))

    def to_frame(self):
        """The table of the parameters as a pandas data frame."""
        return self.parameters.to_frame()

    def _undefined_text(self, generic):
        if generic == "plot":
            return "plot() is not defined for the result of sim_describe(), which is a text; use print(), str() or to_frame()"
        return super()._undefined_text(generic)

    def _method_keys(self):
        return [k for k, v in BIB.items() if v[1] in self.references]


@public(format=("text", "markdown", "latex"))
def sim_describe(x, format="text"):
    """Describe how a simulated data set was generated.

    Writes the complete data-generating mechanism of a result of :func:`sim_surv`: the covariate distributions, the model of every event type with the parameter values used, the numbered
    algorithm, how the stored truth was computed, the random-number streams that reproduce the data, and the source of every step.

    Use it when a simulation has to be reported in a thesis or an article, checked by a second person, or re-implemented in other software.

    Use something else when only a short overview is wanted (``print()`` or ``summary()`` of the simulated data), or an HTML file with the data summary (:func:`report`).

    Parameters
    ----------
    x : SurvXSim
        A result of :func:`sim_surv`.
    format : {"text", "markdown", "latex"}
        Plain text, Markdown, or a LaTeX fragment that needs no package beyond the standard classes.

    Returns
    -------
    SurvXSimDescription
        ``str(d)`` is the text, to be written to a file; ``summary()`` and ``to_frame()`` give the table of the parameters (component, element, parameter, value); ``sections``, ``parameters``,
        ``references`` and ``format`` hold the content.

    Notes
    -----
    The text is built from the evaluated arguments that are stored with the data. With ``target`` the solved parameters are reported. Numbers have 15 significant digits. An argument for which
    no description exists stops the function, so that nothing is omitted silently. The structure follows the reporting of data-generating mechanisms and of seeds recommended by Morris, White
    and Crowther (2019); the aims, estimands, methods and performance measures of a whole study are left to the user.

    Interpreting the result. A source in square brackets is the work on which the step rests; "extension of the source" marks a step that goes beyond it and was checked by simulation. Together
    with the algorithm and the seeds the table of parameters determines the data.

    Messages and common problems. An object that is not a result of :func:`sim_surv` stops with its class.

    Works with. Every option of :func:`sim_surv`. A function supplied by the user is listed as code (its name where the code cannot be read, for example in an interactive session).

    Validation. The text and the table equal those of the R package for over 300 calls that cover the options, apart from the language of the examples. A re-implementation from the printed
    description alone rebuilt the data of 66 scenarios subject by subject.

    References
    ----------
    ``sx_references("sim_describe")``

    See Also
    --------
    sim_surv, report

    Examples
    --------
    >>> import survx
    >>> d = survx.sim_surv(n=200, causes=dict(baseline="weibull", rate=0.2, shape=1.2, formula="~ x", coef=0.5), covariates=dict(x=survx.sim_normal()),
    ...                    censoring=survx.cens_uniform(0, 8), rng=1)
    >>> list(survx.sim_describe(d).sections)[:3]
    ['Overview', 'Covariates', 'Model of the event times']
    """
    from .simulate import SurvXSim
    if not isinstance(x, SurvXSim):
        raise InvalidTypeError(f"sim_describe() takes the result of sim_surv(); an object of class '{type(x).__name__}' was given")
    d = Description(x)
    return SurvXSimDescription(model_call=x.model_call, format=format, sections=d.sections, parameters=d.parameters, references=d.references, _record=Record("sim_describe", {"format": format}))


def report_page(x):
    """The page of report(): the description of the generator and the summary of the data."""
    from . import __version__
    d, body = Description(x), []
    for i, (name, blocks) in enumerate(d.sections.items(), 1):
        body.append(f"<h2>{i}. {escape(name)}</h2>")
        k = 0
        for b in blocks:
            k += b["type"] == "step"
            body.append(f"<pre>{escape(b['text'])}</pre>" if b["type"] == "math" else "<p>" + (f"<b>Step {k}.</b> " if b["type"] == "step" else "") + escape(b["text"])
                        + (f" <span class='src'>[{escape(b['src'][1])}]</span>" if b["src"] else "") + "</p>")
    t = d.parameters
    return "\n".join(["<!DOCTYPE html><html><head><meta charset='utf-8'><title>SurvX simulation</title>",
                      "<style>body{font-family:system-ui,sans-serif;max-width:1100px;margin:2em auto;color:#222;line-height:1.5}table{border-collapse:collapse;font-size:13px;margin:1em 0}th,td{border-bottom:"
                      "1px solid #ddd;padding:4px 8px;text-align:left;vertical-align:top}pre{background:#f6f6f6;padding:.6em 1em;overflow-x:auto}.src{color:#666;font-size:90%}</style></head><body>",
                      "<h1>Data-generating mechanism of the simulated data</h1>", f"<p>survx {__version__} (Python), {datetime.datetime.now():%Y-%m-%d %H:%M}</p>", *body, "<h2>Parameters</h2>",
                      html_table({k: t[k] for k in t.names}), "<h2>Summary of the generated data</h2>", f"<pre>{escape(repr(x.summary()))}</pre>", "<h2>References</h2>",
                      *(f"<p>{escape(r)}</p>" for r in d.references), "</body></html>"])
