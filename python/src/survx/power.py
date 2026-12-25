"""sample_size_surv(), power_surv(), roc_power() and the class of their results (r/R/zzd-power.R, r/R/zzg-rocx.R)."""
import inspect
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import Unset, UnsetFloat, UnsetInt, _numbers, public
from ._design import check_power, hazard, increasing, number, positive, positive_one, rates_at, share, two_or_one, whole_number
from ._errors import ConvergenceError, InvalidInputError, InvalidTypeError, check
from ._evaluate import text
from ._lib import lib
from ._plot._figure import figure
from ._plot._forest import axis_of_ratios
from ._result import Result
from ._rng import resolve_seed
from ._settings import Record
from ._validate import numeric_vector, scalar
from .results import FitSummary, Table
from .roc import panel


def _short(v, digits=4):
    """format(signif(v, digits)) of one number."""
    return fmt.format_real([_ew.ew(_ew.SIGNIF, v, digits)], trim=True)[0]


class SurvXPower(Result):
    """A sample size or power calculation. Attributes: ``result`` (one row for each calculation), ``kind`` ("sample_size" or "power"), ``details`` (the intervals of the
    Lakatos model or the horizons of a design for restricted means, None otherwise), ``settings`` and ``model_call``."""
    _r_class = "SurvXPower"
    _slots = ("model_call", "kind", "settings", "result", "details")

    def _undefined_text(self, generic):
        return (f"{generic}() is not defined for the result of sample_size_surv(), power_surv() or roc_power(), which is a sample size or power calculation and not a regression "
                "model; use summary(), to_frame() and plot()")

    def _method_keys(self):
        s = self.settings
        if s["type"] == "roc":
            return ["hanley1982" if s["method"] == "hanley" else "obuchowski1997"]
        rmst = "klein2003" if s.get("rmst_estimator") == "km" else "royston_parmar2002"
        if s["method"] == "royston_parmar":
            return ["royston_parmar2013", rmst]
        if s["method"] == "simulation" and s["type"] == "rmst":
            return ["beyersmann2009", "royston_parmar2013", rmst]
        if s["method"] == "simulation":
            return ["beyersmann2009", *(["fine_gray1999", "beyersmann2012"] if s["type"] == "subdistribution" else []),
                    *(["lakatos1988"] if s["noncompliance"] > 0 or s["dropin"] > 0 or s["strata"] is not None else []),
                    *{"logrank": ["mantel1966"], "cox_score": ["cox1972", "klein2003"], "cox_wald": ["cox1972", "efron1977"], "gray": ["gray1988"],
                      "fg_wald": ["fine_gray1999"]}[s["test"]]]
        if s["method"] != "schoenfeld":
            return ["freedman1982" if s["method"] == "freedman" else "lakatos1988"]
        first = {"cause_specific": ["pintilie2002"], "subdistribution": ["latouche2004"]}.get(s["type"]) or (["hsieh_lavori2000"] if s["sd_x"] is not None or s["r2"] != 0 else [])
        return [*first, "schoenfeld1983"]

    def _lines(self):
        return _roc_lines(self) if self.settings["type"] == "roc" else _lines(self)

    def __repr__(self):
        return "\n".join([*self._lines(), "", *_render.method_lines(self._method_keys())])

    def summary(self):
        """The printed report with the tables behind it."""
        return FitSummary(model_call=self.model_call, coefficients=self.result, tables={"result": self.result, **({} if self.details is None else {"details": self.details})},
                          text=self._lines())

    def to_frame(self):
        """The table of the result as a pandas data frame."""
        return self.result.to_frame()

    @figure(omit=("shade", "alpha", "interval"), what=("n", "hr", "size_hr", "size_power"))
    def plot(self, d, what="n", grid=False):
        """The power against the size or the effect, and the size needed against the effect or the power, for the design in the first row of the result.

        Parameters
        ----------
        what : {"n", "hr", "size_hr", "size_power"}
            "n": power against the number of subjects (of events when the design has no number of subjects, of cases for :func:`roc_power`). "hr": power against the hazard
            ratio (the accuracy for :func:`roc_power`). "size_hr": the size needed against the hazard ratio (the accuracy). "size_power": the size needed against the power.
        reference : bool
            The lines of the planned power and of no effect.
        grid : bool
            Light grid lines.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        p, roc = (_roc_grid if self.settings["type"] == "roc" else _grid)(self, what), self.settings["type"] == "roc"
        d.series([p["ylab"]])
        ax, power = panel(d, grid), what in ("n", "hr")
        if power:
            d.reference_line(ax, y=p["point"][1])
            if what == "hr" and not roc:
                d.reference_line(ax, x=1)
            ax.set_ylim(-0.02, 1.02)
        for k, on in (("x", what in ("hr", "size_hr") and not roc), ("y", what == "size_hr")):          # ratios, and sizes from a handful to thousands
            if on and d.scale[k] is None:
                values = p[k][np.isfinite(p[k])]
                axis_of_ratios(ax, float(values.min()), float(values.max()), k)
        d.line(ax, 0, p["x"], p["y"])
        ax.plot(*([v] for v in p["point"]), "o", color="#D55E00", markersize=6, zorder=3)
        note = [f"power {_short(p['point'][1], 3)}"] if power else []
        note += ["no effect (hazard ratio 1)"] if what == "hr" and not roc else []
        d.texts(title=p["title"], subtitle=p["sub"][0].upper() + p["sub"][1:], xlab=p["xlab"], ylab=p["ylab"],
                caption="Point: the planned design." + (f" Dashed line{'s' if len(note) > 1 else ''}: {' and '.join(note)}." if note and d.on("reference") else ""))
        return Table({"x": p["x"], "y": p["y"]})


# ---------------------------------------------------------------------------------------------- sample size and power of a comparison of survival
TYPES = ("logrank", "cox", "cause_specific", "subdistribution", "rmst")
METHODS = ("schoenfeld", "freedman", "lakatos", "simulation", "royston_parmar")
INTEGRATION, ESTIMATORS = ("exact", "simpson"), ("rp", "km")
TESTS = ("logrank", "cox_score", "cox_wald", "gray", "fg_wald", "rmst")
METHOD, ALPHA = Unset("schoenfeld"), UnsetFloat(0.05)
SIDES, RATIO, NONE, EXACT = UnsetInt(2), UnsetInt(1), UnsetInt(0), Unset("exact")               # unlike the same values given by the user: with `design` only a given value counts
CHOICES = dict(type=TYPES, method=METHODS, integration=INTEGRATION, rmst_estimator=ESTIMATORS)
NAN = float("nan")
NO_HR = "hr is required: the hazard ratio of the experimental to the control group"


def _hazard_ratio(hr, hr_times, refuse=None):
    """hr and hr_times as lists; refuse: the message when a hazard ratio that changes with time is not available."""
    if hr is None:
        raise InvalidInputError(NO_HR)
    v = _numbers(hr)
    if not v or not all(math.isfinite(k) and k > 0 for k in v):
        raise InvalidInputError("hr must be positive finite numbers")
    if len(v) == 1 and hr_times is None:
        if v[0] == 1:
            raise InvalidInputError("hr must differ from 1")
        return v, None
    if refuse:
        raise InvalidInputError(refuse)
    t = _numbers(hr_times)
    if t is None or len(t) != len(v) or not all(map(math.isfinite, t)) or t[0] != 0 or not increasing(t):
        raise InvalidInputError("hr_times must start at 0, increase, and have one value per value of hr")
    return v, t


def _alpha(alpha):
    v = number(alpha, "alpha", 0, True, 1)
    if v >= 1:
        raise InvalidInputError("alpha must be between 0 and 1")
    return v


def _simulation_test(type, test, sd_x, r2, rho, strata):
    if test is None:
        return {"logrank": "logrank", "cox": "cox_wald", "cause_specific": "logrank", "subdistribution": "fg_wald", "rmst": "rmst"}[type]
    if not isinstance(test, str) or test not in TESTS:
        raise InvalidInputError("test must be one of " + ", ".join(f'"{k}"' for k in TESTS))
    ok = ("rmst",) if type == "rmst" else ("gray", "fg_wald") if type == "subdistribution" else ("cox_score", "cox_wald") if sd_x is not None else ("logrank", "cox_score", "cox_wald")
    if test not in ok:
        raise InvalidInputError(f'test = "{test}" does not apply to type = "{type}"{" with sd_x" if sd_x is not None else ""}; use ' + " or ".join(f'"{k}"' for k in ok))
    if (r2 != 0 or rho != 0) and test in ("logrank", "gray"):
        raise InvalidInputError(f'test = "{test}" cannot adjust for the correlated covariate of {"r2" if r2 != 0 else "rho"}; use '
                                + ('test = "fg_wald"' if type == "subdistribution" else 'test = "cox_wald" or "cox_score"'))
    return test


def _analysis_test(type, test, sd_x, r2, rho, strata):
    test = _simulation_test(type, test, sd_x, r2, rho, strata)
    if test == "fg_wald" and strata is not None:
        raise InvalidInputError('test = "fg_wald" has no strata; use test = "gray" (stratified) or give no strata')
    return test


NO_TEST = 'test is used with method = "simulation" only (the closed forms give the test they are derived for)'


def _settings(hr, type, method, alpha, sides, ratio, accrual, followup, survival, competing, prob_event, loss, noncompliance, dropin, hr_times, strata, rho, sd_x, r2, integration,
              intervals, test, nsim, rng, tau, rmst_estimator, phi_size, phi_reps):
    """The checked arguments of a design (.pw_settings)."""
    if type == "rmst" and method is METHOD:
        method = "royston_parmar"
    intervals = whole_number(intervals, "intervals", 1, 1e6, "1 and 1e+06")
    nsim = whole_number(nsim, "nsim", 10, 1e7, "10 and 1e+07")
    phi_size, phi_reps = whole_number(phi_size, "phi_size", 10, 1e7, "10 and 1e+07"), whole_number(phi_reps, "phi_reps", 2, 1e5, "2 and 1e+05")
    if type == "rmst":
        return _rmst_settings(hr, str(method), alpha, sides, ratio, accrual, followup, survival, competing, prob_event, loss, noncompliance, dropin, hr_times, strata, rho, sd_x, r2,
                              integration, test, nsim, rng, tau, rmst_estimator, phi_size, phi_reps)
    method = str(method)
    if method == "royston_parmar":
        raise InvalidInputError('method = "royston_parmar" is the method of type = "rmst" (Royston & Parmar 2013); use type = "rmst"')
    if tau is not None:
        raise InvalidInputError('tau is used with type = "rmst" only')
    sim = method == "simulation"
    lak = method == "lakatos" or sim                                                             # the features of the Lakatos model are simulated too
    hr, hr_times = _hazard_ratio(hr, hr_times, None if lak else "a hazard ratio that changes with time (hr with several values, hr_times) needs method = \"lakatos\" or "
                                 '"simulation"; the closed forms assume proportional hazards')
    if type != "logrank" and method not in ("schoenfeld", "simulation"):
        source = {"cox": "Schoenfeld 1983", "cause_specific": "Pintilie 2002", "subdistribution": "Latouche et al. 2004"}[type]
        raise InvalidInputError(f'type = "{type}" is computed by method = "schoenfeld" only ({source}) or by method = "simulation"')
    alpha, sides, ratio = _alpha(alpha), two_or_one(sides), number(ratio, "ratio", 0, True)
    rho = number(rho, "rho", -1, upper=1)
    if not -1 < rho < 1:
        raise InvalidInputError("rho must be between -1 and 1 (exclusive)")
    if rho != 0 and type != "subdistribution":
        raise InvalidInputError('rho (correlation with another covariate) is available for type = "subdistribution" (Latouche et al. 2004, eq. 5) only')
    r2 = number(r2, "r2", 0, upper=1)
    if r2 >= 1:
        raise InvalidInputError("r2 must be >= 0 and < 1")
    if r2 != 0 and type != "cox":
        raise InvalidInputError('r2 (squared multiple correlation with the other covariates) is available for type = "cox" (Hsieh & Lavori 2000) only; for type = '
                                '"subdistribution" use rho')
    prob = None if prob_event is None else _numbers(prob_event)
    if sd_x is not None:
        if type != "cox":
            raise InvalidInputError('sd_x (a covariate that is not two groups) is available for type = "cox" (Hsieh & Lavori 2000) only')
        sd_x = number(sd_x, "sd_x", 0, True)
        if ratio != 1:
            raise InvalidInputError("ratio has no meaning with sd_x (one covariate, no groups); leave it at 1")
        if prob is not None and len(prob) != 1:
            raise InvalidInputError("with sd_x, prob_event is one probability: that of an event in the whole sample (Hsieh & Lavori 2000)")
    competed = type in ("cause_specific", "subdistribution")
    if not competed and competing is not None:
        raise InvalidInputError('competing is used with type = "cause_specific" or "subdistribution" only')
    if method == "freedman" and ratio != 1:
        raise InvalidInputError('method = "freedman" is defined for equal groups (ratio = 1) only; use method = "schoenfeld"')
    accrual, loss = number(accrual, "accrual"), number(loss, "loss")
    noncompliance, dropin = number(noncompliance, "noncompliance"), number(dropin, "dropin")
    moves = noncompliance > 0 or dropin > 0
    if not lak and (moves or strata is not None):
        raise InvalidInputError('noncompliance, dropin and strata need method = "lakatos" or "simulation"')
    if sim and moves and (type == "subdistribution" or sd_x is not None):
        raise InvalidInputError("noncompliance and dropin move a subject between the hazards of the two groups (Lakatos 1988); they are not available "
                                + ("with sd_x (no groups)" if sd_x is not None else 'with type = "subdistribution"'))
    if not sim and type == "subdistribution" and loss > 0:
        raise InvalidInputError('loss is not available for type = "subdistribution": give the probability of an event in prob_event (Latouche et al. 2004 use the proportion of '
                                "events of the cause)")
    s = {"hr": hr, "hr_times": hr_times, "type": type, "method": method, "alpha": alpha, "sides": sides, "ratio": ratio, "q": share(ratio) if lak else None, "accrual": accrual,
         "loss": loss, "noncompliance": noncompliance, "dropin": dropin, "rho": rho, "r2": r2, "sd_x": sd_x, "integration": integration,
         **dict.fromkeys(("prob_event", "followup", "survival", "competing", "strata", "intervals", "test", "nsim", "seed"))}
    if sim:
        s["test"], s["nsim"], s["seed"] = _analysis_test(type, test, sd_x, r2, rho, strata), nsim, resolve_seed(rng)
    elif test is not None:
        raise InvalidInputError(NO_TEST)
    if prob_event is not None:
        if lak:
            raise InvalidInputError(f'method = "{method}" computes the probability of an event from survival; prob_event cannot be given')
        if survival is not None:
            raise InvalidInputError("give survival or prob_event, not both")
        if prob is None or len(prob) not in (1, 2) or not all(0 < k <= 1 for k in prob):
            raise InvalidInputError("prob_event must be one or two probabilities in (0, 1]")
        s["prob_event"] = prob * 2 if len(prob) == 1 else prob
        return s
    if survival is None and strata is None:
        if sim:
            raise InvalidInputError('method = "simulation" generates the trials from survival (or strata) and followup')
        return s                                                                                # only events or power from events can be computed
    if followup is None:
        raise InvalidInputError("followup is needed with survival")
    s["followup"] = number(followup, "followup")
    if accrual == 0 and s["followup"] == 0:
        raise InvalidInputError("accrual + followup must be positive")
    if lak:
        s["intervals"] = intervals
        if strata is not None:
            if survival is not None:
                raise InvalidInputError('with strata, give the hazards in strata["survival"], not in survival')
            if sd_x is not None:
                raise InvalidInputError("strata with sd_x is not available: give the hazard of the whole sample in survival")
            s["strata"] = _strata(strata)
            if competed:
                if competing is None:
                    raise InvalidInputError(f'type = "{type}" needs the hazard of the competing cause in competing')
                s["competing"] = hazard(competing, "competing")                                 # the same in every stratum
            return s
    s["survival"] = hazard(survival, "survival")
    if competed:
        if competing is None:
            raise InvalidInputError(f'type = "{type}" needs the hazard of the competing cause in competing (or prob_event)')
        s["competing"] = hazard(competing, "competing")
    return s


def _strata(strata):
    ok = isinstance(strata, dict) and "share" in strata and isinstance(strata.get("survival"), (list, tuple))
    part = _numbers(strata["share"]) if ok else None
    if not part or len(part) != len(strata["survival"]) or not all(math.isfinite(k) and k > 0 for k in part):
        raise InvalidInputError("strata must be a dict with share (positive numbers) and survival (a list with one hazard per stratum)")
    if _ew.ew(_ew.ABSDIFF, _core.reduce(_core.SUM, part), 1) > 1e-9:
        raise InvalidInputError('strata["share"] must sum to 1')
    return {"share": part, "survival": [hazard(h, f'strata["survival"][{i}]') for i, h in enumerate(strata["survival"])]}


def _rmst_settings(hr, method, alpha, sides, ratio, accrual, followup, survival, competing, prob_event, loss, noncompliance, dropin, hr_times, strata, rho, sd_x, r2, integration, test,
                   nsim, rng, tau, rmst_estimator, phi_size, phi_reps):
    if method not in ("royston_parmar", "simulation"):
        raise InvalidInputError('type = "rmst" is computed by method = "royston_parmar" (Royston & Parmar 2013) or by method = "simulation"')
    hr, hr_times = _hazard_ratio(hr, hr_times)
    curves = "the design of Royston & Parmar (2013) compares two groups from their survival curves"
    for name, given, why in (("competing", competing is not None, "no sample-size formula for the restricted mean time lost under competing risks is available"),
                             ("strata", strata is not None, curves), ("sd_x", sd_x is not None, "a restricted mean is compared between two groups, not along a covariate"),
                             ("r2", _numbers(r2) != [0.0], curves), ("rho", _numbers(rho) != [0.0], curves),
                             ("prob_event", prob_event is not None, "the restricted means are computed from survival"), ("noncompliance", _numbers(noncompliance) != [0.0], curves),
                             ("dropin", _numbers(dropin) != [0.0], curves)):
        if given:
            raise InvalidInputError(f'{name} is not available with type = "rmst": {why}')
    if survival is None:
        raise InvalidInputError('type = "rmst" needs the survival of the control group in survival and followup')
    alpha, sides, ratio, accrual, loss = _alpha(alpha), two_or_one(sides), number(ratio, "ratio", 0, True), number(accrual, "accrual"), number(loss, "loss")
    if followup is None:
        raise InvalidInputError("followup is needed with survival")
    followup = number(followup, "followup")
    total = _ew.ew(_ew.ADD, accrual, followup)
    if total <= 0:
        raise InvalidInputError("accrual + followup must be positive")
    if tau is None:
        raise InvalidInputError('type = "rmst" needs tau: the horizon of the restricted mean, a number in (0, accrual + followup], or "optimal"')
    if tau is not None and not (isinstance(tau, str) and tau == "optimal"):
        tau = _numbers(tau)
        if not tau or not all(math.isfinite(k) and k > 0 for k in tau):
            raise InvalidInputError('tau must be positive numbers or "optimal"')
        if any(k > total for k in tau):
            raise InvalidInputError(f"tau must not exceed accrual + followup ({text(total)}), the longest follow-up of the design")
    s = {"hr": hr, "hr_times": hr_times, "type": "rmst", "method": method, "alpha": alpha, "sides": sides, "ratio": ratio, "q": share(ratio), "accrual": accrual, "loss": loss,
         "noncompliance": 0, "dropin": 0, "rho": 0, "r2": 0, "sd_x": None, "integration": integration, "prob_event": None, "followup": followup,
         "survival": hazard(survival, "survival"), "competing": None, "strata": None, "intervals": None, "test": None, "nsim": None, "seed": None, "tau": tau,
         "rmst_estimator": rmst_estimator, "phi_size": phi_size, "phi_reps": phi_reps}
    if method == "simulation":
        s["test"], s["nsim"] = _analysis_test("rmst", test, None, 0, 0, None), nsim
    elif test is not None:
        raise InvalidInputError(NO_TEST)
    s["seed"] = resolve_seed(rng)
    return s


# ---- computation: every number by the core
def _pieces(*starts):
    """The start times of the pieces of several step functions together."""
    return np.unique(np.concatenate([np.asarray(k, dtype=np.float64) for k in starts if k is not None]))


def _constant(value, n):
    return np.full(n, value, dtype=np.float64) if value > 0 else None


def _event_probability(cut, haz, ncause, loss, s, sub_hr=1.0):
    out = np.empty(ncause)
    check(lib.sc_power_event_prob(len(cut), cut, haz, ncause, loss, s["accrual"], s["followup"], int(s["integration"] == "exact"), sub_hr, out), "probability of an event")
    return float(out[0])


def _event_probabilities(s):
    """Probabilities of an event of the compared cause by the analysis: control, experimental."""
    if s["prob_event"] is not None:
        return s["prob_event"]
    hr, h = s["hr"][0], s["survival"]
    if s["type"] in ("logrank", "cox"):
        cut, rate = np.array(h["cut"]), np.array(h["rate"])
        ls = _constant(s["loss"], len(cut))
        pc = _event_probability(cut, rate, 1, ls, s)
        if s["sd_x"] is not None:                                                               # Hsieh & Lavori (2000): the hazard of the whole sample
            return [pc, pc]
        return [pc, _event_probability(cut, _ew.ew(_ew.MUL, rate, hr), 1, ls, s)]
    cut = _pieces(h["cut"], s["competing"]["cut"])
    ls, r1, r2 = _constant(s["loss"], len(cut)), rates_at(h, cut), rates_at(s["competing"], cut)
    both = lambda a: np.ascontiguousarray(np.column_stack([a, r2])).reshape(-1)                 # row-major [piece, cause]
    pc = _event_probability(cut, both(r1), 2, ls, s)
    if s["type"] == "cause_specific":                                                           # Pintilie (2002): the hazard of the cause times hr
        return [pc, _event_probability(cut, both(_ew.ew(_ew.MUL, r1, hr)), 2, ls, s)]
    return [pc, _event_probability(cut, both(r1), 2, None, s, hr)]                               # Latouche et al. (2004): F1 = 1 - (1 - F0)^hr


ROW = ("power", "events", "n_total", "n_control", "n_experimental", "prob_control", "prob_experimental", "prob_event")
ROUNDED = ("events_rounded", "n_control_rounded", "n_experimental_rounded", "n_total_rounded")


def _closed_row(s, power, n, events):
    """One row by the closed forms (sc_power_size)."""
    pr = _event_probabilities(s) if s["prob_event"] is not None or s["survival"] is not None else None
    if pr is not None and pr[0] == 0 and pr[1] == 0:
        raise InvalidInputError("no event of the compared cause can occur by the analysis (check the hazards, accrual and followup)")
    if not math.isnan(n) and pr is None:
        raise InvalidInputError("the power for a number of subjects needs the probability of an event: give survival and followup, or prob_event")
    out = np.empty(10)
    pc, pe = pr or (NAN, NAN)
    check(lib.sc_power_size(int(s["method"] == "freedman"), s["hr"][0], s["ratio"], NAN if s["sd_x"] is None else s["sd_x"], s["rho"], s["r2"], s["alpha"], s["sides"],
                            power if math.isnan(events) and math.isnan(n) else NAN, events, n, pc, pe, out), "events")
    o = out.tolist()
    return dict(zip(ROW, (*o[:5], pc, pe, o[5]))), o[6:], None


def _lakatos(s, power, n):
    """The model of Lakatos (1988) on intervals of equal length over accrual + followup."""
    m = s["intervals"]
    w = _ew.ew(_ew.DIV, _ew.ew(_ew.ADD, s["accrual"], s["followup"]), m)
    k = np.arange(1, m + 1, dtype=np.float64)
    ends, starts, mid = (_ew.ew(_ew.MUL, _ew.ew(_ew.SUB, k, a), w) for a in (0, 1, 0.5))
    hr = np.full(m, s["hr"][0]) if s["hr_times"] is None else _core.step_at(s["hr_times"], s["hr"], mid)
    strata = s["strata"] or {"share": [1.0], "survival": [s["survival"]]}
    hC = np.concatenate([rates_at(h, mid) for h in strata["survival"]])
    K, ns = len(hC), len(strata["share"])
    entry = None                                                                               # uniform entry: share of each interval in [0, accrual]
    if s["accrual"] > 0:
        entry = _ew.ew(_ew.DIV, _ew.ew(_ew.SUB, _ew.ew(_ew.PMIN, ends, s["accrual"]), _ew.ew(_ew.PMIN, starts, s["accrual"])), s["accrual"])
    out, seq = np.empty(5), np.empty(K * 14)
    rc = lib.sc_power_lakatos(m, np.full(m, w), ns, np.array(strata["share"]), _ew.ew(_ew.MUL, hC, np.tile(hr, ns)), hC, *(np.full(K, s[a], dtype=np.float64) for a in
                              ("loss", "noncompliance", "dropin")), 0, entry, None, s["q"], s["alpha"], s["sides"], power, n, out, seq)
    if rc == -3:
        raise InvalidInputError("the model gives no deaths or no difference between the groups (check hr and the hazards)")
    if rc == -2:
        raise InvalidInputError("the hazards are too large for the length of the intervals: increase intervals")
    check(rc, "Lakatos model")
    seq = seq.reshape(K, 14)
    names = ("time", "control_lost", "control_dead", "control_on_experimental", "control_on_control", "experimental_lost", "experimental_dead", "experimental_on_experimental",
             "experimental_on_control", "gamma", "xi", "rho", "theta", "phi")
    return out.tolist(), {"stratum": np.repeat(np.arange(1, ns + 1), m), **{a: seq[:, j].copy() for j, a in enumerate(names)}}


def _lakatos_row(s, power, n):
    if s["survival"] is None and s["strata"] is None:
        raise InvalidInputError('method = "lakatos" needs survival (or strata) and followup')
    o, details = _lakatos(s, power, n)
    nt = o[1]
    row = dict(zip(ROW, (o[2], o[0], nt, _ew.ew(_ew.MUL, nt, _ew.ew(_ew.COMPLEMENT, s["q"])), _ew.ew(_ew.MUL, nt, s["q"]), o[4], o[3], _ew.ew(_ew.DIV, o[0], nt))))
    up = [_ew.ew(_ew.CEILING, row[k]) for k in ("events", "n_control", "n_experimental")]
    return row, [*up, _ew.ew(_ew.ADD, up[1], up[2])], details


RMST = ("tau", "rmst_control", "rmst_experimental", "rmst_difference", "rsdst_control", "rsdst_experimental", "phi_control", "phi_experimental", "n_total", "n_se", "power", "power_se",
        "failed", "n_control", "n_experimental")


def _rmst_horizons(s):
    if not isinstance(s["tau"], str):
        return np.array(s["tau"], dtype=np.float64)
    high = _ew.ew(_ew.ADD, s["accrual"], s["followup"])
    if s["accrual"] == 0:                                                                       # every subject is followed to the end
        return np.array([high])
    return _core.seq(s["followup"] if s["followup"] > 0 else _ew.ew(_ew.DIV, high, 51), high, 51)


def _rmst_row(s, power, n, phi):
    """One row of a design for restricted means by Royston & Parmar (2013); phi: given factors (curves)."""
    cut = _pieces(s["survival"]["cut"], s["hr_times"])
    h0, ls, taus = rates_at(s["survival"], cut), _constant(s["loss"], len(cut)), _rmst_horizons(s)
    hr = np.full(len(cut), s["hr"][0]) if s["hr_times"] is None else _core.step_at(s["hr_times"], s["hr"], cut)
    out, best = np.empty(15 * len(taus)), np.zeros(1, dtype=np.int32)
    rc = lib.sc_power_rmst(len(cut), cut, h0, hr, ls, s["ratio"], s["accrual"], s["followup"], len(taus), taus, s["alpha"], s["sides"], power, n, int(s["rmst_estimator"] == "km"),
                           s["phi_size"], s["phi_reps"], phi, s["seed"], out, best)
    if rc == -3:
        raise InvalidInputError("the two groups have the same restricted mean survival time at tau (check hr and tau)")
    if rc == -4:
        raise ConvergenceError("every Monte Carlo draw of the variance inflation failed (the spline model needs events in both groups); increase phi_size or use "
                               'rmst_estimator = "km"')
    check(rc, "restricted mean design")
    out = out.reshape(len(taus), 15)
    o = dict(zip(RMST, out[int(best[0])].tolist()))
    pr = [_event_probability(cut, h, 1, ls, s) for h in (h0, _ew.ew(_ew.MUL, h0, hr))]
    ev = _ew.ew(_ew.ADD, _ew.ew(_ew.MUL, o["n_control"], pr[0]), _ew.ew(_ew.MUL, o["n_experimental"], pr[1]))
    row = {**dict(zip(ROW, (o["power"], ev, o["n_total"], o["n_control"], o["n_experimental"], *pr, _ew.ew(_ew.DIV, ev, o["n_total"])))),
           **{k: o[k] for k in ("power_se", "n_se", *RMST[:8], "failed")}}
    up = [_ew.ew(_ew.CEILING, v) for v in (ev, o["n_control"], o["n_experimental"])]
    shown = ("tau", "rmst_difference", "phi_control", "phi_experimental", "n_total", "n_se", "power", "power_se")
    return row, [*up, _ew.ew(_ew.ADD, up[1], up[2])], {k: out[:, RMST.index(k)].copy() for k in shown} if len(taus) > 1 else None


def _closed_form_of(s):
    """The closed form of a simulated design, for comparison: the Schoenfeld family, Lakatos for the features only that model has, or None."""
    if s["type"] == "rmst":
        return "royston_parmar"
    if len(s["hr"]) > 1 or s["noncompliance"] > 0 or s["dropin"] > 0 or s["strata"] is not None:
        return "lakatos" if s["type"] in ("logrank", "cox") and s["sd_x"] is None and s["r2"] == 0 else None
    return None if s["type"] == "subdistribution" and s["loss"] > 0 else "schoenfeld"


def _simulated_row(s, power, n):
    closed = _closed_form_of(s)
    cf = _row({**s, "method": closed, "type": "logrank" if closed == "lakatos" else s["type"]}, power, n)[0] if closed else None
    if s["type"] == "rmst":
        s = {**s, "tau": [cf["tau"]]}                                                           # "optimal": the horizon of the closed form
    strata = s["strata"] or {"share": [1.0], "survival": [s["survival"]]}
    cut = _pieces(*(h["cut"] for h in strata["survival"]), s["competing"] and s["competing"]["cut"], s["hr_times"])
    m, ns = len(cut), len(strata["share"])
    out = np.empty(11)
    rc = lib.sc_power_sim({"cause_specific": 1, "subdistribution": 2}.get(s["type"], 0), TESTS.index(s["test"]), m, cut, ns, np.array(strata["share"]),
                          np.concatenate([rates_at(h, cut) for h in strata["survival"]]), None if s["competing"] is None else np.tile(rates_at(s["competing"], cut), ns),
                          np.full(m, s["hr"][0]) if s["hr_times"] is None else _core.step_at(s["hr_times"], s["hr"], cut),
                          *(_constant(s[a], m * ns) for a in ("loss", "noncompliance", "dropin")), s["q"], NAN if s["sd_x"] is None else s["sd_x"],
                          _ew.ew(_ew.SQRT, s["r2"]) if s["r2"] != 0 else float(s["rho"]), s["accrual"], s["followup"], s["alpha"], s["sides"], power, n,
                          cf["n_total"] if cf and math.isnan(n) else NAN, s["nsim"], s["tau"][0] if s["type"] == "rmst" else 0.0, int(s.get("rmst_estimator") == "km"), s["seed"], out)
    if rc == -5:
        raise InvalidInputError("no number of subjects up to 2^24 reaches the requested power in the simulation (check hr and the hazards)")
    check(rc, "simulation of the trial")
    o = out.tolist()
    nt, ne = o[7], o[8]
    nc = _ew.ew(_ew.SUB, nt, ne)
    row = {**dict(zip(ROW, (o[0], o[2], nt, nc, ne, NAN, NAN, _ew.ew(_ew.DIV, o[2], nt)))), "power_se": o[1], "events_q1": o[3], "events_median": o[4], "events_q3": o[5], "failed": o[6],
           "closed_form": NAN if cf is None else cf["n_total"] if math.isnan(n) else cf["power"], **({"tau": s["tau"][0]} if s["type"] == "rmst" else {})}
    return row, [_ew.ew(_ew.CEILING, o[2]), nc, ne, nt], None


def _row(s, power=NAN, n=NAN, events=NAN, phi=None):
    """One row of the result: its columns, the rounded numbers and the details (.pw_eval)."""
    if s["method"] == "royston_parmar":
        return _rmst_row(s, power if math.isnan(n) else NAN, n, phi)
    if s["method"] == "simulation":
        return _simulated_row(s, power if math.isnan(n) else NAN, n)
    if s["method"] == "lakatos":
        return _lakatos_row(s, power, n)
    return _closed_row(s, power, n, events)


def _object(call, kind, s, rows, given):
    names = list(rows[0][0])
    table = {k: np.array([r[0][k] for r in rows], dtype=np.float64) for k in names}
    if kind == "sample_size":
        table.update({k: np.array([r[1][j] for r in rows], dtype=np.float64) for j, k in enumerate(ROUNDED)})
    details = [r[2] for r in rows]
    if details[0] is not None:
        both = {k: np.concatenate([d[k] for d in details]) for k in details[0]}
        details = Table(both if len(rows) == 1 else {"row": np.repeat(np.arange(1, len(rows) + 1), [len(next(iter(d.values()))) for d in details]), **both})
    else:
        details = None
    return SurvXPower(model_call=call, kind=kind, settings=s, result=Table(table), details=details, _record=Record(call.split("(")[0], given, seed=s["seed"]))


def _short_all(v):
    """format(signif(v, 4)) of several numbers, separated by commas."""
    return ", ".join(fmt.format_real(np.atleast_1d(_ew.ew(_ew.SIGNIF, np.atleast_1d(v), 4))))


def _how(s, method):
    """The source of the numbers of a method, as printed."""
    if method == "schoenfeld":
        return {"cause_specific": "Pintilie 2002", "subdistribution": "Latouche et al. 2004"}.get(s["type"]) or (
            "Hsieh & Lavori 2000" if s["sd_x"] is not None or s["r2"] != 0 else "Schoenfeld 1983")
    if method == "royston_parmar":
        return f"Royston & Parmar 2013; variance inflation from {s['phi_reps']} draws of {s['phi_size']} subjects per group, {_estimator(s)}"
    if method == "simulation":
        return f"simulation of {s['nsim']} trials; analysis: {_test(s)}"
    return {"freedman": "Freedman 1982", "lakatos": "Lakatos 1988 Markov model"}[method]


def _estimator(s):
    return "Kaplan-Meier integration" if s["rmst_estimator"] == "km" else "Royston-Parmar model with 3 df per group"


def _test(s):
    if s["test"] == "rmst":
        return f"difference of the restricted means at tau ({_estimator(s)})"
    return {"logrank": "log-rank test", "cox_score": "score test of the Cox model", "cox_wald": "Wald test of the Cox model", "gray": "Gray's test",
            "fg_wald": "Wald test of the Fine-Gray model, robust variance"}[s["test"]]


def _title(x):
    s, one, size = x.settings, x.settings["sd_x"] is not None, x.kind == "sample_size"
    what = {"rmst": "the difference of the restricted mean survival times", "cause_specific": "the cause-specific hazard of the compared cause",
            "subdistribution": "the subdistribution hazard of the compared cause"}.get(s["type"])
    if what is None and s["method"] == "simulation":
        what = "the effect of one covariate" if one else "a comparison of survival"
    elif what is None:
        what = "the log-rank test" if s["type"] == "logrank" else "the score test of one covariate of the Cox model" if one else "the score test of the Cox model"
    hr = _short_all(s["hr"]) + ("" if len(s["hr"]) == 1 else f" from times {', '.join(fmt.format_real(s['hr_times']))}")
    level, r2 = f"{_sided(s)} {text(s['alpha'])}", f"; R-squared with the other covariates {text(s['r2'])}" if s["r2"] != 0 else ""
    out = [f"{'Sample size' if size else 'Power'} for {what} ({_how(s, s['method'])})"]
    if one:
        out.append(f"  hazard ratio per unit of the covariate {hr}; standard deviation of the covariate {_short(s['sd_x'])}; {level}{r2}")
    else:
        out.append(f"  hazard ratio (experimental / control) {hr}; {level}; allocation {text(s['ratio'])}:1 (experimental:control)"
                   + (f"; correlation with another covariate {text(s['rho'])}" if s["rho"] != 0 else "") + r2)
    if s["followup"] is not None:
        rates = "".join(f"; {word} hazard {_short(s[k])}" for k, word in (("loss", "loss"), ("noncompliance", "noncompliance"), ("dropin", "drop-in")) if s[k] > 0)
        out.append(f"  entry over {text(s['accrual'])}, further follow-up {text(s['followup'])}{rates}" + (f"; {len(s['strata']['share'])} strata" if s["strata"] else "")
                   + ("" if s["method"] in ("lakatos", "simulation") else f"; probability of an event by {s['integration']}{' integration' if s['integration'] == 'exact' else chr(39) + 's rule'}"))
    if s["type"] == "rmst":
        tau, goal = s["tau"], "minimise the number of subjects" if size else "maximise the power"
        if isinstance(tau, str):
            end = _ew.ew(_ew.ADD, s["accrual"], s["followup"])
            low = s["followup"] if s["followup"] > 0 else _ew.ew(_ew.DIV, end, 51)
            out.append(f"  restricted mean up to tau chosen to {goal} on 51 points from {_short(low)} to {_short(end)} (Royston & Parmar 2013)")
        else:
            out.append(f"  restricted mean up to tau {_short(tau[0]) if len(tau) == 1 else f'chosen to {goal} among {len(tau)} given values'}")
    return out


def _lines(x):
    s, r, size = x.settings, x.result, x.kind == "sample_size"
    num, method = _render.num, s["method"]
    groups = () if s["sd_x"] is not None else ("n_control", "n_experimental")
    table = {"power": num(r["power"]), **({"power_se": num(r["power_se"])} if method == "simulation" or method == "royston_parmar" and not size else {}),
             **{k: num(r[k], 1) for k in ("events", *groups, "n_total")}, **({"n_se": num(r["n_se"], 1)} if method == "royston_parmar" and size else {}), "prob_event": num(r["prob_event"])}
    out = [*_title(x), "", *_render.table_lines(table)]
    finite = np.isfinite(r["n_total"])
    if size and finite.all():
        out += ["", "Rounded up (each group separately):" if groups else "Rounded up:",
                *_render.table_lines({"power": num(r["power"]), **{k: fmt.format_real(r[k + "_rounded"]) for k in ("events", *groups, "n_total")}})]
    if not finite.any():
        out += ["", "Numbers of subjects need the probability of an event: give survival and followup, or prob_event."]
    seed = f'Random numbers: rng = "core", seed {s["seed"]}.'
    if method == "royston_parmar":
        three = lambda k: "; ".join(f"{word} {_short_all(r[f'{k}_{word}'])}" for word in ("control", "experimental"))
        out += ["", f"Horizon tau: {_short_all(r['tau'])}", f"Restricted mean survival time: {three('rmst')}; difference {_short_all(r['rmst_difference'])}",
                f"Restricted standard deviation: {three('rsdst')}",
                f"Variance inflation by censoring (phi): {three('phi')}; failed Monte Carlo draws {', '.join(fmt.format_real(r['failed']))}",
                "n_se: Monte Carlo standard error of n_total; power_se in power_surv() is that of the power." if size else
                "power_se: Monte Carlo standard error of the power from the draws of phi.", seed]
    if method == "simulation":
        if s["type"] == "rmst":
            out += ["", f"Horizon tau: {_short_all(r['tau'])}"]
        closed = _closed_form_of(s)
        spread = "; ".join(", ".join(v) for v in zip(*(num(r[k], 1) for k in ("events_q1", "events_median", "events_q3"))))
        out += ["", f"Events per simulated trial (quartiles): {spread}", f"Trials whose analysis failed (counted as not rejected): {', '.join(fmt.format_real(r['failed']))}",
                "No closed form applies to this design." if closed is None else
                f"Closed form for the same design ({_how(s, closed)}): {'n_total' if size else 'power'} {', '.join(num(r['closed_form'], 1 if size else 3))}", seed]
    return out


# ---- the curves of the figures, for the first row of the result (.pw_plot_spec)
def _grid(x, what):
    s, r = x.settings, {k: float(v[0]) for k, v in x.result.to_dict().items()}
    by_events = not math.isfinite(r["n_total"])
    unit, base = ("Number of events", r["events"]) if by_events else ("Total number of subjects", r["n_total"])
    needed = what in ("size_hr", "size_power")
    if needed and s["method"] not in ("schoenfeld", "freedman", "lakatos"):
        raise InvalidInputError(f'plot(what = "{what}") draws the size needed on a grid and is available for the closed-form methods (schoenfeld, freedman, lakatos); this result was '
                                f'computed by method = "{s["method"]}". Use what = "n" or what = "hr" for the power')
    if what in ("hr", "size_hr") and len(s["hr"]) > 1:
        raise InvalidInputError(f'plot(what = "{what}") needs a constant hazard ratio; this design has a hazard ratio that changes with time')
    test = {"logrank": "log-rank test", "cox": "score test of the Cox model", "cause_specific": "cause-specific hazard", "subdistribution": "subdistribution hazard",
            "rmst": "restricted mean survival time"}[s["type"]]
    sub = f"{test}; {_how(s, s['method'])}; {_sided(s)} = {text(s['alpha'])}"
    if s["sd_x"] is None:
        sub += f"; hazard ratio {_short(s['hr'][0]) if len(s['hr']) == 1 else 'changing with time'}"
    phi = None
    if s["type"] == "rmst":
        s = {**s, "tau": [r["tau"]]}                                                             # the horizon of the result, not chosen again
        if s["method"] == "royston_parmar" and what == "n":
            phi = np.array([r["phi_control"], r["phi_experimental"]])                            # the same factors for every n

    def power_at(s, v):
        return _row(s, **{"events" if by_events else "n": v}, phi=phi)[0]["power"]

    def size_at(s, p):
        o = _row(s, power=p)[0]
        return o["n_total"] if math.isfinite(o["n_total"]) else o["events"]

    def ratios(low, points):
        lh = _ew.ew(_ew.LOG, s["hr"][0])
        return _ew.ew(_ew.EXP, _core.seq(_ew.ew(_ew.MUL, lh, 2), _ew.ew(_ew.MUL, lh, low), points))
    points = 12 if s["method"] in ("simulation", "royston_parmar") else 40
    hr_label = "Hazard ratio " + ("(experimental over control)" if s["sd_x"] is None else "per unit of the covariate")
    if what == "n":
        g = _core.seq(_ew.ew(_ew.MUL, base, 0.2), _ew.ew(_ew.MUL, base, 2), points)
        return {"x": g, "y": np.array([power_at(s, v) for v in g.tolist()]), "xlab": unit, "ylab": "Power", "title": f"Power against the {unit.lower()}", "sub": sub,
                "point": (base, r["power"])}
    if what == "hr":
        g = ratios(0.05, points)
        return {"x": g, "y": np.array([power_at({**s, "hr": [h]}, base) for h in g.tolist()]), "xlab": hr_label, "ylab": "Power", "title": "Power against the hazard ratio", "sub": sub,
                "point": (s["hr"][0], r["power"])}
    if what == "size_hr":
        g = ratios(0.4, 30)
        return {"x": g, "y": np.array([size_at({**s, "hr": [h]}, r["power"]) for h in g.tolist()]), "xlab": hr_label, "ylab": unit, "title": f"{unit} needed against the hazard ratio",
                "sub": f"{sub}; power {_short(r['power'], 3)}", "point": (s["hr"][0], base)}
    g = _core.seq(0.5, 0.99, 30)
    return {"x": g, "y": np.array([size_at(s, p) for p in g.tolist()]), "xlab": "Power", "ylab": unit, "title": f"{unit} needed against the power", "sub": sub, "point": (r["power"], base)}


# ---- the two functions
PLAN = ("type", "method", "competing", "prob_event", "noncompliance", "dropin", "hr_times", "strata", "rho", "sd_x", "r2", "intervals", "test", "nsim", "rng", "tau", "rmst_estimator",
        "phi_size", "phi_reps")


def _sequential(fn, given):
    """The arguments given with `design`; those that a sequential design does not take stop."""
    wrong = [k for k in PLAN if k in given]
    if wrong:
        raise InvalidInputError(f"{fn}(): design is a group-sequential design of the log-rank statistic with proportional hazards; {', '.join(wrong)} cannot be combined with it")
    return {k: given[k] for k in ("alpha", "sides", "ratio", "accrual", "followup", "survival", "loss", "integration") if k in given}


def _given(fn, values):
    """The arguments whose value is not the default object."""
    p = inspect.signature(fn).parameters
    return {k: v for k, v in values.items() if v is not p[k].default}


def _call(fn, given):
    return f"{fn}({', '.join(f'{k}={v!r}' for k, v in given.items())})"


@public(**CHOICES)
def sample_size_surv(power=0.8, hr=None, type="logrank", method=METHOD, alpha=ALPHA, sides=SIDES, ratio=RATIO, accrual=NONE, followup=None, survival=None, competing=None, prob_event=None, loss=NONE,
                     noncompliance=0, dropin=0, hr_times=None, strata=None, rho=0, sd_x=None, r2=0, integration=EXACT, intervals=100, test=None, nsim=1000, rng=None, tau=None,
                     rmst_estimator="rp", phi_size=10000, phi_reps=50, design=None):
    """Sample size of a comparison of survival or of a competing risk.

    Gives the number of events and of subjects needed to detect a hazard ratio with a given power (:func:`power_surv`: the power for a given size). Both compare an
    experimental with a control group, or test one covariate of a Cox model (`sd_x`):

    * ``type="logrank"``: the log-rank test, by the formula of Schoenfeld (1983, eq. 1), that of Freedman (1982, formula 2) or the Markov model of Lakatos (1988);
    * ``type="cox"``: the score test of the Cox model (Schoenfeld 1983, eq. 1), also for a covariate that is not two groups (`sd_x`) and adjusted for correlated covariates
      (`r2`; Hsieh and Lavori 2000, eq. 2);
    * ``type="cause_specific"``: the cause-specific hazard of one cause in the presence of a competing cause (Pintilie 2002, eq. 3-7);
    * ``type="subdistribution"``: the subdistribution hazard of one cause (Latouche, Porcher and Chevret 2004, eq. 4-5);
    * ``type="rmst"``: the difference of the restricted mean survival times at a horizon `tau` (Royston and Parmar 2013, eq. 3-5).

    With ``method="simulation"`` every type is computed by simulating the trial many times and analysing each simulated trial with the planned `test`.

    Use it when a trial or a cohort study with a time-to-event outcome is being planned: how many events and subjects are needed for a given power.

    Use something else when the analysis will compare the risk at one time or the restricted mean time lost to one cause under competing risks: no formula here covers
    them, and a simulation of the planned analysis (:func:`fixed_time_test` or :func:`rmtl` on simulated data) is the usual approach. After the trial the power of the
    observed data is not informative: report the estimate with its confidence interval. A trial with several planned analyses needs :func:`gs_design`, also available
    here as `design`.

    Parameters
    ----------
    power : float or sequence of floats
        Power of the test, larger than ``alpha / sides``; one row of the result for each value. One number with `design`.
    hr : float or sequence of floats
        Required. Hazard ratio of the experimental to the control group (of the subdistribution or cause-specific hazards for these types). It may change with time with
        ``method="lakatos"`` or ``"simulation"`` and with ``type="rmst"``: several values with their start times in `hr_times`. With `sd_x`: the hazard ratio for a change
        of one unit of the covariate.
    type : {"logrank", "cox", "cause_specific", "subdistribution", "rmst"}
        What is compared.
    method : {"schoenfeld", "freedman", "lakatos", "simulation", "royston_parmar"}
        "freedman" (equal allocation) and "lakatos" for the log-rank test only, "simulation" for every type, "royston_parmar" for ``type="rmst"`` only and its default.
    alpha : float
        Type I error of the test.
    sides : {2, 1}
        Two-sided or one-sided test.
    ratio : float
        Subjects in the experimental group for each subject in the control group.
    accrual : float
        Length of the period of uniform entry.
    followup : float, optional
        Further follow-up after the end of entry; the analysis is at ``accrual + followup``. Needed with `survival`.
    survival : float or dict, optional
        Hazard of the compared event in the control group: a constant rate, or a dict with one of ``rate`` (with ``cut``, the start times of the pieces, the first 0),
        ``median`` (of an exponential distribution), or ``time`` and ``surv`` (survival probabilities; constant hazard between the times). With `sd_x`: that of the whole
        sample.
    competing : float or dict, optional
        Hazard of the competing cause in the same forms, the same in both groups and all strata; "cause_specific" and "subdistribution" only.
    prob_event : float or two floats, optional
        Probability of an event of the compared cause by the analysis instead of `survival`: one value or two (control, experimental); one with `sd_x`.
    loss : float
        Constant hazard of loss to follow-up; not with ``type="subdistribution"`` unless the trial is simulated.
    noncompliance, dropin : float
        Constant hazards of moving from the experimental to the control treatment and from the control to the experimental treatment; "lakatos" and "simulation" only.
    hr_times : sequence of floats, optional
        Start times of the pieces of a hazard ratio that changes with time, the first 0.
    strata : dict, optional
        ``share`` (proportions that sum to 1) and ``survival`` (a list with the control hazard of each stratum); "lakatos" and "simulation" only, the test is stratified.
    rho : float
        ``type="subdistribution"`` only: correlation of the group with another covariate of the model; the events are multiplied by ``1 / (1 - rho^2)``.
    sd_x : float, optional
        ``type="cox"`` only: standard deviation of a covariate that is not two groups; `ratio` does not apply and the result has no group sizes.
    r2 : float
        ``type="cox"`` only: squared multiple correlation of the compared covariate with the others; the events are multiplied by ``1 / (1 - r2)``.
    integration : {"exact", "simpson"}
        Probability of an event under uniform entry: exact integral, or Simpson's rule of Schoenfeld (1983, eq. 2), which reproduces published tables.
    intervals : int
        Number of intervals of equal length of the model of Lakatos (1 to 1e6).
    test : {"logrank", "cox_score", "cox_wald", "gray", "fg_wald", "rmst"}, optional
        ``method="simulation"`` only: the analysis of each simulated trial. None: the test of the closed form ("logrank" for the types "logrank" and "cause_specific",
        "cox_wald" for "cox", "fg_wald" for "subdistribution", "rmst" for "rmst"). With `r2` or `rho` only the regression tests apply.
    nsim : int
        Number of simulated trials (10 to 1e7).
    rng : int or numpy.random.Generator
        Required with ``method="simulation"`` and ``"royston_parmar"``, without effect otherwise.
    tau : float, sequence of floats or "optimal"
        Required with ``type="rmst"``: the horizon of the restricted mean in (0, accrual + followup]; several values, or "optimal" (51 values from `followup` to
        ``accrual + followup``): the one with the fewest subjects (largest power) is used.
    rmst_estimator : {"rp", "km"}
        ``type="rmst"`` only: the analysis of each group, a Royston-Parmar model with 3 degrees of freedom or the integral of the Kaplan-Meier curve.
    phi_size, phi_reps : int
        ``method="royston_parmar"``: subjects per group in each Monte Carlo draw of the variance inflation (10 to 1e7), and number of draws (2 to 1e5).
    design : SurvXGSDesign, optional
        A design of :func:`gs_design`: the analyses, spending functions, futility rule and margin are its own, and the result is a group-sequential design for the `hr`,
        `power`, `alpha`, `ratio`, `survival`, `accrual`, `followup`, `loss` and `integration` given here; those not given are those of the design. Arguments of other types
        or methods stop.

    Returns
    -------
    SurvXPower
        ``result`` has one row for each power: ``power``, ``events``, ``n_total``, ``n_control``, ``n_experimental`` (not rounded), the probabilities of an event and the
        numbers rounded up, each group separately (``*_rounded``). A simulation adds ``power_se``, the quartiles of the events, ``failed`` and ``closed_form``; restricted
        means add ``tau``, the means, standard deviations and variance inflations of the groups and ``n_se``. ``details`` holds the intervals of the Lakatos model or the
        horizons of ``tau="optimal"``. ``plot()`` draws the power or the size needed. With `design` a SurvXGSDesign.

    Notes
    -----
    Schoenfeld gives the events ``(z_alpha + z_beta)^2 / (p (1 - p) log(hr)^2)``, Freedman ``(z_alpha + z_beta)^2 (1 + hr)^2 / (1 - hr)^2`` for equal groups; the subjects are the
    events divided by the probability of an event averaged over the groups. The incidence of the experimental group is ``1 - (1 - F0)^hr`` for the subdistribution hazard.
    With `sd_x` the variance ``p (1 - p)`` is replaced by that of the covariate. The model of Lakatos follows the subjects at risk on each treatment through short intervals and
    allows loss, noncompliance, drop-in, hazard ratios that change with time and strata (his equation 7).

    A simulated trial is generated from the cause-specific hazards (Beyersmann et al. 2009, section 3.2), for the subdistribution hazard by the mixture of Fine and Gray (1999,
    section 5). A trial whose analysis fails counts as not rejected. The size is the smallest one whose simulated power reaches `power`, every step with the same trials.

    For restricted means the size is that of a comparison of two means with the restricted standard deviations multiplied by factors for the censoring before `tau`, which are
    estimated by Monte Carlo (Royston and Parmar 2013, eq. 2-5).

    Interpreting the result. ``events`` determines the power of the log-rank and Cox tests, so a trial is usually run until this number is reached; ``n_total`` is the number of
    subjects expected to produce it under the assumed hazards, entry and follow-up. The rounded numbers are the ones to report. Try a range of assumptions. For restricted means
    the trial is planned on ``n_total`` and analysed at ``tau``.

    Assumptions and how to check them. The formulas of Schoenfeld and Freedman assume proportional hazards; for an effect that starts late or fades use "lakatos" or "simulation"
    with `hr_times`. The hazards come from earlier studies, and entry is uniform; otherwise give `prob_event`.

    References
    ----------
    Beyersmann J, Latouche A, Buchholz A, Schumacher M (2009) Simulating competing risks data in survival analysis. Statistics in Medicine 28:956-971.

    Freedman LS (1982) Tables of the number of patients required in clinical trials using the logrank test. Statistics in Medicine 1:121-129.

    Hsieh FY, Lavori PW (2000) Sample-size calculations for the Cox proportional hazards regression model with nonbinary covariates. Controlled Clinical Trials 21:552-560.

    Lakatos E (1988) Sample sizes based on the log-rank statistic in complex clinical trials. Biometrics 44:229-241.

    Latouche A, Porcher R, Chevret S (2004) Sample size formula for proportional hazards modelling of competing risks. Statistics in Medicine 23:3263-3274.

    Pintilie M (2002) Dealing with competing risks: testing covariates and calculating sample size. Statistics in Medicine 21:3317-3324.

    Royston P, Parmar MKB (2013) Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome.
    BMC Medical Research Methodology 13:152.

    Schoenfeld DA (1983) Sample-size formula for the proportional-hazards regression model. Biometrics 39:499-503.

    All references: ``sx_references("sample_size_surv")``.

    See Also
    --------
    power_surv, logrank_test, cox, csc, fg, rmst, parsurv

    Examples
    --------
    >>> import survx
    >>> r = survx.sample_size_surv(power=0.8, hr=0.7, accrual=2, followup=3, survival={"median": 4})
    >>> int(r.result["events_rounded"][0])
    247
    >>> ax = r.plot()
    """
    values = dict(locals())
    given = _given(sample_size_surv, values)
    power, hr, design = values.pop("power"), values["hr"], values.pop("design")
    call = _call("sample_size_surv", given)
    if design is not None:
        if hr is None:
            raise InvalidInputError(NO_HR)
        plan = _sequential("sample_size_surv", given)
        if len(positive(power, "power", True)) != 1:
            raise InvalidInputError("with design, power must be one number")
        from .gs_design import size_of_design
        return size_of_design(call, design, hr, positive(power, "power", True)[0], plan, given)
    s = _settings(**values)
    power = positive(power, "power", True)
    check_power(power, s["alpha"], s["sides"])
    return _object(call, "sample_size", s, [_row(s, power=p) for p in power], given)


@public(**CHOICES)
def _plan(hr=None, type="logrank", method=METHOD, alpha=ALPHA, sides=SIDES, ratio=RATIO, accrual=NONE, followup=None, survival=None, competing=None, prob_event=None, loss=NONE, noncompliance=0, dropin=0,
          hr_times=None, strata=None, rho=0, sd_x=None, r2=0, integration=EXACT, intervals=100, test=None, nsim=1000, rng=None, tau=None, rmst_estimator="rp", phi_size=10000,
          phi_reps=50, design=None):
    """The arguments that power_surv() passes on, checked as those of sample_size_surv()."""
    return dict(locals())


@public()
def power_surv(n=None, events=None, hr=None, **kwargs):
    """Power of a comparison of survival or of a competing risk for a given size.

    The counterpart of :func:`sample_size_surv`, with the same types, methods and assumptions: the power for a total number of subjects, or of events.

    Use it when the size of a study with a time-to-event outcome is given and its power is asked.

    Use something else when the size is to be found (:func:`sample_size_surv`), or when the study is finished: the power of the observed data is not informative.

    Parameters
    ----------
    n : float or sequence of floats, optional
        Total number of subjects (both groups); one row of the result for each value.
    events : float or sequence of floats, optional
        Total number of events of the compared cause instead of `n`; not with ``method="lakatos"`` or ``"simulation"``, nor with ``type="rmst"``.
    hr : float or sequence of floats
        Required. The hazard ratio, as in :func:`sample_size_surv`.
    **kwargs
        The other arguments of :func:`sample_size_surv` except `power`. With `design`, `n`, `events` and `hr` are one number each, and `alpha` and `sides` are those of the design.

    Returns
    -------
    SurvXPower
        As that of :func:`sample_size_surv` without the rounded numbers; a simulation and a design for restricted means add ``power_se``. With `design` a SurvXGSDesign.

    Notes
    -----
    The methods, their assumptions and the literature are described in :func:`sample_size_surv`.

    Interpreting the result. The power is the probability that the test rejects when the assumed hazard ratio and hazards are true. From a simulation it is an estimate with the
    Monte Carlo standard error ``power_se`` (about 0.013 at power 0.8 with 1000 trials).

    References
    ----------
    Schoenfeld DA (1983) Sample-size formula for the proportional-hazards regression model. Biometrics 39:499-503.

    All references: ``sx_references("power_surv")``.

    See Also
    --------
    sample_size_surv, gs_design

    Examples
    --------
    >>> import survx
    >>> r = survx.power_surv(n=[400, 600], hr=0.7, accrual=2, followup=3, survival={"median": 4})
    >>> r.result["power"].round(2).tolist()
    [0.66, 0.83]
    """
    names = list(inspect.signature(_plan).parameters)
    wrong = [k for k in kwargs if k not in names]
    if wrong:
        raise InvalidTypeError(f"power_surv(): unknown arguments: {', '.join(wrong)}")
    if (n is None) == (events is None):
        raise InvalidInputError("give exactly one of n and events")
    values = _plan(hr=hr, **kwargs)
    given = {k: v for k, v in (("n", n), ("events", events), ("hr", hr)) if v is not None} | {k: values[k] for k in kwargs}
    call, design = _call("power_surv", given), values.pop("design")
    if design is not None:
        plan = _sequential("power_surv", _given(_plan, values))
        if "alpha" in plan or "sides" in plan:
            raise InvalidInputError("alpha and sides are those of design; make a design with the values you need")
        if hr is None:
            raise InvalidInputError(NO_HR)
        one = {}
        for k, v in (("hr", hr), ("n", n), ("events", events)):
            one[k] = None if v is None and k != "hr" else positive_one(v, k, f"with design, {k} must be one number")
        from .gs_design import power_of_design
        return power_of_design(call, design, one["hr"], one["n"], one["events"], plan, given)
    s = _settings(**values)
    if n is not None:
        rows = [_row(s, n=v) for v in positive(n, "n")]
    else:
        if s["type"] == "rmst":
            raise InvalidInputError('events cannot be given with type = "rmst": the power of a comparison of restricted means depends on the number of subjects; give n')
        if s["method"] in ("lakatos", "simulation"):
            raise InvalidInputError(f'events cannot be given with method = "{s["method"]}", '
                                    + ("whose model gives the events from n" if s["method"] == "lakatos" else "which simulates trials of a given number of subjects") + "; give n")
        rows = [_row(s, events=v) for v in positive(events, "events")]
    return _object(call, "power", s, rows, given)


# ---------------------------------------------------------------------------------------------- tests of ROC indices
DESIGN = {"one": "one ROC curve against a fixed value", "independent": "two ROC curves, independent samples", "paired": "two ROC curves, paired tests"}
HOW = {"obuchowski": "Obuchowski & McClish 1997", "hanley": "Hanley & McNeil 1982"}
NAME = {"auc": "AUC", "pauc": "Partial area", "sensitivity": "Sensitivity"}


def _sided(s):
    return f"{'two' if s['sides'] == 2 else 'one'}-sided alpha"


def _index(s):
    if s["index"] == "auc":
        return "area under the curve"
    if s["index"] == "pauc":
        return f"partial area (false positive rates {text(s['fpr'][0])} to {text(s['fpr'][1])})"
    return f"sensitivity at false positive rate {text(s['fpr'][0])}, tested on the normal quantile scale"


def _roc_lines(x):
    s, r = x.settings, x.result
    one = s["design"] == "one"
    return [f"{'Sample size' if x.kind == 'sample_size' else 'Power'} for {DESIGN[s['design']]} ({HOW[s['method']]})",
            f"  index: {_index(s)}; {'null value' if one else 'first test'} {_short(s['null'])}; {'alternative' if one else 'second test'} {_short(r['auc'][0])}"
            + (" (detectable)" if s["solve"] == "auc" else ""),
            f"  {_sided(s)} {text(s['alpha'])}; {text(s['ratio'])} controls per case"
            + (f"; correlations (controls, cases) {', '.join(fmt.format_real(s['correlation']))}" if s["correlation"] is not None else ""), "",
            *_render.table_lines({"power": _render.num(r["power"]), **{k: fmt.format_real(r[k]) for k in ("cases", "controls", "total")}})]


def _solve(s, cases, auc, power):
    """The core: cases, controls, unrounded cases, power, alternative, the two variances, reference. The one of cases, auc and power that is None is computed."""
    what = 0 if cases is None else 2 if auc is None else 1
    limits = {"auc": (0.0, 1.0), "pauc": s["fpr"], "sensitivity": (*(s["fpr"] or ()), 1.0)}[s["index"]]
    par = np.array([s["null"], auc or 0.0, s["b_null"], s["b"], s["ratio"], s["alpha"], s["sides"], 0.5 if power is None else power, cases or 0.0, *limits, *(s["correlation"] or (0.0, 0.0))],
                   dtype=np.float64)
    out = np.empty(8)
    rc = lib.sc_roc_power(tuple(DESIGN).index(s["design"]), ("hanley", "obuchowski").index(s["method"]), tuple(NAME).index(s["index"]), what, par, len(par), out)
    if rc == -3:
        raise InvalidInputError("there is no solution: the power cannot be reached with these values")
    if rc == -2:
        raise InvalidInputError("a value is out of range: auc and null must be attainable values of the index and differ, b and b_null positive, correlation between -1 and 1, 0 < alpha < 1")
    check(rc, "ROC power")
    return out.tolist()


def _roc_grid(x, what):
    """The curve of a figure and the planned design on it (.roc_power_spec)."""
    s, r = x.settings, {k: float(v[0]) for k, v in x.result.to_dict().items()}
    sub = f"{DESIGN[s['design']]}; {_index(s)}; {HOW[s['method']]}; {_sided(s)} = {text(s['alpha'])}"
    name, low = NAME[s["index"]], s["null"]
    word = name if s["index"] == "auc" else name.lower()

    def accuracy():
        """From half the difference to the null value to one and a half (the area; the other indices have no common upper limit)."""
        step = lambda f: _ew.ew(_ew.ADD, low, _ew.ew(_ew.MUL, _ew.ew(_ew.SUB, r["auc"], low), f))
        return _core.seq(step(0.5), _core.reduce(_core.MIN, np.array([0.99, step(1.5)])) if s["index"] == "auc" else r["auc"], 30)
    if what == "n":
        g = np.unique(_ew.ew(_ew.CEILING, _core.seq(_ew.ew(_ew.MUL, r["cases"], 0.25), _ew.ew(_ew.MUL, r["cases"], 2), 40)))
        g = g[g >= 2]
        return {"x": g, "y": np.array([_solve(s, v, r["auc"], None)[3] for v in g]), "xlab": "Number of cases", "ylab": "Power", "title": "Power against the number of cases", "sub": sub,
                "point": (r["cases"], r["power"])}
    if what == "hr":
        g = accuracy()
        return {"x": g, "y": np.array([_solve(s, r["cases"], v, None)[3] for v in g]), "xlab": name, "ylab": "Power", "title": f"Power against the {word}",
                "sub": f"{sub}; {text(r['cases'])} cases", "point": (r["auc"], r["power"])}
    if what == "size_hr":
        g = accuracy()
        return {"x": g, "y": np.array([_solve(s, None, v, r["power"])[0] for v in g]), "xlab": name, "ylab": "Number of cases", "title": f"Cases needed against the {word}",
                "sub": f"{sub}; power {_short(r['power'], 3)}", "point": (r["auc"], r["cases"])}
    g = _core.seq(0.5, 0.99, 30)
    return {"x": g, "y": np.array([_solve(s, None, r["auc"], v)[0] for v in g]), "xlab": "Power", "ylab": "Number of cases", "title": "Cases needed against the power", "sub": sub,
            "point": (r["power"], r["cases"])}


@public(design=("one", "independent", "paired"), method=("obuchowski", "hanley"), index=("auc", "pauc", "sensitivity"))
def roc_power(auc=None, null=0.5, cases=None, power=None, design="one", method="obuchowski", index="auc", ratio=1, alpha=0.05, sides=2, b=1, b_null=1, fpr=None, correlation=None):
    """Sample size and power of tests of the area under an ROC curve.

    Number of subjects, power or detectable accuracy of a test of one ROC curve against a fixed value, or of the difference of two curves from independent or paired
    samples (Hanley and McNeil 1982; Obuchowski and McClish 1997).

    Use it when a study of the accuracy of a marker is planned.

    Use something else when the outcome is a time to an event.

    Parameters
    ----------
    auc : float, optional
        Accuracy under the alternative (one curve) or of the second test (two curves): area, partial area or sensitivity according to `index`.
    null : float
        Value under the null hypothesis (one curve), or accuracy of the first test (two curves).
    cases : float, optional
        Number of cases; given to compute the power or the detectable accuracy.
    power : float, optional
        Target power. Exactly one of `auc`, `cases` and `power` is left None and solved for.
    design : {"one", "independent", "paired"}
        One curve, two independent samples, or two tests of the same subjects.
    method : {"obuchowski", "hanley"}
        Binormal, or exponential (area only, not paired).
    index : {"auc", "pauc", "sensitivity"}
        The area, the partial area between the false positive rates `fpr`, or the sensitivity at the false positive rate `fpr`; `auc` and `null` are then sensitivities
        between 0 and 1, and the test compares their normal quantiles.
    ratio : float
        Controls per case.
    alpha : float
        Significance level.
    sides : {2, 1}
    b, b_null : float
        Ratio of the standard deviations (controls over cases) of the binormal model under the alternative and under the null hypothesis.
    fpr : float or two floats, optional
        False positive rates: two limits for "pauc", one value for "sensitivity".
    correlation : two floats, optional
        Correlations of the two paired tests in controls and cases, for "paired".

    Returns
    -------
    SurvXPower
        ``result`` has the power, the numbers of cases, controls and subjects, and the unrounded number of cases; ``plot()`` draws the power against the size.

    Notes
    -----
    With the method of Obuchowski and McClish the number of cases is ``(z_a sqrt(V0) + z_b sqrt(V1))^2 / delta^2`` (their equation 2) with the variances of their equations
    4 and 5 and Table I. The variance leaves out the covariance of the two estimated parameters of the curve, as the authors propose (their sections 3.1 and 4). For areas and
    for sensitivities at a false positive rate below 0.5 the numbers are therefore cautious: with 200 cases and 200 controls the sensitivities 0.6 and 0.75 at the rate
    0.1 have the power 0.76 by the formula and 0.93 in 200000 simulated trials (normal values, curve from means and standard deviations, test of exact size), the areas
    0.7 and 0.8 have 0.97 and 0.99. Above 0.5 the formula is slightly optimistic (sensitivities 0.8 and 0.9 at the rate 0.7: 0.98 and 0.97).
    With the method of Hanley and McNeil the variance is that of the exponential model, and the smallest number of cases that reaches the power is returned.

    Interpreting the result. The numbers hold for the assumed accuracy, ratio of standard deviations and, for paired tests, correlations; examine their effect with several
    values.

    References
    ----------
    Hanley JA, McNeil BJ (1982) The meaning and use of the area under a receiver operating characteristic (ROC) curve. Radiology 143:29-36.

    Obuchowski NA, McClish DK (1997) Sample size determination for diagnostic accuracy studies involving binormal ROC curve indices. Statistics in Medicine 16:1529-1542.

    All references: ``sx_references("roc_power")``.

    See Also
    --------
    roc_curve

    Examples
    --------
    >>> import survx
    >>> r = survx.roc_power(auc=0.8, null=0.7, power=0.9)
    >>> int(r.result["cases"][0]) > 0
    True
    >>> ax = r.plot()
    """
    if sum(v is None for v in (auc, cases, power)) != 1:
        raise InvalidInputError("give two of auc, cases and power: the third is computed")
    v = {}
    for k, value in (("auc", auc), ("null", null), ("cases", cases), ("power", power), ("ratio", ratio), ("alpha", alpha), ("sides", sides), ("b", b), ("b_null", b_null)):
        v[k] = None if value is None and k in ("auc", "cases", "power") else scalar(value, k)
        if v[k] is not None and not math.isfinite(v[k]):
            raise InvalidInputError(f"{k} must be one number")
    if v["power"] is not None and not 0 < v["power"] < 1:
        raise InvalidInputError("power must be between 0 and 1")
    if v["cases"] is not None and (v["cases"] < 2 or v["cases"] % 1):
        raise InvalidInputError("cases must be a whole number of at least 2")
    if v["sides"] not in (1, 2):
        raise InvalidInputError("sides must be 1 or 2")
    if method == "hanley" and (index != "auc" or design == "paired"):
        raise InvalidInputError('method = "hanley" covers the area of one curve or of two independent samples; use method = "obuchowski"')
    if index == "auc" and fpr is not None:
        raise InvalidInputError('fpr is used only with index = "pauc" or "sensitivity"')

    def numbers(value, name, size, message):
        out = None if value is None else numeric_vector(np.atleast_1d(value) if np.isscalar(value) else value, name)
        if out is None or len(out) != size or np.isnan(out).any():
            raise InvalidInputError(message)
        return tuple(out.tolist())
    if index == "pauc":
        fpr = numbers(fpr, "fpr", 2, 'index = "pauc" needs fpr, the two limits of the false positive rate')
    elif index == "sensitivity":
        fpr = numbers(fpr, "fpr", 1, 'index = "sensitivity" needs fpr, one false positive rate')
    if design == "paired":
        correlation = numbers(correlation, "correlation", 2, 'design = "paired" needs correlation, the correlations of the two tests among controls and among cases')
    elif correlation is not None:
        raise InvalidInputError('correlation is used only with design = "paired"')
    s = {"type": "roc", "method": method, "design": design, "index": index, **v, "sides": int(v["sides"]), "fpr": fpr, "correlation": correlation,
         "solve": "cases" if cases is None else "power" if power is None else "auc"}
    o = _solve(s, v["cases"], v["auc"], v["power"])
    result = Table({"power": [o[3]], "auc": [o[4]], "null": [v["null"]], "cases": [o[0]], "controls": [o[1]], "total": [_ew.ew(_ew.ADD, o[0], o[1])], "cases_unrounded": [o[2]]})
    given = {k: a for k, a in (("auc", auc), ("cases", cases), ("power", power)) if a is not None}
    return SurvXPower(model_call=f"roc_power({', '.join(f'{k}={a!r}' for k, a in given.items())}, null={null!r}, design={design!r})", kind="sample_size" if s["solve"] == "cases" else "power",
                      settings=s, result=result, _record=Record("roc_power", {k: a for k, a in s.items() if k not in ("type", "solve")}))
