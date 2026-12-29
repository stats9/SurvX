"""Simulated survival and competing-risks data with their truth: sim_surv() and the specifications of its covariates, censoring and trials (r/R/simulate.R,
simulate_trial.R). The numbers come from the core; the modules _sim_*.py check and lay out the specifications."""
import numpy as np

from . import _core, _ew
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError
from ._references import TOPICS
from ._result import Result
from ._rng import resolve_seed
from ._rvalues import as_column, row_na
from ._settings import Record, short_value, text_value
from ._sim_more import Trial, cut_at
from ._sim_print import lines, summary
from ._sim_run import Args, simulate
from ._sim_spec import DIST, Censoring, Covariate, ew, finite, given, listed, number, one_sided, stop, vec, whole
from .results import FitSummary, Table


# ---------------------------------------------------------------------------------------------- covariates
def _one(v, name):
    x = number(v)
    if x is None:
        raise (InvalidTypeError if vec(v) is None else InvalidInputError)(f"{name} must be one finite number")
    return x


def _positive(v, name):
    x = number(v)
    if x is None or x <= 0:
        raise (InvalidTypeError if vec(v) is None else InvalidInputError)(f"{name} must be one positive number")
    return x


@public()
def sim_normal(mean=0, sd=1):
    """A normal covariate for :func:`sim_surv`.

    Use it when the covariates of simulated data should be drawn from a distribution instead of being supplied as data.

    Use something else when the covariates exist already (give them as ``data`` to :func:`sim_surv`) or have a distribution that is not offered here (a function of `n`).

    Parameters
    ----------
    mean, sd : float
        Mean and standard deviation (positive).

    Returns
    -------
    Covariate
        A specification for the dict ``covariates`` of :func:`sim_surv`.

    Notes
    -----
    Covariates are independent, or linked by a Gaussian copula with ``cor`` of :func:`sim_surv`. Every subject has its own random stream, so the covariates of the first m subjects do not
    depend on `n`.

    References
    ----------
    ``sx_references("sim_covariates")``

    See Also
    --------
    sim_binary, sim_categorical, sim_uniform, sim_fixed, sim_surv

    Examples
    --------
    >>> import survx
    >>> d = survx.sim_surv(n=200, causes=dict(baseline="weibull", rate=0.2, shape=1.1, formula="~ age + sex", coef=[0.02, 0.5]),
    ...                    covariates=dict(age=survx.sim_normal(60, 10), sex=survx.sim_binary(0.5)), rng=1)
    >>> list(d.data)
    ['time', 'status', 'age', 'sex']
    """
    mean, sd = _one(mean, "mean"), _one(sd, "sd")
    if sd <= 0:
        stop("sd must be positive")
    return Covariate("normal", a=mean, b=sd)


@public()
def sim_binary(p, formula=None, coef=None):
    """A binary covariate (0, 1) for :func:`sim_surv`, drawn independently or by a logistic model of other covariates.

    Use it when a treatment, an exposure or another two-valued covariate is drawn; with `formula` its assignment depends on other covariates, as in an observational study.

    Use something else when the variable has more than two values (:func:`sim_categorical`).

    Parameters
    ----------
    p : float
        The probability of the value 1; with `formula` the probability when every covariate of the formula is zero (then inside (0, 1)).
    formula : str, optional
        A one-sided formula of other covariates of the same dict, for example ``"~ age"``. It may use the covariates without a formula and those with one that stand before it.
    coef : float, list or dict, optional
        With `formula`: the log odds ratios, one per column of its design matrix without the intercept.

    Returns
    -------
    Covariate
        A specification for the dict ``covariates`` of :func:`sim_surv`.

    Notes
    -----
    With a formula P(A = 1 | z) = expit(logit(p) + gamma'z), the model of the probability of treatment of Robins, Hernan and Brumback (2000). Such a covariate is drawn after all others from its
    own stream, so adding one does not change the others. It takes no part in ``cor``.

    Validation. A logistic regression of 100000 simulated subjects returned -0.395, 0.821 and -0.535 for the generating values -0.405, 0.8 and -0.5.

    References
    ----------
    ``sx_references("sim_covariates")``

    See Also
    --------
    sim_normal, sim_categorical, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.sim_binary(0.4, formula="~ age", coef=0.7).kind
    'binary'
    """
    p = _one(p, "p")
    if not 0 <= p <= 1:
        stop("p must be a probability in [0, 1]")
    if formula is None:
        if coef is not None:
            stop("coef was given but there is no formula")
        return Covariate("binary", a=p, b=0.0)
    if one_sided(formula) is None:
        raise InvalidTypeError("formula must be one-sided, for example \"~ age + sex\"")
    if not 0 < p < 1:
        stop("with formula, p is the probability of 1 when every covariate of the formula is zero and must be inside (0, 1)")
    if finite(list(coef.values()) if isinstance(coef, dict) else coef) is None:
        raise InvalidTypeError("coef must be finite log odds ratios, one per column of the formula")
    return Covariate("binary", a=p, b=0.0, formula=formula, coef=coef)


@public()
def sim_uniform(min=0, max=1):
    """A uniform covariate for :func:`sim_surv`.

    Use it when a covariate is spread evenly over a range.

    Use something else when it has another distribution (:func:`sim_normal`, or a function of `n`).

    Parameters
    ----------
    min, max : float
        The limits (`min` below `max`).

    Returns
    -------
    Covariate
        A specification for the dict ``covariates`` of :func:`sim_surv`.

    References
    ----------
    ``sx_references("sim_covariates")``

    See Also
    --------
    sim_normal, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.sim_uniform(20, 80).kind
    'uniform'
    """
    low, high = _one(min, "min"), _one(max, "max")
    if low >= high:
        stop("min must be below max")
    return Covariate("uniform", a=low, b=high)


@public()
def sim_categorical(levels, prob=None):
    """A categorical covariate for :func:`sim_surv`.

    Use it when a covariate has a few categories, such as a stage or a centre.

    Use something else when it has the values 0 and 1 (:func:`sim_binary`).

    Parameters
    ----------
    levels : list or int
        The labels of the categories, in the order of their probabilities (at least two); a whole number L (at most 1000000) gives the labels "1", ..., "L". The first is the reference level of a model.
    prob : list of float, optional
        The probabilities (sum 1); equal by default.

    Returns
    -------
    Covariate
        A specification for the dict ``covariates`` of :func:`sim_surv`.

    References
    ----------
    ``sx_references("sim_covariates")``

    See Also
    --------
    sim_binary, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.sim_categorical(["I", "II", "III"], [0.5, 0.3, 0.2]).levels
    ['I', 'II', 'III']
    """
    text = "levels must be at least two distinct labels (or one whole number >= 2)"
    many = whole(levels, 2)
    if many is not None:
        if many > 10**6:
            stop(text)
        levels = [str(k + 1) for k in range(many)]
    elif isinstance(levels, (str, bytes, dict)) or levels is None or callable(levels) or np.ndim(levels) != 1:
        raise InvalidTypeError(text)
    else:
        from ._rvalues import level_text
        if any(k is None or isinstance(k, float) and k != k for k in levels):
            stop(text)
        levels = [level_text(k) for k in levels]
    if len(levels) < 2 or len(set(levels)) < len(levels):
        stop(text)
    v = np.full(len(levels), ew(_ew.DIV, 1.0, len(levels))) if prob is None else finite(prob)
    if v is None or len(v) != len(levels) or (v < 0).any() or abs(ew(_ew.SUB, _core.reduce(_core.SUM, v), 1.0)) > 1e-8:
        stop("prob must be one non-negative number per level, summing to 1")
    return Covariate("categorical", levels=levels, prob=v.tolist())


@public()
def sim_fixed(values):
    """Given values as a covariate of :func:`sim_surv`.

    Use it when one covariate is fixed by the design (for example alternating arms) and others are drawn.

    Use something else when all covariates are given: use ``data`` of :func:`sim_surv`.

    Parameters
    ----------
    values : array-like
        One value per subject (as many as `n`): numbers, True and False, texts or a categorical; no missing value.

    Returns
    -------
    Covariate
        A specification for the dict ``covariates`` of :func:`sim_surv`.

    References
    ----------
    ``sx_references("sim_covariates")``

    See Also
    --------
    sim_binary, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.sim_fixed([0, 1] * 50).kind
    'fixed'
    """
    text = "values must be a vector without missing or infinite values, one per subject"
    if values is None or isinstance(values, (str, bytes, dict)) or callable(values) or not np.ndim(values):
        raise InvalidTypeError(text)
    try:
        v = as_column("values", values)
    except InvalidTypeError:
        raise InvalidTypeError(text) from None
    if isinstance(v, np.ndarray) and v.ndim != 1 or not isinstance(v, np.ndarray) and hasattr(v, "colnames") or not len(v) or row_na(v).any() or isinstance(v, np.ndarray) and not np.isfinite(v).all():
        stop(text)
    return Covariate("fixed", values=v)


# ---------------------------------------------------------------------------------------------- censoring
@public()
def cens_administrative(time):
    """Censoring of every subject at one time, the end of the study, for :func:`sim_surv`.

    Use it when the follow-up ends at a fixed time.

    Use something else when follow-up differs between subjects (:func:`cens_uniform`).

    Parameters
    ----------
    time : float
        The end of the study (positive). It works together with ``tau`` of :func:`sim_surv`: the smaller applies, also as the horizon of the restricted mean of the truth.

    Returns
    -------
    Censoring
        A mechanism for ``censoring`` of :func:`sim_surv`, alone or in a list of mechanisms, of which the earliest time counts.

    References
    ----------
    ``sx_references("sim_censoring")``

    See Also
    --------
    cens_exponential, cens_uniform, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.cens_administrative(10).kind
    'administrative'
    """
    return Censoring("administrative", time=_positive(time, "time"))


@public()
def cens_exponential(rate):
    """Exponential censoring times for :func:`sim_surv`.

    Use it when dropout has a constant rate.

    Use something else when the rate changes with time (:func:`cens_weibull`) or depends on covariates (:func:`cens_dependent`).

    Parameters
    ----------
    rate : float
        The rate (positive).

    Returns
    -------
    Censoring
        A mechanism for ``censoring`` or ``entry`` of :func:`sim_surv`; in a list of censoring mechanisms the earliest time of a subject counts.

    Notes
    -----
    Independent of the event: the true curves of the result do not change.

    References
    ----------
    ``sx_references("sim_censoring")``

    See Also
    --------
    cens_weibull, cens_dependent, sim_surv

    Examples
    --------
    >>> import survx
    >>> d = survx.sim_surv(n=300, causes=dict(baseline="weibull", rate=0.1, shape=1.2), rng=1,
    ...                    censoring=[survx.cens_uniform(0, 12), survx.cens_exponential(0.05), survx.cens_administrative(10)])
    >>> d.data.nrow
    300
    """
    return Censoring("exponential", rate=_positive(rate, "rate"))


@public()
def cens_weibull(shape, scale):
    """Weibull censoring times for :func:`sim_surv`.

    Use it when the rate of dropout rises or falls with time.

    Use something else when it is constant (:func:`cens_exponential`).

    Parameters
    ----------
    shape, scale : float
        Shape and scale (positive): S(t) = exp(-(t / scale)^shape).

    Returns
    -------
    Censoring
        A mechanism for ``censoring`` or ``entry`` of :func:`sim_surv`.

    References
    ----------
    ``sx_references("sim_censoring")``

    See Also
    --------
    cens_exponential, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.cens_weibull(1.5, 8).kind
    'weibull'
    """
    return Censoring("weibull", shape=_positive(shape, "shape"), scale=_positive(scale, "scale"))


@public()
def cens_uniform(min=0, max=None):
    """Uniform censoring times for :func:`sim_surv`.

    Use it when subjects enter evenly over a period and the study ends at one date.

    Use something else when dropout has a rate (:func:`cens_exponential`), or analyses in calendar time are wanted (:func:`sim_trial`).

    Parameters
    ----------
    min, max : float
        The limits, 0 <= min < max; `max` is required.

    Returns
    -------
    Censoring
        A mechanism for ``censoring`` or ``entry`` of :func:`sim_surv`.

    References
    ----------
    ``sx_references("sim_censoring")``

    See Also
    --------
    cens_administrative, sim_trial, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.cens_uniform(2, 5).kind
    'uniform'
    """
    low, high = number(min), number(max)
    if low is None or low < 0:
        stop("min must be one number, zero or more")
    if high is None or high <= low:
        stop("max must be one number above min")
    return Censoring("uniform", min=low, max=high)


@public()
def cens_informative(rate, shape=1, strength=1):
    """Censoring that depends on the frailty of the subject, for :func:`sim_surv`: biased on purpose.

    Use it when the bias of estimators under dependent censoring is studied.

    Use something else when an estimator is to be checked under its assumptions: every other mechanism is independent of the event given the covariates.

    Parameters
    ----------
    rate, shape : float
        The hazard of censoring is rate * shape * t^(shape - 1) * z^strength, z the frailty; both positive.
    strength : float
        The power of the frailty; 0 gives independent censoring.

    Returns
    -------
    Censoring
        A mechanism for ``censoring`` of :func:`sim_surv`.

    Notes
    -----
    It needs ``frailty`` of :func:`sim_surv` with one frailty shared by the causes. The functions of the package assume independent censoring and are biased on such data; that is the point of
    the mechanism.

    References
    ----------
    ``sx_references("sim_censoring")``

    See Also
    --------
    cens_dependent, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.cens_informative(0.05, strength=2).kind
    'informative'
    """
    return Censoring("informative", rate=_positive(rate, "rate"), shape=_positive(shape, "shape"), strength=_one(strength, "strength"))


@public()
def cens_dependent(formula, coef=None, baseline="exponential", **parameters):
    """Censoring times from a parametric model of the covariates, for :func:`sim_surv`.

    Use it when dropout (or entry) depends on covariates.

    Use something else when it does not (:func:`cens_exponential`), or it depends on the frailty (:func:`cens_informative`).

    Parameters
    ----------
    formula : str
        A one-sided formula of the covariates, for example ``"~ age"``.
    coef : float, list or dict, optional
        The coefficients, one per column of the design matrix without the intercept; required unless ``theta`` is given.
    baseline : str
        The distribution, as the ``baseline`` of a cause of :func:`sim_surv`: "exponential", "weibull", ...
    **parameters
        The parameters of that distribution (``rate``, ``shape``, ``location``, ...), or all parameters as ``theta``.

    Returns
    -------
    Censoring
        A mechanism for ``censoring`` or ``entry`` of :func:`sim_surv`.

    Notes
    -----
    Independent of the event given the covariates. An estimate that ignores the covariates, such as the Kaplan-Meier curve, may be biased.

    References
    ----------
    ``sx_references("sim_censoring")``

    See Also
    --------
    cens_exponential, sim_surv

    Examples
    --------
    >>> import survx
    >>> survx.cens_dependent("~ x", 0.8, rate=0.05).kind
    'dependent'
    """
    if one_sided(formula) is None:
        raise InvalidTypeError("formula must be one-sided, for example \"~ x1 + x2\"")
    if not isinstance(baseline, str) or baseline not in DIST:
        stop(f"baseline must be one of {listed(DIST)}")
    if parameters.get("theta") is not None:
        if coef is not None:
            stop("with theta the coefficients of the formula are part of theta; leave coef out")
    elif finite(list(coef.values()) if isinstance(coef, dict) else coef) is None:
        raise InvalidTypeError("coef must be finite numbers, one per column of the formula")
    known = ("rate", "shape", "location", "Q", "theta", "knots", "cuts", "rates", "scale", "offset", "anc")
    bad = [k for k in parameters if k not in known]
    if bad:
        stop(f"unknown argument(s) {listed(bad, quote=True)}; the parameters of the baseline are {listed(known)}")
    return Censoring("dependent", spec={"baseline": baseline, "formula": formula, "coef": coef, **parameters})


# ---------------------------------------------------------------------------------------------- the trial
@public()
def sim_trial(accrual, followup, events=None, calendar=None, count=None, noncompliance=0, dropin=0, treatment=None):
    """The layout of a simulated trial: accrual, analyses in calendar time and changes of arm.

    The result is the argument ``trial`` of :func:`sim_surv`: staggered entry, a fixed follow-up after accrual, analyses at calendar times or at numbers of events, and changes of arm
    (non-compliance and drop-in, Lakatos 1988). :func:`sim_look` returns the data of one analysis.

    Use it when the operating characteristics of a design are to be simulated.

    Use something else when the design is computed analytically (:func:`sample_size_surv`, :func:`gs_design`).

    Parameters
    ----------
    accrual : float, dict or callable
        The length of the accrual period (uniform entry), ``dict(cut=..., rate=...)`` for piecewise constant accrual, or a function of `n` that returns entry times.
    followup : float
        Follow-up after the end of accrual; the study ends at accrual plus follow-up.
    events : list of int, optional
        Cumulative numbers of events at which analyses are made.
    calendar : list of float, optional
        Calendar times of the analyses.
    count : int or str, optional
        The cause (number or name) whose events are counted for `events` and for the information fraction; by default the events of every cause.
    noncompliance, dropin : float
        Rates per time unit at which subjects of the experimental and of the control arm change to the hazards of the other arm.
    treatment : str, optional
        The two-level treatment covariate, needed with changes of arm; the experimental arm is its second level.

    Returns
    -------
    Trial
        To be given as ``trial``. :func:`sim_surv` then returns the data of the last analysis with the column ``accrual`` (calendar time of entry) and, with changes of arm, ``switch_time``;
        ``x.settings["trial"]["looks"]`` has one row per analysis: calendar time, enrolled, events, information fraction and whether the target was reached.

    Notes
    -----
    Interpreting the result. ``time`` is the time from entry; subjects who had not entered at an analysis are not in its data. With changes of arm the stored truth is by assigned arm
    (intention to treat).

    Messages and common problems. "trial is not offered with ...": the trial sets entry and the end of follow-up, so ``tau``, ``entry``, ``interval``, ``round``, ``target``, time-varying
    covariates, separable effects and discrete time are refused.

    Works with. All models of the package, :func:`sim_study` and :func:`sim_describe`. Changes of arm need cause-specific hazards without cure, frailty, time-varying effects or strata.

    Validation. The truth under changes of arm agrees with the closed form of exponential hazards to 9e-16, with nested numerical integration of Weibull hazards with two causes to 1e-13, and
    with the proportions in 4,000,000 generated subjects within Monte Carlo error.

    References
    ----------
    Lakatos E (1988) Sample sizes based on the log-rank statistic in complex clinical trials. Biometrics 44:229-241.

    All references: ``sx_references("sim_trial")``.

    See Also
    --------
    sim_look, sim_surv, sim_study

    Examples
    --------
    >>> import survx
    >>> d = survx.sim_surv(n=300, covariates=dict(arm=survx.sim_binary(0.5)), causes=dict(baseline="exponential", rate=0.1, formula="~ arm", coef=-0.5),
    ...                    trial=survx.sim_trial(accrual=12, followup=24, events=[60, 120]), rng=1)
    >>> [int(v) for v in d.settings["trial"]["looks"]["events"]]
    [60, 120]
    """
    def length_of(v, name):
        x = number(v)
        if x is None or x < 0:
            raise (InvalidTypeError if vec(v) is None else InvalidInputError)(f"{name} must be one non-negative number")
        return x
    if isinstance(accrual, dict):
        cut, rate = finite(accrual.get("cut")), finite(accrual.get("rate"))
        if set(accrual) - {"cut", "rate"} or cut is None or rate is None or len(cut) != len(rate) + 1 or cut[0] != 0 or not (cut[1:] > cut[:-1]).all() or (rate < 0).any() or not (rate > 0).any():
            stop("accrual as a dict must be dict(cut=[0, ..., end], rate=relative entry rates), one rate per interval")
        accrual = {"cut": cut, "rate": rate}
    elif not callable(accrual):
        accrual = length_of(accrual, "accrual")
    followup = length_of(followup, "followup")
    if accrual == 0 and followup == 0 and not isinstance(accrual, dict):
        stop("the study has no duration: accrual or followup must be positive")
    if events is not None and calendar is not None:
        stop("give the analyses by events or by calendar, not both")
    if events is not None:
        events = finite(events)
        if events is None or (events < 1).any() or not all(k.is_integer() for k in events.tolist()) or not (events[1:] > events[:-1]).all():
            stop("events (the numbers of events at the analyses) must be increasing positive whole numbers")
    if calendar is not None:
        calendar = finite(calendar)
        if calendar is None or (calendar <= 0).any() or not (calendar[1:] > calendar[:-1]).all():
            stop("calendar (the times of the analyses since the start of the study) must be increasing positive numbers")
    noncompliance, dropin = length_of(noncompliance, "noncompliance"), length_of(dropin, "dropin")
    if count is not None and not (isinstance(count, str) and count) and (isinstance(count, str) or whole(count) is None):
        stop("count must be None (the events of every cause) or one cause: its number or its name")
    if treatment is not None and not (isinstance(treatment, str) and treatment):
        raise InvalidTypeError("treatment must be the name of one covariate")
    if (noncompliance > 0 or dropin > 0) and treatment is None:
        stop("noncompliance and dropin change the treatment arm: name the treatment covariate in treatment")
    return Trial(accrual=accrual, followup=followup, events=events, calendar=calendar, count=count, noncompliance=noncompliance, dropin=dropin, treatment=treatment)


@public()
def sim_look(x, look):
    """The data of one analysis of a simulated trial.

    Use it when a trial simulated with ``trial=sim_trial(...)`` is analysed at each of its looks.

    Use something else when only the last analysis is wanted: it is the data of the result itself.

    Parameters
    ----------
    x : SurvXSim
        The result of ``sim_surv(trial=sim_trial(...))``.
    look : int
        The number of the analysis, 1, 2, ...

    Returns
    -------
    Columns
        The subjects who had entered by that analysis, with ``time`` and ``status`` as known then. Accepted as ``data`` by every function; ``to_frame()`` gives a pandas data frame.

    References
    ----------
    ``sx_references("sim_trial")``

    See Also
    --------
    sim_trial, sim_surv

    Examples
    --------
    >>> import survx
    >>> d = survx.sim_surv(n=300, causes=dict(baseline="exponential", rate=0.1), trial=survx.sim_trial(accrual=12, followup=24, events=[60, 120]), rng=1)
    >>> first = survx.sim_look(d, 1)
    >>> int((first["status"] > 0).sum())
    60
    """
    if not isinstance(x, SurvXSim) or x.settings.get("trial") is None:
        raise InvalidTypeError("sim_look() needs the result of sim_surv(trial=sim_trial()); for other data censor at a time with tau or cens_administrative()")
    lk = x.settings["trial"]["looks"]
    k = whole(look)
    if k is None or k > len(lk):
        stop(f"look must be one of the analyses 1 to {len(lk)}")
    return cut_at(x.data, float(lk["calendar"][k - 1]))


# ---------------------------------------------------------------------------------------------- the data
class SurvXSim(Result):
    """Simulated data with their truth, made by :func:`sim_surv`.

    ``data`` (the columns of the data, accepted as ``data`` by every function; ``to_frame()`` gives a pandas data frame), ``truth`` (times, at, cif[row, time, cause], survival[row, time], rmst,
    latent, and what the options add: cure, frailty, separable, marker, plateau), ``settings`` and ``model_call``."""
    _r_class = "SurvXSim"
    _slots = ("model_call", "data", "truth", "settings")

    def __repr__(self):
        return "\n".join(lines(self))

    def summary(self):
        """The description with the true cumulative incidence against the estimate from the sample, and the tables behind it."""
        text, tables = summary(self)
        return FitSummary(model_call=self.model_call, coefficients=tables.get("cif", Table({})), tables=tables, text=text)

    def _as_data(self):
        return self.data

    def to_frame(self):
        """The data as a pandas data frame."""
        return self.data.to_frame()

    def _undefined_text(self, generic):
        if generic == "plot":
            return ("plot() is not defined for the result of sim_surv(), which holds data and the truth of the generating model; draw an estimate of the data (km().plot(), or cif_plot() of aj() or "
                    "of a fitted model) and compare it with the truth in x.truth")
        return super()._undefined_text(generic)

    def _method_keys(self):
        return TOPICS["sim_surv"]

    def _report_page(self, width, height):
        from .sim_describe import report_page
        return report_page(self)


def call_text(name, args):
    """The call as text: the arguments that were given, long values shortened."""
    return f"{name}({', '.join(f'{k} = {text_value(short_value(v))}' for k, v in args.items())})"


@public()
def sim_surv(n=None, causes=None, data=None, covariates=None, cor=None, censoring=None, censoring_strata=None, entry=None, interval=None, cluster=None, frailty=None, cure=None, target=None,
             tau=float("inf"), round=None, separable=None, truth=True, times=None, tmax=None, truth_at=None, rng=None, time_covariates=None, truth_paths=100000, weights=None, measure_times=None,
             marker=None, trial=None):
    """Simulate survival or competing-risks data with a known truth.

    Draws a data set of times and causes from cause-specific hazards of the parametric families of :func:`parsurv`, from a model of the subdistribution hazard or of the cumulative incidence, or
    from logistic hazards in discrete time, with censoring and optionally delayed entry, clusters with a frailty or a cured fraction, and returns it together with the true cumulative
    incidence, survival and restricted mean of the generating model and, on request, the true separable effects of a treatment or the true performance of a marker. One event type is the case
    of one cause.

    Use it when data with a known truth are needed to check a model of the package, to study bias, coverage or power, or to build a reproducible example.

    Use something else when power for a planned trial is wanted (:func:`power_surv` with ``method="simulation"``), when new data should come from a fitted model (its method ``simulate()``), or
    when many replicates of several methods are to be compared (:func:`sim_study`).

    Parameters
    ----------
    n : int, optional
        Number of subjects, at most 1e8. Leave it out when `data` is given.
    causes : dict or list or dict of dicts
        Required. The event processes: one dict, or several with their names (or in a list); the codes of ``status`` are 1, 2, ... in the order given. The elements are described in the notes.
    data : data frame or dict of columns, optional
        Covariates, one row per subject.
    covariates : dict, optional
        Instead of `data`: the covariates to draw, each one of :func:`sim_normal`, :func:`sim_binary`, :func:`sim_categorical`, :func:`sim_uniform`, :func:`sim_fixed` or a function of `n` that
        returns `n` values. Needs `n`. The truth is then computed at one reference row (normal: the mean, binary: 0, categorical: the first level, uniform: the midpoint) unless `truth_at` is
        given; with a fixed or function covariate at the distinct rows of the data.
    cor : float or matrix, optional
        Correlation of the normal scores of a Gaussian copula that links the drawn covariates: one number for every pair, or a matrix in their order. It is the correlation of the covariates
        for normal ones only.
    censoring : optional
        One mechanism (:func:`cens_exponential`, :func:`cens_weibull`, :func:`cens_uniform`, :func:`cens_administrative`, :func:`cens_dependent`, :func:`cens_informative`), a function of `n`
        (or of `n` and ``data``) that returns `n` positive times, or a list of them, of which the earliest time counts; or one dict in the form of a cause, a parametric censoring model. In
        discrete time also ``dict(scale="discrete", intercept=..., formula=..., coef=...)``, a hazard that comes before both events in every interval and may depend on time-varying covariates.
    censoring_strata : str, optional
        A one-sided formula such as "~ g" that gives the censoring group of each subject; `censoring` is then a dict with one entry (or None) per group.
    entry : optional
        Delayed entry (left truncation): a mechanism or function as for `censoring`. A subject is observed only if its observed time is later than its entry time; the others are discarded and
        redrawn until `n` are observed. Needs `covariates`, not `data`. The data gain the column ``entry``.
    interval : dict, optional
        Interval censoring by examinations: ``dict(visits=..., miss=0, jitter=0)`` with the scheduled times, the probability that one is missed and the standard deviation of a normal error of
        its time. The data then hold ``left``, ``right`` and ``status``; the outcome is ``Interval(left, right)``, or ``Interval(left, right, cause = status)`` for several causes.
    cluster : tuple or str, optional
        ``(k, m)``: k clusters of m subjects, or a one-sided formula that names a column. Without `frailty` the clusters carry no dependence.
    frailty : dict, optional
        An unobserved frailty with mean one that multiplies every hazard: ``dist`` ("gamma" or "lognormal"), ``variance`` (required), ``level`` ("cluster" or "subject"),
        ``shared_across_causes`` (True), ``cor`` (of the frailties of the causes) and ``type``: "conditional", or "marginal" for cumulative-incidence scales, where the model stays the marginal
        one and events of the first cause are dependent within a cluster (Scheike et al. 2010).
    cure : dict, optional
        A cured fraction: ``type`` ("mixture" or "nonmixture"), ``fraction`` (at covariates zero), ``formula`` and ``coef`` (log odds ratios of being cured). One cause only; `tau` or
        `censoring` is required.
    target : dict, optional
        Wanted proportions instead of parameters: ``censored``, the censoring proportion of the population, and ``events``, the shares of the causes among the observed events. The rate of the
        random censoring and the baseline hazards of the causes after the first are solved.
    tau : float
        Administrative censoring time, also the horizon of the restricted mean of the truth; infinity for none.
    round : dict, optional
        Tied times: ``dict(step=s)`` (up to the next multiple of s) or ``dict(digits=d)``.
    separable : dict, optional
        ``dict(treatment=..., cause=1)``: the true separable effects of a two-valued covariate. Needs at least two causes given by cause-specific hazards or in discrete time.
    truth : bool
        False skips the true curves.
    times : array-like, optional
        Times of the truth; by default 50 equally spaced ones up to `tmax` (100 with a hazard of time and covariates).
    tmax : float, optional
        The largest time of the truth; by default `tau`, or the 0.99 quantile of the generated event times.
    truth_at : data frame or dict, optional
        Covariate rows of the truth; by default the distinct rows of `data` (at most 50). Any number of rows may be named; the truth has one value per row, time and cause, so give few `times` with
        thousands of rows.
    rng : int or numpy.random.Generator
        Required: the whole number or generator that the random numbers come from. A whole number gives the data of the R package with ``rng = "core"``. The data of the first m subjects do not
        depend on `n`.
    time_covariates : dict, optional
        Covariates that change over follow-up, in discrete time or, with `measure_times`, in continuous time: for each a dict with ``type`` ("binary" or "normal"), ``intercept``, ``formula``,
        ``coef``, ``sd``, ``initial`` (the model of the value at time 0) and ``component`` ("Y" or "D", with `separable`). A formula may use baseline covariates, covariates listed before, the
        previous value ``name_lag`` and the number ``k`` of the interval.
    truth_paths : int
        Number of covariate histories of the Monte Carlo truth with `time_covariates` (1000 to 1e7).
    weights : str or callable, optional
        A one-sided formula or a function of the covariates that gives positive case weights, written to the column ``weight``; the model does not change.
    measure_times : array-like, optional
        With `time_covariates` and hazards in continuous time: the times at which the covariates are measured, starting at 0. The data have one row per subject and interval.
    marker : dict, optional
        Markers with a known relation to the event: ``time`` (required, the horizon), ``cause``, ``noise`` (standard deviation on the logit scale), ``intercept`` and ``slope`` (of
        calibration), ``thresholds`` and ``rows``. Name several markers in a dict: ``noise=dict(good=0.5, poor=2)``. The columns are the score and ``<name>_risk``.
    trial : Trial, optional
        The layout of a trial made by :func:`sim_trial`.

    Returns
    -------
    SurvXSim
        ``data`` (``time``, ``status`` 0 or the number of the cause, the covariates, and ``entry``, ``cluster`` where asked for), ``truth`` (a dict: ``times``, ``at``, ``cif`` with the axes
        row, time, cause, ``survival``, ``rmst``, ``tau_rmst``, ``latent`` with the uncensored times, and ``separable``, ``marker``, ``plateau``, ``cure``, ``mcse`` where they apply) and
        ``settings``. ``summary()`` compares the sample with the truth and ``to_frame()`` gives the data as a pandas data frame. The object itself is accepted as ``data`` by every function.

    Notes
    -----
    The elements of a cause.

    - ``baseline``: "exponential", "weibull" (default), "gompertz", "lognormal", "loglogistic", "gengamma", "rp" (spline), "pwexp" (piecewise exponential), "table" (``times`` and ``cumhaz``),
      "cox" (``fit``, a model of :func:`cox` or :func:`csc`, with ``cause`` and ``stratum``) or "user" (``hazard`` or ``cumhaz``, a function of time, with ``grid``).
    - its parameters: ``rate`` (the hazard multiplier, H(t) = rate t^shape for the Weibull), ``shape``, ``location`` (AFT), ``Q``, ``cuts`` and ``rates``, ``knots``; or ``theta``, the whole
      parameter vector on the estimation scale of :func:`parsurv`, coefficients included.
    - ``formula`` (one-sided) and ``coef`` (one value per column, in order or as a dict), ``offset`` (a term with coefficient one).
    - ``scale``: "PH", "AFT", "PO", "additive", or one of the scales below. PH is the default of the exponential, Weibull, Gompertz, spline and piecewise families, AFT of the others.
    - ``anc``: covariates on the shape parameters, ``dict(shape=dict(formula="~ z", coef=0.3))``.
    - ``tt``: time-varying effects, ``dict(formula=..., g="linear", coef=...)`` with ``g`` "linear", "log", "step" (with ``cuts``) or a function with ``grid``; or a list of these.
    - ``strata`` and ``by``: a baseline by stratum, ``strata="~ g", by=dict(a=dict(rate=1), b=dict(rate=2))``.
    - ``hazard=lambda t, x: ...`` with ``baseline="user"``: a hazard of time and of the covariates of one subject that does not separate into a baseline and effects.

    Scales of the cumulative incidence.

    - ``scale="subdistribution"`` on the first of exactly two causes: a proportional subdistribution hazard with ``plateau``, the limit of the baseline incidence.
    - ``scale="cif"`` on every cause: the joint model of :func:`directcif` with ``link`` ("PH", "PO" or a number) and the baselines "gompertz" (``rho``, ``tau``), "gompertz3", "weibull",
      "mix_weibull", "mix_loglogistic", "mix_lognormal", "logistic3" and "spline" (``theta``, ``knots``, ``tvc``).
    - ``scale="cif"`` on the first and ``"cif_conditional"`` on the second cause: the constrained model, with ``cond``, ``timing_formula``, ``timing_coef``, ``shape_formula``, ``shape_coef``.
    - ``scale="discrete"`` on two causes: logistic hazards in the intervals of ``breaks`` with ``intercept``, ``formula`` and ``coef``; within an interval the second event comes first.

    Method. For each subject the event time solves sum_k H_k(T | x) = -log U and the cause is k with probability h_k(T) / sum_j h_j(T) (Beyersmann et al. 2009, sec. 3.2); where every cause
    has a closed-form quantile the same process is drawn as the minimum of latent times. On the subdistribution scale F1(t | x) = 1 - (1 - p0 G(t))^exp(beta'x) (Fine and Gray 1999, sec. 6).
    Models of the cumulative incidence are drawn in the mixture form of Larson and Dinse (1985). With a frailty z the hazard of a subject is z h_k(t | x). A cured fraction pi gives
    S = pi + (1 - pi) S_u or S = pi^(1 - S_u). Integrals use a 20-point Gauss-Legendre rule on panels in log time. :func:`sim_describe` writes the complete algorithm of one result.

    Interpreting the result. The truth is that of the generating model, not of the sample: compare a fitted curve with ``x.truth["cif"]``, a coefficient with ``coef``, a restricted mean with
    ``x.truth["rmst"]``. ``summary()`` shows the true incidence against the Aalen-Johansen estimate for covariate values that at least 30 subjects have, and for the whole population when there
    are none or with a frailty. The estimate of the population ignores the covariates: a difference under covariate-dependent or informative censoring shows that bias and is no error of the
    generator. With a frailty the truth of a covariate row is for a frailty of one. Data with time-varying covariates are analysed with ``Event(stop, status, entry = start)``.

    Assumptions and how to check them. Censoring and entry are independent of the event given the covariates, except with :func:`cens_informative`. The separable truth is a property of the
    generating model; a frailty shared by the causes is an unmeasured common cause, so the effects are then not identified from the data (``identified`` is False).

    Messages and common problems. "a subject never fails": give `tau` or `censoring`. "coef needs k values": a categorical covariate gives several columns. "truth_at is needed": the
    data have more than 50 distinct covariate rows; name the rows wanted (``truth_at=data`` for all of them). "... are used for the outcome": a covariate may not be named ``time`` or ``status``. "the specification is not a probability model": the
    plateaus of a joint model exceed one; lower them or use the constrained model. "target ... cannot be reached": `tau` or the cured fraction already censor more; the message gives the range.
    A combination of options that is not offered stops with the names of both.

    Works with. One cause: :func:`km`, :func:`cox`, :func:`parsurv`, :func:`cure`. Several causes: :func:`aj`, :func:`csc`, :func:`fg`, :func:`directcif`, :func:`pseudo_glm`,
    :func:`cifreg_binom`. Interval-censored data: :func:`turnbull`, :func:`parsurv`, :func:`directcif`. Discrete time and time-varying covariates: :func:`separable_effects`. The markers:
    :func:`auc_t`, :func:`brier_score`, :func:`calibration`, :func:`cindex`, :func:`decision_curve` and, through :func:`risk_input`, :func:`assess`. :func:`report` writes an HTML file.

    Validation. The data, the truth, the printed text and the summary equal those of the R package for over 330 calls that cover the options (data to 1e-9, truth to 1e-7). There the times were
    compared with the exact distributions of every baseline, with the generators of simsurv, flexsurv and rsurv and with independent programs, and the parameters were recovered by the models
    of this package and of cmprsk, survival and flexsurvcure.

    References
    ----------
    Beyersmann J, Latouche A, Buchholz A, Schumacher M (2009) Simulating competing risks data in survival analysis. Statistics in Medicine 28:956-971.

    Fine JP, Gray RJ (1999) A proportional hazards model for the subdistribution of a competing risk. Journal of the American Statistical Association 94:496-509.

    All references: ``sx_references("sim_surv")``.

    See Also
    --------
    sim_describe, sim_study, sim_trial, sim_normal, cens_exponential

    Examples
    --------
    >>> import survx
    >>> weibull = dict(baseline="weibull", rate=0.2, shape=1.5, formula="~ x", coef=0.5)
    >>> s = survx.sim_surv(n=500, covariates=dict(x=survx.sim_binary(0.5)), causes=dict(death=weibull, relapse=dict(baseline="exponential", rate=0.1)),
    ...                    censoring=survx.cens_exponential(0.08), times=[1, 2, 5], truth_at={"x": [0, 1]}, rng=1)
    >>> s.truth["cif"][:, 2, 0].round(3).tolist()                                                # death by time 5 at x = 0 and 1
    [0.723, 0.82]

    A mixture cure model, the wanted proportions instead of the rates, and a Fine-Gray design:

    >>> cured = survx.sim_surv(n=200, causes=dict(baseline="weibull", rate=0.2, shape=1.4), cure=dict(fraction=0.3), censoring=survx.cens_administrative(20), rng=2)
    >>> solved = survx.sim_surv(n=200, causes=dict(death=dict(baseline="weibull", rate=0.2, shape=1.5), relapse=dict(baseline="exponential", rate=0.1)),
    ...                         target=dict(censored=0.3, events=dict(death=2, relapse=1)), rng=3)
    >>> gray = survx.sim_surv(n=200, covariates=dict(x=survx.sim_normal()), censoring=survx.cens_exponential(0.1), rng=4,
    ...                       causes=dict(a=dict(scale="subdistribution", plateau=0.6, baseline="exponential", rate=1, formula="~ x", coef=1), b=dict(baseline="exponential", rate=1)))
    """
    args = {k: v for k, v in locals().items() if k != "rng"}
    if causes is None:
        raise InvalidTypeError("causes is required: a dict (one cause: baseline, scale, formula, coef and parameters), or a list or dict of such dicts for several causes")
    seed = resolve_seed(rng)
    out = simulate(Args(**args, seed=seed))
    shown = {k: v for k, v in args.items() if v is not None and not (k == "tau" and v == float("inf") or k == "truth" and v is True or k == "truth_paths" and v == 100000)}
    return SurvXSim(model_call=call_text("sim_surv", {**shown, "rng": seed}), data=out.data, truth=out.truth, settings=out.settings,
                    _record=Record("sim_surv", {k: v for k, v in args.items() if k not in ("data", "covariates", "causes")}, seed=seed, seed_from="generator" if isinstance(rng, np.random.Generator)
                                   else "user"))


