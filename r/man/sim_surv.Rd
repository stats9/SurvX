\name{sim_surv}
\alias{sim_surv}
\title{Simulate survival or competing-risks data with a known truth}
\usage{
sim_surv(
  n = NULL,
  causes,
  data = NULL,
  covariates = NULL,
  cor = NULL,
  censoring = NULL,
  censoring_strata = NULL,
  entry = NULL,
  interval = NULL,
  cluster = NULL,
  frailty = NULL,
  cure = NULL,
  target = NULL,
  tau = Inf,
  round = NULL,
  separable = NULL,
  truth = TRUE,
  times = NULL,
  tmax = NULL,
  truth_at = NULL,
  seed = NULL,
  rng = c("R", "core"),
  time_covariates = NULL,
  truth_paths = 1e+05,
  weights = NULL,
  measure_times = NULL,
  marker = NULL,
  trial = NULL
)
}
\arguments{
\item{n}{number of subjects, at most 1e8. Omit it when \code{data} is given (then \code{n = nrow(data)}).}

\item{causes}{the event processes. Besides the elements listed below, a cause may have \code{offset} (a one-sided formula: a known term of
the linear predictor with coefficient one; with \code{scale = "cif"} as \code{directcif(cause_offset = )}), \code{anc} (cause-specific
hazards: covariates on the shape parameters as \code{parsurv(anc = )}, \code{anc = list(shape = list(formula = ~ z, coef = 0.3))},
coefficients on the estimation scale of \code{parsurv()}) and \code{strata} with \code{by} (a baseline by stratum:
\code{strata = ~ g, by = list(a = list(rate = 1), b = list(rate = 2))}, each element replacing parameters of the cause; not with
\code{entry}, \code{target}, \code{separable}, \code{time_covariates} or discrete time, and without the population truth). The event
processes are given as: one list, or a named list of lists for several causes (the names label the causes; the codes are
1, 2, ... in the order given). Each list has the elements \code{baseline} (\code{"exponential"}, \code{"weibull"} (default),
\code{"gompertz"}, \code{"lognormal"}, \code{"loglogistic"}, \code{"gengamma"}, \code{"rp"}, \code{"pwexp"}), \code{scale} (\code{"PH"},
\code{"AFT"}, \code{"PO"} or \code{"additive"}; default PH for the exponential, Weibull, Gompertz, \code{rp} and \code{pwexp}, AFT for the others), \code{formula}
(one-sided, over the columns of \code{data}, written out: a dot and \code{offset()} are refused), \code{coef} (one value per covariate column, named or in order), and the baseline
parameters on their natural scale: \code{rate} (PH: the baseline hazard multiplier, \eqn{H(t) = rate \cdot t^{shape}} for the Weibull),
\code{shape} (Weibull PH: \eqn{\kappa}{kappa}; Weibull AFT: \eqn{\kappa = 1/\sigma}{kappa = 1/sigma}, the shape of the hazard; Gompertz: the rate
of change of the hazard, any sign; log-normal, log-logistic and generalised gamma: \eqn{\sigma}{sigma}), \code{location} (AFT: the
intercept of log time), \code{Q} (generalised gamma), \code{cuts} and \code{rates} (piecewise exponential: the cut points and one rate
per interval). \code{scale = "PO"} and \code{"additive"} (cause-specific hazards; baselines exponential, Weibull, Gompertz, \code{rp},
\code{pwexp}, \code{table} or \code{cox}, whose parameters describe the baseline at covariates zero): proportional odds,
\eqn{\{1 - S_k(t \mid x)\} / S_k(t \mid x) = e^{\beta^\top x} (e^{H_{k0}(t)} - 1)}{(1 - S_k) / S_k = exp(beta'x) (exp(H_k0(t)) - 1)} with
\eqn{S_k = \exp(-H_k)}{S_k = exp(-H_k)}, and additive hazards, \eqn{h_k(t \mid x) = h_{k0}(t) + \beta^\top x}{h_k(t | x) = h_k0(t) + beta'x}, which
must not be negative for any row. Not offered with \code{frailty}, \code{tt}, \code{cure}, \code{separable}, \code{time_covariates} or
\code{target$events}; \code{anc} with \code{"PO"} only. Two further baselines are hazards that are constant between given times (the piecewise exponential built from them):
\code{baseline = "table"} with \code{times} and \code{cumhaz} (the cumulative hazard at those times, both increasing; linear in between,
from 0 at time 0), and \code{baseline = "cox"} with \code{fit}, a model of \code{\link{cox}} or \code{\link{csc}} (then with \code{cause}),
whose baseline cumulative hazard at covariates zero is taken at its failure times (Breslow 1974), with \code{stratum} for a stratified fit.
\code{baseline = "user"} with one of \code{hazard} or \code{cumhaz}, a vectorised function of time (covariates act through
\code{formula}, \code{coef} and \code{tt}), and \code{grid}, increasing times that cover the study. \code{hazard} may instead be a function
\code{(t, x)} of times and of one row of the covariates (a hazard that does not separate into a baseline and effects): then every cause
is of this form or a function of time, with \code{baseline}, \code{hazard} and \code{grid} only, the options are \code{data} or \code{covariates},
\code{censoring}, \code{tau} and the truth, and the function is evaluated for every subject. For the baselines: the function is evaluated by R on the grid
and the hazard of each interval is constant (its mean over the interval for \code{hazard}, three-point Gauss rule; the increase of \code{cumhaz}
divided by the length). The largest difference of the baseline survival at the middle of the intervals from that of the function is printed.
In \code{tt}, \code{g} may also be a vectorised function of time with \code{grid}: \eqn{g} is linear between the grid times and constant
outside them; the largest difference at the middle of the intervals is printed.
Only the baseline is taken from the fit: \code{formula} and \code{coef} state the effects as for every baseline (\code{coef = coef(fit)}
repeats the fitted ones). Nothing is known after the last time, so \code{tau} (or administrative censoring) must not exceed it.
\code{scale = "subdistribution"} (first cause only, with exactly two causes) makes the subdistribution hazard of that
cause proportional, as in the Fine and Gray model: \code{plateau} is the limit \eqn{p_0 \in (0, 1)}{p0 in (0, 1)} of the baseline
cumulative incidence, \code{formula} and \code{coef} are the subdistribution covariates and coefficients, and the remaining elements
(\code{baseline}, \code{rate}, \code{shape}, ...) define the baseline distribution G of the time to this cause, a proper distribution
without covariates; the second cause is the competing cause, with its own cause-specific specification (its time given that it
happens has the distribution of that specification). \code{scale = "cif"} (every cause) generates from a joint model of the cumulative
incidence as fitted by \code{directcif(estimation = "joint")}: \code{baseline} (\code{"gompertz"} (default), \code{"gompertz3"},
\code{"weibull"}, \code{"mix_weibull"}, \code{"mix_loglogistic"}, \code{"mix_lognormal"}, \code{"logistic3"}, \code{"spline"}), its
natural parameters (\code{rho}, \code{tau}, \code{zeta}, \code{lambda}, \code{kappa}, \code{p} (the plateau of the baseline), \code{mu},
\code{sigma}, \code{b}, \code{c}; the spline is given by \code{theta} and \code{knots}), \code{link} (\code{"PH"}, \code{"PO"} or a number
\eqn{\alpha \ge 0}{alpha >= 0}; \code{"GOR"} needs its value), and \code{formula} (the same for every cause) with one \code{coef} per cause.
\code{scale = "cif"} for the first cause and \code{scale = "cif_conditional"} for the second generate from the constrained model: the first
cause as above (a baseline with a plateau: not \code{"weibull"} or \code{"spline"}), the second with \code{cond} (\code{"logistic"},
\code{"weibull"}, \code{"loglogistic"}, \code{"lognormal"}), the parameters of that distribution (\code{rate} and \code{centre};
\code{lambda} and \code{kappa}; \code{mu} and \code{sigma}) and optionally \code{timing_formula}, \code{timing_coef},
\code{shape_formula}, \code{shape_coef} (covariates of the location and of the shape of that distribution, as \code{timing} and
\code{shape} of \code{\link{directcif}}). Instead of these, \code{theta} gives the whole parameter vector on the estimation scale of \code{\link{parsurv}}
(location, coefficients, shape parameters), and for \code{"rp"} \code{knots} (on the log-time scale) are required. The coefficients of
\code{formula} are then part of \code{theta} and \code{coef} is left out.
With the proportional-hazards scale a cause may also have \code{tt}, a time-varying effect on its hazard: a list with \code{formula}
(one-sided, over the covariates), \code{g} (\code{"linear"}: the log hazard ratio changes in proportion to \eqn{t}; \code{"log"}: to
\eqn{\log t}{log t}; \code{"step"}: it is constant between the times of \code{cuts}) and \code{coef}; or a list of such lists. The effect
is added to that of \code{formula} and \code{coef} of the cause. For \code{"linear"} and \code{"log"}, \code{coef} has one value per covariate
column. For \code{"step"}, \code{cuts} holds increasing positive times and \code{coef} is a matrix with one row per covariate column and one
column per interval after a cut (a vector when there is one covariate column or one cut): the departure of the log hazard ratio in that
interval from its value before the first cut. With \code{scale = "subdistribution"}, \code{tt} may be given to the first cause (any
baseline G) and acts on its subdistribution hazard. \code{tt} is not offered with \code{cure} or with the scales \code{"cif"} and
\code{"cif_conditional"}. A cause with \code{scale = "cif"} and \code{baseline = "spline"} may instead have \code{tvc}, a time-varying
effect as in \code{directcif(tvc = )}: a list with \code{formula} (one-sided) and \code{coef}, a matrix with one row per covariate column
and one column per spline coefficient \eqn{\gamma_1, \ldots, \gamma_{M-1}}{gamma1, ..., gamma(M-1)} of the \eqn{M} knots (a vector when
there is one covariate column). When there are several causes and one of them has a spline baseline, a finite \code{tau} is required.
\code{scale = "discrete"} (given to exactly two causes: the first is the event of interest, the second the competing event) generates in
discrete time: \code{breaks} (increasing, starting at 0: interval \eqn{j} is \eqn{(b_j, b_{j+1}]}{(b[j], b[j+1]]}; the same for both causes,
it may be left out of the second), \code{intercept} (the log odds of the hazard when every covariate is zero: one number, or one per
interval) and optionally \code{formula} (one-sided, over the covariates) with \code{coef} (the log odds ratios: one value per covariate
column, or a matrix with one row per column and one column per interval). The two causes may have different formulas. Not offered with
\code{entry}, \code{round}, \code{interval}, \code{cluster}, \code{frailty} or \code{cure}.}

\item{data}{a data frame of covariates (one row per subject), used by the \code{formula} of the causes and of the censoring model.}

\item{covariates}{instead of \code{data}: a named list that describes the covariates to draw, each element one of \code{\link{sim_normal}},
\code{\link{sim_binary}}, \code{\link{sim_categorical}}, \code{\link{sim_uniform}}, \code{\link{sim_fixed}} or a function of \code{n} that
returns \code{n} values (evaluated in R). Needs \code{n}; not together with \code{data}. The truth is then computed at one reference row
(normal: the mean, binary: 0, categorical: the first level, uniform: the midpoint) unless \code{truth_at} is given; with a fixed or
function covariate the default is the distinct rows of the generated data, as for \code{data}. The covariate columns are stored with the data.}

\item{cor}{correlation of the covariates drawn by the package: one number (the same for every pair) or a symmetric positive definite
matrix with unit diagonal over them, in the order given (or named). It is the correlation of the underlying normal vector of a Gaussian
copula, which equals the correlation of the covariates for normal ones only; the association of binary and categorical covariates is
weaker. Default independent.}

\item{censoring}{\code{NULL} (no random censoring), one mechanism of \code{\link{sim_censoring}} (\code{cens_exponential()},
\code{cens_weibull()}, \code{cens_uniform()}, \code{cens_administrative()}, \code{cens_dependent()}), a function of \code{n} (or of \code{n}
and \code{data}) that returns \code{n} positive censoring times (evaluated in R), or a list of them: the earliest time of a subject wins. As
before, one specification list in the form of a cause (\code{baseline}, \code{rate}, \code{formula}, \code{coef}, ...) is one parametric
censoring model. All are independent of the event given the covariates, except \code{cens_informative()} (see \code{frailty}).
With \code{scale = "discrete"}, censoring may also be a hazard in discrete time, \code{list(scale = "discrete", intercept = , formula = ,
coef = )} as for a cause: in every interval it comes before both events, may depend on the time-varying covariates, and the follow-up of a
censored subject ends at the middle of the interval.}

\item{censoring_strata}{\code{NULL} (one censoring model for everybody) or a one-sided formula such as \code{~ g} that gives the censoring group of
each subject from the covariates (a factor, character or numeric variable). \code{censoring} is then a named list with one entry per group
level: a mechanism, a list of mechanisms or \code{NULL} (no censoring in that group). Groups draw their censoring times independently with
their own streams; a \code{cens_administrative()} of a group censors the subjects of that group at that time, while \code{tau} stays the
horizon of the truth. Needs \code{data} or \code{covariates}. Offered with \code{entry} too (the entry mechanism is not grouped).}

\item{entry}{\code{NULL} (every subject is followed from time 0) or the time of entry into observation (delayed entry, left truncation): one
mechanism of \code{\link{sim_censoring}} (\code{cens_uniform()}, \code{cens_exponential()}, \code{cens_weibull()}, \code{cens_dependent()}; the entry
may depend on the covariates, never on the event) or a function of \code{n} (or of \code{n} and the covariate \code{data}) that returns \code{n}
non-negative times (evaluated in R). A subject is observed only if its observed time (event, censoring or \code{tau}) is later than its entry
time; the others are discarded and redrawn until \code{n} are observed (needs \code{n} and \code{covariates}, not \code{data}). The data gain the
column \code{entry}, before \code{time}; use \code{Event(time, status, entry = entry)}.}

\item{interval}{\code{NULL} (event times observed exactly or right-censored) or interval censoring by periodic examinations:
\code{list(visits = , miss = 0, jitter = 0)}. \code{visits} holds the scheduled examination times (increasing, positive); each is missed
with probability \code{miss} (in [0, 1)) and takes place at the scheduled time plus a normal error of standard deviation \code{jitter},
drawn for every subject and examination. Follow-up ends at the censoring time or at \code{tau}; later examinations do not take place.
One scheduled time gives current status data. The columns \code{time} and \code{status} are replaced by \code{left}, \code{right} and
\code{status}: the event lies in \code{(left, right]}, \code{right = Inf} with \code{status = 0} when it was not detected. The outcome is
\code{\link{Interval}(left, right)}, or \code{Interval(left, right, cause = status)} for several causes. Not offered with \code{entry},
\code{round} or \code{target}.}

\item{cluster}{\code{NULL}, or \code{c(k, m)}: \code{k} clusters of \code{m} subjects each (then \code{n = k * m}; give \code{n} only if it agrees), or a
one-sided formula such as \code{~ centre} that names a column of \code{data} or \code{covariates} (clusters of any sizes). The data gain the
column \code{cluster} (integer, 1 to \code{k}) after \code{status}; for a formula the named column is used as it is. Without \code{frailty} the
clusters carry no dependence. Not offered with \code{entry}.}

\item{frailty}{\code{NULL} or a list that describes an unobserved frailty \eqn{z} with mean one, which by default (\code{type = "conditional"})
multiplies the hazard of every cause; with \code{scale = "subdistribution"} it multiplies the subdistribution hazard of the first cause (the model
of \code{\link{fg}} with \code{frailty()}) and the hazard of the time distribution of the second. Elements:
\code{dist} (\code{"gamma"}, default, or \code{"lognormal"}), \code{variance} (the variance of \eqn{z}, positive; required), \code{level}
(\code{"cluster"}, the default when \code{cluster} is given: one frailty per cluster; or \code{"subject"}, the default without \code{cluster}),
\code{shared_across_causes} (\code{TRUE}, default: one frailty for all causes of a subject or cluster; \code{FALSE}: one per cause) and \code{cor}
(only with \code{shared_across_causes = FALSE}: a number or a \eqn{K \times K}{K x K} correlation matrix of the frailties of the causes, through a Gaussian
copula; default independent). The causes need a proportional-hazards baseline (\code{scale = "PH"}). The stored truth is conditional on a frailty of one;
the drawn frailties are in \code{x@truth$latent} (column \code{frailty}, or \code{frailty_<cause>}). Not offered with \code{entry} (the subjects discarded
for an event before entry would change the distribution of the frailty among those that remain). Conditional frailties are not offered with the scales
\code{"cif"} and \code{"cif_conditional"}. \code{type = "marginal"} (with the scales \code{"subdistribution"}, \code{"cif"} and
\code{"cif_conditional"}; \code{dist = "gamma"}, one effect per cluster) keeps the cumulative incidence of the model as the marginal one and makes
the event of the first cause dependent within a cluster: conditionally on \eqn{z},
\eqn{P_1(t \mid x, z) = 1 - \exp[-z \psi^{-1}\{1 - P_1(t \mid x)\}]}{P_1(t | x, z) = 1 - exp[-z psi^-1(1 - P_1(t | x))]}, with \eqn{\psi}{psi} the
Laplace transform of the gamma distribution (Scheike et al. 2010). The truth is then marginal, the one to compare with \code{cluster()} fits.}

\item{cure}{\code{NULL} or a list that makes a fraction of the subjects cured (they never fail): \code{type} (\code{"mixture"}, the default, or \code{"nonmixture"},
the promotion-time model), \code{fraction} (required: the cured fraction when every covariate of \code{formula} is zero, one number in (0, 1)), and \code{formula}
and \code{coef} (optional: a one-sided formula in the covariates and one log-odds coefficient per column, as in the \code{cure} formula of \code{\link{cure}}).
The cured fraction of a subject is \eqn{\pi = \mathrm{expit}(\mathrm{logit}(\mathrm{fraction}) + \gamma^\top z)}{pi = expit(logit(fraction) + gamma'z)}. The
single cause of \code{causes} is the latency of the subjects who are not cured (any baseline, PH or AFT, with covariates). Cured subjects have an infinite
event time (\code{x@truth$latent$event}) and are observed as censored at \code{tau} or at their censoring time, so \code{tau} or \code{censoring} is required.
The truth is the survival function of the population and the cured fraction (\code{x@truth$cure}). Needs exactly one cause; not offered with \code{frailty} or with
the scales \code{"cif"}, \code{"cif_conditional"} and \code{"subdistribution"}.}

\item{target}{\code{NULL} or a list that states the wanted proportions instead of the parameters that produce them. \code{censored}: the censoring
proportion of the population (one number in (0, 1)), including administrative censoring, \code{tau} and cured subjects; the one random mechanism of
\code{censoring} (an exponential one when none is given) has its rate (for \code{cens_uniform()} its upper bound \code{max}) solved, its other
parameters and its covariate effects kept. \code{events}: the shares of the causes among the observed events, one positive number per cause (named
or in the order of \code{causes}; \code{c(2, 1)} means two events of the first cause for one of the second); the baseline hazard of the first cause
is kept and those of the other causes are multiplied. Covariate coefficients are never changed. The values refer to the population: a sample of
size \code{n} varies around them. The solved parameters are printed and stored in \code{x@settings$target}, and the truth is that of the solved model.}

\item{tau}{the administrative censoring time (one positive number; \code{Inf}, the default, for none). It is also the horizon of the
restricted mean of the truth.}

\item{round}{\code{NULL} (times as drawn) or \code{list(step = s)}: the observed times become \code{ceiling(t / s) * s} (a time never becomes 0;
a time past \code{tau} stays at \code{tau}), or \code{list(digits = d)}: rounded to \code{d} decimals, at least \code{10^-d}, to produce tied
times. The latent times of the truth are not rounded.}

\item{separable}{\code{NULL} (default) or the request for the true separable effects of a treatment: \code{list(treatment = , cause = 1)},
with \code{treatment} the name of a covariate that takes two values (a column of \code{data} or an element of \code{covariates}) and
\code{cause} the number or name of the event of interest (with \code{scale = "discrete"} the first one). The treatment has two components:
one acts as \eqn{a_Y}{a_Y} on the hazard of the event of interest, the other as \eqn{a_D}{a_D} on the hazards of all other causes. Needs at
least two causes given by cause-specific hazards or \code{scale = "discrete"}, and \code{truth = TRUE}. Covariates whose \code{formula}
uses the treatment are refused. The assignment of the treatment is randomised (\code{sim_binary(p)}) or depends on the covariates
(\code{sim_binary(p, formula, coef)}, see \code{\link{sim_covariates}}).}

\item{truth}{\code{TRUE} (default) computes the true cumulative incidence, survival and restricted mean; \code{FALSE} skips it.}

\item{times}{times at which the truth is evaluated (increasing). Default: 50 equally spaced times up to \code{tmax} (100 with a hazard function of time and covariates).}

\item{tmax}{largest time of the truth; default \code{tau} if finite, else the 0.99 quantile of the generated event times.}

\item{truth_at}{a data frame of covariate values at which the truth is computed (one row each, at least one); default: the distinct covariate rows of
\code{data} (at most 50; more need this argument), or one row without covariates. Any number of rows may be named; the truth has one value per row,
time and cause, so give few \code{times} with thousands of rows.}

\item{seed, rng}{random numbers as in \code{\link{power_surv}}: \code{rng = "R"} (default) uses R's generator (\code{seed = NULL}: the
state of \code{set.seed()} governs the result; a number gives the same data on every call and leaves the session's generator
as it was); \code{rng = "core"} uses the generator of the C++ core and needs a whole number as \code{seed}. The data of the first \eqn{m}
subjects do not depend on \code{n} (also with \code{entry =}), unless a function given by the user draws covariates, censoring or entry
times in a way that depends on the number asked for.}

\item{time_covariates}{\code{NULL} (default) or covariates that change over follow-up, in discrete time (\code{scale = "discrete"}) or with
hazards in continuous time (then \code{measure_times} is needed): a named list,
one list per covariate, with \code{type} (\code{"binary"} or \code{"normal"}), \code{intercept} (one number: log odds for a binary
covariate, mean for a normal one), \code{formula} (one-sided) and \code{coef} (one value per column), \code{sd} (normal only),
\code{initial} (the model of the value at time 0: \code{intercept}, \code{formula}, \code{coef}, \code{sd}; default the same intercept and
\code{sd} without covariates) and \code{component} (\code{"Y"} or \code{"D"}: which component of the treatment acts on the covariate,
needed with \code{separable} when its formula uses the treatment). A formula may use the baseline covariates, the current value of a
covariate listed earlier, the previous value of any covariate (written \code{name_lag}) and \code{k}, the number of the interval. The
formulas of the causes and of the censoring use the values in force in the interval (and \code{name_lag}). Up to 98 covariates.}

\item{truth_paths}{number of covariate histories of the Monte Carlo truth with \code{time_covariates} (default 100000, divided among the
covariate rows with at least 2000 each; from 1000 to 1e7). Not used otherwise.}

\item{weights}{\code{NULL} (default), a one-sided formula such as \code{~ w} or a function of the data frame of covariates: positive case
weights, written to the column \code{weight}. They depend on the covariates only and do not change the model that generated the data.}

\item{measure_times}{\code{NULL} (default) or, for \code{time_covariates} with hazards in continuous time, the times at which the
covariates are measured (increasing, starting at 0). A value holds from its measurement to the next one. The causes are cause-specific
hazards of any baseline (one cause or several; no \code{tt}); their formulas use the current values, \code{name_lag} and \code{k}. The
data have one row per subject and interval (\code{id}, \code{start}, \code{stop}, \code{status}); censoring mechanisms depend on the
baseline covariates. Not offered with \code{separable}, \code{entry}, \code{interval}, \code{round}, \code{cure} or \code{target}.}

\item{marker}{\code{NULL} (default) or a list that adds markers with a known relation to the event, for the study of
\code{\link{auc_t}}, \code{\link{brier_score}}, \code{\link{calibration}}, \code{\link{cindex}}, \code{\link{decision_curve}} and
\code{\link{assess}}: \code{time} (required), the horizon of the predicted risk, not later than \code{tau}; \code{cause} (default 1; number
or name); \code{noise} (default 1), the standard deviation \eqn{\sigma}{sigma} of the error on the logit scale, 0 or at least 0.01;
\code{intercept} (default 0) and \code{slope} (default 1, positive), the calibration intercept \eqn{\alpha}{alpha} and slope
\eqn{\beta}{beta} of the predicted risk; \code{thresholds} (default 0, 0.01, ..., 0.5) of the net benefit; \code{rows} (default 5000, from
100 to 20000), the number of covariate rows of the truth. Several markers: name them in \code{noise}, \code{intercept} or \code{slope},
for example \code{noise = c(good = 0.5, poor = 2)}; their errors are independent. With \eqn{F} the true cumulative incidence of the
cause at \code{time} given the covariates, the column \code{marker} (or the marker's name) is the score
\eqn{M = \mathrm{logit}\,F + \sigma e}{M = logit F + sigma e}, \eqn{e} standard normal, and the column \code{marker_risk}
(\code{<name>_risk}) is the predicted risk \eqn{\mathrm{expit}\{(M - \alpha)/\beta\}}{expit((M - alpha) / beta)}, so that
\eqn{\mathrm{logit}\,F = \alpha + \beta\,\mathrm{logit}\,r}{logit F = alpha + beta logit r} when \eqn{\sigma = 0}{sigma = 0}. The markers
do not change the event and censoring times. A true risk that is 0 or 1 to machine accuracy is taken as
\eqn{10^{-12}}{1e-12} or \eqn{1 - 10^{-12}}{1 - 1e-12}. Needs covariates; not offered with \code{entry}, \code{time_covariates}, discrete time or
a frailty that multiplies the hazard.}

\item{trial}{\code{NULL} (default) or a trial layout made by \code{\link{sim_trial}}: staggered entry, analyses in calendar time
or at numbers of events and changes of arm. Not with \code{entry}, \code{interval}, \code{round}, \code{target},
\code{time_covariates}, \code{separable}, a finite \code{tau} or discrete time.}
}
\value{
An S7 object of class \code{SurvXSim}. \code{as.data.frame()} gives the data: \code{entry} (only with \code{entry =}), \code{time}, \code{status} (0 censored, otherwise
  the cause code), \code{cluster} (only with \code{cluster =}) and the covariates of \code{data} or \code{covariates}. With \code{entry =}, \code{x@settings$discarded} is the number of subjects drawn and not observed before the
  last one observed, and \code{x@settings$generated} the number drawn up to that one. \code{summary()} adds the numbers of events by cause and the proportion censored; the
  truth is in \code{x@truth} (a list: \code{times}, \code{at} (the covariate rows), \code{cif} (array rows x times x causes), \code{survival}
  (rows x times), \code{rmst}, \code{tau_rmst}, and \code{latent}, the event and censoring times before censoring and, with \code{frailty}, the
  frailties drawn; with \code{frailty} also \code{x@truth$frailty}, the distribution, variance, level and sharing; \code{population}, when present,
  holds what \code{summary()} needs to compute the cumulative incidence of the whole population).
With \code{scale = "discrete"} the truth consists of step functions of the interval ends, \code{times} are the \code{breaks} unless given,
and \code{tau} is at most the last break. With \code{separable =}, \code{x@truth$separable} is a list: \code{treatment}, \code{levels}
(the values that stand for \eqn{a = 0} and \eqn{a = 1}), \code{cause}, \code{rows} (the number of covariate rows averaged over),
\code{identified}, \code{risk} (data frame \code{a_y}, \code{a_d}, \code{time}, \code{risk}: the cumulative incidence of the event of
interest under the four combinations) and \code{effects} (data frame \code{effect}, \code{contrast}, \code{time}, \code{difference},
\code{ratio}, in the layout of \code{\link{separable_effects}}).
With \code{marker =}, \code{x@truth$marker} is a list: \code{time}, \code{cause}, \code{rows} and \code{rows_drawn} (whether the covariate
rows were drawn from \code{covariates}), \code{summary} (one row for the true risk itself, \code{true_risk}, and one per marker:
\code{prevalence}, \code{auc}, \code{cindex}, \code{brier}, \code{brier_null}, \code{ipa}, \code{oe}, \code{ici}, \code{e50}, \code{e90},
\code{calibration_intercept}, \code{calibration_slope}), \code{calibration} (\code{marker}, \code{predicted}, \code{observed}),
\code{net_benefit} (\code{model}, \code{threshold}, \code{net_benefit}, with \code{"treat all"} and \code{"treat none"}) and
\code{true_risk}, the true risk of every subject.
}
\description{
Draws a data set of times and causes from cause-specific hazards of the parametric families of \code{\link{parsurv}}, or from a model of
the subdistribution hazard or of the cumulative incidence, or from logistic hazards in discrete time, with censoring and optionally delayed
entry, clusters with a frailty or a cured fraction, and returns it together with the true cumulative incidence, survival and restricted mean
of the generating model and, on request, the true separable effects of a treatment. In discrete time the covariates may change over follow-up.
One event type is the case of one cause.

\strong{Use it when} data with a known truth are needed to check a model of the package, to study bias, coverage or power, or to build a
reproducible example: cause-specific hazards, a proportional subdistribution hazard (Fine and Gray model), a direct model of the
cumulative incidence (\code{\link{directcif}}, joint or constrained, links PH, PO and generalized odds rate) or competing events in
discrete time (the data structure of \code{\link{separable_effects}}).
\strong{Use something else when} the data should come from a model that is not one of these (see the sections below), when power for a planned
trial is wanted (\code{\link{power_surv}} with \code{method = "simulation"}), or when new data should come
from a model already fitted (\code{\link{simulate_fit}}).
}
\section{Details}{

True values of a marker. The covariate distribution is represented by \code{rows} covariate rows with equal probability: a new sample
drawn from \code{covariates}, or else the rows of the data (equally spaced ones of larger data). Over these rows the values are:
\code{auc}, the probability that a subject with an event of the cause by \eqn{t} has a larger score than a subject without it (all of the
latter, the controls of \code{\link{auc_t}}); \code{cindex}, the concordance truncated at \eqn{t} of Wolbers et al. (2014), the quantity
of \code{cindex(method = "uno", tau = t)}; \code{brier} and \code{ipa}, those of \code{\link{brier_score}}; \code{calibration}, the
probability of the event by \eqn{t} given the predicted risk; \code{oe}, \code{ici}, \code{e50}, \code{e90} of that curve;
\code{calibration_intercept} and \code{calibration_slope}, the logistic regression of the event indicator on the logit of the predicted
risk (with noise they differ from \code{intercept} and \code{slope}: noise lowers the slope); \code{net_benefit}, that of
\code{\link{decision_curve}}. Averages over the error of the marker are normal probabilities or the trapezoidal rule. The remaining error
is the Monte Carlo error of the covariate rows, which decreases with \code{rows}. The construction of the marker is an extension without
a published source.
The cause-specific hazards \eqn{h_k(t \mid x)}{h_k(t | x)} determine the whole process. For each subject the survival time \eqn{T} solves
\eqn{\sum_k H_k(T \mid x) = -\log U}{sum_k H_k(T | x) = -log U} (numerical inversion), and the cause is \eqn{k} with probability
\eqn{h_k(T) / \sum_j h_j(T)}{h_k(T) / sum_j h_j(T)} (Beyersmann et al. 2009, sec. 3.2). When every cause has a closed-form quantile (exponential, Weibull, Gompertz, log-normal, log-logistic) the same process is drawn faster as the minimum of independent latent times, one per cause, each by exact inversion of its own survival function; the cause is the index of the minimum (the two constructions give the same joint law of time and cause, ibid. sec. 3.1). The hazards are those of \code{\link{parsurv}}:
PH families \eqn{H(t) = \exp(\eta) H_0(t)}{H(t) = exp(eta) H0(t)} with \eqn{H_0 = t} (exponential), \eqn{t^\kappa}{t^kappa}
(Weibull) or \eqn{(e^{at} - 1)/a} (Gompertz); AFT families \eqn{\log T = \mu + \sigma W}{log T = mu + sigma W}; \code{rp} and \code{pwexp} as in
\code{\link{parsurv}}. A subject whose all-cause hazard stays bounded (for example a Gompertz hazard that falls) may never fail: its event
time is infinite and it is observed as censored at \code{tau} or at its censoring time; without either, the function stops with a message.

With \code{tt} the hazard of cause \eqn{k} is \eqn{h_k(t \mid x) = h_{k0}(t \mid x) \exp\{\sum_j g_j(t) \gamma_j^\top z_j\}}{h_k(t | x) = h_k0(t | x) exp(sum_j g_j(t) gamma_j'z_j)}
(a hazard model with time-dependent coefficients, Therneau and Grambsch 2000, sec. 6.2). The time and the cause are drawn from the same two
steps as above (Beyersmann et al. 2009, sec. 3.2 and 4.5); the cumulative hazard and the true cumulative incidence are integrals computed by
the core with a 20-point Gauss-Legendre rule on panels in \eqn{\log t}{log t} that break at the cuts and at the knots of the baseline; the first panel starts low enough that the cumulative hazard below it is under
\eqn{10^{-7}}{1e-7}. With
\code{g = "log"} the hazard behaves near zero like a power of \eqn{t}; when this power is \eqn{-1} or less for some covariate value the
cumulative hazard is infinite and the specification is refused. A negative coefficient of a \code{"linear"} effect can bound the cumulative
hazard, so that some subjects never fail.

With \code{tt} on the subdistribution scale the subdistribution hazard of the first cause is
\eqn{\lambda_1(t \mid x) = \lambda_{10}(t) \exp\{\beta^\top x + \sum_j g_j(t) \gamma_j^\top z_j\}}{lambda1(t | x) = lambda10(t) exp(beta'x + sum_j g_j(t) gamma_j'z_j)}
with \eqn{\lambda_{10} = p_0 G' / (1 - p_0 G)}{lambda10 = p0 G' / (1 - p0 G)} (Fine and Gray 1999), the form of the effects that
\code{\link{time_effects}} estimates for \code{\link{fg}}. A subject whose cumulative subdistribution hazard never reaches
\eqn{-\log U}{-log U} has the competing event, so that \eqn{F_2(t \mid x) = \{1 - F_1(\infty \mid x)\} G_2(t)}{F2(t | x) = (1 - F1(Inf | x)) G2(t)};
the integrals use the same quadrature. A positive coefficient of a \code{"linear"} effect can bring \eqn{F_1(\infty \mid x)}{F1(Inf | x)}
to one.

With \code{tvc} the spline of a cause is \eqn{\log u(t) = s(\log t; \gamma + \delta^\top z)}{log u(t) = s(log t; gamma + delta'z)}, the
interaction of the covariate with the restricted cubic spline (Royston and Parmar 2002; Mozumder, Rutherford and Lambert 2018, eq. 21);
the coefficients are those of \code{\link{directcif}} with the same knots. The spline of every subject must increase with time, which is
checked exactly (the derivative is quadratic between knots); otherwise the specification is refused. Every incidence of a spline model
tends to one, so that with several causes the model is defined up to \code{tau} only (an extension of the mixture form below to a finite
horizon): cause \eqn{k} is drawn with probability \eqn{F_k(\tau \mid x)}{F_k(tau | x)}, which must add up to at most one, its time from
\eqn{F_k(t \mid x) / F_k(\tau \mid x)}{F_k(t | x) / F_k(tau | x)}, and the other subjects are censored at \code{tau}. The truth is then
available at times up to \code{tau} and \code{x@truth$plateau} is \code{NA}.

With \code{scale = "subdistribution"} the cause of interest has \eqn{F_1(t \mid x) = 1 - \{1 - p_0 G(t)\}^{\exp(\beta'x)}}{F1(t | x) = 1 - (1 - p0 G(t))^exp(beta'x)}
(Fine and Gray 1999, sec. 6; Beyersmann et al. 2012, eq. 5.59), a proportional subdistribution hazard with baseline \eqn{p_0 G}{p0 G}. The subject has
cause 1 with probability \eqn{1 - (1 - p_0)^{\exp(\beta'x)}}{1 - (1 - p0)^exp(beta'x)}; given cause 1 its time is drawn from
\eqn{F_1(t \mid x) / F_1(\infty \mid x)}{F1(t | x) / F1(Inf | x)} by closed-form inversion, and otherwise it has the competing event at a time drawn
from the second cause (the book's eq. 5.61 with an exponential competing time). Using any proper baseline G and any competing distribution of the
package, instead of the unit exponential of Fine and Gray, is an extension. The cause-specific hazards of such data are not simple (Beyersmann et al.
2012, sec. 5.3.6); the truth stored with the data is the exact cumulative incidence of both causes.

With \code{scale = "cif"} the model is specified through the cumulative incidence \eqn{F_k(t \mid x)}{F_k(t | x)} of every cause (Jeong and Fine
2006, 2007; generalized odds rate link \eqn{F = 1 - \{1 + \alpha e^{\eta} u(t)\}^{-1/\alpha}}{F = 1 - (1 + alpha exp(eta) u(t))^(-1/alpha)}). The subject has
cause \eqn{k} with probability \eqn{F_k(\infty \mid x)}{F_k(Inf | x)} and never fails with the rest of the probability; given cause \eqn{k} its
time has the distribution \eqn{F_k(t \mid x) / F_k(\infty \mid x)}{F_k(t | x) / F_k(Inf | x)} (the mixture form of Larson and Dinse 1985), drawn by
the closed-form inverse of the model for the Gompertz, Weibull and mixture baselines and by root finding for the others. Subjects who never
fail are observed as censored at the administrative time \code{tau} (or at their censoring time); without either the function stops. The
joint model does not force \eqn{\sum_k F_k(\infty \mid x) \le 1}{sum_k F_k(Inf | x) <= 1} (Shi, Cheng and Jeong 2013); a specification that breaks
it for a covariate row is refused with the row. In the constrained model the first cause is as above and the second takes the remaining mass
\eqn{1 - F_1(\infty \mid x)}{1 - F_1(Inf | x)} with the time distribution \code{cond}, so the sum is one for every covariate value. The truth
also holds the plateaus (\code{x@truth$plateau}).
With \code{entry =} the sampling is left truncation (Andersen et al. 1993, sec. III.3.1; Klein and Moeschberger 2003, sec. 3.4): a subject enters the
data only if it is still under observation at its entry time. The subjects are drawn in batches, the unobserved are discarded, and the first \eqn{n} observed are kept (the
number discarded is reported). The truth stored is that of the population (the cumulative incidence, survival and restricted mean given the covariates) and does not change with
the truncation, because the entry is independent of the event given the covariates; estimators that handle delayed entry (\code{Event(time, status, entry = entry)}) estimate it, those that
ignore the entry are biased upwards. \code{round} also rounds the entry times (positive ones), and the comparison is made on the rounded times.

With \code{frailty =} the hazard of cause \eqn{k} of a subject is \eqn{z\, h_k(t \mid x)}{z h_k(t | x)}, with \eqn{z} gamma with shape and rate
\eqn{1/\theta}{1/theta} (mean 1, variance \eqn{\theta}{theta}; Clayton 1978; Hougaard 2000; Duchateau and Janssen 2008) or log-normal with
\eqn{\log z \sim N(-s^2/2, s^2)}{log z ~ N(-s^2/2, s^2)}, \eqn{s^2 = \log(1 + \theta)}{s^2 = log(1 + theta)} (Balan and Putter 2020). Subjects of a
cluster share the frailty of the cluster, which makes their times positively dependent; for the gamma frailty the marginal survival is
\eqn{(1 + \theta H(t))^{-1/\theta}}{(1 + theta H(t))^(-1/theta)} and Kendall's tau of two subjects of a cluster is \eqn{\theta/(\theta + 2)}{theta / (theta + 2)}.
The frailty enters as one extra covariate of the log hazard with coefficient one; the draw is the quantile function of the marginal
applied to one uniform number per unit (or to the normal score of a Gaussian copula when the frailties of the causes are correlated, which is an
extension of the sources, checked by simulation). With \code{censoring = cens_informative()} the censoring hazard is multiplied by the same frailty
raised to \code{strength}, so that censoring depends on the unobserved frailty of the event: it is offered only to study bias, the estimators of
the package assume independent censoring, and the printed output says so.

With \code{cure =} and \eqn{\pi(z)} the cured fraction, \eqn{S_u(t \mid x)}{S_u(t | x)} the survival function of the latency of \code{causes}, the survival
function of the population is \eqn{S(t) = \pi + (1 - \pi) S_u(t)}{S(t) = pi + (1 - pi) S_u(t)} for \code{type = "mixture"} (Boag 1949; Berkson and Gage 1952;
Farewell 1982) and \eqn{S(t) = \pi^{1 - S_u(t)}}{S(t) = pi^(1 - S_u(t))} for \code{type = "nonmixture"} (Yakovlev and Tsodikov 1996; Chen, Ibrahim and Sinha 1999;
in this parametrisation, which is that of \code{\link{cure}} and of \pkg{flexsurvcure} (Lambert et al. 2007), \eqn{\pi} is the cured fraction). The mixture draw
is a Bernoulli draw of the cure followed by the latency; the promotion-time draw inverts \eqn{S} with one uniform number \eqn{u} (cured when
\eqn{u < \pi}{u < pi}, else \eqn{S_u(T) = 1 - \log u / \log \pi}{S_u(T) = 1 - log(u) / log(pi)}), which has the distribution of the minimum of a Poisson number of
latent times in the construction of Chen et al. (1999). The data can be fitted by \code{\link{cure}} with the same formulas.

With \code{interval =} the event times are generated as described above and then observed only at examination times that are independent of
the event (Zeng, Mao and Lin 2016, sec. 2; for several causes, with the type of event known when it is detected, Mao, Lin and Zeng 2017,
sec. 2). \code{left} is the last attended examination before the event (0 when there is none) and \code{right} the first one at or after it.
An examination whose jittered time is zero or negative does not take place. The common schedule with missed examinations and normal
jitter is one choice of the sequence of examinations (an extension of the sources, which leave its distribution open). The latent exact
times are in \code{x@truth$latent$event}, and the stored truth is that of the event time, not changed by the examinations. A subject who
attends no examination has \code{left = 0} and \code{right = Inf}; it carries no information and the model functions drop it. Subjects who
never fail need no \code{tau} or \code{censoring} here, because follow-up ends with the last examination.

With \code{target =} the proportions follow from independent censoring with survival function \eqn{G}: \eqn{P(\mathrm{censored}) = E\{1 - G(T)\}}{P(censored) = E(1 - G(T))}
and \eqn{P(\mathrm{cause}\ k\ \mathrm{observed}) = E\{1(\mathrm{cause} = k) G(T)\}}{P(cause k observed) = E(1(cause = k) G(T))} (Beyersmann et al. 2012, sec. 2.1.3).
The expectations are taken over a calibration sample of 200000 subjects drawn by the same generator (covariates, frailty and cure included), with
the censoring parameter solved by bisection; for \code{events} the hazards of causes 2, ..., K are updated by a fixed-point iteration with the same
random numbers until the log ratio of the shares differs from the target by less than 0.002 (an extension, checked against closed forms). The
error of the solved proportion from the calibration sample is about 0.001. Rounding of the times (\code{round}) is not taken into account.

With \code{scale = "discrete"} the hazards of interval \eqn{j} are
\deqn{\mathrm{logit}\, h_Y(j \mid x) = \alpha_{Yj} + \beta_{Yj}^\top x_Y, \quad \mathrm{logit}\, h_D(j \mid x) = \alpha_{Dj} + \beta_{Dj}^\top x_D,}{logit h_Y(j | x) = alpha_Y(j) + beta_Y(j)'x_Y, logit h_D(j | x) = alpha_D(j) + beta_D(j)'x_D,}
the pooled logistic models of Stensrud et al. (2020), sec. 6.2, and within an interval the competing event precedes the event of interest
(Stensrud et al. 2021, Appendix E): \eqn{h_D}{h_D} is the probability of the competing event given no event before the interval and
\eqn{h_Y}{h_Y} that of the event of interest given also no competing event in the interval. An event of interval \eqn{j} has the time
\eqn{b_{j+1}}{b[j+1]}. The truth is
\eqn{F_Y(j) = \sum_{s \le j} h_Y(s) \{1 - h_D(s)\} S(s - 1)}{F_Y(j) = sum_(s <= j) h_Y(s) (1 - h_D(s)) S(s - 1)} with
\eqn{S(j) = \prod_{s \le j} \{1 - h_Y(s)\} \{1 - h_D(s)\}}{S(j) = prod_(s <= j) (1 - h_Y(s)) (1 - h_D(s))}. Censoring is drawn as in continuous
time (an event and a censoring at the same time count as the event).

With \code{time_covariates =} the data follow Stensrud et al. (2021), sec. 2: in interval \eqn{j} come censoring, the competing event, the
event of interest and then the measurement of the covariates, which is in force in interval \eqn{j + 1}. The hazards are the logistic models
above with the values in force; a binary covariate has \eqn{\mathrm{expit}(\mathrm{intercept} + \gamma^\top z)}{expit(intercept + gamma'z)}
as its probability and a normal one is \eqn{\mathrm{intercept} + \gamma^\top z}{intercept + gamma'z} plus a normal error. The data have one row
per subject and interval (\code{id}, \code{start}, \code{stop}, \code{status}, covariates). The truth is the cumulative incidence averaged over
the covariate processes, computed by Monte Carlo: histories are drawn from the covariate models and the hazards are accumulated exactly
along each (no event is simulated); the largest standard error is stored in \code{x@truth$mcse}. With \code{separable =} this is the
g-formula (19) of the source: the hazard of the event of interest and the covariates of component \code{"Y"} use \eqn{a_Y}{a_Y}, the hazard
of the competing event and the covariates of component \code{"D"} use \eqn{a_D}{a_D}, with the same random numbers for the four
combinations. The covariates of component \code{"D"} are drawn before those of component \code{"Y"} and may not use their current values.
\code{x@truth$separable$estimators} names the weighted estimators of \code{\link{separable_effects}} that are consistent for the mechanism
(sec. 7.1): \code{"ipw_y"} when only covariates of component \code{"D"} depend on the treatment, \code{"ipw_d"} when only those of
component \code{"Y"} do, both when none does, and none when both do.

With \code{separable =} the truth is the g-formula: the cumulative incidence of the event of interest with its hazard evaluated at
\eqn{a_Y}{a_Y} and the hazard of the competing event at \eqn{a_D}{a_D}, averaged over the covariates; in discrete time the sum above
(Stensrud et al. 2020, eq. 10), in continuous time
\deqn{P_1(t, a_Y, a_D) = E \int_0^t \exp\{-\Lambda_1(s | a_Y, W) - \Lambda_2(s | a_D, W)\} d\Lambda_1(s | a_Y, W)}{P_1(t, a_Y, a_D) = E int_0^t exp(-Lambda_1(s | a_Y, W) - Lambda_2(s | a_D, W)) dLambda_1(s | a_Y, W)}
(Martinussen and Stensrud 2020, sec. 2.4). The total effect is \eqn{(1,1) - (0,0)}, the direct effect \eqn{(1,0) - (0,0)} and the
indirect effect \eqn{(1,1) - (1,0)}, with the other decomposition in the same table. The expectation is the mean over the covariate rows of
the data, over 20000 equally spaced rows of larger data (2000 when a cause has \code{tt}, whose cumulative hazard needs its own quadrature
in every row). With a frailty the drawn values enter the average. A frailty shared by the causes, or correlated between the event of
interest and another cause, is an unobserved common cause of the events: the effects are those of the generating model but are not
identified from the covariates, \code{identified} is \code{FALSE} and the printed output says so.
}

\section{Interpreting the result}{

\code{status} follows the coding of \code{\link{Event}}: 0 is censored and 1, 2, ... are the causes. The truth is that of the generating model,
not of the sample: compare a fitted curve with \code{x@truth$cif}, a coefficient with \code{coef}, a restricted mean with
\code{x@truth$rmst}. The proportion of events and of censoring in \code{summary()} shows how informative a sample of this size is. \code{summary()}
also shows, with \code{target}, the target against the solved population value and the sample, and the true cumulative incidence at three times of
the truth grid for up to three covariate rows against the Aalen-Johansen estimate of the subjects with exactly those covariate values (\code{NA}
when fewer than 30 subjects have them, which is the rule for continuous covariates, or after their last follow-up time). In that case, and always with
\code{frailty}, a second table gives the cumulative incidence of the whole population (the true conditional values averaged over the covariates, and
over the frailties drawn) against the Aalen-Johansen estimate of all subjects. The average is taken over the covariate rows of the data, or over
20000 equally spaced rows of larger data (with \code{entry}, over 20000 rows drawn without the truncation), so it differs from the value of the
covariate distribution by a Monte Carlo error that decreases with the number of rows. The estimate of all subjects ignores the covariates: it is
consistent when censoring and entry depend neither on the covariates nor on the frailty; a difference under \code{cens_dependent()},
\code{censoring_strata} or \code{cens_informative()} shows that bias and is not an error of the generator. With \code{frailty}, the truth of the first
table is for a frailty of one and is not to be compared with its estimate.
With \code{separable =}, \code{summary()} shows the four cumulative incidences and the total, direct and indirect effects at three times;
compare them with the estimates of \code{\link{separable_effects}}. That function works on a grid of intervals: on data generated with
\code{scale = "discrete"} and the same \code{breaks} it estimates exactly this quantity, while on data in continuous time a coarse grid
leaves a discretisation difference in the two crossed combinations that decreases as the intervals get shorter.
With \code{time_covariates}, analyse the data with \code{Event(stop, status, entry = start)}. The truth is marginal over the covariate
processes, so it is compared with an estimate that does not condition on them (the Aalen-Johansen estimate in \code{summary()}, which is
biased when censoring depends on a time-varying covariate), or with \code{separable_effects(id = "id")}. A model such as \code{\link{cox}}
with the covariate values in force estimates hazard ratios, which do not give the cumulative incidence by themselves.
}

\section{Assumptions and how to check them}{

Censoring and entry are independent of the event time given the covariates, except with \code{cens_informative()}, which breaks this on
purpose. With cause-specific hazards the causes are those of one competing-risks process, so no dependence between causes has to be specified
(Beyersmann et al. 2009, sec. 3.1); with the scales \code{"subdistribution"}, \code{"cif"} and \code{"cif_conditional"} the cumulative
incidence is specified directly. The generated times are checked against the exact distribution (Kolmogorov-Smirnov and cumulative-incidence
checks in \code{r/tests/testthat/test-simulate.R}); for one data set, compare an estimate with \code{x@truth} or read \code{summary()}.
The separable truth is a property of the generating model. To read it as a causal effect, the two components of the treatment must act
only on their own hazards, which the generating model satisfies by construction; estimating it from data further needs that no unmeasured
variable is a common cause of the two events (broken by a shared frailty).
The estimators of \code{\link{auc_t}} and \code{\link{brier_score}} weight by the censoring distribution without covariates, so their
agreement with the truth of a marker needs censoring that does not depend on the covariates.
}

\section{Messages and common problems}{

\code{'causes' must be ...}: the list of causes is empty or not a list of lists. \code{the ... baseline needs '...'}: a natural parameter of the
baseline is missing. \code{'coef' needs k values}: one coefficient per covariate column (factors give several columns). \code{a subject never
fails}: give \code{tau} or a \code{censoring} model. \code{'truth_at' is needed}: the data have more than 50 distinct covariate rows; name the rows wanted (\code{truth_at = data} for all of them).
\code{rng = "core" needs a whole number as seed}: give \code{seed}. \code{scale = "subdistribution" is given to the first of exactly two causes}:
the cause of interest comes first and has one competing cause. \code{'plateau' ... must be one number in (0, 1)}. \code{the specification of the
subdistribution was refused}: the baseline G must be a proper distribution without covariates (a Gompertz baseline with a negative shape is not).
\code{'entry' is not offered with 'data'}: use \code{covariates} so that discarded subjects can be redrawn. \code{'entry' ... sim_fixed()}: a fixed vector
cannot be redrawn; use a function of \code{n}. \code{'censoring' has no entry for the group(s)}: \code{censoring_strata} needs one named entry per group level. \code{fewer than 0.1\% of the subjects are observed}: the entry times are too late for the event and censoring times
(or for \code{tau}). \code{'entry' with a covariate given by a function: name the covariate rows}: give \code{truth_at} or \code{truth = FALSE}.
\code{give 'data' or 'covariates', not both}; \code{'covariates' needs 'n'}; \code{'cor' ... give 'covariates' too}. \code{covariate 'x': ... must give n values}: a fixed
vector or a user function returned the wrong length or missing values. \code{the covariate specification was refused}: a parameter is out of range
or \code{cor} is not a symmetric positive definite matrix with unit diagonal. \code{'round' ...}: \code{round} takes one of \code{step} (positive)
and \code{digits} (a whole number from 0 to 15). \code{'frailty$variance' must be one positive number}; \code{'frailty' at the level of the cluster needs 'cluster'};
\code{the frailty multiplies the hazard and needs a proportional-hazards baseline}: a log-normal, log-logistic or generalised gamma baseline is AFT by default,
give \code{scale = "PH"} where the family allows it or use another baseline. \code{'cluster' must be two positive whole numbers}; \code{'n' differs from the number
of subjects given by 'cluster'}. \code{cens_informative() needs 'frailty'} (and one frailty shared by the causes). \code{'entry' is not offered with 'cluster' or 'frailty'}. \code{'cure$fraction' must be one number in (0, 1)}; \code{'cure' needs exactly one cause}; \code{'cure' is not offered with 'frailty'}
(or with the scales of the cumulative incidence and subdistribution). \code{subjects never fail ... or they are cured}: give \code{tau} or a \code{censoring} model. \code{'target$censored' ... cannot be reached}: \code{tau}, administrative
censoring or the cured fraction already censor more than that (or the uniform lower bound allows less); the message states the attainable range.
\code{'target$events' ... needs a proportional-hazards specification}: the shares are solved only for cause-specific hazards with \code{scale = "PH"}.
\code{'target' solves one random censoring mechanism}; \code{'target' cannot be combined with a censoring function}; \code{'target' is not offered with 'entry'} or
\code{'censoring_strata'}. \code{'interval$visits' ... must be increasing positive numbers}; \code{'interval' is not offered with} \code{'entry'}
or \code{'round'}, and \code{'target'} not with \code{'interval'}; covariates may then not be named \code{left} or \code{right}.
\code{the specification is not a probability model ... add up to more than 1}: for the covariate row named, the plateaus of the causes of a joint
model of the cumulative incidence exceed one; lower \code{tau}, \code{p} or the coefficients, or use the constrained model.
\code{every cause of a joint model ... has the same 'formula'}: the covariates are common and the coefficients differ by cause.
\code{the link "GOR" needs its value}: give the number \eqn{\alpha}{alpha}. \code{'cond' ... must be one of}: the competing cause of the
constrained model needs one of the four time distributions.
\code{'tt': for some covariate values the cumulative hazard is infinite}: lower the coefficient of the \code{"log"} effect, raise the shape
of the baseline or bound the covariate. \code{'tt' ... needs a proportional-hazards baseline}; \code{'tt' is not offered with} \code{'cure'} or
with the scales of the cumulative incidence; \code{'tt' belongs to the first cause} (subdistribution scale). \code{'tvc' needs
baseline = "spline"}; \code{'tvc': 'coef' needs ...}: one value per covariate column and spline coefficient. \code{several causes with a
spline baseline ... give 'tau'}, or \code{'times' and 'tmax' must not exceed it}. \code{the spline log u(t) does not increase with time}:
change \code{theta} or the coefficients of \code{tvc}. \code{leave 'coef' out}: the coefficients are already part of \code{theta}. \code{unknown element(s)}: a misspelt element of a cause. \code{'tt': 'coef' needs ...}: one value per covariate column (for
\code{"step"}, per column and interval); \code{'cuts' must be increasing positive times}.
\code{'marker' ...}: \code{time} is missing, later than \code{tau} or than the last time of a baseline table; there are no covariates;
several markers are not named; a column name is already used; or the combination is refused (the message gives the reason).
\code{scale = "discrete" is given to exactly two causes}; \code{... is not offered with scale = "discrete"}: the message gives the reason.
\code{'breaks' ... must be increasing numbers that start at 0}; \code{'intercept' ... one finite number or one per interval};
\code{'times' must not exceed} the last break. \code{'separable' must be a list}; \code{... is not a covariate};
\code{... must take exactly two values}; \code{covariate(s) ... depend on the treatment}; \code{separable effects need ... at least two causes};
with the scales \code{"subdistribution"}, \code{"cif"} and \code{"cif_conditional"} the model is not given by the two hazards and the
request is refused; \code{'separable' asks for a truth} (not with \code{truth = FALSE}).
\code{the covariate name(s) ... are used for the outcome of the simulated data}: a covariate may not be named \code{time} or \code{status}.
\code{'truth_at': ... has the value(s) ..., which do not occur in the data}: give levels that the covariate has.
\code{'cor' must be a correlation above -1 and below 1}.
\code{'time_covariates' ... needs scale = "discrete"}; \code{'time_covariates' must be a named list}; \code{the name(s) ... are taken};
\code{'type' must be "binary" or "normal"}; \code{... is not drawn yet} (use \code{name_lag} or reorder);
\code{... depends on the treatment: say with component}; \code{the value at time 0 precedes the treatment};
\code{... draws the covariates of component "D" first}; \code{'target' ... is not offered} and \code{'censoring_strata' is not offered}
with discrete censoring; \code{'truth_paths' ... from 1000 to 1e7}.
}

\section{Works with}{

The data are an ordinary data frame (\code{as.data.frame()}), and the object itself can be given as \code{data}. The outcome is
\code{Event(time, status)}, with \code{entry = entry} for delayed entry. One cause: \code{\link{km}} (it stops on delayed entry; \code{\link{aj}} gives the entry-corrected estimate), \code{\link{cox}} (with
\code{frailty(cluster)} or \code{cluster(cluster)} for clusters), \code{\link{parsurv}}, \code{\link{cure}}. Several causes:
\code{\link{aj}}, \code{\link{csc}}, \code{\link{fg}}, \code{\link{directcif}}, \code{\link{pseudo_glm}} and \code{\link{cifreg_binom}}
(the last two stop on delayed entry). Data of one cause with \code{tt} can be fitted by \code{\link{cox}} with a \code{tt()} term and its
argument \code{tt}, and examined with \code{\link{ph_test}} and \code{\link{time_effects}}. Data with \code{tt} on the subdistribution scale can be fitted
by \code{\link{fg}} and examined with \code{\link{time_effects}} of that fit; data with \code{tvc} are fitted by
\code{directcif(baseline = "spline", tvc = )} with the same knots. Data with \code{interval} are fitted with \code{Interval()} by
\code{\link{turnbull}} (one cause), \code{\link{parsurv}} and \code{\link{directcif}} (joint estimator); the other model functions refuse
\code{Interval()} outcomes with a message, and \code{summary()} shows the truth without a sample estimate.
Data in discrete time are data in \code{time} and \code{status} and go to the same functions as other competing-risks data (their times are
tied by construction); \code{\link{separable_effects}} with \code{breaks} equal to those of the model estimates the separable truth.
Data with \code{time_covariates} are in counting-process form and go to the functions that accept delayed entry
(\code{Event(stop, status, entry = start)}: \code{\link{aj}}, \code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}) and to
\code{\link{separable_effects}} with \code{id = "id"}. Functions that need one row per subject are not to be applied to these rows.
The model of Fine and Gray fitted by \code{\link{fg}} to covariates that depend on the subject's own history has no clear
interpretation, because such a covariate is not defined after a competing event; \code{fg()} runs on these rows, but its coefficients are
not estimates of a quantity of the generating model (use the cause-specific models).
The columns of \code{marker} go to \code{\link{auc_t}}, \code{\link{brier_score}}, \code{\link{calibration}} and
\code{\link{decision_curve}} (\code{<name>_risk}), to \code{\link{cindex}} (the score) and to \code{assess()} through
\code{\link{risk_input}}; the score can also be a covariate of a model. With \code{interval} these evaluators do not apply.
The integrated calibration index in \code{x@truth$marker} is that of the true calibration curve. The estimate of
\code{\link{calibration}} smooths with a working model (a spline of the complementary log-log of the predicted risk in a Cox model, with
competing risks in the model of Fine and Gray; Austin et al.) and need not converge to it when that model does not hold: with two
cause-specific hazards and 100000 subjects the estimate was 0.0995 and the true value 0.0864. \code{calibration(smoother = "pseudo")} uses
no such model.
\code{\link{sim_describe}} writes the complete data-generating mechanism of the object, and \code{\link{report}} puts it into an HTML file.
\code{\link{sim_censoring}}, \code{\link{sim_normal}} and the related constructors describe the
mechanisms. Not defined for a \code{SurvXSim} object: \code{plot()}, \code{coef()}, \code{vcov()}, \code{predict()} and the other generics
of a fitted model (the message says what to use).
}

\section{Validation}{

Generated times were compared with the exact distribution of every baseline (exponential, Weibull, Gompertz, log-normal, log-logistic,
generalised gamma, \code{rp}, \code{pwexp}; PH and AFT) by the Kolmogorov-Smirnov test, the cumulative incidence of the data with the truth for
competing causes, and the independent generators of \pkg{simsurv} and \pkg{flexsurv} (\code{rgengamma}); the subdistribution scale against the
same process written directly in R from the book's equations (Kolmogorov-Smirnov comparison in every covariate cell, proportions of the causes) and
by the recovery of the coefficients with \code{cmprsk::crr}; the models of the cumulative incidence by the uniformity of
\eqn{F_k(T)/F_k(\infty)}{F_k(T)/F_k(Inf)} for all eight baselines and three links, an independent closed form of the Gompertz model, the
empirical cumulative incidence of \code{cmprsk::cuminc} under censoring, and the recovery of the parameters by \code{\link{directcif}} (joint
and constrained). Clusters and frailty: moments and Kolmogorov-Smirnov distance of the frailty and of the marginal
event time against their closed forms, Kendall's tau within a cluster, the correlation of the frailties of two causes, the limit of the
Kaplan-Meier estimate under \code{cens_informative()}, and the recovery of the coefficient and of the frailty variance by \code{\link{cox}} and
\code{survival::coxph} with a gamma frailty (\code{validation/simulate/oracle_sim_frailty.R}). Cure models: the cured fraction by an exact binomial test and the
time of the uncured by Kolmogorov-Smirnov against the closed form of \eqn{S}, for six baselines and both types in every covariate cell, a two-sample
comparison with an independent generator written in plain R (including the Poisson latent-cause construction), and the recovery of the parameters by
\code{\link{cure}} and \code{flexsurvcure::flexsurvcure} (\code{validation/simulate/oracle_sim_cure.R}). Targets: the solved parameters against closed
forms (exponential and competing exponential causes, uniform censoring) and against an independent solution by numerical integration
(\code{validation/simulate/oracle_sim_target.R}). Covariates, censoring mechanisms, censoring groups and delayed entry: the exact
distributions, the observed proportions censored and entering against their closed forms, and truncation-corrected estimates against the
truth (the \code{oracle_sim_*} scripts of the same folder). Covariate-dependent censoring: \code{\link{directcif}} recovers the parameters of
the generating model with the joint estimator and with the weighted estimator when censoring is modelled
(\code{validation/simulate/oracle_sim_weighted.R}).
Interval censoring: every interval against the examination times recomputed independently in R, the probabilities of the observed intervals
against their closed forms for a fixed schedule, and the recovery of the parameters by \code{\link{parsurv}} and \code{\link{directcif}}
(\code{validation/simulate/oracle_sim_interval.R}).
Time-varying effects: the true survival function against its closed forms (a linear effect on an exponential baseline is a Gompertz model, a
logarithmic one on a Weibull baseline is a Weibull model, steps give a piecewise exponential), the cumulative incidences of two causes
against numerical integration, and the generated times against \code{simsurv::simsurv} (\code{validation/simulate/oracle_sim_tt.R}).
On the subdistribution scale the truth was compared with numerical integration and the times with the exact distribution and
\code{simsurv::simsurv}; for spline baselines with \code{tvc} the truth with \code{flexsurv::psurvspline}, the times with the same
distribution, and the parameters were recovered by \code{\link{directcif}} (\code{validation/simulate/oracle_sim_tvc.R}).
Discrete time and separable effects: the truth of discrete time against direct summation and that of continuous time against
\code{stats::integrate}, the data against an independent generator written in plain R, and \code{\link{separable_effects}} applied to
large simulated data; no package computes this truth (\code{validation/simulate/oracle_sim_separable.R}).
Time-varying covariates: the Monte Carlo truth against the exact g-formula of two binary covariates (difference 3e-4 with 100000
histories, 5e-5 with one million), the data against an independent generator and against subjects simulated under each intervention, and
\code{\link{separable_effects}} under each form of isolation (\code{validation/simulate/oracle_sim_timecov.R}).
}

\examples{
# 100 clusters of 5 subjects with a shared gamma frailty of variance 0.5 (fit with cox(... +
# frailty(cluster)))
sc <- sim_surv(causes = list(baseline = "weibull", rate = 0.2, shape = 1.2), cluster = c(100, 5),
               frailty = list(dist = "gamma", variance = 0.5), censoring = cens_exponential(0.05),
                 seed = 4)
head(as.data.frame(sc), 3)
# a mixture cure model: 30\% cured when z = 0, a Weibull latency that depends on age; fit with cure()
cd <- sim_surv(n = 500, covariates = list(age = sim_normal(), z = sim_binary(0.5)),
               causes = list(baseline = "weibull", rate = 0.2, shape = 1.4, formula = ~ age,
                 coef = 0.5),
               cure = list(fraction = 0.3, formula = ~ z, coef = -0.8),
                 censoring = cens_administrative(20), seed = 2)
cd
# state the proportions instead of the rates: 30\% censored, two events of 'death' for one of
# 'relapse'
tg <- sim_surv(n = 500, causes = list(death = list(baseline = "weibull", rate = 0.2, shape = 1.5),
                                      relapse = list(baseline = "exponential", rate = 0.1)),
               target = list(censored = 0.3, events = c(death = 2, relapse = 1)), seed = 3)
summary(tg)
# examinations every 6 months up to 5 years, 20\% of them missed, times within about a week of the
# schedule
iv <- sim_surv(n = 300, causes = list(baseline = "weibull", rate = 0.2, shape = 1.3), seed = 6,
               interval = list(visits = seq(0.5, 5, 0.5), miss = 0.2, jitter = 0.02))
iv
turnbull(Interval(left, right) ~ 1, as.data.frame(iv), B = 0, test = FALSE)
# two markers of the five-year risk with true discrimination, calibration and net benefit
mk <- sim_surv(n = 500, covariates = list(x = sim_normal()), censoring = cens_exponential(0.05),
               causes = list(baseline = "weibull", rate = 0.15, shape = 1.3, formula = ~ x,
                 coef = 0.8),
               marker = list(time = 5, noise = c(good = 0.5, poor = 2), rows = 1000), seed = 9)
mk@truth$marker$summary[, c("marker", "auc", "brier", "calibration_slope")]
with(as.data.frame(mk), auc_t(time, status, good_risk, 5))
# observational treatment, two competing events in monthly intervals and the true separable effects
sp <- sim_surv(n = 1000, covariates = list(age = sim_normal(), trt = sim_binary(0.5,
  formula = ~ age, coef = 0.7)),
               causes = list(death = list(scale = "discrete", breaks = 0:12, intercept = -3,
                 formula = ~ trt + age, coef = c(-0.5, 0.4)),
                             other = list(scale = "discrete", intercept = -3.5, formula = ~ trt,
                               coef = 0.6)),
               separable = list(treatment = "trt"), seed = 7)
summary(sp)
# the same with blood pressure measured every month: treatment lowers it (component "D"), and it
# raises both hazards
tc <- sim_surv(n = 500, covariates = list(trt = sim_binary(0.5)),
               causes = list(death = list(scale = "discrete", breaks = 0:12, intercept = -3,
                 formula = ~ trt + bp, coef = c(-0.5, 0.3)),
                             other = list(scale = "discrete", intercept = -3.5,
                               formula = ~ trt + bp, coef = c(0.4, 0.5))),
               time_covariates = list(bp = list(type = "normal", intercept = 0,
                 formula = ~ bp_lag + trt, coef = c(0.7, -0.4), sd = 0.5,
                                                component = "D", initial = list(intercept = 0,
                                                  sd = 1))),
               separable = list(treatment = "trt"), truth_paths = 5000, seed = 8)
tc
head(as.data.frame(tc))
# a treatment effect that fades with time (log hazard ratio -1 + 0.5 log t)
tv <- sim_surv(n = 500, covariates = list(trt = sim_binary(0.5)),
  censoring = cens_exponential(0.05), seed = 5,
               causes = list(baseline = "weibull", rate = 0.2, shape = 1.5, formula = ~ trt,
                 coef = -1,
                             tt = list(formula = ~ trt, g = "log", coef = 0.5)))
tv
set.seed(1)
d <- data.frame(x = rbinom(500, 1, 0.5))
# two causes with Weibull and exponential cause-specific hazards, exponential censoring
s <- sim_surv(data = d,
              causes = list(death = list(baseline = "weibull", rate = 0.2, shape = 1.5,
                formula = ~ x, coef = 0.5),
                            relapse = list(baseline = "exponential", rate = 0.1)),
              censoring = list(baseline = "exponential", rate = 0.08), seed = 1)
s
head(as.data.frame(s))
# the true cumulative incidence of the first cause at the two covariate values
s@truth$cif[, 10, "death"]
# proportional subdistribution hazard (Fine and Gray design): beta = (1, -1), plateau 0.6, unit
# exponential baseline
d2 <- data.frame(z1 = rbinom(500, 1, 0.5), z2 = rbinom(500, 1, 0.5))
s2 <- sim_surv(data = d2, seed = 2,
               causes = list(a = list(scale = "subdistribution", plateau = 0.6,
                 baseline = "exponential", rate = 1,
                                      formula = ~ z1 + z2, coef = c(1, -1)),
                             b = list(baseline = "exponential", rate = 1, formula = ~ z1 + z2,
                               coef = c(1, 1))),
               censoring = list(baseline = "exponential", rate = 0.1))
s2
# joint model of the cumulative incidence (Gompertz baselines, PH link for cause 1 and PO link for
# cause 2)
s3 <- sim_surv(data = d2[, "z1", drop = FALSE], seed = 3, tau = 20,
               causes = list(a = list(scale = "cif", baseline = "gompertz", rho = -0.5, tau = 0.15,
                 link = "PH",
                                      formula = ~ z1, coef = 0.7),
                             b = list(scale = "cif", baseline = "gompertz", rho = -0.3, tau = 0.1,
                               link = "PO",
                                      formula = ~ z1, coef = -0.4)))
s3@truth$plateau
}
\references{
\itemize{
  \item Blanche et al. (2013); Wolbers et al. (2014), eqs. (2.3)-(2.4); Gerds et al. (2014), eq. (1); Austin et al. (2020);
    Vickers and Elkin (2006); Steyerberg et al. (2004) (true values of \code{marker}).
  \item Beyersmann et al. (2009), sec. 3 and appendix A. \code{sx_references("sim_surv")}.
  \item Fine and Gray (1999), sec. 6; Beyersmann, Allignol and Schumacher (2012), sec. 5.3.6 (subdistribution scale).
  \item Jeong and Fine (2006, 2007), Shi, Cheng and Jeong (2013), Larson and Dinse (1985) (scale \code{"cif"}).
  \item Therneau and Grambsch (2000), sec. 6.2 (time-varying effects, \code{tt}).
  \item Zeng, Mao and Lin (2016) and Mao, Lin and Zeng (2017), sec. 2 (interval censoring, \code{interval}).
  \item Mozumder, Rutherford and Lambert (2018), eq. 21 (time-varying effects of a spline baseline, \code{tvc}).
  \item Royston and Parmar (2002) and Friedman (1982) for the \code{rp} and \code{pwexp} families.
  \item Stensrud et al. (2020), eq. 10 and sec. 6.2; Stensrud et al. (2021), Appendix E; Martinussen and Stensrud (2020), sec. 2.4
    (discrete time and separable effects).
}
}
\seealso{
\code{\link{sim_describe}}, \code{\link{parsurv}}, \code{\link{csc}}, \code{\link{Event}}, \code{\link{power_surv}}
}
