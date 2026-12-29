\name{predict.SurvX}
\alias{predict.SurvX}
\title{Predictions from SurvX models}
\value{
a matrix with one row per row of \code{newdata} and one column per time point
  (a vector for \code{type = "lp"}); with \code{se = TRUE} a list with \code{cif} and \code{se}
  (\code{directcif}; \code{rmtl} and \code{se} with \code{type = "rmtl"}, columns named \code{tau=...}) or \code{est}, \code{se}, \code{lower} and \code{upper} (\code{parsurv},
  parametric \code{csc}).
}
\description{
Predictions from every fitted model of SurvX: linear predictors, survival probabilities,
cumulative incidences, hazards, quantiles (median time), restricted mean survival time and cured
fractions, for new subjects or for the subjects of the data, optionally with standard errors and
confidence limits. Absolute predictions such as these are usually the clearest way to report a
model: "a 60-year-old patient on the new treatment has a 24\% risk of relapse within 5 years".

\strong{Use it when} a fitted model is to be turned into absolute risks, survival probabilities,
times or linear predictors for chosen covariate profiles or for the subjects of a data set.

\strong{Use something else when} curves with bootstrap intervals over a grid of times are wanted
(\code{\link{cif_data}}, \code{\link{cif_plot}}); standardised risks under interventions with
their standard errors (\code{\link{adjusted_risk}}); the hazard ratio of a time-varying effect
(\code{\link{tt_effect}}); or the predictive accuracy of the model (\code{\link{assess}}).
}
\details{
Cox models: \eqn{S(t \mid x) = \exp\{-\hat H_0(t) e^{x'\hat\beta}\}} with the Breslow
estimate of the baseline cumulative hazard. Cause-specific Cox models: the cumulative incidence
\eqn{\int_0^t \hat S(u-)\, d\hat H_k(u \mid x)} from all cause-specific hazards (product-limit
or exponential form of \eqn{\hat S}, see \code{product_limit} of \code{\link{csc}}). Fine-Gray
models: \eqn{1 - \exp\{-\hat\Lambda_{10}(t) e^{x'\hat\beta}\}}. Direct and parametric models
evaluate the fitted distribution; parametric cause-specific models integrate the hazards
numerically (Gauss-Legendre). Standard errors of direct and parametric predictions use the delta
method with the covariance matrix of the parameters; limits are computed on a transformed scale
(log-log for probabilities, log for hazards and times) and transformed back.
}
\section{Usage}{

\code{predict(object, newdata = NULL, times, type, cause = 1, se = FALSE, level = 0.95,
average = FALSE, p = 0.5, threads = 2)}; each model class accepts the arguments that apply to it.
}

\section{Arguments}{

\describe{
\item{\code{object}}{a fitted model.}
\item{\code{newdata}}{a data frame with one row per subject to predict for, containing every
  covariate of the model (and the \code{strata()} variables of a stratified Cox or parametric model, the
  variables of its \code{offset()} terms and of the \code{anc} formulas of \code{parsurv}). Factors may
  be given as character values of their levels. \code{NULL}: the subjects used for fitting.}
\item{\code{times}}{time points. For \code{directcif} fits \code{Inf} gives the plateau; for
  \code{parsurv} with \code{type = "rmst"} and \code{directcif} with \code{type = "rmtl"} the upper limits of
  integration (finite, non-negative, in any order). \code{parsurv} with \code{type = "quantile"} or \code{"mean"} and
  \code{cure} with \code{type = "cured"} do not depend on time: giving \code{times} with them is an error.}
\item{\code{type}}{for \code{cox}: \code{"lp"} (linear predictor, the default without \code{times}) or
  \code{"survival"} (the default when \code{times} are given; \code{times} with \code{"lp"} is an error). For
  \code{parsurv}: \code{"survival"}, \code{"hazard"}, \code{"cumhaz"}, \code{"quantile"} (at the
  probabilities \code{p}), \code{"rmst"} (restricted mean survival time up to \code{times}) or
  \code{"mean"} (mean survival time, the restricted mean at infinity, without \code{times}; \code{Inf}
  where the distribution has an infinite mean or a fraction that never fails). For \code{csc} with a
  parametric baseline: \code{"cif"} or \code{"survival"} (event-free probability). For
  \code{cure}: \code{"survival"}, \code{"hazard"}, \code{"cumhaz"}, \code{"uncured"} (survival
  of the uncured) or \code{"cured"} (the cured fraction, without \code{times}). For \code{directcif}:
  \code{"cif"} (default) or \code{"rmtl"}, the restricted mean time lost to the cause up to each of
  \code{times}, \eqn{\int_0^\tau F_k(t \mid z)\,dt}, from the fitted parametric incidence.}
\item{\code{p}}{\code{parsurv}, \code{type = "quantile"}: probabilities; the time by which a
  fraction \code{p} has failed (\code{p = 0.5}: the median). Giving \code{p} with another type is an error.}
\item{\code{cause}}{cause of interest (\code{csc} and \code{directcif} fits).}
\item{\code{se}}{for \code{directcif}, \code{parsurv} and parametric \code{csc} fits: also return
  delta-method standard errors (and, for \code{parsurv} and parametric \code{csc}, pointwise
  limits: complementary log-log scale for probabilities, log scale for positive quantities).}
\item{\code{level}}{confidence level of the limits.}
\item{\code{average}}{\code{parsurv} and parametric \code{csc}: the average over the rows of
  \code{newdata} (marginal curve), with its standard error.}
\item{\code{threads}}{parametric \code{csc} fits: number of threads on which the rows of \code{newdata} are computed
  (default 2); the results do not depend on it. These predictions integrate the hazards numerically for every row, so
  with many rows, standard errors or a repeated use (bootstrap) a larger number shortens the run.}
\item{\code{...}}{not used.}
}
}

\section{Choosing what to predict}{

\itemize{
  \item For one event type: survival probabilities at clinically meaningful times
    (\code{type = "survival"}), the median time (\code{parsurv}, \code{type = "quantile"}) or
    the restricted mean (\code{type = "rmst"}); the mean survival time (\code{parsurv},
    \code{type = "mean"}) only where the extrapolation of the distribution beyond follow-up is
    credible, since the mean depends on the whole tail of the distribution.
  \item With competing risks: the cumulative incidence of the cause of interest, from
    \code{fg}, \code{csc} or \code{directcif}; \code{csc} gives incidences of all causes that
    add up correctly with the event-free probability. The restricted mean time lost to a cause
    (\code{directcif}, \code{type = "rmtl"}) summarises the whole incidence curve up to a horizon in units of
    time: an RMTL of 1.2 years at \eqn{\tau = 5} means that, of the first 5 years, 1.2 are lost on average to
    that cause (Conner and Trinquart 2021); \code{\link{rmtl}} gives the non-parametric version by group.
  \item \emph{Individual} predictions (one row of \code{newdata} per profile) describe typical
    patients; \emph{marginal} predictions (the average over the subjects of a population,
    \code{average = TRUE}, or \code{\link{cif_data}} with \code{type = "marginal"}) give
    standardised, population-level risks, for example to compare treatments as if everybody had
    received each.
  \item Cox and Fine-Gray baselines are step functions and are not defined beyond the last
    event time; parametric models give smooth curves and can extrapolate, with the caveat that the
    extrapolation rests on the distribution only.
}
}

\section{Interpreting the result}{

Each entry is the prediction for one row of \code{newdata} (rows) at one time (columns named
\code{t=...}). A survival probability of 0.80 at \code{t = 5} means that 80\% of subjects with that
covariate profile are expected to be event-free at time 5; a cumulative incidence of 0.24 means that
24\% are expected to have had the event of the cause of interest by then, with competing events
taken into account. A linear predictor is on the log-hazard scale relative to the reference
profile (all covariates zero, first factor levels): it ranks subjects but is not a risk. Limits from
\code{se = TRUE} are pointwise: each holds at its own time, not for the whole curve. A prediction
for a profile far outside the data (an age of 95 in a study of adults under 70) is an extrapolation
of the model and should not be reported as data-based.
}

\section{Messages and common problems}{

\itemize{
  \item "times are needed for type = "survival"": a probability needs time points.
  \item "times is not used with type = "quantile"" (or \code{"mean"} of \code{parsurv}, \code{"cured"} of
    \code{cure}): these quantities do not depend on time, so \code{times} is refused instead of being ignored.
    For a quantile give the probability in \code{p}; for the mean and the cured fraction give neither.
  \item "p is used only with type = "quantile"": \code{p} is the probability of a quantile and has no meaning
    for another type; use \code{times} there.
  \item "times must be given (p for type = "quantile")": every type except \code{"mean"} needs the time
    points (or the probabilities) it is evaluated at.
  \item "newdata must contain the variables of ... (the model has an offset)" and "newdata does not
    have the strata variable(s)": \code{newdata} lacks a column that the model uses.
  \item "newdata has strata that are not in the data": a stratified model has no baseline for a
    stratum it was not fitted to.
  \item "times (the horizons tau) must be given for type = "rmtl"" and "... must be finite and
    non-negative ...": the restricted mean time lost needs finite upper limits.
  \item "type = "rmtl" is not available for fg() fits" (and for \code{csc()} with a Cox baseline and
    \code{time_effects()}): these predictions are cumulative incidences; use a \code{directcif} fit or the
    non-parametric \code{\link{rmtl}}.
  \item "newdata does not have the variable(s) of anc": a \code{parsurv} model with covariates of the
    shape parameters needs them in \code{newdata}.
  \item "... is not available for a model with time-varying coefficients (tt())": the effect of a
    \code{tt()} term depends on time; \code{\link{tt_effect}} reports it at chosen times.
  \item "newdata does not have the variable(s) of the model: 'x'" names the missing columns. Every variable
    of the model that was a column of the data of the fit must be a column of \code{newdata}; a variable of the
    same name in the workspace is not used. Other names in the formula, such as the constant \code{k} of
    \code{I(age - k)}, are read where the formula was written, and "newdata has ... row(s) but ..." says that
    such a variable has another length than \code{newdata};
    "newdata: factor ... has new level ..." names a level that the fit did not see.
  \item A missing covariate in \code{newdata} gives a missing prediction. The figures (\code{plot()}, \code{autoplot()}) and
    \code{\link{cif_data}} stop with "newdata has missing values in row(s) ...", because a curve needs every covariate.
  \item "the prediction cannot be computed: the covariates are far from 0" (models with \code{frailty()} terms): the baseline
    hazard refers to covariate values of 0; use \code{I(year - 2000)}, say, in the formula and fit again. The predictions of the
    other models do not depend on the origin of a covariate.
}
}

\section{Works with}{

Fits of \code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}, \code{\link{directcif}},
\code{\link{parsurv}}, \code{\link{cure}}, \code{\link{cifreg_binom}}, \code{\link{pseudo_glm}},
models with \code{\link{frailty}} terms (marginal over the frailty by default; see that page),
\code{\link{landmark}} fits (one table per landmark), \code{\link{time_effects}},
\code{\link{turnbull}}, and the curves of \code{\link{km}} and \code{\link{aj}}. The evaluators (\code{\link{assess}}, \code{\link{brier_score}},
\code{\link{cindex}}) call it internally, and \code{\link{adjusted_risk}} and
\code{\link{cif_data}} average it over a population. Models with \code{tt()} terms are refused for
survival predictions (see above).
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}): Cox predictions agree with \code{survival::survfit.coxph}, Fine-Gray
predictions with \code{cmprsk::predict.crr} (\eqn{2 \times 10^{-8}}), cause-specific predictions
with \code{riskRegression::CSC} (\eqn{4 \times 10^{-7}}), and parametric predictions with
\code{flexsurv} within the tolerance of its optimiser. In a Monte Carlo study the 95\% intervals of
parametric survival predictions covered 93.5 to 94.9\%. The mean survival time of \code{parsurv}
agrees with its closed form (exponential, Weibull, log-normal, log-logistic) to \eqn{10^{-13}}
and with the numerical integral of the fitted survival function (other distributions) to
\eqn{10^{-9}}; its delta-method standard error agrees with a numerical gradient to \eqn{10^{-9}}.
The restricted mean time lost of \code{directcif} (joint, weighted and constrained fits, every baseline,
link and modifier) agrees with \code{stats::integrate()} of the predicted incidence to \eqn{4 \times 10^{-15}}
and its standard error with a numerical delta method to \eqn{3 \times 10^{-9}} (relative); in data drawn from
the model (\eqn{n} = 2000 and 20000) it lies within 1.7 standard errors of the true value and close to the
non-parametric \code{\link{rmtl}}.
}

\examples{
set.seed(1)
n <- 300
d <- data.frame(treat = rbinom(n, 1, 0.5), age = round(rnorm(n, 60, 10)))
t <- rweibull(n, 1.4, 5 * exp(0.4 * d$treat - 0.02 * (d$age - 60))); cens <- runif(n, 0, 10)
d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
nd <- data.frame(treat = 0:1, age = 60)

## Cox: survival at 2 and 5 years for two profiles
fc <- cox(Event(time, status) ~ treat + age, d)
predict(fc, nd, times = c(2, 5), type = "survival")

## Weibull: survival with limits, median time, restricted mean up to 5 years
fw <- parsurv(Event(time, status) ~ treat + age, d)
predict(fw, nd, times = c(2, 5), se = TRUE)
predict(fw, nd, type = "quantile", p = 0.5)
predict(fw, nd, times = 5, type = "rmst")
predict(fw, nd, type = "mean")                 # mean survival time (extrapolated)

## marginal (standardised) survival: everybody treated versus nobody treated
d1 <- transform(d, treat = 1); d0 <- transform(d, treat = 0)
c(treated = predict(fw, d1, times = 5, average = TRUE),
  untreated = predict(fw, d0, times = 5, average = TRUE))

## competing risks: restricted mean time lost to cause 1 up to 2 and 4 (direct model)
d$cause <- ifelse(d$status == 1, ifelse(runif(n) < 0.6, 1L, 2L), 0L)
fd <- directcif(Event(time, cause) ~ treat, d)
predict(fd, nd, times = c(2, 4), cause = 1, type = "rmtl", se = TRUE)
}
\references{
Breslow NE (1974) Covariance analysis of censored survival data. Biometrics 30:89-99.

Prentice RL, Kalbfleisch JD, Peterson AV, Flournoy N, Farewell VT, Breslow NE (1978) The analysis
  of failure times in the presence of competing risks. Biometrics 34:541-554.

Benichou J, Gail MH (1990) Estimates of absolute cause-specific risk in cohort studies. Biometrics
  46:813-826.

Fine JP, Gray RJ (1999) A proportional hazards model for the subdistribution of a competing risk.
  Journal of the American Statistical Association 94:496-509.

Kalbfleisch JD, Prentice RL (2002) The Statistical Analysis of Failure Time Data, 2nd ed. Wiley.

Hinchliffe SR, Lambert PC (2013) Flexible parametric modelling of cause-specific hazards to
  estimate cumulative incidence functions. BMC Medical Research Methodology 13:13.

Casella G, Berger RL (2002) Statistical Inference, 2nd ed. Duxbury, Section 5.5 (delta method).

Collett D (2015) Modelling Survival Data in Medical Research, 3rd ed. Chapman and Hall/CRC,
  Section 5.1 (mean survival time).

Jeong J-H, Fine JP (2007) Parametric regression on cumulative incidence function. Biostatistics
  8:184-196, eq. (5.1) (delta method for the direct models).

Conner SC, Trinquart L (2021) Estimation and modeling of the restricted mean time lost in the
  presence of competing risks. Statistics in Medicine 40:2177-2196.

The same list, with the sources of every function of the package: \code{sx_references("predict")}.
}
\seealso{
\code{\link{cif_data}} and \code{\link{cif_plot}} (curves with bootstrap intervals),
\code{\link{hazard_plot}}, \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}},
\code{\link{parsurv}}, \code{\link{directcif}}, \code{\link{cure}}.
}
