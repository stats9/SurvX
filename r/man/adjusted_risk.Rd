\name{adjusted_risk}
\alias{adjusted_risk}
\alias{AdjustedRisk}
\title{Adjusted absolute risks and causal contrasts between treatments}
\usage{
adjusted_risk(
  fit,
  data,
  treatment,
  times = NULL,
  cause = 1L,
  method = c("gformula", "ipw", "both", "aiptw", "all"),
  ps_formula = NULL,
  trim = 0,
  B = 200L,
  seed = NULL,
  rng = c("R", "core"),
  level = 0.95,
  reference = NULL,
  censoring = NULL,
  augment = TRUE,
  threads = 2L
)
}
\arguments{
\item{fit}{the outcome model: a fit of \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}},
\code{\link{directcif}}, \code{\link{parsurv}}, \code{\link{cure}} or the result of
\code{\link{time_effects}}. It must contain the treatment as a covariate (or, for \code{cox} and
\code{csc}, as a stratum) and should contain the confounders. It must have been fitted with
\code{data = }, so that it can be refitted in bootstrap samples. A \code{cox()} or \code{parsurv()}
model with \code{+ frailty(id)} is standardised with the frailty integrated out (the marginal
risk of a subject from a new cluster, \code{predict(fit, frailty = "marginal")}); in the bootstrap
the clusters are resampled whole, and a cluster drawn twice enters the refit as two clusters.}

\item{data}{the data frame the model was fitted to.}

\item{treatment}{the name of the treatment variable (a column of \code{data}): a factor, character,
logical or 0/1 variable with at most 10 values.}

\item{times}{times at which risks and contrasts are reported. Default: the quartiles of the event
times of the cause (two significant digits). Curves are computed on a grid over follow-up in
addition.}

\item{cause}{competing risks: the cause whose cumulative incidence is compared (for \code{fg} the
cause of the model).}

\item{method}{\code{"gformula"} (default): standardisation of the outcome model.
\code{"ipw"}: inverse probability of treatment weighting with a model for the treatment.
\code{"both"}: both, side by side. \code{"aiptw"}: the augmented estimator (outcome model, treatment
model and a model of the censoring time; \code{cox}, \code{csc}, \code{parsurv} and parametric
competing-risks outcome models). \code{"all"}: the three, side by side.}

\item{ps_formula}{the model of the treatment for \code{"ipw"}: \code{treatment ~ covariates}.
Default: the treatment on all other terms of the outcome model (main effects); for a \code{cure()}
model, the terms of the latency formula and of the formula of the cured fraction.}

\item{trim}{truncation of the weights at the \code{trim} and \code{1 - trim} quantiles (for example
0.01) when some weights are extreme; 0 (default) for none.}

\item{B}{number of bootstrap samples; 0 for point estimates only.}

\item{seed}{seed of the bootstrap: a whole number, or \code{NULL} (default) to take the seed
from the random numbers of the session (so that \code{set.seed()} before the call governs the
result). With \code{rng = "R"} and a number the state of the session's generator is left as it
was; with \code{rng = "core"} a whole number is required.}

\item{rng}{random number generator of the resampling: \code{"R"} (default), R's own
generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
generator, so the same \code{seed} gives the same draws there. The two choices give different
results.}

\item{level}{confidence level.}

\item{reference}{the treatment value against which the others are compared; default the first
level.}

\item{censoring}{\code{method = "aiptw"} only: the model of the censoring time, a one-sided formula such
as \code{~ age + sex} fitted by a Cox model (default: the covariates of the outcome model, treatment
included; for a \code{cure()} model, those of both of its formulas), or \code{~ 1} for the Kaplan-Meier estimator of the censoring distribution.}

\item{augment}{\code{method = "aiptw"} only: \code{TRUE} (default) adds the augmentation by the censoring
martingale (the efficient estimator); \code{FALSE} uses the censoring weights only (and is the only choice
for an outcome model fitted by \code{fg()} or \code{directcif()}).}

\item{threads}{outcome model a parametric \code{csc()} fit: number of threads of its predictions, which integrate the
hazards numerically for every subject and take almost all the time of the bootstrap. Default 2; the results do not
depend on it. On a computer with more processors give more, for example \code{threads = 8}
(\code{parallel::detectCores()} shows how many logical processors there are). With another outcome model the
argument has no effect and a warning says so.}
}
\value{
An S7 object of class \code{AdjustedRisk} with \code{x@risk} (method, level, time, risk, se, lower,
upper), \code{x@contrast} (method, level, reference, time, difference, se, lower, upper, ratio,
ratio_lower, ratio_upper, p), \code{x@curve} (the risks on a grid over follow-up) and \code{x@ps}
(propensity score ranges, weights and balance for IPW).

Methods:
\tabular{ll}{
  \code{print(x)} \tab risks, contrasts and a reading \cr
  \code{summary(x)} \tab also the balance of every covariate \cr
  \code{plot(x, method = NULL, interval = TRUE, reference = TRUE, legend = TRUE, col, lwd, title, subtitle, xlab, ylab, caption)} \tab adjusted risk curves with their bands (\code{interval = FALSE} omits them, \code{reference = FALSE} omits the dotted lines at the evaluation times); every text is the package text when not given, a string to replace it or \code{NULL} to remove it \cr
  \code{as.data.frame(x, what)} \tab \code{"risk"}, \code{"contrast"}, \code{"curve"} or \code{"balance"} \cr
  \code{report(x, file)} \tab a self-contained HTML report \cr
  \code{\link{sx_references}(x)} \tab the references of the methods \cr
}
}
\description{
Estimates, for each value of a treatment (or exposure), the absolute risk of the event, or the
cumulative incidence of a cause, that would have been seen had everyone in the data received that
value, and the differences and ratios between treatments, at chosen times and as curves over
follow-up. Three methods are available and can be compared: standardisation of a fitted outcome
model (the g-formula), inverse probability of treatment weighting, and the augmented estimator
(AIPTW) that combines both and stays valid if one of the two models is wrong. Intervals come from
a bootstrap in which the models are refitted (for AIPTW also from the influence function).

\strong{Use it when} the question is "how much would the risk change if everyone were treated
rather than not", in an observational study or to turn the hazard ratios of a trial into absolute
risks adjusted for covariates. Hazard ratios do not answer that question; absolute risks do.

\strong{Use something else when} you want the risk of a particular patient (\code{predict()} of
the model) or a summary that needs no model (\code{\link{km}}, \code{\link{aj}} by group).
}
\details{
\subsection{Standardisation (g-formula)}{
For each treatment value \eqn{a}, the outcome model predicts the risk \eqn{F(t \mid a, z_i)} of
every subject with the treatment set to \eqn{a} and the other covariates \eqn{z_i} as observed, and
the predictions are averaged: \eqn{\hat F_a(t) = n^{-1} \sum_i \hat F(t \mid a, z_i)}
(Robins 1986; Hernan and Robins 2020, Chapter 13). For one event type the risk is one minus the
predicted survival; for competing risks the predicted cumulative incidence of the cause. The model
can contain interactions of the treatment with covariates and, through \code{\link{time_effects}},
time-varying effects.
}
\subsection{Inverse probability of treatment weighting}{
A logistic (two values) or multinomial logistic (more values) model gives the probability
\eqn{e_a(z)} of each treatment; subjects get the stabilised weight \eqn{P(A = a)/e_A(z)}, and the
weighted Kaplan-Meier (one event type) or Aalen-Johansen estimate (competing risks) is computed in
each treatment group (Cole and Hernan 2004; Neumann and Billionnet 2016). Delayed entry of the
outcome model is used. Balance is shown by standardised mean differences of the covariates before
and after weighting, and the weights by the effective sample size and the largest weight (Austin
and Stuart 2015).
}
\subsection{Augmented inverse probability of treatment weighting (AIPTW)}{
The estimate for treatment value \eqn{a} is
\eqn{n^{-1}\sum_i [\,\hat F(t \mid a, z_i) + 1\{A_i = a\}\,\hat e_i^{-1}\{\hat\varphi_i - \hat F(t \mid a, z_i)\}\,]}, where
\eqn{\hat\varphi_i = 1\{T_i \le t, \text{cause}\}/\hat G(T_i-)} is the censoring-weighted outcome and, with
\code{augment = TRUE}, \eqn{\hat\varphi_i} also contains
\eqn{\int_0^{t \wedge T_i} \{\hat F(t) - \hat F(u)\}/\{\hat S(u)\hat G(u-)\}\,d\hat M^C_i(u)}, the integral against the
censoring martingale (Bang and Robins 2005; Tsiatis 2006; Bai et al. 2013; Ozenne et al. 2020). The
estimate is consistent if the treatment model and the censoring model are right, or if the outcome
model is right, and it is efficient if all are. Without bootstrap (\code{B = 0}) the standard errors
are those of the influence function with the models treated as known; they are valid when the
models are right and a little conservative (\code{riskRegression::ate} reports the smaller
standard error that accounts for the estimation of the models, \code{known.nuisance = FALSE});
\code{B > 0} gives bootstrap intervals that account for it.

The outcome models of AIPTW are those of \code{cox()}, \code{csc()}, \code{parsurv()}, \code{cure()} and the
parametric competing-risks models. \code{fg()} and \code{directcif()} give the cumulative incidence of one
cause only, not the all-cause survival that the augmentation needs: they are accepted with
\code{augment = FALSE} (outcome model, treatment weights and censoring weights, without the augmentation) and
refused otherwise, with the advice to use \code{csc()}. The nuisance functions are held on a grid of the evaluation
times, the censoring times and the observed time just before each of them (exact, because the censoring
survival jumps only at censoring times); when the memory needed exceeds
\code{getOption("survx.aiptw_max_cells", 1.5e8)} values the call stops and names \code{augment = FALSE}, which needs
no survival matrices. Delayed entry is not available with AIPTW: no augmented estimator for left-truncated
data is derived in the literature cited here; \code{method = "gformula"} and \code{"ipw"} use the entry of the outcome model.
}
\subsection{Case weights}{
The case weights of the outcome model (\code{weights} of \code{cox()}, \code{fg()} or \code{parsurv()}) weight every estimate: the
standardisation average, the treatment model and the stabilised weights, the weighted Kaplan-Meier or
Aalen-Johansen estimate of the IPW, the censoring model, and the AIPTW estimate with its standard error are those
of the data in which each subject is repeated as many times as its weight (whole-number weights give identical
numbers; checked against repeated rows and by a Monte Carlo with informative sampling). The
standard errors of AIPTW are those of frequency weights, not a survey-design variance: use \code{B > 0} for
sampling weights. With \code{trim > 0} the quantiles are those of the stabilised weights of the subjects.
}
\subsection{Contrasts and intervals}{
Risk differences \eqn{\hat F_a(t) - \hat F_{ref}(t)} and ratios \eqn{\hat F_a(t)/\hat F_{ref}(t)}.
With \code{B > 0} the subjects (clusters, if the model has them) are resampled, the outcome model is
refitted with its own call (and the treatment model refitted), and percentile intervals are
reported; the p-value of a difference uses the bootstrap standard error. Samples in which a
treatment value is missing or a model fails are skipped and counted.
}
}
\section{Interpreting the result}{

\describe{
  \item{Risk by treatment}{the risk that would have been observed by time \eqn{t} had everyone
    received that treatment, in a population with the covariate distribution of the data.}
  \item{Risk difference}{in percentage points: the change in absolute risk from treating everyone
    with one value rather than the reference. Its inverse is a number needed to treat.}
  \item{Competing risks}{the contrast is a total effect on the cumulative incidence, which includes
    the effect of treatment on the competing causes: a treatment that prevents the competing event
    can increase the incidence of the cause of interest.}
  \item{\code{method = "both"}}{the two methods rest on different models, the outcome model and the
    treatment model. Close agreement is reassuring; a large difference means that at least one model
    is wrong.}
}
A sentence for a report: \emph{"Standardised to the covariate distribution of the cohort, the
5-year risk of death was 18.2\% had all patients been treated and 24.9\% had none been treated, a
difference of -6.7 percentage points (95\% bootstrap CI -10.9 to -2.5)."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{No unmeasured confounding}{every common cause of treatment and outcome is among the
    covariates. This cannot be checked from the data.}
  \item{Positivity}{every subject could have received every treatment: look at the range of the
    propensity scores and the largest weights (\code{method = "ipw"} or \code{"both"}).}
  \item{Correct models}{the outcome model for the g-formula (check it with \code{\link{ph_test}},
    \code{\link{time_effects}} and \code{\link{model_scan}}), the treatment model for IPW
    (balance after weighting).}
  \item{Baseline covariates}{one row per subject; the g-formula with covariates that change over
    follow-up needs methods not provided here.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{data does not match the model}}{give the same data frame that the model was fitted
    to; rows with missing values in the variables of the model are dropped as in the fit.}
  \item{\code{the model call has no 'data' argument}}{fit the model with \code{data = } so that it
    can be refitted in bootstrap samples, or use \code{B = 0}.}
  \item{\code{the incidences of the causes together passed 1 for some subjects at late times of the plotted curve}}{the curve is computed on a grid up to the last event of the cause, and where very few subjects are at risk the predicted incidences of all causes can add up to more than 1 and are limited to 1. The warning is given once and states whether the requested \code{times} are touched (then those estimates are not reliable) or only the end of the curve; use earlier \code{times} or a model with fewer extreme covariate values.}
  \item{Long computing times}{the model is refitted \code{B} times; check with \code{B = 0} first.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{as.data.frame}, \code{plot}, \code{report} (an HTML
    report with the tables, figures, methods and references), \code{\link{sx_references}(x)}.}
  \item{Input}{the outcome model is a fit of \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}}, \code{\link{directcif}},
    \code{\link{parsurv}}, \code{\link{cure}} (also with \code{frailty()}) or the refitted model of \code{\link{time_effects}}.}
  \item{Refused, with a message}{\code{coef}, \code{vcov}, \code{predict}, \code{residuals} and the prediction measures
    (\code{\link{assess}}): the result is a population-average risk under each treatment, not a model or a prediction for
    each subject; evaluate the outcome model itself.}
}
}

\section{Validation}{

With a binary treatment and no other covariates both methods reduce to the Kaplan-Meier or
Aalen-Johansen estimate in each group, which is checked in the test suite, as are the weighted
estimator against the weighted estimates of \pkg{survival} and the multinomial model against
\code{stats::glm} for two values. AIPTW equals the estimator written out in plain R, and
\code{riskRegression::ate(estimator = "AIPTW")} to 3e-13 (one event type) and to 1.5e-11 for
competing risks once its censoring survival and its standard error convention are given to the
core (\code{validation/aiptw/}).
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(2)
n <- 400
age <- rnorm(n)
trt <- rbinom(n, 1, plogis(0.8 * age))                 # older patients treated more often
t <- rexp(n, 0.2 * exp(-0.5 * trt + 0.7 * age)); cens <- runif(n, 0, 8)
d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens),
                trt = factor(trt, 0:1, c("control", "treated")), age = age)

fit <- cox(Event(time, status) ~ trt + age, data = d)
ar <- adjusted_risk(fit, d, "trt", times = c(2, 5), method = "both", B = 0)
ar
plot(ar)

\donttest{
## with bootstrap intervals
ar_b <- adjusted_risk(fit, d, "trt", times = c(2, 5), B = 200)
ar_b
report(ar_b, file = tempfile(fileext = ".html"))

## competing risks: cumulative incidence of live birth by education
data(fertility)
adjusted_risk(fg(Event(time, status) ~ education, data = fertility, cause = 1),
              fertility, "education", times = c(1, 2, 5), B = 50)
}
}
\references{
\emph{Standardisation and causal inference}

Robins J (1986) A new approach to causal inference in mortality studies with a sustained exposure
period: application to control of the healthy worker survivor effect. Math Model 7:1393-1512.

Hernan MA, Robins JM (2020) Causal Inference: What If. Chapman and Hall/CRC.

Ozenne BMH, Scheike TH, Staerk L, Gerds TA (2020) On the estimation of average treatment effects
with right-censored time to event outcome and competing risks. Biom J 62:751-763.

Bang H, Robins JM (2005) Doubly robust estimation in missing data and causal inference models.
Biometrics 61:962-972.

Tsiatis AA (2006) Semiparametric Theory and Missing Data. Springer.

Bai X, Tsiatis AA, O'Brien SM (2013) Doubly-robust estimators of treatment-specific survival
distributions in observational studies with stratified sampling. Biometrics 69:830-839.

\emph{Inverse probability of treatment weighting}

Cole SR, Hernan MA (2004) Adjusted survival curves with inverse probability weights. Comput Methods
Programs Biomed 75:45-49.

Neumann A, Billionnet C (2016) Covariate adjustment of cumulative incidence functions for
competing risks data using inverse probability of treatment weighting. Comput Methods Programs
Biomed 129:63-70.

Austin PC, Stuart EA (2015) Moving towards best practice when using inverse probability of
treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in
observational studies. Stat Med 34:3661-3679.

\emph{Bootstrap}

Efron B, Tibshirani RJ (1993) An Introduction to the Bootstrap. Chapman and Hall.

All references: \code{sx_references("adjusted_risk")}.
}
\seealso{
\code{\link{predict.SurvX}} (risks of given subjects), \code{\link{time_effects}},
\code{\link{km}}, \code{\link{aj}}, \code{\link{rmst}}.
}
