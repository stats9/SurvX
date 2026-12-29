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
  threads = 2L,
  estimand = c("ATE", "ATT", "ATC", "overlap", "matching"),
  focal = NULL
)
}
\arguments{
\item{fit}{the outcome model: a fit of \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}},
\code{\link{directcif}}, \code{\link{cifreg_binom}}, \code{\link{parsurv}}, \code{\link{cure}} or the result of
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
addition. A \code{\link{cifreg_binom}} model gives the risks at the times of its fit only: by default all of them, and
there is no curve between them.}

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
0.01) when some weights are extreme; 0 (default) for none. Without a treatment model (\code{method = "gformula"}) \code{trim} and
\code{ps_formula} have no effect.
Only for \code{estimand = "ATE"}, \code{"ATT"} and \code{"ATC"}: overlap and matching weights have no extreme values.}

\item{B}{number of bootstrap samples; 0: no bootstrap, with intervals from the influence function for the weighting
methods and none for the g-formula.}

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

\item{estimand}{the target population, the subjects whose risks are compared: \code{"ATE"} (default) all subjects;
\code{"ATT"} the subjects who received the treatment \code{focal}; \code{"ATC"} those with the \code{reference} value;
\code{"overlap"} the subjects who could have received any of the treatments, weighted by how open the choice was
(overlap weights); \code{"matching"} the subjects whom one-to-one matching on the propensity score would keep
(matching weights). Every \code{method} takes every \code{estimand}.}

\item{focal}{\code{estimand = "ATT"} only: the treatment value whose subjects are the target population. Default with two
values: the one that is not the reference; required with more.}
}
\value{
An S7 object of class \code{AdjustedRisk} with \code{x@risk} (method, level, time, risk, se, lower,
upper), \code{x@contrast} (method, level, reference, time, difference, se, lower, upper, ratio,
ratio_lower, ratio_upper, p), \code{x@curve} (the risks on a grid over follow-up) and \code{x@ps}
(propensity score ranges, weights and balance of the treatment model), \code{x@estimand} and \code{x@focal}.

Methods:
\tabular{ll}{
  \code{print(x)} \tab risks, contrasts and a reading \cr
  \code{summary(x)} \tab also the balance of every covariate \cr
  \code{plot(x, which = "propensity")} \tab mirrored histograms of the propensity scores before (lines) and after weighting (filled); one panel per treatment value when there are more than two \cr
  \code{plot(x, which = "balance")} \tab absolute standardised mean difference of every covariate before and after weighting; \code{reference = FALSE} omits the line at 0.1 \cr
  \code{weights(x)} \tab the weight of every row of the data (\code{NA}: not used), without the case weights \cr
  \code{plot(x, method = NULL, interval = TRUE, reference = TRUE, legend = TRUE, col, lwd, title, subtitle, xlab, ylab, caption)} \tab adjusted risk curves with their bands (\code{interval = FALSE} omits them, \code{reference = FALSE} omits the dotted lines at the evaluation times); every text is the package text when not given, a string to replace it or \code{NULL} to remove it \cr
  \code{as.data.frame(x, what)} \tab \code{"risk"}, \code{"contrast"}, \code{"curve"}, \code{"balance"} or \code{"weights"} (row, treatment, propensity scores and weight of every subject) \cr
  \code{report(x)}, \code{report(x, file)} \tab a self-contained HTML report, shown only or kept in \code{file} \cr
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
a bootstrap in which the models are refitted, or, for the two weighting methods and for \code{\link{cifreg_binom}} models, from the influence function.
The population can be all subjects, the treated, the controls, or the subjects for whom the choice of treatment was
open (overlap and matching weights), which remains stable where some subjects could hardly receive one of the treatments.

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
\subsection{Target population (estimand)}{
The weights of the subjects are \eqn{h(z)/e_A(z)}, and the estimates refer to the population in which a subject with
covariates \eqn{z} counts \eqn{h(z)} times (Li, Morgan and Zaslavsky 2018; Li and Li 2019, for more than two treatments):
\tabular{lll}{
  \code{estimand} \tab \eqn{h(z)} \tab weight with two values \cr
  \code{"ATE"} \tab 1 \tab \eqn{1/e} and \eqn{1/(1-e)}, stabilised \cr
  \code{"ATT"}, \code{"ATC"} \tab \eqn{e_f(z)} \tab 1 in the group \eqn{f}, \eqn{e_f/e_A} in the others \cr
  \code{"overlap"} \tab \eqn{\{\sum_k 1/e_k(z)\}^{-1}} \tab the probability of the other treatment \cr
  \code{"matching"} \tab \eqn{\min_k e_k(z)} \tab \eqn{\min(e, 1-e)/e_A} \cr
}
With two treatments, overlap weights from the logistic model balance the means of its covariates exactly and give the smallest variance
among all \eqn{h} when the outcome varies equally in both groups (Li, Morgan and Zaslavsky 2018); matching weights are the weighting analogue of
one-to-one matching (Li and Greene 2013; Yoshida et al. 2017, for more treatments). For survival curves see Cheng et al. (2022).
The g-formula averages the predictions over the same population: over the subjects of the group, or with the weights
\eqn{h(z_i)}, for which the treatment model is fitted too. The augmented estimator corrects that average by the weighted
residuals (Mao, Li and Greene 2019; Zeng et al. 2023; for a treatment group Chernozhukov et al. 2018). It is consistent for \code{"ATT"} and
\code{"ATC"} if the outcome model or the treatment model is right (with the censoring model). For \code{"overlap"} and \code{"matching"} the treatment model
defines the population and must be right; the outcome model then only makes the estimate more precise.

\code{weights(x)} gives the weights for other models, for example \code{cox(..., weights = weights(x))} with
\code{cluster(id)} for robust standard errors: a marginal hazard ratio in the same population. SurvX does not match
subjects. After matching with another package its weights and matched sets go into the model in the same way (see the examples; Ho et al. 2011).
}
\subsection{Standard errors without bootstrap}{
With \code{B = 0} the standard errors of \code{"ipw"} are those of the influence function of the weighted Kaplan-Meier or
Aalen-Johansen estimate, with the estimation of the treatment model, clusters, delayed entry and case weights taken into account: the exact
infinitesimal jackknife. Without censoring they are the sandwich standard errors of Li, Morgan and Zaslavsky (2018) and Mao, Li and Greene (2019);
for censored data with competing risks or entry, and with truncated weights (\code{trim}), they are an extension of them, validated by numerical derivatives, the bootstrap
and simulation. For \code{"aiptw"} the models are treated as known with \code{estimand = "ATE"}; otherwise the estimation of the treatment
model is included and the outcome and censoring models are treated as known. These standard errors need a right treatment
model: use \code{B > 0} in doubt. For the g-formula of a \code{\link{cifreg_binom}} model
(all subjects, the treated or the controls) they come from the influence function of the standardised risk, with the estimation of the coefficients and
of the censoring weights (Scheike et al. 2008; Ozenne et al. 2020); for the joint model of all causes (\code{exposure}) this is an extension by the same formula,
validated by the numerical infinitesimal jackknife. The g-formula of the other models has intervals only from the bootstrap.
}
\subsection{Case weights}{
The case weights of the outcome model (\code{weights} of \code{cox()}, \code{fg()} or \code{parsurv()}) weight every estimate: the
standardisation average, the treatment model and the stabilised weights, the weighted Kaplan-Meier or
Aalen-Johansen estimate of the IPW, the censoring model, and the AIPTW estimate with its standard error are those
of the data in which each subject is repeated as many times as its weight (whole-number weights give identical
numbers; checked against repeated rows and by a Monte Carlo with informative sampling). The
standard errors without bootstrap are those of frequency weights, not a survey-design variance: use \code{B > 0} for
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
  \item{Target population}{with another \code{estimand} the risks are those of that population, not of all subjects. The
    effect in the treated answers "what did the treatment do to those who received it", the effect in the controls "what would it do to those who
    did not", and overlap weights "what does it do where the choice is open". They differ when the effect depends on the covariates.}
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
    propensity scores, \code{plot(x, which = "propensity")} and the largest weights (\code{method = "ipw"} or \code{"both"}). The
    effect in one group needs only that its subjects could have received the other treatments; overlap and matching weights
    turn to the subjects who could have received every treatment.}
  \item{Correct models}{the outcome model for the g-formula (check it with \code{\link{ph_test}},
    \code{\link{time_effects}} and \code{\link{model_scan}}), the treatment model for IPW
    (balance after weighting: \code{plot(x, which = "balance")}).}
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
  \item{\code{the covariates ... separate the treatment values completely}}{the treatment model gives every subject probability 1 of the
    treatment received: no weights can balance the groups. Leave out the covariate that determines the treatment; if it is a
    confounder, the effect cannot be estimated from these data.}
  \item{\code{some propensity scores are near 0 or 1}}{a few subjects carry very large weights. \code{trim = 0.01} truncates them, which
    introduces some bias; \code{estimand = "overlap"} avoids them by changing the population, which must then be named in the report.}
  \item{\code{the cifreg_binom() model did not converge}}{its coefficients do not solve the estimating equation, often because few subjects are still at
  risk at the last time: choose an earlier time, fewer covariates or modifiers, or fewer levels of the exposure.}
  \item{\code{the cifreg_binom() model was fitted for the cumulative incidence at time}}{this model says nothing about other times: leave
    \code{times} out, or fit the model at the times that are needed (with \code{exposure} at several).}
  \item{\code{needs focal}}{with more than two treatment values name the treated group, for example \code{focal = "B"}.}
  \item{Long computing times}{the model is refitted \code{B} times; check with \code{B = 0} first.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{as.data.frame}, \code{plot} (\code{col}, \code{lty}, \code{lwd}, \code{interval}, \code{reference}, \code{legend}, \code{which} and the texts), \code{weights}, \code{report} (an HTML
    report with the tables, figures, methods and references), \code{\link{sx_references}(x)}.}
  \item{Input}{the outcome model is a fit of \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}}, \code{\link{directcif}}, \code{\link{cifreg_binom}} (not with
    \code{method = "aiptw"}; the figure shows points with intervals at the times of the fit),
    \code{\link{parsurv}}, \code{\link{cure}} (also with \code{frailty()}) or the refitted model of \code{\link{time_effects}}.}
  \item{Output used by}{\code{\link{cox}}, \code{\link{fg}} and \code{\link{parsurv}} through \code{weights = weights(x)}; rows that the model did not use have a missing weight and are left out there.}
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
core (\code{validation/aiptw/}). For \code{\link{cifreg_binom}} the g-formula and its standard errors equal those of \code{mets::binregG} to 3e-15 and, for every link, the
joint model and clusters, the numerical infinitesimal jackknife to 4e-11 (\code{validation/binjoint/standardise.R}).

For the five values of \code{estimand} and without censoring, estimates and standard errors with two treatments equal those of \pkg{PSweight} to 1.5e-12 and
4e-11 in absolute value; with three they differ by up to 6e-5, because its multinomial model stops before convergence (the score of
the fit is 3e-4 there and 1e-14 here). The weights equal those of \pkg{WeightIt} (relative difference 9e-8), weighted Kaplan-Meier
estimates those of \pkg{survival} (2e-15) and \pkg{PSsurvival} (2e-6). The standard error of \code{PSsurvival::weightedKM} is that of Greenwood's formula with
the weights as numbers of subjects and is up to 2.5 times too large or too small; the one given here agrees with the bootstrap. In a simulation of 320 data
sets of 600 subjects with competing risks the 95\% intervals of the risk difference covered the true value in 92\% to 98\% of the
data sets with a right treatment model, and in 87\% for the effect in the treated with a wrong one
(\code{validation/aiptw/}).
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

## the patients for whom the choice of treatment was open: overlap weights
ov <- adjusted_risk(fit, d, "trt", times = c(2, 5), method = "ipw", B = 0, estimand = "overlap")
ov
plot(ov, which = "propensity")
plot(ov, which = "balance")

## the marginal hazard ratio in the same population
d$w <- weights(ov); d$id <- seq_len(n)
cox(Event(time, status) ~ trt + cluster(id), data = d, weights = d$w)

## matching by another package: its weights and matched sets go into the model
if (requireNamespace("MatchIt", quietly = TRUE)) {
  m <- MatchIt::match.data(MatchIt::matchit(trt ~ age, data = d, caliper = 0.1))
  print(cox(Event(time, status) ~ trt + cluster(subclass), data = m, weights = m$weights))
}

\donttest{
## with bootstrap intervals
ar_b <- adjusted_risk(fit, d, "trt", times = c(2, 5), B = 200)
ar_b
report(ar_b, file = tempfile(fileext = ".html"))

## competing risks: cumulative incidence of the first type of event by group
set.seed(3)
n <- 400
g <- factor(sample(c("A", "B", "C"), n, TRUE))
t1 <- rexp(n, c(0.2, 0.3, 0.5)[g]); t2 <- rexp(n, 0.1); cens <- runif(n, 1, 8)
d2 <- data.frame(g, time = pmin(t1, t2, cens))
d2$status <- ifelse(d2$time == cens, 0, ifelse(t1 < t2, 1, 2))
adjusted_risk(fg(Event(time, status) ~ g, data = d2, cause = 1),
              d2, "g", times = c(1, 2, 5), B = 50)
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

\emph{Target populations}

Li F, Morgan KL, Zaslavsky AM (2018) Balancing covariates via propensity score weighting. J Am Stat Assoc 113:390-400.

Li F, Li F (2019) Propensity score weighting for causal inference with multiple treatments. Ann Appl Stat 13:2389-2415.

Li L, Greene T (2013) A weighting analogue to pair matching in propensity score analysis. Int J Biostat 9:215-234.

Yoshida K, Hernandez-Diaz S, Solomon DH, et al. (2017) Matching weights to simultaneously compare three treatment groups:
comparison to three-way matching. Epidemiology 28:387-395.

Mao H, Li L, Greene T (2019) Propensity score weighting analysis and treatment effect discovery. Stat Methods Med Res 28:2439-2454.

Cheng C, Li F, Thomas LE, Li F (2022) Addressing extreme propensity scores in estimating counterfactual survival functions via the
overlap weights. Am J Epidemiol 191:1140-1151.

Zeng S, Li F, Hu L, Li F (2023) Propensity score weighting analysis of survival outcomes using pseudo-observations. Stat Sin 33:2161-2184.

Chernozhukov V, Chetverikov D, Demirer M, et al. (2018) Double/debiased machine learning for treatment and structural parameters.
Econom J 21:C1-C68.

Ho DE, Imai K, King G, Stuart EA (2011) MatchIt: nonparametric preprocessing for parametric causal inference. J Stat Softw 42(8):1-28.

\emph{Bootstrap}

Efron B, Tibshirani RJ (1993) An Introduction to the Bootstrap. Chapman and Hall.

All references: \code{sx_references("adjusted_risk")}.
}
\seealso{
\code{\link{predict.SurvX}} (risks of given subjects), \code{\link{time_effects}},
\code{\link{km}}, \code{\link{aj}}, \code{\link{rmst}}.
}
