\name{separable_effects}
\alias{separable_effects}
\title{Separable direct and indirect effects for competing events}
\usage{
separable_effects(
  formula,
  data,
  treatment,
  breaks,
  times = NULL,
  cause = 1L,
  method = c("gformula", "ipw_d", "ipw_y", "all"),
  randomized = FALSE,
  ps_formula = NULL,
  time_terms = ~poly(k, 3),
  censoring = NULL,
  weights = NULL,
  id = NULL,
  sensitivity = NULL,
  B = 200L,
  level = 0.95,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ covariates}: \code{status} is 0 for censored, \code{cause}
for the event of interest and any other positive value for the competing event (all other causes
are pooled into one competing event). The covariates \eqn{L} are measured at baseline and are
the common causes of the two events (and of treatment and the events). Terms may contain the
treatment and the interval index \code{k} (for example \code{trt:k}, a treatment effect that changes
with time, as in the example of Stensrud et al. 2020, sec. 6.2). A treatment that is a factor or text
enters the models as the 0/1 variable \eqn{a}.}

\item{data}{a data frame with one row per subject.}

\item{treatment}{the name of the treatment variable (a column of \code{data}) with exactly two
values; the first level (as \code{factor()} orders it, or the smaller value) is the reference,
\eqn{a = 0}.}

\item{breaks}{the end points of the intervals of the discrete-time grid, starting at 0: interval
\eqn{k} (\eqn{k = 0, 1, \ldots}) is \code{(breaks[k + 1], breaks[k + 2]]}. Required: the estimates
depend on the grid and no default is given in the sources. An event at an end point belongs to the
interval that ends there; a subject censored exactly at an end point was followed through that
interval and is censored in the next one. Follow-up beyond the last break is not used.}

\item{times}{the times at which the estimates and effects are printed; values of \code{breaks}.
Default: four end points of the grid spread over follow-up. The estimates at every end point are in
\code{as.data.frame(x, "curve")}.}

\item{cause}{the value of \code{status} of the event of interest.}

\item{method}{\code{"gformula"} (default): the parametric g-formula of Stensrud et al. (2020), eq. (10),
with pooled logistic hazards of the two events. \code{"ipw_d"}: the weighted estimator with weights
from the hazard of the competing event (eq. (11)). \code{"ipw_y"}: the weighted estimator with
weights from the hazard of the event of interest (eq. (12)). \code{"all"}: the three side by side.}

\item{randomized}{\code{TRUE} when the treatment was randomised: the weighted estimators are then exactly
those of the sources. \code{FALSE} (default): the weighted estimators also use inverse probability of
treatment weights from a logistic model of the treatment (see Details). Not used by \code{"gformula"}.}

\item{ps_formula}{the treatment model of the weighted estimators when \code{randomized = FALSE}:
\code{treatment ~ covariates}. Default: the treatment on the terms of \code{formula} that contain
neither the treatment nor \code{k}.}

\item{time_terms}{a one-sided formula in \code{k}, the interval index: the time function of the
pooled logistic hazards. Default \code{~ poly(k, 3)}, the cubic polynomial of the example of the
source (at least 4 intervals); \code{~ factor(k)} gives one intercept per interval, \code{~ 1} a constant hazard.}

\item{censoring}{the model of the censoring hazard of the weighted estimators (a one-sided formula, pooled
logistic with \code{time_terms} added). Default: the terms of the hazard models. Not used when no
subject is censored or by \code{"gformula"}.}

\item{weights}{optional case weights, one per row of \code{data} (frequency weights: a subject with
weight 2 counts as two subjects); with \code{id}, the same value on every row of a subject.}

\item{id}{the name of the subject identifier (a column of \code{data}) for covariates that change over
follow-up: \code{data} then has several rows per subject in counting-process form,
\code{Event(stop, status, entry = start)}, with contiguous intervals \code{(start, stop]} starting at 0,
the covariate values in force on each interval, and \code{status} 0 on every row but the last. The
hazards of interval \eqn{k} use the covariates in force at its start. Only the weighted estimators are
available then (see Details).}

\item{sensitivity}{\code{NULL} (default), or the bias function \eqn{t_k(\bar l_k, a_Y)} of the sensitivity
analysis of Stensrud et al. (2021, sec. 7.3) for \code{"ipw_y"}: one number (the same \eqn{t} for every
subject and interval) or a \code{function(k, a_y, data)} that returns \eqn{t} for every row of \code{data}
(one row per subject and interval, with the covariates in force at the start of interval \code{k}; \code{a_y}
is 0 or 1). See Details.}

\item{B}{number of bootstrap samples for the intervals; 0 for point estimates only.}

\item{level}{confidence level.}

\item{seed, rng}{seed and random number generator of the bootstrap (see \code{\link{adjusted_risk}}).}
}
\value{
An S7 object of class \code{SurvXSeparable}: \code{x@estimates} (method, a_y, a_d, time, risk,
  se, lower, upper at every end point of the grid), \code{x@effects} (method, effect, contrast, time,
  difference, se, lower, upper, ratio, ratio_lower, ratio_upper), \code{x@coefficients} (the hazard,
  censoring and treatment models) and \code{x@diagnostics}.

Methods:
\tabular{ll}{
  \code{print(x)}, \code{summary(x)} \tab estimates, effects, assumptions \cr
  \code{plot(x)}, \code{autoplot(x)} \tab cumulative incidence under the four combinations with pointwise bands (\code{interval}), one panel for each \code{method}; \code{legend}, \code{col}, \code{lwd};
    the five texts \code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption} are the package text, a string or \code{NULL} \cr
  \code{as.data.frame(x, what)} \tab \code{"risk"}, \code{"effect"} or \code{"curve"} \cr
  \code{report(x)}, \code{report(x, file)} \tab a self-contained HTML report, shown only or kept in \code{file}: tables, figure, methods, assumptions, references \cr
  \code{\link{sx_references}(x)} \tab the references of the methods \cr
}
}
\description{
Estimates the separable effects of a binary treatment on an event of interest in the presence of a
competing event (Stensrud et al. 2020; Stensrud et al. 2021). The treatment \eqn{A} is thought of as
two components: \eqn{A_Y}, which acts on the event of interest only, and \eqn{A_D}, which acts on the
competing event only. The function estimates the cumulative incidence of the event of interest
\eqn{\Pr(Y_k^{a_Y, a_D} = 1)} under the four combinations of the two components, at the end of each
interval of a discrete-time grid, and from them the separable direct effect (the effect of
\eqn{A_Y} with \eqn{A_D} held fixed), the separable indirect effect (the effect of \eqn{A_D} with
\eqn{A_Y} held fixed) and the total effect, which is the sum of one direct and one indirect effect.

\strong{Use it when} a treatment changes the risk of a competing event (for example death from other
causes) and the question is how much of its effect on the event of interest acts through its effect
on the competing event. The cumulative incidence by arm (\code{\link{aj}}, \code{\link{adjusted_risk}})
answers "what is the total effect"; the separable effects split it.

\strong{Use something else when} the components cannot be described as two real or hypothetical
treatments: the separable effects are then not defined. For the total effect alone use
\code{\link{adjusted_risk}}.
}
\details{
\subsection{Estimators}{
The data are laid out in person-intervals (Stensrud et al. 2021, Appendix E): in each interval
censoring comes first, then the competing event \eqn{D}, then the event of interest \eqn{Y}.
The discrete hazards of \eqn{Y} (among those free of both events and uncensored) and of \eqn{D}
(among those uncensored and free of both events) are pooled logistic regressions on
\code{time_terms}, the treatment and the covariates. The g-formula (Stensrud et al. 2020, eq. (10))
averages over the subjects
\deqn{\sum_{s \le k} h_Y(s; a_Y, l)\, \prod_{j \le s}\{1 - h_D(j; a_D, l)\} \prod_{j < s}\{1 - h_Y(j; a_Y, l)\},}
with \eqn{h_Y} evaluated at \eqn{A = a_Y} and \eqn{h_D} at \eqn{A = a_D}. The weighted estimators
(eq. (11) and (12); Stensrud et al. 2021, sec. 7) average over the subjects of one arm the indicator of
the event of interest, weighted by the inverse of the probability of remaining uncensored and by a ratio
of hazards of the competing event (\code{"ipw_d"}, the subjects of arm \eqn{a_Y}) or of the event of
interest (\code{"ipw_y"}, the subjects of arm \eqn{a_D}). The three estimators rest on different
models; \code{method = "all"} shows whether they agree.
}
\subsection{Treatment weights}{
The weighted estimators of the sources average over one treatment arm and assume a randomised
treatment. With \code{randomized = FALSE} subject \eqn{i} of arm \eqn{a} also gets the weight
\eqn{1/\Pr(A = a \mid L_i)} from a logistic model of the treatment, normalised within the arm (Robins,
Hernan and Brumback 2000). This is an extension of the estimators of the sources (decision of
2026-12-02, ADR-023), checked by a simulation with known truth: without the treatment weights the
weighted estimators are biased when the treatment depends on the covariates, with them they are not.
With a randomised treatment the treatment weights are near 1 and cost a little precision, so
\code{randomized = TRUE} is preferable there. The g-formula needs no treatment model.
}
\subsection{Covariates that change over follow-up}{
With \code{id}, the hazards of the two events and of censoring are conditional on the covariates in force
at the start of each interval. The g-formula then needs models of the distribution of these covariates
(Stensrud et al. 2021, eq. (20)) and is not provided. The weighted estimators are the simplified
estimators of Stensrud et al. (2021, sec. 7.1): \code{"ipw_d"} assumes that the component \eqn{A_D} does
not affect the time-varying covariates (all of them are in \eqn{L_Y}; \eqn{A_D} partial isolation), and
\code{"ipw_y"} that the component \eqn{A_Y} does not affect them (all of them are in \eqn{L_D}; \eqn{A_Y}
partial isolation). The choice is a statement about the mechanism of the treatment and cannot be checked
from the data; \code{method = "all"} gives both. The treatment model of \code{randomized = FALSE} uses the
baseline covariates (the first row of each subject).
}
\subsection{Sensitivity analysis}{
The dismissible component condition for the event of interest (Stensrud et al. 2021, condition (14)) fails when
an unmeasured variable affects both the event of interest and the competing event or the covariates. Its
violation is described by
\deqn{t_k(\bar l_k, a_Y) = \Pr(Y_{k+1} = 1 \mid \ldots, \bar L_k = \bar l_k; a_Y, a_D = 0) -
  \Pr(Y_{k+1} = 1 \mid \ldots, \bar L_k = \bar l_k; a_Y, a_D = 1),}
the difference between the hazards of the event of interest under the two values of the component
\eqn{A_D}, which is 0 when the condition holds. Given \eqn{t}, the hazard of the event of interest under
\eqn{(a_Y, a_D)}, \eqn{a_Y \ne a_D}, is the hazard in arm \eqn{a_Y} plus \eqn{(-1)^{a_D} t_k}, and
\code{"ipw_y"} uses it in the event and in the survival factors of its weight (eq. (26)). The weight printed in
the source carries the opposite sign of \eqn{t} in the survival factor and the index \eqn{k + 1}; the form used
here follows from the definition of \eqn{t} and is exact in an enumeration with known \eqn{t}, while the printed
form is not (decision of 2026-12-02, ADR-024; \code{validation/separable/sensitivity_check.R}). It assumes, as the
source, partial isolation of \eqn{A_Y} and the other dismissible component conditions. The observed
combinations do not change. A sensitivity analysis repeats the fit over a range of values of \eqn{t} (see the
examples); a value that makes an adjusted hazard leave \eqn{[0, 1]} is refused.
}
\subsection{Intervals}{
Percentile bootstrap intervals (Efron and Tibshirani 1993), as in both sources: the subjects are
resampled and every model is refitted. Samples in which a model cannot be fitted (for example no event
in one arm) are skipped and counted.
}
}
\section{Assumptions}{

\describe{
  \item{Dismissible component conditions}{the component \eqn{A_Y} acts on the event of interest only
    and \eqn{A_D} on the competing event only, given the covariates (Stensrud et al. 2020, sec. 5.2).
    This cannot be checked in a two-arm study; it is a statement about the mechanism of the treatment.}
  \item{Full isolation}{the two components exist, at least as hypothetical treatments, and could be
    given in the four combinations.}
  \item{Exchangeability and positivity}{\eqn{L} contains the common causes of treatment and the events
    and of the two events; every subject could have received either treatment (the treatment weights
    and the predicted treatment probabilities are shown).}
  \item{Correct models}{the pooled logistic hazards (all methods), the censoring model (weighted
    methods) and the treatment model (weighted methods with \code{randomized = FALSE}).}
  \item{Time-varying covariates}{with \code{id}, partial isolation of one component (see Details).}
}
The function warns about checkable problems only: predicted treatment probabilities near 0 or 1,
very large weights, intervals of the grid with no subject at risk.
}

\section{Interpreting the result}{

\itemize{
  \item \code{x@estimates}: \code{risk} is the cumulative incidence of the event of interest by \code{time} if every subject
    had received the component \eqn{A_Y = a_Y} and the component \eqn{A_D = a_D}. The rows \eqn{(0, 0)} and \eqn{(1, 1)}
    are the two arms of the trial; \eqn{(1, 0)} and \eqn{(0, 1)} are the hypothetical combinations.
  \item The \strong{separable direct effect} (\eqn{A_Y} changed, \eqn{A_D} fixed) is the part of the effect that acts on
    the event of interest itself; the \strong{separable indirect effect} (\eqn{A_D} changed, \eqn{A_Y} fixed) is the part
    that acts through the competing event. A direct effect of -0.05 at 24 months means 5 percentage points fewer events of
    interest by 24 months from the component acting on that event alone.
  \item The total effect is the sum of one direct and one indirect effect (two decompositions exist; both are printed).
  \item With \code{method = "all"} the three estimators rest on different models; agreement between them is reassuring,
    disagreement points to a misspecified model.
}
A sentence for a report: \emph{"By 24 months the separable direct effect of the treatment on cancer death was -4.1
percentage points (95\% bootstrap CI -7.0 to -1.3) and the indirect effect through death from other causes +0.8 points
(-0.2 to 1.9)."}
}

\section{Messages and common problems}{

\describe{
  \item{\code{breaks: give the end points of the intervals ...}}{the grid is required; choose intervals that match the
    time unit of the data (months, for example).}
  \item{\code{some predicted treatment probabilities are near 0 or 1}}{positivity problem: some covariate patterns
    receive almost always one treatment; the weighted estimators are unstable there.}
  \item{\code{the largest weight of a weighted estimator is ...}}{very large weights; consider a coarser grid or a
    simpler censoring model, and compare with the g-formula.}
  \item{\code{no subject with ... has the competing event within the grid}}{an arm without events of one kind: the hazard is
    estimated as 0 there and the effects that rest on it mean nothing; \code{"ipw_y"} needs events of interest in both arms and stops.}
  \item{\code{no subject is followed in ...}}{intervals of the grid after the end of follow-up; shorten \code{breaks}.}
  \item{\code{with id, the rows of each subject must be contiguous intervals (start, stop]}}{counting-process data must
    start at 0 and have no gaps.}
  \item{\code{the treatment must be the same on every row of a subject}}{the treatment is a baseline treatment.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{as.data.frame(x, what)}, \code{plot} and \code{autoplot} (\code{method}, \code{interval}, \code{col}, \code{lty}, \code{lwd}, \code{legend} and the texts), \code{report},
    \code{\link{sx_references}(x)}.}
  \item{Refused, with a message}{\code{coef}, \code{vcov}, \code{predict}, \code{residuals}, \code{\link{estimates}} and the
    prediction measures (\code{\link{assess}}): the result is a set of population-average cumulative incidences, not a
    model or a prediction for each subject.}
}
}

\section{Validation}{

The core computation agrees with an independent implementation in plain R (\code{glm()} for the
hazards and the treatment model) to 4.3e-11, frequency weights equal repeated subjects, and a
simulation with known truth shows no bias of the g-formula and of the treatment-weighted estimators
(\code{validation/separable/}). No other package implements these
estimators. Data with a known truth of the separable effects, in discrete or continuous time, are generated by
\code{\link{sim_surv}} with its argument \code{separable}.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(3)
n <- 600
age <- rnorm(n)
trt <- rbinom(n, 1, 0.5)
# discrete hazards per month: treatment lowers the event of interest and raises the competing event
tt <- st <- integer(n)
for (i in seq_len(n)) for (k in 0:23) {
  if (runif(1) < plogis(-3.2 + 0.5 * trt[i] + 0.4 * age[i])) { tt[i] <- k + 1L; st[i] <- 2L; break }
  if (runif(1) < plogis(-3.0 - 0.6 * trt[i] + 0.3 * age[i])) { tt[i] <- k + 1L; st[i] <- 1L; break }
  tt[i] <- 24L
}
d <- data.frame(time = tt, status = st, trt = trt, age = age)
se <- separable_effects(Event(time, status) ~ age, d, "trt", breaks = 0:24, randomized = TRUE,
                        method = "all", B = 0)
se
plot(se)
\donttest{
separable_effects(Event(time, status) ~ age, d, "trt", breaks = 0:24, times = c(12, 24), B = 200)
}
# sensitivity analysis of ipw_y: risk under (a_Y, a_D) = (1, 0) at month 24 over a range of t
# (t must keep every fitted monthly hazard within [0, 1]; the smallest here is about 0.007)
sapply(c(-0.005, 0, 0.005), function(t) {
  f <- separable_effects(Event(time, status) ~ age, d, "trt", breaks = 0:24, randomized = TRUE,
                         method = "ipw_y", sensitivity = t, B = 0, times = 24)
  f@estimates$risk[f@estimates$a_y == 1 & f@estimates$a_d == 0 & f@estimates$time == 24]
})
}
\references{
Stensrud MJ, Young JG, Didelez V, Robins JM, Hernan MA (2020). Separable effects for causal inference
in the presence of competing events. J Am Stat Assoc, doi:10.1080/01621459.2020.1765783.

Stensrud MJ, Hernan MA, Tchetgen Tchetgen EJ, Robins JM, Didelez V, Young JG (2021). A generalized
theory of separable effects in competing event settings. Lifetime Data Anal 27:588-631.

Robins JM, Hernan MA, Brumback B (2000). Marginal structural models and causal inference in
epidemiology. Epidemiology 11:550-560.

Efron B, Tibshirani RJ (1993). An Introduction to the Bootstrap. Chapman and Hall.

All references: \code{sx_references("separable_effects")}.
}
\seealso{
\code{\link{adjusted_risk}} (total effect), \code{\link{aj}}, \code{\link{csc}}, \code{\link{sim_surv}}.
}
