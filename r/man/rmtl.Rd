\name{rmtl}
\alias{rmtl}
\title{Restricted mean time lost to a cause (competing risks)}
\usage{
rmtl(
  formula,
  data,
  tau,
  cause = 1L,
  level = 0.95,
  variance = c("greenwood", "aalen", "ij"),
  band = c("pointwise", "simultaneous"),
  scale = c("identity", "log"),
  B = 10000L,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ group} (or \code{~ 1} for one group); \code{status} is 0 for censored and
1, 2, ... for the cause. \code{Event(time, status, entry = e)} gives delayed entry (left truncation).}

\item{data}{a data frame.}

\item{tau}{one or several horizons (positive). Choose them before looking at the results and not beyond the follow-up of
the data: after the last observed time the curve is extended with its last value.}

\item{cause}{the cause whose time lost is estimated; the other causes are competing events.}

\item{level}{confidence level.}

\item{variance}{\code{"greenwood"} (default), \code{"aalen"} or \code{"ij"}: the form of the variance of the hazard increments
of the Aalen-Johansen estimator, as in \code{\link{aj}}. Without delayed entry \code{"ij"} equals \code{"greenwood"}.}

\item{band}{\code{"pointwise"} (default) or \code{"simultaneous"}: with several horizons the second gives, within each group, intervals
\eqn{\hat\mu_j \pm c\, se_j} whose coverage holds jointly over all horizons (\eqn{c} the quantile of \eqn{\max_j |Z_j|} for a normal vector with the
correlation of the estimates, simulated: Hothorn, Bretz and Westfall 2008).}

\item{scale}{\code{"identity"} (default): limits \eqn{\hat\mu \pm c\,se}; \code{"log"}: limits \eqn{\hat\mu \exp(\pm c\,se/\hat\mu)}, always positive,
with better coverage in small and moderate samples (the area is bounded below by zero and skewed). Applies to the pointwise and the simultaneous intervals.}

\item{B}{number of simulated normal vectors for the simultaneous critical value (at least 100).}

\item{seed, rng}{as in \code{\link{area_test}}; used only for the simultaneous band and the max-|z| test.}
}
\value{
An S7 object of class \code{RMTLFit}. Slots: \code{estimates} (a data frame with \code{group}, \code{tau},
  \code{rmtl}, \code{se}, \code{lower}, \code{upper}), \code{contrasts} (for several groups: \code{group}, \code{reference},
  \code{tau}, difference and ratio with their standard errors, intervals and p-values; otherwise \code{NULL}), \code{tau},
  \code{cause}, \code{level}, \code{variance}, \code{counts} and \code{covariance} (one matrix per group: the covariance of the areas
  between the horizons; \code{vcov(fit)} gives the block-diagonal matrix of all estimates).
}
\description{
The restricted mean time lost (RMTL) to one cause up to a horizon \eqn{\tau}: the expected time, during the first
\eqn{\tau} units of follow-up, that a subject loses to that cause, estimated by the area under its Aalen-Johansen
cumulative incidence curve, with its standard error, for each group. With several groups the difference and the ratio
of each group with the first (reference) group are given, with confidence intervals and tests.

\strong{Use it when} an effect measure in time units is wanted for a cause in the presence of competing events, without
proportional hazards ("over 5 years, the new treatment saved 0.3 years of life lost to cancer").

\strong{Use something else when} covariates must be adjusted for (\code{\link{pseudo_glm}} with \code{type = "rmtl"}, or \code{\link{adjusted_risk}}),
when the question is the risk at one time point (\code{\link{aj}}), or when there is one event type and no delayed entry
(\code{\link{rmst}} gives the time lived instead of the time lost).
}
\details{
\deqn{\widehat{RMTL}_k(\tau) = \int_0^\tau \hat F_k(t)\,dt,}
the area under the cumulative incidence of cause \eqn{k} (Andersen 2013; Conner and Trinquart 2021). Its variance is the
delta method applied to the integral of \eqn{\hat F_k}: the derivative of \eqn{\hat F_k(t)} with respect to each increment of
the cause-specific cumulative hazards (Andersen et al. 1993, Section IV.4) is integrated over \eqn{[t_j, \tau]} and combined
with the covariance of the increments. The groups are independent, so the variance of a difference is the sum of the two
variances; the interval of the ratio is formed on the log scale (delta method). The sum of the restricted mean time lost to all
causes and the restricted mean survival time equals \eqn{\tau} (Andersen 2013).
}
\section{Interpreting the result}{

A value of 0.8 with \eqn{\tau} = 5 years means that, on average, a subject lost 0.8 of the first 5 years to the cause. The
difference between groups is in time units; a negative difference means less time lost in the group than in the reference.
Always state \eqn{\tau} and the cause together with the result.

The ratio is the time lost in a group divided by that of the reference group (0.75: a quarter less time lost). With
\code{band = "simultaneous"} the intervals cover the values at all horizons together with probability \code{level}, so
they are wider than the pointwise ones; use them when several horizons are reported and read together.

A sentence for a report: \emph{"Over 5 years, patients in arm B lost on average 0.62 years to relapse against 0.95 years
in arm A (difference -0.33 years, 95\% CI -0.58 to -0.08; restricted mean time lost, Aalen-Johansen estimator)."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Independent censoring (and entry)}{as for \code{\link{aj}}.}
  \item{Follow-up reaches \eqn{\tau}}{each group needs subjects at risk up to \eqn{\tau}; check the numbers at risk with
    \code{aj()}. After the last observed time the area is extended with the last value of the curve.}
  \item{\eqn{\tau} chosen in advance}{a horizon chosen after looking at the data invalidates the p-values.}
  \item{Normal approximation}{in small samples \code{scale = "log"} has better coverage (Monte Carlo of the package).}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{tau must be one or several positive finite numbers}}{give the horizons in the unit of \code{time}.}
  \item{\code{cause k: no events}}{the cause does not occur in the data (check the coding of \code{status}).}
  \item{\code{delayed entry: only n subject(s) at risk at the first event time}}{as in \code{\link{aj}}: the early part of
    the curve is unstable.}
  \item{\code{a standard error is zero or missing at some horizon}}{no event of the cause before a horizon; the
    simultaneous band needs positive standard errors: drop that horizon.}
  \item{\code{B must be a whole number >= 100}}{the simultaneous critical value is simulated.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{as.data.frame}, \code{plot} (\code{interval}, \code{legend}, \code{col}, \code{lty}, \code{lwd}; the five texts \code{title}, \code{subtitle},
    \code{xlab}, \code{ylab}, \code{caption} are the package text, a string or \code{NULL}), \code{vcov} (block-diagonal covariance of
    the estimates), \code{\link{sx_references}(fit)}.}
  \item{Tests}{\code{\link{rmtl_test}} (two groups, one or several horizons).}
  \item{Refused, with a message}{\code{coef}, \code{confint}, \code{logLik}, \code{predict}, \code{residuals} and the
    prediction measures: the result is a set of areas, not a model.}
}
}

\section{Validation}{

Area against \code{survival::survfit} (restricted mean in the state) to \eqn{3.1 \times 10^{-15}} and against
\code{mets::cif_yearslost} to \eqn{4.4 \times 10^{-15}}; standard error against \code{mets} to \eqn{1.6 \times 10^{-15}} and
against an independent numerical derivative to \eqn{5.6 \times 10^{-12}}. The standard error of \code{survfit} differs by up
to \eqn{1.8 \times 10^{-4}} because it applies the single-curve Kaplan-Meier formula to a state of a multi-state curve
(shown from its source). Monte Carlo with known truth (2000 replications): SE/SD 0.99 to 1.01 and coverage 0.944 to
0.951 without entry.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(1)
n <- 300
d <- data.frame(arm = rep(c("A", "B"), each = n / 2))
t1 <- rexp(n, ifelse(d$arm == "B", 0.06, 0.1)); t2 <- rexp(n, 0.04); cens <- runif(n, 2, 10)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
fit <- rmtl(Event(time, status) ~ arm, d, tau = c(3, 5), cause = 1)
fit
as.data.frame(fit)
}
\references{
Andersen PK (2013). Decomposition of number of life years lost according to causes of death. Statistics in
  Medicine 32:5278-5285. Conner SC, Trinquart L (2021). Estimation and modeling of the restricted mean time lost in the
  presence of competing risks. Statistics in Medicine 40:2177-2196. All references: \code{sx_references("rmtl")}.
}
\seealso{
\code{\link{rmtl_test}}, \code{\link{rmst}}, \code{\link{aj}}, \code{\link{pseudo_glm}}
}
