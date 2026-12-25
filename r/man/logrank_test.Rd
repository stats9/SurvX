\name{logrank_test}
\alias{logrank_test}
\alias{gray_test}
\title{Comparing groups: log-rank test and Gray's test}
\usage{
logrank_test(time, status, group, strata = NULL, rho = 0, timefix = TRUE)

gray_test(
  time,
  status,
  group,
  cause = 1L,
  strata = NULL,
  rho = 0,
  timefix = TRUE
)
}
\arguments{
\item{time}{follow-up time (numeric vector).}

\item{status}{\code{logrank_test}: 0 = censored, any positive value = event.
\code{gray_test}: 0 = censored, 1, 2, ... = cause.}

\item{group}{the groups to compare (any vector; it is converted to a factor). At least two
groups.}

\item{strata}{optional stratification variable: the comparison is made within each stratum and
the results are combined, so that a difference between strata (centres, for example) is not
mistaken for a difference between groups.}

\item{rho}{\code{logrank_test}: the \eqn{G^\rho} weight \eqn{\hat S(t-)^\rho}. \code{0} (default)
is the log-rank test, which has the most power when the hazards are proportional; \code{1} is
the Peto-Peto version of the Wilcoxon test, which gives more weight to early differences.
\code{gray_test}: the exponent of Gray's weight function (0 by default, as in
\code{cmprsk::cuminc}).}

\item{timefix}{treat times that differ only by rounding as tied (see \code{\link{Event}}).}

\item{cause}{\code{gray_test}: the cause whose cumulative incidence is compared.}
}
\value{
A list with \code{method}, \code{statistic} (chi-square), \code{df}, \code{p.value}; for
\code{logrank_test} also \code{observed} and \code{expected} (number of events per group), for
\code{gray_test} also \code{cause}.
}
\description{
Tests whether two or more groups differ, without any model for the covariates.
\itemize{
  \item \code{logrank_test()}: equality of the \emph{survival curves} (one event type), the
    log-rank test (Mantel 1966; Peto and Peto 1972) and the \eqn{G^\rho} family of Harrington and
    Fleming (1982), optionally stratified.
  \item \code{gray_test()}: equality of the \emph{cumulative incidence} of one cause when there are
    competing events (Gray 1988).
}
\code{\link{km}} and \code{\link{aj}} run these tests automatically when the formula has groups;
call these functions directly for the \eqn{G^\rho} weights, for a stratified test, or when the
data are in vectors.

\strong{Use it when} the question is "do these groups (arms, stages, centres) have the same
survival, or the same cumulative incidence of a cause?", with right-censored data and no
covariate adjustment, as the primary test of a randomised trial or as a first comparison.

\strong{Use something else when} the effect has to be adjusted for other covariates
(\code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}), or when you need an effect size
(a hazard ratio from \code{cox}, or a difference in restricted mean survival time from
\code{\link{rmst}}).
}
\details{
\subsection{Log-rank and \eqn{G^\rho} tests}{
At every event time \eqn{t}, the observed number of events in each group is compared with the
number expected if all groups had the same hazard, given the numbers at risk. With weights
\eqn{w(t) = \hat S(t-)^\rho} (\eqn{\hat S} the pooled Kaplan-Meier estimate), the statistic is
\eqn{U^\top V^{-} U}, where \eqn{U} sums \eqn{w(t)(O - E)} over the event times and \eqn{V} is
its hypergeometric variance; under the null hypothesis it has a chi-square distribution with
(number of groups - 1) degrees of freedom. Stratified: \eqn{U} and \eqn{V} are summed over strata.
A group that is never at risk together with another group at an event time carries no information (its variance is 0):
it is left out of the statistic and of the degrees of freedom, as in \code{survival::survdiff}. The same rule is used in
\code{gray_test()}.
}
\subsection{Gray's test}{
Compares weighted averages of the subdistribution hazards of the cause across groups (Gray 1988,
with the variance of that paper), as in \code{cmprsk::cuminc}. It tests the cumulative
incidence, not the cause-specific hazard: a treatment that reduces only competing deaths can
increase the cumulative incidence of the cause, and Gray's test then detects that increase.
}
}
\section{Interpreting the result}{

A small p-value means that the curves (survival, or cumulative incidence of the cause) are not
all equal. The test says nothing about the size of the difference: report the curves
(\code{plot(km(...))}, \code{plot(aj(...))}), the median survival per group, or an effect
estimate. \code{observed} and \code{expected} of the log-rank test show which group has more
events than expected. The log-rank test can miss curves that cross (the early and late
differences cancel); then look at the curves and consider \code{rho = 1} or \code{\link{rmst}}.

A sentence for a report: \emph{"Overall survival differed between the arms (log-rank test,
chi-square 7.9 on 1 df, p = 0.005)."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Independent censoring}{in every group censoring is unrelated to the risk of the event; it
    cannot be tested. Very different follow-up between groups deserves a look (reverse Kaplan-Meier).}
  \item{Power depends on the shape of the difference}{the log-rank test is most powerful when the
    hazards are proportional (check with \code{\link{ph_test}} on \code{cox(Event(time, status) ~ group)});
    with crossing curves its power is low and \code{rho = 1}, \code{\link{rmst}} or a test of the curves at a
    fixed time (\code{\link{fixed_time_test}}) are more informative.}
  \item{Gray's test}{compares subdistribution hazards; under crossing cumulative incidences
    \code{\link{area_test}} or \code{\link{pepe_mori_test}} are more appropriate.}
  \item{No delayed entry}{both tests use risk sets from time 0.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{group: at least two groups are needed}}{\code{group} has one level after removing unused levels.}
  \item{\code{takes vectors, ...; for a formula use ...}}{a formula was given as \code{time}; give the three vectors, or
    let \code{\link{km}} or \code{\link{aj}} compute the test from a formula.}
  \item{\code{times must be finite and non-negative}}{a time is negative, missing or infinite; times are counted from the
    origin of the follow-up.}
  \item{A p-value of exactly 1 or \code{NaN}}{no event in the data, or no event of the cause.}
  \item{\code{status} with several causes in \code{logrank_test()}}{every positive value counts as an
    event, so all causes are pooled; use \code{gray_test()} for one cause.}
}
}

\section{Works with}{

The result is a list (\code{statistic}, \code{df}, \code{p.value}, ...) with its own \code{print} method; it is used by
\code{\link{km}} and \code{\link{aj}} and can be put in a table with \code{unlist()}. It is not a model
and is not accepted by the model functions (\code{predict}, \code{\link{assess}}).
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}): the log-rank, Peto-Peto and stratified statistics agree with
\code{survival::survdiff} to a relative \eqn{3 \times 10^{-6}}, and Gray's statistics with
\code{cmprsk::cuminc} to \eqn{10^{-11}}, on 81 data sets. In a Monte Carlo study (1000
replications) the size of the log-rank test was 4.1 to 5.7\% and that of Gray's test 3.6 to 4.9\%
at the 5\% level.
}

\examples{
set.seed(1)
n <- 200
arm <- rep(c("A", "B"), each = n / 2)
centre <- sample(c("c1", "c2"), n, TRUE)
t <- rexp(n, ifelse(arm == "B", 0.7, 1)); cens <- runif(n, 0, 3)
time <- pmin(t, cens); status <- as.integer(t <= cens)

logrank_test(time, status, arm)                    # log-rank
logrank_test(time, status, arm, rho = 1)           # Peto-Peto (early differences)
logrank_test(time, status, arm, strata = centre)   # stratified by centre

## competing risks: does the cumulative incidence of cause 1 differ?
cause <- ifelse(status == 1, sample(1:2, n, TRUE, prob = c(0.6, 0.4)), 0)
gray_test(time, cause, arm, cause = 1)
}
\references{
\emph{Log-rank test:}
Mantel N (1966). Evaluation of survival data and two new rank order statistics arising in its
  consideration. Cancer Chemotherapy Reports 50:163-170.
Peto R, Peto J (1972). Asymptotically efficient rank invariant test procedures. Journal of the
  Royal Statistical Society, Series A 135:185-207.

\emph{\eqn{G^\rho} family:}
Harrington DP, Fleming TR (1982). A class of rank test procedures for censored survival data.
  Biometrika 69:553-566.

\emph{Gray's test:}
Gray RJ (1988). A class of K-sample tests for comparing the cumulative incidence of a competing
  risk. Annals of Statistics 16:1141-1154.

All references: \code{sx_references("logrank_test")}, \code{sx_references("gray_test")}.
}
\seealso{
\code{\link{km}} and \code{\link{aj}} (curves with the tests), \code{\link{rmst}},
\code{\link{cox}}, \code{\link{fg}}.
}
