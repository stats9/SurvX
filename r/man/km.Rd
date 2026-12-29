\name{km}
\alias{km}
\title{Kaplan-Meier estimate of the survival function}
\usage{
km(
  formula,
  data,
  level = 0.95,
  band = c("none", "ep", "hw"),
  band_range = NULL,
  B = 1000L,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ 1} for one curve, or \code{Event(time, status) ~ group}
for one curve per group; several variables on the right (\code{~ sex + stage}) give one curve
per combination. \code{status} must be 0/1.}

\item{data}{a data frame. Rows with a missing time, status or group are removed.}

\item{level}{confidence level of the intervals (default 0.95).}

\item{band}{\code{"none"} (default), \code{"ep"} (equal precision) or \code{"hw"} (Hall-Wellner): a simultaneous
confidence band for the survival curve of every group by multiplier resampling (Lin 1997; Dobler, Beyersmann and Pauly 2017;
the method of \code{\link{aj}} for one event type, so that the band is one minus the band of the cumulative incidence).
It is added to the curves as the columns \code{band.lower} and \code{band.upper}.}

\item{band_range}{\code{NULL} (from the first to the last event time; for \code{"ep"} further restricted as in \code{\link{aj}})
or \code{c(from, to)}.}

\item{B, seed, rng}{resampling draws (at least 100), seed and generator (\code{"R"} or \code{"core"}) of \code{band}, as in
\code{\link{aj}}; not used without \code{band}.}
}
\value{
An S7 object of class \code{KMFit}. Slots: \code{curves} (a list with one data frame per group,
columns \code{time}, \code{n.risk}, \code{n.event}, \code{surv}, \code{se} (standard error of \code{surv}),
\code{lower}, \code{upper}), \code{counts} (per group: \code{n}, \code{events}, \code{median} with
\code{median.lower} and \code{median.upper}), \code{test} (the log-rank test) and \code{level}.

Methods:
\tabular{ll}{
  \code{print(fit)} \tab numbers, events, medians with intervals, log-rank test \cr
  \code{summary(fit, times = c(1, 3, 5))} \tab survival with intervals at chosen times \cr
  \code{predict(fit, times = c(1, 3, 5))} \tab the same values as a data frame, one block per group \cr
  \code{plot(fit, ...)} \tab survival curves with a risk table; arguments \code{conf.int},
    \code{risk.table}, \code{median}, \code{mark.times}, \code{percent}, \code{censor.marks}, \code{band} (the simultaneous band of \code{band =} as dotted lines), \code{legend}, \code{labels}, \code{col},
    \code{lty}, \code{lwd}, \code{xlim} and the usual graphical ones (see \code{\link{SurvX-methods}}); every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it (\code{main} is the
    earlier name of \code{title}); every curve ends at the last observed time of its group, with a cross at every censored time; the legend sits above the panel and every layer can be switched off \cr
  \code{as.data.frame(fit)} \tab all curves in one data frame with a \code{group} column \cr
}
}
\description{
Estimates the probability of being free of the event over time, \eqn{S(t) = P(T > t)}, without
any model: one curve per group, with confidence intervals, the median survival time of every
group, and the log-rank test when there are groups.

\strong{Use it when} there is one type of event and you want to describe survival or compare
groups. It is usually the first step of an analysis.
\strong{Use something else when}
\itemize{
  \item there are competing events: \code{\link{aj}}. One minus the Kaplan-Meier estimate that
    treats competing events as censored is \emph{not} the probability of the event and
    overestimates it;
  \item there is delayed entry (left truncation): \code{km()} does not handle it;
    \code{\link{hazard_np}} estimates the cumulative hazard with delayed entry;
  \item covariates must be adjusted for: \code{\link{cox}} or \code{\link{parsurv}}.
}
}
\details{
\subsection{Estimator}{
\deqn{\hat S(t) = \prod_{t_j \le t} \left(1 - \frac{d_j}{Y_j}\right),}
with \eqn{d_j} the number of events and \eqn{Y_j} the number at risk at event time \eqn{t_j}
(Kaplan and Meier 1958). Its variance is Greenwood's (1926) formula; the confidence interval is
computed on the log scale, \eqn{\hat S \exp(\pm z\,se\{\log \hat S\})}, truncated at 1, the
default of \code{survival::survfit}.
}
\subsection{Median survival}{
The median is the first time at which \eqn{\hat S(t) \le 0.5}; its confidence limits are the first
times at which the lower and upper limits of the curve reach 0.5 (Brookmeyer and Crowley 1982).
A curve that differs from 0.5 only by rounding has reached 0.5. When it stays at exactly 0.5 for a while, the median is the
beginning of that interval; \code{survival::survfit} gives its midpoint.
When the curve does not fall to 0.5 during follow-up, the median is \code{NA}: report the
survival at fixed times instead.
}
}
\section{Interpreting the result}{

\itemize{
  \item \eqn{\hat S(t)} is the estimated proportion still free of the event at time \eqn{t}; it is
    valid when censoring is unrelated to the risk of the event.
  \item The curve is reliable only where enough subjects are at risk: the intervals widen at the
    end of follow-up. The risk table under \code{plot(fit)} shows the numbers at risk.
  \item The log-rank test in the print compares the whole curves; see \code{\link{logrank_test}}
    for when it can miss differences.
}
A sentence for a report: \emph{"Five-year survival was 62\% (95\% CI 55 to 70\%) in arm A and 48\%
(40 to 57\%) in arm B; median survival 6.8 and 4.9 years (log-rank p = 0.01)."}

What the curve is not: \eqn{1 - \hat S(t)} is the probability of the event by \eqn{t} only when no
other event can prevent it; with competing events use \code{\link{aj}}. A difference between two
curves is not adjusted for covariates; use \code{\link{adjusted_risk}} for that.
}

\section{Assumptions and how to check them}{

\describe{
  \item{Independent censoring}{subjects censored at \eqn{t} have the same future risk as those still
    followed. It cannot be tested from the data; compare the baseline characteristics of subjects
    censored early with the others, and plot the follow-up (reverse Kaplan-Meier: \code{km()} with
    \code{1 - status}).}
  \item{One event type}{status 0/1. With several causes the estimate of "1 minus survival" is biased
    upwards; use \code{\link{aj}}.}
  \item{No delayed entry}{every subject is at risk from time 0. With late entry use
    \code{\link{hazard_np}} (cumulative hazard) or \code{\link{aj}} with \code{entry}.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{km() needs a 0/1 status; use aj() for competing risks}}{the status has values above 1.}
  \item{\code{this estimator does not support delayed entry (left truncation) yet}}{\code{Event()} has an
    \code{entry}; see Assumptions.}
  \item{\code{the left-hand side of the formula must be Event(time, status)}}{write the response with
    \code{\link{Event}}; \code{survival::Surv()} is not used by SurvX.}
  \item{\code{offset() is not supported in SurvX formulas}}{an offset has no meaning for a curve.}
  \item{\code{band: B must be a whole number >= 100}, \code{band_range must be NULL or two finite numbers}}{see
    \code{\link{aj}}.}
  \item{The median is \code{NA}}{the curve stays above 0.5 during follow-up; report the survival at
    fixed times (\code{summary(fit, times = )}) or the restricted mean (\code{\link{rmst}}).}
}
}

\section{Works with}{

\describe{
  \item{\code{print}, \code{summary}, \code{predict}, \code{plot}, \code{as.data.frame}}{see Value.}
  \item{\code{\link{logrank_test}}, \code{\link{rmst}}}{the tests and summaries of the same data (the
    log-rank test is already in the print).}
  \item{\code{\link{sx_references}(fit)}}{the sources of the estimator.}
  \item{Not meaningful}{\code{coef}, \code{vcov}, \code{logLik}, \code{AIC}, \code{residuals} and the
    prediction measures (\code{\link{assess}}, \code{\link{brier_score}}): a curve has no covariates and no
    likelihood; these stop with a message. Fit \code{\link{cox}} for a model.}
}
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}), on 81 data sets: survival at the event times and Greenwood standard errors
agree with \code{survival::survfit} to \eqn{4 \times 10^{-16}}, medians and their confidence limits
exactly, apart from a curve that stays at exactly 0.5 (see the details). In a Monte Carlo study (1000 replications, \eqn{n} = 200 to 1000) the 95\% intervals
covered 93.7 to 96.1\%. The simultaneous band (\code{band}) is the band of \code{aj()} for one event type (equal to one
minus it, to \eqn{10^{-12}}, in the tests; coverage under \code{\link{aj}}). Against \code{km.ci::km.ci} (log-transformed equal-precision and Hall-Wellner bands with an
analytic quantile; another transformation, so not equal) on 300 subjects the bands differ by at most 0.004 where the survival
is between 0.2 and 0.9, with widths 98\% of those of \code{km.ci} for both types.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Refused calls}{

\code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
\code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
}

\examples{
set.seed(1)
n <- 200
d <- data.frame(arm = rep(c("A", "B"), each = n / 2))
t <- rexp(n, ifelse(d$arm == "B", 0.15, 0.1)); cens <- runif(n, 2, 12)
d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)

fit <- km(Event(time, status) ~ arm, d)
fit                                   # medians and the log-rank test
summary(fit, times = c(1, 3, 5))      # survival at 1, 3 and 5 years
plot(fit, median = TRUE)              # curves with a risk table
head(as.data.frame(fit))
}
\references{
\emph{Estimator and variance:}
Kaplan EL, Meier P (1958). Nonparametric estimation from incomplete observations. Journal of the
  American Statistical Association 53:457-481.
Greenwood M (1926). The natural duration of cancer. Reports on Public Health and Medical Subjects
  33:1-26.

\emph{Median and its confidence interval:}
Brookmeyer R, Crowley J (1982). A confidence interval for the median survival time. Biometrics
  38:29-41.

\emph{Log-rank test in the print:}
Mantel N (1966). Evaluation of survival data and two new rank order statistics arising in its
  consideration. Cancer Chemotherapy Reports 50:163-170.

All references: \code{sx_references("km")}.
}
\seealso{
\code{\link{aj}} (competing risks), \code{\link{logrank_test}}, \code{\link{rmst}},
\code{\link{hazard_np}}, \code{\link{cox}}, \code{\link{Event}}.
}
