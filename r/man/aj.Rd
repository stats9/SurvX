\name{aj}
\alias{aj}
\title{Aalen-Johansen estimate of the cumulative incidence with competing risks}
\usage{
aj(
  formula,
  data,
  level = 0.95,
  variance = c("greenwood", "aalen", "ij"),
  test = c("gray", "area", "pepe_mori", "ks"),
  band = c("none", "ep", "hw"),
  band_range = NULL,
  B = 1000L,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ 1} or \code{Event(time, status) ~ group}; several
variables on the right give one set of curves per combination. \code{status}: 0 = censored,
1, 2, ..., K = cause. Delayed entry (\code{Event(time, status, entry = )}) is supported; Gray's test is then not
given (no form with delayed entry has been published); use \code{test = "area"}.
With entry a warning is given when fewer than 10 subjects are at risk at the first event time of a group: one event
there can set the survival to zero for the rest of the follow-up, and the intervals are too narrow at the earliest
times (coverage 0.90-0.93 in a Monte Carlo with left truncation).}

\item{data}{a data frame. Rows with a missing time, status or group are removed.}

\item{level}{confidence level of the intervals (default 0.95).}

\item{variance}{the form of the variance of the cumulative incidence: \code{"greenwood"} (default), the delta
method with the binomial variance of the hazard increments, as \code{survival::survfit} without delayed entry and
\code{mstate::probtrans(method = "greenwood")}; \code{"aalen"}, the delta method with the Aalen (Poisson)
variance d / Y^2 of the increments; \code{"ij"}, the infinitesimal jackknife (the form of \code{survival::survfit}
with delayed entry; identical to \code{"greenwood"} without entry).}

\item{test}{the test of equal cumulative incidence across groups: \code{"gray"} (default; Gray's test, not given
with delayed entry) or \code{"area"}, the area-between-curves test with a wild bootstrap of
\code{\link{area_test}} (two groups, one test per cause, delayed entry allowed), or \code{"pepe_mori"}, the test of
Pepe and Mori (1993) of \code{\link{pepe_mori_test}} (two groups, one test per cause, no delayed entry), or \code{"ks"}, the
Kolmogorov-Smirnov type test of Lin (1997) with the simultaneous band of the difference of the two cumulative incidences
(two groups, one test per cause, delayed entry allowed; see Details).}

\item{band}{\code{"none"} (default), or a simultaneous confidence band for the cumulative incidence of every cause
over a time range: \code{"ep"} (equal precision) or \code{"hw"} (Hall-Wellner), by multiplier resampling (see Details).
The band is added to the curves as the columns \code{band.lower.k} and \code{band.upper.k} (missing outside the
range); \code{\link{cif_plot}} does not draw it yet.}

\item{band_range}{\code{NULL} (the default range, see Details) or \code{c(from, to)}: the band is given only for the
times in this interval, and the boundary value is the quantile of the supremum over it. With \code{test = "ks"} it is the
interval of the supremum and of the band of the difference.}

\item{B, seed, rng}{resampling replications, seed and generator of \code{test = "area"} (see \code{\link{area_test}}),
of \code{test = "ks"} and of \code{band}; with \code{band} or \code{test = "ks"}, \code{B} must be at least 100 (the default 1000 is usual). Not used otherwise.}
}
\value{
An S7 object of class \code{AJFit}. Slots: \code{curves} (one data frame per group with columns
\code{time}, \code{surv}, and for every cause \eqn{k}: \code{cif.k}, \code{se.k}, \code{lower.k},
\code{upper.k}, and with \code{band} also \code{band.lower.k}, \code{band.upper.k}; the attribute \code{"band"} of
\code{curves} holds the type, the boundary values and the ranges), \code{counts} (numbers censored and per cause), \code{tests} (the test per
cause; with \code{test = "ks"} the attribute \code{"diff_band"} holds the band of the difference), \code{K} (number of causes), \code{level}, \code{entry} (or \code{NULL}) and \code{variance}.

Methods:
\tabular{ll}{
  \code{print(fit)} \tab counts and Gray's tests \cr
  \code{summary(fit, times = c(1, 3, 5))} \tab cumulative incidences with intervals at chosen
    times \cr
  \code{predict(fit, times = c(1, 3, 5))} \tab the same values as a data frame, one block per group \cr
  \code{plot(fit, ...)} \tab cumulative incidence curves (\code{\link{cif_plot}}): panels per cause,
    overlaid or stacked, with risk tables; the texts and layers are those of \code{cif_plot()} \cr
  \code{as.data.frame(fit)} \tab all curves in one data frame \cr
}
}
\description{
Estimates, without any model, the \emph{cumulative incidence} of every cause,
\eqn{F_k(t) = P(T \le t, \mathrm{cause} = k)}: the probability of having had event \eqn{k} by time
\eqn{t} when other events compete with it. One set of curves per group, with confidence intervals
and Gray's test for every cause when there are groups.

\strong{Use it when} there are competing events (status 0 = censored, 1, 2, ... = causes) and you
want to describe the risk of each cause or compare groups. It replaces "1 minus Kaplan-Meier",
which treats competing events as censoring and overestimates the risk.
\strong{Use something else when} covariates must be adjusted for: \code{\link{fg}} or
\code{\link{directcif}} (cumulative incidence) and \code{\link{csc}} (cause-specific hazards).
}
\details{
\subsection{Estimator}{
\deqn{\hat F_k(t) = \sum_{t_j \le t} \hat S(t_{j-1}) \frac{d_{kj}}{Y_j},}
with \eqn{\hat S} the Kaplan-Meier estimate of being free of all events, \eqn{d_{kj}} the number of
events of cause \eqn{k} and \eqn{Y_j} the number at risk at time \eqn{t_j} (Aalen and Johansen
1978; Kalbfleisch and Prentice 2002, Section 8.2). At every time the cumulative incidences of all
causes and \eqn{\hat S} add up to one.
}
\subsection{Difference of two groups (\code{test = "ks"})}{
For two independent groups the processes of the two groups are resampled independently (Lin 1997, Section 2, two-sample
problem, weight \eqn{K = 1} as in the example of that paper). The statistic is
\eqn{Q = \sup_t |\hat F_k^{(1)}(t) - \hat F_k^{(2)}(t)|} over the event times of cause \eqn{k} at which both groups are under
observation, between the larger of the two smallest entry times (0 without entry) and the smaller of the two largest
times, or in \code{band_range}. The p-value is \eqn{(1 + r)/(B + 1)}, with \eqn{r} the number of the \code{B} resampled suprema
that are at least \eqn{Q}; the suprema are those of \eqn{|\tilde W^{(1)} - \tilde W^{(2)}|} (the exact form of the p-value is an extension of the test of Lin 1997, as for
\code{\link{area_test}}), and the band of the difference is \eqn{\hat F^{(1)} - \hat F^{(2)} \pm q}, with \eqn{q} the
\eqn{(1-\alpha)} quantile of the suprema, cut to [-1, 1]. The band is the attribute \code{"diff_band"} of \code{tests}
(a list with \code{level}, \code{B}, the boundary values \code{q}, the group names and the data frame \code{curves} with
columns \code{cause}, \code{time}, \code{diff}, \code{lower}, \code{upper}). The band has the same level as the intervals.
The printed column "band of the difference" is \eqn{q}: one value for all times. If \eqn{Q > q}, the band leaves out 0 at some time, that is, the
curves differ; if not, 0 is inside the band at every time. An interval for the difference at one chosen time is narrower as a rule.
}
\subsection{Simultaneous band}{
With \code{band}, the process \eqn{\sqrt{n}\{\hat F_k(t) - F_k(t)\}} is approximated by resampling: the martingale
increments of its representation are replaced by standard normal multipliers times the counting-process jumps of the
subjects, the data being kept fixed (Lin 1997; validity: Beyersmann, Di Termini and Pauly 2013; with delayed entry:
Dobler, Beyersmann and Pauly 2017). With \eqn{\phi(x) = \log\{-\log(1-x)\}} and a weight \eqn{g}, the boundary
value \eqn{q} is the \eqn{(1-\alpha)} quantile over the \code{B} draws of
\eqn{\sup_t |g(t)\phi'(\hat F_k(t))\tilde W(t)|}, and the band is
\eqn{1 - (1 - \hat F_k)^{\exp(\pm q / (\sqrt{n} |g|))}}. The weights are \eqn{g_1 = \log(1 - \hat F_k)/\hat\sigma}
(\code{"ep"}, equal precision) and \eqn{g_2 = \log(1 - \hat F_k)/(1 + \hat\sigma^2)} (\code{"hw"}, Hall-Wellner), with
\eqn{\hat\sigma^2 = n\,\widehat{var}(\hat F_k)/(1 - \hat F_k)^2}. The default range runs from the first to the last
event of the cause; for \code{"ep"} it is further restricted to the times with
\eqn{0.15 \le \hat\sigma^2/(1 + \hat\sigma^2) \le 0.85}. Lin (1997, Section 2) used 0.01 and 0.99; with those limits the
coverage in his own simulation setting was 86 to 88\% at \eqn{n} = 100 to 200, with 0.15 and 0.85 93 to 95\% (ADR-032). The integrand of the process is the
exact derivative of the Aalen-Johansen estimator with respect to the hazard increments (the same as in
\code{\link{area_test}}); in continuous time it is the integrand of Lin (1997), and with ties or few subjects at risk it
differs from the printed continuous form (an extension, checked by an independent implementation and by the coverage
study under Validation).
}
\subsection{Variance and intervals}{
Delta-method variance (Marubini and Valsecchi 1995, Section 10.3; Andersen et al. 1993, Section IV.4) in the form chosen by
\code{variance}: Greenwood, Aalen, or the infinitesimal jackknife. With delayed entry the risk set at \eqn{t} holds the subjects
with entry < \eqn{t} <= time. The confidence interval is
computed on the complementary log-log scale, \eqn{\hat F^{\exp(\pm z\,se / (\hat F \log \hat F))}},
which keeps it inside (0, 1) and behaves well for small incidences.
}
}
\section{Interpreting the result}{

\itemize{
  \item \eqn{\hat F_k(t)} is the estimated proportion of subjects who have had cause \eqn{k} by time
    \eqn{t}, in a population where the other causes also occur. It depends on the competing
    causes: if fewer patients die of other causes, more can have cause \eqn{k}.
  \item Gray's test in the print compares the cumulative incidence of each cause across groups
    (see \code{\link{gray_test}}).
}
A sentence for a report: \emph{"The 5-year cumulative incidence of relapse was 24\% (95\% CI 19 to
30\%), and of death without relapse 11\% (8 to 15\%) (Aalen-Johansen estimator)."}

What the curve is not: \eqn{\hat F_k(t)} is not the risk of cause \eqn{k} in a world without the
other causes (that quantity needs untestable assumptions); and a difference between groups is not
adjusted for covariates (use \code{\link{adjusted_risk}}). The column \code{surv} is the probability
of being free of every event, so \code{surv} plus all \code{cif.k} equals one.
}

\section{Assumptions and how to check them}{

\describe{
  \item{Independent censoring}{censoring is unrelated to the risk of every cause. It cannot be tested;
    compare early-censored subjects with the others.}
  \item{Delayed entry}{with \code{entry}, subjects entering at \eqn{t} have the same future risks as
    those already under observation (quasi-independent truncation). Small risk sets at the first event
    times make the curve unstable; the function warns (see Messages).}
  \item{Causes coded consistently}{status 1, ..., K for the causes and 0 for censoring; a cause that
    never occurs in the data gives a curve at zero.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\code{delayed entry: only n subject(s) at risk at the first event time}}{see the argument
    \code{formula}; start the analysis later (\code{\link{landmark}}) or report from a later time.}
  \item{\code{test = "area" needs exactly two groups}, \code{test = "pepe_mori" needs exactly two groups}}{the two
    tests compare two curves; Gray's test (default) takes several groups.}
  \item{\code{test = "pepe_mori" is not defined with delayed entry}}{use \code{test = "area"} or \code{test = "ks"}.}
  \item{\code{test = "ks" needs exactly two groups}, \code{test = "ks": B must be a whole number >= 100}}{the band of the
    difference is for two groups; the boundary value is a quantile of \code{B} suprema.}
  \item{missing test and band for a cause with \code{test = "ks"}}{nobody is under observation in one of the groups at any
    event time of the cause in the range.}
  \item{No Gray's test in the print}{the data have delayed entry: Gray's test has no published form
    with entry.}
  \item{\code{no events}}{the data contain no event of any cause.}
  \item{\code{band: B must be a whole number >= 100}, \code{band_range must be NULL or two finite numbers}}{the boundary
    value is a quantile of \code{B} suprema; give the interval as \code{c(from, to)} with \code{from < to}.}
  \item{band columns all missing for a cause}{no event of that cause in the group, or the estimate never lies strictly
    between 0 and 1 on the range; the band is not defined there.}
}
}

\section{Works with}{

\describe{
  \item{\code{print}, \code{summary}, \code{predict}, \code{plot}, \code{autoplot}, \code{as.data.frame}}{see Value.}
  \item{\code{\link{cif_plot}}, \code{\link{cif_data}}}{the curves of the fit, with options for the panels.}
  \item{\code{\link{gray_test}}, \code{\link{area_test}}, \code{\link{pepe_mori_test}},
    \code{\link{fixed_time_test}}}{tests between groups on the same data.}
  \item{\code{\link{rmtl}}, \code{\link{landmark}}}{the restricted mean time lost and the dynamic
    (landmark) version of the same estimator.}
  \item{\code{\link{sx_references}(fit)}}{the sources.}
  \item{Not meaningful}{\code{coef}, \code{vcov}, \code{logLik}, \code{residuals} and the prediction
    measures: a nonparametric curve has no covariates or likelihood; fit \code{\link{fg}} or
    \code{\link{csc}} for a model.}
}
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}), on 82 data sets: cumulative incidences agree with \code{cmprsk::cuminc} and
with the multi-state \code{survival::survfit} to \eqn{10^{-14}}, and Gray's statistics with
\code{cuminc} to \eqn{10^{-11}}. In the tests of \code{landmark()} (simulated data, with and without ties) the Greenwood
standard errors equal those of \code{survfit} (no entry) and of \code{mstate} (\code{"greenwood"} settings, with and without
entry) to \eqn{10^{-15}}, and \code{"ij"} equals those of \code{survfit} with delayed entry to \eqn{10^{-16}}. In a Monte Carlo study (1000 replications, \eqn{n} = 200
to 1000) the 95\% intervals covered 93.6 to 95.6\%. Simultaneous bands (\code{validation/aj_band}): equal to an
independent implementation of the process to \eqn{10^{-10}} given the boundary value, whose boundary values agree within
the Monte Carlo error; coverage over the whole range in the setting of Lin (1997) (1000 replications of 1000 draws,
\eqn{n} = 100 and 200, 43 and 24\% censoring): Hall-Wellner 93.8 to 95.4\%, equal precision with the default range
93.2 to 95.2\% (with the limits 0.01 and 0.99 of Lin (1997): 86.5 to 88.2\% at \eqn{n} = 100 and 200, 92.5 to 92.8\% at 500); no oracle for the band of the cumulative incidence exists in the packages tried.
Band of the difference and test \code{"ks"} (\code{validation/aj_diff_band}): the statistic and the differences equal an independent implementation (own
Aalen-Johansen estimates and prefix sums of the printed coefficients) to \eqn{10^{-15}}, and its boundary value and p-value
agree within the Monte Carlo error; in a coverage study the 95\% band of the difference over the whole range covered 94.5 to 96.1\% and the size of the test was 3.8 to 5.3\%. No other package gives a band for a difference of cumulative incidences.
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
n <- 300
d <- data.frame(arm = rep(c("A", "B"), each = n / 2))
t1 <- rexp(n, ifelse(d$arm == "B", 0.06, 0.1))   # relapse
t2 <- rexp(n, 0.04)                               # death without relapse
cens <- runif(n, 2, 10)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))

fit <- aj(Event(time, status) ~ arm, d)
fit                                  # Gray's test for each cause
summary(fit, times = c(1, 3, 5))
plot(fit)

# a Hall-Wellner band for the cumulative incidence of both causes
# (columns band.lower.k, band.upper.k)
fb <- aj(Event(time, status) ~ arm, d, band = "hw", B = 500, seed = 1, rng = "core")
fb
head(as.data.frame(fb)[, c("group", "time", "cif.1", "band.lower.1", "band.upper.1")])
}
\references{
\emph{Estimator:}
Aalen OO, Johansen S (1978). An empirical transition matrix for non-homogeneous Markov chains
  based on censored observations. Scandinavian Journal of Statistics 5:141-150.
Kalbfleisch JD, Prentice RL (2002). The Statistical Analysis of Failure Time Data, 2nd ed.
  Wiley, Section 8.2.

\emph{Variance:}
Marubini E, Valsecchi MG (1995). Analysing Survival Data from Clinical Trials and Observational
  Studies. Wiley, Section 10.3.
Andersen PK, Borgan O, Gill RD, Keiding N (1993). Statistical Models Based on Counting Processes.
  Springer, Section IV.4.

\emph{Gray's test in the print:}
Gray RJ (1988). A class of K-sample tests for comparing the cumulative incidence of a competing
  risk. Annals of Statistics 16:1141-1154.

\emph{Why not 1 minus Kaplan-Meier:}
Putter H, Fiocco M, Geskus RB (2007). Tutorial in biostatistics: competing risks and multi-state
  models. Statistics in Medicine 26:2389-2430.

\emph{Simultaneous bands:}
Lin DY (1997). Non-parametric inference for cumulative incidence functions in competing risks studies.
  Statistics in Medicine 16:901-910.
Beyersmann J, Di Termini S, Pauly M (2013). Weak convergence of the wild bootstrap for the Aalen-Johansen estimator of the
  cumulative incidence function of a competing risk. Scandinavian Journal of Statistics 40:387-402.
Dobler D, Beyersmann J, Pauly M (2017). Non-strange weird resampling for complex survival data. Biometrika 104:699-711.

All references: \code{sx_references("aj")}.
}
\seealso{
\code{\link{cif_plot}}, \code{\link{gray_test}}, \code{\link{fg}}, \code{\link{csc}},
\code{\link{km}}, \code{\link{Event}}.
}
