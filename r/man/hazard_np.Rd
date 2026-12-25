\name{hazard_np}
\alias{hazard_np}
\title{Non-parametric hazard: Nelson-Aalen and kernel-smoothed hazard rate}
\usage{
hazard_np(
  formula,
  data,
  smooth = TRUE,
  bw = NULL,
  boundary = TRUE,
  level = 0.95,
  grid = 201L,
  conf.type = c("linear", "log")
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ 1} or \code{~ group};
\code{Event(time, status, entry = entry)} for delayed entry. With status 1, 2, ... one set of
curves per cause.}

\item{data}{a data frame.}

\item{smooth}{\code{TRUE} (default): also compute the kernel-smoothed hazard rate.}

\item{bw}{bandwidth of the smoother, in time units. \code{NULL} (default) chooses it by
cross-validation, separately for every curve. A larger bandwidth gives a smoother but more biased
curve; try a few values if the automatic choice looks too wiggly or too flat. With \code{boundary = TRUE} it can be at
most half of the last event time of every curve.}

\item{boundary}{\code{TRUE} (default): boundary kernels near the ends of follow-up, so that the
estimate is not biased downwards at time zero. \code{FALSE}: the plain kernel everywhere, whose estimate within one
bandwidth of time zero and of the last event time is too small.}

\item{level}{confidence level of the pointwise intervals.}

\item{grid}{number of time points at which the smoothed hazard is computed (at most 1000000).}

\item{conf.type}{the pointwise intervals of the smoothed hazard: \code{"linear"} (default),
\eqn{\hat h \pm z\, \mathrm{se}} cut at 0, or \code{"log"}, \eqn{\hat h \exp(\pm z\, \mathrm{se}/\hat h)} (both
Klein and Moeschberger 2003, sec. 6.2). See Details. The limits of the cumulative hazard are always on the log scale.}
}
\value{
An S7 object of class \code{HazardFit}: \code{fit@cumhaz} and \code{fit@hazard} are lists of data
frames (one per group and cause) with the estimates and limits; \code{fit@bandwidth} holds the
bandwidths. Methods: \code{print}; \code{summary(fit, times)}, the numbers at risk and the cumulative hazard with its
limits at the given times (default: about five round times over the follow-up); \code{as.data.frame(fit, type)}, all
curves in one data frame, with \code{type = "hazard"} (default) or \code{"cumhaz"}; and
\code{plot(fit, type = c("hazard", "cumhaz"))}.
}
\description{
Estimates, without any model, the cumulative hazard (Nelson-Aalen) and the hazard rate itself
(kernel smoothing), for every group and, with competing risks, for every cause (cause-specific
hazards). Delayed entry is allowed.

\strong{Use it when} you want to see the \emph{shape} of the hazard over time (rising, falling,
peaking), to choose a parametric distribution for \code{\link{parsurv}} or \code{\link{csc}}, to
check a fitted parametric model (\code{\link{hazard_plot}} overlays both), or when there is
delayed entry and \code{\link{km}} cannot be used.

\strong{Use something else when} survival probabilities are the quantity of interest
(\code{\link{km}}, or \code{\link{aj}} for cumulative incidences with competing risks), when
covariates must be adjusted for (\code{\link{cox}}, \code{\link{parsurv}}, \code{\link{csc}}), or
when the times are interval-censored (\code{\link{turnbull}}).
}
\details{
The cumulative hazard is \eqn{\hat H(t) = \sum_{t_j \le t} d_j / Y_j} with variance
\eqn{\sum d_j / Y_j^2}; limits on the log scale. The smoothed hazard is
\eqn{\hat h(t) = b^{-1}\sum_j K((t - t_j)/b)\, d_j / Y_j} with the Epanechnikov kernel and, within
one bandwidth of either end of follow-up, the boundary kernels of Mueller and Wang (1994), so the
estimate is not biased downwards at time zero. Its variance is \eqn{b^{-2}\sum_j K^2 d_j / Y_j^2};
limits by \code{conf.type}. The linear limits stay bounded (at most about \eqn{(1 + z)} times the estimate where the
kernel weights are positive); the log limits have coverage somewhat closer to nominal in small samples but their upper
bound can be many orders of magnitude above the estimate where that is close to 0. In a simulation with Weibull times
(\code{validation/hazard_interval}), coverage of the smoothed hazard at 95\% was 0.91 to 0.93 (linear) and 0.95 to
0.96 (log) with 60 subjects, and 0.94 to 0.95 for both with 1000. The smoothed hazard is shown up to the last event time with at least
max(10, 10\% of the initial risk set) subjects at risk; beyond it the estimate rests on a handful of
subjects. The bandwidth \eqn{b} is chosen on that range from 40 values (1/50 to 1/2 of it) as the
largest local minimiser of the least-squares cross-validation criterion of Patil (1993), which is
far more stable than its global minimiser (Hall and Marron 1991), unless \code{bw} is given.
}
\section{Interpreting the result}{

The hazard \eqn{h(t)} is the instantaneous event rate among subjects still at risk, in events per
unit of time (0.05 per year: about 5 events per 100 person-years at that time). Its shape guides
the choice of distribution: constant (exponential), monotone (Weibull, Gompertz), rising then
falling (log-normal, log-logistic), or more complex (\code{"rp"} spline). The cumulative hazard is
easier to estimate and its slope is the hazard. The intervals of the smoothed hazard are wide in
the tails; do not over-interpret wiggles there.
}

\section{Assumptions and how to check them}{

Censoring (and delayed entry) independent of the event time within each group, as for
\code{\link{km}}. The kernel estimate also assumes that the hazard is smooth on the scale of the
bandwidth; a jump in the hazard (a change of treatment at a fixed time, for example) is blurred over
one bandwidth. Compare a few bandwidths (\code{bw}) to see which features are stable.
}

\section{Messages and common problems}{

\itemize{
  \item Warning "the smoothed hazard is zero or negative at some times": where no event lies within one bandwidth the estimate
    is 0, and a boundary kernel can make it slightly negative when events are few. The limits are \code{NA} there. Read
    these parts of the curve as not estimable and consider a larger \code{bw}, fewer groups or \code{type = "cumhaz"}. With
    \code{conf.type = "log"} a very small positive estimate next to such a time has very wide limits.
  \item "the left-hand side of the formula must be Event(time, status)"; interval-censored data
    (\code{Interval()}) are refused with a pointer to \code{\link{turnbull}}.
  \item Warning "with conf.type = \"log\" the upper limit is more than 100 times the estimate": the estimate is small next to its
    standard error at some times, so the log limits there say nothing (the formula gives them; it is not an error of the program);
    use \code{conf.type = "linear"}, whose upper limit is at most \eqn{\hat h + z\,\mathrm{se}}, or a larger \code{bw}.
  \item "bw must be at most half of the last event time with boundary = TRUE": the boundary kernels of the two ends of
    follow-up would overlap, and the estimate would be far too small. Give a smaller \code{bw}, or \code{boundary = FALSE}.
  \item "there are no events in the data": neither quantity can be estimated.
  \item A group or cause with fewer than two event times, or whose first event time is 0 and whose risk set is small
    afterwards, has a cumulative hazard but no smoothed hazard; \code{plot(fit)} then stops with "nothing to plot" if no
    curve could be smoothed, and \code{plot(fit, type = "cumhaz")} draws the cumulative hazard.
  \item \code{predict()}, \code{coef()} and the other generics of a regression model stop with a message.
}
}

\section{Works with}{

\code{print}, \code{summary}, \code{as.data.frame}, \code{plot}, \code{\link{hazard_plot}} (which overlays the same estimate on fitted
parametric models), \code{\link{dist_plot}}, and \code{sx_references(fit)}. It is a description of
the data, not a model: \code{predict}, \code{\link{assess}} and the other evaluators refuse it with
a message.
}

\section{Validation}{

In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
\code{validation}), the Nelson-Aalen cumulative hazard agrees with
\code{survival::survfit(..., ctype = 1)} to rounding error (\eqn{10^{-15}}) on 81 data sets.
At a given bandwidth the smoothed hazard agrees with \code{muhaz::muhaz} (boundary kernels at both ends or none) to
\eqn{10^{-15}} without tied times; \code{muhaz} takes tied events one after the other and replaces negative estimates by 0,
and agrees when both are repeated. Its own global bandwidth is much smaller (median 0.08 against 0.67 with 200
subjects and a Weibull hazard, where the integrated squared error of the estimate was 7 times larger), because its pilot estimate is
little smoothed. The standard errors and limits have no counterpart there.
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
d <- data.frame(time = rweibull(300, 1.5, 3), status = 1, arm = rep(c("A", "B"), 150))
hz <- hazard_np(Event(time, status) ~ arm, d)
hz                                # bandwidths chosen
plot(hz)                          # a rising hazard: Weibull with shape > 1
plot(hz, type = "cumhaz")
summary(hz, times = 1:3)          # cumulative hazard at 1, 2 and 3
head(as.data.frame(hz))           # the smoothed curves as a table

## a fixed, wider bandwidth for a smoother curve
plot(hazard_np(Event(time, status) ~ 1, d, bw = 1.5))
}
\references{
Nelson W (1972) Theory and applications of hazard plotting for censored failure data.
  Technometrics 14:945-966.

Aalen O (1978) Nonparametric inference for a family of counting processes. Annals of Statistics
  6:701-726.

Ramlau-Hansen H (1983) Smoothing counting process intensities by means of kernel functions.
  Annals of Statistics 11:453-466.

Mueller HG, Wang JL (1994) Hazard rate estimation under random censoring with varying kernels and
  bandwidths. Biometrics 50:61-76.

Patil PN (1993) On the least squares cross-validation bandwidth in hazard rate estimation. Annals
  of Statistics 21:1792-1810.

Hall P, Marron JS (1991) Local minima in cross-validation functions. Journal of the Royal
  Statistical Society, Series B 53:245-252.

All references: \code{sx_references("hazard_np")}.
}
\seealso{
\code{\link{hazard_plot}} (fitted against non-parametric), \code{\link{dist_plot}}, \code{\link{km}},
\code{\link{parsurv}}.
}
