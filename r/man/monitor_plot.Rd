\name{monitor_plot}
\alias{monitor_plot}
\title{Figures for the analysis of a running group-sequential trial}
\usage{
monitor_plot(
  x,
  engine = c("base", "ggplot2"),
  title = .sx_auto,
  subtitle = .sx_auto,
  xlab = .sx_auto,
  ylab = .sx_auto,
  caption = NULL,
  legend = TRUE,
  reference = TRUE,
  interval = TRUE,
  shade = TRUE,
  ...
)
}
\arguments{
\item{x}{the result of \code{\link{gs_rci}}, \code{\link{curtail_bounds}}, \code{\link{gs_derived}} or \code{\link{cond_power}}.}

\item{engine}{\code{"base"} (default) draws on the current device and returns \code{x} invisibly; \code{"ggplot2"} returns a
\code{ggplot} object (needs \pkg{ggplot2}).}

\item{title, subtitle, xlab, ylab}{texts of the figure: omitted for the package text, a string to replace it, \code{NULL} to remove it.}

\item{caption}{a note under the figure (a string; \code{NULL}, the default, for none).}

\item{legend, reference, interval, shade}{switch a layer of the figure off with \code{FALSE}: the legend, the reference lines, the error bars and the shaded ranges (a switch has no effect where the figure has no such layer).}

\item{...}{further graphical arguments of \code{plot()} (base engine only).}
}
\value{
\code{x} invisibly (base engine) or a \code{ggplot} object.
}
\description{
Draws the repeated confidence intervals of \code{\link{gs_rci}} or the intervals and reference hazard ratios of the derived tests of
\code{\link{gs_derived}} against the number of events, or the stochastic curtailment
boundaries of \code{\link{curtail_bounds}} against the number of events, in base graphics or in \pkg{ggplot2}.
}
\details{
\strong{Use it when} one wants to show, at the interim analyses of a trial, how the repeated intervals narrow around the hazard
ratio, or at which interim statistics the conditional (or predictive) power of the final test falls below \code{1 - gamma} or
rises above \code{gamma}.

\strong{Use something else when} the figure is of the boundaries of the design (\code{plot} of \code{\link{gs_design}}), of the
power against the sample size (\code{plot} of \code{\link{power_surv}}), or of the survival curves (\code{\link{cif_plot}}).

Both engines draw the same figure. The repeated-interval figure shows, for each analysis, the estimate (point) and the
repeated interval (vertical segment with end caps) for the hazard ratio on a logarithmic axis with the no-effect line at 1. The
curtailment figure shows the upper boundary (solid line, filled squares) and, when present, the lower boundary (dashed line, open
circles); lines differ by type and symbol as well as colour, so the figure survives grey-scale printing and colour-blind readers
(palette of Okabe and Ito). The text arguments follow project rule 15: the default is the package text, a string replaces it,
\code{NULL} removes it; with \code{engine = "ggplot2"} the returned \code{ggplot} object can be changed with \code{+}.
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Interpreting the result}{

Conditional power (result of \code{\link{cond_power}}): each line is the probability that the planned final test is significant given the
data so far, under one assumption about the true effect (no effect, the planned effect, the current trend, or averaged over the
uncertainty for the predictive power). A line near 1 under \dQuote{no effect} supports stopping for efficacy; near 0 under \dQuote{the planned
effect} supports stopping for futility. Derived tests: the figure of \code{\link{gs_derived}} adds dotted lines at the hazard ratios the rule compares the interval with (1 and the
alternative for the one-sided test; the alternative, 1 and its reciprocal for the two-sided test; the two margins for equivalence). The
subtitle states the decision and the analysis at which the rule stopped; analyses after that are shown for information. When two levels are
used, the second interval is dashed and drawn beside the first. Repeated intervals: an interval that excludes 1 means that the parent group-sequential test would have stopped for efficacy at that
analysis; an interval that does not exclude 1 is compatible with no effect. Intervals shorten as events accumulate. Curtailment
boundaries: an interim statistic above the upper boundary at that number of events means that the chance of a significant final
result, given the data so far, exceeds \code{gamma}; below the lower boundary (when drawn) it falls under \code{1 - gamma} for the assumed
effect. The boundaries are advisory: the trial stops by the rule of its design, not by these lines.
}

\section{Assumptions and how to check them}{

Those of the function that produced the data (\code{\link{gs_rci}}, \code{\link{curtail_bounds}}).
}

\section{Messages and common problems}{

\code{'x' must be the result of gs_rci(), curtail_bounds(), gs_derived() or cond_power()}: another object was given. \code{ggplot2 is needed}: install
\pkg{ggplot2} or use \code{engine = "base"}.
}

\section{Works with}{

\code{\link{gs_rci}}, \code{\link{gs_derived}}, \code{\link{curtail_bounds}}; the figures of a design are \code{plot()} and \code{autoplot()} of
\code{\link{gs_design}}.
}

\section{Validation}{

The figures use only the numbers of the data frame given; both engines were drawn for every kind (one- and two-sided designs,
conditional and predictive curtailment, with and without a lower boundary) and read against the four criteria of project rule 15
(\code{r/tests/testthat/test-gs-monitor.R}).
}

\examples{
d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
r <- gs_rci(d, z = c(0.8, 1.9, 2.4))
monitor_plot(r)
cb <- curtail_bounds(events = c(66, 131, 197), events_final = 263, alpha = 0.05, sides = 1,
  hr = 0.7)
monitor_plot(cb, subtitle = NULL)
}
\references{
\itemize{
  \item Jennison and Turnbull (2025), ch. 10 and 11. \code{sx_references("monitor_plot")}.
}
}
\seealso{
\code{\link{gs_rci}}, \code{\link{curtail_bounds}}, \code{\link{gs_design}}
}
