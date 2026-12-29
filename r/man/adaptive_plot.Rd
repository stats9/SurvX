\name{adaptive_plot}
\alias{adaptive_plot}
\title{Figures for the analysis of an adaptive trial}
\usage{
adaptive_plot(
  x,
  engine = c("base", "ggplot2"),
  row = 1L,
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
\item{x}{the data frame returned by \code{adaptive_inference()} called with estimates and standard errors (\code{est1}, \code{se1}, ...), or by \code{adaptive_logrank()}.}

\item{engine}{\code{"base"} (default) or \code{"ggplot2"}; the ggplot2 engine returns an ordinary \code{ggplot} object that can be changed with \code{+}.}

\item{row}{for the p-value function: the row of \code{x} (one trial) to draw; default 1. No effect for hazard ratios.}

\item{title, subtitle, xlab, ylab}{texts of the figure: the default is the package text, a string replaces it, \code{NULL} removes it.}

\item{caption}{a note under the figure (a string; \code{NULL}, the default, for none).}

\item{legend, reference, interval, shade}{switch a layer of the figure off with \code{FALSE}: the legend, the reference lines, the error bars and the shaded ranges (a switch has no effect where the figure has no such layer).}

\item{...}{further arguments of \code{plot()} (base engine only).}
}
\value{
The base engine returns \code{x} invisibly; the ggplot2 engine returns a \code{ggplot} object.
}
\description{
Draws the p-value function of \code{\link{adaptive_inference}} (with the exact lower confidence bound and the median unbiased estimate marked)
or the stage-wise hazard ratios of \code{\link{adaptive_logrank}} with the repeated confidence intervals.
(The conditional power of the second stage is drawn by \code{plot()} and \code{autoplot()} of the result of \code{\link{adaptive_analysis}}; the
rejection region and the conditional error function by those of \code{\link{adaptive_design}}.)

\strong{Use it when} the results of the final analysis of an adaptive trial are to be shown, or when the confidence bound of
\code{adaptive_inference()} should be seen as the point where the p-value function meets the confidence level.
\strong{Use something else when} the trial was group-sequential without adaptation (\code{\link{monitor_plot}}), or the data frame comes
from another function (the message names the functions accepted).
}
\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\section{Interpreting the result}{

P-value function: the curve is the overall one-sided p-value of the combination test (second stage chosen after the interim data, stage-wise
ordering, Wassmer and Brannath 2016, sec. 8.1) for each hypothesised effect. It rises as the hypothesised effect grows. The square marks the exact lower
confidence bound, the effect at which the curve equals one minus the confidence level: effects below it are contradicted by the
data at that level. The diamond marks the median unbiased estimate, where the curve equals 0.5. The dotted vertical line is no effect: the trial rejects when the
curve is below the level at that line. Hazard ratios: each point is the hazard ratio implied by the cumulative log-rank statistic at the analysis;
the bars are the repeated intervals (valid at every analysis together, for any rule that sets the later stages from earlier data).
}

\section{Assumptions and how to check them}{

Those of \code{\link{adaptive_inference}} and \code{\link{adaptive_logrank}}: independent stage-wise statistics that are normal with known
standard errors, and combination weights fixed before the trial.
}

\section{Messages and common problems}{

\code{the p-value function needs the estimates}: \code{adaptive_inference()} was called with p-values. \code{'x' must be the result of ...}: another
data frame was given. \code{'row' must be one row number}: the row does not exist. The p-value function is not drawn for designs with more than two stages (stop with a message).
}

\section{Works with}{

\code{\link{adaptive_inference}}, \code{\link{adaptive_logrank}}, \code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{monitor_plot}}.
}

\section{Validation}{

The numbers drawn are those of the two functions; the figures were drawn in both engines for each kind of data frame and looked at
against the four criteria of project rule 15 (\code{r/tests/testthat/test-gs-adaptive.R}).
}

\examples{
d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5)
r <- adaptive_inference(d, est1 = 0.3, se1 = 0.2, est2 = 0.4, se2 = 0.15)
adaptive_plot(r)
a <- adaptive_logrank(c(1.1, 2.4), c(60, 160), design = d)
adaptive_plot(a, subtitle = NULL)
}
\references{
\itemize{
  \item Wassmer and Brannath (2016), ch. 8 and 9. \code{sx_references("adaptive_plot")}.
}
}
\seealso{
\code{\link{adaptive_inference}}, \code{\link{adaptive_logrank}}, \code{\link{adaptive_analysis}}, \code{\link{monitor_plot}}
}
