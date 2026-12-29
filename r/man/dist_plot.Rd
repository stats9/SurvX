\name{dist_plot}
\alias{dist_plot}
\title{Plots for choosing a distribution and checking a fitted model}
\usage{
dist_plot(
  x,
  data = NULL,
  cause = 1L,
  col = NULL,
  lty = NULL,
  lwd = 1.5,
  legend = TRUE,
  reference = TRUE,
  title = .sx_auto,
  subtitle = .sx_auto,
  xlab = .sx_auto,
  ylab = .sx_auto,
  caption = .sx_auto,
  cex = 0.85,
  engine = c("base", "ggplot2"),
  ...
)
}
\arguments{
\item{x}{a formula \code{Event(time, status) ~ 1} or \code{~ group}, or a model fitted by
\code{\link{parsurv}}, \code{\link{cox}} or \code{\link{csc}} (Cox or parametric baseline).}

\item{data}{a data frame, with a formula only.}

\item{cause}{the cause for competing risks data (cause-specific hazard) or for a model of \code{\link{csc}}.}

\item{col}{colours of the groups.}

\item{lty}{line types of the groups (recycled); when not given, every group has its own.}

\item{lwd}{line width of the curves.}

\item{legend}{show the legend of the groups (formula; no effect with a fitted model).}

\item{reference}{draw the line of identity (fitted model; no effect with a formula).}

\item{title, subtitle, xlab, ylab, caption}{the texts of the figure: the package text when not given, a string to replace it,
\code{NULL} to remove it (\code{xlab} and \code{ylab} then apply to every panel). \code{caption} is a note under the figure.}

\item{cex}{character expansion.}

\item{engine}{\code{"base"} (default, no dependencies) or \code{"ggplot2"}, which needs \pkg{ggplot2} and returns an
ordinary \code{ggplot} object with the same content and texts.}

\item{...}{passed to \code{plot.default}.}
}
\value{
invisibly, the plotted data.
}
\description{
With a formula: the classic linearising plots of the non-parametric (Nelson-Aalen) cumulative
hazard, by group; a straight line in a panel indicates the distribution of that panel. With a
fitted model: the Cox-Snell residual plot.

\strong{Use it when} a distribution for \code{\link{parsurv}} is to be chosen before fitting
(formula), or the overall fit of a \code{\link{parsurv}}, \code{\link{cox}} or \code{\link{csc}}
model is to be checked afterwards (fitted model). \code{\link{hazard_plot}} compares fitted and
non-parametric hazards directly; \code{\link{ph_test}} checks proportional hazards.
}
\details{
Panels for a formula, with \eqn{\hat H} the Nelson-Aalen estimate and \eqn{\hat S = e^{-\hat H}}:
\describe{
  \item{exponential}{\eqn{\hat H(t)} against \eqn{t}: a straight line through the origin.}
  \item{Weibull}{\eqn{\log \hat H(t)} against \eqn{\log t}: a straight line (slope = shape;
    parallel lines across groups indicate proportional hazards).}
  \item{log-normal}{\eqn{\Phi^{-1}(1 - \hat S(t))} against \eqn{\log t}: a straight line.}
  \item{log-logistic}{\eqn{\log\{(1 - \hat S)/\hat S\}} against \eqn{\log t}: a straight line
    (parallel lines indicate proportional odds).}
}
For a fitted model, the Nelson-Aalen cumulative hazard of the Cox-Snell residuals (with the event
indicators) is plotted against the residuals. If the model fits, the residuals behave like a
censored sample from the unit exponential distribution and the curve follows the line of identity. With delayed entry the
residual is the cumulative hazard from the entry to the end of follow-up. Case weights of the model enter the residuals through the
fit; the Nelson-Aalen estimate itself counts every subject once. Residuals that differ by rounding error only are tied, by the rule
for times (\code{timefix} of \code{\link{Event}}).

A group with events at fewer than two different times has no curve and is left out with a warning.
}
\section{Interpreting the plot}{

With a formula: look for the panel in which the points lie closest to a straight line; that
distribution is a good candidate for \code{\link{parsurv}}. Parallel lines across groups in the
Weibull panel indicate proportional hazards; in the log-logistic panel, proportional odds. With a
fitted model: Cox-Snell residuals that follow the identity line support the model; a curve that
bends away shows lack of fit, usually in the tail first.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(5)
d <- data.frame(time = rweibull(300, 1.5, 3), status = 1, arm = rep(c("A", "B"), 150))
dist_plot(Event(time, status) ~ arm, d)
dist_plot(parsurv(Event(time, status) ~ arm, d))
}
\references{
Klein JP, Moeschberger ML (2003) Survival Analysis: Techniques for Censored and Truncated Data,
  2nd ed. Springer, Sections 12.2-12.5.

Collett D (2015) Modelling Survival Data in Medical Research, 3rd ed. CRC Press, Chapter 5.

Cox DR, Snell EJ (1968) A general definition of residuals. Journal of the Royal Statistical Society,
  Series B 30:248-275.

All references: \code{sx_references("dist_plot")}.
}
\seealso{
\code{\link{hazard_plot}}, \code{\link{hazard_np}}, \code{\link{residuals.SurvX}},
\code{\link{parsurv}}.
}
