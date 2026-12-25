\name{hazard_plot}
\alias{hazard_plot}
\title{Fitted hazard, cumulative hazard and survival of parametric models}
\usage{
hazard_plot(
  x,
  newdata = NULL,
  type = c("hazard", "cumhaz", "survival"),
  cause = NULL,
  reference = TRUE,
  conf.int = TRUE,
  level = 0.95,
  times = NULL,
  col = NULL,
  lty = NULL,
  lwd = 2,
  title = NULL,
  subtitle = .sx_auto,
  xlab = .sx_auto,
  ylab = .sx_auto,
  caption = NULL,
  main = NULL,
  legend = TRUE,
  cex = 0.85,
  engine = c("base", "ggplot2"),
  ...
)
}
\arguments{
\item{x}{a model fitted by \code{\link{parsurv}} or by \code{\link{csc}} with a parametric
baseline, or a list of such models with the same event types, fitted to the same data. The names of the list are the names of the
curves; a model without a name is called by its distribution.}

\item{newdata}{data frame of covariate values, one curve per row; default typical values (mean of
numeric covariates, most frequent level of categorical covariates). A model with an offset
(\code{offset()}, or \code{cause_offset} of \code{\link{csc}}) needs the offset variables in
\code{newdata}; the typical values have each offset at its sample mean. Rows with missing values are refused.}

\item{type}{\code{"hazard"}, \code{"cumhaz"} or \code{"survival"} (with several causes the probability of no event of any cause).}

\item{cause}{causes to show (cause-specific models); default all. Not used with \code{type = "survival"}.}

\item{reference}{overlay the non-parametric estimate of all subjects of the first model, computed without case weights. It is a
fair check of the fitted curve without covariates, and an approximate one at typical covariate values. Interval-censored data have
the Turnbull estimate, and none for \code{type = "hazard"}.}

\item{conf.int}{draw pointwise confidence bands.}

\item{level}{confidence level.}

\item{times}{time grid, at least two different times; default 201 points up to the largest observed time.}

\item{col, lty, lwd}{colours, line types and line width of the models; colours and types are recycled. When not given, every curve has a
colour and a line type of its own; the non-parametric estimate is grey and dashed.}

\item{title, subtitle, xlab, ylab, caption}{the texts of the figure: the package text when not given (no title; the subtitle names
the quantity and the intervals), a string to replace it, \code{NULL} to remove it. \code{caption} is a note under the
figure (none by default). With several causes the texts and the legend belong to the whole figure.}

\item{main}{earlier name of \code{title}.}

\item{legend}{draw a legend.}

\item{cex}{character expansion.}

\item{engine}{\code{"base"} (default, no dependencies) or \code{"ggplot2"}, which needs \pkg{ggplot2} and returns an
ordinary \code{ggplot} object with the same content and texts.}

\item{...}{passed to \code{plot.default}.}
}
\value{
invisibly, a data frame of the plotted curves.
}
\description{
Draws the fitted hazard (or cumulative hazard, or survival) of one or several parametric models at
typical or chosen covariate values, with delta-method confidence bands, and overlays the
non-parametric estimate of the same data (\code{\link{hazard_np}}, Nelson-Aalen or
Kaplan-Meier) as a reference. Agreement of the fitted and the non-parametric curve is the visual
check of the chosen distribution.

\strong{Use it when} a parametric model (\code{\link{parsurv}}, or \code{\link{csc}} with a
parametric baseline) has been fitted and its distribution is to be checked against the data, or
several distributions are to be compared visually.
}
\section{Interpreting the plot}{

The non-parametric curve (dashed, grey) should run close to the fitted curve, inside its confidence band for most of the
range where many subjects are at risk; the bands belong to the fitted models. Systematic departures (a fitted monotone hazard where the
non-parametric one rises and falls, for example) suggest another distribution: try a log-normal
or log-logistic, or the flexible \code{"rp"} spline, and compare them with \code{AIC()}. Departures
in the far tail, where few subjects remain, matter less.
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
t <- rweibull(n, shape = 1.5, scale = 4); cens <- runif(n, 0, 8)
d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x = rnorm(n))
fits <- list(Weibull = parsurv(Event(time, status) ~ x, d),
             exponential = parsurv(Event(time, status) ~ x, d, baseline = "exponential"))
hazard_plot(fits)
hazard_plot(fits, type = "cumhaz")
}
\references{
Klein JP, Moeschberger ML (2003) Survival Analysis: Techniques for Censored and Truncated Data,
  2nd ed. Springer, Chapter 12.

Nelson W (1972) Theory and applications of hazard plotting for censored failure data.
  Technometrics 14:945-966.

Ramlau-Hansen H (1983) Smoothing counting process intensities by means of kernel functions. Annals
  of Statistics 11:453-466.

Mueller HG, Wang JL (1994) Hazard rate estimation under random censoring with varying kernels and
  bandwidths. Biometrics 50:61-76.

All references: \code{sx_references("hazard_plot")}.
}
\seealso{
\code{\link{hazard_np}}, \code{\link{dist_plot}}, \code{\link{parsurv}}, \code{\link{csc}},
\code{\link{cure}}.
}
