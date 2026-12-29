\name{partial_dependence}
\alias{partial_dependence}
\title{Partial dependence and individual conditional expectation of a forest}
\usage{
partial_dependence(
  object,
  ...,
  variable,
  times = NULL,
  cause = NULL,
  type = c("survival", "risk", "chf"),
  ngrid = 25L,
  ice = FALSE,
  max_ice = 200L
)
}
\arguments{
\item{object}{a forest of \code{\link{rforest}}.}

\item{...}{not used.}

\item{variable}{one or two covariate names.}

\item{times}{horizons of a survival forest; default the median event time.}

\item{cause}{one cause (a whole number, 1 or larger) of a competing-risks forest.}

\item{type}{\code{"survival"}, \code{"risk"} or \code{"chf"} (survival forests).}

\item{ngrid}{number of grid points of a numeric covariate.}

\item{ice}{\code{TRUE}: keep the curves of the rows (at most \code{max_ice}; one covariate).}

\item{max_ice}{largest number of rows used for the individual curves.}
}
\value{
An object of class \code{SurvXPartial} with a \code{plot()} method and \code{as.data.frame()}.
}
\description{
The prediction of the forest averaged over the rows while one covariate (or two) is set to the values of a grid
(Friedman 2001); with \code{ice = TRUE} also the curve of every row (Goldstein et al. 2015). Where the individual
curves are not parallel, the covariate interacts with others.

\strong{Use it when} you want to see the shape of the effect the forest has learnt. With strongly correlated
covariates some grid points describe rows that do not occur; read the rug of the observed values.

\strong{Use something else when} you want to rank the covariates (\code{\link{importance}},
\code{\link{min_depth}}) or the effect of a treatment with a causal reading (\code{\link{causal_forest}},
\code{\link{adjusted_risk}}).
}
\section{Interpreting the result}{

A value of 0.30 of a risk curve at \code{x = 2} is the average predicted risk if every subject of the data had the value 2
and kept the other covariates. It describes the fitted forest, not what would happen if the covariate were changed. Flat
parts at both ends are the behaviour of trees outside the dense part of the data.
}

\section{Messages and common problems}{

\describe{
  \item{\dQuote{variable must be one or two of: ...}}{the name is not a covariate of the forest.}
  \item{\dQuote{partial dependence needs complete covariates}}{grow the forest with \code{na_action = "impute"}.}
  \item{\dQuote{an unsupervised forest has no response to show; use proximity()}}{use \code{\link{proximity}}.}
}
}

\section{Works with}{

\code{print()}, \code{plot()}, \code{ggplot2::autoplot()} and \code{as.data.frame()} of the result;
\code{plot(fit, "partial")} and \code{plot(fit, "surface")} of the forest.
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
d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200))
d$y <- d$x1 + d$x2^2 + rnorm(200)
f <- rforest(y ~ x1 + x2 + x3, d, ntree = 100, seed = 1, rng = "core")
p <- partial_dependence(f, variable = "x2", ice = TRUE)
plot(p)
}
\references{
Friedman JH (2001). Greedy function approximation: a gradient boosting machine. Annals of Statistics 29:1189-1232.

Goldstein A, Kapelner A, Bleich J, Pitkin E (2015). Peeking inside the black box: visualizing statistical learning with plots of individual conditional expectation. Journal of Computational and Graphical Statistics 24:44-65.

All references: \code{sx_references("rforest")}.
}
\seealso{
\code{\link{rforest}}, \code{\link{importance}}
}
