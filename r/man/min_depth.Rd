\name{min_depth}
\alias{min_depth}
\title{Minimal depth of the covariates of a forest}
\usage{
min_depth(object, ...)
}
\arguments{
\item{object}{a forest of \code{\link{rforest}}.}

\item{...}{not used.}
}
\value{
A data frame of class \code{SurvXDepth} with \code{variable}, \code{depth} and \code{selected}; the
  threshold is its attribute \code{threshold}.
}
\description{
The depth, averaged over the trees, at which a covariate splits a node for the first time (Ishwaran et al. 2010).
Covariates that split close to the root (small depth) matter; those below the threshold are selected.

\strong{Use it when} you want a second view of the importance that does not depend on the error measure.

\strong{Use something else when} you want the size of the loss of accuracy (\code{\link{importance}}) or the shape of
an effect (\code{\link{partial_dependence}}).
}
\section{Interpreting the result}{

Depth 0 is the root: a covariate with mean depth 1.2 is typically used in the first or second split; one with a depth
above the threshold (the mean depth expected for a covariate without effect) is not selected. The threshold is a rule of
thumb and not a test at a stated error rate.
}

\section{Messages and common problems}{

The function takes any forest of \code{\link{rforest}} and has no messages of its own.
}

\section{Works with}{

\code{print()}, \code{plot()} and \code{ggplot2::autoplot()} of the result; \code{plot(fit, "depth")} and
\code{plot(fit, "map")} of the forest; \code{summary()} of a forest lists the covariates by minimal depth.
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
min_depth(f)
}
\references{
Ishwaran H, Kogalur UB, Gorodeski EZ, Minn AJ, Lauer MS (2010). High-dimensional variable selection for survival data. Journal of the American Statistical Association 105:205-217.

All references: \code{sx_references("rforest")}.
}
\seealso{
\code{\link{rforest}}, \code{\link{importance}}
}
