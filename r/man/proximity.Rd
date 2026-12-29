\name{proximity}
\alias{proximity}
\title{Proximities of the rows of a forest}
\usage{
proximity(object, ..., oob = FALSE)
}
\arguments{
\item{object}{a forest of \code{\link{rforest}}.}

\item{...}{not used.}

\item{oob}{\code{TRUE}: only the trees in which both rows are out of bag.}
}
\value{
A symmetric \code{n x n} matrix; for an unsupervised forest of the observed rows.
}
\description{
The share of the trees in which two rows fall in the same terminal node (Breiman 2001; Shi and Horvath 2006).

\strong{Use it when} you want to see which rows the forest treats as alike, for example to cluster them.

\strong{Use something else when} you want predictions (\code{predict()} of \code{\link{rforest}}); the weights of
the training rows behind a prediction are \code{predict(type = "weights")} of a regression forest.
}
\section{Interpreting the result}{

\code{P[i, j] = 0.4}: rows \code{i} and \code{j} reach the same terminal node in 40 percent of the trees. \code{1 - P} can
be used as a distance for clustering or scaling. The values depend on \code{nodesize}: larger nodes give larger
proximities.
}

\section{Messages and common problems}{

\describe{
  \item{\dQuote{proximity() gives an n x n matrix; it is limited to 20000 rows}}{use a sample of the rows.}
}
}

\section{Works with}{

\code{stats::hclust()}, \code{stats::cmdscale()} and other functions of distances; \code{plot(fit, "proximity")}.
}

\examples{
set.seed(1)
d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200))
d$y <- d$x1 + d$x2^2 + rnorm(200)
f <- rforest(y ~ x1 + x2 + x3, d, ntree = 100, seed = 1, rng = "core")
P <- proximity(f)
dim(P)
}
\references{
Breiman L (2001). Random forests. Machine Learning 45:5-32.

Shi T, Horvath S (2006). Unsupervised learning with random forest predictors. Journal of Computational and Graphical Statistics 15:118-138.

All references: \code{sx_references("rforest")}.
}
\seealso{
\code{\link{rforest}}
}
