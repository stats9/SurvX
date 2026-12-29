\name{roc_compare}
\alias{roc_compare}
\title{Compare two ROC analyses}
\usage{
roc_compare(
  a,
  b,
  paired = NULL,
  level = 0.95,
  B = 2000L,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{a, b}{results of \code{\link{roc_curve}} with one predictor each.}

\item{paired}{\code{TRUE} when the two analyses are of the same subjects in the same order, \code{FALSE} when the
samples are independent; the default (\code{NULL}) is \code{TRUE} when both binary outcomes are identical. Two
time-dependent analyses are taken as independent, with a warning when their numbers of subjects and events agree.}

\item{level}{confidence level.}

\item{B}{number of permutations of the Venkatraman test (at least 100); 0 leaves the test out.}

\item{seed, rng}{as in \code{\link{roc_curve}}.}
}
\value{
A data frame of class \code{data.frame}: time, auc1, auc2, diff, se, lower, upper, p, and for binary outcomes
  venkatraman and venkatraman_p.
}
\description{
Difference of the areas under two ROC curves made by separate calls of \code{\link{roc_curve}}, with the test of
equal areas and, for binary outcomes, the permutation test of equal curves.
}
\details{
\strong{Use it when} the two curves come from different samples (two studies, two centres, two groups of subjects), or
from two analyses of the same subjects. \strong{Use something else when} the markers are in one data set: give them
together to \code{roc_curve(list(a = , b = ))}, which compares them directly.

For independent samples the variance of the difference is the sum of the two variances; for paired
  analyses of a binary outcome the variance of DeLong, DeLong and Clarke-Pearson (1988) with the covariance of the two
  areas is used. Time-dependent analyses are compared at their common times, for independent samples only, with the
  standard errors of the two analyses. The Venkatraman test (paired: Venkatraman and Begg 1996; independent:
  Venkatraman 2000) compares the whole curves and can reject when two areas are equal and the curves cross.
}
\examples{
set.seed(1)
y1 <- rbinom(100, 1, 0.5); x1 <- rnorm(100, y1)
y2 <- rbinom(120, 1, 0.5); x2 <- rnorm(120, 0.5 * y2)
a <- roc_curve(x1, outcome = y1, cutoff = NULL)
b <- roc_curve(x2, outcome = y2, cutoff = NULL)
roc_compare(a, b, B = 200, seed = 1)
}
\references{
DeLong ER, DeLong DM, Clarke-Pearson DL (1988). \emph{Biometrics} 44:837-845. Venkatraman ES, Begg CB (1996).
\emph{Biometrika} 83:835-848. Venkatraman ES (2000). \emph{Biometrics} 56:1134-1138.

All references: \code{sx_references("roc_compare")}.
}
\seealso{
\code{\link{roc_curve}}.
}
