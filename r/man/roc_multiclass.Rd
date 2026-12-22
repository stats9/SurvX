\name{roc_multiclass}
\alias{roc_multiclass}
\alias{SurvXMultiROC}
\title{Area under the ROC curve for more than two classes}
\usage{
roc_multiclass(
  x,
  outcome,
  data = NULL,
  weights = NULL,
  level = 0.95,
  B = 1000L,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{x}{a matrix or data frame of the probabilities of the classes, one column per class (named like the classes, or
in the order of the levels), or one numeric marker when the classes are ordered.}

\item{outcome}{the classes: a factor, a character vector or whole numbers; or the name of a column of \code{data}.}

\item{data}{data frame holding \code{outcome} (and \code{x} given as column names).}

\item{weights}{case weights (an extension of the measure).}

\item{level}{confidence level of the bootstrap interval.}

\item{B}{number of bootstrap samples (at least 100); 0 for no interval.}

\item{seed, rng}{as in \code{\link{roc_curve}}.}
}
\value{
An S7 object of class \code{SurvXMultiROC}: \code{auc} (M, se, lower, upper), \code{pairs} (class1, class2,
  a12, a21, auc), \code{curves} (the empirical curve of every ordered pair), \code{counts} and \code{notes}.
}
\description{
The measure \eqn{M} of Hand and Till (2001): the mean over all pairs of classes of the probability that the classes
of the pair are ordered correctly.
}
\details{
\strong{Use it when} the outcome has three or more classes and a probability of every class (from a multinomial or
similar model) or one marker for ordered classes is to be judged. \strong{Use something else when} the outcome is
binary or a time to an event (\code{\link{roc_curve}}).

\eqn{A(i|j)} is the probability that a member of class \eqn{j} has a smaller probability of class \eqn{i}
  than a member of class \eqn{i} (ties one half); \eqn{A(i,j)} is the mean of \eqn{A(i|j)} and \eqn{A(j|i)}, and
  \eqn{M} the mean of \eqn{A(i,j)} over the \eqn{c(c-1)/2} pairs (Hand and Till 2001, equations 3 and 7). With one
  marker \eqn{A(i,j)} is the probability that the later class has the larger value, so values below 0.5 are possible
  (an extension). The measure does not depend on the proportions of the classes. No analytic variance is given by the
  source; the interval is the percentile bootstrap of the subjects.

\strong{Interpreting the result:} 1 means that every pair of classes is separated completely, 0.5 that there is no
separation on average. The table of pairs shows which classes are hard to tell apart.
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
y <- factor(sample(c("a", "b", "c"), 150, TRUE))
m <- rnorm(150, as.integer(y))
r <- roc_multiclass(m, y, B = 200, seed = 1)
r
plot(r)
}
\references{
Hand DJ, Till RJ (2001). \emph{Machine Learning} 45:171-186.

All references: \code{sx_references("roc_multiclass")}.
}
\seealso{
\code{\link{roc_curve}}.
}
