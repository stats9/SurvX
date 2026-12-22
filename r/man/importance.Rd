\name{importance}
\alias{importance}
\title{Variable importance of a random forest}
\usage{
importance(
  object,
  ...,
  type = c("permute", "random", "anti", "conditional", "split", "holdout"),
  se = c("none", "delete_d", "subsample", "bootstrap"),
  B = 100L,
  groups = NULL,
  measure = c("default", "brier", "gmean"),
  condition = NULL,
  ensemble = TRUE,
  level = 0.95,
  seed = NULL
)
}
\arguments{
\item{object}{a forest of \code{\link{rforest}}.}

\item{...}{not used.}

\item{type}{\code{"permute"} (Breiman 2001): the values are permuted; \code{"random"} and \code{"anti"} (Ishwaran
2007): at splits of the covariate a case goes to a random or to the opposite daughter; \code{"conditional"}
(Strobl et al. 2008): permutation within cells of the other covariates; \code{"split"}: the sum of the split
statistics; \code{"holdout"} (Lu and Ishwaran 2018): error of a forest grown without the covariate minus that of
the forest.}

\item{se}{\code{"none"}; \code{"delete_d"}: delete-d jackknife; \code{"subsample"}: the subsampling estimator;
\code{"bootstrap"}: the .164 bootstrap (all of Ishwaran and Lu 2019). Each grows \code{B} further forests; the
first two on subsamples of \eqn{n^{3/4}} rows (their sec. 4.3).}

\item{B}{number of further forests of \code{se}.}

\item{groups}{optional named list of covariate names: the covariates of a group are disturbed together.}

\item{measure}{error measure. \code{"default"}: one minus Harrell's C (survival, competing risks), the mean squared
error (numbers), the misclassification (classes) or, with \code{class_rule = "rfq"} or balanced sampling, one minus
the geometric mean of the class rates. \code{"brier"}: the Brier score; for survival and competing risks the
integrated Brier score with inverse probability of censoring weights over the event times (at most 50; Graf et al.
1999; Gerds and Schumacher 2006), which measures the predicted probabilities and not only their order.
\code{"gmean"}: one minus the geometric mean of the class rates.}

\item{condition}{for \code{type = "conditional"}: a named list, the covariates that condition each covariate;
default all others.}

\item{ensemble}{\code{TRUE}: error of the disturbed ensemble; \code{FALSE}: mean over the trees (Breiman-Cutler).}

\item{level}{level of the confidence intervals.}

\item{seed}{seed of the permutations; default that of the forest.}
}
\value{
A data frame of class \code{SurvXImportance} with the columns \code{variable}, \code{outcome},
  \code{importance} and, with \code{se}, \code{se}, \code{lower}, \code{upper}; it has a \code{plot()} method.
}
\description{
The increase of the out-of-bag error when a covariate is disturbed. A value near zero or negative means that the
covariate does not help prediction; values are on the scale of the error measure.

\strong{Use it when} you want to know which covariates a forest relies on. It does not give the direction of an
effect (see \code{\link{partial_dependence}}) and is not a test.

\strong{Use something else when} you want the shape of an effect (\code{\link{partial_dependence}}), a view that does
not depend on an error measure (\code{\link{min_depth}}), or a test of a covariate in a model (\code{\link{cox}},
\code{\link{fg}}).
}
\section{Interpreting the result}{

\code{importance = 0.05} with the default error of a survival forest means that disturbing the covariate raises one minus
Harrell's C by 0.05, for example from 0.30 to 0.35. With correlated covariates each one can replace the others, so all of
them can look unimportant: disturb them together with \code{groups}. An interval that holds 0 does not show that the
covariate has no effect.
}

\section{Messages and common problems}{

\describe{
  \item{\dQuote{importance needs out-of-bag rows: ...}}{grow the forest with \code{sample = "subsample"} or
    \code{"bootstrap"}.}
  \item{\dQuote{an unsupervised forest has no response, so no error to increase; use proximity()}}{use
    \code{\link{proximity}}.}
  \item{\dQuote{se is not available for type = "split"} (or \code{"holdout"})}{choose another \code{type}.}
  \item{\dQuote{standard errors of the importance are not available with id, cluster or an ordinal response}}{use
    \code{se = "none"}.}
  \item{\dQuote{measure = "gmean" is for classes}}{it needs a factor response.}
}
}

\section{Works with}{

\code{print()}, \code{plot()} and \code{ggplot2::autoplot()} of the result; \code{plot(fit, "importance")} and
\code{plot(fit, "map")} of the forest. A causal forest has the split importance only.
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
v <- importance(f)
v
plot(v)
}
\references{
Breiman L (2001). Random forests. Machine Learning 45:5-32.

Gerds TA, Schumacher M (2006). Consistent estimation of the expected Brier score in general survival models with right-censored event times. Biometrical Journal 48:1029-1040.

Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999). Assessment and comparison of prognostic classification schemes for survival data. Statistics in Medicine 18:2529-2545.

Ishwaran H (2007). Variable importance in binary regression trees and forests. Electronic Journal of Statistics 1:519-537.

Ishwaran H, Lu M (2019). Standard errors and confidence intervals for variable importance in random forest regression, classification, and survival. Statistics in Medicine 38:558-582.

Lu M, Ishwaran H (2018). A prediction-based alternative to P values in regression models. Journal of Thoracic and Cardiovascular Surgery 155:1130-1136.

Strobl C, Boulesteix AL, Kneib T, Augustin T, Zeileis A (2008). Conditional variable importance for random forests. BMC Bioinformatics 9:307.

All references: \code{sx_references("rforest")}.
}
\seealso{
\code{\link{rforest}}, \code{\link{min_depth}}, \code{\link{partial_dependence}}
}
