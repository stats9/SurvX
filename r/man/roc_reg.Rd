\name{roc_reg}
\alias{roc_reg}
\alias{SurvXROCReg}
\title{ROC curves with covariates}
\usage{
roc_reg(
  formula,
  data,
  outcome = NULL,
  time = NULL,
  status = NULL,
  approach = c("induced", "direct", "adjusted", "survival"),
  errors = c("normal", "empirical"),
  link = c("probit", "logit"),
  stratified = FALSE,
  at = NULL,
  times = NULL,
  definition = c("cumulative", "incident"),
  points = 19L,
  cluster = NULL,
  level = 0.95,
  B = 1000L,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{formula}{marker on the left, covariates on the right: \code{marker ~ age + sex}.}

\item{data}{data frame.}

\item{outcome}{binary outcome (column name or vector): 0/1, logical or a two-level factor (second level: cases).}

\item{time, status}{censored outcome (column names or vectors; status 0 = censored, 1 = event), for
\code{approach = "survival"}.}

\item{approach}{\code{"induced"}, \code{"direct"}, \code{"adjusted"} or \code{"survival"}. The default is
\code{"survival"} with \code{time} and \code{status}, otherwise \code{"induced"}.}

\item{errors}{distribution of the residuals of the location model of the marker: \code{"normal"} or
\code{"empirical"} (\code{"induced"}, \code{"direct"}, \code{"adjusted"}).}

\item{link}{link of the ROC-GLM: \code{"probit"} or \code{"logit"}.}

\item{stratified}{for \code{"adjusted"}: compare each case with the controls of the same combination of the
covariates (discrete covariates) instead of a location model.}

\item{at}{data frame of covariate values at which curves are given; default the medians of numeric covariates and
the first levels of categorical ones. Not used by \code{"adjusted"}.}

\item{times}{times of the time-dependent curves; default the quartiles of the event times.}

\item{definition}{\code{"cumulative"} (events by time t) or \code{"incident"} (events at time t).}

\item{points}{number of equally spaced false positive rates of the ROC-GLM (at least 2).}

\item{cluster}{cluster identifier (column name or vector); whole clusters are resampled.}

\item{level}{confidence level.}

\item{B}{number of bootstrap samples (at least 100); 0 for no intervals.}

\item{seed, rng}{as in \code{\link{roc_curve}}.}
}
\value{
An S7 object of class \code{SurvXROCReg}: \code{coefficients}, \code{at}, \code{curves} (at, time, fpr,
  sensitivity, lower, upper), \code{auc} (at, time, auc, se, lower, upper) and \code{notes}. \code{coef()},
  \code{predict(object, newdata)}, \code{confint()}, \code{plot()} and \code{as.data.frame()} are available.
}
\description{
ROC curves and areas of a continuous marker at given covariate values, or averaged over them: induced from location
models of the marker, by direct regression of the curve (ROC-GLM), the covariate-adjusted curve, and time-dependent
curves of censored outcomes.
}
\details{
\strong{Use it when} the accuracy of a marker depends on covariates, or the marker itself does (age, centre, sex), so
that a pooled curve is misleading. \strong{Use something else when} there are no covariates
(\code{\link{roc_curve}}), or the question is the accuracy of a model that contains the covariates.

The curve at covariate value \eqn{z} is \eqn{ROC_z(t) = S_D(S_C^{-1}(t | z) | z)}, with \eqn{S_D} and
  \eqn{S_C} the survivor functions of the marker in cases and controls. \code{"induced"} fits a linear model of the
  marker on the covariates in the controls and in the cases; with normal errors
  \eqn{ROC_z(t) = \Phi(a(z) + b \Phi^{-1}(t))} (Pepe 2003, Result 6.4), with empirical errors the distributions of
  the standardised residuals are used. \code{"direct"} models the curve itself,
  \eqn{ROC_z(t) = g(z'\beta + \gamma g^{-1}(t))}, by binary regression of the indicators that the placement value of
  a case is at most \eqn{t} (Alonzo and Pepe 2002; placement values from the location model of the controls).
  \code{"adjusted"} gives the covariate-adjusted curve of Janes and Pepe (2009), the probability that the marker of a
  case exceeds the \eqn{1 - t} quantile of the controls with the same covariates; one curve for all covariate values.
  \code{"survival"} uses a Cox model of the time on marker and covariates and a location model of the marker on the
  covariates with the empirical distribution of its residuals (Song and Zhou 2008). Intervals are percentile
  bootstrap intervals; cases and controls are resampled separately, or subjects or clusters. The analytic variance of
  Janes and Pepe is not computed. Case weights are not accepted. For \code{"survival"} the percentile intervals of
  the area covered 0.92 to 0.93 instead of 0.95 in simulations with 300 and 1000 subjects (600 samples each): they are
  slightly too narrow.

\strong{Interpreting the result:} the curve at \eqn{z} compares cases and controls who have these covariate values.
The adjusted curve is a weighted average of the covariate-specific curves over the covariates of the cases; it is not
the pooled curve, which also contains differences of the covariates between cases and controls.

\strong{Assumptions and how to check them:} a linear effect of the covariates on the location of the marker, constant
residual variation in each group (\code{"induced"}); the form of \eqn{a(z)} and of the curve (\code{"direct"});
proportional hazards and independent censoring (\code{"survival"}).

\strong{Plot.} \code{plot(x, time = NULL)} and \code{ggplot2::autoplot(x)} draw one curve per covariate value;
\code{title}, \code{subtitle}, \code{xlab}, \code{ylab} and \code{caption} replace the texts (\code{NULL} removes one),
\code{band = FALSE}, \code{legend = FALSE} and \code{reference = FALSE} switch layers off, and \code{col}, \code{lty}
and \code{lwd} set colours, line types and width.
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
n <- 200
d <- data.frame(age = rnorm(n), disease = rbinom(n, 1, 0.5))
d$marker <- 0.5 * d$age + d$disease * (1 + 0.3 * d$age) + rnorm(n)
r <- roc_reg(marker ~ age, data = d, outcome = "disease", at = data.frame(age = c(-1, 1)), B = 200,
  seed = 1)
r
plot(r)
predict(r, data.frame(age = 0))$auc
roc_reg(marker ~ age, data = d, outcome = "disease", approach = "direct", B = 0)
roc_reg(marker ~ age, data = d, outcome = "disease", approach = "adjusted", B = 0)
d$time <- rexp(n, exp(0.7 * d$marker)); d$status <- 1
roc_reg(marker ~ age, data = d, time = "time", status = "status", times = 0.5, B = 0)
}
\references{
Alonzo TA, Pepe MS (2002). \emph{Biostatistics} 3:421-432.

Janes H, Pepe MS (2009). \emph{Biometrika} 96:371-382.

Pepe MS (2003). \emph{The Statistical Evaluation of Medical Tests for Classification and Prediction}. Oxford
University Press.

Song X, Zhou XH (2008). \emph{Statistica Sinica} 18:947-965.

All references: \code{sx_references("roc_reg")}.
}
\seealso{
\code{\link{roc_curve}}, \code{\link{assess}}.
}
