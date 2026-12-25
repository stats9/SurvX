\name{causal_forest}
\alias{causal_forest}
\title{Causal forests: effects of a treatment that differ between subjects}
\usage{
causal_forest(
  formula,
  data,
  treatment,
  horizon = NULL,
  target = c("rmst", "survival"),
  ntree = 2000L,
  mtry = NULL,
  nodesize = 5L,
  sample_fraction = 0.5,
  honesty = TRUE,
  bags = 20L,
  propensity = NULL,
  cluster = NULL,
  nuisance_trees = 500L,
  threads = 1L,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{formula}{response \code{~} covariates (not the treatment).}

\item{data}{a data frame.}

\item{treatment}{name of the treatment column: 0/1, logical, or two levels (the first is the control).}

\item{horizon, target}{for \code{Event()} responses: the time, and \code{"rmst"} (restricted mean survival time) or
\code{"survival"} (probability of surviving beyond it).}

\item{ntree, nuisance_trees}{number of trees of the causal forest and of the preliminary regressions.}

\item{mtry, nodesize, sample_fraction, honesty, bags}{as in \code{\link{rforest}}; the little bags give the variance.
In the causal forest each daughter of a split keeps at least \code{nodesize} rows of each treatment group (Wager
and Athey 2018); \code{honesty} refers to this forest, the preliminary regressions are always honest.}

\item{propensity}{optional known probabilities of treatment (randomised trial), above 0 and below 1: one number, or one
for each row.}

\item{cluster}{cluster of every row.}

\item{threads, seed, rng}{as in \code{\link{rforest}}.}
}
\value{
An object of class \code{SurvXCausalForest} with \code{predict()}, \code{\link{average_effect}},
  \code{\link{importance}} and \code{plot()}.
}
\description{
Estimates the effect of a two-valued treatment given the covariates, \eqn{\tau(x)}, with a causal forest (Athey,
Tibshirani and Wager 2019). With a numeric or 0/1 response the effect is a difference of means; with
\code{Event(time, status)} a causal survival forest (Cui et al. 2023) estimates the difference of the restricted mean
survival time, or of the survival probability, at \code{horizon}. Outcome and treatment are first regressed on the
covariates (out of bag), which makes the estimate insensitive to small errors of these regressions.

\strong{Use it when} you ask for whom a treatment works. The causal reading needs that the covariates hold every
confounder, that every subject could have received either treatment, and no interference between subjects.
For one average effect with a model of your choice see \code{\link{adjusted_risk}}.

\strong{Use something else when} you want predictions and not effects (\code{\link{rforest}}), an average effect from
regression models or weighting (\code{\link{adjusted_risk}}), or separable effects with competing events
(\code{\link{separable_effects}}).
}
\details{
The outcome \eqn{Y} and the treatment \eqn{W} are first predicted from the covariates alone, \eqn{m(x)} and \eqn{e(x)};
the forest is then grown on the residuals, each split chosen to separate subjects with different effects (Athey et al.
2019, sec. 6), and \eqn{\tau(x)} solves the residual-on-residual regression with the neighbourhood weights of the forest.
For censored times the doubly robust score of Cui et al. (2023) is used, with survival and censoring forests.
}
\section{Interpreting the result}{

An effect of 2 means that the outcome of a subject with these covariates is higher by 2 units with the second level of
the treatment than with the first; with \code{target = "rmst"} a number of time units lived event-free before
\code{horizon}; with \code{target = "survival"} a difference of probabilities (0.05 is 5 percentage points). A positive
number is good or bad according to the meaning of the outcome. The effect of one subject is never observed: the numbers
are averages over similar subjects, their limits are wide, and a ranking of subjects should be checked in groups,
\code{plot(fit, "groups")}.
}

\section{Assumptions and how to check them}{

\describe{
  \item{No unmeasured confounding}{cannot be checked from the data; it rests on the design and the choice of covariates.}
  \item{Overlap}{every subject could have had either treatment: \code{plot(fit, "overlap")} shows the estimated
    probabilities, which must stay away from 0 and 1.}
  \item{No interference and one version of each treatment}{a matter of the design.}
  \item{Independent censoring given covariates and treatment}{for \code{Event()} responses; and every subject has a
    positive probability of being uncensored at \code{horizon}.}
}
}

\section{Messages and common problems}{

\describe{
  \item{\dQuote{the treatment must have exactly two values}}{compare two groups at a time.}
  \item{\dQuote{the treatment must not be among the covariates}}{remove it from the formula.}
  \item{\dQuote{estimated probabilities of treatment equal to 0 or 1: the arms do not overlap; ...}}{restrict the data to
    subjects who could receive either treatment, or give \code{propensity} for a randomised trial.}
  \item{\dQuote{horizon is beyond the follow-up}, \dQuote{no event before the horizon}}{choose a horizon inside the
    observed times.}
  \item{\dQuote{causal_forest() takes one event type; ...}}{for competing risks use
    \code{adjusted_risk(method = "aiptw")}.}
  \item{\dQuote{propensity must be probabilities between 0 and 1: ...}}{give one number or one for each row.}
}
}

\section{Works with}{

\code{predict()}, \code{\link{average_effect}}, \code{\link{importance}} (split statistics), \code{plot()},
\code{ggplot2::autoplot()}, \code{summary()}, \code{as.data.frame()}, \code{update()}, \code{nobs()}, \code{formula()},
\code{model.matrix()}. Refused with a message: \code{coef()}, \code{vcov()}, \code{confint()}, \code{logLik()},
\code{residuals()}, \code{simulate()}; the evaluators of predicted risks do not apply to effects.
}

\section{Validation}{

Against \code{grf} 2.6.1 on 10 simulated data sets with known effects (n = 2000): mean squared error of the effects 0.0267
in both packages for a continuous outcome and 0.0021 for survival, coverage of the 95 percent intervals 0.90 to 0.91 here
and 0.89 to 0.90 there, average effects equal within their standard errors (register of oracles, section 111).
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
d <- data.frame(x1 = runif(500), x2 = runif(500), a = rbinom(500, 1, 0.5))
d$y <- d$x2 + 2 * d$a * d$x1 + rnorm(500)
f <- causal_forest(y ~ x1 + x2, d, "a", ntree = 500, seed = 1, rng = "core")
f
head(predict(f, se.fit = TRUE)$fit)
plot(f)
}
\references{
Athey S, Tibshirani J, Wager S (2019). Generalized random forests. Annals of Statistics 47:1148-1178.

Athey S, Wager S (2019). Estimating treatment effects with causal forests: an application. Observational Studies 5:37-51.

Breiman L (2001). Random forests. Machine Learning 45:5-32.

Cui Y, Kosorok MR, Sverdrup E, Wager S, Zhu R (2023). Estimating heterogeneous treatment effects with right-censored data via causal survival forests. Journal of the Royal Statistical Society, Series B 85:179-211.

Wager S, Athey S (2018). Estimation and inference of heterogeneous treatment effects using random forests. Journal of the American Statistical Association 113:1228-1242.

All references: \code{sx_references("causal_forest")}.
}
\seealso{
\code{\link{average_effect}}, \code{\link{rforest}}, \code{\link{adjusted_risk}}
}
