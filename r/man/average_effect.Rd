\name{average_effect}
\alias{average_effect}
\title{Average treatment effect of a causal forest}
\usage{
average_effect(object, ..., subset = NULL, level = 0.95)
}
\arguments{
\item{object}{a \code{\link{causal_forest}}.}

\item{...}{not used.}

\item{subset}{logical vector or row numbers of a subgroup; default every row.}

\item{level}{level of the interval.}
}
\value{
A data frame with \code{estimate}, \code{se}, \code{lower}, \code{upper} and \code{n}.
}
\description{
The augmented inverse probability weighted (doubly robust) average of the effects, with a standard error that
respects clusters (Athey and Wager 2019).

\strong{Use it when} you want one number for the population or for a subgroup chosen before looking at the effects.

\strong{Use something else when} you want effects for single subjects (\code{predict()} of a
\code{\link{causal_forest}}) or an average effect from regression models (\code{\link{adjusted_risk}}).
}
\details{
Each row gives a score: its estimated effect plus a correction by its residual, weighted by the inverse of the estimated
probability of the treatment it received. The estimate is the mean of the scores and its standard error their standard
deviation over the square root of their number; with \code{cluster} the scores are first summed within clusters (Athey
and Wager 2019). The estimate stays consistent when the forest of effects is biased, provided the two preliminary
regressions are good enough.
}
\section{Interpreting the result}{

\code{estimate = 1.2, se = 0.3, lower = 0.6, upper = 1.8} means: on average over the rows used, the second treatment
raises the outcome (or the restricted mean survival time, or the survival probability) by 1.2 units, and values from 0.6
to 1.8 are compatible with the data. A subgroup chosen after looking at the estimated effects gives limits that are too
narrow.
}

\section{Assumptions and how to check them}{

Those of \code{\link{causal_forest}}: no unmeasured confounding, overlap (\code{plot(fit, "overlap")}), no interference,
and for censored times independent censoring. Probabilities of treatment near 0 or 1 make the estimate unstable.
}

\section{Messages and common problems}{

\describe{
  \item{\dQuote{subset must be a logical vector with one value per row, or row numbers}}{give the subgroup in one of these
    two forms.}
  \item{\dQuote{subset holds fewer than two rows}}{a standard error needs at least two.}
}
}

\section{Works with}{

The result is an ordinary data frame and can be printed, bound and plotted as such.
}

\section{Validation}{

Against \code{grf::average_treatment_effect} on 10 simulated data sets (n = 2000): errors and standard errors agree
(continuous outcome 0.0495 and 0.0494; survival 0.0157 and 0.0156; register of oracles, section 111).
}

\examples{
set.seed(1)
d <- data.frame(x1 = runif(500), x2 = runif(500), a = rbinom(500, 1, 0.5))
d$y <- d$x2 + 2 * d$a * d$x1 + rnorm(500)
f <- causal_forest(y ~ x1 + x2, d, "a", ntree = 500, seed = 1, rng = "core")
average_effect(f)
average_effect(f, subset = d$x1 > 0.5)
}
\references{
Athey S, Wager S (2019). Estimating treatment effects with causal forests: an application. Observational Studies 5:37-51.

Cui Y, Kosorok MR, Sverdrup E, Wager S, Zhu R (2023). Estimating heterogeneous treatment effects with right-censored data via causal survival forests. Journal of the Royal Statistical Society, Series B 85:179-211.

All references: \code{sx_references("average_effect")}.
}
\seealso{
\code{\link{causal_forest}}
}
