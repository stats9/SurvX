\name{sim_covariates}
\alias{sim_covariates}
\alias{sim_normal}
\alias{sim_binary}
\alias{sim_uniform}
\alias{sim_categorical}
\alias{sim_fixed}
\title{Covariate specifications for \code{sim_surv}}
\usage{
sim_normal(mean = 0, sd = 1)

sim_binary(p, formula = NULL, coef = NULL)

sim_uniform(min = 0, max = 1)

sim_categorical(levels, prob = NULL)

sim_fixed(values)
}
\arguments{
\item{mean, sd}{mean and standard deviation of the normal distribution (\code{sd > 0}).}

\item{p}{probability of the value 1 (\code{0 <= p <= 1}); with \code{formula}, the probability when every covariate of the formula is
zero (\code{0 < p < 1}).}

\item{formula}{for \code{sim_binary()}: a one-sided formula of other covariates of the same list, which makes the value depend on them
through a logistic model, for example the assignment of a treatment in an observational study; \code{NULL} (default) draws it
independently with probability \code{p}.}

\item{coef}{for \code{sim_binary()} with \code{formula}: the log odds ratios, one per column of its design matrix (without intercept).}

\item{min, max}{limits of the uniform distribution (\code{min < max}).}

\item{levels}{the labels of the categories, in the order of their probabilities (at least two); a single whole number \eqn{L \ge 2}{L >= 2}
(at most 1000000) gives the labels \code{"1"}, ..., \code{"L"}. The first level is the reference level of a model (project rule 4).}

\item{prob}{probabilities of the categories (sum 1); default equal probabilities.}

\item{values}{the covariate values, one per subject (the length must equal \code{n}): a factor, or logical, character or finite numeric values.}
}
\value{
A specification object (class \code{sx_simcov}) to be placed in the list \code{covariates} of \code{\link{sim_surv}}.
}
\description{
Constructors of the marginal distributions accepted by the argument \code{covariates} of \code{\link{sim_surv}}.
\code{sim_normal()}, \code{sim_binary()}, \code{sim_categorical()} and \code{sim_uniform()} are drawn by the core; \code{sim_fixed()}
reuses given values.

\strong{Use it when} the covariates of simulated data should be drawn from a distribution instead of being supplied as a data frame.
\strong{Use something else when} the covariates already exist as data (give them as \code{data} to \code{\link{sim_surv}}) or have a
distribution that is not offered here (give a function of \code{n} as the element of \code{covariates}).
}
\section{Details}{

Covariates are drawn independently, or with a Gaussian copula when \code{cor} is given to \code{\link{sim_surv}} (an extension, project rule 10(c), checked by simulation).
The uniform numbers behind every draw come from the random-number source of the core (ADR-008), one seed per subject, so that with
\code{rng = "core"} the covariates of the first \eqn{m} subjects do not depend on \code{n}.
A binary covariate with a \code{formula} has
\deqn{P(A = 1 | z) = expit\{logit(p) + \gamma' z\},}{P(A = 1 | z) = expit(logit(p) + gamma'z),}
the logistic model of the probability of treatment of Robins, Hernan and Brumback (2000). Such covariates are drawn after all the others,
in the order of the list, each from its own stream, so adding one does not change the values of the other covariates; a formula may use a
covariate without a formula and one with a formula that stands earlier in the list. They take no part in \code{cor}: their dependence
is the one given by the formula.
}

\section{Interpreting the result}{

A binary covariate takes the values 0 and 1, a categorical one is a factor with the given levels; a normal, uniform or fixed one is numeric.
}

\section{Assumptions}{

Independence between covariates unless \code{cor} is given to \code{sim_surv} or a \code{formula} to \code{sim_binary()}.
}

\section{Messages}{

A parameter outside its range stops with a message that names the covariate. \code{sim_binary()} also stops for \code{coef} without
\code{formula}, a formula that is not one-sided, \code{p} of 0 or 1 with a formula, or coefficients that are not finite.
}

\section{Works with}{

\code{\link{sim_surv}} (the only consumer); the data it returns go to every model function of the package.
}

\section{Validation}{

Moments and frequencies against the specification, and the Gaussian-copula correlation, in \code{test-simulate.R}. For the logistic
assignment, a logistic regression of 100000 simulated subjects returned the coefficients -0.395, 0.821 and -0.535 for the generating
values -0.405, 0.8 and -0.5 (\code{validation/simulate/oracle_sim_separable.R}).
}

\examples{
d <- sim_surv(n = 200, causes = list(baseline = "weibull", rate = 0.2, shape = 1.1,
  formula = ~ age + sex, coef = c(0.02, 0.5)),
              covariates = list(age = sim_normal(60, 10), sex = sim_binary(0.5)), seed = 1,
                rng = "core")
summary(d)
}
\references{
\code{sx_references("sim_covariates")}
}
\seealso{
\code{\link{sim_surv}}
}
