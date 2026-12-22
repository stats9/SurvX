\name{rmtl_test}
\alias{rmtl_test}
\title{Test of equal restricted mean time lost in two groups}
\usage{
rmtl_test(
  formula,
  data,
  tau,
  cause = 1L,
  level = 0.95,
  variance = c("greenwood", "aalen", "ij"),
  B = 10000L,
  seed = NULL,
  rng = c("R", "core")
)
}
\arguments{
\item{formula}{\code{Event(time, status) ~ group} with exactly two groups; \code{status} is 0 for censored and 1, 2, ...
for the causes. \code{Event(time, status, entry = e)} gives delayed entry (left truncation).}

\item{data}{a data frame.}

\item{tau}{one or several horizons. With several, the joint test (chi-square with one degree of freedom per horizon) of a zero
difference at every horizon is given, from the covariance of the areas between the horizons.}

\item{cause}{the cause whose time lost is compared; the other causes are competing events.}

\item{level}{confidence level of the interval of the difference.}

\item{variance}{\code{"greenwood"} (default), \code{"aalen"} or \code{"ij"}: the form of the variance of the hazard increments
of the Aalen-Johansen estimator, as in \code{\link{aj}}. Without delayed entry \code{"ij"} equals \code{"greenwood"}.}

\item{B, seed, rng}{the number of simulated vectors, the seed and the generator of the max-|z| test (as in \code{\link{rmtl}}).}
}
\value{
A list with \code{method}, \code{cause}, \code{tau}, \code{estimate} (the RMTLs), \code{difference},
  \code{se}, \code{statistic} (z for one horizon, the chi-square for several), \code{p.value}, \code{conf.int} and \code{level};
  for several horizons also \code{df}, \code{by_tau} (the difference, standard error, z, p-value and interval at each horizon) and \code{max_z}
  (the max-|z| test: \code{statistic}, simulated \code{p.value}, the simultaneous \code{critical} value and the simultaneous \code{lower} and \code{upper} limits of the differences).
}
\description{
Wald test that the restricted mean time lost to a cause up to \eqn{\tau} (the area under the Aalen-Johansen cumulative
incidence, see \code{\link{rmtl}}) is the same in two independent groups: \eqn{z = (\hat\mu_1 - \hat\mu_0) / \sqrt{se_1^2 + se_0^2}}.
Delayed entry is allowed (\code{Event(time, status, entry = e)}).

\strong{Use it when} two groups (for example two arms of a trial) are to be compared by the time lost to a cause over a
fixed horizon, an effect measure that needs no proportional hazards and is reported in time units.

\strong{Use something else when} the cumulative incidence curves as a whole are to be compared (\code{\link{gray_test}},
\code{\link{area_test}}, \code{\link{pepe_mori_test}}), the risk at one time (\code{\link{fixed_time_test}}), more than two
groups (\code{\link{rmtl}} gives every group against the reference), or covariates must be adjusted for
(\code{\link{pseudo_glm}} with \code{type = "rmtl"}).
}
\details{
The two groups are independent, so the variance of the difference is the sum of the two variances of \code{\link{rmtl}}
(delta method on the hazard increments, or the infinitesimal jackknife with delayed entry). With several horizons the
joint Wald statistic \eqn{d^\top V^{-1} d} uses the covariance \eqn{V} of the differences between the horizons and has a
chi-square distribution with one degree of freedom per horizon; the max-|z| test takes the largest standardised difference
and its p-value from the simulated distribution of \eqn{\max_j |Z_j|} under the same correlation (Hothorn, Bretz and
Westfall 2008).
}
\section{Interpreting the result}{

\code{difference} is the time lost in the second group minus that in the first (reference) group, in the time unit of the
data; a negative value means less time lost in the second group. A small p-value means that the times lost differ at
\eqn{\tau}; with several horizons the chi-square tests whether they differ at any of them, and \code{max_z} says at which
horizons (its limits are simultaneous). In the Monte Carlo of the package the max-|z| test kept its size (0.044) and had
more power than the chi-square test (0.655 against 0.57).
}

\section{Assumptions and how to check them}{

As for \code{\link{rmtl}}: independent censoring and entry, follow-up up to \eqn{\tau} in both groups, \eqn{\tau} fixed in
advance. The two groups must be independent (different subjects).
}

\section{Messages and common problems}{

\describe{
  \item{\code{rmtl_test() needs exactly two groups}}{use \code{\link{rmtl}} for more groups.}
  \item{\code{the covariance matrix of the differences at the horizons is singular}}{horizons too close or without events
    between them; use fewer horizons.}
  \item{Messages of \code{\link{rmtl}}}{the estimates are computed by \code{rmtl()}, whose checks apply.}
}
}

\section{Works with}{

The result is a list (see Value) with its own \code{print} method; it is not a model and is not accepted by \code{predict} or the prediction measures.
The estimates behind it are those of \code{\link{rmtl}} with the same arguments.
}

\section{Validation}{

The difference and its standard error are those of \code{\link{rmtl}} (validated there); the covariance between horizons
agrees with a bootstrap (standard errors within 1.6\%, correlations within 0.007) and with a Monte Carlo with known truth
(variance ratio 0.996 to 1.028); the simultaneous critical value agrees with \code{mvtnorm::qmvnorm} to 0.0038.
}

\examples{
set.seed(2)
n <- 200
d <- data.frame(arm = rep(c("A", "B"), each = n / 2))
t1 <- rexp(n, ifelse(d$arm == "B", 0.06, 0.1)); t2 <- rexp(n, 0.04); cens <- runif(n, 2, 10)
d$time <- pmin(t1, t2, cens)
d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
rmtl_test(Event(time, status) ~ arm, d, tau = 5)
}
\references{
Conner SC, Trinquart L (2021). Estimation and modeling of the restricted mean time lost in the presence of competing risks.
  Statistics in Medicine 40:2177-2196.

Hothorn T, Bretz F, Westfall P (2008). Simultaneous inference in general parametric models. Biometrical Journal
  50:346-363.

All references: \code{sx_references("rmtl_test")}.
}
\seealso{
\code{\link{rmtl}}, \code{\link{gray_test}}, \code{\link{area_test}}
}
