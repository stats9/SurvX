\name{area_test}
\alias{area_test}
\title{Area-between-curves test for two cumulative incidence functions}
\usage{
area_test(
  time,
  status,
  group,
  cause = 1L,
  entry = NULL,
  t1 = NULL,
  t2 = NULL,
  B = 1000L,
  multiplier = c("poisson", "rademacher", "normal"),
  seed = NULL,
  rng = c("R", "core"),
  timefix = TRUE
)
}
\arguments{
\item{time, status}{Observation time and status (0 = censored, 1, 2, ... = cause), as for
\code{\link{gray_test}}.}

\item{group}{A variable with exactly two groups.}

\item{cause}{The cause whose cumulative incidence is compared; the other causes are pooled as competing events.}

\item{entry}{Entry (left truncation) times, or \code{NULL}. A subject is under observation from
\code{entry} (exclusive) to \code{time}.}

\item{t1, t2}{The interval of integration. The defaults (\code{NULL}) are \code{t1 = 0} (with \code{entry}: the
larger of the two smallest entry times) and \code{t2} = the smaller of the two largest observed times. An
error is given when, in one group, nobody is under observation at some point of \eqn{[t_1, t_2)}. \code{t1} must be earlier than the
last observed time and \code{t2} later than \code{t1}.}

\item{B}{Number of bootstrap replications; the p-value is \eqn{(1 + \#\{T^* \ge T\})/(B + 1)}{(1 + #{T* >= T})/(B + 1)}.
With \code{B = 0} only the statistic is computed.}

\item{multiplier}{Distribution of the bootstrap multipliers (mean 0, variance 1):
\code{"poisson"} (centred Poisson(1), used in the application of the paper), \code{"rademacher"}, \code{"normal"}.}

\item{seed, rng}{As in \code{\link{fg}}: \code{rng = "R"} (default) uses R's generator, \code{rng = "core"}
the generator of the core and needs a whole-number \code{seed}.}

\item{timefix}{Merge times that differ only by rounding error (as \code{\link{Event}}).}
}
\value{
A list with \code{method}, \code{cause}, \code{statistic} (\eqn{T}), \code{p.value}, \code{interval}
  (the \eqn{t_1, t_2} used), \code{B}, \code{multiplier} and \code{boot} (the bootstrap statistics).
}
\description{
Tests whether the cumulative incidence of one cause is the same in two groups, with the statistic
\eqn{T = \sqrt{n} \int_{t_1}^{t_2} |\hat F_1(t) - \hat F_2(t)|\,dt}{T = sqrt(n) * integral |F1(t) - F2(t)| dt}
of the two Aalen-Johansen curves over a fixed interval, and a wild bootstrap null distribution
(Mack, Ditzhaus, Munko and Pauly 2026). Independent left truncation (delayed entry) and right censoring are
allowed. This is not Gray's test: it is a different statistic, sensitive to the size of the difference between
the curves rather than to a weighted sum of hazard differences, and for delayed entry no form of Gray's test
has been published (\code{\link{gray_test}} requires no entry).

\strong{Use it when} two groups are compared on the cumulative incidence of one cause with
competing risks, in particular with delayed entry (left truncation), or when the curves may cross,
so that a test of a weighted sum of differences could miss the difference.

\strong{Use something else when} there is no delayed entry and the curves do not cross
(\code{\link{gray_test}}, the standard test, or \code{\link{pepe_mori_test}}); when more than two groups
are compared (\code{\link{gray_test}}, \code{\link{fixed_time_test}}); when an effect size is wanted
(\code{\link{rmtl}} for the restricted mean time lost, \code{\link{fg}} or \code{\link{csc}} for
regression); or at one time fixed in advance (\code{\link{fixed_time_test}}).
}
\details{
The bootstrap process of each group is the influence function of the Aalen-Johansen estimator in which the
counting-process increment of every subject is multiplied by its own random multiplier, so the whole null
distribution is obtained without refitting. Theory (proved in the paper, not re-proved here): under the
null hypothesis \eqn{F_1 = F_2} on \eqn{[t_1, t_2]}, \eqn{T} converges to \eqn{\int |U(t)| dt} with a centred
Gaussian process \eqn{U}, the bootstrap statistic has the same limit conditionally on the data, and the test is
consistent against alternatives. Requirements: independent left truncation and right censoring, and
\eqn{\inf y > 0} on the interval (someone under observation). The small-sample rescaling of the multipliers
reported in the paper is not implemented.

The paper is an arXiv preprint (2601.16368) that, at the time of writing, has not been peer reviewed, and its
simulations do not include left truncation: the size of the test with delayed entry is checked in
\code{validation/area_test/} of the source repository.
}
\section{Interpreting the result}{

\code{statistic} is \eqn{\sqrt{n}} times the area between the two cumulative incidence curves on
\code{interval}; divided by \eqn{\sqrt{n}} and by the length of the interval, it is the average
absolute difference in risk (in probability units) over that interval. A small \code{p.value} means
that the curves differ somewhere on the interval; the test does not say where or in which direction:
plot the curves (\code{plot(aj(...))}). The p-value depends on the bootstrap draws; report the seed
and \code{B}, and use \code{B} of at least 1000 for a reported p-value.
}

\section{Assumptions and how to check them}{

\describe{
  \item{Independent censoring and truncation}{censoring and entry times independent of the event
    times within each group (not testable from the data; think about the design).}
  \item{Someone under observation}{in both groups throughout \eqn{[t_1, t_2)}; otherwise the test
    stops (see below). With delayed entry, few subjects at the earliest times make the curves
    unstable: a later \code{t1} helps.}
  \item{Interval chosen in advance}{choosing \code{t1} and \code{t2} after looking at the curves
    invalidates the p-value.}
}
}

\section{Messages and common problems}{

\itemize{
  \item "exactly two groups are needed"; "no event of the cause".
  \item "nobody is under observation in one of the groups somewhere on [t1, t2): choose a shorter
    interval": move \code{t1} later (delayed entry) or \code{t2} earlier.
  \item "missing values in time, status, group or entry": remove incomplete rows first.
  \item "t1 must be NULL or a single finite number" (also \code{t2}); "B must be a whole number >= 0".
}
}

\section{Works with}{

\code{\link{aj}} (the curves being compared, also with \code{entry}), \code{\link{gray_test}} and
\code{\link{pepe_mori_test}} (other tests of the same hypothesis), \code{\link{rmtl_test}} (a
test of the restricted mean time lost), and \code{sx_references("area_test")}. The result is a plain
list, printed as such.
}

\section{Validation}{

The statistic agrees with the integral of the difference of two \code{survival::survfit}
multi-state curves to \eqn{8 \times 10^{-15}} (with and without entry, tied times), and the
bootstrap statistics with an independent implementation of the definition to
\eqn{2 \times 10^{-15}}. No other implementation of the test exists. In a Monte Carlo study
(4000 replications) the size at the 5\% level was 0.051 to 0.058 without truncation and 0.054
to 0.062 with truncation (Poisson multipliers, the default). Details: \code{validation/area_test/} of the source repository.
}

\examples{
set.seed(1)
n <- 120
arm <- rep(c("a", "b"), each = n / 2)
time <- rexp(n, ifelse(arm == "a", 1, 1.4))
cause <- sample(1:2, n, TRUE, prob = c(0.6, 0.4))
status <- ifelse(time < 2, cause, 0L)
time <- pmin(time, 2)
area_test(time, status, arm, cause = 1, B = 500)
}
\references{
Mack S, Ditzhaus M, Munko M, Pauly M (2026). arXiv:2601.16368. Dobler D, Beyersmann J, Pauly M
  (2017). Biometrika 104:699-711. All references: \code{sx_references("area_test")}.
}
\seealso{
\code{\link{gray_test}}, \code{\link{aj}}
}
