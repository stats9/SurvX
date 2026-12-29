\name{turnbull}
\alias{turnbull}
\alias{TurnbullFit}
\title{Non-parametric survival curves for interval-censored data (Turnbull NPMLE)}
\usage{
turnbull(
  formula,
  data,
  times = NULL,
  B = 200L,
  level = 0.95,
  test = TRUE,
  seed = NULL,
  rng = c("R", "core"),
  max_iter = 100000L,
  tol = 1e-10
)
}
\arguments{
\item{formula}{\code{Interval(left, right) ~ 1} for one curve, or \code{Interval(left, right) ~ g}
for one curve per level of \code{g} (several variables: one curve per combination).}

\item{data}{a data frame.}

\item{times}{times at which the survival table is printed (default: about five round times over
the follow-up).}

\item{B}{number of bootstrap samples for the confidence bands and the confidence interval of the
median (resampling subjects within groups); \code{0} for none.}

\item{level}{confidence level.}

\item{test}{with groups, compute the test of equal survival.}

\item{seed}{seed of the bootstrap (group k uses stream k - 1 of the seed; stream 0 is the seed itself): a whole number, or \code{NULL}
(default) to take the seed from the random numbers of the session (so that \code{set.seed()}
before the call governs the result). With \code{rng = "R"} and a number the state of the
session's generator is left as it was; with \code{rng = "core"} a whole number is required.}

\item{rng}{random number generator of the resampling: \code{"R"} (default), R's own
generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
generator, so the same \code{seed} gives the same draws there. The two choices give different
results.}

\item{max_iter, tol}{maximum number of iterations and convergence tolerance of the algorithm.}
}
\value{
An S7 object of class \code{TurnbullFit}. Use \code{print()}, \code{summary()} (adds the innermost
intervals and their probabilities), \code{plot()}, \code{predict(fit, times)} and
\code{as.data.frame(fit, what = c("survival", "intervals", "test"))}. \code{plot(fit, conf.int, legend, col, lwd, lty, ...)}: Every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it; \code{main} is the earlier name of \code{title}. The legend sits below the panel.
}
\description{
The non-parametric maximum likelihood estimate (NPMLE) of the survival function when event times
are only known to lie in intervals (\code{\link{Interval}}): the interval-censored counterpart of
the Kaplan-Meier estimate, to which it reduces when all times are exact or right-censored. Curves
can be computed by group, with bootstrap confidence bands, medians, and a logrank-type test of equal
survival for interval-censored data.

\strong{Use it when} the event is only known to have happened between two visits (a tumour found at a scheduled scan,
a seroconversion between two blood tests), to describe survival or compare groups without a model.

\strong{Use something else when} times are exact or right-censored (\code{\link{km}}), covariates are to be adjusted for
(\code{\link{parsurv}} with \code{Interval()}), or there are competing events with interval censoring
(\code{\link{directcif}} with \code{Interval(left, right, cause)}).
}
\details{
\strong{Support.} The NPMLE puts all its probability on the innermost (Turnbull) intervals:
the intervals between a left end point and the next right end point of the data with no other end
point in between (Peto 1973; Turnbull 1976). How the probability is spread within an innermost
interval is not identified by the data; the survival curve is therefore only determined outside
these intervals. \code{predict()} gives the lower and upper limit in addition to the estimate, and
the curve is drawn linearly within the innermost intervals (the usual convention); exact event
times are point masses, as in the Kaplan-Meier estimate. After the last left end point of the
right-censored subjects the curve is undefined (as the Kaplan-Meier curve after the last time).

\strong{Computation.} In compiled code, steps of the self-consistency (EM) algorithm of Turnbull
(1976) alternate with steps of the iterative convex minorant algorithm (Groeneboom and Wellner
1992) with the line search of Jongbloed (1998, sec. 3), the EM-ICM hybrid of Wellner and Zhan (1997), which
converges in a fraction of a second also with thousands of subjects. Convergence is checked on the Kuhn-Tucker
conditions, which are necessary and sufficient for the maximum of this concave problem (Gentleman
and Geyer 1994): the printed value is zero at the NPMLE.

\strong{Uncertainty.} The NPMLE converges at a rate slower than \eqn{\sqrt{n}} and has no simple
standard error; the confidence bands are pointwise bootstrap percentile intervals.

\strong{Test.} With groups, the weighted logrank test for interval-censored data with the scores
of Finkelstein (1986), \eqn{c_i = \{S(L_i)\log S(L_i) - S(R_i)\log S(R_i)\}/\{S(L_i) - S(R_i)\}}
from the NPMLE of all subjects together, and the variance from the permutation distribution (the
permutational central limit theorem, \code{method = "pclt"} in Fay and Shaw 2010). It reduces to
the ordinary logrank test (permutation form) for right-censored data. A positive group score means
that the events happen earlier in that group than in the groups together.
}
\section{Interpreting the result}{

\itemize{
  \item The survival at \eqn{t} is the estimated proportion still free of the event at \eqn{t}. Inside an innermost
    interval it is not identified: \code{predict()} gives the lower and upper limits there, and only the values outside
    these intervals are estimated by the data.
  \item The bootstrap bands are pointwise; they widen where few intervals are informative.
  \item The test compares whole curves (a logrank-type test); a positive score of a group means earlier events in that
    group. It says nothing about the size of the difference: report the curves or a parametric model.
}
A sentence for a report: \emph{"The estimated proportion free of recurrence at 5 years was 0.71 (bootstrap 95\% interval
0.62 to 0.79) in group A and 0.55 (0.45 to 0.64) in group B (Turnbull estimator; weighted logrank test for
interval-censored data, p = 0.02)."}
}

\section{Assumptions and how to check them}{

\describe{
  \item{Non-informative inspection times}{the visit times do not depend on the (unobserved) event time beyond what is
    recorded. It cannot be tested; it fails, for example, when a patient comes earlier because of symptoms.}
  \item{Independent right censoring}{as for \code{\link{km}}.}
  \item{One event type}{\code{Interval(left, right, cause)} with more than one cause is refused.}
}
}

\section{Messages}{

\describe{
  \item{\code{did not converge}}{the iteration limit was reached before the Kuhn-Tucker condition
    was met; increase \code{max_iter}.}
  \item{\code{the left-hand side of the formula must be Interval(left, right)}}{for exact or right-censored times use
    \code{\link{km}}.}
  \item{\code{no informative rows}}{every subject has \code{left = 0} and \code{right = Inf}: the data say nothing about
    the event time.}
  \item{\code{turnbull() is for one event}}{with several causes use \code{\link{directcif}}.}
}
}

\section{Works with}{

\describe{
  \item{Generics}{\code{print}, \code{summary}, \code{predict(fit, times)}, \code{as.data.frame}, \code{plot},
    \code{\link{sx_references}(fit)}.}
  \item{Comparison with models}{\code{plot()} of a \code{\link{parsurv}} fit to \code{Interval()} data draws this
    estimate beside the parametric curve.}
  \item{Refused, with a message}{the regression generics (\code{coef}, \code{vcov}, \code{logLik}, ...),
    \code{\link{estimates}}, \code{\link{assess}} and \code{\link{cindex}}: the result is a curve, and the prediction
    measures need exact times.}
}
}

\section{Validation}{

Against \code{icenReg::ic_np} 2.0 (\eqn{n} = 200 to 50 000): log-likelihood equal to \eqn{5 \times 10^{-10}} (to
\eqn{5 \times 10^{-9}} at \eqn{n} = 50 000, where SurvX reaches the higher value); the Kuhn-Tucker gap is below
\eqn{10^{-8}} in every case; equal or faster in time. The test reduces to the
permutation logrank test for right-censored data.
}

\section{Editing the figure and drawing it yourself}{

The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
\code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
\code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
}

\examples{
set.seed(2)
n <- 150
g <- factor(rep(c("A", "B"), each = n / 2))
t <- rweibull(n, 1.5, ifelse(g == "A", 10, 7))
visit <- 3 * runif(n)                     # first visit; then every 3 time units
L <- R <- numeric(n)
for (i in seq_len(n)) {
  v <- visit[i] + 3 * (0:5)
  L[i] <- max(c(0, v[v < t[i]]))
  R[i] <- if (any(v >= t[i])) min(v[v >= t[i]]) else Inf
}
d <- data.frame(L, R, g)
fit <- turnbull(Interval(L, R) ~ g, data = d, B = 50)
fit
plot(fit)
predict(fit, times = c(5, 10))
}
\references{
Turnbull BW (1976). The empirical distribution function with arbitrarily grouped, censored and
  truncated data. Journal of the Royal Statistical Society B 38:290-295.

Peto R (1973). Experimental survival curves for interval-censored data. Applied Statistics
  22:86-91.

Gentleman R, Geyer CJ (1994). Maximum likelihood for interval censored data: consistency and
  computation. Biometrika 81:618-623.

Groeneboom P, Wellner JA (1992). Information Bounds and Nonparametric Maximum Likelihood
  Estimation. Birkhauser, Basel.

Jongbloed G (1998). The iterative convex minorant algorithm for nonparametric estimation.
  Journal of Computational and Graphical Statistics 7:310-321.

Wellner JA, Zhan Y (1997). A hybrid algorithm for computation of the nonparametric maximum
  likelihood estimator from censored data. Journal of the American Statistical Association
  92:945-959.

Finkelstein DM (1986). A proportional hazards model for interval-censored failure time data.
  Biometrics 42:845-854.

Fay MP, Shaw PA (2010). Exact and asymptotic weighted logrank tests for interval censored data:
  the interval R package. Journal of Statistical Software 36(2):1-34.

All references: \code{sx_references("turnbull")}.
}
\seealso{
\code{\link{Interval}}, \code{\link{parsurv}} (parametric models for the same data; its
\code{plot()} draws this estimate for comparison), \code{\link{km}}.
}
