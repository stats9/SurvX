\name{tt_effect}
\alias{tt_effect}
\title{Hazard ratio at chosen times for time-varying coefficients}
\usage{
tt_effect(fit, times = NULL, level = 0.95)
}
\arguments{
\item{fit}{a model fitted by \code{\link{cox}} with \code{tt()} terms.}

\item{times}{the times (positive) at which the effect is wanted; default the quartiles of the event times.}

\item{level}{confidence level.}
}
\value{
A data frame with \code{term}, \code{time}, \code{g} (the value of the function of time),
\code{log_hr}, \code{se}, \code{hr}, \code{lower} and \code{upper}.
}
\description{
For a Cox model with \code{tt()} terms (see \code{\link{cox}}), the hazard ratio of each such
covariate at the requested times, \eqn{\exp\{\beta + \gamma\, g(t)\}}, with a Wald confidence
interval. It turns the two coefficients of a time-varying effect into the quantity to report:
"the hazard ratio of treatment was 0.55 at 6 months and 0.85 at 3 years".

\strong{Use it when} a Cox model has a time-varying coefficient (a \code{tt()} term, usually
added because \code{\link{ph_test}} rejected proportional hazards) and the effect is to be reported
at chosen times.

\strong{Use something else when} the change of the effect over time is to be estimated without
choosing a function of time: \code{\link{time_effects}} (piecewise effects), or
\code{\link{landmark}} for effects among those still at risk at later times.
}
\details{
For a covariate \eqn{x} entered as \code{x + tt(x)} with \code{tt = g}, the log hazard ratio at
time \eqn{t} is \eqn{\beta + \gamma g(t)} with variance
\eqn{V_{\beta\beta} + g(t)^2 V_{\gamma\gamma} + 2 g(t) V_{\beta\gamma}}. When \code{x} itself is not
in the model, \eqn{\beta = 0}.
}
\section{Interpreting the result}{

Each row gives the hazard ratio of one unit of the covariate (or of a factor level against the
reference) at one time, among subjects still at risk at that time. \code{hr = 0.55} at
\code{time = 0.5} means that, at that moment, the hazard of subjects with the covariate is 45\%
lower. A hazard ratio that moves towards 1 over time is a fading effect; one that crosses 1 is an
effect that reverses. The limits are pointwise (one time at a time). The shape of the change is
the one imposed by the chosen function \eqn{g}; times outside the range of the event times
extrapolate that function.
}

\section{Messages and common problems}{

"fit must be a cox() model with tt() terms": the function only applies to such fits; for a model
without \code{tt()}, the hazard ratio is constant and is in \code{estimates(fit)}.
}

\section{Works with}{

Fits of \code{\link{cox}} with \code{tt()} terms, including strata, weights, clusters (robust
variance) and delayed entry, since it uses only the coefficients and their covariance matrix.
\code{\link{estimates}}, \code{summary} and \code{coef} give the raw coefficients
\eqn{\beta} and \eqn{\gamma}; \code{predict}, \code{\link{ph_test}} and \code{\link{cindex}} refuse
\code{tt()} models with a message that points to this function, and the other evaluators refuse them
with a message.
}

\examples{
set.seed(4)
n <- 300
x <- rbinom(n, 1, 0.5)
t <- rweibull(n, ifelse(x == 1, 0.7, 1.5), 3); cens <- runif(n, 0, 6)
d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x = x)
fit <- cox(Event(time, status) ~ x + tt(x), d, tt = function(t) log(t))
tt_effect(fit, times = c(0.5, 1, 2, 4))
}
\references{
Therneau TM, Grambsch PM (2000). Modeling Survival Data: Extending the Cox Model. Springer,
  Chapter 6.

Cox DR (1972). Regression models and life-tables (with discussion). Journal of the Royal
  Statistical Society, Series B 34:187-220.

Wald A (1943). Tests of statistical hypotheses concerning several parameters when the number of
  observations is large. Transactions of the American Mathematical Society 54:426-482.

The same list, with the sources of every function of the package: \code{sx_references("tt_effect")}.
}
\seealso{
\code{\link{cox}}, \code{\link{ph_test}}.
}
