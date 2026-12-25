\name{simulate_fit}
\alias{simulate_fit}
\alias{simulate}
\title{New event times from a fitted model}
\value{
\code{newdata} with the columns \code{time} and \code{status} (0 censored, else the cause), or a list of \code{nsim}
such data frames.
}
\description{
\code{simulate()} draws new outcomes for given covariates from the curves that \code{predict()} of a fitted model gives:
\code{\link{cox}}, \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{csc}} (Cox or parametric) and \code{\link{directcif}}.
The time is found by inversion of the distribution function of the event and, with competing causes, the cause is drawn in
proportion to the increments of the cumulative incidences (Beyersmann et al. 2009).
}
\details{
\strong{Use it when} a parametric or semiparametric bootstrap, or data like those of a fitted model, are wanted.

\strong{Use something else when} the model of the data is to be stated and its truth stored (\code{\link{sim_surv}}).
}
\section{Usage}{

\preformatted{simulate(object, nsim = 1, seed = NULL, newdata = NULL, censoring = NULL,
         tmax = NULL, rng = c("R", "core"), ...)}
\describe{
  \item{\code{object}}{a fitted model of the classes named above.}
  \item{\code{nsim}}{the number of data sets.}
  \item{\code{seed}, \code{rng}}{see \code{\link{sim_surv}}.}
  \item{\code{newdata}}{the covariates (one row per subject to be drawn); required.}
  \item{\code{censoring}}{a censoring mechanism as in \code{sim_surv()} (default: none).}
  \item{\code{tmax}}{the time up to which the curves are used (default: the largest observed time of the fit); later events are
    censored there.}
}
}

\section{Interpreting the result}{

For \code{cox} and Cox \code{csc} the times are the event times of the fitted data (the curves are step functions); for the
parametric models they are continuous, taken linear on a grid of 1000 times graded towards zero.
}

\section{Messages and common problems}{

\code{simulate() needs 'newdata'}: give the data of the fit for a parametric bootstrap. \code{simulate() is not defined for
...}: \code{fg}, frailty, binomial, pseudo-observation, Kaplan-Meier, Aalen-Johansen, Turnbull and landmark fits do not specify
the distribution of the data; the message names the alternative. A weighted \code{directcif()} fit is refused because it describes one
cause only.
}

\section{Works with}{

Strata, offsets and ancillary covariates of the fit, as far as \code{predict()} supports them; the result can be refitted by the
same function.
}

\section{Validation}{

Not yet compared with another implementation.
}

\examples{
d <- as.data.frame(sim_surv(n = 200, covariates = list(x = sim_normal()),
       causes = list(baseline = "weibull", rate = 0.1, shape = 1.3, formula = ~ x, coef = 0.5),
       censoring = cens_exponential(0.05), seed = 1))
f <- cox(Event(time, status) ~ x, d)
b <- simulate(f, newdata = d["x"], censoring = cens_exponential(0.05), seed = 2)
head(b)    # new outcomes for the same covariates
}
\references{
Beyersmann J, Latouche A, Buchholz A, Schumacher M (2009). Simulating competing risks data in survival analysis.
\emph{Statistics in Medicine} 28:956-971.

All references: \code{sx_references("simulate")}.
}
\seealso{
\code{\link{sim_surv}}
}
