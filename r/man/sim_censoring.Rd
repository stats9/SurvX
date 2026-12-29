\name{sim_censoring}
\alias{sim_censoring}
\alias{cens_administrative}
\alias{cens_exponential}
\alias{cens_weibull}
\alias{cens_uniform}
\alias{cens_informative}
\alias{cens_dependent}
\title{Censoring mechanisms for \code{sim_surv}}
\usage{
cens_administrative(time)

cens_exponential(rate)

cens_weibull(shape, scale)

cens_uniform(min = 0, max)

cens_informative(rate, shape = 1, strength = 1)

cens_dependent(formula, coef = NULL, baseline = "exponential", ...)
}
\arguments{
\item{time}{the end of the study: every subject is censored at this time (one positive number). Equivalent to, and combined with,
the argument \code{tau} of \code{sim_surv} (the smaller applies), so that the truth refers to the same horizon.}

\item{rate}{rate of the exponential censoring time (one positive number); for \code{cens_informative()} the baseline hazard multiplier
(\eqn{h_c(t) = rate \cdot shape \cdot t^{shape - 1} z^{strength}}{h_c(t) = rate * shape * t^(shape - 1) * z^strength}).}

\item{shape, scale}{shape and scale of the Weibull censoring time (\code{cens_informative()} has \code{shape} only), \eqn{S(t) = \exp\{-(t / scale)^{shape}\}}{S(t) = exp(-(t / scale)^shape)}.}

\item{min, max}{limits of the uniform censoring time (\code{0 <= min < max}).}

\item{strength}{for \code{cens_informative()}: the power of the frailty in the censoring hazard (default 1; 0 gives independent censoring).}

\item{formula}{a one-sided formula of the covariates the censoring depends on, evaluated in the data of \code{sim_surv}.}

\item{coef}{the coefficients of the formula (one per column of its design matrix, without intercept); left out when they are given in
\code{theta} (all parameters on the estimation scale, as for a cause of \code{sim_surv}).}

\item{baseline}{the baseline distribution of the censoring time (as the \code{baseline} of a cause: \code{"exponential"}, \code{"weibull"}, ...).}

\item{...}{the parameters of that baseline (\code{rate}, \code{shape}, \code{location}, ...), as for a cause of \code{sim_surv}.}
}
\value{
A mechanism object (class \code{sx_simcens}) for the list \code{censoring} of \code{\link{sim_surv}}. A function of \code{n} (or of
  \code{n} and \code{data}) that returns \code{n} positive censoring times (\code{Inf} for none) is accepted in its place and is evaluated in R.
}
\description{
Constructors of the mechanisms accepted by the argument \code{censoring} of \code{\link{sim_surv}}: a single mechanism or a list of
them, in which the earliest censoring time of a subject wins. All are independent of the event given the covariates.

The constructors other than \code{cens_administrative()} also describe the entry time of \code{entry} in \code{\link{sim_surv}} (delayed entry).

\strong{Use it when} the observation of simulated data should have a known censoring pattern: a fixed study end, uniform follow-up, an
exponential or Weibull dropout, or dropout that depends on covariates. \strong{Use something else when} one parametric censoring model of
the family of the causes is enough (give the specification list \code{list(baseline = , rate = , ...)} as \code{censoring}), or when the
censoring depends on the unobserved event time itself (not offered); \code{cens_informative()} makes it depend on the frailty of \code{frailty}
and is for the study of bias only.
}
\section{Details}{

Every mechanism draws one censoring time per subject from the random-number source of the core, with its own stream derived from the seed;
the observed time is the smallest of the event time and of the censoring times, and the subject is censored when a censoring time comes
first (a tie goes to the event). Independent censoring does not change the true cumulative incidence, survival or restricted mean stored
in the result, except that \code{cens_administrative()} lowers the horizon \code{tau} of the restricted mean. The earliest of independent
censoring times is the censoring time of the observation (Beyersmann et al. 2012, sec. 2.1.3 and 5.1); a list of mechanisms is an
extension of the single model of the book (project rule 10(c)), checked by simulation.
}

\section{Interpreting the result}{

The data have \code{status = 0} for a censored subject. \code{summary()} of the simulated data gives the proportion censored; the latent
censoring time (earliest mechanism, before the administrative cut) is in \code{x@truth$latent$censoring}.
}

\section{Assumptions}{

Censoring is independent of the event time given the covariates in every mechanism except \code{cens_informative()}, which is dependent given
the frailty by design: Kaplan-Meier and the model functions of the package assume independent censoring, so they are biased on such data (the bias is
the point of the mechanism). It needs \code{frailty} with one frailty shared by the causes.
}

\section{Messages}{

A parameter outside its range stops with a message that names the argument; a mechanism that refuses the covariates (a formula that cannot be
evaluated, a missing coefficient) names the mechanism by its position in the list; a function that does not return \code{n} positive
times stops with the number expected.
}

\section{Works with}{

\code{\link{sim_surv}} (the only consumer); the data it returns go to every model function of the package.
}

\section{Validation}{

Distribution of the draws (Kolmogorov-Smirnov), the minimum of several mechanisms, the observed censoring proportion against its
closed form, and the unchanged Kaplan-Meier estimate under independent censoring, in \code{test-simulate.R} and \code{validation/simulate/}.
}

\examples{
d <- sim_surv(n = 300, causes = list(baseline = "weibull", rate = 0.1, shape = 1.2),
              censoring = list(cens_uniform(0, 12), cens_exponential(0.05),
                cens_administrative(10)), seed = 1, rng = "core")
summary(d)
}
\references{
\code{sx_references("sim_censoring")}
}
\seealso{
\code{\link{sim_surv}}, \code{\link{sim_covariates}}
}
