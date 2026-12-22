\name{sim_trial}
\alias{sim_trial}
\alias{sim_look}
\title{Simulated trials: accrual, analyses in calendar time and change of arm}
\usage{
sim_trial(
  accrual,
  followup,
  events = NULL,
  calendar = NULL,
  count = NULL,
  noncompliance = 0,
  dropin = 0,
  treatment = NULL
)

sim_look(x, look)
}
\arguments{
\item{accrual}{the length of the accrual period (uniform entry), a list \code{(cut, rate)} of piecewise constant accrual, or a
function of \code{n} that returns entry times.}

\item{followup}{follow-up after the end of accrual; the study ends at accrual plus follow-up.}

\item{events}{cumulative numbers of events at which analyses are made.}

\item{calendar}{calendar times of analyses.}

\item{count}{the cause (its number or name) whose events are counted for \code{events} and for the information fraction; by
default the events of every cause.}

\item{noncompliance, dropin}{rates (per time unit) at which subjects of the experimental and of the control arm change to the
hazards of the other arm.}

\item{treatment}{the name of the two-level treatment covariate (needed with changes of arm); the experimental arm is its second
level.}

\item{x}{the result of \code{sim_surv(trial = sim_trial())}.}

\item{look}{the number of the analysis.}
}
\value{
\code{sim_trial()}: an object of class \code{sx_simtrial}. \code{sim_surv(trial = )} returns the data of the last
analysis, with the columns \code{accrual} (calendar time of entry) and, with changes of arm, \code{switch_time};
\code{x@settings$trial$looks} has one row per analysis (calendar time, enrolled, events, information fraction, whether the target
was reached). \code{sim_look()}: the data frame of one analysis.
}
\description{
\code{sim_trial()} states the layout of a trial for \code{sim_surv(trial = )}: staggered entry, a fixed follow-up after
accrual, analyses at calendar times or at numbers of events, and changes of arm (non-compliance and drop-in,
Lakatos 1988). \code{sim_look()} returns the data of one analysis.
}
\details{
\strong{Use it when} the operating characteristics of a design are to be simulated.

\strong{Use something else when} the design is computed analytically (\code{\link{sample_size_surv}}, \code{\link{gs_design}}).
}
\section{Interpreting the result}{

\code{time} is the time from entry; subjects who had not entered at an analysis are not in its data. With changes of arm the
stored truth (cumulative incidence, survival and restricted mean survival time up to \code{tau_rmst}) is by assigned arm
(intention to treat); the average over the covariate distribution (\code{x@truth$population}) is not stored.
}

\section{Messages and common problems}{

\code{'trial' is not offered with ...}: the trial sets entry and the end of follow-up; \code{'tau'}, \code{'entry'},
\code{'interval'}, \code{'round'}, \code{'target'}, time-varying covariates, separable effects and discrete time are refused.
}

\section{Works with}{

All models of the package on the returned data frame; \code{\link{sim_study}}; \code{\link{sim_describe}}. Changes of arm need
cause-specific hazards without cure, frailty, time-varying effects or strata.
}

\section{Validation}{

The truth under changes of arm agrees with the closed form of exponential hazards to 9e-16, with nested numerical integration
(\code{stats::integrate}) of Weibull hazards with two causes to 1e-13, and with the proportions in 4,000,000 generated subjects
within Monte Carlo error (\code{validation/simulate/check_switch_truth.R}). Accrual and analyses have not been compared with
another package.
}

\examples{
d <- sim_surv(n = 300, covariates = list(arm = sim_binary(0.5)),
              causes = list(baseline = "exponential", rate = 0.1, formula = ~ arm, coef = -0.5),
              trial = sim_trial(accrual = 12, followup = 24, events = c(60, 120)), seed = 1)
d@settings$trial$looks   # calendar time of each analysis
head(sim_look(d, 1))     # the data of the first analysis
}
\references{
Lakatos E (1988). Sample sizes based on the log-rank statistic in complex clinical trials. \emph{Biometrics} 44:229-241.

All references: \code{sx_references("sim_trial")}.
}
\seealso{
\code{\link{sim_surv}}, \code{\link{sim_study}}
}
