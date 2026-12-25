\name{cond_power}
\alias{cond_power}
\alias{curtail_bounds}
\title{Conditional power, predictive power and stochastic curtailment of a log-rank test}
\usage{
cond_power(
  z,
  events,
  events_final,
  alpha = 0.05,
  sides = 2L,
  ratio = 1,
  hr = NULL,
  type = c("conditional", "predictive")
)

curtail_bounds(
  events,
  events_final,
  alpha = 0.05,
  sides = 2L,
  ratio = 1,
  hr = NULL,
  type = c("conditional", "predictive"),
  gamma = 0.8
)
}
\arguments{
\item{z}{observed log-rank statistics at the interim analyses (positive when the experimental group has fewer events than
expected under the null hypothesis); for \code{cond_power()} only.}

\item{events}{events observed at the interim analyses (one number, or one per statistic); below \code{events_final}.}

\item{events_final}{events at the final analysis of the reference test.}

\item{alpha}{type I error of the reference test, in (0, 1); the total over both tails when \code{sides = 2}. Default 0.05.}

\item{sides}{1 or 2 (default).}

\item{ratio}{allocation ratio, experimental per control subject (default 1).}

\item{hr}{hazard ratio of the alternative (experimental over control), or \code{NULL}. \code{cond_power()}: when given adds the
conditional power at it. \code{curtail_bounds()}: needed for the boundary that stops to accept the null hypothesis (one-sided
conditional power).}

\item{type}{\code{"conditional"} (default) or \code{"predictive"}.}

\item{gamma}{level of the stopping rule, between 0.5 and 1 (default 0.8; Jennison and Turnbull 2025 recommend 0.8 or 0.9).}
}
\value{
A data frame with one row per analysis. \code{cond_power()}: \code{events}, \code{information}, \code{z},
  \code{hr_estimate} (the hazard ratio estimated at the analysis, \code{exp(-z / sqrt(information))}), and for
  \code{type = "conditional"} \code{power_null}, \code{power_alternative} (only with \code{hr}) and \code{power_estimate}; for
  \code{type = "predictive"} \code{power}. \code{curtail_bounds()}: \code{events}, \code{information}, \code{z_reject}, \code{hr_reject}
  and, where it applies, \code{z_accept}, \code{hr_accept} (hazard-ratio limits \code{exp(-z / sqrt(information))}). Attributes
  \code{information_final}, \code{events_final}, \code{critical_value}, \code{sides}, \code{type}.
}
\description{
Analysis of a running trial against a fixed-sample reference test of the log-rank statistic: \code{cond_power()} gives the
probability that the reference test will reject at its final analysis, given the statistic observed at an interim analysis
(conditional power at chosen hazard ratios, or predictive power averaged over the data-supported hazard ratios);
\code{curtail_bounds()} gives the values of the statistic at which that probability reaches a chosen level, the stopping
boundaries of stochastic curtailment (Lan, Simon and Halperin 1982).
}
\details{
\strong{Use it when} an interim log-rank statistic is available and one asks how likely the planned final analysis is to be
significant (to communicate with investigators, to judge futility, or to define stopping boundaries with a bound on the error
rates that holds for any timing of analyses).

\strong{Use something else when} the trial was planned with a group-sequential design whose boundaries are to be applied
(\code{\link{gs_design}}); a hazard ratio is not the effect (cause-specific, subdistribution, restricted mean); or the
hazards are not proportional (the statistics are then not of the canonical form assumed here).

The statistic \eqn{Z_k} at information \eqn{I_k} and the statistic \eqn{Z_K} at the final information \eqn{I_K} of the
reference test have, given \eqn{Z_k = z_k}, the normal distribution with mean
\eqn{z_k\sqrt{I_k/I_K} + \theta(I_K - I_k)/\sqrt{I_K}}{z_k sqrt(I_k/I_K) + theta (I_K - I_k)/sqrt(I_K)} and variance \eqn{1 - I_k/I_K}
(Jennison and Turnbull 2025, eq. 11.2), with the drift \eqn{\theta = -\log(\code{hr})}{theta = -log(hr)} and the information of the
log-rank statistic with \eqn{d} events equal to \eqn{d\,q(1-q)}{d q (1-q)}, \eqn{q} the share of the experimental group (Schoenfeld
1983). The conditional power is the probability that \eqn{Z_K} exceeds the critical value (eq. 11.3; for two sides the probability
that \eqn{|Z_K|} does), evaluated at the null hazard ratio 1, at the alternative \code{hr} and at the estimate
\eqn{\hat\theta = z_k/\sqrt{I_k}}{theta-hat = z_k / sqrt(I_k)} of the interim analysis. The predictive power averages the conditional
power over the posterior of \eqn{\theta}, normal with mean \eqn{z_k/\sqrt{I_k}}{z_k / sqrt(I_k)} and variance \eqn{1/I_k}, which is the
posterior of a flat prior (eq. 11.6-11.9, 11.12). The stopping rule of Lan, Simon and Halperin stops and rejects when the
conditional power at the null hazard ratio is at least \code{gamma} (eq. 11.4) and, one-sided, stops and accepts the null hypothesis when the conditional power at
\code{hr} is at most \code{1 - gamma} (eq. 11.5); the same rules with the predictive power give eq. 11.10-11.12. The type I error
of the rule with conditional power is at most \code{alpha / gamma} whatever the timing of the analyses (their martingale argument,
sec. 11.2); no such bound holds for predictive power, whose error rates have to be computed for the planned schedule.
}
\section{Interpreting the result}{

A conditional power at the null hazard ratio near 1 says that the reference test would reject even if the treatment had no effect, which
is the basis for stopping early for efficacy; a conditional power at the planned alternative near 0 says the planned effect can no
longer be shown, the basis for stopping for futility (\code{1 - power_alternative} is the futility index of Ware, Muller and Braunwald
1985). The power at the current estimate is what happens if the trend continues. The predictive power takes the uncertainty about the
hazard ratio into account and is therefore pulled towards 0.5 compared with the power at the estimate when the latter is extreme.
The boundaries are on the scale of the statistic: stop when the observed statistic at that number of events is beyond them.
}

\section{Assumptions and how to check them}{

Proportional hazards between the groups, so that the log-rank statistic follows the canonical joint distribution (check with
\code{\link{ph_test}}); the information is the Schoenfeld information of the events, so the future events accrue in the same way; the
reference test is a single fixed-sample test at \code{events_final}. For the predictive power, a flat prior on the log hazard ratio.
}

\section{Messages and common problems}{

\code{'events' must be below 'events_final'}: the interim analysis must precede the final one of the reference test.
\code{two-sided boundary to accept}: only the boundaries that stop to reject are offered for two sides; early acceptance of the null
hypothesis in a two-sided test needs an inner wedge (\code{\link{gs_design}}). For \code{type = "conditional"} and two sides the
boundary uses the null hazard ratio (\code{hr} is ignored).
}

\section{Works with}{

The statistics can come from \code{\link{logrank_test}} (the \code{z} of a one-sided orientation: positive when the experimental group
does better) or from the score test of \code{\link{cox}}; the events and the final events from \code{\link{gs_design}}
(\code{as.data.frame()}) or \code{\link{sample_size_surv}}. The boundaries can be compared with those of a group-sequential design.
}

\section{Validation}{

The example of Jennison and Turnbull (2025, sec. 11.2: final information 262.7, half of the information, estimate -0.1) gives a
conditional power of 0.052 at the alternative (the book: approximately 0.05) and the boundary 3.61 for the rejection at
\eqn{\gamma = 0.8} (Figure 11.2). The conditional power at a boundary equals \code{gamma} to machine precision, the predictive power
equals the average of the conditional power over the posterior by numerical integration, and an independent simulation of the future events reproduces both (\code{r/tests/testthat/test-gs-monitor.R}). No other package computes
these quantities for the log-rank statistic with the same inputs, so no comparison of speed applies.
}

\examples{
# half of the 263 planned events observed, trend towards no benefit
cond_power(z = -1.15, events = 131, events_final = 263, alpha = 0.05, sides = 1, hr = 0.7)
cond_power(z = 1.2, events = 131, events_final = 263, type = "predictive")
curtail_bounds(events = c(66, 131, 197), events_final = 263, alpha = 0.05, sides = 1, hr = 0.7)
}
\references{
\itemize{
  \item Jennison and Turnbull (2025), sec. 11.2-11.3. \code{sx_references("cond_power")}.
  \item Lan, Simon and Halperin (1982). Stochastically curtailed tests in long-term clinical trials. Sequential Analysis 1:207-219.
}
}
\seealso{
\code{\link{gs_design}}, \code{\link{sample_size_surv}}, \code{\link{logrank_test}}
}
