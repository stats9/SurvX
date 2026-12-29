\name{gs_monitor}
\alias{gs_monitor}
\title{Inference on stopping a group-sequential trial: stage-wise p-value, confidence interval and median unbiased estimate}
\usage{
gs_monitor(design, z, events = NULL, level = 0.95)
}
\arguments{
\item{design}{an object from \code{\link{gs_design}}, one-sided or two-sided, without an inner wedge.}

\item{z}{the statistics observed at analyses 1, 2, ..., t (positive when the experimental group does better), one per analysis up to
the one at which the trial stopped or the last analysis reached; at most the number of analyses of the design.}

\item{events}{events observed at those analyses (one per statistic, increasing, each below the planned events of the next analysis),
or \code{NULL} (default) for the planned ones. Values that differ from the planned events need a spending design (see
\dQuote{Use something else when}).}

\item{level}{confidence level, in (0, 1); default 0.95.}
}
\value{
A one-row data frame with \code{analysis} (t), \code{decision} (\code{"reject (efficacy)"}, \code{"stop (futility)"},
  \code{"final: not rejected"}, \code{"final: rejected"} or \code{"continue"}), \code{z}, \code{information}, \code{p_upper},
  \code{p_lower}, \code{p_two_sided}, \code{hr_mle}, \code{hr_median_unbiased}, \code{hr_lower}, \code{hr_upper}; the inference
  columns are \code{NA} while the decision is \code{"continue"}. Attributes \code{level}, \code{ordering}.
}
\description{
Analysis of a trial run with a group-sequential design (\code{\link{gs_design}}) once it has stopped, or reached its final
analysis: the statistics observed at the analyses give the decision of the design and, with the stage-wise ordering of the sample
space, the p-value, the confidence interval for the hazard ratio and the median unbiased estimate that account for the sequential
stopping rule.
}
\details{
\strong{Use it when} a trial was planned with a group-sequential design and one reports the result on stopping (the naive p-value and
confidence interval of the last statistic ignore the repeated looks and are biased). The analyses may have taken place at other
numbers of events than planned when the design uses a spending function: the boundaries are then recomputed at the observed events.

\strong{Use something else when} the information at the analyses differs from the planned one and the design uses a fixed boundary
family (Pocock, O'Brien-Fleming, Wang-Tsiatis, Haybittle-Peto: the boundaries cannot be recomputed and the call is refused); the design has an inner wedge (the stage-wise ordering needs interval
continuation regions; the maximum likelihood ordering of Jennison and Turnbull 2025, sec. 9.5, is not offered); the analysis is
of a fixed-sample trial (\code{\link{logrank_test}}); or only the chance of a significant final result is wanted
(\code{\link{cond_power}}).

The statistics \eqn{Z_1, \ldots, Z_K} of the log-rank test have the canonical joint distribution with drift \eqn{\theta =
-\log(\mathrm{HR})}{theta = -log(HR)} (Jennison and Turnbull 2025, eq. 3.1). With the continuation regions \eqn{(a_k, b_k)} of the
design, the trial stops at the first analysis \eqn{T} with \eqn{Z_T} outside its region. The outcomes \eqn{(t, z)} are ordered
stage-wise (sec. 9.4, ordering A): an outcome at an earlier analysis beyond the upper boundary is above every outcome at a later
one, and within an analysis the larger \eqn{z} is above. The one-sided upper p-value is the probability under \eqn{\theta = 0} of an
outcome at or above the observed one, the lower p-value the probability of one at or below it, and the two-sided p-value is twice
the smaller (sec. 9.4); the probabilities are the sums of the sub-densities of the recursion of Armitage, McPherson and Rowe
(eq. 9.4-9.6), computed with the numerical integration of the design (\code{grid}). The equal-tailed confidence interval for
\eqn{\theta} is the set of values for which the observed outcome is neither in the upper nor in the lower tail of
coverage-complement \eqn{(1 - \code{level})/2} (eq. 9.10-9.14; the probability of the upper tail increases with \eqn{\theta} for
this ordering, sec. 9.5); the median unbiased estimate is the value for which the upper tail has probability 0.5 (sec. 9.6). The
maximum likelihood estimate is \eqn{Z_T/\sqrt{I_T}} (sec. 9.2). The limits are reported for the hazard ratio, \eqn{\exp(-\theta)}. For a design with a
non-inferiority \code{margin} the drift is \eqn{\theta = \log(\mathrm{margin}) - \log(\mathrm{HR})}{theta = log(margin) - log(HR)}
(sec. 7.2), the hazard ratios are \eqn{\mathrm{margin}\,\exp(-\theta)}{margin * exp(-theta)}, and the p-values refer to the null
hypothesis of a hazard ratio equal to the margin.
When the trial stops at the first analysis the interval is the usual one, and from the second analysis on it is shifted towards the
null value and may, after a large overshoot, not contain the maximum likelihood estimate (sec. 9.5).

With \code{events} different from the planned ones, the error spending approach is used (Lan and DeMets 1983; Jennison and Turnbull
2025, sec. 8.2): the cumulative error spent at analysis \eqn{k} is the spending function at the observed fraction
\eqn{I_k/I_{max}}{I_k / I_max} of the planned maximum information (the final analysis spends the rest), the observed information is the Schoenfeld information
of the events (equal to \eqn{d\,q(1-q)}{d q (1-q)}), the later analyses keep their planned information, and the boundaries of
analyses 1 to \eqn{t}, with the futility boundaries of a binding or non-binding design, are recomputed by the recursion of the design
at these values. The stage-wise p-value, interval and estimate use these boundaries and the observed information.
}
\section{Interpreting the result}{

The stage-wise p-value is below the significance level of the design exactly when the design rejects, so the report and the decision
agree. The interval is for the hazard ratio of the whole trial; it is longer than the naive interval when the trial stopped after the
first analysis, and is not symmetric about the maximum likelihood estimate. The median unbiased estimate is the value that the
estimate is as likely to exceed as to fall short of; it is nearer to the null value than the maximum likelihood estimate after an
early stop.
}

\section{Assumptions and how to check them}{

The canonical distribution of the statistics (proportional hazards, \code{\link{ph_test}}), the boundaries of the design applied at
the planned information, and a stopping rule that depends only on the statistics (not on other data).
}

\section{Messages and common problems}{

\code{'events' differ from the planned events and the design uses a fixed boundary family}: observed events need a spending design.
\code{'events' must be increasing and below the planned events of the later analyses}: the observed information has to stay in order.
\code{inner wedge}: the
stage-wise ordering does not apply. \code{a statistic before the last lies outside}: an earlier statistic was beyond a boundary, so
the trial should have stopped there.
}

\section{Works with}{

\code{\link{gs_design}} for the design, statistics from \code{\link{logrank_test}} or the score test of \code{\link{cox}};
\code{\link{cond_power}} for the analysis of a trial still running.
}

\section{Validation}{

With a stop at the first analysis the interval is the closed form \eqn{(z \mp z_{(1+\code{level})/2})/\sqrt{I_1}}{(z -+ z_(1+level)/2)/sqrt(I_1)}
and the median unbiased estimate is \eqn{z/\sqrt{I_1}} (exact check). Compared with \pkg{rpact} 5.0.0 (\code{getAnalysisResults()},
45 designs and outcomes) the p-values agree to 4e-6 (relative) and the limits to 5e-3; the defining equation (the tail probability
at the limit equals one half of the complement of the level) is satisfied by the limits of this function to 6e-9 and by those of
\pkg{rpact} to 6e-5, computed independently with nested numerical integration. The function is about 90 times faster than
\pkg{rpact} on these cases (\code{validation/gs_design/oracle_stagewise.R}).
With observed events the recomputed boundaries equal those of \code{\link{gs_design}} (and of \pkg{rpact} \code{getDesignGroupSequential()})
built at the observed information fractions (\code{validation/gs_design/oracle_observed.R}).
}

\examples{
d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
gs_monitor(d, z = c(1.1, 3.0))             # stopped at the second analysis, rejecting
gs_monitor(d, z = c(0.4, 1.0, 2.2))        # final analysis
}
\references{
\itemize{
  \item Jennison and Turnbull (2025), ch. 9. \code{sx_references("gs_monitor")}.
  \item Lan and DeMets (1983). Discrete sequential boundaries for clinical trials. Biometrika 70:659-663.
  \item Armitage (1957). Restricted sequential procedures. Biometrika 44:9-26.
}
}
\seealso{
\code{\link{gs_design}}, \code{\link{cond_power}}, \code{\link{logrank_test}}
}
