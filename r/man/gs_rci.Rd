\name{gs_rci}
\alias{gs_rci}
\title{Repeated confidence intervals and repeated p-values at the interim analyses of a group-sequential trial}
\usage{
gs_rci(design, z, events = NULL, level = NULL)
}
\arguments{
\item{design}{an object from \code{\link{gs_design}} with \code{sides = 2} and no futility rule, inner wedge or equivalence test.}

\item{z}{the statistics observed at analyses 1, ..., t (positive when the experimental group does better).}

\item{events}{events at those analyses, or \code{NULL} (default) for the planned ones; observed events are accepted for spending
designs only.}

\item{level}{simultaneous coverage, in (0.5, 1); default \code{1 - design alpha}.}
}
\value{
A data frame with one row per analysis: \code{analysis}, \code{events}, \code{information}, \code{z}, \code{critical_value},
  \code{hr_mle}, \code{hr_lower}, \code{hr_upper}, \code{p_repeated} (limited to 1e-12 below and 0.99 above). Attributes \code{level},
  \code{alpha_design}.
}
\description{
At each analysis of a trial with a two-sided group-sequential design (\code{\link{gs_design}}), the repeated confidence interval for the
hazard ratio and the repeated p-value: a sequence of intervals that contain the true hazard ratio at all analyses simultaneously with
the chosen probability, whatever the rule by which the trial is stopped.
}
\details{
\strong{Use it when} a monitoring committee wants an interval estimate and a p-value at each interim analysis that are protected
against the repeated looks, including when the stopping boundaries are only guidelines or the information at the analyses differs from
the plan (spending designs).

\strong{Use something else when} the trial has stopped by its rule and the result is to be reported once (\code{\link{gs_monitor}}, whose
stage-wise interval is narrower but needs the stopping rule to be enforced); the design is one-sided, has a futility rule, an inner
wedge or tests equivalence (the parent test of the intervals is two-sided, without early acceptance); or only one analysis is made
(\code{\link{logrank_test}}).

The parent test is the two-sided group-sequential test of the design, with the same boundary family and spending function
but Type I error \eqn{\alpha = 1 - \code{level}}{alpha = 1 - level}; its critical values \eqn{c_k(\alpha)} satisfy
\eqn{\Pr\{|Z_k(\theta)| \ge c_k(\alpha) \mbox{ for some } k\} = \alpha}{Pr{|Z_k(theta)| >= c_k(alpha) for some k} = alpha}
(Jennison and Turnbull 2025, eq. 10.3). The repeated confidence interval at analysis \eqn{k} is the set of \eqn{\theta} not rejected,
\eqn{(\hat\theta_k - c_k/\sqrt{I_k},\ \hat\theta_k + c_k/\sqrt{I_k})}{(theta-hat_k - c_k/sqrt(I_k), theta-hat_k + c_k/sqrt(I_k))} with
\eqn{\hat\theta_k = Z_k/\sqrt{I_k}}{theta-hat_k = Z_k/sqrt(I_k)} (eq. 10.4-10.6), given for the hazard ratio \eqn{\exp(-\theta)}. The
repeated p-value is the \eqn{\alpha} at which one limit of the interval of analysis \eqn{k} equals the null value, that is the solution
of \eqn{c_k(\alpha) = |Z_k|} (sec. 10.4). Because the \eqn{c_k} are those of the parent test, the interval at the level of the design
excludes the null hazard ratio exactly when the design's boundary is crossed. With a spending design the critical values are found at
the observed information (\code{events}), as in the error spending approach (sec. 8.2); fixed boundary families need the planned
information. With a spending design only the analyses up to \eqn{k} enter the critical value of analysis \eqn{k}; with a fixed family the constant depends on all planned analyses.
}
\section{Interpreting the result}{

Each row is a confidence interval for the same hazard ratio, valid for all rows together: the probability that every interval of the
sequence contains the true hazard ratio is the level, so an interval may be shown to a monitoring committee at any look, and the
interval of a look at which the trial happens to stop keeps at least that coverage. They are wider than the usual intervals at early looks (very much so
for O'Brien-Fleming type boundaries, almost the usual width at the last look). A repeated p-value below a value \eqn{p} has probability
at most \eqn{p} of ever occurring under the null hypothesis; it is not the stage-wise p-value of \code{\link{gs_monitor}}.
}

\section{Assumptions and how to check them}{

The canonical distribution of the statistics (proportional hazards, \code{\link{ph_test}}). The information \eqn{I_k} is taken as the
Schoenfeld information of the events, which does not depend on the hazard ratio; this is the approximation of sec. 10.1 for survival data.
}

\section{Messages and common problems}{

\code{needs a two-sided design without futility}: the parent test of the intervals. \code{'events' ... fixed boundary family}: observed
events need a spending design. \code{'level'}: between 0.5 and 1.
}

\section{Works with}{

\code{\link{gs_design}}; statistics from \code{\link{logrank_test}} or the score test of \code{\link{cox}}; \code{\link{gs_monitor}} for the
result on stopping; \code{\link{cond_power}} for the chance of success.
}

\section{Validation}{

At the level of the design the critical values equal the boundaries of the design (to 1e-8); the repeated p-value at a boundary equals
the design's alpha; the defining coverage property is checked by simulation of the canonical process (all intervals contain the true value in 95
per cent, 40000 paths); the ratios of the widths reproduce Table 10.2 of Jennison and Turnbull (2025) (Pocock five analyses 1.231, O'Brien-Fleming 2.327, 1.646, 1.344,
1.164, 1.041). Compared with \pkg{rpact} 5.0.0 (\code{getAnalysisResults()}, 56 analyses of 16 designs and data sets) the repeated p-values
below 0.5 (the range \pkg{rpact} searches) differ by at most 9e-7 and the limits by at most 4.8e-3 (relative); at the first analysis, where
the limits are closed forms, the error of this function is 2e-11 and that of \pkg{rpact} 0.027. The function is about 110 times faster
(\code{validation/gs_design/oracle_rci.R}).
}

\examples{
d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
gs_rci(d, z = c(1.2, 2.0, 2.4))
}
\references{
\itemize{
  \item Jennison and Turnbull (2025), ch. 10. \code{sx_references("gs_rci")}.
  \item Jennison and Turnbull (1989). Interim analyses: the repeated confidence interval approach. Journal of the Royal Statistical Society B 51:305-361.
}
}
\seealso{
\code{\link{gs_monitor}}, \code{\link{gs_design}}, \code{\link{cond_power}}
}
