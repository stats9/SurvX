\name{adaptive_inference}
\alias{adaptive_inference}
\title{Final inference after a two-stage adaptive design: p-values, lower confidence bounds and point estimates}
\usage{
adaptive_inference(
  design,
  p1 = NULL,
  p2 = NULL,
  est1 = NULL,
  se1 = NULL,
  est2 = NULL,
  se2 = NULL,
  level = NULL,
  w1 = NULL,
  rho = NULL,
  p = NULL
)
}
\arguments{
\item{design}{an object from \code{\link{adaptive_design}} with the test \code{"inverse_normal"} or \code{"fisher"}.}

\item{p1, p2}{the one-sided stage-wise p-values (in (0, 1)); \code{p2} is \code{NULL} (or \code{NA}) while the second stage is missing. Use these (alone) for the
p-values; or use the estimates below. Vectors give one row per trial; every other argument has one value for all trials or one for each.}

\item{est1, se1, est2, se2}{the stage-wise estimates of the effect (positive = benefit) and their standard errors. The stage-wise p-values are
\eqn{1 - \Phi(est_k/se_k)}{1 - pnorm(est_k / se_k)} for the null value 0; with them the confidence bounds and the estimates are computed. Not together with \code{p1}, \code{p2}.}

\item{level}{confidence level of the lower bounds; default \code{1 - alpha} of the design (so that a bound above 0 means that the test rejects); with \code{p} the level of the two-sided equal-tailed interval, default 0.95.}

\item{w1}{first-stage weight of the adaptively weighted estimate; default the weight of the design (inverse normal test) or \code{sqrt(1/2)} (Fisher's test). With estimates only.}

\item{rho}{first-stage weight of the fixed weighted estimate, fixed before the data; default \code{w1^2} (the planned information fraction). With estimates only.}

\item{p}{design with more than two stages (inverse normal test only): the stage-wise p-values observed up to the stopping stage (1 to \code{k} numbers in (0, 1)); the arguments of a two-stage design are then refused, as \code{p} is for a two-stage design. The result is one row: stage, combined z, boundary, decision, the overall p-value, maximum likelihood and median unbiased estimates and the confidence interval (as \code{\link{gs_monitor}}, on the scale of a statistic with information 1 at the last planned stage) at \code{level} (default 0.95).}
}
\value{
A data frame with one row per trial: \code{stage} (the stage at which the design decides: 1, 2, or \code{NA} while the second stage is missing),
  \code{decision} (\code{"reject"}, \code{"retain"} or \code{"continue"}), \code{p_value} (stage-wise ordering), \code{p_repeated}, and with estimates
  \code{lower_bound} (exact), \code{lower_bound_repeated}, \code{estimate_median_unbiased}, \code{estimate_adaptive}, \code{estimate_fixed} and
  \code{estimate_ml}. The confidence level is the attribute \code{level}. \code{NA} marks a quantity that does not exist for the outcome (for example the
  exact bound or the p-value while the trial must continue).
}
\description{
For the outcome of a trial planned with \code{\link{adaptive_design}}: the overall p-value of the stage-wise ordering and the repeated
p-value, the exact and the repeated lower confidence bound of the effect, and the point estimates (median unbiased, adaptively weighted,
fixed weighted and overall maximum likelihood), each valid whatever rule changed the second stage after the interim analysis.

\strong{Use it when} an adaptive trial has ended (or the interim result is to be reported) and the usual p-value, confidence interval and
estimate, which ignore the stopping rule and the data-driven second stage, would be wrong.

\strong{Use something else when} the trial was a planned group-sequential design whose size did not change (\code{\link{gs_monitor}} and
\code{\link{gs_rci}}, the stage-wise p-value, bounds and repeated intervals of such a design; the exact quantities of the inverse normal
test coincide with them when the weights are the planned information fractions and the sizes are as planned, sec. 8.1.1), or when only the decision and the conditional power at an interim
analysis are wanted (\code{\link{adaptive_analysis}}).
}
\details{
Let \eqn{p_1}{p1} and \eqn{p_2}{p2} be the one-sided stage-wise p-values and \eqn{C(p_1, p_2)}{C(p1, p2)} the combination function of
the design. The \emph{overall p-value} of the stage-wise ordering is \eqn{p_1}{p1} if the first stage stopped the trial and otherwise the
probability under the null hypothesis of a first-stage continuation with \eqn{C}{C} as small as observed, \eqn{\alpha_1 + P(\alpha_1 < P_1 \le
\alpha_0, C(P_1, P_2) \le C(p_1, p_2))}{alpha1 + P(alpha1 < P1 <= alpha0, C(P1, P2) <= C(p1, p2))} (Wassmer and Brannath 2016, eq. 8.1; closed form
for Fisher's test, eq. 8.2; for the inverse normal test it is the level of the combination test with the observed statistic as critical value,
sec. 8.1.1). It is exact when the trial follows the stopping rule of the design and is at most the level of the design exactly when the test rejects. The
\emph{repeated p-value} is the smallest level \eqn{\gamma}{gamma} at which the test of level \eqn{\gamma}{gamma} of the same family rejects the observed
outcome (eq. 8.3-8.4); it can be reported at either stage whatever the reason for stopping, and is conservative. The family of levels is the one
that keeps the ratios \eqn{\alpha_1/\alpha}{alpha1 / alpha} and \eqn{\alpha_0/\alpha}{alpha0 / alpha} of the design (for Fisher's test with the
first-stage level equal to the intrinsic boundary the family of eq. 8.5) and takes the critical value from the level condition; the book states that the family is
not unique, so that this choice is an extension of the method (the repeated quantities are valid for any increasing family) and the repeated
values can differ slightly from those of a different family.

With estimates \eqn{\hat\theta_k}{est_k} and standard errors \eqn{se_k}{se_k} of the effect from the two independent stages (positive = benefit),
the stage-wise p-values are \eqn{p_{k,i} = 1 - \Phi((\hat\theta_k - \theta_i)/se_k)}{p_ki = 1 - pnorm((est_k - theta_i) / se_k)} for the null value
\eqn{\theta_i}{theta_i}. The \emph{exact lower bound} at confidence level \eqn{1-\gamma}{1 - gamma} is the \eqn{\theta_i}{theta_i} at which the
overall p-value of the shifted outcome equals \eqn{\gamma}{gamma} (sec. 8.2.1, eq. 8.7-8.8); it requires that the trial followed the stopping rule of the design. The
\emph{repeated lower bound} applies the level-\eqn{\gamma}{gamma} test of the family to every \eqn{\theta_i}{theta_i} (sec. 8.2.2, explicit for the
inverse normal test, eq. 8.10) and can be reported at any stage. The \emph{median unbiased estimate} is the exact lower bound at confidence level 0.5
(sec. 8.3.3); the \emph{adaptively weighted estimate} is \eqn{(w_1\hat\theta_1/se_1 + w_2\hat\theta_2/se_2)/(w_1/se_1 + w_2/se_2)}{(w1 est1 / se1 + w2 est2 / se2) / (w1 / se1 + w2 / se2)}
(eq. 8.14); the \emph{fixed weighted estimate} is \eqn{\rho\hat\theta_1 + (1-\rho)\hat\theta_2}{rho est1 + (1 - rho) est2} with a weight fixed before the data (sec. 8.3.2); the
\emph{overall maximum likelihood estimate} weights the stages by their information \eqn{1/se_k^2}{1 / se_k^2} (sec. 8.3.1). For survival data take
\eqn{\hat\theta_k = -\log\widehat{hr}_k}{est_k = -log(hr_k)} with \eqn{se_k \approx 2/\sqrt{d_k}}{se_k = 2 / sqrt(d_k)} for \eqn{d_k}{d_k} events of the stage and equal allocation (the
stage-wise statistics of independent increments, sec. 9.1).
}
\section{Interpreting the result}{

Reject the null hypothesis when \code{p_value} is at most \code{alpha} of the design; this is the same as the decision of the combination test and the same as a
positive exact lower bound at the default level. The repeated p-value and bound are never smaller (larger bound: never larger) than the exact ones
when the trial followed the design, and are the only ones that may be reported if the trial was stopped, continued or changed for a reason that is not in
the design. When the first stage stops the trial the p-value is \code{p1}, the exact bound is the ordinary one-sided bound of the first stage and the
median unbiased estimate is the first-stage estimate. The median unbiased and the adaptively weighted estimates are the recommended estimates after an adaptive
design (sec. 8.3.5); the overall maximum likelihood estimate can be biased when the second stage depends on the interim result.
}

\section{Assumptions and how to check them}{

The stage-wise p-values come from independent data (for survival data from the independent increments of the log-rank statistic) and are uniform under the null
hypothesis; the second stage may depend on the first-stage data in any way. The exact bound and the exact p-value require that the trial was continued or stopped at
the first stage as the design says (\code{p1 <= alpha1} or \code{p1 > alpha0}); the repeated ones do not. The bounds assume normal estimates with known standard errors
that are independent of the stage-wise p-values (approximately true in large samples); for small samples the coverage is approximate (sec. 8.2.1).
}

\section{Messages and common problems}{

\code{belongs to a design with two stages} or \code{belongs to a design with more than two stages}: the data arguments of the other kind of design were given.
\code{must have one value, or one for each}: the lengths of the arguments differ. \code{belong to the point estimates}: \code{w1} or \code{rho} was given with p-values.
\code{is built for the inverse normal test only}: a multi-stage Fisher design has no stage-wise ordering in the source (sec. 8.4 of the book states the general case as open). \code{would have stopped with rejection at an earlier stage}: the p-values given contradict the stopping rule. \code{give the p-values ('p1', 'p2') or the estimates ...}: one of the two ways of giving the data. \code{the circular conditional error function ...}: the design has no
combination function, so no overall p-value of this kind exists (it has a conditional error function only). \code{second-stage data are ignored}: the first stage already
stopped the trial. \code{NA} in a bound: the family of designs has no member at that level (for example a very small confidence level with a binding futility rule).
}

\section{Works with}{

\code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{cond_error}}, \code{\link{logrank_test}} (the stage-wise statistics), \code{\link{gs_monitor}} and \code{\link{gs_rci}} (the
counterparts for a planned group-sequential design), \code{\link{adaptive_plot}} (the p-value function with the exact bound and the median unbiased estimate;
needs the estimates, not the p-values, as input).
}

\section{Validation}{

The numerical examples of Wassmer and Brannath (2016, sec. 8.1.3 and 8.2.4) are reproduced (overall p-values 0.0271 and 0.0374, first-stage repeated p-value of Fisher's test 0.2288,
exact bound 0.0102 and 0.0738, repeated bound 0.0127 and 0.103); the inverse normal results agree with \pkg{rpact} (\code{getAnalysisResults}); coverage and the
size of the p-values are checked by simulation with an adaptive second stage.
}

\examples{
d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 1, alpha1 = 0.00768)
# two stages of 20 observations each (se = 1 / sqrt(20)), no sample size change
adaptive_inference(d, est1 = 0.32, se1 = 1 / sqrt(20), est2 = 0.35, se2 = 1 / sqrt(20))
# the second stage was enlarged to 60 observations after the interim analysis
adaptive_inference(d, est1 = 0.32, se1 = 1 / sqrt(20), est2 = 0.35, se2 = 1 / sqrt(60))
# p-values only, Fisher's product test
adaptive_inference(adaptive_design("fisher", alpha = 0.025), p1 = 0.06, p2 = 0.1026)
}
\references{
\itemize{
  \item Wassmer and Brannath (2016), ch. 8. \code{sx_references("adaptive_inference")}.
  \item Brannath, Posch and Bauer (2002). Recursive combination tests. Journal of the American Statistical Association 97:236-244.
  \item Lehmacher and Wassmer (1999). Adaptive sample size calculations in group sequential trials. Biometrics 55:1286-1290.
}
}
\seealso{
\code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{gs_monitor}}, \code{\link{gs_rci}}
}
