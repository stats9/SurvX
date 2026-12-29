\name{adaptive_logrank}
\alias{adaptive_logrank}
\title{Stage-wise statistics of an adaptive survival trial from cumulative log-rank statistics}
\usage{
adaptive_logrank(
  lr,
  events,
  ratio = 1,
  planned_events = NULL,
  weights = NULL,
  design = NULL,
  crit = NULL
)
}
\arguments{
\item{lr}{the cumulative one-sided log-rank statistics \eqn{LR_1, \dots, LR_K}{LR_1, ..., LR_K}, positive when the experimental arm has fewer events than expected (benefit).
One value per analysis made so far; the sign convention of \code{\link{gs_monitor}}. The signed square root of the chi-square statistic of \code{\link{logrank_test}} (for the sign see its \code{observed} and \code{expected}) is such a statistic.}

\item{events}{the cumulative numbers of events \eqn{d_1 < \dots < d_K}{d_1 < ... < d_K} at the same analyses (the events of all subjects, both arms).}

\item{ratio}{the allocation ratio (experimental to control), one number or one per analysis; default 1.}

\item{planned_events}{the planned cumulative numbers of events at the analyses (as many as the stages of the trial), from which the weights follow (eq. 9.3). Give this, or \code{weights}, or \code{design}.}

\item{weights}{the weights \eqn{w_1, \dots, w_K}{w_1, ..., w_K} of the inverse normal statistic (positive; only their ratios matter), as many as the analyses made.}

\item{design}{an inverse normal design from \code{\link{adaptive_design}}; its weights and its critical values (the first-stage level, the final critical value or the boundaries of a
multi-stage design) are used.}

\item{crit}{the critical values \eqn{u_k}{u_k} (z scale, positive) of the stages, for the repeated confidence interval of the hazard ratio; \code{NA} for a stage without one. Default: from \code{design}, otherwise no interval.}
}
\value{
A data frame with one row per analysis: \code{stage}, \code{events}, \code{lr}, \code{z} (eq. 9.1), \code{p}, \code{weight}, \code{z_combined} (eq. 9.2), \code{hr} (eq. 9.5), \code{hr_lower} and
  \code{hr_upper} (eq. 9.7; \code{NA} without critical values), \code{est} and \code{se} (stage-wise estimate of minus the log hazard ratio and standard error).
}
\description{
Turns the cumulative one-sided log-rank statistics of a survival trial, observed at the end of each stage, into the independent stage-wise
statistics and p-values that the combination tests of \code{\link{adaptive_design}} need (the method of independent increments), with the
combined inverse normal statistic, the hazard ratio estimate, the repeated confidence interval of the hazard ratio and the stage-wise
estimate and standard error that \code{\link{adaptive_inference}} takes.

\strong{Use it when} the endpoint is a survival time, the trial was planned with \code{\link{adaptive_design}} (or any combination test) and
the number of events of the later stages may be changed after an interim analysis: the log-rank statistic computed from all data to date is
not independent of the earlier one, so it cannot be a stage-wise statistic, and this function makes it so.

\strong{Use something else when} the design is group-sequential and the number of events is as planned (\code{\link{gs_monitor}} takes the
cumulative statistics as they are), or when the endpoint is not a survival time (give the stage-wise p-values or estimates directly to
\code{\link{adaptive_analysis}} and \code{\link{adaptive_inference}}). The data-level approach by left truncation at the second stage
(Wassmer and Brannath 2016, sec. 9.1.2) is not built: the statistics of this function are the ones of sec. 9.1.1.
}
\details{
At analysis \eqn{k = 1, \dots, K} let \eqn{LR_k}{LR_k} be the one-sided log-rank statistic of all subjects recruited so far, \eqn{d_k}{d_k} the
cumulative number of events and \eqn{r_k}{r_k} the allocation ratio. The statistic of stage \eqn{k} is
\eqn{Z_k = (\sqrt{d_k} LR_k - \sqrt{d_{k-1}} LR_{k-1}) / \sqrt{d_k - d_{k-1}}}{Z_k = (sqrt(d_k) LR_k - sqrt(d_(k-1)) LR_(k-1)) / sqrt(d_k - d_(k-1))}
(eq. 9.1; \eqn{LR_0 = d_0 = 0}{LR_0 = d_0 = 0}), approximately standard normal under the null hypothesis and independent of the earlier stages, with the stage-wise p-value
\eqn{p_k = 1 - \Phi(Z_k)}{p_k = 1 - pnorm(Z_k)}. The inverse normal statistic is
\eqn{(\sum_{j \le k} w_j^2)^{-1/2} \sum_{j \le k} w_j Z_j}{sum(w_j Z_j) / sqrt(sum(w_j^2))} (eq. 9.2), with the weights fixed before the trial,
\eqn{w_k = \sqrt{\tilde d_k - \tilde d_{k-1}}}{w_k = sqrt(dplan_k - dplan_(k-1))} for the planned cumulative events \eqn{\tilde d_k}{dplan_k}, \eqn{\tilde d_0 = 0}{dplan_0 = 0} (eq. 9.3); when
the observed events equal the planned ones the statistic is the usual log-rank statistic \eqn{LR_k}{LR_k}. The unadjusted hazard ratio estimate is
\eqn{\exp(-LR_k (1 + r_k)/\sqrt{d_k r_k})}{exp(-LR_k (1 + r_k) / sqrt(d_k r_k))} (eq. 9.5, from \eqn{E(LR_k) = \sqrt{d_k}\sqrt{r_k}/(1 + r_k) \log\omega}{E(LR_k) = sqrt(d_k) sqrt(r_k) / (1 + r_k) log(omega)}, eq. 9.6, with the
sign of this package: a hazard ratio below 1 favours the experimental arm and a positive statistic means benefit). The repeated confidence interval of the hazard ratio is
the set of values for which the inverse normal statistic, centred at its mean, stays inside \eqn{\pm u_k}{+-u_k} (eq. 9.7), with the critical value \eqn{u_k}{u_k} of the design at the stage;
it is valid at every analysis, whatever changed, and is derived for designs without a provision to stop in favour of the null hypothesis. The \code{est}
and \code{se} columns are the stage-wise estimate of \eqn{-\log} hazard ratio, \eqn{Z_k / g_k}{Z_k / g_k}, and its standard error \eqn{1/g_k}{1 / g_k}, where \eqn{g_k = (d_k c_k - d_{k-1} c_{k-1}) /
\sqrt{d_k - d_{k-1}}}{g_k = (d_k c_k - d_(k-1) c_(k-1)) / sqrt(d_k - d_(k-1))} is the mean of \eqn{Z_k}{Z_k} per unit of \eqn{-\log}{-log} hazard ratio (eq. 9.6 applied to the
increment, \eqn{c_k = \sqrt{r_k}/(1 + r_k)}{c_k = sqrt(r_k) / (1 + r_k)}); with equal allocation it is \eqn{2/\sqrt{d_k - d_{k-1}}}{2 / sqrt(d_k - d_(k-1))}. This is an extension of the book's
formulas to a single stage (project rule 10(c)), checked by simulation.
}
\section{Interpreting the result}{

The columns \code{p} (or \code{z}) are the stage-wise values to give to \code{\link{adaptive_analysis}} (\code{p1}, \code{z1}) and, with \code{est} and \code{se}, to
\code{\link{adaptive_inference}} (\code{est1}, \code{se1}, \code{est2}, \code{se2}); \code{z_combined} is the statistic to compare with the boundary of the inverse normal test. The hazard ratio and its
interval are on the usual scale (below 1: benefit). The interval is wider than the ordinary confidence interval of the Cox model because it is valid at every
analysis and after any change of the design.
}

\section{Assumptions and how to check them}{

The statistics are approximately independent only for a large number of events at every stage and constant allocation (eq. 9.1; with changing allocation the means
of the increments are those of eq. 9.6 and the approximation is weaker). The adaptation may use the survival data of the first stage, censored at the interim analysis, and
the interim log-rank statistic, but \emph{no other information on subjects who are still event free} (baseline covariates, surrogate or safety endpoints): such
information predicts the later events and can inflate the type I error rate, by up to a factor of two in extreme cases (Bauer and Posch 2004, in Wassmer and Brannath 2016, sec. 9.2). The proportional
hazards assumption is that of the log-rank test. The weights must be fixed before the first analysis; \code{planned_events} must be the plan, not the observed events.
}

\section{Messages and common problems}{

\code{events must increase}: each analysis needs more events than the one before. \code{give exactly one of}: the weights come from \code{planned_events}, \code{weights} or \code{design}. \code{the design has \dots stages}:
more analyses than stages. \code{built for the inverse normal test}: Fisher's test has no weights; use the \code{p} column with \code{\link{adaptive_inference}}.
}

\section{Works with}{

\code{\link{adaptive_design}}, \code{\link{adaptive_analysis}} (events scale, \code{events1}, \code{events2}), \code{\link{adaptive_inference}}, \code{\link{logrank_test}}, \code{\link{gs_monitor}}, \code{\link{adaptive_plot}} (the hazard ratios with the repeated intervals).
}

\section{Validation}{

Equal planned and observed events give \eqn{Z_k}{Z_k} equal to the group-sequential increments and the combined statistic equal to \eqn{LR_k}{LR_k} (checked to 1e-12);
the independence, the standard normal distribution of \eqn{Z_k}{Z_k}, the coverage of the repeated interval and the type I error of the inverse normal test
with an event number changed after the interim analysis are checked by simulation of exponential survival trials with \code{\link{logrank_test}}. No other package offers this step.
}

\examples{
d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 1, alpha1 = 0.0102)
# first stage: 60 events; the second stage was planned for 60 more and is enlarged to 100
adaptive_logrank(lr = c(1.1, 2.4), events = c(60, 160), design = d)
# planned events instead of a design
adaptive_logrank(lr = 1.1, events = 60, planned_events = c(60, 120))
}
\references{
\itemize{
  \item Wassmer and Brannath (2016), ch. 9. \code{sx_references("adaptive_logrank")}.
  \item Wassmer (2006). Planning and analyzing adaptive group sequential survival trials. Biometrical Journal 48:714-729 (stated in Wassmer and Brannath 2016, sec. 9.1.1 and 9.4).
}
}
\seealso{
\code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{adaptive_inference}}, \code{\link{logrank_test}}
}
