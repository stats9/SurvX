# Analysis of a running trial (R8b, stage S8): conditional power, predictive power and stochastic curtailment boundaries of a fixed-sample
# reference test (Jennison and Turnbull 2025, sec. 11.2-11.3). Layout, argument checks and printing only: every number comes from
# `sc_gs_condpower` and `sc_gs_curtail` of the core (project rule 1).

.gm_check <- function(events, events_final, alpha, sides, ratio, n_z = NULL) {
  .pw_check_vec(events, "events")
  if (!is.null(n_z) && length(events) != 1L && length(events) != n_z) stop("'events' must have one value or one per statistic in 'z'", call. = FALSE)
  if (!is.numeric(events_final) || length(events_final) != 1L || !is.finite(events_final) || events_final <= 0)
    stop("'events_final' must be one positive number: the events at the final analysis of the reference test", call. = FALSE)
  if (any(events >= events_final))
    stop("'events' must be below 'events_final' (the trial has not reached the final analysis of the reference test)", call. = FALSE)
  .pw_check_vec(alpha, "alpha", open01 = TRUE)
  if (length(alpha) != 1L) stop("'alpha' must be one number", call. = FALSE)
  if (!(length(sides) == 1L && sides %in% c(1, 2))) stop("'sides' must be 1 or 2", call. = FALSE)
  .pw_check_vec(ratio, "ratio")
  if (length(ratio) != 1L) stop("'ratio' must be one number", call. = FALSE)
  q <- .sx_ew("div", ratio, .sx_ew("add", ratio, 1))
  list(q = q, crit = .sx_ew("qnorm_comp", .sx_ew("div", alpha, as.double(sides))),
       info_final = .gs_info_events(events_final, q, 1L))
}

#' Conditional power, predictive power and stochastic curtailment of a log-rank test
#'
#' Analysis of a running trial against a fixed-sample reference test of the log-rank statistic: \code{cond_power()} gives the
#' probability that the reference test will reject at its final analysis, given the statistic observed at an interim analysis
#' (conditional power at chosen hazard ratios, or predictive power averaged over the data-supported hazard ratios);
#' \code{curtail_bounds()} gives the values of the statistic at which that probability reaches a chosen level, the stopping
#' boundaries of stochastic curtailment (Lan, Simon and Halperin 1982).
#'
#' \strong{Use it when} an interim log-rank statistic is available and one asks how likely the planned final analysis is to be
#' significant (to communicate with investigators, to judge futility, or to define stopping boundaries with a bound on the error
#' rates that holds for any timing of analyses).
#'
#' \strong{Use something else when} the trial was planned with a group-sequential design whose boundaries are to be applied
#' (\code{\link{gs_design}}); a hazard ratio is not the effect (cause-specific, subdistribution, restricted mean); or the
#' hazards are not proportional (the statistics are then not of the canonical form assumed here).
#'
#' @details The statistic \eqn{Z_k} at information \eqn{I_k} and the statistic \eqn{Z_K} at the final information \eqn{I_K} of the
#' reference test have, given \eqn{Z_k = z_k}, the normal distribution with mean
#' \eqn{z_k\sqrt{I_k/I_K} + \theta(I_K - I_k)/\sqrt{I_K}}{z_k sqrt(I_k/I_K) + theta (I_K - I_k)/sqrt(I_K)} and variance \eqn{1 - I_k/I_K}
#' (Jennison and Turnbull 2025, eq. 11.2), with the drift \eqn{\theta = -\log(\code{hr})}{theta = -log(hr)} and the information of the
#' log-rank statistic with \eqn{d} events equal to \eqn{d\,q(1-q)}{d q (1-q)}, \eqn{q} the share of the experimental group (Schoenfeld
#' 1983). The conditional power is the probability that \eqn{Z_K} exceeds the critical value (eq. 11.3; for two sides the probability
#' that \eqn{|Z_K|} does), evaluated at the null hazard ratio 1, at the alternative \code{hr} and at the estimate
#' \eqn{\hat\theta = z_k/\sqrt{I_k}}{theta-hat = z_k / sqrt(I_k)} of the interim analysis. The predictive power averages the conditional
#' power over the posterior of \eqn{\theta}, normal with mean \eqn{z_k/\sqrt{I_k}}{z_k / sqrt(I_k)} and variance \eqn{1/I_k}, which is the
#' posterior of a flat prior (eq. 11.6-11.9, 11.12). The stopping rule of Lan, Simon and Halperin stops and rejects when the
#' conditional power at the null hazard ratio is at least \code{gamma} (eq. 11.4) and, one-sided, stops and accepts the null hypothesis when the conditional power at
#' \code{hr} is at most \code{1 - gamma} (eq. 11.5); the same rules with the predictive power give eq. 11.10-11.12. The type I error
#' of the rule with conditional power is at most \code{alpha / gamma} whatever the timing of the analyses (their martingale argument,
#' sec. 11.2); no such bound holds for predictive power, whose error rates have to be computed for the planned schedule.
#'
#' @param z observed log-rank statistics at the interim analyses (positive when the experimental group has fewer events than
#'   expected under the null hypothesis); for \code{cond_power()} only.
#' @param events events observed at the interim analyses (one number, or one per statistic); below \code{events_final}.
#' @param events_final events at the final analysis of the reference test.
#' @param alpha type I error of the reference test, in (0, 1); the total over both tails when \code{sides = 2}. Default 0.05.
#' @param sides 1 or 2 (default).
#' @param ratio allocation ratio, experimental per control subject (default 1).
#' @param hr hazard ratio of the alternative (experimental over control), or \code{NULL}. \code{cond_power()}: when given adds the
#'   conditional power at it. \code{curtail_bounds()}: needed for the boundary that stops to accept the null hypothesis (one-sided
#'   conditional power).
#' @param type \code{"conditional"} (default) or \code{"predictive"}.
#' @param gamma level of the stopping rule, between 0.5 and 1 (default 0.8; Jennison and Turnbull 2025 recommend 0.8 or 0.9).
#' @return A data frame with one row per analysis. \code{cond_power()}: \code{events}, \code{information}, \code{z},
#'   \code{hr_estimate} (the hazard ratio estimated at the analysis, \code{exp(-z / sqrt(information))}), and for
#'   \code{type = "conditional"} \code{power_null}, \code{power_alternative} (only with \code{hr}) and \code{power_estimate}; for
#'   \code{type = "predictive"} \code{power}. \code{curtail_bounds()}: \code{events}, \code{information}, \code{z_reject}, \code{hr_reject}
#'   and, where it applies, \code{z_accept}, \code{hr_accept} (hazard-ratio limits \code{exp(-z / sqrt(information))}). Attributes
#'   \code{information_final}, \code{events_final}, \code{critical_value}, \code{sides}, \code{type}.
#' @section Interpreting the result:
#' A conditional power at the null hazard ratio near 1 says that the reference test would reject even if the treatment had no effect, which
#' is the basis for stopping early for efficacy; a conditional power at the planned alternative near 0 says the planned effect can no
#' longer be shown, the basis for stopping for futility (\code{1 - power_alternative} is the futility index of Ware, Muller and Braunwald
#' 1985). The power at the current estimate is what happens if the trend continues. The predictive power takes the uncertainty about the
#' hazard ratio into account and is therefore pulled towards 0.5 compared with the power at the estimate when the latter is extreme.
#' The boundaries are on the scale of the statistic: stop when the observed statistic at that number of events is beyond them.
#' @section Assumptions and how to check them:
#' Proportional hazards between the groups, so that the log-rank statistic follows the canonical joint distribution (check with
#' \code{\link{ph_test}}); the information is the Schoenfeld information of the events, so the future events accrue in the same way; the
#' reference test is a single fixed-sample test at \code{events_final}. For the predictive power, a flat prior on the log hazard ratio.
#' @section Messages and common problems:
#' \code{'events' must be below 'events_final'}: the interim analysis must precede the final one of the reference test.
#' \code{two-sided boundary to accept}: only the boundaries that stop to reject are offered for two sides; early acceptance of the null
#' hypothesis in a two-sided test needs an inner wedge (\code{\link{gs_design}}). For \code{type = "conditional"} and two sides the
#' boundary uses the null hazard ratio (\code{hr} is ignored).
#' @section Works with:
#' The statistics can come from \code{\link{logrank_test}} (the \code{z} of a one-sided orientation: positive when the experimental group
#' does better) or from the score test of \code{\link{cox}}; the events and the final events from \code{\link{gs_design}}
#' (\code{as.data.frame()}) or \code{\link{sample_size_surv}}. The boundaries can be compared with those of a group-sequential design.
#' @section Validation:
#' The example of Jennison and Turnbull (2025, sec. 11.2: final information 262.7, half of the information, estimate -0.1) gives a
#' conditional power of 0.052 at the alternative (the book: approximately 0.05) and the boundary 3.61 for the rejection at
#' \eqn{\gamma = 0.8} (Figure 11.2). The conditional power at a boundary equals \code{gamma} to machine precision, the predictive power
#' equals the average of the conditional power over the posterior by numerical integration, and an independent simulation of the future events reproduces both (\code{r/tests/testthat/test-gs-monitor.R}). No other package computes
#' these quantities for the log-rank statistic with the same inputs, so no comparison of speed applies.
#' @references
#' \itemize{
#'   \item Jennison and Turnbull (2025), sec. 11.2-11.3. \code{sx_references("cond_power")}.
#'   \item Lan, Simon and Halperin (1982). Stochastically curtailed tests in long-term clinical trials. Sequential Analysis 1:207-219.
#' }
#' @seealso \code{\link{gs_design}}, \code{\link{sample_size_surv}}, \code{\link{logrank_test}}
#' @examples
#' # half of the 263 planned events observed, trend towards no benefit
#' cond_power(z = -1.15, events = 131, events_final = 263, alpha = 0.05, sides = 1, hr = 0.7)
#' cond_power(z = 1.2, events = 131, events_final = 263, type = "predictive")
#' curtail_bounds(events = c(66, 131, 197), events_final = 263, alpha = 0.05, sides = 1, hr = 0.7)
#' @export
cond_power <- function(z, events, events_final, alpha = 0.05, sides = 2L, ratio = 1, hr = NULL, type = c("conditional", "predictive")) {
  .sx_check_args()
  type <- match.arg(type)
  if (!is.numeric(z) || !length(z) || anyNA(z) || any(!is.finite(z))) stop("'z' must be finite numbers", call. = FALSE)
  s <- .gm_check(events, events_final, alpha, sides, ratio, length(z))
  if (!is.null(hr)) { .pw_check_vec(hr, "hr"); if (length(hr) != 1L) stop("'hr' must be one number", call. = FALSE) }
  n <- length(z)
  ev <- rep_len(as.double(events), n)
  info <- .gs_info_events(ev, s$q, 1L)
  out <- data.frame(events = ev, information = info, z = as.double(z), hr_estimate = .gs_scales(info, z)$hr)
  if (type == "predictive") {
    out$power <- .gs_condpower(info, z, s$info_final, s$crit, sides, 1L)
  } else {
    out$power_null <- .gs_condpower(info, z, s$info_final, s$crit, sides, 0L, rep(0, n))
    if (!is.null(hr)) out$power_alternative <- .gs_condpower(info, z, s$info_final, s$crit, sides, 0L, rep(.sx_ew("neg", .sx_ew("log", hr)), n))
    out$power_estimate <- .gs_condpower(info, z, s$info_final, s$crit, sides, 0L, .sx_ew("div", z, .sx_ew("sqrt", info)))
  }
  attr(out, "information_final") <- s$info_final; attr(out, "events_final") <- as.double(events_final); attr(out, "critical_value") <- s$crit
  attr(out, "sides") <- as.integer(sides); attr(out, "type") <- type
  out
}

#' @rdname cond_power
#' @export
curtail_bounds <- function(events, events_final, alpha = 0.05, sides = 2L, ratio = 1, hr = NULL, type = c("conditional", "predictive"),
                           gamma = 0.8) {
  .sx_check_args()
  type <- match.arg(type)
  s <- .gm_check(events, events_final, alpha, sides, ratio)
  if (!is.numeric(gamma) || length(gamma) != 1L || !is.finite(gamma) || gamma <= 0.5 || gamma >= 1)
    stop("'gamma' must be one number between 0.5 and 1 (exclusive)", call. = FALSE)
  if (!is.null(hr)) { .pw_check_vec(hr, "hr"); if (length(hr) != 1L) stop("'hr' must be one number", call. = FALSE) }
  info <- .gs_info_events(as.double(events), s$q, 1L)
  kind <- if (type == "conditional") 0L else 1L
  zr <- .gs_curtail(info, s$info_final, s$crit, sides, kind, 0L, 0, gamma)
  out <- data.frame(events = as.double(events), information = info, z_reject = zr, hr_reject = .gs_scales(info, zr)$hr)
  if (sides == 1 && (kind == 1L || !is.null(hr))) {
    za <- .gs_curtail(info, s$info_final, s$crit, sides, kind, 1L, if (kind == 0L) .sx_ew("neg", .sx_ew("log", hr)) else 0, gamma)
    out$z_accept <- za; out$hr_accept <- .gs_scales(info, za)$hr
  }
  attr(out, "information_final") <- s$info_final; attr(out, "events_final") <- as.double(events_final); attr(out, "critical_value") <- s$crit
  attr(out, "sides") <- as.integer(sides); attr(out, "type") <- type
  out
}

# Boundaries of a spending design recomputed at the information observed at the first analyses (error spending approach: the
# spending function is evaluated at the observed fraction of the planned maximum information; Lan and DeMets 1983; Jennison and Turnbull
# 2025, sec. 8.2.2-8.2.3). The later analyses keep their planned information. Layout only: every number comes from `sc_gs_*`.
.gs_observed_bounds <- function(design, events) {
  s <- design@settings; K <- length(design@info); t <- length(events)
  if (s$boundary != "spending")
    stop("'events' differ from the planned events and the design uses a fixed boundary family: observed events need a spending design", call. = FALSE)
  if (s$futility == "inner_wedge") stop("the design has an inner wedge: observed events are not offered", call. = FALSE)
  if (t > K) stop("'events' has more values than the design has analyses", call. = FALSE)
  info <- c(.gs_info_events(events, s$q, 1L), if (t < K) design@info[(t + 1L):K])
  if (is.unsorted(info, strictly = TRUE))
    stop("'events' must be increasing and below the planned events of the later analyses", call. = FALSE)
  frac <- .sx_ew("div", info, design@info[K])
  frac[K] <- 1                         # the last analysis spends all that remains
  if (K > 1L && frac[K - 1L] >= 1) stop("'events' must be below the planned events of the final analysis", call. = FALSE)
  theta <- .gs_drift(s)
  cum_alpha <- .gs_spend(.gs_families[[s$spending]], s$spending_par, s$tail, frac)
  b <- if (s$futility == "none") {
    .gs_bounds_spend(info, cum_alpha, two_sided = s$sides == 2L, r = s$grid)
  } else {
    cum_beta <- .gs_spend(.gs_families[[s$futility_spending]], s$futility_par, .sx_ew("complement", s$power), frac)
    mode <- c(binding = 0L, non_binding = 1L)[[s$futility]]
    o <- .gs_bounds_beta(info, theta, cum_alpha, cum_beta, mode, s$grid)
    if (o$kend < K) stop("the futility rule ends the test before the last analysis at the observed information", call. = FALSE)
    o
  }
  list(upper = b$upper, lower = b$lower, info = info)
}

#' Inference on stopping a group-sequential trial: stage-wise p-value, confidence interval and median unbiased estimate
#'
#' Analysis of a trial run with a group-sequential design (\code{\link{gs_design}}) once it has stopped, or reached its final
#' analysis: the statistics observed at the analyses give the decision of the design and, with the stage-wise ordering of the sample
#' space, the p-value, the confidence interval for the hazard ratio and the median unbiased estimate that account for the sequential
#' stopping rule.
#'
#' \strong{Use it when} a trial was planned with a group-sequential design and one reports the result on stopping (the naive p-value and
#' confidence interval of the last statistic ignore the repeated looks and are biased). The analyses may have taken place at other
#' numbers of events than planned when the design uses a spending function: the boundaries are then recomputed at the observed events.
#'
#' \strong{Use something else when} the information at the analyses differs from the planned one and the design uses a fixed boundary
#' family (Pocock, O'Brien-Fleming, Wang-Tsiatis, Haybittle-Peto: the boundaries cannot be recomputed and the call is refused); the design has an inner wedge (the stage-wise ordering needs interval
#' continuation regions; the maximum likelihood ordering of Jennison and Turnbull 2025, sec. 9.5, is not offered); the analysis is
#' of a fixed-sample trial (\code{\link{logrank_test}}); or only the chance of a significant final result is wanted
#' (\code{\link{cond_power}}).
#'
#' @details The statistics \eqn{Z_1, \ldots, Z_K} of the log-rank test have the canonical joint distribution with drift \eqn{\theta =
#' -\log(\mathrm{HR})}{theta = -log(HR)} (Jennison and Turnbull 2025, eq. 3.1). With the continuation regions \eqn{(a_k, b_k)} of the
#' design, the trial stops at the first analysis \eqn{T} with \eqn{Z_T} outside its region. The outcomes \eqn{(t, z)} are ordered
#' stage-wise (sec. 9.4, ordering A): an outcome at an earlier analysis beyond the upper boundary is above every outcome at a later
#' one, and within an analysis the larger \eqn{z} is above. The one-sided upper p-value is the probability under \eqn{\theta = 0} of an
#' outcome at or above the observed one, the lower p-value the probability of one at or below it, and the two-sided p-value is twice
#' the smaller (sec. 9.4); the probabilities are the sums of the sub-densities of the recursion of Armitage, McPherson and Rowe
#' (eq. 9.4-9.6), computed with the numerical integration of the design (\code{grid}). The equal-tailed confidence interval for
#' \eqn{\theta} is the set of values for which the observed outcome is neither in the upper nor in the lower tail of
#' coverage-complement \eqn{(1 - \code{level})/2} (eq. 9.10-9.14; the probability of the upper tail increases with \eqn{\theta} for
#' this ordering, sec. 9.5); the median unbiased estimate is the value for which the upper tail has probability 0.5 (sec. 9.6). The
#' maximum likelihood estimate is \eqn{Z_T/\sqrt{I_T}} (sec. 9.2). The limits are reported for the hazard ratio, \eqn{\exp(-\theta)}. For a design with a
#' non-inferiority \code{margin} the drift is \eqn{\theta = \log(\mathrm{margin}) - \log(\mathrm{HR})}{theta = log(margin) - log(HR)}
#' (sec. 7.2), the hazard ratios are \eqn{\mathrm{margin}\,\exp(-\theta)}{margin * exp(-theta)}, and the p-values refer to the null
#' hypothesis of a hazard ratio equal to the margin.
#' When the trial stops at the first analysis the interval is the usual one, and from the second analysis on it is shifted towards the
#' null value and may, after a large overshoot, not contain the maximum likelihood estimate (sec. 9.5).
#'
#' With \code{events} different from the planned ones, the error spending approach is used (Lan and DeMets 1983; Jennison and Turnbull
#' 2025, sec. 8.2): the cumulative error spent at analysis \eqn{k} is the spending function at the observed fraction
#' \eqn{I_k/I_{max}}{I_k / I_max} of the planned maximum information (the final analysis spends the rest), the observed information is the Schoenfeld information
#' of the events (equal to \eqn{d\,q(1-q)}{d q (1-q)}), the later analyses keep their planned information, and the boundaries of
#' analyses 1 to \eqn{t}, with the futility boundaries of a binding or non-binding design, are recomputed by the recursion of the design
#' at these values. The stage-wise p-value, interval and estimate use these boundaries and the observed information.
#'
#' @param design an object from \code{\link{gs_design}}, one-sided or two-sided, without an inner wedge.
#' @param z the statistics observed at analyses 1, 2, ..., t (positive when the experimental group does better), one per analysis up to
#'   the one at which the trial stopped or the last analysis reached; at most the number of analyses of the design.
#' @param events events observed at those analyses (one per statistic, increasing, each below the planned events of the next analysis),
#'   or \code{NULL} (default) for the planned ones. Values that differ from the planned events need a spending design (see
#'   \dQuote{Use something else when}).
#' @param level confidence level, in (0, 1); default 0.95.
#' @return A one-row data frame with \code{analysis} (t), \code{decision} (\code{"reject (efficacy)"}, \code{"stop (futility)"},
#'   \code{"final: not rejected"}, \code{"final: rejected"} or \code{"continue"}), \code{z}, \code{information}, \code{p_upper},
#'   \code{p_lower}, \code{p_two_sided}, \code{hr_mle}, \code{hr_median_unbiased}, \code{hr_lower}, \code{hr_upper}; the inference
#'   columns are \code{NA} while the decision is \code{"continue"}. Attributes \code{level}, \code{ordering}.
#' @section Interpreting the result:
#' The stage-wise p-value is below the significance level of the design exactly when the design rejects, so the report and the decision
#' agree. The interval is for the hazard ratio of the whole trial; it is longer than the naive interval when the trial stopped after the
#' first analysis, and is not symmetric about the maximum likelihood estimate. The median unbiased estimate is the value that the
#' estimate is as likely to exceed as to fall short of; it is nearer to the null value than the maximum likelihood estimate after an
#' early stop.
#' @section Assumptions and how to check them:
#' The canonical distribution of the statistics (proportional hazards, \code{\link{ph_test}}), the boundaries of the design applied at
#' the planned information, and a stopping rule that depends only on the statistics (not on other data).
#' @section Messages and common problems:
#' \code{'events' differ from the planned events and the design uses a fixed boundary family}: observed events need a spending design.
#' \code{'events' must be increasing and below the planned events of the later analyses}: the observed information has to stay in order.
#' \code{inner wedge}: the
#' stage-wise ordering does not apply. \code{a statistic before the last lies outside}: an earlier statistic was beyond a boundary, so
#' the trial should have stopped there.
#' @section Works with:
#' \code{\link{gs_design}} for the design, statistics from \code{\link{logrank_test}} or the score test of \code{\link{cox}};
#' \code{\link{cond_power}} for the analysis of a trial still running.
#' @section Validation:
#' With a stop at the first analysis the interval is the closed form \eqn{(z \mp z_{(1+\code{level})/2})/\sqrt{I_1}}{(z -+ z_(1+level)/2)/sqrt(I_1)}
#' and the median unbiased estimate is \eqn{z/\sqrt{I_1}} (exact check). Compared with \pkg{rpact} 5.0.0 (\code{getAnalysisResults()},
#' 45 designs and outcomes) the p-values agree to 4e-6 (relative) and the limits to 5e-3; the defining equation (the tail probability
#' at the limit equals one half of the complement of the level) is satisfied by the limits of this function to 6e-9 and by those of
#' \pkg{rpact} to 6e-5, computed independently with nested numerical integration. The function is about 90 times faster than
#' \pkg{rpact} on these cases (\code{validation/gs_design/oracle_stagewise.R}).
#' With observed events the recomputed boundaries equal those of \code{\link{gs_design}} (and of \pkg{rpact} \code{getDesignGroupSequential()})
#' built at the observed information fractions (\code{validation/gs_design/oracle_observed.R}).
#' @references
#' \itemize{
#'   \item Jennison and Turnbull (2025), ch. 9. \code{sx_references("gs_monitor")}.
#'   \item Lan and DeMets (1983). Discrete sequential boundaries for clinical trials. Biometrika 70:659-663.
#'   \item Armitage (1957). Restricted sequential procedures. Biometrika 44:9-26.
#' }
#' @seealso \code{\link{gs_design}}, \code{\link{cond_power}}, \code{\link{logrank_test}}
#' @examples
#' d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
#' gs_monitor(d, z = c(1.1, 3.0))             # stopped at the second analysis, rejecting
#' gs_monitor(d, z = c(0.4, 1.0, 2.2))        # final analysis
#' @export
gs_monitor <- function(design, z, events = NULL, level = 0.95) {
  .sx_check_args()
  if (!S7::S7_inherits(design, SurvXGSDesign)) stop("'design' must be a design from gs_design()", call. = FALSE)
  if (!is.numeric(z) || !length(z) || anyNA(z) || any(!is.finite(z))) stop("'z' must be finite numbers, one per analysis up to the last one observed", call. = FALSE)
  K <- length(design@info)
  if (length(z) > K) stop("'z' has more values (", length(z), ") than the design has analyses (", K, ")", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) stop("'level' must be one number in (0, 1)", call. = FALSE)
  if (!is.null(design@bounds$inner)) stop("the design has an inner wedge: the stage-wise ordering needs interval continuation regions (not offered)", call. = FALSE)
  t <- length(z)
  planned <- design@table$events
  obs <- NULL
  if (!is.null(events)) {
    .pw_check_vec(events, "events")
    if (length(events) != t) stop("'events' must have one value per statistic in 'z'", call. = FALSE)
    if (any(abs(events - planned[seq_len(t)]) > 1e-8 * planned[seq_len(t)])) obs <- as.double(events)
  }
  if (is.null(obs)) {
    a <- design@bounds$lower; b <- design@bounds$upper
    info_t <- design@info[seq_len(t)]
  } else {
    ob <- .gs_observed_bounds(design, obs)
    a <- ob$lower; b <- ob$upper
    info_t <- ob$info[seq_len(t)]
  }
  if (is.null(a)) a <- rep(-Inf, K)
  a[!is.finite(a)] <- -Inf; b[!is.finite(b)] <- Inf
  if (t > 1L && any(z[seq_len(t - 1L)] <= a[seq_len(t - 1L)] | z[seq_len(t - 1L)] >= b[seq_len(t - 1L)]))
    stop("a statistic before the last lies outside its continuation region: the trial should have stopped at that analysis", call. = FALSE)
  info <- info_t
  zt <- z[t]
  stopped <- zt >= b[t] || zt <= a[t]
  dec <- if (t == K) (if (zt >= b[t]) "final: rejected" else if (zt <= a[t] && design@settings$sides == 2) "final: rejected" else "final: not rejected")
         else if (zt >= b[t]) "reject (efficacy)" else if (zt <= a[t]) "stop (futility)" else "continue"
  if (t == K && design@settings$sides == 1 && is.finite(a[t]) && a[t] < b[t]) stop("the last boundary of the design is not a single value", call. = FALSE)
  out <- data.frame(analysis = t, decision = dec, z = zt, information = info[t], p_upper = NA_real_, p_lower = NA_real_, p_two_sided = NA_real_,
                    hr_mle = NA_real_, hr_median_unbiased = NA_real_, hr_lower = NA_real_, hr_upper = NA_real_)
  if (dec != "continue") {
    s <- .gs_stagewise(info, a[seq_len(t)], b[seq_len(t)], zt, level, as.integer(design@settings$grid))
    # theta = log(margin) - log(HR) (Jennison and Turnbull 2025, sec. 7.2: the null value of a non-inferiority test is shifted)
    lm <- if (design@settings$margin > 1) .sx_ew("log", design@settings$margin) else 0
    ehr <- function(x) .sx_ew("exp", .sx_ew("sub", lm, x))
    out[c("p_upper", "p_lower", "p_two_sided")] <- s[c("p_upper", "p_lower", "p_two")]
    out$hr_mle <- ehr(s[["mle"]]); out$hr_median_unbiased <- ehr(s[["mue"]])
    out$hr_lower <- ehr(s[["ci_hi"]]); out$hr_upper <- ehr(s[["ci_lo"]])
  }
  attr(out, "level") <- level; attr(out, "ordering") <- "stage-wise"
  out
}

#' Repeated confidence intervals and repeated p-values at the interim analyses of a group-sequential trial
#'
#' At each analysis of a trial with a two-sided group-sequential design (\code{\link{gs_design}}), the repeated confidence interval for the
#' hazard ratio and the repeated p-value: a sequence of intervals that contain the true hazard ratio at all analyses simultaneously with
#' the chosen probability, whatever the rule by which the trial is stopped.
#'
#' \strong{Use it when} a monitoring committee wants an interval estimate and a p-value at each interim analysis that are protected
#' against the repeated looks, including when the stopping boundaries are only guidelines or the information at the analyses differs from
#' the plan (spending designs).
#'
#' \strong{Use something else when} the trial has stopped by its rule and the result is to be reported once (\code{\link{gs_monitor}}, whose
#' stage-wise interval is narrower but needs the stopping rule to be enforced); the design is one-sided, has a futility rule, an inner
#' wedge or tests equivalence (the parent test of the intervals is two-sided, without early acceptance); or only one analysis is made
#' (\code{\link{logrank_test}}).
#'
#' @details The parent test is the two-sided group-sequential test of the design, with the same boundary family and spending function
#' but Type I error \eqn{\alpha = 1 - \code{level}}{alpha = 1 - level}; its critical values \eqn{c_k(\alpha)} satisfy
#' \eqn{\Pr\{|Z_k(\theta)| \ge c_k(\alpha) \mbox{ for some } k\} = \alpha}{Pr{|Z_k(theta)| >= c_k(alpha) for some k} = alpha}
#' (Jennison and Turnbull 2025, eq. 10.3). The repeated confidence interval at analysis \eqn{k} is the set of \eqn{\theta} not rejected,
#' \eqn{(\hat\theta_k - c_k/\sqrt{I_k},\ \hat\theta_k + c_k/\sqrt{I_k})}{(theta-hat_k - c_k/sqrt(I_k), theta-hat_k + c_k/sqrt(I_k))} with
#' \eqn{\hat\theta_k = Z_k/\sqrt{I_k}}{theta-hat_k = Z_k/sqrt(I_k)} (eq. 10.4-10.6), given for the hazard ratio \eqn{\exp(-\theta)}. The
#' repeated p-value is the \eqn{\alpha} at which one limit of the interval of analysis \eqn{k} equals the null value, that is the solution
#' of \eqn{c_k(\alpha) = |Z_k|} (sec. 10.4). Because the \eqn{c_k} are those of the parent test, the interval at the level of the design
#' excludes the null hazard ratio exactly when the design's boundary is crossed. With a spending design the critical values are found at
#' the observed information (\code{events}), as in the error spending approach (sec. 8.2); fixed boundary families need the planned
#' information. With a spending design only the analyses up to \eqn{k} enter the critical value of analysis \eqn{k}; with a fixed family the constant depends on all planned analyses.
#'
#' @param design an object from \code{\link{gs_design}} with \code{sides = 2} and no futility rule, inner wedge or equivalence test.
#' @param z the statistics observed at analyses 1, ..., t (positive when the experimental group does better).
#' @param events events at those analyses, or \code{NULL} (default) for the planned ones; observed events are accepted for spending
#'   designs only.
#' @param level simultaneous coverage, in (0.5, 1); default \code{1 - design alpha}.
#' @return A data frame with one row per analysis: \code{analysis}, \code{events}, \code{information}, \code{z}, \code{critical_value},
#'   \code{hr_mle}, \code{hr_lower}, \code{hr_upper}, \code{p_repeated} (limited to 1e-12 below and 0.99 above). Attributes \code{level},
#'   \code{alpha_design}.
#' @section Interpreting the result:
#' Each row is a confidence interval for the same hazard ratio, valid for all rows together: the probability that every interval of the
#' sequence contains the true hazard ratio is the level, so an interval may be shown to a monitoring committee at any look, and the
#' interval of a look at which the trial happens to stop keeps at least that coverage. They are wider than the usual intervals at early looks (very much so
#' for O'Brien-Fleming type boundaries, almost the usual width at the last look). A repeated p-value below a value \eqn{p} has probability
#' at most \eqn{p} of ever occurring under the null hypothesis; it is not the stage-wise p-value of \code{\link{gs_monitor}}.
#' @section Assumptions and how to check them:
#' The canonical distribution of the statistics (proportional hazards, \code{\link{ph_test}}). The information \eqn{I_k} is taken as the
#' Schoenfeld information of the events, which does not depend on the hazard ratio; this is the approximation of sec. 10.1 for survival data.
#' @section Messages and common problems:
#' \code{needs a two-sided design without futility}: the parent test of the intervals. \code{'events' ... fixed boundary family}: observed
#' events need a spending design. \code{'level'}: between 0.5 and 1.
#' @section Works with:
#' \code{\link{gs_design}}; statistics from \code{\link{logrank_test}} or the score test of \code{\link{cox}}; \code{\link{gs_monitor}} for the
#' result on stopping; \code{\link{cond_power}} for the chance of success.
#' @section Validation:
#' At the level of the design the critical values equal the boundaries of the design (to 1e-8); the repeated p-value at a boundary equals
#' the design's alpha; the defining coverage property is checked by simulation of the canonical process (all intervals contain the true value in 95
#' per cent, 40000 paths); the ratios of the widths reproduce Table 10.2 of Jennison and Turnbull (2025) (Pocock five analyses 1.231, O'Brien-Fleming 2.327, 1.646, 1.344,
#' 1.164, 1.041). Compared with \pkg{rpact} 5.0.0 (\code{getAnalysisResults()}, 56 analyses of 16 designs and data sets) the repeated p-values
#' below 0.5 (the range \pkg{rpact} searches) differ by at most 9e-7 and the limits by at most 4.8e-3 (relative); at the first analysis, where
#' the limits are closed forms, the error of this function is 2e-11 and that of \pkg{rpact} 0.027. The function is about 110 times faster
#' (\code{validation/gs_design/oracle_rci.R}).
#' @references
#' \itemize{
#'   \item Jennison and Turnbull (2025), ch. 10. \code{sx_references("gs_rci")}.
#'   \item Jennison and Turnbull (1989). Interim analyses: the repeated confidence interval approach. Journal of the Royal Statistical Society B 51:305-361.
#' }
#' @seealso \code{\link{gs_monitor}}, \code{\link{gs_design}}, \code{\link{cond_power}}
#' @examples
#' d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
#' gs_rci(d, z = c(1.2, 2.0, 2.4))
#' @export
gs_rci <- function(design, z, events = NULL, level = NULL) {
  .sx_check_args()
  if (!S7::S7_inherits(design, SurvXGSDesign)) stop("'design' must be a design from gs_design()", call. = FALSE)
  s <- design@settings
  if (s$sides != 2L || s$futility != "none" || .gs_is_equiv(s))
    stop("needs a two-sided design without futility, inner wedge or equivalence test (the parent test of the intervals)", call. = FALSE)
  if (!is.numeric(z) || !length(z) || anyNA(z) || any(!is.finite(z))) stop("'z' must be finite numbers, one per analysis", call. = FALSE)
  K <- length(design@info); t <- length(z)
  if (t > K && s$boundary != "spending") stop("'z' has more values than the design has analyses", call. = FALSE)
  if (is.null(level)) level <- .sx_ew("complement", s$alpha)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0.5 || level >= 1) stop("'level' must be one number between 0.5 and 1", call. = FALSE)
  spend <- s$boundary == "spending"
  planned_ev <- design@table$events
  if (is.null(events)) {
    if (t > K) stop("'z' has more values (", t, ") than the design has analyses (", K, "): give 'events'", call. = FALSE)
    ev <- planned_ev[seq_len(t)]
  } else {
    .pw_check_vec(events, "events")
    if (length(events) != t) stop("'events' must have one value per statistic in 'z'", call. = FALSE)
    if (!spend && any(abs(events - planned_ev[seq_len(t)]) > 1e-8 * planned_ev[seq_len(t)]))
      stop("'events' differ from the planned events and the design uses a fixed boundary family: observed events need a spending design", call. = FALSE)
    if (is.unsorted(events, strictly = TRUE)) stop("'events' must be increasing", call. = FALSE)
    ev <- as.double(events)
  }
  info <- .gs_info_events(ev, s$q, 1L)
  frac <- .sx_ew("div", info, design@info[K])
  sh <- if (!spend) .gs_boundary_shape(s$boundary, s$boundary_par, s$frac) else list(shape = rep(1, t), free = rep(TRUE, t))
  alpha <- .sx_ew("complement", level)
  rows <- vector("list", t)
  for (k in seq_len(t)) {
    o <- if (spend) .gs_rci(info[seq_len(k)], k, 0L, .gs_families[[s$spending]], s$spending_par, frac[seq_len(k)], sh$shape[seq_len(k)],
                            sh$free[seq_len(k)], alpha, z[k], as.integer(s$grid))
         else .gs_rci(design@info, k, 1L, 0L, 0, s$frac, sh$shape, sh$free, alpha, z[k], as.integer(s$grid))
    rows[[k]] <- c(crit = o[["crit"]], p = o[["p_repeated"]])
  }
  m <- do.call(rbind, rows)
  se <- .sx_ew("div", rep(1, t), .sx_ew("sqrt", info))
  th <- .sx_ew("mul", z, se)
  w <- .sx_ew("mul", m[, "crit"], se)
  ehr <- function(x) .sx_ew("exp", .sx_ew("neg", x))
  out <- data.frame(analysis = seq_len(t), events = ev, information = info, z = as.double(z), critical_value = m[, "crit"],
                    hr_mle = ehr(th), hr_lower = ehr(.sx_ew("add", th, w)), hr_upper = ehr(.sx_ew("sub", th, w)), p_repeated = m[, "p"])
  attr(out, "level") <- level; attr(out, "alpha_design") <- s$alpha
  out
}

#' Derived group-sequential tests from repeated confidence intervals
#'
#' @description Decision rules built from the repeated confidence intervals of \code{\link{gs_rci}}: a one-sided test of the null hypothesis
#' of no effect against a hazard ratio \code{hr}, a two-sided test with early acceptance of the null hypothesis, and a two-sided test of
#' equivalence. The rules can be applied to the data of a running trial, and the intervals stay valid whatever decision is taken.
#'
#' \strong{Use it when} a monitoring committee wants a formal stop or continue rule from the same intervals it is shown
#' (\code{\link{gs_rci}}), including a rule to stop for lack of effect, or an equivalence decision.
#'
#' \strong{Use something else when} the boundaries of the planned test are enough, or an exact stage-wise p-value is wanted
#' (\code{\link{gs_monitor}}).
#'
#' @details Write \eqn{\theta = -\log(\mbox{hazard ratio})}{theta = -log(hazard ratio)}, so that the null value is 0 and an effect is positive.
#' The intervals are those of \code{\link{gs_rci}} at the stated levels, with the parent test of the design (Jennison and Turnbull 2025, ch. 10).
#' \describe{
#'  \item{\code{type = "one_sided"}}{(sec. 10.3.2-10.3.3). Lower and upper confidence sequences of one-sided error \code{alpha} and
#'   \code{beta}, that is repeated intervals of level \eqn{1-2\alpha}{1 - 2 alpha} and \eqn{1-2\beta}{1 - 2 beta} (eq. 10.12-10.15). The
#'   test stops at the first analysis at which the null hazard ratio 1 is outside the lower sequence (reject, eq. 10.10) or the hazard ratio
#'   \code{hr} is outside the upper sequence (accept). The Type I error at hazard ratio 1 is at most \code{alpha}, the Type II error at
#'   \code{hr} at most \code{beta}.}
#'  \item{\code{type = "two_sided"}}{(sec. 10.3.1). \code{procedure = 1}: one sequence of level \eqn{1-\alpha}{1 - alpha} (the level of the
#'   design); reject when its interval lies wholly above \eqn{\delta}{delta} or wholly below \eqn{-\delta}{-delta} on the scale of
#'   \eqn{\theta}{theta} (hazard ratio below \code{hr} or above \code{1/hr}), accept when it lies inside \code{(hr, 1/hr)}; the last analysis rejects or accepts.
#'   \code{procedure = 2}: reject when the interval of level \eqn{1-\alpha}{1 - alpha} excludes the hazard ratio 1; accept when the interval of
#'   level \eqn{1-2\beta}{1 - 2 beta} lies inside \code{(hr, 1/hr)}. In both the Type I error is at most \code{alpha}; the power at \code{hr} and
#'   \code{1/hr} is met by the choice of the maximum information (procedure 2: at least \code{1 - beta} when the final half-widths add up to \eqn{\delta}{delta}).}
#'  \item{\code{type = "equivalence"}}{(sec. 10.3.4). With margin \code{m = margin > 1}, equivalence is declared when the repeated interval of
#'   level \eqn{1-2\alpha}{1 - 2 alpha} lies inside \code{(1/m, m)} and rejected when it lies outside on one side (\code{procedure = 1});
#'   or rejected when the interval of level \eqn{1-\beta}{1 - beta} excludes 1 (\code{procedure = 2}). The probability of declaring
#'   equivalence at the margin is at most \code{alpha}.}
#' }
#' At the last planned analysis a decision is always made. If both a rejection and an acceptance are allowed, the null hypothesis is
#' rejected (maximum power at unchanged Type I error), and equivalence is declared (the error at the margin stays protected); a wide final interval that
#' allows neither leads to acceptance of the null hypothesis, or to rejection of equivalence. With \code{type = "two_sided"}, \code{procedure = 1} rejects only when
#' the interval lies beyond \code{hr} (not merely beyond 1), so it needs more information than procedure 2 for the same power.
#'
#' @param design a design from \code{\link{gs_design}} with \code{sides = 2} and no futility rule; it fixes the parent test (boundary family or
#'   spending function) of every sequence of intervals.
#' @param z statistics observed at analyses 1, ..., t (positive when the experimental group does better).
#' @param events observed events or \code{NULL}; see \code{\link{gs_rci}}.
#' @param type \code{"one_sided"}, \code{"two_sided"} or \code{"equivalence"}.
#' @param hr hazard ratio of the alternative, in (0, 1) (\code{"one_sided"} and \code{"two_sided"}).
#' @param alpha Type I error: one-sided for \code{"one_sided"} and \code{"equivalence"}, not for \code{"two_sided"} (the level is that of the design).
#' @param beta Type II error (\code{"one_sided"}, and \code{"two_sided"} with \code{procedure = 2}) or error of the second procedure (\code{"equivalence"}).
#' @param margin equivalence margin on the hazard ratio, greater than 1 (\code{"equivalence"}).
#' @param procedure 1 or 2, for \code{"two_sided"} (default 2) and \code{"equivalence"}; no effect for \code{"one_sided"}.
#' @return A data frame with one row per analysis: the intervals used (\code{hr_lower_1}, \code{hr_upper_1}, \code{hr_lower_2}, \code{hr_upper_2},
#'   of the two levels; for the first sequence the interval that decides rejection) and \code{decision} (\code{continue} or the decision made). Attributes
#'   \code{type}, \code{decision} (final decision or \code{"continue"}), \code{stopped_at}, \code{levels} (levels of the two sequences),
#'   \code{hr_reference} (hazard ratios drawn as reference lines by \code{\link{monitor_plot}}) and \code{information_needed}: the
#'   information and the events at the last analysis for which the half-widths of the two final intervals add up to the distance to the
#'   alternative (or to the margin), the information form of eq. 10.16 (one-sided, two-sided and equivalence of the second procedure;
#'   \code{NULL} for the first procedures, whose power is found by trying maximum information levels).
#' @section Interpreting the result:
#' The first row whose \code{decision} is not \code{continue} is where the rule stops; later rows are shown for information only, because
#' the intervals remain valid after the rule would have stopped. The rules are slightly conservative: the attained error rates are below the nominal
#' ones because sample paths that cross one boundary are also counted in the other error (sec. 10.3.2).
#' @section Assumptions and how to check them:
#' As \code{\link{gs_rci}}. The maximum information must be planned so that the final intervals are narrow enough to decide (sec. 10.3.2-10.3.3);
#' the rule is correct otherwise but the final decision then defaults to the conservative one.
#' @section Messages and common problems:
#' \code{'procedure' must be 1 or 2}, \code{'hr' must be in (0, 1)}, \code{'margin' must be greater than 1}, \code{'alpha'}/\code{'beta'} in (0, 0.5),
#' \code{has no meaning with type = ...} (an argument that belongs to another \code{type} or \code{procedure} was given), and the messages of \code{\link{gs_rci}}.
#' @section Works with:
#' \code{\link{gs_design}}, \code{\link{gs_rci}}, \code{\link{gs_monitor}}, \code{\link{monitor_plot}}.
#' @section Validation:
#' The intervals are those of \code{gs_rci()} (validated there); the decision rules are checked by simulation of the canonical process: Type I error
#' at hazard ratio 1, Type II error at \code{hr} and the error at the margin are below the nominal values, and a one-sided derived test with a Pocock parent reproduces the information ratio 1.52 of Table 10.3.
#' No other package implements these rules (no oracle).
#' @references
#' \itemize{
#'   \item Jennison and Turnbull (2025), sec. 10.3. \code{sx_references("gs_derived")}.
#'   \item Jennison and Turnbull (1989). Interim analyses: the repeated confidence interval approach. Journal of the Royal Statistical Society B 51:305-361.
#' }
#' @seealso \code{\link{gs_rci}}, \code{\link{gs_monitor}}, \code{\link{gs_design}}
#' @examples
#' d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
#' gs_derived(d, z = c(1.0, 1.8), type = "one_sided", hr = 0.7, alpha = 0.025, beta = 0.1)
#' gs_derived(d, z = c(1.0, 3.5), type = "two_sided", hr = 0.7, procedure = 1)
#' gs_derived(d, z = c(0.2, 0.3, 0.1), type = "equivalence", margin = 1.3, alpha = 0.05, beta = 0.1,
#'   procedure = 2)
#' @export
gs_derived <- function(design, z, events = NULL, type = c("one_sided", "two_sided", "equivalence"), hr = NULL, alpha = NULL, beta = NULL,
                       margin = NULL, procedure = 2L) {
  .sx_check_args()
  type <- match.arg(type)
  if (!S7::S7_inherits(design, SurvXGSDesign)) stop("'design' must be a design from gs_design()", call. = FALSE)
  chk <- function(x, nm) if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 0.5) stop("'", nm, "' must be one number in (0, 0.5)", call. = FALSE)
  if (type != "two_sided") { if (is.null(alpha)) stop("'alpha' is needed", call. = FALSE); chk(alpha, "alpha") }
  if (!is.numeric(procedure) || length(procedure) != 1L || !(procedure %in% 1:2)) stop("'procedure' must be 1 or 2", call. = FALSE)
  unused <- function(x, nm, why) if (!is.null(x)) stop("'", nm, "' has no meaning with ", why, call. = FALSE)
  if (type == "equivalence") unused(hr, "hr", "type = \"equivalence\": the margin is given in 'margin'") else unused(margin, "margin", paste0("type = \"", type, "\": the hazard ratio is given in 'hr'"))
  if (type == "two_sided") unused(alpha, "alpha", "type = \"two_sided\": the level is that of 'design'")
  if (type == "two_sided" && procedure == 1L) unused(beta, "beta", "type = \"two_sided\" and procedure = 1: the rule uses the intervals of the level of 'design' only")
  if (!(type == "two_sided" && procedure == 1L)) { if (is.null(beta)) stop("'beta' is needed", call. = FALSE); chk(beta, "beta") }
  if (type != "equivalence") {
    if (!is.numeric(hr) || length(hr) != 1L || !is.finite(hr) || hr <= 0 || hr >= 1) stop("'hr' must be in (0, 1)", call. = FALSE)
    lo_h <- hr; hi_h <- .sx_ew("div", 1, hr)
  } else {
    if (!is.numeric(margin) || length(margin) != 1L || !is.finite(margin) || margin <= 1) stop("'margin' must be greater than 1", call. = FALSE)
    lo_h <- .sx_ew("div", 1, margin); hi_h <- margin
  }
  lev <- function(a) .sx_ew("complement", .sx_ew("mul", a, 2))
  one <- function(level) gs_rci(design, z, events, level = level)
  gt <- function(a, b) .sx_ew("gt", a, b) > 0.5
  lt <- function(a, b) .sx_ew("lt", a, b) > 0.5
  t <- length(z); K <- length(design@info)
  # eq. 10.16 in information form: the final intervals have total half-width delta, (c_K(level 1) + c_K(level 2)) / sqrt(I_K) = delta
  need <- function(l1, l2, delta) {
    cK <- function(l) gs_rci(design, rep(0, K), level = l)$critical_value[K]
    i <- .sx_ew("pow", .sx_ew("div", .sx_ew("add", cK(l1), cK(l2)), delta), 2)
    c(information = i, events = .gs_info_events(i, design@settings$q, 0L))
  }
  lv <- c(NA_real_, NA_real_); nd <- NULL
  if (type == "one_sided") {
    lv <- c(lev(alpha), lev(beta)); nd <- need(lv[1], lv[2], .sx_ew("neglog", hr))
    ra <- one(lev(alpha)); rb <- one(lev(beta))
    rej <- lt(ra$hr_upper, 1)
    acc <- gt(rb$hr_lower, lo_h)
    a1 <- ra; a2 <- rb
  } else if (type == "two_sided") {
    l0 <- .sx_ew("complement", design@settings$alpha); ra <- one(l0); lv <- c(l0, if (procedure == 2L) lev(beta) else NA)
    if (procedure == 2L) nd <- need(lv[1], lv[2], .sx_ew("neglog", hr))
    if (procedure == 1L) {
      rej <- lt(ra$hr_upper, lo_h) | gt(ra$hr_lower, hi_h)
      acc <- gt(ra$hr_lower, lo_h) & lt(ra$hr_upper, hi_h)
      a1 <- ra; a2 <- ra
    } else {
      rb <- one(lev(beta))
      rej <- gt(ra$hr_lower, 1) | lt(ra$hr_upper, 1)
      acc <- gt(rb$hr_lower, lo_h) & lt(rb$hr_upper, hi_h)
      a1 <- ra; a2 <- rb
    }
  } else {
    ra <- one(lev(alpha)); lv <- c(lev(alpha), if (procedure == 2L) .sx_ew("complement", beta) else NA)
    if (procedure == 2L) nd <- need(lv[1], lv[2], .sx_ew("log", margin))
    inside <- gt(ra$hr_lower, lo_h) & lt(ra$hr_upper, hi_h)
    if (procedure == 1L) {
      rej <- lt(ra$hr_upper, lo_h) | gt(ra$hr_lower, hi_h); a2 <- ra
    } else {
      rb <- one(lv[2]); rej <- gt(rb$hr_lower, 1) | lt(rb$hr_upper, 1); a2 <- rb
    }
    a1 <- ra
  }
  dec <- rep("continue", t); stop_at <- NA_integer_
  for (k in seq_len(t)) {
    last <- k == K
    d <- if (type == "equivalence") {
      if (inside[k]) "declare equivalence" else if (rej[k] || last) "reject equivalence" else "continue"
    } else if (rej[k]) "reject H0" else if (acc[k]) "accept H0" else if (last) "accept H0" else "continue"
    dec[k] <- d
    if (d != "continue") { stop_at <- k; break }
  }
  out <- data.frame(analysis = seq_len(t), events = a1$events, z = as.double(z), hr_mle = a1$hr_mle, hr_lower_1 = a1$hr_lower, hr_upper_1 = a1$hr_upper,
                    hr_lower_2 = a2$hr_lower, hr_upper_2 = a2$hr_upper, decision = dec, stringsAsFactors = FALSE)
  if (!is.na(stop_at) && stop_at < t) out$decision[(stop_at + 1L):t] <- "(after stop)"
  attr(out, "type") <- type; attr(out, "stopped_at") <- stop_at
  attr(out, "levels") <- lv; attr(out, "procedure") <- procedure
  attr(out, "hr_reference") <- if (type == "one_sided") c(1, lo_h) else if (type == "two_sided") c(lo_h, 1, hi_h) else c(lo_h, hi_h)
  attr(out, "information_needed") <- nd
  attr(out, "decision") <- if (is.na(stop_at)) "continue" else dec[stop_at]
  out
}
