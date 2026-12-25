# Group-sequential designs for survival data (R8b, stage S7; docs/R8B_POWER_DESIGN.md sections 7.2-7.4). Layout, argument checks and
# printing only: every number comes from the `sc_gs_*` functions of the core (project rule 1).

.gs_families <- c(obf = 0L, pocock = 1L, hsd = 2L, kim_demets = 3L)
.gs_family_label <- c(obf = "Lan-DeMets O'Brien-Fleming type", pocock = "Lan-DeMets Pocock type",
                      hsd = "Hwang-Shih-DeCani", kim_demets = "Kim-DeMets")
.gs_default_par <- c(obf = 0, pocock = 0, hsd = -4, kim_demets = 2)
.gs_boundary_label <- c(pocock = "Pocock boundaries", obf = "O'Brien-Fleming boundaries", wang_tsiatis = "Wang-Tsiatis boundaries",
                        haybittle_peto = "Haybittle-Peto boundaries")

# the rule of the efficacy boundaries as text
.gs_rule_text <- function(s, spending_word = TRUE) {
  if (s$boundary == "spending")
    return(paste0(.gs_family_label[[s$spending]], if (spending_word) " spending", if (s$spending %in% c("hsd", "kim_demets")) paste0(", parameter ", .gs_fmt(s$spending_par))))
  paste0(.gs_boundary_label[[s$boundary]], switch(s$boundary, wang_tsiatis = paste0(" (Delta = ", .gs_fmt(s$boundary_par), ")"),
                                                  haybittle_peto = paste0(" (Z = ", .gs_fmt(s$boundary_par), " before the last analysis)"), ""))
}

# shape of a fixed boundary family on the information fractions: b_k = c shape_k (free = TRUE) or b_k = shape_k (free = FALSE)
# (Jennison and Turnbull 2025, sec. 2.7.1; Wang-Tsiatis shape (I_k / I_K)^(Delta - 1/2): Delta = 0 O'Brien-Fleming, 0.5 Pocock)
.gs_boundary_shape <- function(boundary, par, frac) {
  K <- length(frac)
  switch(boundary,
         pocock = list(shape = rep(1, K), free = rep(TRUE, K)),
         obf = list(shape = .sx_ew("pow", frac, -0.5), free = rep(TRUE, K)),
         wang_tsiatis = list(shape = .sx_ew("pow", frac, par - 0.5), free = rep(TRUE, K)),
         haybittle_peto = list(shape = c(rep(par, K - 1L), 1), free = c(rep(FALSE, K - 1L), TRUE)))
}

.gs_family_par <- function(fam, par, default_hsd, what = "spending_par") {
  if (is.null(par)) return(if (fam == "hsd") default_hsd else .gs_default_par[[fam]])
  if (fam %in% c("obf", "pocock")) stop("'", what, "': '", fam, "' has no parameter", call. = FALSE)
  if (!is.numeric(par) || length(par) != 1L || !is.finite(par)) stop("'", what, "' must be one finite number (the parameter of the spending function)", call. = FALSE)
  if (fam == "kim_demets" && par <= 0) stop("the parameter of the Kim-DeMets family (rho) must be positive", call. = FALSE)
  as.double(par)
}

.gs_check_timing <- function(k, timing) {
  if (is.null(timing)) {
    if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 1 || k != round(k) || k > 50)
      stop("'k' (the number of analyses) must be a whole number from 1 to 50", call. = FALSE)
    return(.sx_ew("div", seq_len(k), k))
  }
  if (!is.numeric(timing) || !length(timing) || any(!is.finite(timing)) || any(timing <= 0) || any(timing > 1) ||
      (length(timing) > 1L && any(diff(timing) <= 0)) || abs(timing[length(timing)] - 1) > 1e-12)
    stop("'timing' must be increasing information fractions in (0, 1] with the last equal to 1", call. = FALSE)
  as.double(timing)
}

#' Group-sequential design for the comparison of survival
#'
#' Plans a group-sequential test of the log-rank statistic: boundaries, maximum information, events and, when the control
#' survival is given, subjects and calendar times of the analyses, with the expected events, subjects and time under the
#' null hypothesis and the alternative. The statistics of the analyses have the canonical joint distribution (Jennison and
#' Turnbull 2025, sec. 3.1, 17.2); the boundaries come from error spending (Lan and DeMets 1983) and the crossing
#' probabilities from the recursive integration of Jennison and Turnbull (2025, sec. 31.2).
#'
#' \strong{Use it when} a trial compares two groups by the log-rank test (or the score test of the Cox model with one
#' binary covariate) and is to be stopped early for efficacy, futility or both, and the number of events, subjects and the
#' calendar times of the analyses are needed. The groups are assumed to have proportional hazards. With
#' \code{equivalence} it plans a two-sided test of equivalence: the groups are declared equivalent when the hazard ratio is
#' shown to lie between \code{1 / equivalence} and \code{equivalence}.
#'
#' \strong{Use something else when} one analysis only is planned (\code{\link{sample_size_surv}}, \code{\link{power_surv}});
#' the effect is a cause-specific or subdistribution hazard ratio, a restricted mean or a non-proportional hazard (the
#' designs of \code{\link{sample_size_surv}} with those types are fixed-sample); or the trial has already produced data
#' (analysis after the trial is a separate stage of this plan and is not part of this function).
#'
#' @details The \eqn{k} statistics \eqn{Z_1, \ldots, Z_k} are jointly normal with mean \eqn{\theta\sqrt{I_j}}{theta sqrt(I_j)}
#' and covariance \eqn{\sqrt{I_j/I_l}}{sqrt(I_j/I_l)} for \eqn{j \le l}, where \eqn{I_j} is the information of analysis
#' \eqn{j} (Jennison and Turnbull 2025, eq. 3.1, 17.1-17.2) and the drift is \eqn{\theta = \log(\code{margin}) -
#' \log(\code{hr})}{theta = log(margin) - log(hr)}. The information of the log-rank statistic with \eqn{d} events is
#' \eqn{d\,q(1-q)}{d q (1-q)}, with \eqn{q} the share of the experimental group (Schoenfeld 1983; \eqn{d/4} for equal
#' groups, Jennison and Turnbull 2025, sec. 17.2). The efficacy boundaries \eqn{b_j} solve
#' \eqn{P_0(\text{no crossing before } j,\ Z_j \ge b_j) = f(t_j) - f(t_{j-1})}{P0(no crossing before j, Z_j >= b_j) = f(t_j) - f(t_(j-1))}
#' for the spending function \eqn{f} (Lan and DeMets 1983; Hwang, Shih and De Cani 1990; Kim and DeMets 1987;
#' Jennison and Turnbull 2025, eq. 8.2-8.6, sec. 31.4.1) at the information fractions \eqn{t_j}. A futility rule adds
#' lower boundaries from the spending of the type II error under the alternative (sec. 8.3-8.4: \code{"binding"}, where the
#' type I error is computed with the futility boundaries, and \code{"non_binding"}, where the efficacy boundaries are those of
#' the design without futility and the type I error ignores the futility boundaries, sec. 5.3; the stopping probabilities and
#' expected size under the null hypothesis assume that the rule is followed), or, for two-sided tests,
#' an inner wedge (sec. 8.2.5). The maximum information is the value for which the last boundaries meet at the stated
#' power (sec. 8.3.2, 31.4.2). Two-sided tests are symmetric and the power is that of the upper boundary.
#'
#' With \code{equivalence} the design is the two-sided inner-wedge test of Jennison and Turnbull (2025, ch. 6) with the roles of
#' the hypotheses exchanged, as in their sec. 7.4.2: the null hypothesis of the wedge test is the hazard ratio 1 and its
#' alternatives the hazard ratios \code{equivalence} and \code{1 / equivalence} (\eqn{\theta = \pm\log(\code{equivalence})}{theta = +/- log(equivalence)}),
#' and accepting the wedge null hypothesis is the declaration of equivalence. At each analysis the trial stops and declares
#' non-equivalence if \eqn{|Z_k|}{|Z_k|} reaches the efficacy boundary \code{z_efficacy} and declares equivalence if
#' \eqn{|Z_k|}{|Z_k|} is below the inner limit \code{z_futility}; at the last analysis the two limits coincide.
#' The inner limits come from spending, by \code{futility_spending}, the risk \code{alpha} of declaring equivalence at the margin;
#' the efficacy boundaries from spending, by \code{spending}, the risk \code{1 - power} of failing to declare equivalence at the hazard ratio 1.
#' \code{alpha} is the risk of declaring equivalence at the margin (the consumer's risk, \eqn{\beta} in the book), \code{power}
#' the probability of declaring equivalence when the hazard ratio is 1. The book derives the test for a crossover trial with known variance; its
#' use for the log-rank statistic rests on the canonical joint distribution of that statistic (sec. 17.2) and is an extension,
#' checked by a simulation of the canonical process and by a Monte Carlo with the package's own log-rank statistic. The
#' rule is the same as two one-sided tests of the hazard ratios \code{equivalence} and \code{1 / equivalence} at the last analysis.
#' The hazard-ratio columns are the limits for the estimated hazard ratio, above 1; the reciprocals are the lower limits.
#' With \code{survival} the subjects are those for which the planned events are reached when the hazard ratio is 1, \code{time_null}
#' and \code{subjects_null} are the calendar times and subjects enrolled at hazard ratio 1, and \code{time} and \code{subjects} those when the
#' hazard ratio is \code{equivalence}.
#'
#' With \code{boundary} the efficacy boundaries are those of a fixed family, \eqn{b_k = c\,t_k^{\Delta - 1/2}}{b_k = c t_k^(Delta - 1/2)}
#' on the information fractions \eqn{t_k} (Wang and Tsiatis 1987; \eqn{\Delta = 0.5} is Pocock 1977 and \eqn{\Delta = 0}
#' O'Brien and Fleming 1979; Jennison and Turnbull 2025, sec. 2.7.1), or a constant limit before the last analysis
#' (Haybittle 1971, Peto et al. 1976); the constant \eqn{c} (or the last boundary) is the value for which the type I error
#' equals \code{alpha} (sec. 31.3.2), and the maximum information is the value that gives the stated power with these
#' boundaries (sec. 5.3). The boundaries then do not change with the number of events.
#'
#' With \code{survival}, subjects enter uniformly over \code{accrual}, the control hazard is that of \code{survival}, the
#' experimental hazard is \code{hr} times it, and subjects are followed to \code{accrual + followup}. The number of
#' subjects is the final events divided by the probability of an event by the end of follow-up (Schoenfeld 1983, sec. 2.1;
#' Pintilie 2002, eq. 5-7), and the calendar time of an analysis is the time at which the expected number of events
#' reaches its planned events (an extension of the cited sources, checked against \pkg{rpact}). The expectations under the
#' null hypothesis and the alternative are the sums over the analyses of the probability of stopping there times the
#' quantity planned there; under the null hypothesis the calendar times are those of the hazard ratio \code{margin}.
#'
#' @param hr hazard ratio of the alternative (experimental over control); positive and below \code{margin}
#'   (1 for a test of superiority; swap the groups for a hazard ratio above 1). May be left out, or equal to 1, with
#'   \code{equivalence}.
#' @param power power at \code{hr}, in (0, 1); default 0.9.
#' @param alpha type I error, in (0, 1); the total over both tails when \code{sides = 2}. Default 0.05.
#' @param sides 1 or 2 (default). Two-sided designs are symmetric: the type I error is spent equally in the two tails.
#' @param k number of analyses (1 to 50; default 3). One analysis is the fixed design.
#' @param timing information fractions of the analyses: increasing, in (0, 1], the last equal to 1. Default
#'   \code{(1:k)/k}. The events of an analysis are its fraction of the final events.
#' @param boundary rule of the efficacy boundaries: \code{"spending"} (default; the error-spending function chosen by
#'   \code{spending}) or a fixed family: \code{"pocock"} (constant boundary on the \eqn{Z} scale), \code{"obf"}
#'   (O'Brien-Fleming, proportional to \eqn{1/\sqrt{t}} for the information fraction \eqn{t}), \code{"wang_tsiatis"}
#'   (proportional to \eqn{t^{\Delta - 1/2}}, with \eqn{\Delta} in \code{boundary_par}) or \code{"haybittle_peto"} (the same
#'   limit before the last analysis, the last boundary chosen for the type I error). A fixed family has no futility rule and
#'   no spending function, and its boundaries do not depend on the sample size, only on the information fractions.
#' @param boundary_par parameter of \code{boundary}: \eqn{\Delta} between -0.5 and 0.5 for \code{"wang_tsiatis"} (required;
#'   0 is O'Brien-Fleming and 0.5 is Pocock), the limit \eqn{Z} of the earlier analyses for \code{"haybittle_peto"} (default 3).
#' @param spending family of the spending function of the type I error: \code{"obf"} (default; Lan-DeMets function that
#'   approximates the O'Brien-Fleming boundaries), \code{"pocock"} (Lan-DeMets approximation of Pocock's), \code{"hsd"}
#'   (Hwang-Shih-DeCani, parameter \eqn{\gamma}) or \code{"kim_demets"} (power family \eqn{t^\rho}, parameter \eqn{\rho}).
#' @param spending_par parameter of \code{spending}: \eqn{\gamma} of \code{"hsd"} (default -4; negative values spend late)
#'   or \eqn{\rho} of \code{"kim_demets"} (positive; default 2). The other two families have none.
#' @param futility \code{"none"} (default), \code{"non_binding"} or \code{"binding"} (one-sided tests), or
#'   \code{"inner_wedge"} (two-sided tests; stopping when the statistic is small in absolute value). A futility rule needs
#'   at least two analyses.
#' @param futility_spending family of the spending function of the type II error, as \code{spending}; default
#'   \code{"hsd"}.
#' @param futility_par parameter of \code{futility_spending} (default -2 for \code{"hsd"}); used only with a futility rule.
#' @param margin non-inferiority margin on the hazard ratio, at least 1 (default 1: a test of superiority). With a margin
#'   above 1 the null hypothesis is a hazard ratio of \code{margin} or more, the test is one-sided and \code{hr} may be 1
#'   (equal hazards).
#' @param ratio allocation ratio, experimental per control subject (default 1).
#' @param equivalence \code{NULL} (default) or a number above 1: the equivalence margin on the hazard ratio. The groups are
#'   equivalent when the hazard ratio lies between \code{1 / equivalence} and \code{equivalence}. The design is two-sided
#'   (\code{sides = 2}), planned for equal hazards (\code{hr} left out or 1), uses the inner wedge to stop and declare
#'   equivalence (\code{futility} left out or \code{"inner_wedge"}; one analysis is a fixed design), error spending
#'   (\code{boundary = "spending"}) and no non-inferiority \code{margin}. \code{alpha} is then the risk of declaring equivalence at
#'   the margin and \code{power} the probability of declaring it at the hazard ratio 1.
#' @param survival hazard of the control group: a number (constant rate), a list with \code{rate} and \code{cut}
#'   (piecewise constant), with \code{median}, or with \code{time} and \code{surv}, as in \code{\link{sample_size_surv}}.
#'   Without it the design gives information and events only.
#' @param accrual duration of the uniform entry of subjects (default 0: all enter at time 0), in the time unit of the
#'   hazards.
#' @param followup duration of follow-up after the end of accrual (needed with \code{survival}).
#' @param loss hazard of loss to follow-up, equal in both groups (default 0).
#' @param integration \code{"exact"} (default) or \code{"simpson"}: the probability of an event as in
#'   \code{\link{sample_size_surv}}.
#' @param grid grid parameter of the numerical integration, a whole number from 6 to 64 (default 18; errors below
#'   \eqn{10^{-8}}).
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXGSDesign}. \code{as.data.frame()} gives one row per analysis with the
#'   information fraction and information, the events, the boundaries on the \eqn{Z}, one-sided p-value and hazard-ratio
#'   scales (efficacy; futility when there is a rule; for an inner wedge \code{z_futility} is the limit of \eqn{|Z|}),
#'   the cumulative type I error and power, and, with \code{survival}, the subjects enrolled and the calendar time of the
#'   analysis under the alternative (and under the null hypothesis). Slot \code{result} holds the maximum information, the
#'   final events and subjects (also rounded up), the type I error and power achieved, the expected events, subjects and
#'   time under both hypotheses, the probabilities of stopping at each analysis and the inflation of the information
#'   over the fixed design. Methods: \code{print}, \code{summary} (adds the stopping probabilities),
#'   \code{as.data.frame}, \code{plot} and \code{autoplot} (\code{what = "z"}, \code{"p"}, \code{"hr"} or
#'   \code{"spending"}, \code{"crossing"}, \code{"expected"}, \code{"timeline"} or \code{"power"}; \code{x_axis = "information"} or \code{"time"};
#'   \code{title}, \code{subtitle}, \code{xlab} and \code{ylab} replace the texts of the figure, and \code{NULL} removes one; \code{caption} (a note under the figure, none by default) and the layer switches \code{legend}, \code{reference} (reference lines), \code{interval} (error bars) and \code{shade} (shaded ranges), which apply where the figure has that layer;
#'   \code{autoplot()} returns a \pkg{ggplot2} object that can be changed further with \code{+}).
#' @section Interpreting the result:
#' Example: \code{gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, survival = list(median = 12),
#' accrual = 12, followup = 18)} needs 274.3 events at the last analysis and 402.7 subjects. The first analysis is at 91.4
#' events (11.6 months): the trial stops for efficacy if the log-rank statistic is at least 3.20 (one-sided p-value
#' 0.0007; the observed hazard ratio would be at most the value in \code{hr_efficacy}). A hazard-ratio boundary is where the
#' estimated hazard ratio, \eqn{\exp(-Z/\sqrt{I})}{exp(-Z/sqrt(I))}, lies when the statistic is on its boundary. The
#' expected events under the alternative are smaller than the maximum because the trial may stop early; under the null
#' hypothesis the trial usually runs to the end. \code{inflation} is the maximum information divided by that of the
#' fixed-sample design with the same type I error and power: the price of the interim analyses. The boundaries and the
#' maximum information are not a hazard ratio or a risk difference: they are on the scale of the log-rank statistic.
#' With \code{margin > 1} the hazard-ratio boundary is the largest observed hazard ratio that still shows non-inferiority.
#' How to read the figures: on the Z scale the trial stops when the statistic leaves the region between the boundaries
#' (the dotted line is no effect, Z = 0); on the p-value scale (logarithmic axis) the dotted line is the nominal one-sided
#' level, and a boundary far below it means that the early analysis spends little of the type I error; on the hazard-ratio
#' scale (logarithmic axis) the dotted line is a hazard ratio of 1, and the efficacy boundary is the estimate that must be
#' reached to stop. The solid line with circles is the efficacy boundary and the dashed line with triangles the futility
#' boundary, so the two remain distinguishable in grey scale. The spending figure shows the cumulative error spent
#' against the information fraction, with the planned analyses as points. The crossing figure shows, under the alternative
#' and under the null hypothesis, the probability of stopping at each analysis, split into stopping for efficacy and for
#' futility (hatched in the base figure); its bars add up to the probability of stopping in \code{summary()}. The expected
#' figure compares the expected events, subjects and calendar time with the planned maximum (dotted line at 100 percent), the
#' expected value in the original unit written above each bar: a bar well below 100 percent is the saving of the interim
#' analyses, and subjects stay at 100 percent when every subject has enrolled before the first analysis. The
#' timeline figure (needs \code{survival}, \code{accrual} and \code{followup}) puts accrual, follow-up and each analysis on the
#' calendar axis: filled diamonds are the analysis times under the alternative, open diamonds those under the null
#' hypothesis, each labelled with the events at that analysis. The power figure (\code{what = "power"}) gives the overall power of
#' the planned boundaries against the final number of events (from 40 to 160 percent of the planned number; the information of the
#' analyses is scaled, the limits are kept as planned): the dotted line is the planned power, the filled point the planned design, and
#' the curve shows how much power a shortfall or a surplus of events costs or buys. It is not available for an equivalence design.
#' With \code{equivalence}, \code{z_efficacy} is the boundary for \eqn{|Z|}{|Z|} above which non-equivalence is declared and \code{z_futility}
#' the limit below which equivalence is declared (the printed columns are \code{z_nonequiv} and \code{z_equiv}); on the hazard-ratio scale
#' equivalence is declared when the estimate lies between \code{1 / hr_equiv} and \code{hr_equiv}, and non-equivalence when it lies outside
#' \code{1 / hr_nonequiv} to \code{hr_nonequiv}. At the first analysis the equivalence limit is near 0, so equivalence can hardly be declared then;
#' most designs stop for equivalence at the later analyses and for non-equivalence at the middle ones when the hazard ratio is at the margin. The
#' summary gives the probabilities of stopping at the margin and at the hazard ratio 1, and \code{result$producer_risk} and
#' \code{result$consumer_risk} the two error rates achieved. In the figures the solid line is the boundary for non-equivalence
#' and the dashed line the limit for equivalence, drawn on both sides of 0 (Z scale) or of the hazard ratio 1; the trial continues
#' between them. In the crossing and expected figures the two scenarios are the hazard ratio at the margin and the hazard ratio 1.
#' @section Assumptions and how to check them:
#' Proportional hazards between the groups: check with \code{\link{ph_test}} on pilot data; with a hazard ratio that
#' changes with time the information and the power differ from those planned (a simulation of the whole trial is then
#' needed). Uniform entry and constant loss; a control hazard that is a good guess (the planned events and times move with
#' it, the boundaries do not: they depend only on the information fractions). The log-rank statistic has the canonical
#' distribution only approximately in small trials (Jennison and Turnbull 2025, sec. 4.5).
#' @section Messages and common problems:
#' \code{'hr' is required}: only a design with \code{equivalence} is planned without it. \code{'power' must be larger than the type I error}: a power
#' at or below \code{alpha / sides} is reached without any effect. \code{'hr' must be below 'margin'}: the alternative is on the wrong side; swap the groups.
#' \code{an equivalence design is planned for equal hazards}, \code{an equivalence design is two-sided},
#' \code{'margin' (non-inferiority) cannot be combined with 'equivalence'}, \code{an equivalence design has the inner wedge as its rule}:
#' \code{equivalence} fixes these arguments. \code{'design' is an equivalence design} (from \code{sample_size_surv()} and \code{power_surv()}):
#' change the arguments in \code{gs_design()}.
#' \code{'spending' and 'spending_par' are used with boundary = "spending" only}, \code{a fixed boundary family has no futility
#' rule}, \code{boundary = "wang_tsiatis" needs 'boundary_par'}: a fixed family and a spending function exclude each other.
#' \code{a design with fixed boundaries has no spending function to draw}: use \code{what = "z"}, \code{"p"} or \code{"hr"}.
#' \code{a futility rule needs at least two analyses}. \code{futility = "binding" is defined for one-sided tests}: use
#' \code{"inner_wedge"} for two-sided tests. \code{the futility rule ends the test before the last analysis}: the spending
#' functions leave no analysis for the end; use fewer analyses or a later-spending function. \code{'followup' is needed
#' with 'survival'}. \code{the planned events are not reached by the end of follow-up}: lengthen \code{followup} or raise
#' the control hazard.
#' @section Works with:
#' \code{print}, \code{summary}, \code{as.data.frame}, \code{plot}, \code{autoplot} and \code{sx_references(x)}.
#' \code{\link{sample_size_surv}(design = x)} and \code{\link{power_surv}(design = x)} reuse its boundaries and spending
#' functions for another hazard ratio, power, control survival, entry or follow-up (not for an equivalence design, which they refuse
#' with a message); \code{power_surv} keeps the planned
#' boundaries and gives the power for a number of subjects or events. It is a design calculation, not a fitted model: the
#' regression generics (\code{coef}, \code{predict}, \code{vcov}, ...) and the evaluators refuse it with a message. The
#' planned analysis is run with \code{\link{logrank_test}} or \code{\link{cox}}.
#' @section Validation:
#' Against \pkg{rpact} 5.0.0 (\code{getSampleSizeSurvival} with \code{accountForObservationTimes}, O'Brien-Fleming type
#' spending) on 36 designs (2, 3 and 5 analyses; hazard ratios 0.5, 0.7, 0.85; control medians 6 and 24; accrual 6 and
#' 24): events, subjects and expected events agree to a relative difference of \eqn{4.1 \times 10^{-7}} at worst,
#' calendar times to \eqn{2.3 \times 10^{-7}} and the boundaries to \eqn{7.6 \times 10^{-7}}; the whole design took 0.38 s
#' against 1.15 s. Against \pkg{gsDesign} 3.11.0 (binding and non-binding futility by spending of the type II error) on 24
#' designs: maximum information to a relative difference of \eqn{6.5 \times 10^{-6}}, boundaries to
#' \eqn{1.4 \times 10^{-5}}. The fixed families (\code{boundary}) agree with \pkg{rpact} on 75 one-sided designs (Pocock,
#' O'Brien-Fleming, Wang-Tsiatis with \eqn{\Delta} = 0.25 and -0.25, Haybittle-Peto; 2 to 10 analyses): boundaries to
#' \eqn{1.8 \times 10^{-6}} and the inflation of the information to a relative difference of \eqn{2.5 \times 10^{-6}}, and with
#' \pkg{gsDesign} on 60 two-sided designs: boundaries to \eqn{7 \times 10^{-7}}, maximum information to
#' \eqn{1.5 \times 10^{-7}}; \pkg{rpact} reports as infinite six boundaries above 7.6, which are not compared. SurvX took
#' 0.8 to 0.95 of the time of \pkg{rpact}. The equivalence design (\code{equivalence}) has no oracle package; it reproduces the fixed information of the book example (309.0)
#' and, in a Monte Carlo with the package's own log-rank statistic (4000 replicates, margins 1.5 and 1.25), declares equivalence with probability 0.89 at the
#' hazard ratio 1 (planned 0.90) and 0.044 to 0.049 at the margins (planned 0.05): within two standard errors, slightly on the conservative side. A Monte Carlo study of the
#' designs (\code{validation/gs_design/run_s10_mc.R} of the source repository) found, over 183 comparisons of the canonical distribution
#' (400000 replicates), a largest difference of 0.0019, and, in 10000 subject-level trials per scenario analysed with the package's
#' log-rank test, a size within Monte Carlo error in all ten designs and power as planned in nine. The tenth (allocation 2:1 with the
#' lower hazard in the larger group, hazard ratio 0.65, loss to follow-up) had power 0.913 against 0.900 planned and stopped earlier than
#' planned (0.052, 0.547, 0.401 at the three analyses against 0.034, 0.527, 0.440); \code{survival::survdiff} on such trials gives the
#' same. The drift of the design is the approximation of Schoenfeld (1983) for local alternatives with a constant ratio of the numbers
#' at risk; for a large effect with unequal allocation, check the operating characteristics by simulation.
#' @references
#' Jennison C, Turnbull BW (2025). Group Sequential and Adaptive Methods for Clinical Trials, 2nd ed.
#' Chapman and Hall/CRC.
#'
#' Lan KKG, DeMets DL (1983). Discrete sequential boundaries for clinical trials. Biometrika 70:659-663.
#'
#' Pocock SJ (1977). Group sequential methods in the design and analysis of clinical trials. Biometrika 64:191-199.
#'
#' O'Brien PC, Fleming TR (1979). A multiple testing procedure for clinical trials. Biometrics 35:549-556.
#'
#' Wang SK, Tsiatis AA (1987). Approximately optimal one-parameter boundaries for group sequential trials. Biometrics 43:193-199.
#'
#' Haybittle JL (1971). Repeated assessment of results in clinical trials of cancer treatment. British Journal of Radiology
#' 44:793-797.
#'
#' Peto R, Pike MC, Armitage P, et al. (1976). Design and analysis of randomized clinical trials requiring prolonged
#' observation of each patient. I. Introduction and design. British Journal of Cancer 34:585-612.
#'
#' Hwang IK, Shih WJ, De Cani JS (1990). Group sequential designs using a family of type I error probability spending
#' functions. Statistics in Medicine 9:1439-1445.
#'
#' Kim K, DeMets DL (1987). Design and analysis of group sequential tests based on the type I error spending rate function.
#' Biometrika 74:149-154.
#'
#' Schoenfeld DA (1983). Sample-size formula for the proportional-hazards regression model. Biometrics 39:499-503.
#'
#' Pintilie M (2002). Dealing with competing risks: testing covariates and calculating sample size. Statistics in Medicine
#' 21:3317-3324.
#'
#' All references: \code{sx_references("gs_design")}.
#' @seealso \code{\link{sample_size_surv}}, \code{\link{power_surv}}, \code{\link{logrank_test}}, \code{\link{ph_test}}
#' @examples
#' # equivalence of the hazard ratio within 1/1.25 to 1.25: declare equivalence with probability 0.9
#' # when the hazard ratio is 1,
#' # and at most 0.05 when it is at the margin; four analyses
#' e <- gs_design(equivalence = 1.25, power = 0.9, alpha = 0.05, k = 4, survival = list(median = 12),
#'   accrual = 12, followup = 24)
#' e
#' plot(e, what = "z")
#'
#' # fixed boundary families: Pocock, O'Brien-Fleming, Wang-Tsiatis (Delta = 0.25), Haybittle-Peto (Z =
#' # 3 before the last analysis)
#' gs_design(hr = 0.7, k = 4, boundary = "pocock")
#' as.data.frame(gs_design(hr = 0.7, k = 4, sides = 1, boundary = "haybittle_peto"))[, c("fraction",
#'   "z_efficacy", "cum_alpha")]
#'
#' # one-sided test, three analyses, O'Brien-Fleming type spending, 90% power at a hazard ratio of 0.7;
#' # control median 12 months, 12 months of entry and 18 months of follow-up
#' d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3,
#'                survival = list(median = 12), accrual = 12, followup = 18)
#' d   # events, subjects, times and boundaries; look at z_efficacy and time
#' as.data.frame(d)                    # one row per analysis
#' plot(d, what = "z")                 # the stopping boundaries
#' plot(d, what = "z", x_axis = "time")
#' # a non-binding futility rule
#' f <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 1, k = 3, futility = "non_binding")
#' summary(f)   # the probabilities of stopping at each analysis, under both hypotheses
#' # the same boundaries for a larger effect, and the power of the design for 300 subjects
#' sample_size_surv(hr = 0.6, power = 0.8, design = d)
#' power_surv(n = 300, hr = 0.7, design = d)
#' @export
gs_design <- function(hr, power = 0.9, alpha = 0.05, sides = 2L, k = 3L, timing = NULL,
                      spending = c("obf", "pocock", "hsd", "kim_demets"), spending_par = NULL,
                      futility = c("none", "non_binding", "binding", "inner_wedge"),
                      futility_spending = c("hsd", "obf", "pocock", "kim_demets"), futility_par = NULL, margin = 1, ratio = 1,
                      survival = NULL, accrual = 0, followup = NULL, loss = 0, integration = c("exact", "simpson"), grid = 18L,
                      boundary = c("spending", "pocock", "obf", "wang_tsiatis", "haybittle_peto"), boundary_par = NULL, equivalence = NULL) {
  .sx_check_args()
  cl <- match.call()
  if (missing(hr)) {
    if (is.null(equivalence)) stop("'hr' is required: the hazard ratio of the experimental to the control group (only a design with 'equivalence' is planned without it)", call. = FALSE)
    hr <- 1
  }
  boundary <- match.arg(boundary)
  if (boundary != "spending" && (!missing(spending) || !is.null(spending_par)))
    stop("'spending' and 'spending_par' are used with boundary = \"spending\" only", call. = FALSE)
  s <- .gs_settings(hr, power, alpha, sides, k, timing, match.arg(spending), spending_par, match.arg(futility),
                    match.arg(futility_spending), futility_par, margin, ratio, survival, accrual, followup, loss,
                    match.arg(integration), grid, boundary, boundary_par, equivalence)
  .gs_build(cl, s)
}

.gs_settings <- function(hr, power, alpha, sides, k, timing, spending, spending_par, futility, futility_spending, futility_par,
                         margin, ratio, survival, accrual, followup, loss, integration, grid, boundary = "spending", boundary_par = NULL,
                         equivalence = NULL) {
  if (!is.numeric(hr) || length(hr) != 1L || !is.finite(hr) || hr <= 0) stop("'hr' must be one positive finite number", call. = FALSE)
  if (!is.numeric(margin) || length(margin) != 1L || !is.finite(margin) || margin < 1) stop("'margin' must be one number >= 1", call. = FALSE)
  if (!is.numeric(power) || length(power) != 1L || !is.finite(power) || power <= 0 || power >= 1) stop("'power' must be in (0, 1)", call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) stop("'alpha' must be in (0, 1)", call. = FALSE)
  if (!(identical(as.numeric(sides), 1) || identical(as.numeric(sides), 2))) stop("'sides' must be 1 or 2", call. = FALSE)
  sides <- as.integer(sides)
  equiv <- NA_real_
  if (!is.null(equivalence)) {
    # Two-sided equivalence (Jennison and Turnbull 2025, sec. 7.4): the inner-wedge test of ch. 6 with the roles exchanged. The wedge's
    # null hypothesis is theta = 0 (equal hazards, 'equivalent'), its alternative theta = +/- log(equivalence); acceptance of the wedge
    # null hypothesis is the declaration of equivalence. Wedge type I error = risk of failing to declare equivalence at HR 1 (1 - power);
    # wedge power = 1 - risk of declaring equivalence at the margin (1 - alpha). Applied to the log-rank statistic through its canonical
    # distribution (sec. 17.2): extension of sec. 7.4, checked by Monte Carlo.
    if (!is.numeric(equivalence) || length(equivalence) != 1L || !is.finite(equivalence) || equivalence <= 1)
      stop("'equivalence' (the margin on the hazard ratio) must be one number above 1: the groups are equivalent when the hazard ratio lies between 1/margin and margin", call. = FALSE)
    if (hr != 1) stop("an equivalence design is planned for equal hazards: leave 'hr' out or give hr = 1", call. = FALSE)
    if (margin != 1) stop("'margin' (non-inferiority) cannot be combined with 'equivalence': the equivalence margin is the argument 'equivalence'", call. = FALSE)
    if (sides != 2L) stop("an equivalence design is two-sided: use sides = 2", call. = FALSE)
    if (!(futility %in% c("none", "inner_wedge"))) stop("an equivalence design has the inner wedge as its rule for stopping to declare equivalence: leave 'futility' out or use \"inner_wedge\"", call. = FALSE)
    if (boundary != "spending") stop("an equivalence design uses error spending: 'boundary' must be \"spending\"", call. = FALSE)
    equiv <- as.double(equivalence)
    a_user <- alpha
    alpha <- .sx_ew("complement", power)
    power <- .sx_ew("complement", a_user)
    hr <- .sx_ew("div", 1, equiv)
    if (length(.gs_check_timing(k, timing)) >= 2L) futility <- "inner_wedge"
  }
  if (margin > 1 && sides != 1L) stop("a non-inferiority margin needs a one-sided test: use sides = 1", call. = FALSE)
  if (hr >= margin) stop("'hr' must be below 'margin' (1 for a test of superiority): the experimental group is the one expected to do better; ",
                         "swap the groups for a hazard ratio above 1", call. = FALSE)
  tail <- if (sides == 2L) .sx_ew("div", alpha, 2) else alpha
  if (.sx_cmp("le", power, tail)) {
    if (!is.na(equiv)) stop("no equivalence design has such large risks: decrease 'alpha' or increase 'power'", call. = FALSE)
    .pw_check_power(power, alpha, sides)
  }
  if (futility == "binding" && sides != 1L) stop("futility = \"binding\" is defined for one-sided tests; for two-sided tests use \"inner_wedge\"", call. = FALSE)
  if (futility == "non_binding" && sides != 1L) stop("futility = \"non_binding\" is defined for one-sided tests; for two-sided tests use \"inner_wedge\"", call. = FALSE)
  if (futility == "inner_wedge" && sides != 2L) stop("futility = \"inner_wedge\" is defined for two-sided tests; for one-sided tests use \"binding\" or \"non_binding\"", call. = FALSE)
  frac <- .gs_check_timing(k, timing)
  if (futility != "none" && length(frac) < 2L) stop("a futility rule needs at least two analyses", call. = FALSE)
  if (!is.numeric(ratio) || length(ratio) != 1L || !is.finite(ratio) || ratio <= 0) stop("'ratio' must be one positive number", call. = FALSE)
  if (!is.numeric(grid) || length(grid) != 1L || !is.finite(grid) || grid < 6 || grid > 64 || grid != round(grid)) stop("'grid' must be a whole number from 6 to 64", call. = FALSE)
  if (boundary != "spending") {
    if (futility != "none") stop("a fixed boundary family (boundary = \"", boundary, "\") has no futility rule: use boundary = \"spending\" with 'futility'", call. = FALSE)
    if (boundary %in% c("pocock", "obf") && !is.null(boundary_par)) stop("'boundary_par': '", boundary, "' has no parameter", call. = FALSE)
    if (boundary == "wang_tsiatis" && (!is.numeric(boundary_par) || length(boundary_par) != 1L || !is.finite(boundary_par) || boundary_par < -0.5 || boundary_par > 0.5))
      stop("boundary = \"wang_tsiatis\" needs 'boundary_par' (Delta) between -0.5 and 0.5: 0 gives O'Brien-Fleming and 0.5 Pocock boundaries", call. = FALSE)
    if (boundary == "haybittle_peto") {
      if (is.null(boundary_par)) boundary_par <- 3
      if (!is.numeric(boundary_par) || length(boundary_par) != 1L || !is.finite(boundary_par) || boundary_par <= 0)
        stop("'boundary_par' of boundary = \"haybittle_peto\" (the constant limit of the earlier analyses on the Z scale) must be one positive number", call. = FALSE)
      if (length(frac) < 2L) stop("boundary = \"haybittle_peto\" needs at least two analyses", call. = FALSE)
    }
    if (is.null(boundary_par)) boundary_par <- NA_real_
  } else if (!is.null(boundary_par)) stop("'boundary_par' is used with a fixed boundary family only", call. = FALSE)
  par <- .gs_family_par(spending, spending_par, -4)
  fpar <- .gs_family_par(futility_spending, futility_par, -2, "futility_par")
  if (futility == "none" && (!is.null(futility_par))) stop("'futility_par' is used with a futility rule only", call. = FALSE)
  s <- list(hr = as.double(hr), power = as.double(power), alpha = as.double(alpha), sides = sides, tail = tail, frac = frac,
            spending = spending, spending_par = par, futility = futility, futility_spending = futility_spending,
            futility_par = fpar, margin = as.double(margin), ratio = as.double(ratio), q = .sx_ew("div", ratio, .sx_ew("add", ratio, 1)),
            boundary = boundary, boundary_par = as.double(if (is.null(boundary_par)) NA_real_ else boundary_par),
            grid = as.integer(grid), survival = NULL, accrual = NULL, followup = NULL, loss = NULL, integration = integration, equiv = equiv)
  if (!is.null(survival)) {
    if (is.null(followup)) stop("'followup' is needed with 'survival'", call. = FALSE)
    s$survival <- .pw_hazard(survival, "survival")
    s$accrual <- .pw_scalar(accrual, "accrual")
    s$followup <- .pw_scalar(followup, "followup")
    s$loss <- .pw_scalar(loss, "loss")
    if (s$accrual + s$followup <= 0) stop("'accrual' + 'followup' must be positive", call. = FALSE)
  } else if (!is.null(followup) || (is.numeric(accrual) && any(accrual != 0)) || (is.numeric(loss) && any(loss != 0)))
    stop("'accrual', 'followup' and 'loss' are used with 'survival' only", call. = FALSE)
  s
}

.gs_drift <- function(s) .sx_ew("log", .sx_ew("div", s$margin, s$hr))

# the continuation regions of an evaluated design as the lists the core takes: lower, upper, inner (or NULL)
.gs_regions <- function(s, b) {
  if (s$futility == "inner_wedge") {
    ok <- is.finite(b$lower) & b$lower >= 0
    ia <- ifelse(ok, .sx_ew("neg", b$lower), NaN); ib <- ifelse(ok, b$lower, NaN)
    return(list(lower = .sx_ew("neg", b$upper), upper = b$upper, inner = list(lower = ia, upper = ib)))
  }
  list(lower = b$lower, upper = b$upper, inner = NULL)
}

.gs_build <- function(cl, s, kind = "design") {
  frac <- s$frac; K <- length(frac)
  fam <- .gs_families[[s$spending]]; ffam <- .gs_families[[s$futility_spending]]
  theta <- .gs_drift(s)
  beta <- .sx_ew("complement", s$power)
  one <- s$futility == "inner_wedge"
  cum_alpha <- .gs_spend(fam, s$spending_par, if (one) s$alpha else s$tail, frac)
  cum_beta <- .gs_spend(ffam, s$futility_par, beta, frac)
  if (s$boundary != "spending") {
    sh <- .gs_boundary_shape(s$boundary, s$boundary_par, frac)
    fx <- .gs_imax_fixed(frac, theta, sh$shape, sh$free, s$tail, beta, two_sided = s$sides == 2L, r = s$grid)
    imax <- fx$imax
    info <- .sx_ew("mul", frac, imax)
    b <- list(upper = fx$upper, lower = if (s$sides == 2L) .sx_ew("neg", fx$upper) else rep(-Inf, K))
    cum_alpha <- NULL
  } else if (s$futility == "none") {
    imax <- .gs_imax(frac, theta, cum_alpha, cum_beta, 3L, s$grid)
    info <- .sx_ew("mul", frac, imax)
    b <- .gs_bounds_spend(info, cum_alpha, two_sided = s$sides == 2L, r = s$grid)
  } else {
    mode <- c(binding = 0L, non_binding = 1L, inner_wedge = 2L)[[s$futility]]
    imax <- .gs_imax(frac, theta, cum_alpha, cum_beta, mode, s$grid)
    info <- .sx_ew("mul", frac, imax)
    b <- .gs_bounds_beta(info, theta, cum_alpha, cum_beta, mode, s$grid)
    if (b$kend < K) stop("the futility rule ends the test before the last analysis for these spending functions; use fewer analyses or another spending function", call. = FALSE)
  }
  .gs_finish(cl, s, info, b, theta, cum_alpha, kind = kind)
}

# everything computed from the information and the boundaries (also used for the power of a given design)
.gs_finish <- function(cl, s, info, b, theta, cum_alpha, kind = "design", n_total = NULL) {
  K <- length(info); q <- s$q
  rg <- .gs_regions(s, b)
  r <- s$grid
  p1 <- .gs_probs(info, rg$lower, rg$upper, theta, rg$inner, r)
  # type I error: without the futility boundary for a non-binding rule (Jennison and Turnbull 2025, sec. 5.3), with it otherwise
  rg0 <- if (s$futility == "non_binding") list(lower = rep(-Inf, K), upper = rg$upper, inner = NULL) else rg
  p0 <- .gs_probs(info, rg0$lower, rg0$upper, 0, rg0$inner, r)
  events <- .gs_info_events(info, q, 0L)
  sc <- .gs_scales(info, rg$upper, if (s$margin > 1) .sx_ew("log", s$margin) else 0)
  fut <- if (s$futility %in% c("binding", "non_binding")) .gs_scales(info, rg$lower, if (s$margin > 1) .sx_ew("log", s$margin) else 0) else NULL
  inn <- if (s$futility == "inner_wedge") {
    okw <- is.finite(b$lower) & b$lower >= 0
    pw <- rep(NA_real_, K)
    if (any(okw)) pw[okw] <- .gs_scales(info[okw], b$lower[okw], 0)$p
    list(p = pw)
  } else NULL
  tab <- data.frame(analysis = seq_len(K), fraction = .sx_ew("div", info, info[K]), information = info, events = events,
                    z_efficacy = rg$upper, p_efficacy = sc$p, hr_efficacy = sc$hr,
                    z_futility = if (s$futility %in% c("binding", "non_binding")) rg$lower else if (s$futility == "inner_wedge") b$lower else NA_real_,
                    p_futility = if (!is.null(fut)) fut$p else if (!is.null(inn)) inn$p else NA_real_,
                    hr_futility = if (!is.null(fut)) fut$hr else NA_real_,
                    cum_alpha = .sx_cumsum(.sx_ew("mul", p0$upper, if (s$sides == 2L) 2 else 1)),
                    cum_power = .sx_cumsum(p1$upper))
  if (.gs_is_equiv(s)) {
    # equivalence: the limits on the hazard-ratio scale are those of the estimated hazard ratio, above 1 (the lower limits are their reciprocals):
    # non-equivalence is declared when the estimate lies outside (1/hr_efficacy, hr_efficacy), equivalence when it lies inside (1/hr_futility, hr_futility)
    tab$hr_efficacy <- .sx_ew("div", rep(1, K), sc$hr)
    tab$hr_futility <- NA_real_
    okw <- is.finite(b$lower) & b$lower >= 0
    if (any(okw)) tab$hr_futility[okw] <- .sx_ew("div", rep(1, sum(okw)), .gs_scales(info[okw], b$lower[okw], 0)$hr)
  }
  surv <- NULL
  if (!is.null(s$survival)) {
    h <- s$survival; integ <- if (s$integration == "exact") 1L else 0L
    ls <- if (s$loss > 0) rep(s$loss, length(h$cut))
    if (is.null(n_total)) {
      if (.gs_is_equiv(s)) {
        # the subjects are those for which the planned events are reached when the groups are equivalent (hazard ratio 1)
        n_total <- .gs_survival(2L, events, h$cut, h$rate, ls, s$margin, q, s$accrual, s$followup, integ)$n
        # at the margin the times are those of the hazard ratio `equivalence` (more events than at 1 / equivalence, so every look is reached)
        alt <- .gs_survival(0L, events, h$cut, h$rate, ls, s$equiv, q, s$accrual, s$followup, integ, n_total)
      } else {
        alt <- .gs_survival(2L, events, h$cut, h$rate, ls, s$hr, q, s$accrual, s$followup, integ)
        n_total <- alt$n
      }
    } else alt <- .gs_survival(0L, events, h$cut, h$rate, ls, s$hr, q, s$accrual, s$followup, integ, n_total)
    nul <- .gs_survival(0L, events, h$cut, h$rate, ls, s$margin, q, s$accrual, s$followup, integ, n_total)
    tab$subjects <- alt$enrolled; tab$time <- alt$times
    tab$time_null <- nul$times; tab$subjects_null <- nul$enrolled
    surv <- list(n_total = n_total)
  }
  qty <- function(sub, tm) rbind(events, if (!is.null(surv)) sub, if (!is.null(surv)) tm)
  e1 <- .gs_expected(info, rg$lower, rg$upper, theta, qty(tab$subjects, tab$time), rg$inner, r)
  # stopping and expected size under the null hypothesis follow every boundary, also a non-binding one (only the type I error
  # ignores it; Jennison and Turnbull 2025, sec. 5.3)
  e0 <- .gs_expected(info, rg$lower, rg$upper, 0, qty(tab$subjects_null, tab$time_null), rg$inner, r)
  nm <- c("events", if (!is.null(surv)) c("subjects", "time"))
  sm <- list(drift = theta, max_information = info[K], alpha_achieved = tab$cum_alpha[K], power_achieved = tab$cum_power[K],
             events_final = events[K], events_final_rounded = .sx_ew("ceiling", events[K]),
             expected_h1 = stats::setNames(e1$expected, nm), expected_h0 = stats::setNames(e0$expected, nm),
             stop_h1 = e1$stop, stop_h0 = e0$stop)
  if (!is.null(surv)) {
    sm$n_total <- surv$n_total; sm$n_total_rounded <- .sx_ew("ceiling", surv$n_total)
    sm$time_final <- tab$time[K]
  }
  if (.gs_is_equiv(s)) {
    # risks in the words of equivalence: failing to declare equivalence at hazard ratio 1 (wedge type I error), declaring it at the margin
    # (one minus the probability of leaving the wedge in either tail under the margin)
    sm$producer_risk <- tab$cum_alpha[K]
    sm$consumer_risk <- .sx_ew("complement", .sx_cumsum(.sx_ew("add", p1$upper, p1$lower))[K])
    sm$alpha_achieved <- sm$consumer_risk
    sm$power_achieved <- .sx_ew("complement", sm$producer_risk)
  }
  # inflation over the fixed design with the same type I error and power (J&T sec. 4.5): maximum / fixed-sample information
  z <- .sx_ew("add", .sx_ew("qnorm_comp", s$tail), .sx_ew("qnorm_comp", .sx_ew("complement", s$power)))
  sm$fixed_information <- .sx_ew("div", .sx_ew("mul", z, z), .sx_ew("mul", theta, theta))
  sm$inflation <- .sx_ew("div", info[K], sm$fixed_information)
  SurvXGSDesign(model_call = cl, kind = kind, settings = s, table = tab, result = sm,
                bounds = list(lower = rg$lower, upper = rg$upper, inner = rg$inner, cum_alpha = cum_alpha), info = info)
}

.gs_is_equiv <- function(s) !is.null(s$equiv) && is.finite(s$equiv)

# the words of the figures: those of a test of a hazard ratio, or of an equivalence design (where the inner wedge declares equivalence)
.gs_nm <- function(s) {
  if (.gs_is_equiv(s))
    return(list(eff = "Non-equivalence boundary", fut = "Equivalence boundary", stop_eff = "Stop: non-equivalence declared", stop_fut = "Stop: equivalence declared",
                scn = c(Alternative = "At the margin", `Null hypothesis` = "At hazard ratio 1"), an = c("Analysis at the margin", "Analysis at hazard ratio 1"),
                err = c("Failing to declare equivalence at hazard ratio 1", "Declaring equivalence at the margin"),
                ref_hr = "hazard ratio 1 (equal hazards)"))
  list(eff = "Efficacy boundary", fut = "Futility boundary", stop_eff = "Stop for efficacy", stop_fut = "Stop for futility",
       scn = c(Alternative = "Under the alternative", `Null hypothesis` = "Under the null hypothesis"),
       an = c("Analysis under the alternative", "Analysis under the null hypothesis"), err = c("Type I error", "Type II error"), ref_hr = "no effect (hazard ratio 1)")
}

# the first part of the subtitles
.gs_count <- function(k) paste(k, if (k == 1L) "analysis" else "analyses")

.gs_sub_head <- function(s) {
  if (.gs_is_equiv(s)) return(paste0(.gs_count(length(s$frac)), "; equivalence margin ", .gs_fmt(s$equiv), " on the hazard ratio; risk at the margin ",
                                     .gs_fmt(.sx_ew("complement", s$power)), ", power at hazard ratio 1 ", .gs_fmt(.sx_ew("complement", s$alpha))))
  paste0(.gs_count(length(s$frac)), "; ", if (s$sides == 2L) "two-sided" else "one-sided", " alpha = ", .gs_fmt(s$alpha))
}

.sx_cumsum <- function(x) {
  out <- x
  if (length(x) > 1L) for (i in 2:length(x)) out[i] <- .sx_ew("add", out[i - 1L], x[i])
  out
}

# ---- sample_size_surv(design = ) and power_surv(design = ) ----------------------------------------------------------------
.gs_template_check <- function(design, what = "sample_size_surv") {
  if (!S7::S7_inherits(design, SurvXGSDesign))
    stop("'design' must be the result of gs_design(), which gives the boundaries and the spending functions to use", call. = FALSE)
  if (.gs_is_equiv(design@settings))
    stop(what, "(): 'design' is an equivalence design (gs_design(equivalence = ", .gs_fmt(design@settings$equiv), ")), whose error rates are not those of a test of a hazard ratio; ",
         "change its arguments in gs_design() itself", call. = FALSE)
  design
}

# the settings of `design` with the values of the call replacing the design's own
.gs_reuse <- function(design, ...) {
  s <- design@settings
  new <- list(...)
  new <- new[!vapply(new, is.null, logical(1L))]
  s[names(new)] <- new
  if ("ratio" %in% names(new)) s$q <- .sx_ew("div", s$ratio, .sx_ew("add", s$ratio, 1))
  if ("alpha" %in% names(new)) s$tail <- if (s$sides == 2L) .sx_ew("div", s$alpha, 2) else s$alpha
  s
}

# arguments that a sequential design does not accept (the design is for the log-rank statistic with proportional hazards)
.gs_guard <- function(call, fun) {
  nm <- setdiff(names(as.list(call))[-1L], "")
  bad <- intersect(nm, c("prob_event", "competing", "noncompliance", "dropin", "hr_times", "strata", "rho", "sd_x", "r2", "intervals",
                         "test", "nsim", "seed", "rng", "tau", "rmst_estimator", "phi_size", "phi_reps", "type", "method"))
  if (length(bad))
    stop(fun, "(): 'design' is a group-sequential design of the log-rank statistic with proportional hazards; ", paste0("'", bad, "'", collapse = ", "),
         " cannot be combined with it", call. = FALSE)
}

.gs_sample_size <- function(cl, design, hr, power, alpha, sides, ratio, accrual, followup, survival, loss, integration, supplied) {
  d <- .gs_template_check(design)
  if (isTRUE(supplied$sides) && as.integer(sides) != d@settings$sides)
    stop("'sides' differs from that of 'design' (", d@settings$sides, "); give a design made with the sides you need", call. = FALSE)
  ds <- d@settings; own <- !is.null(ds$survival)                     # every argument that is not given is that of the design
  pick <- function(nm, value, none) if (isTRUE(supplied[[nm]])) value else if (own) ds[[nm]] else none
  s <- .gs_settings(hr, power, if (supplied$alpha) alpha else d@settings$alpha, d@settings$sides, length(d@settings$frac), d@settings$frac,
                    d@settings$spending, if (d@settings$spending %in% c("obf", "pocock")) NULL else d@settings$spending_par, d@settings$futility,
                    d@settings$futility_spending, if (d@settings$futility == "none" || d@settings$futility_spending %in% c("obf", "pocock")) NULL else d@settings$futility_par,
                    d@settings$margin, if (supplied$ratio) ratio else d@settings$ratio,
                    pick("survival", survival, NULL), pick("accrual", accrual, 0), pick("followup", followup, NULL), pick("loss", loss, 0),
                    if (isTRUE(supplied$integration)) integration else ds$integration, ds$grid,
                    d@settings$boundary, if (d@settings$boundary %in% c("wang_tsiatis", "haybittle_peto")) d@settings$boundary_par)
  .gs_build(cl, s)
}

# power of the planned boundaries of `design` when the trial has `n` subjects or `events` final events
.gs_power <- function(cl, design, hr, n, events, supplied, alpha, ratio, accrual, followup, survival, loss, integration) {
  d <- .gs_template_check(design, "power_surv")
  ds <- d@settings
  s <- ds
  s$hr <- as.double(hr)
  if (s$hr <= 0 || !is.finite(s$hr)) stop("'hr' must be positive", call. = FALSE)
  if (s$hr >= ds$margin) stop("'hr' must be below the margin of the design (1 for superiority)", call. = FALSE)
  if (supplied$ratio) { ratio <- .pw_scalar(ratio, "ratio", 0, TRUE); s$ratio <- ratio; s$q <- .sx_ew("div", ratio, .sx_ew("add", ratio, 1)) }
  if (supplied$survival) {
    s$survival <- .pw_hazard(survival, "survival")
    old <- function(nm, value, none) if (supplied[[nm]]) value else if (!is.null(ds$survival)) ds[[nm]] else none
    s$accrual <- .pw_scalar(old("accrual", accrual, 0), "accrual"); s$loss <- .pw_scalar(old("loss", loss, 0), "loss")
    if (is.null(followup <- old("followup", followup, NULL))) stop("'followup' is needed with 'survival'", call. = FALSE)
    s$followup <- .pw_scalar(followup, "followup")
    if (s$accrual + s$followup <= 0) stop("'accrual' + 'followup' must be positive", call. = FALSE)
  } else if (supplied$accrual || supplied$followup || supplied$loss) {
    if (is.null(ds$survival)) stop("'accrual', 'followup' and 'loss' are used with 'survival' only", call. = FALSE)
    if (supplied$accrual) s$accrual <- .pw_scalar(accrual, "accrual")
    if (supplied$followup) s$followup <- .pw_scalar(followup, "followup")
    if (supplied$loss) s$loss <- .pw_scalar(loss, "loss")
  }
  if (supplied$integration) s$integration <- integration
  n_total <- NULL
  if (!is.null(n)) {
    if (is.null(s$survival)) stop("'n' needs 'survival', 'accrual' and 'followup' (here or in the design) to give the events; or give 'events'", call. = FALSE)
    h <- s$survival; integ <- if (s$integration == "exact") 1L else 0L
    ls <- if (s$loss > 0) rep(s$loss, length(h$cut))
    ev <- .gs_survival(1L, s$accrual + s$followup, h$cut, h$rate, ls, s$hr, s$q, s$accrual, s$followup, integ, n)$events
    n_total <- as.double(n); events <- ev
  } else if (!is.null(s$survival)) {
    h <- s$survival; integ <- if (s$integration == "exact") 1L else 0L
    ls <- if (s$loss > 0) rep(s$loss, length(h$cut))
    n_total <- .gs_survival(2L, events, h$cut, h$rate, ls, s$hr, s$q, s$accrual, s$followup, integ)$n
  }
  info <- .sx_ew("mul", s$frac, .gs_info_events(events, s$q, 1L))
  theta <- .gs_drift(s)
  bnd <- list(lower = d@bounds$lower, upper = d@bounds$upper, inner = d@bounds$inner)
  # the planned limits are kept; the inner limits of a wedge are the planned ones as well
  b <- list(lower = if (s$futility == "inner_wedge") d@table$z_futility else bnd$lower, upper = bnd$upper)
  .gs_finish(cl, s, info, b, theta, d@bounds$cum_alpha, kind = "power", n_total = if (is.null(s$survival)) NULL else n_total)
}

# ---- class, methods ----------------------------------------------------------------------------------------------------
.gs_fmt <- function(x, d = 4L) format(.sx_signif(x, d))

.gs_lines <- function(x) {
  s <- x@settings; sm <- x@result; tb <- x@table
  eq <- .gs_is_equiv(s)
  head <- paste0(if (x@kind == "power") "Power" else "Design", " of a group-sequential ", if (eq) "equivalence" else if (s$sides == 2L) "two-sided" else "one-sided",
                 " test of the log-rank statistic, ", .gs_count(length(s$frac)))
  fut <- switch(s$futility, none = "no futility rule", non_binding = "non-binding futility, spending of the type II error",
                binding = "binding futility, spending of the type II error", inner_wedge = "inner wedge (stopping to accept the null hypothesis)")
  a <- if (eq) paste0("Equivalent when the hazard ratio lies between ", .gs_fmt(.sx_ew("div", 1, s$equiv)), " and ", .gs_fmt(s$equiv), "; risk of declaring equivalence at the margin ",
                      .gs_fmt(.sx_ew("complement", s$power)), ", power at hazard ratio 1 ", .gs_fmt(.sx_ew("complement", s$alpha)), " (", .gs_rule_text(s, FALSE), "; ", .gs_family_label[[s$futility_spending]],
                      " spending for the declaration of equivalence); allocation ratio ", .gs_fmt(s$ratio))
       else paste0("Type I error ", .gs_fmt(s$alpha), " (", .gs_rule_text(s, FALSE), "); ", fut, "; hazard ratio ", .gs_fmt(s$hr), if (s$margin > 1) paste0(" against the margin ", .gs_fmt(s$margin)), "; allocation ratio ", .gs_fmt(s$ratio))
  r <- c(head, a, "")
  show <- tb[, intersect(c("analysis", "fraction", "events", "subjects", "time", "z_efficacy", "z_futility", "p_efficacy", "hr_efficacy", if (eq) "hr_futility"), names(tb))]
  if (all(is.na(tb$z_futility))) show$z_futility <- NULL
  if (eq) names(show) <- sub("^z_efficacy$", "z_nonequiv", sub("^z_futility$", "z_equiv", sub("^hr_efficacy$", "hr_nonequiv", sub("^hr_futility$", "hr_equiv", sub("^p_efficacy$", "p_nonequiv", names(show))))))
  show[] <- lapply(show, function(v) .sx_ew("signif", v, 4))
  r <- c(r, utils::capture.output(print(show, row.names = FALSE)), "")
  r <- c(r, paste0("Maximum information ", .gs_fmt(sm$max_information), " (", .gs_fmt(sm$inflation), " times the fixed-sample information); final events ",
                   .gs_fmt(sm$events_final), " (", .gs_fmt(sm$events_final_rounded, 6L), " rounded up)"))
  if (!is.null(sm$n_total)) r <- c(r, paste0("Subjects ", .gs_fmt(sm$n_total), " (", .gs_fmt(sm$n_total_rounded, 6L), " rounded up); last analysis at time ", .gs_fmt(sm$time_final)))
  if (eq) r <- c(r, "Declare equivalence when |Z| is below z_equiv, non-equivalence when |Z| is at least z_nonequiv; the hazard-ratio limits are for the estimate (reciprocals below 1).")
  r <- c(r, if (eq) paste0("Risk of declaring equivalence at the margin achieved ", .gs_fmt(sm$consumer_risk, 4L), "; probability of declaring equivalence at hazard ratio 1 ", .gs_fmt(sm$power_achieved, 4L))
            else paste0("Type I error achieved ", .gs_fmt(sm$alpha_achieved, 4L), "; power achieved ", .gs_fmt(sm$power_achieved, 4L)))
  w1 <- if (eq) "at the margin" else "under the alternative"; w0 <- if (eq) "at hazard ratio 1" else "under the null hypothesis"
  r <- c(r, paste0("Expected events: ", .gs_fmt(sm$expected_h1[["events"]]), " ", w1, ", ", .gs_fmt(sm$expected_h0[["events"]]), " ", w0,
                   if (!is.null(sm$n_total)) paste0("; subjects ", .gs_fmt(sm$expected_h1[["subjects"]]), " and ", .gs_fmt(sm$expected_h0[["subjects"]]),
                                                    "; time ", .gs_fmt(sm$expected_h1[["time"]]), " and ", .gs_fmt(sm$expected_h0[["time"]]))))
  r
}

S7::method(print, SurvXGSDesign) <- function(x, ...) {
  cat(c(.gs_lines(x), "", .method_lines(.method_keys(x))), sep = "\n")
  invisible(x)
}

S7::method(summary, SurvXGSDesign) <- function(object, ...) {
  cat(.gs_lines(object), sep = "\n")
  sm <- object@result
  cat("\nProbability of stopping at each analysis\n")
  st <- data.frame(analysis = seq_along(sm$stop_h1), alternative = sm$stop_h1, null = sm$stop_h0)
  if (.gs_is_equiv(object@settings)) names(st) <- c("analysis", "at_margin", "at_hr_1")
  print(st, row.names = FALSE)
  invisible(object)
}

S7::method(as.data.frame, SurvXGSDesign) <- function(x, ...) x@table

# ---- plots (project rule 15): boundaries on the Z, p-value and hazard-ratio scales, and the spending functions ------------------
.gs_plot_data <- function(x, what, axis) {
  tb <- x@table; s <- x@settings
  if (axis == "time" && is.null(tb$time)) stop("x_axis = \"time\" needs a design with 'survival', 'accrual' and 'followup'", call. = FALSE)
  xv <- if (axis == "time") tb$time else tb$fraction
  col <- switch(what, z = c("z_efficacy", "z_futility"), p = c("p_efficacy", "p_futility"), hr = c("hr_efficacy", "hr_futility"))
  eff <- tb[[col[1L]]]; fut <- tb[[col[2L]]]
  d <- data.frame(x = xv, efficacy = eff, futility = fut)
  if (what == "z" && s$sides == 2L && s$futility != "inner_wedge") d$lower <- .sx_ew("neg", eff)
  if (what == "z" && s$futility == "inner_wedge") { d$lower <- .sx_ew("neg", eff); d$futility_lower <- .sx_ew("neg", fut) }
  if (what == "p" && s$futility == "inner_wedge") d$futility <- fut
  if (what == "hr" && .gs_is_equiv(s)) { d$lower <- .sx_ew("div", rep(1, length(eff)), eff); d$futility_lower <- .sx_ew("div", rep(1, length(fut)), fut) }
  d
}

.gs_plot_labels <- function(x, what, axis) {
  s <- x@settings
  list(xlab = if (axis == "time") "Calendar time of the analysis" else "Information fraction",
       ylab = switch(what, z = "Standardised log-rank statistic (Z)", p = "One-sided p-value",
                     hr = "Hazard ratio at the boundary (experimental over control)"),
       title = switch(what, z = "Stopping boundaries", p = "Stopping boundaries on the p-value scale", hr = "Stopping boundaries on the hazard-ratio scale"),
       sub = paste0(.gs_sub_head(s), "; ",
                    .gs_rule_text(s), "; ", switch(s$futility, none = "no futility rule", non_binding = "non-binding futility",
                    binding = "binding futility", inner_wedge = if (.gs_is_equiv(s)) "inner wedge declares equivalence" else "inner wedge")))
}

.gs_okabe <- c(eff = "#0072B2", fut = "#D55E00")
# user-supplied texts of a figure: the default text when the argument is not given, none when NULL, the string otherwise
.sx_auto <- structure(list(), class = "sx_auto")
.sx_override <- function(lb, title, subtitle, xlab, ylab) {
  pick <- function(u, d) if (inherits(u, "sx_auto")) d else u
  lb["title"] <- list(pick(title, lb$title)); lb["sub"] <- list(pick(subtitle, lb$sub))
  lb["xlab"] <- list(pick(xlab, lb$xlab)); lb["ylab"] <- list(pick(ylab, lb$ylab))
  lb
}
.sx_mtext <- function(txt, ...) if (!is.null(txt) && nzchar(txt)) graphics::mtext(txt, ...)
.sx_title <- function(txt, ...) if (!is.null(txt) && nzchar(txt)) graphics::title(main = txt, ...)
# base-figure helpers: a legend inside the bottom margin whatever the size of the device, and a subtitle wrapped to the width of the figure
.gs_legend_inset <- function(gap = 0.012) { p <- graphics::par("plt"); c(0, -(p[3] - gap) / (p[4] - p[3])) }
.gs_wrap <- function(txt, width = 90) if (is.null(txt) || !nzchar(txt)) character() else strwrap(txt, width)
# characters of a centred line at the size cex_sub: the panel is not in the middle of the figure (margins of 5.4 and 1 lines)
.gs_sub_width <- function(width, cex_sub = 0.8) min(width, max(20, floor((graphics::par("fin")[1L] - 4.6 * graphics::par("csi")) / (0.066 * cex_sub / 0.8))))
.gs_top_extra <- function(lb, width = 90) 0.85 * max(0, length(.gs_wrap(lb$sub, .gs_sub_width(width))) - 1L)
.gs_top <- function(lb, cex_main = 1.1, cex_sub = 0.8, width = 90) {
  ln <- .gs_wrap(lb$sub, .gs_sub_width(width)); n <- length(ln)
  if (!is.null(lb$title) && nzchar(lb$title)) {                                                   # a title wider than the figure is drawn smaller
    w <- graphics::strwidth(lb$title, units = "inches", cex = cex_main, font = 2); room <- 0.95 * (graphics::par("fin")[1L] - 4.6 * graphics::par("csi"))
    if (w > room) cex_main <- cex_main * max(0.5, room / w)
  }
  .sx_title(lb$title, line = 2.2 + 0.85 * max(0, n - 1L), cex.main = cex_main)
  for (i in seq_len(n)) graphics::mtext(ln[i], side = 3, line = 0.8 + 0.85 * (n - i), cex = cex_sub)
}
.gs_what <- c("z", "p", "hr", "spending", "crossing", "expected", "timeline", "power")

# ---- crossing probabilities, expected size, calendar-time layout ---------------------------------------------------------------
# probability of stopping at each analysis for efficacy and for futility, under the alternative and under the null hypothesis
.gs_cross_data <- function(x) {
  s <- x@settings; tb <- x@table; sm <- x@result
  d1 <- c(tb$cum_power[1L], if (nrow(tb) > 1L) vapply(2:nrow(tb), function(i) .sx_ew("sub", tb$cum_power[i], tb$cum_power[i - 1L]), numeric(1)))
  d0 <- c(tb$cum_alpha[1L], if (nrow(tb) > 1L) vapply(2:nrow(tb), function(i) .sx_ew("sub", tb$cum_alpha[i], tb$cum_alpha[i - 1L]), numeric(1)))
  # cum_alpha of a non-binding rule ignores the futility boundary; the stopping probabilities of the figure follow it
  if (s$futility == "non_binding") d0 <- .gs_probs(x@info, x@bounds$lower, x@bounds$upper, 0, NULL, s$grid)$upper
  f1 <- if (s$futility == "none") rep(0, nrow(tb)) else .sx_ew("pmax", .sx_ew("sub", sm$stop_h1, d1), 0)
  f0 <- if (s$futility == "none") rep(0, nrow(tb)) else .sx_ew("pmax", .sx_ew("sub", sm$stop_h0, d0), 0)
  data.frame(analysis = rep(tb$analysis, 4L), scenario = rep(c("Alternative", "Null hypothesis"), each = 2L * nrow(tb)),
             rule = rep(rep(c("Efficacy", "Futility"), each = nrow(tb)), 2L), prob = c(d1, f1, d0, f0))
}

# expected number of events, subjects and time as a percentage of the planned maximum
.gs_expected_data <- function(x) {
  sm <- x@result
  q <- c(events = sm$events_final, if (!is.null(sm$n_total)) c(subjects = sm$n_total, time = sm$time_final))
  lab <- c(events = "Events", subjects = "Subjects", time = "Calendar time")[names(q)]
  rows <- lapply(seq_along(q), function(i) {
    nm <- names(q)[i]
    data.frame(quantity = lab[[i]], scenario = c("Alternative", "Null hypothesis"),
               value = c(sm$expected_h1[[nm]], sm$expected_h0[[nm]]),
               percent = .sx_ew("mul", .sx_ew("div", c(sm$expected_h1[[nm]], sm$expected_h0[[nm]]), q[[i]]), 100), maximum = q[[i]])
  })
  out <- do.call(rbind, rows)
  out$quantity <- factor(out$quantity, levels = unique(out$quantity))
  out
}

.gs_timeline_data <- function(x) {
  s <- x@settings; tb <- x@table
  if (is.null(tb$time)) stop("what = \"timeline\" needs a design with 'survival', 'accrual' and 'followup' (the calendar time of the analyses)", call. = FALSE)
  list(accrual = s$accrual, end = tb$time[nrow(tb)], time = tb$time, time_null = tb$time_null, events = tb$events, subjects = tb$subjects)
}

.gs_extra_labels <- function(x, what) {
  s <- x@settings
  sub <- paste0(.gs_sub_head(s), "; ", .gs_rule_text(s), if (!.gs_is_equiv(s)) paste0("; hazard ratio ", .gs_fmt(s$hr)))
  switch(what, crossing = list(title = "Probability of stopping at each analysis", sub = sub, xlab = "Analysis", ylab = "Probability of stopping"),
         expected = list(title = "Expected size of the trial as a share of the planned maximum", sub = paste0(sub, "; dotted line: the planned maximum"),
                         xlab = "Quantity (the value above each bar is the expected value in original units)", ylab = "Expected value, percent of the planned maximum"),
         timeline = list(title = "Calendar-time layout of accrual, follow-up and analyses", sub = sub, xlab = "Calendar time since the first subject enters", ylab = NULL))
}

.gs_plot_extra <- function(x, what, lab, ...) {
  lb <- .sx_override(.gs_extra_labels(x, what), lab$title, lab$subtitle, lab$xlab, lab$ylab)
  cols <- c(Efficacy = .gs_okabe[["eff"]], Futility = .gs_okabe[["fut"]])
  nm <- .gs_nm(x@settings)
  if (what == "crossing") {
    d <- .gs_cross_data(x); K <- nrow(x@table); fut <- any(d$rule == "Futility" & d$prob > 0)
    op <- graphics::par(mfrow = c(1, 2), mar = c(6.4, 4.6, 4.4, 0.8), oma = c(0, 0, 4, 0), mgp = c(3, 0.8, 0)); on.exit(graphics::par(op))
    yl <- c(0, max(1e-9, tapply(d$prob, list(d$scenario, d$analysis), sum)) * 1.1)
    for (sc in c("Alternative", "Null hypothesis")) {
      m <- rbind(Efficacy = d$prob[d$scenario == sc & d$rule == "Efficacy"], Futility = d$prob[d$scenario == sc & d$rule == "Futility"])
      if (!fut) m <- m[1L, , drop = FALSE]
      .sx_canvas(list(...), .fun = graphics::barplot, m, names.arg = seq_len(K), col = cols[rownames(m)], density = c(NA, 25)[seq_len(nrow(m))], angle = 45, ylim = yl, las = 1,
                        xlab = lb$xlab, ylab = lb$ylab, main = nm$scn[[sc]], cex.main = 0.95)
    }
    .sx_mtext(lb$title, outer = TRUE, line = 2.2, font = 2, cex = 1.05); .sx_mtext(lb$sub, outer = TRUE, line = 0.8, cex = 0.65)
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); graphics::plot.new()
    .sx_legend("bottom", horiz = TRUE, bty = "n", cex = 0.8, legend = c(nm$stop_eff, if (fut) nm$stop_fut),
                     fill = cols[c("Efficacy", if (fut) "Futility")], density = c(NA, if (fut) 25), angle = 45)
  } else if (what == "expected") {
    d <- .gs_expected_data(x)
    nq <- length(unique(d$quantity))
    m <- rbind(Alternative = d$percent[d$scenario == "Alternative"], `Null hypothesis` = d$percent[d$scenario == "Null hypothesis"])
    op <- graphics::par(mar = c(.sx_foot_lines(), 5.4, 3.6 + .gs_top_extra(lb), 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
    bp <- .sx_canvas(list(...), .fun = graphics::barplot, m, beside = TRUE, names.arg = as.character(unique(d$quantity)), col = c(.gs_okabe[["eff"]], .gs_okabe[["fut"]]), density = c(NA, 25), angle = 45,
                            ylim = c(0, 115), las = 1, xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab)
    .sx_abline(h = 100, col = "grey60", lty = 3)
    graphics::text(bp, as.vector(m), labels = .sx_signif(d$value, 3L), pos = 3, cex = 0.75)
    .sx_mtext(lb$xlab, side = 1, line = 2.6)
    .gs_top(lb, 1.0, 0.65, 110)
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8,
                     legend = unname(nm$scn), fill = c(.gs_okabe[["eff"]], .gs_okabe[["fut"]]), density = c(NA, 25), angle = 45)
  } else {
    d <- .gs_timeline_data(x); K <- length(d$time)
    op <- graphics::par(mar = c(.sx_foot_lines(), 5.4, 3.6 + .gs_top_extra(lb, 100), 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
    xr <- range(c(0, d$time, d$time_null)); xr[2L] <- xr[2L] * 1.04
    .sx_canvas(list(...), NA, xlim = xr, ylim = c(0.4, 3.6), xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, yaxt = "n", bty = "l")
    graphics::axis(2, at = c(1, 2, 3), labels = c("Accrual", "Follow-up", "Analyses"), las = 1, tick = FALSE)
    .sx_mtext(lb$xlab, side = 1, line = 2.6)
    .gs_top(lb, 1.0, 0.7, 100)
    graphics::rect(0, 0.8, d$accrual, 1.2, col = .gs_okabe[["eff"]], border = NA)
    graphics::rect(d$accrual, 1.8, d$end, 2.2, col = .gs_okabe[["fut"]], border = NA)
    graphics::segments(d$time, 2.6, d$time, 3.4, col = "grey60", lty = 3)
    graphics::points(d$time, rep(3, K), pch = 18, cex = 1.6, col = .gs_okabe[["eff"]])
    graphics::points(d$time_null, rep(2.8, K), pch = 5, cex = 1.0, col = .gs_okabe[["fut"]])
    graphics::text(d$time, rep(3.3, K), labels = paste0(seq_len(K), ": ", trimws(format(.sx_signif(d$events, 3L))), " events"), cex = 0.7, srt = 0, pos = 3, xpd = NA)
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8,
                     legend = nm$an, pch = c(18, 5), col = c(.gs_okabe[["eff"]], .gs_okabe[["fut"]]))
  }
  invisible(x)
}

.gs_autoplot_extra <- function(x, what, lab) {
  lb <- .sx_override(.gs_extra_labels(x, what), lab$title, lab$subtitle, lab$xlab, lab$ylab); G <- ggplot2::ggplot
  cols <- c(Efficacy = .gs_okabe[["eff"]], Futility = .gs_okabe[["fut"]])
  nm <- .gs_nm(x@settings); sc_lab <- if (.gs_is_equiv(x@settings)) nm$scn else c(Alternative = "Alternative", `Null hypothesis` = "Null hypothesis")
  th <- ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = "top")
  subt <- if (is.null(lb$sub)) NULL else paste(strwrap(lb$sub, 75), collapse = "
")
  if (what == "crossing") {
    d <- .gs_cross_data(x); d$analysis <- factor(d$analysis)
    if (!any(d$rule == "Futility" & d$prob > 0)) d <- d[d$rule == "Efficacy", ]
    return(G(d, ggplot2::aes(x = .data$analysis, y = .data$prob, fill = .data$rule))  +
             ggplot2::geom_col(colour = "black", linewidth = 0.3) + ggplot2::facet_wrap(~scenario, labeller = ggplot2::as_labeller(sc_lab)) +
             ggplot2::scale_fill_manual(values = cols, name = NULL, labels = c(Efficacy = nm$stop_eff, Futility = nm$stop_fut)) +
             ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = subt) + th)
  }
  if (what == "expected") {
    d <- .gs_expected_data(x)
    return(G(d, ggplot2::aes(x = .data$quantity, y = .data$percent, fill = .data$scenario)) +
             ggplot2::geom_col(position = ggplot2::position_dodge(0.8), width = 0.7, colour = "black", linewidth = 0.3) +
             ggplot2::geom_text(ggplot2::aes(label = as.character(.sx_signif(.data$value, 3L))), position = ggplot2::position_dodge(0.8), vjust = -0.4, size = 3) +
             ggplot2::geom_hline(yintercept = 100, colour = "grey60", linetype = 3) +
             ggplot2::scale_fill_manual(values = c(Alternative = .gs_okabe[["eff"]], `Null hypothesis` = .gs_okabe[["fut"]]), name = NULL, labels = sc_lab) +
             ggplot2::coord_cartesian(ylim = c(0, 115)) +
             ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = subt) + th)
  }
  d <- .gs_timeline_data(x); K <- length(d$time)
  bars <- data.frame(row = c("Accrual", "Follow-up"), x0 = c(0, d$accrual), x1 = c(d$accrual, d$end))
  pts <- rbind(data.frame(t = d$time, what = nm$an[1L]), data.frame(t = d$time_null, what = nm$an[2L]))
  pts$y <- ifelse(pts$what == nm$an[1L], 3, 2.75)
  G() + ggplot2::geom_segment(data = bars, ggplot2::aes(x = .data$x0, xend = .data$x1, y = .data$row, yend = .data$row, colour = .data$row), linewidth = 6) +
    ggplot2::geom_point(data = pts, ggplot2::aes(x = .data$t, y = factor("Analyses", levels = c("Accrual", "Follow-up", "Analyses")), shape = .data$what), size = 3, colour = "grey20") +
    ggplot2::geom_text(data = data.frame(t = d$time, lab = paste0(seq_len(K), ": ", trimws(format(.sx_signif(d$events, 3L))), " events")),
                       ggplot2::aes(x = .data$t, y = factor("Analyses", levels = c("Accrual", "Follow-up", "Analyses")), label = .data$lab), vjust = -1.4, size = 3) +
    ggplot2::scale_y_discrete(limits = c("Accrual", "Follow-up", "Analyses")) + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.12))) +
    ggplot2::scale_colour_manual(values = c(Accrual = .gs_okabe[["eff"]], `Follow-up` = .gs_okabe[["fut"]]), guide = "none") +
    ggplot2::scale_shape_manual(values = stats::setNames(c(18, 5), nm$an), name = NULL) +
    ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = subt) + th
}


# ---- power against the final number of events ---------------------------------------------------------------------------------
# overall power of the planned boundaries when the trial reaches `events` final events (information scaled, limits kept): .gs_power()
.gs_power_data <- function(x, points = 25L) {
  s <- x@settings
  if (.gs_is_equiv(s)) stop("what = \"power\" is not available for an equivalence design (its error rates are not those of a test of a hazard ratio)", call. = FALSE)
  e <- .sx_ew("mul", rep(x@result$events_final, points), .sx_seq(0.4, 1.6, points))
  none <- list(ratio = FALSE, survival = FALSE, accrual = FALSE, followup = FALSE, loss = FALSE, integration = FALSE)
  pw <- vapply(e, function(v) .gs_power(NULL, x, s$hr, NULL, v, none, NULL, NULL, NULL, NULL, NULL, NULL, NULL)@result$power_achieved, numeric(1))
  list(events = e, power = pw, point = c(x@result$events_final, x@result$power_achieved))
}

.gs_power_labels <- function(x) {
  s <- x@settings
  list(title = "Power against the number of events", xlab = "Final number of events (limits as planned)", ylab = "Power (probability of crossing an efficacy boundary)",
       sub = paste0(.gs_sub_head(s), "; ", .gs_rule_text(s), "; hazard ratio ", .gs_fmt(s$hr), "; the point is the planned design"))
}

.gs_plot_power <- function(x, lab, ...) {
  d <- .gs_power_data(x); lb <- .sx_override(.gs_power_labels(x), lab$title, lab$subtitle, lab$xlab, lab$ylab)
  op <- graphics::par(mar = c(.sx_foot_lines(), 5.4, 3.6 + .gs_top_extra(lb), 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
  .sx_canvas(list(...), d$events, d$power, type = "n", xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, ylim = c(0, 1), las = 1)
  .sx_mtext(lb$xlab, side = 1, line = 2.6)
  .gs_top(lb)
  .sx_abline(h = x@settings$power, col = "grey70", lty = 3)
  graphics::lines(d$events, d$power, lwd = 2, col = .gs_okabe[["eff"]])
  graphics::points(d$point[1L], d$point[2L], pch = 16, cex = 1.4, col = .gs_okabe[["fut"]])
  .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8,
                   legend = c("Power of the design", "Planned design", "Planned power"), col = c(.gs_okabe[["eff"]], .gs_okabe[["fut"]], "grey60"),
                   pch = c(NA, 16, NA), lty = c(1, NA, 3), lwd = c(2, NA, 1))
  invisible(x)
}

.gs_autoplot_power <- function(x, lab) {
  d <- .gs_power_data(x); lb <- .sx_override(.gs_power_labels(x), lab$title, lab$subtitle, lab$xlab, lab$ylab)
  subt <- if (is.null(lb$sub)) NULL else paste(strwrap(lb$sub, 75), collapse = "
")
  cv <- data.frame(events = d$events, power = d$power, series = "Power of the design")
  pt <- data.frame(events = d$point[1L], power = d$point[2L], series = "Planned design")
  ggplot2::ggplot(cv, ggplot2::aes(x = .data$events, y = .data$power)) +
    ggplot2::geom_hline(yintercept = x@settings$power, colour = "grey60", linetype = 3) +
    ggplot2::geom_line(ggplot2::aes(colour = .data$series), linewidth = 0.9) +
    ggplot2::geom_point(data = pt, ggplot2::aes(colour = .data$series), size = 3) +
    ggplot2::scale_colour_manual(values = c(`Power of the design` = .gs_okabe[["eff"]], `Planned design` = .gs_okabe[["fut"]]), name = NULL) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = subt) +
    ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = "top")
}


.gs_plot_impl <- function(x, what = .gs_what, x_axis = c("information", "time"), title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  what <- match.arg(what, .gs_what); axis <- match.arg(x_axis)
  lab <- list(title = title, subtitle = subtitle, xlab = xlab, ylab = ylab)
  if (what == "spending") return(.gs_plot_spending(x, lab, ...))
  if (what == "power") return(.gs_plot_power(x, lab, ...))
  if (what %in% c("crossing", "expected", "timeline")) return(.gs_plot_extra(x, what, lab, ...))
  d <- .gs_plot_data(x, what, axis); lb <- .sx_override(.gs_plot_labels(x, what, axis), title, subtitle, xlab, ylab)
  yy <- c(d$efficacy, d$futility, d$lower, d$futility_lower)
  yy <- yy[is.finite(yy)]
  yy <- c(yy, switch(what, z = 0, hr = 1, p = x@settings$tail))
  logy <- if (what %in% c("p", "hr")) "y" else ""
  op <- graphics::par(mar = c(.sx_foot_lines(), 5.4, 3.6 + .gs_top_extra(lb), 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
  .sx_canvas(list(...), d$x, d$efficacy, type = "n", xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, ylim = range(yy), xlim = range(d$x), las = 1, log = logy)
  .sx_mtext(lb$xlab, side = 1, line = 2.6)
  .gs_top(lb)
  .sx_abline(h = if (what == "z") 0 else if (what == "hr") 1 else x@settings$tail, col = "grey70", lty = 3)
  graphics::lines(d$x, d$efficacy, type = "b", pch = 16, lwd = 2, col = .gs_okabe[["eff"]])
  if (!is.null(d$lower)) graphics::lines(d$x, d$lower, type = "b", pch = 16, lwd = 2, col = .gs_okabe[["eff"]])
  if (any(is.finite(d$futility))) graphics::lines(d$x, d$futility, type = "b", pch = 17, lwd = 2, lty = 2, col = .gs_okabe[["fut"]])
  if (!is.null(d$futility_lower)) graphics::lines(d$x, d$futility_lower, type = "b", pch = 17, lwd = 2, lty = 2, col = .gs_okabe[["fut"]])
  fl <- any(is.finite(d$futility))
  nm <- .gs_nm(x@settings)
  ref <- switch(what, z = "no effect (Z = 0)", hr = nm$ref_hr, p = "nominal one-sided level")
  .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, legend = c(nm$eff, if (fl) nm$fut, ref),
                   col = c(.gs_okabe[c("eff", if (fl) "fut")], "grey60"), pch = c(16, if (fl) 17, NA), lty = c(1, if (fl) 2, 3), lwd = c(2, if (fl) 2, 1),
                   bty = "n", cex = 0.8)
  invisible(x)
}

S7::method(plot, SurvXGSDesign) <- function(
    x,
    what = .gs_what,
    x_axis = c("information", "time"),
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) .sx_plot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), function() .gs_plot_impl(x, what = what, x_axis = x_axis, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))


.gs_spend_curve <- function(s, points = 101L) {
  t <- .sx_seq(0, 1, points)
  fam <- .gs_families[[s$spending]]
  a <- .gs_spend(fam, s$spending_par, if (s$futility == "inner_wedge") s$alpha else s$tail, t)
  b <- if (s$futility != "none") .gs_spend(.gs_families[[s$futility_spending]], s$futility_par, .sx_ew("complement", s$power), t)
  list(t = t, alpha = a, beta = b)
}

.gs_plot_spending_labels <- function(s, cv, lab) {
  .sx_override(list(title = "Spending functions", xlab = "Information fraction", ylab = "Cumulative error spent",
                    sub = if (.gs_is_equiv(s)) paste0(.gs_family_label[[s$spending]], " (failing to declare equivalence at hazard ratio 1) and ", .gs_family_label[[s$futility_spending]], " (declaring equivalence at the margin)")
          else paste0(.gs_family_label[[s$spending]], if (!is.null(cv$beta)) paste0(" (type I) and ", .gs_family_label[[s$futility_spending]], " (type II)"))),
               lab$title, lab$subtitle, lab$xlab, lab$ylab)
}

.gs_plot_spending <- function(x, lab, ...) {
  s <- x@settings
  if (s$boundary != "spending") stop("a design with fixed boundaries (", s$boundary, ") has no spending function to draw; the cumulative type I error spent is in as.data.frame(x)$cum_alpha", call. = FALSE)
  cv <- .gs_spend_curve(s); lb <- .gs_plot_spending_labels(s, cv, lab)
  op <- graphics::par(mar = c(.sx_foot_lines(), 5.4, 3.6 + .gs_top_extra(lb), 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
  yl <- c(0, max(cv$alpha, cv$beta))
  .sx_canvas(list(...), cv$t, cv$alpha, type = "l", lwd = 2, col = .gs_okabe[["eff"]], xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab,
                 ylim = yl, las = 1)
  .sx_mtext(lb$xlab, side = 1, line = 2.6)
  .gs_top(lb)
  graphics::points(x@table$fraction, x@bounds$cum_alpha, pch = 16, col = .gs_okabe[["eff"]])
  if (!is.null(cv$beta)) graphics::lines(cv$t, cv$beta, lwd = 2, lty = 2, col = .gs_okabe[["fut"]])
  .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, legend = c(.gs_nm(s)$err[1L], if (!is.null(cv$beta)) .gs_nm(s)$err[2L], "Planned analyses"),
                   col = c(.gs_okabe[c("eff", if (!is.null(cv$beta)) "fut")], .gs_okabe[["eff"]]), lty = c(1, if (!is.null(cv$beta)) 2, NA),
                   pch = c(NA, if (!is.null(cv$beta)) NA, 16), lwd = 2, bty = "n", cex = 0.8)
  invisible(x)
}

.gs_autoplot_impl <- function(object, what = .gs_what, x_axis = c("information", "time"), title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  what <- match.arg(what, .gs_what); axis <- match.arg(x_axis)
  s <- object@settings
  lab <- list(title = title, subtitle = subtitle, xlab = xlab, ylab = ylab)
  if (what == "power") return(.gs_autoplot_power(object, lab))
  if (what %in% c("crossing", "expected", "timeline")) return(.gs_autoplot_extra(object, what, lab))
  if (what == "spending") {
    if (s$boundary != "spending") stop("a design with fixed boundaries (", s$boundary, ") has no spending function to draw; the cumulative type I error spent is in as.data.frame(x)$cum_alpha", call. = FALSE)
    cv <- .gs_spend_curve(s); lb <- .gs_plot_spending_labels(s, cv, lab)
    d <- data.frame(x = cv$t, y = cv$alpha, rule = "Type I error")
    if (!is.null(cv$beta)) d <- rbind(d, data.frame(x = cv$t, y = cv$beta, rule = "Type II error"))
    en <- .gs_nm(s)$err; names(en) <- c("Type I error", "Type II error")
    return(ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$rule, linetype = .data$rule)) + ggplot2::geom_line(linewidth = 0.9) +
             ggplot2::scale_colour_manual(values = c("Type I error" = .gs_okabe[["eff"]], "Type II error" = .gs_okabe[["fut"]]), name = NULL, labels = en) +
             ggplot2::scale_linetype_manual(values = c("Type I error" = 1, "Type II error" = 2), name = NULL, labels = en) +
             ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = lb$sub) + ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = "top"))
  }
  d <- .gs_plot_data(object, what, axis); lb <- .sx_override(.gs_plot_labels(object, what, axis), title, subtitle, xlab, ylab)
  long <- rbind(data.frame(x = d$x, y = d$efficacy, rule = "Efficacy", part = "upper"),
                if (!is.null(d$lower)) data.frame(x = d$x, y = d$lower, rule = "Efficacy", part = "lower"),
                if (any(is.finite(d$futility))) data.frame(x = d$x, y = d$futility, rule = "Futility", part = "upper"),
                if (!is.null(d$futility_lower)) data.frame(x = d$x, y = d$futility_lower, rule = "Futility", part = "lower"))
  long$grp <- paste(long$rule, long$part)
  refy <- switch(what, z = 0, hr = 1, p = s$tail)
  nmm <- .gs_nm(s)
  ggplot2::ggplot(long, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$rule, linetype = .data$rule, shape = .data$rule, group = .data$grp)) +
    ggplot2::geom_hline(yintercept = refy, colour = "grey60", linetype = 3) +
    ggplot2::geom_line(linewidth = 0.9) + ggplot2::geom_point(size = 2) +
    (if (what %in% c("p", "hr")) ggplot2::scale_y_log10() else NULL) +
    ggplot2::scale_colour_manual(values = c(Efficacy = .gs_okabe[["eff"]], Futility = .gs_okabe[["fut"]]), name = NULL, labels = c(Efficacy = nmm$eff, Futility = nmm$fut)) +
    ggplot2::scale_linetype_manual(values = c(Efficacy = 1, Futility = 2), name = NULL, labels = c(Efficacy = nmm$eff, Futility = nmm$fut)) +
    ggplot2::scale_shape_manual(values = c(Efficacy = 16, Futility = 17), name = NULL, labels = c(Efficacy = nmm$eff, Futility = nmm$fut)) +
    ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = if (is.null(lb$sub)) NULL else paste(strwrap(lb$sub, 75), collapse = "
")) + ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "top")
}

S7::method(autoplot, SurvXGSDesign) <- function(
    object,
    what = .gs_what,
    x_axis = c("information", "time"),
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) {
  .sx_check_args()
  .sx_autoplot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), g = .gs_autoplot_impl(object, what = what, x_axis = x_axis, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))
}

