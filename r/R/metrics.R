# the outcome, the predicted risks and the horizon of a performance measure; `status` may be NULL (checked elsewhere)
# the observed outcome of the measures: finite times from 0 and status codes 0 (censored), 1, 2, ..., one for each time
.sx_check_outcome <- function(fn, time, status) {
  if (!is.numeric(time) || !length(time) || !all(is.finite(time)) || any(time < 0))
    stop(fn, ": time must be non-negative finite numbers without missing values, one per subject", call. = FALSE)
  if (!(is.numeric(status) || is.logical(status)) || length(status) != length(time) || anyNA(status) || any(status != trunc(status) | status < 0))
    stop(fn, ": status must be whole numbers, 0 for censored, one for each element of time (", length(time), "), without missing values", call. = FALSE)
  invisible(NULL)
}

.sx_check_horizon <- function(fn, time, status, risk, t) {
  n <- length(time)
  if (length(risk) != n || length(status) != n) stop(fn, ": time, status and risk must have one value per subject", call. = FALSE)
  if (!is.numeric(time) || anyNA(time) || any(!is.finite(time)) || any(time < 0)) stop(fn, ": time must be non-negative finite numbers without missing values", call. = FALSE)
  if (anyNA(status)) stop(fn, ": status has missing values; remove those subjects first", call. = FALSE)
  .sx_check_outcome(fn, time, status)
  if (!is.numeric(risk) || anyNA(risk) || any(risk < 0 | risk > 1))
    stop(fn, ": risk must be probabilities in [0, 1] without missing values (the risk of the event, or the cumulative incidence of the cause, by time t)", call. = FALSE)
  if (!is.numeric(t) || length(t) != 1L || !is.finite(t) || t <= 0) stop(fn, ": t must be one positive finite time", call. = FALSE)
  last <- .sx_reduce("max", as.double(time))
  if (t > last) warning(fn, "(): t = ", format(t), " is beyond the last observed time (", format(last),
                        "): no subject is under observation there and the value cannot be interpreted", call. = FALSE)
  invisible(NULL)
}

#' Prediction performance at a time horizon
#'
#' @description
#' Measures how good predicted risks are at a time horizon \eqn{t}, for one event type or one cause
#' with competing risks, under right censoring:
#' \itemize{
#'   \item \code{brier_score()}: the Brier score (mean squared error of the predicted risk) and the
#'     index of prediction accuracy (IPA), which compares it with a model without covariates;
#'   \item \code{auc_t()}: the time-dependent area under the ROC curve (discrimination: are
#'     subjects who have the event by \eqn{t} given higher risks?);
#'   \item \code{calibration()}: predicted against observed risk in risk groups (do predicted
#'     risks of 20\% come true for 20\% of subjects?), the observed/expected ratio and the
#'     integrated calibration index of a smooth calibration curve.
#' }
#' With \code{se = TRUE} the Brier score and the AUC come with standard errors. Related:
#' \code{\link{cindex}} (concordance over the whole follow-up) and \code{\link{decision_curve}}
#' (net benefit).
#'
#' \strong{Use it when} the predicted risks of one event, or of one cause with competing risks, by one time are already
#' available as numbers, one per subject, and one measure of their quality is wanted. The data may be right censored; delayed
#' entry is not taken into account. Ideally the subjects were not used to fit the model.
#'
#' \strong{Use something else when} several measures, times or models are reported together (\code{\link{assess}}), models are
#' to be fitted and compared by cross-validation (\code{\link{compare_models}}), the ranking over the whole follow-up is asked
#' for (\code{\link{cindex}}), or the question is whether a decision based on the risks does more good than harm
#' (\code{\link{decision_curve}}).
#' @param time,status follow-up time and status (0 = censored, 1..K = cause) of the subjects whose
#'   risks are assessed.
#' @param risk predicted probability of the event (or of the cause of interest) by time \code{t}, one
#'   per subject: for example \code{predict(fit, newdata, times = t)} of a Fine-Gray or
#'   cause-specific model, or \code{1 - predict(fit, newdata, times = t, type = "survival")} of a
#'   survival model.
#' @param t the time horizon (a single number).
#' @param cause cause of interest.
#' @param groups number of risk groups for calibration.
#' @param smoother (\code{calibration()}) the smooth calibration curve behind the ICI: \code{"spline"} (default), the regression model of
#'   Austin, Harrell and van Klaveren (2020), or \code{"pseudo"}, jackknife pseudo-values averaged over neighbourhoods of the predicted risk
#'   (Gerds, Andersen and Kattan 2014), which assumes no form of the calibration curve (see Details). \code{"none"} leaves the curve out:
#'   only the groups, the calibration error and the observed/expected ratio are computed, which takes a fraction of the time with large data.
#' @param bandwidth (\code{calibration()} with \code{smoother = "pseudo"}) size of the neighbourhoods, a number in (0, 1] on the scale of the
#'   empirical distribution of the predicted risks: 0.1 takes the subjects within 10\% of the ordered predictions on either side.
#'   \code{NULL} (default): the direct plug-in choice (Sheather and Jones 1991); 1 gives one point, calibration in the large.
#' @param se also return the standard error (see Details).
#' @param level confidence level of the interval of the AUC and of the observed/expected ratio.
#' @param band (\code{calibration()}) number of bootstrap replicates of a pointwise percentile band for the smooth calibration curve (0: no band). Whole clusters are resampled when \code{cluster} is given; the band is returned as the attribute \code{"band"}.
#' @param seed,rng (\code{calibration()}) seed and generator of the bootstrap of the band, as in \code{\link{fg}}.
#' @param se_type (\code{brier_score()}, \code{auc_t()}) how the standard errors treat the censoring weights: \code{"estimated"} (default) includes the estimation of the Kaplan-Meier censoring distribution, as \code{assess(se = "estimated")}; \code{"conservative"} takes the weights as known.
#' @param weights,cluster (\code{brier_score()}, \code{auc_t()}, \code{calibration()}) case weights and clusters, one value per subject; see \code{\link{assess}}. The group means and the Aalen-Johansen estimates are weighted, the observed/expected ratio and its interval use influence functions summed within clusters.
#' @details
#' \subsection{Brier score}{
#' \eqn{BS(t) = n^{-1} \sum_i \hat W_i(t) \{I(T_i \le t, \mathrm{cause}_i = 1) - \hat r_i\}^2},
#' with inverse-probability-of-censoring weights \eqn{\hat W_i(t)} from the Kaplan-Meier estimate of
#' the censoring distribution: \eqn{1/\hat G(T_i-)} for subjects with an event (of any cause) by
#' \eqn{t}, \eqn{1/\hat G(t)} for those still at risk, and 0 for those censored before \eqn{t}
#' (Graf et al. 1999; Gerds and Schumacher 2006). The null model predicts the Aalen-Johansen
#' (Kaplan-Meier) estimate for everybody, and \eqn{IPA = 1 - BS/BS_{null}} (Kattan and Gerds 2018).
#' }
#' \subsection{AUC}{
#' The probability that a subject with the event of interest by \eqn{t} has a higher predicted risk
#' than a subject without it, with the same weights; subjects with a competing event before \eqn{t}
#' count as controls ("definition 2" of Blanche et al. 2013). Ties in the predicted risk count one
#' half.
#' }
#' \subsection{Calibration}{
#' Subjects are grouped by predicted risk (\code{groups} quantile groups); in each group the mean
#' predicted risk is compared with the Aalen-Johansen estimate of the observed risk at \eqn{t}
#' (Gerds, Andersen and Kattan 2014). The calibration error is the size-weighted mean absolute
#' difference.
#' }
#' \subsection{Standard errors}{
#' With \code{se = TRUE} the standard error of the Brier score and of the AUC is
#' \eqn{\mathrm{sd}(\psi_i)/\sqrt{n}}, where \eqn{\psi_i} is the influence function of subject
#' \eqn{i}, which with \code{se_type = "estimated"} (default) includes the estimation of the
#' Kaplan-Meier censoring distribution (Blanche et al. 2013; \code{riskRegression::Score(conservative = FALSE)}) and
#' with \code{"conservative"} takes the censoring weights as known (\code{conservative = TRUE}).
#' \code{\link{compare_models}} use the influence functions with the
#' weights taken as known for the paired difference of two models.
#' }
#' \subsection{Calibration in the large and smooth calibration}{
#' \code{calibration()} also returns the observed/expected ratio: the Aalen-Johansen (Kaplan-Meier)
#' risk at \eqn{t} over the mean predicted risk, with the interval
#' \eqn{\exp\{\log(O/E) \pm z\, se(O)/O\}}. The interval takes the mean predicted risk as fixed, although it comes from the same
#' subjects; it is therefore a little wide when the predicted risks differ much between subjects (in simulated data with exact risks
#' the 95\% interval contained the true ratio in 97\% of 2000 samples, and in 94\% with one risk for all). It also returns the integrated calibration index of Austin, Harrell
#' and van Klaveren (2020): a Cox model (with competing risks, a Fine-Gray model) of the outcome on a
#' natural cubic spline of \eqn{\log\{-\log(1 - \hat r)\}} with knots at its 10th, 50th and 90th
#' percentiles gives a calibrated risk for every subject; ICI, E50 and E90 are the mean, median and
#' 90th percentile of its absolute difference from the predicted risk. This curve is that of a
#' model: with competing risks it assumes proportional subdistribution hazards in the spline terms, and
#' when the model does not hold the three measures keep a bias however large the sample.
#' }
#' \subsection{Smooth calibration by pseudo-values}{
#' With \code{smoother = "pseudo"} every subject gets the jackknife pseudo-value of the Aalen-Johansen
#' (Kaplan-Meier) risk at \eqn{t}, \eqn{n \hat F(t) - (n - 1) \hat F^{(-i)}(t)}{n F(t) - (n - 1) F(-i)(t)} (Andersen,
#' Klein and Rosthoj 2003), computed exactly. The curve at a predicted risk \eqn{p} is the mean of the
#' pseudo-values of the subjects with \eqn{|H_n(p) - H_n(\hat r_i)| \le a}{|Hn(p) - Hn(r_i)| <= a}, \eqn{H_n}{Hn} the empirical
#' distribution function of the predicted risks and \eqn{a} the bandwidth (Gerds, Andersen and Kattan
#' 2014, eq. 3). ICI, E50 and E90 are computed from this curve in the same way. It makes no assumption
#' on the shape of the curve, but it is rougher than the spline curve, its values may lie slightly
#' outside [0, 1], the measures are biased upwards in small samples (every wiggle counts as
#' miscalibration), and the censoring must not depend on the predicted risk or on the covariates.
#' Case weights are not accepted; \code{cluster} affects the observed/expected ratio and the band only.
#' The groups, the observed/expected ratio and \code{"error"} do not depend on \code{smoother}.
#' }
#' @section Interpreting the result:
#' \itemize{
#'   \item Brier score: 0 is perfect; a model that predicts 50\% for everybody scores 0.25. It
#'     depends on how common the event is, so compare it with the null model: IPA > 0 means the
#'     model is better than ignoring the covariates, IPA = 0.10 means 10\% of the null model's
#'     error is removed. Negative IPA: the model is worse than no model.
#'   \item AUC: 0.5 is no discrimination, 1 perfect; 0.7 to 0.8 is common for clinical models. AUC
#'     ignores calibration: a model can rank well and still predict wrong risks.
#'   \item Calibration: points near the diagonal (mean predicted = observed) and a small error.
#'     O/E = 1 means the average risk is right (O/E = 1.2: the model predicts 20\% too few events);
#'     an ICI of 0.02 means the predicted risks are on average 2 percentage points from the calibrated
#'     risks.
#' }
#' Measured on the data used for fitting, all three are optimistic; use cross-validation or
#' external data for an honest assessment.
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{risk must be probabilities in [0, 1] without missing values}}{a linear predictor, a percentage or a missing
#'     value was passed; give the probability of the event (or of the cause) by \code{t}, not the survival probability.}
#'   \item{\code{time, status and risk must have one value per subject}}{the three vectors differ in length, often because the
#'     fit left out subjects with missing covariates.}
#'   \item{\code{t must be one positive finite time}}{one horizon per call; use \code{\link{assess}} for several.}
#'   \item{Warning \code{t = ... is beyond the last observed time}}{no subject is followed that long; the value has no meaning.}
#'   \item{A value \code{NaN}}{no subject has had the event by \code{t} (AUC, IPA), or nobody is left without it (AUC).}
#'   \item{\code{calibration: 'bandwidth' belongs to smoother = "pseudo"}}{remove \code{bandwidth} or choose that smoother.}
#'   \item{\code{calibration: 'band' is the band of the smooth calibration curve}}{\code{smoother = "none"} has no curve; remove
#'     \code{band} or choose another smoother.}
#'   \item{\code{calibration: smoother = "pseudo" is not defined for case weights}}{use \code{smoother = "spline"}.}
#' }
#' A risk that is high for the subjects without the event gives an AUC below 0.5: check that the survival probability was not
#' passed instead of the risk.
#' @section Works with:
#' The risks may come from any model, for example \code{\link{predict.SurvX}} of \code{\link{cox}}, \code{\link{fg}},
#' \code{\link{csc}}, \code{\link{parsurv}}, \code{\link{directcif}} or \code{\link{rforest}}, or from another package. The
#' results are a named vector, a number or a data frame, not model objects: there is no \code{plot()}, \code{predict()} or
#' \code{coef()} method for them. The calibration curve and the measures over time are drawn by \code{plot()} of
#' \code{\link{assess}}. The references are \code{sx_references("brier_score")}, \code{sx_references("auc_t")} and
#' \code{sx_references("calibration")}.
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}), the Brier score, that of the null model and the AUC agree with
#' \code{riskRegression::Score} to \eqn{2 \times 10^{-14}} on 82 data sets with and without competing
#' risks. They are about 10 times faster than \code{Score} on \eqn{n = 10000}. The standard errors
#' equal those of \code{Score(conservative = TRUE, se.fit = TRUE)}; the O/E equals the Aalen-Johansen
#' estimate of \code{survival::survfit}; ICI, E50 and E90 equal a calibration model fitted with
#' \code{survival::coxph} and \code{splines::ns} (validation suite, \code{validation/r_reference/R/07_assess.R}).
#' @return
#' \code{brier_score}: named vector with \code{brier}, \code{brier_null} (Aalen-Johansen
#'   prediction for everyone) and \code{ipa = 1 - brier / brier_null}, and with \code{se = TRUE}
#'   \code{se}. \code{auc_t}: the AUC; with \code{se = TRUE} a vector with \code{auc}, \code{se},
#'   \code{lower} and \code{upper}. \code{calibration}: a data frame with mean predicted and
#'   observed (Aalen-Johansen) risk per group; its attribute \code{"error"} is the size-weighted mean
#'   absolute difference, \code{"oe"} the observed/expected ratio with its interval (three numbers),
#'   \code{"ici"}, \code{"e50"} and \code{"e90"} the smooth calibration measures and \code{"smooth"} a
#'   data frame of the predicted and calibrated risks, ordered by predicted risk (\code{NULL} when the
#'   calibration model cannot be fitted, for example when all predicted risks are equal). With
#'   \code{smoother = "pseudo"}, \code{"smooth"} has a column \code{pseudo} (the pseudo-values) and
#'   there are two further attributes, \code{"smoother"} and \code{"bandwidth"} (the value used). With \code{smoother = "none"},
#'   \code{"smooth"} is \code{NULL}, \code{"ici"}, \code{"e50"} and \code{"e90"} are \code{NA}.
#' @references
#' Graf E, Schmoor C, Sauerbrei W, Schumacher M (1999) Assessment and comparison of prognostic
#'   classification schemes for survival data. Statistics in Medicine 18:2529-2545.
#'
#' Gerds TA, Schumacher M (2006) Consistent estimation of the expected Brier score in general survival
#'   models with right-censored event times. Biometrical Journal 48:1029-1040.
#'
#' Kattan MW, Gerds TA (2018) The index of prediction accuracy: an intuitive measure useful for
#'   evaluating risk prediction models. Diagnostic and Prognostic Research 2:7.
#'
#' Blanche P, Dartigues J-F, Jacqmin-Gadda H (2013) Estimating and comparing time-dependent areas
#'   under receiver operating characteristic curves for censored event times with competing risks.
#'   Statistics in Medicine 32:5381-5397.
#'
#' Gerds TA, Andersen PK, Kattan MW (2014) Calibration plots for risk prediction models in the
#'   presence of competing risks. Statistics in Medicine 33:3191-3203.
#'
#' Austin PC, Harrell FE, van Klaveren D (2020) Graphical calibration curves and the integrated
#'   calibration index (ICI) for survival models. Statistics in Medicine 39:2714-2742.
#'
#' Andersen PK, Klein JP, Rosthoj S (2003) Generalised linear models for correlated pseudo-observations,
#'   with applications to multi-state models. Biometrika 90:15-27.
#'
#' Sheather SJ, Jones MC (1991) A reliable data-based bandwidth selection method for kernel density
#'   estimation. Journal of the Royal Statistical Society, Series B 53:683-690.
#'
#' All references: \code{sx_references("brier_score")}, \code{sx_references("auc_t")},
#' \code{sx_references("calibration")}.
#' @seealso
#' \code{\link{compare_models}} (cross-validated comparison),
#' \code{\link{cindex}}, \code{\link{decision_curve}}, \code{\link{predict.SurvX}},
#' \code{vignette("prediction", "SurvX")}.
#' @examples
#' set.seed(3)
#' n <- 400
#' d <- data.frame(x = rnorm(n))
#' t1 <- rexp(n, 0.3 * exp(0.8 * d$x)); t2 <- rexp(n, 0.2); cens <- runif(n, 0, 5)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#'
#' ## predicted 2-year risk of cause 1 from a Fine-Gray model
#' fit <- fg(Event(time, status) ~ x, d)
#' risk <- predict(fit, d, times = 2)[, 1]
#'
#' brier_score(d$time, d$status, risk, t = 2)     # brier, brier_null, ipa
#' brier_score(d$time, d$status, risk, t = 2, se = TRUE)
#' auc_t(d$time, d$status, risk, t = 2, se = TRUE)   # auc, se, lower, upper
#' cal <- calibration(d$time, d$status, risk, t = 2, groups = 5)
#' cal
#' attr(cal, "oe")                                # observed / expected, with its interval
#' c(ICI = attr(cal, "ici"), E50 = attr(cal, "e50"), E90 = attr(cal, "e90"))
#' ## the same measures from a curve without a regression model
#' cal2 <- calibration(d$time, d$status, risk, t = 2, groups = 5, smoother = "pseudo")
#' c(ICI = attr(cal2, "ici"), bandwidth = attr(cal2, "bandwidth"))
#' plot(cal$predicted, cal$observed, xlim = c(0, 1), ylim = c(0, 1),
#'      xlab = "predicted risk", ylab = "observed risk"); abline(0, 1, lty = 2)
#' @export
brier_score <- function(time, status, risk, t, cause = 1L, se = FALSE, weights = NULL, cluster = NULL, se_type = c("estimated", "conservative")) {
  .sx_check_args()
  n <- length(time)
  .sx_check_horizon("brier_score", time, status, risk, t)
  se_type <- match.arg(se_type)
  des <- .assess_design(weights, cluster, NULL, n, "brier_score"); cw <- des$w; cl <- des$cl
  if (!is.null(cw) || !is.null(cl)) {                  # case weights and clusters: the whole computation is that of assess()
    a <- .sx_assess(time, status, list(risk), t, cause, mask = 1L, cw = cw, cl = cl, cens = if (se_type == "estimated") list(type = 1L))$a[, 1L, 1L]
    out <- c(brier = unname(a["brier"]), brier_null = unname(a["brier_null"]), ipa = unname(a["ipa"]))
    if (isTRUE(se)) out <- c(out, se = unname(a["brier_se"]))
    return(out)
  }
  r <- .C(SX_brier, as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.double(risk), as.double(t),
          brier = double(1), null = double(1), ipa = double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "brier_score")
  out <- c(brier = r$brier, brier_null = r$null, ipa = r$ipa)
  if (isTRUE(se)) out <- c(out, se = unname(.sx_assess(time, status, list(risk), t, cause, mask = 1L, cens = if (se_type == "estimated") list(type = 1L))$a["brier_se", 1L, 1L]))
  out
}

#' @rdname brier_score
#' @export
auc_t <- function(time, status, risk, t, cause = 1L, se = FALSE, level = 0.95, weights = NULL, cluster = NULL, se_type = c("estimated", "conservative")) {
  .sx_check_args()
  n <- length(time)
  .sx_check_horizon("auc_t", time, status, risk, t)
  se_type <- match.arg(se_type)
  des <- .assess_design(weights, cluster, NULL, n, "auc_t"); cw <- des$w; cl <- des$cl
  cens <- if (se_type == "estimated") list(type = 1L)
  if (!is.null(cw) || !is.null(cl)) {
    a <- .sx_assess(time, status, list(risk), t, cause, level = level, mask = 2L, cw = cw, cl = cl, cens = cens)$a[, 1L, 1L]
    if (!isTRUE(se)) return(unname(a["auc"]))
    return(c(auc = unname(a["auc"]), se = unname(a["auc_se"]), lower = unname(a["auc_lower"]), upper = unname(a["auc_upper"])))
  }
  r <- .C(SX_auc, as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.double(risk), as.double(t),
          auc = double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "auc_t")
  if (!isTRUE(se)) return(r$auc)
  a <- .sx_assess(time, status, list(risk), t, cause, level = level, mask = 2L, cens = cens)$a[, 1L, 1L]
  c(auc = r$auc, se = unname(a["auc_se"]), lower = unname(a["auc_lower"]), upper = unname(a["auc_upper"]))
}

#' @rdname brier_score
#' @export
calibration <- function(time, status, risk, t, cause = 1L, groups = 10L, level = 0.95, weights = NULL, cluster = NULL,
                        band = 0L, seed = NULL, rng = c("R", "core"), smoother = c("spline", "pseudo", "none"), bandwidth = NULL) {
  .sx_check_args()
  given <- !is.null(seed)
  n <- length(time)
  .sx_check_horizon("calibration", time, status, risk, t)
  if (!is.numeric(groups) || length(groups) != 1L || is.na(groups) || groups < 2L) stop("calibration: groups must be a whole number >= 2", call. = FALSE)
  smoother <- match.arg(smoother)
  if (!is.null(bandwidth)) {
    if (smoother != "pseudo") stop("calibration: 'bandwidth' belongs to smoother = \"pseudo\"", if (smoother == "spline") "; the spline smoother has fixed knots", call. = FALSE)
    if (!is.numeric(bandwidth) || length(bandwidth) != 1L || is.na(bandwidth) || bandwidth <= 0 || bandwidth > 1)
      stop("calibration: 'bandwidth' must be one number in (0, 1], a share of the subjects ordered by predicted risk", call. = FALSE)
  }
  if (smoother == "pseudo" && !is.null(weights))
    stop("calibration: smoother = \"pseudo\" is not defined for case weights (jackknife pseudo-values of weighted data have no published form); ",
         "use smoother = \"spline\", which accepts 'weights'", call. = FALSE)
  if (smoother == "none" && !is.null(band) && band > 0L)
    stop("calibration: 'band' is the band of the smooth calibration curve, which smoother = \"none\" leaves out; use smoother = \"spline\" or \"pseudo\"", call. = FALSE)
  des <- .assess_design(weights, cluster, NULL, n, "calibration"); cw <- des$w; cl <- des$cl
  r <- .C(SX_calibration, as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.double(risk), as.double(t),
          as.integer(groups), pred = double(groups), obs = double(groups), size = double(groups), error = double(1),
          m = integer(1), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "calibration")
  k <- seq_len(r$m)
  a <- .sx_assess(time, status, list(risk), t, cause, groups, level, mask = 28L, cw = cw, cl = cl)$a[, 1L, 1L]   # observed/expected only: the groups are above, the curve is fitted below
  if (smoother == "none") {
    sm <- list(rc = 1L); smooth <- NULL
    a[c("ici", "e50", "e90")] <- NA_real_
  } else if (smoother == "pseudo") {
    o <- order(risk)
    sm <- .sx_pseudo_calibration(time, status, risk, t, cause, bandwidth)
    smooth <- if (sm$rc == 0L) data.frame(predicted = as.double(risk)[o], observed = sm$observed[o], pseudo = sm$pseudo[o]) else NULL
    bandwidth <- sm$out[4L]
    a[c("ici", "e50", "e90")] <- sm$out[1:3]
  } else {
    o <- order(risk)
    sm <- .C(SX_smooth_calibration, as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.double(risk),
             as.double(t), observed = double(n), out = double(3), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw), 0L, double(1), double(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    if (sm$rc < 0L) .sx_rc(sm$rc, "calibration")
    smooth <- if (sm$rc == 0L) data.frame(predicted = as.double(risk)[o], observed = sm$observed[o]) else NULL
    a[c("ici", "e50", "e90")] <- ifelse(is.nan(sm$out), NA_real_, sm$out)
  }
  bd <- NULL
  if (!is.null(band) && band > 0L && sm$rc == 0L) {
    rng <- match.arg(rng)
    at <- if (smoother == "pseudo") function(time, status, risk, t, cause, cw, grid) {
      g <- .sx_pseudo_calibration(time, status, risk, t, cause, bandwidth, grid)
      g$grid_obs
    } else .sx_smooth_at
    seed <- .resolve_seed(seed, rng, need = TRUE); band_seed <- as.integer(seed)
    bd <- .calibration_band(time, status, risk, t, cause, cw, cl, band, seed, level, at)
  }
  out <- structure(data.frame(group = k, n = r$size[k], predicted = r$pred[k], observed = r$obs[k]), error = r$error,
                   oe = unname(a[c("oe", "oe_lower", "oe_upper")]), ici = unname(a["ici"]), e50 = unname(a["e50"]), e90 = unname(a["e90"]),
                   smooth = smooth, band = bd)
  # not with smoother = "none": attr(x, "smooth") matches names in part and would return the text
  if (smoother == "pseudo") { attr(out, "smoother") <- smoother; attr(out, "bandwidth") <- bandwidth }
  if (!is.null(bd)) attr(out, "seed") <- band_seed else seed <- NULL
  .sx_record(out, "calibration", environment(), c("time", "status", "risk", "weights", "cluster"), given)
}

# smooth calibration by pseudo-values (core): the curve at the subjects and, with 'grid', at stated predicted risks
.sx_pseudo_calibration <- function(time, status, risk, t, cause, bandwidth, grid = NULL) {
  n <- length(time); ng <- length(grid)
  r <- .C(SX_pseudo_calibration, as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.double(risk), as.double(t),
          if (is.null(bandwidth)) NA_real_ else as.double(bandwidth), observed = double(n), pseudo = double(n), out = double(4),
          as.integer(ng), if (ng) as.double(grid) else double(1), grid_obs = double(max(ng, 1L)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc < 0L) .sx_rc(r$rc, "calibration")
  r
}
