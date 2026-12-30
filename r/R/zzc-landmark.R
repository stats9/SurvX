#' Landmark Aalen-Johansen estimates of the cumulative incidence
#'
#' @description
#' Dynamic prediction by landmarking: for each landmark time \eqn{s}, the cumulative incidence of each cause
#' \emph{given that the subject is still under observation and event-free at \eqn{s}}, as a function of the time since
#' \eqn{s}. The estimate is the Aalen-Johansen estimator of the subjects still under observation and event-free at
#' \eqn{s}, with time measured from \eqn{s} (van Houwelingen 2007; Putter and Spitoni 2018). With competing risks and no
#' intermediate state this is the landmark Aalen-Johansen estimator (LMAJ) of the transition probabilities from the
#' initial state.
#'
#' \strong{Use it when} the question is "what is the risk from now on, for patients who have survived event-free to
#' time \eqn{s}", for example the 5-year risk of relapse among patients without relapse at 1 year.
#'
#' \strong{Use something else when} the risk from time zero is wanted (\code{\link{aj}}, or a regression model such as
#' \code{\link{fg}}); with covariates use \code{model = "fg"}, \code{"csc"} or \code{"binom"} of this function rather than a
#' hand-made landmark data set, so that the censoring and the clustered variance are handled.
#'
#' With \code{model = "fg"} the landmark data sets are stacked (delayed entry at each landmark, censoring at the
#' horizon) and one Fine-Gray model is fitted to them (landmark supermodel; Liu et al. 2019). The covariates are the values
#' in \code{data} (time-fixed) or, with \code{id} and \code{rtime}, the last values measured up to each landmark; the variance is clustered on the subject.
#' @param formula \code{Event(time, status) ~ 1} or \code{Event(time, status) ~ group}, as in \code{\link{aj}}. Delayed
#'   entry (\code{Event(time, status, entry = )}) is supported: a subject is at risk at a landmark \eqn{s} when \code{entry <= s < time}.
#' @param data a data frame. In the supermodels \code{.} in the formula stands for its columns, and the column names \code{.lm_time}, \code{.lm_status},
#'   \code{.lm_entry}, \code{.lm_id} and \code{.lm_s} are reserved for the stacked data.
#' @param landmarks one or more distinct landmark times (finite, non-negative), in the unit of \code{time}.
#' @param horizon optional length of the prediction window: follow-up is cut at \code{landmark + horizon} (later times
#'   become censored at the horizon). \code{NULL} (default): no cut.
#' @param level confidence level of the intervals (complementary log-log scale, as in \code{aj}).
#' @param variance \code{model = "aj"}: \code{"greenwood"} (default), \code{"aalen"} or \code{"ij"}, the form of the variance, as in \code{\link{aj}}.
#' @param model \code{"aj"} (default): the landmark Aalen-Johansen estimate. \code{"fg"}: the landmark supermodel, a Fine-Gray model on the stacked
#'   landmark data sets; \code{"csc"}: the same stacking with one cause-specific Cox model per cause (Efron ties, \code{ties = "breslow"} possible through \code{...}); \code{"binom"}: direct binomial regression (\code{\link{cifreg_binom}}) of the risk in the window \eqn{(s, s + \code{horizon}]} on the stacked data, with the time counted from the landmark (\code{horizon} is required). The right-hand side of \code{formula} gives the covariates.
#' @param cause \code{model = "fg"}: the cause of interest (default 1); \code{model = "csc"}: the cause predicted by default.
#' @param landmark_effect \code{model = "fg"}: \code{NULL} (default, covariate effects and baseline do not depend on the landmark) or a one-sided formula in
#'   \code{s}, the landmark time, such as \code{~ s} or \code{~ s + I(s^2)}; the right-hand side becomes \code{(covariates) * (landmark_effect)}, so the effects and the baseline vary
#'   with the landmark (Liu et al. 2019, eq. 3); \code{strata()} and \code{offset()} terms have no interaction with \code{s}.
#' @param id,rtime \code{model = "fg"}: for covariates measured over time, the names of the columns that identify the subject and give the time of each measurement in long-format \code{data} (one row per measurement, the outcome repeated in every row of a subject). The covariates at a landmark \eqn{s} are the last values measured at or before \eqn{s}; a subject with no measurement up to \eqn{s} is left out of that landmark. Both \code{NULL} (default): the covariates are the values in \code{data}, one row per subject.
#' @param ... \code{model = "fg"}: further arguments of \code{\link{fg}} (for example \code{variance}, default \code{"robust"}, \code{entry_weights}, \code{max_iter}) or, with \code{model = "csc"}, of \code{\link{csc}} (\code{ties}, \code{product_limit}), or, with \code{model = "binom"}, of \code{\link{cifreg_binom}} (\code{link}, \code{censoring}, \code{variance}, default \code{"analytic"}, \code{max_iter}, \code{tol}). \code{weights},
#'   \code{censoring_strata} and \code{cluster} (and \code{baseline}, \code{cause_offset}, \code{robust} with \code{model = "csc"}) cannot be given: the censoring distribution is estimated within each landmark and the variance is clustered on the subject.
#' @details
#' A landmark at which no subject is left, or after which no event happens, is an error that names the landmark. The
#' estimates at different landmarks use overlapping subjects, so no test compares them. The estimator conditions on being
#' event-free only; it does not use a covariate history. The selection of the subjects and the shift of the times are done
#' in the core.
#'
#' \code{model = "csc"}: \code{predict(fit, newdata, landmark, times, cause)} gives the risk in \code{(landmark, landmark + times]} of subjects event-free at the landmark computed from the cause-specific baseline hazards, \eqn{\sum_{s < v \le s + u} S(v- \mid s)\, d\Lambda_k(v \mid x)}, with \eqn{S(\cdot \mid s)} the all-cause survival from the landmark on.
#' \code{model = "binom"}: \code{predict(fit, newdata, landmark)} gives the modelled risk in \code{(landmark, landmark + horizon]}, the inverse link of the linear predictor with the landmark time entering the landmark terms. The censoring distribution is estimated within each landmark and the variance sums the influence terms (censoring model included) over the rows of a subject: an extension of the estimating equation of Scheike, Zhang and Gerds (2008), decision of 2026-12-01.
#' \code{model = "fg"}: \code{predict(fit, newdata, landmark, times)} gives the risk in \code{(landmark, landmark + times]} of subjects event-free at the landmark,
#' \eqn{1 - \exp[-\exp(\eta) \{\Lambda_0(s + u) - \Lambda_0(s-)\}]} (Liu et al. 2019, eq. 4), with \code{newdata} holding the covariate values at the landmark. Subjects
#' at risk at several landmarks appear several times in the stacked data; this is why the variance is clustered. The estimator is that of \code{fg()} with
#' delayed entry; the censoring weights within each landmark and the clustered variance on stacked data are an extension of the published method (decision of 2026-12-01).
#' Plots and \code{cif_data()} of the fit are not defined (the baseline is on the original time scale).
#' @section Interpreting the result:
#' \itemize{
#'   \item \code{model = "aj"}: the row at landmark \eqn{s} and time \eqn{u} is the probability that a subject who is
#'     event-free and under observation at \eqn{s} has had the cause by \eqn{s + u}. A risk that falls with \eqn{s} means that
#'     surviving event-free lowers the remaining risk.
#'   \item \code{model = "fg"}: the coefficients are subdistribution log hazard ratios for the window after a landmark; with
#'     \code{landmark_effect} the effect at landmark \eqn{s} is \eqn{\beta + \gamma s} (read it from \code{predict()} at the
#'     landmarks of interest rather than from the raw coefficients).
#'   \item \code{model = "binom"}: the coefficients are log odds ratios (logit link) of the risk in the window
#'     \eqn{(s, s + \code{horizon}]}.
#' }
#' A sentence for a report: \emph{"Among patients relapse-free at 1 year, the 3-year risk of relapse was 18\% (95\% CI 13 to
#' 24\%), against 27\% (22 to 32\%) from diagnosis (landmark Aalen-Johansen estimator)."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Independent censoring and entry}{as for \code{\link{aj}}, within each landmark data set.}
#'   \item{Stable effects over the window}{the supermodels assume one effect over the window \eqn{(s, s + \code{horizon}]};
#'     a short horizon makes this more plausible (van Houwelingen 2007).}
#'   \item{Covariates known at the landmark}{with \code{id} and \code{rtime} only values measured up to \eqn{s} are used; a
#'     value measured later must not enter the prediction at \eqn{s}.}
#'   \item{No comparison between landmarks}{the landmark data sets share subjects, so the curves of different landmarks are
#'     not independent and are not tested against each other.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{landmark s: no subject is under observation and event-free at this time}}{the landmark is after the end of
#'     follow-up; choose earlier landmarks.}
#'   \item{\code{landmark s: no event happens after this time}}{no information on the risk after \eqn{s} (within the horizon, when one is given).}
#'   \item{\code{landmarks: the times must be distinct}, \code{horizon: give a single positive, finite time or NULL}}{check the
#'     arguments.}
#'   \item{\code{cause, landmark_effect, id, rtime and further arguments belong to model = ...}}{these arguments are for the
#'     supermodels; with \code{model = "aj"} leave them out.}
#'   \item{\code{landmark_effect must contain the landmark time `s`}}{write it as \code{~ s} or \code{~ s + I(s^2)}; rename a
#'     column of \code{data} called \code{s}.}
#'   \item{\code{the outcome (time, status, entry) must be the same in every record of a subject}}{long data with \code{id}:
#'     the outcome is repeated on every row of a subject.}
#' }
#' @section Works with:
#' \describe{
#'   \item{\code{model = "aj"}}{\code{print}, \code{summary}, \code{predict(fit, times)}, \code{as.data.frame}, \code{plot};
#'     \code{\link{sx_references}(fit)}. Regression generics (\code{coef}, \code{vcov}, ...) and the prediction measures stop
#'     with a message: the result is a set of curves, not a model.}
#'   \item{\code{model = "fg"}, \code{"csc"}, \code{"binom"}}{the methods of \code{\link{fg}}, \code{\link{csc}} and
#'     \code{\link{cifreg_binom}} (\code{coef}, \code{vcov}, \code{confint}, \code{\link{estimates}}, \code{summary}), with
#'     \code{predict(fit, newdata, landmark, times)} for the risk in the window. \code{plot}, \code{\link{cif_data}} and
#'     \code{\link{cif_plot}} are not defined for these fits.}
#'   \item{Refused, with a message}{\code{\link{compare_models}}, \code{\link{adjusted_risk}} and
#'     \code{\link{time_effects}} need a risk or effect from the start of follow-up, which a landmark model does not give. A
#'     supermodel is evaluated with \code{\link{assess}(fit, time = , status = , data = , landmark = )}.}
#' }
#' @section Validation:
#' Curves against \code{survival::survfit} and \code{mstate} to \eqn{6 \times 10^{-16}}; Greenwood standard errors equal
#' \code{survfit} (no entry) and \code{mstate} (with and without entry) to \eqn{1.5 \times 10^{-15}}; \code{"ij"} equals
#' \code{survfit} with delayed entry to \eqn{3 \times 10^{-17}}. The Fine-Gray supermodel
#' equals the route of Liu et al. (2019) with \code{survival::finegray} per landmark and one clustered \code{coxph}: coefficients
#' to \eqn{2 \times 10^{-14}} (section 9).
#' @return Depends on \code{model}:
#' \describe{
#'   \item{\code{"aj"}}{an S7 object of class \code{LandmarkFit} with the slots \code{landmarks}, \code{horizon}, \code{fits} (one
#'     \code{\link{aj}} object per landmark, times counted from the landmark), \code{K} and \code{level}. It has
#'     \code{print}, \code{summary}, \code{predict}, \code{as.data.frame} and \code{plot} methods.}
#'   \item{\code{"fg"}}{an object of class \code{LandmarkSuperFit}, a \code{\link{fg}} fit (all regression methods) with the
#'     slots \code{landmarks}, \code{horizon}, \code{effect_text}, \code{n_subjects}, \code{n_stacked},
#'     \code{stacked_per_landmark} and a \code{predict} method with the arguments \code{newdata}, \code{landmark}, \code{times}.}
#'   \item{\code{"csc"}}{an object of class \code{LandmarkSuperCSCFit}, a \code{\link{csc}} fit with the same extra slots plus
#'     \code{cause_interest}.}
#'   \item{\code{"binom"}}{an object of class \code{LandmarkSuperBinFit}, a \code{\link{cifreg_binom}} fit (\code{horizon} is the
#'     window) with the slots \code{landmarks}, \code{effect_text}, \code{n_subjects}, \code{n_stacked},
#'     \code{stacked_per_landmark}; \code{predict(fit, newdata, landmark, type)} gives the risk in the window.}
#' }
#' @references
#' van Houwelingen HC (2007). Dynamic prediction by landmarking in event history analysis. Scandinavian Journal of
#'   Statistics 34:70-85.
#'
#' Putter H, Spitoni C (2018). Non-parametric estimation of transition probabilities in non-Markov multi-state models:
#'   the landmark Aalen-Johansen estimator. Statistical Methods in Medical Research 27:2081-2092.
#'
#' Liu Y, Tang L, Costantino JP, Chang C-CH (2019). Landmark proportional subdistribution hazards models for dynamic prediction of cumulative incidence
#'   functions. arXiv:1904.09002 (preprint).
#'
#' Geskus RB (2011). Cause-specific cumulative incidence estimation and the Fine and Gray model under both left truncation and right censoring.
#'   Biometrics 67:39-49.
#'
#' All references: \code{sx_references("landmark")}.
#' @seealso \code{\link{aj}}, \code{\link{cifreg_binom}}, \code{\link{fg}}, \code{\link{csc}}
#' @examples
#' d <- data.frame(time = c(2, 3, 5, 6, 8, 9, 12, 14), status = c(1, 2, 1, 0, 2, 1, 0, 1))
#' lm1 <- landmark(Event(time, status) ~ 1, d, landmarks = c(0, 4), horizon = 8)
#' lm1
#' predict(lm1, times = c(2, 4))
#'
#' ## landmark supermodel: Fine-Gray model on stacked landmark data
#' set.seed(1)
#' n <- 300
#' d2 <- data.frame(x = rnorm(n))
#' t1 <- rexp(n, 0.15 * exp(0.5 * d2$x)); t2 <- rexp(n, 0.08); cs <- runif(n, 1, 8)
#' d2$time <- pmin(t1, t2, cs); d2$status <- ifelse(d2$time == cs, 0L, ifelse(d2$time == t1, 1L, 2L))
#' fit <- landmark(Event(time, status) ~ x, d2, landmarks = c(0.5, 1, 2), horizon = 3, model = "fg")
#' fit
#' predict(fit, data.frame(x = c(-1, 1)), landmark = 1, times = c(1, 2, 3))
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
landmark <- function(formula, data, landmarks, horizon = NULL, level = 0.95, variance = c("greenwood", "aalen", "ij"),
                     model = c("aj", "fg", "csc", "binom"), cause = 1L, landmark_effect = NULL, id = NULL, rtime = NULL, ...) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  model <- match.arg(model)
  if (model == "aj" && (!missing(cause) || !is.null(landmark_effect) || !is.null(id) || !is.null(rtime) || length(list(...))))
    stop("cause, landmark_effect, id, rtime and further arguments belong to model = \"fg\", \"csc\" or \"binom\"", call. = FALSE)
  dots <- list(...)
  if (model != "aj" && !missing(variance)) {
    if (!is.character(variance) || length(variance) != 1L || variance %in% c("greenwood", "aalen", "ij"))
      stop("variance = \"greenwood\", \"aalen\" and \"ij\" belong to model = \"aj\"; the other models take the variance of fg() (\"robust\", \"analytic\", \"bootstrap\", \"model\"), csc() or cifreg_binom() (\"analytic\", \"robust\")", call. = FALSE)
    if (model == "csc") stop("variance does not apply to model = \"csc\": the variance of the cause-specific Cox models is the robust variance of the stacked data", call. = FALSE)
    dots$variance <- variance
  }
  variance <- if (model == "aj") match.arg(variance) else NULL
  if (!is.numeric(landmarks) || length(landmarks) < 1L || anyNA(landmarks) || any(!is.finite(landmarks)) || any(landmarks < 0))
    stop("landmarks: give one or more finite, non-negative times", call. = FALSE)
  if (anyDuplicated(landmarks)) stop("landmarks: the times must be distinct", call. = FALSE)
  if (!is.null(horizon) && (!is.numeric(horizon) || length(horizon) != 1L || is.na(horizon) || !is.finite(horizon) || horizon <= 0))
    stop("horizon: give a single positive, finite time or NULL", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level: a number between 0 and 1", call. = FALSE)
  if (model != "aj") return(.landmark_super(formula, data, sort(as.double(landmarks)), horizon, as.integer(cause), landmark_effect, id, rtime, cl, dots, model))
  f <- .sx_groups(formula, data, what = "landmark()", entry_ok = TRUE)
  K <- max(f$status)
  if (K < 1L) stop("no events", call. = FALSE)
  landmarks <- sort(as.double(landmarks))
  n <- length(f$time)
  fits <- list()
  nms <- vapply(landmarks, format, "")
  if (anyDuplicated(nms)) nms <- vapply(landmarks, format, "", digits = 17L)     # landmarks that differ only in later digits
  for (i in seq_along(landmarks)) {
    s <- landmarks[i]
    r <- .C(SX_landmark_select, as.integer(n), as.integer(!is.null(f$entry)), if (is.null(f$entry)) double(1) else f$entry, f$time, f$status, as.double(s), as.double(if (is.null(horizon)) 0 else horizon),
            idx = integer(n), ot = double(n), os = integer(n), m = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "landmark")
    k <- seq_len(r$m)
    if (r$m == 0L) stop("landmark ", format(s), ": no subject is under observation and event-free at this time", call. = FALSE)
    fs <- list(time = r$ot[k], status = r$os[k], group = droplevels(f$group[r$idx[k] + 1L]), entry = NULL)
    if (max(fs$status) < 1L) stop("landmark ", format(s), ": no event happens after this time", if (!is.null(horizon)) paste0(" and within the horizon ", format(horizon)), call. = FALSE)
    fits[[nms[i]]] <- .aj_build(fs, level, cl, K = K, variance = variance)
  }
  LandmarkFit(model_call = cl, settings = .sx_settings(), landmarks = landmarks, horizon = if (is.null(horizon)) NULL else as.double(horizon),
              fits = fits, K = as.integer(K), level = level)
}

.landmark_label <- function(x) {
  paste0("Landmark Aalen-Johansen estimate of the cumulative incidence given event-free at the landmark",
         if (!is.null(x@horizon)) paste0(" (window ", format(x@horizon), ")") else "")
}

S7::method(print, LandmarkFit) <- function(x, ...) {
  out <- .landmark_label(x)
  for (nm in names(x@fits)) {
    cn <- x@fits[[nm]]@counts
    if (nrow(cn) == 1L) cn <- cn[-1L]
    names(cn) <- sub("^cause\\.", "cause ", names(cn))
    out <- c(out, "", paste0("Landmark ", nm, ": subjects at risk and events after it"), .table_lines(cn))
  }
  out <- c(out, "", "Use summary(x, times = ...) or predict(x, times = ...) for the cumulative incidence at times since the landmark.",
           "", .method_lines(.method_keys(x)))
  cat(out, sep = "\n")
  invisible(x)
}

S7::method(summary, LandmarkFit) <- function(object, times = NULL, ...) {
  tabs <- list(); text <- .landmark_label(object)
  for (nm in names(object@fits)) {
    sm <- summary(object@fits[[nm]], times = times)
    tabs[[nm]] <- sm@tables
    text <- c(text, "", paste0("Landmark ", nm), sm@text[-1L])
  }
  FitSummary(model_call = object@model_call, coefficients = NULL, tables = tabs, text = text)
}

.landmark_stack <- function(x, fun) {
  do.call(rbind, lapply(seq_along(x@fits), function(i) {
    cbind(landmark = x@landmarks[i], fun(x@fits[[i]]), row.names = NULL)
  }))
}
S7::method(predict, LandmarkFit) <- function(object, times = NULL, ...) {
  .sx_check_args()
  .sx_predict_args(list(...), "landmark()", NULL)
  .landmark_stack(object, function(f) predict(f, times = times))
}
S7::method(as.data.frame, LandmarkFit) <- function(x, ...) .landmark_stack(x, function(f) as.data.frame(f))

S7::method(plot, LandmarkFit) <- function(x, which = NULL, title = .sx_auto, xlab = .sx_auto, ...) {
  .sx_check_args()
  .sx_warn_converged(list(x = x), environment())
  nms <- names(x@fits)
  if (!is.null(which)) {
    if (!is.numeric(which) || !length(which) || any(!(which %in% x@landmarks)))
      stop("which: landmark times of the fit (", paste(nms, collapse = ", "), ")", call. = FALSE)
    nms <- nms[match(which, x@landmarks)]
  }
  for (nm in nms) cif_plot(x@fits[[nm]], title = if (inherits(title, "sx_auto")) paste("Landmark", nm) else title,
                           xlab = if (inherits(xlab, "sx_auto")) "Time since landmark" else xlab, ...)
  invisible(x)
}
