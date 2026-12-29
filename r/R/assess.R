# Further measures of prediction performance (C++ core: survcore/assess.hpp): standard errors and
# paired differences of the Brier score and AUC, observed/expected ratio, smooth calibration (ICI,
# E50, E90), concordance index, decision curves, and likelihood-ratio tests of nested models.

.assess_cols <- c("brier", "brier_null", "ipa", "auc", "calib_error", "brier_se", "auc_se", "oe", "oe_lower", "oe_upper",
                  "ici", "e50", "e90", "brier_diff", "brier_diff_se", "brier_diff_p", "auc_diff", "auc_diff_se", "auc_diff_p",
                  "brier_lower", "brier_upper", "auc_lower", "auc_upper")

# all measures of M models at the times; risks: list of n x nt matrices (NULL for a model without
# predictions). Returns a [measure, time, model] array and the reference model (lowest Brier score)
# of every time (1-based, NA if none).
.sx_assess <- function(time, status, risks, times, cause, groups = 10L, level = 0.95, W = NULL, mask = 7L, cw = NULL, cl = NULL, cens = NULL) {
  n <- length(time); nt <- length(times); M <- length(risks)
  rk <- unlist(lapply(risks, function(r) if (is.null(r)) rep(NA_real_, n * nt) else as.double(matrix(r, n, nt))), use.names = FALSE)
  r <- .C(SX_assess, as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.integer(nt), as.double(times),
          as.integer(M), rk, as.integer(groups), as.double(.sx_qnorm(.sx_upper_prob(level))),
          out = double(length(.assess_cols) * nt * M), ref = integer(nt), as.integer(!is.null(W)), if (is.null(W)) double(1) else as.double(W), as.integer(mask),
          as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw), as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), as.integer(if (is.null(cens)) 0L else cens$type), as.integer(if (is.null(cens$X)) 0L else ncol(cens$X)), if (is.null(cens$X)) double(1) else .rm(cens$X), as.integer(!is.null(cens$strata)), if (is.null(cens$strata)) integer(1) else as.integer(cens$strata), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "prediction measures")
  a <- array(r$out, c(length(.assess_cols), nt, M))
  a[is.nan(a)] <- NA_real_
  dimnames(a) <- list(.assess_cols, NULL, NULL)
  list(a = a, ref = ifelse(r$ref >= 0L, r$ref + 1L, NA_integer_))
}

# integrated Brier score over the horizons (Graf et al. 1999); risks: list of n x nt matrices. Returns a data frame, one row per source
.sx_assess_integrated <- function(time, status, risks, times, cause, level = 0.95, W = NULL, cw = NULL, cl = NULL, cens = NULL) {
  n <- length(time); nt <- length(times); M <- length(risks)
  rk <- unlist(lapply(risks, function(r) as.double(matrix(r, n, nt))), use.names = FALSE)
  r <- .C(SX_assess_integrated, as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.integer(nt), as.double(times),
          as.integer(M), rk, as.double(.sx_qnorm(.sx_upper_prob(level))), out = double(9L * M), ref = integer(1L),
          as.integer(!is.null(W)), if (is.null(W)) double(1) else as.double(W), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw), as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), as.integer(if (is.null(cens)) 0L else cens$type), as.integer(if (is.null(cens$X)) 0L else ncol(cens$X)), if (is.null(cens$X)) double(1) else .rm(cens$X), as.integer(!is.null(cens$strata)), if (is.null(cens$strata)) integer(1) else as.integer(cens$strata), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "integrated Brier score")
  a <- matrix(r$out, 9L, M); a[is.nan(a)] <- NA_real_
  list(a = a, ref = if (r$ref >= 0L) r$ref + 1L else NA_integer_)
}

# D and R2_D of a prognostic index (core sc_dstat): c(D, se, lower, upper, R2_D, R2 lower, R2 upper); Efron ties
.sx_dstat <- function(time, status, pi, level = 0.95) {
  r <- .C(SX_dstat, as.integer(length(time)), as.double(time), as.integer(status), as.double(pi), 1L, as.double(level), out = double(9L), rc = integer(1L), PACKAGE = "SurvX")
  if (r$rc == -4L) stop("D needs at least two events", call. = FALSE)
  if (r$rc == -3L) stop("D: the Cox model of the normal scores did not converge", call. = FALSE)
  .sx_rc(r$rc, "D and R2_D")
  r$out[1:7]
}

# time-dependent ROC curve at t (the routine of roc_curve()): data frame threshold, sensitivity, specificity, or NULL without a case or a control
.sx_roc <- function(time, status, pred, t, cause, w = NULL, cw = NULL) {
  r <- .roc_cd(time, status, cause, pred, 1L, t, 0L, 0, 0L, w, cw, NULL, NULL)
  if (r$m < 1L) return(NULL)
  k <- seq_len(r$m)
  data.frame(threshold = r$thr[k], sensitivity = r$sens[k], specificity = r$spec[k])
}

# calibration slope at one time: the coefficient of the complementary log-log of the predicted risk in a Fine-Gray model (a Cox model
# without competing events) for the outcome; 1 = the predictions are on the right scale. c(slope, se, lower, upper), NA when the model cannot be fitted
.assess_slope <- function(time, status, pred, cause, z, w = NULL, cl = NULL) {
  n <- length(time); na <- rep(NA_real_, 4L)
  r <- .sx_ew("pmin", .sx_ew("pmax", pred, rep(1e-10, n)), rep(1 - 1e-10, n))
  lp <- .sx_ew("log", .sx_ew("neglog", .sx_ew("complement", r)))
  if (.sx_reduce("min", lp) == .sx_reduce("max", lp)) return(na)
  df <- data.frame(time = time, status = status, lp = lp)
  if (!is.null(cl)) df$.cl <- cl
  fm <- if (is.null(cl)) Event(time, status) ~ lp else Event(time, status) ~ lp + cluster(.cl)
  f <- tryCatch(suppressWarnings(if (is.null(w)) fg(fm, data = df, cause = cause) else fg(fm, data = df, cause = cause, weights = w)), error = function(e) NULL)
  if (is.null(f)) return(na)
  b <- unname(stats::coef(f)[1L]); se <- .sx_ew("sqrt", unname(stats::vcov(f)[1L, 1L]))
  c(b, se, .sx_ew("sub", b, .sx_ew("mul", z, se)), .sx_ew("add", b, .sx_ew("mul", z, se)))
}

# the measures added by .sx_assess to the four of the first versions of the comparison tables
.assess_new <- c("brier_se", "brier_lower", "brier_upper", "auc_se", "auc_lower", "auc_upper", "oe", "oe_lower", "oe_upper",
                 "ici", "e50", "e90",
                 "brier_diff", "brier_diff_se", "brier_diff_p", "auc_diff", "auc_diff_se", "auc_diff_p")

# comparison table (one row per model and time) from the apparent and cross-validated predictions
.assess_table <- function(names_m, time, status, times, cause, app, cv, groups = 10L, cl = NULL, cens = NULL,
                          measures = c("brier", "auc", "calibration")) {
  M <- length(names_m); nt <- length(times)
  # the Brier score is always made (it names the reference of the differences); calibration only when asked for
  mask <- 1L + 2L * ("auc" %in% measures) + 4L * ("calibration" %in% measures)
  A <- .sx_assess(time, status, app, times, cause, groups, mask = mask, cl = cl, cens = cens)
  C <- if (!is.null(cv)) .sx_assess(time, status, cv, times, cause, groups, mask = mask, cl = cl, cens = cens) else NULL
  na <- rep(NA_real_, nt)
  rows <- vector("list", M)
  for (m in seq_len(M)) {
    g <- function(X, nm) if (is.null(X)) na else X$a[nm, , m]
    cols <- list(model = rep(names_m[m], nt), time = times,
                 brier = g(A, "brier"), brier_cv = g(C, "brier"), ipa = g(A, "ipa"), ipa_cv = g(C, "ipa"),
                 auc = g(A, "auc"), auc_cv = g(C, "auc"), calib_error = g(A, "calib_error"), calib_error_cv = g(C, "calib_error"))
    for (nm in .assess_new) { cols[[nm]] <- g(A, nm); cols[[paste0(nm, "_cv")]] <- g(C, nm) }
    cols$reference <- ifelse(is.na(A$ref), NA_character_, names_m[A$ref])
    cols$reference_cv <- if (is.null(C)) rep(NA_character_, nt) else ifelse(is.na(C$ref), NA_character_, names_m[C$ref])
    drop <- c(if (!"brier" %in% measures) "^(brier|ipa)", if (!"auc" %in% measures) "^auc",
              if (!"calibration" %in% measures) "^(calib_error|oe|ici|e50|e90)")
    if (length(drop)) cols <- cols[!grepl(paste(drop, collapse = "|"), names(cols))]
    rows[[m]] <- .df(cols)
  }
  do.call(rbind, rows)
}

#' Concordance index
#'
#' @description
#' Harrell's concordance index C of a risk score and Uno's version with inverse probability of
#' censoring weights; with competing risks, the C index of one cause of Wolbers et al. (2009) and its
#' weighted version (Wolbers et al. 2014). One function adapts to both kinds of data: without
#' competing events the competing-risks versions are exactly Harrell's and Uno's. Standard errors
#' from the infinitesimal jackknife.
#'
#' \strong{Use it} to describe how well a score ranks subjects by the time to the event over the
#' whole follow-up. \strong{Do not use it} to compare models that predict the risk by a fixed time
#' \eqn{t}: the C index is not a proper measure for \eqn{t}-year risks (Blanche, Kattan and Gerds
#' 2019), so a wrong model can have a higher C. For that use the AUC at \eqn{t} and the Brier score
#' (\code{\link{auc_t}}, \code{\link{brier_score}}, \code{\link{compare_models}}), which is why the
#' comparison tables of the package do not report C.
#'
#' \strong{Use it when} one number is wanted for how well a risk score that does not change with time orders the subjects
#' by the time of their event, over the whole follow-up, with right censoring and possibly competing risks.
#'
#' \strong{Use something else when} the predicted risks of an event by a given time are evaluated (\code{\link{auc_t}},
#' \code{\link{brier_score}}, \code{\link{assess}}): the C index of such risks is not proper (Blanche et al. 2019). To compare
#' models out of sample use \code{\link{compare_models}}.
#' @param object a fitted model of the package, or a numeric risk score (higher = earlier event),
#'   one per subject of \code{time} and \code{status}.
#' @param time,status follow-up time and status (0 = censored, 1..K = cause) when \code{object} is a
#'   score: finite times from 0 and whole numbers, without missing values. Not given with a fitted model, which is evaluated on the
#'   outcome of its own data or of \code{newdata}.
#' @param newdata for a fitted model (a numeric score takes none): data on which to compute C (default: the data of the fit;
#'   must contain the outcome variables).
#' @param cause cause of interest.
#' @param method \code{"harrell"} (all comparable pairs have weight 1) or \code{"uno"} (inverse
#'   probability of censoring weights, \eqn{\hat G} the Kaplan-Meier estimate of the censoring
#'   distribution: \eqn{1/\hat G(T_i-)^2} for a pair whose control is still event-free at the case's
#'   time \eqn{T_i}, and \eqn{1/\{\hat G(T_i-)\hat G(T_j-)\}} for a control that failed from a
#'   competing cause at \eqn{T_j \le T_i}).
#' @param tied_censoring subject censored at the time \eqn{T_i} of a case: \code{"control"} (default) compares it with the
#'  case (it was event-free at \eqn{T_i}; with \code{method = "uno"} the pair weight is \eqn{1/\hat G(T_i-)^2}), as
#'  \code{survival::concordance}; \code{"exclude"} leaves the pair out, as the estimators of Wolbers et al. (2014),
#'  eqs. (3.2) and (3.4), with \eqn{A_{ij} = I(T_i < T_j)} (with \code{method = "uno"} the weight is
#'  \eqn{1/\{\hat G(T_i-)\hat G(T_i)\}}). The two agree when no censoring time equals an event time of the cause.
#' @param tau (positive; \code{Inf}: all) only events at times \eqn{\le} \code{tau} define comparable pairs (Uno et al. 2011
#'   recommend a \code{tau} where follow-up is still adequate).
#' @param times (a numeric score takes none) for a model without a linear predictor for the cause (Fine-Gray, cause-specific,
#'   direct, parametric and cure models), the risk score is the predicted risk at this one time;
#'   default: the median follow-up time, or the time of the fit for \code{\link{cifreg_binom}} and \code{\link{pseudo_glm}} at one
#'   time. A Cox model uses its linear predictor.
#' @param level confidence level.
#' @param weights case weights, one per subject (a vector, or a column of \code{newdata}): the pair weight is multiplied by the weights of both subjects, as in the data set in which each subject is repeated \code{weights[i]} times; the censoring distribution is estimated with the weights.
#' @param cluster clusters of dependent subjects (a vector, or a column of \code{newdata}): the standard error then sums the jackknife influences within clusters.
#'   Rows of \code{newdata} with a missing value in a variable of the model are left out, with their weights and clusters.
#' @param x the result of \code{cindex()}.
#' @param digits number of decimals printed.
#' @param ... not used.
#' @details
#' A pair \eqn{(i, j)} is comparable when \eqn{i} has the event of interest at \eqn{T_i \le \tau}
#' and \eqn{j} is known to be event-free at \eqn{T_i}: \eqn{T_j > T_i}, or \eqn{T_j = T_i} with
#' \eqn{j} censored, or (competing risks) \eqn{j} failed from another cause at any time. Events of
#' interest at the same time are not compared. The pair is concordant when \eqn{i} has the higher
#' score; tied scores count 1/2. \eqn{C} is the weighted share of concordant pairs.
#'
#' The standard error is \eqn{(\sum_u d_u^2)^{1/2}} with \eqn{d_u = (N_u - C D_u)/D}, where
#' \eqn{N_u} and \eqn{D_u} are the weighted concordance and the weight of the comparable pairs that
#' contain subject \eqn{u} and \eqn{D} the total weight: the infinitesimal jackknife of
#' \code{survival::concordance}. With Uno's weights the estimation of \eqn{\hat G} is ignored, as
#' there. The computation sorts the subjects once and uses binary indexed trees, so it takes
#' \eqn{O(n \log n)} time.
#'
#' The summaries of Cox, cause-specific Cox and parametric survival models show Harrell's C of the
#' fitted model on its own data (for cause-specific models, of each cause with the other causes as
#' censored).
#' @section Interpreting the result:
#' 0.5 is no better than chance, 1 is perfect ranking; 0.6 to 0.75 is common for clinical scores.
#' Harrell's C depends on the censoring distribution when the score is not perfectly
#' proportional; Uno's version removes that dependence up to \code{tau}.
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{give time and status with a numeric score}}{a numeric score carries no outcome.}
#'   \item{\code{cindex() needs a regression model ...}}{a curve or table was passed instead of a model.}
#'   \item{\code{give newdata (the data of the fit could not be found)}}{the data used for the fit no longer exists under its
#'     name; pass it as \code{newdata}.}
#'   \item{\code{the score is missing or infinite for ... subjects}}{no subject is left out silently: remove them first.
#'     For a model, a covariate far outside the data or a separated effect can give an infinite score.}
#'   \item{\code{time and status belong to a numeric score}}{with a fitted model give \code{newdata} instead.}
#'   \item{\code{times must be one time}}{the score of a model without a linear predictor is its risk at one time.}
#'   \item{\code{concordance} is \code{NA} with 0 pairs}{no pair is comparable: no event of the cause, or \code{tau} lies
#'     before the first event.}
#' }
#' A value below 0.5 usually means that the score is oriented the wrong way: a higher score must mean an earlier event.
#' @section Works with:
#' Fitted models of the package (\code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}}, \code{\link{directcif}},
#' \code{\link{parsurv}}, \code{\link{cure}}) or any numeric score. The result has \code{print()}, \code{summary()},
#' \code{as.data.frame()} (one row), \code{nobs()} and \code{\link{sx_references}}; it is not a model and has no \code{plot()} or \code{predict()}. \code{\link{assess}} with
#' \code{measures = "cindex"} reports the same index next to the other measures; for risks at a time use \code{\link{auc_t}}.
#' @section Validation:
#' Harrell's C and its standard error equal \code{survival::concordance(..., reverse = TRUE)} and,
#' with \code{method = "uno"}, \code{timewt = "n/G2"} with \code{ymax = tau} (validation suite,
#' \code{validation/r_reference/R/07_assess.R}); with competing risks Uno's version equals \code{pec::cindex} when no censoring time equals an event time; with such ties
#' \code{tied_censoring = "exclude"} gives eq. (3.4) of Wolbers et al. (2014), and \code{pec::cindex} uses a third convention (a control censored at
#' \eqn{T_i} is compared, with the weight of eq. 3.4); each of the three is reproduced by a direct computation over all pairs
#' (\code{validation/oracle_tests/test-cindex-competing.R}). The C++ code
#' is tested against a direct computation over all pairs.
#' Data of a model with delayed entry are refused, because the index follows every subject from time 0; evaluate from a later
#' time with \code{\link{assess}(landmark = , measures = "cindex")}.
#' A landmark supermodel is refused: it predicts from a landmark time (\code{\link{assess}(landmark = )}).
#' @return an object of class \code{SurvXConcordance}: a list with \code{concordance}, \code{se},
#'   \code{lower}, \code{upper}, \code{counts} (weighted numbers of concordant, discordant and tied
#'   pairs and the number of comparable pairs), \code{dfbeta}, \code{method}, \code{tau}, \code{cause},
#'   \code{level}, \code{tied_censoring}, \code{competing} (whether there are competing events) and
#'   \code{n}.
#' @references
#' Harrell FE, Califf RM, Pryor DB, Lee KL, Rosati RA (1982) Evaluating the yield of medical tests.
#'   JAMA 247:2543-2546.
#'
#' Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ (2011) On the C-statistics for evaluating overall
#'   adequacy of risk prediction procedures with censored survival data. Statistics in Medicine
#'   30:1105-1117.
#'
#' Wolbers M, Koller MT, Witteman JCM, Steyerberg EW (2009) Prognostic models with competing risks:
#'   methods and application to coronary risk prediction. Epidemiology 20:555-561.
#'
#' Wolbers M, Blanche P, Koller MT, Witteman JCM, Gerds TA (2014) Concordance for prognostic models
#'   with competing risks. Biostatistics 15:526-539.
#'
#' Blanche P, Kattan MW, Gerds TA (2019) The c-index is not proper for the evaluation of t-year
#'   predicted risks. Biostatistics 20:347-357.
#'
#' Therneau T, Atkinson E (2024) Concordance. Vignette of the survival package.
#'
#' All references: \code{sx_references("cindex")}.
#' @seealso \code{\link{auc_t}}, \code{\link{compare_models}}, \code{vignette("prediction", "SurvX")}.
#' @examples
#' set.seed(3)
#' n <- 300
#' d <- data.frame(x = rnorm(n))
#' t1 <- rexp(n, 0.3 * exp(0.8 * d$x)); t2 <- rexp(n, 0.2); cens <- runif(n, 0, 5)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' cindex(d$x, d$time, d$status)                  # Wolbers' C for cause 1
#' cindex(d$x, d$time, d$status, method = "uno", tau = 3)
#' cindex(fg(Event(time, status) ~ x, d), times = 2)
#' @export
cindex <- function(object, time = NULL, status = NULL, newdata = NULL, cause = 1L, method = c("harrell", "uno"),
                   tau = Inf, times = NULL, level = 0.95, weights = NULL, cluster = NULL,
                   tied_censoring = c("control", "exclude")) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data_frame(newdata, "newdata")
  method <- match.arg(method)
  tied_censoring <- match.arg(tied_censoring)
  if (is.numeric(object) && is.null(dim(object))) {
    score <- as.double(object)
    if (is.null(time) || is.null(status)) stop("cindex: give time and status with a numeric score", call. = FALSE)
    .sx_check_outcome("cindex", time, status)
    if (length(score) != length(time)) stop("cindex: the score has ", length(score), " values but time has ", length(time), "; give one value per subject", call. = FALSE)
    if (!is.null(newdata) || !is.null(times)) stop("cindex: newdata and times are used with a fitted model; a numeric score is already one value per subject, with time and status of the same subjects", call. = FALSE)
  } else {
    if (!is.null(times) && !all(times > 0)) stop("cindex: times must be positive", call. = FALSE)
    .sx_risk_forest(object, "cindex: ")
    if (!S7::S7_inherits(object) || is.null(tryCatch(object@time, error = function(e) NULL)) || is.null(tryCatch(object@status, error = function(e) NULL)))
      stop("cindex() takes a fitted model (cox, fg, csc, directcif, ...) or a numeric score with time and status; an object of class '",
           class(object)[1L], "' carries no outcome and no risk score for each subject (for predicted risks given as numbers use ",
           "assess(risk_input(matrix, times = ), time = , status = , data = ))", call. = FALSE)
    if (!is.null(time) || !is.null(status))
      stop("cindex: time and status belong to a numeric score; a fitted model is evaluated on the outcome of its own data, or on that of newdata", call. = FALSE)
    sc <- .cindex_score(object, newdata, cause, times)
    score <- sc$score; time <- sc$time; status <- sc$status
    # rows of newdata with a missing value in a variable of the model are left out: weights and clusters follow
    if (!is.null(sc$kept) && !all(sc$kept)) {
      if (length(weights) == length(sc$kept)) weights <- weights[sc$kept]
      if (length(cluster) == length(sc$kept)) cluster <- cluster[sc$kept]
      newdata <- newdata[sc$kept, , drop = FALSE]
    }
  }
  time <- as.double(time); status <- as.integer(status); n <- length(time)
  if (length(score) != n || length(status) != n) stop("cindex: score, time and status must have the same length", call. = FALSE)
  if (!all(is.finite(score)))
    stop("cindex: the score is missing or infinite for ", sum(!is.finite(score)), " of ", n, " subjects; remove them (from score, time and status) first", call. = FALSE)
  des <- .assess_design(weights, cluster, newdata, n, "cindex")
  cw <- des$w; cl <- des$cl
  r <- .C(SX_concordance, as.integer(n), time, status, as.integer(cause), score, as.double(tau), as.integer(method == "uno") + 2L * as.integer(tied_censoring == "exclude"),
          as.double(.sx_qnorm(.sx_upper_prob(level))), out = double(8), dfbeta = double(n), 0L, double(1), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw), as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), rc = integer(1), NAOK = TRUE,
          PACKAGE = "SurvX")
  .sx_rc(r$rc, "cindex")
  o <- r$out; o[is.nan(o)] <- NA_real_
  structure(list(concordance = o[1L], se = o[2L], lower = o[7L], upper = o[8L],
                 counts = c(concordant = o[3L], discordant = o[4L], tied = o[5L], pairs = o[6L]),
                 dfbeta = r$dfbeta, method = method, tau = tau, cause = as.integer(cause), level = level, tied_censoring = tied_censoring,
                 competing = any(status > 0L & status != cause), n = n),
            class = "SurvXConcordance")
}

# the measures of performance follow every subject from time 0: delayed entry is named, never silently left out
.sx_refuse_entry <- function(fn, entry) if (length(entry) && .sx_reduce("max", as.double(entry)) > 0)
  stop(fn, "(): the data have delayed entry, which these measures from time 0 cannot take into account; use assess(model, data = , landmark = s) ",
       "(measures = \"cindex\" for concordance) or roc_curve(definition = \"incident\")", call. = FALSE)

# the variables that a model reads from its data (outcome, covariates, strata, offsets), those present in nd
.sx_used_vars <- function(object, nd) {
  more <- c(.sx_slot(object, "strata_vars"), .sx_slot(object, "offset_terms"))
  if (S7::S7_inherits(object, BinRegJointFit)) more <- c(more, paste0("`", object@exposure, "`"), object@modifiers)
  used <- c(all.vars(stats::formula(object)), unlist(lapply(more[!is.na(more)], function(v) all.vars(str2lang(v)))))
  intersect(unique(used), names(nd))
}

# time and status of the subjects of nd by the left-hand side of the formula of the model. The covariates are not looked at: they may
# be constant in the evaluated subjects (validation in one centre, one sex), where only a prediction is needed and nothing is fitted
.sx_outcome <- function(fn, object, nd, entry_ok = FALSE) {
  fm <- stats::formula(object)
  .sx_refuse_interval(fn, object)
  fm[[3L]] <- 1
  f <- .sx_frame(fm, nd, entry_ok = TRUE, what = paste0(fn, "()"))
  if (!entry_ok) .sx_refuse_entry(fn, f$entry)
  list(time = f$time, status = f$status)
}
.sx_refuse_interval <- function(fn, object) {
  left <- stats::formula(object)[[2L]]
  if (is.call(left) && identical(sub("^.*:", "", deparse(left[[1L]])[1L]), "Interval"))
    stop(fn, "(): the model was fitted to interval-censored times; this measure needs exact or right-censored times, given as time and status ",
         "with the predicted risks as numbers", call. = FALSE)
}

# risk score of a fitted model: the linear predictor where the model has one for the cause (higher
# = earlier event), else the predicted risk of the cause at one time
.cindex_score <- function(object, newdata, cause, times) {
  if (!inherits(tryCatch(stats::formula(object), error = function(e) NULL), "formula"))
    stop("cindex() needs a regression model (cox, fg, csc, directcif, ...) or a numeric score with time and status; an object of class '",
         class(object)[1L], "' gives no risk score for each subject", call. = FALSE)
  if (S7::S7_inherits(object) && .sx_is_landmark_super(object)) .cv_refuse(object, cause)
  .sx_risk_forest(object, "cindex: ")
  .sx_refuse_interval("cindex", object)
  nd <- newdata; kept <- NULL
  if (is.null(nd)) { time <- object@time; status <- object@status; .sx_refuse_entry("cindex", tryCatch(object@entry, error = function(e) NULL)) }
  else {
    kept <- stats::complete.cases(nd[, .sx_used_vars(object, nd), drop = FALSE])
    if (!any(kept)) stop("cindex: every row of newdata has a missing value in a variable of the model", call. = FALSE)
    nd <- nd[kept, , drop = FALSE]
    f <- .sx_outcome("cindex", object, nd)
    time <- f$time; status <- f$status
  }
  if (S7::S7_inherits(object, CoxFit) && is.null(object@tt))
    return(list(score = as.double(stats::predict(object, newdata = nd, type = "lp")), time = time, status = status, kept = kept))
  # a model of one time has its score there; every other model at the median follow-up time (core)
  if (is.null(times) && S7::S7_inherits(object, BinRegFit)) times <- object@horizon
  if (is.null(times) && S7::S7_inherits(object, BinRegJointFit)) times <- object@times[length(object@times)]
  if (is.null(times) && S7::S7_inherits(object, PseudoGLMFit) && length(object@times) == 1L) times <- object@times
  if (is.null(times)) times <- .sx_quantile(time, 0.5)
  if (length(times) != 1L) stop("cindex: times must be one time", call. = FALSE)
  # a forest is evaluated on its own data by the out-of-bag risks: trees that have seen a subject rank it much too well
  d <- if (!is.null(nd)) nd else if (!S7::S7_inherits(object, SurvXForest)) .cindex_data(object)
  r <- .cv_predict(object, d, times, cause)
  list(score = as.double(r[, 1L]), time = time, status = status, kept = kept)
}

# the data of a fit (for predictions at the fitted subjects)
.cindex_data <- function(object) {
  cl <- object@model_call
  d <- tryCatch(eval(cl$data, envir = environment(stats::formula(object))), error = function(e) NULL)
  if (is.null(d)) stop("the data of the fit could not be found: give the data to evaluate on (newdata = of cindex(), data = of assess())", call. = FALSE)
  vars <- intersect(all.vars(stats::formula(object)), names(d))
  ok <- stats::complete.cases(d[, vars, drop = FALSE])
  structure(d[ok, , drop = FALSE], sx_left_out = sum(!ok))
}

#' @rdname cindex
#' @export
print.SurvXConcordance <- function(x, digits = 4L, ...) {
  lab <- if (x$method == "uno") "Uno's concordance index" else "Harrell's concordance index"
  if (x$competing) lab <- paste0(lab, " for cause ", x$cause, " with competing risks (Wolbers et al. ",
                                 if (x$method == "uno") "2014" else "2009", ")")
  cat(lab, if (is.finite(x$tau)) paste0(", events up to time ", format(x$tau)), "\n", sep = "")
  if (identical(x$tied_censoring, "exclude"))
    cat("  pairs with a control censored at the case's time are left out (Wolbers et al. 2014, eq. 3.4)\n")
  cat("  C = ", format(round(x$concordance, digits), nsmall = digits), " (se ", format(round(x$se, digits), nsmall = digits), "), ",
      format(100 * x$level), "% interval ", format(round(x$lower, digits), nsmall = digits), " to ",
      format(round(x$upper, digits), nsmall = digits), "\n", sep = "")
  cat("  ", format(x$counts[["pairs"]], big.mark = ","), " comparable pairs; n = ", x$n, "\n", sep = "")
  cat("  C ranks over the whole follow-up; to compare predicted risks at a time use auc_t() and brier_score().\n")
  invisible(x)
}

#' @rdname cindex
#' @export
summary.SurvXConcordance <- function(object, ...) { print(object); invisible(object) }

#' @rdname cindex
#' @export
as.data.frame.SurvXConcordance <- function(x, ...)
  data.frame(concordance = x$concordance, se = x$se, lower = x$lower, upper = x$upper, pairs = x$counts[["pairs"]], n = x$n, method = x$method, cause = x$cause)

nobs.SurvXConcordance <- function(object, ...) object$n

#' Decision curve analysis
#'
#' @description
#' Net benefit of deciding by predicted risks at a time horizon, against treating everybody or
#' nobody, over a range of risk thresholds (Vickers and Elkin 2006), with right censoring and
#' competing risks (Vickers et al. 2008).
#'
#' \strong{Use it when} the question is whether deciding by a model (treat, screen, refer) would do more good than harm at
#' one time horizon, at the thresholds that matter for the decision. Right censoring and competing risks are allowed; delayed
#' entry is not.
#'
#' \strong{Use something else when} the question is how accurate, discriminating or calibrated the risks are
#' (\code{\link{brier_score}}, \code{\link{assess}}), or which of several models predicts best out of sample
#' (\code{\link{compare_models}}). Net benefit does not measure the effect of the treatment itself.
#' @param risks a named list of predicted risks of the cause by \code{t} (numeric vectors, one per
#'   subject), or of fitted models of the package (their predictions for \code{data} at \code{t}).
#'   A single numeric vector or model is allowed. The names must differ; without names the sources are called "model 1", "model 2", ...
#' @param time,status follow-up time and status (0 = censored, 1..K = cause: whole numbers, one for each time); with fitted models and
#'   \code{data} they may be omitted (taken from the formula of the first model).
#' @param data data for the predictions of fitted models. When \code{time} and \code{status} are omitted, the rows with a missing value in a
#'   variable of any of the models are left out for every source, so that all are compared on the same subjects.
#' @param t the time horizon.
#' @param cause cause of interest.
#' @param thresholds risk thresholds \eqn{p} in \eqn{[0, 1)}; they are put in increasing order and repeated values are used once.
#' @param weights case weights, one per subject (a vector or a column of \code{data}): the Kaplan-Meier and Aalen-Johansen estimates and the share above each threshold are weighted.
#' @param x,object the result of \code{decision_curve()}.
#' @param ylim,col,lty,lwd graphical parameters (every model has a colour and a line type of its own when \code{col} and \code{lty} are not given); \code{ylim} defaults to a range from a
#'   little below 0 to the largest net benefit.
#' @param title,subtitle,xlab,ylab,caption the texts of the figure: the package text when not given, a string to replace it,
#'   \code{NULL} to remove it. The default caption explains how to read the curves. \code{main} is the earlier name of \code{title}.
#' @param main earlier name of \code{title}.
#' @param legend draw the legend (below the panel).
#' @param reference draw the \dQuote{treat all} and \dQuote{treat none} strategies.
#' @param ... further graphical parameters (\code{plot}); not used otherwise.
#' @details
#' Treating the subjects whose predicted risk is at least \eqn{p} has net benefit
#' \eqn{NB(p) = \pi_p F_p(t) - \pi_p \{1 - F_p(t)\} p/(1-p)}, with \eqn{\pi_p} the share of subjects
#' above the threshold and \eqn{F_p(t)} the Kaplan-Meier (Aalen-Johansen) risk of the cause by
#' \eqn{t} among them: true positives minus false positives per subject, the false ones weighted by
#' the odds of the threshold. Treating everybody has \eqn{F(t) - \{1 - F(t)\} p/(1-p)}, treating
#' nobody 0. When the follow-up of the few subjects above a high threshold ends before \eqn{t}, their estimate at the last time is used:
#' read the curve only where enough subjects are above the threshold.
#' @section Interpreting the result:
#' A model is useful at threshold \eqn{p} when its net benefit is above both "treat all" and
#' "treat none". A net benefit of 0.05 means the same as finding 5 more true cases per 100 subjects
#' with no false positives. Look only at the thresholds a decision maker would use.
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{give time and status, or fitted models with data}}{numeric risks carry no outcome; pass \code{time} and
#'     \code{status}.}
#'   \item{\code{the risks of ... must be probabilities in [0, 1], one per subject}}{a linear predictor or a percentage was
#'     passed, or the length differs from the number of subjects.}
#'   \item{\code{the names of risks must differ}}{two sources with one name could not be told apart in the table and the figure.}
#'   \item{\code{thresholds must be in [0, 1)}}{thresholds are probabilities; at 1 the weight \eqn{p/(1-p)} is infinite.}
#'   \item{\code{t must be one positive finite time}}{one horizon per call.}
#'   \item{\code{... is an object of class '...', which predicts no risk for each subject}}{a curve or table (for example the
#'     result of \code{\link{km}}) was passed instead of a regression model.}
#'   \item{Warning \code{t = ... is beyond the last observed time}}{no subject is followed that long; the curve has no meaning.}
#' }
#' @section Works with:
#' \code{risks} takes numeric vectors or fitted models of the package (\code{\link{cox}}, \code{\link{fg}},
#' \code{\link{csc}}, \code{\link{parsurv}}, \code{\link{directcif}} and others that predict a risk). The result has
#' \code{print()}, \code{summary()}, \code{plot()}, \code{ggplot2::autoplot()}, \code{as.data.frame()}, \code{nobs()} and \code{\link{sx_references}}. It is not
#' a model: \code{predict()} and \code{coef()} are not defined. The same curve is computed by \code{\link{assess}} with
#' \code{measures = "decision"}.
#' @section Validation:
#' Equals the definition computed with \code{survival::survfit} and \code{dcurves::dca} with a
#' \code{Surv} outcome and the same thresholds (validation suite, \code{validation/r_reference/R/07_assess.R}).
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return an object of class \code{DecisionCurve}: a list with \code{table} (columns
#'   \code{model}, \code{threshold}, \code{net_benefit}, including the rows of "treat all" and
#'   "treat none"), \code{t}, \code{cause} and \code{n}. Methods \code{print}, \code{plot} and
#'   \code{as.data.frame}.
#' @references
#' Vickers AJ, Elkin EB (2006) Decision curve analysis: a novel method for evaluating prediction
#'   models. Medical Decision Making 26:565-574.
#'
#' Vickers AJ, Cronin AM, Elkin EB, Gonen M (2008) Extensions to decision curve analysis, a novel
#'   method for evaluating diagnostic tests, prediction models and molecular markers. BMC Medical
#'   Informatics and Decision Making 8:53.
#'
#' All references: \code{sx_references("decision_curve")}.
#' @seealso \code{\link{brier_score}}, \code{\link{compare_models}}, \code{vignette("prediction", "SurvX")}.
#' @examples
#' set.seed(3)
#' n <- 400
#' d <- data.frame(x = rnorm(n))
#' t1 <- rexp(n, 0.3 * exp(0.8 * d$x)); t2 <- rexp(n, 0.2); cens <- runif(n, 0, 5)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' fit <- fg(Event(time, status) ~ x, d)
#' dc <- decision_curve(list("Fine-Gray" = fit), data = d, t = 2, thresholds = seq(0, 0.6, 0.02))
#' dc
#' plot(dc)
#' @export
decision_curve <- function(risks, time = NULL, status = NULL, data = NULL, t, cause = 1L,
                           thresholds = seq(0, 0.5, by = 0.01), weights = NULL) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data_frame(data)
  if (!length(risks)) stop("decision_curve: risks must be a model or numeric risks, or a named list of them", call. = FALSE)
  if (!is.list(risks) || (is.object(risks) && !is.data.frame(risks))) risks <- list(model = risks)   # one model, also one of another package
  if (is.null(names(risks)) || any(names(risks) == "")) names(risks) <- paste0("model ", seq_along(risks))
  if (anyDuplicated(names(risks))) stop("decision_curve: the names of risks must differ (", names(risks)[anyDuplicated(names(risks))], " occurs more than once)", call. = FALSE)
  if (any(names(risks) %in% c("treat all", "treat none"))) stop("decision_curve: \"treat all\" and \"treat none\" are the names of the two default strategies; give the model another name", call. = FALSE)
  if (length(t) != 1L || !is.finite(t) || t <= 0) stop("decision_curve: t must be one positive finite time", call. = FALSE)
  thresholds <- .risk_thresholds(thresholds, "decision_curve")
  for (k in seq_along(risks))
    if (!is.numeric(risks[[k]]) && !inherits(tryCatch(stats::formula(risks[[k]]), error = function(e) NULL), "formula"))
      stop("decision_curve: ", names(risks)[k], " is an object of class '", class(risks[[k]])[1L], "', which predicts no risk for each subject; ",
           "give a regression model (cox, fg, csc, directcif, ...) or a numeric vector of risks", call. = FALSE)
  for (r in risks) if (S7::S7_inherits(r) && .sx_is_landmark_super(r)) .cv_refuse(r, cause)
  if (is.null(time) != is.null(status)) stop("decision_curve: give both time and status, or neither (the outcome is then that of the models in data)", call. = FALSE)
  if (is.null(time)) {
    first <- Filter(function(r) !is.numeric(r), risks)
    if (!length(first) || is.null(data)) stop("decision_curve: give time and status, or fitted models with data", call. = FALSE)
    # the subjects with a missing value in a variable of any of the models are left out of all of them; vectors of the same length follow
    vars <- unique(unlist(lapply(first, .sx_used_vars, nd = data)))
    okc <- stats::complete.cases(data[, vars, drop = FALSE])
    if (!any(okc)) stop("decision_curve: every row of data has a missing value in a variable of the models", call. = FALSE)
    if (!is.null(weights) && !is.character(weights) && length(weights) == length(okc)) weights <- weights[okc]
    risks <- lapply(risks, function(r) if (is.numeric(r) && length(r) == length(okc)) r[okc] else r)
    data <- data[okc, , drop = FALSE]
    f <- .sx_outcome("decision_curve", first[[1L]], data)
    time <- f$time; status <- f$status
  }
  .sx_check_outcome("decision_curve", time, status)
  time <- as.double(time); status <- as.integer(status); n <- length(time); m <- length(thresholds)
  cw <- .assess_design(weights, NULL, data, n, "decision_curve")$w
  if (n && t > .sx_reduce("max", time))
    warning("decision_curve(): t = ", format(t), " is beyond the last observed time (", format(.sx_reduce("max", time)),
            "): no subject is under observation there and the value cannot be interpreted", call. = FALSE)
  tab <- NULL; nb_all <- NULL
  for (k in seq_along(risks)) {
    r <- risks[[k]]
    pr <- if (is.numeric(r)) as.double(r) else as.double(.cv_predict(r, data, t, cause)[, 1L])
    if (length(pr) != n || any(!is.finite(pr)) || any(pr < 0 | pr > 1))
      stop("decision_curve: the risks of ", names(risks)[k], " must be probabilities in [0, 1], one per subject", call. = FALSE)
    o <- .C(SX_net_benefit, as.integer(n), time, status, as.integer(cause), pr, as.double(t), as.integer(m), thresholds,
            nb = double(m), all = double(m), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(o$rc, "decision_curve")
    tab <- rbind(tab, .df(list(model = rep(names(risks)[k], m), threshold = thresholds, net_benefit = o$nb)))
    nb_all <- o$all
  }
  tab <- rbind(tab, .df(list(model = rep("treat all", m), threshold = thresholds, net_benefit = nb_all)),
               .df(list(model = rep("treat none", m), threshold = thresholds, net_benefit = rep(0, m))))
  structure(list(table = tab, t = t, cause = as.integer(cause), n = n), class = "DecisionCurve")
}

#' @rdname decision_curve
#' @export
print.DecisionCurve <- function(x, ...) {
  tb <- x$table
  mods <- unique(tb$model)
  th <- unique(tb$threshold)
  show <- th[unique(round(seq(1, length(th), length.out = min(length(th), 8L))))]
  w <- sapply(mods, function(mm) { s <- tb[tb$model == mm, , drop = FALSE]; s$net_benefit[match(show, s$threshold)] })
  w <- matrix(w, nrow = length(show), dimnames = list(NULL, mods))
  df <- data.frame(threshold = format(show), stringsAsFactors = FALSE)
  for (j in seq_along(mods)) df[[mods[j]]] <- .num(w[, j], 4L)
  if (is.na(x$t)) cat("Decision curve: net benefit (n = ", x$n, ")\n", sep = "")          # a binary outcome (assess(outcome = ))
  else cat("Decision curve: net benefit at time ", format(x$t), " (cause ", x$cause, "; n = ", x$n, ")\n", sep = "")
  cat(.table_lines(df), sep = "\n")
  cat("A model helps at a threshold where its net benefit is above both 'treat all' and 'treat none'.\n")
  invisible(x)
}

#' @rdname decision_curve
#' @export
as.data.frame.DecisionCurve <- function(x, ...) x$table

#' @rdname decision_curve
#' @export
summary.DecisionCurve <- function(object, ...) { print(object); invisible(object) }

nobs.DecisionCurve <- function(object, ...) object$n

#' @rdname decision_curve
#' @export
plot.DecisionCurve <- function(x, ylim = NULL, col = NULL, lty = NULL, lwd = 2, legend = TRUE, reference = TRUE,
                               title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                               main = NULL, ...) {
  tb <- x$table
  if (is.null(title) || inherits(title, "sx_auto")) { if (!is.null(main)) title <- main }       # `main` is the earlier name of `title`
  mods <- unique(tb$model); mm <- setdiff(mods, c("treat all", "treat none"))
  if (is.null(col)) col <- rep_len(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"), length(mm))
  col <- rep_len(col, length(mm)); lty <- .sx_lty(length(mm), lty, skip = if (reference) 2L, ncol = 6L)
  nb <- tb$net_benefit[tb$model %in% c(mm, "treat none")]
  if (is.null(ylim)) {
    top <- max(c(nb, tb$net_benefit[tb$model == "treat all"]), na.rm = TRUE)
    ylim <- c(-0.05 * max(top, 0.01), max(top, 0.01) * 1.05)
  }
  lb <- .sx_text_set(list(title = if (is.na(x$t)) "Decision curve" else paste0("Decision curve at time ", format(x$t)),
                          sub = "Net benefit against the risk threshold, with the two default strategies", xlab = "risk threshold", ylab = "net benefit"),
                     title, subtitle, xlab, ylab, caption,
                     cap0 = "How to read: a model helps at a threshold where its net benefit is above both 'treat all' and 'treat none'.")
  leg <- if (isTRUE(legend)) c(mm, if (reference) c("treat all", "treat none")) else NULL
  op <- .sx_base_margins(lb, leg, 0.85); on.exit(graphics::par(op))
  .sx_canvas(list(...), NA, xlim = range(tb$threshold), ylim = ylim, xlab = if (is.null(lb$xlab)) "" else lb$xlab, ylab = if (is.null(lb$ylab)) "" else lb$ylab)
  if (reference) {
    s <- tb[tb$model == "treat all", ]; graphics::lines(s$threshold, s$net_benefit, col = "grey45", lwd = 1, lty = 2)
    graphics::abline(h = 0, col = "grey20", lwd = 1)
  }
  for (k in seq_along(mm)) { s <- tb[tb$model == mm[k], ]; graphics::lines(s$threshold, s$net_benefit, col = col[k], lwd = lwd, lty = lty[k]) }
  if (!is.null(leg)) .sx_legend_below(leg, col = c(col, if (reference) c("grey45", "grey20")), lty = .sx_lty_c(lty, if (reference) c(2, 1)),
                                      lwd = c(rep(lwd, length(mm)), if (reference) c(1, 1)), cex = 0.85)
  .sx_decorate(lb, leg, 0.85)
  invisible(x)
}

# ------------------------------------------------------------------------------------------------
# likelihood-ratio tests of nested models
# ------------------------------------------------------------------------------------------------
.anova_ok <- function(fit) {
  if (S7::S7_inherits(fit, FineGrayFit))
    stop("anova: the Fine-Gray model maximises a weighted pseudo-likelihood, so likelihood-ratio tests are not valid; ",
         "use the Wald tests of summary()", call. = FALSE)
  if (S7::S7_inherits(fit, DirectCIFFit) && identical(fit@estimation, "weighted"))
    stop("anova: weighted direct models maximise a pseudo-likelihood; use the Wald tests of summary()", call. = FALSE)
  if (S7::S7_inherits(fit, DirectCIFFit) && isTRUE(fit@robust))
    warning("anova: the likelihood-ratio test ignores the clustering of the robust variance", call. = FALSE)
  if ((S7::S7_inherits(fit, CoxFit) || S7::S7_inherits(fit, ParSurvFit) || S7::S7_inherits(fit, CSCFit) || S7::S7_inherits(fit, ParCSCFit) || S7::S7_inherits(fit, CureFit)) && isTRUE(fit@robust))
    warning("anova: the likelihood-ratio test ignores the clustering of the robust variance", call. = FALSE)
  invisible(TRUE)
}

.anova_terms <- function(fit) attr(stats::terms(stats::formula(fit)), "term.labels")

.sx_slot <- function(fit, name) tryCatch(S7::prop(fit, name), error = function(e) NULL)

# NULL when the model `a` is a special case of the model `b` (a likelihood-ratio test of the two is then defined), else the
# reason. Conservative: only the nestings listed here are accepted (the exponential distribution within the Weibull, the
# Gompertz and the generalised gamma; the Weibull within the generalised gamma and the proportional-hazards spline model;
# the log-normal within the generalised gamma); strata, offsets, ties, links, knots and cut points must be the same.
.sx_nested <- function(a, b) {
  whole <- list(a, b)
  if (!identical(class(a)[1L], class(b)[1L])) return("the two models are of different kinds")
  lost <- setdiff(.anova_terms(a), .anova_terms(b))
  if (length(lost)) return(paste0("the terms ", paste(lost, collapse = ", "), " are missing from the larger model"))
  written <- function(v) if (is.list(v)) lapply(v, function(k) if (inherits(k, "formula")) deparse(k, width.cutoff = 500L) else k) else v      # the text of a formula, not its environment
  for (nm in c("strata_vars", "strata_levels", "offset_terms", "cause_offset_formulas", "ties", "link", "estimation", "kind", "type", "cluster_var", "constraint"))
    if (!identical(written(.sx_slot(a, nm)), written(.sx_slot(b, nm))))
      return(paste0("the two models differ in ", if (nm == "cause_offset_formulas") "cause_offset" else sub("_.*", "", nm), ", so their likelihoods are not nested"))
  if (S7::S7_inherits(a, FrailtyFit)) { a <- .sx_slot(a, "base") %||% a; b <- .sx_slot(b, "base") %||% b }     # parametric frailty models: their baselines
  direct <- S7::S7_inherits(a, DirectCIFFit)
  knots_of <- function(x) if (S7::S7_inherits(x, ParCSCFit)) lapply(x@models, function(m) m@knots) else .sx_slot(x, "knots")
  da <- .sx_slot(a, "dist") %||% .sx_slot(a, "baseline"); db <- .sx_slot(b, "dist") %||% .sx_slot(b, "baseline")
  if (is.character(da) && is.character(db)) {
    if (identical(da, db)) {
      if (!identical(.sx_slot(a, "scale"), .sx_slot(b, "scale"))) return("the two models put the covariates on different scales")
      if (any(da %in% c("rp", "pwexp", "spline")) && !identical(knots_of(a), knots_of(b))) return("the two baselines have different knots or cut points")
    } else {
      within <- list(exponential = c("weibull", "gompertz", "gengamma"), weibull = c("gengamma", "rp"), lognormal = "gengamma")
      if (direct) within <- list(gompertz = "gompertz3", weibull = "spline")      # zeta = 0; log u(t) linear in log t
      ok <- length(da) == length(db) && all(mapply(function(x, y) x == y || y %in% within[[x]], da, db))
      if (!ok) return(paste0("the ", paste(da, collapse = "/"), " distribution is not a special case of the ", paste(db, collapse = "/"), " distribution"))
      if (any(db == "rp" & da != "rp" & .sx_slot(b, "scale") != "PH")) return("the Weibull model is a special case of the spline model on the proportional-hazards scale only")
    }
  }
  if (S7::S7_inherits(a, ParSurvFit) && !is.null(a@anc)) {                              # shape covariates of the smaller model
    lost <- vapply(names(a@anc$terms), function(k) length(setdiff(attr(a@anc$terms[[k]], "term.labels"), attr(b@anc$terms[[k]], "term.labels"))) > 0L, NA)
    if (any(lost)) return("covariates of the shape parameters (anc) are missing from the larger model")
  }
  if (S7::S7_inherits(a, CureFit)) {
    if (!identical(a@mixture, b@mixture)) return("one is a mixture and the other a non-mixture cure model")
    lost <- setdiff(attr(a@cure_terms, "term.labels"), attr(b@cure_terms, "term.labels"))
    if (length(lost)) return(paste0("the covariates ", paste(lost, collapse = ", "), " of the cured fraction are missing from the larger model"))
    if (!identical(a@weights, b@weights)) return("the two models have different case weights")
  }
  if (direct) {
    if (!identical(a@cond, b@cond)) return("the two models have different time distributions (cond) of the competing causes")
    own <- function(x) names(x@coefficients)[x@index$role %in% c("tvc", "timing", "shape")]
    if (length(lost <- setdiff(own(a), own(b)))) return(paste0("the parameters ", paste(lost, collapse = ", "), " are missing from the larger model"))
  }
  a <- whole[[1L]]; b <- whole[[2L]]
  if ((S7::S7_inherits(a, SurvXFit) || S7::S7_inherits(a, CSCFit) || S7::S7_inherits(a, ParCSCFit)) && (!identical(a@time, b@time) || !identical(a@status, b@status))) return("the two models were not fitted to the same outcome")
  NULL
}

.sx_anova <- function(object, ...) {
  fits <- c(list(object), list(...))
  fits <- fits[!vapply(fits, is.null, logical(1))]
  if (length(fits) < 2L) stop("anova: give two or more nested models fitted to the same data, smallest first", call. = FALSE)
  for (f in fits) .anova_ok(f)
  cls <- vapply(fits, function(f) class(f)[1L], "")
  if (length(unique(cls)) > 1L) stop("anova: all models must be of the same kind (", paste(unique(cls), collapse = ", "), ")", call. = FALSE)
  ll <- lapply(fits, logLik)
  lv <- vapply(ll, as.numeric, numeric(1)); df <- vapply(ll, function(l) as.numeric(attr(l, "df")), numeric(1))
  nn <- vapply(ll, function(l) as.numeric(attr(l, "nobs")), numeric(1))
  if (length(unique(nn)) > 1L) stop("anova: the models were fitted to different numbers of subjects (", paste(nn, collapse = ", "), ")", call. = FALSE)
  for (k in seq_along(fits)[-1L]) {
    why <- .sx_nested(fits[[k - 1L]], fits[[k]])
    if (!is.null(why)) stop("anova: model ", k - 1L, " is not nested in model ", k, " (", why, "); order the models from the smallest, or compare models that are not nested with compare_models()", call. = FALSE)
    if (!(df[k] > df[k - 1L])) stop("anova: model ", k, " must have more parameters than model ", k - 1L, call. = FALSE)
  }
  K <- length(fits)
  dd <- c(NA_real_, .sx_ew("sub", df[-1L], df[-K]))
  lr <- .sx_lr(lv[-1L], lv[-K], dd[-1L])                        # 2 (ll_k - ll_{k-1}) and its chi-square p-value
  chi <- c(NA_real_, lr$stat); p <- c(NA_real_, lr$p)
  forms <- vapply(fits, function(f) paste(deparse(stats::formula(f)[[3L]], width.cutoff = 500L), collapse = ""), "")
  for (k in seq_along(fits)) if (S7::S7_inherits(fits[[k]], CureFit)) {        # the second formula of a cure model
    tl <- attr(fits[[k]]@cure_terms, "term.labels")
    forms[k] <- paste0(forms[k], "; cured fraction: ~ ", if (length(tl)) paste(tl, collapse = " + ") else "1")
  }
  tab <- data.frame(loglik = lv, Df = dd, Chisq = chi, `Pr(>|Chi|)` = p, check.names = FALSE,
                    row.names = paste("Model", seq_along(fits)))
  structure(tab, heading = c("Likelihood-ratio tests of nested models\n", paste0(" Model ", seq_along(fits), ": ~ ", forms, collapse = "\n"), "\n"),
            class = c("anova", "data.frame"))
}

# likelihood-ratio tests of nested models: documented in ?SurvX-methods (man/SurvX-methods.Rd)
S7::method(anova, SurvXFit) <- function(object, ...) .sx_anova(object, ...)
S7::method(anova, CSCFit) <- function(object, ...) .sx_anova(object, ...)
S7::method(anova, ParCSCFit) <- function(object, ...) .sx_anova(object, ...)

# one line of the summary of a fitted model: Harrell's C of its risk score on the data of the fit
# (nothing when it cannot be computed)
.cindex_line <- function(score, time, status, what = "") {
  r <- tryCatch(cindex(as.double(score), time, status, cause = 1L), error = function(e) NULL)
  if (is.null(r) || !is.finite(r$concordance)) return(character(0))
  sprintf("     concordance (Harrell's C%s): %.3f (se %.3f)", what, r$concordance, r$se)
}

# Differences of the measures between every pair of models (project rule 10: the paired tests of the influence functions
# made by the core for two models; the reference of a pair is the one with the lower Brier score, and Holm (1979)
# adjusts the p-values within a measure and time). risks: list of n x nt matrices, NULL for a model without predictions.
.sx_pair_diffs <- function(labs, time, status, times, cause, risks, measures, W = NULL, wt = NULL, cl = NULL, cens = NULL) {
  has <- which(!vapply(risks, is.null, logical(1)))
  if (length(has) < 2L) return(NULL)
  pairs <- utils::combn(has, 2L)
  row <- function(measure, t, m, r, d, se, p) data.frame(measure = measure, time = t, model = labs[m], reference = labs[r], difference = d, se = se, p = p)
  rows <- list()
  blocks <- intersect(c("brier", "auc"), measures)
  for (k in seq_len(ncol(pairs))) {
    two <- pairs[, k]
    if (length(blocks)) {
      A <- .sx_assess(time, status, risks[two], times, cause, mask = 1L + 2L * ("auc" %in% blocks), W = W, cw = wt, cl = cl, cens = cens)
      for (j in seq_along(times)) {
        ref <- A$ref[j]
        if (is.na(ref)) next
        for (b in blocks) rows[[length(rows) + 1L]] <- row(b, times[j], two[-ref], two[ref], A$a[paste0(b, "_diff"), j, -ref],
                                                           A$a[paste0(b, "_diff_se"), j, -ref], A$a[paste0(b, "_diff_p"), j, -ref])
      }
    }
    if ("ibs" %in% measures && length(times) > 1L) {
      I <- .sx_assess_integrated(time, status, risks[two], times, cause, 0.95, W, wt, cl, cens)
      if (!is.na(I$ref)) rows[[length(rows) + 1L]] <- row("ibs", NA_real_, two[-I$ref], two[I$ref], I$a[7L, -I$ref], I$a[8L, -I$ref], I$a[9L, -I$ref])
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  key <- paste(out$measure, out$time)
  out$p_holm <- NA_real_
  for (g in unique(key)) out$p_holm[key == g] <- .sx_p_holm(out$p[key == g])
  out <- out[order(match(out$measure, c("brier", "auc", "ibs")), out$time), ]
  row.names(out) <- NULL
  out
}

# likelihood-ratio tests of the pairs of full-data fits in which one model is a special case of the other (data frame or NULL)
.sx_lr_pairs <- function(labs, fits) {
  rows <- list()
  usable <- vapply(fits, function(f) !is.null(f) && (S7::S7_inherits(f, SurvXFit) || S7::S7_inherits(f, CSCFit) || S7::S7_inherits(f, ParCSCFit)) &&
                     !isTRUE(.sx_slot(f, "robust")) && !is.null(tryCatch({ .anova_ok(f); stats::logLik(f) }, error = function(e) NULL)), logical(1))
  for (i in which(usable)) for (j in which(usable)) {
    if (i == j) next
    a <- stats::logLik(fits[[i]]); b <- stats::logLik(fits[[j]])
    df <- attr(b, "df") - attr(a, "df")
    if (!(df > 0) || !identical(attr(a, "nobs"), attr(b, "nobs")) || !is.null(tryCatch(.sx_nested(fits[[i]], fits[[j]]), error = function(e) "unknown"))) next
    lr <- .sx_lr(as.numeric(b), as.numeric(a), df)
    rows[[length(rows) + 1L]] <- data.frame(smaller = labs[i], larger = labs[j], chisq = lr$stat, df = df, p = lr$p)
  }
  if (length(rows)) do.call(rbind, rows)
}

# by = of assess() and compare_models(): the measure that names the best model, the reference of the differences
.sx_by_text <- c(brier = "lowest Brier score", auc = "highest AUC", ibs = "lowest integrated Brier score")
.sx_check_by <- function(by, measures, fn) {
  have <- intersect(c("brier", "ibs", "auc"), measures)
  if (is.null(by)) return(if (length(have)) have[1L] else character(0))
  if (!is.character(by) || length(by) != 1L || !by %in% c("brier", "auc", "ibs"))
    stop(fn, ": by must be one of \"brier\", \"auc\", \"ibs\" (calibration has no test of a difference between models, so it cannot name the reference)", call. = FALSE)
  if (!by %in% have)
    stop(fn, ": by = \"", by, "\" names the best model by a measure that is not computed", if (by == "ibs") " (the integrated Brier score needs two or more times)",
         ": add it to measures =", call. = FALSE)
  by
}

# The differences of the table taken from the model that is best by `by` (the core takes the one with the lowest Brier score):
# every other model is compared with it in a call of two models; where the other one has the lower Brier score the call gives
# best minus other, and the sign is turned. tab: one row per model and time, models in the order of risks; best: the index of
# the best model at every time (NA: left as it is). suffix "_cv" for the cross-validated columns.
.sx_rebase <- function(tab, best, suffix, time, status, times, cause, risks, W = NULL, wt = NULL, cl = NULL, cens = NULL) {
  nt <- length(times)
  cols <- c("brier_diff", "brier_diff_se", "brier_diff_p", "auc_diff", "auc_diff_se", "auc_diff_p")
  has <- which(!vapply(risks, is.null, logical(1)))
  for (b in unique(best[!is.na(best)])) {
    jj <- which(best == b)
    for (m in has) {
      A <- .sx_assess(time, status, list(risks[[b]], risks[[m]]), times, cause, mask = 3L, W = W, cw = wt, cl = cl, cens = cens)
      for (j in jj) {
        if (is.na(A$ref[j])) next
        turn <- m != b && A$ref[j] != 1L
        slot <- if (m == b) A$ref[j] else if (turn) 1L else 2L
        row <- (m - 1L) * nt + j
        for (cn in cols) {
          name <- paste0(cn, suffix)
          if (is.null(tab[[name]])) next
          v <- A$a[cn, j, slot]
          tab[[name]][row] <- if (turn && cn %in% c("brier_diff", "auc_diff")) .sx_ew("neg", v) else v
        }
      }
    }
    for (m in seq_along(risks)) for (j in jj) tab[[paste0("reference", suffix)]][(m - 1L) * nt + j] <- if (suffix == "" && !is.null(tab$source)) tab$source[(b - 1L) * nt + 1L] else tab$model[(b - 1L) * nt + 1L]
  }
  tab
}

# the index of the best model at every time by the values of the table (by = "brier" or "auc"), or over all times (ibs)
.sx_best <- function(by, values, ibs, M, nt) {
  if (by == "ibs") return(rep(if (all(is.na(ibs))) NA_integer_ else which.min(ibs), nt))
  vapply(seq_len(nt), function(j) { v <- values[(seq_len(M) - 1L) * nt + j]
    if (all(is.na(v))) NA_integer_ else if (by == "auc") which.max(v) else which.min(v) }, integer(1))
}

# the risk thresholds of a decision curve, increasing and without repeated values
.risk_thresholds <- function(thresholds, who) {
  if (!is.numeric(thresholds) || !length(thresholds)) stop(who, ": thresholds must be numbers in [0, 1)", call. = FALSE)
  thresholds <- sort(unique(as.double(thresholds)), na.last = TRUE)
  if (any(!is.finite(thresholds) | thresholds < 0 | thresholds >= 1)) stop(who, ": thresholds must be in [0, 1)", call. = FALSE)
  thresholds
}
