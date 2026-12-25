# ROC curves with covariates (ADR-018; docs/R8C_ROCREG_DESIGN.md): data preparation, the object and its methods. The models
# are fitted and the curves computed in the core (survcore/rocreg.hpp).

SurvXROCReg <- S7::new_class("SurvXROCReg", package = "SurvX",
  properties = list(model_call = S7::class_any, approach = S7::class_character, settings = S7::class_list, coefficients = S7::class_any,
                    at = S7::class_any, curves = S7::class_data.frame, auc = S7::class_data.frame, n = S7::class_integer,
                    counts = S7::class_numeric, level = S7::class_numeric, B = S7::class_integer, notes = S7::class_character,
                    data = S7::class_list))

.rr_approach <- c(induced = "induced (location models of the marker in cases and controls)", direct = "direct regression of the curve (ROC-GLM)",
                  adjusted = "covariate-adjusted curve (placement values)", survival = "covariate-specific time-dependent curve (Song & Zhou 2008)")

# the design matrix (intercept first) of new covariate values
.rr_design <- function(dat, newdata) {
  vars <- all.vars(dat$terms)
  miss <- setdiff(vars, names(newdata))
  if (length(miss)) stop("the covariate values must contain ", paste(miss, collapse = ", "), call. = FALSE)
  mf <- tryCatch(stats::model.frame(dat$terms, newdata, xlev = dat$xlevels, na.action = stats::na.pass),
                 error = function(e) stop("the covariate values: ", conditionMessage(e), call. = FALSE))
  Z <- stats::model.matrix(dat$terms, mf, contrasts.arg = dat$contrasts)
  if (any(!is.finite(Z))) stop("the covariate values have missing or infinite entries", call. = FALSE)
  Z
}

# one row of typical covariate values: medians of numbers, the first level of categories
.rr_typical <- function(d, vars) {
  if (!length(vars)) return(data.frame(row.names = 1L))
  as.data.frame(lapply(stats::setNames(vars, vars), function(v) {
    x <- d[[v]]
    if (is.factor(x)) factor(levels(x)[1L], levels = levels(x))
    else if (is.numeric(x)) .sx_quantile(x, 0.5, type = 7L)
    else if (is.logical(x)) FALSE
    else sort(unique(x))[1L]
  }))
}

# fit the sample of the rows rr; Zn: design at the covariate values. Returns the coefficients, sens (by covariate value,
# then time, then false positive rate) and auc
.rr_fit <- function(dat, s, Zn, rr = seq_along(dat$x)) {
  x <- as.double(dat$x[rr]); Z <- dat$Z[rr, , drop = FALSE]; p <- ncol(Z); n <- length(x)
  fpr <- s$fpr; ng <- length(fpr); nz <- nrow(Zn)
  if (s$approach == "survival") {
    q <- p - 1L; nt <- length(s$times)
    r <- .C("SX_rocreg_surv", n, as.double(dat$time[rr]), as.integer(dat$status[rr]), x, q, if (q) .rm(Z[, -1L, drop = FALSE]) else double(1),
            match(s$definition, c("cumulative", "incident")) - 1L, nt, as.double(s$times), nz, if (q) .rm(Zn[, -1L, drop = FALSE]) else double(1),
            ng, fpr, beta = double(q + 1L), alpha = double(q + 1L), sens = double(nz * nt * ng), auc = double(nz * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    out <- list(coef = c(r$beta, r$alpha), sens = r$sens, auc = r$auc)
  } else if (s$approach == "induced") {
    r <- .C("SX_rocreg_induced", n, as.integer(dat$y[rr]), x, p, .rm(Z), match(s$errors, c("normal", "empirical")) - 1L, nz, .rm(Zn), ng, fpr,
            beta = double(2L * p), sigma = double(2L), sens = double(nz * ng), auc = double(nz), ab = double(2L * nz), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    out <- list(coef = c(r$beta, r$sigma), sens = r$sens, auc = r$auc)
  } else if (s$approach == "direct") {
    r <- .C("SX_rocreg_glm", n, as.integer(dat$y[rr]), x, p, .rm(Z), match(s$errors, c("normal", "empirical")) - 1L, match(s$link, c("probit", "logit")) - 1L,
            length(s$points), as.double(s$points), nz, .rm(Zn), ng, fpr, coef = double(p + 1L), sens = double(nz * ng), auc = double(nz), iter = integer(1),
            rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    out <- list(coef = r$coef, sens = r$sens, auc = r$auc)
  } else {
    r <- .C("SX_roc_adjusted", n, as.integer(dat$y[rr]), x, p, .rm(Z), as.integer(s$stratified), if (s$stratified) as.integer(dat$strata[rr]) else integer(1),
            if (s$stratified) 0L else match(s$errors, c("normal", "empirical")), ng, fpr, sens = double(ng), auc = double(1), 0L, double(1),
            rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    out <- list(coef = numeric(0), sens = r$sens, auc = r$auc)
  }
  if (r$rc != 0L) stop("roc_reg(): ", switch(as.character(r$rc),
                       "-3" = if (s$approach == "adjusted") "a stratum of a case has no control, or there is no case or control" else "there is no case, no control or no event",
                       "-4" = "the covariates of a group are collinear or leave no residual variation of the marker",
                       "-5" = if (s$approach == "survival") "the Cox model of the time cannot be fitted" else "the ROC-GLM does not converge (perfect separation at some false positive rates)",
                       paste("internal error code", r$rc)), call. = FALSE)
  out$auc[is.nan(out$auc)] <- NA_real_
  out$sens[is.nan(out$sens)] <- NA_real_
  out
}

# the labels of the coefficients
.rr_coef_names <- function(dat, s) {
  cn <- colnames(dat$Z); cv <- cn[-1L]
  switch(s$approach,
         induced = list(group = c(rep("controls", length(cn)), rep("cases", length(cn)), "controls", "cases"), term = c(cn, cn, "sigma", "sigma")),
         direct = list(group = rep("ROC curve", length(cn) + 1L), term = c(cn, paste0(s$link, "(fpr)"))),
         survival = list(group = c(rep("Cox model", length(cv) + 1L), rep("marker model", length(cn))), term = c("marker", cv, cn)),
         adjusted = list(group = character(0), term = character(0)))
}

#' ROC curves with covariates
#'
#' ROC curves and areas of a continuous marker at given covariate values, or averaged over them: induced from location
#' models of the marker, by direct regression of the curve (ROC-GLM), the covariate-adjusted curve, and time-dependent
#' curves of censored outcomes.
#'
#' \strong{Use it when} the accuracy of a marker depends on covariates, or the marker itself does (age, centre, sex), so
#' that a pooled curve is misleading. \strong{Use something else when} there are no covariates
#' (\code{\link{roc_curve}}), or the question is the accuracy of a model that contains the covariates.
#'
#' @param formula marker on the left, covariates on the right: \code{marker ~ age + sex}.
#' @param data data frame.
#' @param outcome binary outcome (column name or vector): 0/1, logical or a two-level factor (second level: cases).
#' @param time,status censored outcome (column names or vectors; status 0 = censored, 1 = event), for
#'   \code{approach = "survival"}.
#' @param approach \code{"induced"}, \code{"direct"}, \code{"adjusted"} or \code{"survival"}. The default is
#'   \code{"survival"} with \code{time} and \code{status}, otherwise \code{"induced"}.
#' @param errors distribution of the residuals of the location model of the marker: \code{"normal"} or
#'   \code{"empirical"} (\code{"induced"}, \code{"direct"}, \code{"adjusted"}).
#' @param link link of the ROC-GLM: \code{"probit"} or \code{"logit"}.
#' @param stratified for \code{"adjusted"}: compare each case with the controls of the same combination of the
#'   covariates (discrete covariates) instead of a location model.
#' @param at data frame of covariate values at which curves are given; default the medians of numeric covariates and
#'   the first levels of categorical ones. Not used by \code{"adjusted"}.
#' @param times times of the time-dependent curves; default the quartiles of the event times.
#' @param definition \code{"cumulative"} (events by time t) or \code{"incident"} (events at time t).
#' @param points number of equally spaced false positive rates of the ROC-GLM (at least 2).
#' @param cluster cluster identifier (column name or vector); whole clusters are resampled.
#' @param level confidence level.
#' @param B number of bootstrap samples (at least 100); 0 for no intervals.
#' @param seed,rng as in \code{\link{roc_curve}}.
#' @details The curve at covariate value \eqn{z} is \eqn{ROC_z(t) = S_D(S_C^{-1}(t | z) | z)}, with \eqn{S_D} and
#'   \eqn{S_C} the survivor functions of the marker in cases and controls. \code{"induced"} fits a linear model of the
#'   marker on the covariates in the controls and in the cases; with normal errors
#'   \eqn{ROC_z(t) = \Phi(a(z) + b \Phi^{-1}(t))} (Pepe 2003, Result 6.4), with empirical errors the distributions of
#'   the standardised residuals are used. \code{"direct"} models the curve itself,
#'   \eqn{ROC_z(t) = g(z'\beta + \gamma g^{-1}(t))}, by binary regression of the indicators that the placement value of
#'   a case is at most \eqn{t} (Alonzo and Pepe 2002; placement values from the location model of the controls).
#'   \code{"adjusted"} gives the covariate-adjusted curve of Janes and Pepe (2009), the probability that the marker of a
#'   case exceeds the \eqn{1 - t} quantile of the controls with the same covariates; one curve for all covariate values.
#'   \code{"survival"} uses a Cox model of the time on marker and covariates and a location model of the marker on the
#'   covariates with the empirical distribution of its residuals (Song and Zhou 2008). Intervals are percentile
#'   bootstrap intervals; cases and controls are resampled separately, or subjects or clusters. The analytic variance of
#'   Janes and Pepe is not computed. Case weights are not accepted. For \code{"survival"} the percentile intervals of
#'   the area covered 0.92 to 0.93 instead of 0.95 in simulations with 300 and 1000 subjects (600 samples each): they are
#'   slightly too narrow.
#'
#' \strong{Interpreting the result:} the curve at \eqn{z} compares cases and controls who have these covariate values.
#' The adjusted curve is a weighted average of the covariate-specific curves over the covariates of the cases; it is not
#' the pooled curve, which also contains differences of the covariates between cases and controls.
#'
#' \strong{Assumptions and how to check them:} a linear effect of the covariates on the location of the marker, constant
#' residual variation in each group (\code{"induced"}); the form of \eqn{a(z)} and of the curve (\code{"direct"});
#' proportional hazards and independent censoring (\code{"survival"}).
#'
#' \strong{Plot.} \code{plot(x, time = NULL)} and \code{ggplot2::autoplot(x)} draw one curve per covariate value;
#' \code{title}, \code{subtitle}, \code{xlab}, \code{ylab} and \code{caption} replace the texts (\code{NULL} removes one),
#' \code{band = FALSE}, \code{legend = FALSE} and \code{reference = FALSE} switch layers off, and \code{col}, \code{lty}
#' and \code{lwd} set colours, line types and width.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXROCReg}: \code{coefficients}, \code{at}, \code{curves} (at, time, fpr,
#'   sensitivity, lower, upper), \code{auc} (at, time, auc, se, lower, upper) and \code{notes}. \code{coef()},
#'   \code{predict(object, newdata)}, \code{confint()}, \code{plot()} and \code{as.data.frame()} are available.
#' @references Alonzo TA, Pepe MS (2002). \emph{Biostatistics} 3:421-432.
#'
#' Janes H, Pepe MS (2009). \emph{Biometrika} 96:371-382.
#'
#' Pepe MS (2003). \emph{The Statistical Evaluation of Medical Tests for Classification and Prediction}. Oxford
#' University Press.
#'
#' Song X, Zhou XH (2008). \emph{Statistica Sinica} 18:947-965.
#'
#' All references: \code{sx_references("roc_reg")}.
#' @seealso \code{\link{roc_curve}}, \code{\link{assess}}.
#' @examples
#' set.seed(1)
#' n <- 200
#' d <- data.frame(age = rnorm(n), disease = rbinom(n, 1, 0.5))
#' d$marker <- 0.5 * d$age + d$disease * (1 + 0.3 * d$age) + rnorm(n)
#' r <- roc_reg(marker ~ age, data = d, outcome = "disease", at = data.frame(age = c(-1, 1)), B = 200,
#'   seed = 1)
#' r
#' plot(r)
#' predict(r, data.frame(age = 0))$auc
#' roc_reg(marker ~ age, data = d, outcome = "disease", approach = "direct", B = 0)
#' roc_reg(marker ~ age, data = d, outcome = "disease", approach = "adjusted", B = 0)
#' d$time <- rexp(n, exp(0.7 * d$marker)); d$status <- 1
#' roc_reg(marker ~ age, data = d, time = "time", status = "status", times = 0.5, B = 0)
#' @aliases SurvXROCReg
#' @export
roc_reg <- function(formula, data, outcome = NULL, time = NULL, status = NULL, approach = c("induced", "direct", "adjusted", "survival"),
                    errors = c("normal", "empirical"), link = c("probit", "logit"), stratified = FALSE, at = NULL, times = NULL,
                    definition = c("cumulative", "incident"), points = 19L, cluster = NULL, level = 0.95, B = 1000L, seed = NULL, rng = c("R", "core")) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  given <- c(errors = !missing(errors), link = !missing(link), stratified = !missing(stratified), points = !missing(points), definition = !missing(definition))
  survival <- !is.null(time) || !is.null(status)
  approach <- if (missing(approach)) { if (survival) "survival" else "induced" } else match.arg(approach)
  errors <- match.arg(errors); link <- match.arg(link); definition <- match.arg(definition); rng <- match.arg(rng)
  if (!inherits(formula, "formula") || length(formula) != 3L) stop("formula must be marker ~ covariates", call. = FALSE)
  if (!is.data.frame(data)) stop("data must be a data frame", call. = FALSE)
  if (approach == "survival") {
    if (is.null(time) || is.null(status)) stop("approach = \"survival\" needs time and status", call. = FALSE)
    if (!is.null(outcome)) stop("give outcome (binary) or time and status (censored), not both", call. = FALSE)
  } else {
    if (is.null(outcome)) stop("approach = \"", approach, "\" needs outcome, the binary outcome", call. = FALSE)
    if (survival) stop("time and status are used with approach = \"survival\"", call. = FALSE)
    if (!is.null(times)) stop("times is used with approach = \"survival\"", call. = FALSE)
  }
  use <- list(errors = c("induced", "direct", "adjusted"), link = "direct", stratified = "adjusted", points = "direct", definition = "survival")
  for (a in names(use)) if (given[[a]] && !approach %in% use[[a]]) stop(a, " is not used with approach = \"", approach, "\"", call. = FALSE)
  if (!isTRUE(stratified) && !isFALSE(stratified)) stop("stratified must be TRUE or FALSE", call. = FALSE)
  if (stratified && given[["errors"]]) stop("errors is not used with stratified = TRUE", call. = FALSE)
  if (approach == "adjusted" && !is.null(at)) stop("the covariate-adjusted curve is one curve for all covariate values: at is not used", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be between 0 and 1", call. = FALSE)
  if (!is.numeric(B) || length(B) != 1L || !is.finite(B) || B != round(B) || (B != 0 && B < 100)) stop("B must be 0 or a whole number >= 100", call. = FALSE)
  if (!is.numeric(points) || length(points) != 1L || !is.finite(points) || points != round(points) || points < 2) stop("points must be a whole number >= 2", call. = FALSE)
  column <- function(v, what) {
    if (is.null(v)) return(NULL)
    if (is.character(v) && length(v) == 1L) return(.sx_column(v, data, what))
    if (length(v) != nrow(data)) stop(what, " must have one value per row of data", call. = FALSE)
    v
  }
  outcome <- column(outcome, "outcome"); time <- column(time, "time"); status <- column(status, "status"); cluster <- column(cluster, "cluster")
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  tt <- stats::terms(mf)
  if (!is.null(attr(tt, "offset"))) .sx_no_offset(tt)
  if (attr(tt, "intercept") != 1L) stop("the formula of the covariates keeps the intercept", call. = FALSE)
  keep <- stats::complete.cases(mf)
  for (v in list(outcome, time, status, cluster)) if (!is.null(v)) keep <- keep & !is.na(v)
  omitted <- sum(!keep)
  mf <- mf[keep, , drop = FALSE]; attr(mf, "terms") <- tt
  outcome <- outcome[keep]; time <- time[keep]; status <- status[keep]; cluster <- cluster[keep]
  x <- mf[[1L]]; marker <- names(mf)[1L]
  if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x))) stop("the marker (left side of formula) must be a numeric variable with finite values", call. = FALSE)
  rhs <- stats::delete.response(tt)
  Z <- stats::model.matrix(rhs, mf)
  .sx_check_collinear(Z[, -1L, drop = FALSE])
  n <- length(x)
  dat <- list(x = as.double(x), Z = Z, terms = rhs, xlevels = stats::.getXlevels(rhs, mf), contrasts = attr(Z, "contrasts"))
  if (approach == "survival") {
    if (!is.numeric(time) || any(!is.finite(time)) || any(time < 0)) stop("time must be non-negative numbers", call. = FALSE)
    if (!all(status %in% c(0, 1))) stop("status must be 0 (censored) or 1 (event): competing events are not covered by Song & Zhou (2008)", call. = FALSE)
    status <- as.integer(status)
    if (!any(status == 1L)) stop("there is no event", call. = FALSE)
    dat$time <- as.double(time); dat$status <- status
    if (is.null(times)) times <- .sx_signif(.sx_quantile(dat$time[status == 1L], c(0.25, 0.5, 0.75), type = 1L), 2L)
    if (!is.numeric(times) || any(!is.finite(times)) || any(times <= 0)) stop("times must be positive numbers", call. = FALSE)
    times <- sort(unique(as.double(times)))
    counts <- c(events = sum(status), censored = sum(status == 0L))
  } else {
    if (is.factor(outcome) && nlevels(outcome) == 2L) y <- as.integer(outcome) - 1L
    else if ((is.logical(outcome) || is.numeric(outcome)) && all(outcome %in% c(0, 1))) y <- as.integer(outcome)
    else stop("outcome must be binary: 0/1, logical or a factor with two levels (the second level is the case)", call. = FALSE)
    if (!any(y == 1L) || !any(y == 0L)) stop("the outcome needs at least one case and one control", call. = FALSE)
    dat$y <- y
    times <- NA_real_
    counts <- c(cases = sum(y), controls = sum(y == 0L))
  }
  fpr <- .sx_ew("div", 0:100, 100)
  s <- list(approach = approach, errors = errors, link = link, stratified = stratified, times = times, definition = definition,
            points = .sx_ew("div", seq_len(points), points + 1L), fpr = fpr, marker = marker)
  vars <- all.vars(rhs)
  d0 <- data[keep, , drop = FALSE]
  if (stratified) {
    if (!length(vars)) stop("stratified = TRUE needs covariates", call. = FALSE)
    dat$strata <- as.integer(interaction(d0[vars], drop = TRUE)) - 1L
  }
  if (approach != "adjusted") {
    if (is.null(at)) at <- .rr_typical(d0, vars)
    if (!is.data.frame(at) || !nrow(at)) stop("at must be a data frame of covariate values", call. = FALSE)
  }
  Zn <- if (approach == "adjusted") Z[1L, , drop = FALSE] else .rr_design(dat, at)
  est <- .rr_fit(dat, s, Zn)
  nz <- nrow(Zn); nt <- length(times); ng <- length(fpr); ncell <- nz * nt
  co <- est$coef
  boot <- NULL; notes <- character(0)
  if (B > 0) {
    seed <- .resolve_seed(seed, rng, need = TRUE)
    s$seed <- as.integer(seed); s$rng <- rng
    if (!is.null(cluster)) {
      units <- split(seq_len(n), as.integer(factor(cluster)))
      draws <- .sx_resample(length(units), B, seed)
      sample_of <- function(b) unlist(units[draws[b, ]], use.names = FALSE)
    } else if (approach == "survival") {
      draws <- .sx_resample(n, B, seed)
      sample_of <- function(b) draws[b, ]
    } else {
      i0 <- which(dat$y == 0L); i1 <- which(dat$y == 1L)
      draws0 <- .sx_resample(length(i0), B, seed); draws1 <- .sx_resample(length(i1), B, .seed_plus(seed, 1L))
      sample_of <- function(b) c(i0[draws0[b, ]], i1[draws1[b, ]])
    }
    auc_b <- matrix(NA_real_, ncell, B); sens_b <- matrix(NA_real_, ncell * ng, B); co_b <- matrix(NA_real_, length(co), B)
    for (b in seq_len(B)) {
      q <- tryCatch(.rr_fit(dat, s, Zn, sample_of(b)), error = function(e) NULL)
      if (is.null(q)) next
      auc_b[, b] <- q$auc; sens_b[, b] <- q$sens
      if (length(co)) co_b[, b] <- q$coef
    }
    failed <- sum(colSums(is.finite(auc_b)) == 0)
    if (B - failed < 2L) stop("no bootstrap sample gave an estimate", call. = FALSE)
    boot <- list(auc = .sx_boot_summary(auc_b, as.integer(B), ncell, level, finite_only = TRUE),
                 sens = .sx_boot_summary(sens_b, as.integer(B), ncell * ng, level, finite_only = TRUE),
                 coef = if (length(co)) .sx_boot_summary(co_b, as.integer(B), length(co), level, finite_only = TRUE))
    notes <- c(paste0("percentile intervals from ", B, " bootstrap samples; ",
                      if (!is.null(cluster)) "whole clusters" else if (approach == "survival") "subjects" else "cases and controls separately", " resampled"),
               if (failed) paste0(failed, " samples gave no estimate and were left out"))
  } else if (!is.null(seed)) stop("seed is used only with B > 0", call. = FALSE)
  nm <- .rr_coef_names(dat, s)
  none <- rep(NA_real_, length(co))
  coefficients <- if (length(co)) .df(list(group = nm$group, term = nm$term, estimate = co,
                                           se = if (is.null(boot)) none else boot$coef$sd,
                                           lower = if (is.null(boot)) none else boot$coef$lower,
                                           upper = if (is.null(boot)) none else boot$coef$upper))
  na <- rep(NA_real_, ncell)
  cell_at <- rep(seq_len(nz), each = nt); cell_time <- rep(times, nz)
  auc <- .df(list(at = cell_at, time = cell_time, auc = est$auc, se = if (is.null(boot)) na else boot$auc$sd,
                  lower = if (is.null(boot)) na else boot$auc$lower, upper = if (is.null(boot)) na else boot$auc$upper))
  curves <- .df(list(at = rep(cell_at, each = ng), time = rep(cell_time, each = ng), fpr = rep(fpr, ncell), sensitivity = est$sens,
                     lower = if (is.null(boot)) rep(NA_real_, ncell * ng) else boot$sens$lower,
                     upper = if (is.null(boot)) rep(NA_real_, ncell * ng) else boot$sens$upper))
  if (B == 0 && !is.null(cluster)) notes <- c(notes, "clusters have no effect without a standard error (B = 0)")
  if (omitted) notes <- c(notes, paste0(omitted, " rows with missing values were left out"))
  if (approach == "direct") notes <- c(notes, paste0("false positive rates of the estimating equation: ", points, " equally spaced values"))
  if (approach != "adjusted") rownames(at) <- NULL
  SurvXROCReg(model_call = cl, approach = approach, settings = s, coefficients = coefficients, at = at, curves = curves, auc = auc, n = as.integer(n),
              counts = counts, level = level, B = as.integer(B), notes = as.character(notes), data = dat)
}

.rr_at_labels <- function(x) {
  at <- x@at
  if (is.null(at) || !ncol(at)) return("all")
  vapply(seq_len(nrow(at)), function(i) paste(paste0(names(at), " = ", vapply(at, function(v) format(v[i], digits = 4L), "")), collapse = ", "), "")
}

.rr_lines <- function(x) {
  s <- x@settings; a <- x@auc; lab <- .rr_at_labels(x)
  tab <- data.frame(at = if (x@approach == "adjusted") rep("adjusted", nrow(a)) else lab[a$at], auc = .num(a$auc, 3L), stringsAsFactors = FALSE)
  if (x@approach == "survival") tab <- data.frame(tab[1L], time = format(a$time), tab[-1L], stringsAsFactors = FALSE)
  if (x@B > 0L) { tab$lower <- .num(a$lower, 3L); tab$upper <- .num(a$upper, 3L) }
  co <- x@coefficients
  c(paste0("ROC curve with covariates: ", .rr_approach[[x@approach]]),
    paste0("  marker ", s$marker, "; ", x@n, " subjects (", paste0(x@counts, " ", names(x@counts), collapse = ", "), ")",
           if (x@approach == "survival") paste0("; ", s$definition, " cases"),
           if (x@approach %in% c("induced", "direct") || (x@approach == "adjusted" && !s$stratified)) paste0("; ", s$errors, " errors"),
           if (x@approach == "direct") paste0("; ", s$link, " link"), if (s$stratified) "; stratified controls"),
    if (!is.null(co)) c("", "Coefficients:", .table_lines(data.frame(model = co$group, term = co$term, estimate = .num(co$estimate, 4L),
                                                                    se = .num(co$se, 4L), stringsAsFactors = FALSE))),
    "", paste0("Area under the curve", if (x@B > 0L) paste0(" (", .pct(x@level), " intervals)"), ":"), .table_lines(tab),
    if (length(x@notes)) c("", paste0("Note: ", x@notes)))
}
S7::method(print, SurvXROCReg) <- function(x, ...) { cat(.rr_lines(x), sep = "\n"); invisible(x) }
S7::method(summary, SurvXROCReg) <- function(object, ...) object
S7::method(as.data.frame, SurvXROCReg) <- function(x, row.names = NULL, optional = FALSE, what = c("auc", "curves", "coefficients", "at"), ...) {
  what <- match.arg(what)
  out <- switch(what, auc = x@auc, curves = x@curves, coefficients = x@coefficients, at = x@at)
  if (is.null(out)) stop("the covariate-adjusted curve has no ", what, call. = FALSE)
  out
}
S7::method(coef, SurvXROCReg) <- function(object, ...) {
  co <- object@coefficients
  if (is.null(co)) stop("the covariate-adjusted curve has no coefficients", call. = FALSE)
  stats::setNames(co$estimate, paste0(co$group, ": ", co$term))
}
S7::method(confint, SurvXROCReg) <- function(object, parm, level, ...) {
  if (!missing(level) && !identical(level, object@level)) stop("the intervals were computed at level ", object@level, "; call roc_reg(level = ", level, ")", call. = FALSE)
  a <- object@auc
  m <- cbind(a$lower, a$upper)
  lab <- if (object@approach == "adjusted") "adjusted" else .rr_at_labels(object)[a$at]
  dimnames(m) <- list(if (object@approach == "survival") paste0(lab, " (time ", format(a$time, trim = TRUE), ")") else lab, c("lower", "upper"))
  if (missing(parm)) m else .sx_parm_rows(m, parm, "row")
}
S7::method(predict, SurvXROCReg) <- function(object, newdata, ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "roc_reg()", NULL)
  if (object@approach == "adjusted") stop("the covariate-adjusted curve is one curve for all covariate values; use as.data.frame(object, what = \"curves\")", call. = FALSE)
  if (missing(newdata) || !is.data.frame(newdata) || !nrow(newdata)) stop("predict() needs newdata, a data frame of covariate values", call. = FALSE)
  s <- object@settings
  Zn <- .rr_design(object@data, newdata)
  q <- .rr_fit(object@data, s, Zn)
  nz <- nrow(Zn); nt <- length(s$times); ng <- length(s$fpr)
  list(auc = .df(list(at = rep(seq_len(nz), each = nt), time = rep(s$times, nz), auc = q$auc)),
       curves = .df(list(at = rep(seq_len(nz), each = nt * ng), time = rep(rep(s$times, each = ng), nz), fpr = rep(s$fpr, nz * nt), sensitivity = q$sens)))
}

# one curve per covariate value (and time)
.rr_plot_data <- function(x, time, band, legend, reference, col, lty, lwd) {
  if (!isTRUE(band) && !isFALSE(band)) stop("band must be TRUE or FALSE", call. = FALSE)
  d <- x@curves; a <- x@auc
  if (x@approach == "survival") {
    tm <- x@settings$times
    if (is.null(time)) time <- if (nrow(x@at) > 1L) tm[length(tm)] else tm
    if (anyNA(match(time, tm))) stop("time must be one of: ", paste(format(tm), collapse = ", "), call. = FALSE)
    d <- d[d$time %in% time, , drop = FALSE]; a <- a[a$time %in% time, , drop = FALSE]
  } else if (!is.null(time)) stop("a binary outcome has no time", call. = FALSE)
  base <- if (x@approach == "adjusted") "adjusted" else .rr_at_labels(x)[a$at]
  if (x@approach == "survival" && length(time) > 1L) base <- paste0("time ", format(a$time, trim = TRUE))
  lab <- paste0(base, " (AUC ", .num(a$auc, 3L), ")")
  d$group <- factor(lab[match(paste(d$at, d$time), paste(a$at, a$time))], levels = lab)
  K <- length(lab)
  list(data = d, labels = lab, banded = band && x@B > 0L, time = time,
       col = rep_len(if (is.null(col)) .roc_col[(seq_len(K) - 1L) %% 6L + 1L] else col, K),
       lty = rep_len(if (is.null(lty)) (seq_len(K) - 1L) %% 6L + 1L else lty, K), st = .roc_style(legend, reference, col, lty, lwd))
}
.rr_text <- function(x, time) list(
  title = if (x@approach == "adjusted") "Covariate-adjusted ROC curve"
          else if (x@approach == "survival") paste0("Time-dependent ROC curves", if (length(time) == 1L) paste0(" at time ", format(time)))
          else "Covariate-specific ROC curves",
  sub = paste0(.rr_approach[[x@approach]], "; marker ", x@settings$marker), xlab = "1 - specificity", ylab = "sensitivity")
.rr_caption <- function(x, p) paste0("The dotted diagonal is no separation.", if (p$banded) paste0(" Shaded: pointwise ", .pct(x@level), " bootstrap intervals."))

S7::method(plot, SurvXROCReg) <- function(x, time = NULL, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                                          band = TRUE, legend = TRUE, reference = TRUE, col = NULL, lty = NULL, lwd = 2, ...) {
  .sx_check_args()
  p <- .rr_plot_data(x, time, band, legend, reference, col, lty, lwd)
  cap <- if (inherits(caption, "sx_auto")) .rr_caption(x, p) else caption
  lb <- .sx_override(.rr_text(x, p$time), title, subtitle, xlab, ylab)
  ln <- if (is.null(cap)) character(0) else strwrap(cap, 90)
  sub <- if (is.null(lb$sub)) character(0) else strwrap(lb$sub, 80)
  leg_plan <- if (p$st$legend) .sx_legend_plan(p$labels, 0.8) else list(lines = 0)
  op <- graphics::par(mar = c(max(6.4, 4.8 + 0.9 * length(ln)) + leg_plan$lines, 4.2, 3 + 0.9 * length(sub), 1)); on.exit(graphics::par(op))
  str_or <- function(v) if (is.null(v)) "" else v
  .sx_canvas(list(...), NA, xlim = c(0, 1), ylim = c(0, 1), xlab = str_or(lb$xlab), ylab = str_or(lb$ylab), asp = 1)
  if (p$st$reference) graphics::abline(0, 1, lty = 3, col = "grey50")
  for (k in seq_along(p$labels)) {
    r <- p$data[p$data$group == p$labels[k], , drop = FALSE]
    if (p$banded) {
      b <- r[is.finite(r$lower) & is.finite(r$upper), , drop = FALSE]
      graphics::polygon(c(b$fpr, rev(b$fpr)), c(b$lower, rev(b$upper)), col = grDevices::adjustcolor(p$col[k], alpha.f = 0.18), border = NA)
    }
    graphics::lines(r$fpr, r$sensitivity, col = p$col[k], lty = p$lty[k], lwd = p$st$lwd)
  }
  if (p$st$legend) .sx_legend_below(p$labels, col = p$col, lty = p$lty, lwd = p$st$lwd, cex = 0.8)
  .sx_title(lb$title, line = 0.6 + 0.9 * length(sub))
  for (i in seq_along(sub)) graphics::mtext(sub[i], side = 3, line = 0.2 + 0.9 * (length(sub) - i), cex = 0.75, col = "grey30")
  for (i in seq_along(ln)) graphics::mtext(ln[i], side = 1, line = 4.1 + 0.9 * (i - 1L), cex = 0.7, col = "grey30", adj = 0)
  invisible(x)
}

S7::method(.autoplot_generic, SurvXROCReg) <- function(object, time = NULL, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                                                       caption = .sx_auto, band = TRUE, legend = TRUE, reference = TRUE, col = NULL, lty = NULL, lwd = 2, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  p <- .rr_plot_data(object, time, band, legend, reference, col, lty, lwd)
  cap <- if (inherits(caption, "sx_auto")) .rr_caption(object, p) else caption
  lb <- .sx_override(.rr_text(object, p$time), title, subtitle, xlab, ylab)
  gg <- function(nm) getExportedValue("ggplot2", nm)
  aes <- gg("aes")
  b <- p$data[is.finite(p$data$lower) & is.finite(p$data$upper), , drop = FALSE]
  gg("ggplot")(p$data, aes(x = .data$fpr, y = .data$sensitivity, colour = .data$group, linetype = .data$group)) +
    (if (p$banded) gg("geom_ribbon")(data = b, mapping = aes(x = .data$fpr, ymin = .data$lower, ymax = .data$upper, fill = .data$group), inherit.aes = FALSE, alpha = 0.18)) +
    (if (p$banded) gg("scale_fill_manual")(values = stats::setNames(p$col, p$labels), guide = "none")) +
    (if (p$st$reference) gg("geom_abline")(slope = 1, intercept = 0, linetype = 3, colour = "grey50")) +
    gg("geom_path")(linewidth = .sx_ew("mul", p$st$lwd, 0.45)) + gg("coord_equal")(xlim = c(0, 1), ylim = c(0, 1)) +
    gg("scale_colour_manual")(values = stats::setNames(p$col, p$labels), name = NULL) +
    gg("scale_linetype_manual")(values = stats::setNames(p$lty, p$labels), name = NULL) +
    gg("labs")(title = lb$title, subtitle = if (!is.null(lb$sub)) paste(strwrap(lb$sub, 60), collapse = "\n"), x = lb$xlab, y = lb$ylab,
               caption = if (!is.null(cap)) paste(strwrap(cap, 72), collapse = "\n")) +
    gg("theme_minimal")(base_size = 12) + gg("theme")(legend.position = if (p$st$legend) "bottom" else "none", legend.direction = "vertical")
}
