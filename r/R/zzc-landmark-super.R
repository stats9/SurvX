# Landmark supermodel on stacked landmark data (ADR-016): data stacking in the core (sc_landmark_stack), the model is fg().

# Stacks the landmark data sets and fits fg() with delayed entry at each landmark, censoring weights estimated within each
# landmark and variance clustered on the subject. Liu, Tang, Costantino and Chang (2019), arXiv:1904.09002, sec. 2.4 (stacking,
# delayed entry at s, administrative censoring at s + horizon, robust variance); van Houwelingen (2007) sec. 2, eqs. (19)-(22), and sec. 4 (supermodel); weights:
# Geskus (2011) / Zhang, Zhang and Fine (2011) within each landmark (extension, ADR-016).
.landmark_super <- function(formula, data, landmarks, horizon, cause, landmark_effect, id, rtime, cl, dots, model = "fg") {
  if (missing(data) || !is.data.frame(data)) stop("landmark(model = \"", model, "\") needs `data`, a data frame", call. = FALSE)
  if (model == "binom" && is.null(horizon)) stop("landmark(model = \"binom\") needs `horizon`: the risk in (s, s + horizon] is modelled", call. = FALSE)
  bad <- c("weights", "censoring_strata", "cluster", if (model == "csc") c("baseline", "cause_offset", "robust"), if (model == "binom") c("time", "cause"))
  if (model == "binom" && length(j <- intersect(names(dots), c("exposure", "effect", "modifiers", "constant", "threads"))))
    stop("landmark(model = \"binom\"): `", paste(j, collapse = "`, `"), "` belong", if (length(j) == 1L) "s", " to the joint model of all causes of cifreg_binom(), ",
         "which is not available for stacked landmark data; put the exposure into the formula", call. = FALSE)
  if (any(names(dots) %in% bad))
    stop("landmark(model = \"", model, "\"): `", paste(intersect(names(dots), bad), collapse = "`, `"),
         "` cannot be set: the censoring distribution is estimated within each landmark and the variance is clustered on the subject", call. = FALSE)
  own <- c(".lm_time", ".lm_status", ".lm_entry", ".lm_id", ".lm_s")            # columns of the stacked data
  if (length(taken <- intersect(own, names(data))))
    stop("landmark(model = \"", model, "\"): the column name `", taken[1L], "` of data is used for the stacked data; rename the column", call. = FALSE)
  .sx_need_formula(formula, "landmark()")
  asked <- formula
  # "." stands for the columns of the data of the user, not for those of the stacked data (which hold the outcome)
  if ("." %in% all.vars(formula)) formula <- stats::formula(stats::terms(formula, data = data[setdiff(names(data), c(if (is.character(id)) id, if (is.character(rtime)) rtime))], specials = c("strata", "cluster")))
  if (!is.null(landmark_effect)) {
    if (!inherits(landmark_effect, "formula") || length(landmark_effect) != 2L)
      stop("landmark_effect must be a one-sided formula in `s`, the landmark time, such as ~ s or ~ s + I(s^2)", call. = FALSE)
    if ("s" %in% names(data)) stop("landmark_effect uses the name `s` for the landmark time, but `data` has a column `s`: rename it", call. = FALSE)
    if (!("s" %in% all.vars(landmark_effect))) stop("landmark_effect must contain the landmark time `s`", call. = FALSE)
    if (length(setdiff(all.vars(landmark_effect), "s"))) stop("landmark_effect may contain only `s`", call. = FALSE)
  }
  long <- !is.null(id)
  if (!long && !is.null(rtime)) stop("rtime needs id: give the column that identifies the subject in the long data", call. = FALSE)
  if (long && is.null(rtime)) stop("id needs rtime: the column with the time of each measurement", call. = FALSE)
  nlm <- length(landmarks)
  if (!long) {
    f <- .sx_frame(formula, data, entry_ok = TRUE, what = paste0("landmark(model = \"", model, "\")"), specials_ok = TRUE, offset_ok = TRUE)
    if (!is.null(f$cluster)) stop("landmark(model = \"", model, "\"): cluster() cannot be used, the variance is clustered on the subject", call. = FALSE)
    if (ncol(f$X) < 1L && is.null(f$offset) && is.null(landmark_effect)) stop("at least one covariate or an offset() is needed", call. = FALSE)
    tm <- f$time; stt <- f$status; en <- f$entry
    na <- attr(f$mf, "na.action")
    src <- if (length(na)) seq_len(nrow(data))[-na] else seq_len(nrow(data))     # data row of each subject
    sid <- src
  } else {
    # covariates measured over time (long format): one outcome per subject, covariates at a landmark = last record with rtime <= s (LOCF)
    if (!is.character(id) || length(id) != 1L || !(id %in% names(data))) stop("id: the name of a column of data", call. = FALSE)
    if (!is.character(rtime) || length(rtime) != 1L || !(rtime %in% names(data))) stop("rtime: the name of a column of data", call. = FALSE)
    if (!is.numeric(data[[rtime]]) || any(!is.finite(data[[rtime]]))) stop("rtime must be numeric and finite", call. = FALSE)
    if (anyNA(data[[id]])) stop("id has missing values", call. = FALSE)
    y <- tryCatch(eval(formula[[2L]], data, .sx_specials_env(environment(formula))), error = function(e) stop(conditionMessage(e), call. = FALSE))
    if (!inherits(y, "SurvXEvent")) stop("the left-hand side of the formula must be Event(time, status)", call. = FALSE)
    y <- unclass(y)
    if (anyNA(y)) stop("the outcome has missing values", call. = FALSE)
    codes <- match(data[[id]], unique(data[[id]]))
    first <- match(seq_len(max(codes)), codes)
    for (j in seq_len(ncol(y))) if (any(.sx_cmp("ne", y[, j], y[first[codes], j])))
      stop("the outcome (time, status, entry) must be the same in every record of a subject", call. = FALSE)
    tm <- as.double(y[first, 1L]); stt <- as.integer(round(y[first, 2L])); en <- if (ncol(y) >= 3L) as.double(y[first, 3L])
    sid <- seq_along(first)
  }
  n <- length(tm)
  if (!(cause %in% stt)) stop("no events of cause ", cause, call. = FALSE)
  cap <- n * nlm
  r <- .C(SX_landmark_stack, as.integer(n), as.integer(!is.null(en)), if (is.null(en)) double(1) else en, tm, stt,
          as.integer(nlm), as.double(landmarks), as.double(if (is.null(horizon)) 0 else horizon),
          idx = integer(cap), lm = integer(cap), oe = double(cap), ot = double(cap), os = integer(cap), m = integer(1), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "landmark")
  k <- seq_len(r$m)
  if (long) {
    lr <- .C(SX_locf_rows, as.integer(nrow(data)), as.integer(codes - 1L), as.double(data[[rtime]]), as.integer(max(codes)), as.integer(length(k)),
             as.integer(r$idx[k]), as.double(r$oe[k]), row = integer(max(length(k), 1L)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(lr$rc, "last observation carried forward")
    have <- lr$row[seq_along(k)] >= 0L
    k <- k[have]; datarow <- lr$row[seq_along(have)][have] + 1L
  }
  per <- tabulate(r$lm[k] + 1L, nlm)
  if (any(per == 0L)) stop("landmark ", format(landmarks[which(per == 0L)[1L]]), ": no subject is under observation and event-free at this time", call. = FALSE)
  for (j in seq_len(nlm)) if (!any(r$os[k][r$lm[k] + 1L == j] == cause))
    stop("landmark ", format(landmarks[j]), ": no event of cause ", cause, " happens after this time", if (!is.null(horizon)) paste0(" and within the horizon ", format(horizon)), call. = FALSE)
  rows <- if (long) datarow else src[r$idx[k] + 1L]
  d2 <- data[rows, , drop = FALSE]
  d2$.lm_time <- r$ot[k]; d2$.lm_status <- r$os[k]; d2$.lm_entry <- r$oe[k]; d2$.lm_id <- sid[r$idx[k] + 1L]; d2$.lm_s <- r$oe[k]
  if (!is.null(landmark_effect)) d2$s <- r$oe[k]
  if (model == "binom") {
    # time since the landmark (no delayed entry: the subjects are event-free at s); a follow-up cut at the horizon is set to it exactly
    cut <- .sx_cmp("ge", r$ot[k], .sx_ew("add", r$oe[k], rep(horizon, length(k))))
    d2$.lm_time <- ifelse(cut, horizon, .sx_ew("sub", r$ot[k], r$oe[k]))
  }
  fenv <- environment(formula)
  rhs <- formula[[3L]]
  # the terms in s and their interactions with every ordinary term; strata() and offset() have no interaction with s
  rhs2 <- rhs
  if (!is.null(landmark_effect)) {
    eff <- call("(", landmark_effect[[2L]])
    tf <- stats::terms(formula, data = data, specials = "strata")
    lab <- attr(tf, "term.labels")
    if (length(is <- attr(tf, "specials")$strata)) lab <- lab[!(lab %in% rownames(attr(tf, "factors"))[is])]
    rhs2 <- call("+", rhs, eff)
    if (length(lab)) rhs2 <- call("+", rhs2, call(":", call("(", str2lang(paste(lab, collapse = " + "))), eff))
  }
  rhs2 <- call("+", rhs2, quote(cluster(.lm_id)))
  lhs2 <- if (model == "binom") quote(Event(.lm_time, .lm_status)) else quote(Event(.lm_time, .lm_status, entry = .lm_entry))
  f2 <- stats::as.formula(call("~", lhs2, rhs2), env = fenv)
  extras <- list(landmarks = as.double(landmarks), horizon = if (is.null(horizon)) NULL else as.double(horizon),
                 effect_text = if (is.null(landmark_effect)) NULL else paste(deparse(landmark_effect[[2L]], width.cutoff = 500L), collapse = ""),
                 n_subjects = length(unique(d2$.lm_id)), n_stacked = length(rows), stacked_per_landmark = as.integer(per))
  # the record holds the arguments of landmark() as given and those of the model that was fitted, not the names of the stacked data
  kept <- c("formula", "landmarks", "horizon", "landmark_effect", "id", "rtime")
  own <- lapply(stats::setNames(kept, kept), function(a) .set_value(switch(a, formula = asked, landmarks = as.double(landmarks), horizon = horizon,
                                                                            landmark_effect = landmark_effect, id = id, rtime = rtime)))
  finish <- function(fit) {
    s <- fit@settings
    drop <- c("formula", "weights", "censoring_strata", "time", "cause_offset", "robust", "baseline")
    s$args <- c(own, list(model = model, cause = as.integer(cause)), s$args[setdiff(names(s$args), c(drop, "cause"))])
    fit@settings <- s
    fit@model_call <- cl
    attr(fit@terms, "sx_formula") <- asked                        # update() changes the formula of the user, not that of the stacked data
    fit
  }
  if (model == "fg") {
    args <- c(list(formula = f2, data = d2, cause = cause, censoring_strata = ~ .lm_s), dots)
    if (is.null(args$variance)) args$variance <- "robust"
    fit <- finish(do.call(fg, args))
    return(do.call(LandmarkSuperFit, quote = TRUE, c(S7::props(fit), extras)))
  }
  if (model == "binom") {
    fit <- finish(do.call(cifreg_binom, c(list(formula = f2, data = d2, time = as.double(horizon), cause = cause, censoring_strata = ~ .lm_s), dots)))
    return(do.call(LandmarkSuperBinFit, quote = TRUE, c(S7::props(fit), extras[setdiff(names(extras), "horizon")])))
  }
  fit <- finish(do.call(csc, c(list(formula = f2, data = d2), dots)))
  do.call(LandmarkSuperCSCFit, quote = TRUE, c(S7::props(fit), extras, list(cause_interest = as.integer(cause))))
}

# the plain fit inside a landmark supermodel (same slots)
.landmark_extra_props <- c("landmarks", "horizon", "effect_text", "n_subjects", "n_stacked", "stacked_per_landmark", "cause_interest")
.landmark_as_fg <- function(x) {
  bin <- S7::S7_inherits(x, LandmarkSuperBinFit)
  cls <- if (bin) BinRegFit else if (S7::S7_inherits(x, LandmarkSuperCSCFit)) CSCFit else FineGrayFit
  drop <- if (bin) setdiff(.landmark_extra_props, "horizon") else .landmark_extra_props    # BinRegFit has its own `horizon`: the window
  do.call(cls, quote = TRUE, S7::props(x)[setdiff(names(S7::props(x)), drop)])
}

# The report of a supermodel: the landmark design first, then the report of the model on the stacked rows. Its lines that would read wrongly
# for stacked data (rows called subjects, functions that a supermodel does not have) are given in the terms of the landmark analysis.
.landmark_render <- function(x, level, detail) {
  bin <- S7::S7_inherits(x, LandmarkSuperBinFit); csc <- S7::S7_inherits(x, LandmarkSuperCSCFit)
  head <- c(paste0("Landmark supermodel (",
                   if (bin) paste0("direct binomial regression of the risk of cause ", x@cause, " in a window of length ", format(x@horizon))
                   else if (csc) "cause-specific Cox models on stacked landmark data"
                   else paste0("Fine-Gray model for cause ", x@cause, " on stacked landmark data"), ")"),
            paste0("Landmarks: ", paste(format(x@landmarks), collapse = ", "), if (!bin && !is.null(x@horizon)) paste0("; window ", format(x@horizon))),
            paste0("Subjects ", x@n_subjects, ", stacked rows ", x@n_stacked, " (per landmark: ", paste(x@stacked_per_landmark, collapse = ", "), ")"),
            if (!is.null(x@effect_text)) paste0("Landmark effect: ", x@effect_text, " (covariate effects and ", if (bin) "intercept" else "baseline",
                                                " vary with the landmark time s)"),
            paste0("Variance clustered on the subject (", if (csc) "robust" else x@variance, ")"), "")
  r <- .render(x, level, detail)
  for (k in list(c("^  (Subjects|Rows): ", "  Stacked rows: "),
                 c("^  Censoring groups: \\.lm_s ", "  Censoring groups: the landmarks "),
                 c("predict\\(\\) and cif_plot\\(\\) give absolute risks", "predict(fit, newdata, landmark) gives absolute risks"),
                 c("use predict\\(\\) for absolute risks", "use predict(fit, newdata, landmark) for absolute risks"),
                 c("predict\\(fit, newdata\\)", "predict(fit, newdata, landmark)")))
    r$text <- sub(k[1L], k[2L], r$text)
  r$text <- c(head, r$text[r$text != "Check proportional hazards with ph_test(fit)."])
  r
}
.landmark_print <- function(x, level = 0.95, ...) {
  cat(.landmark_render(x, level, FALSE)$text, sep = "\n")
  invisible(x)
}
.landmark_summary <- function(object, level = 0.95, ...) {
  r <- .landmark_render(object, level, TRUE)
  FitSummary(model_call = object@model_call, coefficients = estimates(object, level = level), tables = r$tables, text = r$text)
}
S7::method(print, LandmarkSuperFit) <- .landmark_print
S7::method(print, LandmarkSuperCSCFit) <- .landmark_print
S7::method(print, LandmarkSuperBinFit) <- .landmark_print
S7::method(summary, LandmarkSuperFit) <- .landmark_summary
S7::method(summary, LandmarkSuperCSCFit) <- .landmark_summary
S7::method(summary, LandmarkSuperBinFit) <- .landmark_summary

# Risk of cause `cause` in (landmark, landmark + times] for subjects event-free at the landmark:
# 1 - exp[-exp(lp) {Lambda(s + u) - Lambda(s-)}], eq. (4) of Liu et al. (2019), arXiv:1904.09002
S7::method(predict, LandmarkSuperFit) <- function(object, newdata, landmark, times = NULL, ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "a landmark supermodel", object@cause)
  if (missing(newdata) || is.null(newdata)) stop("newdata is needed: the covariate values at the landmark", call. = FALSE)
  if (missing(landmark) || !is.numeric(landmark) || length(landmark) != 1L || !is.finite(landmark) || landmark < 0)
    stop("landmark: one finite, non-negative landmark time", call. = FALSE)
  if (is.null(times)) times <- object@horizon
  if (is.null(times)) stop("times: the times since the landmark (no horizon was set in the fit)", call. = FALSE)
  if (!is.numeric(times) || anyNA(times) || any(times <= 0)) stop("times must be positive", call. = FALSE)
  if (landmark < min(object@landmarks) || landmark > max(object@landmarks))
    warning("landmark ", format(landmark), " is outside the landmarks of the fit (", format(min(object@landmarks)), " to ",
            format(max(object@landmarks)), "): the prediction extrapolates", call. = FALSE)
  if (!is.null(object@horizon) && any(times > object@horizon))
    warning("times beyond the horizon of the fit (", format(object@horizon), ") are extrapolated", call. = FALSE)
  nd <- as.data.frame(newdata)
  if (!is.null(object@effect_text)) nd$s <- landmark
  Xn <- .sx_newX(object, nd); nr <- nrow(Xn); nt <- length(times)
  at <- .sx_centred(object@X, object@coefficients, Xn); Xn <- at$Xn
  bh <- .fg_fit_baseline(object@time, object@status, at$X, object@coefficients, object@cause, object@entry, object@weights,
                         object@offset, object@strata, object@cens_group, object@entry_weights %||% "zhang", cens_z = object@cens_z, trunc_z = object@trunc_z)
  on <- .sx_newoffset(object, nd); sn <- .sx_newstrata(object, nd)
  sg <- if (is.null(sn)) rep(0L, nr) else as.integer(sn)
  out <- matrix(0, nr, nt, dimnames = list(NULL, paste0("t=", times)))
  abs_t <- .sx_ew("add", rep(landmark, nt), times)
  for (g in unique(sg)) {
    rows <- which(sg == g)
    b <- bh[bh$stratum == g, , drop = FALSE]
    before <- which(.sx_cmp("lt", b$time, landmark))
    h0 <- if (length(before)) b$cumhaz[max(before)] else 0                       # Lambda(s-)
    dH <- .sx_ew("sub", .step_at(b$time, b$cumhaz, abs_t, 0), rep(h0, nt))
    Xg <- Xn[rows, , drop = FALSE]
    r <- .C(SX_subdist_cif, as.integer(nrow(Xg)), as.integer(ncol(Xg)), .rm(Xg), as.integer(!is.null(on)),
            if (is.null(on)) double(1) else as.double(on[rows]), as.double(object@coefficients), as.integer(nt), as.double(dH),
            out = double(nrow(Xg) * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "prediction")
    out[rows, ] <- .matrix_rm(r$out, length(rows), nt)
  }
  out
}

S7::method(plot, LandmarkSuperFit) <- function(x, ...)
  stop("plot() is not defined for a landmark supermodel (its baseline is on the original time scale); use predict(fit, newdata, landmark, times)", call. = FALSE)

# ---- landmark supermodel with cause-specific Cox models ----
# Risk of cause `cause` in (landmark, landmark + times] among subjects event-free at the landmark from the cause-specific hazards:
# F(s -> s + u) = sum_{s < v <= s + u} S(v- | s) dLambda_cause(v | x), S(. | s) from the jumps after s of all causes
# (van Houwelingen 2007, sec. 2, eq. (24), applied in sec. 3; Benichou & Gail 1990 for the cumulative incidence from cause-specific hazards)
S7::method(predict, LandmarkSuperCSCFit) <- function(object, newdata, landmark, times = NULL, cause = NULL, ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "a landmark supermodel", NULL)
  if (missing(newdata) || is.null(newdata)) stop("newdata is needed: the covariate values at the landmark", call. = FALSE)
  if (missing(landmark) || !is.numeric(landmark) || length(landmark) != 1L || !is.finite(landmark) || landmark < 0)
    stop("landmark: one finite, non-negative landmark time", call. = FALSE)
  if (is.null(times)) times <- object@horizon
  if (is.null(times)) stop("times: the times since the landmark (no horizon was set in the fit)", call. = FALSE)
  if (!is.numeric(times) || anyNA(times) || any(times <= 0)) stop("times must be positive", call. = FALSE)
  cause <- if (is.null(cause)) object@cause_interest else as.integer(cause)
  if (length(cause) != 1L || is.na(cause) || cause < 1L || cause > object@K) stop("cause: an integer from 1 to ", object@K, call. = FALSE)
  if (landmark < min(object@landmarks) || landmark > max(object@landmarks))
    warning("landmark ", format(landmark), " is outside the landmarks of the fit (", format(min(object@landmarks)), " to ",
            format(max(object@landmarks)), "): the prediction extrapolates", call. = FALSE)
  if (!is.null(object@horizon) && any(times > object@horizon))
    warning("times beyond the horizon of the fit (", format(object@horizon), ") are extrapolated", call. = FALSE)
  nd <- as.data.frame(newdata)
  if (!is.null(object@effect_text)) nd$s <- landmark
  Xn <- .sx_newX(object, nd)
  offs <- if (.csc_has_offset(object)) lapply(seq_len(object@K), function(k) .csc_offset(object, k, nd)) else NULL
  out <- .csc_cif_general(object, Xn, .sx_newstrata(object, nd), .sx_ew("add", rep(landmark, length(times)), times), cause, offs, from = landmark)
  dimnames(out) <- list(NULL, paste0("t=", times))                              # times since the landmark, as the other supermodels
  out
}

S7::method(plot, LandmarkSuperCSCFit) <- function(x, ...)
  stop("plot() is not defined for a landmark supermodel; use predict(fit, newdata, landmark, times)", call. = FALSE)

# ---- landmark supermodel with direct binomial regression ----
# Model: P(T <= s + w, cause = k | event-free at s, x) = mu(x' beta [, s terms]), logit or cloglog link, fitted by cifreg_binom() on the stacked
# landmark data with the time counted from the landmark (Scheike, Zhang and Gerds 2008 for the estimating equation; van Houwelingen 2007 sec. 2 and 4 and
# Nicolaie et al. 2013 for the supermodel idea). The censoring distribution is estimated within each landmark and the variance sums the influence
# terms over the rows of a subject: an extension of the published equation, validated numerically.
# Risk in (landmark, landmark + horizon] of subjects event-free at the landmark: the inverse link of the linear predictor at the landmark
S7::method(predict, LandmarkSuperBinFit) <- function(object, newdata, landmark, type = c("risk", "lp"), ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "a landmark supermodel", object@cause, "times")
  type <- match.arg(type)
  if (missing(newdata) || is.null(newdata)) stop("newdata is needed: the covariate values at the landmark", call. = FALSE)
  if (missing(landmark) || !is.numeric(landmark) || length(landmark) != 1L || !is.finite(landmark) || landmark < 0)
    stop("landmark: one finite, non-negative landmark time", call. = FALSE)
  if (length(list(...)) && !is.null(list(...)$times))
    stop("times cannot be given: a direct binomial supermodel predicts the risk over the window of the fit (", format(object@horizon), "); fit another window to change it", call. = FALSE)
  if (landmark < min(object@landmarks) || landmark > max(object@landmarks))
    warning("landmark ", format(landmark), " is outside the landmarks of the fit (", format(min(object@landmarks)), " to ",
            format(max(object@landmarks)), "): the prediction extrapolates", call. = FALSE)
  nd <- as.data.frame(newdata)
  if (!is.null(object@effect_text)) nd$s <- landmark
  predict(.landmark_as_fg(object), nd, type = type)
}

S7::method(plot, LandmarkSuperBinFit) <- function(x, ...)
  stop("plot() is not defined for a landmark supermodel; use predict(fit, newdata, landmark)", call. = FALSE)
