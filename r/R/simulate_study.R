# Simulation studies: expand_scenarios() and sim_study() (stage SIM4; docs/SIMULATE_DESIGN.md, section 5). The performance measures and
# the seeds of the replicates are computed by the core (survcore/simulate_study.hpp); this file runs the scenarios and lays out results.

#' Scenarios of a simulation study from the combinations of factors
#'
#' \code{expand_scenarios()} builds one argument list of \code{\link{sim_surv}} for every combination of the stated alternatives.
#'
#' \strong{Use it when} a study varies several factors, such as sample size, effect and censoring.
#'
#' \strong{Use something else when} the scenarios are few: write them as a named list.
#'
#' @param ... named alternatives, each a vector or a list; names inside a list label its elements.
#' @param fixed arguments of \code{sim_surv()} added to every scenario.
#' @param build a function of the varying values that returns arguments of \code{sim_surv()}; without it the names of \code{...}
#' are taken as arguments of \code{sim_surv()}.
#' @return A named list of class \code{sx_scenarios} with the table of factors in the attribute \code{"factors"}.
#' @section Messages and common problems:
#' \code{'build' must return a named list}: return the arguments of \code{sim_surv()} by name.
#' @references
#' Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. \emph{Statistics in
#' Medicine} 38:2074-2102.
#'
#' All references: \code{sx_references("expand_scenarios")}.
#' @seealso \code{\link{sim_study}}
#' @examples
#' names(expand_scenarios(n = c(100, 500), tau = c(5, 10)))
#' @export
expand_scenarios <- function(..., fixed = list(), build = NULL) {
  .sx_check_args()
  args <- list(...)
  if (!length(args) || is.null(names(args)) || any(!nzchar(names(args))))
    stop("expand_scenarios() needs named arguments, each a vector or a list of alternatives, for example expand_scenarios(n = c(200, 500))", call. = FALSE)
  if (!is.list(fixed) || is.data.frame(fixed) || (length(fixed) && is.null(names(fixed)))) stop("'fixed' must be a named list of arguments of sim_surv()", call. = FALSE)
  if (!is.null(build) && !is.function(build)) stop("'build' must be a function of the varying arguments that returns the arguments of sim_surv()", call. = FALSE)
  alt <- lapply(args, function(a) if (is.list(a)) a else as.list(a))
  if (any(!lengths(alt))) stop("every argument of expand_scenarios() needs at least one alternative", call. = FALSE)
  lab <- lapply(alt, function(a) {
    own <- if (is.null(names(a))) rep("", length(a)) else names(a)
    vapply(seq_along(a), function(i) if (nzchar(own[i])) own[i] else if (is.atomic(a[[i]]) && length(a[[i]]) == 1L) format(a[[i]]) else paste0("#", i), "")
  })
  grid <- expand.grid(lapply(alt, seq_along), KEEP.OUT.ATTRS = FALSE)
  out <- lapply(seq_len(nrow(grid)), function(r) {
    value <- lapply(names(alt), function(v) alt[[v]][[grid[r, v]]])
    names(value) <- names(alt)
    one <- if (is.null(build)) value else do.call(build, value)
    if (!is.list(one) || is.null(names(one))) stop("'build' must return a named list of arguments of sim_surv()", call. = FALSE)
    c(one, fixed[setdiff(names(fixed), names(one))])
  })
  factors <- as.data.frame(lapply(stats::setNames(names(alt), names(alt)), function(v) factor(lab[[v]][grid[[v]]], levels = unique(lab[[v]]))), optional = TRUE)
  names(out) <- vapply(seq_len(nrow(grid)), function(r) paste(paste0(names(alt), "=", vapply(names(alt), function(v) lab[[v]][grid[r, v]], "")), collapse = ", "), "")
  structure(out, factors = factors, class = c("sx_scenarios", "list"))
}

.study_scenarios <- function(s) {
  if (is.data.frame(s)) s <- lapply(seq_len(nrow(s)), function(r) lapply(s, function(col) if (is.list(col)) col[[r]] else col[r]))
  else if (is.list(s) && !is.null(s$causes)) s <- list(s)
  if (!is.list(s) || !length(s) || !all(vapply(s, function(z) is.list(z) && !is.null(z$causes), NA)))
    stop("'scenarios' must be a list of argument lists of sim_surv() (each with 'causes'), the result of expand_scenarios() or one argument list", call. = FALSE)
  s <- unclass(s)
  attr(s, "factors") <- NULL
  if (is.null(names(s))) names(s) <- rep("", length(s))
  empty <- !nzchar(names(s))
  names(s)[empty] <- paste0("scenario ", which(empty))
  if (anyDuplicated(names(s))) stop("the names of 'scenarios' must be distinct", call. = FALSE)
  bad <- unique(unlist(lapply(s, function(z) intersect(names(z), c("seed", "rng")))))
  if (length(bad)) stop("a scenario must not set ", paste(sQuote(bad), collapse = " and "), ": sim_study() gives every replicate its own seed", call. = FALSE)
  s
}

.study_fits <- c("cox", "fg", "csc", "parsurv", "directcif", "cure", "turnbull", "km", "aj", "cifreg_binom", "pseudo_glm", "rmst", "logrank_test", "gray_test")

# the targets that a method of the package can give; type = of pseudo_glm() decides which measure it models
.study_gives <- function(method) {
  kind <- method$fit
  if (kind %in% c("logrank_test", "gray_test")) return("test")
  c(if (!(kind %in% c("km", "aj", "turnbull", "rmst"))) "coef", if (!(kind %in% c("km", "aj", "rmst", "cifreg_binom", "pseudo_glm"))) "loglik",
    if (kind %in% c("cox", "parsurv", "cure", "km", "turnbull")) "survival",
    if (kind %in% c("fg", "csc", "directcif", "aj", "cifreg_binom")) "cif",
    if (kind %in% c("rmst", "parsurv")) "rmst",
    if (kind == "pseudo_glm") switch(as.character((method$type %||% "cuminc")[1L]), cuminc = "cif", survival = "survival", rmst = "rmst"))
}
# before the first replicate: a method that gives none of the targets, and a target that no method gives, have no rows in the tables: said in a warning;
# a study without any result stops
.study_check_targets <- function(methods, targets) {
  own <- methods[!vapply(methods, is.function, NA)]
  if (any(vapply(targets, is.function, NA)) || !length(own)) return(invisible(TRUE))
  asked <- unlist(targets); quoted <- function(v) paste0("\"", v, "\"", collapse = ", ")
  gives <- lapply(own, .study_gives)
  none <- names(own)[!vapply(gives, function(g) any(asked %in% g), NA)]
  said <- vapply(none, function(m) paste0("method '", m, "' (", own[[m]]$fit, "()", if (own[[m]]$fit == "pseudo_glm" && !is.null(own[[m]]$type)) paste0(", type = \"", own[[m]]$type, "\""),
                                          ") gives ", quoted(gives[[m]])), "")
  if (length(none) == length(methods))
    stop("no method gives any of the targets asked (", quoted(asked), "): ", paste(said, collapse = "; "), ". Name another target, or give a function of (fit, truth) as a target", call. = FALSE)
  if (length(none)) warning("the tables have no rows of ", paste(said, collapse = "; "), ", not the targets asked (", quoted(asked), ")", call. = FALSE)
  lost <- asked[!(asked %in% unlist(gives))]
  if (length(lost) && length(own) == length(methods)) warning("no method gives the target ", quoted(lost), ": the tables have no rows of it", call. = FALSE)
  invisible(TRUE)
}
# the positions, among the times of the truth, of the times at which a model of fixed times was fitted (cifreg_binom(), pseudo_glm())
.study_fixed_times <- function(fitted, known, kind, arg, truth) {
  at <- which(known %in% fitted)
  if (!length(at)) {
    say <- function(v) paste(format(v, trim = TRUE), collapse = ", ")
    stop("method \"", kind, "\" is a model of the time", if (length(fitted) > 1L) "s", " ", say(fitted), " only, and the truth of the scenario is known at ", say(known),
         ": give '", arg, "' of the method and '", truth, "' of the scenario (or of sim_study()) a time in common", call. = FALSE)
  }
  at
}

.study_methods <- function(m) {
  if (is.function(m)) m <- list(method = m)
  if (!is.list(m) || !length(m)) stop("'methods' must be a named list: each element list(fit = \"cox\", formula = ...) or a function of the data", call. = FALSE)
  if (!is.null(m$fit)) m <- list(m)
  if (is.null(names(m))) names(m) <- rep("", length(m))
  for (i in seq_along(m)) {
    z <- m[[i]]
    if (!is.function(z) && (!is.list(z) || !is.character(z$fit) || length(z$fit) != 1L || !(z$fit %in% .study_fits)))
      stop("method ", i, ": give a function of the data, or a list with fit = one of ", paste0("\"", .study_fits, "\"", collapse = ", "), call. = FALSE)
    if (!nzchar(names(m)[i])) names(m)[i] <- if (is.function(z)) paste0("method ", i) else z$fit
  }
  if (anyDuplicated(names(m))) stop("the names of 'methods' must be distinct", call. = FALSE)
  m
}

.study_row <- function(target, term, estimate, se = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, truth = NA_real_, null = NA_real_) {
  n <- length(term)
  if (!n) return(NULL)
  f <- function(v) rep_len(as.double(v), n)
  data.frame(target = rep_len(target, n), term = as.character(term), estimate = f(estimate), se = f(se), lower = f(lower), upper = f(upper),
             p = f(p), truth = f(truth), null = f(null))
}

# the coefficients of cause k of the generator when they are the truth for the fitted model; NULL when the model is on another scale, so
# that no number is compared with a quantity it does not estimate
.study_coef_truth <- function(sim, method, k) {
  spec <- sim@settings$spec
  if (is.null(spec)) return(NULL)
  causes <- spec$causes
  if (!all(vapply(causes, is.list, NA)) || any(c("baseline", "formula", "scale", "rate") %in% names(causes))) causes <- list(causes)
  if (k > length(causes)) return(NULL)
  cz <- causes[[k]]
  if (is.null(cz$formula) || is.null(cz$coef) || !is.null(cz$tt) || !is.null(cz$anc) || !is.null(spec$cure) || !is.null(spec$frailty)) return(NULL)
  bl <- if (is.null(cz$baseline)) "weibull" else cz$baseline
  default_scale <- function(b) if (b %in% c("lognormal", "loglogistic", "gengamma")) "AFT" else "PH"
  sc <- if (is.null(cz$scale)) default_scale(bl) else cz$scale
  fit <- method$fit
  semi <- fit == "cox" || (fit == "csc" && (is.null(method$baseline) || identical(method$baseline, "cox")))
  par <- fit == "parsurv" || (fit == "csc" && !semi)
  ok <- if (semi) sc == "PH" else if (fit == "fg") sc == "subdistribution" && k == 1L else if (par) {
    mb <- if (is.null(method$baseline)) "weibull" else method$baseline
    ms <- if (is.null(method$scale)) default_scale(mb) else method$scale
    identical(mb, bl) && identical(ms, sc)
  } else FALSE
  if (!ok) return(NULL)
  b <- unlist(cz$coef)
  if (is.null(names(b))) {
    nm <- colnames(stats::model.matrix(cz$formula, sim@data))
    nm <- nm[nm != "(Intercept)"]
    if (length(nm) != length(b)) return(NULL)
    names(b) <- nm
  }
  b
}

# the true values of coefficients or user terms: a named numeric vector, a list of them by scenario name, or a function of the simulation
.study_check_truth <- function(truth) {
  named <- function(x) is.numeric(x) && length(x) && !is.null(names(x)) && all(nzchar(names(x))) && !anyNA(x)
  if (is.null(truth) || is.function(truth) || named(truth)) return(invisible(TRUE))
  if (is.list(truth) && !is.data.frame(truth) && length(truth) && !is.null(names(truth)) && all(vapply(truth, function(z) named(z) || is.function(z), NA))) return(invisible(TRUE))
  stop("truth must be a named vector of numbers, a list of named vectors by scenario name, a function of the sim_surv() result, or NULL", call. = FALSE)
}

.study_user_truth <- function(truth, sim, scenario) {
  if (is.null(truth)) return(NULL)
  if (is.function(truth)) return(truth(sim))
  if (is.list(truth)) return(unlist(truth[[scenario]]))
  truth
}

# estimates of one fitted object for the requested targets
.study_extract <- function(fit, method, targets, sim, scenario, cause, truth) {
  tr <- sim@truth
  user <- .study_user_truth(truth, sim, scenario)
  pick <- function(term, default) {
    out <- rep(NA_real_, length(term))
    for (src in list(default, user)) if (length(src)) { i <- match(term, names(src)); out[!is.na(i)] <- as.double(src)[i[!is.na(i)]] }
    out
  }
  kind <- method$fit
  # a model of one cause is compared with the truth of its own cause
  if (kind %in% c("fg", "cifreg_binom", "pseudo_glm") && "cause" %in% S7::prop_names(fit) && length(fit@cause)) cause <- as.integer(fit@cause)
  parametric <- kind == "csc" && !is.null(method$baseline) && !identical(method$baseline, "cox")
  out <- list()
  for (target in targets) {
    add <- NULL
    if (is.function(target)) {
      add <- .study_from_user(target(fit, tr), "user", user)
    } else if (kind %in% c("logrank_test", "gray_test")) {
      if (target == "test") add <- .study_row("test", kind, fit$statistic, p = fit$p.value)
    } else if (target == "loglik") {
      add <- .study_row("loglik", "loglik", tryCatch(as.double(stats::logLik(fit)), error = function(e) NA_real_))
    } else if (target == "coef") {
      if (!(kind %in% c("km", "aj", "turnbull", "rmst"))) {
        obj <- if (kind == "csc") fit@models[[cause]] else fit
        plain <- is.list(obj) && !S7::S7_inherits(obj)      # the cause-specific Cox models of csc() are lists
        b <- if (plain) obj$coefficients else stats::coef(obj)
        if (length(b)) {
          v <- if (plain) obj$vcov else stats::vcov(obj)
          se <- .sx_ew("sqrt", as.double(v[cbind(seq_along(b), seq_along(b))]))
          add <- .study_row("coef", names(b), b, se = se, truth = pick(names(b), .study_coef_truth(sim, method, cause)),
                            null = ifelse(names(b) == "(Intercept)" | startsWith(names(b), "log("), NA_real_, 0))   # no test of a baseline parameter
        }
      }
    } else if (target != "test") {
      if (is.null(tr$times)) stop("target \"", target, "\" needs the truth of the scenario: give 'times' (and keep truth = TRUE)", call. = FALSE)
      times <- tr$times
      nr <- if (is.null(tr$at)) 1L else nrow(tr$at)
      gives <- target %in% .study_gives(method)
      if (target == "rmst" && gives && is.null(tr$rmst)) stop("target \"rmst\" needs 'tau_rmst' in the scenario", call. = FALSE)
      if (target == "cif" && gives && cause > dim(tr$cif)[3L]) stop("target \"cif\": the scenario has no cause ", cause, call. = FALSE)
      if (target == "rmst" && gives) {
        tau <- tr$tau_rmst
        term <- paste0("row ", seq_len(nr), ", tau=", format(tau))
        def <- stats::setNames(as.double(tr$rmst), term)
        if (kind == "rmst") {
          if (nr != 1L) stop("method \"rmst\" has no covariates: the truth must have one row", call. = FALSE)
          if (.sx_cmp("gt", .sx_ew("abs", .sx_ew("sub", method$tau, tau)), 1e-8))
            stop("method \"rmst\": 'tau' must equal the tau of the truth of the scenario (", format(tau), ")", call. = FALSE)
          add <- .study_row("rmst", term, fit[["rmst"]], se = fit[["se"]], truth = pick(term, def))
        } else if (kind == "pseudo_glm") {
          .study_fixed_times(fit@times, tau, kind, "times", "tau_rmst")
          add <- .study_row("rmst", term, as.double(stats::predict(fit, newdata = tr$at, times = tau)), truth = pick(term, def))
        } else add <- .study_row("rmst", term, as.double(stats::predict(fit, newdata = tr$at, times = tau, type = "rmst")), truth = pick(term, def))
      } else if (gives) {
        M <- if (target == "survival") tr$survival else matrix(tr$cif[, , cause], nr)
        if (kind %in% c("cifreg_binom", "pseudo_glm")) {
          at <- .study_fixed_times(if (S7::S7_inherits(fit, BinRegFit)) fit@horizon else fit@times, times, kind, if (kind == "pseudo_glm") "times" else "time", "times")
          M <- matrix(M, nr)[, at, drop = FALSE]
          times <- times[at]
        }
        term <- paste0("row ", rep(seq_len(nr), length(times)), ", t=", rep(format(times, trim = TRUE), each = nr))
        if (target == "cif") term <- paste0("cause ", cause, ", ", term)
        def <- stats::setNames(as.double(M), term)
        se <- lower <- upper <- NA_real_
        if (kind %in% c("km", "aj", "turnbull")) {
          if (nr != 1L) stop("method \"", kind, "\" has no covariates: the truth must have one row (give 'truth_at' of one row, or a scenario without covariates)", call. = FALSE)
          p <- stats::predict(fit, times = times)
          if (length(unique(p$group)) > 1L) stop("method \"", kind, "\" must be fitted without groups (formula ... ~ 1) to be compared with the truth", call. = FALSE)
          col <- if (kind == "aj") paste0(c("cif.", "se.", "lower.", "upper."), cause) else c("surv", "se", "lower", "upper")
          get <- function(nm) if (is.null(p[[nm]])) NA_real_ else p[[nm]]
          est <- get(col[1L]); se <- get(col[2L]); lower <- get(col[3L]); upper <- get(col[4L])
        } else {
          est <- if (target == "survival" && kind != "pseudo_glm") stats::predict(fit, newdata = tr$at, times = times, type = "survival")
                 else if (kind == "directcif" || parametric) stats::predict(fit, newdata = tr$at, times = times, cause = cause, se = TRUE)
                 else if (S7::S7_inherits(fit, BinRegJointFit)) stats::predict(fit, newdata = tr$at, times = times, cause = cause, se = TRUE)
                 else if (S7::S7_inherits(fit, BinRegFit)) stats::predict(fit, newdata = tr$at)
                 else if (kind %in% c("fg", "pseudo_glm")) stats::predict(fit, newdata = tr$at, times = times)
                 else stats::predict(fit, newdata = tr$at, times = times, cause = cause)
          if (is.list(est) && !is.null(est$se)) {      # directcif(): cif, se; parametric csc(): est, se, lower, upper
            se <- as.double(est$se)
            if (!is.null(est$lower)) { lower <- as.double(est$lower); upper <- as.double(est$upper) }
            est <- if (is.null(est$est)) est$cif else est$est
          }
          est <- as.double(est)
        }
        add <- .study_row(target, term, est, se = se, lower = lower, upper = upper, truth = pick(term, def))
      }
    }
    out[[length(out) + 1L]] <- add
  }
  do.call(rbind, out)
}

# the result of a user method or target: a data frame or list with term, estimate and optionally se, lower, upper, p, truth, null
.study_from_user <- function(r, target, user) {
  if (is.null(r)) return(NULL)
  if (is.numeric(r)) r <- list(term = names(r), estimate = unname(r))
  r <- as.list(r)
  est <- r$estimate
  term <- if (!is.null(r$term)) r$term else if (!is.null(names(est))) names(est) else if (length(est) > 1L) paste0("estimate ", seq_along(est)) else "estimate"
  if (is.null(est)) { est <- NA_real_; if (is.null(r$term)) term <- "test" }
  or <- function(v) if (is.null(v)) NA_real_ else v
  truth <- or(r$truth)
  if (all(is.na(truth)) && length(user)) truth <- as.double(user)[match(term, names(user))]
  .study_row(if (is.null(r$target)) target else r$target, term, est, se = or(r$se), lower = or(r$lower), upper = or(r$upper), p = or(r$p),
             truth = truth, null = or(r$null))
}

.study_fit <- function(method, data, level, cause) {
  if (is.function(method)) return(method(data))
  args <- method[setdiff(names(method), "fit")]
  kind <- method$fit
  if (!("time" %in% names(data)) && !(is.language(args$formula) && grepl("Interval", paste(deparse(args$formula[[2L]]), collapse = ""), fixed = TRUE)))
    stop("method \"", kind, "\" needs a column 'time', and the data of this scenario have none (interval-censored data have 'left' and 'right'); ",
         "fit them with turnbull() or parsurv() on Interval(left, right) ~ ..., or give a function of the data", call. = FALSE)
  if (is.language(args$formula) && grepl("Interval", paste(deparse(args$formula[[2L]]), collapse = ""), fixed = TRUE) && !all(c("left", "right") %in% names(data)))
    stop("method \"", kind, "\" is fitted to interval-censored data (columns 'left' and 'right'), and the data of this scenario are not; ",
         "use Event(time, status) ~ ... or give the scenario 'interval = list(visits = )'", call. = FALSE)
  own <- function() as.integer(data$status == cause)
  if (kind == "rmst") {
    if (is.null(args$tau)) stop("method \"rmst\" needs 'tau'", call. = FALSE)
    return(rmst(data$time, own(), args$tau))
  }
  if (kind %in% c("logrank_test", "gray_test")) {
    if (is.null(args$group)) stop("method \"", kind, "\" needs 'group', the name of a column of the data", call. = FALSE)
    args$group <- data[[args$group]]
    if (!is.null(args$strata)) args$strata <- data[[args$strata]]
    if (kind == "gray_test") args$cause <- cause
    return(do.call(kind, c(list(time = data$time, status = if (kind == "logrank_test") own() else data$status), args)))
  }
  if (is.null(args$formula)) stop("method \"", kind, "\" needs 'formula'", call. = FALSE)
  one_cause <- kind %in% c("fg", "directcif") || kind == "cifreg_binom" && is.null(args$exposure) ||
    kind == "pseudo_glm" && as.character((args$type %||% "cuminc")[1L]) %in% c("cuminc", "rmtl")
  if (one_cause && is.null(args$cause)) args$cause <- cause
  if (kind %in% c("km", "aj")) args$level <- level
  do.call(kind, c(args, list(data = data)))
}

# one replicate of one scenario: a data frame with one row per method, target and term (a failed method is a row with its message)
.study_one <- function(task, scenarios, methods, targets, times, truth_at, truth, cause, level, on_error) {
  args <- scenarios[[task$scenario]]
  if (!is.null(times) && is.null(args$times)) args$times <- times
  if (!is.null(truth_at) && is.null(args$truth_at)) args$truth_at <- truth_at
  args$seed <- task$seed
  args$rng <- task$rng
  head <- function(method, r, converged, seconds, error) {
    if (is.null(r)) r <- .study_row("none", NA_character_, NA_real_)
    cbind(data.frame(scenario = task$scenario, method = method, rep = task$rep), r,
          data.frame(converged = converged, seconds = seconds, error = error))
  }
  fail <- function(e) {
    if (identical(on_error, "stop")) stop("scenario '", task$scenario, "', replicate ", task$rep, ": ", conditionMessage(e), call. = FALSE)
    conditionMessage(e)
  }
  sim <- tryCatch(do.call(sim_surv, args), error = fail)
  if (is.character(sim)) return(do.call(rbind, lapply(names(methods), function(m) head(m, NULL, FALSE, NA_real_, paste("sim_surv():", sim)))))
  data <- as.data.frame(sim)
  do.call(rbind, lapply(names(methods), function(m) {
    method <- methods[[m]]
    started <- proc.time()[["elapsed"]]
    seconds <- NA_real_
    res <- tryCatch(withCallingHandlers({
      fit <- .study_fit(method, data, level, cause)
      seconds <- .sx_ew("sub", proc.time()[["elapsed"]], started)
      if (is.function(method)) {
        list(rows = .study_from_user(fit, "user", .study_user_truth(truth, sim, task$scenario)),
             converged = if (is.list(fit) && !is.null(fit$converged)) isTRUE(fit$converged) else TRUE)
      } else {
        list(rows = .study_extract(fit, method, targets, sim, task$scenario, cause, truth),
             converged = if (S7::S7_inherits(fit) && "converged" %in% S7::prop_names(fit)) all(fit@converged) else TRUE)
      }
    }, warning = function(w) invokeRestart("muffleWarning")), error = fail)
    if (is.character(res)) head(m, NULL, FALSE, seconds, res) else head(m, res$rows, res$converged, seconds, NA_character_)
  }))
}

#' Run a simulation study: scenarios of sim_surv() against estimation methods
#'
#' \code{sim_study()} generates data with \code{\link{sim_surv}} for every scenario and replicate, applies every method to them and
#' compares the estimates with the truth of the generator. The performance measures and their Monte Carlo standard errors are those
#' of Morris, White and Crowther (2019, Table 6).
#'
#' \strong{Use it when} the bias, precision, coverage, error rate, power or run time of estimators or tests is wanted under data
#' whose truth is known.
#'
#' \strong{Use something else when} one data set is wanted (\code{\link{sim_surv}}), a description of how it was made
#' (\code{\link{sim_describe}}), new outcomes from a fitted model (\code{\link{simulate_fit}}) or the sample size of a trial by
#' formula (\code{\link{sample_size_surv}}).
#'
#' @param scenarios the data-generating mechanisms: a named list of argument lists of \code{sim_surv()} (each with \code{causes}),
#' the result of \code{expand_scenarios()}, a data frame with one row per scenario, or one argument list. \code{seed} and \code{rng}
#' must not be set in a scenario.
#' @param methods a named list. An element is a list with \code{fit}, the name of a function of the package (\code{"cox"},
#' \code{"fg"}, \code{"csc"}, \code{"parsurv"}, \code{"directcif"}, \code{"cure"}, \code{"turnbull"}, \code{"km"}, \code{"aj"},
#' \code{"cifreg_binom"}, \code{"pseudo_glm"}, \code{"rmst"}, \code{"logrank_test"}, \code{"gray_test"}), and its arguments (tests:
#' \code{group} and \code{strata} name columns of the data); or a function of the data frame that returns \code{term},
#' \code{estimate} and optionally \code{se}, \code{lower}, \code{upper}, \code{p}, \code{truth}, \code{null} and \code{converged}.
#' @param nrep the number of replicates per scenario.
#' @param targets what is compared: any of \code{"coef"} (coefficients, with standard errors; of the cause \code{cause} for
#' \code{csc}), \code{"survival"}, \code{"cif"} (at the times and covariate rows of the truth), \code{"rmst"} (\code{parsurv} and
#' \code{rmst}), \code{"test"} and \code{"loglik"}, or functions of the fit and the truth that return the elements listed for a
#' user method. A target that a method does not estimate is left out for it, with a warning when the method gives none of the targets or no method gives the target; a study
#' in which no method gives any target stops before it starts. The argument does not act on user methods.
#' @param times,truth_at the times and covariate rows of the truth, given to every scenario that does not set its own.
#' @param truth the true values of coefficients or user terms: a named vector, a list of named vectors by scenario name, or a
#' function of the \code{sim_surv()} result. By default the truth of a coefficient is the coefficient of the generator when the
#' fitted model is on the same scale (proportional cause-specific hazards for \code{cox} and \code{csc}; proportional
#' subdistribution hazard for \code{fg}; the same family and scale for \code{parsurv}), without time-varying effects, frailty or
#' cure; otherwise it is missing and no bias is reported.
#' @param cause the cause of interest of competing-risks methods and targets.
#' @param alpha the level at which a p-value counts as a rejection.
#' @param level the level of the intervals.
#' @param seed,rng the seed of the study and the generator (see \code{\link{sim_surv}}). The seed of replicate \code{b} depends on
#' \code{seed} and \code{b} only, so that all scenarios use the same random numbers and a study can be extended by a larger
#' \code{nrep}.
#' @param workers the number of parallel R processes. The workers attach the packages that are attached in the session; objects of the
#' workspace are not copied to them, so with more than one worker the functions of a method or a scenario must not use such objects.
#' @param progress report the number of replicates run.
#' @param file a file in which the results are saved as the study runs. A later call with the same study continues from it.
#' @param on_error \code{"record"} (default): a failed fit is a row with its message; \code{"stop"}: the study stops.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An object of class \code{SurvXSimStudy} with slots \code{results} (one row per scenario, method, replicate, target and
#' term: \code{estimate}, \code{se}, \code{lower}, \code{upper}, \code{p}, \code{truth}, \code{converged}, \code{seconds},
#' \code{error}), \code{summary} (one row per scenario, method, target and term: \code{nsim}, \code{mean_estimate}, \code{bias},
#' \code{relative_bias}, \code{empirical_se}, \code{mse}, \code{rmse}, \code{mean_model_se}, \code{model_se_error_pct},
#' \code{coverage}, \code{be_coverage} (bias-eliminated), \code{rejection}, each with its \code{_mcse}, and \code{failures},
#' \code{converged}, \code{time_mean}, \code{time_min} in seconds) and \code{settings}. Methods: \code{print()},
#' \code{summary()} (the table of measures, with the failure messages in the attribute \code{"failures"}), \code{as.data.frame()}
#' (the replicate results), \code{plot()} and \code{autoplot()} with \code{type = "bias"}, \code{"coverage"}, \code{"rejection"} or
#' \code{"time"}, \code{target}, \code{term} and the texts \code{title}, \code{subtitle}, \code{xlab}, \code{ylab} (a string
#' replaces the default text, \code{NULL} removes it) and \code{caption} (a note under the figure, none by default) and the layer switches \code{legend}, \code{reference} (reference lines), \code{interval} (error bars) and \code{shade} (shaded ranges), which apply where the figure has that layer.
#' @section Interpreting the result:
#' \code{bias} is the mean of estimate minus truth on the scale of the term (a coefficient on the log scale, a probability for
#' survival). A bias smaller than about two Monte Carlo standard errors (\code{bias_mcse}) is not distinguishable from zero with
#' this number of replicates. \code{coverage} 0.95 with \code{coverage_mcse} 0.007 (1000 replicates) agrees with 95\% intervals.
#' \code{rejection} is the type I error when the truth is the null hypothesis and the power otherwise. In the figures the bars are
#' 95\% Monte Carlo intervals and the dashed line is zero bias, the nominal coverage or the level of the test.
#' @section Messages and common problems:
#' \code{a scenario must not set 'seed'}: remove it. \code{target "cif" needs the truth of the scenario}: give \code{times}.
#' \code{method "km" has no covariates}: give a truth of one row (\code{truth_at}). \code{'file' holds the results of another
#' study}: the scenarios, methods, targets, seed or generator changed.
#' \code{method "cifreg_binom" is a model of the time ... only}: give the \code{time} of the method and \code{times} of the study a time in common.
#' @section Works with:
#' The data frames of \code{sim_surv()} and the models named under \code{methods}. Intervals of curves are those of \code{km} and
#' \code{aj}, the limits that parametric \code{csc} returns and the Wald intervals of the standard errors of \code{directcif}; for \code{cox},
#' \code{parsurv}, \code{cure}, \code{fg} and semiparametric \code{csc} no coverage of curves is reported (a user method can
#' return \code{lower} and \code{upper}). \code{cifreg_binom} and \code{pseudo_glm} are models of chosen times: \code{"cif"} (for \code{pseudo_glm} the measure of its
#' \code{type}) is compared with the truth at the times of the fit that are also in \code{times}; \code{cifreg_binom} with \code{exposure} has standard errors and
#' coverage. A model of one cause is compared with the truth of its own cause. \code{coef()}, \code{predict()} and the evaluators are not defined for the result.
#' @section Validation:
#' The mean estimate, bias, relative bias, empirical and model-based standard error, mean squared error, coverage,
#' bias-eliminated coverage, rejection rate and their Monte Carlo standard errors agree with those of
#' \code{rsimsum::simsum()} (version 0.13.1) on the same replicates, with differences below \eqn{10^{-10}}
#' (\code{validation/oracle_tests}). The run times are not part of that comparison.
#' @references
#' Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. \emph{Statistics in
#' Medicine} 38:2074-2102.
#'
#' All references: \code{sx_references("sim_study")}.
#' @seealso \code{\link{sim_surv}}, \code{\link{sim_describe}}, \code{\link{expand_scenarios}}
#' @examples
#' sc <- expand_scenarios(n = c(100, 200), build = function(n) list(n = n,
#'         covariates = list(x = sim_normal()),
#'         causes = list(baseline = "weibull", rate = 0.1, shape = 1.2, formula = ~ x, coef = 0.5),
#'         censoring = cens_exponential(0.05)))
#' res <- sim_study(sc, list(cox = list(fit = "cox", formula = Event(time, status) ~ x)),
#'                  nrep = 20, seed = 1)
#' res                       # bias and coverage of the log hazard ratio
#' head(as.data.frame(res))  # the replicates
#' @export
sim_study <- function(scenarios, methods, nrep, targets = "coef", times = NULL, truth_at = NULL, truth = NULL, cause = 1L, alpha = 0.05,
                      level = 0.95, seed = NULL, rng = c("R", "core"), workers = 1L, progress = FALSE, file = NULL,
                      on_error = c("record", "stop")) {
  .sx_check_args()
  cl <- match.call(); rng <- match.arg(rng); on_error <- match.arg(on_error)
  .study_check_truth(truth)
  if (!is.null(truth_at) && !(is.data.frame(truth_at) && nrow(truth_at) && ncol(truth_at))) stop("truth_at must be a data frame of covariate values (one row each), or NULL", call. = FALSE)
  if (!is.null(times) && (!is.numeric(times) || !length(times) || !all(is.finite(times)) || any(times < 0) || is.unsorted(times))) stop("'times' must be increasing non-negative numbers", call. = FALSE)
  if (missing(scenarios) || missing(methods) || missing(nrep)) stop("sim_study() needs 'scenarios', 'methods' and 'nrep'", call. = FALSE)
  factors <- if (inherits(scenarios, "sx_scenarios")) attr(scenarios, "factors") else NULL
  scenarios <- .study_scenarios(scenarios)
  methods <- .study_methods(methods)
  whole <- function(v, name) if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v > .sx_int_max || v != round(v)) stop("'", name, "' must be one positive whole number", call. = FALSE)
  whole(nrep, "nrep"); whole(workers, "workers"); whole(cause, "cause")
  nrep <- as.integer(nrep); cause <- as.integer(cause); workers <- as.integer(workers)
  prob <- function(v, name) if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0 || v >= 1) stop("'", name, "' must be one number between 0 and 1", call. = FALSE)
  prob(alpha, "alpha"); prob(level, "level")
  if (is.function(targets)) targets <- list(targets)
  known <- c("coef", "survival", "cif", "rmst", "test", "loglik")
  if (!(is.character(targets) || is.list(targets) && !is.data.frame(targets)) || !length(targets))
    stop("'targets' must be among ", paste0("\"", known, "\"", collapse = ", "), " or functions of (fit, truth)", call. = FALSE)
  targets <- as.list(targets)
  for (t in targets) if (!is.function(t) && !(is.character(t) && length(t) == 1L && t %in% known))
    stop("'targets' must be among ", paste0("\"", known, "\"", collapse = ", "), " or functions of (fit, truth)", call. = FALSE)
  .study_check_targets(methods, targets)
  if (!is.null(file) && (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file))) stop("'file' must be one file name", call. = FALSE)
  signature <- paste(deparse(list(scenarios = scenarios, methods = methods, targets = targets, times = times, truth_at = truth_at,
                                  truth = truth, cause = cause, level = level), control = NULL), collapse = "\n")
  signature <- gsub("<(environment|bytecode): [^>]*>", "", signature)
  done <- NULL
  if (!is.null(file) && file.exists(file)) {
    saved <- tryCatch(suppressWarnings(readRDS(file)), error = function(e) NULL)
    if (!is.list(saved) || is.null(saved$signature)) stop("'file' exists and is not a result file of sim_study(): ", file, call. = FALSE)
    if (!identical(saved$signature, signature) || !identical(saved$rng, rng) || (!is.null(seed) && !identical(as.integer(seed), saved$seed)))
      stop("'file' holds the results of another study (scenarios, methods, targets, seed or rng differ); give another file name", call. = FALSE)
    seed <- saved$seed
    done <- saved$results
  }
  seed <- .resolve_seed(seed, rng)
  seeds <- .with_seed(seed, .C(SX_sim_seeds, nrep, as.double(seed), as.integer(!.seed_core(seed)), out = integer(nrep), rc = integer(1L), PACKAGE = "SurvX"))
  .sx_rc(seeds$rc, "sim_study()")
  seeds <- seeds$out
  tasks <- list()
  have <- if (is.null(done)) character(0) else paste(done$scenario, done$rep, sep = "\r")
  for (s in names(scenarios)) for (b in seq_len(nrep))
    if (!(paste(s, b, sep = "\r") %in% have)) tasks[[length(tasks) + 1L]] <- list(scenario = s, rep = b, seed = seeds[b], rng = rng)
  cluster <- NULL
  if (workers > 1L && length(tasks)) {
    cluster <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    # the workers attach the packages attached here, so that a formula or a function of a method finds what it finds with one worker
    parallel::clusterCall(cluster, function(p, k) {
      .libPaths(p); loadNamespace("SurvX")
      for (i in rev(k)) suppressPackageStartupMessages(library(i, character.only = TRUE))
      TRUE
    }, .libPaths(), .packages())
  }
  chunk <- if (is.null(file) && !isTRUE(progress)) length(tasks) else 10L * workers
  started <- 0L
  while (started < length(tasks)) {
    i <- seq.int(started + 1L, min(length(tasks), started + chunk))
    res <- if (is.null(cluster)) lapply(tasks[i], .study_one, scenarios, methods, targets, times, truth_at, truth, cause, level, on_error)
           else parallel::parLapply(cluster, tasks[i], .study_one, scenarios, methods, targets, times, truth_at, truth, cause, level, on_error)
    done <- rbind(done, do.call(rbind, res))
    started <- i[length(i)]
    if (!is.null(file)) {
      tmp <- paste0(file, ".tmp")
      saveRDS(list(signature = signature, seed = as.integer(seed), rng = rng, results = done), tmp)
      if (!file.copy(tmp, file, overwrite = TRUE)) stop("the results could not be written to ", file, call. = FALSE)
      unlink(tmp)
    }
    if (isTRUE(progress)) message("sim_study: ", started, " of ", length(tasks), " replicates run")
  }
  done <- done[done$rep <= nrep & done$scenario %in% names(scenarios), , drop = FALSE]
  done <- done[order(match(done$scenario, names(scenarios)), match(done$method, names(methods)), done$rep), , drop = FALSE]
  rownames(done) <- NULL
  SurvXSimStudy(model_call = cl, results = done, summary = .study_summary(done, level, alpha),
                settings = list(scenarios = names(scenarios), methods = names(methods), nrep = nrep, seed = as.integer(seed), rng = rng,
                                alpha = alpha, level = level, factors = factors, file = file))
}

.study_measures <- c("nsim", "mean_estimate", "n_truth", "bias", "bias_mcse", "relative_bias", "relative_bias_mcse", "empirical_se",
                     "empirical_se_mcse", "mse", "mse_mcse", "rmse", "rmse_mcse", "mean_model_se", "mean_model_se_mcse", "model_se_error_pct",
                     "model_se_error_pct_mcse", "coverage", "coverage_mcse", "be_coverage", "be_coverage_mcse", "rejection", "rejection_mcse",
                     "n_interval", "n_p", "n_se", "truth")

# one row per scenario, method, target and term; the failed replicates of a method count in 'failures' of all its rows
.study_summary <- function(res, level, alpha) {
  mkey <- paste(res$scenario, res$method, sep = "\r")
  per <- lapply(split(seq_len(nrow(res)), factor(mkey, levels = unique(mkey))), function(i) {
    first <- i[!duplicated(res$rep[i])]
    ok <- is.na(res$error[first])
    sec <- res$seconds[first][ok]
    sec <- sec[!is.na(sec)]
    list(replicates = length(first), failures = sum(!ok), converged = sum(res$converged[first] & ok),
         time_mean = if (length(sec)) .sx_reduce("mean", sec) else NA_real_, time_min = if (length(sec)) .sx_reduce("min", sec) else NA_real_)
  })
  has <- which(!is.na(res$term))
  key <- paste(res$scenario, res$method, res$target, res$term, sep = "\r")[has]
  groups <- split(has, factor(key, levels = unique(key)))
  rows <- lapply(groups, function(i) {
    out <- .C(SX_sim_performance, length(i), res$estimate[i], res$se[i], res$lower[i], res$upper[i], res$p[i], res$truth[i], res$null[i][1L],
              as.double(level), as.double(alpha), out = double(27L), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(out$rc, "sim_study()")
    v <- out$out
    v[is.nan(v)] <- NA_real_
    data.frame(scenario = res$scenario[i[1L]], method = res$method[i[1L]], target = res$target[i[1L]], term = res$term[i[1L]],
               as.list(stats::setNames(v, .study_measures)), per[[paste(res$scenario[i[1L]], res$method[i[1L]], sep = "\r")]])
  })
  # a method without any estimate still has its line
  lost <- setdiff(names(per), unique(mkey[has]))
  rows <- c(rows, lapply(lost, function(k) {
    w <- strsplit(k, "\r", fixed = TRUE)[[1L]]
    data.frame(scenario = w[1L], method = w[2L], target = NA_character_, term = NA_character_,
               as.list(stats::setNames(rep(NA_real_, length(.study_measures)), .study_measures)), per[[k]])
  }))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

S7::method(as.data.frame, SurvXSimStudy) <- function(x, ...) x@results
S7::method(summary, SurvXSimStudy) <- function(object, ...) {
  s <- object@summary
  failed <- unique(object@results[!is.na(object@results$error), c("scenario", "method", "rep", "error"), drop = FALSE])
  if (nrow(failed)) {
    tab <- table(paste(failed$method, failed$error, sep = ": "))
    attr(s, "failures") <- data.frame(failure = names(tab), replicates = as.integer(tab))
  }
  s
}
S7::method(print, SurvXSimStudy) <- function(x, ..., digits = 3L) {
  st <- x@settings
  cat("Simulation study: ", length(st$scenarios), " scenario(s), ", length(st$methods), " method(s), ", st$nrep, " replicates (seed ", st$seed,
      ", rng \"", st$rng, "\")\n", sep = "")
  s <- x@summary
  cols <- c("scenario", "method", "target", "term", "nsim", "bias", "bias_mcse", "empirical_se", "mean_model_se", "coverage", "rejection", "failures")
  cols <- cols[vapply(cols, function(v) !all(is.na(s[[v]])), NA)]
  if (length(st$scenarios) == 1L) cols <- setdiff(cols, "scenario")
  print(format(s[seq_len(min(nrow(s), 40L)), cols, drop = FALSE], digits = digits), row.names = FALSE)
  if (nrow(s) > 40L) cat("... ", nrow(s) - 40L, " more rows: summary(x)\n", sep = "")
  cat("bias_mcse: Monte Carlo standard error; coverage of ", format(.sx_ew("mul", st$level, 100)), "% intervals; rejection at level ",
      format(st$alpha), "\n", sep = "")
  bad <- unique(x@results[!is.na(x@results$error), c("scenario", "method", "rep"), drop = FALSE])
  if (nrow(bad)) cat(nrow(bad), " fit(s) failed; their messages: attr(summary(x), \"failures\")\n", sep = "")
  invisible(x)
}

# the data of a figure: one measure with its Monte Carlo interval, by scenario and method, one panel per target and term
.study_figure <- function(x, type, target, term, title, subtitle, xlab, ylab) {
  s <- x@summary
  col <- switch(type, bias = "bias", coverage = "coverage", rejection = "rejection", time = "time_mean")
  s <- s[!is.na(s[[col]]), , drop = FALSE]
  if (!is.null(target)) s <- s[s$target %in% target, , drop = FALSE]
  if (!is.null(term)) s <- s[s$term %in% term, , drop = FALSE]
  if (type == "time") s <- s[!duplicated(paste(s$scenario, s$method, sep = "\r")), , drop = FALSE]
  if (!nrow(s)) stop("there is nothing to plot: these results have no ", type, if (type %in% c("bias", "coverage")) " (no estimate with a known truth)", call. = FALSE)
  s$panel <- if (type == "time") "" else paste(s$target, s$term)
  panels <- unique(s$panel)
  if (length(panels) > 12L) stop(length(panels), " panels would be drawn: choose with 'target' and 'term'", call. = FALSE)
  s$y <- s[[col]]
  half <- if (type == "time") double(nrow(s)) else .sx_ew("mul", s[[paste0(col, "_mcse")]], rep(.sx_qnorm(0.975), nrow(s)))
  half[is.na(half)] <- 0
  s$ymin <- .sx_ew("sub", s$y, half); s$ymax <- .sx_ew("add", s$y, half)
  if (type %in% c("coverage", "rejection")) { s$ymin <- .sx_ew("pmax", s$ymin, 0); s$ymax <- .sx_ew("pmin", s$ymax, 1) }
  s$x <- match(s$scenario, x@settings$scenarios)
  s$method <- factor(s$method, levels = x@settings$methods)
  ref <- switch(type, bias = 0, coverage = x@settings$level, rejection = x@settings$alpha, time = NA_real_)
  caption <- switch(type, bias = "dashed line: no bias", coverage = paste0("dashed line: nominal ", format(ref)), rejection = paste0("dashed line: level ", format(ref)), time = "")
  lab <- list(title = switch(type, bias = "Bias", coverage = "Coverage of the intervals", rejection = "Rejection of the null hypothesis", time = "Time per fit"),
              sub = paste0(x@settings$nrep, " replicates", if (type != "time") paste0("; bars: 95% Monte Carlo intervals; ", caption)),
              xlab = if (length(x@settings$scenarios) > 1L) "Scenario" else "",
              ylab = switch(type, bias = "Bias (estimate minus truth)", coverage = "Proportion of intervals with the truth", rejection = "Proportion rejected", time = "Mean elapsed time (seconds)"))
  list(data = s, panels = panels, ref = ref, scenarios = x@settings$scenarios, lab = .sx_override(lab, title, subtitle, xlab, ylab))
}

.ss_plot_impl <- function(x, type = c("bias", "coverage", "rejection", "time"), target = NULL, term = NULL,
                                            title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  f <- .study_figure(x, match.arg(type), target, term, title, subtitle, xlab, ylab)
  nm <- length(x@settings$methods); ns <- length(f$scenarios); np <- length(f$panels)
  col <- rep_len(.okabe_ito, nm); pch <- rep_len(c(16L, 17L, 15L, 18L, 1L, 2L, 0L, 5L), nm)
  offset <- if (nm > 1L) .sx_ew("sub", .sx_ew("mul", .sx_ew("div", as.double(seq_len(nm) - 1L), nm - 1L), 0.4), rep(0.2, nm)) else 0
  ncol <- if (np > 1L) 2L + (np > 4L) else 1L
  old <- graphics::par(mfrow = c((np + ncol - 1L) %/% ncol, ncol), mar = c(if (ns > 3L) 9 else 5, 4.2, 2.2, 0.8), oma = c(2, 0, 3, 0))
  on.exit(graphics::par(old))
  labels <- if (ns > 1L) f$scenarios else ""
  for (panel in f$panels) {
    d <- f$data[f$data$panel == panel, , drop = FALSE]
    xpos <- .sx_ew("add", as.double(d$x), offset[as.integer(d$method)])
    ylim <- range(c(d$ymin, d$ymax, f$ref), finite = TRUE)
    .sx_canvas(list(...), xpos, d$y, type = "n", xlim = c(0.5, ns + 0.5), ylim = ylim, xaxt = "n", xlab = "", ylab = if (is.null(f$lab$ylab)) "" else f$lab$ylab)
    graphics::axis(1, at = seq_len(ns), labels = labels, cex.axis = 0.75, las = if (ns > 3L) 2L else 1L)
    if (!is.na(f$ref)) .sx_abline(h = f$ref, lty = 2, col = "grey40")
.sx_segi(xpos, d$ymin, xpos, d$ymax, col = col[as.integer(d$method)])
    graphics::points(xpos, d$y, col = col[as.integer(d$method)], pch = pch[as.integer(d$method)])
    .sx_mtext(f$lab$xlab, side = 1, line = if (ns > 3L) 7.8 else 3.6, cex = 0.7)
    if (np > 1L) graphics::mtext(panel, side = 3, line = 0.3, cex = 0.8)
  }
  .sx_mtext(f$lab$title, side = 3, line = 1.4, outer = TRUE, font = 2)
  .sx_mtext(f$lab$sub, side = 3, line = 0.2, outer = TRUE, cex = 0.8)
  if (nm > 1L) graphics::mtext(paste(c("circle", "triangle", "square", "diamond", "open circle", "open triangle", "open square", "open diamond")[seq_len(min(nm, 8L))],
                                     x@settings$methods[seq_len(min(nm, 8L))], sep = " = ", collapse = "   "), side = 1, line = 0.5, outer = TRUE, cex = 0.7)
  invisible(f$data)
}

S7::method(plot, SurvXSimStudy) <- function(
    x,
    type = c("bias", "coverage", "rejection", "time"),
    target = NULL,
    term = NULL,
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) .sx_plot_caption(caption, y_in = 0.15, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), function() .ss_plot_impl(x, type = type, target = target, term = term, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))


.ss_autoplot_impl <- function(object, type = c("bias", "coverage", "rejection", "time"), target = NULL, term = NULL,
                                                title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  f <- .study_figure(object, match.arg(type), target, term, title, subtitle, xlab, ylab)
  d <- f$data
  nm <- length(object@settings$methods)
  d$scenario <- factor(d$scenario, levels = f$scenarios)
  dodge <- ggplot2::position_dodge(width = 0.4)
  g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$scenario, y = .data$y, colour = .data$method, shape = .data$method))
  if (!is.na(f$ref)) g <- g + ggplot2::geom_hline(yintercept = f$ref, linetype = 2, colour = "grey40")
  g <- g + ggplot2::geom_linerange(ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax), position = dodge) +
    ggplot2::geom_point(position = dodge, size = 2) +
    ggplot2::scale_colour_manual(values = rep_len(.okabe_ito, nm), name = "Method") +
    ggplot2::scale_shape_manual(values = rep_len(c(16L, 17L, 15L, 18L, 1L, 2L, 0L, 5L), nm), name = "Method") +
    ggplot2::labs(title = f$lab$title, subtitle = f$lab$sub, x = f$lab$xlab, y = f$lab$ylab) +
    ggplot2::theme_bw() + ggplot2::theme(legend.position = "bottom")
  if (length(f$scenarios) > 3L) g <- g + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  if (length(f$panels) > 1L) g <- g + ggplot2::facet_wrap(~ panel, scales = "free_y")
  g
}

S7::method(autoplot, SurvXSimStudy) <- function(
    object,
    type = c("bias", "coverage", "rejection", "time"),
    target = NULL,
    term = NULL,
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) {
  .sx_check_args()
  .sx_autoplot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), g = .ss_autoplot_impl(object, type = type, target = target, term = term, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))
}

