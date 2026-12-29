# term_value(): the value of the terms of a fitted model. Orchestration only: every model is refitted by its public
# function with the formula changed, the folds and the paired differences of the measures come from compare_models() (the engine of
# S2), the likelihood-ratio tests from the existing helpers (.sx_nested, .frailty_lrt), the arithmetic from the core (project
# rule 1). Design: docs/R9_S4_S6_DESIGN.md. The combination of the pieces (which models are refitted, how the answers are combined)
# is an extension (project rule 10(c)): each ingredient has its source in sx_references("term_value").

SurvXTermValue <- S7::new_class("SurvXTermValue", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any,
    bases = S7::class_character,       # names of the fitted models the changes are measured against
    changes = S7::class_any,           # one row per base and change: what was changed, its group (model or design) and kind
    fit = S7::class_any,               # likelihood, parameters, AIC and BIC changes, likelihood-ratio test
    prediction = S7::class_any,        # change of the measures (cross-validated and apparent) with the paired difference
    inference = S7::class_any,         # estimates and standard errors of the other coefficients, without and with the change
    complexity = S7::class_any,        # number of parameters and of coefficients
    bootstrap = S7::class_any,         # percentile intervals of the change of AIC, or NULL
    comparison = S7::class_any,        # list of the ModelComparison objects (one per base), or NULL
    level = S7::class_numeric,
    folds = S7::class_integer,
    B = S7::class_integer,
    times = S7::class_numeric,
    cause = S7::class_integer,
    prediction_done = S7::class_logical,   # FALSE when the prediction block was switched off with prediction = FALSE
    n = S7::class_integer,
    notes = S7::class_character))

# ----------------------------------------------------------------------------------------------
# terms of a formula
# ----------------------------------------------------------------------------------------------
.tv_formula <- function(fit) {
  f <- attr(fit@terms, "sx_formula") %||% tryCatch(stats::formula(fit@terms), error = function(e) NULL)
  if (is.null(f) || !inherits(f, "formula")) stop("the model has no formula to change", call. = FALSE)
  f
}

# the factors of a term label "a:b:c" (colons inside brackets belong to the function call)
.tv_factors <- function(lab) {
  ch <- strsplit(lab, "", fixed = TRUE)[[1L]]
  depth <- 0L; cut <- integer(0)
  for (i in seq_along(ch)) {
    if (ch[i] %in% c("(", "[")) depth <- depth + 1L else if (ch[i] %in% c(")", "]")) depth <- depth - 1L
    else if (ch[i] == ":" && depth == 0L) cut <- c(cut, i)
  }
  if (!length(cut)) return(lab)
  substring(lab, c(1L, cut + 1L), c(cut - 1L, length(ch)))
}

.tv_kind <- function(lab) {
  if (grepl("^strata\\(", lab)) return("strata")
  if (grepl("^cluster\\(", lab)) return("cluster")
  if (grepl("^frailty\\(", lab)) return("frailty")
  if (grepl("^tt\\(", lab)) return("tt")
  if (grepl("^offset\\(", lab)) return("offset")
  if (length(.tv_factors(lab)) > 1L) return("interaction")
  if (grepl("\\(", lab)) return("form")
  "covariate"
}

# the terms of the formula as written: term labels and the offset() terms
.tv_terms <- function(f) {
  tt <- stats::terms(f)
  lab <- attr(tt, "term.labels")
  off <- attr(tt, "offset")
  if (length(off)) lab <- c(lab, vapply(off, function(i) paste(deparse(attr(tt, "variables")[[i + 1L]]), collapse = ""), ""))
  lab
}

# the term labels that contain `lab` as a proper part of their factors (marginality)
.tv_containing <- function(lab, all) {
  fa <- .tv_factors(lab)
  all[vapply(all, function(o) !identical(o, lab) && length(.tv_factors(o)) > length(fa) && all(fa %in% .tv_factors(o)), logical(1))]
}

.tv_drop_formula <- function(f, labs) {
  if (any(vapply(labs, .tv_kind, "") == "offset")) {
    # update.formula() cannot remove an offset() term: the formula is rebuilt from the labels that stay
    keep <- setdiff(.tv_terms(f), labs)
    g <- stats::reformulate(if (length(keep)) keep else "1", response = f[[2L]])
    environment(g) <- environment(f)
    return(g)
  }
  env <- environment(f)
  for (l in labs) f <- stats::update.formula(f, stats::as.formula(paste0(". ~ . - ", l)))
  environment(f) <- env
  f
}

.tv_add_formula <- function(f, lab, data, env) {
  g <- tryCatch(stats::update.formula(f, stats::as.formula(paste0(". ~ . + ", lab))), error = function(e) NULL)
  if (is.null(g)) stop("add: '", lab, "' is not a term of a formula", call. = FALSE)
  old <- .tv_terms(f); new <- .tv_terms(g)
  if (length(lost <- setdiff(old, new))) stop("add: '", lab, "' removes ", paste0("'", lost, "'", collapse = ", "), " from the model; terms to remove are given in drop =", call. = FALSE)
  gain <- setdiff(new, old)
  if (!length(gain)) stop("add: '", lab, "' is in the model already", call. = FALSE)
  kind <- unname(vapply(gain, .tv_kind, ""))
  if (length(gain) > 1L && any(kind %in% c("strata", "cluster", "frailty", "tt", "offset")))
    stop("add: '", lab, "': give strata(), cluster(), frailty(), tt() and offset() each as an element of its own", call. = FALSE)
  used <- unique(unlist(lapply(gain, function(l) all.vars(str2lang(l)))))
  if (length(out <- intersect(used, all.vars(f[[2L]])))) stop("add: '", out[1L], "' is part of the outcome and cannot be a term of the model", call. = FALSE)
  if (length(out <- Filter(function(v) !v %in% names(data) && !exists(v, envir = env), used))) stop("add: '", out[1L], "' is not a column of the data", call. = FALSE)
  attr(g, "tv_kind") <- if (length(gain) == 1L) kind else "covariate"
  g
}

# one variable or expression inside a call of the formula replaced by another
.tv_swap <- function(e, from, to) {
  if (identical(e, from)) return(to)
  if (is.call(e)) for (i in seq_along(e)) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- .tv_swap(e[[i]], from, to)
  e
}

# the entry argument of Event() in the response
.tv_entry <- function(f) {
  lhs <- f[[2L]]
  if (!is.call(lhs) || !identical(as.character(lhs[[1L]]), "Event")) return(NULL)
  m <- tryCatch(match.call(Event, lhs), error = function(e) NULL)
  if (is.null(m) || is.null(m$entry)) NULL else m$entry
}

.tv_set_entry <- function(f, col) {
  lhs <- f[[2L]]
  if (!is.call(lhs) || !identical(as.character(lhs[[1L]]), "Event")) stop("delayed entry is given in the response, as Event(time, status, entry = )", call. = FALSE)
  m <- match.call(Event, lhs)
  m$entry <- if (is.null(col)) NULL else as.name(col)
  f[[2L]] <- m
  f
}

# ----------------------------------------------------------------------------------------------
# the changes
# ----------------------------------------------------------------------------------------------
.tv_classes <- function() c("CoxFit", "FineGrayFit", "CSCFit", "ParCSCFit", "ParSurvFit", "FrailtyFit", "DirectCIFFit")

.tv_check_fit <- function(fit, name = NULL) {
  pre <- if (is.null(name)) "term_value(): " else paste0("term_value(): model '", name, "': ")
  if (any(vapply(list(LandmarkFit, LandmarkSuperFit, LandmarkSuperBinFit, LandmarkSuperCSCFit), function(k) S7::S7_inherits(fit, k), logical(1))))
    stop(pre, "'", sub("^SurvX::", "", class(fit)[1L]), "' cannot be used: a landmark model is fitted to the landmark data sets of several landmark times stacked together (clustered on the subject), ",
         "which this function does not rebuild for a changed formula; ",
         "refit the landmark model with the terms changed and compare the fits with compare_models()", call. = FALSE)
  if (!S7::S7_inherits(fit, SurvXFit) && !S7::S7_inherits(fit, CSCFit) && !S7::S7_inherits(fit, ParCSCFit) && !S7::S7_inherits(fit, SurvXFGPath))
    stop(pre, "give a model fitted by cox(), fg(), csc(), parsurv(), directcif() or a model with frailty()", call. = FALSE)
  if (!any(vapply(.tv_classes(), function(cl) S7::S7_inherits(fit, get(cl)), logical(1)))) {
    cl <- class(fit)[1L]
    why <- if (S7::S7_inherits(fit, SurvXFGPath)) "a penalised model has no terms to remove: the penalty chooses them; use fg_path() with its own selection"
           else if (S7::S7_inherits(fit, CureFit)) "a cure model has two formulas (incidence and latency); refit it with the terms changed and compare the fits with compare_models()"
           else if (.sx_fixed_time(fit)) paste0("it models the risk at chosen times from an estimating equation and has no likelihood to compare models with; ",
             "print(fit) shows the Wald test of every coefficient, and compare_models() compares the predictions with and without a term")
           else "it is not a regression model with a formula of terms"
    stop(pre, "'", sub("^SurvX::", "", cl), "' cannot be used: ", why, call. = FALSE)
  }
  if (is.null(fit@model_call) || is.null(fit@model_call$data))
    stop(pre, "the model call has no 'data' argument; refit the model with data = ", call. = FALSE)
  invisible(TRUE)
}

# every change as list(id, change, kind, group, formula, w, note); base = the model as fitted
.tv_changes <- function(fit, f0, drop, add, data, env) {
  labs <- .tv_terms(f0)
  kinds <- vapply(labs, .tv_kind, "")
  has_w <- !is.null(.sx_slot(fit, "weights"))
  entry <- .tv_entry(f0)
  design <- c(labs[kinds == "cluster"], if (has_w) "weights", if (!is.null(entry)) "entry")
  note_design <- "a feature of the data design: the change of the estimates is shown, it is not a criterion for keeping the feature"
  mk <- function(change, kind, group, formula, w = has_w, note = NA_character_) list(change = change, kind = kind, group = group, formula = formula, w = w, note = note)
  drop_one <- function(lab, joint = FALSE) {
    if (lab == "weights") return(mk("drop weights", "weights", "design", f0, FALSE, note_design))
    if (lab == "entry") return(mk("drop entry", "entry", "design", .tv_set_entry(f0, NULL), has_w, note_design))
    k <- .tv_kind(lab)
    sub <- if (joint) c(lab, .tv_containing(lab, labs)) else lab
    mk(paste0("drop ", lab, if (joint) " (all terms containing it)" else ""), k, if (k == "cluster") "design" else "model",
       .tv_drop_formula(f0, sub), has_w, if (k == "cluster") note_design else NA_character_)
  }
  out <- list()
  if (is.null(drop) && is.null(add)) {
    # default: every removable term, a term inside an interaction only with every term that contains it
    for (l in labs) out[[length(out) + 1L]] <- drop_one(l, joint = length(.tv_containing(l, labs)) > 0L)
    for (l in setdiff(design, labs)) out[[length(out) + 1L]] <- drop_one(l)
  } else {
    for (l in drop) {
      joint <- grepl("\\*$", l); lab <- sub("\\*$", "", l)
      if (!lab %in% c(labs, design))
        stop("drop: '", lab, "' is not a term of the model; the terms are ", paste0("'", c(labs, setdiff(design, labs)), "'", collapse = ", "), call. = FALSE)
      inner <- .tv_containing(lab, labs)
      if (!joint && length(inner))
        stop("drop: '", lab, "' cannot be removed alone, because ", paste0("'", inner, "'", collapse = ", "), " contains it (a model with an interaction keeps its main effects). ",
             "Remove the interaction first (drop = '", inner[1L], "'), or test that '", lab, "' has no effect at all, with every term that contains it: drop = '", lab, "*'", call. = FALSE)
      if (joint && !length(inner)) stop("drop: '", l, "': no other term contains '", lab, "'; write drop = '", lab, "'", call. = FALSE)
      out[[length(out) + 1L]] <- drop_one(lab, joint)
    }
  }
  # additions: terms of a formula, or entry = / weights = given as the name of a column of the data
  for (i in seq_along(add)) {
    nm <- names(add)[i] %||% ""; a <- add[[i]]
    if (!is.character(a) || length(a) != 1L || is.na(a)) stop("add: every element is one term as text, such as \"z\" or \"strata(g)\"", call. = FALSE)
    if (nm == "weights") {
      if (!a %in% names(data)) stop("add: weights = '", a, "' is not a column of the data", call. = FALSE)
      if (has_w) stop("add: the model has weights already", call. = FALSE)
      if (!S7::S7_inherits(fit, CoxFit) && !S7::S7_inherits(fit, FineGrayFit) && !S7::S7_inherits(fit, ParSurvFit))
        stop("add: this model has no case weights (cox(), fg() and parsurv() have)", call. = FALSE)
      out[[length(out) + 1L]] <- mk(paste0("add weights (", a, ")"), "weights", "design", f0, a, note_design)
    } else if (nm == "entry") {
      if (!a %in% names(data)) stop("add: entry = '", a, "' is not a column of the data", call. = FALSE)
      if (!is.null(entry)) stop("add: the model has delayed entry already", call. = FALSE)
      out[[length(out) + 1L]] <- mk(paste0("add entry (", a, ")"), "entry", "design", .tv_set_entry(f0, a), has_w, note_design)
    } else if (nzchar(nm)) stop("add: only entry = and weights = may be named", call. = FALSE)
    else {
      g <- .tv_add_formula(f0, a, data, env); k <- attr(g, "tv_kind"); attr(g, "tv_kind") <- NULL
      if (k == "tt" && is.null(.sx_slot(fit, "tt"))) stop("add: tt() needs the function tt = of cox(); fit the model with tt = and add terms to it", call. = FALSE)
      out[[length(out) + 1L]] <- mk(paste0("add ", a), k, if (k == "cluster") "design" else "model", g, has_w,
                                    if (k == "cluster") note_design else NA_character_)
    }
  }
  if (!length(out)) stop("term_value(): the model has no term to change; give add = to try a term", call. = FALSE)
  nm <- vapply(out, `[[`, "", "change")
  if (anyDuplicated(nm)) stop("the change '", nm[anyDuplicated(nm)], "' is given twice", call. = FALSE)
  out
}

# ----------------------------------------------------------------------------------------------
# refitting
# ----------------------------------------------------------------------------------------------
# w: TRUE (the weights of the model, in the column .tv_w of data), FALSE (none) or the name of a column
.tv_fit <- function(cl0, formula, w, data, env) {
  cl <- cl0
  cl$formula <- formula
  cl$data <- quote(.tv_data)
  cl$weights <- if (isTRUE(w)) quote(.tv_data[[".tv_w"]]) else if (is.character(w)) bquote(.tv_data[[.(w)]]) else NULL
  e <- new.env(parent = env); e$.tv_data <- data
  suppressWarnings(eval(cl, e))
}

# The Cox, cause-specific Cox and Fine-Gray models without any covariate cannot be fitted by their functions; their (pseudo) log-likelihood is the one at
# beta = 0 of the model as fitted, strata, offset and weights included
.tv_null <- function(fit, formula) {
  if (inherits(fit, "sx_tv_null") || S7::S7_inherits(fit, FrailtyFit)) return(NULL)
  if (S7::S7_inherits(fit, CoxFit) || S7::S7_inherits(fit, FineGrayFit)) ll <- fit@loglik_null
  else if (S7::S7_inherits(fit, CSCFit)) ll <- .sx_reduce("sum", vapply(fit@models, function(m) as.numeric(m$loglik_null), numeric(1)))
  else return(NULL)
  if (!identical(formula[[2L]], .tv_formula(fit)[[2L]])) return(NULL)                                            # another outcome (entry)
  structure(list(ll = ll, nobs = .tv_lik(fit)$nobs, outcome = formula[[2L]], K = if (is.null(.sx_slot(fit, "status"))) 2L else max(fit@status)), class = "sx_tv_null")
}
.tv_only_design <- function(formula) all(vapply(.tv_terms(formula), .tv_kind, "") %in% c("strata", "cluster", "offset"))

# its risks: the Kaplan-Meier or Aalen-Johansen estimate, the same for every subject
.tv_marginal <- function(outcome, d, env) {
  f <- stats::as.formula(call("~", outcome, 1), env = env)
  e <- eval(outcome, d, env)
  structure(list(curve = if (max(unclass(e)[, 2L]) > 1L) aj(f, d) else km(f, d)), class = "sx_tv_null")
}
predict.sx_tv_null <- function(object, newdata, times, cause = 1L, ...) {
  p <- predict(object$curve, times = times)
  v <- if (S7::S7_inherits(object$curve, KMFit)) .sx_ew("sub", 1, p$surv) else p[[paste0("cif.", cause)]]
  matrix(v, nrow(newdata), length(times), byrow = TRUE)
}

.tv_lik <- function(fit) {
  if (inherits(fit, "sx_tv_null")) return(list(ll = fit$ll, k = 0, nobs = fit$nobs))
  ll <- stats::logLik(fit)
  list(ll = as.numeric(ll), k = as.numeric(attr(ll, "df")), nobs = as.numeric(attr(ll, "nobs") %||% .sx_slot(fit, "nevent")))
}

# estimates and standard errors by coefficient name (competing-risks models: one block per cause)
.tv_theta_label <- "theta (frailty variance)"
.tv_coefs <- function(fit) {
  one <- function(b, v, pre = "") {
    if (is.null(b) || !length(b)) return(NULL)
    se <- if (is.matrix(v) && nrow(v) == length(b)) .sx_ew("sqrt", diag(v)) else rep(NA_real_, length(b))
    # Wald p-value of the coefficient: 2 Phi(-|b / se|), the lower tail so that a small value is not lost by cancellation
    pv <- .sx_ew("mul", 2, .sx_pnorm(.sx_ew("neg", .sx_ew("abs", .sx_ew("div", as.numeric(b), as.numeric(se))))))
    data.frame(name = paste0(pre, names(b)), est = as.numeric(b), se = as.numeric(se), p = pv, stringsAsFactors = FALSE)
  }
  if (inherits(fit, "sx_tv_null")) return(data.frame(name = character(), est = numeric(), se = numeric(), p = numeric(), stringsAsFactors = FALSE))
  b <- tryCatch(stats::coef(fit), error = function(e) NULL); v <- tryCatch(stats::vcov(fit), error = function(e) NULL)
  out <- if (is.list(b)) do.call(rbind, lapply(seq_along(b), function(k) one(b[[k]], if (is.list(v)) v[[k]] else NULL, paste0(names(b)[k] %||% paste0("cause", k), ": "))))
         else one(b, v)
  # the variance of a frailty model is a parameter of the model: listed after the coefficients, with no Wald p (it lies on the boundary)
  if (S7::S7_inherits(fit, FrailtyFit) && !is.null(out))
    out <- rbind(out, data.frame(name = .tv_theta_label, est = as.numeric(fit@theta), se = as.numeric(fit@theta_se), p = NA_real_, stringsAsFactors = FALSE))
  out
}

# ----------------------------------------------------------------------------------------------
# term_value()
# ----------------------------------------------------------------------------------------------
#' Value of the terms of a model
#'
#' @description
#' For each term of a fitted model, \code{term_value()} refits the model with the term removed (or with a term added) and reports four
#' things: what the change does to the likelihood (likelihood-ratio test, AIC, BIC), to the prediction of new subjects
#' (cross-validated, paired differences of the measures of \code{\link{compare_models}}), to the other coefficients and their
#' standard errors, and to the number of parameters. Each row compares one change with the model as fitted, never a cumulative path.
#' No published source defines the value of a term as one quantity; each ingredient has its source (Wilks 1938; Self and Liang 1987;
#' Akaike 1974; Schwarz 1978; Volinsky and Raftery 2000; Holm 1979; Hastie et al. 2009), and putting them side by side is an
#' extension of this package (project rule 10(c)), checked by the simulation of the Validation section.
#'
#' \strong{Use it when} the question is whether a term of a model earns its place: a covariate, an interaction, a non-linear form
#' such as \code{ns(x, 3)}, \code{strata(g)}, a time-dependent effect \code{tt(x)}, an \code{offset()} or a \code{frailty()} term, for
#' one event type (\code{\link{cox}}, \code{\link{parsurv}}, frailty models) or competing risks (\code{\link{csc}},
#' \code{\link{fg}}, \code{\link{directcif}}), with or without delayed entry, clusters and weights. It also shows how the estimates
#' move when a feature of the data design (delayed entry, \code{cluster()}, case weights) is dropped or added.
#'
#' \strong{Use something else when} many candidate models are to be searched (\code{\link{model_scan}}), when models that are not
#' variants of one formula are to be compared (\code{\link{compare_models}}, \code{\link{anova}} for nested fits), when one model is
#' to be validated (\code{\link{assess}}), or when the covariates are penalised (\code{\link{fg_path}}: the penalty chooses the terms).
#'
#' @param fit a model fitted by \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}}, \code{\link{parsurv}},
#'   \code{\link{directcif}} or with \code{frailty()}; or a named list of such models, which gives one block of rows for each. The model
#'   must have been fitted with \code{data = }, and the data must still exist where \code{term_value()} is called: the formula is
#'   changed through the call of the model. They are looked for there and then where the formula of the model was written; data that
#'   were changed after the fit are refused.
#'   Models that are refused, each with a message naming the class and what to use instead: penalised models
#'   (\code{\link{fg_path}}: the penalty chooses the terms), cure models (two formulas; refit with the terms changed and compare with
#'   \code{\link{compare_models}}), landmark models (\code{landmark()} and its super models: fitted to stacked data of several landmark
#'   times), binomial regression (\code{binreg()}), interval-censored \code{turnbull()}, and the nonparametric Kaplan-Meier and
#'   Aalen-Johansen results, which have no terms. See the section \emph{Models accepted}.
#' @param drop \code{NULL} (default) removes every removable term in turn. Otherwise the terms to remove, as written in the formula:
#'   \code{"x"}, \code{"strata(g)"}, \code{"frailty(g)"}, \code{"offset(x)"}, \code{"cluster(g)"}, and for the data design
#'   \code{"weights"} and \code{"entry"} (delayed entry). A term that is part of an interaction cannot be removed alone (a model with
#'   \code{x:z} keeps \code{x} and \code{z}); \code{"x*"} removes \code{x} together with every term that contains it, which tests that
#'   \code{x} has no effect at all (the degrees of freedom of the test are those of all the terms removed). By default such a term
#'   appears only in this form.
#' @param add \code{NULL} (default) adds nothing. Otherwise the terms to try, as text: \code{"z"}, \code{"x:z"}, \code{"strata(g)"},
#'   \code{"frailty(g)"}, \code{"cluster(g)"}, \code{"ns(x, 3)"}. Delayed entry and case weights are given by the name of a column of the
#'   data: \code{add = list("z", entry = "t0", weights = "w")}. With \code{drop = NULL} and \code{add} given, only the additions
#'   are tried; with both given, each drop and each addition is its own row. An element adds terms only; several terms in one
#'   element (\code{"z + x:z"}) are tried together.
#' @param measures \code{"auto"} (Brier score, integrated Brier score when there are two or more times, AUC and calibration) or
#'   any of \code{"brier"}, \code{"ibs"}, \code{"auc"}, \code{"calibration"}, \code{"d"}, as in \code{\link{compare_models}}.
#'   Only the Brier score, the integrated Brier score and the AUC have a paired difference.
#' @param times the time horizons, in the time unit of the data, at which the prediction block is computed (positive numbers).
#'   \code{NULL} (default): the quartiles of the event times of the model (of the first one of a list, for all).
#' @param folds number of folds of the cross-validation of the prediction block (default 5; whole clusters are kept together for
#'   clustered and frailty data). \code{0} gives the apparent values only: the model is judged on the data it was fitted to, which
#'   always favours the larger model. One fold is refused.
#' @param B number of bootstrap samples (subjects, or whole clusters) for an interval of the difference of the AIC of the model terms and for
#'   the interval and p-value of the difference of every coefficient (default 0: none; it is the only inference offered for the
#'   difference of a coefficient), otherwise at least 20. Every sample refits the model and every change; a cluster drawn twice
#'   is two clusters.
#' @param by the measure that names the reference of the paired differences, as in \code{\link{compare_models}} (\code{"brier"},
#'   \code{"auc"} or \code{"ibs"}); by default the first of them that is computed.
#' @param seed,rng random numbers of the folds and of the bootstrap, as in the other functions: \code{rng = "R"} (default) uses R's
#'   generator after \code{set.seed(seed)}, \code{"core"} the generator of the core (needs a whole-number seed). \code{seed = NULL}
#'   draws one.
#' @param level level of the bootstrap interval and of the intervals of the figure (default 0.95).
#' @param prediction \code{TRUE} (default) computes the prediction block; \code{FALSE} leaves it out, so that only the refits, the
#'   likelihood-ratio tests, the AIC and BIC and the changes of the estimates are computed (much faster for a large data set).
#'
#' @details
#' \strong{What is computed.} Every change gives one refit with the same call as the model, the formula changed, and the complete cases
#' of every variable used by any change, so that all models have the same subjects. Four blocks of results are kept
#' (\code{as.data.frame(x, what = )}); \code{print(x, change = )} shows them for one change as three tables, in which the left value
#' is always the \emph{model as fitted} (\code{base}) and the right value the \emph{model with the change} (\code{new}), and every
#' difference is \emph{base - new}.
#'
#' \strong{Table 1, general measures (block \code{"fit"} and \code{"complexity"}).} Events, parameters (a frailty model counts its variance
#' \eqn{\theta}{theta}), coefficients, log-likelihood, AIC, BIC and convergence of both models, the difference and, on the log-likelihood row,
#' the p-value of the likelihood-ratio test where the two models are nested and their likelihoods comparable (Wilks 1938). The BIC uses the
#' number of events as the sample size (Volinsky and Raftery 2000). No p-value exists for a difference of AIC or BIC (Burnham and Anderson 2002
#' give a rule of thumb, not a test); with \code{B > 0} the block \code{"bootstrap"} gives an interval of the difference of the AIC. The
#' likelihood-ratio test and the differences of the likelihoods are left empty, with the reason printed under the table, for
#' \code{strata()} (the partial likelihoods of a stratified and an unstratified model differ), the Fine-Gray model (a pseudo-likelihood; the AIC
#' and BIC are still shown), a robust variance, and the features of the data design (delayed entry changes the risk sets, so the two
#' likelihoods are different functions: their values are shown, without a difference). For \code{offset()} the AIC and BIC are compared but
#' there is no test (a coefficient fixed at 1, so the models are not nested); \code{offset()} has no coefficient and so no row in Table 3.
#' For \code{frailty()} the model without the frailty is the fit at \eqn{\theta = 0}{theta = 0}, and the test uses the half chi-square
#' distribution, because the variance is on the boundary of its space (Self and Liang 1987; the same code as \code{\link{cox}} with
#' \code{frailty()}).
#'
#' \strong{Table 2, measures of prediction (block \code{"prediction"}).} For the model as fitted and the model with the change: the Brier score
#' and the AUC at each time, the integrated Brier score, calibration error, ICI and observed/expected, and, if requested, D and R2_D, in
#' cross-validation with the same folds for both (for \code{folds = 0}, on the data used for fitting), from \code{\link{compare_models}}. The difference
#' is base - new; the p-value is that of the paired difference from the influence functions of that function, adjusted by Holm (1979) over
#' the changes of the same measure and time. It exists for the Brier score, the AUC and the integrated Brier score; no test of a difference of
#' calibration, D or R2_D is published, so that column is empty. A feature of the data design is not judged by prediction (the table says so),
#' and a model that cannot be scored (delayed entry, for example) leaves the table empty with a note. A frailty model is scored for a new cluster
#' (the marginal prediction), with folds of whole clusters. A Cox, cause-specific Cox or Fine-Gray model without its last covariate has
#' the likelihood of that model at \eqn{\beta = 0}{beta = 0} and is scored as the Kaplan-Meier or Aalen-Johansen estimate, the same risk for
#' every subject.
#'
#' \strong{Table 3, coefficients (block \code{"inference"}).} Every coefficient of either model: estimate, standard error and Wald p-value of
#' the model as fitted and of the model with the change, the difference of the estimates (base - new), and the difference divided by the
#' standard error of the model as fitted (a descriptive size, not a test). A coefficient that belongs to the term removed or added is listed
#' with the other side empty. For \code{frailty()} a further row gives \eqn{\theta}{theta} and its standard error (no Wald p-value). With
#' \code{B > 0} the table adds the percentile bootstrap interval of the difference and its two-sided p-value, \eqn{\min\{1,
#' 2(k + 1)/(B' + 1)\}}{min(1, 2 (k + 1) / (B' + 1))}, with \eqn{k}{k} the smaller number of the \eqn{B'}{B'} successful samples on one side of 0
#' (Davison and Hinkley 1997, ch. 4). \strong{There is no analytic test of the difference of a coefficient between two models fitted to the same
#' data for these models in the literature used here} (the Hausman and Clogg tests are for other models); the bootstrap is the only inference
#' offered.
#'
#' \strong{Two groups of changes.} \emph{Model terms} (covariates, interactions, non-linear forms, \code{strata()}, \code{tt()},
#' \code{offset()}, \code{frailty()}) are judged by the tables. \emph{Design features} (delayed entry, \code{cluster()}, case
#' weights; group \code{"design"}) are never ranked better or worse: only the change of the estimates and standard errors is shown, with
#' the statement that it is not a criterion, because a gain or loss of prediction is no reason to drop delayed entry or to ignore
#' clusters. Dropping \code{cluster()} leaves the estimates unchanged and changes only the (robust) standard errors and p-values. The
#' prediction measures are computed without the case weights.
#'
#' \strong{Coefficients of different meaning.} The coefficients of a Cox model change when a covariate is added or removed even if it is
#' uncorrelated with the others (non-collapsibility of the hazard ratio), so a difference is not always a bias from an omitted variable. The
#' coefficients of a frailty model are conditional on the cluster, those of the same model without the frailty are population averages:
#' they differ by construction.
#'
#' @section Models accepted:
#' Accepted: \code{\link{cox}} (also with \code{frailty()}, \code{strata()}, \code{offset()}, \code{cluster()}, \code{tt =}, delayed entry
#' and weights), \code{\link{fg}}, \code{\link{csc}} (semiparametric and with a parametric \code{baseline =}), \code{\link{parsurv}} and
#' \code{\link{directcif}}; and a named list of such fits. Conditions: the fit was made with \code{data = } and the data still exist; case
#' weights can be added only to \code{cox}, \code{fg} and \code{parsurv}; \code{tt()} can be added only to a \code{cox} fit made with
#' \code{tt = }.
#' Refused with a message that names the class: \code{\link{fg_path}} (the penalty chooses the terms), \code{cure()} (two formulas),
#' the landmark models of \code{\link{landmark}} (stacked landmark data), binomial regression and pseudo-observation models, interval-censored
#' \code{turnbull()}, the Kaplan-Meier and Aalen-Johansen results (no terms), and any other object. For a refused model, refit it with the
#' terms changed and compare the fits with \code{\link{compare_models}}.
#'
#' @section Interpreting the result:
#' Read a row as "what happens if this one change is made to the model as fitted". Every difference is \emph{base - new}, the model as
#' fitted minus the model with the change, so the sign tells which model has the larger value. For the AIC, BIC and the Brier scores a
#' smaller value is better: a positive difference means that the model with the change is better, a negative one that it is worse. For the
#' AUC a larger value is better, so the reading is the opposite. For a removed term, a positive \code{dAIC} therefore means that the model
#' is better without the term; for an added term, that it is better with it. The sign is only the direction: whether it is more than
#' chance is judged by the p-values (the likelihood-ratio test for the fit, the Holm-adjusted p for the prediction), and differences of the
#' AIC below about 2 are usually not worth a decision. A small likelihood-ratio p says that the term improves the description of this sample;
#' the cross-validated difference of the Brier score says whether it improves the prediction of new subjects. For example, removing a
#' covariate with \code{dAIC = -11.5}, a small test p and a Brier difference of \eqn{-0.006}{-0.006} (Holm p = 0.007) means that the model
#' without it fits and predicts worse: the term helps. \code{dAIC = +1.7} with a Brier difference near 0 and a large p means that the
#' model is no worse without the term, which can go. When the test and the cross-validation disagree, the term fits this sample and does not
#' predict. The apparent values (\code{folds = 0}) always favour the larger model and are not a basis for removing a term. A large
#' \code{max_se_ratio} of a design row says that the standard errors depend on that feature; a large \code{max_coef_change} says that
#' the estimates do. Neither says that the feature should be dropped. \code{print(x, change = "drop x")} shows the three tables of one change, with the values of both models of which the differences are made. In the figure, each point is one change; the dotted line at 0 means no
#' difference; the direction is written in the subtitle.
#'
#' @section Assumptions and how to check them:
#' The assumptions are those of the model that is refitted (\code{\link{ph_test}}, \code{\link{link_test}}, \code{\link{cum_resid_test}})
#' and, for the likelihood-ratio test, that the larger model is correctly specified. The cross-validated measures need the censoring
#' to be independent of the event given the covariates, as in \code{\link{compare_models}}. The p-values are not adjusted for the
#' fact that the terms were chosen by looking at the data: a term kept because it scored well is not tested fairly by the same data.
#'
#' @section Messages and common problems:
#' \describe{
#'   \item{"drop: 'x' cannot be removed alone, because 'x:z' contains it"}{a main effect inside an interaction; remove the interaction
#'     (\code{drop = "x:z"}) or test the term with everything that contains it (\code{drop = "x*"}).}
#'   \item{"the data of the model ... is not found"}{the data frame named in the call of the model no longer exists where
#'     \code{term_value()} is called; fit the model with \code{data = } a data frame that exists.}
#'   \item{"No test for ...: ..."}{printed after the table for each change without a likelihood-ratio test, with the reason.}
#'   \item{"prediction block not computed: ..."}{the models could not be scored by \code{compare_models()} (the reason follows); the
#'     other three blocks are still given. \code{prediction = FALSE} leaves the block out on purpose.}
#'   \item{"the weights of the model have n values for m rows of data"}{the weights do not match the data frame (rows with missing
#'     values were dropped in the fit): refit with complete data.}
#'   \item{"add: tt() needs the function tt = of cox()"}{a time-dependent term can be added only to a model fitted with \code{tt =}.}
#'   \item{"the call of the model gives another model now ..."}{the data frame was changed after the fit, so that the first model of
#'     every comparison would not be \code{fit}: fit the model again.}
#'   \item{"add: '...' removes ...", "... is part of the outcome", "... is not a column of the data"}{an element of \code{add} is a term, or
#'     several joined by \code{+}, made of columns of the data other than the outcome.}
#'   \item{"prediction: ..."}{a warning of \code{compare_models()}, for example times after the last observed time.}
#'   \item{"change: one of ..."}{\code{print(x, change = )} was given a name that is not one of the changes.}
#'   \item{"... cannot be used: ..."}{the object is not a regression model with a formula (a penalised model, a forest, a cure model).}
#' }
#'
#' @section Works with:
#' \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}} (also with a parametric baseline), \code{\link{parsurv}}, \code{\link{directcif}}
#' and the models with \code{frailty()}. Refused with a reason: \code{\link{fg_path}}, \code{\link{rforest}}, \code{\link{cure}} and every
#' object that is not a model. The result answers \code{print}, \code{summary}, \code{as.data.frame(x, what = )}, \code{plot},
#' \code{autoplot}, \code{nobs} and \code{\link{sx_references}}; \code{coef}, \code{vcov}, \code{confint}, \code{logLik},
#' \code{residuals}, \code{update}, \code{formula}, \code{model.matrix}, \code{AIC} and \code{BIC} stop with a message that says
#' where the number is, and the evaluators (\code{\link{assess}}, \code{\link{adjusted_risk}}, \code{\link{time_effects}},
#' \code{\link{compare_models}}) do not take it: give them a model.
#'
#' @section Validation:
#' The likelihood-ratio tests, the changes of the AIC and the refitted coefficients equal those of \code{survival::coxph()} with
#' \code{anova()} (Efron ties; five covariates, n = 300 to 30000): largest absolute difference \eqn{4 \times 10^{-9}}{4e-9} in the
#' chi-square statistic and \eqn{7 \times 10^{-9}}{7e-9} in the p-value. The half chi-square test equals that of the frailty fit.
#' No package gives the combination, so the check is a simulation with a known truth (100 replications, \code{validation/term_value/}):
#' the hazard depends on a term \code{x} (log hazard ratio 0, 0.3, 0.6), on \code{z}, and not on a null covariate \code{u}. The
#' likelihood-ratio test of the null terms was below 0.05 in 1 to 5 per cent of the replications (n = 150 and 400); its power for
#' \code{x} was 0.85 (n = 150, 0.3), 1.00 otherwise. The cross-validated Brier score was worse without \code{x} in 100 per cent
#' of the replications at 0.6, and better without \code{u} in 68 to 83 per cent (a noise term costs prediction). The Holm-adjusted
#' paired test of the Brier difference is conservative: it detected \code{x} (0.6) in 35 per cent of the replications at n = 150 and
#' 94 per cent at n = 400, and a null term in 4 to 12 per cent. Speed against \code{coxph()} with \code{anova()} for the same task
#' (\code{prediction = FALSE}): 0.6 times at n = 300 (a fixed cost of about 10 ms), 1.35 at 3000 and 2.35 at 30000.
#'
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{SurvXTermValue}. \code{print(x)} gives one summary table when there are several changes and the three tables
#'   when there is one; \code{print(x, change = "drop x")} (a name or a number) gives the three tables of that change. \code{summary(x)} gives one table (one row per change: group, parameters, change
#'   of AIC and BIC, likelihood-ratio statistic, degrees of freedom and p-value, the largest change of an estimate and of a standard error,
#'   and the paired difference of the first measure with its Holm p-value). \code{as.data.frame(x, what = )} gives
#'   \code{"fit"} (log-likelihoods, parameters, AIC and BIC of both models and their differences base - new, test and its reason, convergence), \code{"prediction"} (base, change, data
#'   \code{"cv"} or \code{"apparent"}, measure, time, difference, standard error, p, Holm p), \code{"inference"} (per coefficient: estimate, standard
#'   error and Wald p of both models, \code{estimate_diff}, \code{diff_over_se}, \code{se_ratio}, and with \code{B > 0} \code{boot_lower}, \code{boot_upper},
#'   \code{boot_p}), \code{"complexity"},
#'   \code{"bootstrap"} (lower and upper limit of the difference of the AIC, base - new, and the share of samples in which the model with the change had the lower AIC), or
#'   \code{"changes"}. Slots: \code{comparison} (the \code{ModelComparison} of each base), \code{notes}, \code{times}, \code{folds}, \code{B},
#'   \code{level}, \code{n}. \code{plot(x, measure = )} and \code{autoplot(x, measure = )} draw the difference (base - new) of \code{"brier"},
#'   \code{"auc"}, \code{"ibs"}, \code{"aic"} or \code{"bic"} for every model term, with the arguments \code{interval}, \code{reference},
#'   \code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption} (default text, a string, or \code{NULL} to remove), \code{col}
#'   and \code{lwd}; with several models the name of the model stands before each change.
#'
#' @references
#' Wilks SS (1938). The large-sample distribution of the likelihood ratio for testing composite hypotheses. Annals of Mathematical
#'   Statistics 9:60-62.
#'
#' Self SG, Liang KY (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard
#'   conditions. Journal of the American Statistical Association 82:605-610.
#'
#' Volinsky CT, Raftery AE (2000). Bayesian information criterion for censored survival models. Biometrics 56:256-262.
#'
#' Holm S (1979). A simple sequentially rejective multiple test procedure. Scandinavian Journal of Statistics 6:65-70.
#'
#' Hastie T, Tibshirani R, Friedman J (2009). The Elements of Statistical Learning, 2nd ed. Springer, New York, Section 7.10.
#'
#' All references: \code{sx_references("term_value")}.
#'
#' @seealso \code{\link{compare_models}}, \code{\link{model_scan}}, \code{\link{anova}}, \code{\link{assess}}, \code{\link{cox}},
#'   \code{\link{fg}}, \code{\link{csc}}
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(200), z = rnorm(200), u = rnorm(200))
#' d$time <- rexp(200, 0.3 * exp(0.6 * d$x + 0.3 * d$z)); cens <- rexp(200, 0.1)
#' d$status <- as.integer(d$time <= cens); d$time <- pmin(d$time, cens)
#' fit <- cox(Event(time, status) ~ x + z + u, data = d)
#' ## every term removed in turn: look at dAIC (base - new: negative when a removed term helps), the
#' ## test, and the cross-validated Brier difference
#' tv <- term_value(fit, folds = 3, seed = 1)
#' tv
#' ## the values of the two models, one block at a time, and a term to try
#' print(tv, change = "drop u")
#' as.data.frame(tv, what = "inference")
#' term_value(fit, drop = "u", add = "x:z", folds = 0)
#' ## without the prediction block (fast for large data)
#' term_value(fit, prediction = FALSE)
#' plot(tv)
#' @export
term_value <- function(fit, drop = NULL, add = NULL, measures = "auto", times = NULL, folds = 5L, B = 0L, by = NULL,
                       seed = NULL, rng = c("R", "core"), level = 0.95, prediction = TRUE) {
  .sx_check_args()
  rng <- match.arg(rng)
  if (!is.null(by) && !(is.character(by) && length(by) == 1L && by %in% c("brier", "auc", "ibs")))
    stop("by must be \"brier\", \"auc\" or \"ibs\" (the measure that names the reference of the paired differences), or NULL", call. = FALSE)
  env <- parent.frame()
  cl <- match.call()
  if (is.list(fit) && !is.object(fit)) {
    if (!length(fit) || is.null(names(fit)) || any(!nzchar(names(fit)))) stop("term_value(): a list of models needs a name for every model", call. = FALSE)
  } else fit <- list(model = fit)
  if (!is.logical(prediction) || length(prediction) != 1L || is.na(prediction)) stop("prediction must be TRUE or FALSE", call. = FALSE)
  folds <- as.integer(folds); B <- as.integer(B)
  if (length(folds) != 1L || is.na(folds) || folds < 0L || folds == 1L) stop("folds must be 0 (apparent values only) or a whole number of at least 2", call. = FALSE)
  if (length(B) != 1L || is.na(B) || B < 0L || (B > 0L && B < 20L)) stop("B must be 0 (no bootstrap) or a whole number of at least 20", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !(level > 0 && level < 1)) stop("level must be a number between 0 and 1", call. = FALSE)
  if (!is.null(drop) && (!is.character(drop) || anyNA(drop))) stop("drop: the terms to remove, as text", call. = FALSE)
  if (!is.null(add) && !(is.character(add) || is.list(add) && !is.data.frame(add))) stop("add: every element is one term as text, such as \"z\" or \"strata(g)\"", call. = FALSE)
  if (!is.null(add) && !is.list(add)) add <- as.list(add)
  measures <- .sx_check_measures(measures, c("brier", "ibs", "auc", "calibration", "d", "threshold"), "term_value()")
  if ("threshold" %in% measures) stop("term_value(): measures = \"threshold\" needs cutoffs, which are not given here; use compare_models() for it", call. = FALSE)
  if (!is.null(times) && (!is.numeric(times) || !length(times) || anyNA(times) || any(times <= 0))) stop("times: give the time horizons as positive numbers", call. = FALSE)
  seed <- .resolve_seed(seed, rng, need = (prediction && isTRUE(folds >= 2L)) || B > 0L)
  for (nm in names(fit)) .tv_check_fit(fit[[nm]], if (length(fit) > 1L) nm)
  parts <- list()
  for (nm in names(fit)) {
    parts[[length(parts) + 1L]] <- .tv_one(fit[[nm]], nm, drop, add, measures, times, folds, B, by, seed, level, env, prediction)
    if (is.null(times)) times <- parts[[1L]]$times           # the horizons of the first model serve all, so that they can stand in one table
  }
  bind <- function(what) {
    r <- Filter(Negate(is.null), lapply(parts, `[[`, what))
    if (length(r)) do.call(rbind, r)
  }
  notes <- unlist(lapply(parts, `[[`, "notes"))
  SurvXTermValue(model_call = cl, settings = .sx_settings(), bases = names(fit), changes = bind("changes"), fit = bind("fit"), prediction = bind("prediction"),
                 inference = bind("inference"), complexity = bind("complexity"), bootstrap = bind("bootstrap"),
                 comparison = if (folds >= 0L) stats::setNames(lapply(parts, `[[`, "comparison"), names(fit)),
                 level = level, folds = folds, B = B, times = parts[[1L]]$times, cause = parts[[1L]]$cause, prediction_done = prediction,
                 n = as.integer(parts[[1L]]$n), notes = as.character(notes))
}

.tv_one <- function(fit, name, drop, add, measures, times, folds, B, by, seed, level, env, prediction) {
  cl0 <- fit@model_call
  f0 <- .tv_formula(fit)
  # the data are looked for where term_value() is called, then where the formula of the model was written
  data <- tryCatch(eval(cl0$data, env), error = function(e) NULL)
  if (!is.data.frame(data) && !is.null(environment(f0))) { env <- environment(f0); data <- tryCatch(eval(cl0$data, env), error = function(e) NULL) }
  if (!is.data.frame(data)) stop("term_value(): the data of the model ('", paste(deparse(cl0$data), collapse = ""), "') is not found; fit the model with data = a data frame that still exists", call. = FALSE)
  w0 <- .sx_slot(fit, "weights")
  if (!is.null(w0)) {
    # the fit holds the weights of the rows it used; those of all rows are in the call
    given <- tryCatch(eval(cl0$weights, env), error = function(e) NULL)
    if (is.numeric(given) && length(given) == nrow(data)) w0 <- given
    if (length(w0) != nrow(data)) stop("term_value(): the weights of the model have ", length(w0), " values for ", nrow(data), " rows of data; fit it with data free of missing values in the model variables", call. = FALSE)
    data$.tv_w <- as.double(w0)
  }
  chg <- .tv_changes(fit, f0, drop, add, data, env)
  # the same rows for every model: the complete cases of every variable that any of them uses
  vars <- unique(c(all.vars(f0), unlist(lapply(chg, function(c) all.vars(c$formula))), unlist(lapply(chg, function(c) if (is.character(c$w)) c$w))))
  rows <- function(v) stats::complete.cases(data[, intersect(v, names(data)), drop = FALSE])
  keep <- rows(vars); same_rows <- identical(keep, rows(all.vars(f0)))
  data <- data[keep, , drop = FALSE]
  specs <- c(list(list(change = "as fitted", kind = "base", group = "base", formula = f0, w = !is.null(w0), note = NA_character_)), chg)
  notes <- character(0)
  fit_one <- function(s) tryCatch(.tv_fit(cl0, s$formula, s$w, data, env), error = function(e) structure(list(), why = conditionMessage(e)))
  first <- fit_one(specs[[1L]])
  fits <- c(list(first), lapply(specs[-1L], function(s) {
    null <- if (is.object(first) && identical(s$w, specs[[1L]]$w) && .tv_only_design(s$formula) && !s$kind %in% c("strata", "offset")) .tv_null(first, s$formula)
    if (is.null(null)) fit_one(s) else null
  }))
  bad <- vapply(fits, function(f) !is.object(f), logical(1))
  if (bad[1L]) stop("term_value(): the model could not be refitted to the complete cases: ", attr(fits[[1L]], "why"), call. = FALSE)
  # the call of the model evaluated again must give the model: the data frame may have been changed since
  if (same_rows) {
    a <- .tv_lik(fit)$ll; b <- .tv_lik(first)$ll
    if (!identical(as.numeric(fit@n), as.numeric(first@n)) || (is.finite(a) && is.finite(b) && .sx_ew("absdiff", a, b) > .sx_ew("mul", 1e-6, .sx_ew("add", 1, .sx_ew("abs", a)))))
      stop("term_value(): the call of the model gives another model now (log-likelihood ", format(b, digits = 8), ", not ", format(a, digits = 8), "): '", paste(deparse(cl0$data), collapse = ""),
           "' has changed since the fit; fit the model again", call. = FALSE)
  }
  labs <- vapply(specs, `[[`, "", "change")
  why_bad <- vapply(fits, function(f) if (is.object(f)) NA_character_ else attr(f, "why"), "")
  for (i in which(bad)) notes <- c(notes, paste0(if (name != "model") paste0("[", name, "] "), labs[i], ": the model could not be fitted (", why_bad[i], ")"))
  cause <- as.integer(.sx_slot(fit, "cause") %||% .sx_slot(fit, "fg_cause") %||% 1L)[1L]
  ev <- .tv_event_times(fits[[1L]], cause)
  tms <- if (is.null(times)) unique(.sx_quantile(ev, c(0.25, 0.5, 0.75))) else sort(unique(as.double(times)))
  liks <- lapply(fits, function(f) if (is.object(f)) .tv_lik(f))
  coefs <- lapply(fits, function(f) if (is.object(f)) .tv_coefs(f))
  fitt <- .tv_fit_block(name, specs, fits, labs, why_bad, liks)
  complexity <- .tv_complexity(name, labs, fits, liks, coefs)
  inference <- .tv_inference(name, labs, fits, coefs)
  pred <- if (prediction) .tv_prediction(name, specs, fits, labs, cl0, data, env, measures, tms, cause, folds, by, seed) else list(table = NULL, cmp = NULL, notes = character(0))
  boot <- if (B > 0L) .tv_bootstrap(name, specs, labs, cl0, data, env, fits, B, seed, level, f0)
  if (!is.null(boot$coef) && !is.null(inference)) {
    k <- match(paste(inference$change, inference$coefficient), paste(boot$coef$change, boot$coef$coefficient))
    inference[c("boot_lower", "boot_upper", "boot_p")] <- boot$coef[k, c("boot_lower", "boot_upper", "boot_p")]
  }
  changes <- data.frame(base = name, change = labs[-1L], kind = vapply(specs, `[[`, "", "kind")[-1L], group = vapply(specs, `[[`, "", "group")[-1L],
                        note = vapply(specs, `[[`, "", "note")[-1L], stringsAsFactors = FALSE)
  list(changes = changes, fit = fitt, prediction = pred$table, inference = inference, complexity = complexity, bootstrap = boot$aic,
       comparison = pred$cmp, notes = c(notes, pred$notes), times = tms, cause = cause, n = nrow(data))
}

.tv_event_times <- function(fit, cause) {
  tm <- .sx_slot(fit, "time"); st <- .sx_slot(fit, "status")
  if (is.null(tm) && is.list(fit@models)) { m <- fit@models[[1L]]; tm <- m$time; st <- m$status }
  if (is.null(tm)) stop("term_value(): the times of the model are not available; give times =", call. = FALSE)
  ev <- tm[st == cause]
  if (!length(ev)) ev <- tm[st > 0L]
  ev
}

# likelihood, parameters and events of the model as fitted and of the model with the change. Adding or dropping a frailty() term: the
# model without the frailty is the fit at theta = 0 of the frailty fit (loglik0), the only likelihood comparable with its marginal
# likelihood (Self & Liang 1987). A change of strata() has no comparable likelihood (NULL ic).
.tv_pair <- function(s, b, f, lb = .tv_lik(b), ln = .tv_lik(f)) {
  frail <- s$kind == "frailty" && ((S7::S7_inherits(b, FrailtyFit) && startsWith(s$change, "drop")) || (S7::S7_inherits(f, FrailtyFit) && startsWith(s$change, "add")))
  if (frail) {
    ff <- if (startsWith(s$change, "drop")) b else f
    with_ <- if (identical(ff, b)) lb else ln; without <- list(ll = ff@loglik0, k = with_$k - 1, nobs = with_$nobs)
    return(list(frailty = ff, base = if (startsWith(s$change, "drop")) with_ else without, new = if (startsWith(s$change, "drop")) without else with_))
  }
  list(frailty = NULL, base = lb, new = ln)
}

# AIC and BIC of the model as fitted and of the model with the change, and their difference base - new (NA where the likelihoods are not
# comparable). Positive: the model with the change has the lower value.
.tv_ic_change <- function(s, pr) {
  a <- .sx_ic(pr$base$ll, pr$base$k, pr$base$nobs); n <- .sx_ic(pr$new$ll, pr$new$k, pr$new$nobs)
  comparable <- !(s$group == "design" || s$kind == "strata")
  c(if (comparable) .sx_ew("sub", a$aic, n$aic) else NA_real_, if (comparable) .sx_ew("sub", a$bic, n$bic) else NA_real_, a$aic, n$aic, a$bic, n$bic)
}

# ---- block 1: fit ----
.tv_fit_block <- function(name, specs, fits, labs, why_bad, liks) {
  b <- fits[[1L]]; lb <- liks[[1L]]
  rows <- lapply(seq_along(specs)[-1L], function(i) {
    s <- specs[[i]]; f <- fits[[i]]
    r <- data.frame(base = name, change = labs[i], group = s$group, loglik_base = lb$ll, loglik_new = NA_real_, npar_base = lb$k, npar_new = NA_real_,
                    nobs_base = lb$nobs, nobs_new = NA_real_, aic_diff = NA_real_, bic_diff = NA_real_, aic_base = NA_real_, aic_new = NA_real_, bic_base = NA_real_, bic_new = NA_real_, chisq = NA_real_, df = NA_real_, p = NA_real_, test = NA_character_,
                    converged = NA, stringsAsFactors = FALSE)
    if (!is.object(f)) { r$test <- paste0("not fitted: ", why_bad[i]); return(r) }
    ln <- liks[[i]]
    r$converged <- inherits(f, "sx_tv_null") || .scan_converged(f); r$nobs_new <- ln$nobs
    if (s$group == "design") {
      r$loglik_new <- ln$ll; r$npar_new <- ln$k
      r$test <- "none: a feature of the data design, not a selection criterion"
      ic <- .tv_ic_change(s, list(base = lb, new = ln)); r[c("aic_base", "aic_new", "bic_base", "bic_new")] <- as.list(ic[3:6])
      return(r)
    }
    pr <- .tv_pair(s, b, f, lb, ln)
    if (!is.null(pr$frailty)) {
      r$loglik_base <- pr$base$ll; r$npar_base <- pr$base$k; r$loglik_new <- pr$new$ll; r$npar_new <- pr$new$k
      ff <- pr$frailty
      lr <- .frailty_lrt(if (identical(ff, b)) lb$ll else ln$ll, ff@loglik0, ff@boundary)
      r$chisq <- lr$statistic; r$df <- 1; r$p <- lr$p.value
      r$test <- "likelihood ratio, variance of the frailty on the boundary (half chi-square)"
    } else {
      r$loglik_new <- ln$ll; r$npar_new <- ln$k
      small <- if (startsWith(s$change, "drop")) f else b; large <- if (startsWith(s$change, "drop")) b else f
      why <- tryCatch({
        null <- inherits(small, "sx_tv_null")
        suppressWarnings({ if (!null) .anova_ok(small); .anova_ok(large) })      # its warning about clusters is the reason given next
        if (isTRUE(.sx_slot(large, "robust")) || (!null && isTRUE(.sx_slot(small, "robust")))) stop("the variance is robust (clusters), and the likelihood-ratio test ignores it", call. = FALSE)
        if (s$kind %in% c("strata", "offset")) stop(if (s$kind == "strata") "the partial likelihoods of a stratified and an unstratified model differ: judge strata() by the prediction block" else "an offset() is a coefficient fixed at 1: the models are not nested", call. = FALSE)
        if (!identical(lb$nobs, ln$nobs)) stop("the models use different numbers of events", call. = FALSE)
        n <- if (!null) .sx_nested(small, large); if (!is.null(n)) stop(n, call. = FALSE)
        NA_character_
      }, error = function(e) sub("^anova: ", "", conditionMessage(e)), warning = function(w) NA_character_)
      if (is.na(why)) {
        lg <- if (startsWith(s$change, "drop")) lb else ln; sm <- if (startsWith(s$change, "drop")) ln else lb
        d <- .sx_ew("sub", lg$k, sm$k)
        if (d > 0) {
          lr <- .sx_lr(lg$ll, sm$ll, d)
          r$chisq <- lr$stat; r$df <- d; r$p <- lr$p; r$test <- "likelihood ratio"
        } else r$test <- "none: the change adds no parameter"
      } else r$test <- paste0("none: ", why)
    }
    if (!is.na(r$chisq) && r$chisq < 0) {
      r$chisq <- r$df <- r$p <- NA_real_
      r$test <- "none: the larger model has the lower likelihood (not converged, or not nested)"
    }
    ic <- .tv_ic_change(s, pr); r[c("aic_diff", "bic_diff", "aic_base", "aic_new", "bic_base", "bic_new")] <- as.list(ic)
    r
  })
  out <- do.call(rbind, rows); row.names(out) <- NULL
  out
}

# ---- block 4: complexity ----
.tv_complexity <- function(name, labs, fits, liks, coefs) {
  k <- vapply(seq_along(fits), function(i) if (is.object(fits[[i]])) liks[[i]]$k else NA_real_, numeric(1))
  nc <- vapply(seq_along(fits), function(i) if (is.object(fits[[i]]) && !is.null(coefs[[i]])) as.numeric(sum(coefs[[i]]$name != .tv_theta_label)) else NA_real_, numeric(1))
  data.frame(base = name, change = labs[-1L], npar_base = k[1L], npar_new = k[-1L], npar_diff = .sx_ew("sub", k[1L], k[-1L]),
             ncoef_base = nc[1L], ncoef_new = nc[-1L], stringsAsFactors = FALSE)
}

# ---- block 3: inference ----
.tv_inference <- function(name, labs, fits, coefs) {
  cb <- coefs[[1L]]
  if (is.null(cb)) return(NULL)
  rows <- lapply(seq_along(fits)[-1L], function(i) {
    if (!is.object(fits[[i]])) return(NULL)
    cn <- coefs[[i]]; if (is.null(cn)) return(NULL)
    nm <- unique(c(cb$name, cn$name))                         # a coefficient present in one model only (the term removed or added) is listed too
    a <- cb[match(nm, cb$name), ]; z <- cn[match(nm, cn$name), ]
    both <- !is.na(a$est) & !is.na(z$est)
    d <- ifelse(both, .sx_ew("sub", a$est, z$est), NA_real_)
    data.frame(base = name, change = labs[i], coefficient = nm, estimate_base = a$est, se_base = a$se, p_base = a$p, estimate_new = z$est, se_new = z$se, p_new = z$p,
               estimate_diff = d, diff_over_se = ifelse(both, .sx_ew("div", d, a$se), NA_real_), se_ratio = ifelse(both, .sx_ew("div", z$se, a$se), NA_real_),
               boot_lower = NA_real_, boot_upper = NA_real_, boot_p = NA_real_, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); if (!is.null(out)) row.names(out) <- NULL
  out
}

# ---- block 2: prediction (the engine of compare_models()) ----
.tv_prediction <- function(name, specs, fits, labs, cl0, data, env, measures, tms, cause, folds, by, seed) {
  null <- vapply(fits, inherits, logical(1), "sx_tv_null")
  # without covariates the risk is the Kaplan-Meier or Aalen-Johansen estimate, which knows no strata, offset or weights
  mute <- null & (isTRUE(specs[[1L]]$w) | vapply(specs, function(s) any(vapply(.tv_terms(s$formula), .tv_kind, "") %in% c("strata", "offset")), logical(1)))
  ok <- which(vapply(fits, is.object, logical(1)) & !mute & vapply(specs, `[[`, "", "group") != "design")      # design features are not judged by prediction
  if (length(ok) < 2L) return(list(table = NULL, cmp = NULL, notes = character(0)))
  wnote <- if (isTRUE(specs[[1L]]$w)) paste0(if (name != "model") paste0("[", name, "] "), "the prediction measures are computed without the case weights")
  full <- fits
  mkfun <- function(i) {
    s <- specs[[i]]
    if (inherits(full[[i]], "sx_tv_null")) return(function(formula, d) .tv_marginal(full[[i]]$outcome, d, env))
    function(formula, d) if (nrow(d) == nrow(data) && is.object(full[[i]])) full[[i]] else .tv_fit(cl0, s$formula, s$w, d, env)
  }
  wnote <- c(wnote, if (any(mute)) paste0(if (name != "model") paste0("[", name, "] "), labs[mute], ": no measures of prediction, because the model has no covariate left and its strata, offset or weights do not enter a Kaplan-Meier estimate"))
  models <- stats::setNames(lapply(ok, mkfun), labs[ok])
  f0 <- specs[[1L]]$formula
  # folds of whole clusters when a change brings in a frailty() term
  if (is.null(.tv_cluster_term(f0))) for (i in ok[-1L]) { g <- .tv_cluster_term(specs[[i]]$formula, "frailty"); if (!is.null(g)) { f0 <- specs[[i]]$formula; break } }
  m <- if (identical(measures, "auto")) c("brier", if (length(tms) > 1L) "ibs", "auc", "calibration") else setdiff(measures, if (length(tms) < 2L) "ibs")
  said <- character()                                          # a time beyond the follow-up or a model that is left out: shown with the notes
  res <- tryCatch(withCallingHandlers(compare_models(f0, data, models = models, times = tms, cause = cause, folds = folds, seed = seed, rng = if (.seed_core(seed)) "core" else "R",
                                                     measures = m, by = by),
                                      warning = function(w) { said <<- c(said, conditionMessage(w)); invokeRestart("muffleWarning") }),
                  error = function(e) conditionMessage(e))
  if (is.character(res)) return(list(table = NULL, cmp = NULL, notes = paste0(if (name != "model") paste0("[", name, "] "), "prediction block not computed: ", res)))
  if (length(said)) wnote <- c(wnote, paste0(if (name != "model") paste0("[", name, "] "), "prediction: ", unique(said)))
  dif <- tryCatch(as.data.frame(res, what = "differences"), error = function(e) NULL)
  tab <- NULL
  if (!is.null(dif)) {
    b <- labs[1L]
    d <- dif[dif$model == b | dif$reference == b, , drop = FALSE]
    # the core gives model minus reference: turned so that the difference is always base - new (the model as fitted minus the model with the change)
    d$difference <- ifelse(d$model == b, d$difference, .sx_ew("mul", d$difference, -1))
    d$change <- ifelse(d$model == b, d$reference, d$model)
    d$base <- name
    d$p_holm <- NA_real_
    key <- paste(d$data, d$measure, d$time)
    for (g in unique(key)) d$p_holm[key == g] <- .sx_p_holm(d$p[key == g])
    tab <- d[, c("base", "change", "data", "measure", "time", "difference", "se", "p", "p_holm")]
    row.names(tab) <- NULL
  }
  list(table = tab, cmp = res, notes = as.character(wnote))
}

.tv_cluster_term <- function(f, kind = c("any", "frailty", "cluster")) {
  kind <- match.arg(kind)
  lab <- .tv_terms(f); k <- vapply(lab, .tv_kind, "")
  hit <- if (kind == "any") k %in% c("frailty", "cluster") else k == kind
  if (any(hit)) lab[hit][1L]
}

# ---- bootstrap of the change of the AIC ----
.tv_bootstrap <- function(name, specs, labs, cl0, data, env, fits, B, seed, level, f0) {
  # whole clusters are drawn when the model, or a change, has frailty() or cluster()
  cv <- .tv_cluster_term(f0)
  if (is.null(cv)) for (s in specs[-1L]) if (!is.null(cv <- .tv_cluster_term(s$formula))) break
  of <- if (!is.null(cv)) str2lang(cv)[[2L]]
  cluster <- if (!is.null(cv)) eval(of, data, env)
  ids <- unique(cluster %||% seq_len(nrow(data)))
  rows_of <- if (is.null(cluster)) as.list(seq_len(nrow(data))) else split(seq_len(nrow(data)), match(cluster, ids))
  # a cluster drawn twice is two clusters: the variable of frailty() and cluster() is a column with the number of the draw
  if (!is.null(cv)) specs <- lapply(specs, function(s) { s$formula <- .tv_swap(.tv_swap(s$formula, call("frailty", of), quote(frailty(.tv_c))), call("cluster", of), quote(cluster(.tv_c))); s })
  draws <- .sx_resample(length(rows_of), B, seed)
  idx <- seq_along(specs)[-1L]
  res <- lapply(seq_len(B), function(b) {
    rows <- unlist(rows_of[draws[b, ]], use.names = FALSE)
    db <- data[rows, , drop = FALSE]
    if (!is.null(cv)) db$.tv_c <- rep(seq_len(ncol(draws)), lengths(rows_of[draws[b, ]]))
    tryCatch({
      fb <- .tv_fit(cl0, specs[[1L]]$formula, specs[[1L]]$w, db, env); cbase <- .tv_coefs(fb)
      lapply(idx, function(i) {
        fi <- if (inherits(fits[[i]], "sx_tv_null")) .tv_null(fb, specs[[i]]$formula) else tryCatch(.tv_fit(cl0, specs[[i]]$formula, specs[[i]]$w, db, env), error = function(e) NULL)
        if (is.null(fi)) return(NULL)
        cn <- .tv_coefs(fi); sh <- intersect(cbase$name, cn$name)
        list(aic = .tv_ic_change(specs[[i]], .tv_pair(specs[[i]], fb, fi))[1L],
             coef = stats::setNames(.sx_ew("sub", cbase$est[match(sh, cbase$name)], cn$est[match(sh, cn$name)]), sh))
      })
    }, error = function(e) NULL)
  })
  res <- Filter(Negate(is.null), res)
  if (!length(res)) return(NULL)
  alpha <- .sx_ew("sub", 1, level); pr <- c(.sx_ew("div", alpha, 2), .sx_ew("sub", 1, .sx_ew("div", alpha, 2)))
  qs <- function(v) if (length(v)) .sx_quantile(v, pr) else c(NA_real_, NA_real_)
  aic <- list(); coef <- list()
  for (j in seq_along(idx)) {
    one <- Filter(Negate(is.null), lapply(res, `[[`, j))
    v <- vapply(one, function(o) o$aic, numeric(1)); v <- v[is.finite(v)]
    if (specs[[idx[j]]]$group == "model" && length(v)) {
      q <- qs(v)
      aic[[length(aic) + 1L]] <- data.frame(base = name, change = labs[idx[j]], aic_diff_lower = q[1L], aic_diff_upper = q[2L],
                                            share_new_better = .sx_ew("div", .sx_reduce("sum", .sx_ew("gt", v, 0)), length(v)), samples = length(v), B = B, stringsAsFactors = FALSE)
    }
    nm <- unique(unlist(lapply(one, function(o) names(o$coef))))
    for (k in nm) {
      d <- unlist(lapply(one, function(o) o$coef[k]), use.names = FALSE); d <- d[is.finite(d)]
      if (!length(d)) next
      q <- qs(d)
      # percentile bootstrap p-value of the difference: twice the smaller tail share, at most 1 
      # (count + 1) / (samples + 1): never exactly 0 (Davison & Hinkley 1997, ch. 4)
      tail <- .sx_ew("div", .sx_ew("add", .sx_ew("pmin", .sx_reduce("sum", .sx_ew("le", d, 0)), .sx_reduce("sum", .sx_ew("ge", d, 0))), 1), length(d) + 1L)
      coef[[length(coef) + 1L]] <- data.frame(base = name, change = labs[idx[j]], coefficient = k, boot_lower = q[1L], boot_upper = q[2L],
                                              boot_p = .sx_ew("pmin", .sx_ew("mul", 2, tail), 1), stringsAsFactors = FALSE)
    }
  }
  list(aic = if (length(aic)) do.call(rbind, aic), coef = if (length(coef)) do.call(rbind, coef))
}

# ----------------------------------------------------------------------------------------------
# methods
# ----------------------------------------------------------------------------------------------
.tv_summary <- function(x) {
  s <- x@fit
  if (is.null(s)) return(NULL)
  s <- s[, c("base", "change", "group", "npar_new", "aic_diff", "bic_diff", "chisq", "df", "p")]
  names(s)[names(s) == "npar_new"] <- "npar"
  # how far the other coefficients and their standard errors move (the whole content of a row of the design group)
  inf <- x@inference
  key <- paste(s$base, s$change)
  one <- function(f) vapply(key, function(k) {
    r <- inf[paste(inf$base, inf$change) == k & inf$coefficient != .tv_theta_label, , drop = FALSE]
    if (nrow(r)) f(r) else NA_real_
  }, numeric(1), USE.NAMES = FALSE)
  if (!is.null(inf)) {
    s$max_coef_change <- one(function(r) if (all(is.na(r$estimate_diff))) NA_real_ else .sx_reduce("maxabs", r$estimate_diff, na.rm = TRUE))
    s$max_se_ratio <- one(function(r) if (all(is.na(r$se_ratio))) NA_real_ else .sx_reduce("max", r$se_ratio, na.rm = TRUE))
  }
  pr <- x@prediction
  if (!is.null(pr)) {
    cvd <- if (x@folds >= 2L) "cv" else "apparent"
    m <- intersect(c("brier", "auc", "ibs"), pr$measure)[1L]
    if (!is.na(m)) {
      p1 <- pr[pr$data == cvd & pr$measure == m, , drop = FALSE]
      t1 <- if (all(is.na(p1$time))) NA_real_ else p1$time[1L]
      p1 <- p1[(is.na(p1$time) & is.na(t1)) | (!is.na(p1$time) & p1$time == t1), , drop = FALSE]
      key <- paste(p1$base, p1$change)
      s[[paste0(m, "_", cvd)]] <- p1$difference[match(paste(s$base, s$change), key)]
      s[[paste0("p_holm_", m)]] <- p1$p_holm[match(paste(s$base, s$change), key)]
    }
  }
  s
}

S7::method(summary, SurvXTermValue) <- function(object, ...) .tv_summary(object)

S7::method(as.data.frame, SurvXTermValue) <- function(x, row.names = NULL, optional = FALSE,
                                                      what = c("summary", "fit", "prediction", "inference", "complexity", "bootstrap", "changes"), ...) {
  what <- match.arg(what)
  r <- switch(what, summary = .tv_summary(x), fit = x@fit, prediction = x@prediction, inference = x@inference, complexity = x@complexity,
              bootstrap = x@bootstrap, changes = x@changes)
  if (is.null(r)) stop("there is no '", what, "' block: ", switch(what,
    bootstrap = "use B = to bootstrap the change of the AIC", prediction = "the prediction block could not be computed (see x@notes)",
    inference = "the models share no coefficient", "it is empty"), call. = FALSE)
  r
}

# ---- printing: a summary of all changes, or three tables for one change; the reading of the numbers is in the help page ----
.tv_fmtnum <- function(v, d = 3) ifelse(is.na(v), "", trimws(formatC(v, digits = d, format = "g")))
.tv_sgn <- function(v, d = 3) ifelse(is.na(v), "", paste0(ifelse(v > 0, "+", ""), trimws(formatC(v, digits = d, format = "g"))))
.tv_dif <- function(a, b) ifelse(is.na(a) | is.na(b), NA_real_, .sx_ew("sub", a, b))        # base - new

# Table 1: the model as fitted and the model with the change, general measures
.tv_table1 <- function(x, bs, ch) {
  f <- x@fit[x@fit$base == bs & x@fit$change == ch, , drop = FALSE]
  cx <- x@complexity[x@complexity$base == bs & x@complexity$change == ch, , drop = FALSE]
  cmp <- !is.na(f$aic_diff)                                   # likelihood-based differences only where the likelihoods are comparable
  row <- function(label, a, b, diff = TRUE, p = NA_real_, d = 5) data.frame(measure = label, `base` = .tv_fmtnum(a, d), `new` = .tv_fmtnum(b, d),
                                                                          `base - new` = if (diff) .tv_sgn(.tv_dif(a, b), d) else "", p = .tv_fmtnum(p, 2), check.names = FALSE, stringsAsFactors = FALSE)
  tb <- rbind(row("Events", f$nobs_base, f$nobs_new), row("Parameters", f$npar_base, f$npar_new), row("Coefficients", cx$ncoef_base, cx$ncoef_new),
              row("Log-likelihood", f$loglik_base, f$loglik_new, cmp, f$p), row("AIC", f$aic_base, f$aic_new, cmp), row("BIC", f$bic_base, f$bic_new, cmp),
              data.frame(measure = "Converged", `base` = "", `new` = if (is.na(f$converged)) "" else if (f$converged) "yes" else "no",
                         `base - new` = "", p = "", check.names = FALSE, stringsAsFactors = FALSE))
  list(table = tb, chisq = f$chisq, df = f$df, test = f$test)
}

# Table 2: the measures of prediction of both models, with the paired test where there is one
.tv_table2 <- function(x, bs, ch) {
  cmp <- if (!is.null(x@comparison)) x@comparison[[bs]]
  if (is.null(cmp)) return(NULL)
  sfx <- if (x@folds >= 2L) "_cv" else ""; dat <- if (x@folds >= 2L) "cv" else "apparent"
  tb <- cmp@table; if (!all(c("as fitted", ch) %in% tb$model)) return(NULL)
  pr <- x@prediction[x@prediction$base == bs & x@prediction$change == ch & x@prediction$data == dat, , drop = FALSE]
  nm <- c(brier = "Brier score", auc = "AUC", calib_error = "Calibration error", ici = "ICI", oe = "Observed/expected", d = "D (Royston-Sauerbrei)", r2_d = "R2_D")
  rows <- list()
  add <- function(label, a, b, p) rows[[length(rows) + 1L]] <<- data.frame(measure = label, `base` = .tv_fmtnum(a, 5), `new` = .tv_fmtnum(b, 5),
                                                                          `base - new` = .tv_sgn(.tv_dif(a, b), 5), `p (Holm)` = .tv_fmtnum(p, 2), check.names = FALSE, stringsAsFactors = FALSE)
  times <- sort(unique(tb$time))
  for (m in names(nm)) {
    col <- paste0(m, sfx); if (!col %in% names(tb)) next
    for (tm in times) {
      a <- tb[[col]][tb$model == "as fitted" & tb$time == tm]; b <- tb[[col]][tb$model == ch & tb$time == tm]
      if (!length(a) || !length(b) || (is.na(a) && is.na(b))) next
      pp <- pr$p_holm[pr$measure == m & !is.na(pr$time) & pr$time == tm]
      add(paste0(nm[[m]], if (length(times) > 1L || TRUE) paste0(", t = ", format(tm, digits = 3))), a, b, if (length(pp)) pp[1L] else NA_real_)
    }
  }
  ib <- cmp@integrated
  if (!is.null(ib) && paste0("ibs", sfx) %in% names(ib)) {
    a <- ib[[paste0("ibs", sfx)]][ib$model == "as fitted"]; b <- ib[[paste0("ibs", sfx)]][ib$model == ch]
    pp <- pr$p_holm[pr$measure == "ibs"]
    add("Integrated Brier score", a, b, if (length(pp)) pp[1L] else NA_real_)
  }
  if (!length(rows)) return(NULL)
  list(table = do.call(rbind, rows), data = dat)
}

# Table 3: every coefficient of both models
.tv_table3 <- function(x, bs, ch) {
  i <- x@inference[x@inference$base == bs & x@inference$change == ch, , drop = FALSE]
  if (!NROW(i)) return(NULL)
  tb <- data.frame(coefficient = i$coefficient, `base est` = .tv_fmtnum(i$estimate_base), `base SE` = .tv_fmtnum(i$se_base), `base p` = .tv_fmtnum(i$p_base, 2),
                   `new est` = .tv_fmtnum(i$estimate_new), `new SE` = .tv_fmtnum(i$se_new), `new p` = .tv_fmtnum(i$p_new, 2),
                   `base - new` = .tv_sgn(i$estimate_diff), `diff / SE(base)` = .tv_sgn(i$diff_over_se, 2), check.names = FALSE, stringsAsFactors = FALSE)
  if (x@B > 0L) {
    tb[[paste0("bootstrap ", format(100 * x@level), "% interval")]] <- ifelse(is.na(i$boot_lower), "", paste0("[", .tv_fmtnum(i$boot_lower), ", ", .tv_fmtnum(i$boot_upper), "]"))
    tb[["bootstrap p"]] <- .tv_fmtnum(i$boot_p, 2)
  }
  tb
}

S7::method(print, SurvXTermValue) <- function(x, change = NULL, ...) {
  op <- options(width = max(getOption("width"), 110L)); on.exit(options(op))
  keys <- unique(x@changes[, c("base", "change")])
  if (!is.null(change)) {
    sel <- if (is.numeric(change)) if (all(change %in% seq_len(nrow(keys)))) change else NA else which(keys$change %in% change)
    if (!length(sel) || anyNA(sel) || (is.character(change) && !all(change %in% keys$change)))
      stop("change: one of ", paste0("\"", unique(keys$change), "\"", collapse = ", "), " (or its number)", call. = FALSE)
    detail <- keys[sel, , drop = FALSE]
  } else detail <- if (nrow(keys) == length(unique(keys$base))) keys                              # one change per model: the three tables at once
  cat("Value of the terms of a model (", x@n, " subjects). Each row is ONE change (a term removed or added) compared with the model as fitted; ",
      "the changes are not added up.\nEvery difference is  base - new  =  (model as fitted) - (model with the change). Reading of the signs: ?term_value\n", sep = "")
  if (is.null(detail)) {
    s <- .tv_summary(x)
    tab <- data.frame(change = s$change, group = s$group, npar = .tv_fmtnum(s$npar, 3), dAIC = .tv_sgn(s$aic_diff), dBIC = .tv_sgn(s$bic_diff),
                      chisq = .tv_fmtnum(s$chisq), df = .tv_fmtnum(s$df, 2), p = .tv_fmtnum(s$p, 2), stringsAsFactors = FALSE)
    for (e in setdiff(names(s), c("base", "change", "group", "npar", "aic_diff", "bic_diff", "chisq", "df", "p")))
      tab[[e]] <- if (startsWith(e, "p_holm")) .tv_fmtnum(s[[e]], 2) else .tv_sgn(s[[e]])
    if (length(x@bases) > 1L) tab <- cbind(base = s$base, tab)
    cat("\n"); print(tab, row.names = FALSE, right = FALSE)
    cat("\nThe three tables of one change (both models, their measures, all coefficients): print(x, change = \"", keys$change[1L], "\")\n", sep = "")
  } else for (k in seq_len(nrow(detail))) {
    bs <- detail$base[k]; ch <- detail$change[k]
    grp <- x@changes$group[x@changes$base == bs & x@changes$change == ch]
    cat("\n", strrep("=", 3L), " ", if (length(x@bases) > 1L) paste0("[", bs, "] "), ch, " (", grp, ")\n", sep = "")
    t1 <- .tv_table1(x, bs, ch)
    cat("\nTable 1. General measures. base = the model as fitted, new = the model with the change\n"); print(t1$table, row.names = FALSE, right = FALSE)
    if (!is.na(t1$chisq)) cat("Likelihood-ratio test: chi-square ", .tv_fmtnum(t1$chisq), " on ", .tv_fmtnum(t1$df, 2), " df", if (!is.na(t1$test) && t1$test != "likelihood ratio") paste0("; ", sub("^likelihood ratio, ", "", t1$test)), ".\n", sep = "")
    else if (!is.na(t1$test) && startsWith(t1$test, "none")) cat("No test: ", sub("^none: ", "", t1$test), ".\n", sep = "")
    t2 <- if (x@prediction_done) .tv_table2(x, bs, ch)
    cat("\nTable 2. Measures of prediction", if (!is.null(t2)) paste0(" (", if (t2$data == "cv") paste0(x@folds, "-fold cross-validated") else "apparent, on the fitted data", "), p-value of the paired difference")
        else "", "\n", sep = "")
    if (!is.null(t2)) print(t2$table, row.names = FALSE, right = FALSE)
    else cat(if (!x@prediction_done) "Not computed: prediction = FALSE.\n" else if (grp == "design") "Not computed: a feature of the data design is not judged by prediction.\n" else "Not computed (see the notes below).\n")
    t3 <- .tv_table3(x, bs, ch)
    cat("\nTable 3. Coefficients: standard error, Wald p-value, and the difference between the two models\n")
    if (!is.null(t3)) print(t3, row.names = FALSE, right = FALSE) else cat("The models have no coefficient.\n")
  }
  if (!x@prediction_done) cat("Prediction columns are absent: prediction = FALSE.\n")
  if (any(x@changes$group == "design"))
    cat("Rows of group 'design' (delayed entry, cluster(), weights) only describe how the estimates move; they are no criterion for keeping the feature.\n")
  if (is.null(detail)) {
    why <- x@fit[!is.na(x@fit$test) & startsWith(x@fit$test, "none") & x@fit$group != "design", c("change", "test")]
    for (i in seq_len(nrow(why))) cat("No test or AIC for '", why$change[i], "': ", sub("^none: ", "", why$test[i]), "\n", sep = "")
  }
  for (n in x@notes) cat("Note: ", n, "\n", sep = "")
  cat("Tables: as.data.frame(x, what = \"fit\", \"prediction\", \"inference\", \"complexity\"); figure: plot(x).\n")
  invisible(x)
}

.tv_no <- function(what, why) { force(what); force(why); function(object, ...) stop(what, "() is not defined for the value of terms: ", why, call. = FALSE) }
S7::method(coef, SurvXTermValue) <- .tv_no("coef", "use coef() of the model, or as.data.frame(x, what = \"inference\") for the coefficients without and with each change")
S7::method(vcov, SurvXTermValue) <- .tv_no("vcov", "use vcov() of the model")
S7::method(confint, SurvXTermValue) <- .tv_no("confint", "use confint() of the model; the bootstrap interval of the change of the AIC is as.data.frame(x, what = \"bootstrap\")")
S7::method(logLik, SurvXTermValue) <- .tv_no("logLik", "the log-likelihoods are in as.data.frame(x, what = \"fit\")")
S7::method(residuals, SurvXTermValue) <- .tv_no("residuals", "use residuals() of the model")
S7::method(update, SurvXTermValue) <- .tv_no("update", "call term_value() again")
S7::method(nobs, SurvXTermValue) <- function(object, ...) object@n
S7::method(formula, SurvXTermValue) <- .tv_no("formula", "the formulas of the changes are in the call of the model")
local({
  g <- S7::new_external_generic("stats", "model.matrix", "object")
  S7::method(g, SurvXTermValue) <- .tv_no("model.matrix", "use model.matrix() of the model")
})

# ---- figure ----
.tv_plot_data <- function(x, measure, time, title, subtitle, xlab, ylab, caption) {
  measure <- match.arg(measure, c("brier", "auc", "ibs", "aic", "bic"))
  if (measure %in% c("aic", "bic")) {
    f <- x@fit[x@fit$group == "model", , drop = FALSE]
    est <- f[[paste0(measure, "_diff")]]; lo <- hi <- rep(NA_real_, nrow(f)); lab <- f$change; base <- f$base
    if (measure == "aic" && !is.null(x@bootstrap)) {
      b <- x@bootstrap[match(paste(f$base, f$change), paste(x@bootstrap$base, x@bootstrap$change)), ]
      lo <- b$aic_diff_lower; hi <- b$aic_diff_upper
    }
    lb <- list(title = paste0("Difference of the ", toupper(measure), " when a term is changed"), sub = paste0("base - new: positive means the model with the change has the lower ", toupper(measure), " (better); model terms only"),
               xlab = paste0(toupper(measure), " of the model as fitted minus the model with the change"), ylab = NULL)
    cap0 <- paste0("Each point is one change against the model as fitted; n = ", x@n, if (measure == "aic" && !is.null(x@bootstrap)) paste0("; bars: ", format(100 * x@level), "% bootstrap interval, B = ", x@B))
  } else {
    p <- x@prediction
    if (is.null(p)) stop("plot: the prediction block was not computed (see x@notes); use measure = \"aic\" or \"bic\"", call. = FALSE)
    dat <- if (x@folds >= 2L) "cv" else "apparent"
    p <- p[p$data == dat & p$measure == measure, , drop = FALSE]
    if (!nrow(p)) stop("plot: measure = \"", measure, "\" was not computed; give it in measures =", call. = FALSE)
    tm <- if (measure == "ibs") NA_real_ else if (is.null(time)) p$time[1L] else time
    # a time given as the result of an operation is the time of the table up to rounding
    if (!is.na(tm)) { p <- p[!is.na(p$time) & vapply(p$time, function(v) isTRUE(all.equal(v, tm)), logical(1)), , drop = FALSE]; if (!nrow(p)) stop("plot: time = ", format(tm), " is not one of the times: ", paste(format(x@times), collapse = ", "), call. = FALSE) }
    z <- .sx_qnorm(.sx_ew("add", 0.5, .sx_ew("div", x@level, 2)))
    est <- p$difference; lo <- .sx_ew("sub", p$difference, .sx_ew("mul", z, p$se)); hi <- .sx_ew("add", p$difference, .sx_ew("mul", z, p$se))
    lab <- p$change; base <- p$base
    lb <- list(title = paste0("Difference of the ", c(brier = "Brier score", auc = "AUC", ibs = "integrated Brier score")[[measure]], " when a term is changed"),
               sub = paste0(if (dat == "cv") paste0(x@folds, "-fold cross-validated") else "apparent", ", paired difference with ", format(100 * x@level), "% interval",
                            if (!is.na(tm)) paste0(", time ", format(tm, digits = 3))),
               xlab = paste0(c(brier = "Brier score", auc = "AUC", ibs = "Integrated Brier score")[[measure]], " of the model as fitted minus the model with the change"), ylab = NULL)
    cap0 <- paste0("base - new. ", if (measure == "auc") "Positive: the model with the change has the lower AUC (worse). " else "Positive: the model with the change has the lower score (better). ", "n = ", x@n, ".")
  }
  lb <- .sx_override(lb, title, subtitle, xlab, ylab)
  if (length(x@bases) > 1L) lab <- paste0("[", base, "] ", lab)
  list(lb = lb, caption = if (inherits(caption, "sx_auto")) cap0 else caption, est = est, lo = lo, hi = hi, lab = lab, base = base)
}

S7::method(plot, SurvXTermValue) <- function(x, measure = "brier", time = NULL, interval = TRUE, reference = TRUE, title = .sx_auto, subtitle = .sx_auto,
                                             xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, col = NULL, lwd = 2, pch = 16, ...) {
  .sx_check_args()
  p <- .tv_plot_data(x, measure, time, title, subtitle, xlab, ylab, caption)
  n <- length(p$est); col <- rep_len(col %||% .okabe_ito[1L], n)
  rng <- c(p$est, if (interval) c(p$lo, p$hi), if (reference) 0); rng <- rng[is.finite(rng)]
  xl <- if (length(rng)) c(.sx_reduce("min", rng), .sx_reduce("max", rng)) else c(-1, 1)
  # the left margin follows the longest label (in lines of the device), at most half of the width of the figure
  lab <- .sx_wrap_label(p$lab, max(18L, as.integer(graphics::par("din")[1L] * 4)))
  lm <- max(graphics::strwidth(lab, units = "inches")) / graphics::par("csi") + 1.2
  lm <- min(lm, 0.5 * graphics::par("din")[1L] / graphics::par("csi"))
  wide <- graphics::par("din")[1L] - (lm + 1) * graphics::par("csi")                      # width of the panel: texts are wrapped to it
  wrap <- function(s, per_inch) if (is.null(s) || !nzchar(s)) character() else strwrap(s, max(25L, as.integer(wide * per_inch)))
  head <- wrap(p$lb$title, 9); sub <- wrap(p$lb$sub, 13); xl2 <- wrap(p$lb$xlab, 11); cap <- wrap(p$caption, 15)
  op <- graphics::par(mar = c(3 + 1.1 * length(xl2) + 0.9 * length(cap), lm, 1.6 + 1.2 * length(head) + 0.9 * length(sub), 1)); on.exit(graphics::par(op))
  .sx_canvas(list(...), xl, c(0.5, n + 0.5), type = "n", yaxt = "n", xlab = "", ylab = "", ylim = c(n + 0.5, 0.5))
  graphics::axis(2, at = seq_len(n), labels = lab, las = 1, tick = FALSE)
  for (i in seq_along(xl2)) graphics::mtext(xl2[i], side = 1, line = 2.2 + 1.1 * (i - 1L))
  for (i in seq_along(cap)) graphics::mtext(cap[i], side = 1, line = 2.4 + 1.1 * length(xl2) + 0.9 * (i - 1L), cex = 0.72)
  for (i in seq_along(sub)) graphics::mtext(sub[i], side = 3, line = 0.5 + 0.9 * (length(sub) - i), cex = 0.8)
  for (i in seq_along(head)) graphics::mtext(head[i], side = 3, line = 0.8 + 0.9 * length(sub) + 1.2 * (length(head) - i), cex = 1.1, font = 2)
  if (reference) graphics::abline(v = 0, col = "grey55", lty = 3)
  if (interval) { ok <- is.finite(p$lo) & is.finite(p$hi); graphics::segments(p$lo[ok], seq_len(n)[ok], p$hi[ok], seq_len(n)[ok], col = col[ok], lwd = lwd) }
  graphics::points(p$est, seq_len(n), pch = pch, col = col, cex = 1.2)
  invisible(x)
}

S7::method(autoplot, SurvXTermValue) <- function(object, measure = "brier", time = NULL, interval = TRUE, reference = TRUE, title = .sx_auto, subtitle = .sx_auto,
                                                 xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, col = NULL, lwd = 0.8, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  .sx_check_args()
  p <- .tv_plot_data(object, measure, time, title, subtitle, xlab, ylab, caption)
  d <- data.frame(change = factor(p$lab, levels = rev(unique(p$lab))), est = p$est, lo = p$lo, hi = p$hi)
  col <- rep_len(col %||% .okabe_ito[1L], nrow(d))
  g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$est, y = .data$change))
  if (reference) g <- g + ggplot2::geom_vline(xintercept = 0, colour = "grey55", linetype = 3)
  if (interval && any(is.finite(d$lo))) g <- g + ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$lo, xmax = .data$hi), height = 0.2, linewidth = lwd, colour = col, na.rm = TRUE)
  g + ggplot2::geom_point(size = 2.2, colour = col) +
    ggplot2::labs(x = p$lb$xlab, y = p$lb$ylab, title = p$lb$title, subtitle = p$lb$sub, caption = p$caption) + ggplot2::theme_classic(base_size = 11)
}
