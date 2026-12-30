# compare_models() and the refit loop shared with model_scan(). Orchestration only: the folds and every measure come from the
# C++ core, and every model is fitted by its public function (docs/R9_S2_DESIGN.md).

# predicted risk of the event (one event type) or cumulative incidence of the cause: the models of this package for one event type
# predict survival (frailty models: for a new cluster)
.cv_predict <- function(fit, nd, times, cause) {
  .cv_refuse(fit, cause)
  if (!S7::S7_inherits(fit)) return(.assess_check(.sx_foreign_risk(fit, nd, times, cause), nrow(nd), times, ""))
  if (S7::S7_inherits(fit, PseudoGLMFit) && fit@type == "survival")          # one type of event (.cv_refuse): the risk is one minus the survival
    return(.assess_special(fit, nd, times, cause, "pseudo_glm()"))
  if (S7::S7_inherits(fit, CoxFit) || S7::S7_inherits(fit, ParSurvFit) || S7::S7_inherits(fit, CureFit) ||
      S7::S7_inherits(fit, FrailtyFit))
    return(.sx_ew("complement", as.matrix(stats::predict(fit, nd, times = times, type = "survival"))))
  r <- stats::predict(fit, newdata = nd, times = times, cause = cause)
  # a direct binomial fit has one time and predicts a vector: a one-column matrix, as every other model gives
  if (S7::S7_inherits(fit, BinRegFit)) r <- matrix(r, ncol = 1L)
  .sx_need_probability(r)
  # as assess(): the identity link of pseudo_glm() can leave [0, 1]; such values are refused, never clipped
  if (S7::S7_inherits(fit, PseudoGLMFit) && all(is.finite(r)) && (.sx_reduce("min", as.double(r)) < 0 || .sx_reduce("max", as.double(r)) > 1))
    stop("the pseudo-observation model with link \"", fit@link, "\" predicts values outside [0, 1], which are not probabilities; ",
         "refit it with link = \"logit\", \"cloglog\" or \"log\"", call. = FALSE)
  r
}

.sx_is_landmark_super <- function(fit) S7::S7_inherits(fit, LandmarkSuperFit) || S7::S7_inherits(fit, LandmarkSuperCSCFit) ||
  S7::S7_inherits(fit, LandmarkSuperBinFit)

# The risk in the window after a time s of a subject event-free at s, from a model of the whole follow-up (landmark = s of
# assess() and compare_models()): with one event type (F(s+t) - F(s)) / (1 - F(s)); with competing events
# (F_c(s+t) - F_c(s)) / (1 - sum_k F_k(s)), which needs the incidences of all causes (event-free probability at s). Evaluation on
# With fg() models, which model one cause, the other causes are fitted by fg() with the same formula and the incidences are made
# coherent (cif_coherent(): their sum does not exceed 1); an extension, checked in validation/landmark_entry. The subjects
# at risk at s as van Houwelingen (2007), sec. 2; with delayed entry, the hazard after s of those who entered by s is
# that of the population under independent entry (Keiding, "Delayed entry", Encyclopedia of Biostatistics). K: number of event
# types of the data. All arithmetic in the core.
.sx_window_risk <- function(fit, nd, times, cause, s, K) {
  if (is.null(s)) return(.cv_predict(fit, nd, times, cause))
  .cv_refuse(fit, cause)
  at <- c(s, .sx_ew("add", as.double(times), s))
  one <- function(k) as.matrix(.cv_predict(fit, nd, at, k))
  fg_all <- attr(fit, "sx_causes", exact = TRUE)           # the fg() fits of every cause (.sx_fg_all_causes)
  if (K > 1L && !is.null(fg_all)) {
    .sx_same_cause(fit@cause, cause)
    est <- do.call(cif_coherent, c(unname(fg_all), list(newdata = nd, times = unique(at), interval = FALSE)))@estimates
    one <- function(k) {
      e <- est[est$cause == k, ]
      F <- matrix(e$coherent, nrow(nd), length(unique(at)), byrow = TRUE)
      F[, match(at, unique(at)), drop = FALSE]
    }
  }
  if (S7::S7_inherits(fit, BinRegFit) || S7::S7_inherits(fit, BinRegJointFit) || S7::S7_inherits(fit, PseudoGLMFit))
    stop("landmark: cifreg_binom() and pseudo_glm() model the risk at chosen times from time 0 and give no risk after a later time", call. = FALSE)
  if (K == 1L) {
    Fk <- one(1L); Fc <- Fk; gone <- Fk[, 1L]
  } else {
    all_causes <- !is.null(fg_all) || S7::S7_inherits(fit, CSCFit) || S7::S7_inherits(fit, ParCSCFit) ||
      (S7::S7_inherits(fit, DirectCIFFit) && fit@estimation != "weighted") || (S7::S7_inherits(fit, SurvXForest) && fit@family == "competing")
    if (!all_causes)
      stop("landmark: with competing events the risk after ", format(s), " of a subject still event-free needs the incidences of every cause; ",
           "use csc(), directcif() (joint or constrained) or a competing-risks rforest()", call. = FALSE)
    every <- lapply(seq_len(K), one)
    Fc <- every[[cause]]; gone <- every[[1L]][, 1L]
    for (k in seq_len(K)[-1L]) gone <- .sx_ew("add", gone, every[[k]][, 1L])
  }
  nt <- length(times); n <- nrow(Fc)
  left <- .sx_ew("complement", gone)
  none <- .sx_cmp("le", left, 1e-12)
  if (any(none))
    stop("landmark: for ", sum(none), " subject(s) still event-free at ", format(s), " the model gives no probability of being event-free ",
         "at that time, so their later risk is not defined; the model does not fit these subjects (try another model or an earlier time)",
         call. = FALSE)
  r <- .sx_ew("div", .sx_ew("sub", Fc[, -1L, drop = FALSE], rep(Fc[, 1L], nt)), rep(left, nt))
  matrix(.sx_ew("pmin", .sx_ew("pmax", as.double(r), 0), 1), n, nt)
}

# the fg() fits of causes 1..K for the window risk of an fg() model: its stored call with cause = k, on the data of the fit (the
# first of `sources` on which the call gives back the coefficients of the model)
.sx_fg_all_causes <- function(fit, K, sources, env, lab) {
  call <- fit@model_call
  call[[1L]] <- fg
  call$formula <- attr(fit@terms, "sx_formula") %||% stats::formula(fit)       # with its strata(), cluster() and offset() terms
  call$data <- quote(.sx_train)
  again <- function(train, k) {
    e <- new.env(parent = env); assign(".sx_train", train, envir = e)
    cl <- call; cl$cause <- k
    if (!is.null(fit@weights) && length(fit@weights) == nrow(train)) cl$weights <- fit@weights   # the values: weights = data$w names a variable of the caller
    suppressWarnings(eval(cl, e))
  }
  for (src in sources) {
    train <- tryCatch(src(), error = function(e) NULL)
    if (!is.data.frame(train)) next
    own <- tryCatch(again(train, fit@cause), error = function(e) NULL)
    # the same subjects and the same model: a shifted covariate would leave the coefficients unchanged, not the predictions
    if (is.null(own) || !isTRUE(all.equal(own@time, fit@time)) || !identical(own@status, fit@status) ||
        !isTRUE(all.equal(unname(stats::coef(own)), unname(stats::coef(fit)), tolerance = 1e-8))) next
    at <- max(fit@time); rows <- utils::head(train, 5L)
    if (!isTRUE(all.equal(stats::predict(own, newdata = rows, times = at), stats::predict(fit, newdata = rows, times = at), tolerance = 1e-8))) next
    return(lapply(seq_len(K), function(k) if (k == fit@cause) fit else tryCatch(again(train, k), error = function(e)
      stop(lab, ": landmark: the fg() model of cause ", k, ", needed for the risk of being event-free, could not be fitted (",
           conditionMessage(e), "); use csc() or directcif()", call. = FALSE))))
  }
  stop(lab, ": landmark: the fg() models of the other causes have to be fitted on the data of the model, and fitting its stored call ",
       "again does not give the model back (the data of the fit are not available, or an argument cannot be evaluated); ",
       "give the data of the fit, or use csc() or directcif()", call. = FALSE)
}

# a prediction that is not a probability (a linear predictor, a time, a percentage) is refused, never scored
.sx_need_probability <- function(r) {
  v <- as.double(r); v <- v[is.finite(v)]
  if (length(v) && (.sx_cmp("lt", .sx_reduce("min", v), -1e-8) || .sx_cmp("gt", .sx_reduce("max", v), 1 + 1e-8)))
    stop("predict() of this model gives values outside [0, 1], which are not probabilities of the event", call. = FALSE)
  invisible(r)
}

# a forest of numbers, classes or pseudo-values predicts no risk of an event over time
.sx_risk_forest <- function(fit, name = "")
  if (S7::S7_inherits(fit, SurvXForest) && !fit@family %in% c("survival", "competing"))
    stop(name, "a ", .rf_family_names[[fit@family]], " predicts no risk of an event over time; fit rforest() with Event(time, status) as the response and without pseudo_time",
         call. = FALSE)

# fits whose predict() would not give the risk of `cause` from the start of follow-up: stop with what to use instead
.cv_refuse <- function(fit, cause) {
  if (is.null(fit) || (is.atomic(fit) && !is.object(fit)) || is.function(fit) || is.data.frame(fit))
    stop("the function of this model did not return a fitted model but an object of class '", class(fit)[1L], "'", call. = FALSE)
  if ((is.list(fit) && !is.object(fit)) || inherits(fit, "SurvXTest"))
    stop("the function of this model did not return a fitted model but a plain list (as logrank_test() does)", call. = FALSE)
  if (S7::S7_inherits(fit, LandmarkFit) || S7::S7_inherits(fit, LandmarkSuperFit) || S7::S7_inherits(fit, LandmarkSuperCSCFit) ||
      S7::S7_inherits(fit, LandmarkSuperBinFit))
    stop("a landmark model predicts from a landmark time, not from the start of follow-up, so it cannot be compared here; ",
         "evaluate a landmark supermodel with assess(fit, time = , status = , data = , landmark = )", call. = FALSE)
  if (S7::S7_inherits(fit, SurvXCausalForest))
    stop("a causal forest predicts the effect of a treatment, not the risk of an event; compare regression models or rforest()", call. = FALSE)
  .sx_risk_forest(fit)
  if (S7::S7_inherits(fit, TimeEffects))
    stop("time_effects() describes how effects change with time; compare the model it was made from", call. = FALSE)
  if (S7::S7_inherits(fit, KMFit) || S7::S7_inherits(fit, AJFit))
    stop("km() and aj() give curves of groups, not a prediction for each subject; compare regression models", call. = FALSE)
  if (S7::S7_inherits(fit, PseudoGLMFit)) {
    if (fit@type == "survival") .sx_pseudo_survival(fit)
    else if (fit@type != "cuminc") stop("pseudo_glm(type = \"", fit@type, "\") does not model the risk of an event; use type = \"cuminc\"", call. = FALSE)
  }
  if (S7::S7_inherits(fit, FineGrayFit) || S7::S7_inherits(fit, BinRegFit) || S7::S7_inherits(fit, PseudoGLMFit) ||
      S7::S7_inherits(fit, SurvXFGPath))
    .sx_same_cause(fit@cause, cause)
  if (S7::S7_inherits(fit, FrailtyFit) && !is.null(fit@fg_cause)) .sx_same_cause(fit@fg_cause, cause)
}

# the model was fitted to one type of event (competing events, if any, were censored or left out)
.sx_one_type <- function(fit) {
  if (S7::S7_inherits(fit)) {
    st <- tryCatch(fit@status, error = function(e) NULL)
    return(is.numeric(st) && length(st) > 0L && !any(st > 1))
  }
  if (inherits(fit, "rfsrc")) return(identical(fit$family, "surv"))
  inherits(fit, c("coxph", "cph", "psm", "survreg", "flexsurvreg", "ranger")) && !inherits(fit, "coxphms")
}
.sx_one_type_text <- function(lab)
  paste0(lab, ": the model was fitted with one type of event, but the outcome has competing events. A risk that treats them as censored is too high as a cumulative incidence of the ",
         "cause (Austin et al. 2016); use csc(), fg() or directcif() with every type of event in Event(time, status)")
.sx_pseudo_survival <- function(fit, pre = "")
  if (!.sx_one_type(fit))
    stop(pre, "pseudo_glm(type = \"survival\") models the survival free of any event; with competing events it does not give the risk of one cause: use type = \"cuminc\"", call. = FALSE)

# An AUC whose whole interval is below 0.5: the predictions rank the subjects in the wrong direction. The usual reasons are survival probabilities
# given as risks and a status coded 1 = censored, 2 = event
.sx_below_half <- 0.499999            # an AUC of 0.5 (the same prediction for everybody) comes out as 0.5 up to rounding and is no wrong direction
.sx_reversed_text <- function(lab, times, auc, upper) {
  j <- which(is.finite(upper) & .sx_cmp("lt", upper, .sx_below_half))
  if (!length(j)) return(NULL)
  paste0(lab, ": the AUC at time ", paste(format(times[j]), collapse = ", "), " is ", paste(.num(auc[j], 3L), collapse = ", "), ", with its whole interval below 0.5: the subjects with the event ",
         "have LOWER predicted risks than the others. Check that the predictions are risks and not survival probabilities (then give 1 - survival), and that status is coded ",
         "0 = censored, 1, 2, ... = the causes")
}

# a model fitted for one cause cannot predict another one
.sx_same_cause <- function(fitted, cause) {
  if (!is.null(cause) && any(cause != fitted))
    stop("the model was fitted for cause ", fitted, " and cannot predict cause ", cause[[1L]], "; fit it with cause = ",
         cause[[1L]], call. = FALSE)
}

# predict(): arguments that a method receives in `...` and does not have are refused, so that a misspelt argument or a cause
# the model cannot give is never answered with the default result. fitted: the cause of the model, "single" (one event type),
# "all" (every cause in the result) or NULL (the method has its own cause argument, or cause has no meaning).
.sx_predict_args <- function(dots, what, fitted = NULL, allowed = character()) {
  env <- parent.frame()
  if (exists("object", envir = env, inherits = FALSE)) .sx_warn_converged(list(object = env$object), env)
  if (!length(dots)) return(invisible())
  nm <- names(dots)
  if (is.null(nm)) nm <- rep("", length(dots))
  if ("cause" %in% nm && !is.null(fitted)) .sx_check_cause(fitted, dots[["cause"]], paste("predict() of", what))
  if ("type" %in% nm && "type" %in% allowed && !identical(dots[["type"]], "cif") && !identical(dots[["type"]], "rmtl"))
    stop("predict() of ", what, " has no type = \"", as.character(dots[["type"]])[1L], "\": it gives the cumulative incidence", call. = FALSE)
  bad <- nm[!nm %in% c(if (!is.null(fitted)) "cause", allowed)]
  if (length(bad))
    stop("predict() of ", what, " has no argument ", if (nzchar(bad[1L])) paste0("'", bad[1L], "'") else "at this position",
         "; see the help page of the model", call. = FALSE)
}

.sx_check_cause <- function(fitted, cause, what) {
  if (is.null(cause)) return(invisible())
  if (identical(fitted, "all"))
    stop(what, " gives every cause; take the cause from the result instead of cause =", call. = FALSE)
  if (identical(fitted, "single")) {
    if (length(cause) != 1L || is.na(cause) || cause != 1) stop("the model has one event type: cause must be 1", call. = FALSE)
  } else .sx_same_cause(fitted, cause)
}

# a landmark supermodel is fitted to stacked data and predicts from a landmark time: what needs one distribution from the
# start of follow-up, or independent rows, is refused
.sx_no_supermodel <- function(fit, what, use = "predict(fit, newdata, landmark = ) gives the risks of the supermodel") {
  if (S7::S7_inherits(fit, LandmarkSuperFit) || S7::S7_inherits(fit, LandmarkSuperCSCFit) || S7::S7_inherits(fit, LandmarkSuperBinFit))
    stop(what, " is not available for a landmark supermodel, which is fitted to stacked data and predicts from a landmark time; ",
         use, call. = FALSE)
}

# coef(), vcov(), confint(), residuals(), plot() of a model: cause = must be that of the model
.sx_method_cause <- function(dots, object, what) {
  if (!"cause" %in% names(dots)) return(invisible())
  is_a <- function(class) S7::S7_inherits(object, class)
  fitted <- if (is_a(CSCFit) || is_a(ParCSCFit)) "all"
            else if (is_a(FineGrayFit) || is_a(BinRegFit) || is_a(PseudoGLMFit) || is_a(SurvXFGPath) || is_a(SurvXPredictiveBound)) object@cause
            else if (is_a(FrailtyFit)) { if (is.null(object@fg_cause)) "single" else object@fg_cause }
            else if (is_a(DirectCIFFit)) { if (object@estimation == "weighted" && length(object@interest) == 1L) object@interest else "all" }
            else if (is_a(SurvXCausalForest)) "single"
            else if (is_a(CoxFit) || is_a(ParSurvFit) || is_a(CureFit) || is_a(KMFit)) "single"
            else "all"
  .sx_check_cause(fitted, dots[["cause"]], what)
}

# rows of a matrix of intervals chosen by confint(parm = )
.sx_parm_rows <- function(out, parm, what = "coefficient") {
  if (is.logical(parm) && length(parm) == nrow(out) && !anyNA(parm)) parm <- which(parm)
  if (is.numeric(parm) && length(parm) && !anyNA(parm) && all(parm < 0)) {               # all but these, as everywhere in R
    if (!all(parm %in% -seq_len(nrow(out)))) stop("parm: there is no ", what, " '", parm[!parm %in% -seq_len(nrow(out))][1L], "'", call. = FALSE)
    parm <- seq_len(nrow(out))[parm]
  }
  if (!length(parm)) stop("parm chooses no ", what, call. = FALSE)
  known <- if (is.character(parm)) parm %in% rownames(out) else parm %in% seq_len(nrow(out))
  if (!all(known)) stop("parm: there is no ", what, " '", parm[!known][1L], "'", call. = FALSE)
  out[parm, , drop = FALSE]
}

# the checks of the data that compare_models() and model_scan() share. The dot of a formula is written out, so that every model gets the
# same covariates in every training set; rows with a missing value in a variable are removed
.sx_compare_data <- function(formula, data) {
  if ("." %in% all.vars(formula)) formula <- .sx_undot(formula, data)
  vars <- intersect(all.vars(formula), names(data))
  list(formula = formula, data = data[stats::complete.cases(data[, vars, drop = FALSE]), , drop = FALSE])
}
.sx_compare_aligned <- function(n, data) {
  if (n != nrow(data))
    stop("a term of the formula has no value in ", nrow(data) - n, " row(s) where data has no missing value, for example the logarithm of a ",
         "negative number: every model needs the same subjects, so remove these rows or make the variable a column of data", call. = FALSE)
}
.sx_compare_cause <- function(cause) {
  if (!is.numeric(cause) || length(cause) != 1L || !is.finite(cause) || cause < 1 || cause != trunc(cause))
    stop("cause must be a whole number, 1 or larger", call. = FALSE)
  as.integer(cause)
}
# the list of models = : sx_model() objects, which name themselves, and named functions
.sx_compare_models_arg <- function(models) {
  if (inherits(models, "sx_model")) models <- list(models)
  if (!is.list(models) || !length(models) || !all(vapply(models, is.function, logical(1))))
    stop("models must be a list of sx_model() objects and functions function(formula, data)", call. = FALSE)
  for (i in seq_along(models)) if (!is.primitive(models[[i]])) {
    a <- names(formals(models[[i]]))
    if (length(a) < 2L && !"..." %in% a)
      stop("models: the function '", names(models)[i] %||% i, "' must have two arguments, function(formula, data): the formula of the comparison and the rows of a training set", call. = FALSE)
  }
  labs <- names(models) %||% rep("", length(models))
  for (i in which(!nzchar(labs))) labs[i] <- attr(models[[i]], "sx_name") %||% ""
  if (any(!nzchar(labs))) stop("models: give a name to every function in the list, such as list(\"my model\" = function(formula, data) ...)", call. = FALSE)
  stats::setNames(models, labs)
}
.sx_compare_unique <- function(labs) {
  if (anyDuplicated(labs)) stop("models: two models are named '", labs[anyDuplicated(labs)], "'; give them different names", call. = FALSE)
}
# times beyond the last observed time, as in assess(): computed and flagged, because no censoring weight can be estimated there
# (Gerds and Schumacher 2006)
.sx_compare_late <- function(times, time, fn, landmark = NULL) {
  last <- .sx_reduce("max", as.double(time)); out <- times[times > last]
  if (length(out))
    warning(fn, ": UNRELIABLE VALUES at time ", paste(format(out), collapse = ", "), ": beyond the last observed time (", format(last),
            if (!is.null(landmark)) ", counted from the landmark", "). No subject is under observation there, so the measures cannot be ",
            "interpreted; give times up to ", format(last), call. = FALSE)
}

# folds 1..folds of cross-validation, the same in every function: stratified by the event status, or whole clusters when the
# data are clustered (cluster() or frailty()). Stratified folds as used for survival and ordinal outcomes, e.g. Hornung (2020),
# Journal of Classification 37:4-17; the stratification by status was adopted on 2026-12-15.
.sx_cv_folds <- function(status, cluster, folds, seed) {
  if (is.null(cluster) && length(status) < folds) stop("fewer subjects (", length(status), ") than folds (", folds, ")", call. = FALSE)
  if (!is.null(cluster)) .scan_folds_cluster(cluster, folds, seed) else .sx_folds(status, folds, seed)
}

# Every candidate fitted to the full data and, for folds >= 2, to the other folds of every fold (K-fold cross-validation,
# Hastie, Tibshirani & Friedman 2009, sec. 7.10). cands: list of list(name, fit = function(formula, data), risk =
# function(fit, newdata)) with risk a finite n x nt matrix. Per candidate: fitted, why (reason when not fitted), fit, app (risks of
# the full-data fit), pooled (out-of-fold risks, NA in the rows of a failed fold), failed and not_converged (numbers of folds).
# fixed: the columns that a model of chosen times fills (model_scan(): the requested times, without the grid of the integrated score).
.sx_crossfit <- function(formula, data, cands, nt, folds, fold, verbose = FALSE, fixed = NULL) {
  n <- nrow(data)
  ok <- function(r, nn, fit) !is.null(r) && is.matrix(r) && nrow(r) == nn && ncol(r) == nt &&
    all(is.finite(if (!is.null(fixed) && .sx_fixed_time(fit)) r[, fixed] else r))
  lapply(cands, function(cd) {
    if (verbose) message("model_scan: ", cd$name)
    why <- "could not be fitted"                       # the reason is kept: a model that cannot use strata() or offset() says so
    full <- tryCatch(cd$fit(formula, data), error = function(e) { why <<- paste0("could not be fitted: ", conditionMessage(e)); NULL })
    if (!is.null(full)) why <- "gives no predicted risk for every row of data at every time"
    else if (why == "could not be fitted") why <- "could not be fitted: its function returned nothing"
    app <- if (is.null(full)) NULL else tryCatch(cd$risk(full, data), error = function(e) { why <<- paste0("could not predict: ", conditionMessage(e)); NULL })
    if (!ok(app, n, full)) return(list(fitted = FALSE, why = why, fit = NULL, app = NULL, pooled = NULL, failed = NA_integer_, not_converged = NA_integer_))
    pooled <- NULL; failed <- 0L; notconv <- 0L
    if (folds >= 2L) {
      pooled <- matrix(NA_real_, n, nt)
      for (k in seq_len(folds)) {
        te <- fold == k
        fk <- tryCatch(suppressWarnings(cd$fit(formula, data[!te, , drop = FALSE])), error = function(e) NULL)
        rk <- if (is.null(fk)) NULL else tryCatch(suppressWarnings(cd$risk(fk, data[te, , drop = FALSE])), error = function(e) NULL)
        if (!ok(rk, sum(te), fk)) { failed <- failed + 1L; next }
        notconv <- notconv + !.scan_converged(fk)        # the predictions are kept and the fold is counted
        pooled[te, ] <- rk
      }
    }
    list(fitted = TRUE, why = NA_character_, fit = full, app = unname(app), pooled = pooled, failed = failed, not_converged = as.integer(notconv))
  })
}

.sx_model_types <- c("cox", "csc", "fg", "directcif", "parsurv", "cure", "fg_path", "rforest", "cifreg_binom", "pseudo_glm")

# the models of the risk at chosen times: they give no risk at another time
.sx_fixed_time <- function(fit) S7::S7_inherits(fit, BinRegFit) || S7::S7_inherits(fit, BinRegJointFit) || S7::S7_inherits(fit, PseudoGLMFit)

# readable name of a model made by sx_model()
.sx_model_name <- function(model, a) {
  par <- function(b) .par_label[[.par_dist(b)]]
  lab <- function(x) if (inherits(x, "formula")) paste(deparse(x), collapse = "")
                     else paste0(names(x), ": ", vapply(x, function(v) paste(deparse(v), collapse = ""), ""), collapse = "; ")
  switch(model,
    cox = "Cox",
    fg = "Fine-Gray",
    csc = {
      b <- a$baseline %||% "cox"
      if (identical(b, "cox")) "cause-specific Cox"
      else paste0("parametric ", paste(vapply(b, par, ""), collapse = "/"),
                  if (any(tolower(b) == "rp")) paste0(" (df ", a$df %||% 3L, ")"), " cause-specific")
    },
    directcif = {
      e <- a$estimation %||% "joint"
      paste0("direct ", paste(a$baseline %||% "gompertz", collapse = "/"), " ", paste(a$link %||% "PH", collapse = "/"),
             if (identical(e, "weighted")) ", weighted",
             if (identical(e, "constrained")) paste0(", constrained (G ", paste(a$cond %||% "weibull", collapse = "/"), ")"),
             if (!is.null(a$timing)) paste0(", timing ", lab(a$timing)), if (!is.null(a$shape)) paste0(", shape ", lab(a$shape)))
    },
    parsurv = paste0("parametric ", par(a$baseline %||% "weibull"), if (!is.null(a$scale)) paste0(" (", a$scale, ")")),
    cure = paste0("cure ", a$type %||% "mixture", " ", par(a$baseline %||% "weibull")),
    fg_path = paste0("penalised Fine-Gray (", a$penalty %||% "lasso", ")"),
    rforest = "random forest",
    cifreg_binom = if (is.null(a$exposure)) paste0("binomial, ", a$link %||% "logit", " link")
                   else paste0("joint binomial, ", paste(a$effect %||% "RR", collapse = "/"), " of ", paste(a$exposure, collapse = ""), if (isFALSE(a$constant)) " by time"),
    pseudo_glm = paste0("pseudo-observations, ", a$link %||% "identity", " link"))
}

# measures = of assess() and compare_models(): "auto" or names of `all`; a wrong name is named, with what to write instead
.sx_check_measures <- function(measures, all, fn = NULL) {
  if (identical(measures, "auto")) return(measures)
  msg <- paste0("measures: \"auto\" or any of ", paste0("\"", all, "\"", collapse = ", "))
  pre <- if (is.null(fn)) "" else paste0(fn, ": ")
  if (!is.character(measures) || !length(measures) || anyNA(measures)) stop(pre, msg, call. = FALSE)
  bad <- setdiff(measures, all)
  if (length(bad)) {
    b <- bad[1L]; low <- tolower(b)
    part <- c(ipa = "brier", oe = "calibration", ici = "calibration", e50 = "calibration", e90 = "calibration", calib_error = "calibration")
    hint <- if (b == "auto") "\"auto\" is used alone: to add a measure, list every one that is wanted"
            else if (low %in% all) paste0("names are in lower case: \"", low, "\"")
            else if (low %in% names(part) && part[[low]] %in% all) paste0("it is reported with measures = \"", part[[low]], "\"")
            else if (low == "cindex") "the concordance index is not a proper measure for risks at a time horizon (Blanche et al. 2019); assess(measures = \"cindex\") or cindex() give it for one model"
            else if (low %in% c("slope", "decision", "roc")) "it is a figure or a number of one model: use assess() on the fitted model"
    stop(pre, "\"", b, "\" is not a measure here", if (!is.null(hint)) paste0("; ", hint), ". ", msg, call. = FALSE)
  }
  unique(measures)
}

#' @rdname compare_models
#' @param model the name of a fitting function of the package: \code{"cox"}, \code{"csc"}, \code{"fg"}, \code{"directcif"},
#'   \code{"parsurv"}, \code{"cure"}, \code{"fg_path"}, \code{"rforest"}, \code{"cifreg_binom"} or \code{"pseudo_glm"}. The last two
#'   model the risk at chosen times and are fitted at the \code{times} of the comparison, unless \code{time} (\code{times} for
#'   \code{pseudo_glm()}) is given here; \code{cifreg_binom()} takes several times only with \code{exposure},
#'   which is taken out of the formula of the comparison.
#' @param ... arguments of that function, by name, for example \code{link = "PO"}. \code{formula}, \code{data}, \code{cause} and
#'   \code{weights} are not given here: the first three come from \code{compare_models()}, and a vector of weights cannot follow
#'   the folds.
#' @param name the name of the model in the tables. \code{NULL}: a name made from the model and its arguments.
#' @export
sx_model <- function(model, ..., name = NULL) {
  .sx_check_args()
  if (!is.character(model) || length(model) != 1L || !model %in% .sx_model_types)
    stop("sx_model(): model must be one of ", paste0("\"", .sx_model_types, "\"", collapse = ", "),
         "; any other model is given to compare_models() as a function(formula, data)", call. = FALSE)
  args <- list(...)
  if (length(args) && (is.null(names(args)) || any(!nzchar(names(args)))))
    stop("sx_model(): the arguments of ", model, "() must be named", call. = FALSE)
  if ("weights" %in% names(args))
    stop("sx_model(): weights is a vector for all rows and cannot follow the folds; give a function(formula, data) that takes ",
         "the weights from a column of data", call. = FALSE)
  if (any(c("formula", "data", "cause") %in% names(args)))
    stop("sx_model(): formula, data and cause are given to compare_models()", call. = FALSE)
  takes <- names(formals(get(model, mode = "function")))
  bad <- setdiff(names(args), takes)
  if (length(bad)) stop("sx_model(): ", model, "() has no argument ", paste(bad, collapse = ", "), call. = FALSE)
  if (!is.null(name) && (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name)))
    stop("sx_model(): name must be one string", call. = FALSE)
  force(model)
  has_cause <- "cause" %in% takes && !(model == "cifreg_binom" && !is.null(args$exposure)) && !(model == "pseudo_glm" && identical(args$type, "survival"))
  # the models of the risk at chosen times are fitted at the times of the comparison, unless their own are given
  at <- switch(model, cifreg_binom = "time", pseudo_glm = "times", NULL)
  out <- function(formula, data, cause = 1L, times = NULL) {
    if (!is.null(at) && is.null(args[[at]])) {
      if (is.null(times)) stop(model, "() needs ", at, " = ", call. = FALSE)
      if (model == "cifreg_binom" && is.null(args$exposure) && length(times) > 1L)
        stop("cifreg_binom() of one cause is a model of one time: compare at one time, give exposure = (all causes together, at several times), or use pseudo_glm()", call. = FALSE)
      args[[at]] <- times
    }
    if (model == "cifreg_binom" && is.character(args$exposure) && length(args$exposure) == 1L)
      formula <- .mg_without(formula, args$exposure)        # cifreg_binom() takes it as an argument, the other models as a term
    do.call(model, c(list(quote(formula), quote(data)), if (has_cause) list(cause = cause), args))
  }
  structure(out, class = c("sx_model", "function"), sx_model = model, sx_args = args, sx_name = name %||% .sx_model_name(model, args))
}

# the model as it is written in a call, for the record of the settings
.sx_model_code <- function(x) {
  model <- attr(x, "sx_model"); a <- attr(x, "sx_args"); own <- !identical(attr(x, "sx_name"), .sx_model_name(model, a))
  a <- vapply(c(if (own) list(name = attr(x, "sx_name")), a), function(v) paste(deparse(v), collapse = " "), "")
  paste0("sx_model(", paste(c(dQuote(model, FALSE), if (length(a)) paste0(names(a), " = ", a)), collapse = ", "), ")")
}

#' @export
print.sx_model <- function(x, ...) {
  a <- attr(x, "sx_args")
  cat("Model for compare_models(): ", attr(x, "sx_name"), "\n  ", attr(x, "sx_model"), "(",
      paste(c("formula", "data", if (length(a)) paste0(names(a), " = ", vapply(a, function(v) paste(deparse(v), collapse = ""), ""))), collapse = ", "),
      ")\n", sep = "")
  invisible(x)
}

# the models compared when none are given
.sx_default_models <- function(K) {
  c(list(sx_model("directcif"), sx_model("directcif", link = "PO"), sx_model("directcif", estimation = "weighted"),
         sx_model("directcif", link = "PO", estimation = "weighted")),
    if (K >= 2L) list(sx_model("directcif", estimation = "constrained", cond = "weibull")),
    list(sx_model("fg"), sx_model("csc")))
}

#' Compare models by cross-validated prediction
#'
#' @description
#' Fits a set of models to the same data and compares how well they predict the probability of the event, or with competing
#' risks the cumulative incidence of one cause. A model is one of this package, described by \code{sx_model()}, or any function
#' that fits a model with a \code{predict} method, so that models of other packages enter the same table. Every model is fitted
#' to the full data (apparent performance) and in K-fold cross-validation, with the same folds for all, and for each time the
#' Brier score, the index of prediction accuracy (IPA), the time-dependent AUC, the calibration error, the observed/expected
#' ratio and the integrated calibration index are reported, with standard errors and the paired difference of every model
#' from the best one.
#'
#' \strong{Use it when} choosing among chosen models for predicting a risk; \code{\link{model_scan}} is the overview of all
#' suitable models of the package.
#'
#' \strong{Use something else when} you want an overview of all suitable models with their checks (\code{\link{model_scan}}),
#' the evaluation of models already fitted or of risks computed elsewhere (\code{\link{assess}}), or a test of nested
#' models (\code{anova()}).
#' @param formula \code{Event(time, status) ~ covariates}, given to every model. \code{strata()}, \code{cluster()},
#'   \code{offset()} and \code{frailty()} are passed on; a model that cannot use a term is left out with a warning.
#' @param data a data frame. Rows with missing values in the variables of \code{formula} are removed (with \code{.}, of all columns).
#' @param models a list of models: each element is \code{sx_model()} or a named \code{function(formula, data)} that returns a
#'   model of this package, a model of another package that \code{\link{assess}} knows (\code{coxph}, \code{CauseSpecificCox}, \code{rfsrc}, ...), or any fit whose class has a
#'   method \code{predict(fit, newdata, times, cause)} giving the cumulative incidence or is registered with \code{\link{assess_register}}
#'   (see the section on models that are not of this package in \code{\link{assess}}). A name of the list replaces
#'   the name of the model. \code{NULL} (default): direct models with a Gompertz baseline (PH and PO links, joint and
#'   weighted), with two or more causes the constrained PH model with a Weibull \eqn{G}, the Fine-Gray model and the
#'   cause-specific Cox model.
#' @param times time horizons, positive; a time beyond the last observed time is computed with a warning, because it cannot be interpreted.
#' @param cause cause of interest, a whole number.
#' @param folds number of cross-validation folds (less than 2: apparent performance only). The folds are stratified by the
#'   event status; with \code{cluster()} or \code{frailty()} they keep every cluster whole.
#' @param seed seed of the fold assignment: a whole number, or \code{NULL} (default) to take the
#'   seed from the random numbers of the session (so that \code{set.seed()} before the call governs
#'   the result). With \code{rng = "R"} and a number the state of the session's generator is left as
#'   it was; with \code{rng = "core"} a whole number is required.
#' @param rng random number generator of the resampling: \code{"R"} (default), R's own
#'   generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
#'   seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
#'   generator, so the same \code{seed} gives the same draws there. The two choices give different
#'   results.
#' @param groups number of risk groups for the calibration error, 2 or more.
#' @param measures \code{"auto"} (default) or one or several of \code{"brier"} (Brier score with IPA), \code{"ibs"}
#'   (integrated Brier score, needs two or more \code{times}), \code{"auc"} and \code{"calibration"} (calibration error,
#'   O/E, ICI, E50, E90). \code{"auto"} takes all of them (\code{"ibs"} with two or more times) except \code{"d"}, which is asked
#'   for explicitly: the Royston-Sauerbrei \eqn{D} and \eqn{R^2_D} (Collett 2015, sec. 3.12.1) of the predicted risk at each time as the prognostic index,
#'   columns \code{d}, \code{d_lower}, \code{d_upper}, \code{r2_d}, \code{r2_d_lower}, \code{r2_d_upper} (and the same ending in \code{_cv}); one type of
#'   event only, no clusters or frailty terms (a message otherwise), and no test of a difference between models. Only the measures asked
#'   for are reported, printed and drawn. \code{"threshold"} (asked for explicitly, with \code{cutoffs}) gives the sensitivity, specificity, positive and
#'   negative predictive value and the share of subjects with a predicted risk of at least the cutoff, at each time and cutoff, apparent and cross-validated
#'   (\code{as.data.frame(x, what = "threshold")}); the models are read at the same risk cutoff, so a model whose risks are more spread calls more
#'   subjects positive: compare the share of positives together with the other values. No interval and no test of a difference is given; for intervals
#'   use \code{\link{assess}}.
#' @param cutoffs risk values in \eqn{[0, 1]} for \code{measures = "threshold"} (required there, refused otherwise), for example the risk at which a
#'   treatment would be offered.
#' @param se how the standard errors and p-values treat the censoring weights, as in \code{\link{assess}}:
#'   \code{"estimated"} (default) includes the estimation of the censoring distribution (Blanche et al. 2013),
#'   \code{"conservative"} takes the weights as known.
#' @param by the measure that names the best model, from which the differences are taken and by which the printed models are
#'   ordered: \code{"brier"}, \code{"auc"} or \code{"ibs"}; it must be among \code{measures}. \code{NULL} (default): the first
#'   of the Brier score, the integrated Brier score and the AUC that is computed. The best model is chosen at every time
#'   (\code{"ibs"}: once, over all times) and separately for the apparent and the cross-validated measures. The
#'   integrated Brier block keeps the model with the lowest integrated score as its reference.
#' @param landmark \code{NULL} (default): the risk from time 0. One time \eqn{s}: the models are fitted to the whole
#'   follow-up (of the training folds) and compared on the risk in the window after \eqn{s} of the subjects event-free and
#'   under observation at \eqn{s}; \code{times} are then times since \eqn{s}. Needed with delayed entry. The window risk,
#'   the models that can give it and the assumptions are those of \code{\link{assess}(landmark = )}; an extension of van
#'   Houwelingen (2007), sec. 2, for delayed entry. The AIC of the fit table refers to the fit to the whole data.
#' @section Interpreting the result:
#' \emph{Sensitivity, specificity and predictive values} (\code{measures = "threshold"}). With a cutoff \eqn{c} a subject is called positive when the predicted risk is at least \eqn{c}, and a case is a subject who has the event
#' of interest by the time \eqn{t}. \emph{Sensitivity} is the probability of being called positive among the cases (the share of cases found), \emph{specificity} the probability of
#' being called negative among the non-cases (the share of non-cases cleared). The \emph{positive predictive value} (PPV) is the probability of being a case among those called
#' positive (of the subjects who would be treated, the share who needed it), the \emph{negative predictive value} (NPV) the probability of being a non-case among those called negative.
#' Sensitivity and specificity do not depend on how frequent the event is, the predictive values do: a model with the same sensitivity and specificity has a lower PPV and a higher
#' NPV where the event is rarer. A lower cutoff raises sensitivity and NPV and lowers specificity and PPV. Subjects censored before \eqn{t} are handled by the inverse probability
#' of censoring weights, and with competing events a subject with another cause by \eqn{t} is a non-case.
#'
#' Judge the models on the cross-validated columns (ending in \code{_cv}): lower Brier score and
#' calibration error, higher IPA and AUC are better. Apparent measures, computed on the data used for
#' fitting, favour complex models. Differences in the third decimal of the Brier score are usually
#' within noise; prefer the simpler model when the measures are close. AIC can be compared only among
#' models with a full likelihood of the same data (see Value).
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{model '...' is left out: it could not be fitted: ...}}{the model failed on the full data; the reason of its
#'     function follows (for example a term it does not take, or a single-event model with competing risks).}
#'   \item{\code{no model could be compared. ...}}{every model was left out; the message gives the reason for each.}
#'   \item{\code{UNRELIABLE VALUES at time ...}}{a time beyond the last observed time; give times within the follow-up.}
#'   \item{\code{a term of the formula has no value in ... row(s)}}{a transformation such as \code{log(x)} is not defined for some rows.}
#'   \item{\code{fewer subjects than folds}, \code{fewer clusters than folds}}{give fewer \code{folds}.}
#'   \item{\code{failed in k fold(s)}}{the model failed in some training sets; its cross-validated columns are \code{NA}.
#'     Use fewer folds or a simpler model.}
#'   \item{\code{not converged in k fold(s)}}{the predictions of those folds are used; check the model before relying on them.}
#'   \item{\code{give a name to every function in the list}}{only \code{sx_model()} names itself.}
#'   \item{\code{it could not predict: the model was fitted for cause ...}, \code{... at time ... only}}{a model of one cause
#'     (\code{\link{fg}}, \code{\link{cifreg_binom}}, \code{\link{pseudo_glm}}, \code{\link{fg_path}}) or of one time
#'     (\code{cifreg_binom}) is never scored for another one; fit it with the \code{cause} and time that are compared.}
#'   \item{\code{a landmark model predicts from a landmark time ...}}{evaluate a landmark supermodel with
#'     \code{\link{assess}(landmark = )}.}
#'   \item{\code{"..." is not a measure here}}{\code{measures} takes the names above; O/E and ICI come with
#'     \code{"calibration"}, IPA with \code{"brier"}. The concordance index, the calibration slope, decision and ROC curves
#'     belong to one model: use \code{\link{assess}}.}
#'   \item{\code{with delayed entry the models are compared from a time s}}{give \code{landmark = s}.}
#'   \item{\code{it could not predict: landmark: ... needs the incidences of every cause}}{with competing events and
#'     \code{landmark}, a model of one cause (weighted \code{directcif}) is left out. \code{fg()} is kept: the other causes
#'     are fitted by \code{fg()} too, so its score is that of the set of Fine-Gray models (an extension that can be biased
#'     when some cause does not follow a Fine-Gray model; see \code{\link{assess}(landmark = )}).}
#'   \item{\code{predict() of this model gives values outside [0, 1] ...}}{the function returns something else than a probability,
#'     for example a linear predictor; return the cumulative incidence.}
#'   \item{\code{a causal forest ...}, \code{time_effects() describes ...}}{these results predict no risk of an event.}
#' }
#' @section Works with:
#' \code{sx_model()} covers \code{\link{cox}}, \code{\link{csc}} (also parametric), \code{\link{fg}},
#' \code{\link{directcif}}, \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{fg_path}} (\eqn{\lambda} chosen again in
#' every training set) and \code{\link{rforest}}; it is also accepted by \code{model_scan(models = )}. A function may return
#' a model of any package with a \code{predict(fit, newdata, times, cause)} method. The result has \code{print},
#' \code{summary}, \code{plot}, \code{as.data.frame}, \code{\link{sx_references}} and \code{\link{report}(x, file)} (one HTML file with the summary,
#' the figures, the cross-validated and apparent measures, the methods in words, the settings, the call and the references).
#' @section Columns of the table:
#' Every measure is computed twice, from the predictions of the full-data fit (apparent) and from the
#' pooled out-of-fold predictions (columns ending in \code{_cv}): \code{brier}, \code{ipa}, \code{auc},
#' \code{calib_error} (see \code{\link{brier_score}}); \code{brier_se} and \code{auc_se}, standard
#' errors from influence functions (argument \code{se}; \code{"estimated"} agrees with
#' \code{riskRegression::Score(conservative = FALSE)}, \code{"conservative"} with \code{conservative = TRUE}),
#' with the 95\% intervals \code{brier_lower},
#' \code{brier_upper}, \code{auc_lower}, \code{auc_upper}; \code{oe}, \code{oe_lower}, \code{oe_upper},
#' the observed (Aalen-Johansen) over the mean predicted risk with its interval; \code{ici},
#' \code{e50}, \code{e90}, the smooth calibration measures of Austin, Harrell and van Klaveren (2020);
#' \code{brier_diff}, \code{brier_diff_se}, \code{brier_diff_p} and \code{auc_diff},
#' \code{auc_diff_se}, \code{auc_diff_p}, the paired difference from the model with the lowest Brier
#' score at that time (named in \code{reference} and \code{reference_cv}), its standard error and the
#' p-value of the test of no difference. With \code{cluster()} or \code{frailty()} the standard errors
#' are those of clustered data. The paired tests use the same subjects for every model, so
#' they are much more sensitive than comparing two intervals. Cross-validated differences are an
#' honest guide; their p-values are approximate because the pooled predictions are not independent.
#'
#' The columns of a measure that was not asked for (\code{measures}) are absent. The integrated Brier score has one row per
#' model and is kept in \code{x@integrated} (\code{as.data.frame(x, what = "integrated")}): \code{ibs}, \code{ipa},
#' \code{se}, \code{lower}, \code{upper}, \code{diff} and \code{diff_p} against \code{reference}, each also with
#' \code{_cv}.
#'
#' @section Is a difference significant:
#' The printed differences are those from the model with the lowest Brier score. \code{as.data.frame(x, what = "differences")}
#' gives every pair of models for the Brier score, the AUC and the integrated Brier score, cross-validated (\code{data = "cv"})
#' and apparent: the difference (model minus the reference of the pair, the one with the lower Brier score), its standard
#' error, the p-value of the paired test and the p-value adjusted for the number of pairs (Holm 1979). Two models with the same
#' predictions (for example \code{\link{cox}} and \code{\link{fg}} with one event type) differ by rounding only: a difference and a
#' standard error of at most 1e-10 are set to 0, the p-value is missing and \code{the same} is printed. Measures of
#' calibration have no test of a difference. When one model is a special case of another (the same family with more terms, or
#' a more general distribution) and both have a likelihood, the likelihood-ratio test of the full-data fits is printed and is
#' returned by \code{as.data.frame(x, what = "lr")}; use it for such pairs, because the paired tests of performance
#' measures are unreliable for nested models fitted to the same data. It is not made for \code{\link{fg}} and weighted
#' direct models (pseudo-likelihood) or with \code{cluster()} or \code{frailty()}.
#'
#' The concordance index (\code{\link{cindex}}) is deliberately not reported: it is not a proper
#' measure for risks at a time horizon (Blanche, Kattan and Gerds 2019), so it can prefer a wrong
#' model. The AUC at the horizon is its proper counterpart.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' \code{compare_models()}: an S7 object of class \code{ModelComparison}. \code{x@table} has one row per model and time;
#' \code{x@fit} one row per model with \code{loglik}, \code{npar}, \code{aic} (only for a full likelihood of the data: joint and
#' constrained direct models, parametric and cure models), \code{converged} (the full-data fit), \code{folds_failed} and
#' \code{folds_not_converged}. A model that fails in a fold has \code{NA} cross-validated measures; the predictions of a fold
#' that did not converge are used and counted.
#'
#' \code{sx_model()}: a \code{function(formula, data, cause)} of class \code{sx_model} that fits the model.
#' @references
#' \emph{Cross-validation:}
#' Stone M (1974). Cross-validatory choice and assessment of statistical predictions. Journal of the
#'   Royal Statistical Society, Series B 36:111-147.
#' Hastie T, Tibshirani R, Friedman J (2009). The Elements of Statistical Learning, 2nd ed.
#'   Springer, Section 7.10.
#' Gerds TA, Schumacher M (2007). Efron-type measures of prediction error for survival analysis.
#'   Biometrics 63:1283-1287.
#' Hornung R (2020). Ordinal forests. Journal of Classification 37:4-17 (stratified folds).
#'
#' \emph{Measures:} see \code{\link{brier_score}}.
#' Austin PC, Harrell FE, van Klaveren D (2020). Graphical calibration curves and the integrated
#'   calibration index (ICI) for survival models. Statistics in Medicine 39:2714-2742.
#' Blanche P, Kattan MW, Gerds TA (2019). The c-index is not proper for the evaluation of t-year
#'   predicted risks. Biostatistics 20:347-357.
#'
#' All references: \code{sx_references("compare_models")}.
#' @seealso
#' \code{\link{model_scan}}, \code{\link{report}}, \code{\link{brier_score}}, \code{\link{assess}},
#' \code{\link{decision_curve}}, \code{\link{directcif}}, \code{\link{fg}}, \code{\link{csc}},
#' \code{vignette("prediction", "SurvX")}.
#' @examples
#' set.seed(3)
#' n <- 300
#' d <- data.frame(x = rbinom(n, 1, 0.5))
#' t1 <- rexp(n, 0.4 * exp(0.6 * d$x)); t2 <- rexp(n, 0.3); cens <- runif(n, 0, 4)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#'
#' cm <- compare_models(Event(time, status) ~ x, d, times = c(1, 2), folds = 3,
#'                      models = list(sx_model("fg"), sx_model("directcif", link = "PO"),
#'                                    sx_model("csc", baseline = "weibull"),
#'                                    "my model" = function(f, d) csc(f, d)))
#' cm
#' as.data.frame(cm)
#' report(cm, file = tempfile(fileext = ".html"))
#' @export
compare_models <- function(formula, data, models = NULL, times, cause = 1L, folds = 5L, seed = NULL, rng = c("R", "core"),
                           groups = 10L, measures = "auto", se = c("estimated", "conservative"),
                           by = NULL, cutoffs = NULL, landmark = NULL) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  se <- match.arg(se)
  if (!is.null(landmark) && (!is.numeric(landmark) || length(landmark) != 1L || !is.finite(landmark) || landmark < 0))
    stop("landmark must be one finite, non-negative time", call. = FALSE)
  measures <- .sx_check_measures(measures, c("brier", "ibs", "auc", "calibration", "d", "threshold"), "compare_models()")
  if ("threshold" %in% measures && is.null(cutoffs)) stop("compare_models(): measures = \"threshold\" needs cutoffs =, the predicted-risk values at which to read sensitivity, specificity, PPV and NPV (for example cutoffs = c(0.1, 0.2))", call. = FALSE)
  if (!is.null(cutoffs) && !"threshold" %in% measures) stop("compare_models(): cutoffs = is used only with measures = \"threshold\"", call. = FALSE)
  if (!is.null(cutoffs) && (!is.numeric(cutoffs) || !length(cutoffs) || anyNA(cutoffs) || any(cutoffs < 0 | cutoffs > 1))) stop("compare_models(): cutoffs must be numbers between 0 and 1", call. = FALSE)
  if (groups < 2) stop("groups must be a whole number, 2 or larger", call. = FALSE)
  cause <- .sx_compare_cause(cause)
  seed <- .resolve_seed(seed, rng, need = isTRUE(folds >= 2L))
  cl <- match.call()
  .sx_need_formula(formula, "compare_models()")
  if (missing(data) || !is.data.frame(data)) stop("data must be a data frame", call. = FALSE)
  if (missing(times) || !is.numeric(times) || !length(times) || any(!is.finite(times)) || any(times <= 0))
    stop("times: give the time horizons as positive numbers", call. = FALSE)
  u <- .sx_compare_data(formula, data); formula <- u$formula; data <- u$data
  f <- .sx_frame(formula, data, what = "compare_models()", frailty_ok = TRUE, offset_ok = TRUE, specials_ok = TRUE, entry_ok = TRUE)
  late <- length(f$entry) && .sx_reduce("max", f$entry) > 0
  if (late && is.null(landmark))
    stop("compare_models(): with delayed entry the models are compared from a time s: give landmark = s; the subjects who entered by s ",
         "and are event-free at s are evaluated, on the risk in the window after s", call. = FALSE)
  n <- length(f$time); K <- max(f$status)
  .sx_compare_aligned(n, data)
  if (!any(f$status == cause)) stop("no events of cause ", cause, call. = FALSE)
  if (is.null(models)) models <- .sx_default_models(K)
  models <- .sx_compare_models_arg(models); labs <- names(models)
  .sx_compare_unique(labs)
  group <- f$frailty %||% f$cluster
  folds <- as.integer(folds)
  times <- sort(unique(as.double(times)))
  nt <- length(times)
  if (identical(measures, "auto")) measures <- c("brier", if (nt > 1L) "ibs", "auc", "calibration")
  else if ("ibs" %in% measures && nt < 2L)
    stop("measures = \"ibs\" needs two or more times (the integrated Brier score averages the Brier score over the times)", call. = FALSE)
  by <- .sx_check_by(by, if (nt > 1L) measures else setdiff(measures, "ibs"), "compare_models()")
  cands <- lapply(seq_along(models), function(i) {
    m <- models[[i]]
    one <- if (inherits(m, "sx_model")) function(formula, data) m(formula, data, cause = cause, times = times) else m
    withcauses <- function(formula, data) {
      f <- one(formula, data)
      if (!is.null(landmark) && K > 1L && S7::S7_inherits(f, FineGrayFit) && !S7::S7_inherits(f, LandmarkSuperFit))
        attr(f, "sx_causes") <- .sx_fg_all_causes(f, K, list(function() data), environment(formula) %||% globalenv(), labs[i])
      f
    }
    list(name = labs[i], fit = withcauses,
         risk = function(fit, nd) as.matrix(.sx_window_risk(fit, nd, times, cause, landmark, K)))
  })
  fold <- if (folds >= 2L) .sx_cv_folds(f$status, group, folds, seed) else NULL
  res <- .sx_crossfit(formula, data, cands, length(times), folds, fold)
  if (!any(vapply(res, `[[`, logical(1), "fitted")))
    stop("compare_models(): no model could be compared. ",
         paste0("Model '", labs, "' ", vapply(res, `[[`, character(1), "why"), collapse = ". "), call. = FALSE)
  for (m in seq_along(res)) if (!res[[m]]$fitted)
    warning("model '", labs[m], "' is left out: it ", res[[m]]$why, call. = FALSE)
  if (any(f$status > 0L & f$status != cause)) for (m in seq_along(res)) if (res[[m]]$fitted && .sx_one_type(res[[m]]$fit))
    warning(.sx_one_type_text(paste0("model '", labs[m], "'")), call. = FALSE)
  app <- lapply(res, `[[`, "app")
  cv <- if (folds >= 2L) lapply(res, function(r) if (r$fitted && r$failed == 0L) r$pooled) else NULL
  time <- f$time; status <- f$status
  if (!is.null(landmark)) {
    # the models are fitted to the whole follow-up; the measures use the subjects at risk at the landmark, time counted from it
    at_risk <- .sx_cmp("gt", f$time, landmark)
    if (late) at_risk <- at_risk & .sx_cmp("le", f$entry, landmark)
    keep <- which(at_risk)
    if (length(keep) < 20L) stop("landmark = ", format(landmark), ": only ", length(keep), " of ", n, " subjects are under observation and event-free at that time (at least 20 are needed)", call. = FALSE)
    time <- .sx_ew("sub", f$time[keep], landmark); status <- f$status[keep]
    if (!any(status == cause)) stop("no events of cause ", cause, " after the landmark", call. = FALSE)
    some <- function(x) if (is.null(x)) NULL else x[keep, , drop = FALSE]
    app <- lapply(app, some); if (!is.null(cv)) cv <- lapply(cv, some)
    if (!is.null(group)) group <- group[keep]
    n <- length(keep)
  }
  .sx_compare_late(times, time, "compare_models()", landmark)
  clc <- if (!is.null(group)) .assess_design(NULL, group, NULL, n, "compare_models")$cl
  # the censoring weights and, for se = "estimated", the model of the censoring distribution in the influence functions, as assess()
  cens <- if (se == "estimated") .assess_weights(NULL, time, status, NULL, times, cause, n, FALSE)$cens
  tab <- .assess_table(labs, time, status, times, cause, app, cv, groups, clc, cens, measures)
  if ("auc" %in% measures) for (m in labs) {
    j <- tab$model == m
    if (!is.null(z <- .sx_reversed_text(paste0("model '", m, "'"), times, tab$auc[j], tab$auc_upper[j]))) warning(z, call. = FALSE)
  }
  if ("d" %in% measures) tab <- .sx_d_columns(tab, labs, time, status, times, cause, app, cv, group)
  ibs <- if ("ibs" %in% measures) .sx_ibs_table(labs, time, status, times, cause, app, cv, clc, cens)
  thr <- if ("threshold" %in% measures) .sx_threshold_compare(labs, time, status, times, cause, app, cv, sort(unique(as.double(cutoffs))))
  fit <- do.call(rbind, lapply(seq_along(res), function(m) {
    ft <- res[[m]]$fit
    ll <- if (is.null(ft)) c(NA_real_, NA_real_) else .scan_loglik(ft)
    full <- !is.null(ft) && ((S7::S7_inherits(ft, DirectCIFFit) && ft@estimation != "weighted") || S7::S7_inherits(ft, ParCSCFit) ||
      S7::S7_inherits(ft, ParSurvFit) || S7::S7_inherits(ft, CureFit) || (S7::S7_inherits(ft, FrailtyFit) && ft@kind == "parametric"))
    data.frame(model = labs[m], loglik = ll[1L], npar = ll[2L], aic = if (full) .sx_aic(ll[1L], ll[2L]) else NA_real_,
               converged = if (is.null(ft)) NA else .scan_converged(ft), folds_failed = res[[m]]$failed,
               folds_not_converged = res[[m]]$not_converged)
  }))
  # the core takes the differences from the model with the lowest Brier score; by = another measure takes them from its best
  if (length(by) && by != "brier") for (suffix in c("", if (!is.null(cv)) "_cv")) {
    best <- .sx_best(by, if (by == "auc") tab[[paste0("auc", suffix)]], if (by == "ibs") ibs[[paste0("ibs", suffix)]], length(labs), nt)
    tab <- .sx_rebase(tab, best, suffix, time, status, times, cause, if (suffix == "") app else cv, cl = clc, cens = cens)
  }
  lr <- if (is.null(group)) .sx_lr_pairs(labs, lapply(res, `[[`, "fit"))
  ModelComparison(model_call = cl, settings = .sx_settings(), table = tab, fit = fit, folds = folds, cause = cause, measures = measures, integrated = ibs, threshold = thr, se = se,
                  pairs_data = list(labels = labs, time = time, status = status, times = times, app = app, cv = cv, cl = clc, cens = cens), lr = lr, by = by,
                  landmark = if (!is.null(landmark)) list(s = as.double(landmark), n = as.integer(n)))
}

# Royston-Sauerbrei D and R2_D (Collett 2015, sec. 3.12.1; core sc_dstat) of the predicted risk at every time as the prognostic index, apparent
# and cross-validated (columns ending in _cv): added to the table of compare_models(); NA where the model has no predictions or D cannot be fitted
.sx_d_columns <- function(tab, labs, time, status, times, cause, app, cv, group) {
  if (any(status > 0L & status != 1L) || cause != 1L)
    stop("compare_models(): measures = \"d\": D and R2_D are defined for one type of event (Royston and Sauerbrei 2004; Collett 2015, sec. 3.12.1) and no published definition exists for competing risks", call. = FALSE)
  if (!is.null(group)) stop("compare_models(): measures = \"d\": D and R2_D are not defined with clusters or frailty terms (no published form)", call. = FALSE)
  nm <- c("d", "d_lower", "d_upper", "r2_d", "r2_d_lower", "r2_d_upper")
  fill <- function(risks, suffix) {
    for (v in nm) tab[[paste0(v, suffix)]] <<- NA_real_
    for (m in seq_along(labs)) {
      if (is.null(risks[[m]])) next
      for (j in seq_along(times)) {
        r <- tryCatch(.sx_dstat(time, status, as.double(risks[[m]][, j])), error = function(e) rep(NA_real_, 7L))
        i <- which(tab$model == labs[m] & tab$time == times[j])
        for (k in seq_along(nm)) tab[[paste0(nm[k], suffix)]][i] <<- r[c(1L, 3L, 4L, 5L, 6L, 7L)[k]]
      }
    }
  }
  fill(app, "")
  fill(if (is.null(cv)) vector("list", length(labs)) else cv, "_cv")
  tab
}

# sensitivity, specificity, PPV, NPV and the share of subjects called positive (predicted risk >= cutoff) at every time and cutoff, apparent and
# cross-validated (columns ending in _cv); the estimators are those of assess(measures = "threshold") (cumulative/dynamic ROC curve, Heagerty et al.
# 2000; Blanche et al. 2013 with competing risks; predictive values by Bayes' rule), without intervals
.sx_threshold_compare <- function(labs, time, status, times, cause, app, cv, cutoffs) {
  nq <- length(cutoffs); nt <- length(times)
  one <- function(risks, suffix) {
    rows <- list()
    for (m in seq_along(labs)) for (j in seq_len(nt)) {
      v <- if (is.null(risks[[m]])) matrix(NA_real_, nq, 4L) else tryCatch(.sx_threshold_at(time, status, risks[[m]][, j], times[j], cause, NULL, NULL, cutoffs), error = function(e) matrix(NA_real_, nq, 4L))
      pos <- if (is.null(risks[[m]])) rep(NA_real_, nq) else vapply(cutoffs, function(q) .sx_ew("div", sum(.sx_cmp("ge", risks[[m]][, j], q)), length(time)), numeric(1))
      cols <- list(model = rep(labs[m], nq), time = rep(times[j], nq), cutoff = cutoffs)
      cols[[paste0("positive", suffix)]] <- pos
      for (s in 1:4) cols[[paste0(c("sensitivity", "specificity", "ppv", "npv")[s], suffix)]] <- v[, s]
      rows[[length(rows) + 1L]] <- .df(cols)
    }
    do.call(rbind, rows)
  }
  a <- one(app, "")
  if (is.null(cv)) { for (nm in c("positive", "sensitivity", "specificity", "ppv", "npv")) a[[paste0(nm, "_cv")]] <- NA_real_; return(a) }
  b <- one(cv, "_cv")
  cbind(a, b[, setdiff(names(b), c("model", "time", "cutoff")), drop = FALSE])
}

# the integrated Brier score of every model, apparent and cross-validated (columns ending in _cv); a model without
# predictions has NA and is left out of the choice of the reference
.sx_ibs_table <- function(labs, time, status, times, cause, app, cv, cl, cens) {
  M <- length(labs)
  one <- function(risks) {
    out <- matrix(NA_real_, 9L, M); ref <- NA_integer_
    has <- which(!vapply(risks, is.null, logical(1)))
    if (length(has)) {
      r <- .sx_assess_integrated(time, status, risks[has], times, cause, 0.95, NULL, NULL, cl, cens)
      out[, has] <- r$a; ref <- has[r$ref]
    }
    list(a = out, ref = ref)
  }
  A <- one(app)
  B <- if (is.null(cv)) list(a = matrix(NA_real_, 9L, M), ref = NA_integer_) else one(cv)
  tab <- function(X, i) X$a[i, ]
  .df(list(model = labs, ibs = tab(A, 1L), ibs_cv = tab(B, 1L), ipa = tab(A, 6L), ipa_cv = tab(B, 6L), se = tab(A, 2L), se_cv = tab(B, 2L),
           lower = tab(A, 3L), lower_cv = tab(B, 3L), upper = tab(A, 4L), upper_cv = tab(B, 4L), diff = tab(A, 7L), diff_cv = tab(B, 7L),
           diff_p = tab(A, 9L), diff_p_cv = tab(B, 9L), reference = rep(if (is.na(A$ref)) NA_character_ else labs[A$ref], M),
           reference_cv = rep(if (is.na(B$ref)) NA_character_ else labs[B$ref], M)))
}
