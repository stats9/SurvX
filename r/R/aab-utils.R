# Internal helpers.

.onLoad <- function(libname, pkgname) {
  S7::methods_register()
}

# registered routine whose name is chosen while running (the others are called by their symbol, .C(SX_name, ...))
.sx_routine <- function(name) get(name, envir = topenv(), inherits = FALSE)

.sx_rc <- function(rc, what) {
  if (rc == 0L) return(invisible(TRUE))
  msg <- switch(as.character(rc),
    "-1" = "invalid dimensions or a missing input",
    "-2" = "times must be finite and non-negative (strictly positive for baselines defined on log time); covariates, offsets and weights must be finite",
    "-3" = "no events of the requested type",
    "-6" = "every entry (start) time must be smaller than its time (stop)",
    paste("internal error code", rc))
  stop(what, ": ", msg, call. = FALSE)
}

# value at `times` of a right-continuous step function with jumps at x (increasing) to values y
.step_at <- function(x, y, times, left = 0) {
  if (!length(x)) return(rep(left, length(times)))
  r <- .C(SX_step_at, length(x), as.double(x), as.double(y), length(times), as.double(times), as.double(left),
          out = double(length(times)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "step function")
  out <- r$out
  out[is.nan(out)] <- NA_real_
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# row-major copy of a matrix
.rm <- function(X) {
  r <- t(X)
  if (!is.double(r)) return(as.double(r))
  attributes(r) <- NULL                               # as.double() would copy the matrix once more
  r
}

# delayed entry is supported by the parametric models only; everything else stops with a clear message
.no_entry <- function(y, what) {
  if (ncol(unclass(y)) >= 3L)
    stop(what, " does not support delayed entry (left truncation) yet; use cox(), csc() or parsurv(), ",
         "or remove 'entry' from Event()", call. = FALSE)
}

# stats::drop.terms() removes the entries of "predvars" and "dataClasses" by the position of the dropped TERM, but both are
# lists of VARIABLES; the two orders differ as soon as a term of higher order precedes another one (age:sex + strata(site) + w:
# the terms are strata(site), w, age:sex, the variables age, sex, strata(site), w), and then new data are evaluated with the wrong
# expressions. The entries are rebuilt here by the text of the variables.
.sx_drop_terms <- function(tt, drop, keep.response = TRUE) {
  new <- stats::drop.terms(tt, drop, keep.response = keep.response)
  vtext <- function(x) vapply(as.list(attr(x, "variables"))[-1L], function(v) paste(deparse(v, width.cutoff = 500L), collapse = ""), "")
  old_v <- vtext(tt); new_v <- vtext(new)
  pv <- attr(tt, "predvars")
  if (!is.null(pv)) attr(new, "predvars") <- as.call(c(quote(list), as.list(pv)[-1L][match(new_v, old_v)]))
  dc <- attr(tt, "dataClasses")
  if (!is.null(dc)) attr(new, "dataClasses") <- dc[match(new_v, old_v)]
  new
}

# the formula with the dot written out as the other columns of the data
.sx_undot <- function(formula, data) {
  env <- environment(formula)
  formula <- stats::formula(stats::terms(formula, data = data)); environment(formula) <- env
  formula
}

# na.omit() copies the data also when nothing is missing
.sx_na_omit <- function(object, ...) if (any(vapply(object, anyNA, NA))) stats::na.omit(object, ...) else object

.sx_frame <- function(formula, data, entry_ok = FALSE, what = "this function", specials_ok = FALSE, tt_ok = FALSE,
                      interval_ok = FALSE, frailty_ok = FALSE, offset_ok = FALSE, collinear_ok = FALSE, by_rows = FALSE) {
  .sx_need_formula(formula, what)
  if (missing(data) || is.null(data)) data <- environment(formula)
  # strata(), cluster() and tt() are read from the formula by SurvX itself (see .sx_specials_env), so
  # they work without survival and are never mistaken for ordinary covariates
  tt0 <- stats::terms(formula, specials = c("strata", "cluster", "tt", "frailty"), data = data)
  if (!offset_ok) .sx_no_offset(tt0)
  sp <- attr(tt0, "specials")
  if (!is.null(sp$frailty) && !frailty_ok)
    stop("frailty() (shared gamma frailty) is available in cox(), fg() and parsurv(), not in ", what, call. = FALSE)
  has_sp <- !is.null(sp$strata) || !is.null(sp$cluster) || !is.null(sp$frailty)
  if (!is.null(sp$frailty) && !is.null(sp$cluster))
    stop("frailty() cannot be combined with cluster(): the frailty is itself the cluster term, and no published derivation gives a robust variance ",
         "around a model that already has one. Use frailty() alone (for fg(), variance = \"bootstrap\" resamples the clusters) or cluster() alone ",
         "for a robust variance without a frailty.", call. = FALSE)
  if (!is.null(sp$frailty) && !is.null(sp$tt))
    stop("frailty() cannot be combined with tt() (time-varying coefficients)", call. = FALSE)
  if ((!is.null(sp$strata) || !is.null(sp$cluster)) && !specials_ok)
    stop("strata() and cluster() are available in cox(), parsurv(), csc() and directcif() (cluster() also in cure()), not in ", what, call. = FALSE)
  if (!is.null(sp$tt) && !tt_ok)
    stop("tt() (time-varying coefficients) is available in cox(), not in ", what, call. = FALSE)
  environment(tt0) <- .sx_specials_env(environment(formula))
  mf <- stats::model.frame(tt0, data = data, na.action = .sx_na_omit)
  y <- mf[[1L]]
  is_ic <- inherits(y, "SurvXInterval")
  if (is_ic) {
    if (!interval_ok)
      stop(what, " does not support interval-censored outcomes (Interval()); use turnbull(), parsurv() or directcif()",
           call. = FALSE)
    # rows with left = 0 and right = Inf carry no information
    yy <- unclass(y)
    keep <- !(yy[, 1L] == 0 & !is.finite(yy[, 2L]))
    if (!all(keep)) { tk <- attr(mf, "terms"); mf <- mf[keep, , drop = FALSE]; attr(mf, "terms") <- tk; y <- mf[[1L]] }
    if (!nrow(mf)) stop("no informative rows: every subject has left = 0 and right = Inf", call. = FALSE)
  } else if (!inherits(y, "SurvXEvent")) {
    stop("the left-hand side of the formula must be Event(time, status)", if (interval_ok) " or Interval(left, right)", call. = FALSE)
  }
  if (!entry_ok && !is_ic) .no_entry(y, what)
  tt <- attr(mf, "terms")
  strata <- NULL; strata_levels <- NULL; strata_vars <- NULL; cluster <- NULL; cluster_var <- NULL
  frailty <- NULL; frailty_var <- NULL
  if (has_sp) {
    fac <- attr(tt, "factors")
    vars <- rownames(fac)
    drop_terms <- integer(0)
    for (nm in c("strata", "cluster", "frailty")) {
      ix <- sp[[nm]]
      if (is.null(ix)) next
      for (i in ix) {
        tm <- which(fac[i, ] > 0)
        if (any(colSums(fac[, tm, drop = FALSE] > 0) > 1L))
          stop(nm, "() cannot be part of an interaction", call. = FALSE)
        drop_terms <- c(drop_terms, tm)
      }
      if (nm == "strata") {
        sv <- lapply(vars[ix], function(v) mf[[v]])
        g <- if (length(sv) == 1L) sv[[1L]] else interaction(sv, drop = TRUE, sep = ", ")
        g <- droplevels(as.factor(g))
        strata_levels <- levels(g); strata <- as.integer(g) - 1L; strata_vars <- vars[ix]
      } else if (nm == "cluster") {
        if (length(ix) > 1L) stop("only one cluster() term is allowed", call. = FALSE)
        cluster <- mf[[vars[ix]]]; cluster_var <- vars[ix]
      } else {
        if (length(ix) > 1L) stop("only one frailty() term is allowed", call. = FALSE)
        frailty <- mf[[vars[ix]]]; frailty_var <- vars[ix]
      }
    }
    tt <- if (length(unique(drop_terms)) == ncol(fac)) {                    # nothing left but the offsets, if any
      offs <- as.list(attr(tt, "variables"))[-1L][attr(tt, "offset")]
      f1 <- stats::update(formula, . ~ 1)
      if (length(offs)) f1[[3L]] <- Reduce(function(a, b) call("+", a, b), offs)
      stats::terms(f1)
    } else .sx_drop_terms(tt, unique(drop_terms), keep.response = TRUE)
    environment(tt) <- environment(tt0)
  }
  X <- stats::model.matrix(tt, mf)
  ctr <- attr(X, "contrasts")
  asg <- attr(X, "assign")
  keep <- colnames(X) != "(Intercept)"
  X <- X[, keep, drop = FALSE]
  attr(X, "assign") <- asg[keep]                      # term of every column, used for covariate profiles
  tt_cols <- integer(0)
  if (!is.null(sp$tt)) {                              # columns of the tt() terms: x * g(t), built by cox()
    lab <- attr(tt, "term.labels")
    tt_terms <- which(grepl("^tt\\(", lab))
    if (any(grepl("tt\\(", lab) & grepl(":", lab, fixed = TRUE)))
      stop("tt() cannot be part of an interaction; write tt(x) on its own", call. = FALSE)
    tt_cols <- which(attr(X, "assign") %in% tt_terms)
  }
  X_rows <- NULL                                      # by_rows: X by rows, made for the check, is kept for the fit
  if (!collinear_ok) {                                # collinear_ok: fg_path() (penalised fit, ADR-033)
    what <- if (is.null(strata)) "covariates" else "covariates and strata"
    X_rows <- .sx_check_collinear(X, what, skip = tt_cols, strata = strata)
    if (!by_rows) X_rows <- NULL
    if (!is.null(strata)) for (j in tt_cols) .sx_check_collinear(X[, j, drop = FALSE], what, strata = strata)   # x g(t) with x constant within the strata
  }
  off <- if (offset_ok) .sx_offset_of(tt0, mf) else NULL
  y <- unclass(y)
  # the formula as written, with its special terms (used by update()); a dot is written out: update.formula() has no data to do it
  attr(tt, "sx_formula") <- if (is.data.frame(data) && "." %in% all.vars(formula[[length(formula)]])) .sx_undot(formula, data) else formula
  attr(tt, "sx_columns") <- if (is.data.frame(data)) names(data)      # columns of the data: those of the model must be in newdata (.sx_newdata_lacks())
  list(offset = off$offset, offset_terms = off$terms, time = as.double(y[, 1L]), status = as.integer(round(y[, if (is_ic) 3L else 2L])), X = X, terms = tt,
       xlevels = stats::.getXlevels(tt, mf), contrasts = ctr, mf = mf,
       entry = if (!is_ic && ncol(y) >= 3L) as.double(y[, 3L]) else NULL,
       time2 = if (is_ic) as.double(y[, 2L]) else NULL,
       strata = strata, strata_levels = strata_levels, strata_vars = strata_vars,
       cluster = cluster, cluster_var = cluster_var, tt_cols = tt_cols, frailty = frailty, frailty_var = frailty_var, X_rows = X_rows)
}

# offset() is not supported. stats::terms() takes it out of the terms and stats::model.matrix() leaves it out of the design, so
# without this check the model would be fitted without the offset and without a word
.sx_no_offset <- function(tt) {
  i <- attr(tt, "offset")
  if (!is.null(i))
    stop("offset() is not supported in SurvX formulas: ",
         paste(deparse(attr(tt, "variables")[[i[1L] + 1L]], width.cutoff = 500L), collapse = ""), call. = FALSE)
  invisible(tt)
}

# The offset of a formula (ADR-011): the sum of its offset() terms (the sum is formed in the core), one value per row of the
# model frame, and the text of every term (to evaluate them again on new data). NULL, NULL when there is none. A non-finite
# value is refused here with a precise message (the core refuses it too, code -2).
.sx_offset_of <- function(tt, mf) {
  i <- attr(tt, "offset")
  if (is.null(i)) return(list(offset = NULL, terms = NULL))
  vars <- as.list(attr(tt, "variables"))[-1L]
  txt <- vapply(vars[i], function(v) paste(deparse(v, width.cutoff = 500L), collapse = ""), "")
  o <- NULL
  for (k in seq_along(i)) {
    v <- mf[[txt[k]]]
    .sx_offset_check(v, txt[k])
    o <- if (is.null(o)) as.double(v) else .sx_ew("add", o, as.double(v))
  }
  list(offset = as.double(o), terms = txt)
}

.sx_offset_check <- function(v, label) {
  if (!is.numeric(v) && !is.logical(v) || is.matrix(v) && ncol(v) != 1L)
    stop("offset() must be a numeric vector: ", label, call. = FALSE)
  if (any(!is.finite(v)))
    stop("offset() has missing or non-finite values; remove those rows or correct them: ", label, call. = FALSE)
  invisible(v)
}

# the offset of new data (P1: every variable of the offset must be in newdata; an error otherwise, never a silent 0)
.sx_newoffset <- function(object, newdata) {
  if (is.null(object@offset_terms)) return(NULL)
  if (is.null(newdata)) return(object@offset)
  env <- .sx_specials_env(environment(object@terms))
  o <- NULL
  for (v in object@offset_terms) {
    miss <- .sx_newdata_lacks(all.vars(str2lang(v)), newdata, env, attr(object@terms, "sx_columns"))
    if (length(miss)) stop("newdata must contain the variables of ", v, " (the model has an offset): missing ", paste0("'", miss, "'", collapse = ", "), call. = FALSE)
    x <- tryCatch(eval(str2lang(v), newdata, env), error = function(e)
      stop("newdata must contain the variables of ", v, " (the model has an offset): ", conditionMessage(e), call. = FALSE))
    .sx_offset_check(x, v)
    if (length(x) != 1L) .sx_newdata_rows(length(x), newdata, v) else x <- rep_len(x, nrow(newdata))
    o <- if (is.null(o)) as.double(x) else .sx_ew("add", o, as.double(x))
  }
  as.double(o)
}

# Per-cause offsets of csc() (ADR-011, R3 note section 7, option A): cause_offset = list("1" = ~ o1, "2" = ~ log(w)).
# Every element is a one-sided formula whose right-hand side is one expression evaluated in the data; causes not listed have
# no cause-specific offset. Returns list(values, formulas), each a list of K elements (NULL where there is none), the values
# aligned with the rows used by the model frame f.
.sx_cause_offsets <- function(cause_offset, data, f, K) {
  vals <- vector("list", K); frm <- vector("list", K)
  if (is.null(cause_offset)) return(list(values = NULL, formulas = NULL))
  if (!is.list(cause_offset) || !length(cause_offset) || is.null(names(cause_offset)) || any(!nzchar(names(cause_offset))))
    stop("cause_offset must be a named list with one one-sided formula per cause, for example list(\"1\" = ~ o1, \"2\" = ~ log(w))",
         call. = FALSE)
  nm <- suppressWarnings(as.integer(names(cause_offset)))
  if (anyNA(nm) || any(as.character(nm) != names(cause_offset)))
    stop("the names of cause_offset must be cause numbers (\"1\", \"2\", ...)", call. = FALSE)
  if (anyDuplicated(nm)) stop("cause_offset: a cause is given twice", call. = FALSE)
  if (any(nm < 1L | nm > K)) stop("cause_offset: the causes in the data are 1, ..., ", K, call. = FALSE)
  na <- attr(f$mf, "na.action")
  n0 <- length(f$time) + length(na)
  for (j in seq_along(nm)) {
    fm <- cause_offset[[j]]
    lab <- paste0("cause_offset[[\"", nm[j], "\"]]")
    if (!inherits(fm, "formula") || length(fm) != 2L) stop(lab, " must be a one-sided formula such as ~ o1", call. = FALSE)
    txt <- paste(deparse(fm[[2L]], width.cutoff = 500L), collapse = "")
    x <- eval(fm[[2L]], data, environment(fm))
    .sx_offset_check(x, txt)
    if (length(x) == 1L) x <- rep_len(x, n0)
    if (length(x) != n0) stop(lab, " has ", length(x), " values but the data have ", n0, " rows: ", txt, call. = FALSE)
    if (length(na)) x <- x[-na]
    .sx_offset_check(x, txt)
    vals[[nm[j]]] <- as.double(x); frm[[nm[j]]] <- fm
  }
  list(values = vals, formulas = frm)
}

# the offset of cause k of a csc fit: shared + cause-specific (the sum is formed in the core); for the fitted rows
# (newdata = NULL) or for new data (P1: every variable must be in newdata). NULL when the cause has no offset.
.csc_offset <- function(object, k, newdata = NULL) {
  sh <- .sx_newoffset(object, newdata)
  ck <- .csc_cause_only(object, k, newdata)
  if (is.null(sh)) ck else if (is.null(ck)) sh else .sx_ew("add", sh, ck)
}

# the cause-specific part only of the offset of cause k (NULL when the cause has none)
.csc_cause_only <- function(object, k, newdata = NULL) {
  if (is.null(object@cause_offset) || is.null(object@cause_offset[[k]])) return(NULL)
  if (is.null(newdata)) return(object@cause_offset[[k]])
  fm <- object@cause_offset_formulas[[k]]
  txt <- paste(deparse(fm[[2L]], width.cutoff = 500L), collapse = "")
  miss <- .sx_newdata_lacks(all.vars(fm[[2L]]), newdata, environment(fm), attr(object@terms, "sx_columns"))
  if (length(miss)) stop("newdata must contain the variables of the offset of cause ", k, " (", txt, "): missing ", paste0("'", miss, "'", collapse = ", "), call. = FALSE)
  x <- tryCatch(eval(fm[[2L]], newdata, environment(fm)), error = function(e)
    stop("newdata must contain the variables of the offset of cause ", k, " (", txt, "): ", conditionMessage(e), call. = FALSE))
  .sx_offset_check(x, txt)
  if (length(x) != 1L) .sx_newdata_rows(length(x), newdata, txt)
  as.double(rep_len(x, nrow(newdata)))
}

# does a csc fit carry any offset
.csc_has_offset <- function(object) !is.null(object@offset) || !is.null(object@cause_offset)

# environment in which strata() and cluster() mean what SurvX needs: strata() combines its
# arguments into one factor, cluster() returns its argument unchanged
.sx_specials_env <- function(parent) {
  e <- new.env(parent = parent)
  e$strata <- function(..., sep = ", ") {
    a <- list(...)
    if (length(a) == 1L) as.factor(a[[1L]]) else interaction(a, drop = TRUE, sep = sep)
  }
  e$cluster <- function(x) x
  e$frailty <- function(x) x
  e$tt <- function(x) {
    if (!is.numeric(x) && !is.logical(x))
      stop("tt() needs a numeric covariate; for a factor, create 0/1 indicator variables", call. = FALSE)
    as.numeric(x)
  }
  e
}

# stratum codes (0-based) of new data; NULL for unstratified fits
.sx_newstrata <- function(object, newdata) {
  if (is.null(object@strata)) return(NULL)
  if (is.null(newdata)) return(object@strata)
  env <- .sx_specials_env(environment(object@terms))
  need <- unique(unlist(lapply(object@strata_vars, function(v) all.vars(str2lang(v)))))
  if (length(setdiff(need, names(newdata))))
    stop("newdata does not have the strata variable(s): ", paste(setdiff(need, names(newdata)), collapse = ", "),
         " (the model has a separate baseline for each stratum)", call. = FALSE)
  sv <- lapply(object@strata_vars, function(v) eval(str2lang(v), newdata, env))
  g <- if (length(sv) == 1L) as.character(sv[[1L]]) else as.character(interaction(sv, sep = ", "))
  code <- match(g, object@strata_levels) - 1L
  if (anyNA(code)) stop("newdata has strata that are not in the data: ", paste(unique(g[is.na(code)]), collapse = ", "), call. = FALSE)
  code
}

# the result of sim_surv() where a data frame is expected: its data
.sx_data <- function(data) if (S7::S7_inherits(data, SurvXSim)) data@data else data
# the same for the functions of performance, where a list or a matrix would stop later with an internal error
.sx_data_frame <- function(data, what = "data") {
  data <- .sx_data(data)
  if (!is.null(data) && !is.data.frame(data)) stop(what, " must be a data frame, not an object of class '", class(data)[1L], "'", call. = FALSE)
  data
}

# The variables of a model that newdata lack. A variable that was a column of the data of the fit must be a column of newdata: without this rule
# R would take a variable of the same name from the workspace and predict for its values. Other names, such as the constant k of I(age - k), are read
# where the formula was written, as at the fit.
.sx_newdata_lacks <- function(vars, newdata, env, columns) {
  vars[!vars %in% names(newdata) & (vars %in% columns | !vapply(vars, exists, TRUE, envir = env))]
}

# one value, or one for every row of newdata: a variable from outside the data can have another length
.sx_newdata_rows <- function(n, newdata, what) {
  if (is.data.frame(newdata) && n != nrow(newdata))
    stop("newdata has ", nrow(newdata), " row(s) but ", what, " ", n, " value(s): a variable of the model that was not a column of the data ",
         "of the fit is not in newdata; give it as a column of newdata", call. = FALSE)
}

# parametric predictions and curves need a row to predict for; the semi-parametric models return a result with no rows
.sx_some_rows <- function(X) {
  if (!nrow(X)) stop("newdata has no rows", call. = FALSE)
  X
}
.sx_newX <- function(object, newdata) {
  if (is.null(newdata)) return(object@X)
  tt <- stats::delete.response(object@terms)
  # variables missing from newdata are named here (offset() variables with the message of .sx_newoffset()), not left to
  # the less precise "object not found" of model.frame (project rule 13)
  vl <- as.list(attr(tt, "variables"))[-1L]
  off <- attr(tt, "offset")
  absent <- function(v) .sx_newdata_lacks(v, newdata, environment(tt), attr(object@terms, "sx_columns"))
  if (length(off)) {
    mo <- absent(unique(unlist(lapply(vl[off], all.vars))))
    if (length(mo))
      stop("newdata must contain the variables of ", paste(vapply(vl[off], function(e) paste(deparse(e), collapse = ""), ""), collapse = ", "),
           " (the model has an offset): missing ", paste0("'", mo, "'", collapse = ", "), call. = FALSE)
    vl <- vl[-off]
  }
  v <- unique(unlist(lapply(vl, all.vars)))
  miss <- absent(v)
  if (length(miss))
    stop("newdata does not have the variable(s) of the model: ", paste0("'", miss, "'", collapse = ", "), call. = FALSE)
  .sx_newX_terms(tt, newdata, object@xlevels, object@contrasts, attr(object@terms, "dataClasses"), "the model")
}
# the design columns (without the intercept) of the terms tt for new data; classes: the types of the variables at the fit
.sx_newX_terms <- function(tt, newdata, xlevels, contrasts, classes, what) {
  mf <- tryCatch(withCallingHandlers(stats::model.frame(tt, newdata, na.action = stats::na.pass, xlev = xlevels),
                                     warning = function(w) if (grepl("is not a factor", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")),
                 error = function(e) {
                   m <- conditionMessage(e)
                   if (grepl("has new level", m, fixed = TRUE))
                     stop("newdata: ", m, " (a level that the model was not fitted to; the levels of the fit are in ",
                          "the 'xlevels' of the model)", call. = FALSE)
                   if (grepl("variable lengths differ", m, fixed = TRUE))
                     stop("newdata: ", m, "; a variable of the model that was not a column of the data of the fit must be a column of newdata", call. = FALSE)
                   stop(e)
                 })
  if (length(mf)) .sx_newdata_rows(nrow(mf), newdata, what)
  .sx_newdata_types(classes, mf)
  X <- stats::model.matrix(tt, mf, contrasts.arg = contrasts)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  # a missing value gives a missing prediction; an infinite one is refused, as in the data of a fit
  inf <- colnames(X)[colSums(is.infinite(X)) > 0]
  if (length(inf)) stop("newdata has infinite values in ", paste0("'", inf, "'", collapse = ", "), call. = FALSE)
  X
}

# a variable that was numeric at the fit must be numeric (or logical) in newdata, a categorical one categorical
.sx_newdata_types <- function(fitted, mf) {
  for (v in intersect(names(mf), names(fitted))) {
    if (grepl("^(cluster|offset|frailty|strata)\\(", v)) next
    now <- mf[[v]]
    was <- fitted[[v]]
    if (was == "numeric" && !is.numeric(now) && !is.logical(now))
      stop("newdata: '", v, "' was numeric when the model was fitted and is ", class(now)[1L], " in newdata", call. = FALSE)
    if (was %in% c("factor", "ordered", "character") && !is.factor(now) && !is.character(now))
      stop("newdata: '", v, "' was categorical when the model was fitted and is ", class(now)[1L], " in newdata", call. = FALSE)
  }
}

# one grouping factor from the right-hand side of a formula such as Event(time, status) ~ arm
# as.factor() of a numeric or character vector without the general machinery of factor(): the levels are the sorted distinct values
# written as characters, as factor() makes them
.sx_as_factor <- function(x) {
  if (is.factor(x)) return(x)
  if (!(is.numeric(x) || is.character(x)) || is.object(x) || anyNA(x)) return(as.factor(x))
  u <- sort(unique(x))
  structure(match(x, u), levels = as.character(u), class = "factor")
}

# model.frame() with the rows that have a missing value removed (what na.action = na.omit does), the check made here in one pass:
# na.omit.data.frame() is the slowest step of a fit on a small data set
.sx_complete_frame <- function(formula, data) {
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  bad <- NULL
  for (j in seq_along(mf)) {
    v <- is.na(mf[[j]])
    if (is.matrix(v)) v <- rowSums(v) > 0
    if (any(v)) bad <- if (is.null(bad)) v else bad | v
  }
  if (!is.null(bad)) mf <- mf[!bad, , drop = FALSE]
  mf
}

.sx_groups <- function(formula, data, what = "this function", entry_ok = FALSE) {
  .sx_need_formula(formula, what)
  if (missing(data) || is.null(data)) data <- environment(formula)
  tt <- stats::terms(formula, data = data, specials = c("strata", "cluster", "frailty", "tt"))
  .sx_no_offset(tt)
  if (length(sp <- unlist(attr(tt, "specials"))))
    stop(what, " estimates one curve for each group on the right-hand side of the formula; ", sub("^(strata|cluster|frailty|tt)[0-9]*$", "\\1", names(sp)[1L]),
         "() belongs to the regression models; write the variable itself", call. = FALSE)
  mf <- .sx_complete_frame(formula, data)
  y <- mf[[1L]]
  if (inherits(y, "SurvXInterval"))
    stop(what, " needs exact or right-censored times; for interval-censored data (Interval()) use turnbull()", call. = FALSE)
  if (!inherits(y, "SurvXEvent")) stop("the left-hand side of the formula must be Event(time, status)", call. = FALSE)
  if (!entry_ok) .no_entry(y, what)
  y <- unclass(y)
  g <- if (ncol(mf) > 2L) interaction(mf[-1L], drop = TRUE, sep = ", ")
       else if (ncol(mf) == 2L) .sx_as_factor(mf[[2L]])
       else if (nrow(mf)) structure(rep.int(1L, nrow(mf)), levels = "All patients", class = "factor")
       else factor(character(0))
  g <- as.factor(g)
  if (!all(tabulate(as.integer(g), nlevels(g)) > 0L)) g <- droplevels(g)   # droplevels() only when needed
  list(time = as.double(y[, 1L]), status = as.integer(y[, 2L]), group = g,       # whole numbers: checked by Event()
       entry = if (ncol(y) >= 3L) as.double(y[, 3L]) else NULL)
}

# the first argument must be a model formula; a fitted model or a result object given instead stops with its class (project rule 13)
.sx_need_formula <- function(formula, what) {
  if (inherits(formula, "formula")) return(invisible())
  cls <- class(formula)[1L]
  stop(sub(" [(].*$", "", what), " takes a formula Event(time, status) ~ covariates and data, not an object of class '", cls, "'",
       if (S7::S7_inherits(formula)) "; a fitted model or a result object cannot be used here" else "", call. = FALSE)
}

.matrix_rm <- function(v, nrow, ncol, dn = NULL) {
  matrix(v, nrow = nrow, ncol = ncol, byrow = TRUE, dimnames = dn)
}

.flag_text <- function(flags) {
  bits <- c("1" = "iteration limit reached", "2" = "information matrix not positive definite",
            "4" = "non-finite log-likelihood", "8" = "a parameter is diverging or drifts on a flat likelihood",
            "16" = "sum of fitted CIFs exceeds 1 within follow-up", "32" = "sum of fitted CIFs exceeds 1 at infinity",
            "64" = "constrained fit stopped on the boundary")
  on <- bitwAnd(as.integer(flags), as.integer(names(bits))) > 0L
  unname(bits[on])
}


# methods that need the covariates at a single time point do not apply to models with tt() terms
.no_tt <- function(object, what) {
  if (S7::S7_inherits(object, CoxFit) && !is.null(object@tt))
    stop(what, " is not available for a model with time-varying coefficients (tt()); ",
         "use estimates(fit) and tt_effect(fit, times) for the effect at chosen times", call. = FALSE)
  invisible(TRUE)
}

# ---- random numbers -----------------------------------------------------------------------------
# The random draws of SurvX (bootstrap resamples, permutations, folds) come from one of two
# generators, chosen by the rng argument of the function (ADR-008):
#   rng = "R" (default): R's own generator. The C++ core receives its indices from R_unif_index, as
#     sample.int() does, so RNGkind() and set.seed() govern them. seed = NULL (default) takes the
#     seed from the session's random numbers (one draw, so set.seed() before the call reproduces
#     the result; nothing is drawn when the call needs no random numbers); a number gives the same
#     draws on every call and leaves the session's random numbers as they were.
#   rng = "core": the generator of the C++ core (splitmix64), seeded by a whole number that must be
#     given. R's generator is not touched. The same seed gives the same draws in the Python package.
# .resolve_seed() returns a whole number; for rng = "core" it carries the attribute core = TRUE,
# which .with_seed(), .seed_plus() and the .C() calls read. need = FALSE: the call draws no random
# numbers, nothing is taken from the session's generator and the seed is 0.
.resolve_seed <- function(seed, rng = c("R", "core"), need = TRUE) {
  rng <- match.arg(rng)
  if (!is.null(seed) && (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) || seed != round(seed) ||
                         abs(seed) > .Machine$integer.max))
    stop("seed must be NULL or a whole number", call. = FALSE)
  unused <- is.null(seed) && !need
  if (is.null(seed)) {
    if (need && rng == "core") stop("rng = \"core\" needs a whole number as seed", call. = FALSE)
    seed <- if (need) sample.int(.Machine$integer.max, 1L) else 0L
  }
  seed <- as.integer(seed)
  if (rng == "core") attr(seed, "core") <- TRUE
  # no random numbers are wanted: the 0 is a placeholder and is recorded as NULL (methods_used())
  if (unused) attr(seed, "unused") <- TRUE
  seed
}

.seed_core <- function(seed) isTRUE(attr(seed, "core"))

# the seed of stream k (k = 0, 1, ...) derived from seed, keeping the generator choice
.seed_plus <- function(seed, k) {
  r <- .C(SX_seed_stream, as.integer(seed), as.integer(k), out = integer(1L), rc = integer(1L), PACKAGE = "SurvX")
  .sx_rc(r$rc, "stream seed")
  s <- r$out                       # stream 0 is the seed; the others are not seed + k (ADR-038)
  if (.seed_core(seed)) attr(s, "core") <- TRUE
  s
}

# evaluate expr after set.seed(seed) and put the state of the session's generator back afterwards;
# with the core's generator (rng = "core") R's generator is left alone
.with_seed <- function(seed, expr) {
  if (is.null(seed) || .seed_core(seed)) return(expr)
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
            if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

# the same object with every value 0 (covariates switched off for unadjusted curves)
.zero_like <- function(x) { x[] <- 0; x }

# a data frame from a named list of columns of equal length (vectors, or matrices whose columns
# become columns named by their column names); the same object as data.frame(), without its cost
.df <- function(cols) {
  out <- list(); nms <- character(0)
  for (k in seq_along(cols)) {
    v <- cols[[k]]
    if (is.matrix(v)) {
      for (j in seq_len(ncol(v))) { out[[length(out) + 1L]] <- v[, j]; nms <- c(nms, colnames(v)[j]) }
    } else { out[[length(out) + 1L]] <- if (is.null(dim(v))) unname(v) else v; nms <- c(nms, names(cols)[k]) }
  }
  n <- if (length(out)) length(out[[1L]]) else 0L
  names(out) <- nms
  attr(out, "row.names") <- .set_row_names(n)
  class(out) <- "data.frame"
  out
}

# ---- settings: the record of what was run (S7, methods_used()) ----------------------------------
# One value of an argument in the short form that is kept in the slot `settings`: short vectors and
# strings as they are, text for formulas, calls and functions (the user's own functions, such as tt,
# cannot be stored in a comparable form), and only the kind and size for data and long vectors.
.set_value <- function(v, depth = 0L) {
  if (is.null(v)) return(NULL)
  # plain numbers, texts and flags, the most frequent arguments
  if (is.atomic(v) && !is.object(v) && is.null(attributes(v)) && length(v) <= 20L) return(v)
  if (inherits(v, "sx_model")) return(.sx_model_code(v))
  if (is.function(v)) return(paste(gsub("^[ \t\r\n]+|[ \t\r\n]+$", "", deparse(v)), collapse = " "))
  if (inherits(v, "formula") || is.language(v)) {
    v <- deparse(v)
    return(if (length(v) == 1L) v else paste(gsub("^[ \t\r\n]+|[ \t\r\n]+$", "", v), collapse = " "))
  }
  if (is.environment(v)) return("<environment>")
  if (is.data.frame(v)) return(sprintf("<data frame, %d x %d>", nrow(v), ncol(v)))
  if (is.matrix(v) || is.array(v)) return(sprintf("<%s array, %s>", typeof(v), paste(dim(v), collapse = " x ")))
  if (S7::S7_inherits(v)) return(sprintf("<%s>", class(v)[1L]))
  if (is.list(v)) {
    if (depth > 0L || length(v) > 12L) return(sprintf("<list, length %d>", length(v)))
    out <- lapply(v, .set_value, depth = depth + 1L)
    names(out) <- names(v)
    return(out)
  }
  if (is.factor(v)) v <- as.character(v)
  if (is.atomic(v)) {
    if (length(v) > 20L) return(sprintf("<%s, length %d>", typeof(v), length(v)))
    attributes(v) <- if (is.null(names(v))) NULL else list(names = names(v))
    return(v)
  }
  sprintf("<%s>", class(v)[1L])
}

# The settings of the function that is building a fit or a result: every argument of that function
# as resolved at the moment the object is built (defaults filled in, match.arg() done, the seed as
# drawn by .resolve_seed(): refitting with that seed and rng reproduces the draws), the versions, the
# generator, and the rows removed for missing values. It is meant to be an argument of the
# constructor, settings = .sx_settings(), so that it is evaluated in the calling function. `drop`
# names arguments that are not kept, `extra` adds named values the function derived.
# marks an argument that has no value in the frame; the installed version is read once
.sx_absent <- structure(list(), class = ".sx_missing")
.sx_version_cache <- new.env(parent = emptyenv())
.sx_rversion <- function() {
  v <- .sx_version_cache$r
  if (is.null(v)) v <- .sx_version_cache$r <- as.character(getRversion())
  v
}
.sx_version <- function() {
  v <- .sx_version_cache$v
  if (is.null(v)) v <- .sx_version_cache$v <- unname(getNamespaceVersion("SurvX"))
  v
}

.sx_settings <- function(drop = character(), extra = list()) {
  p <- parent.frame()
  k <- sys.parent()
  # the public function: the frame whose function is the one named in the stored call (the object
  # may be built by a helper that has other arguments)
  cl <- get0("cl", envir = p, inherits = FALSE)
  if (is.call(cl)) {
    h <- cl[[1L]]
    if (is.call(h) && length(h) == 3L) h <- h[[3L]]
    fn0 <- if (is.function(h)) h else if (is.name(h)) get0(as.character(h), envir = asNamespace("SurvX"), mode = "function") else NULL
    if (!is.null(fn0)) for (j in seq.int(k, 1L)) if (j > 0L && identical(sys.function(j), fn0)) { k <- j; break }
  }
  fn <- sys.function(k); pe <- if (k > 0L) sys.frame(k) else p
  nm <- names(formals(fn))
  nm <- nm[!nm %in% c("...", "data", "newdata", drop)]
  args <- vector("list", length(nm)); names(args) <- nm
  for (a in nm) {
    v <- get0(a, envir = pe, inherits = FALSE, ifnotfound = .sx_absent)
    if (identical(v, .sx_absent)) { args[a] <- list(NULL); next }
    if (a == "seed") { su <- get0(".sx_seed_used", envir = p, inherits = FALSE); if (is.null(su)) su <- get0(".sx_seed_used", envir = pe, inherits = FALSE); if (!is.null(su)) v <- su }
    if (a == "seed" && isTRUE(attr(v, "unused"))) v <- NULL
    if (a == "seed" && !is.null(v)) attr(v, "core") <- NULL
    args[a] <- list(.set_value(v))
  }
  f <- get0("f", envir = p, inherits = FALSE)
  if (!is.list(f) || is.null(f$mf)) f <- get0("f", envir = pe, inherits = FALSE)
  removed <- if (is.list(f) && !is.null(f$mf)) length(attr(f$mf, "na.action")) else NA_integer_
  seed_given <- if ("seed" %in% nm && k > 0L) !is.null(tryCatch(match.call(fn, sys.call(k))[["seed"]], error = function(e) NULL))
  list(args = args, extra = lapply(extra, .set_value), removed = removed, seed_given = seed_given,
       versions = c(SurvX = .sx_version(), R = .sx_rversion()),
       rng_kind = if ("seed" %in% nm) paste(RNGkind(), collapse = "/") else NA_character_)
}

# functions about coefficients: a model whose linear predictor is the offset alone has none
.sx_need_covariates <- function(fit, what) {
  if (!ncol(fit@X))
    stop(what, " needs a model with covariates: the linear predictor of this model is its offset alone, without coefficients; ",
         "to examine a known linear predictor lp, fit it as a covariate (~ lp)", call. = FALSE)
}
