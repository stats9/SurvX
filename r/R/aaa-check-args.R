# Checks of the arguments whose kind follows from their default value, so that a value of the wrong kind stops with a
# message naming the argument instead of failing inside a computation. Called as the first statement of a public function;
# it reads the formal arguments of that function and looks only at arguments that were given.
.sx_count_args <- c("B", "folds", "nkeep", "max_grid", "max_grid_t", "groups", "ntree", "ngrid", "max_ice", "nsim", "nrep",
                    "nsplit", "ntime", "bags", "band", "calibration_band", "max_iter", "nlambda", "phi_reps", "phi_size", "censoring_grid")
.sx_vector_args <- c("power", "p", "ratio", "hr", "n", "survival", "followup", "accrual", "events", "z")
# arguments that some functions accept without any check of their own; the others check themselves, with their own messages
.sx_domain_args <- c("seed", "rng", "tau", "sides", "ratio", "tol", "df", "knots", "cuts", "lwd", "lty", "cex", "xlim", "ylim", "nimpute", "bs_prob", "quantiles", "ps_formula", "tt", "threads")
# the largest whole number that the routines take, and the largest number of threads
.sx_int_max <- .Machine$integer.max
.sx_threads_max <- 1024L
# arguments that hold values in a row: a matrix of several rows and columns has no order that could be meant
.sx_row_args <- c("times", "tau", "knots", "cuts", "breaks", "landmarks", "thresholds", "cutoffs", "horizon", "t", "quantiles", "pseudo_time", "mark.times", "hr", "z", "events",
                  "events2", "planned_events", "coef", "lambda", "init", "info2", "theta", "subset", "levels", "p", "n", "power", "xlim", "ylim", "col", "lty", "lwd", "labels", "cause.names", "cause")
.sx_text_args <- c("title", "subtitle", "xlab", "ylab", "caption", "main")

# arguments whose range only some functions leave unchecked (the others give their own, more specific messages)
.sx_domain_funs <- list(
  level = c("aj", "auc_t", "average_effect", "brier_score", "cindex", "estimates", "hazard_np", "hazard_plot", "importance", "km", "tt_effect"),
  cause = c("adjusted_risk", "auc_t", "brier_score", "calibration", "cif_data", "cifreg_binom", "cif_plot", "cindex", "decision_curve", "directcif", "dist_plot", "fg", "fg_path", "gray_test",
            "landmark", "model_guide", "partial_dependence", "predictive_bound", "pseudo_glm"),
  bw = "hazard_np",
  gamma = "cif_coherent",
  pseudo_time = "rforest", pseudo_cause = "rforest",
  max_iter = c("cifreg_binom", "cox", "csc", "cure", "directcif", "fg", "parsurv", "pseudo_glm", "turnbull"))

# the kind of every argument of a function follows from its default only: worked out once per function and kept
.sx_ca_cache <- new.env(parent = emptyenv())
.sx_ca_kinds <- function(fun, fname) {
  fml <- formals(fun)
  out <- list()
  for (a in setdiff(names(fml), "...")) {
    required <- identical(fml[[a]], quote(expr = ))
    def <- if (required) NULL else fml[[a]]
    flag <- is.logical(def) && length(def) == 1L && !is.na(def)
    number <- is.numeric(def) && length(def) == 1L
    count <- a %in% .sx_count_args && (number || is.null(def))
    text <- a %in% .sx_text_args
    data <- a == "data"
    named <- a %in% c("times", "cause", "reference", "scale", "baseline", "grid", "horizon", "t", "mtry", "tree", "level", "cure", "terms", "col", "labels", "conf.int", "init")
    domain <- a %in% .sx_domain_args || fname %in% .sx_domain_funs[[a]]
    # an argument that takes one of a few words (the default lists them; link of directcif() also takes a number): a number, a flag or a list is not one of them
    row <- a %in% .sx_row_args
    choice <- a != "link" && a != "forms" && !(flag || number || count || text || data || named || domain) && is.call(def) && identical(def[[1L]], quote(c)) && length(def) > 2L && all(vapply(as.list(def)[-1L], is.character, NA))
    if (flag || number || count || text || data || named || domain || choice || row)
      out[[a]] <- list(missing = call("missing", as.name(a)), required = required, def = def, flag = flag, number = number, count = count, text = text, data = data,
                       named = named, domain = domain, choice = choice, row = row)
  }
  list(kinds = out, names = names(fml))
}

# the arguments of a function that hold fitted models: a model that did not converge is told once per call of the user. The functions
# with character() report the convergence of their own fits in the result. predict() is checked in .sx_predict_args().
.sx_fit_args <- list(adjusted_risk = "fit", assess = c("x", "fit"), cif_coherent = "...", cif_data = "x", cif_plot = "x", cindex = "object", decision_curve = "risks", hazard_plot = "x",
                     predictive_bound = c("fit", "survival", "censoring", "incidence"), roc_curve = c("x", "fit"), term_value = "fit", tt_effect = "fit",
                     compare_models = character(), model_guide = character(), model_scan = character(), sim_study = character())
.sx_is_fit <- function(v) S7::S7_inherits(v) && !is.function(v)
.sx_fit_converged <- function(v) {
  if (S7::S7_inherits(v, SurvXFGPath)) return(TRUE)          # a path is chosen from among its converged fits
  if (S7::S7_inherits(v, LandmarkFit)) return(all(vapply(v@fits, .sx_fit_converged, NA)))
  if (!S7::prop_exists(v, "converged") && !S7::S7_inherits(v, CSCFit) && !S7::S7_inherits(v, ParCSCFit)) return(TRUE)
  tryCatch(.scan_converged(v), error = function(e) TRUE)
}
# fits: a list of values, each a model, a list of models or anything else; env: the frame of the function called. Inside another function
# of the package that has looked at its models (the mark) nothing is said, so that a bootstrap or a figure does not repeat the warning.
.sx_warn_converged <- function(fits, env) {
  assign(".sx_fits_seen", TRUE, envir = env)
  bad <- character()
  for (a in names(fits)) {
    v <- fits[[a]]
    many <- is.list(v) && !is.object(v)
    v <- if (many) v else list(v)
    out <- which(vapply(v, function(m) .sx_is_fit(m) && !.sx_fit_converged(m), NA))
    if (!length(out)) next
    nm <- names(v)[out]
    if (length(nm)) nm <- ifelse(nzchar(nm), paste0("'", nm, "'"), out)
    bad <- c(bad, if (!many) (if (a %in% c("survival", "censoring", "incidence")) paste("the model given as", a) else "the model")
                  else paste(if (length(out) > 1L) "models" else "model", paste(if (length(nm)) nm else out, collapse = ", ")))
  }
  if (!length(bad)) return(invisible(FALSE))
  ns <- topenv()
  outer <- NULL
  for (i in seq_len(sys.nframe() - 1L)) {
    fr <- sys.frame(i)
    if (identical(fr, env)) break
    if (!identical(environment(sys.function(i)), ns)) next
    if (exists(".sx_fits_seen", envir = fr, inherits = FALSE)) return(invisible(FALSE))
    if (is.null(outer)) outer <- fr
  }
  if (!is.null(outer)) assign(".sx_fits_seen", TRUE, envir = outer)
  warning(paste(bad, collapse = " and "), " did not converge: the estimates are not a solution, so neither they nor the results computed from them should be used; ",
          "print() of the model gives the reason", call. = FALSE)
  invisible(TRUE)
}

.sx_check_args <- function() {
  fun <- sys.function(sys.parent())
  fname <- tryCatch(as.character(sys.call(sys.parent())[[1L]]), error = function(e) "")
  fname <- if (length(fname)) fname[length(fname)] else ""
  # do.call(directcif, ...) and a copy of the function under another name: the name is found from the function itself
  ns <- topenv()
  if (!nzchar(fname) || !identical(ns[[fname]], fun))
    for (a in unique(c(unlist(.sx_domain_funs), names(.sx_fit_args)))) if (identical(ns[[a]], fun)) { fname <- a; break }
  env <- parent.frame()
  info <- if (nzchar(fname)) .sx_ca_cache[[fname]]
  if (is.null(info) || !identical(info$fun, fun)) { info <- .sx_ca_kinds(fun, fname); info$fun <- fun; if (nzchar(fname)) assign(fname, info, envir = .sx_ca_cache) }
  for (a in names(info$kinds)) {
    k <- info$kinds[[a]]
    if (eval(k$missing, env)) next
    required <- k$required; def <- k$def; flag <- k$flag; number <- k$number; count <- k$count; text <- k$text
    data <- k$data; named <- k$named; domain <- k$domain; choice <- k$choice
    v <- get(a, envir = env, inherits = FALSE)
    if (!required && identical(v, def)) next
    if (k$row && is.matrix(v) && min(dim(v)) > 1L) stop(a, " must be a vector, not a matrix", call. = FALSE)
    if (choice && !is.null(v) && !is.character(v))
      stop(a, " must be one of ", paste0('"', as.list(def)[-1L], '"', collapse = ", "), call. = FALSE)
    if (choice) next
    if (domain) .sx_check_domain(a, v, fname)
    if (!(flag || number || count || text || data || named)) next    # only the range of values is checked
    if (flag) {
      if (!isTRUE(v) && !isFALSE(v)) stop(a, " must be TRUE or FALSE", call. = FALSE)
    } else if (count) {
      # NULL: no default, or ntime = NULL (every event time); a list: named groups of covariates
      if (is.null(v) && (is.null(def) || a == "ntime") || a == "groups" && is.list(v) && length(v)) next
      # logical values are left to the function: band = TRUE or FALSE is meaningful in some
      if (is.logical(v) && length(v) == 1L && !is.na(v) && a %in% c("band", "calibration_band")) next
      if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0 || v > 1e8 || v != trunc(v))
        stop(a, " must be a whole number, zero or larger", call. = FALSE)
    } else if (named) {
      if (is.null(v) && !required && is.null(def)) next
      .sx_check_named(a, v, def, info$names)
    } else if (number) {
      # some of these take a vector of values (several powers, allocation ratios, probabilities)
      if (!(is.numeric(v) || (is.logical(v) && length(v) == 1L && !is.na(v))) || anyNA(v) || !length(v) ||
          (length(v) != 1L && !a %in% .sx_vector_args))
        stop(a, " must be ", if (a %in% .sx_vector_args) "numbers" else "one number", call. = FALSE)
    } else if (text) {
      if (is.null(v) || inherits(v, "sx_auto")) next
      if (is.logical(v) && length(v) == 1L && !is.na(v)) next    # caption = FALSE switches a line of the figure off
      if (!(is.character(v) || is.language(v)) || (is.character(v) && (length(v) != 1L || is.na(v))))
        stop(a, " must be one text, or NULL to leave it out", call. = FALSE)
    } else {
      if (is.null(v) && !required && is.null(def)) next    # an optional data frame
      if (S7::S7_inherits(v, SurvXSim)) next
      if (!(is.data.frame(v) || (is.matrix(v) && !is.null(colnames(v))) || (is.list(v) && !is.null(names(v)))))
        stop("data must be a data frame", call. = FALSE)
      if ((is.data.frame(v) || is.matrix(v)) && !nrow(v)) stop("data has no rows", call. = FALSE)
    }
  }
  fits <- .sx_fit_args[[fname]]
  if (!is.null(fits) && identical(ns[[fname]], fun)) {
    fits <- if (identical(fits, "...")) list(... = eval(quote(list(...)), env))
            else sapply(Filter(function(a) !eval(call("missing", as.name(a)), env), fits), get, envir = env, inherits = FALSE, simplify = FALSE)
    .sx_warn_converged(fits, env)
  }
  invisible(TRUE)
}

# match.arg() of the package: as in R, with a message that names the argument and shows the value given
match.arg <- function(arg, choices, several.ok = FALSE) {
  e <- substitute(arg)
  if (missing(choices)) {
    up <- sys.parent()
    choices <- eval(formals(sys.function(up))[[as.character(e)]], envir = sys.frame(up))
  }
  if (is.null(arg)) return(choices[1L])
  words <- all.names(e, functions = FALSE)
  a <- if (is.call(e) && is.character(e[[length(e)]])) e[[length(e)]] else words[length(words)]
  bad <- function(given = "") stop(a, " must be ", if (several.ok) "any of " else "one of ", paste0('"', choices, '"', collapse = ", "), given, call. = FALSE)
  if (!is.character(arg)) bad()
  if (!several.ok) {
    if (identical(arg, choices)) return(arg[1L])
    if (length(arg) != 1L) bad(paste0(", not ", length(arg), " values"))
  } else if (!length(arg)) bad()
  i <- pmatch(arg, choices, nomatch = 0L, duplicates.ok = TRUE)
  wrong <- arg[i == 0L]
  if (length(wrong) && (!several.ok || all(i == 0L))) bad(if (is.na(wrong[1L])) ", not NA" else paste0(", not \"", wrong[1L], "\""))
  choices[i[i > 0L]]
}

# a column of data given by its name; `what` is the argument that names it
.sx_column <- function(v, data, what, fn = NULL) {
  if (!(is.character(v) && length(v) == 1L)) return(v)
  if (is.null(data) || !v %in% names(data))
    stop(if (!is.null(fn)) paste0(fn, "(): "), what, " = '", v, "' is not a column of data", if (is.null(data)) " (no data was given)" else "", call. = FALSE)
  data[[v]]
}

# vectors with one value per subject of the functions that take vectors; a data frame, a function or an environment has no such values
.sx_check_vectors <- function(...) {
  v <- list(...)
  for (a in names(v)) if (!is.null(v[[a]]) && (!is.atomic(v[[a]]) || is.matrix(v[[a]]))) stop(a, " must be a vector with one value per subject", call. = FALSE)
  invisible(TRUE)
}

# arguments with the same meaning in every function that has them
.sx_check_named <- function(a, v, def, args) {
  bad <- function(what) stop(a, " must be ", what, call. = FALSE)
  plain <- is.atomic(v) && !is.object(v) || is.factor(v)
  switch(a,
    times = {
      if (!(is.numeric(v) && length(v) && !anyNA(v))) bad("numbers, without missing values")
      if (any(v < 0)) bad("non-negative numbers (a time is counted from the origin of the follow-up)")
      # predictions accept Inf (the plateau); curves with bootstrap intervals, figures and the tools of a forest do not
      if (any(c("B", "xlab", "tree", "ngrid", "matrix") %in% args) && !all(is.finite(v))) bad("finite numbers")
    },
    grid = {
      if (!(is.numeric(v) && length(v) && all(is.finite(v)) && !(length(v) == 1L && v <= 0)) || (is.numeric(def) && length(v) != 1L)) bad("positive, finite numbers")
      if (is.numeric(def) && (v != trunc(v) || v > 1e6)) bad("a whole number of time points (at most 1000000)")
    },
    horizon = if (!(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0))) bad("positive, finite numbers"),
    t = if (!(is.numeric(v) && length(v) && all(is.finite(v)))) bad("finite numbers"),
    mtry = , tree = if (!(is.numeric(v) && length(v) == 1L && is.finite(v) && v <= .sx_int_max)) bad("one whole number, 1 or larger"),
    level = {
      if (!(is.numeric(v) && length(v) == 1L && !is.na(v))) bad("one number")
      if (args[1L] %in% c("x", "object") && !(v > 0 && v < 1)) bad("a number between 0 and 1")    # methods of a fit
    },
    # names of the curves of a figure: how many are needed is known to the figure only (.sx_curve_names)
    labels = if (!is.null(v) && !(is.character(v) && length(v) && !anyNA(v) || is.factor(v) && !anyNA(v) || is.expression(v))) bad("texts, one for each curve"),
    conf.int = if (!(isTRUE(v) || isFALSE(v))) bad("TRUE or FALSE"),
    init = if (!is.null(v) && !(is.numeric(v) && length(v) && all(is.finite(v)))) bad("finite numbers, or NULL"),
    # a cause is a number; only sim_study() also takes the name of a cause
    cause = if ((args[1L] %in% c("x", "object") && is.numeric(v) && length(v) && all(is.finite(v)) && any(v < 1 | v != trunc(v))) || (is.numeric(v) && any(is.finite(v) & v > .sx_int_max))) bad("a whole number, 1 or larger") else if ((is.numeric(def) && length(v) != 1L) || !(plain && length(v) && !anyNA(v) && (is.numeric(v) && all(is.finite(v)) || "nrep" %in% args))) bad("the number of a cause"),
    reference = if (!(plain && length(v) == 1L && !is.na(v))) bad("one value"),
    scale = if (("baseline" %in% args || is.character(def)) && !(is.character(v) && length(v) && !anyNA(v))) bad("text"),
    baseline = if ((is.character(def) || is.null(def)) && !is.function(v) && !(length(v) && (is.list(v) || is.character(v) && !anyNA(v)))) bad("the name of a baseline"),
    cure = if ("formula" %in% args && !inherits(v, "formula")) bad("a one-sided formula such as ~ x"),
    terms = if (!(is.character(v) && length(v) && !anyNA(v))) bad("the names of model terms"),
    col = if (!is.null(v) && !(is.atomic(v) && !is.factor(v) && length(v) &&
        (is.character(v) && !inherits(tryCatch(suppressWarnings(grDevices::col2rgb(v)), error = function(e) e), "error") ||
         is.numeric(v) && !any(is.nan(v)) && all(is.na(v) | (v >= 1 & v <= .sx_int_max & v == trunc(v))))))
      bad("colours: names, hexadecimal codes or positions in the palette (1, 2, ...)"))
  invisible(TRUE)
}

# the range of values of arguments with the same meaning in every function that has them
.sx_check_domain <- function(a, v, fname = "") {
  bad <- function(what) stop(a, " must be ", what, call. = FALSE)
  one <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  whole <- function(x, lo = 1, up = .sx_int_max) one(x) && x == trunc(x) && x >= lo && x <= up
  switch(a,
    level = if (is.numeric(v) && !all(is.finite(v) & v > 0 & v < 1)) bad("a number between 0 and 1"),
    cause = if (is.numeric(v) && (anyNA(v) || any(v < 1) || any(v != trunc(v)) || any(v > .sx_int_max))) bad("a whole number, 1 or larger"),
    max_iter = if (!whole(v, if (fname == "fg") 1 else 0)) bad(if (fname == "fg") "a whole number, 1 or larger" else "a whole number, zero or larger"),
    gamma = if (!(one(v) && v > 0 && v < 1)) bad("a number between 0 and 1"),
    bw = if (!is.null(v) && !(is.numeric(v) && length(v) == 1L && is.finite(v) && v > 0)) bad("one positive number, or NULL"),
    seed = if (!is.null(v) && !whole(v, -.sx_int_max)) bad("one whole number between -2147483647 and 2147483647, or NULL"),
    tol = if (!(one(v) && v > 0 && v < 1)) bad("one positive number below 1 (a relative tolerance)"),
    tau = if (!is.null(v) && !fname %in% c("sample_size_surv", "power_surv", "sample_size_surv", "") && !(is.numeric(v) && length(v) && !anyNA(v) && all(v > 0))) bad("positive times (Inf: the whole follow-up)"),
    sides = if (!(is.numeric(v) && length(v) == 1L && v %in% 1:2)) bad("1 or 2"),
    ratio = if (!(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0))) bad("positive, finite numbers"),
    rng = if (!(is.null(v) || identical(v, c("R", "core")) || is.character(v) && length(v) == 1L && v %in% c("R", "core"))) bad("\"R\" or \"core\""),
    df = if (!is.null(v) && !whole(v, up = 1e4)) bad("a whole number, 1 or larger (at most 10000)"),
    threads = if (!whole(v, up = .sx_threads_max)) bad("a whole number, 1 or larger (at most 1024)"),
    knots = , cuts = if (!is.null(v) && !(is.list(v) && !is.data.frame(v) && length(v)) && !(is.numeric(v) && length(v) && all(is.finite(v)))) bad("finite numbers, or NULL"),
    lwd = , cex = if (!(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0 & v <= 100))) bad("positive numbers (at most 100)"),
    xlim = , ylim = if (!is.null(v) && !(is.numeric(v) && length(v) == 2L && all(is.finite(v)) && v[1L] < v[2L])) bad("two finite numbers, the smaller one first, or NULL"),
    lty = if (!is.null(v) && !(is.atomic(v) && !is.factor(v) && length(v) && (is.numeric(v) && all(is.finite(v)) && all(v >= 0 & v <= 1e6 & v == trunc(v)) ||
        is.character(v) && all(grepl("^([1-9A-Fa-f]{2}){1,4}$", v) | v %in% c("blank", "solid", "dashed", "dotted", "dotdash", "longdash", "twodash")))))
      bad("line types: whole numbers (1 solid, 2 dashed, 3 dotted, ...) or names such as \"dashed\""),
    pseudo_time = if (!is.null(v) && !(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0) && !anyDuplicated(v))) bad("one or more distinct positive times"),
    pseudo_cause = if (!whole(v)) bad("a whole number of at least 1"),
    nimpute = if (!whole(v)) bad("a whole number, 1 or larger"),
    bs_prob = if (!(one(v) && v > 0 && v <= 1)) bad("a number above 0 and up to 1"),
    quantiles = if (!(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0 & v < 1))) bad("numbers between 0 and 1"),
    ps_formula = if (!is.null(v) && !inherits(v, "formula")) bad("a formula, or NULL"),
    tt = if (!is.null(v) && !is.function(v) && !(is.list(v) && length(v) && all(vapply(v, is.function, NA)))) bad("a function, a list of functions, or NULL"))
  invisible(TRUE)
}

# the names of the curves of a figure: those given by the user, one for each curve and never recycled, or the default names
.sx_curve_names <- function(labels, default) {
  if (is.null(labels)) return(default)
  if (length(labels) != length(default)) stop("labels must have ", length(default), " element", if (length(default) != 1L) "s", ", one for each curve", call. = FALSE)
  if (is.factor(labels)) as.character(labels) else labels
}
