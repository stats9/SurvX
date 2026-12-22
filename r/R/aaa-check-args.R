# Checks of the arguments whose kind follows from their default value, so that a value of the wrong kind stops with a
# message naming the argument instead of failing inside a computation. Called as the first statement of a public function;
# it reads the formal arguments of that function and looks only at arguments that were given.
.sx_count_args <- c("B", "folds", "nkeep", "max_grid", "max_grid_t", "groups", "ntree", "ngrid", "max_ice", "nsim", "nrep",
                    "nsplit", "ntime", "bags", "band", "calibration_band", "max_iter", "nlambda", "phi_reps", "phi_size", "censoring_grid")
.sx_vector_args <- c("power", "p", "ratio", "hr", "n", "survival", "followup", "accrual", "events", "z")
# arguments that some functions accept without any check of their own; the others check themselves, with their own messages
.sx_domain_args <- c("seed", "rng", "tau", "sides", "ratio", "tol", "df", "knots", "cuts", "lwd", "cex", "nimpute", "bs_prob", "quantiles", "ps_formula", "tt", "threads")
.sx_text_args <- c("title", "subtitle", "xlab", "ylab", "caption", "main")

# arguments whose range only some functions leave unchecked (the others give their own, more specific messages)
.sx_domain_funs <- list(
  level = c("aj", "average_effect", "cindex", "estimates", "hazard_np", "hazard_plot", "importance", "km", "tt_effect"),
  cause = c("adjusted_risk", "cif_data", "cif_plot", "cindex", "directcif", "dist_plot", "fg", "fg_path", "gray_test",
            "partial_dependence", "predictive_bound"),
  bw = "hazard_np",
  max_iter = c("cox", "csc", "cure", "directcif", "fg", "parsurv", "turnbull"))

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
    named <- a %in% c("times", "cause", "reference", "scale", "baseline", "grid", "horizon", "t", "mtry", "tree", "level", "cure", "terms", "col")
    domain <- a %in% .sx_domain_args || fname %in% .sx_domain_funs[[a]]
    # an argument that takes one of a few words (the default lists them; link of directcif() also takes a number): a number, a flag or a list is not one of them
    choice <- a != "link" && a != "forms" && !(flag || number || count || text || data || named || domain) && is.call(def) && identical(def[[1L]], quote(c)) && length(def) > 2L && all(vapply(as.list(def)[-1L], is.character, NA))
    if (flag || number || count || text || data || named || domain || choice)
      out[[a]] <- list(required = required, def = def, flag = flag, number = number, count = count, text = text, data = data,
                       named = named, domain = domain, choice = choice)
  }
  list(kinds = out, names = names(fml))
}

.sx_check_args <- function() {
  fun <- sys.function(sys.parent())
  fname <- tryCatch(as.character(sys.call(sys.parent())[[1L]]), error = function(e) "")
  fname <- fname[length(fname)]
  env <- parent.frame()
  info <- if (nzchar(fname)) .sx_ca_cache[[fname]]
  if (is.null(info) || !identical(info$fun, fun)) { info <- .sx_ca_kinds(fun, fname); info$fun <- fun; if (nzchar(fname)) assign(fname, info, envir = .sx_ca_cache) }
  for (a in names(info$kinds)) {
    if (eval(call("missing", as.name(a)), env)) next
    k <- info$kinds[[a]]
    required <- k$required; def <- k$def; flag <- k$flag; number <- k$number; count <- k$count; text <- k$text
    data <- k$data; named <- k$named; domain <- k$domain; choice <- k$choice
    v <- get(a, envir = env, inherits = FALSE)
    if (!required && identical(v, def)) next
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
      # predictions accept Inf (the plateau); curves with bootstrap intervals do not
      if ("B" %in% args && !all(is.finite(v))) bad("finite numbers")
    },
    grid = {
      if (!(is.numeric(v) && length(v) && all(is.finite(v)) && !(length(v) == 1L && v <= 0)) || (is.numeric(def) && length(v) != 1L)) bad("positive, finite numbers")
      if (is.numeric(def) && v != trunc(v)) bad("a whole number of time points")
    },
    horizon = if (!(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0))) bad("positive, finite numbers"),
    t = if (!(is.numeric(v) && length(v) && all(is.finite(v)))) bad("finite numbers"),
    mtry = , tree = if (!(is.numeric(v) && length(v) == 1L && is.finite(v))) bad("one number"),
    level = if (!(is.numeric(v) && length(v) == 1L && !is.na(v))) bad("one number"),
    # a cause is a number; only sim_study() also takes the name of a cause
    cause = if ((is.numeric(def) && length(v) != 1L) || !(plain && length(v) && !anyNA(v) && (is.numeric(v) && all(is.finite(v)) || "nrep" %in% args))) bad("the number of a cause"),
    reference = if (!(plain && length(v) == 1L && !is.na(v))) bad("one value"),
    scale = if (("baseline" %in% args || is.character(def)) && !(is.character(v) && length(v) && !anyNA(v))) bad("text"),
    baseline = if ((is.character(def) || is.null(def)) && !is.function(v) && !(length(v) && (is.list(v) || is.character(v) && !anyNA(v)))) bad("the name of a baseline"),
    cure = if ("formula" %in% args && !inherits(v, "formula")) bad("a one-sided formula such as ~ x"),
    terms = if (!(is.character(v) && length(v) && !anyNA(v))) bad("the names of model terms"),
    col = if (!is.null(v) && !(is.atomic(v) && !is.factor(v) && length(v) &&
        (is.character(v) && !inherits(tryCatch(suppressWarnings(grDevices::col2rgb(v)), error = function(e) e), "error") ||
         is.numeric(v) && all(is.na(v) | (is.finite(v) & v >= 0 & v == trunc(v))))))
      bad("colours: names, hexadecimal codes or positions in the palette"))
  invisible(TRUE)
}

# the range of values of arguments with the same meaning in every function that has them
.sx_check_domain <- function(a, v, fname = "") {
  bad <- function(what) stop(a, " must be ", what, call. = FALSE)
  one <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  whole <- function(x, lo = 1) one(x) && x == trunc(x) && x >= lo
  switch(a,
    level = if (is.numeric(v) && !all(is.finite(v) & v > 0 & v < 1)) bad("a number between 0 and 1"),
    cause = if (is.numeric(v) && (anyNA(v) || any(v < 1) || any(v != trunc(v)))) bad("a whole number, 1 or larger"),
    max_iter = if (!(is.numeric(v) && whole(v, 0))) bad("a whole number, zero or larger"),
    bw = if (!is.null(v) && !(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0))) bad("positive numbers, or NULL"),
    seed = if (!is.null(v) && !(one(v) && v == trunc(v))) bad("one whole number, or NULL"),
    tol = if (!(one(v) && v > 0 && v < 1)) bad("one positive number below 1 (a relative tolerance)"),
    tau = if (!is.null(v) && !fname %in% c("sample_size_surv", "power_surv", "sample_size_surv", "") && !(is.numeric(v) && length(v) && !anyNA(v) && all(v > 0))) bad("positive times (Inf: the whole follow-up)"),
    sides = if (!(is.numeric(v) && length(v) == 1L && v %in% 1:2)) bad("1 or 2"),
    ratio = if (!(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0))) bad("positive, finite numbers"),
    rng = if (!(is.null(v) || identical(v, c("R", "core")) || is.character(v) && length(v) == 1L && v %in% c("R", "core"))) bad("\"R\" or \"core\""),
    df = if (!is.null(v) && !whole(v)) bad("a whole number, 1 or larger"),
    threads = if (!whole(v)) bad("a whole number, 1 or larger"),
    knots = , cuts = if (!is.null(v) && !is.list(v) && !(is.numeric(v) && length(v) && all(is.finite(v)))) bad("finite numbers, or NULL"),
    lwd = , cex = if (!(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0))) bad("positive numbers"),
    nimpute = if (!whole(v)) bad("a whole number, 1 or larger"),
    bs_prob = if (!(one(v) && v > 0 && v <= 1)) bad("a number above 0 and up to 1"),
    quantiles = if (!(is.numeric(v) && length(v) && all(is.finite(v)) && all(v > 0 & v < 1))) bad("numbers between 0 and 1"),
    ps_formula = if (!is.null(v) && !inherits(v, "formula")) bad("a formula, or NULL"),
    tt = if (!is.null(v) && !is.function(v) && !is.list(v)) bad("a function, a list of functions, or NULL"))
  invisible(TRUE)
}
