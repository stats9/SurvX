# methods_used() (R9 step S7): the record of what was run, read from the slot `settings` that every fit and result keeps.
# Layout and bookkeeping only, no statistics (no literature source needed, project rule 10(d)); the sources of the methods are
# those of sx_references(fit). Design: docs/R9_S7_DESIGN.md.

SurvXMethodsUsed <- S7::new_class("SurvXMethodsUsed", package = "SurvX",
  properties = list(
    table = S7::class_data.frame,     # setting, then one column of values per object, then differs (several objects)
    objects = S7::class_character,    # names of the objects
    classes = S7::class_character,
    recorded = S7::class_logical))    # FALSE where an object kept no settings (made before they were recorded)

# one value as text
.mu_fmt <- function(v) {
  if (is.null(v)) return("NULL")
  if (is.list(v)) return(paste0("list(", paste(paste0(names(v), if (!is.null(names(v))) " = " else "", vapply(v, .mu_fmt, "")), collapse = ", "), ")"))
  if (is.numeric(v)) v <- format(v, digits = 15L, trim = TRUE)
  if (length(v) == 0L) return("character(0)")
  nm <- names(v)
  out <- paste(if (is.null(nm)) as.character(v) else paste0(nm, " = ", v), collapse = ", ")
  if (length(v) > 1L) paste0("c(", out, ")") else out
}

# the record of a result that is a plain table or list: kept as its attribute "sx_record", with the same content as the slot
# `settings` of the S7 results. env: the frame of the public function; drop: its data arguments; given: was seed supplied
.sx_record <- function(x, fn, env, drop, given) {
  nm <- setdiff(ls(env, sorted = FALSE), c(drop, "..."))
  fm <- names(formals(get(fn, envir = asNamespace("SurvX"), mode = "function")))
  nm <- intersect(if (is.null(fm) || identical(fm, "...")) nm else fm, nm)
  if (fn %in% c("importance", "simulate")) nm <- setdiff(ls(env), c(drop, "..."))
  args <- lapply(stats::setNames(nm, nm), function(a) {
    v <- tryCatch(get(a, envir = env), error = function(e) NULL)     # a missing argument without default
    if (a == "rng" && length(v) > 1L) v <- v[1L]
    if (a == "seed" && !is.null(v)) v <- if (isTRUE(attr(v, "unused"))) NULL else as.integer(v)
    .set_value(v)
  })
  attr(x, "sx_record") <- list(fn = fn, given = given,
    settings = list(args = args, extra = list(), removed = NA_integer_,
                    versions = c(SurvX = unname(getNamespaceVersion("SurvX")), R = as.character(getRversion())),
                    rng_kind = paste(RNGkind(), collapse = "/")))
  x
}
.mu_has_record <- function(x) !is.null(attr(x, "sx_record", exact = TRUE))

# the rows (setting, text) of one object
.mu_rows <- function(x) {
  cls <- class(x)[1L]
  rec <- attr(x, "sx_record", exact = TRUE)
  s7 <- is.null(rec)
  call <- if (s7 && S7::prop_exists(x, "model_call") && is.call(x@model_call)) x@model_call
  fn <- if (!s7) rec$fn else if (!is.null(call)) paste(deparse(call[[1L]]), collapse = "") else NA_character_
  s <- if (!s7) rec$settings else if (S7::prop_exists(x, "settings")) x@settings else NULL
  head <- c(class = cls, `function` = fn)
  if (is.null(s) || (is.list(s) && !length(s))) {
    return(list(rows = c(head, note = "no settings were recorded for this object"), recorded = FALSE))
  }
  rows <- character(0)
  add <- function(nm, v) rows[nm] <<- .mu_fmt(v)
  if (is.list(s) && !is.null(s$args) && !is.null(s$versions)) {
    add("SurvX version", unname(s$versions["SurvX"])); add("R version", unname(s$versions["R"]))
    if (!is.na(s$rng_kind)) add("RNGkind", s$rng_kind)
    if (!is.na(s$removed)) add("rows removed for missing values", s$removed)
    for (a in names(s$args)) add(a, s$args[[a]])
    for (a in names(s$extra)) add(a, s$extra[[a]])
  } else if (is.list(s)) {
    # classes whose own slot `settings` holds the resolved arguments (designs, forests, simulations)
    for (a in names(s)) add(a, s[[a]])
  } else add("settings", s)
  if ("seed" %in% names(rows)) {
    given <- if (!s7) rec$given else if (!is.null(call)) !is.null(call[["seed"]]) else s$seed_given
    add("seed chosen by", if (rows[["seed"]] == "NULL") "nobody: no random numbers were used"
        else if (identical(given, "forest")) "the forest (its seed, because seed was not given)"
        else if (isTRUE(given)) "the user" else if (isFALSE(given)) "the call (drawn, because seed was not given)" else "not recorded")
  }
  list(rows = c(head, rows), recorded = TRUE)
}

#' What was run: the settings of a fit or result
#'
#' @description
#' \code{methods_used()} prints the record of what was run to produce a fitted model or a result: the version of SurvX and
#' of R, the function, every argument as it was resolved when the object was built (defaults filled in, choices such as
#' \code{ties} settled, the seed that was drawn when \code{seed = NULL}), the random number generator, and the number of rows
#' removed for missing values. Given a named list of fits it prints one table and marks the settings that differ.
#'
#' \strong{Use it when} a result is to be reported or reproduced: the table states what the \code{Methods} section of a paper
#' needs, and the recorded seed with \code{rng} reproduces the random draws of the call.
#'
#' \strong{Use something else when} the published sources of the methods are wanted: \code{\link{sx_references}} takes the same
#' object and lists them; \code{methods_used()} does not repeat them. The call as it was typed is \code{x@model_call}.
#' @param x a fit or result of SurvX (for example from \code{\link{cox}}, \code{\link{fg}}, \code{\link{csc}},
#'   \code{\link{km}}, \code{\link{assess}}, \code{\link{compare_models}}), or a named list of them with unique, non-empty names.
#'   There is no default.
#' @param ... not used.
#' @details
#' Every fit and every result that has a seed, a number of resamples or other resolved arguments stores them in the slot
#' \code{settings} when it is built; nothing is recomputed from the call, so the table states what was done, not what the call
#' would do now. Data and long vectors (weights, clusters) are recorded by their kind and length, formulas, calls and functions
#' (for example the \code{tt} function of \code{\link{cox}}) as text. The seed is described in
#' the section below. Classes that already kept their resolved arguments in a slot
#' \code{settings} of their own (designs, forests, simulations) are shown as they are, without the versions.
#' @section Which seed is recorded:
#' \itemize{
#'   \item SurvX has no seed of its own: there is no fixed or default value set when the package or the session starts.
#'   \item The record belongs to one fit or result, not to the session. Each call keeps its own seed; a later call with
#'     another seed does not change the record of an earlier object, and the record of one object says nothing about the
#'     seeds of other calls.
#'   \item With \code{seed = } given, that number is recorded (row \code{seed chosen by}: \dQuote{the user}).
#'   \item With \code{seed = NULL}, a call that needs random numbers draws one seed from the session generator, uses it
#'     for all its random steps and records it (\dQuote{the call}). Calling the function again with \code{seed} set to
#'     that number reproduces the draws.
#'   \item The number given to \code{set.seed()} is \strong{not} recorded, only the seed that the call drew after it.
#'     Random numbers drawn outside SurvX calls (data simulation by \code{rnorm()}, a random split of the data) are not
#'     recorded at all.
#'   \item Results that are plain tables or lists (\code{cif_data()}, \code{cif_plot()}, \code{calibration()},
#'     \code{importance()}, \code{roc_compare()}, \code{area_test()}, \code{rmtl_test()}, \code{simulate()}) keep the
#'     same record with them: \code{methods_used(x)} shows it, and \code{attr(x, "seed")} gives the number where random
#'     numbers were used. Selecting columns (\code{x[, 1:3]}) drops the record; selecting rows keeps it.
#'   \item The row \code{seed} is \code{NULL} where the call used no random numbers.
#' }
#' @return
#' An object of class \code{SurvXMethodsUsed} with the table in \code{x@table} (columns \code{setting}, one column per object and,
#' for several objects, \code{differs} with a star where the objects differ). \code{print} shows the table;
#' \code{as.data.frame} returns it. An object made before settings were kept is listed with a note instead of values.
#' @section Interpreting the result:
#' A row such as \code{ties  efron} states that the Efron approximation was used; \code{rows removed for missing values  3}
#' states that three rows of the data were left out because a variable of the model was missing, so the model was fitted to the
#' other rows. \code{seed  329194521} with \code{rng  R} means that the call drew that seed from the session generator. In a list
#' of fits a star in \code{differs} marks a setting that is not the same in all of them. The table does not say whether a setting
#' is suitable for the data.
#' @section Messages and common problems:
#' \itemize{
#'   \item \dQuote{methods_used(): 'x' must be a SurvX fit or result, or a named list of them}: give a fitted object or
#'   \code{list(a = fit1, b = fit2)}.
#'   \item \dQuote{a list of fits needs unique, non-empty names}: name every element.
#'   \item \dQuote{no settings were recorded for this object}: the object was made before settings were kept; refit it.
#' }
#' @section Works with:
#' Every fit and result of the package: models (\code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}}, \code{\link{fg_path}},
#' \code{\link{directcif}}, \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{pseudo_glm}}, \code{\link{cifreg_binom}}),
#' estimators (\code{\link{km}}, \code{\link{aj}}, \code{\link{rmtl}}), evaluators (\code{\link{assess}},
#' \code{\link{compare_models}}, \code{\link{model_scan}}), forests, ROC curves and the other result classes.
#' Landmark supermodels carry the settings of the fit they were built from. A number or text is refused.
#' @references
#' No statistical method is involved; the sources of the methods behind a fit are listed by \code{\link{sx_references}}.
#' All references: \code{sx_references("methods_used")}.
#' @seealso \code{\link{sx_references}}, \code{\link{report}}.
#' @examples
#' set.seed(1)
#' d <- data.frame(time = rexp(100), status = rbinom(100, 1, 0.8), x = rnorm(100), g = gl(2, 50))
#' d$x[3] <- NA
#' a <- cox(Event(time, status) ~ x + g, d)
#' methods_used(a)   # the version, the resolved ties, and one row removed for a missing value
#' b <- cox(Event(time, status) ~ x + g, d, ties = "breslow")
#' methods_used(list(efron = a, breslow = b))    # a star in 'differs' marks ties
#' k <- km(Event(time, status) ~ g, d, band = "ep")
#' methods_used(k)                       # the seed that was drawn for the band
#' @export
methods_used <- function(x, ...) {
  .sx_check_args()
  if (.mu_has_record(x)) {
    x <- list(object = x); nm <- "object"
  } else if (is.list(x) && !S7::S7_inherits(x)) {
    if (!length(x)) stop("methods_used(): 'x' is an empty list; give a fitted model or a named list of fitted models", call. = FALSE)
    nm <- names(x)
    if (is.null(nm) || anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm))
      stop("methods_used(): a list of fits needs unique, non-empty names (list(a = fit1, b = fit2))", call. = FALSE)
    if (!all(vapply(x, function(o) S7::S7_inherits(o) || .mu_has_record(o), NA))) stop("methods_used(): every element of the list must be a SurvX fit or result", call. = FALSE)
  } else if (S7::S7_inherits(x) && !S7::S7_inherits(x, SurvXMethodsUsed)) {
    x <- list(object = x); nm <- "object"
  } else stop("methods_used(): 'x' must be a SurvX fit or result, or a named list of them (not ", class(x)[1L], ")", call. = FALSE)
  res <- lapply(x, .mu_rows)
  keys <- unique(unlist(lapply(res, function(r) names(r$rows))))
  tab <- data.frame(setting = keys, stringsAsFactors = FALSE)
  for (i in seq_along(res)) tab[[nm[i]]] <- unname(res[[i]]$rows[keys])
  if (length(res) > 1L) {
    v <- as.matrix(tab[nm]); v[is.na(v)] <- "-"
    tab$differs <- ifelse(apply(v, 1L, function(r) length(unique(r)) > 1L), "*", "")
  }
  SurvXMethodsUsed(table = tab, objects = nm, classes = vapply(x, function(o) class(o)[1L], ""),
                   recorded = vapply(res, `[[`, NA, "recorded"))
}

S7::method(as.data.frame, SurvXMethodsUsed) <- function(x, row.names = NULL, optional = FALSE, ...) x@table

S7::method(print, SurvXMethodsUsed) <- function(x, ...) {
  cat("Methods used (what was run; the sources of the methods: sx_references(fit))\n\n")
  tab <- x@table; tab[is.na(tab)] <- "-"
  tab$setting <- format(tab$setting)
  print(tab, row.names = FALSE, right = FALSE)
  if (any(!x@recorded))
    cat("\nNo settings were recorded for: ", paste(x@objects[!x@recorded], collapse = ", "), " (made before settings were kept).\n", sep = "")
  if (ncol(x@table) > 3L) cat("\n'differs' marks the settings that are not the same in all objects.\n")
  invisible(x)
}

# the model generics: a record of settings is not a model (project rule 13)
.mu_no <- function(what) { force(what); function(object, ...) stop(what, "() is not defined for the result of methods_used(): it is a record of settings, not a model; use ", what, "() of the fit itself", call. = FALSE) }
S7::method(coef, SurvXMethodsUsed) <- .mu_no("coef")
S7::method(vcov, SurvXMethodsUsed) <- .mu_no("vcov")
S7::method(confint, SurvXMethodsUsed) <- .mu_no("confint")
S7::method(logLik, SurvXMethodsUsed) <- .mu_no("logLik")
S7::method(residuals, SurvXMethodsUsed) <- .mu_no("residuals")
S7::method(update, SurvXMethodsUsed) <- .mu_no("update")
S7::method(formula, SurvXMethodsUsed) <- .mu_no("formula")
S7::method(nobs, SurvXMethodsUsed) <- .mu_no("nobs")
S7::method(summary, SurvXMethodsUsed) <- function(object, ...) { print(object); invisible(object) }
local({
  g <- S7::new_external_generic("stats", "model.matrix", "object")
  S7::method(g, SurvXMethodsUsed) <- .mu_no("model.matrix")
  g <- S7::new_external_generic("stats", "predict", "object")
  S7::method(g, SurvXMethodsUsed) <- .mu_no("predict")
})
