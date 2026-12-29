# S3 and S7 generics of the forests and of their results (project rules 13 and 15).

# ----------------------------------------------------------------------------------------------
# print, summary
# ----------------------------------------------------------------------------------------------
.rf_lines <- function(x) {
  s <- x@settings
  c(paste0(toupper(substr(.rf_family_names[[x@family]], 1L, 1L)), substring(.rf_family_names[[x@family]], 2L)), "",
    paste0("Rows: ", if (x@family == "unsupervised") x@n %/% 2L else x@n, ", covariates: ", ncol(x@X),
           if (!is.null(x@status)) paste0(", events: ", if (x@family == "competing")
             paste(paste0("cause ", seq_len(x@ncause), ": ", tabulate(x@status, x@ncause)), collapse = ", ") else sum(x@status > 0L))),
    paste0("Trees: ", x@ntree, ", covariates tried per node: ", s$mtry, ", smallest terminal node: ", s$nodesize),
    paste0("Splits: ", x@splitrule, if (s$splitmethod != "axis") paste0(", ", s$splitmethod),
           if (s$nsplit > 0L) paste0(", ", s$nsplit, " random cut points") else ", all cut points"),
    paste0("Rows per tree: ", switch(s$sample, subsample = paste0(format(s$sample_fraction), " of the rows without replacement"),
                                     bootstrap = if (s$sample_fraction == 1) "bootstrap sample" else paste0(format(s$sample_fraction), " of the rows with replacement"), none = "all rows",
                                     balanced = "the same number of every class, with replacement"), if (s$honesty) ", honest"),
    if (identical(s$class_rule, "rfq")) "Class rule: probability relative to the share of the class (RFQ)",
    if (identical(s$class_rule, "vote")) "Class rule: the class most trees predict",
    if (!is.null(x@extra$missing)) paste0("Missing covariate values imputed: ", sum(x@extra$missing)),
    if (!is.null(x@error)) c("", "Out-of-bag error:", paste0("  ", names(x@error), ": ", .num(x@error, 4L))),
    "", "Methods: Breiman (2001); Ishwaran et al. (2008, 2014). See sx_references().")
}

S7::method(print, SurvXForest) <- function(x, ...) { cat(.rf_lines(x), sep = "\n"); invisible(x) }
S7::method(summary, SurvXForest) <- function(object, ...) {
  print(object)
  if (object@family != "unsupervised" && object@settings$sample != "none") {
    cat("\nCovariates by minimal depth:\n")
    md <- min_depth(object)
    md <- md[order(md$depth), , drop = FALSE]
    print(utils::head(data.frame(variable = md$variable, depth = .num(md$depth, 2L), selected = md$selected), 10L), row.names = FALSE)
  }
  invisible(object)
}

# ----------------------------------------------------------------------------------------------
# predict and the regression generics
# ----------------------------------------------------------------------------------------------
S7::method(predict, SurvXForest) <- function(object, newdata = NULL, type = NULL, times = NULL, cause = NULL,
                                             probs = c(0.1, 0.5, 0.9), se.fit = FALSE, level = 0.95, ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "a forest", NULL)
  .rf_predict(object, newdata, type, times, cause, probs, se.fit, level)
}

.rf_no <- function(what, why) { force(what); force(why); function(object, ...) stop(what, "() is not defined for a forest: ", why, call. = FALSE) }
S7::method(coef, SurvXForest) <- .rf_no("coef", "it has no parameters; see importance() and partial_dependence()")
S7::method(vcov, SurvXForest) <- .rf_no("vcov", "it has no parameters; predict(se.fit = TRUE) gives standard errors of predictions")
S7::method(confint, SurvXForest) <- .rf_no("confint", "it has no parameters; predict(se.fit = TRUE) gives limits of predictions")
S7::method(logLik, SurvXForest) <- .rf_no("logLik", "it has no likelihood; compare forests by their out-of-bag error")
S7::method(model.matrix, SurvXForest) <- function(object, ...) object@X
S7::method(nobs, SurvXForest) <- function(object, ...) if (object@family == "unsupervised") object@n %/% 2L else object@n
S7::method(formula, SurvXForest) <- function(x, ...) stats::formula(x@model_call$formula)
S7::method(residuals, SurvXForest) <- function(object, ...) {
  if (!object@family %in% c("regression", "pseudo") || object@settings$sample == "none")
    stop("residuals() is defined for regression forests only (observed minus out-of-bag prediction); for Event() responses see plot(what = \"calibration\")", call. = FALSE)
  if (ncol(object@Y) == 1L) return(.sx_ew("sub", object@Y[, 1L], object@oob[, 1L]))
  matrix(.sx_ew("sub", as.double(object@Y), as.double(object@oob)), object@n, dimnames = list(NULL, object@ynames))
}
S7::method(as.data.frame, SurvXForest) <- function(x, row.names = NULL, optional = FALSE, ...) {
  if ("cause" %in% names(list(...)))
    .sx_check_cause(if (x@family == "competing") "all" else "single", list(...)$cause, "as.data.frame()")
  if (is.null(x@oob)) stop("an unsupervised forest has no predictions; use proximity()", call. = FALSE)
  o <- as.data.frame(x@oob)
  names(o) <- switch(x@family, survival = "mortality", competing = paste0("years_lost.", seq_len(x@ncause)),
                     classification = x@ylevels[[1L]], multivariate = paste0("oob.", seq_len(ncol(x@oob))),
                     if (ncol(x@oob) > 1L) x@ynames else "prediction")
  o
}
S7::method(update, SurvXForest) <- function(object, ..., evaluate = TRUE) {
  cl <- object@model_call
  extra <- match.call(expand.dots = FALSE)$...
  for (a in names(extra)) cl[[a]] <- extra[[a]]
  if (evaluate) eval(cl, parent.frame()) else cl
}
S7::method(anova, SurvXForest) <- function(object, ...)
  stop("anova() is not defined for a forest: there is no likelihood; compare out-of-bag errors or use assess()", call. = FALSE)
S7::method(simulate, SurvXForest) <- .sx_no_simulate("a forest", "it does not specify a distribution to draw from; use sim_surv() for simulated data")

# ----------------------------------------------------------------------------------------------
# plot and autoplot
# ----------------------------------------------------------------------------------------------
S7::method(plot, SurvXForest) <- function(x, what = NULL, variable = NULL, times = NULL, cause = NULL, newdata = NULL, rows = NULL,
                                          groups = NULL, level = 0.95, conf = TRUE, ice = TRUE, importance = NULL,
                                          title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                                          hide = NULL, colors = NULL, linetypes = NULL, linewidth = 1.6, ...) {
  .sx_check_args()
  what <- what %||% if (x@family == "unsupervised") "proximity" else "error"
  fig <- .rf_figure(x, what, variable, times, cause, newdata, rows, groups, level, conf, ice, importance)
  .rf_show(fig, "base", title, subtitle, xlab, ylab, caption, hide, colors, linetypes, linewidth, ...)
  invisible(x)
}
S7::method(autoplot, SurvXForest) <- function(object, what = NULL, variable = NULL, times = NULL, cause = NULL, newdata = NULL,
                                              rows = NULL, groups = NULL, level = 0.95, conf = TRUE, ice = TRUE, importance = NULL,
                                              title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                                              caption = .sx_auto, hide = NULL, colors = NULL, linetypes = NULL, linewidth = 1.6, ...) {
  what <- what %||% if (object@family == "unsupervised") "proximity" else "error"
  fig <- .rf_figure(object, what, variable, times, cause, newdata, rows, groups, level, conf, ice, importance)
  .rf_show(fig, "gg", title, subtitle, xlab, ylab, caption, hide, colors, linetypes, linewidth)
}

# results: importance, minimal depth, partial dependence
.rf_plot_result <- function(figure) {
  force(figure)
  function(x, ..., title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, hide = NULL,
           colors = NULL, linetypes = NULL, linewidth = 1.6) {
    .rf_show(figure(x), "base", title, subtitle, xlab, ylab, caption, hide, colors, linetypes, linewidth, ...)
    invisible(x)
  }
}
.rf_autoplot_result <- function(figure) {
  force(figure)
  function(object, ..., title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, hide = NULL,
           colors = NULL, linetypes = NULL, linewidth = 1.6)
    .rf_show(figure(object), "gg", title, subtitle, xlab, ylab, caption, hide, colors, linetypes, linewidth)
}

#' @export
plot.SurvXImportance <- .rf_plot_result(function(x) .rf_fig_importance(x))
#' @export
plot.SurvXDepth <- .rf_plot_result(function(x) .rf_fig_depth(x))
#' @export
plot.SurvXPartial <- .rf_plot_result(function(x) .rf_fig_partial(x))
S7::method(autoplot, S7::new_S3_class("SurvXImportance")) <- .rf_autoplot_result(function(x) .rf_fig_importance(x))
S7::method(autoplot, S7::new_S3_class("SurvXDepth")) <- .rf_autoplot_result(function(x) .rf_fig_depth(x))
S7::method(autoplot, S7::new_S3_class("SurvXPartial")) <- .rf_autoplot_result(function(x) .rf_fig_partial(x))

#' @export
print.SurvXImportance <- function(x, ...) {
  info <- attr(x, "info")
  cat("Variable importance (", info$type, ")\n\n", sep = "")
  o <- x[order(x$outcome, -x$importance), , drop = FALSE]
  d <- data.frame(variable = o$variable, outcome = o$outcome, importance = .num(o$importance, 4L))
  if (!is.null(o$se)) { d$se <- .num(o$se, 4L); d$lower <- .num(o$lower, 4L); d$upper <- .num(o$upper, 4L) }
  print(d, row.names = FALSE)
  invisible(x)
}
#' @export
print.SurvXDepth <- function(x, ...) {
  cat("Minimal depth (threshold ", .num(attr(x, "threshold"), 2L), ")\n\n", sep = "")
  o <- x[order(x$depth), , drop = FALSE]
  print(data.frame(variable = o$variable, depth = .num(o$depth, 2L), selected = o$selected), row.names = FALSE)
  invisible(x)
}
