utils::globalVariables(".data")
# autoplot() of a RiskAssessment: the same six plots as plot(), drawn with ggplot2 (a suggested package). The method is registered
# for ggplot2's generic when ggplot2 is available (S7 external generic; S7::methods_register() in .onLoad).
.autoplot_generic <- S7::new_external_generic("ggplot2", "autoplot", "object")

.assess_gg_cols <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")

.assess_autoplot <- function(object, what = c("calibration", "brier", "auc", "roc", "risk", "decision"), time = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  what <- match.arg(what)
  gg <- function(nm) getExportedValue("ggplot2", nm)
  x <- object
  labs <- x@labels; M <- length(labs)
  cols <- stats::setNames(.assess_gg_cols[(seq_len(M) - 1L) %% 6L + 1L], labs)
  jt <- function() {
    j <- if (is.null(time)) length(x@times) else match(time, x@times)
    if (is.na(j)) stop("time must be one of: ", paste(format(x@times), collapse = ", "), call. = FALSE)
    j
  }
  theme <- gg("theme_minimal")(base_size = 12)
  caption <- function(txt) gg("labs")(caption = paste(strwrap(txt, 90), collapse = "
"))
  scale_c <- gg("scale_colour_manual")(values = cols, name = NULL)
  scale_f <- gg("scale_fill_manual")(values = cols, name = NULL)
  aes <- gg("aes")
  if (what == "decision") {
    if (is.null(x@decision)) stop("the decision curve was not computed (it needs one time): use measures = \"decision\"", call. = FALSE)
    tb <- x@decision$table
    tb$model <- factor(tb$model, levels = unique(tb$model))
    pal <- c(cols, "treat all" = "grey40", "treat none" = "grey70")
    return(gg("ggplot")(tb, aes(x = .data$threshold, y = .data$net_benefit, colour = .data$model)) + gg("geom_line")(linewidth = 0.8) +
             gg("scale_colour_manual")(values = pal[levels(tb$model)], name = NULL) + gg("labs")(x = "risk threshold", y = "net benefit", title = "Decision curve") + theme +
             caption("How to read: the higher curve is the better decision rule at that threshold; a curve below 'treat all' or 'treat none' should not be used."))
  }
  if (what == "calibration") {
    if (is.null(x@calibration)) stop("calibration was not computed", call. = FALSE)
    j <- jt()
    pts <- do.call(rbind, lapply(seq_len(M), function(k) { cc <- x@calibration[[k]][[j]]; data.frame(source = labs[k], predicted = cc$predicted, observed = cc$observed) }))
    sm <- do.call(rbind, lapply(seq_len(M), function(k) { s <- attr(x@calibration[[k]][[j]], "smooth"); if (is.null(s)) NULL else data.frame(source = labs[k], predicted = s$predicted, observed = s$observed) }))
    bd <- do.call(rbind, lapply(seq_len(M), function(k) { b <- attr(x@calibration[[k]][[j]], "band"); if (is.null(b)) NULL else data.frame(source = labs[k], b) }))
    lim <- c(0, max(c(pts$predicted, pts$observed, bd$upper), na.rm = TRUE))
    p <- gg("ggplot")() + gg("geom_abline")(slope = 1, intercept = 0, linetype = 2, colour = "grey50")
    if (!is.null(bd)) p <- p + gg("geom_ribbon")(data = bd, aes(x = .data$predicted, ymin = .data$lower, ymax = .data$upper, fill = .data$source), alpha = 0.18)
    if (!is.null(sm)) p <- p + gg("geom_line")(data = sm, aes(x = .data$predicted, y = .data$observed, colour = .data$source), linewidth = 0.9)
    p <- p + gg("geom_point")(data = pts, aes(x = .data$predicted, y = .data$observed, colour = .data$source), size = 2) +
      gg("coord_equal")(xlim = lim, ylim = lim) + scale_c + (if (!is.null(bd)) scale_f) + gg("labs")(x = "predicted risk", y = "observed risk", title = paste0("Calibration at time ", format(x@times[j]))) + theme +
      caption(paste0("How to read: points (risk groups) and lines (smooth curve) on the dashed diagonal mean the predicted risks match the observed ones; above it the risk is under-predicted, below it over-predicted. ",
                     if (!is.null(bd)) "The shaded band is the pointwise bootstrap interval of the smooth curve." else "No confidence band is drawn (calibration_band = 200 adds one)."))
    return(p)
  }
  if (what %in% c("brier", "auc")) {
    if (what == "brier" && !("brier" %in% x@measures)) stop("the Brier score was not computed", call. = FALSE)
    if (what == "auc" && !("auc" %in% x@measures)) stop("the AUC was not computed", call. = FALSE)
    tb <- x@table
    d <- data.frame(source = tb$source, time = tb$time, y = tb[[what]], lo = tb[[paste0(what, "_lower")]], hi = tb[[paste0(what, "_upper")]])
    p <- gg("ggplot")(d, aes(x = .data$time, y = .data$y, colour = .data$source)) +
      gg("geom_errorbar")(aes(ymin = .data$lo, ymax = .data$hi), width = 0, alpha = 0.6) + gg("geom_line")() + gg("geom_point")(size = 2)
    if (what == "brier") { i <- tb$source == labs[1L]; p <- p + gg("geom_line")(data = data.frame(time = tb$time[i], y = tb$brier_null[i]), aes(x = .data$time, y = .data$y), inherit.aes = FALSE, linetype = 2, colour = "grey50") }
    else p <- p + gg("geom_hline")(yintercept = 0.5, linetype = 2, colour = "grey50")
    return(p + scale_c + gg("labs")(x = "time", y = if (what == "brier") "Brier score" else "time-dependent AUC", title = if (what == "brier") "Brier score over time" else "Time-dependent AUC over time") + theme +
             caption(if (what == "brier") "How to read: lower is better; the dashed line is the model without covariates, a source above it predicts worse than no model. Vertical bars are the confidence intervals."
                     else "How to read: higher is better; the dashed line at 0.5 is no better than chance. Vertical bars are the confidence intervals."))
  }
  if (what == "roc") {
    if (is.null(x@roc)) stop("the ROC curve was not computed (measures = \"roc\", one time)", call. = FALSE)
    d <- do.call(rbind, lapply(seq_len(M), function(k) { r <- x@roc[[k]]; if (is.null(r)) NULL else data.frame(source = labs[k], fpr = .sx_ew("complement", r$specificity), tpr = r$sensitivity) }))
    return(gg("ggplot")(d, aes(x = .data$fpr, y = .data$tpr, colour = .data$source)) + gg("geom_abline")(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
             gg("geom_step")(linewidth = 0.9) + gg("coord_equal")(xlim = c(0, 1), ylim = c(0, 1)) + scale_c +
             gg("labs")(x = "1 - specificity", y = "sensitivity", title = paste0("ROC curve at time ", format(attr(x@roc, "time")))) + theme +
             caption("How to read: the closer a curve is to the top-left corner the better; the diagonal is chance. Cases have the event of interest by this time, controls everyone else, with censoring weights."))
  }
  if (is.null(x@risks)) stop("the predicted risks were not stored", call. = FALSE)
  j <- jt()
  d <- do.call(rbind, lapply(seq_len(M), function(k) data.frame(source = labs[k], risk = x@risks[[k]][, j])))
  d$source <- factor(d$source, levels = rev(labs))
  gg("ggplot")(d, aes(x = .data$risk, y = .data$source, fill = .data$source)) + gg("geom_boxplot")(alpha = 0.7, show.legend = FALSE) + scale_f +
    gg("labs")(x = paste0("predicted risk at time ", format(x@times[j])), y = NULL, title = "Distribution of the predicted risks") + theme +
    caption("How to read: boxes show the middle half of the predicted risks of each source. Narrow boxes close together mean the model hardly separates subjects.")
}

S7::method(.autoplot_generic, RiskAssessment) <- function(object, ...) .assess_autoplot_user(object, ...)
