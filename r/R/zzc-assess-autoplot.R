utils::globalVariables(".data")
# autoplot() of a RiskAssessment: the same six plots as plot(), drawn with ggplot2 (a suggested package). The method is registered
# for ggplot2's generic when ggplot2 is available (S7 external generic; S7::methods_register() in .onLoad).
.autoplot_generic <- S7::new_external_generic("ggplot2", "autoplot", "object")

.assess_gg_cols <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")

.assess_autoplot <- function(object, what = c("calibration", "brier", "auc", "roc", "risk", "decision"), time = NULL, lty = NULL, reference = TRUE, interval = TRUE, band = TRUE, points = TRUE, smooth = TRUE, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  what <- match.arg(what)
  gg <- function(nm) getExportedValue("ggplot2", nm)
  x <- object
  labs <- x@labels; M <- length(labs)
  cols <- stats::setNames(.assess_gg_cols[(seq_len(M) - 1L) %% 6L + 1L], labs)
  plain <- !is.null(x@outcome)
  if (plain && !is.null(time)) stop("a binary outcome has no time: leave time = out", call. = FALSE)
  if (!is.null(time) && (!is.numeric(time) || length(time) != 1L || is.na(time))) stop("time must be one of: ", paste(format(x@times), collapse = ", "), call. = FALSE)
  jt <- function() {
    j <- if (is.null(time)) length(x@times) else match(time, x@times)
    if (is.na(j)) stop("time must be one of: ", paste(format(x@times), collapse = ", "), call. = FALSE)
    j
  }
  theme <- gg("theme_minimal")(base_size = 12) + gg("theme")(plot.caption.position = "plot")  # the note has the width of the figure, not of a square panel
  caption <- function(w, j = NULL) gg("labs")(caption = paste(strwrap(.assess_how(x, w, j, reference, interval, band, points, smooth), 80), collapse = "\n"))
  scale_c <- gg("scale_colour_manual")(values = cols, name = NULL)
  scale_f <- gg("scale_fill_manual")(values = cols, name = NULL)
  aes <- gg("aes")
  # colour, line type and symbol are the source, as in plot(); one legend for the three
  scale_c <- list(scale_c, gg("scale_linetype_manual")(values = stats::setNames(.sx_lty(M, lty, skip = if (reference) 2L, ncol = 6L), labs), name = NULL))
  scale_p <- gg("scale_shape_manual")(values = stats::setNames(rep_len(c(19L, 17L, 15L, 18L, 1L, 2L), M), labs), name = NULL)
  if (what == "calibration") {
    if (is.null(x@calibration)) stop("calibration was not computed", call. = FALSE)
    if (!points && !smooth) stop("points = FALSE and smooth = FALSE leave nothing to draw in the calibration figure", call. = FALSE)
    j <- jt()
    pts <- do.call(rbind, lapply(seq_len(M), function(k) { cc <- x@calibration[[k]][[j]]; data.frame(source = labs[k], predicted = cc$predicted, observed = cc$observed) }))
    sm <- do.call(rbind, lapply(seq_len(M), function(k) { s <- attr(x@calibration[[k]][[j]], "smooth"); if (is.null(s)) NULL else data.frame(source = labs[k], predicted = s$predicted, observed = s$observed) }))
    bd <- do.call(rbind, lapply(seq_len(M), function(k) { b <- attr(x@calibration[[k]][[j]], "band"); if (is.null(b)) NULL else data.frame(source = labs[k], b) }))
    lim <- c(0, max(c(pts$predicted, pts$observed, bd$upper), na.rm = TRUE))
    p <- gg("ggplot")() + gg("geom_abline")(slope = 1, intercept = 0, linetype = 2, colour = "grey50")
    if (smooth && band && !is.null(bd)) p <- p + gg("geom_ribbon")(data = bd, aes(x = .data$predicted, ymin = .data$lower, ymax = .data$upper, fill = .data$source), alpha = 0.18)
    if (smooth && !is.null(sm)) p <- p + gg("geom_line")(data = sm, aes(x = .data$predicted, y = .data$observed, colour = .data$source, linetype = .data$source), linewidth = 0.9)
    if (points) p <- p + gg("geom_point")(data = pts, aes(x = .data$predicted, y = .data$observed, colour = .data$source, shape = .data$source), size = 2) + scale_p
    p <- p + gg("coord_equal")(xlim = lim, ylim = lim) + (if (smooth && !is.null(sm)) scale_c else scale_c[[1L]]) + (if (!is.null(bd)) scale_f) + gg("labs")(x = if (plain) "predicted probability" else "predicted risk", y = if (plain) "observed proportion" else "observed risk", title = if (plain) "Calibration" else paste0("Calibration at time ", format(x@times[j]))) + theme +
      caption("calibration", j)
    return(p)
  }
  if (what %in% c("brier", "auc")) {
    if (what == "brier" && !("brier" %in% x@measures)) stop("the Brier score was not computed", call. = FALSE)
    if (what == "auc" && !("auc" %in% x@measures)) stop("the AUC was not computed", call. = FALSE)
    tb <- x@table
    if (plain) {
      d <- data.frame(source = factor(tb$source, levels = rev(labs)), y = tb[[what]], lo = tb[[paste0(what, "_lower")]], hi = tb[[paste0(what, "_upper")]])
      p <- gg("ggplot")(d, aes(x = .data$y, y = .data$source, colour = .data$source)) + gg("geom_errorbar")(aes(xmin = .data$lo, xmax = .data$hi), width = 0, linewidth = 0.9, orientation = "y", show.legend = FALSE) +
        gg("geom_point")(aes(shape = .data$source), size = 3, show.legend = FALSE) + scale_p + scale_c[[1L]]
      if (reference) p <- p + gg("geom_vline")(xintercept = if (what == "brier") tb$brier_null[1L] else 0.5, linetype = 2, colour = "grey50")
      return(p + gg("labs")(x = if (what == "brier") "Brier score" else "AUC", y = NULL, title = if (what == "brier") "Brier score" else "Area under the ROC curve") + theme + caption(what))
    }
    d <- data.frame(source = tb$source, time = tb$time, y = tb[[what]], lo = tb[[paste0(what, "_lower")]], hi = tb[[paste0(what, "_upper")]])
    p <- gg("ggplot")(d, aes(x = .data$time, y = .data$y, colour = .data$source)) +
      gg("geom_errorbar")(aes(ymin = .data$lo, ymax = .data$hi), width = 0, alpha = 0.6) + gg("geom_line")(aes(linetype = .data$source)) + gg("geom_point")(aes(shape = .data$source), size = 2) + scale_p
    if (reference && what == "brier") { i <- tb$source == labs[1L]; p <- p + if (sum(i) == 1L) gg("geom_hline")(yintercept = tb$brier_null[i], linetype = 2, colour = "grey50") else gg("geom_line")(data = data.frame(time = tb$time[i], y = tb$brier_null[i]), aes(x = .data$time, y = .data$y), inherit.aes = FALSE, linetype = 2, colour = "grey50") }
    else if (reference) p <- p + gg("geom_hline")(yintercept = 0.5, linetype = 2, colour = "grey50")
    return(p + scale_c + gg("labs")(x = "time", y = if (what == "brier") "Brier score" else "time-dependent AUC", title = if (what == "brier") "Brier score over time" else "Time-dependent AUC over time") + theme +
             caption(what))
  }
  if (what == "roc") {
    if (is.null(x@roc)) stop("the ROC curve was not computed (measures = \"roc\", one time)", call. = FALSE)
    d <- do.call(rbind, lapply(seq_len(M), function(k) { r <- x@roc[[k]]; if (is.null(r)) NULL else data.frame(source = labs[k], fpr = .sx_ew("complement", r$specificity), tpr = r$sensitivity) }))
    return(gg("ggplot")(d, aes(x = .data$fpr, y = .data$tpr, colour = .data$source, linetype = .data$source)) + gg("geom_abline")(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
             gg("geom_path")(linewidth = 0.9) + gg("coord_equal")(xlim = c(0, 1), ylim = c(0, 1)) + scale_c +
             gg("labs")(x = "1 - specificity", y = "sensitivity", title = if (plain) "ROC curve" else paste0("ROC curve at time ", format(attr(x@roc, "time")))) + theme +
             caption("roc"))
  }
  if (is.null(x@risks)) stop("the predicted risks were not stored", call. = FALSE)
  j <- jt()
  d <- do.call(rbind, lapply(seq_len(M), function(k) data.frame(source = labs[k], risk = x@risks[[k]][, j])))
  d$source <- factor(d$source, levels = rev(labs))
  gg("ggplot")(d, aes(x = .data$risk, y = .data$source, fill = .data$source)) + gg("geom_boxplot")(alpha = 0.7, show.legend = FALSE) + scale_f +
    gg("labs")(x = if (plain) "predicted probability" else paste0("predicted risk at time ", format(x@times[j])), y = NULL, title = if (plain) "Distribution of the predicted probabilities" else "Distribution of the predicted risks") + theme +
    caption("risk")
}

S7::method(.autoplot_generic, RiskAssessment) <- function(object, ...) .assess_autoplot_user(object, ...)
