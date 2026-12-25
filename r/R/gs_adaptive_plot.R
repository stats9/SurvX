# Figures of the interim and final analysis of adaptive designs (R8b stage S9, slice 6; project rule 15): conditional power against the second-stage
# size (plot() and autoplot() of SurvXAdaptiveAnalysis), and adaptive_plot() for the results of adaptive_inference() (p-value function with the exact
# bound and the median unbiased estimate) and of adaptive_logrank() (stage-wise hazard ratios with repeated intervals). Layout only: every number
# comes from the functions that made the objects (the p-value function calls adaptive_inference() on a grid).

# ---- conditional power against the second-stage size ----------------------------------------------------------------------
.aa_pal <- c("#009E73", "#D55E00", "#0072B2", "#CC79A7")

.aa_plot_spec <- function(x) {
  s <- x@settings; r <- x@result; tb <- r$table; d <- x@design@settings
  ev <- isTRUE(s$events)
  top <- max(c(tb$information2, tb$information2_reassessed, s$max2), na.rm = TRUE) * 1.35
  i2 <- .sx_seq(top / 80, top, 80L)
  sc <- unique(tb[, intersect(c("scenario", "theta", "hr"), names(tb)), drop = FALSE])
  lab <- vapply(seq_len(nrow(sc)), function(i) {
    v <- if (ev) paste0("HR = ", format(.sx_signif(sc$hr[i], 3L))) else paste0("effect = ", format(.sx_signif(sc$theta[i], 3L)))
    if (sc$scenario[i] == "estimate") paste0("Interim estimate (", v, ")") else paste0("Assumed effect (", v, ")")
  }, "")
  curves <- do.call(rbind, lapply(seq_len(nrow(sc)), function(i) {
    cpv <- .ad_condpower(rep(r$conditional_error, length(i2)), rep(sc$theta[i], length(i2)), i2)
    data.frame(x = if (ev) .gs_info_events(i2, s$q, 0L) else i2, y = cpv, series = lab[i], stringsAsFactors = FALSE)
  }))
  curves$series <- factor(curves$series, levels = lab)
  pts <- NULL
  if (!is.null(tb$information2) && nrow(tb)) {
    k <- match(paste(tb$scenario, tb$theta), paste(sc$scenario, sc$theta))
    pts <- data.frame(x = if (ev) tb$events2 else tb$information2, y = tb$conditional_power, series = factor(lab[k], levels = lab))
  }
  re <- NULL
  if (!is.null(tb$information2_reassessed)) {
    k <- match(paste(tb$scenario, tb$theta), paste(sc$scenario, sc$theta))
    re <- data.frame(x = if (ev) tb$events2_reassessed else tb$information2_reassessed, y = tb$conditional_power_reassessed, series = factor(lab[k], levels = lab))
  }
  list(curves = curves, pts = pts, re = re, cp = s$cp, labs = lab,
       title = "Conditional power of the second stage",
       sub = paste0("Chance that the combined test rejects, given the interim result (conditional error ", format(.sx_signif(r$conditional_error, 3L)),
                    "), for each assumed effect; ", .ad_label[[d$test]]),
       xlab = if (ev) "Events in the second stage" else "Information in the second stage",
       ylab = "Conditional power")
}

.aa_plot_impl <- function(x, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  if (x@result$decision != "continue") stop("the interim decision of this analysis is '", x@result$decision, "': the trial does not continue, so there is no second stage whose conditional power could be drawn", call. = FALSE)
  sp <- .aa_plot_spec(x)
  lb <- .sx_override(list(title = sp$title, sub = sp$sub, xlab = sp$xlab, ylab = sp$ylab), title, subtitle, xlab, ylab)
  n <- length(sp$labs); cols <- .aa_pal[(seq_len(n) - 1L) %% 4L + 1L]; lty <- 1L + (seq_len(n) - 1L) %% 4L; pch <- c(15L, 16L, 17L, 18L)[(seq_len(n) - 1L) %% 4L + 1L]
  leg <- c(sp$labs, if (!is.null(sp$pts)) "Planned second stage (filled)", if (!is.null(sp$re)) "Re-assessed size (open diamond)", if (!is.null(sp$cp)) "Target conditional power")
  op <- graphics::par(mar = c(.sx_foot_lines(ceiling(length(leg) / 2), 0.75), 5.4, 3.6 + .gs_top_extra(lb), 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
  .sx_canvas(list(...), sp$curves$x, sp$curves$y, type = "n", ylim = c(0, 1), xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, las = 1)
  .sx_mtext(lb$xlab, side = 1, line = 2.6)
  .gs_top(lb)
  if (!is.null(sp$cp)) .sx_abline(h = sp$cp, col = "grey40", lty = 3)
  for (i in seq_len(n)) {
    ci <- sp$curves[as.integer(sp$curves$series) == i, ]
    graphics::lines(ci$x, ci$y, lwd = 2, lty = lty[i], col = cols[i])
    if (!is.null(sp$pts)) { pi <- sp$pts[as.integer(sp$pts$series) == i, ]; graphics::points(pi$x, pi$y, pch = pch[i], cex = 1.3, col = cols[i]) }
    if (!is.null(sp$re)) { ri <- sp$re[as.integer(sp$re$series) == i, ]; graphics::points(ri$x, ri$y, pch = 5, cex = 1.5, lwd = 2, col = cols[i]) }
  }
  .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, ncol = 2, bty = "n", cex = 0.75, legend = leg,
                   col = c(cols, if (!is.null(sp$pts)) "grey30", if (!is.null(sp$re)) "grey30", if (!is.null(sp$cp)) "grey40"),
                   lty = c(lty, if (!is.null(sp$pts)) NA, if (!is.null(sp$re)) NA, if (!is.null(sp$cp)) 3),
                   pch = c(rep(NA, n), if (!is.null(sp$pts)) 16, if (!is.null(sp$re)) 5, if (!is.null(sp$cp)) NA), lwd = 2)
  invisible(x)
}

S7::method(plot, SurvXAdaptiveAnalysis) <- function(
    x,
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) .sx_plot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), function() .aa_plot_impl(x, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))


.aa_autoplot_impl <- function(object, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  if (object@result$decision != "continue") stop("the interim decision of this analysis is '", object@result$decision, "': the trial does not continue, so there is no second stage whose conditional power could be drawn", call. = FALSE)
  sp <- .aa_plot_spec(object)
  lb <- .sx_override(list(title = sp$title, sub = sp$sub, xlab = sp$xlab, ylab = sp$ylab), title, subtitle, xlab, ylab)
  n <- length(sp$labs); cols <- stats::setNames(.aa_pal[(seq_len(n) - 1L) %% 4L + 1L], sp$labs)
  lt <- stats::setNames(c("solid", "dashed", "dotdash", "twodash")[(seq_len(n) - 1L) %% 4L + 1L], sp$labs)
  sh <- stats::setNames(c(15L, 16L, 17L, 18L)[(seq_len(n) - 1L) %% 4L + 1L], sp$labs)
  g <- ggplot2::ggplot(sp$curves, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$series, linetype = .data$series))
  if (!is.null(sp$cp)) g <- g + ggplot2::geom_hline(yintercept = sp$cp, colour = "grey40", linetype = "dotted")
  g <- g + ggplot2::geom_line(linewidth = 0.9)
  if (!is.null(sp$pts)) g <- g + ggplot2::geom_point(data = sp$pts, ggplot2::aes(shape = .data$series), size = 2.8)
  if (!is.null(sp$re)) g <- g + ggplot2::geom_point(data = sp$re, shape = 5, size = 3.2, stroke = 1, show.legend = FALSE)
  g + ggplot2::scale_colour_manual(values = cols, name = NULL) + ggplot2::scale_linetype_manual(values = lt, name = NULL) +
    ggplot2::scale_shape_manual(values = sh, name = NULL) + ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title,
                  subtitle = if (is.null(lb$sub)) NULL else paste(strwrap(paste0(lb$sub, if (!is.null(sp$re)) ". Open diamonds: re-assessed second-stage size" else "", if (!is.null(sp$cp)) ". Dotted line: target" else ""), 75), collapse = "\n")) +
    ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = "top")
}

S7::method(autoplot, SurvXAdaptiveAnalysis) <- function(
    object,
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    ...) {
  .sx_check_args()
  .sx_autoplot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), g = .aa_autoplot_impl(object, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))
}


# ---- adaptive_plot(): results of adaptive_inference() and adaptive_logrank() --------------------------------------------------------
.ap_kind <- function(x) {
  if (!is.data.frame(x)) stop("'x' must be the result of adaptive_inference() (with estimates) or adaptive_logrank()", call. = FALSE)
  if (all(c("stage", "decision", "p_value", "p_repeated") %in% names(x))) return("pfunction")
  if (all(c("stage", "events", "lr", "z_combined", "hr", "hr_lower", "hr_upper") %in% names(x))) return("logrank")
  stop("'x' must be the result of adaptive_inference() (called with 'est1', 'se1', ...) or adaptive_logrank()", call. = FALSE)
}

.ap_spec <- function(x, kind, row) {
  if (kind == "logrank") {
    d <- data.frame(x = x$events, y = x$hr, lo = x$hr_lower, hi = x$hr_upper)
    ci <- !all(is.na(d$lo))
    return(list(d = d, ci = ci, xlab = "Cumulative events at the analysis", ylab = "Hazard ratio (log scale)",
                title = "Stage-wise hazard ratio of an adaptive survival trial",
                sub = paste0("Hazard ratio from the cumulative log-rank statistic; ", if (ci) "bars: repeated confidence intervals of the weighted combination (valid for any data-dependent second stage); " else "no critical values given, so no intervals; ",
                             "below 1 favours the experimental group")))
  }
  inp <- attr(x, "input")
  if (is.null(inp)) stop("the p-value function needs the estimates: call adaptive_inference() with 'est1', 'se1' (and 'est2', 'se2'), not with p-values", call. = FALSE)
  if (!is.numeric(row) || length(row) != 1L || row < 1 || row > nrow(x) || row != round(row)) stop("'row' must be one row number of 'x' (1 to ", nrow(x), ")", call. = FALSE)
  e1 <- inp$est1[row]; s1 <- inp$se1[row]; e2 <- inp$est2[row]; s2 <- inp$se2[row]
  last <- if (is.na(e2)) c(e1, s1) else c(e2, s2)
  lo <- x$lower_bound[row]; med <- x$estimate_median_unbiased[row]
  anchor <- c(0, lo, med, last[1]); anchor <- anchor[is.finite(anchor)]
  room <- .sx_ew("mul", last[2], 1.5); a <- .sx_ew("sub", min(anchor), room); b <- .sx_ew("add", max(anchor), room)
  ds <- inp$design@settings; dr <- inp$design@result
  a1 <- if (is.null(dr$alpha1)) 0 else dr$alpha1
  # The p-value function is the inverse of the exact lower bound: the bound at confidence 1 - gamma is the effect whose overall p-value is gamma
  # (W&B sec. 8.2.1, eq. (8.7)-(8.8)), so the curve is the set of points (bound(gamma), gamma); every number comes from the core routine of the bound.
  gam <- sort(unique(c(.sx_ew("exp", .sx_seq(.sx_ew("log", 1e-4), .sx_ew("log", 0.9999), 160L)), .sx_ew("complement", attr(x, "level")), 0.5)))
  L <- vapply(gam, function(g) .ad_bound(.ad_tests[[ds$test]], ds$alpha, a1, ds$futility, ds$weight, ds$grid, g, e1, s1, e2, s2)$exact, 0)
  ok <- is.finite(L) & L >= a & L <= b
  if (!any(ok)) stop("the p-value function cannot be drawn for this row: ", if (is.na(e2) && !is.finite(lo)) "the second stage is not yet analysed (give est2 and se2 to adaptive_inference(), or use a trial that stopped at the first stage)" else "the exact bound is not defined on the grid", call. = FALSE)
  pf <- list(x = L[ok], p_value = gam[ok])
  th <- pf$x
  lev <- attr(x, "level")
  list(d = data.frame(x = th, y = pf$p_value), g = .sx_ew("complement", lev), lo = lo, med = med, lev = lev,
       xlab = "Treatment effect (the scale of the estimates)", ylab = "Overall one-sided p-value for the effect",
       title = "Overall p-value as a function of the effect",
       sub = paste0("Stage-wise ordering of the combination test; the exact ", format(100 * lev, trim = TRUE), "% lower bound is where the curve crosses ",
                    format(.sx_signif(.sx_ew("complement", lev), 3L)), " and the median unbiased estimate where it crosses 0.5"))
}

#' Figures for the analysis of an adaptive trial
#'
#' @description
#' Draws the p-value function of \code{\link{adaptive_inference}} (with the exact lower confidence bound and the median unbiased estimate marked)
#' or the stage-wise hazard ratios of \code{\link{adaptive_logrank}} with the repeated confidence intervals.
#' (The conditional power of the second stage is drawn by \code{plot()} and \code{autoplot()} of the result of \code{\link{adaptive_analysis}}; the
#' rejection region and the conditional error function by those of \code{\link{adaptive_design}}.)
#'
#' \strong{Use it when} the results of the final analysis of an adaptive trial are to be shown, or when the confidence bound of
#' \code{adaptive_inference()} should be seen as the point where the p-value function meets the confidence level.
#' \strong{Use something else when} the trial was group-sequential without adaptation (\code{\link{monitor_plot}}), or the data frame comes
#' from another function (the message names the functions accepted).
#'
#' @param x the data frame returned by \code{adaptive_inference()} called with estimates and standard errors (\code{est1}, \code{se1}, ...), or by \code{adaptive_logrank()}.
#' @param engine \code{"base"} (default) or \code{"ggplot2"}; the ggplot2 engine returns an ordinary \code{ggplot} object that can be changed with \code{+}.
#' @param row for the p-value function: the row of \code{x} (one trial) to draw; default 1. No effect for hazard ratios.
#' @param title,subtitle,xlab,ylab texts of the figure: the default is the package text, a string replaces it, \code{NULL} removes it.
#' @param caption a note under the figure (a string; \code{NULL}, the default, for none).
#' @param legend,reference,interval,shade switch a layer of the figure off with \code{FALSE}: the legend, the reference lines, the error bars and the shaded ranges (a switch has no effect where the figure has no such layer).
#' @param ... further arguments of \code{plot()} (base engine only).
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return The base engine returns \code{x} invisibly; the ggplot2 engine returns a \code{ggplot} object.
#' @section Interpreting the result:
#' P-value function: the curve is the overall one-sided p-value of the combination test (second stage chosen after the interim data, stage-wise
#' ordering, Wassmer and Brannath 2016, sec. 8.1) for each hypothesised effect. It rises as the hypothesised effect grows. The square marks the exact lower
#' confidence bound, the effect at which the curve equals one minus the confidence level: effects below it are contradicted by the
#' data at that level. The diamond marks the median unbiased estimate, where the curve equals 0.5. The dotted vertical line is no effect: the trial rejects when the
#' curve is below the level at that line. Hazard ratios: each point is the hazard ratio implied by the cumulative log-rank statistic at the analysis;
#' the bars are the repeated intervals (valid at every analysis together, for any rule that sets the later stages from earlier data).
#' @section Assumptions and how to check them:
#' Those of \code{\link{adaptive_inference}} and \code{\link{adaptive_logrank}}: independent stage-wise statistics that are normal with known
#' standard errors, and combination weights fixed before the trial.
#' @section Messages and common problems:
#' \code{the p-value function needs the estimates}: \code{adaptive_inference()} was called with p-values. \code{'x' must be the result of ...}: another
#' data frame was given. \code{'row' must be one row number}: the row does not exist. The p-value function is not drawn for designs with more than two stages (stop with a message).
#' @section Works with:
#' \code{\link{adaptive_inference}}, \code{\link{adaptive_logrank}}, \code{\link{adaptive_design}}, \code{\link{adaptive_analysis}}, \code{\link{monitor_plot}}.
#' @section Validation:
#' The numbers drawn are those of the two functions; the figures were drawn in both engines for each kind of data frame and looked at
#' against the four criteria of project rule 15 (\code{r/tests/testthat/test-gs-adaptive.R}).
#' @references
#' \itemize{
#'   \item Wassmer and Brannath (2016), ch. 8 and 9. \code{sx_references("adaptive_plot")}.
#' }
#' @seealso \code{\link{adaptive_inference}}, \code{\link{adaptive_logrank}}, \code{\link{adaptive_analysis}}, \code{\link{monitor_plot}}
#' @examples
#' d <- adaptive_design("inverse_normal", alpha = 0.025, futility = 0.5)
#' r <- adaptive_inference(d, est1 = 0.3, se1 = 0.2, est2 = 0.4, se2 = 0.15)
#' adaptive_plot(r)
#' a <- adaptive_logrank(c(1.1, 2.4), c(60, 160), design = d)
#' adaptive_plot(a, subtitle = NULL)
#' @export
adaptive_plot <- function(x, engine = c("base", "ggplot2"), row = 1L, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = NULL, legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE, ...) {
  .sx_check_args()
  eng <- match.arg(engine)
  r <- .sx_plot_caption(if (eng == "base") caption else NULL, layers = list(legend = legend, reference = reference, interval = interval, shade = shade),
                        function() .adaptive_plot_impl(x, engine = engine, row = row, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))
  if (eng == "ggplot2") return(.sx_autoplot_caption(caption, r, layers = list(legend = legend, reference = reference, interval = interval, shade = shade)))
  invisible(r)
}

.adaptive_plot_impl <- function(x, engine = c("base", "ggplot2"), row = 1L, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  engine <- match.arg(engine)
  kind <- .ap_kind(x); sp <- .ap_spec(x, kind, row)
  lb <- .sx_override(list(title = sp$title, sub = sp$sub, xlab = sp$xlab, ylab = sp$ylab), title, subtitle, xlab, ylab)
  col <- c(eff = .gs_okabe[["eff"]], fut = .gs_okabe[["fut"]]); d <- sp$d
  if (engine == "ggplot2") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is needed for engine = \"ggplot2\"", call. = FALSE)
    subt <- if (is.null(lb$sub)) NULL else paste(strwrap(lb$sub, 75), collapse = "\n")
    if (kind == "logrank") {
      keys <- c("Hazard ratio", if (sp$ci) "Repeated interval", "No effect (HR = 1)")
      cols <- c(col[["fut"]], if (sp$ci) col[["eff"]], "grey40"); shp <- c(16, if (sp$ci) 32, 32); lty <- c("blank", if (sp$ci) "solid", "dotted")
      d$p <- factor(keys[1], levels = keys)
      p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x)) +
        ggplot2::geom_hline(data = data.frame(yintercept = 1, s = factor(keys[length(keys)], levels = keys)), ggplot2::aes(yintercept = .data$yintercept, colour = .data$s, linetype = .data$s))
      if (sp$ci) { d$s <- factor(keys[2], levels = keys); p <- p + ggplot2::geom_errorbar(data = d, ggplot2::aes(ymin = .data$lo, ymax = .data$hi, colour = .data$s, linetype = .data$s), width = 0.02 * diff(range(d$x)) + 1e-9, linewidth = 0.7) }
      p <- p + ggplot2::geom_point(data = d, ggplot2::aes(y = .data$y, colour = .data$p, shape = .data$p), size = 2.8) +
        ggplot2::scale_y_log10(breaks = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.25, 1.5, 2, 3, 5))
    } else {
      keys <- c("Overall p-value", paste0("Exact lower bound (p = ", format(.sx_signif(sp$g, 3L)), ")"), "Median unbiased estimate (p = 0.5)", "No effect")
      cols <- c(col[["eff"]], col[["fut"]], "#009E73", "grey40"); shp <- c(32, 15, 18, 32); lty <- c("solid", "blank", "blank", "dotted")
      d$s <- factor(keys[1], levels = keys)
      pts <- data.frame(x = c(sp$lo, sp$med), y = c(sp$g, 0.5), s = factor(keys[2:3], levels = keys))
      pts <- pts[is.finite(pts$x), ]
      p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
        ggplot2::geom_vline(data = data.frame(xintercept = 0, s = factor(keys[4], levels = keys)), ggplot2::aes(xintercept = .data$xintercept, colour = .data$s, linetype = .data$s)) +
        ggplot2::geom_line(ggplot2::aes(colour = .data$s, linetype = .data$s), linewidth = 0.9) +
        ggplot2::geom_point(data = pts, ggplot2::aes(colour = .data$s, shape = .data$s), size = 3.2) +
        ggplot2::scale_y_continuous(limits = c(0, 1))
    }
    return(p + ggplot2::scale_colour_manual(values = stats::setNames(cols, keys), limits = keys, name = NULL) +
             ggplot2::scale_shape_manual(values = stats::setNames(shp, keys), limits = keys, name = NULL) +
             ggplot2::scale_linetype_manual(values = stats::setNames(lty, keys), limits = keys, name = NULL) +
             ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = subt) + ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = "top"))
  }
  op <- graphics::par(mar = c(.sx_foot_lines(if (kind == "logrank") 1 else 2), 5.4, 3.6 + .gs_top_extra(lb), 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
  if (kind == "logrank") {
    yl <- range(c(d$y, d$lo, d$hi, 1), na.rm = TRUE); xl <- range(d$x) + c(-1, 1) * 0.06 * max(diff(range(d$x)), 1)
    .sx_canvas(list(...), d$x, d$y, type = "n", log = "y", xlim = xl, ylim = yl, xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, las = 1)
    .sx_mtext(lb$xlab, side = 1, line = 2.6); .gs_top(lb)
    .sx_abline(h = 1, col = "grey40", lty = 3)
    if (sp$ci) {
      cap <- 0.015 * diff(xl)
      .sx_segi(d$x, d$lo, d$x, d$hi, col = col[["eff"]], lwd = 2)
      .sx_segi(d$x - cap, d$lo, d$x + cap, d$lo, col = col[["eff"]], lwd = 2); graphics::segments(d$x - cap, d$hi, d$x + cap, d$hi, col = col[["eff"]], lwd = 2)
    }
    graphics::points(d$x, d$y, pch = 16, cex = 1.3, col = col[["fut"]])
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8,
                     legend = c("Hazard ratio", if (sp$ci) "Repeated interval", "No effect (HR = 1)"), col = c(col[["fut"]], if (sp$ci) col[["eff"]], "grey40"),
                     pch = c(16, if (sp$ci) NA, NA), lty = c(NA, if (sp$ci) 1, 3), lwd = c(NA, if (sp$ci) 2, 1))
  } else {
    .sx_canvas(list(...), d$x, d$y, type = "n", ylim = c(0, 1), xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, las = 1)
    .sx_mtext(lb$xlab, side = 1, line = 2.6); .gs_top(lb)
    .sx_abline(v = 0, col = "grey40", lty = 3)
    graphics::lines(d$x, d$y, lwd = 2, col = col[["eff"]])
    if (is.finite(sp$lo)) graphics::points(sp$lo, sp$g, pch = 15, cex = 1.6, col = col[["fut"]])
    if (is.finite(sp$med)) graphics::points(sp$med, 0.5, pch = 18, cex = 1.9, col = "#009E73")
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, ncol = 2, bty = "n", cex = 0.8,
                     legend = c("Overall p-value", paste0("Exact lower bound (p = ", format(.sx_signif(sp$g, 3L)), ")"), "Median unbiased estimate (p = 0.5)", "No effect"),
                     col = c(col[["eff"]], col[["fut"]], "#009E73", "grey40"), pch = c(NA, 15, 18, NA), lty = c(1, NA, NA, 3), lwd = c(2, NA, NA, 1))
  }
  invisible(x)
}

