# Figures of the analysis of a running group-sequential trial (R8b stage S8; project rule 15): repeated confidence intervals of gs_rci()
# and curtailment boundaries of curtail_bounds(). Layout only: every number comes from the functions that made the data frame.

.gmp_kind <- function(x) {
  if (!is.data.frame(x)) stop("'x' must be the result of gs_rci(), curtail_bounds(), gs_derived() or cond_power()", call. = FALSE)
  if (all(c("hr_lower", "hr_upper", "hr_mle", "critical_value") %in% names(x))) return("rci")
  if (all(c("decision", "hr_lower_1", "hr_upper_1", "hr_lower_2", "hr_upper_2") %in% names(x)) && !is.null(attr(x, "hr_reference"))) return("derived")
  if (all(c("events", "information", "z", "hr_estimate") %in% names(x)) && any(c("power_null", "power") %in% names(x))) return("cond")
  if (all(c("z_reject", "events") %in% names(x)) && !is.null(attr(x, "events_final"))) return("curtail")
  stop("'x' must be the result of gs_rci(), curtail_bounds(), gs_derived() or cond_power()", call. = FALSE)
}

.gmp_spec <- function(x, kind) {
  if (kind == "rci") {
    lev <- attr(x, "level"); lev <- if (is.null(lev)) 0.95 else lev
    pct <- format(100 * lev, trim = TRUE)
    d <- data.frame(x = x$events, y = x$hr_mle, lo = x$hr_lower, hi = x$hr_upper)
    return(list(d = d, xlab = "Events at the analysis", ylab = "Hazard ratio (log scale)",
                title = "Repeated confidence intervals", log = TRUE,
                sub = paste0(pct, "% repeated confidence intervals for the hazard ratio, valid at all analyses together (group-sequential parent test); below 1 favours the experimental group"),
                series = c(pt = "Estimate", ci = paste0(pct, "% repeated interval"), ref = "No effect (HR = 1)")))
  }
  if (kind == "derived") {
    tp <- attr(x, "type"); lv <- attr(x, "levels"); pr <- attr(x, "procedure"); st <- attr(x, "stopped_at")
    pc <- function(l) paste0(format(100 * l, trim = TRUE), "%")
    two <- !is.na(lv[2]) && any(abs(x$hr_lower_1 - x$hr_lower_2) > 1e-12 | abs(x$hr_upper_1 - x$hr_upper_2) > 1e-12)
    d <- data.frame(x = x$events, y = x$hr_mle, lo1 = x$hr_lower_1, hi1 = x$hr_upper_1, lo2 = x$hr_lower_2, hi2 = x$hr_upper_2)
    what <- c(one_sided = "One-sided derived test", two_sided = "Two-sided derived test", equivalence = "Equivalence derived test")[[tp]]
    dec <- attr(x, "decision")
    ref <- attr(x, "hr_reference")
    return(list(d = d, two = two, ref = ref, xlab = "Events at the analysis", ylab = "Hazard ratio (log scale)",
                title = what,
                sub = paste0(pc(lv[1]), if (two) paste0(" and ", pc(lv[2])), " repeated interval", if (two) "s", " for the hazard ratio; dotted lines mark the hazard ratios the rule compares with. ",
                             if (identical(dec, "continue")) "No decision yet." else paste0("Decision: ", dec, " at analysis ", st, ".")),
                log = TRUE,
                series = c(pt = "Estimate", ci = paste0(pc(lv[1]), " interval"), ci2 = if (two) paste0(pc(lv[2]), " interval"), ref = "Reference hazard ratios")))
  }
  if (kind == "cond") {
    cols <- c(power_null = "If there is no effect (HR = 1)", power_alternative = "If the planned effect holds", power_estimate = "If the current trend continues",
              power = "Predictive power (flat prior)")
    have <- intersect(names(cols), names(x))
    rows <- do.call(rbind, lapply(have, function(nm) data.frame(x = x$events, y = x[[nm]], kind = cols[[nm]])))
    return(list(d = rows, keys = unname(cols[have]), xlab = "Events at the interim analysis", ylab = "Probability that the final test rejects",
                title = if (identical(have, "power")) "Predictive power at the interim analysis" else "Conditional power at the interim analysis", log = FALSE,
                sub = paste0("Chance, given the data so far, that the planned final test is significant, ",
                             if (identical(have, "power")) "averaged over the effects that the data support" else "under each assumption about the true effect")))
  }
  tp <- attr(x, "type"); sides <- attr(x, "sides")
  rows <- data.frame(x = x$events, y = x$z_reject, kind = "Stop for efficacy: reject if above")
  if ("z_accept" %in% names(x)) rows <- rbind(rows, data.frame(x = x$events, y = x$z_accept, kind = "Stop for futility: accept if below"))
  list(d = rows, xlab = "Events at the interim analysis", ylab = "Interim log-rank Z",
       title = "Stochastic curtailment boundaries", log = FALSE,
       sub = paste0(if (identical(tp, "predictive")) "Predictive" else "Conditional", "-power curtailment of the fixed-sample test at ",
                    format(attr(x, "events_final"), digits = 4), " events at the end (", sides, "-sided); positive Z favours the experimental group"),
       series = c(up = "Stop for efficacy: reject if above", lo = "Stop for futility: accept if below", ref = "Z = 0 (no difference)"))
}

#' Figures for the analysis of a running group-sequential trial
#'
#' Draws the repeated confidence intervals of \code{\link{gs_rci}} or the intervals and reference hazard ratios of the derived tests of
#' \code{\link{gs_derived}} against the number of events, or the stochastic curtailment
#' boundaries of \code{\link{curtail_bounds}} against the number of events, in base graphics or in \pkg{ggplot2}.
#'
#' \strong{Use it when} one wants to show, at the interim analyses of a trial, how the repeated intervals narrow around the hazard
#' ratio, or at which interim statistics the conditional (or predictive) power of the final test falls below \code{1 - gamma} or
#' rises above \code{gamma}.
#'
#' \strong{Use something else when} the figure is of the boundaries of the design (\code{plot} of \code{\link{gs_design}}), of the
#' power against the sample size (\code{plot} of \code{\link{power_surv}}), or of the survival curves (\code{\link{cif_plot}}).
#'
#' @details Both engines draw the same figure. The repeated-interval figure shows, for each analysis, the estimate (point) and the
#' repeated interval (vertical segment with end caps) for the hazard ratio on a logarithmic axis with the no-effect line at 1. The
#' curtailment figure shows the upper boundary (solid line, filled squares) and, when present, the lower boundary (dashed line, open
#' circles); lines differ by type and symbol as well as colour, so the figure survives grey-scale printing and colour-blind readers
#' (palette of Okabe and Ito). The text arguments follow project rule 15: the default is the package text, a string replaces it,
#' \code{NULL} removes it; with \code{engine = "ggplot2"} the returned \code{ggplot} object can be changed with \code{+}.
#'
#' @param x the result of \code{\link{gs_rci}}, \code{\link{curtail_bounds}}, \code{\link{gs_derived}} or \code{\link{cond_power}}.
#' @param engine \code{"base"} (default) draws on the current device and returns \code{x} invisibly; \code{"ggplot2"} returns a
#'   \code{ggplot} object (needs \pkg{ggplot2}).
#' @param title,subtitle,xlab,ylab texts of the figure: omitted for the package text, a string to replace it, \code{NULL} to remove it.
#' @param caption a note under the figure (a string; \code{NULL}, the default, for none).
#' @param legend,reference,interval,shade switch a layer of the figure off with \code{FALSE}: the legend, the reference lines, the error bars and the shaded ranges (a switch has no effect where the figure has no such layer).
#' @param ... further graphical arguments of \code{plot()} (base engine only).
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return \code{x} invisibly (base engine) or a \code{ggplot} object.
#' @section Interpreting the result:
#' Conditional power (result of \code{\link{cond_power}}): each line is the probability that the planned final test is significant given the
#' data so far, under one assumption about the true effect (no effect, the planned effect, the current trend, or averaged over the
#' uncertainty for the predictive power). A line near 1 under \dQuote{no effect} supports stopping for efficacy; near 0 under \dQuote{the planned
#' effect} supports stopping for futility. Derived tests: the figure of \code{\link{gs_derived}} adds dotted lines at the hazard ratios the rule compares the interval with (1 and the
#' alternative for the one-sided test; the alternative, 1 and its reciprocal for the two-sided test; the two margins for equivalence). The
#' subtitle states the decision and the analysis at which the rule stopped; analyses after that are shown for information. When two levels are
#' used, the second interval is dashed and drawn beside the first. Repeated intervals: an interval that excludes 1 means that the parent group-sequential test would have stopped for efficacy at that
#' analysis; an interval that does not exclude 1 is compatible with no effect. Intervals shorten as events accumulate. Curtailment
#' boundaries: an interim statistic above the upper boundary at that number of events means that the chance of a significant final
#' result, given the data so far, exceeds \code{gamma}; below the lower boundary (when drawn) it falls under \code{1 - gamma} for the assumed
#' effect. The boundaries are advisory: the trial stops by the rule of its design, not by these lines.
#' @section Assumptions and how to check them:
#' Those of the function that produced the data (\code{\link{gs_rci}}, \code{\link{curtail_bounds}}).
#' @section Messages and common problems:
#' \code{'x' must be the result of gs_rci(), curtail_bounds(), gs_derived() or cond_power()}: another object was given. \code{ggplot2 is needed}: install
#' \pkg{ggplot2} or use \code{engine = "base"}.
#' @section Works with:
#' \code{\link{gs_rci}}, \code{\link{gs_derived}}, \code{\link{curtail_bounds}}; the figures of a design are \code{plot()} and \code{autoplot()} of
#' \code{\link{gs_design}}.
#' @section Validation:
#' The figures use only the numbers of the data frame given; both engines were drawn for every kind (one- and two-sided designs,
#' conditional and predictive curtailment, with and without a lower boundary) and read against the four criteria of project rule 15
#' (\code{r/tests/testthat/test-gs-monitor.R}).
#' @references
#' \itemize{
#'   \item Jennison and Turnbull (2025), ch. 10 and 11. \code{sx_references("monitor_plot")}.
#' }
#' @seealso \code{\link{gs_rci}}, \code{\link{curtail_bounds}}, \code{\link{gs_design}}
#' @examples
#' d <- gs_design(hr = 0.7, power = 0.9, alpha = 0.05, sides = 2, k = 3)
#' r <- gs_rci(d, z = c(0.8, 1.9, 2.4))
#' monitor_plot(r)
#' cb <- curtail_bounds(events = c(66, 131, 197), events_final = 263, alpha = 0.05, sides = 1,
#'   hr = 0.7)
#' monitor_plot(cb, subtitle = NULL)
#' @export
monitor_plot <- function(x, engine = c("base", "ggplot2"), title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = NULL, legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE, ...) {
  .sx_check_args()
  eng <- match.arg(engine)
  r <- .sx_plot_caption(if (eng == "base") caption else NULL, layers = list(legend = legend, reference = reference, interval = interval, shade = shade),
                        function() .monitor_plot_impl(x, engine = engine, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, ...))
  if (eng == "ggplot2") return(.sx_autoplot_caption(caption, r, layers = list(legend = legend, reference = reference, interval = interval, shade = shade)))
  invisible(r)
}

.monitor_plot_impl <- function(x, engine = c("base", "ggplot2"), title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, ...) {
  engine <- match.arg(engine)
  kind <- .gmp_kind(x); sp <- .gmp_spec(x, kind)
  lb <- .sx_override(list(title = sp$title, sub = sp$sub, xlab = sp$xlab, ylab = sp$ylab), title, subtitle, xlab, ylab)
  col <- c(eff = .gs_okabe[["eff"]], fut = .gs_okabe[["fut"]])
  d <- sp$d
  if (engine == "ggplot2") {
    if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is needed for engine = \"ggplot2\"", call. = FALSE)
    subt <- if (is.null(lb$sub)) NULL else paste(strwrap(lb$sub, 75), collapse = "\n")
    nm <- if (kind == "cond") NULL else sp$series
    if (kind == "cond") {
      keys <- sp$keys; d$k <- factor(d$kind, levels = keys)
      cols <- c("#009E73", "#D55E00", "#0072B2", "#CC79A7")[seq_along(keys)]; shp <- c(15, 16, 17, 18)[seq_along(keys)]; lty <- c("solid", "dashed", "dotdash", "twodash")[seq_along(keys)]
      p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
        ggplot2::geom_line(ggplot2::aes(colour = .data$k, linetype = .data$k), linewidth = 0.9) +
        ggplot2::geom_point(ggplot2::aes(colour = .data$k, shape = .data$k), size = 2.6) +
        ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2))
    } else if (kind == "derived") {
      keys <- c(nm[["pt"]], nm[["ci"]], if (sp$two) nm[["ci2"]], nm[["ref"]])
      cols <- c(col[["fut"]], col[["eff"]], if (sp$two) "#0072B2", "grey40")
      shp <- c(16, 32, if (sp$two) 32, 32); lty <- c("blank", "solid", if (sp$two) "dashed", "dotted")
      w <- 0.02 * diff(range(d$x)) + 1e-9; off <- if (sp$two) 0.012 * diff(range(d$x)) + 1e-9 else 0
      d$s1 <- factor(nm[["ci"]], levels = keys); d$p <- factor(nm[["pt"]], levels = keys); d$x1 <- d$x - off; d$x2 <- d$x + off
      ref <- data.frame(yintercept = sp$ref, s = factor(nm[["ref"]], levels = keys))
      p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x)) +
        ggplot2::geom_hline(data = ref, ggplot2::aes(yintercept = .data$yintercept, colour = .data$s, linetype = .data$s)) +
        ggplot2::geom_errorbar(ggplot2::aes(x = .data$x1, ymin = .data$lo1, ymax = .data$hi1, colour = .data$s1, linetype = .data$s1), width = w, linewidth = 0.7) +
        ggplot2::geom_point(ggplot2::aes(y = .data$y, colour = .data$p, shape = .data$p), size = 2.8) +
        ggplot2::scale_y_log10(breaks = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.25, 1.5, 2, 3, 5))
      if (sp$two) {
        d$s2 <- factor(nm[["ci2"]], levels = keys)
        p <- p + ggplot2::geom_errorbar(data = d, ggplot2::aes(x = .data$x2, ymin = .data$lo2, ymax = .data$hi2, colour = .data$s2, linetype = .data$s2), width = w, linewidth = 0.7)
      }
    } else if (kind == "rci") {
      keys <- c(nm[["pt"]], nm[["ci"]], nm[["ref"]])
      cols <- c(col[["fut"]], col[["eff"]], "grey40"); shp <- c(16, 32, 32); lty <- c("blank", "solid", "dotted")
      d$s <- factor(nm[["ci"]], levels = keys); d$p <- factor(nm[["pt"]], levels = keys)
      ref <- data.frame(yintercept = 1, s = factor(nm[["ref"]], levels = keys))
      p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x)) +
        ggplot2::geom_hline(data = ref, ggplot2::aes(yintercept = .data$yintercept, colour = .data$s, linetype = .data$s)) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi, colour = .data$s, linetype = .data$s), width = 0.02 * diff(range(d$x)) + 1e-9, linewidth = 0.7) +
        ggplot2::geom_point(ggplot2::aes(y = .data$y, colour = .data$p, shape = .data$p), size = 2.8) +
        ggplot2::scale_y_log10(breaks = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.25, 1.5, 2, 3, 5))
    } else {
      keys <- c(nm[["up"]], nm[["lo"]], nm[["ref"]])
      cols <- c(col[["eff"]], col[["fut"]], "grey40"); shp <- c(15, 1, 32); lty <- c("solid", "dashed", "dotted")
      d$k <- factor(d$kind, levels = keys)
      ref <- data.frame(yintercept = 0, s = factor(nm[["ref"]], levels = keys))
      p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y)) +
        ggplot2::geom_hline(data = ref, ggplot2::aes(yintercept = .data$yintercept, colour = .data$s, linetype = .data$s), inherit.aes = FALSE) +
        ggplot2::geom_line(ggplot2::aes(colour = .data$k, linetype = .data$k), linewidth = 0.9) +
        ggplot2::geom_point(ggplot2::aes(colour = .data$k, shape = .data$k), size = 2.6)
    }
    p <- p + ggplot2::scale_colour_manual(values = stats::setNames(cols, keys), limits = keys, name = NULL) +
      ggplot2::scale_shape_manual(values = stats::setNames(shp, keys), limits = keys, name = NULL) +
      ggplot2::scale_linetype_manual(values = stats::setNames(lty, keys), limits = keys, name = NULL)
    return(p + ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = subt) +
             ggplot2::theme_classic(base_size = 11) + ggplot2::theme(legend.position = "top"))
  }
  op <- graphics::par(mar = c(.sx_foot_lines(if (kind == "cond") ceiling(length(sp$keys) / 2) else 1), 5.4, 3.6 + .gs_top_extra(lb), 1), mgp = c(3.6, 0.8, 0)); on.exit(graphics::par(op))
  if (kind == "cond") {
    keys <- sp$keys; cols <- c("#009E73", "#D55E00", "#0072B2", "#CC79A7")[seq_along(keys)]; pch <- c(15, 16, 17, 18)[seq_along(keys)]; lty <- 1 + (seq_along(keys) - 1) %% 4
    xl <- range(d$x) + c(-1, 1) * 0.05 * max(diff(range(d$x)), 1)
    .sx_canvas(list(...), d$x, d$y, type = "n", xlim = xl, ylim = c(0, 1), xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, las = 1)
    .sx_mtext(lb$xlab, side = 1, line = 2.6)
    .gs_top(lb)
    for (i in seq_along(keys)) { di <- d[d$kind == keys[i], ]; graphics::lines(di$x, di$y, type = "o", pch = pch[i], lty = lty[i], lwd = 2, col = cols[i]) }
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, ncol = 2, bty = "n", cex = 0.8, legend = keys, col = cols, pch = pch, lty = lty, lwd = 2)
  } else if (kind == "derived") {
    yl <- range(c(d$lo1, d$hi1, d$lo2, d$hi2, sp$ref)); xl <- range(d$x) + c(-1, 1) * 0.06 * max(diff(range(d$x)), 1)
    .sx_canvas(list(...), d$x, d$y, type = "n", log = "y", xlim = xl, ylim = yl, xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, las = 1)
    .sx_mtext(lb$xlab, side = 1, line = 2.6)
    .gs_top(lb)
    .sx_abline(h = sp$ref, col = "grey40", lty = 3)
    cap <- 0.012 * diff(xl); off <- if (sp$two) 0.015 * diff(xl) else 0
    c2 <- "#0072B2"
    .sx_segi(d$x - off, d$lo1, d$x - off, d$hi1, col = col[["eff"]], lwd = 2)
    .sx_segi(d$x - off - cap, d$lo1, d$x - off + cap, d$lo1, col = col[["eff"]], lwd = 2)
    .sx_segi(d$x - off - cap, d$hi1, d$x - off + cap, d$hi1, col = col[["eff"]], lwd = 2)
    if (sp$two) {
      .sx_segi(d$x + off, d$lo2, d$x + off, d$hi2, col = c2, lwd = 2, lty = 2)
      .sx_segi(d$x + off - cap, d$lo2, d$x + off + cap, d$lo2, col = c2, lwd = 2)
      .sx_segi(d$x + off - cap, d$hi2, d$x + off + cap, d$hi2, col = c2, lwd = 2)
    }
    graphics::points(d$x, d$y, pch = 16, cex = 1.3, col = col[["fut"]])
    leg <- unname(sp$series[!vapply(sp$series, is.null, NA)]); ln <- length(leg)
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8, legend = leg,
                     col = c(col[["fut"]], col[["eff"]], if (sp$two) c2, "grey40"), pch = c(16, NA, if (sp$two) NA, NA),
                     lty = c(NA, 1, if (sp$two) 2, 3), lwd = c(NA, 2, if (sp$two) 2, 1))
  } else if (kind == "rci") {
    yl <- range(c(d$lo, d$hi, 1)); xl <- range(d$x) + c(-1, 1) * 0.05 * max(diff(range(d$x)), 1)
    .sx_canvas(list(...), d$x, d$y, type = "n", log = "y", xlim = xl, ylim = yl, xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, las = 1)
    .sx_mtext(lb$xlab, side = 1, line = 2.6)
    .gs_top(lb)
    .sx_abline(h = 1, col = "grey40", lty = 3)
    cap <- 0.015 * diff(xl)
    .sx_segi(d$x, d$lo, d$x, d$hi, col = col[["eff"]], lwd = 2)
    .sx_segi(d$x - cap, d$lo, d$x + cap, d$lo, col = col[["eff"]], lwd = 2)
    .sx_segi(d$x - cap, d$hi, d$x + cap, d$hi, col = col[["eff"]], lwd = 2)
    graphics::points(d$x, d$y, pch = 16, cex = 1.3, col = col[["fut"]])
    leg <- c(sp$series[["pt"]], sp$series[["ci"]], sp$series[["ref"]])
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8, legend = leg,
                     col = c(col[["fut"]], col[["eff"]], "grey40"), pch = c(16, NA, NA), lty = c(NA, 1, 3), lwd = c(NA, 2, 1))
  } else {
    .sx_canvas(list(...), d$x, d$y, type = "n", xlab = "", ylab = if (is.null(lb$ylab)) "" else lb$ylab, las = 1, ylim = range(c(d$y, 0)))
    .sx_mtext(lb$xlab, side = 1, line = 2.6)
    .gs_top(lb)
    .sx_abline(h = 0, col = "grey40", lty = 3)
    up <- d[d$kind == sp$series[["up"]], ]; lo <- d[d$kind == sp$series[["lo"]], ]
    graphics::lines(up$x, up$y, type = "o", pch = 15, lwd = 2, col = col[["eff"]])
    if (nrow(lo)) graphics::lines(lo$x, lo$y, type = "o", pch = 1, lty = 2, lwd = 2, col = col[["fut"]])
    leg <- if (nrow(lo)) sp$series[c("up", "lo", "ref")] else sp$series[c("up", "ref")]
    .sx_legend("bottom", inset = .gs_legend_inset(), xpd = NA, horiz = TRUE, bty = "n", cex = 0.8, legend = unname(leg),
                     col = c(col[["eff"]], if (nrow(lo)) col[["fut"]], "grey40"), pch = c(15, if (nrow(lo)) 1, NA),
                     lty = c(1, if (nrow(lo)) 2, 3), lwd = c(2, if (nrow(lo)) 2, 1))
  }
  invisible(x)
}

