# Figures of the forests (project rule 15). Every figure is first described once (panels, layers, texts) and then drawn by
# one of two renderers, base graphics or ggplot2, so that the two look alike and share the arguments title, subtitle, xlab,
# ylab, caption, colors, linetypes, linewidth and hide (the optional layers that are left out). Numbers come from the core.

# ----------------------------------------------------------------------------------------------
# description of a figure
# ----------------------------------------------------------------------------------------------
# one layer: type, a data frame (x, y, lo, hi, xend, yend, lo_x, hi_x, fill, label, group, panel) and its name in `hide`
.fl <- function(type, data, name = NULL, colour = NULL, alpha = 1, lty = 1, size = 1, pch = NULL) {
  if (is.null(data$panel)) data$panel <- rep("", nrow(data))
  # a point without a standard error has no interval: it is left out of the interval layer, not drawn with zero width
  if (!is.null(data[["lo"]]) && !is.null(data[["hi"]])) data <- data[!is.na(data[["lo"]]) & !is.na(data[["hi"]]), , drop = FALSE]
  if (type == "hbar") data <- data[!is.na(data[["lo_x"]]) & !is.na(data[["hi_x"]]), , drop = FALSE]
  list(type = type, data = data, name = name, colour = colour, alpha = alpha, lty = lty, size = size, pch = pch)
}
# predictions for a figure: the warning about missing standard errors becomes a sentence of the note under the figure
.rf_quiet <- function(expr) {
  missing <- FALSE
  value <- withCallingHandlers(expr, warning = function(w) {
    if (grepl("standard errors are not available", conditionMessage(w), fixed = TRUE)) {
      missing <<- TRUE
      invokeRestart("muffleWarning")
    }
  })
  list(value = value, note = if (missing) " Some points have no interval: too few trees for a standard error there." else "")
}

.fig <- function(layers, title, sub, xlab, ylab, caption = NULL, groups = character(), panels = "", xat = NULL, yat = NULL,
                 logx = FALSE, fill_lab = NULL, diverging = FALSE, legend_title = NULL, common = FALSE) {
  list(common = common, layers = layers, lb = list(title = title, sub = sub, xlab = xlab, ylab = ylab), caption = caption, groups = groups,
       panels = panels, xat = xat, yat = yat, logx = logx, fill_lab = fill_lab, diverging = diverging, legend_title = legend_title)
}

.rf_range <- function(v) {
  v <- as.double(v); v <- v[is.finite(v)]
  if (!length(v)) return(c(0, 1))
  c(.sx_reduce("min", v), .sx_reduce("max", v))
}
.rf_rescale <- function(v, r) {
  if (!.sx_cmp("gt", r[2L], r[1L])) return(rep(0.5, length(v)))
  .sx_ew("div", .sx_ew("sub", v, r[1L]), .sx_ew("sub", r[2L], r[1L]))
}

# the main colour of a figure without groups is the first one that the user gives
.rf_accent <- function(colour, first) if (identical(colour, .okabe_ito[1L])) first else colour

# colours of a filled layer: sequential, or diverging around zero
.rf_fill <- function(diverging, colors = NULL) if (!is.null(colors)) grDevices::colorRampPalette(colors)(101L) else if (diverging) grDevices::hcl.colors(101L, "Blue-Red 3") else grDevices::hcl.colors(101L, "viridis")
.rf_fill_range <- function(v, diverging) {
  r <- .rf_range(v)
  if (!diverging) return(r)
  m <- .sx_reduce("maxabs", r)
  c(.sx_ew("neg", m), m)
}

# apply the texts and switches of the user
.rf_adjust <- function(fig, title, subtitle, xlab, ylab, caption, hide) {
  fig$lb <- .sx_override(fig$lb, title, subtitle, xlab, ylab)
  if (!inherits(caption, "sx_auto")) fig["caption"] <- list(caption)
  if (!is.null(hide)) {
    ok <- unique(c("legend", unlist(lapply(fig$layers, `[[`, "name"))))
    if (!is.character(hide) || !all(hide %in% ok))
      stop("hide must name optional parts of this figure: ", paste(ok, collapse = ", "), call. = FALSE)
    fig$layers <- Filter(function(l) is.null(l$name) || !l$name %in% hide, fig$layers)
    fig$legend <- !"legend" %in% hide
  }
  fig
}

# ----------------------------------------------------------------------------------------------
# base renderer
# ----------------------------------------------------------------------------------------------
.rf_base <- function(fig, colors = NULL, linetypes = NULL, linewidth = 1.6, ...) {
  groups <- fig$groups
  col <- rep_len(colors %||% .okabe_ito, max(1L, length(groups)))
  lty <- rep_len(linetypes %||% c(1L, 2L, 4L, 3L, 5L, 6L), max(1L, length(groups)))
  panels <- fig$panels
  npan <- length(panels)
  legend <- !isFALSE(fig$legend) && length(groups) > 1L
  filled <- any(vapply(fig$layers, function(l) l$type == "tile", logical(1)))
  foot <- .gs_wrap(fig$caption, 100L)
  bottom <- length(foot) + if (legend) 2L else 0L
  head <- .gs_wrap(fig$lb$sub, 90L)
  top <- (if (!is.null(fig$lb$title) && nzchar(fig$lb$title)) 2L else 0L) + length(head)
  if (!is.null(fig$yat)) fig$yat$labels <- .sx_wrap_label(fig$yat$labels, 28L)
  left <- if (!is.null(fig$yat)) min(16, 2 + max(nchar(unlist(strsplit(as.character(fig$yat$labels), "\n", fixed = TRUE)))) * 0.5) else 4.2
  if (isTRUE(fig$yat_title)) left <- 4.2
  noaxes <- isFALSE(fig$axes)
  if (noaxes) left <- 0.8
  op <- graphics::par(mfrow = if (isTRUE(fig$row) && npan <= 3L) c(1L, npan) else grDevices::n2mfrow(npan), mar = c(if (noaxes) 0.8 else 4, left, if (npan > 1L) 2 else 0.8, if (filled) (if (noaxes) 9 else 6) else 1),
                      oma = c(bottom + 0.3, 0, top + 0.3, 0), mgp = c(2.6, 0.7, 0))
  on.exit(graphics::par(op))
  row <- isTRUE(fig$row) && npan > 1L && npan <= 3L          # panels side by side with one vertical axis and one title of the horizontal axis
  if (row) graphics::par(cex = 0.9, mar = c(2.4, 0.5, 2.6, 0.5), oma = c(bottom + 1.8, left, top + 0.3, 0.5))
  all <- function(panel, cols) unlist(lapply(fig$layers, function(l) {
    d <- l$data[l$data$panel == panel, , drop = FALSE]
    unlist(d[intersect(cols, names(d))])
  }), use.names = FALSE)
  fr <- if (filled) fig$fill_limits %||% .rf_fill_range(unlist(lapply(fig$layers, function(l) if (l$type == "tile") l$data$fill)), fig$diverging)
  ramp <- .rf_fill(fig$diverging, colors)
  for (pn in panels) {
    pp <- if (fig$common) panels else pn
    xlim <- .rf_range(unlist(lapply(pp, all, c("x", "xend", "lo_x", "hi_x")))); ylim <- .rf_range(unlist(lapply(pp, all, c("y", "lo", "hi", "yend"))))
    if (!is.null(fig$xat)) xlim <- .sx_ew("add", .rf_range(fig$xat$at), c(-0.5, 0.5))
    if (!is.null(fig$yat)) ylim <- .sx_ew("add", .rf_range(fig$yat$at), c(-0.5, 0.5))
    if (!is.null(fig$xlim)) xlim <- fig$xlim
    if (!is.null(fig$ylim)) ylim <- fig$ylim
    .sx_canvas(list(...), NA, xlim = xlim, ylim = ylim, xlab = if (row) "" else fig$lb$xlab %||% "", ylab = if (row) "" else if (is.null(fig$yat) || isTRUE(fig$yat_title)) fig$lb$ylab %||% "" else "",
                   xaxt = if (is.null(fig$xat) && !noaxes) "s" else "n", yaxt = if (is.null(fig$yat) && !noaxes) "s" else "n",
                   log = if (fig$logx) "x" else "", bty = if (noaxes) "n" else "l", xaxs = if (filled || noaxes) "i" else "r",
                   yaxs = if (filled || noaxes) "i" else "r")
    if (!is.null(fig$xat)) graphics::axis(1, at = fig$xat$at, labels = fig$xat$labels)
    if (row && pn != panels[1L]) graphics::axis(2, at = fig$yat$at, labels = FALSE)
    else if (!is.null(fig$yat)) graphics::axis(2, xpd = NA, at = fig$yat$at, labels = fig$yat$labels, las = 1, cex.axis = fig$yat$cex %||% 0.85, gap.axis = if (is.null(fig$yat$cex)) NA else -1)
    if (npan > 1L && nzchar(pn)) graphics::title(main = if (row) paste(strwrap(pn, 60L %/% npan), collapse = "\n") else pn, font.main = 1, cex.main = 1, line = 0.6)
    for (l in fig$layers) {
      d <- l$data[l$data$panel == pn, , drop = FALSE]
      if (!nrow(d)) next
      g <- if (is.null(d$group)) rep("", nrow(d)) else as.character(d$group)
      for (k in unique(g)) {
        e <- d[g == k, , drop = FALSE]
        i <- match(k, groups)
        cc <- .rf_accent(l$colour, col[[1L]]) %||% if (is.na(i)) col[1L] else col[i]
        tt <- if (is.na(i)) l$lty else lty[i]
        ac <- grDevices::adjustcolor(cc, alpha.f = l$alpha)
        switch(l$type,
          ribbon = { ok <- is.finite(e$lo) & is.finite(e$hi)
                     graphics::polygon(c(e$x[ok], rev(e$x[ok])), c(e$lo[ok], rev(e$hi[ok])), col = ac, border = NA) },
          line = graphics::lines(e$x, e$y, col = ac, lty = tt, lwd = linewidth * l$size),
          step = graphics::lines(e$x, e$y, type = "s", col = ac, lty = tt, lwd = linewidth * l$size),
          point = graphics::points(e$x, e$y, col = ac, pch = l$pch %||% if (is.na(i)) 16L else c(16L, 17L, 15L, 18L, 4L, 8L)[(i - 1L) %% 6L + 1L],
                                   cex = l$size),
          vbar = graphics::segments(e$x, e$lo, e$x, e$hi, col = ac, lwd = linewidth * l$size),
          hbar = graphics::segments(e$lo_x, e$y, e$hi_x, e$y, col = ac, lwd = linewidth * l$size),
          seg = graphics::segments(e$x, e$y, e$xend, e$yend, col = ac, lty = tt, lwd = linewidth * l$size),
          hline = graphics::abline(h = e$y, col = ac, lty = l$lty),
          vline = graphics::abline(v = e$x, col = ac, lty = l$lty),
          identity = graphics::abline(0, 1, col = ac, lty = l$lty),
          rug = graphics::rug(e$x, col = ac),
          text = graphics::text(e$x, e$y, e$label, col = cc, cex = 0.75 * l$size, pos = if (is.null(e$pos)) NULL else e$pos, xpd = NA),
          tile = graphics::rect(e$lo_x, e$lo, e$hi_x, e$hi, border = NA,
                                col = ramp[.sx_ew("add", .sx_ew("floor", .sx_ew("mul", .rf_rescale(e$fill, fr), 100)), 1)]))
      }
    }
    if (filled && !is.null(fig$fill_lab)) {                  # colour key at the right of the panel
      u <- graphics::par("usr"); w <- .sx_ew("sub", u[2L], u[1L]); h <- .sx_ew("sub", u[4L], u[3L])
      x0 <- .sx_ew("add", u[2L], .sx_ew("mul", w, 0.03)); x1 <- .sx_ew("add", u[2L], .sx_ew("mul", w, 0.07))
      yy <- .sx_seq(u[3L], u[4L], 102L)
      graphics::rect(x0, yy[-102L], x1, yy[-1L], col = ramp, border = NA, xpd = NA)
      graphics::text(x1, c(u[3L], .sx_ew("add", u[3L], .sx_ew("mul", h, 0.5)), u[4L]),
                     format(signif(c(fr[1L], .sx_ew("mul", .sx_ew("add", fr[1L], fr[2L]), 0.5), fr[2L]), 2L)), pos = 4, cex = 0.7, xpd = NA, offset = 0.2)
      graphics::text(x0, u[4L], fig$fill_lab, adj = c(0, -0.8), cex = 0.7, xpd = NA)
    }
  }
  if (row) {
    .sx_mtext(fig$lb$xlab, side = 1, outer = TRUE, line = 0.3, cex = 0.9)
    if (is.null(fig$yat) || isTRUE(fig$yat_title)) .sx_mtext(fig$lb$ylab, side = 2, outer = TRUE, line = 2.4, cex = 0.9)
  }
  .sx_mtext(fig$lb$title, side = 3, outer = TRUE, line = length(head) + 0.3, font = 2, cex = 1.05)
  for (i in seq_along(head)) graphics::mtext(head[i], side = 3, outer = TRUE, line = length(head) - i, cex = 0.75)
  for (i in seq_along(foot)) graphics::mtext(foot[i], side = 1, outer = TRUE, line = bottom - length(foot) + i - (if (row) -0.5 else 1), cex = 0.7, col = "grey30")
  if (legend) {
    graphics::par(fig = c(0, 1, 0, 1), oma = c(length(foot) + 0.2, 0, 0, 0), mar = c(0, 0, 0, 0), mfrow = c(1L, 1L), new = TRUE)
    graphics::plot.new()
    pts <- !any(vapply(fig$layers, function(l) l$type %in% c("line", "step") && !is.null(l$data$group), logical(1)))
    graphics::legend("bottom", legend = groups, col = col, lty = if (pts) NA else lty, lwd = if (pts) NA else linewidth,
                     pch = if (pts) c(16L, 17L, 15L, 18L, 4L, 8L)[(seq_along(groups) - 1L) %% 6L + 1L] else NA, bty = "n", horiz = length(groups) <= 6L,
                     ncol = if (length(groups) <= 6L) 1L else 4L, cex = 0.8, title = NULL, xpd = NA)
  }
  invisible(NULL)
}

# ----------------------------------------------------------------------------------------------
# ggplot2 renderer
# ----------------------------------------------------------------------------------------------
.rf_gg <- function(fig, colors = NULL, linetypes = NULL, linewidth = 1.6, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  groups <- fig$groups
  col <- stats::setNames(rep_len(colors %||% .okabe_ito, max(1L, length(groups))), if (length(groups)) groups else "")
  lty <- stats::setNames(rep_len(linetypes %||% c(1L, 2L, 4L, 3L, 5L, 6L), length(col)), names(col))
  lw <- .sx_ew("mul", linewidth, 0.45)
  aes <- ggplot2::aes; v <- function(n) as.name(n)
  g <- ggplot2::ggplot()
  used_colour <- used_linetype <- FALSE
  for (l in fig$layers) {
    l$colour <- .rf_accent(l$colour, col[[1L]])
    d <- l$data
    if (!nrow(d)) next
    d$panel <- factor(d$panel, fig$panels)
    by_group <- !is.null(d$group) && is.null(l$colour) && length(groups) > 0L
    if (!is.null(d$group)) d$group <- factor(as.character(d$group), unique(c(groups, as.character(d$group))))
    fixed <- list(); map <- list()
    if (by_group) map$colour <- v("group") else fixed$colour <- l$colour %||% col[[1L]]
    if (!is.null(d$group)) map$group <- v("group")
    fixed$alpha <- l$alpha
    if (by_group) used_colour <- TRUE
    if (by_group && l$type %in% c("line", "step")) used_linetype <- TRUE
    add <- function(geom, m, extra = list()) do.call(geom, c(list(mapping = do.call(aes, m), data = d, inherit.aes = FALSE), fixed, extra))
    size <- .sx_ew("mul", lw, l$size)
    lt <- if (by_group) list() else list(linetype = l$lty)
    xy <- list(x = v("x"), y = v("y"))
    g <- g + switch(l$type,
      ribbon = { fx <- fixed; fixed <- list(alpha = l$alpha, colour = NA)
                 m <- list(x = v("x"), ymin = v("lo"), ymax = v("hi"))
                 if (by_group) { m$fill <- v("group"); m$group <- v("group"); fixed$colour <- NULL; fixed <- list(alpha = l$alpha) }
                 else { fixed$fill <- l$colour %||% col[[1L]]; if (!is.null(d$group)) m$group <- v("group") }
                 add(ggplot2::geom_ribbon, m) },
      line = add(ggplot2::geom_line, c(xy, map, if (by_group) list(linetype = v("group"))), c(list(linewidth = size), lt)),
      step = add(ggplot2::geom_step, c(xy, map, if (by_group) list(linetype = v("group"))), c(list(linewidth = size), lt)),
      point = add(ggplot2::geom_point, c(xy, map, if (by_group) list(shape = v("group"))), c(list(size = .sx_ew("mul", l$size, 2)), if (!is.null(l$pch)) list(shape = l$pch))),
      vbar = add(ggplot2::geom_linerange, c(list(x = v("x"), ymin = v("lo"), ymax = v("hi")), map), list(linewidth = size)),
      hbar = add(ggplot2::geom_segment, c(list(x = v("lo_x"), xend = v("hi_x"), y = v("y"), yend = v("y")), map), list(linewidth = size)),
      seg = add(ggplot2::geom_segment, c(xy, list(xend = v("xend"), yend = v("yend")), map), list(linewidth = size)),
      hline = add(ggplot2::geom_hline, list(yintercept = v("y")), list(linetype = l$lty)),
      vline = add(ggplot2::geom_vline, list(xintercept = v("x")), list(linetype = l$lty)),
      identity = ggplot2::geom_abline(slope = 1, intercept = 0, colour = l$colour, linetype = l$lty),
      rug = add(ggplot2::geom_rug, list(x = v("x")), list(sides = "b")),
      text = if (is.null(d$pos)) add(ggplot2::geom_text, c(xy, list(label = v("label")), map), list(size = .sx_ew("mul", l$size, 2.8), hjust = -0.1, vjust = -0.4))
             else { d$hjust <- c(0.5, 1, 0.5, 0)[d$pos]; d$vjust <- c(1.7, 0.5, -0.7, 0.5)[d$pos]
                    add(ggplot2::geom_text, c(xy, list(label = v("label"), hjust = v("hjust"), vjust = v("vjust")), map),
                        list(size = .sx_ew("mul", l$size, 2.8), lineheight = 0.9, show.legend = FALSE)) },
      rect = ggplot2::geom_rect(aes(xmin = .data$lo_x, xmax = .data$hi_x, ymin = .data$lo, ymax = .data$hi), data = d, inherit.aes = FALSE,
                                fill = l$colour %||% col[[1L]], colour = "white"),
      tile = ggplot2::geom_rect(aes(xmin = .data$lo_x, xmax = .data$hi_x, ymin = .data$lo, ymax = .data$hi, fill = .data$fill),
                                data = d, inherit.aes = FALSE))
  }
  if (any(vapply(fig$layers, function(l) l$type == "tile", logical(1)))) {
    fr <- fig$fill_limits %||% .rf_fill_range(unlist(lapply(fig$layers, function(l) if (l$type == "tile") l$data$fill)), fig$diverging)
    g <- g + ggplot2::scale_fill_gradientn(colours = .rf_fill(fig$diverging, colors), limits = fr, name = fig$fill_lab)
  } else if (length(groups)) g <- g + ggplot2::scale_fill_manual(values = col, guide = "none")
  if (used_colour) g <- g + ggplot2::scale_colour_manual(values = col)
  if (used_linetype) g <- g + ggplot2::scale_linetype_manual(values = lty)
  if (length(fig$panels) > 1L) {
    cols <- ggplot2::wrap_dims(length(fig$panels))[2L]
    g <- g + ggplot2::facet_wrap(~panel, scales = if (fig$common) "fixed" else "free",
                                 labeller = ggplot2::as_labeller(function(z) .sx_wrap_label(z, max(18L, 72L %/% cols))))
    g <- g + ggplot2::guides(x = ggplot2::guide_axis(check.overlap = TRUE))
  }
  if (!is.null(fig$xat)) g <- g + ggplot2::scale_x_continuous(breaks = fig$xat$at, labels = fig$xat$labels)
  if (!is.null(fig$yat)) g <- g + ggplot2::scale_y_continuous(breaks = fig$yat$at, labels = .sx_wrap_label(fig$yat$labels, 30L))
  if (fig$logx) g <- g + ggplot2::scale_x_log10()
  if (isTRUE(fig$logy)) g <- g + ggplot2::scale_y_log10()
  if (!is.null(fig$xlim) || !is.null(fig$ylim)) g <- g + ggplot2::coord_cartesian(xlim = fig$xlim, ylim = fig$ylim, expand = FALSE)
  g <- g + ggplot2::theme_minimal() +
    (if (isFALSE(fig$axes)) ggplot2::theme(axis.text = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
                                           panel.grid = ggplot2::element_blank()) else ggplot2::theme()) +
    ggplot2::theme(plot.title.position = "plot", plot.caption.position = "plot") +
    ggplot2::theme(legend.position = if (isFALSE(fig$legend) || (length(groups) < 2L && is.null(fig$fill_lab))) "none" else "bottom") +
    ggplot2::labs(title = fig$lb$title, subtitle = if (!is.null(fig$lb$sub)) paste(strwrap(fig$lb$sub, 90L), collapse = "\n"),
                  x = fig$lb$xlab, y = if (is.null(fig$yat) || isTRUE(fig$yat_title)) fig$lb$ylab, colour = NULL, linetype = NULL, shape = NULL,
                  caption = if (!is.null(fig$caption)) paste(strwrap(fig$caption, 100L), collapse = "\n"))
  # long group names: two columns of the legend, so that no entry leaves the figure
  if (length(groups) > 1L && sum(nchar(groups)) > 70L) {
    two <- ggplot2::guide_legend(ncol = if (max(nchar(groups)) > 40L) 1L else 2L)
    g <- g + ggplot2::guides(colour = two, linetype = two, shape = two)
  }
  g
}

# ----------------------------------------------------------------------------------------------
# helpers of the figures
# ----------------------------------------------------------------------------------------------
# edges of the tiles around increasing positions v
.rf_edges <- function(v) {
  n <- length(v)
  if (n == 1L) return(.sx_ew("add", v, c(-0.5, 0.5)))
  mid <- .sx_ew("mul", .sx_ew("add", v[-n], v[-1L]), 0.5)
  c(.sx_ew("sub", .sx_ew("mul", v[1L], 2), mid[1L]), mid, .sx_ew("sub", .sx_ew("mul", v[n], 2), mid[n - 1L]))
}

.rf_need_surv <- function(f, what) if (!f@family %in% c("survival", "competing"))
  stop("plot(what = \"", what, "\") needs a survival or competing-risks forest", call. = FALSE)
.rf_need_oob <- function(f, what) if (f@settings$sample == "none" || f@family == "unsupervised")
  stop("plot(what = \"", what, "\") needs out-of-bag predictions", call. = FALSE)

.rf_cause <- function(f, cause) {
  if (f@family != "competing") { if (!is.null(cause) && cause != 1L) stop("the forest has one event type", call. = FALSE); return(1L) }
  cause <- .rf_count(cause %||% 1L, "cause")
  if (cause > f@ncause) stop("cause must be between 1 and ", f@ncause, call. = FALSE)
  cause
}
.rf_time <- function(f, time) {
  if (is.null(time)) time <- .sx_signif(.sx_quantile(f@time[f@status > 0L], 0.5), 3L)
  if (!is.numeric(time) || length(time) != 1L || !(time > 0)) stop("times must be one positive time for this figure", call. = FALSE)
  as.double(time)
}
# out-of-bag risk of the cause by each time: n x nt
.rf_oob_risk <- function(f, times, cause) {
  if (f@family == "survival") .rf_predict(f, type = "risk", times = times)
  else .rf_predict(f, type = "cif", times = times, cause = cause)
}
.rf_event_word <- function(f, cause) if (f@family == "competing") paste0("cumulative incidence of cause ", cause) else "risk of the event"

# groups of equal size of a score (1 = lowest)
.rf_quantile_groups <- function(score, G) {
  br <- .sx_quantile(score, .sx_seq(0, 1, G + 1L))
  g <- rep(1L, length(score))
  for (b in br[-c(1L, G + 1L)]) g <- g + as.integer(.sx_cmp("gt", score, b))
  g
}

# observed cumulative incidence (Aalen-Johansen) of the cause among the rows `rows`
.rf_observed <- function(f, rows, cause, level) {
  entry <- if (ncol(f@Y) > 2L) f@Y[rows, 3L]
  if (!any(f@status[rows] > 0L)) return(NULL)
  a <- .aj_frame(f@time[rows], f@status[rows], level, entry)
  if (cause > a$K) return(list(time = a$time, F = rep(0, length(a$time)), se = rep(0, length(a$time))))
  list(time = a$time, F = a$cif[, cause], se = a$se[, cause])
}

# ----------------------------------------------------------------------------------------------
# the figures
# ----------------------------------------------------------------------------------------------
.rf_fig_error <- function(f) {
  .rf_need_oob(f, "error")
  e <- .rf_error_path(f)
  labs <- colnames(e$error)
  d <- data.frame(x = rep(e$ntree, length(labs)), y = as.double(e$error), panel = rep(labs, each = length(e$ntree)))
  last <- data.frame(y = e$error[nrow(e$error), ], panel = labs)
  .fig(list(.fl("hline", last, "reference", colour = "grey50", lty = 3), .fl("line", d, colour = .okabe_ito[1L])),
       "Out-of-bag error", paste0(.rf_family_names[[f@family]], " of ", f@ntree, " trees, ", f@splitrule, " splits"),
       "number of trees", "out-of-bag error",
       "Each row is predicted only by the trees that did not use it. A curve that is still falling calls for more trees; the dotted line is the error of the whole forest.",
       panels = labs)
}

.rf_fig_importance <- function(imp, n_max = 30L) {
  info <- attr(imp, "info")
  outs <- unique(imp$outcome)
  first <- imp[imp$outcome == outs[1L], , drop = FALSE]
  vars <- first$variable[order(first$importance, decreasing = TRUE)]
  vars <- rev(utils::head(vars, n_max))
  imp <- imp[imp$variable %in% vars, , drop = FALSE]
  d <- data.frame(x = imp$importance, y = match(imp$variable, vars), panel = imp$outcome)
  seg <- data.frame(x = 0, y = d$y, xend = d$x, yend = d$y, panel = d$panel)
  layers <- list(.fl("vline", data.frame(x = rep(0, length(outs)), panel = outs), "reference", colour = "grey50", lty = 2),
                 .fl("seg", seg, "stem", colour = "grey70"))
  if (!is.null(imp$se))
    layers <- c(layers, list(.fl("hbar", data.frame(y = d$y, lo_x = imp$lower, hi_x = imp$upper, panel = d$panel), "interval", colour = .okabe_ito[1L], alpha = 0.5, size = 2)))
  layers <- c(layers, list(.fl("point", d, colour = .okabe_ito[1L], size = 1.1)))
  how <- c(permute = "permutation", random = "random daughter", anti = "opposite daughter", conditional = "conditional permutation",
           split = "total split statistic", holdout = "holdout")[[info$type]]
  .fig(layers, "Variable importance",
       paste0(how, " importance", if (info$se != "none") paste0(", ", .pct(info$level), " intervals (", gsub("_", "-", info$se), ")")),
       if (info$type == "split") "split statistic per tree" else "increase of the out-of-bag error", "",
       if (info$type == "split") "Larger values: the covariate splits more strongly. Split statistics favour covariates with many values."
       else "A covariate at or below zero does not help the forest predict. Importance says nothing about the direction of an effect (see the partial dependence).",
       panels = outs, yat = list(at = seq_along(vars), labels = vars))
}

.rf_fig_depth <- function(md, n_max = 30L) {
  thr <- attr(md, "threshold")
  o <- utils::head(order(md$depth), n_max)
  md <- md[rev(o), , drop = FALSE]
  g <- ifelse(md$selected, "selected", "not selected")
  d <- data.frame(x = md$depth, y = seq_len(nrow(md)), group = g)
  .fig(list(.fl("vline", data.frame(x = thr), "threshold", colour = "grey40", lty = 2),
            .fl("seg", data.frame(x = 0, y = d$y, xend = d$x, yend = d$y), "stem", colour = "grey75"),
            .fl("point", d, size = 1.2)),
       "Minimal depth", paste0("threshold ", format(signif(thr, 3L)), " (dashed): the mean depth of a covariate without effect"),
       "mean depth of the first split (0 = root)", "",
       "Covariates that split close to the root matter most; those left of the dashed line are selected (Ishwaran et al. 2010).",
       groups = c("selected", "not selected"), yat = list(at = seq_len(nrow(md)), labels = md$variable))
}

# importance against minimal depth
.rf_fig_map <- function(f, imp, md) {
  outs <- unique(imp$outcome)
  d <- do.call(rbind, lapply(outs, function(o) {
    e <- imp[imp$outcome == o, , drop = FALSE]
    data.frame(x = md$depth[match(e$variable, md$variable)], y = e$importance, label = e$variable, panel = o,
               group = ifelse(md$selected[match(e$variable, md$variable)] & .sx_cmp("gt", e$importance, 0), "supported by both", "not by both"))
  }))
  thr <- attr(md, "threshold")
  .fig(list(.fl("hline", data.frame(y = rep(0, length(outs)), panel = outs), "reference", colour = "grey60", lty = 3),
            .fl("vline", data.frame(x = rep(thr, length(outs)), panel = outs), "threshold", colour = "grey40", lty = 2),
            .fl("point", d, size = 1.2), .fl("text", transform(d, pos = 4L), "annotate", colour = "grey20")),
       "Importance and minimal depth", "two independent views of what the forest relies on",
       "minimal depth (smaller: nearer the root)", "increase of the out-of-bag error",
       "Upper left: covariates that lower the error and split early. High depth with high importance points to an effect that works through interactions; low depth with no importance often means a covariate with many values or one correlated with a stronger one.",
       groups = c("supported by both", "not by both"), panels = outs)
}

# predicted curves of chosen rows
.rf_fig_curves <- function(f, newdata, rows, cause, level, conf) {
  .rf_need_surv(f, "curves")
  cause <- .rf_cause(f, cause)
  if (is.null(newdata)) {
    .rf_need_oob(f, "curves")
    if (is.null(rows)) {
      r <- .rf_oob_risk(f, .rf_time(f, NULL), cause)[, 1L]
      o <- order(r, na.last = NA)
      rows <- o[unique(c(max(1L, round(length(o) * 0.1)), round(length(o) * 0.5), round(length(o) * 0.9)))]
      labs <- paste0(c("low", "middle", "high")[seq_along(rows)], " risk (row ", rows, ")")
    } else {
      if (!all(rows %in% seq_len(f@n))) stop("rows must be row numbers of the training data", call. = FALSE)
      labs <- paste0("row ", rows)
    }
  } else {
    if (is.null(rows)) rows <- seq_len(min(6L, nrow(newdata)))
    labs <- paste0("row ", rows)
  }
  if (length(rows) > 8L) stop("at most 8 curves in one figure", call. = FALSE)
  se <- conf && f@ntree >= 50L
  type <- if (f@family == "survival") "survival" else "cif"
  quiet <- .rf_quiet(.rf_predict(f, newdata, type = type, cause = if (f@family == "competing") cause, se.fit = se, level = level))
  p <- quiet$value
  fit <- if (se) p$fit else p
  tg <- f@grid
  long <- function(M) as.double(t(M[rows, , drop = FALSE]))
  d <- data.frame(x = rep(tg, length(rows)), y = long(fit), group = rep(labs, each = length(tg)))
  layers <- list()
  if (se) layers <- list(.fl("ribbon", data.frame(x = d$x, lo = long(p$lower), hi = long(p$upper), group = d$group), "band", alpha = 0.18))
  layers <- c(layers, list(.fl("step", d)))
  .fig(layers, if (type == "survival") "Predicted survival" else paste0("Predicted cumulative incidence, cause ", cause),
       paste0(.rf_family_names[[f@family]], if (is.null(newdata)) ", out-of-bag predictions", if (se) paste0(", pointwise ", .pct(level), " intervals")),
       "time", if (type == "survival") "survival probability" else "cumulative incidence",
       if (se) paste0("The bands show the sampling variation of the forest (infinitesimal jackknife); they are not prediction intervals for an individual event time.", quiet$note),
       groups = labs)
}

.rf_fig_partial <- function(pd) {
  xf <- pd$factor
  xv <- if (xf) seq_along(pd$x) else as.double(pd$x)
  var <- pd$variable
  time_txt <- if (!is.null(pd$times)) paste0("at time ", paste(pd$outcomes, collapse = ", "))
  if (!is.null(pd$surface)) return(.rf_fig_surface2(pd))
  outs <- pd$outcomes
  many <- !is.null(pd$times) && length(outs) > 1L
  grp <- if (many) paste0("t = ", outs) else outs
  panels <- if (!is.null(pd$ice) && length(outs) > 1L) grp else ""
  avg <- data.frame(x = rep(xv, length(outs)), y = as.double(pd$average), group = rep(grp, each = length(xv)),
                    panel = if (identical(panels, "")) "" else rep(grp, each = length(xv)))
  layers <- list()
  if (!is.null(pd$ice)) {
    nr <- dim(pd$ice)[2L]
    ice <- do.call(rbind, lapply(seq_along(outs), function(k)
      data.frame(x = rep(xv, nr), y = as.double(t(matrix(pd$ice[k, , ], nr, length(xv)))),
                 group = paste0(k, "-", rep(seq_len(nr), each = length(xv))), panel = if (identical(panels, "")) "" else grp[k])))
    layers <- list(.fl("line", ice, "ice", colour = "grey55", alpha = 0.25, size = 0.4))
  }
  obs <- pd$observed[!is.na(pd$observed)]
  rug <- do.call(rbind, lapply(panels, function(p) data.frame(x = obs, panel = p)))
  if (!xf) layers <- c(layers, list(.fl("rug", rug, "rug", colour = "grey30", alpha = 0.4)))
  layers <- c(layers, list(.fl(if (xf) "point" else "line", avg, size = if (xf) 1.6 else 1.4)))
  .fig(layers, paste0("Partial dependence on ", var), paste(c(pd$ylab, time_txt), collapse = " "), var, pd$ylab,
       paste0("Thick: average prediction over the rows with ", var, " set to the value on the axis.",
              if (!is.null(pd$ice)) " Thin: one row each; curves that are not parallel indicate interactions.",
              if (!xf) " The marks at the bottom are the observed values: little support there, little trust in the curve."),
       groups = if (length(outs) > 1L) grp else character(), panels = panels,
       xat = if (xf) list(at = xv, labels = as.character(pd$x)))
}

# two covariates: heat map
.rf_fig_surface2 <- function(pd) {
  v <- pd$variable
  xv <- if (pd$factor) seq_along(pd$x) else as.double(pd$x)
  yv <- if (pd$factor2) seq_along(pd$y) else as.double(pd$y)
  ex <- .rf_edges(xv); ey <- .rf_edges(yv)
  outs <- pd$outcomes
  nx <- length(xv); ny <- length(yv)
  d <- do.call(rbind, lapply(seq_along(outs), function(k)
    data.frame(lo_x = rep(ex[seq_len(nx)], ny), hi_x = rep(ex[-1L], ny), lo = rep(ey[seq_len(ny)], each = nx),
               hi = rep(ey[-1L], each = nx), fill = as.double(pd$surface[, , k]),
               panel = if (length(outs) > 1L) outs[k] else "")))
  d$x <- d$lo_x; d$xend <- d$hi_x; d$y <- d$lo; d$yend <- d$hi
  .fig(list(.fl("tile", d)), paste0("Joint partial dependence on ", v[1L], " and ", v[2L]),
       paste(c(pd$ylab, if (!is.null(pd$times)) paste("at time", paste(outs, collapse = ", "))), collapse = " "), v[1L], v[2L],
       "Colour: average prediction with both covariates set to the values of the cell. Bands that change direction across the other covariate indicate an interaction.",
       panels = if (length(outs) > 1L) outs else "", xat = if (pd$factor) list(at = xv, labels = as.character(pd$x)),
       yat = if (pd$factor2) list(at = yv, labels = as.character(pd$y)), fill_lab = "value")
}

# the prediction over the values of one covariate and over time: heat map
.rf_fig_surface <- function(f, variable, cause, ntimes = 40L) {
  .rf_need_surv(f, "surface")
  cause <- .rf_cause(f, cause)
  if (length(variable) != 1L) stop("what = \"surface\" takes one variable", call. = FALSE)
  times <- f@grid
  if (length(times) > ntimes) times <- unique(.sx_quantile(times, .sx_seq(0, 1, ntimes), type = 1L))
  pd <- partial_dependence(f, variable = variable, times = times, cause = if (f@family == "competing") cause, type = if (f@family == "survival") "risk" else "survival")
  xv <- if (pd$factor) seq_along(pd$x) else as.double(pd$x)
  ex <- .rf_edges(xv); et <- .rf_edges(pd$times)
  nx <- length(xv); nt <- length(pd$times)
  d <- data.frame(lo_x = rep(et[seq_len(nt)], each = nx), hi_x = rep(et[-1L], each = nx), lo = rep(ex[seq_len(nx)], nt),
                  hi = rep(ex[-1L], nt), fill = as.double(pd$average))
  d$x <- d$lo_x; d$xend <- d$hi_x; d$y <- d$lo; d$yend <- d$hi
  .fig(list(.fl("tile", d)), paste0(if (f@family == "competing") paste0("Cumulative incidence of cause ", cause) else "Risk of the event", " over time and ", variable),
       "partial dependence of the forest", "time", variable,
       "Read a row to follow one value of the covariate over time and a column to compare values at one time. A contrast that appears or vanishes with time indicates a time-varying effect.",
       yat = if (pd$factor) list(at = xv, labels = as.character(pd$x)), fill_lab = "risk")
}

# out-of-bag calibration at one time
.rf_fig_calibration <- function(f, time, cause, groups, level) {
  .rf_need_oob(f, "calibration")
  if (f@family == "classification") return(.rf_fig_calibration_class(f, groups, level))
  .rf_need_surv(f, "calibration")
  cause <- .rf_cause(f, cause); time <- .rf_time(f, time)
  risk <- .rf_oob_risk(f, time, cause)[, 1L]
  ok <- !is.na(risk)
  g <- .rf_quantile_groups(risk[ok], groups); rows <- which(ok)
  zq <- .zq(level)
  d <- do.call(rbind, lapply(sort(unique(g)), function(k) {
    r <- rows[g == k]
    o <- .rf_observed(f, r, cause, level)
    Fv <- if (is.null(o)) 0 else .step_at(o$time, o$F, time)
    se <- if (is.null(o)) 0 else .step_at(o$time, o$se, time)
    ci <- .cif_interval(Fv, se, zq)
    data.frame(x = .sx_reduce("mean", risk[r]), y = Fv, lo = ci$lower, hi = ci$upper)
  }))
  all <- data.frame(x = risk[ok])
  .fig(list(.fl("identity", data.frame(x = c(0, .sx_reduce("max", c(d$x, d$y))), y = c(0, .sx_reduce("max", c(d$x, d$y)))), "reference", colour = "grey50", lty = 2),
            .fl("vbar", d, "interval", colour = .okabe_ito[1L], alpha = 0.6, size = 1.2),
            .fl("line", d, "line", colour = .okabe_ito[1L], alpha = 0.6), .fl("point", d, colour = .okabe_ito[1L], size = 1.4),
            .fl("rug", all, "rug", colour = "grey30", alpha = 0.3)),
       "Calibration of the out-of-bag predictions", paste0(.rf_event_word(f, cause), " by time ", format(time), ", ", groups, " groups of predicted risk"),
       "mean predicted risk", "observed (Aalen-Johansen)",
       paste0("Points on the dashed line: predicted and observed agree. Above it the forest predicts too little, below it too much. Bars: ", .pct(level), " intervals of the observed value."))
}

.rf_fig_calibration_class <- function(f, groups, level) {
  lv <- f@ylevels[[1L]]
  p <- f@oob
  cls <- if (length(lv) == 2L) 2L else seq_along(lv)
  d <- do.call(rbind, lapply(cls, function(k) {
    pr <- p[, k]; ok <- !is.na(pr)
    g <- .rf_quantile_groups(pr[ok], groups)
    hit <- as.double(f@Y[ok, 1L] == k - 1L)
    data.frame(x = .sx_group_means(pr[ok], g)$mean, y = .sx_group_means(hit, g)$mean, panel = paste("class", lv[k]))
  }))
  pn <- unique(d$panel)
  .fig(list(.fl("identity", data.frame(x = c(0, 1), y = c(0, 1), panel = rep(pn, each = 2L)), "reference", colour = "grey50", lty = 2),
            .fl("line", d, "line", colour = .okabe_ito[1L], alpha = 0.6), .fl("point", d, colour = .okabe_ito[1L], size = 1.4)),
       "Calibration of the out-of-bag probabilities", paste0(groups, " groups of predicted probability"),
       "mean predicted probability", "observed share",
       "Points on the dashed line: of the rows given probability p, a share p belongs to the class.", panels = pn)
}

# observed curves in groups of the out-of-bag predicted risk
.rf_fig_groups <- function(f, time, cause, groups, level) {
  .rf_need_oob(f, "groups"); .rf_need_surv(f, "groups")
  cause <- .rf_cause(f, cause); time <- .rf_time(f, time)
  risk <- .rf_oob_risk(f, time, cause)[, 1L]
  ok <- !is.na(risk); rows <- which(ok)
  g <- .rf_quantile_groups(risk[ok], groups)
  labs <- if (groups == 2L) c("low predicted risk", "high predicted risk")
          else if (groups == 3L) c("low predicted risk", "middle", "high predicted risk")
          else paste0("risk group ", seq_len(groups), c(" (lowest)", rep("", groups - 2L), " (highest)"))
  zq <- .zq(level)
  d <- do.call(rbind, lapply(sort(unique(g)), function(k) {
    o <- .rf_observed(f, rows[g == k], cause, level)
    if (is.null(o)) return(NULL)
    ci <- .cif_interval(o$F, o$se, zq)
    data.frame(x = c(0, o$time), y = c(0, o$F), lo = c(0, ci$lower), hi = c(0, ci$upper), group = labs[k])
  }))
  band <- d; band$lo[is.na(band$lo)] <- band$y[is.na(band$lo)]; band$hi[is.na(band$hi)] <- band$y[is.na(band$hi)]
  .fig(list(.fl("ribbon", band, "band", alpha = 0.15), .fl("step", d),
            .fl("vline", data.frame(x = time), "reference", colour = "grey50", lty = 3)),
       "Observed outcome by predicted risk", paste0("groups of the out-of-bag ", .rf_event_word(f, cause), " by time ", format(time), " (dotted)"),
       "time", if (f@family == "competing") paste0("observed cumulative incidence of cause ", cause) else "observed risk (1 - Kaplan-Meier)",
       "Curves that separate clearly: the forest tells high from low risk in rows it did not learn from. Overlapping or crossing curves: little discrimination.",
       groups = labs)
}

# out-of-bag Brier score and AUC over time
.rf_fig_performance <- function(f, cause, ntimes = 30L) {
  .rf_need_oob(f, "performance"); .rf_need_surv(f, "performance")
  cause <- .rf_cause(f, cause)
  ev <- f@time[f@status == cause]
  times <- unique(.sx_quantile(ev, .sx_seq(0.05, 0.9, ntimes), type = 1L))
  risk <- .rf_oob_risk(f, times, cause)
  ok <- !is.na(risk[, 1L])
  m <- .sx_measures(f@time[ok], f@status[ok], risk[ok, , drop = FALSE], times, cause)
  pn <- c("Brier score (smaller is better)", "AUC (larger is better)")
  brier <- data.frame(x = rep(times, 2L), y = c(m[, "brier"], m[, "brier_null"]),
                      group = rep(c("forest", "no covariates"), each = length(times)), panel = pn[1L])
  auc <- data.frame(x = times, y = m[, "auc"], group = "forest", panel = pn[2L])
  .fig(list(.fl("hline", data.frame(y = 0.5, panel = pn[2L]), "reference", colour = "grey50", lty = 2), .fl("line", rbind(brier, auc))),
       "Out-of-bag prediction performance over time", paste0(.rf_event_word(f, cause), "; inverse probability of censoring weights"),
       "horizon", "",
       "The distance between the two Brier curves is what the covariates add at that horizon. An AUC of 0.5 (dashed) is no discrimination.",
       groups = c("forest", "no covariates"), panels = pn)
}

# the out-of-bag risk of every row, sorted, with the observed outcome
.rf_fig_risk <- function(f, time, cause) {
  .rf_need_oob(f, "risk"); .rf_need_surv(f, "risk")
  cause <- .rf_cause(f, cause); time <- .rf_time(f, time)
  risk <- .rf_oob_risk(f, time, cause)[, 1L]
  o <- order(risk, na.last = NA)
  by <- !.sx_cmp("gt", f@time, time)
  state <- ifelse(by & f@status == cause, "event of interest by the horizon",
                  ifelse(by & f@status > 0L, "competing event by the horizon",
                         ifelse(by, "censored before the horizon", "event-free at the horizon")))
  lev <- c("event of interest by the horizon", "competing event by the horizon", "censored before the horizon", "event-free at the horizon")
  lev <- lev[lev %in% state]
  d <- data.frame(x = seq_along(o), y = risk[o], panel = state[o])
  .fig(list(.fl("point", d, colour = .okabe_ito[1L], size = 0.6),
            .fl("rug", data.frame(x = d$x, panel = d$panel), "rug", colour = .okabe_ito[1L], alpha = 0.5)),
       "Predicted risk of every row", paste0("out-of-bag ", .rf_event_word(f, cause), " by time ", format(time), ", rows in increasing order"),
       "row (ordered by predicted risk)", "predicted risk",
       "One panel per observed status, rows at the same positions. A forest that separates well puts the events of interest toward the right and the event-free rows toward the left. Rows censored before the horizon have an unknown status there.",
       panels = lev, common = TRUE)
}

# regression: out-of-bag prediction against the observation (pseudo-values at several horizons: one panel each)
.rf_fig_observed <- function(f) {
  .rf_need_oob(f, "observed")
  if (!f@family %in% c("regression", "pseudo")) stop("what = \"observed\" is for regression forests", call. = FALSE)
  h <- ncol(f@Y)
  lab <- if (h > 1L) f@ynames else f@ynames[1L]
  p <- as.double(f@oob); y <- as.double(f@Y)
  d <- data.frame(x = p, y = y, panel = rep(lab, each = nrow(f@Y)))[!is.na(p), , drop = FALSE]
  r <- .rf_range(c(d$x, d$y))
  ref <- data.frame(x = rep(r, h), y = rep(r, h), panel = rep(lab, each = 2L))
  if (h == 1L) d$panel <- ref$panel <- NULL
  .fig(list(.fl("identity", ref, "reference", colour = "grey40", lty = 2), .fl("point", d, colour = .okabe_ito[1L], size = 0.7, alpha = 0.6)),
       "Observed against out-of-bag prediction",
       paste0("mean squared error ", paste(format(signif(as.double(f@error), 3L)), collapse = ", ")),
       "out-of-bag prediction", if (h > 1L) "pseudo-value" else f@ynames[1L],
       "Points scattered evenly around the dashed line: no systematic error. A forest pulls extreme values toward the mean.",
       panels = if (h > 1L) lab else "")
}

# classification: confusion matrix of the out-of-bag classes
.rf_fig_confusion <- function(f) {
  .rf_need_oob(f, "confusion")
  if (!f@family %in% c("classification", "ordinal")) stop("what = \"confusion\" is for classification and ordinal forests", call. = FALSE)
  lv <- f@ylevels[[1L]]; k <- length(lv)
  hat <- as.integer(.rf_predict(f, type = "class"))
  obs <- as.integer(f@Y[, 1L]) + 1L
  tab <- table(factor(obs, seq_len(k)), factor(hat, seq_len(k)))
  share <- as.double(tab)
  tot <- as.double(rowSums(tab))
  share <- .sx_ew("div", share, rep(pmax(tot, 1), k))
  obs_i <- rep(seq_len(k), k); hat_i <- rep(seq_len(k), each = k)
  d <- data.frame(lo_x = hat_i - 0.5, hi_x = hat_i + 0.5, lo = obs_i - 0.5, hi = obs_i + 0.5, fill = share)
  d$x <- d$lo_x; d$xend <- d$hi_x; d$y <- d$lo; d$yend <- d$hi
  lab <- data.frame(x = hat_i - 0.2, y = obs_i - 0.1, label = as.character(as.integer(tab)))
  .fig(list(.fl("tile", d), .fl("text", lab, "annotate", colour = "white", size = 1.3)),
       "Out-of-bag confusion matrix", "counts; colour: share of the observed class", "predicted class", "observed class",
       "The diagonal holds the rows predicted correctly.",
       xat = list(at = seq_len(k), labels = lv), yat = list(at = seq_len(k), labels = lv), fill_lab = "share")
}

# proximities, rows ordered by the out-of-bag prediction
.rf_fig_proximity <- function(f, nmax = 400L) {
  if (!f@family %in% c("unsupervised", "classification", "ordinal")) .rf_need_oob(f, "proximity")
  P <- proximity(f)
  n <- nrow(P)
  if (f@family == "unsupervised") {
    o <- .rf_C("SX_rf_linkage_order", n, .sx_ew("complement", as.double(P)), out = integer(n))$out + 1L
    how <- "rows ordered by average-linkage clustering of the proximities"
  } else {
    key <- if (f@family %in% c("survival", "competing")) .rf_oob_risk(f, .rf_time(f, NULL), 1L)[, 1L]
           else if (f@family %in% c("classification", "ordinal")) f@Y[, 1L] else f@oob[, 1L]
    o <- order(key)
    how <- if (f@family %in% c("classification", "ordinal")) "rows ordered by observed class" else "rows ordered by out-of-bag prediction"
  }
  if (n > nmax) o <- o[unique(round(.sx_seq(1, n, nmax)))]
  k <- length(o)
  i <- rep(seq_len(k), k); j <- rep(seq_len(k), each = k)
  d <- data.frame(lo_x = i - 0.5, hi_x = i + 0.5, lo = j - 0.5, hi = j + 0.5, fill = as.double(P[o, o]))
  d$x <- d$lo_x; d$xend <- d$hi_x; d$y <- d$lo; d$yend <- d$hi
  .fig(list(.fl("tile", d)), "Proximity of the rows", how, "row", "row",
       "Blocks of high proximity are rows that the trees often put in the same terminal node.", fill_lab = "proximity")
}

# ----------------------------------------------------------------------------------------------
# plot() and autoplot()
# ----------------------------------------------------------------------------------------------
.rf_whats <- c("error", "importance", "depth", "map", "partial", "surface", "curves", "calibration", "groups", "performance",
               "risk", "observed", "confusion", "proximity")

.rf_figure <- function(f, what, variable = NULL, times = NULL, cause = NULL, newdata = NULL, rows = NULL, groups = NULL,
                       level = 0.95, conf = TRUE, ice = TRUE, importance = NULL) {
  what <- match.arg(what, .rf_whats)
  if (!is.null(cause)) .rf_cause(f, cause)          # checked also for the figures that do not depend on a cause
  if (f@family == "unsupervised" && what != "proximity") stop("an unsupervised forest has one figure: what = \"proximity\"", call. = FALSE)
  imp <- function() importance %||% SurvX::importance(f)
  top <- function() {                                   # the covariate nearest the root
    md <- min_depth(f); md$variable[order(md$depth)][1L]
  }
  switch(what,
    error = .rf_fig_error(f),
    importance = .rf_fig_importance(imp()),
    depth = .rf_fig_depth(min_depth(f)),
    map = .rf_fig_map(f, imp(), min_depth(f)),
    partial = .rf_fig_partial(partial_dependence(f, variable = variable %||% top(), times = times, cause = cause,
                                                 type = if (f@family == "survival") "risk" else "survival",
                                                 ice = ice && length(variable %||% "a") == 1L)),
    surface = .rf_fig_surface(f, variable %||% top(), cause),
    curves = .rf_fig_curves(f, newdata, rows, cause, level, conf),
    calibration = .rf_fig_calibration(f, times, cause, .rf_count(groups %||% 10L, "groups", 2L), level),
    groups = .rf_fig_groups(f, times, cause, .rf_count(groups %||% 3L, "groups", 2L), level),
    performance = .rf_fig_performance(f, cause),
    risk = .rf_fig_risk(f, times, cause),
    observed = .rf_fig_observed(f),
    confusion = .rf_fig_confusion(f),
    proximity = .rf_fig_proximity(f))
}

# draw with base graphics or return a ggplot
.rf_show <- function(fig, engine, title, subtitle, xlab, ylab, caption, hide, colors, linetypes, linewidth, ...) {
  fig <- .rf_adjust(fig, title, subtitle, xlab, ylab, caption, hide)
  if (engine == "base") { .rf_base(fig, colors, linetypes, linewidth, ...); return(invisible(fig)) }
  .rf_gg(fig, colors, linetypes, linewidth)
}
