# Shared layer of the base figures (project rule 15): the texts of a figure (title, subtitle, axis titles, caption: default
# text, a string, or NULL for none), the margins that follow the texts and the legend, and a legend placed below the panel so that it
# never covers the data. The ggplot2 figures use `.sx_gg_texts()`. Layout code only, no statistics (project rule 10(d)).

# lb: list(title, sub, xlab, ylab) from .sx_override(); caption: a string, NULL, or .sx_auto (then `cap0`)
.sx_text_set <- function(lb, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, cap0 = NULL) {
  lb <- .sx_override(lb, title, subtitle, xlab, ylab)
  lb["caption"] <- list(if (inherits(caption, "sx_auto")) cap0 else caption)
  lb
}

# the line types of n curves, so that they differ without colour too (project rule 15 (1)): solid first; those given by the user are recycled.
# skip: types that another line of the figure has (2: a dashed reference line, 3: the dotted limits of a simultaneous band);
# ncol: length of the palette (two curves of the same colour have different types)
.sx_lty <- function(n, lty = NULL, skip = NULL, ncol = 8L) {
  .sx_check_domain("lty", lty)
  if (!is.null(lty)) return(rep_len(lty, n))
  all <- setdiff(c(1L, 2L, 4L, 3L, 5L, 6L), skip); i <- seq_len(n) - 1L
  all[(i %% ncol + i %/% ncol) %% length(all) + 1L]
}

# line types given as names and as numbers in one vector: the numbers as names (c() would turn 2 into "2", which is no line type)
.sx_lty_c <- function(...) {
  a <- list(...); a <- a[lengths(a) > 0L]
  if (!any(vapply(a, is.character, NA))) return(unlist(a))
  unlist(lapply(a, function(v) if (is.character(v)) v else c("blank", "solid", "dashed", "dotted", "dotdash", "longdash", "twodash")[v + 1L]))
}

# lines of the bottom margin that a legend below the panel needs, and the number of columns that fit the width of the device
.sx_legend_plan <- function(labels, cex = 0.8, ncol = NULL, key = 3.2, avail = NULL) {
  n <- length(labels)
  if (!n) return(list(ncol = 1L, lines = 0))
  w <- max(graphics::strwidth(as.character(labels), units = "inches", cex = cex)) + key * graphics::par("csi") * cex
  # the legend is centred on the panel: unequal side margins take twice their difference from the width it can use
  mai <- graphics::par("mai")
  avail <- (if (is.null(avail)) graphics::par("fin")[1L] - abs(mai[2L] - mai[4L]) else avail) * 0.95
  nc <- if (is.null(ncol)) max(1L, min(n, floor(avail / w), 4L)) else min(n, ncol)
  if (is.null(ncol) && n <= 4L && n * w <= avail) nc <- n
  list(ncol = as.integer(nc), lines = ceiling(n / nc) * 1.15 * cex + 0.6)
}

# opens the margins of a base figure: room for the axis title, the legend (below the panel, or above it between the panel and the title
# when legend_at = "above") and the caption; the title and the subtitle take the top margin by their number of lines. Returns the old
# par, to be restored with on.exit(par(op)).
.sx_base_margins <- function(lb, legend = NULL, legend_cex = 0.8, legend_ncol = NULL, legend_at = c("below", "above"),
                             left = 4.6, right = 1, bottom = 4.4, top = 1.2) {
  legend_at <- match.arg(legend_at)
  plan <- .sx_legend_plan(legend, legend_cex, legend_ncol, avail = graphics::par("fin")[1L] - abs(left - right) * graphics::par("csi"))
  cap <- if (is.null(lb$caption) || !nzchar(lb$caption)) character() else .sx_cap_wrap(lb$caption)
  sub <- if (is.null(lb$sub) || !nzchar(lb$sub)) character() else
    .gs_wrap(lb$sub, .sx_line_chars(graphics::par("fin")[1L] - (left + right) * graphics::par("csi")))
  top <- top + (if (!is.null(lb$title) && nzchar(lb$title)) 1.6 else 0) + 0.9 * length(sub) + (if (legend_at == "above") plan$lines else 0)
  bottom <- bottom + (if (legend_at == "below") plan$lines else 0) + (if (length(cap)) 0.85 * length(cap) + 0.9 else 0)
  graphics::par(mar = c(bottom, left, top, right))
}

# lines of the top margin that the name of a single panel takes (argument top of .sx_base_margins(), argument panel of .sx_decorate())
.sx_panel_lines <- 1.4

# title, subtitle (wrapped) and caption (under the axis title, above a legend placed below, left-aligned) of a base figure after the plot is drawn
.sx_decorate <- function(lb, legend = NULL, legend_cex = 0.8, legend_ncol = NULL, legend_at = c("below", "above"), bottom = 4.4, panel = "") {
  legend_at <- match.arg(legend_at)
  plan <- .sx_legend_plan(legend, legend_cex, legend_ncol)
  up <- if (legend_at == "above") plan$lines else 0
  if (nzchar(panel)) { graphics::mtext(panel, side = 3, line = 0.3 + up, cex = 0.9); up <- up + .sx_panel_lines }      # the name of the panel, below the subtitle
  sub <- if (is.null(lb$sub) || !nzchar(lb$sub)) character() else .gs_wrap(lb$sub, .sx_line_chars(graphics::par("pin")[1L])); ns <- length(sub)
  .sx_title(lb$title, line = 0.9 * ns + 1.0 + up, cex.main = 1.05)
  for (i in seq_len(ns)) graphics::mtext(sub[i], side = 3, line = 0.9 * (ns - i) + 0.2 + up, cex = 0.8)
  cap <- if (is.null(lb$caption) || !nzchar(lb$caption)) character() else .sx_cap_wrap(lb$caption)
  if (length(cap)) {
    base <- bottom                                   # the legend below the panel is anchored at the foot of the figure, the caption above it
    for (i in seq_along(cap)) graphics::mtext(cap[i], side = 1, line = base + 0.85 * (i - 1) + 0.6, adj = 0, cex = 0.7, col = "grey25")
  }
  invisible(NULL)
}

# the legend below the panel, centred, in as many columns as fit; `...` as in legend() (col, lty, lwd, pch, fill, ...)
.sx_legend_below <- function(legend, ..., cex = 0.8, ncol = NULL) {
  if (!length(legend)) return(invisible(NULL))
  plan <- .sx_legend_plan(legend, cex, ncol)
  graphics::legend("bottom", legend = legend, inset = .gs_legend_inset(), xpd = NA, ncol = plan$ncol, bty = "n", cex = cex, ...)
}

# the legend above the panel, centred, between the panel and the title
.sx_legend_above <- function(legend, ..., cex = 0.8, ncol = NULL) {
  if (!length(legend)) return(invisible(NULL))
  plan <- .sx_legend_plan(legend, cex, ncol)
  usr <- graphics::par("usr"); ylog <- graphics::par("ylog"); xlog <- graphics::par("xlog")
  inv <- function(v, lg) if (lg) 10^v else v
  h <- graphics::legend("topleft", legend = legend, ncol = plan$ncol, bty = "n", cex = cex, plot = FALSE, ...)$rect$h
  ytop <- usr[4L] + h + 0.012 * (usr[4L] - usr[3L])
  graphics::legend(x = inv(mean(usr[1:2]), xlog), y = inv(ytop, ylog), xjust = 0.5, yjust = 1, legend = legend, xpd = NA, ncol = plan$ncol, bty = "n",
                   cex = cex, ...)
}

# ggplot2: the same texts, and the legend below the panel
.sx_gg_texts <- function(g, lb, legend_below = TRUE) {
  g <- g + ggplot2::labs(x = lb$xlab, y = lb$ylab, title = lb$title, subtitle = lb$sub, caption = lb$caption)
  if (legend_below) g <- g + ggplot2::theme(legend.position = "bottom")
  g
}

# ---- figures of several panels (par(mfrow)): the texts and the legend belong to the whole figure, in the outer margins -------------------
# outer margins (lines) for the title, the subtitle, the caption and a legend below the panels; call after par(mfrow = )
.sx_outer_open <- function(lb, legend = NULL, legend_cex = 0.8) {
  plan <- .sx_legend_plan(legend, legend_cex, avail = graphics::par("din")[1L])
  sub <- if (is.null(lb$sub) || !nzchar(lb$sub)) character() else .gs_wrap(lb$sub, 100)
  cap <- if (is.null(lb$caption) || !nzchar(lb$caption)) character() else .gs_wrap(lb$caption, 110)
  # the lines of an outer margin shrink with par("cex"), its texts do not
  top <- ((if (!is.null(lb$title) && nzchar(lb$title)) 1.8 else 0) + 0.95 * length(sub)) * max(1, 1 / graphics::par("cex"))
  if (top > 0) top <- top + 0.3
  bot <- (if (length(cap)) 0.9 * length(cap) + 0.5 else 0) + plan$lines
  graphics::par(oma = c(bot, 0, top, 0))
}

# writes title, subtitle, caption and the legend of the whole figure
.sx_outer_close <- function(lb, legend = NULL, legend_cex = 0.8, ...) {
  plan <- .sx_legend_plan(legend, legend_cex, avail = graphics::par("din")[1L])
  sub <- if (is.null(lb$sub) || !nzchar(lb$sub)) character() else .gs_wrap(lb$sub, 100); ns <- length(sub)
  cap <- if (is.null(lb$caption) || !nzchar(lb$caption)) character() else .gs_wrap(lb$caption, 110)
  k <- max(1, 1 / graphics::par("cex"))
  for (i in seq_len(ns)) graphics::mtext(sub[i], side = 3, outer = TRUE, line = k * 0.95 * (ns - i) + 0.2, cex = 0.8)
  if (!is.null(lb$title) && nzchar(lb$title)) graphics::mtext(lb$title, side = 3, outer = TRUE, line = k * (0.95 * ns + 0.6), font = 2, cex = 1.05)
  for (i in seq_along(cap)) graphics::mtext(cap[i], side = 1, outer = TRUE, line = plan$lines + 0.9 * (i - 1) + 0.4 - 0.2 + 0.4, adj = 0.01, cex = 0.7, col = "grey25")
  if (length(legend)) {
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
    graphics::plot.new()
    graphics::legend("bottom", legend = legend, ncol = plan$ncol, bty = "n", cex = legend_cex, ...)
  }
  invisible(NULL)
}

# ---- a caption for figures whose drawing code is shared by many helpers (designs, power, simulation study) ------------------------------
# written over the finished figure, in absolute inches from the foot of the device, between the axis title and the legend
.sx_caption_lines <- function(txt) strwrap(txt, width = max(30L, as.integer(graphics::par("din")[1L] * 14)))
.sx_caption_overlay <- function(txt, y_in = 0.45) {
  din <- graphics::par("din")
  ln <- .sx_caption_lines(txt)
  op <- graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); on.exit(graphics::par(op))
  graphics::plot.new(); graphics::plot.window(c(0, 1), c(0, 1))
  for (i in seq_along(ln)) graphics::text(0.012, (y_in + 0.14 * (length(ln) - i)) / din[2L], ln[i], adj = c(0, 0.5), cex = 0.7, col = "grey25", xpd = NA)
  invisible(NULL)
}
# layer switches of the shared drawing code: set by the plot methods of the designs (legend, reference lines, intervals, shaded ranges)
.sx_lay <- new.env(parent = emptyenv())
.sx_on <- function(what) !identical(.sx_lay[[what]], FALSE)
.sx_legend <- function(...) if (.sx_on("legend")) {
  a <- list(...); fin <- graphics::par("fin")[1L]; mai <- graphics::par("mai")
  w <- do.call(graphics::legend, c(a, plot = FALSE))$rect$w / diff(graphics::par("usr")[1:2]) * graphics::par("pin")[1L]
  room <- 0.93 * (fin - abs(mai[2L] - mai[4L]))                                                             # centred on the panel
  if (identical(a[[1L]], "bottom") && w > room) a$cex <- (if (is.null(a$cex)) 1 else a$cex) * max(0.6, room / w)      # wider than the figure: smaller letters
  h <- do.call(graphics::legend, a)$rect$h
  .sx_lay$legend_in <- h / diff(graphics::par("usr")[3:4]) * graphics::par("pin")[2L]                 # its height in inches, for the caption above it
}
# bottom margin (lines) of a figure with its axis title on line 2.6, a legend of `rows` rows at the foot and, between them, the caption
.sx_foot_lines <- function(rows = 1, cex = 0.8) {
  if (!.sx_on("legend")) rows <- 0
  cap <- if (is.null(.sx_lay$caption)) 0 else .sx_lay$caption
  max(6.4, 3.8 + (if (rows > 0) (rows + 1) * cex + 0.4 else 0) + (if (cap > 0) 0.7 * cap + 0.4 else 0))
}
.sx_abline <- function(...) if (.sx_on("reference")) graphics::abline(...)
.sx_segi <- function(...) if (.sx_on("interval")) graphics::segments(...)
.sx_polyg <- function(...) if (.sx_on("shade")) graphics::polygon(...)
.sx_plot_caption <- function(caption, draw, layers = list(), y_in = 0.45) {
  .sx_lay$legend_in <- 0
  .sx_lay$caption <- if (is.character(caption) && length(caption) == 1L && !is.na(caption) && nzchar(caption)) length(.sx_caption_lines(caption)) else 0
  for (k in c("legend", "reference", "interval", "shade")) .sx_lay[[k]] <- if (is.null(layers[[k]])) TRUE else isTRUE(layers[[k]])
  on.exit({ for (k in c("legend", "reference", "interval", "shade")) .sx_lay[[k]] <- TRUE; .sx_lay$caption <- 0; .sx_lay$legend_in <- 0 }, add = TRUE)
  r <- withVisible(draw())
  if (!is.null(caption) && !inherits(caption, "sx_auto") && nzchar(caption)) .sx_caption_overlay(caption, if (.sx_lay$legend_in > 0) max(y_in, .sx_lay$legend_in + 0.16) else if (.sx_on("legend")) y_in else min(y_in, 0.12))
  if (r$visible) r$value else invisible(r$value)
}
# ggplot2: the caption and the layer switches, by the kind of layer (reference lines, error bars, ribbons)
.sx_autoplot_caption <- function(caption, g, layers = list()) {
  if (!inherits(g, "ggplot")) return(g)
  drop <- function(cls) g$layers <<- Filter(function(l) !inherits(l$geom, cls), g$layers)
  if (identical(layers$reference, FALSE)) drop(c("GeomHline", "GeomVline", "GeomAbline"))
  if (identical(layers$interval, FALSE)) drop(c("GeomErrorbar", "GeomErrorbarh", "GeomLinerange", "GeomPointrange", "GeomCrossbar"))
  if (identical(layers$shade, FALSE)) drop(c("GeomRibbon", "GeomPolygon", "GeomRect", "GeomArea"))
  if (identical(layers$legend, FALSE)) g <- g + ggplot2::theme(legend.position = "none")
  if (!is.null(caption) && !inherits(caption, "sx_auto") && nzchar(caption)) g <- g + ggplot2::labs(caption = caption)
  g
}

# ---- long labels --------------------------------------------------------------------------------------------------------------------------
# wraps every label to lines of at most `width` characters, breaking after a space or an underscore and cutting a longer word
.sx_wrap_label <- function(s, width) {
  vapply(as.character(s), function(one) {
    words <- unlist(strsplit(one, "(?<=[ _])", perl = TRUE))
    words <- unlist(lapply(words, function(w) if (nchar(w) <= width) w else substring(w, seq(1L, nchar(w), width), seq(width, nchar(w) + width - 1L, width))))
    out <- character(); line <- ""
    for (w in words) {
      if (nzchar(line) && nchar(line) + nchar(sub(" $", "", w)) > width) { out <- c(out, line); line <- "" }
      line <- paste0(line, w)
    }
    paste(sub(" $", "", c(out, line)), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}
# shortens labels to `width` inches by leaving out the middle, so that the start and the end still tell the groups apart
.sx_fit_label <- function(s, width, cex = 1) {
  vapply(as.character(s), function(one) {
    if (graphics::strwidth(one, units = "inches", cex = cex) <= width) return(one)
    for (k in seq(nchar(one) - 4L, 4L)) {
      short <- paste0(substr(one, 1L, ceiling(k / 2)), "...", substr(one, nchar(one) - floor(k / 2) + 1L, nchar(one)))
      if (graphics::strwidth(short, units = "inches", cex = cex) <= width) return(short)
    }
    short
  }, character(1), USE.NAMES = FALSE)
}
# characters per line of a text centred on the current panel (about 13 per inch at the size of a subtitle)
.sx_line_chars <- function(inches) max(30L, min(100L, as.integer(inches * 13)))
# shortens names to `n` characters by leaving out the middle
.sx_short <- function(s, n) {
  s <- as.character(s)
  ifelse(is.na(s) | nchar(s) <= n, s, paste0(substr(s, 1L, ceiling((n - 3L) / 2)), "...", substring(s, nchar(s) - floor((n - 3L) / 2) + 1L)))
}

# the empty frame of a base figure: the arguments given by the user in `...` (for example xlim or ylim) replace those of the package
.sx_canvas <- function(user, ..., .fun = graphics::plot) {
  a <- list(...)
  for (nm in names(user)[nzchar(names(user))]) a[[nm]] <- user[[nm]]
  do.call(.fun, a)
}
# the note under a figure, wrapped to the width of the panel it belongs to (cex 0.7)
.sx_cap_wrap <- function(txt) .gs_wrap(txt, max(30L, min(110L, as.integer(graphics::par("fin")[1L] * 14))))
