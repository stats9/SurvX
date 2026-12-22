# Figures of model_guide() (stage MG2; design note docs/R9_MODEL_GUIDE_DESIGN.md section 5, F-1 to F-5). Each figure is built once as a list of layers
# (lines, bands, marks, numbers at risk) and drawn by a base-graphics and by a ggplot2 renderer, so that both engines show the same figure (project rule 15).
# Sources: F-1 log-cumulative hazard against log time: Latimer (2011), sec. 3.2 and 6 (step 1; TSD 14); F-2 observed and fitted hazards: Rutherford et al. (2020),
# sec. 7 (I; TSD 21); F-3 Kaplan-Meier curve with fitted survival, numbers at risk and the end of follow-up: Latimer (2011), sec. 5 items 4 and 11, Rutherford et al.
# (2020), sec. 4.4; F-4 cumulative incidences of every cause by group, F-5 cause-specific and subdistribution hazard ratios of every cause: Latouche et al. (2013);
# Austin and Fine (2017). Every number is computed by km(), aj(), hazard_np(), parsurv(), csc() or fg(); this file lays them out.

.mgp_what <- c("auto", "loglog", "hazard", "survival", "incidence", "ratios")

# the figures that apply to the question asked
.mgp_check <- function(x, what) {
  one <- c("loglog", "hazard", "survival"); comp <- c("incidence", "ratios")
  late <- .mgp_late_entry(x@call_formula)
  if (what == "auto") what <- if (x@K == 1L) (if (late) "hazard" else if (length(x@fits)) "survival" else "loglog") else "incidence"
  if (late && what %in% c("loglog", "survival"))
    stop("plot(): what = \"", what, "\" uses the Kaplan-Meier curve, which is not available with delayed entry; use what = \"hazard\"", call. = FALSE)
  if (x@K == 1L && what %in% comp)
    stop("plot(): what = \"", what, "\" is a figure of competing events; this guide has one event type: use what = \"loglog\", \"hazard\" or \"survival\"", call. = FALSE)
  if (x@K > 1L && what %in% one)
    stop("plot(): what = \"", what, "\" is a figure of one event type; this guide has competing events: use what = \"incidence\" (cumulative incidence of every cause) ",
         "or \"ratios\" (cause-specific and subdistribution hazard ratios of every cause)", call. = FALSE)
  if (is.null(x@call_data)) stop("plot(): the guide does not hold its data", call. = FALSE)
  if (!is.null(x@call_formula[[2L]]) && identical(x@call_formula[[2L]][[1L]], as.name("Interval")))
    stop("plot(): the figures of a guide need exact or right-censored times, not interval-censored times; use turnbull() for the curve", call. = FALSE)
  what
}

# stairs of a right-continuous step function: the points of its graph
.mgp_stairs <- function(x, ...) {
  n <- length(x); ys <- list(...)
  if (n < 2L) return(c(list(x = x), ys))
  c(list(x = c(x[1L], rep(x[-1L], each = 2L))), lapply(ys, function(y) c(rep(y[-n], each = 2L), y[n])))
}

.mgp_series <- function(name, col, lty, step = FALSE, pch = NA_integer_) data.frame(name = name, col = col, lty = lty, step = step, pch = pch, stringsAsFactors = FALSE)

# the families drawn with the data: those with substantial support (AIC within 2 of the smallest) unless the user names them
.mgp_pick <- function(x, families) {
  fm <- x@families
  if (is.null(fm) || !length(x@fits)) return(character())
  ok <- fm$family[!is.na(fm$aic) & fm$family %in% names(x@fits)]
  if (is.null(families)) {
    sub <- fm$family[!is.na(fm$support) & fm$support == "substantial" & fm$family %in% ok]
    return(if (length(sub)) sub else ok[which.min(fm$aic[match(ok, fm$family)])])
  }
  if (identical(families, "all")) return(ok)
  bad <- setdiff(families, ok)
  if (length(bad)) stop("plot(): families not fitted by the guide: ", paste(bad, collapse = ", "), "; fitted: ", paste(ok, collapse = ", "), call. = FALSE)
  families
}

.mgp_formula_all <- function(x) { f <- x@call_formula; f[[3L]] <- 1; f }
.mgp_grid <- function(x, upper) .sx_seq(.sx_ew("mul", upper, 1 / 300), upper, 200L)

# Event(time, status, entry) on the left-hand side
.mgp_late_entry <- function(f) {
  y <- f[[2L]]
  is.call(y) && !is.null(tryCatch(match.call(Event, y)$entry, error = function(e) NULL))
}

# the numbers at risk at the ticks of the time axis (counts of subjects with time at least the tick)
.mgp_atrisk <- function(time, upto) {
  tk <- pretty(c(0, upto)); tk <- tk[tk >= 0 & .sx_cmp("le", tk, upto)]
  data.frame(time = tk, n = vapply(tk, function(t) sum(.sx_cmp("ge", time, t)), numeric(1)))
}

# F-1: log of the cumulative hazard against log time, Kaplan-Meier by group (Latimer 2011, sec. 3.2, step 1 of sec. 6)
.mgp_loglog <- function(x, show, families) {
  d <- x@call_data; fm <- .mg_group_formula(x@call_formula, d)
  k <- tryCatch(km(fm, d), error = function(e) stop("plot(what = \"loglog\"): ", conditionMessage(e), call. = FALSE))
  g <- names(k@curves); ln <- list(); bd <- list(); sr <- list()
  grouped <- length(g) > 1L
  for (i in seq_along(g)) {
    cv <- k@curves[[i]]; nm <- if (grouped) g[i] else "Kaplan-Meier"
    ok <- cv$time > 0 & .sx_cmp("gt", cv$surv, 0) & .sx_cmp("lt", cv$surv, 1)
    ll <- function(s) .sx_ew("log", .sx_ew("neglog", s))
    ln[[i]] <- data.frame(x = .sx_ew("log", cv$time[ok]), y = ll(cv$surv[ok]), series = nm)
    ob <- ok & is.finite(cv$lower) & is.finite(cv$upper) & .sx_cmp("gt", cv$lower, 0) & .sx_cmp("lt", cv$upper, 1)
    if (any(ob)) bd[[i]] <- data.frame(x = .sx_ew("log", cv$time[ob]), lower = ll(cv$upper[ob]), upper = ll(cv$lower[ob]), series = nm)
    sr[[i]] <- .mgp_series(nm, i, i)
  }
  ser <- do.call(rbind, sr); lines <- do.call(rbind, ln); bands <- if (length(bd)) do.call(rbind, bd) else NULL
  if (show$fitted && "weibull" %in% names(x@fits)) {
    tg <- .sx_seq(min(k@time[k@time > 0]), max(k@time), 100L)
    h <- tryCatch(as.numeric(predict(x@fits$weibull, newdata = .mg_typical(x@call_formula, d), times = tg, type = "cumhaz")[1L, ]), error = function(e) NULL)
    if (!is.null(h)) {
      lines <- rbind(lines, data.frame(x = .sx_ew("log", tg), y = .sx_ew("log", h), series = "Weibull fit"))
      ser <- rbind(ser, .mgp_series("Weibull fit", nrow(ser) + 1L, 2L))
    }
  }
  list(kind = "line", lines = lines, bands = bands, series = ser, vlines = NULL, hlines = NULL, atrisk = NULL, ylim = NULL, clip_bands = TRUE, legend = "bottomright",
       title = "Log cumulative hazard against log time",
       sub = paste0("Kaplan-Meier estimate", if (grouped) paste0(", by ", .mgp_group_name(fm)) else "", "; ", format(length(k@time)), " subjects"),
       xlab = "Time (log scale; the axis shows log of the time)", ylab = "Log cumulative hazard",
       caption = paste0("Straight lines: a Weibull distribution (the slope is its shape; slope 1 is exponential); parallel lines: proportional hazards between groups; ",
                        "lines that bend: a standard family does not fit and a flexible or piecewise model may (Latimer 2011, sec. 3.2 and 6, step 1)",
                        if (show$band) ". Shaded: pointwise confidence band of the Kaplan-Meier curve" else ""))
}
.mgp_group_name <- function(fm) paste(deparse(fm[[3L]]), collapse = "")

# F-2: observed smoothed hazard of all subjects with the fitted hazards of a typical subject (Rutherford et al. 2020, sec. 7 I)
.mgp_hazard <- function(x, show, families) {
  d <- x@call_data; h <- tryCatch(hazard_np(.mgp_formula_all(x), d), error = function(e) stop("plot(what = \"hazard\"): ", conditionMessage(e), call. = FALSE))
  hz <- h@hazard[[1L]]
  maxt <- max(h@time); upto <- max(maxt, x@horizon)
  ln <- data.frame(x = hz$time, y = hz$hazard, series = "Observed (smoothed)")
  bands <- if (show$band && all(c("lower", "upper") %in% names(hz))) data.frame(x = hz$time, lower = hz$lower, upper = hz$upper, series = "Observed (smoothed)") else NULL
  ser <- .mgp_series("Observed (smoothed)", 1L, 1L)
  fam <- if (show$fitted) .mgp_pick(x, families) else character()
  tg <- .mgp_grid(x, upto); nd <- .mg_typical(x@call_formula, d)
  for (j in seq_along(fam)) {
    v <- tryCatch(as.numeric(predict(x@fits[[fam[j]]], newdata = nd, times = tg, type = "hazard")[1L, ]), error = function(e) NULL)
    if (is.null(v)) next
    ln <- rbind(ln, data.frame(x = tg, y = v, series = fam[j])); ser <- rbind(ser, .mgp_series(fam[j], j + 1L, j + 1L))
  }
  vl <- if (show$followup && .sx_cmp("gt", upto, maxt)) data.frame(x = maxt, label = "end of follow-up") else NULL
  list(kind = "line", lines = ln, bands = bands, series = ser, vlines = vl, hlines = NULL, atrisk = NULL, ylim = c(0, NA), legend = "bottomright",
       title = "Observed and fitted hazard",
       sub = paste0("Observed: kernel-smoothed hazard of all subjects; fitted: ", if (length(fam)) paste(fam, collapse = ", ") else "no family", " at typical covariate values"),
       xlab = "Time", ylab = "Hazard (events per unit time)",
       caption = paste0("A fitted hazard should follow the observed one where many subjects are at risk and its shape (rising, falling, bathtub) should be plausible beyond the data (Rutherford et al. 2020, sec. 7 I). ",
                        "The observed curve is for all subjects and the fitted curves for a typical subject: they agree when the covariates have little effect",
                        if (show$band && !is.null(bands)) ". Shaded: confidence band of the observed hazard" else ""))
}

# F-3: Kaplan-Meier curve with the fitted survival to the horizon, the end of follow-up and the numbers at risk (Latimer 2011, sec. 5 items 4 and 11)
.mgp_survival <- function(x, show, families) {
  d <- x@call_data; k <- tryCatch(km(.mgp_formula_all(x), d), error = function(e) stop("plot(what = \"survival\"): ", conditionMessage(e), call. = FALSE))
  cv <- k@curves[[1L]]; maxt <- max(k@time); upto <- max(maxt, x@horizon)
  ext <- function(v) if (.sx_cmp("lt", max(cv$time), maxt)) c(v, v[length(v)]) else v      # the curve runs on, flat, to the last observation (censored or not)
  st <- .mgp_stairs(ext(c(0, cv$time)), ext(c(1, cv$surv)), ext(c(1, cv$lower)), ext(c(1, cv$upper)))
  if (.sx_cmp("lt", max(cv$time), maxt)) st$x[length(st$x)] <- maxt
  ln <- data.frame(x = st$x, y = st[[2L]], series = "Kaplan-Meier")
  bands <- if (show$band) { ok <- is.finite(st[[3L]]) & is.finite(st[[4L]]); data.frame(x = st$x[ok], lower = st[[3L]][ok], upper = st[[4L]][ok], series = "Kaplan-Meier") } else NULL
  ser <- .mgp_series("Kaplan-Meier", 1L, 1L, step = TRUE)
  fam <- if (show$fitted) .mgp_pick(x, families) else character()
  tg <- c(0, .mgp_grid(x, upto)); nd <- .mg_typical(x@call_formula, d)
  for (j in seq_along(fam)) {
    v <- tryCatch(as.numeric(predict(x@fits[[fam[j]]], newdata = nd, times = tg, type = "survival")[1L, ]), error = function(e) NULL)
    if (is.null(v)) next
    ln <- rbind(ln, data.frame(x = tg, y = v, series = fam[j])); ser <- rbind(ser, .mgp_series(fam[j], j + 1L, j + 1L))
  }
  vl <- if (show$followup) rbind(data.frame(x = maxt, label = "end of follow-up"),
                                  if (.sx_cmp("gt", x@horizon, maxt)) data.frame(x = x@horizon, label = "horizon")) else NULL
  list(kind = "line", lines = ln, bands = bands, series = ser, vlines = vl, hlines = NULL, atrisk = if (show$atrisk) .mgp_atrisk(k@time, maxt) else NULL,
       ylim = c(0, 1), legend = "topright", title = "Survival: Kaplan-Meier curve and fitted extrapolations",
       sub = paste0("Kaplan-Meier of all subjects", if (length(fam)) paste0("; fitted: ", paste(fam, collapse = ", "), " at typical covariate values") else ""),
       xlab = "Time", ylab = "Survival probability",
       caption = paste0("Beyond the end of follow-up the curves are extrapolations: the data do not choose between them and their plausibility must come from outside the data ",
                        "(Latimer 2011, sec. 5 items 4 and 11; Rutherford et al. 2020, sec. 4.4). Few subjects remain at risk in the tail, as the numbers at risk show",
                        if (show$band) ". Shaded: pointwise confidence band of the Kaplan-Meier curve" else ""))
}

# F-4: cumulative incidence of every cause, by group (Latouche et al. 2013)
.mgp_incidence <- function(x, show, families) {
  d <- x@call_data; fm <- .mg_group_formula(x@call_formula, d)
  a <- tryCatch(aj(fm, d), error = function(e) stop("plot(what = \"incidence\"): ", conditionMessage(e), call. = FALSE))
  g <- names(a@curves); grouped <- length(g) > 1L; K <- x@K
  ln <- list(); bd <- list(); sr <- list()
  for (i in seq_along(g)) for (c in seq_len(K)) {
    cv <- a@curves[[i]]; nm <- paste0("cause ", c, if (grouped) paste0(", ", g[i]) else "")
    st <- .mgp_stairs(c(0, cv$time), c(0, cv[[paste0("cif.", c)]]), c(0, cv[[paste0("lower.", c)]]), c(0, cv[[paste0("upper.", c)]]))
    ln[[length(ln) + 1L]] <- data.frame(x = st$x, y = st[[2L]], series = nm)
    if (show$band) { ok <- is.finite(st[[3L]]) & is.finite(st[[4L]]); bd[[length(bd) + 1L]] <- data.frame(x = st$x[ok], lower = st[[3L]][ok], upper = st[[4L]][ok], series = nm) }
    sr[[length(sr) + 1L]] <- .mgp_series(nm, c, i, step = TRUE)
  }
  list(kind = "line", lines = do.call(rbind, ln), bands = if (length(bd)) do.call(rbind, bd) else NULL, series = do.call(rbind, sr), vlines = NULL, hlines = NULL, atrisk = NULL,
       ylim = c(0, NA), cap_one = TRUE, legend = "bottomright", title = "Cumulative incidence of every cause",
       sub = paste0("Aalen-Johansen estimate", if (grouped) paste0(", by ", .mgp_group_name(fm)) else "", "; colour: cause", if (grouped) ", line type: group" else ""),
       xlab = "Time", ylab = "Cumulative incidence",
       caption = paste0("Read the causes together: a covariate can raise the incidence of one cause only because it lowers another (Latouche et al. 2013). ",
                        "One minus the Kaplan-Meier curve of a cause would overestimate its incidence (Austin et al. 2016)",
                        if (show$band) ". Shaded: pointwise confidence band" else ""))
}

# F-5: cause-specific and subdistribution hazard ratios of every cause for every term (Latouche et al. 2013; Austin and Fine 2017)
.mgp_ratios <- function(x, show, families) {
  d <- x@call_data; f <- x@call_formula; K <- x@K
  if (!length(x@profile) || x@profile$value[x@profile$item == "coefficients"] == 0)
    stop("plot(what = \"ratios\"): the formula has no covariates, so there is no ratio to show", call. = FALSE)
  fits <- tryCatch(c(list(csc(f, d)), lapply(seq_len(K), function(k) fg(f, d, cause = k))), error = function(e) stop("plot(what = \"ratios\"): ", conditionMessage(e), call. = FALSE))
  tabs <- list()
  e1 <- estimates(fits[[1L]]); e1 <- e1[e1$role == "beta", , drop = FALSE]
  for (c in seq_len(K)) { r <- e1[e1$cause == c, , drop = FALSE]; if (nrow(r)) tabs[[length(tabs) + 1L]] <- data.frame(term = r$term, est = r$exp_estimate, lo = r$exp_lower, hi = r$exp_upper, series = paste0("cause-specific, cause ", c), col = c, pch = 16L) }
  for (c in seq_len(K)) { r <- estimates(fits[[c + 1L]]); r <- r[r$role == "beta", , drop = FALSE]
    if (nrow(r)) tabs[[length(tabs) + 1L]] <- data.frame(term = r$term, est = r$exp_estimate, lo = r$exp_lower, hi = r$exp_upper, series = paste0("subdistribution, cause ", c), col = c, pch = 17L) }
  tb <- do.call(rbind, tabs)
  ser <- unique(tb[, c("series", "col", "pch")]); names(ser)[1L] <- "name"; ser$lty <- ifelse(startsWith(ser$name, "cause-specific"), 1L, 2L); ser$step <- FALSE
  list(kind = "ratio", points = tb, series = ser[, c("name", "col", "lty", "step", "pch")], terms = unique(tb$term), lines = NULL, bands = NULL, vlines = NULL, hlines = NULL, atrisk = NULL,
       title = "Hazard ratios of every cause", sub = "Cause-specific (solid, circle) and subdistribution (dashed, triangle) hazard ratios with confidence intervals; colour: cause",
       xlab = "Hazard ratio (log scale)", ylab = "",
       caption = paste0("A ratio above 1 raises the rate; for the subdistribution ratio it raises the incidence in direction, its size only approximately (Austin and Fine 2017). ",
                        "Report both and read them together: the cause-specific ratios of the other causes explain why the incidence of the cause of interest moves (Latouche et al. 2013)"))
}

.mgp_show <- function(band, fitted, followup, atrisk) list(band = isTRUE(band), fitted = isTRUE(fitted), followup = isTRUE(followup), atrisk = isTRUE(atrisk))

.mgp_data <- function(x, what, show, families) {
  p <- switch(what, loglog = .mgp_loglog(x, show, families), hazard = .mgp_hazard(x, show, families), survival = .mgp_survival(x, show, families),
              incidence = .mgp_incidence(x, show, families), ratios = .mgp_ratios(x, show, families))
  p$what <- what
  p
}

# colours, line types and widths: the palette of the package unless the user gives them; the same for both engines
.mgp_style <- function(p, col, lty, lwd, legend, reference) {
  s <- p$series; K <- nrow(s)
  cols <- if (is.null(col)) .roc_col[(s$col - 1L) %% 6L + 1L] else rep_len(col, K)
  ltys <- if (is.null(lty)) (s$lty - 1L) %% 6L + 1L else rep_len(lty, K)
  list(col = stats::setNames(cols, s$name), lty = stats::setNames(ltys, s$name), pch = stats::setNames(s$pch, s$name), lwd = lwd, legend = isTRUE(legend), reference = isTRUE(reference))
}

.mgp_ylim <- function(p) {
  # a band that runs far beyond the curves (few subjects at risk) is clipped by the panel, not allowed to set the limits, for the log-cumulative hazard
  y <- if (isTRUE(p$clip_bands)) p$lines$y else c(p$lines$y, p$bands$lower, p$bands$upper); y <- y[is.finite(y)]
  r <- if (is.null(p$ylim)) range(y) else c(if (is.na(p$ylim[1L])) min(y) else p$ylim[1L], if (is.na(p$ylim[2L])) max(y) else p$ylim[2L])
  if (isTRUE(p$cap_one)) r[2L] <- min(1, r[2L])
  if (isTRUE(p$clip_bands)) r <- r + c(-1, 1) * 0.05 * diff(r)
  r
}

.mgp_base <- function(p, st, lb, ...) {
  cap <- if (is.null(lb$caption)) character() else strwrap(lb$caption, 100L)
  nar <- 0L
  sub <- .gs_wrap(lb$sub, 100L)
  nm <- p$series$name
  below <- p$kind != "ratio" && st$legend && nrow(p$series) > 1L                      # curves: the legend sits below the panel, never over a curve
  leg_plan <- if (below) .sx_legend_plan(nm, 0.8) else list(lines = 0)
  op <- graphics::par(mar = c(5 + 0.9 * nar + 0.8 * length(cap) + leg_plan$lines, if (p$kind == "ratio") 9 else 4.4, 3.4 + 0.8 * max(0, length(sub) - 1L), 1)); on.exit(graphics::par(op))
  str_or <- function(v) if (is.null(v)) "" else v
  if (p$kind == "ratio") {
    tb <- p$points; terms <- p$terms; T <- length(terms); S <- nrow(p$series)
    off <- if (S > 1L) seq(-0.3, 0.3, length.out = S) else 0
    tb$y <- match(tb$term, terms) + off[match(tb$series, nm)]
    xr <- range(c(tb$lo, tb$hi, 1), finite = TRUE)
    .sx_canvas(list(...), NA, xlim = xr, ylim = c(T + 0.5, 0.5 - if (st$legend) 1.4 else 0), log = "x", yaxt = "n", xlab = str_or(lb$xlab), ylab = "")
    graphics::axis(2, at = seq_len(T), labels = terms, las = 1, tick = FALSE)
    if (st$reference) graphics::abline(v = 1, lty = 3, col = "grey50")
    if (p$show$band) graphics::segments(tb$lo, tb$y, tb$hi, tb$y, col = st$col[tb$series], lty = st$lty[tb$series], lwd = st$lwd)
    graphics::points(tb$est, tb$y, col = st$col[tb$series], pch = st$pch[tb$series], cex = 1.1)
    if (st$legend) graphics::legend("top", nm, col = st$col, lty = st$lty, pch = st$pch, lwd = st$lwd, bty = "n", cex = 0.75, ncol = 2)
  } else {
    xr <- range(c(p$lines$x, p$bands$x), finite = TRUE)
    yl <- .mgp_ylim(p); yp <- if (is.null(p$atrisk)) yl else c(yl[1L] - 0.16 * diff(yl), yl[2L])   # the numbers at risk sit below the curves, inside the panel
    .sx_canvas(list(...), NA, xlim = xr, ylim = yp, yaxt = "n", xlab = str_or(lb$xlab), ylab = str_or(lb$ylab))
    ty <- pretty(yl); graphics::axis(2, at = ty[ty >= yl[1L] & ty <= yl[2L]])
    if (!is.null(p$bands)) for (s in nm) { b <- p$bands[p$bands$series == s, , drop = FALSE]
      if (nrow(b)) graphics::polygon(c(b$x, rev(b$x)), c(b$lower, rev(b$upper)), col = grDevices::adjustcolor(st$col[[s]], alpha.f = max(0.06, 0.15 / sqrt(nrow(p$series)))), border = NA) }
    if (!is.null(p$vlines)) { graphics::abline(v = p$vlines$x, lty = 3, col = "grey40")
      graphics::text(p$vlines$x, yp[1L] + (if (is.null(p$atrisk)) 0 else 0.17 * diff(yl)), p$vlines$label, adj = c(0, -0.4), cex = 0.7, col = "grey30", srt = 90) }
    for (s in nm) { l <- p$lines[p$lines$series == s, , drop = FALSE]; graphics::lines(l$x, l$y, col = st$col[[s]], lty = st$lty[[s]], lwd = st$lwd) }
    if (below) .sx_legend_below(nm, col = st$col, lty = st$lty, lwd = st$lwd, cex = 0.8)
    if (!is.null(p$atrisk)) {
      yy <- yl[1L] - 0.09 * diff(yl)
      graphics::text(p$atrisk$time, yy, format(p$atrisk$n), cex = 0.75, col = "grey25", xpd = NA)
      graphics::text(xr[1L] - 0.04 * diff(xr), yy, "At risk", adj = 1, cex = 0.75, col = "grey25", xpd = NA)
    }
  }
  base <- 3.6 + 0.9 * nar
  for (i in seq_along(cap)) graphics::mtext(cap[i], side = 1, line = base + 0.8 * i, cex = 0.62, col = "grey30", adj = 0)
  .sx_title(lb$title, line = 1.6 + 0.8 * max(0, length(sub) - 1L))
  for (i in seq_along(sub)) graphics::mtext(sub[i], side = 3, line = 0.4 + 0.8 * (length(sub) - i), cex = 0.75, col = "grey30")
  invisible(NULL)
}

.mgp_gg <- function(p, st, lb) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  gg <- function(nm) getExportedValue("ggplot2", nm); aes <- gg("aes")
  nm <- p$series$name; width <- .sx_ew("mul", st$lwd, 0.45)
  cap <- if (!is.null(lb$caption)) paste(strwrap(lb$caption, 85), collapse = "\n")
  sub <- if (!is.null(lb$sub)) paste(strwrap(lb$sub, 80), collapse = "\n")
  if (p$kind == "ratio") {
    tb <- p$points; terms <- p$terms; S <- length(nm)
    off <- if (S > 1L) seq(-0.3, 0.3, length.out = S) else 0
    tb$y <- match(tb$term, terms) + off[match(tb$series, nm)]; tb$series <- factor(tb$series, levels = nm)
    o <- gg("ggplot")(tb, aes(x = .data$est, y = .data$y, colour = .data$series, shape = .data$series, linetype = .data$series)) +
      (if (st$reference) gg("geom_vline")(xintercept = 1, linetype = 3, colour = "grey50")) +
      (if (p$show$band) gg("geom_segment")(aes(x = .data$lo, xend = .data$hi, yend = .data$y), linewidth = width)) +
      gg("geom_point")(size = 2.2) + gg("scale_x_log10")() + gg("scale_y_reverse")(breaks = seq_along(terms), labels = terms) +
      gg("scale_shape_manual")(values = stats::setNames(st$pch, nm), name = NULL) + gg("scale_linetype_manual")(values = stats::setNames(st$lty, nm), name = NULL)
  } else {
    l <- p$lines; l$series <- factor(l$series, levels = nm)
    o <- gg("ggplot")(l, aes(x = .data$x, y = .data$y, colour = .data$series, linetype = .data$series))
    if (!is.null(p$bands)) { b <- p$bands; b$series <- factor(b$series, levels = nm)
      o <- o + gg("geom_ribbon")(data = b, mapping = aes(x = .data$x, ymin = .data$lower, ymax = .data$upper, fill = .data$series, group = .data$series), inherit.aes = FALSE, alpha = max(0.06, 0.15 / sqrt(length(nm)))) +
        gg("scale_fill_manual")(values = st$col, guide = "none") }
    yl <- .mgp_ylim(p); yp <- if (is.null(p$atrisk)) yl else c(yl[1L] - 0.16 * diff(yl), yl[2L])
    if (!is.null(p$vlines)) o <- o + gg("geom_vline")(xintercept = p$vlines$x, linetype = 3, colour = "grey40") +
        gg("annotate")("text", x = p$vlines$x, y = yp[1L] + (if (is.null(p$atrisk)) 0 else 0.17 * diff(yl)), label = p$vlines$label, angle = 90, vjust = -0.4, hjust = 0, size = 2.6, colour = "grey30")
    o <- o + gg("geom_path")(linewidth = width) + gg("scale_linetype_manual")(values = stats::setNames(st$lty, nm), name = NULL)
    ty <- pretty(yl); ty <- ty[ty >= yl[1L] & ty <= yl[2L]]
    if (!is.null(p$atrisk)) {
      yy <- yl[1L] - 0.09 * diff(yl); xr <- range(c(p$lines$x, p$bands$x), finite = TRUE)
      o <- o + gg("annotate")("text", x = p$atrisk$time, y = yy, label = format(p$atrisk$n), size = 2.9, colour = "grey25") +
        gg("annotate")("text", x = xr[1L] - 0.04 * diff(xr), y = yy, label = "At risk", hjust = 1, size = 2.9, colour = "grey25")
    }
    o <- o + gg("scale_y_continuous")(breaks = ty) + (if (!is.null(p$atrisk)) gg("scale_x_continuous")(breaks = p$atrisk$time)) + gg("coord_cartesian")(ylim = yp, clip = if (is.null(p$atrisk)) "on" else "off")
  }
  o + gg("scale_colour_manual")(values = st$col, name = NULL) + gg("labs")(title = lb$title, subtitle = sub, x = lb$xlab, y = lb$ylab, caption = cap) +
    gg("theme_minimal")(base_size = 12) + gg("theme")(legend.position = if (st$legend && length(nm) > 1L) "bottom" else "none", plot.caption = gg("element_text")(hjust = 0, size = 8, colour = "grey30"),
                                                       plot.margin = gg("margin")(8, 10, 8, 18)) +
    # long series names: one column of the legend, so that no entry leaves the figure
    (if (length(nm) > 1L && max(nchar(nm)) > 40L) gg("guides")(colour = gg("guide_legend")(ncol = 1L), linetype = gg("guide_legend")(ncol = 1L)))
}

.mgp_prepare <- function(x, what, title, subtitle, xlab, ylab, caption, band, fitted, followup, atrisk, families, col, lty, lwd, legend, reference) {
  what <- match.arg(what, .mgp_what)
  what <- .mgp_check(x, what)
  p <- .mgp_data(x, what, .mgp_show(band, fitted, followup, atrisk), families)
  p$show <- .mgp_show(band, fitted, followup, atrisk)
  if (!inherits(caption, "sx_auto")) p$caption <- caption
  lb <- .sx_override(p[c("title", "sub", "xlab", "ylab")], title, subtitle, xlab, ylab)
  lb$caption <- p$caption
  list(p = p, lb = lb, st = .mgp_style(p, col, lty, lwd, legend, reference))
}

S7::method(plot, SurvXModelGuide) <- function(x, what = "auto", title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                                              band = TRUE, fitted = TRUE, followup = TRUE, atrisk = TRUE, families = NULL, legend = TRUE, reference = TRUE,
                                              col = NULL, lty = NULL, lwd = 2, ...) {
  .sx_check_args()
  z <- .mgp_prepare(x, what, title, subtitle, xlab, ylab, caption, band, fitted, followup, atrisk, families, col, lty, lwd, legend, reference)
  .mgp_base(z$p, z$st, z$lb, ...)
  invisible(x)
}

S7::method(.autoplot_generic, SurvXModelGuide) <- function(object, what = "auto", title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                                                           band = TRUE, fitted = TRUE, followup = TRUE, atrisk = TRUE, families = NULL, legend = TRUE, reference = TRUE,
                                                           col = NULL, lty = NULL, lwd = 2, ...) {
  z <- .mgp_prepare(object, what, title, subtitle, xlab, ylab, caption, band, fitted, followup, atrisk, families, col, lty, lwd, legend, reference)
  .mgp_gg(z$p, z$st, z$lb)
}
