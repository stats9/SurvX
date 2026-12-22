# ggplot2 engines of the figures that are drawn by their own base code (R9 step S8, project rule 15). Each figure is described in the
# layer form of the forest figures (`.fig()`, `.fl()`) and drawn by `.rf_gg()`, so that texts, layer switches, colours, line types and
# widths behave as in the other figures of the package. Layout code only: every number comes from the same core calls as the base figure.

# switches: named logicals (FALSE leaves the layer out); only the layers present in the figure can be hidden
.sx_gg <- function(fig, title, subtitle, xlab, ylab, caption, off = list(), col = NULL, lty = NULL, lwd = 2) {
  present <- unlist(lapply(fig$layers, `[[`, "name"))
  hide <- names(off)[vapply(off, isFALSE, logical(1))]
  hide <- unique(hide[hide %in% c(present, "legend")])
  .rf_gg(.rf_adjust(fig, title, subtitle, xlab, ylab, caption, if (length(hide)) hide), col %||% fig$col, lty %||% fig$lty, lwd)
}
.sx_with <- function(fig, col = NULL, lty = NULL) { fig$col <- col; fig$lty <- lty; fig }
# the corners of a right-continuous step function, for bands around step curves
.sx_stair_x <- function(t) if (length(t) > 1L) rep(t, each = 2L)[-1L] else t
.sx_stair_y <- function(v) if (length(v) > 1L) utils::head(rep(v, each = 2L), -1L) else v
.sx_rbind <- function(l) do.call(rbind, l)

# ---- Kaplan-Meier -------------------------------------------------------------------------------------------------------------------------
.km_autoplot <- function(object, conf.int = length(object@curves) == 1L, risk.table = TRUE, legend = TRUE, mark.times = NULL, percent = FALSE,
                         median = FALSE, censor.marks = TRUE, labels = NULL, col = NULL, lty = 1, lwd = 2, title = .sx_auto,
                         subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, xlim = NULL, ylim = c(0, 1), ...) {
  x <- object; cv <- x@curves; ng <- length(cv); keys <- if (is.null(labels)) names(cv) else rep_len(labels, ng)
  one <- function(v) rep(v, ng)
  xr <- xlim %||% c(0, max(x@time))
  curves <- .sx_rbind(lapply(seq_len(ng), function(g) data.frame(x = c(0, cv[[g]]$time), y = c(1, cv[[g]]$surv), group = keys[g])))
  layers <- list()
  if (isTRUE(conf.int)) layers <- list(.fl("ribbon", .sx_rbind(lapply(seq_len(ng), function(g) {
    s <- cv[[g]]
    lo <- c(1, s$lower); hi <- c(1, s$upper); k <- is.finite(lo) & is.finite(hi)
    data.frame(x = .sx_stair_x(c(0, s$time)[k]), lo = .sx_stair_y(lo[k]), hi = .sx_stair_y(hi[k]), group = keys[g])
  })), "band", alpha = 0.15))
  layers <- c(layers, list(.fl("step", curves)))
  if (isTRUE(censor.marks)) {
    cens <- .sx_rbind(lapply(seq_len(ng), function(g) {
      s <- cv[[g]]; t0 <- s$time[s$n.event == 0]
      if (!length(t0)) NULL else data.frame(x = t0, y = .step_at(s$time, s$surv, t0, 1), group = keys[g])
    }))
    if (!is.null(cens)) layers <- c(layers, list(.fl("point", cens, "censor.marks", size = 0.5)))
  }
  if (length(mark.times)) {
    mk <- .sx_rbind(lapply(seq_len(ng), function(g) {
      v <- .step_at(cv[[g]]$time, cv[[g]]$surv, mark.times, 1)
      data.frame(x = mark.times, y = v, label = if (percent) sprintf("%.1f%%", .sx_pct(v)) else sprintf("%.3f", v), group = keys[g], pos = 3L)
    }))
    layers <- c(layers, list(.fl("vline", data.frame(x = mark.times), "reference", colour = "grey65", lty = 3), .fl("point", mk), .fl("text", mk, size = 0.9)))
  }
  if (isTRUE(median)) {
    md <- x@counts$median; k <- which(is.finite(md))
    if (length(k)) layers <- c(layers, list(.fl("seg", data.frame(x = c(one(xr[1L])[k], md[k]), y = rep(0.5, 2L * length(k)),
                                                                  xend = c(md[k], md[k]), yend = c(rep(0.5, length(k)), rep(0, length(k))),
                                                                  group = rep(keys[k], 2L)), "median", lty = 3)))
  }
  ticks <- c(0, 0.25, 0.5, 0.75, 1)
  ylabs <- if (percent) paste0(100 * ticks, "%") else format(ticks)
  if (isTRUE(risk.table)) {
    at <- pretty(xr); at <- at[at >= xr[1L] & at <= xr[2L]]
    rows <- -0.04 - 0.07 * seq_len(ng)
    groups <- if (ng > 1L) factor(x@group, levels = names(cv)) else NULL
    rt <- .sx_rbind(lapply(seq_len(ng), function(g)
      data.frame(x = at, y = rows[g], label = as.character(.sx_n_at_risk(if (is.null(groups)) x@time else x@time[groups == names(cv)[g]], at)),
                 group = keys[g], pos = NA_integer_)))
    rt$pos <- NULL
    rt$y <- rep(rows, each = length(at))
    layers <- c(layers, list(.fl("text", transform(rt, pos = 3L), "risk.table", size = 0.9)))
    ticks <- c(rev(rows), ticks); ylabs <- c(rev(if (ng > 1L) ifelse(nchar(keys) > 28L, paste0(substr(keys, 1L, 13L), "...", substring(keys, nchar(keys) - 11L)), keys) else "At risk"), ylabs)
  }
  fig <- .fig(layers, NULL, paste0("Kaplan-Meier estimate of the survival probability",
                                   if (isTRUE(conf.int)) paste0(", ", format(100 * x@level), "% pointwise intervals") else "",
                                   if (isTRUE(risk.table)) "; numbers at risk below the curves" else ""),
              "Time", "Survival probability", groups = keys, yat = list(at = ticks, labels = ylabs))
  w <- .sx_ew("sub", xr[2L], xr[1L])                                       # room for the first and last number at risk
  fig$xlim <- if (isTRUE(risk.table)) .sx_ew("add", xr, .sx_ew("mul", w, c(-0.03, 0.03))) else xr
  fig$ylim <- c(if (isTRUE(risk.table)) min(ticks) - 0.03 else ylim[1L], ylim[2L] + 0.02)
  fig$yat_title <- TRUE
  .sx_gg(.sx_with(fig, col %||% rep_len(.okabe_ito, ng), rep_len(lty, ng)), title, subtitle, xlab, ylab, caption, list(legend = legend), lwd = lwd)
}

# ---- Cox model ----------------------------------------------------------------------------------------------------------------------------
.cox_autoplot <- function(object, newdata = NULL, times = NULL, legend = TRUE, labels = NULL, col = NULL, lty = 1, lwd = 2, title = .sx_auto,
                          subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object
  .no_tt(x, "autoplot()")
  if (is.null(times)) times <- sort(unique(c(0, x@time[x@status == 1L], max(x@time))))
  P <- stats::predict(x, newdata = newdata, times = times, type = "survival")
  if (is.null(newdata)) P <- matrix(.sx_colmeans(P), 1L)
  n <- nrow(P)
  if (is.null(labels)) labels <- if (!is.null(rownames(newdata))) rownames(newdata) else if (n > 1L) paste("profile", seq_len(n)) else "average"
  d <- data.frame(x = rep(times, n), y = as.double(t(P)), group = rep(labels, each = length(times)))
  fig <- .fig(list(.fl("step", d)), NULL, if (is.null(newdata)) "Cox model: survival averaged over the subjects of the sample (Breslow baseline)"
                                          else "Cox model: predicted survival at the given covariate values (Breslow baseline)",
              "Time", "Survival probability", groups = labels)
  fig$ylim <- c(0, 1); fig$xlim <- c(0, max(times))
  .sx_gg(.sx_with(fig, col %||% rep_len(.okabe_ito, n), rep_len(lty, n)), title, subtitle, xlab, ylab, caption, list(legend = legend), lwd = lwd)
}

# ---- cure model, Turnbull -----------------------------------------------------------------------------------------------------------------
.cure_autoplot <- function(object, times = NULL, col = "#0072B2", lwd = 2, legend = TRUE, reference = TRUE, title = .sx_auto,
                           subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object
  tg <- if (is.null(times)) .sx_seq(0, max(x@time), 201L)[-1L] else times
  S <- .cure_predict_X(x, x@X, x@Xc, tg, "survival", FALSE, 0.95, average = TRUE)[1L, ]
  pc <- .sx_reduce("mean", .cure_predict_X(x, x@X, x@Xc, 1, "cured", FALSE, 0.95))
  inc <- .na_increments(x@time, x@status, 1L, x@entry)
  keys <- c("Kaplan-Meier", "cure model", "cured fraction")
  km <- data.frame(x = c(0, inc$time), y = c(1, .sx_np_curve_inc(inc$d, inc$Y, "km")), group = keys[1L])
  layers <- list(.fl("step", km, "reference"), .fl("line", data.frame(x = c(0, tg), y = c(1, S), group = keys[2L])),
                 .fl("line", data.frame(x = c(0, max(tg)), y = c(pc, pc), group = keys[3L])))
  fig <- .fig(layers, NULL, "Fitted survival averaged over the subjects (mixture cure model), with the Kaplan-Meier estimate",
              "Time", "Survival probability", groups = if (reference) keys else keys[-1L])
  fig$ylim <- c(0, 1); fig$xlim <- c(0, max(tg))
  cc <- if (reference) c("grey40", col, col) else c(col, col)
  .sx_gg(.sx_with(fig, cc, if (reference) c(1L, 1L, 2L) else c(1L, 2L)), title, subtitle, xlab, ylab, caption,
         list(legend = legend, reference = reference), lwd = lwd)
}

.turnbull_autoplot <- function(object, conf.int = !is.null(object@boot), col = NULL, lwd = 2, lty = 1, legend = TRUE, title = .sx_auto,
                               subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, xlim = NULL, ylim = c(0, 1), ...) {
  x <- object; G <- length(x@groups)
  keys <- if (G > 1L) paste0(x@variable, " = ", x@groups) else "all subjects"
  st <- lapply(x@fits, .tb_steps)
  layers <- list()
  if (isTRUE(conf.int) && !is.null(x@boot)) layers <- list(.fl("ribbon", .sx_rbind(lapply(seq_len(G), function(k) {
    bm <- x@boot[[k]]
    r <- .C("SX_column_limits", nrow(bm), ncol(bm), .rm(bm), as.double(x@level), 10L, lower = double(ncol(bm)),
            upper = double(ncol(bm)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "bootstrap band")
    ok <- is.finite(r$lower) & is.finite(r$upper)
    data.frame(x = x@times[ok], lo = r$lower[ok], hi = r$upper[ok], group = rep(keys[k], sum(ok)))
  })), "band", alpha = 0.18))
  layers <- c(layers, list(.fl("line", .sx_rbind(lapply(seq_len(G), function(k) data.frame(x = st[[k]]$time, y = st[[k]]$surv, group = keys[k]))))))
  fig <- .fig(layers, NULL, paste0("Turnbull estimate of the survival function (interval-censored data)",
                                   if (isTRUE(conf.int) && !is.null(x@boot)) ", bootstrap band" else ""),
              "Time", "Survival probability", groups = keys)
  fig$ylim <- ylim; fig$xlim <- xlim %||% c(0, max(unlist(lapply(st, `[[`, "time"))))
  .sx_gg(.sx_with(fig, col %||% rep_len(.okabe_ito, G), rep_len(lty, G)), title, subtitle, xlab, ylab, caption, list(legend = legend), lwd = lwd)
}

# ---- time-varying effects, proportional-hazards test ----------------------------------------------------------------------------------------
.te_autoplot <- function(object, term = NULL, cause = NULL, residuals = TRUE, scale = c("ratio", "log"), col = "#0072B2", lwd = 2,
                         interval = TRUE, reference = TRUE, legend = TRUE, rug = TRUE, title = .sx_auto, subtitle = .sx_auto,
                         xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object; scale <- match.arg(scale)
  us <- x@units
  if (!is.null(cause)) {
    us <- us[vapply(us, function(u) identical(as.integer(u$cause), as.integer(cause)), logical(1))]
    if (!length(us)) stop("cause ", cause, " is not in the result", call. = FALSE)
  }
  panels <- list()
  for (u in us) {
    cols <- vapply(u$final$map, function(m) names(u$final$coefficients)[m$col], character(1))
    tv <- vapply(u$final$map, function(m) length(m$tv) > 0L, logical(1))
    want <- if (is.null(term)) cols[tv] else cols[cols %in% term | u$term_of %in% term]
    if (!is.null(term) && !length(want)) stop("term not in the model: ", paste(term, collapse = ", "), call. = FALSE)
    for (cn in want) panels[[length(panels) + 1L]] <- list(u = u, col = cn)
  }
  if (!length(panels)) {
    message("every effect is constant; plotting the scaled Schoenfeld residuals of the terms instead")
    for (u in us) for (cn in names(u$constant$coefficients)) panels[[length(panels) + 1L]] <- list(u = u, col = cn)
  }
  rn <- .te_ratio_name(x@kind)
  keys <- c("chosen form", "constant (PH) fit")
  parts <- lapply(panels, function(pn) {
    u <- pn$u; cn <- pn$col
    cv <- u$curve[u$curve$column == cn, , drop = FALSE]
    f <- if (scale == "ratio") identity else function(v) .sx_ew("log", v)
    tr <- if (scale == "ratio") function(v) .sx_ew("exp", v) else identity
    m <- u$final$map[[match(cn, names(u$final$coefficients))]]
    name <- paste0(.te_pretty(x, cn), ": ", if (length(m$tv)) m$basis$label else "constant", if (length(x@units) > 1L) paste0(" (", u$label, ")") else "")
    b0 <- u$constant$coefficients[[cn]]
    lr <- range(.sx_ew("log", c(cv$lower, cv$upper, .sx_ew("exp", b0))), na.rm = TRUE)
    lr <- lr + c(-0.5, 0.5) * max(diff(lr), 0.1)
    yl <- if (scale == "ratio") .sx_ew("exp", lr) else lr
    pts <- NULL; rs <- u$resid
    if (residuals && !is.null(rs) && cn %in% colnames(rs$y)) {
      ry <- rs$y[, cn]; rt <- rs$time
      keep <- is.finite(ry) & rt >= min(cv$time) & rt <= max(cv$time)
      v <- if (scale == "ratio") .sx_ew("exp", ry[keep]) else ry[keep]
      t0 <- rt[keep]
      if (length(t0) > 1000L) { s <- seq(1L, length(t0), length.out = 1000L); t0 <- t0[s]; v <- v[s] }
      inside <- is.finite(v) & v >= yl[1L] & v <= yl[2L]                     # as the base figure: outside the range of the curve they are clipped
      if (any(inside)) pts <- data.frame(x = t0[inside], y = v[inside], panel = name)
    }
    ev <- u$event_times
    list(name = name, pts = pts,
         band = data.frame(x = cv$time, lo = f(cv$lower), hi = f(cv$upper), panel = name, group = keys[1L]),
         line = data.frame(x = cv$time, y = f(cv$hr), panel = name, group = keys[1L]),
         null = data.frame(y = tr(0), panel = name),
         ph = data.frame(x = range(cv$time), y = rep(tr(b0), 2L), panel = name, group = keys[2L]),
         rug = data.frame(x = ev, panel = name))
  })
  get <- function(n) .sx_rbind(lapply(parts, `[[`, n))
  layers <- list()
  if (!is.null(get("pts"))) layers <- list(.fl("point", get("pts"), "residuals", colour = "grey65", size = 0.4, alpha = 0.6))
  layers <- c(layers, list(.fl("ribbon", get("band"), "band", alpha = 0.2), .fl("line", get("line")),
                           .fl("hline", get("null"), "reference", colour = "grey40", lty = 3), .fl("line", get("ph"), "reference"),
                           .fl("rug", get("rug"), "rug", colour = "grey60")))
  groups <- c(keys[1L], if (reference) keys[2L])
  fig <- .fig(layers, NULL, paste0("Time-varying effect (", if (scale == "ratio") rn else paste0("log ", rn), ") with its chosen form",
                                   if (interval) ", pointwise band" else "",
                                   if (!is.null(get("pts"))) "; grey points: scaled Schoenfeld residuals" else ""),
              "Time", if (scale == "ratio") rn else paste0("log ", rn), groups = groups,
              panels = vapply(parts, `[[`, character(1), "name"), logx = FALSE)
  fig$logy <- scale == "ratio"
  .sx_gg(.sx_with(fig, c(col, if (reference) "grey30"), c(1L, if (reference) 2L)), title, subtitle, xlab, ylab, caption,
         list(legend = legend, reference = reference, band = interval, rug = rug), lwd = lwd)
}

.phtest_autoplot <- function(object, var = NULL, cause = 1L, df = 4L, level = 0.95, col = "#0072B2", lwd = 2, interval = TRUE,
                             reference = TRUE, points = TRUE, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                             caption = .sx_auto, ...) {
  x <- object
  r <- x@tests[[min(cause, length(x@tests))]]
  vars <- if (is.null(var)) colnames(r$y) else var
  res <- if (identical(r$kind, "fg")) "Schoenfeld-type residual" else "Beta(t)"
  parts <- lapply(vars, function(v) {
    y <- r$y[, v]; xx <- r$x
    ok <- is.finite(xx) & is.finite(y)
    name <- paste0(res, " for ", v, if (length(x@tests) > 1L) paste0(" (", r$label, ")") else "")
    k <- min(as.integer(df), length(unique(xx[ok])) - 1L)
    sm <- if (k >= 1L) .ns_smooth(xx[ok], y[ok], k, level)
    list(name = name, pts = data.frame(x = xx[ok], y = y[ok], panel = name),
         band = if (!is.null(sm)) data.frame(x = sm$x, lo = sm$lower, hi = sm$upper, panel = name),
         line = if (!is.null(sm)) data.frame(x = sm$x, y = sm$fit, panel = name),
         ref = data.frame(y = if (identical(r$kind, "fg")) 0 else r$beta[[v]], panel = name))
  })
  get <- function(n) .sx_rbind(lapply(parts, `[[`, n))
  layers <- list(.fl("point", get("pts"), "points", colour = "grey30", alpha = 0.5, size = 0.5))
  if (!is.null(get("line"))) layers <- c(layers, list(.fl("ribbon", get("band"), "band", alpha = 0.2), .fl("line", get("line"))))
  layers <- c(layers, list(.fl("hline", get("ref"), "reference", colour = "grey40", lty = 2)))
  fig <- .fig(layers, NULL, paste0("Scaled residuals against time with a spline smooth", if (interval) paste0(" and ", format(100 * level), "% limits") else "",
                                   "; a horizontal smooth supports proportional hazards"),
              paste0("Time (", r$transform, " scale)"), NULL, panels = vapply(parts, `[[`, character(1), "name"))
  .sx_gg(.sx_with(fig, col), title, subtitle, xlab, ylab, caption, list(points = points, band = interval, reference = reference), lwd = lwd)
}

# ---- distribution plots (dist_plot(engine = "ggplot2")) -------------------------------------------------------------------------------------
.dist_gg_formula <- function(formula, data, cause, col, lwd, legend, tx) {
  f <- .sx_groups(formula, data, what = "dist_plot()", entry_ok = TRUE)
  groups <- levels(f$group)
  cur <- lapply(groups, function(g) {
    sel <- f$group == g
    inc <- .na_increments(f$time[sel], f$status[sel], cause, if (is.null(f$entry)) NULL else f$entry[sel])
    if (is.null(inc)) return(NULL)
    data.frame(group = g, time = inc$time, H = .sx_np_curve_inc(inc$d, inc$Y, "na"), S = .sx_np_curve_inc(inc$d, inc$Y, "na_surv"))
  })
  panels <- list(
    "exponential: H(t) against time" = list(x = function(d) d$time, y = function(d) d$H),
    "Weibull: log H(t) against log time" = list(x = function(d) .sx_ew("log", d$time), y = function(d) .sx_ew("log", d$H)),
    "log-normal: probit(1 - S(t)) against log time" = list(x = function(d) .sx_ew("log", d$time), y = function(d) .sx_ew("qnorm_comp", d$S)),
    "log-logistic: logit(1 - S(t)) against log time" = list(x = function(d) .sx_ew("log", d$time), y = function(d) .sx_ew("logit_comp", d$S)))
  d <- .sx_rbind(lapply(names(panels), function(nm) .sx_rbind(lapply(cur, function(cu) if (!is.null(cu)) {
    xv <- panels[[nm]]$x(cu); yv <- panels[[nm]]$y(cu); k <- is.finite(xv) & is.finite(yv)
    data.frame(x = xv[k], y = yv[k], group = cu$group[k], panel = rep(nm, sum(k)))
  }))))
  fig <- .fig(list(.fl("step", d)), NULL, "Nelson-Aalen estimate of the cumulative hazard, transformed so that the chosen distribution is a straight line",
              NULL, NULL, groups = groups, panels = names(panels))
  .sx_gg(.sx_with(fig, col %||% rep_len(.okabe_ito, length(groups)), rep(1L, length(groups))), tx$title, tx$subtitle, tx$xlab, tx$ylab, tx$caption,
         list(legend = legend), lwd = lwd)
}

.coxsnell_gg <- function(x, cause, col, lwd, reference, tx) {
  if (S7::S7_inherits(x, ParCSCFit) || S7::S7_inherits(x, CSCFit)) {
    r <- residuals(x, type = "coxsnell")[[cause]]; st <- as.integer(x@status == cause)
  } else if (S7::S7_inherits(x, ParSurvFit) || S7::S7_inherits(x, CoxFit)) {
    r <- residuals(x, type = "coxsnell"); st <- x@status
  } else stop("dist_plot() takes a formula or a model fitted by parsurv(), cox() or csc()", call. = FALSE)
  inc <- .na_increments(r, st, 1L)
  H <- .sx_np_curve_inc(inc$d, inc$Y, "na")
  lim <- c(0, max(c(inc$time, H)))
  fig <- .fig(list(.fl("step", data.frame(x = inc$time, y = H)), .fl("identity", data.frame(x = lim, y = lim), "reference", colour = "grey40", lty = 2)),
              NULL, "Nelson-Aalen cumulative hazard of the Cox-Snell residuals; close to the line if the model fits",
              "Cox-Snell residual", "Cumulative hazard of the residuals")
  fig$xlim <- lim; fig$ylim <- lim
  .sx_gg(.sx_with(fig, col %||% .okabe_ito[1L]), tx$title, tx$subtitle, tx$xlab, tx$ylab, tx$caption, list(reference = reference), lwd = lwd)
}

# ---- smoothed and parametric hazards ------------------------------------------------------------------------------------------------------
.hazard_autoplot <- function(object, type = c("hazard", "cumhaz"), conf.int = TRUE, cause = NULL, col = NULL, lwd = 2, title = .sx_auto,
                             subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, legend = TRUE, ...) {
  x <- object; type <- match.arg(type)
  curves <- if (type == "hazard") x@hazard else x@cumhaz
  if (!length(curves)) stop("nothing to plot", if (type == "hazard") ": no smoothed hazard was computed" else "", call. = FALSE)
  causes <- if (is.null(cause)) seq_len(x@K) else as.integer(cause)
  groups <- levels(x@group)
  pn <- function(k) if (x@K > 1L) paste("Cause", k) else ""
  d <- .sx_rbind(lapply(causes, function(k) .sx_rbind(lapply(Filter(function(q) q$cause[1L] == k, curves), function(q)
    data.frame(x = q$time, y = q[[type]], lo = q$lower, hi = q$upper, group = as.character(q$group), panel = pn(k))))))
  band <- d[is.finite(d$lo) & is.finite(d$hi), , drop = FALSE]
  if (type == "cumhaz" && nrow(band)) band <- .sx_rbind(lapply(split(band, list(band$panel, band$group), drop = TRUE), function(b)
    data.frame(x = .sx_stair_x(b$x), lo = .sx_stair_y(b$lo), hi = .sx_stair_y(b$hi), group = .sx_stair_x(b$group), panel = .sx_stair_x(b$panel))))
  layers <- list(.fl("ribbon", band, "band", alpha = 0.15), .fl(if (type == "cumhaz") "step" else "line", d[, c("x", "y", "group", "panel")]))
  fig <- .fig(layers, NULL, paste0(if (type == "hazard") "Smoothed hazard" else "Cumulative hazard", " by group", if (conf.int) ", pointwise intervals" else ""),
              "Time", if (type == "hazard") "Hazard (events per unit time)" else "Cumulative hazard", groups = groups,
              panels = vapply(causes, pn, character(1)))
  if (type == "hazard") fig$ylim <- c(0, min(max(c(d$y, if (conf.int) d$hi), 0, na.rm = TRUE), .sx_ew("mul", max(d$y, 0, na.rm = TRUE), 4)))
  if (!is.null(fig$ylim)) fig$xlim <- range(d$x)
  .sx_gg(.sx_with(fig, col %||% rep_len(.okabe_ito, length(groups)), rep(1L, length(groups))), title, subtitle, xlab, ylab, caption,
         list(legend = legend, band = conf.int), lwd = lwd)
}

.hazard_plot_gg <- function(d, refd, causes, K, keys, lab, lb, col, lwd, type, ic, conf.int, legend) {
  pn <- function(k) if (k > 0L && K > 1L) paste0("Cause ", k) else ""
  ref_name <- if (!is.null(refd) && nrow(refd)) if (ic) "Turnbull NPMLE (all subjects)" else "non-parametric (all subjects)"
  d$group <- lab[match(paste(d$model, d$profile, sep = " | "), keys)]
  d$panel <- vapply(d$cause, pn, character(1))
  line <- data.frame(x = d$time, y = d$value, group = d$group, panel = d$panel)
  band <- data.frame(x = d$time, lo = d$lower, hi = d$upper, group = d$group, panel = d$panel)
  band <- band[is.finite(band$lo) & is.finite(band$hi), , drop = FALSE]
  layers <- list()
  if (!is.null(ref_name)) {
    r <- refd[refd$cause %in% causes, , drop = FALSE]
    rows <- .sx_rbind(lapply(split(r, r$cause), function(q) {
      step <- q$step[1L]
      data.frame(x = if (step) .sx_stair_x(q$time) else q$time, y = if (step) .sx_stair_y(q$value) else q$value, group = ref_name, panel = pn(q$cause[1L]))
    }))
    layers <- list(.fl("line", rows, "reference"))
  }
  layers <- c(layers, list(.fl("ribbon", band, "band", alpha = 0.15), .fl("line", line)))
  groups <- c(lab, ref_name)
  fig <- .fig(layers, lb$title, lb$sub, lb$xlab, lb$ylab, lb$caption, groups = groups, panels = vapply(causes, pn, character(1)))
  if (type == "survival") fig$ylim <- c(0, 1) else if (type == "hazard") {      # as the base figure: the extreme tail of a hazard does not set the axis
    yv <- c(d$value, if (conf.int) d$upper, refd$value); yv <- yv[is.finite(yv)]
    if (length(yv) && length(causes) == 1L) fig$ylim <- c(0, .sx_quantile(yv, 0.995) * 1.05)
  }
  if (!is.null(fig$ylim)) fig$xlim <- range(d$time)
  cc <- c(col, if (!is.null(ref_name)) "grey45"); lt <- c(rep(1L, length(lab)), if (!is.null(ref_name)) 2L)
  .sx_gg(.sx_with(fig, cc, lt), .sx_auto, .sx_auto, .sx_auto, .sx_auto, .sx_auto, list(legend = legend), lwd = lwd)
}

# ---- decision curve -------------------------------------------------------------------------------------------------------------------------
.decision_autoplot <- function(object, ylim = NULL, col = NULL, lwd = 2, legend = TRUE, reference = TRUE, title = .sx_auto,
                               subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object; tb <- x$table
  mm <- setdiff(unique(tb$model), c("treat all", "treat none"))
  col <- rep_len(col %||% c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"), length(mm))
  if (is.null(ylim)) {
    top <- max(c(tb$net_benefit[tb$model %in% c(mm, "treat none")], tb$net_benefit[tb$model == "treat all"]), na.rm = TRUE)
    ylim <- c(-0.05 * max(top, 0.01), max(top, 0.01) * 1.05)
  }
  d <- function(m) { s <- tb[tb$model == m, ]; data.frame(x = s$threshold, y = s$net_benefit, group = rep(m, nrow(s))) }
  layers <- list(.fl("line", d("treat all"), "reference"),
                 .fl("line", data.frame(x = range(tb$threshold), y = c(0, 0), group = "treat none"), "reference"),
                 .fl("line", .sx_rbind(lapply(mm, d))))
  keys <- c(mm, if (reference) c("treat all", "treat none"))
  fig <- .fig(layers, paste0("Decision curve at time ", format(x$t)), "Net benefit against the risk threshold, with the two default strategies",
              "risk threshold", "net benefit",
              "How to read: a model helps at a threshold where its net benefit is above both 'treat all' and 'treat none'.", groups = keys)
  fig$xlim <- range(tb$threshold); fig$ylim <- ylim
  .sx_gg(.sx_with(fig, c(col, if (reference) c("grey45", "grey20")), c(rep(1L, length(mm)), if (reference) c(2L, 1L))), title, subtitle, xlab, ylab,
         caption, list(legend = legend, reference = reference), lwd = lwd)
}

# ---- model comparison, model scan -----------------------------------------------------------------------------------------------------------
.comparison_autoplot <- function(object, measure = c("ipa", "brier", "auc", "calib_error", "ici", "oe", "ibs"), times = NULL, highlight = TRUE,
                                 reference = TRUE, interval = TRUE, col = "#0072B2", title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                                 caption = .sx_auto, ...) {
  x <- object; cv <- x@folds >= 2L; tab <- x@table
  if (missing(measure)) {
    have <- c("ipa", "auc", "calib_error", "ibs")
    measure <- have[have %in% c(sub("_cv$", "", names(tab)), if (!is.null(x@integrated)) "ibs")][1L]
  } else {
    if (identical(measure, "calibration")) measure <- "calib_error"
    measure <- match.arg(measure)
  }
  if (measure == "ibs") {
    if (is.null(x@integrated)) stop("the integrated Brier score was not computed: use measures = \"ibs\" with two or more times", call. = FALSE)
    tab <- x@integrated
    tab$time <- paste(format(min(x@table$time)), "to", format(max(x@table$time)))
    for (e in c("", "_cv")) { tab[[paste0("ibs_lower", e)]] <- tab[[paste0("lower", e)]]; tab[[paste0("ibs_upper", e)]] <- tab[[paste0("upper", e)]] }
    times <- NULL
  }
  nm <- if (cv) paste0(measure, "_cv") else measure
  tt <- unique(tab$time); if (!is.null(times)) tt <- tt[tt %in% times]
  if (!length(tt)) stop("none of the requested times is in the comparison", call. = FALSE)
  if (is.null(tab[[nm]])) stop("this comparison has no ", measure, ": it was not asked for in measures = ", call. = FALSE)
  smaller <- measure %in% c("brier", "calib_error", "ici", "ibs")
  label <- c(ipa = "IPA (gain over the null model)", brier = "Brier score (smaller is better)", auc = "AUC (larger is better)",
             calib_error = "calibration error (smaller is better)", ici = "ICI, integrated calibration index (smaller is better)",
             oe = "observed / expected risk (closest to 1 is best)", ibs = "integrated Brier score (smaller is better)")[[measure]]
  if (cv) label <- paste0(label, ", ", x@folds, "-fold cross-validated")
  mods <- unique(tab$model)
  key <- function(v) if (measure == "oe") .sx_ew("absdiff", v, 1) else if (smaller) v else .sx_ew("neg", v)
  rk <- sapply(tt, function(t) { s <- tab[tab$time == t, , drop = FALSE]; rank(key(s[[nm]][match(mods, s$model)]), na.last = "keep") })
  ord <- order(.sx_rowmeans(matrix(rk, nrow = length(mods)), na.rm = TRUE), decreasing = TRUE)
  mods <- mods[ord]; ny <- length(mods)
  lo_nm <- paste0(measure, "_lower", if (cv) "_cv"); hi_nm <- paste0(measure, "_upper", if (cv) "_cv")
  d <- .sx_rbind(lapply(seq_along(tt), function(j) {
    s <- tab[tab$time == tt[j], , drop = FALSE]; k <- match(mods, s$model); v <- s[[nm]][k]
    ci <- measure %in% c("brier", "auc", "oe", "ibs") && !is.null(s[[lo_nm]]) && !is.null(s[[hi_nm]])
    best <- if (highlight && !all(is.na(v))) which.min(key(v)) else 0L
    data.frame(x = v, y = seq_len(ny), lo_x = if (ci) s[[lo_nm]][k] else NA_real_, hi_x = if (ci) s[[hi_nm]][k] else NA_real_,
               best = seq_len(ny) == best, panel = paste(if (measure == "ibs") "times" else "time", format(tt[j], trim = TRUE)))
  }))
  pn <- unique(d$panel)
  layers <- list()
  if (reference && measure %in% c("ipa", "oe"))
    layers <- list(.fl("vline", data.frame(x = rep(if (measure == "oe") 1 else 0, length(pn)), panel = pn), "reference", colour = "grey55", lty = 2))
  bars <- d[is.finite(d$lo_x) & is.finite(d$hi_x), , drop = FALSE]
  layers <- c(layers, list(.fl("hbar", bars, "interval", colour = "grey50"),
                           .fl("point", d[!d$best & is.finite(d$x), , drop = FALSE], colour = col, size = 1.2),
                           .fl("point", d[d$best & is.finite(d$x), , drop = FALSE], colour = "#D55E00", size = 1.2)))
  fig <- .fig(layers, NULL, NULL, label, "", panels = pn, yat = list(at = seq_len(ny), labels = mods))
  fig$common <- FALSE
  fig$yat_title <- TRUE
  .sx_gg(fig, title, subtitle, xlab, ylab, caption, list(interval = interval))
}

.scan_autoplot <- function(object, which = c("ranking", "fit", "brier", "calibration"), top = 4L, legend = TRUE, reference = TRUE,
                           interval = TRUE, col = NULL, lwd = 2, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                           caption = .sx_auto, ...) {
  x <- object
  if (!missing(which) && length(which) > 1L) stop("autoplot() of a model scan draws one figure: give one value of which", call. = FALSE)
  which <- match.arg(which)
  pal <- if (is.null(col)) c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9") else rep_len(col, 6L)
  short <- function(s, n = 30L) ifelse(nchar(s) > n, paste0(substr(s, 1L, n - 3L), "..."), s)
  if (which == "ranking") {
    tab <- x@table[x@table$fitted & is.finite(x@table$ibs_cv), , drop = FALSE]
    tab <- tab[order(tab$ibs_cv, decreasing = TRUE), , drop = FALSE]
    if (!nrow(tab)) stop("no model has a cross-validated integrated Brier score to rank", call. = FALSE)
    se <- ifelse(is.finite(tab$se_diff), tab$se_diff, 0)
    n <- nrow(tab); eq <- tab$equivalent %in% TRUE
    d <- data.frame(x = tab$ibs_cv, y = seq_len(n), lo_x = .sx_ew("sub", tab$ibs_cv, se), hi_x = .sx_ew("add", tab$ibs_cv, se))
    fig <- .fig(list(.fl("vline", data.frame(x = min(tab$ibs_cv)), "reference", colour = "grey60", lty = 3), .fl("hbar", d, "interval", colour = "grey60"),
                     .fl("point", d[eq, , drop = FALSE], colour = pal[1L]), .fl("point", d[!eq, , drop = FALSE], colour = "grey40")),
                "Ranking", "Coloured: models not distinguishable from the best one", "Integrated Brier score", "",
                yat = list(at = seq_len(n), labels = short(tab$model, 34L)))
    return(.sx_gg(fig, title, subtitle, xlab, ylab, caption, list(reference = reference, interval = interval), lwd = lwd))
  }
  mods <- .scan_top(x, top)
  if (which == "fit") {
    tg <- .sx_seq(0, max(x@grid), 60L)[-1L]
    npv <- .scan_np(x@time, x@status, x@cause, tg)
    first <- if (x@type == "single") "Kaplan-Meier" else "Aalen-Johansen"
    avg <- lapply(mods, function(m) { rk <- .scan_risk_any(x, x@fits[[m]], m, tg); if (is.null(rk)) NULL else .sx_colmeans(rk) })
    have <- !vapply(avg, is.null, logical(1))
    d <- .sx_rbind(lapply(which(have), function(i) data.frame(x = tg, y = avg[[i]], group = short(mods[i]))))
    fig <- .fig(list(.fl("step", data.frame(x = c(0, tg), y = c(0, npv), group = first)), .fl("line", d)), "Fit: average prediction", NULL, "Time",
                if (x@type == "single") "Probability of the event" else paste("Cumulative incidence of cause", x@cause),
                groups = c(first, short(mods[have])))
    cc <- c("black", pal[which(have)]); lt <- c(1L, which(have) + 1L)
  } else if (which == "brier") {
    b <- x@brier
    if (is.null(b)) stop("the Brier score over time was not stored by this scan", call. = FALSE)
    b <- b[b$model %in% mods, , drop = FALSE]
    gm <- .sx_group_means(b$brier_null, b$time)
    d <- .sx_rbind(lapply(mods, function(m) { bi <- b[b$model == m, ]; data.frame(x = bi$time, y = bi$brier_cv, group = rep(short(m), nrow(bi))) }))
    fig <- .fig(list(.fl("line", data.frame(x = gm$group, y = gm$mean, group = "no covariates")), .fl("line", d)), "Prediction error", NULL, "Time",
                "Brier score (cross-validated)", groups = c("no covariates", short(mods)))
    cc <- c("grey40", pal[seq_along(mods)]); lt <- c(3L, seq_along(mods) + 1L)
  } else {
    t0 <- x@times[ceiling(length(x@times) / 2)]
    parts <- lapply(mods, function(m) {
      rk <- .scan_risk_any(x, x@fits[[m]], m, t0)
      if (is.null(rk)) return(NULL)
      cal <- tryCatch(calibration(x@time, x@status, rk[, 1L], t0, x@cause, 10L), error = function(e) NULL)
      if (is.null(cal)) NULL else data.frame(x = cal$predicted, y = cal$observed, group = short(m))
    })
    have <- !vapply(parts, is.null, logical(1))
    d <- .sx_rbind(parts)
    fig <- .fig(list(.fl("identity", data.frame(x = c(0, 1), y = c(0, 1)), "reference", colour = "grey50", lty = 2), .fl("line", d), .fl("point", d)),
                paste0("Calibration, t = ", format(t0)), NULL, "Predicted risk", "Observed risk", groups = short(mods[have]))
    cc <- pal[which(have)]; lt <- rep(1L, sum(have))
  }
  .sx_gg(.sx_with(fig, cc, lt), title, subtitle, xlab, ylab, caption, list(legend = legend, reference = reference), lwd = lwd)
}

# ---- adjusted risk, restricted mean time lost -------------------------------------------------------------------------------------------------
.adjusted_autoplot <- function(object, method = NULL, col = NULL, lwd = 2, interval = TRUE, reference = TRUE, legend = TRUE, title = .sx_auto,
                               subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object
  ms <- method %||% unique(x@curve$method)
  col <- col %||% c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442", "#999999", "#882255")
  keys <- paste0(x@treatment, " = ", x@levels)
  cells <- expand.grid(i = seq_along(x@levels), m = ms, stringsAsFactors = FALSE)
  parts <- lapply(seq_len(nrow(cells)), function(r) {
    i <- cells$i[r]; m <- cells$m[r]
    d <- x@curve[x@curve$method == m & x@curve$level == x@levels[i], , drop = FALSE]
    name <- .ar_mname(m)
    list(line = data.frame(x = c(0, d$time), y = c(0, d$risk), group = keys[i], panel = name),
         band = if (all(is.finite(d$lower))) data.frame(x = c(0, d$time), lo = c(0, d$lower), hi = c(0, d$upper), group = keys[i], panel = name))
  })
  get <- function(n) .sx_rbind(lapply(parts, `[[`, n))
  pn <- vapply(ms, .ar_mname, character(1))
  layers <- list()
  if (!is.null(get("band"))) layers <- list(.fl("ribbon", get("band"), "band", alpha = 0.15))
  layers <- c(layers, list(.fl("line", get("line")),
                           .fl("vline", data.frame(x = rep(x@times, length(pn)), panel = rep(pn, each = length(x@times))), "reference", colour = "grey70", lty = 3)))
  fig <- .fig(layers, NULL, paste0("Adjusted ", if (x@kind == "single") "risk" else paste0("cumulative incidence of cause ", x@cause),
                                   " by ", x@treatment, if (interval) ", pointwise intervals" else "",
                                   if (length(ms) == 1L) paste0("; ", pn[[1L]]) else ""),
              "Time", if (x@kind == "single") "Adjusted risk" else paste0("Adjusted cumulative incidence, cause ", x@cause),
              groups = keys, panels = unname(pn))
  .sx_gg(.sx_with(fig, col[seq_along(keys)], rep(1L, length(keys))), title, subtitle, xlab, ylab, caption,
         list(legend = legend, band = interval, reference = reference), lwd = lwd)
}

.rmtl_autoplot <- function(object, col = NULL, lwd = 1.5, interval = TRUE, legend = TRUE, title = .sx_auto, subtitle = .sx_auto,
                           xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object; e <- x@estimates; g <- unique(e$group); tt <- x@tau
  cols <- if (is.null(col)) .okabe_ito[(seq_along(g) - 1L) %% length(.okabe_ito) + 1L] else rep_len(col, length(g))
  d <- data.frame(x = e$tau, y = e$rmtl, lo = e$lower, hi = e$upper, group = as.character(e$group))
  d <- d[order(d$group, d$x), , drop = FALSE]
  layers <- if (length(tt) <= 12L) list(.fl("vbar", d, "interval"), .fl("line", d[, c("x", "y", "group")]), .fl("point", d[, c("x", "y", "group")]))
            else list(.fl("ribbon", d, "interval", alpha = 0.15), .fl("line", d[, c("x", "y", "group")]))
  fig <- .fig(layers, NULL, paste0("Restricted mean time lost to cause ", x@cause, " by horizon", if (interval) ", with pointwise intervals" else ""),
              "tau", paste0("Restricted mean time lost to cause ", x@cause), groups = as.character(g))
  .sx_gg(.sx_with(fig, cols, rep(1L, length(g))), title, subtitle, xlab, ylab, caption, list(legend = legend, interval = interval), lwd = lwd)
}

# ---- coefficient figures of the binomial and pseudo-observation regressions ---------------------------------------------------------------------
.effects_fig <- function(terms, est, lo, hi, ref, logx, sub, xlab, col, reference, interval, title, subtitle, xlab_u, ylab, caption, lwd) {
  k <- length(terms); y <- rev(seq_len(k))
  d <- data.frame(x = est, y = y, lo_x = lo, hi_x = hi)
  fig <- .fig(list(.fl("vline", data.frame(x = ref), "reference", colour = "grey55", lty = 3), .fl("hbar", d, "interval", colour = col),
                   .fl("point", d, colour = col, size = 1.2)), NULL, sub, xlab, "", logx = logx, yat = list(at = rev(y), labels = rev(terms)))
  .sx_gg(fig, title, subtitle, xlab_u, ylab, caption, list(reference = reference, interval = interval), lwd = lwd)
}
.binreg_autoplot <- function(object, level = 0.95, col = "#0072B2", lwd = 2, interval = TRUE, reference = TRUE, title = .sx_auto,
                             subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object
  e <- estimates(x, level = level)
  e <- e[e$role != "intercept" & e$term != "(Intercept)", , drop = FALSE]
  if (!nrow(e)) stop("the model has no covariate effect to plot", call. = FALSE)
  .effects_fig(e$term, e$exp_estimate, e$exp_lower, e$exp_upper, 1, TRUE,
               paste0("Cause ", x@cause, ", time ", format(x@horizon), ": effects with ", format(100 * level), "% intervals"),
               if (x@link == "logit") "Odds ratio of the cumulative incidence (log scale)" else "exp(coefficient) (log scale)",
               col, reference, interval, title, subtitle, xlab, ylab, caption, lwd)
}
.pseudo_autoplot <- function(object, level = 0.95, col = "#0072B2", lwd = 2, interval = TRUE, reference = TRUE, title = .sx_auto,
                             subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object
  e <- estimates(x, level = level)
  e <- e[e$role != "intercept", , drop = FALSE]
  if (!nrow(e)) stop("the model has no covariate effect to plot", call. = FALSE)
  ratio <- x@link != "identity"
  .effects_fig(e$term, if (ratio) e$exp_estimate else e$estimate, if (ratio) e$exp_lower else e$lower, if (ratio) e$exp_upper else e$upper,
               if (ratio) 1 else 0, ratio, paste0("Pseudo-observation regression: effects with ", format(100 * level), "% intervals"),
               paste0(.pseudo_scale(x), if (ratio) " (exp, log scale)" else ""), col, reference, interval, title, subtitle, xlab, ylab, caption, lwd)
}

# ---- distribution of predicted risks ------------------------------------------------------------------------------------------------------
.risk_input_autoplot <- function(object, col = "#0072B2", title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                                 caption = .sx_auto, ...) {
  x <- object; nt <- min(length(x@times), 4L)
  d <- .sx_rbind(lapply(seq_len(nt), function(j) {
    h <- graphics::hist(x@risk[, j], plot = FALSE); n <- length(h$counts)
    data.frame(lo_x = h$breaks[seq_len(n)], hi_x = h$breaks[-1L], lo = 0, hi = h$counts, panel = paste0("t = ", format(x@times[j])))
  }))
  fig <- .fig(list(.fl("rect", d, colour = col)), NULL, paste0("Distribution of the predicted risks of ", x@label), "predicted risk", "Frequency",
              panels = unique(d$panel))
  .sx_gg(fig, title, subtitle, xlab, ylab, caption)
}

# ---- separable effects ----------------------------------------------------------------------------------------------------------------------
.separable_autoplot <- function(object, method = NULL, col = NULL, lwd = 2, legend = TRUE, title = .sx_auto, subtitle = .sx_auto,
                                xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object
  ms <- method %||% unique(x@estimates$method)
  head_of <- c(gformula = "g-formula", ipw_d = "weighted (hazard of the competing event)", ipw_y = "weighted (hazard of cause)")
  d <- .sx_rbind(lapply(ms, function(m) {
    cv <- .sep_curve(x, m)
    data.frame(x = cv$time, y = cv$risk, group = as.character(cv$combination), panel = head_of[[m]])
  }))
  keys <- unique(d$group)
  fig <- .fig(list(.fl("step", d)), NULL, paste0("Cumulative incidence of cause ", x@cause, " under the four treatment combinations (separable effects)"),
              "Time", paste0("Cumulative incidence, cause ", x@cause), groups = keys, panels = unname(head_of[ms]), common = TRUE)
  cc <- col %||% c("#0072B2", "#56B4E9", "#E69F00", "#D55E00")
  .sx_gg(.sx_with(fig, rep_len(cc, length(keys)), rep_len(c(1L, 2L, 2L, 1L), length(keys))), title, subtitle, xlab, ylab, caption,
         list(legend = legend), lwd = lwd)
}

# ---- cumulative-residual tests ------------------------------------------------------------------------------------------------------------
.cumres_autoplot <- function(object, term = NULL, cause = NULL, col = "#0072B2", lwd = 2, paths = TRUE, reference = TRUE, title = .sx_auto,
                             subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  x <- object
  path_rows <- function(grid, sm, name, step) .sx_rbind(lapply(seq_len(ncol(sm)), function(b) {
    y <- sm[, b]; gx <- grid
    if (step) { gx <- .sx_stair_x(grid); y <- .sx_stair_y(y) }
    data.frame(x = gx, y = y, group = paste(name, b), panel = name)
  }))
  if (x@type == "time") {
    idx <- x@index
    sel <- which(idx$role == "beta")
    if (!is.null(cause)) sel <- sel[idx$cause[sel] %in% cause]
    if (!is.null(term)) sel <- sel[idx$term[sel] %in% term]
    if (!length(sel)) stop("autoplot(): no coefficient matches term and cause", call. = FALSE)
    parts <- lapply(sel, function(j) {
      name <- paste0(idx$term[j], " (cause ", idx$cause[j], ")")
      sm <- if (length(x@simulated)) x@simulated[, j, , drop = TRUE]
      list(name = name, obs = data.frame(x = x@grid, y = x@observed[, j], panel = name), sim = if (!is.null(sm)) path_rows(x@grid, sm, name, FALSE))
    })
    sub <- "Observed score process (solid) against simulated null paths (dashed): the observed path should stay inside the bundle"
    xl <- "Time"; yl <- "Standardised score process"; step <- FALSE
  } else {
    recs <- x@observed
    keep <- vapply(recs, function(r) (is.null(cause) || r$cause %in% cause) && (is.null(term) || r$term %in% term), logical(1L))
    recs <- recs[keep]
    if (!length(recs)) stop("autoplot(): no process matches term and cause", call. = FALSE)
    parts <- lapply(recs, function(r) {
      nt <- length(r$grid_t)
      at <- if (nt > 1L) nt else 1L
      name <- paste0(r$term, " (cause ", r$cause, if (nt > 1L) ", omnibus at the last time" else "", ")")
      sm <- if (!is.null(r$simulated)) r$simulated[at, , , drop = TRUE]
      list(name = name, obs = data.frame(x = .sx_stair_x(r$grid_z), y = .sx_stair_y(r$observed[at, ]), panel = name),
           sim = if (!is.null(sm)) path_rows(r$grid_z, sm, name, TRUE))
    })
    sub <- "Cumulative residuals over the covariate (solid) against simulated null paths (dashed)"
    xl <- "Value of the covariate of the panel"; yl <- "Cumulative residual"
  }
  get <- function(n) .sx_rbind(lapply(parts, `[[`, n))
  pn <- vapply(parts, `[[`, character(1), "name")
  layers <- list()
  if (!is.null(get("sim"))) layers <- list(.fl("line", get("sim"), "paths", colour = "grey50", alpha = 0.6, lty = 2, size = 0.6))
  layers <- c(layers, list(.fl("line", get("obs")), .fl("hline", data.frame(y = rep(0, length(pn)), panel = pn), "reference", colour = "grey40", lty = 3)))
  fig <- .fig(layers, NULL, sub, xl, yl, panels = pn)
  .sx_gg(.sx_with(fig, col), title, subtitle, xlab, ylab, caption, list(paths = paths, reference = reference), lwd = lwd)
}

# ---- shared frailty -----------------------------------------------------------------------------------------------------------------------
.frailty_autoplot <- function(object, which = c("frailty", "survival"), newdata = NULL, level = 0.95, col = NULL, lwd = 2, interval = TRUE,
                              reference = TRUE, legend = TRUE, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto,
                              caption = .sx_auto, ...) {
  x <- object; which <- match.arg(which)
  if (which == "frailty") {
    fr <- .frailty_frame(x, level); fr <- fr[order(fr$frailty), ]
    k <- nrow(fr); cc <- col %||% .okabe_ito[1L]
    d <- data.frame(x = fr$frailty, y = seq_len(k), lo_x = fr$lower, hi_x = fr$upper)
    fig <- .fig(list(.fl("vline", data.frame(x = 1), "reference", colour = "grey45", lty = 2), .fl("hbar", d, "interval", colour = cc, alpha = 0.5),
                     .fl("point", d, colour = cc, size = 0.8)), NULL, "Estimated frailty of the clusters: posterior mean and interval",
                "Frailty (posterior mean and interval, log scale)", paste0("Cluster (", x@cluster_var, "), ordered"), logx = TRUE,
                yat = if (k <= 40L) list(at = seq_len(k), labels = as.character(fr$cluster)))
    fig$yat_title <- TRUE
    return(.sx_gg(fig, title, subtitle, xlab, ylab, caption, list(interval = interval, reference = reference), lwd = lwd))
  }
  cur <- .frailty_curves(x, newdata)
  keys <- c("average cluster (frailty 1)", "new cluster (marginal)")
  s0 <- if (is.null(x@fg_cause)) 1 else 0
  d <- data.frame(x = rep(c(0, cur$times), 2L), y = c(s0, cur$conditional, s0, cur$marginal), group = rep(keys, each = length(cur$times) + 1L))
  fig <- .fig(list(.fl("line", d)), NULL, cur$sub, "Time", if (is.null(x@fg_cause)) "Survival probability" else paste0("Cumulative incidence of cause ", x@fg_cause),
              groups = keys)
  fig$ylim <- c(0, 1)
  .sx_gg(.sx_with(fig, col %||% .okabe_ito[1:2], c(1L, 2L)), title, subtitle, xlab, ylab, caption, list(legend = legend), lwd = lwd)
}

# ---- risk assessment: the texts and switches of the base figure applied to the ggplot2 figure -----------------------------------------------
.assess_autoplot_user <- function(object, what = c("calibration", "brier", "auc", "roc", "risk", "decision"), time = NULL, legend = TRUE,
                                  reference = TRUE, interval = TRUE, band = TRUE, col = NULL, lwd = 2, title = .sx_auto, subtitle = .sx_auto,
                                  xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  if (missing(what)) {
    have <- c(calibration = !is.null(object@calibration), brier = "brier" %in% object@measures, auc = "auc" %in% object@measures,
              roc = !is.null(object@roc), decision = !is.null(object@decision), risk = TRUE)
    what <- names(have)[have][1L]
  } else what <- match.arg(what)
  if (what == "decision") {
    if (is.null(object@decision)) stop("the decision curve was not computed (it needs one time): use measures = \"decision\"", call. = FALSE)
    return(.decision_autoplot(object@decision, col = col, lwd = lwd, legend = legend, reference = reference, title = title, subtitle = subtitle,
                              xlab = xlab, ylab = ylab, caption = caption))
  }
  g <- .assess_autoplot(object, what = what, time = time)
  drop <- function(cls) g$layers <<- Filter(function(l) !inherits(l$geom, cls), g$layers)
  if (!reference) drop(c("GeomAbline", "GeomHline"))
  if (!interval) drop("GeomErrorbar")
  if (!band) drop("GeomRibbon")
  lb <- .sx_override(list(title = g$labels$title, sub = g$labels$subtitle, xlab = g$labels$x, ylab = g$labels$y), title, subtitle, xlab, ylab)
  g <- g + ggplot2::labs(title = lb$title, subtitle = lb$sub, x = lb$xlab, y = lb$ylab)
  if (!inherits(caption, "sx_auto")) g <- g + ggplot2::labs(caption = if (!is.null(caption)) paste(strwrap(caption, 90L), collapse = "\n"))
  g <- g + ggplot2::theme(legend.position = if (legend && length(object@labels) > 1L) "bottom" else "none")
  if (!is.null(col)) {
    pal <- stats::setNames(rep_len(col, length(object@labels)), object@labels)
    if (what != "risk") g <- suppressMessages(g + ggplot2::scale_colour_manual(values = pal, name = NULL))
    if (what == "risk" || (what == "calibration" && band && any(vapply(object@calibration, function(l) any(vapply(l, function(e) !is.null(attr(e, "band")), NA)), NA))))
      g <- suppressMessages(g + ggplot2::scale_fill_manual(values = pal, name = NULL))
  }
  g
}

S7::method(.autoplot_generic, KMFit) <- function(object, ...) .km_autoplot(object, ...)
S7::method(.autoplot_generic, CoxFit) <- function(object, ...) .cox_autoplot(object, ...)
S7::method(.autoplot_generic, CureFit) <- function(object, ...) .cure_autoplot(object, ...)
S7::method(.autoplot_generic, TurnbullFit) <- function(object, ...) .turnbull_autoplot(object, ...)
S7::method(.autoplot_generic, TimeEffects) <- function(object, ...) .te_autoplot(object, ...)
S7::method(.autoplot_generic, PHTest) <- function(object, ...) .phtest_autoplot(object, ...)
S7::method(.autoplot_generic, HazardFit) <- function(object, ...) .hazard_autoplot(object, ...)
S7::method(.autoplot_generic, S7::new_S3_class("DecisionCurve")) <- function(object, ...) .decision_autoplot(object, ...)
S7::method(.autoplot_generic, ModelComparison) <- function(object, ...) .comparison_autoplot(object, ...)
S7::method(.autoplot_generic, ModelScan) <- function(object, ...) .scan_autoplot(object, ...)
S7::method(.autoplot_generic, AdjustedRisk) <- function(object, ...) .adjusted_autoplot(object, ...)
S7::method(.autoplot_generic, RMTLFit) <- function(object, ...) .rmtl_autoplot(object, ...)
S7::method(.autoplot_generic, BinRegFit) <- function(object, ...) .binreg_autoplot(object, ...)
S7::method(.autoplot_generic, PseudoGLMFit) <- function(object, ...) .pseudo_autoplot(object, ...)
S7::method(.autoplot_generic, SurvXRisk) <- function(object, ...) .risk_input_autoplot(object, ...)
S7::method(.autoplot_generic, CumResidTest) <- function(object, ...) .cumres_autoplot(object, ...)
S7::method(.autoplot_generic, FrailtyFit) <- function(object, ...) .frailty_autoplot(object, ...)
