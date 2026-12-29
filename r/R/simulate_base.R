# Baselines of a cause given by a table of the cumulative hazard, or taken from a fitted model (stage SIM, item 7 of the audit).
# Both are turned into a piecewise exponential specification before the generator runs: the hazard is constant between two successive
# times, h_j = {H(t_j) - H(t_{j-1})} / (t_j - t_{j-1}), t_0 = 0, H(0) = 0, which is the linear interpolation of the table, and for a Cox
# model the assumption of Breslow (1974) of a hazard that is constant between the distinct failure times. The core generator and the truth
# of the piecewise exponential are therefore used unchanged. After the last time nothing is known, so the study must end there at the latest.

.sim_base_keys <- c("baseline", "times", "cumhaz", "fit", "stratum", "cause", "cuts", "rates", "hazard", "grid")

.sim_base_is <- function(sp) is.list(sp) && is.character(sp[["baseline"]]) && length(sp[["baseline"]]) == 1L && sp[["baseline"]] %in% c("table", "cox", "user")

# the increasing points (time, cumulative hazard) of a fitted model
.sim_base_fit <- function(sp, what) {
  fit <- sp[["fit"]]
  is_csc <- S7::S7_inherits(fit, CSCFit)
  if (!is_csc && !S7::S7_inherits(fit, CoxFit))
    stop(what, ": 'fit' must be a model fitted by cox() or by csc() with the Cox baseline; for a parametric fit give 'baseline' with 'theta' = coef(fit), and for a frailty fit give the table of its baseline (baseline = \"table\")", call. = FALSE)
  if (is_csc) {
    k <- sp[["cause"]]
    if (!is.numeric(k) || length(k) != 1L || !k %in% seq_len(fit@K)) stop(what, ": a csc() fit needs 'cause' (the number of the cause whose baseline is taken, 1 to ", fit@K, ")", call. = FALSE)
    bh <- .csc_baseline(fit, as.integer(k))
  } else {
    if (!is.null(sp[["cause"]])) stop(what, ": 'cause' belongs to a csc() fit", call. = FALSE)
    if (!is.null(fit@tt)) stop(what, ": a cox() fit with time-varying coefficients (tt()) has no single baseline; give the effect through 'tt' of the cause and the baseline as a table", call. = FALSE)
    bh <- .cox_baseline(fit)
  }
  if (nrow(bh) && !any(bh$cumhaz > 0))
    stop(what, ": the baseline hazard of the fit at covariate values 0 is below the smallest number, because the covariates are far from 0; measure them from a central value (I(year - 2000), say) and fit again", call. = FALSE)
  s <- sp[["stratum"]]
  if (!is.null(fit@strata)) {
    lev <- fit@strata_levels
    if (!is.character(s) && !is.factor(s) || length(s) != 1L || !as.character(s) %in% lev) stop(what, ": the fit has a baseline by stratum: give 'stratum', one of ", paste(lev, collapse = ", "), call. = FALSE)
    bh <- bh[bh$stratum == match(as.character(s), lev) - 1L, , drop = FALSE]
  } else if (!is.null(s)) stop(what, ": 'stratum' was given but the fit has no strata()", call. = FALSE)
  list(times = bh$time, cumhaz = bh$cumhaz, kind = "cox", stratum = if (!is.null(s)) as.character(s), cause = sp[["cause"]])
}

# ---- user functions of time (stage SIM3, slice 5): R functions cannot be called from the core, so they are evaluated here on a stated grid
# (project rule 1, recorded exception for user functions); every other operation is made by the core ----
.sim_grid <- function(grid, what) {
  if (!is.numeric(grid) || length(grid) < 2L || anyNA(grid) || any(!is.finite(grid)) || any(grid <= 0) || is.unsorted(grid, strictly = TRUE))
    stop(what, ": a function of time needs 'grid', at least two increasing positive times that cover the study (the finer, the closer to the function)", call. = FALSE)
  as.double(grid)
}
.sim_user_values <- function(f, t, what, nm) {
  v <- tryCatch(f(t), error = function(e) stop(what, ": '", nm, "' failed: ", conditionMessage(e), call. = FALSE))
  if (!is.numeric(v) || length(v) != length(t) || anyNA(v) || any(!is.finite(v)))
    stop(what, ": '", nm, "' must be vectorised and return one finite number per time", call. = FALSE)
  as.double(v)
}
# mean of the hazard over each interval (a, b): three-point Gauss-Legendre rule (Abramowitz & Stegun 1964, table 25.4)
.sim_mean_hazard <- function(f, a, b, what) {
  m <- .sx_ew("div", .sx_ew("add", a, b), 2); h <- .sx_ew("div", .sx_ew("sub", b, a), 2)
  d <- .sx_ew("mul", h, .sx_ew("sqrt", 0.6))
  v1 <- .sim_user_values(f, .sx_ew("sub", m, d), what, "hazard"); v2 <- .sim_user_values(f, m, what, "hazard"); v3 <- .sim_user_values(f, .sx_ew("add", m, d), what, "hazard")
  if (any(v1 < 0) || any(v2 < 0) || any(v3 < 0)) stop(what, ": 'hazard' must not be negative", call. = FALSE)
  .sx_ew("div", .sx_ew("add", .sx_ew("mul", .sx_ew("add", v1, v3), 5), .sx_ew("mul", v2, 8)), 18)
}
# a user baseline as a table: list(times, cumhaz, error)
.sim_base_user <- function(sp, what) {
  hz <- sp[["hazard"]]; ch <- sp[["cumhaz"]]
  if (is.null(hz) == is.null(ch) || !is.function(if (is.null(hz)) ch else hz))
    stop(what, ": a user baseline needs one of 'hazard' or 'cumhaz', a function of time (covariates act through 'formula', 'coef' and 'tt')", call. = FALSE)
  t <- .sim_grid(sp[["grid"]], what); J <- length(t)
  a <- c(0, t[-J]); mid <- .sx_ew("div", .sx_ew("add", a, t), 2)
  if (is.null(hz)) {
    H <- .sim_user_values(ch, t, what, "cumhaz"); Hm <- .sim_user_values(ch, mid, what, "cumhaz")
    approx <- .sx_ew("div", .sx_ew("add", c(0, H[-J]), H), 2)
  } else {
    r <- .sim_mean_hazard(hz, a, t, what)
    inc <- .sx_ew("mul", r, .sx_ew("sub", t, a))
    H <- as.double(.sx_cumsum_rows(matrix(inc, 1L)))
    Hm <- .sx_ew("add", c(0, H[-J]), .sx_ew("mul", .sim_mean_hazard(hz, a, mid, what), .sx_ew("sub", mid, a)))
    approx <- .sx_ew("div", .sx_ew("add", c(0, H[-J]), H), 2)
  }
  err <- max(.sx_ew("abs", .sx_ew("sub", .sx_ew("exp", .sx_ew("mul", Hm, -1)), .sx_ew("exp", .sx_ew("mul", approx, -1)))))
  list(times = t, cumhaz = H, kind = "user", error = err)
}
# the functions g(t) of 'tt': their last grid time and a line on the approximation
.sim_user_g <- function(causes) {
  last <- Inf; text <- character(0)
  if (is.list(causes)) for (cz in if (is.null(causes[["tt"]])) causes else list(causes)) {
    tt <- if (is.list(cz)) cz[["tt"]]
    if (!is.list(tt)) next
    for (el in if (!is.null(tt[["g"]])) list(tt) else tt) {
      if (!is.list(el) || !is.function(el[["g"]])) next
      grid <- .sim_grid(el[["grid"]], "'tt'"); J <- length(grid)
      v <- .sim_user_values(el[["g"]], grid, "'tt'", "g")
      mid <- .sx_ew("div", .sx_ew("add", grid[-J], grid[-1L]), 2)
      e <- max(.sx_ew("abs", .sx_ew("sub", .sim_user_values(el[["g"]], mid, "'tt'", "g"), .sx_ew("div", .sx_ew("add", v[-J], v[-1L]), 2))))
      last <- min(last, grid[J])
      text <- c(text, paste0("Function g(t) of 'tt': linear between ", J, " grid times from ", format(grid[1L]), " to ", format(grid[J]), ", constant outside; largest difference at the middle of the intervals ", format(.sx_signif(e, 2L))))
    }
  }
  list(last = last, text = text)
}

# one specification: list(spec = the piecewise exponential specification, last = the last time of the table)
.sim_base_one <- function(sp, what) {
  kind <- sp[["baseline"]]
  if (any(c("rate", "shape", "location", "Q", "theta", "knots", "cuts", "rates") %in% names(sp)))
    stop(what, ": a ", kind, " baseline takes no parameters of a parametric family (rate, shape, location, Q, theta, knots, cuts, rates)", call. = FALSE)
  if (!is.null(sp[["scale"]]) && !sp[["scale"]] %in% c("PH", "PO", "additive", "subdistribution")) stop(what, ": a ", kind, " baseline is a hazard and is not available with scale = \"AFT\"", call. = FALSE)
  if (kind == "user") {
    if (any(c("fit", "stratum", "cause", "times") %in% names(sp))) stop(what, ": 'times', 'fit', 'stratum' and 'cause' do not belong to baseline = \"user\"", call. = FALSE)
    tb <- .sim_base_user(sp, what)
  } else if (any(c("hazard", "grid") %in% names(sp))) {
    stop(what, ": 'hazard' and 'grid' belong to baseline = \"user\"", call. = FALSE)
  } else if (kind == "table") {
    if (any(c("fit", "stratum", "cause") %in% names(sp))) stop(what, ": 'fit', 'stratum' and 'cause' belong to baseline = \"cox\"", call. = FALSE)
    tb <- list(times = sp[["times"]], cumhaz = sp[["cumhaz"]], kind = "table")
    ok <- function(x) is.numeric(x) && length(x) >= 1L && !anyNA(x) && all(is.finite(x)) && all(x > 0)
    if (!ok(tb$times) || !ok(tb$cumhaz) || length(tb$times) != length(tb$cumhaz))
      stop(what, ": a table baseline needs 'times' and 'cumhaz' (the cumulative hazard at those times), positive numbers of the same length; time 0 with value 0 is implied", call. = FALSE)
  } else {
    if (any(c("times", "cumhaz") %in% names(sp))) stop(what, ": 'times' and 'cumhaz' belong to baseline = \"table\"", call. = FALSE)
    tb <- .sim_base_fit(sp, what)
    # the failure times: where the cumulative hazard of the fit increases
    h <- as.double(tb$cumhaz); up <- .sx_cmp("gt", h, c(0, h[-length(h)]))
    tb$times <- tb$times[up]; tb$cumhaz <- h[up]
    if (!length(tb$times) || tb$times[1L] <= 0) stop(what, ": the fit has no failure time after 0", call. = FALSE)
  }
  t <- as.double(tb$times); H <- as.double(tb$cumhaz); J <- length(t)
  dt <- .sx_ew("sub", t, c(0, t[-J])); dH <- .sx_ew("sub", H, c(0, H[-J]))
  if (any(dt <= 0) || any(dH <= 0)) stop(what, ": 'times' and 'cumhaz' must both be strictly increasing (a hazard of zero over an interval is not available)", call. = FALSE)
  r <- .sx_ew("div", dH, dt)
  out <- sp[setdiff(names(sp), .sim_base_keys)]
  out <- c(if (J == 1L) list(baseline = "exponential", rate = r) else list(baseline = "pwexp", cuts = t[-J], rates = r), out)
  attr(out, "sx_origin") <- list(kind = tb$kind, points = J, last = t[J], stratum = tb$stratum, cause = tb$cause, error = tb$error)
  list(spec = out, last = t[J])
}

# all causes: list(causes = converted, last = the smallest of the last times, or Inf)
.sim_base_convert <- function(causes) {
  if (!is.list(causes) || !length(causes)) return(list(causes = causes, last = Inf))
  single <- !is.null(causes[["baseline"]]) || !is.null(causes[["rate"]]) || !is.null(causes[["formula"]]) || !is.null(causes[["theta"]])
  if (single) causes <- list(causes)
  last <- Inf
  for (k in seq_along(causes)) {
    cz <- causes[[k]]
    if (!is.list(cz)) next
    what <- paste0("cause '", if (is.null(names(causes)) || !nzchar(names(causes)[k])) k else names(causes)[k], "'")
    by <- cz[["by"]]
    if (is.list(by) && length(by) && all(vapply(by, is.list, NA))) {      # baseline by stratum: the parameters of a level replace those of the cause
      full <- lapply(by, function(b) { z <- cz[setdiff(names(cz), c("strata", "by"))]; z[names(b)] <- b; z })
      if (!any(vapply(full, .sim_base_is, NA))) next
      for (l in seq_along(by)) {
        z <- full[[l]]
        if (.sim_base_is(z)) { o <- .sim_base_one(z, paste0(what, " (stratum '", names(by)[l], "')")); z <- o$spec; last <- min(last, o$last) }
        by[[l]] <- z
      }
      new <- cz[setdiff(names(cz), c(.sim_base_keys, "rate", "shape", "location", "Q", "theta", "knots"))]
      new[["by"]] <- by
      causes[[k]] <- new
    } else if (.sim_base_is(cz)) {
      o <- .sim_base_one(cz, what)
      causes[[k]] <- o$spec; last <- min(last, o$last)
    }
  }
  list(causes = causes, last = last)
}

# one printed line for every cause whose baseline came from a table or a fit
.sim_base_text <- function(causes) {
  lab <- if (is.null(names(causes))) as.character(seq_along(causes)) else ifelse(nzchar(names(causes)), names(causes), as.character(seq_along(causes)))
  unlist(lapply(seq_along(causes), function(k) {
    cz <- causes[[k]]
    parts <- if (is.null(cz[["by"]])) list(cz) else cz[["by"]]
    lapply(seq_along(parts), function(l) {
      o <- attr(parts[[l]], "sx_origin")
      if (!is.null(o)) paste0("Baseline of cause '", lab[k], "'", if (!is.null(cz[["by"]])) paste0(" in stratum '", names(parts)[l], "'"), ": piecewise constant hazard from ",
        if (o$kind == "user") "a function on a grid" else if (o$kind == "table") "a table" else paste0("a fitted Cox model", if (!is.null(o$cause)) paste0(" (cause ", o$cause, " of csc)"), if (!is.null(o$stratum)) paste0(", stratum '", o$stratum, "'")),
        ", ", o$points, " interval(s), known up to time ", format(o$last),
        if (!is.null(o$error)) paste0("; largest difference of the baseline survival from that of the function ", format(.sx_signif(o$error, 2L))))
    })
  }))
}

# the study may not run past the last time of a table
.sim_base_end <- function(out, last) {
  end <- out@settings$tau
  times <- out@truth$times
  if (!.sx_cmp("le", end, last) || (length(times) && !.sx_cmp("le", max(times), last)))
    stop("a baseline from a table, a fitted model or a function, and a function g(t), are known up to time ", format(last, digits = 15), ": give 'tau' (or administrative censoring) no larger than that, and 'times' and 'tmax' within it", call. = FALSE)
  invisible(out)
}
