# Pointwise percentile bootstrap band of the smooth calibration curve (item (B) of the plan for assess()).
#   Austin PC, Harrell FE, van Klaveren D (2020) Stat Med 39:2714-2742: the curve; Efron B, Tibshirani RJ (1993): the percentile interval.
#   The band is an application of the percentile bootstrap to the curve (no published study validates its coverage for the censored and
#   competing-risks curve): the note printed with the result says so. Resampling is the core's (.sx_resample), whole clusters when clusters
#   are given, the fits are the core's (SX_smooth_calibration with a grid).

# the calibrated risk of the smooth curve at the predicted risks `grid` (NA when the curve cannot be fitted)
.sx_smooth_at <- function(time, status, risk, t, cause, cw, grid) {
  n <- length(time)
  r <- .C("SX_smooth_calibration", as.integer(n), as.double(time), as.integer(status), as.integer(cause), as.double(risk),
          as.double(t), observed = double(n), out = double(3), as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw),
          as.integer(length(grid)), as.double(grid), grid_obs = double(length(grid)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc < 0L) .sx_rc(r$rc, "calibration band")
  if (r$rc == 0L) r$grid_obs else rep(NA_real_, length(grid))
}

# data frame predicted, observed (the curve), lower, upper on a grid of 49 predicted risks (the 2% to 98% quantiles), or NULL when the
# curve cannot be fitted; attribute "failed" = number of bootstrap fits that failed
.calibration_band <- function(time, status, risk, t, cause, cw, clc, B, seed, level, at = .sx_smooth_at) {
  if (!is.numeric(B) || length(B) != 1L || B < 20 || B != round(B)) stop("the number of bootstrap replicates of the band must be a whole number >= 20", call. = FALSE)
  n <- length(time)
  grid <- sort(unique(.sx_quantile(risk, seq(0.02, 0.98, length.out = 49L))))
  point <- at(time, status, risk, t, cause, cw, grid)
  if (anyNA(point)) return(NULL)
  units <- if (is.null(clc)) as.list(seq_len(n)) else unname(split(seq_len(n), clc))
  draws <- .sx_resample(length(units), as.integer(B), seed)
  vals <- matrix(NA_real_, length(grid), B)
  for (b in seq_len(B)) {
    rr <- unlist(units[draws[b, ]], use.names = FALSE)
    vals[, b] <- tryCatch(at(time[rr], status[rr], risk[rr], t, cause, cw[rr], grid), error = function(e) rep(NA_real_, length(grid)))
  }
  good <- colSums(is.na(vals)) == 0L
  if (sum(good) < 20L) return(NULL)
  a <- (1 - level) / 2
  q <- vapply(seq_along(grid), function(g) .sx_quantile(vals[g, good], c(a, 1 - a)), numeric(2))
  structure(data.frame(predicted = grid, observed = point, lower = q[1L, ], upper = q[2L, ]), failed = as.integer(B - sum(good)), B = as.integer(B))
}
