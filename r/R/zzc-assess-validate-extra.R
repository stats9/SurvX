# Statistics validated by refitting beyond the Brier score, the AUC and calibration (assess(validation = )): the calibration slope,
# Royston-Sauerbrei D and R2_D, the concordance index and sensitivity, specificity, PPV and NPV at risk cutoffs. The estimators are those of the
# apparent measures (.assess_slope, .sx_dstat, cindex, .sx_threshold_at); the validation is the one of .assess_validate: pooled out-of-fold risks
# (Hastie et al. 2009, sec. 7.10) or the optimism of the bootstrap (Efron 1983; Harrell et al. 1996). The .632+ correction (Hastie et al.
# 2009, sec. 7.11) is not used: it is defined for a prediction-error loss, not for a discrimination index.

.assess_extra_names <- c("slope", "d", "cindex", "threshold")

# the statistics of `w` for one set of risks (n x nt) and, for D and the concordance index, one score per subject; a failed statistic is NA
.vstats <- function(w, time, status, risk, times, cause, wt, clc, score, ctx) {
  nt <- length(times); nq <- length(ctx$cutoffs)
  na <- function(k) rep(NA_real_, k)
  out <- list()
  if ("slope" %in% w) out$slope <- vapply(seq_len(nt), function(j) tryCatch(if (isTRUE(ctx$binary)) .sx_binary_calibration(status, risk[, j], 0, wt, clc)$slope[1L] else .assess_slope(time, status, risk[, j], cause, ctx$z, wt, clc)[1L], error = function(e) NA_real_), numeric(1))
  if ("d" %in% w) out$d <- tryCatch(.sx_dstat(time, status, score, ctx$level)[c(1L, 5L)], error = function(e) na(2L))
  if ("cindex" %in% w) out$cindex <- tryCatch(cindex(score, time, status, cause = cause, method = ctx$method, tau = ctx$tau, level = ctx$level, weights = wt, cluster = clc,
                                                     tied_censoring = ctx$tied)$concordance, error = function(e) NA_real_)
  if ("threshold" %in% w) out$th <- tryCatch(as.double(vapply(seq_len(nt), function(j) c(t(.sx_threshold_at(time, status, risk[, j], times[j], cause, NULL, wt, ctx$cutoffs))), numeric(4L * nq))),
                                             error = function(e) na(4L * nq * nt))
  out
}

# cut a flat vector into the pieces of a template list
.vsplit <- function(flat, template) {
  ln <- lengths(template); out <- list(); a <- 0L
  for (nm in names(ln)) { out[[nm]] <- flat[a + seq_len(ln[[nm]])]; a <- a + ln[[nm]] }
  out
}

# columns (apparent and validated) of one source, one row per time, from two lists of statistics
.vcols <- function(cols, app, val, nt) {
  rep_t <- function(v) rep_len(v, nt)
  if (!is.null(app$slope)) { cols$slope <- app$slope; cols$slope_validated <- val$slope }
  if (!is.null(app$d)) { cols$d <- rep_t(app$d[1L]); cols$d_validated <- rep_t(val$d[1L]); cols$r2_d <- rep_t(app$d[2L]); cols$r2_d_validated <- rep_t(val$d[2L]) }
  if (!is.null(app$cindex)) { cols$cindex <- rep_t(app$cindex); cols$cindex_validated <- rep_t(val$cindex) }
  cols
}

# the threshold table of one source: source, time, cutoff, then each of the four values apparent and validated
.vthreshold <- function(lab, times, cutoffs, app, val) {
  nq <- length(cutoffs); nt <- length(times)
  a <- array(app, c(4L, nq, nt)); v <- array(val, c(4L, nq, nt))
  rows <- list()
  for (j in seq_len(nt)) for (q in seq_len(nq)) {
    r <- list(source = lab, time = times[j], cutoff = cutoffs[q])
    for (s in 1:4) { nm <- c("sensitivity", "specificity", "ppv", "npv")[s]; r[[nm]] <- a[s, q, j]; r[[paste0(nm, "_validated")]] <- v[s, q, j] }
    rows[[length(rows) + 1L]] <- .df(r)
  }
  do.call(rbind, rows)
}
