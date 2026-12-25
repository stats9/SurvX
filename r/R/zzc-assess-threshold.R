# Sensitivity, specificity, PPV and NPV of the predicted risk at given risk cutoffs (assess(measures = "threshold")).
#   Point values: the cumulative/dynamic ROC curve at the time (Heagerty, Lumley and Pepe 2000; Blanche, Dartigues and Jacqmin-Gadda 2013
#   for competing risks), with the predictive values of that curve, read at the cutoff by the core (sc_roc_at). The interval is the percentile
#   bootstrap (Efron and Tibshirani 1993) of subjects, whole clusters when clusters are given (ADR-034: no pointwise influence function exists
#   for these values). Resampling is the core's (.sx_resample); the censoring weights supplied or estimated for the whole sample are resampled
#   with the subjects, not estimated again.

# c(sens, spec, ppv, npv) at every cutoff (rows), NA when the curve cannot be made (no case or no control at t)
.sx_threshold_at <- function(time, status, pred, t, cause, w, cw, cutoffs) {
  nq <- length(cutoffs)
  r <- .roc_cd(time, status, cause, pred, 1L, t, 0L, 0, 0L, w, cw, NULL, NULL)
  if (r$m < 1L) return(matrix(NA_real_, nq, 4L))
  k <- seq_len(r$m)
  o <- .C("SX_roc_at", as.integer(r$m), as.double(r$thr[k]), as.double(r$sens[k]), as.double(r$spec[k]), as.double(r$ppv[k]), as.double(r$npv[k]),
          as.integer(nq), as.double(cutoffs), out = double(4L * nq), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(o$rc, "values at the cutoffs")
  matrix(ifelse(is.nan(o$out), NA_real_, o$out), nq, 4L, byrow = TRUE)
}

# cutoffs = as increasing distinct numbers, checked before anything is fitted; NULL when no values at cutoffs are asked for
.assess_cutoffs <- function(cutoffs, asked, B) {
  if (!asked) {
    if (!is.null(cutoffs)) stop("cutoffs = is used only with measures = \"threshold\"", call. = FALSE)
    return(NULL)
  }
  if (is.null(cutoffs)) stop("measures = \"threshold\" needs cutoffs =, the predicted-risk values at which to read sensitivity, specificity, PPV and NPV (for example cutoffs = c(0.1, 0.2))", call. = FALSE)
  if (!is.numeric(cutoffs) || !length(cutoffs) || anyNA(cutoffs) || any(cutoffs < 0 | cutoffs > 1)) stop("cutoffs must be numbers between 0 and 1", call. = FALSE)
  if (!is.numeric(B) || length(B) != 1L || B < 20 || B != round(B)) stop("measures = \"threshold\": B, the number of bootstrap replicates of the intervals, must be a whole number >= 20", call. = FALSE)
  sort(unique(as.double(cutoffs)))
}

.assess_threshold <- function(risks, labs, times, time, status, cause, cutoffs, W, wt, clc, level, B, seed) {
  n <- length(time); nt <- length(times); M <- length(risks); nq <- length(cutoffs)
  wcol <- function(j) if (is.null(W)) NULL else as.double(W)[((j - 1L) * n + 1L):(j * n)]
  cell <- function(k, j, q, s) (((k - 1L) * nt + (j - 1L)) * nq + (q - 1L)) * 4L + s
  point <- array(NA_real_, c(M * nt * nq * 4L))
  at <- function(rr, k, j) {
    w <- wcol(j)
    .sx_threshold_at(time[rr], status[rr], risks[[k]][rr, j], times[j], cause, if (is.null(w)) NULL else w[rr], if (is.null(wt)) NULL else wt[rr], cutoffs)
  }
  all_rows <- seq_len(n)
  for (k in seq_len(M)) for (j in seq_len(nt)) {
    v <- at(all_rows, k, j)
    for (q in seq_len(nq)) point[cell(k, j, q, 1:4)] <- v[q, ]
  }
  units <- if (is.null(clc)) as.list(all_rows) else unname(split(all_rows, clc))
  draws <- .sx_resample(length(units), as.integer(B), seed)
  vals <- matrix(NA_real_, length(point), B)
  for (b in seq_len(B)) {
    rr <- unlist(units[draws[b, ]], use.names = FALSE)
    for (k in seq_len(M)) for (j in seq_len(nt)) {
      v <- tryCatch(at(rr, k, j), error = function(e) NULL)
      if (!is.null(v)) for (q in seq_len(nq)) vals[cell(k, j, q, 1:4), b] <- v[q, ]
    }
  }
  sm <- .sx_boot_summary(vals, B, length(point), level, finite_only = TRUE)
  rows <- list()
  for (k in seq_len(M)) for (j in seq_len(nt)) for (q in seq_len(nq)) {
    i <- cell(k, j, q, 1:4)
    rows[[length(rows) + 1L]] <- .df(list(source = labs[k], time = times[j], cutoff = cutoffs[q],
      sensitivity = point[i[1L]], sensitivity_lower = sm$lower[i[1L]], sensitivity_upper = sm$upper[i[1L]],
      specificity = point[i[2L]], specificity_lower = sm$lower[i[2L]], specificity_upper = sm$upper[i[2L]],
      ppv = point[i[3L]], ppv_lower = sm$lower[i[3L]], ppv_upper = sm$upper[i[3L]],
      npv = point[i[4L]], npv_lower = sm$lower[i[4L]], npv_upper = sm$upper[i[4L]]))
  }
  notes <- paste0("sensitivity, specificity, PPV and NPV at the cutoffs: the cumulative/dynamic ROC curve at each time (Heagerty et al. 2000",
                  if (any(status > 0L & status != cause)) "; Blanche et al. 2013 with competing risks", ") read at the smallest observed risk not below the cutoff, ",
                  "a subject being positive when the predicted risk is at least the cutoff; the predictive values are those of the curve, with the prevalence of the sample; ",
                  "intervals: ", format(100 * level), "% percentile bootstrap (", B, " replicates, resampling ", if (is.null(clc)) "subjects" else "whole clusters",
                  "; Efron and Tibshirani 1993, no published study of its coverage for these values), the models are not refitted and the censoring weights are not estimated again")
  list(table = do.call(rbind, rows), notes = notes)
}
