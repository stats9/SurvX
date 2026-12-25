# Cumulative incidence curves of any model, for one or several models, every cause, chosen or
# typical covariate values, the average over the sample or no covariates; drawn with base graphics
# or ggplot2. cif_data() computes the curves, cif_plot() draws them.

utils::globalVariables(c("time", "cif", "lower", "upper", "curve", "cause_label", "text", "step", "ymin", "ymax", "xend",
                         "band_lower", "band_upper", "tint", "style"))

.okabe_ito <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442")

# ----------------------------------------------------------------------------------------------
# covariate profiles
# ----------------------------------------------------------------------------------------------

# typical covariate values: the mean of numeric covariates and the most frequent level of categorical
# covariates (treatment contrasts); other terms (interactions, splines, other contrasts) at the mean of
# their columns. Returns the design row and a description.
.profile <- function(object) {
  X <- object@X; p <- ncol(X)
  if (!p) return(list(X = matrix(0, 1L, 0L), label = "no covariates"))
  asg <- attr(X, "assign"); tt <- object@terms
  row <- .sx_colmeans(X)
  if (is.null(asg)) return(list(X = matrix(row, 1L, dimnames = list(NULL, colnames(X))), label = "mean of every covariate"))
  labs <- attr(tt, "term.labels"); dc <- attr(tt, "dataClasses"); ctr <- object@contrasts
  parts <- character(0); other <- FALSE
  for (j in unique(asg)) {
    cols <- which(asg == j); lab <- labs[j]
    cls <- if (!is.null(dc) && lab %in% names(dc)) dc[[lab]] else NA_character_
    treat <- is.null(ctr[[lab]]) || identical(ctr[[lab]], "contr.treatment")
    if (!is.na(cls) && cls %in% c("factor", "character", "logical", "ordered") && treat) {
      fr <- .sx_colmeans(X[, cols, drop = FALSE]); ref_fr <- .sx_ew("complement", .sx_reduce("sum", fr))
      levs <- object@xlevels[[lab]]
      ref <- if (length(levs)) levs[1L] else if (cls == "logical") "FALSE" else "reference"
      row[cols] <- 0
      if (max(fr) > ref_fr) {
        w <- cols[which.max(fr)]; row[w] <- 1
        lev <- substring(colnames(X)[w], nchar(lab) + 1L)
      } else lev <- ref
      parts <- c(parts, paste0(lab, " = ", lev))
    } else if (length(cols) == 1L && !is.na(cls) && cls == "numeric") {
      parts <- c(parts, paste0(lab, " = ", format(signif(row[cols], 3L), trim = TRUE)))
    } else other <- TRUE
  }
  if (other) parts <- c(parts, "other terms at their mean")
  list(X = matrix(row, 1L, dimnames = list(NULL, colnames(X))), label = paste(parts, collapse = ", "))
}

# labels of the rows of newdata: row names when set, else the values of the variables that differ
.newdata_labels <- function(object, newdata) {
  rn <- rownames(newdata)
  if (!is.null(rn) && !identical(rn, as.character(seq_len(nrow(newdata))))) return(rn)
  vars <- intersect(all.vars(stats::delete.response(object@terms)), names(newdata))
  if (!length(vars)) return(paste("profile", seq_len(nrow(newdata))))
  vary <- vars[vapply(vars, function(v) length(unique(newdata[[v]])) > 1L, logical(1))]
  if (!length(vary)) vary <- vars
  # every value as it is written in the data, not padded to the decimals of the other rows
  out <- do.call(paste, c(lapply(vary, function(v) paste0(v, " = ", as.character(newdata[[v]]))), sep = ", "))
  if (anyDuplicated(out)) paste("profile", seq_len(nrow(newdata))) else out
}

# ----------------------------------------------------------------------------------------------
# refits: without covariates, or the weighted direct model for another cause
# ----------------------------------------------------------------------------------------------
.link_arg <- function(fit, k) {
  if (fit@alpha_free[k]) return("GOR")
  a <- fit@alpha_value[k]
  if (a == 0) "PH" else if (a == 1) "PO" else a
}

.frame_of <- function(fit, without_covariates) {
  ic <- .is_ic(fit)
  list(time = if (ic) fit@interval$left else fit@time, status = fit@status,
       time2 = if (ic) fit@interval$right else NULL, entry = fit@entry,
       X = if (without_covariates) matrix(0, fit@n, 0L) else fit@X,
       terms = if (without_covariates) stats::terms(stats::as.formula("~ 1")) else fit@terms,
       xlevels = if (without_covariates) list() else fit@xlevels,
       contrasts = if (without_covariates) NULL else fit@contrasts)
}

.refit_direct <- function(fit, without_covariates = FALSE, cause = NULL) {
  f <- .frame_of(fit, without_covariates)
  est <- fit@estimation
  if (est == "joint") {
    kn <- if (any(fit@baseline == "spline")) fit@knots else NULL
    links <- lapply(seq_len(fit@K), function(k) .link_arg(fit, k))
    # the refit keeps the entry times and case weights; without covariates it has no strata, time-varying effects or offsets
    mods <- list(w = fit@weights, robust = FALSE)
    if (!without_covariates) {
      f[c("offset", "offset_terms", "strata", "strata_levels", "strata_vars", "cluster")] <-
        list(fit@offset, fit@offset_terms, fit@strata, fit@strata_levels, fit@strata_vars, fit@cluster)
      mods <- list(w = fit@weights, robust = isTRUE(fit@robust),
                   co = list(values = fit@cause_offset, formulas = fit@cause_offset_formulas), tvc = fit@tvc$spec)
    }
    return(.directcif_core(fit@model_call, f, fit@baseline, links, "joint", 1L, "logistic", 3L, kn, fit@constraint, 0L, NULL, 500L, 1e-10,
                           mods = mods))
  }
  k <- if (is.null(cause)) fit@interest else cause
  kn <- if (fit@baseline[1L] == "spline" && k == fit@interest) fit@knots[[1L]] else NULL
  mods <- NULL
  if (est == "constrained") {
    # the refit keeps the entry times (in f) and case weights; with covariates also the clusters and the robust variance
    mods <- list(w = fit@weights, robust = FALSE)
    if (!without_covariates) {
      f$cluster <- fit@cluster
      mods$robust <- isTRUE(fit@robust)
    }
  }
  if (est == "weighted") {
    # the refit keeps the entry times, case weights and the weights of the censoring and entry distributions (groups, Cox
    # models, kind of entry weights); without covariates it has no strata, time-varying effects, offsets or clusters
    cz <- if (is.null(fit@cens_z)) NULL else list(X = fit@cens_z, text = fit@cens_formula)
    tz <- if (is.null(fit@trunc_z)) NULL else list(X = fit@trunc_z, text = fit@trunc_formula)
    mods <- list(w = fit@weights, cens = list(group = fit@cens_group, levels = fit@cens_levels, text = fit@cens_text,
                                              cz = cz, tz = tz, entry_weights = fit@entry_weights))
    if (!without_covariates) {
      f[c("offset", "offset_terms", "strata", "strata_levels", "strata_vars", "cluster")] <-
        list(fit@offset, fit@offset_terms, fit@strata, fit@strata_levels, fit@strata_vars, fit@cluster)
      mods$co <- list(values = fit@cause_offset, formulas = fit@cause_offset_formulas)
      mods$tvc <- fit@tvc$spec
    }
  }
  .directcif_core(fit@model_call, f, fit@baseline[1L], .link_arg(fit, 1L), est, as.integer(k),
                  if (all(is.na(fit@cond))) "logistic" else fit@cond, 3L, kn, FALSE, 0L, NULL, 500L, 1e-10,
                  variance = fit@diagnostics$variance %||% "ipcw", mods = mods)
}

# ----------------------------------------------------------------------------------------------
# curves of one model
# ----------------------------------------------------------------------------------------------
.grid_smooth <- function(tmax) .sx_seq(0, tmax, 201L)

.grid_step <- function(time, status, tmax) {
  g <- sort(unique(c(0, time[status > 0L], tmax)))
  if (length(g) > 600L) g <- unique(c(0, .sx_quantile(g, .sx_seq(0, 1, 600L), type = 1L), tmax))
  g
}

.interval <- function(Fv, se, lo_p, up_p, level, how) {
  if (how == "percentile" && !is.null(lo_p)) return(list(lower = lo_p, upper = up_p))
  .cif_interval(Fv, se, .zq(level))
}

.curve_frame <- function(model, k, profile, time, Fv, se, ci, step, method) {
  data.frame(model = model, cause = as.integer(k), profile = unname(profile), time = time, cif = as.numeric(Fv),
             se = as.numeric(se), lower = as.numeric(ci$lower), upper = as.numeric(ci$upper), step = step,
             method = method, stringsAsFactors = FALSE)
}

# rows: list(X = design rows, labels = labels) for profiles or newdata; NULL for type = "marginal"
.curves_direct <- function(fit, name, causes, rows, times, conf.int, level) {
  out <- list()
  for (k in causes) {
    f <- fit; kk <- k; rows_k <- rows
    if (f@estimation == "weighted" && k != f@interest) {
      f <- tryCatch(.refit_direct(fit, ncol(fit@X) == 0L, cause = k), error = function(e) NULL)
      if (is.null(f)) { warning(name, ": the weighted model could not be fitted for cause ", k, call. = FALSE); next }
      if (!is.null(rows$D)) rows_k$D <- rows$design(f)                       # the offsets and time-varying effects of that cause
    }
    if (f@estimation == "joint" && k > f@K) next
    usevar <- conf.int && all(is.finite(f@vcov))
    if (is.null(rows)) {                               # average over the subjects
      Xn <- f@X; nn <- nrow(Xn); nt <- length(times); p <- ncol(Xn)
      v <- if (usevar) as.double(f@vcov) else double(1)
      r <- if (f@estimation == "constrained" && (f@K > 2L || !is.null(.cc_of(f))))
        .ck_predict(f, .constrained_index(f, kk), Xn, times, usevar, v, 1L)
      else if (f@estimation == "constrained")
        .C("SX_constrained_predict_mean", as.integer(p), f@alpha_free, as.double(f@alpha_value), f@base_code,
           as.integer(.cond_codes[[f@cond]]), as.double(f@coefficients), as.integer(usevar), v,
           if (kk == f@interest) 1L else 2L, as.integer(nn), .rm(Xn), as.integer(nt), as.double(times),
           cif = double(nt), se = double(nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
      else                                             # the design of the sample (strata, time-varying effects, offsets)
        .dc_predict2(f, if (f@estimation == "joint") f@K else 1L, if (f@estimation == "joint") as.integer(kk) else 1L,
                     .dc_design(f, NULL), times, usevar, v, 1L)
      .sx_rc(r$rc, "cif_data")
      se <- if (usevar) r$se else rep(NA_real_, nt)
      out[[length(out) + 1L]] <- .curve_frame(name, k, "average over the sample", times, r$cif, se, .cif_interval(r$cif, se, .zq(level)), FALSE, "delta method")
    } else {
      for (i in seq_len(nrow(rows$X))) {
        pr <- .direct_predict(f, if (is.null(rows$D)) rows$X[i, , drop = FALSE] else .dc_rows(rows_k$D, i), times, kk, TRUE)
        se <- if (usevar) drop(pr$se) else rep(NA_real_, length(times))
        Fv <- drop(pr$cif)
        out[[length(out) + 1L]] <- .curve_frame(name, k, rows$labels[i], times, Fv, se, .cif_interval(Fv, se, .zq(level)), FALSE, "delta method")
      }
    }
  }
  do.call(rbind, out)
}

# Offsets of a csc() model for the curves (ADR-011, plan R3, option A of 2026-11-30). rows$o is the shared offset of the profile
# rows and rows$oc a list of K cause-specific parts (NULL where a cause has none): from newdata (P1: the variables must be
# there), or the sample mean for the typical profile; the average over the sample uses the offsets of the sample. The curves
# of type = "unadjusted" (models without covariates) ignore the offset, as they ignore every covariate.
.off_total <- function(o, ok) if (is.null(o)) ok else if (is.null(ok)) o else .sx_ew("add", o, ok)
.off_mean <- function(v) if (is.null(v)) NULL else as.double(.sx_colmeans(matrix(as.double(v), ncol = 1L)))

.boot_off <- function(fit, rows, adjust) {
  none <- list(has_o = 0L, o = double(1), has_oc = 0L, oc = double(1), on = double(1), ocn = double(1))
  if (!adjust || !S7::S7_inherits(fit, CSCFit) || !.csc_has_offset(fit)) return(none)
  K <- fit@K; n <- fit@n; avg <- is.null(rows); nn <- if (avg) n else nrow(rows$X)
  has_o <- !is.null(fit@offset); has_oc <- !is.null(fit@cause_offset)
  mat <- function(L, m) .rm(do.call(rbind, lapply(seq_len(K), function(k) if (is.null(L[[k]])) double(m) else as.double(L[[k]]))))
  list(has_o = as.integer(has_o), o = if (has_o) as.double(fit@offset) else double(1),
       has_oc = as.integer(has_oc), oc = if (has_oc) mat(fit@cause_offset, n) else double(1),
       on = if (has_o) as.double(if (avg) fit@offset else rows$o) else double(1),
       ocn = if (has_oc) mat(if (avg) fit@cause_offset else rows$oc, nn) else double(1))
}

.curves_boot <- function(fit, name, causes, rows, times, conf.int, level, B, seed, interval, adjust) {
  model <- if (S7::S7_inherits(fit, FineGrayFit)) 0L else 1L
  ties <- if (model == 1L && fit@ties == "breslow") 0L else 1L
  pl <- if (model == 1L) as.integer(fit@product_limit) else 1L
  # without covariates the cause-specific Cox model reduces to Nelson-Aalen hazards; with Breslow
  # increments and the product-limit survival the CIF is then exactly the Aalen-Johansen estimate
  if (model == 1L && adjust == 0L) { ties <- 0L; pl <- 1L }
  K <- max(fit@status); n <- fit@n; p <- ncol(fit@X)
  Xn <- if (is.null(rows)) fit@X else rows$X
  labels <- if (is.null(rows)) "average over the sample" else rows$labels
  avg <- as.integer(is.null(rows)); nn <- nrow(Xn); nt <- length(times); cells <- (if (avg) 1L else nn) * nt
  Bu <- if (conf.int) as.integer(B) else 0L
  of <- .boot_off(fit, rows, adjust)
  out <- list()
  for (k in causes) {
    if (k > K) next
    r <- .with_seed(seed, .C("SX_cif_bootstrap", model, as.integer(n), as.integer(p), fit@time, fit@status, .rm(fit@X),
            of$has_o, of$o, of$has_oc, of$oc, as.integer(K), as.integer(k),
            ties, pl, as.integer(adjust), as.integer(nn), .rm(Xn), of$on, of$ocn, avg, as.integer(nt), as.double(times), Bu, as.double(level),
            est = double(cells), se = double(cells), lower = double(cells), upper = double(cells), n_ok = integer(1), rc = integer(1),
            use_r = as.integer(!.seed_core(seed)), seed = as.double(seed), NAOK = TRUE, PACKAGE = "SurvX"))
    if (r$rc == -4L) { warning(name, ": the model could not be fitted for cause ", k, call. = FALSE); next }
    .sx_rc(r$rc, "cif_data")
    if (Bu > 0L && r$n_ok < Bu) warning(name, ", cause ", k, ": ", Bu - r$n_ok, " of ", Bu, " bootstrap samples could not be fitted", call. = FALSE)
    est <- .matrix_rm(r$est, cells / nt, nt)
    se <- if (Bu > 1L) .matrix_rm(r$se, cells / nt, nt) else matrix(NA_real_, cells / nt, nt)
    lo <- .matrix_rm(r$lower, cells / nt, nt); up <- .matrix_rm(r$upper, cells / nt, nt)
    for (i in seq_len(nrow(est))) {
      ci <- if (Bu > 1L) .interval(est[i, ], se[i, ], lo[i, ], up[i, ], level, interval) else list(lower = rep(NA_real_, nt), upper = rep(NA_real_, nt))
      out[[length(out) + 1L]] <- .curve_frame(name, k, labels[i], times, est[i, ], se[i, ], ci, TRUE,
                                              if (Bu > 1L) paste0("bootstrap (", r$n_ok, " samples)") else "none")
    }
  }
  do.call(rbind, out)
}

# csc() with strata, clusters or (entry, time] data and fg() with delayed entry are refitted in R (the
# bootstrap of the C++ core covers independent right-censored rows without strata)
.needs_general_boot <- function(m) {
  (S7::S7_inherits(m, CSCFit) && (!is.null(m@strata) || !is.null(m@entry) || !is.null(m@cluster))) ||
    (S7::S7_inherits(m, FineGrayFit) && (!is.null(m@entry) || .fg_extras(m)))
}

# the model refitted on rows idx of its data (zero coefficients when adjust = 0: no covariates)
.refit_rows <- function(fit, idx, adjust) {
  fb <- fit
  sub <- function(v) if (is.null(v)) NULL else v[idx]
  fb@time <- fit@time[idx]; fb@status <- fit@status[idx]; fb@X <- fit@X[idx, , drop = FALSE]; fb@n <- length(idx)
  if (S7::S7_inherits(fit, CSCFit)) {
    fb@entry <- sub(fit@entry); fb@strata <- sub(fit@strata); fb@cluster <- sub(fit@cluster)
    if (adjust) {                                          # the offsets travel with their subjects
      if (!is.null(fit@offset)) fb@offset <- fit@offset[idx]
      if (!is.null(fit@cause_offset)) fb@cause_offset <- lapply(fit@cause_offset, sub)
    } else {                                               # models without covariates: no offset either, and with these settings
      fb@offset <- NULL; fb@cause_offset <- NULL           # the cumulative incidence is the Aalen-Johansen estimate, as in .curves_boot()
      fb@ties <- "breslow"; fb@product_limit <- TRUE
    }
    fb@models <- lapply(seq_len(fit@K), function(k) {
      if (!adjust) return(list(coefficients = .zero_like(fit@models[[k]]$coefficients)))
      st <- as.integer(fb@status == k)
      if (!any(st == 1L)) stop("no events of cause ", k, call. = FALSE)
      .cox_fit(fb@time, st, fb@X, NULL, fit@ties, 50L, 1e-9, fb@entry, fb@strata, .csc_offset(fb, k))
    })
  } else {
    # everything travels with its subject; models without covariates drop the offset (as csc does)
    fb@entry <- sub(fit@entry); fb@weights <- sub(fit@weights); fb@strata <- sub(fit@strata)
    fb@cens_group <- sub(fit@cens_group); fb@cluster <- sub(fit@cluster)
    if (!is.null(fit@cens_z)) fb@cens_z <- fit@cens_z[idx, , drop = FALSE]
    if (!is.null(fit@trunc_z)) fb@trunc_z <- fit@trunc_z[idx, , drop = FALSE]
    fb@offset <- if (adjust) sub(fit@offset) else NULL
    fb@coefficients <- if (!adjust) .zero_like(fit@coefficients)
                       else .fg_fit_core(fb@time, fb@status, fb@X, fit@cause, fb@entry, fb@weights, fb@offset, fb@strata,
                                         fb@cens_group, fb@cluster, fit@entry_weights %||% "zhang", 50L, 1e-9, cens_z = fb@cens_z, trunc_z = fb@trunc_z)$coefficients
  }
  fb
}

# Fine-Gray curves for rows X in model strata s (0-based codes, NULL = one baseline) with offsets offs (NULL = none): the baseline
# of every stratum at x = 0 and offset 0 (P2), as predict() does. A stratum without events of the cause has the incidence 0. `need`: the
# strata that have events in the data; a bootstrap sample that missed all of them in one stratum is an error, so that it is counted as not fitted.
.predict_rows_fg <- function(fb, X, s, times, offs, need = NULL) {
  at <- .sx_centred(fb@X, fb@coefficients, X); X <- at$Xn
  bh <- .fg_fit_baseline(fb@time, fb@status, at$X, fb@coefficients, fb@cause, fb@entry, fb@weights, fb@offset, fb@strata,
                         fb@cens_group, fb@entry_weights %||% "zhang", cens_z = fb@cens_z, trunc_z = fb@trunc_z)
  sg <- if (is.null(s)) rep(0L, nrow(X)) else as.integer(s)
  out <- matrix(0, nrow(X), length(times))
  for (g in unique(sg)) {
    b <- bh[bh$stratum == g, , drop = FALSE]
    if (!nrow(b)) { if (g %in% need) stop("no events in a stratum", call. = FALSE); next }
    rows <- which(sg == g)
    out[rows, ] <- .sx_ph_predict(X[rows, , drop = FALSE], fb@coefficients, .step_at(b$time, b$cumhaz, times, 0), "cif",
                                  if (is.null(offs)) NULL else offs[rows])
  }
  out
}

# predicted cumulative incidence (rows x times) of cause k for covariate rows X in strata s
.predict_rows <- function(fb, X, s, times, k, offs = NULL, need = NULL) {
  if (S7::S7_inherits(fb, CSCFit)) return(.csc_cif_general(fb, X, s, times, k, offs))
  .predict_rows_fg(fb, X, s, times, offs, need)
}

.curves_boot_general <- function(fit, name, causes, rows, times, conf.int, level, B, seed, interval, adjust) {
  is_csc <- S7::S7_inherits(fit, CSCFit)
  strat <- !is.null(fit@strata)
  avg <- is.null(rows)
  if (!avg) {
    X <- rows$X; labels <- rows$labels; s <- rows$strata
    if (!adjust) X <- .zero_like(X)
    ex <- seq_len(nrow(X))
    if (strat && is.null(s)) {                                   # one curve per stratum
      L <- length(fit@strata_levels)
      ex <- rep(seq_len(nrow(X)), each = L)
      X <- X[ex, , drop = FALSE]
      s <- rep(seq_len(L) - 1L, times = length(labels))
      labels <- paste0(rep(labels, each = L), ", ", rep(fit@strata_levels, times = length(labels)))
    }
  } else labels <- "average over the sample"
  ids <- if (!is.null(fit@cluster)) fit@cluster else seq_len(fit@n)
  groups <- split(seq_len(fit@n), factor(ids, levels = unique(ids)))
  # offsets of the profile rows (all causes: the hazards of every cause enter the curve); none without covariates
  offs_rows <- NULL
  if (!avg && adjust && is_csc && .csc_has_offset(fit))
    offs_rows <- lapply(seq_len(fit@K), function(k) { v <- .off_total(rows[["o"]], rows$oc[[k]]); if (is.null(v)) NULL else v[ex] })
  if (!avg && adjust && !is_csc && !is.null(fit@offset)) offs_rows <- rows$o[ex]     # fg: one offset per row
  fb_offs <- function(fb) if (is_csc) { if (.csc_has_offset(fb)) lapply(seq_len(fb@K), function(k) .csc_offset(fb, k)) else NULL } else fb@offset
  curves <- function(fb, k, need = NULL) {
    if (avg) return(matrix(.sx_colmeans(.predict_rows(fb, if (adjust) fb@X else .zero_like(fb@X), if (strat) fb@strata else NULL, times, k, fb_offs(fb), need)), 1L))
    .predict_rows(fb, X, s, times, k, offs_rows, need)
  }
  out <- list()
  for (k in causes) {
    if (k > max(fit@status)) next
    if (!is_csc) fit@cause <- k                                  # the model of every other cause has the same covariates and settings
    full <- tryCatch(.refit_rows(fit, seq_len(fit@n), adjust), error = function(e) e)
    if (inherits(full, "error")) { warning(name, ": the model could not be fitted for cause ", k, ": ", conditionMessage(full), call. = FALSE); next }
    est <- curves(full, k)
    need <- if (!is_csc && strat) unique(as.integer(fit@strata)[fit@status == k])
    nt <- length(times); Bu <- if (conf.int) as.integer(B) else 0L
    se <- lo <- up <- matrix(NA_real_, nrow(est), nt); n_ok <- 0L
    if (Bu > 1L) {
      draws <- .sx_resample(length(groups), Bu, seed)    # core generator; the global R seed is left alone
      bs <- array(NA_real_, c(nrow(est), nt, Bu))
      for (b in seq_len(Bu)) {
        idx <- unlist(groups[draws[b, ]], use.names = FALSE)
        r <- tryCatch(suppressWarnings(curves(.refit_rows(fit, idx, adjust), k, need)), error = function(e) NULL)
        if (!is.null(r)) { bs[, , b] <- r; n_ok <- n_ok + 1L }
      }
      if (n_ok < Bu) warning(name, ", cause ", k, ": ", Bu - n_ok, " of ", Bu, " bootstrap samples could not be fitted", call. = FALSE)
      nr <- nrow(est)
      bsum <- .sx_boot_summary(bs, Bu, nr * nt, level, finite_only = TRUE)   # failed fits are NA and left out
      se <- matrix(bsum$sd, nr, nt); lo <- matrix(bsum$lower, nr, nt); up <- matrix(bsum$upper, nr, nt)
    }
    for (i in seq_len(nrow(est))) {
      ci <- if (Bu > 1L) .interval(est[i, ], se[i, ], lo[i, ], up[i, ], level, interval) else list(lower = rep(NA_real_, nt), upper = rep(NA_real_, nt))
      out[[length(out) + 1L]] <- .curve_frame(name, k, labels[i], times, est[i, ], se[i, ], ci, TRUE,
                                              if (Bu > 1L) paste0("bootstrap (", n_ok, " samples, refitted in R)") else "none")
    }
  }
  do.call(rbind, out)
}

# parametric cause-specific hazards: delta-method bands from the C++ core
.curves_parcsc <- function(fit, name, causes, rows, times, conf.int, level) {
  out <- list()
  for (k in causes) {
    if (k > fit@K) next
    if (is.null(rows)) {      # the average over the sample: the strata and offsets of the sample
      pr <- .parcsc_predict_D(fit, .parcsc_design(fit), times, k, conf.int, level, average = TRUE)
      est <- if (conf.int) pr$est else pr
      se <- if (conf.int) drop(pr$se) else rep(NA_real_, length(times))
      out[[length(out) + 1L]] <- .curve_frame(name, k, "average over the sample", times, drop(est), se,
                                              .cif_interval(drop(est), se, .zq(level)), FALSE, "delta method")
    } else for (i in seq_len(nrow(rows$X))) {
      # row i of the design (covariates, stratum indicators, offsets of the causes; .parcsc_design / .parcsc_profile)
      pr <- .parcsc_predict_D(fit, .parcsc_rows(rows$D %||% list(X = rows$X), i), times, k, conf.int, level)
      est <- drop(if (conf.int) pr$est else pr)
      se <- if (conf.int) drop(pr$se) else rep(NA_real_, length(times))
      out[[length(out) + 1L]] <- .curve_frame(name, k, rows$labels[i], times, est, se, .cif_interval(est, se, .zq(level)), FALSE, "delta method")
    }
  }
  do.call(rbind, out)
}

.refit_parcsc <- function(fit) {
  f <- list(time = fit@time, status = fit@status, X = matrix(0, fit@n, 0L), terms = stats::terms(stats::as.formula("~ 1")),
            xlevels = list(), contrasts = NULL, entry = fit@entry)
  .pcsc(fit@model_call, f, fit@dist, fit@scale, 200L, 1e-10, kn_list = lapply(fit@models, function(m) m@knots))
}

.aj_frame <- function(time, status, level, entry = NULL) {
  n <- length(time); K <- max(status)
  r <- .C("SX_aj", as.integer(n), as.integer(!is.null(entry)), if (is.null(entry)) double(1) else as.double(entry), as.double(time),
          as.integer(status), as.integer(K), 0L, time = double(n), surv = double(n),
          cif = double(n * K), se = double(n * K), m = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "Aalen-Johansen")
  m <- r$m
  list(time = r$time[seq_len(m)], cif = .matrix_rm(r$cif[seq_len(m * K)], m, K), se = .matrix_rm(r$se[seq_len(m * K)], m, K), K = K)
}

# last: NULL (the curves at `times`), or the last observed time of every group, where its curve ends
.curves_aj <- function(curves, name, causes, times, level, K, last = NULL, conf.int = TRUE) {
  out <- list(); grid <- times
  for (g in names(curves)) for (k in causes) {
    if (k > K) next
    cv <- curves[[g]]
    if (!is.null(last)) times <- sort(unique(c(grid[grid <= last[[g]]], last[[g]])))
    Fv <- .step_at(cv$time, cv[[paste0("cif.", k)]], times, 0)
    se <- if (conf.int) .step_at(cv$time, cv[[paste0("se.", k)]], times, 0) else rep(NA_real_, length(times))
    fr <- .curve_frame(name, k, g, times, Fv, se, .cif_interval(Fv, se, .zq(level)), TRUE, "delta method")
    if (!is.null(cv[[paste0("band.lower.", k)]])) {   # simultaneous band of aj(band = ), missing outside its range
      bl <- cv[[paste0("band.lower.", k)]]; bu <- cv[[paste0("band.upper.", k)]]
      fr$band_lower <- .step_at(cv$time, bl, times, NA_real_); fr$band_upper <- .step_at(cv$time, bu, times, NA_real_)
    }
    out[[length(out) + 1L]] <- fr
  }
  do.call(rbind, out)
}

# the last observed time of every group of an Aalen-Johansen estimate
.aj_last <- function(m) stats::setNames(vapply(seq_along(m@curves), function(g) max(m@time[as.integer(m@group) == g]), 1), names(m@curves))

# the level of the intervals: the one given, or that of the aj() estimates among the models when they have one level in common, or 0.95
.cif_level <- function(models, level) {
  if (!is.null(level)) return(level)
  own <- unique(unlist(lapply(models, function(m) if (S7::S7_inherits(m, AJFit)) m@level)))
  if (length(own) == 1L) own else 0.95
}

# models without a band get missing band columns when another model has one
.add_band_cols <- function(d, any_band) {
  if (any_band) for (v in c("band_lower", "band_upper")) if (!v %in% names(d)) d[[v]] <- NA_real_
  d
}

# ----------------------------------------------------------------------------------------------
# cif_data()
# ----------------------------------------------------------------------------------------------

#' Cumulative incidence curves of fitted models
#'
#' @description
#' Computes the cumulative incidence function of every cause for one or several models, at chosen
#' covariate values, at typical covariate values, as the average over the sample, or from the same
#' models fitted without covariates. \code{cif_plot()} draws the result; \code{cif_data()} returns it
#' as a data frame for tables or other graphics.
#'
#' \strong{Use it when} the cumulative incidence of every cause is to be shown or tabulated over
#' time for competing-risks models, at chosen or typical covariate values or averaged over the sample,
#' with pointwise confidence intervals, or when several models (or a model and the non-parametric
#' estimate) are to be compared on one plot.
#'
#' \strong{Use something else when} predictions are wanted only at a few times
#' (\code{\link{predict.SurvX}}, faster and without bootstrap); when standardised risks under
#' interventions, their differences and ratios with standard errors are the target
#' (\code{\link{adjusted_risk}}); for one event type (\code{plot(km(...))}, or \code{predict} of a
#' \code{\link{cox}} or \code{\link{parsurv}} model); or when the predictive accuracy of the model is
#' the question (\code{\link{assess}}).
#' @param x a model fitted by \code{\link{directcif}}, \code{\link{fg}} or \code{\link{csc}} (Cox or parametric baseline), an
#'   \code{\link{aj}} estimate, or a named list of these for a comparison (models with the same event types; the names must differ).
#' @param newdata data frame of covariate values, one curve per row; every value must be known. It is refused when \code{x} has only
#'   \code{\link{aj}} estimates, which have no covariates.
#' @param cause causes to show: whole numbers from 1 to the number of causes of the model; default all.
#' @param type \code{"profile"}, \code{"marginal"} or \code{"unadjusted"}; see Details. Without effect on an \code{\link{aj}} estimate.
#' @param times time points; default a fine grid (direct models) or the event times (step functions). The curve of a group of an \code{\link{aj}}
#'   estimate ends at the last observed time of the group; \code{cif_data()} gives values after it only at \code{times} that are asked for
#'   (the last value, as \code{predict}), and \code{cif_plot()} does not draw them.
#' @param conf.int compute pointwise confidence intervals and standard errors; with \code{FALSE} these columns are missing.
#' @param level confidence level; \code{NULL} (default): the level of the fit for an \code{\link{aj}} estimate (for several models that of the
#'   \code{aj()} estimates among them, when it is the same), and 0.95 for the other models.
#' @param B number of bootstrap samples for Fine-Gray and cause-specific Cox models; with fewer than 2 there are no intervals.
#' @param seed seed of the bootstrap: a whole number, or \code{NULL} (default) to take the seed
#'   from the random numbers of the session (so that \code{set.seed()} before the call governs the
#'   result). With \code{rng = "R"} and a number the state of the session's generator is left as it
#'   was; with \code{rng = "core"} a whole number is required.
#' @param rng random number generator of the resampling: \code{"R"} (default), R's own
#'   generator (see \code{RNGkind()}), or \code{"core"}, the generator of the C++ core, which is
#'   seeded by \code{seed} and leaves R's generator alone. The Python package uses the same core
#'   generator, so the same \code{seed} gives the same draws there. The two choices give different
#'   results.
#' @param interval \code{"cloglog"} or \code{"percentile"} for bootstrap intervals.
#' @param layout \code{"panels"} (one panel per cause), \code{"overlay"} (all causes in one panel) or
#'   \code{"stacked"} (the cumulative incidences of the causes stacked on each other, with the
#'   event-free probability on top; one panel per model and covariate profile; with some of the causes in \code{cause} the area on
#'   top is the probability of no event of these causes).
#' @param risk.table show the number of subjects at risk under the time axis; with delayed entry only subjects who have entered are counted.
#' @param legend show the legend.
#' @param caption a note printed under the figure: a string, or \code{NULL} (default) for none. A logical value (earlier use) is
#'   read as a switch of the subtitle: \code{FALSE} removes it.
#' @param band draw the simultaneous confidence band of an \code{\link{aj}} estimate fitted with \code{band =} (default
#'   \code{TRUE}): dotted step lines above and below the curve, over the range where the band is defined. Nothing is drawn
#'   for other models or for an estimate without a band; \code{band = FALSE} omits it. \code{cif_data()} returns the band
#'   as the columns \code{band_lower} and \code{band_upper} (missing outside the range and for models without a band).
#' @param reference add the Aalen-Johansen estimate of the whole sample for comparison.
#' @param mark.times time points (finite, non-negative) at which the values of the curves are written on the plot, computed at exactly these times;
#'   \code{NULL}: none. A time outside the drawn part of a curve is left out; not used with \code{layout = "stacked"}.
#' @param percent label the probability axis in percent.
#' @param grid draw light horizontal grid lines.
#' @param labels labels of the curves (model and profile combinations), in the order of the legend.
#' @param cause.names names of the causes, e.g. \code{c("relapse", "death")}; one for each cause, without missing values.
#' @param col,lty,lwd colours, line types and width of the curves; colours and types are recycled. When not given, every curve has a
#'   colour and a line type of its own. With \code{layout = "overlay"} the line type shows the cause and the colour the curve (the cause
#'   as well when there is one curve); with \code{layout = "stacked"} \code{col} gives the colours of the causes and the other two are not used.
#' @param title,subtitle,xlab,ylab the texts of the figure: the package text when not given (no title; the subtitle states the
#'   covariate values used, the level of the intervals and the simultaneous band, the axis titles are \dQuote{Time} and the quantity), a string to replace it, \code{NULL} to remove it.
#'   \code{main} is the earlier name of \code{title}.
#' @param main earlier name of \code{title}.
#' @param xlim,ylim limits of the axes.
#' @param cex size of all text, relative to the device font (default 0.85). With
#'   \code{engine = "ggplot2"} the theme's base size is \code{12 * cex} points.
#' @param engine \code{"base"} (default, no dependencies) or \code{"ggplot2"} (returns a ggplot object;
#'   the table of numbers at risk is not drawn).
#' @param ... passed to \code{plot.default} (base engine).
#' @details
#' \describe{
#'   \item{\code{type = "profile"} (default)}{one curve at typical covariate values: the mean of every
#'     numeric covariate and the most frequent level of every categorical covariate.}
#'   \item{\code{newdata}}{one curve for every row; \code{type} is then ignored.}
#'   \item{\code{type = "marginal"}}{the average of the predicted curves of all subjects.}
#'   \item{\code{type = "unadjusted"}}{the same model fitted without covariates (for a direct model the
#'     parametric curve of Jeong and Fine 2006; for Fine-Gray the model with all coefficients zero; for cause-specific Cox the
#'     Aalen-Johansen estimate, also with delayed entry; with strata one curve per stratum).}
#' }
#' A \code{\link{csc}} model with \code{offset()} or \code{cause_offset} is supported (Cox or parametric baseline): with
#' \code{newdata} every offset variable must be in \code{newdata} (an error otherwise, never a silent 0); the typical
#' profile uses the sample mean of each offset; the marginal curve uses the offsets of the sample; and
#' \code{type = "unadjusted"} ignores them, like every covariate. In the bootstrap (Cox baseline) the offsets are resampled with
#' their subjects. A \code{\link{csc}} model with a parametric baseline and \code{strata()} gives one typical profile per
#' stratum, uses the stratum of every row of \code{newdata} and of the sample (marginal curve); its \code{type = "unadjusted"}
#' curves are those of the parametric models fitted without covariates, strata and offsets.
#'
#' Curves of all causes are computed: a Fine-Gray model is refitted for every other cause and a
#' weighted direct model is refitted for every other cause, with the same covariates, weights, strata, clusters, offsets and entry times.
#'
#' Pointwise confidence intervals: delta method for direct models, parametric cause-specific models and the Aalen-Johansen estimator,
#' nonparametric bootstrap of the subjects, or of whole clusters for a fit with \code{cluster()}, for Fine-Gray and cause-specific Cox models (Efron and
#' Tibshirani 1993); both on the complementary log-log scale, \eqn{F^{\exp(\pm z\,se/(F \log F))}},
#' so that the limits stay in [0, 1]. \code{interval = "percentile"} gives bootstrap percentile limits instead.
#' @section Interpreting the curves and intervals:
#' \itemize{
#'   \item A \emph{profile} curve is the risk of one kind of subject (the typical one, or the rows of
#'     \code{newdata}); a \emph{marginal} curve is the average risk of the population of the data
#'     (standardisation), the natural choice for comparing treatments "as if everybody had received
#'     each"; an \emph{unadjusted} curve ignores the covariates and shows how the model compares with
#'     the data.
#'   \item The intervals (shaded) are pointwise: each covers the true incidence at its own time with the stated
#'     probability; they are not a band for the whole curve. The simultaneous band of \code{aj(band = )} (dotted) is. Parametric models (\code{directcif},
#'     parametric \code{csc}) use the delta method; Fine-Gray and Cox-baseline \code{csc} fits use the
#'     bootstrap (\code{B} resamples of subjects, or of clusters with \code{cluster()}), with
#'     \code{seed} (or \code{set.seed()} before the call) for reproducibility.
#'   \item \code{reference = TRUE} adds the Aalen-Johansen estimate: a model whose unadjusted curve
#'     departs from it fits the data poorly. With delayed entry the estimate uses the entry times of the fit.
#' }
#' @section Messages and common problems:
#' \itemize{
#'   \item "cif_data() takes models fitted by directcif(), fg(), csc() or an aj() estimate; an object of
#'     class ...": other models (for one event type, for example) are refused with their class.
#'   \item Models with \code{\link{frailty}} terms are refused: the curve of a subject depends on the
#'     frailty of its cluster; the message points to \code{predict(fit, newdata, times, frailty = ...)}.
#'   \item A warning "the cumulative incidences of the causes add up to more than 1": separate
#'     Fine-Gray models of the causes need not be compatible; use \code{\link{csc}} for curves that
#'     form one competing-risks model.
#'   \item "newdata has missing values in row(s) ...": a curve needs every covariate; \code{predict()} returns a missing value for such a row.
#'   \item "... the estimated incidences of the causes together passed 1 and were limited to 1" (warning): a row of \code{newdata} lies far
#'     outside the data, or very few subjects are at risk at some event times; the curves of such a row are not reliable.
#'   \item "the models have different event types": the models of a list must have the same number of causes.
#'   \item "... the model could not be fitted for cause ..." (warning): the curves of that cause are left out.
#'   \item "... the model could not be fitted without covariates" (\code{type = "unadjusted"}): the
#'     refit without covariates failed; the message gives the reason.
#'   \item "reference = TRUE (Aalen-Johansen) is not available for interval-censored data".
#'   \item Bootstrap intervals take time for large data; reduce \code{B} for exploration and set
#'     \code{conf.int = FALSE} to see the curves first.
#' }
#' @section Works with:
#' Fits of \code{\link{fg}}, \code{\link{csc}} (Cox or parametric baseline), \code{\link{directcif}}
#' (also interval-censored) and \code{\link{aj}} estimates, alone or as a named list; fits with
#' delayed entry, weights, strata, clusters and offsets are bootstrapped with the same settings.
#' \code{plot()} of these models calls \code{cif_plot()}. Refused with a message: models with
#' \code{\link{frailty}} terms and models for one event type (\code{\link{cox}}, \code{\link{parsurv}},
#' \code{\link{cure}}), whose survival curves come from \code{predict}.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' a data frame with the columns \code{model, cause, profile, time, cif, se, lower, upper, step,
#'   method}; attribute \code{"description"} says which covariate values were used.
#' @references
#' Jeong J-H, Fine JP (2006) J R Stat Soc C 55:187-200.
#' Efron B, Tibshirani RJ (1993) An Introduction to the Bootstrap. Chapman and Hall, New York.
#' Kalbfleisch JD, Prentice RL (2002) The Statistical Analysis of Failure Time Data, 2nd ed. Wiley,
#'   Section 8.2 (cumulative incidence functions).
#'
#' All references: \code{sx_references("cif_data")}.
#' @seealso
#' \code{\link{aj}}, \code{\link{fg}}, \code{\link{csc}}, \code{\link{directcif}},
#' \code{\link{predict.SurvX}}, \code{\link{hazard_plot}}.
#' @examples
#' set.seed(6)
#' n <- 300
#' x <- rbinom(n, 1, 0.5)
#' t1 <- rexp(n, 0.4 * exp(0.6 * x)); t2 <- rexp(n, 0.3); cens <- runif(n, 0, 4)
#' d <- data.frame(time = pmin(t1, t2, cens), x = x)
#' d$status <- ifelse(d$time == cens, 0, ifelse(t1 < t2, 1, 2))
#' fit <- directcif(Event(time, status) ~ x, d)
#' head(cif_data(fit))
#' cif_plot(fit)
#' cif_plot(fit, newdata = data.frame(x = 0:1), cause = 1, risk.table = FALSE)
#' cif_plot(list("direct PH" = fit, "Fine-Gray" = fg(Event(time, status) ~ x, d)), B = 50)
#' cif_plot(fit, layout = "stacked", conf.int = FALSE)
#' @export
cif_data <- function(x, newdata = NULL, cause = NULL, type = c("profile", "marginal", "unadjusted"), times = NULL,
                     conf.int = TRUE, level = NULL, B = 200L, seed = NULL, rng = c("R", "core"),
                     interval = c("cloglog", "percentile")) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  if (is.data.frame(newdata) && !nrow(newdata)) stop("newdata has no rows", call. = FALSE)
  given <- !is.null(seed)
  type <- match.arg(type); interval <- match.arg(interval)
  models <- if (is.list(x) && !S7::S7_inherits(x)) x else list(x)
  if (!length(models) || is.data.frame(x)) stop("cif_data() and cif_plot(): x must be a fitted model, or a list of fitted models", call. = FALSE)
  names(models) <- .cif_names(models)
  for (m in models) .sx_no_supermodel(m, "cif_data()")
  for (m in models) if (!S7::S7_inherits(m) || is.null(tryCatch(m@status, error = function(e) NULL)))
    stop("cif_data() takes models fitted by directcif(), fg(), csc() or an aj() estimate; an object of class '", class(m)[1L],
         "' is not one of them", call. = FALSE)
  drawn <- isTRUE(conf.int) && B > 1L && any(vapply(models, function(m) S7::S7_inherits(m, FineGrayFit) || S7::S7_inherits(m, CSCFit), logical(1)))
  seed <- .resolve_seed(seed, rng, need = drawn)             # no random numbers are taken from the session when there is no bootstrap
  level <- .cif_level(models, level)
  ref <- models[[1L]]
  K <- max(ref@status)
  causes <- if (is.null(cause)) seq_len(K) else as.integer(cause)
  if (anyNA(causes) || any(causes < 1L | causes > K))
    stop("cause must be a whole number from 1 to ", K, " (the event types of the model)", call. = FALSE)
  Ks <- vapply(models, function(m) as.integer(max(m@status)), 1L)
  if (length(unique(Ks)) > 1L)
    stop("cif_data() and cif_plot(): the models have different event types (", paste0("'", names(models), "': ", Ks, ifelse(Ks == 1L, " cause", " causes"), collapse = ", "),
         "); give the models of one set of event types", call. = FALSE)
  if (!is.null(newdata) && all(vapply(models, function(m) S7::S7_inherits(m, AJFit), logical(1))))
    stop("newdata: an aj() estimate has no covariates; its curves are those of the groups of its formula", call. = FALSE)
  causes <- unique(causes)
  tmax <- max(ref@time)
  if (!is.null(newdata)) type <- "newdata"
  out <- list(); desc <- character(0)
  for (nm in names(models)) {
    m <- models[[nm]]
    if (S7::S7_inherits(m, AJFit)) {
      tg <- if (is.null(times)) .grid_step(m@time, m@status, tmax) else times
      out[[nm]] <- .curves_aj(m@curves, nm, causes, tg, level, m@K, if (is.null(times)) .aj_last(m), conf.int)
      next
    }
    is_direct <- S7::S7_inherits(m, DirectCIFFit)
    is_par <- S7::S7_inherits(m, ParCSCFit)
    if (S7::S7_inherits(m, FrailtyFit))
      stop("cif_data() does not take a model with frailty(): the curve of a subject depends on the frailty of its cluster. ",
           "predict(fit, newdata, times, frailty = \"marginal\") gives the cumulative incidence for a new cluster (fg() with frailty()) ",
           "and frailty = \"conditional\" for the average cluster.", call. = FALSE)
    if (!is_direct && !is_par && !S7::S7_inherits(m, FineGrayFit) && !S7::S7_inherits(m, CSCFit))
      stop("cif_data() takes models fitted by directcif(), fg(), csc() or an aj() estimate; an object of class '", class(m)[1L],
           "' is not one of them (for one event type, predict() gives the survival curves)", call. = FALSE)
    general <- .needs_general_boot(m)
    tg <- if (!is.null(times)) times else if (is_direct || is_par) .grid_smooth(tmax) else .grid_step(m@time, m@status, tmax)
    rows <- NULL; adjust <- 1L; fit <- m
    if (type == "newdata") {
      rows <- list(X = .sx_newX(m, newdata), labels = .newdata_labels(m, newdata),
                   strata = if (general && !is.null(m@strata)) .sx_newstrata(m, newdata) else NULL)
      if (S7::S7_inherits(m, FineGrayFit) && !is.null(m@offset)) rows$o <- .sx_newoffset(m, newdata)   # P1
      if ((S7::S7_inherits(m, CSCFit) || is_par) && .csc_has_offset(m)) {   # P1: the offset variables must be in newdata
        rows$o <- .sx_newoffset(m, newdata)
        rows$oc <- lapply(seq_len(m@K), function(k) .csc_cause_only(m, k, newdata))
      }
    } else if (type == "profile") {
      pf <- .profile(m); rows <- list(X = pf$X, labels = "typical covariate values"); desc[nm] <- pf$label
      if (S7::S7_inherits(m, FineGrayFit) && !is.null(m@offset)) {   # the typical subject has the mean offset (option A)
        rows$o <- .off_mean(m@offset)
        desc[nm] <- paste0(pf$label, "; offset at its sample mean")
      }
      if ((S7::S7_inherits(m, CSCFit) || is_par) && .csc_has_offset(m)) {   # the typical subject has the mean offset
        rows$o <- .off_mean(m@offset)
        rows$oc <- if (is.null(m@cause_offset)) NULL else lapply(m@cause_offset, .off_mean)
        desc[nm] <- paste0(pf$label, "; offset at its sample mean")
      }
    } else if (type == "unadjusted") {
      if (is_direct || is_par) {
        fit <- tryCatch(if (is_par) .refit_parcsc(m) else .refit_direct(m, TRUE),
                        error = function(e) stop(nm, ": the model could not be fitted without covariates: ", conditionMessage(e), call. = FALSE))
        rows <- list(X = matrix(0, 1L, 0L), labels = "without covariates")
      } else {
        rows <- list(X = matrix(0, 1L, ncol(m@X)), labels = "without covariates"); adjust <- 0L
      }
    }
    if (is_direct && !is.null(rows) && type != "unadjusted" && .dc_has_design(m)) {   # strata, time-varying effects, offsets
      rows$design <- if (type == "newdata") function(fit) .dc_design(fit, newdata) else .dc_profile
      rows$D <- rows$design(m)
      rows$X <- rows$D$X
      if (type != "newdata") { rows$labels <- rows$D$labels; desc[nm] <- rows$D$desc }
    }
    if (is_par && !is.null(rows) && type != "unadjusted") {   # strata (one profile row per stratum) and offsets of the rows
      rows$D <- if (type == "newdata") .parcsc_design(m, newdata) else .parcsc_profile(m)
      rows$X <- rows$D$X
      if (type != "newdata") rows$labels <- rows$D$labels
    }
    if (type == "newdata") .complete_rows(list(X = rows$X, offset = rows$o, offsets = rows$oc, strata = rows$strata, design = unclass(rows$D)), "cif_data() and cif_plot()")
    out[[nm]] <- if (is_par) .curves_parcsc(fit, nm, causes, rows, tg, conf.int, level)
                 else if (is_direct) .curves_direct(fit, nm, causes, rows, tg, conf.int, level)
                 else if (general) .curves_boot_general(fit, nm, causes, rows, tg, conf.int, level, B, seed, interval, adjust)
                 else .curves_boot(fit, nm, causes, rows, tg, conf.int, level, B, seed, interval, adjust)
  }
  any_band <- any(vapply(out, function(o) "band_lower" %in% names(o), logical(1)))
  d <- do.call(rbind, lapply(out, .add_band_cols, any_band = any_band))
  if (is.null(d)) stop("no curve could be computed", call. = FALSE)
  rownames(d) <- NULL
  .fg_sum_guard(d, names(models)[vapply(models, function(m) S7::S7_inherits(m, FineGrayFit), logical(1))])
  attr(d, "description") <- if (type != "newdata" && all(vapply(models, function(m) S7::S7_inherits(m, AJFit), logical(1)))) NULL else switch(type,
    profile = if (length(unique(desc)) <= 1L) paste0("Typical covariate values: ", desc[1L], " (mean of numeric, most frequent level of categorical covariates)")
              else paste0("Typical covariate values (mean of numeric, most frequent level of categorical covariates): ", paste0(names(desc), ": ", desc, collapse = "; ")),
    marginal = "Average of the predicted curves of all subjects",
    unadjusted = "Models fitted without covariates",
    newdata = "Covariate values given in newdata")
  attr(d, "level") <- level
  if (drawn) attr(d, "seed") <- as.integer(seed)
  attr(d, "risk_time") <- ref@time
  attr(d, "risk_entry") <- tryCatch(ref@entry, error = function(e) NULL)
  attr(d, "groups") <- if (S7::S7_inherits(ref, AJFit)) ref@group else NULL
  if (!drawn) seed <- NULL
  .sx_record(d, "cif_data", environment(), c("x", "newdata"), given)
}

# Guard rail (plan R7, ROADMAP 0.4): Fine-Gray models of different causes are fitted separately, so their
# cumulative incidences need not add up to at most one. Austin, Putter, Lee and Steyerberg (2022); Bonneville,
# de Wreede and Putter (2024), JRSS-A 187(3):580-593. Sums and comparisons run in the core.
.fg_sum_guard <- function(d, fg_names) {
  for (nm in fg_names) {
    s <- d[d$model == nm, , drop = FALSE]
    if (length(unique(s$cause)) < 2L) next
    bad <- character(0)
    for (pr in unique(s$profile)) {
      sp <- s[s$profile == pr, , drop = FALSE]
      if (!all(is.finite(sp$cif))) next                      # an unknown incidence: a covariate value too far from the data
      ca <- sort(unique(sp$cause)); tg <- sort(unique(sp$time))
      M <- matrix(vapply(ca, function(k) { c_ <- sp[sp$cause == k, , drop = FALSE]; c_ <- c_[order(c_$time), , drop = FALSE]; .step_at(c_$time, c_$cif, tg, 0) },
                         numeric(length(tg))), ncol = length(ca))
      cum <- .sx_cumsum_rows(M)
      if (length(which(.sx_cmp("gt", cum[, ncol(cum)], .sx_ew("add", 1, 1e-9))))) bad <- c(bad, pr)
    }
    if (length(bad))
      warning(nm, ": the cumulative incidences of the causes add up to more than 1 (", paste(bad, collapse = "; "),
              "). Fine-Gray models of different causes are fitted separately and need not be compatible; ",
              "do not read them as one competing-risks model (Austin et al. 2022; Bonneville et al. 2024). ",
              "Use csc() for the joint cumulative incidences.", call. = FALSE)
  }
  invisible(NULL)
}

# The names of the models: those given; one model without a name has that of its kind, several without any names are "model 1", "model 2", ...; in a
# list with some names the others have that of their kind, with the number where two are alike.
.cif_names <- function(models) {
  nm <- names(models)
  if (is.null(nm)) return(if (length(models) == 1L) .model_label(models[[1L]]) else paste("model", seq_along(models)))
  none <- is.na(nm) | !nzchar(nm)
  if (anyDuplicated(nm[!none])) stop("cif_data() and cif_plot(): the names of the models must differ from each other", call. = FALSE)
  nm[none] <- vapply(models[none], .model_label, character(1))
  again <- none & nm %in% nm[duplicated(nm)]
  nm[again] <- paste0(nm[again], " (model ", which(again), ")")
  nm
}

.model_label <- function(m) {
  if (S7::S7_inherits(m, AJFit)) return("Aalen-Johansen")
  if (S7::S7_inherits(m, FineGrayFit)) return("Fine-Gray")
  if (S7::S7_inherits(m, CSCFit)) return("cause-specific Cox")
  if (S7::S7_inherits(m, ParCSCFit)) return(.par_name(m))
  if (S7::S7_inherits(m, DirectCIFFit))
    return(paste0("direct ", m@baseline[1L], " ", m@link[1L], if (m@estimation != "joint") paste0(", ", m@estimation),
                  if (!is.null(.cc_of(m))) ", timing"))
  "model"
}

# ----------------------------------------------------------------------------------------------
# cif_plot()
# ----------------------------------------------------------------------------------------------

#' @rdname cif_data
#' @export
cif_plot <- function(x, newdata = NULL, cause = NULL, type = c("profile", "marginal", "unadjusted"),
                     layout = c("panels", "overlay", "stacked"), times = NULL, conf.int = TRUE, level = NULL,
                     B = 200L, seed = NULL, rng = c("R", "core"), interval = c("cloglog", "percentile"),
                     risk.table = TRUE, legend = TRUE,
                     caption = NULL, band = TRUE, reference = FALSE, mark.times = NULL, percent = FALSE, grid = FALSE,
                     labels = NULL, cause.names = NULL, col = NULL, lty = NULL, lwd = 2, title = NULL, subtitle = .sx_auto,
                     xlab = .sx_auto, ylab = .sx_auto, main = NULL, xlim = NULL, ylim = NULL, cex = 0.85,
                     engine = c("base", "ggplot2"), ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  type <- match.arg(type); layout <- match.arg(layout); engine <- match.arg(engine); interval <- match.arg(interval)
  if (!is.null(times) && is.numeric(times) && !any(times > 0)) stop("nothing to plot: times must hold a time later than 0", call. = FALSE)
  if (!is.null(mark.times) && !(is.numeric(mark.times) && all(is.finite(mark.times)) && all(mark.times >= 0)))
    stop("mark.times must be NULL or finite, non-negative times", call. = FALSE)
  if (!is.null(cause.names) && !(is.character(cause.names) && length(cause.names) && !anyNA(cause.names)))
    stop("cause.names must be NULL or texts, one name for each cause, without missing values", call. = FALSE)
  # texts (project rule 15 (5)): `main` is the earlier name of `title`; a logical `caption` (earlier use) switches the description
  # printed under the title, now `subtitle`; a string or NULL `caption` is the note under the figure
  if (is.null(title)) title <- main
  if (is.logical(caption) && length(caption) == 1L && !is.na(caption)) { if (!caption) subtitle <- NULL; caption <- NULL }
  xlab <- if (inherits(xlab, "sx_auto")) "Time" else if (is.null(xlab)) "" else xlab
  ylab <- if (inherits(ylab, "sx_auto")) NULL else if (is.null(ylab)) "" else ylab
  note <- caption; main <- title
  if (layout == "stacked") conf.int <- FALSE
  d <- cif_data(x, newdata = newdata, cause = cause, type = type, times = times, conf.int = conf.int, level = level,
                B = B, seed = seed, rng = rng, interval = interval)
  level <- attr(d, "level")
  if (!is.null(times)) {                                 # no curve of an aj() estimate is drawn beyond the last observed time of its group
    ms <- if (is.list(x) && !S7::S7_inherits(x)) x else list(x); nm <- unique(d$model); keep <- rep(TRUE, nrow(d))
    if (length(nm) == length(ms)) for (j in seq_along(ms)) if (S7::S7_inherits(ms[[j]], AJFit)) {
      i <- d$model == nm[j]; keep[i] <- d$time[i] <= .aj_last(ms[[j]])[d$profile[i]]
    }
    if (!all(keep)) { at <- attributes(d); d <- d[keep, , drop = FALSE]; for (a_ in setdiff(names(at), c("names", "row.names", "class"))) attr(d, a_) <- at[[a_]] }
  }
  ref0 <- if (is.list(x) && !S7::S7_inherits(x)) x[[1L]] else x
  if (.is_ic(ref0)) {
    # interval-censored data: neither numbers at risk nor the Aalen-Johansen reference are defined
    risk.table <- FALSE
    if (isTRUE(reference)) stop("reference = TRUE (Aalen-Johansen) is not available for interval-censored data", call. = FALSE)
  }
  if (isTRUE(reference)) {
    ref <- if (is.list(x) && !S7::S7_inherits(x)) x[[1L]] else x
    a <- .aj_frame(ref@time, ref@status, level, .sx_slot(ref, "entry"))
    cv <- data.frame(time = a$time, a$cif, a$se); names(cv) <- c("time", paste0("cif.", seq_len(a$K)), paste0("se.", seq_len(a$K)))
    tg <- .grid_step(ref@time, ref@status, max(ref@time))
    ra <- .curves_aj(list("all subjects" = cv), "Aalen-Johansen", unique(d$cause), tg, level, a$K)
    if (!conf.int) ra$lower <- ra$upper <- NA_real_
    keep <- list(description = attr(d, "description"), level = attr(d, "level"), risk_time = attr(d, "risk_time"), risk_entry = attr(d, "risk_entry"), groups = attr(d, "groups"))
    ba <- "band_lower" %in% names(d)
    d <- rbind(.add_band_cols(d, ba), .add_band_cols(ra, ba))
    for (a_ in names(keep)) if (!is.null(keep[[a_]])) attr(d, a_) <- keep[[a_]]
  }
  if (!nrow(d)) stop("nothing to plot", call. = FALSE)
  # the values at mark.times are computed at these times: the points of a drawn curve lie on a grid
  mk <- NULL; ma <- if (layout != "stacked") if (length(mark.times)) sort(unique(as.double(mark.times)))
  if (length(ma)) {
    mk <- suppressWarnings(cif_data(x, newdata = newdata, cause = unique(d$cause), type = type, times = ma, conf.int = FALSE))[c("model", "profile", "cause", "time", "cif")]
    if (isTRUE(reference)) mk <- rbind(mk, .curves_aj(list("all subjects" = cv), "Aalen-Johansen", unique(d$cause), ma, level, a$K)[names(mk)])
  }
  if (!is.logical(band) || length(band) != 1L || is.na(band)) stop("band must be TRUE or FALSE", call. = FALSE)
  if (!band || !"band_lower" %in% names(d) || !any(is.finite(d$band_lower))) d$band_lower <- d$band_upper <- NULL
  # one key per curve: model and profile (only what distinguishes the curves)
  # (the Aalen-Johansen reference curve does not count as a profile, so that a comparison of models at one
  # profile is labelled by the model names only)
  nmod <- length(unique(d$model)); nprof <- length(unique(d$profile[d$model != "Aalen-Johansen"]))
  d$curve <- if (nmod > 1L && nprof > 1L) paste0(d$model, ": ", d$profile) else if (nmod > 1L) d$model else d$profile
  keys <- unique(d$curve)
  if (!is.null(labels)) { if (length(labels) != length(keys)) stop("labels must have ", length(keys), " elements", call. = FALSE); d$curve <- labels[match(d$curve, keys)]; keys <- labels }
  if (!is.null(mk)) {                                    # on the drawn part of each curve
    key <- function(z, ...) paste(z$model, z$profile, ..., sep = "\r")
    mk$curve <- d$curve[match(key(mk), key(d))]
    ends <- tapply(d$time, key(d, d$cause), max); starts <- tapply(d$time, key(d, d$cause), min); own <- key(mk, mk$cause)
    mk <- mk[!is.na(mk$curve) & own %in% names(ends) & mk$time <= ends[own] & mk$time >= starts[own], , drop = FALSE]
  }
  causes <- sort(unique(d$cause))
  cn <- if (is.null(cause.names)) paste("Cause", causes)
        else if (length(cause.names) >= max(causes)) as.character(cause.names)[causes]            # by the number of the cause
        else if (length(cause.names) == length(causes)) as.character(cause.names)                 # one for each cause drawn
        else stop("cause.names must have one name for each cause (", max(causes), ")", call. = FALSE)
  if (anyDuplicated(cn)) stop("cause.names must differ from each other", call. = FALSE)
  d$cause_label <- factor(cn[match(d$cause, causes)], levels = cn)
  cap <- if (!inherits(subtitle, "sx_auto")) subtitle else if (S7::S7_inherits(x, AJFit)) .aj_subtitle(x, layout, conf.int, level, "band_lower" %in% names(d))
         else if (is.null(attr(d, "description"))) paste0("Aalen-Johansen estimate of the cumulative incidence", .limits_text(d, conf.int, level), .bands_text(x, d, layout))
         else paste0(attr(d, "description"), .limits_text(d, conf.int, level), .bands_text(x, d, layout))
  if (engine == "ggplot2") return(.cif_ggplot(d, keys, layout, conf.int, band, percent, col, xlab, ylab, main, cap, xlim, ylim, lwd, cex, lty = lty, note = note, legend = legend, marked = mk))
  attr(d, "marked") <- mk
  attr(d, "rest") <- .rest_text(causes, max(ref0@status))
  .cif_base(d, keys, causes, cn, layout, conf.int, risk.table, legend, mark.times, percent, grid, col, lty, lwd,
            xlab, ylab, main, cap, xlim, ylim, cex = cex, note = note, ...)
  attr(d, "rest") <- attr(d, "marked") <- NULL
  invisible(d)
}

# the method, the intervals and the simultaneous band of the figure of an aj() estimate, as in the figure of km()
.aj_subtitle <- function(x, layout, conf.int, level, band) {
  paste0("Aalen-Johansen estimate of the cumulative incidence", if (isTRUE(conf.int)) paste0(", ", format(.sx_pct(level)), "% pointwise intervals"),
         if (band && layout != "stacked") .band_text(attr(x@curves, "band")))
}
.band_text <- function(b) paste0("; dotted: ", format(.sx_pct(b$level)), "% simultaneous band (", if (b$type == "ep") "equal precision" else "Hall-Wellner", ")")
# the words of the figure for the intervals that are drawn
.limits_text <- function(d, conf.int, level) if (isTRUE(conf.int) && any(is.finite(d$lower))) paste0(", ", format(.sx_pct(level)), "% pointwise intervals")
.bands_text <- function(x, d, layout) {
  if (layout == "stacked" || !"band_lower" %in% names(d)) return("")
  b <- lapply(if (S7::S7_inherits(x)) list(x) else x, function(m) if (S7::S7_inherits(m, AJFit)) attr(m@curves, "band"))
  txt <- unique(vapply(b[lengths(b) > 0L], .band_text, ""))
  if (length(txt) > 1L) "; dotted: simultaneous bands" else txt
}
# the area above the stacked incidences: no event of any cause, or none of the causes that are drawn
.rest_text <- function(causes, K) if (length(causes) == K) "no event yet" else "no event of these causes"

.step_poly <- function(t, lo, hi) {
  ok <- is.finite(lo) & is.finite(hi)
  if (sum(ok) < 2L) return(NULL)
  t <- t[ok]; lo <- lo[ok]; hi <- hi[ok]; n <- length(t)
  xs <- c(rep(t, each = 2L)[-1L], t[n]); yl <- rep(lo, each = 2L); yh <- rep(hi, each = 2L)
  list(x = c(xs, rev(xs)), y = c(yl, rev(yh)))
}

.prob_axis <- function(percent) {
  at <- graphics::axTicks(2L)
  graphics::axis(2L, at = at, labels = if (percent) paste0(.sx_round(.sx_pct(at)), "%") else format(at), las = 1L)
}

.cif_base <- function(d, keys, causes, cn, layout, conf.int, risk.table, legend, mark.times, percent, grid, col, lty, lwd,
                      xlab, ylab, main, cap, xlim, ylim, cex = 0.85, note = NULL, ...) {
  nk <- length(keys)
  # the curves differ by model and profile, or (overlay of one of them, stacked areas) by cause; with both, the colour is the curve
  # and the line type the cause
  pal <- rep_len(col %||% .okabe_ito, length(causes)); col <- rep_len(col %||% .okabe_ito, nk)
  by_cause <- layout == "overlay" && length(causes) > 1L
  lty <- .sx_lty(if (by_cause) length(causes) else nk, lty, skip = if (any(is.finite(d$band_lower))) 3L)
  mk <- attr(d, "marked"); rt <- attr(d, "risk_time"); ent <- attr(d, "risk_entry")
  groups <- attr(d, "groups")
  nrow_rt <- if (isTRUE(risk.table)) (if (!is.null(groups) && nlevels(groups) > 1L) nlevels(groups) else 1L) else 0L
  panels <- if (layout == "panels") lapply(causes, function(k) d[d$cause == k, , drop = FALSE])
            else if (layout == "overlay") list(d)
            else lapply(keys, function(k) d[d$curve == k, , drop = FALSE])
  titles <- if (layout == "panels") cn else if (layout == "overlay") "" else keys
  np <- length(panels)
  nc <- if (np <= 3L) np else ceiling(sqrt(np)); nr <- ceiling(np / nc)
  # long titles and captions are wrapped to the width of the device, so that no text runs off the page
  win <- grDevices::dev.size("in")[1L] - 0.4
  main_l <- if (!is.null(main)) .wrap_inches(main, win, 1.1 * cex, font = 2L) else character(0)
  cap_l <- if (!is.null(cap)) .wrap_inches(cap, win, 0.8 * cex) else character(0)
  note_l <- if (!is.null(note) && nzchar(note)) .wrap_inches(note, win, 0.8 * cex) else character(0)
  top <- (if (length(main_l)) 0.4 + 1.25 * length(main_l) else 0) + (if (length(cap_l)) 0.3 + 1.0 * length(cap_l) else 0)
  # the legend is drawn once, below all panels (outer margin), so that it never covers a curve
  overlay_cause0 <- layout == "overlay" && length(causes) > 1L
  leg <- if (!isTRUE(legend)) NULL
         else if (layout == "stacked") list(legend = c(rev(cn), attr(d, "rest")), fill = c(rev(grDevices::adjustcolor(pal, alpha.f = 0.55)), "white"),
                                            border = c(rev(pal), "grey50"))
         else if (overlay_cause0 && nk == 1L) list(legend = cn, col = pal, lty = lty, lwd = lwd)
         else if (overlay_cause0) list(legend = c(keys, cn), col = c(col, rep("grey30", length(causes))), lty = .sx_lty_c(rep(1L, nk), lty), lwd = lwd)
         else if (nk > 1L) list(legend = keys, col = col, lty = lty, lwd = lwd)
         else NULL
  leg_plan <- if (is.null(leg)) list(ncol = 1L, lines = 0) else .sx_legend_plan(leg$legend, 0.85)
  bot <- (if (length(note_l)) 0.6 + 1.0 * length(note_l) else 0) + leg_plan$lines
  op <- graphics::par(mfrow = c(nr, nc), mar = c(4.2 + if (nrow_rt) 1.6 + 1.1 * nrow_rt else 0, 4.5, 2.2, 1),
                      oma = c(bot, 0, top, 0), mgp = c(2.6, 0.7, 0))
  op2 <- graphics::par(cex = cex)            # after mfrow, which resets cex; all text and margins scale with it
  on.exit(graphics::par(c(op2, op)))
  xr <- if (is.null(xlim)) c(0, max(d$time)) else xlim
  for (j in seq_len(np)) {
    s <- panels[[j]]
    if (layout == "stacked") {
      .stacked_panel(s, causes, cn, xr, percent, grid, xlab, ylab, titles[j], FALSE, pal, ...)
    } else {
      top <- max(c(s$cif, if (conf.int) s$upper, s$band_upper), na.rm = TRUE)
      yr <- if (is.null(ylim)) c(0, min(1, max(0.05, 1.06 * top))) else ylim
      yl <- if (!is.null(ylab)) ylab else "Cumulative incidence"
      .sx_canvas(list(...), NA, xlim = xr, ylim = yr, xlab = xlab, ylab = yl, bty = "l", yaxt = "n", main = titles[j], font.main = 1)
      .prob_axis(percent)
      if (isTRUE(grid)) graphics::abline(h = graphics::axTicks(2L), col = "grey92", lwd = 0.8)
      overlay_cause <- layout == "overlay" && length(causes) > 1L
      for (q in seq_len(nk)) for (k in causes) {
        c_ <- s[s$curve == keys[q] & s$cause == k, , drop = FALSE]
        if (!nrow(c_)) next
        cc <- if (overlay_cause && nk == 1L) pal[match(k, causes)] else col[q]
        ll <- if (overlay_cause) lty[match(k, causes)] else lty[q]
        if (conf.int && any(is.finite(c_$lower))) {
          pg <- if (c_$step[1L]) .step_poly(c_$time, c_$lower, c_$upper)
                else { ok <- is.finite(c_$lower) & is.finite(c_$upper); if (sum(ok) > 1L) list(x = c(c_$time[ok], rev(c_$time[ok])), y = c(c_$lower[ok], rev(c_$upper[ok]))) }
          if (!is.null(pg)) graphics::polygon(pg$x, pg$y, col = grDevices::adjustcolor(cc, alpha.f = 0.15), border = NA)
        }
        if (!is.null(c_$band_lower) && any(is.finite(c_$band_lower))) {   # simultaneous band: dotted step limits
          graphics::lines(c_$time, c_$band_lower, type = "s", col = cc, lty = 3L, lwd = 1)
          graphics::lines(c_$time, c_$band_upper, type = "s", col = cc, lty = 3L, lwd = 1)
        }
        graphics::lines(c_$time, c_$cif, type = if (c_$step[1L]) "s" else "l", col = cc, lty = ll, lwd = lwd)
        if (length(mark.times)) {
          own <- mk$curve == keys[q] & mk$cause == k; mt <- mk$time[own]; v <- mk$cif[own]
          graphics::points(mt, v, pch = 19, cex = 0.6, col = cc)
          # with several curves the labels are stacked (one text line per curve) so that they do not overlap
          if (length(mt)) graphics::text(mt, v, labels = if (percent) sprintf("%.1f%%", .sx_pct(v)) else sprintf("%.3f", v), pos = 3, cex = 0.7,
                         col = cc, offset = 0.35 + 0.85 * (q - 1L))
        }
      }
      if (length(mark.times)) graphics::abline(v = mark.times, lty = 3, col = "grey65")
    }
    if (nrow_rt) .risk_table(rt, groups, xr, ent)
  }
  .outer_lines(main_l, cap_l, cex)
  for (i in seq_along(note_l)) graphics::mtext(note_l[i], side = 1, outer = TRUE, line = leg_plan$lines - 0.2 + 1.0 * (length(note_l) - i), adj = 0.02, cex = 0.8 * cex, col = "grey25")
  if (!is.null(leg)) {
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); graphics::plot.new()
    do.call(graphics::legend, c(list("bottom", ncol = leg_plan$ncol, bty = "n", cex = 0.85), leg))
  }
}

# width in inches of each string at character expansion cex, measured with the font metrics of a
# throw-away pdf device at the point size of the current device (no plot is needed on the current one)
.text_inches <- function(txt, cex = 1, ps = NULL, font = 1L) {
  if (!length(txt)) return(numeric(0))
  if (is.null(ps)) ps <- graphics::par("ps")
  cur <- grDevices::dev.cur()
  grDevices::pdf(NULL, pointsize = ps); on.exit({ grDevices::dev.off(); if (cur > 1L) grDevices::dev.set(cur) })
  graphics::par(mar = c(0, 0, 0, 0)); graphics::plot.new()
  graphics::strwidth(txt, units = "inches", cex = cex, font = font)
}

# wrap a text so that every line fits in width_in inches at character expansion cex
.wrap_inches <- function(txt, width_in, cex, ps = NULL, font = 1L) {
  out <- character(0)
  for (z in txt) {
    n <- nchar(z); lines <- z
    while (n > 15L && max(.text_inches(lines, cex, ps, font)) > 0.95 * width_in) { n <- floor(n * 0.9); lines <- strwrap(z, width = n) }
    out <- c(out, lines)
  }
  out
}

# write the wrapped title and caption lines in the outer top margin, the caption below the title
.outer_lines <- function(main_l, cap_l, cex = 1) {
  # mtext() in the outer margin does not scale its text by par("cex"), so the size is given in full
  # here, and it is the same size at which .wrap_inches() measured the lines
  ln <- 0.3
  for (i in rev(seq_along(cap_l))) { graphics::mtext(cap_l[i], side = 3, outer = TRUE, line = ln, cex = 0.8 * cex, col = "grey30"); ln <- ln + 1.0 }
  if (length(cap_l)) ln <- ln + 0.2
  for (i in rev(seq_along(main_l))) { graphics::mtext(main_l[i], side = 3, outer = TRUE, line = ln, font = 2, cex = 1.1 * cex); ln <- ln + 1.25 }
}

.risk_table <- function(rt, groups, xr, entry = NULL) {   # entry: delayed entry times; a subject counts after its entry, at time 0 when followed from 0 on
  y <- function(i, at) if (is.null(entry)) .sx_n_at_risk(rt[i], at) else .sx_ew("sub", .sx_n_at_risk(rt[i], at), .sx_n_at_risk(entry[i], ifelse(at == 0, .Machine$double.xmin, at)))
  at <- graphics::axTicks(1L); at <- at[at >= xr[1L] & at <= xr[2L]]
  usr <- graphics::par("usr"); left <- usr[1L] - 0.02 * diff(usr[1:2])
  graphics::mtext("Number at risk", side = 1, line = 3.9, at = usr[1L], adj = 0, cex = 0.72, font = 2)
  if (!is.null(groups) && nlevels(groups) > 1L) {
    for (g in seq_len(nlevels(groups))) {
      lev <- levels(groups)[g]
      graphics::mtext(y(groups == lev, at), side = 1, line = 3.9 + 1.1 * g, at = at, cex = 0.72)
      graphics::mtext(.sx_fit_label(lev, graphics::par("mai")[2L] - 0.08, 0.72 / graphics::par("cex")), side = 1, line = 3.9 + 1.1 * g, at = left, adj = 1,
                      cex = 0.72)
    }
  } else graphics::mtext(y(rep(TRUE, length(rt)), at), side = 1, line = 5.0, at = at, cex = 0.72)
}

.stacked_panel <- function(s, causes, cn, xr, percent, grid, xlab, ylab, title, legend, fills, ...) {
  tg <- sort(unique(s$time))
  M <- sapply(causes, function(k) { c_ <- s[s$cause == k, , drop = FALSE]; .step_at(c_$time, c_$cif, tg, 0) })
  if (is.null(dim(M))) M <- matrix(M, ncol = length(causes))
  M <- matrix(M, ncol = length(causes))
  cum <- .sx_cumsum_rows(M)                              # running sum over the causes (C++ core)
  over <- which(.sx_cmp("gt", cum[, ncol(cum)], .sx_ew("add", 1, 1e-9)))
  cum <- .sx_cumsum_rows(M, cap = 1)
  .sx_canvas(list(...), NA, xlim = xr, ylim = c(0, 1), xlab = xlab, ylab = if (is.null(ylab)) "Probability" else ylab, bty = "l",
                 yaxt = "n", main = title, font.main = 1)
  .prob_axis(percent)
  stepped <- isTRUE(s$step[1L])
  sx <- function(v) if (stepped) list(x = c(rep(tg, each = 2L)[-1L], tg[length(tg)]), y = rep(v, each = 2L)) else list(x = tg, y = v)
  low <- rep(0, length(tg))
  for (j in seq_along(causes)) {
    a <- sx(cum[, j]); b <- sx(low)
    graphics::polygon(c(a$x, rev(b$x)), c(a$y, rev(b$y)), col = grDevices::adjustcolor(fills[j], alpha.f = 0.55), border = fills[j])
    low <- cum[, j]
  }
  if (isTRUE(grid)) graphics::abline(h = graphics::axTicks(2L), col = "grey92", lwd = 0.8)
  # the note goes inside the plotting region, top right, so that it never collides with the title
  if (length(over)) graphics::mtext(sprintf("sum of the risks > 1 from t = %s", format(signif(tg[over[1L]], 3L))),
                                    side = 3, line = -1.9, adj = 0.98, cex = 0.7, col = "black")
  if (isTRUE(legend)) graphics::legend("topleft", legend = c(rev(cn), "no event yet"), fill = c(rev(grDevices::adjustcolor(fills, alpha.f = 0.55)), "white"),
                                       border = c(rev(fills), "grey50"), bty = "n", cex = 0.85)
}

.cif_ggplot <- function(d, keys, layout, conf.int, band, percent, col, xlab, ylab, main, cap, xlim, ylim, lwd, cex = 0.85, lty = NULL, note = NULL, legend = TRUE, marked = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("engine = \"ggplot2\" needs the ggplot2 package", call. = FALSE)
  d$curve <- factor(d$curve, levels = keys)
  # as the base figure: the colour is the curve, or the cause in an overlay of one curve; the line type is the curve, or the cause in an overlay
  by_cause <- layout == "overlay" && nlevels(d$cause_label) > 1L
  d$style <- if (by_cause) d$cause_label else d$curve
  d$tint <- if (by_cause && length(keys) == 1L) d$cause_label else d$curve
  pal <- rep_len(col %||% .okabe_ito, if (layout == "stacked") nlevels(d$cause_label) else nlevels(d$tint))
  lty <- .sx_lty(nlevels(d$style), lty, skip = if (any(is.finite(d$band_lower))) 3L)
  yl <- if (is.null(ylab)) (if (layout == "stacked") "Probability" else "Cumulative incidence") else ylab
  if (layout == "stacked") {
    # the same stacking as the base engine: cause 1 at the bottom, the running sum capped at 1
    st <- do.call(rbind, lapply(levels(d$curve), function(k) {
      s <- d[d$curve == k, , drop = FALSE]; cs <- levels(s$cause_label)[levels(s$cause_label) %in% s$cause_label]
      tg <- sort(unique(s$time))
      M <- sapply(cs, function(cl) { c_ <- s[s$cause_label == cl, , drop = FALSE]; .step_at(c_$time, c_$cif, tg, 0) })
      M <- matrix(M, nrow = length(tg)); cum <- .sx_cumsum_rows(M, cap = 1)
      if (isTRUE(s$step[1L]) && length(tg) > 1L) {          # step curves: draw the stairs, not straight lines
        n <- length(tg); r <- c(rep(seq_len(n - 1L), each = 2L), n)
        tg <- c(tg[1L], rep(tg[-1L], each = 2L)); cum <- cum[r, , drop = FALSE]; M <- M[r, , drop = FALSE]
      }
      low <- cbind(0, cum[, -ncol(cum), drop = FALSE])
      data.frame(curve = k, cause_label = rep(cs, each = length(tg)), time = rep(tg, length(cs)),
                 ymin = as.vector(low), ymax = as.vector(cum),
                 over = rep(.sx_cmp("gt", .sx_cumsum_rows(M)[, ncol(M)], .sx_ew("add", 1, 1e-9)), length(cs)))
    }))
    st$curve <- factor(st$curve, levels = levels(d$curve)); st$cause_label <- factor(st$cause_label, levels = levels(d$cause_label))
    p <- ggplot2::ggplot(st, ggplot2::aes(x = time, ymin = ymin, ymax = ymax, fill = cause_label)) +
      ggplot2::geom_ribbon(alpha = 0.7, colour = NA) +
      ggplot2::facet_wrap(~ curve) + ggplot2::scale_fill_manual(values = pal, name = NULL) +
      ggplot2::coord_cartesian(ylim = c(0, 1))
    if (any(st$over)) {
      t1 <- tapply(st$time[st$over], st$curve[st$over], min)
      over_note <- paste0("Sum of the risks of all causes > 1 from t = ", paste(format(signif(t1[is.finite(t1)], 3L)), collapse = ", "),
                     " (shown capped at 1).")
      cap <- c(cap, over_note)
    }
  } else {
    p <- ggplot2::ggplot(d, ggplot2::aes(x = time, y = cif, colour = tint, fill = tint, linetype = style, group = interaction(curve, cause_label)))
    if (conf.int) {
      p <- p + ggplot2::geom_ribbon(data = d[is.finite(d$lower) & !d$step, , drop = FALSE], ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.15, colour = NA, show.legend = FALSE)
      ds <- d[is.finite(d$lower) & d$step, , drop = FALSE]
      # one ribbon with corners for a step curve: separate rectangles would leave visible seams at every step
      if (nrow(ds)) p <- p + ggplot2::geom_ribbon(data = .sx_rbind(lapply(split(ds, list(ds$curve, ds$cause), drop = TRUE), function(q) {
        i <- rep(seq_len(nrow(q)), each = 2L); o <- q[i[-length(i)], , drop = FALSE]; o$time <- q$time[i[-1L]]; o
      })), ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.15, colour = NA, show.legend = FALSE)
    }
    if (band && "band_lower" %in% names(d) && any(is.finite(d$band_lower))) {
      db <- d[is.finite(d$band_lower), , drop = FALSE]
      p <- p + ggplot2::geom_step(data = db, ggplot2::aes(y = band_lower), linetype = 3L, show.legend = FALSE, linewidth = lwd / 6) +
        ggplot2::geom_step(data = db, ggplot2::aes(y = band_upper), linetype = 3L, show.legend = FALSE, linewidth = lwd / 6)
    }
    p <- p + ggplot2::geom_line(data = d[!d$step, , drop = FALSE], linewidth = lwd / 3) +
      ggplot2::geom_step(data = d[d$step, , drop = FALSE], linewidth = lwd / 3) +
      ggplot2::scale_colour_manual(values = pal, name = NULL) + ggplot2::scale_fill_manual(values = pal, name = NULL, guide = "none") +
      ggplot2::scale_linetype_manual(values = lty, name = NULL)
    if (!is.null(marked) && nrow(marked)) {
      marked$curve <- factor(marked$curve, levels = keys); marked$cause_label <- d$cause_label[match(marked$cause, d$cause)]
      marked$style <- if (by_cause) marked$cause_label else marked$curve
      marked$tint <- if (by_cause && length(keys) == 1L) marked$cause_label else marked$curve
      marked$text <- if (percent) sprintf("%.1f%%", .sx_pct(marked$cif)) else sprintf("%.3f", marked$cif)
      p <- p + ggplot2::geom_vline(xintercept = unique(marked$time), linetype = 3L, colour = "grey65", linewidth = 0.3) +
        ggplot2::geom_point(data = marked, size = 1.6 * cex, show.legend = FALSE) +
        ggplot2::geom_text(data = marked, ggplot2::aes(label = text), hjust = 1.1, vjust = -0.5, size = 3.2 * cex, show.legend = FALSE)
    }
    if (layout == "panels") p <- p + ggplot2::facet_wrap(~ cause_label, scales = "free_y")
  }
  # ggplot2 does not wrap titles: wrap them here for a figure about 7 inches wide; the title and the
  # subtitle start at the left edge of the whole plot, not of the panel
  # the width is that of the open device (where the plot is usually printed), else 7 inches
  win <- (if (grDevices::dev.cur() > 1L) grDevices::dev.size("in")[1L] else 7) - 0.5
  wrapc <- function(z, pt, face) if (is.null(z) || !length(z)) NULL else
    paste(.wrap_inches(z, win, pt / 12, ps = 12, font = if (face == "bold") 2L else 1L), collapse = "\n")
  p <- p + ggplot2::labs(x = xlab, y = yl, title = wrapc(main, 13 * cex, "bold"), subtitle = wrapc(cap, 10 * cex, "plain"), caption = wrapc(note, 9 * cex, "plain")) + ggplot2::theme_minimal(base_size = 12 * cex) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(), plot.title.position = "plot",
                   plot.title = ggplot2::element_text(face = "bold", size = 13 * cex),
                   plot.subtitle = ggplot2::element_text(size = 10 * cex, colour = "grey30", lineheight = 1.1),
                   plot.margin = ggplot2::margin(8, 12, 6, 8))
  if (length(keys) > 1L && sum(nchar(keys)) > 70L) {          # long group names: fewer columns, so that no entry leaves the figure
    cols <- ggplot2::guide_legend(ncol = if (max(nchar(keys)) > 40L) 1L else 2L)
    p <- p + ggplot2::guides(colour = cols, linetype = cols)
  }
  if (percent) p <- p + ggplot2::scale_y_continuous(labels = function(v) paste0(.sx_round(.sx_pct(v)), "%"))
  if (!is.null(xlim) || !is.null(ylim)) p <- p + ggplot2::coord_cartesian(xlim = xlim, ylim = ylim)
  if ((length(keys) == 1L && layout != "stacked" && !by_cause) || !isTRUE(legend)) p <- p + ggplot2::theme(legend.position = "none")
  p
}

# plot() of the regression models and of aj() draws their cumulative incidence curves
S7::method(plot, DirectCIFFit) <- function(x, ...) cif_plot(x, ...)
S7::method(plot, FineGrayFit) <- function(x, ...) cif_plot(x, ...)
S7::method(plot, CSCFit) <- function(x, ...) cif_plot(x, ...)
S7::method(plot, AJFit) <- function(x, ...) cif_plot(x, ...)
S7::method(plot, ParCSCFit) <- function(x, ...) cif_plot(x, ...)

# ggplot2::autoplot(), registered when ggplot2 is loaded
autoplot <- S7::new_external_generic("ggplot2", "autoplot", "object")
S7::method(autoplot, DirectCIFFit) <- function(object, ...) cif_plot(object, ..., engine = "ggplot2")
S7::method(autoplot, FineGrayFit) <- function(object, ...) cif_plot(object, ..., engine = "ggplot2")
S7::method(autoplot, CSCFit) <- function(object, ...) cif_plot(object, ..., engine = "ggplot2")
S7::method(autoplot, AJFit) <- function(object, ...) cif_plot(object, ..., engine = "ggplot2")
S7::method(autoplot, ParCSCFit) <- function(object, ...) cif_plot(object, ..., engine = "ggplot2")
