# A simulated marker with a stated relation to the event and the true values of the measures of its predicted risks
# (docs/SIMULATE_DESIGN.md section 4b "Evaluators"). Layout only: the true risks come from the truth routines of the generator, the
# draws and every measure from the core (sc_sim_marker, sc_sim_marker_truth; survcore/simulate_marker.hpp).

.sim_marker_parse <- function(marker, causes, entry, time_covariates, measure_times, frailty, tau, last) {
  known <- c("time", "cause", "noise", "intercept", "slope", "thresholds", "rows")
  if (!is.list(marker) || !length(marker) || is.null(names(marker)) || length(setdiff(names(marker), known)))
    stop("'marker' must be a list with the elements ", paste(known, collapse = ", "), " (time is required)", call. = FALSE)
  t0 <- marker[["time"]]
  if (!is.numeric(t0) || length(t0) != 1L || !is.finite(t0) || t0 <= 0) stop("'marker$time' (the horizon of the predicted risk) must be one positive number", call. = FALSE)
  if (t0 > tau) stop("'marker$time' must not exceed 'tau': follow-up ends there, so no measure at a later horizon could be estimated from the data", call. = FALSE)
  if (t0 > last) stop("'marker$time' must not exceed the last time of the baseline table or grid (", format(last), ")", call. = FALSE)
  if (!is.null(entry)) stop("'marker' is not offered with 'entry': the evaluation measures of the package are defined for samples without truncation, and the observed subjects are a selected part of the population", call. = FALSE)
  if (!is.null(time_covariates) || !is.null(measure_times)) stop("'marker' is not offered with 'time_covariates': the marker is a value at time 0 and the true risk would depend on the later history of the covariates", call. = FALSE)
  if (is.list(causes) && any(vapply(c(list(causes), causes), function(cz) is.list(cz) && identical(cz[["scale"]], "discrete"), NA)))
    stop("'marker' is not offered with scale = \"discrete\": the concordance of tied event times needs a convention that the stored truth does not have", call. = FALSE)
  if (!is.null(frailty) && !identical(frailty$type, "marginal"))
    stop("'marker' is not offered with a frailty that multiplies the hazard: the risk of a subject then depends on the unobserved frailty (use frailty$type = \"marginal\", where it is available, or no frailty)", call. = FALSE)
  par <- list(noise = if (is.null(marker[["noise"]])) 1 else marker[["noise"]],
              intercept = if (is.null(marker[["intercept"]])) 0 else marker[["intercept"]],
              slope = if (is.null(marker[["slope"]])) 1 else marker[["slope"]])
  for (nm in names(par)) if (!is.numeric(par[[nm]]) || !length(par[[nm]]) || any(!is.finite(par[[nm]]))) stop("'marker$", nm, "' must be finite numbers", call. = FALSE)
  if (any(par$noise != 0 & par$noise < 0.01)) stop("'marker$noise' (standard deviation of the error on the logit scale) must be 0 or at least 0.01", call. = FALSE)
  if (any(par$slope <= 0)) stop("'marker$slope' (calibration slope) must be positive", call. = FALSE)
  m <- max(lengths(par))
  if (!all(lengths(par) %in% c(1L, m))) stop("'marker$noise', 'marker$intercept' and 'marker$slope' must have one value or one per marker", call. = FALSE)
  named <- Filter(function(v) !is.null(names(v)), par)
  lab <- if (length(named)) names(named[[1L]]) else if (m == 1L) "marker" else
    stop("several markers need names, for example noise = c(good = 0.5, poor = 2)", call. = FALSE)
  if (length(lab) != m || anyDuplicated(lab) || any(!nzchar(lab)) || "true_risk" %in% lab || any(lab %in% c("treat all", "treat none")))
    stop("the names of the markers must be distinct, one per marker, and not \"true_risk\", \"treat all\" or \"treat none\"", call. = FALSE)
  par <- lapply(par, function(v) {
    if (!is.null(names(v)) && length(v) > 1L) { if (!setequal(names(v), lab)) stop("'marker$noise', 'marker$intercept' and 'marker$slope' must use the same names", call. = FALSE); v <- v[lab] }
    rep_len(as.double(v), m)
  })
  thr <- if (is.null(marker[["thresholds"]])) .sx_seq(0, 0.5, 51L) else marker[["thresholds"]]
  if (!is.numeric(thr) || !length(thr) || any(!is.finite(thr)) || any(thr < 0 | thr >= 1)) stop("'marker$thresholds' must be risk thresholds in [0, 1)", call. = FALSE)
  rows <- if (is.null(marker[["rows"]])) 5000L else marker[["rows"]]
  if (!is.numeric(rows) || length(rows) != 1L || !is.finite(rows) || rows < 100 || rows > 20000 || rows != base::round(rows))
    stop("'marker$rows' (covariate rows over which the truth is integrated) must be a whole number from 100 to 20000", call. = FALSE)
  list(time = as.double(t0), cause = if (is.null(marker[["cause"]])) 1L else marker[["cause"]], names = lab, noise = par$noise,
       intercept = par$intercept, slope = par$slope, thresholds = as.double(thr), rows = as.integer(rows))
}

# true cumulative incidence of cause k for every row of x at the times: the truth routine of the generator itself, called through sim_surv().
# The restricted mean is not computed (sim_surv() sets its limit to 0 for these calls). The quadrature of the cause-specific hazards is
# accurate when the first of the times is close to 0 (a hazard such as t^0.3 has an unbounded derivative there), so the callers pass times
# that are graded towards 0.
.sim_marker_risk <- function(causes, cure, x, times, k) {
  at <- x; attr(at, "sx_all") <- TRUE          # the true risks only, without the restricted mean
  r <- sim_surv(causes = causes, data = x, cure = cure, tau = max(times), times = times, tmax = max(times), truth_at = at, seed = 1, rng = "core")
  matrix(r@truth$cif[, , k], nrow(x), length(times))
}

.sim_marker_apply <- function(out, mk, causes, cure, covariates, cor, cluster, truth) {
  if (!is.null(out@settings$target$causes)) causes <- out@settings$target$causes
  lab <- out@settings$causes; K <- length(lab)
  k <- if (is.character(mk$cause)) match(mk$cause, lab) else mk$cause
  if (length(k) != 1L || is.na(k) || !k %in% seq_len(K)) stop("'marker$cause' must be one of the causes (", paste(lab, collapse = ", "), ") or its number", call. = FALSE)
  k <- as.integer(k)
  d <- out@data
  x <- d[, setdiff(names(d), c("time", "status", if (is.numeric(cluster)) "cluster")), drop = FALSE]
  if (!ncol(x)) stop("'marker' needs covariates ('covariates' or 'data'): without them every subject has the same true risk", call. = FALSE)
  cols <- c(rbind(mk$names, paste0(mk$names, "_risk")))
  if (length(bad <- intersect(cols, c(names(d), "weight", "left", "right"))))
    stop("the data already use the column name(s) ", paste(bad, collapse = ", "), "; name the markers differently (noise = c(name = ))", call. = FALSE)
  near0 <- .sx_ew("mul", .sx_ew("pow", rep(4, 8L), as.double(-(8:1))), mk$time)      # t0 4^-8, ..., t0 / 4
  risk <- .sim_marker_risk(causes, cure, x, c(near0, mk$time), k)[, 9L]
  n <- nrow(d); seed <- out@settings$seed
  for (j in seq_along(mk$names)) {
    sj <- if (is.null(seed)) NULL else .seed_plus(seed, 600L + j)
    r <- .with_seed(sj, .C(SX_sim_marker, n, as.double(risk), mk$noise[j], mk$intercept[j], mk$slope[j], as.double(if (is.null(sj)) 0 else sj), as.integer(!.seed_core(sj)),
                           score = double(n), pred = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
    .sx_rc(r$rc, "draw of the marker")
    out@data[[mk$names[j]]] <- r$score
    out@data[[paste0(mk$names[j], "_risk")]] <- r$pred
  }
  out@settings$marker <- c(mk[c("names", "time", "noise", "intercept", "slope", "rows")], list(cause = lab[k], code = k))
  if (!truth) return(out)
  # the covariate distribution: a large sample from the specifications when they are known, else the rows of the data
  fixed <- !is.null(covariates) && any(vapply(covariates, function(cv) inherits(cv, "sx_simcov") && identical(cv$kind, "fixed"), NA))
  pop <- NULL
  if (!is.null(covariates) && !fixed) {
    pop <- .sim_covariates(covariates, cor, mk$rows, if (is.null(seed)) NULL else .seed_plus(seed, 599L), out@settings$rng)
    if (!all(names(x) %in% names(pop))) pop <- NULL else pop <- pop[names(x)]
  }
  drawn <- !is.null(pop)
  if (!drawn) pop <- if (n <= mk$rows) x else x[((seq_len(mk$rows) - 1L) * as.double(n)) %/% mk$rows + 1L, , drop = FALSE]
  N <- nrow(pop); G <- 100L
  frac <- .sx_ew("div", as.double(seq_len(G)), G)
  grid <- .sx_ew("mul", .sx_ew("mul", frac, frac), mk$time)      # closer together near time 0; the last one is the horizon
  grid[G] <- mk$time
  FP <- .sim_marker_risk(causes, cure, pop, grid, k)
  Fv <- as.double(t(FP))
  pc <- .sx_seq(0.01, 0.99, 99L); thr <- mk$thresholds
  one <- function(noise, intercept, slope) {
    r <- .C(SX_sim_marker_truth, N, G, Fv, noise, intercept, slope, length(thr), thr, length(pc), pc, out = double(12L), curve = double(length(pc)),
            nb = double(length(thr)), nb_all = double(length(thr)), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "truth of the marker")
    r
  }
  who <- c("true_risk", mk$names)
  res <- c(list(one(0, 0, 1)), lapply(seq_along(mk$names), function(j) one(mk$noise[j], mk$intercept[j], mk$slope[j])))
  meas <- c("prevalence", "auc", "cindex", "brier", "brier_null", "ipa", "oe", "ici", "e50", "e90", "calibration_intercept", "calibration_slope")
  tab <- as.data.frame(matrix(unlist(lapply(res, function(r) r$out)), length(who), length(meas), byrow = TRUE, dimnames = list(NULL, meas)))
  cal <- do.call(rbind, lapply(seq_along(who), function(j) data.frame(marker = who[j], predicted = pc, observed = res[[j]]$curve)))
  cal <- cal[is.finite(cal$observed), , drop = FALSE]; rownames(cal) <- NULL
  nb <- rbind(do.call(rbind, lapply(seq_along(who), function(j) data.frame(model = who[j], threshold = thr, net_benefit = res[[j]]$nb))),
              data.frame(model = "treat all", threshold = thr, net_benefit = res[[1L]]$nb_all),
              data.frame(model = "treat none", threshold = thr, net_benefit = rep(0, length(thr))))
  out@truth$marker <- list(time = mk$time, cause = lab[k], rows = N, rows_drawn = drawn, summary = cbind(data.frame(marker = who), tab),
                           calibration = cal, net_benefit = nb, true_risk = risk)
  out
}

.sim_marker_line <- function(m) {
  if (is.null(m)) return(NULL)
  f <- function(v) format(.sx_signif(v, 4L), trim = TRUE)
  paste0("Marker(s) of the risk of '", m$cause, "' by time ", f(m$time), ": ",
         paste0(m$names, " (noise ", vapply(m$noise, f, ""), ", intercept ", vapply(m$intercept, f, ""), ", slope ", vapply(m$slope, f, ""), "; columns ", m$names, ", ", m$names, "_risk)", collapse = "; "))
}

# the table of summary(): true values, and the AUC and Brier score estimated from the sample by auc_t() and brier_score()
.sim_marker_print <- function(x) {
  tm <- x@truth$marker; if (is.null(tm)) return(invisible(NULL))
  s <- x@settings$marker
  tb <- tm$summary
  show <- data.frame(marker = tb$marker, AUC = .sx_signif(tb$auc, 3L), C = .sx_signif(tb$cindex, 3L), Brier = .sx_signif(tb$brier, 3L), IPA = .sx_signif(tb$ipa, 3L),
                     OE = .sx_signif(tb$oe, 3L), ICI = .sx_signif(tb$ici, 3L), intercept = .sx_signif(tb$calibration_intercept, 3L), slope = .sx_signif(tb$calibration_slope, 3L))
  if (is.null(x@settings$interval)) {
    d <- x@data
    pred <- lapply(tb$marker, function(nm) if (nm == "true_risk") tm$true_risk else d[[paste0(nm, "_risk")]])
    est <- function(fun, p) tryCatch(unname(fun(d$time, d$status, p, s$time, cause = s$code))[1L], error = function(e) NA_real_)
    show$AUC_sample <- .sx_signif(vapply(pred, function(p) est(auc_t, p), 0), 3L)
    show$Brier_sample <- .sx_signif(vapply(pred, function(p) est(brier_score, p), 0), 3L)
  }
  cat("\nMarker(s) at time ", format(tm$time), " (cause '", tm$cause, "'): true values over ", tm$rows, " covariate rows", if (tm$rows_drawn) " drawn from the specifications" else " of the data",
      if (is.null(x@settings$interval)) "; *_sample: auc_t() and brier_score() of these subjects (censoring assumed independent of the covariates)" else "", ":\n", sep = "")
  print(show, row.names = FALSE)
  cat("Calibration curve and net benefit: x@truth$marker$calibration and $net_benefit\n")
}
