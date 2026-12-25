# Layout of a simulated trial: staggered entry, analyses at calendar times or at numbers of events, and switching between two arms
# (Lakatos 1988). The draws, the calendar of the analyses, the data of an analysis and the truth under switching are computed by the core
# (survcore/simulate_trial.hpp); here the arguments are checked and the columns are assembled.

.sim_trial_num <- function(x, what, positive = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 || (positive && x == 0))
    stop("'", what, "' must be one ", if (positive) "positive" else "non-negative", " number", call. = FALSE)
  as.double(x)
}

#' Simulated trials: accrual, analyses in calendar time and change of arm
#'
#' \code{sim_trial()} states the layout of a trial for \code{sim_surv(trial = )}: staggered entry, a fixed follow-up after
#' accrual, analyses at calendar times or at numbers of events, and changes of arm (non-compliance and drop-in,
#' Lakatos 1988). \code{sim_look()} returns the data of one analysis.
#'
#' \strong{Use it when} the operating characteristics of a design are to be simulated.
#'
#' \strong{Use something else when} the design is computed analytically (\code{\link{sample_size_surv}}, \code{\link{gs_design}}).
#'
#' @param accrual the length of the accrual period (uniform entry), a list \code{(cut, rate)} of piecewise constant accrual, or a
#' function of \code{n} that returns entry times.
#' @param followup follow-up after the end of accrual; the study ends at accrual plus follow-up.
#' @param events cumulative numbers of events at which analyses are made.
#' @param calendar calendar times of analyses.
#' @param count the cause (its number or name) whose events are counted for \code{events} and for the information fraction; by
#' default the events of every cause.
#' @param noncompliance,dropin rates (per time unit) at which subjects of the experimental and of the control arm change to the
#' hazards of the other arm.
#' @param treatment the name of the two-level treatment covariate (needed with changes of arm); the experimental arm is its second
#' level.
#' @return \code{sim_trial()}: an object of class \code{sx_simtrial}. \code{sim_surv(trial = )} returns the data of the last
#' analysis, with the columns \code{accrual} (calendar time of entry) and, with changes of arm, \code{switch_time};
#' \code{x@settings$trial$looks} has one row per analysis (calendar time, enrolled, events, information fraction, whether the target
#' was reached). \code{sim_look()}: the data frame of one analysis.
#' @param x the result of \code{sim_surv(trial = sim_trial())}.
#' @param look the number of the analysis.
#' @section Interpreting the result:
#' \code{time} is the time from entry; subjects who had not entered at an analysis are not in its data. With changes of arm the
#' stored truth (cumulative incidence, survival and restricted mean survival time up to \code{tau_rmst}) is by assigned arm
#' (intention to treat); the average over the covariate distribution (\code{x@truth$population}) is not stored.
#' @section Messages and common problems:
#' \code{'trial' is not offered with ...}: the trial sets entry and the end of follow-up; \code{'tau'}, \code{'entry'},
#' \code{'interval'}, \code{'round'}, \code{'target'}, time-varying covariates, separable effects and discrete time are refused.
#' @section Works with:
#' All models of the package on the returned data frame; \code{\link{sim_study}}; \code{\link{sim_describe}}. Changes of arm need
#' cause-specific hazards without cure, frailty, time-varying effects or strata.
#' @section Validation:
#' The truth under changes of arm agrees with the closed form of exponential hazards to 9e-16, with nested numerical integration
#' (\code{stats::integrate}) of Weibull hazards with two causes to 1e-13, and with the proportions in 4,000,000 generated subjects
#' within Monte Carlo error (\code{validation/simulate/check_switch_truth.R}). Accrual and analyses have not been compared with
#' another package.
#' @references
#' Lakatos E (1988). Sample sizes based on the log-rank statistic in complex clinical trials. \emph{Biometrics} 44:229-241.
#'
#' All references: \code{sx_references("sim_trial")}.
#' @seealso \code{\link{sim_surv}}, \code{\link{sim_study}}
#' @examples
#' d <- sim_surv(n = 300, covariates = list(arm = sim_binary(0.5)),
#'               causes = list(baseline = "exponential", rate = 0.1, formula = ~ arm, coef = -0.5),
#'               trial = sim_trial(accrual = 12, followup = 24, events = c(60, 120)), seed = 1)
#' d@settings$trial$looks   # calendar time of each analysis
#' head(sim_look(d, 1))     # the data of the first analysis
#' @export
sim_trial <- function(accrual, followup, events = NULL, calendar = NULL, count = NULL, noncompliance = 0, dropin = 0, treatment = NULL) {
  .sx_check_args()
  if (missing(accrual) || missing(followup)) stop("sim_trial() needs 'accrual' (the accrual period) and 'followup' (the follow-up after it)", call. = FALSE)
  if (is.list(accrual)) {
    cut <- accrual$cut; rate <- accrual$rate
    if (length(setdiff(names(accrual), c("cut", "rate"))) || !is.numeric(cut) || !is.numeric(rate) || length(cut) != length(rate) + 1L || !length(rate) ||
        anyNA(cut) || anyNA(rate) || cut[1L] != 0 || is.unsorted(cut, strictly = TRUE) || any(!is.finite(cut)) || any(rate < 0) || !any(rate > 0))
      stop("'accrual' as a list must be list(cut = c(0, ..., end), rate = relative entry rates), one rate per interval", call. = FALSE)
    accrual <- list(cut = as.double(cut), rate = as.double(rate))
  } else if (!is.function(accrual)) {
    accrual <- .sim_trial_num(accrual, "accrual")
  }
  followup <- .sim_trial_num(followup, "followup")
  if (is.numeric(accrual) && accrual == 0 && followup == 0) stop("the study has no duration: 'accrual' or 'followup' must be positive", call. = FALSE)
  if (!is.null(events) && !is.null(calendar)) stop("give the analyses by 'events' or by 'calendar', not both", call. = FALSE)
  if (!is.null(events) && (!is.numeric(events) || !length(events) || anyNA(events) || any(!is.finite(events)) || any(events < 1) || any(events != round(events)) || is.unsorted(events, strictly = TRUE)))
    stop("'events' (the numbers of events at the analyses) must be increasing positive whole numbers", call. = FALSE)
  if (!is.null(calendar) && (!is.numeric(calendar) || !length(calendar) || anyNA(calendar) || any(!is.finite(calendar)) || any(calendar <= 0) || is.unsorted(calendar, strictly = TRUE)))
    stop("'calendar' (the times of the analyses since the start of the study) must be increasing positive numbers", call. = FALSE)
  noncompliance <- .sim_trial_num(noncompliance, "noncompliance"); dropin <- .sim_trial_num(dropin, "dropin")
  if (!is.null(count) && !((is.numeric(count) && length(count) == 1L && is.finite(count) && count >= 1 && count == round(count)) || (is.character(count) && length(count) == 1L && !is.na(count) && nzchar(count))))
    stop("'count' must be NULL (the events of every cause) or one cause: its number or its name", call. = FALSE)
  if (!is.null(treatment) && (!is.character(treatment) || length(treatment) != 1L || is.na(treatment) || !nzchar(treatment))) stop("'treatment' must be the name of one covariate", call. = FALSE)
  if ((noncompliance > 0 || dropin > 0) && (!is.character(treatment) || length(treatment) != 1L || is.na(treatment) || !nzchar(treatment)))
    stop("'noncompliance' and 'dropin' change the treatment arm: name the treatment covariate in 'treatment'", call. = FALSE)
  structure(list(accrual = accrual, followup = followup, events = events, calendar = calendar, count = count,
                 noncompliance = noncompliance, dropin = dropin, treatment = treatment), class = "sx_simtrial")
}

.sim_trial_entry <- function(tr, n, seed) {
  a <- tr$accrual
  if (is.function(a)) {
    e <- a(n)
    if (!is.numeric(e) || length(e) != n || anyNA(e) || any(!is.finite(e)) || any(e < 0)) stop("'accrual' (function): it must return ", n, " non-negative entry times", call. = FALSE)
    e <- as.double(e)
    return(list(entry = e, end = .sx_ew("add", .sx_reduce("max", e), tr$followup), text = "entry times from a function"))
  }
  if (is.numeric(a) && a == 0) return(list(entry = rep(0, n), end = tr$followup, text = "all subjects enter at time 0"))
  cut <- if (is.list(a)) a$cut else c(0, a); rate <- if (is.list(a)) a$rate else 1
  s <- .seed_plus(seed, 30001L)
  r <- .with_seed(s, .C("SX_trial_accrual", as.integer(n), length(rate), as.double(cut), as.double(rate), as.double(s), as.integer(!.seed_core(s)),
                        entry = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
  .sx_rc(r$rc, "entry times of the trial")
  list(entry = r$entry, end = .sx_ew("add", cut[length(cut)], tr$followup),
       text = paste0(if (is.list(a)) "piecewise uniform" else "uniform", " entry over ", format(cut[length(cut)])))
}

# calendar time, events, subjects entered and information fraction of every analysis
.sim_trial_looks <- function(tr, entry, time, status, k, end) {
  counted <- as.integer(if (is.null(k)) status > 0L else status == k)
  cal <- tr$calendar
  if (is.null(tr$events) && is.null(cal)) cal <- end
  if (!is.null(cal) && any(.sx_cmp("gt", cal, end))) stop("'calendar' has an analysis after the end of the study (accrual + followup = ", format(end), ")", call. = FALSE)
  nev <- length(tr$events); nl <- if (nev) nev else length(cal)
  r <- .C("SX_trial_looks", length(entry), as.double(entry), as.double(time), counted, as.integer(nev), as.double(if (nev) tr$events else 0),
          as.integer(length(cal)), as.double(if (length(cal)) cal else 0), as.double(end), when = double(nl), events = integer(nl), enrolled = integer(nl),
          reached = integer(nl), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "analyses of the trial")
  d <- data.frame(look = seq_len(nl), calendar = r$when, enrolled = r$enrolled, events = r$events)
  d$information <- .sx_ew("div", d$events, d$events[nl])
  if (nev) { d$target <- as.double(tr$events); d$reached <- r$reached == 1L }
  d
}

.sim_trial_cut <- function(entry, time, status, c) {
  n <- length(entry)
  r <- .C("SX_trial_cut", as.integer(n), as.double(entry), as.double(time), as.integer(status), as.double(c), time_out = double(n), status_out = integer(n),
          rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "data of an analysis")
  list(time = r$time_out, status = r$status_out, entered = !is.na(r$time_out))
}

#' @rdname sim_trial
#' @export
sim_look <- function(x, look) {
  .sx_check_args()
  if (!S7::S7_inherits(x, SurvXSim) || is.null(x@settings$trial))
    stop("sim_look() needs the result of sim_surv(trial = sim_trial()); for other data censor at a time with 'tau' or cens_administrative()", call. = FALSE)
  lk <- x@settings$trial$looks
  if (!is.numeric(look) || length(look) != 1L || !look %in% lk$look) stop("'look' must be one of the analyses 1 to ", nrow(lk), call. = FALSE)
  d <- x@data
  r <- .sim_trial_cut(d$accrual, d$time, d$status, lk$calendar[look])
  if (!is.null(d$switch_time)) d$switch_time[which(.sx_cmp("gt", d$switch_time, r$time))] <- NA_real_
  d$time <- r$time; d$status <- r$status
  d <- d[r$entered, , drop = FALSE]
  rownames(d) <- NULL
  d
}

# design rows of the causes with the covariates as they are and with the other treatment arm, and the switching hazard of every row
.sim_trial_arms <- function(tr, causes, lab, x, levels_of) {
  v <- x[[tr$treatment]]
  second <- v == levels_of[2L]
  other <- v
  other[second] <- levels_of[1L]; other[!second] <- levels_of[2L]
  y <- x; y[[tr$treatment]] <- other
  q0 <- .sim_tvc_specs(causes, lab, x, NULL, TRUE); q1 <- .sim_tvc_specs(causes, lab, y, NULL, TRUE)
  list(q0 = q0, X1 = q1$X, rate = ifelse(second, tr$noncompliance, tr$dropin))
}

.sim_trial_flat <- function(X) as.double(if (ncol(X)) t(X) else 0)

# events under switching, and the truth under switching at the rows of 'truth_at' (intention to treat)
.sim_trial_switch <- function(out, tr, causes, cure, frailty, censoring, censoring_strata, end, seed) {
  causes <- if (!is.null(causes$baseline) || !is.null(causes$rate) || !is.null(causes$formula) || !is.null(causes$theta)) list(causes) else causes
  if (!is.null(cure) || !is.null(frailty)) stop("switching between arms ('noncompliance', 'dropin') is not offered with 'cure' or 'frailty'", call. = FALSE)
  if (any(vapply(causes, function(cz) !is.null(cz[["tt"]]) || !is.null(cz[["strata"]]) || isTRUE(cz$scale %in% c("cif", "cif_conditional", "subdistribution", "discrete")), NA)))
    stop("switching between arms needs cause-specific hazards without 'tt' and 'strata': a subject who changes arm takes the other hazard from that time on", call. = FALSE)
  lab <- out@settings$causes; K <- length(lab)
  d <- out@data
  x <- d[, setdiff(names(d), c("time", "status", "cluster")), drop = FALSE]
  if (!tr$treatment %in% names(x)) stop("'treatment' = \"", tr$treatment, "\" is not a covariate of the data", call. = FALSE)
  v <- x[[tr$treatment]]
  lev <- if (is.factor(v)) levels(droplevels(v)) else sort(unique(v))
  if (length(lev) != 2L) stop("'treatment' must take exactly two values in the data (it takes ", length(lev), "); the second is the experimental arm", call. = FALSE)
  n <- nrow(x)
  a <- .sim_trial_arms(tr, causes, lab, x, lev)
  s <- .seed_plus(seed, 30002L)
  args <- .sim_tvc_args(n, K, a$q0)
  r <- .with_seed(s, do.call(".C", c(list("SX_sim_switch"), args, list(.sim_trial_flat(a$X1), as.double(a$rate), as.double(s), as.integer(!.seed_core(s)),
                  time = double(n), cause = integer(n), sw = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))))
  .sx_rc(r$rc, "simulation with switching between arms")
  o <- list(time = .sx_ew("pmin", r$time, end), cause = ifelse(.sx_cmp("le", r$time, end), r$cause, 0L), clat = rep(Inf, n))
  if (!is.null(censoring)) {
    cr <- if (!is.null(censoring_strata)) .sim_cens_groups(censoring, censoring_strata, x, n, seed, end)
          else {
            mech <- .sim_cens_parse(censoring)
            if (is.null(mech)) mech <- list(.sim_cens("model", spec = censoring))
            .sim_cens_times(mech, x, n, seed, end)
          }
    if (!is.null(cr$cx)) o <- .sim_apply_cx(o, cr$cx)
    if (is.finite(cr$tau)) { late <- .sx_cmp("gt", o$time, cr$tau); o$cause[late] <- 0L; o$time <- .sx_ew("pmin", o$time, cr$tau) }
    out@settings$mechanisms <- cr$kinds; out@settings$censoring <- TRUE
  }
  d$time <- o$time; d$status <- o$cause
  d$switch_time <- ifelse(.sx_cmp("lt", r$sw, o$time), r$sw, NA_real_)
  out@data <- d
  if (length(out@truth) && !is.null(out@truth$times)) {
    at <- out@truth$at
    if (!tr$treatment %in% names(at)) stop("'truth_at' must give the treatment covariate '", tr$treatment, "'", call. = FALSE)
    nx <- nrow(at); times <- out@truth$times; m <- length(times)
    if (is.factor(v)) at[[tr$treatment]] <- factor(as.character(at[[tr$treatment]]), levels = levels(v))
    b <- .sim_trial_arms(tr, causes, lab, at, lev)
    args <- .sim_tvc_args(nx, K, b$q0)
    tau_r <- if (is.null(out@truth$tau_rmst)) end else out@truth$tau_rmst
    rt <- do.call(".C", c(list("SX_sim_switch_truth"), args, list(.sim_trial_flat(b$X1), as.double(b$rate), as.integer(m), as.double(times), as.double(end), as.double(tau_r),
                  cif = double(nx * m * K), surv = double(nx * m), rmst = double(nx), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")))
    .sx_rc(rt$rc, "truth under switching between arms")
    out@truth$cif <- aperm(array(rt$cif, c(K, m, nx), dimnames = list(lab, NULL, NULL)), c(3L, 2L, 1L))
    out@truth$survival <- matrix(rt$surv, nx, m, byrow = TRUE)
    out@truth$rmst <- rt$rmst; out@truth$tau_rmst <- tau_r
    out@truth$population <- NULL   # an average over covariates without switching would not be the truth of these data
    out@truth$switching <- "intention to treat: cumulative incidence and survival by assigned arm, including noncompliance and drop-in"
  }
  out
}

# the whole trial: entry, events (through the ordinary generator), switching, the analyses and the data of the last one
.sim_trial_apply <- function(out, tr, ent, causes, cure, frailty, censoring, censoring_strata, seed) {
  end <- ent$end
  if (tr$noncompliance > 0 || tr$dropin > 0) out <- .sim_trial_switch(out, tr, causes, cure, frailty, censoring, censoring_strata, end, seed)
  d <- out@data
  lab <- out@settings$causes
  k <- NULL
  if (!is.null(tr$count)) {
    k <- if (is.character(tr$count)) match(tr$count, lab) else tr$count
    if (length(k) != 1L || !k %in% seq_along(lab)) stop("'count' must be one of the causes: its number (1 to ", length(lab), ") or its name (", paste(lab, collapse = ", "), ")", call. = FALSE)
    k <- as.integer(k)
  }
  looks <- .sim_trial_looks(tr, ent$entry, d$time, d$status, k, end)
  last <- looks$calendar[nrow(looks)]
  r <- .sim_trial_cut(ent$entry, d$time, d$status, last)
  if (!is.null(d$switch_time)) d$switch_time[which(.sx_cmp("gt", d$switch_time, r$time))] <- NA_real_
  d$time <- r$time; d$status <- r$status
  d <- cbind(accrual = ent$entry, d)[r$entered, , drop = FALSE]
  rownames(d) <- NULL
  out@data <- d
  out@settings$n <- nrow(d)
  out@settings$tau <- Inf
  out@settings$trial <- list(looks = looks, end = end, accrual = ent$text, followup = tr$followup, planned = length(ent$entry),
                             noncompliance = tr$noncompliance, dropin = tr$dropin, treatment = tr$treatment, count = if (!is.null(k)) lab[k])
  out
}

.sim_trial_lines <- function(t) {
  lk <- t$looks
  c(paste0("Trial: ", t$accrual, ", follow-up ", format(t$followup), " after it (study end ", format(.sx_signif(t$end, 4L)), "); data of the analysis at calendar time ",
           format(.sx_signif(lk$calendar[nrow(lk)], 4L)), " (", lk$enrolled[nrow(lk)], " of ", t$planned, " subjects entered)"),
    paste0("Analyses (calendar time: events", if (!is.null(t$count)) paste0(" of '", t$count, "'"), "): ",
           paste0(format(.sx_signif(lk$calendar, 4L), trim = TRUE), ": ", lk$events, collapse = "; "),
           if (!is.null(lk$reached) && !all(lk$reached)) paste0("; ", sum(!lk$reached), " event target(s) not reached by the study end")),
    if (t$noncompliance > 0 || t$dropin > 0) paste0("Switching on '", t$treatment, "': noncompliance rate ", format(t$noncompliance), ", drop-in rate ", format(t$dropin),
                                                    "; the stored truth is that of the assigned arm (intention to treat)"))
}
