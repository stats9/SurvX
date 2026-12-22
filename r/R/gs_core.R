# Internal layer over the group-sequential core functions (R8b, stage S5). Layout only: every number comes from `sc_gs_*`.

.gs_check_rc <- function(rc, what) {
  if (rc != 0L) stop(what, ": the core refused the arguments (code ", rc, ")", call. = FALSE)
}

.gs_spend <- function(family, par = 0, alpha, t) {
  r <- .C("SX_gs_spend", as.integer(family), as.double(par), as.double(alpha), as.integer(length(t)), as.double(t),
          out = double(length(t)), rc = integer(1L), PACKAGE = "SurvX")
  .gs_check_rc(r$rc, "spending function")
  r$out
}

.gs_probs <- function(info, a, b, theta = 0, inner = NULL, r = 18L) {
  k <- length(info)
  has <- !is.null(inner)
  ia <- if (has) as.double(inner$lower) else double(1L)
  ib <- if (has) as.double(inner$upper) else double(1L)
  o <- .C("SX_gs_probs", as.integer(k), as.double(info), as.double(a), as.double(b), as.integer(has), ia, ib, as.double(theta),
          as.integer(r), up = double(k), lo = double(k), inner = double(k), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "crossing probabilities")
  list(upper = o$up, lower = o$lo, inner = o$inner)
}

.gs_bounds_spend <- function(info, cum_spend, two_sided = FALSE, r = 18L) {
  k <- length(info)
  o <- .C("SX_gs_bounds_spend", as.integer(k), as.double(info), as.integer(two_sided), as.double(cum_spend), as.integer(r),
          b = double(k), a = double(k), rc = integer(1L), PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "boundaries from spending")
  list(upper = o$b, lower = o$a)
}

.gs_bounds_const <- function(info, shape, free = rep(TRUE, length(info)), alpha_tail, two_sided = FALSE, r = 18L) {
  k <- length(info)
  o <- .C("SX_gs_bounds_const", as.integer(k), as.double(info), as.integer(two_sided), as.double(shape), as.integer(free),
          as.double(alpha_tail), as.integer(r), b = double(k), a = double(k), cst = double(1L), rc = integer(1L), PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "boundaries of a fixed family")
  list(upper = o$b, lower = o$a, c = o$cst)
}

# Stage S6: futility by spending of the Type II error (mode 0 binding, 1 non-binding) and the inner wedge (mode 2).
.gs_bounds_beta <- function(info, theta, cum_alpha, cum_beta, mode, r = 18L) {
  k <- length(info)
  o <- .C("SX_gs_bounds_beta", as.integer(k), as.double(info), as.integer(mode), as.double(theta), as.double(cum_alpha), as.double(cum_beta),
          as.integer(r), b = double(k), a = double(k), kend = integer(1L), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "boundaries with futility")
  list(upper = o$b, lower = o$a, kend = o$kend)
}

# Maximum information (modes as above; mode 3 = no early stopping to accept H0). `frac` = information fractions, the last equal to 1.
.gs_imax <- function(frac, theta, cum_alpha, cum_beta, mode, r = 18L) {
  k <- length(frac)
  o <- .C("SX_gs_imax", as.integer(k), as.double(frac), as.integer(mode), as.double(theta), as.double(cum_alpha), as.double(cum_beta),
          as.integer(r), imax = double(1L), rc = integer(1L), PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "maximum information")
  o$imax
}

# Maximum information and boundaries of a fixed boundary family (shape/free as in .gs_bounds_const).
.gs_imax_fixed <- function(frac, theta, shape, free, alpha_tail, beta, two_sided = FALSE, r = 18L) {
  k <- length(frac)
  o <- .C("SX_gs_imax_fixed", as.integer(k), as.double(frac), as.integer(two_sided), as.double(theta), as.double(shape), as.integer(free),
          as.double(alpha_tail), as.double(beta), as.integer(r), imax = double(1L), b = double(k), rc = integer(1L), PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "maximum information of a fixed family")
  list(imax = o$imax, upper = o$b)
}

# Stage S7: survival layer. Layout only; every number comes from `sc_gs_*`.
.gs_info_events <- function(x, q, to_info) {
  o <- .C("SX_gs_info_events", as.integer(length(x)), as.double(x), as.double(q), as.integer(to_info), out = double(length(x)),
          rc = integer(1L), PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "information and events")
  o$out
}

# mode 0: events -> calendar times; 1: calendar times -> events; 2: as 0 with the number of subjects from the final events.
.gs_survival <- function(mode, x, cut, haz, loss = NULL, hr, q, accrual, followup, integ = 1L, n_total = 1) {
  k <- length(x)
  o <- .C("SX_gs_survival", as.integer(mode), as.integer(k), as.double(x), as.integer(length(cut)), as.double(cut), as.double(haz),
          as.integer(!is.null(loss)), if (is.null(loss)) double(1L) else as.double(loss), as.double(hr), as.double(q),
          as.double(accrual), as.double(followup), as.integer(integ), as.double(n_total), events = double(k), times = double(k),
          enrolled = double(k), n = double(1L), rc = integer(1L), PACKAGE = "SurvX")
  if (o$rc == -3L) stop("the planned events are not reached by the end of follow-up", call. = FALSE)
  .gs_check_rc(o$rc, "calendar times of the analyses")
  list(events = o$events, times = o$times, enrolled = o$enrolled, n = o$n)
}

.gs_expected <- function(info, a, b, theta, qty, inner = NULL, r = 18L) {
  k <- length(info)
  qty <- matrix(qty, ncol = k)
  has <- !is.null(inner)
  o <- .C("SX_gs_expected", as.integer(k), as.double(info), as.double(a), as.double(b), as.integer(has),
          if (has) as.double(inner$lower) else double(1L), if (has) as.double(inner$upper) else double(1L), as.double(theta),
          as.integer(r), as.integer(nrow(qty)), as.double(t(qty)), out = double(nrow(qty)), pstop = double(k), rc = integer(1L),
          NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "expected quantities")
  list(expected = o$out, stop = o$pstop)
}

.gs_scales <- function(info, z, null_log_hr = 0) {
  o <- .C("SX_gs_scales", as.integer(length(z)), as.double(info), as.double(z), as.double(null_log_hr), p = double(length(z)),
          hr = double(length(z)), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "boundary scales")
  list(p = o$p, hr = o$hr)
}

# conditional (kind 0) and predictive (kind 1) power of a fixed-sample reference test at interim analyses (Jennison and Turnbull 2025, eq. 11.3, 11.9)
.gs_condpower <- function(info_k, z, info_final, crit, sides, kind, theta = NULL) {
  n <- length(z)
  th <- if (kind == 0L) as.double(theta) else rep(0, n)
  o <- .C("SX_gs_condpower", as.integer(n), as.double(info_k), as.double(z), as.double(info_final), as.double(crit), as.integer(sides),
          as.integer(kind), th, p = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "conditional power")
  o$p
}

# stochastic curtailment boundaries on the Z scale (Lan, Simon and Halperin 1982; Jennison and Turnbull 2025, eq. 11.4-11.5, 11.10-11.12)
.gs_curtail <- function(info_k, info_final, crit, sides, kind, accept, theta, gamma) {
  n <- length(info_k)
  o <- .C("SX_gs_curtail", as.integer(n), as.double(info_k), as.double(info_final), as.double(crit), as.integer(sides), as.integer(kind),
          as.integer(accept), as.double(theta), as.double(gamma), b = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "curtailment boundary")
  o$b
}

# stage-wise p-value, confidence interval and median unbiased estimate on stopping at analysis t = length(info) with statistic z
# (Jennison and Turnbull 2025, sec. 9.4-9.6): p_upper, p_lower, p_two, mle, mue, ci_lo, ci_hi
.gs_stagewise <- function(info, a, b, z, level, r = 18L) {
  o <- .C("SX_gs_stagewise", as.integer(length(info)), as.double(info), as.double(a), as.double(b), as.double(z), as.double(level),
          as.integer(r), out = double(7L), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "stage-wise analysis")
  stats::setNames(o$out, c("p_upper", "p_lower", "p_two", "mle", "mue", "ci_lo", "ci_hi"))
}

# critical value c_j(alpha) of the two-sided parent test at analysis j = length(info) and the repeated p-value of z (Jennison and Turnbull 2025,
# ch. 10, eq. 10.3-10.5, sec. 10.4); kind 0 spending (family, par, frac), kind 1 fixed family (shape, free)
.gs_rci <- function(info, at, kind, family, par, frac, shape, free, alpha, z, r = 18L) {
  j <- length(info)
  o <- .C("SX_gs_rci", as.integer(j), as.integer(at), as.double(info), as.integer(kind), as.integer(family), as.double(par), as.double(frac),
          as.double(shape), as.integer(free), as.double(alpha), as.double(z), as.integer(r), out = double(2L), rc = integer(1L),
          NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "repeated confidence interval")
  stats::setNames(o$out, c("crit", "p_repeated"))
}

# ---- adaptive designs (stage S9): levels of the two-stage combination tests, conditional error function, conditional rejection probability ----
.ad_fisher_k <- function(K, mode, alpha, a0, par = NULL) {
  K <- as.integer(K)
  a0 <- if (K > 1L) as.double(a0) else 1
  o <- .C("SX_ad_fisher_k", K, as.integer(mode), as.double(alpha), a0, as.double(if (is.null(par)) rep(alpha, K) else par),
          c = double(K), P = double(K), rc = integer(1L), PACKAGE = "SurvX")
  if (o$rc != 0L) stop("no multi-stage Fisher design with these arguments (code ", o$rc, ")", call. = FALSE)
  list(c = o$c, P = o$P)
}

.ad_fisher_p <- function(c, a0) {
  K <- length(c)
  o <- .C("SX_ad_fisher_p", as.integer(K), as.double(c), if (K > 1L) as.double(a0) else 1, P = double(K), rc = integer(1L), PACKAGE = "SurvX")
  if (o$rc != 0L) stop("invalid multi-stage Fisher thresholds (code ", o$rc, ")", call. = FALSE)
  o$P
}

.ad_levels <- function(test, mode, alpha, alpha0, par, w, r = 18L) {
  o <- .C("SX_ad_levels", as.integer(test), as.integer(mode), as.double(alpha), as.double(alpha0), as.double(par), as.double(w), as.integer(r),
          out = double(3L), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  if (o$rc == -3L) return(NULL)
  .gs_check_rc(o$rc, "levels of the adaptive design")
  list(alpha1 = o$out[1L], crit = o$out[2L], alpha2 = o$out[3L])
}

.ad_cef <- function(test, p1, alpha1, alpha0, crit, w) {
  n <- length(p1)
  o <- .C("SX_ad_cef", as.integer(test), as.integer(n), as.double(p1), as.double(alpha1), as.double(alpha0), as.double(crit), as.double(w),
          out = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "conditional error function")
  o$out
}

.ad_crp_gs <- function(info, a, b, at, z, theta = 0, r = 18L) {
  o <- .C("SX_ad_crp_gs", as.integer(length(info)), as.double(info), as.double(a), as.double(b), as.integer(at), as.double(z), as.double(theta),
          as.integer(r), out = double(2L), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "conditional rejection probability")
  list(upper = o$out[1L], lower = o$out[2L])
}

# conditional power (W&B eq. 7.2), re-assessed second-stage information (eq. 7.4, 7.6) and the inverse of the conditional error function
.ad_condpower <- function(a, theta, info2) {
  n <- length(a)
  o <- .C("SX_ad_condpower", as.integer(n), as.double(a), as.double(rep_len(theta, n)), as.double(rep_len(info2, n)), out = double(n),
          rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "conditional power")
  o$out
}
.ad_reassess <- function(a, theta, cp, imin, imax) {
  n <- length(a)
  o <- .C("SX_ad_reassess", as.integer(n), as.double(a), as.double(rep_len(theta, n)), as.double(cp), as.double(imin), as.double(imax),
          info = double(n), achieved = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "re-assessment of the second-stage information")
  list(info = o$info, achieved = o$achieved)
}
.ad_pvalue <- function(test, alpha, alpha1, alpha0, w, r, p1, p2) {
  n <- length(p1)
  o <- .C("SX_ad_pvalue", as.integer(test), as.double(alpha), as.double(alpha1), as.double(alpha0), as.double(w), as.integer(r), as.integer(n),
          as.double(p1), as.double(p2), qs = double(n), q1 = double(n), q2 = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "overall and repeated p-values of the adaptive design")
  list(stage = o$qs, rep1 = o$q1, rep2 = o$q2)
}
.ad_bound <- function(test, alpha, alpha1, alpha0, w, r, gamma, est1, se1, est2, se2) {
  n <- length(est1)
  o <- .C("SX_ad_bound", as.integer(test), as.double(alpha), as.double(alpha1), as.double(alpha0), as.double(w), as.integer(r), as.double(gamma),
          as.integer(n), as.double(est1), as.double(se1), as.double(est2), as.double(se2), le = double(n), l1 = double(n), l2 = double(n),
          rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "confidence bounds of the adaptive design")
  list(exact = o$le, rep1 = o$l1, rep2 = o$l2)
}
.ad_estimates <- function(est1, se1, est2, se2, w1, rho) {
  n <- length(est1)
  o <- .C("SX_ad_estimates", as.integer(n), as.double(est1), as.double(se1), as.double(est2), as.double(se2), as.double(w1), as.double(rho),
          ml = double(n), fixed = double(n), adapt = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "point estimates of the adaptive design")
  list(ml = o$ml, fixed = o$fixed, adaptive = o$adapt)
}
.ad_surv <- function(lr, d, r, w, dplan, crit) {
  K <- length(lr); usew <- !is.null(w)
  o <- .C("SX_ad_surv", as.integer(K), as.double(lr), as.double(d), as.double(r), as.integer(usew), as.double(if (usew) w else rep(1, K)),
          as.double(if (usew) rep(1, K) else dplan), as.double(crit), z = double(K), p = double(K), zin = double(K), hr = double(K), est = double(K),
          se = double(K), lo = double(K), hi = double(K), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "stage-wise statistics of the survival trial")
  list(z = o$z, p = o$p, zin = o$zin, hr = o$hr, est = o$est, se = o$se, lo = o$lo, hi = o$hi)
}
.ad_cef_inv <- function(test, cp0, theta, info2, alpha1, alpha0, crit, w) {
  n <- length(cp0)
  o <- .C("SX_ad_cef_inv", as.integer(test), as.integer(n), as.double(cp0), as.double(rep_len(theta, n)), as.double(rep_len(info2, n)),
          as.double(alpha1), as.double(alpha0), as.double(crit), as.double(w), aval = double(n), out = double(n), rc = integer(1L), NAOK = TRUE,
          PACKAGE = "SurvX")
  .gs_check_rc(o$rc, "futility level from the conditional power")
  list(a = o$aval, p1 = o$out)
}
