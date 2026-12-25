# Augmented inverse probability of treatment weighting (AIPTW) of the cumulative incidence, for adjusted_risk(method = "aiptw").
# The nuisance functions (outcome model, treatment model, censoring model) are fitted and evaluated here; the estimator, its
# influence function and the contrasts are computed in the core (survcore/aiptw.hpp, sc_aiptw_cif).

# the data with the treatment set to one value
.ar_setarm <- function(d, treatment, l) {
  d[[treatment]] <- if (is.factor(d[[treatment]])) factor(l, levels = levels(d[[treatment]]))
                    else if (is.logical(d[[treatment]])) as.logical(l)
                    else if (is.numeric(d[[treatment]])) as.numeric(l) else l
  d
}

# The augmentation needs the cause-specific CIF and the all-cause survival of the outcome model on a grid of times (cox, csc, parametric
# models, cure). fg() and directcif() give the cumulative incidence of one cause only: they are accepted without the augmentation.
.ar_aiptw_check <- function(info, aug) {
  base <- info$base
  augment <- isTRUE(aug$augment)
  if (S7::S7_inherits(base, FrailtyFit))
    stop("method = \"aiptw\" does not take an outcome model with frailty(): the augmentation needs the ",
         "all-cause survival of the subject given the covariates. Use method = \"gformula\" or \"ipw\".", call. = FALSE)
  step_ok <- S7::S7_inherits(base, CoxFit) || S7::S7_inherits(base, CSCFit) || S7::S7_inherits(base, ParSurvFit) ||
             S7::S7_inherits(base, ParCSCFit) || S7::S7_inherits(base, CureFit)
  one_cause <- S7::S7_inherits(base, FineGrayFit) || S7::S7_inherits(base, DirectCIFFit)
  if (!step_ok && !one_cause)
    stop("method = \"aiptw\" takes an outcome model fitted by cox(), csc(), parsurv(), cure(), a parametric competing-risks model, ",
         "or (with augment = FALSE) fg() or directcif(); for this model use method = \"gformula\" or \"ipw\"", call. = FALSE)
  if (one_cause && augment)
    stop("method = \"aiptw\" with an outcome model fitted by fg() or directcif(): these models give the cumulative incidence of one cause only, ",
         "not the all-cause survival that the augmentation by the censoring martingale needs. Use csc() (the cause-specific hazards of every ",
         "cause), or augment = FALSE for the estimator without the augmentation (outcome model, treatment weights and censoring weights; ",
         "consistent when the outcome model is right, or when the treatment model and the censoring model are right).", call. = FALSE)
  if (!is.null(info$entry))
    stop("method = \"aiptw\" does not support delayed entry (left truncation): no augmented estimator for left-truncated data is derived in the ",
         "literature that the package cites. Use method = \"gformula\" (the outcome model carries the entry) or method = \"ipw\" ",
         "(the weighted estimate uses the entry of the outcome model).", call. = FALSE)
  invisible(TRUE)
}

# list(F = n x length(times) cumulative incidence of the cause, S = all-cause survival or NULL) of the model for the rows of nd;
# without the augmentation only the cumulative incidence is needed (any outcome model of adjusted_risk())
.ar_aiptw_pred <- function(fit, info, nd, times, augment) {
  base <- info$base
  if (!augment) return(list(F = as.matrix(info$risk(fit, nd, times)), S = NULL))
  # the result of time_effects() predicts with its time-varying effects
  te <- S7::S7_inherits(fit, TimeEffects)
  if (info$kind == "single") {
    S <- as.matrix(if (te) predict(fit, nd, times = times) else predict(base, nd, times = times, type = "survival"))
    return(list(F = .sx_ew("complement", S), S = S))
  }
  Fk <- lapply(seq_len(base@K), function(k) as.matrix(if (!te && S7::S7_inherits(base, ParCSCFit)) predict(base, nd, times = times, cause = k, threads = info$threads)
                                                      else predict(fit, nd, times = times, cause = k)))
  S <- .sx_ew("complement", Fk[[1L]])
  for (k in seq_len(base@K)[-1L]) S <- .sx_ew("sub", S, Fk[[k]])
  list(F = Fk[[info$cause]], S = S)
}

# Grid of times of the nuisance functions. The censoring survival G jumps only at censoring times, so the martingale integral has mass only
# there, and G(t-) at an event time is its value at the grid time below it. The grid is therefore the evaluation times, the censoring times
# and (for the left limit S(t-) of a step model) the observed time just below each censoring time: about the number of censored subjects
# instead of the number of subjects (exact: the same numbers as the grid of all observed times, option survx.aiptw_full_grid = TRUE, which
# the tests use). Without the augmentation S is not needed and the grid holds the censoring times only.
.ar_aiptw_grid <- function(info, tt, augment) {
  tmax <- max(tt)
  if (isTRUE(getOption("survx.aiptw_full_grid", FALSE))) return(sort(unique(c(0, tt, info$time[info$time <= tmax]))))
  ct <- info$time[info$status == 0L & info$time <= tmax]
  prev <- NULL
  if (augment && length(ct)) {
    ut <- sort(unique(info$time))
    k <- findInterval(ct, ut, left.open = TRUE)          # number of observed times below each censoring time
    prev <- ut[k[k > 0L]]
  }
  sort(unique(c(0, tt, ct, prev)))
}

# Cox model of the censoring time: the covariates of the outcome model (default), a given one-sided formula, or none
.ar_aiptw_cens_fit <- function(d, info, censoring) {
  base <- info$base
  rhs <- if (is.null(censoring)) {
    lab <- attr(stats::delete.response(base@terms), "term.labels")
    sv <- tryCatch(base@strata_vars, error = function(e) NULL)
    lc <- if (S7::S7_inherits(base, CureFit)) attr(base@cure_terms, "term.labels")   # covariates of the cured fraction
    unique(c(lab, sv, lc))
  } else {
    if (!inherits(censoring, "formula") || length(censoring) != 2L)
      stop("censoring must be a one-sided formula such as ~ age + sex (or ~ 1 for the marginal censoring distribution)", call. = FALSE)
    .sx_no_offset(stats::terms(censoring))
    .ar_complete(censoring[[2L]], d, "censoring", environment(censoring))
    attr(stats::terms(censoring), "term.labels")
  }
  d$.sx_ct <- info$time
  d$.sx_cs <- as.integer(info$status == 0L)
  if (sum(d$.sx_cs) < 2L) stop("method = \"aiptw\": fewer than two censored observations; there is nothing to estimate in the censoring model", call. = FALSE)
  if (!length(rhs)) return(list(fit = NULL, data = d))      # no covariates: the Kaplan-Meier estimator of the censoring distribution
  f <- stats::reformulate(rhs, response = quote(Event(.sx_ct, .sx_cs)))
  # the censoring model carries the case weights of the outcome model (the data in which subject i is repeated cw_i times)
  list(fit = suppressWarnings(cox(f, data = d, weights = info$cw)), data = d)
}

# censoring survival G(t) and hazard increments of every subject at the grid times (n x length(grid)): from the Cox model of the
# censoring time, or, without covariates, the Kaplan-Meier estimator (increments d / Y, G = prod (1 - d / Y)), weighted by cw when given
.ar_aiptw_cens <- function(cf, grid, n, cw = NULL) {
  if (!is.null(cf$fit)) return(list(G = as.matrix(predict(cf$fit, cf$data, times = grid, type = "survival")), dLam = NULL))
  d <- cf$data; m <- length(grid)
  if (!is.null(cw)) {
    # weighted Kaplan-Meier by the weighted Aalen-Johansen estimator of the core (one event type, the censoring): G = 1 - F, and the
    # increment d / Y is 1 - G(t) / G(t-)
    Gt <- .sx_ew("complement", .ar_wcif(d$.sx_ct, d$.sx_cs, NULL, cw, 1L, grid))
    Gl <- c(1, Gt[-m])
    dl <- .sx_ew("complement", .sx_ew("div", Gt, Gl))
    return(list(G = matrix(rep(Gt, each = n), n, m), dLam = matrix(rep(dl, each = n), n, m)))
  }
  r <- .C("SX_km", as.integer(n), as.double(d$.sx_ct), as.integer(d$.sx_cs), tt = double(n), nr = double(n), ne = double(n), sv = double(n),
          se = double(n), m = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "Kaplan-Meier estimate of the censoring distribution")
  k <- seq_len(r$m)
  Gt <- .step_at(r$tt[k], r$sv[k], grid, 1)
  idx <- match(grid, r$tt[k])
  dl <- rep(0, m); hit <- !is.na(idx)
  dl[hit] <- .sx_ew("div", r$ne[k][idx[hit]], r$nr[k][idx[hit]])
  list(G = matrix(rep(Gt, each = n), n, m), dLam = matrix(rep(dl, each = n), n, m))
}

# a number of bytes as text (unit conversion for the message only)
.ar_bytes <- function(b) if (b >= 2^30) paste(round(b / 2^30, 1), "GB") else paste(round(b / 2^20, 1), "MB")

# the AIPTW estimate of the cumulative incidence under every treatment value at the times tt
# (rows = treatment values, columns = tt), with the influence-function standard errors
.ar_aiptw <- function(fit, d, info, treatment, lev, tt, ps, aug, tg, se = TRUE) {
  .ar_aiptw_check(info, aug)
  n <- nrow(d); K <- length(lev); nt <- length(tt)
  cw <- info$cw
  augment <- isTRUE(aug$augment)
  a <- match(as.character(d[[treatment]]), lev)
  grid <- .ar_aiptw_grid(info, tt, augment)
  ng <- length(grid)
  tj <- match(tt, grid)
  # memory: the nuisance matrices are n x ng doubles (K arms of F and S, and the censoring survival and hazard)
  cells <- as.numeric(n) * ng * (if (augment) 2 * K + 3 else K + 2)
  lim <- getOption("survx.aiptw_max_cells", 1.5e8)
  if (cells > lim)
    stop("method = \"aiptw\" needs about ", .ar_bytes(cells * 8), " for the nuisance functions (", n, " subjects x ", ng,
         " times); the limit is ", .ar_bytes(lim * 8), ". Use augment = FALSE (needs no survival matrices), fewer subjects, ",
         "or raise the limit with options(survx.aiptw_max_cells = ) (the number of values held, 8 bytes each).", call. = FALSE)
  arms <- lapply(lev, function(l) .ar_aiptw_pred(fit, info, .ar_setarm(d, treatment, l), grid, augment))
  Fobs <- Sobs <- double(1)
  if (augment) {
    Fobs <- Sobs <- matrix(0, n, ng)
    for (k in seq_len(K)) {
      idx <- which(a == k)
      Fobs[idx, ] <- arms[[k]]$F[idx, , drop = FALSE]
      Sobs[idx, ] <- arms[[k]]$S[idx, , drop = FALSE]
    }
  }
  Fa <- array(0, c(nt, K, n))
  for (k in seq_len(K)) Fa[, k, ] <- t(arms[[k]]$F[, tj, drop = FALSE])
  cf <- .ar_aiptw_cens_fit(d, info, aug$censoring)
  cg <- .ar_aiptw_cens(cf, grid, n, cw)
  pa <- if (is.null(cw)) .sx_ew("div", tabulate(a, K), n)
        else .sx_ew("div", vapply(seq_len(K), function(k) .sx_reduce("sum", cw[a == k]), numeric(1)), .sx_reduce("sum", cw))
  # P(A = A_i | Z_i) from the stabilised weights (truncated ones included); another target population uses its weights themselves
  e <- if (tg$code == 0L) .sx_ew("div", pa[a], ps$w) else rep(1, n)
  design <- tg$code > 0L && se                       # the variance with the estimation of the treatment model
  cl <- if (se) info$cluster
  stepS <- S7::S7_inherits(info$base, CoxFit) || S7::S7_inherits(info$base, CSCFit)
  r <- .C("SX_aiptw_cif", as.integer(n), as.integer(K), as.integer(nt), as.integer(ng), as.double(grid), as.double(tt),
          as.double(info$time), as.integer(info$status), as.integer(info$cause), as.integer(a - 1L), as.double(e),
          if (augment) .rm(Fobs) else Fobs, if (augment) .rm(Sobs) else Sobs, .rm(cg$G), as.double(Fa), as.integer(!is.null(cg$dLam)),
          if (is.null(cg$dLam)) double(1) else .rm(cg$dLam), as.integer(augment), as.integer(stepS),
          as.integer(!is.null(cw)), if (is.null(cw)) double(1) else as.double(cw),
          if (design) ncol(ps$X) else 0L, if (design) .rm(ps$X) else double(1), .rm(ps$P), tg$code, tg$focal, as.double(ps$w),
          as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else cl,
          psi = double(K * nt), se = double(K * nt), diff = double((K - 1L) * nt), diff_se = double((K - 1L) * nt),
          ratio = double((K - 1L) * nt), lratio_se = double((K - 1L) * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "AIPTW estimate")
  na <- function(v) ifelse(is.nan(v), NA_real_, v)
  list(risk = .matrix_rm(r$psi, K, nt),
       an = list(se = .matrix_rm(r$se, K, nt), diff = .matrix_rm(r$diff, K - 1L, nt), diff_se = .matrix_rm(r$diff_se, K - 1L, nt),
                 ratio = .matrix_rm(r$ratio, K - 1L, nt), lratio_se = .matrix_rm(na(r$lratio_se), K - 1L, nt)),
       cens = cf$fit)
}
