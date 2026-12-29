# Fine-Gray model with a shared gamma frailty for clustered competing-risks data: fg(Event(time, status) ~ x + frailty(id)). The weighted
# risk set with a random effect is that of Katsahian et al. (2006), eqs. (3), (6), (7) (normal random effect, penalised partial likelihood);
# the gamma frailty with the marginal likelihood of Klein (1992) on that risk set is an extension (project rule 10(c)).
# The data are expanded to the Fine-Gray counting-process rows (subjects with a competing event stay in the risk set with the weight
# G(t)/G(T)); the marginal likelihood of the subdistribution hazard with a gamma frailty is maximised over the weighted rows by the
# EM fixed point of the core (sc_cox_frailty_ext). The estimate treats the censoring weights as known.
# strata(): every stratum has its own baseline subdistribution hazard (the extension rows of a subject with a competing event are built within its
# stratum by sc_fg_expand_ext) and all strata share one frailty distribution (sc_cox_frailty_strata).
# Delayed entry, offset(), strata, censoring_strata and a covariate-dependent censoring model go through the weighted rows of sc_fg_expand_ext
# (the same weights as fg() without frailty); without them the rows of competing events are never built (sc_fg_frailty, much faster).
# variance = "bootstrap": the clusters are resampled with replacement and the whole fit (weights included) is repeated.

# one fit of the model on the rows of a model frame: returns the core output r, the Fine-Gray fit without frailty c0 (starting values,
# theta = 0, loglik_null) and the number of clusters. g: 1-based cluster codes (all of 1..C present).
.fg_frailty_core <- function(time, status, X, entry, offset, weights, g, C, cause, cgc, cz, tz, entry_weights, max_iter, tol, strata = NULL, n_strata = 0L) {
  n <- length(time); p <- ncol(X); nm <- colnames(X)
  extras <- !is.null(entry) || !is.null(offset) || !is.null(weights) || !is.null(cgc) || !is.null(cz) || !is.null(strata)
  if (extras) {
    rows <- .fg_expand_ext(time, status, entry, cause, weights, cgc, entry_weights, strata, cz, tz, max_iter, tol)
    k <- rows$id
    c1 <- .fg_fit_core(time, status, X, cause, entry, weights, offset, strata, cgc, NULL, entry_weights, max_iter, tol, cens_z = cz, trunc_z = tz)
    c0 <- list(coefficients = stats::setNames(c1$coefficients, nm), vcov = c1$vcov_model, loglik_null = c1$loglik_null)
    nr <- nrow(rows)
    init <- as.double(c(c0$coefficients, .sx_ew("log", 0.5)))
    Xk <- .rm(X[k, , drop = FALSE]); ok <- if (is.null(offset)) double(1) else as.double(offset[k])
    r <- if (is.null(strata))
      .C(SX_cox_frailty_ext, as.integer(nr), as.integer(p), 1L, as.double(rows$start), as.double(rows$stop), as.integer(rows$status), 1L, as.double(rows$w),
         Xk, as.integer(!is.null(offset)), ok, as.integer(g)[k] - 1L, as.integer(C), init, as.integer(max(max_iter, 100L)), as.double(tol), est = double(p + 1L), var = double((p + 1L)^2),
         info_d = double(3), info_i = integer(4), K = integer(1), tk = double(nr), hk = double(nr), shape = double(C), rate = double(C), rc = integer(1),
         NAOK = TRUE, PACKAGE = "SurvX")
    else
      .C(SX_cox_frailty_strata, as.integer(nr), as.integer(p), 1L, as.double(rows$start), as.double(rows$stop), as.integer(rows$status), 1L, as.double(rows$w),
         Xk, as.integer(!is.null(offset)), ok, as.integer(g)[k] - 1L, as.integer(C), as.integer(strata)[k], as.integer(n_strata), init,
         as.integer(max(max_iter, 100L)), as.double(tol), est = double(p + 1L), var = double((p + 1L)^2),
         info_d = double(3), info_i = integer(4), K = integer(1), tk = double(nr), hk = double(nr), sk = integer(nr), shape = double(C), rate = double(C), rc = integer(1),
         NAOK = TRUE, PACKAGE = "SurvX")
  } else {
    # the Fine-Gray model without frailty (the scan of the core): starting values, the variance at theta = 0 and loglik_null
    c0 <- .C(SX_fg, as.integer(n), as.integer(p), as.double(time), as.integer(status), .rm(X), as.integer(cause),
             50L, 1e-10, beta = double(p), var_model = double(p * p), var_robust = double(p * p), info_d = double(3),
             info_i = integer(4), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(c0$rc, "fg")
    c0 <- list(coefficients = stats::setNames(c0$beta, nm), vcov = matrix(c0$var_model, p, p, dimnames = list(nm, nm)), loglik_null = c0$info_d[1L])
    r <- .C(SX_fg_frailty, as.integer(n), as.integer(p), as.double(time), as.integer(status), as.integer(cause), .rm(X),
            as.integer(g) - 1L, as.integer(C), as.double(c(c0$coefficients, .sx_ew("log", 0.5))),
            as.integer(max(max_iter, 100L)), as.double(tol), est = double(p + 1L), var = double((p + 1L)^2), info_d = double(3),
            info_i = integer(4), K = integer(1), tk = double(n), hk = double(n), shape = double(C), rate = double(C), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
  }
  list(r = r, c0 = c0)
}

# coefficients and theta of one fit on the subjects i (clusters renumbered), NA when it fails
.fg_frailty_boot_fit <- function(f, weights, g, cgc, cz, tz, i, cluster_draw, cause, entry_weights, max_iter, tol) {
  gb <- match(cluster_draw, unique(cluster_draw))
  p <- ncol(f$X)
  out <- tryCatch({
    z <- .fg_frailty_core(f$time[i], f$status[i], f$X[i, , drop = FALSE], if (is.null(f$entry)) NULL else f$entry[i], if (is.null(f$offset)) NULL else f$offset[i], if (is.null(weights)) NULL else weights[i],
                          gb, max(gb), cause, if (is.null(cgc)) NULL else cgc[i], if (is.null(cz)) NULL else cz[i, , drop = FALSE],
                          if (is.null(tz)) NULL else tz[i, , drop = FALSE], entry_weights, max_iter, tol,
                          if (is.null(f$strata)) NULL else f$strata[i], length(f$strata_levels))
    if (z$r$rc != 0L || !as.logical(z$r$info_i[2L])) rep(NA_real_, p) else if (.sx_ew("exp", z$r$est[p + 1L]) < 1e-5) unname(z$c0$coefficients) else unname(z$r$est[seq_len(p)])
  }, error = function(e) rep(NA_real_, p))
  out
}

.fg_frailty <- function(cl, f, cause, weights, cg, cz, tz, entry_weights, variance, variance_given, max_iter, tol, B = 200L, seed = NULL) {
  if (variance_given && !variance %in% c("model", "bootstrap"))
    stop("fg() with frailty(): the standard errors come from the profile likelihood (variance = \"model\", the default) or from a bootstrap of the clusters (variance = \"bootstrap\"); other variance forms are not available", call. = FALSE)
  if (!is.null(f$time2)) stop("frailty() is not available for interval-censored data", call. = FALSE)
  if (!is.null(f$entry) && !isTRUE(getOption("survx.frailty_entry")))
    stop("fg() with frailty(): delayed entry is not available. Simulations with a known truth (60 to 400 clusters) gave estimates of the coefficient and of the frailty variance that do not approach the truth as the number of clusters grows, and intervals that cover too rarely (the estimator is the same as that of frailtyEM::emfrail, which shows the same behaviour). Use fg() without frailty() and with cluster() for delayed entry, or drop the entry times if the subjects were observed from time 0. (options(survx.frailty_entry = TRUE) switches this check off for validation work only.)", call. = FALSE)
  g <- .frailty_ids(f)
  n <- length(f$time); p <- ncol(f$X); C <- nlevels(g)
  if (p < 1L && is.null(f$offset)) stop("at least one covariate or an offset() is needed", call. = FALSE)
  if (!any(f$status == cause)) stop("no subject has the cause ", cause, call. = FALSE)
  cgc <- cg$codes; czm <- if (!is.null(cz)) cz$X; tzm <- if (!is.null(tz)) tz$X
  z <- .fg_frailty_core(f$time, f$status, f$X, f$entry, f$offset, weights, as.integer(g), C, cause, cgc, czm, tzm, entry_weights, max_iter, tol,
                        f$strata, length(f$strata_levels))
  r <- z$r; c0 <- z$c0
  .sx_rc(r$rc, "Fine-Gray model with frailty")
  nm <- colnames(f$X)
  theta <- .sx_ew("exp", r$est[p + 1L])
  V <- matrix(r$var, p + 1L, p + 1L, byrow = TRUE, dimnames = list(c(nm, "log(theta)"), c(nm, "log(theta)")))
  boundary <- theta < 1e-5
  ll <- r$info_d[2L]; ll0 <- r$info_d[1L]
  if (boundary) {
    beta <- c0$coefficients; Vb <- c0$vcov; theta <- 0; tse <- NA_real_; ll <- ll0
  } else {
    beta <- stats::setNames(r$est[seq_len(p)], nm); Vb <- V[seq_len(p), seq_len(p), drop = FALSE]
    tse <- .sx_ew("exp_se", r$est[p + 1L], V[p + 1L, p + 1L])
  }
  vb <- NULL
  if (identical(variance, "bootstrap")) {
    if (B < 2L) stop("B must be at least 2", call. = FALSE)
    units <- split(seq_len(n), g)
    draws <- .sx_resample(length(units), as.integer(B), seed)
    est <- matrix(NA_real_, B, p)
    for (b in seq_len(B)) {
      idx <- units[draws[b, ]]
      i <- unlist(idx, use.names = FALSE)
      est[b, ] <- .fg_frailty_boot_fit(f, weights, g, cgc, czm, tzm, i, rep(seq_along(idx), lengths(idx)), cause, entry_weights, max_iter, tol)
    }
    rb <- .C(SX_cov_complete, as.integer(B), as.integer(p), .rm(est), out = double(p * p), nok = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(rb$rc, "bootstrap variance")
    if (rb$nok < max(10L, B / 2)) stop("the bootstrap failed: only ", rb$nok, " of ", B, " samples could be fitted", call. = FALSE)
    if (rb$nok < B) warning(B - rb$nok, " of ", B, " bootstrap samples could not be fitted and were left out", call. = FALSE)
    vb <- structure(matrix(rb$out, p, p, dimnames = list(nm, nm)), B = rb$nok)
    Vb <- vb
  }
  K <- r$K
  ev <- as.integer(f$status == cause)
  FrailtyFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts,
             coefficients = beta, vcov = Vb, loglik = ll, n = n, nevent = as.integer(sum(ev)),
             iterations = as.integer(r$info_i[1L]), converged = as.logical(r$info_i[2L]) && (boundary || all(is.finite(diag(V)))),
             flags = as.integer(r$info_i[3L]), time = f$time, status = f$status, X = f$X, weights = weights,
             kind = "cox", base = NULL, theta = theta, theta_se = tse, vcov_full = V, boundary = boundary,
             loglik0 = ll0, lrt = .frailty_lrt(ll, ll0, boundary), cluster = levels(g), cluster_index = as.integer(g),
             cluster_var = .frailty_var_name(f$frailty_var), shape = r$shape, rate = r$rate,
             basehaz = if (is.null(f$strata)) data.frame(time = r$tk[seq_len(K)], hazard = r$hk[seq_len(K)])
                       else data.frame(time = r$tk[seq_len(K)], hazard = r$hk[seq_len(K)], stratum = r$sk[seq_len(K)]),
             loglik_null = c0$loglik_null, offset = f$offset, offset_terms = f$offset_terms, fg_cause = as.integer(cause), vcov_boot = vb,
             strata = f$strata, strata_levels = f$strata_levels, strata_vars = f$strata_vars)
}
