# Covariates that change at stated times with hazards in continuous time, for data in the (start, stop] form of cox() and csc().
# The covariates are measured at 'measure_times' and held until the next one; their models are those of 'time_covariates' in discrete
# time. Within an interval the event is drawn by the core by inversion of the cumulative hazard (Beyersmann et al. 2009, sec. 3.2 and 4.5;
# the step-function covariate is an extension, project rule 10(c)). The truth is the mean over covariate histories of the probabilities of
# every history, accumulated by the core interval by interval. Layout only.

# the specifications of the causes with the covariates of one interval
.sim_tvc_specs <- function(causes, lab, frame, fr_lz, shared) {
  n <- nrow(frame)
  specs <- lapply(seq_along(causes), function(k) {
    what <- paste0("cause '", lab[k], "'")
    s <- .sim_spec(causes[[k]], frame, n, what, anc_ok = TRUE)
    if (!is.null(fr_lz)) s <- .sim_spec_frailty(s, fr_lz[, if (shared) 1L else k], what)
    s
  })
  X <- do.call(cbind, lapply(specs, .sim_X))
  if (is.null(X)) X <- matrix(0, n, 0L)
  list(pk = .sim_pack(specs, 0L), X = X, p = vapply(specs, function(s) s$p, 0L))
}

.sim_tvc_args <- function(n, K, q) {
  pk <- q$pk
  list(as.integer(n), as.integer(K), as.integer(ncol(q$X)), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots,
       as.double(if (length(pk$knots)) pk$knots else 0), as.double(pk$theta), as.double(if (ncol(q$X)) t(q$X) else 0))
}

.sim_surv_tvc <- function(cl, n, causes, lab, data, time_covariates, measure_times, tau, truth, times, tmax, truth_at, truth_paths, seed, rng, cx, cens_kinds, fr, cid) {
  br <- measure_times
  if (!is.numeric(br) || !length(br) || length(br) > 1000L || anyNA(br) || any(!is.finite(br)) || br[1L] != 0 || is.unsorted(br, strictly = TRUE))
    stop("'measure_times' (the times at which the covariates are measured) must be increasing numbers that start at 0, at most 1000", call. = FALSE)
  br <- as.double(br); nk <- length(br)
  K <- length(causes)
  if (any(vapply(causes, function(cz) !is.null(cz[["tt"]]) || isTRUE(cz$scale %in% c("cif", "cif_conditional", "subdistribution", "discrete")), NA)))
    stop("with 'time_covariates' in continuous time every cause is a cause-specific hazard without 'tt' (a model of the cumulative incidence has no meaning for covariates that depend on the subject's own history)", call. = FALSE)
  seed <- .resolve_seed(seed, rng)
  base <- if (is.null(data)) data.frame(row.names = seq_len(n)) else data
  for (v in names(base)) if (is.character(base[[v]])) base[[v]] <- factor(base[[v]])
  tv <- .sim_tv_parse(time_covariates, names(base))
  if (!is.null(cid) && "cluster" %in% names(base)) cid <- NULL
  end <- if (is.null(cx)) rep(tau, n) else .sx_ew("pmin", cx, tau)
  alive <- rep(TRUE, n); cur <- list(); rows <- vector("list", nk); p1 <- NULL
  upper <- c(br[-1L], Inf)
  for (j in seq_len(nk)) {
    off <- 20000L + 100L * j
    new <- .sim_tv_measure(tv, function(c) base, cur, j, j == 1L, seed, if (j == 1L) 19900L else off)
    lag <- if (j == 1L) new else cur; cur <- new
    q <- .sim_tvc_specs(causes, lab, .sim_tv_frame(base, cur, lag, j), fr$lz, isTRUE(fr$shared))
    if (is.null(p1)) p1 <- q$p else if (!identical(p1, q$p)) stop("the formulas of the causes do not give the same columns in every interval (a factor level may be missing)", call. = FALSE)
    s <- .seed_plus(seed, off)
    r <- .with_seed(s, do.call(".C", c(list(SX_sim_piece), .sim_tvc_args(n, K, q), list(br[j], upper[j], as.double(if (is.null(s)) 0 else s), as.integer(!.seed_core(s)),
                    time = double(n), cause = integer(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))))
    .sx_rc(r$rc, "simulation with covariates that change over follow-up")
    at <- which(alive)
    if (!length(at)) next
    stop_t <- .sx_ew("pmin", end[at], upper[j])
    ev <- r$cause[at] > 0L & .sx_cmp("le", r$time[at], stop_t)
    stop_t[ev] <- r$time[at][ev]
    if (any(is.infinite(stop_t))) stop(sum(is.infinite(stop_t)), " subject(s) never fail and are not censored: give 'tau' or a 'censoring' model", call. = FALSE)
    d <- data.frame(id = at, start = rep(br[j], length(at)), stop = stop_t, status = ifelse(ev, r$cause[at], 0L))
    if (!is.null(cid)) d$cluster <- cid[at]
    if (ncol(base)) d <- cbind(d, base[at, , drop = FALSE])
    d <- cbind(d, as.data.frame(lapply(cur, function(v) v[at]), check.names = FALSE))
    rows[[j]] <- d
    alive[at] <- !ev & .sx_cmp("gt", end[at], upper[j])
  }
  d <- do.call(rbind, rows)
  d <- d[order(d$id, d$start), , drop = FALSE]
  rownames(d) <- NULL
  tr <- NULL
  if (truth) tr <- .sim_tvc_truth(causes, lab, base, data, tv, br, tau, times, tmax, truth_at, truth_paths, seed, d$stop, !is.null(fr))
  SurvXSim(model_call = cl, data = d, truth = c(tr, list()),
           settings = list(causes = lab, K = K, n = n, censoring = !is.null(cx), mechanisms = cens_kinds, tau = tau, seed = seed, rng = rng,
                           baselines = vapply(causes, function(cz) if (is.null(cz$baseline)) "weibull" else cz$baseline, ""), subdistribution = FALSE, plateau = NA_real_,
                           time_covariates = vapply(tv, function(z) z$name, ""), measure_times = br, truth_paths = if (truth) truth_paths,
                           frailty = if (!is.null(fr)) fr[c("dist", "variance", "level", "shared", "cor")]))
}

# truth: for every row of 'truth_at', covariate histories drawn from their models and the probabilities of every history accumulated over
# the pieces of a grid made of the measurement times and the requested times
.sim_tvc_truth <- function(causes, lab, base, data, tv, br, tau, times, tmax, truth_at, truth_paths, seed, observed, frail) {
  K <- length(causes)
  if (is.null(times)) {
    tm <- if (!is.null(tmax)) tmax else if (is.finite(tau)) tau else stats::quantile(observed, 0.99, names = FALSE)
    if (!is.numeric(tm) || length(tm) != 1L || !is.finite(tm) || tm <= 0) stop("'tmax' must be one positive number", call. = FALSE)
    times <- sort(unique(c(br[.sx_cmp("lt", br, tm)], .sx_seq(0, tm, 11L))))
  }
  if (!is.numeric(times) || !length(times) || anyNA(times) || any(!is.finite(times)) || any(times < 0) || is.unsorted(times)) stop("'times' must be increasing non-negative numbers", call. = FALSE)
  times <- as.double(times); m <- length(times); last <- max(times)
  at <- truth_at
  if (is.null(at)) at <- if (is.null(data)) data.frame(row = 1L)[, 0L] else unique(data)
  if (!is.data.frame(at)) stop("'truth_at' must be a data frame of covariate values", call. = FALSE)
  nx <- if (ncol(at) == 0L) 1L else nrow(at)
  if (nx > 50L && is.null(truth_at)) stop("'truth_at' is needed: the data have ", nx, " distinct covariate rows (more than 50); name the rows at which the truth is wanted", call. = FALSE)
  grid <- sort(unique(c(0, br[.sx_cmp("lt", br, last)], times)))
  N <- max(2000L, truth_paths %/% nx)
  cif <- array(0, c(nx, m, K), dimnames = list(NULL, NULL, lab)); surv <- matrix(1, nx, m); rmst <- double(nx); mcse <- 0
  mean_of <- function(x) .sx_ew("div", .sx_reduce("sum", x), N)
  for (i in seq_len(nx)) {
    one <- if (ncol(at)) at[rep(i, N), , drop = FALSE] else data.frame(row.names = seq_len(N))
    for (v in names(one)) if (v %in% names(base) && is.factor(base[[v]])) one[[v]] <- factor(as.character(one[[v]]), levels = levels(base[[v]]))
    if (length(miss <- setdiff(names(base), names(one)))) stop("'truth_at' must give every baseline covariate; missing: ", paste(miss, collapse = ", "), call. = FALSE)
    S <- rep(1, N); Fm <- matrix(0, N, K); area <- rep(0, N); cur <- list(); j <- 0L; q <- NULL
    lz <- if (frail) matrix(0, N, K)        # the truth is conditional on a frailty of one
    for (g in seq_len(length(grid) - 1L)) {
      lo <- grid[g]; hi <- grid[g + 1L]
      while (j < length(br) && .sx_cmp("le", br[j + 1L], lo)) {
        j <- j + 1L
        new <- .sim_tv_measure(tv, function(c) one, cur, j, j == 1L, seed, 1000000L + if (j == 1L) 19900L else 20000L + 100L * j)
        lag <- if (j == 1L) new else cur; cur <- new
        q <- .sim_tvc_specs(causes, lab, .sim_tv_frame(one, cur, lag, j), lz, FALSE)
      }
      r <- do.call(".C", c(list(SX_sim_piece_truth), .sim_tvc_args(N, K, q), list(lo, hi, dF = double(N * K), surv = double(N), rm = double(N), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")))
      .sx_rc(r$rc, "truth of the simulated data")
      dF <- matrix(r$dF, N, K, byrow = TRUE)
      for (k in seq_len(K)) Fm[, k] <- .sx_ew("add", Fm[, k], .sx_ew("mul", S, dF[, k]))
      area <- .sx_ew("add", area, .sx_ew("mul", S, r$rm))
      S <- .sx_ew("mul", S, r$surv)
      for (u in which(.sx_cmp("eq", times, hi))) {
        for (k in seq_len(K)) cif[i, u, k] <- mean_of(Fm[, k])
        surv[i, u] <- mean_of(S)
        se <- .sx_ew("sqrt", .sx_ew("div", .sx_ew("pmax", .sx_ew("sub", mean_of(.sx_ew("mul", S, S)), .sx_ew("mul", surv[i, u], surv[i, u])), 0), N))
        mcse <- .sx_ew("pmax", mcse, se)
      }
    }
    rmst[i] <- mean_of(area)
  }
  list(times = times, at = at, cif = cif, survival = surv, rmst = rmst, tau_rmst = last, mcse = mcse)
}
