# Stage SIM3, slice 4: separable effects. Two parts: competing events in discrete time with logistic hazards (the core draws and evaluates them,
# sc_sim_discrete and sc_sim_discrete_truth) and the truth of the separable effects of a treatment, for the discrete and for the cause-specific
# hazard models. Layout only: the design rows with the treatment set to each value are built here and every number comes from the core.

# the discrete scale allows the options that have a meaning for it; the others stop here, before anything is drawn
.sim_discrete_check <- function(causes, entry, round, interval, cluster, frailty, cure) {
  if (!is.list(causes) || !any(vapply(causes, function(cz) is.list(cz) && identical(cz$scale, "discrete"), NA))) return(invisible(NULL))
  if (length(causes) != 2L || !all(vapply(causes, function(cz) is.list(cz) && identical(cz$scale, "discrete"), NA)))
    stop("scale = \"discrete\" is given to exactly two causes: the first is the event of interest, the second the competing event", call. = FALSE)
  why <- c(entry = "an entry inside an interval has no place in the discrete model", round = "the times are already the ends of the intervals",
           interval = "the times are already grouped into the intervals of 'breaks'", cluster = "no source defines clusters for these discrete hazards",
           frailty = "a multiplicative frailty is not defined for logistic discrete hazards", cure = "'cure' needs one cause")
  given <- c(entry = !is.null(entry), round = !is.null(round), interval = !is.null(interval), cluster = !is.null(cluster), frailty = !is.null(frailty), cure = !is.null(cure))
  if (any(given)) { k <- names(which(given))[1L]; stop("'", k, "' is not offered with scale = \"discrete\": ", why[[k]], call. = FALSE) }
  invisible(NULL)
}

# design matrix of one discrete cause in 'data' (columns without intercept)
.sim_discrete_x <- function(fm, data, n, what) {
  if (is.null(fm)) return(matrix(0, n, 0L))
  if (!inherits(fm, "formula") || length(fm) != 2L) stop(what, ": 'formula' must be one-sided, for example ~ trt + age", call. = FALSE)
  if (is.null(data)) stop(what, ": 'formula' needs 'data' or 'covariates'", call. = FALSE)
  mm <- .sim_mm_fast(fm, data)
  if (is.null(mm)) mm <- tryCatch(stats::model.matrix(fm, data), error = function(e) stop(what, ": the formula cannot be evaluated in 'data': ", conditionMessage(e), call. = FALSE))
  X <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  if (nrow(X) != n) stop(what, ": the formula dropped rows with missing values; give complete covariates", call. = FALSE)
  X
}

# breaks, intercepts (nk x 2), coefficients (columns x nk) and design matrices of the two discrete causes
.sim_discrete_parse <- function(causes, lab, data, n) {
  br <- causes[[1L]][["breaks"]]
  if (!is.numeric(br) || length(br) < 2L || anyNA(br) || any(!is.finite(br)) || br[1L] != 0 || is.unsorted(br, strictly = TRUE))
    stop("cause '", lab[1L], "': 'breaks' (the end points of the intervals) must be increasing numbers that start at 0, for example 0:24", call. = FALSE)
  br <- as.double(br); nk <- length(br) - 1L
  one <- function(k) {
    sp <- causes[[k]]; what <- paste0("cause '", lab[k], "'")
    known <- c("scale", "breaks", "intercept", "formula", "coef")
    if (length(bad <- setdiff(names(sp), known))) stop(what, ": unknown element(s) ", paste0("'", bad, "'", collapse = ", "), "; with scale = \"discrete\" the elements are ", paste(known, collapse = ", "), call. = FALSE)
    if (!is.null(sp[["breaks"]]) && !identical(as.double(sp[["breaks"]]), br)) stop(what, ": 'breaks' must be the same for both causes (it may be left out of the second one)", call. = FALSE)
    a <- sp[["intercept"]]
    if (!is.numeric(a) || !length(a) %in% c(1L, nk) || anyNA(a) || any(!is.finite(a)))
      stop(what, ": 'intercept' (the log odds of the hazard when every covariate is zero) must be one finite number or one per interval (", nk, ")", call. = FALSE)
    X <- .sim_discrete_x(sp[["formula"]], data, n, what)
    p <- ncol(X); cf <- sp[["coef"]]
    if (!p) {
      if (!is.null(cf) && length(cf)) stop(what, ": 'coef' was given but there is no 'formula'", call. = FALSE)
      B <- matrix(0, 0L, nk)
    } else {
      ok <- is.numeric(cf) && !anyNA(cf) && all(is.finite(cf)) && (if (is.matrix(cf)) nrow(cf) == p && ncol(cf) == nk else length(cf) == p)
      if (!ok) stop(what, ": 'coef' needs one finite value per covariate column (", paste(colnames(X), collapse = ", "), "), or a ", p, " x ", nk, " matrix with one column per interval", call. = FALSE)
      if (!is.matrix(cf) && !is.null(names(cf))) {
        if (!setequal(names(cf), colnames(X)) || anyDuplicated(names(cf))) stop(what, ": the names of 'coef' must be the covariate columns (", paste(colnames(X), collapse = ", "), ")", call. = FALSE)
        cf <- cf[colnames(X)]
      }
      B <- matrix(as.double(cf), p, nk)
    }
    list(alpha = rep(as.double(a), length.out = nk), B = B, X = X, formula = sp[["formula"]])
  }
  list(breaks = br, nk = nk, y = one(1L), d = one(2L))
}

# arguments of sc_sim_discrete_truth for the design rows Xy (event of interest) and Xd (competing event)
.sim_discrete_targs <- function(q, Xy, Xd, times, tau) {
  X <- cbind(Xy, Xd); p <- ncol(X)
  list(as.integer(nrow(X)), as.integer(q$nk), q$breaks, as.integer(ncol(Xy)), as.integer(p), as.double(if (p) t(X) else 0), c(q$y$alpha, q$d$alpha),
       as.double(if (p) t(rbind(q$y$B, q$d$B)) else 0), length(times), as.double(times), as.double(tau))
}

.sim_surv_discrete <- function(cl, n, causes, lab, data, tau, truth, times, tmax, truth_at, seed, rng, cx, cens_kinds, has_cens) {
  q <- .sim_discrete_parse(causes, lab, data, n)
  nk <- q$nk; last <- q$breaks[nk + 1L]
  tau <- .sx_ew("pmin", tau, last)
  seed <- .resolve_seed(seed, rng)
  X <- cbind(q$y$X, q$d$X); p <- ncol(X)
  o <- .with_seed(seed, .C("SX_sim_discrete", as.integer(n), as.integer(nk), q$breaks, as.integer(ncol(q$y$X)), as.integer(p), as.double(if (p) t(X) else 0), c(q$y$alpha, q$d$alpha),
        as.double(if (p) t(rbind(q$y$B, q$d$B)) else 0), as.double(tau), as.double(if (is.null(seed)) 0 else seed), as.integer(!.seed_core(seed)),
        time = double(n), cause = integer(n), tlat = double(n), clat = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
  .sx_rc(o$rc, "simulation of competing events in discrete time")
  o <- .sim_apply_cx(o, cx)
  d <- data.frame(time = o$time, status = o$cause)
  if (!is.null(data)) d <- cbind(d, data)
  tr <- NULL
  if (truth) {
    if (is.null(times)) times <- if (is.null(tmax)) q$breaks else q$breaks[.sx_cmp("le", q$breaks, tmax)]
    if (!is.numeric(times) || !length(times) || anyNA(times) || any(!is.finite(times)) || any(times < 0) || is.unsorted(times)) stop("'times' must be increasing non-negative numbers", call. = FALSE)
    if (max(times) > last) stop("the discrete model ends at the last value of 'breaks' (", format(last), "): 'times' must not exceed it", call. = FALSE)
    at <- truth_at
    if (is.null(at)) at <- if (is.null(data)) data.frame(row = 1L)[, 0L] else unique(data)
    if (!is.data.frame(at)) stop("'truth_at' must be a data frame of covariate values", call. = FALSE)
    nx <- if (ncol(at) == 0L) 1L else nrow(at)
    if (nx > 50L) stop("'truth_at' is needed: the data have ", nx, " distinct covariate rows (more than 50); name the rows at which the truth is wanted", call. = FALSE)
    atd <- if (ncol(at)) at else data.frame(.r = 1L)
    mat <- function(g, k) {
      m <- .sim_discrete_x(g$formula, atd, nx, paste0("'truth_at', cause '", lab[k], "'"))
      if (ncol(m) != ncol(g$X)) stop("'truth_at' does not give the covariate columns of cause '", lab[k], "' (a factor level may be missing)", call. = FALSE)
      m
    }
    tau_r <- tau
    m <- length(times)
    r <- do.call(".C", c(list("SX_sim_discrete_truth"), .sim_discrete_targs(q, mat(q$y, 1L), mat(q$d, 2L), times, tau_r),
                         list(cif = double(nx * m * 2L), surv = double(nx * m), rmst = double(nx), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")))
    .sx_rc(r$rc, "truth of the simulated data")
    cifa <- aperm(array(r$cif, c(2L, m, nx)), c(3L, 2L, 1L)); dimnames(cifa) <- list(NULL, NULL, lab)
    tr <- list(times = as.double(times), at = at, cif = cifa, survival = t(matrix(r$surv, m, nx)), rmst = r$rmst, tau_rmst = tau_r)
    rows <- .sim_pop_rows(d, at, FALSE)
    if (!is.null(rows)) {
      idx <- .sim_show_times(m)
      tr$population <- list(routine = "SX_sim_discrete_truth", rows = length(rows), K = 2L, times = tr$times[idx],
                            args = .sim_discrete_targs(q, q$y$X[rows, , drop = FALSE], q$d$X[rows, , drop = FALSE], tr$times[idx], tau_r))
    }
  }
  SurvXSim(model_call = cl, data = d, truth = c(tr, list(latent = data.frame(event = o$tlat, censoring = o$clat))),
           settings = list(causes = lab, K = 2L, n = n, censoring = has_cens || !is.null(cx), mechanisms = cens_kinds, tau = tau, seed = seed, rng = rng,
                           baselines = c("discrete logistic", "discrete logistic"), subdistribution = FALSE, plateau = NA_real_, discrete = list(breaks = q$breaks)))
}

# ---- truth of the separable effects -------------------------------------------------------------------------------------------------------------

# the request: list(treatment = , cause = 1). Checked before anything is drawn.
.sim_sep_parse <- function(separable, causes, data, covariates, truth) {
  if (!is.list(separable) || is.null(names(separable)) || length(setdiff(names(separable), c("treatment", "cause"))))
    stop("'separable' must be a list: list(treatment = \"the name of the treatment covariate\", cause = 1)", call. = FALSE)
  tn <- separable$treatment
  if (!is.character(tn) || length(tn) != 1L || is.na(tn) || !nzchar(tn)) stop("'separable$treatment' must be the name of the treatment covariate", call. = FALSE)
  if (!isTRUE(truth)) stop("'separable' asks for a truth: it cannot be combined with truth = FALSE", call. = FALSE)
  if (!is.list(causes) || length(causes) < 2L || !all(vapply(causes, is.list, NA)))
    stop("separable effects need an event of interest and a competing event: give at least two causes", call. = FALSE)
  K <- length(causes)
  lab <- if (is.null(names(causes))) as.character(seq_len(K)) else ifelse(nzchar(names(causes)), names(causes), as.character(seq_len(K)))
  sc <- vapply(causes, function(cz) if (is.null(cz[["scale"]])) "" else as.character(cz[["scale"]])[1L], "")
  if (any(sc %in% c("cif", "cif_conditional", "subdistribution")))
    stop("separable effects change the hazard of one event and keep that of the other; with scale = \"cif\", \"cif_conditional\" or \"subdistribution\" ",
         "the model is not given by the two cause-specific hazards. Use cause-specific hazards or scale = \"discrete\"", call. = FALSE)
  cause <- if (is.null(separable$cause)) 1L else separable$cause
  j <- if (is.character(cause) && length(cause) == 1L) match(cause, lab) else if (is.numeric(cause) && length(cause) == 1L && cause %in% seq_len(K)) as.integer(cause) else NA_integer_
  if (is.na(j)) stop("'separable$cause' must be one of the causes: its number (1 to ", K, ") or its name (", paste(lab, collapse = ", "), ")", call. = FALSE)
  if (any(sc == "discrete") && j != 1L) stop("with scale = \"discrete\" the event of interest is the first cause (the second one precedes it within an interval)", call. = FALSE)
  nm <- if (!is.null(data)) names(data) else names(covariates)
  if (!tn %in% nm) stop("'separable$treatment' = \"", tn, "\" is not a covariate: name a column of 'data' or an element of 'covariates'", call. = FALSE)
  # a covariate that is drawn from the treatment is a consequence of it, and the effects below hold the covariates fixed
  after <- names(covariates)[vapply(covariates, function(cv) inherits(cv, "sx_simcov") && !is.null(cv$formula) && tn %in% all.vars(cv$formula), NA)]
  if (length(after)) stop("covariate(s) ", paste0("'", after, "'", collapse = ", "), " depend on the treatment '", tn, "': the separable effects are defined for covariates measured before treatment", call. = FALSE)
  list(treatment = tn, cause = j)
}

# F_1 under the four combinations (a_Y, a_D), averaged over the covariate rows: the g-formula of Stensrud et al. (2020), eq. (10), in discrete time,
# and P_1(t, a_Y, a_D) = E int_0^t exp{-Lambda_Y(s | a_Y, W) - Lambda_D(s | a_D, W)} dLambda_Y(s | a_Y, W) of Martinussen and Stensrud (2020), sec. 2.4,
# for hazards in continuous time. All causes other than the event of interest form the competing event and receive a_D.
.sim_sep_truth <- function(x, sep, causes) {
  s <- x@settings; tr <- x@truth; d <- x@data; K <- s$K; lab <- s$causes; tn <- sep$treatment; j <- sep$cause
  av <- d[[tn]]
  lev <- if (is.factor(av)) levels(droplevels(av)) else as.character(sort(unique(av)))
  if (length(lev) != 2L) stop("'separable$treatment' = \"", tn, "\" must take exactly two values in the generated data (it takes ", length(lev), ")", call. = FALSE)
  n <- nrow(d)
  causes <- if (is.null(s$target)) causes else s$target$causes
  # at most 20000 covariate rows, equally spaced; 2000 with a time-varying effect, whose cumulative hazard needs a quadrature of its own in every row
  cap <- if (any(vapply(causes, function(cz) !is.null(cz[["tt"]]), NA))) 2000L else 20000L
  rows <- if (n <= cap) seq_len(n) else ((seq_len(cap) - 1L) * as.double(n)) %/% cap + 1L
  N <- length(rows)
  base <- d[rows, , drop = FALSE]
  if (is.character(base[[tn]])) base[[tn]] <- factor(base[[tn]], levels = lev)
  times <- tr$times; m <- length(times)
  arm <- lapply(lev, function(l) .ar_setarm(base, tn, l))
  lz <- if (!is.null(s$frailty)) {
    z <- tr$latent[rows, , drop = FALSE]
    lapply(seq_len(K), function(k) .sx_ew("log", if (s$frailty$shared) z$frailty else z[[paste0("frailty_", lab[k])]]))
  }
  specs_of <- function(a) {
    sp <- lapply(seq_len(K), function(k) .sim_spec(causes[[k]], arm[[a]], N, paste0("cause '", lab[k], "'"), tt_ok = TRUE, anc_ok = TRUE))
    if (!is.null(lz)) sp <- lapply(seq_len(K), function(k) .sim_spec_frailty(sp[[k]], lz[[k]], paste0("cause '", lab[k], "'")))
    sp
  }
  # design rows of the two treatment values; identical rows (discrete covariates) are evaluated once and weighted by their number
  once <- function(M) { key <- if (ncol(M)) do.call(paste, as.data.frame(M)) else rep("", N); u <- !duplicated(key); list(rows = which(u), w = as.double(tabulate(match(key, key[u])))) }
  if (!is.null(s$discrete)) {
    q <- .sim_discrete_parse(causes, lab, base, N)
    Xy <- lapply(arm, function(a) .sim_discrete_x(q$y$formula, a, N, "'separable'")); Xd <- lapply(arm, function(a) .sim_discrete_x(q$d$formula, a, N, "'separable'"))
  } else {
    sp <- list(specs_of(1L), specs_of(2L))
    X <- lapply(sp, function(z) do.call(cbind, lapply(z, .sim_X)))
    pk <- .sim_pack(sp[[1L]], 0L)
    kp <- as.double(if (length(pk$knots)) pk$knots else 0)
    has_tt <- any(vapply(sp[[1L]], function(g) !is.null(g$tt), NA))
    if (has_tt) tv <- lapply(sp, function(z) .sim_tt_pack(lapply(z, function(g) g$tt), N))
  }
  # weighted mean over the rows of the cumulative incidence of cause j of one design (discrete time and time-varying effects)
  mean_cif <- function(r, nr, w) {
    .sx_rc(r$rc, "truth of the separable effects")
    v <- array(r$cif, c(K, m, nr))
    vapply(seq_len(m), function(i) .sx_ew("div", .sx_reduce("sum", .sx_ew("mul", v[j, i, ], w)), N), 0)
  }
  out <- function(nr) list(cif = double(nr * m * K), surv = double(nr * m), rmst = double(nr), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
  if (!is.null(s$discrete)) {
    g <- once(cbind(Xy[[1L]], Xy[[2L]], Xd[[1L]], Xd[[2L]])); nr <- length(g$rows)
    cif <- unlist(lapply(list(c(1L, 1L), c(1L, 2L), c(2L, 1L), c(2L, 2L)), function(a) mean_cif(do.call(".C", c(list("SX_sim_discrete_truth"),
      .sim_discrete_targs(q, Xy[[a[1L]]][g$rows, , drop = FALSE], Xd[[a[2L]]][g$rows, , drop = FALSE], times, s$tau), out(nr))), nr, g$w)))
  } else if (has_tt) {
    g <- once(cbind(X[[1L]], X[[2L]], tv[[1L]]$W, tv[[2L]]$W)); nr <- length(g$rows)
    own <- tv[[1L]]$cause == j - 1L                          # terms of the event of interest follow a_Y, the others a_D
    cif <- unlist(lapply(list(c(1L, 1L), c(1L, 2L), c(2L, 1L), c(2L, 2L)), function(a) {
      xa <- do.call(cbind, lapply(seq_len(K), function(k) .sim_X(sp[[a[if (k == j) 1L else 2L]]][[k]])[g$rows, , drop = FALSE]))
      W <- tv[[1L]]$W; W[, own] <- tv[[a[1L]]]$W[, own]; W[, !own] <- tv[[a[2L]]]$W[, !own]
      mean_cif(do.call(".C", c(list("SX_sim_tt_truth", as.integer(nr), as.integer(K), as.integer(ncol(xa)), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots, kp, as.double(pk$theta),
        as.double(if (ncol(xa)) t(xa) else 0), as.integer(tv[[1L]]$nt), as.integer(tv[[1L]]$cause), as.integer(tv[[1L]]$type), as.double(tv[[1L]]$cut), as.double(tv[[1L]]$coef),
        as.double(t(W[g$rows, , drop = FALSE])), m, as.double(times), 0), out(nr))), nr, g$w)
    }))
  } else {
    g <- once(cbind(X[[1L]], X[[2L]])); nr <- length(g$rows); ld <- ncol(X[[1L]])
    r <- .C("SX_sim_sep_cs", as.integer(nr), as.integer(K), as.integer(ld), pk$dist, pk$aft, pk$p, pk$xoff, pk$nknots, kp, as.double(pk$theta),
            as.double(if (ld) t(X[[1L]][g$rows, , drop = FALSE]) else 0), as.double(if (ld) t(X[[2L]][g$rows, , drop = FALSE]) else 0), g$w, as.integer(j - 1L), m, as.double(times),
            as.double(max(times)), cif = double(4L * m), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "truth of the separable effects")
    cif <- as.double(r$cif)
  }                                                          # row 2 a_Y + a_D, as the estimates of separable_effects()
  tab <- .sep_tables(cif, NULL, "truth", c(0, times), times, 0.95)
  fr <- s$frailty
  identified <- is.null(fr) || (!fr$shared && (is.null(fr$cor) || all(fr$cor[j, -j] == 0)))
  list(treatment = tn, levels = lev, cause = lab[j], rows = N, identified = identified,
       risk = tab$estimates[, c("a_y", "a_d", "time", "risk")], effects = tab$effects[, c("effect", "contrast", "time", "difference", "ratio")])
}

.sim_sep_line <- function(sp) if (!is.null(sp)) c(
  paste0("Separable effects of ", sp$treatment, " (a = 0: ", sp$levels[1L], ", a = 1: ", sp$levels[2L], ") on '", sp$cause, "': truth in truth$separable, averaged over ", sp$rows, " covariate rows"),
  if (!is.null(sp$mcse)) paste0("Separable effects by Monte Carlo (largest standard error of a risk ", format(.sx_signif(sp$mcse, 2L)), "); estimators of separable_effects() that are consistent for this mechanism: ",
                                 if (length(sp$estimators)) paste(sp$estimators, collapse = ", ") else "none (both components act on time-varying covariates; the g-formula with covariate models would be needed)"),
  if (!sp$identified) "Note: the frailty is an unobserved common cause of the events, so these effects are not identified from the covariates: estimates of separable_effects() are biased on these data")

# risks under the four combinations and the three effects of one decomposition, at three times of the truth grid
.sim_sep_table <- function(sp) {
  times <- unique(sp$risk$time)
  tt <- times[.sim_show_times(length(times))]
  out <- data.frame(time = .sx_signif(tt, 3L))
  pick <- function(d, keep, col) d[[col]][keep][match(tt, d$time[keep])]
  for (a in .sep_combo) {
    keep <- paste0(sp$risk$a_y, sp$risk$a_d) == a
    out[[paste0("(", substr(a, 1L, 1L), ",", substr(a, 2L, 2L), ")")]] <- .sx_signif(pick(sp$risk, keep, "risk"), 3L)
  }
  for (e in c(total = "total", direct = "direct (a_D = 0)", indirect = "indirect (a_Y = 1)"))
    out[[switch(e, total = "total", `direct (a_D = 0)` = "direct", "indirect")]] <- .sx_signif(pick(sp$effects, sp$effects$effect == e, "difference"), 3L)
  out
}
