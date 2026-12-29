# Stage SIM3, slice 4: competing events in discrete time with covariates that change over follow-up. The data structure and the temporal order
# within an interval (censoring, competing event, event of interest, covariates) are those of Stensrud et al. (2021), sec. 2 and 6.3; the truth is
# the g-formula (19) of the same article, evaluated by Monte Carlo over covariate histories. Layout only: the design matrices of every interval are
# built here, and every draw, hazard and sum comes from the core.

# one finite number
.tv_num <- function(x, what) if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) stop(what, " must be one finite number", call. = FALSE) else as.double(x)

# the specifications of 'time_covariates', checked against each other and against the names of the baseline covariates
.sim_tv_parse <- function(time_covariates, base_names) {
  if (is.null(time_covariates)) return(list())
  nm <- names(time_covariates)
  if (!is.list(time_covariates) || !length(time_covariates) || is.null(nm) || !all(nzchar(nm)) || anyDuplicated(nm) || !all(vapply(time_covariates, is.list, NA)))
    stop("'time_covariates' must be a named list with one list per covariate, for example list(bp = list(type = \"normal\", intercept = 0, formula = ~ bp_lag + trt, coef = c(0.7, -0.4), sd = 1))", call. = FALSE)
  if (length(nm) > 98L) stop("at most 98 time-varying covariates", call. = FALSE)
  if (length(bad <- intersect(nm, c(base_names, "id", "start", "stop", "status", "k"))) || length(bad <- nm[endsWith(nm, "_lag")]))
    stop("'time_covariates': the name(s) ", paste0("'", bad, "'", collapse = ", "), " are taken (a baseline covariate, a column of the data, 'k' or the ending '_lag' of a previous value)", call. = FALSE)
  out <- lapply(seq_along(nm), function(c) {
    sp <- time_covariates[[c]]; what <- paste0("time-varying covariate '", nm[c], "'")
    known <- c("type", "intercept", "formula", "coef", "sd", "initial", "component")
    if (length(bad <- setdiff(names(sp), known))) stop(what, ": unknown element(s) ", paste0("'", bad, "'", collapse = ", "), "; the elements are ", paste(known, collapse = ", "), call. = FALSE)
    type <- sp[["type"]]
    if (!identical(type, "binary") && !identical(type, "normal")) stop(what, ": 'type' must be \"binary\" or \"normal\"", call. = FALSE)
    model <- function(z, what) {
      sd <- 0
      if (type == "normal") { sd <- .tv_num(z[["sd"]], paste0(what, ": 'sd'")); if (sd < 0) stop(what, ": 'sd' must not be negative", call. = FALSE) }
      else if (!is.null(z[["sd"]])) stop(what, ": 'sd' belongs to type = \"normal\"", call. = FALSE)
      if (!is.null(z[["formula"]]) && (!inherits(z[["formula"]], "formula") || length(z[["formula"]]) != 2L)) stop(what, ": 'formula' must be one-sided", call. = FALSE)
      list(intercept = .tv_num(z[["intercept"]], paste0(what, ": 'intercept'")), formula = z[["formula"]], coef = z[["coef"]], sd = sd)
    }
    ini <- sp[["initial"]]
    if (is.null(ini)) ini <- list(intercept = sp[["intercept"]], sd = sp[["sd"]])
    else {
      if (!is.list(ini) || length(bad <- setdiff(names(ini), c("intercept", "formula", "coef", "sd")))) stop(what, ": 'initial' is a list of intercept, formula, coef and (type \"normal\") sd", call. = FALSE)
      if (type == "normal" && is.null(ini[["sd"]])) ini$sd <- sp[["sd"]]
    }
    comp <- sp[["component"]]
    if (!is.null(comp) && !identical(comp, "Y") && !identical(comp, "D")) stop(what, ": 'component' (the component of the treatment that acts on this covariate) must be \"Y\" or \"D\"", call. = FALSE)
    list(name = nm[c], type = type, comp = comp, step = model(sp, what), initial = model(ini, paste0(what, ", 'initial'")))
  })
  # a formula may use the current value of a covariate listed before it, and the previous value (name_lag) of any
  for (c in seq_along(out)) for (part in c("step", "initial")) {
    v <- all.vars(out[[c]][[part]]$formula)
    if (length(bad <- intersect(v, nm[seq.int(c, length(nm))])))
      stop("time-varying covariate '", nm[c], "': the current value of '", bad[1L], "' is not drawn yet; use ", bad[1L], "_lag (its previous value) or list '", bad[1L], "' before '", nm[c], "'", call. = FALSE)
    if (part == "initial" && length(bad <- v[v %in% paste0(nm, "_lag")])) stop("time-varying covariate '", nm[c], "', 'initial': there is no previous value at time 0 (", bad[1L], ")", call. = FALSE)
  }
  out
}

# censoring in discrete time: list(scale = "discrete", intercept, formula, coef), the first event of every interval (Stensrud et al. 2021, sec. 6.3)
.sim_tv_censoring <- function(censoring) is.list(censoring) && identical(censoring[["scale"]], "discrete")

# one logistic hazard in discrete time: intercept per interval and coefficients (columns x intervals)
.sim_tv_hazard <- function(sp, nk, X, what) {
  a <- sp[["intercept"]]
  if (!is.numeric(a) || !length(a) %in% c(1L, nk) || anyNA(a) || any(!is.finite(a))) stop(what, ": 'intercept' must be one finite number or one per interval (", nk, ")", call. = FALSE)
  p <- ncol(X); cf <- sp[["coef"]]
  if (!p) {
    if (!is.null(cf) && length(cf)) stop(what, ": 'coef' was given but there is no 'formula'", call. = FALSE)
    B <- matrix(0, 0L, nk)
  } else {
    if (!(is.numeric(cf) && !anyNA(cf) && all(is.finite(cf)) && (if (is.matrix(cf)) nrow(cf) == p && ncol(cf) == nk else length(cf) == p)))
      stop(what, ": 'coef' needs one finite value per covariate column (", paste(colnames(X), collapse = ", "), "), or a ", p, " x ", nk, " matrix with one column per interval", call. = FALSE)
    if (!is.matrix(cf) && !is.null(names(cf))) {
      if (!setequal(names(cf), colnames(X)) || anyDuplicated(names(cf))) stop(what, ": the names of 'coef' must be the covariate columns (", paste(colnames(X), collapse = ", "), ")", call. = FALSE)
      cf <- cf[colnames(X)]
    }
    B <- matrix(as.double(cf), p, nk)
  }
  list(alpha = rep(as.double(a), length.out = nk), B = B, formula = sp[["formula"]], p = p)
}

# the values of the covariates in the frame of the formulas: baseline, current and previous values, interval number
.sim_tv_frame <- function(base, cur, lag, k) {
  n <- nrow(base)
  if (length(cur)) base[names(cur)] <- cur
  if (length(lag)) base[paste0(names(lag), "_lag")] <- lag
  base$k <- rep(as.double(k), n)
  base
}

# one measurement of covariate z at the frame (core)
.sim_tv_draw <- function(z, m, frame, seed) {
  n <- nrow(frame)
  x <- .sim_cif_x(m$formula, frame, n, paste0("time-varying covariate '", z$name, "'"), m$coef, "")
  q <- ncol(x$X)
  Z <- as.double(if (q) t(x$X) else 0); g <- as.double(if (q) x$coef else 0)
  s <- as.double(if (is.null(seed)) 0 else seed); ur <- as.integer(!.seed_core(seed))
  r <- .with_seed(seed, if (z$type == "binary") .C(SX_sim_binary_logit, as.integer(n), as.integer(q), Z, m$intercept, g, s, ur, out = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
                        else .C(SX_sim_normal_linear, as.integer(n), as.integer(q), Z, m$intercept, g, m$sd, s, ur, out = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
  .sx_rc(r$rc, "draw of a time-varying covariate")
  r$out
}

# all covariates of one measurement time, in the order of the list. 'frame_of(c)' gives the data frame of the baseline covariates seen by covariate
# c (the treatment set to the component that acts on it); 'initial' selects the model of time 0
.sim_tv_measure <- function(tv, frame_of, lag, k, initial, seed, offset) {
  cur <- list()
  for (c in seq_along(tv)) {
    frame <- .sim_tv_frame(frame_of(c), cur, if (initial) list() else lag, k)
    cur[[tv[[c]]$name]] <- .sim_tv_draw(tv[[c]], if (initial) tv[[c]]$initial else tv[[c]]$step, frame, .seed_plus(seed, offset + 1L + c))
  }
  cur
}

# design matrix of a hazard (or censoring) formula; the columns must be the same in every interval
.sim_tv_design <- function(h, base, cur, lag, k, what) {
  frame <- .sim_tv_frame(base, cur, lag, k)
  X <- .sim_discrete_x(h$formula, frame, nrow(frame), what)
  if (!is.null(h$p) && ncol(X) != h$p) stop(what, ": the formula does not give the same columns in every interval (a factor level may be missing)", call. = FALSE)
  X
}

# hazards and their parameters, with the number of columns read off the first interval
.sim_tv_models <- function(causes, censoring, lab, base, tv, seed) {
  br <- causes[[1L]][["breaks"]]
  if (!is.numeric(br) || length(br) < 2L || length(br) > 1001L || anyNA(br) || any(!is.finite(br)) || br[1L] != 0 || is.unsorted(br, strictly = TRUE))
    stop("cause '", lab[1L], "': 'breaks' (the end points of the intervals) must be increasing numbers that start at 0, at most 1000 intervals", call. = FALSE)
  br <- as.double(br); nk <- length(br) - 1L
  cur <- .sim_tv_measure(tv, function(c) base, list(), 1L, TRUE, seed, 19900L)
  one <- function(sp, what, known) {
    if (length(bad <- setdiff(names(sp), known))) stop(what, ": unknown element(s) ", paste0("'", bad, "'", collapse = ", "), "; the elements are ", paste(known, collapse = ", "), call. = FALSE)
    if (!is.null(sp[["breaks"]]) && !identical(as.double(sp[["breaks"]]), br)) stop(what, ": 'breaks' must be the same for both causes (it may be left out of the second one)", call. = FALSE)
    X <- .sim_tv_design(list(formula = sp[["formula"]]), base, cur, cur, 1L, what)
    .sim_tv_hazard(sp, nk, X, what)
  }
  known <- c("scale", "breaks", "intercept", "formula", "coef")
  list(breaks = br, nk = nk, y = one(causes[[1L]], paste0("cause '", lab[1L], "'"), known), d = one(causes[[2L]], paste0("cause '", lab[2L], "'"), known),
       c = if (.sim_tv_censoring(censoring)) one(censoring, "'censoring'", known[-2L]))
}

# the generator: interval by interval, censoring, competing event, event of interest, then the covariates measured at the end of the interval
.sim_surv_tv <- function(cl, n, causes, lab, data, tv, censoring, tau, truth, times, truth_at, truth_paths, seed, rng, cx, cens_kinds) {
  seed <- .resolve_seed(seed, rng)
  base <- if (is.null(data)) data.frame(row.names = seq_len(n)) else data
  for (v in names(base)) if (is.character(base[[v]])) base[[v]] <- factor(base[[v]])
  q <- .sim_tv_models(causes, censoring, lab, base, tv, seed)
  nk <- q$nk; br <- q$breaks
  tau <- .sx_ew("pmin", tau, br[nk + 1L])
  end <- if (is.null(cx)) rep(tau, n) else .sx_ew("pmin", cx, tau)
  alive <- rep(TRUE, n); cur <- list(); lag <- list(); rows <- vector("list", nk)
  for (j in seq_len(nk)) {
    off <- 20000L + 100L * j
    new <- .sim_tv_measure(tv, function(c) base, cur, j, j == 1L, seed, if (j == 1L) 19900L else off)
    lag <- if (j == 1L) new else cur; cur <- new
    Xy <- .sim_tv_design(q$y, base, cur, lag, j, paste0("cause '", lab[1L], "'")); Xd <- .sim_tv_design(q$d, base, cur, lag, j, paste0("cause '", lab[2L], "'"))
    X <- cbind(Xy, Xd); p <- ncol(X)
    s <- .seed_plus(seed, off)
    ev <- .with_seed(s, .C(SX_sim_discrete, as.integer(n), 1L, c(0, 1), as.integer(q$y$p), as.integer(p), as.double(if (p) t(X) else 0), c(q$y$alpha[j], q$d$alpha[j]),
      as.double(if (p) c(q$y$B[, j], q$d$B[, j]) else 0), 1, as.double(if (is.null(s)) 0 else s), as.integer(!.seed_core(s)),
      time = double(n), cause = integer(n), tlat = double(n), clat = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
    .sx_rc(ev$rc, "simulation of competing events in discrete time")
    cens <- rep(FALSE, n)
    if (!is.null(q$c)) {
      Xc <- .sim_tv_design(q$c, base, cur, lag, j, "'censoring'")
      s <- .seed_plus(seed, off + 1L)
      cb <- .with_seed(s, .C(SX_sim_binary_logit, as.integer(n), as.integer(q$c$p), as.double(if (q$c$p) t(Xc) else 0), q$c$alpha[j], as.double(if (q$c$p) q$c$B[, j] else 0),
        as.double(if (is.null(s)) 0 else s), as.integer(!.seed_core(s)), out = double(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
      .sx_rc(cb$rc, "censoring in discrete time")
      cens <- cb$out == 1
    }
    at <- which(alive)
    if (!length(at)) next
    # censoring by the continuous mechanisms or tau before the end of the interval, then censoring of the interval (placed at its middle), then the events
    early <- .sx_cmp("lt", end[at], br[j + 1L])
    inside <- !early & cens[at]
    status <- ifelse(early | inside, 0L, ev$cause[at])
    stop_t <- rep(br[j + 1L], length(at))
    stop_t[inside] <- .sx_ew("div", .sx_ew("add", br[j], br[j + 1L]), 2)
    stop_t[early] <- end[at][early]
    r <- data.frame(id = at, start = rep(br[j], length(at)), stop = stop_t, status = as.integer(status))
    if (ncol(base)) r <- cbind(r, base[at, , drop = FALSE])
    if (length(tv)) r <- cbind(r, as.data.frame(lapply(cur, function(v) v[at]), check.names = FALSE))
    rows[[j]] <- r
    alive[at] <- !(early | inside | status > 0L | .sx_cmp("le", end[at], br[j + 1L]))
  }
  d <- do.call(rbind, rows)
  d <- d[order(d$id, d$start), , drop = FALSE]
  rownames(d) <- NULL
  # without time-varying covariates the data have one row per subject, as for the other scales
  if (!length(tv)) {
    last <- !duplicated(d$id, fromLast = TRUE)
    d <- cbind(data.frame(time = d$stop[last], status = d$status[last]), if (!is.null(data)) data)
    rownames(d) <- NULL
  }
  tr <- if (truth) .sim_tv_truth(q, tv, lab, base, data, tau, times, truth_at, truth_paths, seed)
  SurvXSim(model_call = cl, data = d, truth = c(tr, list()),
           settings = list(causes = lab, K = 2L, n = n, censoring = !is.null(cx) || !is.null(q$c), mechanisms = c(cens_kinds, if (!is.null(q$c)) "discrete logistic hazard"), tau = tau,
                           seed = seed, rng = rng, baselines = c("discrete logistic", "discrete logistic"), subdistribution = FALSE, plateau = NA_real_, discrete = list(breaks = br),
                           time_covariates = if (length(tv)) vapply(tv, function(z) z$name, ""), truth_paths = if (truth) truth_paths))
}

# the g-formula (19) of Stensrud et al. (2021) by Monte Carlo: covariate histories are drawn from their models, and the hazards of every history are
# accumulated exactly (no event is simulated). base: one row per history; arm: NULL, or list(y = , d = , cov = ) of data frames of the baseline
# covariates with the treatment set to a_Y (hazard of Y), a_D (hazard of D) and the component of every covariate. Returns the means after every interval.
.sim_tv_paths <- function(q, tv, base, arm, seed) {
  N <- nrow(base); nk <- q$nk
  base_y <- if (is.null(arm)) base else arm$y; base_d <- if (is.null(arm)) base else arm$d
  frame_of <- if (is.null(arm)) function(c) base else function(c) arm$cov[[c]]
  S <- rep(1, N); F1 <- rep(0, N); F2 <- rep(0, N); cur <- list(); lag <- list()
  m1 <- double(nk); m2 <- double(nk); ms <- double(nk); se <- double(nk)
  mean_of <- function(x) .sx_ew("div", .sx_reduce("sum", x), N)
  for (j in seq_len(nk)) {
    new <- .sim_tv_measure(tv, frame_of, cur, j, j == 1L, seed, 1000000L + if (j == 1L) 19900L else 20000L + 100L * j)
    lag <- if (j == 1L) new else cur; cur <- new
    X <- cbind(.sim_tv_design(q$y, base_y, cur, lag, j, "truth"), .sim_tv_design(q$d, base_d, cur, lag, j, "truth")); p <- ncol(X)
    r <- .C(SX_sim_discrete_truth, as.integer(N), 1L, c(0, 1), as.integer(q$y$p), as.integer(p), as.double(if (p) t(X) else 0), c(q$y$alpha[j], q$d$alpha[j]),
            as.double(if (p) c(q$y$B[, j], q$d$B[, j]) else 0), 1L, 1, 1, cif = double(2L * N), surv = double(N), rmst = double(N), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "truth of the simulated data")
    F1 <- .sx_ew("add", F1, .sx_ew("mul", S, r$cif[c(TRUE, FALSE)]))
    F2 <- .sx_ew("add", F2, .sx_ew("mul", S, r$cif[c(FALSE, TRUE)]))
    S <- .sx_ew("mul", S, r$surv)
    m1[j] <- mean_of(F1); m2[j] <- mean_of(F2); ms[j] <- mean_of(S)
    # Monte Carlo standard error of the mean of F_1 over the histories
    se[j] <- .sx_ew("sqrt", .sx_ew("div", .sx_ew("pmax", .sx_ew("sub", mean_of(.sx_ew("mul", F1, F1)), .sx_ew("mul", m1[j], m1[j])), 0), N))
  }
  list(F1 = m1, F2 = m2, S = ms, se = se)
}

# value of a step function given at the interval ends: 'v0' before the first end
.sim_tv_at <- function(br, v, v0, times) { idx <- vapply(times, function(t) .sx_reduce("sum", .sx_cmp("le", br[-1L], t)), 0); c(v0, v)[idx + 1] }

.sim_tv_truth <- function(q, tv, lab, base, data, tau, times, truth_at, truth_paths, seed) {
  br <- q$breaks; nk <- q$nk; last <- br[nk + 1L]
  if (is.null(times)) times <- br
  if (!is.numeric(times) || !length(times) || anyNA(times) || any(!is.finite(times)) || any(times < 0) || is.unsorted(times)) stop("'times' must be increasing non-negative numbers", call. = FALSE)
  if (max(times) > last) stop("the discrete model ends at the last value of 'breaks' (", format(last), "): 'times' must not exceed it", call. = FALSE)
  at <- truth_at
  if (is.null(at)) at <- if (is.null(data)) data.frame(row = 1L)[, 0L] else unique(data)
  if (!is.data.frame(at)) stop("'truth_at' must be a data frame of covariate values", call. = FALSE)
  nx <- if (ncol(at) == 0L) 1L else nrow(at)
  if (nx > 50L && is.null(truth_at)) stop("'truth_at' is needed: the data have ", nx, " distinct covariate rows (more than 50); name the rows at which the truth is wanted", call. = FALSE)
  # without time-varying covariates one history per row is exact
  N <- if (length(tv)) max(2000L, truth_paths %/% nx) else 1L
  m <- length(times)
  cif <- array(0, c(nx, m, 2L), dimnames = list(NULL, NULL, lab)); surv <- matrix(0, nx, m); rmst <- double(nx); mcse <- 0
  width <- .sx_ew("pmax", .sx_ew("sub", .sx_ew("pmin", br[-1L], tau), br[-(nk + 1L)]), 0)
  for (i in seq_len(nx)) {
    one <- if (ncol(at)) at[rep(i, N), , drop = FALSE] else data.frame(row.names = seq_len(N))
    for (v in names(one)) if (v %in% names(base) && is.factor(base[[v]])) one[[v]] <- factor(as.character(one[[v]]), levels = levels(base[[v]]))
    if (length(miss <- setdiff(names(base), names(one)))) stop("'truth_at' must give every baseline covariate; missing: ", paste(miss, collapse = ", "), call. = FALSE)
    r <- .sim_tv_paths(q, tv, one, NULL, seed)
    cif[i, , 1L] <- .sim_tv_at(br, r$F1, 0, times); cif[i, , 2L] <- .sim_tv_at(br, r$F2, 0, times); surv[i, ] <- .sim_tv_at(br, r$S, 1, times)
    rmst[i] <- .sx_reduce("sum", .sx_ew("mul", c(1, r$S[-nk]), width))
    if (length(tv)) mcse <- .sx_ew("pmax", mcse, .sx_reduce("max", r$se))
  }
  list(times = as.double(times), at = at, cif = cif, survival = surv, rmst = rmst, tau_rmst = tau, mcse = if (length(tv)) mcse)
}

# truth of the separable effects: the g-formula (19) under the four combinations (a_Y, a_D), with the same random numbers for all four. The hazard
# of the event of interest and the covariates of component "Y" see a_Y, the hazard of the competing event and the covariates of component "D" see a_D.
.sim_sep_tv <- function(x, sep, causes, censoring, time_covariates, data, truth_paths) {
  s <- x@settings; tn <- sep$treatment
  base <- if (!is.null(data)) data else .sim_subjects(x)[, setdiff(names(x@data), c("id", "start", "stop", "status", "time", s$time_covariates)), drop = FALSE]
  for (v in names(base)) if (is.character(base[[v]])) base[[v]] <- factor(base[[v]])
  av <- base[[tn]]
  lev <- if (is.factor(av)) levels(droplevels(av)) else as.character(sort(unique(av)))
  if (length(lev) != 2L) stop("'separable$treatment' = \"", tn, "\" must take exactly two values in the generated data (it takes ", length(lev), ")", call. = FALSE)
  tv <- .sim_tv_parse(time_covariates, names(base))
  nm <- vapply(tv, function(z) z$name, "")
  probe <- base[seq_len(min(nrow(base), 1000L)), , drop = FALSE]
  cur <- .sim_tv_measure(tv, function(c) probe, list(), 1L, TRUE, s$seed, 19900L)
  arms <- lapply(lev, function(l) .sim_tv_frame(.ar_setarm(probe, tn, l), cur, cur, 2L))
  # a covariate depends on the treatment when a column of its model that changes with the treatment has a coefficient other than zero
  uses <- vapply(tv, function(z) {
    if (!tn %in% all.vars(z$step$formula)) return(FALSE)
    x <- lapply(arms, function(f) .sim_cif_x(z$step$formula, f, nrow(f), paste0("time-varying covariate '", z$name, "'"), z$step$coef, ""))
    any(vapply(seq_len(ncol(x[[1L]]$X)), function(i) any(.sx_cmp("ne", x[[1L]]$X[, i], x[[2L]]$X[, i])) && .sx_cmp("ne", x[[1L]]$coef[i], 0), NA))
  }, NA)
  if (any(ini <- vapply(tv, function(z) tn %in% all.vars(z$initial$formula), NA)))
    stop("time-varying covariate '", tv[[which(ini)[1L]]]$name, "': the value at time 0 precedes the treatment and cannot depend on it (Stensrud et al. 2021, sec. 2)", call. = FALSE)
  if (any(bad <- uses & vapply(tv, function(z) is.null(z$comp), NA)))
    stop("time-varying covariate '", tv[[which(bad)[1L]]]$name, "' depends on the treatment: say with component = \"Y\" or \"D\" which component of the treatment acts on it", call. = FALSE)
  comp <- vapply(tv, function(z) if (is.null(z$comp)) "" else z$comp, "")
  # a covariate of component "D" is drawn before those of component "Y" (equation (19)): it may not use their current values
  after_y <- logical(length(tv))
  for (c in seq_along(tv)) {
    prior <- nm %in% all.vars(tv[[c]]$step$formula)
    after_y[c] <- (comp[c] == "Y" && uses[c]) || any(after_y[prior])
    if (comp[c] == "D" && uses[c] && any(after_y[prior]))
      stop("time-varying covariate '", nm[c], "' of component \"D\" uses the current value of a covariate that follows component \"Y\": the g-formula draws the covariates of component \"D\" first (Stensrud et al. 2021, eq. (19)); use the previous value (_lag)", call. = FALSE)
  }
  n <- nrow(base)
  N <- if (length(tv)) max(truth_paths, 2000L) else min(n, 20000L)
  idx <- if (n >= N) ((seq_len(N) - 1L) * as.double(n)) %/% N + 1L else rep_len(seq_len(n), N)
  base <- base[idx, , drop = FALSE]
  seed <- s$seed
  q <- .sim_tv_models(causes, censoring, s$causes, base, tv, seed)
  arm <- lapply(lev, function(l) .ar_setarm(base, tn, l))
  br <- q$breaks; times <- x@truth$times; m <- length(times)
  res <- lapply(list(c(1L, 1L), c(1L, 2L), c(2L, 1L), c(2L, 2L)), function(a)
    .sim_tv_paths(q, tv, base, list(y = arm[[a[1L]]], d = arm[[a[2L]]], cov = lapply(seq_along(tv), function(c) arm[[a[if (comp[c] == "D") 2L else 1L]]])), seed))
  cif <- unlist(lapply(res, function(r) .sim_tv_at(br, r$F1, 0, times)))
  tab <- .sep_tables(cif, NULL, "truth", c(0, times), times, 0.95)
  dy <- any(uses & comp == "Y"); dd <- any(uses & comp == "D")
  list(treatment = tn, levels = lev, cause = s$causes[1L], rows = N, identified = TRUE,
       estimators = if (!length(tv)) c("gformula", "ipw_d", "ipw_y") else c(if (!dd) "ipw_d", if (!dy) "ipw_y"),
       mcse = if (length(tv)) .sx_reduce("max", unlist(lapply(res, function(r) r$se))),
       risk = tab$estimates[, c("a_y", "a_d", "time", "risk")], effects = tab$effects[, c("effect", "contrast", "time", "difference", "ratio")])
}
