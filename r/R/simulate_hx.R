# Hazards that are a non-separable function h(t, x) of time and covariates (docs/SIMULATE_DESIGN.md, section 4). The function is evaluated
# in R for every subject on a stated grid (project rule 1, recorded exception for user functions); the hazard is taken constant in every
# interval at its mean there, and the inversion and the truth are computed by the core (survcore/simulate_curves.hpp).

.sim_hx_is <- function(sp) {
  if (!is.list(sp) || !identical(sp[["baseline"]], "user") || !is.function(sp[["hazard"]])) return(FALSE)
  f <- formals(sp[["hazard"]])
  length(f) >= 2L && names(f)[2L] == "x"
}
.sim_hx_causes <- function(causes) if (is.list(causes) && !is.null(causes[["baseline"]])) list(causes) else causes
.sim_hx_any <- function(causes) is.list(causes) && any(vapply(.sim_hx_causes(causes), .sim_hx_is, NA))

# mean hazards of the rows of x in the intervals of the grid: an array (rows x intervals x causes) laid out cause fastest
.sim_hx_rates <- function(causes, x, grid) {
  K <- length(causes); J <- length(grid); n <- nrow(x)
  a <- c(0, grid[-J])
  out <- double(n * J * K)
  for (k in seq_len(K)) {
    f <- causes[[k]][["hazard"]]
    two <- .sim_hx_is(causes[[k]])
    for (i in seq_len(n)) {
      xi <- x[i, , drop = FALSE]
      h <- .sim_mean_hazard(if (two) function(t) f(t, xi) else f, a, grid, paste0("cause ", k))
      out[((i - 1L) * J + seq_len(J) - 1L) * K + k] <- h
    }
  }
  out
}

.sim_surv_hx <- function(cl, n, causes, data, covariates, cor, censoring, tau, truth, times, tmax, truth_at, seed, rng) {
  causes <- .sim_hx_causes(causes)
  K <- length(causes)
  lab <- if (is.null(names(causes))) as.character(seq_len(K)) else names(causes)
  for (k in seq_len(K)) {
    cz <- causes[[k]]
    if (!is.list(cz) || !identical(cz[["baseline"]], "user") || !is.function(cz[["hazard"]]))
      stop("with a hazard function h(t, x), every cause needs baseline = \"user\" and 'hazard' (a function of t, or of t and x)", call. = FALSE)
    extra <- setdiff(names(cz), c("baseline", "hazard", "grid"))
    if (length(extra)) stop("cause '", lab[k], "': with a hazard function of the covariates only 'baseline', 'hazard' and 'grid' are used; put ", paste(sQuote(extra), collapse = ", "), " into the function", call. = FALSE)
  }
  grid <- sort(unique(unlist(lapply(seq_len(K), function(k) .sim_grid(causes[[k]][["grid"]], paste0("cause '", lab[k], "'"))))))
  # the evaluated arguments, from which sim_describe() writes the description
  spec <- list(hazard_function = TRUE, causes = causes, data = if (!is.null(data)) list(columns = names(data), rows = nrow(data)), covariates = covariates, cor = cor,
               censoring = censoring, tau = tau, truth = truth, times = times, tmax = tmax, truth_at = truth_at)
  last <- grid[length(grid)]
  seed <- .resolve_seed(seed, rng)
  if (!is.null(covariates)) {
    if (!is.null(data)) stop("give 'data' or 'covariates', not both", call. = FALSE)
    if (is.null(n) || !is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n != base::round(n)) stop("'covariates' needs 'n' (one positive whole number)", call. = FALSE)
    data <- .sim_covariates(covariates, cor, as.integer(n), seed, rng)
  } else if (!is.data.frame(data) || !nrow(data)) stop("a hazard function of the covariates needs 'data' or 'covariates'", call. = FALSE)
  if (is.null(n)) n <- nrow(data)
  if (n != nrow(data)) stop("'n' differs from the number of rows of 'data'", call. = FALSE)
  .sim_check_names(data)
  if (truth) truth_at <- .sim_truth_levels(truth_at, data)
  n <- as.integer(n)
  spec$n <- n
  if (!is.numeric(tau) || length(tau) != 1L || is.na(tau) || tau <= 0) stop("'tau' must be one positive number", call. = FALSE)
  if (is.finite(tau) && .sx_cmp("gt", tau, last)) stop("'tau' may not pass the last time of 'grid' (", format(last), "): the hazard function is evaluated on the grid only", call. = FALSE)
  rates <- .sim_hx_rates(causes, data, grid)
  J <- length(grid)
  r <- .with_seed(seed, .C("SX_sim_pwx", n, J, K, as.double(grid), rates, as.double(seed), as.integer(!.seed_core(seed)),
                           time = double(n), cause = integer(n), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
  if (r$rc == -2L) stop("the hazards must be finite and not negative at every grid interval", call. = FALSE)
  .sx_rc(r$rc, "simulation from hazard functions")
  o <- list(time = r$time, cause = r$cause, clat = rep(Inf, n), tlat = ifelse(r$cause > 0L, r$time, Inf))
  tau <- .sx_ew("pmin", tau, last)
  kinds <- NULL; has_cens <- FALSE
  if (!is.null(censoring)) {
    if (.sim_has_informative(censoring)) stop("cens_informative() needs 'frailty', which is not offered with a hazard function h(t, x)", call. = FALSE)
    mech <- .sim_cens_parse(censoring)
    if (is.null(mech)) mech <- list(.sim_cens("model", spec = censoring))
    cr <- .sim_cens_times(mech, data, n, seed, tau)
    tau <- cr$tau; kinds <- cr$kinds; has_cens <- !is.null(cr$cx)
    o <- .sim_apply_cx(o, cr$cx)
  }
  late <- .sx_cmp("gt", o$time, tau)
  o$cause[late] <- 0L
  o$time <- .sx_ew("pmin", o$time, rep(tau, n))
  d <- cbind(data.frame(time = o$time, status = o$cause), data)
  tr <- list(times = NULL, at = NULL, cif = NULL, survival = NULL, rmst = NULL, tau_rmst = NULL)
  if (isTRUE(truth)) {
    at <- truth_at
    if (is.null(at)) {
      at <- if (!is.null(covariates)) .sim_cov_ref(covariates)
      if (is.null(at)) {
        u <- unique(data)
        if (nrow(u) > 50L) stop("'truth_at' is needed: the data have ", nrow(u), " distinct covariate rows (more than 50); name the rows at which the truth is wanted", call. = FALSE)
        at <- u
      }
    }
    if (!is.data.frame(at)) stop("'truth_at' must be a data frame of covariate values", call. = FALSE)
    end <- if (is.finite(tau)) tau else last
    if (is.null(times)) {
      end_t <- if (is.null(tmax)) end else tmax
      times <- .sx_ew("mul", .sx_ew("div", as.double(seq_len(100L)), 100), end_t)
      times[100L] <- end_t
    }
    if (!is.numeric(times) || !length(times) || anyNA(times) || any(times <= 0) || .sx_cmp("gt", max(times), last))
      stop("'times' must be positive and within the grid (up to ", format(last), ")", call. = FALSE)
    times <- sort(as.double(times))
    nx <- nrow(at); m <- length(times)
    t0 <- .C("SX_sim_pwx_truth", nx, J, K, as.double(grid), .sim_hx_rates(causes, at, grid), m, times, as.double(end), cif = double(nx * m * K),
             surv = double(nx * m), rmst = double(nx), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(t0$rc, "truth of the simulated data")
    cifa <- aperm(array(t0$cif, c(K, m, nx)), c(3L, 2L, 1L)); dimnames(cifa) <- list(NULL, NULL, lab)
    tr <- list(times = times, at = at, cif = cifa, survival = t(matrix(t0$surv, m, nx)), rmst = t0$rmst, tau_rmst = end)
  }
  SurvXSim(model_call = cl, data = d, truth = c(tr, list(latent = data.frame(event = o$tlat, censoring = o$clat))),
           settings = list(causes = lab, K = K, n = n, covariates = names(covariates), censoring = has_cens, mechanisms = kinds, tau = tau, seed = seed, rng = rng,
                           baselines = rep("user", K), subdistribution = FALSE, plateau = NA_real_,
                           origin = paste0("hazards that are functions of time and covariates, constant on the ", J, " intervals of a grid up to ", format(last)),
                           grid = grid, spec = c(spec, list(seed = seed, rng = rng, rng_kind = if (rng == "R") RNGkind(),
                                                            versions = c(SurvX = unname(getNamespaceVersion("SurvX")), R = as.character(getRversion()))))))
}
