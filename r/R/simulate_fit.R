# simulate() for fitted models: new outcomes for the rows of 'newdata' from the curves that predict() of the model gives, drawn by the
# core (survcore/simulate_curves.hpp), so that every option of a fit that predict() honours (strata, offsets, ancillary covariates,
# links) is honoured. Layout only.

.sx_simulate_curves <- function(curve, K, step, grid, nsim, seed, newdata, censoring, tmax, rng) {
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) || nsim < 1 || nsim > 1e6 || nsim != round(nsim)) stop("'nsim' must be one positive whole number (at most 1000000)", call. = FALSE)
  if (is.null(newdata) || !is.data.frame(newdata) || !nrow(newdata))
    stop("simulate() needs 'newdata', the data frame of covariates to draw outcomes for (give the data of the fit for a parametric bootstrap)", call. = FALSE)
  given <- !is.null(seed)
  seed <- .resolve_seed(seed, rng)
  n <- nrow(newdata); m <- length(grid)
  mech <- NULL
  if (!is.null(censoring)) {
    mech <- .sim_cens_parse(censoring)
    if (is.null(mech)) mech <- list(.sim_cens("model", spec = censoring))
  }
  # the curves are asked for once per distinct row of 'newdata'; subjects with the same covariates share them
  key <- do.call(paste, c(lapply(newdata, function(v) if (is.double(v)) sprintf("%.17g", v) else as.character(v)), sep = "
"))
  first <- !duplicated(key)
  idx <- match(key, key[first])
  uniq <- newdata[first, , drop = FALSE]
  Fu <- lapply(seq_len(K), function(k) {
    ub <- split(seq_len(nrow(uniq)), (seq_len(nrow(uniq)) - 1L) %/% 500L)
    do.call(rbind, lapply(ub, function(j) as.matrix(curve(uniq[j, , drop = FALSE], grid, k))))
  })
  if (any(vapply(Fu, anyNA, NA))) stop("predict() of the model gives missing values for some rows of 'newdata' (missing covariates?)", call. = FALSE)
  blocks <- split(seq_len(n), (seq_len(n) - 1L) %/% 500L)
  time <- matrix(0, n, nsim); status <- matrix(0L, n, nsim)
  for (b in seq_along(blocks)) {
    i <- blocks[[b]]; ni <- length(i)
    flat <- double(ni * m * K)
    for (k in seq_len(K)) flat[(seq_len(ni * m) - 1L) * K + k] <- as.double(t(Fu[[k]][idx[i], , drop = FALSE]))
    for (r in seq_len(nsim)) {
      s <- .seed_plus(seed, 40000L + 1000L * (r - 1L) + b)
      d <- .with_seed(s, .C(SX_sim_curves, as.integer(ni), as.integer(m), as.integer(K), as.double(grid), flat, as.integer(step),
                            as.double(s), as.integer(!.seed_core(s)), time = double(ni), cause = integer(ni), rc = integer(1L), NAOK = TRUE, PACKAGE = "SurvX"))
      .sx_rc(d$rc, "simulate()")
      time[i, r] <- d$time; status[i, r] <- d$cause
    }
  }
  one <- function(r) {
    o <- list(time = time[, r], cause = status[, r], clat = rep(Inf, n))
    if (!is.null(mech)) {
      cr <- .sim_cens_times(mech, newdata, n, .seed_plus(seed, 50000L + 1000L * (r - 1L)), tmax)
      if (!is.null(cr$cx)) o <- .sim_apply_cx(o, cr$cx)
      if (.sx_cmp("lt", cr$tau, tmax)) { late <- .sx_cmp("gt", o$time, cr$tau); o$cause[late] <- 0L; o$time <- .sx_ew("pmin", o$time, cr$tau) }
    }
    out <- newdata
    out$time <- o$time; out$status <- o$cause
    out
  }
  sims <- if (nsim == 1L) one(1L) else lapply(seq_len(nsim), one)
  attr(sims, "seed") <- as.integer(seed)
  .sx_record(sims, "simulate", list2env(list(nsim = nsim, seed = seed, tmax = tmax, rng = rng)), character(), given)
}

# the times at which the curves are asked for: the event times of the fit (step curves) or a grid graded towards zero
.sx_simulate_grid <- function(time, status, tmax, step) {
  if (is.null(tmax)) tmax <- .sx_reduce("max", time)
  if (!is.numeric(tmax) || length(tmax) != 1L || !is.finite(tmax) || tmax <= 0) stop("'tmax' must be one positive number", call. = FALSE)
  if (step) {
    g <- sort(unique(time[status > 0L]))
    g <- g[.sx_cmp("le", g, tmax)]
    if (!length(g)) stop("the fit has no event time up to 'tmax'", call. = FALSE)
    if (.sx_cmp("lt", g[length(g)], tmax)) g <- c(g, tmax)
  } else {
    g <- .sx_ew("mul", .sx_ew("pow", .sx_ew("div", as.double(seq_len(1000L)), 1000), 2), tmax)
    g[1000L] <- tmax
  }
  list(grid = g, tmax = tmax)
}

.sx_simulate_single <- function(object, nsim, seed, newdata, censoring, tmax, rng, step) {
  .sx_warn_converged(list(object = object), environment())
  g <- .sx_simulate_grid(object@time, object@status, tmax, step)
  .sx_simulate_curves(function(nd, times, k) { p <- predict(object, newdata = nd, times = times, type = "survival"); matrix(.sx_ew("sub", rep(1, length(p)), as.double(p)), nrow(p)) },
                      1L, step, g$grid, nsim, seed, newdata, censoring, g$tmax, rng)
}

.sx_simulate_multi <- function(object, K, nsim, seed, newdata, censoring, tmax, rng, step) {
  .sx_warn_converged(list(object = object), environment())
  g <- .sx_simulate_grid(object@time, object@status, tmax, step)
  .sx_simulate_curves(function(nd, times, k) as.matrix(predict(object, newdata = nd, times = times, cause = k)),
                      K, step, g$grid, nsim, seed, newdata, censoring, g$tmax, rng)
}

#' New event times from a fitted model
#'
#' \code{simulate()} draws new outcomes for given covariates from the curves that \code{predict()} of a fitted model gives:
#' \code{\link{cox}}, \code{\link{parsurv}}, \code{\link{cure}}, \code{\link{csc}} (Cox or parametric) and \code{\link{directcif}}.
#' The time is found by inversion of the distribution function of the event and, with competing causes, the cause is drawn in
#' proportion to the increments of the cumulative incidences (Beyersmann et al. 2009).
#'
#' \strong{Use it when} a parametric or semiparametric bootstrap, or data like those of a fitted model, are wanted.
#'
#' \strong{Use something else when} the model of the data is to be stated and its truth stored (\code{\link{sim_surv}}).
#'
#' @name simulate_fit
#' @aliases simulate_fit simulate
#' @section Usage:
#' \preformatted{simulate(object, nsim = 1, seed = NULL, newdata = NULL, censoring = NULL,
#'          tmax = NULL, rng = c("R", "core"), ...)}
#' \describe{
#'   \item{\code{object}}{a fitted model of the classes named above.}
#'   \item{\code{nsim}}{the number of data sets.}
#'   \item{\code{seed}, \code{rng}}{see \code{\link{sim_surv}}.}
#'   \item{\code{newdata}}{the covariates (one row per subject to be drawn); required.}
#'   \item{\code{censoring}}{a censoring mechanism as in \code{sim_surv()} (default: none).}
#'   \item{\code{tmax}}{the time up to which the curves are used (default: the largest observed time of the fit); later events are
#'     censored there.}
#' }
#' @return \code{newdata} with the columns \code{time} and \code{status} (0 censored, else the cause), or a list of \code{nsim}
#' such data frames.
#' @section Interpreting the result:
#' For \code{cox} and Cox \code{csc} the times are the event times of the fitted data (the curves are step functions); for the
#' parametric models they are continuous, taken linear on a grid of 1000 times graded towards zero.
#' @section Messages and common problems:
#' \code{simulate() needs 'newdata'}: give the data of the fit for a parametric bootstrap. \code{simulate() is not defined for
#' ...}: \code{fg}, frailty, binomial, pseudo-observation, Kaplan-Meier, Aalen-Johansen, Turnbull and landmark fits do not specify
#' the distribution of the data; the message names the alternative. A weighted \code{directcif()} fit is refused because it describes one
#' cause only.
#' @section Works with:
#' Strata, offsets and ancillary covariates of the fit, as far as \code{predict()} supports them; the result can be refitted by the
#' same function.
#' @section Validation:
#' Not yet compared with another implementation.
#' @references
#' Beyersmann J, Latouche A, Buchholz A, Schumacher M (2009). Simulating competing risks data in survival analysis.
#' \emph{Statistics in Medicine} 28:956-971.
#'
#' All references: \code{sx_references("simulate")}.
#' @seealso \code{\link{sim_surv}}
#' @examples
#' d <- as.data.frame(sim_surv(n = 200, covariates = list(x = sim_normal()),
#'        causes = list(baseline = "weibull", rate = 0.1, shape = 1.3, formula = ~ x, coef = 0.5),
#'        censoring = cens_exponential(0.05), seed = 1))
#' f <- cox(Event(time, status) ~ x, d)
#' b <- simulate(f, newdata = d["x"], censoring = cens_exponential(0.05), seed = 2)
#' head(b)    # new outcomes for the same covariates
NULL

S7::method(simulate, CoxFit) <- function(object, nsim = 1, seed = NULL, newdata = NULL, censoring = NULL, tmax = NULL, rng = c("R", "core"), ...)
  .sx_simulate_single(object, nsim, seed, newdata, censoring, tmax, match.arg(rng), TRUE)
S7::method(simulate, ParSurvFit) <- function(object, nsim = 1, seed = NULL, newdata = NULL, censoring = NULL, tmax = NULL, rng = c("R", "core"), ...)
  .sx_simulate_single(object, nsim, seed, newdata, censoring, tmax, match.arg(rng), FALSE)
S7::method(simulate, CureFit) <- function(object, nsim = 1, seed = NULL, newdata = NULL, censoring = NULL, tmax = NULL, rng = c("R", "core"), ...)
  .sx_simulate_single(object, nsim, seed, newdata, censoring, tmax, match.arg(rng), FALSE)
S7::method(simulate, CSCFit) <- function(object, nsim = 1, seed = NULL, newdata = NULL, censoring = NULL, tmax = NULL, rng = c("R", "core"), ...)
  .sx_simulate_multi(object, object@K, nsim, seed, newdata, censoring, tmax, match.arg(rng), TRUE)
S7::method(simulate, ParCSCFit) <- function(object, nsim = 1, seed = NULL, newdata = NULL, censoring = NULL, tmax = NULL, rng = c("R", "core"), ...)
  .sx_simulate_multi(object, object@K, nsim, seed, newdata, censoring, tmax, match.arg(rng), FALSE)
S7::method(simulate, DirectCIFFit) <- function(object, nsim = 1, seed = NULL, newdata = NULL, censoring = NULL, tmax = NULL, rng = c("R", "core"), ...)
  if (object@estimation == "weighted") stop("simulate() is not defined for a weighted directcif() model: it describes the incidence of one cause only, so the competing events of new data are not specified; use estimation = \"joint\" or csc()", call. = FALSE) else .sx_simulate_multi(object, object@K, nsim, seed, newdata, censoring, tmax, match.arg(rng), FALSE)

.sx_no_simulate <- function(cls, why) {
  force(cls); force(why)
  function(object, nsim = 1, seed = NULL, ...) stop("simulate() is not defined for ", cls, ": ", why, call. = FALSE)
}
S7::method(simulate, FineGrayFit) <- .sx_no_simulate("a Fine-Gray model", "it models the incidence of one cause only, so the competing events of new data are not specified; use csc() or directcif()")
S7::method(simulate, FrailtyFit) <- .sx_no_simulate("a frailty model", "new data need new cluster effects, which predict() does not draw; use sim_surv(frailty = ) with the estimated variance")
S7::method(simulate, BinRegJointFit) <-
  .sx_no_simulate("a joint binomial regression of the incidences", "it models the risks at stated times, not the event times; use csc() or directcif()")
S7::method(simulate, BinRegFit) <- .sx_no_simulate("a binomial regression of the incidence", "it models the risk at stated times, not the event times; use csc() or directcif()")
S7::method(simulate, PseudoGLMFit) <- .sx_no_simulate("a pseudo-observation regression", "it models a mean at stated times, not the event times; use cox(), parsurv(), csc() or directcif()")
S7::method(simulate, KMFit) <- .sx_no_simulate("a Kaplan-Meier estimate", "use sim_surv() with baseline = \"table\" (the times and the cumulative hazard of the estimate)")
S7::method(simulate, AJFit) <- .sx_no_simulate("an Aalen-Johansen estimate", "use csc(Event(time, status) ~ 1, baseline = \"weibull\") and simulate() of that fit")
S7::method(simulate, TurnbullFit) <- .sx_no_simulate("a Turnbull estimate", "the distribution inside its intervals is not identified; use parsurv() with Interval()")
S7::method(simulate, LandmarkSuperCSCFit) <- .sx_no_simulate("a landmark supermodel", "its curves are conditional on survival to a landmark time, so they do not define one distribution of the event time; use csc()")
