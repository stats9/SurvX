# Residuals, the test of proportional hazards and plots for choosing a distribution.



# martingale residuals and Schoenfeld means from the C++ core (Efron or Breslow form, as survival)
.cox_resid_c <- function(time, status, X, w, ties, beta, entry, strata, offset = NULL) {
  n <- length(time); p <- ncol(X)
  r <- do.call(.C, c(list(SX_cox_resid), .cox_args(time, status, X, w, entry, strata, offset),
                     list(as.integer(ties == "efron"), as.double(beta), mart = double(n), xbar = double(n * p), rc = integer(1),
                          NAOK = TRUE, PACKAGE = "SurvX")))
  .sx_rc(r$rc, "residuals")
  list(mart = r$mart, xbar = matrix(r$xbar, n, p, byrow = TRUE))
}

.resid_cox_core <- function(time, status, X, beta, vcov, ties, type, w = NULL, baseline = NULL, entry = NULL, strata = NULL, offset = NULL) {
  rc <- .cox_resid_c(time, status, X, w, ties, beta, entry, strata, offset)
  if (type %in% c("martingale", "deviance", "coxsnell")) {
    if (type == "martingale") return(rc$mart)
    return(.sx_hazard_resid(rc$mart, status, paste0(type, "_from_m")))
  }
  if (type %in% c("dfbeta", "dfbetas")) {                     # influence of every row on the coefficients (core: sc_dfbeta)
    U <- .cox_score(beta, time, status, X, w, ties, entry, strata, offset)
    return(.sx_dfbeta(U, vcov, type == "dfbetas"))
  }
  ev <- which(status == 1L)
  ev <- ev[if (is.null(strata)) order(time[ev]) else order(strata[ev], time[ev])]
  sch <- .sx_ew("sub", X[ev, , drop = FALSE], rc$xbar[ev, , drop = FALSE])   # x_i - xbar(t_i), core
  dimnames(sch) <- list(format(time[ev], trim = TRUE), colnames(X))
  if (type == "schoenfeld") return(structure(sch, time = time[ev]))
  nd <- length(ev)
  p <- ncol(sch)
  r <- .C(SX_scaled_schoenfeld, as.integer(nd), as.integer(p), .rm(sch), .rm(vcov), as.double(beta), out = double(nd * p),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "scaled Schoenfeld residuals")
  sc <- .matrix_rm(r$out, nd, p, dimnames(sch))
  structure(sc, time = time[ev])
}

.sx_dfbeta <- function(U, V, scaled = FALSE) {
  n <- nrow(U); p <- ncol(U)
  r <- .C(SX_dfbeta, as.integer(n), as.integer(p), .rm(U), .rm(V), as.integer(scaled), out = double(n * p), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "dfbeta")
  .matrix_rm(r$out, n, p, list(NULL, colnames(U)))
}

.par_resid <- function(m, type) {
  .no_ic(m, "residuals()", "compare the fit with the Turnbull estimate: hazard_plot(fit, type = \"survival\")")
  code <- match(type, c("coxsnell", "martingale", "deviance")) - 1L
  if (is.na(code)) stop("parametric models have martingale, deviance and Cox-Snell residuals", call. = FALSE)
  kn <- m@knots; he <- !is.null(m@entry)
  D <- .par_design(m, NULL)                            # covariates and strata, offset, shape covariates of the fit
  nv <- if (is.null(D$V)) 0L else ncol(D$V)
  r <- .C(SX_par_residuals2, m@dist_code, m@aft, 0L, as.integer(length(kn)), if (length(kn)) as.double(kn) else double(1),
          as.integer(ncol(D$X)), as.integer(nv), if (nv) as.integer(t(D$vuse)) else integer(1), as.double(m@coefficients),
          as.integer(m@n), .rm(D$X), as.integer(!is.null(D$offset)), if (is.null(D$offset)) double(1) else as.double(D$offset),
          if (nv) .rm(D$V) else double(1), as.double(m@time), as.integer(he), if (he) as.double(m@entry) else double(1),
          as.integer(m@status), code, out = double(m@n), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "residuals")
  r$out
}

#' Residuals of hazard models
#'
#' @description
#' Martingale, deviance, Cox-Snell and (scaled) Schoenfeld residuals of Cox models, cause-specific
#' models, parametric models and cure models: \code{residuals(fit, type)}. They are used to check
#' the functional form of covariates, to find poorly fitted subjects, to check the overall fit and
#' the proportional hazards assumption.
#'
#' \strong{Use it when} a fitted hazard model is to be checked: the form of a numeric covariate
#' (martingale), outlying subjects (deviance), the overall fit (Cox-Snell), influential subjects
#' (dfbeta) or the time dependence of an effect (Schoenfeld).
#'
#' \strong{Use something else when} a formal test of proportional hazards is wanted (\code{\link{ph_test}}),
#' the fit of a parametric distribution is to be seen at once (\code{\link{dist_plot}},
#' \code{\link{hazard_plot}}), or the model is a direct model of the cumulative incidence
#' (\code{\link{directcif}}: residuals are not defined; compare \code{predict()} with \code{\link{aj}}).
#' @details
#' With \eqn{\hat H_i} the fitted cumulative hazard of subject \eqn{i} at its time (minus that at
#' entry), the Cox-Snell residual is \eqn{\hat H_i}, the martingale residual
#' \eqn{M_i = d_i - \hat H_i} and the deviance residual
#' \eqn{\mathrm{sign}(M_i)\sqrt{-2\{M_i + d_i \log(d_i - M_i)\}}}. Schoenfeld residuals are defined at
#' every event: the covariate vector minus its risk-weighted mean over the subjects at risk. For Cox
#' models the cumulative hazard and the means take the form of the ties method of the fit: with Efron
#' ties a subject who fails at a tied time contributes the Efron-weighted hazard increments, and the
#' mean is averaged over the Efron terms, exactly as in \pkg{survival} (Therneau and Grambsch 2000,
#' Section 3.3). The martingale residuals of a Cox model then sum to zero. The scaled residuals are \eqn{\hat\beta + D\,V r}, with \eqn{D} the number of events and
#' \eqn{V} the covariance matrix of \eqn{\hat\beta}, as in \pkg{survival}; their smoothed trend
#' against time estimates \eqn{\beta(t)} (Grambsch and Therneau 1994), see \code{\link{ph_test}}.
#' @section Usage:
#' \code{residuals(object, type = c("martingale", "deviance", "coxsnell", "schoenfeld", "scaledsch", "dfbeta", "dfbetas"))}
#' @section Arguments:
#' \describe{
#' \item{\code{object}}{a model fitted by \code{\link{cox}}, \code{\link{csc}} (Cox or parametric
#'   baseline), \code{\link{parsurv}} or \code{\link{cure}}.}
#' \item{\code{type}}{\code{"martingale"} (default), \code{"deviance"}, \code{"coxsnell"},
#'   \code{"schoenfeld"} or \code{"scaledsch"} (Cox models only), \code{"dfbeta"} or \code{"dfbetas"} (\code{cox}, \code{csc} and
#'   \code{fg}; for \code{fg} these are the only types, default \code{"dfbeta"}).}
#' }
#' @section What each residual is for:
#' \describe{
#'   \item{Martingale}{observed minus expected number of events, between \eqn{-\infty} and 1.
#'     Plotted against a numeric covariate that is \emph{not} in the model, a smooth curve shows the
#'     functional form it should have (a straight line: enter it linearly; a threshold or a curve:
#'     categorise, transform or use a spline) (Therneau, Grambsch and Fleming 1990).}
#'   \item{Deviance}{a symmetrised martingale residual; values beyond about \eqn{\pm 2.5} point to
#'     subjects poorly predicted by the model (an early death of a low-risk patient, for example).}
#'   \item{Cox-Snell}{if the model is correct they behave like a censored sample from the unit
#'     exponential distribution: \code{\link{dist_plot}(fit)} plots their cumulative hazard, which
#'     should follow the identity line (Cox and Snell 1968).}
#'   \item{Schoenfeld and scaled Schoenfeld}{one row per event; their trend over time estimates the
#'     time-varying effect \eqn{\beta(t)} and is the basis of \code{\link{ph_test}}.}
#'   \item{dfbeta, dfbetas}{(Cox, cause-specific and Fine-Gray models) one row per subject (per cluster for a Fine-Gray
#'     model with \code{cluster()}): the first-order change of the coefficients when the row is removed, \eqn{U_i V}
#'     with \eqn{U_i} the score residual and \eqn{V} the inverse information (Cain and Lange 1984; Reid and Crepeau 1985;
#'     as \code{survival::residuals.coxph}); \code{"dfbetas"} divides each column by the standard error. For \code{fg()}
#'     the rows come from the core: with delayed entry the exact infinitesimal jackknife of the case weights (the
#'     variance \code{"analytic"} is the cross product of its rows); without entry the Fine-Gray score plus the effect of
#'     the estimated censoring distribution. They include the case weight of the row.}
#' }
#' @section Interpreting the result:
#' Residuals are read in plots, not one by one: a smooth of the martingale residuals against a covariate
#' that bends shows a wrong functional form; deviance residuals beyond about \eqn{\pm 2.5} mark subjects
#' worth checking in the data; a Cox-Snell cumulative hazard far from the identity line shows a poor fit
#' overall; a dfbeta row comparable to the standard error marks a subject that alone moves a coefficient
#' (\code{"dfbetas"} above about 1 in absolute value; a common rule of thumb is \eqn{2/\sqrt{n}}).
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{residuals() are not defined for directcif()}}{a direct model of the cumulative incidence has no
#'     hazard residuals; use \code{predict()}.}
#'   \item{\code{residuals() are not available for models with frailty()}}{use
#'     \code{as.data.frame(fit, what = "frailty")}.}
#'   \item{\code{residuals() is not defined for the result of km()} (and other estimators)}{residuals belong to
#'     regression models.}
#'   \item{\code{type must be one of ...}}{the type is not available for this model (for example
#'     Schoenfeld residuals of a parametric model).}
#' }
#' @section Works with:
#' Models of \code{\link{cox}}, \code{\link{csc}}, \code{\link{fg}} (dfbeta only), \code{\link{parsurv}},
#' \code{\link{cure}} and \code{\link{cifreg_binom}} (dfbeta). The Cox-Snell residuals feed
#' \code{\link{dist_plot}}; the scaled Schoenfeld residuals feed \code{\link{ph_test}}.
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}), martingale, deviance and scaled Schoenfeld residuals of Cox models agree with
#' \code{survival::residuals.coxph} to \eqn{10^{-8}}, with Efron and Breslow ties, strata and
#' weights; Efron martingale residuals sum to zero to \eqn{2 \times 10^{-13}}.
#' @return
#' a vector with one value per subject, or for Schoenfeld residuals a matrix with one row per event in
#'   time order (attribute \code{"time"}); for cause-specific models a list with one element per cause.
#' @references
#' Cox DR, Snell EJ (1968) A general definition of residuals. Journal of the Royal Statistical Society,
#'   Series B 30:248-275.
#'
#' Schoenfeld D (1982) Partial residuals for the proportional hazards regression model. Biometrika
#'   69:239-241.
#'
#' Therneau TM, Grambsch PM, Fleming TR (1990) Martingale-based residuals for survival models.
#'   Biometrika 77:147-160.
#'
#' Grambsch PM, Therneau TM (1994) Proportional hazards tests and diagnostics based on weighted
#'   residuals. Biometrika 81:515-526.
#'
#' All references: \code{sx_references("residuals")}.
#' @seealso
#' \code{\link{ph_test}}, \code{\link{dist_plot}}, \code{\link{cox}}, \code{\link{parsurv}}.
#' @examples
#' set.seed(1)
#' n <- 300
#' d <- data.frame(age = runif(n, 40, 80), x = rbinom(n, 1, 0.5))
#' t <- rexp(n, 0.05 * exp(0.5 * d$x + 0.002 * (d$age - 60)^2)); cens <- runif(n, 0, 20)
#' d$time <- pmin(t, cens); d$status <- as.integer(t <= cens)
#'
#' ## functional form of age: martingale residuals of a model without age
#' f0 <- cox(Event(time, status) ~ x, d)
#' plot(d$age, residuals(f0), xlab = "age", ylab = "martingale residual")
#' lines(stats::lowess(d$age, residuals(f0)), lwd = 2)      # U-shaped: age is not linear
#'
#' ## poorly fitted subjects
#' f1 <- cox(Event(time, status) ~ x + splines::ns(age, 3), d)
#' which(abs(residuals(f1, "deviance")) > 2.5)
#'
#' ## overall fit: Cox-Snell residuals
#' dist_plot(f1)
#' @name residuals.SurvX
NULL

.resid_types <- c("martingale", "deviance", "coxsnell", "schoenfeld", "scaledsch", "dfbeta", "dfbetas")

S7::method(residuals, CoxFit) <- function(object, type = c("martingale", "deviance", "coxsnell", "schoenfeld", "scaledsch", "dfbeta", "dfbetas"), ...) {
  .sx_method_cause(list(...), object, "residuals()")
  .no_tt(object, "residuals()")
  type <- match.arg(type)
  X <- .sx_centred(object@X, object@coefficients)$X
  .resid_cox_core(object@time, object@status, X, object@coefficients, object@vcov_model %||% object@vcov, object@ties, type,
                  object@weights, if (type %in% c("martingale", "deviance", "coxsnell")) .cox_baseline(object, X) else NULL,
                  object@entry, object@strata, object@offset)
}

.csc_baseline <- function(object, k, X = object@X) {
  .cox_baseline_raw(object@models[[k]]$coefficients, object@time, as.integer(object@status == k), X, NULL,
                    object@ties, object@entry, object@strata, .csc_offset(object, k))
}

S7::method(residuals, CSCFit) <- function(object, type = c("martingale", "deviance", "coxsnell", "schoenfeld", "scaledsch", "dfbeta", "dfbetas"), ...) {
  .sx_method_cause(list(...), object, "residuals()")
  type <- match.arg(type)
  X <- .sx_centred(object@X, lapply(object@models, `[[`, "coefficients"))$X
  out <- lapply(seq_len(object@K), function(k) {
    m <- object@models[[k]]
    .resid_cox_core(object@time, as.integer(object@status == k), X, m$coefficients, m$vcov_model %||% m$vcov,
                    object@ties, type, NULL, if (type %in% c("martingale", "deviance", "coxsnell")) .csc_baseline(object, k, X) else NULL,
                    object@entry, object@strata, .csc_offset(object, k))
  })
  names(out) <- paste0("cause", seq_len(object@K))
  out
}

# Fine-Gray: influence of every subject (every cluster with cluster()) on the coefficients, from the core (sc_fg_fit, `infl`).
# Without delayed entry the rows are V (eta_i + psi_i): score residual plus the effect of the estimated censoring distribution;
# with delayed entry they are the exact infinitesimal jackknife of the case weights (ADR-012).
S7::method(residuals, FineGrayFit) <- function(object, type = c("dfbeta", "dfbetas"), ...) {
  .sx_method_cause(list(...), object, "residuals()")
  type <- match.arg(type)
  r <- .fg_fit_core(object@time, object@status, object@X, object@cause, object@entry, object@weights, object@offset, object@strata,
                    object@cens_group, object@cluster, object@entry_weights %||% "zhang", infl = TRUE, cens_z = object@cens_z, trunc_z = object@trunc_z)
  D <- r$infl
  if (type == "dfbetas") {
    se <- .sx_se(r$vcov_model)
    D <- matrix(.sx_ew("div", as.double(D), rep(se, each = nrow(D))), nrow(D), ncol(D), dimnames = dimnames(D))
  }
  if (!is.null(object@cluster)) rownames(D) <- as.character(unique(object@cluster))
  D
}

S7::method(residuals, ParSurvFit) <- function(object, type = c("martingale", "deviance", "coxsnell"), ...) {
  .sx_method_cause(list(...), object, "residuals()")
  .par_resid(object, match.arg(type))
}

S7::method(residuals, ParCSCFit) <- function(object, type = c("martingale", "deviance", "coxsnell"), ...) {
  .sx_method_cause(list(...), object, "residuals()")
  type <- match.arg(type)
  out <- lapply(object@models, function(m) .par_resid(m, type))
  names(out) <- paste0("cause", seq_len(object@K))
  out
}


# score test of proportional hazards and scaled Schoenfeld residuals (C++ core, survcore/phtest.hpp)
.ph_codes <- c(identity = 0L, log = 1L, rank = 2L, km = 3L, km_weighted = 4L)

.ph_core <- function(time, status, X, beta, vcov, transform, w = NULL, entry = NULL, strata = NULL, term_of = NULL, offset = NULL,
                     efron = FALSE) {
  n <- length(time); p <- ncol(X)
  term_of <- term_of %||% seq_len(p)
  tf <- factor(term_of, levels = unique(term_of)); nterm <- nlevels(tf)
  r <- .C(SX_ph_test, as.integer(n), as.integer(p), as.double(time), as.integer(status), .rm(X), as.double(beta), .rm(vcov),
          as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w), as.integer(!is.null(offset)),
          if (is.null(offset)) double(1) else as.double(offset), as.integer(!is.null(entry)),
          if (is.null(entry)) double(1) else as.double(entry), as.integer(!is.null(strata)),
          if (is.null(strata)) integer(1) else as.integer(strata), as.integer(isTRUE(efron)), .ph_codes[[transform]], as.integer(tf) - 1L, as.integer(nterm),
          chi_col = double(p), p_col = double(p), chi_term = double(nterm), df_term = double(nterm), p_term = double(nterm),
          chi_glob = double(1), p_glob = double(1), nd = integer(1), rows = integer(n), ev_time = double(n), g = double(n),
          scaled = double(n * p), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -3L) .ph_untestable("all events are at one time (or no event has another subject at risk), so a change over time cannot be seen")
  if (r$rc == -4L) .ph_untestable("singular information or no events")
  .sx_rc(r$rc, "test of proportional hazards")
  k <- seq_len(r$nd)
  scaled <- .matrix_rm(r$scaled[seq_len(r$nd * p)], r$nd, p, list(NULL, colnames(X)))
  list(r = r, k = k, scaled = scaled, terms = levels(tf))
}

# condition of a cause whose test cannot be computed: ph_test() of a csc() fit goes on with the other causes
.ph_untestable <- function(why)
  stop(structure(class = c("sx_untestable", "error", "condition"),
                 list(message = paste0("the test of proportional hazards cannot be computed (", why, ")"), call = NULL, why = why)))

.zph_core <- function(time, status, X, beta, vcov, transform, w = NULL, entry = NULL, strata = NULL, offset = NULL, efron = FALSE) {
  z <- .ph_core(time, status, X, beta, vcov, transform, w, entry, strata, offset = offset, efron = efron)
  r <- z$r; p <- ncol(X)
  tab <- data.frame(chisq = c(r$chi_col, r$chi_glob), df = c(rep(1L, p), p), p = c(r$p_col, r$p_glob),
                    row.names = c(colnames(X), "GLOBAL"))
  list(table = tab, x = r$g[z$k], y = z$scaled, time = r$ev_time[z$k], transform = transform, beta = beta, vcov = vcov)
}

#' Test and plot of the proportional hazards assumption
#'
#' @description
#' Tests whether the effect of each covariate of a Cox model is constant over time (proportional
#' hazards), for every covariate and globally, and plots the estimated time-varying effect. For a
#' cause-specific Cox model (\code{\link{csc}}) every cause is tested. For a Fine-Gray model
#' (\code{\link{fg}}) it tests proportional subdistribution hazards with the score test of Zhou, Fine and
#' Laird (2013); for a Fine-Gray fit with delayed entry, case weights, strata, clusters, an offset, censoring
#' groups or censoring models the same test is computed on the estimating equation of the fit, with a variance
#' that includes the estimation of the weights (an extension of the published test, validated numerically).
#'
#' \strong{Use it when} a \code{\link{cox}}, Cox-baseline \code{\link{csc}} or \code{\link{fg}} model has
#' been fitted and its hazard ratios (subdistribution hazard ratios for \code{fg}) are to be reported: they
#' are averages over time when the assumption fails. It belongs after every such fit.
#'
#' \strong{Use something else when} the change of an effect over time is to be estimated and modelled,
#' not only tested (\code{\link{time_effects}}); for a Fine-Gray model with \code{frailty()} or a landmark
#' supermodel (\code{\link{landmark}} with \code{model = "fg"}) test the model without the frailty, or the model
#' of one landmark window; for parametric models compare the fitted and nonparametric hazards with
#' \code{\link{hazard_plot}}.
#' @param fit a model fitted by \code{\link{cox}}, by \code{\link{csc}} with a Cox baseline, or by
#'   \code{\link{fg}} (with any of its terms: delayed entry, case weights, \code{strata()}, \code{cluster()},
#'   \code{offset()}, \code{censoring_strata}, \code{censoring} and \code{truncation}; not with
#'   \code{frailty()}).
#' @param transform the function \eqn{g(t)} of time against which a change of the effect is sought:
#'   \code{"km"} (default, one minus the Kaplan-Meier estimate just before \eqn{t}; robust to a few
#'   long times; for \code{fg} the product-limit estimate with the censoring-weighted risk set of the
#'   Fine-Gray model, that is one minus the estimated cumulative incidence; with case weights, censoring and
#'   entry weights it uses the weighted risk set of the fit, all strata together), \code{"rank"} (rank of
#'   \eqn{t} among all observed times, censored included, as in \code{survival::cox.zph}; every subject of
#'   positive weight counts once, whatever its case weight), \code{"identity"} (time itself) or \code{"log"}
#'   (log time; sensitive to early changes).
#' @details
#' For each covariate the test adds a term \eqn{\gamma_j x_j g(t)} to the model and tests
#' \eqn{\gamma = 0} by the score test at the fitted \eqn{\hat\beta}: the score is
#' \eqn{\sum_i g(t_i) r_{ij}} with the Schoenfeld residuals \eqn{r}, and its variance is the efficient
#' information for \eqn{\gamma} given \eqn{\beta}. The global test uses all covariates together. This
#' is the test of Grambsch and Therneau (1994) in its exact score form, as computed by
#' \code{survival::cox.zph} since version 3.0. The risk-set moments follow the ties method of the fit
#' (Efron or Breslow weights), as in \code{cox.zph}, so the results agree with \pkg{survival} also with
#' tied event times.
#'
#' For a Fine-Gray model the extended model has the subdistribution hazard
#' \eqn{\lambda_{10}(t) \exp\{(\beta + g(t) \theta)' Z\}} (Zhou, Fine and Laird 2013, model 2.1, with
#' \eqn{D(t) = g(t)} times the columns tested). The score \eqn{U_\theta = \sum_i g(t_i)\{Z_i - \bar Z(t_i)\}}
#' over the events of interest is evaluated at \eqn{(\hat\beta, \theta = 0)}; its variance
#' \eqn{A = L \Omega L'}, \eqn{L = [-I_{\theta\beta} I_{\beta\beta}^{-1}, I]}, uses the information
#' \eqn{I} of the extended model and the robust middle \eqn{\Omega = \sum_i (\eta_i + \psi_i)(\eta_i +
#' \psi_i)'} of Fine and Gray (1999, sec. 4), which accounts for the estimated censoring distribution;
#' \eqn{U_\theta' A^{-1} U_\theta} is chi-square with as many degrees of freedom as columns tested. Ties are
#' handled as in \code{cmprsk::crr} (Breslow). The program of the authors (\pkg{crrSC},
#' \code{psh.test}) writes the cross term of \eqn{A} as \eqn{-2 I_{\theta\beta} I_{\beta\beta}^{-1}
#' \Omega_{\beta\theta}}, which is not symmetric; the symmetric \eqn{L \Omega L'} is used here. Both give the
#' same 1-df tests; the global test differs (see Validation).
#'
#' \strong{Fine-Gray fits with modifiers (extension, ADR-025).} The published test covers the model of Fine and
#' Gray (1999) without modifiers. For a fit with delayed entry, case weights, \code{strata()}, \code{offset()},
#' \code{cluster()}, \code{censoring_strata}, \code{censoring = ~} or \code{truncation = ~} the same statistic is
#' formed on the estimating equation that the fit solves: \eqn{U_\theta} and \eqn{I} use the weighted risk sets of
#' the fit (per stratum, with its offset), and \eqn{\Omega} is the sum over clusters of the products of the
#' derivatives of the extended score with respect to every case weight, including the estimation of the weights,
#' in the form that \code{fg()} uses for its own standard errors: the Fine and Gray (1999) \eqn{\eta_i + \psi_i}
#' without delayed entry, the exact infinitesimal jackknife with delayed entry (Zhang, Zhang and Fine 2011;
#' Bellach et al. 2020), and the corresponding terms of the Cox models for the censoring and entry times
#' (Scheike, Zhang and Gerds 2008). The variance always includes the estimation of the weights, whatever the
#' \code{variance} of the fit. One \eqn{g} is used for all strata, as in \code{survival::cox.zph}.
#'
#' The plot shows the scaled Schoenfeld residuals against \eqn{g(t)} with a natural spline smooth and
#' its pointwise confidence band. The smooth estimates the time-varying effect \eqn{\beta_j(t)}; a flat
#' line at \eqn{\hat\beta_j} (dashed) supports proportional hazards. For a Fine-Gray model the plot shows the
#' Schoenfeld-type residuals \eqn{Z_i - \bar Z(t_i)} of the events of interest (the residuals of
#' \code{cmprsk::crr}; Fine and Gray 1999, sec. 6; Zhou, Fine and Laird 2013, Figure 3) against \eqn{g(t)}; a
#' smooth that stays flat around zero (dashed) supports proportional subdistribution hazards.
#' @section Plot:
#' \code{plot(x, var = NULL, cause = 1, df = 4, level = 0.95, col = "#0072B2", xlab = NULL,
#' ylab = NULL, main = NULL, cex = 0.85, ...)}, with:
#' \describe{
#' \item{\code{x}}{the result of \code{ph_test()}.}
#' \item{\code{var}}{covariates to plot; default all.}
#' \item{\code{cause}}{the cause to plot for cause-specific models.}
#' \item{\code{df}}{degrees of freedom of the natural spline that smooths the scaled residuals.}
#' \item{\code{level}}{confidence level of the pointwise band of the smooth.}
#' \item{\code{col}}{colour of the smooth.}
#' \item{\code{xlab, ylab, main}}{axis labels and title.}
#' \item{\code{cex}}{character expansion.}
#' \item{\code{...}}{passed to \code{plot.default}.}
#' }
#' @section Interpreting the result:
#' \itemize{
#'   \item A small p-value for a covariate means that its hazard ratio (for \code{fg}: its subdistribution
#'     hazard ratio, the effect on the cumulative incidence) changes over time. The plot
#'     shows how: a rising smooth means the effect grows (the HR moves up), a falling one that it
#'     fades. The global test asks whether any covariate violates the assumption.
#'   \item With large data sets, tiny and clinically irrelevant departures become significant: judge
#'     the size of the change on the plot, not only the p-value.
#'   \item What to do when the assumption fails for a covariate: put it in \code{strata()} if its
#'     effect is not of interest; let its effect change with time with \code{tt()} in
#'     \code{\link{cox}}, or let \code{\link{time_effects}} compare forms of the change and refit the
#'     model with them; or report hazard ratios for separate periods of follow-up. Restricted mean
#'     survival time (\code{\link{rmst}}) needs no proportional hazards.
#' }
#' A sentence for a report: \emph{"The proportional hazards assumption was checked with the
#' Grambsch-Therneau test (global p = 0.41) and plots of scaled Schoenfeld residuals."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{A correct model apart from the time dependence}{a missing covariate or a wrong functional form
#'     (for example a linear term for a U-shaped effect) can look like a time-varying effect; check the
#'     form with \code{residuals(fit, type = "martingale")} against the covariate.}
#'   \item{Choice of \code{transform}}{the test has power against changes that are linear in \eqn{g(t)}; a
#'     change confined to early follow-up is better seen with \code{"log"}.}
#'   \item{Enough events}{with few events per covariate the test has little power: a large p-value is then
#'     no proof of proportional hazards.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{ph_test() takes a model fitted by cox(), csc() with a Cox baseline, or fg()}}{parametric,
#'     direct and cure models are not tested here; see "Use something else when".}
#'   \item{\code{ph_test() needs a model with covariates}}{the model has only an \code{offset()}, no coefficients.
#'     To examine a known linear predictor \code{lp}, fit it as a covariate, \code{~ lp}.}
#'   \item{\code{the test of proportional subdistribution hazards cannot be computed ...}}{the information
#'     of the extended model is singular (for example a covariate constant among the events), there is no event
#'     of the cause, or a censoring model of the fit did not converge when it was re-estimated.}
#'   \item{\code{all events are at one time}}{a change over time cannot be seen; the test stops. In a \code{csc()} fit the cause is
#'     left out with a warning (\code{NA} in the table, "Not tested" in the print) and the other causes are tested.}
#'   \item{\code{the fit did not converge}}{the test is evaluated at the maximum of the likelihood; refit with a larger \code{max_iter}.}
#'   \item{\code{a coefficient of the model is diverging}}{a warning: a covariate separates events from non-events, so its test
#'     has no meaning; see the flags in the print of the fit.}
#'   \item{\code{the Kaplan-Meier estimate falls to 0}}{a warning, with delayed entry: when the only subject at risk has the event the
#'     estimate stays 0, all later event times have one value on the scale \code{"km"} and the test sees no change after that time
#'     (\code{survival::cox.zph} gives the same without a message). Use \code{transform = "rank"}.}
#'   \item{\code{ph_test() is not available for a landmark supermodel}}{test the \code{fg()} model of one
#'     landmark window instead.}
#'   \item{\code{transform = "log" needs positive event times}}{an event at time 0; use \code{"km"} or
#'     \code{"rank"}.}
#'   \item{\code{ph_test() is not available for models with frailty()}}{test the model without
#'     \code{frailty()}.}
#'   \item{\code{ph_test() is not available for a model with time-varying coefficients (tt())}}{the model
#'     already has a time-varying effect; read it with \code{\link{tt_effect}}.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Fits}{\code{\link{cox}} (strata, weights, clusters, entry, offset, Efron or Breslow ties),
#'     \code{\link{csc}} with a Cox baseline, \code{\link{fg}} with every term it accepts except
#'     \code{frailty()}, including delayed entry with \code{"zhang"} or \code{"geskus"} weights and the
#'     censoring and entry models.}
#'   \item{Generics}{\code{print}, \code{plot} (scaled Schoenfeld residuals with the smooth; Schoenfeld-type
#'     residuals for \code{fg}),
#'     \code{as.data.frame}, \code{\link{sx_references}(x)}.}
#'   \item{Next steps}{\code{\link{time_effects}} on the same fit chooses and fits the form of the change.}
#'   \item{Refused, with a message}{the regression generics, \code{predict} and the prediction measures: the
#'     result is a table of tests.}
#' }
#' @section Validation:
#' In the validation suite of the package (\url{https://github.com/stats9/SurvX}, directory
#' \code{validation}), the score statistics agree with \code{survival::cox.zph} for all four
#' transforms, with and without strata, clusters and ties, to \eqn{10^{-8}} (Efron ties:
#' \eqn{10^{-14}}). The test does not depend on the origin or the unit of a covariate (means up to 1e8 standard deviations) or of time. In a Monte Carlo study
#' (1000 replications, \eqn{n} = 200 to 1000) the size at the 5\% level was 4.5 to 5.9\% and identical to
#' that of \code{cox.zph} on the same data; with crossing hazards the power was 100\%.
#' For \code{fg} the 1-df statistics agree with \code{crrSC::psh.test} (computed at the same
#' \eqn{\hat\beta}) to \eqn{10^{-13}} for all four transforms, with and without tied times; the global
#' statistic agrees to \eqn{10^{-12}} with the symmetric covariance built from the matrices of \pkg{crrSC}
#' and differs from \code{psh.test} by up to 0.25\% because of its non-symmetric covariance. In a Monte Carlo study under proportional subdistribution hazards (1000
#' replications, \eqn{n} = 100 and 300) the size of the global test at the 5\% level was 4.0 to 5.2\% for the four
#' transforms; \code{fg()} with \code{ph_test()} was 27 to 4300 times faster than \code{psh.test} (\eqn{n} = 250 to 2000).
#' For \code{fg} fits with delayed entry, case weights, strata, an offset, clusters, censoring groups or censoring and
#' entry models no other implementation exists; the statistic agrees to \eqn{2.4 \times 10^{-10}} (relative) with the one
#' built from the numerical derivative of the extended score in every case weight, with the weights and their Cox models
#' re-estimated (15 combinations with delayed entry or a censoring model); without delayed entry the Fine and Gray (1999)
#' variance it uses is a first-order form, and the two differ by 0.04 to 0.5\%, as for the model without modifiers. In a
#' Monte Carlo study under proportional subdistribution hazards (1000 replications per case, transform \code{"km"}) the size
#' at the 5\% level was 4.2 to 6.8\% at \eqn{n} = 300 (the model without modifiers 4.2 to 6.4\%) and 3.3 to 5.9\% at
#' \eqn{n} = 600 and 1000.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{PHTest} with \code{print}, \code{plot} and \code{as.data.frame}
#' methods. \code{x@table} is a data frame of all tests (cause, term, chi-square, df, p; term
#' \code{GLOBAL} for the global test); \code{x@tests} has one element per cause (one for a Cox model)
#' with the table and the scaled Schoenfeld residuals (for \code{fg}: the Schoenfeld-type residuals) used by
#' the plot. \code{plot(x, var, cause, df, level, interval, reference, points, col, lwd, ...)}: \code{interval = FALSE} omits the limits of the
#' smooth, \code{reference = FALSE} the dashed line of the constant effect, \code{points = FALSE} the residuals; every text
#' (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or
#' \code{NULL} to remove it (\code{main} is the earlier name of \code{title}).
#' @references
#' \emph{Test and residual plot:}
#' Grambsch PM, Therneau TM (1994). Proportional hazards tests and diagnostics based on weighted
#'   residuals. Biometrika 81:515-526.
#' Therneau TM, Grambsch PM (2000). Modeling Survival Data: Extending the Cox Model. Springer,
#'   Chapter 6.
#'
#' \emph{Schoenfeld residuals:}
#' Schoenfeld D (1982). Partial residuals for the proportional hazards regression model.
#'   Biometrika 69:239-241.
#'
#' \emph{Fine-Gray model:}
#' Zhou B, Fine J, Laird G (2013). Goodness-of-fit test for proportional subdistribution hazards
#'   model. Statistics in Medicine 32:3804-3811.
#' Fine JP, Gray RJ (1999). A proportional hazards model for the subdistribution of a competing risk.
#'   Journal of the American Statistical Association 94:496-509.
#'
#' \emph{Variance with delayed entry and censoring models (extension):}
#' Zhang X, Zhang MJ, Fine J (2011). A proportional hazards regression model for the subdistribution with
#'   right censored and left truncated competing risks data. Statistics in Medicine 30:1933-1951.
#' Bellach A, Kosorok MR, Gilbert PB, Fine JP (2020). General regression model for the subdistribution of a
#'   competing risk under left-truncation and right-censoring. Biometrika 107:949-964.
#' Scheike TH, Zhang MJ, Gerds TA (2008). Predicting cumulative incidence probability by direct binomial
#'   regression. Biometrika 95:205-220.
#'
#' All references: \code{sx_references("ph_test")}.
#' @seealso
#' \code{\link{cox}} (\code{strata()}, \code{tt()}), \code{\link{fg}}, \code{\link{time_effects}},
#' \code{\link{residuals.SurvX}}, \code{\link{rmst}}.
#' @examples
#' set.seed(4)
#' n <- 300
#' x <- rbinom(n, 1, 0.5)
#' t <- rweibull(n, ifelse(x == 1, 0.7, 1.5), 3); cens <- runif(n, 0, 6)   # non-proportional hazards
#' d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x = x, z = rnorm(n))
#'
#' pt <- ph_test(cox(Event(time, status) ~ x + z, d))
#' pt                       # x violates proportional hazards, z does not
#' plot(pt, "x")            # the effect of x changes over time
#' as.data.frame(pt)
#'
#' # Fine-Gray model: proportional subdistribution hazards
#' tc <- rexp(n, 0.2)
#' dc <- data.frame(time = pmin(t, tc, cens), x = x, z = d$z,
#'                  status = ifelse(cens < pmin(t, tc), 0L, ifelse(t < tc, 1L, 2L)))
#' pf <- ph_test(fg(Event(time, status) ~ x + z, dc))
#' pf
#' plot(pf, "x")
#' @export
ph_test <- function(fit, transform = c("km", "rank", "identity", "log")) {
  .sx_check_args()
  transform <- match.arg(transform)
  .sx_no_supermodel(fit, "ph_test()", "check proportional hazards in the model fitted to the original data")
  if (S7::S7_inherits(fit, FrailtyFit))
    stop("ph_test() is not available for models with frailty() (there is no standard test of proportional hazards ",
         "given a frailty); check the model without frailty() instead", call. = FALSE)
  if (S7::S7_inherits(fit, CoxFit)) {
    .no_tt(fit, "ph_test()")
    .sx_need_covariates(fit, "ph_test()")
    .ph_converged(fit@converged, fit@flags)
    r <- .zph_core(fit@time, fit@status, fit@X, fit@coefficients, fit@vcov_model %||% fit@vcov, transform, fit@weights,
                   fit@entry, fit@strata, fit@offset, efron = identical(fit@ties, "efron"))
    r$label <- "the event"
    return(.ph_object(list(r), transform))
  }
  if (S7::S7_inherits(fit, CSCFit)) {
    .sx_need_covariates(fit, "ph_test()")
    out <- lapply(seq_len(fit@K), function(k) tryCatch({
      m <- fit@models[[k]]
      if (!isTRUE(m$converged)) .ph_untestable("the model of this cause did not converge")
      .ph_diverging(m$flags, paste0(" of cause ", k))
      r <- .zph_core(fit@time, as.integer(fit@status == k), fit@X, m$coefficients, m$vcov_model %||% m$vcov, transform,
                     NULL, fit@entry, fit@strata, .csc_offset(fit, k), efron = identical(fit@ties, "efron"))
      r$label <- paste("cause", k); r
    }, sx_untestable = function(e) {
      p <- ncol(fit@X)
      list(table = data.frame(chisq = rep(NA_real_, p + 1L), df = c(rep(1L, p), p), p = NA_real_, row.names = c(colnames(fit@X), "GLOBAL")),
           x = numeric(0), y = matrix(numeric(0), 0L, p, dimnames = list(NULL, colnames(fit@X))), time = numeric(0), transform = transform,
           beta = fit@models[[k]]$coefficients, vcov = NULL, label = paste("cause", k), why = e$why)
    }))
    no <- which(vapply(out, function(r) !is.null(r$why), NA))
    if (length(no) == length(out)) stop("ph_test(): no cause can be tested (cause ", no[1L], ": ", out[[no[1L]]]$why, ")", call. = FALSE)
    for (k in no) warning("ph_test(): cause ", k, " cannot be tested: ", out[[k]]$why, call. = FALSE)
    return(.ph_object(out, transform))
  }
  if (S7::S7_inherits(fit, FineGrayFit)) {
    .sx_need_covariates(fit, "ph_test()")
    .psh_check(fit)
    .ph_converged(fit@converged, fit@flags)
    return(.ph_object(list(.psh_core(fit, transform)), transform))
  }
  stop("ph_test() takes a model fitted by cox(), csc() with a Cox baseline, or fg()", call. = FALSE)
}

.ph_converged <- function(ok, flags = 0L) {
  if (!isTRUE(ok)) stop("ph_test(): the fit did not converge, so its residuals cannot be used; see the warnings of the fit", call. = FALSE)
  .ph_diverging(flags)
}
# flag 8 of the core: a coefficient that may be diverging (separation)
.ph_diverging <- function(flags, of = "")
  if (length(flags) && !is.na(flags[1L]) && bitwAnd(as.integer(flags[1L]), 8L) > 0L)
    warning("ph_test(): a coefficient of the model", of, " is diverging (a covariate separates events from non-events), so its test has no ",
            "meaning; see the warnings of the fit", call. = FALSE)

# Fine-Gray models covered by the test: every fg() fit except a landmark supermodel (frailty fits are refused by ph_test());
# with delayed entry, case weights, strata, clusters, offset, censoring groups or censoring models the test is the extension of
# ADR-025 of the test of Zhou, Fine & Laird (2013)
.psh_check <- function(fit) {
  if (S7::S7_inherits(fit, LandmarkSuperFit))
    stop("ph_test() is not available for a landmark supermodel (landmark()): its subdistribution hazards are defined ",
         "per landmark window, not over the whole follow-up; test the model of one window with ph_test(fg(...)) on the data of that window",
         call. = FALSE)
  invisible(TRUE)
}

# score test of proportional subdistribution hazards (Zhou, Fine & Laird 2013; extension to every modifier of fg(), ADR-025;
# C++ core sc_fg_psh_test)
.psh_core <- function(fit, transform) {
  X <- fit@X; p <- ncol(X)
  r <- .psh_compute(fit@time, fit@status, fit@entry, fit@cause, X, fit@weights, fit@offset, fit@strata, fit@cens_group, fit@cens_z,
                    fit@trunc_z, fit@entry_weights, fit@cluster, fit@coefficients, transform, seq_len(p) - 1L, p)
  cz <- fit@cens_z; tz <- fit@trunc_z
  pc <- if (is.null(cz)) 0L else ncol(cz); pt <- if (is.null(tz)) 0L else ncol(tz)
  k <- seq_len(r$nd)
  tab <- data.frame(chisq = c(r$chi_col, r$chi_glob), df = c(rep(1L, p), p), p = c(r$p_col, r$p_glob),
                    row.names = c(colnames(X), "GLOBAL"))
  mods <- c("delayed entry" = !is.null(fit@entry), "case weights" = !is.null(fit@weights), "strata()" = !is.null(fit@strata),
            "cluster()" = !is.null(fit@cluster), "offset()" = !is.null(fit@offset), "censoring_strata" = !is.null(fit@cens_group),
            "a censoring model" = pc > 0L, "an entry model" = pt > 0L)
  list(table = tab, x = r$g[k], y = .matrix_rm(r$resid[seq_len(r$nd * p)], r$nd, p, list(NULL, colnames(X))),
       time = r$ev_time[k], transform = transform, beta = fit@coefficients, vcov = fit@vcov, kind = "fg",
       label = paste0("cause ", fit@cause, " (subdistribution)"), extended = names(mods)[mods])
}

# the call of the C++ core sc_fg_psh_test on the data of a Fine-Gray fit (also used by time_effects() on its resamples);
# `term` gives the 0-based term of every column of X, `nterm` the number of terms; returns the list of .C after the checks
.psh_compute <- function(time, status, entry, cause, X, weights, offset, strata, cens_group, cens_z, trunc_z, entry_weights,
                         cluster, beta, transform, term, nterm) {
  n <- length(time); p <- ncol(X)
  code <- switch(transform, identity = 0L, log = 1L, rank = 2L, km = 3L)
  cz <- cens_z; tz <- trunc_z
  pc <- if (is.null(cz)) 0L else ncol(cz); pt <- if (is.null(tz)) 0L else ncol(tz)
  cl <- if (is.null(cluster)) NULL else match(cluster, unique(cluster)) - 1L
  r <- .C(SX_fg_psh_test, as.integer(n), as.integer(p), as.integer(!is.null(entry)),
          if (is.null(entry)) double(1) else as.double(entry), as.double(time), as.integer(status),
          as.integer(cause), .rm(X), as.integer(!is.null(weights)), if (is.null(weights)) double(1) else as.double(weights),
          as.integer(!is.null(offset)), if (is.null(offset)) double(1) else as.double(offset),
          as.integer(!is.null(strata)), if (is.null(strata)) integer(1) else as.integer(strata),
          as.integer(!is.null(cens_group)), if (is.null(cens_group)) integer(1) else as.integer(cens_group),
          as.integer(pc > 0L), as.integer(pc), if (pc) .rm(cz) else double(1), as.integer(pt), if (pt) .rm(tz) else double(1),
          as.integer(identical(entry_weights, "geskus")), as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl),
          as.integer(if (is.null(cl)) 0L else max(cl) + 1L), 50L, 1e-10, as.double(beta), code,
          as.integer(term), as.integer(nterm),
          chi_col = double(p), p_col = double(p), chi_term = double(p), df_term = double(p), p_term = double(p),
          chi_glob = double(1), p_glob = double(1), nd = integer(1), rows = integer(n), ev_time = double(n), g = double(n),
          resid = double(n * p), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -2L && transform == "log")
    stop("transform = \"log\" needs positive event times; use transform = \"km\" or \"rank\"", call. = FALSE)
  if (r$rc == -3L) stop("the test of proportional subdistribution hazards cannot be computed: all events are at one time, so a change over ",
                        "time cannot be seen", call. = FALSE)
  if (r$rc == -4L) stop("the test of proportional subdistribution hazards cannot be computed (singular information, no events, ",
                        "or a censoring model that did not converge)", call. = FALSE)
  if (r$rc == -8L) stop("the test of proportional subdistribution hazards is not available for a censoring model with delayed entry ",
                        "and strata() or censoring_strata (fg() does not fit this combination either)", call. = FALSE)
  .sx_rc(r$rc, "test of proportional subdistribution hazards")
  r
}

.ph_object <- function(tests, transform) {
  tab <- do.call(rbind, lapply(seq_along(tests), function(k) {
    t <- tests[[k]]$table
    data.frame(cause = if (length(tests) > 1L) k else NA_integer_, term = rownames(t), chisq = t$chisq, df = t$df, p = t$p,
               stringsAsFactors = FALSE)
  }))
  rownames(tab) <- NULL
  if (transform == "km") for (r in tests) {
    w <- .ph_km_zero(r$time, r$x)
    if (!is.null(w)) warning("ph_test()", if (length(tests) > 1L) paste0(", ", r$label), ": ", w, call. = FALSE)
  }
  PHTest(tests = tests, transform = transform, table = tab)
}

# with delayed entry the Kaplan-Meier estimate can be 0 long before the last event (the only subject at risk has the event): every
# later event time then has the same value g = 1 on the scale "km"; the text of the warning, or NULL
.ph_km_zero <- function(time, g) {
  same <- g >= 1 - 1e-12
  if (length(unique(time[same])) < 2L) return(NULL)
  paste0("with delayed entry the Kaplan-Meier estimate falls to 0 at t = ", format(max(time[!same])), ", where the only subject at risk has the event. The ",
         length(unique(time[same])), " later event times have one value on the time scale \"km\", so a change of an effect after that time is not seen; use transform = \"rank\"")
}

S7::method(print, PHTest) <- function(x, ...) {
  fgk <- identical(x@tests[[1L]]$kind, "fg")
  cat(if (fgk) "Test of proportional subdistribution hazards (score test of Zhou, Fine and Laird"
      else "Test of proportional hazards (score test of Grambsch and Therneau", "; time scale: ", x@transform, ")\n", sep = "")
  if (fgk) cat("Fine-Gray model of ", x@tests[[1L]]$label, "\n", sep = "")
  if (fgk && length(x@tests[[1L]]$extended))
    cat("Test extended to ", paste(x@tests[[1L]]$extended, collapse = ", "),
        " (beyond the published test; the variance includes the estimation of the weights)\n", sep = "")
  for (r in x@tests) {
    tab <- r$table
    df <- data.frame(term = rownames(tab), chisq = .num(tab$chisq, 2L), df = tab$df, p = .pval(tab$p), stringsAsFactors = FALSE)
    names(df) <- c("", "chi-square", "df", "p")
    cat("\n", if (length(x@tests) > 1L) paste0("Cause ", sub("cause ", "", r$label), "\n") else "", sep = "")
    cat(.table_lines(df), sep = "\n")
    if (!is.null(r$why)) { cat("Not tested: ", r$why, ".\n", sep = ""); next }
    pv <- tab$p[-nrow(tab)]
    bad <- rownames(tab)[-nrow(tab)][!is.na(pv) & pv < 0.05]
    if (anyNA(pv)) cat("Not tested (no variation of the covariate among the subjects at risk at different event times): ",
                       paste(rownames(tab)[-nrow(tab)][is.na(pv)], collapse = ", "), ".\n", sep = "")
    if (all(is.na(pv))) next
    cat(if (length(bad)) paste0("Reading: the effect of ", paste(bad, collapse = ", "),
                                " changes over time (p < 0.05); proportional ", if (fgk) "subdistribution " else "",
                                "hazards are doubtful for ", if (length(bad) > 1L) "these covariates." else "this covariate.")
        else paste0("Reading: no evidence against proportional ", if (fgk) "subdistribution " else "", "hazards (all p >= 0.05)."),
        "\n")
  }
  cat(if (fgk) "\nplot(x, var) shows the Schoenfeld-type residuals: a flat trend around zero supports proportional subdistribution hazards.\n"
      else "\nplot(x, var) shows the scaled Schoenfeld residuals: a flat trend supports proportional hazards.\n")
  if (any(x@table$p[x@table$term != "GLOBAL"] < 0.05, na.rm = TRUE))
    cat("time_effects(fit) compares forms of the change over time and refits the model with them.\n")
  cat("", .method_lines(.method_keys(x)), sep = "\n")
  invisible(x)
}

# natural spline smoother y ~ ns(x, df) with pointwise limits on a grid of 101 points (C++ core, as
# stats::lm(y ~ splines::ns(x, df))); NULL when the fit is not possible
.ns_smooth <- function(x, y, df, level, ng = 101L) {
  grid <- .sx_seq(min(x), max(x), ng)
  r <- .C(SX_ns_smooth, length(x), as.double(x), as.double(y), as.integer(df), as.integer(ng), as.double(grid), as.double(.zq(level)),
          fit = double(ng), lower = double(ng), upper = double(ng), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -4L) return(NULL)
  .sx_rc(r$rc, "smoother")
  list(x = grid, fit = r$fit, lower = r$lower, upper = r$upper)
}

# the test, the covariates and the degrees of freedom of a figure, checked
.ph_pick <- function(x, cause, what) {
  K <- length(x@tests)
  own <- if (K > 1L) seq_len(K) else c(1L, suppressWarnings(as.integer(sub("^cause ([0-9]+).*$", "\\1", x@tests[[1L]]$label))))
  own <- unique(own[!is.na(own)])
  if (length(cause) != 1L || !cause %in% own)
    stop(what, ": cause must be ", if (K > 1L) paste0("one of the tested causes (", paste(own, collapse = ", "), ")") else
      paste0(max(own), " (the test has one model)"), call. = FALSE)
  r <- x@tests[[if (K > 1L) as.integer(cause) else 1L]]
  if (!is.null(r$why)) stop(what, ": cause ", cause, " was not tested (", r$why, ")", call. = FALSE)
  r
}
.ph_vars <- function(r, var, what) {
  all <- colnames(r$y)
  if (is.null(var)) return(all)
  if (!is.character(var) || !length(var) || anyNA(var) || !all(var %in% all))
    stop(what, ": var must name covariates of the model: ", paste(all, collapse = ", "), call. = FALSE)
  unique(var)
}
.ph_subtitle <- function(r, interval, level) {
  fg <- identical(r$kind, "fg")
  paste0(if (fg) "Schoenfeld-type residuals" else "Scaled Schoenfeld residuals", " against time with a spline smooth",
         if (interval) paste0(" and ", format(100 * level), "% limits"), "; a horizontal smooth supports proportional ", if (fg) "subdistribution ", "hazards")
}
.ph_df <- function(df) {
  if (!is.numeric(df) || length(df) != 1L || !is.finite(df) || df < 1 || df != trunc(df))
    stop("df must be a whole number, 1 or larger (degrees of freedom of the smooth)", call. = FALSE)
  as.integer(df)
}

S7::method(plot, PHTest) <- function(x, var = NULL, cause = 1L, df = 4L, level = 0.95, col = "#0072B2", lwd = 2, interval = TRUE, reference = TRUE,
                                     points = TRUE, title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto,
                                     main = NULL, cex = 0.85, ...) {
  .sx_check_args()
  if (is.null(title) || inherits(title, "sx_auto")) { if (!is.null(main)) title <- main }       # `main` is the earlier name of `title`
  r <- .ph_pick(x, cause, "plot()"); vars <- .ph_vars(r, var, "plot()"); df <- .ph_df(df)
  lb <- .sx_text_set(list(title = NULL, sub = .ph_subtitle(r, interval, level),
                          xlab = paste0("Time (", r$transform, " scale)"), ylab = NULL), title, subtitle, xlab, ylab, caption)
  op <- graphics::par(mfrow = if (length(vars) <= 3L) c(1L, length(vars)) else grDevices::n2mfrow(length(vars)), cex = cex, mar = c(4.5, 4.5, 2.2, 1)); on.exit(graphics::par(op))
  .sx_outer_open(lb)
  for (v in vars) {
    y <- r$y[, v]; xx <- r$x
    ok <- is.finite(xx) & is.finite(y)
    .sx_canvas(list(...), xx[ok], y[ok], pch = 16, cex = 0.5, col = grDevices::adjustcolor("grey30", if (points) 0.5 else 0),
                   xlab = if (is.null(lb$xlab)) "" else lb$xlab,
                   ylab = if (inherits(ylab, "sx_auto")) paste0(if (identical(r$kind, "fg")) "Schoenfeld-type residual for " else "Beta(t) for ", v)
                          else if (is.null(ylab)) "" else ylab,
                   main = if (length(x@tests) > 1L) r$label else "", font.main = 1)
    # natural spline regression of the scaled residuals on g(t), with pointwise limits
    k <- min(as.integer(df), length(unique(xx[ok])) - 1L)
    if (k >= 1L) {
      sm <- .ns_smooth(xx[ok], y[ok], k, level)
      if (!is.null(sm)) {
        if (interval) .band(sm$x, sm$lower, sm$upper, col)
        graphics::lines(sm$x, sm$fit, col = col, lwd = lwd)
      }
    }
    if (reference) graphics::abline(h = if (identical(r$kind, "fg")) 0 else r$beta[[v]], lty = 2, col = "grey40")
  }
  .sx_outer_close(lb)
  invisible(x)
}

# ----------------------------------------------------------------------------------------------
# choosing a distribution
# ----------------------------------------------------------------------------------------------

#' Plots for choosing a distribution and checking a fitted model
#'
#' @description
#' With a formula: the classic linearising plots of the non-parametric (Nelson-Aalen) cumulative
#' hazard, by group; a straight line in a panel indicates the distribution of that panel. With a
#' fitted model: the Cox-Snell residual plot.
#'
#' \strong{Use it when} a distribution for \code{\link{parsurv}} is to be chosen before fitting
#' (formula), or the overall fit of a \code{\link{parsurv}}, \code{\link{cox}} or \code{\link{csc}}
#' model is to be checked afterwards (fitted model). \code{\link{hazard_plot}} compares fitted and
#' non-parametric hazards directly; \code{\link{ph_test}} checks proportional hazards.
#' @param x a formula \code{Event(time, status) ~ 1} or \code{~ group}, or a model fitted by
#'   \code{\link{parsurv}}, \code{\link{cox}} or \code{\link{csc}} (Cox or parametric baseline).
#' @param data a data frame, with a formula only.
#' @param cause the cause for competing risks data (cause-specific hazard) or for a model of \code{\link{csc}}.
#' @param col colours of the groups.
#' @param lty line types of the groups (recycled); when not given, every group has its own.
#' @param lwd line width of the curves.
#' @param legend show the legend of the groups (formula; no effect with a fitted model).
#' @param reference draw the line of identity (fitted model; no effect with a formula).
#' @param title,subtitle,xlab,ylab,caption the texts of the figure: the package text when not given, a string to replace it,
#'   \code{NULL} to remove it (\code{xlab} and \code{ylab} then apply to every panel). \code{caption} is a note under the figure.
#' @param cex character expansion.
#' @param ... passed to \code{plot.default}.
#' @details
#' Panels for a formula, with \eqn{\hat H} the Nelson-Aalen estimate and \eqn{\hat S = e^{-\hat H}}:
#' \describe{
#'   \item{exponential}{\eqn{\hat H(t)} against \eqn{t}: a straight line through the origin.}
#'   \item{Weibull}{\eqn{\log \hat H(t)} against \eqn{\log t}: a straight line (slope = shape;
#'     parallel lines across groups indicate proportional hazards).}
#'   \item{log-normal}{\eqn{\Phi^{-1}(1 - \hat S(t))} against \eqn{\log t}: a straight line.}
#'   \item{log-logistic}{\eqn{\log\{(1 - \hat S)/\hat S\}} against \eqn{\log t}: a straight line
#'     (parallel lines indicate proportional odds).}
#' }
#' For a fitted model, the Nelson-Aalen cumulative hazard of the Cox-Snell residuals (with the event
#' indicators) is plotted against the residuals. If the model fits, the residuals behave like a
#' censored sample from the unit exponential distribution and the curve follows the line of identity. With delayed entry the
#' residual is the cumulative hazard from the entry to the end of follow-up. Case weights of the model enter the residuals through the
#' fit; the Nelson-Aalen estimate itself counts every subject once. Residuals that differ by rounding error only are tied, by the rule
#' for times (\code{timefix} of \code{\link{Event}}).
#'
#' A group with events at fewer than two different times has no curve and is left out with a warning.
#' @section Interpreting the plot:
#' With a formula: look for the panel in which the points lie closest to a straight line; that
#' distribution is a good candidate for \code{\link{parsurv}}. Parallel lines across groups in the
#' Weibull panel indicate proportional hazards; in the log-logistic panel, proportional odds. With a
#' fitted model: Cox-Snell residuals that follow the identity line support the model; a curve that
#' bends away shows lack of fit, usually in the tail first.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' invisibly, the plotted data.
#' @references
#' Klein JP, Moeschberger ML (2003) Survival Analysis: Techniques for Censored and Truncated Data,
#'   2nd ed. Springer, Sections 12.2-12.5.
#'
#' Collett D (2015) Modelling Survival Data in Medical Research, 3rd ed. CRC Press, Chapter 5.
#'
#' Cox DR, Snell EJ (1968) A general definition of residuals. Journal of the Royal Statistical Society,
#'   Series B 30:248-275.
#'
#' All references: \code{sx_references("dist_plot")}.
#' @seealso
#' \code{\link{hazard_plot}}, \code{\link{hazard_np}}, \code{\link{residuals.SurvX}},
#' \code{\link{parsurv}}.
#' @param engine \code{"base"} (default, no dependencies) or \code{"ggplot2"}, which needs \pkg{ggplot2} and returns an
#'   ordinary \code{ggplot} object with the same content and texts.
#' @examples
#' set.seed(5)
#' d <- data.frame(time = rweibull(300, 1.5, 3), status = 1, arm = rep(c("A", "B"), 150))
#' dist_plot(Event(time, status) ~ arm, d)
#' dist_plot(parsurv(Event(time, status) ~ arm, d))
#' @export
dist_plot <- function(x, data = NULL, cause = 1L, col = NULL, lty = NULL, lwd = 1.5, legend = TRUE, reference = TRUE, title = .sx_auto, subtitle = .sx_auto,
                      xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, cex = 0.85, engine = c("base", "ggplot2"), ...) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  engine <- match.arg(engine)
  .sx_no_supermodel(x, "dist_plot()")
  if (!inherits(x, "formula") && !is.null(data)) stop("dist_plot(): data is used with a formula only; a fitted model is checked on the data of its fit", call. = FALSE)
  tx <- list(title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, caption = caption)
  if (engine == "ggplot2") {
    if (inherits(x, "formula")) return(.dist_gg_formula(x, data, cause, col, lty, lwd, legend, tx))
    return(.coxsnell_gg(x, cause, col, lty, lwd, reference, tx))
  }
  if (inherits(x, "formula")) return(.dist_plot_formula(x, data, cause, col, lty, cex, lwd, legend, tx, ...))
  .coxsnell_plot(x, cause, col, lty, cex, lwd, reference, tx, ...)
}

# the Nelson-Aalen estimate H and S = exp(-H) of every group; a group with fewer than two event times has no curve
.dist_curves <- function(formula, data, cause) {
  if (is.null(data)) {
    v <- all.vars(formula); lost <- v[!vapply(v, exists, NA, envir = environment(formula))]
    if (length(lost)) stop("dist_plot(): data is not given and there is no variable '", lost[1L], "'", call. = FALSE)
  }
  f <- .sx_groups(formula, data, what = "dist_plot()", entry_ok = TRUE)
  K <- max(f$status, 0L)
  if (K == 0L) stop("dist_plot(): there are no events in the data", call. = FALSE)
  if (cause > K) stop("dist_plot(): the data have no event of cause ", cause, "; the largest cause is ", K, call. = FALSE)
  groups <- levels(f$group)
  cur <- lapply(stats::setNames(nm = groups), function(g) {
    sel <- f$group == g
    inc <- .na_increments(f$time[sel], f$status[sel], cause, if (is.null(f$entry)) NULL else f$entry[sel])
    if (is.null(inc) || length(inc$time) < 2L) return(NULL)
    data.frame(group = g, time = inc$time, H = .sx_np_curve_inc(inc$d, inc$Y, "na"), S = .sx_np_curve_inc(inc$d, inc$Y, "na_surv"))
  })
  none <- vapply(cur, is.null, NA)
  if (all(none)) stop("dist_plot(): no group has events at two different times, so there is no curve", if (length(groups) > 10L)
    paste0("; the right-hand side of the formula makes ", length(groups), " groups, is it a continuous variable?"), call. = FALSE)
  if (any(none)) warning("dist_plot(): groups with events at fewer than two different times are left out: ", paste(utils::head(groups[none], 10L), collapse = ", "),
                         if (sum(none) > 10L) paste(" and", sum(none) - 10L, "more"), call. = FALSE)
  cur[!none]
}

.dist_plot_formula <- function(formula, data, cause, col, lty, cex, lwd, legend, tx, ...) {
  cur <- .dist_curves(formula, data, cause); groups <- names(cur)
  col <- if (is.null(col)) rep_len(.okabe_ito, length(groups)) else rep_len(col, length(groups))
  lty <- .sx_lty(length(groups), lty)
  panels <- list(
    exponential = list(x = function(d) d$time, y = function(d) d$H, xl = "Time", yl = "Cumulative hazard H(t)"),
    Weibull = list(x = function(d) .sx_ew("log", d$time), y = function(d) .sx_ew("log", d$H), xl = "log time", yl = "log H(t)"),
    "log-normal" = list(x = function(d) .sx_ew("log", d$time), y = function(d) .sx_ew("qnorm_comp", d$S), xl = "log time", yl = "probit(1 - S(t))"),
    "log-logistic" = list(x = function(d) .sx_ew("log", d$time), y = function(d) .sx_ew("logit_comp", d$S), xl = "log time", yl = "logit(1 - S(t))"))
  lb <- .sx_text_set(list(title = NULL, sub = "Nelson-Aalen estimate of the cumulative hazard, transformed so that the chosen distribution is a straight line",
                          xlab = NULL, ylab = NULL), tx$title, tx$subtitle, tx$xlab, tx$ylab, tx$caption)
  leg <- if (isTRUE(legend) && length(groups) > 1L) groups else NULL
  op <- graphics::par(mfrow = c(2L, 2L), cex = cex, mar = c(4.5, 4.5, 2.6, 1)); on.exit(graphics::par(op))
  .sx_outer_open(lb, leg)
  for (nm in names(panels)) {
    pn <- panels[[nm]]
    xs <- unlist(lapply(cur, function(d) if (is.null(d)) NULL else pn$x(d))); ys <- unlist(lapply(cur, function(d) if (is.null(d)) NULL else pn$y(d)))
    ok <- is.finite(xs) & is.finite(ys)
    at0 <- if (nm == "exponential") 0                          # the line of the exponential distribution goes through the origin
    .sx_canvas(list(...), range(at0, xs[ok]), range(at0, ys[ok]), type = "n", xlab = if (inherits(tx$xlab, "sx_auto")) pn$xl else lb$xlab %||% "",
                   ylab = if (inherits(tx$ylab, "sx_auto")) pn$yl else lb$ylab %||% "", main = paste0(nm, ": straight line?"), font.main = 1)
    for (i in seq_along(cur)) if (!is.null(cur[[i]])) {
      xv <- pn$x(cur[[i]]); yv <- pn$y(cur[[i]]); k <- is.finite(xv) & is.finite(yv)
      graphics::lines(xv[k], yv[k], type = "s", col = col[i], lwd = lwd, lty = lty[i])
    }
  }
  .sx_outer_close(lb, leg, 0.8, col = col, lwd = lwd, lty = lty)
  invisible(do.call(rbind, cur))
}

# the Nelson-Aalen estimate of the Cox-Snell residuals with the event indicators of the model; with delayed entry a residual is the
# cumulative hazard from the entry to the end of follow-up, a censored unit exponential time as well
.coxsnell_curve <- function(x, cause) {
  if (!any(vapply(list(ParCSCFit, CSCFit, ParSurvFit, CoxFit), function(k) S7::S7_inherits(x, k), NA)))
    stop("dist_plot() takes a formula or a model fitted by parsurv(), cox() or csc()", call. = FALSE)
  by_cause <- S7::S7_inherits(x, ParCSCFit) || S7::S7_inherits(x, CSCFit)
  if (!by_cause) .sx_method_cause(list(cause = cause), x, "dist_plot()")
  r <- residuals(x, type = "coxsnell"); st <- x@status
  if (by_cause) {
    if (cause > length(r)) stop("dist_plot(): cause must be one of 1 to ", length(r), call. = FALSE)
    r <- r[[cause]]; st <- as.integer(st == cause)
  }
  inc <- .na_increments(.timefix_vec(r), st, 1L)               # residuals that differ by rounding error are tied (ADR-039)
  c(inc, list(H = .sx_np_curve_inc(inc$d, inc$Y, "na")))
}

.coxsnell_plot <- function(x, cause, col, lty, cex, lwd, reference, tx, ...) {
  inc <- .coxsnell_curve(x, cause); H <- inc$H
  col <- if (is.null(col)) .okabe_ito[1L] else col[1L]
  lb <- .sx_text_set(list(title = NULL, sub = "Nelson-Aalen cumulative hazard of the Cox-Snell residuals; close to the line if the model fits",
                          xlab = "Cox-Snell residual", ylab = "Cumulative hazard of the residuals"), tx$title, tx$subtitle, tx$xlab, tx$ylab, tx$caption)
  op <- graphics::par(cex = cex); on.exit(graphics::par(op))
  .sx_base_margins(lb)
  lim <- c(0, max(c(inc$time, H)))
  .sx_canvas(list(...), inc$time, H, type = "s", col = col, lwd = lwd, lty = .sx_lty(1L, lty), xlim = lim, ylim = lim,
                 xlab = if (is.null(lb$xlab)) "" else lb$xlab, ylab = if (is.null(lb$ylab)) "" else lb$ylab)
  if (reference) graphics::abline(0, 1, lty = 2, col = "grey40")
  .sx_decorate(lb)
  invisible(data.frame(residual = inc$time, cumhaz = H))
}
