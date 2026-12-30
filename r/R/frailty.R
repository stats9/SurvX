#' Shared gamma frailty models for clustered survival data
#'
#' @description
#' When subjects come in clusters (patients in hospitals, children in families, teeth in mouths,
#' recurrent events of one person, twins), members of a cluster share unmeasured factors and their
#' event times are correlated. A shared frailty model gives every cluster an unobserved factor
#' \eqn{z_c} that multiplies the hazards of all its members,
#' \deqn{h_{j}(t \mid z_c) = z_c\, h_0(t) \exp(x_j'\beta),}
#' with \eqn{z_c} gamma-distributed with mean 1 and variance \eqn{\theta}. Write
#' \code{+ frailty(id)} in the formula of \code{\link{cox}} (semi-parametric, Breslow baseline) or of
#' \code{\link{parsurv}} (any parametric family), or of \code{\link{fg}} (the subdistribution hazard of a
#' cause with competing risks: the weighted risk set of Fine and Gray with a random effect, as in Katsahian et al. 2006,
#' here with a gamma frailty); this page describes all three.
#'
#' \strong{Use it when} you want covariate effects within clusters and a measure of how much clusters
#' differ (\eqn{\theta}), or predictions for a new or for an observed cluster.
#'
#' \strong{Use something else when} you only need population-average effects with valid standard errors:
#' \code{cox(... + cluster(id))} or \code{fg(... + cluster(id))} (robust variance) answer that question without a model for
#' the dependence, and they also accept delayed entry, which a frailty model does not (and case weights, which
#' \code{cox()} with a frailty does not).
#'
#' @section Usage:
#' \preformatted{
#' cox(Event(time, status) ~ x + frailty(id), data)
#' parsurv(Event(time, status) ~ x + frailty(id), data, baseline = "weibull")
#' fg(Event(time, status) ~ x + frailty(id), data, cause = 1)
#' }
#'
#' @details
#' \strong{Likelihood.} The frailties are integrated out: cluster \eqn{c} with \eqn{D_c} events
#' and \eqn{\Lambda_c = \sum_j H_0(t_j) e^{x_j'\beta}} contributes
#' \deqn{\prod_j h_j(t_j)^{d_j} \prod_{m=0}^{D_c - 1}(1 + m\theta)\,(1 + \theta\Lambda_c)^{-(1/\theta + D_c)}}
#' (Clayton 1978; Klein 1992). With a parametric baseline the marginal likelihood is maximised by
#' Newton-Raphson with exact first and second derivatives. With the Breslow baseline, the baseline
#' hazard is profiled out by the EM fixed point of Nielsen et al. (1992) and Klein (1992), and the
#' profile likelihood in \eqn{(\beta, \log\theta)} is maximised by Newton-Raphson; its curvature
#' gives standard errors of \eqn{\beta} that account for the estimation of \eqn{\theta} (Murphy and
#' van der Vaart 2000). Ties are handled as in Breslow's method. \code{frailtyEM::emfrail}
#' maximises the same likelihood; the penalized likelihood of
#' \code{survival::coxph(... + frailty(id, distribution = "gamma"))} gives close but not identical
#' values.
#'
#' \strong{Reading the results.} Hazard ratios are conditional on the frailty: they compare
#' subjects of the same cluster (or of clusters with equal frailty). The population-average
#' (marginal) hazard ratio is closer to 1 and changes over time. \eqn{\theta} is printed with its
#' confidence interval, the likelihood ratio test of \eqn{\theta = 0} (with the half chi-square
#' distribution of a parameter on the boundary; Self and Liang 1987), Kendall's \eqn{\tau =
#' \theta/(\theta + 2)} between the event times of two members of a cluster, and the ratio of the
#' hazards of a cluster at the 75th and at the 25th percentile of the frailty distribution.
#'
#' \strong{Frailties of the clusters.} Given the data, \eqn{z_c} has a gamma distribution with
#' shape \eqn{1/\theta + D_c} and rate \eqn{1/\theta + \Lambda_c}; its mean is the empirical Bayes
#' estimate, shown with a 95\% posterior interval by \code{as.data.frame(fit, what = "frailty")} and
#' \code{plot(fit)}.
#'
#' \strong{Prediction.} \code{predict(fit, newdata, times, frailty = )}: \code{"marginal"} (a new
#' cluster, frailty integrated out: \eqn{(1 + \theta H)^{-1/\theta}}), \code{"conditional"}
#' (frailty 1, the average cluster: \eqn{e^{-H}}) or \code{"cluster"} (an observed cluster, given
#' its data: \eqn{\{r_c/(r_c + H)\}^{s_c}}, with the cluster in a column of \code{newdata} named as
#' in the formula). \code{type = "survival"} or \code{"cumhaz"}.
#'
#' With \code{fg()} the data are expanded to the weighted Fine-Gray rows (the pooled Kaplan-Meier estimate of the censoring
#' distribution gives the weights, which are treated as known) and the same marginal likelihood is maximised over the rows;
#' \code{predict()} then returns the cumulative incidence of the cause (\code{type = "cif"}, the default for such fits), and
#' the ratios are subdistribution hazard ratios. \code{offset()}, \code{strata()}, case weights, censoring
#' groups and covariate-dependent censoring models are available there as in \code{fg()} without frailty.
#'
#' With \code{parsurv()} the frailty model takes case weights (\code{weights}), \code{offset()}, \code{strata()} (an intercept
#' and shape parameters of its own for every stratum, one frailty distribution) and covariates of the shape parameters
#' (\code{anc}), in every combination, with the parameters of \code{parsurv()} without frailty. With weights, a row of weight
#' \eqn{w} adds \eqn{w H} to \eqn{\Lambda_c} and \eqn{w d} to \eqn{D_c}, so that whole-number weights give the fit of
#' replicated rows (an extension of the likelihood of Klein 1992, validated against replicated rows and an independent
#' implementation of the weighted likelihood); the posterior frailties use the weighted events, and the column
#' \code{events} of \code{as.data.frame(fit, what = "frailty")} is the weighted number of events of every cluster (the
#' column \code{n} counts its rows). \code{predict()}
#' needs the variables of the offset, the strata and \code{anc} in \code{newdata}.
#'
#' With \code{strata()} in the formula (\code{cox()} and \code{fg()}) every stratum has its own Breslow baseline hazard and all strata
#' share one frailty distribution (an extension of the single-baseline EM fixed point, validated against
#' \code{frailtyEM::emfrail}); \code{predict()} then needs the strata variables in \code{newdata}. With strata the model standard error of a coefficient was 0.8 of the empirical standard deviation in a simulation with 60 clusters of 6 and 0.98 with 240 clusters
#' (the coverage of its interval was 0.97 with 240). Delayed entry with a frailty is refused: simulations with a known truth (60 to 400 clusters of 6) gave
#' a coefficient 0.03 to 0.05 too small and a frailty variance between 0.05 too small and 0.13 too large that did not approach the truth when the
#' number of clusters grew, with an interval covering 0.86 at 400 clusters; the estimator is that of \code{frailtyEM::emfrail} (equal to 1e-7) and the cause
#' was not isolated. Use \code{fg()} without \code{frailty()} and with \code{cluster()} for delayed entry. Not available with frailty: delayed entry, weights in \code{cox()},
#' \code{cluster()}, \code{robust = TRUE}, \code{tt()} and interval-censored data.
#' @section Interpreting the result:
#' \itemize{
#'   \item The printed hazard ratio (or subdistribution hazard ratio with \code{fg()}) compares two subjects \emph{of the same
#'     cluster}; it is larger in absolute value than the population-average ratio of \code{cox(... + cluster(id))}.
#'   \item \eqn{\theta} measures how much the clusters differ: \eqn{\theta = 0.5} means that the hazards of clusters at the
#'     75th and 25th percentiles of the frailty differ by the printed factor; Kendall's \eqn{\tau} is the rank correlation of
#'     the event times of two members of a cluster.
#'   \item The likelihood ratio test of \eqn{\theta = 0} uses the half chi-square distribution (Self and Liang 1987); a small
#'     p-value means real heterogeneity between clusters.
#'   \item \code{as.data.frame(fit, what = "frailty")} lists the estimated frailty of every cluster (above 1: a cluster with a
#'     higher risk than predicted by its covariates), with posterior intervals; small clusters are shrunk towards 1.
#' }
#' A sentence for a report: \emph{"Within hospitals, treatment reduced the hazard of death (HR 0.62, 95\% CI 0.48 to 0.80);
#' the frailty variance was 0.35 (likelihood ratio test p < 0.001), so hospitals differed markedly in baseline risk."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Gamma distribution of the frailty}{the frailty acts multiplicatively and is gamma; other distributions give
#'     similar coefficients but other \eqn{\theta}. Compare with the robust variance of \code{cluster(id)}.}
#'   \item{Proportional hazards given the frailty}{check the model without \code{frailty()} with \code{\link{ph_test}} (no
#'     standard test exists given a frailty).}
#'   \item{Frailty independent of the covariates and of the cluster size}{as in every random-effects model.}
#'   \item{Enough clusters}{with few clusters (below about 50) \eqn{\theta} is poorly estimated and with strata the model
#'     standard errors were too small in simulation (ratio 0.8 at 60 clusters of 6, 0.98 at 240).}
#' }
#' @section Messages:
#' \describe{
#'   \item{\code{the frailty variance is at the boundary (0)}}{the data show no heterogeneity
#'     between clusters; the fit is then the model without frailty.}
#'   \item{\code{frailty() cannot be combined with delayed entry}, \code{frailty() cannot be combined with weights}}{see the
#'     reasons in Details; use \code{cluster(id)} with the robust variance.}
#'   \item{\code{frailty(): at least two clusters are needed}, \code{frailty(): missing cluster identifiers}}{check the
#'     cluster variable.}
#'   \item{\code{frailty() cannot be combined with robust = TRUE in parsurv()}}{the frailty is itself the model of the
#'     dependence; use \code{cluster(id)} without \code{frailty()} for a robust variance.}
#'   \item{\code{frailty() needs a 0/1 status}}{in \code{cox()} and \code{parsurv()}; with competing risks use \code{fg()}.}
#'   \item{\code{unknown cluster(s) in newdata}}{\code{predict(frailty = "cluster")} needs clusters of the fit.}
#'   \item{\code{residuals() are not available for models with frailty()}}{use \code{as.data.frame(fit, what = "frailty")}
#'     or the residuals of the model without frailty.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{logLik} (marginal),
#'     \code{AIC}, \code{BIC}, \code{nobs}, \code{predict} (\code{frailty = "marginal"}, \code{"conditional"}, \code{"cluster"}),
#'     \code{\link{estimates}}, \code{as.data.frame}, \code{plot}, \code{formula}, \code{model.matrix}.}
#'   \item{Absolute risks and causal contrasts}{\code{\link{adjusted_risk}}.}
#'   \item{Prediction performance}{\code{\link{assess}}, \code{\link{cindex}}.}
#'   \item{Sources}{\code{\link{sx_references}(fit)}.}
#'   \item{Refused, with a message}{\code{residuals}, \code{\link{ph_test}}, \code{\link{time_effects}} and
#'     \code{\link{cif_data}} (the curve of a subject depends on the frailty of its cluster; use
#'     \code{predict(fit, newdata, times, frailty = "marginal")}).}
#' }
#' @section Validation:
#' \code{cox()} and \code{fg()} with \code{frailty()}, with and without strata, agree with \code{frailtyEM::emfrail} (same
#' marginal likelihood, tolerances tightened) to \eqn{4 \times 10^{-7}} in the coefficients and \eqn{\theta}; at \eqn{\theta =
#' 0} \code{fg()} with frailty equals \code{survival::finegray} + \code{coxph} (\eqn{3 \times 10^{-15}}). \code{coxph(...
#' frailty())} maximises a penalised partial likelihood and differs by about \eqn{10^{-4}}. Monte Carlo with known truth
#' (800 replications, 40 and 100 clusters): SE/SD 0.96 to 1.00, coverage 0.939 to 0.953. SurvX was at least 250 times faster than \code{emfrail} in every design. \code{parsurv()} with
#' \code{frailty()} (Weibull, 100 to 1600 clusters of 5) agrees with \code{parfm::parfm} to \eqn{7 \times 10^{-5}} in the
#' parameters, with a log-likelihood equal or higher (by up to \eqn{6 \times 10^{-7}}), and is more than 1000 times faster;
#' with weights, \code{offset()}, \code{strata()} and \code{anc} (which \code{parfm} does not fit) whole-number weights equal
#' replicated rows to \eqn{10^{-9}}, an offset equals a fixed coefficient to \eqn{10^{-8}}, and the log-likelihood equals an
#' independent implementation to \eqn{10^{-12}}.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{FrailtyFit} with \code{print()}, \code{summary()}, \code{coef()}
#' (\eqn{\beta}; for a parametric baseline also the baseline parameters), \code{vcov()},
#' \code{logLik()} (marginal; the degrees of freedom include \eqn{\theta}), \code{AIC()},
#' \code{predict()}, \code{plot()} and \code{as.data.frame(fit, what = c("coefficients",
#' "frailty"))}. \code{fit@theta}, \code{fit@theta_se} and \code{fit@lrt} hold the frailty variance,
#' its standard error and the test. \code{plot(fit, which, interval, reference, legend, col, lwd, ...)}: Every text (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}) is the package text when not given, a string to replace it or \code{NULL} to remove it; \code{main} is the earlier name of \code{title}. The legend sits below the panel.
#' @references
#' Clayton DG (1978). A model for association in bivariate life tables and its application in
#'   epidemiological studies of familial tendency in chronic disease incidence. Biometrika 65:141-151.
#'
#' Klein JP (1992). Semiparametric estimation of random effects using the Cox model based on the EM
#'   algorithm. Biometrics 48:795-806.
#'
#' Nielsen GG, Gill RD, Andersen PK, Sorensen TIA (1992). A counting process approach to maximum
#'   likelihood estimation in frailty models. Scandinavian Journal of Statistics 19:25-43.
#'
#' Murphy SA, van der Vaart AW (2000). On profile likelihood. Journal of the American Statistical
#'   Association 95:449-465.
#'
#' Self SG, Liang KY (1987). Asymptotic properties of maximum likelihood estimators and likelihood
#'   ratio tests under nonstandard conditions. Journal of the American Statistical Association
#'   82:605-610.
#'
#' Duchateau L, Janssen P (2008). The Frailty Model. Springer, New York.
#'
#' Balan TA, Putter H (2019). frailtyEM: an R package for estimating semiparametric shared frailty
#'   models. Journal of Statistical Software 90(7):1-29.
#'
#' Katsahian S, Resche-Rigon M, Chevret S, Porcher R (2006). Analysing multicentre competing risks data with a mixed
#'   proportional hazards model for the subdistribution. Statistics in Medicine 25:4267-4278.
#'
#' All references: \code{sx_references("frailty")}.
#' @seealso
#' \code{\link{cox}}, \code{\link{parsurv}}; \code{cox(... + cluster(id))} for robust standard errors
#' without a frailty.
#' @examples
#' set.seed(3)
#' C <- 80; m <- 4
#' id <- rep(seq_len(C), each = m)
#' z <- rgamma(C, shape = 2, rate = 2)[id]          # frailty variance 0.5
#' x <- rnorm(C * m); trt <- rbinom(C * m, 1, 0.5)
#' t <- rweibull(C * m, 1.3, (0.1 * z * exp(0.5 * x - 0.7 * trt))^(-1 / 1.3))
#' cens <- runif(C * m, 0, 15)
#' d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x, trt, id)
#'
#' fc <- cox(Event(time, status) ~ x + trt + frailty(id), data = d)
#' fc
#' fw <- parsurv(Event(time, status) ~ x + trt + frailty(id), data = d, baseline = "weibull")
#' fw
#' head(as.data.frame(fc, what = "frailty"))
#' predict(fc, data.frame(x = 0, trt = 0:1), times = c(5, 10), frailty = "marginal")
#' plot(fc)
#' @name frailty
#' @aliases FrailtyFit
NULL

.frailty_var_name <- function(v) sub("^frailty\\((.*)\\)$", "\\1", v)

.frailty_ids <- function(f) {
  g <- f$frailty
  if (anyNA(g)) stop("frailty(): missing cluster identifiers", call. = FALSE)
  g <- as.factor(g)
  g <- droplevels(g)
  if (nlevels(g) < 2L) stop("frailty(): at least two clusters are needed", call. = FALSE)
  g
}

.frailty_checks <- function(f, weights = NULL) {
  if (!is.null(f$entry)) stop("frailty() cannot be combined with delayed entry", call. = FALSE)
  if (!is.null(weights)) stop("frailty() cannot be combined with weights", call. = FALSE)
  if (!is.null(f$time2)) stop("frailty() is not available for interval-censored data", call. = FALSE)
  if (any(f$status > 1L)) stop("frailty() needs a 0/1 status", call. = FALSE)
}

.frailty_lrt <- function(ll, ll0, boundary) {
  r <- .C(SX_frailty_lrt, as.double(ll), as.double(ll0), as.integer(isTRUE(boundary)), stat = double(1), p = double(1),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "frailty test")
  list(statistic = r$stat, p.value = r$p)
}

# semi-parametric: Breslow baseline profiled out
.cox_frailty <- function(cl, f, max_iter, tol) {
  .frailty_checks(f)
  g <- .frailty_ids(f)
  n <- length(f$time); p <- ncol(f$X); C <- nlevels(g)
  if (p < 1L && is.null(f$offset)) stop("at least one covariate or an offset() is needed", call. = FALSE)
  strat <- !is.null(f$strata)
  c0 <- .cox_fit(f$time, f$status, f$X, NULL, "breslow", 50L, 1e-10, NULL, f$strata, f$offset)
  # Cox model with the Breslow baseline (one per stratum): the marginal likelihood at theta = 0; dk: events at every (stratum, time)
  dk <- as.double(table((if (strat) paste(f$strata, f$time) else f$time)[f$status == 1L]))
  ll0 <- .sx_ew("sub", .sx_ew("add", c0$loglik, .sx_reduce("sum", .sx_ew("mul", dk, .sx_ew("log", dk)))), .sx_reduce("sum", f$status))
  r <- if (!strat) .C(SX_cox_frailty, as.integer(n), as.integer(p), as.double(f$time), as.integer(f$status), .rm(f$X),
          as.integer(!is.null(f$offset)), if (is.null(f$offset)) double(1) else as.double(f$offset),
          as.integer(g) - 1L, as.integer(C), as.double(c(c0$coefficients, .sx_ew("log", 0.5))), as.integer(max_iter), as.double(tol),
          est = double(p + 1L), var = double((p + 1L)^2), info_d = double(3), info_i = integer(4),
          K = integer(1), tk = double(n), hk = double(n), shape = double(C), rate = double(C), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
       else .C(SX_cox_frailty_strata, as.integer(n), as.integer(p), 0L, double(1), as.double(f$time), as.integer(f$status), 0L, double(1), .rm(f$X),
          as.integer(!is.null(f$offset)), if (is.null(f$offset)) double(1) else as.double(f$offset),
          as.integer(g) - 1L, as.integer(C), as.integer(f$strata), as.integer(length(f$strata_levels)),
          as.double(c(c0$coefficients, .sx_ew("log", 0.5))), as.integer(max_iter), as.double(tol),
          est = double(p + 1L), var = double((p + 1L)^2), info_d = double(3), info_i = integer(4),
          K = integer(1), tk = double(n), hk = double(n), sk = integer(n), shape = double(C), rate = double(C), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "frailty model")
  nm <- colnames(f$X)
  theta <- .sx_ew("exp", r$est[p + 1L])
  V <- matrix(r$var, p + 1L, p + 1L, byrow = TRUE, dimnames = list(c(nm, "log(theta)"), c(nm, "log(theta)")))
  boundary <- theta < 1e-5
  ll <- r$info_d[2L]
  if (boundary) {
    beta <- c0$coefficients; Vb <- c0$vcov; theta <- 0; tse <- NA_real_; ll <- ll0
  } else {
    beta <- stats::setNames(r$est[seq_len(p)], nm); Vb <- V[seq_len(p), seq_len(p), drop = FALSE]
    tse <- .sx_ew("exp_se", r$est[p + 1L], V[p + 1L, p + 1L])
  }
  K <- r$K
  FrailtyFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts,
             coefficients = beta, vcov = Vb, loglik = ll, n = n, nevent = as.integer(sum(f$status)),
             iterations = as.integer(r$info_i[1L]), converged = as.logical(r$info_i[2L]) && (boundary || all(is.finite(diag(V)))),
             flags = as.integer(r$info_i[3L]), time = f$time, status = f$status, X = f$X,
             kind = "cox", base = NULL, theta = theta, theta_se = tse, vcov_full = V, boundary = boundary,
             loglik0 = ll0, lrt = .frailty_lrt(ll, ll0, boundary), cluster = levels(g), cluster_index = as.integer(g),
             cluster_var = .frailty_var_name(f$frailty_var), shape = r$shape, rate = r$rate,
             basehaz = if (strat) data.frame(time = r$tk[seq_len(K)], hazard = r$hk[seq_len(K)], stratum = r$sk[seq_len(K)])
                       else data.frame(time = r$tk[seq_len(K)], hazard = r$hk[seq_len(K)]),
             loglik_null = c0$loglik_null, offset = f$offset, offset_terms = f$offset_terms,
             strata = f$strata, strata_levels = f$strata_levels, strata_vars = f$strata_vars)
}

# parametric baseline: full marginal likelihood (Klein 1992), with case weights, offset(), strata() and covariates of the
# shape parameters (anc) in the layout of sc_par_fit2 (docs/PARAM_DIRECT_SIGNATURES.md, sec. 3)
.par_frailty <- function(cl, f, data, dist, scale, init, max_iter, tol, df, knots, cuts, anc = NULL, weights = NULL) {
  .frailty_checks(f)
  g <- .frailty_ids(f)
  if (any(f$time <= 0)) stop("times must be positive for parametric models", call. = FALSE)
  n <- length(f$time); C <- nlevels(g)
  kn <- .par_knots(dist, f$time, f$status, df, knots, cuts)
  mods <- .par_mods(f, data, anc, weights, FALSE, dist, scale, kn)
  # the model without frailty: start of the marginal likelihood, likelihood ratio test of theta = 0, fit at the boundary
  b0 <- .par_fit2(f$time, f$status, f$X, dist, scale, kn, NULL, NULL, mods, NULL, max_iter, tol)
  P0 <- length(b0$theta)
  start <- if (!is.null(init)) as.double(init) else c(unname(b0$theta), .sx_ew("log", 0.5))
  if (length(start) != P0 + 1L) stop("init must have length ", P0 + 1L, " (the parameters of the model and log(theta))", call. = FALSE)
  Xf <- if (is.null(mods$S)) f$X else cbind(f$X, mods$S)
  V <- mods$V; nv <- if (is.null(V)) 0L else ncol(V)
  w <- mods$w; off <- mods$off
  r <- .C(SX_par_frailty2, as.integer(n), as.integer(ncol(Xf)), .par_dists[[dist]], as.integer(scale == "AFT"), 0L,
          as.integer(length(kn)), if (length(kn)) as.double(kn) else double(1), 0L, double(1), as.double(f$time), 0L, double(1),
          as.integer(f$status), .rm(Xf), as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w),
          as.integer(!is.null(off)), if (is.null(off)) double(1) else as.double(off),
          as.integer(nv), if (nv) .rm(V) else double(1), if (nv) as.integer(t(mods$vuse)) else integer(1),
          as.integer(g) - 1L, as.integer(C), 1L, as.double(start), as.integer(max_iter), as.double(tol),
          theta = double(P0 + 1L), var = double((P0 + 1L)^2), info_d = double(3), info_i = integer(4),
          shape = double(C), rate = double(C), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "frailty model")
  nm <- names(b0$theta)
  V <- matrix(r$var, P0 + 1L, P0 + 1L, byrow = TRUE, dimnames = list(c(nm, "log(theta)"), c(nm, "log(theta)")))
  theta <- .sx_ew("exp", r$theta[P0 + 1L])
  boundary <- theta < 1e-5
  ll <- r$info_d[2L]; ll0 <- b0$loglik
  if (boundary) {
    est <- b0$theta; Vb <- b0$var; theta <- 0; tse <- NA_real_; ll <- ll0
  } else {
    est <- stats::setNames(r$theta[seq_len(P0)], nm); Vb <- V[seq_len(P0), seq_len(P0), drop = FALSE]
    tse <- .sx_ew("exp_se", r$theta[P0 + 1L], V[P0 + 1L, P0 + 1L])
  }
  conv <- as.logical(r$info_i[2L]) && (boundary || all(is.finite(diag(V))))
  # the baseline given frailty 1: a ParSurvFit with the modifiers, so that predictions use the design of the fit
  base <- .par_object(cl, f, list(theta = est, var = Vb, var_model = Vb, loglik = ll, iterations = r$info_i[1L],
                                  converged = as.logical(r$info_i[2L]), flags = r$info_i[3L], nevent = b0$nevent),
                      mods, dist, scale, kn, NA_real_, f$time, f$status)
  FrailtyFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts,
             coefficients = est, vcov = Vb, loglik = ll, n = n, nevent = as.integer(b0$nevent),
             iterations = as.integer(r$info_i[1L]), converged = conv,
             flags = as.integer(r$info_i[3L]), time = f$time, status = f$status, X = f$X, weights = base@weights,
             kind = "parametric", base = base, theta = theta, theta_se = tse, vcov_full = V, boundary = boundary,
             loglik0 = ll0, lrt = .frailty_lrt(ll, ll0, boundary), cluster = levels(g), cluster_index = as.integer(g),
             cluster_var = .frailty_var_name(f$frailty_var), shape = r$shape, rate = r$rate, basehaz = NULL,
             loglik_null = NA_real_, offset = off, offset_terms = f$offset_terms,
             strata = if (length(f$strata_levels) > 1L) f$strata else NULL,
             strata_levels = if (length(f$strata_levels) > 1L) f$strata_levels else NULL,
             strata_vars = if (length(f$strata_levels) > 1L) f$strata_vars else NULL)
}

# ----------------------------------------------------------------------------------------------
# output
# ----------------------------------------------------------------------------------------------
.frailty_estimates <- function(x, level) {
  if (x@kind == "parametric") return(.par_estimates(x@base, NA_integer_, level))
  .est_frame(NA_integer_, names(x@coefficients), "beta", "log hazard ratio", x@coefficients, .se_of(x), level, TRUE)
}

.frailty_model_label <- function(x) {
  if (!is.null(x@fg_cause)) paste0("Fine-Gray subdistribution hazard of cause ", x@fg_cause, " (Breslow baseline, censoring weights)")
  else if (x@kind == "cox") (if (is.null(x@strata)) "Cox (Breslow baseline)" else "Cox (Breslow baseline for each stratum)")
  else .par_model_label(x@base@dist, x@base@scale)
}

.frailty_lines <- function(x, level = 0.95, detail = FALSE) {
  e <- .frailty_estimates(x, level)
  sz <- tabulate(x@cluster_index)
  aft <- x@kind == "parametric" && x@base@scale == "AFT"
  fgm <- !is.null(x@fg_cause)
  lab <- if (aft) "TR" else if (fgm) "SHR" else "HR"
  out <- c(paste0("Shared gamma frailty model: ", .frailty_model_label(x)),
           paste0("  Subjects: ", x@n, "   events: ", x@nevent, "   clusters (", x@cluster_var, "): ", length(x@cluster),
                  "   cluster size ", min(sz), " to ", max(sz), ", median ", .sx_quantile(sz, 0.5)),
           if (!is.null(x@strata)) paste0("  Strata (", paste(x@strata_vars, collapse = ", "), "): ", length(x@strata_levels),
                                           " levels, a separate baseline hazard in each and one frailty distribution"),
           if (x@kind == "parametric") {
             b <- x@base
             mods <- c(if (!is.null(b@weights)) "case weights (the posterior frailties use the weighted events)",
                       if (!is.null(b@offset)) paste(b@offset_terms, collapse = " + "),
                       if (!is.null(b@anc)) paste0("covariates of the shape parameter", if (length(unique(b@anc$block)) > 1L) "s" else "",
                                                   " ", paste(unique(b@anc$block), collapse = ", ")))
             if (length(mods)) paste0("  Model includes: ", paste(mods, collapse = "; "))
           },
           if (x@kind != "parametric" && !is.null(x@offset)) paste0("  Offset: ", paste(x@offset_terms, collapse = " + ")),
           "",
           if (any(e$role == "beta")) c(
             paste0("Effect of covariates given the frailty: ", if (aft) "time ratio (TR)" else if (fgm) "subdistribution hazard ratio (SHR)" else "hazard ratio (HR)"),
             .effect_lines(e[e$role == "beta", , drop = FALSE], lab, level, x@xlevels),
             "",
             .reading_lines(e, x@xlevels, if (aft) "AFT" else "PH", if (fgm) paste0("cause ", x@fg_cause) else "the event", level),
             "  These ratios compare subjects of the same cluster (conditional effects); for a new cluster",
             "  the population-average effect is closer to 1: predict(fit, newdata, times, frailty = \"marginal\").")
           else "The model has no covariates.",
           if (fgm) paste0("  ", if (is.null(x@vcov_boot)) "Standard errors treat the censoring weights as known (as variance = \"model\" of fg())" else "Standard errors come from a bootstrap of the clusters that re-estimates the censoring weights", "; the cumulative incidence is predict(fit, newdata, times)."))
  if (x@kind == "parametric") out <- c(out, .par_extra_lines(e, level))
  zq <- .zq(level)
  out <- c(out, "", "Frailty: heterogeneity between clusters")
  if (x@boundary) {
    out <- c(out, "  The frailty variance is at the boundary (0): no heterogeneity between clusters is seen;",
             "  the fit is the model without frailty.")
  } else {
    th <- x@theta
    lim <- .sx_log_limits(th, x@theta_se, zq); lo <- lim$lower; hi <- lim$upper
    a <- .sx_ew("div", 1, th)
    iqr <- .sx_ew("div", .sx_qgamma(0.75, a, a), .sx_qgamma(0.25, a, a))
    out <- c(out,
             paste0("  variance theta = ", .num(th, 3L), " (", .pct(level), " CI ", .ci_text(lo, hi, 3L), ")"),
             paste0("  likelihood ratio test of theta = 0: chi-square = ", .num(x@lrt$statistic, 2L), ", p ",
                    { pv <- .pval(x@lrt$p.value); if (startsWith(pv, "<")) sub("<", "< ", pv) else paste("=", pv) },
                    " (half chi-square, Self & Liang 1987)"),
             paste0("  Kendall's tau between two members of a cluster: ", .num(.sx_ew("div", th, .sx_ew("add", th, 2)), 3L)),
             paste0("  A cluster at the 75th percentile of the frailty has ", .num(iqr, 2L),
                    " times the hazard of a cluster at the 25th percentile."))
    out <- c(out, if (x@lrt$p.value < 0.05)
      "  Reading: clusters differ in their risk beyond the covariates; members of a cluster are correlated."
      else "  Reading: no evidence of heterogeneity between clusters.")
  }
  k <- length(x@coefficients) + 1L
  out <- c(out, "", sprintf("Fit: marginal log-likelihood %.2f | AIC %.2f | %d parameters (with theta)", x@loglik, .sx_aic(x@loglik, k), k),
           sprintf("     without frailty: log-likelihood %.2f", x@loglik0))
  if (!is.null(x@fg_cause)) out <- c(out, paste0("     weighted pseudo-likelihood of the subdistribution hazard; Breslow baseline; standard errors of the coefficients from ", if (is.null(x@vcov_boot)) "the profile pseudo-likelihood" else paste0("a bootstrap of the clusters (", attr(x@vcov_boot, "B"), " samples)")))
  else if (x@kind == "cox") out <- c(out, "     ties: Breslow; standard errors from the profile likelihood (theta estimated)")
  else out <- c(out, "     standard errors from the observed information (theta estimated)")
  if (detail && x@kind == "parametric") out <- c(out, "", "Baseline (given frailty 1):", 
                              .table_lines(stats::setNames(.natural_baseline(x@base, level), c("", "estimate", paste(.pct(level), "CI")))))
  if (detail) {
    fr <- .frailty_frame(x, level)
    o <- order(fr$frailty)
    sel <- unique(c(utils::head(o, 3L), utils::tail(o, 3L)))
    out <- c(out, "", "Clusters with the lowest and the highest estimated frailty (posterior mean, 95% interval):",
             .table_lines(data.frame(cluster = fr$cluster[sel], events = fr$events[sel], frailty = .num(fr$frailty[sel], 2L),
                                     interval = .ci_text(fr$lower[sel], fr$upper[sel], 2L), stringsAsFactors = FALSE), 4L))
  }
  c(out, .status_lines(x@converged, x@flags), "", .method_lines(.method_keys(x)))
}

.frailty_frame <- function(x, level = 0.95) {
  C <- length(x@cluster)
  w <- if (x@kind == "parametric") x@base@weights else NULL       # case weights: the weighted events of every cluster
  ev <- if (is.null(x@fg_cause)) x@status else x@status == x@fg_cause        # fg(): the events of its cause
  r <- .C(SX_frailty_clusters, as.integer(x@n), as.integer(ev), as.integer(!is.null(w)), if (is.null(w)) double(1) else as.double(w),
          as.integer(x@cluster_index) - 1L, as.integer(C),
          as.double(rep_len(x@shape, C)), as.double(rep_len(x@rate, C)), as.integer(isTRUE(x@boundary)), as.double(level),
          size = double(C), events = double(C), mean = double(C), lower = double(C), upper = double(C), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "cluster frailties")
  data.frame(cluster = x@cluster, n = as.integer(r$size), events = r$events, frailty = r$mean, lower = r$lower,
             upper = r$upper, stringsAsFactors = FALSE)
}

S7::method(print, FrailtyFit) <- function(x, level = 0.95, ...) { cat(.frailty_lines(x, level, FALSE), sep = "\n"); invisible(x) }

S7::method(summary, FrailtyFit) <- function(object, level = 0.95, ...) {
  FitSummary(model_call = object@model_call, coefficients = .frailty_estimates(object, level), tables = list(),
             text = .frailty_lines(object, level, TRUE))
}

S7::method(logLik, FrailtyFit) <- function(object, ...) {
  structure(object@loglik, df = length(object@coefficients) + 1L,
            nobs = if (object@kind == "cox") object@nevent else object@n, class = "logLik")
}

S7::method(residuals, FrailtyFit) <- function(object, ...) {
  stop("residuals() are not available for models with frailty(); use as.data.frame(fit, what = \"frailty\") for the ",
       "estimated frailty of every cluster, or the residuals of the model without frailty()", call. = FALSE)
}

S7::method(as.data.frame, FrailtyFit) <- function(x, row.names = NULL, optional = FALSE, what = c("coefficients", "frailty"),
                                                  level = 0.95, ...) {
  what <- match.arg(what)
  if (what == "frailty") .frailty_frame(x, level) else .frailty_estimates(x, level)
}

# conditional cumulative hazard (frailty 1) of the rows of X at the times; offset: one value per row or NULL (ADR-011)
# parametric: D is the design of .par_design() or .par_profile() of the baseline fit (strata, offset, shape covariates)
.frailty_cumhaz <- function(x, X, times, offset = NULL, strata = NULL, D = NULL) {
  if (x@kind == "parametric") return(.par_predict_D(x@base, D %||% list(X = X), times, "cumhaz", FALSE, 0.95))
  nt <- length(times)
  one <- function(bh, X, offset) {
    n <- nrow(X)
    if (!nrow(bh)) return(matrix(0, n, nt))                    # a stratum without events: cumulative hazard 0
    r <- .C(SX_breslow_cumhaz, nrow(bh), as.double(bh$time), as.double(bh$hazard), as.integer(n), ncol(X), .rm(X),
            as.integer(!is.null(offset)), if (is.null(offset)) double(1) else as.double(offset), as.double(x@coefficients), as.integer(nt), as.double(times), out = double(n * nt), rc = integer(1),
            NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "cumulative hazard")
    .matrix_rm(r$out, n, nt)
  }
  bh <- x@basehaz
  if (is.null(strata) || is.null(bh$stratum)) out <- one(bh, X, offset)
  else {
    out <- matrix(0, nrow(X), nt)
    for (k in unique(strata)) {                                # every stratum has its own baseline hazard
      i <- which(strata == k)
      out[i, ] <- one(bh[bh$stratum == k, , drop = FALSE], X[i, , drop = FALSE], if (is.null(offset)) NULL else offset[i])
    }
  }
  if (any(is.nan(out) & !is.na(rowSums(X))))                       # rows of newdata with a missing value stay missing
    stop("the prediction cannot be computed: the covariates are far from 0, where the baseline hazard is below the smallest number; measure them from a central value (I(year - 2000), say) and fit again", call. = FALSE)
  dimnames(out) <- list(NULL, paste0("t=", times))
  out
}

S7::method(predict, FrailtyFit) <- function(object, newdata = NULL, times, type = c("survival", "cumhaz", "cif"),
                                            frailty = c("marginal", "conditional", "cluster"), ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "a frailty model", if (is.null(object@fg_cause)) "single" else object@fg_cause, "se")
  type_given <- !missing(type)
  type <- match.arg(type); frailty <- match.arg(frailty)
  if (isTRUE(list(...)$se)) stop("se = TRUE is not available for a frailty model; fit fg() with cluster() for standard errors of the incidence", call. = FALSE)
  if (!is.null(object@fg_cause)) .sx_same_cause(object@fg_cause, list(...)$cause)
  if (!type_given && !is.null(object@fg_cause)) type <- "cif"     # a Fine-Gray fit predicts the cumulative incidence by default
  if (type == "cif" && is.null(object@fg_cause)) stop("type = \"cif\" is for fg() models with frailty(); use type = \"survival\" for the survival function", call. = FALSE)
  if (missing(times) || !is.numeric(times)) stop("times (numeric) is required", call. = FALSE)
  H <- if (object@kind == "parametric") .frailty_cumhaz(object, NULL, times, D = .par_design(object@base, newdata))
       else .frailty_cumhaz(object, .sx_newX(object, newdata), times, .sx_newoffset(object, newdata), .sx_newstrata(object, newdata))     # P1: the offset variables must be in newdata
  mode <- if (frailty == "conditional" || object@boundary) 1L else if (frailty == "marginal") 0L else 2L
  k <- NULL
  if (mode == 2L) {
    if (is.null(newdata) || !object@cluster_var %in% names(newdata))
      stop("frailty = \"cluster\" needs the cluster in a column '", object@cluster_var, "' of newdata", call. = FALSE)
    k <- match(as.character(newdata[[object@cluster_var]]), object@cluster)
    if (anyNA(k)) stop("unknown cluster(s) in newdata: ", paste(unique(newdata[[object@cluster_var]][is.na(k)]), collapse = ", "), call. = FALSE)
  }
  n <- nrow(H); nt <- ncol(H)
  r <- .C(SX_frailty_survival, as.integer(n), as.integer(nt), .rm(H), as.double(object@theta), mode,
          if (is.null(k)) double(1) else as.double(object@shape[k]), if (is.null(k)) double(1) else as.double(object@rate[k]),
          out = double(n * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "frailty prediction")
  S <- .matrix_rm(r$out, n, nt)
  out <- if (type == "survival") S else if (type == "cif") .sx_ew("complement", S) else .sx_ew("neglog", S)
  dimnames(out) <- list(NULL, paste0("t=", times))
  out
}

# conditional and marginal curves at typical (or the given) covariate values, for both engines of plot(which = "survival")
.frailty_curves <- function(x, newdata = NULL) {
  nd <- if (is.null(newdata)) NULL else newdata
  if (is.null(nd) && !is.null(x@offset))
    stop("plot(fit, which = \"survival\") needs newdata for a model with an offset()", call. = FALSE)
  tg <- .sx_seq(0, max(x@time), 201L)[-1L]
  if (x@kind == "parametric") {                      # the first row of the design (without newdata: the first stratum)
    D <- if (is.null(nd)) .par_profile(x@base)$D else .par_design(x@base, nd)
    D1 <- list(X = D$X[1L, , drop = FALSE], offset = if (is.null(D$offset)) NULL else D$offset[1L],
               V = if (is.null(D$V)) NULL else D$V[1L, , drop = FALSE], vuse = D$vuse)
    H <- .frailty_cumhaz(x, NULL, tg, D = D1)
  } else {
    X <- if (is.null(nd)) .profile(x)$X else .sx_newX(x, nd)
    s1 <- if (is.null(x@strata)) NULL else if (is.null(nd)) 0L else .sx_newstrata(x, nd)[1L]      # without newdata: the first stratum
    H <- .frailty_cumhaz(x, X[1L, , drop = FALSE], tg, if (is.null(nd)) NULL else .sx_newoffset(x, nd)[1L], s1)
  }
  .known_curves(matrix(H, 1L), "plot()")                # the first row of newdata is drawn
  fs <- function(mode) {                             # conditional (1) or marginal (0) survival, C++ core
    r <- .C(SX_frailty_survival, 1L, ncol(H), as.double(H[1L, ]), as.double(x@theta), as.integer(mode), double(1), double(1),
            out = double(ncol(H)), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "frailty curves")
    r$out
  }
  Sc <- fs(1L); Sm <- if (x@boundary) Sc else fs(0L)
  if (!is.null(x@fg_cause)) { Sc <- .sx_ew("complement", Sc); Sm <- .sx_ew("complement", Sm) }
  sub <- if (!is.null(nd)) "Covariate values given in newdata" else if (is.null(x@strata)) "Typical covariate values" else
    paste0("Typical covariate values, stratum ", x@strata_levels[1L])
  list(times = tg, conditional = Sc, marginal = Sm, sub = sub)
}

S7::method(plot, FrailtyFit) <- function(x, which = c("frailty", "survival"), newdata = NULL, level = 0.95, col = NULL, lwd = 2,
                                         interval = TRUE, reference = TRUE, legend = TRUE,
                                         title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, ...) {
  .sx_check_args()
  .sx_warn_converged(list(x = x), environment())
  .sx_method_cause(list(...), x, "plot()")
  which <- match.arg(which)
  if (which == "frailty" && !is.null(newdata)) stop("newdata is used only with which = \"survival\"", call. = FALSE)
  lbl <- function(sub0, xlab0, ylab0, leg = NULL) {
    lb <- .sx_text_set(list(title = NULL, sub = sub0, xlab = xlab0, ylab = ylab0), title, subtitle, xlab, ylab, caption)
    op <- .sx_base_margins(lb, leg, 0.85); list(lb = lb, op = op)
  }
  if (which == "frailty") {
    fr <- .frailty_frame(x, level)
    o <- order(fr$frailty); fr <- fr[o, ]
    k <- nrow(fr)
    L <- lbl("Estimated frailty of the clusters: posterior mean and interval", "Frailty (posterior mean and interval, log scale)",
             paste0("Cluster (", x@cluster_var, "), ordered")); on.exit(graphics::par(L$op)); lb <- L$lb
    .sx_canvas(list(...), fr$frailty, seq_len(k), xlim = range(c(fr$lower, fr$upper)), yaxt = "n", pch = 19, cex = 0.6,
                   col = col %||% .okabe_ito[1L], log = "x", xlab = if (is.null(lb$xlab)) "" else lb$xlab,
                   ylab = if (is.null(lb$ylab)) "" else lb$ylab)
    if (interval) graphics::segments(fr$lower, seq_len(k), fr$upper, seq_len(k), col = grDevices::adjustcolor(col %||% .okabe_ito[1L], 0.5))
    if (reference) graphics::abline(v = 1, lty = 2, col = "grey45")
    if (k <= 40L) graphics::axis(2, at = seq_len(k), labels = fr$cluster, las = 1, cex.axis = 0.6)
    .sx_decorate(lb)
    return(invisible(x))
  }
  cur <- .frailty_curves(x, newdata)
  tg <- cur$times; Sc <- cur$conditional; Sm <- cur$marginal
  cc <- col %||% .okabe_ito[1:2]
  s0 <- if (is.null(x@fg_cause)) 1 else 0
  leg <- if (isTRUE(legend)) c("average cluster (frailty 1)", "new cluster (marginal)") else NULL
  L <- lbl(cur$sub,
           "Time", if (is.null(x@fg_cause)) "Survival probability" else paste0("Cumulative incidence of cause ", x@fg_cause), leg)
  on.exit(graphics::par(L$op), add = TRUE); lb <- L$lb
  .sx_canvas(list(...), c(0, tg), c(s0, Sc), type = "l", lwd = lwd, col = cc[1L], ylim = c(0, 1), xlab = if (is.null(lb$xlab)) "" else lb$xlab,
                 ylab = if (is.null(lb$ylab)) "" else lb$ylab)
  graphics::lines(c(0, tg), c(s0, Sm), lwd = lwd, col = cc[2L], lty = 2)
  if (!is.null(leg)) .sx_legend_below(leg, col = cc, lwd = lwd, lty = 1:2, cex = 0.85)
  .sx_decorate(lb, leg, 0.85)
  invisible(x)
}
