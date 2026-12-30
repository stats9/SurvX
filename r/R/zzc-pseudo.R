#' Regression on jackknife pseudo-observations
#'
#' @description
#' Fits a generalised linear model for the cumulative incidence, the survival probability, the restricted mean survival time
#' or the restricted mean time lost at one or several fixed times, by regression on jackknife pseudo-observations
#' (Andersen, Klein and Rosthoj, 2003; Klein and Andersen, 2005). The pseudo-observation of a subject is
#' \eqn{n\hat\theta - (n-1)\hat\theta^{(-i)}}{n*theta - (n-1)*theta(-i)}, where \eqn{\hat\theta}{theta} is the Aalen-Johansen
#' (Kaplan-Meier) estimate and \eqn{\hat\theta^{(-i)}}{theta(-i)} the estimate without subject \eqn{i}; the estimating equation
#' has an independence working covariance and a constant variance function.
#'
#' \strong{Use it when} a regression on an absolute measure at fixed times is wanted without a proportional-hazards
#' assumption and without a model for the censoring distribution, for example the risk difference of a 5-year relapse or the
#' difference in restricted mean time lost. The censoring must be independent of the covariates (the marginal estimate is
#' used); with covariate-dependent censoring use \code{\link{cifreg_binom}} with \code{censoring}.
#'
#' \strong{Use something else when} the effect over the whole follow-up is wanted (\code{\link{fg}}, \code{\link{csc}}), there is
#' delayed entry (not available here), or a treatment effect standardised over the covariates is wanted
#' (\code{\link{adjusted_risk}}).
#' @param formula \code{Event(time, status) ~ covariates}, status 0 = censored, 1, 2, ... = cause. The right-hand side may
#'   contain \code{cluster(id)} (the variance sums the scores over clusters; by default over subjects) and \code{offset(v)}.
#'   \code{strata()} and delayed entry are not available.
#' @param data a data frame. Rows with missing values are removed.
#' @param times one or more positive times. The model has one intercept per time and common effects of the covariates.
#' @param cause the cause of interest (default 1); for \code{type = "survival"} and \code{"rmst"} every status above 0 is an event.
#' @param type \code{"cuminc"} (default), \code{"survival"}, \code{"rmst"} (restricted mean survival time up to each time) or
#'   \code{"rmtl"} (restricted mean time lost to the cause up to each time).
#' @param link \code{"identity"} (default), \code{"log"}, \code{"cloglog"} or \code{"logit"}. The last two need a measure that
#'   lies in (0, 1) (\code{"cuminc"} or \code{"survival"}).
#' @param weights non-negative case weights of the estimating equation, one per row of \code{data}. The pseudo-observations
#'   themselves are computed without weights.
#' @param variance \code{"robust"} (default): the sandwich variance of Liang and Zeger (1986), scores summed over clusters.
#'   \code{"corrected"}: the plug-in variance of Overgaard, Parner and Pedersen (2017), which adds the second-order term of the
#'   pseudo-observations that the sandwich leaves out; the derivatives of the Aalen-Johansen functional are exact (Taylor arithmetic),
#'   tied times are allowed. Several times, case weights, clusters and the restricted means are extensions of the published single-time form
#'   (checked by simulation); cost proportional to the square of the number of subjects times the number of times.
#' @param max_iter,tol iteration limit and relative convergence tolerance of the iteratively reweighted least squares, which take Newton steps near the solution.
#' @details
#' The estimating equation is \eqn{\sum_i x_i\,\mu'(\eta_i)\,(\theta_i - \mu_i) = 0}{sum x_i mu'(eta_i) (theta_i - mu_i) = 0}
#' with \eqn{\mu_i = g^{-1}(\eta_i)}{mu_i = g^-1(eta_i)}. The sandwich variance of Liang and Zeger is reported to be
#' conservative for pseudo-observations (Overgaard et al., 2017, 2018); in the Monte Carlo studies of the package (moderate
#' censoring, constant hazards) no conservative bias was seen. The leave-one-out
#' estimates are computed exactly in the core (cost proportional to the number of subjects times the number of times), not approximated.
#' A covariate far from 0 or on a very large or small scale is centred and scaled for the computation; the results are on the scale of the data.
#' @section Interpreting the coefficients:
#' The scale of a coefficient is set by \code{type} and \code{link}:
#' \tabular{lll}{
#'   \code{type} \tab \code{link} \tab \eqn{\beta} (or \eqn{e^\beta}) is \cr
#'   \code{"cuminc"}, \code{"survival"} \tab \code{"identity"} \tab a risk (or survival) difference, in probability units \cr
#'   \code{"cuminc"}, \code{"survival"} \tab \code{"log"} \tab \eqn{e^\beta}: a risk ratio \cr
#'   \code{"cuminc"}, \code{"survival"} \tab \code{"logit"} \tab \eqn{e^\beta}: an odds ratio \cr
#'   \code{"cuminc"} \tab \code{"cloglog"} \tab \eqn{e^\beta}: a ratio of \eqn{-\log(1 - F)}, a subdistribution hazard ratio if
#'     it is constant \cr
#'   \code{"rmst"}, \code{"rmtl"} \tab \code{"identity"} \tab a difference in mean time, in the time unit of the data \cr
#'   \code{"rmst"}, \code{"rmtl"} \tab \code{"log"} \tab \eqn{e^\beta}: a ratio of mean times \cr
#' }
#' With several \code{times} each time has its own intercept and the covariate effects are common to all times (an
#' average effect over the times). A sentence for a report: \emph{"The 5-year risk of relapse was 8.2 percentage points
#' higher with the marker above the median (95\% CI 2.1 to 14.3; regression on pseudo-observations, identity link)."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Censoring independent of the covariates}{the pseudo-observations use the marginal Kaplan-Meier or Aalen-Johansen
#'     estimate; covariate-dependent censoring biases the coefficients. Check by fitting a Cox model for the censoring time
#'     (\code{cox(Event(time, status == 0) ~ covariates)}); if it depends on the covariates use \code{\link{cifreg_binom}}
#'     with \code{censoring}.}
#'   \item{Correct link and linear predictor}{a wrong link biases the effects; compare links with \code{\link{assess}} at the
#'     fit times.}
#'   \item{Common effects over \code{times}}{with several times the effect is assumed the same at every time; add an
#'     interaction with the time by fitting one time at a time to check.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{times must be one or more positive numbers}}{give the times at which the measure is modelled.}
#'   \item{\code{link = ... needs a measure in (0, 1)}}{\code{"logit"} and \code{"cloglog"} are for \code{"cuminc"} and
#'     \code{"survival"}.}
#'   \item{\code{no event of cause ... up to time ...}}{the measure does not vary up to the largest of \code{times}: choose later times, or
#'     check \code{cause}.}
#'   \item{\code{strata() is not available in pseudo_glm()}}{use a covariate.}
#'   \item{\code{no valid fit was reached}}{the fitted mean left the range of the link (for example a log link with risks
#'     near 1); use the identity link or fewer covariates.}
#'   \item{\code{times must be among the times of the fit}}{\code{predict()} gives the measure only at the times of the fit.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{nobs}, \code{predict} (at the
#'     fit times), \code{\link{estimates}}, \code{as.data.frame}, \code{plot} (forest plot; \code{interval}, \code{reference}, \code{col}, \code{lty}, \code{lwd} and the five texts \code{title}, \code{subtitle},
#'     \code{xlab}, \code{ylab}, \code{caption} are arguments), \code{formula}, \code{model.matrix}.}
#'   \item{Prediction performance}{\code{\link{assess}} with \code{times} equal to the fit times.}
#'   \item{Sources}{\code{\link{sx_references}(fit)}.}
#'   \item{Refused, with a message}{\code{logLik}, \code{AIC}, \code{BIC} (no likelihood); \code{residuals} (the
#'     pseudo-observations are in \code{fit@theta}); \code{\link{cif_data}}, \code{\link{adjusted_risk}}, \code{\link{ph_test}},
#'     \code{\link{time_effects}}.}
#' }
#' @section Validation:
#' Against \code{eventglm} 1.4.5: pseudo-observations to \eqn{1.4 \times 10^{-13}}, coefficients to \eqn{2 \times 10^{-13}} and
#' robust variances to \eqn{10^{-14}} for every link (with the tolerance of \code{eventglm} tightened; at its default it
#' stops early and the score of its solution is larger); the corrected variance agrees with \code{eventglm} for the cumulative
#' incidence and, for the survival, SurvX keeps the exact symmetry \eqn{S = 1 - F} that \code{eventglm} does not. Monte Carlo
#' with known truth: coverage 0.93 to 0.97.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{PseudoGLMFit}: \code{coefficients}, \code{vcov}, the pseudo-observations
#'   (\code{fit@theta}, one row per subject, one column per time) and the full-sample estimates (\code{fit@estimate}).
#'   \code{predict()} gives the fitted measure at the fit times.
#' @references
#' Andersen PK, Klein JP, Rosthoj S (2003). Generalised linear models for correlated pseudo-observations, with applications to
#'   multi-state models. Biometrika 90:15-27.
#'
#' Klein JP, Andersen PK (2005). Regression modeling of competing risks data based on pseudovalues of the cumulative incidence
#'   function. Biometrics 61:223-229.
#'
#' Overgaard M, Parner ET, Pedersen J (2017). Asymptotic theory of generalized estimating equations based on jack-knife
#'   pseudo-observations. Annals of Statistics 45:1988-2015.
#'
#' Liang KY, Zeger SL (1986). Longitudinal data analysis using generalized linear models. Biometrika 73:13-22.
#'
#' All references: \code{sx_references("pseudo_glm")}.
#' @seealso \code{\link{cifreg_binom}}, \code{\link{fg}}, \code{\link{aj}}, \code{\link{estimates}}.
#' @examples
#' set.seed(1)
#' n <- 200
#' d <- data.frame(x = rnorm(n))
#' t1 <- rexp(n, 0.2 * exp(0.5 * d$x)); t2 <- rexp(n, 0.1); cens <- rexp(n, 0.1)
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))
#' fit <- pseudo_glm(Event(time, status) ~ x, d, times = c(2, 4), link = "cloglog")
#' fit
#' predict(fit, data.frame(x = c(-1, 1)))
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
pseudo_glm <- function(formula, data, times, cause = 1L, type = c("cuminc", "survival", "rmst", "rmtl"),
                       link = c("identity", "log", "cloglog", "logit"), weights = NULL, variance = c("robust", "corrected"),
                       max_iter = 100L, tol = 1e-12) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call(); type <- match.arg(type); link <- match.arg(link); variance <- match.arg(variance)
  if (missing(times) || !is.numeric(times) || !length(times) || any(!is.finite(times)) || any(times <= 0))
    stop("times must be one or more positive numbers: the times at which the measure is modelled", call. = FALSE)
  if (max_iter < 1) stop("max_iter must be a whole number, 1 or larger", call. = FALSE)
  times <- sort(unique(as.double(times)))
  if (link %in% c("cloglog", "logit") && !type %in% c("cuminc", "survival"))
    stop("link = \"", link, "\" needs a measure in (0, 1): use type = \"cuminc\" or \"survival\"", call. = FALSE)
  f <- .sx_frame(formula, data, entry_ok = FALSE, what = "pseudo_glm()", specials_ok = TRUE, offset_ok = TRUE)
  if (!is.null(f$strata)) stop("strata() is not available in pseudo_glm()", call. = FALSE)
  n <- length(f$time); cause <- as.integer(cause)
  if (n < 2L) stop("pseudo_glm() needs at least two subjects", call. = FALSE)
  weights <- .fg_weights(weights, f, n)
  one <- type %in% c("cuminc", "rmtl")
  if (!any((if (one) f$status == cause else f$status > 0L) & .sx_cmp("le", f$time, times[length(times)])))
    stop("pseudo_glm: no event ", if (one) paste("of cause", cause, ""), "up to time ", format(times[length(times)]), call. = FALSE)
  K <- max(1L, f$status, cause)
  po <- .pseudo_obs_core(f$time, f$status, K, cause, type, times)
  nt <- length(times)
  idx <- rep(seq_len(n), each = nt)                       # subject-major stacking: rows (subject, time)
  tcol <- if (nt == 1L) "(Intercept)" else paste0("time=", format(times, trim = TRUE))
  D <- matrix(0, n * nt, nt, dimnames = list(NULL, tcol))
  D[cbind(seq_len(n * nt), rep(seq_len(nt), n))] <- 1
  X <- cbind(D, f$X[idx, , drop = FALSE])
  y <- as.double(t(po$theta))
  grp <- if (is.null(f$cluster)) seq_len(n) else f$cluster
  cl_code <- (match(grp, unique(grp)) - 1L)[idx]
  r <- .pseudo_gee_core(y, X, link, if (is.null(weights)) NULL else weights[idx], if (is.null(f$offset)) NULL else f$offset[idx],
                        cl_code, max_iter, tol)
  vc <- if (variance == "corrected")
    .pseudo_corrected_core(f$time, f$status, K, cause, type, times, X, r$coefficients, link, if (is.null(weights)) NULL else weights[idx],
                           if (is.null(f$offset)) NULL else f$offset[idx], if (is.null(f$cluster)) NULL else match(f$cluster, unique(f$cluster)) - 1L)
  PseudoGLMFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts, coefficients = r$coefficients,
               vcov = if (is.null(vc)) r$vcov_robust else vc, loglik = NA_real_, n = n, nevent = as.integer(sum(f$status == cause)), iterations = r$iterations,
               converged = r$converged, flags = r$flags, time = f$time, status = f$status, X = X, cause = cause, type = type,
               link = link, times = times, variance = variance, vcov_robust = r$vcov_robust, vcov_corrected = vc, vcov_model = r$vcov_model,
               theta = po$theta, estimate = po$est, weights = weights, offset = f$offset, offset_terms = f$offset_terms,
               cluster = f$cluster, covariates = f$X)
}

.pseudo_codes <- c(cuminc = 0L, survival = 1L, rmst = 2L, rmtl = 3L)
.pseudo_links <- c(identity = 0L, log = 1L, cloglog = 2L, logit = 3L)

# exact jackknife pseudo-observations (sc_pseudo_obs): theta n x length(times), est the full-sample estimates
.pseudo_obs_core <- function(time, status, K, cause, type, times) {
  n <- length(time); nt <- length(times)
  r <- .C(SX_pseudo_obs, as.integer(n), as.double(time), as.integer(status), as.integer(K), as.integer(cause),
          as.integer(.pseudo_codes[[type]]), as.integer(nt), as.double(times), theta = double(n * nt), est = double(nt),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  .sx_rc(r$rc, "pseudo_glm")
  nms <- format(times, trim = TRUE)
  list(theta = matrix(r$theta, n, nt, byrow = TRUE, dimnames = list(NULL, nms)), est = stats::setNames(r$est, nms))
}

# the generalised estimating equation (sc_pseudo_gee); cluster: 0-based codes
.pseudo_gee_core <- function(y, X, link, weights, offset, cluster, max_iter, tol) {
  N <- length(y); p <- ncol(X)
  nc <- if (is.null(cluster)) 0L else max(cluster) + 1L
  r <- .C(SX_pseudo_gee, as.integer(N), as.integer(p), as.double(y), .rm(X), as.integer(.pseudo_links[[link]]),
          as.integer(!is.null(weights)), if (is.null(weights)) double(1) else as.double(weights), as.integer(!is.null(offset)),
          if (is.null(offset)) double(1) else as.double(offset), as.integer(!is.null(cluster)),
          if (is.null(cluster)) integer(1) else as.integer(cluster), as.integer(nc), as.integer(max_iter), as.double(tol),
          beta = double(p), var_robust = double(p * p), var_model = double(p * p), info_d = double(3), info_i = integer(4),
          rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -4L)
    stop("pseudo_glm(): no valid fit was reached (singular design, or the fitted mean left the range of the link); try another link", call. = FALSE)
  .sx_rc(r$rc, "pseudo_glm")
  nm <- colnames(X)
  list(coefficients = stats::setNames(r$beta, nm), vcov_robust = matrix(r$var_robust, p, p, dimnames = list(nm, nm)),
       vcov_model = matrix(r$var_model, p, p, dimnames = list(nm, nm)),
       iterations = r$info_i[1L], converged = as.logical(r$info_i[2L]), flags = r$info_i[3L])
}

# the corrected variance (sc_pseudo_var_corrected); cluster: per-subject 0-based codes
.pseudo_corrected_core <- function(time, status, K, cause, type, times, X, beta, link, weights, offset, cluster) {
  n <- length(time); nt <- length(times); p <- ncol(X)
  ncl <- if (is.null(cluster)) 0L else max(cluster) + 1L
  r <- .C(SX_pseudo_var_corrected, as.integer(n), as.double(time), as.integer(status), as.integer(K), as.integer(cause),
          as.integer(.pseudo_codes[[type]]), as.integer(nt), as.double(times), as.integer(p), .rm(X), as.double(beta),
          as.integer(.pseudo_links[[link]]), as.integer(!is.null(weights)), if (is.null(weights)) double(1) else as.double(weights),
          as.integer(!is.null(offset)), if (is.null(offset)) double(1) else as.double(offset), as.integer(!is.null(cluster)),
          if (is.null(cluster)) integer(1) else as.integer(cluster), as.integer(ncl), var = double(p * p), rc = integer(1),
          NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -4L) stop("pseudo_glm(): the corrected variance could not be computed (singular design)", call. = FALSE)
  .sx_rc(r$rc, "pseudo_glm")
  matrix(r$var, p, p, dimnames = list(colnames(X), colnames(X)))
}

# fitted measure: inverse link of the linear predictor (the inverse link is evaluated in the core)
.pseudo_inv <- function(eta, link) {
  switch(link, identity = eta, log = .sx_ew("exp", eta), logit = .sx_ew("plogis", eta),
         cloglog = .sx_ew("complement", .sx_ew("exp_neg", .sx_ew("exp", eta))))
}

S7::method(predict, PseudoGLMFit) <- function(object, newdata = NULL, times = NULL, type = c("response", "lp"), ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "pseudo_glm()", object@cause)
  type <- match.arg(type)
  tm <- if (is.null(times)) object@times else as.double(times)
  j <- match(tm, object@times)
  if (anyNA(j)) stop("times must be among the times of the fit: ", paste(format(object@times, trim = TRUE), collapse = ", "), call. = FALSE)
  Xn <- if (is.null(newdata)) object@covariates else .sx_newX(object, newdata)
  on <- if (is.null(newdata)) object@offset else .sx_newoffset(object, newdata)
  m <- nrow(Xn); nt <- length(object@times); k <- length(tm)
  D <- matrix(0, m * k, nt); D[cbind(seq_len(m * k), rep(j, m))] <- 1
  Xf <- cbind(D, Xn[rep(seq_len(m), each = k), , drop = FALSE])
  eta <- .sx_linpred(Xf, object@coefficients, if (is.null(on)) NULL else on[rep(seq_len(m), each = k)])
  out <- if (type == "lp") eta else .pseudo_inv(as.double(eta), object@link)
  matrix(out, m, k, byrow = TRUE, dimnames = list(rownames(Xn), format(tm, trim = TRUE)))
}

.pseudo_scale <- function(x) {
  what <- switch(x@type, cuminc = "cumulative incidence", survival = "survival probability", rmst = "restricted mean survival time",
                 rmtl = "restricted mean time lost")
  paste0(switch(x@link, identity = "difference in the ", log = "log ratio of the ", cloglog = "complementary log-log coefficient of the ",
                logit = "log odds ratio of the "), what)
}

S7::method(estimates, PseudoGLMFit) <- function(object, level = 0.95, ...) {
  .sx_check_args()
  nm <- names(object@coefficients)
  isint <- nm == "(Intercept)" | startsWith(nm, "time=")
  .est_frame(object@cause, nm, ifelse(isint, "intercept", "beta"), .pseudo_scale(object), object@coefficients, .se_of(object), level,
             !isint & object@link != "identity")
}

.render_pseudo <- function(x, level, detail) {
  e <- estimates(x, level = level)
  ee <- e[e$role != "intercept", , drop = FALSE]
  lab <- switch(x@link, identity = "difference", log = "ratio", cloglog = "exp(b)", logit = "OR")
  none <- !nrow(ee)
  tab <- if (none) "No covariates: the estimates are given by estimates(fit) and predict(fit)." else if (x@link == "identity") {
    df <- data.frame(term = .pretty_terms(ee$term, x@xlevels), est = .num(ee$estimate, 3L),
                     ci = paste0("(", .num(ee$lower, 3L), ", ", .num(ee$upper, 3L), ")"), z = .num(ee$z, 2L), p = .pval(ee$p),
                     stringsAsFactors = FALSE)
    names(df) <- c("", lab, paste(.pct(level), "CI"), "z", "p")
    .table_lines(df)
  } else .effect_lines(ee, lab, level, x@xlevels)
  what <- switch(x@type, cuminc = paste0("cumulative incidence of cause ", x@cause), survival = "survival probability",
                 rmst = "restricted mean survival time", rmtl = paste0("restricted mean time lost to cause ", x@cause))
  c(paste0("Pseudo-observation regression of the ", what, " (", x@link, " link)"),
    paste0("  Subjects: ", x@n, "   events of cause ", x@cause, ": ", x@nevent, "   times: ", paste(format(x@times, trim = TRUE), collapse = ", ")),
    if (!is.null(x@weights)) "  Case weights: used in the estimating equation",
    if (!is.null(x@offset)) paste0("  Offset: ", paste(x@offset_terms, collapse = " + ")),
    paste0("  Standard errors: ", if (x@variance == "corrected") "corrected plug-in variance (Overgaard et al., 2017) over " else "robust sandwich over ",
           if (is.null(x@cluster)) "subjects" else "clusters",
           if (x@variance == "corrected") "" else " (conservative for pseudo-observations)"),
    "", if (!none) paste0("Effect of covariates: ", .pseudo_scale(x)), tab,
    if (detail && !none) c("", "One intercept per time; the covariate effects are common to all times.",
                  "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
                  "Fitted values for a patient: predict(fit, newdata)."),
    .status_lines(x@converged, x@flags))
}

S7::method(logLik, PseudoGLMFit) <- function(object, ...)
  stop("pseudo_glm() solves an estimating equation on pseudo-observations; it has no likelihood, so logLik(), AIC() and BIC() are not defined", call. = FALSE)

S7::method(residuals, PseudoGLMFit) <- function(object, ...)
  stop("residuals() are not defined for pseudo_glm(); the pseudo-observations are in fit@theta", call. = FALSE)

# plot(): effects as a forest plot (ratios on a logarithmic axis, differences on a linear axis)
S7::method(plot, PseudoGLMFit) <- function(x, level = 0.95, col = "#0072B2", lty = 1, lwd = 2, interval = TRUE, reference = TRUE,
                                           title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, main = NULL, cex = 0.85, ...) {
  .sx_check_args()
  .sx_warn_converged(list(x = x), environment())
  .sx_method_cause(list(...), x, "plot()")
  if (is.null(title) || inherits(title, "sx_auto")) { if (!is.null(main)) title <- main }       # `main` is the earlier name of `title`
  e <- estimates(x, level = level)
  e <- e[e$role != "intercept", , drop = FALSE]
  if (!nrow(e)) stop("the model has no covariate effect to plot", call. = FALSE)
  ratio <- x@link != "identity"
  lb <- .sx_text_set(list(title = NULL, sub = paste0("Pseudo-observation regression: effects with ", format(100 * level), "% intervals"),
                          xlab = paste0(.pseudo_scale(x), if (ratio) " (exp, log scale)" else ""), ylab = NULL), title, subtitle, xlab, ylab, caption)
  est <- if (ratio) e$exp_estimate else e$estimate
  lo <- if (ratio) e$exp_lower else e$lower
  hi <- if (ratio) e$exp_upper else e$upper
  .effects_base(.pretty_terms(e$term, x@xlevels), est, lo, hi, if (ratio) 1 else 0, ratio, lb, col, lty, lwd, interval, reference, cex, list(...))
  invisible(x)
}
