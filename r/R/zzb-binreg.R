#' Direct binomial regression for the cumulative incidence at fixed times
#'
#' @description
#' Models the cumulative incidence of one cause at a single time \code{time} directly,
#' \eqn{P(T \le t, \text{cause} = k \mid x) = \mu(x^\top\beta)}{P(T <= t, cause = k | x) = mu(x'beta)}, with a logit, a
#' complementary log-log or a log link. Subjects whose status at \code{time} is known receive inverse probability of censoring
#' weights from a Cox model for the censoring time (Scheike, Zhang and Gerds, 2008); without \code{censoring} the
#' censoring distribution has no covariates.
#'
#' With \code{exposure} the cumulative incidences of \strong{all causes} are modelled together, at one or several times, with one
#' effect of the exposure on every cause: a risk ratio, an odds ratio or a subdistribution hazard ratio (Tanaka and Scheike, 2026).
#' The fitted risks of the causes always add up to less than 1, and with several times the effects are common to the times or
#' separate for each.
#'
#' \strong{Use it when} the effect of covariates on the \emph{absolute risk at one time} is wanted without a
#' proportional-hazards assumption over time, for example the odds ratio of a 5-year relapse; with \code{exposure} when the effect of
#' one treatment or exposure on every cause is the question, adjusted for the other covariates.
#'
#' \strong{Use something else when} the effect over the whole follow-up is wanted: \code{\link{fg}} (subdistribution hazard) or
#' \code{\link{directcif}}; when the risk at several times is to be modelled jointly (\code{\link{pseudo_glm}}); or when the
#' risk differences or ratios of a treatment, standardised over the covariates, are wanted (\code{\link{adjusted_risk}}).
#' Without \code{exposure} one fit describes one time; several times need several fits (the coefficients may differ).
#' @param formula \code{Event(time, status) ~ covariates}, status 0 = censored, 1, 2, ... = cause. The right-hand side may
#'   contain \code{cluster(id)} (the variance sums the influence terms over clusters) and \code{offset(v)} (a known term
#'   added to the linear predictor; \code{predict()} needs its variables in \code{newdata}). \code{strata()} and delayed
#'   entry are not available; use \code{censoring_strata} for groups with their own censoring distribution.
#'   With \code{exposure} the covariates (\code{~ 1}: none) are the adjustment, the exposure is not among them, and \code{offset()} is refused.
#' @param data a data frame. Rows with missing values are removed.
#' @param time the time (a single positive number) at which the cumulative incidence is modelled; with \code{exposure} one or several increasing times.
#' @param cause the cause of interest (default 1). Not used with \code{exposure}, where giving it stops the call.
#' @param link \code{"logit"} (default; odds ratios), \code{"cloglog"} (complementary log-log) or \code{"log"} (risk ratios). Not used with
#'   \code{exposure} (see \code{effect}), where giving it stops the call.
#' @param censoring a one-sided formula such as \code{~ age + sex}: covariates of a Cox model (Breslow baseline) for the
#'   censoring time. \code{NULL} (default): no covariates (one Breslow baseline per censoring group).
#' @param censoring_strata a one-sided formula such as \code{~ site}: groups with their own baseline censoring hazard.
#' @param weights non-negative case weights, one per row of \code{data} (zero leaves the row out).
#' @param variance \code{"analytic"} (default): the exact first-order variance that includes the estimation of the
#'   censoring model (infinitesimal jackknife); \code{"robust"}: the sandwich variance with the censoring weights taken as known.
#' @param max_iter,tol iteration limit and relative convergence tolerance of Newton's method.
#' @param exposure the name of a column of \code{data}: the categorical exposure (a factor, text, or a numeric variable with two
#'   values) whose effect on every cause is modelled. The first level is the reference. \code{NULL} (default): the model of one cause.
#' @param effect the measure of the effect of the exposure: \code{"RR"} (risk ratio), \code{"OR"} (odds ratio) or \code{"SHR"}
#'   (subdistribution hazard ratio), one for all causes or one for each. \code{NULL} (default): \code{"RR"}. Only with \code{exposure}.
#' @param modifiers a one-sided formula such as \code{~ age}: covariates that the effect of the exposure depends on (on the log scale of its
#'   measure). \code{NULL} (default): the effect is the same for all covariate values. Only with \code{exposure}.
#' @param constant with several times: \code{TRUE} (default) one effect common to all times, \code{FALSE} one for each time, with tests of
#'   their equality. The adjustment is separate for each time in both cases. \code{FALSE} only with \code{exposure}; no effect with one time.
#' @param threads number of threads for the fit with \code{exposure}; the results do not depend on it. No effect without \code{exposure}.
#' @details
#' The estimating equation is \eqn{\sum_i \omega_i\, g(\eta_i)\,(w_i Y_i - \mu_i)\,x_i = 0}{sum omega_i g(eta_i) (w_i Y_i - mu_i) x_i = 0}
#' with \eqn{Y_i = 1(T_i \le t, \text{cause}_i = k)}{Y_i = 1(T_i <= t, cause_i = k)} and
#' \eqn{w_i = K_i / \hat G_i(\min(T_i, t)-)}{w_i = K_i / G_i(min(T_i, t)-)}, where \eqn{K_i = 0} only for subjects censored
#' before \code{time}, and \eqn{g = 1} for the logit link and for the log link. The weights multiply the response only, so that every
#' subject contributes to the equation; a competing event before \code{time} counts as \eqn{Y = 0}. The model contains an
#' intercept, so that a covariate far from 0 (a calendar year, say) is centred during the fit without a change of the model. The weights are computed in the core and can be inspected in \code{fit@ipcw}. The equation is that of type I
#' of \code{mets::binreg}; the augmented estimator (type II) is not offered.
#'
#' With \code{link = "log"} the equation has \eqn{g = 1} (the weight \eqn{1/\mu} in the equation of the article), because the binomial weight \eqn{1/\{\mu(1 - \mu)\}}{1/(mu(1 - mu))}
#' can have no solution with all risks below 1, above all for common events. The equation used has one, but a fitted risk \eqn{e^\eta} can exceed 1 for subjects with a high risk; the
#' printed output then says so, and \code{\link{assess}} refuses such predictions. The model with \code{exposure} has risk ratios without this problem.
#' @section The joint model of all causes:
#' Let \eqn{p_{ja}}{p_ja} be the risk of cause \eqn{j} by time \eqn{t} at exposure level \eqn{a} (\eqn{a = 0}: the reference) for a subject with
#' covariates \eqn{z}, and \eqn{p_{0a} = 1 - \sum_j p_{ja}}{p_0a = 1 - sum_j p_ja}. The model has two parts. The \strong{effects}
#' \eqn{\theta_{ja} = h_j(p_{ja}) - h_j(p_{j0})}{theta_ja = h_j(p_ja) - h_j(p_j0)}, with \eqn{h_j} the log (\code{"RR"}), logit (\code{"OR"}) or
#' complementary log-log (\code{"SHR"}) function, are constants, or linear in \code{modifiers}. The \strong{adjustment} is a linear model of
#' the polytomous log-odds product, \eqn{\sum_a \log p_{ja} - \sum_a \log p_{0a} = z^\top\alpha_j}{sum_a log p_ja - sum_a log p_0a = z'alpha_j}.
#' For every value of these parameters there is exactly one set of risks, all positive and with a sum below 1 (Theorem 1 of the article), so
#' that a risk ratio needs no restriction of the covariates. The coefficients \eqn{\alpha}{alpha} (\code{"nuisance"} in the names) describe no risk
#' of their own and are listed by \code{summary()} only.
#'
#' The estimating equation is that of the article: the weighted event indicators against the risks, with the derivatives of the risks and the
#' inverse of their multinomial covariance. It is the gradient of a weighted multinomial log-likelihood, which Newton's method maximises. More than
#' two causes, several times in one fit (each time has the same weight), effects that are common to the times, clusters, case weights and censoring
#' models with covariates are extensions of the article; the analytic variance is the infinitesimal jackknife of the whole equation. For
#' \code{constant = FALSE} Wald tests (each cause, and all) compare the effects at all times with the joint covariance matrix.
#' @section Interpreting the coefficients:
#' \itemize{
#'   \item With \code{link = "logit"} the printed effect \eqn{e^\beta} is an \strong{odds ratio} of having had the cause by
#'     \code{time}: OR = 1.8 means the odds \eqn{F/(1 - F)} of a relapse by 5 years are 1.8 times higher per unit of the
#'     covariate, the other covariates held fixed. When the risk is small (below about 10\%) the odds ratio is close to the
#'     risk ratio; otherwise it is larger.
#'   \item With \code{link = "log"} (and with \code{effect = "RR"}) \eqn{e^\beta} is a \strong{risk ratio}: RR = 0.7 means that the risk of the
#'     cause by \code{time} is 0.7 times that of the reference, at the same values of the other covariates.
#'   \item With \code{exposure} there is one table for each cause. The effects on the causes belong together: an exposure that lowers the
#'     risk of one cause can raise that of another because more subjects remain at risk of it. With \code{modifiers} the line of a level is its effect where
#'     all modifiers are 0 (or at their reference level), and the lines \emph{times} give the factor by which it changes per unit.
#'   \item With \code{link = "cloglog"} (and with \code{effect = "SHR"}), \eqn{e^\beta} is the ratio of \eqn{-\log(1 - F)} at \code{time}, which equals a
#'     subdistribution hazard ratio if that ratio is constant up to \code{time}.
#'   \item The intercept is the log odds (or cloglog) of the risk at \code{time} for a subject with all covariates at 0
#'     (or at the reference level).
#'   \item For absolute risks use \code{predict(fit, newdata)}; for a population-average effect of a treatment use
#'     \code{\link{adjusted_risk}}.
#' }
#' A sentence for a report: \emph{"The odds of relapse within 3 years were 1.65 times higher per standard deviation of
#' the marker (95\% CI 1.30 to 2.10; direct binomial regression with inverse probability of censoring weights)."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Correct link at \code{time}}{the model holds at the one time modelled; nothing is assumed about other times.
#'     Compare the links by the fit of the predicted risks (\code{\link{assess}} at \code{times = time}).}
#'   \item{Effects constant over the times (\code{exposure} with several times)}{fit \code{constant = FALSE}: the printed Wald tests compare the
#'     times, and \code{plot()} shows the effects at each.}
#'   \item{Censoring model}{the inverse probability of censoring weights are right only if censoring is independent of
#'     the event given the covariates of \code{censoring} (and the censoring groups). Without \code{censoring} the
#'     censoring must not depend on the covariates. Large weights (see \code{fit@ipcw}) signal a poorly estimated
#'     censoring distribution near \code{time}.}
#'   \item{Enough follow-up}{subjects must still be under observation at \code{time}; when most are censored before it
#'     the weights become large and the estimate unstable.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{time must be a single positive number}}{give one time; for several times fit one model per time, use
#'     \code{\link{pseudo_glm}}, or give \code{exposure}.}
#'   \item{\code{no event of cause 1 up to time ... with g = 'b'}}{the effect of this exposure level is infinite: a later time, or fewer levels.}
#'   \item{\code{exposure ('g') has missing values}}{leave these rows out of \code{data}, or make the missing value a level of its own.}
#'   \item{\code{no event of cause 1 up to time ...}}{no event of this cause (with a positive weight) is observed by \code{time}: a later time or
#'     another cause is needed.}
#'   \item{\code{strata() is not available in cifreg_binom()}}{use \code{censoring_strata = ~ g} for groups with their own
#'     censoring distribution, or a covariate for the outcome.}
#'   \item{\code{... it has no likelihood, so logLik(), AIC() and BIC() are not defined}}{the model solves an estimating
#'     equation; compare models with \code{\link{assess}} instead.}
#'   \item{No convergence}{a covariate that separates the subjects with and without the event by \code{time}; check a
#'     cross-table. With \code{exposure}: when few subjects are still at risk at the time, the weighted equation can have no solution (the
#'     fitted risks run to a sum of 1); use an earlier time, fewer covariates or fewer levels.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Generics}{\code{print}, \code{summary}, \code{coef}, \code{vcov}, \code{confint}, \code{nobs}, \code{predict} (risk
#'     at \code{time}, or \code{type = "lp"}), \code{residuals} (\code{"dfbeta"}, \code{"dfbetas"}), \code{\link{estimates}},
#'     \code{as.data.frame}, \code{plot} (forest plot of the effects), \code{formula}, \code{model.matrix}. With \code{exposure}:
#'     \code{predict(fit, newdata, times, cause, se)} gives the risks of a cause at the times of the fit, one column per time, with
#'     \code{se = TRUE} a list of risks and standard errors.}
#'   \item{Prediction performance}{\code{\link{assess}}, \code{\link{roc_curve}}, \code{\link{cindex}} and \code{\link{decision_curve}} at the times of
#'     the fit (the model gives no risk at other times); \code{\link{compare_models}} and \code{\link{model_scan}}
#'     take it as \code{\link{sx_model}("cifreg_binom")}, fitted at their \code{times}.}
#'   \item{Adjusted risks}{\code{\link{adjusted_risk}} standardises the risks at the times of the fit over the covariates, with standard errors
#'     without a bootstrap. \code{\link{sim_study}} compares the coefficients, or the risks at the times of the fit, with the truth. \code{\link{model_guide}}
#'     proposes the model when subdistribution hazards are not proportional.}
#'   \item{Landmark analysis}{\code{\link{landmark}} with \code{model = "binom"} stacks the data and fits this model (without \code{exposure}).}
#'   \item{Sources}{\code{\link{sx_references}(fit)}.}
#'   \item{Refused, with a message}{\code{logLik}, \code{AIC}, \code{BIC}; \code{\link{cif_data}},
#'     \code{\link{ph_test}}, \code{\link{time_effects}} (they need a model of the whole follow-up).}
#' }
#' @section Validation:
#' Against \code{mets::binreg(type = "I")}, the same estimating equation: coefficients agree to \eqn{3.9 \times 10^{-15}}; standard
#' errors agree with a censoring model without covariates. With covariates in the censoring model \code{mets} reports the
#' variance with known weights (SurvX \code{"robust"}), while \code{"analytic"} equals the numerical infinitesimal jackknife with
#' the censoring model refitted to \eqn{3 \times 10^{-11}}; in a Monte Carlo study (500 replications, \eqn{n} = 500) the ratio
#' of standard error to empirical SD was 0.96 to 1.05 for \code{"analytic"} and 1.05 to 1.12 for the known-weights form. The coefficients of the log link agree with \code{glm(family = quasipoisson)} on the weighted response to \eqn{10^{-8}}.
#'
#' With \code{exposure}: the fitted risks satisfy the definition of the model to \eqn{10^{-13}} and the influence functions equal the numerical
#' infinitesimal jackknife to a relative \eqn{10^{-10}} (1 to 3 causes, 2 to 4 levels, all measures, 1 to 3 times, clusters, weights, Cox censoring model).
#' \code{cifmodeling::polyreg()} of the authors solves another equation: the design matrix stands in the place of the derivatives of the risks, and the
#' censoring weights are Kaplan-Meier estimates. With these two settings independent code reproduces its coefficients to \eqn{1.2 \times 10^{-6}}; with those of
#' the article it reproduces the coefficients of SurvX to \eqn{10^{-5}}. On the diabetes data of that package the risk ratios are 0.7016 (SurvX) and 0.7029, with
#' standard errors of the logarithm of 0.107 and 0.109. Monte Carlo study (six designs, 1000 replications, \eqn{n} = 800, 22 effects): the
#' largest bias is 0.006 on the log scale, the mean standard error divided by the empirical SD is 0.94 to 1.04, the coverage of the 95\% intervals 0.937 to 0.962, and the
#' size of the 5\% test of constant effects 0.062. No other package has more than two causes, effect modifiers or effects common to several times.
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return An S7 object of class \code{BinRegFit}: \code{coefficients}, \code{vcov} (as chosen by \code{variance}),
#'   \code{vcov_robust}, \code{vcov_analytic}, \code{ipcw}, the censoring model (\code{cens_coefficients},
#'   \code{cens_vcov}) and the fit information. \code{predict()} gives the risk at \code{time} (or the linear predictor with
#'   \code{type = "lp"}); \code{estimates()} the table of effects; \code{plot()} draws the effects as a forest plot (odds
#'   ratios for the logit link, risk ratios for the log link, on a logarithmic axis; \code{interval}, \code{reference}, \code{col}, \code{lty}, \code{lwd} and the five texts \code{title},
#'   \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption} are arguments); \code{residuals()} gives the influence of each subject
#'   (\code{"dfbeta"}, \code{"dfbetas"}). \code{logLik()}, \code{AIC()} and \code{BIC()} stop with a message, because an
#'   estimating equation with estimated weights has no likelihood.
#'
#'   With \code{exposure} an object of class \code{BinRegJointFit} with, besides these, \code{times}, \code{effect}, \code{exposure_levels}, \code{index} (a data frame
#'   that tells for every coefficient its role, cause, level, modifier and time), \code{events} (events of each cause up to each time),
#'   \code{constancy} (the Wald tests of \code{constant = FALSE}) and \code{ipcw} with one column per time.
#' @references
#' Tanaka S, Scheike TH (2026). Estimating effects on cumulative incidence probabilities by direct polytomous regression and
#'   polytomous log-odds product. Biometrics 82(3):ujag160.
#'
#' Scheike TH, Zhang MJ, Gerds TA (2008). Predicting cumulative incidence probability by direct binomial regression.
#'   Biometrika 95:205-220.
#'
#' Scheike TH, Zhang MJ (2011). Analyzing competing risk data using the R timereg package. Journal of Statistical Software 38(2).
#'
#' Breslow NE (1974). Covariance analysis of censored survival data. Biometrics 30:89-99.
#'
#' Lin DY, Wei LJ (1989). The robust inference for the Cox proportional hazards model. Journal of the American Statistical
#'   Association 84:1074-1078.
#'
#' All references: \code{sx_references("cifreg_binom")}.
#' @seealso \code{\link{fg}}, \code{\link{directcif}}, \code{\link{csc}}, \code{\link{estimates}}.
#' @examples
#' set.seed(1)
#' n <- 400
#' d <- data.frame(x = rnorm(n), z = rbinom(n, 1, 0.5))
#' t1 <- rexp(n, 0.2 * exp(0.5 * d$x)); t2 <- rexp(n, 0.1); cens <- rexp(n, 0.15 * exp(0.3 * d$z))
#' d$time <- pmin(t1, t2, cens)
#' d$status <- ifelse(d$time == cens, 0L, ifelse(t1 < t2, 1L, 2L))
#' fit <- cifreg_binom(Event(time, status) ~ x, d, time = 3, censoring = ~ z)
#' fit
#' predict(fit, data.frame(x = c(-1, 1)))
#' # the effect of a treatment on both causes, risk ratios common to 2 and 4 years, adjusted for x
#' d$arm <- factor(ifelse(d$z == 1, "new", "old"), levels = c("old", "new"))
#' both <- cifreg_binom(Event(time, status) ~ x, d, time = c(2, 4), exposure = "arm")
#' both
#' predict(both, data.frame(x = 0, arm = c("old", "new")), cause = 2)
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
cifreg_binom <- function(formula, data, time, cause = 1L, link = c("logit", "cloglog", "log"), censoring = NULL, censoring_strata = NULL,
                         weights = NULL, variance = c("analytic", "robust"), max_iter = 50L, tol = 1e-10, exposure = NULL, effect = NULL,
                         modifiers = NULL, constant = TRUE, threads = 2L) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  link_given <- !missing(link)
  cl <- match.call(); link <- match.arg(link); variance <- match.arg(variance)
  joint <- !is.null(exposure)
  if (joint) {
    if (link_given) stop("link belongs to the model of one cause; with exposure the measure of the effect is chosen by effect = \"RR\", \"OR\" or \"SHR\"", call. = FALSE)
    if (!missing(cause)) stop("cause cannot be given with exposure: all causes are modelled together; predict(fit, cause = ) gives the risk of one", call. = FALSE)
    if (missing(time) || !is.numeric(time) || !length(time) || any(!is.finite(time)) || any(time <= 0) || is.unsorted(time, strictly = TRUE))
      stop("time must be one or several positive numbers in increasing order: the times at which the cumulative incidences are modelled", call. = FALSE)
  } else {
    given <- c("effect", "modifiers", "constant")[c(!is.null(effect), !is.null(modifiers), !isTRUE(constant))]
    if (length(given)) stop(given[1L], " needs exposure = , the categorical variable whose effect is modelled for all causes together", call. = FALSE)
  }
  if (!joint && (missing(time) || !is.numeric(time) || length(time) != 1L || !is.finite(time) || time <= 0))
    stop("time must be a single positive number: the time at which the cumulative incidence is modelled (several times: with exposure = )", call. = FALSE)
  if (max_iter < 1) stop("max_iter must be a whole number, 1 or larger", call. = FALSE)
  f <- .sx_frame(formula, data, entry_ok = FALSE, what = "cifreg_binom()", specials_ok = TRUE, offset_ok = TRUE)
  if (!is.null(f$strata)) stop("strata() is not available in cifreg_binom(); use censoring_strata = ~ ... for groups with their own censoring distribution", call. = FALSE)
  if (joint)
    return(.joint_fit(cl, f, if (missing(data)) NULL else data, as.double(time), exposure, effect, modifiers, constant, censoring,
                      censoring_strata, weights, variance, max_iter, tol, threads))
  n <- length(f$time); cause <- as.integer(cause)
  f$X <- .binreg_design(f$X)                                   # the model has an intercept
  p <- ncol(f$X)
  weights <- .fg_weights(weights, f, n)
  cg <- .fg_cens_groups(censoring_strata, if (missing(data)) NULL else data, f)
  cz <- .fg_cens_covariates(censoring, if (missing(data)) NULL else data, f)
  r <- .binreg_core(f$time, f$status, f$X, cause, time, link, weights, f$offset, cg$codes, cz$X, f$cluster, max_iter, tol)
  nm <- colnames(f$X)
  BinRegFit(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts, coefficients = r$coefficients,
            vcov = if (variance == "analytic") r$vcov_analytic else r$vcov_robust, loglik = NA_real_, n = n, nevent = r$nevent,
            iterations = r$iterations, converged = r$converged, flags = r$flags, time = f$time, status = f$status, X = f$X,
            cause = cause, horizon = time, link = link, variance = variance, vcov_robust = r$vcov_robust,
            vcov_analytic = r$vcov_analytic, weights = weights, offset = f$offset, offset_terms = f$offset_terms, cluster = f$cluster,
            cens_group = cg$codes, cens_levels = cg$levels, cens_text = cg$text, cens_z = if (!is.null(cz)) cz$X,
            cens_formula = if (!is.null(cz)) cz$text, cens_coefficients = r$cens_coefficients, cens_vcov = r$cens_vcov, ipcw = r$ipcw)
}

# the design matrix with the intercept column (the model of one time needs a level)
.binreg_design <- function(X) {
  Xi <- cbind(rep(1, nrow(X)), X)
  colnames(Xi) <- c("(Intercept)", colnames(X))
  Xi
}

# the fit of the core (sc_binreg_fit, ADR-014); group: 0-based censoring groups; cluster: any vector
.binreg_core <- function(time, status, X, cause, tau, link, weights = NULL, offset = NULL, group = NULL, cens_z = NULL, cluster = NULL,
                         max_iter = 50L, tol = 1e-10, infl = FALSE) {
  n <- length(time); p <- ncol(X)
  pc <- if (is.null(cens_z)) 0L else ncol(cens_z)
  cl <- if (is.null(cluster)) NULL else match(cluster, unique(cluster)) - 1L
  nc <- if (is.null(cl)) n else max(cl) + 1L
  r <- .C(SX_binreg_fit, as.integer(n), as.integer(p), as.double(time), as.integer(status), as.integer(cause), as.double(tau),
          match(link, c("logit", "cloglog", "log")) - 1L, .rm(X), as.integer(!is.null(weights)), if (is.null(weights)) double(1) else as.double(weights),
          as.integer(!is.null(offset)), if (is.null(offset)) double(1) else as.double(offset), as.integer(!is.null(group)),
          if (is.null(group)) integer(1) else as.integer(group), as.integer(pc), if (pc) .rm(cens_z) else double(1),
          as.integer(!is.null(cl)), if (is.null(cl)) integer(1) else as.integer(cl), as.integer(if (is.null(cl)) 0L else nc),
          as.integer(max_iter), as.double(tol), beta = double(p), var_robust = double(p * p), 1L, var_analytic = double(p * p),
          as.integer(infl), infl = double(nc * p), cens_beta = double(max(pc, 1L)), cens_var = double(max(pc, 1L)^2), ipcw = double(n),
          info_d = double(3), info_i = integer(4), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -3L) stop("cifreg_binom: no event of cause ", cause, " up to time ", format(tau), call. = FALSE)
  .sx_rc(r$rc, "cifreg_binom")
  nm <- colnames(X)
  list(coefficients = stats::setNames(r$beta, nm), vcov_robust = matrix(r$var_robust, p, p, dimnames = list(nm, nm)),
       vcov_analytic = matrix(r$var_analytic, p, p, dimnames = list(nm, nm)),
       infl = if (infl) matrix(r$infl, nc, p, byrow = TRUE, dimnames = list(NULL, nm)),
       iterations = r$info_i[1L], converged = as.logical(r$info_i[2L]), flags = r$info_i[3L], nevent = r$info_i[4L],
       cens_coefficients = if (pc) stats::setNames(r$cens_beta, colnames(cens_z)),
       cens_vcov = if (pc) matrix(r$cens_var, pc, pc, dimnames = list(colnames(cens_z), colnames(cens_z))), ipcw = r$ipcw)
}

# risk at the horizon: the inverse link of the linear predictor, in the core
.binreg_risk <- function(eta, link) {
  if (link == "logit") return(.sx_ew("plogis", eta))
  if (link == "log") return(.sx_ew("exp", eta))
  .sx_ew("complement", .sx_ew("exp_neg", .sx_ew("exp", eta)))
}

S7::method(predict, BinRegFit) <- function(object, newdata = NULL, type = c("risk", "lp"), ...) {
  .sx_check_args()
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "cifreg_binom()", object@cause, "times")
  type <- match.arg(type)
  # the model is one of the incidence at one time and of one cause: another one is refused, never answered with this one
  .sx_same_cause(object@cause, list(...)$cause)
  at <- list(...)$times
  if (!is.null(at) && any(at != object@horizon))
    stop("the model was fitted for the cumulative incidence at time ", format(object@horizon), " only; fit it at the time you need",
         call. = FALSE)
  Xn <- if (is.null(newdata)) object@X else .binreg_design(.sx_newX(object, newdata))
  on <- if (is.null(newdata)) object@offset else .sx_newoffset(object, newdata)
  eta <- .sx_linpred(Xn, object@coefficients, on)
  if (type == "lp") eta else stats::setNames(.binreg_risk(eta, object@link), names(eta))
}

S7::method(estimates, BinRegFit) <- function(object, level = 0.95, ...) {
  .sx_check_args()
  .est_frame(object@cause, names(object@coefficients), "beta",
             switch(object@link, logit = "log odds ratio of the cumulative incidence", log = "log risk ratio of the cumulative incidence",
                    "complementary log-log coefficient of the cumulative incidence"),
             object@coefficients, .se_of(object), level, names(object@coefficients) != "(Intercept)")
}

.render_binreg <- function(x, level, detail) {
  e <- estimates(x, level = level)
  none <- all(e$term == "(Intercept)")
  out <- c(paste0("Direct binomial regression for the cumulative incidence of cause ", x@cause, " at time ", format(x@horizon), " (",
                  if (x@link == "cloglog") "complementary log-log" else x@link, " link)"),
           paste0("  Subjects: ", x@n, "   events of cause ", x@cause, " by this time: ", x@nevent,
                  "   censored before this time: ", sum(x@status == 0L & x@time < x@horizon)),
           if (!is.null(x@weights)) "  Case weights: used in the estimating equation and in the censoring model",
           if (!is.null(x@cens_text)) paste0("  Censoring groups: ", x@cens_text, " (", length(x@cens_levels), " levels)"),
           if (!is.null(x@cens_z)) paste0("  Censoring model: Cox regression on ", x@cens_formula, " (Breslow baseline; coefficients ",
                                          paste(names(x@cens_coefficients), format(unname(x@cens_coefficients), digits = 3), sep = " = ", collapse = ", "), ")")
           else "  Censoring model: no covariates (Breslow estimate of the censoring distribution)",
           if (!is.null(x@offset)) paste0("  Offset: ", paste(x@offset_terms, collapse = " + ")),
           paste0("  Weights 1/G: median ", format(stats::median(x@ipcw[x@ipcw > 0]), digits = 3), ", maximum ", format(max(x@ipcw), digits = 3)),
           paste0("  Standard errors: ", if (x@variance == "analytic") "analytic over " else "robust sandwich over ",
                  if (is.null(x@cluster)) "subjects" else "clusters",
                  if (x@variance == "analytic") " (infinitesimal jackknife; includes the estimated censoring model)" else ", censoring weights taken as known"),
           "",
           if (none) "No covariates: the estimates are given by estimates(fit) and predict(fit)."
           else if (x@link == "logit") "Effect of covariates: odds ratio (OR) of the cumulative incidence at this time"
           else if (x@link == "log") "Effect of covariates: risk ratio (RR) of the cumulative incidence at this time"
           else "Effect of covariates: exp(coefficient), complementary log-log link",
           if (!none) .effect_lines(e, switch(x@link, logit = "OR", log = "RR", "exp(b)"), level, x@xlevels))
  if (detail && !none)
    out <- c(out, "",
             "The model describes one time; the coefficients at another time can differ (use one fit per time).",
             "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
             "Absolute risks for a patient: predict(fit, newdata).")
  high <- if (x@link == "log" && x@converged) sum(.sx_cmp("gt", .binreg_risk(.sx_linpred(x@X, x@coefficients, x@offset), x@link), 1)) else 0L
  c(out, .status_lines(x@converged, x@flags),
    if (high > 0L) paste0("NOTE: ", high, " of ", x@n, " subjects have a fitted risk above 1: the log link does not fit subjects with a high risk; use link = \"logit\", or exposure = for the risk ratio of one variable."))
}

# an estimating equation has no likelihood: AIC() and BIC() stop with a clear message instead of returning NA
S7::method(logLik, BinRegFit) <- function(object, ...)
  stop("cifreg_binom() solves an estimating equation with estimated weights; it has no likelihood, so logLik(), AIC() and BIC() are not defined", call. = FALSE)

# influence of every subject (every cluster with cluster()) on the coefficients, including the estimated censoring model (core)
S7::method(residuals, BinRegFit) <- function(object, type = c("dfbeta", "dfbetas"), ...) {
  .sx_method_cause(list(...), object, "residuals()")
  type <- match.arg(type)
  r <- .binreg_core(object@time, object@status, object@X, object@cause, object@horizon, object@link, object@weights, object@offset,
                    object@cens_group, if (!is.null(object@cens_z)) object@cens_z, object@cluster, infl = TRUE)
  D <- r$infl
  if (type == "dfbetas") {
    se <- .sx_se(r$vcov_analytic)
    D <- matrix(.sx_ew("div", as.double(D), rep(se, each = nrow(D))), nrow(D), ncol(D), dimnames = dimnames(D))
  }
  if (!is.null(object@cluster)) rownames(D) <- as.character(unique(object@cluster))
  D
}

# the forest plot of the effects in base graphics (cifreg_binom(), pseudo_glm()); est, lo, hi: one value per term, ref: no effect, logx: ratios. The names
# take at most 42% of the width and are broken into lines; an estimate or a limit that is not finite is left out.
.effects_base <- function(terms, est, lo, hi, ref, logx, lb, col, lty, lwd, interval, reference, cex, dots) {
  k <- length(terms); y <- rev(seq_len(k))
  op <- graphics::par(mgp = c(2.6, 0.7, 0), cex = cex); on.exit(graphics::par(op))
  wide <- function(s) graphics::strwidth(s, units = "inches", cex = graphics::par("cex.axis"))
  room <- 0.42 * graphics::par("fin")[1L]
  names <- vapply(terms, function(s) {
    n <- nchar(s); out <- s
    while (max(wide(out)) > room && n > 12L) { n <- as.integer(0.95 * n); out <- strwrap(s, n) }
    paste(out, collapse = "\n")
  }, "", USE.NAMES = FALSE)
  graphics::par(mar = graphics::par("mar"))                          # `cex` changes the height of a margin line only when the margins are set
  line <- graphics::par("mai")[2L] / graphics::par("mar")[2L]
  .sx_base_margins(lb, left = max(4, max(wide(unlist(strsplit(names, "\n", fixed = TRUE)))) / line + 1.4), bottom = 4.2)
  at <- c(est, if (interval) c(lo, hi), ref)
  if (logx) at <- at[is.finite(at) & at > 0]
  xr <- range(at, finite = TRUE)
  if (xr[1L] == xr[2L]) xr <- if (logx) xr * c(0.5, 2) else xr + c(-1, 1)
  .sx_canvas(dots, NA, xlim = xr, ylim = c(0.5, k + 0.5), log = if (logx) "x" else "", yaxt = "n",
             xlab = if (is.null(lb$xlab)) "" else lb$xlab, ylab = if (is.null(lb$ylab)) "" else lb$ylab, bty = "l")
  if (reference) graphics::abline(v = ref, lty = 3, col = "grey55")
  if (interval) graphics::segments(lo, y, hi, y, col = col, lty = lty, lwd = lwd)
  graphics::points(est, y, pch = 19, col = col)
  graphics::axis(2L, at = y, labels = names, las = 1, tick = FALSE)
  .sx_decorate(lb, bottom = 4.2)
}

.binreg_xlab <- function(link) switch(link, logit = "Odds ratio of the cumulative incidence (log scale)", log = "Risk ratio of the cumulative incidence (log scale)",
                                      "exp(coefficient) (log scale)")

# plot(): the effects as a forest plot (odds ratios for the logit link, exp(coefficient) for the complementary log-log link,
# Wald intervals from estimates(), logarithmic axis); the intercept is not drawn.
S7::method(plot, BinRegFit) <- function(x, level = 0.95, col = "#0072B2", lty = 1, lwd = 2, interval = TRUE, reference = TRUE,
                                        title = .sx_auto, subtitle = .sx_auto, xlab = .sx_auto, ylab = .sx_auto, caption = .sx_auto, main = NULL, cex = 0.85, ...) {
  .sx_check_args()
  .sx_warn_converged(list(x = x), environment())
  .sx_method_cause(list(...), x, "plot()")
  if (is.null(title) || inherits(title, "sx_auto")) { if (!is.null(main)) title <- main }       # `main` is the earlier name of `title`
  e <- estimates(x, level = level)
  e <- e[e$role != "intercept" & e$term != "(Intercept)", , drop = FALSE]
  if (!nrow(e)) stop("the model has no covariate effect to plot", call. = FALSE)
  lb <- .sx_text_set(list(title = NULL, sub = paste0("Cause ", x@cause, ", time ", format(x@horizon), ": effects with ", format(100 * level), "% intervals"),
                          xlab = .binreg_xlab(x@link), ylab = NULL),
                     title, subtitle, xlab, ylab, caption)
  e$term <- .pretty_terms(e$term, x@xlevels)
  .effects_base(e$term, e$exp_estimate, e$exp_lower, e$exp_upper, 1, TRUE, lb, col, lty, lwd, interval, reference, cex, list(...))
  invisible(x)
}

# the residuals of a direct model for the cumulative incidence are not defined: a clear message instead of an S3 fallthrough
S7::method(residuals, DirectCIFFit) <- function(object, ...)
  stop("residuals() are not defined for directcif(); use predict() for the fitted cumulative incidence", call. = FALSE)
