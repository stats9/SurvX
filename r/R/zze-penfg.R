# Penalised Fine-Gray regression (plan R10c, ADR-033). All numerical work is in the C++ core (sc_fg_path, survcore/penfg.hpp):
# this file prepares the data, draws the folds through the core, builds the object, prints and plots.

# ----------------------------------------------------------------------------------------------
# class
# ----------------------------------------------------------------------------------------------
SurvXFGPath <- S7::new_class("SurvXFGPath", package = "SurvX",
  properties = list(
    settings = S7::class_any,         # what was run: resolved arguments, versions, seed (methods_used()), or NULL
    model_call = S7::class_any, terms = S7::class_any, xlevels = S7::class_any, contrasts = S7::class_any,
    n = S7::class_integer, time = S7::class_numeric, status = S7::class_integer, X = S7::class_any, cause = S7::class_integer,
    nevent = S7::class_integer, entry = S7::class_any, weights = S7::class_any, offset = S7::class_any, offset_terms = S7::class_any,
    strata = S7::class_any, strata_levels = S7::class_any, strata_vars = S7::class_any, cluster = S7::class_any,
    cens_group = S7::class_any, cens_text = S7::class_any, entry_weights = S7::class_any, cens_z = S7::class_any,
    cens_formula = S7::class_any, trunc_z = S7::class_any, trunc_formula = S7::class_any,
    penalty = S7::class_character, alpha = S7::class_numeric, gamma = S7::class_numeric, nu = S7::class_numeric,
    standardize = S7::class_logical, penalty_factor = S7::class_any,
    lambda = S7::class_numeric,
    beta = S7::class_any,             # nlambda x p, on the scale of the columns of X
    se = S7::class_any,               # nlambda x p, NA where not defined
    loglik = S7::class_numeric, df = S7::class_numeric, iter = S7::class_integer, converged = S7::class_logical,
    kkt = S7::class_numeric, convex = S7::class_logical, bic = S7::class_numeric, cv = S7::class_any, cvse = S7::class_any,
    pen_weight = S7::class_numeric,   # penalty factor times adaptive weight; Inf: held at zero
    init = S7::class_any,             # initial values of the adaptive LASSO, or NULL
    select = S7::class_character,
    index = S7::class_integer,        # positions of "bic", "min" (largest cv) and "1se" in lambda (NA: not computed)
    folds = S7::class_any             # fold of every subject, or NULL
  ))

.penfg_names <- c(lasso = "LASSO", ridge = "ridge", enet = "elastic net", alasso = "adaptive LASSO", scad = "SCAD", mcp = "MCP")

# ----------------------------------------------------------------------------------------------
# fit
# ----------------------------------------------------------------------------------------------
#' Penalised Fine-Gray regression: LASSO, ridge, elastic net, adaptive LASSO, SCAD and MCP
#'
#' @description
#' Fits the Fine and Gray (1999) proportional subdistribution hazards model with a penalty on the
#' coefficients (Fu, Parikh and Zhou 2017) for a sequence of values of the tuning parameter
#' \eqn{\lambda}, and chooses \eqn{\lambda} by cross-validation or by the Bayesian information
#' criterion.
#'
#' \strong{Use it when} there are competing events, the question concerns the cumulative incidence of
#' one cause, and there are many candidate covariates (possibly correlated, possibly more than
#' events): to select variables (LASSO, adaptive LASSO, SCAD, MCP) or to shrink them (ridge, elastic
#' net).
#'
#' \strong{Use something else when} the covariates are chosen in advance and intervals and tests of
#' every effect are wanted (\code{\link{fg}}); the effect on the rate of a cause is wanted
#' (\code{\link{csc}}); there is one event type only and a penalised Cox model is wanted (another
#' package, for example \pkg{glmnet}).
#' @param formula \code{Event(time, status) ~ covariates}, as in \code{\link{fg}}: \code{status} 0 =
#'   censored, \code{cause} the event of interest, other values competing events;
#'   \code{Event(time, status, entry = entry)} for delayed entry. \code{strata()} (one baseline per
#'   stratum), \code{offset()} and \code{cluster()} (folds and standard errors) are allowed;
#'   \code{frailty()} and \code{tt()} are not. Every column of the design matrix is penalised
#'   separately: the levels of a factor are selected one by one.
#' @param data a data frame. Rows with missing values are removed.
#' @param cause the event of interest (default 1).
#' @param penalty \code{"lasso"} (default), \code{"ridge"}, \code{"enet"} (elastic net),
#'   \code{"alasso"} (adaptive LASSO), \code{"scad"} or \code{"mcp"}.
#' @param alpha for \code{"enet"} only: the share of the LASSO part, \eqn{0 < \alpha \le 1}.
#' @param gamma shape of \code{"scad"} (default 3.7, must exceed 2) and of \code{"mcp"} (default 2.7,
#'   must exceed 1); not used otherwise.
#' @param nu for \code{"alasso"}: the weights are \eqn{1/|\tilde\beta_j|^\nu}.
#' @param lambda \code{NULL} (default: the grid described in Details) or the values of
#'   \eqn{\lambda}; they are sorted from the largest to the smallest.
#' @param nlambda number of values of the default grid.
#' @param lambda_min_ratio smallest value of the default grid relative to the largest; \code{NULL}:
#'   \eqn{10^{-4}}{1e-4} when there are at least as many subjects as columns, 0.05 otherwise.
#' @param penalty_factor one factor \eqn{q_j \ge 0} per column of the design matrix (default 1); 0
#'   leaves a column unpenalised.
#' @param standardize \code{TRUE} (default): the penalty applies to the columns scaled to variance 1;
#'   coefficients are always reported on the scale of the data.
#' @param select how \eqn{\lambda} is chosen: \code{"cv"} (default, cross-validation), \code{"bic"}
#'   or \code{"none"} (path only).
#' @param folds number of cross-validation folds (at least 2).
#' @param seed seed of the folds: a whole number, or \code{NULL} to take it from the random numbers of
#'   the session (so that \code{set.seed()} governs the result).
#' @param rng \code{"R"} (default) or \code{"core"} (the generator of the C++ core, which needs a
#'   whole-number \code{seed} and leaves R's generator alone).
#' @param weights,censoring_strata,entry_weights,censoring,truncation the case weights, censoring
#'   groups, entry-weight form and models of the censoring and entry times of \code{\link{fg}}, with
#'   the same meaning.
#' @param max_iter,tol largest number of Newton steps at one \eqn{\lambda}, and the largest violation
#'   of the optimality conditions accepted.
#' @details
#' \subsection{Objective}{
#' The fit maximises
#' \deqn{\frac{1}{N} l(\beta) - \sum_j q_j\, p_\lambda(|\beta_j|),}{(1/N) l(beta) - sum_j q_j p_lambda(|beta_j|),}
#' where \eqn{l} is the log pseudo-likelihood that \code{\link{fg}} maximises (Breslow form for tied
#' events) and \eqn{N} the sum of the case weights (the number of subjects without weights), so that
#' an integer weight equals replicated rows (Fu et al. 2017, equation 3). The penalties are
#' \eqn{p_\lambda(t)}: \eqn{\lambda t} (LASSO, Tibshirani 1997); \eqn{\lambda t^2/2} (ridge);
#' \eqn{\lambda\{\alpha t + (1-\alpha)t^2/2\}}{lambda (alpha t + (1 - alpha) t^2 / 2)} (elastic net,
#' Zou and Hastie 2005); \eqn{\lambda t} with the factor \eqn{1/|\tilde\beta_j|^\nu} (adaptive LASSO,
#' Zou 2006); SCAD (Fan and Li 2001) and MCP (Zhang 2010).
#' }
#' \subsection{Path and computation}{
#' The default grid is log-spaced from the smallest value at which every penalised coefficient is
#' zero down to \code{lambda_min_ratio} times it, each fit started at the previous one (Simon et al.
#' 2011, section 2.3; for ridge the largest value is that of an elastic net with
#' \eqn{\alpha = 0.001}, since ridge has no value with zero coefficients). At each \eqn{\lambda} the
#' log pseudo-likelihood is replaced by its quadratic approximation and the penalised problem solved
#' by cyclic coordinate descent (Friedman, Hastie and Tibshirani 2010; Breheny and Huang 2011), on
#' the columns that are non-zero or violate the optimality conditions, which are then checked on all
#' columns. Without delayed entry the linear-time forward-backward scan of \code{\link{fg}} is used
#' (Kawaguchi et al. 2021).
#'
#' SCAD and MCP are not convex: the solution found is a local optimum reached from the previous value
#' of \eqn{\lambda}; \code{x@convex} is \code{FALSE} where the objective is not locally convex at the
#' solution (Breheny and Huang 2011, section 4).
#'
#' The initial values \eqn{\tilde\beta} of the adaptive LASSO are the unpenalised estimate; when that
#' cannot be fitted (collinear columns, fewer events than columns, separation), the ridge fit with the
#' smallest BIC. A column whose initial value is exactly zero is held at zero.
#' }
#' \subsection{Choice of lambda}{
#' \code{"cv"}: the cross-validated log pseudo-likelihood
#' \eqn{\sum_k \{l(\hat\beta_{-k}) - l_{-k}(\hat\beta_{-k})\}}{sum_k (l(beta_-k) - l_-k(beta_-k))}
#' (Simon et al. 2011, equation 11), where \eqn{l_{-k}} leaves out fold \eqn{k} and the censoring
#' distribution is estimated on the data of each term. Folds are balanced over the values of
#' \code{status} and are formed of whole clusters with \code{cluster()}. \code{"min"} is the value with
#' the largest criterion, \code{"1se"} the largest \eqn{\lambda} within one standard error of it.
#' Only values at which the fit on all data converged are chosen.
#' \code{"bic"}: \eqn{-2l + \log(N)\,\mathrm{df}}{-2 l + log(N) df} (Fu et al. 2017, equation 12),
#' \eqn{\mathrm{df}} the number of non-zero coefficients, and for ridge and elastic net the trace
#' form given there, which is computed only with \code{select = "bic"} (\code{df} and \code{bic} of
#' these two penalties are missing otherwise).
#' }
#' \subsection{Standard errors}{
#' Only for the non-zero coefficients of \code{"alasso"}, \code{"scad"} and \code{"mcp"}: the sandwich
#' of Fu et al. (2017), equation 11. They are conditional on the set of selected variables and on
#' \eqn{\lambda}; they do not account for the selection, and for the adaptive LASSO they can be too
#' small: in a simulation of the setting of Fu et al. (2017, section 4) the nominal 95 \% interval
#' covered 84 to 93 \% (SCAD and MCP: 91 to 97 \%). They are not given with \code{cluster()},
#' which this formula does not cover.
#' }
#' \subsection{Beyond the published method}{
#' Fu et al. (2017) treat the model without delayed entry, weights, strata, offset and with the
#' Kaplan-Meier censoring distribution of the whole sample. The penalty is added here to the
#' pseudo-likelihood that \code{\link{fg}} uses with each of these (ADR-033); the cross-validation
#' for this pseudo-likelihood and the choice of the initial values of the adaptive LASSO are of the
#' same kind.
#' }
#' @section Editing the figure and drawing it yourself:
#' The texts of the figure are arguments (\code{title}, \code{subtitle}, \code{xlab}, \code{ylab}, \code{caption}; a string
#' replaces the text of the package, \code{NULL} removes it). The ggplot2 figure (\code{ggplot2::autoplot()}, or
#' \code{engine = "ggplot2"} where offered) is an ordinary \code{ggplot} object that is changed with \code{+}, and the
#' numbers drawn are in \code{p$data} and \code{p$layers[[i]]$data}. Every base figure accepts
#' \code{xlim} and \code{ylim}. See \code{\link{SurvX-figures}}, also for what cannot be changed in a base figure.
#' @return
#' An S7 object of class \code{SurvXFGPath}: \code{x@lambda}, \code{x@beta} (one row per
#' \eqn{\lambda}, one column per column of the design matrix, log subdistribution hazard ratios),
#' \code{x@se}, \code{x@loglik}, \code{x@df}, \code{x@bic}, \code{x@cv} and \code{x@cvse} (missing
#' without cross-validation), \code{x@converged}, \code{x@convex}, \code{x@kkt} (largest violation of
#' the optimality conditions), \code{x@pen_weight}, \code{x@index} (positions of \code{"bic"},
#' \code{"min"} and \code{"1se"}).
#'
#' Methods:
#' \tabular{ll}{
#'   \code{print(x)}, \code{summary(x)} \tab the chosen model; the path \cr
#'   \code{coef(x, lambda = NULL)} \tab coefficients at the chosen value; \code{"min"}, \code{"1se"},
#'     \code{"bic"}, \code{"all"} or a value of \code{x@lambda} \cr
#'   \code{predict(x, newdata, times, lambda = NULL)} \tab cumulative incidence \cr
#'   \code{plot(x, type = )}, \code{autoplot(x, type = )} \tab coefficient paths (\code{"path"}), the
#'     criterion against \eqn{\lambda} (\code{"select"}) or both; \code{title}, \code{subtitle}, \code{xlab}, \code{ylab} replace (a string) or
#'     remove (\code{NULL}) the texts; \code{caption} adds a note under the figure; \code{col}, \code{lty}, \code{lwd}: one colour and line type per column, and the line width; \code{legend}, \code{reference} (marks of the chosen \eqn{\lambda} and the
#'     zero line) and \code{interval} (the cross-validation bars) switch a layer off \cr
#'   \code{as.data.frame(x, what = )} \tab \code{"path"} or \code{"coef"} \cr
#'   \code{logLik}, \code{AIC}, \code{BIC}, \code{nobs}, \code{formula}, \code{update},
#'     \code{model.matrix} \tab as for other fits, at the chosen value \cr
#' }
#' @section Interpreting the coefficients:
#' \eqn{e^{\beta_j}} is the subdistribution hazard ratio of the column, shrunk towards 1 by the
#' penalty: it is biased towards no effect (little for large effects with SCAD, MCP and the adaptive
#' LASSO) and is not a ratio of risks. A column with coefficient 0 was not selected; that does not
#' show that it has no effect, especially among correlated columns, of which LASSO tends to keep one.
#' Example of a report: \emph{"Of 30 candidate variables, 6 were selected by the LASSO with lambda
#' chosen by 10-fold cross-validation."}
#' @section Assumptions and how to check them:
#' \describe{
#'   \item{Proportional subdistribution hazards}{refit the selected variables with \code{\link{fg}}
#'     and use \code{\link{ph_test}}; the test after selection does not have its nominal level.}
#'   \item{Independent censoring}{as in \code{\link{fg}}; \code{censoring = ~ ...} allows dependence
#'     on covariates.}
#'   \item{Sparsity}{selection penalties suppose that few columns have an effect; otherwise ridge or
#'     elastic net predict better.}
#' }
#' @section Messages and common problems:
#' \describe{
#'   \item{\code{column ... is constant}}{a column without variation cannot be penalised on a common
#'     scale; remove it.}
#'   \item{\code{no events of cause ... in the data or in a training fold}}{use fewer folds, or check
#'     \code{cause}.}
#'   \item{\code{... values of lambda did not converge}}{increase \code{max_iter} or
#'     \code{lambda_min_ratio}; very small values give nearly unpenalised fits that may not exist (with
#'     more columns than events SCAD and MCP estimates then grow without bound). Such values are not chosen.}
#'   \item{\code{lambda must be a value of the path}}{\code{coef()} and \code{predict()} do not
#'     interpolate; refit with \code{lambda = }.}
#' }
#' @section Works with:
#' \describe{
#'   \item{Data}{every modifier of \code{\link{fg}} except \code{frailty()}: delayed entry, weights,
#'     strata, cluster, offset, censoring groups, censoring and entry models (with delayed entry the
#'     censoring model does not allow strata or censoring groups, as in \code{fg}).}
#'   \item{Evaluation}{\code{\link{assess}} and \code{\link{cindex}} take the fit at its chosen
#'     \eqn{\lambda} (not with \code{select = "none"}); \code{assess} reports no concordance index for
#'     it. Predictions can be passed to \code{\link{risk_input}} as a matrix. Evaluation on the data
#'     of the fit is optimistic, the more so after selection.}
#'   \item{Refused, with a message}{\code{vcov}, \code{confint}, \code{residuals}, \code{anova},
#'     \code{simulate}; \code{ph_test}, \code{time_effects}, \code{adjusted_risk}, \code{cif_data},
#'     \code{estimates}, \code{report} and the other tools for \code{fg} fits: fit \code{\link{fg}}
#'     with the selected variables. A penalised model enters \code{\link{compare_models}} as
#'     \code{sx_model("fg_path")}, which chooses \eqn{\lambda} again in every training set; \code{model_scan} does not fit
#'     penalised models by itself.}
#' }
#' @section Validation:
#' Every solution satisfies the optimality conditions of the objective to \code{tol}. With
#' \eqn{\lambda = 0} the fit equals \code{\link{fg}} and integer weights equal replicated rows
#' (\eqn{10^{-6}}{1e-6} or closer, tests of the package). Without competing events the LASSO, ridge
#' and elastic net agree with \code{glmnet} (Cox, Breslow ties) to \eqn{10^{-8}}{1e-8}, and with competing
#' events with \code{fastcmprsk::fastCrrp} to \eqn{2 \times 10^{-8}}{2e-8}. With SCAD and MCP
#' \code{fastCrrp} can stop at another point; its objective was never smaller than that of \code{fg_path()}.
#' @references
#' Fu Z, Parikh CR, Zhou B (2017) Penalized variable selection in competing risks regression.
#'   Lifetime Data Analysis 23:353-376.
#'
#' Fine JP, Gray RJ (1999) A proportional hazards model for the subdistribution of a competing risk.
#'   Journal of the American Statistical Association 94:496-509.
#'
#' Kawaguchi ES, Shen JI, Suchard MA, Li G (2021) Scalable algorithms for large competing risks
#'   data. Journal of Computational and Graphical Statistics 30:685-693.
#'
#' Simon N, Friedman J, Hastie T, Tibshirani R (2011) Regularization paths for Cox's proportional
#'   hazards model via coordinate descent. Journal of Statistical Software 39(5):1-13.
#'
#' Friedman J, Hastie T, Tibshirani R (2010) Regularization paths for generalized linear models via
#'   coordinate descent. Journal of Statistical Software 33(1):1-22.
#'
#' Breheny P, Huang J (2011) Coordinate descent algorithms for nonconvex penalized regression, with
#'   applications to biological feature selection. Annals of Applied Statistics 5:232-253.
#'
#' Tibshirani R (1997) The lasso method for variable selection in the Cox model. Statistics in
#'   Medicine 16:385-395.
#'
#' Zou H, Hastie T (2005) Regularization and variable selection via the elastic net. Journal of the
#'   Royal Statistical Society, Series B 67:301-320.
#'
#' Zou H (2006) The adaptive lasso and its oracle properties. Journal of the American Statistical
#'   Association 101:1418-1429.
#'
#' Fan J, Li R (2001) Variable selection via nonconcave penalized likelihood and its oracle
#'   properties. Journal of the American Statistical Association 96:1348-1360.
#'
#' Zhang CH (2010) Nearly unbiased variable selection under minimax concave penalty. Annals of
#'   Statistics 38:894-942.
#'
#' All references: \code{sx_references("fg_path")}.
#' @seealso \code{\link{fg}}, \code{\link{csc}}, \code{\link{ph_test}}, \code{\link{risk_input}}.
#' @examples
#' set.seed(2)
#' n <- 300
#' X <- matrix(rnorm(n * 10), n, 10, dimnames = list(NULL, paste0("x", 1:10)))
#' t1 <- rexp(n, exp(0.8 * X[, 1] - 0.6 * X[, 2])); t2 <- rexp(n, 0.5); cens <- runif(n, 0, 3)
#' d <- data.frame(time = pmin(t1, t2, cens),
#'                 status = ifelse(cens < pmin(t1, t2), 0L, ifelse(t1 < t2, 1L, 2L)), X)
#' f <- fg_path(Event(time, status) ~ ., d, seed = 1)
#' f                       # the selected columns: x1 and x2 and a few small ones
#' coef(f, lambda = "1se") # a sparser choice
#' plot(f)                 # paths of the coefficients and the cross-validation curve
#' predict(f, newdata = d[1:3, ], times = c(0.5, 1))
#' @aliases SurvXFGPath
#' @section Refused calls:
#' \code{predict()} stops on an argument that it does not have (for example a misspelt name), on a \code{cause} that the
#' model cannot give, and on a covariate of \code{newdata} whose type differs from that at the fit. The result of
#' \code{\link{sim_surv}} is accepted where \code{data} or \code{newdata} is expected.
#' @export
fg_path <- function(formula, data, cause = 1L, penalty = c("lasso", "ridge", "enet", "alasso", "scad", "mcp"), alpha = 0.5,
                    gamma = NULL, nu = 1, lambda = NULL, nlambda = 100L, lambda_min_ratio = NULL, penalty_factor = NULL,
                    standardize = TRUE, select = c("cv", "bic", "none"), folds = 10L, seed = NULL, rng = c("R", "core"),
                    weights = NULL, censoring_strata = NULL, entry_weights = c("zhang", "geskus"), censoring = NULL,
                    truncation = NULL, max_iter = 1000L, tol = 1e-8) {
  .sx_check_args()
  if (!missing(data)) data <- .sx_data(data)
  cl <- match.call()
  penalty <- match.arg(penalty); select <- match.arg(select); entry_weights <- match.arg(entry_weights); rng <- match.arg(rng)
  one <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!one(alpha) || alpha <= 0 || alpha > 1) stop("alpha must be a number in (0, 1]", call. = FALSE)
  if (is.null(gamma)) gamma <- if (penalty == "mcp") 2.7 else 3.7
  if (!one(gamma) || (penalty == "scad" && gamma <= 2) || (penalty == "mcp" && gamma <= 1))
    stop("gamma must exceed 2 for \"scad\" and 1 for \"mcp\"", call. = FALSE)
  if (!one(nu) || nu <= 0) stop("nu must be a positive number", call. = FALSE)
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) stop("standardize must be TRUE or FALSE", call. = FALSE)
  if (!one(max_iter) || max_iter < 1 || max_iter != round(max_iter)) stop("max_iter must be a positive whole number", call. = FALSE)
  if (!one(tol) || tol <= 0) stop("tol must be a positive number", call. = FALSE)
  if (!is.null(lambda)) {
    if (!is.numeric(lambda) || !length(lambda) || any(!is.finite(lambda)) || any(lambda < 0))
      stop("lambda must be finite numbers >= 0", call. = FALSE)
    lambda <- as.double(sort(lambda, decreasing = TRUE))
    nlambda <- length(lambda)
  } else if (!one(nlambda) || nlambda < 2 || nlambda != round(nlambda)) stop("nlambda must be a whole number >= 2", call. = FALSE)
  if (!is.null(lambda_min_ratio) && (!one(lambda_min_ratio) || lambda_min_ratio <= 0 || lambda_min_ratio >= 1))
    stop("lambda_min_ratio must be a number between 0 and 1", call. = FALSE)
  if (select == "cv" && (!one(folds) || folds < 2 || folds != round(folds))) stop("folds must be a whole number >= 2", call. = FALSE)
  seed <- .resolve_seed(seed, rng, need = select == "cv")

  f <- .sx_frame(formula, data, entry_ok = TRUE, what = "fg_path()", specials_ok = TRUE, offset_ok = TRUE, collinear_ok = TRUE)
  n <- length(f$time); p <- ncol(f$X); cause <- as.integer(cause)
  if (p < 1L) stop("at least one covariate is needed", call. = FALSE)
  nm <- colnames(f$X)
  weights <- .fg_weights(weights, f, n)
  cg <- .fg_cens_groups(censoring_strata, if (missing(data)) NULL else data, f)
  cz <- .fg_cens_covariates(censoring, if (missing(data)) NULL else data, f)
  tz <- .fg_cens_covariates(truncation, if (missing(data)) NULL else data, f, arg = "truncation", what = "covariates of the truncation model")
  if (!is.null(tz) && is.null(f$entry)) stop("truncation = ~ ... needs delayed entry: use Event(time, status, entry = entry)", call. = FALSE)
  if (!is.null(tz) && is.null(cz)) stop("truncation = ~ ... needs a censoring model as well (censoring = ~ ...)", call. = FALSE)
  if (!is.null(cz) && !is.null(f$entry) && (!is.null(f$strata) || !is.null(cg$codes)))
    stop("censoring = ~ ... with delayed entry is not available with model strata or censoring_strata yet", call. = FALSE)
  if (!is.null(penalty_factor)) {
    if (!is.numeric(penalty_factor) || length(penalty_factor) != p || any(!is.finite(penalty_factor)) || any(penalty_factor < 0))
      stop("penalty_factor must have one finite value >= 0 per column of the design matrix (", p, ": ",
           paste(utils::head(nm, 10L), collapse = ", "), if (p > 10L) ", ..." else "", ")", call. = FALSE)
    penalty_factor <- as.double(penalty_factor)
  }
  if (is.null(lambda_min_ratio)) lambda_min_ratio <- if (n >= p) 1e-4 else 0.05

  # folds: of whole clusters with cluster(), balanced over the status codes (whether a cluster has an event of the cause)
  fold <- NULL
  if (select == "cv") {
    unit <- if (is.null(f$cluster)) seq_len(n) else match(f$cluster, unique(f$cluster))
    nu_units <- max(unit)
    if (folds > nu_units) stop("folds must not exceed the number of ", if (is.null(f$cluster)) "subjects (" else "clusters (", nu_units, ")", call. = FALSE)
    key <- if (is.null(f$cluster)) f$status else as.integer(seq_len(nu_units) %in% unit[f$status == cause])
    fold <- .sx_folds(key, as.integer(folds), seed)[unit]
  }

  code <- match(penalty, names(.penfg_names)) - 1L
  nl <- as.integer(nlambda)
  pc <- if (is.null(cz)) 0L else ncol(cz$X); pt <- if (is.null(tz)) 0L else ncol(tz$X)
  r <- .C("SX_fg_path", n, as.integer(p), as.integer(!is.null(f$entry)), if (is.null(f$entry)) double(1) else as.double(f$entry),
          as.double(f$time), as.integer(f$status), cause, .rm(f$X), as.integer(!is.null(weights)),
          if (is.null(weights)) double(1) else weights, as.integer(!is.null(f$offset)),
          if (is.null(f$offset)) double(1) else as.double(f$offset), as.integer(!is.null(f$strata)),
          if (is.null(f$strata)) integer(1) else as.integer(f$strata), as.integer(!is.null(cg$codes)),
          if (is.null(cg$codes)) integer(1) else as.integer(cg$codes), as.integer(pc > 0L), as.integer(pc),
          if (pc) .rm(cz$X) else double(1), as.integer(pt), if (pt) .rm(tz$X) else double(1),
          as.integer(entry_weights == "geskus"), code, as.double(alpha), as.double(gamma), as.integer(!is.null(penalty_factor)),
          if (is.null(penalty_factor)) double(1) else penalty_factor, as.integer(standardize), nl, as.integer(!is.null(lambda)),
          if (is.null(lambda)) double(1) else lambda, as.double(lambda_min_ratio), as.double(nu),
          if (is.null(fold)) 0L else as.integer(folds), if (is.null(fold)) integer(1) else as.integer(fold),
          as.integer(max_iter), as.double(tol), as.integer(select == "bic" || !penalty %in% c("ridge", "enet")), lambda = double(nl), beta = double(nl * p), has_se = double(nl * p),
          loglik = double(nl), df = double(nl), iter = integer(nl), converged = integer(nl), kkt = double(nl), convex = integer(nl),
          bic = double(nl), cv = double(nl), cvse = double(nl), pen_weight = double(p), init = double(p), selected = integer(3),
          bad_col = integer(1), nevent = integer(1), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
  if (r$rc == -6L) stop("column '", nm[r$bad_col + 1L], "' is constant in the data used by the fit; remove it", call. = FALSE)
  if (r$rc == -3L) stop("no events of cause ", cause, " in the data or in a training fold (use fewer folds, or check cause)", call. = FALSE)
  if (r$rc == -4L) stop("the path cannot be computed: the censoring (entry) model or the initial fit of the adaptive LASSO did not converge, ",
                        "or the coefficients diverged", call. = FALSE)
  if (r$rc == -2L) stop("invalid values, or a fold without rows of positive weight", call. = FALSE)
  .sx_rc(r$rc, "fg_path")
  byrow <- function(v) matrix(v, nl, p, byrow = TRUE, dimnames = list(NULL, nm))
  nan_na <- function(v) { v[is.nan(v)] <- NA_real_; v }
  se <- byrow(nan_na(r$has_se))
  if (!is.null(f$cluster)) se[] <- NA_real_                  # the sandwich of Fu et al. (2017) does not cover clusters
  index <- r$selected + 1L
  index[index == 0L] <- NA_integer_
  fit <- SurvXFGPath(model_call = cl, settings = .sx_settings(), terms = f$terms, xlevels = f$xlevels, contrasts = f$contrasts, n = n, time = f$time,
                     status = f$status, X = f$X, cause = cause, nevent = r$nevent, entry = f$entry, weights = weights,
                     offset = f$offset, offset_terms = f$offset_terms, strata = f$strata, strata_levels = f$strata_levels,
                     strata_vars = f$strata_vars, cluster = f$cluster, cens_group = cg$codes, cens_text = cg$text,
                     entry_weights = if (is.null(f$entry) || !is.null(cz)) NULL else entry_weights, cens_z = if (!is.null(cz)) cz$X,
                     cens_formula = if (!is.null(cz)) cz$text, trunc_z = if (!is.null(tz)) tz$X, trunc_formula = if (!is.null(tz)) tz$text,
                     penalty = penalty, alpha = if (penalty == "enet") alpha else NA_real_,
                     gamma = if (penalty %in% c("scad", "mcp")) gamma else NA_real_, nu = if (penalty == "alasso") nu else NA_real_,
                     standardize = standardize, penalty_factor = penalty_factor, lambda = r$lambda, beta = byrow(r$beta), se = se,
                     loglik = r$loglik, df = nan_na(r$df), iter = r$iter, converged = as.logical(r$converged), kkt = r$kkt,
                     convex = as.logical(r$convex), bic = nan_na(r$bic), cv = if (select == "cv") nan_na(r$cv),
                     cvse = if (select == "cv") nan_na(r$cvse), pen_weight = stats::setNames(r$pen_weight, nm),
                     init = if (penalty == "alasso") stats::setNames(r$init, nm), select = select,
                     index = stats::setNames(index, c("bic", "min", "1se")), folds = fold)
  bad <- sum(!fit@converged)
  if (bad) warning(bad, " of ", nl, " values of lambda did not converge and are not chosen (increase max_iter or lambda_min_ratio; with many ",
                   "columns SCAD and MCP estimates can diverge at small lambda)", call. = FALSE)
  fit
}

# ----------------------------------------------------------------------------------------------
# choice of lambda, coefficients, prediction
# ----------------------------------------------------------------------------------------------
# position in the path asked for by `lambda` (NULL: the choice of the fit; "min", "1se", "bic", a value of the path);
# NA: all values ("all", or NULL for a fit with select = "none")
.penfg_index <- function(x, lambda, all_ok = TRUE) {
  nl <- length(x@lambda)
  if (is.null(lambda)) {
    k <- switch(x@select, cv = x@index[["min"]], bic = x@index[["bic"]], none = NA_integer_)
    if (x@select != "none" && is.na(k)) stop("no value of lambda could be chosen (no fit converged); give lambda", call. = FALSE)
    if (is.na(k) && !all_ok) {
      if (nl == 1L) return(1L)
      stop("this path was fitted with select = \"none\": give lambda (a value of x@lambda or \"bic\")", call. = FALSE)
    }
    return(unname(k))
  }
  if (identical(lambda, "all")) {
    if (!all_ok) stop("one value of lambda is needed", call. = FALSE)
    return(NA_integer_)
  }
  if (is.character(lambda)) {
    lambda <- match.arg(lambda, c("min", "1se", "bic"))
    k <- unname(x@index[[lambda]])
    if (is.na(k)) stop("lambda = \"", lambda, "\" needs ", if (lambda == "bic") "a converged fit" else "select = \"cv\"", call. = FALSE)
    return(k)
  }
  k <- if (is.numeric(lambda) && length(lambda) == 1L) match(as.double(lambda), x@lambda) else NA_integer_
  if (is.na(k)) stop("lambda must be a value of the path (for example x@lambda[", min(10L, nl), "]), \"min\", \"1se\" or \"bic\"; ",
                     "refit with lambda = for another value", call. = FALSE)
  k
}

.penfg_coef <- function(object, lambda = NULL, ...) {
  .sx_method_cause(list(...), object, "coef()")
  k <- .penfg_index(object, lambda)
  if (is.na(k)) {
    out <- t(object@beta)
    colnames(out) <- format(signif(object@lambda, 4L), trim = TRUE)
    return(out)
  }
  stats::setNames(object@beta[k, ], colnames(object@beta))
}

.penfg_predict <- function(object, newdata = NULL, times, lambda = NULL, ...) {
  if (!missing(newdata)) newdata <- .sx_data(newdata)
  .sx_predict_args(list(...), "fg_path()", object@cause, "type")
  .refuse_rmtl_type(list(...), "fg_path()")
  .sx_same_cause(object@cause, list(...)$cause)
  if (missing(times) || !is.numeric(times) || !length(times) || any(!is.finite(times))) stop("times must be finite numbers", call. = FALSE)
  k <- .penfg_index(object, lambda, all_ok = FALSE)
  beta <- stats::setNames(object@beta[k, ], colnames(object@beta))
  Xn <- .sx_newX(object, newdata); nr <- nrow(Xn); nt <- length(times)
  out <- matrix(0, nr, nt, dimnames = list(NULL, paste0("t=", times)))
  at <- .sx_centred(object@X, beta, Xn); Xn <- at$Xn
  bh <- .fg_fit_baseline(object@time, object@status, at$X, beta, object@cause, object@entry, object@weights, object@offset,
                         object@strata, object@cens_group, object@entry_weights %||% "zhang", cens_z = object@cens_z, trunc_z = object@trunc_z)
  sn <- .sx_newstrata(object, newdata)
  on <- .sx_newoffset(object, newdata)
  sg <- if (is.null(sn)) rep(0L, nr) else as.integer(sn)
  for (s in unique(sg)) {
    rows <- which(sg == s)
    b <- bh[bh$stratum == s, , drop = FALSE]
    H <- .step_at(b$time, b$cumhaz, times, 0)
    o <- if (is.null(on)) NULL else on[rows]
    X <- Xn[rows, , drop = FALSE]
    r <- .C("SX_subdist_cif", as.integer(nrow(X)), as.integer(ncol(X)), .rm(X), as.integer(!is.null(o)),
            if (is.null(o)) double(1) else as.double(o), as.double(beta), as.integer(nt), as.double(H),
            out = double(nrow(X) * nt), rc = integer(1), NAOK = TRUE, PACKAGE = "SurvX")
    .sx_rc(r$rc, "prediction")
    out[rows, ] <- .matrix_rm(r$out, length(rows), nt)
  }
  out
}

# ----------------------------------------------------------------------------------------------
# printing and tables
# ----------------------------------------------------------------------------------------------
.penfg_header <- function(x) {
  extra <- c("delayed entry" = !is.null(x@entry), "case weights" = !is.null(x@weights), "strata()" = !is.null(x@strata),
             "cluster()" = !is.null(x@cluster), "offset()" = !is.null(x@offset), "censoring groups" = !is.null(x@cens_group),
             "a censoring model" = !is.null(x@cens_z), "an entry model" = !is.null(x@trunc_z))
  c(paste0("Penalised Fine-Gray regression (", .penfg_names[[x@penalty]],
           if (x@penalty == "enet") paste0(", alpha = ", format(x@alpha)) else "",
           if (x@penalty %in% c("scad", "mcp")) paste0(", gamma = ", format(x@gamma)) else "", "), cause ", x@cause),
    paste0("n = ", x@n, ", events of the cause = ", x@nevent, ", columns = ", ncol(x@beta), "; ", length(x@lambda),
           " values of lambda from ", format(signif(max(x@lambda), 4L)), " to ", format(signif(min(x@lambda), 4L))),
    if (any(extra)) paste0("With ", paste(names(extra)[extra], collapse = ", "), " (penalised pseudo-likelihood of fg(), ADR-033)"))
}

.penfg_chosen <- function(x, k) {
  how <- switch(x@select, cv = paste0(length(unique(x@folds)), "-fold cross-validation (largest criterion)"), bic = "smallest BIC")
  if (is.null(how)) return(character(0))
  c(paste0("\nlambda = ", format(signif(x@lambda[k], 4L)), " chosen by ", how,
           if (x@select == "cv" && !is.na(x@index[["1se"]]))
             paste0("; one-standard-error rule: ", format(signif(x@lambda[x@index[["1se"]]], 4L))) else ""))
}

S7::method(print, SurvXFGPath) <- function(x, ...) {
  cat(.penfg_header(x), sep = "\n")
  k <- .penfg_index(x, NULL)
  if (is.na(k)) {
    cat("\nPath only (select = \"none\"): coef(x, lambda = ), plot(x), summary(x).\n")
  } else {
    cat(.penfg_chosen(x, k), sep = "\n")
    b <- x@beta[k, ]; nz <- which(b != 0)
    cat("\n", length(nz), " of ", length(b), " columns have a non-zero coefficient", if (length(nz)) ":" else ".", "\n", sep = "")
    if (length(nz)) {
      df <- data.frame(term = colnames(x@beta)[nz], coef = .num(b[nz], 4L), sHR = .num(.sx_ew("exp", unname(b[nz])), 3L),
                       stringsAsFactors = FALSE)
      names(df)[1L] <- ""
      se <- x@se[k, nz]
      if (any(!is.na(se))) df$`se (conditional)` <- .num(se, 4L)
      if (nrow(df) > 40L) { cat(.table_lines(df[1:40, ]), sep = "\n"); cat("  ... (", nrow(df) - 40L, " more; see coef(x))\n", sep = "") }
      else cat(.table_lines(df), sep = "\n")
      if (any(!is.na(se))) cat("The standard errors are conditional on the selected variables and on lambda.\n")
    }
    if (!x@convex[k]) cat("Note: the objective is not locally convex at this solution; other local optima may exist.\n")
    if (!x@converged[k]) cat("Note: the fit at this lambda did not converge.\n")
  }
  cat("", .method_lines(.method_keys(x)), sep = "\n")
  invisible(x)
}

.penfg_path_frame <- function(x) {
  d <- data.frame(lambda = x@lambda, nonzero = as.integer(rowSums(x@beta != 0)), df = x@df, loglik = x@loglik, bic = x@bic,
                  converged = x@converged, convex = x@convex)
  if (!is.null(x@cv)) { d$cv <- x@cv; d$cvse <- x@cvse }
  d
}

.penfg_summary <- function(object, ...) {
  x <- object
  cat(.penfg_header(x), sep = "\n")
  nl <- length(x@lambda)
  show <- sort(unique(c(seq(1L, nl, by = max(1L, ceiling(nl / 12))), nl, x@index[!is.na(x@index)])))
  d <- .penfg_path_frame(x)[show, ]
  tab <- data.frame(mark = vapply(show, function(i) paste(names(x@index)[!is.na(x@index) & x@index == i], collapse = ","), ""),
                    lambda = format(signif(d$lambda, 4L)), nonzero = d$nonzero, loglik = .num(d$loglik, 3L), BIC = .num(d$bic, 2L),
                    stringsAsFactors = FALSE)
  if (!is.null(x@cv)) { tab$CV <- .num(d$cv, 3L); tab$`CV se` <- .num(d$cvse, 3L) }
  names(tab)[1L] <- ""
  cat("\nPath (", length(show), " of ", nl, " values; all with as.data.frame(x)):\n", sep = "")
  cat(.table_lines(tab), sep = "\n")
  cat("", .method_lines(.method_keys(x)), sep = "\n")
  invisible(x)
}
S7::method(summary, SurvXFGPath) <- .penfg_summary

S7::method(as.data.frame, SurvXFGPath) <- function(x, row.names = NULL, optional = FALSE, what = c("path", "coef"), ...) {
  .sx_method_cause(list(...), x, "as.data.frame()")
  what <- match.arg(what)
  if (what == "path") return(.penfg_path_frame(x))
  nl <- length(x@lambda); p <- ncol(x@beta)
  data.frame(lambda = rep(x@lambda, each = p), term = rep(colnames(x@beta), nl), coef = as.double(t(x@beta)), se = as.double(t(x@se)),
             stringsAsFactors = FALSE)
}

# ----------------------------------------------------------------------------------------------
# generics of fits
# ----------------------------------------------------------------------------------------------
.penfg_generic <- function(pkg, name, arg) S7::new_external_generic(pkg, name, arg)
local({
  set <- function(name, arg, fn) S7::`method<-`(.penfg_generic("stats", name, arg), SurvXFGPath, value = fn)
  set("coef", "object", .penfg_coef)
  set("predict", "object", .penfg_predict)
  set("nobs", "object", function(object, ...) object@n)
  set("logLik", "object", function(object, lambda = NULL, ...) {
    k <- .penfg_index(object, lambda, all_ok = FALSE)
    structure(object@loglik[k], df = object@df[k], nobs = object@n, class = "logLik")
  })
  set("formula", "x", function(x, ...) stats::formula(attr(x@terms, "sx_formula")))
  set("model.matrix", "object", function(object, ...) object@X)
  set("update", "object", function(object, formula., ..., evaluate = TRUE) {
    cl <- object@model_call
    if (!missing(formula.)) cl$formula <- stats::update(stats::formula(attr(object@terms, "sx_formula")), formula.)
    extra <- match.call(expand.dots = FALSE)$...
    for (nm in names(extra)) cl[[nm]] <- extra[[nm]]
    if (evaluate) eval(cl, parent.frame()) else cl
  })
  no <- function(g, why) set(g, "object", function(object, ...)
    stop(g, "() is not defined for fg_path(): ", why, call. = FALSE))
  no("vcov", "a penalised fit has no covariance matrix of all coefficients; for \"alasso\", \"scad\" and \"mcp\" conditional standard errors are in x@se and print(x)")
  no("confint", "intervals after selection would not have their nominal level; fit fg() with the selected variables on other data for inference")
  no("residuals", "fit fg() with the selected variables and use residuals() of that fit")
})

S7::method(anova, SurvXFGPath) <- function(object, ...)
  stop("anova() is not defined for fg_path(): a likelihood-ratio test after selection does not have its nominal level; ",
       "compare fg() fits of prespecified covariates", call. = FALSE)
S7::method(simulate, SurvXFGPath) <- .sx_no_simulate("a penalised Fine-Gray path", "it models the incidence of one cause only, so the competing events of new data are not specified; use csc() or directcif()")

# ----------------------------------------------------------------------------------------------
# plots
# ----------------------------------------------------------------------------------------------
# labels and data of the two panels, shared by plot() and autoplot()
.penfg_plot_data <- function(x, type) {
  keep <- x@lambda > 0                                    # log axis
  if (!any(keep)) stop("nothing to plot: every lambda is 0", call. = FALSE)
  k <- switch(x@select, cv = x@index[["min"]], bic = x@index[["bic"]], none = NA_integer_)
  crit <- if (!is.null(x@cv)) "cv" else "bic"
  if (crit == "bic" && all(is.na(x@bic))) crit <- "none"
  val <- if (crit == "cv") x@cv else x@bic
  lo <- if (crit == "cv") .sx_ew("sub", x@cv, x@cvse)
  hi <- if (crit == "cv") .sx_ew("add", x@cv, x@cvse)
  list(keep = keep, k = unname(k), crit = crit, val = val, lo = lo, hi = hi,
       path = list(title = "Coefficient paths", sub = paste0(.penfg_names[[x@penalty]], " Fine-Gray model, cause ", x@cause),
                   xlab = "lambda (log scale)", ylab = "log subdistribution hazard ratio"),
       select = list(title = if (crit == "cv") "Cross-validation" else "Bayesian information criterion",
                     sub = if (crit == "cv") "cross-validated log pseudo-likelihood, bars: one standard error (larger is better)"
                           else "BIC (smaller is better)",
                     xlab = "lambda (log scale)", ylab = if (crit == "cv") "cross-validated log pseudo-likelihood" else "BIC"))
}

.fgp_plot_impl <- function(x, type = c("both", "path", "select"), title = .sx_auto, subtitle = .sx_auto,
                                          xlab = .sx_auto, ylab = .sx_auto, col = NULL, lty = NULL, lwd = NULL, ...) {
  type <- match.arg(type)
  d <- .penfg_plot_data(x, type)
  one <- (col %||% .okabe_ito)[1L]
  op <- graphics::par(mfrow = if (type == "both") c(1L, 2L) else c(1L, 1L), mar = c(5.4, 4.5, 5, 1)); on.exit(graphics::par(op))
  keep <- d$keep; lam <- x@lambda[keep]
  xlim <- range(lam)
  marks <- function() if (!is.na(d$k)) .sx_abline(v = x@lambda[d$k], lty = 3, col = "grey30")
  if (type != "select") {
    lb <- .sx_override(d$path, title, subtitle, xlab, ylab)
    B <- x@beta[keep, , drop = FALSE]; p <- ncol(B)
    col <- rep_len(col %||% .okabe_ito, p); lty <- if (is.null(lty)) .sx_lty(p) else rep_len(lty, p)
    last <- B[nrow(B), ]; lab <- which(last != 0)
    if (length(lab) > 10L) lab <- lab[order(abs(last[lab]), decreasing = TRUE)[1:10]]
    pin <- graphics::par("pin")[1L]; nm <- .sx_fit_label(colnames(B)[lab], 0.3 * pin, 0.7)           # the names stand at the left ends of the curves
    part <- if (length(lab)) min(0.35, (max(graphics::strwidth(nm, units = "inches", cex = 0.7)) + 0.08) / pin) else 0
    room <- xlim[1L] * (xlim[1L] / xlim[2L])^(part / (1 - part))
    .sx_canvas(list(...), lam, B, type = "l", log = "x", xlim = c(room, xlim[2L]), col = col, lty = lty, lwd = lwd %||% 1.5,
                      xlab = lb$xlab %||% "", ylab = lb$ylab %||% "", .fun = graphics::matplot)
    .sx_abline(h = 0, col = "grey60")
    marks()
    if (length(lab)) {
      o <- order(last[lab]); lab <- lab[o]; at <- last[lab]; gap <- 1.1 * graphics::strheight("M", cex = 0.7)
      for (i in seq_along(at)[-1L]) at[i] <- max(at[i], at[i - 1L] + gap)                               # the names never cover each other
      top <- graphics::par("usr")[4L] - gap / 2
      if (at[length(at)] > top) { at[length(at)] <- top; for (i in rev(seq_along(at))[-1L]) at[i] <- min(at[i], at[i + 1L] - gap) }
      graphics::text(min(lam), at, nm[o], col = col[lab], cex = 0.7, pos = 2, offset = 0.2)
    }
    sb <- .gs_wrap(lb$sub, 50); .sx_title(lb$title, line = 2 + 0.9 * max(0, length(sb) - 1L))
    for (i in seq_along(sb)) graphics::mtext(sb[i], side = 3, line = 0.5 + 0.9 * (length(sb) - i), cex = 0.75)
  }
  if (type != "path") {
    lb <- .sx_override(d$select, title, subtitle, xlab, ylab)
    v <- d$val[keep]; ok <- is.finite(v)
    yl <- range(c(v[ok], d$lo[keep][ok], d$hi[keep][ok]))
    .sx_canvas(list(...), lam[ok], v[ok], log = "x", xlim = xlim, ylim = yl, type = "n", xlab = lb$xlab %||% "", ylab = lb$ylab %||% "")
    if (d$crit == "cv") .sx_segi(lam[ok], d$lo[keep][ok], lam[ok], d$hi[keep][ok], col = "grey70")
    graphics::points(lam[ok], v[ok], pch = 16, cex = 0.6, col = one)
    marks()
    if (d$crit == "cv" && !is.na(x@index[["1se"]])) .sx_abline(v = x@lambda[x@index[["1se"]]], lty = 2, col = "grey30")
    sb <- .gs_wrap(lb$sub, 50); .sx_title(lb$title, line = 2 + 0.9 * max(0, length(sb) - 1L))
    for (i in seq_along(sb)) graphics::mtext(sb[i], side = 3, line = 0.5 + 0.9 * (length(sb) - i), cex = 0.7)
  }
  invisible(x)
}

S7::method(plot, SurvXFGPath) <- function(
    x,
    type = c("both", "path", "select"),
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    col = NULL, lty = NULL, lwd = NULL,
    ...) {
  .sx_check_args()
  .sx_method_cause(list(...), x, "plot()")
  .sx_plot_caption(caption, y_in = 0.15, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), function() .fgp_plot_impl(x, type = type, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, col = col, lty = lty, lwd = lwd, ...))
}


.fgp_autoplot_impl <- function(object, type = c("path", "select"), title = .sx_auto, subtitle = .sx_auto,
                                              xlab = .sx_auto, ylab = .sx_auto, col = NULL, lty = NULL, lwd = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("autoplot() needs the ggplot2 package", call. = FALSE)
  x <- object; type <- match.arg(type)
  d <- .penfg_plot_data(x, type)
  lb <- .sx_override(d[[type]], title, subtitle, xlab, ylab)
  keep <- d$keep
  if (type == "path") {
    B <- x@beta[keep, , drop = FALSE]; p <- ncol(B)
    df <- data.frame(lambda = rep(x@lambda[keep], p), coef = as.double(B), term = factor(rep(colnames(B), each = nrow(B)), colnames(B)))
    g <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["lambda"]], y = .data[["coef"]], colour = .data[["term"]], linetype = .data[["term"]])) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey60") + ggplot2::geom_line(linewidth = lwd %||% 0.7) +
      ggplot2::scale_colour_manual(values = rep_len(col %||% .okabe_ito, p)) +
      ggplot2::scale_linetype_manual(values = if (is.null(lty)) .sx_lty(p) else rep_len(lty, p)) +
      ggplot2::theme_minimal()
    if (p > 12L) g <- g + ggplot2::theme(legend.position = "none")
  } else {
    df <- data.frame(lambda = x@lambda[keep], value = d$val[keep])
    if (d$crit == "cv") { df$lo <- d$lo[keep]; df$hi <- d$hi[keep] }
    df <- df[is.finite(df$value), , drop = FALSE]
    g <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["lambda"]], y = .data[["value"]])) + ggplot2::theme_minimal()
    if (d$crit == "cv") g <- g + ggplot2::geom_linerange(ggplot2::aes(ymin = .data[["lo"]], ymax = .data[["hi"]]), colour = "grey70")
    g <- g + ggplot2::geom_point(colour = (col %||% .okabe_ito)[1L], size = 1)
    if (d$crit == "cv" && !is.na(x@index[["1se"]])) g <- g + ggplot2::geom_vline(xintercept = x@lambda[x@index[["1se"]]], linetype = 2, colour = "grey30")
  }
  if (!is.na(d$k)) g <- g + ggplot2::geom_vline(xintercept = x@lambda[d$k], linetype = 3, colour = "grey30")
  g + ggplot2::scale_x_log10() +
    ggplot2::labs(title = lb$title, subtitle = lb$sub, x = lb$xlab, y = lb$ylab, colour = NULL, linetype = NULL)
}

S7::method(autoplot, SurvXFGPath) <- function(
    object,
    type = c("path", "select"),
    title = .sx_auto,
    subtitle = .sx_auto,
    xlab = .sx_auto,
    ylab = .sx_auto,
    caption = NULL,
    legend = TRUE, reference = TRUE, interval = TRUE, shade = TRUE,
    col = NULL, lty = NULL, lwd = NULL,
    ...) {
  .sx_check_args()
  .sx_autoplot_caption(caption, layers = list(legend = legend, reference = reference, interval = interval, shade = shade), g = .fgp_autoplot_impl(object, type = type, title = title, subtitle = subtitle, xlab = xlab, ylab = ylab, col = col, lty = lty, lwd = lwd, ...))
}

